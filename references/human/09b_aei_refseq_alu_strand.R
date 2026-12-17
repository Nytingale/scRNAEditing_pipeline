#!/usr/bin/env Rscript
# Per-Alu RefSeq strand exactly as RNAEditingIndexer (commit 80ab14a) derives it for unstranded samples
# (RefSeqGenesCoverter.get_connected_region_genomic_annotation, A2IEditingIndex.derive_strand_from_refseq,
# GeneRegularExpressionData.get_gavg_rfkpm); read by bin/aei_own_unstranded_sum.R via --aei_refseq_alu_strand.
#   Per strand: transcripts overlapping the Alu (bedtools -wo, file order); Exonic if an exon start or end lies in
#   [start, end] or start lies in [exon start, exon end] (inclusive, 0-based BED values); annotation = Exonic with the
#   first exonic transcript, else Intronic with the last transcript, else Intergenic.
#   Different annotations: the stronger strand (Exonic > Intronic > Intergenic). Both Intergenic: unknown. Same
#   annotation: "+" if the GTEx geometric mean of the "+" transcript is greater than the "-" one, else unknown (the
#   indexer's "-" branch repeats the "+" test and never fires). GTEx value of a transcript = first GTEx record (file
#   order) overlapping a transcript with the same coordinates and strand (bedtools -wo -s); -1 if none.
# Output: chr, start, end (Alu, 0-based), strand (+ / - / NA), ann_plus, ann_minus.
# Usage: Rscript 09b_aei_refseq_alu_strand.R <Alu BED> <RefSeq curated BED> <GTEx expression BED> <out.tsv.gz>
#   (the indexer's Resources: Regions/HomoSapiens/ucscHg38Alu.bed.gz, RefSeqAnnotations/HomoSapiens/
#   ucscHg38RefSeqCurated.bed.gz, GenesExpression/HomoSapiens/ucscHg38GTExGeneExpression.bed.gz); ~48 GB memory.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
if (length(a) != 4) stop("usage: 09b_aei_refseq_alu_strand.R <alu.bed.gz> <refseq.bed.gz> <gtex.bed.gz> <out.tsv.gz>")
ALU <- a[1]; REFSEQ <- a[2]; GTEX <- a[3]; O <- a[4]
alu <- unique(fread(cmd = paste("zcat -f", ALU), header = FALSE, select = 1:3, col.names = c("chr", "start", "end")))
tx <- fread(cmd = paste("zcat", REFSEQ),
            header = FALSE, sep = "\t", col.names = c("chr", "tstart", "tend", "acc", "gene", "strand", "es", "ee"))
tx[, ord := .I]
gt <- fread(cmd = paste("zcat", GTEX),
            header = FALSE, sep = "\t", col.names = c("chr", "gstart", "gend", "gene", "expr", "strand"))
gt[, gord := .I]

# bedtools half-open overlap (>= 1 bp) via foverlaps on closed intervals [start + 1, end]
ovl <- function(a, b, by_a, by_b, extra = character()) {
  a <- copy(a)[, `:=`(s1 = get(by_a[1]) + 1L, e1 = get(by_a[2]))]
  b <- copy(b)[, `:=`(s1 = get(by_b[1]) + 1L, e1 = get(by_b[2]))]
  setkeyv(b, c(extra, "chr", "s1", "e1"))
  foverlaps(a, b, by.x = c(extra, "chr", "s1", "e1"), nomatch = 0L)
}

o <- ovl(alu, tx, c("start", "end"), c("tstart", "tend"))[, .(chr, start, end, strand, ord, es, ee, tstart, tend)]
ex <- o[, .(es = as.numeric(strsplit(es, ",", fixed = TRUE)[[1]]), ee = as.numeric(strsplit(ee, ",", fixed = TRUE)[[1]])),
        by = .(chr, start, end, strand, ord)]
ex <- ex[!is.na(es)]
exonic <- unique(ex[(start <= es & es <= end) | (start <= ee & ee <= end) | (es <= start & start <= ee),
                    .(chr, start, end, strand, ord)])
o[exonic, is_ex := TRUE, on = .(chr, start, end, strand, ord)][is.na(is_ex), is_ex := FALSE]
ann <- o[order(ord), if (any(is_ex)) .(ann = "Exonic", m = ord[is_ex][1]) else .(ann = "Intronic", m = ord[.N]),
         by = .(chr, start, end, strand)]

# GTEx value per transcript coordinates + strand: first overlapping GTEx record in file order, geometric mean as the
# indexer computes it (left-to-right double product, then ^ (1 / n)).
gavg <- function(s) { v <- as.numeric(strsplit(s, ",", fixed = TRUE)[[1]]); v <- v[!is.na(v)]; Reduce(`*`, v) ^ (1 / length(v)) }
tk <- unique(tx[, .(chr, tstart, tend, strand)])
go <- ovl(tk, gt, c("tstart", "tend"), c("gstart", "gend"), extra = "strand")
gfirst <- go[order(gord), .SD[1], by = .(chr, tstart, tend, strand)][, .(chr, tstart, tend, strand, expr)]
gfirst[, g := vapply(expr, gavg, numeric(1))]
tx[gfirst, g := i.g, on = .(chr, tstart, tend, strand)][is.na(g), g := -1]
ann[tx, g := i.g, on = .(m = ord)]

w <- dcast(ann, chr + start + end ~ strand, value.var = c("ann", "g"))
w <- merge(alu, w, by = c("chr", "start", "end"), all.x = TRUE)
for (k in c("ann_+", "ann_-")) set(w, which(is.na(w[[k]])), k, "Intergenic")
rk <- c(Exonic = 3L, Intronic = 2L, Intergenic = 1L)
w[, strand := fifelse(`ann_+` == `ann_-`,
                      fifelse(`ann_+` == "Intergenic", NA_character_, fifelse(`g_+` > `g_-`, "+", NA_character_)),
                      fifelse(rk[`ann_+`] > rk[`ann_-`], "+", "-"))]
setnames(w, c("ann_+", "ann_-"), c("ann_plus", "ann_minus"))
fwrite(w[, .(chr, start, end, strand, ann_plus, ann_minus)], O, sep = "\t")
print(w[, .N, by = .(strand, ann_plus, ann_minus)][order(-N)])
