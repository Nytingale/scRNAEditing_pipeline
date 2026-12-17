#!/usr/bin/env Rscript
# Per-cell AEI, stranded samples: RNAEditingIndexer's summing on the two per-strand cmpileups (PileupToCount Q30;
# strand_1 = -f 16 reads, strand_2 = -F 16 reads). At a + strand dbSNP SNV position inside an Alu, reads showing a SNP
# allele other than the genome base are removed. Orientation "forward": strand_2 as +, strand_1 complemented as -;
# "reverse": the opposite. X2Y = 100 * Y / (X + Y), summed over all positions with reference base X; one row per
# orientation (AEI_SUM keeps the sample's). Optional 6th argument: RefSeq single-strand Alu BED (gene_sense_reads).
#   aei_own_sum.R <unit> <strand_1.cmpileup> <strand_2.cmpileup> <snp_plus_alu.tsv.gz> <out.tsv> [refseq_single_strand_alu.bed.gz]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
U <- a[1]; C1 <- a[2]; C2 <- a[3]; SNP <- a[4]; OUT <- a[5]; GS <- if (length(a) >= 6) a[6] else NA
B <- c("A", "C", "G", "T"); comp <- c(A = "T", C = "G", G = "C", T = "A")
cols <- c("chr", "rstart", "rend", "pos", "ref", "depth", "A", "C", "G", "T", "other", "low")
rd <- function(f, s) {
  if (!file.exists(f) || file.size(f) == 0) return(NULL)
  x <- fread(f, header = FALSE, col.names = cols)
  x[, ref := toupper(ref)][ref %in% B, .(chr, rstart, pos, ref, A, C, G, T, file = s)]
}
g <- rbind(rd(C2, 2L), rd(C1, 1L))
# No reads in any Alu (tiny single cells): empty table, so every index is NaN (0/0) instead of an error.
if (is.null(g)) g <- data.table(chr = character(), rstart = integer(), pos = integer(), ref = character(),
                                A = integer(), C = integer(), G = integer(), T = integer(), file = integer())
sense <- c(forward = NA_real_, reverse = NA_real_)
if (!is.na(GS)) {
  gs <- fread(GS, header = FALSE, col.names = c("chr", "start", "end", "gstrand"))[, start := start + 1L]
  setkey(gs, chr, start, end)
  p <- g[, .(chr, start = pos, end = pos, file, reads = A + C + G + T)]
  o <- foverlaps(p, gs, nomatch = 0L)
  sense[["forward"]] <- o[(file == 2L & gstrand == "+") | (file == 1L & gstrand == "-"), sum(reads)]
  sense[["reverse"]] <- o[(file == 1L & gstrand == "+") | (file == 2L & gstrand == "-"), sum(reads)]
  # Roth et al. 2019 Methods: sense pileup = the one where most RefSeq annotations (>= 2/3) are of its strand;
  # counted per covered Alu element (one strand only)
  alu <- unique(g[A + C + G + T > 0, .(chr, start = pos, end = pos, file, rstart)])
  ao <- foverlaps(alu, gs, nomatch = 0L)[, .(ns = uniqueN(gstrand), gstrand = gstrand[1]), by = .(chr, rstart, file)][ns == 1L]
  alu_n <- ao[, .N, by = .(file, gstrand)]
  n_of <- function(f, s) { v <- alu_n[file == f & gstrand == s, N]; if (length(v)) v else 0L }
  alu_cnt <- c(s2_plus = n_of(2L, "+"), s2_minus = n_of(2L, "-"), s1_plus = n_of(1L, "+"), s1_minus = n_of(1L, "-"))
}
snp <- fread(SNP)  # chr, pos, al (string of + strand alleles, e.g. "AG")
g[snp, al := i.al, on = .(chr, pos)]
g[is.na(al), al := ""]
for (b in B) {
  hit <- which(grepl(b, g$al, fixed = TRUE) & g$ref != b & g[[b]] > 0)
  set(g, hit, b, 0L)
}
idx <- function(x) {
  mm <- c("A2C", "A2G", "A2T", "C2A", "C2G", "C2T", "G2A", "G2C", "G2T", "T2A", "T2C", "T2G")
  v <- sapply(mm, function(k) {
    f <- substr(k, 1, 1); t <- substr(k, 3, 3); y <- sum(x[ref == f][[t]]); 100 * y / (sum(x[ref == f][[f]]) + y)
  })
  cv <- sapply(B, function(f) sum(x[ref == f][[f]]))
  c(v, setNames(cv, paste0("RefReads_", B)))
}
res <- rbindlist(lapply(c("forward", "reverse"), function(o) {
  x <- copy(g)
  minus <- if (o == "forward") 1L else 2L
  x[file == minus, `:=`(ref = comp[ref], A = T, C = G, G = C, T = A)]
  as.data.table(as.list(idx(x)))[, `:=`(unit = U, orientation = o)]
}))
setcolorder(res, c("unit", "orientation"))
res[, A2G_share := A2G / (A2C + A2G + A2T + C2A + C2G + C2T)]
res[, gene_sense_reads := sense[orientation]]
res[, indexer_call := if (anyNA(sense)) NA else orientation == names(which.max(sense)) & sense[1] != sense[2]]
if (!is.na(GS)) res[, names(alu_cnt) := as.list(alu_cnt)]
fwrite(res, OUT, sep = "\t")
print(res[, .(unit, orientation, A2G, T2C, C2T, G2A, A2G_share)])
