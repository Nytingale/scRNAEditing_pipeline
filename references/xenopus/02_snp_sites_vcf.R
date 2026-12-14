#!/usr/bin/env Rscript
# =============================================================================
# 02_snp_sites_vcf.R <genome> <refdir>   (genome = xenTro10 | xenLae10)
# Known-sites VCF for GATK BQSR from the original study's SNP list (annotations/SNP_files/<genome>_SNPs_GRanges.RData;
# positions only): the original WGS VCFs are not available. REF = genome base at the site; ALT is a
# placeholder (a different base: A->G, C->T, G->A, T->C, N skipped) because BaseRecalibrator only masks positions.
# Output <refdir>/<genome>_SNPs.vcf.gz (+ .tbi), sites on the main chromosomes, contigs from <genome>.fa.fai.
# =============================================================================
suppressPackageStartupMessages({ library(GenomicRanges); library(Rsamtools); library(Biostrings); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
g <- args[1]; refdir <- args[2]
base <- Sys.getenv("SCRNA_DIR", ".")  # holds annotations/SNP_files/
e <- new.env(); load(file.path(base, "annotations/SNP_files", paste0(g, "_SNPs_GRanges.RData")), envir = e)
snp <- unique(get(ls(e)[1], envir = e))
fa <- file.path(refdir, paste0(g, ".fa"))
fai <- fread(paste0(fa, ".fai"), header = FALSE, select = 1:2, col.names = c("chr", "len"))
main <- readLines(file.path(refdir, paste0("chrlist_main_chrs_", g, ".txt")))
snp <- snp[as.character(seqnames(snp)) %in% main]
seqlevels(snp) <- intersect(main, seqlevels(snp))
stopifnot(all(end(snp) <= fai$len[match(as.character(seqnames(snp)), fai$chr)]))
snp <- sort(snp)
ref <- as.character(getSeq(FaFile(fa), snp))
alt_map <- c(A = "G", C = "T", G = "A", T = "C")
ref <- toupper(ref)
keep <- ref %in% names(alt_map)
cat(g, ":", length(snp), "sites on main chromosomes;", sum(!keep), "on N / ambiguous bases dropped\n")
dt <- data.table(CHROM = as.character(seqnames(snp))[keep], POS = start(snp)[keep], ID = ".",
                 REF = ref[keep], ALT = alt_map[ref[keep]], QUAL = ".", FILTER = "PASS", INFO = ".")
out <- file.path(refdir, paste0(g, "_SNPs.vcf"))
hdr <- c("##fileformat=VCFv4.2",
         sprintf("##source=scRNAEditing 02_snp_sites_vcf.R from %s_SNPs_GRanges.RData (positions only; ALT placeholder)", g),
         sprintf("##reference=%s", fa),
         sprintf("##contig=<ID=%s,length=%d>", fai$chr, fai$len),
         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
writeLines(hdr, out)
fwrite(dt, out, sep = "\t", append = TRUE, col.names = FALSE, quote = FALSE)
system2("bgzip", c("-f", out)); system2("tabix", c("-f", "-p", "vcf", paste0(out, ".gz")))
cat("wrote", paste0(out, ".gz"), nrow(dt), "sites\n")
