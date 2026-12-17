#!/usr/bin/env Rscript
# Per-cell AEI, unstranded samples (Smart-seq2; Roth et al. 2019): RNAEditingIndexer's summing on ONE cmpileup of the
# whole BAM (overlapping mates are resolved within one pileup; pass a nonexistent path as the second cmpileup). SNP
# removal as in aei_own_sum.R. For each mismatch type X>Y each Alu gets a strand: mismatch sites (more X>Y than
# comp(X)>comp(Y) sites -> +, fewer -> -, ties with sites -> +) or RefSeq (the indexer's per-Alu strand,
# references/human/09b_aei_refseq_alu_strand.R). RefSeqThenMMSites (the indexer's default) / MMSitesThenRefSeq set the
# order; - Alus are complemented; Alus without a call contribute the mean of their + and - counts.
#   aei_own_unstranded_sum.R <unit> <cmpileup> <nonexistent> <snp_plus_alu.tsv.gz> <refseq_alu_strand_indexer.tsv.gz> <out.tsv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
U <- a[1]; C1 <- a[2]; C2 <- a[3]; SNP <- a[4]; RS <- a[5]; OUT <- a[6]
B <- c("A", "C", "G", "T"); comp <- c(A = "T", C = "G", G = "C", T = "A")
cols <- c("chr", "rstart", "rend", "pos", "ref", "depth", "A", "C", "G", "T", "other", "low")
rd <- function(f) {
  if (!file.exists(f) || file.size(f) == 0) return(NULL)
  fread(f, header = FALSE, col.names = cols)[, ref := toupper(ref)][ref %in% B, .(chr, rstart, pos, ref, A, C, G, T)]
}
g <- rbind(rd(C1), rd(C2))
# No reads in any Alu (tiny single cells): empty table, so every index is NaN (0/0) instead of an error.
if (is.null(g)) g <- data.table(chr = character(), rstart = integer(), pos = integer(), ref = character(),
                                A = integer(), C = integer(), G = integer(), T = integer())
g <- g[, lapply(.SD, sum), by = .(chr, rstart, pos, ref), .SDcols = B]
snp <- fread(SNP)
g[snp, al := i.al, on = .(chr, pos)][is.na(al), al := ""]
for (b in B) set(g, which(grepl(b, g$al, fixed = TRUE) & g$ref != b & g[[b]] > 0), b, 0L)
g[, al := NULL]

rs <- fread(RS)[strand %in% c("+", "-"), .(chr, rstart = start, refseq = strand)]
alus <- unique(g[, .(chr, rstart)])[rs, refseq := i.refseq, on = .(chr, rstart)]

mms <- c("A2C", "A2G", "A2T", "C2A", "C2G", "C2T", "G2A", "G2C", "G2T", "T2A", "T2C", "T2G")
one <- function(k, meth) {
  f <- substr(k, 1, 1); t <- substr(k, 3, 3); cf <- comp[[f]]; ct <- comp[[t]]
  ms <- g[, .(p = sum(ref == f & get(t) > 0), m = sum(ref == cf & get(ct) > 0)), by = .(chr, rstart)]
  ms[, mm := fifelse(p > m, "+", fifelse(m > p, "-", fifelse(p > 0, "+", NA_character_)))]
  s <- merge(alus, ms[, .(chr, rstart, mm)], by = c("chr", "rstart"), all.x = TRUE)
  s[, s := if (meth == "RefSeqThenMMSites") fcoalesce(refseq, mm) else fcoalesce(mm, refseq)]
  x <- g[s, s := i.s, on = .(chr, rstart)]
  pl <- x[s %in% "+" & ref == f, .(r = sum(get(f)), m = sum(get(t)))]
  mi <- x[s %in% "-" & ref == cf, .(r = sum(get(cf)), m = sum(get(ct)))]
  un <- x[is.na(s), .(r = (sum(get(f)[ref == f]) + sum(get(cf)[ref == cf])) / 2,
                      m = (sum(get(t)[ref == f]) + sum(get(ct)[ref == cf])) / 2)]
  g[, s := NULL]
  r <- pl$r + mi$r + un$r; m <- pl$m + mi$m + un$m
  100 * m / (r + m)
}
res <- rbindlist(lapply(c("RefSeqThenMMSites", "MMSitesThenRefSeq"), function(meth)
  as.data.table(as.list(sapply(mms, one, meth = meth)))[, `:=`(unit = U, method = meth)]))
setcolorder(res, c("unit", "method"))
fwrite(res, OUT, sep = "\t")
print(res[, .(unit, method, A2G, T2C, C2T, G2A)])
