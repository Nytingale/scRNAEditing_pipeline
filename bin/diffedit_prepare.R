#!/usr/bin/env Rscript
# Empirical unit x site counts for diffedit_sim.nf. A unit is one donor x cell-type pseudobulk (or one
# pseudo-replicate of a donor). Combines the per-unit strand-aware pileups (QUANTIFY) with the units sheet and
# describes every site per cell type: coverage tertile and pooled editing level, used to stratify power.
#
# Usage: diffedit_prepare.R --units units.csv --counts <dir of <unit>.counts.tsv> --min_cov 10 --min_samples 2
#        --out empirical_counts.tsv.gz --sites_out site_strata.tsv --units_out unit_summary.tsv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
min_cov <- as.integer(arg("min_cov", 10)); m <- as.integer(arg("min_samples", 2))

units <- fread(arg("units"))
stopifnot(all(c("unit", "donor", "stratum", "celltype") %in% names(units)), !anyDuplicated(units$unit))
files <- list.files(arg("counts"), pattern = "\\.counts\\.tsv$", full.names = TRUE)
dt <- rbindlist(lapply(files, function(f) {
  x <- fread(f, select = c("chr", "pos", "ref", "coverage", "variant_cov"))
  x[, unit := sub("\\.counts\\.tsv$", "", basename(f))]
  x[coverage > 0]
}))
miss <- setdiff(units$unit, unique(dt$unit))
if (length(miss)) cat("units without any covered site:", paste(miss, collapse = ", "), "\n")
dt <- merge(dt, units[, .(unit, donor, stratum, celltype)], by = "unit")
dt[, `:=`(site = paste0(chr, ":", pos), ref_cov = coverage - variant_cov)]
setcolorder(dt, c("celltype", "unit", "donor", "stratum", "site", "chr", "pos", "ref", "ref_cov", "variant_cov", "coverage"))
setorder(dt, celltype, chr, pos, unit)
fwrite(dt, arg("out"), sep = "\t")

# Sites observable in a design need >= min_samples units per group with >= min_cov reads, so a site is kept
# for a cell type when >= 2 * min_samples units cover it
st <- dt[coverage >= min_cov, .(n_units_cov = .N, median_cov = as.numeric(median(coverage)),
                                pooled_level = sum(variant_cov) / sum(coverage),
                                n_units_edited = sum(variant_cov > 0L)), by = .(celltype, site, chr, pos, ref)]
st <- st[n_units_cov >= 2L * m]
st[, cov_tertile := {
  b <- unique(quantile(median_cov, c(0, 1/3, 2/3, 1), names = FALSE))
  if (length(b) < 4L) rep("all", .N) else as.character(cut(median_cov, b, labels = c("low", "mid", "high"), include.lowest = TRUE))
}, by = celltype]
st[, level_bin := cut(pooled_level, c(-Inf, 0.05, 0.2, 0.5, Inf), labels = c("<0.05", "0.05-0.2", "0.2-0.5", ">=0.5"), right = FALSE)]
fwrite(st, arg("sites_out"), sep = "\t")

us <- dt[, .(n_sites_any = .N, n_sites_cov = sum(coverage >= min_cov), median_cov = as.numeric(median(coverage)),
             pooled_level = sum(variant_cov) / sum(coverage)), by = .(celltype, unit, donor, stratum)]
fwrite(us[order(celltype, unit)], arg("units_out"), sep = "\t")
cat(sprintf("%d units, %d cell types, %d unit-site rows; %d cell-type sites covered (>= %d reads) in >= %d units\n",
            uniqueN(dt$unit), uniqueN(dt$celltype), nrow(dt), nrow(st), min_cov, 2L * m))
