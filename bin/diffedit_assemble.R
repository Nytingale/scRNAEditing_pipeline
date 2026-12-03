#!/usr/bin/env Rscript
# Design counts for a shard in read mode (diffedit_sim.nf SPIKE_PILEUP): the QUANTIFY counts of every unit x site,
# with the group-B counts at planted sites replaced by the pileup of the spiked reads. Stops if the pileup of the
# unedited extract does not reproduce the QUANTIFY counts (extraction must be lossless), or if coverage changed.
# Usage: diffedit_assemble.R --empirical empirical_counts.tsv.gz --celltype <ct> --ids ids.txt --truth truth.tsv
#        --assignment assignment.tsv --spiked spiked_counts.tsv --out counts.tsv.gz --check spike_check.tsv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
ids <- readLines(arg("ids"))
emp <- fread(arg("empirical"))[celltype == arg("celltype"), .(unit, site, ref_cov, variant_cov)]
tr <- fread(arg("truth"))[design_id %chin% ids, .(design_id, site, truth)]
asg <- fread(arg("assignment"))[design_id %chin% ids]
sp <- fread(arg("spiked"))[, site := paste0(chr, ":", pos)]

x <- merge(asg, tr, by = "design_id", allow.cartesian = TRUE)
x <- emp[x, on = .(unit, site), nomatch = 0L]
s0 <- dcast(sp, design_id + unit + site ~ version, value.var = c("coverage", "variant_cov"), fill = 0L)
for (cc in c("coverage_sub", "coverage_spiked", "variant_cov_sub", "variant_cov_spiked")) if (!cc %in% names(s0)) s0[, (cc) := 0L]
chk <- x[group == "B" & truth == "alternative"][s0, on = .(design_id, unit, site)]
chk[is.na(ref_cov), `:=`(ref_cov = 0L, variant_cov = 0L)]
# pileup coverage also counts reads with a third base, which QUANTIFY leaves out of ref_cov + variant_cov
chk[, other_cov := coverage_sub - ref_cov - variant_cov]
# above ~1e5 reads mpileup's per-position read cap (-d, which spliced reads spanning the site also fill) is reached
# differently in the full unit BAM and the site extract; allow a small relative difference there
# a single read can also be classed differently between the two pileups (seen at IGK chr2:88,860,908); allow 1 read
chk[, deep := (ref_cov + variant_cov >= 1e5 &
               abs(coverage_sub - ref_cov - variant_cov) <= 0.05 * (ref_cov + variant_cov) &
               abs(variant_cov_sub - variant_cov) <= pmax(5, 0.05 * variant_cov)) |
              (abs(coverage_sub - ref_cov - variant_cov) <= 1 & abs(variant_cov_sub - variant_cov) <= 1)]
chk[, deep := deep & (other_cov < 0 | variant_cov_sub != variant_cov)]
bad_extract <- chk[!deep & (other_cov < 0 | variant_cov_sub != variant_cov)]
chk[deep == TRUE, other_cov := pmax(0L, other_cov)]
bad_cov <- chk[coverage_spiked != coverage_sub]
fwrite(chk[, .(design_id, unit, site, coverage = coverage_sub, other = other_cov, variant_before = variant_cov_sub,
               variant_after = variant_cov_spiked, deep_tolerated = deep)], arg("check"), sep = "\t")
if (nrow(bad_extract)) stop(nrow(bad_extract), " unit-site extracts differ from the QUANTIFY counts")
if (nrow(bad_cov)) stop(nrow(bad_cov), " unit-sites changed coverage after spiking")
s0[chk, on = .(design_id, unit, site), other_cov := i.other_cov]
s0[is.na(other_cov), other_cov := 0L]
x[s0, on = .(design_id, unit, site), `:=`(variant_cov = i.variant_cov_spiked,
                                          ref_cov = i.coverage_spiked - i.variant_cov_spiked - i.other_cov)]
fwrite(x[, .(design_id, synthetic_sample, group, unit, site, ref_cov, variant_cov)], arg("out"), sep = "\t")
cat(sprintf("%d designs, %d unit-site rows, %d spiked\n", uniqueN(x$design_id), nrow(x), nrow(s0)))
