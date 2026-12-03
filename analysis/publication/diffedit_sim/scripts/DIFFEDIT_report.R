#!/usr/bin/env Rscript
# Stage 3 of 4: result tables for one dataset, pooled over cell types, per group size x method.
# Reads : data/<ds>/DIFFEDIT_type1.tsv, DIFFEDIT_per_design.tsv.gz
# Writes: report/<ds>/DIFFEDIT_summary_by_size.tsv, report/<ds>/DIFFEDIT_data_dictionary.tsv
# Usage: Rscript DIFFEDIT_report.R [dataset]   (default obim_rmdup)
suppressPackageStartupMessages(library(data.table))
SCRIPT_DIR = dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
DELIV_DIR = normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)
args = commandArgs(trailingOnly = TRUE)
DATASET = if (length(args) >= 1) args[1] else "obim_rmdup"
D = file.path(DELIV_DIR, "data", DATASET); R = file.path(DELIV_DIR, "report", DATASET)
dir.create(R, recursive = TRUE, showWarnings = FALSE)
rd = function(x) fread(file.path(D, paste0("DIFFEDIT_", x)), colClasses = list(character = "n_per_group"))
SIZE_LEVELS = c("2v2", "3v3", "4v4", "2v3", "2v4", "3v5")

t1 = rd("type1.tsv"); pd = rd("per_design.tsv.gz")
ps = t1[measure == "per_site_score_at_least" | (measure == "per_site_p_below_alpha" & level == 0.05),
        .(null_sites_tested = sum(n), type1 = sum(k) / sum(n)), by = .(n_per_group, method)]
gn = t1[measure == "design_any_discovery_fdr" & level == 0.05,
        .(null_designs = sum(n), null_any_call = sum(k) / sum(n)), by = .(n_per_group, method)]
tested = pd[q == 0.05, .(tested_share = sum(n_tested) / sum(n_sites)), by = .(n_per_group, method)]
al = pd[q == 0.05 & pi1 > 0, .(fdp = mean(fdp), recall = sum(true_disc) / sum(n_alt),
                               precision = fifelse(sum(discoveries) > 0, sum(true_disc) / sum(discoveries), NA_real_)),
        by = .(n_per_group, pi1, method)]
al[, f1 := 2 * precision * recall / (precision + recall)]
al = dcast(al, n_per_group + method ~ paste0("pi", pi1), value.var = c("fdp", "precision", "recall", "f1"))
res = Reduce(function(x, y) merge(x, y, by = c("n_per_group", "method"), all = TRUE), list(ps, gn, tested, al))
res[, n_per_group := factor(n_per_group, levels = SIZE_LEVELS)]
setorder(res, n_per_group, method)
res[, dataset := DATASET]
setcolorder(res, "dataset")
fwrite(res, file.path(R, "DIFFEDIT_summary_by_size.tsv"), sep = "\t")

dd = rbindlist(list(
  list("report/DIFFEDIT_summary_by_size.tsv", "dataset", "Dataset folder name (scripts/DIFFEDIT_datasets.tsv)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "n_per_group", "Units per group, A v B (2v2, 3v3, 4v4 balanced; 2v3, 2v4, 3v5 unequal; sizes vary by dataset)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "method", "Test: redit (REDIT-LLR), wilcoxon, fisher (Fisher's exact on pooled reads), limma, jacusa2 (JACUSA2 call-2)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "null_sites_tested", "Null sites in pi1 = 0 designs that the method tested (has a p value; JACUSA2: reported), summed over cell types and designs."),
  list("report/DIFFEDIT_summary_by_size.tsv", "type1", "Share of those tested null sites with p < 0.05 (JACUSA2: score >= 3)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "null_designs", "Number of pi1 = 0 designs (100 per cell type)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "null_any_call", "Share of pi1 = 0 designs with at least one call at FDR < 0.05 (JACUSA2: score >= 3)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "tested_share", "Share of all design sites (1000 per design) the method tested, over all designs."),
  list("report/DIFFEDIT_summary_by_size.tsv", "fdp_pi0.1, fdp_pi0.3", "Mean false discovery proportion over designs at pi1 = 0.1 / 0.3, calls at FDR < 0.05 (JACUSA2: score >= 3); a design with no calls has FDP 0."),
  list("report/DIFFEDIT_summary_by_size.tsv", "precision_pi*", "Pooled true calls / all calls; NA when the method made no calls."),
  list("report/DIFFEDIT_summary_by_size.tsv", "recall_pi*", "Pooled true calls / planted sites (all planted sites, tested or not)."),
  list("report/DIFFEDIT_summary_by_size.tsv", "f1_pi*", "Harmonic mean of pooled precision and recall."),
  list("data/DIFFEDIT_per_design.tsv.gz", "design_id", "<celltype>-n<A>v<B>-pi<pi1>-s<sim>."),
  list("data/DIFFEDIT_per_design.tsv.gz", "null_tested, null_p05", "Null sites tested, and the share of them with p < 0.05 (JACUSA2: score >= 3)."),
  list("data/DIFFEDIT_per_design.tsv.gz", "q", "FDR level of the call (Benjamini-Hochberg over the design's tested sites); JACUSA2 uses score >= 3 at every q."),
  list("data/DIFFEDIT_per_design.tsv.gz", "n_sites, n_alt, n_tested", "Design sites, planted (alternative) sites, sites tested."),
  list("data/DIFFEDIT_per_design.tsv.gz", "discoveries, false_disc, true_disc", "Calls, calls at null sites, calls at planted sites."),
  list("data/DIFFEDIT_per_design.tsv.gz", "fdp, power, precision, recall, f1", "Per-design false discovery proportion, power (= recall), precision and F1."),
  list("data/DIFFEDIT_type1.tsv", "measure", "per_site_p_below_alpha (tested null sites with p < level), per_site_score_at_least (JACUSA2 score >= level), design_any_discovery_fdr (null designs with any FDR < level call)."),
  list("data/DIFFEDIT_type1.tsv", "n, k, rate, ci_low, ci_high", "Denominator, count, k/n and Wilson 95% interval, per cell type."),
  list("data/DIFFEDIT_power.tsv", "stratum_type, stratum", "delta (planted |change| in pooled editing level), coverage (tertile), baseline_level (pooled editing level bin), all."),
  list("data/DIFFEDIT_jacusa_score.tsv", "score_min", "JACUSA2 score cut-off (call: score >= score_min)."),
  list("data/DIFFEDIT_jacusa_score.tsv", "null_call_rate, power, fdp", "null_called / n_null, alt_called / n_alt, null_called / (null_called + alt_called)."),
  list("data/DIFFEDIT_runtime.tsv", "seconds_per_design", "Wall seconds of the method's shards divided by the designs they ran.")
))
setnames(dd, c("table", "column", "definition"))
fwrite(dd, file.path(R, "DIFFEDIT_data_dictionary.tsv"), sep = "\t")
cat("report written to", R, "\n")
