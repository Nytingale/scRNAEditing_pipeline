#!/usr/bin/env Rscript

# Differential-editing simulation (R1.M4, R2.minor1): every panel of the analysis, for one dataset.
#
# THE ARGUMENT THE PANELS MAKE, in order:
#   (A) with no planted differences, how often a method calls a null site     -> per-site type I error
#   (B) and how often it calls ANYTHING in a no-difference design             -> global-null any-discovery rate
#   (C) with planted differences, how many of its FDR < 0.05 calls are false  -> empirical FDR
#   (D) the precision / recall / F1 that the original Fig. 5c reported        -> pooled PRF
#   (E) and how power depends on the size of the planted change               -> power by delta
#   (*) (A)-(E) stacked: the supplementary figure
# Supplementary panels, not in the combined figure: (F) type I error per cell type, (G) power by coverage,
# (H) power by baseline editing level, (I) null p-value QQ, (J) JACUSA2 score cut-off, (K) runtime.
# A second combined figure redraws the result in the layout of the original Fig. 5b/c: (L) grid, (M) PRF by method.
#
# Every panel except (F) and (I) pools the dataset's populations (octopus: 7 cell types; lung TME: region x cell
# type), 100 designs per population x size x pi1.
# JACUSA2 call-2 reports a score, not a p value; it is called at score >= 3 (as in the original manuscript)
# wherever the other methods are called at p < alpha or FDR < q.
#
# Every rate is drawn on a fixed 0-100% (or 0-1) axis so panels and datasets compare by eye; the exceptions are
# the QQ plot (-log10 p) and runtime (seconds), which are not rates.
#
# Reads : data/<ds>/DIFFEDIT_*.tsv[.gz]   (DIFFEDIT_prep_data.sh)
# Writes: figures/<ds>/DIFFEDIT_*.svg      (SVG only)
#         source_data/<ds>/DIFFEDIT_*.source_data.tsv, *.sources.tsv, figure_source_map.tsv
#
# Usage: Rscript DIFFEDIT_sim_plot.R [dataset]   (default obim_rmdup; datasets: scripts/DIFFEDIT_datasets.tsv)

SCRIPT_DIR = dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
DELIV_DIR  = normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)
REPO_DIR   = normalizePath(file.path(DELIV_DIR, "..", ".."), mustWork = FALSE)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scales) })
source(file.path(REPO_DIR, "plotting", "plotting_functions.R"))
script_id = "publication/diffedit_sim/scripts/DIFFEDIT_sim_plot.R"

args = commandArgs(trailingOnly = TRUE)
DATASET = if (length(args) >= 1) args[1] else "obim_rmdup"
DATA_DIR = file.path(DELIV_DIR, "data", DATASET)
FIG_DIR  = file.path(DELIV_DIR, "figures", DATASET)
SRC_DIR  = file.path(DELIV_DIR, "source_data", DATASET)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dat_file = function(x) file.path(DATA_DIR, paste0("DIFFEDIT_", x))
rd = function(x) fread(dat_file(x), colClasses = list(character = "n_per_group"))

save_figure = function(plot, stem, width, height, sources, data, grid = "y") {
  save_panel(plot, file.path(FIG_DIR, stem), width = width, height = height, sources = sources, data = data,
             grid = grid, script = script_id, sidecar_dir = SRC_DIR)
}

BASE_SIZE = 13
Q0 = 0.05
# balanced designs by size, then the unequal ones
SIZE_LEVELS = c("2v2", "3v3", "4v4", "2v3", "2v4", "3v5")
METHOD_KEYS = names(label_de_method)
fm = function(d) {
  d = d[method %in% METHOD_KEYS]
  keys = intersect(METHOD_KEYS, unique(d$method))
  d[, Method := factor(relabel(method, label_de_method), levels = relabel(keys, label_de_method))]
  if ("n_per_group" %in% names(d)) d[, n_per_group := factor(n_per_group, levels = SIZE_LEVELS)]
  d
}
wilson = function(k, n, z = 1.96) {
  p = k / n; den = 1 + z^2 / n
  ctr = (p + z^2 / (2 * n)) / den; hw = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(pmax(0, ctr - hw), pmin(1, ctr + hw))
}
pi_lab = function(x) sprintf("%s%% planted sites", round(100 * x))
# row strips are narrow, so the same label on two lines
pi_lab2 = function(x) sprintf("%s%% planted\nsites", round(100 * x))
pct = label_percent(accuracy = 1)
x_size = "Units per group (A v B)"

# Dodged bars per method with 95% interval whiskers; one geometry for every bar panel.
BAR_DODGE = position_dodge(0.85)
method_bars = function(ci = TRUE) {
  list(geom_col(position = BAR_DODGE, width = 0.85, colour = "grey20", linewidth = 0.15),
       if (ci) geom_errorbar(aes(ymin = ci_low, ymax = ci_high), position = BAR_DODGE, width = 0.35, linewidth = 0.3),
       scale_fill_manual_cvd(values = cmap_de_method, name = NULL))
}
y_pct = scale_y_continuous(labels = pct, limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02)))
y_01 = scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02)))
ref_line = function(y) geom_hline(yintercept = y, linetype = 2, colour = "grey30", linewidth = 0.4)

t1 = rd("type1.tsv")
JSCORE = t1[measure == "per_site_score_at_least", unique(level)]
JRULE = sprintf("JACUSA2: score \u2265 %s", JSCORE)
pd = rd("per_design.tsv.gz")
pw = rd("power.tsv")

# (A) Per-site type I error ----
# Figure: share of null sites called at p < 0.05 in the pi1 = 0 designs (no planted sites), pooled over cell
#         types, by group size.
# Reads : data/<ds>/DIFFEDIT_type1.tsv (per_site_p_below_alpha at alpha 0.05; per_site_score_at_least)
# Writes: figures/<ds>/DIFFEDIT_bar_type1_error.svg
#
# Reading it: a calibrated test reaches the dashed 5% line. Bars are pooled site counts with Wilson 95%
# intervals. Only tested sites count (a site with no p value is not in the denominator). JACUSA2 has no p value,
# so its bar is the share of null sites at score >= 3: the call rule a user would apply, not a p-value
# calibration. limma is liberal at 2v2 and Fisher's test at every size, because Fisher's test pools reads and
# ignores between-replicate variation.

dat.a = t1[(measure == "per_site_p_below_alpha" & level == 0.05) | measure == "per_site_score_at_least",
           .(n = sum(n), k = sum(k)), by = .(n_per_group, method, measure)]
dat.a[, rate := k / n][, c("ci_low", "ci_high") := wilson(k, n)]
dat.a[, call_rule := fifelse(measure == "per_site_score_at_least", paste("score >=", JSCORE), "p < 0.05")]
dat.a = fm(dat.a)
p.a = ggplot(dat.a, aes(n_per_group, rate, fill = Method)) +
  method_bars() + ref_line(0.05) + y_pct +
  labs(title = "Per-site type I error",
       subtitle = paste0("0% planted sites, p < 0.05 (", JRULE, ")"),
       x = x_size, y = "Null sites called") +
  theme_manuscript(base_size = BASE_SIZE) + grid_y
save_figure(p.a, "DIFFEDIT_bar_type1_error", 6.5, 3.5, dat_file("type1.tsv"), dat.a)

# (B) Global-null any-discovery rate ----
# Figure: share of pi1 = 0 designs (no planted sites) in which a method makes at least one FDR < 0.05 call,
#         pooled over cell types.
# Reads : data/<ds>/DIFFEDIT_type1.tsv (design_any_discovery_fdr, q 0.05)
# Writes: figures/<ds>/DIFFEDIT_bar_global_null_any_discovery.svg
#
# Reading it: under the global null, Benjamini-Hochberg at q controls this rate at q, so a calibrated method
# stays at or below the dashed 5% line. JACUSA2 (score >= 3, no multiplicity control) makes a call in essentially
# every no-difference design, and Fisher's test in most; REDIT-LLR almost never does. Wilcoxon can never reach
# FDR < 0.05 because its exact p value cannot go below 2 / choose(nA + nB, nA).

dat.b = t1[measure == "design_any_discovery_fdr" & level == Q0, .(n = sum(n), k = sum(k)), by = .(n_per_group, method)]
dat.b[, rate := k / n][, c("ci_low", "ci_high") := wilson(k, n)]
dat.b = fm(dat.b)
p.b = ggplot(dat.b, aes(n_per_group, rate, fill = Method)) +
  method_bars() + ref_line(Q0) + y_pct +
  labs(title = "Calls under the global null",
       subtitle = paste0("0% planted sites, FDR < 0.05 (", JRULE, ")"),
       x = x_size, y = "Null designs with a call") +
  theme_manuscript(base_size = BASE_SIZE) + grid_y
save_figure(p.b, "DIFFEDIT_bar_global_null_any_discovery", 6.5, 3.5, dat_file("type1.tsv"), dat.b)

# (C) Empirical FDR ----
# Figure: mean false discovery proportion of FDR < 0.05 calls in designs with planted differences
#         (pi1 = 0.1 and 0.3), pooled over cell types, by group size.
# Reads : data/<ds>/DIFFEDIT_per_design.tsv.gz (q 0.05, pi1 > 0)
# Writes: figures/<ds>/DIFFEDIT_bar_empirical_fdr.svg
#
# Reading it: the FDR is the expected FDP, so a method controlling FDR at 5% stays at or below the dashed line.
# Whiskers are mean +/- 1.96 SE over the 700 designs per size. A design with no calls has FDP 0 (Wilcoxon,
# every design). The FDP is lower at pi1 = 0.3 for every method simply because more of the sites are true.

dat.c = pd[q == Q0 & pi1 > 0, .(n_designs = .N, mean_fdp = mean(fdp), se = sd(fdp) / sqrt(.N)),
           by = .(n_per_group, pi1, method)]
dat.c[, `:=`(ci_low = pmax(0, mean_fdp - 1.96 * se), ci_high = pmin(1, mean_fdp + 1.96 * se), pi1_lab = pi_lab(pi1))]
dat.c = fm(dat.c)
p.c = ggplot(dat.c, aes(n_per_group, mean_fdp, fill = Method)) +
  method_bars() + ref_line(Q0) + y_pct +
  facet_wrap(~ pi1_lab, nrow = 1) +
  labs(title = "Empirical false discovery rate", subtitle = paste0("Mean FDP of FDR < 0.05 calls (", JRULE, ")"),
       x = x_size, y = "Mean FDP") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y
save_figure(p.c, "DIFFEDIT_bar_empirical_fdr", 13, 3.5, dat_file("per_design.tsv.gz"), dat.c)

# (D) Precision, recall and F1 ----
# Figure: pooled precision, recall and F1 of FDR < 0.05 calls, by group size, at pi1 = 0.1 and 0.3.
# Reads : data/<ds>/DIFFEDIT_per_design.tsv.gz (q 0.05, pi1 > 0)
# Writes: figures/<ds>/DIFFEDIT_bar_precision_recall_f1.svg
#
# Reading it: the measures the original manuscript's Fig. 5c reported, now on real reads with replicates.
# Pooled over designs: precision = true calls / all calls, recall = true calls / planted sites, F1 their harmonic
# mean. Recall counts every planted site, tested or not, so it includes the sites a method cannot test at all.
# Wilcoxon makes no calls, so it has no precision or F1. JACUSA2's recall FALLS with n because its coverage filter
# (-c 10) applies to every replicate, so larger designs test fewer sites. No interval: these are pooled ratios.

dat.d = pd[q == Q0 & pi1 > 0, .(true_disc = sum(true_disc), discoveries = sum(discoveries), n_alt = sum(n_alt)),
           by = .(n_per_group, pi1, method)]
dat.d[, `:=`(Precision = fifelse(discoveries > 0, true_disc / discoveries, NA_real_), Recall = true_disc / n_alt)]
dat.d[, F1 := 2 * Precision * Recall / (Precision + Recall)]
dat.d = melt(dat.d, measure.vars = c("Precision", "Recall", "F1"), variable.name = "metric", value.name = "score")
dat.d = fm(dat.d[!is.na(score)])[, pi1_lab := pi_lab2(pi1)]
p.d = ggplot(dat.d, aes(n_per_group, score, fill = Method)) +
  method_bars(ci = FALSE) + y_01 +
  facet_grid(pi1_lab ~ metric) +
  labs(title = "Precision, recall and F1", subtitle = paste0("FDR < 0.05 calls, pooled over designs (", JRULE, ")"),
       x = x_size, y = "Score") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y
save_figure(p.d, "DIFFEDIT_bar_precision_recall_f1", 13, 4.6, dat_file("per_design.tsv.gz"), dat.d)

# (E) Power by planted change ----
# Figure: share of planted sites called at FDR < 0.05, by the size of the planted change |delta|, per group size.
# Reads : data/<ds>/DIFFEDIT_power.tsv (stratum_type delta, q 0.05, pi1 0.1 and 0.3)
# Writes: figures/<ds>/DIFFEDIT_bar_power_by_delta.svg
#
# Reading it: delta is the absolute change planted in group B's pooled editing level (binomial thinning of reads).
# Power is pooled over cell types (k = power x n per cell type, summed) with Wilson 95% intervals. Power at
# delta = 0.05 is low for every method at these sample sizes; only changes of 0.2 or more are found reliably.

dat.e = pw[q == Q0 & stratum_type == "delta", .(n_alt = sum(n_alt), k = sum(round(power * n_alt))),
           by = .(n_per_group, pi1, method, delta = as.numeric(stratum))]
dat.e[, power := k / n_alt][, c("ci_low", "ci_high") := wilson(k, n_alt)]
dat.e = fm(dat.e)[, `:=`(pi1_lab = pi_lab2(pi1), delta_lab = factor(format(delta, nsmall = 2)))]
p.e = ggplot(dat.e, aes(delta_lab, power, fill = Method)) +
  method_bars() + y_pct +
  facet_grid(pi1_lab ~ n_per_group) +
  labs(title = "Power by planted change", subtitle = paste0("Planted sites called at FDR < 0.05 (", JRULE, ")"),
       x = expression("Planted change in pooled editing level, |" * Delta * "|"), y = "Power") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_figure(p.e, "DIFFEDIT_bar_power_by_delta", 13, 5.4, dat_file("power.tsv"), dat.e)

# (*) Combined figure ----
# Figure: (A) and (B) side by side, then (C), (D) and (E) stacked; one legend, under (E).
# Every row is 13 in wide; heights are the heights the panels were saved at.

no_leg = theme(legend.position = "none")
row.ab = cowplot::plot_grid(p.a + no_leg, p.b + no_leg, nrow = 1, labels = c("a", "b"), label_size = 20)
p.panel = cowplot::plot_grid(row.ab, p.c + no_leg, p.d + no_leg, p.e, ncol = 1, rel_heights = c(3.5, 3.5, 4.6, 5.4),
                             labels = c("", "c", "d", "e"), label_size = 20)
save_figure(p.panel, "DIFFEDIT_panel_simulation", 13, 17,
            dat_file(c("type1.tsv", "per_design.tsv.gz", "power.tsv")),
            rbindlist(list(a = dat.a, b = dat.b, c = dat.c, d = dat.d, e = dat.e), fill = TRUE, idcol = "panel"))

# (F) Type I error per cell type ----
# Figure: (A) without pooling, one facet per cell type.
# Reads : data/<ds>/DIFFEDIT_type1.tsv
# Writes: figures/<ds>/DIFFEDIT_bar_type1_error_by_celltype.svg
#
# Reading it: the method ordering in (A) holds in every cell type, so pooling does not hide a cell type that
# behaves differently. Intervals are the per-cell-type Wilson intervals from the evaluation.

dat.f = fm(t1[(measure == "per_site_p_below_alpha" & level == 0.05) | measure == "per_site_score_at_least"])
p.f = ggplot(dat.f, aes(n_per_group, rate, fill = Method)) +
  method_bars() + ref_line(0.05) + y_pct +
  facet_wrap(~ celltype, nrow = 2) +
  labs(title = "Per-site type I error by cell type",
       subtitle = paste0("0% planted sites: null sites with p < 0.05 (", JRULE, ")"),
       x = x_size, y = "Null sites called") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_figure(p.f, "DIFFEDIT_bar_type1_error_by_celltype", 14, 7, dat_file("type1.tsv"), dat.f)

# (G, H) Power by coverage and by baseline editing level ----
# Figure: as (E), with sites split by coverage tertile (G) or by their baseline pooled editing level (H), pi1 = 0.1.
# Reads : data/<ds>/DIFFEDIT_power.tsv
# Writes: figures/<ds>/DIFFEDIT_bar_power_by_coverage.svg, DIFFEDIT_bar_power_by_baseline_level.svg
#
# Reading it: power rises with coverage for every method. Near the bounds of the editing level the planted change
# is forced in one direction (up from 0, down from 1), so the baseline strata also differ in direction.

strata = list(coverage = list(lev = c("low", "mid", "high"), x = "Site coverage tertile", t = "coverage"),
              baseline_level = list(lev = c("<0.05", "0.05-0.2", "0.2-0.5", ">=0.5"), x = "Baseline pooled editing level",
                                    t = "baseline editing level"))
for (st in names(strata)) {
  s = strata[[st]]
  dd = pw[q == Q0 & stratum_type == st & pi1 == 0.1, .(n_alt = sum(n_alt), k = sum(round(power * n_alt))),
          by = .(n_per_group, pi1, method, stratum)]
  dd[, power := k / n_alt][, c("ci_low", "ci_high") := wilson(k, n_alt)]
  dd = fm(dd)[, stratum := factor(stratum, levels = s$lev)]
  pp = ggplot(dd, aes(stratum, power, fill = Method)) +
    method_bars() + y_pct +
    facet_wrap(~ n_per_group, nrow = 1) +
    labs(title = paste("Power by", s$t), subtitle = paste0("Planted sites called at FDR < 0.05, 10% planted sites (", JRULE, ")"),
         x = s$x, y = "Power") +
    theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_figure(pp, paste0("DIFFEDIT_bar_power_by_", st), 13, 4.5, dat_file("power.tsv"), dd)
}

# (I) Null p-value QQ ----
# Figure: observed against expected null p-value quantiles (pi1 = 0), per cell type and group size, -log10 scale.
# Reads : data/<ds>/DIFFEDIT_null_pvalues.tsv.gz
# Writes: figures/<ds>/DIFFEDIT_line_null_qq.svg
#
# Reading it: a calibrated test follows the diagonal; above it is anti-conservative. Wilcoxon's exact p values are
# discrete with a floor at 2 / choose(nA + nB, nA), hence the steps. JACUSA2 is absent: it reports no p value.
# A QQ plot is a line by construction, and its axes are -log10 p, not rates, so it keeps both.

dat.i = fm(rd("null_pvalues.tsv.gz")[pi1 == 0])
dat.i[, `:=`(neglog_expected = -log10(expected), neglog_observed = -log10(observed))]
p.i = ggplot(dat.i, aes(neglog_expected, neglog_observed, colour = Method)) +
  geom_abline(linetype = 2, colour = "grey40") + geom_step() +
  facet_grid(n_per_group ~ celltype) +
  scale_colour_manual_cvd(values = cmap_de_method, name = NULL) +
  labs(title = "Null p-value QQ", subtitle = "0% planted sites",
       x = expression("Expected " * -log[10](p)), y = expression("Observed " * -log[10](p))) +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_both
save_figure(p.i, "DIFFEDIT_line_null_qq", 16, 11, dat_file("null_pvalues.tsv.gz"), dat.i, grid = "both")

# (J) JACUSA2 score cut-off ----
# Figure: JACUSA2 call-2 null call rate, power and pooled false discovery fraction against the score cut-off,
#         pooled over cell types, coloured by group size.
# Reads : data/<ds>/DIFFEDIT_jacusa_score.tsv
# Writes: figures/<ds>/DIFFEDIT_line_jacusa2_score_cutoff.svg
#
# Reading it: the dashed line is the cut-off used everywhere else (score >= 3, as in the original manuscript).
# Raising the cut-off trades power for fewer false calls; JACUSA2 is reported at its published rule rather than
# at a cut-off tuned on this simulation. False discovery fraction = null calls / all calls, pooled over designs.
# Power and false discovery fraction are undefined at pi1 = 0. Kept as lines: x is a continuous cut-off sweep.

js = rd("jacusa_score.tsv")
dat.j = js[, .(n_null = sum(n_null), null_called = sum(null_called), n_alt = sum(n_alt), alt_called = sum(alt_called)),
           by = .(n_per_group, pi1, score_min)]
dat.j[, `:=`(`Null sites\ncalled` = null_called / n_null,
             Power = fifelse(n_alt > 0, alt_called / n_alt, NA_real_),
             `False discovery\nfraction` = fifelse(n_alt > 0 & null_called + alt_called > 0,
                                                  null_called / (null_called + alt_called), NA_real_))]
dat.j = melt(dat.j, measure.vars = c("Null sites\ncalled", "Power", "False discovery\nfraction"),
             variable.name = "metric", value.name = "rate")[!is.na(rate)]
dat.j[, `:=`(n_per_group = factor(n_per_group, levels = SIZE_LEVELS), pi1_lab = pi_lab(pi1))]
p.j = ggplot(dat.j, aes(score_min, rate, colour = n_per_group)) +
  geom_vline(xintercept = JSCORE, linetype = 2, colour = "grey40") +
  geom_line() + geom_point(size = 1.2) +
  facet_grid(metric ~ pi1_lab) +
  scale_colour_manual_cvd(values = cmap_de_size, name = x_size) +
  scale_x_log10(breaks = sort(unique(dat.j$score_min))) + y_pct +
  labs(title = "JACUSA2 call-2 by score cut-off", subtitle = "Call: score \u2265 cut-off; pooled over designs",
       x = "Score cut-off", y = NULL) +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_both
save_figure(p.j, "DIFFEDIT_line_jacusa2_score_cutoff", 11, 8, dat_file("jacusa_score.tsv"), dat.j, grid = "both")

# (K) Runtime ----
# Figure: wall seconds per design for each method, over all designs of the grid.
# Reads : data/<ds>/DIFFEDIT_runtime.tsv
# Writes: figures/<ds>/DIFFEDIT_bar_runtime.svg
#
# Reading it: JACUSA2 re-reads the BAMs for every design; the other tests share one pileup of counts and run on
# those, so the comparison is per design as a user would run each tool, not per CPU instruction.

dat.k = fm(fread(dat_file("runtime.tsv")))
dat.k[, Method := factor(Method, levels = dat.k[order(seconds_per_design), as.character(Method)])]
p.k = ggplot(dat.k, aes(seconds_per_design, Method, fill = Method)) +
  geom_col(width = 0.65, colour = "grey20", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f s", seconds_per_design)), hjust = -0.15, size = 4) +
  scale_fill_manual_cvd(values = cmap_de_method, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(title = "Runtime", x = "Wall seconds per design", y = NULL) +
  theme_manuscript(base_size = BASE_SIZE) + grid_x
save_figure(p.k, "DIFFEDIT_bar_runtime", 6.5, 3.5, dat_file("runtime.tsv"), dat.k, grid = "x")

# (L) Original-style grid ----
# Figure: the layout of the original manuscript's Fig. 5b. Rows are group sizes; the first column ("No change",
#         boxed) is the share of all design sites called in designs with 0% planted sites, i.e. the false
#         positive rate; the other columns are the share of planted sites called at each planted change |delta|
#         in designs with 10% planted sites, i.e. power. Calls at FDR < 0.05 (JACUSA2: score >= 3).
# Reads : data/<ds>/DIFFEDIT_per_design.tsv.gz (pi1 0), data/<ds>/DIFFEDIT_power.tsv (delta, pi1 0.1)
# Writes: figures/<ds>/DIFFEDIT_bar_grid_called_sites.svg
#
# Reading it: the original compared editing-level clusters, so each off-diagonal cell had every site changed and
# the effect size came from the cluster pair. Here the effect size is the planted |delta|, so the triangle becomes
# a rectangle: same-cluster diagonal -> "No change" column, cluster pairs -> |delta| columns. The red dotted line
# (0.05) is drawn in the "No change" column only, as the original drew its FDR line in the diagonal cells. Both
# denominators count every site, tested or not, as the original's "proportion of significant sites out of 1000".
# Whiskers are 95% intervals (no change: mean +/- 1.96 SE over the 700 designs; |delta|: Wilson on pooled
# counts), not the original's +/- SD: power by |delta| was saved pooled per cell type, not per design.

nc = pd[q == Q0 & pi1 == 0, .(share = discoveries / n_sites), by = .(n_per_group, method, design_id)]
nc = nc[, .(rate = mean(share), se = sd(share) / sqrt(.N), n = .N), by = .(n_per_group, method)]
nc[, `:=`(ci_low = pmax(0, rate - 1.96 * se), ci_high = pmin(1, rate + 1.96 * se), column = "No change")]
pwd = pw[q == Q0 & stratum_type == "delta" & pi1 == 0.1, .(n = sum(n_alt), k = sum(round(power * n_alt))),
         by = .(n_per_group, method, delta = as.numeric(stratum))]
pwd[, rate := k / n][, c("ci_low", "ci_high") := wilson(k, n)]
pwd[, column := sprintf("|\u0394| = %s", format(delta, nsmall = 2))]
dat.l = fm(rbind(nc[, .(n_per_group, method, column, rate, ci_low, ci_high, n)],
                 pwd[, .(n_per_group, method, column, rate, ci_low, ci_high, n)]))
dat.l[, column := factor(column, levels = c("No change", sort(unique(pwd$column))))]
box.l = unique(dat.l[column == "No change", .(n_per_group, column)])[, `:=`(lo = -Inf, hi = Inf, cut = Q0)]
p.l = ggplot(dat.l, aes(Method, rate, fill = Method)) +
  geom_rect(data = box.l, aes(xmin = lo, xmax = hi, ymin = lo, ymax = hi), inherit.aes = FALSE,
            fill = NA, colour = "black", linewidth = 1.4) +
  geom_col(width = 0.8, colour = "grey20", linewidth = 0.15) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.3, linewidth = 0.3) +
  geom_hline(data = box.l, aes(yintercept = cut), colour = de_threshold_colour, linetype = 3, linewidth = 0.7) +
  facet_grid(n_per_group ~ column, switch = "y") +
  scale_fill_manual_cvd(values = cmap_de_method, name = "Method") + y_01 +
  labs(title = "Sites called at FDR < 0.05", subtitle = paste0("No change: 0% planted sites; |\u0394|: 10% planted sites (", JRULE, ")"),
       x = "Method", y = "Proportion of sites called (units per group, A v B)") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), strip.placement = "outside",
        legend.position = "right")
save_figure(p.l, "DIFFEDIT_bar_grid_called_sites", 9, 9,
            dat_file(c("per_design.tsv.gz", "power.tsv")), dat.l)

# (M) Original-style precision, recall and F1 ----
# Figure: the layout of the original Fig. 5c: precision, recall and F1 per method, pooled over every design of
#         every group size, at 10% and 30% planted sites side by side.
# Reads : data/<ds>/DIFFEDIT_per_design.tsv.gz (q 0.05, pi1 > 0)
# Writes: figures/<ds>/DIFFEDIT_bar_strategy_precision_recall_f1.svg
#
# Reading it: as the original, x is the method ("strategy"). There is no union or intersection: only REDIT-LLR
# controls the FDR, so there is nothing to combine. Wilcoxon makes no calls, so it has recall 0 and no precision or F1.

dat.m = pd[q == Q0 & pi1 > 0, .(true_disc = sum(true_disc), discoveries = sum(discoveries), n_alt = sum(n_alt)),
           by = .(pi1, method)]
dat.m[, `:=`(Precision = fifelse(discoveries > 0, true_disc / discoveries, NA_real_), Recall = true_disc / n_alt)]
dat.m[, F1 := 2 * Precision * Recall / (Precision + Recall)]
dat.m = melt(dat.m, measure.vars = c("Precision", "Recall", "F1"), variable.name = "metric", value.name = "score")
dat.m = fm(dat.m[!is.na(score)])[, pi1_lab := factor(pi_lab2(pi1))]
p.m = ggplot(dat.m, aes(Method, score, fill = Method)) +
  geom_col(width = 0.8, colour = "grey20", linewidth = 0.15) +
  facet_grid(pi1_lab ~ metric) +
  scale_fill_manual_cvd(values = cmap_de_method, guide = "none") + y_01 +
  labs(title = "Precision, recall and F1", subtitle = "All group sizes pooled", x = "Strategy", y = "Score") +
  theme_manuscript(base_size = BASE_SIZE, facets = TRUE) + grid_y +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
save_figure(p.m, "DIFFEDIT_bar_strategy_precision_recall_f1", 5.5, 6, dat_file("per_design.tsv.gz"), dat.m)

# (**) Original-style combined figure ----
# Figure: (L) on the left and (M) top right, the method legend under (M), as in the original Fig. 5b/c.

leg = cowplot::get_legend(p.l)
right = cowplot::plot_grid(p.m, leg, NULL, ncol = 1, rel_heights = c(6, 2, 1), labels = c("b", "", ""), label_size = 20)
p.panel2 = cowplot::plot_grid(p.l + theme(legend.position = "none"), right, nrow = 1, rel_widths = c(8, 5.5),
                              labels = c("a", ""), label_size = 20)
save_figure(p.panel2, "DIFFEDIT_panel_original_style", 13.5, 9,
            dat_file(c("per_design.tsv.gz", "power.tsv")),
            rbindlist(list(a = dat.l, b = dat.m), fill = TRUE, idcol = "panel"))

# (S) Simulation schematic ----
# Figure: how one simulated experiment is made and scored, left to right: real units -> draw a design ->
#         plant differences in group B -> run every test -> score the calls.
# Reads : data/<ds>/DIFFEDIT_run_manifest.tsv (n, pi1, delta, simulations, sites_per_design, pseudorep_k / min_cells),
#         data/<ds>/DIFFEDIT_unit_summary.tsv (donors, units per donor, populations), scripts/DIFFEDIT_datasets.tsv
# Writes: figures/<ds>/DIFFEDIT_schematic_simulation.svg
#
# Reading it: every number is read from the run manifest, unit summary and dataset registry. Two layouts, chosen by
# pseudorep_k: k > 1 (octopus) splits each animal's cells into k pseudo-replicates and pairs A/B within an animal,
# drawn as two animal rows with a 3v3 example; k = 1 (lung TME) has one unit per patient per population
# (region x cell type), so a design draws distinct patients from one region, drawn as one patient row with a 2v3
# example. The site grid shows 100 of the 1,000 sites at 10% planted.

mf = fread(dat_file("run_manifest.tsv"), sep = "\t", header = TRUE, fill = TRUE)
par = function(k) mf[field == "param" & key == k, value][1]
n_sims = as.integer(par("simulations")); n_sites = as.integer(par("sites_per_design"))
pi_txt = paste0(paste(round(100 * as.numeric(strsplit(par("pi1"), ",")[[1]])), collapse = ", "), "%")
dl = as.numeric(strsplit(par("delta"), ",")[[1]])
k_rep = as.integer(par("pseudorep_k")); min_cells = as.integer(par("pseudorep_min_cells"))
us = fread(dat_file("unit_summary.tsv"))
reg = fread(file.path(SCRIPT_DIR, "DIFFEDIT_datasets.tsv"))[dataset == DATASET]
don_w = reg$donor_word; pop_w = reg$population_word
des = fread(dat_file("designs.tsv.gz"), select = c("design_id", "celltype"))
n_designs = nrow(des)
# populations with at least one design (others have too few donors for any size)
don_per_pop = us[celltype %in% des$celltype, .(n = uniqueN(donor)), by = celltype]
n_pop = nrow(don_per_pop)
n_don = max(don_per_pop$n)
# group sizes as run, in figure order: balanced on one line, unequal on the next
sz = trimws(strsplit(par("n"), ",")[[1]])
sz = ifelse(grepl("v", sz), sz, paste0(sz, "v", sz))
sz = c(intersect(SIZE_LEVELS, sz), setdiff(sz, SIZE_LEVELS))
bal = sz[sapply(strsplit(sz, "v"), function(z) z[1] == z[2])]
size_txt = paste(c(paste(bal, collapse = ", "), paste(setdiff(sz, bal), collapse = ", ")), collapse = "\n")

if (k_rep > 1) {
  # units: animal rows x pseudo-replicate squares; a 3v3 example paired within animal
  u_per = us[, .N, by = .(celltype, donor)][, median(N)]
  U = CJ(s = seq_len(min(n_don, 2)), u = seq_len(min(u_per, 5)))
  U[, `:=`(x = 2 + (u - 1) * 4, y = 40 - (s - 1) * 9)]
  pick = data.table(s = c(1, 1, 1, 1, 2, 2), u = c(1, 2, 3, 4, 2, 5), grp = c("A", "B", "A", "B", "A", "B"))
  ex_lab = "example: 3v3"
  row_lab = unique(U[, .(y, lab = paste(tools::toTitleCase(don_w), s))])
  sq_w = 3.2; txt_y = 24
  step1 = sprintf("Per %s: %d %ss x %d\npseudo-replicate units\n(its cells split at random);\n%d %ss",
                  pop_w, n_don, don_w, u_per, n_pop, pop_w)
  step2 = sprintf("2n units; A/B pairs\nwithin an %s\n\n%s", don_w, size_txt)
} else {
  # units: one square per patient in one population; a 2v3 example from distinct patients
  U = data.table(s = 1, u = seq_len(n_don))[, `:=`(x = 2 + (u - 1) * 3.5, y = 40)]
  pick = data.table(s = 1, u = c(1, 2, 4, 5, 6), grp = c("A", "B", "B", "A", "B"))[u <= n_don]
  ex_lab = "example: 2v3"
  row_lab = data.table(y = numeric(0), lab = character(0))
  sq_w = 3; txt_y = 33
  step1 = sprintf("Per %s\n(region x cell type):\none unit per %s\n(all its cells, \u2265 %d)\n\n%d %ss;\n%d with all %d %ss",
                  pop_w, don_w, min_cells, n_pop, pop_w, sum(don_per_pop$n == n_don), n_don, don_w)
  step2 = sprintf("2n distinct %ss\nfrom one %s,\nsplit into A and B\n\n%s", don_w, pop_w, size_txt)
}
U2 = merge(copy(U)[, x := x + 34], pick, by = c("s", "u"), all.x = TRUE)[is.na(grp), grp := "unused"]
U[, grp := "unused"]
# sites: 10 x 10 grid, 10% planted
S = CJ(i = 1:10, j = 1:10)[, `:=`(x = 64 + (i - 1) * 2.1, y = 46 - (j - 1) * 2.1)]
set.seed(3); S[, grp := "null"][sample(.N, 10), grp := "planted"]
# reads at one planted site in a B unit, before and after an upward change (3/10 -> 5/10 edited)
R = rbind(data.table(k = 1:10, col = 0, allele = c(rep("edited", 3), rep("ref", 7))),
          data.table(k = 1:10, col = 1, allele = c(rep("edited", 5), rep("ref", 5))))
R[, `:=`(x = 92 + col * 11, y = 46 - (k - 1) * 1.6)]
mchips = data.table(Method = factor(relabel(c("redit", "wilcoxon", "fisher", "limma", "jacusa2"), label_de_method),
                                    levels = relabel(METHOD_KEYS, label_de_method)))[, y := 46 - (.I - 1) * 4.6]
# dark chips get white text
mchips[, ink := fifelse(Method %in% c("Wilcoxon", "limma", "JACUSA2"), "white", "black")]

hdr = data.table(x = c(10, 44, 84, 120, 143), y = 55,
                 lab = c("1  Real units", "2  Draw a design", "3  Plant differences", "4  Test", "5  Score"))
arr = data.table(x = c(21.5, 55.5, 109, 127), xend = c(26.5, 60.5, 113, 131), y = 38, yend = 38)
txt = data.table(
  x = c(10, 44, 84, 120, 143), y = c(txt_y, txt_y, 22, 22, 47),
  lab = c(step1, step2,
          sprintf("%s candidate sites; %s planted\nPlanted: group B's pooled editing level\nmoved by |\u0394| = %s\n(binomial thinning of B's reads)",
                  format(n_sites, big.mark = ","), pi_txt, paste(format(dl, nsmall = 2), collapse = ", ")),
          "Counts per unit:\nREDIT-LLR, Wilcoxon,\nFisher's, limma\n\nReplicate BAMs:\nJACUSA2 call-2",
          sprintf("Call: FDR < 0.05\n(JACUSA2: score \u2265 %s)\n\nNull site called\n= false positive\nPlanted site called\n= true positive\n\nType I error, FDR,\nprecision, recall,\nF1, power", JSCORE)))

p.s = ggplot() +
  geom_text(data = hdr, aes(x, y, label = lab), fontface = "bold", size = 4.6) +
  geom_tile(data = U, aes(x, y, fill = grp), width = sq_w, height = 6, colour = "grey40", linewidth = 0.3) +
  geom_text(data = row_lab, aes(x = 0, y = y, label = lab), hjust = 1, size = 3.3) +
  geom_tile(data = U2, aes(x, y, fill = grp), width = sq_w, height = 6, colour = "grey40", linewidth = 0.3) +
  geom_text(data = U2[grp != "unused"], aes(x, y, label = grp), colour = "white", fontface = "bold", size = 3.6) +
  annotate("text", x = 44, y = 46, label = ex_lab, size = 3.1, colour = "grey30") +
  geom_tile(data = S, aes(x, y, fill = grp), width = 1.8, height = 1.8) +
  annotate("text", x = 73.5, y = 24.8, label = sprintf("100 of %s sites; pink = planted", format(n_sites, big.mark = ",")), size = 3.1) +
  annotate("text", x = 97.5, y = 49.3, label = "B reads at a planted site; dark = edited", size = 3.1) +
  geom_tile(data = R, aes(x, y, fill = allele), width = 8, height = 1.2) +
  annotate("text", x = c(92, 103), y = 29, label = c("before", "after"), size = 3.1) +
  annotate("text", x = c(92, 103), y = 25.6, label = c("3/10 edited", "5/10 edited"), size = 2.9, colour = "grey30") +
  annotate("segment", x = 96.6, xend = 98.4, y = 39, yend = 39, arrow = arrow(length = unit(0.12, "cm"))) +
  geom_label(data = mchips, aes(x = 120, y = y, label = Method, fill = Method, colour = ink), size = 3.6,
             linewidth = 0.2, label.padding = unit(0.25, "lines")) +
  scale_colour_identity() +
  geom_segment(data = arr, aes(x, y, xend = xend, yend = yend), linewidth = 0.8,
               arrow = arrow(length = unit(0.25, "cm"), type = "closed")) +
  geom_text(data = txt, aes(x, y, label = lab), size = 3.4, lineheight = 1.05, vjust = 1) +
  annotate("text", x = 72, y = 2, size = 3.6, fontface = "italic",
           label = sprintf("Repeated %d times per %s x group size x planted share: %s simulated experiments",
                           n_sims, pop_w, format(n_designs, big.mark = ","))) +
  scale_fill_manual_cvd(values = c(cmap_de_schematic, cmap_de_method), guide = "none") +
  coord_cartesian(xlim = c(-6, 152), ylim = c(0, 57), clip = "off") +
  theme_void()
if (k_rep == 1) {
  # patient numbers: inside the empty squares, under the drawn design
  p.s = p.s + geom_text(data = U, aes(x, y, label = u), size = 3.2, colour = "grey30") +
    geom_text(data = U2, aes(x, y - 4.3, label = u), size = 2.8, colour = "grey30") +
    annotate("text", x = 10, y = 46, label = sprintf("%ss in one %s", tools::toTitleCase(don_w), pop_w),
             size = 3.1, colour = "grey30")
}
src.s = rbindlist(list(units = U, design = U2, sites = S, reads = R), fill = TRUE, idcol = "layer")
save_figure(p.s, "DIFFEDIT_schematic_simulation", 15, 5,
            c(dat_file(c("run_manifest.tsv", "unit_summary.tsv", "designs.tsv.gz")),
              file.path(SCRIPT_DIR, "DIFFEDIT_datasets.tsv")), src.s, grid = "none")

cat("figures written to", FIG_DIR, "\n")
