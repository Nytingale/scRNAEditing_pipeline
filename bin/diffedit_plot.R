#!/usr/bin/env Rscript
# ggplot2 figures for diffedit_sim.nf; each PDF has a TSV with the plotted data beside it.
# Usage: diffedit_plot.R --evaldir <EVALUATE outdir> --outdir <dir> [--q 0.05] [--label <dataset>]
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
ev <- arg("evaldir"); od <- arg("outdir", "."); q0 <- as.numeric(arg("q", 0.05)); lab <- arg("label", "")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
# Original manuscript Fig. 5 colours; JACUSA2 as cmap_method in plotting/plotting_functions.R (keep cmap_de_method
# there in sync); CCT, capped CCT and Bonferroni minimum are new
mcols <- c(redit = "#9ECDE9", wilcoxon = "#555555", fisher = "#EFC03B", limma = "#B13A06", jacusa2 = "#6A3FA0",
           union = "#BB8446", intersection = "#EDE590", cct = "#E7298A", cct_cap = "#F4A6C9", bonfmin = "#1B7E8A")
mlab <- c(redit = "REDIT-LLR", wilcoxon = "Wilcoxon", fisher = "Fisher's", limma = "limma", jacusa2 = "JACUSA2",
          union = "Union", intersection = "Intersection", cct = "CCT", cct_cap = "CCT (capped)", bonfmin = "Bonferroni min")
morder <- intersect(names(mcols), unique(fread(file.path(ev, "fdr.tsv"))$method))
th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))
save <- function(p, d, name, w = 9, h = 6) {
  ggsave(file.path(od, paste0(name, ".pdf")), p, width = w, height = h)
  fwrite(d, file.path(od, paste0(name, ".tsv")), sep = "\t")
}
# group sizes ("3v3", "2v4") ordered by total units, then the smaller group
nlev <- function(x) {
  u <- unique(as.character(x)); s <- vapply(strsplit(u, "v", fixed = TRUE), function(z) as.numeric(z)[1:2], numeric(2))
  u[order(colSums(s), s[1, ])]
}
fm <- function(d) {
  d[, method := factor(method, levels = morder)]
  if ("n_per_group" %in% names(d)) d[, n_per_group := factor(n_per_group, levels = nlev(n_per_group))]
  d[!is.na(method)]
}

t1 <- fm(fread(file.path(ev, "type1.tsv")))
if (nrow(t1)) {
  d <- t1[measure == "per_site_p_below_alpha"]
  # JACUSA2 has no p value: its score cut-off call rate is drawn in every alpha panel
  js <- t1[measure == "per_site_score_at_least"]
  ylab <- "fraction of null sites with p < alpha"
  if (nrow(js) && nrow(d)) {
    ylab <- paste0(ylab, " (JACUSA2: score >= ", js$level[1], ")")
    d <- rbind(d, js[, .(level = unique(d$level)), by = setdiff(names(js), "level")], use.names = TRUE)
  }
  p <- ggplot(d, aes(factor(n_per_group), rate, colour = method)) +
    geom_hline(aes(yintercept = level), linetype = 2) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), position = position_dodge(0.6), size = 0.3) +
    facet_grid(paste("alpha =", level) ~ celltype, scales = "free_y") + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = "units per group (A v B)", y = ylab, title = paste(lab, "type I error (pi1 = 0)")) + th
  save(p, d, "type1_error")
  d <- t1[measure == "design_any_discovery_fdr"]
  p <- ggplot(d, aes(factor(n_per_group), rate, colour = method)) +
    geom_hline(aes(yintercept = level), linetype = 2) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), position = position_dodge(0.6), size = 0.3) +
    facet_grid(paste("q =", level) ~ celltype) + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = "units per group (A v B)", y = "fraction of null designs with any FDR < q call", title = paste(lab, "family-wise error under the global null")) + th
  save(p, d, "global_null_any_discovery")
}

fd <- fm(fread(file.path(ev, "fdr.tsv")))
if (nrow(fd)) {
  p <- ggplot(fd, aes(factor(n_per_group), mean_fdp, colour = method)) +
    geom_hline(aes(yintercept = q), linetype = 2) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), position = position_dodge(0.6), size = 0.3) +
    facet_grid(paste("q =", q) + paste("pi1 =", pi1) ~ celltype) + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = "units per group (A v B)", y = "mean false discovery proportion", title = paste(lab, "empirical FDR")) + th
  save(p, fd, "empirical_fdr", h = 8)
  d <- fd[q == q0]
  p <- ggplot(d, aes(mean_fdp, mean_power, colour = method, shape = factor(n_per_group))) +
    geom_vline(xintercept = q0, linetype = 2) + geom_point(size = 2) +
    facet_grid(paste("pi1 =", pi1) ~ celltype) + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = "mean FDP", y = "mean power", shape = "units per group (A v B)", title = paste0(lab, " FDP vs power (FDR < ", q0, ")")) + th
  save(p, d, "fdp_vs_power")
}

pr <- fm(fread(file.path(ev, "prf.tsv")))[q == q0]
if (nrow(pr)) {
  d <- melt(pr[, .(celltype, n_per_group, pi1, method, precision, recall, f1)],
            measure.vars = c("precision", "recall", "f1"), variable.name = "metric", value.name = "score")
  d[, metric := factor(metric, levels = c("precision", "recall", "f1"), labels = c("Precision", "Recall", "F1"))]
  p <- ggplot(d, aes(method, score, fill = method)) + geom_col() +
    facet_grid(paste("pi1 =", pi1) + paste("n =", n_per_group) ~ celltype + metric) +
    scale_fill_manual(values = mcols, labels = mlab) + scale_x_discrete(labels = mlab) + scale_y_continuous(limits = c(0, 1)) +
    labs(x = NULL, y = "score (pooled over designs)", title = paste0(lab, " precision, recall and F1 (FDR < ", q0, ")")) + th +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  save(p, d, "precision_recall_f1", w = 12, h = 9)
}

pw <- fm(fread(file.path(ev, "power.tsv")))[q == q0]
for (st in intersect(c("delta", "coverage", "baseline_level"), unique(pw$stratum_type))) {
  d <- pw[stratum_type == st]
  if (st == "coverage") d[, stratum := factor(stratum, levels = c("low", "mid", "high"))]
  p <- ggplot(d, aes(stratum, power, colour = method, group = method)) +
    geom_line(position = position_dodge(0.4)) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), position = position_dodge(0.4), size = 0.25) +
    facet_grid(paste("pi1 =", pi1) ~ celltype + paste("n =", n_per_group)) + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = c(delta = "|delta| (planted difference in pooled editing level)", coverage = "site coverage tertile",
               baseline_level = "baseline editing level")[[st]],
         y = paste0("power (FDR < ", q0, ")"), title = paste(lab, "power by", gsub("_", " ", st))) + th +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save(p, d, paste0("power_by_", st), w = 12)
}

nq <- fm(fread(file.path(ev, "null_pvalues.tsv")))[pi1 == 0]
if (nrow(nq)) {
  p <- ggplot(nq, aes(-log10(expected), -log10(observed), colour = method)) +
    geom_abline(linetype = 2) + geom_step() +
    facet_grid(paste("n =", n_per_group) ~ celltype) + scale_colour_manual(values = mcols, labels = mlab) +
    labs(x = "expected -log10(p)", y = "observed -log10(p)", title = paste(lab, "null p-value QQ (pi1 = 0)")) + th
  save(p, nq, "null_qq")
}

if (file.exists(file.path(ev, "jacusa_score.tsv"))) {
  js <- fm(fread(file.path(ev, "jacusa_score.tsv")))
  d <- melt(js, id.vars = c("celltype", "n_per_group", "pi1", "method", "score_min"),
            measure.vars = c("null_call_rate", "power", "fdp"), variable.name = "metric", value.name = "rate")[!is.na(rate)]
  d[, metric := factor(metric, levels = c("null_call_rate", "power", "fdp"), labels = c("null sites called", "power", "FDP"))]
  p <- ggplot(d, aes(score_min, rate, colour = factor(n_per_group))) + geom_vline(xintercept = 3, linetype = 2) +
    geom_line() + geom_point(size = 1) + scale_x_log10() +
    facet_grid(metric ~ celltype + paste("pi1 =", pi1), scales = "free_y") +
    labs(x = "JACUSA2 score cut-off (call: score >= cut-off)", y = "rate (pooled over designs)", colour = "units per group (A v B)",
         title = paste(lab, "JACUSA2 call-2 by score cut-off")) + th
  save(p, d, "jacusa_score_cutoff", w = 10, h = 7)
}

rt <- fread(file.path(ev, "runtime.tsv"))
p <- ggplot(rt, aes(reorder(method, seconds_per_design), seconds_per_design, fill = method)) + geom_col() + coord_flip() +
  scale_fill_manual(values = mcols, guide = "none") + scale_x_discrete(labels = mlab) +
  labs(x = NULL, y = "CPU-wall seconds per design", title = paste(lab, "runtime")) + th
save(p, rt, "runtime", w = 5, h = 3)
cat("plots written to", od, "\n")
