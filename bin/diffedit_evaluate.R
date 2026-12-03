#!/usr/bin/env Rscript
# Operating characteristics of the differential-editing tests (diffedit_sim.nf). Inputs are the per-design p values
# from TEST and the truth / design tables from DESIGNS. With --combine (the methods chosen for combination after
# the individual methods were evaluated), the original manuscript's comparators are added over those methods: union
# and intersection = site called by any / all of them at FDR < q, each with its own BH (no FDR control).
# Sites not tested by a method (production eligibility) count as not discovered; power is over all planted sites.
# Optional JACUSA2 call-2 scores (--jacusa, from JACUSA2_CALL2): a site is called when score >= --jacusa_score (3, as in
# the original manuscript), the same call at every q; tested = reported (coverage filter passed). JACUSA2 has no p
# value, so its per-site type I rate is the rate of calls among null sites and it is absent from null_pvalues.tsv.
#
# Outputs (in --outdir):
#   per_design.tsv   design x method x q: discoveries, false / true discoveries, FDP, power, precision, recall, F1,
#                    null p < 0.05 rate
#   prf.tsv          precision, recall and F1 by celltype x n x pi1 x method x q, pooled over designs (sums of true /
#                    false discoveries, as in the original Fig. 5c) and as means of per-design values
#   type1.tsv        null-only designs (pi1 = 0): per-site rate of p < alpha (Clopper-Pearson CI, sites treated as
#                    independent) and the design-level rate of >= 1 discovery at FDR < q (= FWER when pi1 = 0)
#   fdr.tsv          mean FDP across designs (pi1 > 0) with a t interval, by celltype x n x pi1 x method x q
#   power.tsv        power at FDR < q by |delta|, coverage tertile and baseline level bin
#   null_pvalues.tsv quantiles of null p values per celltype x n x method (for QQ plots)
#   runtime.tsv      seconds per method summed over shards
#   jacusa_score.tsv (with --jacusa) null call rate and power of JACUSA2 over a range of score cut-offs
# Usage: diffedit_evaluate.R --pvalues a.tsv.gz,... --truth t1.tsv,... --designs d1.tsv,... --runtime r1.tsv,...
#        --q 0.05,0.1 --alpha 0.05,0.01 [--combine redit,limma] [--jacusa j1.tsv.gz,... --jacusa_score 3]
#        --outdir <dir>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
rd <- function(k) rbindlist(lapply(strsplit(arg(k), ",")[[1]], fread), fill = TRUE)
qs <- as.numeric(strsplit(arg("q", "0.05,0.1"), ",")[[1]])
alphas <- as.numeric(strsplit(arg("alpha", "0.05,0.01"), ",")[[1]])
od <- arg("outdir", "."); dir.create(od, showWarnings = FALSE, recursive = TRUE)

pv <- rd("pvalues"); tr <- rd("truth"); ds <- rd("designs"); rt <- rd("runtime")
tr[, q := NULL]  # thinning probability; q below is the FDR level
pv[, design_id := as.character(design_id)]; tr[, design_id := as.character(design_id)]
ds[, design_id := as.character(design_id)]
cmb <- setdiff(strsplit(arg("combine", ""), ",")[[1]], "")
comparators <- if (length(cmb) >= 2) c("union", "intersection") else character()
jthr <- as.numeric(arg("jacusa_score", "3"))
jc <- if (nzchar(arg("jacusa", ""))) rd("jacusa") else data.table(design_id = character(), site = character(), method = character(), score = numeric())
jc[, design_id := as.character(design_id)]
methods <- c(unique(pv$method), unique(jc$method), comparators)
tr <- ds[, .(design_id, celltype, n_per_group, pi1, sim_id)][tr, on = "design_id"]
tr[, delta_bin := factor(ifelse(truth == "null", "null", format(delta)), levels = c("null", sort(unique(format(delta[truth != "null"])))))]

# one row per design x site x method (all methods, untested = NA)
grid <- CJ(i = seq_len(nrow(tr)), method = setdiff(methods, comparators))
full <- cbind(tr[grid$i], method = grid$method)
full <- pv[, .(design_id, site, method, p, fdr)][full, on = .(design_id, site, method)]
full <- jc[, .(design_id, site, method, score)][full, on = .(design_id, site, method)]
full[, `:=`(jcall = !is.na(score) & score >= jthr, scored = method %chin% unique(jc$method))]
calls <- rbindlist(lapply(qs, function(q) {
  y <- full[, .(design_id, site, method, q = q, called = fifelse(scored, jcall, !is.na(fdr) & fdr < q),
                tested = fifelse(scored, !is.na(score), !is.na(p)))]
  b <- y[method %chin% cmb]
  u <- if ("union" %in% comparators) b[, .(method = "union", called = any(called), tested = any(tested)), by = .(design_id, site, q)]
  n <- if ("intersection" %in% comparators) b[, .(method = "intersection", called = all(called), tested = all(tested)), by = .(design_id, site, q)]
  rbind(y, u, n, use.names = TRUE)
}))
calls <- tr[, .(design_id, site, celltype, n_per_group, pi1, sim_id, truth, delta, delta_bin, cov_tertile, level_bin)][calls, on = .(design_id, site)]

per_design <- calls[, .(n_sites = .N, n_alt = sum(truth == "alternative"), n_tested = sum(tested),
                        discoveries = sum(called), false_disc = sum(called & truth == "null"),
                        true_disc = sum(called & truth == "alternative")),
                    by = .(design_id, celltype, n_per_group, pi1, sim_id, method, q)]
f1 <- function(pr, rc) fifelse(!is.na(pr) & !is.na(rc) & pr + rc > 0, 2 * pr * rc / (pr + rc), NA_real_)
per_design[, `:=`(fdp = fifelse(discoveries > 0, false_disc / discoveries, 0),
                  power = fifelse(n_alt > 0, true_disc / n_alt, NA_real_),
                  precision = fifelse(discoveries > 0, true_disc / discoveries, NA_real_))]
per_design[, `:=`(recall = power, f1 = f1(precision, power))]
nullp <- rbind(full[truth == "null" & !is.na(p), .(null_tested = .N, null_p05 = mean(p < 0.05)), by = .(design_id, method)],
               full[truth == "null" & scored & !is.na(score), .(null_tested = .N, null_p05 = mean(jcall)), by = .(design_id, method)])
per_design <- nullp[per_design, on = .(design_id, method)]
fwrite(per_design, file.path(od, "per_design.tsv"), sep = "\t")

prf <- per_design[pi1 > 0, .(n_designs = .N, true_disc = sum(true_disc), false_disc = sum(false_disc), n_alt = sum(n_alt),
                             mean_precision = mean(precision, na.rm = TRUE), mean_recall = mean(recall),
                             mean_f1 = mean(fifelse(is.na(f1), 0, f1))),
                  by = .(celltype, n_per_group, pi1, method, q)]
prf[, `:=`(precision = fifelse(true_disc + false_disc > 0, true_disc / (true_disc + false_disc), NA_real_),
           recall = true_disc / n_alt)]
prf[, f1 := f1(precision, recall)]
setcolorder(prf, c("celltype", "n_per_group", "pi1", "method", "q", "precision", "recall", "f1"))
fwrite(prf, file.path(od, "prf.tsv"), sep = "\t")

cp <- function(x, n) if (n == 0) c(NA_real_, NA_real_) else binom.test(x, n)$conf.int[1:2]
t1 <- rbindlist(lapply(alphas, function(al) full[pi1 == 0 & truth == "null" & !is.na(p),
  .(alpha = al, n_tests = .N, n_reject = sum(p < al), n_designs = uniqueN(design_id)), by = .(celltype, n_per_group, method)]))
t1 <- rbind(t1, full[pi1 == 0 & truth == "null" & scored & !is.na(score),
  .(alpha = jthr, n_tests = .N, n_reject = sum(jcall), n_designs = uniqueN(design_id)), by = .(celltype, n_per_group, method)])
t1[, rate := n_reject / n_tests]
t1[, c("ci_low", "ci_high") := as.data.table(t(mapply(cp, n_reject, n_tests)))]
fw <- per_design[pi1 == 0, .(n_designs = .N, any_discovery = sum(discoveries > 0)), by = .(celltype, n_per_group, method, q)]
fw[, rate := any_discovery / n_designs]
fw[, c("ci_low", "ci_high") := as.data.table(t(mapply(cp, any_discovery, n_designs)))]
t1[, measure := fifelse(method %chin% unique(jc$method), "per_site_score_at_least", "per_site_p_below_alpha")]
fwrite(rbind(t1[, .(measure, celltype, n_per_group, method, level = alpha, n = n_tests, k = n_reject, rate, ci_low, ci_high)],
             fw[, .(measure = "design_any_discovery_fdr", celltype, n_per_group, method, level = q, n = n_designs, k = any_discovery, rate, ci_low, ci_high)]),
       file.path(od, "type1.tsv"), sep = "\t")

tci <- function(x) if (length(x) < 2 || sd(x) == 0) c(mean(x), mean(x)) else t.test(x)$conf.int[1:2]
fdr <- per_design[pi1 > 0, .(n_designs = .N, mean_fdp = mean(fdp), ci_low = tci(fdp)[1], ci_high = tci(fdp)[2],
                             mean_power = mean(power), mean_discoveries = mean(discoveries)),
                  by = .(celltype, n_per_group, pi1, method, q)]
fwrite(fdr, file.path(od, "fdr.tsv"), sep = "\t")

alt <- calls[truth == "alternative"]
pw <- rbind(
  alt[, .(stratum_type = "delta", stratum = as.character(delta_bin), n_alt = .N, power = mean(called)), by = .(celltype, n_per_group, pi1, method, q, delta_bin)][, delta_bin := NULL],
  alt[, .(stratum_type = "coverage", stratum = cov_tertile, n_alt = .N, power = mean(called)), by = .(celltype, n_per_group, pi1, method, q, cov_tertile)][, cov_tertile := NULL],
  alt[, .(stratum_type = "baseline_level", stratum = level_bin, n_alt = .N, power = mean(called)), by = .(celltype, n_per_group, pi1, method, q, level_bin)][, level_bin := NULL],
  alt[, .(stratum_type = "all", stratum = "all", n_alt = .N, power = mean(called)), by = .(celltype, n_per_group, pi1, method, q)])
pw[, `:=`(ci_low = mapply(function(p, n) cp(round(p * n), n)[1], power, n_alt),
          ci_high = mapply(function(p, n) cp(round(p * n), n)[2], power, n_alt))]
fwrite(pw, file.path(od, "power.tsv"), sep = "\t")

pr <- c(seq(0.001, 0.01, 0.001), seq(0.02, 1, 0.01))
nq <- full[truth == "null" & !is.na(p), .(expected = pr, observed = quantile(p, pr, names = FALSE, type = 1), n = .N),
           by = .(celltype, n_per_group, pi1, method)]
fwrite(nq, file.path(od, "null_pvalues.tsv"), sep = "\t")

if (nrow(jc)) {
  js <- full[scored == TRUE]
  sw <- rbindlist(lapply(c(1, 2, 3, 5, 10, 20, 50), function(s) js[, .(score_min = s,
    n_null = sum(truth == "null"), null_called = sum(truth == "null" & !is.na(score) & score >= s),
    n_alt = sum(truth == "alternative"), alt_called = sum(truth == "alternative" & !is.na(score) & score >= s)),
    by = .(celltype, n_per_group, pi1, method)]))
  sw[, `:=`(null_call_rate = null_called / n_null, power = fifelse(n_alt > 0, alt_called / n_alt, NA_real_),
            fdp = fifelse(null_called + alt_called > 0, null_called / (null_called + alt_called), NA_real_))]
  fwrite(sw, file.path(od, "jacusa_score.tsv"), sep = "\t")
}

fwrite(rt[, .(seconds = sum(seconds), n_shards = .N, n_designs = sum(n_designs)), by = method][, seconds_per_design := seconds / n_designs],
       file.path(od, "runtime.tsv"), sep = "\t")
cat("evaluated", uniqueN(per_design$design_id), "designs x", length(methods), "methods\n")
