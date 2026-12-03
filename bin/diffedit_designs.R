#!/usr/bin/env Rscript
# Plasmode designs for one cell type (diffedit_sim.nf). Every design draws 2n real units without replacement and
# splits them into groups A and B in pairs from the same stratum (disease state, or donor for pseudo-replicates), so
# stratum differences cancel between the groups; pairs across strata are used only when within-stratum pairs run
# out (recorded per design). Null sites keep the units' real counts. At a fraction pi1 of the sites, a known
# difference delta in pooled editing is planted in group B by binomial thinning of reads: edited reads are added
# (each unedited read of a B unit becomes edited with probability q = delta / (1 - p_B)) or removed (each edited read
# becomes unedited with q = delta / p_B), p_B being the pooled level of the B units. Coverage is unchanged and the
# units keep their own heterogeneity. The direction is random unless only one is possible.
# Group sizes: "3" is 3 vs 3; "2v4" is an unequal design, with the smaller size drawn as within-stratum pairs and the
# larger group's extra units taken one at a time from the stratum with the most units left. Which group is the larger
# is random per design (planted changes are always in B). n_per_group holds the label ("3v3", "2v4").
#
# Usage: diffedit_designs.R --empirical empirical_counts.tsv.gz --strata site_strata.tsv --celltype <ct>
#        --n 2,3,4,2v4,3v5 --pi1 0,0.1,0.3 --delta 0.05,0.1,0.2,0.3 --simulations 100 --sites 1000
#        --min_cov 10 --min_samples 2 --seed 8787 --mode read|count --outdir <dir>
# Writes designs.tsv, assignment.tsv, truth.tsv, skipped.tsv and, with --mode count, counts.tsv.gz.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
num <- function(k, d) as.numeric(strsplit(arg(k, d), ",", fixed = TRUE)[[1]])
ct <- arg("celltype")
# design seeds depend on the cell-type name (not its position), so a run on a subset of cell types reproduces the
# designs of the full run; pi1 enters by its position in --pi1
ct_key <- { u <- utf8ToInt(ct); sum(u * seq_along(u)) }
sizes <- lapply(strsplit(strsplit(arg("n", "3,4,5"), ",", fixed = TRUE)[[1]], "v", fixed = TRUE), as.integer)
sizes <- lapply(sizes, function(s) if (length(s) == 1L) c(s, s) else sort(s))
stopifnot(all(vapply(sizes, function(s) length(s) == 2L && all(!is.na(s) & s >= 1L), TRUE)))
pi1_values <- num("pi1", "0,0.1,0.3,1")
delta_values <- num("delta", "0.05,0.1,0.2,0.3")
n_sims <- as.integer(arg("simulations", 100)); n_sites <- as.integer(arg("sites", 1000))
min_cov <- as.integer(arg("min_cov", 10)); m <- as.integer(arg("min_samples", 2))
seed <- as.integer(arg("seed", 8787)); mode <- arg("mode", "read"); od <- arg("outdir", ".")
stopifnot(mode %in% c("read", "count"), all(delta_values > 0 & delta_values <= 0.5), all(pi1_values >= 0 & pi1_values <= 1))
dir.create(od, showWarnings = FALSE, recursive = TRUE)

emp <- fread(arg("empirical"))[celltype == ct]
strata <- fread(arg("strata"))[celltype == ct]
units <- unique(emp[, .(unit, stratum)])[order(unit)]
ct_safe <- gsub("[^A-Za-z0-9]", "", ct)
setkey(emp, unit)

# n pairs of units; within-stratum pairs first (strata drawn in proportion to the pairs they can still give), then
# `extra` more units for one group from the strata with the most units left
draw_pairs <- function(n, extra = 0L) {
  left <- lapply(split(units$unit, units$stratum), function(u) u[sample.int(length(u))])
  A <- B <- character(); cross <- 0L
  while (length(A) < n) {
    k <- vapply(left, length, 1L) %/% 2L
    if (any(k > 0L)) {
      s <- names(k)[k > 0L]; s <- if (length(s) == 1L) s else sample(s, 1L, prob = k[k > 0L])
      p <- left[[s]][1:2]; left[[s]] <- left[[s]][-(1:2)]
    } else {
      s <- names(left)[vapply(left, length, 1L) > 0L]
      if (length(s) < 2L) return(NULL)
      s <- sample(s, 2L); p <- c(left[[s[1]]][1], left[[s[2]]][1])
      left[[s[1]]] <- left[[s[1]]][-1]; left[[s[2]]] <- left[[s[2]]][-1]; cross <- cross + 1L
    }
    if (runif(1) < 0.5) p <- rev(p)
    A <- c(A, p[1]); B <- c(B, p[2])
  }
  if (extra > 0L) {
    X <- character()
    for (i in seq_len(extra)) {
      k <- vapply(left, length, 1L)
      if (!any(k > 0L)) return(NULL)
      s <- names(k)[k == max(k)]; s <- if (length(s) == 1L) s else sample(s, 1L)
      X <- c(X, left[[s]][1]); left[[s]] <- left[[s]][-1]
    }
    if (runif(1) < 0.5) A <- c(A, X) else B <- c(B, X)
  }
  list(A = A, B = B, cross = cross)
}

des <- list(); asg <- list(); tru <- list(); cnt <- list(); skip <- list(); id <- 0L
for (sz in sizes) {
  n <- sz[1]; extra <- sz[2] - sz[1]; nl <- sprintf("%dv%d", sz[1], sz[2])
  if (sum(sz) > nrow(units)) {
    skip[[length(skip) + 1L]] <- data.table(celltype = ct, n_per_group = nl, reason = sprintf("%d units < %d", nrow(units), sum(sz)))
    next
  }
  for (pi_idx in seq_along(pi1_values)) for (sim in seq_len(n_sims)) {
    pi1 <- pi1_values[pi_idx]
    # balanced designs keep the seed formula of the balanced-only generator
    size_key <- if (extra == 0L) 97 * n else 97 * n + 9973 * sz[2]
    this_seed <- as.integer((seed + 1009 * sim + size_key + 7919 * pi_idx + 100003 * ct_key) %% .Machine$integer.max)
    set.seed(this_seed)
    pr <- draw_pairs(n, extra)
    did <- sprintf("%s-n%s-pi%s-s%03d", ct_safe, nl, format(pi1), sim)
    if (is.null(pr)) { skip[[length(skip) + 1L]] <- data.table(celltype = ct, n_per_group = nl, reason = "no pairs"); next }
    nA <- length(pr$A); nB <- length(pr$B)
    au <- data.table(design_id = did, unit = c(pr$A, pr$B), group = rep(c("A", "B"), c(nA, nB)),
                     synthetic_sample = c(sprintf("A%02d", seq_len(nA)), sprintf("B%02d", seq_len(nB))))
    x <- emp[J(au$unit), nomatch = 0L][au, on = "unit", group := i.group]
    obs <- x[coverage >= min_cov, .(nA = sum(group == "A"), nB = sum(group == "B")), by = site][nA >= m & nB >= m]
    cand <- strata[site %chin% obs$site]
    if (!nrow(cand)) { skip[[length(skip) + 1L]] <- data.table(celltype = ct, n_per_group = n, reason = paste(did, "no observable sites")); next }
    tg <- cand[sort(sample.int(.N, min(n_sites, .N)))]
    lev <- x[site %chin% tg$site, .(pA = sum(variant_cov[group == "A"]) / max(1, sum(coverage[group == "A"])),
                                     pB = sum(variant_cov[group == "B"]) / max(1, sum(coverage[group == "B"]))), by = site]
    tg <- lev[tg, on = "site"]
    n_alt <- as.integer(round(nrow(tg) * pi1))
    tg[, `:=`(truth = "null", delta = 0, direction = 0L, q = 0)]
    if (n_alt > 0L) {
      ai <- sort(sample.int(nrow(tg), n_alt))
      d <- sample(delta_values, n_alt, replace = TRUE)
      dir <- sample(c(-1L, 1L), n_alt, replace = TRUE)
      pB <- tg$pB[ai]
      up_ok <- pB + d <= 1; dn_ok <- pB - d >= 0
      dir <- fifelse(dir == 1L & !up_ok, -1L, fifelse(dir == -1L & !dn_ok, 1L, dir))
      q_alt <- pmin(1, fifelse(dir == 1L, d / (1 - pB), d / pB))
      tg[ai, `:=`(truth = "alternative", delta = d, direction = dir, q = q_alt)]
    }
    id <- id + 1L
    des[[id]] <- data.table(design_id = did, celltype = ct, n_per_group = nl, n_A = nA, n_B = nB, pi1 = pi1, sim_id = sim, seed = this_seed,
                            n_sites = nrow(tg), n_alt = n_alt, n_observable = nrow(cand), cross_stratum_pairs = pr$cross,
                            units_A = paste(pr$A, collapse = ","), units_B = paste(pr$B, collapse = ","))
    asg[[id]] <- au
    tru[[id]] <- tg[, .(design_id = did, site, chr, pos, ref, truth, delta, direction, q, base_level_A = pA,
                        base_level_B = pB, cov_tertile, level_bin, median_cov, pooled_level)]
    if (mode == "count") {
      y <- x[site %chin% tg$site, .(site, unit, group, ref_cov, variant_cov)]
      y <- tg[, .(site, truth, direction, q)][y, on = "site"]
      k <- y$group == "B" & y$truth == "alternative"
      up <- k & y$direction == 1L; dn <- k & y$direction == -1L
      f_up <- rbinom(sum(up), y$ref_cov[up], y$q[up]); f_dn <- rbinom(sum(dn), y$variant_cov[dn], y$q[dn])
      y[up, `:=`(ref_cov = ref_cov - f_up, variant_cov = variant_cov + f_up)]
      y[dn, `:=`(ref_cov = ref_cov + f_dn, variant_cov = variant_cov - f_dn)]
      y <- au[, .(unit, synthetic_sample)][y, on = "unit"]
      cnt[[id]] <- y[, .(design_id = did, synthetic_sample, group, unit, site, ref_cov, variant_cov)]
    }
  }
}
fwrite(rbindlist(des), file.path(od, "designs.tsv"), sep = "\t")
fwrite(rbindlist(asg), file.path(od, "assignment.tsv"), sep = "\t")
fwrite(rbindlist(tru), file.path(od, "truth.tsv"), sep = "\t")
fwrite(rbind(data.table(celltype = character(), n_per_group = character(), reason = character()), rbindlist(skip)),
       file.path(od, "skipped.tsv"), sep = "\t")
if (mode == "count") fwrite(rbindlist(cnt), file.path(od, "counts.tsv.gz"), sep = "\t")
cat(sprintf("%s: %d designs (%d skipped)\n", ct, id, length(skip)))
