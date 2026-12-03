#!/usr/bin/env Rscript
# Differential-editing tests for a shard of designs (diffedit_sim.nf). The counts are written in the production
# input format (one row per unit x site with >= min_cov reads, as the cov10 tables users pass to 03A) and tested by
# the production scripts themselves (diff_editing/scripts: differential_editing_{redit,wilcoxon,limma}.R), with
# design_id as the split variable so that each design gets its own BH step, as each cell type does in a real
# analysis. Pooled Fisher (reads summed per group; ignores replicate variation) is added as a secondary comparator.
# Combinations are a second stage: only with --combine (two or more of redit, wilcoxon, limma, chosen after the
# individual methods have been evaluated) is the production differential_editing_cct.R run on those methods' results,
# and CCT with capped components and the Bonferroni minimum added from the same p values.
#
# Usage: diffedit_test.R --counts <tsv[.gz], comma-separated> --de_scripts <dir> --min_cov 10 --min_samples 2
#        --ncores 2 --out pvalues.tsv.gz --runtime runtime.tsv [--ids ids.txt] [--combine redit,limma]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
de <- normalizePath(arg("de_scripts")); min_cov <- as.integer(arg("min_cov", 10))
m <- as.integer(arg("min_samples", 2)); nc <- as.integer(arg("ncores", 1))
cmb <- setdiff(strsplit(arg("combine", ""), ",")[[1]], "")
if (length(cmb) && (length(cmb) < 2 || !all(cmb %in% c("redit", "wilcoxon", "limma"))))
  stop("--combine takes two or more of redit, wilcoxon, limma")

x <- rbindlist(lapply(strsplit(arg("counts"), ",")[[1]], fread))
x[, design_id := as.character(design_id)]
if (!is.null(arg("ids"))) x <- x[design_id %chin% readLines(arg("ids"))]
x <- x[ref_cov + variant_cov >= min_cov]
x[, editing_level := variant_cov / (ref_cov + variant_cov)]
wk <- normalizePath(".")
fwrite(x[, .(design_id, group, site, sample = synthetic_sample, editing_level, ref_cov, variant_cov)],
       "de_input.tsv", sep = "\t")

rt <- list()
run <- function(method, script, args) {
  t0 <- proc.time()[["elapsed"]]
  st <- system2("Rscript", c(file.path(de, script), args), stdout = paste0(method, ".log"), stderr = paste0(method, ".log"))
  rt[[method]] <<- data.table(method = method, seconds = proc.time()[["elapsed"]] - t0, exit = st)
  if (st != 0) stop(method, " failed (exit ", st, "); see ", method, ".log")
}
for (mt in c("redit", "wilcoxon", "limma"))
  run(mt, paste0("differential_editing_", mt, ".R"),
      c(de, wk, "de_input.tsv", "design_id", "group", "A", "B", "sim", m, nc))
# differential_editing_cct.R combines every results_<method> directory it finds, so it gets only the chosen ones
if (length(cmb)) {
  dir.create("combine")
  for (mt in cmb) file.symlink(file.path(wk, paste0("results_", mt)), file.path("combine", paste0("results_", mt)))
  run("cct", "differential_editing_cct.R", c(file.path(wk, "combine"), "sim"))
}

read_method <- function(mt) {
  d <- if (mt == "cct") "combine/results_cct/sim" else file.path(paste0("results_", mt), "sim")
  f <- list.files(d, pattern = "editing\\.tsv$", full.names = TRUE)
  rbindlist(lapply(f, function(ff) {
    y <- fread(ff)
    if (!nrow(y)) return(NULL)
    if (mt == "cct") setnames(y, "p_cct", "p")
    y[, .(design_id = as.character(design_id), site, method = mt, p, fdr = FDR)]
  }))
}
res <- rbindlist(lapply(c("redit", "wilcoxon", "limma", if (length(cmb)) "cct"), read_method))

# Other combinations of the same p values, over the sites in the production CCT output, each followed by one
# BH step per design: CCT with components capped at 0.99 (sensitivity: a component p of 1 otherwise forces the
# combined p to about 1), and the Bonferroni minimum (k x smallest p over the k methods that tested the site;
# valid under any dependence)
if (length(cmb)) {
  cauchy <- function(p, cap = 1) {
    p <- pmin(p[!is.na(p)], cap)
    if (!length(p)) return(NA_real_)
    if (length(p) == 1L) return(p)
    w <- 1 / length(p)
    z <- ifelse(p < 1e-15, w / (p * pi), w * tan((0.5 - p) * pi))
    max(0.5 - atan(sum(z)) / pi, 0)
  }
  comp <- dcast(res[method %chin% cmb], design_id + site ~ method, value.var = "p")
  comp <- comp[res[method == "cct", .(design_id, site)], on = .(design_id, site)]
  pc <- intersect(cmb, names(comp))
  pm <- as.matrix(comp[, ..pc])
  comp[, `:=`(cct_cap = apply(pm, 1, cauchy, cap = 0.99),
              bonfmin = apply(pm, 1, function(p) { p <- p[!is.na(p)]; if (length(p)) min(1, length(p) * min(p)) else NA_real_ }))]
  extra <- melt(comp[, .(design_id, site, cct_cap, bonfmin)], id.vars = c("design_id", "site"),
                variable.name = "method", value.name = "p", variable.factor = FALSE)
  extra[, fdr := p.adjust(p, "BH"), by = .(design_id, method)]
  res <- rbind(res, extra[, .(design_id, site, method, p, fdr)])
}

# Pooled Fisher on the sites the production scripts consider testable (same eligibility as 03A)
el <- x[, .(n_all_A = sum(group == "A"), n_all_B = sum(group == "B"),
            n_nz_A = sum(group == "A" & editing_level > 0), n_nz_B = sum(group == "B" & editing_level > 0),
            vA = sum(variant_cov[group == "A"]), rA = sum(ref_cov[group == "A"]),
            vB = sum(variant_cov[group == "B"]), rB = sum(ref_cov[group == "B"])), by = .(design_id, site)]
el <- el[n_all_A >= m & n_all_B >= m & (n_nz_A >= m | n_nz_B >= m)]
t0 <- proc.time()[["elapsed"]]
el[, p := mapply(function(a1, b1, a2, b2) fisher.test(matrix(c(a1, b1, a2, b2), 2))$p.value, vA, rA, vB, rB)]
el[, fdr := p.adjust(p, "BH"), by = design_id]
rt[["fisher"]] <- data.table(method = "fisher", seconds = proc.time()[["elapsed"]] - t0, exit = 0L)
res <- rbind(res, el[, .(design_id, site, method = "fisher", p, fdr)])

fwrite(res, arg("out"), sep = "\t")
fwrite(cbind(rbindlist(rt), n_designs = uniqueN(x$design_id), n_sites = uniqueN(x[, paste(design_id, site)])),
       arg("runtime"), sep = "\t")
cat(sprintf("%d designs, %d p values\n", uniqueN(x$design_id), nrow(res)))
