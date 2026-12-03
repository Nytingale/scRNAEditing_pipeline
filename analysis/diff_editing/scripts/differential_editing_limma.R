# Differential editing using limma with proper empirical Bayes moderation
# Builds a full sites x samples matrix so eBayes can borrow variance across sites
library(data.table)
library(limma)

args = commandArgs(trailingOnly = T)

scriptdir = args[1]
wkdir = args[2]
input_tbl = args[3]
group_split = args[4]
comparison = args[5]
cond1 = args[6]
cond2 = args[7]
runname = args[8]
nSamples = as.integer(args[9])
ncores = as.integer(args[10])

setwd(wkdir)

read_input = function(file) {
  if (!file.exists(file)) stop("File not found: ", file)
  ext = tolower(tools::file_ext(file))
  if (ext == "rds") {
    obj = readRDS(file)
    if (!is.data.table(obj)) obj = as.data.table(obj)
  } else if (ext %in% c("tsv", "csv", "txt")) {
    obj = fread(file)
  } else {
    stop("Unsupported file type: ", ext)
  }
  return(obj)
}

cts.df = read_input(input_tbl)

required_cols = c(group_split, comparison, "site", "sample",
                  "editing_level", "ref_cov", "variant_cov")
missing_cols = setdiff(required_cols, colnames(cts.df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

outdir = file.path(wkdir, "results_limma", runname)
dir.create(outdir, showWarnings = F, recursive = T)

# Empirical logit from read counts. A pseudocount on the proportion (x + 1e-5) sends every unit with zero edited
# reads to about -11.5 whatever its coverage, so zero / non-zero patterns dominate the means and variances.
empirical_logit = function(alt, ref) log((alt + 0.5) / (ref + 0.5))

safe_log2fc = function(alt2, ref2, alt1, ref1) {
  el2 = alt2 / (alt2 + ref2 + 1e-8)
  el1 = alt1 / (alt1 + ref1 + 1e-8)
  log2((el2 + 1e-8) / (el1 + 1e-8))
}

safe_odds_ratio = function(alt2, ref2, alt1, ref1) {
  (alt2 + 0.5) * (ref1 + 0.5) / ((alt1 + 0.5) * (ref2 + 0.5))
}


for (ct in unique(cts.df[[group_split]])) {

  cat("Processing:", ct, "\n")

  ct.df = cts.df[get(group_split) == ct]
  if (nrow(ct.df) == 0) next

  cond1.df = ct.df[get(comparison) == cond1]
  cond2.df = ct.df[get(comparison) == cond2]

  if (nrow(cond1.df) == 0 | nrow(cond2.df) == 0) {
    cat("Skipping", ct, "- missing condition data\n")
    next
  }

  sites.to.compare = intersect(unique(cond1.df$site), unique(cond2.df$site))
  if (length(sites.to.compare) == 0) {
    cat("Skipping", ct, "- no overlapping sites\n")
    next
  }

  counts = ct.df[
    site %in% sites.to.compare,
    .(n_all = uniqueN(sample),
      n_nz  = uniqueN(sample[editing_level > 0])),
    by = .(site, grp = get(comparison))
  ]

  counts = dcast(counts, site ~ grp, value.var = c("n_all", "n_nz"), fill = 0)

  for (nm in c(cond1, cond2)) {
    for (prefix in c("n_all_", "n_nz_")) {
      col = paste0(prefix, nm)
      if (!col %in% names(counts)) counts[, (col) := 0L]
    }
  }

  col_all1 = paste0("n_all_", cond1)
  col_all2 = paste0("n_all_", cond2)
  col_nz1  = paste0("n_nz_", cond1)
  col_nz2  = paste0("n_nz_", cond2)

  valid.sites = counts[
    get(col_all1) >= nSamples &
    get(col_all2) >= nSamples &
    (get(col_nz1) >= nSamples | get(col_nz2) >= nSamples),
    site
  ]

  ct.df = ct.df[site %in% valid.sites]

  all_sites = unique(ct.df$site)
  if (length(all_sites) == 0) next
  cat("Total sites to test:", length(all_sites), "\n")

  # --- Build sites x samples matrix ---
  all_samples = unique(ct.df$sample)

  ct.df[, elogit := empirical_logit(variant_cov, ref_cov)]
  mat_long = dcast(ct.df, site ~ sample, value.var = "elogit", fill = NA)
  site_ids = mat_long$site
  mat_logit = as.matrix(mat_long[, -1, with = FALSE])
  rownames(mat_logit) = site_ids

  sample_meta = unique(ct.df[, .(sample, group = get(comparison))])
  sample_meta = sample_meta[match(colnames(mat_logit), sample)]

  design = model.matrix(~ 0 + group, data = sample_meta)
  colnames(design) = sub("^group", "", colnames(design))

  if (!all(c(cond1, cond2) %in% colnames(design))) {
    cat("Skipping", ct, "- design matrix missing condition levels\n")
    next
  }

  contrast.matrix = makeContrasts(
    contrasts = paste0(cond2, "-", cond1),
    levels = design
  )

  # lmFit handles NAs per row (fits each site with available samples)
  fit = lmFit(mat_logit, design)
  fit2 = contrasts.fit(fit, contrast.matrix)
  # The variance of an empirical logit depends on the level (and coverage); robust guards the prior against the
  # outlying variances of sites with a few discordant units
  fit2 = eBayes(fit2, trend = TRUE, robust = TRUE)

  cat("eBayes prior df (median):", round(median(fit2$df.prior), 2),
      "| prior var (median):", round(median(fit2$s2.prior), 4), "\n")

  res_dt = data.table(
    site = rownames(fit2$coefficients),
    p = fit2$p.value[, 1],
    logit_diff = fit2$coefficients[, 1]
  )

  # --- Summary statistics (pooled reads, as in the REDIT and Wilcoxon scripts) ---
  agg = ct.df[, .(
    ref = sum(ref_cov),
    alt = sum(variant_cov)
  ), by = .(site, grp = get(comparison))]

  agg_wide = dcast(agg, site ~ grp, value.var = c("ref", "alt"), fill = 0)

  for (v in c("ref", "alt")) {
    for (cnd in c(cond1, cond2)) {
      col = paste0(v, "_", cnd)
      if (!(col %in% colnames(agg_wide))) agg_wide[, (col) := 0]
    }
  }

  a1 = paste0("alt_", cond1); r1 = paste0("ref_", cond1)
  a2 = paste0("alt_", cond2); r2 = paste0("ref_", cond2)
  agg_wide[, difference := get(a2) / (get(a2) + get(r2)) - get(a1) / (get(a1) + get(r1))]
  agg_wide[, log2fc := safe_log2fc(get(a2), get(r2), get(a1), get(r1))]
  agg_wide[, odds_ratio := safe_odds_ratio(get(a2), get(r2), get(a1), get(r1))]

  final_dt = merge(res_dt,
                   agg_wide[, .(site, log2fc, difference, odds_ratio)],
                   by = "site", all.x = T)

  final_dt[, FDR := p.adjust(p, method = "BH")]
  final_dt[, is.sig := FDR < 0.05]

  final_dt[, (group_split) := ct]
  final_dt[, condition1 := cond1]
  final_dt[, condition2 := cond2]

  new_order = c(group_split, "site", "condition1", "condition2",
                "p", "log2fc", "odds_ratio", "difference",
                "FDR", "is.sig", "logit_diff")
  setcolorder(final_dt, new_order)

  final_dt[, abs_log2fc := abs(log2fc)]
  setorder(final_dt, -is.sig, FDR, p, -abs_log2fc)
  final_dt[, abs_log2fc := NULL]

  fwrite(final_dt, paste0(outdir, "/", ct, "_min", nSamples, "editing.tsv"),
         sep = "\t")
}
