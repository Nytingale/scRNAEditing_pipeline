# Cauchy Combination Test (CCT) for differential editing
# Combines p-values from REDIT-LLR, Wilcoxon, and limma into a single
# principled combined p-value per site, then applies BH FDR once.
#
# Reference: Liu & Xie (2020) JASA 115(529):393-402
#
# Replaces the union approach (counting nSigMethods) which does not
# control FDR of the union set.

library(data.table)

args = commandArgs(trailingOnly = T)

wkdir = args[1]
runname = args[2]

dirs = list(
  redit    = file.path(wkdir, "results_redit", runname),
  limma    = file.path(wkdir, "results_limma", runname),
  wilcoxon = file.path(wkdir, "results_wilcoxon", runname)
)

outdir = file.path(wkdir, "results_cct", runname)
dir.create(outdir, showWarnings = F, recursive = T)

# --- CCT functions ---

cauchy_combine = function(pvals, weights = NULL) {
  pvals = pvals[!is.na(pvals)]
  if (length(pvals) == 0) return(NA_real_)
  if (length(pvals) == 1) return(pvals)

  if (is.null(weights)) weights = rep(1 / length(pvals), length(pvals))

  # Numerical stability: for very small p-values, tan((0.5 - p) * pi) ≈ 1/(p*pi)
  transformed = ifelse(
    pvals < 1e-15,
    weights / (pvals * pi),
    weights * tan((0.5 - pvals) * pi)
  )

  T_stat = sum(transformed)
  p_combined = 0.5 - atan(T_stat) / pi
  return(max(p_combined, 0))
}


# --- Discover files ---

ref_dir = NULL
for (d in dirs) {
  if (dir.exists(d) && length(list.files(d, pattern = "editing\\.tsv$")) > 0) {
    ref_dir = d
    break
  }
}

if (is.null(ref_dir)) stop("No result directories found with output files")

ref_files = list.files(ref_dir, pattern = "editing\\.tsv$", full.names = T)
onefile = fread(ref_files[1], nrows = 1)
group_split = colnames(onefile)[1]

group_names = sub("_min[0-9]+editing\\.tsv$", "", basename(ref_files))
# group names may contain underscores (e.g. dopa_gluta), so the suffix is what follows the group name
file_suffixes = substring(basename(ref_files), nchar(group_names) + 2)

cat("Group split variable:", group_split, "\n")
cat("Groups found:", paste(group_names, collapse = ", "), "\n")
cat("Methods:", paste(names(dirs)[sapply(dirs, dir.exists)], collapse = ", "), "\n\n")


# --- Process each group ---

for (i in seq_along(ref_files)) {

  suffix = file_suffixes[i]
  gname = group_names[i]
  cat("Processing:", gname, "\n")

  dt_list = list()
  for (method in names(dirs)) {
    fpath = file.path(dirs[[method]], paste0(gname, "_", suffix))
    if (file.exists(fpath)) {
      dt = fread(fpath, sep = "\t")
      dt_list[[method]] = dt
    } else {
      cat("  Missing:", method, "\n")
    }
  }

  if (length(dt_list) == 0) {
    cat("  No method results found, skipping\n")
    next
  }

  key_cols = c(group_split, "site", "condition1", "condition2")

  # Extract p-values from each method
  p_list = lapply(names(dt_list), function(method) {
    dt = dt_list[[method]][, c(key_cols, "p"), with = FALSE]
    setnames(dt, "p", paste0("p_", method))
    dt
  })

  merged = Reduce(function(x, y) {
    merge(x, y, by = key_cols, all = TRUE)
  }, p_list)

  p_cols = grep("^p_", names(merged), value = TRUE)
  cat("  Sites:", nrow(merged), "| Methods:", length(p_cols), "\n")

  # Combine p-values via CCT
  merged[, p_cct := apply(.SD, 1, cauchy_combine), .SDcols = p_cols]

  # FDR on combined p-values (single correction)
  merged[, FDR := p.adjust(p_cct, method = "BH")]
  merged[, is.sig := FDR < 0.05]

  # Count how many individual methods were significant
  for (method in names(dt_list)) {
    sig_col = paste0("is.sig_", method)
    if ("is.sig" %in% names(dt_list[[method]])) {
      sig_dt = dt_list[[method]][, c("site", "is.sig"), with = FALSE]
      setnames(sig_dt, "is.sig", sig_col)
      merged = merge(merged, sig_dt, by = "site", all.x = TRUE)
    }
  }

  sig_method_cols = grep("^is\\.sig_", names(merged), value = TRUE)
  if (length(sig_method_cols) > 0) {
    merged[, nSigMethods := rowSums(.SD == TRUE, na.rm = TRUE),
           .SDcols = sig_method_cols]
  }

  # Pull summary stats from the first available method
  summary_cols = c("log2fc", "odds_ratio", "difference")
  for (method in names(dt_list)) {
    avail = intersect(summary_cols, names(dt_list[[method]]))
    if (length(avail) > 0) {
      summary_dt = dt_list[[method]][, c("site", avail), with = FALSE]
      merged = merge(merged, summary_dt, by = "site", all.x = TRUE)
      break
    }
  }

  # Order columns
  first_cols = c(group_split, "site", "condition1", "condition2",
                 "p_cct", "FDR", "is.sig")
  other_cols = setdiff(names(merged), first_cols)
  setcolorder(merged, c(first_cols, other_cols))

  setorder(merged, -is.sig, FDR, p_cct)

  outname = paste0("cct_", gname, "_", suffix)
  fwrite(merged, file.path(outdir, outname), sep = "\t")
  cat("  Output:", outname, "\n")
  cat("  Significant (FDR<0.05):", sum(merged$is.sig, na.rm = TRUE),
      "/", nrow(merged), "\n\n")
}
