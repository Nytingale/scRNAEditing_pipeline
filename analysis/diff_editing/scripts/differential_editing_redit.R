# Differential editing using REDIT-LLR
# More efficient to use data.table for large amounts of data 
library(data.table)
library(parallel)

args = commandArgs(trailingOnly = T)

scriptdir = args[1]
wkdir = args[2]
input_tbl = args[3]
group_split = args[4]            # Eg., celltype
comparison = args[5]             # Eg., disease_state
cond1 = args[6]                  # Eg., Ctrl
cond2 = args[7]                  # Eg., DS
runname = args[8]                # Name of run for labeling outputs
nSamples = as.integer(args[9])   # Minimum number of samples in each condition for comparisons (at least 2)
ncores = as.integer(args[10])

setwd(wkdir)
outdir = file.path(wkdir, "results_redit", runname)

# Read in file depending on what type it is by checking extension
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

# Read in file
cts.df = read_input(input_tbl)

# Validate required columns
required_cols = c(group_split, comparison, "site", "sample", "editing_level", "ref_cov", "variant_cov")
missing_cols = setdiff(required_cols, colnames(cts.df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

source(paste0(scriptdir, "/REDIT_LLR.R"))
dir.create(outdir, showWarnings = F, recursive = T)

# Process one group at a time
for(ct in unique(cts.df[[group_split]])){
  cat("Processing:", ct, "\n")
  
  ct.df = cts.df[get(group_split) == ct]
  if (nrow(ct.df) == 0) next
  
  # Split conditions
  cond1.df = ct.df[get(comparison) == cond1]
  cond2.df = ct.df[get(comparison) == cond2]
  if (nrow(cond1.df) == 0 | nrow(cond2.df) == 0) {
    cat("Skipping", ct, "- missing condition data\n")
    next
  }
  
  # Sites present in both conditions
  sites.to.compare = intersect(unique(cond1.df$site), unique(cond2.df$site))
  if (length(sites.to.compare) == 0) {
    cat("Skipping", ct, "- no overlapping sites\n")
    next
  }
  
  counts = ct.df[
    site %in% sites.to.compare,
    .(
      # Count how many values per condition per site
      n_all = uniqueN(sample),
      # Count how many non-0 values per condition per site
      n_nz  = uniqueN(sample[editing_level > 0])
    ),
    by = .(site, grp = get(comparison))
  ]
  
  # Pivot
  counts = data.table::dcast(
    counts,
    site ~ grp,
    value.var = c("n_all", "n_nz"),
    fill = 0
  )
  
  # Ensure all expected columns exist
  for (nm in c(cond1, cond2)) {
    col = paste0("n_all_", nm)
    if (!col %in% names(counts))
      counts[, (col) := 0L]
    
    col = paste0("n_nz_", nm)
    if (!col %in% names(counts))
      counts[, (col) := 0L]
  }
  
  col_all1 = paste0("n_all_", cond1)
  col_all2 = paste0("n_all_", cond2)
  col_nz1  = paste0("n_nz_", cond1)
  col_nz2  = paste0("n_nz_", cond2)
  
  valid.sites = counts[
    get(col_all1) >= nSamples &
      get(col_all2) >= nSamples &
      (
        get(col_nz1) >= nSamples |
          get(col_nz2) >= nSamples
      ),
    site
  ]
  
  ct.df = ct.df[site %in% valid.sites]
  
  all_sites = unique(ct.df$site)
  if(length(all_sites) == 0) next
  cat("Total sites to test:", length(all_sites), "\n")
  
  # Split sites into chunks to reduce parallel overhead
  chunks = if (ncores > 1) split(all_sites, cut(seq_along(all_sites), ncores, labels = F)) else list(all_sites)
  
  results.list = mclapply(seq_along(chunks), function(chunk_i){
    site.chunk = chunks[[chunk_i]]
    
    # Track progress
    cat(sprintf("%s | Chunk %d / %d | %d sites\n",
                ct, chunk_i, length(chunks), length(site.chunk)))
    
    res = vector("list", length(site.chunk))

    for(i in seq_along(site.chunk)){
      s = site.chunk[i]
      sub = ct.df[site == s]
      
      # Compute per-condition counts
      agg = sub[, .(ref = sum(ref_cov), var = sum(variant_cov)),
        by = .(grp = get(comparison))]
      if(nrow(agg) < 2) next
      # Ensure correct order
      agg = agg[match(c(cond1, cond2), grp)]
      if (any(is.na(agg$grp))) next
      
      edit_diff = (agg$var[2] / (agg$var[2] + agg$ref[2])) -
                  (agg$var[1] / (agg$var[1] + agg$ref[1]))
      
      # Skip if no difference in editing
      if(edit_diff == 0) next
      
      data = rbind(
        t(sub[, setNames(variant_cov, sample)]),
        t(sub[, setNames(ref_cov, sample)])
      ) |> as.matrix()
      if (sum(data[1,]) == 0) next
      
      groups = as.character(sub[[comparison]])
      res_llr = REDIT_LLR(data, groups)
      
      idx1 = which(groups == cond1)
      idx2 = which(groups == cond2)
      
      var1 = sum(data[1, idx1]); ref1 = sum(data[2, idx1])
      var2 = sum(data[1, idx2]); ref2 = sum(data[2, idx2])
      
      OR = (var2 + 0.5) * (ref1 + 0.5) / ((var1 + 0.5) * (ref2 + 0.5))
      el1 = var1 / (var1 + ref1 + 1e-8)
      el2 = var2 / (var2 + ref2 + 1e-8)
      l2fc = log2((el2 + 1e-8) / (el1 + 1e-8))
      
      res[[i]] = data.table(
        group = ct,
        site = s,
        condition1 = cond1,
        condition2 = cond2,
        difference = edit_diff,
        log2fc = l2fc,
        odds_ratio = OR,
        p = res_llr$p.value
      )
    }
    chunk_res = rbindlist(res, use.names = T, fill = T)
    if(is.null(chunk_res)) chunk_res = data.table()
    chunk_res
  }, mc.cores = ncores)
  
  results.list = results.list[!sapply(results.list, is.null)]
  ct.res = rbindlist(results.list, use.names = T, fill = T)
  if(nrow(ct.res) != 0){
    ct.res[, FDR := p.adjust(p, method = "BH")]
    ct.res[, is.sig := FDR < 0.05]
    setnames(ct.res, "group", group_split)
    
    new_order = c(group_split, "site", "condition1", "condition2",
                  "p", "log2fc", "odds_ratio", "difference",
                  "FDR", "is.sig")
    
    setcolorder(ct.res, new_order)
    ct.res[, abs_log2fc := abs(log2fc)]
    setorder(ct.res, -is.sig, FDR, p, -abs_log2fc)
    ct.res[, abs_log2fc := NULL]
    
    fwrite(ct.res, paste0(outdir, "/", ct, "_min", nSamples, "editing.tsv"),
           sep = "\t")
  }
}
