#!/usr/bin/env Rscript
# Pseudo-replicates for datasets with too few donors (diffedit_sim.nf, --pseudorep_input): the annotated cells of
# each cell type in one donor are split at random into K disjoint, equal-sized subsets. Each subset becomes one
# unit (pseudobulk). Units of one donor are not biological replicates: they keep the cell-to-cell and
# library-sampling variation of that donor but no donor-to-donor variation.
#
# Usage: diffedit_pseudoreps.R --barcodes <barcode \t label> --donor <id> --k <K> --min_cells <n> --seed <int>
#        --prefix <label prefix to strip, e.g. '<donor>_'> --out labels.tsv --summary summary.tsv
# labels.tsv (sinto filterbarcodes input): barcode \t <celltype>__rep<k>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
arg <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
k <- as.integer(arg("k", 5)); min_cells <- as.integer(arg("min_cells", 50)); seed <- as.integer(arg("seed", 8787))
prefix <- arg("prefix", "")
bc <- fread(arg("barcodes"), header = FALSE, col.names = c("barcode", "label"))
bc <- bc[nzchar(barcode) & nzchar(label)]
bc[, barcode := sub("-1$", "", barcode)]
if (anyDuplicated(bc$barcode)) stop("barcodes listed under more than one cell type in ", arg("barcodes"))
bc[, celltype := gsub("[^A-Za-z0-9]+", "_", if (nzchar(prefix)) sub(paste0("^", prefix), "", label) else label)]

# One stream per cell type, seeded from the cell-type name, so adding a cell type does not reshuffle the others
name_seed <- function(s) { u <- utf8ToInt(s); (seed + sum(u * seq_along(u))) %% .Machine$integer.max }
cts <- sort(unique(bc$celltype))
out <- rbindlist(lapply(seq_along(cts), function(i) {
  x <- bc[celltype == cts[i]][order(barcode)]
  if (nrow(x) < k * min_cells) return(NULL)
  set.seed(name_seed(cts[i]))
  x[, rep := sample(rep_len(seq_len(k), .N))]
  x[, .(barcode, label = sprintf("%s__rep%d", celltype, rep), celltype, rep)]
}))
summ <- bc[, .(n_cells = .N), by = celltype][order(celltype)]
summ[, `:=`(donor = arg("donor"), k = k, min_cells_per_rep = min_cells,
            kept = n_cells >= k * min_cells, cells_per_rep = fifelse(n_cells >= k * min_cells, n_cells %/% k, NA_integer_))]
fwrite(summ, arg("summary"), sep = "\t")
if (is.null(out) || !nrow(out)) stop("no cell type has >= k * min_cells cells")
fwrite(out[, .(barcode, label)], arg("out"), sep = "\t", col.names = FALSE)
cat(sprintf("%s: %d of %d cell types split into %d pseudo-replicates\n", arg("donor"), uniqueN(out$celltype),
            length(cts), k))
