# N13 doublet + ambient-RNA QC for one scRNA sample.
#
# Inputs are the dnbc4tools 10x-MEX trios (filtered cells + all raw barcodes)
# and the per-cell cluster table. scDblFinder calls doublets; DecontX
# (celda) estimates per-cell ambient contamination using the empty-droplet
# barcodes (raw_matrix minus filter_matrix) as background. Also reports
# identifiability covariates: cosine(ambient profile, mean cell profile) and
# per-cluster cosines. High cosine (>=0.9) means the ambient profile is nearly
# collinear with the cell profile (homogeneous sample), so the DecontX median
# is not identifiable and should be read as a relative/upper-bound indicator.
#
# Edge-case contract: an unusable input (no called cells, no non-zero empty
# droplets, zero total counts) is a data error, not a NaN result — the script
# stops with a clear message so the rule fails loudly instead of writing a
# summary with NaN cosines / a crashing per-cluster loop.
#
# Positional args:
#   1 filter matrix.mtx.gz   2 filter features.tsv.gz   3 filter barcodes.tsv.gz
#   4 raw matrix.mtx.gz      5 raw features.tsv.gz      6 raw barcodes.tsv.gz
#   7 cluster.csv            8 cells_out.tsv            9 summary_out.tsv
#   10 decontX logfile       11 sample_id
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(celda)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 11) {
  stop('expected 11 positional args, got ', length(args))
}
f_mtx <- args[1]; f_feat <- args[2]; f_bc <- args[3]
r_mtx <- args[4]; r_feat <- args[5]; r_bc <- args[6]
cl_path <- args[7]
cells_out <- args[8]; summary_out <- args[9]
dx_log <- args[10]; sample_id <- args[11]
seed <- 20261216L

read_mex <- function(mtx, feat, bc) {
  m <- readMM(gzfile(mtx))
  b <- readLines(gzfile(bc))
  ft <- read.delim(gzfile(feat), header = FALSE)
  stopifnot(nrow(ft) == nrow(m), length(b) == ncol(m))
  stopifnot(!anyDuplicated(ft[[1]]), !anyDuplicated(b))
  rownames(m) <- ft[[1]]
  colnames(m) <- b
  m
}

message('sample ', sample_id)
message('reading filter_matrix')
cnt <- read_mex(f_mtx, f_feat, f_bc)
message('reading raw_matrix')
raw <- read_mex(r_mtx, r_feat, r_bc)
stopifnot(identical(rownames(cnt), rownames(raw)))
stopifnot(ncol(cnt) > 0)
stopifnot(all(colnames(cnt) %in% colnames(raw)))

empty_bc <- setdiff(colnames(raw), colnames(cnt))
empty <- raw[, empty_bc, drop = FALSE]
if (nrow(empty) > 0 && ncol(empty) > 0) {
  empty <- empty[, colSums(empty) > 0, drop = FALSE]
}
message('filter cells: ', ncol(cnt), ' raw barcodes: ', ncol(raw),
        ' empty barcodes: ', length(empty_bc),
        ' non-empty: ', ncol(empty))
if (ncol(empty) == 0) {
  stop('no non-zero empty-droplet barcodes: ambient profile undefined; ',
       'cannot run DecontX with an empty background')
}

amb <- rowSums(empty)
stopifnot(sum(amb) > 0)
amb_p <- amb / sum(amb)
cell_tot <- rowSums(cnt)
stopifnot(sum(cell_tot) > 0)
cell_p <- cell_tot / sum(cell_tot)
denom <- sqrt(sum(amb_p^2) * sum(cell_p^2))
cos_cell <- if (denom > 0) sum(amb_p * cell_p) / denom else NA_real_
message('cosine(ambient, mean-cell): ', signif(cos_cell, 4))

cos_med <- NA_real_
cos_min <- NA_real_
n_clusters <- 0L
n_cluster_unmatched <- 0L
n_cluster_matched <- 0L
if (file.exists(cl_path)) {
  cl <- read.csv(cl_path, check.names = FALSE)
  bcs <- colnames(cnt)
  idx <- match(bcs, cl[[1]])
  keep <- !is.na(idx)
  n_cluster_matched <- sum(keep)
  n_cluster_unmatched <- sum(!keep)
  message('filter cells: ', length(bcs), ' matched in cluster.csv: ',
          n_cluster_matched, ' absent from cluster.csv: ', n_cluster_unmatched)
  if (n_cluster_matched == 0) {
    stop('cluster.csv matches none of the ', length(bcs), ' filter barcodes')
  }
  if (anyDuplicated(cl[[1]])) {
    stop('cluster.csv has duplicated barcode ids in column 1')
  }
  # Only standard cluster column names are accepted; never fall back to an
  # arbitrary last column (dnbc4tools' last column is 'Predicted cell type').
  cname <- names(cl)[tolower(names(cl)) %in%
    c('cluster', 'louvain', 'leiden', 'seurat_clusters')]
  if (length(cname) == 0) {
    stop('cluster.csv has no recognized cluster column (cluster/louvain/',
         'leiden/seurat_clusters); columns: ', paste(names(cl), collapse = ', '))
  }
  if (length(cname) > 1) {
    message('multiple cluster-like columns; using ', cname[1],
            ' (candidates: ', paste(cname, collapse = ', '), ')')
  }
  ccol <- cname[1]
  clu <- as.character(cl[[ccol]][idx[keep]])
  if (any(is.na(clu) | !nzchar(trimws(clu)))) {
    stop('cluster column ', ccol, ' has ', sum(is.na(clu) | !nzchar(trimws(clu))),
         ' empty/NA label(s) among matched filter cells')
  }
  cntk <- cnt[, keep, drop = FALSE]
  u <- sort(unique(clu))
  cs <- numeric(length(u))
  for (i in seq_along(u)) {
    s <- rowSums(cntk[, clu == u[i], drop = FALSE])
    if (sum(s) <= 0) {
      cs[i] <- NA_real_
      next
    }
    p <- s / sum(s)
    d <- sqrt(sum(p^2) * sum(amb_p^2))
    cs[i] <- if (is.finite(d) && d > 0) sum(p * amb_p) / d else NA_real_
  }
  cs <- cs[is.finite(cs)]
  n_clusters <- length(cs)
  if (n_clusters > 0) {
    cos_med <- median(cs)
    cos_min <- min(cs)
  }
  message('cluster ambient cosine: median=', signif(cos_med, 4),
          ' min=', signif(cos_min, 4))
} else {
  stop('cluster.csv not found: ', cl_path)
}

message('running scDblFinder')
set.seed(seed)
sce <- SingleCellExperiment(assays = list(counts = cnt))
sce <- scDblFinder(sce, dbr = NULL, verbose = TRUE)
dbl <- as.character(sce$scDblFinder.class)
score <- sce$scDblFinder.score
message('doublet table:')
print(table(dbl))

message('running DecontX (background = empty droplets)')
dir.create(dirname(dx_log), showWarnings = FALSE, recursive = TRUE)
set.seed(seed)
res <- decontX(x = cnt, background = empty, seed = seed, logfile = dx_log)
cont <- as.numeric(res$contamination)
message('contamination summary:')
print(summary(cont))

dir.create(dirname(cells_out), showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(summary_out), showWarnings = FALSE, recursive = TRUE)
df <- data.frame(
  barcode = colnames(cnt),
  scdblfinder_class = dbl,
  scdblfinder_score = score,
  decontx_contamination = cont,
  row.names = NULL
)
write.table(df, cells_out, sep = '\t', quote = FALSE, row.names = FALSE)

n <- ncol(cnt)
n_dbl <- sum(dbl == 'doublet')
summ <- data.frame(
  sample = sample_id,
  n_cells = n,
  n_singlet = sum(dbl == 'singlet'),
  n_doublet = n_dbl,
  doublet_pct = 100 * n_dbl / n,
  decontx_contamination_median = median(cont),
  decontx_contamination_mean = mean(cont),
  decontx_contamination_q25 = unname(quantile(cont, 0.25)),
  decontx_contamination_q75 = unname(quantile(cont, 0.75)),
  n_empty_barcodes = length(empty_bc),
  n_empty_nonzero = ncol(empty),
  n_clusters = n_clusters,
  n_cluster_matched = n_cluster_matched,
  n_cluster_unmatched = n_cluster_unmatched,
  ambient_cell_cosine = cos_cell,
  ambient_cluster_cosine_median = cos_med,
  ambient_cluster_cosine_min = cos_min,
  seed = seed
)
write.table(summ, summary_out, sep = '\t', quote = FALSE, row.names = FALSE)
message('done')
