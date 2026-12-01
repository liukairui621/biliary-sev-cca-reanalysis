#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Matrix)
  library(irlba)
  library(uwot)
})

proj_dir <- "."
raw_dir <- file.path(proj_dir, "data/raw/gse151530")
units_df <- read.delim(file.path(proj_dir, "results/gate2/GSE151530_pseudobulk_sample_units.tsv"), stringsAsFactors = FALSE)
icca_donors <- sort(unique(units_df$donor_id))

info_con <- gzfile(file.path(raw_dir, "GSE151530_Info.txt.gz"), "rt")
info_df <- read.delim(info_con, stringsAsFactors = FALSE)
close(info_con)
info_df$Sample <- trimws(info_df$Sample)
info_df$Cell <- trimws(info_df$Cell)
info_df$Type <- trimws(info_df$Type)

# Match exact iCCA donor IDs (14 biopsies across 12 donors: C26a/b -> C26, C46a/b -> C46)
info_df$donor_id <- sub("[ab_].*$", "", info_df$Sample)
keep_info <- info_df[info_df$donor_id %in% icca_donors, , drop = FALSE]

bc_con <- gzfile(file.path(raw_dir, "GSE151530_barcodes.tsv.gz"), "rt")
barcodes <- trimws(readLines(bc_con))
close(bc_con)

gn_con <- gzfile(file.path(raw_dir, "GSE151530_genes.tsv.gz"), "rt")
genes_raw <- read.delim(gn_con, header = FALSE, stringsAsFactors = FALSE)
close(gn_con)
gene_sym <- if (ncol(genes_raw) >= 2) trimws(genes_raw[[2]]) else trimws(genes_raw[[1]])

# Map Info rows to matrix columns
idx_map <- match(keep_info$Cell, barcodes)
if (sum(!is.na(idx_map)) < 100) {
  # Try Sample_Cell combination if barcodes carry sample prefixes
  alt_id <- paste0(keep_info$Sample, "_", keep_info$Cell)
  idx_map2 <- match(alt_id, barcodes)
  if (sum(!is.na(idx_map2)) > sum(!is.na(idx_map))) idx_map <- idx_map2
}
valid <- !is.na(idx_map)
keep_info <- keep_info[valid, , drop = FALSE]
col_idx <- idx_map[valid]

cat(sprintf("[INFO] Matched %d iCCA single cells across %d donors.\n", nrow(keep_info), length(unique(keep_info$donor_id))))

mtx_con <- gzfile(file.path(raw_dir, "GSE151530_matrix.mtx.gz"), "rt")
mat <- Matrix::readMM(mtx_con)
close(mtx_con)
mat <- as(mat[, col_idx, drop = FALSE], "dgCMatrix")

lib_size <- Matrix::colSums(mat)
keep_c <- lib_size > 200
mat <- mat[, keep_c, drop = FALSE]
keep_info <- keep_info[keep_c, , drop = FALSE]
lib_size <- lib_size[keep_c]

# Normalize log1p(CP10K)
inv_lib <- 1e4 / lib_size
norm_mat <- mat %*% Matrix::Diagonal(x = inv_lib)
norm_mat@x <- log1p(norm_mat@x)

# Top 2000 variable genes via mean-variance on sparse matrix
g_mean <- Matrix::rowMeans(norm_mat)
norm_sq <- norm_mat
norm_sq@x <- norm_sq@x^2
g_var <- Matrix::rowMeans(norm_sq) - g_mean^2
det_rate <- Matrix::rowMeans(mat > 0)
elig_g <- which(det_rate >= 0.01 & g_var > 0)
hvg_idx <- elig_g[order(g_var[elig_g] / (g_mean[elig_g] + 0.05), decreasing = TRUE)[seq_len(min(2000L, length(elig_g)))]]

sub_dense <- t(as.matrix(norm_mat[hvg_idx, , drop = FALSE]))
sub_scaled <- scale(sub_dense)
sub_scaled[is.na(sub_scaled)] <- 0
sub_scaled <- pmax(pmin(sub_scaled, 10), -10)

set.seed(20261130)
pca_res <- irlba::prcomp_irlba(sub_scaled, n = 25, center = FALSE, scale. = FALSE)
set.seed(20261130)
umap_xy <- uwot::umap(pca_res$x, n_neighbors = 25, min_dist = 0.28, metric = "cosine", n_threads = 4)

get_gene_vec <- function(sym) {
  hit <- which(gene_sym == sym)
  if (length(hit) == 0) return(rep(0, ncol(norm_mat)))
  if (length(hit) == 1) return(as.numeric(norm_mat[hit, ]))
  as.numeric(Matrix::colMeans(norm_mat[hit, , drop = FALSE]))
}

lineage_clean <- keep_info$Type
lineage_clean[lineage_clean == "Malignant cells"] <- "Malignant Epithelium"
lineage_clean[lineage_clean == "unclassified"] <- "Unclassified"

out_df <- data.frame(
  cell_barcode = keep_info$Cell,
  donor_id = keep_info$donor_id,
  sample_id = keep_info$Sample,
  cell_type = lineage_clean,
  UMAP1 = round(umap_xy[, 1], 4),
  UMAP2 = round(umap_xy[, 2], 4),
  GPRC5A = round(get_gene_vec("GPRC5A"), 4),
  PROM1 = round(get_gene_vec("PROM1"), 4),
  TACSTD2 = round(get_gene_vec("TACSTD2"), 4),
  EPCAM = round(get_gene_vec("EPCAM"), 4),
  CLIC1 = round(get_gene_vec("CLIC1"), 4),
  stringsAsFactors = FALSE
)
out_df$Panel_Mean <- round((out_df$GPRC5A + out_df$PROM1 + out_df$TACSTD2) / 3, 4)

out_path <- file.path(proj_dir, "plot_data/gate2/GSE151530_icca_cell_umap_coords.tsv")
write.table(out_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("[OK] Wrote %d cells to %s\n", nrow(out_df), out_path))
