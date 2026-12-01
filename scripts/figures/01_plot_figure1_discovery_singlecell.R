#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggdist)
})

source(file.path("scripts", "figures", "sci_pub_plot_primitives.R"))

proj_dir <- "."
out_dir  <- file.path(proj_dir, "Figure")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return(sprintf("%.2e", p))
  sprintf("%.4f", p)
}

# ------------------------------------------------------------------------------
# Panel A (Hero Left): GSE151530 12-Donor iCCA Single-Cell UMAP Manifold
# ------------------------------------------------------------------------------
umap_df <- read.delim(file.path(proj_dir, "plot_data/gate2/GSE151530_icca_cell_umap_coords.tsv"), stringsAsFactors = FALSE)
umap_df <- umap_df[umap_df$cell_type != "Unclassified", , drop = FALSE]
umap_df$cell_type <- factor(
  umap_df$cell_type,
  levels = c("Malignant Epithelium", "TAMs", "CAFs", "T cells", "B cells", "TECs")
)
n_sc_cells  <- nrow(umap_df)
n_sc_donors <- length(unique(umap_df$donor_id))

umap_cols <- c(
  "Malignant Epithelium" = "#B91C1C",
  "TAMs"                 = "#0284C7",
  "CAFs"                 = "#0F766E",
  "T cells"              = "#334155",
  "B cells"              = "#7C3AED",
  "TECs"                 = "#D97706"
)

cent_df <- aggregate(cbind(UMAP1, UMAP2) ~ cell_type, data = umap_df, FUN = median)

pA_raw <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, colour = cell_type)) +
  geom_point(size = 0.85, alpha = 0.78) +
  ggrepel::geom_label_repel(
    data = cent_df, aes(x = UMAP1, y = UMAP2, label = cell_type),
    inherit.aes = FALSE, size = 2.75, fontface = "bold",
    fill = scales::alpha("#FFFFFF", 0.90), colour = "#0F172A",
    box.padding = 0.35, show.legend = FALSE, seed = 42
  ) +
  scale_colour_manual(values = umap_cols, name = "Cell Lineage", guide = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  labs(x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("bottomleft", ncol = 1, text_size = 7.3)

pA <- style_sci_panel(
  pA_raw, "A",
  sprintf("Single-Cell UMAP Manifold (%s Classified Cells, %d iCCA Donors)", format(n_sc_cells, big.mark = ","), n_sc_donors),
  subtitle_text = "GSE151530 Intrahepatic Cholangiocarcinoma Microenvironment"
)

# ------------------------------------------------------------------------------
# Panel B (Top-Right Upper): Cross-Modal & Compartment Specificity Dot-Heatmap
# ------------------------------------------------------------------------------
paired_rna <- read.delim(file.path(proj_dir, "results/gate2/zenodo_paired_rna.tsv"), stringsAsFactors = FALSE)
paired_all <- paired_rna[paired_rna$anatomy == "ALL", , drop = FALSE]

clin_adj <- read.delim(file.path(proj_dir, "results/gate2/zenodo_clinical_adjustment.tsv"), stringsAsFactors = FALSE)
clin_strict <- clin_adj[clin_adj$specification == "main_strict", , drop = FALSE]

sc_con <- read.delim(file.path(proj_dir, "results/gate2/GSE151530_donor_lineage_contrasts.tsv"), stringsAsFactors = FALSE)
sc_tam <- sc_con[sc_con$contrast == "TAMs", , drop = FALSE]
sc_caf <- sc_con[sc_con$contrast == "CAFs", , drop = FALSE]

cand_genes <- c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "MUC13", "TSPAN8", "CLIC1")

dh_rows <- list()
for (g in cand_genes) {
  r_rna <- paired_all[paired_all$gene == g, ]
  dh_rows[[length(dh_rows) + 1]] <- data.frame(
    gene = g, modality = "Paired Tissue RNA\n(n = 126 pairs)",
    effect = if (nrow(r_rna) > 0) log2(pmax(r_rna$median_tumor, 0) + 1) - log2(pmax(r_rna$median_nat, 0) + 1) else NA,
    p_val = if (nrow(r_rna) > 0) r_rna$p else NA,
    stringsAsFactors = FALSE
  )
  r_cl <- clin_strict[clin_strict$gene == g, ]
  dh_rows[[length(dh_rows) + 1]] <- data.frame(
    gene = g, modality = "Cholestasis-Adj. MS\n(n = 177 tumors)",
    effect = if (nrow(r_cl) > 0) r_cl$coefficient / 1.5 else NA,
    p_val = if (nrow(r_cl) > 0) r_cl$p else NA,
    stringsAsFactors = FALSE
  )
  r_tam <- sc_tam[sc_tam$gene == g, ]
  dh_rows[[length(dh_rows) + 1]] <- data.frame(
    gene = g, modality = "scRNA vs Macrophage\n(9 donor pairs)",
    effect = if (nrow(r_tam) > 0) r_tam$median_paired_log2_delta / 2.5 else NA,
    p_val = if (nrow(r_tam) > 0) r_tam$p else NA,
    stringsAsFactors = FALSE
  )
  r_caf <- sc_caf[sc_caf$gene == g, ]
  dh_rows[[length(dh_rows) + 1]] <- data.frame(
    gene = g, modality = "scRNA vs Fibroblast\n(9 donor pairs)",
    effect = if (nrow(r_caf) > 0) r_caf$median_paired_log2_delta / 2.5 else NA,
    p_val = if (nrow(r_caf) > 0) r_caf$p else NA,
    stringsAsFactors = FALSE
  )
}
dh_df <- do.call(rbind, dh_rows)
dh_df$gene <- factor(dh_df$gene, levels = rev(cand_genes))
dh_df$modality <- factor(dh_df$modality, levels = unique(dh_df$modality))
dh_df$is_nd <- is.na(dh_df$effect)

pB <- sci_effect_dot_heatmap(
  dh_df, row_col = "gene", col_col = "modality", effect_col = "effect", p_col = "p_val", nd_col = "is_nd",
  effect_lim = 2.5, effect_name = "Scaled Shift",
  subtitle = "Stars: * P < 0.05, ** P < 0.01, *** P < 0.001 (Two-Sided)",
  tag = "B", title = "Multi-Omics & Donor-Lineage Filtering"
)

# ------------------------------------------------------------------------------
# Panel C (Top-Right Lower): Hepatobiliary vs Extra-Biliary Normal Organ Window
# ------------------------------------------------------------------------------
org_df <- read.delim(file.path(proj_dir, "results/gate2/candidate_HPA_GTEx_prespecified_organs.tsv"), stringsAsFactors = FALSE)
org_sum <- do.call(rbind, lapply(cand_genes, function(g) {
  sub <- org_df[org_df$gene == g, ]
  hb_max  <- max(sub$log2_nTPM_plus1[sub$tissue_key %in% c("liver", "gallbladder")], na.rm = TRUE)
  sys_max <- max(sub$log2_nTPM_plus1[sub$tissue_key %in% c("lung", "kidney", "cerebral cortex", "heart muscle")], na.rm = TRUE)
  role <- if (g %in% c("GPRC5A", "PROM1", "TACSTD2")) {
    "Locked 3-Protein Panel"
  } else if (g == "EPCAM") {
    "EPCAM Benchmark"
  } else {
    "Excluded Candidate"
  }
  data.frame(gene = g, hb_max = hb_max, sys_max = sys_max, role = role, stringsAsFactors = FALSE)
}))
org_sum$role <- factor(org_sum$role, levels = c("Locked 3-Protein Panel", "EPCAM Benchmark", "Excluded Candidate"))

pC_raw <- ggplot(org_sum, aes(x = hb_max, y = sys_max, fill = role)) +
  annotate("rect", xmin = 0, xmax = 5.0, ymin = 0, ymax = 9.0, fill = "#ECFDF5", alpha = 0.65) +
  geom_vline(xintercept = 5.0, linetype = "dashed", colour = "#0F766E", linewidth = 0.55) +
  geom_hline(yintercept = 5.0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.45) +
  geom_point(size = 3.3, shape = 21, colour = "#0F172A", stroke = 0.55) +
  ggrepel::geom_label_repel(
    aes(label = gene), size = 2.75, fontface = "bold.italic",
    fill = scales::alpha("#FFFFFF", 0.88), colour = "#0F172A",
    box.padding = 0.32, max.overlaps = Inf, show.legend = FALSE, seed = 42
  ) +
  annotate("text", x = 2.45, y = 8.65, label = "Local Hepatobiliary Window\n(Liver & Gallbladder < 5.0)", size = 2.60, fontface = "bold", colour = "#0F766E") +
  scale_fill_manual(values = c("Locked 3-Protein Panel" = "#0F766E", "EPCAM Benchmark" = "#2563EB", "Excluded Candidate" = "#DC2626"), name = NULL) +
  coord_cartesian(xlim = c(0.8, 8.4), ylim = c(0.2, 9.2)) +
  labs(x = "Max Normal Liver / Gallbladder log2(nTPM + 1)", y = "Max Extra-Biliary Organ log2(nTPM + 1)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 7.4)

pC <- style_sci_panel(pC_raw, "C", "Hepatobiliary vs Extra-Biliary Normal Organ Window", subtitle_text = "HPA v26.0 / GTEx Consensus Reference")

# ------------------------------------------------------------------------------
# Panel D (Bottom-Left Wide): 126 Paired Tumor-NAT Complementarity Heatmap
# ------------------------------------------------------------------------------
pr_long <- read.delim(file.path(proj_dir, "plot_data/gate2/zenodo_paired_rna_patient_long.tsv"), stringsAsFactors = FALSE)
genes_d <- c("GPRC5A", "PROM1", "TACSTD2", "EPCAM")
pr_sub  <- pr_long[pr_long$gene %in% genes_d, , drop = FALSE]
pr_sub$log2_diff <- log2(pmax(pr_sub$tumor_value, 0) + 1) - log2(pmax(pr_sub$nat_value, 0) + 1)

pats <- unique(pr_sub$patient_id)
mat_d <- matrix(0, nrow = 4, ncol = length(pats), dimnames = list(genes_d, pats))
anat_map <- setNames(rep("iCCA", length(pats)), pats)
for (i in seq_len(nrow(pr_sub))) {
  g <- pr_sub$gene[i]
  p <- pr_sub$patient_id[i]
  mat_d[g, p] <- pr_sub$log2_diff[i]
  anat_map[p] <- pr_sub$anatomy[i]
}
ord_p <- order(anat_map, -(mat_d["GPRC5A", ] + mat_d["PROM1", ] + mat_d["TACSTD2", ]))
ordered_pats <- pats[ord_p]
row_eff <- rowMeans(mat_d > 1.0) * 100
gene_lbl_map <- setNames(sprintf("%s (%.1f%% d>1)", genes_d, row_eff[genes_d]), genes_d)

pr_sub$PatientOrd <- factor(pr_sub$patient_id, levels = ordered_pats)
pr_sub$AnatomyFacet <- factor(
  ifelse(pr_sub$anatomy == "eCCA", "eCCA (n = 42)", "Intrahepatic iCCA (n = 84)"),
  levels = c("Intrahepatic iCCA (n = 84)", "eCCA (n = 42)")
)
pr_sub$GeneLabel <- factor(gene_lbl_map[pr_sub$gene], levels = rev(unname(gene_lbl_map)))
pr_sub$log2_clip <- pmax(pmin(pr_sub$log2_diff, 3.0), -3.0)

pD_raw <- ggplot(pr_sub, aes(x = PatientOrd, y = GeneLabel, fill = log2_clip)) +
  geom_tile() +
  facet_grid(. ~ AnatomyFacet, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F8FAFC", high = "#B2182B",
    midpoint = 0, limits = c(-3.0, 3.0), name = "Paired\nlog2(T+1)\n-log2(NAT+1)"
  ) +
  labs(x = "126 Paired Tumor-Adjacent Nontumor Patients Ordered by Panel Shift", y = NULL) +
  theme_sci_pub(legend_pos = "right") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(face = "bold", size = 8.2, colour = "#0F172A"),
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(4, "pt"),
    strip.background = element_rect(fill = "#E2E8F0", colour = "#334155", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 8.0, colour = "#0F172A"),
    legend.key.height = grid::unit(12, "pt"),
    legend.key.width = grid::unit(8, "pt"),
    legend.title = element_text(size = 7.2, face = "bold"),
    legend.text = element_text(size = 7.2)
  )

pD <- style_sci_panel(pD_raw, "D", "Within-Patient Paired Transcriptomic Shifts (126 Pairs)", subtitle_text = "d > 1 Denotes log2(T + 1) - log2(NAT + 1) > 1.0 (88.1% Union)")

# ------------------------------------------------------------------------------
# Panel E (Bottom-Middle): Deconfounded Epithelial Partial Residual Scatter
# ------------------------------------------------------------------------------
res_df <- read.delim(file.path(proj_dir, "plot_data/gate3_5/discovery_trio_coverage_and_c3.tsv"), stringsAsFactors = FALSE)
res_hist <- res_df[res_df$record_type == "C3_patient" & res_df$scope == "clinical_histology" & res_df$feature == "Myeloid", , drop = FALSE]
trio_sum <- read.delim(file.path(proj_dir, "results/gate3_5/discovery_frozen_trio_summary.tsv"), stringsAsFactors = FALSE)
r_row <- trio_sum[trio_sum$scope == "clinical_histology" & trio_sum$feature == "Myeloid", ]
p_row <- trio_sum[trio_sum$scope == "clinical_histology" & trio_sum$metric == "epithelial_HC3_with_cell_programs", ]

stat_e <- c(
  sprintf("Partial r = %.2f (n = %d)", r_row$r_trio[1], r_row$n[1]),
  sprintf("vs Myeloid Diff |r| = +%.2f (P = %s)", r_row$estimate[1], fmt_p(r_row$p[1])),
  sprintf("Dual-Stroma Adj. P = %s", fmt_p(p_row$p[1]))
)

yr_e <- range(res_hist$epithelial_residual, na.rm = TRUE)
pE_raw <- ggplot(res_hist, aes(x = trio_residual, y = epithelial_residual)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#94A3B8") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#94A3B8") +
  geom_point(size = 1.9, alpha = 0.75, colour = "#0F766E") +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#B91C1C", fill = "#FECACA", linewidth = 0.8) +
  annotate("label", x = min(res_hist$trio_residual, na.rm = TRUE) + 0.05, y = yr_e[2] + 0.16,
           hjust = 0, vjust = 1, label = paste(stat_e, collapse = "\n"),
           size = 2.38, fontface = "bold", fill = scales::alpha("#F8FAFC", 0.92), colour = "#0F172A", linewidth = 0.2) +
  coord_cartesian(ylim = c(yr_e[1] - 0.10, yr_e[2] + 0.22)) +
  labs(x = "Adjusted 3-Protein Composite Residual", y = "Adjusted KRT7/KRT19 Epithelial Residual") +
  theme_sci_pub(legend_pos = "none")

pE <- style_sci_panel(pE_raw, "E", "Deconfounded Epithelial Protein Scaling", subtitle_text = "Zenodo Tumor Proteomics (n = 118)")

# ------------------------------------------------------------------------------
# Panel F (Bottom-Right): Paired Union Positivity in All (n=126) & eCCA (n=42)
# ------------------------------------------------------------------------------
cov_df <- read.delim(file.path(proj_dir, "results/gate3_5/ca199_coverage_and_contrasts.tsv"), stringsAsFactors = FALSE)
sub_cov <- cov_df[
  cov_df$cohort == "Zenodo" & cov_df$assay == "RNA" &
  cov_df$threshold_rule == "paired_RNA_NAT_q95" &
  cov_df$stratum %in% c("all", "eCCA") &
  cov_df$feature %in% c("PROM1", "EPCAM", "Trio_any"),
  , drop = FALSE
]
sub_cov$Marker <- factor(
  ifelse(sub_cov$feature == "Trio_any", "3-Protein Union", sub_cov$feature),
  levels = c("PROM1", "EPCAM", "3-Protein Union")
)
sub_cov$Group <- ifelse(sub_cov$stratum == "all", "All Paired CCA (n=126)", "Extrahepatic eCCA (n=42)")
sub_cov$Group <- factor(sub_cov$Group, levels = c("All Paired CCA (n=126)", "Extrahepatic eCCA (n=42)"))

all_gain  <- cov_df[cov_df$cohort == "Zenodo" & cov_df$assay == "RNA" & cov_df$threshold_rule == "paired_RNA_NAT_q95" & cov_df$stratum == "all"  & cov_df$feature == "Trio_minus_EPCAM", ]
ecca_gain <- cov_df[cov_df$cohort == "Zenodo" & cov_df$assay == "RNA" & cov_df$threshold_rule == "paired_RNA_NAT_q95" & cov_df$stratum == "eCCA" & cov_df$feature == "Trio_minus_EPCAM", ]
gain_lbl <- sprintf(
  "Union vs EPCAM:\nAll: +%.1f%% (P = %s)\neCCA: +%.1f%% (P = %s)",
  all_gain$estimate[1] * 100, fmt_p(all_gain$p[1]),
  ecca_gain$estimate[1] * 100, fmt_p(ecca_gain$p[1])
)

pF_raw <- ggplot(sub_cov, aes(x = Marker, y = estimate * 100, colour = Group)) +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100), position = position_dodge(width = 0.42), width = 0.18, linewidth = 0.72) +
  geom_point(position = position_dodge(width = 0.42), size = 3.1) +
  annotate("label", x = 2.32, y = 21, label = gain_lbl, size = 2.35, fontface = "bold", fill = scales::alpha("#FFF7ED", 0.92), colour = "#0F172A", linewidth = 0.25) +
  scale_colour_manual(values = c("All Paired CCA (n=126)" = "#1D4ED8", "Extrahepatic eCCA (n=42)" = "#C2410C"), name = NULL) +
  coord_cartesian(ylim = c(8, 100)) +
  labs(x = NULL, y = "Tumors Above Cohort Nontumor 95th Pct (%)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.4)

pF <- style_sci_panel(pF_raw, "F", "Discovery Paired Union Positivity (> NAT 95th Pct)", subtitle_text = "1,000-Bootstrap 95% CIs (3-Target Union vs Single Gene)")

fig1 <- assemble_sci_bento(list(pA, pB, pC, pD, pE, pF), preset = "bento_6_spatial")
save_sci_figure(
  fig1,
  tiff_path = file.path(out_dir, "TIFF_600DPI", "Figure_1.tiff"),
  png_path  = file.path(out_dir, "PNG_Previews", "Figure_1.png"),
  pdf_path  = file.path(out_dir, "PDF_Vector", "Figure_1.pdf"),
  width_in  = 16.0, height_in = 13.8,
  tiff_dpi  = 600, png_dpi = 300,
  pdf_backend = "native_helvetica"
)
cat("[OK] Rendered 600-dpi LZW TIFF + native Helvetica PDF + 300-dpi PNG for Figure_1
")
