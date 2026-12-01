#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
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

ca_long <- read.delim(file.path(proj_dir, "plot_data/gate3_5/ca199_normal_dual_cohort_patient_long.tsv"), stringsAsFactors = FALSE)
ca_cov  <- read.delim(file.path(proj_dir, "results/gate3_5/ca199_coverage_and_contrasts.tsv"), stringsAsFactors = FALSE)
ca_sp   <- read.delim(file.path(proj_dir, "results/gate3_5/ca199_stability_and_spearman.tsv"), stringsAsFactors = FALSE)
dil_crv <- read.delim(file.path(proj_dir, "plot_data/gate3_5/gse151530_brushing_dilution_donor_curves.tsv"), stringsAsFactors = FALSE)
dil_inf <- read.delim(file.path(proj_dir, "results/gate3_5/gse151530_low_purity_brushing_simulation.tsv"), stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# Panel A (Hero Left, 2 sub-rows): Preoperative Serum CA19-9 vs Composite Surgical Tissue Score
# ------------------------------------------------------------------------------
ca_long$CA19_num <- suppressWarnings(as.numeric(as.character(ca_long$ca19_exact)))
ca_long$Score_Trio_num <- suppressWarnings(as.numeric(as.character(ca_long$Score_Trio)))
prot_long <- ca_long[ca_long$assay == "protein" & !is.na(ca_long$Score_Trio_num) & !is.na(ca_long$CA19_num) & ca_long$CA19_num > 0, , drop = FALSE]
prot_long$Score_Trio <- prot_long$Score_Trio_num
prot_long$log10_ca19 <- log10(prot_long$CA19_num)
prot_long$StageGroup <- ifelse(tolower(as.character(prot_long$early)) == "true", "TNM Stage I-II", "TNM Stage III-IV")
zen_lbl <- "Zenodo Tumor Proteomics (n = 202 exact CA19-9)"
fu_lbl  <- "FU-iCCA Tumor Proteomics (n = 207 evaluable)"
prot_long$CohortFacet <- factor(
  ifelse(prot_long$cohort == "Zenodo", zen_lbl, fu_lbl),
  levels = c(zen_lbl, fu_lbl)
)

sp_zen <- ca_sp[ca_sp$cohort == "Zenodo" & ca_sp$assay == "protein" & ca_sp$metric == "continuous_log10_CA19_Spearman", ]
sp_fu  <- ca_sp[ca_sp$cohort == "FU-iCCA" & ca_sp$assay == "protein" & ca_sp$metric == "continuous_log10_CA19_Spearman", ]

ymax_map <- tapply(prot_long$Score_Trio, prot_long$CohortFacet, max, na.rm = TRUE)
ann_df <- data.frame(
  CohortFacet = factor(c(zen_lbl, fu_lbl), levels = c(zen_lbl, fu_lbl)),
  lbl = c(
    sprintf("Spearman r = %.2f (P = %s)", sp_zen$estimate[1], fmt_p(sp_zen$p[1])),
    sprintf("Spearman r = %.2f (P = %s)", sp_fu$estimate[1], fmt_p(sp_fu$p[1]))
  ),
  x = c(0.05, 0.05),
  y = c(unname(ymax_map[zen_lbl]) * 0.89, unname(ymax_map[fu_lbl]) * 0.89),
  stringsAsFactors = FALSE
)

pA_raw <- ggplot(prot_long, aes(x = log10_ca19, y = Score_Trio, colour = StageGroup)) +
  annotate("rect", xmin = -Inf, xmax = log10(37), ymin = 0, ymax = Inf, fill = "#F1F5F9", alpha = 0.70) +
  geom_vline(xintercept = log10(37), linetype = "dashed", colour = "#B91C1C", linewidth = 0.55) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#64748B", linewidth = 0.45) +
  geom_point(size = 1.65, alpha = 0.78) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, colour = "#0F172A", fill = "#CBD5E1", linewidth = 0.65) +
  geom_label(
    data = ann_df, aes(x = x, y = y, label = lbl),
    inherit.aes = FALSE, hjust = 0, size = 2.55, fontface = "bold",
    fill = scales::alpha("#FFFFFF", 0.90), colour = "#0F172A", linewidth = 0.2
  ) +
  facet_wrap(~ CohortFacet, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("TNM Stage I-II" = "#7C3AED", "TNM Stage III-IV" = "#D97706"), name = NULL) +
  labs(x = "Preoperative Serum log10(CA19-9, U/mL) (Dashed Line = 37 U/mL)", y = "Composite Surgical Tissue Score (Median/MAD Units)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 7.6)

pA <- style_sci_panel(pA_raw, "A", "Surgical Tumor Tissue Score vs Preoperative Serum CA19-9")

# ------------------------------------------------------------------------------
# Panel B (Top-Right Upper): Paired Tumor-over-NAT Elevation Including EPCAM Benchmark
# ------------------------------------------------------------------------------
sub_b_fc <- ca_cov[
  ca_cov$cohort == "Zenodo" & ca_cov$assay == "RNA" &
  ca_cov$stratum %in% c("CA19_lt37", "early_CA19_lt37") &
  ca_cov$threshold_rule == "paired_log2_one_plus_T_minus_NAT_gt1" &
  ca_cov$feature %in% c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "Trio_any"),
  , drop = FALSE
]
sub_b_fc$Marker <- factor(
  ifelse(sub_b_fc$feature == "Trio_any", "3-Protein Union", sub_b_fc$feature),
  levels = c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "3-Protein Union")
)
sub_b_fc$Subgroup <- factor(
  ifelse(sub_b_fc$stratum == "CA19_lt37", "All CA19-9 < 37 (n=44 pairs)", "Stage I-II & CA19-9 < 37 (n=37 pairs)"),
  levels = c("All CA19-9 < 37 (n=44 pairs)", "Stage I-II & CA19-9 < 37 (n=37 pairs)")
)

pB_raw <- ggplot(sub_b_fc, aes(x = Marker, y = estimate * 100, fill = Subgroup)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.66, colour = "#1E293B", linewidth = 0.35, alpha = 0.90) +
  geom_text(
    aes(label = sprintf("%.1f%%", estimate * 100)),
    position = position_dodge(width = 0.75), vjust = -0.45, size = 2.35, fontface = "bold", colour = "#0F172A"
  ) +
  scale_fill_manual(values = c("All CA19-9 < 37 (n=44 pairs)" = "#475569", "Stage I-II & CA19-9 < 37 (n=37 pairs)" = "#0284C7"), name = NULL) +
  coord_cartesian(ylim = c(0, 110)) +
  labs(x = NULL, y = "Pairs With log2(T + 1) - log2(NAT + 1) > 1 (%)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.3)

pB <- style_sci_panel(pB_raw, "B", "Paired Tissue Positivity in CA19-9-Normal Patients (With EPCAM)", subtitle_text = "Zenodo Paired Transcriptomics (Discovery-Linked)")

# ------------------------------------------------------------------------------
# Panel C (Top-Right Lower): Uniform Proteomic Upper-Quartile (>q75) Coverage Matrix
# ------------------------------------------------------------------------------
sub_c_specs <- list(
  list(coh = "FU-iCCA", asy = "protein", st = "CA19_lt37",       rl = "unlabelled_within_assay_q75", lbl = "FU-iCCA\nCA19-9<37 (n=93)"),
  list(coh = "FU-iCCA", asy = "protein", st = "early_CA19_lt37", rl = "unlabelled_within_assay_q75", lbl = "FU-iCCA\nStage I-II+<37 (n=69)"),
  list(coh = "FU-iCCA", asy = "protein", st = "CA19_ge37",       rl = "unlabelled_within_assay_q75", lbl = "FU-iCCA\nCA19-9>=37 (n=114)"),
  list(coh = "Zenodo",  asy = "protein", st = "CA19_lt37",       rl = "unlabelled_within_assay_q75", lbl = "Zenodo\nCA19-9<37 (n=71)"),
  list(coh = "Zenodo",  asy = "protein", st = "eCCA",            rl = "unlabelled_within_assay_q75", lbl = "Zenodo\neCCA (n=103)")
)
c_rows <- list()
for (sp in sub_c_specs) {
  for (ft in c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "Trio_any")) {
    rr <- ca_cov[ca_cov$cohort == sp$coh & ca_cov$assay == sp$asy & ca_cov$stratum == sp$st & ca_cov$threshold_rule == sp$rl & ca_cov$feature == ft, ]
    if (nrow(rr) > 0) {
      c_rows[[length(c_rows) + 1]] <- data.frame(
        marker = ifelse(ft == "Trio_any", "3-Protein Union", ft),
        stratum = sp$lbl,
        pct = rr$estimate[1] * 100,
        stringsAsFactors = FALSE
      )
    }
  }
}
c_df <- do.call(rbind, c_rows)
c_df$marker  <- factor(c_df$marker, levels = rev(c("3-Protein Union", "EPCAM", "TACSTD2", "PROM1", "GPRC5A")))
c_df$stratum <- factor(c_df$stratum, levels = vapply(sub_c_specs, `[[`, "", "lbl"))

pC_raw <- ggplot(c_df, aes(x = stratum, y = marker, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), size = 2.60, fontface = "bold", colour = ifelse(c_df$pct >= 46, "white", "#0F172A")) +
  scale_fill_gradient2(low = "#F1F5F9", mid = "#60A5FA", high = "#0F766E", midpoint = 35, name = "Upper-Q\nPositivity (%)") +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(legend_pos = "right") +
  theme(axis.text.x = element_text(angle = 18, hjust = 1, size = 7.4, face = "bold"),
        axis.text.y = element_text(face = "bold", size = 8.1),
        panel.grid.major.y = element_blank())

pC <- style_sci_panel(pC_raw, "C", "Proteomic Upper-Quartile (>q75) Positivity Across Cohorts", subtitle_text = "Uniform Outcome-Blinded 75th-Percentile Cutoff")

# ------------------------------------------------------------------------------
# Panel D (Bottom-Left Wide): 9-Donor Pseudobulk Admixture Trajectories
# ------------------------------------------------------------------------------
feat_cols_de <- c(
  "3-Protein Panel"                        = "#0F766E",
  "EPCAM Benchmark"                        = "#2563EB",
  "Excluded CLIC1 (Macrophage-Confounded)" = "#DC2626"
)

dil_crv$FeatureLabel <- factor(
  dil_crv$feature,
  levels = c("Score_Trio", "Score_EPCAM", "CLIC1"),
  labels = names(feat_cols_de)
)
dil_sum <- aggregate(delta_vs_0 ~ malignant_fraction + FeatureLabel, data = dil_crv, FUN = function(v) {
  c(med = median(v), q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)))
})
dil_sum_df <- data.frame(
  malignant_fraction = dil_sum$malignant_fraction * 100,
  FeatureLabel = dil_sum$FeatureLabel,
  med = dil_sum$delta_vs_0[, "med"],
  q25 = dil_sum$delta_vs_0[, "q25"],
  q75 = dil_sum$delta_vs_0[, "q75"]
)

pD_raw <- ggplot(dil_sum_df, aes(x = malignant_fraction, y = med, colour = FeatureLabel, fill = FeatureLabel)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.45) +
  annotate("rect", xmin = 5, xmax = 15, ymin = -Inf, ymax = Inf, fill = "#FEF3C7", alpha = 0.48) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  annotate("label", x = 10, y = -1.25, label = "10%-15% Admixture\nTest Window", size = 2.40, fontface = "bold", fill = scales::alpha("#FFFBEB", 0.92), colour = "#92400E", linewidth = 0.25) +
  scale_colour_manual(values = feat_cols_de, name = NULL) +
  scale_fill_manual(values = feat_cols_de, name = NULL) +
  scale_x_continuous(breaks = c(0, 5, 10, 15, 30, 50, 100)) +
  labs(x = "Simulated Malignant Epithelial Pseudobulk Weight in Macrophage + Fibroblast Background (%)", y = "Raw Paired Score Shift Over Pure Stroma") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.6)

pD <- style_sci_panel(pD_raw, "D", "Donor-Level Pseudobulk Epithelial Admixture Trajectory", subtitle_text = "GSE151530 Matched iCCA Donors (n = 9, Raw Median & IQR)")

# ------------------------------------------------------------------------------
# Panel E (Bottom-Right): Identical Color Mapping Raincloud at 10% Admixture
# ------------------------------------------------------------------------------
d10 <- dil_crv[abs(dil_crv$malignant_fraction - 0.10) < 1e-6, , drop = FALSE]
d10$ShortFeat <- factor(
  d10$feature,
  levels = c("CLIC1", "Score_Trio", "Score_EPCAM"),
  labels = c("Excluded\nCLIC1", "3-Protein\nPanel", "EPCAM\nBenchmark")
)
i10_trio <- dil_inf[abs(dil_inf$fraction - 0.10) < 1e-6 & dil_inf$feature == "Score_Trio", ]
i10_ep   <- dil_inf[abs(dil_inf$fraction - 0.10) < 1e-6 & dil_inf$feature == "Score_EPCAM", ]
i10_clic <- dil_inf[abs(dil_inf$fraction - 0.10) < 1e-6 & dil_inf$feature == "CLIC1", ]
note_e <- sprintf(
  "10%% Weight: Panel %.2f SD (P=%s) | EPCAM %.2f SD (P=%s) | CLIC1 P=%s",
  i10_trio$median_delta_over_baseline_SD[1], fmt_p(i10_trio$p[1]),
  i10_ep$median_delta_over_baseline_SD[1], fmt_p(i10_ep$p[1]),
  fmt_p(i10_clic$p[1])
)

cols_e <- c("Excluded\nCLIC1" = "#DC2626", "3-Protein\nPanel" = "#0F766E", "EPCAM\nBenchmark" = "#2563EB")
pE_raw <- ggplot(d10, aes(x = ShortFeat, y = delta_vs_0, fill = ShortFeat, colour = ShortFeat)) +
  ggdist::stat_halfeye(adjust = 0.7, width = 0.52, .width = 0, justification = -0.22, point_colour = NA, alpha = 0.78) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", colour = "#0F172A", linewidth = 0.45, alpha = 0.92) +
  geom_point(position = position_jitter(width = 0.06, seed = 42), size = 1.9, alpha = 0.88) +
  annotate("text", x = 2.0, y = max(d10$delta_vs_0, na.rm = TRUE) * 1.09, label = note_e, size = 2.40, fontface = "bold.italic", colour = "#0F172A") +
  scale_fill_manual(values = cols_e, guide = "none") +
  scale_colour_manual(values = cols_e, guide = "none") +
  coord_cartesian(ylim = c(min(d10$delta_vs_0, na.rm = TRUE) - 0.15, max(d10$delta_vs_0, na.rm = TRUE) * 1.16)) +
  labs(x = NULL, y = "Raw Paired Increment at 10% Weight") +
  theme_sci_pub(legend_pos = "none")

pE <- style_sci_panel(pE_raw, "E", "10% Epithelial Admixture Contrast (n = 9 Matched Donors)", subtitle_text = "Consistent Color Semantics With Panel D")

fig4 <- assemble_sci_bento(list(pA, pB, pC, pD, pE), preset = "bento_5_hero_tl")
save_sci_figure(
  fig4,
  tiff_path = file.path(out_dir, "TIFF_600DPI", "Figure_4.tiff"),
  png_path  = file.path(out_dir, "PNG_Previews", "Figure_4.png"),
  pdf_path  = file.path(out_dir, "PDF_Vector", "Figure_4.pdf"),
  width_in  = 16.0, height_in = 13.4,
  tiff_dpi  = 600, png_dpi = 300,
  pdf_backend = "native_helvetica"
)
cat("[OK] Rendered 600-dpi LZW TIFF + native Helvetica PDF + 300-dpi PNG for Figure_4
")
