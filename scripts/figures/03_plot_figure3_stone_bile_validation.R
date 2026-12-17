#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggdist)
})

source(file.path("scripts", "figures", "sci_pub_plot_primitives.R"))

proj_dir <- "."
plot_dir <- file.path(proj_dir, "plot_data")
res_dir  <- file.path(proj_dir, "results")
out_dir  <- file.path(proj_dir, "Figure")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return(sprintf("%.2e", p))
  sprintf("%.4f", p)
}

st_all  <- read.delim(file.path(plot_dir, "gate3_5/pxd020349_patient_and_replicate_scores.tsv"), stringsAsFactors = FALSE)
st_inf  <- read.delim(file.path(res_dir, "gate3_5/pxd020349_support_inference.tsv"), stringsAsFactors = FALSE)
st_pair <- read.delim(file.path(res_dir, "gate3_5/pxd020349_paired_auc.tsv"), stringsAsFactors = FALSE)
st_op   <- read.delim(file.path(res_dir, "gate3_5/pxd020349_operating_points.tsv"), stringsAsFactors = FALSE)
psc_inf <- read.delim(file.path(res_dir, "gate3_5/pxd063290_primary_inference.tsv"), stringsAsFactors = FALSE)

s10_aud <- read.delim(file.path(res_dir, "gate3_5/transportability_and_raw_detection_audit.tsv"), stringsAsFactors = FALSE, check.names = FALSE)

st_pat <- st_all[st_all$record_type == "patient", , drop = FALSE]
st_pat$GroupClean <- factor(
  ifelse(st_pat$group == "Cancer", "Cholangiocarcinoma\n(n = 10)", "Benign CBD Stone\n(n = 10)"),
  levels = c("Benign CBD Stone\n(n = 10)", "Cholangiocarcinoma\n(n = 10)")
)
st_pat$Neutrophil_Triad <- rowMeans(st_pat[, c("S100A8", "S100A9", "MPO")], na.rm = TRUE)

# ------------------------------------------------------------------------------
# Panel A (Hero Left, 3 Biologically Accurate Row Groups): 20-Patient Bile EV Proteome
# ------------------------------------------------------------------------------
ord_s <- order(st_pat$GroupClean, -st_pat$Score_Trio)
st_ord <- st_pat[ord_s, , drop = FALSE]

feat_rows <- c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "S100A8", "S100A9", "MPO", "CD163", "C1QB", "CRP")
mat_s <- as.matrix(t(st_ord[, feat_rows, drop = FALSE]))
colnames(mat_s) <- st_ord$patient_id
eff_s <- rowMeans(mat_s[, st_ord$group == "Cancer", drop = FALSE]) - rowMeans(mat_s[, st_ord$group != "Cancer", drop = FALSE])
ylbl_s <- setNames(sprintf("%s (%+.2f)", feat_rows, eff_s[feat_rows]), feat_rows)

hm_s_list <- lapply(feat_rows, function(g) {
  r_grp <- if (g %in% c("GPRC5A", "PROM1", "TACSTD2", "EPCAM")) {
    "Epithelial EV"
  } else if (g %in% c("S100A8", "S100A9", "MPO")) {
    "Neutrophil"
  } else {
    "TAM / Hepatic"
  }
  data.frame(
    PatientID = factor(sub("_Block", " ", st_ord$patient_id), levels = sub("_Block", " ", st_ord$patient_id)),
    Etiology = factor(
      ifelse(st_ord$group == "Cancer", "Cholangiocarcinoma (n = 10)", "Benign CBD Stone (n = 10)"),
      levels = c("Benign CBD Stone (n = 10)", "Cholangiocarcinoma (n = 10)")
    ),
    RowGroup = factor(r_grp, levels = c("Epithelial EV", "Neutrophil", "TAM / Hepatic")),
    Protein = factor(ylbl_s[[g]], levels = rev(unname(ylbl_s))),
    Zval = pmax(pmin(as.numeric(st_ord[[g]]), 2.2), -2.2),
    stringsAsFactors = FALSE
  )
})
hm_s <- do.call(rbind, hm_s_list)

pA_raw <- ggplot(hm_s, aes(x = PatientID, y = Protein, fill = Zval)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  facet_grid(RowGroup ~ Etiology, scales = "free", space = "free") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F8FAFC", high = "#B2182B",
    midpoint = 0, limits = c(-2.2, 2.2), name = "Scaled\nlog2(I+1)"
  ) +
  labs(x = "20 Independent Participant Blocks (Within-Participant Mean Across 3 Technical Runs)", y = NULL) +
  theme_sci_pub(legend_pos = "right") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7.3, face = "bold", colour = "#334155"),
    axis.text.y = element_text(face = "bold", size = 8.1, colour = "#0F172A"),
    panel.grid = element_blank(),
    panel.spacing = grid::unit(4, "pt"),
    strip.background = element_rect(fill = "#E2E8F0", colour = "#334155", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 7.7, colour = "#0F172A"),
    legend.key.height = grid::unit(14, "pt"),
    legend.key.width = grid::unit(8, "pt"),
    legend.title = element_text(size = 7.4, face = "bold"),
    legend.text = element_text(size = 7.2)
  )

pA <- style_sci_panel(
  pA_raw, "A",
  "Participant-Aggregated Bile sEV Proteome (20 Participants, 60 Runs)",
  subtitle_text = "Parentheses Show Mean CCA Minus Stone Shift in Scaled Units"
)

# ------------------------------------------------------------------------------
# Panel B (Top-Right Upper): Participant-Level Raincloud Score Distribution (N = 20)
# ------------------------------------------------------------------------------
r_st_trio <- st_inf[st_inf$feature == "Score_Trio", ]
note_b <- sprintf("Exact P = %s (q = %.3f) | Hedges' g = %.2f", fmt_p(r_st_trio$p[1]), r_st_trio$q_family[1], r_st_trio$hedges_g[1])

pB <- sci_raincloud_panel(
  st_pat, x_col = "GroupClean", y_col = "Score_Trio",
  ylab = "3-Protein Biliary sEV Score",
  stat_note = note_b, palette = "teal_coral",
  tag = "B", title = "Nominal Separation in Choledocholithiasis Bile sEVs"
)

# ------------------------------------------------------------------------------
# Panel C (Top-Right Lower): Epithelial Panel vs Neutrophil Granule Space (n = 10/Group)
# ------------------------------------------------------------------------------
st_pat$HullGroup <- factor(
  ifelse(st_pat$group == "Cancer", "CCA (n = 10)", "CBD Stone (n = 10)"),
  levels = c("CBD Stone (n = 10)", "CCA (n = 10)")
)
r_dl_ep <- st_pair[st_pair$scope == "patient_normalized_primary", ]
stat_c <- c(
  sprintf("3-Protein AUC = %.2f (P = %s, q = %.3f)", r_st_trio$auc[1], fmt_p(r_st_trio$p[1]), r_st_trio$q_family[1]),
  sprintf("vs EPCAM Delta AUC = +%.2f (P = %.3f)", r_dl_ep$estimate[1], r_dl_ep$p[1])
)

pC_raw <- ggplot(st_pat, aes(x = Neutrophil_Triad, y = Score_Trio, colour = HullGroup, shape = HullGroup)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#CBD5E1", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#CBD5E1", linewidth = 0.5) +
  geom_point(size = 3.0, alpha = 0.92) +
  annotate(
    "label",
    x = max(st_pat$Neutrophil_Triad, na.rm = TRUE) + 0.08,
    y = min(st_pat$Score_Trio, na.rm = TRUE) - 0.08,
    hjust = 1, vjust = 0,
    label = paste(stat_c, collapse = "\n"),
    size = 2.32, fontface = "bold",
    fill = scales::alpha("#FFFFFF", 0.92), colour = "#0F172A", linewidth = 0.22
  ) +
  scale_colour_manual(values = c("CBD Stone (n = 10)" = "#0F766E", "CCA (n = 10)" = "#C2410C"), name = NULL) +
  scale_shape_manual(values = c("CBD Stone (n = 10)" = 16, "CCA (n = 10)" = 17), name = NULL) +
  coord_cartesian(
    xlim = range(st_pat$Neutrophil_Triad, na.rm = TRUE) + c(-0.18, 0.18),
    ylim = range(st_pat$Score_Trio, na.rm = TRUE) + c(-0.34, 0.34)
  ) +
  labs(x = "Neutrophil Granule Cargo Mean (S100A8 / S100A9 / MPO)", y = "3-Protein Epithelial sEV Score") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.5)

pC <- style_sci_panel(
  pC_raw, "C",
  "Joint Epithelial Panel vs Neutrophil Cargo Distribution",
  subtitle_text = "Unbounded Participant Scatter (n = 10 Independent Participants / Group)"
)

# ------------------------------------------------------------------------------
# Panel D (Bottom-Left Wide): Empirical ROC Curves (Clean Non-Overlapping Legend)
# ------------------------------------------------------------------------------
calc_emp_roc <- function(scores, is_case, label_str) {
  ths <- sort(unique(c(-Inf, scores, Inf)), decreasing = TRUE)
  pts <- do.call(rbind, lapply(ths, function(t) {
    tpr <- mean(scores[is_case] >= t)
    fpr <- mean(scores[!is_case] >= t)
    data.frame(model = label_str, fpr = fpr, tpr = tpr, stringsAsFactors = FALSE)
  }))
  pts[order(pts$fpr, pts$tpr), , drop = FALSE]
}

is_cca <- st_pat$group == "Cancer"
r_st_ep <- st_inf[st_inf$feature == "Score_EPCAM", ]
r_st_pr <- st_inf[st_inf$feature == "PROM1", ]

lbl_trio <- sprintf("3-Protein Panel (AUC = %.2f, P = %.3f)", r_st_trio$auc[1], r_st_trio$p[1])
lbl_pr   <- sprintf("Single PROM1 (AUC = %.2f, P = %.3f)", r_st_pr$auc[1], r_st_pr$p[1])
lbl_ep   <- sprintf("EPCAM Benchmark (AUC = %.2f, P = %.3f)", r_st_ep$auc[1], r_st_ep$p[1])

roc_st <- rbind(
  calc_emp_roc(st_pat$Score_Trio, is_cca, lbl_trio),
  calc_emp_roc(st_pat$PROM1, is_cca, lbl_pr),
  calc_emp_roc(st_pat$Score_EPCAM, is_cca, lbl_ep)
)
roc_st$model <- factor(roc_st$model, levels = c(lbl_trio, lbl_pr, lbl_ep))

op_st_p  <- s10_aud[s10_aud$`Feature or Contrast` == "Panel Sensitivity at 90% Target Specificity", ]
op_st_e  <- s10_aud[s10_aud$`Feature or Contrast` == "EPCAM Sensitivity at 90% Target Specificity", ]
op_st_sp <- s10_aud[s10_aud$`Feature or Contrast` == "Empirical Specificity at 90% Target (Panel & EPCAM)", ]
inset_d <- paste(
  c(
    sprintf("Panel 95%% CI: %.2f-%.2f (q = %.3f)", r_st_trio$delong_lo[1], r_st_trio$delong_hi[1], r_st_trio$q_family[1]),
    sprintf(
      "At %.0f%% Spec (%.0f-%.0f%%): Panel %.0f%% (%.0f-%.0f%%) vs EPCAM %.0f%% (%.0f-%.0f%%)",
      as.numeric(op_st_sp$`Primary Estimate`[1])*100, as.numeric(op_st_sp$`95% CI Low`[1])*100, as.numeric(op_st_sp$`95% CI High`[1])*100,
      as.numeric(op_st_p$`Primary Estimate`[1])*100, as.numeric(op_st_p$`95% CI Low`[1])*100, as.numeric(op_st_p$`95% CI High`[1])*100,
      as.numeric(op_st_e$`Primary Estimate`[1])*100, as.numeric(op_st_e$`95% CI Low`[1])*100, as.numeric(op_st_e$`95% CI High`[1])*100
    )
  ),
  collapse = "\n"
)

pD_raw <- ggplot(roc_st, aes(x = fpr, y = tpr, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.5) +
  geom_step(linewidth = 0.95) +
  annotate("label", x = 0.98, y = 0.03, hjust = 1, vjust = 0, label = inset_d,
           size = 2.38, fontface = "bold", fill = scales::alpha("#FFFFFF", 0.92), colour = "#0F172A", linewidth = 0.22) +
  scale_colour_manual(values = setNames(c("#0F766E", "#D97706", "#2563EB"), c(lbl_trio, lbl_pr, lbl_ep)), name = NULL) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("bottomright", ncol = 1, text_size = 7.3) +
  theme(legend.position.inside = c(0.98, 0.44), legend.justification.inside = c(1, 1))

pD <- style_sci_panel(pD_raw, "D", "Empirical Participant-Level ROC Curves in Stone Bile sEVs", subtitle_text = "10 CCA vs 10 Benign CBD Stone Participants")

# ------------------------------------------------------------------------------
# Panel E (Bottom-Right): Unscaled Within-Cohort AUC Matrix With Exact 95% CIs
# ------------------------------------------------------------------------------
feats_e <- c("Score_Trio", "GPRC5A", "PROM1", "TACSTD2", "EPCAM", "Myeloid")
disp_e  <- c("Score_Trio" = "3-Protein Panel", "GPRC5A" = "GPRC5A", "PROM1" = "PROM1",
             "TACSTD2" = "TACSTD2", "EPCAM" = "EPCAM", "Myeloid" = "6-Gene Inflam. Ctrl")

ce_rows <- list()
for (f in feats_e) {
  rs <- st_inf[st_inf$feature == f, ]
  rp <- psc_inf[psc_inf$feature == f, ]
  ce_rows[[length(ce_rows) + 1]] <- data.frame(
    marker = disp_e[[f]],
    cohort = "CBD Stone Bile sEV\n(PXD020349, N = 20)",
    auc    = rs$auc[1],
    lbl    = sprintf("%.2f\n[%.2f-%.2f]", rs$auc[1], rs$delong_lo[1], rs$delong_hi[1]),
    p_val  = rs$p[1],
    stringsAsFactors = FALSE
  )
  ce_rows[[length(ce_rows) + 1]] <- data.frame(
    marker = disp_e[[f]],
    cohort = "Concurrent PSC Bile sEV\n(PXD063290, N = 73)",
    auc    = rp$auc[1],
    lbl    = sprintf("%.2f\n[%.2f-%.2f]", rp$auc[1], rp$delong_lo[1], rp$delong_hi[1]),
    p_val  = rp$p[1],
    stringsAsFactors = FALSE
  )
}
ce_df <- do.call(rbind, ce_rows)
ce_df$marker <- factor(ce_df$marker, levels = rev(unname(disp_e)))
ce_df$cohort <- factor(ce_df$cohort, levels = unique(ce_df$cohort))
ce_df$txt_col <- ifelse(abs(ce_df$auc - 0.5) > 0.24, "#FFFFFF", "#0F172A")

pE_raw <- ggplot(ce_df, aes(x = cohort, y = marker, fill = auc)) +
  geom_tile(colour = "white", linewidth = 0.9) +
  geom_text(aes(label = lbl, colour = txt_col), size = 2.65, fontface = "bold", lineheight = 0.92) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F8FAFC", high = "#B2182B",
    midpoint = 0.50, limits = c(0.25, 0.85), name = "Unscaled\nAUC"
  ) +
  labs(x = NULL, y = NULL) +
  theme_sci_pub(legend_pos = "right") +
  theme(
    axis.text.x = element_text(face = "bold", size = 7.7, colour = "#0F172A"),
    axis.text.y = element_text(face = "bold", size = 8.0, colour = "#0F172A"),
    panel.grid = element_blank(),
    legend.key.height = grid::unit(14, "pt"),
    legend.key.width = grid::unit(8, "pt"),
    legend.title = element_text(size = 7.4, face = "bold"),
    legend.text = element_text(size = 7.1)
  )

cc_trio <- s10_aud[s10_aud$`Feature or Contrast` == "Three-Protein EV Panel (Stone minus PSC)", ]
pE <- style_sci_panel(
  pE_raw, "E",
  "Unscaled Within-Cohort AUC Across Two Public Bile Sets",
  subtitle_text = sprintf(
    "Cross-Cohort Panel Delta AUC = %+.2f (95%% CI %+.2f to %+.2f, P = %.3f)",
    as.numeric(cc_trio$`Primary Estimate`[1]),
    as.numeric(cc_trio$`95% CI Low`[1]),
    as.numeric(cc_trio$`95% CI High`[1]),
    as.numeric(cc_trio$`P Value`[1])
  )
)

fig3 <- assemble_sci_bento(list(pA, pB, pC, pD, pE), preset = "bento_5_hero_tl")
save_sci_figure(
  fig3,
  tiff_path = file.path(out_dir, "TIFF_600DPI", "Figure_3.tiff"),
  png_path  = file.path(out_dir, "PNG_Previews", "Figure_3.png"),
  pdf_path  = file.path(out_dir, "PDF_Vector", "Figure_3.pdf"),
  width_in  = 15.8, height_in = 13.0,
  tiff_dpi  = 600, png_dpi = 300,
  pdf_backend = "native_helvetica"
)
cat("[OK] Rendered 600-dpi LZW TIFF + native Helvetica PDF + 300-dpi PNG for Figure_3\n")
