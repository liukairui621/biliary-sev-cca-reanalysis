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
  sprintf("%.3f", p)
}

psc_pat   <- read.delim(file.path(plot_dir, "gate3_5/pxd063290_patient_level_scores.tsv"), stringsAsFactors = FALSE)
psc_crv   <- read.delim(file.path(plot_dir, "gate3_5/pxd063290_roc_calibration_dca_curves.tsv"), stringsAsFactors = FALSE)
psc_prim  <- read.delim(file.path(res_dir, "gate3_5/pxd063290_primary_inference.tsv"), stringsAsFactors = FALSE)
psc_typeb <- read.delim(file.path(res_dir, "gate3_5/pxd063290_type_b_inference.tsv"), stringsAsFactors = FALSE)
psc_pair  <- read.delim(file.path(res_dir, "gate3_5/pxd063290_paired_auc.tsv"), stringsAsFactors = FALSE)
psc_cal   <- read.delim(file.path(res_dir, "gate3_5/pxd063290_calibration.tsv"), stringsAsFactors = FALSE)
psc_w050  <- read.delim(file.path(res_dir, "gate3_5/pxd063290_w050_missingness_audit.tsv"), stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# Panel A (Top-Left): Participant-Level Score Distribution Across PSC Strata & AIH
# ------------------------------------------------------------------------------
keep_grps <- c("PSC", "PSC-CCA", "PSC to CCA", "AIH")
sub_a <- psc_pat[tolower(as.character(psc_pat$cross_group)) == "false" & psc_pat$group %in% keep_grps, , drop = FALSE]
cnt_a <- table(factor(sub_a$group, levels = keep_grps))
sub_a$GroupLabel <- factor(
  sub_a$group,
  levels = keep_grps,
  labels = c(
    sprintf("Isolated PSC\n(n = %d)", cnt_a[["PSC"]]),
    sprintf("Concurrent\nPSC-CCA (n = %d)", cnt_a[["PSC-CCA"]]),
    sprintf("Unique Follow-Up\nPSC-to-CCA (n = %d)", cnt_a[["PSC to CCA"]]),
    sprintf("Autoimmune\nHepatitis (n = %d)", cnt_a[["AIH"]])
  )
)
r_trio <- psc_prim[psc_prim$feature == "Score_Trio", ]
r_aih  <- psc_typeb[grepl("AIH", psc_typeb$scope, ignore.case = TRUE) & psc_typeb$feature == "Score_Trio", ]
note_a <- sprintf(
  "PSC-CCA vs PSC: AUC = %.3f (P = %s) | AIH vs PSC: AUC = %.3f (P = %s)\n(Unique-group plot; Table S4 PSC-to-CCA n = 9 includes 1 cross-group ID)",
  r_trio$auc[1], fmt_p(r_trio$p[1]), r_aih$auc[1], fmt_p(r_aih$p[1])
)

pA <- sci_raincloud_panel(
  sub_a, x_col = "GroupLabel", y_col = "Score_Trio",
  ylab = "3-Protein Biliary sEV Score (Median/MAD)",
  stat_note = note_a, palette = "npg",
  tag = "A", title = "Score Overlap Under Chronic Sclerosing Cholangitis"
)

# ------------------------------------------------------------------------------
# Panel B (Top-Right Wide Hero): Benign PSC Detection Profile Heatmap
# ------------------------------------------------------------------------------
sub_b <- psc_pat[tolower(as.character(psc_pat$strict_primary)) == "true", , drop = FALSE]
ord_b <- order(sub_b$group == "PSC", -sub_b$Score_Trio)
sub_b <- sub_b[ord_b, , drop = FALSE]
sub_b$PatIdx <- factor(paste0("P", seq_len(nrow(sub_b))), levels = paste0("P", seq_len(nrow(sub_b))))

det_ctrl <- setNames(psc_w050$detected_controls / psc_w050$n_controls * 100, psc_w050$gene)
det_krt  <- mean(sub_b$log_LOD_KRT19[sub_b$group == "PSC"] > 0) * 100
genes_b  <- c("GPRC5A", "PROM1", "TACSTD2", "EPCAM", "KRT19")
det_map  <- c(det_ctrl["GPRC5A"], det_ctrl["PROM1"], det_ctrl["TACSTD2"], det_ctrl["EPCAM"], "KRT19" = det_krt)
names(det_map) <- genes_b
ylbl_b <- setNames(sprintf("%s (%.1f%% PSC+)", genes_b, det_map[genes_b]), genes_b)

hm_b_list <- lapply(genes_b, function(g) {
  nd_col <- paste0("non_detect_", g)
  is_nd  <- if (nd_col %in% names(sub_b)) tolower(as.character(sub_b[[nd_col]])) == "true" else (sub_b[[paste0("log_LOD_", g)]] <= 0)
  data.frame(
    PatIdx = sub_b$PatIdx,
    Diagnosis = factor(
      ifelse(sub_b$group == "PSC-CCA", "Concurrent\nPSC-CCA (n = 16)", "Isolated Benign\nPSC (n = 57)"),
      levels = c("Concurrent\nPSC-CCA (n = 16)", "Isolated Benign\nPSC (n = 57)")
    ),
    Gene = factor(ylbl_b[[g]], levels = rev(unname(ylbl_b))),
    Zval = pmax(pmin(as.numeric(sub_b[[g]]), 2.2), -2.2),
    NonDetect = is_nd,
    stringsAsFactors = FALSE
  )
})
hm_b <- do.call(rbind, hm_b_list)

pB_raw <- ggplot(hm_b, aes(x = PatIdx, y = Gene, fill = Zval)) +
  geom_tile(colour = "white", linewidth = 0.14) +
  geom_point(
    data = hm_b[hm_b$NonDetect, , drop = FALSE],
    aes(x = PatIdx, y = Gene),
    inherit.aes = FALSE, shape = 4, size = 1.15, stroke = 0.45, colour = "#0F172A"
  ) +
  facet_grid(. ~ Diagnosis, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F8FAFC", high = "#B2182B",
    midpoint = 0, limits = c(-2.2, 2.2), name = "Scaled\nlog2(I+1)"
  ) +
  labs(x = "73 Strict Concurrent Participants Ordered by Panel Score ('x' Marks Mass-Spec Non-Detects)", y = NULL) +
  theme_sci_pub(legend_pos = "right") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(face = "bold", size = 8.2, colour = "#0F172A"),
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(5, "pt"),
    strip.background = element_rect(fill = "#E2E8F0", colour = "#334155", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 7.3, lineheight = 0.90, colour = "#0F172A"),
    legend.key.height = grid::unit(12, "pt"),
    legend.key.width = grid::unit(8, "pt"),
    legend.title = element_text(size = 7.4, face = "bold"),
    legend.text = element_text(size = 7.2)
  )

pB <- style_sci_panel(
  pB_raw, "B",
  sprintf("PSC Bile sEV Abundance & Detection (PROM1 %.1f%%, TACSTD2 %.1f%% in Benign PSC)", det_ctrl["PROM1"], det_ctrl["TACSTD2"]),
  subtitle_text = "KRT19 Included as Biliary Epithelial Abundance Reference"
)

# ------------------------------------------------------------------------------
# Panel C (Bottom-Left Square): Paired ROC Curve (Non-Overlapping Top-Left Legend)
# ------------------------------------------------------------------------------
roc_df <- psc_crv[psc_crv$record_type == "ROC" & psc_crv$method %in% c("Score_Trio", "Score_EPCAM"), , drop = FALSE]
r_ep <- psc_prim[psc_prim$feature == "Score_EPCAM", ]
r_dl <- psc_pair[psc_pair$scope == "strict_primary", ]

lbl_trio_c <- sprintf("3-Protein Panel (AUC = %.3f)", r_trio$auc[1])
lbl_ep_c   <- sprintf("EPCAM Benchmark (AUC = %.3f)", r_ep$auc[1])
roc_df$Model <- factor(
  ifelse(roc_df$method == "Score_Trio", lbl_trio_c, lbl_ep_c),
  levels = c(lbl_trio_c, lbl_ep_c)
)

inset_c <- paste(
  c(
    sprintf("3-Protein CI: %.3f-%.3f", r_trio$delong_lo[1], r_trio$delong_hi[1]),
    sprintf("EPCAM CI: %.3f-%.3f", r_ep$delong_lo[1], r_ep$delong_hi[1]),
    sprintf("Paired Delta AUC = +%.3f (P = %s)", r_dl$estimate[1], fmt_p(r_dl$p[1]))
  ),
  collapse = "\n"
)

pC_raw <- ggplot(roc_df, aes(x = fpr, y = tpr, colour = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.5) +
  geom_step(linewidth = 0.95) +
  annotate("label", x = 0.98, y = 0.03, hjust = 1, vjust = 0, label = inset_c,
           size = 2.38, fontface = "bold", fill = scales::alpha("#FFFFFF", 0.92), colour = "#0F172A", linewidth = 0.22) +
  scale_colour_manual(values = setNames(c("#0F766E", "#2563EB"), c(lbl_trio_c, lbl_ep_c)), name = NULL) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.4)

pC <- style_sci_panel(pC_raw, "C", "Primary PSC Bile sEV Discrimination (Unsupported)", subtitle_text = "Strict Concurrent Contrast (16 PSC-CCA vs 57 PSC)")

# ------------------------------------------------------------------------------
# Panel D (Bottom-Middle Square): Matched-Axis Smooth LOOCV Calibration
# ------------------------------------------------------------------------------
c_trio <- psc_cal[psc_cal$method == "Score_Trio", ]
c_ep   <- psc_cal[psc_cal$method == "Score_EPCAM", ]
sub_d  <- psc_pat[tolower(as.character(psc_pat$strict_primary)) == "true", , drop = FALSE]
sub_d$y_num <- ifelse(sub_d$group == "PSC-CCA", 1, 0)

lbl_trio_d <- sprintf("3-Protein Panel (Brier = %.3f)", c_trio$brier[1])
lbl_ep_d   <- sprintf("EPCAM Benchmark (Brier = %.3f)", c_ep$brier[1])

oof_long <- rbind(
  data.frame(pred = as.numeric(sub_d$Score_Trio_oof_observed), obs = sub_d$y_num, Model = lbl_trio_d, stringsAsFactors = FALSE),
  data.frame(pred = as.numeric(sub_d$Score_EPCAM_oof_observed), obs = sub_d$y_num, Model = lbl_ep_d, stringsAsFactors = FALSE)
)
oof_long$Model <- factor(oof_long$Model, levels = c(lbl_trio_d, lbl_ep_d))

mk_tertiles <- function(df_m) {
  brks <- unique(quantile(df_m$pred, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE))
  grp <- cut(df_m$pred, breaks = brks, include.lowest = TRUE)
  out <- aggregate(cbind(pred, obs) ~ grp, data = df_m, FUN = mean)
  out$Model <- df_m$Model[1]
  out
}
tert_df <- rbind(
  mk_tertiles(oof_long[oof_long$Model == lbl_trio_d, ]),
  mk_tertiles(oof_long[oof_long$Model == lbl_ep_d, ])
)
tert_df$Model <- factor(tert_df$Model, levels = c(lbl_trio_d, lbl_ep_d))

pD_raw <- ggplot(oof_long, aes(x = pred, y = obs, colour = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.5) +
  geom_hline(yintercept = mean(sub_d$y_num), linetype = "dotted", colour = "#94A3B8", linewidth = 0.45) +
  geom_smooth(method = "glm", formula = y ~ x, method.args = list(family = "binomial"), se = FALSE, linewidth = 0.85) +
  geom_point(data = tert_df, aes(x = pred, y = obs, colour = Model), size = 2.8) +
  scale_colour_manual(values = setNames(c("#0F766E", "#2563EB"), c(lbl_trio_d, lbl_ep_d)), name = NULL) +
  coord_cartesian(xlim = c(0.05, 0.48), ylim = c(0.0, 0.48)) +
  labs(x = "Leave-One-Out Predicted Probability", y = "Observed PSC-CCA Proportion (Tertiles & Logistic Fit)") +
  theme_sci_pub(legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.3)

pD <- style_sci_panel(
  pD_raw, "D",
  "Exploratory Leave-One-Out Calibration (Matched Axes)",
  subtitle_text = sprintf("Full-Cohort Null Brier = %.3f | LOO Intercept Null = 0.176", c_trio$brier_null[1])
)

# ------------------------------------------------------------------------------
# Panel E (Bottom-Right Square): Decision Curve Analysis (DCA)
# ------------------------------------------------------------------------------
obs_prev <- 16 / 73
dca_df <- psc_crv[
  psc_crv$record_type == "DCA" &
  abs(suppressWarnings(as.numeric(psc_crv$prevalence)) - obs_prev) < 0.005 &
  psc_crv$threshold_probability <= 0.55,
  , drop = FALSE
]
dca_df$Model <- factor(
  dca_df$method,
  levels = c("Score_Trio", "Score_EPCAM", "treat_all", "treat_none"),
  labels = c("3-Protein Panel", "EPCAM Benchmark", "Intervene All", "Intervene None")
)

nb_trio <- dca_df$net_benefit[dca_df$method == "Score_Trio"]
nb_comp <- pmax(
  dca_df$net_benefit[dca_df$method == "Score_EPCAM"],
  dca_df$net_benefit[dca_df$method == "treat_all"],
  dca_df$net_benefit[dca_df$method == "treat_none"]
)
max_nb_gain <- max(nb_trio - nb_comp, na.rm = TRUE)

pE <- sci_dca_panel(
  dca_df, thresh_col = "threshold_probability", nb_col = "net_benefit", model_col = "Model",
  xlab = "Threshold Probability (Observed Prevalence = 16/73)", ylab = "Cross-Validated Net Benefit",
  palette = "npg",
  subtitle = sprintf("Max Incremental Gain vs Best Alt. = +%.3f (2/112 Thresholds > 0)", max_nb_gain),
  tag = "E", title = "Exploratory Internal Decision Curve Analysis"
)

fig2 <- assemble_sci_bento(list(pA, pB, pC, pD, pE), preset = "clinical_2_over_3")
save_sci_figure(
  fig2,
  tiff_path = file.path(out_dir, "TIFF_600DPI", "Figure_2.tiff"),
  png_path  = file.path(out_dir, "PNG_Previews", "Figure_2.png"),
  pdf_path  = file.path(out_dir, "PDF_Vector", "Figure_2.pdf"),
  width_in  = 15.6, height_in = 11.8,
  tiff_dpi  = 600, png_dpi = 300,
  pdf_backend = "native_helvetica"
)
cat("[OK] Rendered 600-dpi LZW TIFF + native Helvetica PDF + 300-dpi PNG for Figure_2\n")
