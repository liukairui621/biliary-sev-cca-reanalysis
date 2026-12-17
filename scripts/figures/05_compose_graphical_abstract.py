#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compose pure-vector Multi-Omics Atlas Graphical Abstract from project plot_data and results."""
import csv
import html
import io
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

sys.path.insert(0, "scripts")
import ga_mini_panel_primitives as mpp

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]

ICON_DIR = Path("assets/svg_bioicons")
RSVG_BIN = "rsvg-convert"


def _fig_to_inner_svg(fig, x: float, y: float, w: float, h: float, uid: str) -> str:
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight", pad_inches=0.03, transparent=True)
    plt.close(fig)
    return mpp.embed_svg_fragment(buf.getvalue(), x, y, w, h, uid)


def _load_icon_svg(stem: str, x: float, y: float, w: float, h: float, uid: str) -> str:
    raw = (ICON_DIR / f"{stem}.svg").read_text(encoding="utf-8")
    return mpp.embed_svg_fragment(raw, x, y, w, h, uid)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_ga(plot_dir: Path, res_dir: Path, out_prefix: Path) -> None:
    # 1) Real UMAP coordinates (GSE151530)
    umap_rows = _read_tsv(plot_dir / "gate2/GSE151530_icca_cell_umap_coords.tsv")
    umap_rows = [r for r in umap_rows if r.get("cell_type") != "Unclassified"][::4]
    cmap_u = {
        "Malignant Epithelium": "#B91C1C",
        "TAMs": "#0284C7",
        "CAFs": "#0F766E",
        "T cells": "#334155",
        "B cells": "#7C3AED",
        "TECs": "#D97706",
    }
    fig_u, ax_u = plt.subplots(figsize=(2.2, 1.45))
    for ct, col in cmap_u.items():
        xs = [float(r["UMAP1"]) for r in umap_rows if r["cell_type"] == ct]
        ys = [float(r["UMAP2"]) for r in umap_rows if r["cell_type"] == ct]
        ax_u.scatter(xs, ys, s=3.0, c=col, alpha=0.82, linewidths=0)
    ax_u.set_xticks([])
    ax_u.set_yticks([])
    ax_u.set_xlabel("UMAP 1 (12 iCCA Donors)", fontsize=6.4, fontweight="bold", labelpad=2)
    ax_u.set_ylabel("UMAP 2", fontsize=6.4, fontweight="bold", labelpad=2)
    for sp in ("top", "right"):
        ax_u.spines[sp].set_visible(False)

    # 2) Empirical ROC: Stone (PXD020349, N=20) vs PSC (PXD063290, N=73)
    st_rows = [r for r in _read_tsv(plot_dir / "gate3_5/pxd020349_patient_and_replicate_scores.tsv") if r["record_type"] == "patient"]
    st_y = np.array([1 if r["group"] == "Cancer" else 0 for r in st_rows])
    st_s = np.array([float(r["Score_Trio"]) for r in st_rows])

    psc_crv = [r for r in _read_tsv(plot_dir / "gate3_5/pxd063290_roc_calibration_dca_curves.tsv") if r["record_type"] == "ROC" and r["method"] == "Score_Trio"]

    def emp_roc(scores, labels):
        ths = np.sort(np.unique(np.concatenate([[-np.inf], scores, [np.inf]])))[::-1]
        fpr = [np.mean(scores[labels == 0] >= t) for t in ths]
        tpr = [np.mean(scores[labels == 1] >= t) for t in ths]
        order = np.lexsort((tpr, fpr))
        return np.array(fpr)[order], np.array(tpr)[order]

    fpr_st, tpr_st = emp_roc(st_s, st_y)
    fpr_ps = [float(r["fpr"]) for r in psc_crv]
    tpr_ps = [float(r["tpr"]) for r in psc_crv]

    fig_r, ax_r = plt.subplots(figsize=(2.25, 1.45))
    ax_r.plot([0, 1], [0, 1], ls=":", lw=0.8, color="#94A3B8")
    st_inf_rows = {r["feature"]: r for r in _read_tsv(res_dir / "gate3_5/pxd020349_support_inference.tsv")}
    ps_inf_rows = {r["feature"]: r for r in _read_tsv(res_dir / "gate3_5/pxd063290_primary_inference.tsv")}
    st_inf = {k: float(v["auc"]) for k, v in st_inf_rows.items()}
    ps_inf = {k: float(v["auc"]) for k, v in ps_inf_rows.items()}
    s10_rows = {r["Feature or Contrast"]: r for r in _read_tsv(res_dir / "gate3_5/transportability_and_raw_detection_audit.tsv")}
    cc_trio = s10_rows["Three-Protein EV Panel (Stone minus PSC)"]
    st_q = float(st_inf_rows["Score_Trio"]["q_family"])
    ps_p = float(ps_inf_rows["Score_Trio"]["p"])
    ax_r.step(fpr_st, tpr_st, where="post", lw=1.6, color="#0F766E", label=f"Stone N=20 ({st_inf['Score_Trio']:.2f}, q={st_q:.3f})")
    ax_r.step(fpr_ps, tpr_ps, where="post", lw=1.5, color="#DC2626", label=f"PSC N=73 ({ps_inf['Score_Trio']:.2f}, P={ps_p:.2f})")
    ax_r.set_xlim(0, 1)
    ax_r.set_ylim(0, 1.02)
    ax_r.set_xticks([0, 0.5, 1.0])
    ax_r.set_yticks([0, 0.5, 1.0])
    ax_r.tick_params(labelsize=5.6, length=2, pad=1.5)
    ax_r.set_xlabel("1 - Specificity", fontsize=6.2, fontweight="bold", labelpad=1.5)
    ax_r.set_ylabel("Sensitivity", fontsize=6.2, fontweight="bold", labelpad=1.5)
    ax_r.legend(frameon=True, facecolor="white", edgecolor="none", fontsize=4.8, loc="lower right", handlelength=1.1)
    for sp in ("top", "right"):
        ax_r.spines[sp].set_visible(False)

    # 3) CA19-9-normal & eCCA tissue positivity vs single-marker EPCAM
    cov_rows = _read_tsv(res_dir / "gate3_5/ca199_coverage_and_contrasts.tsv")

    def get_est(cohort, assay, rule, stratum, feat):
        for r in cov_rows:
            if r["cohort"] == cohort and r["assay"] == assay and r["threshold_rule"] == rule and r["stratum"] == stratum and r["feature"] == feat:
                return float(r["estimate"]) * 100.0
        return 0.0

    v_ecca_ep = get_est("Zenodo", "RNA", "paired_RNA_NAT_q95", "eCCA", "EPCAM")
    v_ecca_tr = get_est("Zenodo", "RNA", "paired_RNA_NAT_q95", "eCCA", "Trio_any")
    v_ca_ep   = get_est("Zenodo", "RNA", "paired_log2_one_plus_T_minus_NAT_gt1", "CA19_lt37", "EPCAM")
    v_ca_tr   = get_est("Zenodo", "RNA", "paired_log2_one_plus_T_minus_NAT_gt1", "CA19_lt37", "Trio_any")
    v_fu_ep   = get_est("FU-iCCA", "protein", "unlabelled_within_assay_q75", "CA19_lt37", "EPCAM")
    v_fu_tr   = get_est("FU-iCCA", "protein", "unlabelled_within_assay_q75", "CA19_lt37", "Trio_any")

    fig_c, ax_c = plt.subplots(figsize=(2.35, 1.45))
    x_pos = np.arange(3)
    w_bar = 0.34
    b1 = ax_c.bar(x_pos - w_bar / 2, [v_ecca_ep, v_ca_ep, v_fu_ep], width=w_bar, color="#94A3B8", label="Single EPCAM")
    b2 = ax_c.bar(x_pos + w_bar / 2, [v_ecca_tr, v_ca_tr, v_fu_tr], width=w_bar, color="#1D4ED8", label="3-Protein Union")
    for bars in (b1, b2):
        for b in bars:
            h = b.get_height()
            ax_c.text(b.get_x() + b.get_width() / 2, h + 2.0, f"{h:.0f}%", ha="center", va="bottom", fontsize=5.2, fontweight="bold", color="#0F172A")
    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels(["eCCA\n(>q95)", "CA19-9<37\n(d>1)", "FU-iCCA\n(>q75)"], fontsize=5.5, fontweight="bold")
    ax_c.set_ylim(0, 108)
    ax_c.set_yticks([0, 50, 100])
    ax_c.tick_params(axis="y", labelsize=5.5, length=2, pad=1.5)
    ax_c.set_ylabel("Tissue Positivity (%)", fontsize=6.0, fontweight="bold", labelpad=1.5)
    ax_c.legend(frameon=False, fontsize=5.1, loc="upper right", handlelength=1.0)
    for sp in ("top", "right"):
        ax_c.spines[sp].set_visible(False)

    # 4) 10% Low-Purity Stromal Dilution (GSE151530, 9 Matched Donors)
    dil_rows = [r for r in _read_tsv(plot_dir / "gate3_5/gse151530_brushing_dilution_donor_curves.tsv") if abs(float(r["malignant_fraction"]) - 0.10) < 1e-6]
    fig_d, ax_d = plt.subplots(figsize=(2.15, 1.45))
    feats_d = [("CLIC1", "CLIC1\n(6/9+)", "#DC2626"), ("Score_Trio", "3-Protein\n(9/9+)", "#0F766E"), ("Score_EPCAM", "EPCAM\n(8/9+)", "#2563EB")]
    ax_d.axhline(0, ls="--", lw=0.75, color="#94A3B8")
    rng = np.random.default_rng(42)
    for idx, (fk, lbl, col) in enumerate(feats_d):
        vals = np.array([float(r["delta_vs_0"]) for r in dil_rows if r["feature"] == fk])
        bp = ax_d.boxplot([vals], positions=[idx], widths=0.34, patch_artist=True, showfliers=False)
        for patch in bp["boxes"]:
            patch.set_facecolor(col)
            patch.set_alpha(0.28)
            patch.set_edgecolor(col)
        for med in bp["medians"]:
            med.set_color("#0F172A")
            med.set_linewidth(1.2)
        ax_d.scatter(rng.normal(idx, 0.06, len(vals)), vals, s=9, c=col, alpha=0.9, zorder=3, linewidths=0.3, edgecolors="white")
    ax_d.set_xticks([0, 1, 2])
    ax_d.set_xticklabels([x[1] for x in feats_d], fontsize=5.6, fontweight="bold")
    ax_d.tick_params(axis="y", labelsize=5.5, length=2, pad=1.5)
    ax_d.set_ylabel("Shift at 10% Purity", fontsize=6.1, fontweight="bold", labelpad=1.5)
    for sp in ("top", "right"):
        ax_d.spines[sp].set_visible(False)

    # Assemble clean 2x2 Multi-Omics Atlas SVG (1460 x 560 -> exported at 2x 2920 x 1120 px)
    W, H = 1460, 560
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>',
    ]

    cards = [
        (24, 28, 692, 232, "1. Multi-omics & single-cell surface discovery"),
        (744, 28, 692, 232, "2. External bile sEV cohort transportability"),
        (24, 296, 692, 232, "3. Tissue prerequisites & 10% mixture shift"),
        (744, 296, 692, 232, "4. Prospective single-platform validation needs"),
    ]
    for cx, cy, cw, ch, hdr in cards:
        svg.append(f'<rect x="{cx}" y="{cy+14}" width="{cw}" height="{ch-14}" rx="16" ry="16" fill="#FAFBFD" stroke="#334155" stroke-width="1.5" stroke-dasharray="6,4"/>')
        hw = min(cw - 48, max(340, len(hdr) * 8.4 + 36))
        svg.append(f'<rect x="{cx+20}" y="{cy}" width="{hw:.0f}" height="30" rx="9" ry="9" fill="#0F2D52"/>')
        svg.append(f'<text x="{cx+20+hw/2:.1f}" y="{cy+20}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="13.5" font-weight="bold" fill="#FFFFFF">{html.escape(hdr)}</text>')

    def arrow(ax_x: float, ay_y: float) -> str:
        return (
            f'<line x1="{ax_x-12}" y1="{ay_y}" x2="{ax_x+4}" y2="{ay_y}" stroke="#1E293B" stroke-width="1.8"/>'
            f'<polygon points="{ax_x+12},{ay_y} {ax_x+2},{ay_y-5.5} {ax_x+2},{ay_y+5.5}" fill="#1E293B"/>'
        )

    def cap(tx: float, ty: float, l1: str, l2: str) -> str:
        return (
            f'<text x="{tx:.1f}" y="{ty:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11.2" font-weight="bold" fill="#0F172A">{html.escape(l1)}</text>'
            f'<text x="{tx:.1f}" y="{ty+14.5:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="10.5" font-weight="bold" fill="#334155">{html.escape(l2)}</text>'
        )

    # Card 1 items
    svg.append(_load_icon_svg("liver_hcc", 54, 78, 125, 118, "ic1"))
    svg.append(cap(116, 220, "217 CCA Proteomes &", "126 Paired RNAs"))
    svg.append(arrow(204, 137))
    svg.append(_load_icon_svg("droplet_10x", 230, 78, 132, 118, "ic2"))
    svg.append(cap(296, 220, "12-Donor scRNA-seq &", "Normal Organ Window"))
    svg.append(arrow(388, 137))
    svg.append(_fig_to_inner_svg(fig_u, 412, 68, 282, 138, "mp1"))
    svg.append(cap(553, 220, "Locked Surface Trio:", "GPRC5A + PROM1 + TACSTD2"))

    # Card 2 items
    svg.append(_load_icon_svg("exosome", 774, 80, 118, 114, "ic3"))
    svg.append(cap(833, 220, "Human Drainage", "Bile sEV Cargo"))
    svg.append(arrow(916, 137))
    svg.append(_load_icon_svg("mass_spec", 942, 82, 128, 110, "ic4"))
    svg.append(cap(1006, 220, "Stone MS (N = 20) vs", "PSC MS (N = 73)"))
    svg.append(arrow(1094, 137))
    svg.append(_fig_to_inner_svg(fig_r, 1118, 66, 296, 140, "mp2"))
    cc_est = float(cc_trio["Primary Estimate"])
    cc_p = float(cc_trio["P Value"])
    svg.append(cap(1266, 220, f"Stone {st_inf['Score_Trio']:.2f} (q={st_q:.3f}) vs PSC {ps_inf['Score_Trio']:.2f}", f"Cross-Cohort Delta = {cc_est:+.2f} (P = {cc_p:.3f})"))

    # Card 3 items
    svg.append(_fig_to_inner_svg(fig_c, 52, 334, 304, 142, "mp3"))
    svg.append(cap(204, 492, "Tissue Subgroup Coverage", "vs Single-Marker EPCAM"))
    svg.append(arrow(378, 405))
    svg.append(_fig_to_inner_svg(fig_d, 404, 334, 286, 142, "mp4"))
    svg.append(cap(547, 492, "9/9 Donors Positive in", "10% Epithelial Mixture"))

    # Card 4 items
    svg.append(_load_icon_svg("liver_fibrotic", 774, 348, 126, 114, "ic5"))
    svg.append(cap(837, 492, "Stratified Single-Platform", "Benign Stricture Arms"))
    svg.append(arrow(926, 405))
    px, py, pw, ph = 948, 356, 132, 96
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" ry="10" fill="#F1F5F9" stroke="#334155" stroke-width="1.8"/>')
    svg.append(f'<rect x="{px+6}" y="{py+6}" width="{pw-12}" height="{ph-12}" rx="6" ry="6" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.0"/>')
    well_cols = [
        ["#0F766E", "#0F766E", "#14B8A6", "#5EEAD4", "#99F6E4", "#CCFBF1"],
        ["#0F766E", "#14B8A6", "#2DD4BF", "#99F6E4", "#CCFBF1", "#E2E8F0"],
        ["#2563EB", "#3B82F6", "#60A5FA", "#93C5FD", "#DBEAFE", "#F8FAFC"],
        ["#1D4ED8", "#2563EB", "#3B82F6", "#93C5FD", "#DBEAFE", "#F1F5F9"],
    ]
    for r_i, row_c in enumerate(well_cols):
        for c_i, wc in enumerate(row_c):
            wx = px + 19 + c_i * 18.8
            wy = py + 19 + r_i * 19.0
            svg.append(f'<circle cx="{wx:.1f}" cy="{wy:.1f}" r="6.6" fill="{wc}" stroke="#475569" stroke-width="0.8"/>')
    svg.append(cap(1014, 492, "Orthogonal Validation", "(ELISA / PRM vs EPCAM)"))
    svg.append(arrow(1096, 405))
    svg.append(_load_icon_svg("risk_gauge_pair", 1126, 352, 276, 108, "ic7"))
    svg.append(cap(1264, 492, "Paired Serum CA19-9 &", "Brush Cytology Baseline"))

    svg.append("</svg>")
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    svg_path = out_prefix.with_suffix(".svg")
    pdf_path = out_prefix.with_suffix(".pdf")
    png_path = out_prefix.with_suffix(".png")
    tiff_path = out_prefix.with_suffix(".tiff")

    svg_path.write_text("\n".join(svg), encoding="utf-8")
    subprocess.run([RSVG_BIN, "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    subprocess.run([RSVG_BIN, "-z", "2", "-b", "white", "-o", str(png_path), str(svg_path)], check=True)
    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tmp:
        tmp_png = Path(tmp.name)
    try:
        subprocess.run([RSVG_BIN, "-z", "2", "-b", "white", "-o", str(tmp_png), str(svg_path)], check=True)
        im = Image.open(tmp_png).convert("RGB")
        im.save(tiff_path, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    finally:
        tmp_png.unlink(missing_ok=True)
    print("[OK] Composed vector Graphical Abstract (.svg, .pdf, 2920x1120 .png/.tiff)")


if __name__ == "__main__":
    p_sub = Path(".")
    build_ga(
        p_sub / "plot_data",
        p_sub / "results",
        p_sub / "Figure/Graphical_Abstract/Graphical_Abstract",
    )
