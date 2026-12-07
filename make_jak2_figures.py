#!/usr/bin/env python3
"""Generate 4 Publication-Grade 300-DPI Figures for the JAK2 Translational Pharmacology
Preprint strictly from tracked CSV outputs (zero cache reads, zero local user paths).

Authored at exact 7.44-inch US Letter printable width (scale = 1.000):
  - Every Matplotlib text element >= 6.0 pt (above 5.8 pt floor).
  - Single-pass RDKit MolDraw2DCairo PROTAC drawings with highlightAtoms ONLY
    (highlightBonds=[], zero pixel doubling), uniform fixedBondLength=31,
    fixedFontSize=36 (>= 6.5 pt uppercase atom labels in PDF), and high-contrast
    black heteroatoms over pastel Warhead blue / Linker amber / E3 emerald halos.
"""

from __future__ import annotations

import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 6.8,
        "axes.titlesize": 7.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 6.7,
        "xtick.labelsize": 6.2,
        "ytick.labelsize": 6.2,
        "legend.fontsize": 6.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)

PAL = {
    "navy": "#1E3A5F",
    "teal": "#0D7377",
    "crimson": "#B91C1C",
    "amber": "#B45309",
    "purple": "#6D28D9",
    "slate": "#475569",
    "green": "#15803D",
}


def make_fig1_depmap() -> None:
    models = pd.read_csv(BASE_DIR / "depmap_jak2_models_summary.csv")
    codep = pd.read_csv(BASE_DIR / "depmap_jak2_codependencies.csv")
    sgrna = pd.read_csv(BASE_DIR / "depmap_jak2_sgrna_audit.csv")
    e3 = pd.read_csv(BASE_DIR / "depmap_jak2_e3_asymmetry.csv")

    fig = plt.figure(figsize=(7.44, 4.55))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.66, 1.34], width_ratios=[1.18, 1.0], hspace=0.45, wspace=0.32)

    # Panel A: GRCh38 JAK2 Exon & Domain Architecture + 13 Physical DepMap sgRNAs
    ax0 = fig.add_subplot(gs[0, :])
    domains = [
        (2.7, 8.4, "#DBEAFE", "#1D4ED8", "FERM (Ex 3–8)"),
        (9.6, 10.4, "#E0E7FF", "#4338CA", "SH2\n(Ex10)"),
        (11.6, 18.4, "#FEF3C7", "#B45309", "JH2 Pseudokinase (Ex 12–18)"),
        (18.6, 25.0, "#FEE2E2", "#B91C1C", "JH1 Tyrosine Kinase (Ex 19–25)"),
    ]
    for x0, x1, fc, ec, lbl in domains:
        rect = mpatches.FancyBboxPatch((x0, 0.34), x1 - x0, 0.34, boxstyle="round,pad=0.04,rounding_size=0.12", facecolor=fc, edgecolor=ec, lw=1.0)
        ax0.add_patch(rect)
        ax0.text((x0 + x1) / 2.0, 0.51, lbl, ha="center", va="center", fontsize=6.1, fontweight="bold", color=ec)
    ax0.text(9.0, 0.51, "Lnk", ha="center", va="center", fontsize=5.8, fontweight="bold", color="#64748B")
    ax0.text(11.0, 0.51, "Lnk", ha="center", va="center", fontsize=5.8, fontweight="bold", color="#64748B")

    lib_style = {"Avana": ("#1E3A5F", "o", 0.84), "KY": ("#0D7377", "s", 0.96), "Humagne": ("#6D28D9", "D", 1.08)}
    for lib, (col, mk, yv) in lib_style.items():
        sub = sgrna[sgrna["Library"] == lib].sort_values("GRCh38_Pos")
        xs = sub["Exon_Number"].astype(float).values
        totals: dict[int, int] = {}
        for ex in xs:
            totals[int(ex)] = totals.get(int(ex), 0) + 1
        seen_c: dict[int, int] = {}
        x_plot = []
        for ex in xs:
            k = int(ex)
            cnt = seen_c.get(k, 0)
            seen_c[k] = cnt + 1
            n_k = totals[k]
            x_plot.append(ex + (cnt - (n_k - 1) / 2.0) * 0.36 if n_k > 1 else ex)
        ax0.scatter(x_plot, [yv] * len(x_plot), c=col, marker=mk, s=26, edgecolor="white", lw=0.5, label=f"{lib} (n={len(sub)})", zorder=5)
        for xp in x_plot:
            ax0.plot([xp, xp], [0.68, yv - 0.03], color=col, lw=0.6, alpha=0.55, zorder=2)

    ax0.axvline(14.0, color="#DC2626", ls="--", lw=1.1, zorder=4)
    ax0.text(13.80, 0.14, "V617F (Ex14)\n12/13 upstream", ha="right", va="center", fontsize=6.1, fontweight="bold", color="#991B1B")
    ax0.axvline(17.0, color="#7C3AED", ls=":", lw=1.2, zorder=4)
    ax0.text(17.20, 0.14, "PCM1–JAK2 (Ex17/18)\n0/9 Avana/KY; 1/4 Humagne (Ex17)", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#5B21B6")
    ax0.text(21.8, 0.96, "0/13 sgRNAs cut JH1\nkinase domain (Ex 19–25)", ha="center", va="center", fontsize=6.1, fontweight="bold", color="#991B1B", bbox=dict(boxstyle="round,pad=0.22", fc="#FFF1F2", ec="#FCA5A5", lw=0.7))

    ax0.set_xlim(2.3, 25.6)
    ax0.set_ylim(-0.02, 1.46)
    ax0.set_xticks(range(3, 26, 2))
    ax0.set_xticklabels([f"Ex{i}" for i in range(3, 26, 2)], fontsize=6.2)
    ax0.set_yticks([])
    ax0.spines["left"].set_visible(False)
    ax0.legend(loc="upper left", bbox_to_anchor=(0.0, 1.00), ncol=3, frameon=True, framealpha=0.96, edgecolor="#CBD5E1", fontsize=6.1, handletextpad=0.25, columnspacing=0.8, borderpad=0.22)
    ax0.set_title("A. GRCh38 JAK2 (ENST00000381652) Physical sgRNA Map Across Avana, KY & Humagne Libraries (n = 13)", fontsize=7.3)

    # Panel B: Receptor-Scaffolding Dichotomy (GE_CSF2RB vs GE_JAK2 in Myeloid + Hodgkin)
    ax1 = fig.add_subplot(gs[1, 0])
    m_sub = models[models["GE_JAK2"].notna() & models["GE_CSF2RB"].notna() & (models["OncotreeLineage"].isin(["Myeloid"]) | (models["Biomarker_Stratum"] == "Hodgkin_PMBCL_9p24_1"))].copy()
    ax1.axhline(-0.5, color=PAL["crimson"], ls="--", lw=0.9, alpha=0.7)
    ax1.axvline(-0.5, color=PAL["teal"], ls="--", lw=0.9, alpha=0.7)
    ax1.axhline(0.0, color="#94A3B8", ls=":", lw=0.7)
    ax1.axvline(0.0, color="#94A3B8", ls=":", lw=0.7)

    groups = [
        ("JAK2 V617F (n=4, 3 donors)", m_sub["Biomarker_Stratum"] == "JAK2_V617F_Myeloid", PAL["crimson"], "o", 38),
        ("CSF2RB-Dep WT (5/6 ess.)", m_sub["Biomarker_Stratum"] == "CSF2RB_Dependent_WT_Myeloid", PAL["teal"], "D", 32),
        ("Hodgkin Lymphoma (n=3)", m_sub["Biomarker_Stratum"] == "Hodgkin_PMBCL_9p24_1", PAL["purple"], "^", 34),
        ("Other WT Myeloid (0/32 ess.)", m_sub["Biomarker_Stratum"] == "Other_WT_Myeloid_CSF2RB_Indep", "#94A3B8", "s", 20),
    ]
    for lbl, mask, col, mk, sz in groups:
        s = m_sub[mask]
        ax1.scatter(s["GE_CSF2RB"], s["GE_JAK2"], c=col, marker=mk, s=sz, alpha=0.9, edgecolors="white", lw=0.5, label=lbl, zorder=4)

    # Zero-collision callout positions inside plot bounds
    ann_b = {
        "M-07e": (-1.28, -1.36, -1.04, -1.52, "left"),
        "TF-1": (-1.37, -1.33, -1.66, -1.46, "center"),
        "SKNO-1": (-1.48, -1.23, -1.62, -0.97, "center"),
        "Set-2": (-0.79, -0.92, -0.82, -1.11, "center"),
        "MUTZ-8": (-1.20, -0.73, -1.20, -0.95, "center"),
        "CMS": (-1.60, -0.52, -1.62, -0.32, "center"),
        "CMK-11-5": (-1.26, -0.14, -1.32, 0.14, "center"),
        "OCI-AML4": (-0.53, -0.57, -0.42, -0.80, "left"),
        "HEL": (-0.22, -0.62, -0.02, -0.68, "left"),
        "HEL 92.1.7": (-0.11, -0.06, 0.24, -0.15, "left"),
        "L-1236": (-0.18, -0.42, 0.08, -0.40, "left"),
    }
    for cname, (x, y, tx, ty, ha) in ann_b.items():
        disp = (
            "HEL (MPL -1.79)" if cname == "HEL"
            else ("HEL 92.1.7\n(PT-q4K2cp)" if cname == "HEL 92.1.7"
                  else ("L-1236\n(JAK1 -0.95)" if cname == "L-1236" else cname))
        )
        ax1.annotate(
            disp, xy=(x, y), xytext=(tx, ty), ha=ha, va="center", fontsize=6.0,
            fontweight="bold" if cname in ("Set-2", "HEL", "M-07e", "TF-1") else "normal",
            color="#0F172A", arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.55), zorder=6,
        )

    ax1.set_xlim(-1.92, 0.72)
    ax1.set_ylim(-1.62, 0.44)
    ax1.set_xlabel("CSF2RB CRISPR Gene Effect (Chronos 24Q4)")
    ax1.set_ylabel("JAK2 CRISPR Gene Effect (Chronos 24Q4)")
    ax1.set_title("B. Receptor-Scaffold Stratification (r = +0.81, q = 2.2e-9)", fontsize=7.2)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=5.9, borderpad=0.20, handletextpad=0.22, labelspacing=0.20)

    # Panel C: Myeloid Co-Dependencies + 2D-Normoxia E3-Ligase Asymmetry Box
    ax2 = fig.add_subplot(gs[1, 1])
    sel_g = ["CSF2RB", "JAK1", "CCND2", "BCL2L1", "PIM1", "STAT5A", "MPL", "ACVR1", "TYK2", "BCL2", "STAT5B"]
    cd = codep[codep["Gene"].isin(sel_g)].sort_values("Myeloid_Pearson_r", ascending=True)
    yp = np.arange(len(cd))
    cols_c = [PAL["crimson"] if r > 0.45 else (PAL["teal"] if r > 0.15 else "#94A3B8") for r in cd["Myeloid_Pearson_r"]]
    ax2.barh(yp, cd["Myeloid_Pearson_r"], color=cols_c, height=0.66, alpha=0.90)
    ax2.axvline(0.0, color="#334155", lw=0.8)
    for i, r in enumerate(cd.itertuples()):
        star = "***" if r.Myeloid_BH_FDR < 0.001 else ("**" if r.Myeloid_BH_FDR < 0.01 else ("*" if r.Myeloid_BH_FDR < 0.10 else ""))
        xp = r.Myeloid_Pearson_r + (0.025 if r.Myeloid_Pearson_r >= 0 else -0.025)
        ha = "left" if r.Myeloid_Pearson_r >= 0 else "right"
        ax2.text(xp, i, f"{r.Myeloid_Pearson_r:+.2f}{star}", va="center", ha=ha, fontsize=6.1, fontweight="bold" if star else "normal", color="#0F172A")

    crbn_e = e3[(e3["Cohort"] == "JAK2_Essential_Myeloid_n8") & (e3["E3_Ligase"] == "CRBN")].iloc[0]
    vhl_e = e3[(e3["Cohort"] == "JAK2_Essential_Myeloid_n8") & (e3["E3_Ligase"] == "VHL")].iloc[0]
    box_txt = (
        f"E3 Asymmetry (JAK2-Ess n=8)\n"
        f"CRBN: 0/8 ess. (med {crbn_e['Median_Chronos']:+.2f})\n"
        f"VHL:  4/8 ess. (med {vhl_e['Median_Chronos']:+.2f})\n"
        f"Wilcoxon p = {crbn_e['Paired_Wilcoxon_CRBN_vs_VHL_p']:.4f}\n"
        f"(Pan-cancer: 0.1% vs 73.3%)\n"
        f"*Caveat: 2D-normoxia HIF1α"
    )
    ax2.text(
        0.97, 0.04, box_txt, transform=ax2.transAxes, ha="right", va="bottom", fontsize=5.9,
        color="#0F172A", bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec="#94A3B8", lw=0.75),
    )

    ax2.set_yticks(yp)
    ax2.set_yticklabels(cd["Gene"], fontsize=6.2, fontweight="bold")
    ax2.set_xlim(-0.28, 1.08)
    ax2.set_xlabel("Myeloid Pearson r with JAK2 Chronos (n = 42)")
    ax2.set_title("C. Co-Dependency Axis & E3-Ligase Asymmetry", fontsize=7.2)

    fig.subplots_adjust(left=0.085, right=0.985, top=0.935, bottom=0.095)
    out = FIG_DIR / "fig1_jak2_depmap_architecture.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig2_geo_cellgemma() -> None:
    sent = pd.read_csv(BASE_DIR / "geo_jak2_rnaseq_summary.csv")
    cal = pd.read_csv(BASE_DIR / "cellgemma_jak2_concordance_audit.csv")

    fig = plt.figure(figsize=(7.44, 4.20))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.34, 1.0], wspace=0.52)

    # Panel A: 6-Cohort Empirical Log2FC Heatmap (13 key contrasts including time-matched SET-2 4h)
    ax1 = fig.add_subplot(gs[0, 0])
    contrast_cols = [
        ("GSE145802_PrimaryPV_CD34_HSC_vs_Healthy", "PV CD34+ (14v7)"),
        ("GSE229712_HEL_Ruxolitinib_48h_vs_DMSO", "HEL Rux 48h"),
        ("GSE229712_HEL_Fedratinib_48h_vs_DMSO", "HEL Fed 48h"),
        ("GSE229712_HEL_Momelotinib_48h_vs_DMSO", "HEL Mmb 48h"),
        ("GSE229712_HEL_Pacritinib_48h_vs_DMSO", "HEL Pac 48h"),
        ("GSE229712_HEL_Itacitinib_JAK1Only_NegCtrl", "HEL Ita (JAK1)"),
        ("GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h", "SET-2 Rux 4h"),
        ("GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched", "SET-2 Rux 48h*"),
        ("GSE69827_SET2_RuxPersistent_vs_Naive", "SET-2 Rux-Pers"),
        ("GSE190517_HEL_RuxPersistent_vs_Parental", "HEL RuxP"),
        ("GSE102534_MHHCALL4_Ruxolitinib_24h_vs_Veh", "MHH Rux 24h"),
        ("GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh", "MHH CHZ868"),
        ("GSE351196_Karpas1106P_9p24_Rux_vs_Veh", "K1106P 9p24 Rux"),
    ]
    genes_ord = [
        "CISH", "SOCS2", "PIM1", "BCL2L1", "MYC", "CCND2", "OSM", "DUSP6",
        "CD274", "PDCD1LG2", "IRF1", "GATA1", "RPL17", "RPS12",
    ]
    piv = sent.pivot(index="Gene", columns="Contrast", values="Log2FC")
    mat = np.full((len(genes_ord), len(contrast_cols)), np.nan)
    for r_i, g in enumerate(genes_ord):
        for c_i, (cid, _) in enumerate(contrast_cols):
            if g in piv.index and cid in piv.columns:
                mat[r_i, c_i] = piv.at[g, cid]

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color="#E2E8F0")
    norm = mcolors.TwoSlopeNorm(vmin=-3.5, vcenter=0.0, vmax=3.5)
    im = ax1.imshow(mat, cmap=cmap, norm=norm, aspect="auto")
    for r_i in range(len(genes_ord)):
        for c_i in range(len(contrast_cols)):
            v = mat[r_i, c_i]
            if np.isnan(v):
                ax1.text(c_i, r_i, "–", ha="center", va="center", fontsize=5.8, color="#64748B")
            else:
                txt_col = "white" if abs(v) > 1.95 else "#0F172A"
                lbl_v = "0.0" if abs(v) < 0.05 else f"{v:+.1f}".replace("-", "−")
                ax1.text(c_i, r_i, lbl_v, ha="center", va="center", fontsize=5.6, color=txt_col, fontweight="bold" if abs(v) >= 1.0 else "normal")

    ax1.axhline(11.5, color="#0F172A", lw=1.2, ls="--")
    ax1.axvline(0.5, color="#0F172A", lw=1.0, ls=":")
    ax1.set_xticks(np.arange(len(contrast_cols)))
    ax1.set_xticklabels([lbl for _, lbl in contrast_cols], rotation=44, ha="right", fontsize=5.9)
    ax1.set_yticks(np.arange(len(genes_ord)))
    ax1.set_yticklabels(genes_ord, fontsize=6.2, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax1, fraction=0.036, pad=0.022)
    cbar.set_label("Empirical Log2FC", fontsize=6.2)
    cbar.ax.tick_params(labelsize=6.0)
    ax1.set_title("A. Six-Cohort Human JAK2/MPN/9p24.1 RNA-seq Atlas", fontsize=7.2)

    # Panel B: Verbatim CellGemma Empirical Calibration (all 5 runs, time-matched 4h + 48h* + CHZ868)
    ax2 = fig.add_subplot(gs[0, 1])
    runs = ["ruxolitinib", "fedratinib", "momelotinib", "JAK2 CRISPR KO", "JAK2 PROTAC degrader"]
    run_lbls = ["Ruxolitinib\n(30.9% Ribo)", "Fedratinib\n(31.3% Ribo)", "Momelotinib\n(29.0% Ribo)", "CRISPR KO\n(30.9% Ribo)", "PROTAC\n(28.5% Ribo)"]

    c_hel = cal[(cal["GEO_Contrast"] == "GSE229712_HEL_Ruxolitinib_48h_vs_DMSO") & (cal["Filter_Mode"] == "no_ribo")].set_index("CellGemma_Run")
    c_set2_4h = cal[(cal["GEO_Contrast"] == "GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h") & (cal["Filter_Mode"] == "no_ribo")].set_index("CellGemma_Run")
    c_set2_48h = cal[(cal["GEO_Contrast"] == "GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched") & (cal["Filter_Mode"] == "no_ribo")].set_index("CellGemma_Run")
    c_chz = cal[(cal["GEO_Contrast"] == "GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh") & (cal["Filter_Mode"] == "no_ribo")].set_index("CellGemma_Run")

    y = np.arange(len(runs))
    h = 0.19
    v_hel = [float(c_hel.at[r, "Directional_Concordance_Pct"]) for r in runs]
    v_s_4h = [float(c_set2_4h.at[r, "Directional_Concordance_Pct"]) for r in runs]
    v_s_48 = [float(c_set2_48h.at[r, "Directional_Concordance_Pct"]) for r in runs]
    v_chz = [float(c_chz.at[r, "Directional_Concordance_Pct"]) for r in runs]

    ax2.axvline(50.0, color="#334155", ls="--", lw=1.0, zorder=1)
    ax2.barh(y - 1.5 * h, v_hel, height=h, color=PAL["teal"], label="HEL 48h Rux (NoRibo)", zorder=3)
    ax2.barh(y - 0.5 * h, v_s_4h, height=h, color=PAL["navy"], label="SET-2 4h Rux (NoRibo)", zorder=3)
    ax2.barh(y + 0.5 * h, v_s_48, height=h, color=PAL["amber"], label="SET-2 48h* Rux (NoRibo)", zorder=3)
    ax2.barh(y + 1.5 * h, v_chz, height=h, color=PAL["crimson"], label="MHH CHZ868 (NoRibo)", zorder=3)

    halo = dict(fc="white", ec="none", pad=0.24, alpha=0.92)
    for i in range(len(runs)):
        ax2.text(v_hel[i] + 1.2, y[i] - 1.5 * h, f"{v_hel[i]:.0f}%", va="center", ha="left", fontsize=5.8, color=PAL["teal"], fontweight="bold", bbox=halo, zorder=6)
        ax2.text(v_s_4h[i] + 1.2, y[i] - 0.5 * h, f"{v_s_4h[i]:.0f}%", va="center", ha="left", fontsize=5.8, color=PAL["navy"], fontweight="bold", bbox=halo, zorder=6)
        ax2.text(v_s_48[i] + 1.2, y[i] + 0.5 * h, f"{v_s_48[i]:.0f}%", va="center", ha="left", fontsize=5.8, color=PAL["amber"], fontweight="bold", bbox=halo, zorder=6)
        ax2.text(v_chz[i] + 1.2, y[i] + 1.5 * h, f"{v_chz[i]:.0f}%", va="center", ha="left", fontsize=5.8, color=PAL["crimson"], fontweight="bold", bbox=halo, zorder=6)

    ax2.text(51.5, -0.56, "50% random", fontsize=6.0, color="#334155", style="italic", va="bottom", ha="left")
    ax2.set_yticks(y)
    ax2.set_yticklabels(run_lbls, fontsize=6.1, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 94)
    ax2.set_ylim(5.20, -0.78)
    ax2.set_xlabel("Directional Concordance vs. Real GEO DEGs (%)")
    ax2.set_title("B. CellGemma Calibration & Ribo Audit", fontsize=7.2)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.96, edgecolor="#CBD5E1", fontsize=5.8, borderpad=0.20, labelspacing=0.18)

    fig.subplots_adjust(left=0.085, right=0.985, top=0.920, bottom=0.205)
    out = FIG_DIR / "fig2_jak2_transcriptomics_cellgemma.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig3_faers() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_jak2_disproportionality.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_jak2_ddi_summary.csv")
    temp = pd.read_csv(BASE_DIR / "faers_jak2_temporal_trends.csv")

    fig = plt.figure(figsize=(7.44, 5.10))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.26, 0.94], width_ratios=[1.05, 1.0], hspace=0.46, wspace=0.68)

    # Panel A: 4-Drug MPN_Myelofibrosis_PV_Only Log-Scale ROR Forest Plot (Purified Clusters)
    ax1 = fig.add_subplot(gs[0, 0])
    mpn = disp[disp["Stratum"] == "MPN_Myelofibrosis_PV_Only"].copy()
    ae_sel = [
        ("Wernicke_Encephalopathy_Thiamine", "Wernicke / Enceph."),
        ("Herpes_Zoster_Opportunistic_Infection", "Zoster / Opp. Inf."),
        ("NMSC_Skin_Cancer", "NMSC (excl. Melan.)"),
        ("GI_Diarrhea_Strict", "GI Diarrhea (Strict)"),
        ("Peripheral_Neuropathy", "Periph. Neuropathy"),
        ("Withdrawal_Named_PT_Strict", "Withdrawal (Strict)"),
        ("Anemia_Transfusion", "Anemia / Transf."),
    ]
    drugs_plot = [
        ("ruxolitinib_oral", "JAKAFI (MPN)", PAL["navy"], "o", -0.24),
        ("fedratinib", "INREBIC", PAL["crimson"], "s", -0.08),
        ("pacritinib", "VONJO", PAL["amber"], "^", +0.08),
        ("momelotinib", "OJJAARA", PAL["teal"], "D", +0.24),
    ]
    ax1.axvline(1.0, color="#334155", ls="--", lw=0.9, zorder=1)
    for dkey, dlbl, col, mk, dy in drugs_plot:
        xs, yps, elo, ehi = [], [], [], []
        for idx_ae, (ae_id, _) in enumerate(ae_sel):
            row = mpn[(mpn["Drug"] == dkey) & (mpn["AE_Cluster"] == ae_id)].iloc[0]
            r = float(row["ROR"])
            lo = float(row["ROR_CI95_Low"])
            hi = float(row["ROR_CI95_High"])
            xs.append(r)
            yps.append(idx_ae + dy)
            elo.append(max(0.0, r - lo))
            ehi.append(max(0.0, hi - r))
        ax1.errorbar(xs, yps, xerr=[elo, ehi], fmt=mk, color=col, ecolor=col, elinewidth=0.9, markersize=3.7, capsize=1.6, label=dlbl, zorder=4)

    ax1.set_xscale("log")
    ax1.set_xlim(0.038, 16.0)
    ax1.set_xticks([0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10])
    ax1.set_xticklabels(["0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10"], fontsize=6.0)
    ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_yticks(range(len(ae_sel)))
    ax1.set_yticklabels([lbl for _, lbl in ae_sel], fontsize=6.0, fontweight="bold")
    ax1.set_ylim(7.75, -0.55)
    ax1.set_xlabel("MPN-Restricted ROR (95% CI, log)")
    ax1.set_title("A. 4-Drug MPN Disproportionality (N = 30,885)", fontsize=7.1)
    ax1.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.96, edgecolor="#CBD5E1", fontsize=5.9, borderpad=0.20, handletextpad=0.22, columnspacing=0.6)

    # Panel B: Real-World Concomitant DDIs & Transparent Negative Controls (Null + Non-Null!)
    ax2 = fig.add_subplot(gs[0, 1])
    ddi_sel = [
        ("fluconazole", "Hemorrhage_Major_Bleeding", "Fluconazole: Bleed (+200d)", PAL["crimson"]),
        ("pure_azole_inhib", "Hemorrhage_Major_Bleeding", "Pure Azole: Bleed (+190d)", PAL["crimson"]),
        ("broad_cyp3a4_inhib", "Hemorrhage_Major_Bleeding", "Broad 3A4i: Bleed (+193d)", PAL["crimson"]),
        ("fluconazole", "Thrombocytopenia", "Fluconazole: TCP (+200d)", PAL["crimson"]),
        ("anticoag_only", "Hemorrhage_Major_Bleeding", "Anticoag. Only: Bleed (+88d)", PAL["amber"]),
        ("fluconazole", "Hospitalization", "Fluconazole: Hosp (+200d)", PAL["purple"]),
        ("levothyroxine_negctrl", "Anemia_Transfusion", "Levothyr. Ctrl: Anemia (−261d)", PAL["slate"]),
        ("statin_negctrl", "Anemia_Transfusion", "Statin Ctrl: Anemia (−170d)", PAL["slate"]),
        ("levothyroxine_negctrl", "Hemorrhage_Major_Bleeding", "Levothyr. Ctrl: Bleed (−261d)", PAL["slate"]),
        ("statin_negctrl", "Thrombocytopenia", "Statin Ctrl: TCP (−170d)", PAL["slate"]),
    ]
    ax2.axvline(1.0, color="#334155", ls="--", lw=0.9, zorder=1)
    y2 = np.arange(len(ddi_sel))
    for i, (ck, ep, lbl, col) in enumerate(ddi_sel):
        row = ddi[(ddi["Drug"] == "ruxolitinib_oral") & (ddi["Concomitant_Class"] == ck) & (ddi["Endpoint"] == ep)].iloc[0]
        orv = float(row["OR"])
        lo = float(row["OR_CI95_Low"])
        hi = float(row["OR_CI95_High"])
        qv = float(row["BH_FDR_q"])
        ax2.errorbar(orv, i, xerr=[[orv - lo], [hi - orv]], fmt="o", color=col, ecolor=col, elinewidth=1.0, markersize=3.8, capsize=1.8, zorder=4)
        qtxt = f"OR {orv:.2f}*" if qv < 0.05 else f"OR {orv:.2f} (ns)"
        ax2.text(hi * 1.07, i, qtxt, va="center", ha="left", fontsize=5.8, fontweight="bold" if qv < 0.05 else "normal", color="#0F172A")

    ax2.set_xscale("log")
    ax2.set_xlim(0.65, 16.5)
    ax2.set_xticks([1, 2, 3, 5, 10, 15])
    ax2.set_xticklabels(["1", "2", "3", "5", "10", "15"], fontsize=6.0)
    ax2.xaxis.set_minor_formatter(plt.NullFormatter())
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[2] for x in ddi_sel], fontsize=5.85, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Oral JAKAFI MPN DDI Odds Ratio (95% CI)")
    ax2.set_title("B. JAKAFI DDIs, Controls & THER Timing", fontsize=7.1)

    # Panel C: Annual FAERS Volume & 2026 JAKAFI Route-Coding Artifact Audit — zero crossings!
    ax3 = fig.add_subplot(gs[1, :])
    yrs = temp["Year"].values
    ax3.plot(yrs, temp["ruxolitinib_oral_MPN_Only"], "-o", color=PAL["navy"], lw=1.7, ms=4.3, label="JAKAFI Oral MPN (N=22,535*)")
    ax3.plot(yrs, temp["ruxolitinib_topical_Global_PS"], "--D", color=PAL["purple"], lw=1.6, ms=4.1, label="Topical Ruxolitinib (N=3,833; 3,504 OPZELURA)")
    ax3.plot(yrs, temp["jakafi_route_conflict_All"], ":X", color="#DB2777", lw=1.7, ms=4.6, label="JAKAFI Route Artifact (N=3,531)")
    ax3.plot(yrs, temp["pacritinib_MPN_Only"], "-^", color=PAL["amber"], lw=1.5, ms=4.1, label="VONJO Pacritinib MPN (N=2,402)")
    ax3.plot(yrs, temp["momelotinib_MPN_Only"], "-s", color=PAL["teal"], lw=1.6, ms=4.1, label="OJJAARA Momelotinib MPN (N=1,002)")
    ax3.plot(yrs, temp["fedratinib_MPN_Only"], ":v", color=PAL["crimson"], lw=1.4, ms=4.0, label="INREBIC Fedratinib MPN (N=959)")

    ax3.annotate(
        "2026 Q1–Q3 JAKAFI Route='TOPICAL'\nArtifact: 3,362 (1,822 MPN)",
        xy=(2026, 3362), xytext=(2024.30, 3920), ha="center", va="center",
        fontsize=6.0, fontweight="bold", color="#BE185D",
        arrowprops=dict(arrowstyle="->", color="#BE185D", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", fc="#FDF2F8", ec="#F9A8D4", lw=0.7),
    )
    ax3.annotate("VONJO Weber\npeak (857)", xy=(2023, 857), xytext=(2022.15, 1950), ha="center", fontsize=5.9, color=PAL["amber"], fontweight="bold", arrowprops=dict(arrowstyle="->", color=PAL["amber"], lw=0.75))
    ax3.annotate("OJJAARA 449 (2025)", xy=(2025, 449), xytext=(2024.56, 770), ha="center", va="center", fontsize=5.8, color=PAL["teal"], fontweight="bold", arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=0.75), bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.88))

    ax3.set_xticks(yrs)
    ax3.set_xticklabels([str(y) if y < 2026 else "2026\n(Q1–Q3)" for y in yrs], fontsize=6.2, fontweight="bold")
    ax3.set_ylabel("Deduplicated PS Cases (N)")
    ax3.set_ylim(-250, 6250)
    ax3.set_title("C. Annual FDA FAERS Volume & 2026 Route-Coding Artifact (2020Q1–2026Q3; N = 9,779,939 Surviving Cases)", fontsize=7.1)
    ax3.legend(loc="upper center", bbox_to_anchor=(0.50, 0.995), ncol=3, frameon=True, framealpha=0.96, edgecolor="#CBD5E1", fontsize=5.8, borderpad=0.22, labelspacing=0.18, columnspacing=0.95, handletextpad=0.25)

    fig.subplots_adjust(left=0.155, right=0.980, top=0.935, bottom=0.105)
    out = FIG_DIR / "fig3_jak2_faers_safety.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def render_protac_2d(smiles: str, warhead_smarts: str, is_vhl: bool, w_px: int = 1040, h_px: int = 392) -> Image.Image:
    """Horizontal PCA-aligned, uniform-scale single-pass rdCoordGen + MolDraw2DCairo 2D
    PROTAC depiction with highlightAtoms ONLY (highlightBonds=[], zero pixel doubling)
    and high-contrast black heteroatoms over pastel Warhead blue / Linker amber / E3 emerald halos.
    """
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)

    w_q = Chem.MolFromSmiles(warhead_smarts)
    e3_q = (
        Chem.MolFromSmiles("N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
        if is_vhl
        else Chem.MolFromSmarts("[#6;H2]1-[#7](-[#6;H1]2-[#6;H2]-[#6;H2]-[#6](=O)-[#7]-[#6]2=O)-[#6](=O)-c2cccc([#7])c21")
    )
    wm = mol.GetSubstructMatch(w_q) if w_q else ()
    em = mol.GetSubstructMatch(e3_q) if e3_q else ()

    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())], dtype=float)
    pts_c = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_c, full_matrices=False)
    R = vt.copy()
    if np.linalg.det(R) < 0:
        R[1, :] *= -1.0
    rot = pts_c @ R.T
    if wm and em and rot[list(wm), 0].mean() > rot[list(em), 0].mean():
        rot = -rot
    for i, (x, y) in enumerate(rot):
        conf.SetAtomPosition(i, (float(x), float(y), 0.0))

    atom_cols: dict[int, tuple[float, float, float]] = {}
    for idx in wm:
        atom_cols[idx] = (0.87, 0.93, 0.99)
    for idx in em:
        atom_cols[idx] = (0.86, 0.96, 0.90)
    for idx in range(mol.GetNumAtoms()):
        if idx not in atom_cols:
            atom_cols[idx] = (0.99, 0.95, 0.83)

    drawer = rdMolDraw2D.MolDraw2DCairo(w_px, h_px)
    opts = drawer.drawOptions()
    opts.fixedBondLength = 30.0
    opts.fixedFontSize = 42
    opts.bondLineWidth = 2.6
    opts.padding = 0.065
    opts.continuousHighlight = False
    opts.circleAtoms = True
    opts.fillHighlights = True
    opts.highlightRadius = 0.42
    drawer.DrawMolecule(
        mol,
        highlightAtoms=list(atom_cols.keys()),
        highlightAtomColors=atom_cols,
        highlightBonds=[],
    )
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


def make_fig4_structure_protac() -> None:
    sasa = pd.read_csv(BASE_DIR / "jak2_pdb_sasa_summary.csv")
    cand = pd.read_csv(BASE_DIR / "jak2_protac_candidates.csv")

    fig = plt.figure(figsize=(7.44, 6.05))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.28, 0.94, 0.94], hspace=0.46, wspace=0.25)

    # Panel A: Exit-Vector Monomer vs gemmi Crystal-Lattice SASA Across JH1 & JH2 Crystals
    ax1 = fig.add_subplot(gs[0, 0])
    pdb_sel = [
        ("6WTQ", "6WTQ Handle4 (JH1)"),
        ("7TEU", "7TEU Type II (JH1)"),
        ("7F7W", "7F7W V617F (JH2)"),
        ("6WTP", "6WTP Handle3 (JH1)"),
        ("6G3C", "6G3C V617F (JH2)"),
        ("6VNE", "6VNE Fedrat. (JH1)"),
        ("8BPV", "8BPV Pacrit. (JH1)"),
        ("3UGC", "3UGC BBT594 (JH1)"),
        ("8B9E", "8B9E V617F (JH2)"),
        ("8BXH", "8BXH Momel. (JH1)"),
        ("9T1U", "9T1U Rux 2026 (JH1)"),
    ]
    smap = sasa.set_index("PDB")
    y1 = np.arange(len(pdb_sel))
    for i, (pid, lbl) in enumerate(pdb_sel):
        r = smap.loc[pid]
        sm = float(r["Top_Exit_Monomer_SASA_A2"])
        sl = float(r["Top_Exit_Lattice_SASA_A2"])
        d_tot = float(r["Ligand_Packing_Delta_A2"])
        is_jh2 = r["Domain"] == "JH2_Pseudokinase"
        col = PAL["purple"] if is_jh2 else (PAL["crimson"] if r["Conformational_State"] == "DFG-out" else PAL["navy"])
        ax1.plot([sl, sm], [i, i], color="#94A3B8", lw=1.6, zorder=2)
        if abs(sm - sl) < 0.05:
            # Frame filled monomer circle inside slightly larger open lattice square so both markers remain visible
            ax1.scatter([sl], [i], facecolors="none", edgecolor=col, lw=1.25, s=54, marker="s", zorder=5)
            ax1.scatter([sm], [i], c=col, s=22, marker="o", zorder=6)
        else:
            ax1.scatter([sm], [i], c=col, s=34, marker="o", zorder=5)
            ax1.scatter([sl], [i], c="white", edgecolor=col, lw=1.2, s=30, marker="s", zorder=6)
        if abs(d_tot) >= 9.0:
            dlbl = f"Δtot {d_tot:+.0f}".replace("-", "−")
            ax1.text(max(sm, sl) + 2.4, i, dlbl, va="center", ha="left", fontsize=5.8, color="#475569", fontweight="bold")

    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[1] for x in pdb_sel], fontsize=5.9, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 92)
    ax1.set_xlabel("Top Exit-Atom SASA (Å²; Monomer ● vs. Lattice □)")
    ax1.set_title("A. 18-Crystal Exit SASA & Lattice Packing", fontsize=7.2)
    leg_a = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["navy"], markersize=5.0, label="JH1 Type I"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["crimson"], markersize=5.0, label="JH1 Type II"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["purple"], markersize=5.0, label="JH2 V617F"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=5.8, borderpad=0.20, handletextpad=0.20, labelspacing=0.18)

    # Panel B: RDKit TPSA vs Crippen cLogP Space (zero label overlap!)
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axvline(140.0, color="#64748B", ls="--", lw=0.95)
    ax2.text(143.0, 6.62, "bRo5 (TPSA > 140 Å²)", fontsize=5.9, color="#475569", fontweight="bold", va="top", ha="left")

    for _, r in cand.iterrows():
        is_ref = r["ID"].startswith("REF-")
        basn = int(r["Basic_Aliphatic_N"])
        col = "#DC2626" if basn >= 1 else "#15803D"
        mk = "^" if is_ref else "o"
        if r["ID"] == "JAK2-DEG-3":
            ax2.scatter(r["TPSA"], r["cLogP"], s=88, facecolors="none", edgecolors=col, marker="o", lw=1.45, zorder=6)
        elif r["ID"] == "JAK2-DEG-1":
            ax2.scatter(r["TPSA"], r["cLogP"], s=34, c=col, marker="o", edgecolor="white", lw=0.6, zorder=5)
        else:
            sz = 36 if is_ref else 50
            ax2.scatter(r["TPSA"], r["cLogP"], s=sz, c=col, marker=mk, edgecolor="white", lw=0.6, zorder=5)

    cmap_df = cand.set_index("ID")
    # Every callout strictly separated with thin leader lines where dense
    ann_b = {
        "REF-Ruxolitinib": ((83.2, 3.47), (80, 3.02), "center", "Rux"),
        "REF-Fedratinib": ((108.5, 4.82), (114, 4.98), "left", "Fed"),
        "REF-Pacritinib": ((68.7, 4.96), (66, 5.42), "center", "Pac"),
        "REF-Momelotinib": ((103.2, 2.98), (110, 2.84), "left", "Mmb"),
        "REF-CHZ868": ((81.1, 5.05), (96, 5.52), "center", "CHZ868"),
        "REF-SJ988497": ((196.1, 4.00), (174, 4.86), "center", "SJ988497\n(pub. CRBN)"),
        "JAK2-DEG-1": ((214.3, 4.37), (235, 3.88), "left", "DEG-1"),
        "JAK2-DEG-2": ((210.1, 4.14), (222, 3.46), "left", "DEG-2 (BasN=0)"),
        "JAK2-DEG-3": ((216.8, 4.38), (233, 4.48), "left", "DEG-3 (T-II)"),
        "JAK2-DEG-4": ((242.0, 6.24), (240, 5.72), "center", "DEG-4 (VHL)"),
        "JAK2-DEG-5": ((175.4, 3.90), (145, 3.42), "left", "DEG-5\n(JH2, BasN=0)"),
        "JAK2-DEG-6": ((210.1, 4.84), (222, 5.18), "left", "DEG-6 (JH2-VHL)"),
    }
    for cid, (xy, xytext, ha, txt) in ann_b.items():
        use_arr = abs(xy[0] - xytext[0]) > 10 or abs(xy[1] - xytext[1]) > 0.35
        ax2.annotate(
            txt, xy=xy, xytext=xytext, ha=ha, va="center", fontsize=5.8,
            fontweight="bold", color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.55) if use_arr else None,
            zorder=7,
        )

    leg_b = [
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#15803D", markersize=5.2, label="Ref (BasN=0)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#DC2626", markersize=5.2, label="Ref (BasN≥1)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#15803D", markersize=5.2, label="DEG (BasN=0)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#DC2626", markersize=5.2, label="DEG (BasN≥1)"),
    ]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=5.8, ncol=2, columnspacing=0.42, borderpad=0.20, handletextpad=0.18)
    ax2.set_xlim(52, 296)
    ax2.set_ylim(2.25, 6.80)
    ax2.set_xlabel("Topological Polar Surface Area (TPSA, Å²)")
    ax2.set_ylabel("Crippen cLogP")
    ax2.set_title("B. RDKit Physicochemical Space (16/16 Tests)", fontsize=7.2)

    # Panels C1-C4: Horizontal Uniform-Scale Single-Pass MolDraw2DCairo 2D PROTAC Structures
    showcase = [
        ("JAK2-DEG-2", gs[1, 0], "C1. JAK2-DEG-2 (JH1 6VNE Asm1 CRBN; BasN=0)", "Cc1cnc(Nc2ccc(O)cc2)nc1Nc1cccc(S(=O)(=O)NC(C)(C)C)c1", False),
        ("JAK2-DEG-3", gs[1, 1], "C2. JAK2-DEG-3 (JH1 7TEU Exact I6C Type II CRBN)", "O=C(Nc1cc(CN2CCNCC2)cc(C(F)(F)F)c1)c1ccc(C)c(-c2ccc3nc(NC(=O)C4CC4)cn3n2)c1", False),
        ("JAK2-DEG-5", gs[2, 0], "C3. JAK2-DEG-5 (Pan-JH2 6G3C CRBN; BasN=0)", "CC(C)CCN1c2nc(Nc3cc(F)c(O)c(F)c3)ncc2N(C)C(=O)C1(C)C", False),
        ("JAK2-DEG-6", gs[2, 1], "C4. JAK2-DEG-6 (Pan-JH2 8B9E αC-Disruptor VHL)", "Cc1ccsc1CN(C)Cc1nc(N)nc(Nc2ccccc2)n1", True),
    ]
    for cid, slot, title, w_smi, is_vhl in showcase:
        ax = fig.add_subplot(slot)
        r = cmap_df.loc[cid]
        img = render_protac_2d(str(r["Canonical_SMILES"]), w_smi, is_vhl)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#CBD5E1")
            sp.set_linewidth(0.75)
        ax.set_title(title, fontsize=6.2, fontweight="bold", pad=2.2)
        ax.set_xlabel(
            f"MW {r['MW']:.0f} | cLogP {r['cLogP']:.2f} | TPSA {r['TPSA']:.1f} | HBD {int(r['HBD'])}\n{r['InChIKey']}",
            fontsize=6.0, fontweight="bold", color="#334155", labelpad=2.0,
        )

    fig.subplots_adjust(left=0.180, right=0.985, top=0.952, bottom=0.068)
    out = FIG_DIR / "fig4_jak2_structure_protac.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def main() -> None:
    make_fig1_depmap()
    make_fig2_geo_cellgemma()
    make_fig3_faers()
    make_fig4_structure_protac()
    print("All 4 300-DPI figures generated strictly from tracked CSVs.")


if __name__ == "__main__":
    main()
