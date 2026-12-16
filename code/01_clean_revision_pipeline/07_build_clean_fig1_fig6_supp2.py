# -*- coding: utf-8 -*-
"""
07_build_clean_fig1_fig6_supp2.py
Regenerate Figure 1, Figure 6, and SuppFigure 2 using cleaned pure HCC TCGA-LIHC
(n = 353) TME Cox/KM/Spearman and end-to-end re-centered tidepy results, while
preserving 100% visual consistency with Figures 2-5 and all editor formatting rules:
  - Unicode circled panel letters (Ⓐ-Ⓕ) via seguisym.ttf at bottom-right margin
  - Origin merging with a single '0' where applicable (Fig 1B, Fig 6A/D)
  - 600 dpi PNG/TIF/JPG + vector PDF/SVG + preview JPG
No existing manuscript files are modified.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib import font_manager
from PIL import Image

import os
PROJECT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
CLEAN = PROJECT / "06_manuscript/返修_20261216_clean"
ORIG_IN = PROJECT / "06_manuscript/国际外科学杂志投稿_20261115/图版重排_20261116/reproduction/original_inputs"
RUN = ORIG_IN / "04_sc_functional_analysis/output/rerun_20260901"
EVID = ORIG_IN / "06_manuscript/纯生信中文稿_20260911/evidence"
PB = ORIG_IN / "06_manuscript/纯生信中文稿_20260911/pseudobulk_extension/results"

OUT = CLEAN / "figures"
for p in [OUT / "main", OUT / "supplementary", OUT / "preview"]:
    p.mkdir(parents=True, exist_ok=True)

HIGH, LOW, KM_LOW = "#BE0E23", "#428DBF", "#073E7F"
INK, GRAY, PALE = "#202326", "#8C969E", "#DDE1E5"
DIV = LinearSegmentedColormap.from_list("project_diverging", [LOW, "#F4F4F4", HIGH])

cjk_path = "C:/Windows/Fonts/msyh.ttc"
sym_path = "C:/Windows/Fonts/seguisym.ttf"
font_manager.fontManager.addfont(cjk_path)
font_manager.fontManager.addfont(sym_path)
cjk_name = font_manager.FontProperties(fname=cjk_path).get_name()
symbol_font = font_manager.FontProperties(fname=sym_path)

plt.rcParams.update({
    "font.family": ["Arial", cjk_name, "DejaVu Sans"],
    "font.size": 7.2,
    "axes.titlesize": 8.0,
    "axes.labelsize": 7.2,
    "xtick.labelsize": 6.7,
    "ytick.labelsize": 6.7,
    "legend.fontsize": 6.5,
    "axes.linewidth": 0.55,
    "axes.edgecolor": "#596168",
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",
    "mathtext.default": "regular",
    "legend.frameon": False,
})

rng = np.random.default_rng(42)

def clean(ax, grid=False):
    ax.spines[["top", "right"]].set_visible(False)
    if grid:
        ax.grid(axis="x", color="#E4E7EA", lw=0.45, zorder=0)
    ax.set_axisbelow(True)

def mark_panel(ax, letter, cx_override=None):
    ax.ijs_panel = letter
    if cx_override is not None:
        ax.ijs_cx_override = cx_override

def add_circled_labels(fig):
    fig.canvas.draw()
    circled = dict(zip("ABCDEF", "ⒶⒷⒸⒹⒺⒻ"))
    for ax in fig.axes:
        if hasattr(ax, "ijs_panel"):
            bb = ax.get_position(original=True)
            cx = getattr(ax, "ijs_cx_override", min(bb.x1 + 0.030, 0.980))
            cy = max(bb.y0 - 0.045, 0.018)
            fig.text(cx, cy, circled[ax.ijs_panel], fontsize=11.0,
                     fontproperties=symbol_font, color=INK,
                     ha="center", va="center", clip_on=False, zorder=1000)

def save_fig(fig, stem, supplementary=False):
    dest = OUT / ("supplementary" if supplementary else "main")
    add_circled_labels(fig)
    fig.savefig(dest / f"{stem}.png", dpi=600)
    fig.savefig(dest / f"{stem}.pdf", dpi=600)
    fig.savefig(dest / f"{stem}.svg", dpi=300)
    with Image.open(dest / f"{stem}.png") as im:
        rgb = im.convert("RGB")
        rgb.save(dest / f"{stem}.tif", compression="tiff_lzw", dpi=(600, 600))
        rgb.save(dest / f"{stem}.jpg", quality=96, subsampling=0, dpi=(600, 600), optimize=True)
    fig.savefig(OUT / "preview" / f"{stem}.jpg", dpi=180, pil_kwargs={"quality": 93})
    plt.close(fig)
    print(f"Saved {stem} -> {dest}", flush=True)

def human_feature(s):
    for p in ["MCP_", "QTS_", "EPIC_"]:
        if s.startswith(p):
            s = s[len(p):]
            break
    s = s.replace("_MCPcounter", "").replace("_quantiseq", "").replace("_EPIC", "")
    s = (s.replace("_", " ")
          .replace("otherCells", "Other cells")
          .replace("Tcells", "T cells")
          .replace("Bcells", "B cells")
          .replace("NKcells", "NK cells"))
    key = s.replace("T cells CD", "CD").replace("CD8 T cells", "CD8").replace("CD4 T cells", "CD4")
    labels = {
        "Monocytic lineage": "单核细胞系",
        "Dendritic cells": "树突状细胞",
        "Myeloid dendritic cells": "髓系树突状细胞",
        "Neutrophils": "中性粒细胞",
        "CAFs": "癌相关成纤维细胞",
        "Macrophages": "巨噬细胞",
        "Other cells": "其他细胞",
        "Macrophages M1": "M1型巨噬细胞",
        "Macrophages M2": "M2型巨噬细胞",
        "Monocytes": "单核细胞",
        "CD8": "CD8⁺ T细胞",
        "CD4": "CD4⁺ T细胞",
        "Fibroblasts": "成纤维细胞",
        "B cells": "B细胞",
        "Endothelial": "内皮细胞",
        "NK cells": "NK细胞",
        "B lineage": "B细胞系",
        "Endothelial cells": "内皮细胞",
        "Stromal Score": "基质评分",
        "TumorPurity": "肿瘤纯度",
        "Other": "其他细胞",
        "T cells": "T细胞",
        "ESTIMATE Score": "ESTIMATE评分",
        "Tregs": "调节性T细胞",
        "Cytotoxic lymphocytes": "细胞毒性淋巴细胞",
        "Immune Score": "免疫评分",
    }
    return labels[key]

def fmt_p_sci(p):
    if p >= 0.001:
        return f"{p:.3f}" if p < 0.01 else f"{p:.2f}"
    exp = int(np.floor(np.log10(p)))
    mant = p / (10.0 ** exp)
    sup_map = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{mant:.1f} × 10{str(exp).translate(sup_map)}"

def fmt_q_sci(q):
    if q >= 0.01:
        return f"q={q:.3f}"
    if q >= 0.001:
        return f"q={q:.4f}" if q < 0.002 else f"q={q:.3f}"
    if q >= 0.0001:
        return f"q={q:.4f}"
    exp = int(np.floor(np.log10(q)))
    mant = q / (10.0 ** exp)
    sup_map = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"q={mant:.1f}×10{str(exp).translate(sup_map)}"

# =============================================================================
# FIGURE 1: Pure HCC TCGA-LIHC (n = 353)
# =============================================================================
cox = pd.read_csv(CLEAN / "tables/Fig1A_pure353_TME_univar_cox_33features.csv")
cor = pd.read_csv(CLEAN / "tables/Fig1C_pure353_GPNMB_vs_33TME_spearman.csv")
c353 = pd.read_csv(CLEAN / "data/tcga_lihc_353_main_cohort.csv")
km_stats = pd.read_csv(CLEAN / "tables/Fig1B_pure353_Monocytic_KM_stats.csv").set_index("metric")["value"]
assert len(cox) == 33 and int(cox.iloc[0]["n"]) == 353 and len(c353) == 353

fig = plt.figure(figsize=(7.1, 7.1))

# Panel A: 33 TME features univariate Cox forest plot
axA = fig.add_axes([0.235, 0.14, 0.285, 0.82])
y = np.arange(len(cox))[::-1]
for i, r in cox.iterrows():
    col = HIGH if r["fdr"] < 0.05 else GRAY
    lo, hi = max(0.03, r["lo95_raw"]), min(30.0, r["hi95_raw"])
    if lo <= hi:
        axA.plot([lo, hi], [y[i]] * 2, color=col, lw=0.8, zorder=1)
    if 0.03 <= r["hr_raw"] <= 30.0:
        axA.scatter(r["hr_raw"], y[i], s=19 if r["fdr"] < 0.05 else 9, c=col, zorder=3)
    if r["lo95_raw"] < 0.03:
        axA.scatter(0.03, y[i], marker="<", s=9, c=col, zorder=3)
    if r["hi95_raw"] > 30.0:
        axA.scatter(30.0, y[i], marker=">", s=9, c=col, zorder=3)
    if r["hr_raw"] < 0.03:
        axA.scatter(0.03, y[i], marker="<", s=13, facecolors="white", edgecolors=col, zorder=4)
    if r["hr_raw"] > 30.0:
        axA.scatter(30.0, y[i], marker=">", s=13, facecolors="white", edgecolors=col, zorder=4)

axA.set_xscale("log")
axA.set_xlim(0.026, 35.0)
axA.set_ylim(-0.8, len(cox) - 0.2)
axA.set_yticks(y, [
    human_feature(s) + " [" + ("MCP" if s.startswith("MCP_") else "QTS" if s.startswith("QTS_") else "EPIC" if s.startswith("EPIC_") else "EST") + "]"
    for s in cox["feature"]
], fontsize=5.6)
axA.axvline(1.0, color="#6B737A", lw=0.65)
axA.set_xticks([0.03, 0.1, 1, 10, 30], ["0.03", "0.1", "1", "10", "30"])
axA.set_xlabel("HR（原始评分每单位；对数刻度）", fontsize=6.4)
clean(axA)
mark_panel(axA, "A")

# Panel B: Native vector KM curve (origin 0 merged, single 0 label, full follow-up 0..10 yr)
axB = fig.add_axes([0.615, 0.59, 0.345, 0.33])
mono_val = c353["MCP_Monocytic_lineage_MCPcounter"].to_numpy()
med_mono = np.median(mono_val)
c353["mono_grp"] = np.where(mono_val >= med_mono, "High", "Low")

def km_coords(t_days, ev):
    order = np.argsort(t_days)
    t_days = np.asarray(t_days, dtype=float)[order]
    ev = np.asarray(ev, dtype=int)[order]
    uniq = np.unique(t_days)
    surv = 1.0
    xs, ys = [0.0], [1.0]
    for cur in uniq:
        at_risk = int(np.sum(t_days >= cur))
        deaths = int(np.sum((t_days == cur) & (ev == 1)))
        if deaths:
            surv *= 1.0 - deaths / at_risk
        xs.append(cur / 365.25)
        ys.append(surv)
    return np.asarray(xs), np.asarray(ys)

for grp, col, lbl in [("High", HIGH, "高浸润组（n = 177）"), ("Low", KM_LOW, "低浸润组（n = 176）")]:
    sub = c353[c353["mono_grp"] == grp]
    kx, ky = km_coords(sub["os_time"].to_numpy(), sub["os_event"].to_numpy())
    axB.step(kx, ky, where="post", color=col, lw=1.45, label=lbl)

axB.set_xlim(0.0, 10.3)
axB.set_ylim(0.0, 1.02)
axB.set_xticks([0, 2.5, 5.0, 7.5, 10.0], ["0", "2.5", "5.0", "7.5", "10.0"])
axB.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])  # Single '0' at origin via x-axis!
axB.set_xlabel("随访时间（年）", fontsize=6.8)
axB.set_ylabel("总生存概率", fontsize=6.8)
axB.set_title("单核细胞系浸润（n = 353）", fontsize=7.6, pad=5)
axB.legend(loc="upper right", frameon=False, fontsize=6.2, handlelength=1.6)
axB.text(0.04, 0.08,
         f"Log-rank P = {km_stats['logrank_p']:.4f}\nHR = {km_stats['binary_HR']:.2f}（{km_stats['binary_HR_lo95']:.2f}～{km_stats['binary_HR_hi95']:.2f}）",
         transform=axB.transAxes, fontsize=5.8, va="bottom", ha="left", color=INK)
clean(axB)
mark_panel(axB, "B")

# Panel C: Top 12 GPNMB-TME Spearman correlations (pure 353) with algorithm tags matching Panel A & Fig 1 note
axC = fig.add_axes([0.740, 0.14, 0.220, 0.31])
dd = cor.head(12).iloc[::-1]
axC.barh(range(12), dd["rho"],
         color=[HIGH if s.startswith("MCP_Monocytic") else LOW for s in dd["feature"]],
         height=0.57)
axC.set_yticks(range(12), [
    human_feature(s) + " [" + ("MCP" if s.startswith("MCP_") else "QTS" if s.startswith("QTS_") else "EPIC" if s.startswith("EPIC_") else "EST") + "]"
    for s in dd["feature"]
], fontsize=5.3)
axC.set_xlim(0.0, 0.8)
axC.set_xticks([0.0, 0.4, 0.8], ["0", "0.4", "0.8"])
axC.set_xlabel("Spearman ρ", fontsize=6.6)
clean(axC)
mark_panel(axC, "C")

save_fig(fig, "Figure1", supplementary=False)

# =============================================================================
# FIGURE 6: Multi-cohort scRNA replication + Clean Pure-353 TIDE
# =============================================================================
expression = pd.read_csv(EVID / "external_expression_all_labels.csv", low_memory=False)
expression = expression[expression["Gene"] == "GPNMB"]
datasets = ["GSE151530", "GSE189903", "GSE242889", "GSE282343", "GSE282701", "GSE290925"]
rows = []
for ds in datasets:
    dd = expression[expression["Dataset"] == ds]
    ct = "Myeloid cell" if ds == "GSE282343" else "M2_TAM"
    rr = dd[dd["CellType"] == ct].iloc[0]
    lymph = dd[dd["CellType"].isin(["B cell", "CD4_T", "CD8_T", "CD8_T_exhausted", "Treg", "NK cell", "T & NK"])]
    rate = (lymph["pct_expressed"] * lymph["n_cells"]).sum() / lymph["n_cells"].sum()
    rows.append({"dataset": ds, "target_pct": rr["pct_expressed"], "lymph_pct": rate})
expr_plot = pd.DataFrame(rows)

validation = pd.read_csv(RUN / "validation_gsea_fullrank/validation_GSEA_fullrank_all.csv", low_memory=False)
for ds in ["GSE242889", "GSE189903"]:
    f = pd.read_csv(RUN / f"validation_gsea_fullrank/{ds}_GSEA_final.csv", low_memory=False)
    f["dataset"] = ds
    validation = validation[validation["dataset"] != ds]
    validation = pd.concat([validation, f], ignore_index=True)

core = ["HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
        "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]
V = validation[validation["pathway"].isin(core)].pivot(index="pathway", columns="dataset", values="NES").reindex(index=core, columns=datasets)
Q = validation[validation["pathway"].isin(core)].pivot(index="pathway", columns="dataset", values="padj").reindex(index=core, columns=datasets)
assert (V.to_numpy() < 0).all()

# Clean end-to-end re-centered pure HCC TCGA-LIHC (n = 353) TIDE!
tide = pd.read_csv(CLEAN / "data/Fig6C_TIDE_samples_pure353_recentered.csv")
tstats = pd.read_csv(CLEAN / "tables/Fig6CD_TIDE_BH_stats_pure353_recentered.csv").set_index("metric")
assert len(tide) == 353 and (tide["GPNMB_group"] == "High").sum() == 177 and (tide["GPNMB_group"] == "Low").sum() == 176

pairD = pd.read_csv(EVID / "stats_myeloid_sample_marker_means.csv", low_memory=False)
pairE = pd.read_csv(EVID / "stats_external_myeloid_sample_marker_means.csv", low_memory=False)
statD = pd.read_csv(EVID / "stats_myeloid_paired_tests.csv", low_memory=False)
statE = pd.read_csv(EVID / "stats_external_myeloid_paired_tests.csv", low_memory=False)
genes = ["APOE", "FABP5", "LGALS3", "TREM2", "SPP1"]

fig = plt.figure(figsize=(7.1, 8.0))

# Panel A: GPNMB expression % across 6 validation cohorts
a = fig.add_axes([0.145, 0.745, 0.305, 0.21])
yp = np.arange(6)[::-1]
for yv, r in zip(yp, expr_plot.itertuples()):
    a.plot([r.lymph_pct, r.target_pct], [yv, yv], color="#BAC3CA", lw=0.8)
    a.scatter(r.lymph_pct, yv, c=LOW, s=22)
    a.scatter(r.target_pct, yv, c=HIGH, s=22)
    a.text(r.target_pct + 2.0, yv, f"{r.target_pct:.1f}", va="center", fontsize=6.0)
a.set_yticks(yp, [s + ("†" if s == "GSE151530" else "‡" if s == "GSE282343" else "") for s in datasets])
a.set_xlim(0, 86)
a.set_xticks([0, 40, 80])
a.set_xlabel("GPNMB表达细胞比例（%）")
clean(a)
mark_panel(a, "A")
a.legend(handles=[
    Line2D([0], [0], color=HIGH, marker="o", ls="", label="M2样TAM／髓系细胞‡", ms=4),
    Line2D([0], [0], color=LOW, marker="o", ls="", label="合并淋巴细胞", ms=4),
], loc="upper left", bbox_to_anchor=(-0.18, -0.23), fontsize=5.8)

# Panel B: 6-cohort Hallmark GSEA NES heatmap
b = fig.add_axes([0.635, 0.745, 0.30, 0.21])
h = b.imshow(V, aspect="auto", cmap=DIV, vmin=-4.2, vmax=4.2)
b.set_yticks(range(4), ["干扰素γ应答", "干扰素α应答", "E2F靶基因", "G2/M检查点"], fontsize=6.3)
b.set_xticks(range(6), [s + ("†" if s == "GSE151530" else "‡" if s == "GSE282343" else "") for s in datasets],
             rotation=55, ha="right", fontsize=5.7)
b.tick_params(length=0)
for (i, j), v in np.ndenumerate(V.to_numpy()):
    b.text(j, i, f"{v:.2f}" + ("*" if Q.iloc[i, j] < 0.05 else ""),
           fontsize=5.2, ha="center", va="center", color="white" if abs(v) > 2.6 else INK)
cax = fig.add_axes([0.950, 0.77, 0.010, 0.14])
cb = fig.colorbar(h, cax=cax, ticks=[-4, 0, 4])
cb.ax.set_title("NES", fontsize=6.0, pad=5)
mark_panel(b, "B", cx_override=0.980)

# Panel C: Pure HCC TCGA-LIHC (n = 353) end-to-end TIDE violin + box
c = fig.add_axes([0.11, 0.405, 0.30, 0.19])
v_tide = [tide.loc[tide["GPNMB_group"] == g, "TIDE"].to_numpy() for g in ["Low", "High"]]
vi = c.violinplot(v_tide, positions=[0, 1], showextrema=False, widths=0.65)
for body, col in zip(vi["bodies"], [LOW, HIGH]):
    body.set_facecolor(col)
    body.set_edgecolor("none")
    body.set_alpha(0.65)
c.boxplot(v_tide, positions=[0, 1], widths=0.17, showfliers=False, patch_artist=True,
          boxprops={"facecolor": "white", "lw": 0.7}, medianprops={"color": INK, "lw": 0.85},
          whiskerprops={"lw": 0.6}, capprops={"lw": 0.6})
ymin_c = min(a_.min() for a_ in v_tide)
ymax_c = max(a_.max() for a_ in v_tide)
c.set_ylim(ymin_c - 0.10 * (ymax_c - ymin_c), ymax_c + 0.30 * (ymax_c - ymin_c))
c.set_xticks([0, 1], ["低表达组\nn = 176", "高表达组\nn = 177"])
c.set_ylabel("TIDE评分")
clean(c)
mark_panel(c, "C")
p_tide_bh = tstats.loc["TIDE", "p_adj_BH"]
med_lo = tstats.loc["TIDE", "median_low"]
med_hi = tstats.loc["TIDE", "median_high"]
c.text(0.5, 0.98, f"BH校正P = {fmt_p_sci(p_tide_bh)}", transform=c.transAxes, ha="center", va="top", fontsize=6.3)
c.text(0.5, 0.86, f"中位数：{med_lo:.3f}比{med_hi:.3f}", transform=c.transAxes, ha="center", va="top", fontsize=5.8)

# Panel D: Key positive TIDE signatures (origin 0) on pure 353
d = fig.add_axes([0.65, 0.405, 0.30, 0.19])
m_d = ["Dysfunction", "CD8"]
yy_d = [1, 0]
deltas_d = [tstats.loc[m, "cliffs_delta"] for m in m_d]
d.hlines(yy_d, 0.0, deltas_d, color="#ACB5BC", lw=1.0)
d.scatter(deltas_d, yy_d, c=HIGH, s=30)
d.set_yticks(yy_d, ["T细胞功能障碍", "CD8特征评分"])
d.set_xlim(0.0, 0.82)
d.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8], ["0", "0.2", "0.4", "0.6", "0.8"])
d.set_ylim(-0.6, 1.6)
d.set_xlabel("Cliff δ（高、低表达组比较）")
clean(d)
mark_panel(d, "D")
for yv, val in zip(yy_d, deltas_d):
    d.text(val + 0.032, yv, f"{val:+.3f}", va="center", fontsize=6.4)

# Panels E & F: Paired specimen comparisons (14 discovery, 31 external)
def paired_plot(ax, dd, ss, n_exp):
    dd = dd[dd["eligible_pair"].astype(str).str.lower() == "true"]
    for i, gene in enumerate(genes):
        vals = dd.loc[dd["gene"] == gene, "difference"].to_numpy()
        assert len(vals) == n_exp, (gene, len(vals), n_exp)
        jitter = rng.uniform(-0.13, 0.13, len(vals))
        ax.scatter(i + jitter, vals, s=6, c=GRAY, alpha=0.72, linewidths=0)
        ax.plot([i - 0.20, i + 0.20], [np.median(vals)] * 2, color=HIGH, lw=1.5)
        rr = ss[(ss["gene"] == gene) & (ss["scenario"] == "all_eligible_samples")].iloc[0]
        ax.text(i, 0.96, fmt_q_sci(rr["BH_five_markers"]),
                transform=ax.get_xaxis_transform(), ha="center", fontsize=5.0)
    lo, hi = ax.get_ylim()
    ax.set_xlim(-0.62, 4.55)
    ax.set_ylim(lo, hi + 0.28 * (hi - lo))
    ax.axhline(0, color=INK, lw=0.65, ls="--")
    ax.set_xticks(range(5), genes, rotation=35, ha="right")
    ax.set_ylabel("样本内平均表达量差\n（高组－低组，对数尺度）", fontsize=6.4, labelpad=5)
    clean(ax)

e = fig.add_axes([0.11, 0.085, 0.35, 0.18])
f_ax = fig.add_axes([0.60, 0.085, 0.35, 0.18])
paired_plot(e, pairD, statD, 14)
paired_plot(f_ax, pairE, statE, 31)
mark_panel(e, "E")
mark_panel(f_ax, "F")

save_fig(fig, "Figure6", supplementary=False)

# =============================================================================
# SUPPLEMENTARY FIGURE 2: 10 edgeR models + Clean Pure-353 TIDE 7 metrics + Bulk OS
# =============================================================================
models = pd.read_csv(PB / "candidate_markers_all_models.csv")
modelnames = list(models["model"].drop_duplicates())
M = models.pivot(index="model", columns="gene", values="logFC").reindex(index=modelnames, columns=genes)
MQ = models.pivot(index="model", columns="gene", values="FDR").reindex(index=modelnames, columns=genes)
os_df = pd.read_csv(CLEAN / "tables/TableS4_10_bulk_GPNMB_Cox_models.csv")

fig = plt.figure(figsize=(7.1, 7.6))

# Panel A: 10 raw-count edgeR paired models heatmap
ax2a = fig.add_axes([0.38, 0.60, 0.37, 0.32])
hh = ax2a.imshow(M, aspect="auto", cmap=DIV, vmin=-2.5, vmax=2.5)
model_map = {
    "discovery_broad": "发现集（广义髓系，13对）",
    "discovery_without_GSE166635": "发现集（排除GSE166635，12对）",
    "external_broad_qc20": "外部集（广义髓系，30对）",
    "external_without_GSE282343": "外部集（排除GSE282343，22对）",
    "GSE242889_broad_qc20": "GSE242889（广义髓系，5对）",
    "GSE282343_broad_qc20": "GSE282343（广义髓系，8对）",
    "GSE282701_broad_qc20": "GSE282701（广义髓系，6对）",
    "GSE290925_broad_qc20": "GSE290925（广义髓系，11对）",
    "discovery_restricted_TAM": "发现集（限TAM，9对）",
    "external_strict_macrophage": "外部集（限巨噬细胞，22对）",
}
ax2a.set_yticks(range(len(M)), [model_map.get(m, m) for m in modelnames], fontsize=5.7)
ax2a.set_xticks(range(5), genes, rotation=35, ha="right")
ax2a.tick_params(length=0)
for (i, j), v in np.ndenumerate(M.to_numpy()):
    ax2a.text(j, i, f"{v:.2f}" + ("*" if MQ.iloc[i, j] < 0.05 else ""),
              ha="center", va="center", fontsize=5.6, color="white" if abs(v) > 1.6 else INK)
ca2 = fig.add_axes([0.78, 0.64, 0.013, 0.23])
fig.colorbar(hh, cax=ca2).set_label("log₂倍数变化", fontsize=6.5)
mark_panel(ax2a, "A")

# Panel B: All 7 TIDE components on pure HCC TCGA-LIHC (n = 353)
ax2b = fig.add_axes([0.25, 0.34, 0.65, 0.145])
ms_order = ["TIDE", "Dysfunction", "Exclusion", "CD8", "MDSC", "CAF", "TAM M2"]
cn_tide = {
    "TIDE": "TIDE总分",
    "Dysfunction": "T细胞功能障碍",
    "Exclusion": "免疫排斥",
    "CD8": "CD8特征",
    "MDSC": "髓源抑制性细胞",
    "CAF": "癌相关成纤维细胞",
    "TAM M2": "M2型TAM",
}
pp = tstats.reindex(ms_order).iloc[::-1]
yy2b = np.arange(7)
ax2b.hlines(yy2b, 0.0, pp["cliffs_delta"], color="#B5BEC5", lw=0.75)
ax2b.scatter(pp["cliffs_delta"], yy2b, c=[HIGH if x > 0 else LOW for x in pp["cliffs_delta"]], s=22)
ax2b.set_yticks(yy2b, [cn_tide[m] for m in pp.index], fontsize=6.2)
ax2b.set_xlim(-0.85, 0.98)
ax2b.axvline(0.0, color=GRAY, lw=0.55)
ax2b.set_xlabel("Cliff δ（纯TCGA-LIHC 353例，高、低表达组比较）", fontsize=6.5)
clean(ax2b)
mark_panel(ax2b, "B")
for yi, (idx, r) in zip(yy2b, pp.iterrows()):
    q_val = r["p_adj_BH"]
    lbl = f"{r['cliffs_delta']:+.3f}（{fmt_q_sci(q_val)}）"
    ax2b.text(r["cliffs_delta"] + (0.024 if r["cliffs_delta"] >= 0 else -0.024),
              yi, lbl, ha="left" if r["cliffs_delta"] >= 0 else "right", va="center", fontsize=5.4)

# Panel C: Bulk GPNMB continuous OS forest plot (TCGA-LIHC 353/329 & GSE14520 221/219)
ax2c = fig.add_axes([0.36, 0.075, 0.52, 0.14])
sub_os = os_df[os_df["model"].isin(["Unadjusted", "Clinical_adjusted", "Clinical_plus_myeloid"])].copy()
sub_os["HR"] = sub_os["HR_per_SD"].astype(float)
sub_os["lo"] = sub_os["CI95_lower"].astype(float)
sub_os["hi"] = sub_os["CI95_upper"].astype(float)
yy2c = np.arange(len(sub_os))[::-1]
ax2c.errorbar(sub_os["HR"], yy2c,
              xerr=[sub_os["HR"] - sub_os["lo"], sub_os["hi"] - sub_os["HR"]],
              fmt="o", ms=3.4, color=GRAY, ecolor=GRAY, elinewidth=0.85, capsize=2.0)
ax2c.set_yticks(yy2c, [
    ("TCGA-LIHC" if c == "TCGA_LIHC" else "GSE14520")
    + "／"
    + {"Unadjusted": "未调整", "Clinical_adjusted": "调整临床变量", "Clinical_plus_myeloid": "再调整髓系评分"}[m]
    + f"（n={n}）"
    for c, m, n in zip(sub_os["cohort"], sub_os["model"], sub_os["n"])
], fontsize=5.7)
ax2c.axvline(1.0, color=INK, lw=0.6)
ax2c.set_xlabel("组织GPNMB每增加1个标准差的HR（95% CI）", fontsize=6.5)
clean(ax2c)
mark_panel(ax2c, "C")

save_fig(fig, "SuppFigure2", supplementary=True)
print("Done generating clean Figure1, Figure6, SuppFigure2.", flush=True)
