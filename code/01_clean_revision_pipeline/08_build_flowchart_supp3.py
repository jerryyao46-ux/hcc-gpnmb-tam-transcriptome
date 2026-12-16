# -*- coding: utf-8 -*-
"""
08_build_flowchart_supp3.py
Draw publication-grade SuppFigure 3: Sample Inclusion & Exclusion Flowchart
  - Panel Ⓐ: TCGA-LIHC bulk RNA-seq cohort cleaning (471 -> 371 -> 353 pure HCC)
  - Panel Ⓑ: 10 scRNA-seq cohorts (4 discovery + 6 external) -> 14 + 31 = 45 paired
             specimens and 13 + 30 = 43 edgeR raw-count pairs
Matches project Morandi typography and 600 dpi / vector PDF/SVG standards.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib import font_manager
from PIL import Image

import os
PROJECT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
OUT = PROJECT / "06_manuscript/返修_20261216_clean/figures"
for p in [OUT / "supplementary", OUT / "preview"]:
    p.mkdir(parents=True, exist_ok=True)

HIGH = "#BE0E23"
LOW = "#428DBF"
INK = "#202326"
MUTED = "#596168"
BOX_BG = "#F7F9FB"
EXCL_BG = "#FAF6F6"
FINAL_BG = "#FDF2F3"
EXT_BG = "#F2F7FB"

cjk_path = "C:/Windows/Fonts/msyh.ttc"
sym_path = "C:/Windows/Fonts/seguisym.ttf"
font_manager.fontManager.addfont(cjk_path)
font_manager.fontManager.addfont(sym_path)
cjk_name = font_manager.FontProperties(fname=cjk_path).get_name()
symbol_font = font_manager.FontProperties(fname=sym_path)

plt.rcParams.update({
    "font.family": ["Arial", cjk_name, symbol_font.get_name(), "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})

fig = plt.figure(figsize=(7.6, 9.2))

def draw_box(ax, cx, cy, w, h, text, fc=BOX_BG, ec="#6B7682", lw=0.85, fs=6.4, bold=False, color=INK):
    patch = FancyBboxPatch(
        (cx - w / 2, cy - h / 2), w, h,
        boxstyle="round,pad=0.008,rounding_size=0.015",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3
    )
    ax.add_patch(patch)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", color=color,
            linespacing=1.28, zorder=4)

def arrow(ax, x0, y0, x1, y1, color="#596168", lw=0.9):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.25",
                                color=color, lw=lw, shrinkA=0, shrinkB=0),
                zorder=2)

# =============================================================================
# PANEL A: TCGA-LIHC Bulk Cohort Inclusion & Exclusion (Top Half)
# =============================================================================
axA = fig.add_axes([0.03, 0.545, 0.94, 0.425])
axA.set_xlim(0, 1)
axA.set_ylim(0, 1)
axA.axis("off")

axA.text(0.01, 0.965, "TCGA-LIHC 组织水平转录组样本纳入与排除流程",
         fontsize=8.4, fontweight="bold", color=INK, va="top", ha="left")

# Main spine (left-center) & exclusion boxes (right) with generous arrow gutter
mx = 0.260
ex = 0.755
mw = 0.450
ew = 0.430

# Step 1
draw_box(axA, mx, 0.84, mw, 0.115,
         "GDC 原始下载 RNA-seq 文件（n = 471）\n（filename_TCGAID 与 metadata.cart 交叉核验）",
         fc=EXT_BG, ec=LOW, lw=0.95, fs=6.5, bold=True)

# Excl 1
draw_box(axA, ex, 0.725, ew, 0.125,
         "排除非 TCGA-LIHC 项目（共 n = 47 份样本）\n• 非 TCGA 条码：7 份（HCMI-CMDC 3 份/1 例患者，TARGET 4 份）\n• TCGA-CHOL 胆管癌项目：40 份（原发 32，癌旁 8）",
         fc=EXCL_BG, ec="#C9A2A6", lw=0.75, fs=5.9)
arrow(axA, mx, 0.782, mx, 0.670)
arrow(axA, mx, 0.725, ex - ew / 2 - 0.008, 0.725, color="#9A6B70", lw=0.8)

# Step 2
draw_box(axA, mx, 0.615, mw, 0.105,
         "TCGA-LIHC 项目全部 RNA-seq 样本（n = 424）\n（原发瘤 -01：371；癌旁 -11：50；复发瘤 -02：3）",
         fc=BOX_BG, ec="#6B7682", fs=6.3)

# Excl 2
draw_box(axA, ex, 0.505, ew, 0.095,
         "排除非原发肿瘤样本（共 n = 53）\n• 癌旁正常组织（-11）：n = 50；复发瘤（-02）：n = 3",
         fc=EXCL_BG, ec="#C9A2A6", lw=0.75, fs=6.0)
arrow(axA, mx, 0.562, mx, 0.455)
arrow(axA, mx, 0.505, ex - ew / 2 - 0.008, 0.505, color="#9A6B70", lw=0.8)

# Step 3
draw_box(axA, mx, 0.398, mw, 0.11,
         "TCGA-LIHC 唯一患者原发实体瘤（n = 371，重复取样 = 0）\n[TIDE 敏感性复核集：高表达 186 例 vs 低表达 185 例]",
         fc=EXT_BG, ec=LOW, lw=0.95, fs=6.3, bold=True)

# Excl 3
draw_box(axA, ex, 0.255, ew, 0.135,
         "排除非纯 HCC 组织学及生存缺失（共 n = 18）\n• 非纯 HCC：n = 11（混合型 cHCC-CCA 7，纤维板层型 3，\n  透明细胞腺癌 1）\n• 生存无效：n = 7（状态不明 1，OS 缺失 1，OS ≤ 0 共 5）",
         fc=EXCL_BG, ec="#C9A2A6", lw=0.75, fs=5.9)
arrow(axA, mx, 0.343, mx, 0.168)
arrow(axA, mx, 0.255, ex - ew / 2 - 0.008, 0.255, color="#9A6B70", lw=0.8)

# Step 4 (Final Unified Pure HCC Cohort)
draw_box(axA, mx, 0.092, mw, 0.145,
         "纯 HCC TCGA-LIHC 统一主分析队列（n = 353，死亡 129 例）\n统一用于图 1（TME Cox / KM / 相关）、临床基线表、\nbulk 生存敏感性（329 例分期完整）与图 6Ⓒ/Ⓓ（TIDE 主分析）",
         fc=FINAL_BG, ec=HIGH, lw=1.25, fs=6.3, bold=True, color=INK)

# Footnote box on bottom right explaining GSE14520
draw_box(axA, ex, 0.088, ew, 0.125,
         "外部组织水平生存敏感性队列：GSE14520（GPL3921）\n原表 247 例肿瘤 → 剔除 GPL571（n = 22）及 OS 缺失（n = 4）\n→ 纳入 221 例（死亡 85 例；219 例分期完整）",
         fc=BOX_BG, ec="#8C969E", lw=0.75, fs=5.9)

fig.text(0.968, 0.555, "Ⓐ", fontsize=11.5, fontproperties=symbol_font, color=INK, ha="center", va="center")

# Divider line between Panel A and Panel B
fig.add_artist(plt.Line2D([0.04, 0.96], [0.525, 0.525], color="#D6DCE2", lw=0.8, ls="--"))

# =============================================================================
# PANEL B: 10 scRNA-seq Cohorts -> 45 Paired Specimens & 43 edgeR Pairs (Bottom Half)
# =============================================================================
axB = fig.add_axes([0.03, 0.03, 0.94, 0.48])
axB.set_xlim(0, 1)
axB.set_ylim(0, 1)
axB.axis("off")

axB.text(0.01, 0.975, "10 套单细胞 RNA 测序队列与 45 份标本内配对（及 43 对原始计数模型）纳排流程",
         fontsize=8.4, fontweight="bold", color=INK, va="top", ha="left")

lx = 0.242
rx = 0.758
bw = 0.442

# --- Left column: Discovery (4 datasets, 36 unique patients) ---
draw_box(axB, lx, 0.845, bw, 0.145,
         "发现集：4 套公开 HCC 单细胞队列（36 例患者）\nGSE125449（19 例）｜GSE140228（5 例/23 份 10x 文库）\nGSE149614（10 例）｜GSE166635（2 例）\n质控去双细胞后共 113 936 细胞（狭义 TAM 5 982；髓系 19 383）",
         fc=EXT_BG, ec=LOW, lw=0.95, fs=5.85, bold=True)

arrow(axB, lx, 0.772, lx, 0.688)
draw_box(axB, lx, 0.608, bw, 0.155,
         "标本级原发 HCC 筛选（排除非瘤与混杂队列）\n• 排除 GSE125449（混 HCC/iCCA 且缺逐例病理映射）\n• 排除 GSE140228 非瘤/血液/腹水/淋巴结/CC 及 GSE149614 非原发灶\n→ 保留 16 份原发 HCC 肿瘤标本（37 840 细胞，髓系 10 091）",
         fc=EXCL_BG, ec="#C9A2A6", lw=0.75, fs=5.8)

arrow(axB, lx, 0.530, lx, 0.448)
draw_box(axB, lx, 0.365, bw, 0.16,
         "发现集标本内配对分析：n = 14 份原发 HCC 标本\n（门槛：单样本高、低表达髓系各 ≥ 5 细胞；\n排除 GSE140228 中 2 份高表达 < 5 细胞样本）\n构成：GSE140228（2）+ GSE149614（10）+ GSE166635（2）",
         fc=FINAL_BG, ec=HIGH, lw=1.15, fs=5.95, bold=True)

arrow(axB, lx, 0.285, lx, 0.205)
draw_box(axB, lx, 0.125, bw, 0.155,
         "发现集原始计数 edgeR / camera 配对模型：13 对\n（更严门槛：高、低组各 ≥ 20 细胞；排除 GSE166635_HCC2，高组 9 细胞）\n敏感性：排除 GSE166635（12 对）；狭义 TAM 池（9 对）",
         fc=BOX_BG, ec="#6B7682", lw=0.85, fs=5.85)

# --- Right column: External Validation (6 datasets, 75 unique patients) ---
draw_box(axB, rx, 0.845, bw, 0.145,
         "外部复核集：6 套公开 HCC 单细胞队列（75 例，556 284 细胞）\nGSE151530†（37 例）｜GSE189903（7 例，4 HCC/3 iCCA）｜GSE242889（5 例）\nGSE282343‡（8 例）｜GSE282701（6 例）｜GSE290925（12 例）\n全部 6 套用于队列级全基因排序 GSEA 方向一致性复核",
         fc=EXT_BG, ec=LOW, lw=0.95, fs=5.45, bold=True)

arrow(axB, rx, 0.772, rx, 0.688)
draw_box(axB, rx, 0.608, bw, 0.155,
         "标本级原发 HCC 筛选（确保与发现集 0 样本重叠）\n• 排除 GSE151530†（与 GSE125449 部分重叠且混 iCCA）\n• 排除 GSE189903（多区域采样/混 iCCA）及各队列癌旁组织（NT/P）\n→ 保留 31 份原发 HCC 肿瘤标本（305 171 细胞，髓系 54 458）",
         fc=EXCL_BG, ec="#C9A2A6", lw=0.75, fs=5.75)

arrow(axB, rx, 0.530, rx, 0.448)
draw_box(axB, rx, 0.365, bw, 0.16,
         "外部集标本内配对分析：n = 31 份原发 HCC 标本\n（门槛：单样本高、低表达髓系各 ≥ 5 细胞，31/31 全部满足；\n与发现集 14 份 0 重叠，合计 14 + 31 = 45 份独立标本）\n构成：GSE242889（5）+ GSE282343（8）+ GSE282701（6）+ GSE290925（12）",
         fc=FINAL_BG, ec=HIGH, lw=1.15, fs=5.8, bold=True)

arrow(axB, rx, 0.285, rx, 0.205)
draw_box(axB, rx, 0.125, bw, 0.155,
         "外部集原始计数 edgeR / camera 配对模型：30 对（52 775 髓系）\n（附加线粒体 < 20% 质控 qc20 剔除 GSE282343 1 543 细胞 → 52 915；\n再按 ≥ 20 细胞/组排除 SMY0 140 细胞；敏感性：排除 282343/限巨噬各 22 对）",
         fc=BOX_BG, ec="#6B7682", lw=0.85, fs=5.65)

axB.text(0.015, 0.012,
         "注：†GSE151530 与发现集 GSE125449 部分样本来源重叠；‡GSE282343 采用广义髓系细胞注释，原始计数 edgeR / camera 模型均统一附加线粒体 < 20% 质控（qc20）。",
         fontsize=5.35, color=MUTED, va="bottom", ha="left")
fig.text(0.968, 0.032, "Ⓑ", fontsize=11.5, fontproperties=symbol_font, color=INK, ha="center", va="center")

# Save in all formats
stem = "SuppFigure3_Flowchart"
dest = OUT / "supplementary"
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
