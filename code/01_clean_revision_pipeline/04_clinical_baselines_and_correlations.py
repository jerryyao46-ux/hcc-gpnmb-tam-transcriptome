# -*- coding: utf-8 -*-
"""
04_clinical_baselines_and_correlations.py
Generate publication-ready baseline characteristics and GPNMB clinicopathological
correlation tables for:
  1) Pure HCC TCGA-LIHC main cohort (n = 353)
  2) GSE14520 GPL3921 external cohort (n = 221)
"""
import csv
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path
import numpy as np
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

import os
ROOT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
OUT = ROOT / "06_manuscript/返修_20261216_clean"

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def fmt_med_iqr(vals, dec=1):
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    q25, med, q75 = np.percentile(a, [25, 50, 75])
    return f"{med:.{dec}f} ({q25:.{dec}f}–{q75:.{dec}f})"

def fmt_p(p):
    if p is None or not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return f"{p:.2e}"
    return f"{p:.3f}"

def fisher_rxc_exact_via_r(arr):
    """Exact Fisher-Freeman-Halton test via base R stats::fisher.test()."""
    flat = ",".join(str(int(x)) for x in arr.flatten(order="F"))
    expr = f"m <- matrix(c({flat}), nrow={arr.shape[0]}, ncol={arr.shape[1]}); cat(formatC(fisher.test(m)$p.value, digits=15, format='g'))"
    proc = subprocess.run(
        [os.environ.get("RSCRIPT_EXE", "Rscript"), "-e", expr],
        capture_output=True, text=True, check=True
    )
    return float(proc.stdout.strip())

def cat_test_p(table_2d):
    arr = np.asarray(table_2d, dtype=int)
    # Remove all-zero rows
    arr = arr[arr.sum(axis=1) > 0]
    if arr.shape[0] < 2:
        return float("nan"), "NA"
    if arr.shape == (2, 2):
        chi2, p_chi, _, exp = stats.chi2_contingency(arr, correction=True)
        if np.any(exp < 5):
            _, p_f = stats.fisher_exact(arr)
            return float(p_f), "Fisher exact"
        return float(p_chi), "Chi-square (Yates)"
    chi2, p_chi, _, exp = stats.chi2_contingency(arr, correction=False)
    if np.any(exp < 5):
        p_ffh = fisher_rxc_exact_via_r(arr)
        return float(p_ffh), "Fisher-Freeman-Halton exact"
    return float(p_chi), "Chi-square"

def cont_gpnmb_test(groups_dict):
    keys = [k for k, v in groups_dict.items() if len(v) > 0]
    if len(keys) < 2:
        return float("nan"), "NA"
    if len(keys) == 2:
        _, p = stats.mannwhitneyu(groups_dict[keys[0]], groups_dict[keys[1]], alternative="two-sided")
        return float(p), "Mann-Whitney U"
    _, p = stats.kruskal(*[groups_dict[k] for k in keys])
    return float(p), "Kruskal-Wallis"

def summarize_categorical(rows, col, levels, group_col, gpnmb_col, label):
    # Filter non-missing
    valid = [r for r in rows if r.get(col) not in (None, "", "NA", "N/A", ".")]
    missing_all = len(rows) - len(valid)
    hi_valid = [r for r in valid if r[group_col] == "High"]
    lo_valid = [r for r in valid if r[group_col] == "Low"]
    miss_hi = sum(1 for r in rows if r[group_col] == "High" and r.get(col) in (None, "", "NA", "N/A", "."))
    miss_lo = sum(1 for r in rows if r[group_col] == "Low" and r.get(col) in (None, "", "NA", "N/A", "."))

    tab = []
    gdict = {}
    for lv in levels:
        c_hi = sum(1 for r in hi_valid if r[col] == lv)
        c_lo = sum(1 for r in lo_valid if r[col] == lv)
        tab.append([c_hi, c_lo])
        gdict[lv] = [float(r[gpnmb_col]) for r in valid if r[col] == lv]

    p_grp, m_grp = cat_test_p(tab)
    p_cont, m_cont = cont_gpnmb_test(gdict)

    out_rows = []
    for idx, lv in enumerate(levels):
        c_all = sum(1 for r in valid if r[col] == lv)
        c_hi, c_lo = tab[idx]
        pct_all = 100.0 * c_all / len(valid) if valid else 0.0
        pct_hi = 100.0 * c_hi / len(hi_valid) if hi_valid else 0.0
        pct_lo = 100.0 * c_lo / len(lo_valid) if lo_valid else 0.0
        med_g = fmt_med_iqr(gdict[lv], 2) if gdict[lv] else "NA"
        out_rows.append({
            "variable": label if idx == 0 else "",
            "level": lv,
            "overall": f"{c_all} ({pct_all:.1f}%)",
            "gpnmb_high": f"{c_hi} ({pct_hi:.1f}%)",
            "gpnmb_low": f"{c_lo} ({pct_lo:.1f}%)",
            "p_group_balance": fmt_p(p_grp) if idx == 0 else "",
            "test_group_balance": m_grp if idx == 0 else "",
            "gpnmb_median_iqr": med_g,
            "p_continuous_gpnmb": fmt_p(p_cont) if idx == 0 else "",
            "test_continuous_gpnmb": m_cont if idx == 0 else "",
            "missing_note": f"缺失: 总{missing_all}（高{miss_hi}/低{miss_lo}）" if (idx == 0 and missing_all > 0) else ""
        })
    return out_rows

# -----------------------------------------------------------------------------
# 1. Pure HCC TCGA-LIHC (n = 353)
# -----------------------------------------------------------------------------
with open(OUT / "data/tcga_lihc_353_main_cohort.csv", encoding="utf-8-sig") as f:
    tcga = list(csv.DictReader(f))
assert len(tcga) == 353

tcga_hi = [r for r in tcga if r["GPNMB_group_353"] == "High"]
tcga_lo = [r for r in tcga if r["GPNMB_group_353"] == "Low"]

tcga_rows = []
# Age
age_all = [float(r["age"]) for r in tcga]
age_hi = [float(r["age"]) for r in tcga_hi]
age_lo = [float(r["age"]) for r in tcga_lo]
_, p_age_grp = stats.mannwhitneyu(age_hi, age_lo, alternative="two-sided")
r_age, p_age_cont = stats.spearmanr(age_all, [float(r["GPNMB_log2TPM"]) for r in tcga])
tcga_rows.append({
    "variable": "年龄（岁），中位数（IQR）",
    "level": "连续变量",
    "overall": fmt_med_iqr(age_all, 1),
    "gpnmb_high": fmt_med_iqr(age_hi, 1),
    "gpnmb_low": fmt_med_iqr(age_lo, 1),
    "p_group_balance": fmt_p(p_age_grp),
    "test_group_balance": "Mann-Whitney U",
    "gpnmb_median_iqr": f"Spearman r = {r_age:.3f}",
    "p_continuous_gpnmb": fmt_p(p_age_cont),
    "test_continuous_gpnmb": "Spearman rank",
    "missing_note": ""
})

# Sex
for r in tcga:
    r["sex_cn"] = "男" if r["sex"] == "male" else "女"
tcga_rows.extend(summarize_categorical(tcga, "sex_cn", ["男", "女"], "GPNMB_group_353", "GPNMB_log2TPM", "性别，例（%）"))

# AJCC Stage
for r in tcga:
    r["stage_cn"] = {"I": "Ⅰ期", "II": "Ⅱ期", "III/IV": "Ⅲ/Ⅳ期"}.get(r["stage_group"], "NA")
tcga_rows.extend(summarize_categorical(tcga, "stage_cn", ["Ⅰ期", "Ⅱ期", "Ⅲ/Ⅳ期"], "GPNMB_group_353", "GPNMB_log2TPM", "AJCC 临床分期，例（%）"))

# AJCC T stage
tcga_rows.extend(summarize_categorical(tcga, "t_group", ["T1/T2", "T3/T4"], "GPNMB_group_353", "GPNMB_log2TPM", "AJCC T 分期，例（%）"))

# Primary diagnosis (pure HCC subtypes)
for r in tcga:
    d = r["primary_diagnosis"]
    if d == "Hepatocellular carcinoma, NOS":
        r["diag_cn"] = "普通型肝细胞癌（NOS）"
    elif d == "Hepatocellular carcinoma, clear cell type":
        r["diag_cn"] = "透明细胞型肝细胞癌"
    else:
        r["diag_cn"] = "梭形细胞型肝细胞癌"
tcga_rows.extend(summarize_categorical(tcga, "diag_cn", ["普通型肝细胞癌（NOS）", "透明细胞型肝细胞癌", "梭形细胞型肝细胞癌"], "GPNMB_group_353", "GPNMB_log2TPM", "病理组织学亚型，例（%）"))

# OS events & follow-up time
ev_all = sum(int(r["os_event"]) for r in tcga)
ev_hi = sum(int(r["os_event"]) for r in tcga_hi)
ev_lo = sum(int(r["os_event"]) for r in tcga_lo)
fu_all = [float(r["os_time"]) / 30.4375 for r in tcga]
fu_hi = [float(r["os_time"]) / 30.4375 for r in tcga_hi]
fu_lo = [float(r["os_time"]) / 30.4375 for r in tcga_lo]
_, p_ev = stats.chi2_contingency([[ev_hi, len(tcga_hi) - ev_hi], [ev_lo, len(tcga_lo) - ev_lo]], correction=True)[:2]
tcga_rows.append({
    "variable": "总生存随访（月），中位数（IQR）",
    "level": "全体（含删失）",
    "overall": fmt_med_iqr(fu_all, 1),
    "gpnmb_high": fmt_med_iqr(fu_hi, 1),
    "gpnmb_low": fmt_med_iqr(fu_lo, 1),
    "p_group_balance": fmt_p(stats.mannwhitneyu(fu_hi, fu_lo, alternative="two-sided")[1]),
    "test_group_balance": "Mann-Whitney U",
    "gpnmb_median_iqr": f"死亡 {ev_all} 例（{100*ev_all/len(tcga):.1f}%）",
    "p_continuous_gpnmb": f"高{ev_hi}/低{ev_lo} (P={fmt_p(p_ev)})",
    "test_continuous_gpnmb": "Chi-square (Yates)",
    "missing_note": "TCGA 标准导出不含 AFP、HBV/HCV、肝硬化、微血管侵犯及肿瘤分级"
})

# -----------------------------------------------------------------------------
# 2. GSE14520 GPL3921 (n = 221)
# -----------------------------------------------------------------------------
with open(ROOT / "06_manuscript/纯生信中文稿_20260911/bulk_extension/results/GSE14520_GPL3921_analysis_patients.csv", encoding="utf-8-sig") as f:
    gse_pts = list(csv.DictReader(f))
with open(ROOT / "06_manuscript/纯生信中文稿_20260911/bulk_extension/data/GSE14520_Extra_Supplement_public.txt", encoding="utf-8", errors="replace") as f:
    sup_map = {r["Affy_GSM"]: r for r in csv.DictReader(f, delimiter="\t") if r.get("Affy_GSM")}

assert len(gse_pts) == 221
gse = []
for r in gse_pts:
    m = dict(r)
    m.update(sup_map[r["sample_id"]])
    gse.append(m)

med_gse = float(np.median([float(r["GPNMB"]) for r in gse]))
for r in gse:
    r["GPNMB_group"] = "High" if float(r["GPNMB"]) >= med_gse else "Low"
gse_hi = [r for r in gse if r["GPNMB_group"] == "High"]
gse_lo = [r for r in gse if r["GPNMB_group"] == "Low"]
print(f"GSE14520 (n=221): GPNMB median={med_gse:.4f}, High={len(gse_hi)}, Low={len(gse_lo)}")

# Map clean Chinese labels for GSE14520
for r in gse:
    r["sex_cn"] = "男" if r["Gender"] == "M" else "女"
    hbv = r.get("HBV viral status", "").strip()
    r["hbv_cn"] = {"CC": "慢性携带（CC）", "AVR-CC": "活动复制（AVR-CC）", "N": "阴性（N）"}.get(hbv, "NA")
    alt = r.get("ALT(>/<=50U/L)", "").strip()
    r["alt_cn"] = ">50 U/L" if alt == "high" else ("≤50 U/L" if alt == "low" else "NA")
    sz = r.get("Main Tumor Size (>/<=5 cm)", "").strip()
    r["size_cn"] = ">5 cm" if sz == "large" else ("≤5 cm" if sz == "small" else "NA")
    mn = r.get("Multinodular", "").strip()
    r["multi_cn"] = "是" if mn == "Y" else ("否" if mn == "N" else "NA")
    cir = r.get("Cirrhosis", "").strip()
    r["cirr_cn"] = "有肝硬化" if cir == "Y" else ("无肝硬化" if cir == "N" else "NA")
    afp = r.get("AFP (>/<=300ng/ml)", "").strip()
    r["afp_cn"] = ">300 ng/mL" if afp == "high" else ("≤300 ng/mL" if afp == "low" else "NA")
    r["tnm_cn"] = {"I": "Ⅰ期", "II": "Ⅱ期", "III/IV": "Ⅲ期"}.get(r["stage_group"], "NA")
    bclc = r.get("BCLC staging", "").strip()
    r["bclc_cn"] = bclc if bclc in ("0", "A", "B", "C") else "NA"
    clip = r.get("CLIP staging", "").strip()
    r["clip_cn"] = "0" if clip == "0" else ("1" if clip == "1" else ("≥2" if clip in ("2", "3", "4", "5") else "NA"))

gse_rows = []
g_age_all = [float(r["age"]) for r in gse]
g_age_hi = [float(r["age"]) for r in gse_hi]
g_age_lo = [float(r["age"]) for r in gse_lo]
_, gp_age_grp = stats.mannwhitneyu(g_age_hi, g_age_lo, alternative="two-sided")
gr_age, gp_age_cont = stats.spearmanr(g_age_all, [float(r["GPNMB"]) for r in gse])
gse_rows.append({
    "variable": "年龄（岁），中位数（IQR）",
    "level": "连续变量",
    "overall": fmt_med_iqr(g_age_all, 1),
    "gpnmb_high": fmt_med_iqr(g_age_hi, 1),
    "gpnmb_low": fmt_med_iqr(g_age_lo, 1),
    "p_group_balance": fmt_p(gp_age_grp),
    "test_group_balance": "Mann-Whitney U",
    "gpnmb_median_iqr": f"Spearman r = {gr_age:.3f}",
    "p_continuous_gpnmb": fmt_p(gp_age_cont),
    "test_continuous_gpnmb": "Spearman rank",
    "missing_note": ""
})

for col, levels, label in [
    ("sex_cn", ["男", "女"], "性别，例（%）"),
    ("hbv_cn", ["慢性携带（CC）", "活动复制（AVR-CC）", "阴性（N）"], "HBV 感染状态，例（%）"),
    ("cirr_cn", ["有肝硬化", "无肝硬化"], "肝硬化，例（%）"),
    ("alt_cn", [">50 U/L", "≤50 U/L"], "术前 ALT，例（%）"),
    ("afp_cn", [">300 ng/mL", "≤300 ng/mL"], "术前 AFP，例（%）"),
    ("size_cn", [">5 cm", "≤5 cm"], "主肿瘤直径，例（%）"),
    ("multi_cn", ["是", "否"], "多发肿瘤结节，例（%）"),
    ("tnm_cn", ["Ⅰ期", "Ⅱ期", "Ⅲ期"], "TNM 分期，例（%）"),
    ("bclc_cn", ["0", "A", "B", "C"], "BCLC 分期，例（%）"),
    ("clip_cn", ["0", "1", "≥2"], "CLIP 评分，例（%）"),
]:
    gse_rows.extend(summarize_categorical(gse, col, levels, "GPNMB_group", "GPNMB", label))

gev_all = sum(int(r["os_event"]) for r in gse)
gev_hi = sum(int(r["os_event"]) for r in gse_hi)
gev_lo = sum(int(r["os_event"]) for r in gse_lo)
gfu_all = [float(r["os_time"]) for r in gse]
gfu_hi = [float(r["os_time"]) for r in gse_hi]
gfu_lo = [float(r["os_time"]) for r in gse_lo]
_, gp_ev = stats.chi2_contingency([[gev_hi, len(gse_hi) - gev_hi], [gev_lo, len(gse_lo) - gev_lo]], correction=True)[:2]
gse_rows.append({
    "variable": "总生存随访（月），中位数（IQR）",
    "level": "全体（含删失）",
    "overall": fmt_med_iqr(gfu_all, 1),
    "gpnmb_high": fmt_med_iqr(gfu_hi, 1),
    "gpnmb_low": fmt_med_iqr(gfu_lo, 1),
    "p_group_balance": fmt_p(stats.mannwhitneyu(gfu_hi, gfu_lo, alternative="two-sided")[1]),
    "test_group_balance": "Mann-Whitney U",
    "gpnmb_median_iqr": f"死亡 {gev_all} 例（{100*gev_all/len(gse):.1f}%）",
    "p_continuous_gpnmb": f"高{gev_hi}/低{gev_lo} (P={fmt_p(gp_ev)})",
    "test_continuous_gpnmb": "Chi-square (Yates)",
    "missing_note": ""
})

# Write CSVs
fields = ["variable", "level", "overall", "gpnmb_high", "gpnmb_low",
          "p_group_balance", "test_group_balance", "gpnmb_median_iqr",
          "p_continuous_gpnmb", "test_continuous_gpnmb", "missing_note"]

with open(OUT / "tables/TableS_TCGA_LIHC_353_baseline_and_GPNMB.csv", "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(tcga_rows)

with open(OUT / "tables/TableS_GSE14520_221_baseline_and_GPNMB.csv", "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(gse_rows)

# Print quick summaries
print("\n=== TCGA-LIHC 353 Baseline Summary ===")
for r in tcga_rows:
    if r["variable"]:
        print(f"  {r['variable']} | {r['level']} | High={r['gpnmb_high']} vs Low={r['gpnmb_low']} | P_bal={r['p_group_balance']} | P_cont={r['p_continuous_gpnmb']}")
print("\n=== GSE14520 221 Baseline Summary ===")
for r in gse_rows:
    if r["variable"]:
        print(f"  {r['variable']} | {r['level']} | High={r['gpnmb_high']} vs Low={r['gpnmb_low']} | P_bal={r['p_group_balance']} | P_cont={r['p_continuous_gpnmb']}")
print("\nSaved both baseline CSV tables.")
