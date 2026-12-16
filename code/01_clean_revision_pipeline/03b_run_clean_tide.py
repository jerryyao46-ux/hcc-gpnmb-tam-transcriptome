# -*- coding: utf-8 -*-
"""
03b_run_clean_tide.py
End-to-end clean TIDE execution using official tidepy (v1.3.9):
  Step A: Parameter fidelity check against legacy 410-sample TIDE_results_TCGA_LIHC.csv
  Step B: Run official tidepy on strictly pure-cohort gene-centered TCGA-LIHC:
          - Main cohort: Pure HCC TCGA-LIHC (n = 353)
          - Sensitivity cohort: All primary TCGA-LIHC (n = 371)
  Step C: Compute two-sided Mann-Whitney U (with continuity/tie correction, matching
          R wilcox.test default), BH FDR across 7 metrics, and exact Cliff's delta.
"""
import csv
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")
# Assumes tidepy>=1.3.9 is installed in active Python environment (pip install tidepy)

import tidepy
from tidepy.pred import TIDE

import os
ROOT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
OUT = ROOT / "06_manuscript/返修_20261216_clean"

print(f"=== 03b_run_clean_tide.py | tidepy {getattr(tidepy, '__version__', '1.3.9')} ===")

# -----------------------------------------------------------------------------
# Step A: Reproduce legacy 410-sample TIDE_results_TCGA_LIHC.csv to verify params
# -----------------------------------------------------------------------------
leg_in = pd.read_csv(ROOT / "05_sc_validation/output/tide_bulk_validation/TIDE_input_TCGA_LIHC.txt",
                     sep="\t", index_col=0)
leg_ref = pd.read_csv(ROOT / "05_sc_validation/output/tide_bulk_validation/TIDE_results_TCGA_LIHC.csv",
                      index_col=0)

res_leg_check = TIDE(leg_in, cancer="Other", pretreat=False, vthres=0.0)
common_idx = leg_ref.index.intersection(res_leg_check.index)
assert len(common_idx) == len(leg_ref) == 410
for col in ["TIDE", "Dysfunction", "Exclusion", "CD8", "MDSC", "CAF", "TAM M2"]:
    diff = np.max(np.abs(res_leg_check.loc[common_idx, col].astype(float) - leg_ref.loc[common_idx, col].astype(float)))
    print(f"  Legacy 410 fidelity check [{col:11s}]: max abs diff = {diff:.3e}")
assert np.max(np.abs(res_leg_check.loc[common_idx, "TIDE"].astype(float) - leg_ref.loc[common_idx, "TIDE"].astype(float))) < 1e-8
print("VERIFIED: tidepy(cancer='Other', pretreat=False, vthres=0.0) reproduces legacy TIDE exactly!\n")
del leg_in, leg_ref, res_leg_check

# -----------------------------------------------------------------------------
# Helper: BH-corrected Mann-Whitney U + Cliff's delta
# -----------------------------------------------------------------------------
def cliffs_delta(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    gt = np.sum(x[:, None] > y[None, :])
    lt = np.sum(x[:, None] < y[None, :])
    return float((gt - lt) / (len(x) * len(y)))

def analyze_tide_cohort(expr_path, cohort_csv, group_col, label, out_samples_csv, out_stats_csv):
    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    meta = pd.read_csv(cohort_csv)
    assert list(expr.columns) == list(meta["sample_id"])

    tide_out = TIDE(expr, cancer="Other", pretreat=False, vthres=0.0)
    tide_out = tide_out.loc[meta["sample_id"]].copy()
    tide_out.insert(0, "sample_id", tide_out.index)
    tide_out["patient_id"] = meta["patient_id"].values
    tide_out["GPNMB_log2TPM"] = meta["GPNMB_log2TPM"].values
    tide_out["GPNMB_group"] = meta[group_col].values

    tide_out.to_csv(out_samples_csv, index=False, encoding="utf-8-sig")

    hi = tide_out[tide_out["GPNMB_group"] == "High"]
    lo = tide_out[tide_out["GPNMB_group"] == "Low"]

    metrics = ["TIDE", "Dysfunction", "Exclusion", "CD8", "MDSC", "CAF", "TAM M2"]
    rows = []
    for m in metrics:
        xh = hi[m].astype(float).values
        xl = lo[m].astype(float).values
        # Exact match to R wilcox.test(..., exact=FALSE, correct=TRUE): SciPy mannwhitneyu(method='asymptotic', use_continuity=True)
        u_stat, p_val = stats.mannwhitneyu(xh, xl, alternative="two-sided", use_continuity=True, method="asymptotic")
        cd = cliffs_delta(xh, xl)
        # Also verify relationship: cliff_delta = 2*U/(n1*n2) - 1
        cd_u = 2.0 * u_stat / (len(xh) * len(xl)) - 1.0
        assert abs(cd - cd_u) < 1e-12
        rows.append({
            "cohort": label,
            "metric": m,
            "n_high": len(xh),
            "n_low": len(xl),
            "median_high": float(np.median(xh)),
            "iqr25_high": float(np.percentile(xh, 25)),
            "iqr75_high": float(np.percentile(xh, 75)),
            "median_low": float(np.median(xl)),
            "iqr25_low": float(np.percentile(xl, 25)),
            "iqr75_low": float(np.percentile(xl, 75)),
            "u_stat": float(u_stat),
            "p_raw": float(p_val),
            "p_adj_BH": np.nan,
            "cliffs_delta": cd,
        })

    # Benjamini-Hochberg across 7 metrics
    pvals = np.array([r["p_raw"] for r in rows])
    order = np.argsort(pvals)
    bh = np.empty(len(pvals))
    prev = 1.0
    for k, idx in enumerate(order[::-1]):
        rank = len(pvals) - k
        prev = min(prev, pvals[idx] * len(pvals) / rank)
        bh[idx] = prev
    for r, q in zip(rows, bh):
        r["p_adj_BH"] = float(q)

    res_df = pd.DataFrame(rows)
    res_df.to_csv(out_stats_csv, index=False, encoding="utf-8-sig")

    print(f"=== {label} (High={len(hi)}, Low={len(lo)}, total={len(tide_out)}) ===")
    for _, r in res_df.iterrows():
        print(f"  {r['metric']:11s}: High={r['median_high']:+.4f} vs Low={r['median_low']:+.4f} | "
              f"P={r['p_raw']:.3e} | BH_P={r['p_adj_BH']:.3e} | Cliff_d={r['cliffs_delta']:+.3f}")
    print()
    return res_df

# -----------------------------------------------------------------------------
# Step B & C: Run on pure 353 (Main) and pure 371 (Sensitivity)
# -----------------------------------------------------------------------------
s353 = analyze_tide_cohort(
    OUT / "data/TIDE_input_TCGA_LIHC_pure353_centered.tsv",
    OUT / "data/tcga_lihc_353_main_cohort.csv",
    "GPNMB_group_353",
    "TCGA_LIHC_pureHCC_353_recentered",
    OUT / "data/Fig6C_TIDE_samples_pure353_recentered.csv",
    OUT / "tables/Fig6CD_TIDE_BH_stats_pure353_recentered.csv",
)

s371 = analyze_tide_cohort(
    OUT / "data/TIDE_input_TCGA_LIHC_pure371_centered.tsv",
    OUT / "data/tcga_lihc_371_primary_cohort.csv",
    "GPNMB_group_371",
    "TCGA_LIHC_allPrimary_371_recentered",
    OUT / "data/Fig6C_TIDE_samples_pure371_recentered.csv",
    OUT / "tables/Fig6CD_TIDE_BH_stats_pure371_recentered.csv",
)

# Combined comparison table for Supplement S3
comb = pd.concat([s353, s371], ignore_index=True)
comb.to_csv(OUT / "tables/TableS3_TIDE_pure353_and_pure371_recentered.csv", index=False, encoding="utf-8-sig")
print("Saved all clean end-to-end TIDE outputs.")
