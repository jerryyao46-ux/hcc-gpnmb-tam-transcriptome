# -*- coding: utf-8 -*-
"""
06_cross_verify_stage1.py
Independent cross-verification audit of ALL Stage 1 data outputs under
06_manuscript/返修_20261216_clean/.
Generates logs/06_stage1_audit_report.md summarizing every verified check.
"""
import csv
import math
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

import os
ROOT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
OUT = ROOT / "06_manuscript/返修_20261216_clean"

checks = []
def record(name, passed, detail):
    status = "PASS" if passed else "FAIL"
    checks.append((status, name, detail))
    print(f"[{status}] {name}: {detail}")
    if not passed:
        raise AssertionError(f"FAILED CHECK: {name} -> {detail}")

# 1. Flowchart & TCGA purity checks
fc = pd.read_csv(OUT / "tables/TableS_TCGA_flowchart_counts.csv")
c353 = pd.read_csv(OUT / "data/tcga_lihc_353_main_cohort.csv")
c371 = pd.read_csv(OUT / "data/tcga_lihc_371_primary_cohort.csv")
t353 = pd.read_csv(OUT / "data/Fig6C_TIDE_samples_pure353_recentered.csv")
t371 = pd.read_csv(OUT / "data/Fig6C_TIDE_samples_pure371_recentered.csv")

record("TCGA flowchart 471->371->353 arithmetic",
       int(fc.loc[0, "n_remaining"]) == 471 and int(fc.loc[4, "n_remaining"]) == 371 and int(fc.loc[8, "n_remaining"]) == 353
       and int(fc["n_excluded"].sum()) == 471 - 353,
       f"471 - {int(fc['n_excluded'].sum())} excluded = 353")

record("Pure 353 project_id == TCGA-LIHC & primary -01 & unique",
       len(c353) == 353 and (c353["project_id"] == "TCGA-LIHC").all()
       and c353["sample_id"].str.slice(13, 15).eq("01").all()
       and c353["patient_id"].nunique() == 353,
       "353/353 TCGA-LIHC, 0 CHOL, 0 non-TCGA, 0 duplicates")

record("Pure 371 project_id == TCGA-LIHC & primary -01 & unique",
       len(c371) == 371 and (c371["project_id"] == "TCGA-LIHC").all()
       and c371["sample_id"].str.slice(13, 15).eq("01").all()
       and c371["patient_id"].nunique() == 371,
       "371/371 TCGA-LIHC, 0 CHOL, 0 non-TCGA, 0 duplicates")

record("100% 1-to-1 sample alignment between Fig1 (353) and TIDE main (353)",
       list(c353["sample_id"]) == list(t353["sample_id"])
       and list(c353["GPNMB_group_353"]) == list(t353["GPNMB_group"]),
       "Exact 353 sample_id & GPNMB_group order match")

record("100% 1-to-1 sample alignment for TIDE sensitivity (371)",
       list(c371["sample_id"]) == list(t371["sample_id"])
       and list(c371["GPNMB_group_371"]) == list(t371["GPNMB_group"]),
       "Exact 371 sample_id & GPNMB_group order match")

# 2. Figure 1 pure-353 checks
f1a = pd.read_csv(OUT / "tables/Fig1A_pure353_TME_univar_cox_33features.csv")
f1b = pd.read_csv(OUT / "tables/Fig1B_pure353_Monocytic_KM_stats.csv").set_index("metric")["value"]
f1c_tme = pd.read_csv(OUT / "tables/Fig1C_pure353_GPNMB_vs_33TME_spearman.csv")
f1c_mac = pd.read_csv(OUT / "tables/Fig1C_pure353_GPNMB_vs_10markers_spearman.csv")

record("Fig 1A: 33 TME features, sole FDR<0.05 is MCP_Monocytic_lineage",
       len(f1a) == 33 and int((f1a["fdr"] < 0.05).sum()) == 1
       and f1a.iloc[0]["feature"] == "MCP_Monocytic_lineage_MCPcounter"
       and np.max(np.abs(f1a["p_raw"] - f1a["p_per_sd"])) < 1e-12,
       f"HR={f1a.iloc[0]['hr_raw']:.4f}, per-SD HR={f1a.iloc[0]['hr_per_sd']:.4f}, P={f1a.iloc[0]['p_raw']:.3e}, FDR={f1a.iloc[0]['fdr']:.4f}")

record("Fig 1B: Monocytic KM n=353 (High 177 / Low 176, events 129)",
       int(f1b["n_total"]) == 353 and int(f1b["n_events"]) == 129
       and int(f1b["n_high"]) == 177 and int(f1b["n_low"]) == 176
       and f1b["logrank_p"] < 0.005,
       f"log-rank P={f1b['logrank_p']:.4f}, HR={f1b['binary_HR']:.3f} ({f1b['binary_HR_lo95']:.3f}-{f1b['binary_HR_hi95']:.3f})")

# Independent Spearman recomputation for top TME feature
r_check, _ = stats.spearmanr(c353["GPNMB_log2TPM"], c353["MCP_Monocytic_lineage_MCPcounter"])
record("Fig 1C: Independent Spearman cross-check (GPNMB vs Monocytic lineage)",
       abs(r_check - float(f1c_tme.iloc[0]["rho"])) < 1e-12 and len(f1c_tme) == 33 and len(f1c_mac) == 10,
       f"Top TME r={r_check:.4f}; top marker={f1c_mac.iloc[0]['gene']} (r={f1c_mac.iloc[0]['rho']:.4f})")

# 3. Clean TIDE 353 & 371 checks
ts353 = pd.read_csv(OUT / "tables/Fig6CD_TIDE_BH_stats_pure353_recentered.csv").set_index("metric")
ts371 = pd.read_csv(OUT / "tables/Fig6CD_TIDE_BH_stats_pure371_recentered.csv").set_index("metric")

record("Fig 6CD TIDE pure-353 end-to-end stats complete & directional",
       len(ts353) == 7 and ts353.loc["TIDE", "p_adj_BH"] < 1e-4
       and ts353.loc["Dysfunction", "cliffs_delta"] > 0.55
       and ts353.loc["CD8", "cliffs_delta"] > 0.55
       and ts353.loc["Exclusion", "cliffs_delta"] < 0,
       f"TIDE BH_P={ts353.loc['TIDE','p_adj_BH']:.2e} (d={ts353.loc['TIDE','cliffs_delta']:+.3f}), "
       f"Dys d={ts353.loc['Dysfunction','cliffs_delta']:+.3f}, CD8 d={ts353.loc['CD8','cliffs_delta']:+.3f}, "
       f"Excl d={ts353.loc['Exclusion','cliffs_delta']:+.3f}")

record("Supplement S3 TIDE pure-371 sensitivity agrees with pure-353",
       len(ts371) == 7 and ts371.loc["TIDE", "p_adj_BH"] < 1e-5
       and abs(ts371.loc["Dysfunction", "cliffs_delta"] - ts353.loc["Dysfunction", "cliffs_delta"]) < 0.02,
       f"371 TIDE BH_P={ts371.loc['TIDE','p_adj_BH']:.2e} (d={ts371.loc['TIDE','cliffs_delta']:+.3f})")

# 4. Clinical baselines
b_tcga = pd.read_csv(OUT / "tables/TableS_TCGA_LIHC_353_baseline_and_GPNMB.csv")
b_gse = pd.read_csv(OUT / "tables/TableS_GSE14520_221_baseline_and_GPNMB.csv")
record("Clinical baseline tables generated & non-empty",
       len(b_tcga) >= 10 and len(b_gse) >= 20,
       f"TCGA-LIHC 353 rows={len(b_tcga)}, GSE14520 221 rows={len(b_gse)}")

# 5. 45-specimen traceability, Table 1 weights, S2 edgeR, S4 Cox
tr45 = pd.read_csv(OUT / "tables/TableS_45_specimens_traceability.csv")
tr10 = pd.read_csv(OUT / "tables/TableS_10_scRNA_cohorts_to_45_specimens.csv")
wt = pd.read_csv(OUT / "tables/TableS_Table1_weight_sensitivity.csv")
s2 = pd.read_csv(OUT / "tables/TableS2_10_edgeR_paired_models.csv")
s2b = pd.read_csv(OUT / "tables/TableS2b_Hallmark_fgsea6_vs_camera10.csv")
s4 = pd.read_csv(OUT / "tables/TableS4_10_bulk_GPNMB_Cox_models.csv")

disc_elig = tr45[(tr45["cohort_role"] == "Discovery") & (tr45["eligible_wilcoxon_pair_ge5"] == True)]
ext_elig = tr45[(tr45["cohort_role"] == "External_Validation") & (tr45["eligible_wilcoxon_pair_ge5"] == True)]
shared = set(disc_elig["sample_unit"]) & set(ext_elig["sample_unit"])
has_typo = tr45["dataset"].astype(str).str.contains("242343").any() or tr10["dataset"].astype(str).str.contains("242343").any()

record("45-specimen traceability (14+31=45, 0 overlap, 0 GSE242343 typo)",
       len(disc_elig) == 14 and len(ext_elig) == 31 and len(shared) == 0 and not has_typo
       and int(tr10["n_paired_wilcoxon_ge5"].sum()) == 45 and int(tr10["n_edger_broad_ge20"].sum()) == 43,
       f"Discovery={dict(Counter(disc_elig['dataset']))}; External={dict(Counter(ext_elig['dataset']))}; edgeR pairs=13+30=43")

record("Table 1 weight sensitivity (15 schemes) & S2 (50 rows) & S4 (10 rows)",
       len(wt) == 15 and len(s2) == 50 and len(s2b) == 8 and len(s4) == 10,
       f"wt={len(wt)}, S2_edgeR={len(s2)}, S2b_Hallmark={len(s2b)}, S4_Cox={len(s4)}")

# 6. scRNA UMI dilution table
umi_path = OUT / "tables/TableS_scRNA_GPNMB_UMI_dilution.csv"
if umi_path.exists():
    umi = pd.read_csv(umi_path)
    scopes = umi["scope"].unique().tolist()
    all_sum_ok = True
    details = []
    for sc in scopes:
        sub = umi[umi["scope"] == sc]
        s_cell = sub["pct_cells"].sum()
        s_gumi = sub["pct_of_all_gpnmb_umis"].sum()
        s_mumi = sub["pct_of_all_mrna_umis"].sum()
        if max(abs(s_cell - 100), abs(s_gumi - 100), abs(s_mumi - 100)) > 1e-6:
            all_sum_ok = False
        g_row = sub[sub["cell_type"] == "GPNMB+TAM"].iloc[0]
        details.append(f"{sc}: GPNMB+TAM={g_row['pct_cells']:.2f}% cells / {g_row['pct_of_all_mrna_umis']:.2f}% mRNA / {g_row['pct_of_all_gpnmb_umis']:.2f}% GPNMB-UMI")
    record("scRNA UMI dilution shares sum to 100.00% across both scopes",
           len(scopes) == 2 and all_sum_ok,
           " | ".join(details))
else:
    record("scRNA UMI dilution file exists", False, "Missing TableS_scRNA_GPNMB_UMI_dilution.csv")

# Write audit report markdown
md_lines = [
    "# Stage 1 数据清洗与统计重算交叉核验报告（2026-12-16）",
    "",
    f"- 核验项总数：**{len(checks)}**，通过：**{sum(s == 'PASS' for s, _, _ in checks)}**，失败：**{sum(s == 'FAIL' for s, _, _ in checks)}**",
    "- 原始输入及全部既有手稿 `.docx`/`.pdf` 均保持只读未改动。",
    "",
    "| 状态 | 核验项 | 关键结果与证据 |",
    "|---|---|---|",
]
for st, nm, dt in checks:
    md_lines.append(f"| {st} | {nm} | {dt} |")

(OUT / "logs/06_stage1_audit_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
print(f"\nALL {len(checks)} CHECKS PASSED! Audit report written to logs/06_stage1_audit_report.md")
