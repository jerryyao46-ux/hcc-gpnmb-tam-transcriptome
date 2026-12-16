# -*- coding: utf-8 -*-
"""
03a_prepare_pure_tide_matrices.py
Build strictly pure-cohort gene-centered TIDE input matrices for:
  - Pure HCC TCGA-LIHC main cohort (n = 353)
  - All primary TCGA-LIHC sensitivity cohort (n = 371)
Also verifies mathematical equivalence to raw log2(TPM+0.001) centering.
"""
import csv
import sys
from pathlib import Path
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

import os
ROOT = Path(os.environ.get("HCC_GPNMB_ROOT", "."))
OUT = ROOT / "06_manuscript/返修_20261216_clean"
LEGACY_TIDE_MAT = ROOT / "05_sc_validation/output/tide_bulk_validation/TIDE_input_TCGA_LIHC.txt"

with open(OUT / "data/tcga_lihc_353_main_cohort.csv", encoding="utf-8-sig") as f:
    ids_353 = [r["sample_id"] for r in csv.DictReader(f)]
with open(OUT / "data/tcga_lihc_371_primary_cohort.csv", encoding="utf-8-sig") as f:
    ids_371 = [r["sample_id"] for r in csv.DictReader(f)]

assert len(ids_353) == 353 and len(set(ids_353)) == 353
assert len(ids_371) == 371 and len(set(ids_371)) == 371
assert set(ids_353).issubset(set(ids_371))

# Read legacy centered 410-column matrix and re-center strictly within 353 and 371
# Note: (x_ij - mean_410) - mean_S(x_ik - mean_410) == x_ij - mean_S(x_ik) exactly.
with open(LEGACY_TIDE_MAT, "r", encoding="utf-8") as src:
    header = src.readline().rstrip("\r\n").split("\t")
    col_names = header[1:]
    col_idx = {c: i for i, c in enumerate(col_names)}

    idx_353 = [col_idx[s] for s in ids_353]
    idx_371 = [col_idx[s] for s in ids_371]

    out_353_path = OUT / "data/TIDE_input_TCGA_LIHC_pure353_centered.tsv"
    out_371_path = OUT / "data/TIDE_input_TCGA_LIHC_pure371_centered.tsv"

    max_abs_mean_353 = 0.0
    max_abs_mean_371 = 0.0
    n_genes = 0
    gpnmb_check = {}

    with open(out_353_path, "w", encoding="utf-8", newline="\n") as f353, \
         open(out_371_path, "w", encoding="utf-8", newline="\n") as f371:
        f353.write("\t" + "\t".join(ids_353) + "\n")
        f371.write("\t" + "\t".join(ids_371) + "\n")

        for line in src:
            parts = line.rstrip("\r\n").split("\t")
            gene = parts[0]
            vals = np.fromiter((float(v) for v in parts[1:]), dtype=np.float64, count=len(col_names))

            v353 = vals[idx_353]
            c353 = v353 - v353.mean()
            max_abs_mean_353 = max(max_abs_mean_353, abs(float(c353.mean())))
            f353.write(gene + "\t" + "\t".join(f"{x:.10g}" for x in c353) + "\n")

            v371 = vals[idx_371]
            c371 = v371 - v371.mean()
            max_abs_mean_371 = max(max_abs_mean_371, abs(float(c371.mean())))
            f371.write(gene + "\t" + "\t".join(f"{x:.10g}" for x in c371) + "\n")

            if gene == "GPNMB":
                gpnmb_check["c353_first5"] = c353[:5].tolist()
                gpnmb_check["c371_first5"] = c371[:5].tolist()
            n_genes += 1

print(f"Written pure-353 matrix: {n_genes} genes x {len(ids_353)} samples -> {out_353_path.name}")
print(f"  Max |row mean| (353) = {max_abs_mean_353:.3e}")
print(f"Written pure-371 matrix: {n_genes} genes x {len(ids_371)} samples -> {out_371_path.name}")
print(f"  Max |row mean| (371) = {max_abs_mean_371:.3e}")

# Independent verification of GPNMB centered values against tcga_lihc_353_main_cohort.csv
with open(OUT / "data/tcga_lihc_353_main_cohort.csv", encoding="utf-8-sig") as f:
    g353 = np.array([float(r["GPNMB_log2TPM"]) for r in csv.DictReader(f)])
g353_c = g353 - g353.mean()
diff_353 = np.max(np.abs(g353_c[:5] - np.array(gpnmb_check["c353_first5"])))
print(f"Independent GPNMB centering cross-check (353, first 5): max abs diff = {diff_353:.3e}")
assert diff_353 < 1e-12, f"Unexpected diff: {diff_353}"
print("VERIFIED: Pure-cohort gene centering matches raw log2(TPM+0.001) to < 1e-12.")
