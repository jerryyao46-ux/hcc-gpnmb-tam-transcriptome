# HCC GPNMB-High TAMs: Transcriptional Characterization & Reproducibility Code

Analysis code and summary source tables for the manuscript:

> **Transcriptional features of GPNMB-high tumor-associated macrophages in hepatocellular carcinoma**  
> *(肝细胞癌中GPNMB高表达肿瘤相关巨噬细胞的转录特征)*

## Overview

This repository provides the reproducible R and Python scripts and aggregate source tables used to:

1. **Pure HCC TCGA-LIHC bulk cohort curation & microenvironment survival screening (`n = 353` pure HCC primary tumors; `n = 371` all primary TCGA-LIHC sensitivity set)**, explicitly removing non-TCGA barcodes (`n = 7`), cholangiocarcinoma (`TCGA-CHOL`, `n = 40`), adjacent normal/recurrent tissues (`n = 53`), non-pure HCC histologies (`n = 11`), and invalid/missing OS records (`n = 7`).
2. **End-to-end pure-cohort gene-centered TIDE evaluation** (`tidepy v1.3.9`, `cancer="Other"`, `pretreat=False`, `vthres=0.0`) on pure HCC TCGA-LIHC (`n = 353`) and all primary TCGA-LIHC (`n = 371`), with R/Python cross-verification (`wilcox.test` vs `scipy.stats.mannwhitneyu`, Cliff's δ, Benjamini–Hochberg FDR).
3. **Clinicopathological baseline balance & bulk survival sensitivity** across pure `TCGA-LIHC` (`n = 353`, complete clinical `n = 329`) and external `GSE14520` GPL3921 (`n = 221`, complete clinical `n = 219`), including exact Fisher–Freeman–Halton tests for sparse contingency tables and 10 per-SD Cox proportional hazards models.
4. **Single-cell RNA-seq discovery (4 GEO datasets: `GSE125449`, `GSE140228`, `GSE149614`, `GSE166635`; 36 patients, 113,936 cells) and 6-cohort external validation (`GSE151530`, `GSE189903`, `GSE242889`, `GSE282343`, `GSE282701`, `GSE290925`; 75 patients, 556,284 cells)**:
   - Candidate TAM surface-marker 5-dimension screening & 15-scheme weight sensitivity analysis (`TableS_Table1_weight_sensitivity.csv`)
   - Single-cell raw-UMI bulk-dilution quantification across all 15 cell types (`TableS_scRNA_GPNMB_UMI_dilution.csv`)
   - Within-specimen paired myeloid comparisons across 45 independent primary HCC specimens (14 discovery + 31 external, 0 overlap; `TableS_45_specimens_traceability.csv`)
   - 10 raw-count `edgeR` quasi-likelihood paired pseudobulk models (43 pairs under ≥20 cells/group with `percent.mt < 20%` QC) and `voom`/`camera` competitive Hallmark gene-set tests (`TableS2_10_edgeR_paired_models.csv`, `TableS2b_Hallmark_fgsea6_vs_camera10.csv`).

## Repository Structure

```text
.
├── code/
│   ├── 01_clean_revision_pipeline/      # Pure TCGA-LIHC 353/371 cleaning, Fig 1, TIDE, baselines, UMI dilution, traceability, figures
│   ├── 02_core_scRNA_and_pseudobulk/    # Upstream Seurat/Harmony, GSEA, CellChat, paired specimen, edgeR/camera, bulk Cox scripts
│   └── 03_verification_checks/          # Independent verification scripts (Figure 5 & TIDE precision)
├── source_tables/                       # De-identified aggregate statistical & audit CSV tables
├── LICENSE                              # MIT License
└── README.md
```

## Public Data Sources (Raw Inputs)

All primary transcriptomic datasets are publicly available and de-identified (no primary human specimen collection):

- **Bulk RNA-seq / Microarray**: TCGA-LIHC (GDC Data Portal), `GSE14520` (GPL3921)
- **Single-cell Discovery (4 datasets)**: `GSE125449`, `GSE140228` (10x Droplet), `GSE149614`, `GSE166635`
- **Single-cell Replication (6 datasets)**: `GSE151530`, `GSE189903`, `GSE242889`, `GSE282343`, `GSE282701`, `GSE290925`

## Software Environment

- **R**: `4.6.0` (`survival 3.8-6`, `Matrix`, `Seurat 5.5.0`, `Harmony 2.0.2`, `scDblFinder 1.26.0`, `fgsea 1.38.0`, `decoupleR 2.17.0`, `CellChat 1.6.1`, `Monocle3 1.3.7`, `edgeR v4`, `limma::camera`)
- **Python**: `3.14` (`numpy`, `pandas`, `scipy`, `matplotlib`, `Pillow`, `tidepy 1.3.9`)

## Execution

Set `HCC_GPNMB_ROOT` to your local directory containing downloaded public TCGA/GEO inputs, then run the numbered scripts in `code/01_clean_revision_pipeline/` in order (`01_` → `08_`). Run `06_cross_verify_stage1.py` and `06b_verify_tide_in_R.R` to execute all 14 automated integrity assertions and R/Python statistical parity checks.
