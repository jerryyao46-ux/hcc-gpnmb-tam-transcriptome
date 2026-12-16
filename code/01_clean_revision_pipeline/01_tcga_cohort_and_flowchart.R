# =============================================================================
# 01_tcga_cohort_and_flowchart.R
# Build clean pure TCGA-LIHC cohorts (371 primary LIHC -> 353 pure HCC with OS),
# exact flowchart inclusion/exclusion counts, legacy 359/403 overlap audit,
# and pure-cohort mean-centered TIDE expression matrices.
# Uses base R only for maximal reproducibility.
# =============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)

root <- Sys.getenv("HCC_GPNMB_ROOT", unset = ".")
out_base <- file.path(root, "06_manuscript/返修_20261216_clean")
dir.create(file.path(out_base, "data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_base, "logs"), recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(out_base, "logs/01_tcga_cohort_and_flowchart.log")
log_con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

cat("=== 01_tcga_cohort_and_flowchart.R ===\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

# -----------------------------------------------------------------------------
# 1. Load GDC raw file map, clinical.tsv, expression matrix, TME tables
# -----------------------------------------------------------------------------
id_map <- read.csv(file.path(root, "01_bulk_TME_prognosis/TCGA_analysis/input/filename_TCGAID.csv"),
                   check.names = FALSE)
clin_raw <- read.delim(file.path(root, "01_bulk_TME_prognosis/TCGA_analysis/input/clinical/clinical.tsv"),
                       check.names = FALSE)
mat <- readRDS(file.path(root, "01_bulk_TME_prognosis/TME_prognosis/output/TCGA_full_log2TPM.rds"))
emap <- read.csv(file.path(root, "01_bulk_TME_prognosis/TME_prognosis/output/ensg_to_symbol_map.csv"),
                 check.names = FALSE)
deconv <- read.csv(file.path(root, "01_bulk_TME_prognosis/TME_prognosis/output/immune_deconv_all.csv"),
                   check.names = FALSE)
est <- read.csv(file.path(root, "01_bulk_TME_prognosis/TME_prognosis/output/estimate_scores_all.csv"),
                check.names = FALSE)
surv_legacy <- read.csv(file.path(root, "01_bulk_TME_prognosis/TCGA_analysis/output/TCGA_LIHC_survival_data.csv"),
                        check.names = FALSE)
tide_legacy <- read.csv(file.path(root, "05_sc_validation/output/tide_bulk_validation/TIDE_results_TCGA_LIHC.csv"),
                        check.names = FALSE)
ref_353 <- read.csv(file.path(root, "06_manuscript/纯生信中文稿_20260911/bulk_extension/results/TCGA_LIHC_analysis_patients.csv"),
                    check.names = FALSE)

cat("Loaded filename_TCGAID.csv rows:", nrow(id_map), "\n")
cat("Loaded clinical.tsv rows:", nrow(clin_raw), "\n")
cat("Loaded TCGA_full_log2TPM.rds dim:", nrow(mat), "x", ncol(mat), "\n")

# Deduplicate clinical.tsv to patient level (verify zero conflicts on key columns)
clean_na <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "'--", "--", "NA", "not reported", "Not Reported", "Unknown")] <- NA_character_
  x
}

clin_cols <- c("case_submitter_id", "project_id", "age_at_index", "gender",
               "ajcc_pathologic_stage", "ajcc_pathologic_t", "ajcc_pathologic_n",
               "ajcc_pathologic_m", "primary_diagnosis", "morphology",
               "vital_status", "days_to_death", "days_to_last_follow_up")
clin_sub <- clin_raw[, clin_cols]
for (cc in clin_cols) clin_sub[[cc]] <- clean_na(clin_sub[[cc]])

# Collapse per patient_id, verifying no conflicting non-NA values
collapse_unique <- function(v) {
  u <- unique(v[!is.na(v)])
  if (length(u) == 0) return(NA_character_)
  if (length(u) > 1) stop("Conflict in patient clinical field: ", paste(u, collapse = "; "))
  u[1]
}

pids <- unique(clin_sub$case_submitter_id)
clin_pat <- do.call(rbind, lapply(pids, function(pid) {
  sub <- clin_sub[clin_sub$case_submitter_id == pid, , drop = FALSE]
  as.data.frame(lapply(clin_cols, function(cc) collapse_unique(sub[[cc]])),
                col.names = clin_cols, stringsAsFactors = FALSE)
}))
names(clin_pat)[names(clin_pat) == "case_submitter_id"] <- "patient_id"
cat("Unique patients in clinical.tsv:", nrow(clin_pat), "\n")
print(table(clin_pat$project_id, useNA = "ifany"))

# -----------------------------------------------------------------------------
# 2. Trace GDC 471 download files -> 424 TCGA-LIHC -> 371 primary -> 353 pure HCC
# -----------------------------------------------------------------------------
all_barcodes <- id_map$ID
is_tcga <- grepl("^TCGA-", all_barcodes)
tcga_barcodes <- all_barcodes[is_tcga]
non_tcga_barcodes <- all_barcodes[!is_tcga]

tcga_pid <- substr(tcga_barcodes, 1, 12)
tcga_type <- substr(tcga_barcodes, 14, 15)
tcga_proj <- clin_pat$project_id[match(tcga_pid, clin_pat$patient_id)]

cat("\nGDC 471 breakdown:\n")
cat("  Non-TCGA barcodes:", length(non_tcga_barcodes), "\n")
print(table(tcga_proj, tcga_type, useNA = "ifany"))

# Filter to TCGA-LIHC primary tumors (-01) present in TCGA_full_log2TPM.rds
mat_cols <- colnames(mat)
mat_is_tcga <- grepl("^TCGA-", mat_cols)
mat_pid <- substr(mat_cols, 1, 12)
mat_type <- substr(mat_cols, 14, 15)
mat_proj <- clin_pat$project_id[match(mat_pid, clin_pat$patient_id)]

cat("\nExpression matrix (410 cols) breakdown:\n")
cat("  Non-TCGA:", sum(!mat_is_tcga), "\n")
print(table(mat_proj[mat_is_tcga], mat_type[mat_is_tcga], useNA = "ifany"))

lihc01_idx <- which(mat_is_tcga & mat_proj == "TCGA-LIHC" & mat_type == "01")
lihc01_barcodes <- sort(mat_cols[lihc01_idx])
lihc01_pids <- substr(lihc01_barcodes, 1, 12)
stopifnot(length(lihc01_barcodes) == 371)
stopifnot(length(unique(lihc01_pids)) == 371)

# Build 371 primary TCGA-LIHC table
gpnmb_ensg <- emap$ensembl_gene_id[emap$hgnc_symbol == "GPNMB"]
stopifnot(length(gpnmb_ensg) == 1, gpnmb_ensg == "ENSG00000136235")

df371 <- data.frame(
  sample_id = lihc01_barcodes,
  sample15 = substr(lihc01_barcodes, 1, 15),
  patient_id = lihc01_pids,
  GPNMB_log2TPM = as.numeric(mat[gpnmb_ensg, lihc01_barcodes]),
  stringsAsFactors = FALSE
)
df371 <- merge(df371, clin_pat, by = "patient_id", all.x = TRUE, sort = FALSE)
df371 <- df371[order(df371$patient_id), ]

# Parse age, sex, stage_group, T_group, OS
df371$age <- suppressWarnings(as.numeric(df371$age_at_index))
df371$sex <- tolower(df371$gender)

map_stage_group <- function(s) {
  out <- rep(NA_character_, length(s))
  out[grepl("^Stage I($|[AB])", s)] <- "I"
  out[grepl("^Stage II($|[AB])", s)] <- "II"
  out[grepl("^Stage III|^Stage IV", s)] <- "III/IV"
  out
}
df371$stage_group <- map_stage_group(df371$ajcc_pathologic_stage)

map_t_group <- function(t) {
  out <- rep(NA_character_, length(t))
  out[grepl("^T1|^T2", t)] <- "T1/T2"
  out[grepl("^T3|^T4", t)] <- "T3/T4"
  out
}
df371$t_group <- map_t_group(df371$ajcc_pathologic_t)

# OS definition identical to bulk_extension/analyze_bulk_survival.R
df371$os_event <- ifelse(df371$vital_status == "Dead", 1L,
                  ifelse(df371$vital_status == "Alive", 0L, NA_integer_))
d_death <- suppressWarnings(as.numeric(df371$days_to_death))
d_fu <- suppressWarnings(as.numeric(df371$days_to_last_follow_up))
df371$os_time <- ifelse(df371$os_event == 1L, d_death,
                 ifelse(df371$os_event == 0L, d_fu, NA_real_))

# Eligible pure HCC histology (exclude combined HCC-CCA, fibrolamellar, clear cell adenocarcinoma NOS)
eligible_hcc_diag <- c(
  "Hepatocellular carcinoma, NOS",
  "Hepatocellular carcinoma, clear cell type",
  "Hepatocellular carcinoma, spindle cell variant"
)
df371$eligible_histology <- df371$primary_diagnosis %in% eligible_hcc_diag

df371$exclusion_reason <- ifelse(!df371$eligible_histology,
                                 paste0("Non-pure HCC histology: ", df371$primary_diagnosis),
                          ifelse(is.na(df371$os_event), "Unknown vital status",
                          ifelse(is.na(df371$os_time), "Missing OS time",
                          ifelse(df371$os_time <= 0, "Non-positive OS time", ""))))

df371$in_353_main <- df371$exclusion_reason == ""

cat("\n371 primary TCGA-LIHC exclusion breakdown -> 353 pure HCC:\n")
print(table(df371$exclusion_reason))
stopifnot(sum(df371$in_353_main) == 353)

# GPNMB median split within 371
med_371 <- median(df371$GPNMB_log2TPM)
df371$GPNMB_group_371 <- ifelse(df371$GPNMB_log2TPM >= med_371, "High", "Low")
cat(sprintf("371 GPNMB median cutoff = %.6f (High=%d, Low=%d)\n",
            med_371, sum(df371$GPNMB_group_371 == "High"), sum(df371$GPNMB_group_371 == "Low")))

# -----------------------------------------------------------------------------
# 3. Build 353 pure HCC main cohort and cross-check against ref_353
# -----------------------------------------------------------------------------
df353 <- df371[df371$in_353_main, , drop = FALSE]
df353 <- df353[order(df353$patient_id), ]

# Exact cross-check vs bulk_extension/results/TCGA_LIHC_analysis_patients.csv
ref_ord <- ref_353[order(ref_353$patient_id), ]
stopifnot(identical(df353$patient_id, ref_ord$patient_id))
stopifnot(identical(df353$sample_id, ref_ord$sample_id))
stopifnot(max(abs(df353$GPNMB_log2TPM - ref_ord$GPNMB)) < 1e-12)
stopifnot(max(abs(df353$os_time - ref_ord$os_time)) == 0)
stopifnot(identical(as.integer(df353$os_event), as.integer(ref_ord$os_event)))
cat("VERIFIED: 353 pure HCC cohort matches TCGA_LIHC_analysis_patients.csv identically (max diff < 1e-12).\n")

med_353 <- median(df353$GPNMB_log2TPM)
df353$GPNMB_group_353 <- ifelse(df353$GPNMB_log2TPM >= med_353, "High", "Low")
cat(sprintf("353 GPNMB median cutoff = %.6f (High=%d, Low=%d; OS events=%d)\n",
            med_353, sum(df353$GPNMB_group_353 == "High"),
            sum(df353$GPNMB_group_353 == "Low"), sum(df353$os_event)))

# Merge 33 TME features (29 deconvolution + 4 ESTIMATE), restricted to TCGA barcodes
dec_tcga <- deconv[deconv$dataset == "TCGA" & grepl("^TCGA-", deconv$sample_id), , drop = FALSE]
est_tcga <- est[est$dataset == "TCGA" & grepl("^TCGA-", est$sample_id), , drop = FALSE]
dec_tcga$sample15 <- substr(dec_tcga$sample_id, 1, 15)
est_tcga$sample15 <- substr(est_tcga$sample_id, 1, 15)

feat_dec <- setdiff(grep("^(EPIC_|QTS_|MCP_)", names(dec_tcga), value = TRUE),
                    c("EPIC_ID", "QTS_ID", "MCP_ID"))
feat_est <- c("Stromal_Score", "Immune_Score", "ESTIMATE_Score", "TumorPurity")
stopifnot(length(feat_dec) == 29, length(feat_est) == 4)

tme_33 <- merge(dec_tcga[, c("sample_id", "sample15", feat_dec)],
                est_tcga[, c("sample15", feat_est)],
                by = "sample15")
stopifnot(!any(duplicated(tme_33$sample15)))

df353_full <- merge(df353, tme_33[, c("sample15", feat_dec, feat_est)], by = "sample15", all.x = TRUE, sort = FALSE)
df353_full <- df353_full[order(df353_full$patient_id), ]
stopifnot(nrow(df353_full) == 353, sum(is.na(df353_full$MCP_Monocytic_lineage_MCPcounter)) == 0)
cat("VERIFIED: All 353 pure HCC patients matched 33/33 TME features with 0 NAs and 0 duplicates.\n")

# Add 10 macrophage markers expression from TCGA_full_log2TPM.rds
mac_genes <- c("CSF1R", "FCGR3A", "CD163", "VSIG4", "ITGAM", "MARCO", "NRP1", "SPP1", "MRC1", "CD68")
for (g in mac_genes) {
  eg <- emap$ensembl_gene_id[emap$hgnc_symbol == g]
  stopifnot(length(eg) >= 1, eg[1] %in% rownames(mat))
  df353_full[[paste0("EXPR_", g)]] <- as.numeric(mat[eg[1], df353_full$sample_id])
}

# -----------------------------------------------------------------------------
# 4. Legacy 359 / 403 overlap audit for transparent Response Letter explanation
# -----------------------------------------------------------------------------
surv_leg_ok <- surv_legacy[!is.na(surv_legacy$OS.time) & !is.na(surv_legacy$OS.event) & surv_legacy$OS.time > 0, ]
surv_leg_ok$sample15 <- substr(surv_leg_ok$Sample_ID, 1, 15)
leg359_ids <- intersect(surv_leg_ok$sample15, tme_33$sample15)
leg359_pids <- substr(leg359_ids, 1, 12)
leg359_proj <- clin_pat$project_id[match(leg359_pids, clin_pat$patient_id)]

leg403_ids <- tide_legacy[[1]][grepl("^TCGA-", tide_legacy[[1]])]
leg403_pids <- substr(leg403_ids, 1, 12)
leg403_proj <- clin_pat$project_id[match(leg403_pids, clin_pat$patient_id)]

cat("\nLegacy cohort audit:\n")
cat("  Legacy 359:", length(leg359_ids), "| LIHC=", sum(leg359_proj == "TCGA-LIHC", na.rm = TRUE),
    "| CHOL=", sum(leg359_proj == "TCGA-CHOL", na.rm = TRUE),
    "| Overlap with pure 353=", length(intersect(leg359_pids, df353$patient_id)), "\n")
cat("  Legacy 403:", length(leg403_ids), "| LIHC=", sum(leg403_proj == "TCGA-LIHC", na.rm = TRUE),
    "| CHOL=", sum(leg403_proj == "TCGA-CHOL", na.rm = TRUE),
    "| Overlap with pure 371=", length(intersect(leg403_pids, df371$patient_id)),
    "| Overlap with pure 353=", length(intersect(leg403_pids, df353$patient_id)), "\n")

# -----------------------------------------------------------------------------
# 5. Save Flowchart Counts Table and Clean Cohort CSVs
# -----------------------------------------------------------------------------
flowchart_df <- data.frame(
  step = 1:9,
  stage_label = c(
    "GDC 原始下载 RNA-seq 文件",
    "剔除非 TCGA 项目条码（HCMI-CMDC 3 份样本/1 例患者，TARGET 4 份样本/4 例患者）",
    "剔除 TCGA-CHOL 胆管癌项目（原发瘤 32 例，癌旁 8 例）",
    "TCGA-LIHC 全部 RNA-seq 样本",
    "剔除癌旁正常组织（-11，50 例）及复发瘤（-02，3 例）",
    "TCGA-LIHC 唯一患者原发实体瘤（TIDE 敏感性复核集）",
    "剔除非纯 HCC 组织学（混合型 cHCC-CCA 7 例，纤维板层型 3 例，透明细胞腺癌 1 例）",
    "剔除总生存信息不可用或随访时间 ≤0（状态不明 1 例，OS 缺失 1 例，OS ≤0 共 5 例）",
    "纯 HCC TCGA-LIHC 统一主分析队列（TME Cox、KM、相关性、基线表、bulk 生存敏感性及 TIDE 主分析）"
  ),
  n_remaining = c(
    length(all_barcodes),
    length(tcga_barcodes),
    sum(tcga_proj == "TCGA-LIHC", na.rm = TRUE),
    sum(tcga_proj == "TCGA-LIHC", na.rm = TRUE),
    nrow(df371),
    nrow(df371),
    sum(df371$eligible_histology),
    nrow(df353),
    nrow(df353)
  ),
  n_excluded = c(
    0L,
    length(non_tcga_barcodes),
    sum(tcga_proj == "TCGA-CHOL", na.rm = TRUE),
    0L,
    sum(tcga_proj == "TCGA-LIHC" & tcga_type != "01", na.rm = TRUE),
    0L,
    sum(!df371$eligible_histology),
    sum(df371$eligible_histology & !df371$in_353_main),
    0L
  ),
  note = c(
    "filename_TCGAID.csv 与 metadata.cart.2024-08-28.json 交叉核验",
    "HCM-CSHL-0174 共 3 份样本（1 例患者），TARGET-RT 2 份，TARGET-NBL 2 份",
    "原混合口径 403 例中含 32 例 CHOL，359 例中含 30 例 CHOL，现已彻底剔除",
    "含 371 原发瘤 + 50 癌旁 + 3 复发瘤",
    "每例患者保留唯一原发实体瘤（-01）样本，重复取样 = 0",
    "TCGA-LIHC 全原发实体瘤（用于 TIDE 敏感性验证）",
    "仅保留 HCC NOS（355）、透明细胞型 HCC（4）、梭形细胞型 HCC（1）共 360 例",
    "GDC clinical.tsv 生存字段严格核验，129 例死亡事件（329 例分期完整含 115 例事件）",
    "全篇 bulk 模块 100% 同口径统一，0 胆管癌混入，0 口径分歧"
  ),
  stringsAsFactors = FALSE
)

write.csv(flowchart_df, file.path(out_base, "tables/TableS_TCGA_flowchart_counts.csv"), row.names = FALSE)
write.csv(df371, file.path(out_base, "data/tcga_lihc_371_primary_cohort.csv"), row.names = FALSE)
write.csv(df353_full, file.path(out_base, "data/tcga_lihc_353_main_cohort.csv"), row.names = FALSE)

cat("\nSaved flowchart counts and 371/353 cohort files.\n")
cat("\n=== sessionInfo ===\n")
print(sessionInfo())

sink(type = "message")
sink(type = "output")
close(log_con)
