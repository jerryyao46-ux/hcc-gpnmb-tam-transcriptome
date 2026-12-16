# =============================================================================
# R1_fix_gsea_pseudobulk.R — 三合一修复脚本
#   [R1] GSEA 全基因 rank 重跑（Hallmark + C7）—— 修复预筛污染
#   [A1] 患者级 pseudobulk 敏感性分析（配对 Wilcoxon + Cliff's delta）
#   [A2] GPNMB cutoff 稳健性分析
# 输入：03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds
# 输出：04_sc_functional_analysis/output/rerun_20260901/
# =============================================================================
options(future.globals.maxSize = 60 * 1024^3)
flush_cat <- function(...) { cat(...); flush.console() }

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr)
  library(fgsea);  library(msigdbr)
  library(ggplot2); library(patchwork)
  library(data.table)
})

ROOT   <- "."
RDS    <- file.path(ROOT, "03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds")
OUTDIR <- file.path(ROOT, "04_sc_functional_analysis/output/rerun_20260901")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

LOG <- file.path(OUTDIR, "rerun_main.log")
log_con <- file(LOG, open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

set.seed(42)
cliffs_delta <- function(x, y) {
  # Cliff's delta: P(x>y) - P(x<y), x=组1(GPNMB+), y=组2(GPNMB-)
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA)
  mean(outer(x, y, ">")) - mean(outer(x, y, "<"))
}

t0 <- Sys.time()
flush_cat("=== 修复重跑 开始:", format(t0), "===\n\n")

# =============================================================================
# 0. 加载 + 统一样本单元
# =============================================================================
flush_cat("=== 0. 加载核心对象 ===\n")
seu <- readRDS(RDS)
flush_cat(sprintf("  %d cells x %d genes\n", ncol(seu), nrow(seu)))

md <- seu@meta.data
md$patient_unified <- ifelse(!is.na(md$Sample), paste0(md$dataset, "_", md$Sample),
                      ifelse(!is.na(md$sample), paste0(md$dataset, "_", md$sample),
                             md$orig.ident))
seu$patient_unified <- md$patient_unified
flush_cat(sprintf("  样本单元数: %d\n", length(unique(md$patient_unified))))

tam_cells <- colnames(seu)[seu$cell_type_fine %in% c("GPNMB+TAM", "GPNMB-TAM")]
flush_cat(sprintf("  TAM: %d (GPNMB+ %d / GPNMB- %d)\n\n",
    length(tam_cells), sum(seu$cell_type_fine == "GPNMB+TAM"), sum(seu$cell_type_fine == "GPNMB-TAM")))

# =============================================================================
# [R1] GSEA — 全基因 rank（无预筛）
# =============================================================================
flush_cat("=== R1. GSEA 全基因 rank 重跑 ===\n")

seu_tam <- subset(seu, cells = tam_cells)
Idents(seu_tam) <- "cell_type_fine"

flush_cat("  FindMarkers 全基因（min.pct=0, logfc.threshold=0）...\n")
deg_full <- FindMarkers(seu_tam, ident.1 = "GPNMB+TAM", ident.2 = "GPNMB-TAM",
                        test.use = "wilcox", min.pct = 0, logfc.threshold = 0,
                        verbose = FALSE)
deg_full$gene <- rownames(deg_full)
flush_cat(sprintf("  全基因 DEG 表: %d genes\n", nrow(deg_full)))
fwrite(deg_full, file.path(OUTDIR, "DEG_full_allgenes_TAM.csv"))

ranks <- deg_full$avg_log2FC
names(ranks) <- deg_full$gene
ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
flush_cat(sprintf("  rank 向量: %d genes\n", length(ranks)))

hallmark <- msigdbr::msigdbr(collection = "H", species = "Homo sapiens")
pathways_H <- split(hallmark$gene_symbol, hallmark$gs_name)
flush_cat(sprintf("  Hallmark sets: %d\n", length(pathways_H)))

gsea_H <- fgsea(pathways = pathways_H, stats = ranks)
gsea_H <- as.data.frame(gsea_H)
gsea_H$leadingEdge <- sapply(gsea_H$leadingEdge, function(x) paste(x, collapse = ";"))
gsea_H <- gsea_H %>% arrange(desc(NES))
fwrite(gsea_H, file.path(OUTDIR, "GSEA_Hallmark_full_rank.csv"))
flush_cat(sprintf("  Hallmark 显著 (padj<0.05): %d / %d\n",
    sum(gsea_H$padj < 0.05), nrow(gsea_H)))
for (r in seq_len(min(8, sum(gsea_H$padj < 0.05)))) {
  row <- gsea_H %>% filter(padj < 0.05) %>% slice(r)
  flush_cat(sprintf("    UP  %-45s NES=%+.2f padj=%.3g size=%d\n",
      row$pathway, row$NES, row$padj, row$size))
}
for (row_i in which(gsea_H$padj < 0.05 & gsea_H$NES < 0)) {
  flush_cat(sprintf("    DN  %-45s NES=%+.2f padj=%.3g size=%d\n",
      gsea_H$pathway[row_i], gsea_H$NES[row_i], gsea_H$padj[row_i], gsea_H$size[row_i]))
}

flush_cat("  C7 ImmuneSigDB...\n")
c7 <- msigdbr::msigdbr(collection = "C7", species = "Homo sapiens")
pathways_C7 <- split(c7$gene_symbol, c7$gs_name)
gsea_C7 <- as.data.frame(fgsea(pathways = pathways_C7, stats = ranks))
gsea_C7$leadingEdge <- sapply(gsea_C7$leadingEdge, function(x) paste(x, collapse = ";"))
gsea_C7 <- gsea_C7 %>% arrange(desc(NES))
fwrite(gsea_C7, file.path(OUTDIR, "GSEA_C7_full_rank.csv"))
flush_cat(sprintf("  C7 显著 (padj<0.05): %d / %d 检测\n\n",
    sum(gsea_C7$padj < 0.05), nrow(gsea_C7)))

# 代谢 module（修正 MVK 拼写）+ 全量 Hallmark 基因集对比
flush_cat("  代谢基因集修正版 module score（MVK 拼写修复）...\n")
metab_sets <- list(
  Glycolysis = c("HK2","PFKL","PFKM","ALDOA","GAPDH","PGK1","ENO1","PKM","LDHA","SLC2A1","SLC2A3","PDK1","HK1","ENO2","LDHB","GPI","TPI1"),
  Fatty_Acid_Metabolism = c("FASN","ACLY","ACACA","ACSL1","ACSL3","ACSL4","CPT1A","CPT2","ACOX1","ACOX2","HADHA","HADHB","EHHADH","PPARA","FABP4"),
  Cholesterol_Homeostasis = c("HMGCR","HMGCS1","MVK","PMVK","MVD","FDPS","FDFT1","SQLE","LSS","DHCR7","DHCR24","NPC1","NPC2","ABCA1"),
  Oxidative_Phosphorylation = c("NDUFA1","NDUFA2","NDUFB3","SDHA","SDHB","UQCRC1","UQCRC2","COX4I1","COX5A","ATP5A1","ATP5B","ATP5F1","CYC1","COX6C")
)
metab_stats <- list()
for (nm in names(metab_sets)) {
  genes <- intersect(metab_sets[[nm]], rownames(seu_tam))
  seu_tam <- AddModuleScore(seu_tam, features = list(genes), name = paste0("metab_"), nbin = 24)
  # AddModuleScore 每次追加 metab1, metab2... 用最后一列
  col_nm <- tail(grep("^metab", colnames(seu_tam@meta.data), value = TRUE), 1)
  sc <- seu_tam@meta.data[[col_nm]]
  grp <- seu_tam$cell_type_fine
  w <- wilcox.test(sc[grp == "GPNMB+TAM"], sc[grp == "GPNMB-TAM"])
  metab_stats[[nm]] <- data.frame(
    Pathway = nm, n_genes = length(genes),
    mean_pos = mean(sc[grp == "GPNMB+TAM"]), mean_neg = mean(sc[grp == "GPNMB-TAM"]),
    wilcox_p = w$p.value, cliff_delta = cliffs_delta(sc[grp == "GPNMB+TAM"], sc[grp == "GPNMB-TAM"]))
  colnames(seu_tam@meta.data)[colnames(seu_tam@meta.data) == col_nm] <- paste0("metab_", nm)
}
metab_df <- do.call(rbind, metab_stats)
metab_df$padj <- p.adjust(metab_df$wilcox_p, "BH")
fwrite(metab_df, file.path(OUTDIR, "metabolism_module_full_stats.csv"))
flush_cat("  代谢 module（细胞级）:\n"); print(metab_df[, c("Pathway","mean_pos","mean_neg","padj","cliff_delta")])

# =============================================================================
# [A1] 患者级 pseudobulk 敏感性分析
# =============================================================================
flush_cat("\n=== A1. 患者级 pseudobulk 敏感性 ===\n")

pb <- seu_tam@meta.data %>%
  mutate(patient_unified = as.character(patient_unified),
         grp = as.character(cell_type_fine)) %>%
  group_by(patient_unified, grp) %>%
  summarise(n_cells = n(), .groups = "drop")

# 只保留两组都有 >=5 细胞的患者（配对有意义）
keep_pts <- pb %>% group_by(patient_unified) %>%
  filter((grp == "GPNMB+TAM" & n_cells >= 5) & patient_unified %in%
         (pb %>% filter(grp == "GPNMB-TAM", n_cells >= 5) %>% pull(patient_unified))) %>%
  pull(patient_unified) %>% unique()
flush_cat(sprintf("  配对患者数 (两侧各>=5细胞): %d / %d\n",
    length(keep_pts), length(unique(pb$patient_unified))))

# 需要做患者级检验的指标
flush_cat("  计算患者级指标...\n")
md_tam <- seu_tam@meta.data
expr_genes <- c("GPNMB", "SPP1", "TREM2", "APOE", "FABP5", "CXCL9", "MARCO", "LGALS3", "VEGFA")
expr_mat <- as.matrix(GetAssayData(seu_tam, layer = "data")[expr_genes, , drop = FALSE])

pb_rows <- list()
for (pt in keep_pts) {
  cells_pos <- rownames(md_tam)[md_tam$patient_unified == pt & md_tam$cell_type_fine == "GPNMB+TAM"]
  cells_neg <- rownames(md_tam)[md_tam$patient_unified == pt & md_tam$cell_type_fine == "GPNMB-TAM"]
  if (length(cells_pos) < 5 || length(cells_neg) < 5) next
  row <- list(patient = pt, n_pos = length(cells_pos), n_neg = length(cells_neg))
  for (g in expr_genes) {
    row[[paste0(g, "_pos")]] <- mean(expr_mat[g, cells_pos])
    row[[paste0(g, "_neg")]] <- mean(expr_mat[g, cells_neg])
  }
  # 代谢 module 患者级
  for (nm in names(metab_sets)) {
    col_nm <- paste0("metab_", nm)
    row[[paste0(nm, "_pos")]] <- mean(md_tam[[col_nm]][rownames(md_tam) %in% cells_pos])
    row[[paste0(nm, "_neg")]] <- mean(md_tam[[col_nm]][rownames(md_tam) %in% cells_neg])
  }
  # CXCL9:SPP1 比值（患者级：两组各自算比值）
  cxcl9_pos <- mean(expr_mat["CXCL9", cells_pos]); spp1_pos <- mean(expr_mat["SPP1", cells_pos])
  cxcl9_neg <- mean(expr_mat["CXCL9", cells_neg]); spp1_neg <- mean(expr_mat["SPP1", cells_neg])
  row$ratio_pos <- if (spp1_pos > 0) cxcl9_pos / spp1_pos else NA
  row$ratio_neg <- if (spp1_neg > 0) cxcl9_neg / spp1_neg else NA
  pb_rows[[pt]] <- row
}
pb_df <- do.call(rbind, lapply(pb_rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
fwrite(pb_df, file.path(OUTDIR, "pseudobulk_per_patient.csv"))
flush_cat(sprintf("  pseudobulk 表: %d 患者\n", nrow(pb_df)))

# 配对 Wilcoxon（每指标：pos vs neg 跨患者配对）+ 细胞级对照 + 效应量
flush_cat("  配对检验结果:\n")
sens_results <- data.frame()
metrics <- c(expr_genes, names(metab_sets), "ratio")
for (m in metrics) {
  v_pos <- pb_df[[paste0(m, "_pos")]]; v_neg <- pb_df[[paste0(m, "_neg")]]
  ok <- is.finite(v_pos) & is.finite(v_neg)
  if (sum(ok) < 10) next
  wt <- wilcox.test(v_pos[ok], v_neg[ok], paired = TRUE)
  tt <- tryCatch(t.test(v_pos[ok], v_neg[ok], paired = TRUE), error = function(e) NULL)
  sens_results <- rbind(sens_results, data.frame(
    Metric = m, n_patients = sum(ok),
    mean_pos = mean(v_pos[ok]), mean_neg = mean(v_neg[ok]),
    paired_wilcox_p = wt$p.value,
    paired_cohens_d = if (!is.null(tt)) {
      dz <- mean(v_pos[ok] - v_neg[ok]); sd_d <- sd(v_pos[ok] - v_neg[ok])
      if (sd_d > 0) dz / sd_d else NA } else NA,
    direction_consistent = mean(v_pos[ok] > v_neg[ok]) > 0.5))
}
sens_results$padj <- p.adjust(sens_results$paired_wilcox_p, "BH")
fwrite(sens_results, file.path(OUTDIR, "pseudobulk_paired_tests.csv"))
for (i in seq_len(nrow(sens_results))) {
  r <- sens_results[i, ]
  flush_cat(sprintf("    %-22s n=%2d  pos=%.3f neg=%.3f  p=%9.2g  d=%+.2f  dir_ok=%s\n",
      r$Metric, r$n_patients, r$mean_pos, r$mean_neg, r$paired_wilcox_p,
      ifelse(is.na(r$paired_cohens_d), 0, r$paired_cohens_d), r$direction_consistent))
}

# TF 活性患者级（加载 VIPER 分数需重算太慢——改用 TF 目标基因 module 近似）
# 直接用 decoupleR 重算（5,982 细胞快）
flush_cat("  TF 活性患者级 (decoupleR VIPER)...\n")
suppressPackageStartupMessages({ library(decoupleR); library(dorothea); library(tibble) })
doro_net <- dorothea::dorothea_hs %>%
  filter(confidence %in% c("A","B")) %>% select(source = tf, target, mor)
reg_genes <- intersect(unique(doro_net$target), rownames(seu_tam))
vmat <- as.matrix(GetAssayData(seu_tam, layer = "data")[reg_genes, , drop = FALSE])
tf_act <- decouple(mat = vmat, network = doro_net, .source = "source", .target = "target",
                   statistics = c("viper"), minsize = 5)
vp <- tf_act %>% filter(statistic == "viper") %>%
  pivot_wider(id_cols = source, names_from = condition, values_from = score) %>%
  column_to_rownames("source") %>% as.matrix()

# 患者级聚合
key_tfs <- c("HIF1A","USF2","PPARG","ATF4","PPARA","RFX5","MYC","SREBF2","IRF1")
key_tfs <- intersect(key_tfs, rownames(vp))
tf_pb <- list()
for (pt in keep_pts) {
  cells_pos <- rownames(md_tam)[md_tam$patient_unified == pt & md_tam$cell_type_fine == "GPNMB+TAM"]
  cells_neg <- rownames(md_tam)[md_tam$patient_unified == pt & md_tam$cell_type_fine == "GPNMB-TAM"]
  if (length(cells_pos) < 5 || length(cells_neg) < 5) next
  row <- list(patient = pt)
  for (tf in key_tfs) {
    row[[paste0(tf, "_pos")]] <- mean(vp[tf, cells_pos])
    row[[paste0(tf, "_neg")]] <- mean(vp[tf, cells_neg])
  }
  tf_pb[[pt]] <- row
}
tf_pb_df <- do.call(rbind, lapply(tf_pb, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
tf_sens <- data.frame()
for (tf in key_tfs) {
  v_pos <- tf_pb_df[[paste0(tf, "_pos")]]; v_neg <- tf_pb_df[[paste0(tf, "_neg")]]
  ok <- is.finite(v_pos) & is.finite(v_neg)
  if (sum(ok) < 10) next
  wt <- wilcox.test(v_pos[ok], v_neg[ok], paired = TRUE)
  dz <- mean(v_pos[ok] - v_neg[ok]); sd_d <- sd(v_pos[ok] - v_neg[ok])
  tf_sens <- rbind(tf_sens, data.frame(TF = tf, n_patients = sum(ok),
    mean_pos = mean(v_pos[ok]), mean_neg = mean(v_neg[ok]),
    paired_wilcox_p = wt$p.value, paired_cohens_d = if (sd_d > 0) dz / sd_d else NA,
    direction_consistent = mean(v_pos[ok] > v_neg[ok]) > 0.5))
}
tf_sens$padj <- p.adjust(tf_sens$paired_wilcox_p, "BH")
fwrite(tf_sens, file.path(OUTDIR, "pseudobulk_TF_paired_tests.csv"))
flush_cat("  TF 患者级:\n")
for (i in seq_len(nrow(tf_sens))) {
  r <- tf_sens[i, ]
  flush_cat(sprintf("    %-8s n=%2d  p=%9.2g  d=%+.2f  dir_ok=%s\n",
      r$TF, r$n_patients, r$paired_wilcox_p,
      ifelse(is.na(r$paired_cohens_d), 0, r$paired_cohens_d), r$direction_consistent))
}

# =============================================================================
# [A2] GPNMB cutoff 稳健性
# =============================================================================
flush_cat("\n=== A2. cutoff 稳健性 ===\n")
g_tam <- FetchData(seu_tam, vars = "GPNMB")$GPNMB
g_pos <- g_tam[g_tam > 0]
cuts <- list(
  median_pos   = median(g_pos),
  q33_pos      = quantile(g_pos, 1/3),
  q67_pos      = quantile(g_pos, 2/3),
  binary_pos   = 0)
spp1 <- FetchData(seu_tam, vars = "SPP1")$SPP1

robust_rows <- data.frame()
for (nm in names(cuts)) {
  cut_v <- as.numeric(cuts[[nm]])
  grp_hi <- g_tam > cut_v  # binary: >0; 其余: >quantile
  n_hi <- sum(grp_hi)
  pct_hi <- 100 * n_hi / length(g_tam)
  # SPP1 overlap precision: P(SPP1>0 | GPNMB-high)
  prec <- 100 * mean(spp1[grp_hi] > 0)
  # 代谢 module 差异方向
  md_col <- seu_tam@meta.data$metab_Cholesterol_Homeostasis
  w <- wilcox.test(md_col[grp_hi], md_col[!grp_hi])
  robust_rows <- rbind(robust_rows, data.frame(
    cutoff_scheme = nm, cutoff_value = round(cut_v, 3),
    n_GPNMB_high = n_hi, pct_of_TAM = round(pct_hi, 1),
    SPP1_precision_pct = round(prec, 1),
    chol_module_p = signif(w$p.value, 3),
    chol_module_dir = ifelse(mean(md_col[grp_hi]) > mean(md_col[!grp_hi]), "UP in high", "DOWN in high")))
}
fwrite(robust_rows, file.path(OUTDIR, "cutoff_robustness.csv"))
flush_cat("  cutoff 稳健性:\n"); print(robust_rows)

# 89.8% precision / 52.7% recall 的非中位数口径版本（按 GPNMB>0 二分）
flush_cat("\n  SPP1 overlap (binary GPNMB>0 口径):\n")
gp <- g_tam > 0; sp <- spp1 > 0
flush_cat(sprintf("    P(SPP1+|GPNMB+) = %.1f%%  (n GPNMB+ = %d)\n", 100*mean(sp[gp]), sum(gp)))
flush_cat(sprintf("    P(GPNMB+|SPP1+) = %.1f%%\n", 100*mean(gp[sp])))

t1 <- Sys.time()
flush_cat(sprintf("\n=== 完成: %s (耗时 %.1f min) ===\n", format(t1), as.numeric(difftime(t1, t0, units = "mins"))))
sink(type = "message"); sink(type = "output"); close(log_con)
