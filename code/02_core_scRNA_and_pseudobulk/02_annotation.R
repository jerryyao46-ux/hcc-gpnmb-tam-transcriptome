# =============================================================================
# 脚本：基于 v2 整合对象重新注释细胞类型
# 方法：SingleR 粗分类 → AddModuleScore 精细注释（M1/M2, T cell subtypes）
# 输入：GPNMB校正/data/processed/HCC_integrated_v2.rds
# 输出：GPNMB校正/data/processed/HCC_annotated_v2.rds
# =============================================================================

options(future.globals.maxSize = 8 * 1024^3)
flush_cat <- function(...) { cat(...); flush.console() }

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(celldex)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

BASE_DIR <- tryCatch(
  dirname(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path))),
  error = function(e) {
    args <- commandArgs(trailingOnly = FALSE)
    f <- sub("--file=", "", grep("--file=", args, value = TRUE))
    if (length(f)) dirname(dirname(normalizePath(f))) else getwd()
  }
)
if (basename(BASE_DIR) == "scripts") BASE_DIR <- dirname(BASE_DIR)

PROC_DIR <- file.path(BASE_DIR, "data", "processed")
ANN_DIR  <- file.path(BASE_DIR, "results", "annotation")
LOG_DIR  <- file.path(BASE_DIR, "logs")
for (d in c(PROC_DIR, ANN_DIR, LOG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

LOG_FILE <- file.path(LOG_DIR, "02_annotation.log")
log_con <- file(LOG_FILE, open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

set.seed(42)
flush_cat(sprintf("时间: %s\n", Sys.time()))

# =============================================================================
# 1. 加载
# =============================================================================
flush_cat("=== 加载 v2 整合对象 ===\n")
seu <- readRDS(file.path(PROC_DIR, "HCC_integrated_v2.rds"))
flush_cat(sprintf("  %d cells, %d genes\n", ncol(seu), nrow(seu)))

# =============================================================================
# 2. SingleR 自动注释
# =============================================================================
flush_cat("\n=== SingleR 自动注释 ===\n")

logcounts_mat <- GetAssayData(seu, assay = "RNA", layer = "data")

SINGLER_OK <- FALSE
tryCatch({
  flush_cat("下载 HPCA 参考数据库...\n")
  ref_hpca <- HumanPrimaryCellAtlasData()

  flush_cat("运行 SingleR (HPCA)...\n")
  singler_hpca <- SingleR(
    test = logcounts_mat, ref = ref_hpca,
    labels = ref_hpca$label.main
  )
  seu$singler_hpca   <- singler_hpca$labels
  seu$singler_pruned <- singler_hpca$pruned.labels
  SINGLER_OK <- TRUE
  flush_cat("SingleR 完成\n")
}, error = function(e) {
  flush_cat(sprintf("SingleR 失败: %s\n  改用 Marker Score 注释\n", e$message))
})

# Marker Score 回退
if (!SINGLER_OK) {
  flush_cat("使用 Marker 基因评分注释...\n")
  marker_list <- list(
    "Hepatocyte/Tumor" = c("ALB", "AFP", "GPC3", "APOA1", "FABP1", "KRT18", "KRT19"),
    "T_cell"     = c("CD3D", "CD3E", "CD2", "IL7R"),
    "CD8_T"      = c("CD3D", "CD3E", "CD8A", "CD8B", "GZMB", "PRF1", "GZMK"),
    "CD4_T"      = c("IL7R", "CCR7", "TCF7", "LEF1"),
    "Treg"       = c("FOXP3", "IL2RA", "CTLA4"),
    "NK_cell"    = c("KLRF1", "KLRD1", "NCR1", "FCGR3A", "GNLY"),
    "B_cell"     = c("CD79A", "MS4A1", "CD19", "CD79B"),
    "Plasma"     = c("MZB1", "IGHG1", "JCHAIN", "XBP1"),
    "Macro"      = c("CD68", "LYZ", "CSF1R", "FCGR3A"),
    "M1_TAM"     = c("TNF", "IL1B", "CXCL9", "CXCL10"),
    "M2_TAM"     = c("CD163", "MRC1", "CCL18", "MS4A4A"),
    "DC"         = c("ITGAX", "HLA-DRA", "CD1C", "CLEC9A", "XCR1"),
    "Endothelial" = c("PECAM1", "VWF", "CDH5", "PLVAP"),
    "CAF"        = c("COL1A1", "COL1A2", "DCN", "LUM", "FAP", "PDPN")
  )
  score_cols <- c()
  for (ct in names(marker_list)) {
    genes_present <- intersect(marker_list[[ct]], rownames(seu))
    if (length(genes_present) == 0) next
    score_name <- gsub("[/ ]", "_", ct)
    seu <- AddModuleScore(seu, features = list(genes_present), name = score_name, nbin = 24)
    score_cols <- c(score_cols, setNames(paste0(score_name, "1"), ct))
  }
  if (length(score_cols) > 0) {
    score_df <- seu@meta.data[, score_cols, drop = FALSE]
    colnames(score_df) <- names(score_cols)
    seu$singler_hpca <- apply(score_df, 1, function(x) names(which.max(x)))
  }
}

# =============================================================================
# 3. 粗分类
# =============================================================================
flush_cat("\n=== 粗分类 ===\n")

map_cell_type <- function(singler_label) {
  label <- tolower(singler_label)
  dplyr::case_when(
    grepl("hepatocyte|hepat", label) ~ "Hepatocyte/Tumor",
    grepl("t cell|t_cell|cd4|cd8|tc |nk t", label) ~ "T cell",
    grepl("nk|natural killer", label) ~ "NK cell",
    grepl("b cell|b_cell|^b$", label) ~ "B cell",
    grepl("plasma|pc ", label) ~ "Plasma cell",
    grepl("macrophage|monocyte|kupffer", label) ~ "Macrophage/Monocyte",
    grepl("dendritic|dc ", label) ~ "Dendritic cell",
    grepl("endothel", label) ~ "Endothelial cell",
    grepl("fibroblast|stellate|myofibro|stromal", label) ~ "Fibroblast/CAF",
    is.na(singler_label) ~ "Unknown",
    TRUE ~ "Other"
  )
}

seu$cell_type_major <- map_cell_type(seu$singler_hpca)

# =============================================================================
# 4. 精细注释 — AddModuleScore 方法
# =============================================================================
flush_cat("\n=== 精细注释 ===\n")

seu$cell_type_fine <- seu$cell_type_major

# --- 4a. M1/M2 TAM 极化分类 ---
flush_cat("\n--- M1/M2 极化 (AddModuleScore) ---\n")

mac_cells <- which(seu$cell_type_major == "Macrophage/Monocyte")
if (length(mac_cells) > 0) {
  m2_genes <- intersect(c("CD163", "MRC1", "CCL18", "MS4A4A"), rownames(seu))
  m1_genes <- intersect(c("TNF", "IL1B", "CXCL9", "CXCL10"), rownames(seu))

  flush_cat(sprintf("  M2 markers: %s\n", paste(m2_genes, collapse = ", ")))
  flush_cat(sprintf("  M1 markers: %s\n", paste(m1_genes, collapse = ", ")))

  if (length(m2_genes) >= 2 && length(m1_genes) >= 2) {
    seu <- AddModuleScore(seu, features = list(m2_genes), name = "M2Score", nbin = 24)
    seu <- AddModuleScore(seu, features = list(m1_genes), name = "M1Score", nbin = 24)

    m2_score <- seu$M2Score1[mac_cells]
    m1_score <- seu$M1Score1[mac_cells]

    delta <- m2_score - m1_score

    # 自适应阈值: 0.3 * MAD（中位数绝对偏差）
    mad_delta <- mad(delta)
    threshold <- max(0.3 * mad_delta, 0.05)

    flush_cat(sprintf("  M2 score median: %.3f\n", median(m2_score)))
    flush_cat(sprintf("  M1 score median: %.3f\n", median(m1_score)))
    flush_cat(sprintf("  Delta (M2-M1) median: %.3f, MAD: %.3f\n", median(delta), mad_delta))
    flush_cat(sprintf("  极化阈值: ±%.3f\n", threshold))

    polarization <- ifelse(delta > threshold, "M2_TAM",
                    ifelse(delta < -threshold, "M1_TAM", "Macrophage/Monocyte"))
    seu$cell_type_fine[mac_cells] <- polarization

    flush_cat(sprintf("  M2_TAM: %d (%.1f%%)\n",
        sum(polarization == "M2_TAM"), 100 * mean(polarization == "M2_TAM")))
    flush_cat(sprintf("  M1_TAM: %d (%.1f%%)\n",
        sum(polarization == "M1_TAM"), 100 * mean(polarization == "M1_TAM")))
    flush_cat(sprintf("  未极化 (Macrophage/Monocyte): %d (%.1f%%)\n",
        sum(polarization == "Macrophage/Monocyte"), 100 * mean(polarization == "Macrophage/Monocyte")))

    # 极化分布图
    delta_df <- data.frame(Delta = delta, Polarization = polarization)
    p_pol <- ggplot(delta_df, aes(x = Delta, fill = Polarization)) +
      geom_histogram(bins = 100, alpha = 0.7) +
      geom_vline(xintercept = c(-threshold, threshold), linetype = "dashed", color = "red") +
      scale_fill_manual(values = c("M2_TAM" = "#BE0E23", "M1_TAM" = "#073E7F",
                                    "Macrophage/Monocyte" = "#B0B0B0")) +
      labs(title = "Macrophage Polarization (M2 - M1 Module Score)",
           subtitle = sprintf("Threshold = ±%.3f (0.3 × MAD)", threshold),
           x = "M2 - M1 Score Difference", y = "Count") +
      theme_classic()
    ggsave(file.path(ANN_DIR, "polarization_distribution.pdf"), p_pol, width = 8, height = 5)
  }
}

# --- 4b. T 细胞亚型 ---
flush_cat("\n--- T 细胞亚型 (AddModuleScore) ---\n")

t_cells <- which(seu$cell_type_major == "T cell")
if (length(t_cells) > 0) {
  cd8_genes <- intersect(c("CD3D", "CD8A", "CD8B", "GZMB", "PRF1", "GZMK"), rownames(seu))
  cd4_genes <- intersect(c("IL7R", "CCR7", "TCF7", "LEF1", "CD3D"), rownames(seu))
  treg_genes <- intersect(c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2"), rownames(seu))

  flush_cat(sprintf("  CD8 markers: %s\n", paste(cd8_genes, collapse = ", ")))
  flush_cat(sprintf("  CD4 markers: %s\n", paste(cd4_genes, collapse = ", ")))
  flush_cat(sprintf("  Treg markers: %s\n", paste(treg_genes, collapse = ", ")))

  if (length(cd8_genes) >= 2 && length(cd4_genes) >= 2 && length(treg_genes) >= 2) {
    seu <- AddModuleScore(seu, features = list(cd8_genes), name = "CD8Score", nbin = 24)
    seu <- AddModuleScore(seu, features = list(cd4_genes), name = "CD4Score", nbin = 24)
    seu <- AddModuleScore(seu, features = list(treg_genes), name = "TregScore", nbin = 24)

    cd8_s <- seu$CD8Score1[t_cells]
    cd4_s <- seu$CD4Score1[t_cells]
    treg_s <- seu$TregScore1[t_cells]

    score_mat <- cbind(CD8_T = cd8_s, CD4_T = cd4_s, Treg = treg_s)
    max_score <- apply(score_mat, 1, max)
    best_subtype <- colnames(score_mat)[apply(score_mat, 1, which.max)]

    # 底部 15% 标记为未确定
    score_threshold <- quantile(max_score, 0.15)
    t_subtype <- ifelse(max_score < score_threshold, "T_cell", best_subtype)

    seu$cell_type_fine[t_cells] <- t_subtype

    flush_cat(sprintf("  Score threshold (15th pctl): %.3f\n", score_threshold))
    flush_cat("  T 细胞亚型:\n")
    print(sort(table(t_subtype), decreasing = TRUE))
  }
}

# =============================================================================
# 5. 统计 + QC
# =============================================================================
flush_cat("\n=== 最终注释统计 ===\n")
ct_stats <- sort(table(seu$cell_type_fine), decreasing = TRUE)
print(ct_stats)

if ("M2_TAM" %in% names(ct_stats)) {
  flush_cat(sprintf("\n  M2_TAM: %d → %s\n", ct_stats["M2_TAM"],
    ifelse(ct_stats["M2_TAM"] > 5000, "OK", "WARNING: <5000, may need threshold adjustment")))
}

# =============================================================================
# 6. 可视化 + 保存
# =============================================================================
flush_cat("\n=== 保存 ===\n")

p_fine <- DimPlot(seu, group.by = "cell_type_fine", label = TRUE, repel = TRUE,
                  label.size = 3, pt.size = 0.1) +
  ggtitle("Cell Type Annotation (v2 - ModuleScore)") + theme_bw()

p_ds <- DimPlot(seu, group.by = "dataset", pt.size = 0.1) +
  ggtitle("Dataset") + theme_bw()

ggsave(file.path(ANN_DIR, "UMAP_celltype_v2.pdf"), p_fine, width = 12, height = 9)
ggsave(file.path(ANN_DIR, "annotation_overview_v2.pdf"),
       (p_fine | p_ds), width = 22, height = 9)

# M1/M2 marker 验证
if ("M2_TAM" %in% unique(seu$cell_type_fine)) {
  tam_types <- intersect(c("M2_TAM", "M1_TAM", "Macrophage/Monocyte"), unique(seu$cell_type_fine))
  vln_genes <- intersect(c("CD163", "MRC1", "TNF", "IL1B", "GPNMB"), rownames(seu))
  if (length(tam_types) >= 2 && length(vln_genes) >= 3) {
    tam_cells_all <- colnames(seu)[seu$cell_type_fine %in% tam_types]
    seu_tam_sub <- subset(seu, cells = tam_cells_all)
    p_vln <- VlnPlot(seu_tam_sub, features = vln_genes, group.by = "cell_type_fine",
                     pt.size = 0, ncol = length(vln_genes)) +
      plot_annotation(title = "M1/M2 Marker Validation")
    ggsave(file.path(ANN_DIR, "M1M2_marker_validation.pdf"), p_vln, width = 14, height = 5)
  }
}

seu$cell_type <- seu$cell_type_fine
out_file <- file.path(PROC_DIR, "HCC_annotated_v2.rds")
saveRDS(seu, out_file)
flush_cat(sprintf("保存: %s (%.1f MB)\n", out_file, file.info(out_file)$size / 1024^2))
flush_cat(sprintf("时间: %s\n", Sys.time()))

sink(type = "message")
sink(type = "output")
close(log_con)
cat("日志:", LOG_FILE, "\n")
