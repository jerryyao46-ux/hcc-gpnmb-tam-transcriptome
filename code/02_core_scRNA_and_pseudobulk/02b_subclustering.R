# =============================================================================
# 脚本：亚群精细聚类 — Macrophage & T cell re-cluster
# 方法：提取子集 → 重新 PCA/UMAP/聚类 → marker 基因注释亚型
# 输入：GPNMB校正/data/processed/HCC_annotated_v2.rds
# 输出：GPNMB校正/data/processed/HCC_annotated_v2.rds (更新 cell_type_fine)
# =============================================================================

options(future.globals.maxSize = 8 * 1024^3)
flush_cat <- function(...) { cat(...); flush.console() }

suppressPackageStartupMessages({
  library(Seurat)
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
SUB_DIR  <- file.path(BASE_DIR, "results", "subclustering")
LOG_DIR  <- file.path(BASE_DIR, "logs")
for (d in c(PROC_DIR, SUB_DIR, LOG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

LOG_FILE <- file.path(LOG_DIR, "02b_subclustering.log")
log_con <- file(LOG_FILE, open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

set.seed(42)
flush_cat(sprintf("时间: %s\n", Sys.time()))

# =============================================================================
# 1. 加载
# =============================================================================
flush_cat("=== 加载注释后对象 ===\n")
seu <- readRDS(file.path(PROC_DIR, "HCC_annotated_v2.rds"))
flush_cat(sprintf("  %d cells\n", ncol(seu)))
flush_cat("  当前 cell_type_major:\n")
print(sort(table(seu$cell_type_major), decreasing = TRUE))

# =============================================================================
# 2. Macrophage/Monocyte 亚群聚类
# =============================================================================
flush_cat("\n=== Macrophage/Monocyte 亚群聚类 ===\n")

mac_types <- c("Macrophage/Monocyte", "M1_TAM", "M2_TAM")
mac_cells <- colnames(seu)[seu$cell_type_major %in% mac_types |
                           seu$cell_type_fine %in% mac_types]
flush_cat(sprintf("  Macrophage 细胞: %d\n", length(mac_cells)))

if (length(mac_cells) >= 200) {
  seu_mac <- subset(seu, cells = mac_cells)

  flush_cat("  重新 NormalizeData + FindVariableFeatures...\n")
  DefaultAssay(seu_mac) <- "RNA"
  seu_mac <- NormalizeData(seu_mac, normalization.method = "LogNormalize",
                           scale.factor = 10000, verbose = FALSE)
  seu_mac <- FindVariableFeatures(seu_mac, selection.method = "vst",
                                  nfeatures = 2000, verbose = FALSE)

  flush_cat("  ScaleData...\n")
  seu_mac <- ScaleData(seu_mac, features = VariableFeatures(seu_mac),
                       vars.to.regress = c("percent.mt", "nCount_RNA"),
                       verbose = FALSE)

  flush_cat("  RunPCA...\n")
  seu_mac <- RunPCA(seu_mac, npcs = 30, verbose = FALSE)

  # Auto PC selection
  stdevs <- Stdev(seu_mac, reduction = "pca")
  if (length(stdevs) > 0) {
    pc_elbow <- which(stdevs < 0.1 * stdevs[1])[1]
    if (is.na(pc_elbow)) pc_elbow <- 20
    n_pcs_mac <- max(min(pc_elbow, 20), 10)
  } else {
    n_pcs_mac <- 15
  }
  flush_cat(sprintf("  使用 dims = 1:%d\n", n_pcs_mac))

  flush_cat("  FindNeighbors + FindClusters...\n")
  seu_mac <- FindNeighbors(seu_mac, dims = 1:n_pcs_mac, verbose = FALSE)

  # 多分辨率
  for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
    seu_mac <- FindClusters(seu_mac, resolution = res, verbose = FALSE)
    n_cl <- length(unique(seu_mac@meta.data[[paste0("RNA_snn_res.", res)]]))
    flush_cat(sprintf("    res %.1f: %d clusters\n", res, n_cl))
  }

  # 选分辨率: 巨噬细胞通常 3-8 个亚型
  MAC_RES <- 0.4
  Idents(seu_mac) <- paste0("RNA_snn_res.", MAC_RES)
  flush_cat(sprintf("  选择 res=%.1f → %d clusters\n", MAC_RES,
      length(unique(Idents(seu_mac)))))

  flush_cat("  RunUMAP...\n")
  seu_mac <- RunUMAP(seu_mac, dims = 1:n_pcs_mac, verbose = FALSE)

  # --- Marker 基因验证 ---
  flush_cat("\n  --- Marker 基因表达 (per cluster) ---\n")
  mac_markers_to_check <- c(
    # M2-like / immunosuppressive
    "CD163", "MRC1", "MS4A4A", "CCL18",
    # M1-like / inflammatory
    "TNF", "IL1B", "CXCL9", "CXCL10",
    # TAM / functional
    "GPNMB", "MARCO", "SPP1", "C1QA", "FABP5",
    # TREM2+ / lipid-associated
    "TREM2", "APOE", "FABP4", "LGALS3",
    # FOLR2+ / tissue-resident
    "FOLR2", "LYVE1", "TIMD4", "VSIG4",
    # Monocyte
    "S100A8", "S100A9", "FCN1",
    # DC-like
    "HLA-DRA", "ITGAX", "CLEC9A"
  )
  markers_present <- intersect(mac_markers_to_check, rownames(seu_mac))
  flush_cat(sprintf("  检测 %d 个 marker 基因\n", length(markers_present)))

  if (length(markers_present) >= 5) {
    avg_expr <- AverageExpression(seu_mac, features = markers_present,
                                   assays = "RNA", slot = "data")$RNA
    flush_cat("  各 cluster 平均表达:\n")
    print(round(avg_expr, 3))
  }

  # --- 亚型注释规则 ---
  flush_cat("\n  --- 亚型注释 ---\n")

  # 计算 cluster 级别的 M2/M1 score
  m2_genes_mac <- intersect(c("CD163", "MRC1", "CCL18", "MS4A4A"), rownames(seu_mac))
  m1_genes_mac <- intersect(c("TNF", "IL1B", "CXCL9", "CXCL10"), rownames(seu_mac))

  mac_clusters <- sort(unique(as.character(Idents(seu_mac))))
  cluster_annotation <- setNames(rep("Macrophage_other", length(mac_clusters)),
                                  mac_clusters)

  if (length(m2_genes_mac) >= 2 && length(m1_genes_mac) >= 2 && length(markers_present) >= 5) {
    for (cl in mac_clusters) {
      cl_cells <- WhichCells(seu_mac, idents = cl)
      m2_avg <- mean(Matrix::rowMeans(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")[m2_genes_mac, ]))
      m1_avg <- mean(Matrix::rowMeans(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")[m1_genes_mac, ]))

      # S100A8/S100A9: monocyte marker
      mono_genes <- intersect(c("S100A8", "S100A9", "FCN1"), rownames(seu_mac))
      mono_avg <- if (length(mono_genes) >= 2) {
        mean(Matrix::rowMeans(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")[mono_genes, ]))
      } else 0

      # C1QA + VSIG4/CD5L/MARCO: tissue-resident Kupffer
      kupffer_genes <- intersect(c("VSIG4", "CD5L", "MARCO", "TIMD4", "C1QA"), rownames(seu_mac))
      kupffer_avg <- if (length(kupffer_genes) >= 2) {
        mean(Matrix::rowMeans(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")[kupffer_genes, ]))
      } else if ("C1QA" %in% rownames(seu_mac)) {
        mean(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")["C1QA", ])
      } else 0

      # GPNMB
      gpnmb <- if ("GPNMB" %in% rownames(seu_mac)) {
        mean(GetAssayData(seu_mac[, cl_cells], assay = "RNA", layer = "data")["GPNMB", ])
      } else 0

      # 分类逻辑
      subtype <- "Macrophage_other"
      if (mono_avg > 0.5 && mono_avg > m2_avg && mono_avg > m1_avg) {
        subtype <- "Monocyte"
      } else if (kupffer_avg > 0.5 && kupffer_avg > m2_avg) {
        subtype <- "Kupffer_like"
      } else if (m2_avg > m1_avg * 1.2 && m2_avg > 0.1) {
        subtype <- "M2_TAM"
      } else if (m1_avg > m2_avg * 1.2 && m1_avg > 0.1) {
        subtype <- "M1_TAM"
      }

      cluster_annotation[cl] <- subtype
      flush_cat(sprintf("    Cluster %s (%d cells): M2=%.3f M1=%.3f Mono=%.3f Kupffer=%.3f GPNMB=%.3f → %s\n",
          cl, length(cl_cells), m2_avg, m1_avg, mono_avg, kupffer_avg, gpnmb, subtype))
    }
  }

  # 写回亚型（直接修改 meta.data 避免 Seurat v5 赋值检查）
  mac_fine <- setNames(cluster_annotation[as.character(Idents(seu_mac))], colnames(seu_mac))
  meta <- seu@meta.data
  common_mac <- intersect(names(mac_fine), rownames(meta))
  meta[common_mac, "cell_type_fine"] <- mac_fine[common_mac]
  seu@meta.data <- meta

  flush_cat("\n  Macrophage 亚型统计:\n")
  print(sort(table(mac_fine), decreasing = TRUE))

  # UMAP 可视化
  p_mac_umap <- DimPlot(seu_mac, group.by = paste0("RNA_snn_res.", MAC_RES),
                        label = TRUE, repel = TRUE, pt.size = 0.5) +
    ggtitle(sprintf("Macrophage Sub-clusters (res=%.1f)", MAC_RES)) + theme_bw()

  # 亚型 UMAP
  seu_mac@meta.data$mac_subtype <- cluster_annotation[as.character(Idents(seu_mac))]
  p_mac_sub <- DimPlot(seu_mac, group.by = "mac_subtype", label = TRUE, repel = TRUE,
                       pt.size = 0.5) +
    ggtitle("Macrophage Sub-types") + theme_bw()

  ggsave(file.path(SUB_DIR, "macrophage_umap_clusters.pdf"), p_mac_umap, width = 10, height = 8)
  ggsave(file.path(SUB_DIR, "macrophage_umap_subtypes.pdf"), p_mac_sub, width = 10, height = 8)

  # Marker violin plot
  vln_genes_mac <- intersect(c("CD163", "MRC1", "TNF", "IL1B", "GPNMB", "SPP1", "S100A8", "VSIG4", "C1QA"),
                              rownames(seu_mac))
  if (length(vln_genes_mac) >= 3) {
    p_vln_mac <- VlnPlot(seu_mac, features = vln_genes_mac, group.by = "mac_subtype",
                         pt.size = 0, ncol = ceiling(length(vln_genes_mac) / 2)) +
      plot_annotation(title = "Macrophage Sub-type Markers")
    ggsave(file.path(SUB_DIR, "macrophage_marker_violin.pdf"), p_vln_mac,
           width = 4 * ceiling(length(vln_genes_mac) / 2), height = 8)
  }

  rm(seu_mac); gc()
}

# =============================================================================
# 3. T cell 亚群聚类
# =============================================================================
flush_cat("\n=== T cell 亚群聚类 ===\n")

t_types <- c("T cell")
t_cells <- colnames(seu)[seu$cell_type_major %in% t_types]
flush_cat(sprintf("  T cell 细胞: %d\n", length(t_cells)))

if (length(t_cells) >= 200) {
  seu_t <- subset(seu, cells = t_cells)

  flush_cat("  重新 NormalizeData + FindVariableFeatures...\n")
  DefaultAssay(seu_t) <- "RNA"
  seu_t <- NormalizeData(seu_t, normalization.method = "LogNormalize",
                         scale.factor = 10000, verbose = FALSE)
  seu_t <- FindVariableFeatures(seu_t, selection.method = "vst",
                                nfeatures = 2000, verbose = FALSE)

  flush_cat("  ScaleData...\n")
  seu_t <- ScaleData(seu_t, features = VariableFeatures(seu_t),
                     vars.to.regress = c("percent.mt", "nCount_RNA"),
                     verbose = FALSE)

  flush_cat("  RunPCA...\n")
  seu_t <- RunPCA(seu_t, npcs = 30, verbose = FALSE)

  stdevs_t <- Stdev(seu_t, reduction = "pca")
  if (length(stdevs_t) > 0) {
    pc_elbow_t <- which(stdevs_t < 0.1 * stdevs_t[1])[1]
    if (is.na(pc_elbow_t)) pc_elbow_t <- 20
    n_pcs_t <- max(min(pc_elbow_t, 20), 10)
  } else {
    n_pcs_t <- 15
  }
  flush_cat(sprintf("  使用 dims = 1:%d\n", n_pcs_t))

  flush_cat("  FindNeighbors + FindClusters...\n")
  seu_t <- FindNeighbors(seu_t, dims = 1:n_pcs_t, verbose = FALSE)

  for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
    seu_t <- FindClusters(seu_t, resolution = res, verbose = FALSE)
    n_cl <- length(unique(seu_t@meta.data[[paste0("RNA_snn_res.", res)]]))
    flush_cat(sprintf("    res %.1f: %d clusters\n", res, n_cl))
  }

  T_RES <- 0.4
  Idents(seu_t) <- paste0("RNA_snn_res.", T_RES)
  flush_cat(sprintf("  选择 res=%.1f → %d clusters\n", T_RES,
      length(unique(Idents(seu_t)))))

  flush_cat("  RunUMAP...\n")
  seu_t <- RunUMAP(seu_t, dims = 1:n_pcs_t, verbose = FALSE)

  # --- Marker 基因验证 ---
  flush_cat("\n  --- T cell marker 表达 (per cluster) ---\n")
  t_markers <- c(
    # CD8
    "CD3D", "CD3E", "CD8A", "CD8B", "GZMB", "PRF1", "GZMK",
    # CD4
    "IL7R", "CCR7", "TCF7", "LEF1",
    # Treg
    "FOXP3", "IL2RA", "CTLA4", "TIGIT",
    # NK
    "KLRF1", "KLRD1", "NCR1", "FCGR3A", "GNLY",
    # Exhaustion
    "PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4",
    # Proliferation
    "MKI67", "TOP2A"
  )
  markers_present_t <- intersect(t_markers, rownames(seu_t))

  if (length(markers_present_t) >= 5) {
    avg_expr_t <- AverageExpression(seu_t, features = markers_present_t,
                                     assays = "RNA", slot = "data")$RNA
    flush_cat("  各 cluster 平均表达:\n")
    print(round(avg_expr_t, 3))
  }

  # --- 亚型注释 ---
  flush_cat("\n  --- T cell 亚型注释 ---\n")

  cd8_genes_t <- intersect(c("CD3D", "CD8A", "CD8B", "GZMB", "PRF1"), rownames(seu_t))
  cd4_genes_t <- intersect(c("IL7R", "CCR7", "TCF7"), rownames(seu_t))
  treg_genes_t <- intersect(c("FOXP3", "IL2RA", "CTLA4"), rownames(seu_t))
  nk_genes_t <- intersect(c("KLRF1", "KLRD1", "FCGR3A", "NCR1"), rownames(seu_t))
  exhaust_genes_t <- intersect(c("PDCD1", "LAG3", "HAVCR2"), rownames(seu_t))

  t_clusters <- sort(unique(as.character(Idents(seu_t))))
  t_annotation <- setNames(rep("T_cell", length(t_clusters)), t_clusters)

  if (length(cd8_genes_t) >= 2 && length(cd4_genes_t) >= 2 &&
      length(treg_genes_t) >= 2 && length(nk_genes_t) >= 2) {

    for (cl in t_clusters) {
      cl_cells <- WhichCells(seu_t, idents = cl)
      dat <- GetAssayData(seu_t[, cl_cells], assay = "RNA", layer = "data")

      cd8_avg  <- mean(Matrix::rowMeans(dat[cd8_genes_t, ]))
      cd4_avg  <- mean(Matrix::rowMeans(dat[cd4_genes_t, ]))
      treg_avg <- mean(Matrix::rowMeans(dat[treg_genes_t, ]))
      nk_avg   <- mean(Matrix::rowMeans(dat[nk_genes_t, ]))
      exh_avg  <- if (length(exhaust_genes_t) >= 2) mean(Matrix::rowMeans(dat[exhaust_genes_t, ])) else 0

      scores <- c(CD8_T = cd8_avg, CD4_T = cd4_avg, Treg = treg_avg, NK_like = nk_avg)
      best <- names(which.max(scores))

      subtype <- best

      # 附加修饰
      if (best == "CD8_T" && exh_avg > 0.2) {
        subtype <- "CD8_T_exhausted"
      } else if (best == "CD4_T" && treg_avg > 0.1) {
        subtype <- "CD4_T"
      }

      t_annotation[cl] <- subtype
      flush_cat(sprintf("    Cluster %s (%d cells): CD8=%.3f CD4=%.3f Treg=%.3f NK=%.3f Exh=%.3f → %s\n",
          cl, length(cl_cells), cd8_avg, cd4_avg, treg_avg, nk_avg, exh_avg, subtype))
    }
  }

  # 写回
  t_fine <- setNames(t_annotation[as.character(Idents(seu_t))], colnames(seu_t))
  meta <- seu@meta.data
  common_t <- intersect(names(t_fine), rownames(meta))
  meta[common_t, "cell_type_fine"] <- t_fine[common_t]
  seu@meta.data <- meta

  flush_cat("\n  T cell 亚型统计:\n")
  print(sort(table(t_fine), decreasing = TRUE))

  # UMAP
  seu_t@meta.data$t_subtype <- t_annotation[as.character(Idents(seu_t))]
  p_t_umap <- DimPlot(seu_t, group.by = paste0("RNA_snn_res.", T_RES),
                      label = TRUE, repel = TRUE, pt.size = 0.3) +
    ggtitle(sprintf("T cell Sub-clusters (res=%.1f)", T_RES)) + theme_bw()
  p_t_sub <- DimPlot(seu_t, group.by = "t_subtype", label = TRUE, repel = TRUE,
                     pt.size = 0.3) +
    ggtitle("T cell Sub-types") + theme_bw()

  ggsave(file.path(SUB_DIR, "tcell_umap_clusters.pdf"), p_t_umap, width = 10, height = 8)
  ggsave(file.path(SUB_DIR, "tcell_umap_subtypes.pdf"), p_t_sub, width = 10, height = 8)

  rm(seu_t); gc()
}

# =============================================================================
# 4. 更新 NK cell 细分（从 T cell 中区分）
# =============================================================================
flush_cat("\n=== NK cell 确认 ===\n")
nk_count <- sum(seu$cell_type_fine == "NK cell")
flush_cat(sprintf("  NK cell (from SingleR): %d\n", nk_count))
flush_cat("  (NK 细胞由第一层注释保留，不需要 re-cluster)\n")

# =============================================================================
# 5. 最终统计 + 保存
# =============================================================================
flush_cat("\n=== 最终 cell_type_fine 统计 ===\n")
ct_final <- sort(table(seu$cell_type_fine), decreasing = TRUE)
print(ct_final)
flush_cat(sprintf("\n  总计: %d cells, %d 亚型\n", length(ct_final), sum(ct_final)))

# 检查 M2_TAM 数量
m2_total <- sum(grepl("M2_TAM", seu$cell_type_fine))
flush_cat(sprintf("  M2_TAM 总计: %d → %s\n", m2_total,
    ifelse(m2_total > 3000, "OK", "WARNING: low")))

# 检查 GPNMB+ M2
m2_gpnmb <- sum(seu$cell_type_fine == "M2_TAM_GPNMB")
flush_cat(sprintf("  M2_TAM_GPNMB: %d\n", m2_gpnmb))

# 全局 UMAP with new fine annotations
p_final <- DimPlot(seu, group.by = "cell_type_fine", label = TRUE, repel = TRUE,
                   label.size = 3, pt.size = 0.1) +
  ggtitle("Cell Type Fine Annotation (with Sub-clustering)") + theme_bw()
ggsave(file.path(SUB_DIR, "UMAP_fine_annotation.pdf"), p_final, width = 14, height = 10)

out_file <- file.path(PROC_DIR, "HCC_annotated_v2.rds")
saveRDS(seu, out_file)
flush_cat(sprintf("\n保存: %s (%.1f MB)\n", out_file, file.info(out_file)$size / 1024^2))
flush_cat(sprintf("时间: %s\n", Sys.time()))

sink(type = "message")
sink(type = "output")
close(log_con)
cat("日志:", LOG_FILE, "\n")
