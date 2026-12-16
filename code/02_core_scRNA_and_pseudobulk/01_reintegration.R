# =============================================================================
# 脚本：重新整合 — 过滤 SmartSeq2 + Clustree 分辨率选择
# 方法：LogNormalize + Harmony(dataset) + 自动 PC + Clustree
# 输入：CD99/data/processed/HCC_after_QC.rds
# 输出：GPNMB校正/data/processed/HCC_integrated_v2.rds
# =============================================================================

options(future.globals.maxSize = 10 * 1024^3)

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(clustree)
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
INT_DIR  <- file.path(BASE_DIR, "results", "integration")
LOG_DIR  <- file.path(BASE_DIR, "logs")
for (d in c(PROC_DIR, INT_DIR, LOG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

set.seed(42)
cat(sprintf("=== 重新整合 (过滤SmartSeq2 + Clustree) ===\n"))
cat(sprintf("BASE_DIR: %s\n", BASE_DIR))
cat(sprintf("时间: %s\n\n", Sys.time()))

# =============================================================================
# 1. 加载 QC 后数据
# =============================================================================
cat("=== 加载 QC 后数据 ===\n")
QC_FILE <- file.path(dirname(BASE_DIR), "CD99", "data", "processed", "HCC_after_QC.rds")
cat(sprintf("读取: %s\n", QC_FILE))
qc_list <- readRDS(QC_FILE)

for (ds in names(qc_list)) {
  cat(sprintf("  %s: %d cells\n", ds, ncol(qc_list[[ds]])))
}

# =============================================================================
# 2. 核糖体 + 血红蛋白基因过滤
# =============================================================================
cat("\n=== 核糖体/血红蛋白基因过滤 ===\n")

for (ds in names(qc_list)) {
  seu <- qc_list[[ds]]
  n_before <- ncol(seu)
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RPS|^RPL")
  seu[["percent.hb"]] <- PercentageFeatureSet(seu, pattern = "^HB[ABDEFGZ]|^HBM")
  seu <- subset(seu, subset = percent.rb < 50 & percent.hb < 5)
  cat(sprintf("  %s: %d -> %d cells\n", ds, n_before, ncol(seu)))
  qc_list[[ds]] <- seu
}

# =============================================================================
# 3. 过滤 SmartSeq2 细胞 (GSE140228)
# =============================================================================
cat("\n=== 过滤 SmartSeq2 ===\n")

if ("GSE140228" %in% names(qc_list)) {
  seu_140228 <- qc_list[["GSE140228"]]
  if ("platform" %in% colnames(seu_140228@meta.data)) {
    n_before <- ncol(seu_140228)
    seu_140228 <- subset(seu_140228, subset = platform == "Droplet")
    cat(sprintf("  GSE140228: %d -> %d cells (removed %d SmartSeq2)\n",
        n_before, ncol(seu_140228), n_before - ncol(seu_140228)))
    qc_list[["GSE140228"]] <- seu_140228
  } else {
    cat("  GSE140228: no platform column, keeping all\n")
  }
}

# 补充 platform 元数据
for (ds in names(qc_list)) {
  seu <- qc_list[[ds]]
  if (!"platform" %in% colnames(seu@meta.data)) {
    seu$platform <- "10x"
    cat(sprintf("  %s: platform -> 10x\n", ds))
  }
  qc_list[[ds]] <- seu
}

# =============================================================================
# 4. 合并 + 标准化
# =============================================================================
cat("\n=== 合并数据集 ===\n")

seu_all <- merge(
  qc_list[[1]], y = qc_list[-1],
  add.cell.ids = names(qc_list), project = "HCC_GPNMB_v2"
)
rm(qc_list); gc()

cat(sprintf("合并后: %d cells, %d genes\n", ncol(seu_all), nrow(seu_all)))

seu_all <- JoinLayers(seu_all)

cat("NormalizeData...\n")
seu_all <- NormalizeData(seu_all, normalization.method = "LogNormalize",
                         scale.factor = 10000, verbose = FALSE)

cat("FindVariableFeatures (n=3000)...\n")
seu_all <- FindVariableFeatures(seu_all, selection.method = "vst",
                                nfeatures = 3000, verbose = FALSE)
hvg <- VariableFeatures(seu_all)
cat(sprintf("  %d variable features\n", length(hvg)))

cat("ScaleData (regress percent.mt + percent.rb + nCount_RNA)...\n")
seu_all <- ScaleData(seu_all,
                     features = hvg,
                     vars.to.regress = c("percent.mt", "percent.rb", "nCount_RNA"),
                     verbose = FALSE)

cat("RunPCA (npcs=50)...\n")
seu_all <- RunPCA(seu_all, npcs = 50, verbose = FALSE)

# =============================================================================
# 5. 自动 PC 选择
# =============================================================================
cat("\n=== 自动 PC 选择 ===\n")
stdevs <- Stdev(seu_all, reduction = "pca")
var_explained <- (stdevs^2) / sum(stdevs^2)
cum_var <- cumsum(var_explained)

# Elbow: 第一个 SD < PC1 * 0.1 的 PC
pc_cutoff <- which(stdevs < 0.1 * stdevs[1])[1]
if (is.na(pc_cutoff)) pc_cutoff <- 30

# 也找累积方差 > 90% 的点
pc_90 <- which(cum_var > 0.90)[1]
if (is.na(pc_90)) pc_90 <- 30

N_PCS <- min(pc_cutoff, pc_90, 40)
N_PCS <- max(N_PCS, 15)  # 下限保护

cat(sprintf("  PC1 SD=%.2f\n", stdevs[1]))
cat(sprintf("  Elbow cutoff (SD < 0.1*PC1): PC %d\n", pc_cutoff))
cat(sprintf("  90%% variance: PC %d\n", pc_90))
cat(sprintf("  Cumulative variance at PC%d: %.1f%%\n", N_PCS, 100 * cum_var[N_PCS]))
cat(sprintf("  → 使用 dims = 1:%d\n", N_PCS))

# 保存 elbow plot
pdf(file.path(INT_DIR, "elbow_plot_v2.pdf"), width = 8, height = 5)
print(ElbowPlot(seu_all, ndims = 50) +
  geom_vline(xintercept = N_PCS, color = "red", linetype = "dashed") +
  annotate("text", x = N_PCS + 1, y = max(stdevs) * 0.9,
           label = sprintf("PC%d (%.1f%% var)", N_PCS, 100 * cum_var[N_PCS]),
           color = "red", hjust = 0) +
  ggtitle("PCA Elbow (LogNormalize + Harmony)"))
dev.off()

# =============================================================================
# 6. Harmony 批次校正
# =============================================================================
cat("\n=== Harmony (dataset) ===\n")
cat(sprintf("  dataset: %s\n", paste(unique(seu_all$dataset), collapse = ", ")))

seu_all <- RunHarmony(seu_all,
                      group.by.vars = "dataset",
                      reduction.use = "pca", verbose = TRUE)
cat("Harmony 完成\n")

# =============================================================================
# 7. Doublet 检测 (scDblFinder)
# =============================================================================
cat("\n=== Doublet 检测 (scDblFinder) ===\n")

if (!requireNamespace("scDblFinder", quietly = TRUE)) {
  cat("安装 scDblFinder...\n")
  BiocManager::install("scDblFinder", ask = FALSE, update = FALSE)
}
suppressPackageStartupMessages({
  library(scDblFinder)
  library(SingleCellExperiment)
})

cat("构建 SCE 对象...\n")
counts_mat <- GetAssayData(seu_all, assay = "RNA", layer = "counts")
sce <- SingleCellExperiment(
  assays = list(counts = counts_mat),
  colData = DataFrame(seu_all@meta.data)
)
reducedDim(sce, "PCA") <- Embeddings(seu_all, "harmony")

cat("运行 scDblFinder (per dataset)...\n")
sce <- scDblFinder(sce, samples = "dataset", dbr = NULL)

dbl_table <- table(sce$scDblFinder.class)
cat(sprintf("  Singlet: %d | Doublet: %d (%.1f%%)\n",
    dbl_table["singlet"], dbl_table["doublet"],
    100 * dbl_table["doublet"] / ncol(sce)))
cat("  各数据集 doublet 分布:\n")
print(table(sce$dataset, sce$scDblFinder.class))

keep_cells <- colnames(sce)[sce$scDblFinder.class == "singlet"]
seu_all <- subset(seu_all, cells = keep_cells)
rm(sce, counts_mat); gc()
cat(sprintf("  Doublet 过滤后: %d cells\n", ncol(seu_all)))

# =============================================================================
# 8. UMAP + 多分辨率聚类 + Clustree
# =============================================================================
cat("\n=== UMAP + 多分辨率聚类 ===\n")

seu_all <- RunUMAP(seu_all, reduction = "harmony", dims = 1:N_PCS, verbose = FALSE)
cat("  UMAP 完成\n")

seu_all <- FindNeighbors(seu_all, reduction = "harmony", dims = 1:N_PCS, verbose = FALSE)

RESOLUTIONS <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
for (res in RESOLUTIONS) {
  seu_all <- FindClusters(seu_all, resolution = res, verbose = FALSE)
  n_clust <- length(unique(seu_all@meta.data[[paste0("RNA_snn_res.", res)]]))
  cat(sprintf("  res %.1f: %d clusters\n", res, n_clust))
}

# Clustree
cat("\n=== Clustree ===\n")
pdf(file.path(INT_DIR, "clustree_v2.pdf"), width = 14, height = 10)
print(clustree(seu_all, prefix = "RNA_snn_res."))
dev.off()
png(file.path(INT_DIR, "clustree_v2.png"), width = 14, height = 10, units = "in", res = 300)
print(clustree(seu_all, prefix = "RNA_snn_res."))
dev.off()
cat("  Saved clustree_v2.pdf/png\n")

# 选择分辨率
SELECTED_RES <- 0.3
cat(sprintf("\n  选择的分辨率: %.1f (%d clusters)\n", SELECTED_RES,
    length(unique(seu_all@meta.data[[paste0("RNA_snn_res.", SELECTED_RES)]]))))
Idents(seu_all) <- paste0("RNA_snn_res.", SELECTED_RES)

# =============================================================================
# 8. 可视化 + 保存
# =============================================================================
cat("\n=== 保存 ===\n")

dataset_colors <- c("GSE125449" = "#E74C3C", "GSE140228" = "#3498DB",
                    "GSE149614" = "#2ECC71", "GSE166635" = "#F39C12")

p_clust <- DimPlot(seu_all, group.by = "seurat_clusters", label = TRUE, repel = TRUE,
                   pt.size = 0.1) +
  ggtitle(sprintf("Clusters (res=%.1f, dims=1:%d)", SELECTED_RES, N_PCS)) + theme_bw()
p_ds <- DimPlot(seu_all, group.by = "dataset", cols = dataset_colors,
                pt.size = 0.1) +
  ggtitle("Dataset (Harmony: dataset)") + theme_bw()

ggsave(file.path(INT_DIR, "UMAP_clusters_v2.pdf"), p_clust, width = 10, height = 8)
ggsave(file.path(INT_DIR, "UMAP_dataset_v2.pdf"), p_ds, width = 10, height = 8)
ggsave(file.path(INT_DIR, "UMAP_overview_v2.pdf"),
       (p_clust | p_ds), width = 18, height = 8)

out_file <- file.path(PROC_DIR, "HCC_integrated_v2.rds")
saveRDS(seu_all, out_file)
cat(sprintf("保存: %s (%.0f MB)\n", out_file, file.info(out_file)$size / 1024^2))

cat(sprintf("\n=== 完成 ===\n"))
cat(sprintf("  细胞: %s | 基因: %d | 聚类: %d\n",
    format(ncol(seu_all), big.mark = ","), nrow(seu_all),
    length(unique(Idents(seu_all)))))
cat(sprintf("  SmartSeq2 已过滤 | Harmony: dataset only\n"))
cat(sprintf("  PCs: 1:%d (auto) | Resolution: %.1f\n", N_PCS, SELECTED_RES))
cat(sprintf("  时间: %s\n", Sys.time()))
cat("\n下一步: Rscript scripts/02_annotation.R\n")
