# =============================================================================
# R3_fix_validation_gsea.R — 验证集 GSEA 全基因 rank 重跑（与训练集 R1 同口径）
# 修复: validation_deg_gsea.R 用预筛 DEG 做 rank（同 B1 问题）
# 输入: 05_sc_validation/input/processed_annotated/*.rds (6套)
# 输出: 04_sc_functional_analysis/output/rerun_20260901/validation_gsea_fullrank/
# =============================================================================
options(future.globals.maxSize = 60 * 1024^3)
flush_cat <- function(...) { cat(...); flush.console() }
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(fgsea); library(msigdbr); library(data.table)
})

ROOT    <- "."
VALIDIR <- file.path(ROOT, "05_sc_validation/input/processed_annotated")
OUTDIR  <- file.path(ROOT, "04_sc_functional_analysis/output/rerun_20260901/validation_gsea_fullrank")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

LOG <- file.path(OUTDIR, "validation_rerun.log")
log_con <- file(LOG, open = "wt")
sink(log_con, type = "output", split = TRUE); sink(log_con, type = "message")

set.seed(42)
t0 <- Sys.time()
flush_cat("=== R3. 验证集 GSEA 全基因 rank:", format(t0), "===\n\n")

hallmark <- msigdbr::msigdbr(collection = "H", species = "Homo sapiens")
pathways_H <- split(hallmark$gene_symbol, hallmark$gs_name)

files <- list.files(VALIDIR, pattern = "_annotated\\.rds$", full.names = TRUE)
flush_cat(sprintf("验证集: %d 套\n", length(files)))

all_gsea <- list()
key_pathways <- c("HALLMARK_HYPOXIA","HALLMARK_GLYCOLYSIS","HALLMARK_CHOLESTEROL_HOMEOSTASIS",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INTERFERON_ALPHA_RESPONSE",
                  "HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_INFLAMMATORY_RESPONSE")

for (f in files) {
  ds <- gsub("_annotated\\.rds$", "", basename(f))
  flush_cat(sprintf("\n== %s ==\n", ds))
  seu <- readRDS(f)

  # TAM 识别（M1/M2_TAM 或 Myeloid cell）
  ct_col <- if ("cell_type_fine" %in% colnames(seu@meta.data)) "cell_type_fine" else "cell_type"
  cts <- unique(as.character(seu@meta.data[[ct_col]]))
  tam_labels <- grep("TAM$|^Macrophage|^Myeloid", cts, value = TRUE)
  # 只要 TAM/M2/M1（不包含 Macrophage/Monocyte 粗类——验证集没有此标签）
  tam_labels <- intersect(cts, c("M1_TAM","M2_TAM","Myeloid cell","Macrophage"))
  flush_cat(sprintf("  TAM labels: %s\n", paste(tam_labels, collapse = ", ")))

  tam_cells <- colnames(seu)[seu@meta.data[[ct_col]] %in% tam_labels]
  flush_cat(sprintf("  TAM cells: %d\n", length(tam_cells)))
  if (length(tam_cells) < 500) { flush_cat("  跳过（TAM太少）\n"); next }

  seu_tam <- subset(seu, cells = tam_cells)

  # GPNMB high vs low: TAM 内 GPNMB>0 中位数
  g <- FetchData(seu_tam, vars = "GPNMB")$GPNMB
  if (!any(g > 0)) { flush_cat("  跳过（GPNMB 无表达）\n"); next }
  cut <- median(g[g > 0])
  grp <- ifelse(g >= cut, "high", "low")
  flush_cat(sprintf("  cutoff=%.3f → high=%d low=%d\n", cut, sum(grp=="high"), sum(grp=="low")))

  Idents(seu_tam) <- factor(grp)
  flush_cat("  FindMarkers 全基因...\n")
  deg <- FindMarkers(seu_tam, ident.1 = "high", ident.2 = "low",
                     test.use = "wilcox", min.pct = 0, logfc.threshold = 0, verbose = FALSE)
  deg$gene <- rownames(deg)
  fwrite(deg, file.path(OUTDIR, paste0(ds, "_TAM_DEG_full.csv")))

  ranks <- sort(setNames(deg$avg_log2FC, deg$gene), decreasing = TRUE)
  ranks <- ranks[is.finite(ranks)]

  gsea <- as.data.frame(fgsea(pathways = pathways_H, stats = ranks, minSize = 10, maxSize = 500))
  gsea$leadingEdge <- sapply(gsea$leadingEdge, function(x) paste(x, collapse = ";"))
  gsea$dataset <- ds
  all_gsea[[ds]] <- gsea
  flush_cat(sprintf("  GSEA: %d 通路, padj<0.05: %d\n", nrow(gsea), sum(gsea$padj < 0.05)))
  for (kp in key_pathways) {
    hit <- gsea[gsea$pathway == kp, ]
    if (nrow(hit) == 1) flush_cat(sprintf("    %-38s NES=%+.2f padj=%.3g\n", kp, hit$NES, hit$padj))
  }
  rm(seu, seu_tam); gc()
}

gsea_all <- rbindlist(all_gsea)
fwrite(gsea_all, file.path(OUTDIR, "validation_GSEA_fullrank_all.csv"))

# 汇总: 关键通路在 6 套数据集的方向一致性
flush_cat("\n\n=== 关键通路跨数据集一致性汇总 ===\n")
ds_names <- names(all_gsea)
flush_cat(sprintf("%-38s %s\n", "pathway", paste(sprintf("%9s", substr(ds_names,1,9)), collapse=" ")))
# 训练集数字（来自 R1 全基因重跑）
train_ref <- c(HALLMARK_HYPOXIA=2.84, HALLMARK_GLYCOLYSIS=2.42, HALLMARK_CHOLESTEROL_HOMEOSTASIS=1.86,
               HALLMARK_INTERFERON_GAMMA_RESPONSE=-2.87, HALLMARK_E2F_TARGETS=-3.56,
               HALLMARK_G2M_CHECKPOINT=-3.31, HALLMARK_INFLAMMATORY_RESPONSE=-1.93,
               HALLMARK_INTERFERON_ALPHA_RESPONSE=-2.36)
for (kp in key_pathways) {
  vals <- NULL
  for (ds in ds_names) {
    hit <- all_gsea[[ds]][all_gsea[[ds]]$pathway == kp, ]
    vals <- c(vals, if (nrow(hit) == 1) sprintf("%+.2f", hit$NES) else "     NA")
  }
  flush_cat(sprintf("%-38s %s\n", kp, paste(sprintf("%9s", vals), collapse=" ")))
}

t1 <- Sys.time()
flush_cat(sprintf("\n=== 完成: %s (耗时 %.1f min) ===\n", format(t1), as.numeric(difftime(t1, t0, units = "mins"))))
sink(type = "message"); sink(type = "output"); close(log_con)
`%||%` <- function(a, b) if (is.null(a)) b else a
