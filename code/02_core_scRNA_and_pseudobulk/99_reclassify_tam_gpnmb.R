# =============================================================================
# 99_reclassify_tam_gpnmb.R
# 合并 M1_TAM + M2_TAM → TAM, 按 GPNMB 表达量分为 GPNMB+TAM / GPNMB-TAM
# =============================================================================

options(future.globals.maxSize = 10 * 1024^3)
library(Seurat)
library(dplyr)

PROC_DIR <- "."
rds_file <- file.path(PROC_DIR, "HCC_annotated_v2.rds")

cat("Loading...\n")
seu <- readRDS(rds_file)
cat(sprintf("Loaded: %d cells\n", ncol(seu)))

cat("\nBefore reclassification:\n")
print(sort(table(seu$cell_type_fine), decreasing = TRUE))

# ---- Step 1: 找到 TAM 细胞 (M1_TAM + M2_TAM) ----
tam_cells <- colnames(seu)[seu$cell_type_fine %in% c("M1_TAM", "M2_TAM")]
cat(sprintf("\nTAM cells (M1+M2): %d\n", length(tam_cells)))

# ---- Step 2: 获取 GPNMB 表达值 ----
gpnmb_vals <- FetchData(seu, vars = "GPNMB", cells = tam_cells)$GPNMB
names(gpnmb_vals) <- tam_cells

cat(sprintf("  GPNMB range: [%.3f, %.3f]\n", min(gpnmb_vals), max(gpnmb_vals)))
cat(sprintf("  GPNMB > 0: %d (%.1f%%)\n",
            sum(gpnmb_vals > 0), 100 * mean(gpnmb_vals > 0)))

# ---- Step 3: 确定分割阈值 ----
# 方法: 只看 GPNMB>0 的细胞, 取中位数
gpnmb_pos <- gpnmb_vals[gpnmb_vals > 0]
cutoff <- median(gpnmb_pos)

cat(sprintf("\n  Cutoff (median of %d GPNMB>0 TAM cells): %.4f\n",
            length(gpnmb_pos), cutoff))

# ---- Step 4: 重新分类 ----
new_labels <- ifelse(gpnmb_vals >= cutoff, "GPNMB+TAM", "GPNMB-TAM")
names(new_labels) <- tam_cells

n_pos <- sum(new_labels == "GPNMB+TAM")
n_neg <- sum(new_labels == "GPNMB-TAM")
cat(sprintf("\n  GPNMB+TAM: %d (%.1f%%)\n", n_pos, 100 * n_pos / length(tam_cells)))
cat(sprintf("  GPNMB-TAM: %d (%.1f%%)\n", n_neg, 100 * n_neg / length(tam_cells)))

# 按 M1/M2 来源交叉统计
cat("\n  Cross-tab with original M1/M2:\n")
orig_label <- seu$cell_type_fine[tam_cells]
print(table(orig_label, new_labels))

# ---- Step 5: 更新 cell_type_fine ----
seu@meta.data$cell_type_fine_old <- seu$cell_type_fine  # 保留旧标签

# 使用 match 避免因子/名称索引问题
new_ct <- as.character(seu@meta.data$cell_type_fine)
names(new_ct) <- rownames(seu@meta.data)
tam_mask <- names(new_ct) %in% tam_cells
new_ct[tam_mask] <- new_labels[names(new_ct)[tam_mask]]
seu@meta.data$cell_type_fine <- factor(new_ct)

# 也更新 cell_type 如果存在
if ("cell_type" %in% colnames(seu@meta.data)) {
  new_ct2 <- as.character(seu@meta.data$cell_type)
  names(new_ct2) <- rownames(seu@meta.data)
  new_ct2[tam_mask] <- new_labels[names(new_ct2)[tam_mask]]
  seu@meta.data$cell_type <- factor(new_ct2)
}

cat("\nAfter reclassification:\n")
print(sort(table(seu$cell_type_fine), decreasing = TRUE))

# ---- Step 6: GPNMB 在两组中的分布验证 ----
cat("\nGPNMB distribution in new groups:\n")
gpnmb_all <- FetchData(seu, vars = c("GPNMB", "cell_type_fine"))
gpnmb_summary <- gpnmb_all %>%
  filter(cell_type_fine %in% c("GPNMB+TAM", "GPNMB-TAM")) %>%
  group_by(cell_type_fine) %>%
  summarise(
    n = n(),
    pct_expr = 100 * mean(GPNMB > 0),
    mean_all = mean(GPNMB),
    mean_expr = ifelse(sum(GPNMB > 0) > 0, mean(GPNMB[GPNMB > 0]), NA),
    median_all = median(GPNMB)
  )
print(gpnmb_summary)

# ---- Step 7: 保存 ----
saveRDS(seu, rds_file)
cat(sprintf("\nSaved: %.1f MB\n", file.info(rds_file)$size / 1024^2))
cat("Done.\n")
