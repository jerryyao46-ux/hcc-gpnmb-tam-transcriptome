# =============================================================================
# 05a_sc_umi_dilution.R
# Compute exact compartment cell shares, raw GPNMB UMI shares, and total mRNA
# UMI shares in:
#   (A) Full 113,936-cell discovery atlas (4 datasets, 15 cell types)
#   (B) Exact 16 primary HCC tumor specimens (37,840 cells from stats_myeloid_cell_selection.csv)
# Uses pure base R methods::slot() + Matrix (zero Seurat/SeuratObject deps).
# =============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)
library(Matrix)

root <- Sys.getenv("HCC_GPNMB_ROOT", unset = ".")
out_base <- file.path(root, "06_manuscript/返修_20261216_clean")
log_file <- file.path(out_base, "logs/05a_sc_umi_dilution.log")
log_con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

cat("=== 05a_sc_umi_dilution.R ===\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

rds_path <- file.path(root, "03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds")
obj <- readRDS(rds_path)

meta <- methods::slot(obj, "meta.data")
rna <- methods::slot(obj, "assays")[["RNA"]]
if ("layers" %in% names(attributes(rna))) {
  layers <- methods::slot(rna, "layers")
  counts <- layers[["counts"]]
  data_m <- layers[["data"]]
  rn <- attr(methods::slot(rna, "features"), "dimnames")[[1]]
  cn <- attr(methods::slot(rna, "cells"), "dimnames")[[1]]
  if (is.null(rownames(counts))) rownames(counts) <- rn
  if (is.null(colnames(counts))) colnames(counts) <- cn
  if (is.null(rownames(data_m))) rownames(data_m) <- rn
  if (is.null(colnames(data_m))) colnames(data_m) <- cn
} else {
  counts <- methods::slot(rna, "counts")
  data_m <- methods::slot(rna, "data")
}

# Align strictly to meta cell order
cell_ids <- rownames(meta)
counts <- counts[, cell_ids, drop = FALSE]
data_m <- data_m[, cell_ids, drop = FALSE]
stopifnot(ncol(counts) == 113936L, "GPNMB" %in% rownames(counts))
cat("Loaded HCC_annotated_v2.rds:", nrow(counts), "genes x", ncol(counts), "cells\n")

gpnmb_umi <- as.numeric(counts["GPNMB", ])
gpnmb_norm <- as.numeric(data_m["GPNMB", ])
total_umi <- as.numeric(Matrix::colSums(counts))
ct <- as.character(meta$cell_type_fine)

summarize_compartments <- function(idx, scope_label) {
  sub_ct <- ct[idx]
  sub_gumi <- gpnmb_umi[idx]
  sub_gnorm <- gpnmb_norm[idx]
  sub_tumi <- total_umi[idx]

  tot_cells <- length(idx)
  tot_gumi <- sum(sub_gumi)
  tot_tumi <- sum(sub_tumi)

  types <- sort(unique(sub_ct))
  res <- do.call(rbind, lapply(types, function(t) {
    sel <- sub_ct == t
    n_c <- sum(sel)
    n_pos <- sum(sub_gumi[sel] > 0)
    sum_g <- sum(sub_gumi[sel])
    sum_t <- sum(sub_tumi[sel])
    data.frame(
      scope = scope_label,
      cell_type = t,
      n_cells = n_c,
      pct_cells = 100 * n_c / tot_cells,
      n_gpnmb_pos = n_pos,
      pct_gpnmb_pos_within = 100 * n_pos / n_c,
      mean_lognorm_gpnmb = mean(sub_gnorm[sel]),
      raw_gpnmb_umis = sum_g,
      pct_of_all_gpnmb_umis = 100 * sum_g / tot_gumi,
      total_mrna_umis = sum_t,
      pct_of_all_mrna_umis = 100 * sum_t / tot_tumi,
      stringsAsFactors = FALSE
    )
  }))
  res <- res[order(-res$pct_of_all_gpnmb_umis), ]
  res
}

# (A) Full 113,936-cell discovery atlas
tab_all <- summarize_compartments(seq_len(nrow(meta)), "Full_Discovery_Atlas_113936")

# (B) Exact primary HCC tumor specimens from stats_myeloid_cell_selection.csv (16 specimens)
sel_path <- file.path(root, "06_manuscript/纯生信中文稿_20260911/evidence/stats_myeloid_cell_selection.csv")
sel_df <- read.csv(sel_path, check.names = FALSE)
stopifnot(identical(sel_df$cell_id, cell_ids))
prim_idx <- which(as.logical(sel_df$eligible_primary_cell))
cat("Exact eligible_primary_cell count (16 primary HCC specimens):", length(prim_idx), "\n")
print(table(sel_df$dataset[prim_idx]))

tab_prim <- summarize_compartments(prim_idx, paste0("Primary_HCC_16Specimens_", length(prim_idx)))

tab_comb <- rbind(tab_all, tab_prim)
write.csv(tab_comb, file.path(out_base, "tables/TableS_scRNA_GPNMB_UMI_dilution.csv"), row.names = FALSE)

cat("\n=== (A) Full Discovery Atlas (113,936 cells) ===\n")
print(tab_all[, c("cell_type", "n_cells", "pct_cells", "pct_gpnmb_pos_within", "pct_of_all_gpnmb_umis", "pct_of_all_mrna_umis")], row.names = FALSE)

cat(sprintf("\n=== (B) Primary HCC 16 Specimens (%d cells) ===\n", length(prim_idx)))
print(tab_prim[, c("cell_type", "n_cells", "pct_cells", "pct_gpnmb_pos_within", "pct_of_all_gpnmb_umis", "pct_of_all_mrna_umis")], row.names = FALSE)

# Key compartment rollups
for (pair in list(list("Full Atlas", tab_all, seq_len(nrow(meta))),
                  list("Primary HCC 16 Specimens", tab_prim, prim_idx))) {
  lbl <- pair[[1]]; tb <- pair[[2]]; ii <- pair[[3]]
  g_row <- tb[tb$cell_type == "GPNMB+TAM", ]
  mye_types <- c("GPNMB+TAM", "GPNMB-TAM", "Kupffer_like", "Macrophage_other", "Monocyte")
  mye <- tb[tb$cell_type %in% mye_types, ]
  hep <- tb[tb$cell_type == "Hepatocyte/Tumor", ]
  cat(sprintf("\n[%s] Total cells=%d | Total GPNMB UMIs=%.0f | Total mRNA UMIs=%.0f\n",
              lbl, length(ii), sum(gpnmb_umi[ii]), sum(total_umi[ii])))
  cat(sprintf("  GPNMB+TAM       : %.2f%% cells | %.2f%% total mRNA UMIs | %.2f%% GPNMB UMIs (outside GPNMB+TAM = %.2f%%)\n",
              g_row$pct_cells, g_row$pct_of_all_mrna_umis, g_row$pct_of_all_gpnmb_umis, 100 - g_row$pct_of_all_gpnmb_umis))
  cat(sprintf("  All Myeloid (5) : %.2f%% cells | %.2f%% total mRNA UMIs | %.2f%% GPNMB UMIs\n",
              sum(mye$pct_cells), sum(mye$pct_of_all_mrna_umis), sum(mye$pct_of_all_gpnmb_umis)))
  cat(sprintf("  Hepatocyte/Tumor: %.2f%% cells | %.2f%% total mRNA UMIs | %.2f%% GPNMB UMIs (%.2f%% detectable)\n",
              hep$pct_cells, hep$pct_of_all_mrna_umis, hep$pct_of_all_gpnmb_umis, hep$pct_gpnmb_pos_within))
}

rm(obj, counts, data_m); invisible(gc())
sink(type = "message")
sink(type = "output")
close(log_con)
