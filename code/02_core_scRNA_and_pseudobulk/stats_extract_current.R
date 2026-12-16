# Read-only extraction from the current Seurat object; no pipeline rerun.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1], winslash = "/") else getwd()
out <- file.path(root, "06_manuscript/纯生信中文稿_20260911/evidence")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(Matrix))
cat("Loading current RDS\n"); flush.console()
seu <- readRDS(file.path(root, "03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds"))
md <- methods::slot(seu, "meta.data")
assays <- methods::slot(seu, "assays")
rna <- assays[["RNA"]]
cat("RNA class:", class(rna), " slots:", paste(names(attributes(rna)), collapse = ","), "\n"); flush.console()
if ("layers" %in% names(attributes(rna))) {
  layers <- methods::slot(rna, "layers")
  dat <- layers[["data"]]
  if (is.null(dat)) stop("No single RNA data layer; do not silently merge or normalize")
  if (is.null(rownames(dat))) rownames(dat) <- attr(methods::slot(rna, "features"), "dimnames")[[1]]
  if (is.null(colnames(dat))) colnames(dat) <- attr(methods::slot(rna, "cells"), "dimnames")[[1]]
} else {
  dat <- methods::slot(rna, "data")
}
genes <- intersect(c("GPNMB", "SPP1", "TREM2", "APOE", "FABP5", "LGALS3", "CD68", "LST1", "C1QA", "MRC1", "CD163", "CXCL9"), rownames(dat))
ex <- as.data.frame(t(as.matrix(dat[genes, rownames(md), drop = FALSE])))
um <- methods::slot(methods::slot(seu, "reductions")[["umap"]], "cell.embeddings")
fields <- intersect(c("cell_type_fine", "cell_type_fine_old", "cell_type", "dataset", "Sample", "sample", "patient", "orig.ident", "tissue", "Tissue", "Site", "site", "celltype", "Celltype", "nFeature_RNA", "nCount_RNA", "percent.mt"), names(md))
plot <- data.frame(cell_id = rownames(md), umap_1 = um[rownames(md), 1], umap_2 = um[rownames(md), 2], md[, fields, drop = FALSE], ex[rownames(md), , drop = FALSE], check.names = FALSE)
write.csv(plot, file.path(out, "stats_cells_plot.csv"), row.names = FALSE, na = "")
write.csv(as.data.frame(table(md$dataset, md$cell_type_fine)), file.path(out, "stats_dataset_celltype_counts.csv"), row.names = FALSE)
write.csv(data.frame(field = names(md), class = vapply(md, function(x) paste(class(x), collapse = ";"), "")), file.path(out, "stats_metadata_fields.csv"), row.names = FALSE)
allmd <- data.frame(cell_id = rownames(md), md[, vapply(md, function(x) is.atomic(x) && length(x) == nrow(md), logical(1)), drop = FALSE], check.names = FALSE)
write.csv(allmd, file.path(out, "stats_metadata_all.csv"), row.names = FALSE, na = "")
tam <- md$cell_type_fine %in% c("GPNMB+TAM", "GPNMB-TAM")
g <- ex[rownames(md), "GPNMB"]
cutoff <- median(g[tam & g > 0])
predicted <- ifelse(g[tam] >= cutoff, "GPNMB+TAM", "GPNMB-TAM")
numbers <- data.frame(metric = c("n_cells", "n_features", "n_TAM", "n_GPNMB_high", "n_GPNMB_low", "n_GPNMB_detectable_TAM", "cutoff_detectable_TAM_median", "high_ge_cutoff", "high_gt_cutoff", "labels_disagree_ge", "SPP1_detectable_among_high", "n_SPP1_detectable_among_high"), value = c(nrow(md), nrow(dat), sum(tam), sum(md$cell_type_fine == "GPNMB+TAM"), sum(md$cell_type_fine == "GPNMB-TAM"), sum(tam & g > 0), cutoff, sum(g[tam] >= cutoff), sum(g[tam] > cutoff), sum(predicted != as.character(md$cell_type_fine[tam])), mean(ex[rownames(md)[md$cell_type_fine == "GPNMB+TAM"], "SPP1"] > 0), sum(ex[rownames(md)[md$cell_type_fine == "GPNMB+TAM"], "SPP1"] > 0)))
write.csv(numbers, file.path(out, "stats_current_counts_cutoff.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "stats_extract_session.txt"))
print(numbers)
cat("Extraction finished\n")
