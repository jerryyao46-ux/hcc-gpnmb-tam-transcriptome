# Usage: Rscript 99_check_figure5.R <annotated-v2.rds> <archived-deg.csv> <output-dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(circlize))
set.seed(42)
input <- args[[1L]]
out <- args[[3L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cat('Reading v2 object\n'); flush.console()
obj <- readRDS(input)
stopifnot(ncol(obj) == 113936L)
cat('Default assay:', DefaultAssay(obj), '\n')
cell_ids <- WhichCells(obj, expression = cell_type_fine %in% c(
  'GPNMB+TAM', 'GPNMB-TAM', 'Monocyte', 'Kupffer_like', 'Macrophage_other'))
dat <- FetchData(obj, vars = c('GPNMB', 'SPP1', 'cell_type_fine'), cells = cell_ids)
stopifnot(nrow(dat) == 19383L, identical(rownames(dat), cell_ids), all(is.finite(dat$GPNMB)), all(is.finite(dat$SPP1)))
g_cut <- median(dat$GPNMB[dat$GPNMB > 0]); s_cut <- median(dat$SPP1[dat$SPP1 > 0])
g_hi <- dat$GPNMB > g_cut; s_hi <- dat$SPP1 > s_cut
quad <- ifelse(g_hi & s_hi, 'DP', ifelse(g_hi, 'GPNMB-high only', ifelse(s_hi, 'SPP1-high only', 'DN')))
dp <- cell_ids[quad == 'DP']; dn <- cell_ids[quad == 'DN']
write.csv(data.frame(cell_id = cell_ids, dat, group = quad, row.names = NULL), file.path(out, 'Figure5_cell_groups.csv'), row.names = FALSE)
writeLines(c(sprintf('GPNMB=%0.17g',g_cut),sprintf('SPP1=%0.17g',s_cut)), file.path(out, 'Figure5_cutoffs.txt'))
print(table(quad)); cat('Cutoffs:', format(c(g_cut,s_cut), digits=17), '\n'); flush.console()

# Recompute only this contrast so all three panels share the exact canonical groups.
sub_obj <- subset(obj, cells = c(dp, dn))
sub_obj$dp_group <- ifelse(colnames(sub_obj) %in% dp, 'DP', 'DN')
Idents(sub_obj) <- 'dp_group'
res <- FindMarkers(sub_obj, ident.1 = 'DP', ident.2 = 'DN', min.pct = .25,
  logfc.threshold = .25, test.use = 'wilcox', verbose = FALSE)
res$gene <- rownames(res)
res$category <- ifelse(res$p_val_adj < .05 & res$avg_log2FC > .5, 'up',
  ifelse(res$p_val_adj < .05 & res$avg_log2FC < -.5, 'down', 'other'))
write.csv(res, file.path(out, 'Figure5B_DEG.csv'), row.names = FALSE)
archived <- read.csv(args[[2L]])
joint <- merge(archived, res, by = 'gene', suffixes = c('_archived','_current'))
cat('Genes in archived/current/overlap:', nrow(archived),nrow(res),nrow(joint),'\n')
cat('Max absolute log2FC difference:', max(abs(joint$avg_log2FC_archived - joint$avg_log2FC_current)), '\n')
print(res[intersect(c('SPP1','MMP12','SLC2A1','FABP4','LPL','MMP9'),rownames(res)),c('avg_log2FC','p_val_adj')]); print(table(res$category))

# Sample from the same group assignment for display, not for DEG.
set.seed(42)
dp_plot <- sample(dp, min(2000L, length(dp))); dn_plot <- sample(dn, min(2000L, length(dn)))
shown <- c(dp_plot,dn_plot)
requested <- c('CD163','MRC1','ARG1','IL10','TGFB1','VSIR','SIGLEC10','SPP1','MMP9','CTSD','APOE',
  'APOC1','CD9','LGMN','FABP5','CD36','FASN','SLC2A1','LDHA','CCL2','CCL18','CXCL12','HLA-DRA','HLA-DRB1','CD74')
features <- intersect(requested, rownames(obj))
stopifnot(length(features) >= 10L)
mat <- as.matrix(LayerData(obj, layer = 'data')[features,shown,drop=FALSE])
write.csv(data.frame(gene = rownames(mat), mat, check.names = FALSE), file.path(out, 'Figure5C_expression.csv'), row.names = FALSE)
write.csv(data.frame(cell_id = shown, group = c(rep('DP',length(dp_plot)),rep('DN',length(dn_plot)))),
  file.path(out,'Figure5C_display_cells.csv'), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out,'figure5_session.txt'))
cat('Completed figure 5 audit\n')
