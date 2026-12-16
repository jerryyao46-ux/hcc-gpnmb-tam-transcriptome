# Composition audit and within-annotation rank associations.
# All outputs are exploratory/descriptive; no cell-level P values are calculated.
root <- getwd()
out <- file.path(root, "06_manuscript/纯生信中文稿_20260911/evidence")
genes <- c("SPP1", "APOE", "FABP5", "LGALS3", "TREM2")
discovery <- read.csv(file.path(out, "stats_cells_plot.csv"), check.names = FALSE)
dsel <- read.csv(file.path(out, "stats_myeloid_cell_selection.csv"), check.names = FALSE)
dcov <- read.csv(file.path(out, "stats_myeloid_coverage.csv"))
stopifnot(identical(discovery$cell_id, dsel$cell_id))
discovery$sample_unit <- dsel$sample_unit
discovery$group <- dsel$group
discovery$annotation <- ifelse(discovery$cell_type_fine %in% c("GPNMB+TAM", "GPNMB-TAM"), "Restricted_TAM", discovery$cell_type_fine)
discovery$stage <- "Discovery"
discovery <- discovery[dsel$eligible_primary_cell & dsel$is_myeloid & dsel$sample_unit %in% dcov$sample_unit[dcov$eligible_pair], ]
datasets <- c("GSE242889", "GSE282343", "GSE282701", "GSE290925")
external <- do.call(rbind, lapply(datasets, function(ds) {
  c <- read.csv(file.path(out, paste0("stats_", ds, "_cells_markers.csv")), check.names = FALSE)
  q <- read.csv(file.path(out, paste0("stats_", ds, "_qc_metadata.csv")), check.names = FALSE)
  idx <- match(c$cell_id, q$cell_id)
  stopifnot(!anyNA(idx))
  c$nCount_RNA <- q$nCount_RNA[idx]; c$nFeature_RNA <- q$nFeature_RNA[idx]
  c[, c("cell_id", "dataset", "cell_type_fine", "singler_label", "nCount_RNA", "nFeature_RNA", "GPNMB", genes)]
}))
esel <- read.csv(file.path(out, "stats_external_myeloid_qc20_cell_selection.csv"), check.names = FALSE)
ecov <- read.csv(file.path(out, "stats_external_myeloid_qc20_coverage.csv"))
stopifnot(identical(external$cell_id, esel$cell_id))
external$sample_unit <- esel$sample_unit
external$group <- esel$group
external$annotation <- ifelse(external$dataset == "GSE282343", "Author_Myeloid_unsplit", external$singler_label)
external$stage <- "External_QC20"
external <- external[esel$eligible_primary_cell & esel$is_myeloid & esel$sample_unit %in% ecov$sample_unit[ecov$eligible_pair], ]
fields <- c("cell_id", "dataset", "stage", "sample_unit", "group", "annotation", "nCount_RNA", "nFeature_RNA", "GPNMB", genes)
cells <- rbind(discovery[, fields], external[, fields])
stopifnot(!anyDuplicated(cells$cell_id[cells$stage == "Discovery"]))

count_rows <- list()
for (stage in unique(cells$stage)) {
  d <- cells[cells$stage == stage, ]
  annotations <- unique(d$annotation)
  for (unit in unique(d$sample_unit)) for (group in c("GPNMB-low", "GPNMB-high")) {
    z <- d[d$sample_unit == unit & d$group == group, ]
    for (annotation in annotations) count_rows[[length(count_rows) + 1L]] <- data.frame(stage, dataset = z$dataset[1], sample_unit = unit, group, annotation, n_annotation = sum(z$annotation == annotation), n_group = nrow(z), proportion = mean(z$annotation == annotation))
  }
}
counts <- do.call(rbind, count_rows)
write.csv(counts, file.path(out, "stats_composition_group_counts.csv"), row.names = FALSE)
hi <- counts[counts$group == "GPNMB-high", c("stage", "dataset", "sample_unit", "annotation", "n_annotation", "n_group", "proportion")]
lo <- counts[counts$group == "GPNMB-low", c("stage", "dataset", "sample_unit", "annotation", "n_annotation", "n_group", "proportion")]
fractions <- merge(hi, lo, by = c("stage", "dataset", "sample_unit", "annotation"), suffixes = c("_high", "_low"))
fractions$difference <- fractions$proportion_high - fractions$proportion_low
# An absent annotation may mean true zero (within a common labeling system),
# or unavailable resolution (KC author labels). Keep those meanings distinct.
fractions$annotation_resolution_available <- !(fractions$stage == "External_QC20" & ((fractions$dataset == "GSE282343" & fractions$annotation != "Author_Myeloid_unsplit") | (fractions$dataset != "GSE282343" & fractions$annotation == "Author_Myeloid_unsplit")))
write.csv(fractions, file.path(out, "stats_composition_sample_fractions.csv"), row.names = FALSE)
composition_summary <- do.call(rbind, lapply(unique(fractions$stage), function(stage) {
  result <- do.call(rbind, lapply(unique(fractions$annotation[fractions$stage == stage]), function(annotation) {
    d <- fractions[fractions$stage == stage & fractions$annotation == annotation & fractions$annotation_resolution_available, ]
    diff <- d$difference
    exact <- !any(diff == 0) && !anyDuplicated(abs(diff)) && length(diff) < 50
    p <- if (length(diff) >= 3 && any(diff != 0)) suppressWarnings(wilcox.test(d$proportion_high, d$proportion_low, paired = TRUE, exact = exact)$p.value) else NA_real_
    data.frame(stage, annotation, n_samples = nrow(d), n_higher_fraction = sum(diff > 0), n_lower_fraction = sum(diff < 0), median_fraction_high = median(d$proportion_high), median_fraction_low = median(d$proportion_low), mean_fraction_difference = mean(diff), median_fraction_difference = median(diff), exploratory_sample_p = p)
  }))
  result$BH_annotation_family <- p.adjust(result$exploratory_sample_p, "BH")
  result
}))
write.csv(composition_summary, file.path(out, "stats_composition_paired_summary.csv"), row.names = FALSE, na = "")

rank_associations <- function(dat, mode, annotation) {
  n_detectable <- sum(dat$GPNMB > 0)
  # Minimum size/variability criterion selected before calculating associations.
  if (nrow(dat) < 20 || n_detectable < 5 || length(unique(dat$GPNMB)) < 3) return(NULL)
  gr <- rank(dat$GPNMB, ties.method = "average")
  depth_design <- cbind(1, rank(log1p(dat$nCount_RNA)), rank(dat$nFeature_RNA))
  design <- depth_design
  if (mode == "broad_depth_plus_annotation" && length(unique(dat$annotation)) > 1) {
    design <- cbind(depth_design, model.matrix(~ factor(dat$annotation))[, -1, drop = FALSE])
  }
  rx <- qr.resid(qr(design), gr)
  do.call(rbind, lapply(genes, function(gene) {
    mr <- rank(dat[[gene]], ties.method = "average")
    ry <- qr.resid(qr(design), mr)
    variable_marker <- length(unique(dat[[gene]])) >= 2
    valid_residual <- variable_marker && sum(rx^2) > 1e-12 * sum((gr - mean(gr))^2) && sum(ry^2) > 1e-12 * sum((mr - mean(mr))^2)
    data.frame(stage = dat$stage[1], dataset = dat$dataset[1], sample_unit = dat$sample_unit[1], annotation, mode, gene, n_cells = nrow(dat), n_GPNMB_detectable = n_detectable, n_marker_detectable = sum(dat[[gene]] > 0), n_annotation_levels = length(unique(dat$annotation)), raw_spearman = if (variable_marker) cor(gr, mr) else NA_real_, adjusted_rank_correlation = if (valid_residual) cor(rx, ry) else NA_real_, interpretation = "descriptive_no_cell_P_not_causal")
  }))
}
assoc <- list()
for (unit in unique(cells$sample_unit)) {
  dat <- cells[cells$sample_unit == unit, ]
  if (!all(dat$annotation == "Author_Myeloid_unsplit")) assoc[[length(assoc) + 1L]] <- rank_associations(dat, "broad_depth_plus_annotation", "Broad_myeloid")
  assoc[[length(assoc) + 1L]] <- rank_associations(dat, "broad_depth_only", "Broad_myeloid")
  for (annotation in unique(dat$annotation)) assoc[[length(assoc) + 1L]] <- rank_associations(dat[dat$annotation == annotation, ], "within_annotation_depth", annotation)
}
associations <- do.call(rbind, assoc)
write.csv(associations, file.path(out, "stats_composition_within_annotation_ranks.csv"), row.names = FALSE, na = "")
keys <- unique(associations[, c("stage", "annotation", "mode", "gene")])
association_summary <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  d <- associations[associations$stage == k$stage & associations$annotation == k$annotation & associations$mode == k$mode & associations$gene == k$gene, ]
  valid <- is.finite(d$adjusted_rank_correlation)
    data.frame(k, n_samples = sum(valid), n_positive = sum(d$adjusted_rank_correlation[valid] > 0), n_negative = sum(d$adjusted_rank_correlation[valid] < 0), median_raw_rho = median(d$raw_spearman[valid]), median_adjusted_rho = median(d$adjusted_rank_correlation[valid]), min_adjusted_rho = if (any(valid)) min(d$adjusted_rank_correlation[valid]) else NA_real_, max_adjusted_rho = if (any(valid)) max(d$adjusted_rank_correlation[valid]) else NA_real_)
}))
write.csv(association_summary, file.path(out, "stats_composition_rank_summary.csv"), row.names = FALSE, na = "")
depth_only <- associations[associations$mode == "broad_depth_only", c("stage", "dataset", "sample_unit", "gene", "adjusted_rank_correlation")]
full_adjust <- associations[associations$mode == "broad_depth_plus_annotation", c("stage", "dataset", "sample_unit", "gene", "adjusted_rank_correlation")]
comparison <- merge(depth_only, full_adjust, by = c("stage", "dataset", "sample_unit", "gene"), suffixes = c("_depth_only", "_depth_and_annotation"))
comparison$rho_change <- comparison$adjusted_rank_correlation_depth_and_annotation - comparison$adjusted_rank_correlation_depth_only
write.csv(comparison, file.path(out, "stats_composition_adjustment_comparison.csv"), row.names = FALSE)
comparison_summary <- do.call(rbind, lapply(unique(comparison$stage), function(stage) do.call(rbind, lapply(genes, function(gene) {
  d <- comparison[comparison$stage == stage & comparison$gene == gene, ]
  data.frame(stage, gene, n_matched_samples = nrow(d), median_depth_only = median(d$adjusted_rank_correlation_depth_only), median_depth_and_annotation = median(d$adjusted_rank_correlation_depth_and_annotation), median_within_sample_change = median(d$rho_change), n_positive_after_both = sum(d$adjusted_rank_correlation_depth_and_annotation > 0))
}))))
write.csv(comparison_summary, file.path(out, "stats_composition_adjustment_summary.csv"), row.names = FALSE)

palette <- c(GSE140228 = "#6D89A8", GSE149614 = "#B96E64", GSE166635 = "#A09D63", GSE242889 = "#6D89A8", GSE282343 = "#777777", GSE282701 = "#A57DA1", GSE290925 = "#5E9B87")
make_device <- function(name, draw, width, height) {
  pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height, useDingbats = FALSE)
  draw(); dev.off()
  png(file.path(out, paste0(name, ".png")), width = width, height = height, units = "in", res = 180)
  draw(); dev.off()
}
make_device("stats_composition_fractions", function() {
  par(mfrow = c(1, 2), mar = c(5, 5, 4, 1), oma = c(2, 0, 0, 0), family = "sans")
  for (stage in c("Discovery", "External_QC20")) {
    d <- fractions[fractions$stage == stage & fractions$annotation == "Monocyte" & fractions$annotation_resolution_available, ]
    jitter <- seq(-.08, .08, length.out = nrow(d))
    plot(NA, xlim = c(.6, 2.4), ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "Monocyte fraction within expression group", main = paste0(ifelse(stage == "Discovery", "A  Discovery", "B  External, QC <20% MT"), " (", nrow(d), " samples)"))
    axis(1, at = c(1, 2), labels = c("GPNMB-low", "GPNMB-high"))
    abline(h = seq(0, 1, .2), col = "#EEEEEE")
    for (i in seq_len(nrow(d))) {
      col <- palette[d$dataset[i]]
      lines(c(1, 2) + jitter[i], c(d$proportion_low[i], d$proportion_high[i]), col = adjustcolor(col, .6))
      points(c(1, 2) + jitter[i], c(d$proportion_low[i], d$proportion_high[i]), pch = 16, col = col, cex = .8)
    }
    legend("topright", legend = unique(d$dataset), col = palette[unique(d$dataset)], pch = 16, bty = "n", cex = .8)
  }
  mtext("Each line is one tumor sample; GSE282343 has unsplit author myeloid labels and is omitted from panel B.", outer = TRUE, side = 1, line = .5, cex = .8)
}, 12, 6)

panels <- list(c("Discovery", "Broad_myeloid", "broad_depth_plus_annotation", "A  Discovery: depth + annotation adjusted"), c("External_QC20", "Broad_myeloid", "broad_depth_plus_annotation", "B  External: depth + annotation adjusted"), c("Discovery", "Restricted_TAM", "within_annotation_depth", "C  Discovery: restricted TAM"), c("Discovery", "Monocyte", "within_annotation_depth", "D  Discovery: monocytes"), c("External_QC20", "Macrophage", "within_annotation_depth", "E  External: SingleR macrophages"), c("External_QC20", "Monocyte", "within_annotation_depth", "F  External: SingleR monocytes"))
make_device("stats_composition_partial_ranks", function() {
  par(mfrow = c(3, 2), mar = c(4, 4.7, 3, .8), oma = c(2, 0, 0, 0), family = "sans")
  for (panel in panels) {
    d <- associations[associations$stage == panel[1] & associations$annotation == panel[2] & associations$mode == panel[3], ]
    plot(NA, xlim = c(.6, 5.4), ylim = c(-.55, .8), xaxt = "n", xlab = "", ylab = "Adjusted rank correlation", main = panel[4], cex.main = .95)
    axis(1, at = 1:5, labels = genes, cex.axis = .85)
    abline(h = 0, col = "#999999", lty = 2)
    if (panel[4] %in% c("A  Discovery: depth + annotation adjusted", "B  External: depth + annotation adjusted")) legend("topright", legend = unique(d$dataset), col = palette[unique(d$dataset)], pch = 16, bty = "n", cex = .62)
    for (j in seq_along(genes)) {
      z <- d[d$gene == genes[j] & is.finite(d$adjusted_rank_correlation), ]
      if (!nrow(z)) next
      x <- j + seq(-.19, .19, length.out = nrow(z))
      points(x, z$adjusted_rank_correlation, col = adjustcolor(palette[z$dataset], .7), pch = 16, cex = .58)
      segments(j - .22, median(z$adjusted_rank_correlation), j + .22, median(z$adjusted_rank_correlation), lwd = 2)
      text(j, -.49, labels = paste0(sum(z$adjusted_rank_correlation > 0), "/", nrow(z), " +"), cex = .7)
    }
  }
  mtext("Dots: sample-level correlations; black bars: medians. No cell-level P values. Within-label analysis requires >=20 cells and >=5 GPNMB-detected cells.", outer = TRUE, side = 1, line = .5, cex = .72)
}, 12, 12)
print(composition_summary)
print(association_summary[association_summary$mode == "broad_depth_plus_annotation", ])
writeLines(capture.output(sessionInfo()), file.path(out, "stats_composition_session.txt"))
