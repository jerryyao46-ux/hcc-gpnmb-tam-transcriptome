# Consistent exploratory monocyte/macrophage-enriched myeloid analysis.
# Definition changed because original annotations mixed monocytes/macrophages
# inconsistently across cohorts. Preserve the restricted-TAM sensitivity outputs.
root <- getwd()
out <- file.path(root, "06_manuscript/纯生信中文稿_20260911/evidence")
genes <- c("SPP1", "APOE", "FABP5", "LGALS3", "TREM2")
markers <- c("GPNMB", genes, "CD68", "LST1", "C1QA", "MRC1", "CD163", "CXCL9")
summarize_units <- function(cells, selection, prefix) {
  idx <- which(selection$eligible_primary_cell & selection$is_myeloid)
  sel <- cells[idx, , drop = FALSE]
  sel$sample_unit <- selection$sample_unit[idx]
  units <- unique(selection[selection$eligible_primary_cell, c("dataset", "sample_unit")])
  units$n_all_cells <- vapply(units$sample_unit, function(s) sum(selection$eligible_primary_cell & selection$sample_unit == s), 0L)
  units$n_myeloid <- vapply(units$sample_unit, function(s) sum(selection$eligible_primary_cell & selection$is_myeloid & selection$sample_unit == s), 0L)
  units$n_detectable <- units$n_high <- units$n_low <- 0L
  units$cutoff <- NA_real_
  rows <- list()
  selection$group <- "Excluded"
  selection$sample_cutoff <- NA_real_
  for (i in seq_len(nrow(units))) {
    s <- units$sample_unit[i]
    dat <- sel[sel$sample_unit == s, , drop = FALSE]
    detectable <- dat$GPNMB[dat$GPNMB > 0]
    cut <- if (length(detectable)) median(detectable) else NA_real_
    high <- if (is.finite(cut)) dat$GPNMB >= cut else rep(FALSE, nrow(dat))
    units$n_detectable[i] <- length(detectable)
    units$n_high[i] <- sum(high); units$n_low[i] <- sum(!high); units$cutoff[i] <- cut
    ii <- which(selection$eligible_primary_cell & selection$is_myeloid & selection$sample_unit == s)
    selection$group[ii] <- if (is.finite(cut)) ifelse(cells$GPNMB[ii] >= cut, "GPNMB-high", "GPNMB-low") else "GPNMB-undetected"
    selection$sample_cutoff[ii] <- cut
    rows[[s]] <- do.call(rbind, lapply(markers, function(gene) {
      x <- dat[[gene]][high]; y <- dat[[gene]][!high]
      data.frame(dataset = units$dataset[i], sample_unit = s, gene, n_myeloid = nrow(dat), n_high = length(x), n_low = length(y), cutoff = cut, mean_high = if (length(x)) mean(x) else NA_real_, mean_low = if (length(y)) mean(y) else NA_real_, difference = if (length(x) && length(y)) mean(x) - mean(y) else NA_real_, pct_high = if (length(x)) mean(x > 0) * 100 else NA_real_, pct_low = if (length(y)) mean(y > 0) * 100 else NA_real_, eligible_pair = length(x) >= 5 && length(y) >= 5)
    }))
  }
  units$eligible_pair <- units$n_high >= 5 & units$n_low >= 5
  means <- do.call(rbind, rows)
  write.csv(means, file.path(out, paste0(prefix, "_sample_marker_means.csv")), row.names = FALSE, na = "")
  write.csv(units, file.path(out, paste0(prefix, "_coverage.csv")), row.names = FALSE, na = "")
  write.csv(selection, file.path(out, paste0(prefix, "_cell_selection.csv")), row.names = FALSE, na = "")
  list(means = means, coverage = units, selection = selection)
}
paired_tests <- function(means, scenario, omitted = "") {
  res <- do.call(rbind, lapply(genes, function(gene) {
    dat <- means[means$gene == gene & means$eligible_pair, ]
    d <- dat$difference
    exact <- length(d) < 50 && !any(d == 0) && !anyDuplicated(abs(d))
    p <- if (length(d) >= 3) suppressWarnings(wilcox.test(dat$mean_high, dat$mean_low, paired = TRUE, exact = exact)$p.value) else NA_real_
    data.frame(scenario, omitted_sample = omitted, gene, n_pairs = length(d), n_higher = sum(d > 0), n_lower = sum(d < 0), n_tied = sum(d == 0), mean_high = mean(dat$mean_high), mean_low = mean(dat$mean_low), mean_difference = mean(d), median_difference = median(d), paired_dz = ifelse(sd(d) > 0, mean(d) / sd(d), NA_real_), wilcoxon_p = p, exact_signed_rank = exact)
  }))
  res$BH_five_markers <- p.adjust(res$wilcoxon_p, "BH")
  res
}
write_tests <- function(result, prefix, discovery = FALSE) {
  means <- result$means
  res <- paired_tests(means, "all_eligible_samples")
  for (dataset in unique(means$dataset)) res <- rbind(res, paired_tests(means[means$dataset == dataset, ], dataset))
  if (discovery) res <- rbind(res, paired_tests(means[means$dataset != "GSE166635", ], "without_GSE166635"))
  write.csv(res, file.path(out, paste0(prefix, "_paired_tests.csv")), row.names = FALSE, na = "")
  units <- unique(means$sample_unit[means$eligible_pair])
  loo <- do.call(rbind, lapply(units, function(s) paired_tests(means[means$sample_unit != s, ], "leave_one_sample", s)))
  write.csv(loo, file.path(out, paste0(prefix, "_leave_one_sample.csv")), row.names = FALSE, na = "")
  loco <- do.call(rbind, lapply(unique(means$dataset), function(dataset) paired_tests(means[means$dataset != dataset, ], paste0("without_", dataset))))
  write.csv(loco, file.path(out, paste0(prefix, "_leave_one_cohort.csv")), row.names = FALSE, na = "")
  print(result$coverage)
  print(res)
}

if (!isTRUE(getOption("stats.helpers_only"))) {
cells <- read.csv(file.path(out, "stats_cells_plot.csv"), check.names = FALSE)
sel <- read.csv(file.path(out, "stats_primary_cell_selection.csv"), check.names = FALSE)
stopifnot(identical(cells$cell_id, sel$cell_id))
selection <- data.frame(cell_id = cells$cell_id, dataset = cells$dataset, sample_unit = sel$sample_unit, known_donor = sel$known_donor, eligible_primary_cell = sel$eligible_primary, is_myeloid = cells$cell_type_fine %in% c("GPNMB+TAM", "GPNMB-TAM", "Kupffer_like", "Macrophage_other", "Monocyte"))
discovery <- summarize_units(cells, selection, "stats_myeloid")
write_tests(discovery, "stats_myeloid", discovery = TRUE)

datasets <- c("GSE242889", "GSE282343", "GSE282701", "GSE290925")
external <- do.call(rbind, lapply(datasets, function(dataset) {
  cells <- read.csv(file.path(out, paste0("stats_", dataset, "_cells_markers.csv")), check.names = FALSE)
  cells[, c("cell_id", "dataset", "orig.ident", "sample", "cell_type_fine", "singler_label", markers)]
}))
# Exact observed sample identifiers are mapped to GEO sample titles and source.
# GSE282343 has a constant 'sample' column; orig.ident preserves eight KC IDs.
sample_id <- ifelse(external$dataset == "GSE282343", external$orig.ident, external$sample)
tumor <- (external$dataset == "GSE242889" & sample_id %in% c("1T_C21", "2T_C24", "3T_C25", "4T_C29", "5T_C36")) |
  (external$dataset == "GSE282343" & sample_id %in% c("KC02A", "KC03A", "KC05A", "KC06A", "KC07A", "KC08A", "KC09A", "KC10A")) |
  (external$dataset == "GSE282701" & sample_id %in% c("GSM8649020_015T", "GSM8649022_014T", "GSM8649024_013T", "GSM8649026_012T", "GSM8649028_011T", "GSM8649030_010T")) |
  external$dataset == "GSE290925"
selection <- data.frame(cell_id = external$cell_id, dataset = external$dataset, sample_unit = paste0(external$dataset, "_", sample_id), eligible_primary_cell = tumor, is_myeloid = external$singler_label %in% c("Monocyte", "Macrophage") | external$cell_type_fine == "Myeloid cell")
ext <- summarize_units(external, selection, "stats_external_myeloid")
write_tests(ext, "stats_external_myeloid")
selection$is_myeloid <- external$singler_label == "Macrophage"
strict <- summarize_units(external, selection, "stats_external_macrophage_sensitivity")
write_tests(strict, "stats_external_macrophage_sensitivity")
writeLines(capture.output(sessionInfo()), file.path(out, "stats_myeloid_session.txt"))
}
