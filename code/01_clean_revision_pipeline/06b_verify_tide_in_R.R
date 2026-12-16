# 06b_verify_tide_in_R.R — Confirm exact R wilcox.test vs Python Mann-Whitney U agreement
out_base <- file.path(Sys.getenv("HCC_GPNMB_ROOT", unset = "."), "06_manuscript/返修_20261216_clean")
ms <- c("TIDE", "Dysfunction", "Exclusion", "CD8", "MDSC", "CAF", "TAM M2")

for (n_tag in c("353", "371")) {
  d <- read.csv(file.path(out_base, sprintf("data/Fig6C_TIDE_samples_pure%s_recentered.csv", n_tag)),
                check.names = FALSE)
  py <- read.csv(file.path(out_base, sprintf("tables/Fig6CD_TIDE_BH_stats_pure%s_recentered.csv", n_tag)),
                 check.names = FALSE)
  rp <- sapply(ms, function(m) {
    wilcox.test(d[[m]][d$GPNMB_group == "High"],
                d[[m]][d$GPNMB_group == "Low"],
                exact = FALSE, correct = TRUE)$p.value
  })
  rb <- p.adjust(rp, method = "BH")
  cat(sprintf("[Pure %s] Max abs diff R vs Python: p_raw = %.3e | BH_P = %.3e\n",
              n_tag, max(abs(rp - py$p_raw)), max(abs(rb - py$p_adj_BH))))
  stopifnot(max(abs(rp - py$p_raw)) < 1e-14, max(abs(rb - py$p_adj_BH)) < 1e-14)
}
cat("VERIFIED: R wilcox.test and Python scipy.stats.mannwhitneyu agree to < 1e-14.\n")
