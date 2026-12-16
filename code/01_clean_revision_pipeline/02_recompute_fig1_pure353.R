# =============================================================================
# 02_recompute_fig1_pure353.R
# Recompute all Figure 1 statistics on clean pure HCC TCGA-LIHC cohort (n=353):
#   - 33 TME features univariate Cox (raw scale + z-standardized sensitivity)
#   - Multivariable Cox sensitivity for MCP-counter monocytic lineage
#   - Median-split KM survival & at-risk counts for monocytic lineage
#   - GPNMB Spearman correlations vs 33 TME features and 10 macrophage markers
# Uses base R + survival only.
# =============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)
library(survival)

root <- Sys.getenv("HCC_GPNMB_ROOT", unset = ".")
out_base <- file.path(root, "06_manuscript/返修_20261216_clean")
log_file <- file.path(out_base, "logs/02_recompute_fig1_pure353.log")
log_con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

cat("=== 02_recompute_fig1_pure353.R ===\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

df <- read.csv(file.path(out_base, "data/tcga_lihc_353_main_cohort.csv"), check.names = FALSE)
stopifnot(nrow(df) == 353, sum(df$os_event) == 129)

feat_dec <- setdiff(grep("^(EPIC_|QTS_|MCP_)", names(df), value = TRUE), c("EPIC_ID", "QTS_ID", "MCP_ID"))
feat_est <- c("Stromal_Score", "Immune_Score", "ESTIMATE_Score", "TumorPurity")
all_feats <- c(feat_dec, feat_est)
stopifnot(length(all_feats) == 33)

# -----------------------------------------------------------------------------
# 1. Univariate Cox on all 33 TME features (raw scale + z-standardized per SD)
# -----------------------------------------------------------------------------
run_univar <- function(f) {
  x <- as.numeric(df[[f]])
  xz <- as.numeric(scale(x))
  fit_raw <- coxph(Surv(os_time, os_event) ~ x, data = df)
  s_raw <- summary(fit_raw)
  fit_z <- coxph(Surv(os_time, os_event) ~ xz, data = df)
  s_z <- summary(fit_z)
  data.frame(
    feature = f,
    n = s_raw$n,
    events = s_raw$nevent,
    hr_raw = s_raw$conf.int[1, "exp(coef)"],
    lo95_raw = s_raw$conf.int[1, "lower .95"],
    hi95_raw = s_raw$conf.int[1, "upper .95"],
    p_raw = s_raw$coefficients[1, "Pr(>|z|)"],
    hr_per_sd = s_z$conf.int[1, "exp(coef)"],
    lo95_per_sd = s_z$conf.int[1, "lower .95"],
    hi95_per_sd = s_z$conf.int[1, "upper .95"],
    p_per_sd = s_z$coefficients[1, "Pr(>|z|)"],
    sd_raw = sd(x, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

cox33 <- do.call(rbind, lapply(all_feats, run_univar))
cox33$fdr <- p.adjust(cox33$p_raw, method = "BH")
cox33$fdr_per_sd <- p.adjust(cox33$p_per_sd, method = "BH")
cox33 <- cox33[order(cox33$p_raw), ]

cat("=== Top 8 TME Features Univariate Cox (Pure TCGA-LIHC n=353) ===\n")
print(head(cox33[, c("feature", "n", "hr_raw", "lo95_raw", "hi95_raw", "hr_per_sd", "p_raw", "fdr")], 8), row.names = FALSE)
cat("Features with FDR < 0.05:", sum(cox33$fdr < 0.05), "\n")
cat("Features with raw P < 0.05:", sum(cox33$p_raw < 0.05), "\n")
stopifnot(max(abs(cox33$p_raw - cox33$p_per_sd)) < 1e-12)

# Multivariable sensitivity for MCP-counter Monocytic lineage (complete cases n=329)
cc <- df[!is.na(df$age) & !is.na(df$sex) & !is.na(df$stage_group), ]
cc$stage_group <- factor(cc$stage_group, levels = c("I", "II", "III/IV"))
cc$sex <- factor(cc$sex, levels = c("female", "male"))
cc$mono_raw <- cc$MCP_Monocytic_lineage_MCPcounter
cc$mono_sd <- as.numeric(scale(cc$mono_raw))
fit_mv_raw <- coxph(Surv(os_time, os_event) ~ mono_raw + age + sex + stage_group, data = cc)
fit_mv_sd <- coxph(Surv(os_time, os_event) ~ mono_sd + age + sex + stage_group, data = cc)
smv_raw <- summary(fit_mv_raw)
smv_sd <- summary(fit_mv_sd)
cat(sprintf("\nMultivariable Cox (n=%d, events=%d, adj age+sex+stage):\n", smv_raw$n, smv_raw$nevent))
cat(sprintf("  Monocytic raw unit: HR=%.4f (95%%CI %.4f-%.4f), P=%.5f\n",
            smv_raw$conf.int["mono_raw", 1], smv_raw$conf.int["mono_raw", 3],
            smv_raw$conf.int["mono_raw", 4], smv_raw$coefficients["mono_raw", 5]))
cat(sprintf("  Monocytic per SD  : HR=%.4f (95%%CI %.4f-%.4f), P=%.5f\n",
            smv_sd$conf.int["mono_sd", 1], smv_sd$conf.int["mono_sd", 3],
            smv_sd$conf.int["mono_sd", 4], smv_sd$coefficients["mono_sd", 5]))

# -----------------------------------------------------------------------------
# 2. Median-split KM for MCP-counter Monocytic lineage
# -----------------------------------------------------------------------------
mv <- df$MCP_Monocytic_lineage_MCPcounter
cut_med <- median(mv)
df$mono_group <- factor(ifelse(mv >= cut_med, "High", "Low"), levels = c("Low", "High"))
km_fit <- survfit(Surv(os_time, os_event) ~ mono_group, data = df)
sd_test <- survdiff(Surv(os_time, os_event) ~ mono_group, data = df)
p_logrank <- pchisq(sd_test$chisq, df = 1, lower.tail = FALSE)
fit_bin <- coxph(Surv(os_time, os_event) ~ mono_group, data = df)
sbin <- summary(fit_bin)
km_tab <- summary(km_fit)$table

cat(sprintf("\n=== Monocytic Lineage Median-Split KM (n=%d, cutpoint=%.4f) ===\n", nrow(df), cut_med))
cat(sprintf("  High n=%d (events=%d), Low n=%d (events=%d)\n",
            sum(df$mono_group == "High"), sum(df$os_event[df$mono_group == "High"]),
            sum(df$mono_group == "Low"), sum(df$os_event[df$mono_group == "Low"])))
cat(sprintf("  Log-rank chi2=%.4f, P=%.6f\n", sd_test$chisq, p_logrank))
cat(sprintf("  Binary Cox (High vs Low): HR=%.4f (95%%CI %.4f-%.4f), Wald P=%.6f\n",
            sbin$conf.int[1, 1], sbin$conf.int[1, 3], sbin$conf.int[1, 4], sbin$coefficients[1, 5]))
print(km_tab)

km_stats <- data.frame(
  metric = c("n_total", "n_events", "n_high", "events_high", "n_low", "events_low",
             "cutpoint_median", "logrank_chisq", "logrank_p",
             "binary_HR", "binary_HR_lo95", "binary_HR_hi95", "binary_wald_p",
             "median_os_days_low", "median_os_days_high",
             "mv_n", "mv_events", "mv_hr_raw", "mv_lo95_raw", "mv_hi95_raw", "mv_p_raw",
             "mv_hr_per_sd", "mv_lo95_per_sd", "mv_hi95_per_sd"),
  value = c(nrow(df), sum(df$os_event),
            sum(df$mono_group == "High"), sum(df$os_event[df$mono_group == "High"]),
            sum(df$mono_group == "Low"), sum(df$os_event[df$mono_group == "Low"]),
            cut_med, sd_test$chisq, p_logrank,
            sbin$conf.int[1, 1], sbin$conf.int[1, 3], sbin$conf.int[1, 4], sbin$coefficients[1, 5],
            km_tab["mono_group=Low", "median"], km_tab["mono_group=High", "median"],
            smv_raw$n, smv_raw$nevent,
            smv_raw$conf.int["mono_raw", 1], smv_raw$conf.int["mono_raw", 3],
            smv_raw$conf.int["mono_raw", 4], smv_raw$coefficients["mono_raw", 5],
            smv_sd$conf.int["mono_sd", 1], smv_sd$conf.int["mono_sd", 3], smv_sd$conf.int["mono_sd", 4]),
  stringsAsFactors = FALSE
)

# KM step table & at-risk counts at yearly ticks (0..10 years)
km_curve <- data.frame(
  group = sub("^mono_group=", "", rep(names(km_fit$strata), km_fit$strata)),
  time_days = km_fit$time,
  time_years = km_fit$time / 365.25,
  n_risk = km_fit$n.risk,
  n_event = km_fit$n.event,
  n_censor = km_fit$n.censor,
  surv = km_fit$surv,
  lower = km_fit$lower,
  upper = km_fit$upper,
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# 3. GPNMB Spearman correlations vs 33 TME features and 10 macrophage markers
# -----------------------------------------------------------------------------
cor33 <- do.call(rbind, lapply(all_feats, function(f) {
  ct <- suppressWarnings(cor.test(df$GPNMB_log2TPM, df[[f]], method = "spearman", exact = FALSE))
  data.frame(feature = f, n = nrow(df), rho = unname(ct$estimate), p = ct$p.value, stringsAsFactors = FALSE)
}))
cor33$fdr <- p.adjust(cor33$p, method = "BH")
cor33 <- cor33[order(-cor33$rho), ]

cat("\n=== Top 12 GPNMB vs 33 TME Features Spearman (Pure TCGA-LIHC n=353) ===\n")
print(head(cor33, 12), row.names = FALSE)

mac_genes <- c("CSF1R", "FCGR3A", "CD163", "VSIG4", "ITGAM", "MARCO", "NRP1", "SPP1", "MRC1", "CD68")
cor10 <- do.call(rbind, lapply(mac_genes, function(g) {
  col <- paste0("EXPR_", g)
  ct <- suppressWarnings(cor.test(df$GPNMB_log2TPM, df[[col]], method = "spearman", exact = FALSE))
  data.frame(gene = g, n = nrow(df), rho = unname(ct$estimate), p = ct$p.value, stringsAsFactors = FALSE)
}))
cor10$fdr <- p.adjust(cor10$p, method = "BH")
cor10 <- cor10[order(-cor10$rho), ]

cat("\n=== GPNMB vs 10 Macrophage Markers Spearman (Pure TCGA-LIHC n=353) ===\n")
print(cor10, row.names = FALSE)

# Save all outputs
write.csv(cox33, file.path(out_base, "tables/Fig1A_pure353_TME_univar_cox_33features.csv"), row.names = FALSE)
write.csv(km_stats, file.path(out_base, "tables/Fig1B_pure353_Monocytic_KM_stats.csv"), row.names = FALSE)
write.csv(km_curve, file.path(out_base, "data/Fig1B_pure353_Monocytic_KM_curve.csv"), row.names = FALSE)
write.csv(cor33, file.path(out_base, "tables/Fig1C_pure353_GPNMB_vs_33TME_spearman.csv"), row.names = FALSE)
write.csv(cor10, file.path(out_base, "tables/Fig1C_pure353_GPNMB_vs_10markers_spearman.csv"), row.names = FALSE)

cat("\nSaved all Figure 1 pure-353 tables.\n")
print(sessionInfo())

sink(type = "message")
sink(type = "output")
close(log_con)
