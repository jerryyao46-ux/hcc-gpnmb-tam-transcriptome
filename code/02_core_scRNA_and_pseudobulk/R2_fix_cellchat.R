# =============================================================================
# R2_fix_cellchat.R — CellChat 一致分组重跑
#   修复 [B8]: 原 08_fig5_cellchat.R 用 classify_gpnmb 在全部 19,383 髓系细胞上
#   重算 cutoff(2.087)，导致 GPNMB+_TAM=4,824（混入 980 Monocyte/672 Kupffer/
#   711 GPNMB-TAM）。改用与其他分析一致的 cell_type_fine 标签：
#   GPNMB+TAM(2,461) / GPNMB-TAM(3,521) / Monocyte / Kupffer_like 独立成组。
# 输入：03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds
# 输出：04_sc_functional_analysis/output/rerun_20260901/cellchat_fixed/
# =============================================================================
options(future.globals.maxSize = 60 * 1024^3)
flush_cat <- function(...) { cat(...); flush.console() }

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(CellChat); library(patchwork)
})

ROOT   <- "."
RDS    <- file.path(ROOT, "03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds")
OUTDIR <- file.path(ROOT, "04_sc_functional_analysis/output/rerun_20260901/cellchat_fixed")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

LOG <- file.path(OUTDIR, "cellchat_rerun.log")
log_con <- file(LOG, open = "wt")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message")

set.seed(42)
t0 <- Sys.time()
flush_cat("=== R2. CellChat 一致分组重跑:", format(t0), "===\n\n")

seu <- readRDS(RDS)
flush_cat(sprintf("加载: %d cells\n", ncol(seu)))

# ---- 一致分组：直接用 cell_type_fine ----
seu$cell_type_chat <- as.character(seu$cell_type_fine)

# 小细胞类型 (<100) 合并为 Other，保持与原版可比
ct_counts <- table(seu$cell_type_chat)
small <- names(ct_counts[ct_counts < 100])
if (length(small) > 0) seu$cell_type_chat[seu$cell_type_chat %in% small] <- "Other"
flush_cat("CellChat 分组:\n"); print(table(seu$cell_type_chat))

data.input <- GetAssayData(seu, layer = "data")
cellchat <- createCellChat(object = data.input, meta = seu@meta.data, group.by = "cell_type_chat")
cellchat@DB <- CellChatDB.human
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
flush_cat("computeCommunProb (triMean)...\n")
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat, file.path(OUTDIR, "cellchat_gpnmb_v2_consistent.rds"))

df_net <- subsetCommunication(cellchat)
fwrite(df_net, file.path(OUTDIR, "LR_pairs_all.csv"))
flush_cat(sprintf("LR pairs: %d | pathways: %d\n",
    nrow(df_net), length(unique(df_net$pathway))))

# ---- GPNMB+TAM 输出通路排序（新分组下） ----
cts <- levels(cellchat@idents)
pos_name <- "GPNMB+TAM"; neg_name <- "GPNMB-TAM"
pos_idx <- which(cts == pos_name); neg_idx <- which(cts == neg_name)

prob3 <- cellchat@netP$prob
dim3 <- length(dim(prob3)) == 3
if (dim3) {
  outgoing_pos <- apply(prob3[pos_idx, , ], 3, mean, na.rm = TRUE)  # mean over receivers → per pathway
  # 正确: 对每通路 p, mean over 所有 receiver
  outgoing_pos <- apply(prob3[pos_idx, , ], 3, mean, na.rm = TRUE)
  outgoing_neg <- apply(prob3[neg_idx, , ], 3, mean, na.rm = TRUE)
} else {
  stop("unexpected prob dim")
}
out_df <- data.frame(pathway = names(outgoing_pos),
                     mean_prob_GPNMBpos = as.numeric(outgoing_pos),
                     mean_prob_GPNMBneg = as.numeric(outgoing_neg)) %>%
  arrange(desc(mean_prob_GPNMBpos))
fwrite(out_df, file.path(OUTDIR, "outgoing_pathways_GPNMBpos_vs_neg.csv"))
flush_cat("\nGPNMB+TAM (n=2,461) Top 输出通路:\n")
for (i in seq_len(min(15, sum(out_df$mean_prob_GPNMBpos > 0)))) {
  r <- out_df %>% filter(mean_prob_GPNMBpos > 0) %>% slice(i)
  flush_cat(sprintf("  %-20s pos=%.4f  neg=%.4f\n", r$pathway, r$mean_prob_GPNMBpos, r$mean_prob_GPNMBneg))
}

# ---- 信号强度排名（outgoing strength 排名） ----
net <- cellchat@net
strength_out <- net$weight
rownames(strength_out) <- cts; colnames(strength_out) <- cts
out_strength <- rowSums(strength_out)
rank_df <- data.frame(cell_type = cts, outgoing_strength = as.numeric(out_strength)) %>%
  arrange(desc(outgoing_strength))
rank_df$rank <- seq_len(nrow(rank_df))
fwrite(rank_df, file.path(OUTDIR, "outgoing_strength_ranking.csv"))
flush_cat("\n输出信号强度排名:\n")
print(rank_df)

# ---- GPNMB 相关 LR pairs ----
gpnmb_lr <- df_net %>% filter(grepl("GPNMB", ligand) | grepl("GPNMB", receptor))
flush_cat(sprintf("\nGPNMB 直接参与的 LR pairs: %d\n", nrow(gpnmb_lr)))
if (nrow(gpnmb_lr) > 0) fwrite(gpnmb_lr, file.path(OUTDIR, "LR_pairs_GPNMB_direct.csv"))

# ---- GPNMB+TAM vs GPNMB-TAM 靶向 T/NK 的差异信号 ----
targets <- c("CD8_T", "CD8_T_exhausted", "CD4_T", "Treg", "NK cell")
targets <- intersect(targets, cts)
diff_sig <- data.frame()
for (pw in unique(df_net$pathway)) {
  for (tg in targets) {
    v_pos <- tryCatch(cellchat@netP$prob[pos_idx, which(cts == tg), pw], error = function(e) NA)
    v_neg <- tryCatch(cellchat@netP$prob[neg_idx, which(cts == tg), pw], error = function(e) NA)
    if (length(v_pos) == 1 && length(v_neg) == 1 && (v_pos > 0 || v_neg > 0)) {
      diff_sig <- rbind(diff_sig, data.frame(pathway = pw, target = tg,
        prob_GPNMBpos = v_pos, prob_GPNMBneg = v_neg,
        log2_ratio = if (v_neg > 0) log2((v_pos + 1e-6) / (v_neg + 1e-6)) else NA))
    }
  }
}
if (nrow(diff_sig) > 0) {
  diff_sig <- diff_sig %>% arrange(desc(prob_GPNMBpos - prob_GPNMBneg))
  fwrite(diff_sig, file.path(OUTDIR, "GPNMBpos_vs_neg_to_T_NK.csv"))
  flush_cat("\nGPNMB+TAM 相对 GPNMB-TAM 对 T/NK 信号差 Top10:\n")
  print(head(diff_sig, 10))
}

# ---- 图：GPNMB+TAM top 输出通路对比图（替代原 Fig5E） ----
top_pw <- out_df %>% filter(mean_prob_GPNMBpos > 0) %>% head(20) %>%
  pivot_longer(c(mean_prob_GPNMBpos, mean_prob_GPNMBneg),
               names_to = "Group", values_to = "Prob") %>%
  mutate(Group = ifelse(Group == "mean_prob_GPNMBpos", "GPNMB+TAM", "GPNMB-TAM"))
p5e <- ggplot(top_pw, aes(x = reorder(pathway, Prob), y = Prob, fill = Group)) +
  geom_col(position = "dodge", width = 0.75, alpha = 0.9) +
  scale_fill_manual(values = c("GPNMB+TAM" = "#BE0E23", "GPNMB-TAM" = "#073E7F")) +
  coord_flip() +
  labs(title = "Outgoing Signaling: GPNMB+TAM vs GPNMB-TAM (consistent labels)",
       x = "", y = "Mean Communication Probability") + theme_classic()
ggsave(file.path(OUTDIR, "Fig5E_fixed_outgoing_comparison.pdf"), p5e, width = 10, height = 8)
ggsave(file.path(OUTDIR, "Fig5E_fixed_outgoing_comparison.png"), p5e, width = 10, height = 8, dpi = 300)

t1 <- Sys.time()
flush_cat(sprintf("\n=== 完成: %s (耗时 %.1f min) ===\n", format(t1), as.numeric(difftime(t1, t0, units = "mins"))))
sink(type = "message"); sink(type = "output"); close(log_con)
