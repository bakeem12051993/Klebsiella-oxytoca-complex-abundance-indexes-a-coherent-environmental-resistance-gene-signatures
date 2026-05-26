# =============================================================================
# 09_permutation_null.R
# Empirical null distribution for the blaOXY co-resistance discovery screen.
#
# Asks: how many ARG groups would pass Fisher p < 0.05 under random
# relabeling of blaOXY+/-, holding the screened gene set and group sizes fixed?
#
# Inputs (must exist in session — run 00_rehydrate.R first):
#   arg_aligned  — sample x ARG-group integer matrix (211 x 690)
#   blaoxy_pos   — logical vector length 211, TRUE = blaOXY-positive
#
# Outputs (in OUT_DIR):
#   permutation_null_results.csv   per-gene observed + perm p-values
#   permutation_null_panel.csv     same, restricted to the 18 panel markers
#   figures/Figure_S6_permutation_null.png/.pdf
#   console summary suitable for the Methods/Results paragraph
#
# Runtime: ~15-25 minutes on a typical laptop for 1000 permutations.
# =============================================================================

library(ggplot2); library(dplyr)
set.seed(42)

OUT_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

N_PERM <- 1000

# ---- 1. Define the gene set actually screened in the discovery step ----
# Same filter as the original screen: drop OXY/OXYRKP, keep genes >20% prevalent
# in at least one blaOXY stratum (observed grouping)
genes_all <- setdiff(colnames(arg_aligned), c("OXY", "OXYRKP"))
keep_gene <- sapply(genes_all, function(g) {
  pos_prev <- mean(arg_aligned[blaoxy_pos,  g] >= 2)
  neg_prev <- mean(arg_aligned[!blaoxy_pos, g] >= 2)
  max(pos_prev, neg_prev) > 0.20
})
screened <- genes_all[keep_gene]
cat("Genes screened:", length(screened), "of", length(genes_all),
    "(prevalence filter > 20% in at least one group)\n\n")

# ---- 2. Observed Fisher tests over the screened gene set ----
fisher_p <- function(label, gene_vec) {
  tt <- table(label, gene_vec >= 2)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(1)
  fisher.test(tt)$p.value
}

obs <- data.frame(
  gene = screened,
  pos_prev = sapply(screened, function(g) mean(arg_aligned[blaoxy_pos,  g] >= 2)),
  neg_prev = sapply(screened, function(g) mean(arg_aligned[!blaoxy_pos, g] >= 2)),
  p        = sapply(screened, function(g) fisher_p(blaoxy_pos, arg_aligned[, g])),
  stringsAsFactors = FALSE
)
obs$diff <- obs$pos_prev - obs$neg_prev
obs <- obs[order(obs$p), ]
obs$q_BH <- p.adjust(obs$p, method = "BH")

n_obs_p05  <- sum(obs$p < 0.05)
n_obs_p01  <- sum(obs$p < 0.01)
n_obs_q05  <- sum(obs$q_BH < 0.05)

cat("=== Observed (true blaOXY labels) ===\n")
cat(sprintf("  Genes with Fisher p < 0.05:    %d\n", n_obs_p05))
cat(sprintf("  Genes with Fisher p < 0.01:    %d\n", n_obs_p01))
cat(sprintf("  Genes with BH-FDR q < 0.05:    %d\n", n_obs_q05))
cat(sprintf("  Smallest observed p-value:     %.2e\n\n", min(obs$p)))

# ---- 3. Permutation loop ----
cat("Running", N_PERM, "permutations...\n")
null_p05  <- integer(N_PERM)
null_p01  <- integer(N_PERM)
null_q05  <- integer(N_PERM)
null_minp <- numeric(N_PERM)
perm_p_matrix <- matrix(NA_real_, nrow = length(screened), ncol = N_PERM,
                        dimnames = list(screened, NULL))

t0 <- Sys.time()
for (k in seq_len(N_PERM)) {
  if (k %% 100 == 0) cat("  iter", k, "/", N_PERM,
                         "(elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1),
                         "min)\n")
  perm_label <- sample(blaoxy_pos)
  ps <- sapply(screened, function(g) fisher_p(perm_label, arg_aligned[, g]))
  perm_p_matrix[, k] <- ps
  null_p05[k]  <- sum(ps < 0.05)
  null_p01[k]  <- sum(ps < 0.01)
  null_q05[k]  <- sum(p.adjust(ps, method = "BH") < 0.05)
  null_minp[k] <- min(ps)
}
cat("Done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes.\n\n")

# ---- 4. Empirical p-values for the screen-level statistics ----
emp_p_p05 <- (sum(null_p05  >= n_obs_p05) + 1) / (N_PERM + 1)
emp_p_p01 <- (sum(null_p01  >= n_obs_p01) + 1) / (N_PERM + 1)
emp_p_q05 <- (sum(null_q05  >= n_obs_q05) + 1) / (N_PERM + 1)

cat("=== Null distribution under permuted blaOXY labels ===\n")
cat(sprintf("  Genes with p<0.05: null median %.1f, 95th pct %.1f, max %d  (observed %d, empirical p = %.4f)\n",
            median(null_p05), quantile(null_p05, 0.95), max(null_p05), n_obs_p05, emp_p_p05))
cat(sprintf("  Genes with p<0.01: null median %.1f, 95th pct %.1f, max %d  (observed %d, empirical p = %.4f)\n",
            median(null_p01), quantile(null_p01, 0.95), max(null_p01), n_obs_p01, emp_p_p01))
cat(sprintf("  Genes with q<0.05: null median %.1f, 95th pct %.1f, max %d  (observed %d, empirical p = %.4f)\n",
            median(null_q05), quantile(null_q05, 0.95), max(null_q05), n_obs_q05, emp_p_q05))
cat(sprintf("\nSmallest null p-value across all permutations: %.2e (vs observed %.2e)\n",
            min(null_minp), min(obs$p)))

# ---- 5. Per-gene permutation p-values (two flavors) ----
# (a) marginal: how often does THIS gene's permuted p beat its observed p?
# (b) FWER: how often does ANY gene's permuted p beat this gene's observed p?
#     (this is the strictest, family-wise corrected permutation p)
obs$perm_p_marginal <- sapply(seq_len(nrow(obs)), function(i) {
  (sum(perm_p_matrix[obs$gene[i], ] <= obs$p[i]) + 1) / (N_PERM + 1)
})
obs$perm_p_FWER <- sapply(obs$p, function(p_i) {
  (sum(null_minp <= p_i) + 1) / (N_PERM + 1)
})

# ---- 6. 18-gene panel detail ----
marker_18 <- c("ARSDM","ARSRM","ARSCM","ARSA","ARSB","SILR","SILF","SILE",
               "PCOE","PCOC","NCRA","CMY","OMPF","NMPC","MUXB","SMDA","SDEY","VANG")
panel <- obs[match(marker_18, obs$gene), ]

cat("\n=== Panel-specific permutation results (18 markers) ===\n")
print(panel[, c("gene","pos_prev","neg_prev","diff","p","q_BH","perm_p_marginal","perm_p_FWER")],
      row.names = FALSE, digits = 4)
cat(sprintf("\nPanel markers surviving FWER permutation p < 0.05: %d of 18\n",
            sum(panel$perm_p_FWER < 0.05, na.rm = TRUE)))
cat(sprintf("Panel markers surviving FWER permutation p < 0.01: %d of 18\n",
            sum(panel$perm_p_FWER < 0.01, na.rm = TRUE)))

# ---- 7. Save outputs ----
write.csv(obs,   file.path(OUT_DIR, "permutation_null_results.csv"), row.names = FALSE)
write.csv(panel, file.path(OUT_DIR, "permutation_null_panel.csv"),   row.names = FALSE)

# Histogram of null vs observed
hist_df <- data.frame(n_sig = null_p05)
p1 <- ggplot(hist_df, aes(x = n_sig)) +
  geom_histogram(binwidth = 1, fill = "grey75", color = "white") +
  geom_vline(xintercept = n_obs_p05, color = "#D33F49", linewidth = 1.2) +
  annotate("text", x = n_obs_p05, y = Inf, vjust = 1.5, hjust = 1.1,
           label = sprintf("Observed: %d genes\nempirical p = %.4f",
                           n_obs_p05, emp_p_p05),
           color = "#D33F49", size = 3.6, fontface = "bold") +
  labs(
    title = sprintf("Permutation null for blaOXY co-resistance discovery (%d permutations)", N_PERM),
    subtitle = sprintf("%d genes screened (>20%% prevalence in at least one blaOXY stratum); group sizes %d+/%d-",
                       length(screened), sum(blaoxy_pos), sum(!blaoxy_pos)),
    x = "Number of genes with Fisher p < 0.05 (per permutation)",
    y = "Permutations"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

ggsave(file.path(FIG_DIR, "Figure_S6_permutation_null.png"), p1,
       width = 8, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S6_permutation_null.pdf"), p1,
       width = 8, height = 4.5)
cat("\nSaved permutation_null_results.csv, permutation_null_panel.csv,",
    "figures/Figure_S6_permutation_null.png\n")
