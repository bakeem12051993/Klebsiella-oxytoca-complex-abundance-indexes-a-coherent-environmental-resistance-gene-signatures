# =============================================================================
# 14_literature_overlap.R
# Cohort-to-cohort replication: are ARGs reported in prior infant-gut metagenomic
# studies as elevated by environmental exposure also enriched in blaOXY+ infants
# in PREVAIL?
#
# Primary reference: Liu et al. 2025 (PMC12137722) — prenatal Cu/As exposure
# elevates mdtB and acrD in infant gut resistome (n=68 infants, 6mo timepoint).
#
# Secondary reference: Pärnänen et al. 2018 (Nat Commun) — AAC aminoglycoside
# family and tet* genes characteristic of infant resistome (n=16 + adult comp).
#
# Requires in memory: arg_aligned, blaoxy_pos (run 00_rehydrate.R first).
# Outputs: literature_overlap.csv, Figure_S13_literature_replication.png/.pdf
# Runtime: < 30 seconds.
# =============================================================================

options(error = NULL)

OUT_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
FIG_DIR <- file.path(OUT_DIR, "figures")

library(ggplot2); library(dplyr)

# ---- 1. Inventory MEGARes columns matching literature ARG names ----
all_genes <- colnames(arg_aligned)
cat("Total ARG groups in arg_aligned:", length(all_genes), "\n\n")

cat("=== Liu et al. 2025 — multidrug efflux markers (primary replication target) ===\n")
mdt_matches   <- grep("^MDT",  all_genes, value = TRUE, ignore.case = TRUE)
acr_matches   <- grep("^ACR",  all_genes, value = TRUE, ignore.case = TRUE)
tet_w_matches <- grep("^TETW", all_genes, value = TRUE, ignore.case = TRUE)
cat("  MDT-prefixed columns:  ", paste(mdt_matches,   collapse = ", "), "\n")
cat("  ACR-prefixed columns:  ", paste(acr_matches,   collapse = ", "), "\n")
cat("  TETW-prefixed columns: ", paste(tet_w_matches, collapse = ", "), "\n")

cat("\n=== Pärnänen et al. 2018 — infant-characteristic ARGs (secondary context) ===\n")
aac_matches <- grep("^AAC",  all_genes, value = TRUE, ignore.case = TRUE)
tem_matches <- grep("^TEM",  all_genes, value = TRUE, ignore.case = TRUE)
cfx_matches <- grep("^CFX",  all_genes, value = TRUE, ignore.case = TRUE)
cat("  AAC family columns:    ", paste(aac_matches, collapse = ", "), "\n")
cat("  TEM-prefixed columns:  ", paste(tem_matches, collapse = ", "), "\n")
cat("  CFX-prefixed columns:  ", paste(cfx_matches, collapse = ", "), "\n")

# ---- 2. Test each literature gene against blaOXY status ----
test_gene_blaoxy <- function(g, source_label) {
  if (!g %in% colnames(arg_aligned)) return(NULL)
  pos_prev <- mean(arg_aligned[blaoxy_pos,  g] >= 2)
  neg_prev <- mean(arg_aligned[!blaoxy_pos, g] >= 2)
  if (max(pos_prev, neg_prev) < 0.05) return(NULL)        # too rare
  tt <- table(blaoxy_pos, arg_aligned[, g] >= 2)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NULL)
  ft <- tryCatch(fisher.test(tt), error = function(e) NULL)
  if (is.null(ft)) return(NULL)
  data.frame(
    source     = source_label,
    gene       = g,
    pos_prev   = round(pos_prev, 3),
    neg_prev   = round(neg_prev, 3),
    diff       = round(pos_prev - neg_prev, 3),
    odds_ratio = round(unname(ft$estimate), 2),
    ci_lo      = round(ft$conf.int[1], 2),
    ci_hi      = round(ft$conf.int[2], 2),
    p          = signif(ft$p.value, 3),
    stringsAsFactors = FALSE
  )
}

liu_genes  <- unique(c(mdt_matches, acr_matches, tet_w_matches))
parn_genes <- unique(c(aac_matches, tem_matches, cfx_matches))
parn_genes <- setdiff(parn_genes, liu_genes)   # avoid double-counting

liu_results  <- do.call(rbind, lapply(liu_genes,  function(g) test_gene_blaoxy(g, "Liu 2025")))
parn_results <- do.call(rbind, lapply(parn_genes, function(g) test_gene_blaoxy(g, "Pärnänen 2018")))

combined <- rbind(liu_results, parn_results)
if (!is.null(combined) && nrow(combined) > 0) {
  combined$q_BH <- signif(p.adjust(combined$p, "BH"), 3)
} else {
  stop("No literature genes met the >5% prevalence threshold for testing.")
}

cat("\n=== Per-gene blaOXY association for literature candidates ===\n")
print(combined[order(combined$source, combined$p),
               c("source","gene","pos_prev","neg_prev","diff",
                 "odds_ratio","ci_lo","ci_hi","p","q_BH")],
      row.names = FALSE)

# ---- 3. Cross-check: any literature genes that ARE in our 18-gene panel? ----
panel_18 <- c("ARSDM","ARSRM","ARSCM","ARSA","ARSB","SILR","SILF","SILE",
              "PCOE","PCOC","NCRA","CMY","OMPF","NMPC","MUXB","SMDA","SDEY","VANG")
overlap_panel <- intersect(combined$gene, panel_18)
cat(sprintf("\nLiterature genes that ALSO appear in our 18-gene panel: %d\n",
            length(overlap_panel)))
if (length(overlap_panel) > 0) cat("  ", paste(overlap_panel, collapse = ", "), "\n")

# ---- 4. Summary statistics ----
n_total   <- nrow(combined)
n_pos_dir <- sum(combined$diff > 0)         # direction matches blaOXY+ enrichment
n_p05     <- sum(combined$p < 0.05)
n_q05     <- sum(combined$q_BH < 0.05)

cat(sprintf("\n=== Summary ===\n"))
cat(sprintf("  Literature genes tested:           %d\n", n_total))
cat(sprintf("  Showing blaOXY+ enrichment (>0):   %d (%.0f%%)\n",
            n_pos_dir, 100 * n_pos_dir / n_total))
cat(sprintf("  Nominal p < 0.05:                  %d (%.0f%%)\n",
            n_p05, 100 * n_p05 / n_total))
cat(sprintf("  BH-q < 0.05:                       %d (%.0f%%)\n",
            n_q05, 100 * n_q05 / n_total))
# Sign test for directional consistency
sign_p <- binom.test(n_pos_dir, n_total, p = 0.5, alternative = "greater")$p.value
cat(sprintf("  Sign test (consistent with blaOXY+ direction): p = %s\n",
            signif(sign_p, 3)))

# ---- 5. Save table ----
write.csv(combined, file.path(OUT_DIR, "literature_overlap.csv"), row.names = FALSE)
cat(sprintf("\nSaved: %s/literature_overlap.csv\n", OUT_DIR))

# ---- 6. Forest plot ----
plot_df <- combined %>%
  filter(!is.na(odds_ratio), is.finite(odds_ratio),
         is.finite(ci_lo), is.finite(ci_hi),
         ci_hi < 1000) %>%
  arrange(odds_ratio) %>%
  mutate(gene_label = factor(gene, levels = gene),
         sig = ifelse(p < 0.05, "p < 0.05", "ns"))

p_lit <- ggplot(plot_df, aes(x = odds_ratio, y = gene_label, color = source)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25, linewidth = 0.6) +
  geom_point(size = 3.5) +
  geom_text(aes(label = sprintf("OR=%.1f, p=%s",
                                odds_ratio,
                                ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))),
            hjust = -0.15, size = 2.9, color = "grey30") +
  scale_x_log10(expand = expansion(mult = c(0.05, 0.45))) +
  scale_color_manual(values = c("Liu 2025" = "#D33F49", "Pärnänen 2018" = "#3D5A80"),
                     name = "Reference") +
  labs(
    title    = "Literature replication: blaOXY association of prior infant-gut ARGs in PREVAIL",
    subtitle = sprintf("%d genes from Liu 2025 + Pärnänen 2018 tested; vertical line = OR 1", nrow(plot_df)),
    x = "Odds ratio (blaOXY+ vs blaOXY-, log scale)",
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        axis.text.y = element_text(face = "italic"),
        legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_S13_literature_replication.png"), p_lit,
       width = 10, height = max(5, 0.35 * nrow(plot_df) + 2), dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S13_literature_replication.pdf"), p_lit,
       width = 10, height = max(5, 0.35 * nrow(plot_df) + 2))
cat("Figure_S13 saved.\n")

# ---- 7. Verify ----
saved <- c(file.path(OUT_DIR, "literature_overlap.csv"),
           file.path(FIG_DIR, "Figure_S13_literature_replication.png"),
           file.path(FIG_DIR, "Figure_S13_literature_replication.pdf"))
cat("\nFiles on disk:\n")
for (f in saved) cat(sprintf("  [%s] %s\n",
                             ifelse(file.exists(f), "OK", "MISSING"), f))
