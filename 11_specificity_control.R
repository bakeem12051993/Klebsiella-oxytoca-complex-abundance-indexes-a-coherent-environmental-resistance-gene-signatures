# =============================================================================
# 11_specificity_control.R
#
# Rerun the discovery screen anchored on tetQ (Bacteroides-attributed) instead
# of blaOXY (Klebsiella oxytoca-attributed). If the tetQ-anchored top-18 panel
# is also heavy-metal-dominated, the discovery procedure is non-specific. If it
# produces a different functional signature (Bacteroides-class, tetracycline,
# polysaccharide-degradation, etc.), blaOXY anchor specificity is confirmed.
#
# Requires in memory: arg_aligned, panel, group_map (from 10_class_enrichment.R)
# Runtime: < 1 minute.
# =============================================================================

OUT_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
FIG_DIR <- file.path(OUT_DIR, "figures")

library(ggplot2); library(dplyr)

# ---- 1. Identify the tetQ column in arg_aligned ----
tet_genes <- grep("^TET", colnames(arg_aligned), value = TRUE)
cat("TET-prefixed genes available:\n"); print(tet_genes)

if ("TETQ" %in% colnames(arg_aligned)) {
  anchor_gene <- "TETQ"
} else {
  tet_prev <- sapply(tet_genes, function(g) mean(arg_aligned[, g] >= 2))
  anchor_gene <- names(which.max(tet_prev))
  cat(sprintf("TETQ not found exact; using %s (prevalence %.1f%%)\n",
              anchor_gene, 100 * tet_prev[anchor_gene]))
}
cat("Anchor gene chosen:", anchor_gene, "\n")

# ---- 2. Compute anchor positivity ----
tetq_pos <- arg_aligned[, anchor_gene] >= 2
cat(sprintf("Anchor positivity: %d positive, %d negative (%.1f%% positive)\n\n",
            sum(tetq_pos), sum(!tetq_pos), 100 * mean(tetq_pos)))

# ---- 3. Run the IDENTICAL discovery screen ----
genes_all <- setdiff(colnames(arg_aligned), c("OXY", "OXYRKP", anchor_gene))

fisher_p <- function(label, gene_vec) {
  tt <- table(label, gene_vec >= 2)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(1)
  fisher.test(tt)$p.value
}

keep_gene <- sapply(genes_all, function(g) {
  max(mean(arg_aligned[tetq_pos, g] >= 2),
      mean(arg_aligned[!tetq_pos, g] >= 2)) > 0.20
})
screened_t <- genes_all[keep_gene]
cat("Genes screened (tetQ-anchored):", length(screened_t), "\n")

obs_t <- data.frame(
  gene     = screened_t,
  pos_prev = sapply(screened_t, function(g) mean(arg_aligned[tetq_pos,  g] >= 2)),
  neg_prev = sapply(screened_t, function(g) mean(arg_aligned[!tetq_pos, g] >= 2)),
  p        = sapply(screened_t, function(g) fisher_p(tetq_pos, arg_aligned[, g])),
  stringsAsFactors = FALSE
)
obs_t$diff <- obs_t$pos_prev - obs_t$neg_prev
obs_t$q_BH <- p.adjust(obs_t$p, method = "BH")

# Top 18 by prevalence diff (descending) — exact mirror of blaOXY procedure
top18_t <- obs_t[order(obs_t$diff, decreasing = TRUE), ][1:18, ]
top18_t <- top18_t[order(top18_t$p), ]

cat(sprintf("\nObserved screen-level stats:\n"))
cat(sprintf("  Genes with Fisher p < 0.05:   %d\n", sum(obs_t$p < 0.05)))
cat(sprintf("  Genes with BH-FDR q < 0.05:   %d\n", sum(obs_t$q_BH < 0.05)))
cat(sprintf("  Smallest p-value:             %.2e\n", min(obs_t$p)))

# ---- 4. Map top 18 to MEGARes Type/Class/Mechanism ----
to_megares <- function(x) gsub("\\.", "-", x)
top18_t$mega_group <- to_megares(top18_t$gene)
top18_t$Type       <- group_map$Type[match(top18_t$mega_group, group_map$Group)]
top18_t$Class      <- group_map$Class[match(top18_t$mega_group, group_map$Group)]
top18_t$Mechanism  <- group_map$Mechanism[match(top18_t$mega_group, group_map$Group)]

cat("\n=== tetQ-anchored top 18 panel ===\n")
print(top18_t[, c("gene","pos_prev","neg_prev","diff","p","q_BH","Type","Class")],
      row.names = FALSE, digits = 3)

# ---- 5. Side-by-side Type composition: blaOXY panel vs tetQ panel ----
panel_meta_b <- group_map[match(to_megares(panel$gene), group_map$Group), ]
blaoxy_types <- table(panel_meta_b$Type)
tetq_types   <- table(top18_t$Type)

cat("\n=== Type composition: blaOXY panel ===\n"); print(blaoxy_types)
cat("\n=== Type composition: tetQ panel ===\n");   print(tetq_types)

# ---- 6. Panel overlap ----
overlap <- intersect(panel$gene, top18_t$gene)
cat(sprintf("\n=== Panel overlap: %d of 18 genes shared between anchors ===\n",
            length(overlap)))
if (length(overlap) > 0) {
  cat("Overlapping genes:", paste(overlap, collapse = ", "), "\n")
}

# ---- 7. Save CSVs ----
write.csv(obs_t,   file.path(OUT_DIR, "tetQ_specificity_screen.csv"), row.names = FALSE)
write.csv(top18_t, file.path(OUT_DIR, "tetQ_specificity_top18.csv"),  row.names = FALSE)

# ---- 8. Lollipop gene-level comparison plot (S8) ----
# Combine both panels with their anchor labels, color by MEGARes Class
panel_b_df <- data.frame(
  gene = panel$gene,
  diff = panel$diff,
  p    = panel$p,
  Anchor = sprintf("blaOXY (n=%d pos)", sum(blaoxy_pos)),
  stringsAsFactors = FALSE
)
panel_b_df$Class <- group_map$Class[match(to_megares(panel_b_df$gene), group_map$Group)]

panel_t_df <- data.frame(
  gene = top18_t$gene,
  diff = top18_t$diff,
  p    = top18_t$p,
  Anchor = sprintf("%s (n=%d pos)", anchor_gene, sum(tetq_pos)),
  stringsAsFactors = FALSE
)
panel_t_df$Class <- group_map$Class[match(to_megares(panel_t_df$gene), group_map$Group)]

combined_panel <- rbind(panel_b_df, panel_t_df)
combined_panel$Anchor <- factor(combined_panel$Anchor,
                                levels = c(unique(panel_b_df$Anchor),
                                           unique(panel_t_df$Anchor)))

# Sort genes within each panel by absolute prevalence difference
combined_panel <- combined_panel[order(combined_panel$Anchor, -combined_panel$diff), ]
combined_panel$gene_label <- paste0(combined_panel$gene, "_", combined_panel$Anchor)
combined_panel$gene_label <- factor(combined_panel$gene_label,
                                    levels = rev(combined_panel$gene_label))

# Color palette for MEGARes Class
n_classes <- length(unique(combined_panel$Class))
class_colors <- c("Arsenic_resistance"        = "#D33F49",
                  "Silver_resistance"         = "#3D5A80",
                  "Copper_resistance"         = "#E07A5F",
                  "Nickel_resistance"         = "#81B29A",
                  "betalactams"               = "#F2CC8F",
                  "Drug_and_biocide_resistance"= "#7E6B8F",
                  "Drug_and_biocide_and_metal_resistance" = "#A14D71",
                  "Multi-metal_resistance"    = "#B8336A")

p_spec <- ggplot(combined_panel, aes(x = diff, y = gene_label, color = Class)) +
  geom_segment(aes(x = 0, xend = diff, yend = gene_label), linewidth = 0.6, alpha = 0.6) +
  geom_point(size = 3.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~Anchor, scales = "free_y", ncol = 2) +
  labs(
    title    = "Specificity control: top-18 panel composition by anchor gene",
    subtitle = sprintf("blaOXY panel: %d/18 Metals (q=0.024 enrichment).  %s panel: %d/18 Metals.",
                       sum(panel_b_df$Class %in% names(class_colors)[1:4] |
                           grepl("metal", panel_b_df$Class, ignore.case = TRUE), na.rm = TRUE),
                       anchor_gene,
                       sum(grepl("metal", panel_t_df$Class, ignore.case = TRUE), na.rm = TRUE)),
    x = "Prevalence difference (anchor-positive minus anchor-negative)",
    y = NULL,
    color = "MEGARes Class"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title    = element_text(face = "bold"),
        axis.text.y   = element_text(face = "italic", size = 8),
        legend.position = "bottom",
        legend.text   = element_text(size = 8),
        strip.background = element_rect(fill = "grey90", color = NA),
        strip.text    = element_text(face = "bold"))

ggsave(file.path(FIG_DIR, "Figure_S8_specificity_control.png"), p_spec,
       width = 12, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S8_specificity_control.pdf"), p_spec,
       width = 12, height = 6)
cat("\nFigure saved.\n")

# ---- 9. Verify ----
saved <- c(
  file.path(OUT_DIR, "tetQ_specificity_screen.csv"),
  file.path(OUT_DIR, "tetQ_specificity_top18.csv"),
  file.path(FIG_DIR, "Figure_S8_specificity_control.png"),
  file.path(FIG_DIR, "Figure_S8_specificity_control.pdf")
)
cat("\nFiles on disk:\n")
for (f in saved) cat(sprintf("  [%s] %s\n",
                             ifelse(file.exists(f), "OK", "MISSING"), f))
