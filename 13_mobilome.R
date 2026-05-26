# =============================================================================
# 13_mobilome.R
# Tests whether MGE/plasmid burden supports the plasmid-mediated co-resistance
# hypothesis for the blaOXY co-resistance signature.
#
# Hypothesis: if the co-resistance signature is mobile-element-mediated, then
# blaOXY-positive infants should have elevated plasmid- and conjugation-
# associated MGE burden (or shifted MGE composition toward those categories),
# and the composite environmental-resistance score should track with that
# burden across the cohort.
#
# Requires:
#   In memory: arg_aligned, blaoxy_pos, analytic (with log10_depth)
#   On disk:   data/mobileOG/mobileOG_total_hits.csv
#              data/mobileOG/mobileOG_major_category_counts.csv
#              data/mobileOG/mobileOG_minor_category_counts.csv
# Runtime: ~1 minute.
# =============================================================================

options(error = NULL)

OUT_DIR   <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
DATA_DIR  <- file.path(OUT_DIR)  # mobileOG CSVs assumed here too
FIG_DIR   <- file.path(OUT_DIR, "figures")

library(readr); library(dplyr); library(ggplot2); library(tidyr)

# ---- 1. Load mobileOG data ----
mob_total <- read_csv(file.path(DATA_DIR, "mobileOG_total_hits.csv"),
                      col_types = cols(sample_id = col_character(), .default = col_double()))
mob_major <- read_csv(file.path(DATA_DIR, "mobileOG_major_category_counts.csv"),
                      col_types = cols(sample_id = col_character(), .default = col_double()))
mob_minor <- read_csv(file.path(DATA_DIR, "mobileOG_minor_category_counts.csv"),
                      col_types = cols(sample_id = col_character(), .default = col_double()))

cat(sprintf("mobileOG loaded: total %d, major %d, minor %d samples\n",
            nrow(mob_total), nrow(mob_major), nrow(mob_minor)))

# ---- 2. Build aggregated MGE category signals ----
plasmid_cols  <- c("initiation,copy number control,plasmid",
                   "partitioning,initiation,copy number control,plasmid",
                   "plasmid", "regulation,plasmid")
conj_cols     <- c("conjugation", "conjugation,dispensible", "conjugation,initiation",
                   "conjugation,regulation", "conjugation,relaxosome",
                   "conjugation,replication/recombination/repair", "regulation,conjugation",
                   "transfer,conjugation", "transfer,initiation,conjugation")
transfer_cols <- c("replication,transfer", "structural,transfer", "transfer",
                   "transfer,conjugation", "transfer,initiation,conjugation",
                   "transfer,partitioning")

mob_minor_agg <- mob_minor %>%
  mutate(
    plasmid_minor      = rowSums(across(any_of(plasmid_cols)),  na.rm = TRUE),
    conjugation_minor  = rowSums(across(any_of(conj_cols)),     na.rm = TRUE),
    transfer_minor     = rowSums(across(any_of(transfer_cols)), na.rm = TRUE)
  ) %>%
  select(sample_id, plasmid_minor, conjugation_minor, transfer_minor)

mob_major_clean <- mob_major %>%
  select(sample_id, `integration/excision`, phage,
         `replication/recombination/repair`, `stability/transfer/defense`, transfer) %>%
  rename(integration_excision = `integration/excision`,
         rrr                  = `replication/recombination/repair`,
         std                  = `stability/transfer/defense`)

mob_full <- mob_total %>%
  left_join(mob_major_clean, by = "sample_id") %>%
  left_join(mob_minor_agg,   by = "sample_id")

cat("\nSample of mob_full:\n"); print(head(mob_full, 3))

# ---- 3. Match with analytic ----
cat("\n=== Sample ID matching ===\n")
matched <- analytic$Sample_ID %in% mob_full$sample_id
cat(sprintf("Direct match: %d of %d analytic samples\n", sum(matched), nrow(analytic)))

# ---- 4. Compute composite score and merge ----
marker_18 <- c("ARSDM","ARSRM","ARSCM","ARSA","ARSB","SILR","SILF","SILE",
               "PCOE","PCOC","NCRA","CMY","OMPF","NMPC","MUXB","SMDA","SDEY","VANG")
analytic$composite  <- rowSums(arg_aligned[, marker_18] >= 2)
analytic$blaoxy_pos <- blaoxy_pos

merged <- analytic %>%
  left_join(mob_full, by = c("Sample_ID" = "sample_id"))

n_with_mob <- sum(!is.na(merged$total_mge_hits))
cat(sprintf("\nMerged: %d rows; %d with mobileOG data\n", nrow(merged), n_with_mob))

if (n_with_mob < 100) {
  stop("Too few matched samples. Check Sample_ID format compatibility.")
}

# ---- 5. Compositional fractions and log10 transformations ----
mge_categories <- c("plasmid_minor", "conjugation_minor", "transfer_minor",
                    "integration_excision", "phage", "rrr", "std", "transfer")

for (cat_col in mge_categories) {
  raw  <- merged[[cat_col]]
  prop <- raw / merged$total_mge_hits      # compositional fraction
  merged[[paste0(cat_col, "_prop")]]  <- prop
  merged[[paste0(cat_col, "_log10")]] <- log10(raw + 1)
}
merged$total_mge_log10 <- log10(merged$total_mge_hits + 1)

# ---- 6. Tests: MGE burden (raw) by blaOXY status ----
cat("\n=== MGE burden by blaOXY status (raw counts, log10-transformed) ===\n")
mge_results_raw <- data.frame()
for (cat_col in c("total_mge", mge_categories)) {
  log_col <- paste0(cat_col, "_log10")
  if (!log_col %in% colnames(merged)) next
  vals_pos <- merged[[log_col]][merged$blaoxy_pos & !is.na(merged[[log_col]])]
  vals_neg <- merged[[log_col]][!merged$blaoxy_pos & !is.na(merged[[log_col]])]
  if (length(vals_pos) < 5 || length(vals_neg) < 5) next
  wt <- wilcox.test(vals_pos, vals_neg, conf.int = TRUE)
  mge_results_raw <- rbind(mge_results_raw, data.frame(
    category    = cat_col,
    n_pos       = length(vals_pos),
    n_neg       = length(vals_neg),
    median_pos  = round(median(vals_pos), 2),
    median_neg  = round(median(vals_neg), 2),
    diff_HL     = round(wt$estimate, 3),
    ci_lo       = round(wt$conf.int[1], 3),
    ci_hi       = round(wt$conf.int[2], 3),
    p_wilcox    = signif(wt$p.value, 3)
  ))
}
mge_results_raw$q_BH <- signif(p.adjust(mge_results_raw$p_wilcox, "BH"), 3)
print(mge_results_raw, row.names = FALSE)

# ---- 7. Tests: MGE composition (fractions) by blaOXY status ----
cat("\n=== MGE composition by blaOXY status (fraction of total MGE hits) ===\n")
mge_results_prop <- data.frame()
for (cat_col in mge_categories) {
  prop_col <- paste0(cat_col, "_prop")
  if (!prop_col %in% colnames(merged)) next
  vals_pos <- merged[[prop_col]][merged$blaoxy_pos & !is.na(merged[[prop_col]])]
  vals_neg <- merged[[prop_col]][!merged$blaoxy_pos & !is.na(merged[[prop_col]])]
  if (length(vals_pos) < 5 || length(vals_neg) < 5) next
  wt <- wilcox.test(vals_pos, vals_neg, conf.int = TRUE)
  mge_results_prop <- rbind(mge_results_prop, data.frame(
    category   = cat_col,
    median_pos = signif(median(vals_pos), 3),
    median_neg = signif(median(vals_neg), 3),
    diff_HL    = signif(wt$estimate, 3),
    p_wilcox   = signif(wt$p.value, 3)
  ))
}
mge_results_prop$q_BH <- signif(p.adjust(mge_results_prop$p_wilcox, "BH"), 3)
print(mge_results_prop, row.names = FALSE)

# ---- 8. Composite-score correlations (Spearman) ----
cat("\n=== Composite score vs MGE categories (Spearman) ===\n")
mge_corr <- data.frame()
for (cat_col in c("total_mge", mge_categories)) {
  log_col <- paste0(cat_col, "_log10")
  if (!log_col %in% colnames(merged)) next
  ok <- !is.na(merged[[log_col]]) & !is.na(merged$composite)
  if (sum(ok) < 20) next
  ct <- cor.test(merged$composite[ok], merged[[log_col]][ok], method = "spearman")
  mge_corr <- rbind(mge_corr, data.frame(
    category      = cat_col,
    n             = sum(ok),
    spearman_rho  = round(unname(ct$estimate), 3),
    p_spearman    = signif(ct$p.value, 3)
  ))
}
mge_corr$q_BH <- signif(p.adjust(mge_corr$p_spearman, "BH"), 3)
print(mge_corr, row.names = FALSE)

# ---- 9. Save tables ----
write.csv(mge_results_raw,  file.path(OUT_DIR, "mobilome_blaoxy_raw.csv"),  row.names = FALSE)
write.csv(mge_results_prop, file.path(OUT_DIR, "mobilome_blaoxy_prop.csv"), row.names = FALSE)
write.csv(mge_corr,         file.path(OUT_DIR, "mobilome_composite_correlations.csv"),
                                                                            row.names = FALSE)

# ---- 10. Plots: boxplot (S10), scatter (S11), forest (S12) ----
mge_label <- c(
  total_mge            = "Total MGE",
  plasmid_minor        = "Plasmid",
  conjugation_minor    = "Conjugation",
  transfer_minor       = "Transfer (minor)",
  integration_excision = "Integration/excision",
  phage                = "Phage",
  rrr                  = "Replication/recombination/repair",
  std                  = "Stability/transfer/defense",
  transfer             = "Transfer (major)"
)
order_mge <- c("plasmid_minor", "conjugation_minor", "transfer_minor",
               "integration_excision", "phage", "rrr", "std", "transfer", "total_mge")

# Figure S10: boxplots of raw burden by category
box_df <- merged %>%
  select(blaoxy_pos, ends_with("_log10")) %>%
  pivot_longer(-blaoxy_pos, names_to = "category", values_to = "log10_count") %>%
  mutate(category = sub("_log10$", "", category),
         category = factor(category, levels = order_mge, labels = mge_label[order_mge])) %>%
  filter(!is.na(log10_count), !is.na(category))

p_box <- ggplot(box_df, aes(x = category, y = log10_count, fill = blaoxy_pos)) +
  geom_boxplot(outlier.size = 0.7, alpha = 0.85, color = "grey30") +
  scale_fill_manual(values = c("FALSE" = "#9CA3AF", "TRUE" = "#D33F49"),
                    labels = c("blaOXY-", "blaOXY+"), name = NULL) +
  labs(
    title    = "Mobile genetic element burden by blaOXY status",
    subtitle = "Categories sorted with plasmid/conjugation/transfer first; values log10(count+1)",
    x = NULL, y = "log10(MGE category hits + 1)"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_S10_mobilome_blaoxy.png"), p_box,
       width = 10, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S10_mobilome_blaoxy.pdf"), p_box,
       width = 10, height = 5.5)

# Figure S11: composite vs plasmid signal scatter
scatter_df <- merged %>% filter(!is.na(plasmid_minor_log10), !is.na(composite))
rho <- cor(scatter_df$composite, scatter_df$plasmid_minor_log10, method = "spearman")
p_scatter <- ggplot(scatter_df, aes(x = plasmid_minor_log10, y = composite, color = blaoxy_pos)) +
  geom_point(alpha = 0.7, size = 2.5) +
  geom_smooth(method = "lm", color = "#D33F49", fill = "#FBE7E8", linewidth = 0.7) +
  scale_color_manual(values = c("FALSE" = "#9CA3AF", "TRUE" = "#D33F49"),
                     labels = c("blaOXY-", "blaOXY+"), name = NULL) +
  labs(
    title    = "Composite environmental-resistance score vs plasmid MGE signal",
    subtitle = sprintf("Spearman rho = %.2f  (n = %d)", rho, nrow(scatter_df)),
    x = "log10(plasmid MGE hits + 1)",
    y = "Composite environmental-resistance score (0-18)"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_S11_mobilome_composite.png"), p_scatter,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S11_mobilome_composite.pdf"), p_scatter,
       width = 8, height = 5.5)

# Figure S12: forest of Spearman correlations
forest_df <- mge_corr %>%
  mutate(category_label = mge_label[category]) %>%
  arrange(spearman_rho) %>%
  mutate(category_label = factor(category_label, levels = category_label),
         sig = ifelse(q_BH < 0.05, "q < 0.05", "ns"))

p_forest <- ggplot(forest_df, aes(x = spearman_rho, y = category_label, color = sig)) +
  geom_segment(aes(x = 0, xend = spearman_rho, yend = category_label),
               linewidth = 0.8, alpha = 0.7) +
  geom_point(size = 4) +
  geom_vline(xintercept = 0, color = "grey50", linetype = "dashed") +
  geom_text(aes(label = sprintf("rho=%.2f, q=%s", spearman_rho,
                                ifelse(q_BH < 0.001, "<0.001", sprintf("%.3f", q_BH)))),
            hjust = -0.1, size = 3.2, color = "grey20") +
  scale_color_manual(values = c("q < 0.05" = "#D33F49", "ns" = "grey60"), name = NULL) +
  scale_x_continuous(limits = c(min(forest_df$spearman_rho) - 0.05,
                                max(forest_df$spearman_rho) + 0.35)) +
  labs(
    title    = "Composite environmental-resistance score: Spearman correlations with MGE categories",
    subtitle = sprintf("All %d MGE categories tested; BH-corrected q-values shown", nrow(forest_df)),
    x = "Spearman rho", y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_S12_mobilome_forest.png"), p_forest,
       width = 10, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S12_mobilome_forest.pdf"), p_forest,
       width = 10, height = 5)

# ---- 11. Verify ----
saved <- c(
  file.path(OUT_DIR, "mobilome_blaoxy_raw.csv"),
  file.path(OUT_DIR, "mobilome_blaoxy_prop.csv"),
  file.path(OUT_DIR, "mobilome_composite_correlations.csv"),
  file.path(FIG_DIR, "Figure_S10_mobilome_blaoxy.png"),
  file.path(FIG_DIR, "Figure_S11_mobilome_composite.png"),
  file.path(FIG_DIR, "Figure_S12_mobilome_forest.png")
)
cat("\nFiles on disk:\n")
for (f in saved) cat(sprintf("  [%s] %s\n",
                             ifelse(file.exists(f), "OK", "MISSING"), f))
