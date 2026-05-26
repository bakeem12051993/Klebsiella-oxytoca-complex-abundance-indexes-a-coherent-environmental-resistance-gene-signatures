# =============================================================================
# 10_class_enrichment.R
# MEGARes mechanism-class enrichment for the 18-marker blaOXY co-resistance
# panel against the prevalence-filtered screened resistome background. Tests
# whether heavy-metal, biocide, porin, efflux, and other mechanism classes
# are overrepresented in the panel relative to the screening universe.
#
# Requires `obs` and `panel` in memory from the permutation null run.
# Runtime: < 1 minute.
# =============================================================================

OUT_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Verify upstream objects ----
required <- c("obs", "panel")
missing  <- required[!sapply(required, exists)]
if (length(missing) > 0) {
  stop("Missing: ", paste(missing, collapse = ", "),
       ". Run 00_rehydrate.R + 09_permutation_null.R first.")
}

# ---- 2. Load MEGARes hierarchy (download if not cached locally) ----
mapping_file <- file.path(OUT_DIR, "megares_mappings.csv")
if (!file.exists(mapping_file)) {
  url <- "https://www.meglab.org/downloads/megares_v3.00/megares_to_external_header_mappings_v3.00.csv"
  download.file(url, mapping_file, mode = "wb")
}
mappings <- read.csv(mapping_file, stringsAsFactors = FALSE)
cat("MEGARes mapping rows:", nrow(mappings), "\n")

# Parse pipe-delimited header: MEG_id | Type | Class | Mechanism | Group [| Flag]
hp <- strsplit(mappings$MEGARes_header, "\\|")
mappings$Type      <- sapply(hp, function(x) if (length(x) >= 2) trimws(x[2]) else NA)
mappings$Class     <- sapply(hp, function(x) if (length(x) >= 3) trimws(x[3]) else NA)
mappings$Mechanism <- sapply(hp, function(x) if (length(x) >= 4) trimws(x[4]) else NA)
mappings$Group     <- sapply(hp, function(x) if (length(x) >= 5) trimws(x[5]) else NA)

group_map <- unique(mappings[, c("Group", "Type", "Class", "Mechanism")])
group_map <- group_map[!is.na(group_map$Group) & nchar(group_map$Group) > 0, ]
cat("Unique MEGARes groups:", nrow(group_map), "\n\n")

# ---- 3. Map screened (background) and panel genes to MEGARes hierarchy ----
# R converts "-" to "." in column names; reverse for MEGARes lookup
to_megares <- function(x) gsub("\\.", "-", x)

bg_genes_R    <- obs$gene
panel_genes_R <- panel$gene

bg_meta    <- group_map[match(to_megares(bg_genes_R),    group_map$Group), ]
panel_meta <- group_map[match(to_megares(panel_genes_R), group_map$Group), ]
bg_meta$gene_R    <- bg_genes_R
panel_meta$gene_R <- panel_genes_R

cat("Background genes matched in MEGARes:", sum(!is.na(bg_meta$Type)),
    "/", nrow(bg_meta), "\n")
cat("Panel genes matched in MEGARes:    ",  sum(!is.na(panel_meta$Type)),
    "/", nrow(panel_meta), "\n")
if (any(is.na(panel_meta$Type))) {
  cat("\nUnmatched panel genes (check naming):\n")
  print(panel_meta$gene_R[is.na(panel_meta$Type)])
}

# ---- 4. Enrichment function (hypergeometric / Fisher exact) ----
run_enrichment <- function(level) {
  bg_class    <- bg_meta[[level]]
  panel_class <- panel_meta[[level]]
  bg_class    <- bg_class[!is.na(bg_class)]
  panel_class <- panel_class[!is.na(panel_class)]

  all_classes <- sort(unique(bg_class))

  out <- do.call(rbind, lapply(all_classes, function(cl) {
    # 2x2: (panel vs background-only) x (in class vs not)
    a <- sum(panel_class == cl)                            # panel ∩ class
    b <- length(panel_class) - a                           # panel \ class
    c <- sum(bg_class == cl) - a                           # bg \ panel ∩ class
    d <- (length(bg_class) - length(panel_class)) - c      # bg \ panel \ class

    if (a + b == 0 || c + d == 0) return(NULL)

    ft <- tryCatch(
      fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)),
      error = function(e) list(estimate = NA_real_,
                               conf.int = c(NA_real_, NA_real_),
                               p.value = NA_real_)
    )
    prop_panel <- a / length(panel_class)
    prop_bg    <- sum(bg_class == cl) / length(bg_class)

    data.frame(
      class           = cl,
      n_panel         = a,
      n_background    = sum(bg_class == cl),
      prop_panel      = round(prop_panel, 3),
      prop_background = round(prop_bg, 3),
      fold_enrichment = round(ifelse(prop_bg > 0, prop_panel / prop_bg, NA), 2),
      odds_ratio      = round(unname(ft$estimate), 2),
      CI_lo           = round(ft$conf.int[1], 2),
      CI_hi           = round(ft$conf.int[2], 2),
      p               = signif(ft$p.value, 3),
      stringsAsFactors = FALSE
    )
  }))

  out$q_BH <- signif(p.adjust(out$p, method = "BH"), 3)
  out <- out[order(out$p), ]
  out
}

# ---- 5. Run at Type, Class, and Mechanism levels ----
cat("\n=== Type-level enrichment (Drugs / Metals / Biocides / Multi-compound) ===\n")
enrich_type <- run_enrichment("Type")
print(enrich_type, row.names = FALSE)

cat("\n=== Class-level enrichment ===\n")
enrich_class <- run_enrichment("Class")
print(enrich_class, row.names = FALSE)

cat("\n=== Mechanism-level enrichment (restricted to n_background >= 5) ===\n")
enrich_mech <- run_enrichment("Mechanism")
enrich_mech_filt <- enrich_mech[enrich_mech$n_background >= 5, ]
enrich_mech_filt$q_BH <- signif(p.adjust(enrich_mech_filt$p, "BH"), 3)
print(enrich_mech_filt, row.names = FALSE)

# ---- 6. Save CSVs ----
write.csv(enrich_type,       file.path(OUT_DIR, "class_enrichment_type.csv"),
          row.names = FALSE)
write.csv(enrich_class,      file.path(OUT_DIR, "class_enrichment_class.csv"),
          row.names = FALSE)
write.csv(enrich_mech_filt,  file.path(OUT_DIR, "class_enrichment_mechanism_filtered.csv"),
          row.names = FALSE)
cat("\nCSVs saved.\n")

# ---- 7. Bar plot at the Type level (headline finding) ----
library(ggplot2)
type_df <- enrich_type[order(enrich_type$fold_enrichment, decreasing = TRUE), ]
type_df$class <- factor(type_df$class, levels = rev(type_df$class))
type_df$sig <- factor(ifelse(type_df$q_BH < 0.05, "q < 0.05",
                             ifelse(type_df$q_BH < 0.10, "q < 0.10", "ns")),
                      levels = c("q < 0.05", "q < 0.10", "ns"))

p_type <- ggplot(type_df, aes(x = fold_enrichment, y = class, fill = sig)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(aes(label = sprintf("%d / %d   OR=%.2f   q=%s",
                                n_panel, n_background, odds_ratio,
                                ifelse(q_BH < 0.001, "<0.001",
                                       sprintf("%.3f", q_BH)))),
            hjust = -0.05, size = 3.2) +
  scale_fill_manual(values = c("q < 0.05" = "#D33F49",
                               "q < 0.10" = "#F8A78E",
                               "ns" = "grey80"),
                    name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(
    title    = "MEGARes Type enrichment in the 18-gene blaOXY co-resistance panel",
    subtitle = sprintf("Panel n=%d, background n=%d", nrow(panel), nrow(obs)),
    x = "Fold enrichment (panel proportion / background proportion)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave(file.path(FIG_DIR, "Figure_S7_type_enrichment.png"), p_type,
       width = 10, height = 4, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S7_type_enrichment.pdf"), p_type,
       width = 10, height = 4)
cat("Figure saved.\n")

# ---- 8. Verify ----
saved <- c(
  file.path(OUT_DIR, "class_enrichment_type.csv"),
  file.path(OUT_DIR, "class_enrichment_class.csv"),
  file.path(OUT_DIR, "class_enrichment_mechanism_filtered.csv"),
  file.path(FIG_DIR, "Figure_S7_type_enrichment.png"),
  file.path(FIG_DIR, "Figure_S7_type_enrichment.pdf")
)
cat("\nFiles on disk:\n")
for (f in saved) cat(sprintf("  [%s] %s\n",
                             ifelse(file.exists(f), "OK", "MISSING"), f))
