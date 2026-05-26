# =============================================================================
# 00_rehydrate.R
# Rebuild all session objects needed for Paper 2 (blaOXY co-resistance)
# sensitivity analyses. Run this immediately after a fresh R restart,
# before any analysis script.
#
# Expected outputs in session after sourcing:
#   analytic       data.frame  211 x 56   (clinical + derived metadata)
#   arg_aligned    matrix      211 x 690  (ARG-group counts, rows = analytic IDs)
#   brac_aligned   matrix      211 x 10186 (Bracken species reads, aligned)
#   blaoxy_pos     logical     length 211 (TRUE = blaOXY-positive, >= 2 reads)
#   delivery       character   length 211 (VB or CS)
#
# Verification numbers (the stopifnot block at the bottom will fail if drifted):
#   blaoxy_pos     211 total, 95 positive, 116 negative
#   delivery       VB=126, CS=85
# =============================================================================

library(readr); library(dplyr)

# Set this once at the top, then everything is relative.
# When pushing to GitHub, leave this as a placeholder note for users — the
# input files are NOT committed (PHI-adjacent).
THESIS_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"

# ---- 1. Load the saved workspace (arg_mat, meta_arg, bracken_species_reads,
#         megares_*, all_annotations, contig_arg_links_all, etc.) ----
load(file.path(THESIS_DIR, "prevail_aim1_progress.RData"))

# ---- 2. Reload the master CSV and rebuild the analytic frame (n = 211) ----
dat <- read_csv(
  file.path(THESIS_DIR, "prevail_master.csv"),
  col_types = cols(
    Sample_ID                 = col_character(),
    subjectid                 = col_integer(),
    record_id                 = col_integer(),
    census_tract_week_2       = col_character(),
    census_tract_month_1_half = col_character(),
    date_week_2               = col_date(),
    date_month_1_half         = col_date(),
    six_week_date             = col_date(),
    date_1st_formula          = col_date(),
    dep_index                 = col_double(),
    `m.age`                   = col_double(),
    gest_age_num              = col_double(),
    birthwt                   = col_double(),
    sequenced                 = col_integer(),
    wk2_everbf                = col_integer(),
    current_bf                = col_integer(),
    EBF                       = col_integer(),
    hispanic                  = col_integer(),
    .default                  = col_guess()
  )
)
analytic <- subset(dat, sequenced == 1)
cat("analytic rebuilt:", nrow(analytic), "rows x", ncol(analytic), "cols\n")

# ---- 3. Build the position bridge: meta_arg row index <-> Sample_ID ----
ma         <- meta_arg
ma$row_pos <- seq_len(nrow(ma))
ma_clean   <- ma[!is.na(ma$Sample_ID), ]
cat("meta_arg samples with non-NA Sample_ID:", nrow(ma_clean), "\n")

# ---- 4. Attach log10 sequencing depth and ARG richness to analytic ----
depth_full    <- log10(rowSums(bracken_species_reads) + 1)
richness_full <- rowSums(arg_mat >= 2)

analytic$log10_depth <- depth_full[ma_clean$row_pos][
  match(analytic$Sample_ID, as.character(ma_clean$Sample_ID))]
analytic$richness_arg <- richness_full[ma_clean$row_pos][
  match(analytic$Sample_ID, as.character(ma_clean$Sample_ID))]

# ---- 5. Coerce all categorical predictors to factors with explicit refs ----
analytic <- analytic |>
  mutate(
    birth_method = relevel(factor(birth_method),                    ref = "VB"),
    BF           = factor(wk2_everbf,       levels = c(0, 1),       labels = c("no","yes")),
    mat_abx      = factor(maternal_abx_pre, levels = c("NO","YES"), labels = c("no","yes")),
    Race         = relevel(factor(Race),                            ref = "Black"),
    season       = factor(season_six_week,  levels = c("Spring","Summer","Fall","Winter"))
  )

# ---- 6. Build arg_aligned (rows = analytic Sample_IDs, cols = ARG groups) ----
keep        <- match(analytic$Sample_ID, as.character(ma_clean$Sample_ID))
keep        <- keep[!is.na(keep)]
arg_aligned <- arg_mat[ma_clean$row_pos[keep], ]
rownames(arg_aligned) <- as.character(ma_clean$Sample_ID[keep])

# ---- 7. Build brac_aligned (same alignment, for KoSC dose-response work) ----
brac_aligned <- bracken_species_reads[ma_clean$row_pos[keep], ]
rownames(brac_aligned) <- rownames(arg_aligned)

# ---- 8. blaOXY positivity (>=2 reads; same threshold as the rest of the paper) ----
blaoxy_pos <- arg_aligned[, "OXY"] >= 2

# ---- 9. delivery vector for downstream stratified analyses ----
delivery <- as.character(analytic$birth_method)

# ---- 10. Verification ----
cat("\n=== Rehydration check ===\n")
cat(sprintf("  analytic         : %d x %d\n", nrow(analytic), ncol(analytic)))
cat(sprintf("  arg_aligned      : %d x %d\n", nrow(arg_aligned), ncol(arg_aligned)))
cat(sprintf("  brac_aligned     : %d x %d\n", nrow(brac_aligned), ncol(brac_aligned)))
cat(sprintf("  blaoxy_pos       : %d (pos = %d, neg = %d)\n",
            length(blaoxy_pos), sum(blaoxy_pos), sum(!blaoxy_pos)))
cat(sprintf("  delivery         : %d (VB = %d, CS = %d)\n",
            length(delivery), sum(delivery == "VB"), sum(delivery == "CS")))
cat(sprintf("  log10_depth      : %d non-NA / %d\n",
            sum(!is.na(analytic$log10_depth)), nrow(analytic)))
cat(sprintf("  richness_arg     : range %d to %d\n",
            min(analytic$richness_arg, na.rm = TRUE),
            max(analytic$richness_arg, na.rm = TRUE)))

# Expected: blaoxy_pos = 211 total, 95 positive, 116 negative
# If those numbers don't match, do NOT proceed — something has drifted.
stopifnot(length(blaoxy_pos) == 211)
stopifnot(sum(blaoxy_pos) == 95)
stopifnot(sum(!blaoxy_pos) == 116)
cat("\nAll checks passed. Ready to run downstream sensitivity analyses.\n")
