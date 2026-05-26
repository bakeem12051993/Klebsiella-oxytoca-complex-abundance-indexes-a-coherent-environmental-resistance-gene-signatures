# =============================================================================
# 12_evalue_sensitivity.R
# E-value sensitivity analysis (VanderWeele & Ding) for the blaOXY ->
# composite-score and blaOXY -> log10(KoSC reads) associations, in both
# unadjusted and delivery+depth-adjusted linear specifications. E-values
# quantify the minimum joint risk-ratio strength an unmeasured confounder
# would need with both exposure and outcome to fully nullify the observed
# association.
#
# Requires in memory: arg_aligned, brac_aligned, analytic, blaoxy_pos
# (run 00_rehydrate.R first).
# Runtime: < 1 minute.
# =============================================================================

options(error = NULL)  # ensure no debug trap

OUT_DIR <- "C:/Users/bakaream/OneDrive - University of Cincinnati/Desktop/Thesis/Thesis/thesis/Thesis-R"
FIG_DIR <- file.path(OUT_DIR, "figures")

library(EValue); library(ggplot2)

# ---- 1. Composite environmental-resistance score (0-18) ----
marker_18 <- c("ARSDM","ARSRM","ARSCM","ARSA","ARSB","SILR","SILF","SILE",
               "PCOE","PCOC","NCRA","CMY","OMPF","NMPC","MUXB","SMDA","SDEY","VANG")
analytic$composite  <- rowSums(arg_aligned[, marker_18] >= 2)

# ---- 2. KoSC reads (Bracken) ----
# Klebsiella oxytoca species complex: K. oxytoca, K. michiganensis,
# K. grimontii, K. pasteurii, K. spallanzanii, K. huaxiensis
oxy_cols <- grep("oxytoca|michiganensis|grimontii|pasteurii|spallanzanii|huaxiensis",
                 colnames(brac_aligned), value = TRUE, ignore.case = TRUE)
cat("KoSC columns matched:", length(oxy_cols), "\n")
analytic$log10_kosc <- log10(rowSums(brac_aligned[, oxy_cols, drop = FALSE]) + 1)

analytic$blaoxy_pos <- blaoxy_pos

# ---- 3. Four models: unadjusted vs delivery+depth-adjusted, two outcomes ----
m1 <- lm(composite  ~ blaoxy_pos,                             data = analytic)
m2 <- lm(composite  ~ blaoxy_pos + birth_method + log10_depth, data = analytic)
m3 <- lm(log10_kosc ~ blaoxy_pos,                             data = analytic)
m4 <- lm(log10_kosc ~ blaoxy_pos + birth_method + log10_depth, data = analytic)

# ---- 4. Extract beta, SE, Cohen's d directly (no helper function) ----
extract_one <- function(model) {
  ct <- summary(model)$coefficients
  b  <- ct["blaoxy_posTRUE", "Estimate"]
  se <- ct["blaoxy_posTRUE", "Std. Error"]
  sd_y <- sd(model$model[, 1])
  c(b = b, se_b = se, sd_y = sd_y, d = b/sd_y, se_d = se/sd_y,
    p = ct["blaoxy_posTRUE", "Pr(>|t|)"])
}
d1 <- extract_one(m1); d2 <- extract_one(m2)
d3 <- extract_one(m3); d4 <- extract_one(m4)

# ---- 5. E-values ----
ev1 <- evalues.MD(d1["d"], d1["se_d"])
ev2 <- evalues.MD(d2["d"], d2["se_d"])
ev3 <- evalues.MD(d3["d"], d3["se_d"])
ev4 <- evalues.MD(d4["d"], d4["se_d"])

# ---- 6. Summary table ----
evalue_summary <- data.frame(
  outcome = c("Composite (Unadjusted)",
              "Composite (Adjusted: delivery + depth)",
              "log10(KoSC) (Unadjusted)",
              "log10(KoSC) (Adjusted: delivery + depth)"),
  beta         = round(c(d1["b"],   d2["b"],   d3["b"],   d4["b"]),   3),
  se_beta      = round(c(d1["se_b"], d2["se_b"], d3["se_b"], d4["se_b"]), 3),
  cohens_d     = round(c(d1["d"],   d2["d"],   d3["d"],   d4["d"]),   3),
  p            = signif(c(d1["p"],  d2["p"],  d3["p"],  d4["p"]),  3),
  approx_RR    = c(round(ev1["RR","point"], 2),
                   round(ev2["RR","point"], 2),
                   round(ev3["RR","point"], 2),
                   round(ev4["RR","point"], 2)),
  Evalue_point = c(round(ev1["E-values","point"], 2),
                   round(ev2["E-values","point"], 2),
                   round(ev3["E-values","point"], 2),
                   round(ev4["E-values","point"], 2)),
  Evalue_CI    = c(round(ev1["E-values","lower"], 2),
                   round(ev2["E-values","lower"], 2),
                   round(ev3["E-values","lower"], 2),
                   round(ev4["E-values","lower"], 2))
)

cat("\n=== E-value sensitivity summary ===\n")
print(evalue_summary, row.names = FALSE)

write.csv(evalue_summary, file.path(OUT_DIR, "evalue_sensitivity.csv"), row.names = FALSE)
cat(sprintf("\nSaved: %s/evalue_sensitivity.csv\n\n", OUT_DIR))

# ---- 7. Bias plot for the adjusted composite-score association ----
RR_obs <- ev2["RR", "point"]
e_pt   <- ev2["E-values", "point"]
rru <- seq(1.05, 12, length.out = 400)
rrd <- (RR_obs * (rru - 1)) / (rru - RR_obs)
curve_df <- data.frame(RR_EU = rru, RR_UD = rrd)
curve_df <- curve_df[curve_df$RR_UD >= 1 & curve_df$RR_UD <= 15 & curve_df$RR_EU <= 12, ]
x_hi <- max(8, e_pt + 2)

p_bias <- ggplot(curve_df, aes(x = RR_EU, y = RR_UD)) +
  geom_ribbon(aes(ymin = 1, ymax = RR_UD), fill = "#FBE7E8", alpha = 0.5) +
  geom_line(linewidth = 1.1, color = "#D33F49") +
  geom_point(data = data.frame(RR_EU = e_pt, RR_UD = e_pt),
             aes(x = RR_EU, y = RR_UD), size = 4.5, color = "#D33F49") +
  annotate("text", x = e_pt + 0.3, y = e_pt + 0.5,
           label = sprintf("E-value = %.2f", e_pt),
           hjust = 0, fontface = "bold", color = "#D33F49", size = 4) +
  scale_x_continuous(limits = c(1, x_hi), expand = c(0, 0)) +
  scale_y_continuous(limits = c(1, x_hi), expand = c(0, 0)) +
  labs(
    title    = "E-value bias plot: blaOXY -> composite resistance score (adjusted)",
    subtitle = sprintf("Unmeasured confounder needs RR >= %.2f with both arms to nullify", e_pt),
    x = "RR(unmeasured confounder ~ blaOXY exposure)",
    y = "RR(unmeasured confounder ~ composite score)"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(FIG_DIR, "Figure_S9_evalue_bias.png"), p_bias,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure_S9_evalue_bias.pdf"), p_bias,
       width = 8, height = 5.5)

# ---- 8. Verify ----
saved <- c(file.path(OUT_DIR, "evalue_sensitivity.csv"),
           file.path(FIG_DIR, "Figure_S9_evalue_bias.png"),
           file.path(FIG_DIR, "Figure_S9_evalue_bias.pdf"))
cat("Files on disk:\n")
for (f in saved) cat(sprintf("  [%s] %s\n",
                             ifelse(file.exists(f), "OK", "MISSING"), f))
