# ============================================================================
# Manuscript Figure 6 — The two direct tests   (house style: 80/120/170 mm, Arial 7-10 pt)
# ============================================================================
# Panel A  within-creek EOD-distance vs Bray–Curtis diet dissimilarity + lm fit (Jaccard: Table S9)  [needs
#          core_setup + EOD data -> built in Fig5A_eod_decay.R, merged here]
# Panel B  sequencing-noise floor vs real between-fish variation (power check)
# Panel C  cross-region enrichment reproducibility (North vs South, y = x)
#
# B and C are CSV-driven (this script). A is produced by Fig5A_eod_decay.R
# (core_setup-dependent) and dropped in as a cached RDS; run that script first.
# Statistics (dbRDA p, floor ratios, Spearman rho / CI / n) go in the caption,
# not on the panels; this script prints the B and C values for it.
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages(library(patchwork))
root <- FIG_ROOT

# ---------------------------------------------------------------------------
# Panel B — noise floor vs within-creek between-fish dissimilarity
# ---------------------------------------------------------------------------
floor <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/05_noise_floor/tables/floor_vs_real.csv"),
  show_col_types = FALSE
) %>%
  filter(metric == "Bray-Curtis") %>%
  mutate(cell = sprintf("%s · %s", PRIMER_LABELS[primerset], rank),
         cell = factor(cell, levels = rev(sprintf("%s · %s",
                                                  rep(PRIMER_LABELS, each = 2),
                                                  c("ASV", "Family")))),
         primerset = factor(primerset, levels = c("PS1", "PS2")))

cat("\nCaption values, panel B (floor_vs_real.csv, Bray-Curtis):\n")
print(as.data.frame(floor[, c("primerset", "rank", "median", "within_creek_median", "ratio")]))

FLOOR_LEVELS <- c(floor = "Same fish (noise floor)", real = "Different fish, same creek")
floor_pts <- bind_rows(
  floor %>% transmute(cell, x = median,              what = FLOOR_LEVELS[["floor"]]),
  floor %>% transmute(cell, x = within_creek_median, what = FLOOR_LEVELS[["real"]])
) %>% mutate(what = factor(what, levels = FLOOR_LEVELS))

panelB <- ggplot(floor, aes(y = cell)) +
  geom_segment(aes(x = median, xend = within_creek_median, yend = cell),
               colour = "grey70", linewidth = lw(1.5)) +
  geom_point(data = floor_pts, aes(x = x, fill = what),
             shape = 21, size = 2.2, stroke = lw(0.6), colour = "black") +
  scale_fill_manual(values = setNames(c("white", "black"), FLOOR_LEVELS), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(x = LAB_BRAY, y = NULL) +
  theme_house(grid = "x") +
  guides(fill = guide_legend(nrow = 1))

# ---------------------------------------------------------------------------
# Panel C — cross-region enrichment reproducibility (North vs South, y = x)
# ---------------------------------------------------------------------------
enr <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/enrichment/tables/enrichment_scatter_data.csv"),
  show_col_types = FALSE)
rep <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/enrichment/tables/enrichment_reproducibility.csv"),
  show_col_types = FALSE)

lev <- sprintf("%s · %s", rep(PRIMER_LABELS, each = 2), c("strict", "permissive"))
enr <- enr %>% mutate(cell = factor(sprintf("%s · %s", PRIMER_LABELS[primerset], floor), levels = lev))
cat("\nCaption values, panel C (enrichment_reproducibility.csv):\n")
print(as.data.frame(rep[, c("primerset", "floor", "n_shared", "spearman_rho", "ci_lo", "ci_hi", "p")]))

rng <- range(c(enr$north, enr$south), na.rm = TRUE)
panelC <- ggplot(enr, aes(north, south)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = lw(0.4)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = lw(0.4)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = REF_COLOR, linewidth = lw(0.4)) +
  geom_point(colour = "grey25", alpha = 0.6, size = 0.9, stroke = 0) +
  facet_wrap(~ cell, ncol = 2) +
  coord_equal(xlim = rng, ylim = rng) +
  scale_x_continuous(breaks = c(-10, 0, 10)) +
  scale_y_continuous(breaks = c(-10, 0, 10)) +
  labs(x = paste0("North enrichment, ", LAB_LOG2_TPBP),
       y = paste0("South enrichment, ", LAB_LOG2_TPBP)) +
  theme_house() +
  theme(axis.title.y = element_text(margin = margin(r = 1.5, unit = "mm")))

# ---------------------------------------------------------------------------
# Assembly (needs the Panel A cache from Fig5A_eod_decay.R)
# ---------------------------------------------------------------------------
panelA_rds <- file.path(FIG_CACHE, "Fig5A_panel.rds")
if (file.exists(panelA_rds)) {
  panelA <- readRDS(panelA_rds)
  # free(): B's long row labels must not push panel A's left edge inwards
  bottom <- (free(panelB, side = "l") | panelC) + plot_layout(widths = c(1, 1.25))
  fig5 <- (panelA / bottom) +
    plot_layout(heights = c(0.62, 1)) +             # legend stays under B (its only key)
    plot_annotation(tag_levels = "A") &
    tag_house() & theme(legend.position = "bottom")
  save_house(fig5, "Fig5_direct_tests", width = W_FULL, height = 165)
  cat("\nManuscript Figure 6 assembled.\n")
} else {
  cat("\nPanel A cache (Fig5A_panel.rds) not found — run Fig5A_eod_decay.R first, then re-run this script to assemble.\n")
}
