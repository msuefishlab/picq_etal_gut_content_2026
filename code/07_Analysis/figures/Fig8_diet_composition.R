# ============================================================================
# Manuscript Figure 4 — Descriptive diet of Paramormyrops kingsleyae
# ============================================================================
# Foundational natural-history panel the waveform arc skips: what P. kingsleyae
# actually eats. Reads the CSVs written by 13_diet_composition.Rmd:
#   - ranked_prey_families.csv        (Panel A: ranked prey families)
#   - habitat_subsidy_summary.csv     (Panel B: aquatic/semi/terrestrial split)
#
# Panel A: top prey families by read share, both primer sets (Chironomidae leads).
# Panel B: autochthonous (aquatic) vs allochthonous (terrestrial) + riparian
#          (semi-aquatic) subsidy, as % of plausible-prey reads, per primer set
#          (non-prey excluded; the caption says so).
# Table-only; core_setup not needed. Render 13_diet_composition.Rmd first.
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): full width (170 mm).
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages(library(patchwork))
root <- FIG_ROOT

dc_dir <- file.path(root, "output_data/07_Analysis/diet_composition/tables")
ranked_path  <- file.path(dc_dir, "ranked_prey_families.csv")
subsidy_path <- file.path(dc_dir, "habitat_subsidy_summary.csv")

if (!file.exists(ranked_path) || !file.exists(subsidy_path)) {
  stop("Diet-composition CSVs not found. Knit code/07_Analysis/13_diet_composition.Rmd first.")
}

ranked  <- readr::read_csv(ranked_path,  show_col_types = FALSE)
subsidy <- readr::read_csv(subsidy_path, show_col_types = FALSE)

# ---- Panel A: ranked prey families ----------------------------------------
N_TOP <- 15
# order families by pooled read share across primer sets
fam_order <- ranked %>%
  group_by(Family) %>% summarise(tot = sum(reads), .groups = "drop") %>%
  arrange(desc(tot)) %>% slice_head(n = N_TOP) %>% pull(Family)

pa_df <- ranked %>%
  filter(Family %in% fam_order) %>%
  mutate(Family = factor(Family, levels = rev(fam_order)),
         PrimerSet = factor(PrimerSet, levels = c("PS1", "PS2")))

# Primer set is grey (dark PS1 / light PS2), never a hue; PS1 drawn above PS2.
panelA <- ggplot(pa_df, aes(x = rel_abundance, y = Family, fill = PrimerSet)) +
  geom_col(position = position_dodge(width = 0.75, reverse = TRUE), width = 0.7) +
  scale_fill_primer() +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Assigned reads (%)", y = NULL) +
  theme_house(grid = "x")

# ---- Panel B: aquatic vs terrestrial subsidy -------------------------------
# habitat_subsidy_summary.csv is wide (aquatic / semi_aquatic / terrestrial /
# terrestrial_plus_semi); pivot the three components long for a stacked bar.
hab_cols <- intersect(c("aquatic", "semi_aquatic", "terrestrial"), names(subsidy))
pb_df <- subsidy %>%
  select(PrimerSet, all_of(hab_cols)) %>%
  tidyr::pivot_longer(-PrimerSet, names_to = "habitat", values_to = "pct") %>%
  mutate(habitat = factor(habitat,
                          levels = c("aquatic", "semi_aquatic", "terrestrial"),
                          labels = c("Aquatic (autochthonous)",
                                     "Semi-aquatic / riparian",
                                     "Terrestrial (allochthonous)")),
         PrimerSet = factor(PrimerSet, levels = c("PS1", "PS2")))

stopifnot(all(levels(pb_df$habitat) %in% names(HABITAT_COLORS)))

panelB <- ggplot(pb_df, aes(x = PrimerSet, y = pct, fill = habitat)) +
  geom_col(width = 0.65, colour = "white", linewidth = lw(0.5)) +
  scale_fill_manual(values = HABITAT_COLORS, name = "Prey habitat") +
  scale_x_discrete(labels = PRIMER_LABELS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Plausible-prey reads (%)") +
  theme_house(grid = "y")

fig8 <- panelA + panelB +
  plot_layout(widths = c(2.4, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(1, "mm")) & tag_house()
save_house(fig8, "Fig8_diet_composition", width = W_FULL, height = 100)

cat("\n=== Figure 4 inputs ===\n")
cat("Top families:\n"); print(head(as.data.frame(pa_df), N_TOP))
cat("\nHabitat subsidy:\n"); print(as.data.frame(subsidy))
cat("\nManuscript Figure 4 written to", FIG_DIR, "\n")
