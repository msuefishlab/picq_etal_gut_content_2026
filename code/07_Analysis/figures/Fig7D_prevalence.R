# ============================================================================
# Manuscript Figure 8D — Eustrongylides sp. prevalence by creek
# ============================================================================
# Standalone panel, placed as Panel D in the Figure 8 plate (morphology panels
# A-C are photographs assembled in Illustrator).
# Table-only; does not need core_setup.R.
# House style (journal widths 80/120/170 mm, Arial 7-10 pt). Drawn at the exact size
# it fills in the 120 mm plate (full plate width); no tag (Illustrator adds "D").
# Creeks north to south, then Bale; bars coloured by the creek's waveform as
# recorded in the prevalence table (Bale is TP there; its bar is 0 high).
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
root <- FIG_ROOT

prev <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/11_independent/tables/parasite_prevalence_by_creek.csv"),
  show_col_types = FALSE
) %>%
  mutate(creek_short = creek_factor(creek),
         pct = 100 * prevalence,
         lab = sprintf("%.1f%%\n(%d/%d)", pct, infected, n),
         Waveform_Type = factor(Waveform_Type, levels = c("BP", "TP"))) %>%
  arrange(creek_short)
stopifnot(!anyNA(prev$creek_short))

panelD <- ggplot(prev, aes(creek_short, pct, fill = Waveform_Type)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = lab), vjust = -0.3, size = pt(PT_TEXT), lineheight = 0.9) +
  scale_fill_waveform() +
  scale_y_continuous(limits = c(0, 68), breaks = seq(0, 60, 20),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Prevalence (% infected)") +
  theme_house(grid = "y") +
  theme(legend.position = "inside",
        legend.position.inside = c(0.01, 0.99),
        legend.justification = c(0, 1),
        legend.direction = "horizontal",
        legend.title.position = "left",
        legend.background = element_rect(fill = "white", colour = NA))

save_house(panelD, "Fig7D_prevalence", width = W_ONEHALF, height = 70)
cat("\nManuscript Figure 8D written to", FIG_DIR, "\n")
