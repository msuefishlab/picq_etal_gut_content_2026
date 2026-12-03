# ============================================================================
# Figure S1 — Cross-primer composition comparison (a metabarcoding methods result)
# ============================================================================
# The two primer sets recover compositionally distinct prey communities:
# per-family mean read proportion over each set's own fish (PS1 163, PS2 142;
# 139 in both), PS1 vs PS2
# (y = x = identical recovery); divergent families labelled (Hydroptilidae
# ~69x; the script prints it). Single panel.
#
# Loads cached ps1/ps2 (run _prep_objects.R first). Table-only otherwise.
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): 120 mm. Points neutral grey (the axes name
# the primer sets); the caption carries the y = x reading and the n of fish.
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages({library(phyloseq); library(patchwork); library(ggrepel)})
root <- FIG_ROOT

ps1 <- readRDS(file.path(FIG_CACHE, "ps1.rds"))
ps2 <- readRDS(file.path(FIG_CACHE, "ps2.rds"))

clean_family_name <- function(family_string) {
  x <- as.character(family_string)
  x <- sub("^[a-z]__", "", x); x <- sub("_[0-9]+$", "", x); x <- trimws(x)
  bad <- is.na(x) | x == "" |
    grepl("unassigned|unclassified|uncultured|metagenome|^NA$", x, ignore.case = TRUE)
  x[bad] <- NA_character_; x
}

# Mean family read proportion across samples, per primer set.
family_mean_prop <- function(ps) {
  psf <- tax_glom(ps, taxrank = "Family", NArm = FALSE)
  psf <- transform_sample_counts(psf, function(x) x / sum(x))
  m <- psmelt(psf)
  m$fam <- vapply(m$Family, clean_family_name, character(1))
  m %>% filter(!is.na(fam)) %>% group_by(fam) %>%
    summarise(prop = mean(Abundance), .groups = "drop")
}

d1 <- family_mean_prop(ps1) %>% rename(PS1 = prop)
d2 <- family_mean_prop(ps2) %>% rename(PS2 = prop)
comp <- full_join(d1, d2, by = "fam") %>%
  mutate(PS1 = ifelse(is.na(PS1), 0, PS1), PS2 = ifelse(is.na(PS2), 0, PS2),
         pmax = pmax(PS1, PS2),
         fold = (PS1 + 1e-4) / (PS2 + 1e-4))

# Label families that are abundant AND divergent from the y=x line.
FLOOR <- 5e-4
lab_df <- comp %>% filter(pmax > 0.01, abs(log10(fold)) > log10(3))

hyd <- comp %>% filter(fam == "Hydroptilidae")
cat(sprintf("Hydroptilidae: PS1 = %.1f%%  PS2 = %.1f%%  (%.0fx)\n",
            100 * hyd$PS1, 100 * hyd$PS2, hyd$PS1 / pmax(hyd$PS2, 1e-6)))

ax <- function(x) pmax(x, FLOOR / 2)
# Tick labels in percent without the sign (the axis titles carry the unit).
pct_lab <- function(x) sub("\\.?0+$", "", sprintf("%.2f", 100 * x))
panelA <- ggplot(comp, aes(ax(PS1), ax(PS2))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = REF_COLOR, linewidth = lw(0.4)) +
  geom_point(aes(size = pmax), colour = "grey35", alpha = 0.55, stroke = 0) +
  ggrepel::geom_text_repel(data = lab_df, aes(label = fam),
                           family = HOUSE_FONT, size = pt(PT_TEXT),
                           segment.colour = "grey50", segment.size = lw(0.25),
                           max.overlaps = 20, min.segment.length = 0, seed = 1) +
  scale_x_log10(labels = pct_lab) +
  scale_y_log10(labels = pct_lab) +
  scale_size_area(max_size = 4, guide = "none") +
  annotation_logticks(sides = "bl", colour = "grey70", linewidth = lw(0.25),
                      short = unit(0.6, "mm"), mid = unit(1, "mm"), long = unit(1.5, "mm")) +
  labs(x = "Mean read share, Primer set 1 (%)",
       y = "Mean read share, Primer set 2 (%)") +
  theme_house()

# No waveform-R2 panel: in the creek-controlled model Waveform_Type has 0 df (aliased with creek).
save_house(panelA, "FigS1_cross_primer", width = W_ONEHALF, height = 105)
cat("\nFigure S1 written (single panel).\n")
