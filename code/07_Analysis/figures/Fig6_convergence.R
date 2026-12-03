# ============================================================================
# Manuscript Figure 7 — Fish converge where the menus don't
# ============================================================================
# Panel A (lead)  paired diet-vs-menu composition per creek, NormTaxon grain,
#                 house MENU_COLORS palette (Primer set 1 only).
# Panel B         passive-sampling null (two-sided) with observed R^2 marked,
#                 full menu AND Chironomidae-excluded. Below-null (Chironomidae
#                 excluded) = conserved selection on the non-dominant prey.
#
# Honest headline: at full menu grain the BP/TP diet difference sits INSIDE the
# availability null; the conserved-selection signal is resolvable only after
# removing the shared dominant chironomids.
#
# Sources core_setup.R + _availability_null.R; reruns run_passive_null() (fixed
# RERUN_SEED) to recover the null vectors that the summary CSV does not store.
# Needs the invertebrate availability survey (input_data/menu_data/, not public;
# see load_menu() in _availability_null.R).
#
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): no titles or
# statistics on the panels. Panel A is Primer set 1
# only, and the observed R², null band and two-sided p belong in the caption;
# the table printed at the end carries them.
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages({library(phyloseq); library(vegan); library(patchwork)})
root <- FIG_ROOT

message("Sourcing core_setup.R + _availability_null.R (~1-2 min)...")
source(file.path(root, "code/07_Analysis/core_setup.R"))
source(file.path(root, "code/07_Analysis/_availability_null.R"))

NSIM_NULL  <- 9999L                             # = NSIM_NULL in 10_availability.Rmd (Methods value)
dn         <- load_menu(root)
menu_prop  <- menu_creek_prop(dn)               # creek x NormTaxon proportions
meta_canon <- load_canonical_meta()

# ---------------------------------------------------------------------------
# Panel A — paired diet vs menu, per creek (NormTaxon grain)
# ---------------------------------------------------------------------------
menu_taxa_all <- setdiff(unique(dn$NormTaxon), NA)

# Diet at NormTaxon grain over ALL PK fish in the 5 creeks (descriptive panel;
# the null in B uses the pk_core subset). Reuses diet_to_norm() from the null
# module for an identical ASV->NormTaxon mapping.
diet_creek_prop <- function(psr, menu_taxa, meta) {
  psm <- subset_samples(psr, Species == "Paramormyrops kingsleyae")
  nt  <- diet_to_norm(psm, menu_taxa)
  cts <- as(otu_table(psm), "matrix"); if (!taxa_are_rows(psm)) cts <- t(cts)
  keep <- !is.na(nt)
  fish_by_taxon <- t(rowsum(cts[keep, , drop = FALSE], group = nt[keep]))  # fish x taxon
  creek <- meta$creek[match(rownames(fish_by_taxon), meta$sampleid)]
  ok <- !is.na(creek)
  agg <- rowsum(fish_by_taxon[ok, , drop = FALSE], group = creek[ok])       # creek x taxon
  sweep(agg, 1, rowSums(agg), "/")
}

diet_prop <- diet_creek_prop(ps1, menu_taxa_all, meta_canon)

# data row names carry " Creek" and "Bale"; CREEK_ORDER (theme) is the display order
CREEK_ROWS <- c("Mengono Creek", "Iboundji Creek", "Bambomo Creek",
                "Ipassa Creek", "Bale Creek")
MORPH <- c("Mengono Creek" = "BP", "Iboundji Creek" = "TP", "Bambomo Creek" = "BP",
           "Ipassa Creek" = "TP", "Bale Creek" = "TP")
creeks_use <- intersect(CREEK_ROWS, intersect(rownames(diet_prop), rownames(menu_prop)))

long_tier <- function(mat, tier) {
  m <- as.data.frame(mat); m$creek <- rownames(m)
  tidyr::pivot_longer(m, -creek, names_to = "taxon", values_to = "prop") %>%
    mutate(tier = tier)
}
paired <- bind_rows(long_tier(diet_prop[creeks_use, , drop = FALSE], "Diet"),
                    long_tier(menu_prop[creeks_use, , drop = FALSE], "Menu"))

# top-N taxa across BOTH tiers; rest -> Other
topN <- paired %>% group_by(taxon) %>% summarise(mu = mean(prop), .groups = "drop") %>%
  arrange(desc(mu)) %>% slice_head(n = 12) %>% pull(taxon)
paired <- paired %>%
  mutate(taxon_disp = ifelse(taxon %in% topN, taxon, "Other"),
         taxon_disp = factor(taxon_disp, levels = c(topN, "Other")),
         creek_lab = factor(creek_wave_label(creek, MORPH[creek]),
                            levels = creek_wave_label(creeks_use, MORPH[creeks_use])),
         tier = factor(tier, levels = c("Diet", "Menu")))

# palette: the fixed house menu-grain map (orders + families), Other grey
pal_menu <- house_taxon_colors(c(topN, "Other"), map = MENU_COLORS)

panelA <- ggplot(paired, aes(tier, prop, fill = taxon_disp)) +
  geom_col(width = 0.8, colour = "grey35", linewidth = lw(0.2)) +
  facet_wrap(~ creek_lab, nrow = 1) +
  scale_fill_manual(values = pal_menu, name = "Prey taxon (menu grain)", drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative abundance") +
  theme_house(grid = "none") +
  guides(fill = guide_legend(nrow = 2, title.position = "top"))

# ---------------------------------------------------------------------------
# Panel B — passive-sampling null (two-sided), full + Chironomidae-excluded
# ---------------------------------------------------------------------------
configs <- list(list(psn = 1, drop = NULL),  list(psn = 1, drop = "Chironomidae"),
                list(psn = 2, drop = NULL),  list(psn = 2, drop = "Chironomidae"))
null_long <- list(); obs_rows <- list()
for (cf in configs) {
  psr <- get(paste0("ps", cf$psn))
  res <- run_passive_null(psr, dn, menu_prop, meta_canon, paste0("PS", cf$psn),
                          drop_taxa = cf$drop, NSIM = NSIM_NULL, seed = RERUN_SEED)
  lab <- sprintf("%s · %s", PRIMER_LABELS[[paste0("PS", cf$psn)]],
                 ifelse(is.null(cf$drop), "full menu", "Chironomidae excluded"))
  row <- res$row; row$cell <- lab
  null_long[[lab]] <- data.frame(cell = lab, sim = res$sim)
  obs_rows[[lab]] <- row
}
null_df <- bind_rows(null_long)
obs_df  <- bind_rows(obs_rows)
obs_df$cell <- factor(obs_df$cell, levels = names(null_long))
null_df$cell <- factor(null_df$cell, levels = names(null_long))

# grey band = central 95% of the null; black line = observed (caption explains)
panelB <- ggplot(null_df, aes(sim)) +
  geom_rect(data = obs_df, aes(xmin = null_lo, xmax = null_hi, ymin = -Inf, ymax = Inf),
            fill = "grey50", alpha = 0.12, inherit.aes = FALSE) +
  geom_histogram(bins = 30, fill = NULL_FILL, colour = "white", linewidth = lw(0.2)) +
  geom_vline(data = obs_df, aes(xintercept = observed_R2),
             colour = OBS_COLOR, linewidth = lw(0.75)) +
  facet_wrap(~ cell, ncol = 2, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Waveform marginal R² (menu grain)", y = "Number of simulations") +
  theme_house()

fig6 <- (panelA / panelB) +
  plot_layout(heights = c(1, 1.15), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() & theme(legend.position = "bottom")
save_house(fig6, "Fig6_convergence", width = W_FULL, height = 180)

cat("\n=== Figure 7 observed vs null (caption values; should match stage10_3_passive_null.csv) ===\n")
print(obs_df[, c("cell","observed_R2","null_lo","null_hi","p_two","direction")])
cat("\nManuscript Figure 7 written to", FIG_DIR, "\n")
