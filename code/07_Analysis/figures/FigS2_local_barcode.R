# ============================================================================
# Figure S2 — Local barcode vs public-reference contribution (clean barcodes only)
# ============================================================================
# Recomputes the local-vs-public reference contribution from the master table
# written by diagnostics/04_local_barcode_contribution.Rmd (01_asv_database_hits.csv),
# with the contamination-scan result (diagnostics/refdb_contamination_scan.R) applied:
# Caenidae LOCAL ASVs whose reference barcode is NOT classified "clean"
# (refdb_contamination/caenidae_barcode_classification.tsv; verdict
# GATED_RECOVERABLE, 64/87 clean) are DROPPED before recomputing coverage.
#
# Panel A: per-family read contribution, Local vs public (COInr), both primer
#          sets, top prey families; local-only families flagged.
# Panel B: same at ASV grain.
# Table-only; no core_setup needed.
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): full width (170 mm). Public COInr is a
# neutral grey, local barcodes a non-waveform green; families roman.
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages(library(patchwork))
root <- FIG_ROOT

hits <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/local_barcode_contribution/tables/01_asv_database_hits.csv"),
  show_col_types = FALSE)

# ---- contamination fix: drop non-clean Caenidae local barcodes --------------
caen <- readr::read_tsv(
  file.path(root, "output_data/07_Analysis/refdb_contamination/caenidae_barcode_classification.tsv"),
  show_col_types = FALSE)
noncleaan <- unique(caen$seqID[caen$classification != "clean"])
drop_mask <- hits$Family == "Caenidae" & hits$Source == "Local" & hits$Ref_ID %in% noncleaan
cat(sprintf("Contamination fix: dropping %d Caenidae local ASV hits (non-clean barcodes)\n",
            sum(drop_mask, na.rm = TRUE)))
hits_clean <- hits[!(drop_mask %in% TRUE), ]

# ---- per-family Local vs public contribution -------------------------------
fam_contrib <- function(df) {
  df %>% filter(!is.na(Family)) %>%
    mutate(Source = ifelse(Source == "Local", "Local barcodes", "Public (COInr)")) %>%
    group_by(Primer_Set, Family, Source) %>%
    summarise(Reads = sum(Total_Reads, na.rm = TRUE), ASVs = n(), .groups = "drop")
}
fc <- fam_contrib(hits_clean)

# top families by total reads across both primer sets
top_fams <- fc %>% group_by(Family) %>% summarise(tot = sum(Reads), .groups = "drop") %>%
  arrange(desc(tot)) %>% slice_head(n = 14) %>% pull(Family)
fc <- fc %>% filter(Family %in% top_fams) %>%
  mutate(Family = factor(Family, levels = rev(top_fams)),
         Primer_Set = factor(Primer_Set, levels = c("PS1", "PS2")),
         Source = factor(Source, levels = c("Public (COInr)", "Local barcodes")))

# local-only families (public contributes 0 reads) for flagging
local_only <- fc %>% group_by(Primer_Set, Family) %>%
  summarise(local_frac = sum(Reads[Source == "Local barcodes"]) / sum(Reads),
            .groups = "drop") %>% filter(local_frac > 0.999)

src_cols <- c("Public (COInr)" = "grey65", "Local barcodes" = "#117733")

mk_panel <- function(df, yvar, xlab, family_labels = TRUE) {
  p <- ggplot(df, aes(x = .data[[yvar]], y = Family, fill = Source)) +
    geom_col(position = "fill", width = 0.75, colour = "white", linewidth = lw(0.25)) +
    facet_wrap(~ Primer_Set, nrow = 1, labeller = as_labeller(PRIMER_LABELS)) +
    scale_fill_manual(values = src_cols, name = "Reference") +
    scale_x_continuous(labels = function(x) 100 * x, breaks = c(0, 0.5, 1),
                       expand = c(0, 0)) +
    labs(x = xlab, y = NULL) +
    theme_house(grid = "none") +
    theme(panel.spacing.x = unit(5, "mm"))
  # Panel B shares panel A's family rows; its family labels would repeat A's.
  if (!family_labels) p <- p + theme(axis.text.y = element_blank())
  p
}

panelA <- mk_panel(fc, "Reads", "Share of family reads (%)")
panelB <- mk_panel(fc, "ASVs", "Share of family ASVs (%)", family_labels = FALSE)

figS2 <- panelA + panelB +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom") & tag_house()
save_house(figS2, "FigS2_local_barcode", width = W_FULL, height = 80)

# report the headline claims (post-fix)
overall <- hits_clean %>% filter(!is.na(Family)) %>%
  group_by(Primer_Set, Source) %>% summarise(Reads = sum(Total_Reads), ASVs = n(), .groups = "drop") %>%
  group_by(Primer_Set) %>% mutate(pct_reads = 100 * Reads / sum(Reads))
cat("\n=== overall local vs public (post contamination fix) ===\n"); print(as.data.frame(overall))
chir <- fc %>% filter(Family == "Chironomidae", Source == "Local barcodes")
cat("\nLocal-only families (>99.9% local):\n"); print(as.data.frame(local_only))
cat("\nFigure S2 written to", FIG_DIR, "\n")
