# ============================================================================
# Manuscript Figure 5 — P. kingsleyae dietary landscape across four creeks (6-panel)
# (FIG_MS_MAP in _figure_theme.R). Also writes Figures S4, S6 and S8.
# ============================================================================
# Mirrors the Balé figure (Figure 3, Fig4_bale_landscape.R) panel for panel, so
# the two main-text figures can be read side by side:
#
#            PS1        PS2
#   comp      A          D    one stacked bar per FISH, faceted by creek
#   dissim    B          E    within- vs between-creek pairs, FAMILY grain
#   effect    C          F    marginal PERMANOVA R2, BOTH grains
#
# Rows are primer sets (PS1 top, PS2 bottom), labelled in a narrow left column.
# Figure 5 is one species across four creeks; Figure 3 is five species within one
# creek. Same panel grammar, same family colours, same grains, opposite contrast.
#
# Design choices:
#   * the four CORE creeks only -- the B/E and C/F statistics are fit on the
#     core design, and the 9 Balé P. kingsleyae are already a facet of
#     Figure 3 ("Par. kingsle. (TP)");
#   * the effect-size panels show BOTH grains: family grain alone would conceal
#     that ASV distances run systematically higher (0.87-1.00 vs 0.51-0.74), and
#     the grain discordance in body size is a finding rather than a defect;
#   * the Waveform_Type term is dropped from C/F because it is ALIASED (0 df):
#     each core creek is monomorphic, so creek absorbs it entirely.
#
# CREEK is also dropped from C/F, and this is the one place the figure is not a
# literal copy of Figure 3 (which keeps its Species term on the same axis as the
# covariates). Creek takes R2 = 0.142/0.115 at PS1 and 0.061/0.094 at PS2,
# against covariates spanning 0.008-0.029; on one axis the three fish-level
# traits collapse into an unreadable cluster at zero. It is carried by B/E, where
# the between-creek comparison belongs, and stated in the caption.
#
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): built at print size
# (170 mm), no titles, subtitles or statistics on the panels. The separation
# statistics (between/within ratio, silhouette), the creek R2, the waveform
# note and the decision-rule outcome live in the caption; this script prints
# the values at the end so the caption can quote them.
#
# Division of labour with 04_population_contrast.Rmd:
#   * the PERMANOVA is EXPENSIVE (9999 permutations) -- read it from
#     marginal_permanova.csv, never refit it here;
#   * the separation statistics and distance classes are pure functions of the
#     distance matrix (no permutations, no seed) -- recomputed here, then checked
#     against the Rmd's CSVs when those exist.
#
# Sources core_setup.R (ps1 / ps2 + the object-layer helpers).
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(patchwork)
})
root <- FIG_ROOT

message("Sourcing core_setup.R (~1-2 min)...")
source(file.path(root, "code/07_Analysis/core_setup.R"))

N_TOP_FAMILIES <- 15L                        # match Figure 3's legend density
COVARS         <- c("Sex", "body_size", "Parasite")
STAGE_TABLES   <- file.path(root, "output_data", "07_Analysis",
                            "population_contrast", "tables")

GRAIN_LEVELS <- c("Family", "ASV")
# The four core creeks, north to south (Mengono BP, Iboundji TP, Bambomo BP,
# Ipassa TP). Named PK_CREEKS so the theme's CREEK_ORDER is not shadowed.
PK_CREEKS    <- CORE_CREEKS
stopifnot(identical(creek_name(PK_CREEKS), head(CREEK_ORDER, 4)))

# ---- object construction ---------------------------------------------------
# Call the CANONICAL builder for the stats objects. pk_core_model_ps() applies
# the grain filter BEFORE the complete-case prune, and for the ASV grain that
# ordering matters: track_A_filter() computes its prevalence and read floors over
# whatever sample set it is handed, so filtering after the prune yields a
# different taxa set. Do NOT "tidy" this the way Figure 3's prepare_bale_base()
# does -- Balé can, because its filter runs on an already-pruned object.
grain_objs <- lapply(list(PS1 = ps1, PS2 = ps2), function(ps)
  list(Family = pk_core_model_ps(ps, "family"),
       ASV    = pk_core_model_ps(ps, "asv")))

# Bar-panel object. family_glom() prunes taxa and never samples, so this sample
# set is identical to the family-grain model's -- asserted below.
# tax_glom(NArm = FALSE), not family_glom(): keeping the unassigned-family reads
# in the grey "Other" band makes that grey mean the same thing here as in Figure 3.
pk_bars_ps <- function(ps) {
  psx <- subset_pk_core(ps)
  psx <- complete_cases_ps(psx, MODEL_VARS)
  psx <- prune_taxa(taxa_sums(psx) > 0, psx)
  tax_glom(psx, taxrank = "Family", NArm = FALSE)
}
bars <- list(PS1 = pk_bars_ps(ps1), PS2 = pk_bars_ps(ps2))

for (psn in c("PS1", "PS2")) {
  nb <- nsamples(bars[[psn]]); nm <- nsamples(grain_objs[[psn]]$Family)
  if (nb != nm)
    stop(sprintf("%s: bar panel has %d fish, family-grain model has %d.", psn, nb, nm))
}

model_meta <- function(ps) {
  sd <- meta_df(ps)
  sd$creek <- factor(sd$creek); sd$Sex <- factor(sd$Sex)
  sd$Waveform_Type <- factor(sd$Waveform_Type)
  sd$body_size <- as.numeric(sd$body_size)
  sd
}

# ---- creek labelling -------------------------------------------------------
# "Mengono (BP)" (creek_wave_label) -- the same shape Figure 3 uses for species
# ("Mar. moori (BP)"). Waveform is READ from the metadata, never hard-coded:
# each core creek is monomorphic (Section 4.1), so a hard-coded map would
# silently survive a metadata correction that changed it.
creek_labeller <- function(ps_list) {
  md <- bind_rows(lapply(ps_list, function(ps)
    meta_df(ps)[, c("creek", "Waveform_Type")]))
  md <- md[md$creek %in% PK_CREEKS, , drop = FALSE]
  tab <- unique(md)
  multi <- names(which(table(tab$creek) > 1))
  if (length(multi))
    stop(sprintf("creek_labeller(): creek(s) not monomorphic for waveform: %s",
                 paste(multi, collapse = ", ")))
  wf <- setNames(as.character(tab$Waveform_Type), tab$creek)
  setNames(creek_wave_label(PK_CREEKS, wf[PK_CREEKS]), PK_CREEKS)
}
creek_labs <- creek_labeller(bars)
message("  creek facets: ", paste(creek_labs, collapse = " | "))

# ---- family palette --------------------------------------------------------
# POOL the two primer sets and then take the top n -- a union of two top-n lists
# yields up to 2n families and overflows the legend. Figure 3 pools for this reason.
get_top_families <- function(ps_list, n_top = N_TOP_FAMILIES) {
  ab <- lapply(ps_list, function(ps) {
    cl  <- clean_family_name(as.data.frame(tax_table(ps))$Family)
    rel <- transform_sample_counts(ps, function(x) x / sum(x))
    om  <- as.matrix(otu_table(rel)); if (!taxa_are_rows(rel)) om <- t(om)
    ft  <- tapply(rowSums(om) / nsamples(rel), cl, sum)
    data.frame(fam = names(ft), mu = as.numeric(ft), stringsAsFactors = FALSE)
  })
  bind_rows(ab) %>% filter(!is.na(fam)) %>%
    group_by(fam) %>% summarise(mu = mean(mu), .groups = "drop") %>%
    arrange(desc(mu)) %>% slice_head(n = n_top) %>% pull(fam)
}
top_families <- get_top_families(bars)

# Prey-family colours: the fixed house map (FAMILY_COLORS), so a family keeps its
# colour in every figure. A family missing from the map warns; add it there.
pal <- house_taxon_colors(c(top_families, "Other"))

# ---- separation stats + distance classes (recomputed; no permutations) -----
sep_rows <- list(); pair_rows <- list()
for (ps_name in c("PS1", "PS2")) {
  for (glab in GRAIN_LEVELS) {
    psx <- grain_objs[[ps_name]][[glab]]
    if (nsamples(psx) < 12) next
    dmat <- diet_dist(psx, "bray")
    md   <- model_meta(psx)[labels(dmat), , drop = FALSE]

    s <- creek_separation(dmat, md, site_col = "creek")$summary
    s$PrimerSet <- ps_name; s$Grain <- glab
    sep_rows[[paste(ps_name, glab)]] <- s

    p <- pairwise_distance_classes(dmat, md, site_col = "creek",
                                   group_col = "Waveform_Type",
                                   unit_label = "creek")
    p$PrimerSet <- ps_name; p$Grain <- glab
    pair_rows[[paste(ps_name, glab)]] <- p
  }
}
separation_tab <- do.call(rbind, sep_rows);  rownames(separation_tab) <- NULL
dclass_pairs   <- do.call(rbind, pair_rows); rownames(dclass_pairs)   <- NULL

# Cross-check against the Rmd's CSV when it exists. These are pure
# functions of the distance matrix, so any mismatch means the two are looking at
# DIFFERENT objects -- worth shouting about rather than quietly plotting.
#
# Stage 04 writes lowercase primerset/grain ("family"/"asv"); stage 03 writes
# capitalised PrimerSet/Grain. This script normalises on read.
norm_cells <- function(df) {
  df$Grain <- factor(dplyr::recode(tolower(df$grain), family = "Family", asv = "ASV"),
                     levels = GRAIN_LEVELS)
  df$PrimerSet <- factor(df$primerset, levels = c("PS1", "PS2"))
  df
}
sep_csv <- file.path(STAGE_TABLES, "creek_separation.csv")
if (file.exists(sep_csv)) {
  ref <- norm_cells(readr::read_csv(sep_csv, show_col_types = FALSE))
  cmp <- separation_tab %>%
    mutate(Grain = factor(Grain, levels = GRAIN_LEVELS)) %>%
    inner_join(ref, by = c("PrimerSet", "Grain"), suffix = c("", "_rmd"))
  d <- max(abs(cmp$mean_silhouette - cmp$mean_silhouette_rmd), na.rm = TRUE)
  if (is.finite(d) && d > 1e-8)
    warning(sprintf("separation stats differ from %s (max |d| = %.2g)", sep_csv, d))
  else message("  separation stats match the Rmd CSV")
} else {
  message("  NOTE: ", basename(sep_csv), " absent; using recomputed values ",
          "(knit 04_population_contrast.Rmd to generate the tables)")
}

# ---- distance-class display ------------------------------------------------
# pairwise_distance_classes() levels, in house order (within, between same
# waveform, between different waveform), mapped to house colours and to legend
# labels. The factor itself is untouched; only the key text changes.
CLASS_LEVELS <- levels(dclass_pairs$class)
stopifnot(length(CLASS_LEVELS) == 3, grepl("^within", CLASS_LEVELS[1]),
          grepl("same waveform$", CLASS_LEVELS[2]),
          grepl("diff waveform$", CLASS_LEVELS[3]))
CLASS_COLS   <- distclass_colors(CLASS_LEVELS)
CLASS_LABELS <- setNames(c("Within creek",
                           "Between creeks,\nsame waveform",
                           "Between creeks,\ndifferent waveform"), CLASS_LEVELS)

# ---- Panels A / D : per-individual prey composition ------------------------
melt_perfish <- function(ps_family) {
  rel <- transform_sample_counts(ps_family, function(x) x / sum(x))
  m <- psmelt(rel)
  fam <- clean_family_name(m$Family)
  m$Family_display <- factor(
    ifelse(!is.na(fam) & fam %in% top_families, fam, "Other"),
    levels = c(top_families, "Other"))
  m <- m[m$creek %in% PK_CREEKS, ]
  m$creek_lab <- factor(creek_labs[as.character(m$creek)],
                        levels = unname(creek_labs[PK_CREEKS]))
  m$Sample <- factor(as.character(m$Sample),
                     levels = sort(unique(as.character(m$Sample))))
  m
}
# A family abundant in only ONE primer set would render an empty legend key in
# whichever panel carries the legend. Add invisible zero-abundance rows.
ensure_levels <- function(m) {
  need <- setdiff(levels(m$Family_display), unique(as.character(m$Family_display)))
  if (length(need)) {
    tmpl <- m[1, , drop = FALSE]
    m <- rbind(m, do.call(rbind, lapply(need, function(f) {
      r <- tmpl
      r$Family_display <- factor(f, levels = levels(m$Family_display))
      r$Abundance <- 0
      r
    })))
  }
  m
}
# Strips on two lines, "Mengono" over "(BP)": at 170 mm the 10-13-fish facets
# are ~9-12 mm wide and a one-line "Mengono (BP)" needs ~16 mm at 7 pt. Plain
# weight, as in Figure 3's species strips.
creek_strip <- as_labeller(function(x) sub(" (", "\n(", x, fixed = TRUE))
bars_panel <- function(m) {
  ggplot(m, aes(x = Sample, y = Abundance, fill = Family_display)) +
    geom_col(position = "stack", width = 1) +
    facet_grid(~ creek_lab, scales = "free_x", space = "free_x",
               labeller = creek_strip) +
    scale_fill_manual(values = pal, name = "Prey family", drop = FALSE,
                      na.value = OTHER_COLOR) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    labs(x = NULL, y = "Relative abundance") +
    theme_house(grid = "none") +
    theme(axis.text.x = element_blank(),
          panel.spacing = unit(0.8, "mm"),
          strip.text = element_text(face = "plain", lineheight = 0.95,
                                    margin = margin(0.3, 0, 0.3, 0, "mm"))) +
    guides(fill = guide_legend(nrow = 4, byrow = TRUE, order = 1,
                               title.position = "top",
                               override.aes = list(colour = "grey35",
                                                   linewidth = lw(0.25))))
}

# ---- Panels B / E : pairwise dissimilarity, FAMILY grain -------------------
# Used instead of a PCoA. Three classes carry both questions in one picture with no
# projection: the creeks are distinct only insofar as "within" sits to the LEFT
# of the two "between" curves, and waveform organises them only if the two
# "between" curves separate.
#
# FAMILY GRAIN ONLY, density. At ASV grain a kernel density is the wrong
# estimator (10-17% of pairs sit at exactly Bray = 1.0, which
# renders as a delta spike, flattens the within-creek curve onto the axis, and
# gives the spike a height that is a bandwidth artifact rather than a quantity),
# and an ECDF, while correct, spends a main-figure panel on a result that two
# numbers state better -- see the supplement below. At family grain there is no
# point mass (0% at 1.0) so the density is a valid estimator, and it is the only
# rendering that shows the within-creek distribution is BIMODAL, which is a real
# feature of these fish.
#
# The grain comparison is not lost: panels C/F show all four primer-set x
# grain cells, and the ASV distances go to Figure S6 (Fig3S_asv_distances).
#
# The separation stats (between/within, silhouette) go in the caption, not on
# the panel; they are printed at the end of this script.
dist_panel <- function(dd) {
  dd <- dd %>% filter(Grain == "Family")
  if (!nrow(dd)) stop("dist_panel(): no family-grain rows")
  med <- dd %>% group_by(class) %>% summarise(m = median(d), .groups = "drop")

  ggplot(dd, aes(x = d, color = class, fill = class)) +
    geom_density(alpha = 0.18, linewidth = lw(0.5), adjust = 1.1) +
    geom_vline(data = med, aes(xintercept = m, color = class),
               linetype = "dashed", linewidth = lw(0.4), show.legend = FALSE) +
    scale_color_manual(values = CLASS_COLS, labels = CLASS_LABELS, name = "Fish pairs") +
    scale_fill_manual(values = CLASS_COLS, labels = CLASS_LABELS, name = "Fish pairs") +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    # One 0-1 view in B and E (as C/F share one R2 range), so the two rows
    # compare by position. A view limit only: the density is computed as before.
    coord_cartesian(xlim = c(0, 1)) +
    labs(x = LAB_BRAY, y = "Density") +
    theme_house() +
    guides(color = guide_legend(ncol = 1, order = 2),
           fill  = guide_legend(ncol = 1, order = 2))
}

# ---- Supplement : ASV-grain distances, as ECDF -----------------------------
# ECDF, not density: at ASV grain the point mass at exactly 1.0 makes a KDE
# meaningless (see above). The ECDF is exact for a point mass, and the jump at
# x = 1 is itself the readable quantity.
#
# SHARED-TAXON COUNTS are what a reader can actually interpret alongside it.
# Bray-Curtis is abundance-weighted -- for proportions it is 1 minus the shared
# abundance overlap -- so a pair at 0.99 shares 1% of its diet BY READS and may
# still hold several taxa in common. "0.99" does not mean "share nothing"; only
# the mass at exactly 1.0 does. The counts go in the supplement caption (printed
# at the end of this script), not on the panel.
shared_taxa_stats <- function(psx, site_col = "creek") {
  m <- as(otu_table(psx), "matrix"); if (taxa_are_rows(psx)) m <- t(m)
  md <- meta_df(psx)[rownames(m), , drop = FALSE]
  site <- as.character(md[[site_col]])
  n <- nrow(m); ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  sh <- mapply(function(i, j) sum(m[i, ] > 0 & m[j, ] > 0), ij[, 1], ij[, 2])
  same <- site[ij[, 1]] == site[ij[, 2]]
  data.frame(
    grp = c("within creek", "between creek"),
    med_shared = c(median(sh[same]), median(sh[!same])),
    pct_zero   = c(100 * mean(sh[same] == 0), 100 * mean(sh[!same] == 0)))
}
shared_tab <- bind_rows(lapply(c("PS1", "PS2"), function(psn)
  cbind(PrimerSet = psn, shared_taxa_stats(grain_objs[[psn]]$ASV))))

asv_supp_panel <- function(ps_name) {
  dd <- dclass_pairs %>% filter(PrimerSet == ps_name, Grain == "ASV") %>%
    mutate(row = PRIMER_LABELS[[ps_name]])
  med <- dd %>% group_by(class) %>% summarise(m = median(d), .groups = "drop")

  ggplot(dd, aes(x = d, color = class)) +
    stat_ecdf(linewidth = lw(0.5)) +
    geom_vline(data = med, aes(xintercept = m, color = class),
               linetype = "dashed", linewidth = lw(0.4), show.legend = FALSE) +
    facet_wrap(~ row) +
    scale_color_manual(values = CLASS_COLS, labels = CLASS_LABELS, name = "Fish pairs") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    # one x view for both primer sets (view limit only)
    coord_cartesian(xlim = c(min(dclass_pairs$d[dclass_pairs$Grain == "ASV"]), 1)) +
    labs(x = LAB_BRAY, y = "Cumulative fraction of pairs") +
    theme_house()
}

# ---- Panels C / F : marginal PERMANOVA R2, both grains ---------------------
# Read from the Rmd's CSV -- never refit. Waveform is OMITTED: aliased at 0 df.
# Creek is OMITTED: R2 an order of magnitude larger, stated in the caption.
perm_csv <- file.path(STAGE_TABLES, "marginal_permanova.csv")
if (!file.exists(perm_csv))
  stop("missing ", perm_csv, " -- knit code/07_Analysis/04_population_contrast.Rmd first")
# Staleness guard. The PERMANOVA CSV is produced by knitting 04; the metadata it
# was fitted against can be corrected afterwards by re-running the preflight. If
# that happened, panels C/F would show one version of the data while A/B/D/E show
# another -- an inconsistency invisible in the rendered figure. Compare mtimes.
canon_path <- file.path(root, "output_data", "07_Analysis", "canonical_metadata.tsv")
if (file.exists(canon_path) &&
    file.mtime(canon_path) > file.mtime(perm_csv)) {
  warning(sprintf(paste0(
    "STALE: %s is older than canonical_metadata.tsv (%s vs %s).\n",
    "  Panels C/F would be fitted against superseded metadata while A/B/D/E are not.\n",
    "  Re-knit code/07_Analysis/04_population_contrast.Rmd, then re-run this script."),
    basename(perm_csv), format(file.mtime(perm_csv), "%Y-%m-%d %H:%M"),
    format(file.mtime(canon_path), "%Y-%m-%d %H:%M")), call. = FALSE, immediate. = TRUE)
}
perm_all <- norm_cells(readr::read_csv(perm_csv, show_col_types = FALSE))
perm <- perm_all %>%
  filter(term %in% COVARS, !is.na(R2)) %>%
  mutate(Trait = recode(term, body_size = "Body size", Parasite = "Parasitism"),
         Sig = !is.na(`Pr(>F)`) & `Pr(>F)` < 0.05)
trait_order <- perm %>% group_by(Trait) %>%
  summarise(m = mean(R2), .groups = "drop") %>% arrange(m) %>% pull(Trait)
perm$Trait <- factor(perm$Trait, levels = trait_order)
# ONE x range across C and F. With per-panel ranges the same R2 lands at
# different x positions in the two rows, which invites a false read of a
# primer-set difference that is really just a rescaled axis. Deliberately NOT
# shared with Figure 3, whose R2_MAX is ~0.2: a shared range would render this
# panel as four dots on the axis.
R2_MAX <- max(perm$R2, na.rm = TRUE) * 1.18

# The pre-specified decision rule (04, Section 4.5): reported in the caption,
# printed at the end of this script.
rule_csv <- file.path(STAGE_TABLES, "trait_decision_rule.csv")
rule_tab <- if (file.exists(rule_csv))
  readr::read_csv(rule_csv, show_col_types = FALSE) else NULL

# Grain by shape (Family circle, ASV square), significance by fill (black =
# p < 0.05, white = not; the caption states the threshold), outline black. The
# row is the primer set, so no hue and no primer-set shape.
r2_panel <- function(ps_name) {
  dd <- perm %>% filter(PrimerSet == ps_name)
  ggplot(dd, aes(x = R2, y = Trait, group = Grain)) +
    geom_point(aes(shape = Grain, fill = Sig), colour = OBS_COLOR,
               # stroke 0.35 draws a 0.5-pt outline (lwd = stroke * .stroke / 2)
               size = 2.2, stroke = 0.35,
               position = position_dodge(width = 0.5, orientation = "y",
                                         reverse = TRUE)) +
    scale_shape_manual(values = GRAIN_SHAPES, name = "Grain", drop = FALSE) +
    scale_fill_manual(values = SIG_FILL, name = "PERMANOVA", drop = FALSE,
                      breaks = c("TRUE", "FALSE"),
                      labels = c(`TRUE` = "Significant", `FALSE` = "Not significant")) +
    # limits = c(0, NA): starting at the smallest value present would visually
    # inflate differences between R2 values that are all near zero.
    # Zero tick as "0": four "0.00"-width labels touch at this panel width.
    scale_x_continuous(limits = c(0, R2_MAX), n.breaks = 4,
                       labels = function(x) ifelse(x == 0, "0", format(x, trim = TRUE)),
                       expand = expansion(mult = c(0.04, 0.02))) +
    labs(x = paste0(LAB_R2_MARGINAL, "\n(creek-controlled)"), y = NULL) +
    theme_house(grid = "x") +
    # Fill encodes SIGNIFICANCE, so the Grain key draws OPEN -- a solid key
    # would read as "these categories are significant".
    guides(shape = guide_legend(order = 3, ncol = 1,
                                override.aes = list(fill = "white", size = 2.2)),
           fill  = guide_legend(order = 4, ncol = 1,
                                override.aes = list(shape = 21, size = 2.2)))
}

# ---- assemble --------------------------------------------------------------
mA <- ensure_levels(melt_perfish(bars$PS1))
mD <- ensure_levels(melt_perfish(bars$PS2))

panelA <- bars_panel(mA)
panelB <- dist_panel(dclass_pairs %>% filter(PrimerSet == "PS1"))
panelC <- r2_panel("PS1")
panelD <- bars_panel(mD)
panelE <- dist_panel(dclass_pairs %>% filter(PrimerSet == "PS2"))
panelF <- r2_panel("PS2")

# Row labels in a narrow left column; ignore_tag keeps the A-F sequence on the
# data panels. One flat 4 x 2 grid, so columns align across the rows. Same
# widths as Figure 3 so the two figures read panel for panel.
row_label <- function(ps) wrap_elements(full = label_panel(PRIMER_LABELS[[ps]]),
                                        ignore_tag = TRUE)
fig3 <- wrap_plots(row_label("PS1"), panelA, panelB, panelC,
                   row_label("PS2"), panelD, panelE, panelF,
                   ncol = 4, byrow = TRUE) +
  plot_layout(widths = unit(c(4, 2.3, 1, 0.95), c("mm", "null", "null", "null")),
              guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() &
  # Tags inside each plot's top-left corner (the empty strip row), not in an
  # added margin column: that column costs ~10 mm of width across the row.
  theme(plot.tag.location = "plot") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.box.just = "top", legend.title.position = "top",
        legend.spacing.x = unit(4, "mm"))

save_house(fig3, "Fig3_pk_landscape", width = W_FULL, height = 150)

# Supplement (Figure S6): the ASV-grain distances that B/E do not carry.
supp_asv <- (asv_supp_panel("PS1") | asv_supp_panel("PS2")) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() &
  theme(legend.position = "bottom", plot.tag.location = "plot") &
  guides(color = guide_legend(nrow = 1))
save_house(supp_asv, "Fig3S_asv_distances", width = W_FULL, height = 75)

# ---- values for the captions -------------------------------------------------
cat("\nManuscript Figure 5 written to", FIG_DIR, "\n")
cat(sprintf("Creeks (%d): %s\n", length(creek_labs),
            paste(creek_labs, collapse = ", ")))
cat(sprintf("Fish: PS1 = %d, PS2 = %d\n",
            nsamples(grain_objs$PS1$Family), nsamples(grain_objs$PS2$Family)))
cat(sprintf("Families (%d): %s\n", length(top_families),
            paste(top_families, collapse = ", ")))
cat("\nSeparation (B/E caption uses the Family rows):\n")
print(separation_tab %>%
        transmute(PrimerSet, Grain,
                  nn = round(nn_concordance, 3), base = round(nn_baseline, 3),
                  sil = round(mean_silhouette, 3),
                  bw = round(between_within, 3)))
cat("\nMedian pairwise Bray-Curtis by class (dashed lines in B/E and Figure S6):\n")
print(dclass_pairs %>% group_by(PrimerSet, Grain, class) %>%
        summarise(n_pairs = n(), median = round(median(d), 3),
                  pct_at_1 = round(100 * mean(d == 1), 1), .groups = "drop"))
cat("\nMarginal PERMANOVA plotted in C/F (filled = p < 0.05):\n")
print(perm %>% transmute(PrimerSet, Grain, Trait, R2 = round(R2, 3),
                         p = `Pr(>F)`, Sig) %>% arrange(PrimerSet, Trait, Grain))
cat("\nNot plotted in C/F -- creek (R2 too large for the axis) and waveform (0 df):\n")
print(perm_all %>% filter(term %in% c("creek", "Waveform_Type")) %>%
        transmute(PrimerSet, Grain, term, Df, R2 = round(R2, 3), p = `Pr(>F)`))
if (!is.null(rule_tab)) {
  cat("\nPre-specified decision rule (trait_decision_rule.csv):\n")
  print(rule_tab)
}
cat("\nShared ASVs per pair (Figure S6 caption):\n")
print(shared_tab)

# ============================================================================
# Supplement: ordination (Figure S4) and alpha diversity (Figure S8, Table S15)
# Both use the ASV-grain MODEL object (grain_objs$PSx$ASV:
# four core creeks, Track A floor, complete cases), the same fish Table 2 and
# Figure 5 use, so the supplement describes the fish the statistics are fit on.
# ============================================================================

# ---- Figure S4: PCoA, a diagnostic ------------------------------------------
# Axis shares use the POSITIVE eigenvalues as denominator, as
# ordination_fidelity() does, so the caption's two-axis share and r are the
# values in ordination_fidelity.csv for the same cell (checked below).
PK_CREEK_SHAPES <- setNames(c(1, 2, 0, 5), creek_labs[PK_CREEKS])   # open shapes
pcoa_pk <- function(psn) {
  psA <- grain_objs[[psn]]$ASV
  d   <- diet_dist(psA, "bray")
  cm  <- cmdscale(d, k = 2, eig = TRUE)
  share <- 100 * cm$eig[1:2] / sum(cm$eig[cm$eig > 0])
  md  <- meta_df(psA)[labels(d), , drop = FALSE]
  df  <- data.frame(PC1 = cm$points[, 1], PC2 = cm$points[, 2],
                    Waveform = factor(md$Waveform_Type, levels = c("BP", "TP")),
                    Creek = factor(creek_labs[as.character(md$creek)],
                                   levels = creek_labs[PK_CREEKS]),
                    row = PRIMER_LABELS[[psn]])
  p <- ggplot(df, aes(PC1, PC2, colour = Waveform, shape = Creek)) +
    geom_point(size = 1.3, stroke = lw(0.6)) +
    facet_wrap(~ row) +
    scale_colour_waveform() +
    scale_shape_manual(values = PK_CREEK_SHAPES, name = "Creek") +
    coord_fixed() +
    labs(x = sprintf("PCo1 (%.1f %%)", share[1]),
         y = sprintf("PCo2 (%.1f %%)", share[2])) +
    theme_house()
  list(plot = p, fid = cbind(PrimerSet = psn, ordination_fidelity(d, k = 2)),
       share = share)
}
pk_pcoa <- lapply(c(PS1 = "PS1", PS2 = "PS2"), pcoa_pk)
supp_pcoa <- (pk_pcoa$PS1$plot | pk_pcoa$PS2$plot) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() &
  theme(legend.position = "bottom", plot.tag.location = "plot")
save_house(supp_pcoa, "Fig3S_pcoa", width = W_FULL, height = 90)

pk_fid <- bind_rows(lapply(pk_pcoa, `[[`, "fid"))
fid_csv <- file.path(STAGE_TABLES, "ordination_fidelity.csv")
if (file.exists(fid_csv)) {
  ref <- read.csv(fid_csv) %>% filter(grain == "asv")
  chk <- merge(pk_fid[, c("PrimerSet", "var_explained_k", "cor_pearson")],
               ref[, c("primerset", "var_explained_k", "cor_pearson")],
               by.x = "PrimerSet", by.y = "primerset", suffixes = c("", ".rmd"))
  if (nrow(chk) != 2 ||
      any(abs(chk$var_explained_k - chk$var_explained_k.rmd) > 1e-6) ||
      any(abs(chk$cor_pearson - chk$cor_pearson.rmd) > 1e-6))
    stop("Figure S4: ordination fidelity differs from ordination_fidelity.csv (asv rows).")
  message("  Figure S4 fidelity matches ordination_fidelity.csv (asv rows).")
}

# ---- Figure S8 + Table S15: alpha diversity -----------------------------------
# Methods: Shannon (with Simpson and Chao1) on the rarefied Track A ASV counts.
# Tests, each per primer set: sex (adults; Sex x size interaction first, then
# the nested F of Shannon ~ Sex + size against Shannon ~ size), body size
# (Shannon ~ size, all fish; Pearson r), parasitism (nested F of
# Shannon ~ parasitism + size against Shannon ~ size), and body size by
# parasitism (Mann-Whitney U). Waveform is not tested: it varies only between
# creeks, so a fish-level test would be pseudoreplicated; the creeks are
# summarised side by side instead (Figure S8, Table S15b).
# These are pure functions of the counts (no permutations, no seed).
# 04_population_contrast.Rmd Section 3 runs the same tests on the same object
# and writes pk_alpha_tests.csv; when that file exists it is checked here.
alpha_pk <- function(psn) {
  psA <- grain_objs[[psn]]$ASV
  div <- suppressWarnings(estimate_richness(psA, measures = c("Shannon", "Simpson", "Chao1")))
  if (!identical(rownames(div), make.names(sample_names(psA))))
    stop("alpha_pk(): estimate_richness rows do not match the sample order.")
  md <- meta_df(psA)[sample_names(psA), , drop = FALSE]
  data.frame(PrimerSet = psn, Sample = sample_names(psA),
             Shannon = div$Shannon, Simpson = div$Simpson, Chao1 = div$Chao1,
             creek = as.character(md$creek), Waveform = as.character(md$Waveform_Type),
             Sex = as.character(md$Sex), body_size = as.numeric(md$body_size),
             Parasite = as.character(md$Parasite), stringsAsFactors = FALSE)
}
pk_div <- bind_rows(lapply(c("PS1", "PS2"), alpha_pk))

pk_alpha_by_creek <- pk_div %>%
  mutate(creek = factor(creek, levels = PK_CREEKS)) %>%
  group_by(PrimerSet, creek, Waveform) %>%
  summarise(n = n(), Shannon_med = median(Shannon), Simpson_med = median(Simpson),
            Chao1_med = median(Chao1), .groups = "drop") %>%
  mutate(creek = creek_name(as.character(creek)))

nested_f <- function(reduced, full) {
  a <- anova(reduced, full)
  c(F = a$F[2], df1 = a$Df[2], df2 = a$Res.Df[2], p = a$`Pr(>F)`[2])
}
pk_alpha_tests <- bind_rows(lapply(c("PS1", "PS2"), function(psn) {
  dd <- pk_div %>% filter(PrimerSet == psn)
  dd$Parasite <- factor(dd$Parasite, levels = c("0", "1"))
  ad <- dd %>% filter(Sex %in% c("Male", "Female")) %>%
    mutate(Sex = factor(Sex, levels = c("Male", "Female")))
  inter <- nested_f(lm(Shannon ~ Sex + body_size, ad), lm(Shannon ~ Sex * body_size, ad))
  sexf  <- nested_f(lm(Shannon ~ body_size, ad), lm(Shannon ~ Sex + body_size, ad))
  sex_est <- coef(lm(Shannon ~ Sex + body_size, ad))[["SexFemale"]]
  size_lm <- lm(Shannon ~ body_size, dd)
  ct <- cor.test(dd$Shannon, dd$body_size)
  parf <- nested_f(lm(Shannon ~ body_size, dd), lm(Shannon ~ Parasite + body_size, dd))
  par_est <- coef(lm(Shannon ~ Parasite + body_size, dd))[["Parasite1"]]
  mw <- suppressWarnings(wilcox.test(body_size ~ Parasite, data = dd))
  data.frame(
    PrimerSet = psn,
    test = c("Sex x body size interaction (adults)",
             "Sex, controlling for body size (adults)",
             "Body size (all fish)",
             "Parasitism, controlling for body size (all fish)",
             "Body size by parasitism status (Mann-Whitney U)"),
    n = c(nrow(ad), nrow(ad), nrow(dd), nrow(dd), nrow(dd)),
    estimate = c(NA, sex_est, coef(size_lm)[["body_size"]], par_est, NA),
    statistic_name = c("F", "F", "r", "F", "W"),
    statistic = c(inter[["F"]], sexf[["F"]], unname(ct$estimate), parf[["F"]],
                  unname(mw$statistic)),
    df1 = c(inter[["df1"]], sexf[["df1"]], NA, parf[["df1"]], NA),
    df2 = c(inter[["df2"]], sexf[["df2"]], unname(ct$parameter), parf[["df2"]], NA),
    p = c(inter[["p"]], sexf[["p"]], ct$p.value, parf[["p"]], mw$p.value),
    stringsAsFactors = FALSE)
}))
write.csv(pk_alpha_by_creek, file.path(FIG_DIR, "Fig3S_alpha_by_creek.csv"), row.names = FALSE)
write.csv(pk_alpha_tests, file.path(FIG_DIR, "Fig3S_alpha_tests.csv"), row.names = FALSE)

rmd_alpha <- file.path(STAGE_TABLES, "pk_alpha_tests.csv")
if (file.exists(rmd_alpha)) {
  ref <- read.csv(rmd_alpha)
  chk <- merge(pk_alpha_tests[, c("PrimerSet", "test", "statistic", "p")],
               ref[, c("PrimerSet", "test", "statistic", "p")],
               by = c("PrimerSet", "test"), suffixes = c("", ".rmd"))
  if (nrow(chk) != nrow(pk_alpha_tests) ||
      any(abs(chk$statistic - chk$statistic.rmd) > 1e-6) ||
      any(abs(chk$p - chk$p.rmd) > 1e-6))
    stop("Table S15: alpha tests differ from pk_alpha_tests.csv written by 04_population_contrast.Rmd.")
  message("  alpha tests match pk_alpha_tests.csv.")
} else message("  pk_alpha_tests.csv absent (04_population_contrast.Rmd not knit): no cross-check.")

shannon_pk <- pk_div %>%
  mutate(Creek = factor(creek_labs[creek], levels = creek_labs[PK_CREEKS]),
         Waveform = factor(Waveform, levels = c("BP", "TP")),
         row = PRIMER_LABELS[PrimerSet])
supp_shannon <- ggplot(shannon_pk, aes(Creek, Shannon, fill = Waveform)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = lw(0.4)) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             size = 0.6, colour = "grey20") +
  facet_wrap(~ row) +
  scale_fill_waveform() +
  labs(x = NULL, y = "Shannon diversity") +
  theme_house(grid = "y")
save_house(supp_shannon, "Fig3S_shannon", width = W_FULL, height = 70)

cat("\nFigure S4 (PCoA) fidelity, ASV grain:\n")
print(pk_fid %>% transmute(PrimerSet, n_samples, two_axis_share = round(var_explained_k, 3),
                           r = round(cor_pearson, 3), neg_eig = round(neg_eig_fraction, 3)))
cat("\nTable S15b (alpha medians by creek):\n")
print(pk_alpha_by_creek %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nTable S15c (alpha tests):\n")
print(pk_alpha_tests %>% mutate(across(where(is.numeric), ~ signif(.x, 4))))
