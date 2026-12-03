# ============================================================================
# Manuscript Figure 3 — Balé Creek dietary landscape (6-panel, parallel to Figure 5)
# (FIG_MS_MAP in _figure_theme.R). Also writes Figures S3, S5 and S7.
# ============================================================================
# Mirrors the P. kingsleyae per-fish figure (Figure 5, Fig3_pk_landscape.R)
# panel for panel, so the two main-text figures can be read side by side:
#
#            PS1        PS2
#   comp      A          D    one stacked bar per FISH, faceted by species
#   dissim    B          E    within- vs between-species pairs, FAMILY grain
#   effect    C          F    marginal PERMANOVA R2, BOTH grains
#
# Rows are primer sets (PS1 top, PS2 bottom), labelled in a narrow left column.
#
# Design choices:
#   * composition is PER FISH, not summed per species -- species-summed bars
#     would collapse every individual into one column and hide the
#     inter-individual variation that ASV-resolution metabarcoding exists to show;
#   * the PCoA is a supplementary diagnostic (Figure S3); the main figure shows
#     full-space pairwise dissimilarity distributions (no projection);
#   * the effect-size panels show BOTH grains -- one grain alone would hide the
#     grain discordance in body size;
#   * the Waveform_Type term is dropped from C/F because it is ALIASED (0 df):
#     every Bale species is monomorphic for waveform, so there is no independent
#     waveform effect to estimate at this site.
#
# House style (journal widths 80/120/170 mm, Arial 7-10 pt): built at print size
# (170 mm), no titles, subtitles or statistics on the panels. The separation
# statistics (between/within ratio, silhouette) and the C/F notes (filled =
# p < 0.05, waveform omitted) live in the caption; this script prints the
# values at the end so the caption can quote them.
#
# Division of labour with 03_community_baseline.Rmd:
#   * the PERMANOVA is EXPENSIVE (9999 permutations) -- read it from
#     bale_permanova.csv, never refit it here;
#   * the separation statistics and distance classes are pure functions of the
#     distance matrix (no permutations, no seed) -- recomputed here, then checked
#     against the Rmd's CSVs when those exist.
#
# Sources core_setup.R (ps1_bale / ps2_bale + the object-layer helpers).
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(patchwork)
})
root <- FIG_ROOT

message("Sourcing core_setup.R (~1-2 min)...")
source(file.path(root, "code/07_Analysis/core_setup.R"))

MIN_PER_SPECIES <- 3L
N_TOP_FAMILIES  <- 15L                       # match Figure 5's legend density
model_vars      <- c("Species", "Waveform_Type", "Sex", "body_size")
STAGE_TABLES    <- file.path(root, "output_data", "07_Analysis",
                             "community_baseline", "tables")

GRAIN_LEVELS <- c("Family", "ASV")

# ---- port: object construction from 03 -------------------------------------
model_meta <- function(ps) {
  sd <- meta_df(ps)
  sd$Species <- factor(sd$Species); sd$Sex <- factor(sd$Sex)
  sd$Waveform_Type <- factor(sd$Waveform_Type)
  sd$body_size <- as.numeric(sd$body_size)
  sd
}
prepare_bale_base <- function(ps, min_per_species = MIN_PER_SPECIES) {
  psx <- complete_cases_ps(ps, model_vars); sd <- meta_df(psx)
  tab <- table(droplevels(factor(sd$Species)))
  keep_sp <- names(which(tab >= min_per_species))
  psx <- prune_samples(sd$Species %in% keep_sp, psx)
  prune_taxa(taxa_sums(psx) > 0, psx)
}
build_grain <- function(base_ps, grain = c("ASV", "Family")) {
  grain <- match.arg(grain)
  psx <- if (grain == "Family") family_glom(base_ps) else track_A_filter(base_ps)
  psx <- prune_samples(sample_sums(psx) > 0, psx)
  prune_taxa(taxa_sums(psx) > 0, psx)
}
build_comp <- function(psA) {
  d <- diet_dist(psA, "bray"); meta <- model_meta(psA)
  list(ps_filtered = psA, metadata = meta[labels(d), , drop = FALSE], distance = d)
}
# POOL the two primer sets and then take the top n -- a union of two top-n lists
# yields up to 2n families and overflows the legend. Figure 5 pools for this reason.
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

bale_base <- list(PS1 = prepare_bale_base(ps1_bale),
                  PS2 = prepare_bale_base(ps2_bale))

grain_objs <- lapply(bale_base, function(b)
  list(ASV = build_grain(b, "ASV"), Family = build_grain(b, "Family")))

comp_ps1 <- build_comp(grain_objs$PS1$ASV)
comp_ps2 <- build_comp(grain_objs$PS2$ASV)

ps1_bale_family <- tax_glom(bale_base$PS1, taxrank = "Family", NArm = FALSE)
ps2_bale_family <- tax_glom(bale_base$PS2, taxrank = "Family", NArm = FALSE)
top_families <- get_top_families(list(ps1_bale_family, ps2_bale_family))

# Prey-family colours: the fixed house map (FAMILY_COLORS), so a family keeps its
# colour in every figure. A family missing from the map warns; add it there.
pal <- house_taxon_colors(c(top_families, "Other"))

# ---- species labelling -----------------------------------------------------
# "Mar. moori (BP)" -- the same shape Figure 5 uses for creeks ("Mengono (BP)").
# Every Bale species is monomorphic for waveform, so one label per species.
species_parts <- function(species, waveform) {
  nm <- clean_species_name(as.character(species))
  # THREE-letter genus abbreviation, not a single initial: this assemblage holds
  # Marcusenius + Mormyrops AND Paramormyrops + Petrocephalus, so "M." and "P."
  # would each collapse two unrelated genera and imply congeners that are not.
  gen <- substr(sub("^([A-Za-z]+)[[:space:]].*$", "\\1", nm), 1, 3)
  ep  <- sub("^[A-Za-z]+[[:space:]]+", "", nm)                  # -> zanchlirostris
  # facet_grid(space = "free_x") sizes each facet by its fish count, so the
  # smallest species gets the narrowest strip. Abbreviate epithets long enough to
  # overflow it; quoted operational names ('SZA') are already short, leave them.
  ep  <- ifelse(nchar(ep) > 9 & !grepl("'", ep), paste0(substr(ep, 1, 7), "."), ep)
  data.frame(genus = paste0(gen, "."), epithet = ep,
             waveform = as.character(waveform),
             key = sprintf("%s. %s (%s)", gen, ep, as.character(waveform)),
             stringsAsFactors = FALSE)
}
species_label <- function(species, waveform) species_parts(species, waveform)$key

species_tab <- bind_rows(model_meta(grain_objs$PS1$ASV),
                         model_meta(grain_objs$PS2$ASV)) %>%
  { species_parts(.$Species, .$Waveform_Type) } %>%
  distinct() %>% arrange(waveform, key)
species_levels <- species_tab$key
message("  species facets: ", paste(species_levels, collapse = " | "))

# Strip labeller: genus / epithet / (waveform) on three rows. At 170 mm the
# 6-7-fish facets are ~11 mm wide; a one-line "Mor. zanchli." needs ~13 mm at
# 7 pt. Latin names italic via species_plotmath(); an informal name
# ("spp. 'SZA'") stays roman.
species_strip <- function(labels) {
  p  <- species_tab[match(as.character(labels[[1]]), species_tab$key), ]
  ep <- ifelse(grepl("^spp?\\.", p$epithet),
               sprintf("'%s'", gsub("'", "\\\\'", p$epithet)),
               species_plotmath(p$epithet))
  rows <- list(species_plotmath(p$genus), ep, sprintf("'(%s)'", p$waveform))
  lapply(rows, function(r) lapply(r, function(s) parse(text = s)))
}

# ---- separation stats + distance classes (recomputed; no permutations) -----
sep_rows <- list(); pair_rows <- list()
for (ps_name in c("PS1", "PS2")) {
  for (glab in GRAIN_LEVELS) {
    psx <- grain_objs[[ps_name]][[glab]]
    if (nsamples(psx) < 12) next
    dmat <- diet_dist(psx, "bray")
    md   <- model_meta(psx)[labels(dmat), , drop = FALSE]

    s <- creek_separation(dmat, md, site_col = "Species")$summary
    s$PrimerSet <- ps_name; s$Grain <- glab
    sep_rows[[paste(ps_name, glab)]] <- s

    p <- pairwise_distance_classes(dmat, md, site_col = "Species",
                                   group_col = "Waveform_Type",
                                   unit_label = "species")
    p$PrimerSet <- ps_name; p$Grain <- glab
    pair_rows[[paste(ps_name, glab)]] <- p
  }
}
separation_tab <- do.call(rbind, sep_rows);  rownames(separation_tab) <- NULL
dclass_pairs   <- do.call(rbind, pair_rows); rownames(dclass_pairs)   <- NULL

# Cross-check against the Rmd's CSV when it exists. These are pure
# functions of the distance matrix, so any mismatch means the two are looking at
# DIFFERENT objects -- worth shouting about rather than quietly plotting.
sep_csv <- file.path(STAGE_TABLES, "bale_species_separation.csv")
if (file.exists(sep_csv)) {
  ref <- readr::read_csv(sep_csv, show_col_types = FALSE)
  cmp <- separation_tab %>%
    inner_join(ref, by = c("PrimerSet", "Grain"), suffix = c("", "_rmd"))
  d <- max(abs(cmp$mean_silhouette - cmp$mean_silhouette_rmd), na.rm = TRUE)
  if (is.finite(d) && d > 1e-8)
    warning(sprintf("separation stats differ from %s (max |d| = %.2g)", sep_csv, d))
  else message("  separation stats match the Rmd CSV")
} else {
  message("  NOTE: ", basename(sep_csv), " absent; using recomputed values ",
          "(knit 03_community_baseline.Rmd to generate the tables)")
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
CLASS_LABELS <- setNames(c("Within species",
                           "Between species,\nsame waveform",
                           "Between species,\ndifferent waveform"), CLASS_LEVELS)

# ---- Panels A / D : per-individual prey composition ------------------------
# psmelt() prefixes a sample variable with "sample_" only when it collides with a
# taxonomy rank ("Species" does; "Waveform_Type" does not). Resolve by name so a
# tax-table change cannot silently mislabel the facets.
pick_col <- function(df, ...) {
  for (nm in c(...)) if (nm %in% names(df)) return(df[[nm]])
  stop("none of these columns present: ", paste(c(...), collapse = ", "))
}
melt_perfish <- function(ps_family) {
  rel <- transform_sample_counts(ps_family, function(x) x / sum(x))
  m <- psmelt(rel)
  fam <- clean_family_name(m$Family)
  m$Family_display <- factor(
    ifelse(!is.na(fam) & fam %in% top_families, fam, "Other"),
    levels = c(top_families, "Other"))
  m$species_lab <- factor(
    species_label(pick_col(m, "sample_Species", "Species"),
                  pick_col(m, "sample_Waveform_Type", "Waveform_Type")),
    levels = species_levels)
  m <- m[!is.na(m$species_lab), ]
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
bars_panel <- function(m) {
  ggplot(m, aes(x = Sample, y = Abundance, fill = Family_display)) +
    geom_col(position = "stack", width = 1) +
    facet_grid(~ species_lab, scales = "free_x", space = "free_x",
               labeller = species_strip) +
    scale_fill_manual(values = pal, name = "Prey family", drop = FALSE,
                      na.value = OTHER_COLOR) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    labs(x = NULL, y = "Relative abundance") +
    theme_house(grid = "none") +
    theme(axis.text.x = element_blank(),
          panel.spacing = unit(0.8, "mm"),
          strip.text = element_text(face = "plain",
                                    margin = margin(0.3, 0, 0.3, 0, "mm"))) +
    guides(fill = guide_legend(nrow = 4, byrow = TRUE, order = 1,
                               title.position = "top",
                               override.aes = list(colour = "grey35",
                                                   linewidth = lw(0.25))))
}

# ---- Panels B / E : pairwise dissimilarity, FAMILY grain -------------------
# Used instead of a PCoA. Three classes carry both questions in one picture with no
# projection: the species are distinct only insofar as "within" sits to the LEFT
# of the two "between" curves, and waveform organises the assemblage only if the
# two "between" curves separate.
#
# FAMILY GRAIN ONLY, density, to stay parallel with Figure 5.
# Note the asymmetry in the reason, because it matters for the caption: at Bale
# the ASV density is FINE (only 0.0-0.1% of pairs sit at exactly Bray = 1.0, so
# there is no point mass to break the kernel). It is dropped here for consistency
# with Figure 5, where 10-17% of the P. kingsleyae between-creek pairs are at 1.0
# and a KDE renders that as a delta spike. Two main-text figures that share a
# panel grammar have to share it in both directions.
#
# The grain comparison is not lost: panels C/F show all four primer-set x
# grain cells, and the ASV distances go to Figure S5 (Fig4S_asv_distances).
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
# ECDF rather than density, to match Figure S6 -- there it is required
# (point mass at 1.0), here it is for parallelism.
#
# SHARED-TAXON COUNTS are what a reader can interpret alongside it. Bray-Curtis
# is abundance-weighted -- for proportions it is 1 minus the shared abundance
# overlap -- so a pair at 0.99 shares 1% of its diet BY READS and may still hold
# several taxa in common. "0.99" does not mean "share nothing". The counts go in
# the supplement caption (printed at the end of this script), not on the panel.
shared_taxa_stats <- function(psx, site_col = "Species") {
  m <- as(otu_table(psx), "matrix"); if (taxa_are_rows(psx)) m <- t(m)
  md <- meta_df(psx)[rownames(m), , drop = FALSE]
  site <- as.character(md[[site_col]])
  n <- nrow(m); ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  sh <- mapply(function(i, j) sum(m[i, ] > 0 & m[j, ] > 0), ij[, 1], ij[, 2])
  same <- site[ij[, 1]] == site[ij[, 2]]
  data.frame(
    grp = c("within species", "between species"),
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
# Species stays on the SAME axis as the covariates because at Bale its R2
# (0.14-0.17) is the same order of magnitude as theirs; the P. kingsleyae figure
# had to drop creek to keep its axis usable, this one does not.
perm_csv <- file.path(STAGE_TABLES, "bale_permanova.csv")
if (!file.exists(perm_csv))
  stop("missing ", perm_csv, " -- knit code/07_Analysis/03_community_baseline.Rmd first")
# Staleness guard. The PERMANOVA CSV is produced by knitting 03; the metadata it
# was fitted against can be corrected afterwards by re-running the preflight. If
# that happened, panels C/F would show one version of the data while A/B/D/E show
# another -- an inconsistency invisible in the rendered figure. Compare mtimes.
canon_path <- file.path(root, "output_data", "07_Analysis", "canonical_metadata.tsv")
if (file.exists(canon_path) &&
    file.mtime(canon_path) > file.mtime(perm_csv)) {
  warning(sprintf(paste0(
    "STALE: %s is older than canonical_metadata.tsv (%s vs %s).\n",
    "  Panels C/F would be fitted against superseded metadata while A/B/D/E are not.\n",
    "  Re-knit code/07_Analysis/03_community_baseline.Rmd, then re-run this script."),
    basename(perm_csv), format(file.mtime(perm_csv), "%Y-%m-%d %H:%M"),
    format(file.mtime(canon_path), "%Y-%m-%d %H:%M")), call. = FALSE, immediate. = TRUE)
}
perm <- readr::read_csv(perm_csv, show_col_types = FALSE) %>%
  filter(term %in% c("Species", "Sex", "body_size"), !is.na(R2)) %>%
  mutate(Trait = recode(term, body_size = "Body size"),
         Grain = factor(Grain, levels = GRAIN_LEVELS),
         PrimerSet = factor(PrimerSet, levels = c("PS1", "PS2")),
         Sig = !is.na(`Pr(>F)`) & `Pr(>F)` < 0.05)
trait_order <- perm %>% group_by(Trait) %>%
  summarise(m = mean(R2), .groups = "drop") %>% arrange(m) %>% pull(Trait)
perm$Trait <- factor(perm$Trait, levels = trait_order)
# ONE x range across C and F. With per-panel ranges the same R2 lands at
# different x positions in the two rows, which invites a false read of a
# primer-set difference that is really just a rescaled axis.
R2_MAX <- max(perm$R2, na.rm = TRUE) * 1.18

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
    scale_x_continuous(limits = c(0, R2_MAX), n.breaks = 4,
                       expand = expansion(mult = c(0.04, 0.02))) +
    labs(x = LAB_R2_MARGINAL, y = NULL) +
    theme_house(grid = "x") +
    # Fill encodes SIGNIFICANCE, so the Grain key draws OPEN -- a solid key
    # would read as "these categories are significant".
    guides(shape = guide_legend(order = 3, ncol = 1,
                                override.aes = list(fill = "white", size = 2.2)),
           fill  = guide_legend(order = 4, ncol = 1,
                                override.aes = list(shape = 21, size = 2.2)))
}

# ---- assemble --------------------------------------------------------------
mA <- ensure_levels(melt_perfish(ps1_bale_family))
mD <- ensure_levels(melt_perfish(ps2_bale_family))

panelA <- bars_panel(mA)
panelB <- dist_panel(dclass_pairs %>% filter(PrimerSet == "PS1"))
panelC <- r2_panel("PS1")
panelD <- bars_panel(mD)
panelE <- dist_panel(dclass_pairs %>% filter(PrimerSet == "PS2"))
panelF <- r2_panel("PS2")

# Row labels in a narrow left column; ignore_tag keeps the A-F sequence on the
# data panels. One flat 4 x 2 grid, so columns align across the rows.
row_label <- function(ps) wrap_elements(full = label_panel(PRIMER_LABELS[[ps]]),
                                        ignore_tag = TRUE)
fig4 <- wrap_plots(row_label("PS1"), panelA, panelB, panelC,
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

save_house(fig4, "Fig4_bale_landscape", width = W_FULL, height = 150)

# Supplement (Figure S5): the ASV-grain distances that B/E do not carry.
supp_asv <- (asv_supp_panel("PS1") | asv_supp_panel("PS2")) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() &
  theme(legend.position = "bottom", plot.tag.location = "plot") &
  guides(color = guide_legend(nrow = 1))
save_house(supp_asv, "Fig4S_asv_distances", width = W_FULL, height = 75)

# ---- values for the captions -------------------------------------------------
cat("\nManuscript Figure 3 written to", FIG_DIR, "\n")
cat(sprintf("Species (%d): %s\n", length(species_levels),
            paste(species_levels, collapse = ", ")))
cat(sprintf("Fish: PS1 = %d, PS2 = %d\n",
            nsamples(grain_objs$PS1$ASV), nsamples(grain_objs$PS2$ASV)))
cat("\nSeparation (B/E caption uses the Family rows):\n")
print(separation_tab %>%
        transmute(PrimerSet, Grain,
                  nn = round(nn_concordance, 3), base = round(nn_baseline, 3),
                  sil = round(mean_silhouette, 3),
                  bw = round(between_within, 3)))
cat("\nMedian pairwise Bray-Curtis by class (dashed lines in B/E and Figure S5):\n")
print(dclass_pairs %>% group_by(PrimerSet, Grain, class) %>%
        summarise(n_pairs = n(), median = round(median(d), 3), .groups = "drop"))
cat("\nMarginal PERMANOVA plotted in C/F (filled = p < 0.05):\n")
print(perm %>% transmute(PrimerSet, Grain, Trait, R2 = round(R2, 3),
                         p = `Pr(>F)`, Sig) %>% arrange(PrimerSet, Trait, Grain))
cat("\nShared ASVs per pair (Figure S5 caption):\n")
print(shared_tab)

# ============================================================================
# Supplement: ordination (Figure S3) and Shannon by species (Figure S7)
# Both use the ASV-grain Track A objects (comp_ps1 / comp_ps2) that
# 03_community_baseline.Rmd uses for its alpha diversity.
# ============================================================================

# Italic species names for legends and axes (plotmath, no `~`: see species_plotmath() in _figure_theme.R).
species_expr <- function(keys, two_line = FALSE) {
  p <- species_tab[match(keys, species_tab$key), ]
  informal <- grepl("^spp?\\.", p$epithet)
  txt <- ifelse(informal,
    if (two_line) sprintf('atop(paste(italic(\'%s\'), " %s"), "(%s)")', p$genus, p$epithet, p$waveform)
    else sprintf('paste(italic(\'%s\'), " %s (%s)")', p$genus, p$epithet, p$waveform),
    if (two_line) sprintf('atop(italic(\'%s %s\'), "(%s)")', p$genus, p$epithet, p$waveform)
    else sprintf('paste(italic(\'%s %s\'), " (%s)")', p$genus, p$epithet, p$waveform))
  parse(text = txt)
}
BALE_SPECIES_SHAPES <- setNames(c(1, 2, 0, 5, 6)[seq_along(species_levels)], species_levels)

# ---- Figure S3: PCoA, a diagnostic ------------------------------------------
# Axis shares use the positive eigenvalues as denominator (ordination_fidelity()).
pcoa_bale <- function(comp, psn) {
  d  <- comp$distance
  cm <- cmdscale(d, k = 2, eig = TRUE)
  share <- 100 * cm$eig[1:2] / sum(cm$eig[cm$eig > 0])
  md <- comp$metadata[labels(d), , drop = FALSE]
  df <- data.frame(PC1 = cm$points[, 1], PC2 = cm$points[, 2],
                   Waveform = factor(md$Waveform_Type, levels = c("BP", "TP")),
                   Species = factor(species_label(md$Species, md$Waveform_Type),
                                    levels = species_levels),
                   row = PRIMER_LABELS[[psn]])
  p <- ggplot(df, aes(PC1, PC2, colour = Waveform, shape = Species)) +
    geom_point(size = 1.3, stroke = lw(0.6)) +
    facet_wrap(~ row) +
    scale_colour_waveform() +
    scale_shape_manual(values = BALE_SPECIES_SHAPES,
                       labels = species_expr(species_levels), name = "Species") +
    coord_fixed() +
    labs(x = sprintf("PCo1 (%.1f %%)", share[1]),
         y = sprintf("PCo2 (%.1f %%)", share[2])) +
    theme_house()
  list(plot = p, fid = cbind(PrimerSet = psn, ordination_fidelity(d, k = 2)))
}
bale_pcoa <- list(PS1 = pcoa_bale(comp_ps1, "PS1"), PS2 = pcoa_bale(comp_ps2, "PS2"))
supp_pcoa <- (bale_pcoa$PS1$plot | bale_pcoa$PS2$plot) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  tag_house() &
  theme(legend.position = "bottom", plot.tag.location = "plot",
        legend.box = "vertical", legend.box.just = "left")
save_house(supp_pcoa, "Fig4S_pcoa", width = W_FULL, height = 105)
bale_fid <- bind_rows(lapply(bale_pcoa, `[[`, "fid"))

# ---- Figure S7: Shannon by species ------------------------------------------
# Same object and estimator as 03's analyze_alpha_diversity(); the per-species
# medians are checked against bale_alpha_by_species.csv. The species test is
# the one 03 selects (ANOVA when Shapiro-Wilk p >= 0.05, else Kruskal-Wallis).
alpha_bale <- function(comp, psn) {
  psA <- comp$ps_filtered
  div <- suppressWarnings(estimate_richness(psA, measures = c("Shannon", "Simpson", "Chao1")))
  if (!identical(rownames(div), make.names(sample_names(psA))))
    stop("alpha_bale(): estimate_richness rows do not match the sample order.")
  md <- meta_df(psA)[sample_names(psA), , drop = FALSE]
  data.frame(PrimerSet = psn, Species = as.character(md$Species),
             Waveform = as.character(md$Waveform_Type),
             Shannon = div$Shannon, Simpson = div$Simpson, Chao1 = div$Chao1,
             stringsAsFactors = FALSE)
}
bale_div <- bind_rows(alpha_bale(comp_ps1, "PS1"), alpha_bale(comp_ps2, "PS2"))

alpha_csv <- file.path(STAGE_TABLES, "bale_alpha_by_species.csv")
if (file.exists(alpha_csv)) {
  ref <- read.csv(alpha_csv)
  mine <- bale_div %>% group_by(PrimerSet, Species) %>%
    summarise(n = n(), Shannon_med = round(median(Shannon), 3),
              Chao1_med = round(median(Chao1), 3), .groups = "drop")
  chk <- merge(mine, ref, by = c("PrimerSet", "Species"), suffixes = c("", ".rmd"))
  if (nrow(chk) != nrow(ref) || any(chk$n != chk$n.rmd) ||
      any(abs(chk$Shannon_med - chk$Shannon_med.rmd) > 1e-9) ||
      any(abs(chk$Chao1_med - chk$Chao1_med.rmd) > 1e-9))
    stop("Figure S7: Shannon/Chao1 medians differ from bale_alpha_by_species.csv.")
  message("  Figure S7 medians match bale_alpha_by_species.csv.")
}
bale_alpha_tests <- bind_rows(lapply(c("PS1", "PS2"), function(psn) {
  dd <- bale_div %>% filter(PrimerSet == psn)
  sw <- shapiro.test(dd$Shannon)$p.value
  if (sw >= 0.05) {
    a <- summary(aov(Shannon ~ Species, dd))[[1]]
    data.frame(PrimerSet = psn, test = "ANOVA", shapiro_p = sw, statistic = a$`F value`[1],
               df1 = a$Df[1], df2 = a$Df[2], p = a$`Pr(>F)`[1])
  } else {
    k <- kruskal.test(Shannon ~ Species, dd)
    data.frame(PrimerSet = psn, test = "Kruskal-Wallis", shapiro_p = sw,
               statistic = unname(k$statistic), df1 = unname(k$parameter), df2 = NA,
               p = k$p.value)
  }
}))
write.csv(bale_alpha_tests, file.path(FIG_DIR, "Fig4S_alpha_tests.csv"), row.names = FALSE)

shannon_bale <- bale_div %>%
  mutate(Species = factor(species_label(Species, Waveform), levels = species_levels),
         Waveform = factor(Waveform, levels = c("BP", "TP")),
         row = PRIMER_LABELS[PrimerSet])
supp_shannon <- ggplot(shannon_bale, aes(Species, Shannon, fill = Waveform)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = lw(0.4)) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             size = 0.6, colour = "grey20") +
  # One row per primer set: at 170 mm the five one-line names do not fit in a
  # half-width panel, and a two-line plotmath label (atop) spaces too loosely.
  facet_wrap(~ row, ncol = 1) +
  scale_x_discrete(labels = species_expr(species_levels)) +
  scale_fill_waveform() +
  labs(x = NULL, y = "Shannon diversity") +
  theme_house(grid = "y")
save_house(supp_shannon, "Fig4S_shannon", width = W_FULL, height = 110)

cat("\nFigure S3 (PCoA) fidelity, ASV grain:\n")
print(bale_fid %>% transmute(PrimerSet, n_samples, two_axis_share = round(var_explained_k, 3),
                             r = round(cor_pearson, 3), neg_eig = round(neg_eig_fraction, 3)))
cat("\nFigure S7 / Table S15a species test (03 reports PS1 F = 18.04, PS2 F = 4.515):\n")
print(bale_alpha_tests %>% mutate(across(where(is.numeric), ~ signif(.x, 4))))
