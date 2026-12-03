# ============================================================================
# SHARED FIGURE INFRASTRUCTURE — manuscript figures
# ============================================================================
#
# Sourced by every code/07_Analysis/figures/FigNN_*.R script.
#
# The HOUSE STYLE section sets the figure style (journal widths 80/120/170 mm,
# Arial 7-10 pt): print sizes, type sizes, the semantic colour palettes, label vocabulary, and
# save_house(). Every figure is built at its final printed size and placed at
# 100 %, so the point sizes here are the point sizes on the page.
#
# The LEGACY section (theme_pub, save_fig, MORPH/REGION/PS colours) predates the
# house style; no figure script in this repository uses it.
#
# This file deliberately does NOT source core_setup.R. Figures that need the
# phyloseq objects source core_setup.R themselves; figures that only need the
# result CSVs stay fast.
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

# ---- paths -----------------------------------------------------------------
FIG_ROOT  <- tryCatch(rprojroot::find_root(".git/index"), error = function(e) getwd())
FIG_DIR   <- file.path(FIG_ROOT, "output_data", "07_Analysis", "manuscript_figures")
FIG_CACHE <- file.path(FIG_DIR, "cache")
FIG_MS_DIR <- file.path(FIG_DIR, "ms")          # copies named by manuscript number
dir.create(FIG_DIR,   recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_CACHE, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# HOUSE STYLE
# ============================================================================

# ---- sizes (mm) and type (pt) ----------------------------------------------
W_SINGLE  <- 80
W_ONEHALF <- 120
W_FULL    <- 170
H_MAX     <- 230
HOUSE_WIDTHS <- c(W_SINGLE, W_ONEHALF, W_FULL)

HOUSE_FONT <- "Arial"
PT_TEXT  <- 7     # tick labels, strips, legend text, data labels
PT_TITLE <- 8     # axis titles, legend titles
PT_TAG   <- 10    # panel tags A, B, C ... (bold)
PT_MIN   <- 6     # floor: nothing smaller at print size

# geom_text()/annotate() take size in mm; pt(7) gives 7-point text.
pt <- function(x) x / ggplot2::.pt
# linewidth: ggplot multiplies by .pt to get grid lwd, and grid lwd 1 = 1/96 in
# (0.75 pt). lw(0.5) gives a 0.5-point line on the page.
lw <- function(x) x / (ggplot2::.pt * 72 / 96)

# ---- theme -----------------------------------------------------------------
# grid: which major gridlines to keep ("both", "x", "y", "none").
# Titles, subtitles and captions are blanked on purpose: a panel carries no
# title. Name groups with strips, not titles.
theme_house <- function(grid = c("both", "x", "y", "none"),
                        base_family = HOUSE_FONT) {
  grid <- match.arg(grid)
  gl <- element_line(colour = "grey90", linewidth = lw(0.25))
  th <- theme_minimal(base_size = PT_TEXT, base_family = base_family) +
    theme(
      text             = element_text(family = base_family, size = PT_TEXT, colour = "black"),
      axis.text        = element_text(size = PT_TEXT, colour = "grey15"),
      axis.title       = element_text(size = PT_TITLE, face = "plain"),
      axis.ticks       = element_blank(),
      legend.title     = element_text(size = PT_TITLE, face = "plain"),
      legend.text      = element_text(size = PT_TEXT),
      legend.position  = "bottom",
      legend.key.size  = unit(3, "mm"),
      legend.key.spacing.x = unit(1.5, "mm"),
      legend.margin    = margin(0, 0, 0, 0),
      legend.box.spacing = unit(2, "mm"),
      strip.text       = element_text(size = PT_TEXT, face = "bold",
                                      margin = margin(1, 1, 1, 1, "mm")),
      plot.title       = element_blank(),
      plot.subtitle    = element_blank(),
      plot.caption     = element_blank(),
      plot.tag         = element_text(size = PT_TAG, face = "bold", family = base_family),
      plot.tag.position = "topleft",
      plot.margin      = margin(1.5, 1.5, 1.5, 1.5, "mm"),
      panel.spacing    = unit(2, "mm"),
      panel.grid.major = gl,
      panel.grid.minor = element_blank(),
      # geom_text()/geom_label() default to Arial at 7 pt (ggplot2 >= 4.0);
      # without this they fall back to the device font (Bitstream Vera).
      geom = element_geom(family = base_family, fontsize = PT_TEXT)
    )
  if (grid %in% c("x", "none")) th <- th + theme(panel.grid.major.y = element_blank())
  if (grid %in% c("y", "none")) th <- th + theme(panel.grid.major.x = element_blank())
  th
}

# Patchwork tags in house style: add to a composed figure with `&`.
#   fig <- (a | b) / c + plot_annotation(tag_levels = "A") & tag_house()
tag_house <- function() {
  theme(plot.tag = element_text(size = PT_TAG, face = "bold", family = HOUSE_FONT),
        plot.tag.position = "topleft")
}

# A text-only panel for patchwork row/column labels (e.g. "Primer set 1" on
# the left of a row). Use instead of plot titles.
label_panel <- function(text, angle = 90, size = PT_TITLE, face = "bold") {
  ggplot() +
    annotate("text", x = 0, y = 0, label = text, angle = angle,
             size = pt(size), fontface = face, family = HOUSE_FONT) +
    theme_void() + coord_cartesian(clip = "off")
}

# ---- semantic palettes -------------------------------------------------------
# EOD waveform: the ONLY use of these two hues in the paper.
WAVEFORM_COLORS <- c(TP = "#D55E00", BP = "#0072B2")
WAVEFORM_BP_ON_BLACK <- "#56B4E9"        # BP tint for dark grounds (Figure 1)
WAVEFORM_LABELS <- c(BP = "Biphasic", TP = "Triphasic")

scale_fill_waveform <- function(name = "Waveform", labels = WAVEFORM_LABELS, ...) {
  scale_fill_manual(values = WAVEFORM_COLORS, labels = labels, name = name, ...)
}
scale_colour_waveform <- function(name = "Waveform", labels = WAVEFORM_LABELS, ...) {
  scale_colour_manual(values = WAVEFORM_COLORS, labels = labels, name = name, ...)
}

# Primer set: never a hue. Rows/facets first; shape + grey when they share a panel.
PRIMER_LABELS <- c(PS1 = "Primer set 1", PS2 = "Primer set 2")
PRIMER_SHAPES <- c(PS1 = 21, PS2 = 24)            # filled circle / triangle
PRIMER_GREYS  <- c(PS1 = "grey25", PS2 = "grey65")
scale_shape_primer  <- function(name = NULL, ...) scale_shape_manual(values = PRIMER_SHAPES, labels = PRIMER_LABELS, name = name, ...)
scale_fill_primer   <- function(name = NULL, ...) scale_fill_manual(values = PRIMER_GREYS, labels = PRIMER_LABELS, name = name, ...)
scale_colour_primer <- function(name = NULL, ...) scale_colour_manual(values = PRIMER_GREYS, labels = PRIMER_LABELS, name = name, ...)

# Grain: shape, not hue. Fill (filled / open) is free for significance.
GRAIN_SHAPES <- c(Family = 21, ASV = 22)          # circle / square
scale_shape_grain <- function(name = "Grain", ...) scale_shape_manual(values = GRAIN_SHAPES, name = name, ...)
SIG_FILL <- c(`TRUE` = "black", `FALSE` = "white")  # filled = p < 0.05 (caption states it)

# Distance classes, in this order: within, between same waveform, between
# different waveform. Name them with the figure's own class labels:
#   scale_fill_manual(values = distclass_colors(levels(df$class)))
DISTCLASS_COLORS <- c("#1B7837", "#882255", "#8C8C8C")
distclass_colors <- function(levels) {
  stopifnot(length(levels) == 3)
  stats::setNames(DISTCLASS_COLORS, levels)
}

# Prey habitat origin (wet -> dry).
HABITAT_COLORS <- c("Aquatic (autochthonous)"     = "#35978F",
                    "Semi-aquatic / riparian"     = "#80CDC1",
                    "Terrestrial (allochthonous)" = "#8C510A")

# Observed values, fitted and reference lines: never a hue.
OBS_COLOR  <- "black"
REF_COLOR  <- "grey30"
NULL_FILL  <- "grey80"

# Prey families: one fixed map for every figure. Chosen so the families that
# share a figure (Balé set, P. kingsleyae set, each 14 + Chironomidae + Other)
# are as far apart as 16 colours allow (worst pair dE ~8 normal, ~5.5 under
# protan/deutan; legends carry identity), and every colour is >= dE 12 from
# both waveform hues. Chironomidae, the dominant block, is a recessive sand.
CHIRONOMIDAE_COLOR <- "#E3CF9B"
OTHER_COLOR        <- "#BDBDBD"
FAMILY_COLORS <- c(
  Chironomidae    = CHIRONOMIDAE_COLOR,
  # in both the Balé and the P. kingsleyae figures
  Hydroptilidae   = "#B2CB5C", Leptoceridae    = "#77A2FC", Naididae        = "#3EB5D0",
  Heptageniidae   = "#6D507E", Caenidae        = "#897CDC", Leptophlebiidae = "#9D6068",
  # Balé figure only
  Stratiomyidae   = "#602A7D", Isotomidae      = "#DA942C", Simuliidae      = "#EA7CA1",
  Ephemerellidae  = "#37A17F", Megascolecidae  = "#6C3628", Syrphidae       = "#844C3D",
  Dolichopodidae  = "#9EAC73", Cyprididae      = "#78C7FD",
  # P. kingsleyae figure only
  Sciaridae       = "#BFA320", Pieridae        = "#CB90AD", Sarcophagidae   = "#4BBE7F",
  Baetidae        = "#4C4A0B", Carabidae       = "#C26E89", Ceratopogonidae = "#735922",
  Coenagrionidae  = "#C8AEFA", Hybotidae       = "#4E3D6C",
  Other           = OTHER_COLOR
)
# Menu-grain taxa (Figure 7A) mix families and orders. A shared family name keeps
# its family colour; an order takes the colour of its representative family in
# FAMILY_COLORS, so mayflies, caddisflies, beetles, damselflies and worms keep
# their colour across grains.
MENU_COLORS <- c(
  Chironomidae  = CHIRONOMIDAE_COLOR,
  Simuliidae    = FAMILY_COLORS[["Simuliidae"]],
  Ephemeroptera = FAMILY_COLORS[["Heptageniidae"]],
  Trichoptera   = FAMILY_COLORS[["Leptoceridae"]],
  Coleoptera    = FAMILY_COLORS[["Carabidae"]],
  Odonata       = FAMILY_COLORS[["Coenagrionidae"]],
  Annelida      = FAMILY_COLORS[["Naididae"]],
  Plecoptera    = "#18561B", Hemiptera = "#363A91", Palaemonidae = "#FDA19B",
  Tabanidae     = "#254971", Tipulidae = "#B34B71",
  Other         = OTHER_COLOR
)
# Spares, used only for a taxon missing from the maps above. A rerun that
# needs one warns: add the taxon to the map (and re-check the palette) rather
# than keep a spare.
HOUSE_SPARES <- c("#2BA567", "#AEAA2E", "#DCA2FF", "#305301", "#AC9AD0", "#CA9971")

house_taxon_colors <- function(taxa, map = FAMILY_COLORS) {
  taxa <- unique(as.character(taxa))
  out  <- map[intersect(taxa, names(map))]
  miss <- sort(setdiff(taxa, names(map)))
  if (length(miss)) {
    stopifnot(length(miss) <= length(HOUSE_SPARES))
    warning("house palette: no fixed colour for ", paste(miss, collapse = ", "),
            "; using spares. Add them to FAMILY_COLORS / MENU_COLORS in _figure_theme.R.",
            call. = FALSE)
    out <- c(out, stats::setNames(HOUSE_SPARES[seq_along(miss)], miss))
  }
  out[taxa]
}

# ---- vocabulary --------------------------------------------------------------
BALE <- "Balé"
CREEK_ORDER <- c("Mengono", "Iboundji", "Bambomo", "Ipassa", BALE)   # north -> south, then Balé
creek_name <- function(x) {
  x <- sub("[[:space:]]+Creek$", "", as.character(x))
  x[x %in% c("Bale", BALE)] <- BALE
  x
}
creek_factor <- function(x) factor(creek_name(x), levels = CREEK_ORDER)
creek_wave_label <- function(creek, waveform) sprintf("%s (%s)", creek_name(creek), waveform)

# Italic species names for facet strips via label_parsed:
#   species_plotmath("Mar. moori", "BP")             -> two lines, name over "(BP)"
#   species_plotmath("Mar. moori", "BP", one_line = TRUE) -> "Mar. moori (BP)"
#   facet_grid(~ lab, labeller = label_parsed)
# Never use the plotmath spacing operator `~`: cairo draws it in Bitstream
# Vera, a second font in the PDF. paste() and atop() stay in Arial.
species_plotmath <- function(name, waveform = NULL, one_line = FALSE) {
  nm <- gsub("'", "\\\\'", name)
  if (is.null(waveform)) sprintf("italic('%s')", nm)
  else if (one_line) sprintf("paste(italic('%s'), ' (%s)')", nm, waveform)
  else sprintf("atop(italic('%s'), '(%s)')", nm, waveform)
}

# Symbols as Unicode strings, not plotmath (see above): R², ρ, ×, –, ≤ are in
# Arial; the subscript ₂ in log₂ falls back to Helvetica, which is acceptable.
LAB_R2_MARGINAL <- "Marginal R²"
LAB_BRAY        <- "Bray–Curtis dissimilarity"
LAB_LOG2_TPBP   <- "log₂(TP / BP)"

# ---- manuscript numbering ----------------------------------------------------
# Script names keep their working numbers; this map gives each output its
# manuscript number (Balé is Figure 3, P. kingsleyae Figure 5).
FIG_MS_MAP <- c(
  Fig4_bale_landscape   = "Figure_3",
  Fig8_diet_composition = "Figure_4",
  Fig3_pk_landscape     = "Figure_5",
  Fig5_direct_tests     = "Figure_6",
  Fig6_convergence      = "Figure_7",
  Fig7D_prevalence      = "Figure_8D",
  FigS1_cross_primer    = "Figure_S1",
  FigS2_local_barcode   = "Figure_S2",
  # Supplements written by the two landscape scripts: Balé first,
  # then P. kingsleyae, for each of ordination, ASV-grain distances, Shannon.
  Fig4S_pcoa            = "Figure_S3",
  Fig3S_pcoa            = "Figure_S4",
  Fig4S_asv_distances   = "Figure_S5",
  Fig3S_asv_distances   = "Figure_S6",
  Fig4S_shannon         = "Figure_S7",
  Fig3S_shannon         = "Figure_S8"
)

# ---- save --------------------------------------------------------------------
# width/height in mm. Writes <name>.pdf (cairo, vector, fonts embedded) and
# <name>.png (600 dpi, ragg) to FIG_DIR; if `name` is in FIG_MS_MAP (or `ms`
# is given), also writes ms/<Figure_N>.{pdf,png}.
# any_width = TRUE is for a panel drawn at the exact size it fills in an
# Illustrator plate (e.g. 8D); figures placed whole must use HOUSE_WIDTHS.
save_house <- function(plot, name, width, height, ms = FIG_MS_MAP[name],
                       any_width = FALSE, dpi = 600, dir = FIG_DIR) {
  if (!any_width && !width %in% HOUSE_WIDTHS)
    stop(sprintf("save_house(%s): width %g mm is not one of %s (set any_width = TRUE only for a plate panel)",
                 name, width, paste(HOUSE_WIDTHS, collapse = "/")), call. = FALSE)
  if (height > H_MAX)
    stop(sprintf("save_house(%s): height %g mm exceeds %g mm", name, height, H_MAX), call. = FALSE)
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  png_path <- file.path(dir, paste0(name, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "mm",
         device = cairo_pdf, limitsize = FALSE)
  ggsave(png_path, plot, width = width, height = height, units = "mm",
         device = ragg::agg_png, dpi = dpi, bg = "white", limitsize = FALSE)  # ggsave's dpi, not the device's res: ggsave overrides res with its 300 default
  out <- c(pdf = pdf_path, png = png_path)
  if (length(ms) && !is.na(ms)) {
    dir.create(FIG_MS_DIR, showWarnings = FALSE)
    ms_out <- file.path(FIG_MS_DIR, paste0(ms, c(".pdf", ".png")))
    file.copy(out, ms_out, overwrite = TRUE)
    out <- c(out, ms_pdf = ms_out[1], ms_png = ms_out[2])
  }
  message(sprintf("  saved %s  (%g x %g mm)%s", name, width, height,
                  if (length(ms) && !is.na(ms)) paste0("  -> ms/", ms) else ""))
  invisible(out)
}

# ============================================================================
# LEGACY (pre-house-style; not used by the figure scripts).
# ============================================================================

BP_COLOR <- "#0072B2"
TP_COLOR <- "#D55E00"
MORPH_COLORS <- c(BP = BP_COLOR, TP = TP_COLOR)
NORTH_COLOR <- "#009E73"
SOUTH_COLOR <- "#CC79A7"
REGION_COLORS <- c(North = NORTH_COLOR, South = SOUTH_COLOR, Outlier = "#555555")
PS1_COLOR <- "#E69F00"
PS2_COLOR <- "#56B4E9"
PS_COLORS <- c(PS1 = PS1_COLOR, PS2 = PS2_COLOR)
OTHER_GREY <- "grey70"

theme_pub <- function(base_size = 11, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      axis.title      = element_text(size = base_size + 1, face = "bold"),
      axis.text       = element_text(size = base_size - 1, colour = "black"),
      legend.title    = element_text(size = base_size, face = "bold"),
      legend.text     = element_text(size = base_size - 1),
      strip.text      = element_text(size = base_size, face = "bold"),
      plot.title      = element_text(size = base_size + 3, face = "bold"),
      plot.subtitle   = element_text(size = base_size, colour = "grey30"),
      plot.tag        = element_text(size = base_size + 4, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.key.size = unit(0.9, "lines")
    )
}

save_fig <- function(plot, name, width, height, dpi = 300, dir = FIG_DIR) {
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  png_path <- file.path(dir, paste0(name, ".png"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in",
         device = cairo_pdf, limitsize = FALSE)
  ggsave(png_path, plot, width = width, height = height, units = "in",
         dpi = dpi, bg = "white", limitsize = FALSE)
  message(sprintf("  saved %s  (%.1f x %.1f in)", name, width, height))
  invisible(c(pdf = pdf_path, png = png_path))
}

# Abundance-ranked project palette (core_setup.R). Legacy: house figures use
# FAMILY_COLORS / house_taxon_colors() instead.
ensure_family_palette <- function(rebuild = FALSE) {
  cache_file <- file.path(FIG_CACHE, "family_palette.rds")
  if (!rebuild && file.exists(cache_file)) {
    return(readRDS(cache_file))
  }
  if (exists("GLOBAL_FAMILY_COLORS", envir = .GlobalEnv)) {
    pal <- get("GLOBAL_FAMILY_COLORS", envir = .GlobalEnv)
  } else {
    message("  building family palette from core_setup.R (first run, ~1-2 min)...")
    source(file.path(FIG_ROOT, "code/07_Analysis/core_setup.R"))
    pal <- get("GLOBAL_FAMILY_COLORS", envir = environment())
  }
  saveRDS(pal, cache_file)
  pal
}

family_fill <- function(families, palette = ensure_family_palette()) {
  fam <- as.character(families)
  cols <- palette[fam]
  cols[is.na(cols)] <- OTHER_GREY
  if ("Other" %in% names(palette)) cols[fam == "Other"] <- palette[["Other"]]
  stats::setNames(cols, fam)
}

message("[_figure_theme.R] loaded; figures -> ", FIG_DIR)
