# ============================================================================
# Manuscript Figure 6A — within-creek EOD-distance vs diet-dissimilarity (the direct test)
# (house style: journal widths 80/120/170 mm, Arial 7-10 pt)
# ============================================================================
# Reproduces the EOD PCA and build_diet_eod() of 06_eod_within_creek.Rmd, and draws the
# within-creek EOD-distance vs diet-dissimilarity decay as a publication panel. Sources core_setup.R
# (for ps1_pk/ps2_pk + object-layer helpers), so it is the one Figure 6 piece that
# pays the setup cost. Saves the panel to cache (Fig5A_panel.rds) only; the
# figure is written by Fig5_direct_tests.R, so run this script first.
#
# The fitted line is illustration, not inference (pairwise distances are non-
# independent); the inference is the dbRDA (eod_dbrda.csv). Its p-values are
# printed below for the Results; they are not drawn on the panel.
#
# Bray–Curtis only: Jaccard gives the same result and is reported in
# Table S9, not in the figure.
# ============================================================================

source("code/07_Analysis/figures/_figure_theme.R")
root <- FIG_ROOT

suppressPackageStartupMessages(library(data.table))
message("Sourcing core_setup.R (ps1_pk/ps2_pk + helpers, ~1-2 min)...")
source(file.path(root, "code/07_Analysis/core_setup.R"))

N_EOD_PC <- 4L

# ---- EOD PCA (same logic as the EOD PCA in 06_eod_within_creek.Rmd) --------
# Not public: EOD waveform measurements (step 00 output); available from the authors on request.
meas <- fread(file.path(root, "output_data/EOD_Plots/measurement_data.csv"))
meas <- meas[nzchar(trimws(sample_name))]
meta <- fread(file.path(root, "input_data/metadata/fish_id_metadata.eods.added.tsv"),
              colClasses = "character")
meta <- meta[sampleid != "#q2:types"]
meta[, SL := as.numeric(SL)]
merged <- merge(meas, meta, by.x = "sample_name", by.y = "sampleid", all = FALSE)
pk <- merged[Species == "Paramormyrops kingsleyae"]

feat_cols <- setdiff(names(meas), "sample_name")
feat_cols <- feat_cols[!grepl("^i", feat_cols)]
feat <- as.data.frame(pk[, ..feat_cols]); rownames(feat) <- pk$sample_name
zv <- vapply(feat, function(x) sd(x) == 0, logical(1))
feat <- feat[, !zv, drop = FALSE]
pca <- prcomp(feat, center = TRUE, scale. = TRUE)
pc_scores <- as.data.frame(pca$x)[, 1:N_EOD_PC]
pc_scores$sample_name <- rownames(pc_scores)
cat("EOD PC scores for", nrow(pc_scores), "PK fish\n")

# ---- build_diet_eod() (as in 06_eod_within_creek.Rmd) ----------------------
build_diet_eod <- function(ps_pk, pc_scores, grain = c("family", "asv"),
                           metric = "bray") {
  grain <- match.arg(grain)
  psm  <- if (grain == "family") family_glom(ps_pk) else track_A_filter(ps_pk)
  meta <- meta_df(psm)
  meta$body_size     <- as.numeric(meta$body_size)
  meta$Sex           <- factor(meta$Sex, levels = c("Male", "Female", "Juvenile"))
  meta$creek         <- factor(meta$creek)
  meta$Waveform_Type <- factor(meta$Waveform_Type, levels = c("BP", "TP"))
  meta <- meta[intersect(rownames(meta), pc_scores$sample_name), , drop = FALSE]
  ok   <- !is.na(meta$Sex) & !is.na(meta$body_size) & !is.na(meta$creek)
  meta <- meta[ok, , drop = FALSE]
  tab  <- table(meta$creek)
  meta <- meta[meta$creek %in% names(tab)[tab >= 2], , drop = FALSE]
  meta$creek <- droplevels(meta$creek); meta$Sex <- droplevels(meta$Sex)
  psf  <- prune_samples(rownames(meta), psm)
  psf  <- prune_taxa(taxa_sums(psf) > 0, psf)
  dist <- diet_dist(psf, metric)
  ord  <- labels(dist); meta <- meta[ord, , drop = FALSE]
  df <- data.frame(pc_scores[ord, paste0("PC", 1:N_EOD_PC)],
                   creek = meta$creek, body_size = meta$body_size,
                   Sex = meta$Sex, Waveform_Type = meta$Waveform_Type,
                   row.names = ord)
  list(dist = dist, df = df, n_taxa = ntaxa(psf))
}

DIST_METHODS <- c(Bray = "bray")             # Jaccard: Table S9 only
diet_sets <- list()
for (mlab in names(DIST_METHODS))
  diet_sets[[mlab]] <- list(
    PS1 = build_diet_eod(ps1_pk, pc_scores, "family", DIST_METHODS[[mlab]]),
    PS2 = build_diet_eod(ps2_pk, pc_scores, "family", DIST_METHODS[[mlab]]))

# ---- decay_df(): pairwise EOD distance vs diet dissimilarity, by creek pair --
decay_df <- function(dat, label) {
  d_diet <- as.matrix(dat$dist); fish <- rownames(d_diet)
  d_eod  <- as.matrix(dist(dat$df[fish, paste0("PC", 1:N_EOD_PC)]))
  loc    <- as.character(dat$df[fish, "creek"])
  ij     <- t(combn(length(fish), 2))
  data.frame(eod = d_eod[ij], diet = d_diet[ij],
             pair = ifelse(loc[ij[,1]] == loc[ij[,2]], loc[ij[,1]], "between-creek"),
             within = loc[ij[,1]] == loc[ij[,2]], set = label)
}
dd <- do.call(rbind, lapply(names(DIST_METHODS), function(m)
  rbind(decay_df(diet_sets[[m]]$PS1, paste0(m, " PS1")),
        decay_df(diet_sets[[m]]$PS2, paste0(m, " PS2")))))

# within-creek only; tidy creek labels; keep the 4 core creeks (Bale = robustness
# outlier, excluded to match the four-creek direct test)
core <- c("Bambomo Creek", "Iboundji Creek", "Ipassa Creek", "Mengono Creek")
dw <- subset(dd, within & pair %in% core)
dw$creek <- factor(creek_name(dw$pair), levels = CREEK_ORDER[1:4])   # north -> south
set_order <- c("Bray PS1", "Bray PS2")
set_labs  <- setNames(PRIMER_LABELS[sub(".* ", "", set_order)], set_order)
dw$set <- factor(set_labs[as.character(dw$set)], levels = set_labs)

# dbRDA p-values (restricted perms, Family grain): caption values, not drawn.
dbrda <- readr::read_csv(
  file.path(root, "output_data/07_Analysis/eod_within_creek/tables/eod_dbrda.csv"),
  show_col_types = FALSE) %>%
  filter(grain == "Family") %>%
  mutate(set = paste(metric, primerset))
p_by_set <- setNames(dbrda$p_restricted, dbrda$set)[set_order]
cat("\nResults values (eod_dbrda.csv, Family grain, p_restricted):\n")
print(sprintf("%s: dbRDA p = %.2f", set_order, p_by_set))

panelA <- ggplot(dw, aes(eod, diet)) +
  geom_point(alpha = 0.35, size = 0.6, colour = "grey35", stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = REF_COLOR, linewidth = lw(0.75)) +
  facet_grid(set ~ creek) +
  scale_x_continuous(breaks = c(0, 5, 10), expand = expansion(mult = 0.06)) +
  scale_y_continuous(breaks = c(0, 0.5, 1),
                     expand = expansion(mult = c(0.03, 0.07))) +   # points at 1.0 not cut
  labs(x = "Within-creek EOD shape distance (PC1–4)", y = LAB_BRAY) +
  theme_house() +
  theme(panel.spacing.y = unit(2, "mm"))

saveRDS(panelA, file.path(FIG_CACHE, "Fig5A_panel.rds"))
cat("\nFigure 6A panel cached (", file.path(FIG_CACHE, "Fig5A_panel.rds"),
    "). Within-creek pairs:", nrow(dw), "\n")
