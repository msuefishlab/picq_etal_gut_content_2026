# =============================================================================
# _models.R  --  shared object, metadata and distance core for step 07
#
# Sourced by core_setup.R (after gut_analysis_2026_helpers.R) and by
# _reconcile_metadata.R.
#
# Provides:
#   * fixed analysis constants + logging harness (results go under
#     output_data/07_Analysis/<stage>/)
#   * deduped, vectorized pure math (clean_family_name, electivity indices)
#   * object builders: non-rarefied NO_HOST -> in-R rarefy(3000, seed) ->
#     Track A / Track B grains
#   * distances on relative-abundance / presence-absence (required once the
#     Track A floor runs post-rarefaction; raw-count Bray is then invalid)
#   * marginal PERMANOVA, betadisper, and the creek-level exact site-perm test
#
# Design principle: the SHARED rarefied object is never taxon-
# filtered; the Track A prevalence floor is a per-analysis modeling choice, and
# distances are computed on proportions / p-a so tracks stay comparable.
# =============================================================================

suppressPackageStartupMessages({
  library(qiime2R); library(phyloseq); library(vegan)
  library(dplyr); library(tibble); library(readr); library(permute)
})

# repo root (reuse core_setup's `root` if already set; else find it)
if (!exists("root") || is.null(root)) {
  root <- rprojroot::find_root(rprojroot::has_file(".git") | rprojroot::is_git_root)
}

# ---- fixed analysis constants (pre-specified) -------------------------------
RERUN_SEED       <- 20260711L                       # fixed a priori; a date
SWEEP_DEPTHS     <- c(low = 1500L, mid = 3000L, high = 6000L)
ANALYSIS_DEPTH   <- unname(SWEEP_DEPTHS["mid"])      # 3000 = upstream driver depth
TRACKA_MIN_PREV  <- 2L                              # Track A ASV floor: >=2 samples
TRACKA_MIN_READS <- 10L                             #                and >=10 reads

# ---- results-directory + logging harness ------------------------------------
# Every stage writes under output_data/07_Analysis/<stage>/{tables,figures,logs}.
RESULTS_ROOT    <- file.path(root, "output_data", "07_Analysis")
CANON_META_PATH <- file.path(RESULTS_ROOT, "canonical_metadata.tsv")

stage_dir <- function(stage_name) {
  base <- file.path(RESULTS_ROOT, stage_name)
  for (sub in c("tables", "figures", "logs"))
    dir.create(file.path(base, sub), recursive = TRUE, showWarnings = FALSE)
  base
}
.rr_logcon <- new.env(parent = emptyenv())
open_log <- function(stage_name) {
  d <- stage_dir(stage_name)
  path <- file.path(d, "logs", paste0(stage_name, ".log"))
  con <- file(path, open = "wt"); .rr_logcon$con <- con; .rr_logcon$path <- path
  rr_log(sprintf("=== %s : log opened ===", stage_name))
  rr_log(sprintf("timestamp (system): %s", format(Sys.time())))
  invisible(path)
}
close_log <- function() {
  if (!is.null(.rr_logcon$con)) { rr_log("=== log closed ==="); close(.rr_logcon$con); .rr_logcon$con <- NULL }
}
rr_log <- function(...) {
  msg <- paste0(...); cat(msg, "\n")
  if (!is.null(.rr_logcon$con)) cat(msg, "\n", file = .rr_logcon$con)
  invisible(NULL)
}
rr_print <- function(x) { rr_log(paste(utils::capture.output(print(x)), collapse = "\n")); invisible(x) }
write_table <- function(df, stage_name, filename) {
  path <- file.path(stage_dir(stage_name), "tables", filename)
  utils::write.csv(df, path, row.names = FALSE)
  rr_log(sprintf("[written] %s (%d rows x %d cols)", path, nrow(df), ncol(df)))
  invisible(path)
}
write_session_info <- function(stage_name) {
  path <- file.path(stage_dir(stage_name), "session_info.txt")
  writeLines(utils::capture.output(sessionInfo()), path); invisible(path)
}
# Stages whose findings.csv this R session has already started. The first tag_finding() for a stage in a
# session deletes that stage's findings.csv, so a re-knit replaces the stage's findings instead of appending
# to the previous knit's. Sourcing this file again (a new knit) starts over.
.rr_findings_started <- new.env(parent = emptyenv())
tag_finding <- function(stage_name, id, level, statement) {
  stopifnot(level %in% c("verified-by-execution", "verified-by-static-reading", "inferred"))
  path <- file.path(stage_dir(stage_name), "tables", "findings.csv")
  if (!exists(stage_name, envir = .rr_findings_started, inherits = FALSE)) {
    if (file.exists(path)) file.remove(path)
    assign(stage_name, TRUE, envir = .rr_findings_started)
  }
  row <- data.frame(stage = stage_name, id = id, level = level, statement = statement,
                    stringsAsFactors = FALSE)
  if (file.exists(path)) row <- rbind(utils::read.csv(path, stringsAsFactors = FALSE), row)
  utils::write.csv(row, path, row.names = FALSE)
  rr_log(sprintf("[FINDING %s | %s] %s", id, level, statement)); invisible(path)
}

# ---- design constants (from site_coordinates.csv; verified in Stage 0.5) -----
# region2 is the analysis region (North/South), derived from creek identity via
# GPS coordinates -- NOT the internally-contradictory BON/COB/MAK Region codes.
CORE_CREEKS <- c("Mengono Creek", "Iboundji Creek", "Bambomo Creek", "Ipassa Creek")
CREEK_DESIGN <- tibble::tribble(
  ~creek,           ~region2,   ~pk_morph, ~role,
  "Mengono Creek",  "North",    "BP",      "core",
  "Iboundji Creek", "North",    "TP",      "core",
  "Bambomo Creek",  "South",    "BP",      "core",
  "Ipassa Creek",   "South",    "TP",      "core",
  "Bale Creek",     "Outlier",  "TP",      "outlier"   # ~330 km spatial outlier
)

# ---- deduped pure math (vectorized; these override same-named helpers) ------

#' Normalize a locality/creek name: strip " Creek"/" River", fold Apassa->Ipassa.
normalize_locality <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\s+(Creek|River)$", "", x, ignore.case = TRUE)
  x <- ifelse(grepl("^apassa$", x, ignore.case = TRUE), "Ipassa", x)
  tools::toTitleCase(tolower(x))
}
#' Canonical creek label (adds back " Creek") for the five focal creeks.
canonical_creek <- function(locality_name) {
  base <- normalize_locality(locality_name)
  focal <- c("Mengono", "Iboundji", "Bambomo", "Ipassa", "Bale")
  ifelse(base %in% focal, paste0(base, " Creek"), locality_name)
}
#' clean_family_name (vectorized). Drops rank prefix + NCBI taxid
#' suffix; NA for unassigned/unclassified/uncultured/metagenome/blank.
clean_family_name <- function(family_string) {
  x <- as.character(family_string)
  x <- sub("^[a-z]__", "", x); x <- sub("_[0-9]+$", "", x); x <- trimws(x)
  bad <- is.na(x) | x == "" |
    grepl("unassigned|unclassified|uncultured|metagenome|^NA$", x, ignore.case = TRUE)
  x[bad] <- NA_character_; x
}

#' Ivlev's E (saturating, density-sensitive; artifact demo only, Stage 10.4).
ivlev_index <- function(r, p) { d <- r + p; ifelse(d == 0, NA_real_, (r - p) / d) }
#' Chesson's alpha (density-invariant electivity; the primary metric, Stage 10.4).
chesson_alpha <- function(r, p) {
  ratio <- ifelse(p > 0, r / p, NA_real_); denom <- sum(ratio, na.rm = TRUE)
  if (!is.finite(denom) || denom == 0) return(rep(NA_real_, length(r)))
  ratio / denom
}
#' Jacobs' D (density-corrected Ivlev variant).
jacobs_index <- function(r, p) { d <- r + p - 2 * r * p; ifelse(d == 0, NA_real_, (r - p) / d) }

#' Good's coverage C = 1 - F1/N for one integer count vector.
goods_coverage <- function(counts) {
  counts <- counts[counts > 0]; N <- sum(counts); F1 <- sum(counts == 1)
  if (N == 0) return(NA_real_); 1 - F1 / N
}
#' Haversine great-circle distance (km).
haversine_km <- function(lon1, lat1, lon2, lat2) {
  R <- 6371.0088; to <- pi / 180
  dlat <- (lat2 - lat1) * to; dlon <- (lon2 - lon1) * to
  a <- sin(dlat/2)^2 + cos(lat1*to) * cos(lat2*to) * sin(dlon/2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}
#' Tidy adonis2 term table (Df, R2, F, p).
tidy_adonis <- function(a) {
  df <- as.data.frame(a); df$term <- rownames(df); rownames(df) <- NULL
  df[, intersect(c("term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)"), names(df))]
}

# ---- fresh object builders (non-rarefied NO_HOST -> in-R rarefy) -------------

.tab_path <- function(ps_n) file.path(root, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_table_filtd_NO_HOST.qza", ps_n))
.tax_path <- function(ps_n) file.path(root, "output_data", "06_Generate_Output",
  sprintf("primerset%d_all_p985_taxa_filtd_ALL.qza", ps_n))

#' Load canonical (reconciled) metadata, keyed by sampleid, WITH compatibility
#' aliases (Locality_Name / Sample_Name / Region / Parasite_status) so the
#' step-07 Rmds can use either name for the canonical columns.
load_canonical_meta <- function() {
  if (!file.exists(CANON_META_PATH))
    stop("canonical_metadata.tsv not found. Run code/07_Analysis/_reconcile_metadata.R first.")
  m <- as.data.frame(readr::read_tsv(CANON_META_PATH, show_col_types = FALSE))
  m$Locality_Name   <- m$creek
  m$Sample_Name     <- m$sampleid
  m$Region          <- m$region2
  m$Parasite_status <- ifelse(is.na(m$Parasite), NA_character_,
                              ifelse(m$Parasite > 0, "Yes", "No"))
  m
}

#' Build a NON-rarefied phyloseq object for one primer set from the host-filtered
#' NO_HOST table + taxonomy + canonical metadata. Drops the stray "NA" column.
build_ps_raw <- function(ps_n, meta = load_canonical_meta()) {
  feat <- read_qza(.tab_path(ps_n))$data
  feat <- feat[, colnames(feat) != "NA", drop = FALSE]
  tax  <- read_qza(.tax_path(ps_n))$data %>% parse_taxonomy()
  keep <- intersect(colnames(feat), meta$sampleid)
  feat <- feat[, keep, drop = FALSE]
  m <- meta[match(keep, meta$sampleid), , drop = FALSE]; rownames(m) <- m$sampleid
  ps <- phyloseq(otu_table(as.matrix(feat), taxa_are_rows = TRUE),
                 tax_table(as.matrix(tax)), sample_data(m))
  prune_taxa(taxa_sums(ps) > 0, ps)
}

#' Rarefy to a common depth with a fixed seed (equal library sizes).
rarefy_to <- function(ps, depth = ANALYSIS_DEPTH, seed = RERUN_SEED) {
  suppressWarnings(rarefy_even_depth(ps, sample.size = depth, rngseed = seed,
                                     replace = FALSE, trimOTUs = TRUE, verbose = FALSE))
}

#' Collapse an ASV-level phyloseq to Family rank (Track B grain).
family_glom <- function(ps) {
  psf <- tax_glom(ps, taxrank = "Family", NArm = TRUE)
  fam <- clean_family_name(as.character(tax_table(psf)[, "Family"]))
  psf <- prune_taxa(!is.na(fam), psf)
  taxa_names(psf) <- make.unique(clean_family_name(as.character(tax_table(psf)[, "Family"])))
  psf
}

#' Track A ASV abundance floor. Applied PER ANALYSIS, never to the
#' shared object. Filtering after rarefaction unequalizes per-sample sums, so
#' Track A distances must be computed on proportions / presence downstream.
track_A_filter <- function(ps, min_prev = TRACKA_MIN_PREV, min_reads = TRACKA_MIN_READS) {
  filter_taxa(ps, function(x) sum(x > 0) >= min_prev && sum(x) >= min_reads, TRUE)
}

# ---- convenient subsetters (operate on canonical metadata columns) ----------
subset_pk        <- function(ps) subset_samples(ps, is_pk)
subset_pk_core   <- function(ps) subset_samples(ps, pk_core)
subset_pk_design <- function(ps) subset_samples(ps, pk_core | (is_pk & role == "outlier"))
subset_bale      <- function(ps) subset_samples(ps, creek == "Bale Creek")

#' P. kingsleyae CORE-creek model object at a grain. "family" -> Track B glom;
#' "asv" -> Track A floor. Prunes to complete cases on the Stage-4 covariates.
MODEL_VARS <- c("Waveform_Type", "region2", "Sex", "body_size", "Parasite")
pk_core_model_ps <- function(ps, grain = c("family", "asv")) {
  grain <- match.arg(grain)
  psx <- subset_pk_core(ps)
  psx <- if (grain == "family") family_glom(psx) else track_A_filter(psx)
  sd <- as(sample_data(psx), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, MODEL_VARS, drop = FALSE])]
  psx <- prune_samples(keep, psx); psx <- prune_taxa(taxa_sums(psx) > 0, psx)
  sample_data(psx)$Parasite <- factor(sample_data(psx)$Parasite)
  psx
}

#' Build rarefied ps1/ps2 (+ raw) at a given depth. Returns a list.
rr_objects <- function(depth = ANALYSIS_DEPTH, meta = load_canonical_meta()) {
  raw1 <- build_ps_raw(1, meta); raw2 <- build_ps_raw(2, meta)
  list(depth = depth, raw = list(ps1 = raw1, ps2 = raw2),
       rare = list(ps1 = rarefy_to(raw1, depth), ps2 = rarefy_to(raw2, depth)))
}

# ---- distances + models (on proportions / presence-absence) -----------------
otu_prop_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  rs <- rowSums(m); rs[rs == 0] <- 1; m / rs
}
otu_pa_matrix <- function(ps) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m); (m > 0) * 1
}
diet_dist <- function(ps, metric = c("bray", "jaccard")) {
  metric <- match.arg(metric)
  if (metric == "bray") vegdist(otu_prop_matrix(ps), method = "bray")
  else vegdist(otu_pa_matrix(ps), method = "jaccard", binary = TRUE)
}
complete_cases_ps <- function(ps, vars) {
  sd <- as(sample_data(ps), "data.frame")
  keep <- rownames(sd)[stats::complete.cases(sd[, vars, drop = FALSE])]
  prune_taxa(taxa_sums(prune_samples(keep, ps)) > 0, prune_samples(keep, ps))
}
meta_df <- function(ps) as(sample_data(ps), "data.frame")

#' Marginal (Type III) PERMANOVA -> tidy term table.
marginal_adonis <- function(dist, meta, rhs, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  a <- adonis2(stats::as.formula(paste("dist ~", rhs)), data = meta,
               permutations = nperm, by = "margin")
  tidy_adonis(a)
}
#' betadisper + permutest per factor (heterogeneous dispersion => centroid claim
#' cannot be read cleanly; Section 4.3). NA/1-level safe.
betadisper_all <- function(dist, meta, factors, nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  do.call(rbind, lapply(factors, function(f) {
    g <- meta[[f]]; ok <- !is.na(g)
    if (length(unique(g[ok])) < 2)
      return(data.frame(factor = f, disp_F = NA, disp_p = NA, note = "fewer than 2 levels"))
    d <- as.dist(as.matrix(dist)[ok, ok])
    pt <- permutest(betadisper(d, factor(g[ok])), permutations = nperm)
    data.frame(factor = f, disp_F = pt$tab[1, "F"], disp_p = pt$tab[1, "Pr(>F)"], note = "")
  }))
}
#' Exact site-permutation test (Section 4.4): waveform is a creek-level property;
#' permute whole creeks, rank the true labeling, report the attainable floor.
exact_site_perm_test <- function(dist, meta, group_col = "Waveform_Type", site_col = "creek") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[group_col]]) & !is.na(meta[[site_col]])
  D <- D[ok, ok]; meta <- meta[ok, , drop = FALSE]
  site <- as.character(meta[[site_col]]); grp <- as.character(meta[[group_col]])
  # split()+vapply for the same reason as creek_pair_distances(): tapply yields a
  # 1D array that silently propagates into downstream data.frame columns.
  chk <- vapply(split(grp, site), function(x) length(unique(x)), integer(1))
  if (any(chk != 1))
    stop("exact_site_perm_test: a creek carries >1 group; not creek-level.")
  creek_grp <- vapply(split(grp, site), function(x) unique(x)[1], character(1))
  creeks <- names(creek_grp); C <- length(creeks)
  groups <- unique(creek_grp)
  if (length(groups) != 2) stop("exact_site_perm_test: need exactly 2 groups.")
  n_g1 <- sum(creek_grp == groups[1])
  pseudoF <- function(lab_by_creek) {
    g <- factor(lab_by_creek[site])
    adonis2(as.dist(D) ~ g, permutations = 0, by = NULL)$F[1]
  }
  F_obs <- pseudoF(creek_grp)
  combos <- utils::combn(creeks, n_g1, simplify = FALSE)

  # DEDUPLICATE TO DISTINCT PARTITIONS. combn() enumerates LABELINGS, but a 2-way
  # split and its mirror are the same partition and pseudo-F is invariant to which
  # side is called group 1. When the two groups are equal-sized (the 2-vs-2 case
  # here) combn() therefore lists every partition exactly twice, and without this
  # step floor_p = 1/length(Fs) would report a p-value the design can never attain:
  # with 4 creeks 1/6 = 0.167 when the true minimum is 1/3 = 0.333. p_exact is
  # unaffected (the duplicates cancel in the ratio); n_partitions and floor_p are
  # not. Canonicalise on whichever side holds the first creek, then keep uniques.
  # Unequal group sizes cannot collide, so this is a no-op in that case.
  canon <- vapply(combos, function(sel) {
    side <- if (creeks[1] %in% sel) sel else setdiff(creeks, sel)
    paste(sort(side), collapse = "|")
  }, character(1))
  combos <- combos[!duplicated(canon)]

  Fs <- vapply(combos, function(sel) {
    lab <- setNames(rep(groups[2], C), creeks); lab[sel] <- groups[1]; pseudoF(lab)
  }, numeric(1))

  # Per-partition detail, so a null result can be reported as "the waveform split
  # ranks k of n" and the winning split can be named, rather than as a bare p.
  obs_side <- names(creek_grp)[creek_grp == groups[1]]
  part_tab <- data.frame(
    partition = vapply(combos, function(sel) sprintf("{%s} vs {%s}",
                         paste(sort(sel), collapse = ", "),
                         paste(sort(setdiff(creeks, sel)), collapse = ", ")), character(1)),
    F = Fs,
    is_observed = vapply(combos, function(sel)
      setequal(sel, obs_side) || setequal(sel, setdiff(creeks, obs_side)), logical(1)),
    stringsAsFactors = FALSE)
  part_tab <- part_tab[order(-part_tab$F), ]
  part_tab$rank <- seq_len(nrow(part_tab))
  rownames(part_tab) <- NULL

  list(F_obs = F_obs, p_exact = mean(Fs >= F_obs), n_partitions = length(Fs),
       floor_p = 1 / length(Fs), creeks = creeks, creek_grp = creek_grp,
       partitions = part_tab,
       obs_rank = part_tab$rank[part_tab$is_observed][1],
       best_partition = part_tab$partition[1])
}

#' Creek decomposition (Section 4.5): how much of the among-creek signal does the
#' waveform contrast actually capture?
#'
#' Creek is perfectly aliased with waveform in this design (each creek carries one
#' waveform), so creek CANNOT be tested marginally alongside it -- vegan collapses
#' waveform to 0 df. What IS estimable is the nested decomposition: creek's
#' (n_creeks - 1) df split into the 1-df waveform contrast plus the remaining
#' among-creek df. Because waveform is 1 of those df, an ARBITRARY contrast would
#' capture ~1/(n_creeks - 1) of creek's R2 by chance; `share_vs_chance` is the
#' observed share divided by that expectation, so 1.0 means "no better than an
#' arbitrary way of splitting these creeks". This is a pure effect-size statement
#' and does not depend on the number of fish.
#'
#' Returns a one-row summary plus the three constituent adonis2 tables. The
#' covariate terms are permuted WITHIN creek (how(blocks = creek)), which is the
#' correct restriction for fish-level traits; the waveform p-value is still a
#' fish-level number and is deliberately NOT returned as inferential.
creek_decomposition <- function(dist, meta, group_col = "Waveform_Type",
                                site_col = "creek", covars = character(0),
                                nperm = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  ok <- !is.na(meta[[group_col]]) & !is.na(meta[[site_col]])
  if (length(covars)) ok <- ok & stats::complete.cases(meta[, covars, drop = FALSE])
  D <- as.dist(as.matrix(dist)[ok, ok]); md <- meta[ok, , drop = FALSE]
  md[[site_col]]  <- factor(as.character(md[[site_col]]))
  md[[group_col]] <- factor(as.character(md[[group_col]]))
  n_creeks <- nlevels(md[[site_col]])
  if (n_creeks < 2) stop("creek_decomposition: need >= 2 creeks.")

  f <- function(rhs) stats::as.formula(paste("D ~", rhs))

  # (a) creek alone: the total among-creek signal, the ceiling on any site-level term
  a_creek <- tidy_adonis(adonis2(f(site_col), data = md, permutations = nperm, by = "terms"))
  # (b) nested, waveform first: creek's df split into the waveform contrast + rest
  a_nest  <- tidy_adonis(adonis2(f(paste(group_col, "+", site_col)), data = md,
                                 permutations = nperm, by = "terms"))
  # (c) creek first: waveform is dropped entirely -- it explains no variance creek
  #     does not already explain. The clearest single statement of the confound.
  a_rev   <- tidy_adonis(adonis2(f(paste(site_col, "+", group_col)), data = md,
                                 permutations = nperm, by = "terms"))

  # (d) covariates controlled for creek, permuted within creek. Waveform is carried
  #     in the formula only to show it collapse to 0 df under a marginal fit.
  a_cov <- NULL
  if (length(covars)) {
    ctrl <- permute::how(nperm = nperm, blocks = md[[site_col]])
    a_cov <- tidy_adonis(adonis2(
      f(paste(c(group_col, site_col, covars), collapse = " + ")),
      data = md, permutations = ctrl, by = "margin"))
    # Blocking on creek means no permutation ever moves a fish between creeks, so
    # creek-level terms are held fixed and their p-values are not interpretable
    # (creek cannot be tested by a design that never permutes it; waveform is 0 df
    # regardless). Only the within-creek fish-level covariates have valid p here.
    a_cov$valid_p <- a_cov$term %in% covars
  }

  gr <- function(tab, term) tab$R2[tab$term == term][1]
  ss <- function(tab, term) tab$SumOfSqs[tab$term == term][1]
  dfv <- function(tab, term) tab$Df[tab$term == term][1]

  r2_creek <- gr(a_creek, site_col)
  r2_wave  <- gr(a_nest,  group_col)
  ss_wave  <- ss(a_nest,  group_col)
  ss_rest  <- ss(a_nest,  site_col)      # creek WITHIN waveform
  df_rest  <- dfv(a_nest, site_col)
  chance   <- 1 / (n_creeks - 1)         # waveform is 1 of creek's df

  # Bray-Curtis is SEMI-METRIC: the Gower-centred matrix can carry negative
  # eigenvalues, so a sequential adonis2 term is free to return a NEGATIVE sum of
  # squares. When that happens for the waveform contrast, "share of creek R2" is
  # not a share of anything and the ratio to chance is meaningless -- a negative
  # over a positive is not a proportion. We flag it and return NA for the derived
  # ratios rather than printing a negative percentage. The conclusion is unchanged
  # and if anything blunter: the waveform split accounts for NONE of the
  # among-creek signal. Callers should report the flag, not silently drop the row.
  degenerate <- !is.finite(r2_wave) || !is.finite(r2_creek) ||
                r2_wave <= 0 || r2_creek <= 0
  share    <- if (degenerate) NA_real_ else r2_wave / r2_creek
  f_vs_ck  <- (ss_wave / 1) / (ss_rest / df_rest)

  summary_row <- data.frame(
    n_creeks        = n_creeks,
    df_creek        = dfv(a_creek, site_col),
    R2_creek        = r2_creek,
    R2_waveform     = r2_wave,
    share_of_creek  = share,
    chance_share    = chance,
    share_vs_chance = if (degenerate) NA_real_ else share / chance,
    # waveform tested against among-creek variation -- the correct error term
    F_vs_creek      = f_vs_ck,
    # TRUE when the waveform SS is non-positive (semi-metric artefact, or simply
    # no signal): the ratios above are NA and the row must be read as "none".
    ss_nonpositive  = degenerate,
    # TRUE if creek-first drops waveform entirely (0 df or absent)
    waveform_dropped = !(group_col %in% a_rev$term) ||
                        isTRUE(dfv(a_rev, group_col) == 0),
    stringsAsFactors = FALSE)

  list(summary = summary_row, creek_only = a_creek, nested = a_nest,
       creek_first = a_rev, covariates_within_creek = a_cov)
}

# =============================================================================
# SECTION 4: three claims, three tools.
#
# One marginal PERMANOVA cannot answer three questions at three different units
# of replication. It answers one well (fish-level traits),
# one badly (creek separation: R2 is a variance ratio, not a separation measure,
# and it badly understates four near-disjoint clouds when within-group dispersion
# is large) and one not at all (waveform: 0 df, aliased into creek).
#
# The helpers below supply the two tools PERMANOVA was standing in for:
#   creek_separation()        -- Claim 1, descriptive: are the creeks distinct?
#   creek_pair_distances()    -- Claim 2: does waveform organise the creeks?
# plus the two that make the fish-level claim honest:
#   within_creek_trait_tests()-- per-creek effect sizes (consistency, not power)
#   loco_refit()              -- leave-one-creek-out robustness of the pooled fit
# =============================================================================

#' Claim 1 (descriptive): how separated are the creeks in diet space?
#'
#' Deliberately p-value-free. This is a statement about the fish that were
#' sampled, not an inference to a population of creeks, so the creek-level
#' pseudoreplication that governs 4.4 does not apply. Three complementary views:
#'
#'   * nearest-neighbour concordance -- the share of fish whose closest fish in
#'     diet space comes from the same creek, against the EXACT random baseline
#'     sum(n_c(n_c-1)) / (N(N-1)) rather than an assumed 1/n_creeks (the creeks
#'     are unequal, so the naive baseline is wrong).
#'   * mean silhouette width -- separation and tightness together; unlike a
#'     centroid test it degrades gracefully when dispersion is heterogeneous,
#'     which it is here (betadisper flags every PS1 factor).
#'   * mean within- vs between-creek dissimilarity (vegan::meandist).
creek_separation <- function(dist, meta, site_col = "creek") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[site_col]])
  D <- D[ok, ok, drop = FALSE]; meta <- meta[ok, , drop = FALSE]
  site <- factor(as.character(meta[[site_col]]))
  N <- length(site)
  if (N < 3 || nlevels(site) < 2)
    stop("creek_separation: need >= 3 samples across >= 2 creeks.")

  ## nearest neighbour (exclude self via Inf on the diagonal of a COPY)
  Dnn <- D; diag(Dnn) <- Inf
  nn  <- apply(Dnn, 1, which.min)
  nn_conc <- mean(site[nn] == site)
  nc <- as.numeric(table(site))
  nn_base <- sum(nc * (nc - 1)) / (N * (N - 1))

  ## silhouette (needs the untouched diagonal)
  sil <- cluster::silhouette(as.integer(site), as.dist(D))
  per_creek <- vapply(split(sil[, "sil_width"], site), mean, numeric(1))

  ## mean within- vs between-creek dissimilarity
  md <- vegan::meandist(as.dist(D), grouping = site)
  within_mean  <- mean(diag(md))
  between_mean <- mean(md[lower.tri(md)])

  list(
    summary = data.frame(
      n_samples      = N,
      n_creeks       = nlevels(site),
      nn_concordance = nn_conc,
      nn_baseline    = nn_base,
      nn_lift        = nn_conc / nn_base,
      mean_silhouette = mean(sil[, "sil_width"]),
      within_mean    = within_mean,
      between_mean   = between_mean,
      between_within = between_mean / within_mean,
      stringsAsFactors = FALSE),
    per_creek = data.frame(creek = names(per_creek),
                           n = as.numeric(table(site)),
                           silhouette = as.numeric(per_creek),
                           stringsAsFactors = FALSE),
    meandist = md)
}

#' Claim 2: are same-waveform creeks more similar to each other?
#'
#' A four-object question, so it is answered on four objects rather than by
#' modelling 87 fish. Returns all pairwise creek distances with each pair
#' labelled same-waveform or cross-waveform. Two of the six pairs are
#' same-waveform; if those are not the small ones, waveform does not organise
#' the creeks and no p-value is needed to see it.
#'
#' Reported TWO ways, because they can disagree when dispersion is heterogeneous:
#'   d_mean     -- mean between-creek dissimilarity (vegan::meandist). No
#'                 embedding, no eigenvalue trouble, but blends centroid
#'                 separation with within-creek spread.
#'   d_centroid -- distance between creek centroids in principal-coordinate
#'                 space, taken from betadisper. Bray-Curtis is semi-metric, so
#'                 the PCoA carries negative eigenvalues (typically ~40% of axes
#'                 here); the squared distance therefore SUBTRACTS the imaginary
#'                 component rather than ignoring it. Ignoring it inflates every
#'                 distance and can reorder the pairs.
#' Agreement between the two is the robustness check.
creek_pair_distances <- function(dist, meta, site_col = "creek",
                                 group_col = "Waveform_Type") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[site_col]]) & !is.na(meta[[group_col]])
  D <- D[ok, ok, drop = FALSE]; meta <- meta[ok, , drop = FALSE]
  site <- factor(as.character(meta[[site_col]]))
  grp  <- as.character(meta[[group_col]])
  if (nlevels(site) < 2) stop("creek_pair_distances: need >= 2 creeks.")

  # split()+vapply, NOT tapply(): tapply returns a 1D ARRAY, and a 1D array
  # survives unlist()/unname() and propagates through `==` into a logical array.
  # dplyr::if_else() rejects arrays ("condition must be a logical vector, not a
  # logical 1D array"), so a tapply result leaking into a data.frame column breaks
  # every downstream consumer. vapply over split() returns a plain named vector.
  chk <- vapply(split(grp, site), function(x) length(unique(x)), integer(1))
  if (any(chk != 1))
    stop("creek_pair_distances: a creek carries >1 group; not a site-level property.")
  site_grp <- vapply(split(grp, site), function(x) unique(x)[1], character(1))

  md <- vegan::meandist(as.dist(D), grouping = site)

  bd  <- vegan::betadisper(as.dist(D), site)
  cen <- bd$centroids
  pos <- bd$eig > 0
  cdist <- function(a, b) {
    dif <- (cen[a, ] - cen[b, ])^2
    sqrt(max(0, sum(dif[pos]) - sum(dif[!pos])))
  }

  creeks <- levels(site)
  pr <- utils::combn(creeks, 2, simplify = FALSE)
  out <- data.frame(
    creek_a    = vapply(pr, `[`, character(1), 1),
    creek_b    = vapply(pr, `[`, character(1), 2),
    stringsAsFactors = FALSE)
  # as.character()/as.vector() rather than unname(): strips dim as well as names,
  # so these stay plain vectors no matter what the lookup returns.
  out$group_a    <- as.character(site_grp[out$creek_a])
  out$group_b    <- as.character(site_grp[out$creek_b])
  out$same_group <- as.vector(out$group_a == out$group_b)
  stopifnot(is.null(dim(out$same_group)), is.logical(out$same_group))
  out$d_mean     <- mapply(function(a, b) md[a, b], out$creek_a, out$creek_b)
  out$d_centroid <- mapply(cdist, out$creek_a, out$creek_b)
  out <- out[order(-out$d_mean), ]
  out$rank_mean     <- seq_len(nrow(out))
  out$rank_centroid <- rank(-out$d_centroid, ties.method = "min")
  rownames(out) <- NULL

  same <- out[out$same_group, ]
  list(pairs = out, meandist = md,
       summary = data.frame(
         n_pairs            = nrow(out),
         n_same_group       = nrow(same),
         # Where do the same-waveform pairs sit among all pairs? If waveform
         # organised the creeks they would hold the smallest ranks.
         same_ranks_mean    = paste(sort(same$rank_mean), collapse = ","),
         largest_pair       = sprintf("%s vs %s (%s)", out$creek_a[1], out$creek_b[1],
                                      ifelse(out$same_group[1], "SAME waveform",
                                             "cross-waveform")),
         largest_is_same    = out$same_group[1],
         mean_d_same        = mean(same$d_mean),
         mean_d_cross       = mean(out$d_mean[!out$same_group]),
         ranks_concordant   = identical(out$rank_mean, out$rank_centroid),
         stringsAsFactors = FALSE))
}

#' Claim 3, layer 1: per-creek fish-level trait tests.
#'
#' Fits each creek separately, so the four results are genuinely independent
#' replicates of the same question. n is ~17-22 per creek here, so these are for
#' CONSISTENCY OF DIRECTION AND MAGNITUDE, not for significance -- the pooled
#' creek-controlled fit in 4.2 is the formal test and loco_refit() is its
#' robustness check. Per the locked decision rule, per-creek p-values are
#' reported but never used as the claim criterion.
#'
#' Cells that cannot be fitted are RETURNED with a reason rather than dropped:
#' Sex has three levels and ~20 fish per creek, so some creek x primer-set cells
#' will have a level with too few fish. Silent omission would read as "tested and
#' null" when the truth is "not testable".
within_creek_trait_tests <- function(dist, meta, traits, site_col = "creek",
                                     nperm = 999, seed = NULL, min_n = 8,
                                     min_cell = 3) {
  D <- as.matrix(dist)
  creeks <- sort(unique(stats::na.omit(as.character(meta[[site_col]]))))
  rows <- list()

  for (ck in creeks) {
    sel <- which(!is.na(meta[[site_col]]) & as.character(meta[[site_col]]) == ck)
    if (!length(sel)) next
    cc  <- stats::complete.cases(meta[sel, traits, drop = FALSE])
    sel <- sel[cc]
    md  <- meta[sel, , drop = FALSE]
    n   <- length(sel)

    usable <- character(0)
    for (tr in traits) {
      v <- md[[tr]]
      reason <- NA_character_
      if (n < min_n) {
        reason <- sprintf("n=%d < %d", n, min_n)
      } else if (is.numeric(v)) {
        if (!is.finite(stats::sd(v)) || stats::sd(v) == 0)
          reason <- "no variation"
      } else {
        v <- droplevels(factor(v)); tb <- table(v)
        if (nlevels(v) < 2) reason <- sprintf("only %d level present", nlevels(v))
        else if (min(tb) < min_cell)
          reason <- sprintf("smallest level n=%d < %d", min(tb), min_cell)
      }
      if (is.na(reason)) usable <- c(usable, tr)
      else rows[[paste(ck, tr)]] <- data.frame(
        creek = ck, trait = tr, n = n, Df = NA_integer_, R2 = NA_real_,
        F = NA_real_, p = NA_real_, status = paste("skipped:", reason),
        stringsAsFactors = FALSE)
    }
    if (!length(usable)) next

    mdf <- md
    for (tr in usable)
      if (!is.numeric(mdf[[tr]])) mdf[[tr]] <- droplevels(factor(mdf[[tr]]))
    dd <- as.dist(D[sel, sel])
    if (!is.null(seed)) set.seed(seed)
    a <- tryCatch(
      tidy_adonis(adonis2(stats::as.formula(paste("dd ~", paste(usable, collapse = " + "))),
                          data = mdf, permutations = nperm, by = "margin")),
      error = function(e) NULL)
    if (is.null(a)) {
      for (tr in usable) rows[[paste(ck, tr)]] <- data.frame(
        creek = ck, trait = tr, n = n, Df = NA_integer_, R2 = NA_real_,
        F = NA_real_, p = NA_real_, status = "skipped: adonis2 failed",
        stringsAsFactors = FALSE)
      next
    }
    for (tr in usable) {
      i <- which(a$term == tr)[1]
      rows[[paste(ck, tr)]] <- data.frame(
        creek = ck, trait = tr, n = n,
        Df = if (is.na(i)) NA_integer_ else a$Df[i],
        R2 = if (is.na(i)) NA_real_ else a$R2[i],
        F  = if (is.na(i)) NA_real_ else a$F[i],
        p  = if (is.na(i)) NA_real_ else a$`Pr(>F)`[i],
        status = "fit", stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  out <- out[order(out$trait, out$creek), ]
  rownames(out) <- NULL
  out
}

#' Claim 3, layer 3: leave-one-creek-out refit of the pooled model.
#'
#' The locked rule requires the pooled creek-controlled result to survive
#' dropping any single creek, so that no term rides on one site. Waveform stays
#' aliased at 0 df with three creeks just as it is with four, which is itself
#' worth seeing in the output.
loco_refit <- function(dist, meta, rhs, site_col = "creek", nperm = 999, seed = NULL) {
  D <- as.matrix(dist)
  creeks <- sort(unique(stats::na.omit(as.character(meta[[site_col]]))))
  rows <- lapply(creeks, function(drop_ck) {
    keep <- which(!is.na(meta[[site_col]]) & as.character(meta[[site_col]]) != drop_ck)
    if (length(keep) < 10) return(NULL)
    md <- meta[keep, , drop = FALSE]
    md[[site_col]] <- droplevels(factor(as.character(md[[site_col]])))
    a <- tryCatch(marginal_adonis(as.dist(D[keep, keep]), md, rhs,
                                  nperm = nperm, seed = seed),
                  error = function(e) NULL)
    if (is.null(a)) return(NULL)
    a$dropped <- drop_ck; a$n <- length(keep); a
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}


#' Ordination fidelity: how much should we trust a 2-D PCoA of this matrix?
#'
#' Motivation: the Section 4 PCoA gives a confident but WRONG reading: the two
#' TP creeks look like the most dissimilar pair on PC1-PC2 and are in fact rank
#' 3-4 of 6 in full Bray-Curtis space. A projection carrying ~20% of the
#' variance reorders the creeks. This function quantifies that risk so an
#' ordination is never read for separation without its limits attached.
#'
#'   var_explained_k -- share of (positive) eigenvalue mass in the first k axes.
#'   cor_pearson/spearman -- agreement between the ORIGINAL dissimilarities and
#'     the Euclidean distances reconstructed from the k-D plot. This is the direct
#'     question "does the picture reproduce the data?"; everything else is proxy.
#'   prop_ge_* -- distance saturation. Bray-Curtis is capped at 1, and once most
#'     pairs sit near the cap the ordination cannot place them faithfully and tends
#'     to manufacture arch / radial geometry out of ties.
#'   arch_r2 -- R2 of PC2 ~ poly(PC1, 2). A high value is the classic arch effect,
#'     i.e. axis 2 is a mathematical artefact of axis 1 rather than a second
#'     gradient.
#'   neg_eig_fraction -- non-Euclidean mass (semi-metric), which no real-plane plot
#'     can represent at all.
ordination_fidelity <- function(dist, k = 2) {
  d0 <- as.dist(dist)
  cm <- cmdscale(d0, k = k, eig = TRUE)
  eig <- cm$eig
  pos <- eig[eig > 0]
  pts <- cm$points
  d2  <- stats::dist(pts)
  v   <- as.vector(d0)

  arch_r2 <- NA_real_
  if (k >= 2 && stats::sd(pts[, 1]) > 0 && stats::sd(pts[, 2]) > 0)
    arch_r2 <- tryCatch(
      summary(stats::lm(pts[, 2] ~ stats::poly(pts[, 1], 2)))$r.squared,
      error = function(e) NA_real_)

  data.frame(
    n_samples        = nrow(pts),
    k                = k,
    var_explained_k  = sum(pos[seq_len(min(k, length(pos)))]) / sum(pos),
    cor_pearson      = stats::cor(v, as.vector(d2), method = "pearson"),
    cor_spearman     = stats::cor(v, as.vector(d2), method = "spearman"),
    median_dist      = stats::median(v),
    max_dist         = max(v),
    prop_ge_090      = mean(v >= 0.90),
    prop_ge_095      = mean(v >= 0.95),
    prop_ge_099      = mean(v >= 0.99),
    arch_r2          = arch_r2,
    neg_eig_fraction = sum(abs(eig[eig < 0])) / sum(abs(eig)),
    stringsAsFactors = FALSE)
}

#' Every pairwise dissimilarity, classified for the Section 4.2 distribution panel.
#'
#' Three classes, which between them carry BOTH claims in one picture and without
#' any projection:
#'   "within creek"                -- the reference distribution
#'   "between creek, same waveform"
#'   "between creek, diff waveform"
#' Claim 1 holds if the within distribution sits left of the two between ones.
#' Claim 2 FAILS if the two between distributions coincide -- which is the honest
#' way to display a null, because the reader sees the comparison rather than being
#' told an effect is absent.
#'
#' Note these are FISH pairs, so the panel is descriptive only; the creek-level
#' unit of inference is handled in 4.4.
#'
#' `unit_label` names the grouping unit in the class labels ONLY. It defaults to
#' "creek" (Section 4.2); Stage 3 passes "species" to run the same
#' three-class comparison on the Bale assemblage, where the grouping unit is
#' species rather than creek (03_community_baseline.Rmd).
pairwise_distance_classes <- function(dist, meta, site_col = "creek",
                                      group_col = "Waveform_Type",
                                      unit_label = "creek") {
  D <- as.matrix(dist)
  ok <- !is.na(meta[[site_col]]) & !is.na(meta[[group_col]])
  D <- D[ok, ok, drop = FALSE]; meta <- meta[ok, , drop = FALSE]
  site <- as.character(meta[[site_col]]); grp <- as.character(meta[[group_col]])
  n <- length(site)
  if (n < 3) stop("pairwise_distance_classes: need >= 3 samples.")

  lv <- c(sprintf("within %s", unit_label),
          sprintf("between %s, same waveform", unit_label),
          sprintf("between %s, diff waveform", unit_label))

  idx <- which(upper.tri(D), arr.ind = TRUE)
  i <- idx[, 1]; j <- idx[, 2]
  same_site <- site[i] == site[j]
  same_grp  <- grp[i]  == grp[j]
  cls <- ifelse(same_site, lv[1], ifelse(same_grp, lv[2], lv[3]))
  data.frame(
    d = as.vector(D[idx]),
    class = factor(cls, levels = lv),
    stringsAsFactors = FALSE)
}
