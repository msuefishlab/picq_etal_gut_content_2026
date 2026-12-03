#!/usr/bin/env Rscript
# build_tables.R — turn current 07_Analysis CSV outputs into pandoc pipe-table
# fragments (TabS<n>.md, plus TabS1.csv and TabS15{a,b,c}.csv) for the supplement. Plain Rscript; no Rmd.
# Usage (from anywhere inside the repo):  Rscript code/07_Analysis/supplement/build_tables.R
# Output directory: $SUPP_BUILD_DIR if set, else output_data/07_Analysis/supplement_tables/.

suppressWarnings(suppressMessages({
  ROOT  <- tryCatch(trimws(system("git rev-parse --show-toplevel", intern = TRUE)),
                    error = function(e) normalizePath(".."))
}))
A7    <- file.path(ROOT, "output_data", "07_Analysis")
BUILD <- Sys.getenv("SUPP_BUILD_DIR", file.path(ROOT, "output_data", "07_Analysis", "supplement_tables"))
dir.create(BUILD, showWarnings = FALSE, recursive = TRUE)

rd <- function(...) read.csv(file.path(A7, ...), stringsAsFactors = FALSE, check.names = FALSE)

## ---- formatting helpers -------------------------------------------------
fmtp <- function(p) {
  ifelse(is.na(p), "—",
    ifelse(p < 1e-4, "<0.0001", formatC(p, format = "g", digits = 2)))
}
fnum <- function(x, d = 3) ifelse(is.na(x), "—", formatC(round(x, d), format = "f", digits = d))
r2p  <- function(r2, p) paste0(fnum(r2, 3), " (", fmtp(p), ")")

write_tbl <- function(n, caption, df, align = NULL, col.names = colnames(df)) {
  tab <- knitr::kable(df, format = "pipe", align = align, col.names = col.names,
                      row.names = FALSE)
  frag <- c(paste0("**Table S", n, ".** ", caption), "", tab, "")
  writeLines(frag, file.path(BUILD, sprintf("TabS%d.md", n)))
  message(sprintf("  wrote TabS%d.md (%d rows)", n, nrow(df)))
}

## ---- S1: fish sampled, by species x site, with primer-set coverage --------
# All 186 fish: canonical metadata for species/site, the primer-set sample sheets for which fish were
# sequenced. The published supplement carries the same table (with rotated site headers).
meta <- read.delim(file.path(A7, "canonical_metadata.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
meta <- meta[!duplicated(meta$sampleid), ]
seqd <- function(ps) {
  x <- read.delim(file.path(ROOT, "input_data", "metadata", sprintf("primerset%d_sample_to_fish.tsv", ps)),
                  comment.char = "#", stringsAsFactors = FALSE)
  intersect(x$fish_id, meta$sampleid)
}
ps1_fish <- seqd(1); ps2_fish <- seqd(2)
sites <- c("Bale Creek" = "Balé", "Mengono Creek" = "Mengono", "Iboundji Creek" = "Iboundji",
           "Bambomo Creek" = "Bambomo", "Ipassa Creek" = "Ipassa", "Emon River" = "Emon",
           "Bengue Creek" = "Bengue", "Louetsi River" = "Louetsi")
stopifnot(nrow(meta) == 186, length(unique(meta$Species)) == 16, setequal(names(sites), unique(meta$creek)),
          length(ps1_fish) == 183, length(ps2_fish) == 149, length(intersect(ps1_fish, ps2_fish)) == 146)
pk  <- meta[meta$Species == "Paramormyrops kingsleyae", ]
pkw <- tapply(pk$Waveform_Type, pk$creek, function(w) paste(sort(unique(w)), collapse = "/"))
site_hdr <- ifelse(names(sites) %in% names(pkw), paste0(sites, " (", pkw[names(sites)], ")"), sites)
spp <- sort(unique(meta$Species), method = "radix")
ct  <- table(factor(meta$Species, levels = spp), factor(meta$creek, levels = names(sites)))
dash <- function(x) ifelse(x == 0, "–", as.character(x))
fmt_sp <- function(s) ifelse(grepl(" spp\\. ", s), sub("^(\\S+) (spp\\. .*)$", "*\\1* \\2", s), paste0("*", s, "*"))
s1 <- data.frame(Species = fmt_sp(spp), check.names = FALSE)
for (k in seq_along(sites)) s1[[site_hdr[k]]] <- dash(as.vector(ct[, k]))
s1$Total <- as.vector(rowSums(ct))
s1$PS1   <- vapply(spp, function(s) sum(meta$sampleid[meta$Species == s] %in% ps1_fish), integer(1))
s1$PS2   <- vapply(spp, function(s) sum(meta$sampleid[meta$Species == s] %in% ps2_fish), integer(1))
tot <- c("**Total**", as.character(colSums(ct)), nrow(meta), length(ps1_fish), length(ps2_fish))
s1[] <- lapply(s1, as.character)
s1 <- rbind(s1, setNames(as.list(tot), names(s1)))
TABS1_CAPTION <- paste(
  "Fish sampled for this study, by species and collecting site (Gabon, July–August 2019): 186 mormyrids of 16",
  "species from eight sites. Emon and Louetsi are rivers; the other sites are creeks. The letters after a site",
  "give the EOD waveform of *P. kingsleyae* there (TP, triphasic; BP, biphasic); no *P. kingsleyae* were",
  "collected at Bengue or Louetsi. PS1 and PS2 count the fish whose gut contents were sequenced with each primer",
  "set (146 with both). Sample sizes for each analysis, after read-depth filtering and rarefaction, are given",
  "with that analysis (e.g. Table 2 of the main text; Table S2). –, none collected.")
write_tbl(1, TABS1_CAPTION, s1, align = c("l", rep("c", ncol(s1) - 1)))
write.csv(s1, file.path(BUILD, "TabS1.csv"), row.names = FALSE)   # the same table as CSV

## ---- S2: Balé sample-size summary by species x primer set ----------------
alpha <- rd("community_baseline", "tables", "bale_alpha_by_species.csv")[, c("PrimerSet", "Species", "n")]
drop  <- rd("community_baseline", "tables", "bale_species_dropped.csv")
s1long <- rbind(alpha, drop)
m <- tapply(s1long$n, list(s1long$Species, s1long$PrimerSet), sum)
s1 <- data.frame(Species = rownames(m),
                 PS1 = ifelse(is.na(m[, "PS1"]), 0L, m[, "PS1"]),
                 PS2 = ifelse(is.na(m[, "PS2"]), 0L, m[, "PS2"]),
                 row.names = NULL, check.names = FALSE)
s1 <- s1[order(-(s1$PS1 + s1$PS2), s1$Species), ]
s1 <- rbind(s1, data.frame(Species = "**Total**", PS1 = sum(s1$PS1), PS2 = sum(s1$PS2)))
write_tbl(2,
  "Sample-size summary by species and primer set (Balé Creek), after complete-case filtering. Species with n < 3 (shown for transparency) were excluded from downstream PERMANOVA stability.",
  s1, align = c("l", "r", "r"), col.names = c("Species", "PS1 (n)", "PS2 (n)"))

## ---- S3: ASV filtering loss summary --------------------------------------
gl <- rd("filtering_loss_analysis", "tables", "global_filtering_summary.csv")
s2 <- data.frame(
  `Primer set`      = gl$PrimerSet,
  `ASVs before`     = gl$ASVs_Before,
  `ASVs after`      = gl$ASVs_After,
  `ASVs lost (%)`   = fnum(gl$Percent_ASVs_Lost, 1),
  `Reads lost`      = format(gl$Reads_Lost, big.mark = ",", trim = TRUE),
  `Reads lost (%)`  = fnum(gl$Percent_Reads_Lost, 1),
  check.names = FALSE)
write_tbl(3,
  "Family-level taxonomic filtering loss by primer set (ASVs retaining both Order and Family assignments). The five-fold difference in ASV loss reflects reference-database coverage, not data quality (two-proportion z-test on reads lost, p < 0.0001).",
  s2, align = c("l", "r", "r", "r", "r", "r"))

## ---- S4: Afrotropical unassigned high-abundance ASVs (BLAST) -------------
bl <- rd("blast_unassigned", "results", "blast_analysis_summary.csv")
bl <- bl[bl$Likely_COI == "TRUE", ]
bl <- bl[order(-bl$Reads), ]
bl <- head(bl, 15)
best <- vapply(strsplit(bl$Top_Hit_Title, " "), function(w) paste(w[1:2], collapse = " "), character(1))
s3 <- data.frame(
  ASV               = substr(bl$ASV, 1, 8),
  `Primer set`      = bl$PrimerSet,
  Reads             = format(bl$Reads, big.mark = ",", trim = TRUE),
  `Best BLAST match (NCBI nt)` = best,
  `% identity`      = fnum(bl$Percent_Identity, 1),
  check.names = FALSE)
write_tbl(4,
  "Highest-abundance ASVs discarded as \"unassigned\" by the classifier, with their best NCBI nt BLAST match. Several are close matches to real Afrotropical taxa absent from public COI references (e.g. *Neoperla leroiana*, 97.2 %; outside the 15 shown, *Chlorocypha aurora* matches at 99.7 %), identifying priorities for a next-generation regional reference. Read counts are per primer set.",
  s3, align = c("l", "l", "r", "l", "r"))

## ---- S5: Balé community marginal PERMANOVA (Family grain) -----------------
bp <- rd("community_baseline", "tables", "bale_permanova.csv")
mk_permanova <- function(df, grain, terms) {
  df <- df[df$Grain == grain & df$term %in% names(terms), ]
  out <- data.frame(Term = unname(terms[df$term[match(names(terms), df$term)]]))
  rows <- lapply(names(terms), function(tm) {
    ps1 <- df[df$term == tm & df$PrimerSet == "PS1", ]
    ps2 <- df[df$term == tm & df$PrimerSet == "PS2", ]
    data.frame(Term = terms[[tm]],
               `PS1 R² (p)` = r2p(ps1$R2, ps1$`Pr(>F)`),
               `PS2 R² (p)` = r2p(ps2$R2, ps2$`Pr(>F)`),
               check.names = FALSE)
  })
  do.call(rbind, rows)
}
# waveform is aliased with species at Balé (every retained species is monomorphic; 0 df), so it has no row
terms <- list(Species = "Species", Sex = "Sex", body_size = "Body size")
s4 <- mk_permanova(bp, "Family", terms)
write_tbl(5,
  "Marginal (Type III) PERMANOVA of Balé Creek mormyrid diet (family grain), each term estimated simultaneously. Waveform cannot be estimated at Balé: every retained species is monomorphic, so waveform is aliased with species (0 df) and has no row. ASV-grain results are concordant (see analysis outputs).",
  s4, align = c("l", "r", "r"))

## ---- S6: Balé community PERMDISP dispersion (Family grain) ----------------
bd <- rd("community_baseline", "tables", "bale_betadisper.csv")
bd <- bd[bd$Grain == "Family" & bd$factor %in% c("Species", "Waveform_Type", "Sex"), ]
mk_disp <- function(df, fcol, terms) {
  pscol <- if ("PrimerSet" %in% names(df)) "PrimerSet" else "primerset"
  rows <- lapply(names(terms), function(tm) {
    a <- df[df[[fcol]] == tm & df[[pscol]] == "PS1", ]
    b <- df[df[[fcol]] == tm & df[[pscol]] == "PS2", ]
    data.frame(Factor = terms[[tm]],
               `PS1 F (p)` = paste0(fnum(a$disp_F, 2), " (", fmtp(a$disp_p), ")"),
               `PS2 F (p)` = paste0(fnum(b$disp_F, 2), " (", fmtp(b$disp_p), ")"),
               check.names = FALSE)
  })
  do.call(rbind, rows)
}
s5 <- mk_disp(bd, "factor", list(Species = "Species", Waveform_Type = "Waveform type", Sex = "Sex"))
write_tbl(6,
  "Homogeneity of multivariate dispersion (PERMDISP) for the Balé community, family grain. Significant dispersion indicates group-scatter differences that a PERMANOVA location test cannot fully separate from centroid shifts.",
  s5, align = c("l", "r", "r"))

## ---- S7: P. kingsleyae creek level -- the three divisions of four creeks into two pairs ----
# Described, not tested: with three divisions, the BP/TP one ranks first by chance one time
# in three, so the exact test's p (= rank / 3) cannot fall below 1/3. For each division: pseudo-F (from
# creek_partitions.csv), R2 = F / (F + df_res) for the two-group fit, and R2 / R2_creek = its share of the
# among-creek variation. df_res is recovered from the observed split (exact_site_permutation.csv F_obs and
# creek_decomposition.csv R2_waveform) and must be an integer (N - 2: 85 in PS1, 68 in PS2).
cp  <- rd("population_contrast", "tables", "creek_partitions.csv")
dc7 <- rd("population_contrast", "tables", "creek_decomposition.csv")
ex  <- rd("population_contrast", "tables", "exact_site_permutation.csv")
core <- unique(pk[pk$pk_core %in% TRUE, c("creek", "Waveform_Type", "region2")])
stopifnot(nrow(core) == 4, !anyDuplicated(core$creek))
side <- function(part) {                      # "{A, B} vs {C, D}" -> sorted c(A, B)
  sort(trimws(strsplit(sub("^\\{([^}]*)\\}.*$", "\\1", part), ",")[[1]]))
}
same_as <- function(a, set) identical(a, sort(set)) || identical(a, sort(setdiff(core$creek, set)))
div_lab <- function(part) {
  a <- side(part)
  if (same_as(a, core$creek[core$Waveform_Type == "BP"])) "BP vs TP"
  else if (same_as(a, core$creek[core$region2 == "North"])) "North vs South"
  else "Third division"
}
cp$Division <- vapply(cp$partition, div_lab, character(1))
stopifnot(all(cp$Division[cp$is_observed] == "BP vs TP"), all(table(cp$primerset, cp$grain) == 3))
key <- function(df) paste(df$primerset, df$grain)
dfres <- with(merge(ex, dc7, by = c("primerset", "grain")),
              setNames(F_obs * (1 - R2_waveform) / R2_waveform, paste(primerset, grain)))
stopifnot(all(abs(dfres - round(dfres)) < 0.01))
r2c <- setNames(dc7$R2_creek, key(dc7))
cp$R2 <- cp$F / (cp$F + round(dfres[key(cp)]))
cp$share <- cp$R2 / r2c[key(cp)]
obs <- cp[cp$is_observed, ]
stopifnot(all(abs(obs$share - setNames(dc7$share_of_creek, key(dc7))[key(obs)]) < 1e-4))
cells <- c("PS1 family", "PS1 asv", "PS2 family", "PS2 asv")
cp <- cp[order(match(key(cp), cells), cp$rank), ]
first <- !duplicated(key(cp))
s6 <- data.frame(
  `Primer set` = ifelse(first, cp$primerset, ""),
  Grain = ifelse(first, c(family = "Family", asv = "ASV")[cp$grain], ""),
  Division = cp$Division, `Pseudo-F` = fnum(cp$F, 2), `R²` = fnum(cp$R2, 3),
  `Share of among-creek variation` = fnum(cp$share, 2), Rank = cp$rank,
  check.names = FALSE)
TABS7_CAPTION <- paste(
  "The three ways of dividing the four core *P. kingsleyae* creeks into two pairs, in each primer set and grain,",
  "ranked by how well each division separates the creeks' diets (PERMANOVA pseudo-F). BP vs TP: Mengono and",
  "Bambomo vs Iboundji and Ipassa; North vs South: Mengono and Iboundji vs Bambomo and Ipassa; third division:",
  "Mengono and Ipassa vs Iboundji and Bambomo. R² is the share of all dietary variation that lies between the two",
  "pairs; the share of among-creek variation is R² divided by the R² of creek, about one third for an arbitrary",
  "division (shares need not sum to one because creek sizes differ). With three possible divisions, the BP–TP",
  "division would rank first by chance one time in three, so the creek-level contrast is described rather than",
  "tested. It ranks first in one cell (PS2, ASV grain); North vs South ranks first in two.")
write_tbl(7, TABS7_CAPTION, s6, align = c("l", "l", "l", "r", "r", "r", "r"))

## ---- S8: P. kingsleyae PERMDISP dispersion diagnostics -------------------
pd <- rd("population_contrast", "tables", "betadisper.csv")
pd <- pd[pd$grain == "family" & pd$factor %in% c("Waveform_Type", "creek", "Sex", "Parasite"), ]
s7 <- mk_disp(pd, "factor", list(Waveform_Type = "Waveform type", creek = "Creek",
                                 Sex = "Sex", Parasite = "Parasite status"))
write_tbl(8,
  "Dispersion diagnostics (PERMDISP) for the P. kingsleyae marginal PERMANOVA (family grain), verifying assumptions behind Table 2 of the main text. Heterogeneous dispersion on the waveform term (PS1) is a further reason the main text describes the waveform contrast at the creek level (Table S7) rather than through the fish-level waveform term.",
  s7, align = c("l", "r", "r"))

## ---- S9: Direct Test 1 -- within-creek EOD -> diet dbRDA -----------------
ed <- rd("eod_within_creek", "tables", "eod_dbrda.csv")
s8 <- data.frame(
  Metric = ed$metric, Grain = ed$grain, `Primer set` = ed$primerset,
  n = ed$n, `Adj. R²` = fnum(ed$adj_R2, 4), F = fnum(ed$F, 2),
  `p (restricted)` = fnum(ed$p_restricted, 3),
  check.names = FALSE)
# compact Mantel distance-decay (Bray, Family)
dd <- rd("eod_within_creek", "tables", "eod_distance_decay.csv")
dd <- dd[dd$metric == "Bray" & dd$grain == "Family", ]
ddw <- data.frame(
  Creek = sort(unique(dd$creek)),
  check.names = FALSE)
ddw$`PS1 r (p)` <- vapply(ddw$Creek, function(ck){r<-dd[dd$creek==ck & dd$primerset=="PS1",]; paste0(fnum(r$mantel_r,3)," (",fmtp(r$mantel_p),")")}, character(1))
ddw$`PS2 r (p)` <- vapply(ddw$Creek, function(ck){r<-dd[dd$creek==ck & dd$primerset=="PS2",]; paste0(fnum(r$mantel_r,3)," (",fmtp(r$mantel_p),")")}, character(1))
tab8a <- knitr::kable(s8, format = "pipe", align = c("l","l","l","r","r","r","r"), row.names = FALSE)
tab8b <- knitr::kable(ddw, format = "pipe", align = c("l","r","r"), row.names = FALSE)
frag8 <- c(
  "**Table S9.** Direct Test 1 — within-creek EOD-shape → diet association. **(a)** Distance-based redundancy analysis (dbRDA) with creek-restricted permutations; no primer set / grain / metric is significant.",
  "", tab8a, "",
  "**(b)** Per-creek Mantel distance-decay (Bray–Curtis, family grain): pairwise EOD distance vs. diet dissimilarity. Scattered positive values in two PS2 creeks do not survive the confound-free dbRDA in panel (a).",
  "", tab8b, "")
writeLines(frag8, file.path(BUILD, "TabS9.md"))
message("  wrote TabS9.md (dbRDA + Mantel)")

## ---- S10: Direct Test 2 -- cross-region enrichment reproducibility --------
er <- rd("enrichment", "tables", "enrichment_reproducibility.csv")
s9 <- data.frame(
  `Primer set` = er$primerset, Floor = er$floor, `# shared families` = er$n_shared,
  `Spearman ρ` = fnum(er$spearman_rho, 3), p = fnum(er$p, 3),
  `95% CI` = paste0("[", fnum(er$ci_lo, 3), ", ", fnum(er$ci_hi, 3), "]"),
  check.names = FALSE)
write_tbl(10,
  "Direct Test 2 — cross-region reproducibility of per-family TP-vs-BP enrichment (Spearman correlation of North vs. South family log₂ enrichment) at two pre-specified prevalence floors. No correlation excludes zero at either floor: the waveform-associated enrichment does not replicate across regions. The analysis plan specified that a sign change between floors would mark the test inconclusive; in PS1 the estimate moves from −0.06 to 0.01, both indistinguishable from zero. A count-based check agrees: a negative-binomial model (DESeq2, poscounts size factors) estimating each family's TP-vs-BP log₂ fold change and its standard error within each region gives a precision-weighted North–South correlation of −0.01 in PS1 (81 families; permutation p = 0.91) and 0.14 in PS2 (64 families; p = 0.42), with weighted sign concordance 0.40 and 0.45 (0.5 expected by chance).",
  s9, align = c("l", "l", "r", "r", "r", "l"))

## ---- S11: same-fish noise floor vs between-fish dissimilarity ------------
sf <- rd("05_noise_floor", "tables", "self_comparison_floor.csv")   # primerset, metric(diss), rank(grain), median
wc <- rd("05_noise_floor", "tables", "within_creek_dissimilarity.csv") # primerset, rank(grain), metric(diss), within_creek_median
sf$key <- paste(sf$primerset, sf$rank, sf$metric)
wc$key <- paste(wc$primerset, wc$rank, wc$metric)
mrg <- merge(sf[, c("key","primerset","rank","metric","median")],
             wc[, c("key","within_creek_median")], by = "key")
mrg <- mrg[order(mrg$primerset, mrg$rank, mrg$metric), ]
s10 <- data.frame(
  `Primer set` = mrg$primerset, Grain = mrg$rank, Metric = mrg$metric,
  `Self-comparison floor (median)` = fnum(mrg$median, 3),
  `Between-fish, within-creek (median)` = fnum(mrg$within_creek_median, 3),
  `Ratio` = fnum(mrg$within_creek_median / mrg$median, 1),
  check.names = FALSE)
write_tbl(11,
  "Sequencing-noise floor (two independent 3,000-read subsamples of the same fish, for fish with at least 6,000 prey reads) versus real between-fish, within-creek dietary dissimilarity. The 4–28× gap confirms ample biological signal and power to have detected a waveform effect if one existed.",
  s10, align = c("l", "l", "l", "r", "r", "r"))

## ---- S12: geographic rival -- conditioned dbRDA + nearest neighbour ------
cd <- rd("spatial", "tables", "conditioned_dbrda.csv")
s11a <- data.frame(
  `Primer set` = cd$PrimerSet, `Site set` = cd$SiteSet,
  `dbRDA R²` = fnum(cd$R2_dbrda, 4), F = fnum(cd$F_dbrda, 2),
  `p (dbRDA)` = fnum(cd$p_dbrda, 4), `p (spatial MEM)` = fnum(cd$p_pcnm, 4),
  `PERMDISP p` = fnum(cd$betadisp_p, 3), check.names = FALSE)
nn <- rd("spatial", "tables", "nearest_neighbor_morph.csv")
s11b <- data.frame(
  Creek = nn$creek, Region = nn$region, Morph = nn$morph,
  `Nearest creek` = nn$nearest, `Nearest morph` = nn$nearest_morph,
  `Distance (km)` = fnum(nn$nearest_km, 1), check.names = FALSE)
tab11a <- knitr::kable(s11a, format = "pipe", align = c("l","l","r","r","r","r","r"), row.names = FALSE)
tab11b <- knitr::kable(s11b, format = "pipe", align = c("l","l","l","l","l","r"), row.names = FALSE)
frag11 <- c(
  "**Table S12.** Geographic rival hypothesis. **(a)** Spatially-conditioned dbRDA (diet constrained by geography via `dbmem` spatial eigenvectors); geography explains diet variation, confirming a spatial signal independent of waveform.",
  "", tab11a, "",
  "**(b)** Nearest-neighbour geometry: each creek's closest neighbour is always the opposite morph, so proximity cannot be disentangled from waveform in this design (positivity violation).",
  "", tab11b, "")
writeLines(frag11, file.path(BUILD, "TabS12.md"))
message("  wrote TabS12.md (conditioned dbRDA + NN)")

## ---- S13: SIMPER + Chesson's alpha selectivity --------------------------
sp <- rd("availability", "tables", "stage10_5_simper_families.csv")
sp <- sp[sp$Contribution > 2.5, ]
sp <- sp[order(sp$Comparison, sp$Primerset, -sp$Contribution), ]
s12a <- data.frame(
  Comparison = sp$Comparison, `Primer set` = sp$Primerset, Family = sp$Family,
  `Contribution (%)` = fnum(sp$Contribution, 2), check.names = FALSE)
## (b) five-site choosiness lmer (site as a random intercept), not the four-creek agreement test
ch <- rd("availability", "tables", "stage4_7_choosiness_lmer.csv")
um <- function(x) gsub("-", "\u2212", sprintf("%.3f", x))
s12b <- data.frame(
  `Primer set` = ch$PrimerSet,
  `Fish (sites)` = sprintf("%d (%d)", ch$n_fish, ch$n_sites),
  `TP − BP choosiness (95 % CI)` = sprintf("%s (%s to %s)", um(ch$estimate), um(ch$lower_CL), um(ch$upper_CL)),
  `F (df)` = sprintf("%.2f (%d, %.1f)", ch$KR_F, ch$KR_ndf, ch$KR_ddf),
  p = fnum(ch$KR_p, 3), check.names = FALSE)
tab12a <- knitr::kable(s12a, format = "pipe", align = c("l","l","l","r"), row.names = FALSE)
tab12b <- knitr::kable(s12b, format = "pipe", align = c("l","r","r","r","r"), row.names = FALSE)
frag12 <- c(
  "**Table S13.** Prey-selectivity decomposition. **(a)** SIMPER: prey families contributing > 2.5 % to Bray–Curtis dissimilarity between waveform types and between regions. The families distinguishing groups are a tail of secondary prey, not the shared dominant midges (Chironomidae).",
  "", tab12a, "",
  "**(b)** Density-invariant electivity (Chesson's α; Chesson 1978, 1983): choosiness (0.5 × Σ|α − 1/k| over the k = 8 menu taxa shared by BP and TP sites; 0 = indiscriminate feeding) by waveform, from a linear mixed model with a random intercept for site (five sites including Balé; Kenward–Roger degrees of freedom). No difference is detectable, but waveform varies only among sites, so the test has two to three denominator degrees of freedom and cannot show that the two waveforms are equally selective. Welch tests on site means: p = 0.79 (Primer Set 1) and 0.89 (Primer Set 2).",
  "", tab12b, "")
writeLines(frag12, file.path(BUILD, "TabS13.md"))
message("  wrote TabS13.md (SIMPER + Chesson)")

## ---- S14: parasitism prevalence by creek --------------------------------
pv <- rd("11_independent", "tables", "parasite_prevalence_by_creek.csv")
pv <- pv[order(pv$prevalence), ]
s13 <- data.frame(
  Region = pv$region2, Creek = pv$creek, `Waveform` = pv$Waveform_Type,
  n = pv$n, Infected = pv$infected,
  `Prevalence (%)` = fnum(pv$prevalence * 100, 1), check.names = FALSE)
s13 <- rbind(s13, data.frame(Region = "**Total**", Creek = "", Waveform = "",
  n = sum(pv$n), Infected = sum(pv$infected),
  `Prevalence (%)` = fnum(sum(pv$infected) / sum(pv$n) * 100, 1), check.names = FALSE))
write_tbl(14,
  "Endoparasite (*Eustrongylides* sp.) prevalence in P. kingsleyae by collecting creek. Prevalence varies strongly among sites (0 % at Balé to 54.2 % at Ipassa), an independent natural-history axis unrelated to EOD waveform. The total covers the 118 fish from these five creeks; one further *P. kingsleyae* (BP, Emon River, uninfected) gives the overall prevalence of 22/119 (18.5 %) quoted in the main text.",
  s13, align = c("l", "l", "l", "r", "r", "r"))

## ---- S15: alpha diversity (Balé species; P. kingsleyae creeks and tests) ------
# (a) 03_community_baseline.Rmd (bale_alpha_by_species.csv); the species ANOVA and
# (b), (c) from figures/Fig4_bale_landscape.R and Fig3_pk_landscape.R, which draw
# Figures S7 and S8 from the same objects (04_population_contrast.Rmd Section 3
# writes pk_alpha_tests.csv for the cross-check).
FIGD <- file.path(A7, "manuscript_figures")
um2 <- function(x, d) gsub("-", "−", formatC(round(x, d), format = "f", digits = d))
sp_lab <- function(s, w) paste0(ifelse(grepl(" spp\\. ", s), sub("^(\\S+) (spp\\. .*)$", "*\\1* \\2", s),
                                       paste0("*", s, "*")), " (", w, ")")
SP_WAVE <- c("Marcusenius moori" = "BP", "Petrocephalus simus" = "BP", "Mormyrops zanchlirostris" = "TP",
             "Paramormyrops kingsleyae" = "TP", "Paramormyrops spp. 'SZA'" = "TP")
ba <- rd("community_baseline", "tables", "bale_alpha_by_species.csv")
stopifnot(all(ba$Species %in% names(SP_WAVE)))
ba <- ba[order(ba$PrimerSet, match(ba$Species, names(SP_WAVE))), ]
s15a <- data.frame(`Primer set` = sub("PS", "", ba$PrimerSet), Species = sp_lab(ba$Species, SP_WAVE[ba$Species]),
                   n = ba$n, Shannon = fnum(ba$Shannon_med, 2), Simpson = fnum(ba$Simpson_med, 2),
                   Chao1 = fnum(ba$Chao1_med, 1), check.names = FALSE)
pc <- read.csv(file.path(FIGD, "Fig3S_alpha_by_creek.csv"), stringsAsFactors = FALSE)
s15b <- data.frame(`Primer set` = sub("PS", "", pc$PrimerSet), Creek = paste0(pc$creek, " (", pc$Waveform, ")"),
                   n = pc$n, Shannon = fnum(pc$Shannon_med, 2), Simpson = fnum(pc$Simpson_med, 2),
                   Chao1 = fnum(pc$Chao1_med, 1), check.names = FALSE)
pt <- read.csv(file.path(FIGD, "Fig3S_alpha_tests.csv"), stringsAsFactors = FALSE)
test_lab <- c("Sex x body size interaction (adults)" = "Sex × body size (adults)",
              "Sex, controlling for body size (adults)" = "Sex, body size held constant (adults)",
              "Body size (all fish)" = "Body size",
              "Parasitism, controlling for body size (all fish)" = "Parasitism, body size held constant",
              "Body size by parasitism status (Mann-Whitney U)" = "Body size by parasitism (Mann–Whitney U)")
stopifnot(all(pt$test %in% names(test_lab)))
stat_lab <- ifelse(pt$statistic_name == "F",
                   sprintf("F(%d, %d) = %s", pt$df1, pt$df2, fnum(pt$statistic, 2)),
                   ifelse(pt$statistic_name == "r", sprintf("r = %s (df %d)", um2(pt$statistic, 2), pt$df2),
                          sprintf("W = %s", fnum(pt$statistic, 1))))
est_lab <- ifelse(is.na(pt$estimate), "—",
                  ifelse(pt$test == "Body size (all fish)", um2(pt$estimate, 4), um2(pt$estimate, 2)))
s15c <- data.frame(`Primer set` = sub("PS", "", pt$PrimerSet), Test = unname(test_lab[pt$test]), n = pt$n,
                   Estimate = est_lab, Statistic = stat_lab, p = fnum(pt$p, 3), check.names = FALSE)
bt <- read.csv(file.path(FIGD, "Fig4S_alpha_tests.csv"), stringsAsFactors = FALSE)
stopifnot(all(bt$test == "ANOVA"))
an <- function(ps) { r <- bt[bt$PrimerSet == ps, ]
  sprintf("F(%d, %d) = %s, p %s", r$df1, r$df2, fnum(r$statistic, 1),
          ifelse(r$p < 1e-4, "< 0.0001", paste("=", fnum(r$p, 3)))) }
cap15 <- paste0(
  "Diet (alpha) diversity: per-fish medians of the Shannon and Simpson indices and the Chao1 richness estimate, ",
  "from rarefied Track A ASV counts (3,000 reads per fish). All three are coverage-limited at this depth. ",
  "**(a)** Balé Creek species (Figure S7). Shannon differed among species (one-way ANOVA; Primer Set 1 ", an("PS1"),
  "; Primer Set 2 ", an("PS2"), "). **(b)** *P. kingsleyae* in the four core creeks, the fish of Table 2 (Figure S8). ",
  "**(c)** *P. kingsleyae* tests on Shannon, each fit separately per primer set: sex in adults (the sex × body-size ",
  "interaction first, then sex against the body-size-only model; estimate, female minus male), body size across all ",
  "fish (Pearson r; estimate, Shannon per mm standard length), parasitism with body size held constant (estimate, ",
  "infected minus uninfected), and body size by parasitism status. Waveform is not tested at the fish level: it ",
  "varies only between creeks, and Figure S8 shows the creeks side by side.")
for (nm in c("a", "b", "c")) write.csv(get(paste0("s15", nm)), file.path(BUILD, sprintf("TabS15%s.csv", nm)),
                                         row.names = FALSE)
frag15 <- c(paste0("**Table S15.** ", cap15), "",
            knitr::kable(s15a, format = "pipe", align = c("l", "l", "r", "r", "r", "r")), "",
            knitr::kable(s15b, format = "pipe", align = c("l", "l", "r", "r", "r", "r")), "",
            knitr::kable(s15c, format = "pipe", align = c("l", "l", "r", "r", "l", "r")), "")
writeLines(frag15, file.path(BUILD, "TabS15.md"))
message("  wrote TabS15.md + TabS15{a,b,c}.csv (alpha diversity)")

message("All table fragments written to ", BUILD)
