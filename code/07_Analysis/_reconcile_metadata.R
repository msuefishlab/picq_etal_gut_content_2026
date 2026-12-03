#!/usr/bin/env Rscript
# =============================================================================
# _reconcile_metadata.R -- Stage 0.5 canonical metadata reconciliation
#
# PREFLIGHT: run once BEFORE knitting any 07_Analysis report:
#   Rscript code/07_Analysis/_reconcile_metadata.R
#
# Emits a single canonical, internally-consistent metadata table
# (output_data/07_Analysis/canonical_metadata.tsv) that every downstream stage
# consumes via load_canonical_meta().
#
# This script does NOT patch values. Species, waveform and locality are taken
# from the raw sheet exactly as recorded -- that sheet is the authority, and any
# error in it is fixed there, not here. What this script does:
#
#  * normalises creek names (canonical_creek(): strips " Creek"/" River",
#    folds Apassa -> Ipassa) so joins are reliable;
#  * derives the analysis "region" (region2) North/South from creek identity via
#    CREEK_DESIGN -- NOT the internally-contradictory BON/COB/MAK codes, whose
#    conflicts are reported (report-only) to raw_region_code_conflicts.csv;
#  * derives is_pk / pk_core / role and verifies P. kingsleyae per-creek
#    waveform monomorphism, which the whole design rests on.
# =============================================================================

## ---- bootstrap ----
args  <- commandArgs(trailingOnly = FALSE)
.self <- sub("^--file=", "", args[grep("^--file=", args)])
.here <- if (length(.self)) dirname(normalizePath(.self)) else getwd()
root  <- rprojroot::find_root(rprojroot::has_file(".git") | rprojroot::is_git_root, .here)
source(file.path(.here, "_models.R"))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readr); library(qiime2R)})

STAGE <- "00_reconcile_metadata"
open_log(STAGE)
set.seed(RERUN_SEED)
rr_log(sprintf("seed = %d", RERUN_SEED))

## ---- read raw metadata (leave source untouched) ----
raw_path <- file.path(root, "input_data", "metadata", "fish_id_metadata.eods.added.tsv")
rr_log(sprintf("reading raw metadata: %s", raw_path))
raw <- read_tsv(raw_path, show_col_types = FALSE) %>% filter(sampleid != "#q2:types")
rr_log(sprintf("raw fish rows: %d", nrow(raw)))

coord_path <- file.path(root, "input_data", "metadata", "site_coordinates.csv")
coords <- read_csv(coord_path, show_col_types = FALSE)
rr_log("site coordinates:")
rr_print(coords[, c("Locality_Name", "Latitude", "Longitude", "Source_Locality_Code")])

## ---- derive canonical creek (normalise names; no patching) ----
# The raw sheet's Locality (collection code) and Locality_Name agree; the creek
# name is simply normalised. site_coordinates.csv is read above for the record
# and for region assignment, not to override recorded values.
canon_creek <- canonical_creek(raw$Locality_Name)

## ---- BON/COB/MAK region-code contradictions (report only) ----
region_code_conflicts <- raw %>% mutate(creek = canon_creek) %>%
  distinct(creek, Region) %>% count(creek, name = "n_region_codes") %>%
  filter(n_region_codes > 1)
rr_log("\ncreeks carrying >1 raw BON/COB/MAK Region code (why we use North/South):")
rr_print(region_code_conflicts)
write_table(as.data.frame(region_code_conflicts), STAGE, "raw_region_code_conflicts.csv")

## ---- assemble canonical table ----
canon <- tibble(
  sampleid = raw$sampleid, Genus = raw$Genus, Species = raw$Species,
  locality = raw$Locality, creek = canon_creek,
  Sex = ifelse(trimws(raw$Sex) == "" | is.na(raw$Sex), NA, trimws(raw$Sex)),
  body_size = suppressWarnings(as.numeric(raw$SL)),
  Parasite  = suppressWarnings(as.integer(raw$Parasite)),
  Waveform_Type = raw$Waveform_Type, EOD_FILE = raw$EOD_FILE
) %>% left_join(CREEK_DESIGN, by = "creek") %>%
  mutate(region2 = ifelse(is.na(region2), NA_character_, region2),
         role = ifelse(is.na(role), "other", role),
         is_pk = Species == "Paramormyrops kingsleyae",
         pk_core = is_pk & creek %in% CORE_CREEKS)

## ---- verify P. kingsleyae per-creek monomorphism ----
pk <- canon %>% filter(is_pk)
mono <- pk %>% count(creek, Waveform_Type) %>% group_by(creek) %>%
  summarize(n_morphs = n(), .groups = "drop")
rr_log("\nP. kingsleyae morphs per creek (must be 1 per creek => monomorphic):")
rr_print(pk %>% count(creek, Waveform_Type) %>%
           pivot_wider(names_from = Waveform_Type, values_from = n, values_fill = 0))
tag_finding(STAGE, "0.5-monomorphism", "verified-by-execution",
            sprintf("Every P. kingsleyae creek is monomorphic for waveform: %s",
                    all(mono$n_morphs == 1)))

## ---- design cross-tabulation (governs everything) ----
design_tab <- canon %>% filter(is_pk, role %in% c("core", "outlier")) %>%
  count(region2, creek, Waveform_Type, name = "n_fish") %>% arrange(region2, Waveform_Type)
rr_log("\n=== DESIGN CROSS-TABULATION (P. kingsleyae, creek x region x waveform) ===")
rr_print(design_tab)
write_table(as.data.frame(design_tab), STAGE, "design_crosstab.csv")

## ---- non-core / stray P. kingsleyae ----
stray <- canon %>% filter(is_pk, !pk_core, role != "outlier")
rr_log(sprintf("\nnon-core / stray P. kingsleyae (excluded from core contrast): %d", nrow(stray)))
if (nrow(stray)) rr_print(stray %>% count(creek, Waveform_Type))

## ---- Stage 0.5 taxonomic-plausibility inventory (flag, do not patch) ----
rr_log("\n--- assigned-taxa inventory for biogeographic plausibility review ---")
tax_inv <- lapply(1:2, function(ps_n) {
  tx <- read_qza(.tax_path(ps_n))$data %>% parse_taxonomy()
  data.frame(primerset = ps_n, Order = as.character(tx$Order),
             Family = clean_family_name(as.character(tx$Family)), stringsAsFactors = FALSE)
}) %>% bind_rows() %>% filter(!is.na(Family)) %>%
  count(primerset, Order, Family, name = "n_asvs") %>% arrange(primerset, desc(n_asvs))
write_table(tax_inv, STAGE, "assigned_taxa_for_review.csv")
tag_finding(STAGE, "0.5-taxa-plausibility", "inferred",
            "Assigned prey families inventoried to assigned_taxa_for_review.csv; biogeographic plausibility for Central African freshwaters needs expert sign-off.")

## ---- Stage 0.5 reference-database contamination check status ----
refdb_dir <- file.path(root, "output_data", "04_Reference_Database")
tag_finding(STAGE, "0.5-refdb-contamination", "verified-by-static-reading",
            sprintf("Reference-DB contamination scan not run here: local-barcode FASTA lives in step 04 (%s), not in the 06 analysis inputs. See diagnostics/04_local_barcode_contribution.Rmd (Caenidae cluster).",
                    ifelse(dir.exists(refdb_dir), "present", "absent")))

## ---- write canonical metadata ----
write_tsv(canon, CANON_META_PATH)
rr_log(sprintf("\n[written] canonical metadata: %s (%d fish, %d cols)",
               CANON_META_PATH, nrow(canon), ncol(canon)))
tag_finding(STAGE, "0.5-canonical-meta", "verified-by-execution",
            sprintf("Canonical metadata written: %d fish, %d cols. Values taken as recorded; no patching.",
                    nrow(canon), ncol(canon)))
write_session_info(STAGE)
close_log()
