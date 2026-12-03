#!/usr/bin/env Rscript
# make_input_sheets.R — rebuild the pipeline's sample sheets from Supplementary Data Files S1–S3.
#
# Download Data Files S1–S3 (Picq et al. 2026) into input_data/data_files/ (or pass their folder as the
# first argument), then run from anywhere inside the repository:
#
#   Rscript code/00_Inputs/make_input_sheets.R [data_files_dir] [--overwrite]
#
# It stops if any output already exists, unless --overwrite is given.
#
# Writes, in input_data/metadata/:
#   fish_id_metadata.eods.added.tsv   one row per fish (step 07: _reconcile_metadata.R, stage 06, Figure 6A)
#   fish_id_metadata.tsv              the same rows with a lower-case `locality` column (step 06 summaries,
#                                     diagnostics/02)
#   primerset1_sample_to_fish.tsv     sequencing library -> fish (steps 03 and 06)
#   primerset2_sample_to_fish.tsv
#   site_coordinates.csv              one coordinate per analysis site (core creeks + Bale Creek; 07_spatial)
# and, in input_data/00_raw_data/:
#   sra_download_plan.tsv             SRA run -> local fastq paths, read by fetch_sra_reads.sh
#
# Notes
#   * Region: Data File S1 gives the analysis region (North/South/Outlier), which is what every analysis
#     uses (region2 in _reconcile_metadata.R). The field sheet's older region codes are not published, so the
#     `Region` column here carries the analysis region; the preflight's region-code report is then empty.
#   * EOD_FILE (raw EOD recording file names, step 00) is left empty: the raw recordings are not published.
#   * Extraction blanks were not deposited at SRA, so they are not in the library sheets.
#   * Pilot-run libraries (sequencing_run = pilot_study) are listed for download but were not processed.

suppressPackageStartupMessages(library(readxl))

ROOT <- tryCatch(trimws(system("git rev-parse --show-toplevel", intern = TRUE)),
                 error = function(e) stop("run inside the repository"))
args <- commandArgs(trailingOnly = TRUE)
overwrite <- "--overwrite" %in% args
args <- setdiff(args, "--overwrite")
DF   <- if (length(args)) normalizePath(args[1]) else file.path(ROOT, "input_data", "data_files")
META <- file.path(ROOT, "input_data", "metadata")
RAW  <- file.path(ROOT, "input_data", "00_raw_data")
outputs <- c(file.path(META, c("fish_id_metadata.eods.added.tsv", "fish_id_metadata.tsv",
                               "primerset1_sample_to_fish.tsv", "primerset2_sample_to_fish.tsv",
                               "site_coordinates.csv")),
             file.path(RAW, "sra_download_plan.tsv"))
if (!overwrite && any(file.exists(outputs)))
  stop("outputs exist (", paste(basename(outputs[file.exists(outputs)]), collapse = ", "),
       "); rerun with --overwrite to replace them")
dir.create(META, showWarnings = FALSE, recursive = TRUE)
dir.create(RAW, showWarnings = FALSE, recursive = TRUE)

find1 <- function(pattern) {
  f <- list.files(DF, pattern, full.names = TRUE)
  if (length(f) != 1) stop(sprintf("expected one file matching '%s' in %s, found %d", pattern, DF, length(f)))
  f
}
rd <- function(f) as.data.frame(read_excel(f, sheet = "data", na = c("", "NA"), guess_max = 10000))

s1 <- rd(find1("^Data_File_S1_.*\\.xlsx$"))
s2 <- rd(find1("^Data_File_S2_.*\\.xlsx$"))
s3 <- rd(find1("^Data_File_S3_.*\\.xlsx$"))
stopifnot(nrow(s1) == 186, !anyDuplicated(s1$fish_id))

blank <- function(x) ifelse(is.na(x), "", as.character(x))
num   <- function(x) ifelse(is.na(x), "", format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE))

## ---- fish sheets --------------------------------------------------------------------------------
genus <- sub(" .*$", "", s1$species)
fish <- data.frame(
  sampleid      = s1$fish_id,
  Museum_Number = blank(s1$msu_museum_voucher),
  Genus         = genus,
  Species       = s1$species,
  Locality      = s1$locality_code,
  Locality_Name = s1$site,
  Region        = blank(s1$region),
  Sex           = blank(s1$sex),
  SL            = num(s1$standard_length_mm),
  Parasite      = as.character(as.integer(s1$eustrongylides)),
  Waveform_Type = s1$eod_waveform,
  EOD_FILE      = "",
  stringsAsFactors = FALSE, check.names = FALSE)

write_q2 <- function(df, path, types) {
  con <- file(path, "w")
  writeLines(paste(names(df), collapse = "\t"), con)
  writeLines(paste(c("#q2:types", types), collapse = "\t"), con)
  write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, na = "")
  close(con)
  message(sprintf("  wrote %s (%d rows)", sub(paste0(ROOT, "/"), "", path), nrow(df)))
}
cat_types <- function(df, numeric_cols = "SL")
  ifelse(names(df)[-1] %in% numeric_cols, "numeric", "categorical")

write_q2(fish, file.path(META, "fish_id_metadata.eods.added.tsv"), cat_types(fish))
fish_old <- cbind(fish[, c("sampleid", "Museum_Number", "Genus", "Species")], locality = fish$Locality,
                  fish[, c("Locality", "Locality_Name", "Region", "Sex", "SL", "Parasite", "Waveform_Type",
                           "EOD_FILE")])
write_q2(fish_old, file.path(META, "fish_id_metadata.tsv"), cat_types(fish_old))

## ---- library -> fish sheets -----------------------------------------------------------------------
for (x in list(list(d = s2, ps = "primerset1"), list(d = s3, ps = "primerset2"))) {
  # a library re-sequenced in main_run and repeat_run keeps one pipeline sample ID; list it once
  s2f <- unique(data.frame(sampleid = x$d$pipeline_sample_id, fish_id = x$d$fish_id, stringsAsFactors = FALSE))
  stopifnot(!anyDuplicated(s2f$sampleid), all(s2f$fish_id %in% s1$fish_id))
  write_q2(s2f, file.path(META, sprintf("%s_sample_to_fish.tsv", x$ps)), "categorical")
}

## ---- site coordinates (analysis sites: those with an analysis region) ---------------------------------
pk <- s1[s1$species == "Paramormyrops kingsleyae", ]
sites <- unique(s1[!is.na(s1$region), c("site", "region", "site_latitude", "site_longitude")])
wave  <- vapply(sites$site, function(s) paste(sort(unique(pk$eod_waveform[pk$site == s])), collapse = "/"), "")
sites <- sites[order(match(sites$region, c("North", "South", "Outlier")), wave), ]
wave  <- wave[sites$site]
# the station whose coordinates are the site's, and the P. kingsleyae collected there
at_site <- function(s) pk$site == s & !is.na(pk$station_latitude) &
  pk$station_latitude == sites$site_latitude[sites$site == s] &
  pk$station_longitude == sites$site_longitude[sites$site == s]
src  <- vapply(sites$site, function(s) names(which.max(table(pk$locality_code[at_site(s)]))), "")
nfsh <- vapply(sites$site, function(s) sum(at_site(s)), integer(1))
note <- ifelse(sites$region == "Outlier", paste(wave, "spatial outlier; robustness refit only"),
               paste(sites$region, wave, "core creek"))
sc <- data.frame(Locality_Name = sites$site, Latitude = sites$site_latitude, Longitude = sites$site_longitude,
                 Source_Locality_Code = src, N_fish_at_code = nfsh, Note = note, stringsAsFactors = FALSE)
write.csv(sc, file.path(META, "site_coordinates.csv"), row.names = FALSE, quote = FALSE)
message(sprintf("  wrote input_data/metadata/site_coordinates.csv (%d sites)", nrow(sc)))

## ---- SRA download plan ----------------------------------------------------------------------------
libs <- rbind(s2, s3)
dir_of <- ifelse(libs$sequencing_run == "pilot_study", "pilot_study",
                 file.path(libs$sequencing_run, sub("^PS", "primerset", libs$primer_set)))
plan <- data.frame(sra_run_accession = libs$sra_run_accession,
                   fastq_R1 = file.path("input_data", "00_raw_data", dir_of, libs$fastq_R1),
                   fastq_R2 = file.path("input_data", "00_raw_data", dir_of, libs$fastq_R2),
                   stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(plan$sra_run_accession), !anyNA(plan))
write.table(plan, file.path(RAW, "sra_download_plan.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("  wrote input_data/00_raw_data/sra_download_plan.tsv (%d runs)", nrow(plan)))
