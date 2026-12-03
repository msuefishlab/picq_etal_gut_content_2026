#!/usr/bin/env Rscript
# build_data_files.R — build Supplementary Data Files S1–S4 of Picq et al. 2026 into
#   $DATA_FILES_DIR if set, else output_data/07_Analysis/data_files/
#   Data_File_S1_specimens.xlsx                       one row per fish (186)
#   Data_File_S2_primer_set_1_libraries.xlsx          one row per PS1 sequencing library at SRA
#   Data_File_S3_primer_set_2_libraries.xlsx          one row per PS2 sequencing library at SRA
#   Data_File_S4_Eustrongylides_mitochondrial_assembly.fasta   mtDNA_01–10 (mtDNA_11/NAD6 did not assemble)
# Each .xlsx has a "README" sheet (one row per column: name, definition, units, source) and a "data" sheet.
# Plain Rscript; renders no Rmd, re-runs no pipeline step, and writes only into data_files/.
#
# This script documents how Data Files S1–S4 were built. It needs inputs that are not public (the field
# sheets, the local read inventory and the SRA run table below), so it does not run from a public clone; the
# published Data Files S1–S3 are the starting point instead (code/00_Inputs/make_input_sheets.R).
#
# Inputs (input_data/ and the step 01, 02, 06, 07 and 09 outputs under output_data/):
#   input_data/metadata/fish_id_metadata.eods.added.tsv    authority: voucher, species, sex, SL, waveform, locality
#   output_data/07_Analysis/canonical_metadata.tsv         region2 (from _reconcile_metadata.R)
#   input_data/metadata/site_coordinates.csv               one coordinate per site (spatial analyses)
#   input_data/metadata/wholestudy_metadata_cleaned.xlsx   field inventory: collection date ("SampleInventory"),
#                                                          station coordinates ("Official Site Names")
#   input_data/00_raw_data/read_sources.tsv                every local fastq and its run folder
#   input_data/00_raw_data/sra_run_table_PRJNA1427285.tsv  SRA run table (PRJNA1427285 / SRP678891, 401 runs)
#   output_data/01_Filter_And_Denoise/<run>_<ps>_denoised/table.qza   DADA2 tables (reads, ASVs per library)
#   output_data/02_Merge_Data/*.qza                         minimum-ASV filter (main run) and merged tables
#   output_data/06_Generate_Output/*NO_HOST.qza + taxa      via code/07_Analysis/_models.R: rarefied (3000) and
#                                                          core-creek model sets (pk_core_model_ps)
#   output_data/09_Parasite_ID/bankit_submission/sequences.fasta   final minichromosomes (= the BankIt set)
#   config.env                                        minimum-ASV thresholds
#
# Usage:  Rscript code/07_Analysis/supplement/build_data_files.R

suppressPackageStartupMessages(library(openxlsx))
ROOT <- tryCatch(trimws(system("git rev-parse --show-toplevel", intern = TRUE)),
                 error = function(e) stop("run inside the git repo"))
OUT  <- Sys.getenv("DATA_FILES_DIR", file.path(ROOT, "output_data", "07_Analysis", "data_files"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
P <- function(...) file.path(ROOT, ...)

# step-07 object builders (definitions only; sourcing writes nothing)
root <- ROOT
suppressMessages(source(P("code", "07_Analysis", "_models.R")))

PS_LABEL <- c(PS1 = "Primer Set 1 (mlCOIintF/BR2)", PS2 = "Primer Set 2 (BF2/BR1)")
num_id   <- function(x) as.integer(sub("^MSU-", "", x))

## ---- 1. specimen metadata ------------------------------------------------------------------
raw <- read.delim(P("input_data", "metadata", "fish_id_metadata.eods.added.tsv"), stringsAsFactors = FALSE,
                  check.names = FALSE, na.strings = c("", "NA"), colClasses = "character")
raw <- raw[raw$sampleid != "#q2:types", ]
canon <- read.delim(P("output_data", "07_Analysis", "canonical_metadata.tsv"), stringsAsFactors = FALSE,
                    na.strings = c("", "NA"))
canon <- canon[match(raw$sampleid, canon$sampleid), ]
stopifnot(nrow(raw) == 186, !anyDuplicated(raw$sampleid), !anyNA(canon$sampleid),
          identical(canon$Species, raw$Species), identical(canon$Waveform_Type, raw$Waveform_Type),
          identical(canon$creek, raw$Locality_Name), identical(canon$locality, raw$Locality),
          !anyNA(raw$Museum_Number), !anyNA(raw$Species), !anyNA(raw$Waveform_Type), !anyNA(raw$Locality))

# coordinates: one per site (site_coordinates.csv; sites it lacks take the station of their modal locality code),
# and one per collection station (locality code) from the field station list
sc <- read.csv(P("input_data", "metadata", "site_coordinates.csv"), stringsAsFactors = FALSE)
# Not public: field sheets (station list, specimen inventory); available from the authors on request.
st <- read.xlsx(P("input_data", "metadata", "wholestudy_metadata_cleaned.xlsx"), sheet = "Official Site Names")
st <- data.frame(code = st$Site.Number, lat = as.numeric(st$Lat), lon = as.numeric(st$Long))
st[st$lat == 0 & st$lon == 0, c("lat", "lon")] <- NA            # 0,0 = not recorded (2019-022, 2019-028)
sites <- unique(raw$Locality_Name)
site_xy <- t(vapply(sites, function(s) {
  if (s %in% sc$Locality_Name) return(unlist(sc[sc$Locality_Name == s, c("Latitude", "Longitude")]))
  modal <- names(which.max(table(raw$Locality[raw$Locality_Name == s])))
  unlist(st[st$code == modal, c("lat", "lon")])
}, numeric(2)))
stopifnot(!anyNA(site_xy))
stn <- st[match(raw$Locality, st$code), ]
stopifnot(!anyNA(stn$code), setequal(unique(raw$Locality[is.na(stn$lat)]), c("2019-022", "2019-029")))
# 2019-022: site_coordinates.csv records that codes 2019-014 and 2019-022 share coordinates -> use Bambomo's.
# 2019-029 (Upper Bale Creek): no coordinates recorded -> station coordinates left NA (site coordinates still given).
stn_fallback <- raw$Locality == "2019-022"
stopifnot(grepl("2019-022", sc$Note[sc$Locality_Name == "Bambomo Creek"]))
stn$lat[stn_fallback] <- site_xy[raw$Locality_Name[stn_fallback], 1]
stn$lon[stn_fallback] <- site_xy[raw$Locality_Name[stn_fallback], 2]
stn_missing <- is.na(stn$lat)

# collection date from the field inventory (Excel serial dates)
inv <- read.xlsx(P("input_data", "metadata", "wholestudy_metadata_cleaned.xlsx"), sheet = "SampleInventory")
inv <- inv[match(raw$sampleid, inv$Official.Specimen.No.), ]
stopifnot(!anyNA(inv$Official.Specimen.No.), identical(inv$MSUM.No, raw$Museum_Number),
          identical(inv$Site.No., raw$Locality),
          all(suppressWarnings(as.numeric(inv$`SL.(mm)`)) == as.numeric(raw$SL), na.rm = TRUE))
cdate <- format(as.Date(as.numeric(inv$Date), origin = "1899-12-30"), "%Y-%m-%d")
stopifnot(!anyNA(cdate))

## ---- 2. SRA runs <-> local fastq <-> pipeline sample IDs ------------------------------------
# Not public: SRA run table as exported at submission; available from the authors on request.
sra <- read.delim(P("input_data", "00_raw_data", "sra_run_table_PRJNA1427285.tsv"), stringsAsFactors = FALSE,
                  colClasses = "character")
stopifnot(nrow(sra) == 401, !anyDuplicated(sra$accession), all(sra$bioproject_accession == "PRJNA1427285"),
          all(sra$study == "SRP678891"))
sra$primer_set <- ifelse(grepl("mICOIintF/BR2 primers", sra$title, fixed = TRUE), "PS1",
                   ifelse(grepl("BF2/BR1 primers", sra$title, fixed = TRUE), "PS2", NA))
sra$fish_id <- sub("_GC$", "", sra$sample_name)
stopifnot(!anyNA(sra$primer_set), all(sra$fish_id %in% raw$sampleid))
stopifnot(all(tapply(sra$biosample_accession, sra$fish_id, function(b) length(unique(b))) == 1))

# Not public: local read inventory (every fastq and its run folder); available from the authors on request.
rs <- read.delim(P("input_data", "00_raw_data", "read_sources.tsv"), comment.char = "#", stringsAsFactors = FALSE,
                 colClasses = "character")
rs$file <- basename(rs$path)
seg <- strsplit(rs$path, "/", fixed = TRUE)
rs$run    <- vapply(seg, `[`, "", 3)
rs$ps_dir <- vapply(seg, function(s) if (length(s) == 5) s[4] else NA_character_, "")
stopifnot(nrow(rs) == 826, !anyDuplicated(rs$file))
i1 <- match(sra$filename, rs$file); i2 <- match(sra$filename2, rs$file)
stopifnot(!anyNA(i1), !anyNA(i2), identical(rs$run[i1], rs$run[i2]), grepl("_R1_", sra$filename),
          grepl("_R2_", sra$filename2))
sra$run <- rs$run[i1]
proc <- sra$run != "pilot_study"
stopifnot(all(sub("primerset", "PS", rs$ps_dir[i1][proc]) == sra$primer_set[proc]))
# every non-blank local fastq is in the SRA table, once; the extraction blanks are not
nonblank <- rs$file[!grepl("^BLANK", rs$file)]
stopifnot(setequal(nonblank, c(sra$filename, sra$filename2)), sum(grepl("^BLANK", rs$file)) == 24)
# pipeline sample ID = the CASAVA fastq prefix (qiime tools import)
casava <- function(f) sub("_S[0-9]+_L[0-9]{3}_R[12]_001\\.fastq\\.gz$", "", f)
sra$pipeline_id <- casava(sra$filename)
stopifnot(identical(sra$pipeline_id, casava(sra$filename2)))

## ---- 3. DADA2 tables and the step-02 minimum-ASV filter ----------------------------------------
env <- readLines(P("config.env"))
thr <- c(PS1 = as.integer(sub(".*=", "", grep("^ps1_lo_thresh=", env, value = TRUE))),
         PS2 = as.integer(sub(".*=", "", grep("^ps2_lo_thresh=", env, value = TRUE))))
filtered_runs <- gsub('[()"]', "", sub(".*=", "", grep("^runs_to_filter=", env, value = TRUE)))
stopifnot(!anyNA(thr), identical(filtered_runs, "main_run"))

qz <- function(path) read_qza(path)$data
sra$reads_after_denoising <- NA_real_; sra$asvs_after_denoising <- NA_integer_; sra$retained <- NA
for (ps in c("PS1", "PS2")) {
  psd <- sub("PS", "primerset", ps)
  den  <- lapply(c(main_run = "main_run", repeat_run = "repeat_run"), function(r)
    qz(P("output_data", "01_Filter_And_Denoise", sprintf("%s_%s_denoised", r, psd), "table.qza")))
  filt <- colnames(qz(P("output_data", "02_Merge_Data", sprintf("main_run_%s_filtered_table.qza", psd))))
  allt <- colnames(qz(P("output_data", "02_Merge_Data", sprintf("%s_all_table.qza", psd))))
  stopifnot(setequal(allt, c(filt, colnames(den$repeat_run))), !any(filt %in% colnames(den$repeat_run)))
  for (r in names(den)) {
    k <- which(sra$primer_set == ps & sra$run == r)
    stopifnot(all(sra$pipeline_id[k] %in% colnames(den[[r]])))
    sra$reads_after_denoising[k] <- colSums(den[[r]])[sra$pipeline_id[k]]
    sra$asvs_after_denoising[k]  <- colSums(den[[r]] > 0)[sra$pipeline_id[k]]
    sra$retained[k] <- if (r == "main_run") sra$pipeline_id[k] %in% filt else sra$pipeline_id[k] %in% allt
  }
  m <- sra$primer_set == ps & sra$run == "main_run"
  stopifnot(identical(sra$retained[m], sra$asvs_after_denoising[m] >= thr[[ps]]))   # filter = min ASVs
  # library -> fish map used to collapse libraries to fish (step 03) agrees with the SRA sample names
  s2f <- read.delim(P("input_data", "metadata", sprintf("%s_sample_to_fish.tsv", psd)), comment.char = "#",
                    stringsAsFactors = FALSE, colClasses = "character")
  k <- which(sra$primer_set == ps & proc)
  stopifnot(identical(s2f$fish_id[match(sra$pipeline_id[k], s2f$sampleid)], sra$fish_id[k]))
}

## ---- 4. step-07 analysis sets (rarefied 3000; core-creek model, Table 2 / Figure 5) ----------
meta7 <- load_canonical_meta()
sets <- lapply(c(PS1 = 1, PS2 = 2), function(n) {
  rawps <- build_ps_raw(n, meta7); rare <- rarefy_to(rawps)
  fam <- sample_names(pk_core_model_ps(rare, "family")); asv <- sample_names(pk_core_model_ps(rare, "asv"))
  stopifnot(setequal(fam, asv))
  list(prey_reads = sample_sums(rawps), rare = sample_names(rare), model = fam)
})

## ---- 5. Data File S1: specimens -------------------------------------------------------------
fish <- raw$sampleid
libs_of <- function(ps, f, only_processed = FALSE)
  sra[sra$primer_set == ps & sra$fish_id == f & (!only_processed | sra$run != "pilot_study"), ]
s1 <- data.frame(
  fish_id = fish, msu_museum_voucher = raw$Museum_Number, species = raw$Species, sex = raw$Sex,
  standard_length_mm = as.numeric(raw$SL), eod_waveform = raw$Waveform_Type,
  site = raw$Locality_Name, locality_code = raw$Locality, region = canon$region2,
  site_latitude = unname(site_xy[raw$Locality_Name, 1]), site_longitude = unname(site_xy[raw$Locality_Name, 2]),
  station_latitude = stn$lat, station_longitude = stn$lon,
  collection_date = cdate, eustrongylides = as.integer(raw$Parasite),
  sra_biosample = sra$biosample_accession[match(fish, sra$fish_id)],
  stringsAsFactors = FALSE, check.names = FALSE)
for (ps in c("PS1", "PS2")) {
  s1[[paste0(ps, "_sequenced")]]   <- vapply(fish, function(f) nrow(libs_of(ps, f)) > 0, logical(1))
  s1[[paste0(ps, "_n_libraries")]] <- vapply(fish, function(f) nrow(libs_of(ps, f)), integer(1))
  s1[[paste0(ps, "_retained_min_asv_filter")]] <- vapply(fish, function(f) {
    l <- libs_of(ps, f, only_processed = TRUE); if (nrow(l) == 0) NA else any(l$retained) }, logical(1))
  pr <- sets[[ps]]$prey_reads
  s1[[paste0(ps, "_prey_reads")]] <- ifelse(fish %in% names(pr), pr[fish], NA)
  s1[[paste0(ps, "_rarefied_3000")]]     <- fish %in% sets[[ps]]$rare
  s1[[paste0(ps, "_core_creek_model")]]  <- fish %in% sets[[ps]]$model
}
s1$both_primer_sets_sequenced <- s1$PS1_sequenced & s1$PS2_sequenced
pilot_only <- s1$PS1_sequenced & is.na(s1$PS1_retained_min_asv_filter)
s1$notes <- ""
s1$notes[pilot_only] <- "PS1 reads from the pilot run only; pilot libraries were not processed or analysed."
add_note <- function(notes, k, txt) { notes[k] <- ifelse(notes[k] == "", txt, paste(notes[k], txt)); notes }
s1$notes <- add_note(s1$notes, stn_fallback, "Station 2019-022 shares the coordinates of station 2019-014 (Bambomo Creek).")
s1$notes <- add_note(s1$notes, stn_missing, "No coordinates recorded for station 2019-029 (Upper Bale Creek); site coordinates given.")
# fish that passed the step-02 filter but have no host-filtered reads: prey_reads 0
for (ps in c("PS1", "PS2")) {
  k <- which(s1[[paste0(ps, "_retained_min_asv_filter")]] %in% TRUE & is.na(s1[[paste0(ps, "_prey_reads")]]))
  s1[[paste0(ps, "_prey_reads")]][k] <- 0
}
s1 <- s1[order(num_id(s1$fish_id)), ]

col <- function(name, definition, units, source) data.frame(column = name, definition = definition,
                                                              units = units, source = source)
SRC_FISH  <- "Field specimen sheet (fish_id_metadata.eods.added.tsv), as recorded"
SRC_SRA   <- "NCBI SRA run table, BioProject PRJNA1427285 (SRA study SRP678891)"
SRC_DADA2 <- "QIIME2 DADA2 feature table of the library's sequencing run (step 01)"
ps_rows <- function(ps) {
  lab <- PS_LABEL[[ps]]
  rbind(
    col(paste0(ps, "_sequenced"), paste0("TRUE if at least one gut-content library of this fish was sequenced with ",
        lab, " and deposited at SRA (listed in Data File ", c(PS1 = "S2", PS2 = "S3")[[ps]], ")."),
        "TRUE/FALSE", SRC_SRA),
    col(paste0(ps, "_n_libraries"), paste0("Number of ", lab, " libraries of this fish at SRA (repeat-run and ",
        "pilot-run libraries included)."), "count", SRC_SRA),
    col(paste0(ps, "_retained_min_asv_filter"), paste0("TRUE if at least one ", ps, " library of this fish ",
        "passed the minimum-ASV filter (step 02) and entered the merged feature table; FALSE if all its libraries ",
        "were removed; NA if no library of this fish was processed (not sequenced with ", ps, ", or pilot run only). ",
        "The filter removed main-run libraries with fewer than ", thr[[ps]], " ASV(s) after DADA2; ",
        "repeat-run libraries were not filtered."), "TRUE/FALSE/NA",
        "Step-02 filtered and merged QIIME2 feature tables"),
    col(paste0(ps, "_prey_reads"), paste0("Reads in this fish's host-filtered ", ps, " feature table (libraries ",
        "of the fish summed, host ASVs removed), before rarefaction. NA if no ", ps, " library of the fish entered ",
        "the merged feature table (see ", ps, "_retained_min_asv_filter)."),
        "reads", "Step-06 host-filtered feature table (NO_HOST)"),
    col(paste0(ps, "_rarefied_3000"), paste0("TRUE if the fish had at least 3,000 prey reads with ", ps,
        " and was retained at rarefaction to 3,000 reads (the set used in all ", ps, " diet analyses)."),
        "TRUE/FALSE", "Step-07 analysis object (rarefied in R, depth 3,000, fixed seed)"),
    col(paste0(ps, "_core_creek_model"), paste0("TRUE if the fish is in the ", ps, " P. kingsleyae core-creek ",
        "model set (Mengono, Iboundji, Bambomo and Ipassa creeks; rarefied to 3,000 reads; complete data for ",
        "waveform, region, sex, body size and parasitism) used for Table 2 and Figure 5."), "TRUE/FALSE",
        "Step-07 analysis object (core-creek model set)"))
}
readme1 <- rbind(
  col("fish_id", "Specimen field number; one row per fish sampled.", "", SRC_FISH),
  col("msu_museum_voucher", "MSU Museum catalogue number of the voucher specimen.", "", SRC_FISH),
  col("species", "Species identification. Paramormyrops spp. with a three-letter code are undescribed or provisionally named forms.", "", SRC_FISH),
  col("sex", "Sex at dissection: Female, Male, or Juvenile (immature, sex not determined). NA, not recorded.", "", SRC_FISH),
  col("standard_length_mm", "Standard length (the body-size covariate in the diet models).", "mm", SRC_FISH),
  col("eod_waveform", "EOD waveform type: BP, biphasic; TP, triphasic.", "", SRC_FISH),
  col("site", "Collecting site (creek or river). Spelling as recorded (Bale Creek = Balé Creek).", "", SRC_FISH),
  col("locality_code", "Field collection-station code (2019-xxx); a site may comprise more than one station.", "", SRC_FISH),
  col("region", "Analysis region of the site: North (Mengono, Iboundji), South (Bambomo, Ipassa), Outlier (Balé Creek, about 330 km from the core creeks, used for robustness refits). NA for sites outside the P. kingsleyae design (Emon, Bengue, Louetsi).", "", "Derived from site (canonical_metadata.tsv)"),
  col("site_latitude", "Latitude of the site: one coordinate per site, as used in the spatial analyses. For Emon, Bengue and Louetsi, the station of the site's most common locality code.", "decimal degrees", "Site coordinate table (site_coordinates.csv); field station list"),
  col("site_longitude", "Longitude of the site (see site_latitude).", "decimal degrees", "Site coordinate table (site_coordinates.csv); field station list"),
  col("station_latitude", "Latitude of the collection station (locality_code). NA where none was recorded (see notes).", "decimal degrees", "Field station list (wholestudy_metadata_cleaned.xlsx, sheet Official Site Names)"),
  col("station_longitude", "Longitude of the collection station (locality_code).", "decimal degrees", "Field station list (wholestudy_metadata_cleaned.xlsx, sheet Official Site Names)"),
  col("collection_date", "Date of collection.", "YYYY-MM-DD", "Field specimen inventory (wholestudy_metadata_cleaned.xlsx, sheet SampleInventory)"),
  col("eustrongylides", "Endoparasitic nematode larvae (Eustrongylides sp.) found at dissection: 1, present; 0, not found.", "0/1", SRC_FISH),
  col("sra_biosample", "NCBI BioSample accession of the fish's gut-content sample (shared by all its libraries).", "", SRC_SRA),
  ps_rows("PS1"), ps_rows("PS2"),
  col("both_primer_sets_sequenced", "TRUE if the fish has libraries with both primer sets at SRA (PS1_sequenced and PS2_sequenced).", "TRUE/FALSE", SRC_SRA),
  col("notes", "Exceptions affecting this row.", "", ""))
stopifnot(identical(readme1$column, names(s1)))

## ---- 6. Data Files S2/S3: libraries -----------------------------------------------------------
lib_table <- function(ps) {
  other <- setdiff(c("PS1", "PS2"), ps)
  x <- sra[sra$primer_set == ps, ]
  x <- x[order(num_id(x$fish_id), match(x$run, c("pilot_study", "main_run", "repeat_run")), x$library_ID), ]
  data.frame(fish_id = x$fish_id, library_id = x$library_ID, pipeline_sample_id = x$pipeline_id,
             primer_set = ps, sequencing_run = x$run, fastq_R1 = x$filename, fastq_R2 = x$filename2,
             sra_run_accession = x$accession, sra_biosample = x$biosample_accession,
             reads_after_denoising = x$reads_after_denoising, asvs_after_denoising = x$asvs_after_denoising,
             retained_min_asv_filter = x$retained,
             fish_also_sequenced_other_primer_set = x$fish_id %in% sra$fish_id[sra$primer_set == other],
             stringsAsFactors = FALSE, check.names = FALSE)
}
readme_lib <- function(ps) {
  other <- setdiff(c("PS1", "PS2"), ps)
  rbind(
    col("fish_id", "Specimen field number (Data File S1).", "", SRC_SRA),
    col("library_id", "Library identifier as submitted to SRA (library_ID); unique across Data Files S2 and S3.", "", SRC_SRA),
    col("pipeline_sample_id", "Sample identifier in the QIIME2 pipeline (the fastq name prefix). Differs from library_id for some re-sequenced libraries, whose SRA library names carry a replicate suffix; identifiers repeat between sequencing runs.", "", "fastq file name"),
    col("primer_set", paste0(ps, " = ", PS_LABEL[[ps]], "."), "", SRC_SRA),
    col("sequencing_run", "Illumina MiSeq run: main_run; repeat_run (re-sequencing of libraries); pilot_study (pilot run, not processed or analysed).", "", "Run folder of the fastq (read_sources.tsv)"),
    col("fastq_R1", "Forward-read fastq file name as submitted to SRA.", "", SRC_SRA),
    col("fastq_R2", "Reverse-read fastq file name as submitted to SRA.", "", SRC_SRA),
    col("sra_run_accession", "NCBI SRA run accession.", "", SRC_SRA),
    col("sra_biosample", "NCBI BioSample accession of the fish's gut-content sample.", "", SRC_SRA),
    col("reads_after_denoising", "Reads in the library after primer trimming and DADA2 denoising. NA for pilot-run libraries.", "reads", SRC_DADA2),
    col("asvs_after_denoising", "Amplicon sequence variants (ASVs) with at least one read in the library after DADA2. NA for pilot-run libraries.", "count", SRC_DADA2),
    col("retained_min_asv_filter", paste0("TRUE if the library passed the minimum-ASV filter (step 02) and entered the merged ", ps,
        " feature table. The filter removed main-run libraries with fewer than ", thr[[ps]], " ASV(s) after DADA2; repeat-run libraries were not filtered. NA for pilot-run libraries (not processed)."),
        "TRUE/FALSE/NA", "Step-02 filtered and merged QIIME2 feature tables"),
    col("fish_also_sequenced_other_primer_set", paste0("TRUE if the same fish also has at least one ", PS_LABEL[[other]],
        " library at SRA (Data File ", c(PS1 = "S2", PS2 = "S3")[[other]], ")."), "TRUE/FALSE", SRC_SRA))
}
s2 <- lib_table("PS1"); s3 <- lib_table("PS2")
stopifnot(identical(readme_lib("PS1")$column, names(s2)), identical(readme_lib("PS2")$column, names(s3)))
# every SRA run exactly once across S2 + S3; no blanks
stopifnot(nrow(s2) + nrow(s3) == 401, setequal(c(s2$sra_run_accession, s3$sra_run_accession), sra$accession),
          !anyDuplicated(c(s2$sra_run_accession, s3$sra_run_accession)), !any(grepl("BLANK", c(s2$fastq_R1, s3$fastq_R1))))

## ---- 7. Data File S4: minichromosome FASTA --------------------------------------------------
fa <- readLines(P("output_data", "09_Parasite_ID", "bankit_submission", "sequences.fasta"))
hdr <- grep("^>", fa)
seqs <- vapply(seq_along(hdr), function(i) {
  end <- if (i < length(hdr)) hdr[i + 1] - 1 else length(fa)
  toupper(paste(fa[(hdr[i] + 1):end], collapse = "")) }, "")
names(seqs) <- sub(".*_(mtDNA_[0-9]+).*", "\\1", fa[hdr])
# target gene of each minichromosome (D. renale smtDNA I-XI; Macchiaroli et al. 2025; step-09 pipeline)
MT <- data.frame(id = sprintf("mtDNA_%02d", 1:10), roman = c("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X"),
                 gene = c("ATP6", "COX1", "COX2", "COX3", "CYTB", "NAD1", "NAD2", "NAD3+NAD4L", "NAD4", "NAD5"))
stopifnot(identical(names(seqs), MT$id), all(grepl("^[ACGT]+$", seqs)))
s4 <- unlist(lapply(seq_len(nrow(MT)), function(i) {
  s <- seqs[[MT$id[i]]]
  c(sprintf(">%s_%s Eustrongylides sp. isolate bc1-4_pool mitochondrial minichromosome %s (D. renale-type smtDNA %s), protein-coding %s %s; circular; %d bp",
            MT$id[i], gsub("+", "_", MT$gene[i], fixed = TRUE), MT$id[i], MT$roman[i],
            if (grepl("+", MT$gene[i], fixed = TRUE)) "genes" else "gene", MT$gene[i], nchar(s)),
    substring(s, seq(1, nchar(s), 60), pmin(seq(1, nchar(s), 60) + 59, nchar(s))))
}))

## ---- 8. leak guard, then write ------------------------------------------------------------------
leak <- "/Users/|/mnt/|[A-Za-z]:\\\\|s3://|gs://|onedrive|@[A-Za-z0-9-]+\\.[a-z]{2,}"
txt <- unlist(c(lapply(list(s1, s2, s3, readme1, readme_lib("PS1"), readme_lib("PS2")),
                       function(d) c(names(d), unlist(lapply(d, as.character)))), s4))
stopifnot(!any(grepl(leak, txt, ignore.case = TRUE)))

hs <- createStyle(textDecoration = "bold")
write_book <- function(path, readme, data) {
  wb <- createWorkbook(creator = "Picq et al. 2026")
  addWorksheet(wb, "README"); addWorksheet(wb, "data")
  writeData(wb, "README", readme, headerStyle = hs)
  setColWidths(wb, "README", cols = 1:4, widths = c(34, 100, 16, 50))
  addStyle(wb, "README", createStyle(wrapText = TRUE, valign = "top"), rows = 2:(nrow(readme) + 1), cols = 1:4,
           gridExpand = TRUE)
  writeData(wb, "data", data, headerStyle = hs, keepNA = TRUE, na.string = "NA")
  setColWidths(wb, "data", cols = seq_along(data), widths = "auto")
  freezePane(wb, "data", firstRow = TRUE)
  saveWorkbook(wb, path, overwrite = TRUE)
  message(sprintf("  wrote %s (%d rows x %d columns)", basename(path), nrow(data), ncol(data)))
}
write_book(file.path(OUT, "Data_File_S1_specimens.xlsx"), readme1, s1)
write_book(file.path(OUT, "Data_File_S2_primer_set_1_libraries.xlsx"), readme_lib("PS1"), s2)
write_book(file.path(OUT, "Data_File_S3_primer_set_2_libraries.xlsx"), readme_lib("PS2"), s3)
writeLines(s4, file.path(OUT, "Data_File_S4_Eustrongylides_mitochondrial_assembly.fasta"))
message(sprintf("  wrote Data_File_S4_Eustrongylides_mitochondrial_assembly.fasta (%d sequences, %d bp)",
                nrow(MT), sum(nchar(seqs))))

## ---- 9. counts against the manuscript -------------------------------------------------------------
chk <- data.frame(
  quantity = c("fish sampled", "species", "sites", "fish sequenced PS1", "fish sequenced PS2", "fish sequenced both",
               "fish rarefied PS1 (3000)", "fish rarefied PS2 (3000)", "fish with a diet profile (either set)",
               "P. kingsleyae with a diet profile", "core-creek model PS1", "core-creek model PS2",
               "P. kingsleyae parasitized", "minichromosome total bp"),
  manuscript = c(186, 16, 8, 183, 144, 141, 163, 142, 166, 99, 87, 70, 22, 120650),   # values reported in the manuscript
  data_files = c(nrow(s1), length(unique(s1$species)), length(unique(s1$site)), sum(s1$PS1_sequenced),
                 sum(s1$PS2_sequenced), sum(s1$both_primer_sets_sequenced), sum(s1$PS1_rarefied_3000),
                 sum(s1$PS2_rarefied_3000), sum(s1$PS1_rarefied_3000 | s1$PS2_rarefied_3000),
                 sum((s1$PS1_rarefied_3000 | s1$PS2_rarefied_3000) & s1$species == "Paramormyrops kingsleyae"),
                 sum(s1$PS1_core_creek_model), sum(s1$PS2_core_creek_model),
                 sum(s1$eustrongylides == 1 & s1$species == "Paramormyrops kingsleyae"), sum(nchar(seqs))))
chk$agree <- ifelse(chk$manuscript == chk$data_files, "", "DIFFERS")
message("\n== counts: manuscript vs data files ==")
print(chk, row.names = FALSE)
