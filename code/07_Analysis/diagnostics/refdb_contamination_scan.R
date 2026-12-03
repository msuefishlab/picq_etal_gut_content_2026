#!/usr/bin/env Rscript
# =============================================================================
# refdb_contamination_scan.R  --  Reference-database contamination scan (local barcode library)
# =============================================================================
#
# WHAT THIS DOES
#   All-vs-all near-identity scan of the 429 local COI barcodes
#   (allschmidt429.fasta) to find near-identical sequences whose taxonomy
#   labels span >= 2 insect orders (or different phyla) -- the fingerprint of
#   cross-contamination during barcode generation. Produces the tables
#   consumed by code/07_Analysis/diagnostics/04_local_barcode_contribution.Rmd
#   (Section 6, "Reference-database contamination scan") and by
#   code/07_Analysis/figures/FigS2_local_barcode.R (Figure S2).
#
# HOW TO RUN (outside the Rmd knit; needs BLAST+ blastn and makeblastdb):
#
#     cd <repo root>
#     Rscript code/07_Analysis/diagnostics/refdb_contamination_scan.R
#
#   blastn and makeblastdb are taken from PATH; set the BLASTN / MAKEBLASTDB
#   env vars to point at specific binaries.
#
# METHODOLOGY
#   1. makeblastdb (nucl) on the fasta; all-vs-all blastn,
#      -outfmt "6 qseqid sseqid pident length qlen slen".
#      Keep pairs with pident >= 99 AND length >= 90% of qlen AND qseqid != sseqid.
#   2. Connected-component clustering (igraph) over those near-identical pairs.
#   3. Map each barcode -> order (from custom_lineages_verified.tsv, expanding
#      the semicolon-separated seqIDs; phylum used as the order label when the
#      lineage order is blank, e.g. the Annelida/Hirudinea leech). Family label
#      for Caenidae counting is taken from the FASTA header (2nd token).
#   4. A cluster spanning >= 2 distinct orders = a contamination cluster.
#   5. Classify each Caenidae-labelled barcode:
#        cross_order_contaminated  -> in a >= 2-order cluster
#        within_order_mixed        -> in a multi-family cluster, all Ephemeroptera
#        clean                     -> singleton or pure-Caenidae cluster
#
# OUTPUTS (written to output_data/07_Analysis/refdb_contamination/):
#   verdict.tsv                          (headerless key<TAB>value)
#   contamination_clusters.tsv           (header; one row per >=2-order cluster)
#   caenidae_barcode_classification.tsv  (header; one row per Caenidae barcode)
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
})

set.seed(42)

# --- Paths -------------------------------------------------------------------
root      <- tryCatch(rprojroot::find_root(rprojroot::has_file(".git/index") |
                                           rprojroot::is_git_root),
                      error = function(e) getwd())
ref_dir   <- file.path(root, "output_data/04_Reference_Database")
# Not public: the 429-barcode local library (19 barcodes not on GenBank) and its verified lineage table; available from the authors on request.
fasta     <- file.path(ref_dir, "allschmidt429.fasta")
lineages  <- file.path(ref_dir, "custom_lineages_verified.tsv")
out_dir   <- file.path(root, "output_data/07_Analysis/refdb_contamination")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

blastn      <- Sys.getenv("BLASTN",      Sys.which("blastn"))
makeblastdb <- Sys.getenv("MAKEBLASTDB", Sys.which("makeblastdb"))
stopifnot(file.exists(fasta), file.exists(lineages),
          file.exists(blastn), file.exists(makeblastdb))

NEARID_PIDENT <- 99   # near-identity threshold (%)
MIN_COV_FRAC  <- 0.90 # alignment length must be >= 90% of query length

# --- 1. Parse FASTA: seqID + family label from header ------------------------
fa_lines <- readLines(fasta)
hdr      <- fa_lines[startsWith(fa_lines, ">")]
hdr_tok  <- str_match(hdr, "^>(\\S+)\\s*(.*)$")
fasta_meta <- tibble(
  seqID        = hdr_tok[, 2],
  family_label = str_trim(hdr_tok[, 3])
)
fasta_meta$family_label[fasta_meta$family_label == ""] <- NA
message(sprintf("FASTA barcodes: %d", nrow(fasta_meta)))

# --- 2. Map seqID -> order (+ phylum fallback) from lineage table ------------
lin <- read_tsv(lineages, show_col_types = FALSE)
seqid_order <- lin %>%
  select(phylum, order, family, seqIDs) %>%
  separate_rows(seqIDs, sep = ";") %>%
  mutate(seqIDs = str_trim(seqIDs)) %>%
  filter(seqIDs != "") %>%
  mutate(
    order_lin = na_if(str_trim(replace_na(order, "")), ""),
    phylum    = na_if(str_trim(replace_na(phylum, "")), ""),
    # Order label: lineage order, else phylum (so the Annelida leech reads as a
    # distinct non-insect "order" -> flags cross-phylum contamination).
    order_label = coalesce(order_lin, phylum)
  ) %>%
  select(seqID = seqIDs, order_label)

barcodes <- fasta_meta %>%
  left_join(seqid_order, by = "seqID")
# Placeholder FASTA labels (Unknown / Animalia) carry no order signal -> NA.
# Anything still unmapped stays NA and never contributes a spurious order.

n_barcodes <- nrow(barcodes)

# --- 3. BLAST all-vs-all -----------------------------------------------------
db_prefix  <- file.path(out_dir, "allschmidt429_blastdb")
blast_out  <- file.path(out_dir, "allvsall_blast.tsv")

message("Building BLAST db ...")
system2(makeblastdb,
        c("-in", shQuote(fasta), "-dbtype", "nucl", "-out", shQuote(db_prefix)),
        stdout = FALSE)

message("Running all-vs-all blastn ...")
system2(blastn, c(
  "-query", shQuote(fasta),
  "-db",    shQuote(db_prefix),
  "-outfmt", shQuote("6 qseqid sseqid pident length qlen slen"),
  "-perc_identity", "99",
  "-max_target_seqs", "1000",
  "-num_threads", "4",
  "-out", shQuote(blast_out)
), stdout = FALSE)

blast <- read_tsv(blast_out,
                  col_names = c("qseqid", "sseqid", "pident", "length",
                                "qlen", "slen"),
                  show_col_types = FALSE)

# --- 1. Near-identical pairs -------------------------------------------------
pairs <- blast %>%
  filter(qseqid != sseqid,
         pident >= NEARID_PIDENT,
         length >= MIN_COV_FRAC * qlen)

# Collapse to undirected unique pairs, keep pident range per pair
pairs_undirected <- pairs %>%
  mutate(a = pmin(qseqid, sseqid), b = pmax(qseqid, sseqid)) %>%
  group_by(a, b) %>%
  summarise(pident = max(pident), .groups = "drop")

n_nearid_pairs <- nrow(pairs_undirected)
message(sprintf("Near-identical pairs (>=%g%%, >=%g%% cov): %d",
                NEARID_PIDENT, 100 * MIN_COV_FRAC, n_nearid_pairs))

# --- 2. Connected-component clustering ---------------------------------------
g <- graph_from_data_frame(pairs_undirected[, c("a", "b")], directed = FALSE)
comp <- components(g)
cluster_map <- tibble(seqID = names(comp$membership),
                      cluster = as.integer(comp$membership))

barcodes <- barcodes %>%
  left_join(cluster_map, by = "seqID")

# --- Cross-order pairs (both endpoints have an order, and they differ) -------
ord_lookup <- setNames(barcodes$order_label, barcodes$seqID)
pairs_undirected <- pairs_undirected %>%
  mutate(ord_a = ord_lookup[a], ord_b = ord_lookup[b],
         cross_order = !is.na(ord_a) & !is.na(ord_b) & ord_a != ord_b)
n_cross_order_pairs <- sum(pairs_undirected$cross_order)
message(sprintf("Cross-order pairs: %d", n_cross_order_pairs))

# --- 3. Per-cluster statistics ----------------------------------------------
# Edge pident summarised onto clusters
edge_cluster <- pairs_undirected %>%
  left_join(cluster_map, by = c("a" = "seqID")) %>%
  rename(cluster = cluster)

cluster_stats <- barcodes %>%
  filter(!is.na(cluster)) %>%
  group_by(cluster) %>%
  summarise(
    n_members      = n(),
    n_orders       = n_distinct(order_label[!is.na(order_label)]),
    orders_spanned = paste(sort(unique(order_label[!is.na(order_label)])),
                           collapse = ","),
    has_caenidae   = any(family_label == "Caenidae", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    edge_cluster %>%
      group_by(cluster) %>%
      summarise(min_pident = min(pident), max_pident = max(pident),
                .groups = "drop"),
    by = "cluster"
  )

# --- 4. Contamination clusters (span >= 2 orders) ---------------------------
contam <- cluster_stats %>%
  filter(n_orders >= 2) %>%
  arrange(desc(n_members)) %>%
  mutate(cluster = row_number()) %>%   # renumber so cluster 1 = dominant
  select(cluster, n_members, n_orders, min_pident, max_pident,
         orders_spanned, has_caenidae)

n_contamination_clusters <- nrow(contam)

# Map original component id -> contamination-cluster rank (for Caenidae table)
contam_orig <- cluster_stats %>%
  filter(n_orders >= 2) %>%
  arrange(desc(n_members)) %>%
  mutate(contam_cluster = row_number(),
         orders_spanned_contam = orders_spanned) %>%
  select(orig_cluster = cluster, contam_cluster, orders_spanned_contam)

# --- 5. Classify Caenidae barcodes ------------------------------------------
# Family diversity per (non-contamination) cluster, using FASTA family labels
cluster_family_ct <- barcodes %>%
  filter(!is.na(cluster)) %>%
  group_by(cluster) %>%
  summarise(n_families = n_distinct(family_label[!is.na(family_label)]),
            .groups = "drop")

contam_ids <- cluster_stats$cluster[cluster_stats$n_orders >= 2]

caen <- barcodes %>%
  filter(family_label == "Caenidae") %>%
  left_join(cluster_family_ct, by = "cluster") %>%
  left_join(contam_orig, by = c("cluster" = "orig_cluster")) %>%
  mutate(
    in_contam_cluster = !is.na(cluster) & cluster %in% contam_ids,
    classification = case_when(
      in_contam_cluster                     ~ "cross_order_contaminated",
      !is.na(cluster) & n_families > 1      ~ "within_order_mixed",
      TRUE                                  ~ "clean"
    ),
    contamination_cluster = contam_cluster,          # rank id (NA if not contam)
    fused_orders = ifelse(in_contam_cluster, orders_spanned_contam, NA)
  ) %>%
  select(seqID, family_label, order_label, component = cluster,
         contamination_cluster, fused_orders, n_cluster_families = n_families,
         classification) %>%
  arrange(classification, seqID)

n_caen_total  <- nrow(caen)
n_caen_cross  <- sum(caen$classification == "cross_order_contaminated")
n_caen_within <- sum(caen$classification == "within_order_mixed")
n_caen_clean  <- sum(caen$classification == "clean")

caen_in_contam <- n_caen_cross > 0
caen_verdict <- dplyr::case_when(
  n_caen_cross > 0 & n_caen_clean > 0 ~ "GATED_RECOVERABLE",
  n_caen_cross > 0                    ~ "GATED_BLOCKED",
  TRUE                                ~ "CLEARED"
)

# --- Write outputs -----------------------------------------------------------
verdict <- tibble::tribble(
  ~key,                                  ~value,
  "n_barcodes",                          as.character(n_barcodes),
  "nearid_threshold",                    as.character(NEARID_PIDENT),
  "n_nearid_pairs",                      as.character(n_nearid_pairs),
  "n_cross_order_pairs",                 as.character(n_cross_order_pairs),
  "n_contamination_clusters",            as.character(n_contamination_clusters),
  "caenidae_in_contamination_cluster",   ifelse(caen_in_contam, "TRUE", "FALSE"),
  "caenidae_verdict",                    caen_verdict,
  "n_caenidae_total",                    as.character(n_caen_total),
  "n_caenidae_clean",                    as.character(n_caen_clean),
  "n_caenidae_within",                   as.character(n_caen_within),
  "n_caenidae_cross",                    as.character(n_caen_cross)
)

write_tsv(verdict, file.path(out_dir, "verdict.tsv"), col_names = FALSE)
write_tsv(contam,  file.path(out_dir, "contamination_clusters.tsv"))
write_tsv(caen,    file.path(out_dir, "caenidae_barcode_classification.tsv"))

# --- Console summary ---------------------------------------------------------
message("\n================ SCAN SUMMARY ================")
message(sprintf("Barcodes:                 %d", n_barcodes))
message(sprintf("Near-identical pairs:     %d", n_nearid_pairs))
message(sprintf("Cross-order pairs:        %d", n_cross_order_pairs))
message(sprintf("Contamination clusters:   %d", n_contamination_clusters))
if (n_contamination_clusters > 0) {
  message(sprintf("Dominant cluster:         %d members, %d orders [%s]",
                  contam$n_members[1], contam$n_orders[1],
                  contam$orders_spanned[1]))
}
message(sprintf("Caenidae total/clean/within/cross:  %d / %d / %d / %d",
                n_caen_total, n_caen_clean, n_caen_within, n_caen_cross))
message(sprintf("Caenidae verdict:         %s", caen_verdict))
message("==============================================")

# Clean up BLAST db index files (keep the raw hits table for provenance)
unlink(paste0(db_prefix, c(".ndb", ".nhr", ".nin", ".njs", ".not",
                           ".nsq", ".ntf", ".nto")))
