# Electric signal polymorphism does not predict dietary niche partitioning in a weakly electric fish

Code for: Picq S, Gorsuch R, Bills R, Koenig L, Ngoua Aba'a N, Nzigou F, Mipounga HK, Knobloch EC, Schmidt RC,
Parkanzky E, Benbow ME, Gallant JR (2026). *Electric signal polymorphism does not predict dietary niche
partitioning in a weakly electric fish.*

This repository holds the analysis code the paper relies on: COI amplicon processing of mormyrid gut contents
(QIIME2), the ecological analyses and figures (R), the electric organ discharge (EOD) measurements (MATLAB), and the
assembly of the mitochondrial minichromosomes of an endoparasitic nematode, *Eustrongylides* sp. (Oxford
Nanopore). It is a curated copy of the authors' working repository; its history starts at publication.

## Layout

| Path | Contents |
|---|---|
| `config.env` | Paths and settings. Every script sources it; set the site-specific values at the top. |
| `code/00_Inputs/` | Rebuild the sample sheets from Data Files S1–S3 and download the reads from SRA. Run first. |
| `code/00_Phenotyping/` | EOD waveform measurement (MATLAB). Shipped to document the method; the recordings are not public. |
| `code/01_Filter_And_Denoise/` | Import, primer trimming (cutadapt), DADA2 denoising, per run and primer set. |
| `code/02_MergeData/` | Drop low-diversity libraries, merge runs. |
| `code/03_Cluster_Reads/` | Cluster ASVs at 98.5% identity, collapse libraries to fish. |
| `code/04_Reference_Database/` | Build the COInr + local-barcode reference and train the naive Bayes classifier (see its README). |
| `code/05_Taxanomic_Assignment/` | Taxonomy by vsearch and by the naive Bayes classifier. |
| `code/06_Generate_Output/` | Combine the two assignments, remove host reads, export fish-level tables. |
| `code/07_Analysis/` | Ecological analyses (R Markdown), figures and supplementary tables (see its README). |
| `code/09_Parasite_ID/` | Nematode mitochondrial and rRNA assembly and annotation from ONT reads (see its README). |
| `images/` | Container definitions: QIIME2, R 4.4.0 (`renv.lock`), mkCOInr (see its README). |

Steps 01–06 and the step-07 cluster runner are SLURM batch scripts run with Singularity. Edit the `#SBATCH` header
lines (account, partition, time, memory) for your cluster. Step 07 runs anywhere R 4.4.0 with the packages in
`images/renv.lock` is available, most simply inside the R image.

Clone the repository with git rather than downloading a ZIP: every script finds the repository root with
`git rev-parse --show-toplevel`, which fails without the `.git` folder.

## Data

| Data | Where |
|---|---|
| Amplicon reads (both primer sets, all libraries) | NCBI SRA, BioProject PRJNA1427285; run accession of every library in Data Files S2 and S3 |
| Specimen metadata (species, sex, size, EOD waveform, site, coordinates, parasitism) | Data File S1 |
| Local COI barcodes of macroinvertebrates from the study sites | GenBank PZ248292–PZ248701 |
| COInr reference database | Meglécz (2023), Zenodo; see `input_data/04_Reference_Database/SOURCES.tsv` |
| *Eustrongylides* sp. ITS and COX1 | GenBank PZ255420, PZ259218 |
| *Eustrongylides* sp. mitochondrial minichromosomes | Data File S4 |
| Nanopore reads of the parasite | NCBI SRA; see `input_data/09_Parasite_ID/SOURCES.tsv` |

The Supplementary Data Files are published with the paper and are the authoritative tables. To start:

```bash
# 1. download Data Files S1-S3 (xlsx) from the paper into input_data/data_files/
Rscript code/00_Inputs/make_input_sheets.R      # writes input_data/metadata/*.tsv and the SRA download plan
bash code/00_Inputs/fetch_sra_reads.sh          # needs SRA Toolkit; places reads where step 01 expects them
```

### Not public

These inputs are not deposited. They are available from the authors on request. Without them the listed results
cannot be regenerated from this repository:

| Input | Results that need it |
|---|---|
| Invertebrate availability survey (`input_data/menu_data/`) | Table 4, Figure 7, the Chesson's α part of Table S13 |
| EOD recordings and shape measurements (`input_data/2019_EODs/`, `output_data/EOD_Plots/measurement_data.csv`) | Figure 6A, Table S9, stage 06 |
| Prey habitat lookup tables (`input_data/metadata/prey_{order,family}_habitat.csv`) | The habitat split in Figure 4 |
| Lineage-verified taxonomy of the local barcodes and 19 barcodes not on GenBank | An exact rebuild of the step-04 classifier |
| Extraction-blank reads (not deposited at SRA) | DADA2 in step 01 learned its error model with the blanks included, so a rerun without them can differ slightly |
| Field sheets and the local read inventory | Running `code/07_Analysis/supplement/build_data_files.R`, which built Data Files S1–S4 |

## Which script makes which figure or table

Figure-script names carry working numbers; the manuscript number is in the left column. Stage Rmds are in
`code/07_Analysis/`, figure scripts in `code/07_Analysis/figures/`.

| Manuscript | Script (inputs written by) |
|---|---|
| Figures 1, 2, 8A–C | Photographs, map and illustrations (no code) |
| Figure 3; Figures S3, S5, S7 | `figures/Fig4_bale_landscape.R` (`03_community_baseline.Rmd`) |
| Figure 4 | `figures/Fig8_diet_composition.R` (`13_diet_composition.Rmd`) |
| Figure 5; Figures S4, S6, S8 | `figures/Fig3_pk_landscape.R` (`04_population_contrast.Rmd`) |
| Figure 6 | `figures/Fig5A_eod_decay.R`, `figures/Fig5_direct_tests.R` (`05_noise_floor.Rmd`, `06_eod_within_creek.Rmd`, `08_enrichment.Rmd`) |
| Figure 7 | `figures/Fig6_convergence.R` (`_availability_null.R`, `10_availability.Rmd`) |
| Figure 8D | `figures/Fig7D_prevalence.R` (`11_independent.Rmd`) |
| Figure S1 | `figures/FigS1_cross_primer.R` |
| Figure S2 | `figures/FigS2_local_barcode.R` (`diagnostics/04_local_barcode_contribution.Rmd`, `diagnostics/refdb_contamination_scan.R`) |
| Table 2 | `04_population_contrast.Rmd` (`marginal_permanova.csv`, `betadisper.csv`) |
| Table 3 | `06_eod_within_creek.Rmd` (`eod_dbrda.csv`), `08_enrichment.Rmd` (`enrichment_reproducibility.csv`) |
| Table 4 | `10_availability.Rmd` (`stage10_3_passive_null.csv`) |
| Tables S1–S15 | `supplement/build_tables.R`, from the stage CSVs (S3: `diagnostics/03_filtering_loss_analysis.Rmd`; S4: `05_analyze_blast_results.Rmd`) |
| Data Files S1–S4 | `supplement/build_data_files.R` (needs non-public inputs; see above) |
| Supplementary Sections S1, S2 | `code/09_Parasite_ID/` |

Numbers cited in the text without a table come from the stage that the `code/07_Analysis/README.md` lists for them
(rarefaction and coverage: `01_rarefaction_sweep.Rmd`; assignment rates: `diagnostics/02_assignment_diagnostics.Rmd`;
spatial: `07_spatial.Rmd`).

## Requirements

- Singularity/Apptainer and SLURM for steps 01–06 (QIIME2 2024.10 image) and the BLAST of unassigned ASVs.
- R 4.4.0 with the packages pinned in `images/renv.lock` (or the R image) for step 07.
- MATLAB for step 00; SRA Toolkit for `code/00_Inputs/fetch_sra_reads.sh`; BLAST+ for the step-07 scans; for
  step 09, the tools listed in `code/09_Parasite_ID/README.md`.

## License

MIT (see `LICENSE`).
