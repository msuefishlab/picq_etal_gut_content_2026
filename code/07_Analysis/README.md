# Step 07: ecological analyses, figures and supplementary tables

Step 07 reads the fish-level prey tables from steps 01–06 (`output_data/06_Generate_Output/*NO_HOST.qza` and
taxonomy) and the sample sheets written by `code/00_Inputs/make_input_sheets.R`. Each stage writes its results to
`output_data/07_Analysis/<stage>/{tables,figures,logs}/` (including a `findings.csv`) and knits its HTML report into
`output_data/07_Analysis/`. Figures go to `output_data/07_Analysis/manuscript_figures/`, with a copy named by
manuscript number in `manuscript_figures/ms/`.

## How to run

All R code runs in the R image (`rimage` in `config.env`, i.e. `images/r4guts.sif`; see `images/README.md`).
Run everything from the repository root: the figure scripts and `dnet_taxonomic_normalization.R` use paths relative
to it.

- Interactively: `bash images/runr4guts.sh` starts RStudio Server from the image; open an Rmd and Knit (each Rmd's
  `knit:` field renders into `output_data/07_Analysis/`).
- From the shell:

  ```bash
  source config.env
  singularity exec --bind "$root" "$rimage" Rscript code/07_Analysis/_reconcile_metadata.R
  singularity exec --bind "$root" "$rimage" Rscript -e \
    "rmarkdown::render('code/07_Analysis/04_population_contrast.Rmd', output_dir = 'output_data/07_Analysis')"
  singularity exec --bind "$root" "$rimage" Rscript code/07_Analysis/figures/Fig3_pk_landscape.R
  ```

- On a SLURM cluster: `bash code/07_Analysis/hpcc/submit_knits.sh [--figures]` submits the preflight, every stage
  and diagnostic, `13_diet_composition`, and (with `--figures`) the figure scripts as dependent jobs, each running
  `hpcc/knit_stage.sb` in the image. Edit the `#SBATCH` headers for your cluster. It does not run the contamination
  scan, the BLAST block, `dnet_taxonomic_normalization.R` or `supplement/build_tables.R`. Each job starts only if
  the jobs it waits for succeeded (`afterok`). Without the non-public inputs (below), `06_eod_within_creek`,
  `10_availability` and `13_diet_composition` fail, and so does `05_analyze_blast_results` until the BLAST block
  has run; `13_diet_composition` and the figure jobs then never start. Remove those stages from `STAGES`, or run
  the remaining stages and figure scripts directly.

## Run order

1. `_reconcile_metadata.R` (preflight): writes `output_data/07_Analysis/canonical_metadata.tsv`, which every stage
   reads.
2. `dnet_taxonomic_normalization.R`: writes `input_data/menu_data/dnet_normalized.csv` for stage 10 and Figure 7
   (needs the availability survey, not public).
3. Stages, in any order after the preflight: `01_rarefaction_sweep`, `03_community_baseline`,
   `04_population_contrast`, `05_noise_floor`, `06_eod_within_creek`, `07_spatial`, `08_enrichment`,
   `10_availability`, `11_independent`.
4. Diagnostics: first `Rscript code/07_Analysis/diagnostics/refdb_contamination_scan.R` (outside the knit; needs
   `blastn` and `makeblastdb` on PATH), then `diagnostics/02`, `03` and `04`.
5. `13_diet_composition` (after `diagnostics/02`, whose whole-assemblage table it quotes when present).
6. BLAST block, on a cluster, after `diagnostics/03` (which writes `removed_asvs_full_list.csv`): see
   `05_BLAST_Unassigned_README.md`; set `blast_nt_db` in `config.env`. Then knit `05_analyze_blast_results.Rmd`.
7. Figures, each after the stages it reads (table below): `figures/_prep_objects.R` first (caches the objects
   `FigS1_cross_primer.R` reads), and `Fig5A_eod_decay.R` before `Fig5_direct_tests.R`.
8. `supplement/build_tables.R` last: writes the supplementary tables (`TabS1.md`–`TabS15.md`, plus CSVs) to
   `output_data/07_Analysis/supplement_tables/`.

## Files

Shared code (sourced, not run on its own):

- `core_setup.R`: loads both primer sets, rarefies to 3,000 reads in R at a fixed seed, checks the depth, builds
  the analysis subsets.
- `_models.R`: constants, output harness (`write_table`, `tag_finding`), object builders, distances, marginal
  PERMANOVA, betadisper, the exact creek-permutation test and the creek-separation helpers.
- `gut_analysis_2026_helpers.R`: loading, plotting and analysis helpers (SIMPER drill-downs, alpha tests, electivity).
- `_availability_null.R`: menu loaders and the two-sided passive-sampling null (stage 10, Figure 7).

Scripts and reports:

- `_reconcile_metadata.R`: canonical metadata (creek names, analysis region, design checks).
- `dnet_taxonomic_normalization.R`: harmonises the taxonomic resolution of the invertebrate availability survey.
- `01_rarefaction_sweep.Rmd`: depth sweep (1,500 / 3,000 / 6,000), dropout by design axis, coverage.
- `03_community_baseline.Rmd`: the Balé multi-species community (composition, distances, PERMANOVA, dispersion,
  alpha diversity).
- `04_population_contrast.Rmd`: *P. kingsleyae* in four creeks (creek separation, creek-level waveform test,
  fish-level traits).
- `05_noise_floor.Rmd`: same-fish sequencing-noise floor versus between-fish dissimilarity.
- `06_eod_within_creek.Rmd`: Direct Test 1, within-creek EOD shape versus diet (dbRDA, restricted permutations).
- `07_spatial.Rmd`: geography as a rival explanation (spatially conditioned dbRDA, nearest-neighbour geometry).
- `08_enrichment.Rmd`: Direct Test 2, cross-region reproducibility of family enrichment.
- `10_availability.Rmd`: prey availability (menu precision, passive-sampling null, SIMPER, Chesson's alpha).
- `11_independent.Rmd`: parasite prevalence by creek.
- `13_diet_composition.Rmd`: descriptive diet of *P. kingsleyae* (ranked prey, aquatic versus terrestrial prey).
- `diagnostics/02_assignment_diagnostics.Rmd`: taxonomy assignment rates by primer set.
- `diagnostics/03_filtering_loss_analysis.Rmd`: reads and ASVs lost to taxonomy filtering.
- `diagnostics/04_local_barcode_contribution.Rmd`: local barcodes versus COInr in assignment; contamination-scan
  report.
- `diagnostics/refdb_contamination_scan.R`: all-vs-all BLAST of the local barcodes for cross-order contamination.
- `05_blast_unassigned_asvs.sh`, `05_blast_unassigned_parallel_submit.sh`, `05_blast_unassigned_run_all.sh`,
  `05_blast_unassigned_array.sb`, `05_blast_unassigned_submit.sb`: BLAST of high-abundance unassigned ASVs
  against NCBI nt (`05_BLAST_Unassigned_README.md`).
- `05_analyze_blast_results.Rmd`: summarises those BLAST hits.
- `figures/_figure_theme.R`: figure style, palettes and `save_house()`; `FIG_MS_MAP` maps script names to
  manuscript figure numbers. `figures/Fig*.R`: one script per figure (table below).
- `supplement/build_tables.R`: Tables S1–S15 from the stage CSVs.
- `supplement/build_data_files.R`: documents how Data Files S1–S4 were built; needs inputs that are not public.
- `hpcc/submit_knits.sh`, `hpcc/knit_stage.sb`: the SLURM runner.

## Manuscript figures and tables

Figure scripts keep their working numbers; `FIG_MS_MAP` in `figures/_figure_theme.R` gives the manuscript number.
Figures 1, 2 and 8A–C (photographs, map, EOD traces) are assembled by hand, not drawn by step 07.

| Manuscript | Script | Needs |
|---|---|---|
| Figure 3; Figures S3, S5, S7 | `figures/Fig4_bale_landscape.R` | 03 |
| Figure 4 | `figures/Fig8_diet_composition.R` | 13 |
| Figure 5; Figures S4, S6, S8 | `figures/Fig3_pk_landscape.R` | 04 |
| Figure 6 | `figures/Fig5A_eod_decay.R`, then `figures/Fig5_direct_tests.R` | 06 (A), 05_noise_floor (B), 08 (C) |
| Figure 7 | `figures/Fig6_convergence.R` | 10 and the menu survey |
| Figure 8D | `figures/Fig7D_prevalence.R` | 11 |
| Figure S1 | `figures/FigS1_cross_primer.R` | `figures/_prep_objects.R` |
| Figure S2 | `figures/FigS2_local_barcode.R` | diagnostics/04 and the contamination scan |
| Table 2 | `04_population_contrast.Rmd` | `population_contrast/tables/marginal_permanova.csv`, `betadisper.csv` |
| Table 3 | `06_eod_within_creek.Rmd`, `08_enrichment.Rmd` | `eod_within_creek/tables/eod_dbrda.csv`, `enrichment/tables/enrichment_reproducibility.csv` |
| Table 4 | `10_availability.Rmd` | `availability/tables/stage10_3_passive_null.csv` |
| Tables S2, S5, S6 | `supplement/build_tables.R` | 03 |
| Table S3 | `supplement/build_tables.R` | diagnostics/03 |
| Table S4 | `supplement/build_tables.R` | 05_analyze_blast_results |
| Tables S7, S8 | `supplement/build_tables.R` | 04 |
| Table S9 | `supplement/build_tables.R` | 06 |
| Table S10 | `supplement/build_tables.R` | 08 |
| Table S11 | `supplement/build_tables.R` | 05_noise_floor |
| Table S12 | `supplement/build_tables.R` | 07_spatial |
| Table S13 | `supplement/build_tables.R` | 10 |
| Table S14 | `supplement/build_tables.R` | 11 |
| Table S15 | `supplement/build_tables.R` | 03, `Fig3_pk_landscape.R`, `Fig4_bale_landscape.R` |

## Inputs that are not public

These are available from the authors on request. Without them:

- Invertebrate availability survey (`input_data/menu_data/`): `dnet_taxonomic_normalization.R`, the availability
  analyses of `10_availability.Rmd` (Table 4, Table S13b) and Figure 7 cannot run.
- EOD measurements (`output_data/EOD_Plots/measurement_data.csv`, from step 00) and raw recordings
  (`input_data/2019_EODs/`): `06_eod_within_creek.Rmd` (Direct Test 1 in Table 3; Table S9) and Figure 6 cannot run.
- Prey habitat lookups (`input_data/metadata/prey_order_habitat.csv`, `prey_family_habitat.csv`): the habitat
  section of `13_diet_composition.Rmd` and Figure 4 cannot run.
- The 19 local barcodes not on GenBank and the reference-database lineage edits: step 04 cannot rebuild the exact
  reference database, so taxonomy, and every step-07 number, from a rebuilt database can differ from the paper;
  `refdb_contamination_scan.R`, `diagnostics/04` and Figure S2 need the full local library
  (`output_data/04_Reference_Database/allschmidt429.*`, `custom_lineages_verified.tsv`).
- Field sheets, the local read inventory and the SRA run table: only `supplement/build_data_files.R` (the Data Files
  it built are published).
- Mormyrid phylogeny (`input_data/ssAll_iqtree_timtree.tree`): optional in `core_setup.R`; no result uses it.
