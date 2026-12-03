#!/bin/bash
# Re-run step 07 on a SLURM cluster as parallel jobs, in dependency order:
#   1. preflight      _reconcile_metadata.R (writes canonical_metadata.tsv)
#   2. stages         every stage and diagnostic that needs only the preflight, all at once
#   3. diet           13_diet_composition (reads diagnostics/02 output)
#   4. figures        (with --figures) _prep_objects.R, then the figure scripts at once, after step 3
# Before submitting: run code/07_Analysis/diagnostics/refdb_contamination_scan.R (outside the knit; it
# needs blastn and makeblastdb), which diagnostics/04_local_barcode_contribution and
# figures/FigS2_local_barcode.R read. 05_analyze_blast_results needs the BLAST block's results
# (05_BLAST_Unassigned_README.md).
# Usage, on the cluster, from anywhere in the repo:
#   bash code/07_Analysis/hpcc/submit_knits.sh [--figures]
# Logs: output_data/slurm_logs/k07_<name>-<jobid>.out. Watch with: squeue -u $USER -n <name>
set -eo pipefail
root="$(git rev-parse --show-toplevel)"
cd "${root}"
source "${root}/config.env"
logs="${root}/output_data/slurm_logs"
sb="${root}/code/07_Analysis/hpcc/knit_stage.sb"
mkdir -p "${logs}"

submit() {   # $1 short name, $2 target relative to root, $3 dependency job ids (colon-separated, optional)
  sbatch --parsable --job-name "k07_$1" --output "${logs}/k07_$1-%j.out" \
         ${3:+--dependency=afterok:$3} --export=root="${root}",target="$2" "${sb}"
}

STAGES=(01_rarefaction_sweep 03_community_baseline 04_population_contrast
        05_noise_floor 05_analyze_blast_results 06_eod_within_creek 07_spatial 08_enrichment
        10_availability 11_independent
        diagnostics/02_assignment_diagnostics
        diagnostics/03_filtering_loss_analysis diagnostics/04_local_barcode_contribution)
FIGURES=(Fig3_pk_landscape Fig4_bale_landscape Fig5A_eod_decay Fig5_direct_tests
         Fig6_convergence Fig7D_prevalence Fig8_diet_composition FigS1_cross_primer FigS2_local_barcode)

pre=$(submit preflight code/07_Analysis/_reconcile_metadata.R)
echo "preflight  ${pre}"

ids=()
for s in "${STAGES[@]}"; do
  id=$(submit "$(basename "$s")" "code/07_Analysis/${s}.Rmd" "${pre}")
  ids+=("${id}"); echo "stage      ${id}  ${s}"
done
wave=$(IFS=:; echo "${ids[*]}")

diet=$(submit 13_diet_composition code/07_Analysis/13_diet_composition.Rmd "${wave}")
echo "diet       ${diet}"

if [[ "${1:-}" == "--figures" ]]; then
  prep=$(submit fig_prep code/07_Analysis/figures/_prep_objects.R "${diet}")
  echo "fig prep   ${prep}"
  for f in "${FIGURES[@]}"; do
    dep="${prep}"
    # Fig5_direct_tests assembles Figure 6 from the panel Fig5A_eod_decay caches; wait for it.
    [[ "$f" == Fig5_direct_tests ]] && dep="${prep}:${fig5a}"
    id=$(submit "$f" "code/07_Analysis/figures/${f}.R" "${dep}")
    [[ "$f" == Fig5A_eod_decay ]] && fig5a="${id}"
    echo "figure     ${id}  ${f}"
  done
fi
