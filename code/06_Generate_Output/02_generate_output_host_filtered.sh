#!/bin/bash
#
# Group libraries by fish, then filter host (Chordata) sequences BEFORE rarefaction.
# This corrects for differential host DNA amplification between waveform types.
# Step 07 reads the non-rarefied host-filtered table (*_NO_HOST.qza) and rarefies it in R;
# the rarefied table and plots written here (steps 5-7) are for inspection.
#

root="$(git rev-parse --show-toplevel)"
source ${root}/"config.env"
mkdir -p ${root}/output_data/slurm_logs/

for primer in "${primers[@]}"; do
    echo "========================================"
    echo "Processing: $primer"
    echo "========================================"

    sample_to_fish=${root}/input_data/metadata/${primer}_sample_to_fish.tsv
    fish_metadata=${root}/input_data/metadata/fish_id_metadata.tsv
    output_dir=${root}/output_data/06_Generate_Output
    
    # --- STEP 1: Summarize UNFILTERED table (for comparison) ---
    echo "Step 1: Summarizing unfiltered table..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table summarize \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd.qza \
        --o-visualization ${output_dir}/${primer}_all_p985_table_filtd.qzv \
        --m-sample-metadata-file ${sample_to_fish}

    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table tabulate-seqs \
        --i-data ${output_dir}/${primer}_all_p985_seqs_Filtd.qza \
        --o-visualization ${output_dir}/${primer}_all_p985_seqs_Filtd.qzv

    # --- STEP 1b: Group samples by fish_id ---
    echo "Step 1b: Grouping samples by fish_id..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table group \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd.qza \
        --p-axis 'sample' \
        --m-metadata-file ${sample_to_fish} \
        --m-metadata-column fish_id \
        --p-mode sum \
        --o-grouped-table ${output_dir}/${primer}_all_p985_table_filtd_grouped.qza

    # Summarize grouped table
    echo "Step 1c: Summarizing grouped table..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table summarize \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_grouped.qza \
        --o-visualization ${output_dir}/${primer}_all_p985_table_filtd_grouped.qzv \
        --m-sample-metadata-file ${fish_metadata}
    
    # --- STEP 2: Filter out host (Chordata) sequences ---
    echo "Step 2: Filtering host (Chordata) sequences from grouped table..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime taxa filter-table \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_grouped.qza \
        --i-taxonomy ${output_dir}/${primer}_all_p985_taxa_filtd_ALL.qza \
        --p-exclude "Chordata,Vertebrata,Actinopterygii,Craniata" \
        --p-mode "contains" \
        --o-filtered-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qza
    
    # --- STEP 3: Summarize HOST-FILTERED table ---
    echo "Step 3: Summarizing host-filtered table..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table summarize \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qza \
        --o-visualization ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qzv \
        --m-sample-metadata-file ${fish_metadata}
    
    # --- STEP 4: Taxa barplot (prey only, unrarefied) ---
    echo "Step 4: Generating taxa barplot (prey only, unrarefied)..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime taxa barplot \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qza \
        --i-taxonomy ${output_dir}/${primer}_all_p985_taxa_filtd_ALL.qza \
        --m-metadata-file ${fish_metadata} \
        --o-visualization ${output_dir}/${primer}_taxa_bar_plots_NO_HOST_no_rarefy.qzv
    
    # --- STEP 5: Rarefaction curves (prey only) ---
    # Depth range chosen from the prey-only read counts in the _NO_HOST.qzv summary
    echo "Step 5: Generating rarefaction curves (prey only)..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime diversity alpha-rarefaction \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qza \
        --p-min-depth 500 \
        --p-max-depth 8000 \
        --p-metrics shannon observed_features \
        --o-visualization ${output_dir}/${primer}_all_p985_rarefactionCurve_NO_HOST.qzv
    
    # --- STEP 6: Rarefy prey-only table ---
    # Sampling depth 3000 prey reads per fish, the depth step 07 also uses
    echo "Step 6: Rarefying prey-only table..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime feature-table rarefy \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.qza \
        --p-sampling-depth 3000 \
        --o-rarefied-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.rarefied.qza
    
    # --- STEP 7: Taxa barplot (prey only, rarefied) ---
    echo "Step 7: Generating taxa barplot (prey only, rarefied)..."
    singularity exec --bind $SCRATCH/tmp:/home/qiime2/q2cli $qiime_image qiime taxa barplot \
        --i-table ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.rarefied.qza \
        --i-taxonomy ${output_dir}/${primer}_all_p985_taxa_filtd_ALL.qza \
        --m-metadata-file ${fish_metadata} \
        --o-visualization ${output_dir}/${primer}_all_p985_table_filtd_NO_HOST.rarefied.qzv
    
    echo "Completed: $primer"
    echo ""
done