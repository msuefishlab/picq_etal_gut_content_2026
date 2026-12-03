# Step 04: reference database and naive Bayes classifier

Builds the COI reference database used by step 05 and trains the QIIME 2 naive Bayes classifier on it:

1. COInr, filtered to Metazoa sequences identified to at least family;
2. local COI barcodes from macroinvertebrates collected at the study sites, formatted with mkCOInr;
3. both pooled, dereplicated, trimmed to the amplicon region, and exported in QIIME 2 format;
4. `01_run_classifier_training.sh` submits `train.sb`, which imports the database and fits the classifier.

Steps 1–3 are the commands below, run from the repository root in order (mkCOInr runs in `images/mkcoinr.sif`;
see `images/README.md`). Every output goes to `output_data/04_Reference_Database/`. Step 05 reads three of them:
`COInr_Metazoa_and_Schmidt_LerayTrimmed.qiime_trainseq.seqs.qza` and `COInr_Metazoa_and_Schmidt_LerayTrimmed.qiime_taxon.qza`
(VSEARCH), and `COInr_Metazoa_and_Schmidt_LerayTrimmed.qiime_trainseq.classifier.qza` (naive Bayes).

## Inputs

| input | what | source |
|---|---|---|
| `input_data/04_Reference_Database/COInr.tsv`, `COInr.taxonomy.tsv` | COInr release 2022-05-06 (Meglécz 2022, 2023) | Zenodo, doi:10.5281/zenodo.6555985; sizes and md5 sums in `input_data/04_Reference_Database/SOURCES.tsv` |
| `input_data/04_Reference_Database/taxa_whitelist4mkCOInr.txt` | taxon list for `select_taxa.pl`: Metazoa, NCBI taxid 33208 | created below |
| `input_data/04_Reference_Database/schmidt_barcodes/Sequence_Files/` | local consensus COI barcodes from four nanopore barcoding runs (`GabonRun1`–`4`), 429 sequences | 410 on GenBank, PZ248292–PZ248701. Not public: the other 19; available from the authors on request |
| `$taxref` (`schmidt_barcodes/`) | vial-to-taxon table for the local barcodes (columns `Vial #`, kingdom, phylum, class, order, family, genus, species) | Not public; available from the authors on request |
| `output_data/04_Reference_Database/custom_lineages_verified.tsv` | the local barcodes' lineages after the homonymy check (step 2) | Not public; available from the authors on request |

## 1. COInr, filtered to Metazoa

```bash
source config.env
cd ${root}/input_data/04_Reference_Database
wget -O COInr_2022_05_06.tar.gz "https://zenodo.org/records/6555985/files/COInr_2022_05_06.tar.gz?download=1"
md5sum COInr_2022_05_06.tar.gz            # c6784fdcd6cf3c8b48838f346521d1a8
tar -zxvf COInr_2022_05_06.tar.gz
mv COInr_2022_05_06/COInr.tsv COInr.tsv
mv COInr_2022_05_06/taxonomy.tsv COInr.taxonomy.tsv
rm -rf COInr_2022_05_06
printf 'taxon_name\ttaxID\nMetazoa\t33208\n' > taxa_whitelist4mkCOInr.txt
cd ${root}

export input_data=${root}/input_data/04_Reference_Database/
export output_data=${root}/output_data/04_Reference_Database/
mkdir -p ${output_data}

singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/select_taxa.pl -taxon_list ${input_data}/taxa_whitelist4mkCOInr.txt -tsv ${input_data}/COInr.tsv -taxonomy ${input_data}/COInr.taxonomy.tsv -outdir ${output_data} -out COInr.taxfilt.tsv -min_taxlevel family
```

## 2. Local barcodes

Runs 1, 3 and 4 contribute their QC-passed barcodes (`*predgood_barcodes.fa`). Run 2 contributes all 175 of its
consensus barcodes (104 passed QC), so the merged file holds 429 sequences.

```bash
source config.env

export input_data=${root}/input_data/04_Reference_Database/schmidt_barcodes/Sequence_Files/
export output_data=${root}/output_data/04_Reference_Database/
export taxref=<vial-to-taxon table>      # not public, see Inputs

# Run 2: multi-line FASTA to single-line
awk '{gsub(/\r/,"");}
     /^>/{if(seq) print seq; print; seq=""; next}
     {seq = seq $0}
     END{print seq}' ${input_data}/GabonRun2_consensus_all_step1.fas > ${input_data}/GabonRun2_consensus_all_step1.fa

# Run 2: append "_2" to the name of any duplicate header
awk '{
	gsub(/\r/,"")
}
/^>/{
	split($0, a, ";")
	key = a[1]
	if (seen[key]++){
		newheader = a[1] "_2"
		for(i=2; i<=length(a); i++){
			newheader = newheader ";" a[i]
		}
		print newheader
	} else {
		print $0
	}
	next
}
{ print }' "${input_data}/GabonRun2_consensus_all_step1.fa" > "${input_data}/GabonRun2_consensus_all_step1.duprename.fa"

# Merge the four runs and check the count (429)
cat ${input_data}/*predgood_barcodes.fa ${input_data}/GabonRun2_consensus_all_step1.duprename.fa > ${input_data}/allschmidt429.fasta
grep ">" ${input_data}/allschmidt429.fasta | wc -l

# Correct a vial-number transcription error in the headers (vial 3212 is vial 3612)
sed -i 's/3212/3612/g' ${input_data}/allschmidt429.fasta

# FASTA + vial-to-taxon table -> mkCOInr custom TSV (sequence ID, taxon, sequence)
bash ${root}/code/04_Reference_Database/create_input_for_custom_db.sh ${taxref} ${input_data}/allschmidt429.fasta ${output_data}/allschmidt429.tsv

# Format the custom sequences against the COInr taxonomy
export input_data=${root}/input_data/04_Reference_Database/
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/format_custom.pl -custom ${output_data}/allschmidt429.tsv -taxonomy ${input_data}/COInr.taxonomy.tsv -outdir ${output_data}
```

`format_custom.pl` writes `custom_lineages.tsv` and flags lineages whose taxon name matches more than one COInr
taxon (`homonymy` = 1). These rows were checked by hand: where a flagged row had lower phylogenetic resolution than
the alternative for the same taxon it was removed, and the `homonymy` column was then deleted. The result was saved
as `custom_lineages_verified.tsv` (not public; see Inputs).

```bash
# Add taxIDs to the custom sequences, then dereplicate them
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/add_taxids.pl -lineages ${output_data}/custom_lineages_verified.tsv -sequences ${output_data}/custom_sequences.tsv -taxonomy ${input_data}/COInr.taxonomy.tsv -outdir ${output_data}
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/dereplicate.pl -tsv ${output_data}/sequences_with_taxIDs.tsv -outdir ${output_data} -out custom_dereplicated_sequences.tsv
```

## 3. Pool, trim to the amplicon region, export for QIIME 2

```bash
# Pool the local barcodes with COInr (Metazoa) and dereplicate
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/pool_and_dereplicate.pl -tsv1 ${output_data}/COInr.taxfilt.tsv -tsv2 ${output_data}/custom_dereplicated_sequences.tsv -outdir ${output_data} -out COInr_custom.tsv

# Restrict to the Leray region
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/select_region.pl -tsv ${output_data}/COInr_custom.tsv -outdir ${output_data} -e_pcr 1 -fw GCHCCHGAYATRGCHTTYCC -rv TCDGGRTGNCCRAARAAYCA -trim_error 0.3 -min_amplicon_length 280 -max_amplicon_length 345 -min_overlap 20 -tcov 0.9 -identity 0.7

# QIIME 2 format (writes COInr_Metazoa_and_Schmidt_LerayTrimmed.qiime_trainseq.fasta and .qiime_taxon.txt)
singularity exec ${mkcoinr_image} perl ${mkcoinr_path}/format_db.pl -tsv ${output_data}/trimmed.tsv -taxonomy ${output_data}/taxonomy_updated.tsv -outfmt qiime -outdir ${output_data} -out COInr_Metazoa_and_Schmidt_LerayTrimmed.qiime
```

## 4. Train the classifier

```bash
bash code/04_Reference_Database/01_run_classifier_training.sh
```

This submits `train.sb` (SLURM; 500 GB memory, up to 48 h), which imports the FASTA and taxonomy as QIIME 2
artifacts and fits `feature-classifier fit-classifier-naive-bayes`.
