# Step 09: parasite identification (*Eustrongylides* sp.)

Assembles the mitochondrial minichromosomes and the nuclear rRNA locus of the endoparasitic nematode found in the
fish from Oxford Nanopore (ONT) reads, using *Dioctophyme renale* as the reference, and writes the GenBank
submission files (Supplementary Sections S1 and S2). The scripts run directly from the repository root, not through
SLURM; each prints its options with `-h`.

## Inputs

Public accessions for every input are in `input_data/09_Parasite_ID/SOURCES.tsv`.

- **ONT reads.** Four MinION runs, one per worm specimen (bc1–bc4), on SRA under BioProject PRJNA1427285. Basecalling
  and demultiplexing were done with standard ONT software and are not part of this repository. Download the four
  runs (SRA Toolkit), convert them to FASTA and concatenate them into one file; the published run used
  `input_data/09_Parasite_ID/input_reads/all_nanopore_reads.fa` (63,549 reads).
- ***D. renale* mitochondrial proteins** (`-p`). Amino-acid sequences of the protein-coding genes on the 11
  *D. renale* minichromosomes (Macchiaroli et al. 2025; GenBank PX715184–PX715194), one FASTA record per gene. Each
  record ID must contain the minichromosome number, `mtDNA_01` to `mtDNA_11` (ATP6, COX1, COX2, COX3, CYTB, NAD1,
  NAD2, NAD3 + NAD4L, NAD4, NAD5, NAD6), e.g. `>drenale_mtDNA_02 cox1`: reads are split into per-minichromosome pools
  by matching that string. The published run read this file from
  `output_data/09_Parasite_ID/dioctophyme_mt_PCG_amino_acid.fa`.
- **BOLD Nematoda** (`-b`, optional). The BOLD Systems public reference library (data package of 27 March 2026); the
  pipeline keeps the records whose description contains "Nematoda". Without `-b`, BOLD-based recruitment and the
  read-level COI check are skipped.
- **Eustrongylides COX1 references.** 20 GenBank records in flat-file format at
  `input_data/09_Parasite_ID/eustrongylides_cox1_refs.gb`, read by `align_cox1_locus.sh`:

  ```bash
  curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id=PP236454,PP887879,PP887880,PP887881,PP887882,PP887883,PP887884,PP887885,PP887886,PP887887,PV427044,PV427045,PV427046,PV427047,PV427048,PV427049,LC910770,LC910771,LC910772,LC910773" \
      > input_data/09_Parasite_ID/eustrongylides_cox1_refs.gb
  ```

- Downloaded by `parasite_assembly_pipeline.sh` on its first run (needs network access): the Clade I nematode
  mitochondrial proteins (19 RefSeq genomes, NCBI E-utilities) and the MITOS2 RefSeq89 Metazoa reference (Zenodo).

## Run order

The two submission scripts read the assembly output from `output_data/09_Parasite_ID/april06_full_run/`, the
output folder name of the published run, and `align_cox1_locus.sh` uses the last `*_run` folder there in name
order. Give the assembly pipeline that folder with `-o` (or point the later scripts at another folder with their
options).

```bash
run=output_data/09_Parasite_ID/april06_full_run

# 1. Recruit reads (DIAMOND, Barrnap, BOLD), assemble each minichromosome and the rRNA locus (Flye), polish (medaka),
#    validate the minichromosomes, annotate them (MITOS2) and BLAST the rRNA contig
bash code/09_Parasite_ID/parasite_assembly_pipeline.sh \
    -r input_data/09_Parasite_ID/input_reads/all_nanopore_reads.fa \
    -p output_data/09_Parasite_ID/dioctophyme_mt_PCG_amino_acid.fa \
    -b <BOLD public library FASTA> \
    -o ${run}

# 2. Split the rRNA contig into repeat units and extract 18S / ITS1 / 5.8S / ITS2 / 28S with ITSx
#    (contig_11 in the published assembly; Flye contig names can differ between runs)
bash code/09_Parasite_ID/parasite_rrna_annotation.sh \
    -i ${run}/assemblies/rRNA_locus/assembly.fasta -c contig_11 -o ${run}/rrna_annotation

# 3. Align the recruited reads and the 20 COX1 references to the COX1 minichromosome (mtDNA_02) and report
#    coverage over the 13 bp inter-exon region (defaults: contig_3, positions 2962-2974 of the published assembly)
bash code/09_Parasite_ID/align_cox1_locus.sh

# 4. GenBank files: ITS region (GenBank PZ255420) and COX1 (PZ259218)
bash code/09_Parasite_ID/prepare_genbank_submission.sh -o ${run}/genbank_submission

# 5. BankIt files for minichromosomes mtDNA_01-10 (Data File S4), written to output_data/09_Parasite_ID/bankit_submission/
bash code/09_Parasite_ID/prepare_bankit_submission.sh
```

mtDNA_11 (NAD6) does not assemble (too few reads); the pipeline documents its read evidence instead (STEP 6).

## Tools

| script | needs |
|---|---|
| `parasite_assembly_pipeline.sh` | DIAMOND (v2), Flye, Barrnap (0.9), minimap2, samtools, seqtk, BLAST+ (`blastn`), medaka (`-M none` skips it), MITOS2 (`runmitos.py`; skipped with a warning if absent), python3 + Biopython, curl |
| `parasite_rrna_annotation.sh` | samtools, python3, BLAST+, and a conda environment with Barrnap and ITSx (`-e`, default name `mitos2`) |
| `align_cox1_locus.sh` | minimap2, samtools, BLAST+, python3 + Biopython |
| `prepare_genbank_submission.sh`, `prepare_bankit_submission.sh` | python3 + Biopython; NCBI `table2asn` to validate the output (optional) |

BLAST searches of the rRNA regions run remotely at NCBI unless a local database is given with `-n`.
