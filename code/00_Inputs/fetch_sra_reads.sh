#!/bin/bash
# fetch_sra_reads.sh — download the amplicon reads (BioProject PRJNA1427285) from SRA and save them under the
# CASAVA file names and run folders that step 01 imports (input_data/00_raw_data/<run>/<primerset>/).
#
# Run code/00_Inputs/make_input_sheets.R first: it writes input_data/00_raw_data/sra_download_plan.tsv
# (one row per SRA run: accession, R1 path, R2 path) from Data Files S2 and S3.
#
# Usage (from anywhere inside the repository):
#   bash code/00_Inputs/fetch_sra_reads.sh            # download every run not already present
#   bash code/00_Inputs/fetch_sra_reads.sh --dry-run  # print accession -> file mapping only
#
# Requires SRA Toolkit (prefetch, fasterq-dump) and gzip. Configure the toolkit to deliver original base
# qualities (not "SRA Lite" normalized qualities): DADA2 learns its error model from them.
# Extraction blanks were not deposited at SRA; pilot-run reads (input_data/00_raw_data/pilot_study/) are
# downloaded for completeness but were not processed.

set -euo pipefail

root="$(git rev-parse --show-toplevel)"
plan="${root}/input_data/00_raw_data/sra_download_plan.tsv"
dry_run=0
[[ "${1:-}" == "--dry-run" ]] && dry_run=1

if [[ ! -f "$plan" ]]; then
  echo "missing $plan: run 'Rscript code/00_Inputs/make_input_sheets.R' first" >&2
  exit 1
fi

tmp="${TMPDIR:-/tmp}/sra_fetch_$$"
mkdir -p "$tmp"
trap 'rm -rf "$tmp"' EXIT

n=0
tail -n +2 "$plan" | while IFS=$'\t' read -r acc r1 r2; do
  n=$((n + 1))
  if [[ $dry_run -eq 1 ]]; then
    printf '%s\t%s\t%s\n' "$acc" "$r1" "$r2"
    continue
  fi
  if [[ -s "${root}/${r1}" && -s "${root}/${r2}" ]]; then
    echo "[$n] $acc: present, skipped"
    continue
  fi
  echo "[$n] $acc -> $(basename "$r1")"
  mkdir -p "$(dirname "${root}/${r1}")"
  prefetch --output-directory "$tmp" "$acc" > /dev/null
  fasterq-dump --split-files --outdir "$tmp" "$tmp/$acc"
  gzip -c "$tmp/${acc}_1.fastq" > "${root}/${r1}"
  gzip -c "$tmp/${acc}_2.fastq" > "${root}/${r2}"
  rm -rf "$tmp/${acc}" "$tmp/${acc}_1.fastq" "$tmp/${acc}_2.fastq"
done
