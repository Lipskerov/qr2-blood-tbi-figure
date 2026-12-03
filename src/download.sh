#!/usr/bin/env bash
# Fetch the seven public deposits. Usage: bash src/download.sh ./raw
# Checksums for every file are in data/README.md.
set -euo pipefail
RAW="${1:?usage: bash src/download.sh <target-dir>}"
mkdir -p "$RAW"
g() { # g <GSE> <suppl-file...>
  local acc=$1; shift
  mkdir -p "$RAW/$acc"
  curl -fsSL -o "$RAW/$acc/${acc}_series_matrix.txt.gz" \
    "https://ftp.ncbi.nlm.nih.gov/geo/series/${acc:0:${#acc}-3}nnn/$acc/matrix/${acc}_series_matrix.txt.gz"
  for f in "$@"; do
    curl -fsSL -o "$RAW/$acc/$f" \
      "https://ftp.ncbi.nlm.nih.gov/geo/series/${acc:0:${#acc}-3}nnn/$acc/suppl/$f"
  done
}
g GSE69063  GSE69063_Normalized_data_with_annotation.txt.gz
g GSE223245
g GSE193952 GSE193952_RAW.tar
g GSE319802 GSE319802_counts.csv.gz
g GSE171718 GSE171718_Raw_gene_counts_matrix.txt.gz

# GSE223245 platform table (GPL33038)
curl -fsSL -o "$RAW/GSE223245/GPL33038_full.txt" \
  "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL33nnn/GPL33038/suppl/GPL33038_full.txt"

# Pediatric severe TBI, figshare 28303880 (CC BY 4.0)
mkdir -p "$RAW/figshare28303880_pedsTBI"
curl -fsSL -o "$RAW/figshare28303880_pedsTBI/d.xlsx" \
  "https://ndownloader.figshare.com/files/52002665"
echo "NOTE: t2g.tsv is a GENCODE v45 transcript-to-gene map; build it from the GENCODE v45"
echo "      annotation, or supply your own with columns: transcript, gene_id, symbol."

# SWAT plasma proteomics, Zenodo 10.5281/zenodo.14757173
mkdir -p "$RAW/Zenodo14757173_SWAT"
curl -fsSL -o "$RAW/Zenodo14757173_SWAT/SWAT_proteomics_study.csv" \
  "https://zenodo.org/records/14757173/files/SWAT_proteomics_study.csv?download=1"

echo "done -> $RAW"
