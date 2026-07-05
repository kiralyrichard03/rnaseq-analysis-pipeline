#!/usr/bin/env bash
# Build STAR index for Drosophila melanogaster (GSE60450 / pasilla dataset).
# Run inside WSL2 with: conda activate rnaseq-pipeline

set -euo pipefail

REF_DIR="data/reference"
INDEX_DIR="${REF_DIR}/star_index"
mkdir -p "$REF_DIR" "$INDEX_DIR"

cd "$REF_DIR"

if [ ! -f genome.fa ]; then
  echo "Downloading Drosophila melanogaster genome (BDGP6.32)..."
  wget -O genome.fa.gz \
    "https://ftp.ensembl.org/pub/release-109/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.32.dna.toplevel.fa.gz"
  gunzip -c genome.fa.gz > genome.fa
fi

if [ ! -f annotation.gtf ]; then
  echo "Downloading GTF annotation..."
  wget -O annotation.gtf.gz \
    "https://ftp.ensembl.org/pub/release-109/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.32.109.gtf.gz"
  gunzip -c annotation.gtf.gz > annotation.gtf
fi

cd ../..

echo "Building STAR index (this may take 10-20 minutes)..."
STAR --runMode genomeGenerate \
  --genomeDir "$INDEX_DIR" \
  --genomeFastaFiles "${REF_DIR}/genome.fa" \
  --sjdbGTFfile "${REF_DIR}/annotation.gtf" \
  --sjdbOverhang 99 \
  --runThreadN 4

echo "STAR index ready at ${INDEX_DIR}"
