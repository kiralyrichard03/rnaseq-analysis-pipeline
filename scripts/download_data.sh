#!/usr/bin/env bash
# Download GSE60450 (pasilla) paired-end FASTQ for 4 samples (2 control, 2 treatment).
# Source: Bioconductor pasilla / NCBI SRA
# Run inside WSL2 with conda env activated.

set -euo pipefail

RAW_DIR="data/raw"
mkdir -p "$RAW_DIR"

download_srr() {
  local srr="$1"
  local r1="${RAW_DIR}/${srr}_1.fastq.gz"
  local r2="${RAW_DIR}/${srr}_2.fastq.gz"

  if [[ -f "$r1" && -f "$r2" ]]; then
    echo "${srr} already downloaded, skipping."
    return 0
  fi

  local attempt=1
  local max_attempts=3
  while (( attempt <= max_attempts )); do
    echo "Downloading ${srr} (attempt ${attempt}/${max_attempts})..."

    # prefetch to local cache first (more reliable than streaming with -x)
    if prefetch --max-size 50G "$srr" \
      && fasterq-dump --split-files -O "$RAW_DIR" "$srr" -e 4 \
      && [[ -f "${RAW_DIR}/${srr}_1.fastq" && -f "${RAW_DIR}/${srr}_2.fastq" ]]; then
      gzip -f "${RAW_DIR}/${srr}_1.fastq" "${RAW_DIR}/${srr}_2.fastq"
      echo "${srr} done."
      return 0
    fi

    echo "Attempt ${attempt} failed for ${srr}. Waiting 60s before retry..."
    rm -f "${RAW_DIR}/${srr}"_1.fastq "${RAW_DIR}/${srr}"_2.fastq
    sleep 60
    ((attempt++))
  done

  echo "ERROR: failed to download ${srr} after ${max_attempts} attempts."
  return 1
}

# Requires sra-tools: conda install -c bioconda sra-tools
for srr in SRR1039512 SRR1039513 SRR1039508 SRR1039509; do
  download_srr "$srr"
done

# Map to samplesheet names (control = untreated, treatment = knockdown)
mv -f "${RAW_DIR}/SRR1039512_1.fastq.gz" "${RAW_DIR}/sample1_R1.fastq.gz"
mv -f "${RAW_DIR}/SRR1039512_2.fastq.gz" "${RAW_DIR}/sample1_R2.fastq.gz"
mv -f "${RAW_DIR}/SRR1039513_1.fastq.gz" "${RAW_DIR}/sample2_R1.fastq.gz"
mv -f "${RAW_DIR}/SRR1039513_2.fastq.gz" "${RAW_DIR}/sample2_R2.fastq.gz"
mv -f "${RAW_DIR}/SRR1039508_1.fastq.gz" "${RAW_DIR}/sample3_R1.fastq.gz"
mv -f "${RAW_DIR}/SRR1039508_2.fastq.gz" "${RAW_DIR}/sample3_R2.fastq.gz"
mv -f "${RAW_DIR}/SRR1039509_1.fastq.gz" "${RAW_DIR}/sample4_R1.fastq.gz"
mv -f "${RAW_DIR}/SRR1039509_2.fastq.gz" "${RAW_DIR}/sample4_R2.fastq.gz"

echo "FASTQ files ready in ${RAW_DIR}:"
ls -lh "${RAW_DIR}"/sample*_R*.fastq.gz
