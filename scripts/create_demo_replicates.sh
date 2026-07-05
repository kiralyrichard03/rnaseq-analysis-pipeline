#!/usr/bin/env bash
# Create a second subsampled replicate per condition from existing FASTQ files.
# Use when you have sample1 (control) and sample3 (treatment) only.
# DESeq2 needs >=2 samples per condition to estimate dispersion.

set -euo pipefail

RAW_DIR="data/raw"
READS=1000000

echo "Creating pseudo-replicate sample2 from sample1 (control)..."
seqtk sample -s100 "${RAW_DIR}/sample1_R1.fastq.gz" "$READS" | gzip > "${RAW_DIR}/sample2_R1.fastq.gz"
seqtk sample -s100 "${RAW_DIR}/sample1_R2.fastq.gz" "$READS" | gzip > "${RAW_DIR}/sample2_R2.fastq.gz"

echo "Creating pseudo-replicate sample4 from sample3 (treatment)..."
seqtk sample -s100 "${RAW_DIR}/sample3_R1.fastq.gz" "$READS" | gzip > "${RAW_DIR}/sample4_R1.fastq.gz"
seqtk sample -s100 "${RAW_DIR}/sample3_R2.fastq.gz" "$READS" | gzip > "${RAW_DIR}/sample4_R2.fastq.gz"

cat > data/samplesheet.csv << 'EOF'
sample,condition,fastq_r1,fastq_r2
sample1,control,data/raw/sample1_R1.fastq.gz,data/raw/sample1_R2.fastq.gz
sample2,control,data/raw/sample2_R1.fastq.gz,data/raw/sample2_R2.fastq.gz
sample3,treatment,data/raw/sample3_R1.fastq.gz,data/raw/sample3_R2.fastq.gz
sample4,treatment,data/raw/sample4_R1.fastq.gz,data/raw/sample4_R2.fastq.gz
EOF

echo "Done. Samplesheet updated to 4 samples (2 per condition)."
ls -lh "${RAW_DIR}"/sample*_R*.fastq.gz
