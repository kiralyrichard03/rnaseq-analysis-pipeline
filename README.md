# RNA-seq Analysis Pipeline

End-to-end RNA-seq workflow: **FastQC** → **STAR** → **featureCounts** → **DESeq2** → **PCA + volcano** plots.

## Biological question

Which genes are differentially expressed between treatment and control conditions in an RNA-seq experiment?

## Tools

| Step | Tool |
|------|------|
| QC | FastQC |
| Alignment | STAR |
| Quantification | featureCounts (Subread) |
| Differential expression | DESeq2 (R) |
| Visualization | ggplot2 |

## Installation

```bash
git clone https://github.com/kiralyrichard03/rnaseq-analysis-pipeline.git
cd rnaseq-analysis-pipeline
conda env create -f environment.yml
conda activate rnaseq-pipeline
```

## Prerequisites

- **Linux or WSL2**
- Conda / Mamba
- 8+ GB RAM (16 GB recommended for STAR indexing)
- ~5 GB disk for demo FASTQ + reference

**Tip:** Copy the project to `~/rnaseq-analysis-pipeline` in WSL2. Avoid running Snakemake on `/mnt/c/OneDrive` paths.

## Example dataset

**GSE60450** (pasilla RNAi knockdown in *Drosophila melanogaster*) — [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450)

| Sample | Condition | SRA accession |
|--------|-----------|---------------|
| sample1 | control (untreated) | SRR1039512 |
| sample2 | control (untreated) | SRR1039513 |
| sample3 | treatment (knockdown) | SRR1039508 |
| sample4 | treatment (knockdown) | SRR1039509 |

### 1. Download FASTQ

```bash
conda activate rnaseq-pipeline
bash scripts/download_data.sh
```

Downloads 4 paired-end samples via `fasterq-dump` (~1–2 GB total).

### 2. Build STAR index (Drosophila BDGP6.32)

```bash
bash scripts/build_star_index.sh
```

Takes ~10–20 minutes. Creates `data/reference/star_index/`.

### 3. Run pipeline

From the **project root**:

```bash
snakemake -s workflow/Snakefile \
  --configfile config/config.yaml \
  -c 4
```

### 4. Expected outputs

```
results/fastqc/          FastQC HTML reports
results/star/            Sorted BAM per sample
results/counts/          gene_counts.txt
results/deseq2/          deseq2_results.csv, dds.rds, pca_plot.png, volcano_plot.png
```

### Minimal demo (subsampled, faster)

For a quicker portfolio run without downloading all 4 full SRA libraries:

```bash
# Subsample 1M read pairs per file after downloading SRR1039512 and SRR1039508
seqtk sample -s42 data/raw/SRR1039512_1.fastq.gz 1000000 | gzip > data/raw/sample1_R1.fastq.gz
seqtk sample -s42 data/raw/SRR1039512_2.fastq.gz 1000000 | gzip > data/raw/sample1_R2.fastq.gz
seqtk sample -s42 data/raw/SRR1039508_1.fastq.gz 1000000 | gzip > data/raw/sample3_R1.fastq.gz
seqtk sample -s42 data/raw/SRR1039508_2.fastq.gz 1000000 | gzip > data/raw/sample3_R2.fastq.gz

# Create pseudo-replicates so DESeq2 can estimate dispersion (2 per condition)
bash scripts/create_demo_replicates.sh
```

## Example run (GSE60450 subsampled demo)

Validated on WSL2 Ubuntu with subsampled pasilla FASTQ (1M read pairs per sample, 4 samples total) and *Drosophila* BDGP6.32 reference:

| Metric | Result |
|--------|--------|
| Samples | 4 (2 control, 2 treatment) |
| Reference | Ensembl BDGP6.32 |
| Significant genes (padj < 0.05) | 20 |
| Outputs | `deseq2_results.csv`, `pca_plot.png`, `volcano_plot.png` |

Pipeline steps completed: FastQC → STAR alignment → featureCounts → DESeq2 → PCA/volcano plots.

**Note:** Subsampled pseudo-replicates are used for a fast portfolio demo. For publication-quality DE analysis, use full FASTQ files and independent biological replicates.

## Workflow

```
Raw FASTQ -> FastQC -> STAR -> sorted BAM -> featureCounts -> DESeq2 -> PCA + volcano plots
```

## Input / output

| Input | Output |
|-------|--------|
| Paired-end FASTQ files | FastQC HTML reports |
| STAR genome index + GTF | Sorted BAM per sample |
| BAM files | Gene count matrix |
| Count matrix + samplesheet | DESeq2 results CSV, PCA PNG, volcano PNG |

## Run tests

```bash
# Verify tools are installed
fastqc --version
STAR --version
featureCounts -v
Rscript -e 'library(DESeq2); packageVersion("DESeq2")'
```

## Project structure

```
config/config.yaml         Pipeline parameters
data/samplesheet.csv       Sample metadata (4 demo samples)
scripts/download_data.sh        Download GSE60450 FASTQ from SRA
scripts/build_star_index.sh     Build Drosophila STAR index
scripts/create_demo_replicates.sh  Build 2nd subsampled replicate per condition
workflow/Snakefile         Snakemake workflow
workflow/scripts/          DESeq2 and plotting R scripts
results/                   Generated outputs (gitignored)
```

## Limitations

Educational/portfolio pipeline. Subsampled demo uses pseudo-replicates for DESeq2; results are illustrative, not publication-grade. For production, use full FASTQ files, independent biological replicates, and follow nf-core/rnaseq best practices.

## License

MIT
