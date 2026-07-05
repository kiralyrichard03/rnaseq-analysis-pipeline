# DESeq2 differential expression analysis
# Snakemake script: featureCounts matrix + samplesheet -> DE results + DDS object

suppressPackageStartupMessages({
  library(DESeq2)
})

counts_file <- snakemake@input[["counts"]]
samplesheet_file <- snakemake@input[["samplesheet"]]
output_file <- snakemake@output[["results"]]
dds_file <- snakemake@output[["dds"]]

counts <- read.delim(counts_file, comment.char = "#", check.names = FALSE)
rownames(counts) <- counts$Geneid
count_matrix <- as.matrix(counts[, -(1:6)])

# featureCounts columns are BAM filenames; strip to sample IDs
clean_names <- basename(colnames(count_matrix))
clean_names <- sub("\\.sorted\\.bam$", "", clean_names)
clean_names <- sub("\\.bam$", "", clean_names)
colnames(count_matrix) <- clean_names

samplesheet <- read.csv(samplesheet_file, stringsAsFactors = FALSE)
samplesheet <- samplesheet[match(colnames(count_matrix), samplesheet$sample), ]
samplesheet$condition <- factor(samplesheet$condition)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = samplesheet,
  design = ~ condition
)

run_deseq <- function(dds) {
  tryCatch(
    {
      DESeq(dds)
    },
    error = function(e) {
      message(
        "Standard DESeq2 dispersion fit failed (common with subsampled demo data). ",
        "Falling back to gene-wise dispersion estimates."
      )
      dds <- estimateSizeFactors(dds)
      dds <- estimateDispersionsGeneEst(dds)
      dispersions(dds) <- mcols(dds)$dispGeneEst
      nbinomWaldTest(dds)
    }
  )
}

dds <- run_deseq(dds)
res <- results(dds, contrast = c("condition", "treatment", "control"))
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

write.csv(res_df, output_file, row.names = FALSE)
saveRDS(dds, dds_file)

cat("DESeq2 analysis complete.\n")
cat("Significant genes (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
