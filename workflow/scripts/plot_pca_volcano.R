# PCA and volcano plots from DESeq2 results
# Snakemake script — robust fallbacks for subsampled demo data

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

results_file <- snakemake@input[["results"]]
dds_file <- snakemake@input[["dds"]]
pca_output <- snakemake@output[["pca"]]
volcano_output <- snakemake@output[["volcano"]]

padj_threshold <- 0.05
lfc_threshold <- 1.0

res <- read.csv(results_file)
res$significant <- ifelse(
  !is.na(res$padj) & res$padj < padj_threshold & abs(res$log2FoldChange) > lfc_threshold,
  "significant",
  "not significant"
)

plot_res <- res[!is.na(res$padj) & !is.na(res$log2FoldChange), , drop = FALSE]
if (nrow(plot_res) == 0) {
  stop("No valid rows for volcano plot (all padj or log2FoldChange are NA).")
}

plot_res$neg_log10_padj <- -log10(pmax(plot_res$padj, .Machine$double.xmin))

volcano_plot <- ggplot(plot_res, aes(x = log2FoldChange, y = neg_log10_padj, color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(
    values = c("not significant" = "grey70", "significant" = "firebrick"),
    drop = FALSE
  ) +
  theme_minimal() +
  labs(
    title = "Volcano plot",
    x = "log2 fold change",
    y = "-log10 adjusted p-value"
  )

ggsave(volcano_output, volcano_plot, width = 8, height = 6, dpi = 150)

manual_pca_plot <- function(dds) {
  counts <- assay(normTransform(dds))
  gene_vars <- apply(counts, 1, var)
  top_n <- min(500, nrow(counts))
  top_genes <- order(gene_vars, decreasing = TRUE)[seq_len(top_n)]
  mat <- log2(counts[top_genes, , drop = FALSE] + 1)
  pca <- prcomp(t(mat), scale. = TRUE)
  pca_df <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    condition = as.character(colData(dds)$condition)
  )
  ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
    geom_point(size = 3) +
    theme_minimal() +
    ggtitle("PCA plot")
}

dds <- readRDS(dds_file)

pca_plot <- tryCatch(
  {
    rld <- rlog(dds, blind = TRUE)
    plotPCA(rld, intgroup = "condition") +
      ggtitle("PCA plot (rlog)") +
      theme_minimal()
  },
  error = function(e) {
    message("plotPCA failed: ", conditionMessage(e))
    message("Using manual PCA fallback.")
    manual_pca_plot(dds)
  }
)

ggsave(pca_output, pca_plot, width = 8, height = 6, dpi = 150)

cat("Plots written to", pca_output, "and", volcano_output, "\n")
