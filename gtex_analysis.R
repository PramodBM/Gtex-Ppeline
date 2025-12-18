#!/usr/bin/env Rscript
# =====================================================
# GTEx Gene Expression Analysis: Liver vs Brain
# Author: Pramod Mayigowda
# Date: 2025-11-07
# Description: 
#   Downloads GTEx v8 TPM data, filters low-expressed genes,
#   performs differential expression (limma-voom) between Liver 
#   and Brain (Frontal Cortex BA9), and generates volcano plot + heatmap.
#
# Usage:
#   1. Save this file as `gtex_analysis.R`
#   2. Open terminal and run:
#        Rscript gtex_analysis.R
#   3. Output: CSV of DE genes, volcano.png, heatmap.png
#
# Requirements:
#   - R (>= 4.0)
#   - Internet connection
#   - Packages installed automatically on first run
# =====================================================

# -------------------------------
# 1. Install required packages (run once)
# -------------------------------
pkgs <- c("recount3", "SummarizedExperiment", "limma", "edgeR", 
          "ggplot2", "pheatmap", "dplyr", "tibble")
installed <- pkgs %in% rownames(installed.packages())
if (any(!installed)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install(pkgs[!installed], dependencies = TRUE)
}

# Load libraries
suppressPackageStartupMessages({
  library(recount3)
  library(SummarizedExperiment)
  library(limma)
  library(edgeR)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(tibble)
})

cat("=== GTEx Analysis Started ===\n")
cat("Author: [Your Full Name]\n\n")

# -------------------------------
# 2. Download GTEx v8 data via recount3
# -------------------------------
cat("Downloading GTEx v8 gene expression (TPM)...\n")
gtex_rse <- recount3::create_rse_manual(
  project = "GTEx",
  version = "v8",
  type = "gene",
  recount3_url = "http://duffel.rail.bio/recount3"
)

# Extract TPM matrix and metadata
expr_tpm <- assay(gtex_rse, "TPM")
metadata <- colData(gtex_rse) %>% as.data.frame()

# -------------------------------
# 3. Preprocess: Filter low-expressed genes
# -------------------------------
keep_genes <- rowSums(expr_tpm > 1) >= 0.1 * ncol(expr_tpm)
expr_filt <- expr_tpm[keep_genes, ]
cat(sprintf("Filtered to %d genes with TPM > 1 in >=10%% samples\n", nrow(expr_filt)))

# Add gene symbols
gene_info <- rowData(gtex_rse)[keep_genes, ]
gene_symbols <- make.names(gene_info$gene_name, unique = TRUE)
rownames(expr_filt) <- gene_symbols

# -------------------------------
# 4. Subset: Liver vs Brain (Frontal Cortex BA9)
# -------------------------------
liver_idx <- which(metadata$smtissue == "Liver")
brain_idx <- which(metadata$smtissue == "Brain - Frontal Cortex (BA9)")

if (length(liver_idx) == 0 || length(brain_idx) == 0) {
  stop("Error: Not enough samples in Liver or Brain. Check tissue names.")
}

samples_use <- c(liver_idx, brain_idx)
expr_sub <- expr_filt[, samples_use]
meta_sub <- metadata[samples_use, ]

meta_sub$tissue_group <- ifelse(meta_sub$smtissue == "Liver", "Liver", "Brain")

# -------------------------------
# 5. Differential Expression (limma-voom)
# -------------------------------
cat("Running differential expression (limma-voom)...\n")
dge <- DGEList(counts = 2^expr_sub - 1)  # Approximate counts from TPM
dge <- calcNormFactors(dge, method = "TMM")

design <- model.matrix(~ 0 + tissue_group, data = meta_sub)
colnames(design) <- c("Brain", "Liver")

v <- voom(dge, design = design)
fit <- lmFit(v, design)
contrast.matrix <- makeContrasts(Liver_vs_Brain = Liver - Brain, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2, trend = TRUE)

de_results <- topTable(fit2, number = Inf, adjust.method = "BH") %>%
  tibble::rownames_to_column("gene") %>%
  mutate(
    significant = adj.P.Val < 0.05 & abs(logFC) > 1
  )

cat(sprintf("Found %d DE genes (FDR<0.05, |logFC|>1)\n", sum(de_results$significant)))

# -------------------------------
# 6. Save results
# -------------------------------
output_file <- "GTEx_Liver_vs_Brain_DE.csv"
write.csv(de_results, output_file, row.names = FALSE)
cat(sprintf("DE results saved to: %s\n", output_file))

# -------------------------------
# 7. Visualization: Volcano Plot
# -------------------------------
volcano_plot <- ggplot(de_results, aes(x = logFC, y = -log10(P.Value))) +
  geom_point(aes(color = significant), size = 1.2, alpha = 0.8) +
  scale_color_manual(values = c("gray70", "#e74c3c")) +
  theme_minimal(base_size = 12) +
  labs(
    title = "GTEx: Liver vs Brain (BA9) - Differential Expression",
    subtitle = paste("Author:", "[Your Full Name]"),
    x = "log2 Fold Change (Liver / Brain)",
    y = "-log10 P-value",
    caption = "FDR < 0.05 & |logFC| > 1"
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "blue") +
  theme(legend.position = "none")

volcano_file <- "volcano_liver_vs_brain.png"
ggsave(volcano_file, volcano_plot, width = 8, height = 6, dpi = 300)
cat(sprintf("Volcano plot saved to: %s\n", volcano_file))

# -------------------------------
# 8. Heatmap of top 50 DE genes
# -------------------------------
top50 <- de_results %>%
  arrange(P.Value) %>%
  head(50)

expr_heatmap <- expr_sub[top50$gene, ]
annotation_col <- data.frame(
  Tissue = meta_sub$tissue_group,
  row.names = colnames(expr_heatmap)
)

heatmap_file <- "heatmap_top50.png"
pheatmap(
  expr_heatmap,
  scale = "row",
  clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  show_colnames = FALSE,
  annotation_col = annotation_col,
  main = "Top 50 DE Genes: Liver vs Brain",
  fontsize_row = 6,
  filename = heatmap_file,
  width = 10,
  height = 8
)
cat(sprintf("Heatmap saved to: %s\n", heatmap_file))

cat("\n=== Analysis Complete ===\n")
cat("Outputs:\n")
cat(sprintf("  - %s\n", output_file))
cat(sprintf("  - %s\n", volcano_file))
cat(sprintf("  - %s\n", heatmap_file))