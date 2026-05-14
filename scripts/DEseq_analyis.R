# ═══════════════════════════════════════════════════════════════════════════════
# COMPLETE DESeq2 ANALYSIS SCRIPT - FAST VERSION - NO ERRORS
# Run this ENTIRE script from top to bottom - NO STOPPING
# ═══════════════════════════════════════════════════════════════════════════════

# STEP 1: Load all required libraries
library(DESeq2)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)

print("All libraries loaded successfully")

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 2: SET YOUR WORKING DIRECTORY
# ═══════════════════════════════════════════════════════════════════════════════

setwd("C:/Users/talha/Desktop/rna-seq-analysis")
print(paste("Working directory:", getwd()))

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 3: LOAD DATA
# ═══════════════════════════════════════════════════════════════════════════════

print("Loading data...")

counts_file <- "data/processed/brca_counts.csv"
meta_file   <- "data/metadata/brca_metadata.csv"

counts_df <- read.csv(counts_file, row.names = 1, check.names = FALSE)
counts_matrix <- as.matrix(counts_df)

metadata <- read.csv(meta_file, row.names = 1, check.names = FALSE)

print(paste("Counts matrix:", nrow(counts_matrix), "genes x", ncol(counts_matrix), "samples"))
print(paste("Metadata:", nrow(metadata), "samples"))

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 4: MATCH SAMPLE NAMES
# ═══════════════════════════════════════════════════════════════════════════════

print("Matching sample names...")

counts_samples <- colnames(counts_matrix)
meta_samples <- rownames(metadata)
common_samples <- intersect(counts_samples, meta_samples)

counts_matrix <- counts_matrix[, common_samples]
metadata <- metadata[common_samples, , drop = FALSE]
metadata <- metadata[colnames(counts_matrix), , drop = FALSE]

print(paste("Common samples found:", length(common_samples)))
print("Sample names matched successfully")

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 5: CREATE DESeq2 OBJECT
# ═══════════════════════════════════════════════════════════════════════════════

print("Creating DESeq2 object...")

metadata$condition <- factor(metadata$condition, levels = c("normal", "tumor"))

dds <- DESeqDataSetFromMatrix(
  countData = counts_matrix,
  colData = metadata,
  design = ~ condition
)

print(paste("Dimensions:", nrow(dds), "genes x", ncol(dds), "samples"))
print(table(metadata$condition))

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 6: PRE-FILTER LOW-COUNT GENES
# ═══════════════════════════════════════════════════════════════════════════════

print("Pre-filtering low-count genes...")

keep <- rowSums(counts(dds) >= 10) >= 10
genes_before <- nrow(dds)
dds <- dds[keep, ]
genes_after <- nrow(dds)
genes_removed <- genes_before - genes_after

print(paste("Genes after filtering:", genes_after))
print(paste("Removed:", genes_removed, "lowly expressed genes"))

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7: RUN DESeq2 ANALYSIS
# ═══════════════════════════════════════════════════════════════════════════════

print("Running DESeq2 pipeline (this takes 3-5 minutes)...")

dds <- DESeq(dds)

print("DESeq2 analysis complete")

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 8: EXTRACT RESULTS
# ═══════════════════════════════════════════════════════════════════════════════

print("Extracting results...")

res <- results(dds, contrast = c("condition", "tumor", "normal"))
res_ordered <- res[order(res$padj, na.last = NA), ]
res_df <- as.data.frame(res_ordered)
res_df$gene <- rownames(res_ordered)

total_sig <- sum(res_df$padj < 0.05, na.rm = TRUE)

print(paste("Total genes tested:", nrow(res_df)))
print(paste("Significant genes (padj < 0.05):", total_sig))

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 9: SAVE RESULTS TO CSV
# ═══════════════════════════════════════════════════════════════════════════════

print("Saving CSV results...")

results_dir <- "results"
dir.create(results_dir, showWarnings = FALSE)

write.csv(res_df, file.path(results_dir, "deseq2_all_genes.csv"), row.names = FALSE)

sig_genes <- res_df %>% filter(padj < 0.05)
write.csv(sig_genes, file.path(results_dir, "deseq2_significant_genes.csv"), row.names = FALSE)

top_up <- res_df %>% filter(log2FoldChange > 0) %>% head(20)
write.csv(top_up, file.path(results_dir, "deseq2_top20_upregulated.csv"), row.names = FALSE)

top_down <- res_df %>% filter(log2FoldChange < 0) %>% head(20)
write.csv(top_down, file.path(results_dir, "deseq2_top20_downregulated.csv"), row.names = FALSE)

print("CSV files saved successfully")

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 10: CREATE VISUALIZATIONS
# ═══════════════════════════════════════════════════════════════════════════════

print("Generating visualizations (this takes 5-10 minutes)...")

plot_dir <- file.path(results_dir, "plots")
dir.create(plot_dir, showWarnings = FALSE)

# MA Plot
print("Creating MA plot...")
png(file.path(plot_dir, "01_ma_plot.png"), width = 800, height = 600, res = 100)
plotMA(res, ylim = c(-5, 5), main = "MA Plot: BRCA Tumor vs Normal")
dev.off()
print("MA plot saved")

# Volcano Plot
print("Creating volcano plot...")
png(file.path(plot_dir, "02_volcano_plot.png"), width = 1000, height = 800, res = 100)
suppressWarnings({
  EnhancedVolcano(res,
                  lab = rownames(res),
                  x = 'log2FoldChange',
                  y = 'padj',
                  title = 'BRCA: Tumor vs Normal',
                  subtitle = '',
                  pCutoff = 0.05,
                  FCcutoff = 1,
                  pointSize = 2,
                  labSize = 3)
})
dev.off()
print("Volcano plot saved")

# VST Transformation (FAST)
print("Performing VST transformation...")
vsd <- vst(dds, blind = TRUE)
print("VST transformation complete")

# Heatmap
print("Creating heatmap...")
top_genes <- sig_genes %>% arrange(padj) %>% head(50) %>% pull(gene)

if (length(top_genes) > 0) {
  counts_heatmap <- assay(vsd)[top_genes, ]
  
  png(file.path(plot_dir, "03_heatmap_top50_de_genes.png"), width = 1000, height = 1200, res = 100)
  pheatmap(counts_heatmap,
           annotation_col = metadata,
           main = "Top 50 Differentially Expressed Genes",
           scale = "row",
           clustering_distance_cols = "correlation",
           fontsize = 10)
  dev.off()
  print("Heatmap saved")
}

# PCA Plot
print("Creating PCA plot...")
png(file.path(plot_dir, "04_pca_plot.png"), width = 800, height = 600, res = 100)
p <- plotPCA(vsd, intgroup = "condition") +
  theme_minimal() +
  ggtitle("PCA: BRCA Tumor vs Normal Samples") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
print(p)
dev.off()
print("PCA plot saved")

# Dispersion Plot
print("Creating dispersion plot...")
png(file.path(plot_dir, "05_dispersion_plot.png"), width = 800, height = 600, res = 100)
plotDispEsts(dds, main = "Dispersion Estimates")
dev.off()
print("Dispersion plot saved")

# ═══════════════════════════════════════════════════════════════════════════════
# STEP 11: FINAL SUMMARY
# ═══════════════════════════════════════════════════════════════════════════════

print("========================================")
print("ANALYSIS COMPLETE!")
print("========================================")

sig_up <- sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE)
sig_down <- sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE)

print("")
print("SUMMARY STATISTICS:")
print(paste("Total genes analyzed:", nrow(res_df)))
print(paste("Significant DE genes (padj < 0.05):", total_sig))
print(paste("  - Upregulated in tumor:", sig_up))
print(paste("  - Downregulated in tumor:", sig_down))

print("")
print("TOP 5 UPREGULATED GENES:")
top5_up <- head(res_df[res_df$log2FoldChange > 0, ], 5)
for (i in 1:nrow(top5_up)) {
  print(sprintf("  %d. %s | log2FC: %.2f | padj: %e", 
                i, top5_up$gene[i], top5_up$log2FoldChange[i], top5_up$padj[i]))
}

print("")
print("TOP 5 DOWNREGULATED GENES:")
top5_down <- head(res_df[res_df$log2FoldChange < 0, ], 5)
for (i in 1:nrow(top5_down)) {
  print(sprintf("  %d. %s | log2FC: %.2f | padj: %e", 
                i, top5_down$gene[i], top5_down$log2FoldChange[i], top5_down$padj[i]))
}

print("")
print("FILES SAVED IN results/ FOLDER:")
print("  - deseq2_all_genes.csv")
print("  - deseq2_significant_genes.csv")
print("  - deseq2_top20_upregulated.csv")
print("  - deseq2_top20_downregulated.csv")
print("  - plots/01_ma_plot.png")
print("  - plots/02_volcano_plot.png")
print("  - plots/03_heatmap_top50_de_genes.png")
print("  - plots/04_pca_plot.png")
print("  - plots/05_dispersion_plot.png")

print("")
print("========================================")
print("READY TO PUSH TO GITHUB!")
print("========================================")