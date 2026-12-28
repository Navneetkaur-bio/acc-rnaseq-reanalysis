# scripts/04_visualizations.R
# PCA, volcano plot, and heatmap of top DE genes

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)

# Load from previous scripts
dds <- readRDS("results/tcga_lihc_dds.rds")
res <- readRDS("results/tcga_lihc_results.rds")

# -------- 1. PCA plot --------
cat("Making PCA plot...\n")
vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition)) +
  geom_point(size = 2, alpha = 0.7) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  scale_color_manual(values = c("Solid Tissue Normal" = "#2E86AB",
                                "Primary Tumor" = "#C73E1D")) +
  theme_minimal(base_size = 14) +
  ggtitle("TCGA LIHC: Tumor vs Normal — PCA")

ggsave("figures/pca_tumor_vs_normal.png", p_pca, width = 8, height = 6, dpi = 300)

# -------- 2. Volcano plot --------
cat("Making volcano plot...\n")
png("figures/volcano_plot.png", width = 2400, height = 2000, res = 300)
EnhancedVolcano(res,
                lab = rownames(res),
                x = "log2FoldChange",
                y = "padj",
                pCutoff = 0.01,
                FCcutoff = 2,
                title = "TCGA LIHC: Tumor vs Normal",
                subtitle = "Differential expression (DESeq2)",
                labSize = 3,
                legendPosition = "right"
)
dev.off()

# -------- 3. Heatmap of top 30 DE genes --------
cat("Making heatmap...\n")
res_df <- as.data.frame(res)
res_df <- res_df[!is.na(res_df$padj), ]
top30 <- head(res_df[order(res_df$padj), ], 30)
top30_ids <- rownames(top30)

# Get VST-normalized counts for these genes
mat <- assay(vsd)[top30_ids, ]
mat <- mat - rowMeans(mat)  # center around row mean

# Annotation bar (tumor vs normal)
ann_col <- data.frame(Condition = colData(dds)$condition)
rownames(ann_col) <- colnames(mat)

png("figures/heatmap_top30.png", width = 3000, height = 2000, res = 300)
pheatmap(mat,
         annotation_col = ann_col,
         show_colnames = FALSE,
         cluster_cols = TRUE,
         main = "Top 30 DE genes (VST, centered)",
         fontsize_row = 8
)
dev.off()

cat("\nAll figures saved to figures/\n")
cat("- pca_tumor_vs_normal.png\n")
cat("- volcano_plot.png\n")
cat("- heatmap_top30.png\n")