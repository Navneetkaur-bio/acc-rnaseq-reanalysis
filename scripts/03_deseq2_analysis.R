# scripts/03_deseq2_analysis.R
# Differential expression: Primary Tumor vs Solid Tissue Normal

library(DESeq2)
library(SummarizedExperiment)

# Load the RSE from Script 02
rse <- readRDS("results/tcga_lihc_rse.rds")
cat("Loaded:", ncol(rse), "samples,", nrow(rse), "genes\n")

# Keep only Primary Tumor and Solid Tissue Normal (drop 3 Recurrent)
sample_types <- colData(rse)$tcga.cgc_sample_sample_type
keep_samples <- sample_types %in% c("Primary Tumor", "Solid Tissue Normal")
rse_filt <- rse[, keep_samples]

# Reorder assays so "counts" is first (DESeq2 requires this)
assays(rse_filt) <- assays(rse_filt)[c("counts", setdiff(names(assays(rse_filt)), "counts"))]
cat("After filtering sample types:", ncol(rse_filt), "samples\n")

# Create condition factor (Normal = reference)
condition <- factor(
  colData(rse_filt)$tcga.cgc_sample_sample_type,
  levels = c("Solid Tissue Normal", "Primary Tumor")
)
colData(rse_filt)$condition <- condition
print(table(condition))
assays(rse_filt) <- assays(rse_filt)[c("counts", setdiff(names(assays(rse_filt)), "counts"))]
# Build DESeqDataSet
cat("\nBuilding DESeqDataSet...\n")
dds <- DESeqDataSet(rse_filt, design = ~ condition)

# Pre-filter low-count genes (speeds things up a lot)
keep_genes <- rowSums(counts(dds) >= 10) >= 10
cat("Keeping", sum(keep_genes), "of", length(keep_genes), "genes\n")
dds <- dds[keep_genes, ]

# Run DESeq2 (THIS IS THE LONG STEP — 10-20 min for 400+ samples)
cat("\nRunning DESeq2 (10-20 min)...\n")
dds <- DESeq(dds)

# Extract results: Tumor vs Normal
res <- results(dds, contrast = c("condition", "Primary Tumor", "Solid Tissue Normal"))
cat("\n--- DESeq2 Summary ---\n")
summary(res)

# Top hits by adjusted p-value
res_df <- as.data.frame(res)
res_df$ensembl_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]
cat("\n--- Top 10 differentially expressed genes ---\n")
print(head(res_df[, c("ensembl_id", "log2FoldChange", "padj")], 10))

# Save everything for the viz script
saveRDS(dds, "results/tcga_lihc_dds.rds")
saveRDS(res, "results/tcga_lihc_results.rds")
cat("\nSaved to results/tcga_lihc_dds.rds and tcga_lihc_results.rds\n")