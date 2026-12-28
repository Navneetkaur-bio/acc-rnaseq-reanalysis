# TCGA LIHC RNA-seq Reanalysis

Differential expression analysis of hepatocellular carcinoma (HCC) using
The Cancer Genome Atlas (TCGA) Liver Hepatocellular Carcinoma (LIHC) cohort.

## Summary

- **Dataset:** TCGA LIHC RNA-seq counts via `recount3` (421 samples: 371 primary tumors, 50 adjacent normal)
- **Pipeline:** `recount3` → `DESeq2` → `ggplot2` / `pheatmap` / `EnhancedVolcano`
- **Goal:** Identify genes differentially expressed between HCC tumors and adjacent normal liver tissue.

## Key Results

- Thousands of genes significantly differentially expressed (padj < 0.01, |log2FC| > 2)
- Clear transcriptomic separation of tumor vs normal on PCA (PC1 = 24% variance)
- Top DE genes consistent with known HCC biology

## Figures

![PCA](figures/pca_tumor_vs_normal.png)
![Volcano](figures/volcano_plot.png)
![Heatmap](figures/heatmap_top30.png)

## Methods

1. **Data acquisition** (`scripts/02_load_tcga_lihc.R`): Pulled TCGA LIHC RSE object from `recount3`, converted base-pair coverage to read counts via `transform_counts()`.
2. **Filtering** (`scripts/03_deseq2_analysis.R`): Retained Primary Tumor + Solid Tissue Normal samples (excluded 3 recurrent). Pre-filtered to genes with ≥10 counts in ≥10 samples.
3. **Differential expression**: `DESeq2` with design `~ condition`, contrasting Primary Tumor vs Solid Tissue Normal.
4. **Visualization** (`scripts/04_visualizations.R`): VST normalization for PCA and heatmap; `EnhancedVolcano` for volcano plot; `pheatmap` for top-30 gene heatmap with sample annotation.

## Tech stack

- R 4.6.2
- Bioconductor: `recount3`, `DESeq2`, `SummarizedExperiment`, `EnhancedVolcano`
- CRAN: `ggplot2`, `pheatmap`, `dplyr`

## Limitations

- DESeq2 flagged ~11% of genes as having outlier samples (expected with large heterogeneous TCGA cohort).
- No batch effect correction; tumor/normal pairing not enforced in the model.
- Ensembl gene IDs not yet mapped to HGNC symbols for interpretability.

## Author

Navneet Kaur — MSc Biotechnology (Punjab Agricultural University, Gold Medalist)

## License

MIT