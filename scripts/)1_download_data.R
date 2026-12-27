# scripts/01_download_data.R
# Download HCC vs adjacent normal liver RNA-seq data from GEO (GSE124535)

library(GEOquery)
library(SummarizedExperiment)

# Download the series data
cat("Downloading GSE124535 metadata...\n")
gse <- getGEO("GSE124535", GSEMatrix = TRUE)[[1]]

# Show sample metadata
cat("\nTotal samples:", ncol(gse), "\n")
print(head(pData(gse)[, c("title", "source_name_ch1")]))

# Download supplementary files (should contain processed counts)
cat("\nDownloading supplementary files to data/ ...\n")
supp_files <- getGEOSuppFiles("GSE124535", baseDir = "data", makeDirectory = TRUE)
cat("\nFiles downloaded:\n")
print(rownames(supp_files))