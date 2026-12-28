# scripts/02_load_tcga_lihc.R
# Load TCGA LIHC (Liver Hepatocellular Carcinoma) RNA-seq counts from recount3

library(recount3)
library(SummarizedExperiment)

# List all available recount3 projects
cat("Querying recount3...\n")
projects <- available_projects()

# Filter for TCGA LIHC (Liver Hepatocellular Carcinoma)
tcga_lihc_info <- subset(projects, project == "LIHC" & file_source == "tcga")
cat("\nTCGA LIHC project info:\n")
print(tcga_lihc_info)

# Download the data as a RangedSummarizedExperiment (~5-10 min)
cat("\nDownloading TCGA LIHC data (this takes 5-10 min)...\n")
rse <- create_rse(tcga_lihc_info)

# recount3 provides base-pair coverage by default; transform to read counts
cat("\nTransforming coverage to counts...\n")
assays(rse)$counts <- transform_counts(rse)

# Summary
cat("\n--- Dataset summary ---\n")
cat("Samples:", ncol(rse), "\n")
cat("Genes:", nrow(rse), "\n")
cat("\nSample type breakdown:\n")
print(table(colData(rse)$tcga.cgc_sample_sample_type))

# Save for next script (so we don't re-download)
saveRDS(rse, "results/tcga_lihc_rse.rds")
cat("\nSaved to results/tcga_lihc_rse.rds\n")