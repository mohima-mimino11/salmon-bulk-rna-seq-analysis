# RNA-seq Analysis in R: tximport and Gene-level Summarization
# Description: Imports Salmon quants, filters for existing files, and runs DESeq2.

# 1. Install/Load Packages
if (!require("pak")) install.packages("pak")
pak::pkg_install(c("tidyverse", "tximport", "DESeq2", "EnsDb.Hsapiens.v86"))

library(tidyverse)
library(tximport)
library(DESeq2)
library(EnsDb.Hsapiens.v86)

# 2. Identify Sample Paths
base_dir <- 'outputs/salmon_out'
all_samples <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)

# Define potential paths
quant_files <- file.path(base_dir, all_samples, 'quant.sf')
names(quant_files) <- all_samples

# 3. CRITICAL: Filter only for files that actually exist
# This solves the "Some quant.sf files are missing" error
existing_files <- file.exists(quant_files)
quant_files <- quant_files[existing_files]
samples <- names(quant_files)

cat("Processing", length(samples), "samples found with valid quant.sf files.\n")

# 4. Set up Metadata (matching only existing samples)
# Assumes alternating untreated/dexamethasone pattern for the available samples
col_data <- data.frame(
  condition = rep(c("untreated", "dexamethasone"), length.out = length(samples)),
  row.names = samples
)
col_data$condition <- factor(col_data$condition)

# 5. Get Transcript-to-Gene Mapping
tx2gene <- AnnotationDbi::select(EnsDb.Hsapiens.v86, 
                                 keys = keys(EnsDb.Hsapiens.v86),
                                 columns = c('TXID', 'SYMBOL'))

# Clean tx2gene to have only two columns: TXID and SYMBOL
tx2gene <- tx2gene %>% dplyr::select(TXID, SYMBOL)

# 6. Import and Summarize to Gene Level
txi <- tximport(files = quant_files, 
                type = 'salmon', 
                tx2gene = tx2gene, 
                ignoreTxVersion = TRUE)

# 7. Save Counts & TPM
# Note: row.names = TRUE is used so you don't lose the Gene Symbols!
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

write.csv(txi$counts, "outputs/tables/raw_counts.csv", row.names = TRUE)
saveRDS(txi$counts, "outputs/tables/raw_counts.rds")

write.csv(txi$abundance, "outputs/tables/tpm_counts.csv", row.names = TRUE)
saveRDS(txi$abundance, "outputs/tables/tpm_counts.rds")

# 8. DESeq2 Analysis
dds <- DESeqDataSetFromTximport(txi = txi,
                                colData = col_data,
                                design = ~condition)

# PCA
rlog_dds <- rlog(dds)
pca_data <- plotPCA(rlog_dds, intgroup = "condition", returnData = TRUE)
write.csv(pca_data, "outputs/tables/pca_data.csv", row.names = FALSE)
saveRDS(pca_data, "outputs/tables/pca_data.rds")

# Differential Expression
dds <- DESeq(dds)
res <- results(dds)

# 9. Format and Save Results
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

write.csv(res_df, "outputs/tables/res_dds.csv", row.names = FALSE)
saveRDS(res_df, "outputs/tables/res_dds.rds")
saveRDS(res_df, "outputs/tables/DESeq2_results.rds")

cat("Analysis complete. Check 'outputs/tables/' for results.\n")