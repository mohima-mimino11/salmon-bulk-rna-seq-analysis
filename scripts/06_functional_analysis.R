# # Install clusterProfiler
# BiocManager::install("clusterProfiler", force = TRUE)
# BiocManager::install("org.Hs.eg.db", force = TRUE)
# BiocManager::install("enrichplot", force = TRUE)
# BiocManager::install("GOSemSim", force = TRUE)
# 
# 
# # load packages 
# library(tidyverse)
# library(tidyplots)
# library(RColorBrewer)
# library(clusterProfiler)
# library(org.Hs.eg.db)
# library(enrichplot)
# 
# # Finding Pathways from Differential Expressed Genes
# degs_df <- readRDS("outputs/tables/DESeq2_results.rds")
# 
# # Background universe = all tested genes (after any prefiltering you used before DESeq)
# universe_symbols <- degs_df  |> 
#   filter(!is.na(gene))  |> 
#   pull(gene)  |> 
#   unique()
# 
# # Significant DE genes (tune thresholds as needed)
# sig_genes <- degs_df  |> 
#   filter(!is.na(padj))  |> 
#   filter(padj <= 0.05, abs(log2FoldChange) >= 0.58)  |>   # |LFC| >= 0.58 ≈ 1.5x
#   pull(gene)  |> 
#   unique()
# 
# # Map sig and universe to ENTREZ IDs
# map_sig <- bitr(sig_genes, 
#                 fromType="SYMBOL", 
#                 toType="ENTREZID", 
#                 OrgDb=org.Hs.eg.db)
# 
# 
# map_univ <- bitr(universe_symbols, 
#                  fromType="SYMBOL", 
#                  toType="ENTREZID", 
#                  OrgDb=org.Hs.eg.db)
# 
# sig_entrez <- unique(map_sig$ENTREZID)
# univ_entrez <- unique(map_univ$ENTREZID)
# 
# # quick sanity checks
# length(sig_entrez)
# length(univ_entrez)  
# 
# 
# # KEGG Over-Representation Analysis (ORA)
# ekegg <- enrichKEGG(
#   gene          = sig_entrez,
#   universe      = univ_entrez,
#   organism      = "hsa",
#   pvalueCutoff  = 0.05,
#   qvalueCutoff  = 0.10,
#   pAdjustMethod = "BH",
#   minGSSize     = 10,
#   maxGSSize     = 500
# )
# 
# # View & save
# head(as.data.frame(ekegg), 10)
# write_csv(as.data.frame(ekegg), "outputs/tables/kegg_ORA_results.csv")
# 
# # Plot (publication-ready)
# p_dot <- dotplot(ekegg, showCategory = 20) +
#   ggtitle("KEGG pathway enrichment (ORA)") +
#   theme_bw(base_size = 12) +
#   theme(plot.title = element_text(face="bold", hjust=0.5))
# ggsave("outputs/figures/kegg_ORA_dotplot.png", p_dot, width=7, height=5, dpi=300)

# Functional Analysis: KEGG Pathway Enrichment
# Author: Md. Jubayer Hossain
# Affiliation: DeepBio Limited | CHIRAL Bangladesh

# 1. Install & Load Packages -----------------------------------------------
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# Using force = TRUE as requested, though usually not needed if already installed
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "GOSemSim"), ask = FALSE, force=TRUE)

library(tidyverse)
library(RColorBrewer)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

# Ensure output directories exist
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# 2. Prepare Gene Lists ----------------------------------------------------
# Load DESeq2 results
degs_df <- readRDS("outputs/tables/DESeq2_results.rds")

# Background universe = all tested genes
universe_symbols <- degs_df %>%
  filter(!is.na(gene)) %>%
  pull(gene) %>%
  unique()

# Significant DE genes (|LFC| >= 0.58 and padj <= 0.05)
sig_genes <- degs_df %>%
  filter(!is.na(padj)) %>%
  filter(padj <= 0.05, abs(log2FoldChange) >= 0.58) %>%
  pull(gene) %>%
  unique()

# 3. ID Mapping (SYMBOL to ENTREZID) ---------------------------------------
# Map significant genes
map_sig <- bitr(sig_genes, 
                fromType = "SYMBOL", 
                toType = "ENTREZID", 
                OrgDb = org.Hs.eg.db)

# Map universe genes
map_univ <- bitr(universe_symbols, 
                 fromType = "SYMBOL", 
                 toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)

sig_entrez <- unique(map_sig$ENTREZID)
univ_entrez <- unique(map_univ$ENTREZID)

# Quick sanity checks
message("Number of significant Entrez IDs: ", length(sig_entrez))
message("Number of universe Entrez IDs: ", length(univ_entrez))

# 4. KEGG Over-Representation Analysis (ORA) -------------------------------
ekegg <- enrichKEGG(
  gene          = sig_entrez,
  universe      = univ_entrez,
  organism      = "hsa",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.10,
  pAdjustMethod = "BH",
  minGSSize     = 10,
  maxGSSize     = 500
)

# 5. View, Save, and Plot --------------------------------------------------
# Check if any pathways were enriched
if (is.null(ekegg) || nrow(as.data.frame(ekegg)) == 0) {
  message("No significant KEGG pathways found. Consider relaxing p-value or LFC thresholds.")
} else {
  
  # View first 10 results
  print(head(as.data.frame(ekegg), 10))
  
  # Save full results table
  write_csv(as.data.frame(ekegg), "outputs/tables/kegg_ORA_results.csv")
  
  # Plot (publication-ready dotplot)
  # 
  p_dot <- dotplot(ekegg, showCategory = 20) +
    ggtitle("KEGG Pathway Enrichment (ORA)") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 10)
    )
  
  # Save the plot
  ggsave("outputs/figures/kegg_ORA_dotplot.png", p_dot, width = 7, height = 5, dpi = 300)
  
  message("KEGG analysis complete. Files saved in outputs/tables and outputs/figures.")
}




