##### 2025-08-26
##### Compute TPM and make scatter plot

library(dplyr)
library(rtracklayer)
library(ggplot2)
library(ggpubr)
library(gridExtra)
library(ggrepel)

### 1. Summarize the raw read counts ------

genes_all <- read.table("~/data_analysis/genes_info/230131_gene_list_MANE_all_protein_coding_19062_v1.csv", sep = "\t", header = TRUE) # 19062 x 12

## Read the .txt files from featureCounts and join with the genes_all data frame

# Define the folder path containing the documents
folder_path <- "~/data_analysis/rna_seq/250812_RIF1KO/gene.counts/"

# List all files in the folder that match the pattern
file_list <- list.files(path = folder_path, pattern = "_genes_stranded\\.txt$", full.names = TRUE)

# Loop through each file and perform the operations
for (file_path in file_list) {
  # Extract the document name (e.g., "919") from the file name
  document_name <- sub(".*_RNAseq_(.*)_MANE_genes_stranded\\.txt$", "\\1", file_path)
  
  # Read the document
  document <- read.table(file_path, sep = "\t", skip = 1, header = TRUE)
  
  # Select and rename columns
  document <- document[, c(1, 7)]
  colnames(document) <- c("gene_id", paste0("reads_", document_name))
  
  # Join the document data to genes_all
  genes_all <- left_join(genes_all, document, by = "gene_id")
}

### End -----

### 2. Compute TPM -----

# Define the custom function x for TPM calculation
x <- function(reads, length) {
  return((reads / length) * 1e6 / sum(reads / length, na.rm = TRUE))
}

# Loop through each reads column and compute the corresponding tpm column
reads_columns <- grep("^reads_", colnames(genes_all), value = TRUE)

for (reads_col in reads_columns) {
  # Extract the document name from the reads column name
  document_name <- sub("^reads_", "", reads_col)
  
  # Compute the new tpm column using the custom function
  tpm_col <- paste0("tpm_", document_name)
  genes_all[[tpm_col]] <- x(genes_all[[reads_col]], genes_all$length)
}

### End -----

### 3. Compute log2TPM ------

# Define the custom function x for log2TPM calculation
x <- function(tpm) {
  return(log2(tpm + 1))
}

# Loop through each TPM column and compute the corresponding log2TPM column
tpm_columns <- grep("^tpm_", colnames(genes_all), value = TRUE)

for (tpm_col in tpm_columns) {
  # Extract the document name from the TPM column name
  document_name <- sub("^tpm_", "", tpm_col)
  
  # Compute the new log2TPM column using the custom function
  log2tpm_col <- paste0("log2tpm_", document_name)
  genes_all[[log2tpm_col]] <- x(genes_all[[tpm_col]])
}

write.table(genes_all, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)

### End -----

### 4. Plot scatter plots for RNA-seq samples -----

## Pair-wise comparison (WT vs RIF1-KO)
# Define the pairs of samples to compare
sample_pairs <- list(
  c("log2tpm_HCT116_WT_Exp1", "log2tpm_HCT116_RIF1KO_Exp1"),
  c("log2tpm_HCT116_WT_Exp1", "log2tpm_HCT116_RIF1KO_Exp2"),
  c("log2tpm_HCT116_WT_Exp1", "log2tpm_HCT116_RIF1KO_Exp3"),
  c("log2tpm_HCT116_WT_Exp1", "log2tpm_HCT116_WT_Exp2"),
  c("log2tpm_HCT116_WT_Exp1", "log2tpm_HCT116_WT_Exp3"),
  c("log2tpm_HCT116_WT_Exp2", "log2tpm_HCT116_WT_Exp3")
)

# Create a list to store the plots
plot_list <- list()

# Function to create a scatter plot for a pair of samples
create_scatter_plot <- function(sample1, sample2) {
  # Determine the range for both axes to ensure they are the same
  range_max <- max(genes_all[[sample1]], genes_all[[sample2]], na.rm = TRUE)
  range_min <- min(genes_all[[sample1]], genes_all[[sample2]], na.rm = TRUE)
  
  # Create the scatter plot
  p <- ggplot(genes_all, aes_string(x = sample1, y = sample2)) +
    geom_point(color = "gray") +  # Scatter plot with gray dots
    geom_smooth(method = "lm", col = "black") +  # Add black regression line
    stat_cor(method = "pearson", label.x = range_min, label.y = range_max) +  # Add correlation coefficient
    theme_minimal() +  # Use a minimal theme
    labs(x = sample1, y = sample2) +  # Add labels
    coord_equal() +  # Ensure equal scaling on both axes
    xlim(range_min, range_max) +  # Set the same range for x-axis
    ylim(range_min, range_max)  # Set the same range for y-axis
  
  return(p)
}

# Loop through each pair of samples and create the plots
for (pair in sample_pairs) {
  sample1 <- pair[1]
  sample2 <- pair[2]
  plot_list[[paste(sample1, sample2, sep = "_vs_")]] <- create_scatter_plot(sample1, sample2)
}

# Export all plots to a single PDF document
pdf("~/data_analysis/rna_seq/250812_RIF1KO/plots/250826_RNAseq_WT_vs_RIF1KO_scatter_plots_log2TPM.pdf", width = 12, height = 8)
grid.arrange(grobs = plot_list, ncol = 3, nrow = 2)
dev.off()

### End ------

### 5. Export individual .csv files -------

wt_r1_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_WT_Exp1, tpm_HCT116_WT_Exp1, log2tpm_HCT116_WT_Exp1)
wt_r2_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_WT_Exp2, tpm_HCT116_WT_Exp2, log2tpm_HCT116_WT_Exp2)
wt_r3_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_WT_Exp3, tpm_HCT116_WT_Exp3, log2tpm_HCT116_WT_Exp3)
ko_r1_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_RIF1KO_Exp1, tpm_HCT116_RIF1KO_Exp1, log2tpm_HCT116_RIF1KO_Exp1)
ko_r2_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_RIF1KO_Exp2, tpm_HCT116_RIF1KO_Exp2, log2tpm_HCT116_RIF1KO_Exp2)
ko_r3_genes <- select(genes_all, seqnames, start, end, strand, gene_id, description, length, reads_HCT116_RIF1KO_Exp3, tpm_HCT116_RIF1KO_Exp3, log2tpm_HCT116_RIF1KO_Exp3)

colnames(wt_r1_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")
colnames(wt_r2_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")
colnames(wt_r3_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")
colnames(ko_r1_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")
colnames(ko_r2_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")
colnames(ko_r3_genes)[8:10] <- c("raw_counts", "TPM", "log2TPM")

write.table(wt_r1_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_WT_R1_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
write.table(wt_r2_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_WT_R2_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
write.table(wt_r3_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_WT_R3_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
write.table(ko_r1_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_RIF1KO_R1_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
write.table(ko_r2_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_RIF1KO_R2_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
write.table(ko_r3_genes, "~/data_analysis/rna_seq/250812_RIF1KO/TPM/250826_RIF1KO_R3_gene_list_MANE_all_protein_coding_TPM_log2TPM_19062.csv",
            sep = "\t", quote = T, row.names = F, col.names = T)
