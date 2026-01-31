#!/usr/bin/env Rscript

# DESeq2 workflow: Primary tumor (Post-treatment vs Pre-treatment)
# Reads:  counts_for_deseq2.csv  (first column = gene_id)
#         GSE209998_metadata.csv (rows = samples; must include sample_id,disease,tissue,treatment)
# Outputs: deseq2_results_Post_vs_Pre.csv  (full results)
#          deseq2_DEGs_padj0.05_Post_vs_Pre.csv  (significant DEGs padj < 0.05)

# Load required libraries
suppressPackageStartupMessages({
  library(readr)   # fast CSV I/O
  library(dplyr)   # data manipulation
  library(tibble)  # helpers for rownames/column operations
  library(DESeq2)  # Bioconductor: differential expression
})

# --- Configuration (edit paths if needed) ---
counts_file <- "counts_for_deseq2.csv"
metadata_file <- "GSE209998_metadata.csv"
out_full <- "deseq2_results_Post_vs_Pre.csv"
out_degs <- "deseq2_DEGs_padj0.05_Post_vs_Pre.csv"

# -----------------------------
# 1) Read inputs
# -----------------------------
cat("Reading counts from:", counts_file, "\n")
counts_raw <- read_csv(counts_file, show_col_types = FALSE)

cat("Reading metadata from:", metadata_file, "\n")
meta_raw <- read_csv(metadata_file, show_col_types = FALSE)

# -----------------------------
# 2) Validate metadata columns
# -----------------------------
required_meta_cols <- c("sample_id", "disease", "tissue", "treatment")
missing_cols <- setdiff(required_meta_cols, colnames(meta_raw))
if (length(missing_cols) > 0) {
  stop("Metadata is missing required columns: ", paste(missing_cols, collapse = ", "))
}

# -----------------------------
# 3) Filter metadata for Primary tumor and relevant treatments
# -----------------------------
# Keep only rows where disease == "Primary tumor" and treatment is Pre-treatment or Post-treatment
meta_filtered <- meta_raw %>%
  filter(disease == "Primary tumor") %>%
  filter(treatment %in% c("Pre-treatment", "Post-treatment"))

cat("Filtered metadata rows (Primary tumor, Pre/Post):", nrow(meta_filtered), "\n")
if (nrow(meta_filtered) == 0) stop("No primary tumor samples with Pre/Post treatment found in metadata")

# -----------------------------
# 4) Ensure counts have gene_id as first column and samples as column headers
# -----------------------------
if (ncol(counts_raw) < 2) stop("Counts file must contain gene_id plus sample columns")
if (colnames(counts_raw)[1] != "gene_id") {
  warning("First column of counts is not named 'gene_id'. Renaming first column to 'gene_id'.")
  colnames(counts_raw)[1] <- "gene_id"
}

# Extract sample names from counts (columns after gene_id)
count_samples <- colnames(counts_raw)[-1]

# -----------------------------
# 5) Match metadata sample_id to count columns
# -----------------------------
# Preferred: metadata$sample_id must match count column headers exactly.
# If sample_id values are not found in count columns, try to detect an alternate metadata column
# that does match (e.g., title or sample_name) and then use that for matching.

if (!any(meta_filtered$sample_id %in% count_samples)) {
  # try to find a metadata column that matches count columns
  alt_cols <- setdiff(colnames(meta_filtered), c(required_meta_cols, "time", "genotype"))
  found <- NULL
  for (col in alt_cols) {
    if (any(meta_filtered[[col]] %in% count_samples)) { found <- col; break }
  }
  if (!is.null(found)) {
    message("metadata$sample_id does not match count columns; using metadata column '", found, "' for matching instead")
    meta_filtered$sample_id <- meta_filtered[[found]]
  } else {
    stop("No matching sample names found between metadata sample_id and count columns.\n",
         "Make sure metadata 'sample_id' matches the column headers in the counts matrix.")
  }
}

# Keep only metadata rows that are present in the counts
meta_matched <- meta_filtered %>% filter(sample_id %in% count_samples)
if (nrow(meta_matched) == 0) stop("After matching, no samples remain. Check sample naming.")

# Order metadata to have sample_id as rownames in same order as desired
rownames(meta_matched) <- meta_matched$sample_id

# -----------------------------
# 6) Subset and reorder count matrix to metadata samples
# -----------------------------
# Create counts dataframe with gene_id as rownames
counts_df <- counts_raw %>% rename(gene_id = 1) %>% column_to_rownames(var = "gene_id")

# Subset columns to metadata sample order
shared_samples <- intersect(colnames(counts_df), meta_matched$sample_id)
if (length(shared_samples) == 0) stop("No shared samples between counts and filtered metadata")

# Reorder counts columns to exactly match metadata row order
counts_sub <- counts_df[, rownames(meta_matched), drop = FALSE]

# Convert to numeric matrix and ensure integer counts
counts_mat <- as.matrix(counts_sub)
mode(counts_mat) <- "numeric"
# Round non-integers and coerce to integer storage mode
if (!all(counts_mat == floor(counts_mat), na.rm = TRUE)) {
  warning("Non-integer values detected in counts; rounding to nearest integer")
  counts_mat <- round(counts_mat)
}
mode(counts_mat) <- "integer"

cat("Count matrix ready: ", nrow(counts_mat), " genes x ", ncol(counts_mat), " samples\n", sep = "")

# -----------------------------
# 7) Build DESeqDataSet and run DESeq2
# -----------------------------
# Ensure 'treatment' is a factor with Pre-treatment as reference
meta_matched$treatment <- factor(meta_matched$treatment, levels = c("Pre-treatment", "Post-treatment"))

# Create DESeqDataSet
dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = meta_matched, design = ~ treatment)

# Pre-filter low count genes (recommended): keep genes with total >= 10 across samples
keep_genes <- rowSums(counts(dds)) >= 10
dds <- dds[keep_genes, ]
cat("Genes after pre-filtering (sum >=10):", nrow(dds), "\n")

# Run DESeq pipeline (may take some time)
cat("Running DESeq() now...\n")
dds <- DESeq(dds)
cat("DESeq() finished\n")

# -----------------------------
# 8) Extract results: Post-treatment vs Pre-treatment
# -----------------------------
res <- results(dds, contrast = c("treatment", "Post-treatment", "Pre-treatment"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
# Reorder to put gene_id first
res_df <- res_df %>% select(gene_id, everything())

# -----------------------------
# 9) Save results and DEGs
# -----------------------------
cat("Writing full results to:", out_full, "\n")
write_csv(res_df, out_full)

# Save significant DEGs (adjusted p-value < 0.05)
dege <- res_df %>% filter(!is.na(padj) & padj < 0.05)
cat("Significant DEGs (padj < 0.05):", nrow(dege), "\n")
write_csv(dege, out_degs)

cat("All done. Files written:\n  ", out_full, "\n  ", out_degs, "\n")

# End of script
