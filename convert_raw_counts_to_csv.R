#!/usr/bin/env Rscript
# ==============================================================================
# Process Raw Gene Counts for DESeq2
# ==============================================================================
# Purpose: Convert tab-delimited raw counts to two CSV outputs:
#   1. counts_raw_preserved.csv.gz - original numeric values
#   2. counts_for_deseq2.csv.gz - integer counts (rounded)
# Plus a QC report documenting all transformations
# ==============================================================================

# --- CONFIGURATION PARAMETERS (modify as needed) ---
INPUT_FILE <- "GSE209998_AUR_129_raw_counts.txt.gz"  # or .txt
OUTPUT_RAW <- "counts_raw_preserved.csv.gz"
OUTPUT_DESEQ2 <- "counts_for_deseq2.csv.gz"
OUTPUT_QC <- "counts_qc_report.txt"
ROUND_METHOD <- "round"              # Options: "round", "floor", "ceiling"
DUPLICATE_STRATEGY <- "sum"          # Options: "sum" or "suffix"

# --- REQUIRED PACKAGES ---
required_packages <- c("data.table", "dplyr")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# --- HELPER FUNCTIONS ---
clean_sample_names <- function(names_vec) {
  # Remove quotes, trim whitespace, replace problematic characters
  cleaned <- gsub('^["\']|["\']$', '', names_vec)  # Remove surrounding quotes
  cleaned <- trimws(cleaned)                        # Trim whitespace
  cleaned <- gsub('[\\s.-]+', '_', cleaned)         # Replace spaces/dots/dashes
  cleaned <- make.unique(cleaned, sep = "_")        # Ensure uniqueness
  return(cleaned)
}

# --- START PROCESSING ---
cat("==================================================\n")
cat("Starting counts file processing for DESeq2\n")
cat("==================================================\n\n")

qc_log <- list()
qc_log$timestamp <- Sys.time()

# --- STEP 1: Auto-detect and read file ---
cat("Step 1: Auto-detecting input file...\n")

# Check for .gz version first
if (file.exists(paste0(sub("\\.gz$", "", INPUT_FILE), ".gz"))) {
  input_path <- paste0(sub("\\.gz$", "", INPUT_FILE), ".gz")
} else if (file.exists(sub("\\.gz$", "", INPUT_FILE))) {
  input_path <- sub("\\.gz$", "", INPUT_FILE)
} else if (file.exists(INPUT_FILE)) {
  input_path <- INPUT_FILE
} else {
  stop("ERROR: Input file not found: ", INPUT_FILE)
}

cat("  Using file:", input_path, "\n")
file_size_mb <- round(file.info(input_path)$size / 1024^2, 2)
cat("  File size:", file_size_mb, "MB\n\n")

qc_log$input_file <- input_path
qc_log$file_size_mb <- file_size_mb

# Read with fread (fast and handles gzipped files)
cat("Step 2: Reading file (this may take a moment for large files)...\n")
dt <- fread(input_path, sep = "\t", header = TRUE, check.names = FALSE, 
            data.table = FALSE, showProgress = FALSE)

cat("  Rows:", nrow(dt), "\n")
cat("  Columns:", ncol(dt), "\n")
cat("  First 10 column names:\n")
print(head(names(dt), 10))
cat("\n")

qc_log$n_rows_raw <- nrow(dt)
qc_log$n_cols_raw <- ncol(dt)
qc_log$first_10_cols <- head(names(dt), 10)

# --- STEP 3: Identify gene ID column ---
cat("Step 3: Identifying gene ID column...\n")
# Assume first column is gene_id
names(dt)[1] <- "gene_id"
cat("  First column designated as 'gene_id'\n")
cat("  Sample gene IDs:\n")
print(head(dt$gene_id, 5))
cat("\n")

qc_log$sample_gene_ids <- head(dt$gene_id, 10)

# --- STEP 4: Check for duplicate gene IDs ---
cat("Step 4: Checking for duplicate gene IDs...\n")
dup_ids <- dt$gene_id[duplicated(dt$gene_id)]
n_duplicates <- length(unique(dup_ids))

if (n_duplicates > 0) {
  cat("  WARNING:", n_duplicates, "unique gene IDs have duplicates\n")
  cat("  Total duplicate rows:", length(dup_ids), "\n")
  cat("  Sample duplicated IDs:\n")
  print(head(unique(dup_ids), 10))
  cat("\n")
} else {
  cat("  No duplicate gene IDs found\n\n")
}

qc_log$n_duplicate_genes <- n_duplicates
qc_log$n_duplicate_rows <- length(dup_ids)
qc_log$sample_duplicates <- head(unique(dup_ids), 10)

# --- STEP 5: Handle duplicates ---
cat("Step 5: Handling duplicates (strategy:", DUPLICATE_STRATEGY, ")...\n")

if (DUPLICATE_STRATEGY == "sum" && n_duplicates > 0) {
  cat("  Summing counts for duplicate gene IDs...\n")
  
  # Separate gene_id and count columns
  gene_ids <- dt$gene_id
  count_cols <- dt[, -1, drop = FALSE]
  
  # Convert all count columns to numeric (handle non-numeric values)
  non_numeric_count <- 0
  for (col in names(count_cols)) {
    original <- count_cols[[col]]
    count_cols[[col]] <- suppressWarnings(as.numeric(count_cols[[col]]))
    non_numeric_count <- non_numeric_count + sum(is.na(count_cols[[col]]) & !is.na(original))
  }
  
  qc_log$non_numeric_entries_before_agg <- non_numeric_count
  
  # Combine back with gene_id for grouping
  dt_for_agg <- data.frame(gene_id = gene_ids, count_cols, check.names = FALSE)
  
  # Aggregate by summing (NA values treated as 0 in sum with na.rm=TRUE)
  dt_raw <- dt_for_agg %>%
    group_by(gene_id) %>%
    summarize(across(everything(), ~ sum(., na.rm = TRUE))) %>%
    as.data.frame()
  
  cat("  Reduced from", nrow(dt), "to", nrow(dt_raw), "unique genes\n\n")
  qc_log$duplicate_method <- "summed"
  qc_log$n_genes_after_dedup <- nrow(dt_raw)
  
} else if (DUPLICATE_STRATEGY == "suffix" && n_duplicates > 0) {
  cat("  Making gene IDs unique with suffixes...\n")
  dt$gene_id <- make.unique(dt$gene_id, sep = ".")
  dt_raw <- dt
  qc_log$duplicate_method <- "suffix_added"
  qc_log$n_genes_after_dedup <- nrow(dt_raw)
  cat("\n")
  
} else {
  # No duplicates or no action needed
  dt_raw <- dt
  qc_log$duplicate_method <- "none_needed"
  qc_log$n_genes_after_dedup <- nrow(dt_raw)
}

# --- STEP 6: Clean sample column names ---
cat("Step 6: Cleaning sample column names...\n")
original_names <- names(dt_raw)[-1]
cleaned_names <- clean_sample_names(names(dt_raw)[-1])

names_changed <- sum(original_names != cleaned_names)
cat("  Changed", names_changed, "sample names\n")
if (names_changed > 0) {
  cat("  Examples of changes:\n")
  changed_idx <- which(original_names != cleaned_names)[1:min(5, names_changed)]
  for (idx in changed_idx) {
    cat("    ", original_names[idx], "->", cleaned_names[idx], "\n")
  }
}
cat("\n")

names(dt_raw) <- c("gene_id", cleaned_names)
qc_log$n_samples <- length(cleaned_names)
qc_log$sample_names_changed <- names_changed

# --- STEP 7: Convert counts to numeric and check for non-numeric values ---
cat("Step 7: Converting count columns to numeric...\n")

count_matrix <- dt_raw[, -1, drop = FALSE]
non_numeric_total <- 0
na_after_coercion <- 0

for (col in names(count_matrix)) {
  original <- count_matrix[[col]]
  count_matrix[[col]] <- suppressWarnings(as.numeric(count_matrix[[col]]))
  
  # Count non-numeric entries (those that became NA but weren't originally NA)
  newly_na <- is.na(count_matrix[[col]]) & !is.na(original)
  non_numeric_total <- non_numeric_total + sum(newly_na)
  na_after_coercion <- na_after_coercion + sum(is.na(count_matrix[[col]]))
}

cat("  Non-numeric entries coerced to NA:", non_numeric_total, "\n")
cat("  Total NA values after coercion:", na_after_coercion, "\n")

if (na_after_coercion > 0) {
  cat("  WARNING: Replacing NA values with 0 for count data\n")
  count_matrix[is.na(count_matrix)] <- 0
}
cat("\n")

qc_log$non_numeric_coerced <- non_numeric_total
qc_log$na_replaced_with_zero <- na_after_coercion

# Reattach gene_id
dt_raw <- data.frame(gene_id = dt_raw$gene_id, count_matrix, check.names = FALSE)

# --- STEP 8: Save raw preserved output ---
cat("Step 8: Saving raw preserved counts...\n")
fwrite(dt_raw, file = OUTPUT_RAW, compress = "gzip")
cat("  Saved:", OUTPUT_RAW, "\n")
cat("  Dimensions:", nrow(dt_raw), "genes x", ncol(dt_raw)-1, "samples\n\n")

qc_log$output_raw <- OUTPUT_RAW

# --- STEP 9: Prepare DESeq2 integer counts ---
cat("Step 9: Preparing integer counts for DESeq2...\n")

dt_deseq2 <- dt_raw
count_matrix_int <- dt_deseq2[, -1, drop = FALSE]

# Check if rounding is needed
non_integer_count <- sum(!sapply(count_matrix_int, function(x) all(x == floor(x), na.rm = TRUE)))

if (non_integer_count > 0) {
  cat("  Detected non-integer values in", non_integer_count, "sample(s)\n")
  cat("  Applying rounding method:", ROUND_METHOD, "\n")
  
  count_matrix_int <- switch(ROUND_METHOD,
                              round = round(count_matrix_int),
                              floor = floor(count_matrix_int),
                              ceiling = ceiling(count_matrix_int),
                              round(count_matrix_int))  # default to round
  
  qc_log$rounding_applied <- ROUND_METHOD
  qc_log$n_samples_with_non_integers <- non_integer_count
} else {
  cat("  All values are already integers, no rounding needed\n")
  qc_log$rounding_applied <- "none_needed"
  qc_log$n_samples_with_non_integers <- 0
}

# Ensure integers
count_matrix_int <- as.data.frame(lapply(count_matrix_int, as.integer))

# Reattach gene_id
dt_deseq2 <- data.frame(gene_id = dt_deseq2$gene_id, count_matrix_int, check.names = FALSE)

cat("\n")

# --- STEP 10: Save DESeq2 output ---
cat("Step 10: Saving DESeq2-ready integer counts...\n")
fwrite(dt_deseq2, file = OUTPUT_DESEQ2, compress = "gzip")
cat("  Saved:", OUTPUT_DESEQ2, "\n")
cat("  Dimensions:", nrow(dt_deseq2), "genes x", ncol(dt_deseq2)-1, "samples\n\n")

qc_log$output_deseq2 <- OUTPUT_DESEQ2

# --- STEP 11: Generate QC Report ---
cat("Step 11: Writing QC report...\n")

qc_report <- paste0(
  "==============================================================================\n",
  "Quality Control Report: Gene Counts Processing for DESeq2\n",
  "==============================================================================\n",
  "Generated: ", format(qc_log$timestamp, "%Y-%m-%d %H:%M:%S"), "\n\n",
  
  "--- INPUT FILE ---\n",
  "Path: ", qc_log$input_file, "\n",
  "Size: ", qc_log$file_size_mb, " MB\n",
  "Delimiter: tab-separated\n",
  "Raw dimensions: ", qc_log$n_rows_raw, " rows x ", qc_log$n_cols_raw, " columns\n\n",
  
  "--- GENE ID COLUMN ---\n",
  "First column designated as 'gene_id'\n",
  "Sample gene IDs: ", paste(head(qc_log$sample_gene_ids, 5), collapse = ", "), "\n\n",
  
  "--- DUPLICATE HANDLING ---\n",
  "Unique duplicate gene IDs found: ", qc_log$n_duplicate_genes, "\n",
  "Total duplicate rows: ", qc_log$n_duplicate_rows, "\n",
  "Method applied: ", qc_log$duplicate_method, "\n",
  if (qc_log$n_duplicate_genes > 0) paste0(
    "Sample duplicates: ", paste(head(qc_log$sample_duplicates, 5), collapse = ", "), "\n"
  ) else "",
  "Genes after deduplication: ", qc_log$n_genes_after_dedup, "\n\n",
  
  "--- SAMPLE NAMES ---\n",
  "Number of samples: ", qc_log$n_samples, "\n",
  "Sample names cleaned/modified: ", qc_log$sample_names_changed, "\n",
  "Cleaning applied: removed quotes, trimmed whitespace, replaced spaces/dots/dashes with underscores\n\n",
  
  "--- DATA CONVERSION ---\n",
  "Non-numeric entries coerced to NA: ", qc_log$non_numeric_coerced, "\n",
  "NA values replaced with 0: ", qc_log$na_replaced_with_zero, "\n\n",
  
  "--- ROUNDING FOR DESEQ2 ---\n",
  "Samples with non-integer values: ", qc_log$n_samples_with_non_integers, "\n",
  "Rounding method applied: ", qc_log$rounding_applied, "\n\n",
  
  "--- OUTPUT FILES ---\n",
  "Raw preserved counts: ", qc_log$output_raw, "\n",
  "  - Format: gzipped CSV with gene_id column\n",
  "  - Values: original numeric values preserved\n",
  "  - Dimensions: ", qc_log$n_genes_after_dedup, " genes x ", qc_log$n_samples, " samples\n\n",
  
  "DESeq2-ready counts: ", qc_log$output_deseq2, "\n",
  "  - Format: gzipped CSV with gene_id column\n",
  "  - Values: integer counts (", qc_log$rounding_applied, " applied)\n",
  "  - Dimensions: ", qc_log$n_genes_after_dedup, " genes x ", qc_log$n_samples, " samples\n\n",
  
  "--- SUMMARY ---\n",
  "Processing completed successfully.\n",
  "All transformations documented above.\n",
  "Files ready for DESeq2 analysis.\n",
  "==============================================================================\n"
)

writeLines(qc_report, OUTPUT_QC)
cat("  Saved:", OUTPUT_QC, "\n\n")

# --- FINAL SUMMARY ---
cat("==================================================\n")
cat("PROCESSING COMPLETE\n")
cat("==================================================\n")
cat("Input:  ", qc_log$input_file, "\n")
cat("Output: ", qc_log$output_raw, "\n")
cat("        ", qc_log$output_deseq2, "\n")
cat("QC:     ", OUTPUT_QC, "\n")
cat("\nFinal dimensions:", qc_log$n_genes_after_dedup, "genes x", qc_log$n_samples, "samples\n")
cat("==================================================\n")
