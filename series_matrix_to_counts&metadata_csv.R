#!/usr/bin/env Rscript

# =============================================================================
# GEO Series Matrix Parser for DESeq2
# =============================================================================
# This script parses GEO series matrix files (e.g., GSE209998_series_matrix.txt)
# and prepares clean count and metadata files for DESeq2 analysis.
#
# Usage: Rscript parse_geo_matrix.R <input_file> [output_prefix]
# Example: Rscript parse_geo_matrix.R GSE209998_series_matrix.txt GSE209998
# =============================================================================

library(tidyverse)

# Function to parse sample characteristics
parse_characteristics <- function(file_path) {
  cat("Reading file to extract metadata...\n")
  
  # Read all lines from the file
  all_lines <- readLines(file_path)
  
  # Find all lines with sample characteristics
  char_lines <- all_lines[grepl("^!Sample_characteristics_ch1", all_lines)]
  
  if (length(char_lines) == 0) {
    stop("No !Sample_characteristics_ch1 lines found in the file!")
  }
  
  cat(sprintf("Found %d characteristic lines\n", length(char_lines)))
  
  # Parse each characteristic line
  # Format: !Sample_characteristics_ch1  "trait: value1"  "trait: value2"  ...
  char_data <- lapply(char_lines, function(line) {
    # Remove the prefix
    line_clean <- sub("^!Sample_characteristics_ch1\\t", "", line)
    
    # Split by tabs to get individual samples
    samples <- str_split(line_clean, "\\t")[[1]]
    
    # Remove quotes and parse trait: value
    parsed <- lapply(samples, function(s) {
      s_clean <- gsub('^"|"$', '', s)  # Remove surrounding quotes
      parts <- str_split(s_clean, ":\\s*", n = 2)[[1]]
      if (length(parts) == 2) {
        return(c(trait = parts[1], value = parts[2]))
      } else {
        return(c(trait = NA, value = NA))
      }
    })
    
    return(parsed)
  })
  
  # Determine the trait name for each line (should be consistent across samples)
  trait_names <- sapply(char_data, function(line_data) {
    traits <- sapply(line_data, function(x) x["trait"])
    unique_traits <- unique(traits[!is.na(traits)])
    if (length(unique_traits) == 1) {
      return(unique_traits[1])
    } else {
      return(NA)
    }
  })
  
  cat("Traits found:\n")
  print(trait_names)
  
  # Build metadata dataframe
  n_samples <- length(char_data[[1]])
  meta_df <- data.frame(sample_id = 1:n_samples)
  
  for (i in seq_along(char_data)) {
    trait_name <- trait_names[i]
    if (is.na(trait_name)) {
      warning(sprintf("Skipping characteristic line %d: inconsistent trait names", i))
      next
    }
    
    # Extract values for this trait across all samples
    values <- sapply(char_data[[i]], function(x) x["value"])
    
    # Clean up trait name to be a valid column name
    trait_name_clean <- make.names(trait_name)
    
    meta_df[[trait_name_clean]] <- values
  }
  
  return(meta_df)
}

# Function to parse expression matrix
parse_expression_matrix <- function(file_path) {
  cat("\nReading expression matrix...\n")
  
  # Read all lines
  all_lines <- readLines(file_path)
  
  # Find matrix boundaries
  begin_idx <- which(grepl("^!series_matrix_table_begin", all_lines))
  end_idx <- which(grepl("^!series_matrix_table_end", all_lines))
  
  if (length(begin_idx) == 0 || length(end_idx) == 0) {
    stop("Could not find series_matrix_table_begin/end markers!")
  }
  
  begin_idx <- begin_idx[1]
  end_idx <- end_idx[1]
  
  cat(sprintf("Matrix found between lines %d and %d\n", begin_idx + 1, end_idx - 1))
  
  # Extract matrix lines (excluding the begin/end markers)
  matrix_lines <- all_lines[(begin_idx + 1):(end_idx - 1)]
  
  # Write to temporary file for easier reading
  temp_file <- tempfile(fileext = ".txt")
  writeLines(matrix_lines, temp_file)
  
  # Read as tab-delimited with quotes
  counts_df <- read.delim(
    temp_file,
    header = TRUE,
    sep = "\t",
    quote = "\"",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    row.names = 1
  )
  
  # Clean up
  unlink(temp_file)
  
  cat(sprintf("Expression matrix dimensions: %d genes x %d samples\n", 
              nrow(counts_df), ncol(counts_df)))
  
  return(counts_df)
}

# Function to extract sample IDs from expression matrix columns
get_sample_ids <- function(counts_df) {
  return(colnames(counts_df))
}

# Main processing function
process_geo_matrix <- function(input_file, 
                               output_prefix = "output",
                               filter_tissue = "Breast",
                               filter_diseases = c("Primary tumor", "Metastatic tumor", "Normal tissue")) {
  
  cat("=============================================================================\n")
  cat("GEO Series Matrix Parser\n")
  cat("=============================================================================\n\n")
  cat(sprintf("Input file: %s\n", input_file))
  cat(sprintf("Output prefix: %s\n\n", output_prefix))
  
  # Check if file exists
  if (!file.exists(input_file)) {
    stop(sprintf("Input file not found: %s", input_file))
  }
  
  # Parse metadata
  meta_df <- parse_characteristics(input_file)
  
  # Parse expression matrix
  counts_df <- parse_expression_matrix(input_file)
  
  # Get sample IDs from expression matrix
  sample_ids <- get_sample_ids(counts_df)
  
  # Add sample IDs to metadata
  if (nrow(meta_df) == length(sample_ids)) {
    meta_df$sample_id <- sample_ids
  } else {
    warning(sprintf("Mismatch: %d metadata rows vs %d sample columns", 
                    nrow(meta_df), length(sample_ids)))
    meta_df$sample_id <- sample_ids[1:nrow(meta_df)]
  }
  
  # Move sample_id to first column
  meta_df <- meta_df %>% select(sample_id, everything())
  
  cat("\nMetadata summary:\n")
  print(head(meta_df))
  cat("\n")
  
  # Apply filters if specified
  if (!is.null(filter_tissue) || !is.null(filter_diseases)) {
    cat("\n--- Applying filters ---\n")
    
    original_n <- nrow(meta_df)
    
    # Check which columns exist
    tissue_col <- NULL
    disease_col <- NULL
    
    # Try to find tissue column (case-insensitive)
    tissue_candidates <- grep("tissue", names(meta_df), ignore.case = TRUE, value = TRUE)
    if (length(tissue_candidates) > 0) {
      tissue_col <- tissue_candidates[1]
      cat(sprintf("Using '%s' as tissue column\n", tissue_col))
    }
    
    # Try to find disease column (case-insensitive)
    disease_candidates <- grep("disease", names(meta_df), ignore.case = TRUE, value = TRUE)
    if (length(disease_candidates) > 0) {
      disease_col <- disease_candidates[1]
      cat(sprintf("Using '%s' as disease column\n", disease_col))
    }
    
    # Apply filters
    filtered_meta <- meta_df
    
    if (!is.null(filter_tissue) && !is.null(tissue_col)) {
      cat(sprintf("Filtering for tissue: %s\n", filter_tissue))
      filtered_meta <- filtered_meta %>% 
        filter(!!sym(tissue_col) == filter_tissue)
    }
    
    if (!is.null(filter_diseases) && !is.null(disease_col)) {
      cat(sprintf("Filtering for diseases: %s\n", paste(filter_diseases, collapse = ", ")))
      filtered_meta <- filtered_meta %>% 
        filter(!!sym(disease_col) %in% filter_diseases)
    }
    
    cat(sprintf("Samples after filtering: %d (from %d)\n", nrow(filtered_meta), original_n))
    
    # Filter counts to match
    counts_filtered <- counts_df[, filtered_meta$sample_id, drop = FALSE]
    
    meta_df <- filtered_meta
    counts_df <- counts_filtered
  }
  
  # Write outputs
  cat("\n--- Writing output files ---\n")
  
  metadata_file <- paste0(output_prefix, "_metadata.csv")
  counts_file <- paste0(output_prefix, "_counts.csv")
  
  # Write metadata
  write.csv(meta_df, metadata_file, row.names = FALSE)
  cat(sprintf("✓ Metadata written to: %s\n", metadata_file))
  
  # Write counts (with gene IDs as first column)
  counts_output <- counts_df %>% 
    rownames_to_column("gene_id")
  write.csv(counts_output, counts_file, row.names = FALSE)
  cat(sprintf("✓ Counts written to: %s\n", counts_file))
  
  cat("\n=============================================================================\n")
  cat("Processing complete!\n")
  cat("=============================================================================\n\n")
  
  # Return summary
  return(list(
    metadata = meta_df,
    counts = counts_df,
    n_genes = nrow(counts_df),
    n_samples = ncol(counts_df)
  ))
}

# =============================================================================
# Command-line interface
# =============================================================================

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) < 1) {
    cat("Usage: Rscript parse_geo_matrix.R <input_file> [output_prefix]\n")
    cat("Example: Rscript parse_geo_matrix.R GSE209998_series_matrix.txt GSE209998\n")
    quit(status = 1)
  }
  
  input_file <- args[1]
  output_prefix <- ifelse(length(args) >= 2, args[2], "output")
  
  # Run the processing
  result <- process_geo_matrix(
    input_file = input_file,
    output_prefix = output_prefix,
    filter_tissue = "Breast",
    filter_diseases = c("Primary tumor", "Metastatic tumor", "Normal tissue")
  )
}

# =============================================================================
# Alternative: Use as a function in R
# =============================================================================
# 
# You can also source this script and use it interactively:
# 
# source("parse_geo_matrix.R")
# 
# result <- process_geo_matrix(
#   input_file = "GSE209998_series_matrix.txt",
#   output_prefix = "GSE209998",
#   filter_tissue = "Breast",  # Set to NULL to skip filtering
#   filter_diseases = c("Primary tumor", "Metastatic tumor", "Normal tissue")
# )
# 
# # Access the results
# metadata <- result$metadata
# counts <- result$counts
# 
# =============================================================================