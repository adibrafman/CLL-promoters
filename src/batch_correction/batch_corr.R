library(limma)
library(readr)
library(readxl)
library(dplyr)

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript batch_correct.R <expression_csv> <metadata_tsv> <covariates_excel> [<sheet_name> <output_csv>]")
}

expression_csv_path <- args[1]
metadata_tsv_path <- args[2]
covariates_excel_path <- args[3]
covariates_sheet_name <- ifelse(length(args) >= 4, args[4], "rnaseq_covariates")
output_path <- ifelse(length(args) >= 5, args[5], "batch_corrected_expression.csv")


batch_correct_expression <- function(
  expression_csv_path,
  metadata_tsv_path,
  covariates_excel_path,
  covariates_sheet_name = "rnaseq_covariates",
  output_path = "batch_corrected_expression.csv"
) {
  # === 1. Load expression matrix ===
  expr_df <- read.csv(expression_csv_path, row.names = 1)
  expr_mat <- as.matrix(expr_df)

  # Fix sample names if needed (e.g., "CRC.0001" → "CRC-0001")
  colnames(expr_mat) <- gsub("\\.", "-", colnames(expr_mat))

  # === 2. Load metadata and extract IGHV condition ===
  metadata <- read.csv(metadata_tsv_path, sep = "\t")
  metadata <- metadata %>%
    mutate(
      participant_id = trimws(participant_id),
      ighv_mut = tolower(trimws(ighv_mut))
    ) %>%
    filter(ighv_mut %in% c("unmutated", "mutated"))
  rownames(metadata) <- metadata$participant_id

  # === 3. Load covariates ===
  cov <- read_excel(covariates_excel_path, sheet = covariates_sheet_name)
  cov <- as.data.frame(cov)

  if (!"sample_id" %in% colnames(cov)) {
    stop("Covariates file must contain a 'sample_id' column.")
  }
  rownames(cov) <- cov$sample_id
  cov$sample_id <- NULL

  # === 4. Create batch vector ===
  batch_cols <- grep("^LCSET_", colnames(cov), value = TRUE)
  batch_vector <- sapply(rownames(cov), function(sample) {
    if (!is.null(cov[sample, "seqcenter_Spain"]) && cov[sample, "seqcenter_Spain"] == 1) {
      return("Spain")
    } else {
      batch_matches <- which(cov[sample, batch_cols] == 1)
      if (length(batch_matches) == 1) {
        return(batch_cols[batch_matches])
      } else if (length(batch_matches) == 0) {
        return("Broad_unknown")
      } else {
        return("Broad_multiple")
      }
    }
  })
  batch_vector_factor <- factor(batch_vector)
  names(batch_vector_factor) <- rownames(cov)

  # === 5. Create gender vector ===
  sex_vector <- ifelse(cov$F == 1, "F", ifelse(cov$M == 1, "M", NA))
  sex_vector_factor <- factor(sex_vector, levels = c("F", "M"))
  names(sex_vector_factor) <- rownames(cov)

  # === 6. Filter by common samples ===
  common_samples <- Reduce(intersect, list(
    colnames(expr_mat),
    rownames(metadata),
    rownames(cov)
  ))

  if (length(common_samples) == 0) {
    stop("No common samples found between expression, metadata, and covariates.")
  }

  expr_mat <- expr_mat[, common_samples]
  metadata <- metadata[common_samples, ]
  cov <- cov[common_samples, ]
  batch_vector_factor <- batch_vector_factor[common_samples]
  sex_vector_factor <- sex_vector_factor[common_samples]

  # === 7. Build condition vector ===
  condition <- factor(metadata$ighv_mut, levels = c("unmutated", "mutated"))
  names(condition) <- common_samples

  # === 8. Build technical covariates matrix ===
  covariates_filtered <- cov %>%
    select(QC_PC1, QC_PC2, QC_PC3, QC_PC4, QC_PC5, QC_PC6, SP_Artifact)
  cov_matrix <- as.matrix(covariates_filtered)

  # === 9. Build design matrix (preserving condition and gender) ===
  covariates_full <- data.frame(
    condition = condition,
    gender = sex_vector_factor
  )
  design <- model.matrix(~ condition + gender, data = covariates_full)

  # === 10. Perform batch correction ===
  expr_corrected <- removeBatchEffect(
    x = expr_mat,
    batch = batch_vector_factor,
    covariates = cov_matrix,
    design = design
  )

  # === 11. Save corrected matrix ===
  write.csv(expr_corrected, output_path, quote = FALSE)
  message("Batch correction completed and saved to: ", output_path)

  return(invisible(expr_corrected))
}

# Run
batch_correct_expression(
  expression_csv_path,
  metadata_tsv_path,
  covariates_excel_path,
  covariates_sheet_name,
  output_path
)
