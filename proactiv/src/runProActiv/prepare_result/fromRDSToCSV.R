library(SummarizedExperiment)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript fromRDSToCSV.R <input_rds_path> <output_dir>")
}
input_rds <- args[1]
output_dir <- args[2]

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Load SE object
se_object <- readRDS(input_rds)

row_data <- rowData(se_object)

row_data_df <- as.data.frame(row_data)

row_data_df <- row_data_df %>%
    mutate(across(where(is.list), ~ sapply(., function(x) paste(x, collapse = ";"))))

write.csv(row_data_df, file = file.path(output_dir, "row_data.csv"), row.names = TRUE)

# Loop through all assays and save them as CSV
for (assay_name in assayNames(se_object)) {
    assay_data <- assays(se_object)[[assay_name]]
    write.csv(as.data.frame(assay_data), 
            file = file.path(output_dir, paste0(assay_name, ".csv")),
          row.names = TRUE)
}

cat("Export complete: rowData + all assays saved to", output_dir, "\n")