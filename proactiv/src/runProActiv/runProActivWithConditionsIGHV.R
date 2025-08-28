library(proActiv)
library(dplyr)

# CLI parsing
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
    stop("Usage: Rscript runProActivWithConditionsIGHV.R <output_path> [--annotation=rds:/path.rds|txdb:/path.sqlite] [--genome=hg38] [--ncores=20]")
}
output_path <- args[1]
flags <- args[-1]
# helper to parse --key=value into a named list
# Reading the master table
parse_flags <- function(x) {
    out <- list()
    for (a in x) {
        if (grepl("^--", a)) {
            kv <- sub("^--", "", a)
            if (grepl("=", kv)) {
                key <- sub("=.*$", "", kv)
                val <- sub("^[^=]*=", "", kv)
                out[[key]] <- val
            } else {
                out[[kv]] <- TRUE
            }
        }
    }
    out
}
opt <- parse_flags(flags)
genome <- if (!is.null(opt$genome)) opt$genome else "hg38"
ncores <- if (!is.null(opt$ncores)) as.integer(opt$ncores) else 20


# -------- Input tables & BAMs --------
# Reading the master table
participant_ids_path <- "/private/projects/alternative_promoters/data/cllmap_master_table.20220622.tsv"
participant_ids <- read.csv(participant_ids_path, sep = "\t")

# Clean up participant ID and IGHV mutation status (remove spaces and normalize case)
participant_ids <- participant_ids %>%
    mutate(
        participant_id = trimws(participant_id),
        ighv_mut = tolower(trimws(ighv_mut)))

# Filter out participants whose IGHV mutation status is neither "unmutated" nor "mutated"
valid_participants <- participant_ids %>%
    filter(ighv_mut %in% c("unmutated", "mutated"))

# Define the path to the BAM files
bam_path <- "/private/resources/to_sort/bams_hg38_gdc/"
bam_files <- list.files(
    path = bam_path,
    pattern = "\\.bam$",  # Includes all .bam files
    full.names = TRUE
)

final_bam_files <- bam_files[grepl("^[^.]+\\.bam$", basename(bam_files))]

# Create a DataFrame with BAM file paths and extract participant IDs from filenames
bam_df <- data.frame(
    files = final_bam_files,
    participant_id = trimws(gsub("\\.bam$", "", basename(final_bam_files))), #  Extract participant ID from filename (removes .bam)
    stringsAsFactors = FALSE
)

# 4. Define condition based on the IGHV mutation status
bam_df <- bam_df %>%
    inner_join(valid_participants, by = "participant_id") %>%
    select(files, participant_id, condition = ighv_mut)  # Keep only relevant columns

# Sort the data by IGHV mutation status
bam_df <- bam_df %>%
    arrange(condition)

# Remove problematic sample
bam_df <- bam_df %>%
    filter(participant_id != "GCLL-0161")

bad_files <- bam_df$files[!file.exists(bam_df$files)]
if (length(bad_files) > 0) {
    cat("WARNING: The following files do not exist and will be removed:\n")
    print(bad_files)
}

# Remove rows pointing to non-existent files
bam_df <- bam_df %>% filter(file.exists(files))

# Display the number of samples per condition
print(table(bam_df$condition))
head(bam_df)

# -------- promoterAnnotation selection --------
# If this is the first run (i.e., no previous promoter annotation)
# Priority: --annotation=... if provided; otherwise default to RDS path
# txdb <- loadDb("/private/projects/alternative_promoters/data/gencode.v36.annotation.sqlite")
promoterAnnotation <- NULL


if (!is.null(opt$annotation)) {
    ann <- opt$annotation
    if (grepl("^rds:", ann)) {
        rds_path <- sub("^rds:", "", ann)
        if (!file.exists(rds_path)) stop(paste("RDS not found:", rds_path))
        promoterAnnotation <- readRDS(rds_path)
        message("Loaded promoterAnnotation from RDS: ", rds_path)
    } else if (grepl("^txdb:", ann)) {
        sqlite_path <- sub("^txdb:", "", ann)
        if (!file.exists(sqlite_path)) stop(paste("SQLite not found:", sqlite_path))
        message("Building promoterAnnotation from TxDb: ", sqlite_path)
        txdb <- loadDb(sqlite_path)
        promoterAnnotation <- preparePromoterAnnotation(
# promoterAnnotation <- preparePromoterAnnotation(
            txdb = txdb,
#     txdb = txdb,
            species = "Homo_sapiens"
#     species = "Homo_sapiens"
        )
# )
    } else {
        stop("Invalid --annotation value. Use rds:/path.rds or txdb:/path.sqlite")
    }
} else {
    # Default: load precomputed RDS
    default_rds <- "/private/projects/alternative_promoters/proactiv/annotation/promoterAnnotation_hg38.rds"
    if (!file.exists(default_rds)) {
        stop("Default promoterAnnotation RDS not found. Provide --annotation=rds:/path.rds or --annotation=txdb:/path.sqlite")
    }
    promoterAnnotation <- readRDS(default_rds)
    message("Loaded promoterAnnotation from default RDS: ", default_rds)
}


# -------- proActiv run --------
# Use the sorted files and conditions in proActiv
result <- proActiv(
    files = bam_df$files,
    promoterAnnotation = promoterAnnotation,
    genome = genome, # Specify genome for BAM files
    ncores = ncores,     # Use parallelization if needed
    condition = bam_df$condition # Add conditions here
)

# Save results
saveRDS(result, output_path)