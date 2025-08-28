normalizePromoterReadCounts <- function(promoterReadCounts) {
    if (ncol(promoterReadCounts) == 1) {
        return(promoterReadCounts)
    }
    # Filter out rows with NA in the first column
    activePromoters <- which(!is.na(promoterReadCounts[, 1]))

    # Add 1 to the entire matrix (active promoters only)
    promoterReadCounts[activePromoters, ] <- promoterReadCounts[activePromoters, ] + 1

    colData <- data.frame(sampleLabels = colnames(promoterReadCounts))
    rownames(colData) <- colnames(promoterReadCounts)

    message("Calculating normalized read counts... with +1")
    if (requireNamespace("DESeq2", quietly = TRUE) == FALSE) {
        stop("DESeq2 is not installed!
                For normalization DESeq2 is needed, please install it.")
    }
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData =
            promoterReadCounts[activePromoters, ],
        colData = colData, design = ~1
    )
    dds <- DESeq2::estimateSizeFactors(dds)
    promoterReadCounts[activePromoters, ] <- DESeq2::counts(dds,
        normalized = TRUE
    )
    return(promoterReadCounts)
}

library(proActiv)

# Replace the function in the proActiv namespace
assignInNamespace(
    "normalizePromoterReadCounts",
    normalizePromoterReadCounts,
    ns = "proActiv"
)

# bam files
bam_files <- list.files(
    path = "/private/resources/to_sort/bams_hg38_final/",
    pattern = "*.bam$",
    full.names = TRUE
)

txdb <- loadDb("/private/projects/alternative_promoters/proactiv/gencode.v36.annotation.sqlite")

promoterAnnotation <- preparePromoterAnnotation(
    txdb = txdb,
    species = "Homo_sapiens"
)

# Run proActiv
result <- proActiv(
    files = bam_files,
    promoterAnnotation = promoterAnnotation,
    genome = "hg38", # Specify genome for BAM files
    ncores = 20 # Use parallelization if needed
)

# Save results
saveRDS(result, "proActiv_results.rds")
