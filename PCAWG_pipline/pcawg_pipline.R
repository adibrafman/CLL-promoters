# ---- Loading packages ----
library(GenomicFeatures)
library(dplyr)
library(GenomicAlignments)
library(data.table)
library(graphics)
library(MASS)
library(parallel)  
library(GenomicRanges) 
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(GenomicFeatures)
library(IRanges)
library(GenomicRanges)
library(pbmcapply)
library(here)

# ---- Loading custom functions ----
source(here("PCAWG_pipline", "R", "idConversion-helper.R"))
source(here("PCAWG_pipline", "R", "geneCentricAnalysis.R"))



# ---- Defining paths ----
path_to_txdb <- here("data", "gencode.v36.annotation.sqlite")
path_to_metadata <- here("data", "metadata.tsv")
path_to_tx_expression <- here("data", "enst_tpm_values_salmon_hg38.tsv")



# --- Reading a metadata file and filtering relevant ---
metadata <- read.delim(path_to_metadata, header = TRUE, stringsAsFactors = FALSE)
metadata <- metadata[metadata$wgs_white_black_gray == "whitelist", ]
metadata <- metadata[order(metadata$project_code), ]

# --- Loading TxDb object ---
txdb <- loadDb(path_to_txdb)
transcripts_list <- transcripts(txdb)


print('### Prepare the id mapping between transcripts, tss, promoters and genes...')
idConversionTable <- preparePromoterIdConversion(txdb)

# ---- Save idConversionTable to TSV ----
output_path_idconv <- here("data", "idConversionTable.csv")

if (!dir.exists(dirname(output_path_idconv))) {
  dir.create(dirname(output_path_idconv), recursive = TRUE)
}

write.table(
  idConversionTable,
  file = output_path_idconv,
  sep = "\t",
  quote = FALSE,
  row.names = TRUE
)



print('finish idConversionTable')


print('### Prepare transcript expression table...')
transcriptExpression <- prepareTranscriptExpressionTable(txdb = txdb, idConversionTable = idConversionTable, transcriptExpressionPath = path_to_tx_expression)
print('finish transcriptExpression')


print('### Prepare gene expression tables...')
geneExpression <- calculateGeneExpressionFromTranscript( idConversionTable = idConversionTable, tx_isoform = transcriptExpression)


# ---- Save geneExpression to CSV ----
output_path_geneexp <- here("data", "geneExpression.csv")

if (!dir.exists(dirname(output_path_geneexp))) {
  dir.create(dirname(output_path_geneexp), recursive = TRUE)
}

write.table(
  geneExpression,
  file = output_path_geneexp,
  sep = ",",
  quote = FALSE,
  row.names = TRUE
)


print('finish geneExpression')


print('### Prepare raw promoter expression tables...')
promoterExpression_raw <- calculateRawPromoterActivity(idConversionTable = idConversionTable, tx_isoform = transcriptExpression, metadata = metadata)
print('finish promoterExpression_raw')


# ---- Save promoterExpression_raw to TSV ----
output_path_promoter <- here("data", "promoterExpression_raw.csv")

if (!dir.exists(dirname(output_path_promoter))) {
  dir.create(dirname(output_path_promoter), recursive = TRUE)
}

write.table(
  promoterExpression_raw,
  file = output_path_promoter,
  sep = "\t",
  quote = FALSE,
  row.names = TRUE
)

cat("promoterExpression_raw table saved to:", output_path_promoter, "\n")
