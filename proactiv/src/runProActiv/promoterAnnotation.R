library(proActiv)
library(GenomicRanges)
library(GenomicFeatures)
library(S4Vectors)
library(IRanges)

txdb <- loadDb("/private/projects/alternative_promoters/proactiv/annotation/gencode.v36.annotation.sqlite")

promoterAnnotation <- preparePromoterAnnotation(
    txdb = txdb,
    species = "Homo_sapiens"
)

saveRDS(promoterAnnotation, "/private/projects/alternative_promoters/proactiv/annotation/promoterAnnotation_hg38.rds")