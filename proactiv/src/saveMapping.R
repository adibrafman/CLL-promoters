

library(proActiv)

promoterAnnotation <- readRDS("/private/projects/alternative_promoters/proactiv/annotation/promoterAnnotation_hg38.rds")

mapping <- proActiv:::promoterIdMapping(promoterAnnotation)

write.csv(mapping, "/private/projects/alternative_promoters/proactiv/annotation/promoterId_to_geneId_mapping.csv", row.names = FALSE)
