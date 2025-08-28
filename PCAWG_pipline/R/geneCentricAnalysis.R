
prepareTranscriptExpressionTable <- function(txdb, idConversionTable, metadata.pcawg, transcriptExpressionPath) {
    tx.granges <- transcripts(txdb, columns = c('tx_id', 'tx_name', 'gene_id'))
    
    tmp <- read.table(file = transcriptExpressionPath, header = TRUE, row.names = c('Feature'))
    
    aliquot_ids <- sapply(gsub('.', '-', names(tmp), fixed = TRUE), processAliquotId)
  
    colnames(tmp) <- aliquot_ids
    #Filters the data to match only the transcripts found in TxDb
    tmp <- tmp[rownames(tmp) %in% tx.granges$tx_name, ]

    tx.isoform.pcawg <- data.frame(matrix(NA, ncol = dim(tmp)[2], nrow = nrow(idConversionTable)))
   
    rownames(tx.isoform.pcawg) <- idConversionTable$transcriptId
    
    colnames(tx.isoform.pcawg) <- colnames(tmp)
    
    tx.isoform.pcawg[rownames(tmp), colnames(tmp)] <- tmp
    
    return(tx.isoform.pcawg)
}


calculateGeneExpressionFromTranscript <- function(idConversionTable, tx_isoform) {
  tx_isoform_annotated <- tibble::as_tibble(cbind(idConversionTable, tx_isoform))
  
  geneExpression <- tx_isoform_annotated %>%
    group_by(geneId) %>%
    mutate(across(
      -one_of(c('transcriptId', 'tssId', 'promoterId', 'geneId')),
      ~ sum(.x, na.rm = TRUE)
    )) %>%
    ungroup()
  
  geneExpression <- as.data.frame(geneExpression)
  return(geneExpression)
}


calculateRawPromoterActivity <- function(idConversionTable, tx_isoform, metadata) {
  tx_isoform_annotated <- tibble::as_tibble(cbind(idConversionTable, tx_isoform))
  promoterExpression_raw <- tx_isoform_annotated %>% 
    group_by(promoterId) %>% 
    mutate(across(-one_of('transcriptId', 'tssId', 'promoterId', 'geneId'), ~ sum(.x, na.rm = TRUE))) %>% 
    ungroup()
    
  promoterExpression_raw <- as.data.frame(promoterExpression_raw)
  return(promoterExpression_raw)
}
