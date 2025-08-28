preparePromoterIdConversion <- function(txdb, mc.cores = 20, force = FALSE) {
  tx.ranges <- transcripts(txdb, columns = c("tx_name", "gene_id"))
  tx.all <- mcols(tx.ranges)$tx_name
  txToGene <- as.character(mcols(tx.ranges)$gene_id)
  gene.ranges <- genes(txdb, columns = c("tx_name"))
  geneToTx <- as.vector(mcols(gene.ranges)$tx_name)
  txByGenes <- transcriptsBy(txdb, by = 'gene')
  exonsByTx <- exonsBy(txdb, by = 'tx')
  names(exonsByTx) <- tx.all
  geneList <- names(txByGenes)

  if (mc.cores == 1) {
    geneToExon <- lapply(geneToTx, function(txs) { exonsByTx[txs] })
    tssList <- lapply(geneList, tssGrouper, geneToExon)
    promoterList <- lapply(geneList, promoterGrouper, geneToExon)
  } else {
    require(parallel)
    geneToExon <- mclapply(geneToTx, function(txs) { exonsByTx[txs] }, mc.cores = mc.cores)
    tssList <- mclapply(geneList, tssGrouper, geneToExon, mc.cores = mc.cores)
    promoterList <- mclapply(geneList, promoterGrouper, geneToExon, mc.cores = mc.cores)
  }

  tssDF <- Reduce(rbind, tssList)
  tssIds <- paste0('tss.', seq_len(nrow(tssDF)))
  tssDF <- data.frame(tssId = tssIds, tssDF)

  promoterDF <- Reduce(rbind, promoterList)
  promoterIds <- paste0('prmtr.', seq_len(nrow(promoterDF)))
  promoterDF <- data.frame(promoterId = promoterIds, promoterDF)

  c.tssId <- unlist(apply(tssDF, 1, function(t) rep(t$tssId, length(t$transcriptId))))
  c.geneId <- unlist(apply(tssDF, 1, function(t) rep(t$geneId, length(t$transcriptId))))
  c.transcriptId <- unlist(tssDF$transcriptId)

  c.promoterId2 <- unlist(apply(promoterDF, 1, function(p) rep(p$promoterId, length(p$transcriptId))))
  names(c.promoterId2) <- unlist(promoterDF$transcriptId)
  c.promoterId <- c.promoterId2[c.transcriptId]

  idConversionTable <- data.frame(
    transcriptId = c.transcriptId,
    tssId = c.tssId,
    promoterId = c.promoterId,
    geneId = c.geneId,
    row.names = c.transcriptId,
    stringsAsFactors = FALSE
  )

  return(idConversionTable)
}
