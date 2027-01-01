## ---- choosing one transcript per gene ------------------------------------------------------------

## One row per gene of a block table, longest first: the transcript with the largest total block length,
## its contig and strand, that length, the number of blocks, and gi, the row's number.
##
## Ties are common (transcripts of a gene often have coding sequences of the same length) and are decided
## by transcript id, in ascending order. Without that rule the choice would depend on the row order of
## the annotation, and with it the gene's introns. The sorting is left to data.table, which compares
## strings in the C locale: order() would give another result in another locale.
##
## seqn and strand are those of the chosen transcript.
.exonly_select <- function(blk) {
  if (!data.table::is.data.table(blk)) blk <- data.table::as.data.table(blk)
  if (!nrow(blk))
    return(data.table::data.table(tx_id = character(), gene = character(), seqn = character(),
                                  strand = character(), bp = numeric(), nblocks = integer(),
                                  gi = integer()))
  w <- blk[, .(bp = sum(as.numeric(end - start + 1L)), nblocks = .N,
               seqn = seqn[1L], strand = strand[1L]), by = .(gene, tx_id)]
  data.table::setorder(w, -bp, tx_id)
  best <- w[!duplicated(gene)]      # the first row of each gene is its chosen transcript
  best[, gi := seq_len(.N)]
  best[, .(tx_id, gene, seqn, strand, bp, nblocks, gi)]
}
