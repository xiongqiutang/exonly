## ---- a TxDb --------------------------------------------------------------------------------------

#' @describeIn exonly_annotation A `TxDb`. It needs `gene_map`, because a TxDb holds gene ids and no symbols,
#'   and because its `TXTYPE` is the feature type of the GFF file and not the biotype: a filter for
#'   `protein_coding` would return nothing, without an error. `makeTxDbFromGFF()` drops transcripts whose
#'   stop codon it cannot place on an exon with only a warning, so read its warnings.
#' @param gene_map A `data.frame` with the columns `tx` (transcript name) or `gene_id` (the TxDb's `GENEID`),
#'   `gene` (the symbol) and optionally `biotype`; rows with a `biotype` other than `"protein_coding"` are
#'   dropped. Read it from the attributes `transcript_id`, `gene_id`, `gene_name` and `transcript_biotype` of
#'   the GTF. `NULL` uses the `GENEID` as the name of the gene and applies no biotype filter, with a warning;
#'   the partition is then not comparable with one built from an EnsDb.
#' @method exonly_annotation TxDb
#' @export
exonly_annotation.TxDb <- function(x, gene_map = NULL, ...) {
  .exonly_need("GenomicFeatures")

  ## transcript name -> gene id, for a gene_map keyed by gene id
  txg <- data.table::as.data.table(
    GenomicFeatures::transcripts(x, columns = c("tx_name", "gene_id")))
  txg <- txg[, .(tx = as.character(tx_name),
                 gene_id = vapply(gene_id, function(z)
                   if (length(z) >= 1L) as.character(z)[1L] else NA_character_, ""))]

  if (is.null(gene_map)) {
    warning("exonly_annotation.TxDb(): no gene_map given, so gene IDS are used as gene names and ",
            "the protein_coding filter is NOT applied (a TxDb's TXTYPE is the GFF feature type, ",
            "not the biotype). Pass gene_map = data.frame(tx =, gene =, biotype =) read from the ",
            "GTF's own attributes to get a partition comparable with an EnsDb one.", call. = FALSE)
    map <- txg[, .(tx, gene = gene_id)]
  } else {
    map <- data.table::as.data.table(gene_map)
    if (!"gene" %in% names(map) || !any(c("tx", "gene_id") %in% names(map)))
      stop("gene_map needs a 'gene' column (the symbol) and one of 'tx' (transcript name, ",
           "preferred) or 'gene_id' (the TxDb's GENEID).", call. = FALSE)
    if ("biotype" %in% names(map)) map <- map[is.na(biotype) | biotype == "protein_coding"]
    if ("tx" %in% names(map)) {
      map <- map[, .(tx = as.character(tx), gene = as.character(gene))]
    } else {
      map <- unique(map[, .(gene_id = as.character(gene_id), gene = as.character(gene))])
      if (anyDuplicated(map$gene_id))
        stop("gene_map maps the same gene id to more than one symbol. De-duplicate it first: ",
             "picking a row here would make the gene set depend on row order.", call. = FALSE)
      map <- merge(txg, map, by = "gene_id")[, .(tx, gene)]
    }
  }
  map <- unique(map[!is.na(tx) & !is.na(gene) & nzchar(gene)])
  if (anyDuplicated(map$tx))
    stop("gene_map maps the same transcript name to more than one gene. De-duplicate it first: ",
         "picking a row here would make the partition depend on row order.", call. = FALSE)
  if (!nrow(map))
    stop("gene_map matched none of this TxDb's transcripts or gene ids. Check that both sides use ",
         "the same vocabulary (ENSMUST../ENSMUSG.. against Entrez ids, for instance).",
         call. = FALSE)

  ## cdsBy() takes no filter, so everything is read once and later requests are answered from the cache
  cache <- new.env(parent = emptyenv())
  pull <- function(what) {
    hit <- cache[[what]]
    if (!is.null(hit)) return(hit)
    gl <- if (identical(what, "cds")) GenomicFeatures::cdsBy(x, by = "tx", use.names = TRUE)
          else                        GenomicFeatures::exonsBy(x, by = "tx", use.names = TRUE)
    ## with a duplicated or missing name cdsBy() only warns, and a look-up returns the first match
    if (length(gl) == 0L) { cache[[what]] <- .exonly_empty_blocks(); return(cache[[what]]) }
    if (anyDuplicated(names(gl)) || anyNA(names(gl)))
      stop("this TxDb has duplicated or missing transcript names, so blocks cannot be keyed by ",
           "transcript. Rebuild it from a file whose transcript_id values are unique.",
           call. = FALSE)
    gr <- unlist(gl, use.names = FALSE)
    b <- data.table::data.table(
      tx_id  = rep(names(gl), S4Vectors::elementNROWS(gl)),
      seqn   = as.character(GenomeInfoDb::seqnames(gr)),
      strand = as.character(GenomicRanges::strand(gr)),
      start  = as.integer(IRanges::start(gr)),
      end    = as.integer(IRanges::end(gr)))
    ## Blocks are keyed by the transcript name and never by the TxDb's internal tx_id: transcripts of equal
    ## length are chosen by the order of their ids, and the internal ones would choose others.
    out <- .exonly_blocks_ok(merge(b, map, by.x = "tx_id", by.y = "tx"))
    cache[[what]] <- out
    out
  }

  blocks <- function(what, genes = NULL, tx_ids = NULL) .exonly_pick_blocks(pull(what), genes, tx_ids)
  .exonly_src(source = "TxDb", blocks = blocks, exons = TRUE,
              seqlevels = GenomeInfoDb::seqlevels(x),
              genome = tryCatch(unique(GenomeInfoDb::genome(x))[[1L]],
                                error = function(e) NA_character_))
}
