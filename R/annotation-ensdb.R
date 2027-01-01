## ---- an EnsDb ------------------------------------------------------------------------------------

#' @describeIn exonly_annotation An `EnsDb` such as `EnsDb.Mmusculus.v79`. It holds gene symbols and
#'   transcript biotypes, its CDS includes the stop codon, and one gene can be read without reading them all.
#' @method exonly_annotation EnsDb
#' @export
exonly_annotation.EnsDb <- function(x, ...) {
  .exonly_need("ensembldb"); .exonly_need("AnnotationFilter")
  .exonly_need("GenomeInfoDb"); .exonly_need("S4Vectors"); .exonly_need("IRanges")

  md <- tryCatch(as.data.frame(ensembldb::metadata(x)), error = function(e) NULL)
  gv <- function(k) if (is.null(md) || !any(md$name == k)) NA_character_ else
    as.character(md$value[match(k, md$name)])

  blocks <- function(what, genes = NULL, tx_ids = NULL) {
    ## With nothing to find, cdsBy() returns NULL and not an empty list, and TxIdFilter(character(0)) is an SQL
    ## syntax error. Both become zero rows here.
    if (!is.null(genes)  && length(genes)  == 0L) return(.exonly_empty_blocks())
    if (!is.null(tx_ids) && length(tx_ids) == 0L) return(.exonly_empty_blocks())

    flt <- list(AnnotationFilter::TxBiotypeFilter("protein_coding"))
    if (!is.null(genes))  flt <- c(flt, list(AnnotationFilter::GeneNameFilter(unique(genes))))
    if (!is.null(tx_ids)) flt <- c(flt, list(AnnotationFilter::TxIdFilter(unique(tx_ids))))
    f <- do.call(AnnotationFilter::AnnotationFilterList, flt)

    ## only the three harmless notices are silenced, so that a warning about lost transcripts still shows
    quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
      if (grepl("No cds found|No exons found|Not considering use.names", conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
    gl <- if (identical(what, "cds")) quiet(ensembldb::cdsBy(x, by = "tx", filter = f))
          else                        quiet(ensembldb::exonsBy(x, by = "tx", filter = f))
    if (is.null(gl) || length(gl) == 0L) return(.exonly_empty_blocks())

    ## one unlist() and not a look-up per gene, which is far slower for a whole genome
    gr <- unlist(gl, use.names = FALSE)
    b <- data.table::data.table(
      tx_id = rep(names(gl), S4Vectors::elementNROWS(gl)),
      seqn  = as.character(GenomeInfoDb::seqnames(gr)),
      start = as.integer(IRanges::start(gr)),
      end   = as.integer(IRanges::end(gr)))

    ## the strand is read with the gene name, from transcripts(), so that coding blocks and exons agree on it
    tx <- data.table::as.data.table(
      ensembldb::transcripts(x, filter = f, columns = c("tx_id", "gene_name")))
    tx <- tx[, .(tx_id = as.character(tx_id), gene = as.character(gene_name),
                 strand = as.character(strand))]
    .exonly_blocks_ok(merge(b, tx, by = "tx_id"))
  }

  .exonly_src(source = "EnsDb", blocks = blocks, exons = TRUE,
              seqlevels = GenomeInfoDb::seqlevels(x),
              genome = gv("genome_build"), release = gv("ensembl_version"))
}
