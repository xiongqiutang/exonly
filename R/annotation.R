## =================================================================================================
## annotation.R: what an exon is.
##
## The method compares cut sites in exons with cut sites in introns, so every number rests on one object: a
## partition of each gene into exons and introns that tile its span without gap or overlap. It is made in
## three steps, called by exonly_features() (features.R):
##   1. blocks out of an annotation source: exonly_annotation(), here and in annotation-*.R. A source says what
##      the coding blocks and what the exons of a transcript are; what differs between sources (names,
##      filters, the stop codon, how "nothing found" is signalled) is settled in its method;
##   2. one transcript per gene: .exonly_select(), in select.R;
##   3. blocks to a partition: .exonly_partition(), in partition.R.
## Steps 2 and 3 are functions of a plain table and need no annotation package.
##
## A cDNA construct carries coding sequence, neither introns nor UTRs, so an exon is a coding block and the
## span of a gene is its coding span. One transcript per gene, because a gene with two has no single
## partition, and the one with the longest coding sequence, which a construct is most likely to match.
##
## A transcript whose coding sequence is a single block has no intron and so no ratio. For such a gene the
## whole exons of the transcript are used instead, UTRs included; exonly_features() reports for how many.
## =================================================================================================


## ---- a block source ------------------------------------------------------------------------------

## A source is a function that is asked for the blocks of the genes wanted, and not a table: a screen wants
## every gene, a figure of a locus one. An EnsDb looks up only those; the other sources are read once and
## answer from memory.

.exonly_empty_blocks <- function() {
  data.table::data.table(tx_id = character(), gene = character(), seqn = character(),
                         strand = character(), start = integer(), end = integer())
}

## `exons` says whether the source knows the exons of a transcript apart from its coding blocks. Only then can
## a block be given the number of its exon: otherwise the second coding block would be called exon 2 of a
## transcript that may begin with two non-coding exons.
.exonly_src <- function(source, blocks, seqlevels = character(), genome = NA_character_,
                        release = NA_character_, partition = NULL, exons = FALSE) {
  structure(list(source = source, blocks = blocks, seqlevels = as.character(seqlevels),
                 genome = as.character(genome)[1L], release = as.character(release)[1L],
                 partition = partition, exons = isTRUE(exons)),
            class = "exonly_annotation")
}

.exonly_need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is needed for this and is not installed: BiocManager::install(\"", pkg, "\").", call. = FALSE)
  invisible(TRUE)
}

## Whole numbers as integers, or an error. as.integer() alone would cut 100.5 to 100, which moves the edge of
## a feature by a base, and would turn a number out of range into NA. Integers are checked too, because they
## can hold NA.
.exonly_as_int <- function(v, nm) {
  if (!is.numeric(v))
    stop("column '", nm, "' must be numeric, got ", class(v)[1L], ". Read the table with ",
         "data.table::fread(), which does not make factors.", call. = FALSE)
  if (anyNA(v))
    stop("column '", nm, "' has ", sum(is.na(v)), " missing value(s). Coordinates must be whole ",
         "1-based positions; drop or repair those rows before building features.", call. = FALSE)
  if (any(v != floor(v)))
    stop("column '", nm, "' has fractional value(s) (e.g. ", format(v[v != floor(v)][1L]),
         "). Coordinates must be whole 1-based positions -- truncating one would move a feature ",
         "boundary by a base with no other sign of it.", call. = FALSE)
  if (any(abs(v) > .Machine$integer.max))
    stop("column '", nm, "' has value(s) beyond integer range. IRanges() takes integers; a genome ",
         "with contigs longer than 2^31 - 1 bases cannot be handled by this package.",
         call. = FALSE)
  as.integer(v)
}

## Everything a method returns goes through here, so that exonly_features() can assume one shape. The
## partition does not use the strand; it is carried for whoever needs the strand of the chosen transcript, and
## comes out in attr(ft, "exonly_genes").
.exonly_blocks_ok <- function(b) {
  b <- data.table::as.data.table(b)
  if (!nrow(b)) return(.exonly_empty_blocks())
  need <- c("tx_id", "gene", "seqn", "strand", "start", "end")
  if (!all(need %in% names(b)))
    stop("an exonly_annotation adapter returned blocks without the columns ",
         paste(need, collapse = "/"), ". This is a bug in the adapter, not in your input.",
         call. = FALSE)
  b <- b[, .(tx_id = as.character(tx_id), gene = as.character(gene), seqn = as.character(seqn),
             strand = as.character(strand),
             start = .exonly_as_int(start, "start"), end = .exonly_as_int(end, "end"))]
  b[!is.na(gene) & nzchar(gene) & !is.na(tx_id)]
}

## The blocks of the genes or of the transcripts asked for.
.exonly_pick_blocks <- function(b, genes = NULL, tx_ids = NULL) {
  if (!is.null(genes))  b <- b[gene  %chin% genes]
  if (!is.null(tx_ids)) b <- b[tx_id %chin% tx_ids]
  b
}

#' An annotation source for the feature table
#'
#' Turns an annotation into what [exonly_features()] needs: a way to ask for the coding blocks and for the
#' exons of a transcript. The method is chosen by the class of `x`.
#'
#' @param x An `EnsDb`, a `TxDb`, a path to a GTF or GFF3 file, a `GRanges` read from one, or a `data.frame`.
#' @param ... Passed to the method.
#' @return An object of class `exonly_annotation`: a list with `source`, `genome`, `release`, `seqlevels` (the
#'   contigs), `blocks(what, genes, tx_ids)` (a function), `exons` (whether the source knows whole exons) and,
#'   for a finished partition, `partition`. Pass it to [exonly_features()].
#' @details The annotation must be of the genome assembly the reads were aligned to. One of another assembly
#'   gives a partition of the right shape at the wrong positions, without an error: check the `genome` and
#'   `release` the object reports.
#' @examples
#' ex <- exonly_example()
#' a <- exonly_annotation(ex$annotation)      # a data.frame of blocks; for a GTF file, its path
#' a
#' exonly_features(a)[1:5, ]
#' @export
exonly_annotation <- function(x, ...) UseMethod("exonly_annotation")

#' @describeIn exonly_annotation Anything else: an error that names the supported sources.
#' @method exonly_annotation default
#' @export
exonly_annotation.default <- function(x, ...)
  stop("no exonly annotation adapter for class '", paste(class(x), collapse = "/"),
       "'. Supported sources: an EnsDb, a TxDb, a length-1 path to a GTF/GFF3 file, a GRanges read from one, or a ",
       "data.frame of blocks (tx_id, gene, seqn, start, end) or of a finished partition ",
       "(gene, seqn, id, cls, start, end).", call. = FALSE)

#' @rdname exonly_annotation
#' @method print exonly_annotation
#' @export
print.exonly_annotation <- function(x, ...) {
  std <- .exonly_standard_chroms(x$seqlevels)
  cat("<exonly_annotation>\n")
  cat("  source :", x$source, "\n")
  cat("  genome :", x$genome, "   release:", x$release, "\n")
  cat("  contigs:", length(x$seqlevels), "seqlevels;", length(std),
      "derived as standard:", paste(utils::head(std, 6L), collapse = ", "),
      if (length(std) > 6L) "..." else "", "\n")
  if (!is.null(x$partition))
    cat("  holds a finished partition:", nrow(x$partition), "rows,",
        data.table::uniqueN(x$partition$gene), "genes\n")
  invisible(x)
}
