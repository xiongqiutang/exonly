## ---- a data.frame --------------------------------------------------------------------------------

#' @describeIn exonly_annotation A `data.frame`. Two shapes are accepted, told apart by whether a
#'   `cls` column is present.
#'
#'   * **A finished partition** (`gene`, `seqn`, `id`, `cls`, `start`, `end`, optionally `exon_number`):
#'     checked in full and handed back by [exonly_features()]. Features that overlap would give a cut site to
#'     whichever row comes first, and a gap would lose the cut sites in it, both without an error.
#'   * **Blocks** (`tx_id`, `gene`, `seqn`, `start`, `end`, optionally `strand` and one of `type` or `kind`):
#'     put through transcript selection and partitioning like any other source. `tx_id` may be left out when
#'     each gene has one transcript.
#'
#'   With a `type` column (`CDS`, `stop_codon`, `exon`) the `CDS` and `stop_codon` rows are merged into coding
#'   blocks, as for a GTF, and the `exon` rows serve genes whose coding sequence is a single block. `kind`
#'   (`cds`, `exon`) is the form with two values. Without either column every row is read as a coding block.
#'   Do not mix the two kinds of rows in such a table: an exon and the CDS inside it overlap, and the gene is
#'   dropped.
#' @method exonly_annotation data.frame
#' @export
exonly_annotation.data.frame <- function(x, ...) {
  d <- data.table::as.data.table(x)                  # a copy: the `:=` calls below do not reach the caller's table

  if ("cls" %in% names(d)) {
    p <- .exonly_check_partition(d)
    ## The number of the transcript's exon cannot be checked, because exons without coding sequence are not in a
    ## partition, so it is carried as given. The check keeps the order of the rows, so the column stays aligned.
    if ("exon_number" %in% names(d)) {
      v <- d$exon_number
      if (!is.numeric(v) && !all(is.na(v)))
        stop("the exon_number column of a partition must be whole numbers, or NA where the number ",
             "is not known.", call. = FALSE)
      v <- suppressWarnings(as.numeric(v))
      if (any(!is.na(v) & (v < 1 | v != floor(v))) || any(!is.na(v) & p$cls != "exon"))
        stop("the exon_number column of a partition must hold whole numbers of at least 1 on exon ",
             "rows and NA on intron rows.", call. = FALSE)
      data.table::set(p, j = "exon_number", value = as.integer(v))
    }
    return(.exonly_src(
      source = "data.frame (partition)",
      blocks = function(what, genes = NULL, tx_ids = NULL)
        stop("this annotation is an already-built partition: it has no blocks to select from.",
             call. = FALSE),
      seqlevels = unique(p$seqn), partition = p))
  }

  need <- c("gene", "seqn", "start", "end")
  if (!all(need %in% names(d)))
    stop("a block data.frame needs columns gene, seqn, start, end (and normally tx_id). With a ",
         "cls column it is read as an already-built partition instead.", call. = FALSE)
  ## Feature ids without cls: a partition that lost a column. Read as blocks, every exon and every intron would
  ## count as a coding block.
  if ("id" %in% names(d))
    stop("this data.frame has an 'id' column but no 'cls' column. If it is a finished partition, ",
         "add cls ('exon'/'intron'); if it is a block table, drop the id column.", call. = FALSE)
  if (!is.numeric(d$start) || !is.numeric(d$end))
    stop("block start and end must be numeric.", call. = FALSE)
  if (!"tx_id" %in% names(d)) d[, tx_id := gene]
  ## the partition does not use the strand; attr(, "exonly_genes") then reports "*"
  if (!"strand" %in% names(d)) d[, strand := "*"]

  b <- .exonly_blocks_ok(d)
  if (nrow(b) != nrow(d))
    stop("the block data.frame has rows with a blank or missing gene or tx_id. Drop them ",
         "deliberately: left in, blank symbols collapse into one pseudo-gene.", call. = FALSE)
  if (any(b$end < b$start))
    stop("the block data.frame has a row with end < start.", call. = FALSE)
  ## a transcript is looked up by tx_id alone: an id used by two genes would give each the other's exons
  two <- unique(b[, .(tx_id, gene)])
  two <- unique(two$tx_id[duplicated(two$tx_id)])
  if (length(two))
    stop("the block data.frame uses the same tx_id for more than one gene (", length(two), ", e.g. ",
         paste(utils::head(two, 3L), collapse = ", "), "). Give every transcript its own id.", call. = FALSE)

  ## `b` has the rows of `d` in the same order, so the type column of `d` applies to it
  tcol <- if ("type" %in% names(d)) "type" else if ("kind" %in% names(d)) "kind" else NA_character_
  if (is.na(tcol)) {
    ## read as coding blocks; the same rows answer a request for exons, so a gene with one block is dropped
    cds <- b
    exo <- b
    has_exons <- FALSE
  } else {
    ty <- as.character(d[[tcol]])
    if (identical(tcol, "kind")) {
      okv <- c("cds", "exon")
      if (anyNA(ty) || !all(ty %chin% okv))
        stop("the kind column must be exactly 'cds' or 'exon'. Use the type column instead if ",
             "the frame distinguishes CDS from stop_codon.", call. = FALSE)
      ty <- c(cds = "CDS", exon = "exon")[ty]
    } else {
      okv <- c("CDS", "stop_codon", "exon")
      if (anyNA(ty) || !all(ty %chin% okv))
        stop("the type column must hold only 'CDS', 'stop_codon' and 'exon' (found ",
             paste(utils::head(setdiff(unique(ty), okv), 4L), collapse = ", "),
             "). Use kind = 'cds'/'exon' for the two-value form.", call. = FALSE)
    }
    ## merged and never appended: a stop codon left as a block of its own touches the last CDS block, the
    ## intron between them gets end < start, and the gene is dropped
    cds <- .exonly_merge_touching(b[ty %chin% c("CDS", "stop_codon")])
    exo <- .exonly_merge_touching(b[ty == "exon"])
    has_exons <- nrow(exo) > 0L
  }

  blocks <- function(what, genes = NULL, tx_ids = NULL)
    .exonly_pick_blocks(if (identical(what, "cds")) cds else exo, genes, tx_ids)
  .exonly_src(source = "data.frame (blocks)", blocks = blocks, exons = has_exons,
              seqlevels = unique(c(cds$seqn, exo$seqn)))
}
