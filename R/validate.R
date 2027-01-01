## ---- the properties of a feature table that the counting relies on ------------------------------

## The direction in which a gene's exon (or intron) numbers run along the contig: 1 for 1..n, -1 for
## n..1, NA for anything else. A single feature gives 1.
.exonly_run_dir <- function(k) {
  n <- length(k)
  if (!n) return(1L)
  if (all(k == seq_len(n))) 1L else if (all(k == rev(seq_len(n)))) -1L else NA_integer_
}

## Checks a feature table and returns a copy of its columns, with bp added. The counting gives each cut
## site to a feature by its position alone and never fails, so a table that breaks one of these rules
## would give wrong counts without an error.
##
## The row order is checked and not changed: genes in one run each, ascending by start within a gene. A
## table that comes from outside keeps its own gene order.
.exonly_check_partition <- function(d) {
  d <- data.table::as.data.table(d)
  need <- c("gene", "seqn", "id", "cls", "start", "end")
  if (!all(need %in% names(d)))
    stop("a partition data.frame needs columns ", paste(need, collapse = ", "), ".", call. = FALSE)
  bad <- function(msg) stop("partition rejected: ", msg, call. = FALSE)
  if (!is.numeric(d$start) || !is.numeric(d$end))
    bad("start and end must be numeric; a character start sorts lexically and silently mis-tiles")
  p <- d[, .(gene = as.character(gene), seqn = as.character(seqn), id = as.character(id),
             cls = as.character(cls),
             start = .exonly_as_int(start, "start"), end = .exonly_as_int(end, "end"))]
  if (anyNA(p)) bad("there is an NA in gene, seqn, id, cls, start or end")
  if (!all(nzchar(p$gene))) bad("a gene name is blank")
  if (!all(p$cls %chin% c("exon", "intron")))
    bad("cls must be exactly 'exon' or 'intron', lower case: those strings are compared as
         literals throughout the package, so a renamed class yields a clean table of zeros")
  if (!all(grepl("^[EI][0-9]+$", p$id)))
    bad("id must be literally E<k> or I<k>: consumers parse it back with
         as.integer(substring(id, 2)), and anything else gives NA and an arbitrary row order")
  if (!all((substr(p$id, 1L, 1L) == "E") == (p$cls == "exon")))
    bad("the id prefix and cls disagree somewhere: E must be an exon and I must be an intron, or
         a per-exon table keyed on one and summed over the other mixes the two silently")
  if (any(p$end < p$start)) bad("a feature has end < start, so its bp would be <= 0")
  ## The counts are a flat vector, indexed by offsets summed from the number of rows per gene. A gene with
  ## rows in two places would shift every offset after it.
  if (anyDuplicated(rle(p$gene)$values))
    bad("the rows of a gene are not contiguous: a gene's features must form one run, because the
         genome-wide counters index them as cumsum(.N by gene) offsets into a flat vector")

  ## Skipped for an empty table: data.table evaluates j once on it to learn the column types, and min()
  ## and max() would warn.
  if (nrow(p)) {
    p[, num := as.integer(substring(id, 2L))]
    chk <- p[, .(n = .N, nseq = data.table::uniqueN(seqn), nid = data.table::uniqueN(id),
                 gaps = if (.N > 1L) sum(start[-1L] != end[-.N] + 1L) else 0L,
                 first_cls = cls[1L], last_cls = cls[.N],
                 runs = if (.N > 1L) sum(cls[-1L] == cls[-.N]) else 0L,
                 enum = .exonly_run_dir(num[cls == "exon"]),
                 inum = .exonly_run_dir(num[cls == "intron"]),
                 span = max(end) - min(start) + 1L,
                 tot = sum(as.numeric(end - start + 1L))), by = gene]
    if (any(chk$n < 2L))
      bad("every gene needs at least two features; one exon, one intron, one exon is the minimum")
    if (any(chk$nseq != 1L)) bad("a gene has features on more than one contig")
    if (any(chk$nid < chk$n))
      bad("feature ids must be unique within a gene: they are used as a merge key after subsetting")
    if (any(chk$gaps != 0L))
      bad("the features of a gene must TILE it: sorted by start, each start must equal the previous
           end + 1. A gap would count the cut sites inside it in the feature before it, and in an
           overlap they would count in one of the two features only")
    if (any(chk$first_cls != "exon") || any(chk$last_cls != "exon") || any(chk$runs != 0L))
      bad("a gene's features must begin and end on an exon and alternate exon, intron, exon, ...")
    ## Both directions are allowed: with exon_numbering = "biological" the numbers of a minus-strand gene
    ## run from right to left. Exons and introns must run the same way.
    if (any(is.na(chk$enum)) || any(is.na(chk$inum)) ||
        any(chk$n > 3L & chk$enum != chk$inum))
      bad("E1..En and I1..I(n-1) must each be numbered 1..n consecutively along the contig, either
           left to right (exon_numbering = 'coordinate') or right to left (transcription order on
           the minus strand), and exons and introns must run the same way")
    if (any(chk$span != chk$tot))
      bad("a gene's features do not add up to its span: sum(bp) must equal
           max(end) - min(start) + 1, or cut sites inside the span belong to no feature at all")

    p[, num := NULL]
  }
  p[, bp := end - start + 1L]
  p[]
}

## ---- arguments -----------------------------------------------------------------------------------

.exonly_flag <- function(v, what)
  if (!isTRUE(v) && !isFALSE(v)) stop(what, " must be a single TRUE or FALSE.", call. = FALSE)

.exonly_no_gene <- function(gene, where, what = "gene")
  paste0(if (is.character(gene) && length(gene) == 1L && !is.na(gene)) paste0("\"", gene, "\" is not a gene of ", where)
         else paste0(what, " must be the name of one gene of ", where),
         ". Symbols are case-sensitive, and a gene with a single exon is left out: it has no intron to compare with.")
