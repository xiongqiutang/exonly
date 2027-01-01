## ---- the builder ---------------------------------------------------------------------------------

#' The exon/intron partition of every gene
#'
#' Chooses one transcript per gene, the one with the longest coding sequence. Its coding blocks are the
#' exons `E1..En`, and the gaps between them the introns `I1..I(n-1)`. The features tile the gene's span
#' with no gap and no overlap, so every cut site inside the span falls in exactly one feature.
#'
#' @param annotation An [exonly_annotation()] object.
#' @param genes `NULL` (the default) for every gene, or a character vector of gene symbols, which are
#'   case-sensitive. A symbol that the annotation lacks gives a warning, and an error only when none of
#'   the symbols asked for is there. A gene that the rule removes, such as the single-exon gene `Sox2`,
#'   is listed in `attr(, "exonly_dropped")`; a warning is given when no gene is left. The features of a
#'   gene do not depend on which other genes are asked for. `character(0)` returns no rows.
#' @param chroms The contigs to use, as the annotation spells them. `NULL` (the default) takes those
#'   named by a number or by X, Y, Z or W, with or without `chr`; patches, alternate contigs and the
#'   mitochondrion are left out. The transcript of a gene is chosen among those on the contigs in use. A
#'   vector that names none of the annotation's contigs is an error, and one that leaves out standard
#'   contigs gives a warning. So does `NULL` when more than a tenth of the genes lie on other contigs, as
#'   in a genome whose chromosomes are called 2L or IV; name them in that case.
#' @param rule `"cds"` (the default) takes the coding blocks as exons, or the whole exons of the chosen
#'   transcript when it has too few coding blocks (see `min_blocks`). `"transcript"` takes whole exons
#'   for every gene, UTRs included, and chooses the transcript by their total length. A cDNA construct
#'   carries coding sequence, so `"cds"` is what the method is meant for.
#' @param exon_numbering `"biological"` (the default) numbers exons and introns in transcription order,
#'   so that `E1` is the gene's first block on either strand. `"coordinate"` numbers them from left to
#'   right along the chromosome. The two differ only in `id`, and only for genes on the minus strand. No
#'   statistic uses `id`. A finished partition keeps its own numbers.
#' @param min_blocks How many blocks a gene needs, a whole number of at least 2: with one block it has no
#'   intron, and so no odds ratio. Genes with fewer are dropped, under `rule = "cds"` only after their
#'   whole exons have been tried. Single-exon genes, `Sox2` and `Jun` among them, can therefore not be
#'   screened.
#' @param validate Check the finished table for what the counting relies on: tiling, alternation of exon
#'   and intron, consecutive numbering, agreement of `id` and `cls`, one contig per gene. A table that
#'   fails would give wrong counts without an error. `FALSE` saves a little time when many single genes
#'   are built in a loop.
#' @param verbose Report with [message()] how many genes use whole exons under `rule = "cds"`, and how
#'   many gene symbols have transcripts on more than one contig. The attributes hold both either way.
#' @return A `data.table` with one row per feature:
#'   * `gene`, `seqn` (the contig, as the annotation spells it).
#'   * `id`: `E1..En` and `I1..I(n-1)`.
#'   * `cls`: `"exon"` or `"intron"`.
#'   * `start`, `end`, `bp`: 1-based coordinates that include both ends, and the length.
#'   * `exon_number`: on an exon row, the number of the transcript's exon that the row lies in, counted
#'     in transcription order over all exons of the chosen transcript. It can differ from the number in
#'     `id`, which counts coding blocks under `rule = "cds"`: in a transcript that begins with two exons
#'     without coding sequence, `E1` lies in exon 3. `NA` on intron rows, and where the source does not
#'     say which exons the transcript has: a block `data.frame` without a `type` or `kind` column, or a
#'     finished partition without this column. Without a strand the count runs from left to right. The
#'     knockout screen names its windows by this number, or by `id` if any exon has none.
#'
#'   The rows of a gene are together, in ascending `start` order. The genes are in descending order of
#'   the total block length of the chosen transcript, ties by transcript id, so `Ttn` is first in mouse.
#'   A finished partition keeps its own gene order.
#'
#'   Four attributes travel with the table. They survive `ft[gene == "MYGENE"]` and
#'   [data.table::setorder()] but not `merge()`, [data.table::rbindlist()] or an `on =` join, so read
#'   them before reshaping.
#'   * `attr(, "exonly")`: a list of `source`, `genome`, `release`, `rule` and `dropped`, the numbers of
#'     genes dropped for each reason and of genes built from whole exons (`fallback`).
#'   * `attr(, "exonly_genes")`: one row per gene in the result, in the same order: `gene`, `seqn`,
#'     `strand`, `tx_id` (the chosen transcript), `cds_bp` and `blocks` (the total length and the number
#'     of the blocks it was chosen by: coding blocks, or whole exons under `rule = "transcript"`), `rule`
#'     (`"coding blocks"`, `"transcript exons (fallback)"` or `"transcript exons"`), `s` and `e` (the
#'     gene's span). For a finished partition `rule` is `"given"`, and `strand`, `tx_id`, `cds_bp` and
#'     `blocks` are `NA`.
#'   * `attr(, "exonly_dropped")`: `gene` and `reason` for every gene that was asked for or found and is
#'     not in the result: `not_in_annotation`, `too_few_blocks`, `straddling` (blocks on two contigs),
#'     `off_contig` (not on a contig in use) or `zero_or_negative_gap` (blocks that touch or overlap).
#'   * `attr(, "exonly_collisions")`: the gene symbols with transcripts on more than one contig: `gene`,
#'     `n_contigs` and `contigs`. Only one transcript is chosen for a symbol, so the other place is not
#'     represented.
#' @details **Contig names.** Whether a contig is called `11` or `chr11` in a fragment file does not
#'   matter here: the counting functions match the names in `seqn` to those of the file.
#'
#'   **Changing the table.** `cls` must stay exactly `"exon"` or `"intron"` and `id` exactly `E<k>` or
#'   `I<k>`: they are compared as text, and other values would give sums of zero rather than an error.
#' @seealso [exonly_annotation()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' ft[1:5, ]
#' nrow(exonly_features(exonly_annotation(ex$annotation), genes = "GENE010"))
#' @export
exonly_features <- function(annotation, genes = NULL, chroms = NULL,
                            rule = c("cds", "transcript"),
                            exon_numbering = c("biological", "coordinate"),
                            min_blocks = 2L, validate = TRUE, verbose = FALSE) {
  if (!inherits(annotation, "exonly_annotation"))
    stop("annotation must come from exonly_annotation().", call. = FALSE)
  exon_numbering <- match.arg(exon_numbering)
  rule <- match.arg(rule)
  if (!is.numeric(min_blocks) || length(min_blocks) != 1L || is.na(min_blocks) ||
      min_blocks < 2L || min_blocks != floor(min_blocks))
    stop("min_blocks must be a single whole number >= 2: with fewer than two blocks a gene has ",
         "no intron, so it has no odds ratio. A fractional value is refused rather than ",
         "truncated.", call. = FALSE)
  min_blocks <- as.integer(min_blocks)
  .exonly_flag(validate, "validate")
  .exonly_flag(verbose, "verbose")
  if (!is.null(genes)) genes <- unique(as.character(genes))

  derived <- is.null(chroms)
  std <- .exonly_standard_chroms(annotation$seqlevels)
  chroms <- if (derived) std else as.character(chroms)
  if (!length(chroms))
    stop(if (derived)
           paste0("no standard contigs could be derived from this annotation's seqlevels (",
                  paste(utils::head(annotation$seqlevels, 5L), collapse = ", "),
                  "...). Pass chroms = explicitly.")
         else paste0("chroms is empty. Name the contigs to keep, or pass chroms = NULL to derive ",
                     "them from the annotation's own seqlevels."),
         call. = FALSE)
  ## Catches a "chr" prefix on one side and not on the other, which would give an empty table.
  if (!any(chroms %chin% annotation$seqlevels))
    stop(sprintf(paste0("none of the %d contig name(s) asked for (%s) occurs in this annotation, ",
                        "whose contigs look like %s. A \"chr\" prefix on one side and not the ",
                        "other is the usual cause, and it would otherwise give an empty feature ",
                        "table or zero cut sites rather than an error."),
                 length(chroms), paste(utils::head(chroms, 4L), collapse = ", "),
                 paste(utils::head(annotation$seqlevels, 4L), collapse = ", ")), call. = FALSE)
  ## Standard contigs that `chroms` leaves out. How many genes that costs is reported below.
  omitted <- if (derived) character() else setdiff(std, chroms)

  ## A finished partition was checked when the annotation was made. It is only subset here, and keeps its
  ## own gene order.
  if (!is.null(annotation$partition)) {
    out <- data.table::copy(annotation$partition)
    if (!"exon_number" %in% names(out)) data.table::set(out, j = "exon_number", value = NA_integer_)
    absent <- if (is.null(genes)) character() else setdiff(genes, unique(out$gene))
    if (!is.null(genes)) out <- out[gene %chin% genes]
    off_tbl <- unique(out[!seqn %chin% chroms, .(gene, seqn)])
    out <- out[seqn %chin% chroms]
    dropped <- data.table::rbindlist(list(
      data.table::data.table(gene = absent, reason = "not_in_annotation"),
      data.table::data.table(gene = off_tbl$gene, reason = "off_contig")))
    .exonly_report_omitted(omitted, off_tbl[seqn %chin% omitted, data.table::uniqueN(gene)],
                           data.table::uniqueN(out$gene))
    if (!nrow(out))
      .exonly_no_rows(genes, if (is.null(genes)) NULL else setdiff(genes, absent), dropped)
    .exonly_report_absent(absent)
    ## Not for an empty table: data.table evaluates j once on it, and min() and max() would warn.
    gtab <- if (nrow(out))
              out[, .(seqn = seqn[1L], strand = NA_character_, tx_id = NA_character_,
                      cds_bp = NA_integer_, blocks = NA_integer_, rule = "given",
                      s = min(start), e = max(end)), by = gene]
            else .exonly_no_gene_table()
    out <- .exonly_renumber(out, gtab, exon_numbering)
    return(.exonly_stamp(out[], annotation, rule,
                         c(blocks_too_few = NA_integer_, straddling = NA_integer_,
                           off_contig = NA_integer_, bad_gaps = NA_integer_,
                           fallback = NA_integer_),
                         gtab, dropped, .exonly_no_collisions()))
  }

  prim <- .exonly_blocks_ok(annotation$blocks(if (rule == "cds") "cds" else "exon", genes = genes))
  if (!nrow(prim) && is.null(genes))
    stop("the annotation source returned no blocks at all. The usual causes are a biotype filter ",
         "that matched nothing and a source with no CDS; check the source before suspecting the ",
         "builder.", call. = FALSE)
  absent <- if (is.null(genes)) character() else setdiff(genes, unique(prim$gene))

  ## Symbols with transcripts on more than one contig. One transcript is chosen for a symbol, so the other
  ## place is not represented.
  coll <- prim[, .(n_contigs = data.table::uniqueN(seqn)), by = gene][n_contigs > 1L, .(gene)]
  coll <- prim[gene %chin% coll$gene,
               .(n_contigs = data.table::uniqueN(seqn),
                 contigs = paste(sort(unique(seqn)), collapse = ", ")), by = gene]

  ## The transcript is chosen among those on the contigs in use: a gene can have a copy on a patch or an
  ## alternate contig, as most human HLA genes do. A gene with none on them keeps its blocks, so that it
  ## is recorded as `off_contig` and not as absent.
  prim <- prim[seqn %chin% chroms | !gene %chin% unique(prim$gene[prim$seqn %chin% chroms])]
  sel <- .exonly_select(prim)

  fb_genes <- character()
  if (nrow(sel)) {
    fb_tx <- sel[nblocks < min_blocks, tx_id]; fb <- NULL
    if (rule == "cds" && length(fb_tx)) {
      ## Too few coding blocks: the whole exons instead. Asked for by transcript, not by gene, so that
      ## they are those of the transcript that was chosen.
      fb <- .exonly_blocks_ok(annotation$blocks("exon", tx_ids = fb_tx))
      fb <- fb[tx_id %chin% fb_tx, .(tx_id, seqn, start, end)]
      fb_genes <- sel[tx_id %chin% unique(fb$tx_id), gene]
    }
    ## a gene that is not rescued goes on with the blocks it has: .exonly_partition() drops it and says why
    b <- rbind(prim[tx_id %chin% setdiff(sel$tx_id, fb$tx_id), .(tx_id, seqn, start, end)], fb)
    b <- merge(b, sel[, .(tx_id, gene, gi)], by = "tx_id")[, .(gi, gene, seqn, start, end)]
  } else {
    b <- data.table::data.table(gi = integer(), gene = character(), seqn = character(),
                                start = integer(), end = integer())
  }

  out <- .exonly_partition(b, chroms = chroms, min_blocks = min_blocks)
  cnt <- attr(out, "counts"); data.table::setattr(out, "counts", NULL)
  dropped <- data.table::rbindlist(list(
    data.table::data.table(gene = absent, reason = "not_in_annotation"),
    attr(out, "dropped_genes")))
  data.table::setattr(out, "dropped_genes", NULL)

  off_g <- dropped[reason == "off_contig", gene]
  n_lost <- if (length(off_g)) sel[gene %chin% off_g & seqn %chin% omitted, .N] else 0L
  .exonly_report_omitted(omitted, n_lost, data.table::uniqueN(out$gene))
  ## A genome that names its chromosomes otherwise (2L in the fly, roman numerals in the worm) would lose
  ## most of its genes.
  if (derived && length(off_g) > 0.1 * nrow(sel)) {
    lost <- sel[gene %chin% off_g, .N, by = seqn]
    data.table::setorder(lost, -N)
    warning("exonly_features(): ", length(off_g), " of ", nrow(sel), " gene(s) are left out because their ",
            "contig is not a number or X, Y, Z, W (", paste(utils::head(lost$seqn, 6L), collapse = ", "),
            "). If these are chromosomes, name the ones to use: exonly_features(chroms = ).", call. = FALSE)
  }
  if (!nrow(out))
    .exonly_no_rows(genes, if (is.null(genes)) NULL else setdiff(genes, absent), dropped)
  .exonly_report_absent(absent)

  ## Genes in the result that were built from whole exons and not from coding blocks.
  n_fb <- if (length(fb_genes)) sum(unique(out$gene) %chin% fb_genes) else 0L
  if (verbose) {
    if (n_fb > 0L)
      message("exonly_features(): ", n_fb, " of ", data.table::uniqueN(out$gene),
              " gene(s) have a single-block CDS, so their TRANSCRIPT EXONS were used instead and ",
              "those \"exons\" include UTRs -- a different definition from the other genes, and ",
              "not what a cDNA transgene carries. Say so in any methods sentence; ",
              "attr(ft, \"exonly_genes\")$rule marks them.")
    if (nrow(coll) > 0L)
      message("exonly_features(): ", nrow(coll), " gene symbol(s) have protein-coding transcripts ",
              "on more than one contig (e.g. ",
              paste(utils::head(coll$gene, 4L), collapse = ", "),
              "). One transcript per SYMBOL is chosen, so the other locus is not represented. ",
              "The full list is attr(ft, \"exonly_collisions\").")
  }
  ## The next step only changes the numbers in `id`, so the table is checked before it.
  if (validate) .exonly_check_partition(out)
  gtab <- .exonly_gene_table(sel, out, rule, fb_genes)
  out <- .exonly_renumber(out, gtab, exon_numbering)
  out <- .exonly_exon_numbers(out, gtab, annotation)
  .exonly_stamp(out, annotation, rule, c(cnt, fallback = as.integer(n_fb)),
                gtab, dropped, coll)
}

## The number of the transcript's exon that each exon row lies in, in transcription order. `id` cannot
## give it: under rule = "cds" it counts coding blocks, and a transcript often begins with exons that
## have no coding sequence. So the whole exons of the chosen transcript are asked for by its id.
##
## NA where the source does not know the exons, and for a row that no single exon contains.
.exonly_exon_numbers <- function(out, gtab, annotation) {
  n <- rep(NA_integer_, nrow(out))
  if (nrow(out) && isTRUE(annotation$exons) && !is.null(gtab) && nrow(gtab)) {
    ex <- .exonly_blocks_ok(annotation$blocks("exon", tx_ids = gtab$tx_id))
    ex <- ex[tx_id %chin% gtab$tx_id]
    if (nrow(ex)) {
      gi <- match(ex$tx_id, gtab$tx_id)
      ## transcription order: left to right, and right to left on the minus strand
      minus <- gtab$strand[gi] %in% "-"
      o <- order(gi, ifelse(minus, -ex$start, ex$start))
      ex <- ex[o]; gi <- gi[o]
      rank <- sequence(rle(gi)$lengths)
      ## then left to right within a gene, to find the exon that holds a row. All genes are put on one
      ## number line: the gene's place in the table, times a number larger than any coordinate.
      o <- order(gi, ex$start); ex <- ex[o]; gi <- gi[o]; rank <- rank[o]
      i <- which(out$cls == "exon"); go <- match(out$gene[i], gtab$gene)
      j <- findInterval(go * 1e10 + out$start[i], gi * 1e10 + ex$start)
      ok <- !is.na(go) & j > 0L
      ok[ok] <- gi[j[ok]] == go[ok] & ex$end[j[ok]] >= out$end[i[ok]]
      n[i[ok]] <- rank[j[ok]]
    }
  }
  data.table::set(out, j = "exon_number", value = n)
  out
}

## One row per gene in the result, in the result's order. That is also the order of `sel`.
.exonly_gene_table <- function(sel, out, rule, fb_genes) {
  if (!nrow(out)) return(.exonly_no_gene_table())
  g <- sel[gene %chin% unique(out$gene),
           .(gene, seqn, strand, tx_id, cds_bp = as.integer(bp), blocks = nblocks)]
  ## exonly_gene_report() looks for these strings, and users filter on them.
  g[, rule := if (identical(rule, "cds"))
                data.table::fifelse(gene %chin% fb_genes,
                                    "transcript exons (fallback)", "coding blocks")
              else "transcript exons"]
  sp <- out[, .(s = min(start), e = max(end)), by = gene]
  g[sp, on = "gene", c("s", "e") := .(i.s, i.e)]
  g[]
}

.exonly_no_gene_table <- function()
  data.table::data.table(gene = character(), seqn = character(), strand = character(),
                         tx_id = character(), cds_bp = integer(), blocks = integer(),
                         rule = character(), s = integer(), e = integer())

.exonly_no_collisions <- function()
  data.table::data.table(gene = character(), n_contigs = integer(), contigs = character())

## `chroms` leaves out standard contigs that this annotation has.
.exonly_report_omitted <- function(omitted, n_lost, n_kept) {
  if (!length(omitted)) return(invisible(NULL))
  warning("exonly_features(): chroms omits ", length(omitted),
          " standard contig(s) of this annotation (",
          paste(utils::head(omitted, 6L), collapse = ", "), "), so ", n_lost, " of the ",
          n_lost + n_kept, " gene(s) it would otherwise yield are not in the result. Pass ",
          "chroms = NULL to derive the standard contigs from the annotation itself, or say in ",
          "the methods which contigs the table covers -- every \"n of N genes\" figure is ",
          "relative to this N.", call. = FALSE)
  invisible(NULL)
}

## Some of the symbols asked for are not in the annotation.
.exonly_report_absent <- function(absent) if (length(absent))
  warning("exonly_features(): not in this annotation, so not in the result: ",
          paste(utils::head(absent, 5L), collapse = ", "),
          if (length(absent) > 5L) paste0(" and ", length(absent) - 5L, " more"),
          ". Check the spelling; symbols are case-sensitive.", call. = FALSE)

## The result has no rows. If the annotation has none of the symbols it is a mistake, hence an error; if
## the rule removes them it is an answer, hence a warning.
.exonly_no_rows <- function(genes, present, dropped) {
  if (is.null(genes))
    stop("no gene is left, although the annotation has some: ",
         paste(dropped[, .N, by = reason][, sprintf("%d %s", N, reason)], collapse = ", "),
         ". `too_few_blocks` is a gene with a single exon, which has no intron to compare with; `off_contig` one on a ",
         "contig that is not in `chroms`.", call. = FALSE)
  if (length(genes) && !length(present))
    stop("none of the ", length(genes), " gene symbol(s) asked for (",
         paste(utils::head(genes, 5L), collapse = ", "), ") has any block in this annotation. ",
         "Check the species and release, and that the symbols are spelled as this annotation ",
         "spells them (it is case-sensitive: ANKRD23 and Ankrd23 are different genes here).",
         call. = FALSE)
  if (length(present)) {
    why <- dropped[gene %chin% present, .N, by = reason]
    ## At most five symbols are named, to keep the message readable.
    nm <- paste(utils::head(present, 5L), collapse = ", ")
    if (length(present) > 5L) nm <- paste0(nm, ", and ", length(present) - 5L, " more")
    warning("exonly_features(): all ", length(present), " of the gene symbol(s) asked for (", nm,
            ") are in this annotation but removed by the rule (",
            paste(sprintf("%s: %d", why$reason, why$N), collapse = "; "),
            "), so 0 rows are returned. attr(, \"exonly_dropped\") names them all. A gene with a single exon ",
            "has no intron to compare with and cannot be screened.", call. = FALSE)
  }
  invisible(NULL)
}

.exonly_stamp <- function(out, annotation, rule, counts, genes, dropped, collisions) {
  data.table::setattr(out, "exonly", list(source = annotation$source, genome = annotation$genome,
                                          release = annotation$release, rule = rule,
                                          dropped = counts))
  data.table::setattr(out, "exonly_genes", genes)
  data.table::setattr(out, "exonly_dropped", dropped)
  data.table::setattr(out, "exonly_collisions", collisions)
  out
}


## Numbers the exons and introns of minus-strand genes in transcription order. Only `id` changes: the rows
## stay in chromosome order, so such a gene reads En, I(n-1), ..., E1 down the table.
##
## The new number is max - k + 1 within a gene and class; the maximum is n for exons, n - 1 for introns.
.exonly_renumber <- function(out, gtab, exon_numbering) {
  if (exon_numbering != "biological" || !nrow(out)) return(out)
  if (is.null(gtab) || !nrow(gtab) || !"strand" %in% names(gtab)) return(out)
  minus <- gtab$gene[gtab$strand == "-"]
  if (!length(minus)) return(out)
  i <- which(out$gene %chin% minus)
  if (!length(i)) return(out)
  k <- as.integer(sub("^[EI]", "", out$id[i]))
  key <- paste0(out$gene[i], out$cls[i])
  n <- stats::ave(k, key, FUN = max)
  data.table::set(out, i, "id", paste0(substr(out$id[i], 1L, 1L), n - k + 1L))
  out
}
