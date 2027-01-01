## =================================================================================================
## exon-pairs.R: fragments that join two exons, the evidence of step 2 of the transgene screen.
##
## A cDNA has no introns, so a short fragment of it can begin in one exon and end in another. Genomic DNA
## gives such a fragment only when the fragment is longer than the intron. The fragments with both ends in
## exons of a gene therefore fall in three groups:
##   both ends in one exon                        either source
##   two exons, at least `limit` bp of intron     exon-joining: a copy without introns
##   two exons, less intron than that             undecided, left out of both counts
## `limit` is the length that 99% of the fragments do not exceed, the larger of the two libraries' lengths.
## The counting is in count.R (.exonly_scan(pairs = TRUE)), in the same pass as the cut sites.
## =================================================================================================

## The tallies of the two passes as one object. `pairs` has a row per gene and pair of exons that a fragment
## joins, the same exon twice included (from == to, intron = 0); `lengths` is the number of fragments of each
## length, over every fragment read.
.exonly_make_pairs <- function(plan, ctrl, tg) {
  ft <- plan$ft; first <- plan$off[-length(plan$off)]
  ## as.data.table(list()): data.table(key = ) would be read as its own argument `key`
  one <- function(p) if (nrow(p)) p else data.table::as.data.table(list(g = integer(), key = numeric(), n = integer()))
  m <- merge(one(ctrl$pairs), one(tg$pairs), by = c("g", "key"), all = TRUE, suffixes = c("_c", "_t"))
  nf <- plan$nf[m$g]
  i <- first[m$g] + (m$key - 1) %/% nf + 1                    # the two features' rows in the feature table
  j <- first[m$g] + (m$key - 1) %% nf + 1
  bp <- ifelse(ft$cls == "exon", 0, as.numeric(ft$end - ft$start + 1L))
  cum <- cumsum(bp)                                           # intron passed up to each row; a gene's rows are one run
  zero <- function(v) ifelse(is.na(v), 0L, as.integer(v))
  structure(list(
    pairs = data.table::data.table(gene = plan$gene[m$g], from = ft$id[i], to = ft$id[j],
                                   intron = as.integer(cum[j] - cum[i]), ctrl = zero(m$n_c), tg = zero(m$n_t)),
    lengths = data.table::data.table(length = seq_along(ctrl$lengths), ctrl = ctrl$lengths, tg = tg$lengths)),
    class = "exonly_pairs")
}

.exonly_check_pairs <- function(x) {
  ok <- is.list(x) && all(c("pairs", "lengths") %in% names(x)) &&
    all(c("gene", "from", "to", "intron", "ctrl", "tg") %in% names(x$pairs)) &&
    all(c("length", "ctrl", "tg") %in% names(x$lengths))
  if (!ok)
    stop("exon_pairs must be what exonly_counts(..., exon_pairs = TRUE) attaches to its result, ",
         "attr(counts, \"exonly_pairs\"): a list of `pairs` and `lengths`.", call. = FALSE)
  invisible(x)
}

## The smallest length that a share `q` of the fragments does not exceed.
.exonly_length_at <- function(n, q) which(cumsum(n) >= q * sum(n))[1L]

#' Fragments that join two exons, gene by gene, with the two tests of the transgene screen
#'
#' A cDNA has no introns, so a short fragment of it can begin in one exon and end in another; genomic DNA
#' gives such a fragment only when it is longer than the intron between. This function counts, for every gene
#' and in both samples, the fragments that join two exons across a long intron, and tests the share they make
#' up. It is step 2 of [exonly_screen_transgene()], for all genes and not only the candidates.
#'
#' @param exon_pairs What [exonly_counts()] attaches to its result with `exon_pairs = TRUE`:
#'   `attr(counts, "exonly_pairs")`.
#' @param length_quantile An intron counts as long when no more than `1 - length_quantile` of the
#'   fragments read are longer. The larger of the two libraries' lengths is used.
#' @param limit The shortest intron that counts, in bp. `NULL` measures it, as above.
#' @return A `data.table` with one row per gene that has a fragment with both ends in exons, in either
#'   sample: `joined_ctrl`, `exonic_ctrl`, `joined_tg`, `exonic_tg` (exon-joining fragments, and all
#'   fragments that could be assigned), `undecided_ctrl`, `undecided_tg` (fragments that join two exons
#'   across less than `limit` of intron: genomic DNA can give them too, so they are left out of both
#'   counts), `p_background` and `p_control`. The limit used is `attr(, "limit")`.
#' @details `p_background` is a one-sided binomial test of the transgenic sample's share against that of
#'   all other genes of the same sample that have such a fragment in both samples, multiplied by the number
#'   of genes tested. The other genes' share
#'   is small but not zero, because the longest fragments are longer than the limit. `p_control` is
#'   Fisher's exact test, one-sided, against the same gene in the control sample. It guards against a copy
#'   without introns that the animal has by nature, which is in both samples.
#'
#'   A gene with fragments in one sample only is reported and not tested.
#' @seealso [exonly_screen_transgene()], [exonly_counts()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' counts <- exonly_counts(exonly_fragments(ex$control), exonly_fragments(ex$transgenic), ft,
#'                         exon_pairs = TRUE)
#' j <- exonly_joined(attr(counts, "exonly_pairs"))
#' attr(j, "limit")
#' j[j$gene == ex$transgene, ]
#' @export
exonly_joined <- function(exon_pairs, length_quantile = .exonly_default("transgene", "length_quantile"),
                          limit = NULL) {
  .exonly_check_pairs(exon_pairs)
  if (!is.numeric(length_quantile) || length(length_quantile) != 1L || is.na(length_quantile) ||
      length_quantile <= 0.5 || length_quantile >= 1)
    stop("length_quantile must be one number between 0.5 and 1, e.g. 0.99.", call. = FALSE)
  if (is.null(limit)) {
    n <- exon_pairs$lengths
    if (!sum(n$ctrl) || !sum(n$tg))
      stop("one of the two libraries has no fragment, so there is no fragment length to measure.", call. = FALSE)
    limit <- max(.exonly_length_at(n$ctrl, length_quantile), .exonly_length_at(n$tg, length_quantile))
  } else if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 1)
    stop("limit must be one length in bp, or NULL to measure it.", call. = FALSE)
  p <- data.table::as.data.table(exon_pairs$pairs)
  far <- p$intron >= limit; near <- p$intron > 0L & !far
  one <- function(v, keep) as.integer(rowsum(as.numeric(v * keep), p$gene, reorder = FALSE)[, 1L])
  out <- data.table::data.table(
    gene = unique(p$gene),
    joined_ctrl = one(p$ctrl, far), exonic_ctrl = one(p$ctrl, !near),
    joined_tg = one(p$tg, far), exonic_tg = one(p$tg, !near),
    undecided_ctrl = one(p$ctrl, near), undecided_tg = one(p$tg, near))
  ## the genes tested: those with a fragment in both samples, the undecided ones included
  t <- out$exonic_ctrl + out$undecided_ctrl > 0L & out$exonic_tg + out$undecided_tg > 0L
  k <- as.numeric(out$joined_tg); m <- as.numeric(out$exonic_tg); K <- sum(k[t]); M <- sum(m[t])
  bg <- ifelse(M > m, (K - k) / (M - m), NA_real_)
  pb <- pc <- rep(NA_real_, nrow(out))
  pb[t] <- pmin(1, stats::pbinom(k - 1, m, bg, lower.tail = FALSE)[t] * sum(t))
  jc <- as.numeric(out$joined_ctrl)[t]; nc <- as.numeric(out$exonic_ctrl)[t]
  pc[t] <- stats::phyper(k[t] - 1, k[t] + jc, m[t] + nc - k[t] - jc, m[t], lower.tail = FALSE)
  data.table::set(out, j = "p_background", value = pb)
  data.table::set(out, j = "p_control", value = pc)
  data.table::setattr(out, "limit", as.integer(limit))
  data.table::setattr(out, "tested", sum(t))
  out[]
}
