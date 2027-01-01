## =================================================================================================
## screen-transgene.R: the blind two-step transgene screen.
##
## Step 1 ranks and decides nothing. Among genes without a transgene the log odds ratio scatters with
## sd = A + B * se: se is the counting error, and A, the excess scatter, is what is left when se is zero.
## z = log(odds ratio) / (A + B * se), and the `top` highest go on. No P value is read off z, because its
## tail is heavier than a normal one. A describes the pair of samples and not a gene, so it never decides a
## call: it decides what the absence of a call means.
## Step 2 decides, on fragments that join two exons across an intron longer than the fragments of this pair
## (exon-pairs.R). A gene is called when their share is higher than in the other genes of the same sample
## and higher than in the same gene of the control.
## =================================================================================================

#' The blind two-step transgene screen
#'
#' Step 1 ranks every testable gene by how far its odds ratio lies outside the scatter of the genes
#' without a transgene, and passes the `top` genes on. Step 2 asks of each whether the transgenic sample
#' holds a copy of it without introns. Nothing in either step is told which gene carries the transgene.
#'
#' @param counts A per-feature count table, as [exonly_counts()] returns.
#' @param exon_pairs The fragments with both ends in exons, tallied by [exonly_counts()] in the same
#'   pass when it is called with `exon_pairs = TRUE`. By default they are read off `counts`, where that
#'   call attached them. For a count table read back from a CSV, pass `list(pairs = , lengths = )` with
#'   the two tables written beside it.
#' @param top How many genes step 1 passes on. Fixed before looking, so that step 1 ranks and never
#'   decides.
#' @param min_cuts,n_windows Settings of step 1; see [exonly_genes()].
#' @param max_excess The largest excess scatter `A` at which the two samples are regarded as comparable.
#'   Above it a gene that is not called gets `"no conclusion"` instead of `"not detected"`. A call does
#'   not depend on it.
#' @param length_quantile,p_background,p_control Settings of step 2; see [exonly_joined()]. A gene is
#'   called when both P values are below their limits.
#' @param k_interval The constant the odds ratio's interval is computed with.
#' @param contig The contig of each gene, as in [exonly_genes()]. By default from the feature table that
#'   `counts` carries.
#' @param gene A gene to report whatever its rank, or `NULL`. Step 2 is read for it as for a candidate and it
#'   has a figure of its own, but it is called only if step 1 passed it on, like every other gene.
#' @param truth The gene known to carry the transgene, if there is one. **No step reads it**: it is
#'   recorded, and [exonly_screen_figures()] colours it.
#' @return An object of class `exonly_screen`: a named list of `data.table`s, with `$result` (the answer,
#'   one row per candidate in the order of the ranking, and `gene`), `$genes` (every gene, from [exonly_genes()]),
#'   `$calibration` (the windows `A` and `B` were fitted on), `$joined` (every gene, from
#'   [exonly_joined()]), `$fragments` (the fragments of the genes in `$result` by pair of exons) and
#'   `$features` (their rows of `counts`). [exonly_write()] writes them and [exonly_screen_figures()] draws them.
#' @details **The verdict**, one per candidate:
#'   * `"TRANSGENE"`: both tests passed.
#'   * `"not detected"`: not passed, in a pair of samples that is comparable (`A <= max_excess`).
#'   * `"no conclusion"`: not passed, and the samples are not comparable: a real transgene could have
#'     been lost in the scatter. A better matched control is needed.
#'
#'   A gene that is not among the candidates stands as `"not detected"` or `"no conclusion"` on the same
#'   terms.
#'
#'   **A gene named with `gene`** that is not among the candidates has a row of its own after theirs, with its
#'   own rank. Its two P values are those of step 2 and may be below their limits; it is not called all the
#'   same, because the ranking did not pass it on. The rank is `NA` where the gene is not testable, one of its
#'   four counts being below `min_cuts`. It changes no other row.
#'
#'   **The columns of `$result`.** `rank` and `gene`; `odds_ratio` with its interval, `lo` to `hi`, the
#'   counting error `se` of its logarithm, and `z` (see [exonly_genes()]); `joined_ctrl` and `joined_tg`,
#'   the exon-joining fragments of each sample; `exonic_ctrl` and `exonic_tg`, the fragments they are a share
#'   of; `undecided_ctrl` and `undecided_tg`, fragments that join two exons across less intron than the limit
#'   and are left out of both counts; `p_background`, already multiplied by the number of genes tested, and
#'   `p_control` (see [exonly_joined()]; both are `NA` for a gene with fragments in one sample only or in
#'   neither); `long_intron`, whether the introns of the gene together are at least as long as the limit; and
#'   `verdict`.
#'
#'   **What "not detected" assumes.** The construct must be a cDNA, present in the cell as DNA, of the
#'   same species as the genome, and the introns of the gene together must be at least as long as the limit.
#'   `long_intron` says whether the last holds: where it is `FALSE` no fragment could have been counted,
#'   whatever the sample contains.
#'
#'   **What a call cannot exclude.** An animal can have a copy of a gene without introns by nature. The
#'   second test removes one that both samples have; one that only the transgenic sample has cannot be
#'   told from a construct.
#' @seealso [exonly_counts()], [exonly_joined()], [exonly_genes()], [exonly_write()],
#'   [exonly_screen_figures()]; [exonly_screen_knockout()] for the knockout side.
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' counts <- exonly_counts(exonly_fragments(ex$control), exonly_fragments(ex$transgenic), ft,
#'                         exon_pairs = TRUE)
#' s <- exonly_screen_transgene(counts)
#' s
#' s$result[1:3, c("rank", "gene", "odds_ratio", "joined_tg", "exonic_tg", "verdict")]
#' @export
exonly_screen_transgene <- function(counts, exon_pairs = attr(counts, "exonly_pairs", exact = TRUE),
                                    top = .exonly_default("transgene", "top_k"),
                                    min_cuts = .exonly_default("transgene", "min_cuts"),
                                    n_windows = .exonly_default("transgene", "n_windows"),
                                    max_excess = .exonly_default("transgene", "max_excess"),
                                    length_quantile = .exonly_default("transgene", "length_quantile"),
                                    p_background = .exonly_default("transgene", "p_background"),
                                    p_control = .exonly_default("transgene", "p_control"),
                                    k_interval = .exonly_default("transgene", "z_interval"),
                                    contig = NULL, gene = NULL, truth = NULL) {
  force(exon_pairs)
  ## read while the table still has the attributes exonly_counts() gave it
  cm <- if (is.data.frame(counts)) attr(counts, "exonly_count", exact = TRUE) else NULL
  src <- .exonly_source(cm$control, cm$test, if (is.data.frame(counts)) attr(counts, "exonly", exact = TRUE) else NULL)
  if (!is.null(attr(counts, "exonly_windows", exact = TRUE)))
    stop("these are the windows of a knockout screen: exonly_screen_knockout() takes them.", call. = FALSE)
  ## the contig of each gene, from the feature table the counts carry
  if (is.null(contig) && is.data.frame(tab <- attr(counts, "exonly_genes", exact = TRUE))) contig <- stats::setNames(as.character(tab$seqn), tab$gene)
  d0 <- .exonly_check_counts(counts, "counts")
  if (is.null(exon_pairs))
    stop("step 2 needs the fragments that join two exons, and this count table does not carry them. ",
         "Count with exonly_counts(..., exon_pairs = TRUE), or pass exon_pairs = <what that call ",
         "attached, attr(, \"exonly_pairs\")> for a table read back from a file. exonly_genes() does ",
         "step 1 on the counts alone.", call. = FALSE)
  .exonly_check_pairs(exon_pairs)
  if (!all(c("id", "bp") %in% names(d0)))
    stop("the transgene screen needs the id and bp columns of the count table, which exonly_counts() returns.", call. = FALSE)
  if (!is.numeric(top) || length(top) != 1L || is.na(top) || top < 1)
    stop("top must be one whole number >= 1.", call. = FALSE)
  top <- as.integer(top)
  prob <- function(v, what) if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0 || v >= 1)
    stop(what, " must be one number between 0 and 1.", call. = FALSE)
  prob(p_background, "p_background"); prob(p_control, "p_control")
  if (!is.numeric(max_excess) || length(max_excess) != 1L || is.na(max_excess) || max_excess <= 0)
    stop("max_excess must be one number above 0.", call. = FALSE)
  for (k in c("gene", "truth")) { v <- get(k)
    if (!is.null(v) && !identical(v, NA_character_) && (!is.character(v) || length(v) != 1L || !v %in% d0$gene))
      stop(.exonly_no_gene(v, "counts", k), call. = FALSE) }
  if (!is.null(gene) && is.na(gene)) gene <- NULL
  if (!all(unique(exon_pairs$pairs$gene) %in% d0$gene))
    stop("exon_pairs has genes that counts does not: the two are not from one counting pass.", call. = FALSE)

  ## ---- step 1 -----------------------------------------------------------------------------------
  g <- exonly_genes(d0, min_cuts = min_cuts, contig = contig, n_windows = n_windows,
                    k_interval = k_interval, calibrate = TRUE)
  cal <- attr(g, "exonly_calibration", exact = TRUE)
  d <- g[g$powered & is.finite(g$z)]
  if (nrow(d) < top)
    stop("step 1 has ", nrow(d), " testable gene(s) and `top` is ", top, ": lower top, or min_cuts ",
         "(", min_cuts, ") if the pair is shallow.", call. = FALSE)
  data.table::setorderv(d, "z", order = -1L)
  short <- d[seq_len(top)]; rank <- seq_len(top)
  comparable <- cal$A <= max_excess
  ## a gene of interest outside the candidates: a row after theirs, with its own rank, NA where it is not testable
  if (!is.null(gene) && !gene %in% short$gene) {
    at <- match(gene, g$gene)                                 # outside `[`: inside it `gene` is the column
    short <- rbind(short, g[at]); rank <- c(rank, match(gene, d$gene))
  }

  ## ---- step 2 -----------------------------------------------------------------------------------
  j <- exonly_joined(exon_pairs, length_quantile = length_quantile)
  limit <- attr(j, "limit")
  r <- j[match(short$gene, j$gene)]
  n0 <- function(v) ifelse(is.na(v), 0L, v)                   # a candidate without such a fragment has no row in j
  called <- rank %in% seq_len(top) & !is.na(r$p_background) & r$p_background < p_background & r$p_control < p_control
  ft <- d0[order(match(d0$gene, short$gene))][seq_len(sum(d0$gene %chin% short$gene))]
  ## the most intron that two exons of the gene can have between them: all of its introns
  intron <- vapply(short$gene, function(x) sum(as.numeric(ft$bp[ft$gene == x & ft$cls != "exon"])), 0)
  result <- data.table::data.table(
    rank = rank, gene = short$gene,
    odds_ratio = short$odds_ratio, lo = short$lo, hi = short$hi, se = short$se, z = short$z,
    joined_ctrl = n0(r$joined_ctrl), exonic_ctrl = n0(r$exonic_ctrl),
    joined_tg = n0(r$joined_tg), exonic_tg = n0(r$exonic_tg),
    undecided_ctrl = n0(r$undecided_ctrl), undecided_tg = n0(r$undecided_tg),
    p_background = r$p_background, p_control = r$p_control, long_intron = unname(intron) >= limit,
    verdict = ifelse(called, "TRANSGENE", if (comparable) "not detected" else "no conclusion"))
  fr <- data.table::as.data.table(exon_pairs$pairs)
  fr <- fr[fr$gene %chin% short$gene]
  fr <- fr[order(match(fr$gene, short$gene))]

  .exonly_screen(
    list(result = result[], genes = g[], calibration = cal$windows, joined = j[], fragments = fr[],
         features = ft[]),
    list(kind = "transgene", label = "transgene screen", top = top, min_cuts = min_cuts,
         n_windows = n_windows, k_interval = k_interval, gene = gene, truth = truth,
         A = cal$A, B = cal$B, r2 = cal$r2, max_excess = max_excess, comparable = comparable,
         edge = short$z[top], limit = limit, length_quantile = length_quantile,
         p_background = p_background, p_control = p_control, tested = attr(j, "tested"),
         n_genes = nrow(g), n_powered = nrow(d), source = src))
}
