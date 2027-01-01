## =================================================================================================
## genes.R: the four counts of each gene, the odds ratio and the score.
##
## The counts are made numeric before they are summed and multiplied. As integers the product of two large
## counts overflows to NA, and the gene is lost from the calibration and the ranking with only a warning.
## =================================================================================================

## The confidence level whose normal deviate is `k`: exonly_odds_ratio() takes a level, the tables use 1.96.
.exonly_conf_of_k <- function(k) {
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k <= 0)
    stop("the interval constant must be one positive number; got a ",
         paste(class(k), collapse = "/"), " of length ", length(k),
         ". The default is 1.96; for another level pass qnorm(1 - (1 - conf)/2).", call. = FALSE)
  2 * stats::pnorm(k) - 1
}

## A per-feature count table that can be aggregated, or an error that names the column, the value and what to
## pass instead. `what` is the argument as the caller wrote it.
.exonly_check_counts <- function(counts, what = "counts") {
  if (is.null(counts) || !is.data.frame(counts))
    stop(what, " must be a data.frame or data.table of per-FEATURE counts with columns ",
         "gene, cls, ctrl, tg, as exonly_counts() returns. Got ", paste(class(counts), collapse = "/"), ".", call. = FALSE)
  d <- data.table::as.data.table(counts)
  nm <- names(d)
  if (all(c("wt", "ko") %in% nm) && !all(c("ctrl", "tg") %in% nm))
    stop(what, " has wt/ko and not ctrl/tg, so it is a BIN table. ",
         "The per-gene odds ratio is computed from the per-FEATURE table exonly_counts() returns.",
         call. = FALSE)
  if (any(c("exon_ctrl", "intron_ctrl") %in% nm))
    stop(what, " already has ", paste(intersect(c("exon_ctrl", "intron_ctrl"), nm), collapse = "/"),
         ", so it is a per-GENE table, not the per-feature table this aggregates. Pass the output ",
         "of exonly_counts(), or use the columns you already have with exonly_odds_ratio().",
         call. = FALSE)
  miss <- setdiff(c("gene", "cls", "ctrl", "tg"), nm)
  if (length(miss))
    stop(what, " is missing the column", if (length(miss) > 1L) "s" else "", " ",
         paste(miss, collapse = ", "), ". It needs gene, cls, ctrl, tg (and bp, for the exon_bp and intron_bp columns). ",
         "Present: ",
         paste(nm, collapse = ", "), ".", call. = FALSE)
  if (!nrow(d)) stop(what, " has no rows.", call. = FALSE)
  if (!is.character(d$gene))
    stop(what, "$gene is ", class(d$gene)[1], " and must be character. A factor compares equal to ",
         "its integer code in some joins and to its label in others, which silently splits a gene ",
         "in two.", call. = FALSE)
  if (anyNA(d$gene) || any(!nzchar(d$gene)))
    stop(what, "$gene has ", sum(is.na(d$gene) | !nzchar(d$gene)), " empty or NA entries. A gene ",
         "with no name aggregates into one pseudo-gene whose counts are the sum of all of them.",
         call. = FALSE)
  bad <- setdiff(unique(as.character(d$cls)), c("exon", "intron"))
  if (length(bad))
    stop(what, "$cls must be exactly \"exon\" or \"intron\"; found ",
         paste0("\"", utils::head(bad, 5L), "\"", collapse = ", "),
         ". The sums are taken by string comparison, so any other spelling counts as neither and ",
         "comes back as a plausible zero rather than an error.", call. = FALSE)
  for (v in c("ctrl", "tg")) {
    x <- d[[v]]
    if (!is.numeric(x))
      stop(what, "$", v, " is ", class(x)[1], " and must be numeric.", call. = FALSE)
    if (anyNA(x))
      stop(what, "$", v, " has ", sum(is.na(x)), " NA values. An NA count sums the whole gene to ",
           "NA, so it is refused here rather than appearing as a dropped gene later.", call. = FALSE)
    if (any(x < 0))
      stop(what, "$", v, " has ", sum(x < 0), " negative values; a cut-site count cannot be ",
           "negative.", call. = FALSE)
  }
  if ("id" %in% nm) {
    k <- paste(d$gene, d$id, sep = "\r")
    if (anyDuplicated(k))
      stop(what, " has ", sum(duplicated(k)), " duplicated gene/id rows, so at least one feature ",
           "would be counted twice. Two count tables rbind()ed together is the usual cause.",
           call. = FALSE)
  }
  d
}

## The contig of each gene, as given and never derived: whether it is called 11 or chr11 is a property of the
## fragment file.
.exonly_gene_contig <- function(contig, genes) {
  if (is.null(contig)) return(rep(NA_character_, length(genes)))
  if (is.character(contig) && !is.null(names(contig))) {
    m <- contig[genes]
    return(unname(as.character(m)))
  }
  if (is.data.frame(contig)) {
    cd <- data.table::as.data.table(contig)
    if (!"gene" %in% names(cd))
      stop("contig is a table without a `gene` column. Pass an exonly_features() table, or a ",
           "character vector named by gene.", call. = FALSE)
    cand <- intersect(c("chrom", "seqn", "contig", "seqnames"), names(cd))
    if (length(cand) != 1L)
      stop("contig must carry exactly one of chrom, seqn, contig, seqnames; found ",
           if (length(cand)) paste(cand, collapse = ", ") else "none", ".", call. = FALSE)
    u <- unique(cd[, c("gene", cand), with = FALSE])
    if (anyDuplicated(u$gene))
      stop("contig gives more than one ", cand, " for ", sum(duplicated(u$gene)),
           " gene(s), e.g. ", u$gene[duplicated(u$gene)][1],
           ". One gene has one contig in a feature table; restrict it first.", call. = FALSE)
    return(as.character(u[[cand]])[match(genes, u$gene)])
  }
  stop("contig must be NULL, a character vector named by gene, or a table with a gene column ",
       "and one of chrom/seqn/contig/seqnames. Got ", paste(class(contig), collapse = "/"), ".",
       call. = FALSE)
}

#' Per-gene cut-site counts, the odds ratio and the calibrated score
#'
#' Sums a per-feature count table to the four counts of each gene and adds the odds ratio with its interval
#' ([exonly_odds_ratio()]), whether the gene is testable ([exonly_powered()]), and the score
#' ([exonly_calibrate()], [exonly_score()]). It is step 1 of [exonly_screen_transgene()]. The knockout screen
#' does not use it: it counts windows ([exonly_windows()]).
#'
#' @param counts A per-feature count table, as [exonly_counts()] returns: `gene`, `cls` (`"exon"` or
#'   `"intron"`), `ctrl`, `tg`, and optionally `id` and `bp`.
#' @param min_cuts A gene is testable when all four counts reach this; see [exonly_powered()].
#' @param contig The contig of each gene, for the `chrom` column: a character vector named by gene, or a table
#'   with a `gene` column and one of `chrom`, `seqn`, `contig`, `seqnames`, such as an [exonly_features()]
#'   table. Names are taken as they are. With `NULL` (default) `chrom` is `NA`; [exonly_screen_transgene()]
#'   passes the contigs of the feature table its counts carry.
#' @param n_windows Into how many windows of `se`, with equally many genes, the calibration divides the genes.
#' @param k_interval The normal deviate the interval is computed with, 1.96 by default. For another level
#'   `conf` pass `qnorm(1 - (1 - conf)/2)`.
#' @param calibrate `NA` (the default) calibrates when there are enough testable genes, and otherwise leaves
#'   `z` at `NA` with a message. `TRUE` makes too few genes an error; `FALSE` never calibrates.
#' @return A `data.table`, one row per gene in the order of `counts`: `gene`, `chrom`, the four counts
#'   `exon_ctrl`, `intron_ctrl`, `exon_tg`, `intron_tg`, then `odds_ratio`, `se` (of its logarithm), the
#'   interval `lo` to `hi`, the score `z`, `powered` (whether the gene is testable), and `exon_bp` and
#'   `intron_bp` when `counts` carries `bp`. The calibration is `attr(, "exonly_calibration")`, `NULL` when
#'   none was fitted.
#' @details **`z` is `NA` for a gene that is not testable**, because the calibration is fitted on the testable
#'   genes only.
#'
#'   **On a small panel there is no `z`.** The calibration needs `20 * n_windows` testable genes, 240 at the
#'   default. With fewer, the odds ratio and its interval are what can be said about a gene.
#'   [exonly_screen_transgene()] stops there, because it cannot rank without `z`.
#' @seealso [exonly_counts()] for the input, [exonly_screen_transgene()], which is run on the same counts,
#'   [exonly_screen_knockout()] for the knockout side, [exonly_defaults()] for the settings.
#' @examples
#' cts <- data.frame(
#'   gene = rep(c("A", "B"), each = 3),
#'   id   = rep(c("E1", "I1", "E2"), 2),
#'   cls  = rep(c("exon", "intron", "exon"), 2),
#'   bp   = rep(c(100L, 900L, 150L), 2),
#'   ctrl = c(300L, 900L, 400L, 500L, 800L, 300L),
#'   tg   = c(900L, 950L, 1200L, 480L, 760L, 290L))
#' exonly_genes(cts, min_cuts = 100L, calibrate = FALSE)
#' @export
exonly_genes <- function(counts,
                         min_cuts = .exonly_default("transgene", "min_cuts"),
                         contig = NULL,
                         n_windows = .exonly_default("transgene", "n_windows"),
                         k_interval = .exonly_default("transgene", "z_interval"),
                         calibrate = NA) {
  d <- .exonly_check_counts(counts, "counts")
  if (!is.numeric(min_cuts) || length(min_cuts) != 1L || is.na(min_cuts) || min_cuts < 1)
    stop("min_cuts must be one number >= 1; the default is 100.", call. = FALSE)
  if (!(is.logical(calibrate) && length(calibrate) == 1L))
    stop("calibrate must be TRUE, FALSE or NA.", call. = FALSE)
  conf <- .exonly_conf_of_k(k_interval)
  has_bp <- "bp" %in% names(d)

  ## numeric before the sums and the product; see the head of the file
  ex <- d$cls == "exon"
  g <- data.table::data.table(
    gene        = d$gene,
    ec          = as.numeric(d$ctrl) * ex,
    ic          = as.numeric(d$ctrl) * !ex,
    et          = as.numeric(d$tg) * ex,
    it          = as.numeric(d$tg) * !ex,
    eb          = if (has_bp) as.numeric(d$bp) * ex else 0,
    ib          = if (has_bp) as.numeric(d$bp) * !ex else 0)
  a <- g[, list(exon_ctrl = sum(ec), intron_ctrl = sum(ic),
                exon_tg = sum(et), intron_tg = sum(it),
                exon_bp = sum(eb), intron_bp = sum(ib)), by = "gene"]

  st <- exonly_odds_ratio(a$exon_ctrl, a$intron_ctrl, a$exon_tg, a$intron_tg, conf = conf)
  out <- data.table::data.table(
    gene = a$gene, chrom = .exonly_gene_contig(contig, a$gene),
    exon_ctrl = a$exon_ctrl, intron_ctrl = a$intron_ctrl,
    exon_tg = a$exon_tg, intron_tg = a$intron_tg,
    odds_ratio = st$odds_ratio, se = st$se, lo = st$lo, hi = st$hi,
    z = NA_real_,
    powered = exonly_powered(a$exon_ctrl, a$intron_ctrl, a$exon_tg, a$intron_tg,
                             min_cuts = min_cuts))
  if (has_bp) {
    data.table::set(out, j = "exon_bp", value = a$exon_bp)
    data.table::set(out, j = "intron_bp", value = a$intron_bp)
  }

  cal <- NULL
  if (!isFALSE(calibrate)) {
    use <- out$powered & is.finite(out$se) & is.finite(out$odds_ratio) & out$odds_ratio > 0
    enough <- sum(use) >= 20L * as.integer(n_windows)
    if (enough || isTRUE(calibrate)) {
      cal <- exonly_calibrate(out$se[use], log(out$odds_ratio[use]), n_windows = n_windows)
      data.table::set(out, i = which(use), j = "z",
                      value = exonly_score(log(out$odds_ratio[use]), out$se[use], cal))
    } else {
      message(sprintf(paste("exonly_genes(): %d testable gene(s), fewer than the %d the",
                            "calibration needs for %d windows, so z is NA. The odds ratio and its",
                            "interval are the per-gene statement; z is a genome-scale one."),
                      sum(use), 20L * as.integer(n_windows), as.integer(n_windows)))
    }
  }
  data.table::setattr(out, "exonly_calibration", cal)
  out[]
}
