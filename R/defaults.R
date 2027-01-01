## =================================================================================================
## defaults.R: every setting of the two screens, once, with its reason.
##
## exonly_defaults() shows this list to a reader and .exonly_default() looks up the same entry for the code,
## so that the two cannot drift apart. The screens must not write any of these values as a literal.
## =================================================================================================

## One entry per setting: `value` is what the code gets, `shown` what the table prints, then the status and
## the reason.
.exonly_defaults_spec <- function() list(
  transgene = list(
    list(parameter = "min_cuts", value = 100L, shown = "100", status = "pre-specified",
         reason = paste("four counts of about 100 make the interval of a 1.5-fold difference",
                        "exclude 1, i.e. one extra cDNA copy is detectable; the argument needs",
                        "all four counts, not the two exonic ones")),
    list(parameter = "n_windows", value = 12L, shown = "12", status = "pre-specified",
         reason = paste("enough windows to see the shape of sd against se, few enough that each",
                        "holds ~1,000 genes")),
    list(parameter = "top_k", value = 10L, shown = "10", status = "pre-specified",
         reason = "a shortlist fixed in size before looking, so that step 1 ranks and never decides"),
    list(parameter = "max_excess", value = 0.15, shown = "0.15", status = "amended",
         reason = paste("the largest excess scatter A at which two samples are regarded as",
                        "comparable. The larger A is, the further a transgene must raise the odds",
                        "ratio to be among the candidates; up to this value a rise of about 2.5-fold",
                        "is enough for most genes. It does not touch a call, only what the absence of",
                        "one means. How strong a signal must be is a choice, not a measurement")),
    list(parameter = "length_quantile", value = 0.99, shown = "0.99", status = "amended",
         reason = paste("an intron counts as long when 99% of the fragments of the pair are no longer",
                        "than it. A shorter limit lets genomic DNA in, a longer one throws away the",
                        "evidence of genes whose introns are short. The 1% that is longer is why the",
                        "share is compared with the other genes' and not with zero")),
    list(parameter = "p_background", value = 0.05, shown = "0.05, times the number of genes",
         status = "amended",
         reason = paste("the exon-joining share against all other genes of the same sample; a",
                        "conventional level after multiplying by the number of genes tested")),
    list(parameter = "p_control", value = 0.01, shown = "0.01", status = "amended",
         reason = paste("the exon-joining share against the same gene in the control. Ten candidates",
                        "are tested and each has already passed the first test, so it is not",
                        "multiplied; 0.01 rather than 0.05 for that reason")),
    list(parameter = "z_interval", value = 1.96, shown = "1.96", status = "structural",
         reason = paste("the normal deviate the lo/hi columns are computed with. 1.96 and",
                        "qnorm(0.975) = 1.95996398 differ in the sixth decimal, which is too",
                        "small to see and too large to leave undeclared, so the constant is a",
                        "named setting rather than a literal typed into each formula -- and it is",
                        "set once, so the two sides cannot disagree"))),
  knockout = list(
    list(parameter = "flank", value = 150L, shown = "150", status = "amended",
         reason = paste("base pairs added to a coding exon on either side to make its window. An exon alone",
                        "often holds too few cut sites to show that they are gone, and a deletion takes",
                        "some of the DNA around the exon with it; a much wider window reaches past a short",
                        "deletion and dilutes it. Fixed after the windows had been tried at several widths",
                        "on known knockouts")),
    list(parameter = "grid", value = 25L, shown = "25", status = "structural",
         reason = paste("the windows are laid on a grid of this many base pairs, their ends moved outward to",
                        "it, so that a window, the rest of its gene and the bins of step 2 are sums over the",
                        "same cells and cannot disagree at an edge")),
    list(parameter = "min_rest", value = 100L, shown = "100", status = "pre-specified",
         reason = paste("the cut sites the rest of a gene must hold in each sample. A window is compared",
                        "with it, and a reference of a few cut sites is no reference; the same number the",
                        "four counts of a gene must reach on the transgene side. A gene that holds fewer,",
                        "as one that is deleted whole does, is compared with the DNA within `near` of it",
                        "on either side, which must hold as many")),
    list(parameter = "half", value = 0.5, shown = "0.5", status = "pre-specified",
         reason = paste("a window counts as lost when less than half of its cut sites are left. It is a",
                        "stated detection limit and not a fitted value: a deletion carried by more than",
                        "half of the cells takes more than half of the cut sites. The same half is used",
                        "for the background and for the bins of the stretch in step 2")),
    list(parameter = "conf", value = 0.95, shown = "0.95, the tail divided by the number of windows",
         status = "pre-specified",
         reason = paste("the level of the exact interval of the odds ratio. A window with a handful of cut",
                        "sites in the control and none in the test sample has an odds ratio of zero and",
                        "says nothing, and among all windows of a genome there are thousands of those;",
                        "dividing the tail by the number of windows tested is what keeps them out")),
    list(parameter = "top_k", value = 10L, shown = "10", status = "pre-specified",
         reason = paste("how many genes step 1 may pass on, the same number as on the transgene side.",
                        "Between two samples that differ much, many windows are significantly below",
                        "half; a knockout should be among the most certain of them")),
    list(parameter = "near", value = 25000L, shown = "25,000", status = "amended",
         reason = paste("how far on either side of a window its background is taken from. Far enough that",
                        "the median bin is ordinary DNA and not the peak the window sits in or the",
                        "deletion itself, near enough to follow the local level. Fixed after other ways",
                        "of taking the background had been tried on known knockouts")),
    list(parameter = "background_bin", value = 500L, shown = "500", status = "amended",
         reason = paste("the width of the bins whose median is the background. The median of bins this",
                        "wide is what DNA without a peak yields; set together with `near`")),
    list(parameter = "long", value = 3000L, shown = "3,000", status = "amended",
         reason = paste("the length from which a stretch of depleted bins is taken as missing DNA. A peak",
                        "that weakens lowers the cut sites over its own width, about a kilobase, and",
                        "leaves the DNA beside it alone; a deletion lowers everything it covers. Set",
                        "between what pairs without a knockout showed and what known deletions showed,",
                        "after both had been seen, so its record on those is self-consistency. A region",
                        "of open chromatin this long that closes as a whole is not told apart")),
    list(parameter = "stretch_bin", value = 200L, shown = "200", status = "amended",
         reason = "the width of the bins the stretch is made of; set together with `long`"),
    list(parameter = "stretch_min_cuts", value = 10L, shown = "10", status = "amended",
         reason = paste("the control cut sites a bin needs to be judged. With fewer, a bin that is empty",
                        "and one that is merely shallow cannot be told apart, and the stretch ends there")),
    list(parameter = "stretch_reach", value = 6000L, shown = "6,000", status = "structural",
         reason = "how far on either side of a window the stretch is followed; twice `long`"),
    list(parameter = "track_bin", value = 100L, shown = "100", status = "structural",
         reason = paste("the width of the bins the genome-wide track of cut sites is kept at. The",
                        "background bins and the bins of the stretch are sums over it")))
)

## The value of one setting. An unknown name is an error: a NULL default would only surface as a missing
## argument several calls later.
.exonly_default <- function(side, parameter) {
  sp <- .exonly_defaults_spec()
  if (!side %in% names(sp))
    stop("exonly_defaults() has no \"", side, "\" side; it has ",
         paste(names(sp), collapse = ", "), ".", call. = FALSE)
  rows <- sp[[side]]
  hit <- vapply(rows, function(r) identical(r$parameter, parameter), TRUE)
  if (!any(hit))
    stop("no \"", parameter, "\" setting on the ", side, " side. exonly_defaults(\"", side,
         "\") lists: ", paste(vapply(rows, function(r) r$parameter, ""), collapse = ", "), ".",
         call. = FALSE)
  rows[[which(hit)[1]]]$value
}

#' The settings of the two screens, with the reason for each
#'
#' Every setting is listed with its reason and with whether it was fixed before or after the data were seen: a
#' value fixed in advance is worth more than one chosen after looking at the data it is applied to.
#'
#' @param which `"transgene"` or `"knockout"`.
#' @return A `data.table` with `parameter`, `value` (as text), `status` and `reason`.
#' @details `status` is one of:
#'   * `pre-specified`: fixed before the result was seen, for a reason that does not depend on it.
#'   * `amended`: fixed or changed after the rule had been tried against a known answer, so that the data it
#'     was tried on have shaped it.
#'   * `structural`: not a choice to tune; changing it changes what is computed.
#'
#' **The transgene screen has four `amended` settings**, the whole of step 2 and the limit on the excess
#' scatter: `max_excess`, `length_quantile`, `p_background` and `p_control`. They were fixed after the rule had
#' been tried on pairs whose transgene was known, so its record on those pairs describes them and is not an
#' independent measurement of its accuracy.
#'
#' **The knockout screen has six `amended` settings**: the width of the window (`flank`), how the background
#' is taken (`near`, `background_bin`) and the stretch of step 2 (`long`, `stretch_bin`, `stretch_min_cuts`).
#' They were fixed after the rule had been tried on pairs whose knockout was known and on pairs without one,
#' so its record on those pairs is not an accuracy either. What is stated in advance is the detection limit:
#' more than half of a window's cut sites must be gone (`half`).
#'
#' Every default argument of the two screens is read from this table, so a setting cannot be changed here and
#' left behind in the code.
#' @examples
#' exonly_defaults("knockout")[, c("parameter", "value", "status")]
#' @export
exonly_defaults <- function(which = c("transgene", "knockout")) {
  which <- match.arg(which)
  rows <- .exonly_defaults_spec()[[which]]
  data.table::data.table(
    parameter = vapply(rows, function(r) r$parameter, ""),
    value     = vapply(rows, function(r) r$shown, ""),
    status    = vapply(rows, function(r) r$status, ""),
    reason    = vapply(rows, function(r) r$reason, ""))
}
