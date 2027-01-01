#' The cut-site odds ratio and its interval
#'
#' A cDNA construct has no introns, so it adds cut sites to the exons of the gene it carries and none to its
#' introns. Exonic over intronic cut sites, divided by the same in a control, therefore rises above 1. The
#' gene's own introns are the reference: dividing by them removes sequencing depth, the number of nuclei and
#' any change in the accessibility of the locus as a whole. The same ratio falls below 1 when exons are
#' deleted.
#'
#' @param exon_ctrl,intron_ctrl,exon_test,intron_test Cut-site counts. A cut site is each end of a
#'   fragment, so one fragment contributes two. Vectors of equal length, one entry per gene.
#' @param conf Confidence level of the interval (Woolf's, on the log scale).
#' @return A `data.table` with `odds_ratio`, `se` (the standard error of its logarithm) and the interval `lo`
#'   to `hi`.
#' @details With the exonic counts `Ne` and the intronic counts `Ni` of the test (`t`) and the control (`c`)
#'   sample, the odds ratio is `(Ne_t * Ni_c) / (Ni_t * Ne_c)` and
#'   `se = sqrt(1/Ne_t + 1/Ni_t + 1/Ne_c + 1/Ni_c)`.
#'
#'   The interval is narrower than the spread seen between two samples: the two ends of a fragment are not
#'   independent, and samples differ by more than counting error. [exonly_calibrate()] measures that spread,
#'   and the transgene screen ranks on it.
#' @examples
#' ## twice the exonic cut sites and the same intronic ones: the odds ratio is 2 and
#' ## se is sqrt(1/200 + 1/100 + 1/100 + 1/100) = sqrt(0.035)
#' exonly_odds_ratio(exon_ctrl = 100, intron_ctrl = 100,
#'                   exon_test = 200, intron_test = 100)
#' #>   odds_ratio        se       lo      hi
#' #> 1          2 0.1870829 1.386069 2.88586
#'
#' ## half the exonic cut sites: the ratio is 0.5, with the whole interval below 1
#' exonly_odds_ratio(100, 100, 50, 100)[, c("odds_ratio", "lo", "hi")]
#' #>   odds_ratio        lo        hi
#' #> 1        0.5 0.3225786 0.7750049
#' @export
exonly_odds_ratio <- function(exon_ctrl, intron_ctrl, exon_test, intron_test, conf = 0.95) {
  n <- c(length(exon_ctrl), length(intron_ctrl), length(exon_test), length(intron_test))
  if (length(unique(n)) != 1L) stop("the four count vectors must have the same length", call. = FALSE)
  ec <- as.numeric(exon_ctrl); ic <- as.numeric(intron_ctrl)
  et <- as.numeric(exon_test); it <- as.numeric(intron_test)
  fold <- (et * ic) / (it * ec)
  se <- sqrt(1/ec + 1/ic + 1/et + 1/it)
  if (!is.numeric(conf) || length(conf) != 1L || is.na(conf) || conf <= 0 || conf >= 1)
    stop("conf must be one number between 0 and 1, e.g. 0.95.", call. = FALSE)
  k <- stats::qnorm(1 - (1 - conf)/2)
  data.table::data.table(odds_ratio = fold, se = se,
                         lo = fold * exp(-k * se), hi = fold * exp(k * se))
}

#' Is a gene testable?
#'
#' All four counts must reach `min_cuts`. With four counts of about 100 the interval of a 1.5-fold difference,
#' which is one extra cDNA copy, excludes 1. That needs all four: where only the exonic counts are required, a
#' gene with a very short intron passes, and a handful of intronic cut sites then sets its odds ratio.
#'
#' @inheritParams exonly_odds_ratio
#' @param min_cuts The threshold, 100 by default.
#' @return A logical vector.
#' @examples
#' ## four counts exactly at the threshold pass
#' exonly_powered(100, 100, 100, 100)            # TRUE
#'
#' ## no exonic depth makes up for an intron too shallow to be the reference
#' exonly_powered(10000, 10000, 10000, 99)       # FALSE
#' @export
exonly_powered <- function(exon_ctrl, intron_ctrl, exon_test, intron_test, min_cuts = 100L)
  pmin(exon_ctrl, intron_ctrl, exon_test, intron_test) >= min_cuts

#' Measure how far the odds ratio scatters when nothing is modified
#'
#' The odds ratio of a gene that carries nothing scatters about 1, more than Woolf's standard error predicts.
#' The genes are split into windows of `se` with equally many genes, and a straight line is fitted to the
#' spread observed in each: `sd(log odds ratio) = A + B * se`.
#'
#' **A and B are properties of the pair of samples, not of the method.** `B` is the part of the scatter that
#' counting error explains. `A` is the excess scatter, what is left when the counting error is zero: whatever
#' differs between the two samples themselves, their biology or the preparation of the libraries, which the
#' data do not tell apart. It depends little on depth and says whether two samples can be compared at all.
#' Fit both on the data in hand and do not carry them over from another pair.
#'
#' @param se Woolf standard errors, one per testable gene.
#' @param log_fold `log(odds_ratio)`, same length.
#' @param n_windows Number of windows, 12 by default. At least 20 genes are needed for each.
#' @return A list with `A`, `B`, `r2` (of the fit), `n` (genes used), `n_windows`, and the table `windows`: for
#'   each window `win`, its number of genes `n`, their median `se` as `se_mid` and the standard deviation of
#'   their log odds ratios as `sdL`.
#' @examples
#' ## genes that scatter by a known rule, 0.02 + 1 * se: the fit returns it
#' set.seed(1)
#' se <- stats::runif(2000, 0.02, 0.14)
#' k  <- exonly_calibrate(se, stats::rnorm(2000, 0, 0.02 + 1 * se))
#' round(c(A = k$A, B = k$B), 2)        # 0.02 and 0.99
#' round(k$r2, 2)
#' nrow(k$windows)                      # 12
#' @export
exonly_calibrate <- function(se, log_fold, n_windows = 12L) {
  if (!is.numeric(n_windows) || length(n_windows) != 1L || is.na(n_windows) || n_windows < 3)
    stop("n_windows must be one whole number, at least 3: a line is fitted through the windows.", call. = FALSE)
  stopifnot(length(se) == length(log_fold))
  ok <- is.finite(se) & is.finite(log_fold)
  se <- se[ok]; log_fold <- log_fold[ok]
  if (length(se) < 20L * n_windows)
    stop(sprintf(paste("the calibration needs many genes: %d given, at least %d for %d windows.",
                       "The score it produces is a genome-scale statement; for a single gene or a",
                       "small panel use the odds ratio and its interval instead."),
                 length(se), 20L * n_windows, n_windows), call. = FALSE)
  br <- stats::quantile(se, seq(0, 1, length.out = n_windows + 1L))
  if (anyDuplicated(br))
    stop("se has too few distinct values for ", n_windows, " equal-count windows", call. = FALSE)
  win <- cut(se, br, include.lowest = TRUE, labels = FALSE)
  w <- data.table::data.table(win = win, se = se, L = log_fold)
  f <- w[, list(n = .N, se_mid = stats::median(se), sdL = stats::sd(L)), by = "win"]
  data.table::setorder(f, win)
  fit <- stats::lm(sdL ~ se_mid, data = f)
  list(A = unname(stats::coef(fit)[1]), B = unname(stats::coef(fit)[2]),
       r2 = summary(fit)$r.squared, n = length(se), n_windows = n_windows, windows = f[])
}

#' The depth-calibrated score
#'
#' `z = log(odds ratio) / (A + B * se)`: the effect divided by how far a gene of this depth scatters when it
#' carries nothing. That spread is never taken as smaller than `se`, the counting error itself. It makes genes of different depth comparable: a smaller odds ratio on deep counts can
#' rank above a larger one on shallow counts.
#'
#' No threshold and no P value are attached. A threshold read off the scores it is applied to is circular, and
#' the upper tail of `z` is heavier than a normal one, so that a P value from a normal distribution would be
#' far too small.
#'
#' @param log_fold,se As in [exonly_calibrate()].
#' @param calibration The list returned by [exonly_calibrate()].
#' @return A numeric vector.
#' @examples
#' ## the denominator is A + B * se = 0.02 + 1 * 0.08
#' k <- list(A = 0.02, B = 1)
#' exonly_score(log_fold = 0.5, se = 0.08, k)   # 0.5 / 0.10 = 5
#'
#' ## the same effect on shallower counts, that is with a larger se, scores lower
#' exonly_score(log_fold = 0.5, se = 0.18, k)   # 0.5 / 0.20 = 2.5
#' @export
exonly_score <- function(log_fold, se, calibration) {
  stopifnot(is.list(calibration), all(c("A", "B") %in% names(calibration)))
  ## genes that carry nothing scatter at least as much as their counting error: a fitted line that falls below it (A below
  ## zero, a very deep gene) would give a score without bound, or of the wrong sign
  log_fold / pmax(calibration$A + calibration$B * se, se)
}

## Wilson upper limit of a rate of k in n; z is the normal deviate of the level.
.exonly_wilson_hi <- function(k, n, z) {
  if (n == 0L) return(NA_real_)
  p <- k / n
  (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2))) / (1 + z^2/n)
}
