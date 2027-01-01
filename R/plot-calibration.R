## The calibration panel: how far the odds ratio scatters when nothing is modified. It draws what
## exonly_calibrate() returned and writes no file.

## Is x what one call of exonly_calibrate() returned?
.exonly_is_calibration <- function(x)
  is.list(x) && !is.data.frame(x) && all(c("A", "B", "r2", "windows") %in% names(x))

## the input as a list of calibrations, named when there is more than one
.exonly_calibrations <- function(x, n_windows) {
  if (.exonly_is_calibration(x)) {
    if (!is.null(n_windows) && !identical(as.integer(n_windows), as.integer(x$n_windows)))
      stop("n_windows is ", n_windows, " but this calibration was fitted with ", x$n_windows,
           " windows. A calibration keeps its windows and not the per-gene se it was fitted from, ",
           "so the plot cannot re-window it. Call exonly_calibrate(se, log_fold, n_windows = ",
           n_windows, ") yourself, or drop the argument.", call. = FALSE)
    return(list(x))
  }
  if (is.data.frame(x)) {
    nm <- names(x)
    if (!all(c("se", "log_fold") %in% nm))
      stop("a data frame input must carry per-gene `se` and `log_fold` columns; this one has ",
           paste(nm, collapse = ", "), ". Otherwise pass the list exonly_calibrate() returned.",
           call. = FALSE)
    nw <- if (is.null(n_windows)) 12L else as.integer(n_windows)
    if ("dataset" %in% nm) {
      sp <- split(seq_len(nrow(x)), as.character(x$dataset))
      return(lapply(sp, function(i) exonly_calibrate(x$se[i], x$log_fold[i], nw)))
    }
    return(list(exonly_calibrate(x$se, x$log_fold, nw)))
  }
  if (is.list(x) && length(x) && all(vapply(x, .exonly_is_calibration, logical(1)))) {
    if (is.null(names(x)) || any(!nzchar(names(x))))
      stop("name the list, one name per dataset: the names become the colour legend", call. = FALSE)
    if (!is.null(n_windows) &&
        !all(vapply(x, function(c1) identical(as.integer(c1$n_windows), as.integer(n_windows)),
                    logical(1))))
      stop("n_windows does not match every calibration in the list", call. = FALSE)
    return(x)
  }
  stop("x must be the list exonly_calibrate() returned, a named list of them, or a data frame of ",
       "per-gene `se` and `log_fold`", call. = FALSE)
}

#' How far the odds ratio scatters when nothing is modified
#'
#' Draws the line `sd(log odds ratio) = A + B * se` that [exonly_calibrate()] fitted, with the windows of genes
#' it was fitted to. `B` is the part of the scatter that grows with counting error; `A` is the excess that no
#' sequencing depth removes.
#'
#' @param x The list [exonly_calibrate()] returned; or a named list of them, one per dataset, drawn together and
#'   coloured by name; or a data frame of per-gene `se` and `log_fold`, and optionally `dataset`, which is
#'   calibrated first.
#' @param n_windows Number of windows for the data-frame form, passed to [exonly_calibrate()]; `NULL` is 12. A
#'   finished calibration cannot be divided anew, so with one a different number is an error.
#' @param show_identity Draw the line `B = 1` through the origin: the scatter that counting error alone would
#'   give.
#' @param annotate Write the fitted coefficients and the R-squared, and for a single dataset the numbers of genes
#'   and windows.
#' @param label_A Mark the intercept with a short rule at `A`; for a single dataset, also write its value there.
#' @param palette,base_family Passed to [theme_exonly()].
#' @return A `ggplot` object. [exonly_frame()] returns its data: `dataset, win, n, se_mid, sdL, A, B, r2`, one row
#'   per window. The intended size, 56 x 50 mm, is attached as `exonly_width_mm` and `exonly_height_mm`, which
#'   [exonly_ggsave()] uses.
#' @section What the panel shows:
#' Each point is one window of genes: `se_mid`, its counting error, against `sdL`, the scatter observed. Both axes
#' are linear and start at zero, so that the fitted line meets the y axis at `A`.
#' @section Several datasets:
#' Both `A` and `B` differ between datasets, `A` often several-fold, which is why each pair of samples is
#' calibrated on its own. Lines that meet the y axis at different heights are datasets with a different excess
#' scatter; lines of different slope differ in how the scatter grows with counting error.
#' @seealso [exonly_calibrate()], [exonly_score()], [exonly_frame()]
#' @examples
#' set.seed(1)
#' se <- stats::runif(400, 0.02, 0.14)
#' lf <- stats::rnorm(400, 0, 0.02 + 1 * se)
#' cal <- exonly_calibrate(se, lf, n_windows = 12L)
#' if (requireNamespace("ggplot2", quietly = TRUE))
#'   p <- exonly_plot_calibration(cal, base_family = "sans")
#' @export
exonly_plot_calibration <- function(x, n_windows = NULL, show_identity = TRUE, annotate = TRUE,
                                    label_A = TRUE, palette = "v2", base_family = NULL) {
  .exonly_need_ggplot("exonly_plot_calibration")
  st <- exonly_style(palette)
  cals <- .exonly_calibrations(x, n_windows)
  nm <- names(cals)
  if (is.null(nm)) nm <- if (length(cals) == 1L) "" else as.character(seq_along(cals))
  overlay <- length(cals) > 1L

  fr <- data.table::rbindlist(lapply(seq_along(cals), function(i) {
    c1 <- cals[[i]]
    w <- data.table::as.data.table(c1$windows)
    data.table::data.table(dataset = nm[i], win = w$win, n = w$n, se_mid = w$se_mid, sdL = w$sdL,
                           A = c1$A, B = c1$B, r2 = c1$r2)
  }))
  if (overlay) fr$dataset <- factor(fr$dataset, levels = nm)

  xmax <- max(fr$se_mid) * 1.1
  ymax <- max(fr$sdL) * 1.1
  pz <- exonly_point_size(1.15, 0.45)
  key <- unique(fr[, c("dataset", "A", "B", "r2"), with = FALSE])
  key$n <- vapply(cals, function(c1) c1$n, numeric(1))
  key$nw <- vapply(cals, function(c1) c1$n_windows, numeric(1))
  key$first <- vapply(seq_along(cals), function(i) min(cals[[i]]$windows$se_mid), numeric(1))

  p <- ggplot2::ggplot(fr, ggplot2::aes(x = .data$se_mid, y = .data$sdL))
  ## the identity line first, so that the points lie on top of every line
  if (show_identity)
    p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, colour = st$INK,
                                  linewidth = exonly_linewidth(0.4), linetype = st$HAIR)
  if (overlay) {
    p <- p +
      ggplot2::geom_abline(data = key,
                           ggplot2::aes(slope = .data$B, intercept = .data$A,
                                        colour = .data$dataset),
                           linewidth = exonly_linewidth(0.5), show.legend = FALSE) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$dataset), shape = 21, fill = "white",
                          size = pz[["size"]], stroke = pz[["stroke"]]) +
      scale_colour_exonly(palette, name = NULL)
    if (label_A)
      p <- p + ggplot2::geom_segment(
        data = key, ggplot2::aes(x = 0, xend = .data$first, y = .data$A, yend = .data$A,
                                 colour = .data$dataset),
        linewidth = exonly_linewidth(0.4), linetype = st$REF, show.legend = FALSE)
  } else {
    p <- p +
      ggplot2::geom_abline(slope = key$B[1], intercept = key$A[1], colour = st$ACC,
                           linewidth = exonly_linewidth(0.5)) +
      ggplot2::geom_point(shape = 21, fill = "white", colour = st$INK,
                          size = pz[["size"]], stroke = pz[["stroke"]])
    if (label_A) {
      p <- p +
        ggplot2::annotate("segment", x = 0, xend = key$first[1], y = key$A[1], yend = key$A[1],
                          colour = st$ACC, linewidth = exonly_linewidth(0.4),
                          linetype = st$REF) +
        ## above the rule: below it, the label of a small intercept would fall off the panel
        ggplot2::annotate("text", x = 0, y = key$A[1], hjust = 0, vjust = -0.5,
                          label = sprintf("A = %.4f", key$A[1]), colour = st$ACC,
                          size = st$FS_TEXT / .exonly_gg_pt(), family = .exonly_fam(base_family))
    }
  }
  ## The name of the identity line stands below its right-hand end: the fitted lines, and with several datasets
  ## the legend, may lie above it.
  if (show_identity)
    p <- p + ggplot2::annotate("text", x = xmax, y = min(xmax, ymax), hjust = 1.05, vjust = 1.5,
                               label = "B = 1", colour = st$INK,
                               size = st$FS_TEXT / .exonly_gg_pt(),
                               family = .exonly_fam(base_family))
  if (annotate) {
    lab <- if (overlay)
      paste(sprintf("%s  A %.4f  B %.3f  R\u00b2 %.3f", key$dataset, key$A, key$B, key$r2),
            collapse = "\n")
    else
      paste(sprintf("s.d. = %.4f + %.3f \u00d7 s.e.", key$A[1], key$B[1]),
            sprintf("R\u00b2 = %.3f", key$r2[1]),
            sprintf("%s genes, %d windows", formatC(key$n[1], format = "f", digits = 0,
                                                    big.mark = ","), key$nw[1]), sep = "\n")
    ## vjust 1.2: at 1 the panel clips the top of the first line
    p <- p + ggplot2::annotate("text", x = 0, y = ymax, hjust = 0, vjust = 1.2, label = lab,
                               colour = st$INK, size = st$FS_TEXT / .exonly_gg_pt(),
                               lineheight = 1.25, family = .exonly_fam(base_family))
  }
  p <- p +
    ggplot2::scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    ggplot2::labs(x = "Standard error of log odds ratio", y = "s.d. of log odds ratio") +
    theme_exonly(base_family = base_family, palette = palette) +
    ## 3 mm on the right, because the last tick label is centred on the end of the axis
    ggplot2::theme(plot.margin = grid::unit(c(1, 3, 1, 1), "mm"),
                   legend.position = if (overlay) "inside" else "none",
                   legend.position.inside = c(0.98, 0.02),
                   legend.justification = c(1, 0))
  attr(p, "exonly_frame") <- fr
  attr(p, "exonly_width_mm") <- 56
  attr(p, "exonly_height_mm") <- 50
  p
}

## ggplot2 takes a text size in mm and not in points: divide a size in points by this
.exonly_gg_pt <- function() 72.27 / 25.4

## the font for annotate(), which does not take it from the theme; quiet, because theme_exonly() warns
.exonly_fam <- function(base_family) if (is.null(base_family)) exonly_font(quiet = TRUE) else base_family
