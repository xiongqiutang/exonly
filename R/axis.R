## Axis helpers: a scale, ticks and their labels, for figures drawn with a pen.

#' A scale: data to millimetres
#'
#' Returns a function that maps a data value onto the millimetre axis of a panel.
#'
#' @param from The data range, `c(low, high)`. On a log scale both must be positive.
#' @param to The millimetres these two values map to. Give a y axis as `c(bottom, top)`, because the y of a pen
#'   runs downwards, and a gene on the minus strand as `c(right, left)`, to have its 5' end on the left.
#' @param log Map `log10(v)` instead of `v`.
#' @return A function of one numeric argument.
#' @details Values outside `from` are not cut off: they map beyond the ends of the axis.
#' @examples
#' lx <- exonly_axis_map(c(0.03, 60), c(24, 86), log = TRUE)
#' lx(1)
#' ly <- exonly_axis_map(c(0.03, 60), c(74, 12), log = TRUE)   # y runs downwards
#' ly(1)
#' gx <- exonly_axis_map(c(100, 200), c(22, 118))               # plus strand
#' gx_minus <- exonly_axis_map(c(100, 200), c(118, 22))         # minus strand, 5' on the left
#' @export
exonly_axis_map <- function(from, to, log = FALSE) {
  if (!is.numeric(from) || length(from) != 2L || !all(is.finite(from)))
    stop("from must be two finite numbers", call. = FALSE)
  if (!is.numeric(to) || length(to) != 2L || !all(is.finite(to)))
    stop("to must be two finite numbers", call. = FALSE)
  if (from[1] == from[2]) stop("from must span a range", call. = FALSE)
  if (log && any(from <= 0))
    stop("a log scale needs a positive range; from is c(", from[1], ", ", from[2], ")",
         call. = FALSE)
  if (log) function(v) to[1] + (to[2] - to[1]) * (log10(v) - log10(from[1])) /
                               (log10(from[2]) - log10(from[1]))
  else     function(v) to[1] + (to[2] - to[1]) * (v - from[1]) / (from[2] - from[1])
}

#' An axis that ends a little above the data, with a few round ticks
#'
#' @param vmax The largest value to be shown.
#' @param pad The axis ends at `vmax * pad`.
#' @param steps The candidate tick steps, in increasing order: 1, 2 and 5 times a power of ten.
#' @param max_ticks The smallest step is taken that divides `vmax` into at most this many intervals. The default
#'   gives two to five ticks, for a `vmax` within the range of `steps`.
#' @return A list with `max` (the end of the axis) and `ticks`, which start at 0.
#' @examples
#' exonly_nice(1.37)
#' exonly_nice(1.37, pad = 1.10)       # one more tick, because the axis runs past 1.5
#' @export
exonly_nice <- function(vmax, pad = 1.08, steps = sort(as.vector(outer(c(1, 2, 5), 10^(-2:5)))),
                        max_ticks = 4.5) {
  if (!is.numeric(vmax) || length(vmax) != 1L || !is.finite(vmax) || vmax <= 0)
    stop("vmax must be a single positive finite number", call. = FALSE)
  i <- which(vmax / steps <= max_ticks)[1]
  if (is.na(i))
    stop("vmax = ", vmax, " is larger than the biggest candidate step (", max(steps),
         ") can carry; widen `steps`", call. = FALSE)
  step <- steps[i]
  list(max = vmax * pad, ticks = seq(0, floor(vmax * pad / step + 1e-9) * step, by = step))
}

#' Tick labels for a linear axis
#'
#' Whole numbers when all ticks are whole, and one decimal otherwise. Ticks less than 0.1 apart need labels of
#' your own.
#'
#' @param v The tick values.
#' @param big_mark Put a thousands separator in whole numbers: `9876` becomes `"9,876"`.
#' @return A character vector.
#' @examples
#' exonly_ticklab(c(0, 4000, 9876))
#' exonly_ticklab(c(0, 4000, 9876), big_mark = TRUE)
#' exonly_ticklab(c(0, 0.5, 1))
#' @export
exonly_ticklab <- function(v, big_mark = FALSE) {
  if (all(abs(v - round(v)) < 1e-9))
    if (big_mark) formatC(v, format = "f", digits = 0, big.mark = ",") else format(v)
  else formatC(v, format = "f", digits = 1)
}

#' How far an axis title sits from its axis
#'
#' The title must stand clear of the widest tick label. The offset is estimated from the number of characters,
#' `base + per_char * max(nchar(labels))`, and is never less than `floor`; the defaults are for text of 6.5 pt.
#'
#' @param labels The tick labels, as [exonly_ticklab()] gives them.
#' @param floor The smallest offset, in mm.
#' @param per_char Millimetres per character.
#' @param base Millimetres before the first character.
#' @return The offset in mm.
#' @examples
#' exonly_title_offset(c("0", "500", "1,000"))
#' @export
exonly_title_offset <- function(labels, floor = 5.6, per_char = 1.25, base = 3.4)
  max(floor, base + per_char * max(nchar(labels)))

#' Decade tick labels, plain near 1 and with an exponent far from it
#'
#' @param e The exponents: `-2` is the tick at 0.01.
#' @param plain Exponents of at most this absolute value are written plainly. The default gives `0.1`, `1` and
#'   `10`, and an exponent for every other decade.
#' @return A list as long as `e`: a string for a plain label, a plotmath call for one with an exponent. Both
#'   `grid.text()` and the labellers of ggplot2 accept either.
#' @examples
#' exonly_decade_labels(-4:1)
#' @export
exonly_decade_labels <- function(e, plain = 1L) {
  ## as.numeric(): an integer exponent would leave an L in the deparsed call, 10^-4L
  lapply(e, function(k) if (abs(k) <= plain) format(10^k) else
    as.call(list(as.name("^"), 10, as.numeric(k))))
}
