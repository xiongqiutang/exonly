## The ggplot2 layer: the figure style as a theme and scales, and writing a plot at its size. A ggplot2 plot can
## still be changed by the user after the function has returned it. ggplot2 is only suggested, so every function
## here checks for it first.

.exonly_need_ggplot <- function(what) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop(what, "() needs the ggplot2 package: install.packages(\"ggplot2\").", call. = FALSE)
}

#' The figure style as a ggplot2 theme
#'
#' The style of the package's figures: the figure font, black text and lines, no grid, no panel border, a white
#' background and one type size per role.
#'
#' @param base_size Size in points of everything inside a panel: axis titles, tick labels, legend.
#' @param title_size Size in points of a plot title or a facet strip.
#' @param base_family The font family. `NULL` (the default) takes it from [exonly_font()], which warns when the
#'   figure font is missing. ggplot2 measures text to place the axis titles, so another font also moves the
#'   layout.
#' @param lwd Width in points of the axis lines and the ticks.
#' @param tick_mm Tick length in mm.
#' @param palette Passed to [exonly_style()].
#' @return A ggplot2 theme.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'   ggplot(data.frame(x = 1:3, y = 1:3), aes(x, y)) +
#'     geom_point() + theme_exonly(base_family = "sans")
#' }
#' @export
theme_exonly <- function(base_size = 6.5, title_size = 7, base_family = NULL, lwd = 0.5,
                         tick_mm = 1.0, palette = "v2") {
  .exonly_need_ggplot("theme_exonly")
  st <- exonly_style(palette)
  fam <- if (is.null(base_family)) exonly_font() else base_family
  lw <- exonly_linewidth(lwd)
  ggplot2::theme_classic(base_size = base_size, base_family = fam) +
    ggplot2::theme(
      text = ggplot2::element_text(family = fam, colour = st$INK, size = base_size),
      ## no grid and no border: only the axes are drawn
      panel.background = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.line = ggplot2::element_line(colour = st$INK, linewidth = lw, lineend = "square"),
      axis.ticks = ggplot2::element_line(colour = st$INK, linewidth = lw),
      axis.ticks.length = grid::unit(tick_mm, "mm"),
      axis.text = ggplot2::element_text(colour = st$INK, size = base_size, family = fam),
      axis.title = ggplot2::element_text(colour = st$INK, size = base_size, family = fam),
      plot.title = ggplot2::element_text(colour = st$INK, size = title_size, family = fam,
                                         face = "plain", hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = st$INK, size = base_size, family = fam),
      plot.tag = ggplot2::element_text(colour = st$INK, size = st$FS_PANEL, family = fam,
                                       face = "bold"),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(colour = st$INK, size = base_size, family = fam),
      legend.text = ggplot2::element_text(colour = st$INK, size = base_size, family = fam),
      legend.key.size = grid::unit(2.6, "mm"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = st$INK, size = title_size, family = fam),
      plot.margin = grid::unit(c(1, 1, 1, 1), "mm"))
}

#' Discrete colour and fill scales from the figure palette
#'
#' Up to five colours, in the order `exon`, `intron`, `assay`, `frag`, `tint`. In the package's own figures the
#' first three stand for exon, intron and assay, so use these scales for other groups, such as datasets, only
#' where no exons are shown.
#'
#' @param palette Passed to [exonly_pal()].
#' @param ... Passed to `ggplot2::scale_colour_manual()` or `ggplot2::scale_fill_manual()`.
#' @return A ggplot2 scale.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) scale_colour_exonly()
#' @export
scale_colour_exonly <- function(palette = "v2", ...) {
  .exonly_need_ggplot("scale_colour_exonly")
  ggplot2::scale_colour_manual(values = .exonly_series(palette), ...)
}

#' @rdname scale_colour_exonly
#' @export
scale_fill_exonly <- function(palette = "v2", ...) {
  .exonly_need_ggplot("scale_fill_exonly")
  ggplot2::scale_fill_manual(values = .exonly_series(palette), ...)
}

## the palette in the order of a discrete series: the three meanings first
.exonly_series <- function(palette = "v2") {
  p <- exonly_pal(palette)
  unname(p[c("exon", "intron", "assay", "frag", "tint")])
}

#' The data behind a plot
#'
#' The numbers a plot of this package was drawn from, for example to write them to a CSV.
#'
#' @param plot A plot from [exonly_plot_calibration()].
#' @return A `data.table`.
#' @details It is taken from `attr(plot, "exonly_frame")`, or else from the data of the plot, so it is still there
#'   after `plot + theme(...)`.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1); se <- stats::runif(400, 0.02, 0.14)
#'   p <- exonly_plot_calibration(exonly_calibrate(se, stats::rnorm(400, 0, 0.02 + se)), base_family = "sans")
#'   head(exonly_frame(p), 3)
#' }
#' @export
exonly_frame <- function(plot) {
  a <- attr(plot, "exonly_frame")
  if (!is.null(a)) return(data.table::as.data.table(a))
  if (!is.null(plot$data)) return(data.table::as.data.table(plot$data))
  stop("this plot carries no plotting frame", call. = FALSE)
}

#' Write a ggplot2 plot at the size it was designed for
#'
#' Plots of this package carry their intended size in mm as attributes. This writes them at that size, so that
#' they can stand beside other figures of the package without being scaled.
#'
#' @param plot A plot from [exonly_plot_calibration()], or any ggplot2 plot with `width` and `height` given.
#' @param stem The file name without directory and extension.
#' @param dir The output directory. It is created if it does not exist.
#' @param width,height Size in mm. `NULL` takes the plot's own.
#' @param res Resolution of the PNG, in dpi.
#' @param png,pdf Write each format. The PDF is written by the device of [exonly_save()], and is left out where
#'   there is none.
#' @param quiet Suppress the one-line report.
#' @return Invisibly, the paths written.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1); se <- stats::runif(400, 0.02, 0.14)
#'   p <- exonly_plot_calibration(exonly_calibrate(se, stats::rnorm(400, 0, 0.02 + se)), base_family = "sans")
#'   exonly_ggsave(p, "calibration", dir = tempdir(), res = 100, pdf = FALSE)
#' }
#' @export
exonly_ggsave <- function(plot, stem, dir = ".", width = NULL, height = NULL, res = 600,
                          png = TRUE, pdf = TRUE, quiet = FALSE) {
  .exonly_need_ggplot("exonly_ggsave")
  if (basename(stem) != stem)
    stop("stem must be a bare file name; put the directory in `dir`", call. = FALSE)
  w <- if (is.null(width)) attr(plot, "exonly_width_mm") else width
  h <- if (is.null(height)) attr(plot, "exonly_height_mm") else height
  if (is.null(w) || is.null(h))
    stop("this plot carries no intended size; give width and height in mm", call. = FALSE)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create the output directory \"", dir, "\"", call. = FALSE)
  files <- character()
  if (png) {
    files <- c(files, png = .exonly_to_file(file.path(dir, paste0(stem, ".png")), function(tmp) .exonly_on_device(
      function() ragg::agg_png(tmp, width = w / 25.4, height = h / 25.4, units = "in", res = res, background = "white"),
      function() { .exonly_prime_device(exonly_font(quiet = TRUE)); print(plot, newpage = FALSE) })))
  }
  if (pdf && .exonly_pdf_can())
    files <- c(files, pdf = .exonly_to_file(file.path(dir, paste0(stem, ".pdf")), function(tmp) .exonly_on_device(
      function() .exonly_pdf_open(tmp, width = w / 25.4, height = h / 25.4, beyond = .exonly_beyond_arial(ggplot2::ggplotGrob(plot))),
      function() print(plot))))
  if (!quiet)
    message(sprintf("wrote %s  (%g x %g mm)", paste(basename(files), collapse = ", "), w, h))
  invisible(files)
}
