## Build a figure once, as a grob, and draw that grob on each output device. The drawing function therefore runs
## once, whatever the number of files.

## The off-screen device a figure is built on. agg_capture() has the text metrics of agg_png(), so a drawing
## function that measures text gets the numbers of the PNG.
.exonly_capture_device <- function(page)
  function(...) ragg::agg_capture(width = page$width / 25.4, height = page$height / 25.4,
                                  units = "in", res = page$res, background = "white")

#' Build a figure
#'
#' @param page An [exonly_page()].
#' @param draw A function of one argument, the page. Inside it, call [exonly_panel()] once per panel, or
#'   [exonly_stack()].
#' @return An object of class `exonly_figure`: a list with the drawing (`grob`), the page and the table of
#'   panels. [exonly_save()] writes it, [exonly_panels()] returns the table, and `grid::grid.draw()` on `$grob`
#'   draws it on any open device.
#' @details `draw` runs once, on an off-screen device, and what it drew is kept. Whatever else it does, such as
#'   printing a message, therefore happens once, and not once per file written.
#' @examples
#' pg <- exonly_page(60, 20, font = "sans")
#' fig <- exonly_draw(pg, function(p)
#'   exonly_panel(p, 0, 20, function(pen) pen$txt("drawn once", 4, 10)))
#' fig
#' @export
exonly_draw <- function(page, draw) {
  if (!inherits(page, "exonly_page")) stop("page must be an exonly_page", call. = FALSE)
  if (!is.function(draw)) stop("draw must be a function of one argument, the page", call. = FALSE)
  page$state$rows <- list()
  page$state$open <- 0L
  ## grid.grabExpr() returns to the device that was current. With none open, that call would open the default
  ## one, which leaves an Rplots.pdf in the working directory; pdf(NULL) writes no file.
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(if (grDevices::dev.cur() > 1L) invisible(grDevices::dev.off()), add = TRUE)
  }
  g <- grid::grid.grabExpr(draw(page), device = .exonly_capture_device(page))
  structure(list(grob = g, page = page, panels = .exonly_manifest(page$state$rows)),
            class = "exonly_figure")
}

#' @export
print.exonly_figure <- function(x, ...) {
  cat(sprintf("<exonly_figure> %g x %g mm, %d panel%s, font %s\n",
              x$page$width, x$page$height, nrow(x$panels),
              if (nrow(x$panels) == 1L) "" else "s", x$page$family))
  invisible(x)
}

## A new page without the hooks that a session may have set for it: one that adds a mark or narrows the page would
## move what is measured and drawn here.
.exonly_newpage <- function() {
  h <- c("before.grid.newpage", "grid.newpage"); old <- lapply(h, getHook)
  on.exit(for (i in seq_along(h)) setHook(h[i], old[[i]], "replace"))
  for (k in h) setHook(k, NULL, "replace")
  grid::grid.newpage()
}

## Open a device, draw on it, and close that device even when drawing fails.
.exonly_on_device <- function(open, draw) {
  was <- grDevices::dev.list()
  open()
  dev <- grDevices::dev.cur()
  if (dev == 1L || dev %in% was) stop("the graphics device of the file could not be opened", call. = FALSE)
  on.exit(invisible(grDevices::dev.off(dev)), add = TRUE)
  draw()
}

## Write one file by way of a temporary one. A device reads a "%" in its file name as the place of the page
## number, and some say nothing when they cannot write; a copy does neither.
.exonly_to_file <- function(file, write) {
  tmp <- tempfile(fileext = paste0(".", tools::file_ext(file))); on.exit(unlink(tmp))
  write(tmp)
  if (!file.exists(tmp) || !suppressWarnings(file.copy(tmp, file, overwrite = TRUE)))
    stop("cannot write \"", file, "\"", call. = FALSE)
  file
}

## Does a drawing hold letters that Arial lacks, such as Chinese, Japanese, Korean or the scripts of India?
## quartz leaves them out of a PDF without a word; cairo_pdf() takes them from another font.
.exonly_beyond_arial <- function(g) {
  if (inherits(g, "gTree")) return(any(vapply(c(g$children, g$grobs), .exonly_beyond_arial, NA)))      # `grobs`: a gtable of ggplot2
  s <- if (is.language(g$label)) deparse(g$label) else as.character(unlist(g$label))
  if (!length(s)) return(FALSE)
  u <- utf8ToInt(enc2utf8(paste(s[!is.na(s)], collapse = "")))
  any(u >= 0x0900 & u < 0x1E00 | u >= 0x2E80, na.rm = TRUE)
}

## The device a PDF is written with. cairo_pdf() rounds the place of every letter, so small text is spaced
## unevenly and runs several per cent wider than on the PNG. On macOS quartz is used instead, whose text has the
## widths of the PNG. It is looked up and not named, because grDevices exports it on macOS only.
.exonly_pdf_quartz <- function()
  identical(Sys.info()[["sysname"]], "Darwin") && isTRUE(capabilities("aqua")) &&
    "quartz" %in% getNamespaceExports("grDevices")

## Can cairo_pdf() be used here? capabilities("cairo") says only that R was built with it. On a Mac without XQuartz a
## library it needs is missing: cairo_pdf() then warns and opens nothing, and the version of cairo reads "".
.exonly_cairo <- function()
  isTRUE(capabilities("cairo")) &&
    isTRUE(nzchar(suppressWarnings(tryCatch(grDevices::grSoftVersion()[["cairo"]], error = function(e) ""))))

.exonly_pdf_can <- function() .exonly_pdf_quartz() || .exonly_cairo()

.exonly_pdf_open <- function(file, width, height, family = NULL, beyond = FALSE) {
  cairo <- .exonly_cairo()
  if (.exonly_pdf_quartz() && !(beyond && cairo)) {
    if (beyond) warning("the PDF may lack the letters that Arial does not have; install XQuartz to have them written", call. = FALSE)
    a <- list(type = "pdf", file = file, width = width, height = height, bg = "white")
    if (!is.null(family)) a$family <- family
    ## a session without a window server may refuse quartz; cairo_pdf() is then still there
    ok <- tryCatch({ do.call(getExportedValue("grDevices", "quartz"), a); TRUE }, error = function(e) FALSE)
    if (ok) return(invisible(NULL))
  }
  if (!cairo)
    stop("writing a PDF needs macOS or an R that can use cairo. Ask for the PNG only, with pdf = FALSE.", call. = FALSE)
  if (is.null(family)) grDevices::cairo_pdf(file, width = width, height = height, onefile = TRUE)
  else grDevices::cairo_pdf(file, width = width, height = height, onefile = TRUE, family = family)
  invisible(NULL)
}

#' Write a figure to a PNG and a PDF
#'
#' @param figure An `exonly_figure` from [exonly_draw()].
#' @param stem The file name without directory and extension.
#' @param dir The output directory. It is created if it does not exist; files of the same names are overwritten.
#' @param png,pdf Write each format.
#' @param quiet Suppress the one-line report.
#' @return Invisibly, the table of [exonly_panels()], with the paths written in `attr(, "files")`.
#' @details The PNG is written by `ragg::agg_png` at the `res` of the page. The PDF is written by
#'   `quartz(type = "pdf")` on macOS, where its text has the same widths as that of the PNG, and by
#'   `grDevices::cairo_pdf` elsewhere. `cairo_pdf` rounds the position of every letter, so small text is spaced
#'   unevenly and runs several per cent wider; it also replaces a missing font silently, which is why
#'   [exonly_font()] warns when the page is created. On macOS it is used only for text with letters that Arial
#'   lacks, or when quartz is not available.
#' @examples
#' pg <- exonly_page(60, 20, font = "sans")
#' fig <- exonly_draw(pg, function(p)
#'   exonly_panel(p, 0, 20, function(pen) pen$txt("hello", 4, 10)))
#' d <- file.path(tempdir(), "exonly-example")
#' if (requireNamespace("ragg", quietly = TRUE))
#'   exonly_save(fig, "demo", dir = d, pdf = FALSE, quiet = TRUE)
#' @export
exonly_save <- function(figure, stem, dir = ".", png = TRUE, pdf = TRUE, quiet = FALSE) {
  if (!inherits(figure, "exonly_figure")) stop("figure must come from exonly_draw()", call. = FALSE)
  if (!is.character(stem) || length(stem) != 1L || !nzchar(stem))
    stop("stem must be a single non-empty file name", call. = FALSE)
  if (basename(stem) != stem)
    stop("stem must be a bare file name; put the directory in `dir` instead of in \"", stem, "\"",
         call. = FALSE)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create the output directory \"", dir, "\"", call. = FALSE)
  p <- figure$page
  w <- p$width / 25.4; h <- p$height / 25.4
  files <- character()
  if (png) {
    f <- .exonly_to_file(file.path(dir, paste0(stem, ".png")), function(tmp) .exonly_on_device(
      function() ragg::agg_png(tmp, width = w, height = h, units = "in", res = p$res,
                               background = "white"),
      function() {
        .exonly_newpage()
        ## without this, text can stand off its place; see .exonly_prime_device() in screen-figures.R
        .exonly_prime_device(p$family)
        grid::grid.draw(figure$grob)
      }))
    files <- c(files, png = f)
  }
  if (pdf) {
    f <- .exonly_to_file(file.path(dir, paste0(stem, ".pdf")), function(tmp) .exonly_on_device(
      function() .exonly_pdf_open(tmp, width = w, height = h, family = p$family, beyond = .exonly_beyond_arial(figure$grob)),
      function() { .exonly_newpage(); grid::grid.draw(figure$grob) }))
    files <- c(files, pdf = f)
  }
  if (!quiet)
    message(sprintf("wrote %s  (%g x %g mm)", paste(basename(files), collapse = ", "),
                    p$width, p$height))
  out <- figure$panels[]
  attr(out, "files") <- files
  invisible(out)
}
