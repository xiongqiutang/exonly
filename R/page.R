## The grid engine: a page in millimetres, its panels, the pen that draws in them, and rows of panels. The page
## and the pen carry all state, because package code cannot assign to its own globals and would silently read a
## `W` or `H` left in the user's workspace.

#' A figure page
#'
#' Holds what all panels of a figure share: the canvas size, the font, the colours, and whether panel letters
#' are drawn. It also collects the list of panels that [exonly_panels()] returns.
#'
#' @param width,height Canvas size in mm.
#' @param font Font families, most wanted first, passed to [exonly_font()]. The font is settled here, so that a
#'   warning about a substitution comes before anything is drawn.
#' @param draw_letters Draw the panel letters (`TRUE`, the default) or leave them out. [exonly_panels()] gives
#'   their positions either way, for a slide on which they are text boxes of their own.
#' @param palette Passed to [exonly_style()].
#' @param min_lwd Warn about any line thinner than this many points. `NULL` (the default) checks nothing; see
#'   [exonly_lwd()].
#' @param res Resolution in dpi, both of the PNG of [exonly_save()] and of the off-screen device of
#'   [exonly_draw()].
#' @param quiet_font Suppress the warnings of [exonly_font()].
#' @return An object of class `exonly_page`.
#' @examples
#' pg <- exonly_page(180, 86, font = "sans")
#' pg$width
#' @export
exonly_page <- function(width, height, font = c("Arial", "Helvetica", "Liberation Sans",
                                                "Nimbus Sans", "sans"),
                        draw_letters = TRUE, palette = "v2", min_lwd = NULL, res = 600,
                        quiet_font = FALSE) {
  if (!is.numeric(width) || length(width) != 1L || !is.finite(width) || width <= 0)
    stop("width must be a single positive number of millimetres", call. = FALSE)
  if (!is.numeric(height) || length(height) != 1L || !is.finite(height) || height <= 0)
    stop("height must be a single positive number of millimetres", call. = FALSE)
  if (!isTRUE(draw_letters) && !isFALSE(draw_letters))
    stop("draw_letters must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(res) || length(res) != 1L || !is.finite(res) || res <= 0)
    stop("res must be a single positive number of dots per inch", call. = FALSE)
  st <- exonly_style(palette)
  state <- new.env(parent = emptyenv())
  state$rows <- list()
  state$open <- 0L
  structure(list(width = as.numeric(width), height = as.numeric(height),
                 family = exonly_font(font, quiet = quiet_font),
                 draw_letters = draw_letters, style = st, min_lwd = min_lwd,
                 res = as.numeric(res), state = state),
            class = "exonly_page")
}

#' @export
print.exonly_page <- function(x, ...) {
  cat(sprintf("<exonly_page> %g x %g mm, font %s, letters %s, palette %s\n",
              x$width, x$height, x$family, if (x$draw_letters) "drawn" else "left out",
              x$style$palette))
  n <- length(x$state$rows)
  cat(sprintf("  %d panel%s recorded\n", n, if (n == 1L) "" else "s"))
  invisible(x)
}

## ---- the pen: the drawing functions of one panel ------------------------------------------------

#' The drawing functions of one panel
#'
#' [exonly_panel()] makes a pen and hands it to the drawing function. A pen is a plain list of functions and
#' style constants, so these two calls do the same:
#'
#' ```
#' exonly_panel(pg, 0, 86, function(pen) pen$seg(10, 10, 20, 10, pen$ACC, 0.5))
#' exonly_panel(pg, 0, 86, function(pen) with(pen, seg(10, 10, 20, 10, ACC, 0.5)))
#' ```
#'
#' @section Coordinates:
#' Millimetres from the top-left corner of the panel, with y increasing downwards. Line widths (`lwd`) and type
#' sizes (`size` of a text) are in points.
#' @section What a pen carries:
#' \describe{
#'   \item{`ux(v)`, `uy(v)`}{an x and a y in mm as grid units of this panel}
#'   \item{`pt(p)`}{[exonly_lwd()], with the `min_lwd` of the page}
#'   \item{`box(x0, y0, x1, y1, fill, col = NA, r = 0, lwd = 0.5, lty = 1)`}{a rectangle; `r` rounds the
#'     corners by that many mm}
#'   \item{`seg(x0, y0, x1, y1, col = INK, lwd = 0.5, lty = 1, end = "butt", arrow = NULL)`}{a line,
#'     with a `grid::arrow()` if one is given}
#'   \item{`txt(s, x, y, size = FS_TEXT, col = TXT, face = "plain", hjust = 0, vjust = 0.5)`}{text}
#'   \item{`txtv(s, x, y, size = FS_TEXT, col = TXT, face = "plain")`}{text rotated by 90 degrees and centred,
#'     for an axis title}
#'   \item{`txtx(expr, x, y, size = FS_TEXT, col = TXT, hjust = 0, vjust = 0.5)`}{a plotmath expression, such
#'     as `bquote(10^-2)`}
#'   \item{`cm(v, d = 0)`}{a number with thousands separators and `d` decimals: `9876` gives `"9,876"`}
#'   \item{`pts(x, y, pch = 21, size = 1.15, col = INK, fill = NULL, lwd = NULL)`}{point symbols; `size` is the
#'     diameter in mm}
#'   \item{`mark(x, y, filled, size = c(1.15, 1.6), col = ACC, lwd = 0.45)`}{one disc: open and black when
#'     `filled` is `FALSE`, filled with `col` when it is `TRUE`; `size` is the diameter in mm of each}
#'   \item{`circ(x, y, r, fill = "white", col = INK, lwd = 0.5)`}{a circle of radius `r` mm}
#'   \item{`pline(x, y, col = INK, lwd = 0.5, lty = 1, arrow = NULL, fill = col)`}{an open polyline; `fill` is
#'     the colour of a closed arrow head}
#'   \item{`hd(letter, title, x, y, rect = NULL)`}{a panel letter, and its title 4.6 mm to the right,
#'     recorded for [exonly_panels()]. `rect = c(x0, y0, x1, y1)`, in mm within the panel, is their area}
#'   \item{`ribbon(xa0, xa1, ya, xb0, xb1, yb, fill, n = 60)`}{a band that leaves and arrives vertically, drawn
#'     with `n` points a side}
#'   \item{`breakmark(x, y, h = 1, d = 0.45, sl = 0.35)`}{the sign `//`, for a chromosome that continues}
#'   \item{`W`, `H`}{the width and the height of the page in mm}
#'   \item{`HV`, `PANEL_TOP`}{the height of this panel, and its distance from the top of the page}
#'   \item{`FONT`}{the font family}
#'   \item{`PAGE`}{the [exonly_page()] itself}
#'   \item{the style constants}{the colours, type sizes and dash patterns of [exonly_style()]}
#' }
#' @section Names inside `with()`:
#' Inside `with(pen, ...)` a member of the pen hides a variable of the same name defined outside, `W` for
#' example. Only a name defined inside the block takes its place.
#' @section Helper functions of your own:
#' A helper defined outside the block does not see the members of the pen. Define it inside, or give it the pen
#' as an argument.
#' @section Axes:
#' Scales and ticks are separate functions: [exonly_axis_map()], [exonly_nice()], [exonly_ticklab()],
#' [exonly_decade_labels()] and [exonly_title_offset()].
#' @return The pen: a list of the functions and values under *What a pen carries*. Each drawing function draws and returns
#'   `NULL` invisibly; `ux()`, `uy()` and `pt()` return a grid unit or a number, and `cm()` a string.
#' @name exonly_pen
#' @seealso [exonly_panel()], [exonly_style()]
NULL

.exonly_pen <- function(page, top, height) {
  st <- page$style
  FONT <- page$family
  W <- page$width
  mlwd <- page$min_lwd
  ux <- function(v) grid::unit(v, "native")
  uy <- function(v) grid::unit(height - v, "native")
  pt <- function(p) exonly_lwd(p, mlwd)

  box <- function(x0, y0, x1, y1, fill, col = NA, r = 0, lwd = 0.5, lty = 1) {
    g <- grid::gpar(fill = fill, col = col, lwd = pt(lwd), lty = lty)
    if (r > 0)
      grid::grid.roundrect(ux((x0 + x1) / 2), uy((y0 + y1) / 2), grid::unit(x1 - x0, "mm"),
                           grid::unit(y1 - y0, "mm"),
                           r = grid::unit(min(r, (x1 - x0) / 2, (y1 - y0) / 2), "mm"), gp = g)
    else
      grid::grid.rect(ux((x0 + x1) / 2), uy((y0 + y1) / 2), grid::unit(x1 - x0, "mm"),
                      grid::unit(y1 - y0, "mm"), gp = g)
  }
  seg <- function(x0, y0, x1, y1, col = st$INK, lwd = 0.5, lty = 1, end = "butt", arrow = NULL)
    grid::grid.segments(ux(x0), uy(y0), ux(x1), uy(y1), arrow = arrow,
                        gp = grid::gpar(col = col, fill = col, lwd = pt(lwd), lty = lty,
                                        lineend = end))
  txt <- function(s, x, y, size = st$FS_TEXT, col = st$TXT, face = "plain", hjust = 0, vjust = 0.5)
    grid::grid.text(s, ux(x), uy(y), just = c(hjust, vjust),
                    gp = grid::gpar(fontsize = size, col = col, fontface = face,
                                    fontfamily = FONT))
  txtv <- function(s, x, y, size = st$FS_TEXT, col = st$TXT, face = "plain")
    grid::grid.text(s, ux(x), uy(y), rot = 90, just = c("centre", "centre"),
                    gp = grid::gpar(fontsize = size, col = col, fontface = face,
                                    fontfamily = FONT))
  ## no `face`: a plotmath expression sets its own, with italic() or bold()
  txtx <- function(expr, x, y, size = st$FS_TEXT, col = st$TXT, hjust = 0, vjust = 0.5)
    grid::grid.text(expr, ux(x), uy(y), just = c(hjust, vjust),
                    gp = grid::gpar(fontsize = size, fontfamily = FONT, col = col))
  cm <- function(v, d = 0) formatC(v, format = "f", digits = d, big.mark = ",")
  pts <- function(x, y, pch = 21, size = 1.15, col = st$INK, fill = NULL, lwd = NULL) {
    g <- list(col = col)
    if (!is.null(fill)) g$fill <- fill
    if (!is.null(lwd)) g$lwd <- pt(lwd)
    grid::grid.points(ux(x), uy(y), pch = pch, size = grid::unit(size, "mm"),
                      gp = do.call(grid::gpar, g))
  }
  circ <- function(x, y, r, fill = "white", col = st$INK, lwd = 0.5)
    grid::grid.circle(ux(x), uy(y), r = grid::unit(r, "mm"),
                      gp = grid::gpar(fill = fill, col = col, lwd = pt(lwd)))
  ## named pline, not path: inside with(pen, ...) it would hide a variable of that common name
  pline <- function(x, y, col = st$INK, lwd = 0.5, lty = 1, arrow = NULL, fill = col)
    grid::grid.lines(ux(x), uy(y), arrow = arrow,
                     gp = grid::gpar(col = col, fill = fill, lwd = pt(lwd), lty = lty))
  ## `filled` must be a logical: a sample number, 1 or 2, counts as TRUE both times and would draw the control
  ## filled as well, without an error.
  mark <- function(x, y, filled, size = c(1.15, 1.6), col = st$ACC, lwd = 0.45) {
    if (!is.logical(filled) || length(filled) != 1L || is.na(filled))
      stop("mark(x, y, filled): `filled` must be one TRUE or FALSE, not ",
           paste(class(filled), collapse = "/"), " of length ", length(filled),
           ". The number of a sample, 1 or 2, counts as TRUE both times and would draw the control ",
           "filled as well. Pass k == 2L.",
           call. = FALSE)
    if (filled) pts(x, y, 21, size[2], col, col, lwd) else pts(x, y, 21, size[1], st$INK, "white", lwd)
  }
  hd <- function(letter, title, x, y, rect = NULL) {
    .exonly_note(page, top, height, letter, title, x, y, rect)
    if (page$draw_letters) txt(letter, x, y, st$FS_PANEL, st$TXT, "bold")
    txt(title, x + 4.6, y + 0.1, st$FS_TITLE, st$TXT)
  }
  ribbon <- function(xa0, xa1, ya, xb0, xb1, yb, fill, n = 60) {
    t <- seq(0, 1, length.out = n); s <- t * t * (3 - 2 * t)
    y <- ya + (yb - ya) * t
    grid::grid.polygon(ux(c(xa0 + (xb0 - xa0) * s, rev(xa1 + (xb1 - xa1) * s))), uy(c(y, rev(y))),
                       gp = grid::gpar(fill = fill, col = NA))
  }
  breakmark <- function(x, y, h = 1.0, d = 0.45, sl = 0.35) {
    box(x - d, y - 0.5, x + d, y + 0.5, "white")
    for (xx in c(x - d, x + d)) seg(xx - sl, y + h, xx + sl, y - h, st$INK, 0.5)
  }

  ## Few lower-case names, because each hides a variable of the figure body inside with(pen, ...).
  c(list(ux = ux, uy = uy, pt = pt, box = box, seg = seg, txt = txt, txtv = txtv, txtx = txtx,
         cm = cm, pts = pts, mark = mark, circ = circ, pline = pline, hd = hd, ribbon = ribbon,
         breakmark = breakmark,
         W = W, H = page$height, HV = height, PANEL_TOP = top, FONT = FONT, PAGE = page),
    st)
}

#' Draw one panel
#'
#' Opens an area `height` mm tall, `top` mm below the top of the page and as wide as the page, and calls
#' `draw(pen)` in it.
#'
#' @param page An [exonly_page()].
#' @param top Distance in mm from the top of the page to the top of the panel.
#' @param height Panel height in mm.
#' @param draw A function of one argument, the pen. See [exonly_pen].
#' @return Invisibly, the rows this panel added to the table of [exonly_panels()].
#' @details The area spans the page, so one call can hold several lettered panels side by side. Call it from the
#'   `draw(page)` function of [exonly_draw()]: a panel opened inside another is placed relative to that one, and
#'   a warning says so.
#' @examples
#' pg <- exonly_page(60, 20, font = "sans")
#' fig <- exonly_draw(pg, function(p)
#'   exonly_panel(p, 0, 20, function(pen) with(pen, {
#'     hd("a", "A panel", 4, 4.4)
#'     seg(4, 10, 56, 10, ACC, 0.5)
#'     txt("52 mm of exon red", 4, 14)
#'   })))
#' exonly_panels(fig)
#' @export
exonly_panel <- function(page, top, height, draw) {
  if (!inherits(page, "exonly_page")) stop("page must be an exonly_page", call. = FALSE)
  if (!is.function(draw)) stop("draw must be a function of one argument, the pen", call. = FALSE)
  if (page$state$open > 0L)
    warning("exonly_panel() called inside another panel: the inner viewport is positioned ",
            "relative to the outer one, not to the page. Draw the panels one after another, or ",
            "use exonly_stack().", call. = FALSE)
  before <- length(page$state$rows)
  grid::pushViewport(grid::viewport(
    x = grid::unit(0, "npc"), y = grid::unit(page$height - top, "mm"),
    width = grid::unit(page$width, "mm"), height = grid::unit(height, "mm"),
    just = c("left", "top"), xscale = c(0, page$width), yscale = c(0, height)))
  page$state$open <- page$state$open + 1L
  on.exit({ page$state$open <- page$state$open - 1L; grid::popViewport() }, add = TRUE)
  draw(.exonly_pen(page, top, height))
  added <- page$state$rows
  invisible(.exonly_manifest(if (length(added) > before) added[(before + 1L):length(added)]
                             else list()))
}

## ---- the list of panels: the letter, title and rectangle of each, in canvas mm ------------------

.exonly_note <- function(page, top, height, letter, title, x, y, rect) {
  if (is.null(rect)) {
    r <- c(0, top, page$width, top + height)
    src <- "viewport"
  } else {
    if (!is.numeric(rect) || length(rect) != 4L)
      stop("rect must be c(x0, y0, x1, y1) in millimetres within the panel", call. = FALSE)
    r <- c(min(rect[c(1, 3)]), top + min(rect[c(2, 4)]),
           max(rect[c(1, 3)]), top + max(rect[c(2, 4)]))
    src <- "argument"
  }
  page$state$rows[[length(page$state$rows) + 1L]] <- list(
    letter = as.character(letter), title = as.character(title),
    x_mm = r[1], y_mm = r[2], w_mm = r[3] - r[1], h_mm = r[4] - r[2],
    letter_x_mm = as.numeric(x), letter_y_mm = top + as.numeric(y), rect_from = src)
  invisible(NULL)
}

.exonly_manifest <- function(rows) {
  if (!length(rows))
    return(data.table::data.table(
      letter = character(), title = character(), x_mm = numeric(), y_mm = numeric(),
      w_mm = numeric(), h_mm = numeric(), letter_x_mm = numeric(), letter_y_mm = numeric(),
      rect_from = character()))
  data.table::rbindlist(rows)
}

#' The panels of a figure
#'
#' Every panel letter of a figure with the area it belongs to, so that a slide or a page can place each panel
#' and each letter as an object of its own.
#'
#' @param x An [exonly_page()] or the figure [exonly_draw()] returned.
#' @return A `data.table`, one row per call of [exonly_pen]`$hd()`, with columns
#'   \describe{
#'     \item{`letter`, `title`}{as given to `hd()`}
#'     \item{`x_mm`, `y_mm`, `w_mm`, `h_mm`}{the rectangle of the panel, in mm from the top-left of the canvas}
#'     \item{`letter_x_mm`, `letter_y_mm`}{the position of the letter, also in canvas mm}
#'     \item{`rect_from`}{`"argument"` when `hd()` was given a `rect`; `"viewport"` when it was not, and the
#'       rectangle is the whole area of [exonly_panel()]}
#'   }
#' @details Where one [exonly_panel()] holds several lettered panels, give each `hd()` its `rect`; without it they
#'   all get the same rectangle.
#' @examples
#' pg <- exonly_page(60, 20, font = "sans")
#' fig <- exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen)
#'   pen$hd("a", "Title", 4, 4.4, rect = c(0, 0, 30, 20))))
#' exonly_panels(fig)
#' @export
exonly_panels <- function(x) {
  if (inherits(x, "exonly_figure")) return(x$panels[])
  if (!inherits(x, "exonly_page")) stop("x must be an exonly_page or an exonly_figure", call. = FALSE)
  .exonly_manifest(x$state$rows)
}

## ---- rows: panels that are stacked down a page --------------------------------------------------

#' A stackable row of a figure
#'
#' A height and a drawing function kept together, so that a figure can be put together from rows chosen at run
#' time.
#'
#' @param height Row height in mm.
#' @param draw A function of one argument, the pen. See [exonly_pen].
#' @param n_panels How many lettered panels the row contains. It is only stored, for your own use, such as
#'   finding the first letter of the next row.
#' @return An object of class `exonly_row`.
#' @seealso [exonly_stack()], [exonly_draw_row()]
#' @examples
#' r <- exonly_row(20, function(pen) pen$txt("a row", 4, 10))
#' exonly_rows_height(list(r, r))
#' @export
exonly_row <- function(height, draw, n_panels = 1L) {
  if (!is.numeric(height) || length(height) != 1L || !is.finite(height) || height <= 0)
    stop("height must be a single positive number of millimetres", call. = FALSE)
  if (!is.function(draw)) stop("draw must be a function of one argument, the pen", call. = FALSE)
  structure(list(height = as.numeric(height), draw = draw,
                 n_panels = as.integer(n_panels)), class = "exonly_row")
}

#' The total height of a list of rows
#'
#' The `height` to give [exonly_page()] for a figure made of rows.
#'
#' @param rows A list of [exonly_row()]s.
#' @return The sum of the heights, in mm.
#' @examples
#' exonly_rows_height(list(exonly_row(20, function(pen) NULL), exonly_row(15, function(pen) NULL)))      # 35
#' @export
exonly_rows_height <- function(rows) {
  if (!is.list(rows) || !all(vapply(rows, inherits, logical(1), "exonly_row")))
    stop("rows must be a list of exonly_row objects", call. = FALSE)
  sum(vapply(rows, function(r) r$height, numeric(1)))
}

#' Stack rows down the page
#'
#' Draws each row with [exonly_panel()], one below the other.
#'
#' @param page An [exonly_page()].
#' @param rows A list of [exonly_row()]s.
#' @param top Where the first row starts, in mm from the top of the page.
#' @return Invisibly, the rows added to the table of [exonly_panels()].
#' @examples
#' rows <- list(exonly_row(10, function(pen) pen$txt("first", 4, 5)),
#'              exonly_row(10, function(pen) pen$txt("second", 4, 5)))
#' pg <- exonly_page(40, exonly_rows_height(rows), font = "sans")
#' fig <- exonly_draw(pg, function(p) exonly_stack(p, rows))
#' @export
exonly_stack <- function(page, rows, top = 0) {
  if (!is.list(rows) || !all(vapply(rows, inherits, logical(1), "exonly_row")))
    stop("rows must be a list of exonly_row objects", call. = FALSE)
  before <- length(page$state$rows)
  y <- top
  for (r in rows) { exonly_panel(page, y, r$height, r$draw); y <- y + r$height }
  added <- page$state$rows
  invisible(.exonly_manifest(if (length(added) > before) added[(before + 1L):length(added)]
                             else list()))
}

#' One row alone on its own canvas
#'
#' Draws a single row at any width, without the figure it belongs to.
#'
#' @param row An [exonly_row()].
#' @param width Canvas width in mm.
#' @param ... Passed to [exonly_page()], so `font`, `draw_letters` and `palette` apply.
#' @return An `exonly_figure`, as [exonly_draw()] returns.
#' @examples
#' r <- exonly_row(20, function(pen) pen$hd("a", "Alone", 4, 4.4))
#' fig <- exonly_draw_row(r, 60, font = "sans")
#' exonly_panels(fig)
#' @export
exonly_draw_row <- function(row, width, ...) {
  if (!inherits(row, "exonly_row")) stop("row must be an exonly_row", call. = FALSE)
  page <- exonly_page(width, row$height, ...)
  exonly_draw(page, function(p) exonly_panel(p, 0, row$height, row$draw))
}
