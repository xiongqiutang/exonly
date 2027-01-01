## The plot layer: style, axis helpers, the page and its pen, files, and the ggplot2 functions.
## No bare data.table idiom (`:=`, `.N`, `%chin%`) here: test_dir() does not run tests inside the package's namespace.

## ---- style ----------------------------------------------------------------------------------------

test_that("pt() is the exact point-to-lwd conversion and enforces no floor by default", {
  ## grid's lwd is 1/96 inch and a typographic point is 1/72, so the factor is 0.75
  expect_identical(exonly_lwd(0.75), 1)
  expect_identical(exonly_lwd(0.5), 0.5 / 0.75)
  w <- c(0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.9, 1.0, 1.2, 1.4, 1.6, 2.0, 2.2, 2.6)
  expect_identical(exonly_lwd(w), w / 0.75)
  expect_silent(exonly_lwd(0.25))
  expect_warning(exonly_lwd(0.25, min_lwd = 0.4), "below the page's min_lwd")
})

test_that("the style carries three sizes, five aliases and the hexes of the default palette", {
  st <- exonly_style()
  expect_identical(c(st$FS_PANEL, st$FS_TITLE, st$FS_TEXT), c(8, 7, 6.5))
  expect_identical(st$FS_HEAD, st$FS_TITLE)
  expect_identical(st$FS_ROW, st$FS_TITLE)
  expect_identical(st$FS_LAB, st$FS_TEXT)
  expect_identical(st$FS_SMALL, st$FS_TEXT)
  expect_identical(st$FS_RATIO, st$FS_PANEL)
  ## the default palette: exon and its tint, intron, assay and its tint
  expect_identical(st$palette, "v2")
  expect_identical(unname(st$ACC), "#E7574F")
  expect_identical(unname(st$ACCL), "#FCEAE9")
  expect_identical(unname(st$INT), "#2D96DE")
  expect_identical(unname(st$READ), "#9755AA")
  expect_identical(unname(st$READL), "#D8BFDF")
  n <- exonly_style("npg")
  expect_identical(unname(unlist(n[c("ACC", "ACCL", "INT", "READ", "READL")])), c("#E64B35", "#FDE6E1", "#4DBBD5", "#3C5488", "#B3BDD6"))
  expect_identical(st$INK, "#000000")
  expect_identical(st$TXT, st$INK)
  ## dash patterns: two on and two off, one on and three off
  expect_identical(st$REF, "22")
  expect_identical(st$HAIR, "13")
})

test_that("exonly_pal offers four palettes and defaults to v2, as everything that draws does", {
  expect_identical(exonly_pal(), exonly_pal("v2"))
  for (f in c("exonly_style", "exonly_page", "theme_exonly", "scale_colour_exonly", "scale_fill_exonly",
              "exonly_plot_calibration", "exonly_screen_figures", "exonly_screen_report"))
    expect_identical(formals(get(f, envir = asNamespace("exonly")))$palette, "v2", info = f)
  expect_identical(names(exonly_pal()), c("exon", "tint", "intron", "assay", "frag"))
  expect_false(identical(unname(exonly_pal("okabe")), unname(exonly_pal("npg"))))
  expect_identical(unname(exonly_pal("okabe")[["intron"]]), "#0072B2")
  expect_length(exonly_pal(n = 3), 3L)
  expect_error(exonly_pal(n = 9), "between 1 and 5")
})

test_that("the ggplot2 unit conversions invert grid's", {
  .pt <- 72.27 / 25.4; .stroke <- 96 / 25.4
  ## ggplot2 draws a line with lwd = linewidth * .pt
  expect_equal(exonly_linewidth(0.4) * .pt, exonly_lwd(0.4))
  ## and a point with fontsize = size * .pt + stroke * .stroke / 2 and lwd = stroke * .stroke / 2
  z <- exonly_point_size(1.15, 0.45)
  expect_equal(z[["stroke"]] * .stroke / 2, exonly_lwd(0.45))
  expect_equal(z[["size"]] * .pt + z[["stroke"]] * .stroke / 2, 1.15 * .pt)
  expect_error(exonly_point_size(0.1, 2.6), "wider than the symbol")
})

## ---- the axis helpers ---------------------------------------------------------------------------

test_that("exonly_axis_map maps a value, or its logarithm, linearly onto the axis", {
  AX <- c(24, 86); LO <- 0.03; HI <- 60
  lx <- exonly_axis_map(c(LO, HI), AX, log = TRUE)
  for (v in c(0.03, 0.1, 0.3, 1, 3, 10, 30, 60))
    expect_identical(lx(v),
                     AX[1] + (AX[2] - AX[1]) * (log10(v) - log10(LO)) / (log10(HI) - log10(LO)))
  ## a y axis is the same map with `to` reversed, because the pen's y runs downwards
  ly <- exonly_axis_map(c(LO, HI), c(74, 12), log = TRUE)
  expect_identical(ly(LO), 74)
  expect_identical(ly(HI), 12)
  ## and so is the axis of a gene on the minus strand
  gx <- exonly_axis_map(c(100, 200), c(22, 118))
  gm <- exonly_axis_map(c(100, 200), c(118, 22))
  expect_identical(gx(100), 22)
  expect_identical(gm(100), 118)
  expect_error(exonly_axis_map(c(0, 10), c(0, 1), log = TRUE), "positive range")
  expect_error(exonly_axis_map(c(5, 5), c(0, 1)), "must span a range")
})

test_that("exonly_nice takes the padding above the largest value as an argument", {
  a <- exonly_nice(1.37)
  b <- exonly_nice(1.37, pad = 1.10)
  expect_equal(a$max, 1.37 * 1.08)
  expect_equal(b$max, 1.37 * 1.10)
  expect_identical(a$ticks, seq(0, 1.4, by = 0.5))
  expect_true(all(a$ticks <= a$max))
  expect_error(exonly_nice(1e9), "larger than the biggest candidate step")
  expect_error(exonly_nice(-1), "positive finite")
})

test_that("exonly_ticklab writes whole numbers with or without a thousands separator", {
  expect_identical(exonly_ticklab(c(0, 4000, 8458)), format(c(0, 4000, 8458)))
  expect_identical(exonly_ticklab(c(0, 4000, 8458), big_mark = TRUE)[3], "8,458")
  expect_identical(exonly_ticklab(c(0, 0.5, 1)), c("0.0", "0.5", "1.0"))
})

test_that("exonly_title_offset grows with the longest label, above a minimum", {
  expect_equal(exonly_title_offset(c("0", "1")), 5.6)              # the minimum
  expect_equal(exonly_title_offset(c("0", "1,000")), 3.4 + 1.25 * 5)
})

test_that("exonly_decade_labels writes 1 and 0.1 plainly and the rest as superscripts", {
  l <- exonly_decade_labels(-4:1)
  expect_type(l, "list")
  expect_identical(l[[4]], "0.1")
  expect_identical(l[[5]], "1")
  expect_identical(l[[6]], "10")
  expect_true(is.call(l[[1]]))                                      # 1e-4
  expect_identical(deparse(l[[1]]), "10^-4")
  expect_false(grepl("L", deparse(exonly_decade_labels(-4L)[[1]]), fixed = TRUE))
  ## plain is the largest exponent written as a plain number
  expect_true(is.call(exonly_decade_labels(2, plain = 1L)[[1]]))
})

## ---- the font resolver --------------------------------------------------------------------------

test_that("the font resolver names its substitution, because neither device will", {
  skip_if_not_installed("systemfonts")
  expect_identical(exonly_font("sans", quiet = TRUE), "sans")
  ## a family that does not exist: the device would put another in its place without a warning
  expect_warning(f <- exonly_font("ExonlyNoSuchFamilyXYZ"), "falling back to \"sans\"")
  expect_identical(f, "sans")
  expect_silent(exonly_font("ExonlyNoSuchFamilyXYZ", quiet = TRUE))
  expect_warning(g <- exonly_font(c("ExonlyNoSuchFamilyXYZ", "sans")), "is not installed; using")
  expect_identical(g, "sans")
  expect_error(exonly_font(character()), "one or more family names")
})

## ---- the page, the pen and the coordinate system --------------------------------------------------

test_that("exonly_page refuses a page it cannot draw", {
  expect_error(exonly_page(0, 10, font = "sans"), "positive number of millimetres")
  expect_error(exonly_page(10, NA, font = "sans"), "positive number of millimetres")
  expect_error(exonly_page(10, 10, font = "sans", draw_letters = NA), "TRUE or FALSE")
  expect_error(exonly_page(10, 10, font = "sans", res = -1), "dots per inch")
  pg <- exonly_page(180, 86, font = "sans")
  expect_s3_class(pg, "exonly_page")
  expect_identical(c(pg$width, pg$height), c(180, 86))
  expect_identical(pg$res, 600)
})

## Evaluates expr with a null device open. grid.grabExpr() called with no device open opens the default one and leaves an
## Rplots.pdf in the test directory.
.grab_null <- function(expr) {
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(if (grDevices::dev.cur() > 1L) invisible(grDevices::dev.off()), add = TRUE)
  }
  expr
}

test_that("a panel keeps its own height after a later one has opened", {
  pg <- exonly_page(60, 80, font = "sans")
  keep <- list()
  .grab_null(grid::grid.grabExpr({
    exonly_panel(pg, 0, 20, function(pen) keep$a <<- pen)
    exonly_panel(pg, 20, 50, function(pen) keep$b <<- pen)
  }, device = function(...) grDevices::pdf(NULL)))
  expect_identical(keep$a$HV, 20)
  expect_identical(keep$b$HV, 50)
  ## uy(0) is the top of the panel, which is its height in native units
  expect_equal(as.numeric(keep$a$uy(0)), 20)
  expect_equal(as.numeric(keep$b$uy(0)), 50)
  expect_equal(as.numeric(keep$a$uy(5)), 15)
})

test_that("W and H come from the page, not from whatever W the caller happens to have", {
  W <- 3; H <- 3                                  # must not be read
  pg <- exonly_page(180, 86, font = "sans")
  got <- NULL
  .grab_null(grid::grid.grabExpr(exonly_panel(pg, 0, 86, function(pen) got <<- c(pen$W, pen$H)),
                                 device = function(...) grDevices::pdf(NULL)))
  expect_identical(got, c(180, 86))
  expect_identical(c(W, H), c(3, 3))
})

test_that("a nested panel is a warning, not a silently wrong height", {
  pg <- exonly_page(60, 80, font = "sans")
  expect_warning(
    .grab_null(grid::grid.grabExpr(
      exonly_panel(pg, 0, 40, function(pen) exonly_panel(pg, 0, 10, function(q) NULL)),
      device = function(...) grDevices::pdf(NULL))),
    "called inside another panel")
})

## ---- the panel manifest ---------------------------------------------------------------------------

test_that("the manifest carries the rectangle AND the letter, and says which is which", {
  pg <- exonly_page(180, 86, font = "sans")
  fig <- exonly_draw(pg, function(p) exonly_panel(p, 0, 86, function(pen) {
    pen$hd("a", "Beta nuclei", 4, 4.4, rect = c(0, 0, 90, 86))
    pen$hd("b", "Cut-site odds ratio", 92, 4.4)      # no rect: falls back to the viewport
  }))
  m <- exonly_panels(fig)
  expect_true(all(c("letter", "title", "x_mm", "y_mm", "w_mm", "h_mm",
                    "letter_x_mm", "letter_y_mm", "rect_from") %in% names(m)))
  expect_identical(nrow(m), 2L)
  expect_identical(m$letter, c("a", "b"))
  expect_identical(m$w_mm, c(90, 180))
  expect_identical(m$rect_from, c("argument", "viewport"))
  expect_identical(m$letter_x_mm, c(4, 92))
  ## y is absolute: the top of the panel plus the y given to hd()
  expect_identical(m$letter_y_mm, c(4.4, 4.4))
})

test_that("the manifest offsets by the panel top and needs no de-duplication", {
  rows <- list(exonly_row(20, function(pen) pen$hd("a", "First", 4, 4.4)),
               exonly_row(30, function(pen) pen$hd("b", "Second", 4, 4.4)))
  pg <- exonly_page(60, exonly_rows_height(rows), font = "sans")
  fig <- exonly_draw(pg, function(p) exonly_stack(p, rows))
  m <- exonly_panels(fig)
  expect_identical(nrow(m), 2L)
  expect_identical(m$letter_y_mm, c(4.4, 24.4))
  expect_identical(m$y_mm, c(0, 20))
  expect_identical(m$h_mm, c(20, 30))
  expect_identical(nrow(unique(m)), 2L)
  expect_identical(exonly_rows_height(rows), 50)
})

test_that("draw_letters = FALSE removes the letter and keeps the manifest row", {
  ink <- function(letters_on) {
    pg <- exonly_page(40, 20, font = "sans", draw_letters = letters_on)
    f <- tempfile(fileext = ".png")
    ragg::agg_png(f, width = 40 / 25.4, height = 20 / 25.4, units = "in", res = 150,
                  background = "white")
    grid::grid.newpage()
    grid::grid.draw(exonly_draw(pg, function(p)
      exonly_panel(p, 0, 20, function(pen) pen$hd("a", "", 4, 6)))$grob)
    invisible(grDevices::dev.off())
    n <- sum(png::readPNG(f)[, , 1] < 0.5)
    unlink(f)
    list(dark = n, rows = nrow(exonly_panels(pg)))
  }
  skip_if_not_installed("ragg")
  skip_if_not_installed("png")
  on <- ink(TRUE); off <- ink(FALSE)
  expect_gt(on$dark, 0)              # the letter is ink
  expect_identical(off$dark, 0L)     # and nothing else was drawn
  expect_identical(on$rows, 1L)
  expect_identical(off$rows, 1L)
})

test_that("exonly_draw_row puts one panel alone on its own canvas", {
  r <- exonly_row(20, function(pen) pen$hd("a", "Alone", 4, 4.4))
  fig <- exonly_draw_row(r, 60, font = "sans")
  expect_s3_class(fig, "exonly_figure")
  expect_identical(c(fig$page$width, fig$page$height), c(60, 20))
  expect_identical(nrow(exonly_panels(fig)), 1L)
  expect_error(exonly_draw_row(function() NULL, 60), "must be an exonly_row")
  expect_error(exonly_stack(exonly_page(10, 10, font = "sans"), list(1)),
               "list of exonly_row objects")
})

## ---- rendering ------------------------------------------------------------------------------------

test_that("the draw function runs exactly ONCE however many devices are written", {
  calls <- 0L
  pg <- exonly_page(40, 20, font = "sans")
  fig <- exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen) {
    calls <<- calls + 1L
    pen$seg(2, 10, 38, 10)
  }))
  expect_identical(calls, 1L)
  skip_if_not_installed("ragg")
  d <- file.path(tempfile("exonly-save"))
  exonly_save(fig, "once", dir = d, pdf = FALSE, quiet = TRUE)
  expect_identical(calls, 1L)        # saving renders the captured figure
  expect_true(file.exists(file.path(d, "once.png")))
  unlink(d, recursive = TRUE)
})

test_that("a captured figure replays pixel for pixel", {
  skip_if_not_installed("ragg")
  skip_if_not_installed("png")
  body <- function(pen) with(pen, {
    hd("a", "Replay", 4, 4.4)
    seg(4, 10, 56, 10, ACC, 0.5)
    seg(4, 14, 56, 14, INK, 0.4, lty = REF)
    box(10, 18, 30, 24, ACCL, INK, r = 0.25)
    pts(c(12, 20, 28), c(30, 28, 32), pch = 21, size = 1.15, col = INK, fill = "white", lwd = 0.45)
    txt("600 dpi", 4, 36, FS_TEXT)
    txtv("rotated", 50, 30, FS_TEXT)
  })
  W <- 60; H <- 40; f1 <- tempfile(fileext = ".png"); f2 <- tempfile(fileext = ".png")
  ## drawn straight to the device
  ragg::agg_png(f1, width = W / 25.4, height = H / 25.4, units = "in", res = 600,
                background = "white")
  grid::grid.newpage()
  exonly_panel(exonly_page(W, H, font = "sans"), 0, H, body)
  invisible(grDevices::dev.off())
  ## captured once, then replayed
  pg <- exonly_page(W, H, font = "sans")
  exonly_save(exonly_draw(pg, function(p) exonly_panel(p, 0, H, body)),
              basename(tools::file_path_sans_ext(f2)), dir = dirname(f2), pdf = FALSE,
              quiet = TRUE)
  expect_true(file.exists(f2))
  expect_identical(tools::md5sum(f1)[[1]], tools::md5sum(f2)[[1]])
  unlink(c(f1, f2))
})

test_that("exonly_save takes an explicit directory and refuses a path in the stem", {
  skip_if_not_installed("ragg")
  pg <- exonly_page(40, 20, font = "sans")
  fig <- exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen) pen$seg(2, 10, 38, 10)))
  expect_error(exonly_save(fig, "sub/dir/name"), "bare file name")
  d <- tempfile("exonly-dir")
  m <- exonly_save(fig, "f", dir = d, pdf = FALSE, quiet = TRUE)   # dir is created
  expect_true(file.exists(file.path(d, "f.png")))
  expect_identical(unname(attr(m, "files")[["png"]]), file.path(d, "f.png"))
  unlink(d, recursive = TRUE)
})

test_that("an unanswerable font check keeps the family asked for instead of downgrading it", {
  ## systemfonts can fail in a session where the font is installed. Falling back to "sans" would then redraw every
  ## figure in another face, so the family asked for is kept, with a warning.
  skip_if_not_installed("systemfonts")
  ## what .exonly_match_path() returns then: NA with the error as an attribute
  broken <- function(...)
    structure(NA_character_,
              exonly_error = "'names' attribute [6160795272] must be the same length as the vector [2]")
  with_mocked_bindings(
    {
      expect_warning(got <- exonly_font(), "NOT verified")
      expect_identical(got, "Arial")                     # not "sans"
      expect_warning(g2 <- exonly_font(c("Helvetica", "sans")), "NOT verified")
      expect_identical(g2, "Helvetica")                  # the first of the chain
      expect_silent(exonly_font(quiet = TRUE))
    },
    .exonly_match_path = broken,
    .package = "exonly")
  ## a family that is really absent still falls back
  expect_warning(f <- exonly_font("ExonlyNoSuchFamilyQ7"), "falling back")
  expect_identical(f, "sans")
})

test_that("the package warms systemfonts at load, so the check runs in the usual ordering", {
  ## loading some annotation packages first makes systemfonts fail for the rest of the session, so .onLoad() asks it once
  skip_if_not_installed("systemfonts")
  cache <- get(".exonly_font_cache", envir = asNamespace("exonly"))
  expect_true("fallback" %in% ls(cache))
  expect_true(is.character(cache$fallback) || is.na(cache$fallback))
})

test_that("mark() refuses the sample index, because 1 and 2 are both TRUE", {
  ## mark(x, y, k) with the index of the sample would draw the filled symbol for both samples
  pg <- exonly_page(40, 20, font = "sans")
  err <- NULL
  exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen) with(pen, {
    err <<- tryCatch({ mark(5, 5, 2L); NA_character_ }, error = conditionMessage)
    mark(10, 5, TRUE)                      # a logical is accepted
    mark(15, 5, FALSE)
  })))
  expect_match(err, "must be one TRUE or FALSE")
  expect_match(err, "k == 2L", fixed = TRUE)
})

test_that("nothing in the plot layer writes a file of its own", {
  ## the plot layer runs in an empty working directory, which must be empty afterwards
  wd <- tempfile("exonly-pure"); dir.create(wd)
  old <- setwd(wd); on.exit({ setwd(old); unlink(wd, recursive = TRUE) }, add = TRUE)
  ## a stray Rplots.pdf appears only when no device is open, so every device is closed first
  while (grDevices::dev.cur() > 1L) invisible(grDevices::dev.off())
  pg <- exonly_page(40, 20, font = "sans")
  exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen) pen$hd("a", "t", 4, 6)))
  set.seed(7)
  se <- stats::runif(400, 0.02, 0.14)
  cal <- exonly_calibrate(se, stats::rnorm(400, 0, 0.02 + se), n_windows = 12L)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::ggplot_build(exonly_plot_calibration(cal, base_family = "sans"))
  }
  expect_identical(list.files(wd, recursive = TRUE, all.files = TRUE, no.. = TRUE), character())
  expect_identical(unname(grDevices::dev.cur()), 1L)   # and no device is left open
})

## ---- the ggplot2 layer ------------------------------------------------------------------------------

test_that("theme_exonly has no grey, no grid and the line widths of the style", {
  skip_if_not_installed("ggplot2")
  th <- theme_exonly(base_family = "sans")
  expect_s3_class(th, "theme")
  expect_s3_class(th$panel.grid, "element_blank")
  expect_s3_class(th$panel.border, "element_blank")
  expect_identical(th$axis.line$colour, "#000000")
  expect_equal(th$axis.line$linewidth, exonly_linewidth(0.5))
  expect_equal(as.numeric(th$axis.ticks.length), 1.0)
  expect_identical(th$axis.text$size, 6.5)
  expect_identical(th$plot.tag$size, 8)
})

test_that("the discrete scales come from the palette", {
  skip_if_not_installed("ggplot2")
  expect_s3_class(scale_colour_exonly(), "ScaleDiscrete")
  expect_s3_class(scale_fill_exonly(), "ScaleDiscrete")
})

## a calibration with known intercept A and slope B
exonly_test_fake_cal <- function(A = 0.02, B = 1.05, n = 600L, seed = 11L) {
  set.seed(seed)
  se <- stats::runif(n, 0.02, 0.14)
  exonly_calibrate(se, stats::rnorm(n, 0, A + B * se), n_windows = 12L)
}

test_that("exonly_plot_calibration returns a plot whose frame is the CSV the user asked for", {
  skip_if_not_installed("ggplot2")
  cal <- exonly_test_fake_cal()
  p <- exonly_plot_calibration(cal, base_family = "sans")
  expect_s3_class(p, "ggplot")
  fr <- exonly_frame(p)
  expect_identical(names(fr), c("dataset", "win", "n", "se_mid", "sdL", "A", "B", "r2"))
  expect_identical(nrow(fr), 12L)
  expect_equal(unique(fr$A), cal$A)
  expect_equal(unique(fr$B), cal$B)
  expect_equal(unique(fr$r2), cal$r2)
  expect_equal(fr$sdL, cal$windows$sdL)
  ## building the plot finds a scale or an aesthetic that does not exist
  b <- ggplot2::ggplot_build(p)
  expect_gt(length(b$data), 3L)
  ## x starts at 0 so that the intercept is on the panel, and y ends at 1.1 times the largest value
  expect_equal(b$layout$panel_params[[1]]$x.range[1], 0, tolerance = 1e-8)
  expect_equal(max(b$layout$panel_params[[1]]$y.range), max(cal$windows$sdL) * 1.1,
               tolerance = 1e-8)
  ## the frame is kept when something is added to the plot
  expect_identical(nrow(exonly_frame(p + ggplot2::labs(title = "x"))), 12L)
})

test_that("exonly_plot_calibration overlays several datasets and names them", {
  skip_if_not_installed("ggplot2")
  a <- exonly_test_fake_cal(A = 0.008, B = 1.16, seed = 1L)
  b <- exonly_test_fake_cal(A = 0.035, B = 0.96, seed = 2L)
  p <- exonly_plot_calibration(list(low = a, high = b), base_family = "sans")
  fr <- exonly_frame(p)
  expect_identical(nrow(fr), 24L)
  expect_identical(levels(fr$dataset), c("low", "high"))
  expect_equal(nrow(unique(fr[, c("dataset", "A"), with = FALSE])), 2L)
  expect_silent(invisible(ggplot2::ggplot_build(p)))
  expect_error(exonly_plot_calibration(list(a, b)), "name the list")
})

test_that("exonly_plot_calibration refuses an n_windows it cannot honour", {
  skip_if_not_installed("ggplot2")
  cal <- exonly_test_fake_cal()
  expect_error(exonly_plot_calibration(cal, n_windows = 8L), "cannot re-window")
  expect_error(exonly_plot_calibration(42), "must be the list exonly_calibrate")
  expect_error(exonly_plot_calibration(data.frame(a = 1)), "must carry per-gene")
})

test_that("exonly_plot_calibration accepts per-gene columns and calibrates them itself", {
  skip_if_not_installed("ggplot2")
  set.seed(3)
  se <- stats::runif(500, 0.02, 0.14)
  d <- data.frame(se = se, log_fold = stats::rnorm(500, 0, 0.02 + se))
  p <- exonly_plot_calibration(d, n_windows = 10L, base_family = "sans")
  expect_identical(nrow(exonly_frame(p)), 10L)
})

test_that("exonly_ggsave writes at the size the plot was designed for", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ragg")
  skip_if_not_installed("png")
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point() + theme_exonly(base_family = "sans")
  attr(p, "exonly_width_mm") <- 86; attr(p, "exonly_height_mm") <- 34
  d <- tempfile("exonly-gg"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- exonly_ggsave(p, "bins", dir = d, res = 150, pdf = FALSE, quiet = TRUE)
  ## ragg cuts the size down to whole pixels: 86 mm at 150 dpi is 507.87, drawn as 507
  dim <- dim(png::readPNG(f[["png"]]))
  expect_lt(abs(dim[2] - 86 / 25.4 * 150), 1)
  expect_lt(abs(dim[1] - 34 / 25.4 * 150), 1)
})

test_that("a figure that fails to draw leaves no graphics device open", {
  skip_if_not_installed("ragg")
  pg <- exonly_page(60, 20, font = "sans")
  fig <- exonly_draw(pg, function(p)
    exonly_panel(p, 0, 20, function(pen) pen$txt("hello", 4, 10)))
  fig$grob <- grid::gTree(children = grid::gList(grid::textGrob("x")),
                          cl = "exonly_broken_grob")
  makeContent.exonly_broken_grob <- function(x) stop("boom")
  registerS3method("makeContent", "exonly_broken_grob", makeContent.exonly_broken_grob,
                   envir = asNamespace("grid"))
  before <- grDevices::dev.list()
  expect_error(exonly_save(fig, "broken", dir = tempfile(), pdf = FALSE, quiet = TRUE), "boom")
  expect_identical(grDevices::dev.list(), before)
})

## ---- file names, letters and numbers ------------------------------------------------------------

test_that("a file is written whatever is in its path, and an unwritable folder is an error", {
  skip_if_not_installed("ragg")
  fig <- exonly_draw(exonly_page(40, 20, font = "sans"), function(p) exonly_panel(p, 0, 20, function(pen) pen$txt("a", 4, 6)))
  d <- file.path(tempfile("pc-"), "5%d"); f <- attr(exonly_save(fig, "10%_x", dir = d, quiet = TRUE), "files")
  expect_true(all(file.exists(f))); expect_setequal(list.files(d), c("10%_x.png", "10%_x.pdf"))
  skip_on_os("windows"); skip_if(Sys.info()[["effective_user"]] == "root")
  Sys.chmod(d, "555"); on.exit(Sys.chmod(d, "755")); expect_error(exonly_save(fig, "y", dir = d, pdf = FALSE, quiet = TRUE), "cannot write")
})

test_that("letters that Arial lacks are seen, whatever they are drawn in", {
  far <- exonly:::.exonly_beyond_arial; t <- grid::textGrob
  expect_false(far(t("Gene1 \u00b1 \u2265 \u03b2"))); expect_true(far(t("\u5bf9\u7167"))); expect_false(far(grid::rectGrob()))
  expect_true(far(grid::gTree(children = grid::gList(t("a"), t(quote(italic("\u8f6c")))))))
})

test_that("a number is never written as a power", {
  expect_identical(exonly:::.exonly_num(c(1e5, 2e5, 3e6)), c("100,000", "200,000", "3,000,000"))
})

test_that("a page hook of the session does not move what is drawn", {
  old <- getHook("grid.newpage"); on.exit(setHook("grid.newpage", old, "replace"))
  setHook("grid.newpage", function() grid::pushViewport(grid::viewport(width = 0.5)))
  s <- exonly_screen_transgene(fx_tg(300L)); f <- exonly_screen_figures(s, font = "sans", res = 100)
  expect_length(f, 6L); expect_length(getHook("grid.newpage"), length(old) + 1L)
})
