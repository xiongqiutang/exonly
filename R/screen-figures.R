## Every figure of a genome-wide screen, from one call. Each part of the result is a figure of its own, without
## letter, title or page. The functions read the screen and compute no score, limit or verdict; two things are
## derived for drawing only: the uncorrected interval of a window's odds ratio, and the line on which the
## adjusted P of step 1 equals its limit. Labels, axis ends and keys follow the rules stated beside the code, and
## all distances are fixed, so that nothing has to be moved by hand for another dataset.

## the fixed distances, in mm

.exonly_slots <- function() {
  list(plot = 40,           # a plot with two continuous axes: 40 x 40 mm
       name = 3.0,          # one position on an axis that carries a name written upward
       mark = 2.0,          # one position that carries a mark only: a rank, a bin
       plot_max = 60,       # the width of a profile along a gene or around a window
       margin = 2.0)        # canvas edge to the ink
}

## ---- drawing one part on a canvas fitted to its ink ---------------------------------------------

## Run body(pen) with its origin (ox, oy) mm from the top-left of the page. The pen's ux() and uy() are native
## units, so an inner viewport with shifted scales moves everything the body draws.
.exonly_at <- function(page, ox, oy, body) {
  exonly_panel(page, 0, page$height, function(pen) {
    grid::pushViewport(grid::viewport(xscale = c(-ox, page$width - ox),
                                      yscale = c(oy, page$height + oy)))
    on.exit(grid::popViewport(), add = TRUE)
    body(pen)
  })
}

## A ragg device opened after one of another resolution keeps the text metrics of the last type size used, and
## sets text up to 0.8 mm off its place without a warning. Asking it for the metrics of a type size nothing is
## drawn in makes it load its own. Every device this file or exonly_save() opens is primed in this way.
.exonly_prime_device <- function(family) {
  invisible(grid::convertHeight(grid::grobHeight(grid::textGrob(
    "Mg", gp = grid::gpar(fontsize = 1.37, fontfamily = family))), "mm", valueOnly = TRUE))
}

## where the ink of a drawing lies on a w x h mm canvas: c(left, right, top, bottom), in mm from the top-left,
## and whether any of it touches the edge
.exonly_ink <- function(w, h, draw, res, family) {
  cap <- ragg::agg_capture(width = w / 25.4, height = h / 25.4, units = "in", res = res,
                           background = "white")
  dv <- grDevices::dev.cur()
  on.exit(invisible(grDevices::dev.off(dv)), add = TRUE)
  .exonly_newpage()
  .exonly_prime_device(family)
  draw()
  r <- cap(native = TRUE)
  wp <- ncol(r); hp <- nrow(r)
  m <- matrix(as.integer(r), nrow = wp, ncol = hp)        # [x, y]: a nativeRaster is stored row by row
  ink <- m != m[1L, 1L]
  xs <- which(rowSums(ink) > 0L); ys <- which(colSums(ink) > 0L)
  if (!length(xs)) stop("a figure drew nothing", call. = FALSE)
  k <- res / 25.4
  c(left = (min(xs) - 1) / k, right = max(xs) / k, top = (min(ys) - 1) / k, bottom = max(ys) / k,
    edge = as.numeric(min(xs) == 1L || max(xs) == wp || min(ys) == 1L || max(ys) == hp))
}

## Draw `body` on a canvas that is its ink plus the margin: once on a scratch canvas to find the ink, then on one
## of that size, both at the resolution of the figure. The result is measured again, because a misplaced text
## would be cut off or leave a wrong margin; it is drawn anew when it is off, and refused after three tries.
.exonly_fit <- function(body, family, res, palette) {
  S <- .exonly_slots()
  tol <- max(0.35, 2 * 25.4 / res)                  # two pixels, where a pixel is that large
  for (attempt in seq_len(3L)) {
    ## the scratch canvas: 240 x 150 mm, twice that if the figure does not fit
    for (f in c(1, 2)) {
      bw <- 240 * f; bh <- 150 * f; ox <- 60 * f; oy <- 40 * f
      big <- exonly_page(bw, bh, font = family, palette = palette, res = res, quiet_font = TRUE)
      b <- .exonly_ink(bw, bh, function() .exonly_at(big, ox, oy, body), res, family)
      if (b[["edge"]] == 0) break
    }
    if (b[["edge"]] > 0)
      stop("a figure is larger than the ", bw, " x ", bh, " mm it is measured on: a screen with this ",
           "many genes or exons in one part cannot be drawn at the fixed spacing.", call. = FALSE)
    W <- ceiling((b[["right"]] - b[["left"]] + 2 * S$margin) * 10) / 10
    H <- ceiling((b[["bottom"]] - b[["top"]] + 2 * S$margin) * 10) / 10
    page <- exonly_page(W, H, font = family, palette = palette, res = res, quiet_font = TRUE)
    fig <- exonly_draw(page, function(p) {
      .exonly_prime_device(family)
      .exonly_at(p, S$margin - (b[["left"]] - ox), S$margin - (b[["top"]] - oy), body)
    })
    v <- .exonly_ink(W, H, function() grid::grid.draw(fig$grob), res, family)
    mar <- c(v[["left"]], W - v[["right"]], v[["top"]], H - v[["bottom"]])
    if (v[["edge"]] == 0 && all(abs(mar - S$margin) <= tol)) return(fig)
  }
  stop("a figure's ink is not where it was measured (margins of ", paste(sprintf("%.2f", mar), collapse = ", "),
       " mm where ", S$margin, " was asked for), three times running. Something is being drawn ",
       "differently from one pass to the next in this session; draw in a fresh R session.", call. = FALSE)
}

## ---- small rules shared by the parts ------------------------------------------------------------

## the 1-3-10 ladder a log axis of ratios is labelled on
.exonly_ladder13 <- function() sort(as.vector(outer(c(1, 3), 10^(-6:6))))
## a finer one, for ranges that would get only one or two ticks from it
.exonly_ladder_fine <- function() sort(as.vector(outer(c(1, 1.5, 2, 3, 5, 7), 10^(-6:6))))

## a log axis over [lo, hi]: its two ends on the ladder, and its ticks, which are every rung, or those of the
## coarse ladder or the decades where they would be more than `max_ticks`
.exonly_log_axis <- function(lo, hi, ladder = .exonly_ladder13(), coarse = 10^(-6:6), max_ticks = 8L) {
  a <- max(ladder[ladder <= lo * (1 + 1e-9)]); b <- min(ladder[ladder >= hi * (1 - 1e-9)])
  tk <- ladder[ladder >= a * (1 - 1e-9) & ladder <= b * (1 + 1e-9)]
  for (r in list(coarse, 10^(-6:6))) if (length(tk) > max_ticks) tk <- r[r >= a * (1 - 1e-9) & r <= b * (1 + 1e-9)]
  list(range = c(a, b), ticks = tk)
}

## move labels apart: no two closer than `sep`, the block kept where it was on average, inside [lo, hi]
.exonly_spread <- function(y, sep, lo, hi) {
  if (length(y) < 2L) return(pmin(pmax(y, lo), hi))
  o <- order(y); v <- y[o]
  for (i in seq_along(v)[-1L]) v[i] <- max(v[i], v[i - 1L] + sep)
  v <- v - (mean(v) - mean(y[o]))
  if (v[length(v)] > hi) v <- v - (v[length(v)] - hi)
  if (v[1L] < lo) v <- v + (lo - v[1L])
  out <- numeric(length(y)); out[o] <- v
  out
}

## Places for names that would stand on other marks. A name keeps its own place while that is clear: no disc, no
## line and at most `few` points of all genes under it. Otherwise it goes to the nearest clear place of the plot,
## or the one that hides the fewest marks, with a line back to its point. A millimetre of that line over other
## marks counts as three, and names and lines are kept off other names.
##   px, py  the named points;  w  the widths of the names;  x0, yc  where each would stand, its left end and
##   its middle;  P  the side of the plot;  gx, gy  the points of all genes;  mx, my  the discs and the lines
## All in mm from the top-left corner. Returns x0 and yc, whether the name was moved, and where its line ends.
.exonly_clear_names <- function(px, py, w, x0, yc, P, gx, gy, mx, my, half = 1.3, pad = 0.3, few = 3L) {
  st <- 0.25; n <- as.integer(ceiling(P / st))
  out <- data.frame(x0 = x0, yc = yc, moved = FALSE, ex = px, ey = py)
  cell <- function(v) pmin(n, pmax(1L, floor(v / st) + 1L))
  tab <- function(x, y) tabulate((cell(y) - 1L) * n + cell(x), n * n)
  on <- new.env(parent = emptyenv())                                 # what stands on the plot so far
  on$occ <- matrix(as.numeric(tab(gx, gy) + (few + 1) * tab(mx, my)), n, n)   # one mark of the second kind is too many
  total <- function() { m <- matrix(0, n + 1L, n + 1L); m[-1L, -1L] <- t(apply(apply(on$occ, 2L, cumsum), 1L, cumsum)); m }
  hits <- function(S, a, b, u, v) {                                  # marks in the box from (a, u) to (b, v)
    i <- cell(a); j <- cell(b) + 1L; k <- cell(u); l <- cell(v) + 1L
    S[cbind(j, l)] - S[cbind(i, l)] - S[cbind(j, k)] + S[cbind(i, k)]
  }
  on$box <- matrix(numeric(), 0L, 4L)                                # the names placed so far: left, right, top, bottom
  meets <- function(a, b, u, v) if (nrow(on$box)) vapply(seq_along(a), function(q)
    any(a[q] < on$box[, 2L] & b[q] > on$box[, 1L] & u[q] < on$box[, 4L] & v[q] > on$box[, 3L]), TRUE) else rep(FALSE, length(a))
  lead <- function(xa, ya, xb, yb) {                                 # a line back: its cost, Inf when it crosses a name
    l <- sqrt((xb - xa)^2 + (yb - ya)^2); s <- seq(min(1, 1.1 / max(l, 1e-9)), 1, length.out = 60L)
    x <- xa + s * (xb - xa); y <- ya + s * (yb - ya)
    if (any(meets(x, x, y, y))) Inf else l + 2 * l * mean(on$occ[cbind(cell(x), cell(y))] > 0)
  }
  near <- function(k, a, c) list(x = pmin(pmax(px[k], a), a + w[k]), y = pmin(pmax(py[k], c - half), c + half))      # of a name, the nearest to its point
  put <- function(k) {                                               # a name placed, and its line: both to be kept clear of
    on$box <- rbind(on$box, c(out$x0[k] - pad, out$x0[k] + w[k] + pad, out$yc[k] - half, out$yc[k] + half))
    e <- near(k, out$x0[k], out$yc[k]); s <- seq(0, 1, length.out = 60L)
    on$occ <- on$occ + (few + 1) * matrix(tab(px[k] + s * (e$x - px[k]), py[k] + s * (e$y - py[k])), n, n)
  }
  S <- total(); o <- order(py, px)
  clear <- hits(S, x0 - pad, x0 + w + pad, yc - half, yc + half) <= few
  for (k in o[clear[o]]) put(k)
  for (k in o[!clear[o]]) {
    S <- total()
    g <- expand.grid(a = seq(0.5, max(0.5, P - w[k] - 0.5), by = 0.5), c = seq(1.5, P - 1.5, by = 0.5))
    dx <- pmax(g$a - px[k], px[k] - g$a - w[k], 0); dy <- pmax(g$c - half - py[k], py[k] - g$c - half, 0)
    d <- sqrt(dx^2 + dy^2)
    ok <- d >= 1.1 & !meets(g$a - pad, g$a + w[k] + pad, g$c - half, g$c + half)
    g <- g[ok, ]; d <- d[ok]
    if (!nrow(g)) { put(k); next }
    h <- pmax(0, hits(S, g$a - pad, g$a + w[k] + pad, g$c - half, g$c + half) - few)
    q <- which(h == min(h)); q <- q[order(d[q], -g$a[q])]           # the nearest first; to the right where two are as near
    e <- near(k, g$a, g$c); i <- q[1L]; best <- Inf
    for (z in q) {
      if (d[z] >= best) break                                       # its line alone costs more than the best place found
      v <- lead(px[k], py[k], e$x[z], e$y[z]); if (v < best) { best <- v; i <- z }
    }
    out[k, ] <- list(g$a[i], g$c[i], TRUE, e$x[i], e$y[i]); put(k)
  }
  out
}

## a disc as marks to keep clear of: its middle and its rim
.exonly_disc_marks <- function(x, y, r = 0.8) {
  a <- seq(0, 2 * pi, length.out = 13L)[-13L]
  list(x = c(x, outer(x, r * cos(a), `+`)), y = c(y, outer(y, r * sin(a), `+`)))
}

## the tools every body uses, built on a pen
.exonly_tools <- function(pen) {
  gp <- function(face = "plain", col = pen$TXT, size = pen$FS_TEXT)
    grid::gpar(fontsize = size, fontface = face, fontfamily = pen$FONT, col = col)
  list(
    tw = function(s, face = "plain")              # width of a string, mm
      grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp(face))), "mm", valueOnly = TRUE),
    hang = function(s, x, y, col = pen$TXT)       # italic, reading upward, its end at (x, y)
      grid::grid.text(s, pen$ux(x), pen$uy(y), rot = 90, just = c("right", "centre"),
                      gp = gp("italic", col)),
    disc = function(x, y, red, big = 1.6, small = 1.15) pen$mark(x, y, isTRUE(red), size = c(small, big)),
    call_mark = function(x, y, called)            # filled: called; open: not
      pen$pts(x, y, 21, 1.6, pen$INK, if (called) pen$INK else "white", 0.45),
    neg = function(v) sub("-", "\u2212", format(v), fixed = TRUE))   # a true minus sign
}

## ---- the parts: transgene side ------------------------------------------------------------------

## every testable gene: the exon:intron cut-site ratio of the control against that of the test sample. `side` is
## where the labels of the named genes go: "above" the diagonal (a transgene raises the ratio of the test sample)
## or "below" it
.exonly_part_genes <- function(g, named, red, samples, side) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  rc <- (g$exon_ctrl / g$exon_bp) / (g$intron_ctrl / g$intron_bp)
  rt <- (g$exon_tg / g$exon_bp) / (g$intron_tg / g$intron_bp)
  ax <- .exonly_log_axis(min(rc, rt), max(rc, rt))
  P <- S$plot
  lx <- function(v) P * (log10(v) - log10(ax$range[1])) / diff(log10(ax$range))
  ly <- function(v) P - lx(v)
  pen$seg(0, P, P, 0, pen$INK, 0.4)
  pen$pts(lx(rc), ly(rt), 16, 0.26, grDevices::rgb(0, 0, 0, 0.18))
  pen$seg(0, P, P, P, pen$INK, 0.5); pen$seg(0, 0, 0, P, pen$INK, 0.5)
  for (t in ax$ticks) {
    pen$seg(lx(t), P, lx(t), P + 1.0, pen$INK, 0.5); pen$txt(format(t), lx(t), P + 3.4, hjust = 0.5)
    pen$seg(-1.0, ly(t), 0, ly(t), pen$INK, 0.5);    pen$txt(format(t), -1.8, ly(t), hjust = 1)
  }
  pen$txt(sprintf("Exon:intron cut-site ratio (%s)", samples[[1]]), P / 2, P + 7.4, hjust = 0.5)
  pen$txtv("Exon:intron cut-site ratio", -10.4, P / 2)
  pen$txtv(sprintf("(%s)", samples[[2]]), -7.8, P / 2)
  ## The labels of the named genes stand in one column on the side of the points away from the diagonal, where
  ## there are few other genes, 3 mm clear of the nearest named point and at least 3.2 mm apart.
  lab <- character(0); box <- NULL
  if (length(named)) {
    i <- match(named, g$gene); px <- lx(rc[i]); py <- ly(rt[i])
    lab <- sprintf("%s %.2f", named, g$odds_ratio[i]); w <- vapply(lab, tl$tw, 0, face = "italic")
    yl <- .exonly_spread(py, 3.2, 1.5, P - 1.5)
    xt <- if (side == "above") max(min(px) - 3.0, max(w) + 1.0) else max(px) + 3.0
    ## a point so far left that the column would cover it: its label goes above it, clear of the diagonal
    over <- side == "above" & px < xt + 2.0
    if (any(over)) { yl[over] <- pmax(1.5, pmin(py[over] - 4.0, P - xt - 4.0)); yl <- .exonly_spread(yl, 3.2, 1.5, P - 1.5) }
    ## a label of the column that would stand on other genes goes where it hides none
    dk <- .exonly_disc_marks(px, py)
    at <- .exonly_clear_names(px, py, w, if (side == "above") rep(xt, length(w)) - w else rep(xt, length(w)), yl, P,
                              lx(rc), ly(rt), c(dk$x, seq(0, P, length.out = 200L)), c(dk$y, seq(P, 0, length.out = 200L)))
    for (k in rev(seq_along(named))) {            # the first-named last, so its point lies on top
      co <- if (named[k] %in% red) pen$ACC else pen$INK
      ex <- if (at$moved[k]) at$ex[k] else if (over[k]) px[k] else if (side == "above") xt + 0.8 else xt - 0.8
      ey <- if (at$moved[k]) at$ey[k] else if (over[k]) yl[k] + 1.5 else yl[k]
      d <- c(ex - px[k], (if (at$moved[k]) ey else yl[k]) - py[k]); d <- d / sqrt(sum(d^2))
      pen$seg(ex, ey, px[k] + 1.1 * d[1], py[k] + 1.1 * d[2], co, 0.3)
      pen$pts(px[k], py[k], 16, 1.4, co)
      if (at$moved[k]) pen$txt(lab[k], at$x0[k], at$yc[k], col = co, face = "italic")
      else pen$txt(lab[k], xt, yl[k], col = co, face = "italic", hjust = if (side == "above") 1 else 0)
    }
    box <- cbind(at$x0, at$x0 + w, at$yc - 1.3, at$yc + 1.3)
  }
  ## how many genes: in the top-left corner, or the bottom-right one if a label is in the way
  note <- sprintf("%s genes", pen$cm(nrow(g))); nw <- tl$tw(note)
  clash <- !is.null(box) && any(box[, 1] < 1.5 + nw + 1 & box[, 2] > 0.5 & box[, 3] < 4.7)
  if (!clash) pen$txt(note, 1.5, 2.5) else pen$txt(note, P - 1.5, P - 2.5, hjust = 1)
  invisible(NULL)
}

## the ten highest odds ratios, with their intervals
.exonly_part_highest <- function(g, red) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  d <- g[order(-g$odds_ratio), ]; d <- d[seq_len(min(10L, nrow(d))), ]
  PH <- 31; W <- S$name * nrow(d)
  ax <- .exonly_log_axis(min(d$lo, 1), max(d$hi, 1), ladder = .exonly_ladder_fine(), coarse = .exonly_ladder13(), max_ticks = 6L)
  if (ax$range[1] == 1) ax$range[1] <- 0.9        # so that the line at 1 is not hidden by the axis
  ry <- function(v) PH - PH * (log10(v) - log10(ax$range[1])) / diff(log10(ax$range))
  pen$seg(0, 0, 0, PH); pen$seg(0, PH, W, PH); pen$seg(0, ry(1), W, ry(1), pen$INK, 0.4, lty = "22")
  for (v in ax$ticks) { pen$seg(-1.0, ry(v), 0, ry(v)); pen$txt(format(v), -1.8, ry(v), hjust = 1) }
  pen$txtv("Cut-site odds ratio", -7.8, PH / 2)
  for (i in seq_len(nrow(d))) {
    xc <- (i - 0.5) * S$name; r <- d$gene[i] %in% red
    pen$seg(xc, ry(d$lo[i]), xc, ry(d$hi[i]), if (r) pen$ACC else pen$INK, 0.4)
    tl$disc(xc, ry(d$odds_ratio[i]), r)
    tl$hang(d$gene[i], xc, PH + 1.6, if (r) pen$ACC else pen$TXT)
  }
  invisible(NULL)
}

## step 1: how far the genes without a transgene scatter, against their counting error. Dashed, what counting
## error alone would give; the height of the fitted line at zero is the excess scatter
.exonly_part_scatter_fit <- function(w, A, B) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen); P <- S$plot
  xt <- pretty(c(0, max(w$se_mid)), n = 4); yt <- pretty(c(0, max(w$sdL, A)), n = 4)
  X <- max(xt); Y <- max(yt); px <- function(v) P * v / X; py <- function(v) P - P * v / Y
  pen$seg(0, P, px(min(X, Y)), py(min(X, Y)), pen$INK, 0.4, lty = "22")
  xe <- if (B > 0) min(X, (Y - A) / B) else X
  pen$seg(0, py(max(A, 0)), px(xe), py(A + B * xe), pen$INT, 0.8)
  for (i in seq_len(nrow(w))) tl$disc(px(w$se_mid[i]), py(w$sdL[i]), FALSE)
  pen$seg(0, P, P, P); pen$seg(0, 0, 0, P)
  if (A > 0) pen$seg(0, P, 0, py(A), pen$INT, 2)
  for (v in xt) { pen$seg(px(v), P, px(v), P + 1.0); pen$txt(format(v), px(v), P + 3.4, hjust = 0.5) }
  for (v in yt) { pen$seg(-1.0, py(v), 0, py(v)); pen$txt(format(v), -1.8, py(v), hjust = 1) }
  pen$txt(sprintf("Excess scatter, A = %s", tl$neg(sprintf("%.3f", A))), 0, -2.6)
  pen$txt("Counting error (s.e. of log odds ratio)", P / 2, P + 7.4, hjust = 0.5)
  pen$txtv("Observed scatter (s.d. of log odds ratio)", -9.4, P / 2)
  invisible(NULL)
}

## step 1: every testable gene by its counting error and its odds ratio. The pair of lines is one standard
## deviation of the genes without a transgene; the dashed line is the score of the last candidate
.exonly_part_ranking_top <- function(g, res, A, B, red) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen); P <- S$plot
  xt <- pretty(c(0, max(g$se)), n = 4); X <- max(xt); px <- function(v) P * v / X
  ax <- .exonly_log_axis(min(g$odds_ratio), max(g$odds_ratio), ladder = .exonly_ladder_fine(), coarse = .exonly_ladder13(), max_ticks = 7L)
  py <- function(v) P - P * (log10(v) - log10(ax$range[1])) / diff(log10(ax$range))
  o <- g[!g$gene %in% res$gene, ]
  pen$pts(px(o$se), py(o$odds_ratio), 16, 0.26, grDevices::rgb(0, 0, 0, 0.18))
  line <- function(k, col, lwd) {                 # the odds ratio of score k along the axis, inside the plot
    s <- seq(0, X, length.out = 200L); v <- exp(k * (A + B * s)); i <- which(v >= ax$range[1] & v <= ax$range[2])
    if (length(i) < 2L) return(NULL)
    pen$pline(px(s[i]), py(v[i]), col, lwd); list(x = px(s[i]), y = py(v[i]))
  }
  up <- line(1, pen$INT, 0.8); down <- line(-1, pen$INT, 0.8)
  mx <- c(numeric(), up$x, down$x); my <- c(numeric(), up$y, down$y)      # points along the lines: a name is kept clear of them too
  s <- c(0, X); v <- min(res$z) * (A + B * s) / log(10)       # a straight line on this axis, so one dashed segment
  top <- log10(ax$range[2]); if (v[2] > top && v[1] < top) { s[2] <- X * (top - v[1]) / (v[2] - v[1]); v[2] <- top }
  if (v[1] < top) {
    pen$seg(px(s[1]), py(10^v[1]), px(s[2]), py(10^v[2]), pen$INK, 0.4, lty = "22")
    mx <- c(mx, seq(px(s[1]), px(s[2]), length.out = 200L)); my <- c(my, seq(py(10^v[1]), py(10^v[2]), length.out = 200L))
  }
  pen$seg(0, P, P, P); pen$seg(0, 0, 0, P)
  for (t in xt) { pen$seg(px(t), P, px(t), P + 1.0); pen$txt(format(t), px(t), P + 3.4, hjust = 0.5) }
  for (t in ax$ticks) { pen$seg(-1.0, py(t), 0, py(t)); pen$txt(format(t), -1.8, py(t), hjust = 1) }
  pen$txt("Counting error (s.e. of log odds ratio)", P / 2, P + 7.4, hjust = 0.5)
  pen$txtv("Cut-site odds ratio", -7.8, P / 2)
  for (i in rev(seq_len(nrow(res)))) tl$disc(px(res$se[i]), py(res$odds_ratio[i]), res$gene[i] %in% red)
  r <- g[g$gene %in% red, ]
  if (nrow(r)) {                                  # named beside its point: on the left where the right has no room
    yl <- .exonly_spread(py(r$odds_ratio), 3.2, 1.5, P - 1.5); wn <- vapply(r$gene, tl$tw, 0, face = "italic")
    left <- px(r$se) + 1.6 + wn > P
    dk <- .exonly_disc_marks(px(c(res$se, r$se)), py(c(res$odds_ratio, r$odds_ratio)))
    at <- .exonly_clear_names(px(r$se), py(r$odds_ratio), wn, px(r$se) + ifelse(left, -1.6 - wn, 1.6), yl, P,
                              px(o$se), py(o$odds_ratio), c(dk$x, mx), c(dk$y, my))
    for (i in seq_len(nrow(r))) {
      x <- px(r$se[i]); y <- py(r$odds_ratio[i])
      if (at$moved[i]) {
        d <- c(at$ex[i] - x, at$ey[i] - y); d <- d / sqrt(sum(d^2))
        pen$seg(at$ex[i], at$ey[i], x + 0.8 * d[1], y + 0.8 * d[2], pen$ACC, 0.3)
      }
      if (!r$gene[i] %in% res$gene) tl$disc(x, y, TRUE)
      if (at$moved[i]) pen$txt(r$gene[i], at$x0[i], at$yc[i], col = pen$ACC, face = "italic")
      else pen$txt(r$gene[i], x + if (left[i]) -1.6 else 1.6, yl[i], col = pen$ACC, face = "italic", hjust = as.numeric(left[i]))
    }
  }
  invisible(NULL)
}

## step 2 for one gene: which exons its exon-joining fragments join, above the gene in the transgenic sample and
## below it in the control. An arc is as thick as its number of fragments; the numbers are written from the
## largest down, wherever one does not cover another
.exonly_part_joined <- function(gene, ft, fr, counts, limit, samples) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  end <- cumsum(as.numeric(ft$bp)); mid <- end - ft$bp / 2; L <- end[length(end)]
  X <- S$plot_max; px <- function(b) X * b / L
  fr <- fr[fr$intron >= limit, ]
  a <- px(mid[match(fr$from, ft$id)]); b <- px(mid[match(fr$to, ft$id)])
  span <- sort(unique(b - a)); h <- 3.5 + 2.5 * match(b - a, span) * min(1, 8 / max(1, length(span)))
  up <- max(0, h[fr$tg > 0]) + 3; dn <- max(0, h[fr$ctrl > 0]) + 3; Y <- up + 1.3
  u <- seq(0, 1, length.out = 60L); big <- max(fr$ctrl, fr$tg, 1)
  arcs <- function(n, sg) {
    k <- which(n > 0); k <- k[order(n[k])]
    for (i in k) {
      x <- a[i] + (b[i] - a[i]) * u; y <- Y + sg * (1.4 + h[i] * 4 * u * (1 - u))
      pen$pline(x, y, pen$READ, 0.4 + 1.6 * n[i] / big)
    }
    box <- NULL
    for (i in rev(k)) {
      s <- pen$cm(n[i]); w <- tl$tw(s) / 2 + 0.4; xc <- (a[i] + b[i]) / 2; yc <- Y + sg * (1.4 + h[i])
      if (!is.null(box) && any(abs(box[, 1] - xc) < box[, 2] + w & abs(box[, 3] - yc) < 2.4)) next
      box <- rbind(box, c(xc, w, yc))
      pen$box(xc - w, yc - 1.1, xc + w, yc + 1.1, "white", NA); pen$txt(s, xc, yc, hjust = 0.5)
    }
  }
  arcs(fr$tg, -1); arcs(fr$ctrl, 1)
  pen$seg(0, Y, X, Y, pen$INT, 1.6)
  for (i in which(ft$cls == "exon")) {            # an exon is at least 0.35 mm wide
    w <- max(px(ft$bp[i]), 0.35) / 2; pen$box(px(mid[i]) - w, Y - 1.3, px(mid[i]) + w, Y + 1.3, pen$ACC)
  }
  B <- Y + 1.3 + max(dn, 7)
  pen$seg(0, B, X, B)
  for (t in pretty(c(0, L / 1000), n = 4)) if (t <= L / 1000 + 1e-9) {
    pen$seg(px(1000 * t), B, px(1000 * t), B + 1.0); pen$txt(format(t), px(1000 * t), B + 3.4, hjust = 0.5) }
  pen$txt("Position in the gene (kb)", X / 2, B + 7.4, hjust = 0.5)
  cap <- .exonly_report_cap
  pen$txt(gene, -1.8, Y, face = "italic", hjust = 1)
  pen$txt(cap(samples[[2]]), -1.8, Y - 7.6, hjust = 1); pen$txt(sprintf("%s / %s", pen$cm(counts[3]), pen$cm(counts[4])), -1.8, Y - 4.4, hjust = 1)
  pen$txt(cap(samples[[1]]), -1.8, Y + 4.4, hjust = 1); pen$txt(sprintf("%s / %s", pen$cm(counts[1]), pen$cm(counts[2])), -1.8, Y + 7.6, hjust = 1)
  invisible(NULL)
}

## step 2: the exon-joining share of every candidate in both samples, that of all other genes, and the call
.exonly_part_candidates <- function(res, oth, k_interval, red, samples) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen); P <- S$plot; pitch <- 3.4
  ci <- function(k, n) if (n == 0) c(NA, NA, NA) else
    100 * c(k / n, max(0, 1 - .exonly_wilson_hi(n - k, n, k_interval)), .exonly_wilson_hi(k, n, k_interval))
  C <- lapply(seq_len(nrow(res)), function(i) ci(res$joined_ctrl[i], res$exonic_ctrl[i]))
  K <- lapply(seq_len(nrow(res)), function(i) ci(res$joined_tg[i], res$exonic_tg[i]))
  xt <- pretty(c(0, max(unlist(C), unlist(K), 1, na.rm = TRUE)), n = 4); xt <- xt[xt <= 100]; X <- max(xt)
  px <- function(v) P * v / X; y <- function(i) (i - 0.5) * pitch + 3.4
  H <- pitch * (nrow(res) + 1.3) + 4
  dot <- function(x, yy, fill, col) pen$pts(x, yy, 21, 1.15, col, fill, 0.45)
  cell <- function(k, n) sprintf("%s / %s", pen$cm(k), pen$cm(n))
  c1 <- cell(res$joined_ctrl, res$exonic_ctrl); c2 <- cell(res$joined_tg, res$exonic_tg)
  cap <- .exonly_report_cap; hd <- cap(samples)
  ## a column is as wide as the widest thing in it, and the columns stand 2.5 mm apart
  w1 <- max(vapply(c1, tl$tw, 0), tl$tw(hd[1]) + 2.4); w2 <- max(vapply(c2, tl$tw, 0), tl$tw(hd[2]) + 2.4); w3 <- tl$tw("Call")
  x1 <- P + 3 + w1 / 2; x2 <- P + 3 + w1 + 2.5 + w2 / 2; x3 <- P + 3 + w1 + 2.5 + w2 + 2.5 + w3 / 2
  pen$seg(0, 3, 0, H); pen$seg(0, H, P, H)
  for (t in xt) { pen$seg(px(t), H, px(t), H + 1.0); pen$txt(format(t), px(t), H + 3.4, hjust = 0.5) }
  pen$txt("Exon-joining / exonic fragments (%)", P / 2, H + 7.4, hjust = 0.5)
  for (i in seq_len(nrow(res))) {
    co <- if (res$gene[i] %in% red) pen$ACC else pen$INK
    pen$txt(res$gene[i], -1.8, y(i), col = co, face = "italic", hjust = 1)
    for (v in list(list(C[[i]], 0.75, "white", pen$INK), list(K[[i]], -0.75, co, co))) if (!anyNA(v[[1]])) {
      pen$seg(px(v[[1]][2]), y(i) + v[[2]], px(min(v[[1]][3], X)), y(i) + v[[2]], v[[4]], 0.4)
      dot(px(v[[1]][1]), y(i) + v[[2]], v[[3]], v[[4]])
    }
    pen$txt(c1[i], x1, y(i), hjust = 0.5); pen$txt(c2[i], x2, y(i), hjust = 0.5)
    tl$call_mark(x3, y(i), res$verdict[i] == "TRANSGENE")
  }
  yo <- y(nrow(res) + 1.3); pen$txt("Other genes", -1.8, yo, hjust = 1)
  dot(px(oth[1]), yo + 0.75, "white", pen$INK); dot(px(oth[2]), yo - 0.75, pen$INK, pen$INK)
  pen$txt(sprintf("%.2f%%", oth[1]), x1, yo, hjust = 0.5); pen$txt(sprintf("%.2f%%", oth[2]), x2, yo, hjust = 0.5)
  pen$txt(hd[1], x1 + 1, 1, hjust = 0.5); dot(x1 - tl$tw(hd[1]) / 2 - 0.5, 1, "white", pen$INK)   # the heads carry the marks: no key
  pen$txt(hd[2], x2 + 1, 1, hjust = 0.5); dot(x2 - tl$tw(hd[2]) / 2 - 0.5, 1, pen$INK, pen$INK)
  pen$txt("Call", x3, 1, hjust = 0.5)
  invisible(NULL)
}

## ---- the parts: knockout side -------------------------------------------------------------------

## what each window was compared with; a screen saved by a version without these columns compared every window
## with the rest of its gene
.exonly_ko_ref <- function(d) {
  if (is.null(d$reference)) { d$reference <- rep("gene", nrow(d)); d$ref_ctrl <- d$rest_ctrl; d$ref_tg <- d$rest_tg }
  d
}

## how a window is written: the gene in italics, its exon in brackets
.exonly_ko_name <- function(gene, id) bquote(italic(.(gene)) ~ .(paste0("(", id, ")")))

## the exact interval of a window's odds ratio at level `conf`, by the formula of the screen but not corrected
## for the number of windows; for drawing only
.exonly_ko_interval <- function(ctrl, tg, ref_ctrl, ref_tg, conf) {
  t <- (1 - conf) / 2; d <- ref_tg / ref_ctrl
  lo <- stats::qbeta(t, pmax(tg, 1e-9), ctrl + 1); hi <- stats::qbeta(1 - t, tg + 1, pmax(ctrl, 1e-9))
  list(lo = ifelse(tg > 0, lo / (1 - lo) / d, 0), hi = hi / (1 - hi) / d)
}

## every window tested, by its control cut sites and its odds ratio, as a density: the number of windows in each
## cell, shaded by its logarithm, because there are too many for points. Dashed, `half`; solid, where the
## adjusted P of step 1 equals its limit at the median depth of the pair
.exonly_part_ko_windows <- function(w, top_tab, m, red) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen); P <- S$plot
  d <- w[w$ctrl >= 1, ]
  xr <- c(0, ceiling(log10(max(d$ctrl) * 1.05))); yr <- c(floor(log10(min(d$odds_ratio, m$half / 2))), ceiling(log10(max(d$odds_ratio, 2))))
  bx <- function(v) P * (log10(v) - xr[1]) / diff(xr); by <- function(v) P - P * (log10(v) - yr[1]) / diff(yr)
  n <- 128L
  ix <- pmin(n, floor(bx(d$ctrl) / P * n) + 1L); iy <- pmin(n, pmax(1L, floor(by(d$odds_ratio) / P * n) + 1L))
  cnt <- matrix(0, n, n); tb <- table(factor(iy, seq_len(n)), factor(ix, seq_len(n))); cnt[] <- as.numeric(tb)
  wt <- 0.16 + 0.84 * log1p(cnt) / log1p(max(cnt)); rgbv <- grDevices::col2rgb(pen$READ)[, 1] / 255
  img <- matrix(ifelse(cnt > 0, grDevices::rgb(1 - wt * (1 - rgbv[1]), 1 - wt * (1 - rgbv[2]), 1 - wt * (1 - rgbv[3])), "#FFFFFF"), n, n)
  grid::grid.raster(img, pen$ux(P / 2), pen$uy(P / 2), grid::unit(P, "mm"), grid::unit(P, "mm"), interpolate = FALSE)
  pen$seg(0, by(m$half), P, by(m$half), pen$INK, 0.4, lty = "22")
  ## the line of step 1: for c control cut sites, the most test cut sites that are still significantly below `half`
  alpha <- m$tail / m$n_windows
  lim <- function(k, c) { q <- stats::qbeta(1 - alpha, k + 1, c); q / (1 - q) / m$depth - m$half }
  cmin <- if (lim(0, 1) < 0) 1 else tryCatch(stats::uniroot(function(c) lim(0, c), c(1, 10^xr[2]), tol = 1e-9)$root, error = function(e) NA_real_)
  if (is.finite(cmin)) {
    cs <- 10^seq(log10(cmin), xr[2], length.out = 200)
    ks <- vapply(cs, function(c) if (lim(0, c) >= 0) 0 else stats::uniroot(lim, c(0, c), c = c, tol = 1e-10)$root, 0)
    lo <- (ks + 0.5) / (cs + 0.5) / m$depth; ok <- lo >= 10^yr[1]
    pen$pline(bx(cs[ok]), by(lo[ok]), pen$INK, 0.6)
    ## its key goes under the number of windows: no window has many cut sites and a high odds ratio
    kx <- P - 1 - tl$tw(sprintf("adjusted P = %s", format(m$tail))) - 1.0
    pen$txtx(bquote("adjusted" ~ italic(P) == .(format(m$tail))), P - 1, 5.9, hjust = 1)
    pen$seg(kx - 3.4, 5.9, kx - 0.4, 5.9, pen$INK, 0.6)
  }
  pen$seg(0, P, P, P); pen$seg(0, 0, 0, P)
  dx <- xr[1]:xr[2]; lab <- if (length(dx) > 5L) dx[dx %% 2L == 0L] else dx
  for (t in dx) { pen$seg(bx(10^t), P, bx(10^t), P + 1.0); if (t %in% lab) pen$txt(.exonly_num(10^t), bx(10^t), P + 3.4, hjust = 0.5) }
  for (t in c(10^(yr[1]:yr[2]), m$half)) if (t > 10^yr[1] * 1.5 || t == 10^yr[1]) {
    pen$seg(-1.0, by(t), 0, by(t)); pen$txt(format(t, scientific = FALSE, drop0trailing = TRUE), -1.8, by(t), hjust = 1) }
  pen$txt("Cut sites in window (control)", P / 2, P + 7.4, hjust = 0.5); pen$txtv("Cut-site odds ratio", -8.8, P / 2)
  pen$txt(sprintf("%s windows", .exonly_num(m$n_windows)), P - 1, 2.5, hjust = 1)
  q <- top_tab[order(-top_tab$rank), ]
  for (k in seq_len(nrow(q))) if (q$ctrl[k] >= 1) tl$disc(bx(q$ctrl[k]), by(q$odds_ratio[k]), q$gene[k] %in% red)
  for (k in which(q$gene %in% red & q$ctrl >= 1)) {
    lb <- .exonly_ko_name(q$gene[k], q$lab[k]); x <- bx(q$ctrl[k]); wl <- tl$tw(paste0(q$gene[k], " (", q$lab[k], ")"))
    right <- x + 1.6 + wl + 2 < P; x0 <- if (right) x + 1.6 else x - 1.6 - wl; yy <- by(q$odds_ratio[k])
    pen$box(x0 - 0.3, yy - 1.3, x0 + wl + 0.3, yy + 1.3, "white")          # the name stays legible where it crosses the line
    pen$txtx(lb, if (right) x + 1.6 else x - 1.6, yy, col = pen$ACC, hjust = if (right) 0 else 1)
  }
  invisible(NULL)
}

## step 1: the genes with the lowest upper limits, in that order. Point, the odds ratio, filled when the limit is
## below `half`; bar, from there to the upper limit
.exonly_part_ko_ranking <- function(q, m, red) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  TH <- 27; x1 <- S$name * nrow(q)
  ymax <- max(0.75, ceiling(min(max(q$upper), 3) * 1.3 * 4) / 4); ty <- function(v) TH - TH * pmin(v, ymax) / ymax
  pen$seg(0, 0, 0, TH); pen$seg(0, TH, x1, TH); pen$seg(0, ty(m$half), x1, ty(m$half), pen$INK, 0.4, lty = "22")
  for (t in seq(0, ymax, by = if (ymax <= 1) 0.25 else 0.5)) { pen$seg(-1.0, ty(t), 0, ty(t)); pen$txt(format(t), -1.8, ty(t), hjust = 1) }
  pen$txtv("Cut-site odds ratio", -9.6, TH / 2)
  pen$pts(1.6, 1.5, 21, 1.15, pen$INK, pen$INK, 0.45); pen$txt(sprintf("upper limit < %s", format(m$half)), 3.0, 1.5)
  for (k in seq_len(nrow(q))) {
    x <- (k - 0.5) * S$name; r <- q$gene[k] %in% red; co <- if (r) pen$ACC else pen$INK
    pen$seg(x, ty(q$odds_ratio[k]), x, ty(q$upper[k]), co, 0.4)
    if (q$upper[k] <= ymax) pen$seg(x - 0.55, ty(q$upper[k]), x + 0.55, ty(q$upper[k]), co, 0.4)
    if (r) tl$disc(x, ty(q$odds_ratio[k]), TRUE)
    else pen$pts(x, ty(q$odds_ratio[k]), 21, 1.15, pen$INK, if (q$upper[k] < m$half) pen$INK else "white", 0.45)
    grid::grid.text(.exonly_ko_name(q$gene[k], q$lab[k]), pen$ux(x), pen$uy(TH + 1.6), rot = 90, just = c("right", "centre"),
                    gp = grid::gpar(fontsize = pen$FS_TEXT, fontfamily = pen$FONT, col = if (r) pen$ACC else pen$TXT))
  }
  invisible(NULL)
}

## the windows of one gene, in the order of the feature table: cut sites in the two samples and the odds ratio
## with its interval. `keep` are the rows of `wg` to show; NULL is the window `id_best` and five on either side.
## `marked` = FALSE draws no window in red, for a gene none of whose windows stands out
.exonly_part_ko_exons <- function(gene, wg, id_best, m, samples, marked = TRUE, keep = NULL) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  wg <- .exonly_ko_ref(wg); k0 <- match(id_best, wg$id); if (is.null(keep)) keep <- max(1L, k0 - 5L):min(nrow(wg), k0 + 5L); o <- wg[keep, ]
  ci <- .exonly_ko_interval(o$ctrl, o$tg, o$ref_ctrl, o$ref_tg, m$conf)
  rp <- 4.3; y <- function(k) (k - 0.5) * rp + 3.6; h <- rp * (nrow(o) + 1.3) + 4.2; pw <- 18
  yr <- c(floor(log10(min(o$odds_ratio) / 1.5)), ceiling(log10(max(ci$hi[is.finite(ci$hi)], 1) * 1.2)))      # a window without control cut sites has no upper end
  xx <- function(v) pw * (log10(pmin(pmax(v, 10^yr[1]), 10^yr[2])) - yr[1]) / diff(yr)
  cell <- sprintf("%s / %s", pen$cm(o$ctrl), pen$cm(o$tg)); rest <- sprintf("%s / %s", pen$cm(o$ref_ctrl[1]), pen$cm(o$ref_tg[1]))
  note <- sprintf("%s / %s", samples[1], samples[2])
  cw <- max(vapply(c(cell, rest, "Cut sites", note), tl$tw, 0)); cx <- pw + 3 + cw / 2
  pen$seg(0, 3, 0, h); pen$seg(0, h, pw, h); pen$seg(xx(1), 3, xx(1), y(nrow(o)) + rp / 2, pen$INK, 0.4, lty = "22")
  tk <- 10^(yr[1]:yr[2]); if (length(tk) > 4L) tk <- tk[seq(length(tk), 1L, by = -2L)]
  for (t in tk) { pen$seg(xx(t), h, xx(t), h + 1.0); pen$txt(format(t, scientific = FALSE, drop0trailing = TRUE), xx(t), h + 3.4, hjust = 0.5) }
  pen$txt("Odds ratio", pw / 2, h + 7.4, hjust = 0.5); pen$txt("Cut sites", cx, 1, hjust = 0.5)
  pen$txt(gene, -1.8, 1, col = if (marked) pen$ACC else pen$INK, face = "italic", hjust = 1)
  for (k in seq_len(nrow(o))) {
    r <- marked && o$id[k] == id_best; co <- if (r) pen$ACC else pen$INK
    pen$txt(o$lab[k], -1.8, y(k), col = co, hjust = 1); pen$seg(xx(ci$lo[k]), y(k), xx(ci$hi[k]), y(k), co, 0.4)
    tl$disc(xx(o$odds_ratio[k]), y(k), r); pen$txt(cell[k], cx, y(k), hjust = 0.5)
  }
  yr2 <- y(nrow(o) + 1.3); pen$txt(if (o$reference[1] == "nearby") "Nearby DNA" else "Rest of gene", 0.9, yr2); pen$txt(rest, cx, yr2, hjust = 0.5)
  pen$txt(note, cx, h + 3.4, hjust = 0.5)
  if (nrow(o) < nrow(wg)) pen$txt(sprintf("%d of %d windows", nrow(o), nrow(wg)), pw / 2, h + 10.8, hjust = 0.5)
  invisible(NULL)
}

## the background of one window: the cut sites of each bin around it, in each sample, and their median; red, the
## window itself at the same scale. For a gene compared with the DNA beside it the bins lie on either side of the
## gene, which is a gap of fixed width, and the axis counts from the ends of the gene
.exonly_part_ko_background <- function(r, bg, m, samples) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen); P <- S$plot
  mid <- (r$win_start - 1 + r$win_end) / 2; kb <- (bg$bin_start + m$background_bin / 2 - mid) / 1000
  beside <- identical(r$reference, "nearby"); reach <- m$near / 1000; bw <- m$background_bin / 1000
  span <- reach + bw; px <- function(v) P / 2 + v * P / (2 * span)
  if (beside) {
    left <- bg$bin_start < r$win_start; GG <- 6; W <- (P - GG) / 2
    kb <- ifelse(left, (bg$bin_start - max(bg$bin_start[left], -Inf)) / 1000 - bw / 2, (bg$bin_start - min(bg$bin_start[!left], Inf)) / 1000 + bw / 2)
    at <- function(v, l) if (l) W + v * W / span else W + GG + v * W / span
    pb <- ifelse(left, at(kb, TRUE), at(kb, FALSE))
  } else pb <- px(kb)
  ym <- 10^ceiling(log10(max(bg$ctrl, bg$tg, 10) + 1)); TR <- 17; GAP <- 4.6; Y0 <- 4.2
  cap <- .exonly_report_cap
  pen$txtx(.exonly_ko_name(r$gene, r$lab), 0, 1, col = pen$ACC)
  for (k in seq_len(2L)) {
    v <- if (k == 1L) bg$ctrl else bg$tg; base <- Y0 + (k - 1) * (TR + GAP) + TR
    py <- function(u) base - TR * log10(1 + u) / log10(1 + ym); med <- stats::median(v)
    pen$seg(0, py(med), P, py(med), pen$INT, 0.8)
    pen$pts(pb, py(v), 16, 0.75, pen$READ)
    pen$seg(0, base - TR, 0, base); pen$seg(0, base, P, base)
    if (beside) pen$box(W, base - 0.35, W + GG, base + 0.35, pen$ACC)          # the gene, not to scale
    for (t in c(0, 10^seq_len(max(1, floor(log10(ym)))))) if (t < ym || ym <= 100) { pen$seg(-1.0, py(t), 0, py(t)); pen$txt(pen$cm(t), -1.8, py(t), hjust = 1) }
    tl$disc(P / 2, py((if (k == 1L) r$ctrl else r$tg) * m$background_bin / r$bp), TRUE)
    pen$txt(cap(samples[k]), P + 1, base - TR + 1.2); pen$txt(sprintf("median %s", format(med)), P + 1, py(med))
  }
  ya <- Y0 + 2 * TR + GAP
  if (beside) {
    st <- pretty(c(0, reach), n = 2); st <- st[st <= reach]
    for (l in c(TRUE, FALSE)) for (t in st) { x <- at(if (l) -t else t, l); pen$seg(x, ya, x, ya + 1.0); pen$txt(tl$neg(if (l) -t else t), x, ya + 3.4, hjust = 0.5) }
  } else {
    st <- pretty(c(-reach, reach), n = 4); st <- st[abs(st) <= reach]
    for (t in st) { pen$seg(px(t), ya, px(t), ya + 1.0); pen$txt(tl$neg(t), px(t), ya + 3.4, hjust = 0.5) }
  }
  pen$txt(if (beside) "Distance from the gene (kb)" else "Distance from the window (kb)", P / 2, ya + 7.4, hjust = 0.5)
  pen$txtv(sprintf("Cut sites per %s bp", format(m$background_bin)), -10.6, Y0 + TR + GAP / 2)
  invisible(NULL)
}

## step 2, the first sign: the window against the background, in the control (open) and in the test sample
## (filled, with its interval), the cut sites observed and expected, and whether it is empty
.exonly_part_ko_empty <- function(o, m, red, samples) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  rp <- 4.6; pw <- 22; y <- function(k) (k - 0.5) * rp + 3.4; ya <- y(nrow(o)) + rp / 2 + 0.6
  pt <- (o$tg + 0.5) / o$expected; fin <- function(v) v[is.finite(v) & v > 0]
  yr <- c(floor(log10(min(fin(c(pt, o$ctrl_vs_background, m$half))) / 1.5)), ceiling(log10(max(fin(c(o$bg_hi, o$ctrl_vs_background, 1))) * 1.2)))
  xx <- function(v) pw * (log10(pmin(pmax(v, 10^yr[1]), 10^yr[2])) - yr[1]) / diff(yr)
  nm <- lapply(seq_len(nrow(o)), function(k) .exonly_ko_name(o$gene[k], o$lab[k]))
  cell <- ifelse(is.finite(o$expected), sprintf("%s / %s", pen$cm(o$tg), pen$cm(o$expected)), sprintf("%s / \u2013", pen$cm(o$tg)))
  w1 <- max(vapply(c(cell, "Observed / expected"), tl$tw, 0)); x1 <- pw + 3 + w1 / 2; x2 <- pw + 3 + w1 + 2.5 + tl$tw("Empty") / 2
  cap <- .exonly_report_cap
  pen$seg(0, 2.6, 0, ya); pen$seg(0, ya, pw, ya); pen$seg(xx(m$half), 2.6, xx(m$half), ya, pen$INK, 0.4, lty = "22")
  tk <- 10^(yr[1]:yr[2]); if (length(tk) > 4L) tk <- tk[seq(length(tk), 1L, by = -2L)]
  for (t in tk) { pen$seg(xx(t), ya, xx(t), ya + 1.0); pen$txt(format(t, scientific = FALSE, drop0trailing = TRUE), xx(t), ya + 3.4, hjust = 0.5) }
  pen$txt("Window / background", pw / 2, ya + 7.4, hjust = 0.5)
  pen$txt("Observed / expected", x1, 0.4, hjust = 0.5); pen$txt("Empty", x2, 0.4, hjust = 0.5)
  for (k in seq_len(nrow(o))) {
    r <- o$gene[k] %in% red; co <- if (r) pen$ACC else pen$INK
    pen$txtx(nm[[k]], -1.8, y(k), col = co, hjust = 1)
    if (is.finite(o$bg_hi[k])) {
      pen$seg(xx(o$bg_lo[k]), y(k) - 0.85, xx(o$bg_hi[k]), y(k) - 0.85, co, 0.4)
      pen$pts(xx(pt[k]), y(k) - 0.85, 21, 1.15, co, co, 0.45)
    }
    if (is.finite(o$ctrl_vs_background[k])) pen$pts(xx(o$ctrl_vs_background[k]), y(k) + 0.85, 21, 1.15, pen$INK, "white", 0.45)
    pen$txt(cell[k], x1, y(k), hjust = 0.5); tl$call_mark(x2, y(k), isTRUE(o$empty[k]))
  }
  ## the key of the two marks, under the plot
  yk <- ya + 11.4
  pen$pts(0.7, yk, 21, 1.15, pen$INK, "white", 0.45); pen$txt(cap(samples[1]), 2.1, yk)
  k0 <- 2.1 + tl$tw(cap(samples[1])) + 2.2; pen$pts(k0, yk, 21, 1.15, pen$INK, pen$INK, 0.45); pen$txt(cap(samples[2]), k0 + 1.4, yk)
  invisible(NULL)
}

## step 2, the second sign: test sample over control, bin by bin, around each window. Dark bars and the bar
## beneath them, the stretch, with its length; red, the exon. Then whether it is long, and the call
.exonly_part_ko_long <- function(o, bins, m, red, samples) function(pen) {
  S <- .exonly_slots(); tl <- .exonly_tools(pen)
  TR <- 5.2; UND <- 3.0; cap <- 2
  mid <- (o$win_start - 1 + o$win_end) / 2
  half_span <- ceiling((m$reach + max(o$win_end - o$win_start + 1) / 2) / 1000)          # kb either side of the window's middle
  TW <- S$plot_max; KB <- TW / (2 * half_span); gx <- function(v) TW / 2 + v * KB; hw <- 0.42 * KB * m$bin / 1000
  nm <- lapply(seq_len(nrow(o)), function(k) .exonly_ko_name(o$gene[k], o$lab[k]))
  wn <- max(vapply(seq_len(nrow(o)), function(k) tl$tw(paste0(o$gene[k], " (", o$lab[k], ")")), 0))
  x1 <- TW + 2 + wn + 2.5 + tl$tw("Long") / 2; x2 <- x1 + tl$tw("Long") / 2 + 2.5
  pen$txt("Long", x1, 0.4, hjust = 0.5); pen$txt("Call", x2, 0.4)
  y <- 2.6; first <- y
  for (k in seq_len(nrow(o))) {
    top <- y; base <- top + TR; yc <- top + TR / 2; r <- o$gene[k] %in% red; co <- if (r) pen$ACC else pen$INK
    b <- bins[bins$gene == o$gene[k] & bins$id == o$id[k], ]
    yv <- function(v) base - TR * pmin(v, cap) / cap
    if (nrow(b)) {
      kb <- (b$bin_start + m$bin / 2 - mid[k]) / 1000; j <- b$judged & abs(kb) <= half_span
      if (any(j))
        grid::grid.rect(pen$ux(gx(kb[j])), pen$uy((yv(b$ratio[j]) + base) / 2), grid::unit(2 * hw, "mm"),
                        grid::unit(base - yv(b$ratio[j]), "mm"),
                        gp = grid::gpar(fill = ifelse(b$in_stretch[j], pen$READ, pen$READL), col = NA))
    }
    pen$seg(0, yv(m$half), TW, yv(m$half), pen$INK, 0.4, lty = "22"); pen$seg(0, base - TR, 0, base); pen$seg(0, base, TW, base)
    for (t in c(0, 1, 2)) pen$seg(-1.0, yv(t), 0, yv(t))
    for (t in c(0, 1)) pen$txt(format(t), -1.8, yv(t), hjust = 1)
    e0 <- gx((o$start[k] - 1 - mid[k]) / 1000); e1 <- gx((o$end[k] - mid[k]) / 1000); pad <- max(0, 0.5 - (e1 - e0)) / 2
    lab <- e1
    if (isTRUE(o$stretch_bp[k] > 0)) {
      s0 <- gx((o$stretch_from[k] - mid[k]) / 1000); s1 <- gx((o$stretch_to[k] - mid[k]) / 1000)
      pen$box(max(s0, 0), base + 0.55, min(s1, TW), base + 1.25, pen$READ); lab <- max(min(s1, TW), e1)
    }
    if (isTRUE(o$stretch_bp[k] > 0)) pen$txt(sprintf("%.1f kb", o$stretch_bp[k] / 1000), lab + 0.9, base + 1.45)
    pen$box(e0 - pad, base + 1.65, e1 + pad, base + 2.35, pen$ACC)
    pen$txtx(nm[[k]], TW + 2, yc, col = co); tl$call_mark(x1, yc, isTRUE(o$long[k]))
    kn <- o$verdict[k] == "KNOCKOUT"
    pen$txt(if (kn) "Knockout" else if (o$verdict[k] == "candidate") "Candidate" else "Not detected", x2, yc,
            col = if (kn) pen$ACC else pen$TXT, face = if (kn) "bold" else "plain")
    y <- base + UND
  }
  ya <- y + 0.9; pen$seg(0, ya, TW, ya)
  st <- pretty(c(-half_span, half_span), n = 4); st <- st[abs(st) <= half_span]
  for (t in st) { pen$seg(gx(t), ya, gx(t), ya + 1.0); pen$txt(tl$neg(t), gx(t), ya + 3.4, hjust = 0.5) }
  pen$txt("Distance from the window (kb)", TW / 2, ya + 7.4, hjust = 0.5)
  ## what the bars are, in the line of the column headings: a row is too short for a title along its axis
  cp <- function(s) paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s)))
  pen$txt(sprintf("%s / %s", cp(samples[2]), samples[1]), 0, 0.4)
  invisible(NULL)
}

## ---- the one call -------------------------------------------------------------------------------

#' Every figure of a genome-wide screen
#'
#' Draws each part of a screen's result as a figure of its own, without panel letters, titles or page layout,
#' and writes each as a PNG and a PDF when `dir` is given.
#'
#' @param x The object [exonly_screen_transgene()] or [exonly_screen_knockout()] returned.
#' @param dir Where to write the figures. It is created if it does not exist, and files of the same names are
#'   overwritten. `NULL` (the default) writes nothing and only returns the figures.
#' @param prefix Put in front of every file name.
#' @param highlight Names of the genes drawn in red. `NULL` takes the screen's `truth` if it was given one, and
#'   otherwise the genes the screen calls; for a transgene screen also the gene named with `gene` in
#'   [exonly_screen_transgene()]. No number depends on it.
#' @param n_label For a transgene screen, how many genes are named on the all-genes figure beside the highlighted
#'   ones: those with the highest odds ratios.
#' @param samples What the two samples are called in the figures, as `c(control, test)`. `NULL` is
#'   `c("control", "transgenic")` for a transgene screen and `c("control", "knockout")` for a knockout screen.
#' @param font,palette Passed to [exonly_page()].
#' @param res Resolution of the PNGs, in dpi.
#' @param png,pdf Which formats to write.
#' @param quiet Suppress the messages.
#' @return Invisibly, a named list of `exonly_figure`s (see [exonly_draw()]), in the order below. The files
#'   written are in `attr(, "files")`, and `attr(, "sizes")` gives the canvas of each figure in mm.
#' @details For a transgene screen:
#'   \describe{
#'     \item{`transgene_genes`}{every testable gene: the exon:intron cut-site ratio of the control against that of
#'       the test sample, on log axes}
#'     \item{`transgene_highest`}{the ten highest odds ratios with their intervals}
#'     \item{`transgene_calibration`}{step 1: the scatter of the odds ratio against the counting error, with the
#'       line fitted through it. Its height at zero is the excess scatter `A`; the dashed line is what counting
#'       error alone would give}
#'     \item{`transgene_ranking`}{step 1: every testable gene by its counting error and its odds ratio, with the
#'       scatter of one standard deviation (solid lines) and the score of the last candidate (dashed)}
#'     \item{`transgene_joined_<gene>`}{step 2, once for each gene called and for the gene the screen was asked
#'       for: which exons its exon-joining fragments join, above the gene in the transgenic sample and below it
#'       in the control. A gene without such a fragment is drawn without arcs}
#'     \item{`transgene_candidates`}{step 2: the share of exon-joining fragments of every candidate in both
#'       samples, with its interval, beside that of all other genes, and the call}
#'   }
#'   For a knockout screen:
#'   \describe{
#'     \item{`knockout_windows`}{every window tested, by its cut sites in the control and its odds ratio, as a
#'       density. The dashed line is `half`; below the solid line a window is significantly below `half`, at the
#'       median depth of the pair}
#'     \item{`knockout_ranking`}{step 1: the `top` genes with the lowest upper limits, each with its odds ratio
#'       and the limit; filled where the limit is below `half`}
#'     \item{`knockout_empty`}{step 2, for the genes that passed step 1: the window against the background in both
#'       samples, the cut sites observed and expected, and whether it is empty}
#'     \item{`knockout_long`}{step 2, for the same genes: test sample over control in the bins around the window,
#'       the stretch with its length, whether it is long, and the call}
#'     \item{`knockout_exons_<gene>`}{once for each gene called: the windows of the gene, from its first exon to
#'       its last, with their cut sites and odds ratios (of a gene with many windows, the one the call rests on
#'       and five on either side), and the cut sites they are compared with: those of the rest of the gene, or
#'       of the nearby DNA}
#'     \item{`knockout_background_<gene>`}{once for each gene called: the bins whose median is its background, in
#'       both samples, with the window itself. For a gene compared with the nearby DNA they lie on either side of
#'       the gene, which is drawn at a fixed width}
#'   }
#'   A window is named by the number of the transcript's exon it lies in, `Gene (E4)`; see
#'   [exonly_screen_knockout()] for when the `id` of the feature table is used instead.
#'
#'   A gene named with `gene` in the screen is drawn whatever its rank: in a transgene screen it has a row of
#'   `transgene_candidates` and a `transgene_joined_<gene>`; in a knockout screen it is drawn with the genes that
#'   passed step 1 and has the two figures of its own. When a knockout screen has no gene to show in step 2, the
#'   last four figures are left out with a message.
#'
#'   Scores, limits, counts and verdicts are those of `x`. Two things are computed for drawing only: the intervals
#'   in `knockout_exons_<gene>`, which are not corrected for the number of windows, and the solid line of
#'   `knockout_windows`.
#'
#'   Distances are fixed, so a figure is as wide as what it holds, plus a margin of 2 mm. A plot with two
#'   continuous axes is 40 mm square, a gene named under an axis takes 3 mm, and a profile along a gene or around
#'   a window is 60 mm wide. The canvas is fitted to the drawing by reading it as
#'   an image.
#' @seealso [exonly_write()] for the tables of the same screen.
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' w <- exonly_windows(exonly_fragments(ex$control), exonly_fragments(ex$knockout), ft)
#' f <- exonly_screen_figures(exonly_screen_knockout(w), res = 100)     # dir = <folder> writes them
#' attr(f, "sizes")
#' @export
exonly_screen_figures <- function(x, dir = NULL, prefix = "", highlight = NULL, n_label = 2L,
                                  samples = NULL,
                                  font = c("Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "sans"),
                                  palette = "v2", res = 600, png = TRUE, pdf = TRUE, quiet = FALSE) {
  if (!inherits(x, "exonly_screen"))
    stop("x must be what exonly_screen_transgene() or exonly_screen_knockout() returned; got ",
         paste(class(x), collapse = "/"), ".", call. = FALSE)
  m <- attr(x, "exonly_screen", exact = TRUE)
  kind <- m$kind
  if (!kind %in% c("transgene", "knockout"))
    stop("this screen is of kind \"", kind, "\"; only transgene and knockout screens have figures.", call. = FALSE)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || basename(paste0(prefix, "x")) != paste0(prefix, "x"))
    stop("prefix must be one string with no directory in it; the directory is `dir`.", call. = FALSE)
  if (!is.null(dir) && !isTRUE(png) && !isTRUE(pdf)) stop("nothing to write: png and pdf are both FALSE.", call. = FALSE)
  if (!is.numeric(n_label) || length(n_label) != 1L || is.na(n_label) || n_label < 0)
    stop("n_label must be one whole number >= 0.", call. = FALSE)
  if (is.null(samples)) samples <- if (kind == "transgene") c("control", "transgenic") else c("control", "knockout")
  if (!is.character(samples) || length(samples) != 2L || anyNA(samples) || any(!nzchar(samples)))
    stop("samples must be two names, c(control, test).", call. = FALSE)
  res_tab <- as.data.frame(x$result)
  if (is.null(highlight)) {
    highlight <- if (!is.null(m$truth) && length(m$truth) == 1L && !is.na(m$truth)) m$truth
                 else if (kind == "transgene") res_tab$gene[res_tab$verdict == "TRANSGENE"]
                 else res_tab$gene[res_tab$verdict == "KNOCKOUT"]
    ## outside the candidates a gene is a point among thousands: unmarked, the one asked for could not be found
    if (kind == "transgene") highlight <- union(highlight, m$gene)
    highlight <- intersect(highlight, if (kind == "transgene") x$genes$gene else x$windows$gene)      # a `truth` that could not be tested has no mark
  }
  if (!is.character(highlight)) stop("highlight must be gene names.", call. = FALSE)
  all_genes <- if (kind == "transgene") x$genes$gene else x$windows$gene
  bad <- setdiff(highlight, all_genes)
  if (length(bad))
    stop("highlight names ", paste(utils::head(bad, 3), collapse = ", "), ", which ",
         if (length(bad) > 1L) "are not genes" else "is not a gene", " of this screen.", call. = FALSE)
  family <- exonly_font(font)
  fit <- function(body) .exonly_fit(body, family, res, palette)
  figs <- list()

  if (kind == "transgene") {
    g <- as.data.frame(x$genes); g <- g[g$powered %in% TRUE & is.finite(g$z), ]
    if (!nrow(g)) stop("the screen has no testable gene to draw.", call. = FALSE)
    red <- intersect(highlight, g$gene)           # a highlighted gene that is not testable has no mark to colour
    rest <- g[!g$gene %in% red, ]
    named <- c(red, utils::head(rest$gene[order(-rest$odds_ratio)], as.integer(n_label)))
    figs$transgene_genes <- fit(.exonly_part_genes(g, named, red, samples, "above"))
    figs$transgene_highest <- fit(.exonly_part_highest(g, red))
    figs$transgene_calibration <- fit(.exonly_part_scatter_fit(as.data.frame(x$calibration), m$A, m$B))
    figs$transgene_ranking <- fit(.exonly_part_ranking_top(g, res_tab[res_tab$rank %in% seq_len(m$top), ], m$A, m$B, red))
    fr <- as.data.frame(x$fragments); ft <- as.data.frame(x$features)
    for (i in which(res_tab$verdict == "TRANSGENE" | res_tab$gene %in% m$gene)) {
      gn <- res_tab$gene[i]
      figs[[paste0("transgene_joined_", gn)]] <- fit(.exonly_part_joined(gn, ft[ft$gene == gn, ], fr[fr$gene == gn, ],
        unlist(res_tab[i, c("joined_ctrl", "exonic_ctrl", "joined_tg", "exonic_tg")]), m$limit, samples))
    }
    o <- as.data.frame(x$joined); o <- o[!o$gene %in% res_tab$gene, ]
    figs$transgene_candidates <- fit(.exonly_part_candidates(res_tab,
      100 * c(sum(o$joined_ctrl) / sum(o$exonic_ctrl), sum(o$joined_tg) / sum(o$exonic_tg)), m$k_interval, intersect(highlight, res_tab$gene), samples))
  } else {
    w <- as.data.frame(x$windows); red <- intersect(highlight, w$gene)
    ## what each window is called on a figure; the tables are still matched by `id`
    w$lab <- .exonly_ko_exon(w$id, w$exon_number, m); res_tab$lab <- .exonly_ko_exon(res_tab$id, res_tab$exon_number, m)
    top_tab <- res_tab[res_tab$rank <= m$top, ]
    figs$knockout_windows <- fit(.exonly_part_ko_windows(w, top_tab, m, red))
    figs$knockout_ranking <- fit(.exonly_part_ko_ranking(top_tab, m, red))
    put <- res_tab[res_tab$step1 %in% TRUE | res_tab$gene %in% m$gene, ]
    if (!nrow(put)) {
      if (!quiet) message("no gene passes step 1, so there is nothing of step 2 to draw.")
    } else {
      bins <- as.data.frame(x$bins); bg <- as.data.frame(x$background)
      figs$knockout_empty <- fit(.exonly_part_ko_empty(put, m, red, samples))
      figs$knockout_long <- fit(.exonly_part_ko_long(put, bins, m, red, samples))
      own <- put[put$verdict == "KNOCKOUT" | put$gene %in% m$gene, ]
      for (i in seq_len(nrow(own))) {
        gn <- own$gene[i]; wg <- w[w$gene == gn & w$seqn == own$seqn[i], ]
        wg <- wg[order(as.integer(sub("^E", "", wg$lab))), ]          # the gene's exons from its first to its last
        figs[[paste0("knockout_exons_", gn)]] <- fit(.exonly_part_ko_exons(gn, wg, own$id[i], m, samples))
        b1 <- bg[bg$gene == gn & bg$id == own$id[i], ]
        if (nrow(b1)) figs[[paste0("knockout_background_", gn)]] <- fit(.exonly_part_ko_background(own[i, ], b1, m, samples))
      }
    }
  }

  names(figs) <- gsub("[^A-Za-z0-9_.-]", "_", names(figs))
  files <- character(0)
  if (!is.null(dir)) {
    for (nm in names(figs)) {
      o <- exonly_save(figs[[nm]], paste0(prefix, nm), dir = dir, png = png, pdf = pdf, quiet = TRUE)
      files <- c(files, attr(o, "files"))
    }
    if (!quiet)
      message(sprintf("wrote %d figure%s to %s: %s", length(figs), if (length(figs) == 1L) "" else "s",
                      dir, paste(paste0(prefix, names(figs)), collapse = ", ")))
  }
  attr(figs, "files") <- files
  attr(figs, "sizes") <- data.table::data.table(figure = names(figs),
    width_mm = vapply(figs, function(f) f$page$width, 0), height_mm = vapply(figs, function(f) f$page$height, 0))
  invisible(figs)
}

#' Write everything a screen produced: its tables, its figures and its report
#'
#' Calls [exonly_write()], [exonly_screen_figures()] and [exonly_screen_report()], and puts what they write in
#' one directory. Files of the same names are overwritten.
#'
#' @param x The object [exonly_screen_transgene()] or [exonly_screen_knockout()] returned.
#' @param dir Where to write. It is created if it does not exist. The tables go to `dir/tables`, the figures to
#'   `dir/figures` and the report to `dir/transgene_report.pdf` or `dir/knockout_report.pdf`.
#' @param prefix Put in front of every file name, so that two screens can share a directory.
#' @param samples The names of the two samples, `c(control, test)`, in the figures and the report.
#' @param ... Passed to [exonly_screen_figures()]: `highlight`, `n_label`, `font`, `palette`, `res`, `png`, `pdf`.
#' @param quiet Suppress the lines that say what was written.
#' @return Invisibly, a list with `tables` (the paths [exonly_write()] returned), `figures` (the list
#'   [exonly_screen_figures()] returned) and `report` (the path of the report, or `NULL`).
#' @details The tables have the default names and columns of [exonly_write()]. For a transgene screen they are
#'   `screen_result.csv` (the answer, one row per candidate), `screen_all_genes.csv`, `screen_calibration.csv`,
#'   `screen_joined.csv` (the exon-joining fragments of every gene) and `screen_fragments.csv` (those of the
#'   candidates, by pair of exons). For a knockout screen they are `ko_result.csv`, `ko_windows.csv.gz` (every
#'   window tested), `ko_bins.csv` (the bins around the windows examined in step 2) and `ko_background.csv` (the
#'   bins whose median is their background). Call [exonly_write()] yourself for other names, another row order or
#'   a part of them.
#'
#'   The figures are drawn first, so an error in them leaves no tables behind.
#'
#'   The report holds the figures as they were drawn, so `samples`, `font`, `palette` and `res` apply to it too.
#'   It is a PDF whatever `png` and `pdf` say. Where R can write no PDF it is left out, and the figures need
#'   `pdf = FALSE`.
#' @seealso [exonly_write()], [exonly_screen_figures()], [exonly_screen_report()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' w <- exonly_windows(exonly_fragments(ex$control), exonly_fragments(ex$knockout), ft)
#' d <- file.path(tempdir(), "exonly-screen")
#' exonly_screen_export(exonly_screen_knockout(w), d, res = 100, pdf = FALSE)
#' list.files(d)
#' @export
exonly_screen_export <- function(x, dir, prefix = "", samples = NULL, ..., quiet = FALSE) {
  if (!inherits(x, "exonly_screen"))
    stop("x must be what exonly_screen_transgene() or exonly_screen_knockout() returned; got ",
         paste(class(x), collapse = "/"), ".", call. = FALSE)
  if (missing(dir) || !is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir))
    stop("dir must be one directory path; the tables go to dir/tables and the figures to dir/figures.",
         call. = FALSE)
  td <- file.path(dir, "tables"); fd <- file.path(dir, "figures")
  for (d in c(td, fd))
    if (!dir.exists(d) && !dir.create(d, recursive = TRUE, showWarnings = FALSE))
      stop("cannot create the directory \"", d, "\"", call. = FALSE)
  m <- attr(x, "exonly_screen", exact = TRUE)
  spec <- .exonly_write_spec(m$kind)
  have <- names(spec)[vapply(spec, function(s) !is.null(x[[s$from]]), TRUE)]
  ## the figures first: an argument they refuse leaves no tables behind
  figs <- exonly_screen_figures(x, dir = fd, prefix = prefix, samples = samples, ..., quiet = TRUE)
  tabs <- exonly_write(x, td, which = have, prefix = paste0(prefix, if (identical(m$kind, "transgene")) "screen_" else "ko_"))
  rep <- NULL
  if (.exonly_pdf_can())
    rep <- attr(exonly_screen_report(x, dir, prefix = prefix, samples = samples,
                                     figures = figs, quiet = TRUE), "files")
  if (!quiet) {
    if (length(rep)) message(sprintf("wrote the report to %s", rep))
    message(sprintf("wrote %d table%s to %s: %s", length(tabs), if (length(tabs) == 1L) "" else "s", td,
                    paste(basename(tabs), collapse = ", ")))
    message(sprintf("wrote %d figure%s to %s: %s", length(figs), if (length(figs) == 1L) "" else "s", fd,
                    paste(names(figs), collapse = ", ")))
  }
  invisible(list(tables = tabs, figures = figs, report = rep))
}
