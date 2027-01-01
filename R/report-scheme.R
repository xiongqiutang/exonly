## =================================================================================================
## report-scheme.R: how each screen works, as one row of drawings on its report.
##
## A schematic: the gene, its cut sites and its fragments are not read from the counts. Only the settings
## written into it (half, top, the lengths and the levels) are the screen's own. Both reports have the same
## four cells in the same places: counting, step 1, step 2, verdict. Every position is fixed, in mm from the
## top-left corner of the row, and no text is measured: a long sample name runs into what stands beside it.
## =================================================================================================

.exonly_scheme_height <- function() 36.4

## the cells: where each begins, in mm from the left edge of the row
.exonly_scheme_cells <- function() c(a = 0, b = 64, c = 101, d = 144)

.exonly_scheme_arrow <- function() grid::arrow(length = grid::unit(1.1, "mm"), type = "closed", angle = 24)

## the headings of the four cells, and an arrow from each cell to the next
.exonly_scheme_frame <- function(pen, x0, y0, heads) {
  C <- .exonly_scheme_cells()
  for (k in seq_along(C)) pen$txt(heads[k], x0 + C[[k]], y0 + 1.2, pen$FS_TITLE, face = "bold")
  for (x in c(60.2, 97.4, 140.4)) pen$seg(x0 + x, y0 + 17, x0 + x + 2.8, y0 + 17, lwd = 0.6, arrow = .exonly_scheme_arrow())
  invisible(C)
}

## the last cell: which outcome of the two steps gives which verdict
.exonly_scheme_verdicts <- function(pen, x, y0, rows, note = character()) {
  for (k in seq_along(rows)) {
    yy <- y0 + 7.0 + 6.4 * (k - 1); hit <- isTRUE(rows[[k]][[3]])
    pen$txt(rows[[k]][[1]], x, yy)
    pen$seg(x + 15.4, yy, x + 18.0, yy, lwd = 0.5, arrow = .exonly_scheme_arrow())
    pen$txt(rows[[k]][[2]], x + 19.2, yy, pen$FS_TITLE, if (hit) pen$ACC else pen$TXT, if (hit) "bold" else "plain")
  }
  for (k in seq_along(note)) pen$txt(note[k], x, y0 + 29.4 + 3.3 * (k - 1))
  invisible(NULL)
}

## a gene: a line, and its exons on it
.exonly_scheme_gene <- function(pen, x0, x1, y, exons, line = pen$INK) {
  pen$seg(x0, y, x1, y, line, 0.5)
  for (e in exons) pen$box(e[1], y - 1.4, e[2], y + 1.4, pen$ACC)
  invisible(NULL)
}

## ---- the knockout screen ----------------------------------------------------------------------------
.exonly_scheme_knockout <- function(pen, x0, y0, m, samples) {
  cap <- .exonly_report_cap
  num <- .exonly_num
  half <- format(m$half)
  C <- .exonly_scheme_frame(pen, x0, y0, c("Counting", "Step 1: loss of cut sites", "Step 2: evidence of deletion", "Verdict"))

  ## what is counted: a window around each coding exon, and the rest of the gene
  xa <- x0 + C[["a"]]; g0 <- xa + 15; g1 <- xa + 58; yg <- y0 + 10.4
  ex <- list(c(g0 + 3, g0 + 7.5), c(g0 + 19.2, g0 + 23.8), c(g0 + 35.5, g0 + 40))
  wl <- ex[[2]][1] - 3.2; wr <- ex[[2]][2] + 3.2
  pen$box(wl, yg - 2.6, wr, yg + 2.6, pen$ACCL)
  .exonly_scheme_gene(pen, g0, g1, yg, ex)
  pen$seg(wl, yg - 3.6, wr, yg - 3.6, lwd = 0.4)
  for (x in c(wl, wr)) pen$seg(x, yg - 3.6, x, yg - 2.9, lwd = 0.4)
  pen$txt(sprintf("window: exon \u00b1 %s bp", num(m$flank)), (wl + wr) / 2, yg - 5.3, hjust = 0.5)
  tick <- seq(g0 + 0.6, g1 - 0.6, by = 1.2); y1 <- y0 + 17.2; y2 <- y0 + 22.2
  for (t in tick) pen$seg(t, y1 - 1.1, t, y1 + 1.1, pen$READ, 0.45)
  for (t in tick[tick < wl - 0.8 | tick > wr + 0.8]) pen$seg(t, y2 - 1.1, t, y2 + 1.1, pen$READ, 0.45)
  pen$txt(cap(samples[1]), xa, y1); pen$txt(cap(samples[2]), xa, y2)
  yr <- y0 + 25.6
  pen$seg(g0, yr, wl - 0.6, yr, lwd = 0.4); pen$seg(wr + 0.6, yr, g1, yr, lwd = 0.4)
  pen$txt("rest of the gene", (g0 + g1) / 2, yr + 2.5, hjust = 0.5)
  pen$seg(xa + 0.6, y0 + 31.6, xa + 0.6, y0 + 33.8, pen$READ, 0.45); pen$txt("cut site (fragment end)", xa + 2.2, y0 + 32.7)

  ## step 1: the odds ratio of the window, and what passes
  xb <- x0 + C[["b"]]
  pen$txt("Cut-site odds ratio:", xb, y0 + 6.0)
  pen$txt(sprintf("(window / rest) in %s", samples[2]), xb, y0 + 9.3)
  pen$txt(sprintf("divided by that in %s.", samples[1]), xb, y0 + 12.6)
  ax <- function(v) xb + 1 + 30 * v; ya <- y0 + 22.6
  pen$seg(ax(0), ya, ax(1), ya)
  for (t in c(0, m$half, 1)) { pen$seg(ax(t), ya, ax(t), ya + 0.9); pen$txt(format(t), ax(t), ya + 2.8, hjust = 0.5) }
  pen$seg(ax(m$half), y0 + 16.0, ax(m$half), ya, pen$INK, 0.4, lty = "22")
  whisk <- function(v, hi, yy, col, fill) {
    pen$seg(ax(v), yy, ax(hi), yy, col, 0.45); pen$seg(ax(hi), yy - 0.7, ax(hi), yy + 0.7, col, 0.45)
    pen$pts(ax(v), yy, 21, 1.3, col, fill, 0.45)
  }
  whisk(0.08 * m$half / 0.5, 0.72 * m$half, y0 + 17.6, pen$ACC, pen$ACC)
  whisk(0.84 * m$half, min(0.98, 1.44 * m$half), y0 + 20.2, pen$INK, "white")
  pen$txt(sprintf("Passed: upper limit < %s,", half), xb, y0 + 29.4)
  pen$txt(sprintf("among the %d lowest.", m$top), xb, y0 + 32.7)

  ## step 2: empty, or long
  xc <- x0 + C[["c"]]
  bars <- function(h, yb, col, w = 1.1, step = 1.5)
    for (k in seq_along(h)) if (h[k] > 0) pen$box(xc + 0.4 + step * (k - 1), yb - h[k], xc + 0.4 + step * (k - 1) + w, yb, col[k])
  ## empty: the window against what ordinary DNA nearby yields
  he <- c(5.2, 6.1, 5.6, 6.3, 0.35, 5.9, 5.4, 6.2, 5.7); yb <- y0 + 13.2
  bars(he, yb, ifelse(seq_along(he) == 5L, pen$ACC, pen$READL))
  pen$seg(xc, yb - 5.8, xc + 14, yb - 5.8, pen$INK, 0.4, lty = "22"); pen$seg(xc, yb, xc + 14, yb)
  pen$txt("Empty", xc + 16, y0 + 6.0, face = "bold")
  pen$txt(sprintf("window below %s of", half), xc + 16, y0 + 9.3); pen$txt("the background", xc + 16, y0 + 12.6)
  pen$txt("or", xc + 16, y0 + 17.0)
  ## long: test over control in the bins around the window
  hl <- c(1.0, 1.1, 0.2, 0.15, 0.22, 0.18, 0.2, 1.05, 0.95) * 5.2; yb <- y0 + 27.6
  bars(hl, yb, ifelse(hl < 0.5 * 5.2, pen$READ, pen$READL))
  pen$seg(xc, yb - 0.5 * 5.2, xc + 14, yb - 0.5 * 5.2, pen$INK, 0.4, lty = "22"); pen$seg(xc, yb, xc + 14, yb)
  pen$seg(xc + 3.4, yb + 1.1, xc + 10.5, yb + 1.1, pen$READ, 0.9)
  pen$txt("Long", xc + 16, y0 + 21.0, face = "bold")
  pen$txt(sprintf("below %s of %s", half, samples[1]), xc + 16, y0 + 24.3)
  pen$txt(sprintf("over \u2265 %s bp", num(m$long)), xc + 16, y0 + 27.6)
  pen$txt("Either supports a deletion.", xc, y0 + 32.7)

  .exonly_scheme_verdicts(pen, x0 + C[["d"]], y0,
    list(list("Both steps", "KNOCKOUT", TRUE), list("Step 1 only", "candidate", FALSE), list("Not step 1", "not detected", FALSE)),
    c("Candidate: cut sites reduced,", "deletion not confirmed."))
  invisible(NULL)
}

## ---- the transgene screen ---------------------------------------------------------------------------
.exonly_scheme_transgene <- function(pen, x0, y0, m, samples) {
  cap <- .exonly_report_cap
  num <- .exonly_num
  C <- .exonly_scheme_frame(pen, x0, y0, c("Counting", "Step 1: exon enrichment", "Step 2: exon-joining fragments", "Verdict"))

  ## What is counted. The gene in the genome, with its introns, which both samples have; and the transgene, a
  ## cDNA copy without introns, which only the test sample has. Under them, where the fragments of each sample
  ## align: those of the genome anywhere, those of the copy on the exons only, and one that crosses an exon
  ## junction of the copy with its two ends in two exons of the gene.
  xa <- x0 + C[["a"]]; g0 <- xa + 15; g1 <- xa + 58; yg <- y0 + 6.6
  ew <- 5.2; ex <- list(c(g0 + 2, g0 + 2 + ew), c(g0 + 18.9, g0 + 18.9 + ew), c(g0 + 35.8, g0 + 35.8 + ew))
  .exonly_scheme_gene(pen, g0, g1, yg, ex, pen$INT)
  pen$txt("Gene", xa, yg)
  ## the cDNA: the same exons, joined; a thin line leads from each exon of the gene to its place in the copy
  yc <- y0 + 12.6; c0 <- g0 + 9.0
  cd <- lapply(0:2, function(k) c(c0 + ew * k, c0 + ew * (k + 1)))
  for (k in seq_len(3L)) pen$seg(mean(ex[[k]]), yg + 1.4, mean(cd[[k]]), yc - 1.4, pen$INK, 0.3, lty = "13")
  for (k in seq_len(3L)) pen$box(cd[[k]][1], yc - 1.4, cd[[k]][2], yc + 1.4, pen$ACC, pen$INK, lwd = 0.3)
  pen$txt("Transgene", xa, yc); pen$txt("cDNA: no introns", cd[[3]][2] + 1.5, yc)
  ## the fragments of each sample, where they align on the gene
  frag <- function(a, yy, col, len = 2.6) pen$seg(g0 + a, yy, g0 + a + len, yy, col, 0.9)
  base <- c(0.3, 4.3, 9.4, 13.6, 19.6, 26.0, 30.4, 36.2, 39.6)        # from the genome: anywhere, in both samples
  y1 <- y0 + 18.2; y2 <- y0 + 22.2
  for (a in base) { frag(a, y1, pen$READ); frag(a, y2, pen$READ) }
  for (a in c(2.3, 4.6, 19.2, 21.5, 36.1, 38.4)) frag(a, y2 + 1.5, pen$READ)   # from the copy: on the exons
  ## from the copy, across a junction: one end in each of two exons
  join <- function(a, b, yy) {
    e1 <- ex[[which(vapply(ex, function(q) g0 + a >= q[1] && g0 + a <= q[2], TRUE))]]
    e2 <- ex[[which(vapply(ex, function(q) g0 + b >= q[1] && g0 + b <= q[2], TRUE))]]
    pen$seg(e1[2], yy, e2[1], yy, pen$ACC, 0.3, lty = "13")
    pen$seg(g0 + a, yy, e1[2], yy, pen$ACC, 0.9); pen$seg(e2[1], yy, g0 + b, yy, pen$ACC, 0.9)
  }
  join(4.4, 21.3, y2 + 3.1); join(21.6, 38.6, y2 + 4.6)
  pen$txt(cap(samples[1]), xa, y1); pen$txt(cap(samples[2]), xa, y2 + 0.8)
  ## the key of the two kinds of fragment
  yk <- y0 + 30.0
  pen$seg(xa + 1.7, yk, xa + 4.3, yk, pen$READ, 0.9); pen$txt("fragment aligned to the gene", xa + 7.4, yk)
  yk <- y0 + 33.3
  pen$seg(xa, yk, xa + 1.8, yk, pen$ACC, 0.9); pen$seg(xa + 1.8, yk, xa + 4.2, yk, pen$ACC, 0.3, lty = "13"); pen$seg(xa + 4.2, yk, xa + 6.0, yk, pen$ACC, 0.9)
  pen$txt("exon-joining fragment", xa + 7.4, yk)

  ## step 1: the odds ratio of the gene, ranked
  xb <- x0 + C[["b"]]
  pen$txt("Cut-site odds ratio:", xb, y0 + 6.0)
  pen$txt(sprintf("(exons / introns) in %s", samples[2]), xb, y0 + 9.3)
  pen$txt(sprintf("divided by that in %s.", samples[1]), xb, y0 + 12.6)
  z <- c(0.6, 0.9, 1.3, 1.6, 2.1, 2.5, 3.3, 4.4, 6.2); ya <- y0 + 22.4
  pen$seg(xb + 1, ya, xb + 31, ya)
  for (k in seq_along(z)) pen$pts(xb + 3 + 3.2 * (k - 1), ya - 1.0 * z[k], 21, 1.3, pen$INK, if (k > 6L) pen$INK else "white", 0.45)
  pen$txt("genes, by z-score", xb + 1, ya + 2.3)
  pen$txt("z = log(odds ratio) / scatter.", xb, y0 + 29.4)
  pen$txt(sprintf("The %d highest enter step 2.", m$top), xb, y0 + 32.7)

  ## step 2: the share of exon-joining fragments, against the other genes and against the control
  xc <- x0 + C[["c"]]
  pen$txt("Share of exon-joining fragments", xc, y0 + 6.0)
  row <- function(s, len, yy, col) { pen$txt(s, xc, yy); pen$box(xc + 19, yy - 1.0, xc + 19 + len, yy + 1.0, col) }
  row(samples[2], 16, y0 + 10.2, pen$ACC); row("other genes", 1.2, y0 + 13.8, pen$READ); row(samples[1], 0.6, y0 + 17.4, pen$READ)
  pen$seg(xc + 19, y0 + 8.6, xc + 19, y0 + 19.0)
  pen$txt("Called: above the other genes", xc, y0 + 22.8)
  pen$txt(sprintf("(adjusted P < %s) and above", format(m$p_background)), xc, y0 + 26.1)
  pen$txt(sprintf("%s (P < %s).", samples[1], format(m$p_control)), xc, y0 + 29.4)
  pen$txt(sprintf("Intron length \u2265 %s bp.", num(m$limit)), xc, y0 + 32.7)

  .exonly_scheme_verdicts(pen, x0 + C[["d"]], y0,
    list(list("Both steps", "TRANSGENE", TRUE),
         list(sprintf("Else, A \u2264 %s", format(m$max_excess)), "not detected", FALSE),
         list(sprintf("Else, A > %s", format(m$max_excess)), "no conclusion", FALSE)),
    c("A, excess scatter between", "the two samples."))
  invisible(NULL)
}
