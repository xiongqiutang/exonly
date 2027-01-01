## =================================================================================================
## gene-report.R: the cut sites of one gene in two samples, on a page.
##
## A screen calls, this describes: it is asked about one gene, named by the caller, shows its cut sites along
## the gene and exon by exon, and says in one hedged sentence what they may mean. Which sentence is written
## follows from the limits of the screens, applied to this gene alone (see the help page). The sentences are in
## .exonly_gene_words_*(), apart from the drawing, so that each can be tested.
## =================================================================================================

## ---- the cut sites of the region ----------------------------------------------------------------

## The handles to read the region with: the ones given, or the libraries recorded with the counts, opened
## again. The second works only when every barcode was counted, because the counts record how many barcodes
## were chosen and not which.
.exonly_gene_handles <- function(given, recorded, what) {
  if (!is.null(given)) {
    if (inherits(given, "exonly_fragments")) given <- list(given)
    if (!is.list(given) || !length(given) || !all(vapply(given, inherits, TRUE, "exonly_fragments")))
      stop(what, " must be an exonly_fragments() handle, or a list of them for a sample of several libraries.", call. = FALSE)
    return(given)
  }
  if (is.null(recorded))
    stop("x does not say which files its ", what, " sample was counted from (a table read back from a file has lost that). ",
         "Pass ", what, " = exonly_fragments(<file>, barcodes = <the barcodes counted>).", call. = FALSE)
  lapply(recorded, function(l) {
    if (!is.na(l$barcodes))
      stop("the ", what, " library ", l$name, " was counted over ", .exonly_num(l$barcodes), " chosen barcodes, and the ",
           "counts do not record which. Pass ", what, " = exonly_fragments(<file>, barcodes = <the same barcodes>).", call. = FALSE)
    exonly_fragments(l$path, name = if (is.na(l$name)) NULL else l$name)
  })
}

## Every cut site of a region, over the libraries of one sample: both ends of every kept fragment, as in count.R.
.exonly_gene_sites <- function(handles, seqn, from, to) {
  unlist(lapply(handles, function(h) {
    k <- .exonly_contig_map(h$contigs, seqn)[[1L]]
    if (is.na(k)) stop("contig ", seqn, " is not in the tabix index of\n  ", h$path, call. = FALSE)
    x <- Rsamtools::scanTabix(Rsamtools::TabixFile(h$path, index = h$index),
                              param = GenomicRanges::GRanges(k, IRanges::IRanges(max(1L, from), to)))[[1L]]
    if (!length(x)) return(integer())
    keep <- if (is.null(h$barcodes)) NULL else unclass(h$barcodes)
    d <- data.table::fread(text = x, sep = "\t", header = FALSE, quote = "", na.strings = NULL, showProgress = FALSE,
                           select = if (is.null(keep)) c(V2 = "integer", V3 = "integer") else c(V2 = "integer", V3 = "integer", V4 = "character"))
    if (!is.null(keep)) d <- d[d$V4 %chin% keep]
    v <- c(d$V2 + 1L, d$V3); v[!is.na(v) & v >= from & v <= to]
  }), use.names = FALSE)
}

## The profile: the gene from its first exon to its last with a margin, in at most 160 bins of a round width.
.exonly_gene_profile <- function(control, test, seqn, start, end) {
  span <- max(end) - min(start) + 1; mar <- max(500, 0.15 * span); need <- (span + 2 * mar) / 160
  r <- as.vector(outer(c(1, 2, 5), 10^seq_len(6L))); w <- as.integer(r[r >= need][1L])
  from <- as.integer(max(0, (min(start) - mar) %/% w * w)); to <- as.integer(ceiling((max(end) + mar) / w) * w)
  s <- list(.exonly_gene_sites(control, seqn, from + 1L, to), .exonly_gene_sites(test, seqn, from + 1L, to))
  n <- (to - from) %/% w; tab <- lapply(s, function(v) tabulate((v - from - 1L) %/% w + 1L, n))
  list(bins = data.table::data.table(start = from + (seq_len(n) - 1L) * w + 1L, end = from + seq_len(n) * w, ctrl = tab[[1L]], tg = tab[[2L]]),
       width = w, sites = s)
}

## The region is read from the files again, so it must hold what x says. If it does not, the files or the
## barcodes are not the ones x was counted from, and the profile would show other data.
.exonly_gene_same <- function(sites, start, end, ctrl, tg, gene) {
  n <- function(v) vapply(seq_along(start), function(i) sum(v >= start[i] & v <= end[i]), 0L)
  a <- n(sites[[1L]]); b <- n(sites[[2L]])
  if (!all(a == ctrl) || !all(b == tg)) {
    i <- which(a != ctrl | b != tg)[1L]
    stop("the fragment files do not hold the cut sites x has for ", gene, ": at ", start[i], "-", end[i], " they give ", a[i], " and ", b[i],
         ", and x has ", ctrl[i], " and ", tg[i], ". The files, the barcodes or the feature table are not the ones x was counted with.", call. = FALSE)
  }
  invisible(TRUE)
}

## ---- what is written ----------------------------------------------------------------------------

## three or more in a row as a range; a list too long for the line as their number
.exonly_gene_exons <- function(lab) {
  v <- sort(as.integer(sub("^E", "", lab))); if (length(v) == 1L) return(paste("exon", v))
  s <- paste(vapply(split(v, cumsum(c(1L, diff(v) != 1L))), function(r)
    if (length(r) > 2L) paste0(r[1L], "-", r[length(r)]) else paste(r, collapse = ", "), ""), collapse = ", ")
  if (nchar(s) > 40L) paste(length(v), "exons") else paste("exons", s)
}

## per cent, without calling a few cut sites none
.exonly_gene_pct <- function(v) if (v > 0 && v < 1) "<1%" else sprintf("%.0f%%", v)

## z: enough (cut sites), above, below (the interval of the odds ratio against 1), long (the introns are long
## enough to assess exon-joining), joined (both tests), comparable (the two samples)
.exonly_gene_words_transgene <- function(z) {
  head <- if (!z$enough) ": too few cut sites to compare exons with introns"
          else if (z$above) ": cut sites increased in exons relative to introns"
          else if (z$below) ": cut sites decreased in exons relative to introns"
          else ": no significant change in exons relative to introns"
  weak <- c(if (!z$long) "short introns", if (!z$comparable) "variation between the two samples")
  read <- if (z$joined && z$above) "consistent with an additional cDNA copy of the gene."
          else if (z$joined) paste0("exon-joining fragments suggest an additional cDNA copy; ", if (z$enough)
            "exons as a whole show no significant increase." else "exons and introns cannot be compared.")
          else if (!z$enough) "an additional cDNA copy cannot be assessed."
          else if (z$above) paste0("may reflect a change in chromatin accessibility or an additional cDNA copy; ",
                                   if (z$long) "exon-joining fragments are not enriched." else "the introns are too short to distinguish them.")
          else paste0("no evidence of an additional cDNA copy.", if (length(weak)) sprintf(" Sensitivity is limited by %s.", paste(weak, collapse = " and ")))
  list(head = head, read = read)
}

## z: low, gone (the exons significantly below half; those that also meet a criterion of step 2), lowest (the
## exon with the lowest limit), left (its cut sites left, per cent), none (it has none), empty (its window),
## background (the DNA around it has cut sites to compare with), near_kb (how far that DNA reaches), region_kb
## (its depleted region), able (some exon has enough cut sites to show a loss), half (the share below which an
## exon counts as lost)
.exonly_gene_words_knockout <- function(z, samples) {
  head <- if (length(z$low)) { if (z$none) sprintf(": no cut sites at %s in %s", .exonly_gene_exons(z$lowest), samples[2])
                               else sprintf(": %s of cut sites remaining at %s", .exonly_gene_pct(z$left), .exonly_gene_exons(z$lowest)) }
          else if (!z$able) ": too few cut sites to assess the loss of an exon"
          else sprintf(": no exon significantly below %s of %s", if (z$half == 0.5) "half" else format(z$half), samples[1])
  read <- if (length(z$gone)) sprintf("consistent with a deletion that includes %s; %s", .exonly_gene_exons(z$gone),
                                      if (z$empty) "loss of accessibility alone would leave cut sites at background level."
                                      else sprintf("cut sites are reduced over %.1f kb.", z$region_kb))
          else if (length(z$low) && isFALSE(z$background)) sprintf("may reflect a deletion or loss of accessibility over a large region; %s has no background within %g kb.", samples[2], z$near_kb)
          else if (length(z$low)) "may reflect loss of accessibility or a deletion in a fraction of the cells; cut sites are not below background."
          else if (z$able) sprintf("no evidence of a deletion in more than %s of the cells; a deletion in fewer cells cannot be excluded.",
                                    if (z$half == 0.5) "half" else sprintf("%g%%", 100 * (1 - z$half)))
          else "a deletion cannot be assessed."
  list(head = head, read = read)
}

## ---- the figures --------------------------------------------------------------------------------

## The cut sites along the gene: both samples as thin lines on one logarithmic axis, under them the ratio in
## each bin as a dot in the colour of what the bin lies in, over light bands at the exons, and the gene.
##   e     the exons (start, end, lab, hit: the name in red)     tx    every exon of the transcript, or NULL
##   ref   list(ratio, name), what the ratio is held against      line  the background per bin in the test sample, or NULL
##   st    a region to mark, c(from, to), or NULL
.exonly_part_profile <- function(B, w, e, tx, whole, minus, chr, genome, ref, line, st, samples, half) function(pen) {
  tl <- .exonly_tools(pen); num <- .exonly_num; cap <- .exonly_report_cap
  Q <- 158; TR <- 15; RR <- 13; g0 <- B$start[1L] - 1L; g1 <- B$end[nrow(B)]
  px <- function(v) Q * (pmin(pmax(v, g0), g1) - g0) / (g1 - g0); mid <- (B$start + B$end) / 2; mx <- px(mid)
  top <- 10^ceiling(log10(max(B$ctrl, B$tg, 1) + 1)); tk <- c(0, 10^seq_len(log10(top))); h <- function(v) TR * log10(1 + v) / log10(1 + top)
  y0 <- 3.6; y1 <- y0 + TR; yr <- y1 + 5.4 + RR; yg <- yr + if (is.null(st)) 3.4 else 5.4
  a <- px(e$start - 1); b <- px(e$end)
  for (i in seq_len(nrow(e))) for (k in list(c(y0, y1), c(yr - RR, yr)))
    pen$box((a[i] + b[i] - max(0.3, b[i] - a[i])) / 2, k[1L], (a[i] + b[i] + max(0.3, b[i] - a[i])) / 2, k[2L], pen$ACCL)
  if (!is.null(line)) pen$seg(0, y1 - h(line), Q, y1 - h(line), pen$INT, 0.6, lty = "42")
  pen$pline(mx, y1 - h(B$ctrl), pen$INK, 0.6); pen$pline(mx, y1 - h(B$tg), pen$READ, 1.0)
  pen$seg(0, y0, 0, y1); pen$seg(0, y1, Q, y1)
  for (t in tk) { pen$seg(-1, y1 - h(t), 0, y1 - h(t)); pen$txt(num(t), -1.8, y1 - h(t), hjust = 1) }
  ## one entry of the legend, a line and its name from x on; returns where the next one begins
  key <- function(x, col, lwd, s, lty = 1, y = 1.2) { pen$seg(x, y, x + 5, y, col, lwd, lty = lty); pen$txt(s, x + 6, y); x + 6 + tl$tw(s) + 5 }
  x <- key(0, pen$INK, 0.6, cap(samples[1])); x <- key(x, pen$READ, 1.0, cap(samples[2])); if (!is.null(line)) key(x, pen$INT, 0.6, sprintf("background, %s", samples[2]), "42")
  ## the ratio, bin by bin; one of a few cut sites says nothing, so a bin with fewer than 5 in both samples together has no dot
  lim <- 8; v <- pmin(pmax((B$tg + 0.5) / (B$ctrl + 0.5), 1 / lim), lim); y <- function(u) yr - RR / 2 - RR / 2 * log(u) / log(lim); shown <- B$ctrl + B$tg >= 5
  ## a bin lies in what its middle lies in, or in the exon whose middle it holds: in a long gene the bins are wider than the exons
  inside <- function(d) vapply(seq_along(mid), function(i) any(mid[i] >= d$start & mid[i] <= d$end | (d$start + d$end) / 2 >= B$start[i] & (d$start + d$end) / 2 <= B$end[i]), TRUE)
  own <- if (is.null(tx) || whole) "exon" else "coding exon"; out <- if (is.null(tx)) "beyond the exons shown" else "outside the gene"
  lo <- min(e$start, tx$start); hi <- max(e$end, tx$end)
  kind <- ifelse(inside(e), own, ifelse(if (is.null(tx)) rep(FALSE, length(mid)) else inside(tx), "untranslated exon", ifelse(mid > lo & mid < hi, "intron", out)))
  look <- list(list(own, pen$ACC, pen$ACC), list("untranslated exon", pen$ACC, "white"), list("intron", pen$INT, pen$INT), list(out, pen$INK, pen$INK))
  look <- look[vapply(look, function(q) q[[1L]] %in% kind, TRUE)]
  dot <- function(x, y, q) pen$pts(x, y, 21, 0.95, q[[2L]], q[[3L]], 0.5)
  pen$seg(0, y(1), Q, y(1), pen$INK, 0.4, lty = "22"); pen$seg(0, y(min(max(ref[[1L]], 1 / lim), lim)), Q, y(min(max(ref[[1L]], 1 / lim), lim)), pen$INT, 0.6)
  for (q in look) { j <- kind == q[[1L]] & shown; if (any(j)) dot(mx[j], y(v[j]), q) }
  pen$seg(0, yr - RR, 0, yr); pen$seg(0, yr, Q, yr)
  for (t in list(list(1 / 8, "\u2264 1/8"), list(0.5, "1/2"), list(1, "1"), list(2, "2"), list(8, "\u2265 8"))) { pen$seg(-1, y(t[[1L]]), 0, y(t[[1L]])); pen$txt(t[[2L]], -1.8, y(t[[1L]]), hjust = 1) }
  yk <- yr - RR - 1.9; x <- 0.6
  for (q in look) { dot(x, yk, q); pen$txt(q[[1L]], x + 1.3, yk); x <- x + 1.3 + tl$tw(q[[1L]]) + 3.5 }
  key(x, pen$INT, 0.6, sprintf("%s, %.2f", ref[[2L]], ref[[1L]]), y = yk)
  xt <- -max(10.4, 1.8 + max(vapply(num(tk), tl$tw, 0)) + 1.6)                      # clear of the longest number
  pen$txtv("Tn5 cut sites", xt - 2.6, y0 + TR / 2); pen$txtv(sprintf("per %s bp", num(w)), xt, y0 + TR / 2)
  pen$txtv(cap(samples[2]), xt - 2.6, yr - RR / 2); pen$txtv(sprintf("/ %s", samples[1]), xt, yr - RR / 2)
  if (!is.null(st)) {
    pen$box(px(st[1L]), yr + 0.9, px(st[2L]), yr + 1.4, pen$READ); s <- sprintf(paste0(if (isTRUE(attr(st, "open"))) "\u2265 ", "%.1f kb below %s of %s"), (st[2L] - st[1L]) / 1000, if (half == 0.5) "half" else format(half), samples[1])
    right <- px(st[2L]) + 1 + tl$tw(s) < Q; pen$txt(s, if (right) px(st[2L]) + 1 else px(st[1L]) - 1, yr + 1.7, hjust = if (right) 0 else 1)
  }
  ## the gene: its line, the untranslated exons thin and open, the exons counted over them
  pen$seg(px(lo), yg, px(hi), yg, pen$INT, 1.0); pad <- pmax(0, 0.6 - (b - a)) / 2
  if (!is.null(tx)) for (i in which(tx$end > g0 & tx$start < g1)) pen$box(px(tx$start[i] - 1), yg - 0.4, px(tx$end[i]), yg + 0.4, "white", pen$ACC, lwd = 0.5)
  for (i in seq_len(nrow(e))) pen$box(a[i] - pad[i], yg - 0.8, b[i] + pad[i], yg + 0.8, pen$ACC, pen$ACC, lwd = 0.5)
  pen$txt(if (minus) "3'" else "5'", px(lo) - 1.2, yg, hjust = 1); pen$txt(if (minus) "5'" else "3'", px(hi) + 1.2, yg)
  ## Their names, each under its exon. Names too close are moved apart by isotonic regression, the smallest moves that keep the
  ## distance. Where one would have to move more than 4 mm only some are written, from the left, those with room, the red ones first.
  o <- order(e$start); at <- ((a + b) / 2)[o]; sep <- max(vapply(e$lab, tl$tw, 0)) + 1.2; k <- seq_along(o) * sep
  xl <- pmin(pmax(stats::isoreg(at - k)$yf + k, 1), Q - 1)
  if (any(abs(xl - at) > 4)) {
    take <- e$hit[o]
    if (any(diff(at[take]) < sep)) { red <- which(take); last <- -Inf      # more in red than there is room for: from the left, those with room
      for (i in red) { take[i] <- at[i] - last >= sep; if (take[i]) last <- at[i] } }
    last <- -Inf
    for (i in seq_along(o)) { near <- any(abs(at[take] - at[i]) < sep); if (!take[i] && !near && at[i] - last >= sep) take[i] <- TRUE; if (take[i]) last <- at[i] }
    o <- o[take]; xl <- at[take]
  }
  for (i in seq_along(o)) pen$txt(e$lab[o[i]], xl[i], yg + 2.8, col = if (e$hit[o[i]]) pen$ACC else pen$TXT, hjust = 0.5)
  ya <- yg + 5.0; pen$seg(0, ya, Q, ya); tp <- pretty(c(g0, g1), n = 6); tp <- tp[tp >= g0 & tp <= g1]
  dg <- if (length(tp) > 1L && tp[2L] - tp[1L] < 1000) 1L else 0L
  for (t in tp) { pen$seg(px(t), ya, px(t), ya + 1); pen$txt(formatC(t / 1000, format = "f", digits = dg, big.mark = ","), px(t), ya + 3.2, hjust = 0.5) }
  pen$txt(sprintf("Position on %s (kb%s)", chr, if (is.na(genome)) "" else paste0(", ", genome)), Q / 2, ya + 6.8, hjust = 0.5)
  invisible(NULL)
}

## Every exon and intron as a row: its ratio over that of all introns, with the interval, and its cut sites.
.exonly_part_gene_rows <- function(ft, g, samples) function(pen) {
  tl <- .exonly_tools(pen); num <- .exonly_num; ci <- function(o, l, h) sprintf("%.2f (%.2f\u2013%.2f)", o, l, h)
  rp <- 3.6; W <- 27; n <- nrow(ft); y <- function(k) (k - 0.5) * rp + 5.4; hh <- y(n) + rp / 2 + 0.6
  ax <- .exonly_log_axis(min(ft$lo, 0.7), max(ft$hi, 1.5), ladder = .exonly_ladder_fine(), coarse = .exonly_ladder13(), max_ticks = 6L)
  xx <- function(v) W * (log10(v) - log10(ax$range[1L])) / diff(log10(ax$range)); pair <- sprintf("%s / %s", samples[1], samples[2])
  cc <- sprintf("%s / %s", num(ft$ctrl), num(ft$tg)); all <- sprintf("%s / %s", num(c(g$exon_ctrl, g$intron_ctrl)), num(c(g$exon_tg, g$intron_tg)))
  w1 <- max(vapply(c(cc, all, pair), tl$tw, 0)); c1 <- W + 3 + w1 / 2; c2 <- W + 3 + w1 + 3
  pen$txt("Cut sites", c1, 0.4, hjust = 0.5); pen$txt(pair, c1, 3.4, hjust = 0.5); pen$txt("Relative to introns", c2, 0.4)
  pen$txt(sprintf("(%g%% CI)", g$conf), c2, 3.4)
  pen$seg(0, 4.6, 0, hh); pen$seg(0, hh, W, hh); pen$seg(xx(1), 4.6, xx(1), hh, pen$INK, 0.4, lty = "22")
  for (t in ax$ticks) { pen$seg(xx(t), hh, xx(t), hh + 1); pen$txt(format(t), xx(t), hh + 3.2, hjust = 0.5) }
  pen$txt("Relative to introns", W / 2, hh + 6.8, hjust = 0.5)
  for (i in seq_len(n)) {
    co <- if (ft$cls[i] == "exon") pen$ACC else pen$INT; pen$txt(ft$id[i], -1.8, y(i), col = co, hjust = 1)
    pen$seg(xx(ft$lo[i]), y(i), xx(ft$hi[i]), y(i), co, 0.6); pen$pts(xx(ft$ratio[i]), y(i), 16, 1.5, co)
    pen$txt(cc[i], c1, y(i), hjust = 0.5); pen$txt(ci(ft$ratio[i], ft$lo[i], ft$hi[i]), c2, y(i))
  }
  pen$txt(all[1L], c1, hh + 3.2, hjust = 0.5); pen$txt(if (is.finite(g$odds_ratio) && is.finite(g$hi)) paste0(ci(g$odds_ratio, g$lo, g$hi), ", exons") else "exons", c2, hh + 3.2)
  pen$txt(all[2L], c1, hh + 6.8, hjust = 0.5); pen$txt("introns (reference)", c2, hh + 6.8)
  invisible(NULL)
}

## The same without the numbers, for a gene with too many exons for a row each: 2 mm for a feature. `ax` is the
## axis shared by all strips of the gene.
.exonly_part_gene_strip <- function(ft, ax) function(pen) {
  S <- .exonly_slots(); PH <- 26; n <- nrow(ft); W <- S$mark * n; xc <- (seq_len(n) - 0.5) * S$mark
  ry <- function(v) PH - PH * (log10(v) - log10(ax$range[1L])) / diff(log10(ax$range))
  pen$seg(0, 0, 0, PH); pen$seg(0, PH, W, PH); pen$seg(0, ry(1), W, ry(1), pen$INK, 0.4, lty = "22")
  for (v in ax$ticks) { pen$seg(-1, ry(v), 0, ry(v)); pen$txt(format(v), -1.8, ry(v), hjust = 1) }
  pen$txtv("Relative to introns", -9.4, PH / 2)
  co <- ifelse(ft$cls == "exon", pen$ACC, pen$INT)
  for (i in seq_len(n)) pen$seg(xc[i], ry(ft$lo[i]), xc[i], ry(ft$hi[i]), co[i], 0.5)
  for (k in unique(co)) pen$pts(xc[co == k], ry(ft$ratio[co == k]), 16, 1.1, k)
  j <- which(ft$cls == "exon"); j <- j[(seq_along(j) - 1L) %% 3L == 0L]; for (i in j) { pen$seg(xc[i], PH, xc[i], PH + 1); pen$txt(ft$id[i], xc[i], PH + 3.2, hjust = 0.5) }
  invisible(NULL)
}

## ---- blocks of the page that the screen reports do not have ----------------------------------------

## cols, list(head, x in mm, hjust); cells, a matrix of strings; red, the rows in the exon colour
.exonly_gene_cells <- function(cols, cells, P, x0 = 0, width = P$w - P$left - P$right, red = integer(), foot = NULL, top = TRUE) {
  rh <- 3.5; hb <- 6.2 + rh * nrow(cells)
  list(h = hb + 1.6 + 3.4 * length(foot), draw = function(pen, y) {
    X <- P$left + x0; if (top) pen$seg(X, y, X + width, y, lwd = 0.75)
    for (q in cols) pen$txt(q[[1L]], X + q[[2L]], y + 3.0, pen$FS_TITLE, face = "bold", hjust = q[[3L]])
    pen$seg(X, y + 5.5, X + width, y + 5.5, lwd = 0.35)
    for (i in seq_len(nrow(cells))) for (k in seq_along(cols))
      pen$txt(cells[i, k], X + cols[[k]][[2L]], y + 6.0 + rh * (i - 0.5), pen$FS_TITLE, if (i %in% red) pen$ACC else pen$TXT, hjust = cols[[k]][[3L]])
    pen$seg(X, y + hb + 0.3, X + width, y + hb + 0.3, lwd = 0.75)
    for (i in seq_along(foot)) pen$txt(foot[i], X, y + hb + 2.6 + 3.4 * (i - 1), pen$FS_TEXT)
  })
}

.exonly_gene_beside <- function(fig, caption, table, P) list(h = 3.2 + max(fig$page$height, table$h + 2), draw = function(pen, y) {
  pen$txtx(.exonly_report_line(caption), P$left + 2, y + 1.6, pen$FS_TITLE); .exonly_report_place(pen, fig, P$left, y + 3.2); table$draw(pen, y + 5.2) })

.exonly_gene_title <- function(gene, note, P) list(h = 18, draw = function(pen, y) {
  L <- P$left; R <- P$w - P$right
  pen$txtx(bquote(bold("Gene report: ") * bolditalic(.(gene)) * phantom("(g")), L, y + 3.4, 16)
  pen$txt(sprintf("exonly %s  \u00b7  %s", as.character(utils::packageVersion("exonly")), format(Sys.Date())), R, y + 3.8, pen$FS_TITLE, hjust = 1)
  pen$txt(paste0("Tn5 cut sites of one gene in two samples.  ", note), L, y + 10.2, 7.5); pen$seg(L, y + 14, R, y + 14, pen$INT, 1) })

## what the comparison requires, what the gene has, whether the requirement is met: rows of list(name, has, threshold, met)
.exonly_gene_requirements <- function(rows, P)
  .exonly_gene_cells(list(list("Requirement", 0, 0), list("This gene", 62, 0), list("Threshold", 128, 0), list("Met", 180, 1)),
    do.call(rbind, lapply(rows, function(r) c(r[[1L]], r[[2L]], r[[3L]], if (r[[4L]]) "yes" else "no"))), P,
    red = which(!vapply(rows, function(r) r[[4L]], TRUE)), top = FALSE)

.exonly_gene_foot <- function(notes, P) { b <- .exonly_report_block_notes(notes, P)
  list(h = b$h + 3, draw = function(pen, y) { pen$seg(P$left, y, P$w - P$right, y, pen$INT, 0.6); b$draw(pen, y + 2) }) }

## The block of the data, with a line more for a gene whose single coding exon was replaced by the exons of its
## whole transcript (exonly_features()).
.exonly_gene_data <- function(src, lines, samples, side, gene, whole, P) {
  b <- .exonly_report_block_data(src, lines, samples, side, P); if (!whole) return(b)
  list(h = b$h + 3.4, draw = function(pen, y) { b$draw(pen, y); pen$txtx(bquote(italic(.(gene)) *
    " has a single coding exon: its exons here are those of its whole transcript, untranslated parts included."), P$left, y + b$h + 0.9, pen$FS_TITLE) })
}

.exonly_gene_space <- function(b, mm) { b$h <- b$h + mm; b }

## two blocks as one, which no page break parts: no page holds the notes alone
.exonly_gene_together <- function(a, b) list(h = a$h + b$h, draw = function(pen, y) { a$draw(pen, y); b$draw(pen, y + a$h) })

## ---- the numbers of the gene -------------------------------------------------------------------------

.exonly_gene_transgene <- function(x, gene, features, args) {
  s <- do.call(exonly_screen_transgene, c(list(x, gene = gene), args)); m <- attr(s, "exonly_screen", exact = TRUE)
  r <- as.data.frame(s$result); r <- r[r$gene == gene, ]; g <- as.data.frame(s$genes); g <- g[g$gene == gene, ]
  ft <- as.data.frame(s$features); ft <- ft[ft$gene == gene, ]; fr <- as.data.frame(s$fragments); fr <- fr[fr$gene == gene, ]
  if (is.null(features))
    stop("a count table does not say where on the genome its exons lie: pass features, the table exonly_features() built and x was counted with.", call. = FALSE)
  if (!is.data.frame(features) || !all(c("gene", "id", "seqn", "start", "end") %in% names(features)))
    stop("features must be the table exonly_features() returned.", call. = FALSE)
  p <- as.data.frame(features); p <- p[p$gene == gene, ]; i <- match(ft$id, p$id)
  if (anyNA(i) || any(p$end[i] - p$start[i] + 1 != ft$bp)) stop("features does not have the exons and introns of ", gene, " that x was counted over.", call. = FALSE)
  ft$seqn <- as.character(p$seqn[i]); ft$start <- p$start[i]; ft$end <- p$end[i]
  ex <- ft$cls == "exon"; Ic <- sum(ft$ctrl[!ex]); It <- sum(ft$tg[!ex]); k <- m$k_interval
  ## each exon and each intron over all introns of the gene, 0.5 added to each count; Woolf's interval
  ft$ratio <- ((ft$tg + 0.5) / (ft$ctrl + 0.5)) / ((It + 0.5) / (Ic + 0.5)); se <- sqrt(1 / (ft$tg + 0.5) + 1 / (ft$ctrl + 0.5) + 1 / (It + 0.5) + 1 / (Ic + 0.5))
  ft$lo <- ft$ratio * exp(-k * se); ft$hi <- ft$ratio * exp(k * se)
  o <- as.data.frame(s$joined); o <- o[o$gene != gene, ]; span <- sum(ft$bp[!ex]); four <- c(g$exon_ctrl, g$intron_ctrl, g$exon_tg, g$intron_tg)
  z <- list(enough = all(four >= m$min_cuts), above = is.finite(g$lo) && g$lo > 1, below = is.finite(g$hi) && g$hi < 1, long = span >= m$limit, comparable = m$comparable)
  z$joined <- z$long && !is.na(r$p_background) && r$p_background < m$p_background && r$p_control < m$p_control
  g$conf <- .exonly_report_conf(m)
  list(m = m, r = r, g = g, ft = ft, fr = fr, four = four, span = span, z = z, others = 100 * sum(o$joined_tg) / max(1, sum(o$exonic_tg)), ratio = if (Ic > 0) It / Ic else 1)
}

.exonly_gene_knockout <- function(x, gene, args) {
  s <- do.call(exonly_screen_knockout, c(list(x, gene = gene), args)); m <- attr(s, "exonly_screen", exact = TRUE)
  wm <- attr(x, "exonly_windows", exact = TRUE); trk <- attr(x, "exonly_track", exact = TRUE)
  w <- as.data.frame(s$windows); w <- w[w$gene == gene, ]; w$lab <- .exonly_ko_exon(w$id, w$exon_number, m)
  w <- w[order(as.integer(sub("^E", "", w$lab))), ]; n <- nrow(w); d <- w$ref_tg / w$ref_ctrl; alpha <- m$tail / n
  ## step 1 for this gene: its formula, with the tail divided by the windows of the gene
  limit <- function(tg) { q <- stats::qbeta(1 - alpha, tg + 1, pmax(w$ctrl, 1e-9)); q / (1 - q) / d }
  w$gene_upper <- limit(w$tg); w$gene_p <- pmin(1, n * stats::pbinom(w$tg, w$tg + w$ctrl, m$half * d / (1 + m$half * d))); w$able <- limit(rep(0, n)) < m$half
  ci <- .exonly_ko_interval(w$ctrl, w$tg, w$ref_ctrl, w$ref_tg, m$conf); w$lo <- ci$lo; w$hi <- ci$hi
  ## step 2 for every window of the gene, as the screen does it for a candidate's
  w$expected <- w$bp * w$bg_tg; w$empty <- stats::qgamma(1 - m$tail, w$tg + 1) / w$expected < m$half; nc <- pmin(wm$cells_ctrl, wm$cells_tg)
  st <- lapply(seq_len(n), function(i) { k <- w$seqn[i]
    .exonly_ko_stretch(trk$control[[k]], trk$test[[k]], trk$bin, w$start[i], w$end[i], wm$flank, wm$grid, nc[[k]], w$bg_ctrl[i], w$bg_tg[i], m$bin, m$min_cuts, m$half, m$reach) })
  w$region_from <- vapply(st, function(q) q$from, 1L); w$region_to <- vapply(st, function(q) q$to, 1L); w$region_bp <- vapply(st, function(q) q$bp, 1L)
  w$low <- w$gene_upper < m$half; w$gone <- w$low & (w$empty %in% TRUE | w$region_bp >= m$long)
  b <- which.min(w$gene_upper); if (!length(b)) b <- 1L
  q <- w[b, ]; left <- 100 * (q$tg / q$ref_tg) / (q$ctrl / q$ref_ctrl)
  z <- list(low = w$lab[w$low], gone = w$lab[w$gone], lowest = q$lab, left = left, none = q$tg == 0, empty = q$empty %in% TRUE, background = q$expected > 0, near_kb = wm$near / 1000, region_kb = q$region_bp / 1000, able = any(w$able), half = m$half)
  list(m = m, w = w, q = q, b = b, z = z, screen = as.data.frame(s$result)[s$result$gene == gene, ], expected = q$ctrl * q$ref_tg / q$ref_ctrl)
}

#' The cut sites of one gene, on a page
#'
#' A report on a gene you name: its Tn5 cut sites in the control and in the test sample, along the gene and
#' exon by exon, with what they are consistent with. The screens ([exonly_screen_report()]) ask which gene of
#' the genome is modified and call it; this describes the cut sites of one gene and does not call.
#'
#' @param x The counts of the pair, for the whole genome: what [exonly_counts()] returned with
#'   `exon_pairs = TRUE` for the transgene side, or what [exonly_windows()] returned for the knockout side.
#'   Which of the two it is decides which report is made. A report on another gene needs no new count.
#' @param gene The gene.
#' @param control,test The fragment files the counts were made from, as handles from [exonly_fragments()], or
#'   a list of them for a sample of several libraries: the region of the gene is read from them again. `NULL`
#'   opens the files recorded in `x`, which is possible where all barcodes were counted. Where a set of
#'   barcodes was chosen, pass the same handles as to the counting function.
#' @param features The feature table `x` was counted with ([exonly_features()]). Needed for the transgene side,
#'   whose count table does not hold positions; the knockout side takes only the strand and the transcript
#'   from it, if it is given.
#' @param annotation The annotation the features were built from ([exonly_annotation()], or what that takes).
#'   With it the untranslated exons of the transcript are drawn and told apart; without it the page shows the
#'   exons that were counted.
#' @param dir Where to write the report. The folder is created if it does not exist, and files of the same
#'   names are overwritten. `NULL` (the default) writes nothing and only returns the pages.
#' @param prefix Put before the file name, `gene_report_<gene>`. The reports of the two sides have the same
#'   name: give one of them a prefix when both go into one folder.
#' @param samples What the control and the test sample are called, as `c(control, test)`.
#' @param note One line under the title. `NULL` names the libraries.
#' @param source,font,palette,res,pdf,png,quiet As in [exonly_screen_report()].
#' @param ... Settings of the screen the numbers are taken with, passed to [exonly_screen_transgene()] or
#'   [exonly_screen_knockout()], for example `max_excess` or `long`.
#' @return Invisibly, a list of `exonly_figure` pages; one for most genes, more for a gene with many exons.
#'   `attr(, "files")` has the paths written, and `attr(, "gene")` the content: `gene`, `side`, `heading`,
#'   `interpretation`, `exons` (the numbers of every exon, and intron on the transgene side), `profile` (the
#'   cut sites in each bin) and `requirements`.
#' @details **The page.** A box with what the cut sites show, one sentence of interpretation and four numbers.
#'   Then four sections: *Data*, the libraries; *Cut-site profile*, both samples along the gene and their
#'   ratio in each bin; *Cut sites by exon*, each exon with its interval, and on the transgene side the
#'   exon-joining fragments; *Testability*, what the comparison requires and what this gene has.
#'
#'   **The interpretation is not a call.** It follows from the limits of the screens, applied to this gene
#'   alone. Transgene side: the interval of the odds ratio above 1, and both tests on the exon-joining
#'   fragments, whatever the rank of the gene. Knockout side: an exon significantly below half of the control,
#'   corrected for the exons of the gene and not for those of the genome, and whether its window is below the
#'   background or the depleted region is `long`. That is right for a gene named before the data were looked
#'   at. For a gene picked from the results of a screen, the verdict of the screen applies.
#'
#'   **Nothing is scaled to depth.** The profile shows raw cut sites and their raw ratio. The blue line is what
#'   an exon is compared with: all introns of the gene, or on the knockout side the rest of the gene or, where
#'   that has too few cut sites, the DNA beside it. A difference in depth moves the dots and the line together.
#'   A bin with fewer than 5 cut sites in both samples together has no dot.
#'
#'   The region is read from the files again and must hold the cut sites `x` has; if it does not, the report is
#'   refused.
#' @seealso [exonly_screen_report()]; [exonly_counts()], [exonly_windows()], [exonly_features()].
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' control <- exonly_fragments(ex$control, name = "WT"); test <- exonly_fragments(ex$knockout, name = "KO")
#' w <- exonly_windows(control, test, ft)
#' p <- exonly_gene_report(w, ex$deleted, control, test, res = 100)             # dir = <folder> writes the PDF
#' attr(p, "gene")[c("heading", "interpretation")]
#' @export
exonly_gene_report <- function(x, gene, control = NULL, test = NULL, features = NULL, annotation = NULL, dir = NULL, prefix = "",
                               samples = NULL, note = NULL, source = NULL,
                               font = c("Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "sans"),
                               palette = "v2", res = 600, pdf = TRUE, png = FALSE, quiet = FALSE, ...) {
  if (!is.data.frame(x)) stop("x must be what exonly_counts(exon_pairs = TRUE) or exonly_windows() returned; got ", class(x)[1L], ".", call. = FALSE)
  ko <- !is.null(attr(x, "exonly_windows", exact = TRUE))
  if (!is.character(gene) || length(gene) != 1L || is.na(gene) || !gene %in% x$gene) stop(.exonly_no_gene(gene, "x"), call. = FALSE)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || basename(paste0(prefix, "x")) != paste0(prefix, "x"))
    stop("prefix must be one string with no directory in it; the directory is `dir`.", call. = FALSE)
  if (!is.null(note) && (!is.character(note) || length(note) != 1L || is.na(note))) stop("note must be one line of text, or NULL.", call. = FALSE)
  .exonly_flag(pdf, "pdf"); .exonly_flag(png, "png"); .exonly_flag(quiet, "quiet")
  if (!is.null(dir) && (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir))) stop("dir must be one directory path, or NULL to write nothing.", call. = FALSE)
  if (!is.null(dir) && !pdf && !png) stop("nothing to write: pdf and png are both FALSE.", call. = FALSE)
  if (is.null(samples)) samples <- c("control", if (ko) "knockout" else "transgenic")
  if (!is.character(samples) || length(samples) != 2L || anyNA(samples) || any(!nzchar(samples))) stop("samples must be two names, c(control, test).", call. = FALSE)
  source <- .exonly_report_source_arg(source); args <- list(...)
  if (length(bad <- intersect(names(args), c("gene", "truth", "top", "exon_pairs", "counts", "windows")))) stop(bad[1L], " is not a setting of this report.", call. = FALSE)

  ## ---- the numbers, and the region read again ---------------------------------------------------------
  D <- if (ko) .exonly_gene_knockout(x, gene, args) else .exonly_gene_transgene(x, gene, features, args)
  m <- D$m; src <- m$source; ctrl <- .exonly_gene_handles(control, src$control, "control"); tst <- .exonly_gene_handles(test, src$test, "test")
  e <- if (ko) data.frame(seqn = D$w$seqn, start = D$w$start, end = D$w$end, lab = D$w$lab, hit = D$w$low)
       else { i <- D$ft$cls == "exon"; data.frame(seqn = D$ft$seqn[i], start = D$ft$start[i], end = D$ft$end[i], lab = D$ft$id[i], hit = FALSE) }
  B <- .exonly_gene_profile(ctrl, tst, e$seqn[1L], e$start, e$end)
  if (ko) .exonly_gene_same(B$sites, D$w$win_start, D$w$win_end, D$w$ctrl, D$w$tg, gene) else .exonly_gene_same(B$sites, D$ft$start, D$ft$end, D$ft$ctrl, D$ft$tg, gene)
  gt <- attr(if (is.null(features)) x else features, "exonly_genes", exact = TRUE)
  if (!is.null(annotation)) {
    if (!inherits(annotation, "exonly_annotation")) annotation <- exonly_annotation(annotation)
    if (is.null(gt) || !gene %in% gt$gene) gt <- attr(suppressWarnings(exonly_features(annotation, genes = gene)), "exonly_genes", exact = TRUE)
  }
  gt <- if (is.null(gt)) NULL else { gt <- as.data.frame(gt); gt[gt$gene %in% gene, ] }      # a data frame: inside `[` of a data.table `gene` is the column
  whole <- !is.null(gt) && nrow(gt) == 1L && identical(gt$rule, "transcript exons (fallback)")
  tx <- if (is.null(annotation) || is.null(gt) || nrow(gt) != 1L || !isTRUE(annotation$exons)) NULL else {
    b <- as.data.frame(.exonly_blocks_ok(annotation$blocks("exon", tx_ids = gt$tx_id))); b <- b[b$tx_id == gt$tx_id, ]; if (nrow(b)) b[order(b$start), c("start", "end")] else NULL }
  ## the strand as the annotation has it; without one it is minus when the numbers of the exons fall from left to right
  minus <- if (!is.null(gt) && nrow(gt) == 1L && gt$strand %in% c("+", "-")) gt$strand == "-" else {
    k <- as.integer(sub("^E", "", e$lab))[order(e$start)]; k[1L] > k[length(k)] }
  genome <- src$annotation$genome; if (is.null(genome)) genome <- NA_character_; chr <- paste0("chr", sub("^chr", "", e$seqn[1L]))

  P <- .exonly_report_page(); family <- exonly_font(font); num <- .exonly_num; it <- function(s) bquote(italic(.(gene)) * .(s))
  fit <- function(body) .exonly_fit(body, family, res, palette); half <- if (ko) m$half else 0.5; HALF <- if (half == 0.5) "half" else format(half)
  if (is.null(note)) { nm <- function(h) { s <- paste(vapply(h, function(l) l$name, ""), collapse = " + "); if (length(h) > 1L && nchar(s) > 40L) paste(length(h), "libraries") else .exonly_report_fit(s, 40L, "start") }
    note <- sprintf("Control: %s.  Test: %s.", nm(ctrl), nm(tst)) }

  if (!ko) {
    r <- D$r; g <- D$g; ft <- D$ft; z <- D$z; ex <- ft$cls == "exon"; up <- sum(ft$lo[ex] > 1); txt <- .exonly_gene_words_transgene(z)
    prof <- fit(.exonly_part_profile(B$bins, B$width, e, tx, whole, minus, chr, genome, list(D$ratio, "all introns"), NULL, NULL, samples, half))
    fact <- if (!z$long) sprintf("Exon-joining fragments not assessed: total intron length is %s bp, and %g%% of fragments are up to %s bp long.", num(D$span), 100 * m$length_quantile, num(m$limit)) else
      sprintf("Exon-joining fragments: %s of %s exonic fragments in %s, %s of %s in %s, %.2f%% in all other genes.", num(r$joined_tg), num(r$exonic_tg), samples[2], num(r$joined_ctrl), num(r$exonic_ctrl), samples[1], D$others)
    share <- function(k, n) if (n > 0) sprintf("%.1f%%", 100 * k / n) else "\u2013"
    tiles <- list(list(if (is.finite(g$odds_ratio)) sprintf("%.2f", g$odds_ratio) else "\u2013", "cut-site odds ratio",
                       if (is.finite(g$odds_ratio) && is.finite(g$hi)) sprintf("exons to introns; %g%% CI %.2f\u2013%.2f", g$conf, g$lo, g$hi) else "exons to introns"),
      list(if (z$long) share(r$joined_tg, r$exonic_tg) else "\u2013", "exon-joining fragments", if (z$long) sprintf("%s in %s", share(r$joined_ctrl, r$exonic_ctrl), samples[1]) else "not assessed"),
      list(sprintf("%d of %d", up, sum(ex)), "exons increased", sprintf("relative to introns; %g%% CI above 1", g$conf)),
      list(if (is.na(r$rank)) "\u2013" else num(r$rank), "rank by z-score", sprintf("of %s testable genes", num(m$n_powered))))
    need <- list(list("Cut sites, exons / introns", sprintf("%s / %s in %s, %s / %s in %s", num(D$four[1]), num(D$four[2]), samples[1], num(D$four[3]), num(D$four[4]), samples[2]), sprintf("each \u2265 %s", num(m$min_cuts)), z$enough),
      list("Total intron length", sprintf("%s bp", num(D$span)), sprintf("\u2265 %s bp", num(m$limit)), z$long),
      list("Excess scatter between the samples, A", formatC(m$A, format = "f", digits = 3), sprintf("\u2264 %s", format(m$max_excess)), m$comparable))
    notes <- list(list("Interpretation", "Descriptive; it is not a call of the genome-wide screen. Independent confirmation, for example by PCR, is required."),
      list("Exon-joining", sprintf("Fragment with its two ends in different exons, separated by at least %s bp of intron.", num(m$limit))),
      list("Limitations", "A transgene cannot be distinguished from a natural intronless copy. cDNA of another species is not detected."))
    ## a row for each exon and intron up to 40 of them, beyond that a strip; its numbers are in the returned table
    if (nrow(ft) <= 40L) { figs <- list(fit(.exonly_part_gene_rows(ft, g, samples))); caps <- list(it(": exons (E) and introns (I)")) }
    else {
      ax <- .exonly_log_axis(min(ft$lo, 0.7), max(ft$hi, 1.5), ladder = .exonly_ladder_fine(), coarse = .exonly_ladder13(), max_ticks = 6L)
      part <- split(seq_len(nrow(ft)), (seq_len(nrow(ft)) - 1L) %/% 78L); figs <- lapply(unname(part), function(i) fit(.exonly_part_gene_strip(ft[i, ], ax)))
      caps <- lapply(seq_along(part), function(i) if (i == 1L) it(sprintf(": %d exons (red) and %d introns (blue)", sum(ex), sum(!ex))) else it(", continued"))
    }
    if (z$long) {                                                         # not assessed: no figure
      figs <- c(figs, list(fit(.exonly_part_joined(gene, ft, D$fr, unlist(r[c("joined_ctrl", "exonic_ctrl", "joined_tg", "exonic_tg")]), m$limit, samples))))
      caps <- c(caps, list(it(if (r$joined_ctrl + r$joined_tg > 0) ": exon-joining fragments" else ": no exon-joining fragments")))
    }
    byexon <- .exonly_report_rows(NULL, figs, caps, P); title3 <- "Cut sites by exon and intron"
    exons <- data.table::as.data.table(ft[, c("gene", "id", "cls", "seqn", "start", "end", "bp", "ctrl", "tg", "ratio", "lo", "hi")])
  } else {
    w <- D$w; q <- D$q; z <- D$z; txt <- .exonly_gene_words_knockout(z, samples); n <- nrow(w); near <- identical(q$reference, "nearby"); refname <- if (near) "nearby DNA" else "the rest of the gene"
    ## the region is followed up to `reach` bp from the window; one that ends there may go on
    mark <- if (length(z$low) && q$region_bp > 0) structure(c(q$region_from, q$region_to), open = q$region_from <= (q$start - m$flank - m$reach) %/% m$bin * m$bin ||
                                                              q$region_to > (q$end + m$flank + m$reach) %/% m$bin * m$bin) else NULL
    name <- .exonly_gene_exons(q$lab); win <- sprintf("%s (\u00b1 %s bp)", name, num(m$flank))
    prof <- fit(.exonly_part_profile(B$bins, B$width, e, tx, whole, minus, chr, genome, list(q$ref_tg / q$ref_ctrl, if (near) "nearby DNA" else "rest of the gene"), q$bg_tg * B$width, mark, samples, half))
    fact <- sprintf("%s %s cut sites in %s, %s in %s; %s expected from %s.", if (length(z$low)) paste0(.exonly_report_cap(win), ":") else paste0("Lowest: ", win, ","), num(q$ctrl), samples[1], num(q$tg), samples[2], num(round(D$expected)), refname)
    tiles <- list(list(if (is.finite(z$left)) .exonly_gene_pct(z$left) else "\u2013", sprintf("cut sites remaining, %s", name), if (is.finite(q$hi)) sprintf("%g%% CI %.0f\u2013%.0f%%", 100 * m$conf, 100 * q$lo, 100 * q$hi) else "not assessed"),
      list(sprintf("%d of %d", sum(w$low), n), sprintf("exons below %s of %s", HALF, samples[1]), sprintf("exon \u00b1 %s bp; adjusted P < %s", num(m$flank), format(m$tail))),
      list(sprintf("%s / %s", num(q$tg), num(round(q$expected))), "observed / background", sprintf("cut sites at %s in %s", name, samples[2])),
      list(if (is.null(mark)) "\u2013" else sprintf(if (attr(mark, "open")) "\u2265 %.1f kb" else "%.1f kb", q$region_bp / 1000), sprintf("region below %s of %s", HALF, samples[1]), if (is.null(mark)) "none" else sprintf("%s\u2013%s, \u00b1 %s bp", num(q$region_from + 1), num(q$region_to), num(m$bin))))
    need <- list(list("Exons with sufficient cut sites", sprintf("%d of %d (%s\u2013%s cut sites in %s)", sum(w$able), n, num(min(w$ctrl)), num(max(w$ctrl)), samples[1]), "\u2265 1 exon", z$able),
      list(if (near) "Reference cut sites, nearby DNA" else "Reference cut sites, rest of the gene", sprintf("%s in %s, %s in %s", num(q$ref_ctrl), samples[1], num(q$ref_tg), samples[2]), sprintf("each \u2265 %s", num(m$min_rest)), TRUE))
    notes <- list(list("Interpretation", "Descriptive; it is not a call of the genome-wide screen. Independent confirmation, for example by PCR, is required."),
      list("Not detected", "Point mutations, frameshifts, deletions outside the coding exons, and deletions in half of the cells or fewer."),
      list("Limitations", "A deletion cannot be distinguished from loss of accessibility over a region of several kilobases."))
    ## at most eleven exons, those round the lowest one, in the figure and in the table beside it
    i <- max(1L, min(D$b - 5L, n - 10L)); i <- i:min(n, i + 10L); v <- w[i, ]
    left <- fit(.exonly_part_ko_exons(gene, w, q$id, m, samples, marked = length(z$low) > 0L, keep = i)); x0 <- max(56, left$page$width + 1); s <- (180 - x0) / 124
    tab <- .exonly_gene_cells(list(list("Exon", 0, 0), list(sprintf("Position on %s", chr), 14 * s, 0), list(sprintf("Cut-site odds ratio (%g%% CI)", 100 * m$conf), 48 * s, 0), list("Adjusted P", 97 * s, 1), list("Obs. / background", 180 - x0, 1)),
      cbind(v$lab, sprintf("%s\u2013%s", num(v$start), num(v$end)), ifelse(is.finite(v$hi), sprintf("%.2f (%.2f\u2013%.2f)", v$odds_ratio, v$lo, v$hi), "\u2013"), vapply(v$gene_p, .exonly_report_p, ""), sprintf("%s / %s", num(v$tg), num(round(v$expected)))),
      P, x0 = x0, width = 180 - x0, red = which(v$low), foot = c(if (length(i) < n) sprintf("%d of %d exons shown: the lowest and those next to it.", length(i), n),
        sprintf("Adjusted P: one-sided test of an odds ratio below %s, multiplied by the number of exons (%d).", format(m$half), n),
        sprintf("Background: median cut sites of the %s-bp bins within %s kb, scaled to the length of the window (exon \u00b1 %s bp).", num(m$background_bin), num(m$near / 1000), num(m$flank))))
    byexon <- list(.exonly_gene_beside(left, it(": exons"), tab, P)); title3 <- "Cut sites by exon"
    exons <- data.table::as.data.table(w[, c("gene", "id", "lab", "seqn", "start", "end", "ctrl", "tg", "reference", "ref_ctrl", "ref_tg", "odds_ratio", "lo", "hi", "gene_upper", "gene_p", "able", "expected", "empty", "region_from", "region_to", "region_bp", "low", "gone")])
  }

  ## ---- the pages --------------------------------------------------------------------------------------
  box <- list(head = .exonly_report_line(bquote(bolditalic(.(gene)) * bold(.(txt$head)))), called = FALSE,
              lines = list(.exonly_report_line(fact), .exonly_report_line(bquote(bold("Interpretation: ") * .(txt$read)))))
  byexon[[1L]] <- .exonly_report_section(3, title3, byexon[[1L]], P); byexon[[length(byexon)]] <- .exonly_gene_space(byexon[[length(byexon)]], 1)
  blocks <- c(list(.exonly_gene_title(gene, note, P), .exonly_report_block_result(box, tiles, P),
                   .exonly_report_section(1, "Data", .exonly_gene_data(src, source, samples, if (ko) "knockout" else "transgene", gene, whole, P), P),
                   .exonly_report_section(2, "Cut-site profile", list(h = prof$page$height, draw = function(pen, y) .exonly_report_place(pen, prof, P$left, y)), P)),
              byexon, list(.exonly_gene_together(.exonly_gene_space(.exonly_report_section(4, "Testability", .exonly_gene_requirements(need, P), P), 3), .exonly_gene_foot(notes, P))))
  out <- .exonly_report_finish(blocks, P, sprintf("Gene report: %s", gene), family, palette, res, dir,
                               paste0(prefix, "gene_report_", gsub("[^A-Za-z0-9_.-]", "_", gene)), pdf, png, quiet)
  attr(out, "gene") <- list(gene = gene, side = if (ko) "knockout" else "transgene", heading = paste0(gene, txt$head), interpretation = txt$read, exons = exons, profile = B$bins,
    requirements = data.table::data.table(requirement = vapply(need, function(r) r[[1L]], ""), gene = vapply(need, function(r) r[[2L]], ""), threshold = vapply(need, function(r) r[[3L]], ""), met = vapply(need, function(r) r[[4L]], TRUE)))
  invisible(out)
}
