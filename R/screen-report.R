## =================================================================================================
## screen-report.R: the report of a screen, for the transgene and for the knockout screen.
##
## It only reads: verdict, numbers and table are those of the screen object, and the figures are those of
## exonly_screen_figures(), placed at their own size.
##
## The first page is the summary: the result in a frame, then the sections Data, Method, Candidates, and
## Definitions and limitations. The fifth section, Evidence, holds the figures and begins a new page. Both
## screens have the same sections in the same order, built by the same functions. A block that does not fit
## goes to the next page. No text is wrapped by measuring it, so the same screen gives the same page on
## every device.
## =================================================================================================

.exonly_report_page <- function()
  list(w = 210, h = 297, left = 15, right = 15, top = 13, bottom = 11, gap = 3)

## a number with its thousands marked, never as 1e+05
.exonly_num <- function(v) format(v, big.mark = ",", trim = TRUE, scientific = FALSE)

## a P value as the table prints it
.exonly_report_p <- function(p) {
  if (is.na(p)) return("\u2013")
  if (p < 1e-300) return("< 1e-300")
  if (p < 0.001) return(formatC(p, format = "e", digits = 1))
  format(signif(p, 2), scientific = FALSE, drop0trailing = TRUE)
}

## the level of the interval, in per cent, as it is written: 95 for the constant 1.96
.exonly_report_conf <- function(m) round(100 * .exonly_conf_of_k(m$k_interval), 1)

## A line with a gene in italics is plotmath, and plotmath is placed by the ink of its own letters: a line
## with a "p" in it would stand higher than one without. The same invisible tall and deep letters at the end
## of every such line keep them on one baseline.
.exonly_report_line <- function(e) bquote(.(e) * phantom("(g"))

## The result in words: a headline and the lines under it, as plotmath so that a gene is italic. ASCII only:
## in a C locale, as Rscript has under cron and in a container, plotmath prints an escaped dash as "<U+2013>".
.exonly_report_result <- function(x, m, samples) {
  r <- x$result; i <- which(r$verdict == "TRANSGENE")
  num <- .exonly_num
  pct <- function(k, n) if (k > 0) sprintf(" (%.1f%%)", 100 * k / n) else ""
  conf <- .exonly_report_conf(m)
  lines <- list()
  if (length(i)) {
    hg <- .exonly_report_head_genes(r$gene[i])
    head <- if (is.list(hg)) bquote(bold("Transgene detected: ") * bolditalic(.(hg$shown)) * bold(.(sprintf(" and %d more", hg$more))))
            else bquote(bold("Transgene detected: ") * bolditalic(.(hg)))
    for (k in i) {
      a <- sprintf(": odds ratio %.2f (%g%% CI %.2f to %.2f), rank %d by z-score.", r$odds_ratio[k], conf, r$lo[k], r$hi[k], r$rank[k])
      b <- sprintf("Exon-joining fragments: %s of %s%s in %s, %s of %s%s in %s.",
                   num(r$joined_tg[k]), num(r$exonic_tg[k]), pct(r$joined_tg[k], r$exonic_tg[k]), samples[2],
                   num(r$joined_ctrl[k]), num(r$exonic_ctrl[k]), pct(r$joined_ctrl[k], r$exonic_ctrl[k]), samples[1])
      one <- nchar(paste0(r$gene[k], a, b)) < 150L                                  # what one line of the box holds
      lines[[length(lines) + 1L]] <- bquote(italic(.(r$gene[k])) * .(if (one) paste(a, b) else a))
      if (!one) lines[[length(lines) + 1L]] <- b
    }
    if (!m$comparable)
      lines[[length(lines) + 1L]] <- sprintf(
        "Excess scatter A = %.3f exceeds the threshold of %s: genes that were not called are inconclusive.",
        m$A, format(m$max_excess))
  } else if (m$comparable) {
    head <- quote(bold("No transgene detected"))
    lines[[1L]] <- sprintf("None of the %d candidates is enriched in exon-joining fragments relative to both", m$top)
    lines[[2L]] <- sprintf("the other genes of the %s sample and the same gene in %s.", samples[2], samples[1])
  } else {
    head <- quote(bold("No conclusion"))
    lines[[1L]] <- sprintf(paste("No gene was called. Excess scatter between the two samples (A = %.3f) exceeds the threshold of %s,",
                                 "which reduces sensitivity:"), m$A, format(m$max_excess))
    lines[[2L]] <- "a transgene may not be detected. A better matched control is recommended."
  }
  if (!is.null(m$gene)) {
    k <- which(r$gene == m$gene)[1L]
    lines[[length(lines) + 1L]] <- bquote(italic(.(r$gene[k])) * .(sprintf(
      " (gene of interest): %s: %s.", .exonly_tg_asked(r$rank[k], m), r$verdict[k])))
    lines[[length(lines) + 1L]] <- bquote("Exon-joining fragments of " * italic(.(r$gene[k])) * .(sprintf(
      ": %s of %s in %s, %s of %s in %s.", num(r$joined_tg[k]), num(r$exonic_tg[k]), samples[2],
      num(r$joined_ctrl[k]), num(r$exonic_ctrl[k]), samples[1])))
  }
  list(head = .exonly_report_line(head), lines = lapply(lines, .exonly_report_line), called = length(i) > 0L)
}

## "Definitions and limitations": the terms a reader meets, each as list(term, lines). The lines are broken by
## hand, so that nothing has to be measured, and none is stronger than the test behind it. What the two
## steps do is in the drawing of the method and is not repeated.
.exonly_report_notes <- function(m) list(
  list("z-score", c(
    "log(odds ratio) / (A + B \u00d7 counting error): the odds ratio of a gene relative to the variation between the two samples.",
    sprintf("The %d genes with the highest z-scores are tested in step 2; a z-score alone does not define a call.", m$top))),
  list("Exon-joining", c(
    sprintf("Fragment with its two ends in different exons, separated by at least %s bp of intron. Such fragments are rare in", .exonly_num(m$limit)),
    "genomic DNA and are expected from a copy of the gene without introns.")),
  list("Excess scatter A", c(
    sprintf("Variation between the two samples beyond counting error. Above %s, a gene that was not called is inconclusive;", format(m$max_excess)),
    "calls do not depend on A.")),
  list("Not detected", c(
    "Applies to cDNA of the same species as the genome, present in the cells as DNA, and to genes with a total intron length",
    sprintf("of at least %s bp.", .exonly_num(m$limit)))),
  list("Limitations", "A transgene cannot be distinguished from a natural intronless copy that is present only in the test sample."))

## ---- the blocks both reports are made of -------------------------------------------------------------
## Each returns list(h, draw): its height in mm, and a function that draws it with its top at y.

.exonly_report_cap <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))

.exonly_report_block_title <- function(title, note, samples, P) list(h = 18, draw = function(pen, y) {
  L <- P$left; R <- P$w - P$right
  pen$txt(title, L, y + 3.4, 16, face = "bold")
  pen$txt(sprintf("exonly %s  \u00b7  %s", as.character(utils::packageVersion("exonly")), format(Sys.Date())),
          R, y + 3.8, pen$FS_TITLE, hjust = 1)
  pen$txt(if (is.null(note)) sprintf("Control sample: %s.  Test sample: %s.", samples[1], samples[2]) else note,
          L, y + 10.2, 7.5)
  pen$seg(L, y + 14, R, y + 14, pen$INT, 1)
})

## A list of names set on as many lines as it needs: `lead` begins the first line, and a line holds at most
## `width` characters. That many, at 7.5 pt, fit the 172 mm inside the result box.
.exonly_report_list_lines <- function(lead, items, width = 145L) {
  out <- character(); cur <- lead
  for (k in seq_along(items)) {
    it <- paste0(items[k], if (k < length(items)) "," else ".")
    if (nchar(cur) + 1L + nchar(it) > width && nchar(cur) > 0L && !identical(cur, lead)) { out <- c(out, cur); cur <- it }
    else cur <- if (nzchar(cur)) paste(cur, it) else it
  }
  c(out, cur)
}

## The genes named in the heading of the result box: all of them while they fit its one line of 14 pt
## (about 45 characters), otherwise the first ones and how many more.
.exonly_report_head_genes <- function(genes, width = 45L) {
  n <- length(genes); keep <- which(cumsum(nchar(genes) + 2L) - 2L <= width)
  if (length(keep) == n) return(paste(genes, collapse = ", "))
  k <- max(1L, length(keep[cumsum(nchar(genes) + 2L)[keep] - 2L <= width - 12L]))
  list(shown = paste(genes[seq_len(k)], collapse = ", "), more = n - k)
}

.exonly_report_block_result <- function(res_txt, tiles, P) {
## The result box: the verdict in the largest type of the page, the evidence for each gene called, and under
## a thin rule four numbers about the pair. Tinted when a gene is called.
  n_l <- length(res_txt$lines); top <- 12.4 + 3.6 * n_l + 2.2; hb <- top + 15.4
  list(h = hb + 3.0, draw = function(pen, y) {
    L <- P$left; R <- P$w - P$right
    pen$box(L, y, R, y + hb, if (res_txt$called) pen$ACCL else "white", pen$INK, r = 1.5, lwd = 0.5)
    pen$txtx(res_txt$head, L + 4, y + 6.2, 14)
    for (k in seq_len(n_l)) pen$txtx(res_txt$lines[[k]], L + 4, y + 8.8 + 3.6 * k, 7.5)
    pen$seg(L + 4, y + top, R - 4, y + top, lwd = 0.35)
    w <- (R - L - 8) / length(tiles)
    for (k in seq_along(tiles)) {
      x0 <- L + 4 + (k - 1) * w
      pen$txt(tiles[[k]][[1]], x0, y + top + 4.4, 11, face = "bold")
      pen$txt(tiles[[k]][[2]], x0, y + top + 8.9, pen$FS_TITLE, face = "bold")
      pen$txt(tiles[[k]][[3]], x0, y + top + 12.2, pen$FS_TEXT)
    }
  })
}

## A numbered section: its number, its title and a rule in the intron blue, and under them the block it heads.
## Heading and block are one block, so a page never ends between them. `sub` is one line under the rule.
.exonly_report_section <- function(n, title, block, P, sub = NULL) {
  force(block); top <- 10.2 + if (is.null(sub)) 0 else 3.8
  list(h = top + block$h, draw = function(pen, y) {
    L <- P$left; R <- P$w - P$right
    pen$txt(as.character(n), L, y + 4.3, 11, pen$INT, "bold")
    pen$txt(title, L + 4.8, y + 4.3, 11, pen$INT, "bold")
    pen$seg(L, y + 8.0, R, y + 8.0, pen$INT, 0.6)
    if (!is.null(sub)) pen$txt(sub, L, y + 11.6, pen$FS_TITLE)
    block$draw(pen, y + top)
  })
}

## A text cut to n characters, so that it fits its column. `keep` says which end stays; for a path that is
## the end, which names the file.
.exonly_report_fit <- function(s, n, keep = c("end", "start")) {
  keep <- match.arg(keep)
  if (is.na(s) || !nzchar(s)) return("\u2013")
  if (nchar(s) <= n) return(s)
  if (keep == "end") paste0("...", substring(s, nchar(s) - n + 4L)) else paste0(substring(s, 1L, n - 3L), "...")
}

## Where the data came from: a row for each library as the counting recorded it (origin and accession as given
## to exonly_fragments()), then the annotation. `lines` is the caller's own account and replaces both. What
## was not recorded is said to be so.
.exonly_report_block_data <- function(src, lines, samples, kind, P) {
  num <- .exonly_num
  origin <- function(o) if (is.na(o)) "not stated" else if (o == "own") "own data" else "public"
  rows <- list(); tail <- character()
  if (!is.null(lines)) tail <- lines
  else {
    for (side in seq_len(2L)) {
      libs <- src[[c("control", "test")[side]]]
      for (j in seq_along(libs)) rows[[length(rows) + 1L]] <- c(
        if (j == 1L) .exonly_report_cap(samples[side]) else "", .exonly_report_fit(libs[[j]]$name, 16L, "start"),
        origin(libs[[j]]$origin), .exonly_report_fit(libs[[j]]$accession, 22L, "start"),
        .exonly_report_fit(libs[[j]]$path, 40L),
        if (is.na(libs[[j]]$cut_sites)) "\u2013" else num(libs[[j]]$cut_sites),
        if (is.na(libs[[j]]$barcodes)) "all" else num(libs[[j]]$barcodes))
    }
    if (!is.null(src$table)) tail <- c(tail, paste0("Count table: ", .exonly_report_fit(src$table, 140L)))
    if (!length(rows))
      tail <- c(tail, sprintf("Libraries not recorded: the counts were read from a table without the attributes added by %s.",
                              if (identical(kind, "knockout")) "exonly_windows()" else "exonly_counts()"))
    an <- src$annotation
    if (!is.null(an) && !is.na(an$source))
      tail <- c(tail, sprintf("Annotation: %s. %s", paste(c(an$source, if (!is.na(an$genome)) an$genome,
                                                             if (!is.na(an$release)) paste("release", an$release)), collapse = ", "),
                              if (identical(an$rule, "transcript")) "Exons are the exons of one transcript per gene."
                              else "Exons are the coding blocks of one transcript per gene."))
  }
  top <- if (length(rows)) 5.6 + 3.4 * length(rows) + 1.4 else 0
  ## Where each column begins, in mm from the left margin. No text is measured, so these go with the numbers
  ## of characters the texts are cut to above: at 7 pt a character takes up to 1.5 mm.
  cx <- c(0, 17, 41, 55, 89, 164, 180); right <- c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)
  list(h = top + 3.4 * length(tail) + 0.8, draw = function(pen, y) {
    L <- P$left; R <- P$w - P$right
    if (length(rows)) {
      hd <- c("Sample", "Library", "Source", "Accession", "Fragment file",
              if (identical(kind, "knockout")) "Cut sites counted" else "Cut sites in the genes", "Barcodes")
      for (k in seq_along(hd)) pen$txt(hd[k], L + cx[k], y + 1.6, pen$FS_TITLE, face = "bold", hjust = if (right[k]) 1 else 0)
      pen$seg(L, y + 3.9, R, y + 3.9, lwd = 0.35)
      for (i in seq_along(rows)) for (k in seq_along(hd))
        pen$txt(rows[[i]][k], L + cx[k], y + 4.4 + 3.4 * (i - 0.5), pen$FS_TITLE, hjust = if (right[k]) 1 else 0)
    }
    for (k in seq_along(tail)) pen$txt(tail[k], L, y + top + 3.4 * (k - 0.5), pen$FS_TITLE)
  })
}

## the drawing of the method (report-scheme.R)
.exonly_report_block_scheme <- function(kind, m, samples, P)
  list(h = .exonly_scheme_height() + 1.0, draw = function(pen, y) {
    if (identical(kind, "knockout")) .exonly_scheme_knockout(pen, P$left, y, m, samples)
    else .exonly_scheme_transgene(pen, P$left, y, m, samples)
  })

## "Definitions and limitations": each term in bold in a column of its own, what it means beside it
.exonly_report_block_notes <- function(notes, P) {
  n <- vapply(notes, function(e) length(e[[2]]), 0L)
  y0 <- cumsum(c(0, 3.4 * n + 1.3))
  list(h = y0[length(y0)] + 1.0, draw = function(pen, y) {
    for (k in seq_along(notes)) {
      pen$txt(notes[[k]][[1]], P$left, y + y0[k] + 1.7, pen$FS_TITLE, face = "bold")
      for (i in seq_len(n[k])) pen$txt(notes[[k]][[2]][i], P$left + 27, y + y0[k] + 1.7 + 3.4 * (i - 1), pen$FS_TITLE)
    }
  })
}

## the caller's own account of the data, or NULL for what the screen recorded
.exonly_report_source_arg <- function(source) {
  if (is.null(source)) return(NULL)
  if (!is.character(source) || !length(source) || anyNA(source))
    stop("source must be lines of text that say where the data came from, or NULL for what the screen recorded.", call. = FALSE)
  source
}

## put a finished figure with its top-left corner at (x, y) mm of the panel, at its own size
.exonly_report_place <- function(pen, fig, x, y) {
  grid::pushViewport(grid::viewport(x = pen$ux(x), y = pen$uy(y), width = grid::unit(fig$page$width, "mm"),
                                    height = grid::unit(fig$page$height, "mm"), just = c("left", "top")))
  on.exit(grid::popViewport(), add = TRUE)
  grid::grid.draw(fig$grob)
}

## Rows of figures under one heading, side by side while they fit. Each row is a block of its own, so a page
## can end between two rows; the heading stays with the first. With heading = NULL the rows continue what
## stands above them.
.exonly_report_rows <- function(heading, figs, captions, P) {
  force(heading); force(captions)          # drawn later, when a loop that called this has moved on
  wide <- P$w - P$left - P$right
  rows <- list(); cur <- integer(); used <- 0
  for (k in seq_along(figs)) {
    w <- figs[[k]]$page$width
    if (length(cur) && used + P$gap + w > wide) { rows[[length(rows) + 1L]] <- cur; cur <- integer(); used <- 0 }
    used <- used + (if (length(cur)) P$gap else 0) + w
    cur <- c(cur, k)
  }
  rows[[length(rows) + 1L]] <- cur
  lapply(seq_along(rows), function(i) {
    idx <- rows[[i]]; top <- if (i == 1L && !is.null(heading)) 5.5 else 0
    list(h = top + 3.2 + max(vapply(figs[idx], function(f) f$page$height, 0)) + 1.5,
         draw = function(pen, y) {
           if (i == 1L && !is.null(heading)) pen$txt(heading, P$left, y + 2, pen$FS_PANEL, face = "bold")
           x <- P$left
           for (k in idx) {
             pen$txtx(.exonly_report_line(captions[[k]]), x + 2, y + top + 1.6, pen$FS_TITLE)
             .exonly_report_place(pen, figs[[k]], x, y + top + 3.2)
             x <- x + figs[[k]]$page$width + P$gap
           }
         })
  })
}

#' The result of a screen on a page
#'
#' One PDF that can be read without the tables: what was found, where the data came from, how the screen
#' works, the candidates with both steps, and the figures of the two steps. A transgene screen and a
#' knockout screen give the same page, block for block.
#'
#' @param x What [exonly_screen_transgene()] or [exonly_screen_knockout()] returned.
#' @param dir Where to write. The folder is created if it does not exist, and files of the same names are
#'   overwritten. `NULL` (default) writes nothing and returns the pages.
#' @param prefix Put before the file name, `transgene_report` or `knockout_report`.
#' @param samples The names of the control and the test sample, as the report and its figures write them.
#'   Default `c("control", "transgenic")`, and `c("control", "knockout")` for a knockout screen. Keep
#'   them short and put the full names in `note`: a long name widens the figures, and in the drawing of the
#'   method, where no text is measured, it runs into what stands beside it.
#' @param note One line printed under the title: the experiment, whatever identifies the pair. `NULL`
#'   prints the two sample names.
#' @param source Where the data came from, as lines of text, to print in place of what the screen
#'   recorded. `NULL` (default) prints what was recorded: one row for each library, with its name, whether
#'   it is your own data or a public dataset and under which accession, its fragment file, the cut sites
#'   counted and the size of its barcode set, and then the annotation. Origin and accession are what you told
#'   [exonly_fragments()]; without them a library is shown as "not stated". The rest comes from the
#'   attributes [exonly_counts()] and [exonly_windows()] put on their result. A count table read back from a
#'   file has lost those, and the report then says that the libraries are not recorded: give the lines
#'   yourself for such a table.
#' @param figures The list [exonly_screen_figures()] returned for `x`, when it has been drawn already.
#'   `NULL` draws it here. The report takes its font, palette and resolution from the figures.
#' @param font,palette,res Passed to [exonly_screen_figures()] when `figures` is `NULL`.
#' @param pdf,png Write the PDF, one file with every page; write a PNG of each page. The PDF is the
#'   report, so `png` is off by default.
#' @param quiet Suppress the line that says what was written.
#' @return Invisibly, a list of `exonly_figure` pages (see [exonly_draw()]), usually two. The paths
#'   written are in `attr(, "files")`.
#' @details The pages are A4. The first is the summary and can be read on its own; the figures begin a new
#'   page. A report has two pages, and more when several genes are called.
#'
#'   **The result** is a framed box under the title: the verdict, the evidence for each gene called, and four
#'   numbers about the pair. Transgene: the testable genes, the excess scatter `A` with its limit, the number
#'   of candidates, the intron length step 2 requires. Knockout: the windows tested, the depth of the test
#'   sample against the control, the genes that passed step 1, the minimum length of a depleted region.
#'
#'   **Five numbered sections** follow, the same for both kinds of screen:
#'   \enumerate{
#'     \item **Data**: the libraries of the two samples and the annotation (see `source`);
#'     \item **Method**: a drawing of what is counted, what step 1 and step 2 ask, and which outcome gives
#'       which verdict. It shows no data; the settings written into it are the ones of this screen;
#'     \item **Candidates**: the `top` genes of step 1 and `gene`, as a table, with both steps;
#'     \item **Definitions and limitations**: the terms used, and what the verdict assumes and cannot exclude;
#'     \item **Evidence**: the figures. For a transgene screen, step 1 shows all genes, the scatter against
#'       the counting error and the ranking; step 2 the exon-joining share of every candidate; then, for each
#'       gene called and for `gene`, the exons its fragments join. For a knockout screen, step 1 shows every
#'       window and the genes with the lowest limits; step 2 the window against the background and the bins
#'       around it; then, for the same genes, all windows and the background of the window that ranks the gene.
#'   }
#'
#'   **Colours** mean what they mean in every figure of the package ([exonly_pal()]): the exon colour marks
#'   the gene called, the intron colour introns and fitted lines, the assay colour cut sites and fragments.
#'   The headings of the sections are in the intron colour too, the rest is black.
#'
#'   **Nothing is computed here.** Every number is read from `x`, and each figure is the one
#'   [exonly_screen_figures()] writes as a file of its own, at the same size. The figure of the ten highest
#'   odds ratios is not on the page, because it is no part of the decision.
#' @seealso [exonly_screen_transgene()], [exonly_screen_knockout()], [exonly_screen_figures()],
#'   [exonly_screen_export()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' counts <- exonly_counts(exonly_fragments(ex$control), exonly_fragments(ex$transgenic), ft,
#'                         exon_pairs = TRUE)
#' p <- exonly_screen_report(exonly_screen_transgene(counts), res = 100)      # dir = <folder> writes the PDF
#' length(p)
#' @export
exonly_screen_report <- function(x, dir = NULL, prefix = "", samples = NULL, note = NULL, source = NULL, figures = NULL,
                                 font = c("Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "sans"),
                                 palette = "v2", res = 600, pdf = TRUE, png = FALSE, quiet = FALSE) {
  if (!inherits(x, "exonly_screen"))
    stop("x must be what exonly_screen_transgene() or exonly_screen_knockout() returned; got ",
         paste(class(x), collapse = "/"), ".", call. = FALSE)
  m <- attr(x, "exonly_screen", exact = TRUE)
  if (!m$kind %in% c("transgene", "knockout"))
    stop("this screen is of kind \"", m$kind, "\"; only transgene and knockout screens have a report.", call. = FALSE)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || basename(paste0(prefix, "x")) != paste0(prefix, "x"))
    stop("prefix must be one string with no directory in it; the directory is `dir`.", call. = FALSE)
  if (!is.null(note) && (!is.character(note) || length(note) != 1L || is.na(note)))
    stop("note must be one line of text, or NULL.", call. = FALSE)
  .exonly_flag(pdf, "pdf"); .exonly_flag(png, "png"); .exonly_flag(quiet, "quiet")
  if (!is.null(dir) && (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir)))
    stop("dir must be one directory path, or NULL to write nothing.", call. = FALSE)
  if (!is.null(dir) && !pdf && !png) stop("nothing to write: pdf and png are both FALSE.", call. = FALSE)
  source <- .exonly_report_source_arg(source)
  if (identical(m$kind, "knockout"))
    return(.exonly_report_knockout(x, m, dir, prefix, samples, note, source, figures, font, palette, res, pdf, png, quiet))
  if (is.null(samples)) samples <- c("control", "transgenic")
  if (!is.character(samples) || length(samples) != 2L || anyNA(samples) || any(!nzchar(samples)))
    stop("samples must be two names, c(control, test).", call. = FALSE)

  r <- as.data.frame(x$result)
  called <- r$gene[r$verdict == "TRANSGENE"]
  own <- r$gene[r$verdict == "TRANSGENE" | r$gene %in% m$gene]                 # the genes with a figure of their own
  extra <- nrow(r) > m$top                                                     # the gene asked for is not a candidate
  need <- c("transgene_genes", "transgene_calibration", "transgene_ranking", "transgene_candidates",
            if (length(own)) gsub("[^A-Za-z0-9_.-]", "_", paste0("transgene_joined_", own)))
  if (is.null(figures))
    figures <- exonly_screen_figures(x, samples = samples, font = font, palette = palette, res = res, quiet = TRUE)
  else if (!is.list(figures) || !all(need %in% names(figures)) ||
           !all(vapply(figures[need], inherits, TRUE, "exonly_figure")))
    stop("figures must be what exonly_screen_figures() returned for this screen; it lacks ",
         paste(setdiff(need, names(figures)), collapse = ", "), ".", call. = FALSE)
  pg0 <- figures[[need[1L]]]$page
  family <- pg0$family; res <- pg0$res; palette <- pg0$style$palette

  P <- .exonly_report_page()
  L <- P$left; R <- P$w - P$right
  num <- .exonly_num
  cap1 <- .exonly_report_cap
  res_txt <- .exonly_report_result(x, m, samples)
  short <- r$gene[r$long_intron %in% FALSE]

  ## ---- the result, the data, the method ---------------------------------------------------------------
  tiles <- list(
    list(num(m$n_powered), "testable genes",
         sprintf("of %s; each cut-site count \u2265 %s", num(m$n_genes), num(m$min_cuts))),
    list(formatC(m$A, format = "f", digits = 3), "excess scatter A",
         sprintf(if (m$comparable) "\u2264 %s: samples comparable" else "> %s: samples not comparable", format(m$max_excess))),
    list(as.character(m$top), "candidates from step 1",
         sprintf("highest z-scores, \u2265 %.2f", m$edge)),
    list(sprintf("%s bp", num(m$limit)), "minimum intron length",
         sprintf("%g%% of fragments are not longer", 100 * m$length_quantile)))
  blocks <- list(.exonly_report_block_title("Transgene screen report", note, samples, P),
                 .exonly_report_block_result(res_txt, tiles, P),
                 .exonly_report_section(1, "Data", .exonly_report_block_data(m$source, source, samples, "transgene", P), P),
                 .exonly_report_section(2, "Method", .exonly_report_block_scheme("transgene", m, samples, P), P))

  ## ---- the candidates -------------------------------------------------------------------------------
  ## one column per position: c(x in mm, hjust)
  cx <- list(rank = c(6, 1), gene = c(10, 0), or = c(38, 0), z = c(70, 1), ctrl = c(91, 1), tg = c(113, 1),
             pb = c(136, 1), pc = c(155, 1), verdict = c(160, 0))
  if (extra) { cx$rank <- c(8, 1); cx$gene <- c(11, 0) }          # its rank can have five digits
  rh <- 3.5; n_r <- nrow(r); foot <- if (length(short)) 3.4 else 0
  val <- function(f, v) if (all(is.finite(v))) do.call(sprintf, c(list(f), as.list(v))) else "\u2013"       # a gene with too few cut sites has none
  tb <- list(h = 8.6 + rh * n_r + 1.6 + foot + 0.6, draw = function(pen, y) {
    y0 <- y + 0.4
    pen$seg(L, y0, R, y0, lwd = 0.75)
    put <- function(s, col, yy, face = "plain", colour = pen$TXT)
      pen$txt(s, L + cx[[col]][1], yy, pen$FS_TITLE, colour, face, hjust = cx[[col]][2])
    pen$txt("Rank", L, y0 + 6, pen$FS_TITLE); put("Gene", "gene", y0 + 6)
    put(sprintf("Odds ratio (%g%% CI)", .exonly_report_conf(m)), "or", y0 + 6); put("z-score", "z", y0 + 6)
    pen$txt("Exon-joining / exonic fragments", L + (cx$ctrl[1] - 14 + cx$tg[1]) / 2, y0 + 2.4, pen$FS_TITLE, hjust = 0.5)
    pen$seg(L + cx$ctrl[1] - 14, y0 + 4.1, L + cx$tg[1], y0 + 4.1, lwd = 0.35)
    put(cap1(samples[1]), "ctrl", y0 + 6); put(cap1(samples[2]), "tg", y0 + 6)
    pen$txt("P, enrichment relative to", L + (cx$pb[1] - 17 + cx$pc[1]) / 2, y0 + 2.4, pen$FS_TITLE, hjust = 0.5)
    pen$seg(L + cx$pb[1] - 17, y0 + 4.1, L + cx$pc[1], y0 + 4.1, lwd = 0.35)
    put("other genes", "pb", y0 + 6); put(samples[1], "pc", y0 + 6)
    put("Verdict", "verdict", y0 + 6)
    pen$seg(L, y0 + 8.1, R, y0 + 8.1, lwd = 0.35)
    for (k in seq_len(n_r)) {
      yy <- y0 + 8.6 + rh * (k - 0.5); hit <- r$verdict[k] == "TRANSGENE"
      put(if (is.na(r$rank[k])) "\u2013" else num(r$rank[k]), "rank", yy)
      put(paste0(r$gene[k], if (r$long_intron[k] %in% FALSE) " \u2020" else ""), "gene", yy,
          if (hit) "bold.italic" else "italic", if (hit) pen$ACC else pen$TXT)
      put(val("%.2f (%.2f\u2013%.2f)", c(r$odds_ratio[k], r$lo[k], r$hi[k])), "or", yy)
      put(val("%.1f", r$z[k]), "z", yy)
      put(sprintf("%s / %s", num(r$joined_ctrl[k]), num(r$exonic_ctrl[k])), "ctrl", yy)
      put(sprintf("%s / %s", num(r$joined_tg[k]), num(r$exonic_tg[k])), "tg", yy)
      put(.exonly_report_p(r$p_background[k]), "pb", yy)
      put(.exonly_report_p(r$p_control[k]), "pc", yy)
      put(r$verdict[k], "verdict", yy, if (hit) "bold" else "plain")
    }
    y1 <- y0 + 8.6 + rh * n_r + 0.5
    pen$seg(L, y1, R, y1, lwd = 0.75)
    if (length(short))
      pen$txt(sprintf("\u2020 Total intron length below %s bp: exon-joining fragments cannot be assessed.",
                      num(m$limit)), L, y1 + 2.6, pen$FS_TEXT)
  })
  blocks <- c(blocks, list(.exonly_report_section(3, "Candidates", tb, P,
    sub = sprintf("The %d genes with the highest z-scores in step 1, with the tests of step 2.%s", m$top,
                  if (extra) sprintf(" Last row: %s, the gene of interest.", m$gene) else ""))))

  ## ---- the figures of the two steps, and of each gene called ------------------------------------------
  f1 <- figures[c("transgene_genes", "transgene_calibration", "transgene_ranking")]
  c1 <- list("Exon:intron cut-site ratio", "Observed scatter and counting error", sprintf("The %d highest z-scores (above the dashed line)", m$top))
  joined <- need[-seq_len(4L)]
  ev <- c(.exonly_report_rows("Step 1: all testable genes", f1, c1, P),
          .exonly_report_rows("Step 2: exon-joining fragments", figures["transgene_candidates"],
                              list(sprintf("Share of exon-joining fragments, %d candidates%s", m$top,
                                           if (extra) " and the gene of interest" else "")), P))
  if (length(own))
    ev <- c(ev, .exonly_report_rows(if (all(own %in% called)) { if (length(own) == 1L) "Called gene" else "Called genes" }
                                    else if (!length(called)) "Gene of interest"
                                    else sprintf("Called gene%s and gene of interest", if (length(called) == 1L) "" else "s"), figures[joined],
                                    lapply(own, function(g) { k <- match(g, r$gene)
                                      bquote(italic(.(g)) * .(if (r$long_intron[k] %in% FALSE) ": exon-joining fragments cannot be assessed"
                                        else if (r$joined_ctrl[k] + r$joined_tg[k] > 0) ": exon-joining fragments" else ": no exon-joining fragments")) }), P))
  ev[[1L]] <- .exonly_report_section(5, "Evidence", ev[[1L]], P); ev[[1L]]$newpage <- TRUE

  ## ---- the definitions, then the figures on a page of their own ----------------------------------------
  blocks <- c(blocks, list(.exonly_report_section(4, "Definitions and limitations", .exonly_report_block_notes(.exonly_report_notes(m), P), P)), ev)

  .exonly_report_finish(blocks, P, "Transgene screen report", family, palette, res, dir,
                        paste0(prefix, "transgene_report"), pdf, png, quiet)
}

## Blocks to pages, pages to files. A page after the first begins with a line that says what it continues; a
## block marked `newpage` begins a page. `stem` is the file name without its ending.
.exonly_report_finish <- function(blocks, P, title, family, palette, res, dir, stem, pdf, png, quiet) {
  L <- P$left; R <- P$w - P$right
  room <- P$h - P$top - P$bottom; cont <- 8
  pages <- list(list()); y <- 0
  for (b in blocks) {
    ## a new page when the block does not fit, and when it asks for one
    if (length(pages[[length(pages)]]) && (y + b$h > room || isTRUE(b$newpage))) { pages[[length(pages) + 1L]] <- list(); y <- cont }
    if (cont + b$h > room) stop("a part of the report is taller than the page; it cannot be drawn.", call. = FALSE)
    b$y <- P$top + y
    pages[[length(pages)]][[length(pages[[length(pages)]]) + 1L]] <- b
    y <- y + b$h
  }
  n_p <- length(pages)
  out <- lapply(seq_len(n_p), function(k) {
    page <- exonly_page(P$w, P$h, font = family, palette = palette, res = res, quiet_font = TRUE)
    exonly_draw(page, function(p) {
      .exonly_prime_device(family)
      exonly_panel(p, 0, P$h, function(pen) {
        if (k > 1L) {
          pen$txt(paste0(title, ", continued"), L, P$top + 2, pen$FS_PANEL, face = "bold")
          pen$seg(L, P$top + 5, R, P$top + 5, pen$INT, 0.75)
        }
        for (b in pages[[k]]) b$draw(pen, b$y)
        if (n_p > 1L) pen$txt(sprintf("page %d of %d", k, n_p), R, P$h - 6, pen$FS_TEXT, hjust = 1)
      })
    })
  })

  files <- character()
  if (!is.null(dir)) {
    files <- .exonly_report_write(out, dir, stem, pdf = pdf, png = png)
    if (!quiet)
      message(sprintf("wrote %s  (%d page%s)", paste(basename(files), collapse = ", "), n_p, if (n_p == 1L) "" else "s"))
  }
  attr(out, "files") <- files
  invisible(out)
}

## ---- the knockout screen ------------------------------------------------------------------------------

## a window as plotmath: the gene in italics and its exon in brackets (bold where it is called)
.exonly_report_window <- function(gene, id, bold = FALSE)
  if (bold) bquote(bolditalic(.(gene)) * bold(.(paste0(" (", id, ")")))) else bquote(italic(.(gene)) * .(paste0(" (", id, ")")))

.exonly_report_result_knockout <- function(x, m, samples) {
  r <- x$result; i <- which(r$verdict == "KNOCKOUT"); cand <- which(r$verdict == "candidate")
  lab <- .exonly_ko_exon(r$id, r$exon_number, m)
  num <- .exonly_num
  lines <- list()
  if (length(i)) {
    hg <- .exonly_report_head_genes(r$gene[i])
    head <- if (is.list(hg)) bquote(bold("Knockout detected: ") * bolditalic(.(hg$shown)) * bold(.(sprintf(" and %d more", hg$more))))
            else bquote(bold("Knockout detected: ") * bolditalic(.(hg)))
    for (k in i) {
      lines[[length(lines) + 1L]] <- bquote(.(.exonly_report_window(r$gene[k], lab[k])) * .(sprintf(
        ": %s cut sites in the window in %s, %s in %s. Odds ratio %.3f, upper limit %.2f (adjusted P %s), rank %d.",
        num(r$ctrl[k]), samples[1], num(r$tg[k]), samples[2], r$odds_ratio[k], r$upper[k], .exonly_report_p(r$p_adj[k]), r$rank[k])))
      if (identical(r$reference[k], "nearby"))
        lines[[length(lines) + 1L]] <- sprintf(
          "Reference: DNA within %s bp of the gene (%s cut sites in %s, %s in %s); the rest of the gene contains only %s and %s.",
          num(m$near), num(r$ref_ctrl[k]), samples[1], num(r$ref_tg[k]), samples[2], num(r$rest_ctrl[k]), num(r$rest_tg[k]))
      sign <- c(if (isTRUE(r$empty[k])) sprintf("%s cut sites in the window, %s expected from the background",
                                                num(r$tg[k]), num(round(r$expected[k]))),
                if (isTRUE(r$long[k])) sprintf("cut sites below %s of %s over %s bp", format(m$half), samples[1], num(r$stretch_bp[k])))
      lines[[length(lines) + 1L]] <- paste0("Consistent with a deletion: ", paste(sign, collapse = "; "), ".")
    }
  } else {
    head <- quote(bold("No knockout detected"))
    lines[[1L]] <- if (length(cand))
      sprintf("%d gene%s passed step 1; none met a criterion of step 2 (window below background, or depleted region of at least %s bp).",
              length(cand), if (length(cand) == 1L) "" else "s", num(m$long))
    else sprintf("No window of the %d genes with the lowest limits is significantly below %s of %s.", min(m$top, nrow(r)), format(m$half), samples[1])
  }
  if (length(cand))
    for (l in .exonly_report_list_lines(paste0("Candidate", if (length(cand) == 1L) "" else "s",
                                               " (cut sites reduced, deletion not confirmed):"),
                                        sprintf("%s (%s)", r$gene[cand], lab[cand])))
      lines[[length(lines) + 1L]] <- l
  if (!is.null(m$gene)) {
    k <- which(r$gene == m$gene)[1L]
    lines[[length(lines) + 1L]] <- bquote(.(.exonly_report_window(r$gene[k], lab[k])) * .(sprintf(
      " (gene of interest): rank %s, odds ratio %.3f, upper limit %.2f: %s.", num(r$rank[k]), r$odds_ratio[k], r$upper[k], r$verdict[k])))
  }
  list(head = .exonly_report_line(head), lines = lapply(lines, .exonly_report_line), called = length(i) > 0L)
}

.exonly_report_notes_knockout <- function(m) list(
  list("Window", if (identical(m$exon_names, "transcript")) c(
      sprintf("Coding exon \u00b1 %s bp, named by the number of the exon in the transcript: E4 is the fourth exon, whether or not the", format(m$flank)),
      "preceding exons are coding.")
    else c(
      sprintf("Coding exon \u00b1 %s bp, numbered among the coding exons (E2 is the second); the feature table contains no exon", format(m$flank)),
      "numbers of the transcript.")),
  list("Reference", sprintf(
    "The rest of the gene; where it contains fewer than %s cut sites, the DNA within %s bp on either side of the gene.",
    .exonly_num(m$min_rest), .exonly_num(m$near))),
  list("Adjusted P", c(
    sprintf("One-sided P value for an odds ratio below %s, multiplied by the number of windows tested. It is below %s", format(m$half), format(m$tail)),
    sprintf("exactly when the upper limit is below %s.", format(m$half)))),
  list("Background", sprintf("Median cut sites of the %s-bp bins within %s bp of the window, in each sample.",
                             .exonly_num(m$background_bin), .exonly_num(m$near))),
  list("Candidate", "Passed step 1 without meeting a criterion of step 2. Loss of accessibility can give the same pattern."),
  list("Not detected", c(
    "Point mutations, frameshifts, deletions outside the coding exons, and deletions in half of the cells or fewer are not",
    "detected. A deletion that leaves part of the gene in place may be missed.")),
  list("Limitations", "A deletion cannot be distinguished from loss of accessibility over a region of several kilobases."))

.exonly_report_knockout <- function(x, m, dir, prefix, samples, note, source, figures, font, palette, res, pdf, png, quiet) {
  if (is.null(samples)) samples <- c("control", "knockout")
  if (!is.character(samples) || length(samples) != 2L || anyNA(samples) || any(!nzchar(samples)))
    stop("samples must be two names, c(control, test).", call. = FALSE)
  r <- as.data.frame(x$result); r$lab <- .exonly_ko_exon(r$id, r$exon_number, m)
  exam <- r[r$step1 %in% TRUE | r$gene %in% m$gene, ]
  own <- exam$gene[exam$verdict == "KNOCKOUT" | exam$gene %in% m$gene]
  safe <- function(s) gsub("[^A-Za-z0-9_.-]", "_", s)
  need <- c("knockout_windows", "knockout_ranking", if (nrow(exam)) c("knockout_empty", "knockout_long"),
            if (length(own)) safe(as.vector(rbind(paste0("knockout_exons_", own), paste0("knockout_background_", own)))))
  if (is.null(figures))
    figures <- exonly_screen_figures(x, samples = samples, font = font, palette = palette, res = res, quiet = TRUE)
  else if (!is.list(figures) || !all(need %in% names(figures)) || !all(vapply(figures[need], inherits, TRUE, "exonly_figure")))
    stop("figures must be what exonly_screen_figures() returned for this screen; it lacks ",
         paste(setdiff(need, names(figures)), collapse = ", "), ".", call. = FALSE)
  pg0 <- figures[[need[1L]]]$page
  family <- pg0$family; res <- pg0$res; palette <- pg0$style$palette

  P <- .exonly_report_page()
  L <- P$left; R <- P$w - P$right
  num <- .exonly_num
  res_txt <- .exonly_report_result_knockout(x, m, samples)

  ## ---- the result, the data, the method ---------------------------------------------------------------
  tiles <- list(
    list(num(m$n_windows), "windows tested",
         sprintf("coding exons of %s genes", num(m$n_genes))),
    list(formatC(m$depth, format = "f", digits = 2), sprintf("relative depth, %s / %s", samples[2], samples[1]),
         "median across genes"),
    list(as.character(m$n_step1), sprintf("gene%s passed step 1", if (m$n_step1 == 1L) "" else "s"),
         sprintf("of the %d lowest; upper limit < %s", m$top, format(m$half))),
    list(sprintf("%s bp", num(m$long)), "minimum depleted region",
         sprintf("%s-bp bins below %s of %s", num(m$bin), format(m$half), samples[1])))
  blocks <- list(.exonly_report_block_title("Knockout screen report", note, samples, P),
                 .exonly_report_block_result(res_txt, tiles, P),
                 .exonly_report_section(1, "Data", .exonly_report_block_data(m$source, source, samples, "knockout", P), P),
                 .exonly_report_section(2, "Method", .exonly_report_block_scheme("knockout", m, samples, P), P))

  ## ---- the genes of step 1 ----------------------------------------------------------------------------
  ## one column per position: c(x in mm, hjust)
  cx <- list(rank = c(8, 1), gene = c(11, 0), cuts = c(66, 1), or = c(70, 0), p = c(118, 1), oe = c(146, 1),
             st = c(160, 1), verdict = c(163, 0))
  rh <- 3.5; n_r <- nrow(r); near <- .exonly_ko_ref(r)$reference %in% "nearby"; foot <- if (any(near)) 3.4 else 0
  tb <- list(h = 6.2 + rh * n_r + 1.6 + foot + 0.6, draw = function(pen, y) {
    y0 <- y + 0.4
    pen$seg(L, y0, R, y0, lwd = 0.75)
    put <- function(s, col, yy, face = "plain", colour = pen$TXT)
      pen$txt(s, L + cx[[col]][1], yy, pen$FS_TITLE, colour, face, hjust = cx[[col]][2])
    put("Rank", "rank", y0 + 3.2); put("Window", "gene", y0 + 3.2); put(sprintf("Cut sites, %s / %s", samples[1], samples[2]), "cuts", y0 + 3.2)
    put("Odds ratio (upper limit)", "or", y0 + 3.2); put("Adjusted P", "p", y0 + 3.2); put("Observed / expected", "oe", y0 + 3.2)
    put("Region", "st", y0 + 3.2); put("Verdict", "verdict", y0 + 3.2)
    pen$seg(L, y0 + 5.7, R, y0 + 5.7, lwd = 0.35)
    for (k in seq_len(n_r)) {
      yy <- y0 + 6.2 + rh * (k - 0.5); hit <- r$verdict[k] == "KNOCKOUT"; s2 <- r$step1[k] %in% TRUE | r$gene[k] %in% m$gene
      put(num(r$rank[k]), "rank", yy)
      ## the mark is plain text before the name: inside an expression R writes it as its code point when the
      ## locale is not UTF-8
      if (near[k]) pen$txt("\u2020", L + cx$gene[1] - 0.6, yy, pen$FS_TITLE, hjust = 1)
      pen$txtx(.exonly_report_line(.exonly_report_window(r$gene[k], r$lab[k], bold = hit)), L + cx$gene[1], yy, pen$FS_TITLE,
               if (hit) pen$ACC else pen$TXT)
      put(sprintf("%s / %s", num(r$ctrl[k]), num(r$tg[k])), "cuts", yy)
      put(sprintf("%.3f (%.2f)", r$odds_ratio[k], r$upper[k]), "or", yy)
      put(.exonly_report_p(r$p_adj[k]), "p", yy)
      put(if (s2 && is.finite(r$expected[k])) sprintf("%s / %s", num(r$tg[k]), num(round(r$expected[k]))) else "\u2013", "oe", yy)
      put(if (!s2) "\u2013" else if (r$stretch_bp[k] > 0) sprintf("%.1f kb", r$stretch_bp[k] / 1000) else "none", "st", yy)
      put(r$verdict[k], "verdict", yy, if (hit) "bold" else "plain")
    }
    y1 <- y0 + 6.2 + rh * n_r + 0.5
    pen$seg(L, y1, R, y1, lwd = 0.75)
    if (any(near))
      pen$txt(sprintf("\u2020 Reference: DNA within %2$s bp of the gene, because the rest of the gene contains fewer than %1$s cut sites in at least one sample.",
                      num(m$min_rest), num(m$near)), L, y1 + 2.6, pen$FS_TEXT)
  })
  blocks <- c(blocks, list(.exonly_report_section(3, "Candidates", tb, P,
    sub = sprintf("The %d genes with the lowest upper limits in step 1, with the criteria of step 2 for those that passed. Region, length of the depleted region.", min(m$top, n_r)))))

  ## ---- the figures of the two steps -----------------------------------------------------------------
  ev <- c(.exonly_report_rows("Step 1: all windows and the lowest upper limits",
    figures[c("knockout_windows", "knockout_ranking")],
    list("All windows tested", sprintf("The %d lowest upper limits", min(m$top, n_r))), P))
  if (nrow(exam))
    ev <- c(ev, .exonly_report_rows("Step 2: evidence of deletion", figures[c("knockout_empty", "knockout_long")],
      list("Cut sites in the window relative to background", sprintf("%s / %s around the window", .exonly_report_cap(samples[2]), samples[1])), P))
  ## one row for each gene: its windows, and the background of the window the call rests on
  if (length(own)) {
    called <- exam$verdict[match(own, exam$gene)] == "KNOCKOUT"
    head <- if (all(called)) { if (length(own) == 1L) "Called gene" else "Called genes" }
            else if (!any(called)) "Gene of interest" else sprintf("Called gene%s and gene of interest", if (sum(called) == 1L) "" else "s")
    for (j in seq_along(own)) {
      g <- own[j]; nm <- safe(paste0(c("knockout_exons_", "knockout_background_"), g))
      ev <- c(ev, .exonly_report_rows(if (j == 1L) head else NULL, figures[nm],
        list(bquote(italic(.(g)) * ": all windows"), if (identical(exam$reference[match(g, exam$gene)], "nearby")) bquote(italic(.(g)) * ": background beside the gene")
             else bquote(italic(.(g)) * ": background of the window")), P))
    }
  }
  ev[[1L]] <- .exonly_report_section(5, "Evidence", ev[[1L]], P); ev[[1L]]$newpage <- TRUE

  ## ---- the definitions, then the figures on a page of their own ----------------------------------------
  blocks <- c(blocks, list(.exonly_report_section(4, "Definitions and limitations", .exonly_report_block_notes(.exonly_report_notes_knockout(m), P), P)), ev)
  .exonly_report_finish(blocks, P, "Knockout screen report", family, palette, res, dir,
                        paste0(prefix, "knockout_report"), pdf, png, quiet)
}

## the file names a report of `n_pages` pages is written to
.exonly_report_files <- function(dir, stem, n_pages, pdf, png)
  c(if (pdf) file.path(dir, paste0(stem, ".pdf")),
    if (png) file.path(dir, paste0(stem, if (n_pages > 1L) sprintf("_p%d", seq_len(n_pages)) else "", ".png")))

## Write the pages: one PDF that holds them all, and a PNG of each.
.exonly_report_write <- function(pages, dir, stem, pdf = TRUE, png = FALSE) {
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create the output directory \"", dir, "\"", call. = FALSE)
  p <- pages[[1L]]$page
  files <- .exonly_report_files(dir, stem, length(pages), pdf, png)
  if (pdf) {
    .exonly_to_file(files[1L], function(tmp) .exonly_on_device(
      function() .exonly_pdf_open(tmp, width = p$width / 25.4, height = p$height / 25.4, family = p$family,
                                  beyond = any(vapply(pages, function(g) .exonly_beyond_arial(g$grob), NA))),
      function() for (g in pages) { .exonly_newpage(); grid::grid.draw(g$grob) }))
  }
  if (png) {
    f <- files[if (pdf) -1L else TRUE]
    for (k in seq_along(pages))
      exonly_save(pages[[k]], sub("\\.png$", "", basename(f[k])), dir = dir, png = TRUE, pdf = FALSE, quiet = TRUE)
  }
  files
}
