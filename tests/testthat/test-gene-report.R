## exonly_gene_report(): its numbers, checked cut site by cut site, its sentences and the text of its pages.

texts <- function(p) {
  out <- character()
  walk <- function(g) {
    if (inherits(g, "text")) out <<- c(out, vapply(as.list(g$label), function(l) if (is.character(l)) l else paste(deparse(l), collapse = ""), ""))
    for (ch in g$children) walk(ch)
  }
  for (f in p) walk(f$grob)
  out
}
holds <- function(t, what) any(grepl(what, t, fixed = TRUE))

test_that("every sentence of the transgene side is written for the case it is for", {
  say <- function(enough = TRUE, above = FALSE, below = FALSE, long = TRUE, joined = FALSE, comparable = TRUE)
    exonly:::.exonly_gene_words_transgene(list(enough = enough, above = above, below = below, long = long, joined = joined, comparable = comparable))
  a <- say(above = TRUE, joined = TRUE)
  expect_identical(a$head, ": cut sites increased in exons relative to introns"); expect_identical(a$read, "consistent with an additional cDNA copy of the gene.")
  expect_identical(say(joined = TRUE)$read, "exon-joining fragments suggest an additional cDNA copy; exons as a whole show no significant increase.")
  expect_match(say(above = TRUE)$read, "may reflect a change in chromatin accessibility or an additional cDNA copy; exon-joining fragments are not enriched.", fixed = TRUE)
  expect_match(say(above = TRUE, long = FALSE)$read, "the introns are too short to distinguish them.", fixed = TRUE)
  expect_identical(say()$head, ": no significant change in exons relative to introns"); expect_identical(say()$read, "no evidence of an additional cDNA copy.")
  expect_identical(say(below = TRUE)$head, ": cut sites decreased in exons relative to introns")
  expect_match(say(long = FALSE)$read, "Sensitivity is limited by short introns.", fixed = TRUE)
  expect_match(say(comparable = FALSE)$read, "Sensitivity is limited by variation between the two samples.", fixed = TRUE)
  expect_match(say(long = FALSE, comparable = FALSE)$read, "short introns and variation between the two samples.", fixed = TRUE)
  f <- say(enough = FALSE, above = TRUE)
  expect_identical(f$head, ": too few cut sites to compare exons with introns"); expect_identical(f$read, "an additional cDNA copy cannot be assessed.")
})

test_that("every sentence of the knockout side is written for the case it is for", {
  say <- function(low = character(), gone = character(), left = 91, none = FALSE, empty = FALSE, able = TRUE, half = 0.5, s = c("control", "knockout"))
    exonly:::.exonly_gene_words_knockout(list(low = low, gone = gone, lowest = "E4", left = left, none = none, empty = empty, region_kb = 4.2, able = able, half = half), s)
  a <- say("E4", "E4", left = 0, none = TRUE, empty = TRUE)
  expect_identical(a$head, ": no cut sites at exon 4 in knockout")
  expect_identical(a$read, "consistent with a deletion that includes exon 4; loss of accessibility alone would leave cut sites at background level.")
  expect_identical(say("E4", "E4", left = 25)$head, ": 25% of cut sites remaining at exon 4")
  expect_match(say("E4", "E4", left = 25)$read, "cut sites are reduced over 4.2 kb.", fixed = TRUE)
  expect_identical(say("E4", "E4", left = 0.6, empty = TRUE)$head, ": <1% of cut sites remaining at exon 4")       # a few are not none
  expect_match(say(c("E4", "E5"), c("E4", "E5"), empty = TRUE)$read, "includes exons 4, 5;", fixed = TRUE)
  expect_match(say("E4", left = 25)$read, "may reflect loss of accessibility or a deletion in a fraction of the cells", fixed = TRUE)
  expect_identical(say()$head, ": no exon significantly below half of control")
  expect_identical(say()$read, "no evidence of a deletion in more than half of the cells; a deletion in fewer cells cannot be excluded.")
  expect_identical(say(half = 0.3, s = c("WT", "KO"))$head, ": no exon significantly below 0.3 of WT"); expect_match(say(half = 0.3)$read, "in more than 70% of the cells", fixed = TRUE)
  expect_identical(say(able = FALSE)$head, ": too few cut sites to assess the loss of an exon"); expect_identical(say(able = FALSE)$read, "a deletion cannot be assessed.")
})

## fx_gene(), in helper-exonly.R, writes two fragment files with exactly the cut sites of G001 in its count table.
## By default the control has 900 in exons and 1,200 in introns, and the test sample three times as many in exons.
test_that("the transgene side reports the gene's own cut sites", {
  skip_if_not_installed("ragg"); skip_if_not_installed("Rsamtools")
  z <- fx_gene(); on.exit(unlink(z$dir, recursive = TRUE), add = TRUE); own <- z$counts[z$counts$gene == "G001", ]
  p <- exonly_gene_report(z$counts, "G001", z$control, z$test, z$features, font = "sans", res = 72); a <- attr(p, "gene"); t <- texts(p)
  expect_length(p, 1L); expect_length(attr(p, "files"), 0L); expect_identical(a$side, "transgene")
  expect_identical(a$heading, "G001: cut sites increased in exons relative to introns"); expect_identical(a$interpretation, "consistent with an additional cDNA copy of the gene.")
  e <- as.data.frame(a$exons); In <- own$cls == "intron"
  expect_identical(e$ctrl, own$ctrl); expect_identical(e$tg, own$tg)
  expect_equal(e$ratio, ((own$tg + 0.5) / (own$ctrl + 0.5)) / ((sum(own$tg[In]) + 0.5) / (sum(own$ctrl[In]) + 0.5)))
  expect_true(all(e$lo[!In] > 1)); expect_true(all(e$lo < e$ratio & e$ratio < e$hi))
  # every cut site is in the profile once, in bins without a gap; an odd one out was given a partner before the gene
  b <- as.data.frame(a$profile); expect_true(all(diff(b$start) == b$end[1] - b$start[1] + 1L)); expect_lte(nrow(b), 160L)
  expect_identical(sum(b$ctrl), as.integer(sum(own$ctrl) + sum(own$ctrl) %% 2)); expect_identical(sum(b$tg), as.integer(sum(own$tg) + sum(own$tg) %% 2))
  expect_true(holds(t, "Exon-joining fragments: 80 of 300 exonic fragments in transgenic, 0 of 200 in control, 0.00% in all other genes."))
  expect_identical(match(c("Data", "Cut-site profile", "Cut sites by exon and intron", "Testability"), t) |> is.unsorted(), FALSE)
  expect_true(all(c("26.7%", "3 of 3", "coding exon", "Interpretation", "Limitations") %in% c(t, "coding exon"))); expect_true(holds(t, "Interpretation: "))
  expect_true(holds(t, sprintf("all introns, %.2f", sum(own$tg[In]) / sum(own$ctrl[In]))))
  # the features do not say where the gene ends, so what lies beyond the exons is not called outside the gene
  expect_true("intron" %in% t); expect_true("beyond the exons shown" %in% t); expect_false("untranslated exon" %in% t)
  # the report makes no call
  expect_false(any(grepl("TRANSGENE|detected: |not detected$", t)))
  # the share of all other genes leaves G001 out
  attr(z$counts, "exonly_pairs")$pairs <- rbind(attr(z$counts, "exonly_pairs")$pairs, data.frame(gene = "G050", from = "E1", to = "E3", intron = 2400L, ctrl = 0L, tg = 660L))
  o <- texts(exonly_gene_report(z$counts, "G001", z$control, z$test, z$features, font = "sans", res = 72)); expect_true(holds(o, sprintf("%.2f%% in all other genes.", 100 * 660 / (299 * 220 + 660))))
})

test_that("introns too short, and a gene without a change, are said to be so", {
  skip_if_not_installed("ragg"); skip_if_not_installed("Rsamtools")
  z <- fx_gene(list(E1 = 200L, I1 = 118L, E2 = 847L), up = 1, joined = 0L); on.exit(unlink(z$dir, recursive = TRUE), add = TRUE)
  p <- exonly_gene_report(z$counts, "G001", z$control, z$test, z$features, font = "sans", res = 72); t <- texts(p); q <- attr(p, "gene")
  expect_identical(q$heading, "G001: no significant change in exons relative to introns"); expect_match(q$interpretation, "limited by short introns", fixed = TRUE)
  expect_true(holds(t, "Exon-joining fragments not assessed: total intron length is 118 bp")); expect_true("not assessed" %in% t)
  expect_false(holds(t, "Position in the gene (kb)"))                    # no figure of fragments that were not assessed
  expect_identical(q$requirements$met, c(TRUE, FALSE, TRUE)); expect_true("no" %in% t)
})

test_that("a gene with many exons goes over several pages, with every exon on them", {
  skip_if_not_installed("ragg"); skip_if_not_installed("Rsamtools")
  b <- as.list(rep(c(150L, 400L), 150L)[-300L]); names(b) <- as.vector(rbind(paste0("E", 1:150), paste0("I", 1:150)))[-300L]
  z <- fx_gene(b); on.exit(unlink(z$dir, recursive = TRUE), add = TRUE)
  p <- exonly_gene_report(z$counts, "G001", z$control, z$test, z$features, font = "sans", res = 72); t <- texts(p)
  expect_gte(length(p), 2L); expect_true(holds(t, ": 150 exons (red) and 149 introns (blue)")); expect_identical(nrow(attr(p, "gene")$exons), 299L)
  expect_true(sprintf("page %d of %d", length(p), length(p)) %in% t); expect_true("Gene report: G001, continued" %in% t)
  # the notes are never alone on a page
  last <- texts(p[length(p)]); expect_true(all(c("Testability", "Limitations") %in% last))
})

test_that("the knockout side reports the gene's own cut sites, whatever its rank", {
  skip_if_not_installed("ragg"); skip_if_not_installed("Rsamtools")
  x <- fx_ko_sites(); h <- fx_ko_files(); w <- exonly_windows(h$control, h$test, x$features); d <- tempfile("gr-"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- exonly_gene_report(w, "G05", h$control, h$test, font = "sans", res = 72); a <- attr(p, "gene"); t <- texts(p)
  expect_identical(a$heading, "G05: no cut sites at exon 3 in knockout"); expect_match(a$interpretation, "^consistent with a deletion that includes exon 3; loss of accessibility")
  e <- as.data.frame(a$exons); v <- as.data.frame(w)[w$gene == "G05", ]
  expect_identical(e$ctrl, v$ctrl); expect_identical(e$tg, v$tg); expect_identical(e$low, c(FALSE, TRUE, FALSE)); expect_identical(e$gone, e$low)
  # corrected for the three exons of the gene, not for the windows of the genome
  dep <- v$rest_tg / v$rest_ctrl; expect_equal(e$gene_p, pmin(1, 3 * stats::pbinom(v$tg, v$tg + v$ctrl, 0.5 * dep / (1 + 0.5 * dep))))
  pos <- function(f) { f <- f[f$bc != "BC9", ]; c(f$start + 1L, f$end) }; b <- as.data.frame(a$profile)
  n <- function(s) vapply(seq_len(nrow(b)), function(i) sum(s >= b$start[i] & s <= b$end[i]), 0L)
  expect_identical(b$ctrl, n(pos(x$ctrl))); expect_identical(b$tg, n(pos(x$test)))
  expect_true(all(c("Data", "Cut-site profile", "Cut sites by exon", "Testability", "Exons with sufficient cut sites") %in% t)); expect_false(any(grepl("KNOCKOUT|candidate", t)))
  # G20 is a peak that closed, and G30 a gene without a change
  expect_match(attr(exonly_gene_report(w, "G20", h$control, h$test, font = "sans", res = 72), "gene")$interpretation, "^may reflect loss of accessibility")
  q <- exonly_gene_report(w, "G30", h$control, h$test, font = "sans", res = 72); expect_identical(attr(q, "gene")$heading, "G30: no exon significantly below half of control")
  g <- exonly_gene_report(w, "GLONG", h$control, h$test, samples = c("wild type", "mutant"), font = "sans", res = 72)
  expect_match(attr(g, "gene")$interpretation, "cut sites are reduced over 4\\.[0-9] kb"); expect_true(all(c("Wild type", "Mutant", "background, mutant") %in% texts(g)))
  # with the annotation the untranslated exons are told apart; a library in two files is one sample
  u <- texts(exonly_gene_report(w, "G05", h$control, h$test, annotation = fx_ko_blocks(), font = "sans", res = 72))
  expect_true(all(c("untranslated exon", "outside the gene") %in% u)); expect_false("beyond the exons shown" %in% u); expect_false("untranslated exon" %in% t)
  s <- fx_ko_files(split = TRUE); two <- exonly_gene_report(exonly_windows(s$control, s$test, x$features), "G05", s$control, s$test, font = "sans", res = 72)
  expect_equal(as.data.frame(attr(two, "gene")$profile), b)
  f <- attr(exonly_gene_report(w, "G05", h$control, h$test, dir = d, prefix = "a_", png = TRUE, font = "sans", res = 72, quiet = TRUE), "files")
  expect_identical(basename(f), c("a_gene_report_G05.pdf", "a_gene_report_G05.png")); expect_true(all(file.exists(f)))
})

test_that("a report of other data, or of nothing, is refused", {
  skip_if_not_installed("ragg"); skip_if_not_installed("Rsamtools")
  x <- fx_ko_sites(); h <- fx_ko_files(); w <- exonly_windows(h$control, h$test, x$features)
  expect_error(exonly_gene_report(w, "G05", h$test, h$control), "do not hold the cut sites x has for G05")          # the two files swapped
  expect_error(exonly_gene_report(w, "G05", exonly_fragments(h$control$path), h$test), "do not hold the cut sites")   # other barcodes
  expect_error(exonly_gene_report(w, "G05"), "counted over 2 chosen barcodes")                                       # the counts do not say which
  expect_error(exonly_gene_report(w, "NotAGene", h$control, h$test), "is not a gene of x"); expect_error(exonly_gene_report(list(), "G05"), "x must be")
  expect_error(exonly_gene_report(w, "G05", h$control, h$test, truth = "G05"), "truth is not a setting")
  expect_error(exonly_gene_report(w, "G05", h$control, h$test, dir = tempdir(), pdf = FALSE), "nothing to write"); expect_error(exonly_gene_report(w, "G05", "a.tsv.gz", h$test), "exonly_fragments\\(\\) handle")
  z <- fx_gene(); on.exit(unlink(z$dir, recursive = TRUE), add = TRUE)
  expect_error(exonly_gene_report(z$counts, "G001", z$control, z$test), "pass features"); expect_error(exonly_gene_report(z$counts, "G001", features = z$features), "does not say which files")
  bad <- z$features; bad$end[1] <- bad$end[1] + 5L; expect_error(exonly_gene_report(z$counts, "G001", z$control, z$test, bad), "does not have the exons and introns")
})

test_that("a PDF is written, with evenly set letters where the machine can", {
  f <- tempfile(fileext = ".pdf"); on.exit(unlink(f), add = TRUE); skip_if_not(exonly:::.exonly_pdf_can())
  draw <- function() grid::grid.text("multiplied by the number of exons", gp = grid::gpar(fontsize = 6.5))
  raw <- function() rawToChar(readBin(f, "raw", 1e6)[readBin(f, "raw", 1e6) != 0], multiple = FALSE)
  exonly:::.exonly_on_device(function() exonly:::.exonly_pdf_open(f, 3, 1), draw); expect_identical(rawToChar(readBin(f, "raw", 4L)), "%PDF")
  if (exonly:::.exonly_pdf_quartz()) expect_true(any(grepl("Quartz PDFContext", readLines(f, warn = FALSE), useBytes = TRUE)))
  # the cairo device, used where quartz is not available
  skip_if_not(exonly:::.exonly_cairo()); unlink(f)
  testthat::with_mocked_bindings(exonly:::.exonly_on_device(function() exonly:::.exonly_pdf_open(f, 3, 1), draw), .exonly_pdf_quartz = function() FALSE, .package = "exonly")
  expect_identical(rawToChar(readBin(f, "raw", 4L)), "%PDF"); expect_false(any(grepl("Quartz PDFContext", readLines(f, warn = FALSE), useBytes = TRUE)))
})

test_that("a machine that cannot use cairo writes the PDF with quartz, or says that it cannot write one", {
  f <- tempfile(fileext = ".pdf"); on.exit(unlink(f), add = TRUE); draw <- function() grid::grid.text("a")
  open <- function(beyond = FALSE) exonly:::.exonly_on_device(function() exonly:::.exonly_pdf_open(f, 3, 1, beyond = beyond), draw)
  testthat::with_mocked_bindings(expect_error(open(), "needs macOS or an R that can use cairo"), .exonly_pdf_quartz = function() FALSE, .exonly_cairo = function() FALSE, .package = "exonly")
  expect_false(file.exists(f)); n <- grDevices::dev.list()
  expect_error(exonly:::.exonly_on_device(function() NULL, draw), "could not be opened"); expect_identical(grDevices::dev.list(), n)      # no device of another drawing is closed
  skip_if_not(exonly:::.exonly_pdf_quartz())
  testthat::with_mocked_bindings({ expect_silent(open()); expect_warning(open(TRUE), "install XQuartz") }, .exonly_cairo = function() FALSE, .package = "exonly")
  expect_identical(rawToChar(readBin(f, "raw", 4L)), "%PDF")
})

test_that("no function of the package is defined twice", {
  ## a second definition would replace the first without a warning
  d <- file.path(testthat::test_path(), "..", "..", "R"); skip_if_not(dir.exists(d), "the package's source is not here")
  n <- unlist(lapply(list.files(d, "[.]R$", full.names = TRUE), function(f) { e <- parse(f); vapply(Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) && is.name(x[[2L]]), as.list(e)), function(x) as.character(x[[2L]]), "") }))
  expect_identical(n[duplicated(n)], character())
})

test_that("the page of a gene on the minus strand has its 5' end on the right", {
  skip_if_not_installed("ragg")
  x <- fx_gene(); ends <- function(strand) {
    ft <- x$features; if (!is.null(strand)) attr(ft, "exonly_genes") <- data.frame(gene = "G001", strand = strand, rule = "coding blocks", tx_id = "T1")
    p <- exonly_gene_report(x$counts, "G001", x$control, x$test, ft); at <- c(`5'` = NA, `3'` = NA)
    walk <- function(g) { if (inherits(g, "text") && length(g$label) == 1L && as.character(g$label) %in% names(at)) at[[as.character(g$label)]] <<- as.numeric(grid::convertX(g$x, "mm", valueOnly = TRUE)); for (k in g$children) walk(k) }
    walk(p[[1]]$grob); at }
  a <- ends("+"); expect_lt(a[["5'"]], a[["3'"]]); b <- ends("-"); expect_gt(b[["5'"]], b[["3'"]]); a <- ends(NULL); expect_lt(a[["5'"]], a[["3'"]])
})

test_that("exons are listed as ranges, and as a number when the list is too long", {
  ex <- exonly:::.exonly_gene_exons
  expect_identical(ex("E4"), "exon 4"); expect_identical(ex(c("E4", "E5")), "exons 4, 5"); expect_identical(ex(paste0("E", c(1:12, 20))), "exons 1-12, 20")
  expect_identical(ex(paste0("E", seq(1, 60, by = 2))), "30 exons")
})

test_that("an exon with no background around it is not said to be above background", {
  z <- list(low = "E4", gone = character(), lowest = "E4", left = 0, none = TRUE, empty = FALSE, background = FALSE, near_kb = 25, region_kb = 0, able = TRUE, half = 0.5)
  r <- exonly:::.exonly_gene_words_knockout(z, c("WT", "KO"))$read
  expect_match(r, "over a large region; KO has no background within 25 kb", fixed = TRUE); expect_false(grepl("not below background", r))
})

test_that("a feature that lost or gained every cut site is still on the axis", {
  for (v in list(c(4e-4, 3.1), c(0.31, 5e4))) { ax <- exonly:::.exonly_log_axis(v[1], v[2], ladder = exonly:::.exonly_ladder_fine(), coarse = exonly:::.exonly_ladder13(), max_ticks = 6L)
    expect_true(all(is.finite(ax$range)) && ax$range[1] <= v[1] && ax$range[2] >= v[2]); expect_lte(length(ax$ticks), 9L) }
})

