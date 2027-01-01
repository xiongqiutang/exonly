## The two screens: their input, rules, settings, tables, figures and reports, on made-up count tables and fragments.
## No bare data.table idiom (`:=`, `.N`, `%chin%`) here: test_dir() does not run tests inside the package's namespace.

## ---- fixtures ------------------------------------------------------------------------------------

## fx_tg() with a scatter that depth does not explain: the exons of every gene but G001 are moved by exp(+-0.4)
fx_noisy <- function(...) {
  cts <- fx_tg(...); g <- unique(cts$gene); up <- g[seq_along(g) %% 2L == 0L]
  i <- cts$cls == "exon" & cts$gene != "G001"
  cts$tg[i] <- round(cts$tg[i] * exp(ifelse(cts$gene[i] %in% up, 0.4, -0.4)))
  cts
}

## ---- exonly_genes --------------------------------------------------------------------------------

test_that("exonly_genes adds up the four counts and gives the odds ratio with its interval", {
  cts <- data.frame(gene = rep(c("GeneB", "GeneA"), each = 3L), id = rep(c("E1", "I1", "E2"), 2L), cls = rep(c("exon", "intron", "exon"), 2L),
                    bp = rep(c(800L, 3000L, 100L), 2L), ctrl = c(200L, 1000L, 100L, 50L, 900L, 0L), tg = c(700L, 1200L, 200L, 49L, 880L, 0L))
  g <- exonly_genes(cts, calibrate = FALSE)
  expect_equal(g$gene, c("GeneB", "GeneA"))                                # in the order of the counts, not of the alphabet
  expect_equal(unlist(g[1, c("exon_ctrl", "intron_ctrl", "exon_tg", "intron_tg", "exon_bp")], use.names = FALSE), c(300, 1000, 900, 1200, 900))
  se <- sqrt(1 / 300 + 1 / 1000 + 1 / 900 + 1 / 1200); expect_equal(c(g$odds_ratio[1], g$se[1]), c(2.5, se), tolerance = 1e-14)
  expect_equal(c(g$lo[1], g$hi[1]), 2.5 * exp(c(-1.96, 1.96) * se), tolerance = 1e-14)      # the tables use 1.96, not qnorm(0.975)
  ## all four counts must reach min_cuts (100); GeneA has 50 and 49 exonic cut sites
  expect_identical(g$powered, c(TRUE, FALSE)); expect_equal(g$exon_tg[2], 49)
})

test_that("the integer overflow that moves the calibration cannot happen", {
  # 370,000 * 150,000 does not fit an integer: R would return NA, and the gene would be lost from the calibration
  cts <- data.frame(
    gene = rep("Gm10800like", 3L), id = c("E1", "I1", "E2"),
    cls = c("exon", "intron", "exon"), bp = c(100L, 100L, 100L),
    ctrl = c(200000L, 150000L, 100000L), tg = c(250000L, 180000L, 120000L),
    stringsAsFactors = FALSE)
  expect_true(is.integer(cts$ctrl))
  expect_true(is.na(suppressWarnings(370000L * 150000L)))     # what integer columns would give
  g <- exonly_genes(cts, calibrate = FALSE)
  expect_false(is.na(g$odds_ratio))
  expect_equal(g$odds_ratio, (370000 * 150000) / (180000 * 300000), tolerance = 1e-12)
  expect_true(is.double(g$exon_tg))
})

test_that("exonly_genes names what is wrong rather than returning a number", {
  ok <- fx_counts(6L)
  expect_error(exonly_genes(ok[, c("gene", "ctrl", "tg")]), "missing the column")
  bad <- ok; bad$cls[2] <- "Intron"
  expect_error(exonly_genes(bad), "exactly .*exon.*intron")
  bad <- ok; bad$gene <- factor(bad$gene)
  expect_error(exonly_genes(bad), "must be character")
  bad <- ok; bad$ctrl[1] <- NA_integer_
  expect_error(exonly_genes(bad), "NA values")
  bad <- ok; bad$tg[1] <- -1L
  expect_error(exonly_genes(bad), "negative")
  expect_error(exonly_genes(rbind(ok, ok)), "duplicated gene/id")
  bins <- data.frame(gene = c("A", "B", "C"), bin = 1:3, wt = 1L, ko = 1L)
  expect_error(exonly_genes(bins), "BIN table")
  agg <- data.frame(gene = "A", exon_ctrl = 1, intron_ctrl = 1, exon_tg = 1, intron_tg = 1,
                    cls = "exon", ctrl = 1, tg = 1, stringsAsFactors = FALSE)
  expect_error(exonly_genes(agg), "per-GENE table")
  expect_error(exonly_genes(ok, min_cuts = 0), "min_cuts must be")
  expect_error(exonly_genes(ok, k_interval = c(1.96, 2)), "one positive number")
})

test_that("a panel too small to calibrate gets z = NA and a message, not an error", {
  cts <- fx_counts(30L)
  expect_message(g <- exonly_genes(cts), "fewer than the 240")
  expect_true(all(is.na(g$z)))
  expect_false(any(is.na(g$odds_ratio)))              # the odds ratios are still given
  expect_error(exonly_genes(cts, calibrate = TRUE), "needs many genes")
  g2 <- suppressMessages(exonly_genes(cts, calibrate = FALSE))
  expect_true(all(is.na(g2$z)))
  expect_null(attr(g2, "exonly_calibration"))
})

test_that("z is NA for every gene that is not testable", {
  cts <- fx_counts(300L)
  cts$ctrl[cts$gene == "G300"] <- 5L                  # one gene below the threshold
  cts$tg[cts$gene == "G300"] <- 5L
  g <- exonly_genes(cts)
  expect_false(g$powered[g$gene == "G300"])
  expect_true(is.na(g$z[g$gene == "G300"]))
  expect_equal(sum(is.na(g$z)), sum(!g$powered))
})

test_that("the contig label is carried, never derived", {
  cts <- fx_counts(6L)
  g <- exonly_genes(cts, calibrate = FALSE)
  expect_true(all(is.na(g$chrom)))                    # no contig given: unknown
  m <- stats::setNames(paste0("chr", seq_len(6L)), sprintf("G%03d", seq_len(6L)))
  g2 <- exonly_genes(cts, contig = m, calibrate = FALSE)
  expect_equal(g2$chrom, paste0("chr", seq_len(6L)))
  ft <- data.frame(gene = sprintf("G%03d", seq_len(6L)), seqn = "11", stringsAsFactors = FALSE)
  expect_equal(exonly_genes(cts, contig = ft, calibrate = FALSE)$chrom, rep("11", 6L))
  dup <- data.frame(gene = c("G001", "G001"), seqn = c("1", "2"), stringsAsFactors = FALSE)
  expect_error(exonly_genes(cts, contig = dup, calibrate = FALSE), "more than one")
  expect_error(exonly_genes(cts, contig = 1:6, calibrate = FALSE), "must be NULL")
})

## ---- the transgene screen ------------------------------------------------------------------------

test_that("the transgene screen finds a planted transgene and reports it blind", {
  cts <- fx_tg(300L)
  s <- exonly_screen_transgene(cts)
  expect_s3_class(s, "exonly_screen")
  expect_identical(names(s), c("result", "genes", "calibration", "joined", "fragments", "features"))
  r <- s$result
  expect_equal(nrow(r), 10L); expect_equal(r$rank, 1:10)
  expect_equal(r$gene[1], "G001")                     # the planted gene ranks first and is the one call
  expect_equal(r$verdict, c("TRANSGENE", rep("not detected", 9L)))
  expect_true(all(diff(r$z) <= 0))
  # step 1 is the ranking of exonly_genes()
  g <- exonly_genes(cts); g <- g[order(-g$z)][1:10]
  expect_equal(r$gene, g$gene); expect_equal(r$z, g$z); expect_equal(r$odds_ratio, g$odds_ratio)
  # step 2: fragments that join two exons across 1,500 bp of intron count, those across 100 bp are undecided
  expect_equal(c(r$joined_ctrl[1], r$exonic_ctrl[1], r$joined_tg[1], r$exonic_tg[1]), c(0L, 200L, 80L, 300L))
  expect_equal(c(r$undecided_ctrl[1], r$undecided_tg[1]), c(3L, 3L))
  expect_true(all(r$long_intron))
  m <- attr(s, "exonly_screen")
  expect_equal(m$limit, 499L); expect_true(m$comparable); expect_lte(m$A, m$max_excess)
  expect_equal(m$tested, 300L)
  s2 <- exonly_screen_transgene(cts, truth = "G001")
  expect_equal(s2$result, r)
  # the fragments can be passed beside a count table that has lost them
  plain <- cts; attr(plain, "exonly_pairs") <- NULL
  expect_equal(exonly_screen_transgene(plain, exon_pairs = attr(cts, "exonly_pairs"))$result, r)
})

test_that("a call needs both tests, and the ranking alone is not a call", {
  # the odds ratio is up and no fragment joins two exons: ranked first, not called
  a <- exonly_screen_transgene(fx_tg(300L, hit = character()))
  expect_equal(a$result$gene[1], "G001"); expect_true(all(a$result$verdict == "not detected"))
  # the control has exon-joining fragments too, as with a natural copy without introns: not called
  b <- exonly_screen_transgene(fx_tg(300L, in_control = 70L))
  expect_lt(b$result$p_background[1], 1e-6); expect_gt(b$result$p_control[1], 0.01)
  expect_equal(b$result$verdict[1], "not detected")
  # exon-joining fragments in a gene that step 1 did not pass on: listed in $joined, not called
  d <- exonly_screen_transgene(fx_tg(300L, hit = c("G001", "G150")))
  expect_false("G150" %in% d$result$gene)
  expect_lt(d$joined$p_background[d$joined$gene == "G150"], 1e-6)
  expect_true(all(exonly_screen_transgene(fx_tg(300L), p_control = 1e-20)$result$verdict == "not detected"))
})

test_that("the excess scatter decides what the absence of a call means, and not the call", {
  s <- exonly_screen_transgene(fx_noisy(300L, fold = 12))
  m <- attr(s, "exonly_screen")
  expect_gt(m$A, 0.15); expect_false(m$comparable)
  expect_equal(s$result$gene[1], "G001")
  expect_equal(s$result$verdict, c("TRANSGENE", rep("no conclusion", 9L)))
  expect_output(print(s), "NOT comparable")
  n <- exonly_screen_transgene(fx_noisy(300L, hit = character()))
  expect_true(all(n$result$verdict == "no conclusion"))
  expect_output(print(n), "no gene called, and no conclusion")
  expect_true(all(exonly_screen_transgene(fx_noisy(300L, hit = character()), max_excess = 1)$result$verdict == "not detected"))
})

test_that("a gene whose introns are all shorter than the limit is said to be out of reach", {
  cts <- fx_tg(300L); i <- cts$gene == "G001" & cts$cls == "intron"; cts$bp[i] <- c(200L, 100L)
  p <- attr(cts, "exonly_pairs")$pairs
  p$intron[p$gene == "G001" & p$to == "E2"] <- 200L; attr(cts, "exonly_pairs")$pairs <- p
  s <- exonly_screen_transgene(cts); r <- s$result
  expect_false(r$long_intron[1]); expect_equal(r$verdict[1], "not detected")
  expect_equal(c(r$joined_tg[1], r$undecided_tg[1]), c(0L, 83L))       # seen but undecided
  expect_output(print(s), "no intron long enough for step 2 in: G001")
})

test_that("exonly_joined gives the counts and the two tests as written", {
  p <- attr(fx_tg(300L), "exonly_pairs"); j <- exonly_joined(p)
  expect_equal(attr(j, "limit"), 499L); expect_equal(nrow(j), 300L)
  i <- match("G001", j$gene); K <- sum(j$joined_tg) - 80; M <- sum(j$exonic_tg) - 300
  expect_equal(j$p_background[i], min(1, 300 * stats::binom.test(80, 300, K / M, alternative = "greater")$p.value))
  expect_equal(j$p_control[i], stats::fisher.test(matrix(c(80, 220, 0, 200), 2), alternative = "greater")$p.value)
  # the limit is a quantile of the fragment lengths, or given
  expect_equal(attr(exonly_joined(p, length_quantile = 0.75), "limit"), 378L)
  k <- exonly_joined(p, limit = 100)
  expect_equal(k$joined_ctrl[i], 3L); expect_equal(k$undecided_ctrl[i], 0L)
  expect_true(all(exonly_joined(p, limit = 1501)$joined_tg == 0L))
  # a gene seen in one sample only is reported and not tested
  q <- p; q$pairs <- rbind(q$pairs, data.frame(gene = "G999", from = "E1", to = "E1", intron = 0L, ctrl = 0L, tg = 5L))
  jq <- exonly_joined(q)
  expect_true(is.na(jq$p_background[jq$gene == "G999"])); expect_equal(attr(jq, "tested"), 300L)
  expect_error(exonly_joined(p$pairs), "exon_pairs must be")
  expect_error(exonly_joined(p, length_quantile = 99), "between 0.5 and 1")
  expect_error(exonly_joined(p, limit = 0), "one length in bp")
})

test_that("a gene asked for is reported whatever its rank, and changes no call", {
  ## G150 has the exon-joining fragments of a transgene and an odds ratio like any other gene
  cts <- fx_tg(300L, hit = c("G001", "G150")); s0 <- exonly_screen_transgene(cts); r0 <- as.data.frame(s0$result)
  s <- exonly_screen_transgene(cts, gene = "G150"); r <- as.data.frame(s$result)
  expect_identical(names(r), names(r0)); expect_identical(nrow(r), 11L); expect_identical(r[1:10, ], r0)
  for (k in c("genes", "calibration", "joined")) expect_identical(s[[k]], s0[[k]], info = k)
  g <- as.data.frame(s$genes); g <- g[order(-g$z), ]; j <- as.data.frame(s$joined); j <- j[j$gene == "G150", ]
  expect_identical(r$gene[11], "G150"); expect_identical(r$rank[11], match("G150", g$gene)); expect_gt(r$rank[11], 10L)
  expect_identical(r$z[11], g$z[g$gene == "G150"]); expect_identical(r$odds_ratio[11], g$odds_ratio[g$gene == "G150"])
  expect_identical(unlist(r[11, c("joined_ctrl", "exonic_ctrl", "joined_tg", "exonic_tg", "p_background", "p_control")], use.names = FALSE),
                   unlist(j[, c("joined_ctrl", "exonic_ctrl", "joined_tg", "exonic_tg", "p_background", "p_control")], use.names = FALSE))
  ## it passes both tests of step 2 and is not called, because step 1 did not pass it on
  expect_lt(r$p_background[11], 1e-6); expect_lt(r$p_control[11], 0.01); expect_identical(r$verdict[11], "not detected")
  expect_true("G150" %in% s$fragments$gene); expect_true("G150" %in% s$features$gene)
  expect_output(print(s), sprintf("G150 (gene of interest): rank %d, outside the 10 candidates of step 1; exon-joining 80 of 300, control 0 of 200: not detected", r$rank[11]), fixed = TRUE)
  ## a gene that is a candidate already adds no row, and NA asks for nothing
  for (q in list("G001", NA_character_)) expect_identical(as.data.frame(exonly_screen_transgene(cts, gene = q)$result), r0)
  expect_output(print(exonly_screen_transgene(cts, gene = "G001")), "G001 \\(gene of interest\\): rank 1; .*: TRANSGENE")
  expect_identical(exonly_screen_transgene(fx_noisy(300L, fold = 12), gene = "G150")$result$verdict[11], "no conclusion")
  low <- cts; i <- low$gene == "G299"; low$ctrl[i] <- pmin(low$ctrl[i], 20L)
  u <- exonly_screen_transgene(low, gene = "G299")
  expect_identical(nrow(u$result), 11L); expect_true(is.na(u$result$rank[11])); expect_identical(u$result$verdict[11], "not detected")
  expect_output(print(u), "G299 (gene of interest): not testable (a cut-site count below 100);", fixed = TRUE)
})

test_that("the transgene screen refuses what it cannot do", {
  cts <- fx_tg(300L)
  expect_error(exonly_screen_transgene(fx_counts(300L)), "exon_pairs = TRUE")
  noid <- cts[, setdiff(names(cts), "id")]; attr(noid, "exonly_pairs") <- attr(cts, "exonly_pairs")
  expect_error(exonly_screen_transgene(noid), "id and bp columns")
  expect_error(exonly_screen_transgene(cts, top = 1000L), "lower top")
  expect_error(exonly_screen_transgene(cts, top = 0), "top must be")
  expect_error(exonly_screen_transgene(cts, truth = "NotAGene"), "is not a gene of counts")
  expect_error(exonly_screen_transgene(cts, gene = "NotAGene"), "(is not a|must be the name of one) gene of counts")
  expect_error(exonly_screen_transgene(cts, gene = c("G001", "G002")), "(is not a|must be the name of one) gene of counts")
  expect_error(exonly_screen_transgene(cts, p_control = 5), "p_control must be")
  expect_error(exonly_screen_transgene(cts, max_excess = -1), "max_excess must be")
  expect_error(exonly_screen_transgene(fx_tg(30L)), "needs many genes")
  other <- attr(cts, "exonly_pairs"); other$pairs$gene[1] <- "Elsewhere"
  expect_error(exonly_screen_transgene(cts, exon_pairs = other), "not from one counting pass")
})

## ---- the knockout screen -------------------------------------------------------------------------
## fx_ko_sites(), in helper-exonly.R, is one contig of 31 genes with a deletion (G05), an open region of 4 kb that closed
## (GLONG) and a peak that closed (G20).

test_that("exonly_windows counts what a count site by site gives, whatever the chunks and the libraries", {
  x <- fx_ko_sites(); want <- fx_ko_windows(x); h <- fx_ko_files(x)
  w <- suppressMessages(exonly_windows(h$control, h$test, x$features))
  expect_identical(names(w), c("gene", "id", "exon_number", "seqn", "start", "end", "win_start", "win_end", "bp", "ctrl", "tg",
                               "rest_ctrl", "rest_tg", "bg_ctrl", "bg_tg"))
  expect_equal(as.data.frame(w), as.data.frame(want), ignore_attr = TRUE)
  expect_identical(attr(w, "exonly_track"), attr(want, "exonly_track"))
  m <- attr(w, "exonly_windows"); wm <- attr(want, "exonly_windows")
  for (k in names(wm)) expect_identical(m[[k]], wm[[k]], info = k)
  expect_identical(c(m$control[[1]]$name, m$test[[1]]$name), c("ctrl", "test"))
  ## the window is the exon with 150 bp on either side, its ends moved outward to the 25-bp grid
  g <- as.data.frame(w)[w$gene == "G05" & w$id == "E2", ]
  expect_identical(c(g$start, g$end, g$win_start, g$win_end, g$bp), c(54000L, 54149L, 53826L, 54300L, 475L))
  expect_identical(g$tg, 0)                                         # the planted deletion
  e <- as.data.frame(x$features); e <- e[e$cls == "exon", ]
  expect_identical(w$gene, e$gene); expect_identical(w$id, e$id); expect_identical(w$exon_number, e$exon_number)
  expect_identical(g$exon_number, 3L)                              # E2 is the transcript's third exon
  ## without exon_number in the feature table the windows have no number, and nothing else changes
  old <- as.data.frame(x$features)[, c("gene", "seqn", "id", "cls", "start", "end", "bp")]
  wo <- suppressMessages(exonly_windows(h$control, h$test, old))
  expect_true(all(is.na(wo$exon_number)))
  expect_equal(as.data.frame(wo)[, -3L], as.data.frame(w)[, -3L], ignore_attr = TRUE)
  ## without the barcodes of the handle the BC9 fragments are counted too
  all_c <- exonly_fragments(h$control$path, name = "ctrl"); all_t <- exonly_fragments(h$test$path, name = "test")
  wa <- suppressMessages(exonly_windows(all_c, all_t, x$features))
  expect_gt(sum(wa$ctrl), sum(w$ctrl)); expect_gt(sum(wa$rest_tg), sum(w$rest_tg))
  ## a chunk boundary inside a contig changes nothing
  br <- sort(unique(c(want$win_start - 1L, want$win_end)))
  scan <- function(y) exonly:::.exonly_window_scan(h$control, c("11" = "11"), list("11" = br), 100L, yield = y)
  a <- scan(1000000L); b <- scan(777L)
  expect_identical(a$cum, b$cum); expect_identical(a$track, b$track); expect_identical(a$last, b$last)
  ## a sample of two libraries is the sum of them
  hs <- fx_ko_files(x, split = TRUE)
  w2 <- suppressMessages(exonly_windows(hs$control, hs$test, x$features))
  expect_equal(as.data.frame(w2), as.data.frame(w), ignore_attr = TRUE)
  expect_identical(attr(w2, "exonly_track"), attr(w, "exonly_track"))
  expect_length(attr(w2, "exonly_windows")$control, 2L)
})

test_that("exonly_windows refuses what it cannot count, and leaves a missing contig out only when told to", {
  x <- fx_ko_sites(); h <- fx_ko_files(x); ft <- x$features
  expect_error(exonly_windows(1, h$test, ft), "exonly_fragments\\(\\) handle")
  expect_error(exonly_windows(h$control, list(), ft), "exonly_fragments\\(\\) handle")
  expect_error(exonly_windows(h$control, h$test, as.data.frame(ft)[, c("gene", "id")]), "needs the columns")
  expect_error(exonly_windows(h$control, h$test, ft[ft$cls == "intron", ]), "no exon rows")
  expect_error(suppressMessages(exonly_windows(h$control, h$test, ft, track = 30L)), "multiple of grid")
  expect_error(suppressMessages(exonly_windows(h$control, h$test, ft, background_bin = 250L)), "a multiple of track")
  expect_error(exonly_windows(h$control, h$test, ft, flank = -1), "flank must be")
  expect_error(exonly_windows(h$control, h$test, ft, grid = 0), "grid must be")
  ex <- as.data.frame(ft)[1:5, ]; ex$gene <- "Gother"; ex$seqn <- "12"
  f2 <- rbind(as.data.frame(ft), ex)
  expect_error(suppressMessages(exonly_windows(h$control, h$test, f2)), "not in the tabix index")
  suppressWarnings(expect_message(w <- exonly_windows(h$control, h$test, f2, missing_contigs = "drop"), "left out: 12"))
  expect_false("Gother" %in% w$gene)
  expect_identical(attr(w, "exonly_windows")$dropped_contigs, "12")
  expect_equal(as.data.frame(w), as.data.frame(fx_ko_windows(x)), ignore_attr = TRUE)
})

test_that("the knockout screen calls a deletion and a long stretch, and leaves a closed peak a candidate", {
  w <- fx_ko_windows(); k <- exonly_screen_knockout(w)
  expect_s3_class(k, "exonly_screen")
  expect_identical(names(k), c("result", "windows", "bins", "background"))
  ## the screen drops the genome-wide track, and the windows of the caller keep it
  expect_null(attr(k$windows, "exonly_track")); expect_false(is.null(attr(w, "exonly_track")))
  r <- as.data.frame(k$result); m <- attr(k, "exonly_screen")
  expect_identical(m$kind, "knockout")
  expect_identical(c(m$n_windows, m$n_windows_counted, m$n_genes), c(93L, 93L, 31L))
  expect_identical(c(m$n_step1, m$n_below), c(3L, 3L))
  expect_equal(m$depth, stats::median(w$rest_tg / w$rest_ctrl)); expect_equal(m$depth, 1.2, tolerance = 0.05)
  expect_identical(r$rank, 1:10); expect_false(is.unsorted(r$upper))
  expect_identical(r$gene[1:3], c("G05", "G20", "GLONG")); expect_identical(r$id[1:3], rep("E2", 3L))
  expect_identical(r$exon_number[1:3], c(3L, 3L, 4L)); expect_identical(m$exon_names, "transcript")
  expect_identical(r$step1, rep(c(TRUE, FALSE), c(3L, 7L)))
  expect_identical(r$verdict, c("KNOCKOUT", "candidate", "KNOCKOUT", rep("not detected", 7L)))
  ## G05, a deletion: the window is empty, and the stretch is the DNA that is gone
  expect_identical(r$tg[1], 0); expect_true(r$empty[1]); expect_false(r$long[1])
  del <- fx_ko_sites()$deleted
  expect_lte(r$stretch_from[1], del[1]); expect_gte(r$stretch_to[1], del[2] - 200L); expect_lt(r$stretch_bp[1], 1500L)
  ## G20, a peak of 650 bp that closed: the window still holds background, and the stretch is the peak
  expect_false(r$empty[2]); expect_false(r$long[2]); expect_gt(r$tg_vs_background[2], 0.6); expect_lte(r$stretch_bp[2], 800L)
  ## GLONG, an open region of 4 kb that closed: not empty, and long
  expect_false(r$empty[3]); expect_true(r$long[3]); expect_gt(r$tg_vs_background[3], 0.6); expect_gte(r$stretch_bp[3], 3800L)
  ## step 2 is not run for a gene that did not pass step 1
  expect_true(all(is.na(r$stretch_from[4:10]))); expect_identical(r$stretch_bp[4:10], rep(0L, 7L))
  ## when no gene passes it, the two tables of step 2 are empty and keep their columns
  k0 <- exonly_screen_knockout(w[!w$gene %in% c("G05", "G20", "GLONG")])
  expect_false(any(k0$result$step1)); expect_identical(unique(k0$result$verdict), "not detected")
  expect_identical(c(nrow(k0$bins), nrow(k0$background)), c(0L, 0L))
  expect_identical(names(k0$bins), names(k$bins)); expect_identical(names(k0$background), names(k$background))
  expect_setequal(unique(k$bins$gene), c("G05", "G20", "GLONG")); expect_setequal(unique(k$background$gene), c("G05", "G20", "GLONG"))
})

test_that("every number of the knockout screen is the one its definition gives", {
  w <- fx_ko_windows(); k <- exonly_screen_knockout(w)
  r <- as.data.frame(k$result); a <- as.data.frame(k$windows); n <- nrow(a)
  ## step 1, from the four counts of a window
  d <- a$rest_tg / a$rest_ctrl
  expect_equal(a$odds_ratio, ((a$tg + 0.5) / (a$rest_tg + 0.5)) / ((a$ctrl + 0.5) / (a$rest_ctrl + 0.5)))
  p <- stats::qbeta(1 - 0.025 / n, a$tg + 1, a$ctrl)
  expect_equal(a$upper, p / (1 - p) / d)
  expect_equal(a$p_adj, pmin(1, n * stats::pbinom(a$tg, a$tg + a$ctrl, 0.5 * d / (1 + 0.5 * d))))
  expect_identical(a$upper < 0.5, a$p_adj < 0.025)             # the limit and the adjusted P agree
  ## a gene is its window with the lowest limit, and the genes are ranked by it
  best <- tapply(a$upper, a$gene, min)
  best <- sort(as.vector(best))
  expect_equal(a$upper[!is.na(a$rank)][order(a$rank[!is.na(a$rank)])], best)
  expect_identical(sum(!is.na(a$rank)), length(best))
  expect_equal(r$upper, best[1:10])
  ## step 2, empty: the window against the cut sites expected from the background
  i <- match(paste(r$gene, r$id), paste(w$gene, w$id))
  expect_equal(r$expected, w$bp[i] * w$bg_tg[i])
  expect_equal(r$bg_hi, stats::qgamma(0.975, r$tg + 1) / r$expected)
  expect_equal(r$tg_vs_background, r$tg / r$expected); expect_equal(r$ctrl_vs_background, r$ctrl / w$bp[i] / w$bg_ctrl[i])
  expect_identical(r$empty, r$bg_hi < 0.5)
  ## the background is the median of 101 bins of 500 bp
  for (g in c("G05", "GLONG")) {
    b <- as.data.frame(k$background)[k$background$gene == g, ]; j <- which(w$gene == g & w$id == "E2")
    expect_identical(nrow(b), 101L); expect_identical(diff(b$bin_start), rep(500L, 100L))
    expect_equal(stats::median(b$ctrl) / 500, w$bg_ctrl[j]); expect_equal(stats::median(b$tg) / 500, w$bg_tg[j])
  }
  ## step 2, long: bins of 200 bp, low when they have 10 control cut sites and a ratio below one half
  tr <- attr(w, "exonly_track")
  for (g in c("G05", "G20", "GLONG")) {
    b <- as.data.frame(k$bins)[k$bins$gene == g, ]; j <- which(w$gene == g & w$id == "E2"); q <- r[r$gene == g, ]
    cnt <- function(v) vapply(b$bin_start, function(s) sum(v[s %/% 100L + 1:2]), 0)
    expect_equal(b$ctrl, cnt(tr$control[["11"]])); expect_equal(b$tg, cnt(tr$test[["11"]]))
    expect_equal(b$ratio, (b$tg + 0.5) / (b$ctrl + 0.5) / (w$bg_tg[j] / w$bg_ctrl[j]))
    expect_identical(b$low, b$ctrl >= 10 & b$ratio < 0.5)
    ## the stretch: all consecutive low bins around the lowest one that overlaps the window
    s <- which(b$in_stretch)
    expect_identical(s, min(s):max(s)); expect_true(all(b$low[s]))
    expect_false(isTRUE(b$low[min(s) - 1L])); expect_false(isTRUE(b$low[max(s) + 1L]))
    inw <- which(b$bin_start + 200L > w$start[j] - 150L & b$bin_start < w$end[j] + 150L & b$low)
    expect_true(inw[which.min(b$ratio[inw])] %in% s)
    expect_identical(c(q$stretch_from, q$stretch_to, q$stretch_bp), c(b$bin_start[min(s)], b$bin_start[max(s)] + 200L, 200L * length(s)))
    expect_equal(c(q$stretch_ctrl, q$stretch_tg), c(sum(b$ctrl[s]), sum(b$tg[s])))
    expect_identical(range(b$bin_start), c((w$start[j] - 150L - 6000L) %/% 200L * 200L, (w$end[j] + 150L + 6000L) %/% 200L * 200L))
  }
  expect_identical(r$long, r$stretch_bp >= 3000L)
})

test_that("zero cut sites in the test sample say nothing where the control has few", {
  ## 12 in the control and none in the test sample: the correction for the number of windows keeps the gene out
  w <- data.table::copy(fx_ko_windows())
  i <- which(w$gene == "G10" & w$id == "E1")
  data.table::set(w, i = i, j = "ctrl", value = 12); data.table::set(w, i = i, j = "tg", value = 0)
  k <- exonly_screen_knockout(w); a <- as.data.frame(k$windows); z <- a[a$gene == "G10" & a$id == "E1", ]
  expect_lt(z$odds_ratio, 0.1); expect_gt(z$upper, 0.5); expect_gt(z$p_adj, 0.025)
  expect_false("G10" %in% k$result$gene[k$result$step1])
  ## tested alone, the same counts would pass
  p1 <- stats::qbeta(1 - 0.025, 1, 12); expect_lt(p1 / (1 - p1) / (z$rest_tg / z$rest_ctrl), 0.5)
})

test_that("the settings of the knockout screen do what they say", {
  w <- fx_ko_windows(); k <- exonly_screen_knockout(w)
  ## GLONG is third, so top = 2 leaves it out
  k2 <- exonly_screen_knockout(w, top = 2L)
  expect_identical(k2$result$gene, c("G05", "G20")); expect_identical(attr(k2, "exonly_screen")$n_step1, 2L)
  ## a stretch of 4 kb is not long when 5 kb is asked for
  k5 <- exonly_screen_knockout(w, long = 5000)
  expect_identical(k5$result$verdict[1:3], c("KNOCKOUT", "candidate", "candidate"))
  ## only GLONG has 5,000 cut sites outside its windows, so the other genes are compared with the DNA beside them;
  ## G01, at the start of the contig, has fewer than 10,000 there and is not tested
  kr <- exonly_screen_knockout(w, min_rest = 5000); mr <- attr(kr, "exonly_screen")
  expect_identical(unique(kr$windows$gene[kr$windows$reference == "gene"]), "GLONG")
  expect_identical(c(mr$n_windows, mr$n_genes_nearby, mr$n_genes_untested), c(93L, 30L, 0L))
  kr <- exonly_screen_knockout(w, min_rest = 10000); mr <- attr(kr, "exonly_screen")
  expect_false("G01" %in% kr$windows$gene); expect_gte(mr$n_genes_untested, 1L); expect_identical(mr$n_windows_counted, 93L)
  expect_identical(mr$n_genes + mr$n_genes_untested, 31L); expect_lt(mr$n_windows, 93L)
  ## skip: the Y chromosome is left out by default, with or without the prefix
  wy <- data.table::copy(w); data.table::set(wy, i = which(wy$gene == "G05"), j = "seqn", value = "chrY")
  ky <- exonly_screen_knockout(wy)
  expect_false("G05" %in% ky$windows$gene); expect_identical(attr(ky, "exonly_screen")$n_windows, 90L)
  expect_true("G05" %in% exonly_screen_knockout(w, skip = character(0))$result$gene)
  ## the gene asked for is reported whatever its rank, and called only if it passes step 1
  kg <- exonly_screen_knockout(w, gene = "G30"); rg <- as.data.frame(kg$result)
  expect_identical(nrow(rg), 11L); expect_identical(rg$gene[11], "G30"); expect_gt(rg$rank[11], 10L)
  expect_false(rg$step1[11]); expect_identical(rg$verdict[11], "not detected")
  expect_true("G30" %in% kg$bins$gene); expect_true("G30" %in% kg$background$gene)
  expect_equal(rg[1:10, ], as.data.frame(k$result))
  expect_identical(nrow(exonly_screen_knockout(w, gene = "G05")$result), 10L)      # it is among the ten already
  expect_identical(nrow(exonly_screen_knockout(w, gene = NA_character_)$result), 10L)
  ## truth is recorded and read by no step
  kt <- exonly_screen_knockout(w, truth = "G05")
  expect_identical(attr(kt, "exonly_screen")$truth, "G05")
  for (nm in names(k)) expect_equal(as.data.frame(kt[[nm]]), as.data.frame(k[[nm]]), info = nm)
})

test_that("the knockout screen refuses what it cannot answer", {
  w <- fx_ko_windows()
  expect_error(exonly_screen_knockout(1), "must be what exonly_windows\\(\\) returned")
  expect_error(exonly_screen_knockout(as.data.frame(w)[, -1]), "lacks gene")
  f <- tempfile(fileext = ".csv"); on.exit(unlink(f), add = TRUE)
  data.table::fwrite(w, f)
  expect_error(exonly_screen_knockout(data.table::fread(f)), "has lost the track")
  expect_error(exonly_screen_knockout(w, bin = 250L), "multiple of the width the track was kept at")
  expect_error(exonly_screen_knockout(w, top = 0), "top must be")
  expect_error(exonly_screen_knockout(w, half = 1), "half must be")
  expect_error(exonly_screen_knockout(w, conf = 0), "conf must be")
  expect_error(exonly_screen_knockout(w, long = 0), "long must be")
  expect_error(exonly_screen_knockout(w, gene = "NotAGene"), "is not a gene of windows")
  expect_error(exonly_screen_knockout(w, truth = c("G05", "G20")), "truth must be the name of one gene")
  expect_error(exonly_screen_knockout(w, skip = 11), "skip must be contig names")
  expect_error(exonly_screen_knockout(w, min_rest = 1e9), "no window is left to test")
  expect_error(exonly_screen_knockout(w, skip = "11"), "no window is left to test")
  expect_error(exonly_screen_knockout(w, min_rest = 10000, gene = "G01"), "has no window that can be tested")
})

## The fixture without the cut sites of the test sample from 1 kb before a gene to 1 kb after it.
fx_ko_erased <- function(gene, pad = 1000L) {
  w <- data.table::copy(fx_ko_windows()); tr <- attr(fx_ko_windows(), "exonly_track"); i <- which(w$gene == gene)
  span <- c(min(w$win_start[i]) - pad, max(w$win_end[i]) + pad)
  b <- ((span[1] - 1L) %/% 100L + 1L):(span[2] %/% 100L); tr$test[["11"]][b] <- 0L
  data.table::set(w, i = i, j = "tg", value = 0); data.table::set(w, i = i, j = "rest_tg", value = 0)
  data.table::setattr(w, "exonly_track", tr); data.table::setattr(w, "exonly_windows", attr(fx_ko_windows(), "exonly_windows"))
  list(w = w, gone = c((min(b) - 1L) * 100L, max(b) * 100L))              # positions gone[1] + 1 to gone[2]
}

test_that("a gene deleted whole is compared with the DNA beside it, and called", {
  x <- fx_ko_sites(); pos <- function(f) { f <- f[f$bc != "BC9", ]; c(f$start + 1L, f$end) }
  k0 <- exonly_screen_knockout(fx_ko_windows())
  expect_identical(unique(k0$windows$reference), "gene")
  expect_equal(k0$windows$ref_ctrl, k0$windows$rest_ctrl); expect_equal(k0$windows$ref_tg, k0$windows$rest_tg)
  ## G12 in the middle of the contig; G01, whose left side ends at the start of the contig
  for (g in c("G12", "G01")) {
    e <- fx_ko_erased(g); k <- exonly_screen_knockout(e$w); m <- attr(k, "exonly_screen")
    r <- as.data.frame(k$result)[k$result$gene == g, ]; a <- as.data.frame(k$windows)
    expect_identical(r$verdict, "KNOCKOUT", info = g); expect_true(r$empty); expect_true(r$long)
    expect_identical(c(r$reference, m$n_genes_nearby, m$n_genes_untested), c("nearby", "1", "0"))
    expect_identical(c(r$rest_tg, r$tg), c(0, 0)); expect_gt(r$rest_ctrl, 100)   # the counts of the gene itself are kept
    ## the reference: the cut sites within 25 kb before and after the gene, on the bins of the track
    pc <- pos(x$ctrl); pk <- pos(x$test); pk <- pk[!(pk > e$gone[1] & pk <= e$gone[2])]; j <- e$w$gene == g
    lo <- (min(e$w$win_start[j]) - 1L) %/% 100L * 100L; hi <- -(-max(e$w$win_end[j]) %/% 100L) * 100L
    beside <- function(p) sum(p > lo - 25000L & p <= lo) + sum(p > hi & p <= hi + 25000L)
    expect_equal(c(r$ref_ctrl, r$ref_tg), c(beside(pc), beside(pk)))
    p <- stats::qbeta(1 - 0.025 / nrow(a), r$tg + 1, r$ctrl)
    expect_equal(r$odds_ratio, ((r$tg + 0.5) / (r$ref_tg + 0.5)) / ((r$ctrl + 0.5) / (r$ref_ctrl + 0.5)))
    expect_equal(r$upper, p / (1 - p) / (r$ref_tg / r$ref_ctrl))
    ## the background: the median bin of the same DNA, none of it in the gene
    b <- as.data.frame(k$background)[k$background$gene == g, ]
    expect_true(all(b$bin_start + 500L <= lo + 100L | b$bin_start >= hi - 100L)); expect_true(all(b$bin_start >= lo - 25500L & b$bin_start <= hi + 25500L))
    expect_equal(b$tg, vapply(b$bin_start, function(s) sum(pk > s & pk <= s + 500L), 0))
    expect_equal(r$expected, r$bp * stats::median(b$tg) / 500)
    ## the other genes are judged as before
    z <- merge(a[a$gene != g, ], as.data.frame(k0$windows), by = c("gene", "id"))
    expect_identical(unique(z$reference.x), "gene"); expect_equal(z$upper.x, z$upper.y); expect_equal(z$bg_tg.x, z$bg_tg.y)
    expect_setequal(k$result$gene[k$result$verdict == "KNOCKOUT"], c(g, "G05", "GLONG"))
  }
  out <- paste(utils::capture.output(print(k)), collapse = "\n")
  expect_match(out, "compared with the DNA within 25,000 bp of the gene, the rest of it holding fewer than 100 cut sites: 1 gene\n")
  expect_match(out, "KNOCKOUT: G01"); expect_no_match(out, "not tested")
})

test_that("the figures and the report of a gene deleted whole say what it was compared with", {
  skip_if_not_installed("ragg")
  k <- exonly_screen_knockout(fx_ko_erased("G12")$w); f <- exonly_screen_figures(k, res = 150, quiet = TRUE)
  txt <- function(fig) { grDevices::pdf(NULL); on.exit(grDevices::dev.off()); g <- grid::grid.force(fig$grob); out <- character()
    walk <- function(o) { if (!is.null(o$label)) out <<- c(out, vapply(as.list(o$label), function(l) if (is.character(l)) l else paste(deparse(l), collapse = ""), "")); for (ch in o$children) walk(ch) }
    walk(g); out }
  expect_true("Nearby DNA" %in% txt(f$knockout_exons_G12)); expect_true("Rest of gene" %in% txt(f$knockout_exons_G05))
  expect_true("Distance from the gene (kb)" %in% txt(f$knockout_background_G12))
  expect_true("Distance from the window (kb)" %in% txt(f$knockout_background_G05))
  p1 <- txt(exonly_screen_report(k, figures = f, quiet = TRUE)[[1L]])
  expect_true(any(grepl("^Reference: DNA within 25,000 bp of the gene", p1)))
  expect_true(any(grepl("because the rest of the gene contains fewer than 100 cut sites in at least one sample", p1)))
  ## the dagger is plain text: in an expression, a session that is not UTF-8 would write it as <U+2020>
  expect_true("\u2020" %in% p1)
  ## a screen saved without the columns of the reference is still drawn
  old <- exonly_screen_knockout(fx_ko_windows()); for (nm in c("result", "windows")) old[[nm]] <- old[[nm]][, !c("reference", "ref_ctrl", "ref_tg")]
  g <- exonly_screen_figures(old, res = 150, quiet = TRUE); expect_true("Rest of gene" %in% txt(g$knockout_exons_G05))
  expect_length(exonly_screen_report(old, figures = g, quiet = TRUE), length(exonly_screen_report(exonly_screen_knockout(fx_ko_windows()), res = 150, quiet = TRUE)))
})

## ---- from fragment files --------------------------------------------------------------------------

## A bgzipped and tabix-indexed file of six fragments.
fx_fragments <- function(which = c("ctrl", "test")) {
  which <- match.arg(which)
  ln <- function(s0, e, bc) paste("11", s0, e, bc, 1L, sep = "\t")
  lines <- if (which == "ctrl")
    c(ln(99, 200, "BC1"), ln(299, 450, "BC1"), ln(999, 1100, "BC2"),
      ln(1299, 1400, "BC1"), ln(1599, 1700, "BC2"),
      ln(1599, 1700, "BC9"))        # a barcode outside the set, not counted
  else
    c(ln(99, 200, "BC1"), ln(99, 200, "BC2"), ln(299, 450, "BC1"),
      ln(999, 1100, "BC2"), ln(1299, 1400, "BC1"), ln(1599, 1700, "BC2"))
  f <- tempfile(fileext = ".tsv")
  writeLines(lines, f)
  gz <- Rsamtools::bgzip(f, overwrite = TRUE)
  Rsamtools::indexTabix(gz, format = "bed")
  exonly_fragments(gz, barcodes = c("BC1", "BC2"), name = which)
}

test_that("a library says whose data it is, and public data must be named by its accession", {
  skip_if_not_installed("Rsamtools")
  h <- fx_fragments("ctrl"); f <- h$path
  expect_null(h$origin); expect_null(h$accession)
  own <- exonly_fragments(f, name = "mine", origin = "own")
  expect_identical(own$origin, "own"); expect_null(own$accession)
  pub <- exonly_fragments(f, name = "theirs", origin = "public", accession = " GSE000000, GSM0000001 ")
  expect_identical(c(pub$origin, pub$accession), c("public", "GSE000000, GSM0000001"))
  expect_identical(exonly_fragments(f, origin = "own", accession = "GSE000001")$accession, "GSE000001")   # own data that were deposited
  expect_error(exonly_fragments(f, origin = "public"), "needs the accession")
  expect_error(exonly_fragments(f, origin = "lab"), "must be \"own\"")
  expect_error(exonly_fragments(f, origin = c("own", "public")), "must be \"own\"")
  expect_error(exonly_fragments(f, origin = "own", accession = c("a", "b")), "accession must be one string")
  expect_error(exonly_fragments(f, origin = "own", accession = "  "), "accession must be one string")
  expect_match(paste(utils::capture.output(print(pub)), collapse = "\n"), "origin : public data   accession GSE000000, GSM0000001")
  expect_match(paste(utils::capture.output(print(h)), collapse = "\n"), "origin : not stated")
  ## the origin changes no count, and is kept with the counts
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  own <- exonly_fragments(fx_fragments("test")$path, name = "mine", origin = "own"); a <- exonly_counts(pub, own, ft); b <- exonly_counts(exonly_fragments(f, name = "y"), exonly_fragments(own$path, name = "x"), ft)
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
  cm <- attr(a, "exonly_count")
  expect_identical(c(cm$control$origin, cm$control$accession, cm$test$origin), c("public", "GSE000000, GSM0000001", "own"))
  expect_true(is.na(cm$test$accession))
})

test_that("the counting layer still works, on a fragment file built here", {
  skip_if_not_installed("Rsamtools")
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  cts <- as.data.frame(exonly_counts(fx_fragments("ctrl"), fx_fragments("test"), ft))
  expect_equal(names(cts), c("gene", "id", "cls", "bp", "ctrl", "tg"))
  expect_equal(cts$gene, c(rep("G_two", 5L), rep("G_one", 3L)))
  expect_equal(cts$id, c("E1", "I1", "E2", "I2", "E3", "E1", "I1", "E2"))
  # a fragment has two cut sites, start + 1 and end; without the BC9 fragment E3 of G_two has 2 and not 4
  expect_equal(cts$ctrl, c(2L, 0L, 2L, 0L, 2L, 2L, 1L, 1L))
  expect_equal(cts$tg,   c(2L, 0L, 2L, 0L, 2L, 4L, 1L, 1L))
  g <- as.data.frame(exonly_genes(cts, min_cuts = 1L, calibrate = FALSE))
  i <- match("G_one", g$gene)
  expect_equal(c(g$exon_ctrl[i], g$intron_ctrl[i], g$exon_tg[i], g$intron_tg[i]), c(3, 1, 5, 1))
  expect_equal(g$odds_ratio[i], (5 * 1) / (1 * 3), tolerance = 1e-12)
})

test_that("the exon-joining tally equals a fragment-by-fragment count, and changes no other number", {
  skip_if_not_installed("Rsamtools")
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  set.seed(4); d <- tempfile("pairs-"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  lib <- function(name, n) {                          # random fragments over both genes and past their ends
    s <- sort(sample(50:1750, n, replace = TRUE)); e <- s + sample(20:600, n, replace = TRUE)
    f <- data.frame("11", s, e, sample(c("BC1", "BC2", "BC9"), n, replace = TRUE), 1L)
    p <- file.path(d, paste0(name, ".tsv")); utils::write.table(f, p, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    gz <- Rsamtools::bgzip(p, paste0(p, ".gz")); Rsamtools::indexTabix(gz, format = "bed")
    list(h = exonly_fragments(gz, barcodes = c("BC1", "BC2"), name = name), f = f[f[[4]] != "BC9", ])
  }
  a <- lib("ctrl", 400L); b <- lib("test", 700L)
  z <- exonly_counts(a$h, b$h, ft, exon_pairs = TRUE); ep <- attr(z, "exonly_pairs")
  expect_equal(as.data.frame(z), as.data.frame(exonly_counts(a$h, b$h, ft)), ignore_attr = TRUE)
  expect_null(attr(exonly_counts(a$h, b$h, ft), "exonly_pairs"))
  brute <- function(f) do.call(rbind, lapply(unique(ft$gene), function(g) {
    w <- as.data.frame(ft)[ft$gene == g, ]; w <- w[order(w$start), ]
    at <- function(p) { i <- which(w$start <= p & w$end >= p); if (length(i) && w$cls[i] == "exon") i else NA }
    i <- vapply(f[[2]] + 1, at, 0L); j <- vapply(f[[3]], at, 0L); k <- which(!is.na(i) & !is.na(j))
    data.frame(gene = rep(g, length(k)), from = w$id[i[k]], to = w$id[j[k]],
               intron = vapply(k, function(q) sum((w$end - w$start + 1)[seq_len(nrow(w)) > i[q] & seq_len(nrow(w)) < j[q] & w$cls != "exon"]), 0))
  }))
  key <- function(x) paste(x$gene, x$from, x$to, x$intron)
  for (v in list(list(a$f, "ctrl"), list(b$f, "tg"))) {
    want <- table(key(brute(v[[1]]))); got <- as.data.frame(ep$pairs); got <- got[got[[v[[2]]]] > 0, ]
    expect_equal(stats::setNames(got[[v[[2]]]], key(got))[names(want)], stats::setNames(as.integer(want), names(want)))
    expect_equal(nrow(got), length(want))
  }
  # every fragment that overlaps a gene is in the length table, once for each gene it overlaps
  sp <- as.data.frame(ft)
  lo <- tapply(sp$start, sp$gene, min); hi <- tapply(sp$end, sp$gene, max)
  n <- sum(vapply(names(lo), function(g) sum(a$f[[3]] >= lo[[g]] & a$f[[2]] + 1 <= hi[[g]]), 0))
  expect_equal(sum(ep$lengths$ctrl), n)
  expect_error(exonly_counts(a$h, b$h, ft, exon_pairs = NA), "single TRUE or FALSE")
})

## ---- exonly_defaults -----------------------------------------------------------------------------

test_that("exonly_defaults says of every setting whether it was fixed before or after known pairs were seen", {
  ko <- exonly_defaults("knockout")
  expect_setequal(ko$parameter[ko$status == "amended"],
                  c("flank", "near", "background_bin", "long", "stretch_bin", "stretch_min_cuts"))
  expect_setequal(ko$parameter[ko$status == "pre-specified"], c("min_rest", "half", "conf", "top_k"))
  dk <- function(p) exonly:::.exonly_default("knockout", p)
  expect_equal(c(dk("flank"), dk("grid"), dk("min_rest"), dk("half"), dk("conf"), dk("top_k")), c(150, 25, 100, 0.5, 0.95, 10))
  expect_equal(c(dk("near"), dk("background_bin"), dk("long"), dk("stretch_bin"), dk("stretch_min_cuts"), dk("stretch_reach"), dk("track_bin")),
               c(25000, 500, 3000, 200, 10, 6000, 100))
  tg <- exonly_defaults("transgene")
  expect_setequal(tg$parameter[tg$status == "amended"], c("max_excess", "length_quantile", "p_background", "p_control"))
  dv <- function(p) exonly:::.exonly_default("transgene", p)
  expect_equal(c(dv("top_k"), dv("max_excess"), dv("length_quantile"), dv("p_background"), dv("p_control")),
               c(10, 0.15, 0.99, 0.05, 0.01))
  for (d in list(ko, tg)) {
    expect_true(all(nchar(d$reason) > 40))
    expect_true(all(c("parameter", "value", "status", "reason") %in% names(d)))
    expect_true(all(d$status %in% c("pre-specified", "amended", "structural")))
  }
  expect_error(exonly_defaults("nope"))
})

test_that("every setting of the two screens has a row in exonly_defaults", {
  tg <- exonly_defaults("transgene")$parameter
  expect_setequal(tg, c("min_cuts", "n_windows", "top_k", "max_excess", "length_quantile", "p_background",
                        "p_control", "z_interval"))
  expect_setequal(exonly_defaults("knockout")$parameter,
                  c("flank", "grid", "min_rest", "half", "conf", "top_k", "near", "background_bin", "long",
                    "stretch_bin", "stretch_min_cuts", "stretch_reach", "track_bin"))
})

test_that("no default of a method setting is written as a literal", {
  # a value typed into a signature, instead of taken from exonly_defaults(), fails here
  want <- list(
    exonly_screen_transgene = c("top", "min_cuts", "n_windows", "max_excess", "length_quantile",
                                "p_background", "p_control", "k_interval"),
    exonly_joined           = c("length_quantile"),
    exonly_windows          = c("flank", "grid", "near", "background_bin", "track"),
    exonly_screen_knockout  = c("top", "half", "conf", "min_rest", "long", "bin", "min_cuts", "reach"),
    exonly_genes            = c("min_cuts", "n_windows", "k_interval"))
  for (fn in names(want)) {
    f <- formals(get(fn, envir = asNamespace("exonly")))
    for (a in want[[fn]])
      expect_match(paste(deparse(f[[a]]), collapse = ""), "exonly_default",
                   info = paste(fn, a))
  }
})

test_that("the rendered defaults and the values the screens record are the same numbers", {
  tg <- exonly_defaults("transgene")
  v <- function(d, p) d$value[match(p, d$parameter)]
  m <- attr(exonly_screen_transgene(fx_tg(300L)), "exonly_screen")
  expect_equal(as.character(m$top), v(tg, "top_k"))
  expect_equal(as.character(m$min_cuts), v(tg, "min_cuts"))
  expect_equal(as.character(m$n_windows), v(tg, "n_windows"))
  expect_equal(as.character(m$max_excess), v(tg, "max_excess"))
  expect_equal(as.character(m$length_quantile), v(tg, "length_quantile"))
  expect_equal(as.character(m$p_control), v(tg, "p_control"))
  expect_match(v(tg, "p_background"), paste0("^", m$p_background, ","))
  ko <- exonly_defaults("knockout")
  mk <- attr(exonly_screen_knockout(fx_ko_windows()), "exonly_screen")
  num <- function(x) format(x, big.mark = ",", trim = TRUE)
  expect_equal(num(mk$top), v(ko, "top_k")); expect_equal(num(mk$half), v(ko, "half"))
  expect_equal(num(mk$min_rest), v(ko, "min_rest")); expect_equal(num(mk$long), v(ko, "long"))
  expect_equal(num(mk$bin), v(ko, "stretch_bin")); expect_equal(num(mk$min_cuts), v(ko, "stretch_min_cuts"))
  expect_equal(num(mk$reach), v(ko, "stretch_reach")); expect_match(v(ko, "conf"), paste0("^", mk$conf, ","))
  expect_equal(num(mk$flank), v(ko, "flank")); expect_equal(num(mk$grid), v(ko, "grid"))
  expect_equal(num(mk$near), v(ko, "near")); expect_equal(num(mk$background_bin), v(ko, "background_bin"))
  expect_equal(num(mk$track), v(ko, "track_bin"))
})

## ---- exonly_write --------------------------------------------------------------------------------

test_that("exonly_write writes the tables of a transgene screen with their columns in order", {
  s <- exonly_screen_transgene(fx_tg(300L), truth = "G001")
  d <- file.path(tempdir(), paste0("exonly_w_", as.integer(stats::runif(1, 1, 1e8))))
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- exonly_write(s, d, prefix = "screen_", files = c(all_genes = "my_genes.csv"))
  expect_equal(sort(basename(unname(p))),
               sort(c("my_genes.csv", "screen_calibration.csv", "screen_result.csv",
                      "screen_joined.csv", "screen_fragments.csv")))
  expect_true(all(file.exists(p)))
  cal <- data.table::fread(p[["calibration"]])
  expect_equal(names(cal), c("win", "n", "se_mid", "sdL"))
  expect_equal(cal$win, 1:12)
  ag <- data.table::fread(p[["all_genes"]])
  expect_equal(names(ag), c("gene", "chrom", "exon_ctrl", "intron_ctrl", "exon_tg", "intron_tg",
                            "exon_bp", "intron_bp", "fold", "se", "lo", "hi", "powered"))
  re <- data.table::fread(p[["result"]]); expect_equal(as.data.frame(re), as.data.frame(s$result))
  jo <- data.table::fread(p[["joined"]]); expect_equal(as.data.frame(jo), as.data.frame(s$joined), ignore_attr = TRUE)
  fr <- data.table::fread(p[["fragments"]]); expect_setequal(fr$gene, s$result$gene)
  p2 <- exonly_write(s, d, prefix = "tg_", contig_column = "seqn", which = "all_genes")
  expect_equal(names(data.table::fread(p2[["all_genes"]]))[2], "seqn")
})

test_that("exonly_write does not touch the screen it is handed", {
  # the writer renames and sorts in place, so it must work on a copy
  s <- exonly_screen_transgene(fx_tg(300L), truth = "G001")
  before <- data.table::copy(unclass(s))
  d <- file.path(tempdir(), paste0("exonly_s_", as.integer(stats::runif(1, 1, 1e8))))
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  invisible(exonly_write(s, d, prefix = "a_", genes_order = "powered_asc"))
  invisible(exonly_write(s, d, prefix = "b_", contig_column = "seqn",
                         genes_order = "powered_na_first"))
  for (k in names(before)) expect_equal(as.data.frame(s[[k]]), as.data.frame(before[[k]]), info = k)
})

test_that("exonly_write writes the four tables of a knockout screen as the screen holds them", {
  k <- exonly_screen_knockout(fx_ko_windows(), gene = "G30")
  d <- file.path(tempdir(), paste0("exonly_k_", as.integer(stats::runif(1, 1, 1e8))))
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- exonly_write(k, d, files = c(result = "pair_result.csv"))
  expect_identical(names(p), c("result", "windows", "bins", "background"))
  expect_equal(sort(basename(unname(p))), sort(c("pair_result.csv", "ko_windows.csv.gz", "ko_bins.csv", "ko_background.csv")))
  for (nm in names(p)) {
    disk <- as.data.frame(data.table::fread(text = readLines(p[[nm]])));      # fread() reads a .gz file only with R.utils installed
    if (!is.null(disk$seqn)) disk$seqn <- as.character(disk$seqn)
    expect_equal(disk, as.data.frame(k[[nm]]), tolerance = 1e-12, ignore_attr = TRUE, info = nm)
  }
  expect_identical(names(data.table::fread(p[["result"]])),
                   c("rank", "gene", "id", "exon_number", "seqn", "start", "end", "win_start", "win_end", "bp", "ctrl", "tg", "rest_ctrl",
                     "rest_tg", "reference", "ref_ctrl", "ref_tg", "odds_ratio", "upper", "p_adj", "step1", "expected", "ctrl_vs_background", "tg_vs_background",
                     "bg_lo", "bg_hi", "empty", "stretch_from", "stretch_to", "stretch_bp", "stretch_ctrl", "stretch_tg",
                     "long", "verdict"))
  expect_identical(basename(exonly_write(k, d, prefix = "x_", which = "bins")), "x_bins.csv")
  expect_error(exonly_write(k, d, which = "calibration"), "no component")
  expect_error(exonly_write(k, d, files = c(nope = "x.csv")), "does not write")
  expect_error(exonly_write(k, file.path(d, "no_such_dir")), "does not exist")
  expect_error(exonly_write(k$result, d), "writes an exonly_screen")
})

test_that("printing a screen says what was found", {
  out <- paste(utils::capture.output(print(exonly_screen_transgene(fx_tg(300L)))), collapse = "\n")
  expect_match(out, "exonly_screen")
  expect_match(out, "two samples are comparable \\(limit 0.15\\)")
  expect_match(out, "across at least 499 bp of intron")
  expect_match(out, "TRANSGENE: G001, .* exon-joining 80 of 300, control 0 of 200")
  none <- paste(utils::capture.output(print(exonly_screen_transgene(fx_tg(300L, hit = character())))), collapse = "\n")
  expect_match(none, "no transgene detected"); expect_false(grepl("TRANSGENE", none))
  w <- fx_ko_windows()
  ko <- paste(utils::capture.output(print(exonly_screen_knockout(w, gene = "G30"))), collapse = "\n")
  expect_match(ko, "knockout screen: 93 windows of 31 genes tested", fixed = TRUE)
  expect_match(ko, "significantly below 0.5 (95% interval, corrected for 93 windows), among the 10 lowest", fixed = TRUE)
  expect_match(ko, "or the stretch below 0.5 is 3,000 bp or longer", fixed = TRUE)
  ## a window is named by the exon of the transcript: the coding exon E2 is exon 3, and exon 4 in GLONG
  expect_match(ko, "KNOCKOUT: G05 \\(E3\\), cut sites 123 -> 0, odds ratio 0\\.004 \\(upper limit 0\\.08\\); 0 of 141 expected")
  expect_match(ko, "KNOCKOUT: GLONG \\(E4\\), .* stretch 4,[0-9]00 bp")
  expect_match(ko, "candidate (cut sites reduced, deletion not confirmed): G20 (E3)", fixed = TRUE)
  expect_match(ko, "G30 \\(E[0-9]\\), gene of interest: rank [0-9]+, not detected")
  expect_false(grepl("named by its coding exon", ko))
  expect_match(ko, "components: result, windows, bins, background", fixed = TRUE)
  none <- paste(utils::capture.output(print(exonly_screen_knockout(w[!w$gene %in% c("G05", "G20", "GLONG")]))), collapse = "\n")
  expect_match(none, "no knockout detected"); expect_false(grepl("KNOCKOUT|candidate", none))
})

## ---- exonly_screen_figures ----------------------------------------------------------------------

test_that("one call gives every figure of a transgene screen, each on a canvas fitted to it", {
  skip_if_not_installed("ragg")
  s <- exonly_screen_transgene(fx_tg(300L), truth = "G001")
  d <- file.path(tempdir(), "exonly-screen-figs-tg"); unlink(d, recursive = TRUE)
  expect_message(f <- exonly_screen_figures(s, dir = d, font = "sans", res = 72, pdf = FALSE), "wrote 6 figures")
  expect_identical(names(f), c("transgene_genes", "transgene_highest", "transgene_calibration", "transgene_ranking",
                               "transgene_joined_G001", "transgene_candidates"))
  expect_true(all(vapply(f, inherits, TRUE, "exonly_figure")))
  expect_true(all(file.exists(file.path(d, paste0(names(f), ".png")))))
  expect_setequal(unname(attr(f, "files")), file.path(d, paste0(names(f), ".png")))
  # the figures have no panel letters and no titles
  expect_true(all(vapply(f, function(z) nrow(exonly_panels(z)), 0L) == 0L))
  sz <- attr(f, "sizes")
  expect_identical(sz$figure, names(f))
  # without dir nothing is written
  n0 <- length(list.files(d))
  g <- exonly_screen_figures(s, font = "sans", res = 72)
  expect_identical(names(g), names(f)); expect_length(attr(g, "files"), 0L)
  expect_identical(length(list.files(d)), n0)
  exonly_screen_figures(s, dir = d, prefix = "pair1_", font = "sans", res = 72, pdf = FALSE, quiet = TRUE)
  expect_true(file.exists(file.path(d, "pair1_transgene_candidates.png")))
  expect_error(exonly_screen_figures(s, prefix = "sub/x"), "no directory")
  # nothing called: no figure of exon-joining fragments
  n <- exonly_screen_figures(exonly_screen_transgene(fx_tg(300L, hit = character())), font = "sans", res = 72)
  expect_identical(names(n), setdiff(names(f), "transgene_joined_G001"))
  # samples that are not comparable, with exon-joining fragments in both
  z <- exonly_screen_figures(exonly_screen_transgene(fx_noisy(300L, fold = 12, in_control = 9L)), font = "sans", res = 72)
  expect_true("transgene_joined_G001" %in% names(z))
})

test_that("a figure is as wide as what it holds: the spacing is fixed, the size follows the counts", {
  skip_if_not_installed("ragg")
  cts <- fx_tg(300L)
  a <- attr(exonly_screen_figures(exonly_screen_transgene(cts, top = 10L), font = "sans", res = 72), "sizes")
  b <- attr(exonly_screen_figures(exonly_screen_transgene(cts, top = 6L), font = "sans", res = 72), "sizes")
  v <- function(z, n, k) z[[k]][z$figure == n]
  # four candidates fewer: four rows of 3.4 mm lower (the canvas is rounded up to 0.1 mm)
  expect_equal(v(a, "transgene_candidates", "height_mm") - v(b, "transgene_candidates", "height_mm"), 4 * 3.4, tolerance = 0.03)
  expect_equal(v(a, "transgene_genes", "width_mm"), v(b, "transgene_genes", "width_mm"))
})

## ---- exonly_screen_report -----------------------------------------------------------------------

has <- function(txt, what) any(grepl(what, txt, fixed = TRUE))

## every string of a report in the order it is drawn, a plotmath line as its code
report_text <- function(p) unlist(lapply(p, page_text))
## Positions of the five sections and of the three headings inside "Evidence". The headings of the two steps also stand in
## the drawing of the method, so these three are looked for from the end.
report_blocks <- function(t, step1, step2, gene)
  c(match(c("Data", "Method", "Candidates", "Definitions and limitations", "Evidence"), t), length(t) + 1L - match(c(step1, step2, gene), rev(t)))
## the verdict and the numbers about the pair stand above the first section, and each section title follows its number
report_levels <- function(t, verdict, tile) {
  i <- match(c(tile, "Data"), t)
  expect_true(any(grepl(verdict, t[seq_len(i[2])], fixed = TRUE)))
  expect_lt(i[1], i[2])
  for (k in 1:5) expect_identical(t[match(c("Data", "Method", "Candidates", "Definitions and limitations", "Evidence")[k], t) - 1L],
                                  as.character(k), info = k)
}

test_that("the report says what the screen found, in the screen's own numbers", {
  skip_if_not_installed("ragg")
  s <- exonly_screen_transgene(fx_tg(300L)); m <- attr(s, "exonly_screen"); r <- s$result
  p <- exonly_screen_report(s, font = "sans", res = 72)
  expect_length(p, 2L); expect_length(attr(p, "files"), 0L)
  expect_s3_class(p[[1]], "exonly_figure")
  expect_identical(c(p[[1]]$page$width, p[[1]]$page$height), c(210, 297))
  t <- report_text(p)
  b <- report_blocks(t, "Step 1: all testable genes", "Step 2: exon-joining fragments", "Called gene")
  expect_false(anyNA(b)); expect_false(is.unsorted(b))
  report_levels(t, "Transgene detected: ", "testable genes")
  expect_true("The 10 genes with the highest z-scores in step 1, with the tests of step 2." %in% t)
  expect_true(all(c("z-score", "Exon-joining", "Excess scatter A", "Not detected", "Limitations") %in% t))
  expect_true(has(t, "Fragment with its two ends in different exons, separated by at least 499 bp of intron."))
  expect_true(has(t, "Transgene detected: ")); expect_true(has(t, "bolditalic(\"G001\")"))
  expect_true(has(t, "80 of 300 (26.7%) in transgenic, 0 of 200 in control"))
  # the four numbers about the pair
  expect_true(all(c("300", formatC(m$A, format = "f", digits = 3), "10", "499 bp") %in% t))
  expect_true(has(t, "\u2264 0.15: samples comparable"))
  expect_true(all(r$gene %in% t))
  expect_true(all(sprintf("%.2f (%.2f\u2013%.2f)", r$odds_ratio, r$lo, r$hi) %in% t))
  ## each verdict stands once more in the drawing of the method
  expect_identical(sum(t == "TRANSGENE"), 2L); expect_identical(sum(t == "not detected"), 10L)
  expect_true("80 / 300" %in% t); expect_true("Odds ratio (95% CI)" %in% t)
  # the figure of the ten highest odds ratios is not in the report
  expect_true(has(t, "Excess scatter, A = ")); expect_true(has(t, "Position in the gene (kb)"))
  expect_identical(sum(t == "Cut-site odds ratio"), 1L)       # the axis of the ranking; that figure would add another
  q <- report_text(exonly_screen_report(s, samples = c("wild type", "Tg(GeneA)"), note = "Liver, 12 weeks", font = "sans", res = 72))
  expect_true("Liver, 12 weeks" %in% q); expect_true(has(q, "in Tg(GeneA), 0 of 200 in wild type"))
  expect_true(all(c("Wild type", "Tg(GeneA)") %in% q))
  ## the method states the settings of this screen
  expect_true(all(c("Counting", "Step 1: exon enrichment", "Step 2: exon-joining fragments", "Verdict") %in% t))
  expect_true(all(c("(exons / introns) in transgenic", "The 10 highest enter step 2.", "(adjusted P < 0.05) and above",
                    "control (P < 0.01).", "Intron length \u2265 499 bp.", "Else, A \u2264 0.15", "no conclusion") %in% t))
  s5 <- exonly_screen_transgene(fx_tg(300L), top = 5L, max_excess = 0.2, p_control = 0.001)
  t5 <- report_text(exonly_screen_report(s5, font = "sans", res = 72))
  expect_true(all(c("The 5 highest enter step 2.", "Else, A > 0.2", "control (P < 0.001).") %in% t5))
})

test_that("the report says where the data came from, and says so when that was not recorded", {
  skip_if_not_installed("ragg")
  txt <- function(x, ...) report_text(exonly_screen_report(x, font = "sans", res = 72, ...))
  ## a count table built by hand names no libraries
  cts <- fx_tg(300L); s0 <- exonly_screen_transgene(cts)
  expect_null(attr(s0, "exonly_screen")$source)
  t0 <- txt(s0)
  expect_true(has(t0, "Libraries not recorded")); expect_true(has(t0, "attributes added by exonly_counts()"))
  expect_false("Fragment file" %in% t0)
  ## the attributes exonly_counts() adds to its result
  attr(cts, "exonly_count") <- list(
    control = list(name = "WT", path = "/data/run12/wt/atac_fragments.tsv.gz", index = "x", barcodes = NA_integer_,
                   origin = "public", accession = "GSE000000, GSM0000001", cut_sites = 1234567, stats = 1),
    test = list(name = "Tg", path = "/data/run12/tg/atac_fragments.tsv.gz", index = "x", barcodes = 5000L,
                origin = "own", accession = NA_character_, cut_sites = 2345678, stats = 1))
  attr(cts, "exonly") <- list(source = "EnsDb", genome = "GRCm38", release = "79", rule = "cds")
  s1 <- exonly_screen_transgene(cts); src <- attr(s1, "exonly_screen")$source
  expect_identical(src$control[[1]][c("name", "path")], list(name = "WT", path = "/data/run12/wt/atac_fragments.tsv.gz"))
  expect_identical(c(src$test[[1]]$barcodes, src$test[[1]]$cut_sites), c(5000, 2345678)); expect_true(is.na(src$control[[1]]$barcodes))
  expect_equal(as.data.frame(s1$result), as.data.frame(s0$result))             # the record changes no number
  t1 <- txt(s1)
  expect_true(all(c("Sample", "Library", "Source", "Accession", "Fragment file", "Cut sites in the genes", "Barcodes", "Control", "Transgenic",
                    "WT", "Tg", "/data/run12/wt/atac_fragments.tsv.gz", "1,234,567", "2,345,678", "all", "5,000") %in% t1))
  ## a row is sample, library, source, accession, file
  expect_identical(src$control[[1]][c("origin", "accession")], list(origin = "public", accession = "GSE000000, GSM0000001"))
  expect_identical(src$test[[1]]$origin, "own"); expect_true(is.na(src$test[[1]]$accession))
  expect_identical(t1[match("WT", t1) + 1:2], c("public", "GSE000000, GSM0000001"))
  expect_identical(t1[match("Tg", t1) + 1:2], c("own data", "\u2013"))
  a2 <- attr(cts, "exonly_count"); a2$control$origin <- NULL; a2$control$accession <- NULL; c2 <- cts; attr(c2, "exonly_count") <- a2
  t3 <- txt(exonly_screen_transgene(c2)); expect_identical(t3[match("WT", t3) + 1:2], c("not stated", "\u2013"))
  expect_true("Annotation: EnsDb, GRCm38, release 79. Exons are the coding blocks of one transcript per gene." %in% t1)
  t2 <- txt(s1, source = c("Control: livers of three wild-type mice.", "Test: livers of three transgenic mice."))
  expect_true(all(c("Control: livers of three wild-type mice.", "Test: livers of three transgenic mice.") %in% t2))
  expect_false("Fragment file" %in% t2); expect_false(has(t2, "run12"))
  expect_error(exonly_screen_report(s1, source = 1), "source must be lines of text")
  ## a path too long for its column keeps its end, which names the file
  fit <- exonly:::.exonly_report_fit
  expect_identical(fit("abcdefghij", 10L), "abcdefghij"); expect_identical(fit("abcdefghijk", 10L), "...efghijk")
  expect_identical(fit("abcdefghijk", 10L, "start"), "abcdefg..."); expect_identical(fit(NA_character_, 10L), "\u2013")
  ## the record as exonly_counts() writes it
  skip_if_not_installed("Rsamtools")
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  cm <- attr(exonly_counts(fx_fragments("ctrl"), fx_fragments("test"), ft), "exonly_count")
  expect_true(all(c("name", "path", "barcodes", "origin", "accession", "cut_sites") %in% names(cm$control)))
  expect_true(is.na(cm$control$origin))                                 # fx_fragments() states none
  one <- exonly:::.exonly_source(cm$control, cm$test, attr(ft, "exonly"))
  expect_identical(c(one$control[[1]]$name, one$test[[1]]$name), c("ctrl", "test")); expect_identical(one$control[[1]]$barcodes, 2)
  expect_identical(one$annotation$source, "data.frame (blocks)")
})

test_that("the report gives each of the three verdicts in words", {
  skip_if_not_installed("ragg")
  rep <- function(cts, ...) report_text(exonly_screen_report(exonly_screen_transgene(cts, ...), font = "sans", res = 72))
  n <- rep(fx_tg(300L, hit = character()))
  ## each verdict stands once in the drawing of the method, on every report
  expect_true(has(n, "No transgene detected")); expect_identical(sum(n == "TRANSGENE"), 1L); expect_false("Called gene" %in% n)
  expect_true(has(n, "None of the 10 candidates"))
  z <- rep(fx_noisy(300L, hit = character()))
  expect_true(has(z, "No conclusion")); expect_true(has(z, "A better matched control is recommended"))
  expect_true(has(z, "> 0.15: samples not comparable")); expect_identical(sum(z == "no conclusion"), 11L)
  # a call in a pair that is not comparable stays a call, and the other genes are left open
  h <- rep(fx_noisy(300L, fold = 12))
  expect_true(has(h, "Transgene detected: ")); expect_identical(sum(h == "no conclusion"), 10L)
  expect_true(has(h, "genes that were not called are inconclusive"))
  # a candidate whose introns are too short for step 2 is marked, and the mark is explained
  cts <- fx_tg(300L); i <- cts$gene == "G001" & cts$cls == "intron"; cts$bp[i] <- c(200L, 100L)
  pr <- attr(cts, "exonly_pairs")$pairs
  pr$intron[pr$gene == "G001" & pr$to == "E2"] <- 200L; attr(cts, "exonly_pairs")$pairs <- pr
  k <- rep(cts)
  expect_true("G001 \u2020" %in% k); expect_true(has(k, "Total intron length below 499 bp"))
  expect_false(has(n, "Total intron length below"))
})

test_that("the report is written as one PDF and a PNG of each page, and refuses what it cannot draw", {
  skip_if_not_installed("ragg")
  s <- exonly_screen_transgene(fx_tg(300L))
  d <- file.path(tempdir(), "exonly-report"); unlink(d, recursive = TRUE)
  expect_message(p <- exonly_screen_report(s, d, font = "sans", res = 72, pdf = FALSE, png = TRUE), "2 pages")
  expect_identical(basename(attr(p, "files")), c("transgene_report_p1.png", "transgene_report_p2.png"))
  expect_true(all(file.exists(attr(p, "files"))))
  expect_true(has(page_text(p[[2]]), "Transgene screen report, continued")); expect_true("page 2 of 2" %in% page_text(p[[2]]))
  ## the first page is the summary, and the figures begin on the second
  expect_true(all(c("Data", "Method", "Candidates", "Definitions and limitations") %in% page_text(p[[1]])))
  expect_false("Evidence" %in% page_text(p[[1]])); expect_identical(page_text(p[[2]])[2:3], c("5", "Evidence"))
  if (isTRUE(capabilities("cairo"))) {
    f <- attr(exonly_screen_report(s, d, prefix = "pair1_", font = "sans", res = 72, quiet = TRUE), "files")
    expect_identical(basename(f), "pair1_transgene_report.pdf")
    expect_gt(file.size(f), 1000)
  }
  figs <- exonly_screen_figures(s, font = "sans", res = 72)
  expect_identical(report_text(exonly_screen_report(s, figures = figs))[-2], report_text(p)[-2])
  # four genes called: a figure for each under one heading
  four <- exonly_screen_transgene(fx_tg(300L, hit = s$result$gene[1:4]))
  expect_identical(sum(four$result$verdict == "TRANSGENE"), 4L)
  p4 <- exonly_screen_report(four, d, prefix = "four_", font = "sans", res = 72, pdf = FALSE, png = TRUE, quiet = TRUE)
  expect_gte(length(p4), 2L)
  expect_identical(basename(attr(p4, "files")), sprintf("four_transgene_report_p%d.png", seq_along(p4)))
  t4 <- report_text(p4)
  expect_identical(sum(t4 == "Called genes"), 1L); expect_identical(sum(grepl("italic\\(.*\": exon-joining fragments\"", t4)), 4L)
  expect_true("Definitions and limitations" %in% page_text(p4[[1]])); expect_false("Evidence" %in% page_text(p4[[1]]))
  expect_gte(length(exonly_screen_report(exonly_screen_transgene(fx_tg(300L), top = 25L), font = "sans", res = 72)), 1L)
  expect_error(exonly_screen_report(s, figures = exonly_screen_figures(exonly_screen_transgene(fx_tg(300L, hit = character())),
                                                                       font = "sans", res = 72)), "lacks transgene_joined_G001")
  expect_error(exonly_screen_report(s$result), "exonly_screen_transgene")
  expect_error(exonly_screen_report(s, samples = "one"), "two names")
  expect_error(exonly_screen_report(s, note = c("a", "b")), "one line")
  expect_error(exonly_screen_report(s, prefix = "sub/x"), "no directory")
  expect_error(exonly_screen_report(s, d, pdf = FALSE, png = FALSE), "nothing to write")
})

test_that("the knockout report says what the screen found, in the screen's own numbers", {
  skip_if_not_installed("ragg")
  k <- exonly_screen_knockout(fx_ko_windows(), gene = "G30"); m <- attr(k, "exonly_screen"); r <- as.data.frame(k$result)
  p <- exonly_screen_report(k, font = "sans", res = 72)
  expect_gte(length(p), 2L); expect_length(attr(p, "files"), 0L)
  expect_s3_class(p[[1]], "exonly_figure")
  expect_identical(c(p[[1]]$page$width, p[[1]]$page$height), c(210, 297))
  t <- report_text(p)
  b <- report_blocks(t, "Step 1: all windows and the lowest upper limits", "Step 2: evidence of deletion",
                     "Called genes and gene of interest")
  expect_false(anyNA(b)); expect_false(is.unsorted(b))
  report_levels(t, "Knockout detected: ", "windows tested")
  expect_true("The 10 genes with the lowest upper limits in step 1, with the criteria of step 2 for those that passed. Region, length of the depleted region." %in% t)
  expect_true(has(t, "Knockout detected: ")); expect_true(has(t, "bolditalic(\"G05, GLONG\")"))
  expect_true(has(t, ": 123 cut sites in the window in control, 0 in knockout. Odds ratio 0.004, upper limit 0.08 (adjusted P 1.1e-18), rank 1."))
  expect_true(has(t, "Consistent with a deletion: 0 cut sites in the window, 141 expected from the background."))
  expect_true(has(t, sprintf("Consistent with a deletion: cut sites below 0.5 of control over %s bp.", format(r$stretch_bp[3], big.mark = ","))))
  expect_true(has(t, "Candidate (cut sites reduced, deletion not confirmed): G20 (E3)."))
  expect_true(has(t, "italic(\"G05\") * \" (E3)\"")); expect_true(has(t, "italic(\"GLONG\") * \" (E4)\""))
  expect_true(has(t, sprintf(" (gene of interest): rank %d, odds ratio %.3f, upper limit %.2f: not detected.", r$rank[11], r$odds_ratio[11], r$upper[11])))
  ## the four numbers about the pair
  expect_true(all(c("93", formatC(m$depth, format = "f", digits = 2), "3", "3,000 bp") %in% t))
  expect_true("coding exons of 31 genes" %in% t)
  ## each verdict stands once more in the drawing of the method
  expect_identical(sum(t == "KNOCKOUT"), 3L); expect_identical(sum(t == "candidate"), 2L); expect_identical(sum(t == "not detected"), 9L)
  expect_true(all(sprintf("%.3f (%.2f)", r$odds_ratio, r$upper) %in% t))
  expect_true(all(c("123 / 0", "0 / 141", "none", "Odds ratio (upper limit)", "Adjusted P", "Observed / expected") %in% t))
  expect_identical(sum(t == "\u2013"), 14L)                            # seven genes not examined, two cells each
  expect_true(all(c("Step 1: all windows and the lowest upper limits", "Step 2: evidence of deletion",
                    "Called genes and gene of interest", "Definitions and limitations") %in% t))
  expect_true(has(t, "93 windows")); expect_true(has(t, "Distance from the window (kb)")); expect_true(has(t, "Cut sites per 500 bp"))
  for (g in c("G05", "GLONG", "G30")) expect_true(has(t, sprintf("italic(\"%s\") * \": all windows\"", g)), info = g)
  expect_true(has(t, "Knockout screen report, continued")); expect_true(sprintf("page %d of %d", length(p), length(p)) %in% t)
  expect_true(all(c("Data", "Method", "Candidates", "Definitions and limitations") %in% page_text(p[[1]])))
  expect_false("Evidence" %in% page_text(p[[1]])); expect_identical(page_text(p[[2]])[2:3], c("5", "Evidence"))
  expect_true(all(c("Window", "Reference", "Adjusted P", "Background", "Candidate", "Not detected", "Limitations") %in% t))
  expect_true("Coding exon \u00b1 150 bp, named by the number of the exon in the transcript: E4 is the fourth exon, whether or not the" %in% t)
  expect_true("One-sided P value for an odds ratio below 0.5, multiplied by the number of windows tested. It is below 0.025" %in% t)
  expect_true("Median cut sites of the 500-bp bins within 25,000 bp of the window, in each sample." %in% t)
  ## the method states the settings of this screen
  expect_true(all(c("Counting", "Step 1: loss of cut sites", "Step 2: evidence of deletion", "Verdict") %in% t))
  expect_true(all(c("window: exon \u00b1 150 bp", "(window / rest) in knockout", "Passed: upper limit < 0.5,", "among the 10 lowest.",
                    "window below 0.5 of", "over \u2265 3,000 bp", "Either supports a deletion.", "Both steps", "Step 1 only") %in% t))
  t5 <- report_text(exonly_screen_report(exonly_screen_knockout(fx_ko_windows(), top = 5L, long = 5000), font = "sans", res = 72))
  expect_true(all(c("among the 5 lowest.", "over \u2265 5,000 bp") %in% t5))
  ## the windows of the fixture were counted by hand and name no library
  expect_true(has(t, "Libraries not recorded")); expect_true(has(t, "attributes added by exonly_windows()"))
  q <- unlist(lapply(exonly_screen_report(k, samples = c("wild type", "GeneB KO"), note = "Liver, 12 weeks", font = "sans", res = 72), page_text))
  expect_true("Liver, 12 weeks" %in% q); expect_true(has(q, "in the window in wild type, 0 in GeneB KO"))
  expect_true(has(q, "Cut sites, wild type / GeneB KO")); expect_true(has(q, "depth, GeneB KO / wild type"))
})

test_that("the knockout report names the libraries the windows were counted from", {
  skip_if_not_installed("ragg")
  x <- fx_ko_sites(); hs <- fx_ko_files(x, split = TRUE)
  w <- suppressMessages(exonly_windows(hs$control, hs$test, x$features))
  k <- exonly_screen_knockout(w); src <- attr(k, "exonly_screen")$source
  expect_identical(vapply(src$control, function(l) l$name, ""), c("ctrl_a", "ctrl_b")); expect_identical(src$test[[1]]$name, "test")
  expect_identical(src$control[[1]]$path, hs$control[[1]]$path); expect_identical(src$test[[1]]$barcodes, 2)
  expect_identical(src$annotation$source, "data.frame (blocks)"); expect_identical(src$annotation$rule, "cds")
  t <- report_text(exonly_screen_report(k, font = "sans", res = 72))
  expect_true(all(c("Sample", "Library", "Source", "Accession", "Fragment file", "Cut sites counted", "Barcodes", "Control", "Knockout",
                    "ctrl_a", "ctrl_b", "test", "not stated") %in% t))
  ## one row for each library; a sample of two libraries is named on its first row only
  expect_identical(t[match(c("ctrl_a", "ctrl_b", "test"), t) - 1L], c("Control", "", "Knockout"))
  num <- function(v) format(v, big.mark = ",", trim = TRUE, scientific = FALSE)
  expect_true(all(num(vapply(c(src$control, src$test), function(l) l$cut_sites, 0)) %in% t))
  expect_true(any(grepl("ctrl_a.tsv.gz$", t))); expect_true("Annotation: data.frame (blocks). Exons are the coding blocks of one transcript per gene." %in% t)
  ## the record of the source changes no number
  expect_equal(as.data.frame(k$result), as.data.frame(exonly_screen_knockout(fx_ko_windows())$result))
})

test_that("the knockout report gives each outcome in words, is written as one PDF, and refuses what it cannot draw", {
  skip_if_not_installed("ragg")
  w <- fx_ko_windows()
  txt <- function(x, ...) unlist(lapply(exonly_screen_report(x, font = "sans", res = 72, ...), page_text))
  ## nothing passes step 1
  n <- txt(exonly_screen_knockout(w[!w$gene %in% c("G05", "G20", "GLONG")]))
  expect_true(has(n, "No knockout detected")); expect_identical(sum(n == "KNOCKOUT"), 1L)      # in the drawing of the method only
  expect_true(has(n, "No window of the 10 genes with the lowest limits is significantly below 0.5 of control."))
  expect_false(has(n, "Cut sites in the window relative to background")); expect_false(has(n, "Called gene"))
  ## a gene passes step 1, and no gene is called
  cnd <- txt(exonly_screen_knockout(w[!w$gene %in% c("G05", "GLONG")]))
  expect_true(has(cnd, "No knockout detected"))
  expect_true(has(cnd, "1 gene passed step 1; none met a criterion of step 2 (window below background, or depleted region of at least 3,000 bp)."))
  expect_true(has(cnd, "Cut sites in the window relative to background")); expect_false(has(cnd, "Called gene"))
  one <- txt(exonly_screen_knockout(w, top = 1L))
  expect_true(has(one, "bolditalic(\"G05\")")); expect_true("Called gene" %in% one); expect_true(has(one, "gene passed step 1"))
  ask <- txt(exonly_screen_knockout(w[!w$gene %in% c("G05", "G20", "GLONG")], gene = "G30"))
  expect_true("Gene of interest" %in% ask); expect_true(has(ask, "No knockout detected"))
  k <- exonly_screen_knockout(w, top = 1L)
  d <- file.path(tempdir(), "exonly-report-ko"); unlink(d, recursive = TRUE)
  expect_message(p <- exonly_screen_report(k, d, font = "sans", res = 72, pdf = FALSE, png = TRUE), "page")
  expect_identical(basename(attr(p, "files")),
                   if (length(p) > 1L) sprintf("knockout_report_p%d.png", seq_along(p)) else "knockout_report.png")
  expect_true(all(file.exists(attr(p, "files"))))
  if (isTRUE(capabilities("cairo"))) {
    f <- attr(exonly_screen_report(k, d, prefix = "pair1_", font = "sans", res = 72, quiet = TRUE), "files")
    expect_identical(basename(f), "pair1_knockout_report.pdf"); expect_gt(file.size(f), 1000)
  }
  ## figures that are drawn already are used as they are, and those of another screen are refused
  figs <- exonly_screen_figures(k, font = "sans", res = 72)
  expect_identical(unlist(lapply(exonly_screen_report(k, figures = figs), page_text))[-2], unlist(lapply(p, page_text))[-2])
  expect_error(exonly_screen_report(exonly_screen_knockout(w), figures = figs), "lacks knockout_exons_GLONG")
  expect_error(exonly_screen_report(k, samples = "one"), "two names")
  expect_error(exonly_screen_report(k, note = c("a", "b")), "one line")
  expect_error(exonly_screen_report(k$result), "exonly_screen_knockout")
})

test_that("a window is called by the transcript's exon number, and by its id only when the table gives none", {
  skip_if_not_installed("ragg")
  w <- fx_ko_windows(); k <- exonly_screen_knockout(w, gene = "G20")
  lab <- exonly:::.exonly_ko_exon
  expect_identical(lab(k$result$id[1:3], k$result$exon_number[1:3], attr(k, "exonly_screen")), c("E3", "E3", "E4"))
  ## the tables are still matched by the id
  expect_identical(unique(k$bins$id), "E2"); expect_identical(unique(k$background$id), "E2")
  ## windows are listed from the first exon to the last, also on the minus strand, which the feature table reverses
  f <- exonly_screen_figures(k, font = "sans", res = 72)
  expect_identical(as.data.frame(w)$id[w$gene == "G20"], c("E3", "E2", "E1"))
  tx <- page_text(f$knockout_exons_G20); expect_identical(tx[tx %in% paste0("E", 1:9)], c("E2", "E3", "E4"))
  tl <- page_text(f$knockout_long)                      # the name and the bracket are two strings
  expect_true("(E4)" %in% tl); expect_identical(sum(tl == "(E3)"), 2L); expect_false("(E2)" %in% tl)
  ## with one window without a number every window is named by its id, so that "E2" means one thing in a report
  w1 <- data.table::copy(w); data.table::set(w1, i = which(w1$gene == "G11")[1L], j = "exon_number", value = NA_integer_)
  k1 <- exonly_screen_knockout(w1, gene = "G20"); m1 <- attr(k1, "exonly_screen")
  expect_identical(m1$exon_names, "feature")
  expect_identical(lab(k1$result$id[1:3], k1$result$exon_number[1:3], m1), rep("E2", 3L))
  p1 <- paste(utils::capture.output(print(k1)), collapse = "\n")
  expect_match(p1, "KNOCKOUT: G05 (E2)", fixed = TRUE); expect_match(p1, "named by its coding exon in the feature table", fixed = TRUE)
  t1 <- unlist(lapply(exonly_screen_report(k1, font = "sans", res = 72), page_text))
  expect_true(has(t1, "italic(\"G05\") * \" (E2)\"")); expect_true(has(t1, "the feature table contains no exon"))
  ## without the column the same, and no other value changes
  w0 <- data.table::copy(w); data.table::set(w0, j = "exon_number", value = NULL)
  k0 <- exonly_screen_knockout(w0, gene = "G20")
  expect_identical(attr(k0, "exonly_screen")$exon_names, "feature"); expect_true(all(is.na(k0$result$exon_number)))
  drop <- function(x) { d <- as.data.frame(x); d$exon_number <- NULL; d }
  expect_equal(drop(k0$result), drop(k$result)); expect_equal(drop(k0$windows), drop(k$windows))
  expect_identical(names(k0$result), names(k$result)); expect_identical(names(k0$windows), names(k$windows))
})

test_that("one call gives every figure of a knockout screen, and says so when no gene passes step 1", {
  skip_if_not_installed("ragg")
  w <- fx_ko_windows(); k <- exonly_screen_knockout(w, truth = "G05")
  d <- file.path(tempdir(), "exonly-screen-figs-ko"); unlink(d, recursive = TRUE)
  expect_message(f <- exonly_screen_figures(k, dir = d, font = "sans", res = 72, pdf = FALSE), "wrote 8 figures")
  expect_identical(names(f), c("knockout_windows", "knockout_ranking", "knockout_empty", "knockout_long",
                               "knockout_exons_G05", "knockout_background_G05", "knockout_exons_GLONG", "knockout_background_GLONG"))
  expect_setequal(list.files(d), paste0(names(f), ".png"))
  for (g in f) expect_s3_class(g, "exonly_figure")
  sz <- attr(f, "sizes"); expect_identical(sz$figure, names(f)); expect_true(all(sz$width_mm > 20 & sz$width_mm < 180))
  expect_true(has(page_text(f$knockout_windows), "93 windows")); expect_true("Cut sites in window (control)" %in% page_text(f$knockout_windows))
  expect_identical(sum(grepl("^italic", page_text(f$knockout_ranking))), 10L)            # the ten genes, named under the axis
  expect_true(all(c("Observed / expected", "Empty", "0 / 141", "Window / background") %in% page_text(f$knockout_empty)))
  expect_true(all(c("Long", "Call", "Knockout", "Candidate", "Distance from the window (kb)", "Knockout / control") %in% page_text(f$knockout_long)))
  expect_true(all(c("E2", "E3", "E4", "Rest of gene", "123 / 0", "Odds ratio") %in% page_text(f$knockout_exons_G05)))
  expect_false("E1" %in% page_text(f$knockout_exons_G05))          # exon 1 has no coding sequence, and so no window
  expect_true(all(c("Control", "Knockout", "Cut sites per 500 bp") %in% page_text(f$knockout_background_G05)))
  ## the figures of step 2 have a row for each gene that passed step 1, so one gene fewer makes them lower
  h <- function(z, nm) attr(z, "sizes")$height_mm[attr(z, "sizes")$figure == nm]
  f2 <- exonly_screen_figures(exonly_screen_knockout(w, top = 2L), font = "sans", res = 72)
  expect_gt(h(f, "knockout_long"), h(f2, "knockout_long") + 5); expect_gt(h(f, "knockout_empty"), h(f2, "knockout_empty") + 3)
  expect_false(any(grepl("GLONG", names(f2))))
  fg <- exonly_screen_figures(exonly_screen_knockout(w, gene = "G30"), font = "sans", res = 72)
  expect_true(all(c("knockout_exons_G30", "knockout_background_G30") %in% names(fg)))
  expect_true("Not detected" %in% page_text(fg$knockout_long))
  nm <- exonly_screen_figures(k, samples = c("wild type", "GeneB KO"), font = "sans", res = 72)
  expect_true(all(c("Wild type", "GeneB KO") %in% page_text(nm$knockout_empty))); expect_true("GeneB KO / wild type" %in% page_text(nm$knockout_long))
  flat <- exonly_screen_knockout(w[!w$gene %in% c("G05", "G20", "GLONG")])
  expect_message(f0 <- exonly_screen_figures(flat, font = "sans", res = 72), "no gene passes step 1")
  expect_identical(names(f0), c("knockout_windows", "knockout_ranking"))
  ## fewer genes than `top`
  few <- exonly_screen_figures(exonly_screen_knockout(w[w$gene %in% c("G01", "G02", "G05")]), font = "sans", res = 72)
  expect_identical(sum(grepl("^italic", page_text(few$knockout_ranking))), 3L)
  expect_error(exonly_screen_figures(k, highlight = "NotAGene"), "not a gene of this screen")
  expect_identical(grDevices::dev.cur(), c("null device" = 1L))
})

test_that("exonly_screen_figures refuses what it cannot draw, and highlight changes no number", {
  skip_if_not_installed("ragg")
  s <- exonly_screen_transgene(fx_tg(300L))
  expect_error(exonly_screen_figures(list()), "must be what exonly_screen_transgene")
  expect_error(exonly_screen_figures(s, highlight = "NotAGene"), "not a gene of this screen")
  expect_error(exonly_screen_figures(s, samples = "control"), "two names")
  before <- data.table::copy(s$result)
  f <- exonly_screen_figures(s, highlight = "G002", font = "sans", res = 72)
  expect_identical(s$result, before)                       # the screen is unchanged
  expect_identical(grDevices::dev.cur(), c("null device" = 1L))   # no device is left open
})

test_that("the gene asked for is marked, has a row and a figure of its own, and stands in the report", {
  skip_if_not_installed("ragg")
  col_of <- function(fig, what) {                          # the colours a string is drawn in
    out <- character()
    walk <- function(g) { if (inherits(g, "text") && any(as.character(g$label) == what)) out <<- c(out, g$gp$col); for (ch in g$children) walk(ch) }
    walk(fig$grob); unique(out)
  }
  red <- exonly_style()$ACC; cts <- fx_tg(300L)
  s <- exonly_screen_transgene(cts, gene = "G151"); n <- s$result$rank[11]; expect_gt(n, 10L)
  f <- exonly_screen_figures(s, font = "sans", res = 72)
  expect_identical(names(f), c("transgene_genes", "transgene_highest", "transgene_calibration", "transgene_ranking",
                               "transgene_joined_G001", "transgene_joined_G151", "transgene_candidates"))
  expect_identical(col_of(f$transgene_ranking, "G151"), red); expect_identical(col_of(f$transgene_candidates, "G151"), red)
  expect_true(any(startsWith(page_text(f$transgene_genes), "G151 ")))
  expect_true(all(c("0 / 200", "0 / 220") %in% page_text(f$transgene_joined_G151)))      # no such fragment: drawn without arcs
  ## the ranking keeps its size, and shows the gene only when it is asked for
  f0 <- exonly_screen_figures(exonly_screen_transgene(cts), font = "sans", res = 72)
  expect_identical(attr(f0, "sizes")$height_mm[4], attr(f, "sizes")$height_mm[4])
  expect_false("G151" %in% page_text(f0$transgene_ranking))
  t <- report_text(exonly_screen_report(s, font = "sans", res = 72))
  expect_true("The 10 genes with the highest z-scores in step 1, with the tests of step 2. Last row: G151, the gene of interest." %in% t)
  expect_true(has(t, sprintf(" (gene of interest): rank %d, outside the 10 candidates of step 1: not detected.", n)))
  expect_true(has(t, ": 0 of 220 in transgenic, 0 of 200 in control."))
  expect_true("Called gene and gene of interest" %in% t); expect_true(has(t, ": no exon-joining fragments"))
  expect_true(as.character(n) %in% t)
  ## a gene that is not testable has no point to mark, and dashes for the values it lacks
  low <- fx_tg(300L, hit = character()); i <- low$gene == "G299"; low$ctrl[i] <- 0L
  u <- exonly_screen_transgene(low, gene = "G299"); fu <- exonly_screen_figures(u, font = "sans", res = 72)
  expect_true("transgene_joined_G299" %in% names(fu)); expect_false("G299" %in% page_text(fu$transgene_ranking))
  expect_identical(col_of(fu$transgene_candidates, "G299"), red)
  tu <- report_text(exonly_screen_report(u, figures = fu)); expect_true("Gene of interest" %in% tu)
  expect_true(has(tu, " (gene of interest): not testable (a cut-site count below 100): not detected.")); expect_false(any(grepl("\\b(NA|NaN|Inf)\\b", tu)))
})

test_that("a name that would stand on other marks is moved to where it hides none", {
  place <- exonly:::.exonly_clear_names
  over <- function(z, w, x, y) vapply(seq_len(nrow(z)), function(k) sum(x > z$x0[k] & x < z$x0[k] + w[k] & abs(y - z$yc[k]) < 1.3), 0L)
  apart <- function(z, w) { k <- utils::combn(nrow(z), 2L); all(apply(k, 2L, function(i)
    z$x0[i[1]] + w[i[1]] <= z$x0[i[2]] | z$x0[i[2]] + w[i[2]] <= z$x0[i[1]] | abs(diff(z$yc[i])) >= 2.6)) }
  ## a dense band across the middle of the plot, one point in it and one well away from it
  gx <- rep(seq(0.2, 39.8, by = 0.2), 21L); gy <- rep(seq(18, 22, by = 0.2), each = 199L)
  px <- c(20, 20); py <- c(20, 6); w <- c(7, 7)
  a <- place(px, py, w, px + 1.6, py, 40, gx, gy, numeric(), numeric())
  expect_identical(a$moved, c(TRUE, FALSE)); expect_identical(c(a$x0[2], a$yc[2]), c(21.6, 6))     # a clear place is kept
  expect_identical(over(a, w, gx, gy), c(0L, 0L)); expect_true(apart(a, w))
  expect_lt(abs(a$yc[1] - 20), 5)                                                                 # the nearest clear place is taken
  expect_true(all(a$x0 >= 0 & a$x0 + w <= 40 & a$yc >= 1.3 & a$yc <= 38.7))
  ## a few faint points do not move a name, and one disc or a line does
  few <- place(20, 10, 7, 21.6, 10, 40, c(23, 24, 25), c(10, 10, 10), numeric(), numeric())
  expect_false(few$moved)
  expect_true(place(20, 10, 7, 21.6, 10, 40, numeric(), numeric(), 24, 10)$moved)
  ## several genes at one spot: no name on another
  m <- place(c(20, 20.3, 19.8, 20.1), c(20, 20.4, 19.7, 20.2), rep(8, 4), rep(21.6, 4), c(18.4, 21.6, 15.2, 24.8), 40, gx, gy, numeric(), numeric())
  expect_true(apart(m, rep(8, 4))); expect_identical(over(m, rep(8, 4), gx, gy), rep(0L, 4))
  ## nowhere clear: it is still placed inside the plot
  all_x <- rep(seq(0.1, 39.9, by = 0.2), 200L); all_y <- rep(seq(0.1, 39.9, by = 0.2), each = 200L)
  z <- place(20, 20, 7, 21.6, 20, 40, all_x, all_y, numeric(), numeric()); expect_true(z$x0 >= 0 && z$x0 + 7 <= 40)
})

test_that("a device of another resolution opened beforehand does not move the text of a figure", {
  skip_if_not_installed("ragg")
  # ragg keeps the text metrics of the last device, so one of another resolution can shift the text of the next figure;
  # the package prepares every device against this, and the files must be identical
  s <- exonly_screen_transgene(fx_tg(300L), truth = "G001")
  one <- function(disturb) {
    d <- tempfile("exonly-prime-")
    if (disturb) for (r in c(72, 300)) {
      ragg::agg_png(tempfile(fileext = ".png"), width = 2, height = 1, units = "in", res = r)
      grid::grid.newpage()
      grid::grid.text("Exon cut-site density", gp = grid::gpar(fontsize = 6.5, fontfamily = exonly_font("sans", quiet = TRUE)))
      grDevices::dev.off()
    }
    exonly_screen_figures(s, dir = d, font = "sans", res = 150, pdf = FALSE, quiet = TRUE)
    unname(tools::md5sum(file.path(d, c("transgene_genes.png", "transgene_candidates.png"))))
  }
  ref <- one(FALSE)
  for (i in 1:4) expect_identical(one(TRUE), ref)
})

test_that("exonly_screen_export writes the tables and the figures of a screen in one call", {
  skip_if_not_installed("ragg")
  s <- exonly_screen_transgene(fx_tg(300L), truth = "G001")
  d <- file.path(tempdir(), "exonly-export", "pair")       # two levels that do not exist yet
  unlink(dirname(d), recursive = TRUE)
  expect_message(o <- exonly_screen_export(s, d, font = "sans", res = 72, pdf = FALSE), "wrote 5 tables")
  expect_named(o, c("tables", "figures", "report"))
  # the report is a PDF, whatever `pdf` says for the figures
  if (isTRUE(capabilities("cairo"))) {
    expect_identical(o$report, file.path(d, "transgene_report.pdf")); expect_true(file.exists(o$report))
  } else expect_null(o$report)
  expect_true(all(file.exists(o$tables)))
  expect_setequal(basename(o$tables), list.files(file.path(d, "tables")))
  expect_true("screen_result.csv" %in% basename(o$tables))
  expect_true(all(c("transgene_calibration", "transgene_candidates") %in% names(o$figures)))
  expect_setequal(list.files(file.path(d, "figures")), paste0(names(o$figures), ".png"))
  r <- data.table::fread(file.path(d, "tables", "screen_result.csv"))
  expect_identical(r$gene, s$result$gene); expect_equal(r$z, s$result$z)
  d2 <- file.path(tempdir(), "exonly-export-w"); unlink(d2, recursive = TRUE); dir.create(d2)
  w <- exonly_write(s, d2)
  expect_identical(unname(tools::md5sum(o$tables[order(basename(o$tables))])), unname(tools::md5sum(w[order(basename(w))])))
  k <- exonly_screen_knockout(fx_ko_windows(), truth = "G05")
  kd <- file.path(dirname(d), "ko")
  expect_message(ok <- exonly_screen_export(k, kd, font = "sans", res = 72, pdf = FALSE), "wrote 4 tables")
  expect_setequal(basename(ok$tables), c("ko_result.csv", "ko_windows.csv.gz", "ko_bins.csv", "ko_background.csv"))
  expect_setequal(list.files(file.path(kd, "figures")), paste0(names(ok$figures), ".png"))
  expect_true(all(c("knockout_windows", "knockout_long", "knockout_exons_G05") %in% names(ok$figures)))
  if (isTRUE(capabilities("cairo"))) {
    expect_identical(ok$report, file.path(kd, "knockout_report.pdf")); expect_true(file.exists(ok$report))
  } else expect_null(ok$report)
  rk <- data.table::fread(file.path(kd, "tables", "ko_result.csv"))
  expect_identical(rk$gene, k$result$gene); expect_identical(rk$verdict, k$result$verdict)
  expect_error(exonly_screen_export(list(), d), "must be what exonly_screen_transgene")
  expect_error(exonly_screen_export(s), "one directory path")
})

## ---- edge cases ----------------------------------------------------------------------------------

test_that("a fitted spread below the counting error is not divided by", {
  k <- list(A = -0.05, B = 1); se <- c(0.02, 0.05, 0.2); l <- c(0.1, 0.1, 0.1)
  expect_equal(exonly_score(l, se, k), l / se)                      # A + B * se is negative, zero and below se
  expect_equal(exonly_score(0.5, 0.08, list(A = 0.02, B = 1)), 5)   # above it: the fit as it is
  expect_error(exonly_calibrate(stats::runif(300), stats::rnorm(300), n_windows = 1L), "at least 3")
})

test_that("a line with too few fields stops the count instead of ending the window early", {
  d <- tempfile("short-"); dir.create(d); p <- file.path(d, "s.tsv"); l <- sprintf("11\t%d\t%d\tBC1\t1", seq(100L, 2000L, by = 50L), seq(180L, 2080L, by = 50L)); l[20] <- "11\t1050\t1130"
  writeLines(l, p); gz <- Rsamtools::bgzip(p, paste0(p, ".gz")); Rsamtools::indexTabix(gz, format = "bed"); h <- exonly_fragments(gz)
  ft <- exonly_features(exonly_annotation(data.frame(gene = "A", seqn = "11", start = c(101L, 1001L, 1801L), end = c(300L, 1300L, 2000L))))
  expect_error(suppressWarnings(exonly_count(h, ft)), "does not have the fields of the others"); expect_error(suppressWarnings(exonly_windows(h, h, ft)), "same file|fields of the others")
})

test_that("genes that a rule leaves out are recorded under either rule", {
  b <- data.frame(gene = c("A", "A", "B"), tx_id = c("t1", "t1", "t2"), type = "exon", seqn = "1", start = c(1, 201, 1001), end = c(100, 300, 1100))
  a <- exonly_annotation(b); d <- attr(exonly_features(a, rule = "transcript"), "exonly_dropped"); expect_identical(d$reason[d$gene == "B"], "too_few_blocks")
  expect_error(exonly_features(exonly_annotation(b[3, ]), rule = "transcript"), "1 too_few_blocks")
})
