## Results against an independent count or formula: several contigs, counting without barcodes, the reference in the
## header of a file, P values of ordinary size, the numbers a report prints.
gap_lib <- function(name, n, hash = "h1", junk = 0.1, seed = 1L, extra = NULL, header = TRUE) {
  set.seed(seed); L <- 30000L
  f <- data.frame(c = sample(c("chr1", "chr2", "chrX"), n, TRUE), s = sample(L, n, TRUE)); f$e <- f$s + sample(40:400, n, TRUE)
  f <- rbind(f, extra); f$bc <- sample(c("A-1", "B-1", "Z-1"), nrow(f), TRUE, prob = c((1 - junk) / 2, (1 - junk) / 2, junk)); f <- f[order(f$c, f$s, f$e), ]
  p <- file.path(tempfile("gap-"), paste0(name, ".tsv")); dir.create(dirname(p))
  if (header) writeLines(c("# reference_path=/ref/mm10", paste0("# reference_fasta_hash=", hash), "# reference_version=mm10-2020-A"), p)
  data.table::fwrite(cbind(f, 1L), p, sep = "\t", col.names = FALSE, append = header)
  gz <- Rsamtools::bgzip(p, paste0(p, ".gz")); Rsamtools::indexTabix(gz, format = "bed"); list(gz = gz, f = f)
}
gap_blocks <- function() { i <- 1:9; s <- 2000L + ((i - 1L) %/% 3L) * 9000L
  do.call(rbind, lapply(i, function(k) data.frame(tx_id = paste0("T", k), gene = paste0("G", k), seqn = c("1", "2", "X")[(k - 1L) %% 3L + 1L], start = s[k] + c(0L, 1500L, 3500L), end = s[k] + c(299L, 1799L, 3799L)))) }
gap_sites <- function(f, keep = c("A-1", "B-1", "Z-1")) { f <- f[f$bc %in% keep, ]; split(c(f$s + 1L, f$e), sub("^chr", "", c(f$c, f$c))) }
gap_in <- function(P, seqn, a, b) vapply(seq_along(a), function(i) sum(P[[seqn[i]]] >= a[i] & P[[seqn[i]]] <= b[i]), 0)

test_that("counts and windows on several contigs equal a site-by-site count, with and without barcodes", {
  a <- gap_lib("a", 9000L); b <- gap_lib("b", 11000L, seed = 2L); ft <- exonly_features(exonly_annotation(gap_blocks()))
  for (keep in list(c("A-1", "B-1"), NULL)) {
    ha <- exonly_fragments(a$gz, barcodes = keep, name = "a"); hb <- exonly_fragments(b$gz, barcodes = keep, name = "b"); k <- if (is.null(keep)) c("A-1", "B-1", "Z-1") else keep
    z <- exonly_counts(ha, hb, ft, exon_pairs = TRUE); w <- exonly_windows(ha, hb, ft)
    expect_equal(z$ctrl, gap_in(gap_sites(a$f, k), ft$seqn, ft$start, ft$end)); expect_equal(z$tg, gap_in(gap_sites(b$f, k), ft$seqn, ft$start, ft$end))
    expect_equal(w$ctrl, gap_in(gap_sites(a$f, k), w$seqn, w$win_start, w$win_end)); expect_equal(w$tg, gap_in(gap_sites(b$f, k), w$seqn, w$win_start, w$win_end))
  }
  # the length of a fragment is end - start, tallied once for each gene it overlaps
  g <- do.call(rbind, lapply(split(as.data.frame(ft), ft$gene), function(d) data.frame(c = paste0("chr", d$seqn[1]), s = min(d$start), e = max(d$end))))
  len <- unlist(lapply(seq_len(nrow(g)), function(i) { q <- a$f[a$f$c == g$c[i] & a$f$s + 1L <= g$e[i] & a$f$e >= g$s[i], ]; q$e - q$s }))
  expect_equal(attr(z, "exonly_pairs")$lengths$ctrl[1:500], tabulate(len, 500L))
  # a contig without a cut site in one of the two samples is left out, with a message
  x <- b$f[b$f$c != "chrX", ]; q <- tempfile(fileext = ".tsv"); data.table::fwrite(cbind(x, 1L), q, sep = "\t", col.names = FALSE); g2 <- Rsamtools::bgzip(q, paste0(q, ".gz")); Rsamtools::indexTabix(g2, format = "bed")
  expect_warning(expect_message(v <- exonly_windows(ha, exonly_fragments(g2, name = "b"), ft, missing_contigs = "drop"), "left out: X"), "not in the index"); expect_identical(unique(v$seqn), c("1", "2"))
  # a contig the file lacks, in the middle of the table, must not shift the counts
  f2 <- as.data.frame(ft); f2$seqn[f2$gene == "G4"] <- "7"; d <- suppressWarnings(exonly_count(ha, f2, missing_contigs = "drop"))
  expect_equal(d$n, z$ctrl[ft$gene != "G4"])
})

test_that("the reference in the file's header is read, compared, and held against the annotation", {
  a <- gap_lib("a", 3000L); b <- gap_lib("b", 3000L, hash = "h2", seed = 2L); ft <- exonly_features(exonly_annotation(gap_blocks()))
  ha <- exonly_fragments(a$gz, barcodes = c("A-1", "B-1")); expect_identical(ha$reference, list(path = "/ref/mm10", version = "mm10-2020-A", fasta_hash = "h1"))
  expect_error(exonly_counts(ha, exonly_fragments(b$gz), ft), "DIFFERENT references")
  say <- function(g) { z <- data.table::copy(ft); at <- attr(z, "exonly"); at$genome <- g; data.table::setattr(z, "exonly", at); tryCatch({ k <- exonly_check(ha, z, verbose = FALSE, time = FALSE); k$status[k$check == "genome"] }, error = conditionMessage) }
  expect_identical(say("GRCm38"), "ok"); expect_match(say("GRCm39"), "ASSEMBLY MISMATCH"); expect_identical(say(NA_character_), "info")
})

test_that("the background P is the binomial one, at sizes where it can be seen", {
  p <- data.frame(gene = rep(c("A", "B", "C", "D"), each = 2L), from = "E1", to = rep(c("E1", "E2"), 4L), intron = rep(c(0L, 900L), 4L), ctrl = c(40L, 1L, 60L, 1L, 80L, 0L, 50L, 1L), tg = c(40L, 4L, 60L, 2L, 80L, 3L, 50L, 1L))
  j <- exonly_joined(list(pairs = p, lengths = data.frame(length = 1:1000, ctrl = 1, tg = 1)), limit = 500)
  want <- stats::binom.test(4, 44, (2 + 3 + 1) / (62 + 83 + 51), alternative = "greater")$p.value * 4
  expect_lt(want, 1); expect_gt(want, 0.01); expect_equal(j$p_background[1], want)
})

test_that("only protein-coding transcripts are read from a GTF and a TxDb", {
  skip_if_not_installed("rtracklayer"); skip_if_not_installed("txdbmaker"); skip_if_not_installed("GenomicFeatures")
  l <- readLines(exonly_test_mini_gtf()); n <- gsub("Mini1", "Decoy", gsub("G1", "G2", gsub("T1", "T2", gsub("protein_coding", "nonsense_mediated_decay", l)))); p <- tempfile(fileext = ".gtf"); writeLines(c(l, n), p)
  expect_identical(unique(exonly_features(exonly_annotation(p))$gene), "Mini1")
  tx <- suppressWarnings(txdbmaker::makeTxDbFromGFF(p, format = "gtf")); gm <- data.frame(tx = c("T1", "T2"), gene = c("Mini1", "Decoy"), biotype = c("protein_coding", "nonsense_mediated_decay"))
  expect_identical(unique(exonly_features(exonly_annotation(tx, gene_map = gm))$gene), "Mini1")
})

test_that("any library number is stripped from a barcode", {
  expect_identical(as.character(exonly_barcodes(c("A-1_3", "B-1_12"), strip_suffix = TRUE)), c("A-1", "B-1"))
})
test_that("the all-genes table is written in the order asked for", {
  s <- exonly_screen_transgene(fx_tg(300L)); s$genes$powered[5] <- FALSE; d <- tempfile("ord-"); dir.create(d); o <- s$genes$odds_ratio; p <- s$genes$powered
  rd <- function(k) data.table::fread(exonly_write(s, d, which = "all_genes", genes_order = k))$gene
  expect_identical(rd("powered"), s$genes$gene[order(-p, -o, s$genes$gene)]); expect_identical(rd("powered_na_first"), rd("powered")); expect_identical(rd("powered_asc"), s$genes$gene[order(p, o, s$genes$gene)])
})

test_that("the ends of the intervals a report prints are the exact ones", {
  k <- exonly_screen_knockout(fx_ko_windows()); r <- as.data.frame(k$result); expect_equal(r$bg_lo, stats::qgamma(0.025, r$tg) / r$expected)
  ci <- exonly:::.exonly_ko_interval(100, 40, 1000, 1200, 0.95); b <- stats::binom.test(40, 140)$conf.int; expect_equal(c(ci$lo, ci$hi), as.vector(b / (1 - b)) / 1.2)
})

test_that("the candidates table of the report has each sample's counts under its own name", {
  skip_if_not_installed("ragg"); t <- page_text(exonly_screen_report(exonly_screen_transgene(fx_tg(300L)), font = "sans", res = 72)[[1L]])
  i <- match("80 / 300", t); expect_identical(t[i - 1L], "0 / 200")
})

## The width and height of the first page of a PDF. Cairo 1.18 writes the page's entry inside a compressed stream, older ones and quartz in the open.
pdf_size <- function(f) {
  b <- readBin(f, "raw", file.size(f)); from <- grepRaw("stream\r?\n", b, all = TRUE); to <- grepRaw("endstream", b, all = TRUE)
  open <- lapply(from, function(i) { j <- to[to > i]; if (length(j)) tryCatch(memDecompress(b[(i + 7L):(j[1L] - 1L)], "gzip"), error = function(e) raw()) else raw() })
  for (x in c(list(b), open)) if (length(k <- grepRaw("MediaBox *\\[[^]]*\\]", x, value = TRUE)))
    return(as.numeric(strsplit(trimws(gsub("MediaBox *\\[|\\]", "", rawToChar(k))), " +")[[1L]])[3:4])
  c(NA_real_, NA_real_)
}

test_that("a PDF has the size of its page", {
  pg <- exonly_page(60, 20, font = "sans"); f <- exonly_draw(pg, function(p) exonly_panel(p, 0, 20, function(pen) pen$seg(2, 10, 58, 10))); d <- tempfile("pdf-")
  exonly_save(f, "p", dir = d, png = FALSE, quiet = TRUE); expect_equal(pdf_size(file.path(d, "p.pdf")), c(60, 20) / 25.4 * 72, tolerance = 0.02)
  z <- tempfile(); on.exit(unlink(z)); writeBin(c(charToRaw("1 0 obj\nstream\n"), memCompress(charToRaw("<< /MediaBox [ 0 0 170.1 56.7 ] >>"), "gzip"), charToRaw("\nendstream")), z)
  expect_equal(pdf_size(z), c(170.1, 56.7))
})

test_that("the gene report's own numbers", {
  skip_if_not_installed("ragg"); h <- fx_ko_files(); w <- suppressMessages(exonly_windows(h$control, h$test, fx_ko_sites()$features))
  a <- attr(exonly_gene_report(w, "G20", h$control, h$test, font = "sans", res = 72), "gene"); e <- as.data.frame(a$exons); d <- e$ref_tg / e$ref_ctrl
  q <- stats::qbeta(1 - 0.025 / nrow(e), e$tg + 1, e$ctrl); expect_equal(e$gene_upper, q / (1 - q) / d)
  b <- which.min(e$gene_upper); expect_match(a$heading, sprintf("%.0f%% of cut sites remaining", 100 * e$tg[b] / e$ctrl[b] / d[b]), fixed = TRUE)
  z <- fx_gene(up = 1.08, joined = 0L); g <- attr(exonly_gene_report(z$counts, "G001", z$control, z$test, z$features, font = "sans", res = 72), "gene")
  x <- as.data.frame(g$exons); i <- x$cls == "intron"; s <- sqrt(1 / (x$tg + .5) + 1 / (x$ctrl + .5) + 1 / (sum(x$tg[i]) + .5) + 1 / (sum(x$ctrl[i]) + .5)); expect_equal(log(x$hi / x$ratio), 1.96 * s)
  expect_match(g$heading, "no significant change")                       # the estimate is above one, its interval is not
  # exon-joining fragments the control has as well are no sign of a copy
  y <- fx_gene(); p <- attr(y$counts, "exonly_pairs"); p$pairs$ctrl[p$pairs$intron > 0L] <- 70L; attr(y$counts, "exonly_pairs") <- p
  expect_match(attr(exonly_gene_report(y$counts, "G001", y$control, y$test, y$features, font = "sans", res = 72), "gene")$interpretation, "not enriched")
})
