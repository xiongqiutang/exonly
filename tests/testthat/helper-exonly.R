## Fixtures shared by the tests: block tables written by hand, which need no annotation package, small
## GTF and GFF3 files, one cached genome-wide build and a synthetic knockout pair. Coordinates are small
## and round, so that every expected feature can be read off the fixture.

.exonly_test_cache <- new.env(parent = emptyenv())

## ---- block tables ------------------------------------------------------------------------------

## Two genes that pass every rule. G_two (303 bp of blocks) comes before G_one (202 bp) in the canonical
## order and after it in the alphabet.
exonly_test_blocks_simple <- function() {
  data.frame(
    tx_id = c("N1", "N1", "T2", "T2", "T2"),
    gene  = c("G_one", "G_one", "G_two", "G_two", "G_two"),
    seqn  = "11",
    start = c( 100L,  400L, 1000L, 1300L, 1600L),
    end   = c( 200L,  500L, 1100L, 1400L, 1700L),
    stringsAsFactors = FALSE)
}

## The partition the simple fixture must produce, in canonical gene order. It is also handed back to
## exonly_annotation() as a finished partition.
exonly_test_partition_simple <- function() {
  data.frame(
    gene  = c(rep("G_two", 5L), rep("G_one", 3L)),
    seqn  = "11",
    id    = c("E1", "I1", "E2", "I2", "E3", "E1", "I1", "E2"),
    cls   = c("exon", "intron", "exon", "intron", "exon", "exon", "intron", "exon"),
    start = c(1000L, 1101L, 1300L, 1401L, 1600L,  100L,  201L,  400L),
    end   = c(1100L, 1299L, 1400L, 1599L, 1700L,  200L,  399L,  500L),
    stringsAsFactors = FALSE)
}

## Two transcripts of one gene with the same total length, 200 bp. The lower transcript id, ...0001, is
## chosen and the gene spans 600 bp; the other transcript spans 2,100 bp.
exonly_test_blocks_tie <- function() {
  data.frame(
    tx_id = c("ENSMUST00000000002", "ENSMUST00000000002",
              "ENSMUST00000000001", "ENSMUST00000000001"),
    gene  = "Tied",
    seqn  = "11",
    start = c(1000L, 3000L, 5000L, 5500L),
    end   = c(1099L, 3099L, 5099L, 5599L),
    stringsAsFactors = FALSE)
}

## Azzz has 21 bp of blocks and Bbbb 7,001. The canonical order is by descending bp, so Bbbb comes first.
exonly_test_blocks_order <- function() {
  data.frame(
    tx_id = c("A1", "A1", "B1", "B1"),
    gene  = c("Azzz", "Azzz", "Bbbb", "Bbbb"),
    seqn  = "11",
    start = c(   1L,  100L, 1000L, 3000L),
    end   = c(  10L,  110L, 1999L, 9000L),
    stringsAsFactors = FALSE)
}

## The coding sequence of G2 is one block (1000-1100), so the gene has no coding intron and falls back to
## the three exons of its transcript. The first of them (900-1200) extends past the coding block on both
## sides.
exonly_test_blocks_fallback <- function() {
  data.frame(
    tx_id = c("T1", "T1", "T2", "T2", "T2", "T2", "T3", "T3", "T3"),
    gene  = c("G1", "G1", "G2", "G2", "G2", "G2", "G3", "G3", "G3"),
    seqn  = "11",
    start = c( 100L,  400L, 1000L,  900L, 1500L, 1800L, 5000L, 5200L, 5400L),
    end   = c( 200L,  500L, 1100L, 1200L, 1600L, 1900L, 5100L, 5300L, 5500L),
    type  = c("CDS", "CDS", "CDS", "exon", "exon", "exon", "CDS", "CDS", "CDS"),
    stringsAsFactors = FALSE)
}

## 300-347 is the last CDS row and 348-350 the stop codon. They touch and must be merged into one block,
## 300-350; kept apart they would give an intron of zero length.
exonly_test_blocks_stopcodon <- function() {
  data.frame(
    tx_id = "T1",
    gene  = "Mini1",
    seqn  = "11",
    start = c( 100L,  300L,  348L),
    end   = c( 150L,  347L,  350L),
    type  = c("CDS", "CDS", "stop_codon"),
    stringsAsFactors = FALSE)
}

## The two blocks of Abut touch (200, then 201), so the intron between them would have 0 bp, and bp is the
## denominator of every density.
exonly_test_blocks_abutting <- function() {
  data.frame(
    tx_id = c("A1", "A1", "N1", "N1"),
    gene  = c("Abut", "Abut", "Norm", "Norm"),
    seqn  = "11",
    start = c( 100L,  201L, 1000L, 1300L),
    end   = c( 200L,  300L, 1100L, 1400L),
    stringsAsFactors = FALSE)
}

## The chosen transcript of Strad has one block on contig 1 and one on contig 2. Norm is there to show that
## only Strad is dropped.
exonly_test_blocks_straddle <- function() {
  data.frame(
    tx_id = c("X1", "X1", "N1", "N1"),
    gene  = c("Strad", "Strad", "Norm", "Norm"),
    seqn  = c("1", "2", "1", "1"),
    start = c( 100L,  400L, 1000L, 1300L),
    end   = c( 200L,  500L, 1100L, 1400L),
    stringsAsFactors = FALSE)
}

## Solo has a single coding block and no exon rows to fall back to, so the rule removes it. Unlike a
## misspelt symbol, it is in the annotation.
exonly_test_blocks_solo <- function() {
  data.frame(
    tx_id = c("S1", "N1", "N1"),
    gene  = c("Solo", "Norm", "Norm"),
    seqn  = "11",
    start = c( 100L, 1000L, 1300L),
    end   = c( 200L, 1100L, 1400L),
    stringsAsFactors = FALSE)
}

## One gene on each of two contigs, so that a chroms argument can leave one out.
exonly_test_blocks_two_contigs <- function() {
  data.frame(
    tx_id = c("N1", "N1", "O1", "O1"),
    gene  = c("Norm", "Norm", "Other", "Other"),
    seqn  = c("1", "1", "2", "2"),
    start = c(1000L, 1300L, 2000L, 2300L),
    end   = c(1100L, 1400L, 2100L, 2400L),
    stringsAsFactors = FALSE)
}

## Contig names of two conventions in one annotation: 1 and chr2.
exonly_test_blocks_mixed_naming <- function() {
  data.frame(
    tx_id = c("N1", "N1", "M1", "M1"),
    gene  = c("Norm", "Norm", "Mixed", "Mixed"),
    seqn  = c("1", "1", "chr2", "chr2"),
    start = c(1000L, 1300L, 2000L, 2300L),
    end   = c(1100L, 1400L, 2100L, 2400L),
    stringsAsFactors = FALSE)
}

## Genes on Z and W, the sex chromosomes of birds and some reptiles.
exonly_test_blocks_zw <- function() {
  data.frame(
    tx_id = c("Z1", "Z1", "W1", "W1"),
    gene  = c("Zgene", "Zgene", "Wgene", "Wgene"),
    seqn  = c("Z", "Z", "W", "W"),
    start = c(1000L, 1300L, 2000L, 2300L),
    end   = c(1100L, 1400L, 2100L, 2500L),
    stringsAsFactors = FALSE)
}

## ---- GTF and GFF3 files ------------------------------------------------------------------------

## All four files describe the same gene: two exons, 100-150 and 300-350, coding throughout, with the stop
## codon at 348-350.
##   mini_gtf         the last CDS row ends at 347 and a stop_codon row holds 348-350
##   mini_gff3        the last CDS row runs to 350 and there is no stop_codon row, as in Ensembl GFF3
##   mini_gtf_nostop  a GTF with the rows of the GFF3; its CDS could as well be 3 bp short, so it warns
##   mini_gtf_nobt    mini_gtf without a biotype

.exonly_test_write <- function(key, ext, lines) {
  hit <- .exonly_test_cache[[key]]
  if (!is.null(hit) && file.exists(hit)) return(hit)
  p <- tempfile(pattern = paste0("exonly_", key, "_"), fileext = ext)
  writeLines(lines, p)
  .exonly_test_cache[[key]] <- p
  p
}

.exonly_test_gtf_attr <- function(biotype = TRUE) {
  paste0('gene_id "G1"; transcript_id "T1"; gene_name "Mini1";',
         if (biotype) ' transcript_biotype "protein_coding";' else "")
}

exonly_test_mini_gtf <- function() {
  a <- .exonly_test_gtf_attr()
  .exonly_test_write("mini_gtf", ".gtf", c(
    paste("11", "test", "gene",       100, 400, ".", "+", ".", 'gene_id "G1"; gene_name "Mini1";',  sep = "\t"),
    paste("11", "test", "transcript", 100, 400, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "exon",       100, 150, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        100, 150, ".", "+", "0", a, sep = "\t"),
    paste("11", "test", "exon",       300, 350, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        300, 347, ".", "+", "0", a, sep = "\t"),
    paste("11", "test", "stop_codon", 348, 350, ".", "+", "0", a, sep = "\t")))
}

exonly_test_mini_gff3 <- function() {
  .exonly_test_write("mini_gff3", ".gff3", c(
    "##gff-version 3",
    paste("11", "test", "gene", 100, 400, ".", "+", ".",
          "ID=gene:G1;Name=Mini1;biotype=protein_coding", sep = "\t"),
    paste("11", "test", "mRNA", 100, 400, ".", "+", ".",
          "ID=transcript:T1;Parent=gene:G1;biotype=protein_coding", sep = "\t"),
    paste("11", "test", "exon", 100, 150, ".", "+", ".", "Parent=transcript:T1", sep = "\t"),
    paste("11", "test", "CDS",  100, 150, ".", "+", "0",
          "ID=CDS:T1;Parent=transcript:T1", sep = "\t"),
    paste("11", "test", "exon", 300, 350, ".", "+", ".", "Parent=transcript:T1", sep = "\t"),
    paste("11", "test", "CDS",  300, 350, ".", "+", "0",
          "ID=CDS:T1;Parent=transcript:T1", sep = "\t")))
}

exonly_test_mini_gtf_nostop <- function() {
  a <- .exonly_test_gtf_attr()
  .exonly_test_write("mini_gtf_nostop", ".gtf", c(
    paste("11", "test", "gene",       100, 400, ".", "+", ".", 'gene_id "G1"; gene_name "Mini1";',  sep = "\t"),
    paste("11", "test", "transcript", 100, 400, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "exon",       100, 150, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        100, 150, ".", "+", "0", a, sep = "\t"),
    paste("11", "test", "exon",       300, 350, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        300, 350, ".", "+", "0", a, sep = "\t")))
}

exonly_test_mini_gtf_nobiotype <- function() {
  a <- .exonly_test_gtf_attr(biotype = FALSE)
  .exonly_test_write("mini_gtf_nobt", ".gtf", c(
    paste("11", "test", "gene",       100, 400, ".", "+", ".", 'gene_id "G1"; gene_name "Mini1";',  sep = "\t"),
    paste("11", "test", "transcript", 100, 400, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "exon",       100, 150, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        100, 150, ".", "+", "0", a, sep = "\t"),
    paste("11", "test", "exon",       300, 350, ".", "+", ".", a, sep = "\t"),
    paste("11", "test", "CDS",        300, 347, ".", "+", "0", a, sep = "\t"),
    paste("11", "test", "stop_codon", 348, 350, ".", "+", "0", a, sep = "\t")))
}

## ---- the genome-wide build ---------------------------------------------------------------------

## Made once and cached. Its warnings and messages are kept, because a build from the reference annotation
## must raise no warning.
exonly_test_gw <- function() {
  testthat::skip_if_not_installed("EnsDb.Mmusculus.v79")
  testthat::skip_if_not_installed("ensembldb")
  testthat::skip_if_not_installed("AnnotationFilter")
  if (is.null(.exonly_test_cache$gw)) {
    ws <- character(); ms <- character()
    ft <- withCallingHandlers(
      exonly_features(exonly_annotation(
        EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)),
      warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
    .exonly_test_cache$gw <- ft
    .exonly_test_cache$gw_warnings <- ws
    .exonly_test_cache$gw_messages <- ms
  }
  .exonly_test_cache$gw
}

exonly_test_gw_warnings <- function() { exonly_test_gw(); .exonly_test_cache$gw_warnings }

exonly_test_ensdb <- function() {
  testthat::skip_if_not_installed("EnsDb.Mmusculus.v79")
  testthat::skip_if_not_installed("ensembldb")
  testthat::skip_if_not_installed("AnnotationFilter")
  if (is.null(.exonly_test_cache$an))
    .exonly_test_cache$an <- exonly_annotation(EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)
  .exonly_test_cache$an
}

## ---- shared assertions --------------------------------------------------------------------------

## The message of the error a call raises, or NA if it raises none.
exonly_test_error_message <- function(expr) {
  tryCatch({ force(expr); NA_character_ }, error = function(e) conditionMessage(e))
}

## The feature columns as a plain data.frame, to compare two tables without their attributes, which name
## different sources.
exonly_test_bare <- function(ft, cols = c("gene", "seqn", "id", "cls", "start", "end", "bp")) {
  d <- data.table::as.data.table(ft)
  as.data.frame(lapply(cols, function(k) d[[k]]), col.names = cols, stringsAsFactors = FALSE)
}

exonly_test_warning_messages <- function(expr) {
  ws <- character()
  withCallingHandlers(force(expr),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  ws
}

## ---- a knockout pair ---------------------------------------------------------------------------

## One contig of 400 kb with 31 genes: G01 to G30, 10 kb apart, and GLONG (40 kb), with three coding exons
## each. The fragments of both samples lie evenly at random, the test sample is 1.2 times as deep, and a
## tenth of the fragments carry a barcode outside the set (BC9). Three changes are planted:
##   G05    the test sample has no cut site in E2 or within 400 bp of it: a deletion. The window is empty;
##          the stretch is about 1 kb, which is not long.
##   GLONG  the control has five times the fragments over 4 kb around E2. The window of the test sample is
##          not empty, but the stretch is long.
##   G20    the same over 650 bp, a peak that closed: neither empty nor long.
## Every transcript begins with an exon without coding sequence (GLONG with two), and G20 is on the minus
## strand. So E2 is exon 3 of its transcript, and exon 4 in GLONG.
fx_ko_blocks <- function() {
  one <- function(tx, gene, strand, coding, noncoding)
    data.frame(tx_id = tx, gene = gene, seqn = "11", strand = strand,
               start = c(coding, coding, noncoding), end = c(coding, coding, noncoding) + 149L,
               type = rep(c("CDS", "exon", "exon"), c(length(coding), length(coding), length(noncoding))))
  do.call(rbind, c(lapply(1:30, function(i) {
    minus <- i == 20L
    one(sprintf("T%02d", i), sprintf("G%02d", i), if (minus) "-" else "+", i * 10000L + c(1000L, 4000L, 6850L),
        i * 10000L + if (minus) 8000L else 300L)                 # the first exon is upstream: to the right on the minus strand
  }), list(one("TL", "GLONG", "+", c(320001L, 340001L, 359851L), c(318001L, 319001L)))))
}
fx_ko_sites <- function(seed = 11L) {
  if (!is.null(.exonly_test_cache$ko_sites)) return(.exonly_test_cache$ko_sites)
  set.seed(seed)
  L <- 400000L
  ft <- exonly_features(exonly_annotation(fx_ko_blocks()))
  frag <- function(n, lo = 0L, hi = L) {                # n fragments of 50 to 300 bp, both ends in (lo, hi]
    len <- sample(50:300, n, replace = TRUE); s <- lo + floor(stats::runif(n) * (hi - lo - len))
    data.frame(start = as.integer(s), end = as.integer(s + len))
  }
  bc <- function(f) { f$bc <- sample(c("BC1", "BC2", "BC9"), nrow(f), replace = TRUE, prob = c(0.45, 0.45, 0.1)); f[order(f$start, f$end), ] }
  e2 <- function(g) ft$start[ft$gene == g & ft$id == "E2"]
  ctrl <- rbind(frag(55000L), frag(2300L, e2("GLONG") - 2000L, e2("GLONG") + 2150L), frag(360L, e2("G20") - 250L, e2("G20") + 400L))
  test <- frag(66000L)
  gone <- c(e2("G05") - 400L, e2("G05") + 549L)
  test <- test[!((test$start + 1L >= gone[1] & test$start + 1L <= gone[2]) | (test$end >= gone[1] & test$end <= gone[2])), ]
  .exonly_test_cache$ko_sites <- list(features = ft, ctrl = bc(ctrl), test = bc(test), deleted = gone)
  .exonly_test_cache$ko_sites
}

## What exonly_windows() must return for this pair, counted by comparing every cut site with every window.
## The tests of the screen use it, so they need no fragment file.
fx_ko_windows <- function(x = fx_ko_sites(), flank = 150L, grid = 25L, near = 25000L, bb = 500L, tb = 100L) {
  ## counted once; a test that changes a count takes a copy first
  if (!is.null(.exonly_test_cache$ko_windows)) return(.exonly_test_cache$ko_windows)
  pos <- function(f) { f <- f[f$bc != "BC9", ]; c(f$start + 1L, f$end) }
  pc <- pos(x$ctrl); pk <- pos(x$test)
  e <- as.data.frame(x$features); e <- e[e$cls == "exon", ]
  lo <- pmax(0L, (e$start - 1L - flank) %/% grid) * grid       # a window holds the positions lo + 1 to hi
  hi <- ((e$end - 1L + flank) %/% grid + 1L) * grid
  n_in <- function(p) vapply(seq_along(lo), function(i) sum(p > lo[i] & p <= hi[i]), 0)
  rest <- function(p) vapply(seq_along(lo), function(i) {
    j <- which(e$gene == e$gene[i]); q <- p[p > min(lo[j]) & p <= max(hi[j])]
    inw <- rep(FALSE, length(q)); for (k in j) inw <- inw | (q > lo[k] & q <= hi[k])
    sum(!inw) }, 0)
  cells <- function(p) (max(p) - 1L) %/% grid + 1L
  m <- max(cells(pc), cells(pk)) %/% (bb %/% grid)
  bg <- function(p) {
    v <- tabulate((p - 1L) %/% bb + 1L, m)
    vapply(seq_along(lo), function(i) {
      mid <- ((lo[i] %/% grid + hi[i] %/% grid - 1L) %/% 2L) %/% (bb %/% grid) + 1L
      stats::median(v[max(1L, mid - near %/% bb):min(m, mid + near %/% bb)]) }, 0) / bb
  }
  w <- data.table::data.table(gene = e$gene, id = e$id, exon_number = e$exon_number, seqn = e$seqn, start = e$start, end = e$end,
                              win_start = lo + 1L, win_end = hi, bp = hi - lo, ctrl = n_in(pc), tg = n_in(pk),
                              rest_ctrl = rest(pc), rest_tg = rest(pk), bg_ctrl = bg(pc), bg_tg = bg(pk))
  data.table::setattr(w, "exonly_windows", list(
    flank = flank, grid = grid, near = near, background_bin = bb, track = tb, contigs = "11",
    dropped_contigs = character(0), cells_ctrl = c("11" = cells(pc)), cells_tg = c("11" = cells(pk)),
    windows = nrow(w), genes = length(unique(w$gene))))
  data.table::setattr(w, "exonly_track", list(bin = tb, control = list("11" = tabulate((pc - 1L) %/% tb + 1L)),
                                             test = list("11" = tabulate((pk - 1L) %/% tb + 1L))))
  .exonly_test_cache$ko_windows <- w
  w
}

## the same pair as two bgzipped, tabix-indexed fragment files
fx_ko_files <- function(x = fx_ko_sites(), split = FALSE) {
  key <- if (split) "ko_files_split" else "ko_files"
  if (!is.null(.exonly_test_cache[[key]])) return(.exonly_test_cache[[key]])
  d <- tempfile("exonly-ko-"); dir.create(d)
  one <- function(f, name) {
    p <- file.path(d, paste0(name, ".tsv"))
    data.table::fwrite(data.frame("11", f$start, f$end, f$bc, 1L), p, sep = "\t", col.names = FALSE, quote = FALSE)
    gz <- Rsamtools::bgzip(p, paste0(p, ".gz"), overwrite = TRUE); Rsamtools::indexTabix(gz, format = "bed")
    exonly_fragments(gz, barcodes = c("BC1", "BC2"), name = name)
  }
  out <- if (split) { i <- seq_len(nrow(x$ctrl)) %% 2L == 0L
                      list(control = list(one(x$ctrl[i, ], "ctrl_a"), one(x$ctrl[!i, ], "ctrl_b")), test = one(x$test, "test")) }
         else list(control = one(x$ctrl, "ctrl"), test = one(x$test, "test"))
  .exonly_test_cache[[key]] <- out
  out
}

## ---- shared by several files ---------------------------------------------------------------------

fx_three <- function(cts) {
  do.call(rbind, lapply(split(cts, factor(cts$gene, levels = unique(cts$gene))), function(g) {
    e2 <- g[g$id == "E2", ]
    a <- e2; a$ctrl <- floor(e2$ctrl / 2); a$tg <- floor(e2$tg / 2); a$bp <- 125L
    b <- e2; b$id <- "E3"; b$ctrl <- e2$ctrl - a$ctrl; b$tg <- e2$tg - a$tg; b$bp <- 125L
    i2 <- g[g$id == "I1", ]; i2$id <- "I2"; i2$bp <- 100L; i2$ctrl <- 0; i2$tg <- 0
    out <- rbind(g[g$id != "E2", ], a, i2, b); rownames(out) <- NULL; out
  }))
}

fx_counts <- function(n = 300L, fold = 2.5, n_win = 12L) {
  g <- sprintf("G%03d", seq_len(n))
  base <- round(exp(seq(log(4000), log(160), length.out = n)))   # se increases down the table
  ec1 <- base; ec2 <- round(base * 0.8); ic <- round(base * 2.2); it <- round(ic * 1.1)
  se <- sqrt(1.9284 / base)
  per <- max(2L, n %/% n_win)        # the guard tests use a six-gene table
  q <- stats::qnorm((((seq_len(n) - 1L) %% per) + 0.5) / per)
  et <- exp((0.012 + se) * q) * it * (ec1 + ec2) / ic            # the gene's total exonic test count
  t2 <- round(ec2 * 1.1); t1 <- round(et - t2)                   # E2 flat, E1 carries the whole move
  t1[1] <- round(ec1[1] * 1.1 * fold); t2[1] <- round(ec2[1] * 1.1 * fold)   # both, for gene 1
  do.call(rbind, lapply(seq_len(n), function(i) data.frame(
    gene = g[i], id = c("E1", "I1", "E2"), cls = c("exon", "intron", "exon"),
    bp = c(200L, 1500L, 250L), ctrl = c(ec1[i], ic[i], ec2[i]),
    tg = c(t1[i], it[i], t2[i]), stringsAsFactors = FALSE)))
}

fx_tg <- function(n = 300L, fold = 2.5, hit = "G001", in_control = 0L) {
  cts <- fx_three(fx_counts(n, fold)); g <- unique(cts$gene)
  p <- rbind(
    data.frame(gene = g, from = "E1", to = "E1", intron = 0L, ctrl = 200L, tg = 220L),
    data.frame(gene = g, from = "E1", to = "E2", intron = 1500L, ctrl = 0L,
               tg = as.integer(seq_along(g) %% 10L == 0L)),
    data.frame(gene = g, from = "E2", to = "E3", intron = 100L, ctrl = 3L, tg = 3L))
  p$tg[p$gene %in% hit & p$to == "E2"] <- 80L
  p$ctrl[p$gene %in% hit & p$to == "E2"] <- in_control
  p <- p[p$ctrl + p$tg > 0L, ]
  l <- data.frame(length = 1:1000, ctrl = 0, tg = 0)
  l$ctrl[1:400] <- 100; l$tg[1:500] <- 100; l$ctrl[900] <- 300; l$tg[900] <- 400
  attr(cts, "exonly_pairs") <- list(pairs = p, lengths = l)
  cts
}

fx_gene <- function(blocks = list(E1 = 200L, I1 = 1500L, E2 = 150L, I2 = 900L, E3 = 125L), up = 3, joined = 80L, n = 300L) {
  g <- sprintf("G%03d", seq_len(n)); set.seed(5); base <- round(exp(seq(log(3000), log(200), length.out = n)))
  one <- function(i) { k <- length(blocks); ex <- startsWith(names(blocks), "E"); own <- i == 1L
    ctrl <- if (own) pmax(6, round(ifelse(ex, 900 / sum(ex), 1200 / sum(!ex)))) else round(ifelse(ex, base[i] / sum(ex), 2 * base[i] / sum(!ex)))
    tg <- if (own) round(ctrl * ifelse(ex, up, 1)) else stats::rpois(k, ctrl * exp(stats::rnorm(1, 0, 0.03)))
    data.frame(gene = g[i], id = names(blocks), cls = ifelse(ex, "exon", "intron"), bp = unlist(blocks), ctrl = ctrl, tg = tg) }
  cts <- do.call(rbind, lapply(seq_len(n), one)); rownames(cts) <- NULL
  last <- utils::tail(names(blocks), 1L); total <- sum(unlist(blocks)[!startsWith(names(blocks), "E")])
  p <- rbind(data.frame(gene = g, from = "E1", to = "E1", intron = 0L, ctrl = 200L, tg = 220L),
             data.frame(gene = "G001", from = "E1", to = last, intron = as.integer(total), ctrl = 0L, tg = joined))
  attr(cts, "exonly_pairs") <- list(pairs = p, lengths = data.frame(length = 1:500, ctrl = 100, tg = 100))
  own <- cts[cts$gene == "G001", ]; end <- 20000L + cumsum(own$bp); ft <- data.frame(gene = "G001", seqn = "11", id = own$id, cls = own$cls, start = end - own$bp + 1L, end = end)
  d <- tempfile("gene-"); dir.create(d)
  lib <- function(v, name) {
    s <- sort(unlist(lapply(seq_len(nrow(ft)), function(i) sample(ft$start[i]:ft$end[i], v[i], replace = TRUE)))); if (length(s) %% 2L) s <- c(19900L, s)
    a <- s[c(TRUE, FALSE)]; b <- s[c(FALSE, TRUE)]; f <- data.frame("11", a - 1L, pmax(b, a), "BC1", 1L); f <- f[order(f[[2]], f[[3]]), ]
    q <- file.path(d, paste0(name, ".tsv")); utils::write.table(f, q, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    gz <- Rsamtools::bgzip(q, paste0(q, ".gz")); Rsamtools::indexTabix(gz, format = "bed"); exonly_fragments(gz, name = name)
  }
  list(counts = cts, features = ft, control = lib(own$ctrl, "WT"), test = lib(own$tg, "Tg"), dir = d)
}

page_text <- function(fig) {
  out <- character()
  walk <- function(g) {
    if (inherits(g, "text"))
      out <<- c(out, vapply(as.list(g$label), function(l) if (is.character(l)) l else paste(deparse(l), collapse = ""), ""))
    for (ch in g$children) walk(ch)
  }
  walk(fig$grob)
  out
}

