## Reading fragment files: the counting rule, the index, the barcodes and the checks around a pass. The
## fixtures are written to tempdir() and are small enough to count by hand.
##
## An index that belongs to another data file is not tested: a small file fits in one bgzf block, so even
## the wrong index finds its data.
##
## Subsets are in base R, because data.table syntax in a test file works under R CMD check but not under
## testthat::test_dir().

## ---- the fixture -------------------------------------------------------------------------------

## Gene Gx tiles 1001-2000 without a gap or an overlap: exons of 200 bp, introns of 300 and 100 bp.
io_features <- function(seqn = "chr1", gene = "Gx") {
  d <- data.table::data.table(
    gene = gene, seqn = seqn,
    id    = c("E1", "I1", "E2", "I2", "E3"),
    cls   = c("exon", "intron", "exon", "intron", "exon"),
    start = c(1001L, 1201L, 1501L, 1701L, 1801L),
    end   = c(1200L, 1500L, 1700L, 1800L, 2000L))
  d$bp <- d$end - d$start + 1L
  d
}

## Six fragments, 0-based and half-open. The two cut sites of a fragment are start + 1 and end.
##   start  end   bc     cut sites        feature
##    1050 1100   A-1    1051, 1100       E1, E1
##    1250 1600   A-1    1251, 1600       I1, E2
##    1250 1600   Z-1    (barcode not in the set)
##     990 1005   B-1     991, 1005       outside the gene, E1
##    1990 2100   B-1    1991, 2100       E3, outside the gene
##    1750 1760   A-1    1751, 1760       I2, I2
## With the barcodes A-1 and B-1: E1 3, I1 1, E2 1, I2 2, E3 1, and 2 ends outside.
## With no barcode set:           E1 3, I1 2, E2 2, I2 2, E3 1.
io_fragfile <- function(seqn = "chr1", index_name = c("default", "base"), bc_suffix = "") {
  index_name <- match.arg(index_name)
  d <- data.table::data.table(
    seqn  = seqn,
    start = c(1050L,  1250L, 1250L,  990L, 1990L, 1750L),
    end   = c(1100L,  1600L, 1600L, 1005L, 2100L, 1760L),
    bc    = paste0(c("A-1", "A-1", "Z-1", "B-1", "B-1", "A-1"), bc_suffix),
    k     = 1L)
  data.table::setorder(d, seqn, start)
  io_write(d, index_name)
}

## Writes a table, or lines as they are, to a bgzipped and indexed file.
io_write <- function(d, index_name = "default") {
  dir <- file.path(tempdir(), paste0("io", as.integer(stats::runif(1L, 1, 1e9))))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  raw <- file.path(dir, "sample.tsv")
  if (is.character(d)) writeLines(d, raw)
  else data.table::fwrite(d, raw, sep = "\t", col.names = FALSE)
  gz <- Rsamtools::bgzip(raw, file.path(dir, "sample.tsv.gz"))
  tbi <- suppressWarnings(Rsamtools::indexTabix(gz, format = "bed"))
  if (identical(index_name, "base")) {
    ## the index is called sample.tbi, not sample.tsv.gz.tbi
    alt <- file.path(dir, "sample.tbi")
    file.rename(tbi, alt); tbi <- alt
  }
  list(path = gz, index = tbi, dir = dir)
}

io_handle <- function(seqn = "chr1", barcodes = c("A-1", "B-1"), index_name = "default",
                      index = NULL, name = "fixture", bc_suffix = "") {
  f <- io_fragfile(seqn, index_name, bc_suffix)
  exonly_fragments(f$path, index = index, barcodes = barcodes, name = name)
}

io_stats <- function(x) attr(x, "exonly_count", exact = TRUE)$stats


## ---- the counting rule -------------------------------------------------------------------------

test_that("a cut site is each END of a fragment, and each one lands in exactly one feature", {
  x <- io_handle()
  r <- exonly_count(x, io_features())
  expect_identical(r$id, c("E1", "I1", "E2", "I2", "E3"))
  expect_identical(r$n, c(3L, 1L, 1L, 2L, 1L))
  expect_identical(sum(r$n[r$cls == "exon"]), 5L)
  expect_identical(sum(r$n[r$cls == "intron"]), 3L)
  st <- io_stats(r)
  expect_identical(as.integer(st[["windows"]]), 1L)
  expect_identical(as.integer(st[["lines"]]), 6L)
  ## all fragments but the one with Z-1
  expect_identical(as.integer(st[["kept_frags"]]), 5L)
  expect_identical(as.integer(st[["sites"]]), 8L)
  expect_identical(as.integer(st[["outside"]]), 2L)     # 991 and 2100
  expect_identical(as.integer(st[["unassigned"]]), 0L)  # a tiled table loses nothing
  expect_identical(as.integer(st[["malformed"]]), 0L)
  expect_identical(as.integer(st[["empty"]]), 0L)
  expect_identical(as.integer(st[["no_barcode"]]), 0L)
  expect_identical(attr(r, "exonly_count")$cut_sites, sum(as.numeric(r$n)))
})

test_that("barcodes = NULL counts every fragment and the handle says so", {
  x <- io_handle(barcodes = NULL)
  expect_null(x$barcodes)
  r <- exonly_count(x, io_features())
  expect_identical(r$n, c(3L, 2L, 2L, 2L, 1L))
  ## NA, because 0 would mean an empty barcode set
  expect_true(is.na(attr(r, "exonly_count")$barcodes))
  expect_identical(as.integer(io_stats(r)[["kept_frags"]]), 6L)
  expect_identical(as.integer(io_stats(r)[["sites"]]), 10L)
  chk <- exonly_check(x, io_features(), verbose = FALSE)
  expect_identical(chk$status[chk$check == "barcodes"], "warning")
  expect_match(chk$detail[chk$check == "barcodes"], "NO barcode set")
  ## without a set there is no overlap to report
  expect_false("barcode overlap" %in% chk$check)
})

test_that("a correct pass is silent, and verbose reports through message()", {
  x <- io_handle()
  expect_silent(exonly_count(x, io_features()))
  expect_message(exonly_count(x, io_features(), verbose = TRUE), "fixture")
})


## ---- contig names ------------------------------------------------------------------------------

test_that("the prefix is derived from the index, in both conventions", {
  expect_identical(io_handle("chr1")$prefix, "chr")
  expect_identical(io_handle("1")$prefix, "")
  ## a feature table of either convention counts correctly against a file of the other
  expect_identical(exonly_count(io_handle("chr1"), io_features("1"))$n, c(3L, 1L, 1L, 2L, 1L))
  expect_identical(exonly_count(io_handle("1"), io_features("chr1"))$n, c(3L, 1L, 1L, 2L, 1L))
})

test_that("a chr-prefixed query that matches nothing is an ERROR, not a table of zeros", {
  ## For a contig that the index lacks, tabix returns no lines and no error, which would read as zero counts.
  x <- io_handle("1")
  m <- exonly_test_error_message(exonly_count(x, io_features("chrchr1")))
  expect_false(is.na(m))
  expect_match(m, "not in the tabix index")
  expect_match(m, "chrchr1")
  expect_match(m, "all-or-nothing")
  ## exonly_check() reports the same before the pass
  m2 <- exonly_test_error_message(exonly_check(x, io_features("chrchr1"), verbose = FALSE))
  expect_match(m2, "contigs:")
  expect_match(m2, "prefix")
  expect_match(m2, "returning zeros")
})

test_that("a contig the index lacks is a decision before the pass, not an abort during it", {
  ## scanTabix() fails for a whole batch of windows when the contig of one is missing.
  x <- io_handle("chr1")
  ft <- data.table::rbindlist(list(io_features("chr1", "Gx"), io_features("chr9", "Gy")))
  m <- exonly_test_error_message(exonly_count(x, ft))
  expect_match(m, "all-or-nothing")
  expect_match(m, "missing: chr9")
  ## "drop" leaves the gene out instead of giving it zeros, and the warning says so
  expect_warning(exonly_count(x, ft, missing_contigs = "drop"), "chr9")
  expect_warning(exonly_count(x, ft, missing_contigs = "drop"), "SHORTER")
  r <- suppressWarnings(exonly_count(x, ft, missing_contigs = "drop"))
  expect_identical(r$n[r$gene == "Gx"], c(3L, 1L, 1L, 2L, 1L))
  expect_identical(sum(r$gene == "Gy"), 0L)
  expect_identical(attr(r, "exonly_count")$dropped_genes, 1L)
  expect_identical(attr(r, "exonly_count")$genes, 1L)
})


## ---- the index ---------------------------------------------------------------------------------

test_that("an index whose name is not <path>.tbi is found, and said to be unusual", {
  f <- io_fragfile("chr1", "base")
  expect_false(file.exists(paste0(f$path, ".tbi")))
  x <- exonly_fragments(f$path, barcodes = c("A-1", "B-1"))     # found without being named
  expect_identical(x$index, f$index)
  ## the rule that found the index is recorded
  expect_identical(x$index_rule, "stem + .tbi")
  expect_identical(exonly_count(x, io_features())$n, c(3L, 1L, 1L, 2L, 1L))
  ## exonly_check() reports an unusual name as info rather than ok
  chk <- exonly_check(x, io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "index"], "info")
  expect_match(chk$detail[chk$check == "index"], "stem \\+ \\.tbi")
  ## an explicit path works too
  y <- exonly_fragments(f$path, index = f$index, barcodes = c("A-1", "B-1"))
  expect_identical(y$index, f$index)
  expect_identical(y$index_rule, "given")
})

test_that("a missing file, a missing index and a wrong index path all name what was tried", {
  expect_match(exonly_test_error_message(exonly_fragments("/no/such/frag.tsv.gz")),
               "fragment file not found")
  f <- io_fragfile("chr1", "default")
  file.remove(f$index)
  m <- exonly_test_error_message(exonly_fragments(f$path))
  expect_match(m, "no tabix index found")
  expect_match(m, "Tried:")
  expect_match(m, "sample\\.tsv\\.gz\\.tbi")   # the paths tried are listed
  expect_match(m, "sample\\.tbi")
  expect_match(exonly_test_error_message(exonly_fragments(f$path, index = "/no/such.tbi")),
               "the index given does not exist")
})

test_that("a stale index is reported rather than left to stderr", {
  f <- io_fragfile("chr1", "default")
  Sys.setFileTime(f$index, Sys.time() - 86400)
  x <- exonly_fragments(f$path, barcodes = c("A-1", "B-1"))
  chk <- exonly_check(x, io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "index age"], "warning")
  expect_match(chk$detail[chk$check == "index age"], "hts_idx_load3")
  ## the message gives both dates, which tell a harmless case from a dangerous one
  expect_match(chk$detail[chk$check == "index age"], "index .*, data ")
})


## ---- barcodes ----------------------------------------------------------------------------------

test_that("group = NULL means every barcode supplied, and the breadth of the set is reported", {
  d <- data.frame(barcode = c("A-1", "B-1", "C-1"), celltype = c("Beta", "Beta", "Macro"))
  bc <- exonly_barcodes(d)
  expect_length(bc, 3L)
  m <- attr(bc, "exonly_barcodes")
  expect_identical(m$n_supplied, 3L)
  expect_null(m$group)
  ## nothing was selected, so no group is recorded
  expect_identical(nrow(attr(bc, "exonly_groups")), 0L)
  ## the check says that every barcode was taken, since the counts do not show it
  x <- io_handle(barcodes = bc)
  chk <- exonly_check(x, io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "groups"], "info")
  expect_match(chk$detail[chk$check == "groups"], "every barcode supplied")
})

test_that("a group value the column does not have is an error listing what it does have", {
  d <- data.frame(barcode = c("A-1", "B-1", "C-1"), celltype = c("Beta", "Beta", "Macro"))
  m <- exonly_test_error_message(exonly_barcodes(d, group = list(celltype = "beta")))
  expect_match(m, "column 'celltype' has no value\\(s\\)")
  expect_match(m, "Beta")
  expect_match(m, "Macro")
})

test_that("a label that stands for a set of values is refused, \"all cells\" included", {
  d <- data.frame(barcode = c("A-1", "B-1", "C-1"),
                  celltype = c("Beta", "Alpha", "Macro"))
  m <- exonly_test_error_message(exonly_barcodes(d, group = list(celltype = "all cells")))
  expect_match(m, "has no value\\(s\\) \"all cells\"")
  expect_match(m, "has to be written out")
  ## written out, the types work, and the ones left out are recorded
  bc <- exonly_barcodes(d, group = list(celltype = c("Beta", "Alpha")))
  expect_length(bc, 2L)
  g <- attr(bc, "exonly_groups")
  expect_identical(g$value[!g$kept], "Macro")
  expect_identical(g$n[!g$kept], 1L)
  ## the check warns about the types left out
  chk <- exonly_check(io_handle(barcodes = bc), io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "group celltype"], "warning")
  expect_match(chk$detail[chk$check == "group celltype"], "LEAVES OUT Macro \\(1\\)")
})

test_that("several grouping columns are AND-ed and several values OR-ed", {
  d <- data.frame(barcode = paste0(LETTERS[1:4], "-1"),
                  sample = c("s1", "s1", "s2", "s2"),
                  celltype = c("Beta", "Alpha", "Beta", "Macro"))
  expect_identical(as.character(exonly_barcodes(
    d, group = list(sample = "s1", celltype = c("Beta", "Alpha")))), c("A-1", "B-1"))
  expect_identical(as.character(exonly_barcodes(
    d, group = list(sample = "s2", celltype = "Beta"))), "C-1")
  ## Several columns need a named list. A vector means several values of one column, and `by` has to name that
  ## column when there is more than one.
  expect_match(exonly_test_error_message(exonly_barcodes(d, group = "Beta")),
               "not which column it refers to")
  expect_match(exonly_test_error_message(
    exonly_barcodes(d, group = c(sample = "s2", celltype = "Beta"))),
    "not which column it refers to")
  expect_identical(as.character(exonly_barcodes(d, group = c("Beta", "Alpha"), by = "celltype")),
                   c("A-1", "B-1", "C-1"))
  ## both values exist, but not together
  expect_match(exonly_test_error_message(exonly_barcodes(
    d, group = list(sample = "s1", celltype = "Macro"))), "no barcode has sample \"s1\" together with celltype \"Macro\"")
  ## one of the two values is missing in this sample, and the record counts this sample only
  expect_match(exonly_test_error_message(exonly_barcodes(
    d, group = list(sample = "s1", celltype = c("Beta", "Macro")))), "\"Macro\"")
  d$celltype[2] <- NA
  g <- attr(exonly_barcodes(d, group = list(sample = "s1", celltype = "Beta")), "exonly_groups")
  g <- g[g$column == "celltype"]
  expect_setequal(g$value, c("Beta", "(missing)"))
  expect_identical(g$n, c(1L, 1L))
  expect_identical(g$kept[g$value == "(missing)"], FALSE)
  expect_match(exonly_test_error_message(exonly_barcodes("cells/barcodes.tsv")), "no such file")
})

test_that("the library suffix is diagnosed where it is measurable, and in both directions", {
  ## A barcode may end in _1 without that being a library suffix, so exonly_barcodes() is silent. The mismatch
  ## shows only against the fragment file.
  sfx <- c("A-1_1", "B-1_1")
  expect_silent(exonly_barcodes(sfx))
  expect_identical(as.character(exonly_barcodes(sfx, strip_suffix = TRUE)), c("A-1", "B-1"))
  expect_identical(attr(exonly_barcodes(sfx, strip_suffix = TRUE),
                        "exonly_barcodes")$n_stripped, 2L)
  ## the -1 of 10x barcodes is not a library suffix, and a strip that removes nothing warns
  expect_warning(exonly_barcodes(c("A-1", "B-1"), strip_suffix = TRUE), "removed nothing")
  expect_identical(as.character(suppressWarnings(
    exonly_barcodes(c("A-1", "B-1"), strip_suffix = TRUE))), c("A-1", "B-1"))

  ## the set carries the suffix and the file does not
  m <- exonly_test_error_message(
    exonly_check(io_handle(barcodes = sfx), io_features(), verbose = FALSE, time = FALSE))
  expect_match(m, "ZERO overlap")
  expect_match(m, "strip_suffix = TRUE")
  ## the file carries it and the set does not, so strip_suffix would be the wrong advice
  m2 <- exonly_test_error_message(
    exonly_check(io_handle(barcodes = c("A-1", "B-1"), bc_suffix = "_1"), io_features(),
                 verbose = FALSE, time = FALSE))
  expect_match(m2, "ZERO overlap")
  expect_match(m2, "FILE's barcodes carry a trailing _<digits>")
})

test_that("duplicates are removed and counted, because they mean the set spans libraries", {
  bc <- exonly_barcodes(c("A-1", "A-1", "B-1"))
  expect_silent(exonly_barcodes(c("A-1", "A-1", "B-1")))
  expect_length(bc, 2L)
  expect_identical(attr(bc, "exonly_barcodes")$n_duplicates, 1L)
  expect_identical(attr(bc, "exonly_barcodes")$n_supplied, 3L)
  chk <- exonly_check(io_handle(barcodes = bc), io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "barcode dupes"], "warning")
  expect_match(chk$detail[chk$check == "barcode dupes"], "1 duplicate barcode")
})

test_that("an empty barcode set is an error rather than a table of zeros", {
  ## An empty set can be made, but the check and the counter refuse it.
  bc <- exonly_barcodes(character())
  expect_length(bc, 0L)
  m <- exonly_test_error_message(
    exonly_check(io_handle(barcodes = bc), io_features(), verbose = FALSE, time = FALSE))
  expect_match(m, "the barcode set is empty")
  expect_match(m, "every odds ratio NaN")
  expect_match(exonly_test_error_message(exonly_count(io_handle(barcodes = bc), io_features())),
               "counted ZERO cut sites")
  ## a group that selects nothing is refused before that, by its value
  d <- data.frame(barcode = c("A-1", "B-1"), celltype = "Beta")
  expect_match(exonly_test_error_message(exonly_barcodes(d, group = list(celltype = "Macro"))),
               "has no value\\(s\\)")
})

test_that("zero barcode overlap is refused by the counter as well as by the check", {
  ## A table of zeros has the right shape and cannot be told from a result, so the counter refuses it.
  x <- io_handle(barcodes = exonly_barcodes(c("A-1_1", "B-1_1")))
  m <- exonly_test_error_message(exonly_count(x, io_features()))
  expect_match(m, "counted ZERO cut sites")
  expect_match(m, "strip_suffix")
  expect_match(m, "allow_zero = TRUE")
  ## With allow_zero = TRUE the tally shows the cause: 6 lines were read and no fragment was kept.
  r <- exonly_count(x, io_features(), allow_zero = TRUE)
  expect_identical(sum(r$n), 0L)
  st <- io_stats(r)
  expect_identical(as.integer(st[["lines"]]), 6L)
  expect_identical(as.integer(st[["kept_frags"]]), 0L)
  expect_identical(as.integer(st[["no_barcode"]]), 1L)
  expect_identical(as.integer(st[["empty"]]), 0L)
  expect_match(exonly_test_error_message(
    exonly_count(x, io_features(), allow_zero = "yes")), "single TRUE or FALSE")
})


## ---- the tally ---------------------------------------------------------------------------------

test_that("the tally separates a window the file had nothing in from one no barcode matched", {
  x <- io_handle("chr1")
  ft <- data.table::rbindlist(list(io_features("chr1", "Gx"), io_features("chr1", "Gy")))
  ## Gy is moved to where the file has no fragment
  ft$start[6:10] <- ft$start[6:10] + 500000L
  ft$end[6:10] <- ft$end[6:10] + 500000L
  r <- exonly_count(x, ft)
  st <- io_stats(r)
  expect_identical(as.integer(st[["windows"]]), 2L)
  expect_identical(as.integer(st[["empty"]]), 1L)       # Gy: no fragment overlapped
  expect_identical(as.integer(st[["no_barcode"]]), 0L)
  expect_identical(sum(r$n[r$gene == "Gy"]), 0L)
})

test_that("a coordinate that does not parse as an integer is counted and warned about", {
  ## An empty start field is the only malformed coordinate that can be indexed. It is then read as NA without
  ## a warning, and the cut site would be lost in silence.
  f <- io_write(c("chr1\t1050\t1100\tA-1\t1",
                  "chr1\t\t1600\tA-1\t1",        # start field empty -> NA
                  "chr1\t1750\t1760\tA-1\t1"))
  x <- exonly_fragments(f$path, barcodes = "A-1", name = "malformed")
  expect_warning(exonly_count(x, io_features()), "did not parse as integers")
  r <- suppressWarnings(exonly_count(x, io_features()))
  ## 1051, 1100 -> E1, E1; the NA start is lost; 1600 -> E2; 1751, 1760 -> I2, I2
  expect_identical(r$n, c(2L, 0L, 1L, 2L, 0L))
  st <- io_stats(r)
  expect_identical(as.integer(st[["malformed"]]), 1L)
  expect_identical(as.integer(st[["lines"]]), 3L)
  expect_identical(as.integer(st[["sites"]]), 5L)      # 6 ends, one of them unparseable
  expect_identical(as.integer(st[["outside"]]), 0L)    # an NA is malformed, never "outside"
  expect_identical(as.integer(st[["unassigned"]]), 0L)
})

test_that("a BED of intervals is named as such instead of dying on a missing column", {
  f <- io_write(c("chr1\t1050\t1100", "chr1\t1750\t1760"))
  x <- exonly_fragments(f$path, barcodes = c("A-1", "B-1"), name = "bed")
  m <- exonly_test_error_message(exonly_count(x, io_features()))
  expect_match(m, "3 tab-separated field\\(s\\), not the 5")
  expect_match(m, "A peak matrix or a BED of intervals is not a fragments file")
  expect_match(m, "chr1:1001-2000")      # the window is named, so the gene can be found
})


## ---- the feature table -------------------------------------------------------------------------

test_that("an interleaved feature table is refused: the counts are bound positionally", {
  ft <- data.table::rbindlist(list(io_features("chr1", "Gx"), io_features("chr1", "Gy"),
                                   io_features("chr1", "Gx")))
  expect_match(exonly_test_error_message(exonly_count(io_handle(), ft)),
               "not contiguous")
  ## refused with validate = FALSE too, because counts are assigned to rows by position
  expect_match(exonly_test_error_message(exonly_count(io_handle(), ft, validate = FALSE)),
               "not contiguous")
})

test_that("a table that does not tile is refused at EVERY setting of validate", {
  ft <- io_features()
  ft$end[1L] <- 1150L                       # a 50 bp gap between E1 and I1
  expect_match(exonly_test_error_message(exonly_count(io_handle(), ft)), "TILE")
  ## Positions are assigned with findInterval() on the feature starts, which equals findOverlaps() only while
  ## the features tile.
  st <- ft$start; en <- ft$end
  pos <- c(1100L, 1175L, 1250L)             # 1175 is in the gap
  expect_identical(findInterval(pos, st), c(1L, 1L, 2L))
  fo <- IRanges::findOverlaps(IRanges::IRanges(pos, pos), IRanges::IRanges(st, en),
                              select = "first")
  expect_identical(as.integer(fo), c(1L, NA_integer_, 2L))
  ## a site in the gap would be counted in the exon before it, so validate = FALSE does not allow it either
  expect_identical(tabulate(findInterval(pos, st), 5L), c(2L, 1L, 0L, 0L, 0L))
  expect_identical(tabulate(as.integer(fo)[!is.na(fo)], 5L), c(1L, 1L, 0L, 0L, 0L))
  expect_match(exonly_test_error_message(exonly_count(io_handle(), ft, validate = FALSE)), "TILE")
  ## an overlap is refused in the same way
  ov <- io_features(); ov$start[2L] <- 1150L
  expect_match(exonly_test_error_message(exonly_count(io_handle(), ov, validate = FALSE)), "TILE")
  ## this table lacks the attribute that marks a validated one
  expect_true(is.null(attr(ft, "exonly", exact = TRUE)))
})

test_that("validate = FALSE is not free: it lets through two SILENT losses of cut sites", {
  ## The tiling check always runs. These two errors are found only by validate = TRUE.
  x <- io_handle()
  ## 1. A feature that ends before it starts. The rows still tile, but the gene now ends at 1700, so three of
  ##    the eight cut sites are never read.
  z <- io_features(); z$end[5L] <- 1700L
  expect_match(exonly_test_error_message(exonly_count(x, z)), "end < start")
  r <- exonly_count(x, z, validate = FALSE)
  expect_identical(r$n, c(3L, 1L, 1L, 0L, 0L))
  expect_identical(sum(r$n), 5L)                  # against 8 with the table intact
  expect_identical(as.integer(io_stats(r)[["lines"]]), 4L)   # and 4 lines read, not 6
  ## 2. A gene on two contigs. All its rows are counted on the contig of the first.
  tc <- io_features(); tc$seqn[3:5] <- "chr9"
  expect_match(exonly_test_error_message(exonly_count(x, tc)), "more than one contig")
  expect_true(is.data.frame(exonly_count(x, tc, validate = FALSE)))
})

test_that("a feature table missing a required column says which columns it needs", {
  ft <- io_features(); ft$seqn <- NULL
  m <- exonly_test_error_message(exonly_count(io_handle(), ft))
  expect_match(m, "features needs the columns gene, seqn, id, cls, start, end")
  expect_match(m, "exonly_features\\(\\)")
  ## a table without rows is what an empty selection of genes or contigs gives
  expect_match(exonly_test_error_message(exonly_count(io_handle(), io_features()[0L])),
               "features has no rows")
})


## ---- a pair of samples -------------------------------------------------------------------------

test_that("exonly_counts returns a ctrl and a tg column in the feature table's row order", {
  a <- io_handle(name = "ctrl"); b <- io_handle(name = "test")
  r <- suppressMessages(exonly_counts(a, b, io_features()))
  expect_identical(names(r), c("gene", "id", "cls", "bp", "ctrl", "tg"))
  expect_identical(r$ctrl, c(3L, 1L, 1L, 2L, 1L))
  expect_identical(r$ctrl, r$tg)
  expect_identical(r$bp, c(200L, 300L, 200L, 100L, 200L))
  ## each sample has its own name and tally, so a pass that went wrong on one side can be told
  meta <- attr(r, "exonly_count")
  expect_identical(meta$control$name, "ctrl")
  expect_identical(meta$test$name, "test")
  expect_identical(as.integer(meta$control$stats[["sites"]]), 8L)
  expect_identical(as.integer(meta$test$stats[["sites"]]), 8L)
  expect_identical(as.integer(meta$control$stats[["unassigned"]]), 0L)
  expect_identical(as.integer(meta$test$stats[["unassigned"]]), 0L)
  expect_identical(meta$features, 5L)
  expect_identical(meta$genes, 1L)
})

test_that("a pair aligned to different references is refused, and absence is not a mismatch", {
  ## The header of a fragment file is the only evidence of its genome, so the hashes are compared where both
  ## files have one.
  a <- io_handle(name = "ctrl"); b <- io_handle(name = "test")
  a$reference$fasta_hash <- "aaaa"; a$reference$path <- "/ref/A"
  b$reference$fasta_hash <- "bbbb"; b$reference$path <- "/ref/B"
  m <- exonly_test_error_message(exonly_counts(a, b, io_features()))
  expect_match(m, "DIFFERENT references")
  expect_match(m, "ctrl: reference_fasta_hash=aaaa")   # both names and both hashes
  expect_match(m, "test: reference_fasta_hash=bbbb")
  expect_match(m, "/ref/A")
  ## equal hashes are silent
  b$reference$fasta_hash <- "aaaa"
  expect_silent(exonly_counts(a, b, io_features()))
  ## a hash missing on one side or on both gives a message, and the count goes on
  b$reference$fasta_hash <- NA_character_
  expect_message(exonly_counts(a, b, io_features()), "could not be checked")
  expect_message(exonly_counts(a, b, io_features()), "\"ctrl\" carries one and \"test\" does not")
  expect_message(exonly_counts(io_handle(), io_handle(), io_features()),
                 "neither file carries one")
  ## the fixture has no header
  expect_identical(length(io_handle()$reference), 0L)
})

test_that("the fixture file records no reference, and the check says that rather than guessing", {
  chk <- exonly_check(io_handle(), io_features(), verbose = FALSE, time = FALSE)
  expect_identical(chk$status[chk$check == "genome"], "info")
  expect_match(chk$detail[chk$check == "genome"], "no contig LENGTHS")
  expect_match(chk$detail[chk$check == "genome"], "cannot be checked from the file at all")
})

test_that("exonly_check passes cleanly on a correct setup and estimates the clock", {
  chk <- exonly_check(io_handle(), io_features(), verbose = FALSE)
  expect_identical(sum(chk$status == "error"), 0L)
  expect_identical(sum(chk$status == "warning"), 0L)
  expect_true("time" %in% chk$check)
  expect_identical(chk$status[chk$check == "index"], "ok")
  expect_identical(chk$status[chk$check == "index age"], "ok")
  expect_identical(chk$status[chk$check == "feature table"], "ok")
  expect_identical(chk$status[chk$check == "contigs"], "ok")
  expect_identical(chk$status[chk$check == "barcode overlap"], "ok")
  expect_identical(chk$status[chk$check == "format"], "ok")
  ## 5 of the 6 fragments carry a barcode in the set
  expect_match(chk$detail[chk$check == "barcode overlap"], "83\\.3% of 6 sampled fragments")
  ## time = FALSE drops only the estimate
  expect_false("time" %in% exonly_check(io_handle(), io_features(), verbose = FALSE,
                                        time = FALSE)$check)
  ## verbose reports every check, so all messages are collected
  ms <- character()
  withCallingHandlers(exonly_check(io_handle(), io_features(), time = FALSE),
    message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_identical(length(ms), nrow(chk) - 1L)        # chk has the time row, ms does not
  expect_true(any(grepl("^OK +contigs", ms)))
  expect_true(any(grepl("^INFO +genome", ms)))
})


## ---- arguments ---------------------------------------------------------------------------------

test_that("batch refuses a fractional value instead of truncating it", {
  expect_match(exonly_test_error_message(exonly_count(io_handle(), io_features(), batch = 2.7)),
               "whole number >= 1")
  expect_match(exonly_test_error_message(exonly_count(io_handle(), io_features(), batch = 0L)),
               "whole number >= 1")
  expect_match(exonly_test_error_message(
    exonly_count(io_handle(), io_features(), validate = NA)), "single TRUE or FALSE")
})

test_that("the counters refuse anything that is not an exonly_fragments handle", {
  expect_match(exonly_test_error_message(exonly_count("some/file.tsv.gz", io_features())),
               "must come from exonly_fragments")
  expect_match(exonly_test_error_message(
    exonly_counts("some/file.tsv.gz", io_handle(), io_features())),
    "must both come from exonly_fragments")
  expect_match(exonly_test_error_message(exonly_count(io_handle(), "not a table")),
               "features must be the data.table")
})

test_that("batch size changes speed and never a number", {
  x <- io_handle()
  for (bt in c(1L, 2L, 150L))
    expect_identical(exonly_count(x, io_features(), batch = bt)$n, c(3L, 1L, 1L, 2L, 1L))
  ## two genes with batch = 1 take two calls of scanTabix()
  ft <- data.table::rbindlist(list(io_features("chr1", "Gx"), io_features("chr1", "Gy")))
  r1 <- exonly_count(x, ft, batch = 1L)
  r2 <- exonly_count(x, ft, batch = 150L)
  expect_identical(r1$n, r2$n)
  expect_identical(io_stats(r1)[["sites"]], io_stats(r2)[["sites"]])
  expect_identical(as.integer(io_stats(r1)[["windows"]]), 2L)
})


## ---- numbering, and a misspelt argument --------------------------------------------------------

test_that("a transcription-order (biological) feature table is counted, not refused", {
  ## By default exonly_features() numbers a minus-strand gene from En to E1 along the contig.
  coord <- io_features()
  bio <- data.table::copy(coord)
  bio$id <- c("E3", "I2", "E2", "I1", "E1")
  h <- io_handle()
  a <- exonly_count(h, coord)
  b <- exonly_count(h, bio)
  expect_identical(a$n, b$n)                 # the same cut sites, only the labels differ
  expect_identical(b$id, bio$id)
  ## a numbering that runs neither way, or exons and introns that run opposite ways, is refused
  mixed <- data.table::copy(coord); mixed$id <- c("E1", "I1", "E3", "I2", "E2")
  expect_error(exonly_count(h, mixed), "numbered 1..n consecutively")
  opposite <- data.table::copy(coord); opposite$id <- c("E3", "I1", "E2", "I2", "E1")
  expect_error(exonly_count(h, opposite), "run the same way")
})

test_that("exonly_counts() refuses a misspelt argument instead of ignoring it", {
  expect_error(exonly_counts(io_handle(), io_handle(), io_features(), valdiate = FALSE),
               "unused argument")
})

