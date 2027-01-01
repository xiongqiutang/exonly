## Inputs and arguments that would otherwise give a complete but wrong, or empty, table without a message.

## ---- empty results -----------------------------------------------------------------------------

test_that("a symbol the rule removed warns and returns 0 rows; a symbol that does not exist errors", {
  ## Solo is in the annotation and the rule removes it, which is an answer; NotAGene123 is a typing mistake.
  ## character(0) asks for nothing and gets 0 rows without a message.
  an <- exonly_annotation(exonly_test_blocks_solo())

  expect_warning(removed <- exonly_features(an, genes = "Solo"))
  expect_identical(nrow(removed), 0L)
  expect_identical(names(removed)[1:7],
                   c("gene", "seqn", "id", "cls", "start", "end", "bp"))
  expect_match(exonly_test_warning_messages(exonly_features(an, genes = "Solo"))[1L], "Solo")

  msg <- exonly_test_error_message(exonly_features(an, genes = "NotAGene123"))
  expect_false(is.na(msg))
  expect_match(msg, "NotAGene123")

  expect_identical(nrow(exonly_features(an, genes = character(0))), 0L)

  ## Without a genes argument Solo is dropped and Norm stays.
  expect_identical(unique(exonly_features(an)$gene), "Norm")
})

test_that("an empty genome-wide result is still an error", {
  ## A build of the whole annotation that comes back empty is a mistake in the setup, never a result.
  d <- exonly_test_blocks_solo()
  d <- d[d$gene == "Solo", ]                           # nothing in the frame can survive the rule
  expect_error(exonly_features(exonly_annotation(d)))
})

## ---- contig names ------------------------------------------------------------------------------

test_that("a chroms vector from the other naming convention errors, on all three shapes of call", {
  ## Each of these calls would otherwise return 0 rows in silence.
  an <- exonly_annotation(exonly_test_blocks_simple())

  for (call in list(function() exonly_features(an, chroms = "chr11"),
                    function() exonly_features(an, genes = "G_one", chroms = "chr11"),
                    function() exonly_features(exonly_annotation(exonly_test_partition_simple()),
                                               chroms = "chr11"))) {
    msg <- exonly_test_error_message(call())
    expect_false(is.na(msg))
    expect_match(msg, "chr11", fixed = TRUE)           # what was asked for
    expect_match(msg, "prefix")                        # and the usual cause, named
  }
})

test_that("a chr-prefixed chroms against the real EnsDb errors rather than returning 0 rows", {
  ## EnsDb names its contigs 1 to Y; "chr15" is what a user with a UCSC-style fragment file would type.
  an  <- exonly_test_ensdb()
  msg <- exonly_test_error_message(exonly_features(an, genes = "Myc", chroms = "chr15"))
  expect_false(is.na(msg))
  expect_match(msg, "chr15", fixed = TRUE)
  expect_match(msg, "prefix")
})

test_that("a chroms vector that omits a standard contig warns and says what it cost", {
  ## A chroms vector that matches some contigs would otherwise lose the genes on the others in silence.
  an <- exonly_annotation(exonly_test_blocks_two_contigs())
  ws <- exonly_test_warning_messages(ft <- exonly_features(an, chroms = "1"))
  expect_gte(length(ws), 1L)
  blob <- paste(ws, collapse = " ")
  expect_match(blob, "contig")
  expect_match(blob, "\\b2\\b")                        # the contig that was left out, named
  expect_identical(unique(ft$gene), "Norm")
  ## asking for both contigs is silent
  expect_no_warning(exonly_features(an, chroms = c("1", "2")))
})

test_that("chroms = 1:19 on the full EnsDb warns that it costs 915 genes", {
  ## The 915 genes are the 797 on X and the 118 on Y.
  an <- exonly_test_ensdb()
  ws <- exonly_test_warning_messages(ft <- exonly_features(an, chroms = as.character(1:19)))
  blob <- paste(ws, collapse = " ")
  expect_gte(length(ws), 1L)
  expect_match(blob, "X")
  expect_match(blob, "Y")
  expect_match(blob, "915")
  expect_identical(data.table::uniqueN(ft$gene), 19240L - 915L)
})

test_that("the standard-contig pattern is not mouse-shaped", {
  ## Z and W are the sex chromosomes of birds and some reptiles; contig numbers above 99 are standard too.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_zw()))
  expect_setequal(unique(ft$gene), c("Zgene", "Wgene"))

  big <- data.frame(tx_id = c("B1", "B1"), gene = "Bigcontig", seqn = "100",
                    start = c(1000L, 1300L), end = c(1100L, 1400L), stringsAsFactors = FALSE)
  expect_identical(unique(exonly_features(exonly_annotation(big))$gene), "Bigcontig")
})

test_that("an annotation that mixes chr-prefixed and bare contig names warns", {
  ## Each convention is accepted alone. In one annotation that uses both, one of them is wrong.
  ws <- exonly_test_warning_messages(
    exonly_features(exonly_annotation(exonly_test_blocks_mixed_naming())))
  expect_gte(length(ws), 1L)
  expect_match(paste(ws, collapse = " "), "chr")
})

## ---- zero-length introns and min_blocks --------------------------------------------------------

test_that("a zero-length gap drops the gene", {
  ## The blocks of Abut touch (200, then 201), so its intron would have 0 bp and an infinite density.
  an <- exonly_annotation(exonly_test_blocks_abutting())

  ft <- exonly_features(an)
  expect_identical(unique(ft$gene), "Norm")
  expect_false(any(ft$bp <= 0L))
  dr <- attr(ft, "exonly_dropped")
  expect_false(is.null(dr))
  expect_identical(dr$reason[dr$gene == "Abut"], "zero_or_negative_gap")
})

test_that("min_blocks is validated before it can be rounded", {
  an <- exonly_annotation(exonly_test_blocks_simple())
  expect_error(exonly_features(an, min_blocks = 2.7))
  expect_error(exonly_features(an, min_blocks = 1L))
  expect_error(exonly_features(an, min_blocks = c(2L, 3L)))
  expect_error(exonly_features(an, min_blocks = NA_integer_))
  expect_identical(nrow(exonly_features(an, min_blocks = 3L)), 5L)      # G_one has only 2 blocks
})

## ---- coordinates that are not whole numbers -----------------------------------------------------

test_that("a fractional coordinate errors instead of being truncated", {
  ## as.integer(100.5) is 100 without a message, which would move a boundary by one base.
  d <- exonly_test_blocks_simple(); d$start[1L] <- 100.5
  msg <- exonly_test_error_message(exonly_features(exonly_annotation(d)))
  expect_false(is.na(msg))
  expect_match(msg, "whole|fraction|integer", ignore.case = TRUE)

  p <- exonly_test_partition_simple(); p$end[1L] <- 1100.5
  expect_error(exonly_annotation(p))

  ## a coordinate beyond the range of an integer
  d2 <- exonly_test_blocks_simple(); d2$end[1L] <- 3e9
  expect_error(exonly_features(exonly_annotation(d2)))
})

test_that("an INTEGER NA coordinate errors with something a user can act on", {
  ## The message has to speak of the missing value; R's own error names neither the column nor the row.
  d <- exonly_test_blocks_simple(); d$start[2L] <- NA_integer_
  msg <- exonly_test_error_message(exonly_features(exonly_annotation(d)))
  expect_false(is.na(msg))
  expect_false(grepl("missing value where TRUE/FALSE needed", msg, fixed = TRUE))
  expect_match(msg, "NA|missing", ignore.case = TRUE)

  p <- exonly_test_partition_simple(); p$start[3L] <- NA_integer_
  msg2 <- exonly_test_error_message(exonly_annotation(p))
  expect_false(is.na(msg2))
  expect_false(grepl("missing value where TRUE/FALSE needed", msg2, fixed = TRUE))
})

## ---- a gene on two contigs ----------------------------------------------------------------------

test_that("a chosen transcript on two contigs drops that gene and does not abort the build", {
  ## Such a gene has no span. It is dropped with a warning, and the other genes are kept.
  ws <- exonly_test_warning_messages(
    ft <- exonly_features(exonly_annotation(exonly_test_blocks_straddle())))
  expect_gte(length(ws), 1L)
  expect_match(paste(ws, collapse = " "), "contig")
  expect_identical(unique(ft$gene), "Norm")
  expect_identical(nrow(ft), 3L)
  dr <- attr(ft, "exonly_dropped")
  expect_identical(dr$reason[dr$gene == "Strad"], "straddling")
})

## ---- the validator -----------------------------------------------------------------------------

test_that("the validator rejects every way a partition can mis-tile", {
  ## Counting does not fail on a gap or an overlap; it loses or misplaces cut sites. So both are refused.
  base <- exonly_test_partition_simple()

  gap <- base; gap$start[2L] <- gap$start[2L] + 10L    # I1 no longer starts at E1's end + 1
  expect_error(exonly_annotation(gap), "TILE|tile")

  cap <- base; cap$cls[1L] <- "Exon"                   # compared as a literal string throughout
  expect_error(exonly_annotation(cap), "exon")

  dup <- base; dup$id[3L] <- "E1"                      # id is a merge key within a gene
  expect_error(exonly_annotation(dup))

  shift <- base; shift$cls[1L] <- "intron"             # must begin and end on an exon
  expect_error(exonly_annotation(shift))

  one <- base[1L, ]                                    # one exon, no intron, no odds ratio
  expect_error(exonly_annotation(one))
})

test_that("validate = FALSE skips the check without changing the answer", {
  an <- exonly_annotation(exonly_test_blocks_simple())
  expect_equal(exonly_test_bare(exonly_features(an, validate = FALSE)),
               exonly_test_bare(exonly_features(an, validate = TRUE)))
})

## ---- no warning on correct input ---------------------------------------------------------------

test_that("a correct build is silent, and survives options(warn = 2)", {
  ## Under options(warn = 2) a warning on correct input would stop a pipeline.
  an <- exonly_annotation(exonly_test_blocks_simple())
  expect_no_warning(exonly_features(an))
  expect_no_message(exonly_features(an))               # verbose = FALSE prints nothing

  old <- options(warn = 2); on.exit(options(old), add = TRUE)
  expect_identical(nrow(exonly_features(an)), 8L)
  expect_identical(nrow(exonly_features(exonly_annotation(exonly_test_blocks_fallback()))), 13L)
})

test_that("the fallback count is a message under verbose, never a warning", {
  an <- exonly_annotation(exonly_test_blocks_fallback())
  expect_no_warning(exonly_features(an, verbose = TRUE))
  expect_message(exonly_features(an, verbose = TRUE))
})

test_that("the genome-wide reference build emits no warning at all", {
  expect_identical(exonly_test_gw_warnings(), character(0))
})

## ---- stop codon and biotype --------------------------------------------------------------------

test_that("a GTF with no stop_codon rows warns; the same content as GFF3 does not", {
  ## In a GTF without stop_codon rows the last coding block may be 3 bp short, and the file does not say so.
  ## The CDS of an Ensembl GFF3 includes the stop codon, so a warning there would be wrong.
  skip_if_not_installed("rtracklayer")

  ws <- exonly_test_warning_messages(
    exonly_features(exonly_annotation(exonly_test_mini_gtf_nostop())))
  expect_gte(length(ws), 1L)
  expect_match(paste(ws, collapse = " "), "stop codon")

  expect_no_warning(exonly_features(exonly_annotation(exonly_test_mini_gff3())))
  ## a GTF with its stop codon in a separate row is correct too
  expect_no_warning(exonly_features(exonly_annotation(exonly_test_mini_gtf())))
})

test_that("a GTF with no transcript biotype warns about what the missing filter costs", {
  ## Without a biotype, immunoglobulin and T-cell receptor segments and NMD transcripts cannot be left out.
  ## On mouse that adds 375 gene symbols and changes 57 partitions.
  skip_if_not_installed("rtracklayer")
  ws <- exonly_test_warning_messages(
    exonly_features(exonly_annotation(exonly_test_mini_gtf_nobiotype())))
  expect_gte(length(ws), 1L)
  expect_match(paste(ws, collapse = " "), "biotype")
})

## ---- arguments of exonly_features() ------------------------------------------------------------

test_that("exonly_features refuses anything that did not come from exonly_annotation", {
  expect_error(exonly_features(exonly_test_blocks_simple()), "exonly_annotation")
  expect_error(exonly_features(NULL), "exonly_annotation")
})

test_that("rule = 'transcript' is a different rule and says so in the attribute", {
  ## Only G2 has exon rows, so it is the only gene under "transcript". Its blocks are the ones that the
  ## fallback gives under "cds".
  an <- exonly_annotation(exonly_test_blocks_fallback())
  ft <- exonly_features(an, rule = "transcript")
  expect_identical(unique(ft$gene), "G2")
  expect_identical(ft$start, c(900L, 1201L, 1500L, 1601L, 1800L))
  expect_identical(attr(ft, "exonly")$rule, "transcript")
  expect_error(exonly_features(an, rule = "exons"))
})
