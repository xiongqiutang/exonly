## The annotation adapters. Sources differ in where the stop codon is: cdsBy() of ensembldb and the CDS rows
## of an Ensembl GFF3 include it, a GTF has it in a separate stop_codon row. Whatever the source, the last
## coding block of the fixtures must end at 350.

## ---- data frames -------------------------------------------------------------------------------

test_that("a typed frame unions CDS with stop_codon and merges the touching blocks", {
  ## 300-347 is the last CDS row and 348-350 the stop codon. Ignored, it leaves the last exon 3 bp short;
  ## kept apart, it gives an intron of zero length and the gene is dropped.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_stopcodon()))
  expect_identical(nrow(ft), 3L)
  expect_identical(ft$id,    c("E1", "I1", "E2"))
  expect_identical(ft$cls,   c("exon", "intron", "exon"))
  expect_identical(ft$start, c(100L, 151L, 300L))
  expect_identical(ft$end,   c(150L, 299L, 350L))
  expect_identical(ft$bp,    c(51L, 149L, 51L))
  expect_false(any(ft$bp <= 0L))                      # no zero-length intron at 348
})

test_that("a typed frame serves the exon fallback from its own exon rows", {
  ## The type column tells the exon rows from the CDS rows: G2 has one coding block and three exons.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_fallback()))
  g2 <- ft[gene == "G2"]
  expect_identical(g2$start, c(900L, 1201L, 1500L, 1601L, 1800L))
  expect_identical(g2$end,   c(1200L, 1499L, 1600L, 1799L, 1900L))
  expect_identical(attr(ft, "exonly_genes")$rule[attr(ft, "exonly_genes")$gene == "G2"],
                   "transcript exons (fallback)")

  ## kind, with the values cds and exon, is a synonym for type
  k <- exonly_test_blocks_fallback()
  names(k)[names(k) == "type"] <- "kind"
  k$kind <- tolower(k$kind)
  fk <- exonly_features(exonly_annotation(k))
  expect_equal(exonly_test_bare(fk), exonly_test_bare(ft))
})

test_that("an untagged block frame is still read as coding blocks", {
  ## Without a type or kind column every row is a coding block.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  expect_identical(nrow(ft), 8L)
  expect_identical(unique(ft$gene), c("G_two", "G_one"))
})

test_that("a frame with id but no cls is refused rather than read as blocks", {
  ## Read as blocks, such a table would turn every exon and every intron into a coding block.
  p <- exonly_test_partition_simple()
  p$cls <- NULL
  expect_error(exonly_annotation(p), "cls")
})

test_that("a finished partition is validated and handed back, not rebuilt", {
  an <- exonly_annotation(exonly_test_partition_simple())
  expect_s3_class(an, "exonly_annotation")
  expect_false(is.null(an$partition))
  expect_error(an$blocks("cds"), "already-built partition")
  expect_output(print(an), "exonly_annotation")
})

test_that("exonly_annotation refuses an unsupported class by naming the four it supports", {
  ## R's own error for a missing method does not say what could have been passed.
  msg <- exonly_test_error_message(exonly_annotation(42))
  expect_false(is.na(msg))
  expect_match(msg, "EnsDb")
  expect_match(msg, "TxDb")
  expect_match(msg, "GTF|GFF")
  expect_match(msg, "data.frame", fixed = TRUE)
})

## ---- GTF and GFF3 files ------------------------------------------------------------------------

test_that("mini.gtf and mini.gff3 both fuse the terminal block to 300-350", {
  ## The CDS of the GTF ends at 347 and 348-350 is a stop_codon row; the CDS of the GFF3 runs to 350. Both
  ## must give E2 as 300-350, 51 bp.
  skip_if_not_installed("rtracklayer")

  for (p in c(exonly_test_mini_gtf(), exonly_test_mini_gff3())) {
    ft <- exonly_features(exonly_annotation(p))
    expect_identical(nrow(ft), 3L)
    expect_identical(ft$gene, rep("Mini1", 3L))
    expect_identical(ft$seqn, rep("11", 3L))          # bare, as the annotation names it
    expect_identical(ft$id,  c("E1", "I1", "E2"))
    expect_identical(ft[id == "E2", start], 300L)
    expect_identical(ft[id == "E2", end],   350L)
    expect_identical(ft[id == "E2", bp],     51L)
    expect_identical(ft[id == "I1", bp],    149L)
  }
})

test_that("the file adapter records what it read", {
  ## A file of another assembly parses just as well, so the source is recorded with the result.
  skip_if_not_installed("rtracklayer")
  an <- exonly_annotation(exonly_test_mini_gtf())
  expect_s3_class(an, "exonly_annotation")
  expect_match(an$source, "^file:")
  expect_true("11" %in% an$seqlevels)
})

test_that("one path at a time, and the path has to exist", {
  expect_error(exonly_annotation(c("a.gtf", "b.gtf")), "exactly one")
  expect_error(exonly_annotation(file.path(tempdir(), "no-such-annotation-file.gtf")),
               "not found")
})

## ---- TxDb --------------------------------------------------------------------------------------

test_that("a GRanges gives what the file it was read from gives", {
  for (p in c(exonly_test_mini_gtf(), exonly_test_mini_gff3())) {
    gr <- rtracklayer::import(p); a <- exonly_annotation(gr)
    expect_equal(exonly_test_bare(exonly_features(a)), exonly_test_bare(exonly_features(exonly_annotation(p)))); expect_identical(a$source, "GRanges")
  }
  GenomeInfoDb::genome(gr) <- "GRCm38"; expect_identical(exonly_annotation(gr)$genome, "GRCm38")
  expect_error(exonly_annotation(gr[, "ID"]), "no column `type`")
})

test_that("a TxDb with a gene_map reproduces the GTF partition row for row", {
  ## A TxDb has no gene symbols, and one built from a GTF has "transcript" as the type of every transcript.
  ## gene_map supplies symbol and biotype, and the result must then equal that of the GTF.
  skip_if_not_installed("txdbmaker")
  skip_if_not_installed("rtracklayer")
  skip_if_not_installed("GenomicFeatures")

  p <- exonly_test_mini_gtf()
  ## Only the known warning about the phase column of stop_codon rows is muffled; one about dropped
  ## transcripts has to show.
  txdb <- withCallingHandlers(
    txdbmaker::makeTxDbFromGFF(p, format = "gtf"),
    warning = function(w) if (grepl("phase.*metadata column", conditionMessage(w)))
      invokeRestart("muffleWarning"))

  gm <- data.frame(tx = "T1", gene = "Mini1", biotype = "protein_coding",
                   stringsAsFactors = FALSE)
  from_txdb <- exonly_features(exonly_annotation(txdb, gene_map = gm))
  from_gtf  <- exonly_features(exonly_annotation(p))
  expect_equal(exonly_test_bare(from_txdb), exonly_test_bare(from_gtf))
  expect_identical(from_txdb[id == "E2", end], 350L)

  ## One transcript with two symbols is refused; choosing one would depend on the row order of the map.
  expect_error(exonly_annotation(txdb, gene_map = data.frame(
    tx = c("T1", "T1"), gene = c("Mini1", "Other"), stringsAsFactors = FALSE)),
    "more than one gene")
  expect_error(exonly_annotation(txdb, gene_map = data.frame(
    transcript = "T1", symbol = "Mini1", stringsAsFactors = FALSE)), "gene_map")
})

## ---- EnsDb -------------------------------------------------------------------------------------

test_that("the EnsDb adapter records the assembly and the release", {
  ## A partition from another Ensembl release looks just as valid; only these strings tell them apart.
  an <- exonly_test_ensdb()
  expect_s3_class(an, "exonly_annotation")
  expect_identical(an$source, "EnsDb")
  expect_identical(an$genome, "GRCm38")
  expect_identical(an$release, "79")
  expect_true("11" %in% an$seqlevels)
  expect_false(any(grepl("^chr", an$seqlevels)))      # no prefix
})

## ---- variants of the input ---------------------------------------------------------------------

test_that("a GFF3 is read as one whatever prefixes and extra attributes it has", {
  gff <- function(tx, gene, tx_attr = "", g_attr = "") .exonly_test_write(paste0("gff3_", tx, nchar(tx_attr)), ".gff3", c(
    "##gff-version 3",
    paste("11", "t", "gene", 100, 400, ".", "+", ".", paste0("ID=", gene, ";Name=Mini1", g_attr), sep = "\t"),
    paste("11", "t", "mRNA", 100, 400, ".", "+", ".", paste0("ID=", tx, ";Parent=", gene, ";biotype=protein_coding", tx_attr), sep = "\t"),
    paste("11", "t", "exon", 100, 150, ".", "+", ".", paste0("Parent=", tx), sep = "\t"),
    paste("11", "t", "CDS",  100, 150, ".", "+", "0", paste0("ID=CDS:P1;Parent=", tx), sep = "\t"),
    paste("11", "t", "exon", 300, 350, ".", "+", ".", paste0("Parent=", tx), sep = "\t"),
    paste("11", "t", "CDS",  300, 350, ".", "+", "0", paste0("ID=CDS:P1;Parent=", tx), sep = "\t")))
  want <- exonly_test_bare(exonly_features(exonly_annotation(exonly_test_mini_gff3())))
  ## Ensembl: transcript_id on the transcript row only; then NCBI-like prefixes; then no prefixes
  expect_no_warning(a <- exonly_annotation(gff("transcript:T1", "gene:G1", ";transcript_id=T1", ";gene_id=G1")))
  expect_equal(exonly_test_bare(exonly_features(a)), want)
  expect_equal(exonly_test_bare(exonly_features(exonly_annotation(gff("rna-T1", "gene-G1")))), want)
  expect_equal(exonly_test_bare(exonly_features(exonly_annotation(gff("T1", "G1")))), want)
})

test_that("a GTF gene without a symbol is kept under its id", {
  l <- sub(' gene_name "Mini1";', "", readLines(exonly_test_mini_gtf()), fixed = TRUE)
  l2 <- gsub("G1", "G2", gsub("T1", "T2", sub("^11", "12", readLines(exonly_test_mini_gtf()))))
  p <- .exonly_test_write("gtf_nosymbol", ".gtf", c(l, l2))
  expect_setequal(exonly_features(exonly_annotation(p))$gene, c("G1", "Mini1"))
})

test_that("a tx_id used by two genes is refused", {
  b <- data.frame(gene = rep(c("A", "B"), each = 2), tx_id = "t1", seqn = "1", start = c(1, 201, 1001, 1201), end = c(100, 300, 1100, 1300))
  expect_error(exonly_annotation(b), "same tx_id for more than one gene")
})

test_that("a table of exon rows only builds under rule = \"transcript\"", {
  b <- data.frame(gene = "A", tx_id = "t1", type = "exon", seqn = "1", start = c(1, 201), end = c(100, 300))
  expect_identical(exonly_features(exonly_annotation(b), rule = "transcript")$id, c("E1", "I1", "E2"))
})

test_that("symbols that are not in the annotation are named, and unusual chromosome names too", {
  a <- exonly_annotation(exonly_test_blocks_simple())
  g <- exonly_features(a)$gene[1]
  expect_warning(f <- exonly_features(a, genes = c(g, "Typo1")), "not in the result: Typo1")
  expect_identical(unique(f$gene), g)
  fly <- data.frame(gene = rep(c("A", "B", "C"), each = 2), seqn = rep(c("2L", "3R", "X"), each = 2), start = c(1, 201), end = c(100, 300))
  expect_warning(f <- exonly_features(exonly_annotation(fly)), "2 of 3 gene.*2L, 3R")
  expect_identical(unique(f$gene), "C")
  expect_silent(f <- exonly_features(exonly_annotation(fly), chroms = c("2L", "3R", "X")))
  expect_length(unique(f$gene), 3L)
})

test_that("a gene with a copy on a patch is built from the one on its chromosome", {
  ## The copy on the patch is the longer one and would otherwise be chosen.
  b <- data.frame(gene = c("A", "A", "A", "A", "B", "B"), tx_id = rep(c("t1", "t2", "t3"), each = 2), seqn = rep(c("6", "CHR_HSCHR6_MHC", "CHR_PATCH"), each = 2),
                  start = c(1, 201, 1, 301, 1, 201), end = c(100, 300, 200, 600, 100, 300))
  expect_warning(f <- exonly_features(exonly_annotation(b)), "1 of 2 gene")
  expect_identical(unique(f$gene), "A"); expect_identical(unique(f$seqn), "6"); expect_identical(attr(f, "exonly_genes")$tx_id, "t1")
  d <- attr(f, "exonly_dropped"); expect_identical(d$reason[d$gene == "B"], "off_contig")      # B is only on a patch
  expect_identical(attr(f, "exonly_collisions")$gene, "A")
})

test_that("the assembly is read from the header of a GTF", {
  g <- exonly:::.exonly_gxf_genome; w <- function(l) { p <- tempfile(fileext = ".gtf"); writeLines(l, p); p }
  expect_identical(g(w(c("#!genome-build GRCm38.p4", "11\tx"))), "GRCm38")
  expect_identical(g(w("##description: evidence-based annotation of the mouse genome (GRCm39), version M35")), "GRCm39"); expect_identical(g(w("11\tx")), NA_character_)
})
