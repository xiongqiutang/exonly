## The feature table: the rules on small block tables first, then facts about one genome-wide build of
## EnsDb.Mmusculus.v79, which is made once and shared.

## ---- small block tables ------------------------------------------------------------------------

test_that("the canonical order is descending chosen-transcript bp, not alphabetical", {
  ## Azzz has 21 bp of blocks and Bbbb 7,001, so Azzz comes last although it is first in the alphabet.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_order()))
  expect_identical(unique(ft$gene), c("Bbbb", "Azzz"))
  expect_identical(ft$gene[1L], "Bbbb")
})

test_that("genes are contiguous and the blocks tile each gene", {
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_simple()))
  expect_identical(unique(ft$gene), c("G_two", "G_one"))          # 303 bp before 202 bp
  expect_identical(ft$id,  c("E1", "I1", "E2", "I2", "E3", "E1", "I1", "E2"))
  expect_identical(ft$cls, c("exon", "intron", "exon", "intron", "exon", "exon", "intron", "exon"))
  expect_identical(ft$start, c(1000L, 1101L, 1300L, 1401L, 1600L, 100L, 201L, 400L))
  expect_identical(ft$end,   c(1100L, 1299L, 1400L, 1599L, 1700L, 200L, 399L, 500L))
  expect_identical(ft$bp,    ft$end - ft$start + 1L)
  expect_identical(ft$seqn,  rep("11", 8L))
})

test_that("a tie on total bp is broken by the ASCENDING transcript id", {
  ## Both transcripts have 200 bp. ...0001 is chosen (5000-5599, 600 bp); the other begins at 1000.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_tie()))
  expect_identical(ft$start, c(5000L, 5100L, 5500L))
  expect_identical(ft$end,   c(5099L, 5499L, 5599L))
  expect_identical(max(ft$end) - min(ft$start) + 1L, 600L)
  expect_false(any(ft$start == 1000L))
})

test_that("a single-block CDS falls back to the transcript's exons and says so", {
  ## The coding sequence of G2 is one block, 1000-1100, so the three exons of its transcript take its place.
  ## The first of them, 900-1200, extends past the coding block on both sides.
  ft <- exonly_features(exonly_annotation(exonly_test_blocks_fallback()))
  expect_setequal(unique(ft$gene), c("G1", "G2", "G3"))

  g2 <- ft[ft$gene == "G2", ]
  expect_identical(g2$id,    c("E1", "I1", "E2", "I2", "E3"))
  expect_identical(g2$start, c(900L, 1201L, 1500L, 1601L, 1800L))
  expect_identical(g2$end,   c(1200L, 1499L, 1600L, 1799L, 1900L))

  g1 <- ft[ft$gene == "G1", ]
  expect_identical(g1$start, c(100L, 201L, 400L))
  expect_identical(g1$end,   c(200L, 399L, 500L))

  ## The exact spelling of these strings is part of the output; other code may filter on them.
  gn <- attr(ft, "exonly_genes")
  expect_false(is.null(gn))
  expect_true(all(c("gene", "tx_id", "strand", "cds_bp", "blocks", "rule") %in% names(gn)))
  expect_identical(gn$rule[gn$gene == "G2"], "transcript exons (fallback)")
  expect_identical(sort(gn$rule[gn$gene != "G2"]), c("coding blocks", "coding blocks"))
})

test_that("a handed-back partition keeps its own gene order through the round trip", {
  ## G_one is first in the alphabet and second in the canonical order, which the round trip must keep.
  p  <- exonly_test_partition_simple()
  ft <- exonly_features(exonly_annotation(p))
  expect_identical(unique(ft$gene), c("G_two", "G_one"))
  expect_identical(ft$start, as.integer(p$start))
  expect_identical(ft$id,    p$id)
})

test_that("an exon row carries the number of the transcript's exon it lies in, where the source knows the exons", {
  ## id counts coding blocks; exon_number counts all exons of the chosen transcript in transcription order.
  ## G2 is built from its exons, so the two agree. G1 and G3 have no exon rows, so their numbers are unknown.
  ft <- as.data.frame(exonly_features(exonly_annotation(exonly_test_blocks_fallback())))
  expect_identical(names(ft), c("gene", "seqn", "id", "cls", "start", "end", "bp", "exon_number"))
  expect_true(is.integer(ft$exon_number))
  expect_true(all(is.na(ft$exon_number[ft$cls == "intron"])))
  expect_identical(ft$exon_number[ft$gene == "G2" & ft$cls == "exon"], 1:3)
  expect_true(all(is.na(ft$exon_number[ft$gene != "G2"])))
  ## The first exon of this transcript has no coding sequence, so the coding blocks E1 to E3 are its exons 2
  ## to 4. On the minus strand the first exon is the rightmost.
  bl <- function(strand, noncoding) data.frame(
    tx_id = "T1", gene = "A", seqn = "11", strand = strand,
    start = c(1000L, 4000L, 7000L, 1000L, 4000L, 7000L, noncoding), end = c(1100L, 4100L, 7100L, 1100L, 4100L, 7100L, noncoding + 100L),
    type = rep(c("CDS", "exon"), c(3L, 4L)))
  ex <- function(d, ...) { f <- as.data.frame(exonly_features(exonly_annotation(d), ...)); f[f$cls == "exon", ] }
  p <- ex(bl("+", 200L))
  expect_identical(p$id, c("E1", "E2", "E3")); expect_identical(p$exon_number, 2:4)
  m <- ex(bl("-", 9000L))
  expect_identical(m$id, c("E3", "E2", "E1")); expect_identical(m$exon_number, 4:2)
  ## exon_number stays the same when id follows the coordinates
  mc <- ex(bl("-", 9000L), exon_numbering = "coordinate")
  expect_identical(mc$id, c("E1", "E2", "E3")); expect_identical(mc$exon_number, 4:2)
  ## a coding block inside a longer exon gets the number of that exon; one that no exon holds gets NA
  cd <- bl("+", 200L); cd$start[1] <- 1020L; cd$end[3] <- 7050L
  expect_identical(ex(cd)$exon_number, 2:4)
  cd$start[6] <- 7020L                                   # the last exon no longer holds its coding block
  expect_identical(ex(cd)$exon_number, c(2L, 3L, NA))
  ## without a type column the exons are unknown, so nothing is numbered
  un <- as.data.frame(exonly_features(exonly_annotation(exonly_test_blocks_simple())))
  expect_true("exon_number" %in% names(un)); expect_true(all(is.na(un$exon_number)))
  ## both exons of the GTF fixture are coding, so they are 1 and 2
  g <- as.data.frame(exonly_features(exonly_annotation(exonly_test_mini_gtf()), min_blocks = 2L))
  expect_identical(g$exon_number[g$cls == "exon"], 1:2)
  ## a finished partition keeps its exon_number column, and gets NA when it had none
  rt <- as.data.frame(exonly_features(exonly_annotation(p0 <- exonly_features(exonly_annotation(bl("-", 9000L))))))
  expect_identical(rt$exon_number, as.data.frame(p0)$exon_number)
  bare <- as.data.frame(p0)[, c("gene", "seqn", "id", "cls", "start", "end")]
  expect_true(all(is.na(as.data.frame(exonly_features(exonly_annotation(bare)))$exon_number)))
  bad <- as.data.frame(p0); bad$exon_number[bad$cls == "intron"][1] <- 2L
  expect_error(exonly_annotation(bad), "NA on intron rows")
  bad2 <- as.data.frame(p0); bad2$exon_number <- as.character(bad2$exon_number)
  expect_error(exonly_annotation(bad2), "whole numbers")
})

## ---- the genome-wide build ---------------------------------------------------------------------

test_that("genome-wide, every coding exon has an exon number, and a third of them differ from id", {
  ft <- exonly_test_gw()
  e <- as.data.frame(ft)[ft$cls == "exon", ]
  expect_false(anyNA(e$exon_number)); expect_true(all(is.na(ft$exon_number[ft$cls == "intron"])))
  k <- as.integer(substring(e$id, 2L))                  # transcription order, the default
  expect_true(all(e$exon_number >= k))                  # exons without coding sequence can only come before
  expect_identical(sum(e$exon_number > k), 61375L)
  ## consecutive coding blocks are consecutive exons, except where two blocks share one exon
  d <- tapply(e$exon_number, e$gene, function(v) all(abs(diff(v)) <= 1L))
  expect_true(all(d))
})

test_that("993 of the 19,240 genes are rescued by the exon fallback, Ins1 among them", {
  ## In each of these genes the whole coding sequence lies in one exon. E1 of Ins1 has no coding base.
  ft <- exonly_test_gw()
  gn <- attr(ft, "exonly_genes")
  expect_false(is.null(gn))
  expect_identical(nrow(gn), 19240L)
  expect_identical(sum(gn$rule == "transcript exons (fallback)"), 993L)
  expect_identical(sum(gn$rule == "coding blocks"), 19240L - 993L)
  expect_identical(gn$rule[gn$gene == "Ins1"], "transcript exons (fallback)")
  expect_identical(ft[gene == "Ins1" & id == "E1", c(start, end)], c(52264323L, 52264491L))
})

test_that("the per-gene drop ledger accounts for all 2,821 dropped genes", {
  ## 22,061 symbols go in and 19,240 come out: 2,733 have fewer than two blocks, Sox2 and Jun among them, and
  ## 88 are not on a standard contig.
  ft <- exonly_test_gw()
  dr <- attr(ft, "exonly_dropped")
  expect_false(is.null(dr))
  expect_true(all(c("gene", "reason") %in% names(dr)))
  expect_identical(nrow(dr), 2821L)
  expect_identical(sum(dr$reason == "too_few_blocks"), 2733L)
  expect_identical(sum(dr$reason == "off_contig"), 88L)
  expect_identical(sort(dr$reason[dr$gene %in% c("Sox2", "Jun")]),
                   c("too_few_blocks", "too_few_blocks"))
  expect_false(any(c("Sox2", "Jun") %in% ft$gene))
})

test_that("the tie-break decides Cadm2, whose span is 957,139 bp", {
  ## Two transcripts of Cadm2 tie on exonic bp. The chosen one spans 957,139 bp and the other 290,242 bp, so
  ## a check of exonic totals alone would not notice the wrong choice.
  ft <- exonly_test_gw()
  expect_identical(ft[gene == "Cadm2", max(end) - min(start) + 1L], 957139L)
})

test_that("E1 is the gene's first transcribed block on either strand", {
  ## E1 is the first coding block in transcription order, on either strand.
  ft <- exonly_test_gw()
  gn <- attr(ft, "exonly_genes")
  expect_identical(sum(as.character(gn$strand) == "-"), 9610L)
  expect_identical(data.table::uniqueN(ft$gene), 19240L)

  minus <- as.character(gn$gene[as.character(gn$strand) == "-"])
  plus  <- as.character(gn$gene[as.character(gn$strand) == "+"])
  first_id <- ft[, .(first = id[which.min(start)], last = id[which.max(start)],
                     n_exon = sum(cls == "exon")), by = gene]

  ## plus strand: the leftmost feature is E1
  expect_true(all(first_id$first[first_id$gene %in% plus] == "E1"))
  ## minus strand: the leftmost feature is the last exon, En
  fm <- first_id[gene %in% minus]
  expect_true(all(fm$first == paste0("E", fm$n_exon)))
  expect_true(all(fm$last == "E1"))

  ## one gene on the plus strand
  expect_identical(as.character(gn$strand[gn$gene == "Myc"]), "+")
  u <- ft[gene == "Myc"]
  expect_identical(u[id == "E1", start], min(u$start))

  ## Adcy8 has 18 exons on the minus strand
  a <- ft[gene == "Adcy8"]
  expect_identical(as.character(gn$strand[gn$gene == "Adcy8"]), "-")
  expect_identical(a$id[which.min(a$start)], "E18")
  expect_identical(a$id[which.max(a$start)], "E1")
})

test_that("coordinate numbering changes only the ids of minus-strand genes", {
  skip_if_not_installed("EnsDb.Mmusculus.v79")
  co <- exonly_features(exonly_annotation(EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79),
                        exon_numbering = "coordinate")
  first_id <- co[, .(first = id[which.min(start)]), by = gene]
  expect_true(all(first_id$first == "E1"))                 # on both strands
  bi <- exonly_test_gw()
  expect_identical(co$gene, bi$gene)
  expect_identical(co$cls,  bi$cls)
  expect_identical(co$bp,   bi$bp)
  expect_identical(co$start, bi$start)
  expect_true(sum(co$id != bi$id) > 0L)
  gn <- attr(bi, "exonly_genes")
  plus <- as.character(gn$gene[as.character(gn$strand) == "+"])
  expect_true(all(co$id[co$gene %in% plus] == bi$id[bi$gene %in% plus]))  # plus strand untouched
})


test_that("every one of the 19,240 genes satisfies the four counter invariants", {
  ## Counting does not fail on features that overlap or leave a gap; it gives wrong numbers. So the table
  ## itself is checked.
  ft <- data.table::copy(exonly_test_gw())
  data.table::setorder(ft, gene, start)
  chk <- ft[, .(gaps  = sum(start[-1L] != end[-.N] + 1L),
                inv   = sum(end < start),
                nex   = sum(cls == "exon"),
                nin   = sum(cls == "intron"),
                span  = max(end) - min(start) + 1L,
                bpsum = sum(as.numeric(bp)),
                nseqn = data.table::uniqueN(seqn)), by = gene]
  expect_identical(sum(chk$gaps), 0L)                 # no gap, no overlap
  expect_identical(sum(chk$inv),  0L)                 # no bp <= 0
  expect_identical(chk$nex, chk$nin + 1L)             # exon, intron, exon, ...
  expect_equal(chk$bpsum, as.numeric(chk$span))
  expect_true(all(chk$nseqn == 1L))
  expect_identical(nrow(chk), 19240L)
})

test_that("59 symbols have protein-coding transcripts on more than one contig", {
  ## One transcript is chosen per symbol, so the locus on the other contig is not in the table. The
  ## attribute lists these symbols.
  ft <- exonly_test_gw()
  co <- attr(ft, "exonly_collisions")
  expect_false(is.null(co))
  expect_identical(nrow(co), 59L)
  expect_true("gene" %in% names(co))
  expect_true(all(c("Comt", "Coro1b", "Dgcr8", "Vezf1") %in% co$gene))
})

test_that("asking for five genes is cheap and gives the genome-wide answer", {
  ## Cadm2 is included because two of its transcripts tie; both calls must choose the same one.
  an   <- exonly_test_ensdb()
  gw   <- exonly_test_gw()
  want <- c("Twist2", "Ins1", "Myc", "Actb", "Cadm2")

  sub <- exonly_features(an, genes = want)
  expect_equal(exonly_test_bare(sub),
               exonly_test_bare(gw[gene %in% want]))
  expect_setequal(unique(sub$gene), want)

})
