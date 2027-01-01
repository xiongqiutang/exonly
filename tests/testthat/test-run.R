## exonly_run(): from two fragment files to the folder with the result.

test_that("a transgene is found from two paths and an annotation, and the folder holds the result", {
  skip_if_not_installed("ragg")
  x <- exonly_example(); d <- file.path(tempfile("out-"), "5% FBS")                          # does not exist yet, and has a % in its name
  r <- suppressMessages(exonly_run(x$control, x$transgenic, x$annotation, "transgene", d, gene = "GENE010", quiet = TRUE, res = NULL)) |> expect_error("no setting res")
  expect_false(dir.exists(d))                                                             # refused before anything was read
  r <- suppressMessages(exonly_run(x$control, x$transgenic, x$annotation, "transgene", d, gene = "GENE010", samples = c("WT", "Tg"), quiet = TRUE))
  expect_identical(r$screen$result$gene[r$screen$result$verdict == "TRANSGENE"], "GENE010")
  expect_true(all(file.exists(r$files))); expect_false(anyDuplicated(r$files) > 0L)
  f <- list.files(d, recursive = TRUE)
  expect_true(all(c("counts.rds", "transgene_report.pdf", "gene_report_GENE010.pdf", "tables/screen_result.csv", "figures/transgene_ranking.png") %in% f))
  expect_setequal(normalizePath(r$files), normalizePath(file.path(d, f)))
  expect_false(anyNA(utils::read.csv(file.path(d, "tables", "screen_all_genes.csv"))$chrom))
  ## the counts kept in the folder give the same result without another pass over the files
  again <- exonly_screen_transgene(readRDS(file.path(d, "counts.rds")), gene = "GENE010"); expect_equal(again$result, r$screen$result)
  ## with the two samples swapped nothing is called
  s <- exonly_screen_transgene(exonly_counts(exonly_fragments(x$transgenic), exonly_fragments(x$control), r$features, exon_pairs = TRUE)) |> suppressMessages()
  expect_false(any(s$result$verdict == "TRANSGENE"))
})

test_that("a knockout is found from handles, several libraries and a feature table", {
  skip_if_not_installed("ragg")
  x <- fx_ko_sites(); f <- fx_ko_files(split = TRUE); d <- tempfile("out-")
  r <- suppressMessages(exonly_run(f$control, f$test, x$features, "knockout", d, quiet = TRUE))
  expect_equal(as.data.frame(r$counts), as.data.frame(fx_ko_windows()), ignore_attr = TRUE)
  expect_setequal(r$screen$result$gene[r$screen$result$verdict == "KNOCKOUT"], c("G05", "GLONG"))
  expect_true(file.exists(file.path(d, "knockout_report.pdf"))); expect_true(all(file.exists(r$files)))
})

test_that("exonly_run refuses what it cannot run before it counts", {
  x <- exonly_example(); d <- tempfile("no-")
  expect_error(exonly_run(x$control, x$transgenic, x$annotation, dir = d), "kind must be")
  expect_error(exonly_run(x$control, x$transgenic, x$annotation, "transgene"), "dir must be")
  expect_error(exonly_run(x$control, x$transgenic, x$annotation, "transgene", d, gene = "gene010", quiet = TRUE), "\"gene010\" is not a gene of the feature table")
  expect_error(exonly_run(list(x$control, x$control), x$transgenic, x$annotation, "transgene", d, quiet = TRUE), "one library for each sample")
  expect_error(suppressMessages(exonly_run(x$control, x$control, x$annotation, "transgene", d, quiet = TRUE)), "same file with the same barcodes")
  expect_error(exonly_run("nowhere.tsv.gz", x$transgenic, x$annotation, "transgene", d, quiet = TRUE), "not found")
})

test_that("the example data are what the help page says, and leave the random numbers alone", {
  set.seed(9); a <- .Random.seed; x <- exonly_example(); d <- tempfile("ex-"); y <- exonly_example(d); expect_identical(.Random.seed, a)
  expect_identical(readLines(y$transgenic), readLines(x$transgenic)); expect_true(all(file.exists(paste0(unlist(y[1:3]), ".tbi"))))
  ## no fragment of the knockout sample ends within 400 bp of the deleted exon, and some of the control do
  e <- x$annotation[x$annotation$gene == x$deleted & x$annotation$type == "CDS", ]; e <- e[order(e$start), ][2L, ]
  n <- function(f) { v <- data.table::fread(cmd = NULL, text = readLines(f)); sum(v$V2 + 1L <= e$end + 400L & v$V3 >= e$start - 400L & (v$V2 + 1L >= e$start - 400L | v$V3 <= e$end + 400L)) }
  expect_identical(n(x$knockout), 0L); expect_gt(n(x$control), 100L)
  k <- suppressMessages(exonly_run(x$control, x$knockout, x$annotation, "knockout", tempfile("k-"), quiet = TRUE))$screen$result
  expect_identical(k$gene[k$verdict == "KNOCKOUT"], x$deleted)
})
