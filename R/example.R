## =================================================================================================
## example.R -- a made-up data set that is small enough to run every function on in seconds.
## =================================================================================================

.exonly_example_cache <- new.env(parent = emptyenv())

## Numbers between 0 and 1 from a generator of its own (Park and Miller 1988), so that the data set is the same each time and
## the random numbers of the session are not touched. Returns a function that gives the next n of them.
.exonly_stream <- function(seed = 1) {
  at <- new.env(parent = emptyenv()); at$x <- seed
  function(n) {
    v <- numeric(n); x <- at$x
    for (i in seq_len(n)) { x <- (16807 * x) %% 2147483647; v[i] <- x }
    at$x <- x; v / 2147483647
  }
}

#' A small synthetic data set to try the package on
#'
#' Writes three fragment files of a made-up genome and returns their paths with the annotation: a control, a
#' sample that carries a cDNA transgene of one gene, and a sample in which an exon of another gene is deleted.
#' Nothing in it is a measurement.
#'
#' @param dir The folder to write to, created if it does not exist. By default one in the temporary folder of the
#'   session, which is written once and used again.
#' @return A list with
#'   * `control`, `transgenic`, `knockout`: the paths of the three fragment files, compressed and indexed;
#'   * `annotation`: a table of coding blocks and exons, as [exonly_annotation()] takes it;
#'   * `transgene`, `deleted`: the gene with the transgene and the gene with the deletion.
#' @details One chromosome of 1.6 Mb with 260 genes of three coding exons of 300 bp and two introns of 1,500 bp.
#'   Every second gene is on the minus strand. The fragments are 40 to 300 bp long and lie at random, more densely
#'   in some genes than in others. The transgenic sample also has 150 fragments of the cDNA of `GENE010`, put back
#'   on the genome as an aligner does it; in the knockout sample no fragment touches exon 2 of `GENE021` or the
#'   400 bp on either side of it. The random numbers are the same each time and come from a generator of their own, so
#'   those of the session are not touched.
#' @seealso [exonly_run()]
#' @examples
#' ex <- exonly_example()
#' basename(ex$control)
#' head(ex$annotation, 3)
#' @export
exonly_example <- function(dir = NULL) {
  keep <- is.null(dir)
  if (keep) {
    hit <- .exonly_example_cache$x
    if (!is.null(hit) && all(file.exists(hit$control, hit$transgenic, hit$knockout))) return(hit)
    dir <- tempfile("exonly-example-")
  }
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir)) stop("dir must be one folder, or NULL.", call. = FALSE)
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE)) stop("cannot create the folder \"", dir, "\".", call. = FALSE)
  u <- .exonly_stream(); pick <- function(n, from, to) from + as.integer(floor(u(n) * (to - from + 1L)))      # n whole numbers, from to to

  n <- 260L; gene <- sprintf("GENE%03d", seq_len(n)); g0 <- (seq_len(n) - 1L) * 6000L + 2001L      # the first base of each gene
  size <- n * 6000L + 2000L; exon <- 300L; step <- 1800L                                           # from one exon's start to the next
  start <- as.integer(rbind(g0, g0 + step, g0 + 2L * step))
  blocks <- data.frame(gene = rep(gene, each = 3L), tx_id = rep(sub("GENE", "TX", gene), each = 3L), seqn = "1",
                       strand = rep(rep_len(c("+", "-"), n), each = 3L), start = start, end = start + exon - 1L)
  annotation <- rbind(cbind(blocks, type = "CDS"), cbind(blocks, type = "exon"))

  density <- 150 * 6^u(n)                                                                           # fragments of each gene beside the even ones
  draw <- function(depth) {
    even <- pick(round(50000 * depth), 1L, size)
    own <- rep(g0, stats::qpois(u(n), density * depth)); own <- own + pick(length(own), 0L, 2L * step + exon - 1L)
    s <- c(even, own); data.frame(s = s, e = pmin(s + pick(length(s), 39L, 299L), size))
  }
  save <- function(f, name) {
    f <- f[order(f$s, f$e), ]; p <- file.path(dir, paste0(name, "_fragments.tsv"))
    data.table::fwrite(data.frame("1", f$s - 1L, f$e, sprintf("CELL%03d-1", pick(nrow(f), 1L, 200L)), 1L), p, sep = "\t", col.names = FALSE)
    gz <- Rsamtools::bgzip(p, paste0(p, ".gz"), overwrite = TRUE); unlink(p); Rsamtools::indexTabix(gz, format = "bed"); gz
  }
  control <- save(draw(1), "control")
  tg <- draw(1.1); a <- pick(150L, 1L, 800L); b <- pmin(a + pick(150L, 60L, 200L), 3L * exon)
  on_genome <- function(v) g0[10L] + v - 1L + (step - exon) * ((v - 1L) %/% exon)                    # a position of the cDNA on the genome
  transgenic <- save(rbind(tg, data.frame(s = on_genome(a), e = on_genome(b))), "transgenic")
  ko <- draw(1.1); gone <- g0[21L] + step + c(-400L, exon + 399L)
  knockout <- save(ko[!(ko$s >= gone[1L] & ko$s <= gone[2L] | ko$e >= gone[1L] & ko$e <= gone[2L]), ], "knockout")
  out <- list(control = control, transgenic = transgenic, knockout = knockout, annotation = annotation, transgene = gene[10L], deleted = gene[21L])
  if (keep) .exonly_example_cache$x <- out
  out
}
