## =================================================================================================
## run.R -- a screen in one call: two samples and an annotation in, a folder with the result out.
## Every step is one of the package's own functions with its own defaults; nothing is decided here.
## =================================================================================================

#' A genome-wide screen from the fragment files to the report, in one call
#'
#' Builds the feature table, checks both samples against it, counts, screens, and writes the tables, the
#' figures and the report into one folder.
#'
#' @param control,test The control and the test sample: the path of a fragment file, or a handle from
#'   [exonly_fragments()], which also takes the barcodes to count and the name and accession the report
#'   prints. For a sample of several libraries, a list of either (knockout side only).
#'   **Their order matters**: the screens look for what the test sample has gained or lost, so two samples
#'   that are swapped give a clean negative result.
#' @param annotation What [exonly_annotation()] takes -- the path of a GTF or GFF3 file, an `EnsDb`, a `TxDb`
#'   -- or a feature table from [exonly_features()]. It must be of the genome the reads were aligned to.
#' @param kind `"transgene"`: the test sample carries a cDNA construct. `"knockout"`: exons of a gene are
#'   deleted in it.
#' @param dir The folder to write to. It is created; files of the same names are overwritten.
#' @param gene A gene to report whatever its rank, or `NULL`. It also gets a page of its own
#'   ([exonly_gene_report()]).
#' @param samples What the two samples are called in the figures and the reports, `c(control, test)`.
#' @param missing_contigs As in [exonly_counts()].
#' @param quiet Suppress the progress messages.
#' @param ... Settings of the screen, passed to [exonly_screen_transgene()] or [exonly_screen_knockout()].
#' @return Invisibly, a list with `features`, `counts`, `screen` and `files`, the paths written.
#' @details **The folder.** `transgene_report.pdf` or `knockout_report.pdf`, and `gene_report_<gene>.pdf` when
#'   a gene was named; `tables/` and `figures/`, as [exonly_screen_export()] writes them; and `counts.rds`.
#'
#'   **Counting takes minutes, the rest seconds.** `counts.rds` holds the counts, written before the screen is
#'   run, so another setting or another gene needs no new count:
#'
#'   ```
#'   counts <- readRDS("out/counts.rds")
#'   exonly_screen_export(exonly_screen_transgene(counts, top = 20), "out_top20")
#'   ```
#' @seealso [exonly_screen_transgene()], [exonly_screen_knockout()], [exonly_screen_report()]
#' @examples
#' ex <- exonly_example()
#' d <- file.path(tempdir(), "exonly-run")
#' r <- exonly_run(ex$control, ex$transgenic, ex$annotation, "transgene", dir = d, quiet = TRUE)
#' r$screen
#' list.files(d)
#'
#' ## only some of the cells, under names of your own, and one gene reported whatever its rank
#' cells <- sprintf("CELL%03d-1", seq_len(150))
#' wt <- exonly_fragments(ex$control, barcodes = cells, name = "WT")
#' ko <- exonly_fragments(ex$knockout, barcodes = cells, name = "KO")
#' exonly_run(wt, ko, ex$annotation, "knockout", dir = file.path(tempdir(), "exonly-ko"), gene = ex$deleted, quiet = TRUE)
#' @export
exonly_run <- function(control, test, annotation, kind, dir, gene = NULL, samples = NULL,
                       missing_contigs = c("error", "drop"), quiet = FALSE, ...) {
  if (missing(kind) || !is.character(kind) || length(kind) != 1L || !kind %in% c("transgene", "knockout"))
    stop("kind must be \"transgene\" (the test sample carries a cDNA construct) or \"knockout\" (exons are deleted in it).", call. = FALSE)
  if (missing(dir) || !is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir))
    stop("dir must be one folder to write to.", call. = FALSE)
  .exonly_flag(quiet, "quiet"); missing_contigs <- match.arg(missing_contigs); tg <- kind == "transgene"
  if (!is.null(samples) && (!is.character(samples) || length(samples) != 2L || anyNA(samples) || any(!nzchar(samples))))
    stop("samples must be two names, c(control, test).", call. = FALSE)
  ## what the screen would refuse is refused now and not after the count
  screen <- if (tg) exonly_screen_transgene else exonly_screen_knockout
  bad <- setdiff(...names(), setdiff(names(formals(screen)), c("counts", "windows", "exon_pairs", "contig")))
  if (length(bad)) stop("the ", kind, " screen has no setting ", paste(bad, collapse = ", "), ".", call. = FALSE)
  say <- function(...) if (!quiet) message("exonly_run(): ", ...)

  handles <- function(x) lapply(if (inherits(x, "exonly_fragments") || !is.list(x)) list(x) else x,
                                function(h) if (inherits(h, "exonly_fragments")) h else exonly_fragments(h))
  control <- handles(control); test <- handles(test)
  if (tg && (length(control) > 1L || length(test) > 1L))
    stop("the transgene side counts one library for each sample; merge the fragment files of a sample first.", call. = FALSE)

  say("building the feature table")
  given <- is.data.frame(annotation) && !is.null(attr(annotation, "exonly", exact = TRUE))
  if (!given && !inherits(annotation, "exonly_annotation")) annotation <- exonly_annotation(annotation)
  features <- if (given) annotation else exonly_features(annotation)
  if (!is.null(gene) && (!is.character(gene) || length(gene) != 1L || !gene %in% features$gene))
    stop(.exonly_no_gene(gene, "the feature table"), call. = FALSE)
  for (h in c(control, test)) { say("checking ", h$name); exonly_check(h, features, time = FALSE, verbose = FALSE, missing_contigs = missing_contigs) }

  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    stop("cannot create the folder \"", dir, "\".", call. = FALSE)
  say("counting, which takes a few minutes for files of a few gigabytes")
  counts <- if (tg) exonly_counts(control[[1L]], test[[1L]], features, exon_pairs = TRUE, missing_contigs = missing_contigs, verbose = !quiet)
            else exonly_windows(control, test, features, missing_contigs = missing_contigs, verbose = !quiet)
  rds <- file.path(dir, "counts.rds"); saveRDS(counts, rds)

  s <- screen(counts, gene = gene, ...)
  out <- exonly_screen_export(s, dir, samples = samples, quiet = quiet)
  one <- if (!is.null(gene))
    exonly_gene_report(counts, gene, control, test, features = features, annotation = if (given) NULL else annotation,
                       dir = dir, samples = samples, quiet = quiet)
  if (!quiet) message(paste(utils::capture.output(s), collapse = "\n"))
  invisible(list(features = features, counts = counts, screen = s,
                 files = unname(c(rds, out$tables, attr(out$figures, "files"), out$report, attr(one, "files")))))
}
