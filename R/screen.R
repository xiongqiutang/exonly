## =================================================================================================
## screen.R: the exonly_screen object, how it prints, and its CSV files.
## =================================================================================================

.exonly_screen <- function(parts, meta) {
  structure(parts, class = "exonly_screen", exonly_screen = meta)
}

## Where the data of a screen came from: the libraries of each sample (name, fragment file, origin and
## accession as given to exonly_fragments(), cut sites counted, number of barcodes or NA for all), and the
## annotation. A screen takes them from the attributes of the table it is given; a table read back from a
## file has lost those, and the result is then NULL. `table` names the file the counts were read from.
.exonly_source <- function(control = NULL, test = NULL, annotation = NULL, table = NULL) {
  lib <- function(x) {
    if (is.null(x)) return(NULL)
    if (!is.null(x$path) || !is.null(x$name)) x <- list(x)           # one library, not a list of them
    ## a missing value may come as NULL, "" or the string "NA"
    chr <- function(v) { v <- as.character(unlist(v) %||% NA_character_)[1L]; if (is.na(v) || v %in% c("", "NA")) NA_character_ else v }
    x <- lapply(x, function(m) list(name = chr(m$name), path = chr(m$path),
                                    origin = chr(m$origin), accession = chr(m$accession),
                                    barcodes = suppressWarnings(as.numeric(unlist(m$barcodes) %||% NA_real_))[1L],
                                    cut_sites = suppressWarnings(as.numeric(unlist(m$cut_sites) %||% NA_real_))[1L]))
    if (length(x)) x else NULL
  }
  an <- if (is.null(annotation)) NULL else
    list(source = as.character(annotation$source %||% NA_character_)[1L], genome = as.character(annotation$genome %||% NA_character_)[1L],
         release = as.character(annotation$release %||% NA_character_)[1L], rule = as.character(annotation$rule %||% NA_character_)[1L])
  s <- list(control = lib(control), test = lib(test), annotation = an,
            table = if (is.null(table)) NULL else as.character(table)[1L])
  if (is.null(s$control) && is.null(s$test) && is.null(s$annotation) && is.null(s$table)) NULL else s
}

## What a window of a knockout screen is called: "E" and the number of the transcript's exon when every
## window tested has one, otherwise its id in the feature table, which counts the coding exons. Never a
## mixture, so that "E2" means one thing in a report.
.exonly_ko_exon <- function(id, exon_number, m)
  if (identical(m$exon_names, "transcript") && length(exon_number) == length(id)) paste0("E", exon_number) else as.character(id)

## Where step 1 put the gene of interest of a transgene screen, in words.
.exonly_tg_asked <- function(rank, m) {
  if (is.na(rank)) return(sprintf("not testable (a cut-site count below %s)", format(m$min_cuts)))
  if (rank > m$top) return(sprintf("rank %s, outside the %d candidates of step 1", .exonly_num(rank), m$top))
  sprintf("rank %d", rank)
}

#' @export
print.exonly_screen <- function(x, ...) {
  m <- attr(x, "exonly_screen", exact = TRUE)
  if (identical(m$kind, "knockout"))
    cat(sprintf("<exonly_screen> knockout screen: %s windows of %s genes tested\n",
                .exonly_num(m$n_windows), .exonly_num(m$n_genes)))
  else
    cat(sprintf("<exonly_screen> %s screen: %s testable genes of %s\n", m$kind,
                .exonly_num(m$n_powered), .exonly_num(m$n_genes)))
  if (identical(m$kind, "transgene")) {
    cat(sprintf("  excess scatter A = %.3f (B = %.2f): the two samples are %scomparable (limit %s)\n",
                m$A, m$B, if (m$comparable) "" else "NOT ", format(m$max_excess)))
    cat(sprintf("  step 1: the %d highest scores z, no threshold\n", m$top))
    cat(sprintf("  step 2: fragments that join two exons across at least %s bp of intron\n", .exonly_num(m$limit)))
    r <- x$result; i <- which(r$verdict == "TRANSGENE")
    for (k in i)
      cat(sprintf("  TRANSGENE: %s, odds ratio %.2f (%.2f-%.2f), z %.1f; exon-joining %s of %s, control %s of %s\n",
                  r$gene[k], r$odds_ratio[k], r$lo[k], r$hi[k], r$z[k], .exonly_num(r$joined_tg[k]),
                  .exonly_num(r$exonic_tg[k]), .exonly_num(r$joined_ctrl[k]),
                  .exonly_num(r$exonic_ctrl[k])))
    if (!length(i))
      cat(if (m$comparable) "  no transgene detected\n"
          else "  no gene called, and no conclusion: excess scatter reduces sensitivity\n")
    short <- r$gene[r$long_intron %in% FALSE]
    if (length(short))
      cat(sprintf("  no intron long enough for step 2 in: %s\n", paste(short, collapse = ", ")))
    if (!is.null(m$gene)) {
      k <- which(r$gene == m$gene)[1L]
      cat(sprintf("  %s (gene of interest): %s; exon-joining %s of %s, control %s of %s: %s\n", m$gene, .exonly_tg_asked(r$rank[k], m),
                  .exonly_num(r$joined_tg[k]), .exonly_num(r$exonic_tg[k]),
                  .exonly_num(r$joined_ctrl[k]), .exonly_num(r$exonic_ctrl[k]), r$verdict[k]))
    }
  } else {
    cat(sprintf("  step 1: odds ratio of the window significantly below %s (%g%% interval, corrected for %s windows), among the %d lowest\n",
                format(m$half), 100 * m$conf, .exonly_num(m$n_windows), m$top))
    if (isTRUE(m$n_genes_nearby > 0L))
      cat(sprintf("  compared with the DNA within %s bp of the gene, the rest of it holding fewer than %s cut sites: %s gene%s\n",
                  .exonly_num(m$near), format(m$min_rest), .exonly_num(m$n_genes_nearby), if (m$n_genes_nearby == 1L) "" else "s"))
    if (isTRUE(m$n_genes_untested > 0L))
      cat(sprintf("  not tested, too few cut sites both in the rest of the gene and beside it: %s gene%s\n",
                  .exonly_num(m$n_genes_untested), if (m$n_genes_untested == 1L) "" else "s"))
    cat(sprintf("  step 2: the window holds less than %s of the background, or the stretch below %s is %s bp or longer\n",
                format(m$half), format(m$half), .exonly_num(m$long)))
    r <- x$result; lab <- .exonly_ko_exon(r$id, r$exon_number, m)
    for (k in which(r$verdict == "KNOCKOUT"))
      cat(sprintf("  KNOCKOUT: %s (%s), cut sites %s -> %s, odds ratio %.3f (upper limit %.2f); %s of %s expected from the background; stretch %s bp\n",
                  r$gene[k], lab[k], .exonly_num(r$ctrl[k]), .exonly_num(r$tg[k]), r$odds_ratio[k], r$upper[k],
                  .exonly_num(r$tg[k]), .exonly_num(round(r$expected[k])), .exonly_num(r$stretch_bp[k])))
    if (!any(r$verdict == "KNOCKOUT")) cat("  no knockout detected\n")
    cand <- which(r$verdict == "candidate")
    if (length(cand))
      cat(sprintf("  candidate (cut sites reduced, deletion not confirmed): %s\n",
                  paste(sprintf("%s (%s)", r$gene[cand], lab[cand]), collapse = ", ")))
    if (!is.null(m$gene)) {
      k <- which(r$gene == m$gene)[1L]
      cat(sprintf("  %s (%s), gene of interest: rank %s, %s\n", m$gene, lab[k], .exonly_num(r$rank[k]), r$verdict[k]))
    }
    if (!identical(m$exon_names, "transcript"))
      cat("  (a window is named by its coding exon in the feature table, which gives no exon number of the transcript)\n")
  }
  cat(sprintf("  components: %s\n", paste(names(x), collapse = ", ")))
  invisible(x)
}

## ---- the CSV files ------------------------------------------------------------------------------

## Where exonly_write() puts each component.
.exonly_write_paths <- function(kind, dir, prefix = NULL, which = NULL, files = NULL) {
  spec <- .exonly_write_spec(kind)
  if (is.null(prefix)) prefix <- if (identical(kind, "transgene")) "screen_" else "ko_"
  k <- if (is.null(which)) names(spec) else intersect(which, names(spec))
  base <- vapply(k, function(x)
    if (!is.null(files) && x %in% names(files)) files[[x]] else paste0(prefix, spec[[x]]$file), "")
  stats::setNames(file.path(dir, base), k)
}

## One entry per component: its columns in their order (NULL: as the screen holds them), the columns that
## are renamed, the element of the screen, the file name and the order of the rows.
.exonly_write_spec <- function(kind) {
  if (identical(kind, "transgene")) list(
    all_genes = list(
      cols = c("gene", "CONTIG", "exon_ctrl", "intron_ctrl", "exon_tg", "intron_tg",
               "exon_bp", "intron_bp", "fold", "se", "lo", "hi", "powered"),
      rename = c(odds_ratio = "fold"), from = "genes", file = "all_genes.csv", order = "genes"),
    calibration = list(
      cols = c("win", "n", "se_mid", "sdL"), rename = character(),
      from = "calibration", file = "calibration.csv", order = "win"),
    result = list(cols = NULL, rename = character(), from = "result", file = "result.csv",
                  order = "asis"),
    joined = list(cols = NULL, rename = character(), from = "joined", file = "joined.csv",
                  order = "asis"),
    fragments = list(cols = NULL, rename = character(), from = "fragments", file = "fragments.csv",
                     order = "asis"))
  else list(
    result = list(cols = NULL, rename = character(), from = "result", file = "result.csv", order = "asis"),
    windows = list(cols = NULL, rename = character(), from = "windows", file = "windows.csv.gz", order = "asis"),
    bins = list(cols = NULL, rename = character(), from = "bins", file = "bins.csv", order = "asis"),
    background = list(cols = NULL, rename = character(), from = "background", file = "background.csv", order = "asis"))
}

#' Write the tables of a screen as CSV files
#'
#' Writes each table of a screen to a file of its own in one folder.
#'
#' @param x An `exonly_screen` from [exonly_screen_transgene()] or [exonly_screen_knockout()].
#' @param dir Directory to write into. It must already exist.
#' @param prefix Put before every file name. `NULL` takes the default for the kind of screen, `"screen_"`
#'   for a transgene screen and `"ko_"` for a knockout screen.
#' @param which `NULL` for every component this screen has, or a character vector of component
#'   names (`"all_genes"`, `"calibration"`, `"result"`, `"joined"`, `"fragments"` for a transgene
#'   screen; `"result"`, `"windows"`, `"bins"`, `"background"` for a knockout one).
#' @param files A named character vector of file names used as they are, without `prefix`, for the
#'   components it names, e.g. `files = c(all_genes = "genes.csv")`.
#' @param contig_column What the contig column is called in the written file, `"chrom"` or `"seqn"`. The
#'   names of the contigs are written as they are.
#' @param genes_order How `all_genes.csv` is sorted. `"powered"` (default): the testable genes first,
#'   then by falling odds ratio. `"powered_na_first"`: the same, but genes without an odds ratio (`NA`)
#'   stand at the head of the genes that are not testable and not at their end. `"powered_asc"`: the genes
#'   that are not testable first, then by rising odds ratio. Ties are in alphabetical order of the gene.
#'   `"feature"` keeps the order of [exonly_genes()].
#' @param ... Passed to [data.table::fwrite()]. A base name ending in `.gz` is compressed by
#'   `fwrite` itself.
#' @return The paths written, a named character vector, invisibly.
#' @details `all_genes` and `calibration` of a transgene screen are written with a fixed set of columns in a
#'   fixed order; in `all_genes` the odds ratio is called `fold`, and `z` is left out. Every other
#'   component, and all of a knockout screen, is written as the screen holds it. `contig_column` and
#'   `genes_order` apply to `all_genes` only.
#' @seealso [exonly_screen_transgene()], [exonly_screen_knockout()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' counts <- exonly_counts(exonly_fragments(ex$control), exonly_fragments(ex$transgenic), ft,
#'                         exon_pairs = TRUE)
#' d <- file.path(tempdir(), "exonly-tables"); dir.create(d, showWarnings = FALSE)
#' basename(exonly_write(exonly_screen_transgene(counts), d))
#' @export
exonly_write <- function(x, dir, prefix = NULL, which = NULL, files = NULL,
                         contig_column = c("chrom", "seqn"),
                         genes_order = c("powered", "powered_na_first", "powered_asc", "feature"),
                         ...) {
  if (!inherits(x, "exonly_screen"))
    stop("exonly_write() writes an exonly_screen, from exonly_screen_transgene() or ",
         "exonly_screen_knockout(). Got ", paste(class(x), collapse = "/"),
         ". A single data.table is written with data.table::fwrite().", call. = FALSE)
  if (missing(dir) || !is.character(dir) || length(dir) != 1L || is.na(dir))
    stop("dir must be one directory path.", call. = FALSE)
  if (!dir.exists(dir))
    stop("dir \"", dir, "\" does not exist. exonly_write() does not create it: a results tree ",
         "made silently in the working directory is worse than a refusal.", call. = FALSE)
  contig_column <- match.arg(contig_column)
  genes_order <- match.arg(genes_order)
  m <- attr(x, "exonly_screen", exact = TRUE)
  spec <- .exonly_write_spec(m$kind)
  if (!is.null(prefix) && (!is.character(prefix) || length(prefix) != 1L || is.na(prefix)))
    stop("prefix must be one string, or NULL for the default.", call. = FALSE)
  have <- names(spec)[vapply(spec, function(s) !is.null(x[[s$from]]), TRUE)]
  if (is.null(which)) which <- have
  bad <- setdiff(which, names(spec))
  if (length(bad))
    stop("this ", m$kind, " screen has no component ", paste0("\"", bad, "\"", collapse = ", "),
         ". It writes: ", paste(have, collapse = ", "), ".", call. = FALSE)
  empty <- setdiff(which, have)
  if (length(empty))
    stop("component ", paste0("\"", empty, "\"", collapse = ", "), " is NULL in this screen, so ",
         "there is nothing to write.", call. = FALSE)
  if (!is.null(files)) {
    if (!is.character(files) || is.null(names(files)) || any(!nzchar(names(files))))
      stop("files must be a character vector named by component, e.g. ",
           "c(all_genes = \"my_genes.csv\").", call. = FALSE)
    bad <- setdiff(names(files), names(spec))
    if (length(bad))
      stop("files names a component this screen does not write: ",
           paste(bad, collapse = ", "), ". It writes: ", paste(names(spec), collapse = ", "), ".",
           call. = FALSE)
  }
  target <- .exonly_write_paths(m$kind, dir, prefix = prefix, which = which, files = files)
  out <- character(0)
  for (k in which) {
    s <- spec[[k]]
    ## a copy: the renames and sorts below are in place and would change the caller's screen
    d <- data.table::copy(data.table::as.data.table(x[[s$from]]))
    if (length(s$rename)) {
      hit <- intersect(names(s$rename), names(d))
      if (length(hit)) data.table::setnames(d, hit, unname(s$rename[hit]))
    }
    if (s$order == "win") data.table::setorderv(d, "win")
    ## Each order() is computed outside the `[`: inside it data.table replaces order() by its own, which has
    ## no `method`. The alphabetical sort comes first, as the tie-break of the others. setorderv() places NA
    ## first, order() places it last.
    if (s$order == "genes") {
      oa <- order(d$gene, method = "radix"); a <- d[oa]
      d <- switch(genes_order,
        feature = d,
        powered = { ob <- order(-a$powered, -a$fold); a[ob] },
        powered_na_first = data.table::setorderv(a, c("powered", "fold"), order = c(-1L, -1L)),
        powered_asc = { oc <- order(a$powered, a$fold); a[oc] })
    }
    cols <- s$cols
    if (!is.null(cols)) {
      cols[cols == "CONTIG"] <- contig_column
      if (identical(contig_column, "seqn") && "chrom" %in% names(d))
        data.table::setnames(d, "chrom", "seqn")
      miss <- setdiff(cols, names(d))
      if (length(miss))
        stop("component \"", k, "\" is missing ", paste(miss, collapse = ", "),
             ". Present: ",
             paste(names(d), collapse = ", "), ".", call. = FALSE)
      d <- d[, cols, with = FALSE]
    }
    p <- target[[k]]
    data.table::fwrite(d, p, ...)
    out[[k]] <- p
  }
  invisible(out)
}
