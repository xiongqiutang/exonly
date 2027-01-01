## =================================================================================================
## fragments.R: a handle on one fragment file, with its index and the names of its contigs.
##
## A query for a contig under a name the file does not use must not pass for "no cut sites". So the
## names are read from the index, never assumed, and the annotation's contigs are matched to them by
## name.
##
## The file is read with Rsamtools and not with the tabix command: Rsamtools raises an error for an
## unknown contig or an unreachable URL, where the command returns nothing and an exit status that is
## easily missed. It also accepts an index whose name is not <path>.tbi.
## =================================================================================================


## ---- small predicates ---------------------------------------------------------------------------

.exonly_is_url <- function(path) grepl("^(https?|ftp)://", path, ignore.case = TRUE)

.exonly_one_path <- function(x, what) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x))
    stop(what, " must be a single non-empty file path or https URL.", call. = FALSE)
  x
}

## The index names to try, in this order: <path>.tbi and .csi, which htslib expects, then the same
## without the data file's extensions (a.tbi beside a.tsv.gz). print() shows which one was used.
.exonly_index_candidates <- function(path) {
  stem <- sub("\\.(bgz|gz)$", "", path, ignore.case = TRUE)
  stem <- sub("\\.(tsv|bed|txt|vcf)$", "", stem, ignore.case = TRUE)
  unique(c(paste0(path, ".tbi"), paste0(path, ".csi"),
           paste0(stem, ".tbi"), paste0(stem, ".csi")))
}

.exonly_resolve_index <- function(path, index) {
  if (!is.null(index)) {
    index <- .exonly_one_path(index, "index")
    if (!.exonly_is_url(index) && !file.exists(index))
      stop("the index given does not exist:\n  ", index,
           "\nPass the path to the .tbi/.csi file, or index = NULL to look for it beside the ",
           "data file.", call. = FALSE)
    return(list(index = index, rule = "given"))
  }
  cand <- .exonly_index_candidates(path)
  if (.exonly_is_url(path))
    ## Looking for the file would cost a network request each time. The usual name is assumed, and
    ## reading the index fails if it is wrong.
    return(list(index = cand[1L], rule = "assumed (remote)"))
  hit <- which(file.exists(cand))
  if (!length(hit))
    stop("no tabix index found for\n  ", path, "\nTried:\n  ",
         paste(cand, collapse = "\n  "),
         "\nBuild one with `tabix -p bed <file>`, or pass index = <path to the .tbi> if it is there ",
         "under another name.", call. = FALSE)
  list(index = cand[hit[1L]], rule = if (hit[1L] <= 2L) "<path>.tbi" else "stem + .tbi")
}


## ---- contig naming ------------------------------------------------------------------------------

## The prefix, for messages and print() only; .exonly_contig_map() does the matching. Judged on the
## numbered chromosomes, X, Y and the mitochondrion, because scaffolds have no "chr" under either
## convention.
.exonly_prefix_of <- function(contigs) {
  if (!length(contigs)) return(NA_character_)
  v <- contigs[grepl("^(chr)?([0-9]+|[XY]|MT|M)$", contigs)]
  if (!length(v)) v <- contigs
  n <- sum(startsWith(v, "chr"))
  if (n == 0L) "" else if (n == length(v)) "chr" else NA_character_
}

## The file's own name for each contig in `want`, or NA where it has none: the name as given, with "chr"
## added, or with "chr" removed. Matched name by name, because one file can mix the conventions. The
## form that matches the most contigs is tried first.
.exonly_contig_map <- function(contigs, want) {
  want <- unique(as.character(want))
  if (!length(want)) return(stats::setNames(character(), character()))
  forms <- list(bare = want, chr = paste0("chr", want), stripped = sub("^chr", "", want))
  hits <- vapply(forms, function(v) sum(v %chin% contigs), 0L)
  ord <- unique(c(names(hits)[which.max(hits)], "bare", "chr", "stripped"))
  out <- rep(NA_character_, length(want))
  for (f in ord) {
    v <- forms[[f]]
    take <- is.na(out) & (v %chin% contigs)
    out[take] <- v[take]
    if (!anyNA(out)) break
  }
  stats::setNames(out, want)
}


## ---- the handle ---------------------------------------------------------------------------------

#' A handle on one fragment file
#'
#' Finds the file's index, reads the contig names from it, and keeps the barcodes to count. A mistake in
#' any of these could give wrong counts without an error, so they are settled before counting starts.
#'
#' @param path Path to a bgzipped, tabix-indexed fragment file, or an `https://` URL. A URL is read
#'   directly, without a download and without the `tabix` program: only the index and the parts of the
#'   file that are asked for are fetched.
#' @param index Path to the `.tbi` or `.csi` index, or `NULL` to look for it beside the data file: first
#'   `<path>.tbi` and `<path>.csi`, then the same without the data file's extensions (`a.tbi` for
#'   `a.tsv.gz`). For a URL only `<path>.tbi` is tried. Give it when the index has another name or is
#'   somewhere else; a local index for a remote data file is allowed.
#' @param barcodes The barcodes to count, from [exonly_barcodes()] or as a character vector. `NULL`
#'   (the default) counts every fragment, those of ambient barcodes and non-cells included.
#' @param name A short label for messages and [print()]. Defaults to the file's basename.
#' @param origin Where the library comes from: `"own"` for data of your own, `"public"` for a
#'   deposited dataset, or `NULL` (default) to leave it unstated. It changes no count; the screen report
#'   prints it with the data.
#' @param accession The accession of the library, as one string: a GEO series and sample
#'   (`"GSE123456, GSM1234567"`), an SRA or ENA run, an ArrayExpress or any other identifier under
#'   which the data can be found. **Required when `origin = "public"`**, and allowed for your own data
#'   too, once it is deposited.
#' @return An object of class `exonly_fragments`: a list with `path`, `index`, `index_rule` (how the
#'   index was found), `remote` (is the path a URL), `contigs` (the contig names in the index), `prefix`
#'   (`"chr"`, `""`, or `NA` for a file that mixes the two), `reference` (what the file's header says
#'   about the genome, see Details), `barcodes`, `name`, `origin` and `accession`.
#' @details **Contig names.** Whether a contig is called `11` or `chr11` is a property of the fragment
#'   file. The names are therefore taken from its index, and [exonly_count()] matches each contig of the
#'   feature table to them by name, with or without `chr`. A file that mixes the two is handled.
#'
#'   **The genome.** An index holds contig names but no contig lengths, so it cannot show that an
#'   annotation is of the wrong assembly. A Cell Ranger fragment file names its reference in its header
#'   (`# reference_path`, `# reference_version`, `# reference_fasta_hash`, `# reference_gtf_hash`).
#'   Those lines are read here and used by [exonly_check()] and [exonly_counts()].
#'
#'   Only the index and the header are read here. The counting functions open the file and close it
#'   again, so a handle can be kept, printed and passed around.
#' @seealso [exonly_barcodes()], [exonly_check()], [exonly_count()]
#' @examples
#' ex <- exonly_example()
#' exonly_fragments(ex$control, name = "control")
#'
#' ## some of the cells only, and where the library is from
#' exonly_fragments(ex$control, barcodes = c("CELL001-1", "CELL002-1"), origin = "own")
#' @export
exonly_fragments <- function(path, index = NULL, barcodes = NULL, name = NULL, origin = NULL, accession = NULL) {
  path <- .exonly_one_path(path, "path")
  pv <- .exonly_provenance(origin, accession)
  remote <- .exonly_is_url(path)
  if (!remote && !file.exists(path))
    stop("fragment file not found:\n  ", path,
         "\nA relative path is resolved against getwd(), which is ", getwd(), ".", call. = FALSE)
  idx <- .exonly_resolve_index(path, index)
  if (!is.null(name)) {
    if (!is.character(name) || length(name) != 1L || is.na(name))
      stop("name must be a single string, or NULL to use the file's basename.", call. = FALSE)
  } else {
    name <- basename(path)
  }
  if (!is.null(barcodes) && !inherits(barcodes, "exonly_barcodes"))
    barcodes <- exonly_barcodes(barcodes)

  tf <- Rsamtools::TabixFile(path, index = idx$index)
  ## Reads the index only, so it is cheap for a remote file too. An unreachable URL fails here.
  contigs <- tryCatch(as.character(Rsamtools::seqnamesTabix(tf)),
                      error = function(e)
                        stop("could not read the tabix index for\n  ", path, "\nindex: ",
                             idx$index, "\nhtslib says: ", conditionMessage(e),
                             if (remote)
                               paste0("\nFor a remote file this is usually a 404, a redirect or a",
                                      " rate-limit. Check the URL in a browser, or download the",
                                      " index and pass index = <local .tbi>.")
                             else "\nRebuild the index with `tabix -p bed <file>`.",
                             call. = FALSE))
  if (!length(contigs))
    stop("the tabix index for\n  ", path, "\nnames no contigs at all, so no query can match. ",
         "The index is empty or is not an index for this file; rebuild it with ",
         "`tabix -p bed <file>`.", call. = FALSE)

  structure(list(path = path, index = idx$index, index_rule = idx$rule, remote = remote,
                 contigs = contigs, prefix = .exonly_prefix_of(contigs),
                 reference = .exonly_reference(tf), barcodes = barcodes, name = name,
                 origin = pv$origin, accession = pv$accession),
            class = "exonly_fragments")
}

## Where a library comes from, as the user states it: the file does not say. Public data must have its
## accession, so that the reader of a report can find it.
.exonly_provenance <- function(origin, accession) {
  if (!is.null(origin)) {
    if (!is.character(origin) || length(origin) != 1L || is.na(origin) || !origin %in% c("own", "public"))
      stop("origin must be \"own\" (your own data), \"public\" (a deposited dataset) or NULL to leave it unstated.", call. = FALSE)
  }
  if (!is.null(accession)) {
    if (!is.character(accession) || length(accession) != 1L || is.na(accession) || !nzchar(trimws(accession)))
      stop("accession must be one string, such as \"GSE123456, GSM1234567\", or NULL.", call. = FALSE)
    accession <- trimws(accession)
  }
  if (identical(origin, "public") && is.null(accession))
    stop("origin = \"public\" needs the accession of the dataset (accession = \"GSE..., GSM...\", or an SRA, ENA or ",
         "ArrayExpress identifier): public data that is not named cannot be looked up by the reader of a report.", call. = FALSE)
  list(origin = origin, accession = accession)
}

## What the header says about the genome. A file may have no header, and a remote read can fail: the
## result is then an empty list.
.exonly_reference <- function(tf) {
  h <- tryCatch(Rsamtools::headerTabix(tf)$header, error = function(e) character())
  if (!length(h)) return(list())
  get1 <- function(key) {
    v <- sub(paste0("^#+\\s*", key, "="), "", grep(paste0("^#+\\s*", key, "="), h, value = TRUE))
    if (length(v)) v[[1L]] else NA_character_
  }
  out <- list(path = get1("reference_path"), version = get1("reference_version"),
              fasta_hash = get1("reference_fasta_hash"), gtf_hash = get1("reference_gtf_hash"),
              pipeline = get1("pipeline_version"), id = get1("id"))
  out[!vapply(out, function(v) is.na(v) || !nzchar(v), TRUE)]
}

#' @rdname exonly_fragments
#' @param x An `exonly_fragments` object.
#' @param ... Ignored.
#' @method print exonly_fragments
#' @export
print.exonly_fragments <- function(x, ...) {
  cat("<exonly_fragments>", x$name, "\n")
  cat("  path   :", x$path, if (x$remote) "  (read over the network)" else "", "\n")
  cat("  index  :", x$index, paste0("  (", x$index_rule, ")"), "\n")
  cat("  contigs:", length(x$contigs), "in the index:",
      paste(utils::head(x$contigs, 6L), collapse = ", "),
      if (length(x$contigs) > 6L) "..." else "", "\n")
  cat("  prefix :",
      if (is.na(x$prefix)) "MIXED -- some contigs start with \"chr\" and some do not"
      else if (nzchar(x$prefix)) "\"chr\" (contigs are chr1, chr2, ...)"
      else "none (contigs are 1, 2, ...)", "\n")
  if (length(x$reference))
    cat("  genome :", paste(names(x$reference), unlist(x$reference), sep = "=",
                            collapse = "  "), "\n")
  cat("  barcode:",
      if (is.null(x$barcodes))
        "NONE -- every fragment in a window will be counted, ambient barcodes included"
      else .exonly_num(length(x$barcodes)), "\n")
  cat("  origin :", if (is.null(x$origin)) "not stated (origin = \"own\" or \"public\")"
                    else if (x$origin == "own") "own data" else "public data",
      if (!is.null(x$accession)) paste0("  accession ", x$accession) else "", "\n")
  invisible(x)
}
