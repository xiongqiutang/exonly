## =================================================================================================
## barcodes.R: which nuclei are counted.
##
## A wrong barcode set is hard to see in the counts: one that does not match the file gives zeros, and
## one with too many cells shifts every gene a little, exons and introns alike, which no ratio shows. So
## a group is always given as values of a column and never by a collective name, every value must exist,
## and the result records what was kept and what was left out.
##
## Barcodes come in three forms: a 10x .h5 matrix (all called cells, no groups), a table with grouping
## columns, and the metadata of a merged Seurat object, which appends _1, _2, ... to barcodes that have
## no such suffix in the fragment file.
## =================================================================================================


## ---- reading and checking the barcodes ----------------------------------------------------------

.exonly_h5_barcodes <- function(h5) {
  .exonly_need("hdf5r")
  f <- hdf5r::H5File$new(h5, mode = "r")
  on.exit(f$close_all(), add = TRUE)
  if (!f$exists("matrix") || !f$exists("matrix/barcodes"))
    stop("the HDF5 file\n  ", h5, "\nhas no matrix/barcodes dataset, so it is not a 10x filtered ",
         "feature-barcode matrix. Read the barcodes yourself and pass the character vector, or ",
         "pass the pipeline's barcodes.tsv.gz through data.table::fread().", call. = FALSE)
  as.character(f[["matrix/barcodes"]][])
}

.exonly_bc_clean <- function(b, src) {
  b <- as.character(b)
  if (anyNA(b) || !all(nzchar(b)))
    stop("the barcode set from ", src, " has ", sum(is.na(b) | !nzchar(b)),
         " missing or empty value(s). A blank barcode matches no fragment and an NA matches ",
         "nothing either; drop those rows before building the set.", call. = FALSE)
  b
}


## ---- the group filter ---------------------------------------------------------------------------

## The groups as a named list, one element per column with the values to keep. A plain character vector
## is short for one column, and needs `by` unless the table has only one column to group by.
.exonly_group_spec <- function(d, group, by, barcode_col) {
  if (is.null(group)) return(list())
  if (is.list(group)) {
    if (!length(names(group)) || any(!nzchar(names(group))))
      stop("group given as a list must be NAMED, one element per grouping column, e.g. ",
           "group = list(sample = \"control\", celltype = \"Beta\").", call. = FALSE)
    return(lapply(group, as.character))
  }
  cand <- setdiff(names(d), barcode_col)
  if (is.null(by)) {
    if (length(cand) == 1L) {
      by <- cand
    } else {
      stop("group was given but not which column it refers to. Pass by = <column>, or group as a ",
           "named list. The columns available besides '", barcode_col, "' are: ",
           paste(cand, collapse = ", "), ".", call. = FALSE)
    }
  }
  stats::setNames(list(as.character(group)), by)
}

.exonly_apply_group <- function(d, spec) {
  hit <- matrix(TRUE, nrow(d), length(spec))        # rows x columns: does the row hold a wanted value
  lev <- vector("list", length(spec))
  for (i in seq_along(spec)) {
    col <- names(spec)[[i]]
    want <- spec[[i]]
    if (!col %in% names(d))
      stop("there is no column '", col, "' in the barcode table. Its columns are: ",
           paste(names(d), collapse = ", "), ".", call. = FALSE)
    v <- as.character(d[[col]])
    have <- sort(unique(v))
    ## A misspelt value, or one that only the other sample has, would otherwise give an empty set and
    ## a table of zeros.
    miss <- setdiff(want, have)
    if (length(miss))
      stop("column '", col, "' has no value(s) ", paste0("\"", miss, "\"", collapse = ", "),
           ". It holds ", length(have), ": ", paste0("\"", have, "\"", collapse = ", "),
           ".\nA group is the literal values of a column, so a collective name such as \"all cells\" ",
           "has to be written out as the values it stands for.", call. = FALSE)
    hit[, i] <- v %chin% want
  }
  ## Each column again, within the rows that the other columns keep: a cell type may exist only in another
  ## sample of the table, and the numbers recorded should be this sample's.
  for (i in seq_along(spec)) {
    v <- as.character(d[[names(spec)[[i]]]])[rowSums(!hit[, -i, drop = FALSE]) == 0L]
    miss <- setdiff(spec[[i]], v)
    if (length(miss))
      stop("no barcode has ", names(spec)[[i]], " ", paste0("\"", miss, "\"", collapse = ", "), " together with ",
           paste0(names(spec)[-i], " ", vapply(spec[-i], function(w) paste0("\"", w, "\"", collapse = "/"), ""),
                  collapse = " and "), ". Leave the value out for this sample.", call. = FALSE)
    n <- table(v, useNA = "ifany")
    val <- names(n); val[is.na(val)] <- "(missing)"
    lev[[i]] <- data.table::data.table(column = names(spec)[[i]], value = val, n = as.integer(n),
                                       kept = names(n) %chin% spec[[i]])
  }
  list(keep = rowSums(!hit) == 0L, levels = data.table::rbindlist(lev))
}


## ---- the constructor ----------------------------------------------------------------------------

#' The barcode set for one sample
#'
#' Chooses the cells to count. Takes a character vector, a metadata table with grouping columns, or a
#' 10x `.h5` matrix, and returns the unique barcodes with a record of the groups that were kept and left
#' out.
#'
#' @param x A character vector of barcodes; a `data.frame` or `data.table` with a barcode column and
#'   any number of grouping columns; or the path of a 10x `.h5` filtered feature-barcode matrix, which
#'   needs the `hdf5r` package.
#' @param group `NULL` (the default) for every barcode in `x`, or the values to keep: a named list with
#'   one element per column (`list(sample = "control", celltype = "Beta")`), or a character vector of
#'   values of the column that `by` names. A row is kept if it matches in every column. A value that the
#'   column does not hold is an error, also when it occurs only in rows the other columns leave out.
#' @param strip_suffix `TRUE` removes a trailing `_<digits>` from each barcode. A Seurat object that
#'   merged several libraries writes `AAACAGCCAAGCTACC-1_3` where the fragment file has
#'   `AAACAGCCAAGCTACC-1`; without the removal no barcode matches and every count is zero. The default
#'   is `FALSE`, since other sources need no change. A warning is given if nothing was removed.
#' @param by The grouping column, when `group` is a plain character vector. It can be left out only if
#'   the table has exactly one column besides the barcodes.
#' @param barcode_col The barcode column of a table. Defaults to `"barcode"`.
#' @return A character vector of unique barcodes, of class `exonly_barcodes`, with two attributes:
#'   * `attr(, "exonly_barcodes")`: a list of `source`, `n_supplied`, `n` (barcodes in the set),
#'     `n_stripped`, `n_duplicates` (removed), `group` and `strip_suffix`.
#'   * `attr(, "exonly_groups")`: one row per value of every grouping column used: `column`, `value`,
#'     `n` (barcodes with it, among the rows that the other columns keep) and `kept`. [exonly_check()]
#'     prints it.
#' @details Reading a `.h5` matrix opens a large file for a short vector, so keep the result if you
#'   need it more than once. It holds every called cell of the library and no cell types.
#' @seealso [exonly_fragments()], [exonly_check()]
#' @examples
#' cells <- data.frame(barcode = sprintf("CELL%03d-1", 1:4), sample = "s1",
#'                     celltype = c("A", "A", "B", "B"))
#' exonly_barcodes(cells, group = list(sample = "s1", celltype = "A"))
#'
#' ## barcodes of an object that merged several libraries
#' as.character(exonly_barcodes(c("CELL001-1_2", "CELL002-1_2"), strip_suffix = TRUE))
#' @export
exonly_barcodes <- function(x, group = NULL, strip_suffix = FALSE, by = NULL,
                            barcode_col = "barcode") {
  if (!isTRUE(strip_suffix) && !isFALSE(strip_suffix))
    stop("strip_suffix must be a single TRUE or FALSE.", call. = FALSE)
  if (inherits(x, "exonly_barcodes") && is.null(group) && isFALSE(strip_suffix)) return(x)

  lev <- NULL
  if (is.data.frame(x)) {
    d <- data.table::as.data.table(x)
    if (!barcode_col %in% names(d))
      stop("the barcode table has no column '", barcode_col, "'. Its columns are: ",
           paste(names(d), collapse = ", "),
           ". Pass barcode_col = <column> if the barcodes are under another name.", call. = FALSE)
    if (!nrow(d))
      stop("the barcode table has no rows, so the set would be empty and every count would be ",
           "zero.", call. = FALSE)
    spec <- .exonly_group_spec(d, group, by, barcode_col)
    ap <- .exonly_apply_group(d, spec)
    lev <- ap$levels
    b <- .exonly_bc_clean(d[[barcode_col]][ap$keep], "the barcode table")
    src <- paste0("data.frame (", nrow(d), " rows)")
    n_supplied <- nrow(d)
    if (!length(b))
      stop("the group selected 0 of the ", nrow(d), " rows in the barcode table. Every value ",
           "asked for is present in its column, so the combination is what is empty -- check that ",
           "this sample has these cell types: ",
           paste(utils::head(unique(paste0(lev$column, "=", lev$value)), 12L), collapse = ", "),
           ".", call. = FALSE)
  } else if (is.character(x) && length(x) == 1L && grepl("\\.h5$", x, ignore.case = TRUE)) {
    if (!file.exists(x))
      stop("HDF5 matrix not found:\n  ", x, call. = FALSE)
    if (!is.null(group))
      stop("a 10x .h5 matrix holds barcodes and nothing to group them by, so group = must be ",
           "NULL here. Read the cell types from your own metadata table and pass that instead -- ",
           "the .h5 gives every CALLED cell of the library and no cell-type selection is possible ",
           "from it.", call. = FALSE)
    b <- .exonly_bc_clean(.exonly_h5_barcodes(x), "the .h5 matrix")
    src <- paste0("10x .h5 (", basename(x), ")")
    n_supplied <- length(b)
  } else if (is.character(x) || is.factor(x)) {
    if (!is.null(group))
      stop("group = was given but x is a plain character vector, which has nothing to group by. ",
           "Pass the metadata table (barcode plus the grouping columns) instead, or subset the ",
           "vector yourself and leave group = NULL.", call. = FALSE)
    if (length(x) == 1L && (file.exists(x) || grepl("[/\\\\]|[.](csv|tsv|txt|gz)$", x)))
      stop("x looks like a file path rather than a barcode:\n  ", x,
           if (!file.exists(x)) "\nThere is no such file.",
           "\nOnly a 10x .h5 matrix is read directly. Read a csv with data.table::fread() and ",
           "pass the table, so that the grouping columns come with it.", call. = FALSE)
    b <- .exonly_bc_clean(x, "the barcode vector")
    src <- paste0("character vector (", length(b), ")")
    n_supplied <- length(b)
  } else {
    stop("x must be a character vector of barcodes, a data.frame with a '", barcode_col,
         "' column, or a path to a 10x .h5 matrix; got ", class(x)[1L], ".", call. = FALSE)
  }

  n_strip <- 0L
  if (isTRUE(strip_suffix)) {
    s <- sub("_[0-9]+$", "", b)
    n_strip <- sum(s != b)
    if (n_strip == 0L)
      warning("exonly_barcodes(): strip_suffix = TRUE removed nothing -- none of the ", length(b),
              " barcode(s) ends in _<digits>. The strip is for a Seurat object that merged several ",
              "libraries (AAACAGCCAAGCTACC-1_3); barcodes that end in -1 need no strip.", call. = FALSE)
    b <- s
  }
  n_dup <- length(b) - length(unique(b))
  b <- unique(b)

  out <- structure(b, class = c("exonly_barcodes", "character"))
  data.table::setattr(out, "exonly_barcodes",
                      list(source = src, n_supplied = n_supplied, n = length(b),
                           n_stripped = n_strip, n_duplicates = n_dup,
                           group = group, strip_suffix = isTRUE(strip_suffix)))
  data.table::setattr(out, "exonly_groups",
                      if (is.null(lev)) data.table::data.table(
                        column = character(), value = character(), n = integer(),
                        kept = logical()) else lev)
  out
}

#' @rdname exonly_barcodes
#' @param ... Ignored.
#' @method print exonly_barcodes
#' @export
print.exonly_barcodes <- function(x, ...) {
  m <- attr(x, "exonly_barcodes")
  cat("<exonly_barcodes>", .exonly_num(length(x)), "barcode(s)\n")
  cat("  source :", m$source, "\n")
  cat("  example:", paste(utils::head(unclass(x), 2L), collapse = ", "), "\n")
  if (m$strip_suffix)
    cat("  strip  : _<digits> removed from", .exonly_num(m$n_stripped), "barcode(s)\n")
  if (m$n_duplicates > 0L)
    cat("  dupes  :", .exonly_num(m$n_duplicates), "duplicate(s) removed\n")
  g <- attr(x, "exonly_groups")
  if (!is.null(g) && nrow(g)) {
    for (col in unique(g$column)) {
      s <- g[g$column == col]
      cat("  ", col, ": kept ", paste0(s$value[s$kept], " (", s$n[s$kept], ")", collapse = ", "),
          "\n", sep = "")
      if (any(!s$kept))
        cat("  ", strrep(" ", nchar(col)), "  LEFT OUT ",
            paste0(s$value[!s$kept], " (", s$n[!s$kept], ")", collapse = ", "), "\n", sep = "")
    }
  } else {
    cat("  groups : none -- every barcode supplied is in the set\n")
  }
  invisible(x)
}
