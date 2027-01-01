## =================================================================================================
## exonly-package.R: the help page of the package, its imports, the column names R CMD check has to be
## told, and .onLoad(). Functions of other packages are otherwise called with `::`.
## =================================================================================================

#' exonly: which gene is modified, from ATAC cut sites
#'
#' From two single-cell ATAC fragment files, a control and a test sample, the package finds the gene whose cDNA
#' the test sample carries as a transgene, or the gene whose exons are deleted in it.
#'
#' @details
#' **In one call**: [exonly_run()], from the files to the report.
#' [exonly_example()] makes a small synthetic data set to try it on.
#'
#' **Step by step**:
#' * input: [exonly_annotation()], [exonly_features()], [exonly_fragments()], [exonly_barcodes()], [exonly_check()]
#' * transgene: [exonly_counts()], [exonly_screen_transgene()]
#' * knockout: [exonly_windows()], [exonly_screen_knockout()]
#' * output: [exonly_screen_export()], or [exonly_write()], [exonly_screen_figures()] and
#'   [exonly_screen_report()] one by one; [exonly_gene_report()] for one gene
#' * the settings, each with its reason: [exonly_defaults()]
#'
#' The [tutorial](https://github.com/xiongqiutang/exonly/blob/main/vignettes/exonly-method.Rmd)
#' goes from two fragment files to a report and explains the method.
#' @keywords internal
#' @importFrom data.table ":=" ".N" "%chin%"
"_PACKAGE"

## Column names used inside data.table's `[`, and `.` itself. R CMD check would report each of them as a
## global variable without a binding.
utils::globalVariables(c(
  ## the calibration (statistics.R)
  "L",
  ".",
  ## block and feature table columns
  "tx_id", "gene", "seqn", "strand", "start", "end", "bp", "id", "cls", "gi", "k", "nxt", "num",
  ## transcript selection and the per-gene sums of the partition and its check
  "nblocks", "n", "N", "nseqn", "seqn1", "n_contigs", "reason",
  ## columns of the annotation sources: GTF and GFF3 attributes, the TxDb transcript table
  "type", "biotype", "gene_id", "gene_name", "tx", "tx_name", "g", "gname", "grp", "pmax_end",
  ## the i.<column> names in a data.table join
  "i.s", "i.e",
  ## the counts per gene (genes.R)
  "ec", "ic", "et", "it", "eb", "ib",
  ## ggplot2's data pronoun. ggplot2 is only suggested, so it cannot be imported.
  ".data"))

## Asks systemfonts for a font once, when the package is loaded. Loading EnsDb.Mmusculus.v79 before the
## first such question makes systemfonts fail for the rest of the session, and the check for the figure
## font (style.R) could not run. Asked first, it keeps working. A failure here is silent: exonly_font()
## reports it when a font is needed.
.onLoad <- function(libname, pkgname) {
  if (requireNamespace("systemfonts", quietly = TRUE))
    try(.exonly_fallback_path(), silent = TRUE)
  invisible(NULL)
}
