## The style of every figure: colours, type sizes, line widths and the font.

#' The figure style: colours, type sizes and line patterns
#'
#' The constants every figure of the package shares, as a plain list.
#'
#' @param palette Which set of colours to use. See [exonly_pal()].
#' @return A list with the colours (`ACC` exon, `ACCL` its tint, `INT` intron, `READ` what the assay measured,
#'   `READL` its lighter form, `INK` lines and `TXT` text, both black), the type sizes in points, the two dash
#'   patterns, and `palette`, the name of the set.
#' @section Type sizes, one per role:
#' \describe{
#'   \item{`FS_PANEL` 8 pt}{panel letters, in bold}
#'   \item{`FS_TITLE` 7 pt}{panel titles and row labels}
#'   \item{`FS_TEXT` 6.5 pt}{everything inside a panel}
#' }
#' `FS_HEAD` and `FS_ROW` are other names of `FS_TITLE`, `FS_LAB` and `FS_SMALL` of `FS_TEXT`, and `FS_RATIO` of
#' `FS_PANEL`.
#' @section Dash patterns:
#' Two values for `lty`: `REF` (`"22"`) for reference lines, and the finer `HAIR` (`"13"`) for drop lines.
#' @examples
#' st <- exonly_style()
#' st$ACC        # the exon colour
#' st$FS_TEXT    # 6.5 pt
#' exonly_style("okabe")$INT
#' @export
exonly_style <- function(palette = "v2") {
  p <- exonly_pal(palette)
  c(list(
    ## three meanings, two pale companions and black; nothing else carries colour
    ACC = p[["exon"]], ACCL = p[["tint"]], INT = p[["intron"]],
    READ = p[["assay"]], READL = p[["frag"]],
    INK = "#000000", TXT = "#000000",
    FS_PANEL = 8, FS_TITLE = 7, FS_TEXT = 6.5,
    ## other names of the three sizes above
    FS_HEAD = 7, FS_ROW = 7, FS_LAB = 6.5, FS_SMALL = 6.5, FS_RATIO = 8,
    REF = "22", HAIR = "13",
    palette = palette))
}

## `tint` goes with `exon` and `frag` with `assay`; a new palette needs the same five names.
.exonly_pals <- list(
  v2    = c(exon = "#E7574F", tint = "#FCEAE9", intron = "#2D96DE", assay = "#9755AA", frag = "#D8BFDF"),
  coral = c(exon = "#E76F51", tint = "#FCE9E3", intron = "#2A9D8F", assay = "#264653", frag = "#E9C46A"),
  npg   = c(exon = "#E64B35", tint = "#FDE6E1", intron = "#4DBBD5", assay = "#3C5488", frag = "#B3BDD6"),
  okabe = c(exon = "#D55E00", tint = "#FBE8DA", intron = "#0072B2", assay = "#009E73", frag = "#9EDCC6"))

#' The colour palettes
#'
#' Five colours, three of which carry meaning: `exon` is the exon and everything made of exons only, such as a
#' cDNA transgene; `intron` is the intron; `assay` is what the assay measured, such as cut sites and fragments.
#' `tint` is a pale form of `exon`, for a background, and `frag` a lighter companion of `assay`, for the body of
#' a fragment.
#'
#' @param palette `"v2"` (the default: red, blue and purple), `"npg"` (red, light blue and dark blue), `"coral"`
#'   (coral, green and dark blue) or `"okabe"` (safe for colour-blind readers). Partial matching is accepted.
#' @param n Return only the first `n` colours, in the order `exon`, `tint`, `intron`, `assay`, `frag`. `NULL`
#'   (the default) returns all five.
#' @return A named character vector of hex colours.
#' @details Every figure and report of the package takes its colours from here. For the three meanings alone,
#'   pick them by name as in the example: `n = 3` returns `exon`, `tint` and `intron`.
#' @examples
#' exonly_pal()
#' exonly_pal("okabe")
#' unname(exonly_pal()[c("exon", "intron", "assay")])   # the three meanings, for a discrete colour scale
#' @export
exonly_pal <- function(palette = c("v2", "npg", "coral", "okabe"), n = NULL) {
  palette <- match.arg(palette)
  p <- .exonly_pals[[palette]]
  if (is.null(n)) return(p)
  if (!is.numeric(n) || length(n) != 1L || n < 1 || n > length(p))
    stop("n must be a single number between 1 and ", length(p), call. = FALSE)
  p[seq_len(as.integer(n))]
}

#' A line width in points, as grid's lwd
#'
#' `p / 0.75`: a point is 1/72 inch and grid's lwd is 1/96 inch.
#'
#' @param p Width in points.
#' @param min_lwd Warn when `p` is below this many points. `NULL` (the default) checks nothing.
#' @return A numeric vector, grid's lwd.
#' @details Every line of a pen ([exonly_pen]) goes through this function, so its widths can be compared with
#'   the minimum a journal asks for. Set that minimum as `min_lwd` of [exonly_page()]; it warns and does not
#'   change the drawing.
#' @examples
#' exonly_lwd(0.5)   # 0.6667
#' exonly_lwd(c(0.25, 1.6))
#' @export
exonly_lwd <- function(p, min_lwd = NULL) {
  if (!is.null(min_lwd)) {
    bad <- is.finite(p) & p < min_lwd
    if (any(bad))
      warning(sprintf("line width %s pt is below the page's min_lwd of %s pt",
                      paste(unique(p[bad]), collapse = ", "), min_lwd), call. = FALSE)
  }
  p / 0.75
}

#' A line width in points, as ggplot2's linewidth
#'
#' `p / 0.75 / .pt`, where `.pt` is `72.27 / 25.4`. It gives a ggplot2 layer the same line as
#' [exonly_lwd()] gives a grid one.
#'
#' @param p Width in points.
#' @return A numeric vector, ggplot2's `linewidth`.
#' @examples
#' exonly_linewidth(0.4)
#' @export
exonly_linewidth <- function(p) p / 0.75 / (72.27 / 25.4)

#' A grid point symbol's size and stroke, as ggplot2's size and stroke
#'
#' In grid the `size` of a symbol is its diameter; ggplot2 adds the outline to it, as
#' `fontsize = size * .pt + stroke * .stroke / 2`. This returns the `size` and `stroke` that draw the same symbol
#' as `grid.points(pch = 21)` of the given diameter and outline.
#'
#' @param diameter Symbol diameter in mm.
#' @param lwd Outline width in points. It must be thinner than the symbol.
#' @return A named numeric vector, `size` and `stroke`.
#' @examples
#' exonly_point_size(1.15, 0.45)
#' @export
exonly_point_size <- function(diameter = 1.15, lwd = 0.45) {
  .pt <- 72.27 / 25.4; .stroke <- 96 / 25.4
  stroke <- exonly_lwd(lwd) / (.stroke / 2)
  size <- (diameter * .pt - stroke * .stroke / 2) / .pt
  if (size <= 0)
    stop("a diameter of ", diameter, " mm cannot carry a ", lwd,
         " pt outline: the outline alone is wider than the symbol", call. = FALSE)
  c(size = size, stroke = stroke)
}

## ---- the font -----------------------------------------------------------------------------------
## Neither ragg::agg_png() nor cairo_pdf() says when it replaces a missing font, and they replace it by different
## ones: the PNG can look right while every label of the PDF is about 22% wider than its place. So the family is
## checked before anything is drawn.

.exonly_font_cache <- new.env(parent = emptyenv())

## A family that cannot exist: match_fonts() answers it with the fallback face, which is how a missing family is
## recognised.
.EXONLY_ABSENT <- "ExonlyAbsentFamily7Q2X"

## The file a family resolves to, or NA. The attribute `exonly_error` marks an NA that means systemfonts failed,
## as it does when EnsDb.Mmusculus.v79 was loaded before its first use. That is not a missing font: the device
## still finds the family, and falling back would redraw every figure in another face.
.exonly_match_path <- function(f)
  tryCatch(systemfonts::match_fonts(f)$path[1],
           error = function(e) structure(NA_character_, exonly_error = conditionMessage(e)))

.exonly_asked_ok <- function(p) is.null(attr(p, "exonly_error", exact = TRUE))

.exonly_fallback_path <- function(refresh = FALSE) {
  if (refresh) rm(list = ls(.exonly_font_cache), envir = .exonly_font_cache)
  hit <- .exonly_font_cache$fallback
  if (!is.null(hit)) return(hit)
  p <- .exonly_match_path(.EXONLY_ABSENT)
  assign("fallback", p, envir = .exonly_font_cache)
  p
}

.exonly_norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))

## Is this family installed? TRUE, FALSE, or NA when systemfonts could not be asked. It is when the file found is
## named after it, or is not the fallback file; the first test is for a family that is itself the fallback, the
## second for one whose file has another name. system_fonts() would scan the whole font database for one name.
.exonly_font_present <- function(f, refresh = FALSE) {
  if (identical(tolower(f), "sans")) return(TRUE)   # a device generic, never absent
  p <- .exonly_match_path(f)
  if (!.exonly_asked_ok(p)) return(NA)
  if (is.na(p)) return(FALSE)
  base <- .exonly_norm(sub("\\.[^.]*$", "", basename(p)))
  if (startsWith(base, .exonly_norm(f))) return(TRUE)
  fb <- .exonly_fallback_path(refresh)
  if (!.exonly_asked_ok(fb)) return(NA)
  !is.na(fb) && !identical(p, fb)
}

#' Find the figure font, and say so when it is not the one asked for
#'
#' Goes through a list of families and returns the first one that is installed. It warns when that is not the
#' first of the list, because the output devices replace a missing font without a word.
#'
#' @param family Family names, most wanted first. In the default, Helvetica, Liberation Sans and Nimbus Sans
#'   have the letter widths of Arial, so a layout made for Arial still fits.
#' @param quiet Suppress the warnings.
#' @param refresh Look up the fallback face of this machine again instead of using the stored one.
#' @return A single family name, for `gpar(fontfamily = )`. `"sans"` counts as always installed, because the
#'   device resolves it, and is returned when no family of the list is. Where the systemfonts package is missing
#'   or fails, the family that could not be checked is returned with a warning.
#' @section How "installed" is decided:
#' `systemfonts::match_fonts()` must find a file that is named after the family, or one that differs from what it
#' finds for a family that cannot exist. A machine with Arial Black but without Arial can therefore pass as
#' having Arial.
#' @section What the devices do:
#' On macOS the text of the PDF has the same widths as that of the PNG. Elsewhere the PDF is written by
#' `cairo_pdf`, which can replace a missing font by one about 22% wider than Arial while the PNG looks right.
#' @section Why not ragg for the PDF:
#' ragg has no PDF device. [exonly_save()] says which device is used where.
#' @examples
#' exonly_font("sans")
#' @export
exonly_font <- function(family = c("Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "sans"),
                        quiet = FALSE, refresh = FALSE) {
  if (!is.character(family) || !length(family))
    stop("family must be a character vector of one or more family names", call. = FALSE)
  if (!requireNamespace("systemfonts", quietly = TRUE)) {
    if (!quiet)
      warning("systemfonts is not installed, so \"", family[1], "\" cannot be verified. ",
              "Neither ragg::agg_png nor cairo_pdf reports a substitution: if the family is ",
              "absent the PNG will look right and every label in the PDF will be about 22% ",
              "wider than the layout was drawn for.", call. = FALSE)
    return(family[1])
  }
  present <- vapply(family, .exonly_font_present, logical(1), refresh = refresh)
  ## An NA before the first installed family means that the family wanted was not checked. It is kept: walking on
  ## to "sans", which is always TRUE, would call an installed font missing and redraw the figure in another face.
  first_true <- if (any(present, na.rm = TRUE)) which(present)[1] else length(present) + 1L
  unknown <- which(is.na(present[seq_len(first_true - 1L)]))
  if (length(unknown)) {
    family <- family[unknown[1]]
    if (!quiet)
      warning("could not ask systemfonts whether \"", family[1], "\" is installed, so the font ",
              "was NOT verified; drawing in \"", family[1], "\" anyway. One package does this, ",
              "and it is EnsDb.Mmusculus.v79: loading its namespace breaks systemfonts' native ",
              "matcher for the rest of the session (\"vector memory limit of 128.0 Gb reached\"), ",
              "while every other package of this stack -- ensembldb, Rsamtools, GenomicRanges, ",
              "GenomicFeatures, AnnotationFilter, rtracklayer, data.table -- leaves it working. ",
              "Measured one package per process. Call systemfonts::match_fonts(\"sans\") once, or ",
              "load exonly, BEFORE the annotation package, and the check runs. The drawing itself ",
              "is unaffected: the device resolves the family on its own.",
              call. = FALSE)
    return(family[1])
  }
  hit <- which(present)
  if (!length(hit)) {
    if (!quiet)
      warning("none of ", paste0("\"", family, "\"", collapse = ", "), " is installed; ",
              "falling back to \"sans\". cairo_pdf will substitute Bitstream Vera Sans, which is ",
              "wider than Arial, and will not say so.",
              call. = FALSE)
    return("sans")
  }
  i <- unname(hit[1])
  if (i > 1L && !quiet) {
    got <- family[i]
    p <- .exonly_match_path(family[1])
    path <- if (is.na(p)) NA_character_ else basename(p)
    warning(sprintf(paste("the figure font \"%s\" is not installed; using \"%s\" instead.",
                          "systemfonts resolves \"%s\" to %s. The mm-exact layout of these",
                          "figures was measured against Arial's metrics; Helvetica and the",
                          "Liberation/Nimbus clones share them, anything else does not, and",
                          "neither ragg::agg_png nor cairo_pdf reports a substitution."),
                    family[1], got, family[1], if (is.na(path)) "nothing" else path),
            call. = FALSE)
  }
  family[i]
}
