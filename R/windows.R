## =================================================================================================
## windows.R: the counts the knockout screen is run on, one window per coding exon.
##
##   A window is a coding exon with `flank` bp on either side, its ends moved outward to a grid of `grid` bp.
##     An exon alone often holds too few cut sites, and a deletion takes some of the DNA around it.
##   The rest of the gene is the gene from its first window to its last, without its windows. A window is
##     compared with it in the same sample, so that depth cancels.
##   The background of a window is what ordinary DNA yields near it, per bp: the median of the bins of
##     `background_bin` bp within `near` bp. It separates missing DNA from a closed peak (screen-knockout.R).
##   The track is the cut sites of the whole genome in bins of `track` bp. The background is read off it here,
##     and the bins around a window by the screen.
## The background and the track reach outside the genes, so each file is read once from end to end.
##
## A cut site is each end of a fragment, start + 1 and end, as in count.R. A window holds the cut sites at
## positions lo + 1 to hi, both multiples of `grid`, so that windows, the rest of the gene and bins are sums
## over one grid and cannot disagree at an edge.
##
## To count without a vector as long as the genome, the ends of all windows of a contig are sorted once and
## each chunk is tabulated between them. The running sum is the number of cut sites up to each end, and a
## window is the difference of two of them. So is the union of the windows of a gene, which may overlap.
## =================================================================================================

## ---- the windows, their ends, the merged intervals of each gene ------------------------------------
.exonly_window_plan <- function(features, flank, grid) {
  if (!is.data.frame(features))
    stop("features must be the data.table exonly_features() returns; got ", class(features)[1L], ".", call. = FALSE)
  need <- c("gene", "seqn", "id", "cls", "start", "end")
  if (!all(need %in% names(features)))
    stop("features needs the columns ", paste(need, collapse = ", "), ". Build it with exonly_features().", call. = FALSE)
  ft <- data.table::as.data.table(features)
  ex <- ft[ft$cls == "exon", c("gene", "id", "seqn", "start", "end"), with = FALSE]
  if (!nrow(ex)) stop("features has no exon rows, so there is no window to count.", call. = FALSE)
  ## the number of the transcript's exon, where the feature table carries it (exonly_features() does)
  num <- if ("exon_number" %in% names(ft)) suppressWarnings(as.integer(ft$exon_number[ft$cls == "exon"])) else NA_integer_
  ex <- data.table::data.table(gene = as.character(ex$gene), id = as.character(ex$id), exon_number = num,
                               seqn = as.character(ex$seqn), start = as.integer(ex$start), end = as.integer(ex$end))
  if (anyNA(ex$start) || anyNA(ex$end) || any(ex$end < ex$start))
    stop("an exon of features has a missing coordinate or ends before it starts.", call. = FALSE)
  ## the window in grid cells, counted from 0: cell k holds positions k * grid + 1 to (k + 1) * grid
  data.table::set(ex, j = "a", value = pmax(0L, (ex$start - 1L - flank) %/% grid))
  data.table::set(ex, j = "b", value = (ex$end - 1L + flank) %/% grid)
  ex
}

## the union of each gene's windows, as intervals of grid cells that do not overlap
.exonly_window_union <- function(w) {
  o <- order(w$seqn, w$gene, w$a, w$b)
  d <- w[o, c("seqn", "gene", "a", "b"), with = FALSE]
  key <- paste(d$seqn, d$gene, sep = "\r")
  first <- !duplicated(key)
  ## a window starts a new interval when it begins beyond everything of its gene before it
  mx <- stats::ave(d$b, key, FUN = cummax)
  prev <- c(-1L, mx[-length(mx)])
  new <- first | d$a > prev
  grp <- cumsum(new)
  data.table::data.table(seqn = d$seqn[new], gene = d$gene[new], a = d$a[new],
                         b = as.integer(tapply(d$b, grp, max)))
}

## ---- the pass ----------------------------------------------------------------------------------------
## One library, read once. `map` is a named vector, feature name -> name in the file. Returns for each contig:
##   cum    the cut sites between consecutive ends of `breaks` (one more than the ends)
##   track  the cut sites per `track` bp, as far as the last cut site reaches
##   last   the position of the last cut site
.exonly_window_scan <- function(fragments, map, breaks, track, yield = 1000000L, verbose = FALSE) {
  inv <- stats::setNames(names(map), unname(map))
  keep <- fragments$barcodes
  if (!is.null(keep)) keep <- unclass(keep)
  sel <- if (is.null(keep)) c(V1 = "character", V2 = "integer", V3 = "integer")
         else c(V1 = "character", V2 = "integer", V3 = "integer", V4 = "character")
  nm <- names(map)
  cum <- stats::setNames(lapply(nm, function(k) numeric(length(breaks[[k]]) + 1L)), nm)
  trk <- stats::setNames(lapply(nm, function(k) integer(0)), nm)
  last <- stats::setNames(integer(length(nm)), nm)
  n_lines <- 0; n_kept <- 0; n_sites <- 0; n_mal <- 0; checked <- FALSE
  tf <- Rsamtools::TabixFile(fragments$path, index = fragments$index, yieldSize = as.integer(yield))
  open(tf)
  on.exit(close(tf), add = TRUE)
  t0 <- proc.time()[["elapsed"]]; n_chunk <- 0L
  repeat {
    x <- Rsamtools::scanTabix(tf)[[1L]]
    if (!length(x)) break
    n_lines <- n_lines + length(x); n_chunk <- n_chunk + 1L
    if (!checked) {
      checked <- TRUE
      nf5 <- length(data.table::tstrsplit(x[[1L]], "\t", fixed = TRUE))
      if (nf5 < length(sel))
        stop("a line of\n  ", fragments$path, "\nhas ", nf5, " tab-separated field(s), not the 5 of a 10x ",
             "fragments file (chrom, start, end, barcode, count). It begins \"", substr(x[[1L]], 1L, 50L), "\".",
             call. = FALSE)
    }
    y <- data.table::fread(text = x, sep = "\t", header = FALSE, select = sel, quote = "", strip.white = FALSE,
                           na.strings = NULL, showProgress = FALSE, nThread = 1L)
    ## fread() only warns at a line with too few fields and leaves out the rest
    if (nrow(y) != length(x))
      stop("a line of\n  ", fragments$path, "\ndoes not have the fields of the others: \"", substr(x[[nrow(y) + 1L]], 1L, 60L), "\".", call. = FALSE)
    rm(x)
    ## the file is sorted, so a chunk is one contig or a few runs of them
    r <- rle(y[[1L]]); e1 <- cumsum(r$lengths); s1 <- e1 - r$lengths + 1L
    for (i in which(r$values %chin% names(inv))) {
      k <- inv[[r$values[i]]]; idx <- s1[i]:e1[i]
      if (!is.null(keep)) idx <- idx[y[[4L]][idx] %chin% keep]
      if (!length(idx)) next
      n_kept <- n_kept + length(idx)
      pos <- c(y[[2L]][idx] + 1L, y[[3L]][idx])
      if (anyNA(pos)) { bad <- is.na(pos); n_mal <- n_mal + sum(bad); pos <- pos[!bad] }
      if (!length(pos)) next
      n_sites <- n_sites + length(pos)
      mx <- max(pos); if (mx > last[[k]]) last[[k]] <- mx
      ## the track: only the stretch of it this chunk reaches is touched
      b <- (pos - 1L) %/% track + 1L; lo <- min(b); hi <- max(b)
      v <- trk[[k]]
      if (hi > length(v)) v <- c(v, integer(max(hi, 2L * length(v)) - length(v)))
      v[lo:hi] <- v[lo:hi] + tabulate(b - lo + 1L, hi - lo + 1L)
      trk[[k]] <- v
      ## the windows: between which two ends each cut site lies
      br <- breaks[[k]]
      if (length(br))
        cum[[k]] <- cum[[k]] + tabulate(findInterval(pos, br, left.open = TRUE) + 1L, length(br) + 1L)
    }
    if (verbose && n_chunk %% 20L == 0L)
      message(sprintf("  %s: %s lines  (%.0f s)", fragments$name, .exonly_num(n_lines),
                      proc.time()[["elapsed"]] - t0))
  }
  for (k in nm) trk[[k]] <- trk[[k]][seq_len(if (last[[k]] > 0L) (last[[k]] - 1L) %/% track + 1L else 0L)]
  if (n_mal > 0)
    warning("exonly_windows(", fragments$name, "): ", .exonly_num(n_mal), " fragment coordinate(s) of\n  ",
            fragments$path, "\ndid not parse as integers and were dropped, so that many cut sites are missing ",
            "from the counts. Fix the file.", call. = FALSE)
  list(cum = cum, track = trk, last = last,
       stats = c(lines = n_lines, kept_frags = n_kept, sites = n_sites, malformed = n_mal,
                 seconds = proc.time()[["elapsed"]] - t0))
}

## several libraries of one sample are one sample: their cut sites are added
.exonly_window_side <- function(handles, features_seqn, breaks, track, missing_contigs, verbose, what) {
  out <- NULL; meta <- list()
  for (h in handles) {
    map <- .exonly_contig_map(h$contigs, features_seqn)
    bad <- names(map)[is.na(map)]
    if (length(bad) && identical(missing_contigs, "error"))
      stop(length(bad), " contig(s) of the feature table are not in the tabix index of\n  ", h$path, "\nmissing: ",
           paste(utils::head(bad, 8L), collapse = ", "), "\nthe index has: ", paste(utils::head(h$contigs, 8L), collapse = ", "),
           "\nRestrict the table with exonly_features(chroms = ), or pass missing_contigs = \"drop\" to leave the ",
           "windows on those contigs out.", call. = FALSE)
    if (length(bad) && length(bad) < length(map))
      warning("exonly_windows(): ", length(bad), " contig(s) of the feature table are not in the index of\n  ", h$path, "\nand the ",
              "windows on them are left out: ", paste(utils::head(bad, 8L), collapse = ", "), ".", call. = FALSE)
    map <- map[!is.na(map)]
    if (!length(map))
      stop("no contig of the feature table is in the tabix index of\n  ", h$path, "\nA \"chr\" prefix on one side and ",
           "not the other is the usual cause.", call. = FALSE)
    r <- .exonly_window_scan(h, map, breaks, track, verbose = verbose)
    if (!r$stats[["sites"]])
      stop("no cut site was counted in the ", what, " file\n  ", h$path, "\nThe barcodes of the handle match no ",
           "fragment, or the file holds none on these contigs.", call. = FALSE)
    meta[[length(meta) + 1L]] <- .exonly_count_meta(h, r$stats[["sites"]], r$stats)
    if (is.null(out)) { out <- r; next }
    for (k in union(names(out$cum), names(r$cum))) {
      if (is.null(r$cum[[k]])) next
      if (is.null(out$cum[[k]])) { out$cum[[k]] <- r$cum[[k]]; out$track[[k]] <- r$track[[k]]; out$last[[k]] <- r$last[[k]]; next }
      out$cum[[k]] <- out$cum[[k]] + r$cum[[k]]
      a <- out$track[[k]]; b <- r$track[[k]]; n <- max(length(a), length(b))
      a <- c(a, integer(n - length(a))); b <- c(b, integer(n - length(b)))
      out$track[[k]] <- a + b
      out$last[[k]] <- max(out$last[[k]], r$last[[k]])
    }
  }
  out$meta <- meta
  out
}

## bins of `width` bp from a track of `track` bp, `n` of them from the start of the contig
.exonly_track_bins <- function(v, track, width, n) {
  per <- width %/% track
  if (n < 1L) return(numeric(0))
  need <- n * per
  if (length(v) < need) v <- c(v, integer(need - length(v)))
  colSums(matrix(v[seq_len(need)], nrow = per))
}

#' Cut sites in a window around every coding exon, for the knockout screen
#'
#' Reads the two fragment files once each and returns one row per coding exon: the cut sites in a window
#' around it and in the rest of its gene, in each sample, and what ordinary DNA yields near it.
#' [exonly_screen_knockout()] is run on the result.
#'
#' @param control,test An [exonly_fragments()] handle, or a list of handles for a sample that is
#'   several libraries; their cut sites are added. A handle's barcodes are honoured.
#' @param features The feature table from [exonly_features()]. Only its exon rows are used.
#' @param flank Base pairs added to an exon on either side to make its window.
#' @param grid The grid the windows are laid on, in bp: a window's ends are moved outward to it. `track` must
#'   be a multiple of it, and `background_bin` and the screen's `bin` multiples of `track`.
#' @param near How far on either side of a window its background is taken from, in bp. The screen looks as far
#'   beside a gene whose rest holds too few cut sites.
#' @param background_bin The width of the bins whose median is the background, in bp.
#' @param track The width of the bins the genome-wide track is kept at, in bp.
#' @param missing_contigs What to do about a contig the feature table has and a tabix index does not:
#'   `"error"` (default) or `"drop"`, which leaves the windows on it out.
#' @param verbose Report progress through [message()].
#' @return A `data.table` with one row per window, in the order of `features`: `gene`, `id` (the exon, as
#'   the feature table names it), `exon_number` (the number of the transcript's exon it is, where the
#'   feature table gives one; see [exonly_features()]),
#'   `seqn`, `start`, `end` (the exon), `win_start`, `win_end`, `bp` (the window), `ctrl`, `tg` (cut sites
#'   in the window), `rest_ctrl`, `rest_tg` (in the rest of the gene), `bg_ctrl`, `bg_tg` (the background,
#'   in cut sites per bp). It carries the track and the settings as attributes; a table written to a file
#'   and read back has lost them, so keep the object ([saveRDS()]) when the screen is run later.
#' @details Only contigs on which both samples have a cut site are kept, and a window that begins beyond
#'   the last cut site of its contig is dropped.
#'
#'   The pass reads the whole file, because the background and the track reach outside the genes. It takes a
#'   few minutes for a library of a few gigabytes.
#' @seealso [exonly_screen_knockout()], [exonly_fragments()], [exonly_features()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' w <- exonly_windows(exonly_fragments(ex$control), exonly_fragments(ex$knockout), ft)
#' w[w$gene == ex$deleted, c("gene", "id", "ctrl", "tg", "rest_ctrl", "rest_tg")]
#' @export
exonly_windows <- function(control, test, features,
                           flank = .exonly_default("knockout", "flank"),
                           grid = .exonly_default("knockout", "grid"),
                           near = .exonly_default("knockout", "near"),
                           background_bin = .exonly_default("knockout", "background_bin"),
                           track = .exonly_default("knockout", "track_bin"),
                           missing_contigs = c("error", "drop"), verbose = FALSE) {
  missing_contigs <- match.arg(missing_contigs)
  one <- function(v, what) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 1 || v != round(v))
      stop(what, " must be one whole number of base pairs, at least 1.", call. = FALSE)
    as.integer(v)
  }
  if (!is.numeric(flank) || length(flank) != 1L || is.na(flank) || flank < 0 || flank != round(flank))
    stop("flank must be one whole number of base pairs, 0 or more.", call. = FALSE)
  flank <- as.integer(flank); grid <- one(grid, "grid"); near <- one(near, "near")
  background_bin <- one(background_bin, "background_bin"); track <- one(track, "track")
  if (track %% grid || background_bin %% track)
    stop("track (", track, ") must be a multiple of grid (", grid, "), and background_bin (", background_bin,
         ") a multiple of track: the windows, the track and the background are sums over one grid.", call. = FALSE)
  as_list <- function(x, what) {
    if (inherits(x, "exonly_fragments")) x <- list(x)
    if (!is.list(x) || !length(x) || !all(vapply(x, inherits, TRUE, "exonly_fragments")))
      stop(what, " must be an exonly_fragments() handle, or a list of them for a sample of several libraries.", call. = FALSE)
    x
  }
  control <- as_list(control, "control"); test <- as_list(test, "test")
  for (h in c(control[-1L], test)) .exonly_same_reference(control[[1L]], h, caller = "exonly_windows()")

  w <- .exonly_window_plan(features, flank, grid)
  seqn <- unique(w$seqn)
  breaks <- lapply(stats::setNames(seqn, seqn), function(k) {
    i <- w$seqn == k
    sort(unique(c(w$a[i] * grid, (w$b[i] + 1L) * grid)))
  })
  C <- .exonly_window_side(control, seqn, breaks, track, missing_contigs, verbose, "control")
  K <- .exonly_window_side(test, seqn, breaks, track, missing_contigs, verbose, "test")
  ## a contig that a file does not have was not read, so it has no entry
  seen <- function(S, k) k %in% names(S$last) && S$last[[k]] > 0L
  both <- seqn[vapply(seqn, function(k) seen(C, k) && seen(K, k), TRUE)]
  if (!length(both))
    stop("the two samples have no contig of the feature table in common with a cut site on it.", call. = FALSE)
  lost <- setdiff(seqn, both)

  per <- background_bin %/% grid; h <- near %/% background_bin
  U <- .exonly_window_union(w)
  parts <- lapply(both, function(k) {
    x <- w[w$seqn == k]; br <- breaks[[k]]
    nc <- (C$last[[k]] - 1L) %/% grid + 1L; nk <- (K$last[[k]] - 1L) %/% grid + 1L; n <- max(nc, nk)
    x <- x[x$a <= n - 1L]                               # a window beyond the last cut site holds nothing to test
    if (!nrow(x)) return(NULL)
    b <- pmin(x$b, n - 1L)
    cc <- cumsum(C$cum[[k]]); kk <- cumsum(K$cum[[k]])  # cut sites at or below each end
    lo <- match(x$a * grid, br); hi <- match((x$b + 1L) * grid, br)
    u <- U[U$seqn == k & U$gene %chin% x$gene]
    ul <- match(u$a * grid, br); uh <- match((u$b + 1L) * grid, br)
    uc <- tapply(cc[uh] - cc[ul], u$gene, sum); uk <- tapply(kk[uh] - kk[ul], u$gene, sum)
    ## the gene from its first window to its last, as the windows that are kept give it
    gs <- tapply(x$a, x$gene, min); ge <- tapply(x$b, x$gene, max)
    sl <- match(as.integer(gs) * grid, br); sh <- match((as.integer(ge) + 1L) * grid, br)
    rest_c <- stats::setNames(cc[sh] - cc[sl], names(gs)) - uc[names(gs)]
    rest_k <- stats::setNames(kk[sh] - kk[sl], names(gs)) - uk[names(gs)]
    ## the background: the median bin within `near` of the window's middle, per bp
    m <- n %/% per
    c5 <- .exonly_track_bins(C$track[[k]], track, background_bin, m)
    k5 <- .exonly_track_bins(K$track[[k]], track, background_bin, m)
    mid <- pmin(m, pmax(1L, ((x$a + b) %/% 2L) %/% per + 1L)); l5 <- pmax(1L, mid - h); h5 <- pmin(m, mid + h)
    med <- function(v) if (m < 1L) rep(NA_real_, nrow(x)) else
      vapply(seq_len(nrow(x)), function(j) stats::median(v[l5[j]:h5[j]]), 0) / background_bin
    data.table::data.table(
      gene = x$gene, id = x$id, exon_number = x$exon_number, seqn = x$seqn, start = x$start, end = x$end,
      win_start = x$a * grid + 1L, win_end = (b + 1L) * grid, bp = (b - x$a + 1L) * grid,
      ctrl = cc[hi] - cc[lo], tg = kk[hi] - kk[lo],
      rest_ctrl = as.numeric(rest_c[x$gene]), rest_tg = as.numeric(rest_k[x$gene]),
      bg_ctrl = med(c5), bg_tg = med(k5))
  })
  out <- data.table::rbindlist(parts)
  ## the order of the feature table
  key <- paste(out$gene, out$id, out$seqn, sep = "\r")
  out <- out[order(match(key, paste(w$gene, w$id, w$seqn, sep = "\r")))]
  if (length(lost))
    message("exonly_windows(): ", length(lost), " contig(s) of the feature table hold no cut site in one of the two ",
            "samples and are left out: ", paste(utils::head(lost, 8L), collapse = ", "),
            if (length(lost) > 8L) ", ..." else "", ".")
  cells <- function(S) vapply(both, function(k) (S$last[[k]] - 1L) %/% grid + 1L, 0L)
  data.table::setattr(out, "exonly_windows", list(
    flank = flank, grid = grid, near = near, background_bin = background_bin, track = track,
    contigs = both, dropped_contigs = lost, cells_ctrl = cells(C), cells_tg = cells(K),
    control = C$meta, test = K$meta, annotation = attr(features, "exonly", exact = TRUE),
    windows = nrow(out), genes = data.table::uniqueN(out$gene)))
  data.table::setattr(out, "exonly_track", list(bin = track, control = C$track[both], test = K$track[both]))
  out[]
}

## the windows table with what the screen needs of its attributes, or the reason it cannot be used
.exonly_check_windows <- function(windows) {
  if (!is.data.frame(windows))
    stop("windows must be what exonly_windows() returned; got ", class(windows)[1L], ".", call. = FALSE)
  need <- c("gene", "id", "seqn", "start", "end", "bp", "ctrl", "tg", "rest_ctrl", "rest_tg", "bg_ctrl", "bg_tg")
  miss <- setdiff(need, names(windows))
  if (length(miss))
    stop("windows lacks ", paste(miss, collapse = ", "), ": it is not what exonly_windows() returned.", call. = FALSE)
  meta <- attr(windows, "exonly_windows", exact = TRUE); trk <- attr(windows, "exonly_track", exact = TRUE)
  if (is.null(meta) || is.null(trk))
    stop("windows has lost the track that exonly_windows() attached to it, and step 2 of the knockout screen ",
         "reads the bins around a window off that track. A table written as CSV and read back does not carry ",
         "it; keep the object itself, with saveRDS() and readRDS().", call. = FALSE)
  list(w = data.table::as.data.table(windows), meta = meta, track = trk)
}
