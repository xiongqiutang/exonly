## =================================================================================================
## screen-knockout.R: the blind two-step knockout screen.
##
## The unit is a window around a coding exon (windows.R) and not a gene: a deletion of one or a few exons
## moves the odds ratio of the whole gene little, while the window around a lost exon loses nearly all its
## cut sites.
##   Step 1  The window has lost more than half of its cut sites. Its odds ratio is (window / rest of the
##           gene) in the test sample over the same in the control; .exonly_ko_reference() says what replaces
##           the rest of the gene where that holds too few cut sites. The upper limit of the exact interval,
##           its tail divided by the number of windows tested, must be below `half`, and the gene must be
##           among the `top` when each gene is ranked by its window with the lowest limit. The limit is used
##           and not the odds ratio because a window with a few cut sites in the control and none in the test
##           sample has an odds ratio near zero and says nothing.
##   Step 2  The cut sites fell because DNA is missing and not because a peak closed. A closed peak still
##           yields what ordinary DNA yields, and falls only over its own width. So, either of two signs:
##             empty  the window holds significantly less than `half` of what the background would give;
##             long   depleted bins, one after the other around the window, run on for `long` bp or more.
## Both steps: KNOCKOUT. Step 1 only: candidate. Otherwise: not detected.
## =================================================================================================

## The stretch around one window: bins of `bin` bp with at least `min_cuts` control cut sites and less than
## `half` of them left, the depth taken from the two backgrounds. It runs outward from the lowest such bin in
## the window for as long as the bins qualify. Returns the stretch and every bin looked at.
.exonly_ko_stretch <- function(ctrl, test, tb, start, end, flank, grid, n_cells, bg_ctrl, bg_tg,
                               bin, min_cuts, half, reach) {
  none <- list(from = NA_integer_, to = NA_integer_, bp = 0L, ctrl = NA_real_, tg = NA_real_, bins = NULL)
  d <- bg_tg / bg_ctrl
  if (!is.finite(d) || d <= 0 || bg_ctrl <= 0) return(none)
  per <- bin %/% tb
  ws <- start - flank; we <- end + flank
  st <- seq((ws - reach) %/% bin * bin, (we + reach) %/% bin * bin, by = bin)
  st <- st[st > 0 & (st + bin) %/% grid < n_cells]
  if (!length(st)) return(none)
  cnt <- function(v) {
    i <- st %/% tb; need <- max(i) + per
    if (length(v) < need) v <- c(v, integer(need - length(v)))
    vapply(i, function(s) sum(v[(s + 1L):(s + per)]), 0)
  }
  cc <- cnt(ctrl); kk <- cnt(test)
  r <- (kk + 0.5) / (cc + 0.5) / d
  low <- cc >= min_cuts & r < half
  inw <- which(st + bin > ws & st < we)
  bins <- data.table::data.table(bin_start = as.integer(st), ctrl = cc, tg = kk, ratio = r,
                                 judged = cc >= min_cuts, low = low, in_stretch = FALSE)
  if (!length(inw) || !any(low[inw])) { none$bins <- bins; return(none) }
  cand <- inw[low[inw]]
  seed <- cand[which.min(r[cand])]
  a <- seed; while (a > 1L && low[a - 1L]) a <- a - 1L
  b <- seed; while (b < length(st) && low[b + 1L]) b <- b + 1L
  data.table::set(bins, i = a:b, j = "in_stretch", value = TRUE)
  list(from = as.integer(st[a]), to = as.integer(st[b] + bin), bp = as.integer((b - a + 1L) * bin),
       ctrl = sum(cc[a:b]), tg = sum(kk[a:b]), bins = bins)
}

## The bins of `width` bp next to a gene on either side, `near %/% width` of them and none reaching into the
## gene, as numbers counted from the start of the contig: l0 + 1 to l1 before it and r0 + 1 to r1 after it.
## `from` and `to` are the gene's first and last position, `n` the number of bins the contig has.
.exonly_ko_sides <- function(from, to, width, near, n) {
  a <- (from - 1L) %/% width; z <- (to + width - 1L) %/% width; h <- near %/% width
  list(l0 = pmin(n, pmax(0L, a - h)), l1 = pmin(n, a), r0 = pmin(n, z), r1 = pmin(n, z + h))
}

## What a window is compared with: the rest of its gene, where that holds `min_rest` cut sites in both
## samples; otherwise the DNA within `near` of the gene on either side, where that does; otherwise nothing
## (NA), and the gene is not tested. With nearby DNA the background of step 2 is taken there too: around the
## window it would lie inside the deletion when the whole gene is gone, and no window is empty against
## nothing. The nearby cut sites are a sum and not a median, so that the reference is a count in either case.
.exonly_ko_reference <- function(w, trk, wm, min_rest) {
  out <- list(reference = rep("gene", nrow(w)), ctrl = as.numeric(w$rest_ctrl), tg = as.numeric(w$rest_tg),
              bg_ctrl = w$bg_ctrl, bg_tg = w$bg_tg)
  low <- which(w$rest_ctrl < min_rest | w$rest_tg < min_rest)
  if (!length(low)) return(out)
  key <- w$gene[low]; g <- unique(key); k <- w$seqn[low][match(g, key)]
  from <- as.integer(tapply(w$win_start[low], key, min)[g]); to <- as.integer(tapply(w$win_end[low], key, max)[g])
  v <- matrix(NA_real_, length(g), 4L); per <- wm$background_bin
  for (s in unique(k)) {
    j <- which(k == s); last <- max(wm$cells_ctrl[[s]], wm$cells_tg[[s]]) * wm$grid
    n <- (last + trk$bin - 1L) %/% trk$bin; q <- .exonly_ko_sides(from[j], to[j], trk$bin, wm$near, n)
    m <- last %/% per; q5 <- .exonly_ko_sides(from[j], to[j], per, wm$near, m)
    for (d in 1:2) {
      x <- if (d == 1L) trk$control[[s]] else trk$test[[s]]
      cs <- c(0, cumsum(.exonly_track_bins(x, trk$bin, trk$bin, n))); b5 <- .exonly_track_bins(x, trk$bin, per, m)
      v[j, d] <- cs[q$l1 + 1L] - cs[q$l0 + 1L] + cs[q$r1 + 1L] - cs[q$r0 + 1L]
      v[j, d + 2L] <- vapply(seq_along(j), function(i)
        stats::median(b5[c(q5$l0[i] + seq_len(q5$l1[i] - q5$l0[i]), q5$r0[i] + seq_len(q5$r1[i] - q5$r0[i]))]), 0) / per
    }
  }
  i <- match(key, g)
  out$reference[low] <- ifelse(v[i, 1L] >= min_rest & v[i, 2L] >= min_rest, "nearby", NA_character_)
  out$ctrl[low] <- v[i, 1L]; out$tg[low] <- v[i, 2L]; out$bg_ctrl[low] <- v[i, 3L]; out$bg_tg[low] <- v[i, 4L]
  out
}

#' The blind two-step knockout screen
#'
#' Step 1 asks of every window around a coding exon whether it has lost more than half of its cut
#' sites, relative to the rest of its gene (or, where nothing is left of the gene, to the DNA beside it)
#' and to the control, and passes on the genes whose loss is the most certain. Step 2 asks of each whether
#' DNA is missing. Nothing in either step is told which gene was knocked out.
#'
#' @param windows What [exonly_windows()] returned.
#' @param top How many genes step 1 may pass on.
#' @param half The share of a window's cut sites below which it counts as lost: 0.5, more than half of
#'   the cells. It is used in both steps.
#' @param conf The level of the intervals. In step 1 it is corrected for the number of windows tested.
#' @param min_rest The cut sites the rest of a gene must hold in each sample to be what its windows are
#'   compared with. A gene that holds fewer is compared with the DNA beside it, which must hold as many;
#'   see Details.
#' @param long How long the stretch of depleted bins must be for step 2 to take it as missing DNA, in bp.
#' @param bin,min_cuts,reach The stretch: the width of its bins in bp, the control cut sites a bin needs
#'   to be judged, and how far on either side of the window it is followed, in bp.
#' @param skip Contigs left out, with or without a `chr` prefix. A gene on the Y chromosome looks deleted
#'   when the control is male and the test sample female, and the mitochondrion has no introns.
#' @param gene A gene to report whatever its rank, or `NULL`. It is examined like a candidate but is
#'   called only if it passes step 1 like every other gene.
#' @param truth The gene known to be knocked out, if there is one. **No step reads it**: it is recorded,
#'   and [exonly_screen_figures()] colours it.
#' @return An object of class `exonly_screen`: a named list of `data.table`s, with `$result` (the answer:
#'   the `top` genes in the order of the ranking, and `gene`), `$windows` (every window tested, with its
#'   odds ratio, upper limit and adjusted P), `$bins` (the bins of the stretch around the windows
#'   examined in step 2) and `$background` (the bins their background is the median of). A window is
#'   identified by `gene` and `id`, the exon as the feature table names it; `exon_number` is the number
#'   of the transcript's exon it is (see Details).
#'   [exonly_write()] writes them, [exonly_screen_figures()] draws them and [exonly_screen_report()] puts
#'   the result on a page.
#' @details **What a window is compared with.** The rest of its gene: the gene from its first window to its
#'   last, without its windows. When the whole gene is deleted there is no rest of it, and a gene with short
#'   introns may never have had enough. So where the rest of a gene holds fewer than `min_rest` cut sites in
#'   one of the two samples, its windows are compared with the DNA on either side of the gene instead: the
#'   cut sites within `near` bp ([exonly_windows()], 25,000 by default) before its first window and after its
#'   last. Step 2 then takes the background from the same DNA. A gene is tested when one of the two holds
#'   `min_rest` in both samples. `reference` says which it was, `"gene"` or `"nearby"`, and `ref_ctrl` and
#'   `ref_tg` are its cut sites; `rest_ctrl` and `rest_tg` are always those of the rest of the gene.
#'
#'   **The numbers of a window.** `odds_ratio` is computed with 0.5 added to each of the four
#'   counts. `upper` is the upper limit of its exact (Clopper-Pearson) interval at level `conf`, the tail
#'   divided by the number of windows tested; `p_adj` says the same thing as a P value: the probability
#'   of so few cut sites if the odds ratio were `half`, times the number of windows, at most 1.
#'   `upper < half` exactly when `p_adj` is below the tail, `(1 - conf) / 2`. Both are exact for the two cut-site
#'   counts of the window and take the ratio of the reference counts, `ref_tg / ref_ctrl`, as known. With a
#'   reference near the minimum of 100 cut sites they are therefore somewhat too confident.
#'
#'   **The verdict**, one per row of `$result`:
#'   * `"KNOCKOUT"`: step 1 passed, and the window is empty or the stretch is long.
#'   * `"candidate"`: step 1 passed and neither sign of step 2 is there: the cut sites of the window
#'     fell, and a loss of DNA is not confirmed. A peak that closed looks like this.
#'   * `"not detected"`: step 1 not passed.
#'
#'   A window can be found empty only where the background would give it about 7.4 cut sites or more (with the
#'   default `half` and `conf`). In a shallow sample a true deletion can therefore stay a `"candidate"`.
#'
#'   **The columns of `$result`.** Positions are in bp, counted from 1 and inclusive.
#'   * `rank`, `gene`, `id`, `exon_number`: the gene's place in step 1 and its window with the lowest upper
#'     limit; `seqn`, `start`, `end`: the exon; `win_start`, `win_end`, `bp`: the window and its length.
#'   * `ctrl`, `tg`: the cut sites of the window in the control and in the test sample. `rest_ctrl`, `rest_tg`,
#'     `reference`, `ref_ctrl`, `ref_tg`, `odds_ratio`, `upper` and `p_adj` are described above.
#'   * `step1`: whether step 1 was passed.
#'   * `expected`: the cut sites the background would give the window in the test sample.
#'     `ctrl_vs_background`, `tg_vs_background`: the cut sites of the window over what the background of the
#'     same sample would give. `bg_lo`, `bg_hi`: the exact (Poisson) interval of `tg_vs_background` at level
#'     `conf`, not corrected for the number of windows. `empty`: whether `bg_hi` is below `half`. These are
#'     given for every row, whether or not step 1 was passed.
#'   * `stretch_from`, `stretch_to`: the stretch of depleted bins, from position `stretch_from + 1` to
#'     `stretch_to`; `stretch_bp`: its length, 0 without one; `stretch_ctrl`, `stretch_tg`: its cut sites;
#'     `long`: whether it is `long` bp or more. The stretch is the run of depleted bins that holds the
#'     lowest bin inside the window. It is looked for in the genes that passed step 1 and in `gene`; the others have `NA`, a length of 0 and `FALSE`.
#'   * `verdict`: as above.
#'
#'   In `$bins` and `$background` a bin begins at position `bin_start + 1`.
#'
#'   **What a window is called.** When printed, drawn or reported, a window is called by the number of
#'   the transcript's exon it lies in: `Gene (E4)` is the fourth exon of the transcript, whether or not
#'   the exons before it carry coding sequence. That number is `exon_number`, and it comes from the
#'   feature table ([exonly_features()]). `id` counts the coding exons only, so the same window may be
#'   `E2` there. If the feature table gives no exon number for some window that was tested, because it was
#'   built from blocks that do not say which are exons, every window is called by its `id` instead,
#'   and the report says so; the two are never mixed.
#'
#'   **What "not detected" assumes.** The deletion must take a coding exon or the DNA within `flank` of
#'   one, in more than half of the cells, in a window with enough cut sites in the control to show it.
#'   A point mutation, a frameshift, a deletion that leaves the coding exons alone and a conditional
#'   allele recombined in a minority of the cells are not seen. Nor, often, is a deletion of most of a gene
#'   that leaves a part of it with `min_rest` cut sites or more: the rest of the gene is then still what a
#'   window is compared with, and it has fallen too.
#'
#'   **What a call cannot exclude.** A region of open chromatin several kilobases long that closes as a
#'   whole gives a long stretch. And a gene that the control carries more copies of than the test sample
#'   reads as missing in the test sample.
#' @seealso [exonly_windows()], [exonly_write()], [exonly_screen_figures()], [exonly_screen_report()];
#'   [exonly_screen_transgene()] for the other side.
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' w <- exonly_windows(exonly_fragments(ex$control), exonly_fragments(ex$knockout), ft)
#' s <- exonly_screen_knockout(w)
#' s
#' s$result[1:3, c("rank", "gene", "id", "ctrl", "tg", "upper", "verdict")]
#' @export
exonly_screen_knockout <- function(windows,
                                   top = .exonly_default("knockout", "top_k"),
                                   half = .exonly_default("knockout", "half"),
                                   conf = .exonly_default("knockout", "conf"),
                                   min_rest = .exonly_default("knockout", "min_rest"),
                                   long = .exonly_default("knockout", "long"),
                                   bin = .exonly_default("knockout", "stretch_bin"),
                                   min_cuts = .exonly_default("knockout", "stretch_min_cuts"),
                                   reach = .exonly_default("knockout", "stretch_reach"),
                                   skip = c("Y", "MT", "M"), gene = NULL, truth = NULL) {
  ck <- .exonly_check_windows(windows)
  w0 <- ck$w; wm <- ck$meta; trk <- ck$track
  num <- function(v, what, lo = 0, hi = Inf, open = TRUE)
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || (if (open) v <= lo else v < lo) || v >= hi)
      stop(what, " must be one number ", if (open) "above " else "of at least ", lo,
           if (is.finite(hi)) paste0(" and below ", hi) else "", ".", call. = FALSE)
  num(top, "top", 1, open = FALSE); top <- as.integer(top)
  num(half, "half", 0, 1); num(conf, "conf", 0, 1); num(min_rest, "min_rest", 1, open = FALSE)
  num(long, "long", 0); num(bin, "bin", 1, open = FALSE); num(min_cuts, "min_cuts", 0, open = FALSE); num(reach, "reach", 0, open = FALSE)
  bin <- as.integer(bin); reach <- as.integer(reach)
  if (bin %% trk$bin)
    stop("bin (", bin, ") must be a multiple of the width the track was kept at (", trk$bin,
         " bp, exonly_windows(track = )).", call. = FALSE)
  if (!is.character(skip)) stop("skip must be contig names, or character(0) to leave none out.", call. = FALSE)
  for (k in c("gene", "truth")) { v <- get(k)
    if (!is.null(v) && !identical(v, NA_character_) && (!is.character(v) || length(v) != 1L || !v %in% w0$gene))
      stop(.exonly_no_gene(v, "windows", k), call. = FALSE) }
  if (!is.null(gene) && is.na(gene)) gene <- NULL

  ## ---- step 1 -----------------------------------------------------------------------------------
  w <- w0[!sub("^chr", "", w0$seqn) %chin% sub("^chr", "", skip)]
  n_genes_counted <- length(unique(w$gene))
  rf <- .exonly_ko_reference(w, trk, wm, min_rest)
  data.table::set(w, j = "reference", value = rf$reference)
  data.table::set(w, j = "ref_ctrl", value = rf$ctrl); data.table::set(w, j = "ref_tg", value = rf$tg)
  data.table::set(w, j = "bg_ctrl", value = rf$bg_ctrl); data.table::set(w, j = "bg_tg", value = rf$bg_tg)
  w <- w[!is.na(w$reference)]
  ## the screen keeps the windows, not the genome-wide track they came with
  data.table::setattr(w, "exonly_track", NULL); data.table::setattr(w, "exonly_windows", NULL)
  ## a table of windows without the transcript's exon number gets the column, empty
  if (!"exon_number" %in% names(w)) {
    data.table::set(w, j = "exon_number", value = NA_integer_)
    data.table::setcolorder(w, c("gene", "id", "exon_number"))
  }
  n <- nrow(w)
  if (!n)
    stop("no window is left to test: every window lies on a contig in `skip`, or the rest of its gene and ",
         "the DNA beside the gene both hold fewer than min_rest (", min_rest, ") cut sites in one of the two samples.", call. = FALSE)
  tail <- (1 - conf) / 2; alpha <- tail / n
  d <- w$ref_tg / w$ref_ctrl
  or <- ((w$tg + 0.5) / (w$ref_tg + 0.5)) / ((w$ctrl + 0.5) / (w$ref_ctrl + 0.5))
  p <- stats::qbeta(1 - alpha, w$tg + 1, pmax(w$ctrl, 1e-9))
  data.table::set(w, j = "odds_ratio", value = or)
  data.table::set(w, j = "upper", value = p / (1 - p) / d)
  data.table::set(w, j = "p_adj", value = pmin(1, n * stats::pbinom(w$tg, w$tg + w$ctrl, half * d / (1 + half * d))))
  o <- order(w$upper)
  best <- o[!duplicated(w$gene[o])]                    # each gene's window with the lowest limit, genes in rank order
  rk <- rep(NA_integer_, n); rk[best] <- seq_along(best)
  data.table::set(w, j = "rank", value = rk)
  g <- w[best]
  if (!is.null(gene) && !gene %in% g$gene)
    stop("gene = \"", gene, "\" has no window that can be tested: the rest of the gene and the DNA within ",
         .exonly_num(wm$near), " bp of it both hold fewer than min_rest (", min_rest,
         ") cut sites in one of the two samples, or it lies on a contig in `skip`.", call. = FALSE)
  step1 <- g$rank <= top & g$upper < half
  keep <- which(g$rank <= top | (!is.null(gene) & g$gene %in% gene))
  g <- g[keep]; step1 <- step1[keep]

  ## ---- step 2 -----------------------------------------------------------------------------------
  exam <- step1 | (!is.null(gene) & g$gene %in% gene)
  n_cells <- pmin(wm$cells_ctrl, wm$cells_tg)
  per5 <- wm$background_bin; h5 <- wm$near %/% per5
  S <- vector("list", nrow(g)); BG <- vector("list", nrow(g))
  for (j in which(exam)) {
    k <- g$seqn[j]
    S[[j]] <- .exonly_ko_stretch(trk$control[[k]], trk$test[[k]], trk$bin, g$start[j], g$end[j], wm$flank, wm$grid,
                                 n_cells[[k]], g$bg_ctrl[j], g$bg_tg[j], bin, min_cuts, half, reach)
    ## the bins the background is the median of: around the window, as exonly_windows() took them, or beside
    ## the gene where that DNA is the reference
    m <- max(wm$cells_ctrl[[k]], wm$cells_tg[[k]]) %/% (per5 %/% wm$grid)
    if (identical(g$reference[j], "nearby")) {
      own <- w$gene == g$gene[j]
      q <- .exonly_ko_sides(min(w$win_start[own]), max(w$win_end[own]), per5, wm$near, m)
      i <- c(q$l0 + seq_len(q$l1 - q$l0), q$r0 + seq_len(q$r1 - q$r0))
    } else {
      a <- (g$win_start[j] - 1L) %/% wm$grid; b <- g$win_end[j] %/% wm$grid - 1L
      mid <- min(m, max(1L, ((a + b) %/% 2L) %/% (per5 %/% wm$grid) + 1L)); i <- max(1L, mid - h5):min(m, mid + h5)
    }
    BG[[j]] <- data.table::data.table(
      gene = g$gene[j], id = g$id[j], bin_start = (i - 1L) * per5,
      ctrl = .exonly_track_bins(trk$control[[k]], trk$bin, per5, m)[i],
      tg = .exonly_track_bins(trk$test[[k]], trk$bin, per5, m)[i])
  }
  pick <- function(f, na) vapply(S, function(s) if (is.null(s)) na else f(s), na)
  expected <- g$bp * g$bg_tg
  bg_hi <- stats::qgamma(1 - tail, g$tg + 1) / expected
  empty <- is.finite(bg_hi) & bg_hi < half
  stretch_bp <- pick(function(s) s$bp, 0L)
  is_long <- stretch_bp >= long
  verdict <- ifelse(step1, ifelse(empty | is_long, "KNOCKOUT", "candidate"), "not detected")
  result <- data.table::data.table(
    rank = g$rank, gene = g$gene, id = g$id, exon_number = g$exon_number, seqn = g$seqn, start = g$start, end = g$end,
    win_start = g$win_start, win_end = g$win_end, bp = g$bp,
    ctrl = g$ctrl, tg = g$tg, rest_ctrl = g$rest_ctrl, rest_tg = g$rest_tg,
    reference = g$reference, ref_ctrl = g$ref_ctrl, ref_tg = g$ref_tg,
    odds_ratio = g$odds_ratio, upper = g$upper, p_adj = g$p_adj, step1 = step1,
    expected = expected, ctrl_vs_background = g$ctrl / g$bp / g$bg_ctrl,
    tg_vs_background = g$tg / expected, bg_lo = stats::qgamma(tail, g$tg) / expected, bg_hi = bg_hi, empty = empty,
    stretch_from = pick(function(s) s$from, NA_integer_), stretch_to = pick(function(s) s$to, NA_integer_),
    stretch_bp = stretch_bp, stretch_ctrl = pick(function(s) s$ctrl, NA_real_), stretch_tg = pick(function(s) s$tg, NA_real_),
    long = is_long, verdict = verdict)
  bins <- data.table::rbindlist(lapply(which(exam), function(j)
    if (is.null(S[[j]]$bins)) NULL else cbind(gene = g$gene[j], id = g$id[j], S[[j]]$bins)))
  background <- data.table::rbindlist(BG)
  ## no gene examined: the two tables keep their columns
  if (!ncol(bins))
    bins <- data.table::data.table(gene = character(), id = character(), bin_start = integer(), ctrl = numeric(), tg = numeric(),
                                   ratio = numeric(), judged = logical(), low = logical(), in_stretch = logical())
  if (!ncol(background))
    background <- data.table::data.table(gene = character(), id = character(), bin_start = integer(), ctrl = numeric(), tg = numeric())

  .exonly_screen(
    list(result = result[], windows = w[], bins = bins[], background = background[]),
    list(kind = "knockout", label = "knockout screen", top = top, half = half, conf = conf, min_rest = min_rest,
         long = as.integer(long), bin = bin, min_cuts = min_cuts, reach = reach, skip = skip, gene = gene, truth = truth,
         ## by the transcript's exon number only when every window tested has one
         exon_names = if (anyNA(w$exon_number)) "feature" else "transcript",
         source = .exonly_source(wm$control, wm$test, wm$annotation),
         flank = wm$flank, grid = wm$grid, near = wm$near, background_bin = wm$background_bin, track = trk$bin,
         n_windows = n, n_windows_counted = nrow(w0), n_genes = length(best),
         n_genes_nearby = sum(w$reference[best] == "nearby"), n_genes_untested = n_genes_counted - length(best),
         ## over the genes compared with the rest of themselves, unless there is none
         depth = stats::median(if (any(w$reference == "gene")) d[w$reference == "gene"] else d), tail = tail, n_step1 = sum(step1), n_below = sum(w$upper < half)))
}
