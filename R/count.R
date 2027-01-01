## =================================================================================================
## count.R: counts the cut sites of every feature, in one pass over a fragment file.
##
## A cut site is each end of a fragment: start + 1 (the file is 0-based and half-open) and end. One
## fragment gives two. Counting only the start, or leaving out the + 1, hardly moves the odds ratio,
## so such an error would not show. Column 5 of the file, the duplicate count, is not used.
##
## Each cut site is given to a feature with findInterval() on the feature starts. This is right only
## while the features of a gene tile its span in ascending order: a site in a gap would be counted in
## the feature before the gap. .exonly_plan() therefore checks the tiling on every call.
##
## The counts are one flat vector, bound to the feature table by position: gene g owns elements
## (off[g] + 1):off[g + 1], with off <- c(0L, cumsum(rows per gene)). So the rows of a gene must form
## one run.
## =================================================================================================


## ---- the plan: everything that is decided before the file is read --------------------------------

## The largest end scanTabix() accepts (2^29). Checked here so that the message can name the gene.
.EXONLY_MAX_POS <- 536870912L

.exonly_plan <- function(fragments, features, validate = TRUE,
                         missing_contigs = c("error", "drop")) {
  missing_contigs <- match.arg(missing_contigs)
  if (!inherits(fragments, "exonly_fragments"))
    stop("fragments must come from exonly_fragments(), which is where the contig naming and the ",
         "index path are resolved. exonly_fragments(path, index =, barcodes =) builds one.",
         call. = FALSE)
  if (!is.data.frame(features))
    stop("features must be the data.table exonly_features() returns; got ", class(features)[1L],
         ".", call. = FALSE)
  need <- c("gene", "seqn", "id", "cls", "start", "end")
  if (!all(need %in% names(features)))
    stop("features needs the columns ", paste(need, collapse = ", "),
         ". Build it with exonly_features().", call. = FALSE)
  .exonly_flag(validate, "validate")
  if (!nrow(features))
    stop("features has no rows, so there is nothing to count. A 0-row feature table usually ",
         "means the gene symbols or the chroms asked for matched nothing; exonly_features() ",
         "names the reason.", call. = FALSE)

  ft <- data.table::as.data.table(features)        # a copy: the caller's table is left as it is
  for (k in c("gene", "seqn", "id", "cls")) if (is.factor(ft[[k]])) data.table::set(ft, j = k, value = as.character(ft[[k]]))
  if (validate) .exonly_check_partition(ft)
  ft[, c("start", "end") := .(as.integer(start), as.integer(end))]

  ## Checked whatever `validate` is: the flat vector needs each gene in one run, and findInterval()
  ## needs the tiling.
  n <- nrow(ft)
  r <- rle(ft$gene)
  if (anyDuplicated(r$values))
    stop("the rows of a gene are not contiguous in features: a gene's features must form one run, ",
         "because the counts are indexed as cumsum(.N by gene) offsets into a flat vector. ",
         "data.table::setorder(ft, gene, start) makes them contiguous.", call. = FALSE)
  if (n > 1L) {
    same <- ft$gene[-1L] == ft$gene[-n]
    if (any(same & ft$start[-1L] != ft$end[-n] + 1L))
      stop("the features of a gene do not TILE it: sorted by start, each start must equal the ",
           "previous end + 1. A gap would count the cut sites inside it in the feature before it and an overlap ",
           "silently assigns them to whichever row comes first. Build the table with ",
           "exonly_features(), which guarantees the tiling.", call. = FALSE)
  }

  nf <- r$lengths
  off <- c(0L, cumsum(nf))
  gene <- r$values
  first <- off[-length(off)] + 1L                 # each gene's first row
  last <- off[-1L]                                # each gene's last row
  seqn <- ft$seqn[first]
  s <- ft$start[first]                            # the gene's span: the rows are sorted and tile it,
  e <- ft$end[last]                               # so the first start and the last end are its limits

  ## A contig the index lacks makes scanTabix() fail for the whole batch, so it is dealt with here,
  ## before the pass starts.
  map <- .exonly_contig_map(fragments$contigs, seqn)
  bad <- names(map)[is.na(map)]
  drop_g <- integer()
  if (length(bad)) {
    nlost <- sum(seqn %chin% bad)
    msg <- sprintf(paste0("%d of the %d contig(s) in the feature table are not in the tabix index ",
                          "of\n  %s\nmissing: %s\nthe index has: %s\nThat accounts for %d of %d ",
                          "gene(s)."),
                   length(bad), length(unique(seqn)), fragments$path,
                   paste(utils::head(bad, 8L), collapse = ", "),
                   paste(utils::head(fragments$contigs, 8L), collapse = ", "), nlost, length(gene))
    if (missing_contigs == "error")
      stop(msg, "\nscanTabix is all-or-nothing per call, so this would abort the pass rather than ",
           "return zeros -- which is why it is a decision taken now. Restrict the table with ",
           "exonly_features(chroms = ), or pass missing_contigs = \"drop\" to leave those genes ",
           "out of the result.", call. = FALSE)
    warning("exonly_count(): ", msg, " They are dropped from the result (missing_contigs = ",
            "\"drop\"), so the table returned is SHORTER than the one handed in; every ",
            "\"n of N genes\" figure downstream is relative to this N.", call. = FALSE)
    drop_g <- which(seqn %chin% bad)
  }
  if (length(drop_g)) {
    keep_rows <- !(rep.int(seq_along(gene), nf) %in% drop_g)
    ft <- ft[keep_rows]
    if (!nrow(ft))
      stop("every gene in the feature table sits on a contig the index does not have, so there is ",
           "nothing to count at all. Compare exonly_features()'s seqn column with ",
           "fragments$contigs: a \"chr\" prefix on one side and not the other is the ",
           "usual cause, and it is the failure that otherwise comes back as a complete table of ",
           "zeros.", call. = FALSE)
    nf <- nf[-drop_g]; gene <- gene[-drop_g]; seqn <- seqn[-drop_g]
    s <- s[-drop_g]; e <- e[-drop_g]
    off <- c(0L, cumsum(nf))
  }
  if (max(e) > .EXONLY_MAX_POS)
    stop("a gene's span ends at ", max(e), ", beyond the ", .EXONLY_MAX_POS,
         " that a tabix query accepts (gene ", gene[which.max(e)],
         "). The feature table and the fragment file are from different assemblies, or the ",
         "coordinates are not base positions.", call. = FALSE)

  ## Read from `features`, because as.data.table() on a plain data.frame drops attributes. The gene
  ## table is narrowed along with the genes, so that it lists none the result lacks.
  gtab <- attr(features, "exonly_genes", exact = TRUE)
  if (length(drop_g) && is.data.frame(gtab) && "gene" %in% names(gtab)) {
    kept <- gene
    gtab <- data.table::as.data.table(gtab)[gene %chin% kept]
  }
  list(ft = ft, gene = gene, nf = nf, off = off, s = s, e = e, seqn = seqn,
       seqn_file = unname(map[seqn]), starts = ft$start,
       dropped_genes = length(drop_g),
       attrs = list(exonly = attr(features, "exonly", exact = TRUE), exonly_genes = gtab))
}


## ---- the loop -----------------------------------------------------------------------------------

## One pass over the file. Returns the counts and the tally of the pass (`stats`, described on the
## help page of exonly_count()). With `pairs = TRUE` also the fragments whose two ends lie in exons of
## one gene, by the pair of exons they join, and the lengths of the fragments: step 2 of the transgene
## screen needs them (exon-pairs.R), and a second pass would double the time.
##
## fread() is told to interpret nothing (quote, strip.white, na.strings) and to use one thread, which
## is faster on text as short as one window's.
.exonly_scan <- function(plan, fragments, batch = 150L, verbose = FALSE, pairs = FALSE) {
  if (pairs) {
    isx <- plan$ft$cls == "exon"
    len <- numeric(.EXONLY_MAX_LEN); hit <- vector("list", length(plan$s))
  }
  keep <- fragments$barcodes
  if (!is.null(keep)) keep <- unclass(keep)
  ng <- length(plan$s)
  off <- plan$off; s <- plan$s; e <- plan$e; nf <- plan$nf
  sq <- plan$seqn_file; starts <- plan$starts
  ## V2 start (0-based), V3 end, V4 barcode. The contig, V1, is known from the query.
  sel <- if (is.null(keep)) c(V2 = "integer", V3 = "integer")
         else c(V2 = "integer", V3 = "integer", V4 = "character")
  cnt <- integer(off[[ng + 1L]])
  label <- fragments$name
  checked <- FALSE
  ## Plain scalars, put into a named vector once at the end: assigning into one in every window is slow.
  n_win <- 0L; n_empty <- 0L; n_nobc <- 0L; n_lines <- 0; n_kept <- 0
  n_sites <- 0; n_outside <- 0; n_unassigned <- 0; n_mal <- 0

  tf <- Rsamtools::TabixFile(fragments$path, index = fragments$index)
  ## Opened once for the whole pass. An unopened TabixFile is reopened, and its index read again, by
  ## every scanTabix() call.
  open(tf)
  on.exit(close(tf), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  nbatch <- 0L
  for (i in seq.int(1L, ng, by = batch)) {
    j <- min(i + batch - 1L, ng)
    idx <- i:j
    x <- Rsamtools::scanTabix(tf, param = GenomicRanges::GRanges(
      sq[idx], IRanges::IRanges(s[idx], e[idx])))
    n_win <- n_win + length(x)
    for (m in seq_along(x)) {
      xm <- x[[m]]
      if (!length(xm)) {                          # no fragment overlaps: a genuine zero
        n_empty <- n_empty + 1L
        next
      }
      n_lines <- n_lines + length(xm)
      g <- i + m - 1L
      ## The number of fields is checked once, on the first line, so that a peak matrix handed in by
      ## mistake gets a plain message.
      if (!checked) {
        checked <- TRUE
        nf5 <- length(data.table::tstrsplit(xm[[1L]], "\t", fixed = TRUE))
        if (nf5 < length(sel) + 1L)
          stop("a line of\n  ", fragments$path, "\nhas ", nf5, " tab-separated field(s), not the ",
               "5 of a 10x fragments file (chrom, start, end, barcode, count). The window is ",
               sq[[g]], ":", s[[g]], "-", e[[g]], ", and the line begins \"",
               substr(xm[[1L]], 1L, 50L), "\". A peak matrix or a BED of intervals is not a ",
               "fragments file.", call. = FALSE)
      }
      y <- data.table::fread(text = xm, sep = "\t", header = FALSE, select = sel, quote = "",
                             strip.white = FALSE, na.strings = NULL, showProgress = FALSE,
                             nThread = 1L)
      ## fread() only warns at a line with too few fields and leaves out the rest
      if (nrow(y) != length(xm))
        stop("line ", nrow(y) + 1L, " of the window ", sq[[g]], ":", s[[g]], "-", e[[g]], " of\n  ", fragments$path,
             "\ndoes not have the fields of the others: \"", substr(xm[[nrow(y) + 1L]], 1L, 60L), "\".", call. = FALSE)
      if (is.null(keep)) {
        n_kept <- n_kept + nrow(y)
        a <- y[[1L]] + 1L; b <- y[[2L]]
      } else {
        ok <- y[[3L]] %chin% keep
        nk <- sum(ok)
        if (!nk) {                                # no chosen nucleus here: a genuine zero
          n_nobc <- n_nobc + 1L
          next
        }
        n_kept <- n_kept + nk
        a <- y[[1L]][ok] + 1L; b <- y[[2L]][ok]
      }
      pos <- c(a, b)
      lo <- s[[g]]; hi <- e[[g]]
      rows <- (off[[g]] + 1L):off[[g + 1L]]       # the gene's rows, in the feature table and in the counts
      if (pairs) {
        len <- len + tabulate(pmin(b - a + 1L, .EXONLY_MAX_LEN), .EXONLY_MAX_LEN)
        q <- which(a >= lo & b <= hi)             # which(), so an NA coordinate is not carried along
        fa <- findInterval(a[q], starts[rows]); fb <- findInterval(b[q], starts[rows])
        q <- isx[rows][fa] & isx[rows][fb]
        if (any(q)) {                             # one number per pair of features, then counted
          r <- rle(sort((fa[q] - 1) * length(rows) + fb[q]))
          hit[[g]] <- list(g = rep.int(g, length(r$values)), key = r$values, n = r$lengths)
        }
      }
      ## tabix returns every fragment that overlaps the window, so an end can lie outside the gene's
      ## span. Left in, an end beyond the span would be counted in the last feature.
      np <- length(pos)
      pos <- pos[pos >= lo & pos <= hi]
      ## An empty coordinate field is indexed as position 0 and read by fread() as NA, without a
      ## warning. The NA passes the subscript above, and tabulate() would drop it silently, so it is
      ## removed and counted here.
      n_outside <- n_outside + (np - length(pos))
      if (anyNA(pos)) {
        bad <- is.na(pos)
        n_mal <- n_mal + sum(bad)
        pos <- pos[!bad]
      }
      if (!length(pos)) next
      n_sites <- n_sites + length(pos)
      v <- tabulate(findInterval(pos, starts[rows]), nbins = nf[[g]])
      n_unassigned <- n_unassigned + (length(pos) - sum(v))
      cnt[rows] <- cnt[rows] + v
    }
    nbatch <- nbatch + 1L
    if (verbose && (nbatch %% 20L == 1L || j == ng))
      message(sprintf("  %s: %s / %s genes  (%.0f s)", label, .exonly_num(j),
                      .exonly_num(ng), proc.time()[["elapsed"]] - t0))
  }
  ## Doubles: the lines and the cut sites of a deep library do not fit in an integer.
  st <- c(windows = as.numeric(n_win), empty = as.numeric(n_empty),
          no_barcode = as.numeric(n_nobc), lines = n_lines, kept_frags = n_kept,
          sites = n_sites, outside = n_outside, unassigned = n_unassigned, malformed = n_mal,
          seconds = proc.time()[["elapsed"]] - t0)
  ## Nothing else would show that these cut sites are missing, hence a warning as well as a number.
  if (n_mal > 0)
    warning("exonly_count(", label, "): ", .exonly_num(n_mal),
            " fragment coordinate(s) of\n  ", fragments$path, "\ndid not parse as integers and ",
            "were dropped, so that many cut sites are missing from the counts. An EMPTY ",
            "coordinate field is the form this takes -- htslib indexes it as position 0 and ",
            "data.table::fread returns NA for it without a word. Fix the file; the counts below ",
            "are low by ", n_mal, " site(s).", call. = FALSE)
  list(counts = cnt, stats = st, lengths = if (pairs) len,
       pairs = if (pairs) data.table::rbindlist(hit))
}

## Longer fragments are counted in the last bin of the length table. Only a high quantile is read off
## the table, and it lies far below this length.
.EXONLY_MAX_LEN <- 10000L


## ---- the two entry points -----------------------------------------------------------------------

#' Per-feature cut-site counts for one sample
#'
#' Counts the cut sites of every feature of every gene in `features`, in one pass over the fragment
#' file.
#'
#' @param fragments An [exonly_fragments()] handle. Only fragments whose barcode is in the handle's
#'   set are counted, or every fragment if the handle has no set.
#' @param features The feature table from [exonly_features()]. The counts come back in its row order.
#' @param batch How many gene windows go into one `scanTabix` call. It does not change the counts. A
#'   larger number means fewer calls and more memory, a smaller one finer progress reporting.
#' @param validate Check the whole table before counting, as [exonly_features()] does. With `FALSE`
#'   only the row order and the tiling are checked. Leave it on for a table that did not come straight
#'   from [exonly_features()]: a feature whose `end` is below its `start`, or a gene with rows on two
#'   contigs, would give wrong counts without an error.
#' @param missing_contigs What to do about a contig that the feature table has and the file's index
#'   does not. `"error"` (the default) stops before the pass starts; `"drop"` leaves the genes on it
#'   out of the result, with a warning. It is an error either way if no gene is left.
#' @param allow_zero `TRUE` allows a result in which every count is zero. By default that is an error,
#'   because it nearly always means that the barcodes or the coordinates are not those of this file,
#'   and the table itself does not show it.
#' @param verbose Report progress with [message()], every 20 batches.
#' @return `features` with an integer column `n` added, the cut sites of each feature, in the same row
#'   order. It keeps the attributes of `features` and gains `attr(, "exonly_count")`, a list with the
#'   sample's `name`, `path`, `index`, `barcodes` (how many), `origin` and `accession`, `cut_sites`
#'   (the total), `stats` (see below), `genes` and `dropped_genes` (how many).
#' @section The tally: `attr(x, "exonly_count")$stats` is a named numeric vector of what the pass read:
#'   * `windows`: gene windows queried.
#'   * `empty`: windows that no fragment overlaps.
#'   * `no_barcode`: windows with fragments, none of which has a barcode in the set.
#'   * `lines`: fragments returned by `tabix`.
#'   * `kept_frags`: fragments whose barcode is in the set.
#'   * `sites`: cut sites inside a gene's span.
#'   * `outside`: fragment ends outside the span. Some are always expected, because `tabix` returns
#'     every fragment that overlaps a window; their share is larger for short genes.
#'   * `unassigned`: cut sites inside a span that fell in no feature. It must be 0.
#'   * `malformed`: missing coordinates, which are left out with a warning.
#'   * `seconds`: how long the pass took.
#'
#'   `empty` and `no_barcode` tell apart a file that has nothing in a window and a barcode set that
#'   does not match the file.
#' @details A cut site is each end of a fragment, `start + 1` and `end`, so one fragment gives two. The
#'   `+ 1` is there because the file is 0-based and half-open, while the features are 1-based and
#'   include both ends. Column 5 of the file, the duplicate count, is not used. A cut site inside a
#'   gene's span is given to exactly one of the gene's features; an end outside the span is dropped.
#' @seealso [exonly_counts()] for a control and a test sample, [exonly_check()] to run first.
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' n <- exonly_count(exonly_fragments(ex$control), ft)
#' n[1:5, c("gene", "id", "cls", "n")]
#' attr(n, "exonly_count")$stats[c("sites", "unassigned", "malformed")]
#' @export
exonly_count <- function(fragments, features, batch = 150L, validate = TRUE,
                         missing_contigs = c("error", "drop"), allow_zero = FALSE,
                         verbose = FALSE) {
  batch <- .exonly_batch(batch)
  plan <- .exonly_plan(fragments, features, validate = validate,
                       missing_contigs = missing_contigs)
  r <- .exonly_scan(plan, fragments, batch = batch, verbose = verbose)
  total <- sum(as.numeric(r$counts))
  .exonly_refuse_zero(total, fragments, plan, allow_zero)
  out <- plan$ft
  out[, n := r$counts]
  .exonly_stamp_count(out, fragments, total, plan, r$stats)
}

#' Per-feature cut-site counts for a control and a test sample
#'
#' Counts both samples over one feature table, so that the two count columns can be compared row by
#' row.
#'
#' @param control,test [exonly_fragments()] handles for the control and the test sample. Each has its
#'   own barcode set, and the two sets need not cover the same cell groups.
#' @param features The feature table from [exonly_features()].
#' @param exon_pairs `TRUE` also counts, in the same pass, the fragments whose two ends both lie in
#'   exons of one gene, by the pair of exons they join, and the lengths of all fragments with a chosen
#'   barcode. Step 2 of [exonly_screen_transgene()] needs them; a knockout screen does not.
#' @inheritParams exonly_count
#' @return A `data.table` with one row per feature, in the row order of `features`: `gene`, `id`, `cls`,
#'   `bp`, `ctrl` and `tg` (the cut sites of the control and of the test sample). The coordinates are
#'   in `features`, under the same `gene` and `id`.
#'
#'   `attr(, "exonly_count")` is a list: `control` and `test` hold each sample's metadata and tally (see
#'   [exonly_count()]), and `genes`, `features` and `dropped_genes` are numbers. With
#'   `exon_pairs = TRUE`, `attr(, "exonly_pairs")` is a list of two tables: `pairs` (`gene`, `from`,
#'   `to`, `intron`, `ctrl`, `tg`; one row per pair of exons that any fragment joins, `intron` the
#'   intron bases between them, 0 for two ends in one exon) and `lengths` (`length`, `ctrl`, `tg`; the
#'   fragments of each length). `saveRDS()` keeps the attributes; a CSV does not, so write the two
#'   tables beside it.
#' @details Two files aligned to different references are refused, going by the `reference_fasta_hash`
#'   in each file's Cell Ranger header: the same coordinates would not be the same intervals, and the
#'   ratio would still look like a result. If either file has no hash the comparison cannot be made,
#'   and a message says so. Two handles on the same file with the same barcodes are refused too.
#'
#'   With `missing_contigs = "drop"`, the genes on a contig that both files lack are left out. A contig
#'   that only one of the two lacks (chrY in a female sample) is still an error, because the two
#'   columns would cover different genes. Leave it out with `exonly_features(chroms = )`.
#'
#'   The four whole-gene counts that [exonly_odds_ratio()] takes are
#'
#'   ```
#'   cts[, .(exon_ctrl = sum(ctrl[cls == "exon"]), intron_ctrl = sum(ctrl[cls == "intron"]),
#'           exon_tg   = sum(tg[cls == "exon"]),   intron_tg   = sum(tg[cls == "intron"])),
#'       by = gene]
#'   ```
#' @seealso [exonly_count()], [exonly_check()], [exonly_odds_ratio()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' counts <- exonly_counts(exonly_fragments(ex$control), exonly_fragments(ex$transgenic), ft,
#'                         exon_pairs = TRUE)
#' counts[counts$gene == ex$transgene, ]
#' @export
exonly_counts <- function(control, test, features, batch = 150L, validate = TRUE,
                          missing_contigs = c("error", "drop"), allow_zero = FALSE,
                          verbose = FALSE, exon_pairs = FALSE) {
  .exonly_flag(exon_pairs, "exon_pairs")
  batch <- .exonly_batch(batch)
  missing_contigs <- match.arg(missing_contigs)
  if (!inherits(control, "exonly_fragments") || !inherits(test, "exonly_fragments"))
    stop("control and test must both come from exonly_fragments().", call. = FALSE)
  .exonly_same_reference(control, test)
  plan <- .exonly_plan(control, features, validate = validate,
                       missing_contigs = missing_contigs)
  ## Planned against the same table: a contig that only one index has would give the two columns
  ## different genes.
  plan_t <- .exonly_plan(test, features, validate = FALSE,
                         missing_contigs = missing_contigs)
  if (!identical(plan$gene, plan_t$gene))
    stop("the control and the test file do not cover the same genes: ", length(plan$gene),
         " against ", length(plan_t$gene),
         ". One index is missing a contig the other has, and two count columns over different ",
         "gene sets cannot be put in one table. Restrict the feature table with ",
         "exonly_features(chroms = ) so both passes cover the same genes.", call. = FALSE)
  r_ctrl <- .exonly_scan(plan, control, batch = batch, verbose = verbose, pairs = exon_pairs)
  r_tg <- .exonly_scan(plan_t, test, batch = batch, verbose = verbose, pairs = exon_pairs)
  n_ctrl <- r_ctrl$counts; n_tg <- r_tg$counts
  .exonly_refuse_zero(sum(as.numeric(n_ctrl)), control, plan, allow_zero)
  .exonly_refuse_zero(sum(as.numeric(n_tg)), test, plan_t, allow_zero)
  out <- plan$ft[, .(gene, id, cls, bp = end - start + 1L)]
  data.table::set(out, j = "ctrl", value = n_ctrl)
  data.table::set(out, j = "tg", value = n_tg)
  data.table::setattr(out, "exonly", plan$attrs$exonly)
  data.table::setattr(out, "exonly_genes", plan$attrs$exonly_genes)
  data.table::setattr(out, "exonly_count", list(
    control = .exonly_count_meta(control, sum(as.numeric(n_ctrl)), r_ctrl$stats),
    test = .exonly_count_meta(test, sum(as.numeric(n_tg)), r_tg$stats),
    genes = length(plan$gene), features = nrow(out), dropped_genes = plan$dropped_genes))
  if (exon_pairs) data.table::setattr(out, "exonly_pairs", .exonly_make_pairs(plan, r_ctrl, r_tg))
  out[]
}


## ---- the two files must be of one genome --------------------------------------------------------

## Counts from two assemblies give a ratio that looks like a result. An index holds contig names but
## no lengths, so the header's reference_fasta_hash is the only evidence. A file without one (a plain
## BED, a custom reference) is not a mismatch: the pair is counted, with a message.
.exonly_hash <- function(x) {
  h <- x$reference$fasta_hash
  if (is.null(h) || length(h) != 1L || is.na(h) || !nzchar(h)) NULL else as.character(h)
}

.exonly_same_reference <- function(control, test, caller = "exonly_counts()") {
  if (identical(control$path, test$path) && identical(control$barcodes, test$barcodes))
    stop("the two samples are the same file with the same barcodes:\n  ", control$path, call. = FALSE)
  a <- .exonly_hash(control); b <- .exonly_hash(test)
  if (is.null(a) || is.null(b)) {
    side <- if (is.null(a) && is.null(b)) "neither file carries one"
            else if (is.null(a)) paste0("\"", test$name, "\" carries one and \"", control$name,
                                        "\" does not")
            else paste0("\"", control$name, "\" carries one and \"", test$name, "\" does not")
    message(caller, ": the two libraries could not be checked against each other for the ",
            "genome they were aligned to -- ", side, " (reference_fasta_hash in the fragment ",
            "file's own header). A tabix index carries contig NAMES but no contig LENGTHS, so ",
            "there is no other evidence to use, and counts from two assemblies divided by each ",
            "other look exactly like a result. Proceeding.")
    return(invisible(NULL))
  }
  if (identical(a, b)) return(invisible(NULL))
  stop("the control and the test library were aligned to DIFFERENT references, so their features ",
       "are not the same intervals and the two count columns cannot be compared row by row:\n  ",
       control$name, ": reference_fasta_hash=", a,
       if (!is.null(control$reference$path)) paste0("  (", control$reference$path, ")") else "",
       "\n  ", test$name, ": reference_fasta_hash=", b,
       if (!is.null(test$reference$path)) paste0("  (", test$reference$path, ")") else "",
       "\nThe quotient of two such columns is a plausible number and nothing downstream can tell ",
       "it from a result, which is why this is refused here. Re-align one library to the other's ",
       "reference, or count the two separately with exonly_count() if you mean to compare ",
       "something other than per-feature counts.", call. = FALSE)
}


## ---- shared bits --------------------------------------------------------------------------------

.exonly_batch <- function(batch) {
  if (!is.numeric(batch) || length(batch) != 1L || is.na(batch) || batch < 1L ||
      batch != floor(batch))
    stop("batch must be a single whole number >= 1: it is how many GENE WINDOWS go into one ",
         "scanTabix call, 150 by default.", call. = FALSE)
  as.integer(batch)
}

## A table of zeros has the right shape and the right gene names, so nothing later on would notice it.
.exonly_refuse_zero <- function(total, fragments, plan, allow_zero) {
  .exonly_flag(allow_zero, "allow_zero")
  if (total > 0 || isTRUE(allow_zero)) return(invisible(NULL))
  stop("the pass counted ZERO cut sites over all ", .exonly_num(nrow(plan$ft)),
       " feature(s) of all ", .exonly_num(length(plan$gene)), " gene(s) of\n  ",
       fragments$path, "\nA complete table of zeros has the right shape, the right row count and ",
       "the right gene names, so it cannot be told from a result afterwards -- which is why it is ",
       "refused here. Run exonly_check(fragments, features), which says which of the two usual ",
       "causes it is: a barcode set that does not overlap the file's barcodes (a Seurat library ",
       "suffix the fragment file does not carry is the usual reason -- see strip_suffix in ",
       "exonly_barcodes()), or a feature table whose coordinates are not this file's. Pass ",
       "allow_zero = TRUE if a genuine zero is what you are measuring.", call. = FALSE)
}

.exonly_count_meta <- function(fragments, total, stats = NULL)
  list(name = fragments$name, path = fragments$path, index = fragments$index,
       barcodes = if (is.null(fragments$barcodes)) NA_integer_ else length(fragments$barcodes),
       ## where the library comes from, as given to exonly_fragments(); NA when it was not given
       origin = fragments$origin %||% NA_character_, accession = fragments$accession %||% NA_character_,
       cut_sites = total, stats = stats)

## Attributes are lost in merge(), rbindlist() and an `on =` join, so read them before reshaping.
.exonly_stamp_count <- function(out, fragments, total, plan, stats = NULL) {
  data.table::setattr(out, "exonly", plan$attrs$exonly)
  data.table::setattr(out, "exonly_genes", plan$attrs$exonly_genes)
  data.table::setattr(out, "exonly_count",
                      c(.exonly_count_meta(fragments, total, stats),
                        list(genes = length(plan$gene), dropped_genes = plan$dropped_genes)))
  out[]
}
