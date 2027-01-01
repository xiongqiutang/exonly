## =================================================================================================
## check.R: what can be checked before a long counting pass.
##
## Most of the mistakes looked for here raise no error in the pass itself. Barcodes of another library, a
## cell group that is smaller than its name says, or an index that does not belong to the file give a
## complete table with wrong numbers.
## =================================================================================================


## ---- the collector ------------------------------------------------------------------------------

.exonly_chk_new <- function()
  data.table::data.table(check = character(), status = character(), detail = character())

.exonly_chk_add <- function(tbl, check, status, detail, verbose) {
  if (verbose) message(sprintf("%-7s %-16s %s", toupper(status), check, detail))
  data.table::rbindlist(list(tbl, data.table::data.table(
    check = check, status = status, detail = detail)))
}

.exonly_fmt_levels <- function(value, n)
  paste0(value, " (", .exonly_num(n), ")", collapse = ", ")

## Assemblies that go by two names. Either name counts as the same assembly.
.EXONLY_GENOME_ALIAS <- list(c("grcm38", "mm10"), c("grcm39", "mm39"),
                             c("grch38", "hg38"), c("grch37", "hg19"))

## The assemblies a text names: none, one, or two for a reference made of two species.
.exonly_genome_key <- function(s) {
  s <- tolower(paste(as.character(s), collapse = " "))
  hit <- vapply(.EXONLY_GENOME_ALIAS, function(a) grepl(a[[1L]], s, fixed = TRUE) || grepl(a[[2L]], s, fixed = TRUE), NA)
  vapply(.EXONLY_GENOME_ALIAS[hit], `[[`, "", 1L)
}


## ---- the guard ----------------------------------------------------------------------------------

#' Check a fragment file against a feature table before counting
#'
#' Checks the file, its index, the feature table, the contigs, the genome and the barcodes, and reads a
#' few gene windows. Prints one line per check, returns them as a table, and raises one error that names
#' every fatal problem.
#'
#' @param fragments An [exonly_fragments()] handle.
#' @param features The feature table from [exonly_features()].
#' @param barcodes A barcode set to check instead of the one on the handle, for trying another one
#'   without building a second handle. `NULL` (the default) checks the handle's own set.
#' @param loci How many gene windows to read for the checks of the data and the barcodes. They are
#'   spread evenly through the feature table, starting with its first gene.
#' @param batch As in [exonly_count()]; used for the time estimate.
#' @param time Count one batch of genes and estimate from it how long the whole pass will take. It is
#'   skipped when a fatal problem was found.
#' @param verbose Print each check as it runs.
#' @param missing_contigs As in [exonly_count()]. With `"error"` (the default) a contig that the feature
#'   table needs and the index lacks is a fatal problem. With `"drop"` it is a warning, and the
#'   remaining checks run without the genes on it.
#' @return Invisibly, a `data.table` of class `exonly_check` with `check`, `status` (`"ok"`, `"info"`,
#'   `"warning"` or `"error"`) and `detail`.
#' @details The checks, in the order they run:
#'   1. **File and index**: which index is used and how it was found.
#'   2. **Index age**: a warning if the index is older than the data file. That is harmless if the index
#'      was only downloaded first, but if the data file was rebuilt the index must be too, or the
#'      counts come out low. Not checked for a remote file.
#'   3. **Feature table**: the features of each gene tile its span, alternate between exon and intron,
#'      are numbered consecutively and lie on one contig.
#'   4. **Contigs**: every contig of the table is in the index, by name, with or without `chr`.
#'   5. **Genome**: the genome build is compared when the fragment file's header and the annotation both
#'      name it; two different builds are an error. A Cell Ranger file names it in its header. For a GTF
#'      or GFF3 annotation the name is read from the comment lines at the top of the file. The builds
#'      known are GRCm38 (mm10), GRCm39 (mm39), GRCh38 (hg38) and GRCh37 (hg19). If either side names
#'      none of them, the check says that no comparison was possible.
#'   6. **Barcodes**: how many there are, where they came from, and which groups are included and left
#'      out, with their numbers. No barcode set at all is a warning.
#'   7. **Data**: the windows read hold fragments, and the lines have the fields chrom, start, end,
#'      barcode and count, with chrom the contig asked for.
#'   8. **Barcode overlap**: the share of the fragments read whose barcode is in the set. None is an
#'      error, and the message says whether removing a `_<digits>` suffix would solve it; less than a
#'      tenth is a warning.
#'   9. **Time**: one batch from the middle of the table, scaled to the total length of all gene spans.
#' @seealso [exonly_fragments()], [exonly_barcodes()], [exonly_count()]
#' @examples
#' ex <- exonly_example()
#' ft <- exonly_features(exonly_annotation(ex$annotation))
#' exonly_check(exonly_fragments(ex$control), ft, time = FALSE)
#' @export
exonly_check <- function(fragments, features, barcodes = NULL, loci = 5L, batch = 150L,
                         time = TRUE, verbose = TRUE, missing_contigs = c("error", "drop")) {
  if (!inherits(fragments, "exonly_fragments"))
    stop("fragments must come from exonly_fragments().", call. = FALSE)
  missing_contigs <- match.arg(missing_contigs)
  .exonly_flag(time, "time")
  .exonly_flag(verbose, "verbose")
  if (!is.numeric(loci) || length(loci) != 1L || is.na(loci) || loci < 1L)
    stop("loci must be a single whole number >= 1.", call. = FALSE)
  loci <- as.integer(loci)
  batch <- .exonly_batch(batch)
  if (!is.null(barcodes)) {
    if (!inherits(barcodes, "exonly_barcodes")) barcodes <- exonly_barcodes(barcodes)
    fragments$barcodes <- barcodes
  }
  rows <- new.env(parent = emptyenv()); rows$tbl <- .exonly_chk_new()
  add <- function(check, status, detail)
    rows$tbl <- .exonly_chk_add(rows$tbl, check, status, detail, verbose)

  ## 1: the file and its index ---------------------------------------------------------------------
  add("file", "info", paste0(fragments$path,
                             if (fragments$remote) "  (read over the network)" else ""))
  ## An index found under another name than <path>.tbi, or only assumed for a remote file, is reported as
  ## "info" so that the log shows it.
  add("index", if (fragments$index_rule %chin% c("given", "<path>.tbi")) "ok" else "info",
      paste0(fragments$index, "  (found as ", fragments$index_rule, ")"))

  ## 2: index age ----------------------------------------------------------------------------------
  if (!fragments$remote && file.exists(fragments$index)) {
    md <- file.mtime(fragments$path); mi <- file.mtime(fragments$index)
    if (!is.na(mi) && !is.na(md) && mi < md)
      add("index age", "warning", paste0(
        "the index is OLDER than the data file (index ", format(mi, "%Y-%m-%d %H:%M"), ", data ",
        format(md, "%Y-%m-%d %H:%M"), "). htslib only prints [W::hts_idx_load3] for this, and it ",
        "prints the same thing whether the index was merely downloaded first (benign) or the data ",
        "file was rebuilt and the index ",
        "was not (wrong byte ranges, and the counts come out low). If the data file was rebuilt, ",
        "re-run `tabix -p bed` on it."))
    else
      add("index age", "ok", "the index is at least as new as the data file")
  }

  ## 3: the feature table --------------------------------------------------------------------------
  v <- tryCatch({ .exonly_check_partition(features); TRUE }, error = function(e)
    conditionMessage(e))
  ok_ft <- isTRUE(v)
  if (!ok_ft) add("feature table", "error", v)
  else add("feature table", "ok", paste0(
    .exonly_num(nrow(features)), " features over ",
    .exonly_num(data.table::uniqueN(features$gene)), " gene(s) on ",
    data.table::uniqueN(features$seqn), " contig(s); tiling, alternation, consecutive ",
    "numbering and one contig per gene all hold"))

  ## 4: contigs ------------------------------------------------------------------------------------
  plan <- NULL
  if (ok_ft) {
    want <- unique(as.character(features$seqn))
    map <- .exonly_contig_map(fragments$contigs, want)
    bad <- names(map)[is.na(map)]
    if (length(bad)) {
      nlost <- data.table::uniqueN(features$gene[features$seqn %chin% bad])
      drop <- identical(missing_contigs, "drop") && length(bad) < length(want)       # none left is an error either way
      add("contigs", if (drop) "warning" else "error", paste0(
        length(bad), " of ", length(want), " contig(s) are not in the index: ",
        paste(utils::head(bad, 8L), collapse = ", "), ". The table spells them like ",
        paste(utils::head(want, 3L), collapse = "/"), " and the index like ",
        paste(utils::head(fragments$contigs, 3L), collapse = "/"),
        " -- a \"chr\" prefix on one side and not the other is the usual cause. ",
        .exonly_num(nlost), " gene(s) sit on them",
        if (drop) paste0(", and missing_contigs = \"drop\" leaves them out of the counts, so ",
                         "every \"n of N genes\" is relative to the smaller N.")
        else paste0(", and scanTabix is all-or-nothing per call, so this aborts the pass rather ",
                    "than returning zeros. Restrict the table with exonly_features(chroms = ), ",
                    "or pass missing_contigs = \"drop\".")))
      if (drop)
        plan <- tryCatch(suppressWarnings(.exonly_plan(fragments, features, validate = FALSE,
                                                       missing_contigs = "drop")),
                         error = function(e) { add("plan", "error", conditionMessage(e)); NULL })
    } else {
      ren <- names(map)[map != names(map)]
      add("contigs", "ok", paste0(
        "all ", length(want), " contig(s) are in the index; the file spells them ",
        if (is.na(fragments$prefix)) "inconsistently (some with \"chr\", some without)"
        else if (nzchar(fragments$prefix)) "with a \"chr\" prefix" else "without a prefix",
        ", and each one was matched by name rather than by assuming a prefix",
        if (length(ren))
          paste0(". ", length(ren), " of them are spelled differently in the table and were ",
                 "translated, e.g. ", ren[[1L]], " -> ", map[[ren[[1L]]]],
                 " (the two names denote the same contig, so the counts are unaffected)")
        else ""))
      unused <- setdiff(fragments$contigs, unname(map))
      if (length(unused))
        add("contigs unused", "info", paste0(
          length(unused), " contig(s) of the index are not in the feature table and will not be ",
          "read: ", paste(utils::head(unused, 8L), collapse = ", "),
          if (length(unused) > 8L) ", ..." else "",
          ". The annotation decides which contigs are counted."))
      plan <- tryCatch(.exonly_plan(fragments, features, validate = FALSE),
                       error = function(e) { add("plan", "error", conditionMessage(e)); NULL })
    }
  }

  ## 5: genome -------------------------------------------------------------------------------------
  ref <- fragments$reference
  ann <- attr(features, "exonly", exact = TRUE)
  a_gen <- if (is.list(ann)) paste(c(ann$genome, ann$release, ann$source), collapse = " ") else ""
  if (!length(ref)) {
    add("genome", "info", paste0(
      "the fragment file carries no reference header, and a tabix index carries contig NAMES but ",
      "no contig LENGTHS, so the assembly cannot be checked from the file at all. The annotation ",
      "says: ", if (nzchar(a_gen)) a_gen else "nothing either",
      ". A feature table from the wrong assembly parses perfectly and gives coordinates that ",
      "disagree with every cut-site count."))
  } else {
    f_key <- .exonly_genome_key(unlist(ref)); a_key <- .exonly_genome_key(a_gen)
    d <- paste0("file: ", paste(names(ref), unlist(ref), sep = "=", collapse = "  "),
                " | annotation: ", if (nzchar(a_gen)) a_gen else "unknown")
    if (length(f_key) && length(a_key) && !any(a_key %in% f_key))
      add("genome", "error", paste0(
        "ASSEMBLY MISMATCH -- ", d, ". Every coordinate in the feature table is wrong for this ",
        "file. Rebuild the annotation on the assembly the file names."))
    else if (length(f_key) && length(a_key)) add("genome", "ok", d)
    else add("genome", "info", paste0(
      "no assembly name could be recognised on ", if (!length(f_key)) "the file's"
      else "the annotation's", " side, so the two could not be compared -- ", d))
  }

  ## 6: the barcode set ----------------------------------------------------------------------------
  keep <- fragments$barcodes
  if (is.null(keep)) {
    add("barcodes", "warning", paste0(
      "the handle carries NO barcode set, so EVERY fragment in a window will be counted -- ",
      "ambient barcodes and non-cells included. Pass barcodes = exonly_barcodes(...) to count a ",
      "set of cells."))
  } else if (!length(keep)) {
    add("barcodes", "error", paste0(
      "the barcode set is empty, so every count would be zero and every odds ratio NaN. A typo in ",
      "a cell-type name is the usual cause; exonly_barcodes() lists the levels it found."))
  } else {
    m <- attr(keep, "exonly_barcodes")
    add("barcodes", "ok", paste0(
      .exonly_num(length(keep)), " barcode(s) from ",
      if (is.null(m)) "a character vector" else m$source,
      if (!is.null(m) && isTRUE(m$strip_suffix))
        paste0("; _<digits> stripped from ", .exonly_num(m$n_stripped)) else ""))
    g <- attr(keep, "exonly_groups")
    if (!is.null(g) && nrow(g)) {
      for (col in unique(g$column)) {
        s <- g[g$column == col]
        ## A warning when it leaves anything out: a set that is smaller than its name says shifts every
        ## gene a little, and nothing else shows it.
        if (any(!s$kept))
          add(paste0("group ", col), "warning", paste0(
            "INCLUDES ", .exonly_fmt_levels(s$value[s$kept], s$n[s$kept]), "; LEAVES OUT ",
            .exonly_fmt_levels(s$value[!s$kept], s$n[!s$kept]),
            ". Say which levels in any methods sentence."))
        else
          add(paste0("group ", col), "ok", paste0(
            "every level of the column is kept: ", .exonly_fmt_levels(s$value, s$n)))
      }
    } else {
      add("groups", "info", paste0(
        "no grouping columns: the set is every barcode supplied, which is what group = NULL means ",
        "and all it means"))
    }
    if (!is.null(m) && m$n_duplicates > 0L)
      add("barcode dupes", "warning", paste0(
        .exonly_num(m$n_duplicates), " duplicate barcode(s) were removed from the set. ",
        "The counts are not affected."))
  }

  ## 7 and 8: sampled windows. Is there data, has it the right form, do the barcodes overlap ---------
  if (!is.null(plan)) {
    ng <- length(plan$s)
    pick <- unique(as.integer(round(seq.int(1L, ng, length.out = min(loci, ng)))))
    lines <- tryCatch({
      tf <- Rsamtools::TabixFile(fragments$path, index = fragments$index)
      open(tf); on.exit(close(tf), add = TRUE)
      Rsamtools::scanTabix(tf, param = GenomicRanges::GRanges(
        plan$seqn_file[pick], IRanges::IRanges(plan$s[pick], plan$e[pick])))
    }, error = function(e) {
      add("read", "error", paste0(
        "the sampled windows could not be read: ", conditionMessage(e),
        if (fragments$remote)
          ". For a remote file this is a 404, a redirect or a rate limit."
        else ". Check the file and rebuild the index with `tabix -p bed <file>`."))
      NULL
    })
    if (!is.null(lines)) {
      nl <- lengths(lines)
      det <- paste0(.exonly_num(sum(nl)), " fragment(s) in ", length(pick),
                    " sampled window(s): ",
                    paste0(plan$gene[pick], " ", .exonly_num(nl),
                           collapse = ", "))
      if (sum(nl) == 0L)
        add("fragments", "error", paste0(
          "not one fragment in ", length(pick), " window(s) spanning ",
          .exonly_num(sum(as.numeric(plan$e[pick] - plan$s[pick] + 1L))),
          " bp in total. The index does not match this data file, or it indexes a different ",
          "assembly. Rebuild it with `tabix -p bed <file>`."))
      else add("fragments", "ok", det)

      hit <- which(nl > 0L)
      if (length(hit)) {
        h1 <- lines[[hit[1L]]]
        fields <- data.table::tstrsplit(h1[1L], "\t", fixed = TRUE)
        q <- plan$seqn_file[pick[hit[1L]]]
        if (length(fields) < 4L)
          add("format", "error", paste0(
            "a line has ", length(fields), " tab-separated field(s), not the 5 of a 10x fragments ",
            "file (chrom, start, end, barcode, count): \"", substr(h1[1L], 1L, 60L),
            "\". A peak matrix or a BED of intervals is not a fragments file."))
        else if (!identical(as.character(fields[[1L]]), q))
          add("format", "error", paste0(
            "a line returned for contig ", q, " names contig ", as.character(fields[[1L]]),
            " in its own first field, so the index does not belong to this data file."))
        else
          add("format", "ok", paste0(
            length(fields), " fields per line, first field ", q, ", example barcode ",
            as.character(fields[[4L]]),
            if (length(fields) >= 5L)
              paste0("; field 5 (the duplicate count) is read and IGNORED, because one collapsed ",
                     "fragment is one fragment") else ""))

        if (!is.null(keep) && length(keep) && length(fields) >= 4L) {
          bc <- unlist(lapply(lines[hit], function(z)
            data.table::tstrsplit(z, "\t", fixed = TRUE, keep = 4L)[[1L]]), use.names = FALSE)
          k <- unclass(keep)
          frac <- mean(bc %chin% k)
          seen <- unique(bc)
          det2 <- paste0(sprintf("%.1f%%", 100 * frac), " of ", .exonly_num(length(bc)),
                         " sampled fragments, and ", sprintf("%.1f%%", 100 * mean(seen %chin% k)),
                         " of the ", .exonly_num(length(seen)),
                         " distinct barcodes in those windows, are in the set")
          if (frac == 0) {
            ## The suffix can be on either side, so both are tried.
            fix1 <- any(bc %chin% sub("_[0-9]+$", "", k))
            fix2 <- any(sub("_[0-9]+$", "", bc) %chin% k)
            add("barcode overlap", "error", paste0(
              "ZERO overlap -- ", det2, ", so every count would be 0 and every odds ratio NaN. ",
              if (fix1) paste0(
                "Stripping a trailing _<digits> from the SET fixes it: pass ",
                "exonly_barcodes(..., strip_suffix = TRUE). A Seurat object that merged several ",
                "libraries writes AAACAGCCAAGCTACC-1_3 where the fragment file writes ",
                "AAACAGCCAAGCTACC-1.")
              else if (fix2) paste0(
                "The FILE's barcodes carry a trailing _<digits> and the set does not, so the strip ",
                "is needed on the other side.")
              else paste0(
                "Stripping a library suffix does not fix it either, so this is another library's ",
                "barcode set, or another assay's. The file spells them like ",
                paste(utils::head(seen, 2L), collapse = ", "), " and the set like ",
                paste(utils::head(k, 2L), collapse = ", "), ".")))
          } else if (frac < 0.10) {
            add("barcode overlap", "warning", paste0(
              "only ", det2, ". A single cell group is a minority of all fragments, so a low share ",
              "can be right -- but check it is the right library's set and the right group before ",
              "paying for the pass."))
          } else {
            add("barcode overlap", "ok", det2)
          }
        }
      }
    }
  }

  ## 9: a time estimate ----------------------------------------------------------------------------
  if (isTRUE(time) && !is.null(plan) && !any(rows$tbl$status == "error")) {
    ng <- length(plan$s)
    a <- max(1L, (ng %/% 2L) - (batch %/% 2L)); b <- min(ng, a + batch - 1L)
    ## Scaled by span, not by number of genes: the time depends on how much is read, and genes differ
    ## in length by orders of magnitude.
    sub <- .exonly_plan_range(plan, a, b)
    el <- system.time(.exonly_scan(sub, fragments, batch = batch, verbose = FALSE))[["elapsed"]]
    bp_s <- sum(as.numeric(sub$e - sub$s + 1L))
    bp_all <- sum(as.numeric(plan$e - plan$s + 1L))
    est <- if (bp_s > 0) el * bp_all / bp_s else NA_real_
    add("time", "info", paste0(
      sprintf("%.1f s", el), " for genes ", .exonly_num(a), "-",
      .exonly_num(b), " (", .exonly_num(bp_s), " bp of the table's ",
      .exonly_num(bp_all), "), so ONE pass is about ",
      if (is.na(est)) "unknown" else if (est < 90) sprintf("%.0f s", est)
      else sprintf("%.0f min", est / 60),
      " and a control/test pair is two of them"))
  }

  tbl <- rows$tbl
  data.table::setattr(tbl, "class", c("exonly_check", "data.table", "data.frame"))
  bad <- tbl[tbl$status == "error"]
  if (nrow(bad))
    stop("exonly_check() found ", nrow(bad), " fatal problem(s). Not one of them would have made ",
         "the pass FAIL; every one of them would have changed the numbers:\n",
         paste0("  * ", bad$check, ": ", bad$detail, collapse = "\n"), call. = FALSE)
  invisible(tbl)
}

## Genes a to b of a plan, for the time estimate. The offsets start at 0 again, because the scan makes a
## count vector for these genes only.
.exonly_plan_range <- function(plan, a, b) {
  i <- a:b
  rows <- (plan$off[[a]] + 1L):plan$off[[b + 1L]]
  list(ft = plan$ft[rows], gene = plan$gene[i], nf = plan$nf[i],
       off = plan$off[a:(b + 1L)] - plan$off[[a]], s = plan$s[i], e = plan$e[i],
       seqn = plan$seqn[i], seqn_file = plan$seqn_file[i], starts = plan$starts[rows], dropped_genes = 0L, attrs = plan$attrs)
}

#' @rdname exonly_check
#' @param x An `exonly_check` table.
#' @param ... Ignored.
#' @method print exonly_check
#' @export
print.exonly_check <- function(x, ...) {
  for (i in seq_len(nrow(x)))
    cat(sprintf("%-7s %-16s %s\n", toupper(x$status[i]), x$check[i], x$detail[i]))
  invisible(x)
}
