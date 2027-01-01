## ---- blocks -> a tiled exon/intron partition -----------------------------------------------------

## Takes a block table with one transcript per gene and a gi column for the gene order. Returns the
## partition, with the numbers of dropped genes as attr(, "counts") and their names and reasons as
## attr(, "dropped_genes").
##
## Features are numbered left to right along the chromosome whatever the strand, so E1 of a minus-strand
## gene is its last exon here. .exonly_renumber() turns the numbers round afterwards.
.exonly_partition <- function(blk, chroms, min_blocks = 2L) {
  stopifnot(all(c("gi", "gene", "seqn", "start", "end") %in% names(blk)))
  empty <- data.table::data.table(gene = character(), seqn = character(), id = character(),
                                  cls = character(), start = integer(), end = integer(),
                                  bp = integer())
  no_drops <- data.table::data.table(gene = character(), reason = character())
  zero <- c(blocks_too_few = 0L, straddling = 0L, off_contig = 0L, bad_gaps = 0L)
  if (!nrow(blk)) {
    data.table::setattr(empty, "counts", zero)
    data.table::setattr(empty, "dropped_genes", no_drops)
    return(empty)
  }

  blk <- data.table::as.data.table(blk)                                       # a copy
  blk[, c("start", "end") := .(as.integer(start), as.integer(end))]
  data.table::setorder(blk, gi, start, end)

  g <- blk[, .(n = .N, seqn1 = seqn[1L], nseqn = data.table::uniqueN(seqn)), by = .(gi, gene)]
  too_few <- g[n < min_blocks]
  strad   <- g[n >= min_blocks & nseqn > 1L]
  off     <- g[n >= min_blocks & nseqn == 1L & !seqn1 %chin% chroms]
  cnt <- c(blocks_too_few = nrow(too_few), straddling = nrow(strad),
           off_contig = nrow(off), bad_gaps = 0L)
  drp <- data.table::rbindlist(list(
    data.table::data.table(gene = too_few$gene, reason = "too_few_blocks"),
    data.table::data.table(gene = strad$gene,   reason = "straddling"),
    data.table::data.table(gene = off$gene,     reason = "off_contig")))
  ## A transcript with blocks on two contigs has no span. Looking at the first block's contig only would
  ## keep it, with a span that means nothing.
  if (cnt[["straddling"]] > 0L)
    warning("exonly_features(): dropped ", cnt[["straddling"]], " gene(s) whose chosen transcript",
            " has blocks on more than one contig.", call. = FALSE)
  blk <- blk[gi %in% g[n >= min_blocks & nseqn == 1L & seqn1 %chin% chroms, gi]]
  if (!nrow(blk)) {
    data.table::setattr(empty, "counts", cnt)
    data.table::setattr(empty, "dropped_genes", drp)
    return(empty)
  }

  blk[, k := seq_len(.N), by = gi]
  blk[, nxt := data.table::shift(start, type = "lead"), by = gi]   # NA on each gene's last block
  ex <- blk[, .(gi, gene, seqn, id = paste0("E", k), cls = "exon", start, end)]
  it <- blk[!is.na(nxt), .(gi, gene, seqn, id = paste0("I", k), cls = "intron",
                           start = end + 1L, end = nxt - 1L)]
  out <- rbind(ex, it)
  data.table::setorder(out, gi, start)
  out[, bp := end - start + 1L]

  ## Blocks that touch or overlap give an intron of zero or negative length, and bp is the denominator
  ## of every density: the damage would show up later as Inf, not as an error.
  bad <- unique(out[end < start, gi])
  cnt[["bad_gaps"]] <- length(bad)
  if (length(bad)) {
    drp <- data.table::rbindlist(list(
      drp, data.table::data.table(gene = unique(out[end < start, gene]),
                                  reason = "zero_or_negative_gap")))
    out <- out[!gi %in% bad]
  }
  out[, c("gi") := NULL]
  data.table::setcolorder(out, c("gene", "seqn", "id", "cls", "start", "end", "bp"))
  data.table::setattr(out, "counts", cnt)
  data.table::setattr(out, "dropped_genes", drp)
  out[]
}

## The contigs named by a number or by X, Y, Z or W, with or without "chr", so that it works for any
## species with such names. Patches and alternate contigs are left out because they repeat gene symbols,
## the mitochondrion because its genes have no introns.
.exonly_standard_chroms <- function(seqlevels) {
  sl <- as.character(seqlevels)
  std <- sl[!is.na(sl) & grepl("^(chr)?([0-9]+|[XYZW])$", sl)]
  ## With both conventions in one annotation, one of them will not match the fragment files.
  pre <- grepl("^chr", std)
  if (any(pre) && !all(pre))
    warning("exonly: this annotation mixes contig naming styles (",
            paste(utils::head(std[pre], 3L), collapse = ", "), " and ",
            paste(utils::head(std[!pre], 3L), collapse = ", "),
            "). Normalise its seqlevels before building features, or pass chroms = explicitly: ",
            "whichever convention the fragment files do not use will silently count zero cut ",
            "sites.", call. = FALSE)
  std
}
