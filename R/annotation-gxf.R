## ---- a GTF or GFF3 file, or the GRanges it is read into --------------------------------------------------------------------------

#' @describeIn exonly_annotation A path to a GTF or GFF3 file, read with `rtracklayer::import()`. The `CDS`
#'   lines of a GTF leave out the stop codon, which an `EnsDb` includes. The `stop_codon` lines are therefore
#'   joined to the `CDS`, and blocks that touch or overlap are merged. Without that the last coding block and
#'   the intron beside it would be off by 3 bp in nearly every gene. Only protein-coding transcripts are
#'   kept; a file that does not state the biotype of its transcripts gives a warning.
#' @method exonly_annotation character
#' @export
exonly_annotation.character <- function(x, ...) {
  .exonly_need("rtracklayer")
  if (length(x) != 1L) stop("pass exactly one annotation file path.", call. = FALSE)
  if (!file.exists(x)) stop("annotation file not found: ", x, call. = FALSE)
  .exonly_from_granges(rtracklayer::import(x), paste0("file:", basename(x)), .exonly_gxf_genome(x))
}

#' @describeIn exonly_annotation A `GRanges` as `rtracklayer::import()` reads it from a GTF or GFF3 file, or one put
#'   together in another way with the same columns: `type` (`CDS`, `exon`), and for a GTF `transcript_id`,
#'   `gene_id` or `gene_name`, and `transcript_biotype`. It is treated as the file is.
#' @method exonly_annotation GRanges
#' @export
exonly_annotation.GRanges <- function(x, ...) {
  if (!"type" %in% names(S4Vectors::mcols(x)))
    stop("this GRanges has no column `type` that says which ranges are CDS and which are exons, as ",
         "rtracklayer::import() gives for a GTF or GFF3 file.", call. = FALSE)
  g <- unique(GenomeInfoDb::genome(x)); g <- g[!is.na(g)]
  .exonly_from_granges(x, "GRanges", if (length(g) == 1L) unname(g) else NA_character_)
}

## The blocks of a GTF or GFF3 that has been read: `source` and `genome` are what the object reports.
.exonly_from_granges <- function(gr, source, genome) {
  mc <- names(S4Vectors::mcols(gr))
  d <- data.table::data.table(
    type   = as.character(gr$type),
    seqn   = as.character(GenomeInfoDb::seqnames(gr)),
    strand = as.character(GenomicRanges::strand(gr)),
    start  = as.integer(IRanges::start(gr)),
    end    = as.integer(IRanges::end(gr)))

  ## GTF or GFF3 is decided by the CDS and exon rows: a GFF3 from Ensembl has a transcript_id too, on the
  ## transcript rows only
  part <- d$type %chin% c("CDS", "exon")
  if ("transcript_id" %in% mc && any(!is.na(gr$transcript_id[part]))) {     # GTF
    flavour <- "GTF"
    d[, tx_id := as.character(gr$transcript_id)]
    ## a gene without a symbol is kept under its id, as in the GFF3 branch
    gid <- if ("gene_id" %in% mc) as.character(gr$gene_id) else rep(NA_character_, length(gr))
    sym <- if ("gene_name" %in% mc) as.character(gr$gene_name) else gid
    d[, gene := data.table::fifelse(is.na(sym) | !nzchar(sym), gid, sym)]
    ## transcript_type is GENCODE's name for transcript_biotype; gene_biotype is of the gene and not of the
    ## transcript, so its use gives a warning
    btc <- if ("transcript_biotype" %in% mc) "transcript_biotype"
           else if ("transcript_type" %in% mc) "transcript_type"
           else if ("gene_biotype" %in% mc) "gene_biotype" else NA_character_
    d[, bt := if (is.na(btc)) NA_character_ else as.character(S4Vectors::mcols(gr)[[btc]])]
  } else if ("Parent" %in% mc) {                                            # GFF3
    flavour <- "GFF3"
    ## In GFF3 the CDS and exon rows carry no symbol: CDS -> mRNA (Parent) -> gene (Parent) -> Name. The links
    ## are followed by ID, whatever its prefix ("transcript:", "rna-", none). Gene rows have no parent, and
    ## unlist() drops them: without elementNROWS() every later row would go to the wrong transcript.
    np <- S4Vectors::elementNROWS(gr$Parent)
    if (any(np > 1L))
      stop("this GFF3 has a feature with more than one Parent, so it cannot be assigned to a ",
           "single transcript.", call. = FALSE)
    par <- rep(NA_character_, length(gr))
    par[np == 1L] <- unlist(gr$Parent, use.names = FALSE)
    strip <- function(z) sub("^[^:]+:", "", z)
    id <- if ("ID" %in% mc) as.character(gr$ID) else rep(NA_character_, length(gr))
    nm <- if ("Name" %in% mc) as.character(gr$Name) else id
    bt <- if ("biotype" %in% mc) as.character(gr$biotype) else rep(NA_character_, length(gr))
    btc <- if ("biotype" %in% mc) "biotype" else NA_character_
    istx <- !is.na(id) & id %chin% par[part]
    isg  <- !is.na(id) & id %chin% par[istx]
    tx2g <- data.table::data.table(tx = strip(id[istx]), g = strip(par[istx]), bt = bt[istx])
    g2n <- data.table::data.table(g = strip(id[isg]), gname = nm[isg])
    tx2g <- merge(tx2g, g2n, by = "g", all.x = TRUE)
    tx2g[is.na(gname), gname := g]
    d[, tx_id := strip(par)]
    d <- merge(d, tx2g[, .(tx_id = tx, gene = gname, bt)], by = "tx_id", all.x = TRUE)
  } else {
    stop("cannot tell whether '", source, "' is a GTF (needs a transcript_id attribute) or a GFF3 ",
         "(needs a Parent attribute): neither attribute is present.", call. = FALSE)
  }

  d <- d[!is.na(tx_id) & !is.na(gene) & nzchar(gene)]
  ## Without this filter the immunoglobulin and T-cell-receptor segments and the transcripts subject to
  ## nonsense-mediated decay come in and change the partitions, so leaving it out gives a warning.
  if (any(!is.na(d$bt))) {
    d <- d[!is.na(bt) & bt == "protein_coding"]
    if (identical(btc, "gene_biotype"))
      warning("exonly_annotation(): this GTF has no transcript_biotype/transcript_type attribute, ",
              "so the gene_biotype of its gene was used instead. That keeps the non-coding transcripts of ",
              "coding genes, and one of them can be the transcript that is chosen.", call. = FALSE)
  } else {
    warning("exonly_annotation(): this file carries no transcript_biotype/transcript_type ",
            "attribute (GFF3: no biotype attribute on its transcript rows), so the ",
            "protein_coding filter cannot be applied: immunoglobulin and T-cell-receptor segments and ",
            "transcripts subject to nonsense-mediated decay stay in. Use an annotation that carries the ",
            "attribute if there is one.", call. = FALSE)
  }
  if (!nrow(d))
    stop("no rows are left after the protein_coding filter. Check how this file spells its ",
         "biotype values before suspecting the builder.", call. = FALSE)

  ## The CDS of a GTF without stop_codon rows may lack the stop codon, and nothing in the file says so. The CDS
  ## of a GFF3 from Ensembl includes it, so a GFF3 gives no warning.
  if (identical(flavour, "GTF") && any(d$type == "CDS") && !any(d$type == "stop_codon"))
    warning("exonly_annotation(): no stop_codon features in this file, so the CDS is taken as ",
            "written. If they leave out the stop codon, the last coding exon of every gene is 3 bp short.", call. = FALSE)

  cds <- .exonly_merge_touching(d[type %chin% c("CDS", "stop_codon")])
  exo <- .exonly_merge_touching(d[type == "exon"])

  blocks <- function(what, genes = NULL, tx_ids = NULL)
    .exonly_pick_blocks(if (identical(what, "cds")) cds else exo, genes, tx_ids)
  .exonly_src(source = source, blocks = blocks, exons = nrow(exo) > 0L,
              seqlevels = GenomeInfoDb::seqlevels(gr), genome = genome)
}

## The assembly named in the comment lines at the top of the file, or NA. Ensembl writes `#!genome-build
## GRCm38.p4`, GENCODE a sentence with the name in it.
.exonly_gxf_genome <- function(path) {
  h <- tryCatch(readLines(path, n = 50L, warn = FALSE), error = function(e) character())      # reads .gz too
  h <- paste(h[startsWith(h, "#")], collapse = " "); k <- regmatches(h, regexpr("GRC[a-z][0-9]+|mm[0-9]+|hg[0-9]+|rn[0-9]+", h))
  if (length(k)) k else NA_character_
}

## Union of the ranges of a transcript: a block is a run of rows that touch or overlap. The running maximum of
## `end` is needed because a short range inside a longer one would otherwise start a new block. Only rows with
## no base between them are joined, so an intron of 1 bp survives.
.exonly_merge_touching <- function(d) {
  if (!nrow(d)) return(.exonly_empty_blocks())
  d <- d[, .(tx_id, gene, seqn, strand, start, end)]
  data.table::setorder(d, tx_id, start, end)
  d[, pmax_end := data.table::shift(cummax(end), fill = -1L), by = tx_id]
  d[, grp := cumsum(start > pmax_end + 1L), by = tx_id]
  out <- d[, .(start = min(start), end = max(end)), by = .(tx_id, gene, seqn, strand, grp)]
  .exonly_blocks_ok(out)
}
