# exonly

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25857672.svg)](https://doi.org/10.5281/zenodo.25857672)

Which gene is genetically modified in this sample? `exonly` answers from ATAC data alone.

A cDNA transgene has no introns, so it adds Tn5 cut sites to the exons of the gene it carries and not to its introns.
A knockout removes the cut sites of the exons that are deleted. `exonly` measures both with the **exon:intron cut-site
odds ratio** between a sample and a control, screens all genes without being told which one to look at, and writes the
tables, the figures and a report.

![The first pages of the two reports, on synthetic data](man/figures/reports.png)

*The first pages of the two reports, on the synthetic data of `exonly_example()`.*

## Installation

R 4.4 or later.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("xiongqiutang/exonly", dependencies = TRUE)
```

`dependencies = TRUE` also installs what is needed only for some inputs, such as `rtracklayer` for GTF files.

## Use

```r
library(exonly)

# try it on a small synthetic data set
ex <- exonly_example()
exonly_run(ex$control, ex$transgenic, ex$annotation, "transgene", dir = "out_example")

# your own data: control first, then the test sample
exonly_run("wt_fragments.tsv.gz", "tg_fragments.tsv.gz", "GRCm38.gtf", "transgene", dir = "out")
exonly_run("wt_fragments.tsv.gz", "ko_fragments.tsv.gz", "GRCm38.gtf", "knockout", dir = "out_ko")
```

It takes

- two fragment files, compressed with `bgzip` and indexed with `tabix`, as Cell Ranger ATAC writes them;
- an annotation of the genome the reads were aligned to: a GTF or GFF3 file, a `GRanges`, an `EnsDb` or a `TxDb`;
- optionally the barcodes of the cells to count: `exonly_fragments(file, barcodes = cells)`.

Counting takes a few minutes for a file of a few gigabytes. The counts are kept in `counts.rds`, and everything after
them takes seconds.

To look at one gene, `exonly_gene_report()` describes its cut sites, exon by exon, on a page.

The [tutorial](https://github.com/xiongqiutang/exonly/blob/main/vignettes/exonly-method.Rmd) goes through both
screens step by step.

## What it can and cannot find

| | Found | Not found |
|---|---|---|
| Transgene | a cDNA of the same species, present in the cells as DNA | a cDNA of another species, a construct with the introns in it, a gene with a single exon |
| Knockout | a deletion that takes a coding exon, or the DNA close to one, in more than half of the cells | point mutations, frameshifts, deletions outside the coding exons, deletions in a minority of the cells |

Two samples that differ much in cell type or cell state are reported as not comparable, and then the absence of a transgene
call means nothing. A call is a finding to confirm, for example by PCR.

## Citation

Xiong Q (2027). *exonly: Detect cDNA Transgenes and Exon Deletions from ATAC Cut Sites*. R package. Zenodo.
<https://doi.org/10.5281/zenodo.25857672>

This DOI stands for all versions. Each version also has its own: 0.99.1 is
[10.5281/zenodo.25859527](https://doi.org/10.5281/zenodo.25859527), 0.99.0 is
[10.5281/zenodo.25857673](https://doi.org/10.5281/zenodo.25857673).
In R, `citation("exonly")`. A manuscript that describes the method is in preparation.

## Questions and problems

Please open an [issue](https://github.com/xiongqiutang/exonly/issues).

## License

MIT
