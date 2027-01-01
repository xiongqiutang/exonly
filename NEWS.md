# exonly 0.99.1

* `exonly_annotation()` takes a `GRanges`, as `rtracklayer::import()` reads it from a GTF or GFF3 file.
* `exonly_example()` no longer sets the seed of the session. Its synthetic data are others than those of 0.99.0.
* The vignette has an introduction, the related packages, and a section on the use with other Bioconductor packages.
* On a Mac without XQuartz, a PDF that cannot be written is reported as such.
* The README and the help page link to the tutorial on GitHub. Installing from GitHub does not build it.

# exonly 0.99.0

First public version.

* `exonly_run()`: from two fragment files and an annotation to the tables, the figures and the report, in one call.
* `exonly_screen_transgene()` and `exonly_screen_knockout()`: screens of all genes for a cDNA transgene and for a deletion.
* `exonly_gene_report()`: the cut sites of one gene, described on a page.
* `exonly_example()`: a small synthetic data set to try all of it on.
