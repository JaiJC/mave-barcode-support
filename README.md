# How many barcodes a variant needs before its MPRA effect is reproducible

**Question.** The saturation mutagenesis resource covers 21 disease-associated promoters and
enhancers and is offered, in the paper's own words, as a standard dataset for developing
predictors of noncoding variant effects. A label is only as good as its barcode support, and in
the deposited assignment maps the median number of barcodes per variant ranges from 1 to 725
across elements. I measured how replicate agreement for a variant's effect grows with barcode
support, then asked how much of the resource sits below that level.

**Their paper.** Kircher M, Xiong C, Martin B, Schubach M, Inoue F, Bell RJA, Costello JF,
Shendure J, Ahituv N. Saturation mutagenesis of disease-associated regulatory elements. *Nature
Communications* 10:3583 (2019). DOI 10.1038/s41467-019-11526-w. GEO GSE126550.

**Data.** From https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3604nnn/, kept in `data/`:
barcode-to-variant maps for all 21 elements (`*.variants.txt.gz`), and for the LDLR promoter the
barcode and UMI counts for three DNA and three RNA replicates (`GSM3604218` to `GSM3604223`). The
other elements' count files were left out to keep the download small; the LDLR set is 127 MB.

**How to run.**

    pip install numpy pandas scipy
    cd project && python3 script.py

About half a minute on two CPU cores once the data is in place. Writes `result.txt`.

**Method.** A barcode counts toward a variant only if it carries exactly one single-nucleotide
substitution and has at least 10 DNA reads in that replicate. A variant's effect in a replicate is
log2 of its summed RNA over summed DNA, minus the same quantity computed over all barcodes that
carry no variant, which is the wild-type reference in that replicate. Agreement is the mean
Spearman over the three replicate pairs, computed inside bins of barcode support.

**Reproduction.** Summing single-substitution variants over the 21 assignment maps gives 26,457,
against the paper's statement of over 30,000 mutations, which also counts deletions. I take that as
a match on the cohort, not as a discrepancy.

**Honest limits.**

- The replicate effect here is a plain log ratio with a shared wild-type reference. The paper uses
  a proper per-barcode regression, so the absolute agreement numbers would move with a better
  estimator, though the ordering across barcode bins would not.
- Only 911 LDLR variants survive the requirement of 10 DNA reads per barcode in all three
  replicates, so the bins hold between 71 and 212 variants each and the rho values are noisy at the
  edges.
- Agreement grows with barcode count partly because a well-covered variant is averaged over more
  measurements. That is the point rather than a confound, but it means the curve is an argument for
  weighting labels, not evidence that low-support variants are wrong.
- One element. Whether the same curve holds for an enhancer with weaker activity than the LDLR
  promoter is exactly what I would check next.

**Note on the data files.** The 183 MB of GEO downloads are not inside the attached zip. Recreate `project/data/` and fetch the barcode maps and the six LDLR count files from https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3604nnn/ as listed at the top of script.py.
