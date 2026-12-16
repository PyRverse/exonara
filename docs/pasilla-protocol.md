# Two-condition Pasilla exon-bin protocol

Review this plan before running DEXSeq or Exonara. Use the [GSE18508](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18508)
Drosophila cell experiment of Brooks et al. and the prepared counts in
[pasilla 1.40.0](https://bioconductor.org/packages/3.23/data/experiment/html/pasilla.html).
The package declares LGPL. Respect the [GEO terms](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
and retain attribution to the authors. Keep all data external.

## Reproducible input check

```sh
work=$(mktemp -d)
curl -fL https://bioconductor.org/packages/3.23/data/experiment/src/contrib/pasilla_1.40.0.tar.gz -o "$work/pasilla.tar.gz"
python reference/check_pasilla.py "$work/pasilla.tar.gz" "$work/input"
```

The checker verifies archive SHA-256
`75122d45eb2c415d3e94d1b9bc9e4f6978c4504ef7e70f6bfeccb20547cb3db5`.
See the bundled create_objects vignette for TopHat alignment and DEXSeq
counting on BDGP5.25, Ensembl release 62. Use the integer exon counts from
each library's text file, without length or library normalization. Keep
untreated3fb, untreated4fb, treated2fb and treated3fb in this order. The
first two independent biological samples are controls (0), the last two
are knockdown (1). All use paired-end sequencing with two lanes per library.
Exclude the three single-read libraries to hold layout fixed. Lanes and
mates do not add biological replicates. Unrecorded batch effects may remain.

Require identical unique row labels and nonnegative signed 32-bit counts.
Of 70,467 rows, keep the 67,048 single FlyBase gene and bin IDs, excluding
summary rows and combined genes. Map by the prefix before the colon. Require
at least ten counts in each library (26,753 bins), then at least two retained
bins per gene. Preserve order. Expect 25,353 bins across 5,222 genes by four
libraries. For every bin verify that the sum of all other retained bins in
its gene is positive and representable. Both implementations must use these
same denominators. The filter limits coverage of rare and absent bins.

## Frozen comparison

Use R 4.6.1, DEXSeq 1.58.0 and DESeq2 1.52.0. Use the default median ratio
size factors on the retained bins. Fit this versus other counts with sample
and exon terms (rank five), adding condition by exon (rank six) for a
one-df negative binomial likelihood ratio test. Eight observations give two
residual df. Compare fixed dispersion 0.2 and a separate estimated arm with
Cox–Reid raw estimates, mean trend and explicit log dispersion prior variance
0.25 for MAP shrinkage in **both** tools. Keep dispersion outliers. Skip the
low-df Monte Carlo estimator. Record warnings and exact software revisions.

Match IDs, status, outlier flags and missingness. Retain every failed fit in
the report, including fitted means below 0.5. Disable independent filtering
and Cook's cutoff. Apply BH to all finite p-values separately per arm and
require identical rejection sets at adjusted p < 0.05. List any differences.
Use the synthetic test budgets, absolute plus relative to R.

| Endpoint | Fixed | Estimated |
| --- | --- | --- |
| Size factor | 1e-12 + 1e-12 relative | same |
| Dispersion | exact | 1e-6 + 1e-4 relative |
| LRT | 1e-6 + 1e-5 relative | 1e-4 + 1e-4 relative |
| p-value | 2e-6 + 1e-5 relative | 3e-6 + 1e-4 relative |
| BH | 1e-5 + 1e-4 relative | same |

Report discovery totals even if zero, and separate numerical disagreements
from unsupported cases. Do not expand these claims to gene-level FDR.
