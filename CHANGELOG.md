# Changelog

## 0.2.0rc1 (not yet released)

See [the release page](docs/release-0.2.0rc1.md) for the evidence and the known failures.

**Results change.** The defaults are now DEXSeq's. Use
`fit_type="mean", independent_filtering=False` for the settings of 0.1.0rc2; the bins
listed under "Tested bins" are tested in either case.

### Changed

- Dispersion trend: DEXSeq's parametric trend is the default. If it cannot be fitted, a
  `RuntimeWarning` is given and the mean trend is used. DEXSeq uses a local regression in
  that case.
- Tested bins: every bin that DEXSeq tests is tested. Bins with no reads in one group,
  with low fitted means, or in genes with no reads in one sample were left out before.
  They now have results, count towards the trend, and are marked in `status` as
  `zero_group`, `low_fitted_mean` and `zero_gene_sample`. The first two replace
  `condition_boundary` and `fitted_mean_below_supported_floor`.
- Independent filtering is on, tuned for `alpha=0.1`. Filtered bins have a p-value but no
  `padj`.
- Designs with 1 to 3 residual degrees of freedom no longer need `prior_variance`. It is
  estimated as in DESeq2.
- A fit that does not converge is repeated with a second optimizer, as in DESeq2. If that
  fails too, the result is kept and marked `fit_not_converged`. The same mark is given to a
  fit that ends short of its optimum and to a clearly negative statistic.
- Exons are fitted in batches instead of one at a time. The full Pasilla table takes
  about a minute.

### Added

- DEXSeq's exon fold changes: `log2_fold_change` in the result table, and
  `estimate_fold_changes` for the usage in each group, other reference groups and other
  variables. `log2_usage_odds_ratio` stays. It is a different quantity. Bins without reads in
  a group are [treated differently](docs/acceptance.md#fold-changes) than in DEXSeq.
- `flatten_annotation` and `python -m exonara.annotation`: DEXSeq's counting bins from an
  Ensembl or GENCODE GTF file. `read_annotation` reads such files.
- `read_htseq` and `read_featurecounts` for count files, with errors for truncated, mixed or
  reordered files.
- `plot_deu`, the gene figure of `plotDEXSeq`. It needs matplotlib: `exonara[plot]`.
- `DEUResult` keeps the counts and the condition.
- A [tutorial](docs/tutorial.md) from count files to the figure.
- `condition` may be text or categories with two or more groups, and `reference` names
  the reference group.
- `covariates`, a sample table of variables with their own effect on every exon. Numeric
  ones are centered and scaled, which DEXSeq leaves to the user.
- `gene_qvalues` in the result, as DEXSeq's `perGeneQValue`.
- Comparisons with DEXSeq on [eight synthetic data sets](reference/core/report.md) and
  the [full Pasilla table](reference/core/pasilla-report.md).

### Documentation

- Errors for mismatched sample or exon labels name the first few labels. Tests
  confirm that shuffled inputs are matched by label.
- New pages: [how results are judged against R](docs/acceptance.md) and
  [coming from DEXSeq in R](docs/coming-from-r.md).
- A [study of 1,500 simulated data sets](reference/null/report-2026-12-23.md) without real
  changes. With 5 against 5 samples or fewer, 23% to 30% have a false call at 0.05 instead of
  5%, as in DEXSeq. The README and support matrix warn about it.
- [200 random splits of real skin samples](reference/null-real/report-2026-12-23.md): false calls are
  far more common there than in the simulation.
- [Two more real data sets](reference/real/report-2026-12-23.md), the unmodified human annotations of
  Ensembl 116 and GENCODE 50, and a real run of featureCounts, all compared with DEXSeq's results.
- [Comparison with DEXSeq 1.60.0](reference/bioc-3.24/report-2026-12-23.md) of Bioconductor 3.24. The
  reference version is still 1.58.0.
- The Pasilla dispersion differences in 0.1.0rc2 are listed as real differences. They are
  larger than DEXSeq's own variation when samples are reordered. Simulated seed 86101 was
  thought to be another, but DEXSeq differs from itself by as much on that data.

## 0.1.0rc2

Packaging metadata, platform tests and a self-contained README example.
No statistical code changed. See [docs/release-0.1.0rc2.md](docs/release-0.1.0rc2.md).

## 0.1.0rc1 (not published)

Release candidate for two-condition exon-versus-other-exon negative
binomial tests with mean-trend dispersion shrinkage and BH adjustment.
Not tagged or published. See [the sign-off record](docs/release-0.1.0rc1.md).

### Evidence

- Sparse boundaries and failed fits are checked against DEXSeq through BH
  (#1, PR #9).
- The Pasilla exon-bin protocol is prespecified (#2, PR #8) and the
  comparison is archived as JSON and Markdown (#3, PR #15).
- A dispersion stress study with empirical FDP and power, and a residual-df
  boundary regression (#4, PRs #11 and #14).
- Wheel and source archives are installed in clean environments and run the
  quickstart in CI (#5, PR #7).
- Raw-dispersion grid decisions are traced and replayed, and an experimental
  ridge Fisher solver is evaluated on additional seeds without being adopted
  (#10, PRs #12 and #13).
- Every raw dispersion search is traced beside DESeq2 on the simulations and
  Pasilla. Opposite grid fallback choices explain nearly all failed simulated
  bins, and the alternation limit the largest Pasilla failures (#17). The runtime is unchanged.

### Documentation

- Known limitations for estimated dispersions in simulations and on Pasilla.
- An explicit list of features outside the release scope.
- Provenance and notices for the Pasilla data, which are not redistributed.

### Changed

- Version 0.1.0a1 to 0.1.0rc1. No change to the statistical runtime. The
  Development Status classifier stays Alpha.

## 0.1.0a1

Initial research alpha validated against a synthetic DEXSeq fixture.
