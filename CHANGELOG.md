# Changelog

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
