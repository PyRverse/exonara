# Exonara 0.1.0rc1 sign-off record

Scope: two-condition exon-versus-other-exon negative binomial tests with
the DEXSeq mean dispersion trend, MAP shrinkage, a one-df likelihood ratio
test and exon-level BH adjustment. The supported behaviour and the
excluded features are listed in the [support matrix](support-matrix.md).
This record prepares a release candidate only. Nothing is tagged or
published; publishing is a separate maintainer decision.

## Prerequisites

| Issue | Merged pull requests | Merge commit | Evidence |
| --- | --- | --- | --- |
| [#1](https://github.com/PyRverse/exonara/issues/1) sparse counts and failed fits | [#9](https://github.com/PyRverse/exonara/pull/9) | [fdb517c](https://github.com/PyRverse/exonara/commit/fdb517cbd1147fc4fef97196e76153e84434c868) | [Sparse boundaries](validation.md#sparse-boundaries), [expected.csv](../reference/sparse/expected.csv), `tests/test_sparse.py` |
| [#2](https://github.com/PyRverse/exonara/issues/2) Pasilla protocol | [#8](https://github.com/PyRverse/exonara/pull/8) | [45b38a0](https://github.com/PyRverse/exonara/commit/45b38a0f4dcc47fae2f6bdd747ee5e42ca1d6db5) | [pasilla-protocol.md](pasilla-protocol.md), [check_pasilla.py](../reference/check_pasilla.py) |
| [#3](https://github.com/PyRverse/exonara/issues/3) Pasilla comparison | [#15](https://github.com/PyRverse/exonara/pull/15) | [d7dde9c](https://github.com/PyRverse/exonara/commit/d7dde9cbdabebca2e47a573ec5a2f96a503d1898) | [report.md](../reference/pasilla/report.md), [report.json](../reference/pasilla/report.json), [Pasilla exon bins](validation.md#pasilla-exon-bins) |
| [#4](https://github.com/PyRverse/exonara/issues/4) shrinkage and FDP under known truth | [#11](https://github.com/PyRverse/exonara/pull/11), [#14](https://github.com/PyRverse/exonara/pull/14) | [5e4a3d3](https://github.com/PyRverse/exonara/commit/5e4a3d3d4fa2516d9bef3ea284e14e12c19d273c), [c097c92](https://github.com/PyRverse/exonara/commit/c097c9255e83b1306637152109fbdf852ea12bbf) | [Simulation README](../reference/simulation/README.md), [results.csv](../reference/simulation/results.csv), [boundary outputs](../reference/simulation/boundary-df4.csv) |
| [#5](https://github.com/PyRverse/exonara/issues/5) installed distributions | [#7](https://github.com/PyRverse/exonara/pull/7) | [d4354f0](https://github.com/PyRverse/exonara/commit/d4354f0dd79b10166270777516e7b31d9a7d1dfc) | `scripts/check_distributions.sh`, `scripts/check_installed.py`, CI artifacts below |
| [#10](https://github.com/PyRverse/exonara/issues/10) dispersion differences | [#12](https://github.com/PyRverse/exonara/pull/12), [#13](https://github.com/PyRverse/exonara/pull/13) | [a4c95c8](https://github.com/PyRverse/exonara/commit/a4c95c8160c1a6a8dbe7e7b97cbace44db57385c), [52433ba](https://github.com/PyRverse/exonara/commit/52433ba47eda5f43bb7190accc267373a8047298) | [Follow-up on #10](../reference/simulation/README.md#follow-up-on-10), [known limitation](support-matrix.md#known-limitations) |

All six issues are closed. No open issue reports an unresolved correctness
problem in the supported scope.

## Discrepancies, failures and exclusions

Every reference was generated with R 4.6.1, DEXSeq 1.58.0 and DESeq2 1.52.0.
Failed gates are kept with their original thresholds.

- **Synthetic fixture.** Fixed and estimated arms are within their
  regression thresholds, with identical missingness and BH decisions
  ([comparison-report.json](../reference/comparison-report.json)).
- **Sparse boundaries.** By design Exonara excludes zero gene counts,
  complete separation and fitted means below 0.5, where DEXSeq reports
  finite results. R has 12 finite tests and four discoveries, Exonara six
  and two. The six shared tests agree at the fixed-dispersion tolerances.
- **Dispersion stress study (#4, #10).** 6 of 24 original seeds (424 bins,
  maximum final difference 0.08043) and 3 of 24 additional seeds (141 bins,
  maximum 0.000304) fail the 1e-6 absolute plus 1e-4 relative dispersion
  budget. No BH decision, outlier flag or fit validity differs. The cause is
  opposite accept or reject decisions on the first raw-dispersion proposal
  near flat objectives, which switches the grid fallback. This is a documented
  limitation with no runtime change. The experimental ridge Fisher solver
  is not adopted.
- **Residual-df boundary.** At residual df 4 all budgets pass and the
  estimated prior variance agrees (R 0.350512, Python 0.350506). At residual
  df 3 one grid decision moves 70 of 72 final dispersions outside the budget
  (maximum 9.25e-5). BH calls and outlier flags agree. The test keeps this as
  a non-strict expected failure.
- **Empirical FDP and power.** These come from the archived per-replicate
  values with 12 replicates per design. The Monte Carlo SE is the sample SD
  divided by √12. Python and R give the same values in every row.

  | Seeds | Samples | Mean FDP ± MCSE | Power ± MCSE |
  | --- | ---: | ---: | ---: |
  | Original | 4 | 0.0417 ± 0.0417 | 0.1667 ± 0.0624 |
  | Original | 6 | 0.0104 ± 0.0104 | 0.4306 ± 0.0490 |
  | Additional | 4 | 0.1193 ± 0.0837 | 0.2361 ± 0.0679 |
  | Additional | 6 | 0.0223 ± 0.0151 | 0.5000 ± 0.0513 |

  The additional four-sample mean FDP is above 0.05, but its MCSE is large.
  The design aligns library size with condition and includes a deterministic
  outlier bin. These figures describe this simulation only; no FDR
  calibration claim is made. The additional-seed rows were computed from
  [holdout-newton.csv](../reference/simulation/holdout-newton.csv) for this
  record.
- **Pasilla (#3).** Both arms fail their frozen budgets. In the fixed arm,
  one p-value near 1 is outside at a near-zero statistic. In the estimated
  arm, 5 dispersions (maximum 2.6e-5), 1 LRT and 1 p-value are outside, and
  the grid fallback decisions disagree on 6 bins. All 25,353 bins are valid
  in both tools. The BH sets are identical: 0 discoveries in the fixed arm
  and 67 in the estimated arm. See the
  [known limitation](support-matrix.md#pasilla-real-data).

The out-of-scope list in the support matrix names the excluded features,
including gene-level inference, other trends and designs, filtering and the
experimental solver.

## Version and archived reports

The version changes from 0.1.0a1 to 0.1.0rc1 in `pyproject.toml`,
`src/exonara/__init__.py`, `NOTICE`, `PROVENANCE.md` and `README.md`. The
Development Status classifier stays Alpha. `reference/pasilla/report.json`
and `report.md` still name 0.1.0a1. They are archived evidence produced by
that package version, and the version is part of the record. The
statistical code is unchanged since those runs; only the version string and
two comments differ. Regenerating them would alter hashed evidence without
changing a result, so they are left as they are. The same applies to the
other archived CSV and JSON reports.

## Tested revision and checks

The sign-off branch is based on `main` at
[d7dde9c](https://github.com/PyRverse/exonara/commit/d7dde9cbdabebca2e47a573ec5a2f96a503d1898).
Apart from the version string and two comments, its runtime code is
identical to that commit. The pull request records the exact head.

Hosted CI on main d7dde9c ([run 50076781692](https://github.com/PyRverse/exonara/actions/runs/50076781692))
passed `test (3.11)` and `test (3.13)`. Its `installed-3.11` and
`installed-3.13` artifacts record clean wheel and source installs that
passed `pip check` and the quickstart checks:

| Job | NumPy | SciPy | pandas | Result |
| --- | --- | --- | --- | --- |
| 3.11 | 2.4.6 | 1.17.1 | 3.1.2 | wheel and sdist passed |
| 3.11 minimum | 1.26.0 | 1.11.0 | 2.1.0 | wheel and sdist passed |
| 3.13 | 2.5.5 | 1.18.1 | 3.1.2 | wheel and sdist passed |

That run verified 65 source and 9 wheel files for 0.1.0a1.

Local checks on the sign-off branch ran on Linux x86-64 with Python 3.11.18,
NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2, pytest 9.2.0, Ruff 0.17.6, build
1.6.1 and hatchling 1.33.0, with `OPENBLAS_NUM_THREADS=1`:

```sh
python -m pytest -q
python -m ruff check .
python -m ruff format --check .
python examples/quickstart.py
python -m build --no-isolation
python scripts/check_distributions.py
bash scripts/check_distributions.sh
python reference/compare.py   # in a disposable copy
```

`bash scripts/check_distributions.sh` installed
`exonara-0.1.0rc1-py3-none-any.whl` and `exonara-0.1.0rc1.tar.gz` into fresh
virtual environments outside the checkout, using local wheels with NumPy
2.4.6, SciPy 1.17.1 and pandas 3.1.2. Both installs passed `pip check` and
the quickstart checks against the DEXSeq fixture. `scripts/check_distributions.py`
verified 67 source and 9 wheel files. `python -m pytest -q` gave 54 passed
and 1 expected failure (residual df 3). `reference/compare.py` exited 0 with
unchanged missingness and BH decisions; it differed from the committed
report only at round-off level (about 1e-12 relative). The pull request's CI
repeats this on 3.11, 3.13 and the minimum dependencies.

## Review policy

The rule on `main` requires pull requests and resolved review threads but
**zero approving reviews**. The maintainer self-merges. The prerequisite pull
requests were merged without a submitted review. This sign-off does not
claim independent statistical or domain review or approval. The maintainer's
merge of the pull request that closes #6 is the approval of record.
