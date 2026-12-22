# Release record for 0.1.0rc2

The first version prepared for PyPI. Scope and statistical code are the same as in
[0.1.0rc1](release-0.1.0rc1.md), which holds the full evidence and was not published.

## Changes since 0.1.0rc1

- A [trace of the dispersion search](../reference/search/README.md) (#17) explains most
  known differences from DEXSeq. The runtime is unchanged.
- macOS arm64 showed that a rounding-dependent search decision can differ between
  platforms. See the [known limitations](support-matrix.md#known-limitations).
- Packaging metadata, a self-contained README example and platform tests.

## Checks

CI must pass on the release commit before it is tagged:

- the test suite, Ruff and both archives in clean environments, with current and
  minimum dependencies (Linux x86-64);
- one built wheel on Linux, macOS and Windows with Python 3.11 to 3.14;
- the first README example, run as a user would.

Comparisons with R were run on Linux x86-64 only.

## Review

The maintainer reviewed and merged this release. No independent statistical
review has taken place.
