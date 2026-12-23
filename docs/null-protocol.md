# Protocol for the false-positive study

Written on 2026-12-23, before any of these data sets were tested. It repeats and enlarges
the pilot of 0.1.0rc2 ([small studies](support-matrix.md#small-studies)) with the current
core.

## Data

500 simulated data sets for each of 2 against 2, 3 against 3 and 5 against 5 samples, from
[simulate.py](../reference/null/simulate.py). Seeds are 1 to 500 plus 1,000 times the group
size. Each set has 100 genes of 6 bins.

- Gene levels are log-normal with a median of 90 reads per bin; bins within a gene vary
  with a log standard deviation of 1. Library sizes vary between 0.7 and 1.4.
- Counts are negative binomial. The dispersion is `0.04 + 0.5 / mean`, times log-normal
  noise with a log standard deviation of 0.5 for each bin.
- In half of the genes the whole gene is 1.8 times as strong in the second group.
- **No exon changes its share of the gene.** Every call is a false positive.

The counts follow the model of the test exactly. Real data do not, so real studies can be
worse.

## Runs

Each set is tested with the defaults, and with `fit_type="mean"` and
`independent_filtering=False`. DEXSeq 1.58.0 tests the first 50 sets of each size with its
defaults. A run that stops with an error is counted and reported.

## What is reported

For each size and setting:

- the share of data sets with at least one adjusted p-value below 0.05, and below 0.1.
  Without real changes every call is false, so this share is the false discovery rate. It
  should be at most 5% and 10%;
- the same for gene q-values;
- the mean and largest number of false calls, and the share of p-values below 0.05.

Shares of data sets get a 95% Wilson interval. **If the whole interval lies above the
nominal level, the setting is reported as making too many false calls.** There is no limit
that the software has to pass, because the aim is to measure the method, not to match R.

On the sets that DEXSeq tested, both programs should call the same bins at 0.05 and 0.1.
Every data set where they differ is counted and listed.
