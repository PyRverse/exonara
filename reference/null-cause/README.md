# Why real data give more false calls than simulated data

Protocol written on 2026-12-23, before any of the analyses below was run. It follows
[null-real](../null-real/report-2026-12-23.md): on random splits of 76 normal skin samples
(recount2, SRP035988, 1,000 genes, 24,026 bins), the defaults made a false exon call at
padj < 0.05 in 83% of 3 against 3 and 57% of 5 against 5 splits. Simulated null data
([null](../null/report-2026-12-23.md), 600 bins) gave 30% and 23%. This study asks why, and
whether anything brings the rate near 5%. It is a study: no default and no runtime code is
changed. Anything decided after seeing results is marked *exploratory*.

## Measures

For each data set, size and setting:

- **rate**: the share of splits with at least one call at padj < 0.05, with a 95% Wilson
  interval. Splits share samples, so the intervals are too narrow;
- the mean number of calls per split;
- **tail ratio**: over all tested bins of all splits, the number of p-values below 1e-4
  divided by the number expected under a uniform distribution. The tail ratio describes
  calibration of single bins; the rate also depends on how many bins are tested and on how
  calls cluster within splits.

A setting is "near 5%" if its rate is at most 10% at both sizes. Sizes are 3 against 3 and
5 against 5, as before. Unless said otherwise, the splits and seeds are those of null-real
(`run.py`, seed 1000 × size + number), 100 of each size.

## Data

- **S**: the null-real table, recount2 coverage divided by 79, 76 donors, 1,000 genes.
- **R**: the same study re-counted. 20 of the 76 runs are drawn with seed 20261224. The
  first 5 million reads of each FASTQ file (ENA) are aligned with STAR 2.7.11b to GRCh38
  (primary chromosomes) with GENCODE 50, keeping uniquely aligned reads. Bins come from
  `flatten_annotation` of GENCODE 50. From the same alignments two tables are made:
  **R-counts**, integer read counts from `dexseq_count.py` (HTSeq 2.1.2, `-s no`), and
  **R-coverage**, base coverage of each bin from `samtools bedcov -j` divided by the read
  length and rounded, as recount2 does.
- **C**: technical replicates of one RNA. SEQC/MAQC-III sample A (Universal Human Reference
  RNA, SRP025982): libraries 1 to 4 from each of five Illumina sites (AGR, BGI, CNL, MAY,
  NVS), 20 libraries. Read 1 of the first lane of each library, at most 5 million reads,
  processed exactly as R, giving **C-counts** and **C-coverage**. The site is known.

For R and C, genes are chosen with the null-real rule on the counts table (two or more
bins, no bin shared with another gene, at least 10 reads per sample on average), and 1,000
are drawn with seed 20261223, or all of them if fewer. Both tables of a set use the same
genes and splits. Splits are 100 per size from the 20 samples, with the null-real seeds.

## Questions and analyses

**Q0. Is it the number of tests?** The simulation tested 600 bins, S 24,026. If small
p-values are too frequent by a fixed factor, more bins give more splits with a call.

- S with only 25 genes, drawn per split (seed 50000 + 1000 × size + number); about 600 bins.
- Simulated negative binomial counts with S's shape: the bin means of S (all 76 samples)
  and three kinds of dispersion: (i) the fitted trend of all 76 samples; (ii) that trend
  times log-normal noise with standard deviation 0.5, as in null; (iii) the raw dispersion
  of each bin from all 76 samples. Samples are independent and get the size factors of
  the drawn split. 100 sets per size and kind, seeds 70000 + 1000 × size + number.

Judged: if (i) or (ii) gives a rate close to S, the gap to the old simulation is the number
of tests. The step from (ii) to (iii) is the effect of bins with unusual dispersion, and
the step from (iii) to S is what independent negative binomial counts cannot explain
(samples that differ in many bins at once, or tails heavier than the negative binomial).

**Q1. Is it the input?** R-counts against R-coverage on the same splits. In S, the share
of calls among bins shorter than the read length against their share among tested bins.
Judged: if both tables of R give rates whose intervals overlap and differ by less than 15
percentage points, the input is not a main cause.

**Q2. Is it the donors?** C against R (same pipeline, both tables). In S, covariates:

- *oracle factors*: the first 1, 2, 3 and 5 principal components of exon usage of all 76
  samples (log share of the gene, bins with mean > 50, of all usable genes), as numeric
  covariates. A real study cannot know these; they show what measuring the hidden factor
  would do;
- *sex*: inferred from XIST and RPS4Y1 in recount2, as a covariate where both groups
  together hold both sexes and the design has full rank. Splits where it cannot enter are
  counted and tested with the defaults;
- *estimated factors*: from the samples of the split only. Usage as above over the tested
  genes, group means removed, then the first k right singular vectors as covariates: k = 1
  for 3 against 3, k = 1 and 2 for 5 against 5. These are orthogonal to the groups.

In C, the site as covariate where the design allows it. Cost: estimated factors with k = 1
and k = 2 on Pasilla and HNRNPC (`costdata` of null-real), calls at padj < 0.05.
Judged: a lower rate with oracle factors shows that hidden sample factors cause calls.
A rate in C near the simulation and far below R shows that donors, not the method or the
input, cause the excess.

**Q3. Is it the dispersion?** In S, the same splits with supplied dispersions:
(a) the larger of the raw and the shrunken dispersion of the split; (b) the raw dispersion
of the split, limited to the allowed range; (c) the raw dispersion of each bin from all 76
samples (an oracle). Also: the share of calls in bins whose 76-sample raw dispersion is more
than 4 times the trend, against the share of such bins among tested bins.
Judged: if (c) brings the rate near 5%, the per-bin dispersion estimate is the cause; if not,
the negative binomial with a correct dispersion does not describe these data.

**Q4. Other features.** In S, over all default calls: how many genes hold half of the calls,
the share on chromosomes X and Y, the calls by decile of mean count, and how often the same
bin is called in several splits. For the first 20 splits of each size: a call is
*driven by one sample* if leaving out one sample, with the dispersions of the split held
fixed, raises its p-value above 1e-3.

**DEXSeq.** DEXSeq 1.58.0 with its defaults on the first 10 splits of each size of
R-counts and C-counts, and with the best remedy of Q2 or Q3 if it can be set in DEXSeq.
Calls at 0.05 are compared with Exonara's.

## Limits known before the runs

The R and C sets have only 20 samples and 5 million reads, so they have less power than S
and their rates are not directly comparable with S. C is one commercial RNA pool, sequenced
at different sites; its replicates differ less than any biological replicates. One tissue.
