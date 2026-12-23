# Protocol for Bioconductor 3.24 and more real data

Written on 2026-12-23, before any of these comparisons was run. It says what is compared,
with which limits, and what counts as a failure. The general rules are in
[acceptance.md](acceptance.md). A failed limit is reported as failed and is not changed
afterwards. The data sets were chosen from their descriptions and sample tables only.

The reference version of Exonara stays DEXSeq 1.58.0.

## 1. Bioconductor 3.24

R 4.6.1 with DEXSeq 1.60.0 and DESeq2 1.54.2, and their Bioconductor packages from 3.24.
The same scripts, data and limits as in the [core protocol](core-protocol.md) and in the
sections on fold changes and readers of the [output protocol](output-protocol.md):

- the full Pasilla table, with and without the library type, and its fold changes;
- the eight synthetic sets with 20 reordered R runs each, their fold changes, and the test
  data of the second optimizer;
- `DEXSeqDataSetFromHTSeq` on the seven Pasilla count files and on the same files with
  quoted names, as HTSeq 2 writes them.

The limits that failed with 3.23 are expected to fail again. They are reported as failed. We
also list every bin whose tested state, missing adjusted p-value or call at 0.1 or 0.05
differs between the two DEXSeq versions, with its cause. That list has no limit.

## 2. Second real data sets

**HNRNPC, from BAM files.** Human HeLa cells, four control and four HNRNPC knockdown
runs, paired reads (E-MTAB-1147, Zarnack and others, 2013), aligned by TopHat2 and cut to
chromosome 14 in RNAseqData.HNRNPC.bam.chr14 0.52.0. The annotation is chromosome 14 of GENCODE
19.

*Correction, made before any run:* the archive's sample table shows that the four control
runs are only two cultures, each sequenced on two lanes. The set is therefore compared
twice. `hnrnpc` adds up the lanes, 2 control against 4 knockdown cultures, which is the
right analysis. `hnrnpc-runs` takes the 8 runs as samples. That is a test of the
programs only, because lanes are not replicates and its p-values mean nothing. With only two
control cultures, only the parathyroid set below has three or more samples in each group.

1. Exonara and DEXSeq's script each make the bins from the GTF file.
2. `dexseq_count.py` (HTSeq 2.1.2, `-f bam -r pos -p yes -s no`) counts the reads with both.
3. `read_htseq` and `DEXSeqDataSetFromHTSeq` read the files.
4. Both programs test control against knockdown and give fold changes.

**Parathyroid, with a blocking factor.** Human primary cultures of parathyroid tumours from
four patients (GSE37211, Haglund and others, 2012), with the exon counts of the whole
genome from parathyroidSE 1.46.0. Runs of the same culture are added up. Two comparisons at 48 hours,
each with four treated against four control cultures and the patient as covariate: DPN
against control and OHT against control. The counts are written as one file per sample
with a flattened annotation, and both programs start from those files. There are no BAM files
in this package, so the counting is not repeated.

`hnrnpc-featurecounts` holds the same reads counted by featureCounts, with lanes added up
(section 3).

HNRNPC is compared with DEXSeq 1.58.0 and 1.60.0. *Changed after the first R run on HNRNPC,
before any comparison with Python:* DEXSeq needs more than three minutes for one run of HNRNPC,
so only `hnrnpc` is reordered 20 times. The two others must meet the stricter 1% limit.
Parathyroid has 430,000 bins with reads. DEXSeq 1.60.0 runs only DPN there, without fold
changes. *Shortened later, before any comparison with Python on this set:* DEXSeq 1.58.0 needed
3.6 hours for DPN. OHT and the run of DPN with 1.60.0 were therefore left out. By then
the two versions had given identical files on every other data set. Limits:

| Step | Limit |
| --- | --- |
| Bins, positions and transcripts from the GTF file | identical, as in section 3 |
| Counts of each bin, from files to tables | identical |
| Steps from R's own values | as in the core protocol |
| Tested bins, missing adjusted p-values, calls at 0.1 and 0.05, genes at 0.1 | identical |
| Raw dispersions outside 1e-6 + 1e-4 relative | `hnrnpc`: the larger of 1% and R's worst of 20 orderings. Others: 1% |
| Fold changes from R's dispersions, and from counts | as in the output protocol |

Every bin or gene that is called by only one program is listed with its values and cause.

## 3. Annotations and featureCounts

`flatten_annotation` against `dexseq_prepare_annotation.py` of DEXSeq 1.58.0 with HTSeq 2.1.2,
on two files exactly as published: Ensembl release 116 (`Homo_sapiens.GRCh38.116.gtf.gz`) and
GENCODE 50 (`gencode.v50.annotation.gtf.gz`). With and without joined genes, the
set of bins must be identical: chromosome, start, end, strand, genes, bin number and
transcripts. If one program refuses a file, the other must refuse it too. A refusal by
Exonara of a file that DEXSeq's script accepts is a failure. The order of lines and names is
reported and not judged.

featureCounts 2.1.1 (Subread) counts the eight HNRNPC files with Exonara's bins.
`read_featurecounts`, with and without the annotation, must give every bin the count that
stands at its position in the file. The table is also read by R alone, and DEXSeq and Exonara
must agree on it as in section 2.

## 4. False calls in real data

**Data.** Normal human skin from many donors (SRP035988, GSE54456, Li and others, 2014), with
the exon counts of recount2, version 2. recount2 gives the read coverage added up over each exon,
which is divided by the read length of 79 and rounded. These are therefore not counts of
dexseq_count.py: a read that covers two bins is shared between them. Used are normal samples
with 79-base reads and at least 20 million mapped reads, one run per donor sample.

A random 1,000 genes (seed 20261223) are drawn once from all genes that have two or more bins,
share no position with another gene and have at least 10 reads per sample on average. To see
the numbers for a whole study, the first 10 splits of each size are also tested with
all of these genes, with the defaults only. *Changed before any run:* the first version said
3,000 genes, which are 71,321 bins and too slow for 200 splits with every remedy.

**Splits.** 100 random splits each of 3 against 3 and 5 against 5 samples, with seeds
1,000 × size + number. The two groups come from the same condition, so every call is
false. Splits share donors, so they are not independent of each other. The 95% intervals
are therefore too narrow, and the report must say so. A random split can also be uneven in
sex, age or batch, as in a real study without a blocking factor.

**Reported** for each size: the share of splits with at least one false exon call and
with a false gene at 0.05 and 0.1, the mean, median and largest number of false calls, and
the share of p-values below 0.05. DEXSeq 1.58.0 with its defaults tests the first 20
splits of each size. Every split where the two programs call different bins is listed.
There is no limit to pass, because the aim is to measure the method.

**Remedies** that DEXSeq users apply, all measured on the same splits, none tuned:

- a stricter level: adjusted p-value below 0.01 and below 0.001;
- a count filter before the test: only bins with at least 10 reads in at least as many
  samples as the smaller group;
- a gene step first: genes with a q-value below 0.05, then Holm's rule within each
  gene at the level 0.05 × genes found / genes tested;
- an effect size as well: adjusted p-value below 0.05 and a fold change of at least 2;
- the mean trend without independent filtering, as in the simulated study.

To show what a remedy costs, the number of calls that each leaves is given for Pasilla and
HNRNPC. No default is changed.
