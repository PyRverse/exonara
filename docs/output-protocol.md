# Protocol for fold changes and annotation tools

This plan was written before the Python results were compared with R. It says what is
compared, with which limits, and what counts as a failure. The general rules are in
[acceptance.md](acceptance.md). A failed limit is reported as failed and is not changed
afterwards.

R 4.6.1, DEXSeq 1.58.0, DESeq2 1.52.0 and statmod 1.5.3.

## Exon fold changes

DEXSeq stops its negative-binomial fits early (`tol = 0.01`), and it gives a bin without
reads in one group an arbitrary fold change of about 2^-20 to 2^20 that depends on where
the fit stopped. That number also shifts the other bins of the gene. We found both by
running R alone. The comparison therefore uses three runs of `estimateExonFoldChanges`,
all from DEXSeq's own dispersions ([fit.R](../reference/fold_changes/fit.R)):

- **shipped**: DEXSeq as it is;
- **converged**: DEXSeq's own code with `tol = 1e-12`;
- **limit**: converged, with every bin that has no reads in some group left out of its
  gene. This is what DEXSeq's formula tends to when the count of such a bin goes to zero.

Data: the committed sets `two-group`, `three-group` (reference `control`, then `high`),
`blocked` (by condition, then by batch) and `sparse` of [data.R](../reference/core/data.R);
a new set `large-gene` with one gene of 450 bins among 60 ordinary genes, 3 against 3;
and the full Pasilla table. DEXSeq uses a second model for genes with
`2400 / samples` bins or more. `large-gene` is run with that default and with the first
model for every gene, and `two-group` also with the second model for every gene.

**Same inputs.** Exonara gets DEXSeq's final dispersions, size factors and trend.

| Bins | Against | Limit |
| --- | --- | --- |
| Genes with reads in every tested bin and group | converged | fold change 1e-6 absolute; usage 1e-6 + 1e-6 relative |
| The same | shipped | fold change: 1e-6 plus the distance from shipped to converged, for each bin |
| The same | shipped | at most 1% of the fold changes differ by more than 0.001, and none by more than 0.05 |
| Bins with reads in every group, in genes where another bin has none in some group | limit | as for converged |
| Bins without reads in exactly one of the two groups compared | shipped | infinite in Exonara, with the sign of R's number |

Bins of the third kind whose gene has fewer than two such bins have no R value and are
only counted. The same bins must be missing, apart from those where R's own fit failed,
which are listed.

**Fitted expression.** Added before it was compared: the fitted expression that
`plotDEXSeq` draws, for every gene of `two-group` with reads in every tested bin and group,
against DEXSeq's code with converged fits. Limit: 1e-6 + 1e-6 relative on the count scale.

**The whole run, from counts.** For `two-group`, `blocked` and Pasilla, in genes with
reads in every tested bin and group: at most 1% of the fold changes differ from shipped by
more than 0.001, and every fold change above 0.01 in size has the same sign.

## Flattened annotation

DEXSeq's `dexseq_prepare_annotation.py` is run as it is, with HTSeq 2.1.2, in a separate
environment. Its source was not read for this work. Exonara's tool was written from the
description in the DEXSeq vignette and from the output format. Input files:

- a small hand-made GTF with overlapping genes on the same and on opposite strands,
  shared borders, one-base bins, a gene on two chromosomes and unsorted lines;
- the fly annotation of the Pasilla data (Ensembl 62), rebuilt as a GTF from the flattened
  file in pasilla 1.40.0, because that file lists the transcripts of every bin;
- a human annotation in GENCODE style with overlapping genes, if one is available locally.

With and without aggregation, the set of bins must be identical: chromosome, start, end,
strand, gene, bin number and the set of transcripts. The order of lines and of the names
inside a joined gene or transcript list is compared separately and reported.

## Readers

The seven Pasilla count files with the flattened annotation must give the counts, gene
names, bin names, positions, strands and transcripts of `DEXSeqDataSetFromHTSeq`, exactly.
