"""Count tables of R or C (README.md) from the files of align.sh.

Usage: python reference/null-cause/tables.py choose ALIGN_DIR BINS.gff NEW_DIRECTORY
       python reference/null-cause/tables.py coverage ALIGN_DIR READ_LENGTH DIRECTORY

``choose`` writes counts.csv (dexseq_count.py) for 1,000 genes drawn as in
reference/null-real/data.R: two or more bins, no bin that overlaps a bin of another gene on
either strand, and at least 10 reads per sample on average. It also writes chosen.bed, the
bins for coverage.sh. ``coverage`` then writes coverage.csv for the same bins: base coverage
divided by READ_LENGTH and rounded.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from exonara import read_annotation, read_htseq


def overlapping_genes(bins):
    """Genes with a bin that overlaps a bin of another gene, on either strand."""
    found = set()
    for _, part in bins.sort_values(["chrom", "start"]).groupby("chrom"):
        reach, owner = -1, None
        for gene, start, end in zip(part.gene_id, part.start, part.end, strict=True):
            if start <= reach and gene != owner:
                found.update((gene, owner))
            if end > reach:
                reach, owner = end, gene
    return found


def choose(folder, gff, out):
    """counts.csv of the drawn genes and chosen.bed with their bins."""
    out.mkdir(parents=False)
    files = sorted(folder.glob("*.counts.txt"))
    names = [path.name.split(".")[0] for path in files]
    counts = read_htseq(dict(zip(names, files, strict=True))).counts
    bins = read_annotation(gff)
    gene = bins.gene_id.reindex(counts.index)
    total = counts.mean(axis=1).groupby(gene).sum()
    size = gene.value_counts()
    eligible = total.index[(total >= 10) & (size.reindex(total.index) >= 2)]
    eligible = sorted(set(eligible) - overlapping_genes(bins) - {g for g in eligible if "+" in g})
    rng = np.random.default_rng(20261223)
    chosen = rng.choice(eligible, min(1000, len(eligible)), replace=False)
    keep = gene.isin(chosen)
    part = counts[keep]
    frame = pd.DataFrame({"gene": gene[keep], "feature": part.index.str.rsplit(":", n=1).str[1]})
    frame.join(part).to_csv(out / "counts.csv", index=False)
    places = bins.loc[part.index]
    pd.DataFrame(
        {"chrom": places.chrom, "start": places.start - 1, "end": places.end, "bin": places.index}
    ).to_csv(out / "chosen.bed", sep="\t", header=False, index=False)
    print(f"{len(names)} samples, {len(eligible)} eligible genes, {keep.sum()} bins drawn")


def coverage(folder, length, out):
    """coverage.csv: base coverage / read length, rounded, in the rows of counts.csv."""
    counts = pd.read_csv(out / "counts.csv", dtype={"gene": str, "feature": str})
    index = counts.gene + ":" + counts.feature
    columns = {}
    for name in counts.columns[2:]:
        found = pd.read_csv(folder / f"{name}.coverage.txt", sep="\t", header=None, index_col=3)
        columns[name] = (found.iloc[:, -1].reindex(index) / length).round().astype(int).to_numpy()
    counts[list(columns)] = pd.DataFrame(columns)
    counts.to_csv(out / "coverage.csv", index=False)


def main():
    if sys.argv[1] == "choose":
        choose(Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
    else:
        coverage(Path(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]))


if __name__ == "__main__":
    main()
