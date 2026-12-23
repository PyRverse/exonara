"""Compare read_htseq with DEXSeqDataSetFromHTSeq on the full Pasilla data.

Usage: python reference/readers/compare.py FOLDER ANNOTATION R_RESULT.csv

FOLDER holds the seven count files of pasilla 1.40.0. Every value must be identical.
"""

import sys
from pathlib import Path

import pandas as pd

from exonara import read_htseq


def main(folder, annotation, result):
    files = {path.name.removesuffix("fb.txt"): path for path in sorted(folder.glob("*fb.txt"))}
    ours = read_htseq(files, annotation)
    table = pd.read_csv(result, dtype={"gene": str, "chrom": str}).set_index("feature")
    theirs = table[list(files)]
    pd.testing.assert_frame_equal(ours.counts, theirs, check_names=False, check_exact=True)
    pd.testing.assert_series_equal(ours.gene_ids, table.gene, check_names=False)
    places = ours.annotation.drop(columns="gene_id")
    pd.testing.assert_frame_equal(places, table[list(places.columns)], check_names=False)
    print(f"{len(table)} bins and {len(files)} samples are identical to DEXSeq's")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
