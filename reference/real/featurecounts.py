"""Check read_featurecounts on a real featureCounts table against base R.

Usage: python reference/real/featurecounts.py TABLE.txt ANNOTATION.gff R_TABLE.csv OUTPUT_DIR

R_TABLE.csv comes from featurecounts.R. The table is read with and without the annotation.
Every bin must have the same name and counts. Writes the table for reference/core/fit.R.
"""

import sys
from pathlib import Path

import pandas as pd
from tables import LANES, save

from exonara import read_featurecounts


def main(table, annotation, r_table, output):
    expected = pd.read_csv(r_table, index_col="bin").rename(columns=lambda name: name[:-4])
    exons = read_featurecounts(table, annotation)
    alone = read_featurecounts(table)
    pd.testing.assert_frame_equal(exons.counts, expected, check_names=False, check_exact=True)
    pd.testing.assert_frame_equal(alone.counts, exons.counts, check_exact=True)
    pd.testing.assert_series_equal(alone.gene_ids, exons.gene_ids)
    rows, files = exons.counts.shape
    print(f"{rows} bins and {files} files are identical, with and without the annotation")
    runs = exons.counts.rename(columns=lambda name: name.removesuffix("_chr14"))
    lanes = pd.DataFrame.from_dict(LANES, orient="index", columns=["culture", "condition"])
    cultures = lanes.set_index("culture")[["condition"]]
    cultures = cultures[~cultures.index.duplicated()]
    added = runs.T.groupby(lanes.culture).sum().T
    save(Path(output), "hnrnpc-featurecounts", exons, added, cultures)


if __name__ == "__main__":
    main(*sys.argv[1:])
