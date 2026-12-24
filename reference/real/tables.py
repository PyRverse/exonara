"""Read the count files of a real data set and check them against DEXSeq's own reading.

Usage: python reference/real/tables.py SET FOLDER ANNOTATION R_TABLE.csv OUTPUT_DIR

SET is hnrnpc or parathyroid, and R_TABLE.csv comes from read.R. The two programs may have
used different annotation files, so bins are matched by position. Counts, positions and
transcripts must be identical. Writes the tables that reference/core/fit.R and compare.py use.
"""

import sys
from pathlib import Path

import pandas as pd

from exonara import read_htseq

PLACE = ["chrom", "start", "end", "strand"]
# From the sample table of E-MTAB-1147. Each control culture was sequenced on two lanes.
LANES = {
    "ERR127302": ("knockdown1a", "knockdown"),
    "ERR127303": ("knockdown1b", "knockdown"),
    "ERR127304": ("knockdown2a", "knockdown"),
    "ERR127305": ("knockdown2b", "knockdown"),
    "ERR127306": ("control1", "control"),
    "ERR127307": ("control1", "control"),
    "ERR127308": ("control2", "control"),
    "ERR127309": ("control2", "control"),
}


def by_position(table):
    """Rows labelled by chromosome, start, end and strand, with sets of names."""
    table = table.set_index(PLACE)
    names = {
        column: table[column].map(lambda text: frozenset(text.split("+")))
        for column in ("gene_id", "transcripts")
    }
    table = table.assign(**names)
    if not table.index.is_unique:
        raise ValueError("Two bins have the same position")
    return table


def check(exons, r_table):
    number = exons.annotation.index.str.rpartition(":").get_level_values(2)
    ours = by_position(pd.concat([exons.annotation, exons.counts], axis=1).assign(number=number))
    theirs = pd.read_csv(r_table, dtype={"chrom": str, "gene_id": str, "feature": str})
    theirs["number"] = theirs.pop("feature").str.rpartition(":")[2]
    theirs = by_position(theirs).reindex(ours.index)
    pd.testing.assert_frame_equal(ours, theirs[ours.columns], check_exact=True)
    print(f"{len(ours)} bins and {exons.counts.shape[1]} files are identical to DEXSeq's")


def save(folder, name, exons, counts, samples):
    table = counts.reset_index(drop=True)
    table.insert(0, "feature", exons.counts.index.str.rpartition(":").get_level_values(2))
    table.insert(0, "gene", exons.gene_ids.to_numpy())
    table.to_csv(folder / f"{name}-counts.csv", index=False)
    samples.loc[counts.columns].rename_axis("sample").to_csv(folder / f"{name}-samples.csv")


def main(name, folder, annotation, r_table, output):
    paths = sorted(p for p in Path(folder).glob("*.txt"))
    exons = read_htseq({path.stem: path for path in paths}, annotation)
    if len(exons.counts) != sum(1 for _ in open(r_table)) - 1:
        raise ValueError("The two programs have different numbers of bins")
    check(exons, r_table)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    counts = exons.counts
    if name == "hnrnpc":
        lanes = pd.DataFrame.from_dict(LANES, orient="index", columns=["culture", "condition"])
        save(output, "hnrnpc-runs", exons, counts, lanes[["condition"]])
        cultures = lanes.set_index("culture")[["condition"]]
        cultures = cultures[~cultures.index.duplicated()]
        added = counts.T.groupby(lanes.culture).sum().T
        save(output, "hnrnpc", exons, added, cultures)
        return
    samples = pd.read_csv(Path(folder) / "samples.csv", index_col="name")
    late = samples[samples.time == "48h"].sort_values(["treatment", "patient"])
    for treatment in ("DPN", "OHT"):
        used = late[late.treatment.isin(["Control", treatment])]
        # The first group in sorted order is the reference in both programs.
        condition = used.treatment.map({"Control": "control", treatment: "treated"})
        design = pd.DataFrame({"condition": condition, "patient": used.patient})
        save(output, f"parathyroid-{treatment}", exons, counts[used.index], design)


if __name__ == "__main__":
    main(*sys.argv[1:])
