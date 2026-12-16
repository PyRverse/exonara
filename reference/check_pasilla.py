"""Build the common bin matrix from the pinned Pasilla count archive, without fitting."""

import argparse
import hashlib
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

SHA256 = "75122d45eb2c415d3e94d1b9bc9e4f6978c4504ef7e70f6bfeccb20547cb3db5"
SAMPLES = ["untreated3fb", "untreated4fb", "treated2fb", "treated3fb"]
ROOT = "pasilla/inst/extdata/"


def prepare(archive):
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA256:
            raise ValueError("Unexpected Pasilla archive")
    with tarfile.open(archive) as source:
        metadata = pd.read_csv(source.extractfile(ROOT + "pasilla_sample_annotation.csv"))
        paired = metadata[metadata.type == "paired-end"].set_index("file")
        if sorted(paired.index) != sorted(SAMPLES):
            raise ValueError("Unexpected libraries")
        groups = paired.loc[SAMPLES, "condition"]
        if groups.tolist() != ["untreated"] * 2 + ["treated"] * 2:
            raise ValueError("Mismatched condition or replication")
        columns = {}
        for sample in SAMPLES:
            frame = pd.read_csv(
                source.extractfile(ROOT + sample + ".txt"), sep="\t", names=["bin", "count"]
            )
            column = frame.set_index("bin")["count"]
            if not column.index.is_unique or (
                columns and not column.index.equals(columns[SAMPLES[0]].index)
            ):
                raise ValueError("Inconsistent bin order")
            if column.dtype.kind not in "iu" or not column.between(0, 2**31 - 1).all():
                raise ValueError("Counts must be nonnegative signed 32-bit integers")
            columns[sample] = column
    counts = pd.DataFrame(columns)
    unique = counts.index.str.fullmatch(r"FBgn[0-9]+:[0-9]+")
    expressed = counts.loc[unique & (counts >= 10).all(axis=1)]
    genes = expressed.index.str.split(":").str[0]
    selected = expressed.loc[genes.duplicated(keep=False)].copy()
    selected.index.name = "feature_id"
    gene = selected.index.str.split(":").str[0]
    others = selected.groupby(gene, sort=False).transform("sum") - selected
    if not others.ge(10).all().all() or others.max().max() > 2**31 - 1:
        raise ValueError("Invalid other-bin denominators")
    condition = (groups == "treated").astype(int)
    # Two observations per library, a sample intercept, this-bin and interaction.
    sample = np.tile(np.eye(len(condition)), (2, 1))
    this = np.repeat([1, 0], len(condition))
    full = np.column_stack((sample, this, this * np.tile(condition, 2)))
    ranks = [np.linalg.matrix_rank(x) for x in (full[:, :-1], full)]
    if ranks != [5, 6] or len(full) - ranks[1] != 2:
        raise ValueError("Unexpected design or residual degrees of freedom")
    if selected.shape != (25353, 4) or gene.nunique() != 5222:
        raise ValueError("Unexpected retained dimensions")
    print(len(counts), unique.sum(), len(expressed), selected.shape, gene.nunique(), ranks)
    selected.insert(0, "gene_id", gene)
    return selected, condition.rename_axis("sample_id")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    counts, condition = prepare(args.archive)
    args.output.mkdir(parents=True, exist_ok=True)
    counts.to_csv(args.output / "counts.csv")
    condition.to_csv(args.output / "samples.csv")
