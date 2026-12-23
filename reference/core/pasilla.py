"""Write the complete, unfiltered Pasilla table for reference/core/fit.R and compare.py.

Usage: python reference/core/pasilla.py pasilla_1.40.0.tar.gz NEW_DIRECTORY

The archive is checked by hash and its data are not part of this repository.
"""

import argparse
import hashlib
import tarfile
from pathlib import Path

import pandas as pd

SHA256 = "75122d45eb2c415d3e94d1b9bc9e4f6978c4504ef7e70f6bfeccb20547cb3db5"
ROOT = "pasilla/inst/extdata/"
SAMPLES = {
    "treated1": ("treated", "single-end"),
    "treated2": ("treated", "paired-end"),
    "treated3": ("treated", "paired-end"),
    "untreated1": ("untreated", "single-end"),
    "untreated2": ("untreated", "single-end"),
    "untreated3": ("untreated", "paired-end"),
    "untreated4": ("untreated", "paired-end"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA256:
            raise ValueError("Unexpected Pasilla archive")
    columns = {}
    with tarfile.open(args.archive) as source:
        for sample in SAMPLES:
            stream = source.extractfile(f"{ROOT}{sample}fb.txt")
            frame = pd.read_csv(stream, sep="\t", names=["bin", "count"], index_col="bin")
            columns[sample] = frame["count"]
    counts = pd.DataFrame(columns)
    counts = counts[~counts.index.str.startswith("_")]
    if counts.shape != (70463, 7) or counts.isna().any().any():
        raise ValueError("Unexpected number of bins")
    names = counts.index.str.split(":")
    counts.insert(0, "feature", "E" + names.str[1])
    counts.insert(0, "gene", names.str[0])
    samples = pd.DataFrame.from_dict(SAMPLES, orient="index", columns=["condition", "libtype"])
    # The first group in sorted order is the reference in both programs.
    samples["condition"] = samples.condition.map({"untreated": "control", "treated": "knockdown"})
    samples = samples.rename_axis("sample")
    args.output.mkdir(parents=True)
    for name, used in (("pasilla", samples[["condition"]]), ("pasilla-library", samples)):
        counts.to_csv(args.output / f"{name}-counts.csv", index=False)
        used.to_csv(args.output / f"{name}-samples.csv")


if __name__ == "__main__":
    main()
