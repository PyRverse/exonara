"""Compare flatten_annotation with the output of DEXSeq's dexseq_prepare_annotation.py.

Usage: python reference/annotation/compare.py GENES.gtf[.gz] JOINED.gff SEPARATE.gff OUTPUT.json

JOINED.gff was made by DEXSeq's script with its defaults, SEPARATE.gff with "-r no". Every
bin must agree as docs/real-data-protocol.md says. Exits 1 if any differs.
"""

import hashlib
import json
import sys
import time
from pathlib import Path

import pandas as pd

from exonara import flatten_annotation
from exonara.annotation import read_annotation


def bins(table):
    """Each bin with everything that is judged. Names within a joined gene have no order."""
    names = {text: frozenset(text.split("+")) for text in set(table.gene_id)}
    transcripts = (frozenset(text.split("+")) for text in table.transcripts)
    numbers = table.index.str.rpartition(":").get_level_values(2)
    genes = table.gene_id.map(names)
    place = (table[column] for column in ("chrom", "start", "end", "strand"))
    return set(zip(genes, numbers, *place, transcripts, strict=True))


def compare(gtf, reference, aggregate):
    started = time.process_time()
    ours = flatten_annotation(gtf, aggregate=aggregate)
    seconds = time.process_time() - started
    theirs = read_annotation(reference)
    a, b = bins(ours), bins(theirs)
    place = ["chrom", "start", "end", "strand"]
    return {
        "genes_joined": aggregate,
        "bins": len(ours),
        "bins_dexseq": len(theirs),
        "genes": ours.gene_id.nunique(),
        "genes_with_several_names": int(
            ours.gene_id.drop_duplicates().str.contains("+", regex=False).sum()
        ),
        "only_exonara": sorted(map(str, a - b))[:20],
        "only_dexseq": sorted(map(str, b - a))[:20],
        "differing": len(a ^ b),
        "same_order_of_lines": bool(
            len(ours) == len(theirs)
            and (ours[place].to_numpy() == theirs[place].to_numpy()).all().item()
        ),
        "same_order_of_gene_names": set(ours.gene_id) == set(theirs.gene_id),
        "cpu_seconds": round(seconds, 1),
        "passed": a == b,
    }


def main(gtf, joined, separate, output):
    with open(gtf, "rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    runs = [compare(gtf, joined, True), compare(gtf, separate, False)]
    report = {"file": gtf.name, "sha256": digest, "pandas": pd.__version__, "runs": runs}
    output.write_text(json.dumps(report, indent=1) + "\n")
    for run in runs:
        print(gtf.name, {key: value for key, value in run.items() if key != "sha256"})
    return int(not all(run["passed"] for run in runs))


if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
