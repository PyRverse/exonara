"""Exon counting bins from a gene annotation, in the file format that DEXSeq uses.

Written from the description of the bins in the DEXSeq vignette and from the format of its
flattened GFF files, not from DEXSeq's script. See PROVENANCE.md.
"""

import argparse
import gzip
import re
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO

import pandas as pd

COLUMNS = ["gene_id", "chrom", "start", "end", "strand", "transcripts"]
ATTRIBUTE = re.compile(r'\s*([^\s=]+)[\s=]+("[^"]*"|[^;]*?)\s*(?:;|$)')


def open_text(path: str | Path) -> TextIO:
    """Open a plain or gzip-compressed text file."""
    with open(path, "rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    return opener(path, "rt", encoding="utf-8")


def _attributes(text: str) -> dict[str, str]:
    return {key: value.strip('"') for key, value in ATTRIBUTE.findall(text)}


def _features(path: str | Path, kind: str) -> Iterator[tuple[str, str, int, int, str, dict]]:
    """Location, position in the file and attributes of every line of one feature type."""
    with open_text(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("#") or not line.strip():
                continue
            where = f"{path}, line {number}"
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{where}: expected 9 tab-separated columns, found {len(fields)}")
            if fields[2] != kind:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                raise ValueError(f"{where}: start and end must be whole numbers") from None
            if not 1 <= start <= end:
                raise ValueError(f"{where}: start must be at least 1 and not after end")
            yield where, fields[0], start, end, fields[6], _attributes(fields[8])


def _exons(path: str | Path) -> dict[tuple[str, str], list[tuple[int, int, tuple[str, str]]]]:
    """Exons as (start, end, (gene, transcript)) for each chromosome and strand."""
    exons: dict = {}
    places: dict[str, tuple[str, str]] = {}
    for where, chrom, start, end, strand, attributes in _features(path, "exon"):
        if strand not in ("+", "-"):
            raise ValueError(f"{where}: an exon needs the strand + or -, not {strand!r}")
        gene, transcript = (attributes.get(key) for key in ("gene_id", "transcript_id"))
        if not gene or not transcript:
            raise ValueError(
                f"{where}: an exon needs gene_id and transcript_id; use a GTF file from "
                "Ensembl or GENCODE, not GFF3"
            )
        # A colon separates gene and bin in count files.
        gene = gene.replace(":", "_")
        if places.setdefault(gene, (chrom, strand)) != (chrom, strand):
            raise ValueError(
                f"{where}: gene {gene} has exons on more than one chromosome or strand; "
                "remove one copy or give the copies different names"
            )
        exons.setdefault((chrom, strand), []).append((start, end, (gene, transcript)))
    if not exons:
        raise ValueError(f"{path} has no exon lines")
    return exons


def _segments(exons: list) -> Iterator[tuple[int, int, frozenset]]:
    """Cut exons at every border. Neighbours with the same transcripts stay together."""
    borders: dict[int, list] = {}
    for start, end, owner in exons:
        borders.setdefault(start, []).append((1, owner))
        borders.setdefault(end + 1, []).append((-1, owner))
    active: Counter = Counter()
    begin, previous = 0, frozenset()
    for position in sorted(borders):
        for change, owner in borders[position]:
            active[owner] += change
            if not active[owner]:
                del active[owner]
        current = frozenset(active)
        if current != previous:
            if previous:
                yield begin, position - 1, previous
            begin, previous = position, current


def _joined_names(segments: list[tuple[int, int, frozenset]]) -> dict[str, str]:
    """Name of the group of overlapping genes that each gene belongs to."""
    parent: dict[str, str] = {}

    def root(gene: str) -> str:
        while parent[gene] != gene:
            parent[gene] = parent[parent[gene]]
            gene = parent[gene]
        return gene

    for _, _, owners in segments:
        genes = [gene for gene, _ in owners]
        for gene in genes:
            parent.setdefault(gene, gene)
            parent[root(gene)] = root(genes[0])
    members: dict[str, list[str]] = {}
    for gene in sorted(parent):
        members.setdefault(root(gene), []).append(gene)
    return {gene: "+".join(group) for group in members.values() for gene in group}


def flatten_annotation(
    gtf: str | Path, output: str | Path | None = None, *, aggregate: bool = True
) -> pd.DataFrame:
    """Turn a gene annotation into the exon counting bins of DEXSeq.

    Exons of a gene are cut wherever an exon of any of its transcripts starts or ends.
    Each piece is one bin, numbered along the chromosome within its gene, also for genes
    on the minus strand.

    Parameters
    ----------
    gtf
        GTF file from Ensembl or GENCODE, plain or compressed with gzip. Only ``exon``
        lines count, with their ``gene_id`` and ``transcript_id``.
    output
        Where to write the bins as a flattened GFF file, for ``dexseq_count.py``,
        featureCounts and :func:`read_annotation`.
    aggregate
        What to do with genes on the same strand whose exons overlap. ``True`` joins them
        into one gene with a name such as ``geneA+geneB``. ``False`` drops the bins that
        belong to more than one gene, like ``-r no`` of DEXSeq's script.

    Returns
    -------
    One row per bin, labelled ``gene:E001`` as in DEXSeq.
    """
    rows = []
    for (chrom, strand), exons in _exons(gtf).items():
        segments = list(_segments(exons))
        names = _joined_names(segments) if aggregate else {}
        for start, end, owners in segments:
            genes = {names.get(gene, gene) for gene, _ in owners}
            if len(genes) == 1:
                transcripts = "+".join(sorted({transcript for _, transcript in owners}))
                rows.append((genes.pop(), chrom, start, end, strand, transcripts))
    if not rows:
        raise ValueError(f"no exon in {gtf} belongs to a single gene; use aggregate=True")
    bins = pd.DataFrame(rows, columns=COLUMNS)
    bins["first"] = bins.groupby("gene_id").start.transform("min")
    bins = bins.sort_values(["chrom", "first", "strand", "gene_id", "start"], kind="stable")
    number = bins.groupby("gene_id").cumcount() + 1
    bins.index = pd.Index(
        [f"{gene}:E{i:03d}" for gene, i in zip(bins.gene_id, number, strict=True)],
        name="feature_id",
    )
    bins = bins[COLUMNS]
    if output is not None:
        _write(bins, output)
    return bins


def _write(bins: pd.DataFrame, path: str | Path) -> None:
    """Write the bins of each gene below a line for the whole gene."""

    def line(chrom: str, kind: str, start: int, end: int, strand: str, attributes: str) -> str:
        return f"{chrom}\texonara\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"

    last = bins.groupby("gene_id").end.max()
    previous = None
    with open(path, "w", encoding="utf-8", newline="\n") as output:
        for label, gene, chrom, start, end, strand, transcripts in bins.itertuples():
            name = f'gene_id "{gene}"'
            if gene != previous:
                output.write(line(chrom, "aggregate_gene", start, last[gene], strand, name))
                previous = gene
            number = label.rpartition(":E")[2]
            text = f'{name}; transcripts "{transcripts}"; exonic_part_number "{number}"'
            output.write(line(chrom, "exonic_part", start, end, strand, text))


def read_annotation(path: str | Path) -> pd.DataFrame:
    """Read a flattened GFF file made by :func:`flatten_annotation` or by DEXSeq's script.

    Returns the same table as :func:`flatten_annotation`, in the order of the file.
    """
    rows, labels = [], []
    for where, chrom, start, end, strand, attributes in _features(path, "exonic_part"):
        gene, number = (attributes.get(key) for key in ("gene_id", "exonic_part_number"))
        if not gene or not number:
            raise ValueError(f"{where}: a bin needs gene_id and exonic_part_number")
        labels.append(f"{gene}:E{number}")
        rows.append((gene, chrom, start, end, strand, attributes.get("transcripts", "")))
    if not rows:
        raise ValueError(
            f"{path} has no exonic_part lines; it is not a flattened annotation. Make one "
            "with flatten_annotation"
        )
    index = pd.Index(labels, name="feature_id")
    if not index.is_unique:
        raise ValueError(f"{path} lists bin {index[index.duplicated()][0]} more than once")
    return pd.DataFrame(rows, columns=COLUMNS, index=index)


def main(arguments: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="python -m exonara.annotation",
        description="Turn an Ensembl or GENCODE GTF file into DEXSeq's exon counting bins.",
    )
    parser.add_argument("gtf", type=Path)
    parser.add_argument("output", type=Path, help="flattened GFF file to write")
    parser.add_argument(
        "--no-aggregate",
        action="store_true",
        help="drop bins shared by several genes instead of joining the genes",
    )
    options = parser.parse_args(arguments)
    if options.output.exists() and options.output.samefile(options.gtf):
        parser.error("output must not be the input file")
    bins = flatten_annotation(options.gtf, options.output, aggregate=not options.no_aggregate)
    print(f"{len(bins)} bins of {bins.gene_id.nunique()} genes written to {options.output}")


if __name__ == "__main__":
    main()
