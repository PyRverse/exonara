"""Exon counts from the files of dexseq_count.py, HTSeq and featureCounts."""

import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import takewhile
from pathlib import Path

import numpy as np
import pandas as pd

from exonara._labels import first_labels
from exonara.annotation import open_text, read_annotation

FEATURECOUNTS = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
# Older featureCounts versions cut long gene names, such as those of joined genes.
LONGEST_NAME = 255


@dataclass
class ExonCounts:
    """What ``test_deu`` needs, with the positions of the bins if they are known."""

    counts: pd.DataFrame
    gene_ids: pd.Series
    annotation: pd.DataFrame | None = None
    special: pd.DataFrame | None = None


def _names(labels: Iterable) -> str:
    return first_labels(list(labels))


def _count_file(path: Path) -> pd.Series:
    """One file of dexseq_count.py: a name and a count per line, without a header."""
    names, values = [], []
    with open_text(path) as stream:
        for number, line in enumerate(stream, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2 or not re.fullmatch("[0-9]+", fields[1]):
                raise ValueError(f"{path}, line {number}: expected a name and a whole number")
            # HTSeq 2 writes quotes around both parts of a name: "gene":"001".
            names.append(fields[0].replace('"', ""))
            values.append(int(fields[1]))
    if not names:
        raise ValueError(f"{path} is empty")
    result = pd.Series(values, index=names, dtype=np.int64)
    if not result.index.is_unique:
        raise ValueError(f"{path} lists {_names(result.index[result.index.duplicated()])} twice")
    return result


def _named(files: Mapping[str, str | Path] | Iterable[str | Path]) -> dict[str, Path]:
    if isinstance(files, (str, Path)):
        raise ValueError("files must be a list of paths or map sample names to paths")
    if isinstance(files, Mapping):
        named = {name: Path(path) for name, path in files.items()}
    else:
        paths = [Path(path) for path in files]
        named = {path.name.split(".")[0]: path for path in paths}
        if len(named) != len(paths):
            raise ValueError("file names give the same sample name twice; map names to paths")
    if not named:
        raise ValueError("no count files given")
    return named


def _same_bins(path: Path, found: pd.Index, first: Path, expected: pd.Index) -> None:
    if found.equals(expected):
        return
    missing, extra = expected.difference(found, sort=False), found.difference(expected, sort=False)
    if len(missing):
        raise ValueError(f"{path} lacks {_names(missing)}, which {first} has; is it truncated?")
    if len(extra):
        raise ValueError(f"{path} has {_names(extra)}, which {first} lacks")
    raise ValueError(f"{path} lists its bins in another order than {first}; count them again")


def _with_annotation(
    annotation: str | Path | pd.DataFrame | None, index: pd.Index
) -> pd.DataFrame | None:
    """Annotation rows of the counted bins. Both must hold the same bins."""
    if annotation is None:
        return None
    if not isinstance(annotation, pd.DataFrame):
        annotation = read_annotation(annotation)
    unknown = index.difference(annotation.index, sort=False)
    if len(unknown):
        raise ValueError(f"the annotation lacks the counted bins {_names(unknown)}")
    absent = annotation.index.difference(index, sort=False)
    if len(absent):
        raise ValueError(
            f"the counts lack {_names(absent)} of the annotation; the files are truncated "
            "or were counted with another annotation"
        )
    return annotation.loc[index]


def read_htseq(
    files: Mapping[str, str | Path] | Iterable[str | Path],
    annotation: str | Path | pd.DataFrame | None = None,
) -> ExonCounts:
    """Read one count file per sample, as DEXSeq's ``DEXSeqDataSetFromHTSeq``.

    Parameters
    ----------
    files
        Paths by sample name, or a list of paths. A list gives samples the part of the file
        name before the first dot.
    annotation
        The flattened GFF file used for counting, or its table from ``read_annotation``.
        With it, missing bins are found even if every file lacks them.

    Files must list the same bins in the same order. Lines that start with ``_``, such as
    ``_ambiguous`` or ``__no_feature``, are not bins. They are kept in ``special``.
    """
    named = _named(files)
    columns = {sample: _count_file(path) for sample, path in named.items()}
    is_special = {name: column.index.str.startswith("_") for name, column in columns.items()}
    bins = {name: column[~is_special[name]] for name, column in columns.items()}
    special = {name: column[is_special[name]] for name, column in columns.items()}
    first = next(iter(named))
    index = bins[first].index
    if index.empty:
        raise ValueError(f"{named[first]} has no counting bins")
    for sample, path in named.items():
        _same_bins(path, bins[sample].index, named[first], index)
        if set(special[sample].index) != set(special[first].index):
            raise ValueError(
                f"{path} and {named[first]} differ in their last lines, such as _ambiguous; "
                "one of them is truncated or comes from another HTSeq version"
            )
    genes, separator, numbers = zip(*(name.rpartition(":") for name in index), strict=True)
    if not all(separator) or not all(genes):
        bad = [name for name, gene in zip(index, genes, strict=True) if not gene]
        raise ValueError(f"{_names(bad)} do not have the form gene:number of exon counts")
    labels = pd.Index(
        [f"{gene}:E{number}" for gene, number in zip(genes, numbers, strict=True)],
        name="feature_id",
    )
    counts = pd.DataFrame({name: column.to_numpy() for name, column in bins.items()}, index=labels)
    return ExonCounts(
        counts,
        pd.Series(genes, index=labels, name="gene_id"),
        _with_annotation(annotation, labels),
        pd.DataFrame(special) if len(special[first]) else None,
    )


def _sample_names(columns: list[str]) -> list[str]:
    """File names without folder and ending, or the full columns if those are not unique."""
    short = [re.sub(r"\.(bam|sam|cram)$", "", re.split(r"[/\\]", name)[-1]) for name in columns]
    return short if len(set(short)) == len(short) else columns


def _bins_by_position(table: pd.DataFrame, annotation: pd.DataFrame, path: Path) -> pd.Index:
    """Annotation label of each row, found by position and checked by gene."""
    place = ["chrom", "start", "end", "strand"]
    known = pd.Series(annotation.index, index=pd.MultiIndex.from_frame(annotation[place]))
    rows = pd.MultiIndex.from_frame(table[["Chr", "Start", "End", "Strand"]])
    labels = known.reindex(rows)
    lost = table.Geneid[labels.isna().to_numpy()]
    if len(lost):
        raise ValueError(f"{path} has rows of {_names(lost.unique())} that the annotation lacks")
    genes = annotation.gene_id.loc[labels.to_numpy()].str[:LONGEST_NAME].to_numpy()
    wrong = table.Geneid.str[:LONGEST_NAME].to_numpy() != genes
    if wrong.any():
        raise ValueError(f"{path} gives {_names(table.Geneid[wrong].unique())} to other genes")
    return pd.Index(labels.to_numpy())


def _numbered_bins(table: pd.DataFrame, path: Path) -> pd.Index:
    """Number the rows of each gene along the chromosome, as DEXSeq's bins are."""
    ordered = table.sort_values(["Geneid", "Chr", "Start", "End"], kind="stable")
    same = ordered.Geneid.eq(ordered.Geneid.shift()) & ordered.Chr.eq(ordered.Chr.shift())
    overlapping = same & (ordered.Start <= ordered.End.shift())
    if overlapping.any():
        raise ValueError(
            f"{path} has overlapping exons in {_names(ordered.Geneid[overlapping].unique())}, "
            "so reads are counted more than once; count again with a flattened annotation"
        )
    number = (ordered.groupby("Geneid").cumcount() + 1).reindex(table.index)
    return pd.Index([f"{g}:E{n:03d}" for g, n in zip(table.Geneid, number, strict=True)])


def read_featurecounts(
    path: str | Path, annotation: str | Path | pd.DataFrame | None = None
) -> ExonCounts:
    """Read an exon table of featureCounts, counted against a flattened annotation.

    Count with ``featureCounts -f -O -F GTF -t exonic_part -g gene_id -a flat.gff``, so that
    there is one row per bin. Samples are named after their BAM files.

    Parameters
    ----------
    path
        Output table of featureCounts.
    annotation
        The flattened GFF file used for counting, or its table from ``read_annotation``.
        Bins are then named by their position in it. Without it, bins are numbered along
        the chromosome within each gene, which gives the same names if none is missing.
    """
    path = Path(path)
    with open_text(path) as stream:
        # Only whole lines are comments: names of BAM files may contain a "#".
        comments = sum(1 for _ in takewhile(lambda line: line.startswith("#"), stream))
    with open_text(path) as stream:
        table = pd.read_csv(
            stream,
            sep="\t",
            skiprows=comments,
            dtype={"Geneid": str, "Chr": str, "Start": str, "End": str, "Strand": str},
            keep_default_na=False,
        )
    if list(table.columns[:6]) != FEATURECOUNTS or table.shape[1] < 7:
        raise ValueError(
            f"{path} is not a featureCounts table: expected the columns "
            f"{', '.join(FEATURECOUNTS)} and one per sample"
        )
    if table.empty:
        raise ValueError(f"{path} has no rows")
    if not isinstance(table.index, pd.RangeIndex):
        raise ValueError(f"{path} has more columns than its header names")
    if table.Start.str.contains(";").any():
        raise ValueError(f"{path} has one row per gene; run featureCounts with -f for exons")
    samples = list(table.columns[6:])
    for column in ["Start", "End", *samples]:
        good = table[column].astype(str).str.fullmatch("[0-9]+")
        if not good.all():
            row = int(np.argmin(good.to_numpy()))
            raise ValueError(
                f"{path}: row {row + 1} (gene {table.Geneid[row]}) has no whole number in "
                f"column {column}; is the file truncated?"
            )
        table[column] = table[column].astype(np.int64)
    if annotation is not None and not isinstance(annotation, pd.DataFrame):
        annotation = read_annotation(annotation)
    if annotation is None:
        labels = _numbered_bins(table, path)
        genes = table.Geneid.to_numpy()
    else:
        labels = _bins_by_position(table, annotation, path)
        genes = annotation.gene_id.loc[labels].to_numpy()
    if not labels.is_unique:
        raise ValueError(f"{path} lists {_names(labels[labels.duplicated()])} more than once")
    labels = labels.rename("feature_id")
    counts = pd.DataFrame(table[samples].to_numpy(), index=labels, columns=_sample_names(samples))
    return ExonCounts(
        counts,
        pd.Series(genes, index=labels, name="gene_id"),
        _with_annotation(annotation, labels),
    )
