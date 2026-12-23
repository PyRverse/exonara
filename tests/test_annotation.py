"""Counting bins against files made by DEXSeq's dexseq_prepare_annotation.py."""

import gzip
from pathlib import Path

import pandas as pd
import pytest

from exonara import flatten_annotation, read_annotation
from exonara.annotation import main

FILES = Path(__file__).parents[1] / "reference" / "annotation"


def line(chrom="1", start=1, end=9, strand="+", gene="g", transcript="t"):
    names = f'gene_id "{gene}"; transcript_id "{transcript}"; exon_number "1";'
    return f"{chrom}\thavana\texon\t{start}\t{end}\t.\t{strand}\t.\t{names}\n"


def in_any_order(names):
    """DEXSeq's script joins names in an order that changes from run to run."""
    return names.map(lambda name: "+".join(sorted(name.split("+"))))


@pytest.mark.parametrize(("aggregate", "name"), [(True, "yes"), (False, "no")])
def test_bins_are_those_of_dexseq(tmp_path, aggregate, name):
    ours = flatten_annotation(FILES / "hand.gtf", tmp_path / "flat.gff", aggregate=aggregate)
    theirs = read_annotation(FILES / f"dexseq-{name}.gff")
    numbers = theirs.index.str.rpartition(":").get_level_values(2)
    theirs[["gene_id", "transcripts"]] = theirs[["gene_id", "transcripts"]].apply(in_any_order)
    theirs.index = pd.Index(theirs.gene_id + ":" + numbers, name="feature_id")
    pd.testing.assert_frame_equal(ours, theirs)
    pd.testing.assert_frame_equal(ours, read_annotation(tmp_path / "flat.gff"))

    def places(path):
        rows = [row.split("\t") for row in Path(path).read_text().splitlines()]
        return [(row[0], *row[2:8]) for row in rows]

    # The lines for whole genes agree as well.
    assert places(tmp_path / "flat.gff") == places(FILES / f"dexseq-{name}.gff")


def test_compressed_input_and_command_line(tmp_path, capsys):
    source = tmp_path / "a.gtf.gz"
    with gzip.open(source, "wt") as stream:
        stream.write(line(end=20) + line(start=10, end=30, gene="h", transcript="u"))
    main([str(source), str(tmp_path / "joined.gff")])
    assert "3 bins of 1 genes" in capsys.readouterr().out
    main([str(source), str(tmp_path / "split.gff"), "--no-aggregate"])
    assert list(read_annotation(tmp_path / "split.gff").index) == ["g:E001", "h:E001"]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (line() + line(chrom="2"), "line 2: gene g has exons on more than one chromosome"),
        (line() + line(start=20, end=30, strand="-"), "chromosome or strand"),
        (line(strand="."), "strand"),
        (line(start=5, end=4), "not after end"),
        (line(end="x"), "whole numbers"),
        ("1\tx\texon\t1\t9\t.\t+\t.\tParent=t1;ID=e1\n", "not GFF3"),
        ("1\tx\texon\t1\t9\n", "9 tab-separated columns, found 5"),
        ("# nothing\n", "no exon lines"),
    ],
)
def test_unusable_annotations_are_errors(tmp_path, text, message):
    path = tmp_path / "bad.gtf"
    path.write_text(text)
    with pytest.raises(ValueError, match=message):
        flatten_annotation(path)


def test_colon_in_a_gene_name_is_replaced(tmp_path):
    # A colon separates gene and bin in count files.
    path = tmp_path / "a.gtf"
    path.write_text(line(gene="HGNC:5"))
    bins = flatten_annotation(path, tmp_path / "flat.gff")
    assert list(bins.gene_id) == ["HGNC_5"] and list(bins.index) == ["HGNC_5:E001"]
    pd.testing.assert_frame_equal(read_annotation(tmp_path / "flat.gff"), bins)


def test_only_flattened_files_are_read(tmp_path):
    with pytest.raises(ValueError, match="not a flattened annotation"):
        read_annotation(FILES / "hand.gtf")
    path = tmp_path / "twice.gff"
    path.write_text((FILES / "dexseq-no.gff").read_text() * 2)
    with pytest.raises(ValueError, match="more than once"):
        read_annotation(path)
