"""Count files of dexseq_count.py and featureCounts."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from exonara import read_annotation, read_featurecounts, read_htseq

ANNOTATION = Path(__file__).parents[1] / "reference" / "annotation" / "dexseq-no.gff"
SPECIAL = ["_ambiguous\t3", "_empty\t7", "_lowaqual\t0", "_notaligned\t1"]


@pytest.fixture
def bins():
    return read_annotation(ANNOTATION)


@pytest.fixture
def expected(bins):
    values = np.arange(2 * len(bins)).reshape(-1, 2)
    return pd.DataFrame(values, index=bins.index, columns=["a", "b"])


def write_htseq(folder, counts, quotes=False, special=SPECIAL):
    """Files as written by dexseq_count.py, in the order of bin names."""
    files = {}
    for sample in counts:
        lines = []
        for name, value in sorted(counts[sample].items()):
            gene, number = name.split(":E")
            name = f'"{gene}":"{number}"' if quotes else f"{gene}:{number}"
            lines.append(f"{name}\t{value}")
        files[sample] = folder / f"{sample}.sorted.txt"
        files[sample].write_text("\n".join([*lines, *special]) + "\n")
    return files


def write_featurecounts(path, bins, counts):
    table = pd.DataFrame(
        {
            "Geneid": bins.gene_id,
            "Chr": bins.chrom,
            "Start": bins.start,
            "End": bins.end,
            "Strand": bins.strand,
            "Length": bins.end - bins.start + 1,
        }
    )
    table["/runs/a.sorted.bam"], table["/runs/b.bam"] = counts.a, counts.b
    text = '# Program:featureCounts v2.0.6; Command:"featureCounts" "-f"\n'
    path.write_text(text + table.to_csv(sep="\t", index=False, lineterminator="\n"))
    return table


@pytest.mark.parametrize("quotes", [False, True])
def test_htseq_files(tmp_path, bins, expected, quotes):
    files = write_htseq(tmp_path, expected, quotes)
    read = read_htseq(files, ANNOTATION)
    pd.testing.assert_frame_equal(read.counts, expected.sort_index(), check_dtype=False)
    pd.testing.assert_frame_equal(read.annotation, bins.sort_index())
    assert read.gene_ids.to_dict() == bins.gene_id.to_dict()
    assert read.special["a"].to_dict() == {
        "_ambiguous": 3, "_empty": 7, "_lowaqual": 0, "_notaligned": 1
    }  # fmt: skip
    listed = read_htseq(list(files.values()))
    pd.testing.assert_frame_equal(listed.counts, read.counts)
    assert listed.annotation is None


def change(path, edit):
    lines = path.read_text().splitlines()
    path.write_text("\n".join(edit(lines)) + "\n")


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        (lambda x: x[:5], "lacks .*truncated"),
        (lambda x: x[:-2], "differ in their last lines"),
        (lambda x: [*x[:-1], "__no_feature\t1"], "differ in their last lines"),
        (lambda x: [x[1], x[0], *x[2:]], "another order"),
        (lambda x: ["zz:001\t1", *x], "has 'zz:001', which .* lacks"),
        (lambda x: [x[0], *x], "twice"),
        (lambda x: [*x[:3], "gA:00", *x[3:]], "line 4: expected a name and a whole number"),
        (lambda x: [x[0] + ".5", *x[1:]], "line 1: expected"),
    ],
)
def test_htseq_files_that_do_not_match_are_errors(tmp_path, expected, edit, message):
    files = write_htseq(tmp_path, expected)
    change(files["b"], edit)
    with pytest.raises(ValueError, match=message):
        read_htseq(files)


def test_annotation_shows_what_every_file_lacks(tmp_path, bins, expected):
    files = write_htseq(tmp_path, expected.drop("gT:E003"))
    with pytest.raises(ValueError, match="counts lack 'gT:E003' of the annotation"):
        read_htseq(files, bins)
    files = write_htseq(tmp_path, expected)
    with pytest.raises(ValueError, match="annotation lacks the counted bins 'gT:E003'"):
        read_htseq(files, bins.drop("gT:E003"))


def test_other_files_are_not_mistaken_for_exon_counts(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("geneA\t5\ngeneB\t7\n")
    with pytest.raises(ValueError, match="gene:number"):
        read_htseq([genes])
    genes.write_text("")
    with pytest.raises(ValueError, match="empty"):
        read_htseq([genes])
    with pytest.raises(ValueError, match="list of paths"):
        read_htseq(str(genes))
    with pytest.raises(ValueError, match="same sample name"):
        read_htseq([tmp_path / "a.1.txt", tmp_path / "a.2.txt"])


def test_featurecounts_table(tmp_path, bins, expected):
    path = tmp_path / "exons.txt"
    mixed = bins.sample(frac=1, random_state=1)
    write_featurecounts(path, mixed, expected)
    named = expected.set_axis(["a.sorted", "b"], axis=1).loc[mixed.index]
    with_places, alone = read_featurecounts(path, bins), read_featurecounts(path)
    for read in (with_places, alone):
        pd.testing.assert_frame_equal(read.counts, named)
        assert read.gene_ids.to_dict() == bins.gene_id.to_dict()
    pd.testing.assert_frame_equal(with_places.annotation, mixed)


@pytest.mark.parametrize(
    ("columns", "samples"),
    [
        (["/runs/7001_1#4.bam", "/runs/7001_1#5.bam"], ["7001_1#4", "7001_1#5"]),
        # The same file name in two folders.
        (["/one/a.bam", "/two/a.bam"], ["/one/a.bam", "/two/a.bam"]),
    ],
)
def test_sample_names_from_bam_files(tmp_path, bins, expected, columns, samples):
    path = tmp_path / "exons.txt"
    write_featurecounts(path, bins, expected)
    text = path.read_text().replace("/runs/a.sorted.bam\t/runs/b.bam", "\t".join(columns))
    path.write_text(text)
    for annotation in (bins, None):
        read = read_featurecounts(path, annotation)
        pd.testing.assert_frame_equal(read.counts, expected.set_axis(samples, axis=1))


def test_long_names_cut_by_featurecounts_are_restored(tmp_path, bins, expected):
    long = "x" * 300
    renamed = bins.replace({"gene_id": {"gT": long}})
    renamed.index = renamed.index.str.replace("gT:", f"{long}:")
    counts = expected.set_axis(renamed.index)
    path = tmp_path / "exons.txt"
    write_featurecounts(path, renamed.assign(gene_id=renamed.gene_id.str[:255]), counts)
    read = read_featurecounts(path, renamed.rename_axis("feature_id"))
    assert long in set(read.gene_ids) and f"{long}:E001" in read.counts.index


def test_unusable_featurecounts_tables_are_errors(tmp_path, bins, expected):
    path = tmp_path / "exons.txt"
    table = write_featurecounts(path, bins, expected)
    text = path.read_text()

    def rejects(content, message, annotation=None):
        path.write_text(content)
        with pytest.raises(ValueError, match=message):
            read_featurecounts(path, annotation)

    rejects(text[: text.rindex("\t")] + "\t\n", "no whole number")
    rejects("\n".join(text.splitlines()[:-1]), "counts lack", bins)
    rejects(text, "annotation lacks", bins.assign(start=bins.start + 1))
    renamed = bins.replace({"gene_id": {"gT": "other"}})
    rejects(text, "'gT' to other genes", renamed)
    rejects("a\tb\n1\t2\n", "not a featureCounts table")
    header, *rows = table.to_csv(sep="\t", index=False, lineterminator="\n").splitlines()
    longer = "\n".join([header, *(f"{row}\t1" for row in rows)])
    rejects(longer, "more columns than its header names")
    whole = table.assign(Start="1;5", End="3;9").to_csv(sep="\t", index=False, lineterminator="\n")
    rejects(whole, "with -f")
    twice = pd.concat([table, table.iloc[[0]]]).to_csv(sep="\t", index=False, lineterminator="\n")
    rejects(twice, "overlapping exons in 'gA'")
