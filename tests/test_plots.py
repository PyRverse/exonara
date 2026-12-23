"""What plot_deu draws, by the plotted values."""

import sys

import numpy as np
import pandas as pd
import pytest

from exonara import plot_deu, test_deu


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(5)
    names = [f"g{i // 6}:E{i % 6 + 1:03d}" for i in range(240)]
    genes = pd.Series([name.split(":")[0] for name in names], index=names)
    mean = np.repeat(rng.uniform(50, 800, (240, 1)), 8, axis=1)
    mean[2, 4:] /= 5
    size = 1 / (0.03 + 1 / mean)  # weakly used exons vary more
    values = rng.negative_binomial(size, size / (size + mean))
    values[4] = 0
    values[9, 4:] = 0
    condition = pd.Series(["a"] * 4 + ["b"] * 4, index=[f"s{i}" for i in range(8)])
    result = test_deu(pd.DataFrame(values, names, condition.index), genes, condition)
    start = np.tile(np.arange(6) * 300 + 1, 40)
    annotation = pd.DataFrame(
        {
            "gene_id": genes,
            "chrom": "chr1",
            "start": start,
            "end": start + np.tile([99, 299, 99, 99, 99, 0], 40),
            "strand": "-",
            "transcripts": np.tile(["t1+t2", "t1+t2", "t2", "t1", "t1", "t1"], 40),
        }
    )
    return result, annotation


@pytest.fixture
def figure():
    """matplotlib's own figure class, which needs no display."""
    pytest.importorskip("matplotlib")
    from matplotlib.figure import Figure

    return Figure(layout="constrained")


def lines(axes):
    """Height of every named line at each bin."""
    return {
        line.get_label(): line.get_ydata()[::4]
        for line in axes.get_lines()
        if not line.get_label().startswith("_")
    }


def span(patch):
    """First and last position of a box, whichever class matplotlib used for it."""
    x = patch.get_patch_transform().transform_path(patch.get_path()).vertices[:, 0]
    return x.min(), x.max()


def test_expression_panel_shows_fitted_means(data, figure):
    result, annotation = data
    drawn = plot_deu(result, "g0", annotation, figure=figure)
    assert drawn is figure
    values = lines(figure.axes[0])
    assert list(values) == ["a", "b"]
    normalized = result.counts.iloc[:6] / result.size_factors
    # With similar library sizes the fitted mean is close to the plain one.
    for label, columns in (("a", slice(0, 4)), ("b", slice(4, 8))):
        plain = normalized.iloc[:, columns].mean(axis=1)
        np.testing.assert_allclose(values[label], plain, rtol=0.05)
    assert values["a"][4] == values["b"][4] == 0
    assert [text.get_text() for text in figure.axes[0].get_xticklabels()] == [
        f"E{i:03d}" for i in range(1, 7)
    ]


def test_usage_panel_differs_by_the_fold_change(data, figure):
    result, _ = data
    plot_deu(result, "g0", show="usage", figure=figure)
    values = lines(figure.axes[0])
    tested = result.table.log2_fold_change.iloc[:6].notna().to_numpy()
    change = np.log2(values["b"][tested] / values["a"][tested])
    np.testing.assert_allclose(change, result.table.log2_fold_change.iloc[:6][tested], atol=1e-9)


def test_exon_without_reads_in_a_group_is_drawn_at_zero(data, figure):
    result, _ = data
    plot_deu(result, "g1", show=["expression", "usage"], figure=figure)
    for axes in figure.axes:
        values = lines(axes)
        assert values["b"][3] == 0 and values["a"][3] > 0


def test_counts_panel_has_one_line_per_sample(data, figure):
    result, _ = data
    plot_deu(result, "g3", show="counts", figure=figure)
    solid = [line.get_ydata()[::4] for line in figure.axes[0].get_lines()[::2]]
    normalized = result.counts.iloc[18:24] / result.size_factors
    np.testing.assert_allclose(np.array(solid), normalized.to_numpy().T)
    assert list(lines(figure.axes[0])) == ["a", "b"]


def test_called_bins_and_gene_model(data, figure):
    from matplotlib.colors import same_color

    from exonara.plots import SIGNIFICANT, TESTED, UNTESTED

    result, annotation = data
    plot_deu(result, "g0", annotation, transcripts=True, figure=figure)
    called = np.flatnonzero(result.table.padj.iloc[:6] < 0.1)
    assert 2 in called
    top, links, model, first, second = figure.axes
    assert [span(patch) for patch in top.patches] == [(i - 0.5, i + 0.5) for i in called]
    boxes = [span(box) for box in model.patches]
    np.testing.assert_allclose(boxes, annotation[["start", "end"]].iloc[:6])
    for i, box in enumerate(model.patches):
        wanted = UNTESTED if i == 4 else SIGNIFICANT if i in called else TESTED
        assert same_color(box.get_facecolor(), wanted)
    # Bins 2 and 3 touch and are one exon of transcript 2.
    assert [len(first.patches), len(second.patches)] == [5, 2]
    assert [axes.get_yticklabels()[0].get_text() for axes in (model, first, second)] == [
        "Bins", "t1", "t2"
    ]  # fmt: skip
    assert len(links.get_lines()) == 6


def test_other_variable_and_colors(data, figure):
    result, _ = data
    by = pd.Series(list("xyzxyzxy"), index=result.counts.columns)
    plot_deu(result, "g0", by=by, colors={"x": "k", "y": "r", "z": "b"}, figure=figure)
    named = [line for line in figure.axes[0].get_lines() if line.get_label() in "xyz"]
    assert [line.get_color() for line in named] == ["k", "r", "b"]


def test_text_is_inside_the_figure_and_does_not_overlap(data):
    pytest.importorskip("matplotlib")
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    result, annotation = data
    by = pd.Series([f"a rather long group name {i}" for i in range(8)], result.counts.columns)
    figure = plot_deu(result, "g0", annotation, by=by, transcripts=True)
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    renderer = canvas.get_renderer()
    texts = [figure.axes[0].title, *figure.legends[0].get_texts()]
    texts += [figure.axes[0]._left_title, *figure.axes[0].get_xticklabels()]
    boxes = [text.get_window_extent(renderer) for text in texts if text.get_text()]
    for i, box in enumerate(boxes):
        assert box.x0 >= 0 and box.y0 >= 0
        assert box.x1 <= figure.bbox.x1 and box.y1 <= figure.bbox.y1
        assert not any(box.overlaps(other) for other in boxes[:i])


def test_unusable_requests_are_errors(data):
    pytest.importorskip("matplotlib")
    result, annotation = data
    for options, message in [
        ({"gene_id": "none"}, "'none' is not in the results"),
        ({"gene_id": "g0", "show": "splicing"}, "show must name"),
        ({"gene_id": "g0", "transcripts": True}, "with an annotation only"),
        ({"gene_id": "g0", "annotation": annotation.iloc[1:]}, "lacks bin 'g0:E001'"),
        ({"gene_id": "g0", "colors": {"a": "k"}}, "lacks the group 'b'"),
    ]:
        with pytest.raises(ValueError, match=message):
            plot_deu(result, **options)


def test_missing_matplotlib_is_explained(data, monkeypatch):
    monkeypatch.setitem(sys.modules, "matplotlib", None)
    with pytest.raises(ImportError, match=r"exonara\[plot\]"):
        plot_deu(data[0], "g0")
