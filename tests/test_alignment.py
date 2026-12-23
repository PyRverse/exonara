"""Inputs are matched to the counts by label, never by position."""

import numpy as np
import pandas as pd
import pytest

from exonara import test_deu


@pytest.fixture
def labelled():
    """Unequal values everywhere, so that matching by position changes the result."""
    rng = np.random.default_rng(20261222)
    samples = [f"s{i}" for i in range(1, 8)]
    exons = [f"g{i // 3}:E{i % 3 + 1}" for i in range(18)]
    mean = rng.uniform(80, 600, size=(18, 1)) * np.linspace(0.7, 1.5, 7)
    mean[0:9:3, 3:] *= 3
    counts = pd.DataFrame(rng.negative_binomial(10, 10 / (10 + mean)), exons, samples)
    return {
        "counts": counts,
        "gene_ids": pd.Series([name.split(":")[0] for name in exons], exons),
        "condition": pd.Series([0, 0, 0, 1, 1, 1, 1], samples),
        "size_factors": pd.Series(np.linspace(0.7, 1.5, 7), samples),
        "dispersions": pd.Series(np.geomspace(0.02, 0.5, 18), exons),
    }


ORDER = {"counts": 7, "condition": 7, "size_factors": 7, "gene_ids": 18, "dispersions": 18}


def shuffled(size):
    return np.random.default_rng(1).permutation(size)


@pytest.mark.parametrize("name", ["condition", "gene_ids", "size_factors", "dispersions"])
def test_shuffled_metadata_gives_the_same_result(labelled, name):
    expected = test_deu(**labelled)
    order = shuffled(ORDER[name])
    assert (order != np.arange(len(order))).any()
    values = labelled[name]
    result = test_deu(**labelled | {name: values.iloc[order]})
    pd.testing.assert_frame_equal(result.table, expected.table, check_exact=True)
    pd.testing.assert_series_equal(result.size_factors, expected.size_factors, check_exact=True)

    # The same shuffled values under the original labels are a different analysis.
    moved = pd.Series(values.to_numpy()[order], values.index)
    by_position = test_deu(**labelled | {name: moved}).table
    # Sample effects absorb size factors in the test, so those only show in the mean.
    column = "exon_base_mean" if name == "size_factors" else "pvalue"
    assert not np.allclose(by_position[column], expected.table[column], atol=1e-3)


def test_shuffled_metadata_gives_the_same_estimated_dispersions(labelled):
    del labelled["dispersions"], labelled["size_factors"]
    expected = test_deu(**labelled)
    assert (expected.table.status == "ok").all()
    for name in ("condition", "gene_ids"):
        labelled[name] = labelled[name].iloc[shuffled(ORDER[name])]
    result = test_deu(**labelled)
    pd.testing.assert_frame_equal(result.table, expected.table, check_exact=True)


@pytest.mark.parametrize("axis", [0, 1])
def test_shuffled_counts_give_the_same_result(labelled, axis):
    expected = test_deu(**labelled)
    counts = labelled["counts"]
    order = shuffled(counts.shape[axis])
    result = test_deu(**labelled | {"counts": counts.take(order, axis=axis)})
    # The table follows the count rows; the size factors follow the count columns.
    assert list(result.table.index) == list(counts.take(order, axis=axis).index)
    assert list(result.size_factors.index) == list(counts.take(order, axis=axis).columns)
    table = result.table.loc[counts.index]
    pd.testing.assert_frame_equal(table, expected.table, check_exact=False, rtol=1e-6, atol=1e-6)
    pd.testing.assert_series_equal(
        result.size_factors[counts.columns], expected.size_factors, check_exact=True
    )


@pytest.mark.parametrize("axis", [0, 1])
def test_shuffled_counts_give_the_same_estimates(labelled, axis):
    del labelled["dispersions"], labelled["size_factors"]
    expected = test_deu(**labelled)
    assert (expected.table.status == "ok").all()
    # Attaching the estimated factors to the wrong samples must be visible.
    assert expected.size_factors.max() / expected.size_factors.min() > 1.5
    counts = labelled["counts"]
    moved = counts.take(shuffled(counts.shape[axis]), axis=axis)
    result = test_deu(**labelled | {"counts": moved})
    assert list(result.size_factors.index) == list(moved.columns)
    pd.testing.assert_series_equal(
        result.size_factors[counts.columns], expected.size_factors, rtol=1e-12
    )
    pd.testing.assert_frame_equal(
        result.table.loc[counts.index], expected.table, rtol=1e-6, atol=1e-6
    )


@pytest.mark.parametrize("name", ["condition", "gene_ids", "size_factors", "dispersions"])
def test_mismatched_labels_are_named(labelled, name):
    values = labelled[name]
    first = values.index[0]
    renamed = values.rename({first: "typo"})
    with pytest.raises(ValueError) as error:
        test_deu(**labelled | {name: renamed})
    assert f"missing from {name}: '{first}'" in str(error.value)
    assert "not in counts: 'typo'" in str(error.value)


def test_long_mismatches_are_shortened(labelled):
    condition = labelled["condition"]
    with pytest.raises(ValueError, match="'s3', 's4', 's5' and 2 more") as error:
        test_deu(**labelled | {"condition": condition.iloc[:2]})
    assert "not in counts" not in str(error.value)
    extra = pd.concat([condition, pd.Series(0, ["x1", "x2"])])
    with pytest.raises(ValueError, match="not in counts: 'x1', 'x2'$") as error:
        test_deu(**labelled | {"condition": extra})
    assert "missing from" not in str(error.value)


def test_numeric_labels_do_not_match_text_labels(labelled):
    numbers = labelled["condition"].set_axis(range(1, 8))
    counts = labelled["counts"].set_axis([str(i) for i in range(1, 8)], axis=1)
    with pytest.raises(ValueError, match="missing from condition: '1', '2', '3' and 4 more"):
        test_deu(counts, labelled["gene_ids"], numbers, dispersions=0.2)
