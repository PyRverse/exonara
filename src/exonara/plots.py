"""The gene figure of DEXSeq's plotDEXSeq. Needs matplotlib, an optional dependency."""

import math
import warnings
from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from exonara._usage import MAX_ROWS, stabilize, unstabilize
from exonara.fold_changes import group_usage, result_table

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure, SubFigure

    from exonara.model import DEUResult

PANELS = {
    "expression": "Fitted expression",
    "usage": "Fitted exon usage",
    "counts": "Normalized counts",
}
# Okabe and Ito's colors, made to be told apart by color-blind readers. Shapes help too.
COLORS = ["#0072B2", "#D55E00", "#009E73", "#56B4E9", "#E69F00"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
SIGNIFICANT, TESTED, UNTESTED, INK = "#AA3377", "#C2C2C2", "#FFFFFF", "#444444"
MOST_TRANSCRIPTS = 40


def _matplotlib() -> None:
    try:
        import matplotlib  # noqa: F401
    except ImportError as error:
        raise ImportError(
            'figures need matplotlib; install it with: python -m pip install "exonara[plot]"'
        ) from error


def _bins(table: pd.DataFrame, gene_id: str, annotation: pd.DataFrame | None):
    """Row numbers of the gene's bins and their positions, along the chromosome if known."""
    rows = np.flatnonzero((table.gene_id == gene_id).to_numpy())
    if not len(rows):
        raise ValueError(f"gene {gene_id!r} is not in the results")
    if annotation is None:
        return rows, None
    labels = table.index[rows]
    missing = labels.difference(annotation.index)
    if len(missing):
        raise ValueError(f"the annotation lacks bin {missing[0]!r}")
    places = annotation.loc[labels]
    if places.chrom.nunique() > 1 or places.strand.nunique() > 1:
        raise ValueError(f"gene {gene_id!r} has bins on more than one chromosome or strand")
    order = np.argsort(places.start.to_numpy(), kind="stable")
    return rows[order], places.iloc[order]


def _values(result: "DEUResult", rows: np.ndarray, kind: str, by, max_rows) -> tuple:
    """Values on the count scale, one row per line of the panel, with the group of each."""
    usage, used, levels, groups = group_usage(result, by, None, max_rows, rows)
    if kind == "counts":
        normalized = result.counts.iloc[rows] / result.size_factors
        return normalized.to_numpy().T, groups, levels
    if not len(used):
        raise ValueError(
            "the gene has fewer than two bins with reads, so there is no fit to show; "
            'use show="counts"'
        )
    fitted = usage.log_expression if kind == "expression" else usage.log_usage
    values = np.full((len(levels), len(rows)), np.nan)
    with np.errstate(over="ignore"):
        values[:, used] = np.exp(fitted)
    values[np.isinf(values)] = np.nan
    values[:, (result.counts.iloc[rows] == 0).all(axis=1).to_numpy()] = 0
    return values, np.arange(len(levels)), levels


def _ticks(highest: float, trend: object) -> list[float]:
    """Round counts from zero to the largest value, far enough apart on the axis."""
    top = stabilize(np.array(highest), trend)
    ticks = [0.0]
    candidates = [
        digit * 10.0**power
        for power in range(-1, math.ceil(math.log10(max(highest, 1))) + 1)
        for digit in (1, 2, 5)
    ]
    # Whole decades first, then the values between them where there is room.
    for wanted in ((1,), (1, 2, 5)):
        for value in candidates:
            digit = round(value / 10 ** math.floor(math.log10(value) + 1e-9))
            if value > highest or digit not in wanted or value in ticks:
                continue
            place = stabilize(np.array([value, *ticks]), trend) / top
            if np.abs(place[1:] - place[0]).min() > 0.09:
                ticks.append(value)
    return sorted(ticks)


def _color_map(levels: list[str], colors: Mapping[str, str] | None) -> list:
    if colors is not None:
        named = {str(level): color for level, color in colors.items()}
        missing = [level for level in levels if level not in named]
        if missing:
            raise ValueError(f"colors lacks the group {missing[0]!r}")
        return [named[level] for level in levels]
    if len(levels) <= len(COLORS):
        return COLORS[: len(levels)]
    from matplotlib import colormaps

    return [colormaps["viridis"](x) for x in np.linspace(0, 0.9, len(levels))]


def _draw_values(
    axes: "Axes", values: np.ndarray, groups: np.ndarray, levels: list[str], colors: list, trend
) -> None:
    """One step line per group or sample, with dotted lines from bin to bin."""
    n = values.shape[1]
    place = np.arange(n)[:, None] + np.array([-0.38, 0, 0.38, np.nan])
    joints = np.column_stack((place[:-1, 2], place[1:, 0], np.full(n - 1, np.nan)))
    named = set()
    single = len(values) == len(levels)
    size = 5 if n <= 40 else 3 if n <= 100 else 0
    for line, group in zip(values, groups, strict=True):
        # In front of the axis, which would hide the lines at zero.
        style = {"color": colors[group], "alpha": 1 if single else 0.7, "zorder": 3}
        label = levels[group] if group not in named else "_"
        named.add(group)
        axes.plot(
            place.ravel(),
            np.repeat(line, 4),
            label=label,
            linewidth=2 if single else 1.2,
            marker=MARKERS[group % len(MARKERS)] if size else None,
            markersize=size if single else size * 0.7,
            markevery=(1, 4),
            clip_on=False,
            **style,
        )
        ends = np.column_stack((line[:-1], line[1:], line[1:]))
        axes.plot(joints.ravel(), ends.ravel(), ":", linewidth=0.8, label="_", **style)
    highest = max(float(np.nanmax(values, initial=0)), 1.0) * 1.05
    axes.set_yscale(
        "function",
        functions=(
            lambda y: stabilize(np.maximum(y, 0), trend),
            lambda y: unstabilize(np.maximum(y, 0), trend),
        ),
    )
    axes.set_ylim(0, highest)
    ticks = _ticks(highest, trend)
    axes.set_yticks(ticks, [f"{tick:,g}" for tick in ticks])
    axes.set_yticks([], minor=True)
    axes.set_xlim(-0.5, n - 0.5)
    axes.grid(axis="y", color="#E7E7E7", linewidth=0.8)
    axes.set_axisbelow(True)
    for side in ("top", "right"):
        axes.spines[side].set_visible(False)


def _label_bins(axes: "Axes", names: list[str], significant: np.ndarray, width: float) -> None:
    """Name as many bins as fit, the significant ones first."""
    n = len(names)
    apart = max(1, math.ceil(n / (width * 5.5)))
    shown = []
    for i in [*np.flatnonzero(significant), *range(0, n, apart)]:
        if all(abs(i - other) >= apart for other in shown):
            shown.append(int(i))
    shown.sort()
    axes.set_xticks(shown, [names[i] for i in shown], rotation=90, fontsize=8)
    for i, text in zip(shown, axes.get_xticklabels(), strict=True):
        if significant[i]:
            text.set(color=SIGNIFICANT, fontweight="bold")


def _draw_model(axes: "Axes", blocks: Sequence[tuple[int, int]], fills: Sequence[str]) -> None:
    """Exons as boxes in genome coordinates on a line for the introns."""
    axes.plot([blocks[0][0], blocks[-1][1]], [0.5, 0.5], color=INK, linewidth=0.8, zorder=1)
    for (start, end), fill in zip(blocks, fills, strict=True):
        # The outline keeps very short exons visible.
        axes.axvspan(start, end, 0.1, 0.9, facecolor=fill, edgecolor=INK, linewidth=0.6, zorder=2)


def _short(text: str, longest: int) -> str:
    return text if len(text) <= longest else f"{text[: longest - 1]}\N{HORIZONTAL ELLIPSIS}"


def _transcripts(places: pd.DataFrame) -> dict[str, list[tuple[int, int]]]:
    """Exons of each transcript. Bins that touch are parts of one exon."""
    found: dict[str, list[tuple[int, int]]] = {}
    for start, end, names in zip(places.start, places.end, places.transcripts, strict=True):
        for name in filter(None, names.split("+")):
            blocks = found.setdefault(name, [])
            if blocks and blocks[-1][1] == start - 1:
                blocks[-1] = blocks[-1][0], end
            else:
                blocks.append((start, end))
    if len(found) > MOST_TRANSCRIPTS:
        warnings.warn(
            f"the gene has {len(found)} transcripts; only the first {MOST_TRANSCRIPTS} are shown",
            RuntimeWarning,
            stacklevel=3,
        )
    return dict(sorted(found.items())[:MOST_TRANSCRIPTS])


def plot_deu(
    result: "DEUResult",
    gene_id: str,
    annotation: pd.DataFrame | None = None,
    *,
    show: str | Sequence[str] = "expression",
    by: pd.Series | None = None,
    alpha: float = 0.1,
    transcripts: bool = False,
    colors: Mapping[str, str] | None = None,
    max_rows: float | None = MAX_ROWS,
    figure: "Figure | SubFigure | None" = None,
) -> "Figure | SubFigure":
    """Draw one gene bin by bin, as DEXSeq's ``plotDEXSeq``.

    The upper part has one column of equal width per bin and one line per group. Below it
    the bins are drawn at their place in the genome. Bins with an adjusted p-value below
    ``alpha`` are colored and have a shaded column.

    Parameters
    ----------
    result
        What ``test_deu`` returned.
    gene_id
        Gene to draw, as in ``result.table.gene_id``.
    annotation
        Table of ``read_annotation`` or ``ExonCounts.annotation``. Without it the gene model
        is left out.
    show
        One or more of ``"expression"`` (fitted mean count per group), ``"usage"`` (the same
        without changes of the whole gene, with a gap where it is not known) and ``"counts"``
        (normalized counts, one line per sample). Each gets its own panel.
    by
        Group of each sample, if not the tested condition.
    alpha
        Limit for the adjusted p-value.
    transcripts
        Also draw up to 40 transcripts below the gene model.
    colors
        Color for each group.
    max_rows
        As in ``estimate_fold_changes``.
    figure
        Empty matplotlib figure or subfigure to draw on. By default a new one is made.

    Returns
    -------
    The figure. Save it with ``figure.savefig("gene.pdf")``. The value axis has
    the variance-stabilized scale of DEXSeq, labelled with counts.
    """
    _matplotlib()
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    kinds = [show] if isinstance(show, str) else list(show)
    if not kinds or not set(kinds) <= set(PANELS):
        raise ValueError(f"show must name one or more of {tuple(PANELS)}")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1")
    table = result_table(result)
    rows, places = _bins(table, gene_id, annotation)
    if transcripts and places is None:
        raise ValueError("transcripts can be drawn with an annotation only")
    panels = [_values(result, rows, kind, by, max_rows) for kind in kinds]
    palette = _color_map(panels[0][2], colors)
    padj = table.padj.to_numpy()[rows]
    significant = padj < alpha
    models = _transcripts(places) if transcripts else {}

    heights = [3.0] * len(kinds)
    if places is not None:
        heights += [0.7, 0.35] + [0.25] * len(models)
    if figure is None:
        width = float(np.clip(3 + 0.2 * len(rows), 8, 20))
        figure = Figure(figsize=(width, sum(heights) + 1.3), layout="constrained")
    width = figure.bbox.width / figure.dpi
    grid = figure.add_gridspec(len(heights), 1, height_ratios=heights, hspace=0.02)

    trend = result.diagnostics.get("dispersion_trend")
    upper = [figure.add_subplot(grid[i]) for i in range(len(kinds))]
    for axes, kind, (values, groups, levels) in zip(upper, kinds, panels, strict=True):
        for i in np.flatnonzero(significant):
            axes.axvspan(i - 0.5, i + 0.5, color=SIGNIFICANT, alpha=0.1, linewidth=0)
        _draw_values(axes, values, groups, levels, palette, trend)
        axes.set_ylabel(PANELS[kind])
        axes.set_xticks([])
    names = [name.rpartition(":")[2] or name for name in table.index[rows].astype(str)]
    _label_bins(upper[-1], names, significant, width)

    strand = "" if places is None else f" ({places.chrom.iloc[0]}, {places.strand.iloc[0]} strand)"
    upper[0].set_title(_short(str(gene_id), 60) + strand, loc="left", fontsize=12)
    handles, texts = upper[0].get_legend_handles_labels()
    if significant.any():
        handles.append(Patch(facecolor=SIGNIFICANT))
        texts.append(f"padj < {alpha:g}")
    texts = [_short(text, 40) for text in texts]
    # As many entries side by side as fit, at about 0.09 inches a letter.
    fitting = int(width / (0.7 + 0.09 * max(map(len, texts))))
    columns = min(len(texts), max(1, fitting))
    figure.legend(handles, texts, loc="outside upper right", ncols=columns, frameon=False)
    if places is not None:
        lower = [figure.add_subplot(grid[i]) for i in range(len(kinds), len(heights))]
        _draw_places(lower, places, padj, significant, models)
    return figure


def _draw_places(
    axes: "list[Axes]",
    places: pd.DataFrame,
    padj: np.ndarray,
    significant: np.ndarray,
    models: dict[str, list[tuple[int, int]]],
) -> None:
    """Lines from the bin columns to the gene model, the model, and the transcripts."""
    from matplotlib.ticker import MaxNLocator

    links, model, *others = axes
    starts, ends = places.start.to_numpy(), places.end.to_numpy()
    margin = 0.005 * (ends.max() - starts.min()) + 0.5
    low, high = starts.min() - margin, ends.max() + margin
    n = len(places)
    for i in range(n):
        links.plot(
            [(i + 0.5) / n, ((starts[i] + ends[i]) / 2 - low) / (high - low)],
            [1, 0],
            color=SIGNIFICANT if significant[i] else "#999999",
            linewidth=1.2 if significant[i] else 0.6,
        )
    links.set(xlim=(0, 1), ylim=(0, 1))
    links.axis("off")
    fills = np.where(significant, SIGNIFICANT, np.where(np.isnan(padj), UNTESTED, TESTED))
    _draw_model(model, list(zip(starts, ends, strict=True)), fills)
    names = ["Bins", *(_short(name, 25) for name in models)]
    for track, blocks in zip(others, models.values(), strict=True):
        _draw_model(track, blocks, [INK] * len(blocks))
    for track, name in zip([model, *others], names, strict=True):
        track.set(xlim=(low, high), ylim=(0, 1), xticks=[])
        track.set_yticks([0.5], [name], fontsize=8)
        track.tick_params(length=0)
        track.spines[:].set_visible(False)
    last = axes[-1]
    last.set_xlabel("Position (bp)")
    last.spines["bottom"].set_visible(True)
    last.tick_params(axis="x", length=3)
    last.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    last.xaxis.set_major_formatter(lambda value, _: f"{value:,.0f}")
