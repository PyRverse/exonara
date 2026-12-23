"""Summarize false calls in random splits, as docs/real-data-protocol.md says.

Usage: python reference/null-real/report.py PY_DIR R_DIR ALL_DIR NEW_OUTPUT_DIR

The folders hold the files of run.py, fit.R and run.py with all genes. Writes tables.md,
results.csv, dexseq.csv and all-genes.csv.
"""

import sys
from pathlib import Path

import pandas as pd
from scipy.stats import norm

ORDER = [
    "default",
    "padj below 0.01",
    "padj below 0.001",
    "count filter",
    "gene step first",
    "padj below 0.05 and twofold",
    "mean trend, no filter",
]


def read(folder):
    table = pd.concat([pd.read_csv(path) for path in sorted(folder.glob("*.csv"))])
    return table.sort_values(["size", "split", "setting"], ignore_index=True)


def interval(k, n):
    """Wilson's 95% interval of a share."""
    z = norm.ppf(0.975)
    centre = (k + z**2 / 2) / (n + z**2)
    half = z / (n + z**2) * (k * (n - k) / n + z**2 / 4) ** 0.5
    return centre - half, centre + half


def share(values):
    values = values.dropna()
    if values.empty:
        return "not measured"
    k, n = int((values > 0).sum()), len(values)
    low, high = interval(k, n)
    return f"{k} of {n}, {k / n:.0%} ({low:.0%} to {high:.0%})"


def rows(table, name):
    for size, part in table.groupby("size"):
        # Remedies that only choose among the calls of the default run have no p-values.
        known = part.tested.notna().all()
        small = f"{part.p_below_05.sum() / part.tested.sum():.1%}" if known else ""
        yield (
            f"| {size} against {size} | {name} | {share(part.calls_05)} | "
            f"{share(part.calls_10)} | {share(part.genes_05)} | "
            f"{part.calls_05.mean():.1f} | {part.calls_05.median():g} | {part.calls_05.max():g} | "
            f"{small} |"
        )


def different(ours, theirs):
    """Splits in which the two programs call other bins."""
    both = ours.merge(theirs, on=["size", "split"], suffixes=("", "_r"), validate="1:1")
    for row in both.itertuples():
        for level in ("05", "10"):
            a, b = (
                set("" if pd.isna(text) else text.split())
                for text in (getattr(row, f"bins_{level}"), getattr(row, f"bins_{level}_r"))
            )
            if a != b:
                yield (
                    f"- {row.size} against {row.size}, split {row.split}, padj < 0.{level}: "
                    f"Exonara {len(a)}, DEXSeq {len(b)}, shared {len(a & b)}; "
                    f"only in one: {', '.join(sorted(a ^ b))}"
                )


def main():
    python, r, whole, output = map(Path, sys.argv[1:])
    output.mkdir(parents=True)
    ours, theirs, complete = read(python), read(r), read(whole)
    head = [
        "| Samples | Run | Splits with a false exon call, padj < 0.05 | At padj < 0.1 | "
        "With a false gene, q < 0.05 | False exon calls, mean | median | most | p < 0.05 |",
        "| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |",
    ]
    lines = list(head)
    for setting in ORDER:
        lines += rows(ours[ours.setting == setting], f"Exonara, {setting}")
    default = ours[ours.setting == "default"]
    keys = theirs[["size", "split"]]
    lines += ["", "The splits that DEXSeq tested as well:", "", *head]
    lines += rows(default.merge(keys), "Exonara, default")
    lines += rows(theirs, "DEXSeq, default")
    lines += ["", "Splits in which the two call other bins:", ""]
    lines += list(different(default, theirs)) or ["None."]
    lines += ["", "All usable genes, first 10 splits:", "", *head, *rows(complete, "Exonara")]
    counts = default.groupby(["size", "trend"]).split.count()
    lines += ["", "Trend used with the defaults:", ""]
    lines += [f"- {size} against {size}, {trend}: {n}" for (size, trend), n in counts.items()]
    (output / "tables.md").write_text("\n".join(lines) + "\n")
    names = {"results.csv": ours, "dexseq.csv": theirs, "all-genes.csv": complete}
    for name, table in names.items():
        # The called bins of every split and remedy would make a large file.
        kept = table if name == "dexseq.csv" else table.drop(columns=["bins_05", "bins_10"])
        kept.to_csv(output / name, index=False)


if __name__ == "__main__":
    main()
