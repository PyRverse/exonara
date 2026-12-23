"""Summarize the false calls, as docs/null-protocol.md says.

Usage: python reference/null/report.py RESULTS_DIR R_RESULT.csv NEW_OUTPUT_DIR

RESULTS_DIR holds the files of run.py. Writes results.csv, dexseq.csv and tables.md.
"""

import sys
from pathlib import Path

import pandas as pd
from scipy.stats import norm

TEXT = {"error": str, "calls_05": str, "calls_10": str}


def read(path):
    table = pd.read_csv(path, dtype=TEXT, keep_default_na=False, na_values={"tested": "NA"})
    for level in ("05", "10"):
        table[f"n_{level}"] = table[f"calls_{level}"].str.split().str.len()
    return table


def interval(k, n):
    """Wilson's 95% interval of a share."""
    z = norm.ppf(0.975)
    centre = (k + z**2 / 2) / (n + z**2)
    half = z / (n + z**2) * (k * (n - k) / n + z**2 / 4) ** 0.5
    return centre - half, centre + half


def share(found, level):
    k, n = int(found.sum()), len(found)
    low, high = interval(k, n)
    text = f"{k} of {n}, {k / n:.1%} ({low:.1%} to {high:.1%})"
    return f"**{text}**" if low > level else text


def rows(table, name):
    for size, part in table.groupby("size"):
        good = part[part.error == ""]
        tested = pd.to_numeric(good.tested).sum()
        yield (
            f"| {size} against {size} | {name} | {share(good.n_05 > 0, 0.05)} | "
            f"{share(good.n_10 > 0, 0.1)} | {share(pd.to_numeric(good.genes_05) > 0, 0.05)} | "
            f"{share(pd.to_numeric(good.genes_10) > 0, 0.1)} | {good.n_05.mean():.2f} | "
            f"{good.n_05.max()} | {pd.to_numeric(good.p_below_05).sum() / tested:.2%} | "
            f"{len(part) - len(good)} |"
        )


def main():
    folder, r_file, output = map(Path, sys.argv[1:])
    output.mkdir(parents=True)
    ours = pd.concat([read(path) for path in folder.glob("*-*.csv")]).sort_values(
        ["size", "set", "setting"]
    )
    theirs = read(r_file).sort_values(["size", "set"])
    header = (
        "| Samples | Run | Exon padj < 0.05 | Exon padj < 0.1 | Gene q < 0.05 | Gene q < 0.1 | "
        "False exon calls at 0.05, mean | most | p < 0.05 | Errors |"
    )
    lines = ["Data sets with at least one false call, with 95% intervals:", "", header]
    lines += ["| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: |"]
    for setting, part in ours.groupby("setting"):
        lines += rows(part, f"Exonara, {setting}")
    default = ours[ours.setting == "default"]
    both = default.merge(theirs, on=["size", "set"], suffixes=("", "_r"))
    lines += ["", "The data sets that DEXSeq tested as well:", "", *lines[2:4]]
    lines += rows(both[default.columns], "Exonara, default")
    lines += rows(theirs, "DEXSeq, default")
    lines += ["", "Data sets where the two call different bins:", ""]
    different = 0
    for row in both.itertuples():
        for level in ("05", "10"):
            a = set(getattr(row, f"calls_{level}").split())
            b = set(getattr(row, f"calls_{level}_r").split())
            if a != b:
                different += 1
                lines.append(
                    f"- {row.size} against {row.size}, set {row.set}, padj < 0.{level}: "
                    f"Exonara {len(a)}, DEXSeq {len(b)}, shared {len(a & b)}"
                )
    lines += [] if different else ["None."]
    other = both[both.trend != both.trend_r]
    lines += ["", f"Data sets with another type of trend: {len(other)}."]
    counts = default.groupby(["size", "trend"]).set.count()
    lines += ["", "Trend used by Exonara with the defaults:", ""]
    lines += [f"- {size} against {size}, {trend}: {n}" for (size, trend), n in counts.items()]
    (output / "tables.md").write_text("\n".join(lines) + "\n")
    ours.drop(columns=["n_05", "n_10"]).to_csv(output / "results.csv", index=False)
    theirs.drop(columns=["n_05", "n_10"]).to_csv(output / "dexseq.csv", index=False)


if __name__ == "__main__":
    main()
