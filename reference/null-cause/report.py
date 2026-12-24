"""Tables of the null-cause study from the files of splits.py and simulate.py.

Usage: python reference/null-cause/report.py OUTPUT.md RESULT.csv [RESULT.csv ...]

The data set of each file is the part of its name before the first dash.
"""

import sys
from pathlib import Path

import pandas as pd
from study import wilson

NAMES = {
    "skin": "S, recount2 skin",
    "sim": "simulated like S",
    "rcounts": "R-counts",
    "rcoverage": "R-coverage",
    "ccounts": "C-counts",
    "ccoverage": "C-coverage",
}


def measures(part):
    used = part[part.error.isna()] if "error" in part else part
    found = int((used.calls_05 > 0).sum())
    low, high = wilson(found, len(used))
    expected = used.tested.sum()
    return {
        "splits": len(used),
        "errors": len(part) - len(used),
        "with a call": found,
        "rate": f"{found / len(used):.0%} ({low:.0%} to {high:.0%})" if len(used) else "",
        "mean calls": round(used.calls_05.mean(), 1),
        "median": used.calls_05.median(),
        "most": used.calls_05.max(),
        "tail ratio 1e-3": round(used.p_below_1e3.sum() / (expected * 1e-3), 1),
        "tail ratio 1e-4": round(used.p_below_1e4.sum() / (expected * 1e-4), 1),
        "p < 0.05": f"{used.p_below_05.sum() / expected:.1%}",
    }


def markdown(table):
    """A table in Markdown, numbers right-aligned."""
    lines = ["| " + " | ".join(table.columns) + " |"]
    lines.append(
        "| "
        + " | ".join("---:" if pd.api.types.is_numeric_dtype(t) else "---" for t in table.dtypes)
        + " |"
    )
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in table.itertuples(False)]
    return "\n".join(lines) + "\n"


def main():
    output, *paths = sys.argv[1:]
    frames = []
    for path in paths:
        frame = pd.read_csv(path)
        frame["data"] = NAMES[Path(path).name.split("-")[0]]
        frames.append(frame)
    table = pd.concat(frames, ignore_index=True)
    if "error" not in table:
        table["error"] = pd.NA
    rows = [
        {"data": data, "size": f"{size} against {size}", "setting": setting} | measures(part)
        for (data, size, setting), part in table.groupby(["data", "size", "setting"], sort=False)
    ]
    result = pd.DataFrame(rows)
    result.to_csv(Path(output).with_suffix(".csv"), index=False)
    with open(output, "w", encoding="utf-8") as file:
        file.write(markdown(result))
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
