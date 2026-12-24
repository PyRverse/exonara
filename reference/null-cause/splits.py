"""Random splits of one condition with the defaults and every setting of the protocol.

Usage: python reference/null-cause/splits.py KIND COUNTS.csv EXTRA_DIR SIZE FIRST LAST OUTPUT.csv

KIND is ``skin`` (the recount2 table S, with every setting of Q0 to Q4), ``table`` (R or C:
the defaults and estimated factors) or ``seqc`` (C, also with the site as covariate).
EXTRA_DIR holds bins76.csv, factors76.csv and sex.csv for ``skin``, sites.csv for ``seqc``,
and gets one file of default p-values per split in EXTRA_DIR/pvalues.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from study import factors, fit, load, split, summary, supplied, usage

from exonara import test_deu


def one_sample(result, counts, genes, condition):
    """Called bins whose p-value rises above 1e-3 when one sample is left out."""
    table = result.table
    called = table.index[table.padj < 0.05]
    driven = 0
    for name in called:
        gene = genes[name]
        part = counts[genes.reindex(counts.index) == gene]
        dispersion = supplied(table.dispersion, part.index)
        highest = 0.0
        for left in condition.index:
            keep = condition.index.drop(left)
            if condition[keep].value_counts().min() < 2:
                continue
            found = test_deu(
                part[keep],
                genes.reindex(part.index),
                condition[keep],
                dispersions=dispersion,
                size_factors=result.size_factors[keep],
            )
            highest = max(highest, found.table.pvalue.get(name, np.nan))
        driven += highest > 1e-3
    return len(called), driven


def settings(kind, counts, genes, condition, extra, size):
    """Name and options of each setting, built for this split."""
    yield "default", {}
    estimated = usage(counts, genes)
    for k in (1, 2) if size >= 5 else (1,):
        yield f"estimated factors, k={k}", {"covariates": factors(estimated, k, condition)}
    if kind == "seqc":
        sites = pd.read_csv(extra / "sites.csv", index_col="sample").site
        yield "site", {"covariates": sites[condition.index].to_frame()}
    if kind != "skin":
        return
    oracle = pd.read_csv(extra / "factors76.csv", index_col="sample")
    for k in (1, 2, 3, 5):
        yield f"oracle factors, k={k}", {"covariates": oracle.loc[condition.index].iloc[:, :k]}
    sex = pd.read_csv(extra / "sex.csv", index_col="sample").sex
    yield "sex", {"covariates": sex[condition.index].to_frame()}
    bins76 = pd.read_csv(extra / "bins76.csv", index_col="bin")
    yield "oracle dispersion", {"dispersions": supplied(bins76.dispersion_raw, counts.index)}


def main():
    kind, path, extra, size, first, last, output = sys.argv[1:]
    extra, size = Path(extra), int(size)
    counts, genes = load(path)
    (extra / "pvalues").mkdir(exist_ok=True)
    rows = []
    for number in range(int(first), int(last) + 1):
        names = split(counts.columns, size, number)
        condition = pd.Series(np.repeat(["a", "b"], size), index=names)
        part = counts[names]
        base = {"size": size, "split": number}
        default = None
        for setting, options in settings(kind, part, genes, condition, extra, size):
            try:
                result, caught = fit(part, genes, condition, **options)
            except ValueError as error:
                rows.append(base | {"setting": setting, "error": str(error)})
                continue
            rows.append(base | {"setting": setting} | summary(result, caught))
            if setting != "default":
                continue
            default = result
            table = result.table
            table[["exon_base_mean", "dispersion_raw", "dispersion_trend", "dispersion"]].join(
                table[["pvalue", "padj"]]
            ).to_csv(extra / "pvalues" / f"{kind}-{size}-{number:03d}.csv.gz")
            if kind == "skin" and number <= 20:
                calls, driven = one_sample(result, part, genes, condition)
                rows[-1] |= {"one_sample_calls": calls, "one_sample_driven": driven}
        if kind == "skin":
            table = default.table
            raw = supplied(table.dispersion_raw, part.index)
            larger = np.maximum(raw, supplied(table.dispersion, part.index))
            for setting, values in (("larger of raw and shrunken", larger), ("raw", raw)):
                result, caught = fit(part, genes, condition, dispersions=values)
                rows.append(base | {"setting": setting} | summary(result, caught))
            chosen = np.random.default_rng(50000 + 1000 * size + number).choice(
                sorted(genes.unique()), 25, replace=False
            )
            few = part[genes.reindex(part.index).isin(chosen)]
            result, caught = fit(few, genes, condition)
            rows.append(base | {"setting": "25 genes"} | summary(result, caught))
        pd.DataFrame(rows).to_csv(output, index=False)


if __name__ == "__main__":
    main()
