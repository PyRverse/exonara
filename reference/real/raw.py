"""List the bins whose raw dispersions differ most from DEXSeq's. Exploratory.

Usage: python reference/real/raw.py R_DIR DATA_DIR NAME [NAME ...]

R_DIR holds the results of reference/core/fit.R. Printed are the bins outside the limit of
1e-6 + 1e-4 relative, then the five with the largest ratio, which can be inside it.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "core"))
from compare import load, quietly


def main(reference, data, *names):
    for name in names:
        inputs, r, _, _ = load(Path(data), Path(reference), name)
        ours = quietly(inputs).table
        raw = r.raw.where(r.tested)
        table = pd.DataFrame(
            {
                "exon_base_mean": ours.exon_base_mean,
                "raw": ours.dispersion_raw,
                "raw_R": raw,
                "ratio": np.exp(np.abs(np.log(ours.dispersion_raw / raw))),
                "final": ours.dispersion,
                "final_R": r.dispersion,
            }
        )
        outside = table[(table.raw - raw).abs() > 1e-6 + 1e-4 * raw]
        print(f"{name}: {len(outside)} outside")
        print(outside.sort_values("ratio").to_string())
        print("Largest ratios")
        print(table.nlargest(5, "ratio").to_string(), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
