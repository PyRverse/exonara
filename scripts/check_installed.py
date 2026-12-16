# Adapted from https://github.com/PyRverse/saturna/pull/8 (GPL-3.0-or-later).
"""Run the quickstart in an isolated interpreter outside the checkout."""

import runpy
import sysconfig
import tomllib
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

import exonara

root = Path(__file__).resolve().parents[1]
module = Path(exonara.__file__).resolve()
site = Path(sysconfig.get_path("purelib")).resolve()
if (
    Path.cwd().is_relative_to(root)
    or module.is_relative_to(root)
    or not module.is_relative_to(site)
):
    raise RuntimeError(f"Expected an external install, loaded {module}")
expected = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
if not exonara.__version__ == version("exonara") == expected:
    raise RuntimeError("Package and distribution versions must match pyproject.toml")

result = runpy.run_path(str(root / "examples/quickstart.py"))["result"]

expected_table = pd.read_csv(
    root / "reference/fixtures/estimated_dispersion.csv", index_col="feature_id"
)
if not result.table.index.equals(expected_table.index):
    raise ValueError("Exon order changed")
np.testing.assert_allclose(result.table.padj, expected_table.padj, atol=1e-5, rtol=1e-4)
np.testing.assert_array_equal(result.table.padj < 0.05, expected_table.padj < 0.05)
print(f"Installed exonara {expected} at {module} passed the quickstart checks")
