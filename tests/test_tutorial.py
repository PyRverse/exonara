"""Run every Python block of docs/tutorial.md in order, on its files."""

import re
import shutil
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]


def test_every_block_of_the_tutorial_runs(tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    folder = tmp_path / "tutorial"
    shutil.copytree(ROOT / "examples" / "tutorial", folder)
    monkeypatch.chdir(folder)
    text = (ROOT / "docs" / "tutorial.md").read_text(encoding="utf-8")
    names = {}
    for block in re.findall(r"```python\n(.*?)```", text, re.S):
        exec(compile(block, "docs/tutorial.md", "exec"), names)
    # What the text says about the simulated genes.
    changed = {f"gene{i:02d}" for i in range(1, 11)}
    called, genes = names["called"], names["genes"]
    joined = {"gene40+gene42", "gene60+gene62"}
    assert changed | joined <= set(called.gene_id)
    assert set(names["joined"].gene_id) == joined
    assert changed <= set(genes.index[genes < 0.1])
    strongest = called[called.gene_id.isin(changed)].drop_duplicates("gene_id")
    assert (strongest.log2_fold_change < 0).all()
    assert (folder / "gene04.png").stat().st_size > 10_000
    assert (folder / "exon_usage.csv").exists()
