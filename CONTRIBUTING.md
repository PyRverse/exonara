# Contributing

Start from the documented support matrix. Changes to scientific behavior require
a stated model, upstream source/citation review, an R reference generator, and
explicit numerical acceptance criteria. Preserve failed cases rather than
silently relaxing tolerances. Add unit or invariant tests for meaningful behavior,
especially boundaries, identifiers, and model nesting.

```sh
python -m pip install -e '.[dev]'
python -m pytest
python -m ruff check .
python -m ruff format --check .
python -m build
```

Keep Python runtime installation independent of R. R is required only to
regenerate reference evidence. Record source and dataset licenses, retain
attribution, and submit changes under the project's GPL-3.0-or-later terms.
Claims of expanded support must include validation and independent review.

## Test an installed build

Start in a clean Git checkout with the development dependencies installed and
an empty `dist/`. Run `python -m build` and `bash scripts/check_distributions.sh`.
On Python 3.11, repeat with
`bash scripts/check_distributions.sh numpy==1.26.0 scipy==1.11.0 pandas==2.1.0`.

Each archive is installed into a fresh temporary environment outside the
checkout. The check verifies the installed version, import location and
quickstart adjusted p-values against the DEXSeq fixture.
CI keeps installation logs in the `installed-<version>` artifacts.

Stage intended new files before running the archive check. It compares
the source distribution with the Git file list and the wheel with package
files, license texts and metadata. Review tracked inputs for redistribution
rights and sensitive data. Automated path checks cannot establish either.
