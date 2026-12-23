# Which dispersion search decisions change the results

Investigation for [#17](https://github.com/PyRverse/exonara/issues/17),
following the [simulation study](../simulation/README.md) and #10. It covers
seed 86501 at residual df 3 and 4, both archived 24-seed sets and both
Pasilla arms. DEXSeq 1.58.0 and DESeq2 1.52.0 on R 4.6.1 are the reference.
**The runtime, budgets and archived failures are unchanged.** The study describes the
scalar code of 0.1.0rc2, which is now in `tests/scalar_model.py`.

## Finding

Two decisions matter, and they matter in different data:

- **Simulations (72 bins):** whether the last raw search ends after exactly one
  iteration. Both tools then discard its result and use a grid. Opposite choices
  account for 634 of 635 failed bins.
- **Pasilla (25,353 bins):** opposite grid choices do not explain the failures,
  because one bin barely moves a trend shared by so many. The two largest of the
  five failures come from the limit that stops the raw alternation.

### The grid choice

1. The raw estimate alternates between fitting means and searching for the
   dispersion. The last search usually starts at an estimate that has already
   converged.
2. If its first full step is accepted, the gain is below 1e-6 and the search
   ends at iteration 1. Both tools treat one iteration as nonconvergence and
   use the grid. If the step is rejected, the search shortens it, ends later
   and keeps the precise estimate.
3. Near a converged start the step changes the objective by about
   `score² × (1 − c/2)`, where `c` is the curvature in log dispersion. The step
   is accepted when `c` is below about 2.
4. When `score²` or `1 − c/2` is tiny, the change is below the rounding error
   of the objective. Python and R can then decide differently.
5. The grid moves that raw estimate by a few percent. The mean trend is shared,
   so one bin shifts nearly every final dispersion in the run.

At residual df 3, e19 restarted in R with a score of 3.0e-6. R accepted a step
with zero measured gain and used the grid (0.22624). Python measured −4.8e-13,
rejected it and kept 0.23189. That single difference moved 70 of 72 final
dispersions out of budget.

### Why low residual df is affected most

Curvature grows with residual df and is near the critical value 2 at the
designs studied. Bins below have a converged start (absolute score < 1e-3) and
are above the dispersion floor.

| Residual df | Bins | Median curvature | R used the grid |
| ---: | ---: | ---: | ---: |
| 2 | 915 | 1.12 | 94% |
| 3 | 36 | 1.61 | 81% |
| 4 | 935 | 2.16 | 26% |

The curvature rule predicts R's choice for 1,880 of these 1,886 bins. In all six
misses the predicted objective change is below 1e-10.

## Effect on results

"R raw where the grid differs" replaces Python's raw estimate with R's only in
bins where the two made opposite grid choices. Python's fitted means are kept.
It is a **diagnostic**, not a result.

| Data | Runs failed | Bins outside | Opposite grid choices | Outside with R raw in those bins |
| --- | ---: | ---: | ---: | ---: |
| 86501, residual df 3 | 1 of 1 | 70 | 1 | 0 |
| 86501, residual df 4 | 0 of 1 | 0 | 0 | 0 |
| Original 24 seeds | 6 of 24 | 424 | 7 | 0 |
| Additional 24 seeds | 3 of 24 | 141 | 3 | 1 |
| Pasilla, estimated arm | 1 of 1 | 5 | 5 | 4 |

All 50 simulated runs had valid fits in both tools and the same outlier flags
and BH decisions at 0.05. The failed-bin counts reproduce the archived reports.

- **86407 g16:e47** is the one failure with another cause. R stopped
  alternating because its log change was 0.049998, just within the 0.05 limit.
  Python's change was just over the limit, so it ran a third round.
- **86312 g22:e66** made opposite grid choices, but the trend moved too little
  to break a budget.
### Pasilla

The estimated arm reproduces the archived five failures, 67 identical BH
discoveries and no outlier flags. None of the five has an opposite grid choice.
Replacing all raw estimates with R's leaves five failures, so these arise in
steps the substitution does not cover, such as the fitted means.

| Bin | Relative final difference | Cause |
| --- | ---: | --- |
| FBgn0041171:005 | 2.1e-3 | Raw alternation: R's log change was 0.05003 and it ran another round. Python's was 0.04995 and it stopped |
| FBgn0000289:015 | 2.2e-4 | The same limit: 0.050001 in R, 0.049997 in Python |
| FBgn0011227:002 | 1.3e-4 | Equal raw estimates. Differs after the raw stage, just above the budget of 1.2e-4 |
| FBgn0011227:001 | 1.2e-4 | As above |
| FBgn0010256:001 | 1.2e-4 | As above, budget 1.1e-4 |

For the last three, small differences in fitted means and in where each final
search stopped are possible causes. They were not separated.

The [archived report](../pasilla/report.md) inferred R's grid use from its
output and listed 301 bins and six disagreements. The direct trace shows 302 and
five. FBgn0025683:009 used the grid in both tools, but its grid value fell below
the threshold used for the inference. The archive is unchanged.

The fixed arm supplies dispersions, so no search runs. A rerun reproduced its
archived endpoints exactly, including the one failed p-value.

## The grid value is less accurate

In all 1,132 converged simulated bins where Python used the grid, the grid
value had a lower adjusted profile likelihood than the search result it
replaced. The log dispersion moved by 0.029 on average and 0.058 at most, which
is the resolution of the fine grid. On Pasilla the grid value was worse in 260 of
264 such bins. In the other four the grid found a better value, so the fallback
also has a use. This is inherited DESeq2 behavior. Removing it
would improve the optimization and reduce agreement with DEXSeq.

## Recommendation

**Keep the runtime search as it is.**

- No rule based on the exact objective can match R in every bin, because R's
  own choice is decided by rounding in some of them. The alternation limit has
  the same problem for changes very close to 0.05.
- Choosing by curvature instead of the measured gain would be deterministic.
  Among converged bins it differs from R less often than the runtime does: 4
  rather than 7 on the original seeds, 2 rather than 3 on the additional seeds and
  1 rather than 5 on Pasilla. It was derived after seeing the simulations, would
  still leave failures there and would not fix Pasilla. This is the candidate to
  test if agreement needs to improve.
- Skipping the grid for converged searches is statistically cleaner but would
  depart from DEXSeq in most bins at residual df 2 and 3. It would be a
  different method and needs its own proposal.
- When agreement with a DEXSeq run matters, supply its dispersions. That
  bypasses this search.

Either change would need a separate review with new holdout data. The residual
df 3 test stays a non-strict expected failure.

The same 50 runs under NumPy 1.26.0 and SciPy 1.12.0 gave the same grid choice
in every bin as NumPy 2.4.6 and SciPy 1.17.1. Other processors and
libraries were not tested.

## Files and reproduction

- [trace.R](trace.R) records each `DESeq2:::fitDispWrapper` call. It observes
  arguments and return values and leaves the calls unchanged. Its estimates
  equal the archived boundary and Pasilla values exactly and the simulation
  values within 5e-15 relative (those archives store 15 digits).
- [replay.py](replay.py) repeats Python's searches and stops unless every one
  equals the runtime result bit for bit.
- [boundary/](boundary) holds the R trace for seed 86501. `start`, `end` are
  log dispersions, `round` is the call order, and `accepted` counts accepted
  steps.
- [summary.json](summary.json) has all budgets and counts per run, and
  [decisions.csv](decisions.csv) has every bin with an opposite grid choice or a
  raw estimate outside its budget, and the failed Pasilla bins.

```sh
work=$(mktemp -d)
Rscript --vanilla reference/simulation/generate.R "$work"
Rscript --vanilla reference/simulation/generate.R "$work" --holdout
cp reference/simulation/boundary-df?.csv "$work"
Rscript --vanilla reference/search/trace.R "$work/trace" "$work"/*.csv
export OPENBLAS_NUM_THREADS=1
PYTHONPATH=tests python reference/search/replay.py "$work/python" --trace "$work/trace" --jobs 8 "$work"/*.csv
```

The last command exits 1 for the retained failures. For Pasilla, build
`counts.csv` with [check_pasilla.py](../check_pasilla.py) and pass it to both
scripts. That replay takes about 70 minutes on one core.
