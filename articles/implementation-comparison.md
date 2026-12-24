# TROP implementations compared: the paper, Python, Stata and R

The Triply RObust Panel (TROP) estimator of [Athey, Imbens, Qu and
Viviano (2026)](https://doi.org/10.1002/jae.70061) is available in four
places:

- **The paper**, which defines the estimator, its weights and its
  leave-one-out cross-validation.
- **Python**: the official [`trop`](https://pypi.org/project/trop/)
  package
  ([zhaonanq/TROP-Estimator](https://github.com/zhaonanq/TROP-Estimator)).
- **Stata**: the official `trop` command
  ([justinwaddy/TROP](https://github.com/justinwaddy/TROP)).
- **R**: this package, `cfcompare`, an independent implementation that
  is not affiliated with the authors of the paper.

The implementations make different choices where the paper leaves room
(how weights are anchored when many cells are treated, how penalties are
cross-validated, how inference is done), and those choices change
between releases. This page records them as **dated snapshots**: each
table describes the four implementations as they stood at that date, and
older snapshots are kept unchanged so that the evolution stays visible.
Jump to the [latest snapshot](#as-of-october-2026).

## As of July 2026

Python `trop` v0.1.9, Stata `trop` v0.2.5, cfcompare 0.1.0.9006.

|  | TROP Paper | Python | Stata | R (cfcompare) |
|:---|:---|:---|:---|:---|
| **Solver** | Silent | CVXPY using SCS or OSQP | FISTA (accelerated proximal gradient) | Soft-impute-style proximal gradient (base R only) |
| **Weight anchoring** | Per-cell | Pooled only | Pooled (default) and per-cell (option) | Auto (choosing per-cell or pooled by treated-cell count) by default; per-cell and pooled as options |
| **CV criterion** | LOOCV | Placebo resampling (default) and k-fold (option) | Placebo resampling (default) and k-fold (option) for pooled; LOOCV for per-cell | LOOCV (default) and placebo resampling (option) |
| **Placebo pattern for staggered treatment** | N/A (LOOCV) | Common block | Actual per-unit patterns | Actual per-unit patterns; warning under LOOCV + staggered |
| **Outcome pre-processing** | Raw Y | Raw Y | Standardized (default) and raw Y (option) | Raw Y (default) and standardized (option) |
| **Covariates** | Yes | No | No | Yes |
| **Inference** | Bootstrap | None | Bootstrap | Bootstrap or jackknife (when available) |

## What changed between July and October 2026

**Python `trop`**

- v0.1.10 (July 2026): Monte Carlo simulation tools that generate panels
  from features of a real dataset, to compare estimators; the estimator
  objective rewritten with `cvxpy.sum_squares`.
- v0.1.11 (September 2026): unit-level bootstrap inference,
  `trop.bootstrap` (controls-only resampling by default, or stratified).
  The repository moved to
  [zhaonanq/TROP-Estimator](https://github.com/zhaonanq/TROP-Estimator).

**Stata `trop`**

- v0.2.6 (August 2026): in the pooled `group(time)` mode, unit distances
  now mask the other treated units and the target periods; new
  `pooled_treat_distance(unit() time())` option to override a group’s
  distance to itself.
- v0.2.7 (August 2026): adaptive cross-validation search,
  `vce(jackknife)`, progress bars.
- v0.2.8 (August 2026): the adaptive search starts with a sweep of the
  full grids.
- v0.2.9 (September 2026): in `group(time)`, the treated units are
  masked from the fit and the effect is estimated from the residual.

**cfcompare**

- 0.2.0 (October 2026): pooled anchoring per *treatment spell* (Stata’s
  `group(time)` estimands, with per-spell effects in `fit$tau_groups`);
  pooled time weights centred on the spell midpoint;
  `pooled_treat_distance`; controls-only bootstrap resampling;
  delete-one-unit jackknife over every unit. See the
  [changelog](https://takuma1102.github.io/cfcompare/news/index.md) for
  details.
- 0.2.1 (October 2026): this website; the comparison tables moved here
  from the README.

## As of October 2026

Python `trop` v0.1.11, Stata `trop` v0.2.9, cfcompare 0.2.1.

|  | TROP Paper | Python (v0.1.11) | Stata (v0.2.9) | R (cfcompare 0.2.1) |
|:---|:---|:---|:---|:---|
| **Solver** | Silent | CVXPY (SCS for finite `lambda_nn`, OSQP for `lambda_nn = Inf`), `sum_squares` formulation | FISTA (accelerated proximal gradient with adaptive restart), warm-start nuclear path | Soft-impute-style proximal gradient (base R only; optional truncated SVD via `RSpectra`), warm-start nuclear path |
| **Estimands / weight anchoring** | Per-cell | Pooled only, over a single trailing block (`treated_periods`) | `group(time)` (default): one pooled estimand per *treatment spell* (same start and end, pooled across units), cell-weighted average; `group(cell)`: per-cell | Auto (per-cell when at most `max_cells` treated cells, else pooled) by default; `anchor = "per_cell"` or `"pooled"` (per treatment spell, as Stata’s `group(time)`; per-spell effects in `fit$tau_groups`) |
| **Pooled unit distance** | N/A (per-cell eq. (3)) | RMS distance to the average treated path over the pre-periods | RMS distance to the group’s average path over the periods in which no group member is treated; each comparison unit’s own treated cells masked (v0.2.6) | Same as Stata; identical to Python on a block design |
| **Pooled time-weight centre** | N/A (per-cell `abs(t - s)`) | `T - tp/2` (half a period after the block midpoint) | Spell midpoint `(first + last)/2` (v0.2.4) | Spell midpoint by default; `trop_control(time_center = "python")` reproduces the Python convention, which [`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md) always uses |
| **Own-group distance** | N/A | Treated units compared with their own average (non-zero in general) | Same; `pooled_treat_distance(unit(#) time(#))` overrides the members’ unit distance and the in-spell time distance (v0.2.6) | Same; `trop_control(pooled_treat_distance = list(unit =, time =))` |
| **Units with no usable comparison period** | Undefined (0/0) | Not applicable (block design: every unit shares the pre-periods) | Unit weight set to 0 when `lambda_unit > 0` (included when `lambda_unit = 0`) | Largest finite distance (smallest positive weight) |
| **Other treated cells in the fit** | Excluded | Excluded (block design) | Excluded; tau is the mean residual over the target cells (v0.2.9) | Excluded; tau is the mean residual over the target cells |
| **CV criterion** | LOOCV | Placebo resampling (default), k-fold; cycle, joint or adaptive search | Placebo resampling (default) or k-fold for `group(time)`; LOOCV for `group(cell)`; cycle, joint or adaptive search | LOOCV (default) or placebo resampling (`cv_method = "placebo"`); coordinate-descent (cycle) search |
| **Placebo pattern for staggered / general treatment** | N/A (LOOCV) | Common trailing block | Actual per-unit patterns, grouped by treatment spell | Actual per-unit patterns, grouped by treatment spell; warning under LOOCV + staggered |
| **Outcome pre-processing** | Raw Y | Raw Y | Standardized (always); lambdas on the standardized scale | Raw Y (default) and standardized (`standardize = TRUE`) |
| **Covariates** | Yes | No | No | Yes |
| **Bootstrap** | Stratified block bootstrap | `trop.bootstrap`: unit-level bootstrap, controls-only resampling (default) or stratified; percentile CI | `vce(bootstrap)`: stratified block bootstrap; percentile CI (no inference by default) | `se = "bootstrap"` (default): stratified (default) or controls-only (`boot_resample = "controls"`); percentile or normal CI |
| **Jackknife** | – | – | `vce(jackknife)`: delete-one-unit over every unit | `se = "jackknife"`: delete-one-unit over every unit (replicates that leave no treated unit are skipped) |

## Since October 2026

cfcompare 0.2.2 (December 2026):

- **Solver**: compiled (C++), accelerated proximal gradient with
  adaptive restart, fixed effects and covariates profiled out by
  weighted least squares. Versions up to 0.2.1 could stop short of the
  solution under strong time decay (`lambda_time` of about 1 and above);
  see the
  [changelog](https://takuma1102.github.io/cfcompare/news/index.md).
- **`trop(convention = "paper" / "python" / "stata")`** sets the rows of
  the table above in one argument. Beyond the table, it also takes over
  the official defaults of 200 placebo draws and of cycling until the
  penalties are stable (Python, Stata), the sum over all control cells
  (paper), and Stata’s default grids.
- **Nuclear-norm floor**: off by default when the penalties are
  supplied, so they are applied exactly as given.
- **Units with no usable comparison period**:
  `trop_control(no_overlap = "zero")` gives them weight 0, as Stata
  does.

## Numerical agreement with the official software

**Python.** At the same penalties, `trop(convention = "python")` and
[`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md)
reproduce `TROP_TWFE_average` from `trop` v0.1.11 to 1e-5 or better on
48 combinations of panel and penalties, which are part of the test
suite.

**Stata.** At the penalties printed in the
[README](https://github.com/justinwaddy/TROP) of `trop` v0.2.9 (Penn
World Table panel, 111 units, 48 periods), `trop(convention = "stata")`
gives:

| Example | `lambda_unit`, `lambda_time`, `lambda_nn` | Stata | cfcompare |
|:---|:---|---:|---:|
| Single cell | 0.3, 0.325, 0.1 | 0.02629 | 0.02627 |
| Single cell | 0.8, 2, 0.05 | 0.02356 | 0.02356 |
| Single cell, adaptive search | 2.1167, 4.3611, 0.0009028 | 0.02242 | 0.02224 |
| Single cell, `group(cell)` | 0.2, 0.2, 0.25 | 0.02725 | 0.02726 |
| Block | 0.8, 1, 0.1 | 0.00923 | 0.00923 |
| Block, `group(cell)` | 0.3, 0.2, 0.25 | -0.00719 | -0.00718 |
| Data’s own treatment, jackknife SE | 0, 1, 0.1 | 0.02050 (0.02245) | 0.02051 (0.02245) |

The largest differences come with weak penalties, where the stopping
rules of the two solvers matter most.

## Notes on cfcompare’s implementation choices

**Solver.** The solver is compiled and uses only the BLAS / LAPACK that
R uses. `lambda_nn = Inf` is solved exactly as weighted least squares;
finite penalties use an accelerated proximal gradient method. To compare
with another implementation, fix the penalties via
`lambda = list(time =, unit =, nn =)` (bypassing cross-validation) and
set `convention`.

**Cross-validation.** Penalties are chosen by leave-one-control-cell-out
prediction error by default (the paper’s criterion); a placebo criterion
that resamples the actual treatment patterns is available via
`trop_control(cv_method = "placebo")`, and is the recommended choice
under staggered adoption.

**Per-cell or pooled anchoring.** `anchor = "per_cell"` solves a
separate locally weighted problem for each treated cell.
`anchor = "pooled"` uses one set of weights per *treatment spell group*
– treated cells with the same start and end period, pooled across units,
the `group(time)` estimands of the Stata command – and is faster. Under
block adoption there is one group; under staggered adoption one per
cohort; a unit that switches in and out of treatment contributes one
group per spell. A group’s unit distance is to the average path of its
units over the periods in which none of them is treated, each comparison
unit’s own treated cells are masked, and the time weights are centred on
the spell midpoint. The per-group effects are returned in
`fit$tau_groups`, and the ATT is their cell-weighted average.
`trop_control(pooled_treat_distance = list(unit = 0, time = 0))` gives
the group’s own units and periods the full weight (the Stata command’s
`pooled_treat_distance()`).
[`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md)
is always pooled over a single trailing block (the Python signature).

**Covariates.** Time-varying covariates can be supplied to
[`trop()`](https://takuma1102.github.io/cfcompare/reference/trop.md) and
[`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md);
they enter the low-rank term additively, as in Section 6.2 of the paper.

**Nuclear-norm floor.** For numerical stability, a small scale-relative
floor is added to every finite `lambda_nn` while penalties are chosen by
cross-validation and in the fit that follows (the reported `lambda_nn`
does not include it). `lambda_nn = Inf` (the DID/TWFE-like case) is
never affected. Penalties you supply are applied exactly as given.
`trop_control(nn_floor = )` overrides either default, and `convention`
turns the floor off throughout.

**Standardization.** Estimation uses the raw outcome by default, so
`lambda` values are on the outcome’s natural scale;
`trop(standardize = TRUE)` standardizes the outcome as the Stata command
does, and then reports `lambda` on the standardized scale.

**Inference.** `se = "bootstrap"` resamples units with replacement,
keeping each unit’s full time series: treated and control units
separately by default (the stratified block bootstrap of the paper and
of the Stata command), or only the control units with
`trop_control(boot_resample = "controls")` (the default of the Python
package’s `trop.bootstrap`). `se = "jackknife"` deletes one unit at a
time over every unit, as the Stata command’s `vce(jackknife)`;
replicates that leave no treated unit are skipped.
