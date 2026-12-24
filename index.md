# *cfcompare*: R package implementing TROP and comparing it with other ATT estimators

> **Note**: `cfcompare` is an independent R package. This is not
> officially endorsed or maintained by the authors of the TROP article
> (Athey, Imbens, Qu & Viviano, 2026). Official TROP software by the
> authors includes the Python package
> [`trop`](https://pypi.org/project/trop/)
> ([zhaonanq/TROP-Estimator](https://github.com/zhaonanq/TROP-Estimator))
> and the Stata command
> ([justinwaddy/TROP](https://github.com/justinwaddy/TROP)). Please cite
> the original TROP paper when using the TROP estimator. See
> [Citation](#citation) for more details.

`cfcompare` implements the triply robust panel estimator (TROP) and puts
it in a common R workflow with DID/TWFE, synthetic control, matrix
completion, synthetic DID, and DIFP. This package enables not just to
estimate TROP, but also to compare various ATT estimators on the same
schema.

Use `cfcompare` when you want to:

- run several ATT estimators on one binary-treatment panel with
  [`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md);
- get a shared tidy ATT table and shared plotting methods;
- evaluate estimators by held-out RMSE with
  [`panel_rmse()`](https://takuma1102.github.io/cfcompare/reference/panel_rmse.md);
- inspect TROP tuning through lambda grids with `trop_sensitivity` and
  `plot_trop_surfaces` (for CV-loss and ATT surfaces).

> Note: all plots and tables shown in this README are based on a model
> sample dataset, and they are provided solely as examples of the
> visualizations that can be created with this package.

## Installation

``` r

# install.packages("pak")
pak::pak("takuma1102/cfcompare")
```

Installing from GitHub compiles the solver, which needs a C++ compiler
(Rtools on Windows, the Xcode command line tools on macOS). You can also
install from R-universe. This package will be submitted to CRAN as well
down the line.

``` r

install.packages(
  "cfcompare",
  repos = c("https://takuma1102.r-universe.dev", "https://cloud.r-project.org")
)
```

Most of the core native engines run without optional estimator packages.
Install `synthdid`, `gsynth`, `augsynth`, or `did` for the wrapped
methods you plan to use. `gsynth` and `did` are on CRAN; `synthdid` and
`augsynth` are on GitHub only:

``` r

pak::pak(c("synth-inference/synthdid", "ebenmichael/augsynth"))
```

## Quick start

``` r

library(cfcompare)

# Compare multiple estimators.
cmp <- panel_compare(
  df,
  outcome = "y", treatment = "w", unit = "id", time = "t",
  methods = c("DID", "SDID", "SC", "MC", "DIFP", "TROP"),
  se = "bootstrap",  # You can also choose jackknife or "none" for running this faster.
  # covariates = c("x1", "x2"),
  anchor  = "pooled",  # faster method
  # or "per-cell" (more accurate; in accordance with the original paper)
  # or "auto" (choosing "per-cell" or "pooled" depending on the number of treated cells)
)

cmp$att                    # tidy ATT table, one row per method
autoplot(cmp)              # forest plot of ATT estimates and intervals (see below for an example plot)
```

![Forest plot of ATT estimators](reference/figures/compare_forest.png)

## Supported estimators

| Method | Engine | [`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md) default? | Notes |
|----|----|----|----|
| `TROP` | native | yes | low-rank + two-way FE outcome model with unit/time weights |
| `DID` | native | yes | two-way fixed effects |
| `SC` | `synthdid` | yes | skipped if `synthdid` is unavailable or the design is unsupported |
| `MC` | native | yes | nuclear-norm matrix completion |
| `SDID` | `synthdid` | yes | skipped if `synthdid` is unavailable or the design is unsupported |
| `DIFP` | native | yes | Doudchenko-Imbens-Ferman-Pinto estimator: demeaned SC with intercept |
| `gsynth` | `gsynth` | no | optional interactive-fixed-effects / MC-style engine |
| `augsynth` | `augsynth` | no | optional augmented synthetic control engine |
| `CS` | `did` | no | Callaway–Sant’Anna; requires an absorbing staggered treatment |

By default,
[`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md)
runs `TROP`, `DID`, `SC`, `MC`, `SDID`, and `DIFP`. Use `methods =` to
specify an explicit set, or `exclude =` to drop one method from the
default set. Optional engines whose package is missing, or whose design
requirements are not met (e.g., in terms of covariates), are skipped
with a message while the remaining methods still run.

## Overview: what cfcompare can do

`cfcompare` has basic functions for estimating the TROP estimator (the
official Python and Stata projects are referenced). It also adds an
R-native comparison and diagnostic layer around TROP:

| Goal | Entry point | Output |
|----|----|----|
| Compare multiple ATT estimators | [`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md) | `cf_comparison` with a common `cf_att_tbl`, fits, panel data, and counterfactuals |
| Compare held-out predictive performance | [`panel_rmse()`](https://takuma1102.github.io/cfcompare/reference/panel_rmse.md) | ranked RMSE table; this is separate from TROP tuning cross-validation |
| Track estimation RMSE vs design size | [`rmse_curve()`](https://takuma1102.github.io/cfcompare/reference/rmse_curve.md) / [`rmse_curves()`](https://takuma1102.github.io/cfcompare/reference/rmse_curves.md) | `sqrt(E[(tau_hat - tau)^2])` vs N, T, \#treated, or \#post, with a known true ATT |
| Inspect TROP penalty sensitivity | [`trop_sensitivity()`](https://takuma1102.github.io/cfcompare/reference/trop_sensitivity.md) + [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) | lambda grid with CV loss and ATT at each grid point |
| Plot CV-loss / ATT surfaces | [`plot_trop_surfaces()`](https://takuma1102.github.io/cfcompare/reference/plot_trop_surfaces.md) | separate full-width CV-loss and ATT surface plots; returns surface matrices invisibly |
| Audit penalty components | [`trop_ablation()`](https://takuma1102.github.io/cfcompare/reference/trop_ablation.md) | table moving from full TROP toward MC and DID by constraining penalties |
| Compare inference choices | [`compare_se_modes()`](https://takuma1102.github.io/cfcompare/reference/compare_se_modes.md) | one ATT estimate with bootstrap, jackknife, and/or placebo uncertainty rows |
| Reuse fitted counterfactuals | [`counterfactual_matrix()`](https://takuma1102.github.io/cfcompare/reference/counterfactual_matrix.md) | common `N x T` estimated untreated-outcome matrix interface |

## Held-out RMSE comparison

[`panel_rmse()`](https://takuma1102.github.io/cfcompare/reference/panel_rmse.md)
compares estimators by how well they predict held-out outcomes. The
default `metric = "placebo"` repeatedly assigns a placebo block to
control units and scores the resulting zero-effect placebo ATT.

``` r

r <- panel_rmse(
  df, outcome = "y", treatment = "w", unit = "id", time = "t",
  methods = c("DID", "SDID", "SC", "MC", "DIFP", "TROP"),
  horizon = 4, n_pseudo = 6, n_runs = 100, seed = 1
)

r            # ranked table: method, rmse, rmse_se, engine, note
autoplot(r)  # see below for an example plot
```

![Placebo RMSE](reference/figures/rmse_placebo.png)

`metric = "prediction"` scores per-cell counterfactual prediction error.

![Prediction RMSE](reference/figures/rmse_prediction.png)

For quick diagnostics on large panels, reduce the outer repetition
counts, such as `n_runs`, and use lighter TROP controls via
`trop_control(n_cv_cells = , cv_cycles = , max_iter = , workers = )`.

> **Note**: This is a **predictive** error on held-out cells, not
> estimation error against a known effect. It is a different quantity
> from the *estimation* RMSE `sqrt(E[(tau_hat - tau)^2])` reported by
> [`rmse_curves()`](https://takuma1102.github.io/cfcompare/reference/rmse_curves.md)
> and
> [`rmse_curve()`](https://takuma1102.github.io/cfcompare/reference/rmse_curve.md)
> (for a single-dimension plot) over Monte Carlo replications with a
> known true ATT. These two can rank methods differently.

## TROP diagnostics

Run a single TROP fit when you need the selected penalties,
per-treated-cell effects, or the fitted untreated counterfactual matrix.

``` r

fit <- trop(df, "y", "w", "id", "t")
fit$lambda                  # CV-selected (time, unit, nn) penalties
fit$tau_cells               # per-treated-cell effects
counterfactual_matrix(fit)  # fitted N x T untreated-outcome matrix
autoplot(fit)               # synthetic-control-style trajectory; see below
```

![SC-style trajectory](reference/figures/trop_trajectory.png)

Inspect the TROP penalty surface by sweeping any two of the three
penalties (`time`, `unit`, `nn`) and holding the third fixed.

``` r

g <- trop_sensitivity(
  df, "y", "w", "id", "t",
  axes = c("unit", "time"), # You can also choose "nn" for lambda_nn
  anchor  = "pooled"  # 
)

autoplot(g)                    # compact ggplot2 heatmap (see below)
```

![Heatmap](reference/figures/trop_sensitivity.png)

``` r
surfaces <- plot_trop_surfaces(g, which = "both", ask = FALSE) (see below)
surfaces$cv_loss               # matrix behind the CV-loss surface
surfaces$att                   # matrix behind the ATT surface
```

![Heatmap for cv](reference/figures/cv_surface.png)![Heatmap for
att](reference/figures/att_surface.png)

Other targeted diagnostics are available when needed.

Use `trop_ablation` when you want to check how RMSEs change in
accordance with the change in lambda penalties. (See also Table 5 in the
original paper.)

``` r

trop_ablation(df, "y", "w", "id", "t")  # see below
```

![Ablation Table](reference/figures/trop_ablation.png)

Use `compare_se_modes` when you want to compare bootstrap and jackknife
standard errors.

``` r

compare_se_modes(df, "y", "w", "id", "t", se = c("bootstrap", "jackknife"))  # see below
```

![Bootstrap v. jackknife](reference/figures/se_comparison.png)

For event-study plots, use `trop_event_study`.

``` r

trop_event_study(fit, se = "bootstrap")
```

![Event Study Plot](reference/figures/trop_event_study_bootstrap.png)

For placebo test relabeling control units as pseudo-treated, use
[`trop_placebo_test()`](https://takuma1102.github.io/cfcompare/reference/trop_placebo_test.md)
(penalties are held fixed).

``` r

pt <- trop_placebo_test(
  fit, B = 500L, alternative = "two.sided"
)

autoplot(pt)    # histogram of the null; observed ATT (red solid line) and 0 (dashed); see below.
```

![Placebo test result](reference/figures/placebo_test.png)

## Designs and inference

The treatment column is the active 0/1 treatment indicator for each
unit-time cell. The TROP diagnosis handles block, staggered, and
non-absorbing treatment patterns under the same schema. By contrast,
`SDID` and `SC` are block-design methods and are skipped otherwise. `CS`
is opt-in and requires absorbing staggered treatment.

Native estimators support `se = "bootstrap"`, `"jackknife"`, and
`"none"` where applicable. These are practical resampling choices for
the R workflow; use the TROP paper for formal inference conditions.

## How cfcompare compares with the paper and the official Python / Stata software

One argument switches between the choices of the paper, the official
Python package and the official Stata command:

``` r

cv   <- c("cfcompare", "paper", "python", "stata")
fits <- lapply(setNames(cv, cv), function(k)
  trop(df, "y", "w", "id", "t", se = "none", convention = k))
do.call(bind_att, fits)   # one ATT table, one row per convention
```

Settings you give yourself still win; see the Conventions section of
[`?trop`](https://takuma1102.github.io/cfcompare/reference/trop.md).

The TROP engine in this package is an independent solver in C++. With
the same penalties it reproduces the official Python `trop` package to
about 1e-5 or better on the reference panels in the test suite, and the
results printed in the Stata command’s README to about 2e-4 or better.

How the TROP paper, the official Python package, the official Stata
command and `cfcompare` handle the main implementation choices – weight
anchoring, cross-validation, standardization, inference – and how that
has changed across releases is tracked, with dated comparison tables and
notes on this package’s choices, in the article [TROP implementations
compared: the paper, Python, Stata and
R](https://takuma1102.github.io/cfcompare/articles/implementation-comparison.html).

## More details

For more details, use the package help topics:

``` r

?panel_compare
?panel_rmse
?trop
?trop_sensitivity
?trop_ablation
?compare_se_modes
```

A walk-through is in the [Getting
started](https://takuma1102.github.io/cfcompare/articles/cfcompare.html)
article, and every function is documented in the
[reference](https://takuma1102.github.io/cfcompare/reference/index.html)
on the [package website](https://takuma1102.github.io/cfcompare/).

## Status

Experimental. The output schema is intended to be stable, but wrapped
estimator packages can change their internal objects. Pin package
versions in production code.

## Citation

`cfcompare` is an independent package to implement TROP. If you use the
TROP estimator, please cite the original paper:

- Athey, S., Imbens, G. W., Qu, Z., & Viviano, D. (2026). *Triply Robust
  Panel Estimators.* Journal of Applied Econometrics, 1–16.
  [doi:10.1002/jae.70061](https://doi.org/10.1002/jae.70061).

Also cite the underlying packages for any wrapped estimators you use
(`synthdid`, `gsynth`, `augsynth`, and `did`).

## References

Other TROP software that `cfcompare` refers to:

- Athey, S., Imbens, G., Qu, Z., & Viviano, D. (2026). *trop: Triply
  Robust Panel (TROP) estimator.* Python package.
  [zhaonanq/TROP-Estimator](https://github.com/zhaonanq/TROP-Estimator).
- Clarke, D., & Waddy, J. (2026). *trop: Triply Robust Panel
  Estimators.* Stata command.
  [justinwaddy/TROP](https://github.com/justinwaddy/TROP).
- Farach, A. (2026). *fasttrop: Fast Triply Robust Panel Estimators.* R
  package with a C core.
  [farach/fasttrop](https://github.com/farach/fasttrop). Its benchmarks
  encouraged the move to a compiled solver in `cfcompare` 0.2.2; the C++
  code in `cfcompare` was written independently.
