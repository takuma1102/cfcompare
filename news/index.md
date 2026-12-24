# Changelog

## cfcompare 0.2.2.9000

- **Fixed wrong estimates of the 0.2.2 solver under very fast time decay
  combined with a long treated period.** When the weights of a treated
  unit’s untreated periods fell below about 1e-24 of the largest weight,
  rounding errors in the fixed effects grew, from small errors to
  meaningless ATTs. This takes a large `lambda_time` (about 2 to 4 with
  30 or so treated periods), as in the default grid of
  `convention = "stata"`; `anchor = "per_cell"` is affected most. The
  fixed effects are now computed without subtracting weights, which
  keeps full accuracy whatever the range of the weights.

## cfcompare 0.2.2

### Results that change

- **TROP estimates with a large `lambda_time` were inaccurate and are
  now correct.** Under strong time decay the previous solver stopped at
  its iteration limit before reaching the solution, without saying so.
  Compared with the official Python package on simulated panels, ATTs
  were off by up to about 0.01 at `lambda_time = 1` (the top of the
  default grid) and up to 0.8 at `lambda_time = 2`; on the 48-period
  example in the Stata command’s README (`lambda_time = 1`) 0.2.1 gives
  -0.036 where Stata reports 0.009. The new solver agrees with both.
  Penalties chosen by cross-validation can change for the same reason.
  With `lambda_time` up to 0.5, estimates moved by about 1e-4 or less in
  the panels checked. If you have results with a larger selected
  `lambda_time`, please re-run them.

- **Penalties you supply are applied exactly as given.**
  `trop(lambda = )` and
  [`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md)
  no longer add the stabilising floor (0.1% of the data’s operator norm)
  to a finite `lambda_nn`, so the same numbers now mean the same thing
  as in the paper, Python and Stata. To get the previous behaviour, use
  `trop_control(nn_floor = "auto")`. Nothing changes when penalties are
  chosen by cross-validation, for `lambda_nn = Inf`, or for
  `lambda_nn = 0`, where the counterfactual is not determined without a
  floor. `fit$lambda` and
  [`selected_lambda()`](https://takuma1102.github.io/cfcompare/reference/selected_lambda.md)
  carry the floor they were obtained with, so passing them back as a
  whole reproduces the fit.

### Compiled solver

- The solver behind TROP, DID and MC is now written in C++
  (`src/solver.cpp`). It profiles the fixed effects and covariate
  coefficients out by weighted least squares and runs an accelerated
  proximal gradient method with adaptive restart on the low-rank part;
  `lambda_nn = Inf` is solved exactly. It uses the BLAS / LAPACK that R
  uses and adds no package dependency. A default cross-validated fit on
  a 20 x 15 panel went from about 4.5 minutes to a few seconds.
- Installing from source now needs a C++ compiler (Rtools on Windows,
  the Xcode command line tools on macOS). Binaries from CRAN and
  R-universe do not.
- `RSpectra` is no longer suggested. `trop_control(svd = "truncated")`
  (default) thresholds through the cross-product of the smaller
  dimension and `"full"` through the complete SVD.
- Cross-validation does not score the same penalty triplet twice.
- `max_iter` is now a safeguard that is rarely reached.

### Conventions of the paper, Python and Stata

- New `trop(convention = )`: `"paper"`, `"python"` or `"stata"` sets
  anchoring, standardization, time centre, nuclear-norm floor,
  cross-validation and bootstrap scheme to that implementation’s choices
  in one argument; `"cfcompare"` (default) changes nothing. Settings you
  give yourself are kept and listed in `$convention_overrides` and by
  [`print()`](https://rdrr.io/r/base/print.html). See the Conventions
  section of
  [`?trop`](https://takuma1102.github.io/cfcompare/reference/trop.md).
- New `trop_control(no_overlap = c("farthest", "zero"))`: the weight of
  a unit that shares no usable period with the target. `"zero"` is the
  Stata command’s rule and is what `convention = "stata"` uses; the
  default is unchanged.

## cfcompare 0.2.1

CRAN release: 2026-11-07

- Package website built with pkgdown:
  <https://takuma1102.github.io/cfcompare/>.
- The comparison tables of the TROP paper, the official Python package,
  the official Stata command and cfcompare (as of July 2026 and as of
  October 2026), together with the notes on this package’s
  implementation choices, moved from the README to the article “TROP
  implementations compared: the paper, Python, Stata and R”; the README
  links to it.

## cfcompare 0.2.0

### Alignment with Stata `trop` v0.2.9 and Python `trop` v0.1.11 (October 2026)

Changes since the July 2026 development release on GitHub / R-universe,
following the official Stata command’s (v0.2.9) and Python package’s
(v0.1.11) summer releases; see the comparison tables (as of July 2026
and as of October 2026) in the article “TROP implementations compared:
the paper, Python, Stata and R”.

- `trop(anchor = "pooled")` now pools over *treatment spell groups* –
  treated cells with the same start and end period, pooled across units
  – solving eq. (2) once per group with weights anchored to that group,
  and returns the per-group effects in `$tau_groups` (start/end, unit
  and cell counts, estimate; the ATT is their cell-weighted average).
  This is the `group(time)` estimand of the official Stata command
  (v0.2.6+). Simultaneous permanent adoption is a single group, so
  block-design results are unchanged; staggered adoption now gets one
  anchor per cohort and a unit that switches in and out of treatment one
  anchor per spell, instead of a single anchor spanning the whole
  treated set. The group unit distance is to the average path of the
  group’s units over the periods in which none of them is treated, with
  each comparison unit’s own treated cells masked (the Stata masking);
  the placebo-CV criterion, the event study,
  [`counterfactual_matrix()`](https://takuma1102.github.io/cfcompare/reference/counterfactual_matrix.md)
  and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  use the same grouping.
- Pooled time weights are now centred on the true midpoint of the spell,
  `(first + last) / 2` (the Stata command’s convention since v0.2.4), so
  a single treated cell gets the same estimate under the pooled and
  per-cell anchors. The previous centre, half a period later (`T - tp/2`
  in 0-based indexing, the official Python package’s convention),
  remains available as `trop_control(time_center = "python")` and is
  what
  [`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md)
  always uses, for like-for-like checks against that package.
- New `trop_control(pooled_treat_distance = list(unit =, time =))`:
  overrides the distances of a pooled group to itself – the members’
  unit distance (otherwise their distance to the group average, hence
  generally non-zero) and the in-spell time distance –
  e.g. `list(unit = 0, time = 0)` gives the group’s own units and
  periods the full weight. The equivalent of the Stata command’s
  `pooled_treat_distance(unit(#) time(#))` option (v0.2.6+); it applies
  to the pooled anchor, the placebo CV and the pooled counterfactual, is
  stamped into `$lambda` like the nuclear-norm floor so downstream
  re-solves reproduce it, and is reported by
  [`print()`](https://rdrr.io/r/base/print.html).
- New `trop_control(boot_resample = c("stratified", "controls"))`:
  `"controls"` keeps the treated units fixed and resamples only the
  control units (the default `resample = "controls"` of the Python
  package’s `trop.bootstrap`, v0.1.11+); `"stratified"` (default,
  unchanged) resamples treated and control units separately. Applies to
  the ATT and event-study bootstraps; the fit records the scheme in
  `$boot_resample`. The resampling now indexes through
  [`sample.int()`](https://rdrr.io/r/base/sample.html), so a single
  treated unit is resampled from itself rather than from `1:unit`.
- `se = "jackknife"` now deletes one unit at a time over *every* unit
  (treated and control), as the Stata command’s `vce(jackknife)`,
  instead of over the treated units only; replicates that leave no
  treated unit (or fail) are skipped and the variance uses the number of
  finite replicates. It therefore no longer requires two treated units.
  The event-study jackknife follows the same scheme. (`se = "auto"`
  still picks the jackknife when there are at least two treated units
  and the bootstrap otherwise.)

### First development release on GitHub / R-universe (July 2026)

- Native R implementations of the Triply RObust Panel (TROP) estimator
  of Athey, Imbens, Qu & Viviano (2026).
- [`panel_compare()`](https://takuma1102.github.io/cfcompare/reference/panel_compare.md)
  runs DID, SDID, SC, MC, TROP, gsynth and augsynth on one dataset and
  returns a common tidy ATT schema with shared plots.
- [`trop_matrix()`](https://takuma1102.github.io/cfcompare/reference/trop_matrix.md)
  provides a matrix-in form whose results can be numerically compared
  with the official Python `trop` matrix-in signature for direct
  cross-checking; verified to match the reference to numerical tolerance
  on the weighted-TWFE special case.\*
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on a `trop` fit now draws the TROP time weights
  `theta_s = exp(-lambda_time * |t - s|)` as a filled band along the
  bottom (synthdid-style), replacing the earlier bar strip, and labels
  it so the band reads as time weights rather than observation counts.
  The band is shown for uniform weights too (`lambda_time = 0`, flat)
  and can be hidden with `show_weights = FALSE`.
- [`compare_se_modes()`](https://takuma1102.github.io/cfcompare/reference/compare_se_modes.md)
  compares the TROP bootstrap, jackknife and placebo standard errors on
  a single fit: the cross-validated penalties are chosen once and
  reused, so the point estimate is identical across rows and only the
  uncertainty differs (the same fixed-penalty pattern as
  [`trop_ablation()`](https://takuma1102.github.io/cfcompare/reference/trop_ablation.md)).
