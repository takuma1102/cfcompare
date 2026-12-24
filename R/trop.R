# Triply RObust Panel (TROP) estimator.
# Athey, Imbens, Qu & Viviano (2026), Journal of Applied Econometrics, doi:10.1002/jae.70061.
#
# Working model:  Y_it(0) = alpha_i + beta_t + L_it + eps_it
# Estimation (eq. 2):
#   minimise  sum_{j,s} theta_s omega_j (1 - W_js) (Y_js - a_j - b_s - L_js)^2
#             + lambda_nn ||L||_*
#   then      tau_it = Y_it - a_i - b_t - L_it
# Weights (eq. 3):
#   theta_s  = exp(-lambda_time * |t - s|)
#   omega_j  = exp(-lambda_unit * dist_unit(j, i))
# Tuning (eq. 4-5): leave-one-out CV on control cells, choosing lambda to
#   minimise the squared "as-if-treated" prediction error on controls.

# ---- weight building blocks -------------------------------------------------

#' Unit distance to a single anchor unit (eq. 3)
#'
#' Units with no usable comparison period follow `no_overlap`; see
#' `.fill_no_overlap()`.
#' @keywords internal
#' @noRd
.unit_distance_to <- function(Y, W, i, t = NULL, no_overlap = "farthest") {
  N <- nrow(Y); Tt <- ncol(Y)
  ci <- (W[i, ] == 0)
  if (!is.null(t)) ci[t] <- FALSE
  yi <- Y[i, ]
  bi <- ci & is.finite(yi)                       # usable columns from unit i
  if (!any(bi)) return(rep(NA_real_, N))
  # vectorised over control units j (same result as the old per-j loop)
  useM <- (W == 0) & is.finite(Y) & matrix(bi, N, Tt, byrow = TRUE)
  diff2 <- (Y - matrix(yi, N, Tt, byrow = TRUE))^2
  diff2[!useM] <- 0
  n <- rowSums(useM); ssq <- rowSums(diff2)
  d <- rep(NA_real_, N); pos <- n > 0
  d[pos] <- sqrt(ssq[pos] / n[pos])
  .fill_no_overlap(d, no_overlap)
}

#' Units with no period to compare: mark the distances that give weight zero.
#'
#' The paper's distance is 0/0 for a unit that shares no usable period with the
#' target. `"farthest"` leaves it `NA`, which `.trop_weight_matrix()` maps to
#' the largest finite distance (smallest positive weight). `"zero"` makes it
#' `Inf`, i.e. weight zero whenever `lambda_unit > 0` -- the rule of the
#' official Stata command (`trop_unit_weights2()`). When no unit at all has a
#' usable period there is nothing to rank and the `NA`s are left alone.
#' @keywords internal
#' @noRd
.fill_no_overlap <- function(d, no_overlap = "farthest") {
  if (identical(no_overlap, "zero") && any(is.finite(d))) d[is.na(d)] <- Inf
  d
}

#' Unit distances anchored to the AVERAGE treated trajectory (pooled weighting)
#'
#' RMS distance of each unit's outcome path to the mean path of the group's
#' treated units (`treated_units`; one adoption spell under general assignment,
#' see `.treatment_spells()`), i.e. the grouped analogue of the paper's eq. (3)
#' distance
#' \deqn{dist(j, g) = ( sum_s m_s (1 - W_js) (Ybar_gs - Y_js)^2 /
#'                      sum_s m_s (1 - W_js) )^{1/2},}
#' where `Ybar_g` is the per-period mean outcome of the group's units and the
#' period mask `m_s` keeps a period only when (a) it is outside the target spell
#' `target_cols` and (b) *no* member of the group is treated in it. Both masks
#' are the pooled-mode masking of the official Stata command (`group(time)`,
#' `trop_unit_weights2(..., pooled = 1)`, v0.2.6+): (b) keeps a member's own
#' treated outcomes from another spell out of the reference path, and the
#' `(1 - W_js)` factor keeps other units' treated cells out of the comparison
#' even when they do not overlap the target spell. On a block design every
#' mask is a no-op and the distance is the official Python package's
#' pre-period RMS distance (`TROP_TWFE_average`), so the three implementations
#' coincide there. Non-finite cells are excluded as well.
#'
#' A member of the group is compared to the group average like any other unit,
#' so with several members its own distance is generally not zero (as in the
#' Stata command); `self_dist` overrides the members' distances with a fixed
#' value (e.g. `0`), the `unit()` part of the Stata command's
#' `pooled_treat_distance()` option (v0.2.6+). Units with no usable period
#' follow `no_overlap`; see `.fill_no_overlap()`.
#' @keywords internal
#' @noRd
.unit_distance_to_avg <- function(Y, W, treated_units, target_cols = NULL,
                                  self_dist = NULL, no_overlap = "farthest") {
  N <- nrow(Y); Tt <- ncol(Y)
  tcols <- which(colSums(W[treated_units, , drop = FALSE]) > 0)
  avg <- colMeans(Y[treated_units, , drop = FALSE], na.rm = TRUE)
  keep <- rep(TRUE, Tt)
  keep[tcols] <- FALSE                 # drop periods where any member is treated
  if (!is.null(target_cols)) keep[target_cols] <- FALSE   # and the target spell
  useM <- matrix(keep, N, Tt, byrow = TRUE) & (W == 0) & is.finite(Y) &
    matrix(is.finite(avg), N, Tt, byrow = TRUE)
  diff2 <- (Y - matrix(avg, N, Tt, byrow = TRUE))^2
  diff2[!useM] <- 0
  n <- rowSums(useM); ssq <- rowSums(diff2)
  d <- rep(NA_real_, N); pos <- n > 0
  d[pos] <- sqrt(ssq[pos] / n[pos])
  d <- .fill_no_overlap(d, no_overlap)
  if (!is.null(self_dist)) d[treated_units] <- self_dist   # own-group override
  d
}

#' Centre (1-based, possibly half-integer) of a treated block of periods.
#'
#' The anchor of the pooled time weights `theta_s = exp(-lambda_time |s - c|)`.
#' Two conventions:
#' * `"midpoint"` (default): `c = (min + max) / 2` of the treated columns, the
#'   true midpoint of the block. This is the convention of the official Stata
#'   command since v0.2.4 (`trop_time_weights2(..., pooled = 1)`), and it makes
#'   the pooled time distance coincide with the paper's per-cell `|s - t|` when
#'   the block is a single period, so a single treated cell gets the same
#'   estimate under both anchors.
#' * `"python"`: `c = (min + max + 1) / 2`, i.e. half a period later. For a
#'   trailing block of width `tp` this is the `T - tp/2` (0-based) centre of the
#'   official Python package (`TROP_TWFE_average`), which [trop_matrix()] keeps
#'   for cross-checking; the Stata command used it before v0.2.4.
#' @keywords internal
#' @noRd
.treated_block_center <- function(treated_cols,
                                  convention = c("midpoint", "python")) {
  convention <- match.arg(convention)
  c0 <- (min(treated_cols) + max(treated_cols)) / 2
  if (convention == "python") c0 + 0.5 else c0
}

#' Build the N x T weight matrix theta_s * omega_j for an anchor.
#'
#' `self_cols` / `self_time` override the time distance of the periods inside
#' the target spell (`self_cols`) with a fixed value, the `time()` part of the
#' Stata command's `pooled_treat_distance()` option; both are ignored unless
#' both are supplied.
#' @keywords internal
#' @noRd
.trop_weight_matrix <- function(du, t_anchor, Tt, lam, self_cols = NULL,
                                self_time = NULL) {
  # NA: no usable comparison period -> the largest finite distance. Inf (from
  # .fill_no_overlap(, "zero")) -> weight zero, unless unit weights are off.
  du[is.na(du)] <- if (any(is.finite(du))) max(du[is.finite(du)]) else 0
  omega <- if (lam$unit == 0) rep(1, length(du)) else exp(-lam$unit * du)
  # time distance: min distance to the anchor period(s)
  s <- seq_len(Tt)
  if (length(t_anchor) == 1L) {
    dtime <- abs(s - t_anchor)
  } else {
    dtime <- vapply(s, function(ss) min(abs(ss - t_anchor)), numeric(1))
  }
  if (!is.null(self_time) && length(self_cols)) dtime[self_cols] <- self_time
  theta <- exp(-lam$time * dtime)
  outer(omega, theta)
}

#' Resolved own-group distance overrides (`trop_control(pooled_treat_distance=)`).
#'
#' Like `.nn_floor_of()` / `.time_center_of()`: the value stamped into the
#' lambda list at fit time (`lam$pooled_treat_distance`, written by
#' `.trop_engine()`) takes precedence over the control setting, so downstream
#' re-solves reproduce the fit. Returns `list(unit = , time = )` with `NULL`
#' entries meaning "the usual distance".
#' @keywords internal
#' @noRd
.ptd_of <- function(lam, ctrl = NULL) {
  v <- lam$pooled_treat_distance
  if (is.null(v)) v <- ctrl$pooled_treat_distance
  .check_ptd(v)
}

#' Validate a `pooled_treat_distance` setting.
#' @keywords internal
#' @noRd
.check_ptd <- function(v) {
  if (is.null(v)) return(list(unit = NULL, time = NULL))
  if (!is.list(v) || length(setdiff(names(v), c("unit", "time"))) ||
      (length(v) && is.null(names(v))))
    stop("`pooled_treat_distance` must be NULL or a list with elements ",
         "`unit` and/or `time`.", call. = FALSE)
  ok <- function(x) is.null(x) ||
    (is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0)
  if (!ok(v$unit) || !ok(v$time))
    stop("`pooled_treat_distance` entries must be single non-negative finite ",
         "numbers (or NULL).", call. = FALSE)
  list(unit = v$unit, time = v$time)
}

# ---- single-cell counterfactual prediction ---------------------------------

#' Predict the control counterfactual for cells, with anchored weights.
#'
#' Solves eq. (2) once for the supplied weights and returns the fitted matrix.
#' @keywords internal
#' @noRd
.trop_solve <- function(Y, W, wmat, lam, ctrl, state_init = NULL, X = NULL) {
  mask <- (W == 0) * 1
  .mcnnm_fit(Y, mask, wmat, lam$nn,
             lambda_add = .nn_floor_of(lam, ctrl),
             max_iter = ctrl$max_iter, tol = ctrl$tol,
             state_init = state_init, svd_method = ctrl$svd %||% "truncated",
             X = X)
}

#' Resolved nuclear-norm floor for a solve.
#'
#' The floor added to every finite `lambda_nn` (see `trop_control(nn_floor=)`).
#' A value stored in the lambda list (`lam$nn_floor`, written by
#' `.trop_engine()` at fit time) takes precedence, so downstream consumers of a
#' fit -- the event study, `counterfactual_matrix()`, plots, placebo tests --
#' reproduce the fit's effective penalty even when they are called with a fresh
#' `trop_control()`. Otherwise a *numeric* `ctrl$nn_floor` (i.e. one already
#' resolved by `.trop_resolve_nn_floor()` at an entry point) is used. An
#' unresolved `"auto"` deliberately falls back to `0` here: internal code never
#' guesses a data scale on its own.
#' @keywords internal
#' @noRd
.nn_floor_of <- function(lam, ctrl) {
  ok <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 0
  v <- lam$nn_floor
  if (!ok(v)) v <- ctrl$nn_floor
  if (ok(v)) v else 0
}

#' Resolved time-centre convention for the pooled time weights.
#'
#' Like `.nn_floor_of()`: a value stamped into the lambda list at fit time
#' (`lam$time_center`, written by `.trop_engine()`) takes precedence, so the
#' event study, plots and `counterfactual_matrix()` reproduce the fit's
#' convention even when called with a fresh `trop_control()`; otherwise the
#' control setting, defaulting to `"midpoint"`.
#' @keywords internal
#' @noRd
.time_center_of <- function(lam, ctrl = NULL) {
  v <- lam$time_center
  if (is.null(v)) v <- ctrl$time_center
  if (is.null(v)) v <- "midpoint"
  match.arg(v, c("midpoint", "python"))
}

#' Resolved rule for units with no usable comparison period
#' (`trop_control(no_overlap=)`), stamped into `$lambda` like the time centre.
#' @keywords internal
#' @noRd
.no_overlap_of <- function(lam, ctrl = NULL) {
  v <- lam$no_overlap
  if (is.null(v)) v <- ctrl$no_overlap
  if (is.null(v)) v <- "farthest"
  match.arg(v, c("farthest", "zero"))
}

#' Extract the warm-startable state from a solver fit.
#'
#' The solver profiles the fixed effects and covariate coefficients out, so the
#' low-rank part is the whole state.
#' @keywords internal
#' @noRd
.solver_state <- function(fit) fit["L"]

# ---- leave-one-out cross-validation (eq. 4-5) ------------------------------

#' LOO-CV criterion Q(lambda) on a subsample of control cells.
#'
#' For each sampled control cell (i, t) we treat it as if it were treated
#' (mask it out of the loss), build weights anchored to that cell, solve eq. (2),
#' and accumulate the squared prediction error -- a subsampled realisation of
#' eq. (5).
#'
#' Returns `list(Q, warm)`. `warm` is a per-cell list of solver states
#' (fixed effects, phi and low-rank part; see `.solver_state()`) when
#' `keep_state = TRUE` (else `NULL`); passing it back via `warm` on the next
#' call warm-starts each cell's solve from the previous penalty's solution.
#' Used by the lambda_nn grid sweep in `.trop_select_lambda()` (the
#' "warm-start nuclear path" of the official Stata command): the problem is
#' convex, so warm starts change only the iteration count, not the solution.
#' @keywords internal
#' @noRd
.trop_cv_Q <- function(Y, W, lam, ctrl, cv_cells, du_list = NULL, X = NULL,
                       warm = NULL, keep_state = FALSE) {
  Tt <- ncol(Y)
  one <- function(k) {
    i <- cv_cells[k, 1]; t <- cv_cells[k, 2]
    Wk <- W
    Wk[i, t] <- 1                       # hold this control cell out
    # unit distances do not depend on the penalties: reuse a cached value when
    # one is supplied (see .trop_select_lambda), else compute it here.
    du <- if (is.null(du_list))
      .unit_distance_to(Y, Wk, i, t, .no_overlap_of(lam, ctrl)) else du_list[[k]]
    wmat <- .trop_weight_matrix(du, t, Tt, lam)
    fit <- .trop_solve(Y, Wk, wmat, lam, ctrl,
                       state_init = if (is.null(warm)) NULL else warm[[k]],
                       X = X)
    err <- (Y[i, t] - fit$M[i, t])^2
    if (keep_state) list(err = err, state = .solver_state(fit)) else err
  }
  par <- (ctrl$workers %||% 1L) > 1L
  res <- .par_lapply(seq_len(nrow(cv_cells)), one, parallel = par)
  if (keep_state) {
    list(Q = mean(vapply(res, function(r) r$err, numeric(1))),
         warm = lapply(res, function(r) r$state))
  } else {
    list(Q = mean(unlist(res, use.names = FALSE)), warm = NULL)
  }
}

# ---- placebo-RMSE cross-validation (option; Python/Stata-style) -------------

#' Placebo draws for placebo-RMSE penalty selection.
#'
#' Restricts the panel to control units (drops the real treated rows), then
#' draws `ctrl$n_placebo` placebo assignments. Each draw stamps the *actual*
#' treated-unit adoption patterns (the rows of `W` for the real treated units)
#' onto randomly chosen control units, one pattern per sampled unit -- the
#' pattern-bank scheme of the official Stata command (v0.2.4,
#' `trop_placebo_rmse_path()` / `__trop_Pat`). Under block adoption every
#' pattern is the same trailing block, so this reduces exactly to the previous
#' common-post-block behaviour; under staggered adoption each placebo draw
#' reproduces the real cohort structure (who adopts when).
#'
#' Placebo cells are grouped into treatment spells (`.treatment_spells()`:
#' same start and end period, pooled across units), exactly as the Stata
#' command groups its placebo draws (`trop_build_groups(Wp, "time")` inside
#' `trop_placebo_rmse_path()`) and as `.trop_att(anchor = "pooled")` groups the
#' real treated cells. For each spell group the draw caches its units, spell
#' columns, block centre and unit distances (none of which depend on the
#' penalties), so the coordinate-descent search reuses them across every
#' penalty evaluation.
#' @keywords internal
#' @noRd
.trop_placebo_setup <- function(Y, W, pat, ctrl) {
  ctrl_units <- setdiff(seq_len(nrow(Y)), pat$treated_units)
  Yp <- Y[ctrl_units, , drop = FALSE]
  # Pattern bank: one adoption pattern per real treated unit.
  Pat <- W[pat$treated_units, , drop = FALSE]
  post_cols <- which(colSums(Pat) > 0)
  n_tr <- nrow(Pat)
  n_pl <- ctrl$n_placebo %||% 30L
  if (length(ctrl_units) <= n_tr || length(post_cols) == 0L ||
      length(post_cols) >= ncol(Yp)) {
    stop("Not enough control units / periods for placebo cross-validation.",
         call. = FALSE)
  }
  if (!is.null(ctrl$seed)) {
    old <- .Random.seed_safe()
    on.exit(.Random.seed_restore(old), add = TRUE)
    set.seed(ctrl$seed)
  }
  tc  <- ctrl$time_center %||% "midpoint"
  ptd <- .check_ptd(ctrl$pooled_treat_distance)
  nov <- .no_overlap_of(list(), ctrl)
  draws <- lapply(seq_len(n_pl), function(b) {
    tr <- sample.int(nrow(Yp), n_tr)
    Wp <- matrix(0, nrow(Yp), ncol(Yp))
    Wp[tr, ] <- Pat                       # stamp one real pattern per unit
    # Spell groups of the placebo assignment (same start/end, pooled across
    # units): the pooled estimands the real fit will use (own-group distance
    # overrides included, as in the Stata command's placebo CV).
    groups <- lapply(.treatment_spells(Wp), function(g) {
      g$t_center <- .treated_block_center(g$cols, tc)
      g$du       <- .unit_distance_to_avg(Yp, Wp, g$us, g$cols, ptd$unit, nov)
      g$self_time <- ptd$time
      g
    })
    list(Wp = Wp, groups = groups, post_cols = post_cols)
  })
  list(Yp = Yp, ctrl_units = ctrl_units, draws = draws)
}

#' Placebo-RMSE criterion: mean squared placebo ATT across the draws.
#'
#' Each placebo ATT is a pooled estimate on the control panel: within each
#' treatment spell group of the draw the weights are anchored to that group's
#' units and spell centre, the group placebo ATT is the mean gap over its
#' placebo cells, and groups are combined cell-weighted -- the per-spell,
#' cell-weighted scoring of the official Stata command
#' (`trop_placebo_rmse_path()`), which "rehearses" the pooled estimand under
#' the real adoption pattern. With a single group (block adoption) this
#' collapses to the single-anchor pooled ATT, matching the
#' `TROP_TWFE_average` placebo tuning of the official Python package. The true
#' placebo effect is zero, so smaller is better. Penalty selection therefore
#' uses the pooled ATT even when the final fit uses `anchor = "per_cell"`.
#'
#' Returns `list(Q, warm)` like `.trop_cv_Q()`; `warm` holds, per placebo
#' draw, a list of fitted solver states (one per cohort) when
#' `keep_state = TRUE`, enabling the warm-start nuclear path in
#' `.trop_select_lambda()`.
#' @keywords internal
#' @noRd
.trop_cv_Q_placebo <- function(pb, lam, ctrl, X = NULL,
                               warm = NULL, keep_state = FALSE) {
  Yp <- pb$Yp; Tt <- ncol(Yp)
  one <- function(k) {
    d <- pb$draws[[k]]
    ng <- length(d$groups)
    states <- if (keep_state) vector("list", ng) else NULL
    att <- 0; wsum <- 0
    for (g in seq_len(ng)) {
      gr <- d$groups[[g]]
      wmat <- .trop_weight_matrix(gr$du, gr$t_center, Tt, lam,
                                  self_cols = gr$cols, self_time = gr$self_time)
      fit  <- .trop_solve(Yp, d$Wp, wmat, lam, ctrl,
                          state_init = if (is.null(warm)) NULL
                                       else warm[[k]][[g]],
                          X = X)
      cells <- matrix(FALSE, nrow(Yp), Tt)
      cells[gr$us, gr$cols] <- TRUE       # this cohort's placebo cells
      # Only observed cells can be scored: on an unbalanced panel a placebo
      # cell can land on an NA hole. Cohorts are combined weighted by their
      # *scored* cell count (equal to gr$size on a complete panel).
      cells <- cells & is.finite(Yp)
      sz <- sum(cells)
      if (sz > 0L) {
        tau_g <- mean((Yp - fit$M)[cells])
        att   <- att + sz * tau_g
        wsum  <- wsum + sz
      }
      if (keep_state) states[[g]] <- .solver_state(fit)
    }
    # A draw with no scoreable cell at all (every placebo cell unobserved) is
    # skipped rather than poisoning the criterion, mirroring the per-draw
    # skipping of the official Stata command (trop_placebo_rmse_path()).
    err <- if (wsum > 0) (att / wsum)^2 else NA_real_
    if (keep_state) list(err = err, state = states) else err
  }
  par <- (ctrl$workers %||% 1L) > 1L
  res <- .par_lapply(seq_along(pb$draws), one, parallel = par)
  # Skipped (degenerate) draws are dropped from the criterion; if every draw
  # was degenerate the criterion is undefined and the search cannot proceed.
  Q_of <- function(errs) {
    errs <- errs[is.finite(errs)]
    if (!length(errs))
      stop("Placebo cross-validation: no placebo draw produced a scoreable ",
           "cell (check for missing outcomes on the control units).",
           call. = FALSE)
    mean(errs)
  }
  if (keep_state) {
    list(Q = Q_of(vapply(res, function(r) r$err, numeric(1))),
         warm = lapply(res, function(r) r$state))
  } else {
    list(Q = Q_of(unlist(res, use.names = FALSE)), warm = NULL)
  }
}

#' Coordinate-descent search over (lambda_time, lambda_unit, lambda_nn).
#'
#' Follows the warm-start scheme of footnote 2 of the paper: start from
#' lambda_nn = Inf, lambda_unit = 0, optimise each penalty marginally, then
#' cycle.
#' @keywords internal
#' @noRd
.trop_select_lambda <- function(Y, W, grids, ctrl, cv_cells, verbose = FALSE,
                                X = NULL, pat = NULL) {
  lam <- list(time = 0, unit = 0, nn = Inf)
  if (identical(ctrl$cv_method %||% "loocv", "placebo")) {
    # Placebo-RMSE criterion (option): assign placebo blocks to control units and
    # minimise the mean squared placebo ATT (as in the official Python/Stata
    # packages). See .trop_placebo_setup() / .trop_cv_Q_placebo().
    if (is.null(pat)) pat <- .assignment_pattern(W)
    pb <- .trop_placebo_setup(Y, W, pat, ctrl)
    Xp <- if (is.null(X)) NULL else
      lapply(.as_cov_list(X, nrow(Y), ncol(Y)),
             function(M) M[pb$ctrl_units, , drop = FALSE])
    eval_one <- function(lam, warm = NULL, keep_state = FALSE)
      .trop_cv_Q_placebo(pb, lam, ctrl, X = Xp, warm = warm, keep_state = keep_state)
  } else {
    # Default: leave-one-control-cell-out prediction error (eq. (4)-(5)). Unit
    # distances for each held-out CV cell do not depend on the penalties, so
    # compute them once and reuse across the whole penalty search (big saving:
    # the search evaluates the CV criterion dozens of times).
    #
    # Under staggered / general adoption, holding out one control cell at a
    # time cannot mimic the real missingness pattern (whole post-periods
    # missing per adoption cohort), which is the known failure mode of LOOCV
    # in those designs (cf. the official Stata command, which restricts
    # cv(loocv) to per-cell mode and defaults to pattern-resampled placebo CV
    # for the pooled estimand). LOOCV remains the default here, but flag it.
    if (is.null(pat)) pat <- .assignment_pattern(W)
    if (!identical(pat$type, "block")) {
      warning("Treatment adoption is staggered / non-block; leave-one-cell-out ",
              "CV cannot mimic the design's missingness pattern and may select ",
              "unreliable penalties. Consider trop_control(cv_method = ",
              "\"placebo\"), which resamples the actual adoption patterns.",
              call. = FALSE)
    }
    du_cache <- lapply(seq_len(nrow(cv_cells)), function(k) {
      i <- cv_cells[k, 1]; t <- cv_cells[k, 2]
      Wk <- W; Wk[i, t] <- 1
      .unit_distance_to(Y, Wk, i, t, .no_overlap_of(list(), ctrl))
    })
    eval_one <- function(lam, warm = NULL, keep_state = FALSE)
      .trop_cv_Q(Y, W, lam, ctrl, cv_cells, du_list = du_cache, X = X,
                 warm = warm, keep_state = keep_state)
  }

  # Triplets already scored: the cycles come back to the same ones (the last
  # cycle, which only confirms the choice, consists of nothing else).
  seen <- new.env(hash = TRUE, parent = emptyenv())
  key <- function(lam)
    paste(format(c(lam$time, lam$unit, lam$nn), digits = 17), collapse = " ")

  pick <- function(lam, which, grid) {
    # Warm-start nuclear path (as in the official Stata command): sweep the
    # lambda_nn grid from the strongest penalty (Inf, where L = 0) down to the
    # weakest, initialising each held-out solve with the full solver state
    # (fixed effects, phi and low-rank part) fitted at the previous, larger
    # penalty. The problem in eq. (2) is convex, so this changes only the
    # iteration count, never the selected value. The time/unit sweeps solve
    # from a cold start as before.
    is_nn <- identical(which, "nn")
    if (is_nn) grid <- sort(grid, decreasing = TRUE)   # Inf first
    warm <- NULL
    qs <- numeric(length(grid))
    for (gi in seq_along(grid)) {
      l2 <- lam; l2[[which]] <- grid[gi]
      k <- key(l2)
      if (is.null(seen[[k]])) {
        ev <- eval_one(l2, warm = if (is_nn) warm else NULL, keep_state = is_nn)
        assign(k, ev$Q, envir = seen)
        if (is_nn) warm <- ev$warm
      }
      qs[gi] <- seen[[k]]
    }
    best <- grid[which.min(qs)]
    if (verbose) {
      message(sprintf("  %-4s -> %.4g (Q=%.5g)", which, best, min(qs)))
    }
    best
  }

  # marginal initialisation
  lam$time <- pick(lam, "time", grids$time)
  lam$nn   <- pick(lam, "nn",   grids$nn)
  lam$unit <- pick(lam, "unit", grids$unit)

  # cycles; stop early once the selected triplet stops changing (the official
  # Python coordinate-descent iterates to a fixed point the same way).
  for (cyc in seq_len(ctrl$cv_cycles)) {
    prev <- lam[c("time", "unit", "nn")]
    lam$time <- pick(lam, "time", grids$time)
    lam$unit <- pick(lam, "unit", grids$unit)
    lam$nn   <- pick(lam, "nn",   grids$nn)
    if (identical(prev, lam[c("time", "unit", "nn")])) break
  }
  lam$Q <- seen[[key(lam)]] %||% eval_one(lam)$Q
  lam
}

#' Operator norm of the two-way-demeaned control outcome (data-scale reference).
#'
#' The largest singular value `s1` of the control-cell outcome matrix after
#' mean-filling the treated / missing cells, two-way demeaning and (when
#' covariates are supplied) partialling the covariates out. This single number
#' is the package's nuclear-norm scale reference: the default `lambda_nn` grid
#' is spread as multiples of it, and the automatic stabilising floor
#' (`trop_control(nn_floor = "auto")`) is a small fraction of it. Computed on
#' the *fitting-scale* outcome, so under `standardize = TRUE` it (and anything
#' derived from it) shrinks by exactly `1 / sd(Y)` -- the floor is
#' scale-relative in both modes.
#' @keywords internal
#' @noRd
.trop_nn_scale <- function(Y, W, X = NULL) {
  Yc <- Y
  Yc[W == 1 | is.na(Yc)] <- NA
  fill <- mean(Yc, na.rm = TRUE)
  Z <- Yc
  Z[is.na(Z)] <- fill
  Z <- Z - rowMeans(Z)
  Z <- t(t(Z) - colMeans(Z))
  # With covariates the nuclear norm penalises the residual R = L - X phi, so
  # take the scale off the covariate-residualised matrix (partial the covariates
  # out of the already two-way-demeaned Z).
  Xl <- .as_cov_list(X, nrow(Y), ncol(Y))
  if (length(Xl)) {
    Xdd <- matrix(unlist(lapply(Xl, function(M) as.numeric(.double_demean(M))),
                         use.names = FALSE), ncol = length(Xl))
    cf <- qr.coef(qr(Xdd), as.numeric(Z)); cf[is.na(cf)] <- 0
    Z <- matrix(as.numeric(Z) - as.numeric(Xdd %*% cf), nrow(Y), ncol(Y))
  }
  tryCatch(max(svd(Z)$d), error = function(e) 1)
}

#' Resolve `trop_control(nn_floor=)` to a numeric value on the fitting scale.
#'
#' Called once at each user-facing entry point (where `Y`/`W` are available on
#' the fitting scale) so that every internal solve of that fit sees the same
#' resolved number. `"auto"` (the default) resolves to
#' `nn_floor_scale * .trop_nn_scale(Y, W, X)`; a numeric `nn_floor` is
#' validated and passed through unchanged (so resolution is idempotent), and
#' `0` disables the floor entirely. A degenerate scale reference (zero /
#' non-finite) falls back to `0`.
#' @keywords internal
#' @noRd
.trop_resolve_nn_floor <- function(control, Y, W, X = NULL, s1 = NULL) {
  v <- control$nn_floor %||% "auto"
  if (is.numeric(v)) {
    if (length(v) != 1L || !is.finite(v) || v < 0)
      stop("`nn_floor` must be \"auto\" or a single non-negative finite number.",
           call. = FALSE)
    return(as.numeric(v))
  }
  if (!identical(v, "auto"))
    stop("`nn_floor` must be \"auto\" or a single non-negative finite number.",
         call. = FALSE)
  cc <- control$nn_floor_scale %||% 1e-3
  if (!is.numeric(cc) || length(cc) != 1L || !is.finite(cc) || cc < 0)
    stop("`nn_floor_scale` must be a single non-negative finite number.",
         call. = FALSE)
  if (cc == 0) return(0)
  if (is.null(s1)) s1 <- .trop_nn_scale(Y, W, X)
  if (!is.finite(s1) || s1 <= 0) return(0)
  cc * s1
}

#' Default nuclear-norm floor when the penalties are given rather than chosen.
#'
#' The floor is there for the penalty search. A penalty the user typed in is
#' applied as typed: with `lambda` supplied and the floor left at its default,
#' the floor is 0. Three cases keep one:
#' * the user asked for it (`nn_floor` or `nn_floor_scale` set in
#'   [trop_control()]);
#' * `lambda` carries `nn_floor`, i.e. it comes from an earlier fit
#'   (`fit$lambda`) or from [selected_lambda()], and has to reproduce it;
#' * `lambda_nn` is exactly 0, where the counterfactual is not determined
#'   without a floor.
#' @keywords internal
#' @noRd
.nn_floor_given_lambda <- function(control, lambda) {
  asked <- any(c("nn_floor", "nn_floor_scale") %in% attr(control, "supplied")) ||
    !identical(control$nn_floor %||% "auto", "auto") ||
    !isTRUE(all.equal(control$nn_floor_scale %||% 1e-3, 1e-3))
  if (is.null(lambda) || asked) return(control)
  own <- lambda$nn_floor
  if (is.numeric(own) && length(own) == 1L && is.finite(own) && own >= 0) {
    control$nn_floor <- own
  } else if (!isTRUE(lambda$nn == 0)) {
    control$nn_floor <- 0
  }
  control
}

#' Default penalty grids derived from the data scale.
#' @keywords internal
#' @noRd
.trop_default_grids <- function(Y, W, n_unit = 6L, n_time = 7L, X = NULL,
                                s1 = NULL) {
  # nuclear-norm grid from singular values of the demeaned control matrix
  # (.trop_nn_scale; a precomputed value can be passed in to avoid a second SVD)
  if (is.null(s1)) s1 <- .trop_nn_scale(Y, W, X)
  # The solver's soft-threshold is lambda_nn / (2 * max(weight)) (paper eq. (2)
  # loss, with no 1/2 factor), so with uniform weights the low-rank term is fully
  # shrunk to zero once lambda_nn >= 2 * s1. These multipliers spread the finite
  # grid over the non-degenerate range up to that point (the largest value nearly
  # kills L; Inf gives exactly L = 0), and keep lambda_nn on the official
  # Python/Stata scale. (Halving them would target the 1/2-loss variant and
  # under-cover the strongly-regularised region.)
  nn_grid <- c(Inf, s1 * c(1.0, 0.5, 0.2, 0.1, 0.04))

  # unit grid scaled by the median pairwise distance among control units
  tu <- which(rowSums(W) > 0)
  anchor <- if (length(tu)) tu[1] else 1
  du <- .unit_distance_to(Y, W, anchor, NULL)
  med <- stats::median(du[is.finite(du) & du > 0], na.rm = TRUE)
  if (!is.finite(med) || med <= 0) med <- 1
  unit_grid <- c(0, c(0.25, 0.5, 1, 2, 4)[seq_len(n_unit - 1)]) / med

  # time grid (decay per period)
  time_grid <- c(0, 0.02, 0.05, 0.1, 0.25, 0.5, 1)[seq_len(n_time)]

  list(time = time_grid, unit = unit_grid, nn = nn_grid)
}

# ---- main estimator ---------------------------------------------------------

#' Triply RObust Panel (TROP) estimator
#'
#' Fits the TROP estimator of Athey, Imbens, Qu & Viviano (2026) on a long
#' panel. TROP combines a low-rank-plus-two-way-fixed-effects outcome model with
#' exponential-decay unit weights (upweighting controls similar to the treated)
#' and time weights (upweighting periods near the treated periods). Penalties are
#' chosen by leave-one-out cross-validation on the control cells. The estimator
#' nests DID/TWFE, matrix completion and synthetic-control-type weighting as
#' special cases.
#'
#' @param data A long `data.frame` with one row per unit-time.
#' @param outcome,treatment,unit,time Column names (strings). `treatment` must be
#'   a 0/1 indicator of *active* treatment in that cell (works for block,
#'   staggered, and non-absorbing designs).
#' @param covariates Optional character vector of column names for time-varying
#'   covariates. When supplied, the low-rank term is augmented additively as
#'   \eqn{L_{js} = X_{js}'\phi + R_{js}} (Athey, Imbens, Qu & Viviano 2025,
#'   Section 6.2): the covariate-linear part is unpenalised and the nuclear norm
#'   applies to the residual \eqn{R}. Penalty cross-validation is performed on the
#'   covariate-residualised model. Covariates must be fully observed (including in
#'   treated cells, where they enter the counterfactual). The fitted coefficients
#'   are returned in `$phi`.
#' @param lambda Optional named list `list(time=, unit=, nn=)` to fix the
#'   penalties and skip cross-validation. When `standardize = TRUE`, supplied
#'   penalties are interpreted on the standardized-outcome scale. They are
#'   applied exactly as given. (The small stabilising floor that the solver adds
#'   to a finite `nn` during and after cross-validation is off here unless you
#'   set it in [trop_control()]; it stays on for `nn = 0`.) To reuse the
#'   penalties of an earlier fit, pass its `$lambda` as a whole: it carries the
#'   floor that was used, so the fit is reproduced.
#' @param standardize Logical; if `TRUE`, the outcome is standardized internally
#'   as `(Y - mean(Y)) / sd(Y)` (over all observed cells) before fitting, and
#'   the ATT, standard error, confidence interval, per-cell effects and
#'   counterfactual are mapped back to the raw outcome scale. This matches the
#'   convention of the official Stata command (v0.2.1+); as there, the selected
#'   `lambda` values are reported on the *standardized* scale, which makes them
#'   comparable across outcomes and across implementations. Default `FALSE`
#'   (raw outcome, the previous behaviour). The returned `panel$Y` is on the
#'   fitting (standardized) scale, with the centre/scale stored in `$scaling`.
#' @param anchor How weights are anchored to treated cells: `"per_cell"`
#'   re-solves eq. (2) with cell-specific weights for every treated cell
#'   (faithful to the paper); `"pooled"` solves once per *treatment spell
#'   group* -- treated cells with the same start and end period, pooled across
#'   units, the `group(time)` estimands of the official Stata command -- with
#'   weights anchored to that group (unit distances to the average trajectory
#'   of the group's units over the periods in which none of them is treated,
#'   time distances to the midpoint of the spell; see [trop_control()]'s
#'   `time_center`). Simultaneous permanent adoption is one group, staggered
#'   adoption gives one group per cohort, and a unit that switches in and out
#'   of treatment contributes one group per spell; the ATT is the
#'   treated-cell-weighted average of the group effects, which are returned in
#'   `$tau_groups`. `"auto"` (default) uses `per_cell` when there are at most
#'   `max_cells` treated cells and `pooled` otherwise. `trop_matrix()` has no
#'   `anchor` argument; it is always pooled over a single trailing block.
#' @param se Standard-error method: `"bootstrap"` (default; unit-level block
#'   bootstrap, stratified by treatment status unless
#'   `trop_control(boot_resample = "controls")`), `"jackknife"`
#'   (delete-one-unit over *every* unit, treated and control, as the Stata
#'   command's `vce(jackknife)`; replicates that leave no treated unit are
#'   skipped), `"auto"` (jackknife when there are at least 2 treated units,
#'   else bootstrap), or `"none"`.
#' @param grids Optional list of penalty grids; see [trop_control()].
#' @param control A list of solver/CV settings from [trop_control()].
#' @param verbose Logical; print CV progress.
#' @param convention Whose conventions to follow where the TROP implementations
#'   differ: `"cfcompare"` (default; this package's own defaults, i.e. nothing
#'   is changed), `"paper"`, `"python"` (the official Python package) or
#'   `"stata"` (the official Stata command). See the Conventions section.
#' @section Conventions:
#' The paper, the official Python package and the official Stata command agree
#' on the working model but make different choices around it. `convention` sets
#' the matching group of `trop()` and [trop_control()] settings in one go
#' (checked against Python `trop` v0.1.11 and Stata `trop` v0.2.9):
#'
#' | | `"paper"` | `"python"` | `"stata"` |
#' |:--|:--|:--|:--|
#' | `anchor` | `"per_cell"` | `"pooled"` | `"pooled"` |
#' | `standardize` | `FALSE` | `FALSE` | `TRUE` |
#' | `time_center` | not used | `"python"` | `"midpoint"` |
#' | `no_overlap` | not defined | not needed | `"zero"` |
#' | `nn_floor` | `0` | `0` | `0` |
#' | `cv_method` | `"loocv"` | `"placebo"` | `"placebo"` |
#' | `n_cv_cells` / `n_placebo` | all control cells | 200 draws | 200 draws |
#' | `cv_cycles` | unchanged | until stable (at most 50) | until stable (at most 50) |
#' | `grids` | unchanged | unchanged | the command's default grids |
#' | `boot_resample` | `"stratified"` | `"controls"` | `"stratified"` |
#' | `boot_ci` | unchanged | `"percentile"` | `"percentile"` |
#'
#' Anything you set yourself wins: arguments given to `trop()` or
#' [trop_control()] are kept, and those that depart from the convention are
#' listed in `$convention_overrides` and by `print()`. Under `"stata"`,
#' `anchor = "per_cell"` is the command's `group(cell)` and brings its
#' leave-one-out cross-validation over all control cells.
#'
#' `se` and the number of bootstrap replications are not part of a convention
#' (the Stata command reports no inference unless asked, the Python package
#' uses 1000 draws). With the same fixed `lambda`, estimates agree with the
#' official software to solver tolerance. Penalties chosen by cross-validation
#' need not coincide, because the placebo draws come from different random
#' number generators and, for Python, the grids and starting values are the
#' user's. `lambda` is on the scale of the fit, so the same numbers mean
#' different penalties under `"stata"` (standardized outcome) and the others.
#'
#' The Python package is written for a single block of treated periods at the
#' end of the panel. On any other design `convention = "python"` gives a
#' warning and pools by treatment spell. Covariates are not part of either
#' official package; supplying them uses this package's extension.
#' @return An object of class `trop`: a list with the ATT `estimate`,
#'   `std.error`, `conf.low`/`conf.high`, the selected penalties `lambda`,
#'   any covariate coefficients `phi`, per-cell effects (`tau_cells`), the
#'   per-spell-group effects `tau_groups` (pooled anchor only: one row per
#'   group with its start/end period, unit and cell counts and `estimate`;
#'   the ATT is their `n_cells`-weighted average), the estimated
#'   counterfactual matrix, the reshaped panel, and `scaling` (the outcome
#'   centre/scale used internally; the identity unless `standardize = TRUE`),
#'   and the `convention` followed with any `convention_overrides`.
#'   All effect and outcome-level components are on the raw outcome scale;
#'   `panel$Y` and `lambda` are on the fitting scale.
#' @references Athey, S., Imbens, G. W., Qu, Z., & Viviano, D. (2026).
#'   Triply Robust Panel Estimators. \emph{Journal of Applied Econometrics}. \doi{10.1002/jae.70061}.
#' @examples
#' df <- sim_panel(N = 14, T = 9, n_treated = 3, t0 = 6, seed = 1)
#' # fixed penalties keep this example fast and deterministic; omit `lambda`
#' # to choose (time, unit, nn) by cross-validation
#' fit <- trop(df, "y", "w", "id", "t",
#'             lambda = list(time = 0.1, unit = 0.5, nn = 2), se = "none")
#' fit
#'
#' \donttest{
#' # the same panel under each implementation's conventions
#' cv <- c("paper", "python", "stata")
#' fits <- lapply(stats::setNames(cv, cv), function(k)
#'   trop(df, "y", "w", "id", "t", se = "none", convention = k,
#'        control = trop_control(n_placebo = 20L, n_cv_cells = 20L, seed = 1L)))
#' do.call(bind_att, fits)
#' }
#' @export
trop <- function(data, outcome, treatment, unit, time,
                 covariates = NULL,
                 lambda = NULL,
                 standardize = FALSE,
                 anchor = c("auto", "per_cell", "pooled"),
                 se = c("bootstrap", "auto", "jackknife", "none"),
                 grids = NULL,
                 control = trop_control(),
                 verbose = FALSE,
                 convention = c("cfcompare", "paper", "python", "stata")) {
  convention <- match.arg(convention)
  given <- c(if (!missing(anchor)) "anchor",
             if (!missing(standardize)) "standardize",
             if (!is.null(grids)) "grids")
  anchor <- match.arg(anchor)
  se <- match.arg(se)
  cs <- .apply_convention(convention, given, anchor, standardize, grids, control)
  anchor <- cs$anchor; standardize <- cs$standardize
  grids <- cs$grids; control <- cs$control
  m <- .panel_to_matrices(data, outcome, treatment, unit, time)
  # Optional outcome standardization (Stata convention): fit on
  # (Y - mean) / sd and map the results back to the raw scale below.
  sc <- .trop_scaling(m$Y, standardize)
  m$Y <- (m$Y - sc$center) / sc$scale
  Y <- m$Y; W <- m$W
  pat <- .assignment_pattern(W)
  X <- .covariate_matrices(data, covariates, unit, time, m$units, m$times)
  if (convention == "python" && !identical(pat$type, "block"))
    warning("convention = \"python\": the official Python package assumes one ",
            "block of treated periods at the end of the panel. This design is ",
            "not of that form, so cells are pooled by treatment spell instead.",
            call. = FALSE)
  if (convention %in% c("python", "stata") && !is.null(X))
    message("Note: the official ", if (convention == "python") "Python package"
            else "Stata command", " has no covariates; using cfcompare's ",
            "covariate extension.")

  n_cells <- pat$n_treated_cells
  if (anchor == "auto") {
    anchor <- if (n_cells <= control$max_cells) "per_cell" else "pooled"
  }

  control <- .nn_floor_given_lambda(control, lambda)
  # Resolve the nuclear-norm stabilising floor (trop_control(nn_floor=)) on the
  # fitting-scale outcome -- so it is scale-relative both for raw and for
  # standardized fits -- and share the operator-norm computation with the
  # default grids. .trop_engine() would resolve it too (idempotently); doing it
  # here keeps a single SVD when the default grids are used.
  nn_scale <- if (is.null(grids) || !is.numeric(control$nn_floor %||% "auto"))
    .trop_nn_scale(Y, W, X) else NULL
  control$nn_floor <- .trop_resolve_nn_floor(control, Y, W, X, s1 = nn_scale)
  if (is.null(grids)) grids <- .trop_default_grids(Y, W, X = X, s1 = nn_scale)

  eng <- .trop_engine(Y, W, pat, lambda, grids, control, anchor, se,
                      control$conf_level, verbose, X = X)
  if (length(eng$phi)) eng$phi <- stats::setNames(eng$phi, covariates)
  m$X <- X
  eng <- .trop_unscale_engine(eng, sc)

  structure(
    c(eng, list(
      conf.level = control$conf_level,
      pattern = pat,
      panel = m,
      scaling = sc,
      outcome = outcome,
      covariates = covariates,
      convention = convention,
      convention_overrides = cs$overrides,
      call = match.call()
    )),
    class = "trop"
  )
}

#' Settings behind `trop(convention = )`.
#'
#' `args` are `trop()` arguments and `control` are `trop_control()` settings.
#' Only settings on which the implementations differ are listed; whatever is
#' absent keeps this package's default. Checked against the sources of Python
#' `trop` v0.1.11 (`estimator.py`, `cv.py`, `inference.py`) and Stata `trop`
#' v0.2.9 (`trop.ado`). Keep in step with the comparison table in
#' vignettes/articles/implementation-comparison.Rmd.
#' @keywords internal
#' @noRd
.convention_settings <- function(convention) {
  switch(convention,
    paper = list(
      args = list(anchor = "per_cell", standardize = FALSE),
      # eq. (5) sums over every control cell
      control = list(cv_method = "loocv", n_cv_cells = Inf, nn_floor = 0,
                     boot_resample = "stratified")),
    python = list(
      args = list(anchor = "pooled", standardize = FALSE),
      control = list(time_center = "python", nn_floor = 0,
                     cv_method = "placebo", n_placebo = 200L, cv_cycles = 50L,
                     boot_resample = "controls", boot_ci = "percentile")),
    stata = list(
      args = list(anchor = "pooled", standardize = TRUE,
                  # the command's default grids, on the standardized scale
                  grids = list(
                    unit = c(0, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 1.6, 2),
                    time = c(0, 0.025, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 2, 4),
                    nn = c(0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, Inf))),
      control = list(time_center = "midpoint", no_overlap = "zero",
                     nn_floor = 0, cv_method = "placebo", n_placebo = 200L,
                     cv_cycles = 50L, boot_resample = "stratified",
                     boot_ci = "percentile")),
    list(args = list(), control = list())
  )
}

#' Apply a convention without touching what the user set.
#'
#' `given` names the `trop()` arguments the user supplied. A control setting
#' counts as supplied when [trop_control()] recorded it as such, or when it
#' differs from the default (a control list that was edited by hand). Supplied
#' settings are kept; the ones that differ from the convention are returned as
#' `overrides`.
#' @keywords internal
#' @noRd
.apply_convention <- function(convention, given, anchor, standardize, grids,
                              control) {
  args <- list(anchor = anchor, standardize = standardize, grids = grids)
  over <- character(0)
  cs <- .convention_settings(convention)
  if (convention == "stata" && "anchor" %in% given &&
      identical(anchor, "per_cell")) {
    # the command's group(cell): leave-one-out CV over all control cells
    cs$args$anchor <- "per_cell"
    cs$control$n_placebo <- NULL
    cs$control$cv_method <- "loocv"
    cs$control$n_cv_cells <- Inf
  }
  for (nm in names(cs$args)) {
    if (!nm %in% given) args[[nm]] <- cs$args[[nm]]
    else if (!identical(args[[nm]], cs$args[[nm]])) over <- c(over, nm)
  }
  if (length(cs$control)) {
    dflt <- trop_control()
    for (nm in names(cs$control)) {
      want <- cs$control[[nm]]; have <- control[[nm]]
      set <- nm %in% attr(control, "supplied") ||
        !(is.null(have) || isTRUE(all.equal(have, dflt[[nm]])))
      if (!set) control[[nm]] <- want
      else if (!isTRUE(all.equal(have, want))) over <- c(over, nm)
    }
  }
  c(args[c("anchor", "standardize")], list(grids = args$grids,
                                           control = control,
                                           overrides = over))
}

#' Outcome scaling used by [trop()] (`standardize` option).
#'
#' Grand mean / SD over all observed (finite) outcome cells, as in the official
#' Stata command's `trop_standardize_outcome()`. A degenerate SD (zero, or not
#' finite) falls back to the identity transform.
#' @keywords internal
#' @noRd
.trop_scaling <- function(Y, standardize) {
  if (!isTRUE(standardize)) return(list(center = 0, scale = 1))
  v <- Y[is.finite(Y)]
  ctr <- mean(v)
  s <- stats::sd(v)
  if (!is.finite(ctr)) ctr <- 0
  if (!is.finite(s) || s <= 0) s <- 1
  list(center = ctr, scale = s)
}

#' Map a standardized-scale engine result back to the raw outcome scale.
#'
#' Effects (ATT, SE, CI half-widths, per-cell tau, covariate coefficients) scale
#' by `s`; levels (observed / counterfactual outcomes) map through
#' `center + s * y`. The selected penalties are left on the fitting
#' (standardized) scale, as in the Stata command.
#' @keywords internal
#' @noRd
.trop_unscale_engine <- function(eng, sc) {
  s <- sc$scale; ctr <- sc$center
  if (identical(s, 1) && identical(ctr, 0)) return(eng)
  eng$estimate  <- s * eng$estimate
  eng$std.error <- s * eng$std.error
  eng$conf.low  <- s * eng$conf.low
  eng$conf.high <- s * eng$conf.high
  if (!is.null(eng$tau_cells)) {
    eng$tau_cells$y      <- ctr + s * eng$tau_cells$y
    eng$tau_cells$y0_hat <- ctr + s * eng$tau_cells$y0_hat
    eng$tau_cells$tau    <- s * eng$tau_cells$tau
  }
  if (!is.null(eng$tau_groups))
    eng$tau_groups$estimate <- s * eng$tau_groups$estimate
  if (!is.null(eng$counterfactual))
    eng$counterfactual <- ctr + s * eng$counterfactual
  if (length(eng$phi)) eng$phi <- s * eng$phi
  eng
}

#' Shared TROP engine operating directly on Y / W matrices.
#'
#' Used by [trop()] and by the native DID/MC engines in [panel_compare()] so
#' that penalty selection and inference are identical across methods.
#' @keywords internal
#' @noRd
.trop_engine <- function(Y, W, pat, lambda, grids, control, anchor, se,
                         conf_level, verbose = FALSE, X = NULL) {
 # Resolve the nuclear-norm stabilising floor if the caller has not already
 # (idempotent for a numeric value), so the CV solves below, the final fit and
 # the resamples all apply the same effective penalty.
 control$nn_floor <- .trop_resolve_nn_floor(control, Y, W, X)
 .with_workers(control$workers %||% 1L, {
  # ---- choose penalties via CV (unless supplied) ----
  if (is.null(lambda)) {
    cv_cells <- .sample_control_cells(W, control$n_cv_cells, control$seed,
                                      Y = Y)
    lam <- .trop_select_lambda(Y, W, grids, control, cv_cells, verbose, X = X,
                               pat = pat)
  } else {
    lam <- utils::modifyList(list(time = 0, unit = 0, nn = Inf), lambda)
    lam$Q <- NA_real_
  }
  # Stamp the resolved floor into the lambda list: it travels with the fit, so
  # everything that later re-solves from `$lambda` (event study, plots,
  # counterfactual_matrix(), placebo tests) reproduces the same effective
  # penalty even under a fresh trop_control().
  lam$nn_floor <- control$nn_floor
  # Likewise the pooled time-centre convention (trop_control(time_center=))
  # the own-group distance overrides (pooled_treat_distance=) and the rule for
  # units without a usable comparison period (no_overlap=).
  lam$time_center <- .time_center_of(list(), control)
  lam$pooled_treat_distance <- .check_ptd(control$pooled_treat_distance)
  lam$no_overlap <- .no_overlap_of(list(), control)

  est <- .trop_att(Y, W, lam, control, anchor, pat, X = X)

  if (identical(se, "auto")) {
    se <- if (pat$n_treated_units >= 2) "jackknife" else "bootstrap"
  }
  inf <- .trop_se(Y, W, lam, control, anchor, pat, est, se, conf_level, X = X)

  list(
    estimate = est$att,
    std.error = inf$se,
    conf.low = inf$conf.low,
    conf.high = inf$conf.high,
    se.method = se,
    n_boot = inf$n_boot,
    boot_resample = if (identical(se, "bootstrap"))
      control$boot_resample %||% "stratified" else NULL,
    lambda = lam,
    anchor = anchor,
    tau_cells = est$tau_cells,
    tau_groups = est$tau_groups,
    counterfactual = est$Mhat,
    rank = est$rank,
    phi = est$phi
  )
 })
}

#' @keywords internal
#' @noRd
.sample_control_cells <- function(W, n, seed = NULL, Y = NULL) {
  ctrl_idx <- which(W == 0, arr.ind = TRUE)
  # Only observed cells can be held out and scored: on an unbalanced panel a
  # non-finite outcome cell would make the CV criterion NA (and thereby break
  # the whole penalty search), so drop such cells when Y is supplied.
  if (!is.null(Y)) {
    ctrl_idx <- ctrl_idx[is.finite(Y[ctrl_idx]), , drop = FALSE]
    if (nrow(ctrl_idx) == 0L)
      stop("No observed (finite-outcome) control cells available for ",
           "cross-validation.", call. = FALSE)
  }
  # n = Inf or n <= 0 means "all control cells": the paper's full eq. (5)
  # criterion, matching the Stata command's cells(0).
  if (!is.finite(n) || n <= 0) return(ctrl_idx)
  if (nrow(ctrl_idx) > n) {
    if (!is.null(seed)) {
      old <- .Random.seed_safe()
      on.exit(.Random.seed_restore(old), add = TRUE)
      set.seed(seed)
    }
    ctrl_idx <- ctrl_idx[sample.int(nrow(ctrl_idx), n), , drop = FALSE]
  }
  ctrl_idx
}

#' @keywords internal
#' @noRd
.Random.seed_safe <- function() {
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else NULL
}
#' @keywords internal
#' @noRd
.Random.seed_restore <- function(old) {
  if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
}

#' ATT given fixed penalties.
#' @keywords internal
#' @noRd
.trop_att <- function(Y, W, lam, ctrl, anchor, pat, X = NULL) {
  N <- nrow(Y); Tt <- ncol(Y)
  treated_cells <- which(W == 1, arr.ind = TRUE)
  Mhat <- matrix(NA_real_, N, Tt, dimnames = dimnames(Y))
  rnk <- NA_integer_
  phi <- numeric(0)

  tau_groups <- NULL
  if (anchor == "pooled") {
    # Pooled weights, one solve per treatment spell group (the Stata command's
    # group(time) estimands; a single group on a block design): unit distances
    # to the AVERAGE trajectory of the group's units, time distances to the
    # centre of the group's spell. Each group's counterfactual is kept on that
    # group's cells; see .trop_pooled_fit() for the assembly of the full matrix.
    # (Passing the vector of treated periods to .trop_weight_matrix() would
    # instead use the distance to the nearest treated period, which flattens
    # theta across the block and does not match the references.)
    groups <- pat$spells %||% .treatment_spells(W)
    pf <- .trop_pooled_fit(Y, W, lam, ctrl, groups, X = X)
    Mhat <- pf$M
    rnk <- pf$rank
    phi <- pf$phi
    # per-spell effects (the Stata command's e(group_tau) / e(group_info)):
    # the ATT below is their treated-cell-weighted average.
    cn <- colnames(Y) %||% as.character(seq_len(Tt))
    tau_groups <- do.call(rbind, lapply(groups, function(g) {
      gap <- (Y - Mhat)[g$us, g$cols, drop = FALSE]
      data.frame(start = cn[g$start], end = cn[g$end],
                 n_units = length(g$us), n_cells = sum(is.finite(gap)),
                 estimate = mean(gap[is.finite(gap)]),
                 stringsAsFactors = FALSE)
    }))
  } else {
    ranks <- integer(nrow(treated_cells))
    phis <- vector("list", nrow(treated_cells))
    st_prev <- NULL       # warm start: reuse the previous cell's full state
    for (k in seq_len(nrow(treated_cells))) {
      i <- treated_cells[k, 1]; t <- treated_cells[k, 2]
      du <- .unit_distance_to(Y, W, i, t, .no_overlap_of(lam, ctrl))
      wmat <- .trop_weight_matrix(du, t, Tt, lam)
      fit <- .trop_solve(Y, W, wmat, lam, ctrl, state_init = st_prev, X = X)
      Mhat[i, t] <- fit$M[i, t]
      ranks[k] <- fit$rank
      phis[[k]] <- fit$phi
      st_prev <- .solver_state(fit)     # consecutive cells share dimensions
    }
    rnk <- round(mean(ranks))
    # per-cell anchor re-solves once per treated cell; report the average
    # covariate coefficient across cells as a summary (the cell-specific phi is
    # already baked into each cell's counterfactual above).
    if (length(phis) && length(phis[[1]]))
      phi <- rowMeans(matrix(unlist(phis, use.names = FALSE),
                             nrow = length(phis[[1]])))
  }

  tau <- Y[treated_cells] - Mhat[treated_cells]
  rn <- rownames(Y) %||% as.character(seq_len(N))
  cn <- colnames(Y) %||% as.character(seq_len(Tt))
  tau_cells <- data.frame(
    unit = rn[treated_cells[, 1]],
    time = cn[treated_cells[, 2]],
    y = Y[treated_cells],
    y0_hat = Mhat[treated_cells],
    tau = tau,
    stringsAsFactors = FALSE
  )
  list(att = mean(tau), tau_cells = tau_cells, tau_groups = tau_groups,
       Mhat = Mhat, rank = rnk, phi = phi)
}

#' Pooled fit over treatment spell groups.
#'
#' Solves eq. (2) once per group in `groups` (from `.treatment_spells()`) with
#' weights anchored to that group -- unit distances to the group's average
#' trajectory (`.unit_distance_to_avg()`), time distances to the centre of the
#' group's spell (`.treated_block_center()`) -- excluding every treated cell of
#' the panel from the loss, as in the Stata command's `group(time)` mode
#' (v0.2.9). Consecutive groups warm-start from the previous solution.
#'
#' Returns the full `N x T` counterfactual matrix `M` assembled from the
#' group fits: each group's own cells come from that group's solve, the
#' remaining cells of a treated unit's row come from the group of the unit's
#' *first* spell (the natural reference for its pre-treatment path, e.g. in the
#' event study), and never-treated rows come from the first group. With a
#' single group (block adoption) `M` is simply that fit, so results on block
#' designs are unchanged. With uniform weights (`lambda_time = lambda_unit =
#' 0`) every group shares the same weights and the program is solved once.
#' @keywords internal
#' @noRd
.trop_pooled_fit <- function(Y, W, lam, ctrl, groups, X = NULL) {
  N <- nrow(Y); Tt <- ncol(Y)
  if (!length(groups)) stop("No treated cells found.", call. = FALSE)
  tc  <- .time_center_of(lam, ctrl)
  ptd <- .ptd_of(lam, ctrl)
  uniform <- isTRUE(lam$unit == 0) && isTRUE(lam$time == 0)
  M <- matrix(NA_real_, N, Tt, dimnames = dimnames(Y))
  ranks <- integer(length(groups)); phis <- vector("list", length(groups))
  first_spell <- integer(N)        # group index of each unit's earliest spell
  st_prev <- NULL
  fit <- NULL
  for (g in seq_along(groups)) {
    gr <- groups[[g]]
    if (is.null(fit) || !uniform) {
      du <- .unit_distance_to_avg(Y, W, gr$us, gr$cols, ptd$unit,
                                  .no_overlap_of(lam, ctrl))
      wmat <- .trop_weight_matrix(du, .treated_block_center(gr$cols, tc), Tt, lam,
                                  self_cols = gr$cols, self_time = ptd$time)
      fit <- .trop_solve(Y, W, wmat, lam, ctrl, state_init = st_prev, X = X)
      st_prev <- .solver_state(fit)
    }
    ranks[g] <- fit$rank; phis[[g]] <- fit$phi
    # rows whose earliest spell is this group take their whole path from it ...
    new <- gr$us[first_spell[gr$us] == 0L]
    first_spell[new] <- g
    if (g == 1L) M[, ] <- fit$M else if (length(new)) M[new, ] <- fit$M[new, ]
    # ... and every group keeps its own cells.
    M[gr$us, gr$cols] <- fit$M[gr$us, gr$cols]
  }
  phi <- if (length(phis[[1L]]))
    rowMeans(matrix(unlist(phis, use.names = FALSE), nrow = length(phis[[1L]])))
  else numeric(0)
  list(M = M, rank = round(mean(ranks)), phi = phi, n_groups = length(groups))
}

#' Bootstrap resample index sets (unit rows), one per replication.
#'
#' `"stratified"`: treated and control units resampled separately, each with
#' replacement, keeping both counts fixed. `"controls"`: the treated units are
#' kept as they are and only the control units are resampled with replacement
#' (`trop.bootstrap(resample = "controls")` of the official Python package).
#' @keywords internal
#' @noRd
.boot_index_sets <- function(tu, co, B, resample = c("stratified", "controls")) {
  resample <- match.arg(resample)
  # index through sample.int(): sample(x, ...) on a length-one x would draw
  # from 1:x instead (a single treated unit is a real case under "stratified")
  lapply(seq_len(B), function(b) {
    tr <- if (resample == "stratified")
      tu[sample.int(length(tu), length(tu), replace = TRUE)] else tu
    c(tr, co[sample.int(length(co), length(co), replace = TRUE)])
  })
}

#' Standard errors for the TROP ATT (jackknife / bootstrap).
#' @keywords internal
#' @noRd
.trop_se <- function(Y, W, lam, ctrl, anchor, pat, est, method, conf_level,
                     X = NULL) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  na_out <- list(se = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  if (method == "none") return(na_out)
  sub_rows <- function(idx) if (is.null(X)) NULL else
    lapply(.as_cov_list(X, nrow(Y), ncol(Y)),
           function(M) M[idx, , drop = FALSE])

  if (method == "jackknife") {
    # Delete-one-unit jackknife over EVERY unit (treated and control), as the
    # Stata command's vce(jackknife): replicates that leave no treated unit
    # (or fail) are skipped, and the variance uses the number of finite
    # replicates, (n - 1) / n * sum((a - mean(a))^2).
    N <- nrow(Y)
    if (N < 3) return(na_out)
    par <- (ctrl$workers %||% 1L) > 1L
    atts <- unlist(.par_lapply(seq_len(N), function(i) {
      keep <- setdiff(seq_len(N), i)
      Wk <- W[keep, , drop = FALSE]
      if (!any(Wk == 1) || !any(Wk == 0)) return(NA_real_)
      Yk <- Y[keep, , drop = FALSE]
      patk <- .assignment_pattern(Wk)
      tryCatch(.trop_att(Yk, Wk, lam, ctrl, anchor, patk,
                         X = sub_rows(keep))$att,
               error = function(e) NA_real_)
    }, parallel = par), use.names = FALSE)
    atts <- atts[is.finite(atts)]
    G <- length(atts)
    if (G < 2) return(na_out)
    v <- (G - 1) / G * sum((atts - mean(atts))^2)
    se <- sqrt(v)
  } else if (method == "bootstrap") {
    # Unit-level block bootstrap (Athey, Imbens, Qu & Viviano 2026): resample
    # units with replacement, keeping each unit's full time series, and
    # recompute the ATT. "stratified" (default) resamples the treated and the
    # control units separately; "controls" keeps the treated units fixed and
    # resamples only the controls (the Python package's default).
    tu <- pat$treated_units
    co <- setdiff(seq_len(nrow(Y)), tu)
    if (length(tu) < 1 || length(co) < 2) return(na_out)
    B <- ctrl$n_boot %||% 200L
    if (!is.null(ctrl$seed)) {
      old <- .Random.seed_safe(); on.exit(.Random.seed_restore(old), add = TRUE)
      set.seed(ctrl$seed)
    }
    # Draw all resample index sets up front (reproducible given the seed); the
    # ATT solves below are deterministic, so they can be evaluated in parallel
    # without affecting the draws.
    idx_list <- .boot_index_sets(tu, co, B, ctrl$boot_resample %||% "stratified")
    par <- (ctrl$workers %||% 1L) > 1L
    one_boot <- function(idx) {
      Yb <- Y[idx, , drop = FALSE]; Wb <- W[idx, , drop = FALSE]
      rownames(Yb) <- rownames(Wb) <- as.character(seq_along(idx))
      patb <- .assignment_pattern(Wb)
      if (patb$n_treated_units < 1 || length(setdiff(seq_len(nrow(Yb)),
          patb$treated_units)) < 1) return(NA_real_)
      tryCatch(.trop_att(Yb, Wb, lam, ctrl, anchor, patb,
                         X = sub_rows(idx))$att,
               error = function(e) NA_real_)
    }
    boot <- unlist(.par_lapply(idx_list, one_boot, parallel = par),
                   use.names = FALSE)
    boot <- boot[is.finite(boot)]
    if (length(boot) < 2) return(na_out)
    se <- stats::sd(boot)
    if (identical(ctrl$boot_ci %||% "percentile", "percentile")) {
      q <- stats::quantile(boot, c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2),
                           names = FALSE, type = 7)
      return(list(se = se, conf.low = q[1], conf.high = q[2],
                  n_boot = length(boot)))
    }
    return(list(se = se, conf.low = est$att - z * se,
                conf.high = est$att + z * se, n_boot = length(boot)))
  } else {
    return(na_out)
  }
  list(se = se,
       conf.low = est$att - z * se,
       conf.high = est$att + z * se)
}

#' Control settings for [trop()]
#'
#' @param max_iter Maximum solver iterations. A safeguard: the solver normally
#'   stops at `tol` long before.
#' @param tol Reference solver convergence tolerance. The applied tolerance is
#'   tightened automatically as `lambda_nn` weakens (small penalties converge
#'   slowly), keeping accuracy roughly constant across the penalty grid; a fixed
#'   tolerance otherwise under-converges at small `lambda_nn`. See [trop()].
#' @param n_cv_cells Number of control cells sampled for the CV criterion. Set
#'   to `Inf` (or `0`) to use *every* control cell, i.e. the paper's full
#'   eq. (5) criterion (the Stata command's `cells(0)`); slower but exact.
#' @param cv_cycles Number of coordinate-descent cycles in penalty selection.
#' @param cv_method Penalty cross-validation criterion. `"loocv"` (default)
#'   scores held-out control-cell prediction error (the paper's eq. (4)-(5));
#'   `"placebo"` instead stamps the *actual* treated-unit adoption patterns
#'   onto randomly resampled control units and minimises the mean squared
#'   placebo ATT (the placebo-RMSE / pattern-resampling criterion of the
#'   official Python and Stata packages). Under block adoption the two placebo
#'   variants coincide; under staggered adoption each placebo draw reproduces
#'   the real cohort structure, so `"placebo"` is the recommended choice there
#'   (a warning is emitted if `"loocv"` is used on a staggered design).
#'   Ignored when the penalties are supplied via `lambda` (CV is then
#'   skipped). The placebo criterion always uses the pooled (per-cohort
#'   block-centre, cell-weighted) ATT, even when the final fit uses
#'   `anchor = "per_cell"`.
#' @param n_placebo Number of placebo assignments drawn when
#'   `cv_method = "placebo"` (larger is more stable but slower).
#' @param max_cells Threshold for `anchor = "auto"` to switch to pooled weights.
#' @param time_center Where the pooled time weights
#'   `theta_s = exp(-lambda_time |s - c|)` are centred within a treated spell
#'   (`anchor = "pooled"`, the placebo CV criterion and the pooled
#'   counterfactual behind the plots / event study). `"midpoint"` (default)
#'   uses the true midpoint `c = (first + last) / 2` of the spell, the
#'   convention of the official Stata command (v0.2.4+); for a single treated
#'   period it reduces to the paper's per-cell distance `|s - t|`, so a single
#'   treated cell gets the same estimate under both anchors. `"python"` places
#'   the centre half a period later (`(first + last + 1) / 2`), the `T - tp/2`
#'   convention of the official Python package, which [trop_matrix()] always
#'   uses; choose it for like-for-like comparisons with that package.
#' @param pooled_treat_distance Optional overrides for the distances of a
#'   pooled group to *itself*, as a list with elements `unit` and/or `time`
#'   (single non-negative numbers; `NULL`, the default, keeps the usual
#'   distances). `unit` replaces the unit distance of every member of the group
#'   -- which is otherwise its distance to the group average, hence generally
#'   non-zero with several members -- by the given value, so
#'   `list(unit = 0)` gives the treated units the full unit weight; `time`
#'   replaces the time distance of the periods inside the spell by the given
#'   value, so `list(time = 0)` gives the treated periods the full time
#'   weight. This is the `pooled_treat_distance(unit(#) time(#))` option of the
#'   official Stata command (v0.2.6+); it applies to the pooled anchor, the
#'   placebo-CV criterion and the pooled counterfactual behind the plots /
#'   event study, and is ignored by the per-cell anchor.
#' @param no_overlap Unit weight of a unit that shares no usable period with the
#'   target (both untreated and observed), for which the paper's distance is
#'   0/0. `"farthest"` (default) gives it the largest distance found among the
#'   other units, hence the smallest positive weight; `"zero"` gives it weight
#'   zero when `lambda_unit > 0`, as the official Stata command does. This only
#'   arises in designs where units switch out of treatment, or with missing
#'   outcomes.
#' @param conf_level Confidence level for intervals.
#' @param n_boot Number of replications for the bootstrap standard error
#'   (`se = "bootstrap"`).
#' @param boot_resample Which units the bootstrap resamples: `"stratified"`
#'   (default) draws the treated and the control units separately, each with
#'   replacement (the stratified block bootstrap of the paper and of the Stata
#'   command); `"controls"` keeps the treated units fixed and resamples only
#'   the control units (the default `resample = "controls"` of the official
#'   Python package's `trop.bootstrap`, v0.1.11+, suited to designs with a
#'   single or very few treated units).
#' @param boot_ci Bootstrap confidence-interval type: `"percentile"` or
#'   `"normal"`.
#' @param nn_floor Small non-negative stabilising constant *added* to every
#'   finite `lambda_nn` inside the solver (`lambda_nn = Inf`, the DID/TWFE
#'   special case, is never affected). Rationale: the nuclear-norm proximal
#'   step soft-thresholds singular values by `lambda_nn / (2 max w)`, so at
#'   `lambda_nn = 0` the step degenerates to the identity, the completion of
#'   the treated cells is no longer pinned down by the program, and the solver
#'   converges slowly; a strictly positive floor keeps the
#'   weak-regularisation limit well posed. The default `"auto"` resolves to
#'   `nn_floor_scale * s1`, where `s1` is the operator norm (largest singular
#'   value) of the two-way-demeaned control outcome -- the same data-scale
#'   reference the default `lambda_nn` grid is built from. The floor is
#'   therefore *relative to the outcome scale*: it is resolved on the fitting
#'   scale, so it adapts automatically when `standardize = TRUE` (both modes
#'   get the same floor in relative terms). `"auto"` applies when the penalties
#'   are chosen by cross-validation; when you supply them (`trop(lambda = )`,
#'   [trop_matrix()]) the default is no floor, unless `nn_floor` or
#'   `nn_floor_scale` is set here or `lambda_nn` is 0. Supply a single non-negative
#'   number to use that exact value instead (interpreted on the fitting scale,
#'   like `lambda`), or `0` to disable the adjustment entirely, in which case
#'   penalties chosen by cross-validation are applied without it as well. The
#'   resolved value is stored in the fit as
#'   `$lambda$nn_floor` and printed when positive.
#' @param nn_floor_scale Relative constant used when `nn_floor = "auto"`: the
#'   resolved floor is `nn_floor_scale * s1` (default `1e-3`, i.e. 0.1\% of the
#'   data's operator norm -- an epsilon next to the default `lambda_nn` grid,
#'   whose smallest finite point is `0.04 * s1`). Ignored when `nn_floor` is
#'   numeric.
#' @param svd Singular-value decomposition used by the solver: `"truncated"`
#'   (default) computes only the singular triplets above the threshold, from the
#'   cross-product of the smaller dimension; `"full"` uses the complete SVD of
#'   the matrix itself. The two agree to numerical tolerance; `"full"` is slower
#'   and is there for exact numerical-agreement checks.
#' @param workers Number of parallel workers for the embarrassingly parallel
#'   loops (cross-validation cells, and the bootstrap / jackknife
#'   replicates). `1` (default) runs serially. Values `> 1` use
#'   `future.apply`/`future` when installed (a transient `multisession` plan is
#'   set up and restored automatically); if those packages are missing it falls
#'   back to serial with no error. Results are reproducible given `seed`.
#' @param seed Optional seed for CV cell sampling (reproducibility).
#' @return A list of control parameters.
#' @export
trop_control <- function(max_iter = 2000L, tol = 1e-6,
                         n_cv_cells = 120L, cv_cycles = 2L,
                         max_cells = 60L,
                         time_center = c("midpoint", "python"),
                         pooled_treat_distance = NULL,
                         no_overlap = c("farthest", "zero"),
                         conf_level = 0.95,
                         n_boot = 200L,
                         boot_resample = c("stratified", "controls"),
                         boot_ci = c("percentile", "normal"),
                         svd = c("truncated", "full"),
                         cv_method = c("loocv", "placebo"), n_placebo = 30L,
                         nn_floor = "auto", nn_floor_scale = 1e-3,
                         workers = 1L,
                         seed = NULL) {
  supplied <- setdiff(names(match.call())[-1L], "")
  no_overlap <- match.arg(no_overlap)
  boot_ci <- match.arg(boot_ci)
  boot_resample <- match.arg(boot_resample)
  svd <- match.arg(svd)
  cv_method <- match.arg(cv_method)
  time_center <- match.arg(time_center)
  pooled_treat_distance <- .check_ptd(pooled_treat_distance)
  if (!(identical(nn_floor, "auto") ||
        (is.numeric(nn_floor) && length(nn_floor) == 1L &&
         is.finite(nn_floor) && nn_floor >= 0)))
    stop("`nn_floor` must be \"auto\" or a single non-negative finite number.",
         call. = FALSE)
  if (!(is.numeric(nn_floor_scale) && length(nn_floor_scale) == 1L &&
        is.finite(nn_floor_scale) && nn_floor_scale >= 0))
    stop("`nn_floor_scale` must be a single non-negative finite number.",
         call. = FALSE)
  out <- list(max_iter = max_iter, tol = tol, n_cv_cells = n_cv_cells,
       cv_cycles = cv_cycles, max_cells = max_cells,
       time_center = time_center,
       pooled_treat_distance = pooled_treat_distance,
       no_overlap = no_overlap,
       conf_level = conf_level, n_boot = n_boot,
       boot_resample = boot_resample, boot_ci = boot_ci,
       svd = svd, cv_method = cv_method, n_placebo = n_placebo,
       nn_floor = nn_floor, nn_floor_scale = nn_floor_scale,
       workers = workers,
       seed = seed)
  # what the caller set explicitly, so trop(convention = ) can leave it alone
  if (length(supplied)) attr(out, "supplied") <- supplied
  out
}

#' @export
print.trop <- function(x, ...) {
  cat("Triply RObust Panel (TROP) estimator\n")
  cat(sprintf("  ATT = %.4f", x$estimate))
  if (is.finite(x$std.error)) {
    se_lab <- x$se.method
    if (identical(se_lab, "bootstrap") &&
        identical(x$boot_resample %||% "stratified", "controls"))
      se_lab <- "bootstrap, controls resampled"
    cat(sprintf("  (SE %.4f, %s)\n", x$std.error, se_lab))
    cat(sprintf("  %.0f%% CI: [%.4f, %.4f]\n",
                100 * x$conf.level, x$conf.low, x$conf.high))
  } else cat("\n")
  std <- !is.null(x$scaling) && (x$scaling$scale != 1 || x$scaling$center != 0)
  cat(sprintf("  penalties%s: lambda_time=%.3g, lambda_unit=%.3g, lambda_nn=%s\n",
              if (std) " (standardized-outcome scale)" else "",
              x$lambda$time, x$lambda$unit,
              ifelse(is.infinite(x$lambda$nn), "Inf",
                     sprintf("%.3g", x$lambda$nn))))
  fl <- x$lambda$nn_floor %||% 0
  if (is.numeric(fl) && is.finite(fl) && fl > 0 && is.finite(x$lambda$nn)) {
    cat(sprintf(paste0("  lambda_nn stabilising floor: +%.3g (added in the ",
                       "solver; trop_control(nn_floor = 0) disables)\n"), fl))
  }
  if (std) {
    cat(sprintf("  outcome standardized internally (mean %.4g, sd %.4g); ATT/SE/CI on the raw scale\n",
                x$scaling$center, x$scaling$scale))
  }
  cat(sprintf("  estimated rank(L)=%s, anchor=%s, design=%s\n",
              x$rank, x$anchor, x$pattern$type))
  if (!identical(x$convention %||% "cfcompare", "cfcompare")) {
    ov <- x$convention_overrides
    cat(sprintf("  convention: %s%s\n", x$convention,
                if (length(ov)) paste0(" (except as set by you: ",
                                       paste(ov, collapse = ", "), ")") else ""))
  }
  cat(sprintf("  treated cells=%d across %d unit(s)\n",
              x$pattern$n_treated_cells, x$pattern$n_treated_units))
  ptd <- x$lambda$pooled_treat_distance
  if (identical(x$anchor, "pooled") && !is.null(ptd) &&
      (!is.null(ptd$unit) || !is.null(ptd$time))) {
    cat(sprintf("  own-group distances overridden: unit=%s, time=%s\n",
                if (is.null(ptd$unit)) "default" else format(ptd$unit),
                if (is.null(ptd$time)) "default" else format(ptd$time)))
  }
  tg <- x$tau_groups
  if (!is.null(tg) && nrow(tg) > 1L) {
    cat(sprintf("  pooled over %d treatment spell group(s) (cell-weighted):\n",
                nrow(tg)))
    tg$estimate <- sprintf("% .4f", tg$estimate)
    print(tg, row.names = FALSE)
  }
  if (length(x$phi)) {
    nm <- names(x$phi) %||% paste0("X", seq_along(x$phi))
    cat("  covariate coefficients (phi):\n")
    cat(paste0(sprintf("    %-12s % .4g", nm, x$phi), collapse = "\n"), "\n")
  }
  invisible(x)
}

# ---- per-period event study -------------------------------------------------

#' Pooled TROP counterfactual matrix (all cells).
#'
#' The per-cell anchor leaves the counterfactual undefined off the treated
#' cells, but the event study needs fitted values for the pre-treatment periods
#' too. This runs the pooled, per-spell-group fit of
#' `.trop_att(anchor = "pooled")` (see `.trop_pooled_fit()`), exactly as
#' [autoplot.trop()] does for its trajectory plot, and returns the full N x T
#' fitted matrix.
#' @keywords internal
#' @noRd
.trop_pooled_M <- function(Y, W, lam, ctrl, pat, X = NULL) {
  groups <- pat$spells %||% .treatment_spells(W)
  .trop_pooled_fit(Y, W, lam, ctrl, groups, X = X)$M
}

#' Average treatment effect by event time (period relative to treatment).
#'
#' Event time is the column-index difference t - t0_i, where t0_i is the first
#' treated period of unit i; this handles irregular spacing and staggered
#' adoption naturally. Returns the mean gap Y - Mhat and the contributing cell
#' count for each event time. With `pre_periods = FALSE` only event times >= 0
#' are kept (otherwise the pre-treatment gaps become placebo / pre-trend
#' points). A pooled `M` may be supplied to avoid re-solving.
#' @keywords internal
#' @noRd
.trop_period_effects <- function(Y, W, lam, ctrl, pat, pre_periods = TRUE,
                                 M = NULL, X = NULL) {
  tu <- pat$treated_units
  if (length(tu) < 1) return(list(effect = numeric(0), n = integer(0)))
  Tt <- ncol(Y)
  if (is.null(M)) M <- .trop_pooled_M(Y, W, lam, ctrl, pat, X = X)
  gap <- Y - M
  t0 <- vapply(tu, function(i) {
    w <- which(W[i, ] == 1); if (length(w)) min(w) else NA_integer_
  }, integer(1))
  ok <- is.finite(t0); tu <- tu[ok]; t0 <- t0[ok]
  if (!length(tu)) return(list(effect = numeric(0), n = integer(0)))
  E <- outer(t0, seq_len(Tt), function(a, b) b - a)
  G <- gap[tu, , drop = FALSE]
  keep <- is.finite(G) & is.finite(E)
  if (!pre_periods) keep <- keep & (E >= 0L)
  if (!any(keep)) return(list(effect = numeric(0), n = integer(0)))
  eff <- tapply(G[keep], E[keep], mean)
  cnt <- tapply(G[keep], E[keep], length)
  list(effect = stats::setNames(as.numeric(eff), names(eff)),
       n = stats::setNames(as.integer(cnt), names(cnt)))
}

#' Per-event-time standard errors (jackknife / bootstrap).
#'
#' Mirrors `.trop_se()` but, instead of collapsing each resample to a single
#' ATT, records the vector of period effects and aggregates it by event time.
#' The expensive per-resample refit is identical; only the aggregation differs.
#' Intervals are pointwise.
#' @keywords internal
#' @noRd
.trop_event_se <- function(Y, W, lam, ctrl, pat, point, method, conf_level,
                           pre_periods, X = NULL) {
  ev <- names(point)
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  na_vec <- function() stats::setNames(rep(NA_real_, length(ev)), ev)
  empty <- function() list(se = na_vec(), conf.low = na_vec(),
                           conf.high = na_vec(), n_boot = NULL)
  if (method == "none") return(empty())
  par <- (ctrl$workers %||% 1L) > 1L
  sub_rows <- function(idx) if (is.null(X)) NULL else
    lapply(.as_cov_list(X, nrow(Y), ncol(Y)),
           function(M) M[idx, , drop = FALSE])
  to_row <- function(v) { r <- v[ev]; names(r) <- ev; r }
  col_sd <- function(M) apply(M, 2, function(x) {
    x <- x[is.finite(x)]; if (length(x) < 2) NA_real_ else stats::sd(x)
  })

  if (method == "jackknife") {
    # delete-one-unit over every unit (see .trop_se()); replicates that leave
    # no treated unit are skipped
    N <- nrow(Y)
    if (N < 3) return(empty())
    reps <- .par_lapply(seq_len(N), function(i) {
      keep <- setdiff(seq_len(N), i)
      Wk <- W[keep, , drop = FALSE]
      if (!any(Wk == 1) || !any(Wk == 0)) return(na_vec())
      Yk <- Y[keep, , drop = FALSE]
      patk <- .assignment_pattern(Wk)
      tryCatch(
        to_row(.trop_period_effects(Yk, Wk, lam, ctrl, patk, pre_periods,
                                    X = sub_rows(keep))$effect),
        error = function(e) na_vec())
    }, parallel = par)
    M <- do.call(rbind, reps)
    v <- vapply(seq_len(ncol(M)), function(j) {
      x <- M[, j]; x <- x[is.finite(x)]; g <- length(x)
      if (g < 2) NA_real_ else (g - 1) / g * sum((x - mean(x))^2)
    }, numeric(1))
    se <- sqrt(v)
    return(list(se = stats::setNames(se, ev),
                conf.low = stats::setNames(point - z * se, ev),
                conf.high = stats::setNames(point + z * se, ev),
                n_boot = NULL))
  }

  if (method == "bootstrap") {
    tu <- pat$treated_units; co <- setdiff(seq_len(nrow(Y)), tu)
    if (length(tu) < 1 || length(co) < 2) return(empty())
    B <- ctrl$n_boot %||% 200L
    if (!is.null(ctrl$seed)) {
      old <- .Random.seed_safe(); on.exit(.Random.seed_restore(old), add = TRUE)
      set.seed(ctrl$seed)
    }
    idx_list <- .boot_index_sets(tu, co, B, ctrl$boot_resample %||% "stratified")
    one <- function(idx) {
      Yb <- Y[idx, , drop = FALSE]; Wb <- W[idx, , drop = FALSE]
      rownames(Yb) <- rownames(Wb) <- as.character(seq_along(idx))
      patb <- .assignment_pattern(Wb)
      if (patb$n_treated_units < 1 || length(setdiff(seq_len(nrow(Yb)),
          patb$treated_units)) < 1) return(na_vec())
      tryCatch(
        to_row(.trop_period_effects(Yb, Wb, lam, ctrl, patb, pre_periods,
                                    X = sub_rows(idx))$effect),
        error = function(e) na_vec())
    }
    reps <- .par_lapply(idx_list, one, parallel = par)
    M <- do.call(rbind, reps)
    nfin <- colSums(is.finite(M)); se <- col_sd(M)
    if (identical(ctrl$boot_ci %||% "percentile", "percentile")) {
      qs <- vapply(seq_len(ncol(M)), function(j) {
        x <- M[, j]; x <- x[is.finite(x)]
        if (length(x) < 2) c(NA_real_, NA_real_)
        else stats::quantile(x, c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2),
                             names = FALSE, type = 7)
      }, numeric(2))
      lo <- qs[1, ]; hi <- qs[2, ]
    } else { lo <- point - z * se; hi <- point + z * se }
    return(list(se = stats::setNames(se, ev),
                conf.low = stats::setNames(lo, ev),
                conf.high = stats::setNames(hi, ev),
                n_boot = max(nfin)))
  }

  # any other method (e.g. "none") -> no pointwise standard errors
  return(empty())
}

#' Per-period (event-study) effects from a TROP fit
#'
#' Decomposes a fitted [trop()] ATT into per-period treatment effects indexed by
#' event time (periods relative to each unit's first treated period) and attaches
#' pointwise standard errors and confidence intervals. The same resampling used
#' for the overall SE is reused: each resample's per-cell effects are aggregated
#' by event time rather than into a single mean, so no extra modelling
#' assumptions are introduced. With `pre_periods = TRUE` the pre-treatment gaps
#' are returned as placebo / pre-trend points (a flat, near-zero pre-period
#' profile supports the design).
#'
#' Because the treated composition varies across bootstrap resamples and each
#' event time draws on relatively few cells, the per-period intervals are wider
#' than the overall ATT interval and cover each point individually (they are not
#' simultaneous bands).
#'
#' @param object A `trop` fit from [trop()].
#' @param se Standard-error method for the per-period effects: `"bootstrap"`
#'   (default; unit-level block bootstrap, stratified unless
#'   `trop_control(boot_resample = "controls")`), `"jackknife"`
#'   (delete-one-unit over every unit, as for the overall ATT), or `"none"`.
#' @param pre_periods Logical; include pre-treatment event times as placebo /
#'   pre-trend points (default `TRUE`).
#' @param control A list of solver/CV/bootstrap settings from [trop_control()];
#'   defaults to `trop_control()`. Use it to set `n_boot`, `boot_ci`, `seed`, and
#'   `workers` for the resampling.
#' @param ... Unused.
#' @return An object of class `trop_event_study`: a list whose `estimates` is a
#'   `data.frame` with one row per event time (`event_time`, `estimate`,
#'   `std.error`, `conf.low`, `conf.high`, `n_cells`, `period`), plus the overall
#'   `att`, the `se.method`, and metadata.
#' @references Athey, S., Imbens, G. W., Qu, Z., & Viviano, D. (2026).
#'   Triply Robust Panel Estimators. \emph{Journal of Applied Econometrics}. \doi{10.1002/jae.70061}.
#' @seealso [autoplot.trop_event_study()] to plot the result.
#' @examples
#' \donttest{
#' df  <- sim_panel(N = 16, T = 9, n_treated = 4, t0 = 6, att = 3, seed = 1)
#' # fixed penalties keep the example fast; omit `lambda` to cross-validate
#' fit <- trop(df, "y", "w", "id", "t", se = "none",
#'             lambda = list(time = 0.1, unit = 0.5, nn = 2))
#' es  <- trop_event_study(fit, se = "bootstrap", pre_periods = TRUE,
#'                         control = trop_control(n_boot = 20L, seed = 1))
#' es
#' }
#' @export
trop_event_study <- function(object,
                             se = c("bootstrap", "jackknife", "none"),
                             pre_periods = TRUE, control = NULL, ...) {
  stopifnot(inherits(object, "trop"))
  se <- match.arg(se)
  cl <- match.call()
  if (is.null(control)) control <- trop_control()
  conf_level <- object$conf.level %||% control$conf_level
  Y <- object$panel$Y; W <- object$panel$W
  pat <- object$pattern; lam <- object$lambda
  X <- object$panel$X
  # panel$Y (and lam) live on the fitting scale; effects computed below are
  # mapped back to the raw outcome scale via the fit's stored scaling.
  s_out <- (object$scaling %||% list(scale = 1))$scale
  if (pat$n_treated_units < 1) stop("No treated units.", call. = FALSE)

  .with_workers(control$workers %||% 1L, {
    M <- .trop_pooled_M(Y, W, lam, control, pat, X = X)
    pe <- .trop_period_effects(Y, W, lam, control, pat, pre_periods, M = M,
                               X = X)
    point <- pe$effect
    if (!length(point)) stop("No event-time cells.", call. = FALSE)
    evt <- as.integer(names(point)); ord <- order(evt)
    point <- point[ord]; evt <- evt[ord]
    inf <- .trop_event_se(Y, W, lam, control, pat, point, se, conf_level,
                          pre_periods, X = X)
    res <- data.frame(
      event_time = evt,
      estimate   = s_out * as.numeric(point),
      std.error  = s_out * as.numeric(inf$se[as.character(evt)]),
      conf.low   = s_out * as.numeric(inf$conf.low[as.character(evt)]),
      conf.high  = s_out * as.numeric(inf$conf.high[as.character(evt)]),
      n_cells    = as.integer(pe$n[as.character(evt)]),
      period     = ifelse(evt < 0L, "pre", "post"),
      stringsAsFactors = FALSE)
    structure(
      list(estimates = res, att = object$estimate, se.method = se,
           n_boot = inf$n_boot, conf.level = conf_level,
           pre_periods = pre_periods, lambda = lam, pattern = pat,
           outcome = object$outcome, call = cl),
      class = "trop_event_study")
  })
}

#' @export
print.trop_event_study <- function(x, digits = 4, ...) {
  cat("TROP event study (per-period ATT)\n")
  cat(sprintf("  overall ATT = %.4f\n", x$att))
  est <- x$estimates
  n_post <- sum(est$period == "post")
  n_pre  <- sum(est$period == "pre")
  cat(sprintf("  event times: %d post-treatment", n_post))
  if (n_pre > 0) cat(sprintf(", %d pre-treatment (placebo)", n_pre))
  cat("\n")
  se_lab <- switch(x$se.method %||% "none",
    bootstrap = if (!is.null(x$n_boot))
                  sprintf("bootstrap (%d reps)", x$n_boot) else "bootstrap",
    jackknife = "jackknife", none = "none",
    x$se.method)
  cat(sprintf("  SE: %s; %.0f%% pointwise CI\n", se_lab, 100 * x$conf.level))
  print(format(est, digits = digits), row.names = FALSE)
  invisible(x)
}
