# Compare TROP inference (standard-error) methods on a single fit: choose the
# penalties once by cross-validation, then re-run each requested SE method on
# that fixed estimate so the point estimate is identical across rows and only
# the uncertainty differs.

#' Compare TROP standard-error methods on one fit
#'
#' Refits the TROP estimator under several inference methods --- the unit-level
#' block bootstrap and/or the delete-one-unit jackknife (over every unit) ---
#' and returns the estimate, standard error and confidence interval from each on
#' the common [`cf_att_tbl`][as_att] schema. The penalties are chosen once (a
#' single `se = "none"` fit --- by cross-validation, or fixed up front with
#' `lambda`) and reused for every inference method, exactly as [trop_ablation()]
#' reuses one fit's penalties, so the ATT is
#' identical across rows and only the uncertainty changes. This is the table to
#' reach for when checking how sensitive the confidence interval is to the choice
#' of resampling scheme --- it is an *inference-mode* comparison, not an
#' estimator comparison, so all rows share one point estimate by construction.
#'
#' @param data,outcome,treatment,unit,time,covariates Passed to [trop()].
#' @param lambda Optional named list `list(time=, unit=, nn=)` to fix the
#'   penalties and skip cross-validation, exactly as in [trop()]. When `NULL`
#'   (the default) the penalties are chosen once by cross-validation; either way
#'   the resolved penalties are shared by every inference method.
#' @param se Character vector of inference methods to compare; any of
#'   `"bootstrap"`, `"jackknife"`. Defaults to both. (To compare anchors or
#'   penalty constraints instead, see [trop()]'s `anchor` argument and
#'   [trop_ablation()].)
#' @param anchor Weight anchoring, as in [trop()] (default `"pooled"`).
#' @param control A [trop_control()] list, shared by every fit. Set `n_boot`
#'   here to control the bootstrap replications.
#' @param labels Optional `method` labels, one per `se`; defaults to
#'   `"Bootstrap SE"` / `"Jackknife SE"`.
#' @return An object of class `cf_se_comparison` (extending `cf_att_tbl`) with one
#'   row per inference method, sharing a common point estimate. If a method does
#'   not apply to the design (for example the bootstrap with a single control
#'   unit) it
#'   still contributes a row, carrying the shared estimate with `NA` uncertainty
#'   and an explanatory `note`.
#' @seealso [trop()], [trop_ablation()], [bind_att()]
#' @examples
#' df <- sim_panel(N = 16, T = 9, n_treated = 3, t0 = 6, att = 2, seed = 1)
#' \donttest{
#' compare_se_modes(df, "y", "w", "id", "t",
#'                  control = trop_control(n_cv_cells = 5L, cv_cycles = 1L,
#'                                         tol = 1e-3, n_boot = 20L,
#'                                         seed = 1L))
#'
#' # Fix the penalties (skip cross-validation), as with trop()'s `lambda`:
#' compare_se_modes(df, "y", "w", "id", "t",
#'                  lambda = list(time = 0, unit = 0, nn = Inf),
#'                  control = trop_control(n_boot = 20L))
#' }
#' @export
compare_se_modes <- function(data, outcome, treatment, unit, time,
                             covariates = NULL,
                             lambda = NULL,
                             se = c("bootstrap", "jackknife"),
                             anchor = "pooled",
                             control = trop_control(),
                             labels = NULL) {
  se_choices <- c("bootstrap", "jackknife")
  if (missing(se)) se <- se_choices
  se <- unique(match.arg(se, se_choices, several.ok = TRUE))
  pretty <- c(bootstrap = "Bootstrap SE", jackknife = "Jackknife SE")
  labs <- labels %||% unname(pretty[se])
  if (length(labs) != length(se))
    stop("`labels` must have the same length as `se` (", length(se), ").",
         call. = FALSE)

  # One cross-validated fit supplies both the point estimate and the penalties
  # reused (fixed) by every inference method below.
  fit0 <- trop(data, outcome, treatment, unit, time,
               covariates = covariates, lambda = lambda, anchor = anchor,
               se = "none", control = control)
  lam0 <- fit0$lambda
  # with the floor of that fit, so estimate and standard errors share it
  lam <- list(time = lam0$time, unit = lam0$unit, nn = lam0$nn,
              nn_floor = lam0$nn_floor)

  # Bootstrap replication count, captured from the bootstrap fit (the achieved
  # number of finite resamples, exactly as autoplot.trop() reports) so the plot
  # can name it in its subtitle. NULL when no bootstrap SE was requested or the
  # bootstrap was degenerate.
  n_boot <- NULL

  one <- function(s, lb) {
    f <- tryCatch(
      trop(data, outcome, treatment, unit, time,
           covariates = covariates, lambda = lam,
           anchor = anchor, se = s, control = control),
      error = function(e) e)
    if (inherits(f, "error")) {
      row <- as_att(fit0, method = lb)
      row$std.error <- NA_real_
      row$conf.low  <- NA_real_
      row$conf.high <- NA_real_
      row$note <- paste0("SE '", s, "' failed: ", conditionMessage(f))
      row
    } else {
      if (identical(s, "bootstrap")) n_boot <<- f$n_boot
      as_att(f, method = lb)
    }
  }

  out <- .rbind_att(Map(one, se, labs))
  attr(out, "outcome") <- outcome
  attr(out, "anchor")  <- anchor
  attr(out, "n_boot")  <- n_boot
  class(out) <- c("cf_se_comparison", "cf_att_tbl", "data.frame")
  out
}

#' Plot a TROP standard-error comparison
#'
#' Forest plot of a [compare_se_modes()] result: every row carries the same TROP
#' point estimate and only the confidence interval differs between resampling
#' schemes. Zero is always kept in view and marked with a dashed reference line,
#' since whether the interval covers zero is the quantity of interest.
#'
#' @param object A `cf_se_comparison` from [compare_se_modes()].
#' @param ... Unused.
#' @return A \pkg{ggplot2} object.
#' @export
autoplot.cf_se_comparison <- function(object, ...) {
  .need_ggplot()
  df <- as.data.frame(object)
  df <- df[!is.na(df$estimate), , drop = FALSE]
  df$method <- factor(df$method, levels = rev(unique(df$method)))
  has_ci <- any(is.finite(df$conf.low) & is.finite(df$conf.high))

  # whether 0 sits inside the interval is the question, so 0 is always in view
  # and marked, with the axis spanning from 0 out to the intervals.
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$estimate, y = .data$method)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55")
  if (has_ci) {
    # horizontal errorbar via orientation = "y" (ggplot2 >= 3.3.0);
    # geom_errorbarh() was deprecated in ggplot2 4.0.0
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$conf.low, xmax = .data$conf.high),
      width = 0.16, orientation = "y", na.rm = TRUE)
  }
  # Subtitle reports the bootstrap replication count, mirroring the "<n> reps"
  # style of the package's other autoplots (autoplot.cf_rmse_curve()'s Monte
  # Carlo reps per point, autoplot.trop()'s "Bootstrap SE (<n> reps)"). When no
  # bootstrap SE was requested it falls back to noting the shared point estimate.
  n_boot <- attr(object, "n_boot")
  sub_txt <- if (!is.null(n_boot))
    sprintf("%d bootstrap reps", n_boot)
  else
    "Point estimate fixed by cross-validation"

  p +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::labs(
      x = "ATT estimate", y = NULL,
      title = "Comparison across SE methods",
      subtitle = sub_txt) +
    ggplot2::theme_minimal(base_size = 12) +
    .center_titles()
}

#' @export
plot.cf_se_comparison <- function(x, ...) print(autoplot(x, ...))
