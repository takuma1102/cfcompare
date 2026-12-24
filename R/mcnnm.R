# Internal numerical engine for the TROP working model.
# The solver itself is compiled (src/solver.cpp); it uses the BLAS / LAPACK that
# R uses and no other package.

#' Singular-value soft-thresholding
#'
#' Computes \eqn{\mathrm{SVT}_\tau(X) = U \, \mathrm{diag}(\max(d - \tau, 0)) \, V'}.
#' This is the proximal step used inside the solver, exposed for testing.
#'
#' @param X A numeric matrix.
#' @param tau Non-negative threshold.
#' @param method `"truncated"` computes only the singular triplets above `tau`,
#'   from the eigenvectors of the smaller cross-product of `X`; `"full"` uses
#'   the complete SVD of `X`. They agree to numerical tolerance.
#' @return A list with the thresholded matrix `L`, its `rank`, and the
#'   shrunken singular values `d` (those that were computed).
#' @keywords internal
#' @noRd
.svt <- function(X, tau, method = c("truncated", "full")) {
  method <- match.arg(method)
  if (is.infinite(tau)) {
    return(list(L = matrix(0, nrow(X), ncol(X)), rank = 0L, d = numeric(0)))
  }
  storage.mode(X) <- "double"
  .Call(cf_svt, X, as.double(tau), identical(method, "full"))
}

#' Two-way within transformation (double demeaning) of a complete matrix.
#'
#' Subtracts row means, column means, and adds back the grand mean. For a
#' balanced (complete) matrix this is the exact residual maker for additive
#' two-way fixed effects, used to partial the fixed effects out of the
#' covariates (Frisch-Waugh-Lovell) in the covariate-augmented solver.
#' @keywords internal
#' @noRd
.double_demean <- function(M) {
  M - rowMeans(M) -
    matrix(colMeans(M), nrow(M), ncol(M), byrow = TRUE) + mean(M)
}

#' Normalise the `covariates` argument to a list of N x T matrices.
#'
#' Accepts `NULL` (no covariates), a single N x T matrix, an N x T x K array, or
#' a list of N x T matrices; validates the dimensions and that every covariate is
#' fully observed.
#' @keywords internal
#' @noRd
.as_cov_list <- function(X, N, Tt) {
  if (is.null(X)) return(list())
  if (is.list(X) && !is.data.frame(X)) {
    Xl <- X
  } else if (is.array(X) && length(dim(X)) == 3L) {
    Xl <- lapply(seq_len(dim(X)[3L]), function(k) X[, , k])
  } else if (is.matrix(X)) {
    Xl <- list(X)
  } else {
    stop("`covariates` must be a matrix, an N x T x K array, or a list of ",
         "matrices.", call. = FALSE)
  }
  for (k in seq_along(Xl)) {
    Mk <- Xl[[k]]
    if (!is.matrix(Mk) || nrow(Mk) != N || ncol(Mk) != Tt) {
      stop("Each covariate must be an ", N, " x ", Tt, " matrix.", call. = FALSE)
    }
    if (anyNA(Mk)) {
      stop("Covariates must be fully observed (no NA), including treated cells.",
           call. = FALSE)
    }
  }
  Xl
}

#' Weighted nuclear-norm matrix completion with two-way fixed effects
#'
#' Solves the TROP working-model program
#' \deqn{\min_{\alpha,\beta,L} \sum_{j,s} m_{js} w_{js}
#'   (Y_{js} - \alpha_j - \beta_s - L_{js})^2 + \lambda \lVert L \rVert_*}
#' (paper eq. (2); no 1/2 factor in the loss, so `lambda` is on the same scale
#' as in the official Python and Stata packages). Only cells with `mask == 1`
#' enter the loss; the fitted matrix `M` provides counterfactual predictions for
#' every cell, including the excluded (treated) ones.
#'
#' The compiled solver (`src/solver.cpp`) profiles the unpenalised part out by
#' weighted least squares at every step and runs an accelerated proximal
#' gradient method (FISTA with adaptive restart) on `L`. Setting `lambda = Inf`
#' forces `L = 0` and returns the weighted two-way fixed-effects (DID/TWFE) fit,
#' which is then exact (no iteration); finite `lambda` with uniform weights
#' yields the matrix-completion (MC) estimator.
#'
#' When `X` is supplied (a list of N x T covariate matrices, or an N x T x K
#' array), the low-rank term is split additively as \eqn{L_{js} = X_{js}'\phi +
#' R_{js}} (Section 6.2): the covariate-linear part is unpenalised, estimated by
#' weighted least squares together with the fixed effects, and the nuclear norm
#' is applied to the residual \eqn{R}. Covariates collinear with the fixed
#' effects or with earlier covariates get a coefficient of 0.
#'
#' A unit (period) without any cell in the loss has no fixed effect of its own;
#' it is placed at the simple mean of its outcomes.
#'
#' @param Y N x T outcome matrix (may contain `NA`).
#' @param mask N x T 0/1 matrix; 1 = cell is used in the loss.
#' @param w N x T non-negative observation weights (only used where `mask == 1`).
#' @param lambda Nuclear-norm penalty (use `Inf` for no low-rank term).
#' @param lambda_add Non-negative stabilising floor *added* to a finite
#'   `lambda` (`lambda = Inf` is unaffected). At `lambda = 0` the proximal step
#'   is the identity, the completion of the excluded (treated / held-out) cells
#'   is no longer pinned down by the program, and the iteration converges
#'   slowly; a small strictly positive floor keeps that limit well posed.
#'   Callers are expected to pass a *resolved* numeric value (see
#'   `trop_control(nn_floor=)` and `.trop_resolve_nn_floor()`); the default `0`
#'   leaves `lambda` exactly as supplied.
#' @param max_iter Maximum number of iterations.
#' @param tol Reference convergence tolerance: the change in the fitted matrix
#'   (and in `L`) between iterations, relative to the size of the fitted matrix
#'   around its mean. Because small penalties converge slowly, the tolerance
#'   actually applied is tightened as the regularisation weakens:
#'   `tol * min(1, max(lambda / (2 * max(w) * s1), 1e-3))`, where `s1` is the
#'   operator norm of the two-way-demeaned outcome. This keeps the achieved
#'   accuracy roughly constant across `lambda`.
#' @param state_init Optional warm start: a list whose element `L` is the
#'   low-rank part of a previous `.mcnnm_fit()` on a same-dimension problem (see
#'   `.solver_state()`; everything else follows from `L`). The program is
#'   convex, so a warm start changes only the iteration count, never the
#'   solution.
#' @param svd_method How singular values are thresholded; see `.svt()`.
#' @param X Optional covariates: `NULL`, a single N x T matrix, an N x T x K
#'   array, or a list of N x T matrices. Each must be fully observed.
#' @return A list with the fitted matrix `M`, low-rank part `L` (the residual
#'   `R` when covariates are present), fixed effects `alpha`/`beta`/`grand`,
#'   covariate coefficients `phi` (length-K, empty if no covariates), estimated
#'   `rank`, iterations `iter`, whether the tolerance was reached (`converged`),
#'   the nominal `lambda`, and the applied floor `lambda_add` (the solve used
#'   `lambda + lambda_add`).
#' @keywords internal
#' @noRd
.mcnnm_fit <- function(Y, mask, w, lambda, lambda_add = 0,
                       max_iter = 2000L, tol = 1e-6, state_init = NULL,
                       svd_method = c("truncated", "full"), X = NULL) {
  svd_method <- match.arg(svd_method)
  # The floor is additive on the penalty itself; Inf + lambda_add = Inf, so the
  # TWFE/DID special case is untouched.
  if (!(is.numeric(lambda_add) && length(lambda_add) == 1L &&
        is.finite(lambda_add) && lambda_add >= 0)) lambda_add <- 0
  N <- nrow(Y); Tt <- ncol(Y)
  # Non-finite outcome cells (NA holes of an unbalanced panel) carry no
  # information: weight zero. The zero they are filled with never enters a fit.
  obs <- is.finite(Y)
  ww <- mask * w
  ww[!obs] <- 0
  Yf <- Y
  Yf[!obs] <- 0
  Xlist <- .as_cov_list(X, N, Tt)
  K <- length(Xlist)
  L0 <- state_init$L
  fit <- .Call(cf_solve,
               matrix(as.double(Yf), N, Tt), matrix(as.double(ww), N, Tt),
               as.double(lambda + lambda_add),
               if (K) as.double(unlist(Xlist, use.names = FALSE)) else NULL, K,
               if (is.null(L0)) NULL else matrix(as.double(L0), N, Tt),
               as.integer(max_iter), as.double(tol),
               identical(svd_method, "full"))
  ma <- mean(fit$a); mb <- mean(fit$b)
  list(M = fit$M, L = fit$L, alpha = fit$a - ma, beta = fit$b - mb,
       grand = ma + mb, phi = fit$phi, rank = fit$rank, iter = fit$iter,
       converged = fit$converged, lambda = lambda, lambda_add = lambda_add)
}
