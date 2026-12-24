# The compiled solver checked against conditions that hold at the solution of
# eq. (2) whatever algorithm found it, and against lm() where there is no
# low-rank term.

.solver_case <- function(N, Tt, time, unit = 0.5, K = 0L, holes = 0L, seed = 1) {
  set.seed(seed)
  Y <- 5 + outer(rnorm(N), rep(1, Tt)) + outer(rep(1, N), rnorm(Tt)) +
    matrix(rnorm(2 * N), N) %*% matrix(rnorm(2 * Tt), 2) +
    matrix(rnorm(N * Tt, sd = 0.3), N, Tt)
  X <- if (K) lapply(seq_len(K), function(k) matrix(rnorm(N * Tt), N, Tt))
  for (k in seq_len(K)) Y <- Y + k * X[[k]]
  W <- matrix(0, N, Tt); W[1:2, (Tt - 2):Tt] <- 1
  if (holes) Y[sample(which(W == 0), holes)] <- NA
  du <- cfcompare:::.unit_distance_to_avg(Y, W, 1:2, (Tt - 2):Tt)
  w <- cfcompare:::.trop_weight_matrix(du, Tt - 1, Tt,
                                       list(unit = unit, time = time))
  Yf <- Y; Yf[is.na(Y)] <- 0
  list(Y = Y, W = W, X = X, w = w, mask = (W == 0) * 1,
       s1 = max(svd(cfcompare:::.double_demean(Yf))$d))
}

test_that("finite-penalty solutions satisfy the optimality conditions", {
  cases <- list(c(20, 12, 0, 0, 0), c(20, 12, 0.3, 0, 0), c(12, 20, 0.3, 0, 0),
                c(20, 12, 2, 0, 0), c(20, 12, 0.3, 2, 0), c(12, 20, 0, 1, 0),
                c(20, 12, 0.3, 0, 6))
  for (cs in cases) for (mult in c(0.02, 0.2)) {
    p <- .solver_case(cs[1], cs[2], cs[3], K = cs[4], holes = cs[5])
    lam <- mult * p$s1 * max(p$w * p$mask)
    f <- cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, lam, X = p$X, tol = 1e-9,
                                max_iter = 50000L)
    expect_true(f$converged)
    R <- p$Y - f$M; R[is.na(R)] <- 0
    G <- p$mask * p$w * R
    # fixed effects and covariates: weighted residuals orthogonal to them
    expect_lt(max(abs(rowSums(G)), abs(colSums(G))), 1e-8)
    for (x in p$X) expect_lt(abs(sum(G * x)), 1e-8)
    # nuclear norm: ||G||_op <= lambda / 2, attained on the range of L
    expect_lt(svd(G)$d[1], lam / 2 * (1 + 1e-6))
    nuc <- sum(svd(f$L)$d)
    expect_lt(abs(sum(G * f$L) - lam / 2 * nuc), 1e-6 * (1 + lam * nuc))
  }
})

test_that("lambda_nn = Inf is exactly weighted least squares", {
  skip_on_cran()
  for (time in c(0, 0.3, 1, 3)) for (K in c(0L, 2L)) {
    p <- .solver_case(10, 14, time, K = K, holes = 3L, seed = 4)
    f <- cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, Inf, X = p$X)
    d <- data.frame(y = c(p$Y), i = factor(c(row(p$Y))), t = factor(c(col(p$Y))),
                    w = c(p$w * p$mask))
    for (k in seq_len(K)) d[[paste0("x", k)]] <- c(p$X[[k]])
    ok <- d$w > 0 & is.finite(d$y)
    # the weights span 16 orders of magnitude at time = 3; lm() copes when the
    # reference period is one with a large weight and its tolerance is small
    d$t <- stats::relevel(d$t, ref = "14")
    fit <- stats::lm(y ~ . - w, data = d[ok, ], weights = d$w[ok], tol = 1e-14)
    M <- matrix(stats::predict(fit, d), 10, 14)
    expect_equal(f$M, M, tolerance = 1e-6, ignore_attr = TRUE)
    if (K) expect_equal(f$phi, unname(stats::coef(fit)[c("x1", "x2")]),
                        tolerance = 1e-6)
  }
})

test_that("default settings are accurate under strong time decay", {
  # regression test: the solver of 0.2.1 hit its iteration limit here and
  # returned ATTs off by several tenths
  for (time in c(1, 2, 4)) for (nn in c(1, Inf)) {
    p <- .solver_case(15, 30, time, seed = 7)
    att <- function(...) mean((p$Y - cfcompare:::.mcnnm_fit(
      p$Y, p$mask, p$w, nn, ...)$M)[p$W == 1])
    expect_equal(att(), att(tol = 1e-11, max_iter = 1e5L), tolerance = 1e-6)
  }
})

test_that("the two SVT routes agree with R's svd()", {
  set.seed(3)
  for (dm in list(c(8, 5), c(5, 8), c(30, 30))) {
    X <- matrix(rnorm(prod(dm)), dm[1], dm[2])
    s <- svd(X)
    for (tau in c(0.5, 0.9 * s$d[1], 2 * s$d[1])) {
      d <- pmax(s$d - tau, 0)
      ref <- s$u %*% (d * t(s$v))
      a <- cfcompare:::.svt(X, tau); b <- cfcompare:::.svt(X, tau, "full")
      expect_equal(a$L, ref, tolerance = 1e-10)
      expect_equal(b$L, ref, tolerance = 1e-10)
      expect_equal(c(a$rank, b$rank), rep(sum(d > 0), 2))
    }
  }
  p <- .solver_case(20, 12, 0.3)
  expect_equal(cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, 1)$M,
               cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, 1, svd_method = "full")$M,
               tolerance = 1e-8)
})

test_that("degenerate inputs are handled", {
  p <- .solver_case(12, 10, 0.2, K = 1L)
  # a covariate that only varies by unit, and a duplicate: dropped, not NaN
  X <- list(p$X[[1]], matrix(seq_len(12), 12, 10), 2 * p$X[[1]])
  f <- cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, 2, X = X)
  expect_equal(f$phi[2:3], c(0, 0))
  expect_equal(f$M, cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, 2, X = p$X)$M,
               tolerance = 1e-6)
  # a unit and a period with no cell in the loss
  mask <- p$mask; mask[3, ] <- 0; mask[, 10] <- 0
  for (nn in c(1, Inf)) {
    g <- cfcompare:::.mcnnm_fit(p$Y, mask, p$w, nn)
    expect_true(all(is.finite(g$M)))
    expect_equal(mean(g$M[3, ]), mean(p$Y[3, ]), tolerance = 1e-8)
    expect_equal(mean(g$M[, 10]), mean(p$Y[, 10]), tolerance = 1e-8)
  }
  # nothing in the loss at all, and an iteration limit that is reached
  expect_true(all(is.finite(cfcompare:::.mcnnm_fit(p$Y, 0 * mask, p$w, 1)$M)))
  expect_false(cfcompare:::.mcnnm_fit(p$Y, p$mask, p$w, 0.01, max_iter = 3L)$converged)
})

test_that("extreme weights keep full accuracy (closed form)", {
  # One treated unit, treated to the end of the panel, lambda_nn = Inf: TROP is
  # a difference in differences with unit weights omega and time weights theta.
  # With a long treated spell and fast decay the treated unit is only observed
  # where the weights are tiny (here down to 1e-90), which must not matter.
  set.seed(8)
  N <- 12; Tt <- 60; post <- 21:60
  Y <- 10 + outer(rnorm(N), rep(1, Tt)) + outer(rep(1, N), cumsum(rnorm(Tt))) +
    matrix(rnorm(N * Tt, sd = 0.4), N, Tt)
  W <- matrix(0, N, Tt); W[1, post] <- 1
  df <- data.frame(id = c(row(Y)), t = c(col(Y)), y = c(Y), w = c(W))
  pre <- setdiff(seq_len(Tt), post)
  du <- sqrt(rowMeans(sweep(Y[-1, pre], 2, Y[1, pre])^2))
  for (time in c(0.2, 1, 5)) for (unit in c(0, 0.8)) {
    om <- exp(-unit * du); om <- om / sum(om)
    th <- exp(time * (pre - max(pre))); th <- th / sum(th)
    ref <- mean(Y[1, post]) - sum(th * Y[1, pre]) -
      sum(om * (rowMeans(Y[-1, post]) - drop(Y[-1, pre] %*% th)))
    for (anchor in c("per_cell", "pooled")) for (std in c(FALSE, TRUE)) {
      lam <- list(time = time, unit = unit * (if (std) stats::sd(Y) else 1), nn = Inf)
      f <- trop(df, "y", "w", "id", "t", lambda = lam, anchor = anchor,
                standardize = std, se = "none")
      expect_equal(f$estimate, ref, tolerance = 1e-10)
    }
  }
})
