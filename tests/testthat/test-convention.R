# trop(convention = ): one argument for the paper's / Python's / Stata's choices.

.conv_df <- function() sim_panel(N = 16, T = 12, n_treated = 3, t0 = 9, att = 2,
                                 seed = 21)
.lam <- list(time = 0.3, unit = 0.4, nn = 1)

test_that("the default changes nothing", {
  df <- .conv_df()
  a <- trop(df, "y", "w", "id", "t", lambda = .lam, se = "none")
  b <- trop(df, "y", "w", "id", "t", lambda = .lam, se = "none",
            convention = "cfcompare")
  expect_identical(a[setdiff(names(a), "call")], b[setdiff(names(b), "call")])
  expect_identical(a$convention, "cfcompare")
  expect_false(any(grepl("convention", capture.output(print(a)))))
  expect_error(trop(df, "y", "w", "id", "t", convention = "julia"), "arg")
})

test_that("each convention equals the settings it stands for", {
  df <- .conv_df()
  go <- function(...) trop(df, "y", "w", "id", "t", lambda = .lam, se = "none", ...)
  expect_equal(go(convention = "paper")$estimate,
               go(anchor = "per_cell", control = trop_control(nn_floor = 0))$estimate)
  expect_equal(go(convention = "python")$estimate,
               go(anchor = "pooled",
                  control = trop_control(nn_floor = 0, time_center = "python"))$estimate)
  expect_equal(go(convention = "stata")$estimate,
               go(anchor = "pooled", standardize = TRUE,
                  control = trop_control(nn_floor = 0, no_overlap = "zero"))$estimate)
  est <- vapply(c("paper", "python", "stata"),
                function(k) go(convention = k)$estimate, numeric(1))
  expect_length(unique(round(est, 6)), 3L)
  # at fixed penalties and with few treated cells, the package default is the
  # paper's estimator
  expect_equal(go()$estimate, est[["paper"]])
})

test_that("cross-validation follows the convention", {
  ap <- function(k, ..., given = character(0), anchor = "auto")
    cfcompare:::.apply_convention(k, given, anchor, FALSE, NULL, trop_control(...))
  expect_equal(ap("paper")$control[c("cv_method", "n_cv_cells")],
               list(cv_method = "loocv", n_cv_cells = Inf))
  for (k in c("python", "stata")) {
    ct <- ap(k)$control
    expect_equal(ct$cv_method, "placebo")
    expect_equal(ct$n_placebo, 200L)
    expect_equal(ct$cv_cycles, 50L)
  }
  expect_equal(ap("python")$control$boot_resample, "controls")
  expect_equal(ap("stata")$control$boot_resample, "stratified")
  expect_null(ap("python")$grids)
  expect_true(Inf %in% ap("stata")$grids$nn)
  # Stata's group(cell)
  g <- ap("stata", given = "anchor", anchor = "per_cell")
  expect_equal(g$control$cv_method, "loocv")
  expect_equal(g$control$n_cv_cells, Inf)
  expect_equal(g$anchor, "per_cell")
  expect_length(g$overrides, 0L)
})

test_that("what the user sets wins, and is reported", {
  df <- .conv_df()
  f <- trop(df, "y", "w", "id", "t", lambda = .lam, se = "none",
            convention = "stata", standardize = FALSE,
            control = trop_control(nn_floor = "auto", cv_method = "loocv"))
  # both control values equal the package defaults, yet were given on purpose
  expect_setequal(f$convention_overrides, c("standardize", "nn_floor", "cv_method"))
  expect_equal(f$scaling$scale, 1)
  expect_gt(f$lambda$nn_floor, 0)
  expect_output(print(f), "convention: stata \\(except as set by you: ")
  # settings the convention agrees with, or has no view on, are not overrides
  h <- trop(df, "y", "w", "id", "t", lambda = .lam, se = "none",
            convention = "python", anchor = "pooled",
            control = trop_control(time_center = "python", seed = 1, n_boot = 10L))
  expect_length(h$convention_overrides, 0L)
  expect_output(print(h), "convention: python\n")
  # a control list edited by hand
  ctrl <- trop_control(); ctrl$time_center <- "python"
  s <- trop(df, "y", "w", "id", "t", lambda = .lam, se = "none",
            convention = "stata", control = ctrl)
  expect_equal(s$lambda$time_center, "python")
  expect_equal(s$convention_overrides, "time_center")
})

test_that("conventions run end to end with cross-validation and inference", {
  skip_on_cran()
  df <- .conv_df()
  for (k in c("paper", "python", "stata")) {
    f <- trop(df, "y", "w", "id", "t", se = "bootstrap", convention = k,
              control = trop_control(n_cv_cells = 5L, n_placebo = 5L,
                                     n_boot = 10L, seed = 1L))
    expect_true(is.finite(f$estimate) && is.finite(f$std.error))
    expect_equal(f$boot_resample, if (k == "python") "controls" else "stratified")
    expect_true(is.finite(f$lambda$Q))
    if (k == "stata")
      expect_true(f$lambda$unit %in% c(0, .1, .2, .3, .5, .8, 1.2, 1.6, 2))
  }
})

test_that("designs and covariates outside the official packages are flagged", {
  df <- .conv_df()
  st <- df; st$w[st$id == st$id[st$w == 1][1] & st$t == 9] <- 0
  expect_warning(trop(st, "y", "w", "id", "t", lambda = .lam, se = "none",
                      convention = "python"), "one block")
  expect_warning(trop(st, "y", "w", "id", "t", lambda = .lam, se = "none",
                      convention = "stata"), NA)
  df$x <- seq_len(nrow(df)) %% 7
  expect_message(trop(df, "y", "w", "id", "t", covariates = "x", lambda = .lam,
                      se = "none", convention = "stata"), "no covariates")
})

test_that("no_overlap decides the weight of units with nothing to compare", {
  set.seed(6)
  N <- 10; Tt <- 12
  Y <- outer(rnorm(N), rep(1, Tt)) + outer(rep(1, N), rnorm(Tt)) +
    matrix(rnorm(N * Tt, sd = 0.3), N, Tt)
  W <- matrix(0, N, Tt)
  W[1, 5:12] <- 1        # target spell: compared over periods 1-4 ...
  W[2, 1:4] <- 1         # ... in all of which unit 2 is treated
  d1 <- cfcompare:::.unit_distance_to_avg(Y, W, 1L, 5:12)
  d2 <- cfcompare:::.unit_distance_to_avg(Y, W, 1L, 5:12, no_overlap = "zero")
  expect_true(is.na(d1[2]) && is.infinite(d2[2]))
  expect_equal(d1[-2], d2[-2])
  wm <- function(d, unit) cfcompare:::.trop_weight_matrix(
    d, 8.5, Tt, list(unit = unit, time = 0.1))
  expect_equal(wm(d2, 0.5)[2, ], rep(0, Tt))
  expect_equal(wm(d1, 0.5)[2, ], apply(wm(d1, 0.5)[-2, ], 2, min))
  expect_equal(wm(d2, 0)[2, ], wm(d1, 0)[2, ])          # unit weights off
  # nobody has a usable period: equal weights either way
  W0 <- W; W0[1, 1:4] <- 1
  expect_true(all(is.na(cfcompare:::.unit_distance_to_avg(
    Y, W0, 1L, 1:12, no_overlap = "zero"))))
  # the setting travels with the fit
  df <- data.frame(id = c(row(Y)), t = c(col(Y)), y = c(Y), w = c(W))
  f <- trop(df, "y", "w", "id", "t", anchor = "pooled", se = "none",
            lambda = list(time = 0.1, unit = 1, nn = 1),
            control = trop_control(no_overlap = "zero"))
  g <- trop(df, "y", "w", "id", "t", anchor = "pooled", se = "none",
            lambda = list(time = 0.1, unit = 1, nn = 1))
  expect_equal(f$lambda$no_overlap, "zero")
  expect_gt(abs(f$estimate - g$estimate), 1e-6)
  M <- counterfactual_matrix(f)
  expect_equal(mean((Y - M)[W == 1]), f$estimate, tolerance = 1e-6)
})
