# The official Python package (`trop` v0.1.11, TROP_TWFE_average) as an outside
# reference. The values below were computed by that package on sim_panel() data
# with its solver tolerance tightened; data-raw/python-reference.{R,py} is the
# recipe. They are good to about 1e-8, or 6e-6 at lambda_time = 2 with
# lambda_nn = Inf, where the reference's own solver is the limit. They cover strong time decay (lambda_time >= 1), where versions up to
# 0.2.1 stopped at the iteration limit well short of the solution.

.python_ref <- matrix(c(
# panel, lambda_unit, lambda_time, lambda_nn, tau
1, 0.0, 0.0, 0.5, 0.91316521,
1, 0.0, 0.0, 3.0, 0.95725668,
1, 0.0, 0.0, Inf, 0.76778344,
1, 0.0, 0.2, 0.5, 0.88323501,
1, 0.0, 0.2, 3.0, 0.67520792,
1, 0.0, 0.2, Inf, 0.51527982,
1, 0.0, 1.0, 0.5, 0.14855696,
1, 0.0, 1.0, 3.0, 0.13333595,
1, 0.0, 1.0, Inf, 0.13333595,
1, 0.0, 2.0, 0.5, 0.08857093,
1, 0.0, 2.0, 3.0, 0.08857078,
1, 0.0, 2.0, Inf, 0.08857098,
1, 0.5, 0.0, 0.5, 0.92908643,
1, 0.5, 0.0, 3.0, 0.93216447,
1, 0.5, 0.0, Inf, 0.82207992,
1, 0.5, 0.2, 0.5, 0.85080685,
1, 0.5, 0.2, 3.0, 0.68241579,
1, 0.5, 0.2, Inf, 0.60251132,
1, 0.5, 1.0, 0.5, 0.26594923,
1, 0.5, 1.0, 3.0, 0.29281882,
1, 0.5, 1.0, Inf, 0.29281882,
1, 0.5, 2.0, 0.5, 0.27161844,
1, 0.5, 2.0, 3.0, 0.27183777,
1, 0.5, 2.0, Inf, 0.27183799,
2, 0.0, 0.0, 0.5, 1.25391742,
2, 0.0, 0.0, 3.0, 1.20321893,
2, 0.0, 0.0, Inf, 1.11604148,
2, 0.0, 0.2, 0.5, 1.18203622,
2, 0.0, 0.2, 3.0, 1.13028903,
2, 0.0, 0.2, Inf, 1.09009361,
2, 0.0, 1.0, 0.5, 1.20773806,
2, 0.0, 1.0, 3.0, 1.20764202,
2, 0.0, 1.0, Inf, 1.20764195,
2, 0.0, 2.0, 0.5, 1.16297568,
2, 0.0, 2.0, 3.0, 1.16297566,
2, 0.0, 2.0, Inf, 1.16298090,
2, 0.5, 0.0, 0.5, 1.25391742,
2, 0.5, 0.0, 3.0, 1.12859620,
2, 0.5, 0.0, Inf, 0.97787597,
2, 0.5, 0.2, 0.5, 1.22123134,
2, 0.5, 0.2, 3.0, 1.01306338,
2, 0.5, 0.2, Inf, 1.00602065,
2, 0.5, 1.0, 0.5, 1.16215242,
2, 0.5, 1.0, 3.0, 1.16103031,
2, 0.5, 1.0, Inf, 1.16103016,
2, 0.5, 2.0, 0.5, 1.12691643,
2, 0.5, 2.0, 3.0, 1.12691591,
2, 0.5, 2.0, Inf, 1.12692184
), ncol = 5, byrow = TRUE,
dimnames = list(NULL, c("panel", "unit", "time", "nn", "tau")))

.python_panels <- function() list(
  sim_panel(N = 20, T = 15, n_treated = 3, t0 = 12, att = 1, seed = 101),
  sim_panel(N = 12, T = 24, n_treated = 2, t0 = 19, att = 1, seed = 102))

test_that("trop_matrix() reproduces the official Python package", {
  pms <- lapply(.python_panels(), panel_matrices, "y", "w", "id", "t")
  got <- apply(.python_ref, 1, function(r) {
    pm <- pms[[r[["panel"]]]]
    trop_matrix(pm$Y, pm$W, lambda_unit = r[["unit"]],
                lambda_time = r[["time"]], lambda_nn = r[["nn"]])
  })
  expect_lt(max(abs(got - .python_ref[, "tau"])), 1e-5)
})

test_that("trop(convention = \"python\") reproduces it without further settings", {
  dfs <- .python_panels()
  ref <- .python_ref[.python_ref[, "unit"] == 0.5, ]
  got <- apply(ref, 1, function(r)
    trop(dfs[[r[["panel"]]]], "y", "w", "id", "t", se = "none",
         lambda = as.list(r[c("unit", "time", "nn")]),
         convention = "python")$estimate)
  expect_lt(max(abs(got - ref[, "tau"])), 1e-5)
})
