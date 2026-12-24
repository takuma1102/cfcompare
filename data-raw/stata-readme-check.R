# Reproduces the results printed in the README of the official Stata command
# (justinwaddy/TROP, v0.2.9) with trop(convention = "stata"), at the penalties
# shown there. Not part of the package tests: it downloads the example data.
library(cfcompare)
d <- utils::read.csv(paste0("https://raw.githubusercontent.com/justinwaddy/TROP/",
                            "main/trop_panel_penn.csv"))
d$w_single <- as.numeric(d$unit >= 111 & d$time == 40)
d$w_block  <- as.numeric(d$unit >= 97 & d$time >= 31)
d$w_stag   <- as.numeric((d$unit %in% 97:101 & d$time >= 21) |
                           (d$unit %in% 102:106 & d$time >= 31) |
                           (d$unit %in% 107:111 & d$time >= 41))
run <- function(w, unit, time, nn, ...)
  trop(d, "y", w, "unit", "time", lambda = list(unit = unit, time = time, nn = nn),
       convention = "stata", ...)
est <- function(...) run(..., se = "none")$estimate
jk <- run("w", 0, 1, 0.1, se = "jackknife")
stag <- run("w_stag", 1.2, 1, 0.5, se = "none")
res <- data.frame(
  example = c("single, fixed", "single, resample CV", "single, adaptive CV",
              "single, group(cell)", "single, group(cell) adaptive",
              "block, resample CV", "block, group(cell)", "own w: ATT",
              "own w: jackknife SE", "staggered: ATT",
              paste("staggered: cohort", stag$tau_groups$start)),
  stata = c(0.02629, 0.02356, 0.02242, 0.02725, 0.04648, 0.00923, -0.00719,
            0.02050, 0.02245, 0.01913, -0.01845019, 0.12427219, -0.08588071),
  cfcompare = c(est("w_single", 0.3, 0.325, 0.1),
                est("w_single", 0.8, 2, 0.05),
                est("w_single", 2.116667, 4.361111, 0.0009028),
                est("w_single", 0.2, 0.2, 0.25, anchor = "per_cell"),
                est("w_single", 0, 0, 0.005, anchor = "per_cell"),
                est("w_block", 0.8, 1, 0.1),
                est("w_block", 0.3, 0.2, 0.25, anchor = "per_cell"),
                jk$estimate, jk$std.error, stag$estimate,
                stag$tau_groups$estimate))
res$difference <- res$cfcompare - res$stata
print(res, digits = 4)
stopifnot(max(abs(res$difference)) < 3e-4)
