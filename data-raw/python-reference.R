# Panels and penalties for the fixed values in
# tests/testthat/test-official-python.R. Run from the package root, then run
# data-raw/python-reference.py, which prints the values to paste.
library(cfcompare)
out <- file.path(tempdir(), "trop-reference")
dir.create(out, showWarnings = FALSE)
for (s in 1:2) {
  df <- if (s == 1) sim_panel(N = 20, T = 15, n_treated = 3, t0 = 12, att = 1, seed = 101)
        else sim_panel(N = 12, T = 24, n_treated = 2, t0 = 19, att = 1, seed = 102)
  pm <- panel_matrices(df, "y", "w", "id", "t")
  utils::write.table(format(pm$Y, digits = 17), file.path(out, paste0("Y", s, ".csv")),
                     sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
  utils::write.table(pm$W, file.path(out, paste0("W", s, ".csv")),
                     sep = ",", row.names = FALSE, col.names = FALSE)
}
cat(out, "\n")
