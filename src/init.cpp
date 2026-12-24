#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern "C" {

SEXP cf_svt(SEXP, SEXP, SEXP);
SEXP cf_solve(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
  {"cf_svt",   (DL_FUNC) &cf_svt,   3},
  {"cf_solve", (DL_FUNC) &cf_solve, 9},
  {NULL, NULL, 0}
};

void attribute_visible R_init_cfcompare(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}

}
