#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP fs_lasso(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP fs_info(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP fs_node(SEXP, SEXP, SEXP, SEXP);
extern SEXP fs_num(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef entries[] = {
  {"fs_lasso", (DL_FUNC) &fs_lasso, 7},
  {"fs_info",  (DL_FUNC) &fs_info,  5},
  {"fs_node",  (DL_FUNC) &fs_node,  4},
  {"fs_num",   (DL_FUNC) &fs_num,   6},
  {NULL, NULL, 0}
};

void R_init_hdPHtest(DllInfo *dll) {
  R_registerRoutines(dll, NULL, entries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
