/* Compiled steps of the decorrelated score procedure: proximal Newton steps on a working set (lasso and
   refit) and coordinate descent (nodewise problems).  Subjects are sorted by time.  Event k (k = 0..D-1)
   has the risk set {rk[k],...,n-1}, the failing subject ev[k], and the time function g[k].
   theta = (beta, gamma); linear predictor of subject i at event k: a_i + g_k b_i with a = X beta, b = X gamma. */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif
#include <math.h>
#include <string.h>
#include <stdlib.h>
typedef struct { int n, p, D; const double *X, *g; const int *rk, *ev; } Surv;
typedef struct { double *a, *b, *c0, *c1, *W, *u, *v; } Buf;                       /* W: n x D risk-set probabilities */
static const int I1 = 1; static const double one = 1, zero = 0;
static Buf newbuf(const Surv *s) { Buf q; int n = s->n; q.a = malloc(8 * n); q.b = malloc(8 * n); q.c0 = malloc(8 * n); q.c1 = malloc(8 * n); q.u = malloc(8 * n); q.v = malloc(8 * n); q.W = malloc((size_t)8 * n * s->D); return q; }
static void freebuf(Buf *q) { free(q->a); free(q->b); free(q->c0); free(q->c1); free(q->u); free(q->v); free(q->W); }
static void linpred(const Surv *s, const double *th, double *a, double *b) {
  int n = s->n, p = s->p; memset(a, 0, 8 * n); memset(b, 0, 8 * n);
  for (int j = 0; j < p; j++) { if (th[j] != 0) F77_CALL(daxpy)(&n, th + j, s->X + (size_t)j * n, &I1, a, &I1); if (th[p + j] != 0) F77_CALL(daxpy)(&n, th + p + j, s->X + (size_t)j * n, &I1, b, &I1); } }
/* log partial likelihood; with full = 1 also c0, c1 (sums of the probabilities and of g times them) and W */
static double evalab(const Surv *s, Buf *q, int full) {
  int n = s->n, D = s->D; double ll = 0; const double *restrict a = q->a, *restrict b = q->b; double *restrict t = q->u; if (full) { memset(q->c0, 0, 8 * n); memset(q->c1, 0, 8 * n); }
  for (int k = 0; k < D; k++) { double gk = s->g[k], mx = -1e300, S = 0; int r = s->rk[k]; double *restrict w = full ? q->W + (size_t)k * n : t;
    for (int i = r; i < n; i++) { double e = a[i] + gk * b[i]; w[i] = e; mx = e > mx ? e : mx; }
    double ee = w[s->ev[k]]; for (int i = r; i < n; i++) { w[i] = exp(w[i] - mx); S += w[i]; }
    ll += ee - mx - log(S); if (full) { double iS = 1 / S; double *restrict c0 = q->c0, *restrict c1 = q->c1; memset(w, 0, 8 * r); for (int i = r; i < n; i++) { w[i] *= iS; c0[i] += w[i]; c1[i] += gk * w[i]; } } }
  return ll; }
static void score(const Surv *s, Buf *q, double *U) {                                   /* U = score / n (length 2p), after evalab(full = 1) */
  int n = s->n, p = s->p; double in = 1.0 / n; for (int i = 0; i < n; i++) { q->u[i] = -q->c0[i]; q->v[i] = -q->c1[i]; } for (int k = 0; k < s->D; k++) { q->u[s->ev[k]] += 1; q->v[s->ev[k]] += s->g[k]; }
  F77_CALL(dgemv)("T", &n, &p, &in, s->X, &n, q->u, &I1, &zero, U, &I1 FCONE); F77_CALL(dgemv)("T", &n, &p, &in, s->X, &n, q->v, &I1, &zero, U + p, &I1 FCONE); }
/* information matrix / n for the covariates cv[0..m-1]: H (2m x 2m), blocks (beta, gamma); xbar (D x m) returned in M (may be NULL) */
static void info(const Surv *s, Buf *q, const int *cv, int m, double *H, double *Mout) {
  int n = s->n, D = s->D, M2 = 2 * m; double *Xu = malloc((size_t)8 * n * m), *Y = malloc((size_t)8 * n * m), *Mb = Mout ? Mout : malloc((size_t)8 * D * m), *Mg = malloc((size_t)8 * D * m), *B = malloc((size_t)8 * m * m), *c2 = calloc(n, 8), in = 1.0 / n;
  for (int j = 0; j < m; j++) memcpy(Xu + (size_t)j * n, s->X + (size_t)cv[j] * n, 8 * n);
  for (int k = 0; k < D; k++) { double g2 = s->g[k] * s->g[k]; const double *w = q->W + (size_t)k * n; for (int i = s->rk[k]; i < n; i++) c2[i] += g2 * w[i]; }
  F77_CALL(dgemm)("T", "N", &D, &m, &n, &one, q->W, &n, Xu, &n, &zero, Mb, &D FCONE FCONE);
  for (int b = 0; b < 3; b++) { const double *c = b == 0 ? q->c0 : b == 1 ? q->c1 : c2;
    for (int j = 0; j < m; j++) { double *y = Y + (size_t)j * n; const double *x = Xu + (size_t)j * n; for (int i = 0; i < n; i++) y[i] = c[i] * x[i]; double *z = Mg + (size_t)j * D; const double *mb = Mb + (size_t)j * D; for (int k = 0; k < D; k++) z[k] = mb[k] * (b == 0 ? 1 : b == 1 ? s->g[k] : s->g[k] * s->g[k]); }
    F77_CALL(dgemm)("T", "N", &m, &m, &n, &in, Xu, &n, Y, &n, &zero, B, &m FCONE FCONE); double minv = -in; F77_CALL(dgemm)("T", "N", &m, &m, &D, &minv, Mb, &D, Mg, &D, &one, B, &m FCONE FCONE);
    for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) { double v = 0.5 * (B[i + (size_t)j * m] + B[j + (size_t)i * m]); if (b == 0) H[i + (size_t)j * M2] = v; else if (b == 1) { H[i + (size_t)(m + j) * M2] = v; H[m + j + (size_t)i * M2] = v; } else H[m + i + (size_t)(m + j) * M2] = v; } }
  free(Xu); free(Y); if (!Mout) free(Mb); free(Mg); free(B); free(c2); }
/* minimizes -loglik/n + sum_j pen_j |theta_j| (pen_j < 0: coordinate fixed at its starting value 0) by proximal Newton on a working set; U: score / n at the solution */
static int lasso(const Surv *s, Buf *q, const double *pen, double *th, double *U, double tol, double *llout) {
  int p = s->p, d = 2 * p, n = s->n, its = 0; double *tn = malloc(8 * d), *H = NULL, *r = NULL; int *cv = malloc(4 * p), *A = malloc(4 * d), *pos = malloc(4 * d); char *inA = calloc(d, 1);
  linpred(s, th, q->a, q->b); double ll = evalab(s, q, 1); score(s, q, U); double obj = -ll / n; for (int j = 0; j < d; j++) { if (th[j] != 0) obj += (pen[j] > 0 ? pen[j] : 0) * fabs(th[j]); inA[j] = pen[j] >= 0 && (th[j] != 0 || pen[j] == 0); }
  for (int outer = 0; outer < 60; outer++) {
    int viol = 0; for (int j = 0; j < d; j++) if (!inA[j] && pen[j] >= 0 && fabs(U[j]) > pen[j] * (1 + 1e-7) + 1e-10) { inA[j] = 1; viol++; } if (outer && !viol) break;
    int m = 0, na = 0; for (int j = 0; j < p; j++) if (inA[j] || inA[p + j]) cv[m++] = j; if (!m) break; int M2 = 2 * m; free(H); free(r); H = malloc((size_t)8 * M2 * M2); r = malloc(8 * M2);
    for (int j = 0; j < m; j++) { if (inA[cv[j]]) { A[na] = cv[j]; pos[na++] = j; } if (inA[p + cv[j]]) { A[na] = p + cv[j]; pos[na++] = m + j; } }
    for (int it = 0; it < 60; it++) { its++; info(s, q, cv, m, H, NULL); for (int j = 0; j < m; j++) { r[j] = U[cv[j]]; r[m + j] = U[p + cv[j]]; } memcpy(tn, th, 8 * d);
      for (int sw = 0; sw < 5000; sw++) { double mxd = 0; for (int l = 0; l < na; l++) { int j = A[l], c = pos[l]; double h = H[c + (size_t)c * M2] + 1e-10, u = r[c] + h * tn[j], x = u > pen[j] ? (u - pen[j]) / h : u < -pen[j] ? (u + pen[j]) / h : 0, dx = x - tn[j]; if (dx != 0) { double md = -dx; F77_CALL(daxpy)(&M2, &md, H + (size_t)c * M2, &I1, r, &I1); tn[j] = x; if (fabs(dx) > mxd) mxd = fabs(dx); } } if (mxd < 0.02 * tol) break; }
      double mx = 0, st = 1; for (int l = 0; l < na; l++) { double z = fabs(tn[A[l]] - th[A[l]]); if (z > mx) mx = z; } if (mx < tol) break;
      for (int h = 0; h < 40; h++) { double pe = 0; double *tt = r; (void)tt; for (int l = 0; l < na; l++) { int j = A[l]; double x = st == 1 ? tn[j] : th[j] + st * (tn[j] - th[j]); pe += pen[j] * fabs(x); }
        double *sv = malloc(8 * d); memcpy(sv, th, 8 * d); for (int l = 0; l < na; l++) { int j = A[l]; sv[j] = st == 1 ? tn[j] : th[j] + st * (tn[j] - th[j]); } linpred(s, sv, q->a, q->b); double l1 = evalab(s, q, 0), o1 = -l1 / n + pe;
        if (o1 <= obj + 1e-12 * fabs(obj)) { memcpy(th, sv, 8 * d); obj = o1; ll = l1; free(sv); break; } free(sv); st *= 0.5; if (h == 39) { linpred(s, th, q->a, q->b); } }
      evalab(s, q, 1); score(s, q, U); } }
  free(tn); free(H); free(r); free(cv); free(A); free(pos); free(inA); if (llout) *llout = ll; return its; }
static Surv getS(SEXP X, SEXP g, SEXP rk, SEXP ev) { Surv s; s.n = nrows(X); s.p = ncols(X); s.D = length(g); s.X = REAL(X); s.g = REAL(g); s.rk = INTEGER(rk); s.ev = INTEGER(ev); return s; }
SEXP fs_lasso(SEXP X, SEXP g, SEXP rk, SEXP ev, SEXP pen, SEXP start, SEXP tol) { Surv s = getS(X, g, rk, ev); Buf q = newbuf(&s); int d = 2 * s.p; SEXP o = PROTECT(allocVector(REALSXP, d)); memcpy(REAL(o), REAL(start), 8 * d); double *U = malloc(8 * d); lasso(&s, &q, REAL(pen), REAL(o), U, asReal(tol), NULL); free(U); freebuf(&q); UNPROTECT(1); return o; }
/* list(H, U, xbar) at theta */
SEXP fs_info(SEXP X, SEXP g, SEXP rk, SEXP ev, SEXP th) { Surv s = getS(X, g, rk, ev); Buf q = newbuf(&s); int d = 2 * s.p; SEXP o = PROTECT(allocVector(VECSXP, 3)), H = PROTECT(allocMatrix(REALSXP, d, d)), U = PROTECT(allocVector(REALSXP, d)), M = PROTECT(allocMatrix(REALSXP, s.D, s.p));
  linpred(&s, REAL(th), q.a, q.b); evalab(&s, &q, 1); score(&s, &q, REAL(U)); int *cv = malloc(4 * s.p); for (int j = 0; j < s.p; j++) cv[j] = j; info(&s, &q, cv, s.p, REAL(H), REAL(M)); free(cv); freebuf(&q); SET_VECTOR_ELT(o, 0, H); SET_VECTOR_ELT(o, 1, U); SET_VECTOR_ELT(o, 2, M); UNPROTECT(4); return o; }
/* nodewise lasso for the columns p+1..2p of H: coordinate descent with covariance updates; W (2p x p), sigma^2 */
SEXP fs_node(SEXP H_, SEXP lam_, SEXP W0, SEXP tol_) { int d = nrows(H_), p = d / 2; const double *H = REAL(H_); double lam = asReal(lam_), tol = asReal(tol_); SEXP o = PROTECT(allocVector(VECSXP, 2)), W_ = PROTECT(allocMatrix(REALSXP, d, p)), s2 = PROTECT(allocVector(REALSXP, p)); double *W = REAL(W_); if (isNull(W0)) memset(W, 0, (size_t)8 * d * p); else memcpy(W, REAL(W0), (size_t)8 * d * p);
  double *r = malloc(8 * d); int *A = malloc(4 * d);
  for (int t = 0; t < p; t++) { double *w = W + (size_t)t * d; const double *h = H + (size_t)(p + t) * d; memcpy(r, h, 8 * d); for (int j = 0; j < d; j++) if (w[j] != 0) { double m = -w[j]; F77_CALL(daxpy)(&d, &m, H + (size_t)j * d, &I1, r, &I1); }
    for (int full = 0; full < 200; full++) { double mxd = 0; int na = 0;
      for (int j = 0; j < d; j++) { if (j == p + t) continue; double hj = H[j + (size_t)j * d]; if (hj <= 0) continue; double u = r[j] + hj * w[j], x = u > lam ? (u - lam) / hj : u < -lam ? (u + lam) / hj : 0, dx = x - w[j]; if (dx != 0) { double m = -dx; F77_CALL(daxpy)(&d, &m, H + (size_t)j * d, &I1, r, &I1); w[j] = x; if (fabs(dx) > mxd) mxd = fabs(dx); } if (w[j] != 0) A[na++] = j; }
      if (mxd < tol) break;
      for (int sw = 0; sw < 5000; sw++) { double m1 = 0; for (int l = 0; l < na; l++) { int j = A[l]; double hj = H[j + (size_t)j * d], u = r[j] + hj * w[j], x = u > lam ? (u - lam) / hj : u < -lam ? (u + lam) / hj : 0, dx = x - w[j]; if (dx != 0) { double m = -dx; F77_CALL(daxpy)(&d, &m, H + (size_t)j * d, &I1, r, &I1); w[j] = x; if (fabs(dx) > m1) m1 = fabs(dx); } } if (m1 < tol) break; } }
    double v = h[p + t]; for (int j = 0; j < d; j++) if (w[j] != 0) v -= w[j] * h[j]; REAL(s2)[t] = v; }
  free(r); free(A); SET_VECTOR_ELT(o, 0, W_); SET_VECTOR_ELT(o, 1, s2); UNPROTECT(3); return o; }
/* numerators U_{p+j} - w_j'U with gamma_j set to zero, for each of the matrices W (list) */
SEXP fs_num(SEXP X, SEXP g, SEXP rk, SEXP ev, SEXP th_, SEXP Wl) { Surv s = getS(X, g, rk, ev); Buf q = newbuf(&s); int p = s.p, d = 2 * p, n = s.n, K = length(Wl); const double *th = REAL(th_); SEXP o = PROTECT(allocMatrix(REALSXP, p, K)); double *U = malloc(8 * d), *U0 = malloc(8 * d), *b = malloc(8 * n);
  linpred(&s, th, q.a, q.b); memcpy(b, q.b, 8 * n); evalab(&s, &q, 1); score(&s, &q, U0);
  for (int j = 0; j < p; j++) { const double *u = U0; if (th[p + j] != 0) { memcpy(q.b, b, 8 * n); double m = -th[p + j]; F77_CALL(daxpy)(&n, &m, s.X + (size_t)j * n, &I1, q.b, &I1); evalab(&s, &q, 1); score(&s, &q, U); u = U; }
    for (int k = 0; k < K; k++) { const double *w = REAL(VECTOR_ELT(Wl, k)) + (size_t)j * d; double v = u[p + j]; for (int l = 0; l < d; l++) v -= w[l] * u[l]; REAL(o)[j + (size_t)k * p] = v; } }
  free(U); free(U0); free(b); freebuf(&q); UNPROTECT(1); return o; }
