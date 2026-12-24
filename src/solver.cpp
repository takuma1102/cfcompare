// Compiled solver for the TROP working model (paper eq. (2)):
//
//   minimise  sum_js w_js (Y_js - a_j - b_s - x_js'phi - L_js)^2
//             + lambda ||L||_*
//
// The unpenalised part (fixed effects and phi) is profiled out exactly by
// weighted least squares at every step, which leaves a smooth convex problem
// in L alone. That problem is solved by accelerated proximal gradient (FISTA)
// with the gradient-based adaptive restart of O'Donoghue & Candes (2015). With
// lambda = Inf there is no L and the weighted least-squares fit is the answer.
//
// Plain R C API plus the BLAS / LAPACK that R itself uses: no other
// dependency. Every buffer comes from R_alloc(), so R reclaims it even when a
// user interrupt or an error unwinds through this code; for the same reason
// no object with a destructor is alive across a call into R.

#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#define R_NO_REMAP
#include <Rconfig.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstring>

#ifndef FCONE
#define FCONE
#endif

namespace {

typedef std::size_t usize;

double *dalloc(usize n) {
  return reinterpret_cast<double *>(R_alloc(n > 0 ? n : 1, sizeof(double)));
}
int *ialloc(usize n) {
  return reinterpret_cast<int *>(R_alloc(n > 0 ? n : 1, sizeof(int)));
}

double sumsq(const double *x, usize n) {
  double s = 0.0;
  for (usize i = 0; i < n; ++i) s += x[i] * x[i];
  return s;
}

void transpose(const double *x, int nr, int nc, double *out) {
  for (int j = 0; j < nc; ++j)
    for (int i = 0; i < nr; ++i)
      out[j + static_cast<usize>(i) * nc] = x[i + static_cast<usize>(j) * nr];
}

// ---- symmetric eigenproblem -------------------------------------------------

// All eigenpairs of a symmetric m x m matrix given by its upper triangle.
// Eigenvalues (ascending) go to `w`; the matrix is overwritten by the
// eigenvectors, or destroyed when they are not wanted.
struct SymEig {
  int m, lwork, liwork;
  double *w, *work;
  int *iwork;

  void init(int m_) {
    m = m_;
    w = dalloc(m);
    double wq, dummy = 0.0;
    int iq, info = 0, query = -1;
    F77_CALL(dsyevd)("V", "U", &m, &dummy, &m, w, &wq, &query, &iq, &query,
                     &info FCONE FCONE);
    if (info != 0) Rf_error("LAPACK dsyevd workspace query failed (%d)", info);
    lwork = static_cast<int>(wq);
    liwork = iq;
    work = dalloc(lwork);
    iwork = ialloc(liwork);
  }

  void run(double *a, bool vectors = true) {
    int info = 0;
    F77_CALL(dsyevd)(vectors ? "V" : "N", "U", &m, a, &m, w, work, &lwork,
                     iwork, &liwork, &info FCONE FCONE);
    if (info != 0) Rf_error("LAPACK dsyevd failed (%d)", info);
  }
};

// ---- singular-value soft-thresholding ---------------------------------------

// Soft-threshold the singular values of an n x m matrix with n >= m.
//
// Default: the right singular vectors above the threshold are eigenvectors of
// D'D, and L = D V diag(1 - tau / d) V'. Forming D'D loses singular values
// below about sqrt(eps) * d_max, so a threshold that small (or `full`, which
// the user can ask for) uses the SVD of D itself.
struct Svt {
  int n, m, lwork_svd;
  bool full;
  double *gram, *dv, *vs, *acopy, *u, *vt, *work_svd;
  int *iwork_svd;
  SymEig eig;
  double *d;    // singular values that were computed, descending
  int nd;       // how many

  void init(int n_, int m_, bool full_) {
    n = n_; m = m_; full = full_;
    const usize nm = static_cast<usize>(n) * m, mm = static_cast<usize>(m) * m;
    gram = dalloc(mm);
    dv = dalloc(nm);
    vs = dalloc(mm);
    d = dalloc(m);
    nd = 0;
    acopy = u = vt = work_svd = nullptr;
    iwork_svd = nullptr;
    lwork_svd = 0;
    eig.init(m);
  }

  void crossprod(const double *D) {
    const double one = 1.0, zero = 0.0;
    F77_CALL(dsyrk)("U", "T", &m, &n, &one, D, &n, &zero, gram,
                    &m FCONE FCONE);
  }

  // Largest singular value.
  double norm2(const double *D) {
    crossprod(D);
    eig.run(gram, false);
    return std::sqrt(std::max(eig.w[m - 1], 0.0));
  }

  int run_svd(const double *D, double tau, double *L) {
    const usize nm = static_cast<usize>(n) * m;
    if (acopy == nullptr) {
      acopy = dalloc(nm);
      u = dalloc(nm);
      vt = dalloc(static_cast<usize>(m) * m);
      iwork_svd = ialloc(8 * static_cast<usize>(m));
    }
    std::memcpy(acopy, D, nm * sizeof(double));
    int info = 0;
    if (lwork_svd == 0) {
      double wq;
      int query = -1;
      F77_CALL(dgesdd)("S", &n, &m, acopy, &n, d, u, &n, vt, &m, &wq, &query,
                       iwork_svd, &info FCONE);
      if (info != 0) Rf_error("LAPACK dgesdd workspace query failed (%d)", info);
      lwork_svd = static_cast<int>(wq);
      work_svd = dalloc(lwork_svd);
    }
    F77_CALL(dgesdd)("S", &n, &m, acopy, &n, d, u, &n, vt, &m, work_svd,
                     &lwork_svd, iwork_svd, &info FCONE);
    if (info != 0) Rf_error("LAPACK dgesdd failed (%d)", info);
    nd = m;
    int r = 0;
    while (r < m && d[r] > tau) ++r;
    if (r == 0) {
      std::memset(L, 0, nm * sizeof(double));
      return 0;
    }
    for (int k = 0; k < r; ++k) {
      const double s = d[k] - tau;
      for (int i = 0; i < n; ++i) dv[i + static_cast<usize>(k) * n] =
        s * u[i + static_cast<usize>(k) * n];
    }
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemm)("N", "N", &n, &m, &r, &one, dv, &n, vt, &m, &zero, L,
                    &n FCONE FCONE);
    return r;
  }

  // L <- SVT_tau(D); returns the rank of L.
  int run(const double *D, double tau, double *L) {
    const usize nm = static_cast<usize>(n) * m;
    if (full) return run_svd(D, tau, L);
    crossprod(D);
    double tr = 0.0;
    for (int i = 0; i < m; ++i) tr += gram[i + static_cast<usize>(i) * m];
    if (tau * tau >= tr) {               // tau >= Frobenius norm of D
      std::memset(L, 0, nm * sizeof(double));
      nd = 0;
      return 0;
    }
    if (tau * tau <= 1e-10 * tr) return run_svd(D, tau, L);
    eig.run(gram);
    int first = m;                       // eigenvalues above tau^2 are last
    while (first > 0 && eig.w[first - 1] > tau * tau) --first;
    const int r = m - first;
    const double *z = gram + static_cast<usize>(first) * m;
    nd = r;
    if (r == 0) {
      std::memset(L, 0, nm * sizeof(double));
      return 0;
    }
    for (int k = 0; k < r; ++k) {
      const double s = std::sqrt(eig.w[first + k]);
      d[r - 1 - k] = s;
      const double f = std::max(1.0 - tau / s, 0.0);
      const double *zk = z + static_cast<usize>(k) * m;
      double *vk = vs + static_cast<usize>(k) * m;
      for (int i = 0; i < m; ++i) vk[i] = f * zk[i];
    }
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemm)("N", "N", &n, &r, &m, &one, D, &n, vs, &m, &zero, dv,
                    &n FCONE FCONE);
    F77_CALL(dgemm)("N", "T", &n, &m, &r, &one, dv, &n, z, &m, &zero, L,
                    &n FCONE FCONE);
    return r;
  }
};

// ---- weighted two-way fixed effects (and covariates) ------------------------

// Weighted least-squares projection on row effects, column effects and
// covariates, for an n x m problem with n >= m.
//
// Fast time decay makes the weights span hundreds of orders of magnitude, and
// the answer can hang on the smallest of them (a treated unit is only observed
// far from its last treated period). So the column effects are found without
// ever subtracting weights: after the row effects are eliminated, the columns
// form a network whose links c_ks = sum_j w_jk w_js / wr_j are positive, and
// they are eliminated one by one, lightest first, passing their links on to the
// others (the Grassmann-Taksar-Heyman scheme). Every sum then has terms of one
// sign, and each effect is accurate relative to its own weights.
struct TwoWay {
  int n, m, K, mm_;                      // mm_: columns with any weight
  const double *w;                       // weights in [0, 1]; 0 = not used
  double *wr, *wc;                       // margins
  int *ord;                              // columns with weight, lightest first
  double *dk, *share;                    // elimination: totals and link shares
  double *rm, *rhs;
  double *a, *b;                         // effects from the last solve
  double *q, *rr, *xa, *xb, *sw, *coef;  // covariates: Q, R, their effects
  bool *kept;

  void init(int n_, int m_, const double *w_) {
    n = n_; m = m_; w = w_; K = 0;
    wr = dalloc(n); wc = dalloc(m);
    rm = dalloc(n); rhs = dalloc(m);
    a = dalloc(n); b = dalloc(m);
    ord = ialloc(m); dk = dalloc(m);
    const usize mm = static_cast<usize>(m) * m;
    share = dalloc(mm);
    std::fill(wr, wr + n, 0.0);
    mm_ = 0;
    for (int s = 0; s < m; ++s) {
      double t = 0.0;
      const double *ws = w + static_cast<usize>(s) * n;
      for (int j = 0; j < n; ++j) { t += ws[j]; wr[j] += ws[j]; }
      wc[s] = t;
      if (t > 0.0) ord[mm_++] = s;
    }
    const double *key = wc;
    std::sort(ord, ord + mm_, [key](int x, int y) {
      return key[x] < key[y] || (key[x] == key[y] && x < y);
    });
    // links between columns through the rows
    double *h = dalloc(static_cast<usize>(n) * m);
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j) {
        const usize k = j + static_cast<usize>(s) * n;
        h[k] = wr[j] > 0.0 ? w[k] / std::sqrt(wr[j]) : 0.0;
      }
    double *c = dalloc(mm);
    const double zero = 0.0, one = 1.0;
    F77_CALL(dsyrk)("U", "T", &m, &n, &one, h, &n, &zero, c, &m FCONE FCONE);
    for (int s = 0; s < m; ++s)
      for (int k = s + 1; k < m; ++k)
        c[k + static_cast<usize>(s) * m] = c[s + static_cast<usize>(k) * m];
    // eliminate; share[p, r] is the part of column p's links that goes to r
    for (int p = 0; p < mm_; ++p) {
      const int k = ord[p];
      const double *ck = c + static_cast<usize>(k) * m;
      double d = 0.0;
      for (int r = p + 1; r < mm_; ++r) d += ck[ord[r]];
      // the last column, or one with no link to the remaining ones: its level
      // is free (it can move into the row effects) and is set to zero
      dk[p] = d > 1e-13 * wc[k] ? d : 0.0;
      if (dk[p] == 0.0) continue;
      double *sp = share + static_cast<usize>(p) * m;
      for (int r = p + 1; r < mm_; ++r) sp[r] = ck[ord[r]] / d;
      for (int r = p + 1; r < mm_; ++r) {
        double *cr = c + static_cast<usize>(ord[r]) * m;
        for (int l = p + 1; l < mm_; ++l)
          if (l != r) cr[ord[l]] += sp[r] * ck[ord[l]];
      }
    }
  }

  // Effects a, b of the weighted projection of Z on rows + columns.
  void effects(const double *Z) {
    std::fill(rm, rm + n, 0.0);
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j) {
        const usize k = j + static_cast<usize>(s) * n;
        rm[j] += w[k] * Z[k];
      }
    for (int j = 0; j < n; ++j) rm[j] = wr[j] > 0.0 ? rm[j] / wr[j] : 0.0;
    for (int p = 0; p < mm_; ++p) {
      const usize s = static_cast<usize>(ord[p]);
      double t = 0.0;
      for (int j = 0; j < n; ++j) t += w[j + s * n] * (Z[j + s * n] - rm[j]);
      rhs[p] = t;
    }
    for (int p = 0; p < mm_; ++p) {
      if (dk[p] == 0.0) continue;
      const double *sp = share + static_cast<usize>(p) * m;
      for (int r = p + 1; r < mm_; ++r) rhs[r] += sp[r] * rhs[p];
    }
    std::fill(b, b + m, 0.0);
    for (int p = mm_ - 1; p >= 0; --p) {
      if (dk[p] == 0.0) continue;
      const double *sp = share + static_cast<usize>(p) * m;
      double t = rhs[p] / dk[p];
      for (int r = p + 1; r < mm_; ++r) t += sp[r] * b[ord[r]];
      b[ord[p]] = t;
    }
    std::fill(a, a + n, 0.0);
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j)
        a[j] += w[j + static_cast<usize>(s) * n] * b[s];
    for (int j = 0; j < n; ++j) a[j] = wr[j] > 0.0 ? rm[j] - a[j] / wr[j] : 0.0;
  }

  // Covariates: X is n x m x K. Partials the effects out of each and
  // orthonormalises them (weighted) in the order given; one that is collinear
  // with the effects or with earlier covariates is dropped.
  void covariates(const double *X, int K_) {
    K = K_;
    if (K == 0) return;
    const usize nm = static_cast<usize>(n) * m;
    q = dalloc(nm * K);
    rr = dalloc(static_cast<usize>(K) * K);
    std::fill(rr, rr + static_cast<usize>(K) * K, 0.0);
    xa = dalloc(static_cast<usize>(n) * K);
    xb = dalloc(static_cast<usize>(m) * K);
    coef = dalloc(K);
    kept = reinterpret_cast<bool *>(R_alloc(K, sizeof(bool)));
    sw = dalloc(nm);
    for (usize i = 0; i < nm; ++i) sw[i] = std::sqrt(w[i]);
    for (int k = 0; k < K; ++k) {
      const double *x = X + nm * k;
      double *qk = q + nm * k;
      effects(x);
      std::memcpy(xa + static_cast<usize>(n) * k, a, n * sizeof(double));
      std::memcpy(xb + static_cast<usize>(m) * k, b, m * sizeof(double));
      double raw = 0.0;
      for (int s = 0; s < m; ++s)
        for (int j = 0; j < n; ++j) {
          const usize i = j + static_cast<usize>(s) * n;
          const double xi = sw[i] * x[i];
          raw += xi * xi;
          qk[i] = sw[i] * (x[i] - a[j] - b[s]);
        }
      for (int pass = 0; pass < 2; ++pass)       // twice is enough
        for (int l = 0; l < k; ++l) {
          if (!kept[l]) continue;
          const double *ql = q + nm * l;
          double t = 0.0;
          for (usize i = 0; i < nm; ++i) t += ql[i] * qk[i];
          rr[l + static_cast<usize>(k) * K] += t;
          for (usize i = 0; i < nm; ++i) qk[i] -= t * ql[i];
        }
      const double nrm = std::sqrt(sumsq(qk, nm));
      kept[k] = nrm > 1e-7 * std::sqrt(raw);
      if (kept[k]) {
        rr[k + static_cast<usize>(k) * K] = nrm;
        for (usize i = 0; i < nm; ++i) qk[i] /= nrm;
      }
    }
  }

  // Fit Z. On return `a`, `b` hold the effects, `phi` (length K) the
  // coefficients, and `fit` the fitted a + b + x'phi in every cell.
  void project(const double *Z, const double *X, double *phi, double *fit) {
    const usize nm = static_cast<usize>(n) * m;
    effects(Z);
    if (K > 0) {
      for (int k = 0; k < K; ++k) {
        coef[k] = 0.0;
        if (!kept[k]) continue;
        // q_k is orthogonal to the effects, so Z need not be demeaned
        const double *qk = q + nm * k;
        double t = 0.0;
        for (int s = 0; s < m; ++s)
          for (int j = 0; j < n; ++j) {
            const usize i = j + static_cast<usize>(s) * n;
            t += qk[i] * sw[i] * (Z[i] - a[j] - b[s]);
          }
        coef[k] = t;
      }
      for (int k = K - 1; k >= 0; --k) {
        if (!kept[k]) { phi[k] = 0.0; continue; }
        double t = coef[k];
        for (int l = k + 1; l < K; ++l)
          if (kept[l]) t -= rr[k + static_cast<usize>(l) * K] * phi[l];
        phi[k] = t / rr[k + static_cast<usize>(k) * K];
      }
      for (int k = 0; k < K; ++k) {
        if (phi[k] == 0.0) continue;
        for (int j = 0; j < n; ++j) a[j] -= phi[k] * xa[j + static_cast<usize>(k) * n];
        for (int s = 0; s < m; ++s) b[s] -= phi[k] * xb[s + static_cast<usize>(k) * m];
      }
    }
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j)
        fit[j + static_cast<usize>(s) * n] = a[j] + b[s];
    for (int k = 0; k < K; ++k) {
      if (phi[k] == 0.0) continue;
      const double *x = X + nm * k, f = phi[k];
      for (usize i = 0; i < nm; ++i) fit[i] += f * x[i];
    }
  }
};

SEXP mk_list(int n, const char *const *names) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; ++i) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

}  // namespace

extern "C" {

// SVT of a matrix: list(L, rank, d).
SEXP cf_svt(SEXP X_, SEXP tau_, SEXP full_) {
  const int nr = Rf_nrows(X_), nc = Rf_ncols(X_);
  const double tau = Rf_asReal(tau_);
  const bool flip = nr < nc;
  const int n = flip ? nc : nr, m = flip ? nr : nc;
  const usize nm = static_cast<usize>(n) * m;
  const double *X = REAL(X_);
  double *xt = nullptr, *lt = nullptr;
  if (flip) {
    xt = dalloc(nm);
    transpose(X, nr, nc, xt);
    lt = dalloc(nm);
  }
  const char *const names[] = {"L", "rank", "d"};
  SEXP out = PROTECT(mk_list(3, names));
  SEXP L_ = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
  Svt svt;
  svt.init(n, m, Rf_asLogical(full_) == TRUE);
  const int r = svt.run(flip ? xt : X, tau, flip ? lt : REAL(L_));
  if (flip) transpose(lt, n, m, REAL(L_));
  SEXP d_ = PROTECT(Rf_allocVector(REALSXP, svt.nd));
  for (int i = 0; i < svt.nd; ++i) REAL(d_)[i] = std::max(svt.d[i] - tau, 0.0);
  SET_VECTOR_ELT(out, 0, L_);
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(r));
  SET_VECTOR_ELT(out, 2, d_);
  UNPROTECT(3);
  return out;
}

// Solve the working model.
//   Y       N x T outcome, unobserved cells already set to 0
//   w       N x T weights, 0 for cells outside the loss
//   lambda  nuclear-norm penalty (Inf: no low-rank term)
//   X       N x T x K covariates as one double vector, or NULL
//   L0      N x T starting value for L, or NULL
// Returns list(M, L, a, b, phi, rank, iter, converged); a and b are not
// normalised (the caller centres them).
SEXP cf_solve(SEXP Y_, SEXP w_, SEXP lambda_, SEXP X_, SEXP K_, SEXP L0_,
              SEXP max_iter_, SEXP tol_, SEXP full_) {
  const int N = Rf_nrows(Y_), Tt = Rf_ncols(Y_), K = Rf_asInteger(K_);
  const int max_iter = Rf_asInteger(max_iter_);
  const double lambda = Rf_asReal(lambda_), tol = Rf_asReal(tol_);
  const usize nm = static_cast<usize>(N) * Tt;

  // Work on the orientation with at least as many rows as columns.
  const bool flip = N < Tt;
  const int n = flip ? Tt : N, m = flip ? N : Tt;
  double *Y = dalloc(nm), *w = dalloc(nm), *X = nullptr;
  if (flip) {
    transpose(REAL(Y_), N, Tt, Y);
    transpose(REAL(w_), N, Tt, w);
  } else {
    std::memcpy(Y, REAL(Y_), nm * sizeof(double));
    std::memcpy(w, REAL(w_), nm * sizeof(double));
  }
  if (K > 0) {
    X = dalloc(nm * K);
    for (int k = 0; k < K; ++k) {
      if (flip) transpose(REAL(X_) + nm * k, N, Tt, X + nm * k);
      else std::memcpy(X + nm * k, REAL(X_) + nm * k, nm * sizeof(double));
    }
  }

  // Scale the weights to a maximum of 1: the loss gradient then has Lipschitz
  // constant 2 * wmax on the original scale, so a unit step on the scaled
  // problem goes with the threshold lambda / (2 * wmax).
  double wmax = 0.0;
  for (usize i = 0; i < nm; ++i) wmax = std::max(wmax, w[i]);
  if (!(wmax > 0.0) || !R_FINITE(wmax)) wmax = 1.0;
  for (usize i = 0; i < nm; ++i) w[i] /= wmax;
  const double thr = lambda / (2.0 * wmax);
  const bool lowrank = R_FINITE(lambda);

  // Simple row / column / grand means of Y.
  double *mr = dalloc(n), *mc = dalloc(m), grand = 0.0;
  std::fill(mr, mr + n, 0.0);
  for (int s = 0; s < m; ++s) {
    double t = 0.0;
    for (int j = 0; j < n; ++j) {
      const double y = Y[j + static_cast<usize>(s) * n];
      t += y; mr[j] += y;
    }
    mc[s] = t / n; grand += t;
  }
  for (int j = 0; j < n; ++j) mr[j] /= m;
  grand /= static_cast<double>(nm);

  Svt svt;
  svt.init(n, m, Rf_asLogical(full_) == TRUE);
  TwoWay fe;
  fe.init(n, m, w);
  fe.covariates(X, K);

  double *phi = dalloc(K), *fit = dalloc(nm), *Z = dalloc(nm);
  double *L = dalloc(nm), *Lprev = nullptr, *Ly = nullptr, *Mprev = nullptr;
  int iter = 0, rank = 0;
  bool converged = true;
  std::fill(L, L + nm, 0.0);

  if (lowrank && max_iter > 0) {
    // Tolerance tightened as the penalty weakens (small thresholds converge
    // slowly): tol * min(1, max(thr / s1, 1e-3)), s1 = ||two-way-demeaned Y||.
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j) {
        const usize k = j + static_cast<usize>(s) * n;
        Z[k] = Y[k] - mr[j] - mc[s] + grand;
      }
    const double s1 = svt.norm2(Z);
    const double rho = s1 > 0.0 ? thr / s1 : 1.0;
    const double tol_eff = tol * std::min(1.0, std::max(rho, 1e-3));

    if (!Rf_isNull(L0_)) {
      if (flip) transpose(REAL(L0_), N, Tt, L);
      else std::memcpy(L, REAL(L0_), nm * sizeof(double));
    }
    Lprev = dalloc(nm); Ly = dalloc(nm); Mprev = dalloc(nm);
    std::memcpy(Lprev, L, nm * sizeof(double));
    double tk = 1.0, mom = 0.0;
    converged = false;
    for (iter = 1; iter <= max_iter; ++iter) {
      if (iter % 64 == 0) R_CheckUserInterrupt();
      for (usize i = 0; i < nm; ++i) {
        Ly[i] = L[i] + mom * (L[i] - Lprev[i]);
        Z[i] = Y[i] - Ly[i];
      }
      fe.project(Z, X, phi, fit);
      // fitted matrix at the extrapolated point, its change, and its size
      // around the grand mean (so the rule does not depend on the level of Y)
      double mm = 0.0, m2 = 0.0, dm = 0.0;
      for (usize i = 0; i < nm; ++i) mm += fit[i] + Ly[i];
      mm /= static_cast<double>(nm);
      for (usize i = 0; i < nm; ++i) {
        const double v = fit[i] + Ly[i], e = v - mm, c = v - Mprev[i];
        m2 += e * e;
        if (iter > 1) dm += c * c;
        Mprev[i] = v;
      }
      // gradient step on L, then the proximal map
      for (usize i = 0; i < nm; ++i) Z[i] = Ly[i] + w[i] * (Z[i] - fit[i]);
      std::swap(L, Lprev);
      rank = svt.run(Z, thr, L);
      double dy = 0.0, dx = 0.0, ip = 0.0;
      for (usize i = 0; i < nm; ++i) {
        const double p = L[i] - Ly[i], c = L[i] - Lprev[i];
        dy += p * p; dx += c * c; ip -= p * c;
      }
      if (dy == 0.0 && dx == 0.0) { converged = true; break; }
      const double lim = tol_eff * (std::sqrt(m2) + DBL_MIN);
      if (iter > 1 && std::sqrt(std::max(dm, std::max(dy, dx))) < lim) {
        converged = true;
        break;
      }
      if (ip > 0.0) {                     // momentum points uphill: restart
        tk = 1.0; mom = 0.0;
      } else {
        const double t1 = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * tk * tk));
        mom = (tk - 1.0) / t1;
        tk = t1;
      }
    }
    if (iter > max_iter) iter = max_iter;
  }

  // Effects and coefficients at the final L.
  for (usize i = 0; i < nm; ++i) Z[i] = Y[i] - L[i];
  fe.project(Z, X, phi, fit);
  // A row or column without a single weighted cell has no estimate of its own;
  // it is put at the simple mean of its outcomes. The two kinds depend on each
  // other through the overall means ma and mb, hence the 2 x 2 system.
  for (int k = 0; k < K; ++k) {
    if (phi[k] == 0.0) continue;
    for (int s = 0; s < m; ++s)
      for (int j = 0; j < n; ++j) {
        const double v = phi[k] * X[j + static_cast<usize>(s) * n + nm * k];
        mr[j] -= v / m;
        mc[s] -= v / n;
      }
  }
  double ma = 0.0, mb = 0.0, p = 0.0, q = 0.0;
  for (int j = 0; j < n; ++j) {
    const bool own = fe.wr[j] > 0.0;
    ma += (own ? fe.a[j] : mr[j]) / n;
    if (!own) p += 1.0 / n;
  }
  for (int s = 0; s < m; ++s) {
    const bool own = fe.wc[s] > 0.0;
    mb += (own ? fe.b[s] : mc[s]) / m;
    if (!own) q += 1.0 / m;
  }
  if (p * q < 1.0 - 1e-9) {              // ma + p mb = ., q ma + mb = .
    const double det = 1.0 - p * q, ma0 = ma, mb0 = mb;
    ma = (ma0 - p * mb0) / det;
    mb = (mb0 - q * ma0) / det;
  } else {                               // no cell in the loss at all
    ma = grand; mb = 0.0;
  }
  for (int j = 0; j < n; ++j) if (!(fe.wr[j] > 0.0)) fe.a[j] = mr[j] - mb;
  for (int s = 0; s < m; ++s) if (!(fe.wc[s] > 0.0)) fe.b[s] = mc[s] - ma;

  const char *const names[] = {"M", "L", "a", "b", "phi", "rank", "iter",
                               "converged"};
  SEXP out = PROTECT(mk_list(8, names));
  SEXP M_ = PROTECT(Rf_allocMatrix(REALSXP, N, Tt));
  SEXP Lo = PROTECT(Rf_allocMatrix(REALSXP, N, Tt));
  SEXP a_ = PROTECT(Rf_allocVector(REALSXP, N));
  SEXP b_ = PROTECT(Rf_allocVector(REALSXP, Tt));
  SEXP phi_ = PROTECT(Rf_allocVector(REALSXP, K));
  std::memcpy(REAL(a_), flip ? fe.b : fe.a, N * sizeof(double));
  std::memcpy(REAL(b_), flip ? fe.a : fe.b, Tt * sizeof(double));
  for (int k = 0; k < K; ++k) REAL(phi_)[k] = phi[k];
  for (int s = 0; s < m; ++s)
    for (int j = 0; j < n; ++j) {
      const usize i = j + static_cast<usize>(s) * n;
      double v = fe.a[j] + fe.b[s] + L[i];
      for (int k = 0; k < K; ++k) v += phi[k] * X[i + nm * k];
      fit[i] = v;
    }
  if (flip) {
    transpose(fit, n, m, REAL(M_));
    transpose(L, n, m, REAL(Lo));
  } else {
    std::memcpy(REAL(M_), fit, nm * sizeof(double));
    std::memcpy(REAL(Lo), L, nm * sizeof(double));
  }
  SET_VECTOR_ELT(out, 0, M_);
  SET_VECTOR_ELT(out, 1, Lo);
  SET_VECTOR_ELT(out, 2, a_);
  SET_VECTOR_ELT(out, 3, b_);
  SET_VECTOR_ELT(out, 4, phi_);
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(rank));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(iter));
  SET_VECTOR_ELT(out, 7, Rf_ScalarLogical(converged ? TRUE : FALSE));
  UNPROTECT(6);
  return out;
}

}  // extern "C"
