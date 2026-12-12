// Helpers shared by vi_gene.cpp and vi_isoform.cpp. See vi_gene.cpp for the
// layout of the counts and of log(phi).

#ifndef VI_COMMON_H
#define VI_COMMON_H

#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// digamma(m) - digamma(rowSums(m)): E[log] of each row's Dirichlet
static NumericMatrix elog_rows(const NumericMatrix& m) {
  int R = m.nrow(), C = m.ncol();
  NumericMatrix out(R, C);
  for (int r = 0; r < R; r++) {
    long double s = 0;
    for (int c = 0; c < C; c++) s += m(r, c);
    double dg_sum = R::digamma((double) s);
    for (int c = 0; c < C; c++) out(r, c) = R::digamma(m(r, c)) - dg_sum;
  }
  return out;
}

// Maximum of a and b. Returns NaN if either is NaN.
static double pmax2(double a, double b) {
  if (std::isnan(a) || std::isnan(b)) return R_NaN;
  return a > b ? a : b;
}

// Stops with an error on a size mismatch. Without these checks, C++ would
// read out of bounds.
static void check(bool ok, const char* what) {
  if (!ok) Rcpp::stop("size mismatch: %s", what);
}

static void check_counts(const IntegerVector& i, const IntegerVector& p,
                         int n_cols, int n_rows) {
  check(p.size() == n_cols + 1, "count columns (p) vs genes");
  check(p[n_cols] == i.size(), "count nonzeros (p) vs i");
  for (int j = 0; j < i.size(); j++)
    check(i[j] >= 0 && i[j] < n_rows, "count row index out of range");
}

// sum over pixels of counts * phi: K x count column (gene or isoform).
// Shared by the tau updates and t4.
static NumericMatrix collapse_pixels(const NumericMatrix& log_phi,
                                     const IntegerVector& p,
                                     const NumericVector& x, int K) {
  int N = p.size() - 1;
  NumericMatrix out(K, N);
  for (int n = 0; n < N; n++) {
    for (int k = 0; k < K; k++) {
      long double s = 0;
      for (int j = p[n]; j < p[n + 1]; j++) s += x[j] * std::exp(log_phi(j, k));
      out(k, n) = (double) s;
    }
  }
  return out;
}

#endif
