// The counts come in as the slots of a pixel x gene dgCMatrix: `i` (0-based
// row index of each nonzero), `p` (column pointers) and `x` (the counts).
// log(phi) is held only at nonzero counts, as an nnz x K matrix whose row j
// is the j-th nonzero in column-major order. Every use of phi is multiplied
// by the counts, so the zero entries never matter.
//
// Sums are kept in long double, as R's sum(), rowSums() and colSums() do, so
// results match the same maths in R to within a few ulps.

#include "vi_common.h"

// Updates phi at the nonzero counts only. Returns log(phi) as an nnz x K
// matrix, normalised over cell types by log-sum-exp so exp() never
// overflows.
// [[Rcpp::export]]
NumericMatrix phi_update_gene_cpp(NumericMatrix gamma, NumericMatrix tau,
                                  IntegerVector i, IntegerVector p) {
  int K = gamma.ncol(), N = tau.ncol(), nnz = i.size();
  check(tau.nrow() == K, "tau rows vs gamma columns");
  check_counts(i, p, N, gamma.nrow());
  NumericMatrix eg = elog_rows(gamma);  // pixel x ct
  NumericMatrix et = elog_rows(tau);    // ct x gene
  NumericMatrix out(nnz, K);
  std::vector<double> xk(K);
  for (int n = 0; n < N; n++) {
    for (int j = p[n]; j < p[n + 1]; j++) {
      int d = i[j];
      double c_max = R_NegInf;
      for (int k = 0; k < K; k++) {
        xk[k] = eg(d, k) + et(k, n);
        if (xk[k] > c_max) c_max = xk[k];
      }
      double sum_exp = 0;
      for (int k = 0; k < K; k++) sum_exp += std::exp(xk[k] - c_max);
      double log_norm = c_max + std::log(sum_exp);
      for (int k = 0; k < K; k++) out(j, k) = xk[k] - log_norm;
    }
  }
  return out;
}

// Full phi for the output, over every pixel and gene, zero counts included.
// Written straight into one pixel x gene x cell type array, so no full-size
// temporary arrays are needed. The log-sum-exp shift is the maximum over
// cell types (NaN if any value is NaN), with no special case for -Inf.
// [[Rcpp::export]]
NumericVector full_phi_gene_cpp(NumericMatrix gamma, NumericMatrix tau) {
  int D = gamma.nrow(), K = gamma.ncol(), N = tau.ncol();
  check(tau.nrow() == K, "tau rows vs gamma columns");
  NumericMatrix eg = elog_rows(gamma);  // pixel x ct
  NumericMatrix et = elog_rows(tau);    // ct x gene
  R_xlen_t DN = (R_xlen_t) D * N;
  NumericVector out(no_init(DN * K));
  std::vector<double> xk(K);
  for (int n = 0; n < N; n++) {
    for (int d = 0; d < D; d++) {
      for (int k = 0; k < K; k++) xk[k] = eg(d, k) + et(k, n);
      double c_max = xk[0];
      for (int k = 1; k < K; k++) c_max = pmax2(c_max, xk[k]);
      double sum_exp = 0;
      for (int k = 0; k < K; k++) sum_exp += std::exp(xk[k] - c_max);
      double log_norm = c_max + std::log(sum_exp);
      R_xlen_t at = d + (R_xlen_t) D * n;
      for (int k = 0; k < K; k++) out[at + DN * k] = std::exp(xk[k] - log_norm);
    }
  }
  out.attr("dim") = IntegerVector::create(D, N, K);
  return out;
}

//### gamma parameter update ####
//' Helper function to update parameter gamma in the VI algorithm
//'
//' @description For given parameters alpha, phi and total pixel count, total
//' gene count, total cell type count and the Spatial Transcriptomics data,
//' update the gamma parameter
//'
//'
//' @param alpha.p Dirichlet hyperparameter vector for cell type proportions,
//'      with vector length cell type
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//'
//' @return Updated gamma parameter, dimension = pixel x cell type
//'
//' @noRd
//'
//' @keywords internal
// Updates gamma: alpha + rowSums(counts * phi[, , k]). Used at both gene and
// isoform level.
// [[Rcpp::export]]
NumericMatrix gamma_update_gene_cpp(NumericVector alpha, NumericMatrix log_phi,
                                    IntegerVector i, IntegerVector p,
                                    NumericVector x, int pixel_count) {
  int K = alpha.size(), N = p.size() - 1;
  check(log_phi.ncol() == K, "log_phi columns vs alpha");
  check(log_phi.nrow() == i.size() && x.size() == i.size(), "log_phi rows / x vs nonzeros");
  check_counts(i, p, N, pixel_count);
  std::vector<long double> acc((size_t) pixel_count * K, 0.0L);
  for (int n = 0; n < N; n++)
    for (int j = p[n]; j < p[n + 1]; j++)
      for (int k = 0; k < K; k++)
        acc[(size_t) k * pixel_count + i[j]] += x[j] * std::exp(log_phi(j, k));
  NumericMatrix out(pixel_count, K);
  for (int k = 0; k < K; k++)
    for (int d = 0; d < pixel_count; d++)
      out(d, k) = alpha[k] + (double) acc[(size_t) k * pixel_count + d];
  return out;
}

// Updates tau: eta + colSums(counts * phi[, , k]).
// [[Rcpp::export]]
NumericMatrix tau_update_gene_cpp(NumericMatrix eta, NumericMatrix log_phi,
                                  IntegerVector p, NumericVector x) {
  check(log_phi.ncol() == eta.nrow(), "log_phi columns vs eta rows");
  check(p.size() == eta.ncol() + 1, "count columns (p) vs eta columns");
  check(p[eta.ncol()] == log_phi.nrow() && x.size() == log_phi.nrow(), "log_phi rows / x vs nonzeros");
  NumericMatrix out = collapse_pixels(log_phi, p, x, eta.nrow());
  for (int k = 0; k < eta.nrow(); k++)
    for (int n = 0; n < eta.ncol(); n++) out(k, n) = eta(k, n) + out(k, n);
  return out;
}

// The ELBO terms that involve phi: t3, t4 and t6. The other terms (t1, t2,
// t5 and t7) do not use phi and are calculated in R.
// [[Rcpp::export]]
NumericVector elbo_phi_terms_gene_cpp(NumericMatrix gamma, NumericMatrix tau,
                                      NumericMatrix log_phi, IntegerVector i,
                                      IntegerVector p, NumericVector x) {
  int K = gamma.ncol(), N = tau.ncol();
  check(tau.nrow() == K && log_phi.ncol() == K, "tau rows / log_phi columns vs gamma columns");
  check(log_phi.nrow() == i.size() && x.size() == i.size(), "log_phi rows / x vs nonzeros");
  check_counts(i, p, N, gamma.nrow());
  NumericMatrix eg = elog_rows(gamma);
  NumericMatrix et = elog_rows(tau);
  long double t3 = 0, t6 = 0;
  for (int n = 0; n < N; n++) {
    for (int j = p[n]; j < p[n + 1]; j++) {
      for (int k = 0; k < K; k++) {
        double lp = log_phi(j, k);
        double ph = std::exp(lp);
        // E[log p(z|theta)]
        t3 += x[j] * ph * eg(i[j], k);
        // E[log q(z)]
        double plogp = ph * lp;               // 0 * -Inf = NaN when phi = 0;
        if (!std::isnan(plogp)) t6 += plogp * x[j];  // phi * log(phi) is 0 there
      }
    }
  }
  // E[log p(w|z,beta)]
  NumericMatrix collapsed = collapse_pixels(log_phi, p, x, K);
  long double t4 = 0;
  for (int n = 0; n < N; n++)
    for (int k = 0; k < K; k++) t4 += collapsed(k, n) * et(k, n);
  return NumericVector::create(_["t3"] = (double) t3, _["t4"] = (double) t4,
                               _["t6"] = (double) t6);
}

//### alpha parameter update ####
//' Helper function to update parameter alpha in the VI algorithm
//'
//' @description For given parameters alpha and gamma, total pixel count,
//' total gene count, update the alpha parameter
//'
//' @param alpha.p Dirichlet hyperparameter vector for cell type proportions,
//'      with vector length cell type
//' @param gamma.p Variational Inference parameter gamma matrix,
//'      with dimension pixel x cell type
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param threshold Convergence threshold for Newton-Raphson iteration,
//'      stops when ELBO improvement less than value (Default: 0.0001)
//'
//' @return Updated alpha parameter, length = total cell type count
//'
//' @noRd
//'
//' @keywords internal
// Updates alpha by Newton steps until the change in t2 is below threshold.
// Used at both gene and isoform level. The parts that depend only on gamma
// are calculated once, not on every Newton step.
// [[Rcpp::export]]
NumericVector alpha_update_cpp(NumericVector alpha, NumericMatrix gamma,
                               double threshold = 0.0001) {
  int D = gamma.nrow(), K = gamma.ncol();
  check(alpha.size() == K, "alpha vs gamma columns");
  std::vector<double> dg_row(D);
  long double sum_dg_row = 0;
  for (int d = 0; d < D; d++) {
    long double s = 0;
    for (int k = 0; k < K; k++) s += gamma(d, k);
    dg_row[d] = R::digamma((double) s);
    sum_dg_row += dg_row[d];
  }
  std::vector<double> colsum_dg(K), colsum_elog(K);  // for the Newton step and t2
  for (int k = 0; k < K; k++) {
    long double a = 0, b = 0;
    for (int d = 0; d < D; d++) {
      double dg = R::digamma(gamma(d, k));
      a += dg;
      b += dg - dg_row[d];
    }
    colsum_dg[k] = (double) a;
    colsum_elog[k] = (double) b;
  }

  //### Term 2 ####
  //' Helper function to calculate second term of the ELBO: E[log p(theta|alpha)]
  //'
  //' @description For given gamma, alpha, total pixel counts, calculate second
  //' term of the ELBO: E[log p(theta|alpha)]
  //'
  //' @param alpha.p Dirichlet hyperparameter vector for cell type proportions,
  //'      with vector length cell type
  //' @param gamma.p Variational Inference parameter gamma matrix,
  //'      with dimension pixel x cell type
  //' @param pixel.count total pixel count
  //'
  //' @return Calculated second term E[log p(theta|alpha)]
  //'
  //' @noRd
  //'
  //' @keywords internal
  // t2 as a function of alpha. It is called twice per Newton step, so the
  // sums over pixels are calculated once, above.
  auto t2 = [&](const NumericVector& a) {
    // E[log p(theta|alpha)]
    long double sa = 0, slg = 0, s2 = 0;
    for (int k = 0; k < K; k++) { sa += a[k]; slg += R::lgammafn(a[k]); }
    for (int k = 0; k < K; k++) s2 += (a[k] - 1) * colsum_elog[k];
    return (double) D * (R::lgammafn((double) sa) - (double) slg) + (double) s2;
  };

  //### alpha step function ####
  //' Helper function to perform an iterative step during update of alpha
  //'
  //' @param alpha.p Dirichlet hyperparameter vector for cell type proportions,
  //'      with vector length cell type
  //' @param gamma.p Variational Inference parameter gamma matrix,
  //'      with dimension pixel x cell type
  //' @param pixel.count total pixel count
  //' @param ct.count total cell type count
  //'
  //' @return Updated alpha parameter in an iteration, length = total cell type count
  //'
  //' @noRd
  //'
  //' @keywords internal
  // One Newton step for alpha, from the column sums of digamma(gamma)
  // calculated above. The step is halved until every alpha is positive.
  auto step = [&](const NumericVector& a) {
    long double sa = 0;
    for (int k = 0; k < K; k++) sa += a[k];
    double dg_sa = R::digamma((double) sa);
    NumericVector g(K), h(K), upd(K), out(K);
    for (int k = 0; k < K; k++) {
      g[k] = D * (dg_sa - R::digamma(a[k]));
      g[k] = g[k] + colsum_dg[k] - (double) sum_dg_row;
      h[k] = D * R::trigamma(a[k]) * (-1);
    }
    double z = R::trigamma((double) sa) * D;
    long double s_gh = 0, s_1h = 0;
    for (int k = 0; k < K; k++) { s_gh += g[k] / h[k]; s_1h += 1 / h[k]; }
    double c = (double) s_gh / (1 / z + (double) s_1h);
    for (int k = 0; k < K; k++) {
      upd[k] = (g[k] - c) / h[k];
      out[k] = a[k] - upd[k];
    }
    // Stop on NaN in alpha. Without this check, NaN would carry on into the
    // next iteration.
    auto any_nonpos = [&]() {
      bool yes = false, nan = false;
      for (int k = 0; k < K; k++) {
        if (out[k] <= 0) yes = true;
        if (std::isnan(out[k])) nan = true;
      }
      if (!yes && nan) Rcpp::stop("alpha update: NaN in alpha");
      return yes;
    };
    double cst = 0.5;
    while (any_nonpos()) {
      for (int k = 0; k < K; k++) out[k] = a[k] - upd[k] * cst;
      cst /= 2;
    }
    return out;
  };

  NumericVector curr = step(alpha), next;
  while (true) {
    next = step(curr);
    // Compares ELBO term t2 = E[log p (theta|alpha)] across both values
    double change = t2(next) - t2(curr);
    // Stop on NaN in t2. Without this check, the loop would never end.
    if (std::isnan(change)) Rcpp::stop("alpha update: NaN in t2");
    if (change < threshold) break;
    curr = next;
  }
  return next;
}
