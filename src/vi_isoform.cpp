// The counts are a pixel x isoform dgCMatrix, passed as its slots i/p/x (see
// vi_gene.cpp). log(phi) is held only at nonzero counts (nnz x K). log(f) is
// K x isoform. `iso_gene` gives the 0-based gene of each isoform column. The
// isoforms of a gene must be next to each other, in gene order.
//
// The gamma and alpha updates are the same as at gene level: use
// gamma_update_gene_cpp and alpha_update_cpp from vi_gene.cpp.
//
// Log-sum-exp is used across cell types in the phi update, and across pixels
// (weighted by counts) and within genes in the f update.

#include "vi_common.h"

static void check_iso_gene(const IntegerVector& iso_gene, int n_iso, int n_gene) {
  check(iso_gene.size() == n_iso, "iso_gene length vs isoform columns");
  for (int j = 0; j < n_iso; j++) {
    check(iso_gene[j] >= 0 && iso_gene[j] < n_gene, "iso_gene value out of range");
    if (j > 0) check(iso_gene[j] == iso_gene[j - 1] || iso_gene[j] == iso_gene[j - 1] + 1,
                     "isoforms of a gene must be contiguous and in gene order");
  }
  check(n_iso == 0 || (iso_gene[0] == 0 && iso_gene[n_iso - 1] == n_gene - 1),
        "every gene needs at least one isoform");
}

//### phi parameter update ####
//' Helper function to update parameter log.phi in the VI algorithm
//'
//' @description For given parameters gamma, tau, total pixel count,
//' total cell type count and total gene count, update the phi parameter
//'
//' @param gamma.p Variational Inference parameter gamma matrix,
//'      with dimension pixel x cell type
//' @param tau.p Variational Inference parameter tau matrix,
//'      with dimension cell type x gene
//' @param log.f.p Variational Inference parameter 2-dimensional log.f array,
//'      with dimension cell type x isoform
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//' @param isoform.dict List mapping genes to their isoforms,
//'      with length gene
//'
//' @return Updated log.phi parameter, dimension = pixel x gene x cell type
//'
//' @noRd
//'
//' @keywords internal
// Updates phi at the nonzero counts only. Returns log(phi) as an nnz x K
// matrix:
// log phi[d, j, k] = E[log theta_dk] + E[log beta_k,gene(j)] + log f[k, j],
// normalised over k by log-sum-exp. An entry where every cell type is -Inf
// gives -Inf - (-Inf) = NaN.
// [[Rcpp::export]]
NumericMatrix phi_update_iso_cpp(NumericMatrix gamma, NumericMatrix tau,
                                 NumericMatrix log_f, IntegerVector i,
                                 IntegerVector p, IntegerVector iso_gene) {
  int K = gamma.ncol(), T = log_f.ncol(), nnz = i.size();
  check(tau.nrow() == K && log_f.nrow() == K, "tau / log_f rows vs gamma columns");
  check_counts(i, p, T, gamma.nrow());
  check_iso_gene(iso_gene, T, tau.ncol());
  NumericMatrix eg = elog_rows(gamma);  // pixel x ct
  NumericMatrix et = elog_rows(tau);    // ct x gene
  NumericMatrix out(nnz, K);
  std::vector<double> xk(K);
  for (int j = 0; j < T; j++) {
    // Each isoform takes the tau term of its gene
    int g = iso_gene[j];
    for (int nz = p[j]; nz < p[j + 1]; nz++) {
      int d = i[nz];
      for (int k = 0; k < K; k++) {
        double lf = log_f(k, j);
        // Handling NaN values and setting to p = 0 <=> log p = -Inf
        if (!std::isfinite(lf)) lf = R_NegInf;
        xk[k] = (eg(d, k) + et(k, g)) + lf;
      }
      // Log-sum-exp across cell types. If every cell type is -Inf, the
      // normaliser is -Inf rather than NaN from -Inf - (-Inf)
      double c_max = xk[0];
      for (int k = 1; k < K; k++) c_max = pmax2(c_max, xk[k]);
      bool neg_inf = (c_max == R_NegInf);
      double sum_exp = 0;
      for (int k = 0; k < K; k++) sum_exp += neg_inf ? 0.0 : std::exp(xk[k] - c_max);
      double log_norm = neg_inf ? R_NegInf : c_max + std::log(sum_exp);
      for (int k = 0; k < K; k++) out(nz, k) = xk[k] - log_norm;
    }
  }
  return out;
}

// Full phi for the output, over every pixel and isoform, zero counts
// included. Written straight into one pixel x isoform x cell type array, so
// no full-size temporary arrays are needed. Same steps as
// phi_update_iso_cpp.
// [[Rcpp::export]]
NumericVector full_phi_iso_cpp(NumericMatrix gamma, NumericMatrix tau,
                               NumericMatrix log_f, IntegerVector iso_gene) {
  int D = gamma.nrow(), K = gamma.ncol(), T = log_f.ncol();
  check(tau.nrow() == K && log_f.nrow() == K, "tau / log_f rows vs gamma columns");
  check_iso_gene(iso_gene, T, tau.ncol());
  NumericMatrix eg = elog_rows(gamma);  // pixel x ct
  NumericMatrix et = elog_rows(tau);    // ct x gene
  R_xlen_t DT = (R_xlen_t) D * T;
  NumericVector out(no_init(DT * K));
  std::vector<double> lf(K), xk(K);
  for (int j = 0; j < T; j++) {
    int g = iso_gene[j];
    for (int k = 0; k < K; k++)
      lf[k] = std::isfinite(log_f(k, j)) ? log_f(k, j) : R_NegInf;
    for (int d = 0; d < D; d++) {
      for (int k = 0; k < K; k++) xk[k] = (eg(d, k) + et(k, g)) + lf[k];
      double c_max = xk[0];
      for (int k = 1; k < K; k++) c_max = pmax2(c_max, xk[k]);
      bool neg_inf = (c_max == R_NegInf);
      double sum_exp = 0;
      for (int k = 0; k < K; k++) sum_exp += neg_inf ? 0.0 : std::exp(xk[k] - c_max);
      double log_norm = neg_inf ? R_NegInf : c_max + std::log(sum_exp);
      R_xlen_t at = d + (R_xlen_t) D * j;
      for (int k = 0; k < K; k++) out[at + DT * k] = std::exp(xk[k] - log_norm);
    }
  }
  out.attr("dim") = IntegerVector::create(D, T, K);
  return out;
}

//### tau parameter update ####
//' Helper function to update parameter tau in the VI algorithm
//'
//' @description For given reference, parameter phi and total cell type count, total
//' gene count, total pixel count and the Spatial Transcriptomics data,
//' update the tau parameter
//'
//' @param ref.p reference matrix, with dimension cell type x gene
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//' @param isoform.dict List mapping genes to their isoforms,
//'      with length gene
//'
//' @return Updated tau parameter, dimension = cell type x gene
//'
//' @noRd
//'
//' @keywords internal
// Updates tau: eta + per-gene sums of colSums(counts * phi[, , k]).
// [[Rcpp::export]]
NumericMatrix tau_update_iso_cpp(NumericMatrix eta, NumericMatrix log_phi,
                                 IntegerVector p, NumericVector x,
                                 IntegerVector iso_gene) {
  // CHECK TAU UPDATE
  int K = eta.nrow(), G = eta.ncol(), T = p.size() - 1;
  check(log_phi.ncol() == K, "log_phi columns vs eta rows");
  check(p[T] == log_phi.nrow() && x.size() == log_phi.nrow(), "log_phi rows / x vs nonzeros");
  check_iso_gene(iso_gene, T, G);
  NumericMatrix iso = collapse_pixels(log_phi, p, x, K);  // K x isoform
  NumericMatrix out(K, G);
  for (int k = 0; k < K; k++) {
    std::vector<long double> s(G, 0.0L);
    for (int j = 0; j < T; j++) s[iso_gene[j]] += iso(k, j);
    for (int g = 0; g < G; g++) out(k, g) = eta(k, g) + (double) s[g];
  }
  return out;
}

//### log-sum-exp trick ####
//' Compute log(sum(exp(x))) in numerically stable way
//'
//' @description Uses the log-sum-exp trick to prevent overflow/underflow when
//'      computing log of sum of exponentials. Filters out non-finite values.
//'
//' @param x Numeric vector of log-space probabilities,
//'      where x_i = log(p_i)
//'
//' @return Scalar value: log(sum(exp(x)))
//'
//' @references https://gregorygundersen.com/blog/2020/02/09/log-sum-exp/
//'
//' @noRd
//'
//' @keywords internal
// Log-sum-exp of the finite values of v. Returns -Inf if none are finite.
static double logsumexp(const std::vector<double>& v) {
  // Handling edge cases, non-finite values (Inf, -Inf, NaN) are filtered out
  std::vector<double> x;
  for (double a : v) if (std::isfinite(a)) x.push_back(a);
  if (x.empty()) return R_NegInf;
  if (x.size() == 1) return x[0];
  double m = x[0];
  for (double a : x) if (a > m) m = a;
  long double s = 0;
  for (double a : x) s += std::exp(a - m);
  return m + std::log((double) s);
}

//### weighted-log-sum-exp ####
//' Compute log(Σ_i weights[i] * exp(x[i])) using log(sum(exp(x)))
//'
//' @description Weighted log-sum-exp for computing log of weighted sums
//' of exponentials. Handles zero weights and -Inf values correctly.
//'
//' @param x Numeric vector of log-values
//' @param weights Numeric vector of weights (must be non-negative)
//'
//' @return Scalar: log(Σ_i weights[i] * exp(x[i]))
//'
//' @noRd
//'
//' @keywords internal
// For isoform column j and cell type k: x = log phi, weights = counts.
static double log_wsum_col(const NumericMatrix& log_phi, const IntegerVector& p,
                           const NumericVector& x, int j, int k) {
  // A non-finite log phi counts as -Inf, with weight 0
  double max_x = R_NegInf;
  for (int nz = p[j]; nz < p[j + 1]; nz++) {
    double a = log_phi(nz, k);
    if (std::isfinite(a) && a > max_x) max_x = a;
  }
  long double s = 0;
  for (int nz = p[j]; nz < p[j + 1]; nz++) {
    double a = log_phi(nz, k);
    double w = x[nz];
    if (!std::isfinite(a)) { a = R_NegInf; w = 0; }
    s += w * std::exp(a - max_x);
  }
  return max_x + std::log((double) s);
}

// Normalises log f (K x isoform) in place within each gene, so the isoform
// ratios of a gene sum to 1 for each cell type.
static void normalise_within_genes(NumericMatrix& out, const IntegerVector& iso_gene) {
  int K = out.nrow(), T = out.ncol();
  std::vector<double> vals;
  for (int j0 = 0; j0 < T; ) {
    int j1 = j0;
    while (j1 < T && iso_gene[j1] == iso_gene[j0]) j1++;
    int n_iso = j1 - j0;
    // Normalize each row using logsumexp
    for (int k = 0; k < K; k++) {
      vals.assign(n_iso, 0.0);
      bool any_finite = false;
      for (int j = j0; j < j1; j++) {
        vals[j - j0] = out(k, j);
        if (std::isfinite(out(k, j))) any_finite = true;
      }
      if (!any_finite) {
        // Edge case: If all counts are 0
        // Use uniform distribution (no evidence to prefer any isoform)
        for (int j = j0; j < j1; j++) out(k, j) = std::log(1.0 / n_iso);
      } else {
        // Normalize in log-space to avoid underflow
        double norm = logsumexp(vals);
        for (int j = j0; j < j1; j++) out(k, j) = vals[j - j0] - norm;
      }
    }
    j0 = j1;
  }
}

//### f parameter update ####
//' Helper function to update parameter log.f in the VI algorithm
//'
//' @description For given parameters phi, total cell type count, total gene count,
//'      isoform dict distribution and Spatial Transcriptomics data,
//'      update the f parameter
//'
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//' @param isoform.dict List mapping genes to their isoforms,
//'      with length gene
//'
//' @return Updated log.f parameter matrix, with dimension cell type x isoform
//'
//' @noRd
//'
//' @keywords internal
// Updates f in two steps:
// 1. log sum_d count[d, j] * phi[d, j, k], by weighted log-sum-exp over the
//    pixels with a count.
// 2. Normalise within each gene by log-sum-exp, so the isoform ratios of a
//    gene sum to 1 for each cell type. With no counts, the ratios are
//    uniform.
// [[Rcpp::export]]
NumericMatrix f_update_cpp(NumericMatrix log_phi, IntegerVector p,
                           NumericVector x, IntegerVector iso_gene, int n_gene) {
  int K = log_phi.ncol(), T = p.size() - 1;
  check(p[T] == log_phi.nrow() && x.size() == log_phi.nrow(), "log_phi rows / x vs nonzeros");
  //########## CHECK isoform.dict structure ###########
  check_iso_gene(iso_gene, T, n_gene);
  //########## END CHECK ###########
  NumericMatrix out(K, T);
  for (int k = 0; k < K; k++) {
    for (int j = 0; j < T; j++) {
      // Collapses pixel dimension in new.f
      // Computes log (phi_{d n_s k} * count_{d n_s}) for cell type k
      // Output: Matrix with dimension  ct.count (K) x isoform
      out(k, j) = log_wsum_col(log_phi, p, x, j, k);
    }
  }
  normalise_within_genes(out, iso_gene);
  return out;
}

// In vi_iter_iso_cpp, f's per-isoform sum sum_d count * phi is used as is
// when it is at least this. At or above it, phi values that underflowed to 0
// (< 1e-308) are below 1e-58 of the sum and can't change it. Below it, or
// NaN, that column uses the log-space weighted sum (log_wsum_col), so log f
// stays finite wherever the log-space sum is finite.
static const double LINEAR_SUM_FLOOR = 1e-250;

// One VI iteration's phi, gamma, tau and f updates in a single pass over the
// nonzero counts. Gives the same result as phi_update_iso_cpp,
// gamma_update_gene_cpp, tau_update_iso_cpp and f_update_cpp called in that
// order. gamma, tau and f all read the same new phi, so they are summed while
// phi is made. phi comes from its own log-sum-exp, exp(xk - c_max) / sum_exp
// (every exponent <= 0), instead of a second exp(log phi). f's step 1 sum is
// the per-isoform sum that tau collects; see LINEAR_SUM_FLOOR.
// Returns list(log_phi, gamma, tau, log_f).
// [[Rcpp::export]]
List vi_iter_iso_cpp(NumericMatrix gamma, NumericMatrix tau, NumericMatrix log_f,
                     NumericVector alpha, NumericMatrix eta, IntegerVector i,
                     IntegerVector p, NumericVector x, IntegerVector iso_gene) {
  int D = gamma.nrow(), K = gamma.ncol(), G = tau.ncol(), T = log_f.ncol(), nnz = i.size();
  check(tau.nrow() == K && log_f.nrow() == K, "tau / log_f rows vs gamma columns");
  check(alpha.size() == K, "alpha vs gamma columns");
  check(eta.nrow() == K && eta.ncol() == G, "eta vs tau dimensions");
  check(x.size() == nnz, "x vs nonzeros");
  check_counts(i, p, T, D);
  check_iso_gene(iso_gene, T, G);
  NumericMatrix eg = elog_rows(gamma);  // pixel x ct
  NumericMatrix et = elog_rows(tau);    // ct x gene
  NumericMatrix log_phi(nnz, K);
  NumericMatrix iso_sum(K, T);          // sum over pixels of counts * phi
  std::vector<long double> acc_gamma((size_t) D * K, 0.0L);
  std::vector<long double> col(K);
  std::vector<double> xk(K), ek(K);
  for (int j = 0; j < T; j++) {
    int g = iso_gene[j];
    std::fill(col.begin(), col.end(), 0.0L);
    for (int nz = p[j]; nz < p[j + 1]; nz++) {
      int d = i[nz];
      // phi update, as phi_update_iso_cpp
      for (int k = 0; k < K; k++) {
        double lf = log_f(k, j);
        if (!std::isfinite(lf)) lf = R_NegInf;
        xk[k] = (eg(d, k) + et(k, g)) + lf;
      }
      double c_max = xk[0];
      for (int k = 1; k < K; k++) c_max = pmax2(c_max, xk[k]);
      bool neg_inf = (c_max == R_NegInf);
      double sum_exp = 0;
      for (int k = 0; k < K; k++) {
        ek[k] = neg_inf ? 0.0 : std::exp(xk[k] - c_max);
        sum_exp += ek[k];
      }
      double log_norm = neg_inf ? R_NegInf : c_max + std::log(sum_exp);
      for (int k = 0; k < K; k++) {
        log_phi(nz, k) = xk[k] - log_norm;
        // phi = exp(xk - c_max) / sum_exp. When the normaliser is not finite
        // (an all -Inf or NaN entry) use exp(log phi), as the separate
        // updates do, so NaN carries through the same way.
        double ph = std::isfinite(log_norm) ? ek[k] / sum_exp : std::exp(log_phi(nz, k));
        double w = x[nz] * ph;
        acc_gamma[(size_t) k * D + d] += w;
        col[k] += w;
      }
    }
    for (int k = 0; k < K; k++) iso_sum(k, j) = (double) col[k];
  }

  // gamma: alpha + rowSums(counts * phi[,,k])
  NumericMatrix new_gamma(D, K);
  for (int k = 0; k < K; k++)
    for (int d = 0; d < D; d++)
      new_gamma(d, k) = alpha[k] + (double) acc_gamma[(size_t) k * D + d];

  // tau: eta + per-gene sums of the per-isoform sums
  NumericMatrix new_tau(K, G);
  for (int k = 0; k < K; k++) {
    std::vector<long double> s(G, 0.0L);
    for (int j = 0; j < T; j++) s[iso_gene[j]] += iso_sum(k, j);
    for (int g = 0; g < G; g++) new_tau(k, g) = eta(k, g) + (double) s[g];
  }

  // f: log of the per-isoform sums, then normalised within each gene
  NumericMatrix new_log_f(K, T);
  for (int k = 0; k < K; k++)
    for (int j = 0; j < T; j++) {
      double s = iso_sum(k, j);
      new_log_f(k, j) = (s >= LINEAR_SUM_FLOOR) ? std::log(s) : log_wsum_col(log_phi, p, x, j, k);
    }
  normalise_within_genes(new_log_f, iso_gene);

  return List::create(_["log_phi"] = log_phi, _["gamma"] = new_gamma,
                      _["tau"] = new_tau, _["log_f"] = new_log_f);
}

//### Term 3 ####
//' Helper function to calculate third term of the ELBO: E[log p(z|theta)]
//'
//' @description For given gamma, phi, total cell type counts, total gene counts,
//' and Spatial Transcriptomics data, calculate third term of the ELBO: E[log p(z|theta)]
//' @param gamma.p Variational Inference parameter gamma matrix,
//'      with dimension pixel x cell type
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//'
//' @return Calculated third term E[log p(z|theta)]
//'
//' @noRd
//'
//' @keywords internal
//### Term 4 ####
//' Helper function to calculate fourth term of the ELBO: E[log p(w|z,beta)]
//'
//' @description For given tau, phi, total cell type, total pixel, total gene count
//' and isoform dict calculate fourth term of the ELBO: E[log p(w|z,beta)]
//'
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param tau.p Variational Inference parameter tau matrix,
//'      with dimension cell type x gene
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//' @param isoform.dict List mapping genes to their isoforms,
//'      with length gene
//'
//' @return Calculated fourth term E[log p(w|z,beta)]
//'
//' @noRd
//'
//' @keywords internal
//### Term 6 ####
//' Helper function to calculate sixth term of the ELBO: E[log q(z)]
//'
//' @description For given phi, total pixel count, total cell type count, total
//' gene count and Spatial Transcriptomics data, calculate sixth term of the
//' ELBO: E[log q(z)]
//'
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param gene.count total gene count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//'
//' @return Calculated sixth term E[log q(z)]
//'
//' @noRd
//'
//' @keywords internal
//### Term 8 ####
//' Helper function to calculate eighth term of the ELBO: E[log p(i|z,w,f)]
//'
//' @description For given phi, f, total pixel count, total cell type count,
//'      and Spatial Transcriptomics data, calculate eighth term of the
//'      ELBO: E[log p(i|z,w,f)]
//'
//' @param log.phi.p Variational Inference parameter 3-dimensional log.phi array,
//'      with dimension pixel x isoform x cell type, where isoforms are indexed
//'      globally across all genes (flattened representation)
//' @param log.f.p Variational Inference parameter 2-dimensional log.f array,
//'      with dimension cell type x isoform
//' @param pixel.count total pixel count
//' @param ct.count total cell type count
//' @param count.data Spatial Transcriptomics data matrix,
//'      with dimension pixel x isoform
//'
//' @return Calculated eighth term E[log p(i|z,w,f)]
//'
//' @noRd
//'
//' @keywords internal
// The ELBO terms that involve phi: t3, t4, t6 and t8. The other terms (t1,
// t2, t5 and t7) do not use phi and are calculated in R. t8 is NaN when log f
// has NaN or +Inf.
// [[Rcpp::export]]
NumericVector elbo_phi_terms_iso_cpp(NumericMatrix gamma, NumericMatrix tau,
                                     NumericMatrix log_f, NumericMatrix log_phi,
                                     IntegerVector i, IntegerVector p,
                                     NumericVector x, IntegerVector iso_gene) {
  int K = gamma.ncol(), G = tau.ncol(), T = log_f.ncol();
  check(tau.nrow() == K && log_f.nrow() == K && log_phi.ncol() == K,
        "tau / log_f rows, log_phi columns vs gamma columns");
  check(log_phi.nrow() == i.size() && x.size() == i.size(), "log_phi rows / x vs nonzeros");
  check_counts(i, p, T, gamma.nrow());
  //########## CHECK isoform.dict structure ###########
  check_iso_gene(iso_gene, T, G);
  //########## END CHECK ###########
  // Computes digamma(gamma_{dk}) - digamma(sum_{j = 1}^K gamma_{dj})
  // Output: Matrix with dimension pixel.count (D) x ct.count (K)
  NumericMatrix eg = elog_rows(gamma);
  // E[log p(w|z,beta)]
  // Computes digamma(tau_{kn}) - digamma(sum_{j = 1}^N tau_{kj})
  // Output: Matrix with dimension gene.count (N) x ct.count (K)
  NumericMatrix et = elog_rows(tau);

  // E[log p(i|z,w,f)]
  // ============================================
  // VALIDATION: Check log.f.p is valid
  // ============================================
  bool bad_f = false;
  for (int n = 0; n < log_f.size(); n++)
    if (std::isnan(log_f[n]) || log_f[n] == R_PosInf) bad_f = true;
  // ============================================

  long double t3 = 0, t6 = 0, t8 = 0;
  for (int j = 0; j < T; j++) {
    for (int nz = p[j]; nz < p[j + 1]; nz++) {
      // Sums over all cell types (i.e. sum_{k = 1}^K)
      for (int k = 0; k < K; k++) {
        double lp = log_phi(nz, k);
        double ph = std::exp(lp);
        // Computes: phi_{d n_s k} * count_{d n_s} for cell type k
        // Output: Matrix with dimension pixel.count (D) x total.isoforms
        t3 += x[nz] * ph * eg(i[nz], k);
        // E[log q(z)]
        // Computes phi_{d n_s k} * log(phi_{d n_s k})
        // Computes: phi_{d n_s k} * log(phi_{d n_s k} * count_{d n_s}
        double plogp = ph * lp;                       // 0 * -Inf = NaN when phi = 0;
        if (!std::isnan(plogp)) t6 += plogp * x[nz];  // phi * log(phi) is 0 there
        // Computes: phi_{d n_s k} * log_kn (n_s) * count_{d n_s}
        t8 += (ph * log_f(k, j)) * x[nz];
      }
    }
  }
  // Sums across all genes (N) for phi * a * count.data
  // Output: Value
  // Collapses pixel dimension in new.phi
  // Output: Matrix with dimension gene.count (N) x ct.count (K)
  NumericMatrix iso = collapse_pixels(log_phi, p, x, K);  // K x isoform
  long double t4 = 0;
  for (int k = 0; k < K; k++) {
    std::vector<long double> s(G, 0.0L);
    // Sums over all genes (i.e. sum_{n = 1}^N)
    // Computes phi_{dn_s k} * count_{dn_s}
    // Output: Matrix with dimension pixel.count (D) x transcript (T_n)
    for (int j = 0; j < T; j++) s[iso_gene[j]] += iso(k, j);
    for (int g = 0; g < G; g++) t4 += (double) s[g] * et(k, g);
  }
  return NumericVector::create(_["t3"] = (double) t3, _["t4"] = (double) t4,
                               _["t6"] = (double) t6,
                               _["t8"] = bad_f ? R_NaN : (double) t8);
}
