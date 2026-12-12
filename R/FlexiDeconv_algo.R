#' Helper function to calculate the ELBO
#'
#' @description For given reference, gamma, tau, alpha, phi parameter values, as well
#' as cell type counts, pixel counts, gene counts and the spatial transcriptomics
#' data, calculate the ELBO
#'
#' @param ref.p reference matrix, with dimension cell type x gene
#' @param gamma.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param tau.p Variational Inference parameter tau matrix,
#'      with dimension cell type x gene
#' @param alpha.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param log.phi.p Variational Inference parameter log.phi matrix,
#'      with dimension nonzero count x cell type
#' @param ct.count total cell type count
#' @param pixel.count total pixel count
#' @param count.data Spatial Transcriptomics data matrix, with dimension pixel x gene
#'
#' @return ELBO value for current parameter set
#'
#' @noRd
#'
#' @keywords internal

# Rcpp (src/vi_gene.cpp)
# Was: computed t3, t4 and t6 in R from the full pixel x gene x cell type
# phi array.
# Now: computes t3, t4 and t6 in C++, from log.phi held only at the nonzero
# counts of count.data.
ELBO <- function(ref.p, gamma.p, tau.p, alpha.p, log.phi.p, ct.count,
                 pixel.count, count.data) {
  start_time <- proc.time()
  term1 <- t1(ref.p, ct.count, tau.p)
  term2 <- t2(alpha.p, gamma.p, pixel.count)
  phi.terms <- elbo_phi_terms_gene_cpp(gamma.p, tau.p, log.phi.p, count.data@i,
                                       count.data@p, count.data@x)
  term3 <- phi.terms[["t3"]]
  term4 <- phi.terms[["t4"]]
  term5 <- t5(pixel.count, gamma.p)
  term6 <- phi.terms[["t6"]]
  term7 <- t7(ct.count, tau.p)
  gc()
  #print(paste("ELBO took:", (proc.time() - start_time)[3], "seconds"))
  term1 + term2 + term3 + term4 - term5 - term6 - term7
}

#' Helper function to calculate first term of the ELBO: E[p(beta)])
#'
#' @description For given reference, tau, cell type counts, calculate first
#' term of the ELBO: E[p(beta)])
#'
#' @param ref.p reference matrix, with dimension cell type x gene
#' @param tau.p Variational Inference parameter tau matrix,
#'      with dimension cell type x gene
#' @param ct.count total cell type count
#'
#' @return Calculated first term E[p(beta)]
#'
#' @noRd

# Unchanged
t1 <- function(ref.p, ct.count, tau.p) {
  # E[p(beta)]
  val <- 0
  for (i in 1:ct.count) {
    val <- val + lgamma(sum(ref.p[i,])) - sum(lgamma(ref.p[i,]))
    tau.row <- tau.p[i,]
    tau.vec <- digamma(tau.row) - digamma(sum(tau.row))
    val <- val + (ref.p[i,] - 1) %*% tau.vec
  }
  val
}

#' Helper function to calculate second term of the ELBO: E[log p(theta|alpha)]
#'
#' @description For given gamma, alpha, total pixel counts, calculate second
#' term of the ELBO: E[log p(theta|alpha)]
#'
#' @param gamma.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param alpha.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param pixel.count total pixel count
#'
#' @return Calculated second term E[log p(theta|alpha)]
#'
#' @noRd
#'
#' @keywords internal

# Vectorised (Standalone)
# Was: looped over pixels accumulating (alpha.p - 1) %*% gamma.vec[i,] for
# each pixel row.
# Now: sums (alpha.p-1) . gamma.vec[i,] over pixels as (alpha.p-1) .
# colSums(gamma.vec). Replaces the loop with one colSums() call.
t2 <- function(alpha.p, gamma.p, pixel.count) {
  # E[log p(theta|alpha)]
  val <- pixel.count * (lgamma(sum(alpha.p)) - sum(lgamma(alpha.p)))
  gamma.digamma <- digamma(gamma.p) - digamma(rowSums(gamma.p))  # pixel x ct
  val <- val + sum((alpha.p - 1) * colSums(gamma.digamma))
  val
}

#' Helper function to calculate fifth term of the ELBO: E[log q(theta)]
#'
#' @description For given gamma and total pixel count,
#' calculate fifth term of the ELBO: E[log q(theta)]
#'
#' @param gamma.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param pixel.count total pixel count
#'
#' @return Calculated fifth term E[log q(theta)]
#'
#' @noRd
#'
#' @keywords internal

# Vectorised (Standalone)
# Was: looped over pixels accumulating lgamma(sum(gamma.p[i,])) -
# sum(lgamma(gamma.p[i,])) plus a dot-product term for each pixel row.
# Now: computes the lgamma/digamma terms across the whole gamma matrix at
# once with rowSums(). Replaces the per-row loop with two sum() calls.
t5 <- function(pixel.count, gamma.p) {
  # E[log q(theta)]
  row.sums <- rowSums(gamma.p)
  val <- sum(lgamma(row.sums)) - sum(lgamma(gamma.p))
  gamma.vec2 <- digamma(gamma.p) - digamma(row.sums)   # pixel x ct, recycled
  val <- val + sum((gamma.p - 1) * gamma.vec2)
  val
}

#' Helper function to calculate seventh term of the ELBO: E[log q(beta)]
#'
#' @description For tau and total cell type count, calculate seventh term of the
#' ELBO: E[log q(beta)]
#'
#' @param tau.p Variational Inference parameter tau matrix,
#'      with dimension cell type x gene
#' @param ct.count total cell type count
#'
#' @return Calculated seventh term E[log q(beta)]
#'
#' @noRd
#'
#' @keywords internal

# Unchanged
t7 <- function(ct.count, tau.p) {
  # E[log q(beta)]
  val <- 0
  for (i in 1:ct.count) {
    val <- val + lgamma(sum(tau.p[i,])) - sum(lgamma(tau.p[i,]))
    tau.vec1 <- tau.p[i,] - 1
    tau.vec2 <- digamma(tau.p[i,]) - digamma(sum(tau.p[i,]))
    val <- val + tau.vec1 %*% tau.vec2
  }
  val
}

#' Run FlexiDeconv algorithm for cell type deconvolution
#'
#' @description Given the Spatial Transcriptomics data (pixel x gene) and
#' reference (cell type x gene), as well as prior constant for the reference, run
#' FlexiDeconv algorithm to obtain:
#' 1. Cell type proportion per pixel
#' 2. Estimated gene expression profile for each cell type
#'
#' @param spatial pixel x gene matrix representing Spatial Transcriptomics data
#' @param reference cell type x gene matrix representing reference, row sum should be 1
#' @param prior_const vector of length = total number of provided cell type in the reference,
#'      representing weight assigned to each cell type.
#' @param verbose (default: TRUE)
#' @param iter_print_freq (default: 50)
#'
#' @return A list containing estimated cell type proportion per pixel and estimated
#' gene expression profile for each cell type
#'
#' @examples
#'
#' data(mouseHypothalamus)
#' new_reference <- appendPlaceholder(mouseHypothalamus$reference, numPlaceholder=1)
#' prior_const = c(rep(5, 8), 0.1)
#' output = runFlexiDeconv(as.matrix(mouseHypothalamus$spatial),
#' new_reference,
#' prior_const)
#'
#' @export




runFlexiDeconv <- function(spatial, reference, prior_const,
                            verbose = T, iter_print_freq = 50) {

  ## retrieve important statistics about the data
  pixel_num = dim(spatial)[1]
  gene_num = dim(spatial)[2]
  cell_types = rownames(reference)
  medium_molecule_count = median(Matrix::rowSums(spatial))

  prior_const_matrix = matrix(prior_const, nrow = dim(reference)[1],
                              ncol = dim(reference)[2], byrow = FALSE)
  prior_const_scaled = prior_const_matrix * medium_molecule_count * pixel_num/length(cell_types)
  ref_prior = reference*prior_const_scaled

  counts <- Matrix::drop0(methods::as(methods::as(spatial, "CsparseMatrix"), "generalMatrix"))
  nz_i <- counts@i
  nz_p <- counts@p
  nz_x <- counts@x

  alpha.vi <- bayess::rdirichlet(n = 1, par = rep(5, length(cell_types)))[1,] * 50
  if (verbose) {
    message("Length of vector alpha: ", length(alpha.vi))
  }


  # gamma is pixel x cell type
  gamma <- length(cell_types) * bayess::rdirichlet(n = pixel_num, par = rep(30, length(cell_types)))
  if (verbose) {
    message("Parameter gamma: ", nrow(gamma), " pixels x ", ncol(gamma), " cell types")
  }

  # phi is pixel x gene x cell type
  phi <- array(0, dim = c(pixel_num, gene_num, length(cell_types)))
  for (i in 1:pixel_num) {
    phi[i,,] = bayess::rdirichlet(n = gene_num, par = rep(30, length(cell_types)))
  }
  if (verbose) {
    message("Parameter phi: ",dim(phi)[1], " pixels x ",dim(phi)[2], " genes x ",
          dim(phi)[3], " cell types")
  }
  nz_rows <- nz_i + 1
  nz_cols <- rep(seq_len(gene_num), diff(nz_p))
  log.phi.nz <- vapply(seq_along(cell_types),
                       function(k) log(phi[cbind(nz_rows, nz_cols, k)]),
                       numeric(length(nz_i)))
  log.phi.nz[!is.finite(log.phi.nz)] <- -Inf
  rm(phi)

  # tau is cell type x gene
  tau <- length(cell_types) * bayess::rdirichlet(n = length(cell_types), par = rep(10, gene_num))
  if (verbose) {
    message("Parameter tau: ", nrow(tau), " cell types x ", ncol(tau), " genes")
  }

  ELBOs <- c(ELBO(ref_prior, gamma, tau, alpha.vi, log.phi.nz, length(cell_types),
                  pixel_num, counts))
  iter <- 1
  while (TRUE) {

    gamma.for.phi <- gamma
    tau.for.phi <- tau
    log.phi.nz <- phi_update_gene_cpp(gamma, tau, nz_i, nz_p)
    gamma <- gamma_update_gene_cpp(alpha.vi, log.phi.nz, nz_i, nz_p, nz_x, pixel_num)
    tau <- tau_update_gene_cpp(ref_prior, log.phi.nz, nz_p, nz_x)
    alpha.vi <- alpha_update_cpp(alpha.vi, gamma)
    iter <- iter + 1

    if (iter%%iter_print_freq != 0) {
      next
    }

    ELBOs <- c(ELBOs, ELBO(ref_prior, gamma, tau, alpha.vi, log.phi.nz, length(cell_types),
                           pixel_num, counts))
    if (verbose) {
      message("Iteration: ", iter,". Curr ELBO: ",ELBOs[length(ELBOs)])
    }
    if (ELBOs[length(ELBOs)] - ELBOs[length(ELBOs) - 1] <= 0.0001) {
      break
    }
  }

  phi <- full_phi_gene_cpp(gamma.for.phi, tau.for.phi)

  rownames(gamma) = rownames(spatial)
  colnames(gamma) = rownames(reference)
  dimnames(phi) <- list(
    Pixel = rownames(spatial),  # Label for the first dimension (pixels)
    Gene = colnames(spatial),    # Label for the second dimension (genes)
    CellType = rownames(reference)               # Label for the third dimension (cell types)
  )
  rownames(tau) = rownames(reference)
  colnames(tau) = colnames(reference)

  output = list(ELBO = ELBOs, reference = reference, alpha = alpha.vi, gamma = gamma,
                phi = phi, tau = tau, total_iter = iter)
  return(output)
}

