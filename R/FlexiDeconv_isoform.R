#' Helper function to calculate the ELBO of the isoform-level model
#'
#' @description For given reference, gamma, tau, alpha, f, phi parameter values, as well
#' as cell type counts, pixel counts, the gene of each isoform and the spatial
#' transcriptomics data, calculate the ELBO
#'
#' @param ref.p reference matrix, with dimension cell type x gene
#' @param gamma.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param tau.p Variational Inference parameter tau matrix,
#'      with dimension cell type x gene
#' @param alpha.p Variational Inference parameter gamma matrix,
#'      with dimension pixel x cell type
#' @param log.f.p Variational Inference parameter log.f matrix,
#'      with dimension cell type x isoform
#' @param log.phi.p Variational Inference parameter log.phi matrix,
#'      with dimension nonzero count x cell type
#' @param ct.count total cell type count
#' @param pixel.count total pixel count
#' @param count.data Spatial Transcriptomics data matrix, with dimension pixel x isoform
#' @param iso.gene gene of each isoform (0-based), length = total isoform count
#'
#' @return ELBO value for current parameter set
#'
#' @noRd
#'
#' @keywords internal

# Rcpp (src/vi_isoform.cpp)
# Computes t3, t4, t6 and t8 in C++, from log.phi held only at the nonzero
# counts of count.data.
ELBO.isoform <- function(ref.p, gamma.p, tau.p, alpha.p, log.f.p, log.phi.p,
                         ct.count, pixel.count, count.data, iso.gene) {
  phi.terms <- elbo_phi_terms_iso_cpp(gamma.p, tau.p, log.f.p, log.phi.p,
                                      count.data@i, count.data@p, count.data@x,
                                      iso.gene)
  term1 <- t1(ref.p, ct.count, tau.p)
  term2 <- t2(alpha.p, gamma.p, pixel.count)
  term3 <- phi.terms[["t3"]]
  term4 <- phi.terms[["t4"]]
  term5 <- t5(pixel.count, gamma.p)
  term6 <- phi.terms[["t6"]]
  term7 <- t7(ct.count, tau.p)
  term8 <- phi.terms[["t8"]]
  term1 + term2 + term3 + term4 + term8 - term5 - term6 - term7
}



#' Run FlexiDeconv algorithm at isoform level for cell type deconvolution
#'
#' @description Given the Spatial Transcriptomics data (pixel x isoform),
#' reference (cell type x gene) and the isoforms of each gene, as well as prior
#' constant for the reference, run FlexiDeconv algorithm to obtain:
#' 1. Cell type proportion per pixel
#' 2. Estimated gene expression profile for each cell type
#' 3. Estimated isoform proportions within each gene for each cell type
#'
#' @param spatial pixel x isoform matrix representing Spatial Transcriptomics data,
#'      columns in the same order as the isoforms in isoform_dict
#' @param reference cell type x gene matrix representing reference, row sum should be 1
#' @param isoform_dict named list with one element per gene (in the same order as
#'      the columns of reference), each a vector of the isoform names of that gene
#' @param prior_const vector of length = total number of provided cell type in the reference,
#'      representing weight assigned to each cell type.
#' @param verbose (default: TRUE)
#' @param iter_print_freq (default: 50)
#'
#' @return A list containing estimated cell type proportion per pixel, estimated
#' gene expression profile for each cell type and estimated isoform proportions
#' (f, cell type x isoform)
#'
#' @export




runFlexiDeconvIsoform <- function(spatial, reference, isoform_dict, prior_const,
                                  verbose = T, iter_print_freq = 50) {

  ## retrieve important statistics about the data
  pixel_num = dim(spatial)[1]
  gene_num = dim(reference)[2]
  isoform_num = dim(spatial)[2]
  cell_types = rownames(reference)
  genes = colnames(reference)

  # Dict values are full transcript names (e.g. "Apoe-206"), matching colnames(spatial)
  if (!identical(names(isoform_dict), genes)) {
    stop("names(isoform_dict) are not the same as colnames(reference), in the same order")
  }
  isoform_vec <- unlist(isoform_dict, use.names = FALSE)
  if (!identical(colnames(spatial), isoform_vec)) {
    stop("colnames(spatial) are not in isoform_dict order")
  }
  zero_isoforms <- colnames(spatial)[Matrix::colSums(spatial) == 0]
  if (length(zero_isoforms) > 0) {
    stop("these isoforms have zero counts in every pixel; remove them from the spatial data and isoform_dict first: ",
         paste(zero_isoforms, collapse = ", "))
  }

  medium_molecule_count = median(Matrix::rowSums(spatial))

  prior_const_matrix = matrix(prior_const, nrow = dim(reference)[1],
                              ncol = dim(reference)[2], byrow = FALSE)
  prior_const_scaled = prior_const_matrix * medium_molecule_count * pixel_num/length(cell_types)
  ref_prior = reference*prior_const_scaled

  counts <- Matrix::drop0(methods::as(methods::as(spatial, "CsparseMatrix"), "generalMatrix"))
  nz_i <- counts@i
  nz_p <- counts@p
  nz_x <- counts@x
  iso_gene <- rep(seq_len(gene_num), lengths(isoform_dict)) - 1L

  alpha.vi <- bayess::rdirichlet(n = 1, par = rep(5, length(cell_types)))[1,] * 50
  if (verbose) {
    message("Length of vector alpha: ", length(alpha.vi))
  }


  # gamma is pixel x cell type
  gamma <- length(cell_types) * bayess::rdirichlet(n = pixel_num, par = rep(30, length(cell_types)))
  if (verbose) {
    message("Parameter gamma: ", nrow(gamma), " pixels x ", ncol(gamma), " cell types")
  }

  # phi is pixel x isoform x cell type
  phi <- array(0, dim = c(pixel_num, isoform_num, length(cell_types)))
  for (i in 1:pixel_num) {
    phi[i,,] = bayess::rdirichlet(n = isoform_num, par = rep(30, length(cell_types)))
  }
  if (verbose) {
    message("Parameter phi: ",dim(phi)[1], " pixels x ",dim(phi)[2], " isoforms x ",
          dim(phi)[3], " cell types")
  }
  nz_rows <- nz_i + 1
  nz_cols <- rep(seq_len(isoform_num), diff(nz_p))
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

  # f is cell type x isoform
  f <- matrix(0, nrow = length(cell_types), ncol = isoform_num)
  rownames(f) = cell_types
  colnames(f) = isoform_vec
  for (i in 1:length(cell_types)) {
    for (j in 1:gene_num) {
      curr_gene_isoform = isoform_dict[[genes[j]]]
      f[cell_types[i], curr_gene_isoform] = bayess::rdirichlet(n = 1,
                                                               par = rep(1, length(curr_gene_isoform)))[1,]
    }
  }
  if (verbose) {
    message("Parameter f: ", nrow(f), " cell types x ", ncol(f), " isoforms")
  }
  log.f = log(f)
  log.f[!is.finite(log.f)] = -Inf

  ELBOs <- c(ELBO.isoform(ref_prior, gamma, tau, alpha.vi, log.f, log.phi.nz,
                          length(cell_types), pixel_num, counts, iso_gene))
  iter <- 1
  while (TRUE) {

    gamma.for.phi <- gamma
    tau.for.phi <- tau
    log.f.for.phi <- log.f
    # phi, gamma, tau and f updates in one pass (see vi_iter_iso_cpp)
    it <- vi_iter_iso_cpp(gamma, tau, log.f, alpha.vi, ref_prior, nz_i, nz_p, nz_x, iso_gene)
    log.phi.nz <- it$log_phi
    gamma <- it$gamma
    tau <- it$tau
    log.f <- it$log_f
    alpha.vi <- alpha_update_cpp(alpha.vi, gamma)
    iter <- iter + 1

    if (iter%%iter_print_freq != 0) {
      next
    }

    ELBOs <- c(ELBOs, ELBO.isoform(ref_prior, gamma, tau, alpha.vi, log.f, log.phi.nz,
                                   length(cell_types), pixel_num, counts, iso_gene))
    if (verbose) {
      message("Iteration: ", iter,". Curr ELBO: ",ELBOs[length(ELBOs)])
    }
    if (ELBOs[length(ELBOs)] - ELBOs[length(ELBOs) - 1] <= 0.0001) {
      break
    }
  }

  phi <- full_phi_iso_cpp(gamma.for.phi, tau.for.phi, log.f.for.phi, iso_gene)
  f = exp(log.f)

  rownames(gamma) = rownames(spatial)
  colnames(gamma) = rownames(reference)
  dimnames(phi) <- list(
    Pixel = rownames(spatial),  # Label for the first dimension (pixels)
    Isoform = colnames(spatial),    # Label for the second dimension (isoforms)
    CellType = rownames(reference)               # Label for the third dimension (cell types)
  )
  rownames(tau) = rownames(reference)
  colnames(tau) = colnames(reference)
  rownames(f) = rownames(reference)
  colnames(f) = colnames(spatial)

  output = list(ELBO = ELBOs, reference = reference, alpha = alpha.vi, gamma = gamma,
                phi = phi, tau = tau, f = f, total_iter = iter)
  return(output)
}
