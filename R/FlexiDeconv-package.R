#' @useDynLib FlexiDeconv, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats cor median quantile setNames
#' @importFrom grDevices colorRampPalette rainbow
#' @importFrom utils globalVariables
NULL

# Column names used inside ggplot2::aes()
globalVariables(c("x", "y", "type", "Row.names", "Pixel.Groups",
                 "cell_type", "gene_count"))
