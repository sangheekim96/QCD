#' Generate Peng and Wang (2015) simulation data
#'
#' Generates high-dimensional heteroskedastic simulation data following the
#' setup of Peng and Wang (2015), with optional normal or skewed Student's t
#' error distributions.
#'
#' @param n Number of observations.
#' @param p Number of predictor variables (must be at least 20).
#' @param signal Signal strength of the active true coefficients at indices
#'   \code{c(6, 12, 15, 20)}. Default is \code{1}.
#' @param tau Quantile level between 0 and 1. Default is \code{0.5}.
#' @param autocorrelation Autocorrelation parameter between 0 and 1 for the
#'   AR(1) predictor covariance matrix. Default is \code{0.5}.
#' @param errordist Error distribution: \code{"normal"} for standard normal
#'   errors or \code{"skewt"} for skewed Student's t errors. Default is
#'   \code{"normal"}.
#' @param gamma Skewness parameter for the skewed Student's t distribution
#'   (used only when \code{errordist = "skewt"}). Default is \code{4}.
#' @param df Degrees of freedom for the skewed Student's t distribution
#'   (used only when \code{errordist = "skewt"}). Default is \code{2}.
#'
#' @return A list containing:
#' \describe{
#'   \item{Y}{Numeric response vector of length \code{n}.}
#'   \item{X}{Numeric design matrix of dimension \code{n} x \code{p}.}
#'   \item{true_beta}{Numeric true coefficient vector of length \code{p} at quantile \code{tau}.}
#' }
#' @import mvtnorm
#' @import skewt
#' @export
#'
#' @examples
#' set.seed(1)
#' # Standard normal errors
#' data_norm <- generate.data(n = 150, p = 150, signal = 1,
#'                            tau = 0.5, autocorrelation = 0.5,
#'                            errordist = "normal")
#'
#' # Skewed-t errors
#' data_skt <- generate.data(n = 150, p = 150, signal = 1,
#'                           tau = 0.9, autocorrelation = 0.5,
#'                           errordist = "skewt", gamma = 4, df = 2)
#'
generate.data <- function(n, p, signal = 1,
                          tau = 0.5, autocorrelation = 0.5,
                          errordist = c('normal', 'skewt'),
                          gamma = 4, df = 2) {

  errordist <- match.arg(errordist)

  indx <- c(6, 12, 15, 20) # active indices
  Sigma <- autocorrelation^abs(outer(1:p, 1:p, '-'))
  X_tilde <- rmvnorm(n, mean = rep(0, p), sigma = Sigma)
  X <- X_tilde
  X[, 1] <- stats::pnorm(X_tilde[, 1]) # transform only the first column via standard normal CDF

  # Define error distribution
  if (errordist == 'normal') {
    epsilon <- stats::rnorm(n)
    error_tau_quant <- stats::qnorm(tau)
  } else if (errordist == 'skewt') {
    epsilon <- skewt::rskt(n, df = df, gamma = gamma)
    error_tau_quant <- skewt::qskt(tau, df = df, gamma = gamma)
  }

  Y <- rowSums(X[, indx]) * signal + 0.7 * X[, 1] * epsilon

  # Oracle beta vector
  true_beta <- rep(0, p)
  true_beta[indx] <- signal
  true_beta[1] <- 0.7 * error_tau_quant

  return(list(Y = Y, X = X, true_beta = true_beta))
}
