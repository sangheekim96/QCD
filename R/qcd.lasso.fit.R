#' Solve LASSO-penalized quantile regression via accurate coordinate descent
#'
#' Computes the accurate \eqn{\ell_1}-penalized quantile regression estimate for a
#' single regularization parameter \code{lambda} using pathwise coordinate descent.
#'
#' @param x An \code{n x p} numeric design matrix.
#' @param y A numeric response vector of length \code{n}.
#' @param tau Quantile level in \code{(0, 1)}.
#' @param lambda A single non-negative regularization parameter.
#' @param thresh Convergence tolerance for coordinate descent (default \code{1e-6}).
#' @param maxit Maximum number of coordinate descent iterations (default \code{100000}).
#' @param warm Optional numeric vector of length \code{p} used to initialize
#'   \code{beta} (e.g., from a previous \code{lambda} in \code{qcd.path}).
#'   Defaults to \code{NULL} (zero initialization).
#'
#' @return An object of class \code{"qcdlassofit"} containing:
#' \item{beta}{Numeric vector of length \code{p} of estimated coefficients.}
#' \item{df}{Number of nonzero coefficients.}
#' \item{lambda}{The \code{lambda} value used.}
#' \item{it}{Number of coordinate descent iterations performed.}
#'
#' @useDynLib QCD, .registration = TRUE
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 30; p <- 30
#' x <- matrix(rnorm(n * p), nrow = n, ncol = p)
#' x <- sweep(x, 2, sqrt(colMeans(x^2)), "/")
#' b <- c(1, -1, rep(0, p - 2))
#' y <- as.vector(x %*% b + rnorm(n))
#'
#' fit <- qcd.lasso.fit(x = x, y = y, tau = 0.5, lambda = 0.1,
#'                      thresh = 1e-6, maxit = 100)
qcd.lasso.fit <- function(x, y, tau, lambda,
                          thresh = 1e-6,
                          maxit = 100000L,
                          warm = NULL) {

  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.double(x)) storage.mode(x) <- "double"

  nobs  <- nrow(x)
  nvars <- ncol(x)

  if (is.null(warm)) {
    beta <- double(nvars)
  } else {
    if (length(warm) != nvars) stop("'warm' must have length equal to ncol(x).")
    beta <- as.double(warm)
  }

  lasso_fit <- .Fortran("qcdwarm_qselect",
                        x      = x,
                        y      = as.double(y),
                        n      = as.integer(nobs),
                        p      = as.integer(nvars),
                        tau    = as.double(tau),
                        lambda = as.double(lambda),
                        b0     = beta,
                        bhat   = double(nvars),
                        it     = integer(1L))

  bhat <- lasso_fit$bhat
  out <- list(
    beta   = bhat,
    df     = sum(bhat != 0),
    lambda = lasso_fit$lambda,
    it     = lasso_fit$it
  )

  class(out) <- "qcdlassofit"
  out
}
