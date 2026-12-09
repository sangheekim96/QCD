#' Solve penalized quantile regression along a regularization path via QCD
#'
#' Computes the regularization path for \eqn{\ell_1}-, SCAD-, or MCP-penalized
#' quantile regression over a decreasing grid of \code{lambda} values using
#' pathwise coordinate descent with optional random perturbation (nudge).
#'
#' @param x An \code{n x p} numeric design matrix.
#' @param y A numeric response vector of length \code{n}.
#' @param tau Quantile level in \code{(0, 1)}.
#' @param funname Penalty type: one of \code{"LASSO"}, \code{"SCAD"}, or \code{"MCP"}.
#' @param a Concavity parameter for SCAD (\code{a > 2}) or MCP (\code{a > 1});
#'   ignored for \code{"LASSO"} (default \code{2.2}).
#' @param lambda Optional numeric vector of non-negative regularization parameters.
#'   Sorted in decreasing order internally. If \code{NULL}, a log-spaced grid of
#'   length \code{nlambda} is generated automatically.
#' @param nlambda Number of \code{lambda} values to generate when \code{lambda = NULL}
#'   (default \code{30}).
#' @param lambda.min.ratio Ratio of smallest to largest \code{lambda} when
#'   \code{lambda = NULL} (default \code{1e-2} if \code{n < p}, \code{1e-4} otherwise).
#' @param nudge Logical; if \code{TRUE}, adds Gaussian perturbation to the warm start
#'   between consecutive \code{lambda} values (default \code{FALSE}). Call
#'   \code{set.seed()} beforehand for reproducibility.
#' @param nudgesd Standard deviation of the Gaussian nudge when \code{nudge = TRUE}
#'   (default \code{0.01}).
#' @param standardize Logical; if \code{TRUE}, scales columns of \code{x} to have
#'   unit root-mean-square norm (default \code{FALSE}).
#' @param thresh Convergence tolerance for coordinate descent (default \code{1e-6}).
#' @param maxit Maximum number of coordinate descent iterations per \code{lambda}
#'   (default \code{100000}).
#' @param verbose Logical; if \code{TRUE}, prints \code{log2(lambda)} at each step
#'   (default \code{FALSE}).
#'
#' @return An object of class \code{"qcdpath"} containing:
#' \item{beta}{A \code{p x length(lambda)} numeric matrix of estimated coefficients.}
#' \item{df}{Integer vector of nonzero coefficient counts for each \code{lambda}.}
#' \item{dim}{Dimensions of the coefficient matrix \code{beta}.}
#' \item{lambda}{The decreasing sequence of \code{lambda} values used.}
#' \item{nobs}{Number of observations \code{n}.}
#'
#' @importFrom stats rnorm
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
#' lambda <- 2^seq(2, -6, by = -0.2)
#'
#' fit_warm <- qcd.path(x = x, y = y, tau = 0.5, funname = "LASSO",
#'                      lambda = lambda, nudge = FALSE, thresh = 1e-6, maxit = 10000)
#'
#' set.seed(1)
#' fit_nudge <- qcd.path(x = x, y = y, tau = 0.5, funname = "LASSO",
#'                       lambda = lambda, nudge = TRUE, nudgesd = 0.01,
#'                       thresh = 1e-6, maxit = 10000)
qcd.path <- function(x, y, tau,
                     funname = c("LASSO", "SCAD", "MCP"),
                     a = 2.2,
                     lambda = NULL,
                     nlambda = 30L,
                     lambda.min.ratio = ifelse(nobs < nvars, 1e-2, 1e-4),
                     nudge = FALSE,
                     nudgesd = 0.01,
                     standardize = FALSE,
                     thresh = 1e-6,
                     maxit = 100000L,
                     verbose = FALSE) {

  funname <- match.arg(funname)

  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.double(x)) storage.mode(x) <- "double"
  y <- as.double(y)

  np <- dim(x)
  if (is.null(np) || np[2L] <= 1L) {
    stop("'x' must be a matrix with 2 or more columns.")
  }

  nobs  <- as.integer(np[1L])
  nvars <- as.integer(np[2L])

  vnames <- colnames(x)
  if (is.null(vnames)) {
    vnames <- paste0("V", seq_len(nvars))
  }

  if (funname %in% c("SCAD", "MCP") && is.null(a)) {
    stop("'a' must be provided for SCAD and MCP penalties.")
  }

  if (standardize) {
    col_norms <- sqrt(colMeans(x^2))
    x <- sweep(x, 2L, col_norms, "/")
  }

  # Construct or validate lambda sequence
  if (is.null(lambda)) {
    if (lambda.min.ratio >= 1 || lambda.min.ratio <= 0) {
      stop("'lambda.min.ratio' must be in (0, 1).")
    }
    nlam <- as.integer(nlambda)
    lambda_max <- max(abs(crossprod(x, tau - (y < 0)))) / nobs
    ulam <- exp(seq(log(lambda_max), log(lambda_max * lambda.min.ratio),
                    length.out = nlam))
  } else {
    if (any(lambda < 0)) stop("'lambda' values must be non-negative.")
    ulam <- as.double(sort(lambda, decreasing = TRUE))
    nlam <- length(ulam)
  }

  beta <- matrix(0, nrow = nvars, ncol = nlam)
  warm_beta <- NULL

  for (k in seq_len(nlam)) {
    cur_lambda <- ulam[k]
    if (verbose) cat(log2(cur_lambda), " ")

    fit <- switch(
      funname,
      LASSO = qcd.lasso.fit(x, y, tau, cur_lambda,
                            thresh = thresh, maxit = maxit, warm = warm_beta),
      SCAD  = qcd.scad.fit(x, y, tau, cur_lambda, a = a,
                           thresh = thresh, maxit = maxit, warm = warm_beta),
      MCP   = qcd.mcp.fit(x, y, tau, cur_lambda, a = a,
                          thresh = thresh, maxit = maxit, warm = warm_beta)
    )

    beta[, k] <- fit$beta
    warm_beta <- if (isTRUE(nudge)) {
      fit$beta + rnorm(nvars, mean = 0, sd = nudgesd)
    } else {
      fit$beta
    }
  }

  dimnames(beta) <- list(vnames, paste0("s", seq_len(nlam) - 1L))

  out <- list(
    beta   = beta,
    df     = colSums(beta != 0),
    dim    = dim(beta),
    lambda = ulam,
    nobs   = nobs
  )
  class(out) <- "qcdpath"
  out
}
