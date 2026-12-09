#' Solve SCAD-penalized quantile regression via accurate coordinate descent
#'
#' Computes the accurate SCAD-penalized quantile regression estimate for a
#' single regularization parameter \code{lambda} using pathwise coordinate descent.
#'
#' @param x An \code{n x p} numeric design matrix.
#' @param y A numeric response vector of length \code{n}.
#' @param tau Quantile level in \code{(0, 1)}.
#' @param lambda A single non-negative regularization parameter.
#' @param a Concavity parameter for the SCAD penalty (must satisfy \code{a > 2},
#'   default \code{3.7}).
#' @param thresh Convergence tolerance for coordinate descent (default \code{1e-6}).
#' @param maxit Maximum number of coordinate descent iterations (default \code{100000}).
#' @param warm Optional numeric vector of length \code{p} used to initialize
#'   \code{beta} (e.g., from a previous \code{lambda} in \code{qcd.path}).
#'   Defaults to \code{NULL} (zero initialization).
#'
#' @return An object of class \code{"qcdscadfit"} containing:
#' \item{beta}{Numeric vector of length \code{p} of estimated coefficients.}
#' \item{df}{Number of nonzero coefficients.}
#' \item{lambda}{The \code{lambda} value used.}
#' \item{it}{Number of coordinate descent iterations performed.}
#'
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
#' fit <- qcd.scad.fit(x = x, y = y, tau = 0.5, lambda = 0.1, a = 2.2,
#'                     thresh = 1e-6, maxit = 100)
qcd.scad.fit <- function(x, y, tau,
                         lambda,
                         a = 3.7,
                         thresh = 1e-6,
                         maxit = 100000L,
                         warm = NULL) {

  if (a <= 2) stop("'a' must be strictly greater than 2 for SCAD.")
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.double(x)) storage.mode(x) <- "double"
  y <- as.double(y)

  nobs  <- nrow(x)
  nvars <- ncol(x)

  if (is.null(warm)) {
    beta <- double(nvars)
  } else {
    if (length(warm) != nvars) stop("'warm' must have length equal to ncol(x).")
    beta <- as.double(warm)
  }

  # Precompute loop invariants
  abs_x_scaled <- abs(x) / nobs
  S_prime_vec  <- -colSums(abs_x_scaled * ifelse(x > 0, tau, 1 - tau))
  knots        <- c(-a * lambda, -lambda, 0, lambda, a * lambda)
  zero_pad     <- double(5L)

  # Initialize full residuals
  resid <- as.vector(y - x %*% beta)
  it <- 0L

  for (l in seq_len(maxit)) {
    it <- l
    beta_old <- beta

    for (j in seq_len(nvars)) {
      xj <- x[, j]
      bj_old <- beta[j]
      r_part <- resid + xj * bj_old

      b_vec <- c(r_part / xj, knots)
      w_vec <- c(abs_x_scaled[, j], zero_pad)

      or   <- order(b_vec)
      newr <- b_vec[or]
      wx   <- w_vec[or]

      # Base derivative S'_r without penalty derivative
      base <- cumsum(c(S_prime_vec[j], wx))

      # Vectorized SCAD derivative evaluated at left endpoints newr
      p_prime <- double(length(newr))
      idx1 <- newr >= -a * lambda & newr < -lambda
      idx2 <- newr >= -lambda     & newr < 0
      idx3 <- newr >= 0           & newr < lambda
      idx4 <- newr >= lambda      & newr < a * lambda

      p_prime[idx1] <- (-a * lambda - newr[idx1]) / (a - 1)
      p_prime[idx2] <- -lambda
      p_prime[idx3] <-  lambda
      p_prime[idx4] <- (a * lambda - newr[idx4]) / (a - 1)

      gradient <- base + c(0, p_prime)
      indx <- which(gradient >= 0)[1L]

      bj_new <- if (is.na(indx)) {
        newr[length(newr)]
      } else if (indx == 1L) {
        newr[1L]
      } else {
        newr[indx - 1L]
      }

      if (bj_new != bj_old) {
        beta[j] <- bj_new
        resid   <- resid - xj * (bj_new - bj_old)
      }
    }

    if (sqrt(sum((beta - beta_old)^2)) < thresh) {
      break
    }
  }

  out <- list(
    beta   = beta,
    df     = sum(beta != 0),
    lambda = lambda,
    it     = it
  )

  class(out) <- "qcdscadfit"
  out
}
