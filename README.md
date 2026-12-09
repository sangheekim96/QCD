QCD : A Pathwise Coordinate Descent Algorithm for LASSO Penalized Quantile Regression
================

## Introduction

`QCD` is an R package that solves penalized quantile regression via exact coordinate descent. The supported penalties are LASSO, SCAD, and MCP (note that the SCAD and MCP implementations are experimental).

This README describes the basic usage of functions for $\ell_1$-penalized quantile regression in `QCD`. Given data points $(x_1, y_1), \ldots, (x_n, y_n)$, where $y_i \in \mathbb{R}$ is a numerical response and $x_i \in \mathbb{R}^p$ is a $p$-dimensional covariate vector, `QCD` solves

$$\arg \min_{\beta \in \mathbb{R}^p} \sum_{i=1}^n \rho_\tau \left(y_i - x_i^\top \beta \right) + \lambda \sum_{j=1}^p \left| \beta_j \right|,$$

where $\rho_\tau(u) := u(\tau - \mathbf{I}(u < 0))$ is the check loss function and $\lambda \ge 0$ is a regularization parameter (or a grid of values covering the regularization path).

## Installation

You can install the `QCD` package from GitHub:

```r
library(devtools)
install_github("sangheekim96/QCD")
```

## Quick Start: QCD

Load the package with `library()`:

```r
library(QCD)
```

`QCD` computes exact coordinatewise solutions for penalized quantile regression in high-dimensional settings.

### High-Dimensional Data Generation

The function `generate.data()` simulates data for penalized quantile regression following Peng and Wang (2015), creating a sparse linear model with correlated covariates and heteroskedastic noise. Users can adjust the signal-to-noise ratio (`signal`), covariate autocorrelation (`autocorrelation`), and error distribution (`errordist`). No intercept is included.

We generate a high-dimensional dataset with $n = 50$ and $p = 150$:

```r
n <- 50
p <- 150
set.seed(9)
data <- generate.data(n = n, p = p, tau = 0.3,
                      signal = 1, autocorrelation = 0.5,
                      errordist = "normal")
x <- data$X
y <- data$Y
```

### QCD Under the LASSO Penalty

For a single value of $\lambda$, fit $\ell_1$-penalized quantile regression using `qcd.lasso.fit()`:

```r
qr.lasso <- qcd.lasso.fit(x = x, y = y,
                          tau = 0.3, lambda = 0.01,
                          thresh = 1e-06, maxit = 100)
```

This function performs exact coordinatewise minimization of the check loss, making it well suited to high-dimensional problems ($p \gg n$) where linear programming (LP) becomes computationally expensive.

### QCD Under Non-Convex Penalties

SCAD- and MCP-penalized quantile regression can be fit for a single $\lambda$ using `qcd.scad.fit()` and `qcd.mcp.fit()` (experimental):

```r
qr.scad <- qcd.scad.fit(x = x, y = y,
                        tau = 0.3, lambda = 0.01,
                        a = 2.2,
                        thresh = 1e-06, maxit = 100)

qr.mcp <- qcd.mcp.fit(x = x, y = y,
                      tau = 0.3, lambda = 0.01,
                      a = 2.2,
                      thresh = 1e-06, maxit = 100)
```

### Across a Grid of $\lambda$ Values

The `qcd.path()` function solves penalized quantile regression over a decreasing grid of `lambda` values using **pathwise coordinate descent**. It supports LASSO, SCAD, and MCP penalties, and can apply warm starts and random perturbations (`nudge = TRUE`) to improve numerical stability and speed along the regularization path.

```r
## Create lambda grid
upper <- 5; lower <- -7
lambda.grid <- 2^seq(upper, lower, by = -0.2)

## Warm start only
qr.lasso.warm <- qcd.path(x = x, y = y, tau = 0.3,
                          funname = "LASSO", lambda = lambda.grid,
                          nudge = FALSE,
                          thresh = 1e-06, maxit = 1000)

## Warm start with nudge
set.seed(1)
qr.lasso.warm.nudge <- qcd.path(x = x, y = y, tau = 0.3,
                                funname = "LASSO", lambda = lambda.grid,
                                nudge = TRUE, nudgesd = 0.01,
                                thresh = 1e-06, maxit = 1000)
```

### Comparison of RMSE Paths

We compare three pathwise strategies—vanilla, warm start, and warm nudge—using relative squared error (RMSE):

```r
true_beta <- data$true_beta

calc_rmse <- function(beta_hat, beta_true) {
  sum((beta_hat - beta_true)^2) / sum(beta_true^2)
}

# Vanilla
rmse.vanilla <- numeric(length(lambda.grid))
for (l in seq_along(lambda.grid)) {
  fit <- qcd.lasso.fit(x = x, y = y, tau = 0.3,
                       lambda = lambda.grid[l],
                       warm = NULL,
                       thresh = 1e-4, maxit = 100)
  rmse.vanilla[l] <- calc_rmse(fit$beta, true_beta)
}

# Warm Start
fit.warm <- qcd.path(x = x, y = y, tau = 0.3,
                     funname = "LASSO",
                     lambda = lambda.grid,
                     nudge = FALSE,
                     thresh = 1e-4, maxit = 100)
rmse.warm <- apply(fit.warm$beta, 2, calc_rmse, beta_true = true_beta)

# Warm Nudge
set.seed(1)
fit.nudge <- qcd.path(x = x, y = y, tau = 0.3,
                      funname = "LASSO",
                      lambda = lambda.grid,
                      nudge = TRUE, nudgesd = 0.01,
                      thresh = 1e-4, maxit = 100)
rmse.warm.nudge <- apply(fit.nudge$beta, 2, calc_rmse, beta_true = true_beta)

# Plot the RMSE paths
QCD_df <- data.frame(
  lambda = log2(lambda.grid),
  rmse = c(rmse.vanilla, rmse.warm, rmse.warm.nudge),
  Method = rep(c("Vanilla", "Warm", "Warm nudge"), each = length(lambda.grid))
)

library(ggplot2)
ggplot(QCD_df, aes(x = lambda, y = rmse)) +
  geom_line(aes(colour = Method), linewidth = 1) +
  labs(x = expression(log[2](lambda)), y = "RMSE") +
  theme_classic() +
  scale_colour_manual(values = c("black", "blue", "red")) +
  coord_cartesian(xlim = c(-7, 5), ylim = c(0, 1))
```

![Comparison of RMSE paths](figures/ex_regpath.png)

In the plot above, vanilla QCD produces a bumpy regularization path. Adding warm starts smooths the path, but the RMSE plateaus at a suboptimal value. Adding a small nudge restores the U-shaped curve and allows QCD to reach a lower RMSE.

### Runtime Comparison with LP and QICD

We compare the runtime of `QCD` against linear programming (`quantreg`) and Quantile Iterative Coordinate Descent (`QICD`):

```r
library(quantreg)
library(QICD)

p <- 300
n <- 50
tau <- 0.3
upper <- 5; lower <- -5
lambda.grid <- 2^seq(upper, lower, by = -0.2)

set.seed(9)
data <- generate.data(p = p, n = n, signal = 1, tau = tau)
x <- data$X
y <- data$Y

# Method 1: QICD
ptm <- proc.time()
for (l in seq_along(lambda.grid)) {
  fit.qicd <- QICD(x = x, y = y, tau = tau,
                   lambda = lambda.grid[l], intercept = FALSE, funname = "lasso")
}
t.qicd <- proc.time() - ptm

# Method 2: QCD
set.seed(9)
ptm <- proc.time()
fit.qcd <- qcd.path(x = x, y = y, tau = tau,
                    funname = "LASSO",
                    lambda = lambda.grid,
                    nudge = TRUE, nudgesd = 0.01,
                    thresh = 1e-4, maxit = 100)
t.qcd <- proc.time() - ptm

# Method 3: Linear Programming (quantreg)
ptm <- proc.time()
for (l in seq_along(lambda.grid)) {
  fit.lp <- rq.fit.lasso(x = x, y = y, tau = tau,
                         lambda = rep(lambda.grid[l] * 2, p))
}
t.lp <- proc.time() - ptm

print(t.lp)
print(t.qicd)
print(t.qcd)
```

| Method | User (s) | System (s) | Elapsed (s) |
| :--- | :---: | :---: | :---: |
| LP (`quantreg`) | 3.940 | 0.016 | 3.982 |
| QICD (`QICD`) | 0.836 | 0.013 | 0.849 |
| **QCD (`QCD`)** | **0.210** | **0.001** | **0.211** |


## References

<div id="refs" class="references">

<div id="ref-qcd">

Sanghee Kim and Sumanta Basu. 2025. 
“A Pathwise Coordinate Descent Algorithm for LASSO Penalized Quantile Regression.” *arXiv preprint arXiv:2502.12363*. 
<https://doi.org/10.48550/arXiv.2502.12363>.

<div id="refs" class="references">

<div id="ref-qicd">

Peng Bo and Lan Wang. 2015. 
“An iterative coordinate descent algorithm for high-dimensional nonconvex penalized quantile regression.” *Journal of Computational and Graphical Statistics* 24.3 (2015): 676-694. 
<https://doi.org/10.1080/10618600.2014.913516>.

</div>

<div id="refs" class="references">

<div id="ref-glmnet">

Friedman, Jerome, Trevor Hastie, and Robert Tibshirani. 2010.
“Regularization Paths for Generalized Linear Models via Coordinate
Descent.” *Journal of Statistical Software, Articles* 33 (1): 1–22.
<https://doi.org/10.18637/jss.v033.i01>.

</div>
