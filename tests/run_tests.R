# =============================================================================
# Tests for the mGPT code. Run from the repository folder:
#
#     Rscript tests/run_tests.R
#
# Takes well under a minute. Each check prints PASS or FAIL; the script stops
# with an error if any check fails.
# =============================================================================

for (file in list.files("R", full.names = TRUE)) source(file)

n_failed <- 0
check <- function(description, condition)
{
  passed <- isTRUE(condition)
  cat(if (passed) "PASS " else "FAIL ", description, "\n", sep = "")
  if (!passed) n_failed <<- n_failed + 1
}

set.seed(1)
knots <- sort(c(-2, 3, runif(8, -2, 3)))        # unequal spacing on purpose
K <- length(knots)
theta <- c(0.3, runif(K, 0.2, 2))               # zeta and positive slopes
mgpt_G <- make_transformation("mgpt", knots)
y <- seq(-4, 5, by = 0.13)                       # includes points outside the knots


# --- The basis --------------------------------------------------------------

h <- 1e-6
numerical_derivative <- (G_value(y + h, theta, mgpt_G) - G_value(y - h, theta, mgpt_G)) / (2 * h)
check("G' from the basis matches a numerical derivative of G",
      max(abs(numerical_derivative - G_derivative(y, theta, mgpt_G))) < 1e-5)

slopes_interpolated <- approx(knots, theta[-1], xout = y, rule = 2)$y
check("G' is the straight-line interpolation of the slopes, constant beyond the end knots",
      max(abs(G_derivative(y, theta, mgpt_G) - slopes_interpolated)) < 1e-12)

check("G is increasing when all slopes are positive",
      all(diff(G_value(y, theta, mgpt_G)) > 0))

check("zeta is G at the first knot",
      abs(G_value(knots[1], theta, mgpt_G) - theta[1]) < 1e-12)

identity_theta <- c(knots[1], rep(1, K))
check("zeta = u_1 and all slopes 1 give G(y) = y",
      max(abs(G_value(y, identity_theta, mgpt_G) - y)) < 1e-12)

z <- G_value(y, theta, mgpt_G)
check("the inverse of G recovers y, inside and outside the knots",
      max(abs(mgpt_G$inverse(z, theta) - y)) < 1e-10)

aft_G <- make_transformation("lognormal_aft", knots)
check("the AFT transformation is a straight line and its inverse is exact",
      max(abs(aft_G$inverse(G_value(y, c(0.5, 1.7), aft_G), c(0.5, 1.7)) - y)) < 1e-12)


# --- The Gaussian-process prior ---------------------------------------------

Sigma <- prior_covariance(knots, sigma_k = 1.3, length_scale = 1.1)
check("the prior covariance is symmetric", isSymmetric(Sigma))
check("the prior covariance has a Cholesky factor",
      !inherits(try(chol(Sigma), silent = TRUE), "try-error"))

# Cov(G(u_1), G'(u_j)) is the derivative of k(u_1 - x) with respect to x at u_j.
a <- sqrt(3) / 1.1
k <- function(d) 1.3^2 * (1 + a * abs(d)) * exp(-a * abs(d))
j <- 5
numerical_cross <- (k(knots[1] - (knots[j] + h)) - k(knots[1] - (knots[j] - h))) / (2 * h)
check("Cov(G(u_1), G'(u_j)) matches a numerical derivative of the kernel",
      abs(Sigma[1, j + 1] - numerical_cross) < 1e-5)


# --- Likelihood --------------------------------------------------------------

# For an observed event, exp(log-likelihood) is a density in y = log t: it integrates to 1.
density_of_y <- function(yy) {
  exp(sapply(yy, function(v) loglik_pointwise(theta, 0.4, v, 1, matrix(1), mgpt_G)))
}
check("the density of an observed log time integrates to 1",
      abs(integrate(density_of_y, -Inf, Inf, subdivisions = 500)$value - 1) < 1e-4)

check("a censored subject contributes log P(T > t), finite far in the tail",
      is.finite(loglik_pointwise(theta, 0, 4.9, 0, matrix(1), mgpt_G)))

loglik_matrix <- matrix(rnorm(40, -1, 0.3), 8, 5)
direct_waic <- -2 * (sum(log(colMeans(exp(loglik_matrix)))) - sum(apply(loglik_matrix, 2, var)))
check("WAIC matches its definition", abs(waic(loglik_matrix)$waic - direct_waic) < 1e-10)


# --- Sampler building blocks ------------------------------------------------

draws <- rnorm_truncated_below(rep(0, 20000), rep(1, 20000))
check("truncated normal draws lie above the bound", all(draws >= 1))
check("truncated normal draws have the right mean",
      abs(mean(draws) - dnorm(1) / pnorm(1, lower.tail = FALSE)) < 0.02)

draws <- rnorm_truncated_below(0, 30)
check("truncated normal draws stay finite far in the tail", is.finite(draws) && draws >= 30)

# Elliptical slice sampling of N(0, I) restricted to x[2] > 0 (no data):
# the mean of x[2] should be sqrt(2 / pi) = 0.798 and the mean of x[1] zero.
x <- c(0, 1)
x2 <- numeric(20000)
x1 <- numeric(20000)
positive_only <- function(t) if (t[2] <= 0) -Inf else 0
for (i in seq_along(x2)) {
  x <- elliptical_slice_step(x, positive_only, diag(2))$theta
  x1[i] <- x[1]
  x2[i] <- x[2]
}
check("elliptical slice sampling respects the constraint", all(x2 > 0))
check("elliptical slice sampling gives the right constrained means",
      abs(mean(x2) - sqrt(2 / pi)) < 0.05 && abs(mean(x1)) < 0.05)

# Slice sampling of a standard normal.
v <- 0
draws <- numeric(20000)
for (i in seq_along(draws)) {
  v <- slice_step(v, function(t) -t^2 / 2)
  draws[i] <- v
}
check("slice sampling of N(0, 1) has mean 0 and variance 1",
      abs(mean(draws)) < 0.05 && abs(var(draws) - 1) < 0.07)


# --- A short fit ------------------------------------------------------------

set.seed(10)
n <- 60
p <- 8
X <- matrix(rnorm(n * p), n, p)
z <- as.vector(X %*% c(1.5, -1.5, rep(0, p - 2))) + rnorm(n)
log_event_time <- sign(z) * abs(z)^(1/3)
log_censoring_time <- rnorm(n, 1, 1)
time   <- exp(pmin(log_event_time, log_censoring_time))
status <- as.numeric(log_event_time <= log_censoring_time)

set.seed(3)
fit_a <- fit_mgpt(time, status, X, n_burnin = 100, n_iter = 200, thin = 2)
set.seed(3)
fit_b <- fit_mgpt(time, status, X, n_burnin = 100, n_iter = 200, thin = 2)
set.seed(4)
fit_c <- fit_mgpt(time, status, X, n_burnin = 100, n_iter = 200, thin = 2)

check("a fit has the expected number of draws",
      nrow(fit_a$beta_draws) == 100 && ncol(fit_a$beta_draws) == p && ncol(fit_a$theta_draws) == 61)
check("a fit has no missing draws",
      !anyNA(fit_a$beta_draws) && !anyNA(fit_a$theta_draws) && !anyNA(fit_a$loglik))
check("every stored G is increasing", all(fit_a$theta_draws[, -1] > 0))
check("the same seed gives the same chain", identical(fit_a$beta_draws, fit_b$beta_draws))
check("a different seed gives a different chain", !identical(fit_a$beta_draws, fit_c$beta_draws))
check("the elliptical slice sampler never ran out of shrinkage steps", fit_a$diagnostics$ess_capped == 0)
check("the two true signals have the largest posterior means",
      all(order(-abs(fit_a$beta_mean))[1:2] %in% 1:2))

survival <- predict_survival(fit_a, X[1:4, ], times = c(0.5, 1, 2, 4))
check("predicted survival probabilities lie in [0, 1]", all(survival >= 0 & survival <= 1))
check("predicted survival decreases with time", all(apply(survival, 1, diff) <= 0))

combined <- combine_chains(list(fit_a, fit_c))
check("combining two chains stacks their draws", nrow(combined$beta_draws) == 200)

fit_aft <- fit_mgpt(time, status, X, model = "lognormal_aft", n_burnin = 100, n_iter = 200)
check("the log-normal AFT model fits, with G a line of positive slope",
      ncol(fit_aft$theta_draws) == 2 && all(fit_aft$theta_draws[, 2] > 0))


# --- Done ---------------------------------------------------------------------

if (n_failed > 0) stop(n_failed, " check(s) failed")
cat("\nAll checks passed.\n")
