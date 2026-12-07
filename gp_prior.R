# =============================================================================
# Gaussian-process prior on G
# =============================================================================
#
# G gets a zero-mean Gaussian-process prior with a Matern 3/2 kernel
#
#     k(d) = sigma_k^2 (1 + a |d|) exp(-a |d|),   a = sqrt(3) / length_scale,
#
# where d is the distance between two points. Because theta = (G(u_1), G'(u_1),
# ..., G'(u_K)) is a set of values and derivatives of G, its prior is a
# multivariate normal whose covariance follows from k and its derivatives:
#
#     Cov(G(x), G(x'))   = k(x - x')
#     Cov(G(x), G'(x'))  = d/dx' k(x - x')
#     Cov(G'(x), G'(x')) = d^2/(dx dx') k(x - x')
#
# The prior is then restricted to xi_j > 0 for every j, so that G is increasing.


# Covariance of theta = (G(u_1), G'(u_1), ..., G'(u_K)) under the Matern 3/2 prior.
prior_covariance <- function(knots, sigma_k, length_scale, jitter = 1e-8)
{
  a <- sqrt(3) / length_scale

  # k and its derivatives as functions of d = x - x'.
  cov_G_G   <- function(d) sigma_k^2 * (1 + a * abs(d)) * exp(-a * abs(d))
  cov_G_dG  <- function(d) sigma_k^2 * a^2 * d * exp(-a * abs(d))
  cov_dG_dG <- function(d) sigma_k^2 * a^2 * (1 - a * abs(d)) * exp(-a * abs(d))

  K <- length(knots)
  Sigma <- matrix(0, K + 1, K + 1)
  Sigma[1, 1] <- cov_G_G(0)                            # Var(G(u_1))
  cross <- cov_G_dG(knots[1] - knots)                  # Cov(G(u_1), G'(u_j))
  Sigma[1, -1] <- cross
  Sigma[-1, 1] <- cross
  Sigma[-1, -1] <- cov_dG_dG(outer(knots, knots, "-")) # Cov(G'(u_i), G'(u_j))

  # A tiny amount added to the diagonal keeps the Cholesky factorisation stable.
  Sigma + diag(jitter * max(diag(Sigma)), K + 1)
}


# The size of the prior is set through a "slope scale" c instead of sigma_k:
#
#     c = (range of the knots) x (prior standard deviation of G').
#
# c is on the scale of x'beta + epsilon whatever the unit of time, which makes a
# single default prior, log c ~ N(log 12, 0.6^2), sensible for any data set.
# Under the Matern 3/2 kernel sd(G') = sqrt(3) sigma_k / length_scale, so:
kernel_sd_from_slope_scale <- function(slope_scale, length_scale, knot_range)
{
  slope_scale * length_scale / (sqrt(3) * knot_range)
}
