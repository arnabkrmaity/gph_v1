# =============================================================================
# The individual steps of the MCMC sampler
# =============================================================================
#
# fit_mgpt() in fit_mgpt.R calls these steps in turn. Supplementary Section S1
# of the paper gives the full conditional distributions they draw from.
#
# Notation used throughout:
#   theta      = (zeta, xi_1, ..., xi_K), the coefficients of G
#   theta_unit = theta / kernel_sd, the same coefficients with the GP scale divided out
#   beta       regression coefficients;  mu = X beta
#   horseshoe prior:  beta_j ~ N(0, tau^2 lambda_j^2),  tau, lambda_j ~ half-Cauchy(0, 1)
#     The code works with the precisions
#       local_precision[j] = 1 / lambda_j^2   and   global_precision = 1 / tau^2.


# -----------------------------------------------------------------------------
# Generic samplers
# -----------------------------------------------------------------------------

# One step of elliptical slice sampling (Murray, Adams and MacKay, 2010).
# Target: N(theta; 0, Sigma) x exp(loglik(theta)), where chol_Sigma = chol(Sigma).
# Proposals move round an ellipse through the current point and a fresh prior draw;
# the ellipse is shrunk until a proposal is accepted.
elliptical_slice_step <- function(theta, loglik, chol_Sigma, max_shrink = 500)
{
  prior_draw <- as.vector(crossprod(chol_Sigma, stats::rnorm(length(theta))))
  log_threshold <- loglik(theta) + log(stats::runif(1))

  angle <- stats::runif(1, 0, 2 * pi)
  angle_min <- angle - 2 * pi
  angle_max <- angle

  for (k in seq_len(max_shrink)) {
    proposal <- theta * cos(angle) + prior_draw * sin(angle)
    if (loglik(proposal) > log_threshold) {
      return(list(theta = proposal, shrinks = k - 1L, capped = FALSE))
    }
    # Shrink the angle bracket towards 0 (the current point) and try again.
    if (angle < 0) angle_min <- angle else angle_max <- angle
    angle <- stats::runif(1, angle_min, angle_max)
  }
  list(theta = theta, shrinks = max_shrink, capped = TRUE)   # never reached in practice
}


# One step of univariate slice sampling with stepping out (Neal, 2003).
# Target density proportional to exp(log_density(x)).
slice_step <- function(x0, log_density, width = 1, max_steps = 50, max_shrink = 200)
{
  log_threshold <- log_density(x0) + log(stats::runif(1))

  # Place an interval of the given width at random round x0 ...
  left  <- x0 - width * stats::runif(1)
  right <- left + width

  # ... and step it out until both ends are below the threshold.
  steps_left  <- floor(max_steps * stats::runif(1))
  steps_right <- max_steps - 1 - steps_left
  while (steps_left > 0 && log_density(left) > log_threshold) {
    left <- left - width
    steps_left <- steps_left - 1
  }
  while (steps_right > 0 && log_density(right) > log_threshold) {
    right <- right + width
    steps_right <- steps_right - 1
  }

  # Sample from the interval, shrinking it after each rejection.
  for (i in seq_len(max_shrink)) {
    x1 <- stats::runif(1, left, right)
    if (log_density(x1) > log_threshold) return(x1)
    if (x1 < x0) left <- x1 else right <- x1
  }
  x0
}


# -----------------------------------------------------------------------------
# Censored times
# -----------------------------------------------------------------------------

# Draws from N(mean, 1) truncated to (lower, Inf), by inverting the normal
# distribution function on the log scale, so that it stays accurate far in the tail.
rnorm_truncated_below <- function(mean, lower)
{
  log_tail <- stats::pnorm(lower - mean, lower.tail = FALSE, log.p = TRUE)
  log_u <- log_tail + log(stats::runif(length(mean)))
  mean + stats::qnorm(log_u, lower.tail = FALSE, log.p = TRUE)
}


# Fill in a log event time for each censored subject. We only know that the
# event came after the censoring time c, so G(log T) = mu + epsilon is drawn from
# N(mu, 1) restricted to values above G(log c), and transformed back with G^{-1}.
impute_censored_times <- function(log_censoring_time, mu, theta, transformation)
{
  lower <- G_value(log_censoring_time, theta, transformation)
  z <- rnorm_truncated_below(mu, lower)
  pmax(transformation$inverse(z, theta), log_censoring_time)
}


# -----------------------------------------------------------------------------
# Horseshoe prior on beta
# -----------------------------------------------------------------------------
#
# The global scale, G and the GP scale are updated with beta integrated out
# ("partially collapsed" Gibbs sampling), then beta is drawn given everything
# else. With beta integrated out, z = G(y) is normal with covariance
#
#     M = I + A / global_precision,   A = X D X',   D = diag(1 / local_precision).
#
# One eigen-decomposition per iteration gives log|M| and quadratic forms in M^{-1}
# for any value of the global precision, which the slice steps need many times.


# Local precisions 1 / lambda_j^2 given beta_j and the global precision.
# Each has density proportional to exp(-m eta) / (1 + eta), m = global_precision beta_j^2 / 2.
# It is drawn exactly with one auxiliary uniform: u ~ U(0, 1 / (1 + eta)), then
# eta from an exponential with rate m truncated to (0, (1 - u) / u).
update_local_precisions <- function(beta, local_precision, global_precision)
{
  p <- length(beta)
  m <- global_precision * beta^2 / 2
  u <- stats::runif(p, 0, 1 / (1 + local_precision))
  upper <- (1 - u) / u
  v <- stats::runif(p)
  m_upper <- m * upper
  # Inverse of the truncated exponential distribution function; when m * upper is
  # tiny the distribution is effectively uniform on (0, upper).
  draw <- ifelse(m_upper < 1e-12, v * upper,
                 -log1p(v * expm1(-m_upper)) / pmax(m, 1e-300))
  pmin(pmax(draw, 1e-300), upper)
}


# Eigen-decomposition used for the collapsed updates. Works in min(n, p) dimensions:
#   p >= n: A = U diag(values) U'
#   p <  n: through the p x p matrix D^{1/2} X'X D^{1/2} and the Woodbury identity.
horseshoe_eigen <- function(X, local_precision, XtX)
{
  n <- nrow(X)
  p <- ncol(X)
  if (p >= n) {
    e <- eigen(tcrossprod(sweep(X, 2, 1 / local_precision, `*`), X), symmetric = TRUE)
    return(list(p_ge_n = TRUE, values = pmax(e$values, 0), U = e$vectors))
  }
  scale_j <- 1 / sqrt(local_precision)
  e <- eigen(scale_j * t(scale_j * XtX), symmetric = TRUE)
  list(p_ge_n = FALSE, values = pmax(e$values, 0), W = X %*% (scale_j * e$vectors))
}


# a' M^{-1} b for the current eigen-decomposition and global precision.
quadratic_form_M_inverse <- function(a, b, eig, global_precision)
{
  if (eig$p_ge_n) {
    sum(crossprod(eig$U, a) * crossprod(eig$U, b) / (1 + eig$values / global_precision))
  } else {
    sum(a * b) - sum(crossprod(eig$W, a) * crossprod(eig$W, b) / (global_precision + eig$values))
  }
}


# log |M|
log_det_M <- function(eig, global_precision) sum(log1p(eig$values / global_precision))


# Global precision 1 / tau^2 given the local precisions and z = G(y), with beta
# integrated out: a slice step on its log. The last two terms are the
# half-Cauchy prior on tau, written for log(1 / tau^2), with its Jacobian.
update_global_precision <- function(z, eig, global_precision)
{
  log_density <- function(v) {
    x <- exp(v)
    -0.5 * log_det_M(eig, x) - 0.5 * quadratic_form_M_inverse(z, z, eig, x) + 0.5 * v - log1p(x)
  }
  exp(slice_step(log(global_precision), log_density, width = 1))
}


# beta given z = G(y): N(Q^{-1} X'z, Q^{-1}) with Q = X'X + diag(global_precision * local_precision).
draw_beta <- function(X, XtX, z, local_precision, global_precision, eig)
{
  n <- nrow(X)
  p <- ncol(X)
  prior_var <- 1 / (global_precision * local_precision)

  if (eig$p_ge_n) {
    # Algorithm of Bhattacharya, Chakraborty and Mallick (2016), in eigen form:
    # its cost grows with n, not p.
    b0 <- stats::rnorm(p, 0, sqrt(prior_var))
    v  <- as.vector(X %*% b0) + stats::rnorm(n)
    w  <- as.vector(eig$U %*% (crossprod(eig$U, z - v) / (1 + eig$values / global_precision)))
    return(b0 + prior_var * as.vector(crossprod(X, w)))
  }

  # p < n: draw directly through the Cholesky factor of Q.
  L <- chol(XtX + diag(1 / prior_var, p))
  mean_beta <- backsolve(L, forwardsolve(t(L), crossprod(X, z)))
  as.vector(mean_beta + backsolve(L, stats::rnorm(p)))
}


# -----------------------------------------------------------------------------
# The coefficients of G
# -----------------------------------------------------------------------------

# Log-likelihood of theta with beta integrated out:
#   -1/2 G(y)' M^{-1} G(y) + sum log G'(y_i),
# and -Inf whenever a slope is not positive, which imposes the monotonicity
# constraint exactly.
loglik_theta <- function(theta, basis, derivative, eig, global_precision)
{
  if (any(theta[-1] <= 0)) return(-Inf)
  G <- as.vector(basis %*% theta)
  -0.5 * quadratic_form_M_inverse(G, G, eig, global_precision) + sum(log(as.vector(derivative %*% theta)))
}


# Under the prior, zeta | xi ~ N(w'xi, v). This returns w and v.
zeta_prior_parts <- function(Sigma)
{
  w <- solve(Sigma[-1, -1], Sigma[-1, 1])
  list(w = as.vector(w), v = Sigma[1, 1] - sum(Sigma[1, -1] * w))
}


# zeta = G(u_1) enters G(y_i) as an additive constant, so given everything else
# it has a normal full conditional and is drawn exactly (beta integrated out).
draw_zeta <- function(theta, basis, eig, global_precision, zeta_prior)
{
  ones <- rep(1, nrow(basis))
  rest_of_G <- as.vector(basis[, -1, drop = FALSE] %*% theta[-1])
  precision <- 1 / zeta_prior$v + quadratic_form_M_inverse(ones, ones, eig, global_precision)
  mean_zeta <- (sum(zeta_prior$w * theta[-1]) / zeta_prior$v -
                  quadratic_form_M_inverse(ones, rest_of_G, eig, global_precision)) / precision
  theta[1] <- mean_zeta + stats::rnorm(1) / sqrt(precision)
  theta
}


# Starting value for theta_unit: an approximate draw from its prior N(0, Sigma1)
# restricted to positive slopes, by 500 elliptical slice steps with no data,
# started from a point with every slope positive.
draw_theta_unit_from_prior <- function(chol_Sigma1, n_steps = 500)
{
  n_coef <- ncol(chol_Sigma1)
  theta_unit <- c(0, rep(1, n_coef - 1)) * sqrt(mean(diag(crossprod(chol_Sigma1))))
  only_constraint <- function(t) if (any(t[-1] <= 0)) -Inf else 0
  for (i in seq_len(n_steps)) {
    theta_unit <- elliptical_slice_step(theta_unit, only_constraint, chol_Sigma1)$theta
  }
  theta_unit
}


# -----------------------------------------------------------------------------
# The GP scale c
# -----------------------------------------------------------------------------
#
# theta = kernel_sd(c) * theta_unit, with log c ~ N(prior[1], prior[2]^2).
# c is updated twice per iteration on u = log c, by slice steps:
#   non-centred: theta_unit fixed, so G changes with c and the data enter;
#   centred:     theta fixed, so only the prior of theta enters.
# Alternating the two helps the chain mix whether the data are strong or weak.

update_scale_noncentred <- function(log_c, theta_unit, kernel_sd, prior, loglik)
{
  log_density <- function(v) {
    stats::dnorm(v, prior[1], prior[2], log = TRUE) + loglik(kernel_sd(exp(v)) * theta_unit)
  }
  slice_step(log_c, log_density)
}

update_scale_centred <- function(log_c, theta, chol_Sigma1, kernel_sd, prior)
{
  # theta' Sigma1^{-1} theta. The truncation to positive slopes is a cone, so its
  # probability does not depend on c and drops out.
  quad <- sum(backsolve(chol_Sigma1, theta, transpose = TRUE)^2)
  n_coef <- length(theta)
  log_density <- function(v) {
    s <- kernel_sd(exp(v))
    stats::dnorm(v, prior[1], prior[2], log = TRUE) - n_coef * log(s) - quad / (2 * s^2)
  }
  slice_step(log_c, log_density)
}


# Joint rescaling move (Liu and Sabatti, 2000). Multiplying c, tau, beta and G
# together by e^s leaves the fit to the data unchanged except through the
# residuals, so this one-dimensional move lets the chain travel along the
# direction in which these quantities are hard to tell apart. Returns the log
# density of s given everything else, with residual_ss = sum of squared residuals
# G(y_i) - mu_i, n subjects and the prior of log c.
rescaling_log_density <- function(log_c, tau, residual_ss, n, prior)
{
  function(s) {
    new_log_c <- log_c + s
    -(new_log_c - prior[1])^2 / (2 * prior[2]^2) - new_log_c -   # log-normal prior on c
      log1p(exp(2 * s) * tau^2) +                                 # half-Cauchy prior on tau
      (n + 2) * s -                                               # Jacobian of the move
      exp(2 * s) * (residual_ss / 2)                              # the residuals
  }
}
