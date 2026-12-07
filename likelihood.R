# =============================================================================
# Likelihood, WAIC and DIC
# =============================================================================
#
# On the log-time scale y = log t, with mu = x'beta, a subject contributes
#
#   event:     log phi(G(y) - mu) + log G'(y)     (density of y)
#   censored:  log{1 - Phi(G(y) - mu)}            (probability of surviving past y)
#
# where phi and Phi are the standard normal density and distribution function.
# This "observed-data" likelihood is used for WAIC and DIC. The sampler itself
# works with the censored times filled in (see sampler_steps.R).


# Pointwise log-likelihood of every subject, for one value of (theta, beta).
loglik_pointwise <- function(theta, beta, log_time, status, X, transformation)
{
  mu <- as.vector(X %*% beta)
  G <- G_value(log_time, theta, transformation)
  out <- numeric(length(log_time))
  is_event <- status == 1
  if (any(is_event)) {
    out[is_event] <- stats::dnorm(G[is_event] - mu[is_event], log = TRUE) +
      log(G_derivative(log_time[is_event], theta, transformation))
  }
  if (any(!is_event)) {
    # lower.tail = FALSE gives 1 - Phi directly, accurate far into the tail.
    out[!is_event] <- stats::pnorm(G[!is_event] - mu[!is_event], lower.tail = FALSE, log.p = TRUE)
  }
  out
}


# The same, from basis rows computed once before the sampler starts.
loglik_pointwise_fast <- function(theta, mu, basis_obs, derivative_obs, is_event)
{
  G <- as.vector(basis_obs %*% theta)
  out <- stats::pnorm(G - mu, lower.tail = FALSE, log.p = TRUE)
  out[is_event] <- stats::dnorm(G[is_event] - mu[is_event], log = TRUE) +
    log(as.vector(derivative_obs[is_event, , drop = FALSE] %*% theta))
  out
}


# WAIC (Gelman, Hwang and Vehtari, 2014) from an S x n matrix of pointwise
# log-likelihoods, one row per posterior draw.
#   lppd   = sum over subjects of log(mean over draws of the likelihood)
#   p_waic = sum over subjects of the variance over draws of the log-likelihood
#   WAIC   = -2 (lppd - p_waic)
waic <- function(loglik)
{
  # log(mean(exp(.))) computed stably by taking out the largest value first.
  largest <- apply(loglik, 2, max)
  lppd_i <- largest + log(colMeans(exp(sweep(loglik, 2, largest))))
  p_waic_i <- apply(loglik, 2, stats::var)
  list(waic   = -2 * (sum(lppd_i) - sum(p_waic_i)),
       lppd   = sum(lppd_i),
       p_waic = sum(p_waic_i),
       pointwise = cbind(lppd = lppd_i, p_waic = p_waic_i, waic = -2 * (lppd_i - p_waic_i)))
}


# DIC = mean deviance + pD, where pD = mean deviance - deviance at the posterior mean.
dic <- function(loglik, theta_mean, beta_mean, log_time, status, X, transformation)
{
  mean_deviance <- -2 * mean(rowSums(loglik))
  deviance_at_mean <- -2 * sum(loglik_pointwise(theta_mean, beta_mean, log_time, status, X, transformation))
  list(dic = 2 * mean_deviance - deviance_at_mean,
       mean_deviance = mean_deviance,
       pD = mean_deviance - deviance_at_mean)
}
