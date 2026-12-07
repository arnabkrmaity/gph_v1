# =============================================================================
# Using a fit: predictions, variable selection, combining chains
# =============================================================================


# Posterior mean survival probability S(t | x) = 1 - Phi(G(log t) - x'beta),
# averaged over the draws. Returns a matrix with one row per row of newX and one
# column per time in `times` (on the original time scale).
predict_survival <- function(fit, newX, times)
{
  newX <- as.matrix(newX)
  transformation <- make_transformation(fit$model, fit$knots)
  n_draws <- nrow(fit$beta_draws)

  mu <- fit$beta_draws %*% t(newX)                                       # draws x subjects
  G_at_times <- fit$theta_draws %*% t(transformation$basis(log(times)))  # draws x times

  survival <- matrix(0, nrow(newX), length(times))
  for (s in seq_len(n_draws)) {
    # entry [i, j] is 1 - Phi(G(log t_j) - mu_i) for draw s
    survival <- survival + stats::pnorm(outer(-mu[s, ], G_at_times[s, ], "+"), lower.tail = FALSE)
  }
  survival / n_draws
}


# Predicted log event time: for each draw the median of log T given x is
# G^{-1}(x'beta), and we report the posterior median of that over the draws.
# (A median, not a mean, because a few draws with a nearly flat end of G can put
# G^{-1} very far out.) This is the prediction used for the MSPE in the paper.
predict_median_log_time <- function(fit, newX)
{
  newX <- as.matrix(newX)
  transformation <- make_transformation(fit$model, fit$knots)
  mu <- fit$beta_draws %*% t(newX)

  per_draw <- matrix(NA_real_, nrow(newX), nrow(mu))
  for (s in seq_len(nrow(mu))) {
    per_draw[, s] <- transformation$inverse(mu[s, ], fit$theta_draws[s, ])
  }
  apply(per_draw, 1, stats::median)
}


# Posterior mean of the transformation G on a grid of log times, with a pointwise
# 95% credible band. Returns a data frame ready for plotting.
estimate_G <- function(fit, log_times)
{
  transformation <- make_transformation(fit$model, fit$knots)
  G_draws <- fit$theta_draws %*% t(transformation$basis(log_times))   # draws x grid points
  data.frame(log_time = log_times,
             mean  = colMeans(G_draws),
             lower = apply(G_draws, 2, stats::quantile, 0.025),
             upper = apply(G_draws, 2, stats::quantile, 0.975))
}


# Variable selection by the 2-means rule of Section 2.5 of the paper: split the
# absolute posterior means |E(beta_j | data)| into two clusters by k-means and
# select the variables in the cluster with the larger centre. Also reports which
# 95% credible intervals exclude zero. Uses random starts: set a seed first.
select_variables <- function(fit)
{
  clusters <- stats::kmeans(abs(fit$beta_mean), centers = 2, nstart = 10)
  selected <- which(clusters$cluster == which.max(clusters$centers))
  excludes_zero <- which(fit$beta_ci[, 1] > 0 | fit$beta_ci[, 2] < 0)

  variable <- if (!is.null(names(fit$beta_mean))) names(fit$beta_mean) else paste0("x", seq_along(fit$beta_mean))
  table <- data.frame(variable = variable[selected],
                      posterior_mean = unname(fit$beta_mean[selected]),
                      lower_95 = fit$beta_ci[selected, 1],
                      upper_95 = fit$beta_ci[selected, 2],
                      prob_positive = colMeans(fit$beta_draws[, selected, drop = FALSE] > 0),
                      row.names = NULL)
  list(selected = selected,
       interval_excludes_zero = excludes_zero,
       table = table[order(-abs(table$posterior_mean)), ])
}


# Combine several chains (fits of the same data from different seeds) into one
# fit, by stacking their draws. WAIC is recomputed from the pooled draws; the DIC
# is the mean of the chains' DICs.
combine_chains <- function(fits)
{
  stack <- function(name) do.call(rbind, lapply(fits, `[[`, name))
  combined <- fits[[1]]
  combined$beta_draws  <- stack("beta_draws")
  combined$theta_draws <- stack("theta_draws")
  combined$loglik      <- stack("loglik")
  combined$tau_draws         <- unlist(lapply(fits, `[[`, "tau_draws"))
  combined$slope_scale_draws <- unlist(lapply(fits, `[[`, "slope_scale_draws"))

  interval <- function(draws) {
    out <- t(apply(draws, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE))
    colnames(out) <- c("2.5%", "97.5%")
    rownames(out) <- colnames(draws)
    out
  }
  combined$beta_mean   <- colMeans(combined$beta_draws)
  combined$beta_median <- apply(combined$beta_draws, 2, stats::median)
  combined$beta_ci     <- interval(combined$beta_draws)
  combined$theta_mean  <- colMeans(combined$theta_draws)
  combined$theta_ci    <- interval(combined$theta_draws)
  combined$waic <- waic(combined$loglik)
  combined$dic  <- list(dic = mean(sapply(fits, function(f) f$dic$dic)))
  combined$n_chains <- length(fits)
  combined
}


# Short printed summary of a fit.
print_fit <- function(fit, n_show = 10)
{
  cat("Model:", fit$model, "  n =", fit$settings$n, "  p =", fit$settings$p,
      "  stored draws =", nrow(fit$beta_draws), "\n")
  cat("WAIC =", round(fit$waic$waic, 1), "  DIC =", round(fit$dic$dic, 1), "\n")
  order_j <- order(-abs(fit$beta_mean))[seq_len(min(n_show, length(fit$beta_mean)))]
  cat("\nLargest coefficients (posterior mean and 95% interval):\n")
  print(round(cbind(mean = fit$beta_mean[order_j], fit$beta_ci[order_j, , drop = FALSE]), 3))
  invisible(fit)
}
