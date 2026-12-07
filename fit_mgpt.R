# =============================================================================
# fit_mgpt(): fit the model by MCMC
# =============================================================================
#
# Model (Section 2 of the paper):
#
#     G(log T_i) = x_i'beta + epsilon_i,   epsilon_i ~ N(0, 1),
#
#   G     increasing, with a Gaussian-process prior restricted to G' > 0;
#         the GP scale c has prior log c ~ N(log 12, 0.6^2)
#   beta  horseshoe prior
#
# Arguments
#   time      observed times (> 0): the event time, or the censoring time
#   status    1 if the event was observed, 0 if the time is censored
#   X         n x p matrix of covariates. Do not include a column of ones: the
#             location is absorbed by G. Standardise the columns first if they are
#             on different scales, as the horseshoe prior treats them alike.
#   model     "mgpt" (the default) or "lognormal_aft", which forces G to be a
#             straight line and gives the log-normal AFT comparator of the paper
#   n_burnin  iterations discarded at the start
#   n_iter    iterations kept after the burn-in
#   thin      keep every thin-th of those iterations
#   n_knots   number of knots for G (the paper uses 60)
#   knots     optional knot vector; by default 60 equally spaced knots over the
#             range of log(time), widened by 10% at each end
#   length_scale        GP length-scale; by default a quarter of the knot range
#   slope_scale_prior   mean and sd of the normal prior on log c
#   n_ess     elliptical slice steps on G per iteration
#   verbose   print progress
#
# Set the random seed with set.seed() before calling fit_mgpt(): the chain then
# starts from a random point drawn from the prior, and is fully reproducible.
#
# Returns a list; see the end of this function for its contents.

fit_mgpt <- function(time, status, X,
                     model = c("mgpt", "lognormal_aft"),
                     n_burnin = 1000, n_iter = 5000, thin = 1,
                     n_knots = 60, knots = NULL, length_scale = NULL,
                     slope_scale_prior = c(log(12), 0.6), n_ess = 5,
                     verbose = FALSE)
{
  model <- match.arg(model)
  X <- as.matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(p))

  # ---------------------------------------------------------------------------
  # Check the input
  # ---------------------------------------------------------------------------
  if (length(time) != n || length(status) != n) stop("time and status must have one value per row of X")
  if (any(time <= 0)) stop("times must be positive")
  if (!all(status %in% c(0, 1))) stop("status must be 0 (censored) or 1 (event)")
  if (any(apply(X, 2, function(column) diff(range(column)) == 0))) {
    stop("X has a constant column; remove it (G already contains an intercept)")
  }
  thin <- as.integer(thin)
  if (n_iter %% thin != 0) stop("n_iter must be a multiple of thin")
  n_ess <- as.integer(n_ess)
  if (n_ess < 1) stop("n_ess must be at least 1")
  if (!(length(slope_scale_prior) == 2 && slope_scale_prior[2] > 0)) {
    stop("slope_scale_prior must be c(mean, sd) of log c, with sd > 0")
  }

  start_time <- proc.time()
  log_time <- log(time)
  status <- as.numeric(status)
  is_event <- status == 1
  censored <- which(!is_event)

  # ---------------------------------------------------------------------------
  # Basis for G and its prior
  # ---------------------------------------------------------------------------
  if (is.null(knots)) knots <- default_knots(log_time, n_knots)
  check_knots(knots)
  n_knots <- length(knots)
  knot_range <- diff(range(knots))
  if (is.null(length_scale)) length_scale <- diff(range(knots)) / 4
  transformation <- make_transformation(model, knots)

  # theta = kernel_sd(c) * theta_unit, where theta_unit has prior N(0, Sigma1)
  # restricted to positive slopes: Sigma1 is the prior covariance with sigma_k = 1.
  kernel_sd <- function(slope_scale) kernel_sd_from_slope_scale(slope_scale, length_scale, knot_range)
  Sigma1 <- prior_covariance(knots, 1, length_scale)
  if (model == "lognormal_aft") {
    # theta = (zeta, b): independent priors with the GP's variances of G(u_1) and G'.
    Sigma1 <- diag(c(Sigma1[1, 1], Sigma1[2, 2]))
  }
  n_slopes    <- ncol(Sigma1) - 1          # K for mGPT, 1 for the AFT model
  chol_Sigma1 <- chol(Sigma1)
  zeta_prior  <- zeta_prior_parts(Sigma1)

  # Basis rows at the observed times; used for the likelihood of each stored draw.
  basis_obs      <- transformation$basis(log_time)
  derivative_obs <- transformation$derivative(log_time)

  # ---------------------------------------------------------------------------
  # Starting values: drawn at random from the prior
  # ---------------------------------------------------------------------------
  slope_scale <- exp(stats::rnorm(1, slope_scale_prior[1], slope_scale_prior[2]))
  theta <- kernel_sd(slope_scale) * draw_theta_unit_from_prior(chol_Sigma1)
  beta  <- stats::rnorm(p, 0, 2 / sqrt(p))
  initial_values <- list(theta = theta, beta = beta, slope_scale = slope_scale)

  log_c      <- log(slope_scale)
  theta_unit <- theta / kernel_sd(slope_scale)
  mu         <- as.vector(X %*% beta)

  # y holds the log event times; for censored subjects it is filled in each
  # iteration. basis and derivative are the matching rows of the basis matrices.
  y          <- log_time
  basis      <- basis_obs
  derivative <- derivative_obs
  XtX        <- crossprod(X)

  local_precision  <- rep(1, p)            # 1 / lambda_j^2
  global_precision <- 1                    # 1 / tau^2
  tau              <- 1

  # ---------------------------------------------------------------------------
  # Storage
  # ---------------------------------------------------------------------------
  n_total  <- n_burnin + n_iter
  n_stored <- n_iter %/% thin
  beta_draws        <- matrix(NA_real_, n_stored, p)
  theta_draws       <- matrix(NA_real_, n_stored, n_slopes + 1)
  loglik_draws      <- matrix(NA_real_, n_stored, n)
  tau_draws         <- numeric(n_stored)
  slope_scale_draws <- numeric(n_stored)
  ess_shrinks <- integer(n_total)
  ess_capped  <- 0L
  report_every <- max(1L, n_total %/% 10L)

  # ---------------------------------------------------------------------------
  # The sampler
  # ---------------------------------------------------------------------------
  for (iteration in seq_len(n_total)) {

    # 1. Fill in the log event times of the censored subjects.
    if (length(censored)) {
      y[censored] <- impute_censored_times(log_time[censored], mu[censored], theta, transformation)
      basis[censored, ]      <- transformation$basis(y[censored])
      derivative[censored, ] <- transformation$derivative(y[censored])
    }

    # 2. Local shrinkage of each beta_j.
    local_precision <- update_local_precisions(beta, local_precision, global_precision)

    # From here to step 6 beta is integrated out. The eigen-decomposition depends
    # only on the local precisions, so it is computed once for this iteration.
    eig <- horseshoe_eigen(X, local_precision, XtX)

    # 3. Global shrinkage, given z = G(y).
    global_precision <- update_global_precision(as.vector(basis %*% theta), eig, global_precision)

    # 4. The coefficients of G: elliptical slice sampling on theta_unit, for the
    #    current GP scale, then an exact draw of zeta = G(u_1).
    sd_now <- kernel_sd(exp(log_c))
    loglik <- function(th) loglik_theta(th, basis, derivative, eig, global_precision)
    for (step in seq_len(n_ess)) {
      result <- elliptical_slice_step(theta_unit, function(tu) loglik(sd_now * tu), chol_Sigma1)
      theta_unit <- result$theta
      ess_shrinks[iteration] <- ess_shrinks[iteration] + result$shrinks
      ess_capped <- ess_capped + result$capped
    }
    theta <- sd_now * theta_unit

    theta <- draw_zeta(theta, basis, eig, global_precision,
                       list(w = zeta_prior$w, v = zeta_prior$v * sd_now^2))
    theta_unit <- theta / sd_now

    # 5. The GP scale c: a non-centred and then a centred slice step on log c.
    log_c <- update_scale_noncentred(log_c, theta_unit, kernel_sd, slope_scale_prior, loglik)
    theta <- kernel_sd(exp(log_c)) * theta_unit
    log_c <- update_scale_centred(log_c, theta, chol_Sigma1, kernel_sd, slope_scale_prior)
    theta_unit <- theta / kernel_sd(exp(log_c))

    # 6. beta, given everything else.
    beta <- draw_beta(X, XtX, as.vector(basis %*% theta), local_precision, global_precision, eig)
    mu   <- as.vector(X %*% beta)
    tau  <- 1 / sqrt(global_precision)

    # 7. Rescale c, tau, beta and G together (see rescaling_log_density).
    residuals <- as.vector(basis %*% theta) - mu
    log_density <- rescaling_log_density(log_c, tau, sum(residuals^2), n, slope_scale_prior)
    s <- slice_step(0, log_density, width = 0.5)
    if (s != 0) {
      factor <- exp(s)
      log_c <- log_c + s
      theta <- factor * theta              # theta_unit is unchanged
      beta  <- factor * beta
      mu    <- factor * mu
      tau   <- factor * tau
      global_precision <- 1 / tau^2
    }

    # Store the draw.
    if (iteration > n_burnin && (iteration - n_burnin) %% thin == 0) {
      k <- (iteration - n_burnin) %/% thin
      beta_draws[k, ]   <- beta
      theta_draws[k, ]  <- theta
      loglik_draws[k, ] <- loglik_pointwise_fast(theta, mu, basis_obs, derivative_obs, is_event)
      tau_draws[k]         <- tau
      slope_scale_draws[k] <- exp(log_c)
    }
    if (verbose && iteration %% report_every == 0) {
      message(sprintf("fit_mgpt: iteration %d of %d", iteration, n_total))
    }
  }

  # ---------------------------------------------------------------------------
  # Summaries
  # ---------------------------------------------------------------------------
  interval <- function(draws) {
    out <- t(apply(draws, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE))
    colnames(out) <- c("2.5%", "97.5%")
    out
  }
  beta_mean  <- colMeans(beta_draws)
  theta_mean <- colMeans(theta_draws)
  beta_ci    <- interval(beta_draws)
  theta_ci   <- interval(theta_draws)
  colnames(theta_draws) <- if (model == "lognormal_aft") c("zeta", "slope") else c("zeta", paste0("xi", seq_len(n_knots)))
  colnames(beta_draws) <- colnames(X)
  names(beta_mean) <- colnames(X)
  rownames(beta_ci) <- colnames(X)

  list(
    model             = model,
    beta_mean         = beta_mean,                              # posterior mean of beta
    beta_median       = apply(beta_draws, 2, stats::median),
    beta_ci           = beta_ci,                                # 95% credible intervals
    theta_mean        = theta_mean,
    theta_ci          = theta_ci,
    beta_draws        = beta_draws,                             # one row per stored draw
    theta_draws       = theta_draws,
    tau_draws         = tau_draws,                              # horseshoe global scale
    slope_scale_draws = slope_scale_draws,                      # GP scale c
    loglik            = loglik_draws,                           # draws x subjects
    waic              = waic(loglik_draws),
    dic               = dic(loglik_draws, theta_mean, beta_mean, log_time, status, X, transformation),
    knots             = knots,
    length_scale      = length_scale,
    initial_values    = initial_values,
    settings          = list(n = n, p = p, n_burnin = n_burnin, n_iter = n_iter, thin = thin,
                             n_ess = n_ess, slope_scale_prior = slope_scale_prior),
    diagnostics       = list(ess_shrinks_mean = mean(ess_shrinks) / n_ess,
                             ess_capped = ess_capped,
                             runtime_seconds = unname((proc.time() - start_time)[["elapsed"]]))
  )
}
