# =============================================================================
# The transformation G and its basis
# =============================================================================
#
# mGPT models the log survival time y = log T through
#
#     G(y) = x'beta + epsilon,    epsilon ~ N(0, 1),
#
# where G is an unknown increasing function. Following Maatouk and Bay (2017),
# G is written with a finite basis on knots u_1 < u_2 < ... < u_K:
#
#     G(y) = zeta + xi_1 kappa_1(y) + ... + xi_K kappa_K(y).
#
# Here h_j is the "hat" function that is 1 at knot u_j and falls linearly to 0
# at the neighbouring knots, and kappa_j(y) is the integral of h_j from u_1 to y.
# With this basis
#
#   * zeta  = G(u_1), the value of G at the first knot;
#   * xi_j  = G'(u_j), the slope of G at knot j;
#   * G'(y) is the straight-line interpolation of the slopes xi_1, ..., xi_K,
#     so G is increasing everywhere exactly when every xi_j > 0.
#
# Below the first knot and above the last knot, G continues as a straight line
# with slope xi_1 and xi_K. All the coefficients are kept in one vector
#
#     theta = (zeta, xi_1, ..., xi_K).
#
# The log-normal AFT comparator in the paper is the same model with G a straight
# line, G(y) = zeta + b (y - u_1) with b > 0, so theta = (zeta, b). Both models
# are handled by the "transformation" object made by make_transformation() at the
# end of this file, so that the sampler does not need to know which one it fits.


# Default knots: equally spaced over the range of the observed log times,
# widened by 10% of that range at each end.
default_knots <- function(log_time, n_knots = 60, pad = 0.1)
{
  time_range <- range(log_time)
  width <- diff(time_range)
  if (!is.finite(width) || width <= 0) {
    stop("the log times must contain at least two distinct finite values")
  }
  seq(time_range[1] - pad * width, time_range[2] + pad * width, length.out = n_knots)
}


check_knots <- function(knots)
{
  if (length(knots) < 3 || any(!is.finite(knots)) || any(diff(knots) <= 0)) {
    stop("knots must be a finite, strictly increasing vector of length 3 or more")
  }
  invisible(knots)
}


# Basis matrix for G: one row per value of y, columns [1, kappa_1(y), ..., kappa_K(y)].
# So G(y) = basis_matrix %*% theta.
monotone_basis <- function(y, knots)
{
  K <- length(knots)
  gaps <- diff(knots)                       # u_{j+1} - u_j, for j = 1, ..., K-1

  # Hat j rises on [u_{j-1}, u_j] and falls on [u_j, u_{j+1}]. For the first and
  # last hat one of these halves is missing, which is coded as a length of 0.
  left_length  <- c(0, gaps)
  right_length <- c(gaps, 0)
  left_knot    <- c(knots[1], knots[-K])    # u_{j-1}  (u_1 for the first hat)
  right_knot   <- c(knots[-1], knots[K])    # u_{j+1}  (u_K for the last hat)

  # Lay everything out as n x K matrices: row i is y_i, column j is hat j.
  n <- length(y)
  Y           <- matrix(y, n, K)
  LEFT_KNOT   <- matrix(left_knot, n, K, byrow = TRUE)
  KNOT        <- matrix(knots, n, K, byrow = TRUE)
  RIGHT_KNOT  <- matrix(right_knot, n, K, byrow = TRUE)
  LEFT_LENGTH <- matrix(left_length, n, K, byrow = TRUE)
  RIGHT_LENGTH <- matrix(right_length, n, K, byrow = TRUE)

  # Area under the rising half of hat j, from u_{j-1} up to y (capped at u_j).
  # The rising half has slope 1 / left_length, so the area is distance^2 / (2 left_length).
  distance_up <- pmin(pmax(Y, LEFT_KNOT), KNOT) - LEFT_KNOT
  area_rising <- ifelse(LEFT_LENGTH > 0,
                        distance_up^2 / (2 * pmax(LEFT_LENGTH, 1e-300)), 0)

  # Area under the falling half of hat j, from u_j up to y (capped at u_{j+1}):
  # the whole triangle (right_length / 2) minus the part beyond y.
  distance_left <- RIGHT_KNOT - pmin(pmax(Y, KNOT), RIGHT_KNOT)
  area_falling <- ifelse(RIGHT_LENGTH > 0,
                         (RIGHT_LENGTH^2 - distance_left^2) / (2 * pmax(RIGHT_LENGTH, 1e-300)), 0)

  kappa <- area_rising + area_falling

  # Outside the knots the end hats are taken to be 1, so G is linear there.
  kappa[, 1] <- kappa[, 1] + pmin(y - knots[1], 0)   # below u_1
  kappa[, K] <- kappa[, K] + pmax(y - knots[K], 0)   # above u_K

  cbind(1, kappa)
}


# Basis matrix for the derivative G': columns [0, h_1(y), ..., h_K(y)].
# So G'(y) = derivative_matrix %*% theta.
monotone_basis_derivative <- function(y, knots)
{
  K <- length(knots)
  gaps <- diff(knots)

  # Infinite lengths make the end hats flat (equal to 1) beyond the end knots.
  left_length  <- c(Inf, gaps)
  right_length <- c(gaps, Inf)
  left_knot    <- c(-Inf, knots[-K])
  right_knot   <- c(knots[-1], Inf)

  n <- length(y)
  Y <- matrix(y, n, K)
  rising  <- (Y - matrix(left_knot, n, K, byrow = TRUE)) / matrix(left_length, n, K, byrow = TRUE)
  falling <- (matrix(right_knot, n, K, byrow = TRUE) - Y) / matrix(right_length, n, K, byrow = TRUE)
  KNOT <- matrix(knots, n, K, byrow = TRUE)

  hat <- ifelse(Y <= KNOT, rising, falling)
  hat[, 1] <- ifelse(y <= knots[1], 1, hat[, 1])     # first hat is 1 below u_1
  hat[, K] <- ifelse(y >= knots[K], 1, hat[, K])     # last hat is 1 above u_K
  hat <- pmin(pmax(hat, 0), 1)
  hat[is.nan(hat)] <- 1                              # Inf / Inf at the end knots

  cbind(0, hat)
}


# Inverse of G: the y with G(y) = z. It exists because every xi_j > 0.
# Between two knots G' is a straight line, so G is a quadratic and the inverse
# has a closed form. Outside the knots G is a straight line.
monotone_inverse <- function(z, theta, knots)
{
  slopes <- theta[-1]
  if (any(slopes <= 0)) stop("G can only be inverted when all slopes xi_j are positive")

  K <- length(knots)
  G_at_knots <- as.vector(monotone_basis(knots, knots) %*% theta)
  interval <- findInterval(z, G_at_knots)            # 0 = below u_1, K = above u_K

  y <- numeric(length(z))
  below  <- interval == 0
  above  <- interval >= K
  inside <- !below & !above

  y[below] <- knots[1] + (z[below] - G_at_knots[1]) / slopes[1]
  y[above] <- knots[K] + (z[above] - G_at_knots[K]) / slopes[K]

  if (any(inside)) {
    m <- interval[inside]
    gap <- knots[m + 1] - knots[m]
    # On [u_m, u_{m+1}], with s = y - u_m:  G = G(u_m) + b s + a s^2.
    a <- (slopes[m + 1] - slopes[m]) / (2 * gap)
    b <- slopes[m]
    rise <- z[inside] - G_at_knots[m]
    discriminant <- pmax(b^2 + 4 * a * rise, 0)
    # Root of a s^2 + b s - rise = 0, written in the form that stays accurate when a is near 0.
    s <- 2 * rise / (b + sqrt(discriminant))
    y[inside] <- knots[m] + pmin(pmax(s, 0), gap)
  }
  y
}


# A "transformation" collects what the sampler needs to know about G:
#   basis(y)       matrix with G(y) = basis(y) %*% theta
#   derivative(y)  matrix with G'(y) = derivative(y) %*% theta
#   inverse(z, theta)  the y with G(y) = z
# model = "mgpt": the monotone basis above.
# model = "lognormal_aft": G(y) = zeta + b (y - u_1), with theta = (zeta, b).
make_transformation <- function(model = c("mgpt", "lognormal_aft"), knots)
{
  model <- match.arg(model)
  check_knots(knots)

  if (model == "mgpt") {
    return(list(
      model      = model,
      knots      = knots,
      basis      = function(y) monotone_basis(y, knots),
      derivative = function(y) monotone_basis_derivative(y, knots),
      inverse    = function(z, theta) monotone_inverse(z, theta, knots)
    ))
  }

  first_knot <- knots[1]
  list(
    model      = model,
    knots      = knots,
    basis      = function(y) cbind(1, y - first_knot),
    derivative = function(y) cbind(0, rep(1, length(y))),
    inverse    = function(z, theta) {
      if (theta[2] <= 0) stop("the slope b must be positive")
      first_knot + (z - theta[1]) / theta[2]
    }
  )
}


# Convenience functions: G(y) and G'(y) for coefficients theta.
G_value      <- function(y, theta, transformation) as.vector(transformation$basis(y) %*% theta)
G_derivative <- function(y, theta, transformation) as.vector(transformation$derivative(y) %*% theta)
