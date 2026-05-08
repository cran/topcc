#' Significance Test for Auto Topological Correlation Coefficient
#'
#' Tests the significance of ATCC values at given lags using random
#' shuffling. For time-series input (`type = "series"`) the observations
#' are permuted; for TDO input (`type = "tdo"`) the time labels of the
#' distance matrix are permuted via [`tdoshuffling()`].
#'
#' @param x A numeric vector (when `type = "series"`) or a square distance
#'   matrix (when `type = "tdo"`). If `type = "series"`, the Euclidean
#'   distance matrix is computed internally.
#' @param lags Integer vector of lag orders (default: `1`).
#' @param k1 Numeric scalar giving the step size for the k‑nearest neighbour
#'   filtration. See [`autotopcor()`] for details.
#' @param nrand Integer, number of random shuffles used to build the null
#'   distribution (default: `300`).
#' @param type Character string, either `"series"` (default) or `"tdo"`.
#'
#' @return A list with the following components:
#'   \item{tcc}{Numeric vector of observed ATCC values.}
#'   \item{z}{Z‑scores of the observed ATCC values relative to the null
#'     distribution.}
#'   \item{tcc_rand}{Numeric matrix of null ATCC values (rows = shuffles,
#'     columns = lags).}
#'   \item{p_value}{Numeric matrix with two rows: `"normal"` (p‑value based
#'     on normal approximation) and `"empirical"` (fraction of null values
#'     exceeding the observed value). Each column corresponds to a lag.}
#'
#' @seealso [`autotopcor()`], [`topcor()`], [`tdoshuffling()`].
#' @export
#'
#' @references
#' Nie, Chun-Xiao. "Unveiling complex nonlinear dynamics in stock markets through topological data analysis." Physica A: Statistical Mechanics and its Applications 680 (2025): 131025.
#' Nie, Chun-Xiao. "Persistence of return distribution sequence in financial markets." Communications in Nonlinear Science and Numerical Simulation 131 (2024): 107856.
#' @examples
#' set.seed(123)
#' x <- rnorm(50)
#' test_res <- autotopcortest(x, lags = 1, k1 = 2, nrand = 20,type="series")
autotopcortest <- function(x, lags = 1, k1, nrand = 300,
                           type = c("series", "tdo")) {
  type <- match.arg(type)

  # Generate one random realisation and compute ATCC for all lags
  atcc_rand_one <- function() {
    if (type == "series") {
      x_rand <- sample(x)
    } else {
      x_rand <- tdoshuffling(x)   # from tctest package
    }
    autotopcor(x_rand, lags = lags, k1 = k1, type = type)
  }

  # Observed ATCC
  tcc_obs <- autotopcor(x, lags = lags, k1 = k1, type = type)

  # Null distribution (matrix of size nrand × length(lags))
  tcc_rand <- replicate(nrand, atcc_rand_one())
  if (!is.matrix(tcc_rand)) {
    tcc_rand <- matrix(tcc_rand, nrow = length(lags))
  }
  tcc_rand <- t(tcc_rand)   # reshape to nrand rows

  mean_rand <- colMeans(tcc_rand)
  sd_rand   <- apply(tcc_rand, 2, stats::sd)

  z <- (tcc_obs - mean_rand) / sd_rand

  p_normal <- 1 - stats::pnorm(z, mean = 0, sd = 1, lower.tail = TRUE)
  p_emp <- colMeans(tcc_rand > rep(tcc_obs, each = nrand))

  list(
    tcc      = tcc_obs,
    z        = z,
    tcc_rand = tcc_rand,
    p_value  = rbind(normal = p_normal, empirical = p_emp)
  )
}
