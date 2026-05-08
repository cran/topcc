#' Auto Topological Correlation Coefficient (ATCC)
#'
#' Computes the auto topological correlation coefficient for a time series
#' or a time-dependent object (TDO) at given lags. For each lag, the original
#' input is split into two overlapping segments shifted by the lag, and the
#' topological correlation coefficient (TCC) between the two segments is
#' returned.
#'
#' @param x A numeric vector (when `type = "series"`) or a square distance
#'   matrix (when `type = "tdo"`). If `type = "series"`, the Euclidean
#'   distance matrix is computed internally.
#' @param lags Integer vector of lag orders (default: `1`). All values must
#'   be strictly less than the length (or dimension) of `x`.
#' @param k1 Numeric scalar giving the step size for the k‑nearest neighbour
#'   filtration. Internally, for a given lag and original size `n`, the
#'   vector `k` passed to [`topcor()`] is constructed as
#'   `c(1, n - lag - 1, k1)`.
#' @param type Character string, either `"series"` (default) or `"tdo"`.
#'
#' @return A numeric vector of ATCC values, one for each element of `lags`.
#'
#' @seealso [`topcor()`] for the underlying topological correlation
#'   computation.
#' @export
#'
#' @references
#' Nie, Chun-Xiao. "Unveiling complex nonlinear dynamics in stock markets through topological data analysis." Physica A: Statistical Mechanics and its Applications 680 (2025): 131025.
#' Nie, Chun-Xiao. "Persistence of return distribution sequence in financial markets." Communications in Nonlinear Science and Numerical Simulation 131 (2024): 107856.
#' @examples
#' set.seed(123)
#' x <- rnorm(50)
#' atcc <- autotopcor(x, lags = 1:3, k1 = 2)
#'
#' # Using a pre‑computed distance matrix (TDO)
#' D <- as.matrix(dist(x))
#' atcc_tdo <- autotopcor(D, lags = 1:3, k1 = 2, type = "tdo")
autotopcor <- function(x, lags = 1, k1, type = c("series", "tdo")) {
  type <- match.arg(type)

  # Build full distance matrix (if needed) and determine n
  if (type == "series") {
    n <- length(x)
    D <- as.matrix(stats::dist(x))
  } else {
    if (!is.matrix(x) || nrow(x) != ncol(x))
      stop("For type = 'tdo', x must be a square distance matrix.")
    D <- x
    n <- nrow(D)
  }

  # Compute ATCC for each lag
  sapply(lags, function(lag) {
    if (lag >= n)
      stop("Lag must be less than the length of the series/distance matrix.")
    # Construct k vector from k1 and original length n
    k_vec <- c(1, n - lag - 1, k1)
    # Indices of the two segments
    idx1 <- seq_len(n - lag)
    idx2 <- seq(lag + 1, n)
    d1 <- D[idx1, idx1, drop = FALSE]
    d2 <- D[idx2, idx2, drop = FALSE]
    topcor(d1, d2, k_vec)
  })
}
