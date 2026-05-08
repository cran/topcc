#' Sliding window TCC significance test using local random permutation surrogates
#'
#' This function slides a window of fixed length over two time series, and for each window
#' position it generates a distribution of TCC values under local random permutations
#' (shuffling values within that window). The observed TCC (based on the original full series)
#' is then compared to each window-specific distribution to compute a z-score.
#'
#' @param s1 Numeric vector, first time series.
#' @param s2 Numeric vector, second time series.
#' @param l1 Window length (number of consecutive observations to shuffle).
#' @param l2 Step size (shift) between consecutive windows.
#' @param k Vector of parameters for TCC calculation (see \code{tdotcc}).
#' @param nrand Number of random shufflings per window.
#' @param ncores Number of CPU cores to use for parallel computation within each window.
#'               Passed to \code{tcc_local_shuffle_dist_parallel}.
#' @param seed Optional base random seed for reproducibility. If provided, each window
#'             will use a distinct seed = \code{seed + window_index}. If \code{NULL},
#'             no seed is set (results will vary between runs).
#'
#' @return A list with the following components:
#'   \item{windows}{A matrix with two columns: start and end indices of each window.}
#'   \item{tcc_obs}{The observed TCC value for the full unshuffled series.}
#'   \item{tcc_dist}{A list of length equal to number of windows, each element being a
#'                   numeric vector of length \code{nrand} containing TCC values from
#'                   local shuffling for that window.}
#'   \item{z_scores}{A numeric vector of z-scores for each window,
#'                   computed as (tcc_obs - mean(tcc_dist[[i]])) / sd(tcc_dist[[i]]).}
#' @export
#'
#' @examples
#' \donttest{
#' s1 <- rnorm(40)
#' s2 <- rnorm(40)
#' result <- sliding_window_tcc_test(s1, s2, l1 = 10,
#' l2 = 5,k = c(1, 39, 1), nrand = 20, ncores = 2, seed = 123)
#' }
sliding_window_tcc_test <- function(s1, s2, l1, l2, k, nrand, ncores = NULL, seed = NULL) {
  # Input validation
  if (!is.vector(s1) || !is.numeric(s1) || !is.vector(s2) || !is.numeric(s2)) {
    stop("s1 and s2 must be numeric vectors.")
  }
  if (length(s1) != length(s2)) {
    stop("s1 and s2 must have the same length.")
  }
  n <- length(s1)
  if (l1 <= 0 || l2 <= 0) stop("l1 and l2 must be positive.")
  if (l1 > n) stop("Window length l1 cannot exceed series length.")

  # Generate window start positions
  starts <- seq(1, n - l1 + 1, by = l2)
  if (length(starts) == 0) stop("No complete windows can be formed with given parameters.")

  # Create window matrix (start, end)
  windows <- cbind(start = starts, end = starts + l1 - 1)

  # Compute observed TCC on the full original series
  d1_orig <- as.matrix(dist(s1, method = "euclidean"))
  d2_orig <- as.matrix(dist(s2, method = "euclidean"))
  tcc_obs <- topcor(d1_orig, d2_orig, k)

  # Initialize list to store distributions
  tcc_dist <- vector("list", length = nrow(windows))

  # Loop over windows (sequential; each window internally uses parallel computation)
  for (i in seq_along(tcc_dist)) {
    w <- windows[i, ]
    # If a base seed is provided, use a window-specific seed
    current_seed <- if (!is.null(seed)) seed + i else NULL

    # Generate surrogate TCC distribution for this window
    tcc_dist[[i]] <- tcc_local_shuffle_dist_parallel(
      s1 = s1, s2 = s2, w = w, k = k,
      nrand = nrand, ncores = ncores, seed = current_seed
    )
  }

  # Compute z-scores for each window
  z_scores <- sapply(tcc_dist, function(dist) {
    mu <- mean(dist)
    sigma <- sd(dist)
    if (sigma == 0) {
      # If all values are identical (rare case), return NA or 0/inf
      # Here we return NA to indicate undefined z-score
      return(NA_real_)
    } else {
      return((tcc_obs - mu) / sigma)
    }
  })

  # Return results
  list(
    windows = windows,
    tcc_obs = tcc_obs,
    tcc_dist = tcc_dist,
    z_scores = z_scores
  )
}
