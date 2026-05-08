#' Calculate TCC after local random permutation of two time series within a window
#'
#' This function applies local shuffling to two time series within a specified window,
#' computes Euclidean distance matrices for the shuffled series, and calculates the TCC
#' between them using the tdotcc function.
#'
#' @param s1 Numeric vector, first time series.
#' @param s2 Numeric vector, second time series.
#' @param w Numeric vector of length 2 giving the start and end indices of the window to shuffle.
#' @param k Vector of parameters for TCC calculation (see \code{tdotcc}).
#'
#' @return The TCC value computed from the locally shuffled series.
#' @export
#'
#' @examples
#' s1 <- rnorm(100)
#' s2 <- rnorm(100)
#' tcc_val <- tcc_local_shuffle(s1, s2, w = c(30, 70), k = c(1, 99, 2))
tcc_local_shuffle <- function(s1, s2, w, k) {
  # Input validation
  if (!is.vector(s1) || !is.numeric(s1) || !is.vector(s2) || !is.numeric(s2)) {
    stop("s1 and s2 must be numeric vectors.")
  }
  if (length(s1) != length(s2)) {
    stop("s1 and s2 must have the same length.")
  }
  n <- length(s1)
  w1 <- w[1]
  w2 <- w[2]
  if (w1 < 1 || w2 > n || w1 > w2) {
    stop("Window indices must satisfy 1 <= w1 <= w2 <= length(s1).")
  }

  # Apply local shuffle to both series
  s1_shuf <- local_shuffle(s1, w)
  s2_shuf <- local_shuffle(s2, w)

  # Compute Euclidean distance matrices
  d1 <- as.matrix(dist(s1_shuf, method = "euclidean"))
  d2 <- as.matrix(dist(s2_shuf, method = "euclidean"))

  # Calculate TCC
  topcor(d1, d2, k)
}
