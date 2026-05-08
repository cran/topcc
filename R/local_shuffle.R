#' Generate local random permutation surrogates for a time series
#'
#' This function randomly shuffles the observations within a specified window
#' of a time series, leaving the rest unchanged. This is useful for creating
#' surrogates that preserve local structure outside the window while destroying
#' temporal order within it.
#'
#' @param s A numeric vector representing the time series.
#' @param w A numeric vector of length 2 giving the start and end indices of the window
#'          to be shuffled. The indices are inclusive, i.e., s[w[1]:w[2]] will be permuted.
#'
#' @return A numeric vector of the same length as s, with the values in the specified
#'         window randomly permuted.
#' @export
#'
#' @examples
#' s <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
#' # Shuffle indices 3 to 7
#' s_shuffled <- local_shuffle(s, c(3, 7))
#' print(s_shuffled)
#'
local_shuffle <- function(s, w) {
  # Ensure s is a vector
  if (!is.vector(s) || !is.numeric(s)) {
    stop("'s' must be a numeric vector.")
  }

  # Extract window bounds
  w1 <- w[1]
  w2 <- w[2]

  # Validate window indices
  n <- length(s)
  if (w1 < 1 || w2 > n || w1 > w2) {
    stop("Window indices must satisfy 1 <= w1 <= w2 <= length(s).")
  }

  # Create a copy of the original series
  s_shuffled <- s

  # Extract the window segment
  segment <- s[w1:w2]

  # Randomly permute the segment
  permuted_segment <- sample(segment)

  # Place the permuted segment back into the series
  s_shuffled[w1:w2] <- permuted_segment

  return(s_shuffled)
}
