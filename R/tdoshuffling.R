#' Generate surrogates by shuffling (random permutation) of rows and columns.
#'
#' @param d A distance matrix (square, symmetric).
#'
#' @return The shuffled distance matrix (same dimensions, permuted rows and columns).
#' @export
#'
#' @examples
#' data("indextest")
#' r=diff(log(as.matrix(indextest[,c(2,3)])))
#' d_shuf <- tdoshuffling(as.matrix(dist(r[,1])))
tdoshuffling <- function(d) {
  # Use sample.int for slightly faster integer sampling
  idx <- sample.int(nrow(d))
  # Return permuted matrix; drop = FALSE ensures matrix output even for 1x1
  d[idx, idx, drop = FALSE]
}
