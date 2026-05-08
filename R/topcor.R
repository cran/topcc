#' Calculate Topological correlation Coefficient (TCC) between two TDOs
#'
#' @param d1 Distance matrix of the first TDO.
#' @param d2 Distance matrix of the second TDO.
#' @param k A vector of three values: start, end, and step for the k parameter.
#'          e.g., k = c(1, 999, 6) generates k = 1, 7, 13, ...
#'
#' @return TCC value (mean Jaccard similarity over the k range).
#' @export
#' @references
#' Nie, Chun-Xiao. "Nonlinear correlation analysis of time series based on complex network similarity." International Journal of Bifurcation and Chaos 30.15 (2020): 2050225.
#' Nie, Chun-Xiao. "Topological similarity of time-dependent objects." Nonlinear Dynamics 111.1 (2023): 481-492.
#' @examples
#' x=rnorm(100,0,1)
#' y=x+rnorm(100,0,1)
#' tcc <- topcor(as.matrix(dist(x)), as.matrix(dist(y)), c(1,99,3))
topcor <- function(d1, d2, k) {
  n <- nrow(d1)                     # number of nodes
  k_vals <- seq(k[1], k[2], k[3])   # sequence of k parameters
  m <- length(k_vals)                # number of k values

  # Precompute sorted neighbor indices for each distance matrix
  ds1 <- t(apply(d1, 1, order))
  ds2 <- t(apply(d2, 1, order))

  jaccard <- numeric(m)              # store Jaccard for each k

  for (idx in seq_along(k_vals)) {
    ki <- k_vals[idx]

    # Special case: k = 0 (no edges)
    if (ki == 0) {
      jaccard[idx] <- 1               # both empty networks
      next
    }

    intersect_count <- 0              # number of common directed edges

    # Loop over nodes to compute intersection of neighbors
    for (i in 1:n) {
      # Neighbors of node i (exclude self, i.e., skip first column)
      neigh1 <- ds1[i, 2:(ki + 1)]
      neigh2 <- ds2[i, 2:(ki + 1)]

      # Count how many of neigh1 appear in neigh2
      intersect_count <- intersect_count + sum(neigh1 %in% neigh2)
    }

    # Total edges in one network = n * ki (directed, no self-loops)
    total_edges <- n * ki
    union_count <- 2 * total_edges - intersect_count
    jaccard[idx] <- intersect_count / union_count
  }

  tcc <- mean(jaccard)                # final TCC
  return(tcc)
}
