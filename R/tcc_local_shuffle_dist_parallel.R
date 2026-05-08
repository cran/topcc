#' Generate distribution of TCC values by repeatedly applying local shuffling (parallel)
#'
#' This function repeatedly applies local random permutation to two time series within a
#' specified window, computes the TCC for each shuffled pair using \code{tcc_local_shuffle},
#' and returns the distribution of TCC values over many repetitions. Parallel computing
#' is employed to accelerate the process.
#'
#' @param s1 Numeric vector, first time series.
#' @param s2 Numeric vector, second time series.
#' @param w Numeric vector of length 2 giving the start and end indices of the window to shuffle.
#' @param k Vector of parameters for TCC calculation (see \code{tdotcc}).
#' @param nrand Number of random shufflings to perform.
#' @param ncores Number of CPU cores to use. If \code{NULL}, uses all but one core.
#' @param seed Optional random seed for reproducibility. If \code{NULL}, no seed is set.
#'
#' @return A numeric vector of length \code{nrand} containing the TCC values from each shuffling.
#' @export
#'
#' @examples
#' \donttest{
#' s1 <- rnorm(100)
#' s2 <- rnorm(100)
#' tcc_dist <- tcc_local_shuffle_dist_parallel(s1, s2,
#' w = c(30, 70), k = c(1, 99, 2), nrand = 20, ncores = 2)
#' }
tcc_local_shuffle_dist_parallel <- function(s1, s2, w, k, nrand, ncores = NULL, seed = NULL) {
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required for parallel execution.")
  }

  # Auto-detect cores if not specified
  if (is.null(ncores)) {
    ncores <- parallel::detectCores() - 1
    if (is.na(ncores) || ncores < 1) ncores <- 2
  }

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

  # Set up cluster
  cl <- parallel::makeCluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  # Set random seed for reproducibility if provided
  if (!is.null(seed)) {
    parallel::clusterSetRNGStream(cl, iseed = seed)
  }

  # Export required functions to workers
  required_funcs <- c("tcc_local_shuffle", "local_shuffle", "topcor")
  for (f in required_funcs) {
    if (!exists(f, mode = "function")) {
      stop(paste("Function", f, "not found. Please define it before running."))
    }
  }
  parallel::clusterExport(cl,
                          c("tcc_local_shuffle", "local_shuffle", "topcor","s1", "s2", "w", "k"),
                          envir = environment())

  # Parallel computation
  tcc_rand <- parallel::parSapply(cl, 1:nrand, function(i) {
    tcc_local_shuffle(s1, s2, w, k)
  })

  return(tcc_rand)
}
