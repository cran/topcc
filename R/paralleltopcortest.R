#' Significance test for TCC using shuffling (parallel version, with optional seed)
#'
#' @param d1 Distance matrix of the first TDO.
#' @param d2 Distance matrix of the second TDO.
#' @param k Vector of parameters for generating kNN networks.
#' @param nrand Number of random shufflings.
#' @param ncores Number of CPU cores to use. If \code{NULL}, uses all but one core.
#' @param seed Optional random seed for reproducibility. If \code{NULL} (default), no seed is set.
#'
#' @return A list containing observed TCC, Z-score, random TCC values, and p-values.
#' @export
#'
#' @examples
#' x=rnorm(40,0,1)
#' y=x+rnorm(40,0,1)
#' result <- paralleltopcortest(as.matrix(dist(x)), as.matrix(dist(y)), c(1,39,1),20, ncores = 2)
#' # Run with seed for reproducibility
#' result_repro <- paralleltopcortest(as.matrix(dist(x)), as.matrix(dist(y)),
#' c(1,39,6), 20,ncores = 2, seed = 123)
paralleltopcortest <- function(d1, d2, k, nrand, ncores = NULL, seed = NULL) {
  if (!requireNamespace("parallel", quietly = TRUE)) {
    stop("Package 'parallel' is required for parallel execution.")
  }

  if (is.null(ncores)) {
    ncores <- parallel::detectCores() - 1
    if (is.na(ncores) || ncores < 1) ncores <- 2
  }

  tcc_obs <- topcor(d1, d2, k)

  cl <- parallel::makeCluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  # Set random seed only if provided
  if (!is.null(seed)) {
    parallel::clusterSetRNGStream(cl, iseed = seed)
  }

  parallel::clusterExport(cl, c("topcor", "tdoshuffling", "d1", "d2", "k"),
                          envir = environment())

  tcc_rand <- parallel::parSapply(cl, 1:nrand, function(i) {
    topcor(tdoshuffling(d1), tdoshuffling(d2), k)
  })

  mean_rand <- mean(tcc_rand)
  sd_rand <- sd(tcc_rand)
  z <- (tcc_obs - mean_rand) / sd_rand

  p_value_normal <- 1 - pnorm(z, mean = 0, sd = 1, lower.tail = TRUE)
  p_value_empirical <- mean(tcc_rand > tcc_obs)
  p_value <- c(p_value_normal, p_value_empirical)

  list(tcc = tcc_obs, z = z, tcc_rand = tcc_rand, p_value = p_value)
}
