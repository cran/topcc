#' Significance test for TCC using shuffling (serial version)
#'
#' @param d1 Distance matrix of the first TDO.
#' @param d2 Distance matrix of the second TDO.
#' @param k Vector of parameters for generating kNN networks (see \code{tdotcc}).
#' @param nrand Number of random shufflings to generate null distribution.
#'
#' @return A list containing:
#'   \item{tcc}{Observed TCC value.}
#'   \item{z}{Z-score of observed TCC relative to null distribution.}
#'   \item{tcc_rand}{Vector of TCC values from random shufflings.}
#'   \item{p_value}{Two p-values: parametric (based on normal approximation) and empirical.}
#' @export
#' @importFrom stats dist pnorm sd
#' @examples
#' x=rnorm(40,0,1)
#' y=rnorm(40,0,1)
#' tcctest <- topcortest(as.matrix(dist(x)), as.matrix(dist(y)), c(1,39,2),20)
topcortest <- function(d1, d2, k, nrand) {
  # Observed TCC
  tcc_obs <- topcor(d1, d2, k)

  # Generate random TCC values by shuffling both TDOs
  tcc_rand <- replicate(nrand, {
    topcor(tdoshuffling(d1), tdoshuffling(d2), k)
  })

  # Compute Z-score and p-values
  mean_rand <- mean(tcc_rand)
  sd_rand <- sd(tcc_rand)
  z <- (tcc_obs - mean_rand) / sd_rand

  p_value_normal <- 1 - pnorm(z, mean = 0, sd = 1, lower.tail = TRUE)
  p_value_empirical <- mean(tcc_rand > tcc_obs)   # empirical p-value
  p_value <- c(p_value_normal, p_value_empirical)

  list(tcc = tcc_obs, z = z, tcc_rand = tcc_rand, p_value = p_value)
}
