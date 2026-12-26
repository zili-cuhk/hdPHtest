#' Selection rules for approximately standard normal statistics
#'
#' `liu_select()` applies the truncated threshold of Liu (2013) to two-sided
#' tests based on `z`. `bh_select()` applies the Benjamini--Hochberg procedure
#' to p-values.
#'
#' @param z Vector of test statistics that are approximately standard normal
#'   under the null hypothesis.
#' @param p Vector of p-values.
#' @param q Target false discovery rate.
#' @return A logical vector that indicates the rejected hypotheses.
#' @references
#' Liu, W. (2013). Gaussian graphical model estimation with false discovery rate
#' control. *Annals of Statistics* 41, 2948--2978.
#' @examples
#' set.seed(1)
#' z <- rnorm(200) + c(rep(5, 10), rep(0, 190))
#' which(liu_select(z, q = 0.1))
#' which(bh_select(2 * pnorm(-abs(z)), q = 0.1))
#' @export
liu_select <- function(z, q = 0.1) {
  p <- length(z); a <- abs(z)
  if (p < 3) return(a >= sqrt(2 * log(max(p, 2))))
  bp <- sqrt(2 * log(p) - 2 * log(log(p)))
  ## the ratio decreases between two observed values, so that the infimum over
  ## [0, b_p] is found at the observed values and at b_p
  for (t in c(sort(a[a <= bp]), bp)) {
    if (2 * p * pnorm(t, lower.tail = FALSE) / max(sum(a >= t), 1) <= q) return(a >= t)
  }
  a >= sqrt(2 * log(p))
}

#' @rdname liu_select
#' @export
bh_select <- function(p, q = 0.1) p.adjust(p, "BH") <= q

## mirror-statistic rule of Dai et al. (2023); plus = FALSE is their rule (no "+1")
mirror_select <- function(M, q, plus = FALSE) {
  for (t in sort(abs(M[M != 0]))) {
    if ((sum(M < -t) + plus) / max(sum(M > t), 1) <= q) return(M > t)
  }
  rep(FALSE, length(M))
}
