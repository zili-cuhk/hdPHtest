#' Test the proportional hazards assumption in a high-dimensional Cox model
#'
#' Tests, for every covariate, whether its effect in a joint Cox model is
#' constant over time. The working model is
#' \deqn{h(t \mid X) = h_0(t) \exp\{X^\top\beta + \tilde g(t) X^\top\gamma\},}{h(t | X) = h_0(t) exp{X'beta + g(t) X'gamma},}
#' where \eqn{\tilde g} is the time function `g`, centred and scaled over the
#' event times. Covariate \eqn{j} has proportional hazards if
#' \eqn{\gamma_j = 0}.
#'
#' The procedure consists of the following steps.
#' 1. The parameter is estimated by the lasso with the tuning parameter
#'    `lambda` and is refitted on the selected coefficients.
#' 2. The score of every \eqn{\gamma_j} is decorrelated from the other
#'    coefficients by a nodewise lasso with the tuning parameter `lambda / 2`,
#'    which gives the statistics \eqn{z_j}.
#' 3. The global hypothesis that all covariates have proportional hazards is
#'    tested by the max test, which is based on \eqn{\max_j |z_j|} and a
#'    multiplier bootstrap, and by the sum test, which is based on the
#'    studentized sum of the \eqn{z_j^2}.
#' 4. If the max test rejects at level `alpha`, the covariates with
#'    non-proportional hazards are identified with the target false discovery
#'    rate `q`. This step uses a second set of statistics, computed from the
#'    lasso with `0.7 * lambda` without the refit and from the nodewise lasso
#'    with `3 * lambda`, and either the truncated threshold of Liu (2013) or
#'    the Benjamini--Hochberg procedure.
#'
#' The procedure requires distinct event times. Tied times are separated by
#' increments that are much smaller than the gaps between the observed times.
#'
#' @param X Numeric matrix of covariates with one row per subject.
#' @param time Observed times, which must be positive for the default `g`.
#' @param status Event indicators (1 for an event, 0 for censoring).
#' @param g Time function. The default is the logarithm.
#' @param lambda Tuning parameter of the lasso. The default is
#'   [hdph_lambda()].
#' @param q Target false discovery rate of the identification step.
#' @param alpha Level of the max test that precedes the identification step.
#' @param B Number of bootstrap draws of the max test.
#' @param standardize Should the covariates be centred and scaled to unit
#'   variance? The default value of `lambda` assumes standardized covariates.
#'
#' @return An object of class `"hdph_test"`, which is a list with the elements
#' \item{global}{Data frame with the statistics and p-values of the max test
#'   and the sum test.}
#' \item{covariates}{Data frame with one row per covariate, which contains the
#'   statistic `z` with its p-value `p`, the one-step estimate `estimate` of
#'   the change of the log hazard ratio per standard deviation of `g` with its
#'   standard error `se`, the statistic `z_id` of the identification step with
#'   its p-value `p_id`, and the logical columns `liu` and `bh`, which indicate
#'   the covariates that are identified by the two rules.}
#' \item{selected}{List with the names of the identified covariates for both
#'   rules.}
#' \item{gate}{Did the max test reject at level `alpha`?}
#' \item{coefficients}{Matrix with the refitted estimates of \eqn{\beta} and
#'   \eqn{\gamma}.}
#' \item{lambda, n, p, events, q, alpha, B, call}{Settings and dimensions.}
#'
#' @references
#' Liu, W. (2013). Gaussian graphical model estimation with false discovery rate
#' control. *Annals of Statistics* 41, 2948--2978.
#'
#' Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests and
#' diagnostics based on weighted residuals. *Biometrika* 81, 515--526.
#'
#' @seealso [marginal_gt()], [multivariable_gt()], and [postlasso_gt()] for
#'   classical tests.
#' @examples
#' set.seed(1)
#' dat <- simulate_hdph(n = 400, p = 100, scenario = "S1")
#' fit <- hdph_test(dat$X, dat$time, dat$status)
#' fit
#' fit$selected$liu
#' dat$nonproportional      # covariates with time-varying effects
#' @export
hdph_test <- function(X, time, status, g = log, lambda = NULL, q = 0.1, alpha = 0.05, B = 1000,
                      standardize = TRUE) {
  cl <- match.call()
  dat <- check_data(X, time, status, standardize)
  n <- nrow(dat$X); p <- ncol(dat$X)
  if (p < 2) stop("'X' must have at least two columns", call. = FALSE)
  if (is.null(lambda)) lambda <- hdph_lambda(n, p)
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda <= 0)
    stop("'lambda' must be a positive number", call. = FALSE)
  if (B < 1) stop("'B' must be at least 1", call. = FALSE)
  check_g(g, dat$time[dat$status > 0])

  o <- fs_dc_ph_tests(dat$X, dat$time, dat$status, lambda, B = B, gfun = g)
  z_id <- fs_id_ph_stats(dat$X, dat$time, dat$status, lambda, gfun = g)
  p_id <- 2 * pnorm(-abs(z_id)); gate <- o$p_max <= alpha
  nm <- colnames(dat$X); se <- 1 / sqrt(n * o$sig2)
  tab <- data.frame(z = o$z, p = o$pval, estimate = o$z * se, se = se, z_id = z_id, p_id = p_id,
                    liu = gate & liu_select(z_id, q), bh = gate & bh_select(p_id, q), row.names = nm)
  th <- matrix(o$theta, p, 2, dimnames = list(nm, c("beta", "gamma")))
  structure(list(global = data.frame(statistic = c(o$Tmax, o$TQ), p = c(o$p_max, o$p_sum), row.names = c("max", "sum")),
                 covariates = tab, selected = list(liu = nm[tab$liu], bh = nm[tab$bh]), gate = gate, coefficients = th,
                 lambda = lambda, n = n, p = p, events = o$events, q = q, alpha = alpha, B = B, call = cl),
            class = "hdph_test")
}

#' Default tuning parameter of the lasso
#'
#' The default is \eqn{0.09 \{400 \log(2p) / (n \log 400)\}^{1/2}}, which was
#' chosen by simulation for standardized covariates.
#'
#' @param n Number of subjects.
#' @param p Number of covariates.
#' @return The value of the tuning parameter.
#' @examples
#' hdph_lambda(400, 200)
#' @export
hdph_lambda <- function(n, p) 0.09 * sqrt(400 / n) * sqrt(log(2 * p) / log(400))

#' @param x An object of class `"hdph_test"`.
#' @param digits Number of significant digits.
#' @param ... Further arguments, which are ignored by `print()` and passed to
#'   [graphics::plot.default()] by `plot()`.
#' @rdname hdph_test
#' @export
print.hdph_test <- function(x, digits = 3, ...) {
  cat("Proportional hazards assumption in a high-dimensional Cox model\n\n")
  cat(sprintf("n = %d, events = %d, p = %d, lambda = %.4f\n\n", x$n, x$events, x$p, x$lambda))
  pm <- if (x$global["max", "p"] == 0) sprintf("< %.2g", 1 / x$B) else sprintf("= %s", format(x$global["max", "p"], digits = digits))
  cat("Global tests\n")
  cat(sprintf("  max test: statistic %.2f, p %s (%d bootstrap draws)\n", x$global["max", "statistic"], pm, x$B))
  cat(sprintf("  sum test: statistic %.2f, p = %s\n\n", x$global["sum", "statistic"], format(x$global["sum", "p"], digits = digits)))
  if (!x$gate) {
    cat(sprintf("The max test does not reject at level %g, so that no covariate is identified.\n", x$alpha))
  } else {
    cat(sprintf("Covariates with non-proportional hazards (target FDR %g)\n", x$q))
    tab <- x$covariates[x$covariates$liu | x$covariates$bh, , drop = FALSE]
    if (nrow(tab)) print(tab[order(-abs(tab$z_id)), ], digits = digits) else cat("  none\n")
  }
  invisible(x)
}

#' @rdname hdph_test
#' @export
plot.hdph_test <- function(x, ...) {
  tab <- x$covariates; s <- tab$liu | tab$bh; a <- list(...)
  d <- list(x = seq_len(x$p), y = tab$z_id, xlab = "covariate", ylab = "statistic of the identification step",
            pch = 16, cex = 0.6, col = "grey60", ylim = range(tab$z_id) + c(-0.1, 0.1) * diff(range(tab$z_id)))
  do.call(graphics::plot.default, utils::modifyList(d, a))
  abline(h = 0, col = "grey80")
  if (any(s)) {
    points(which(s), tab$z_id[s], pch = 16, col = "#1f5f99")
    graphics::text(which(s), tab$z_id[s], rownames(tab)[s], pos = ifelse(tab$z_id[s] > 0, 3, 1), cex = 0.7, xpd = NA)
  }
  invisible(x)
}

## ----- checks of the arguments ------------------------------------------------------------------------------
check_data <- function(X, time, status, standardize = FALSE) {
  if (is.data.frame(X)) X <- as.matrix(X)
  if (!is.matrix(X) || !is.numeric(X)) stop("'X' must be a numeric matrix", call. = FALSE)
  n <- nrow(X); time <- as.numeric(time); status <- as.numeric(status)
  if (length(time) != n || length(status) != n) stop("'time' and 'status' must have one entry per row of 'X'", call. = FALSE)
  if (!all(is.finite(X)) || !all(is.finite(time)) || anyNA(status)) stop("missing or infinite values are not allowed", call. = FALSE)
  if (!all(status %in% 0:1)) stop("'status' must be 0 or 1", call. = FALSE)
  if (any(time <= 0)) stop("'time' must be positive", call. = FALSE)
  if (sum(status) < 5) stop("at least five events are required", call. = FALSE)
  s <- apply(X, 2, function(x) max(x) - min(x))
  if (any(s == 0)) stop("constant column(s) in 'X': ", paste(utils::head(which(s == 0), 10), collapse = ", "), call. = FALSE)
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  if (anyDuplicated(colnames(X))) colnames(X) <- make.unique(colnames(X))
  if (standardize) { nm <- dimnames(X); X <- scale(X); attr(X, "scaled:center") <- attr(X, "scaled:scale") <- NULL; dimnames(X) <- nm }
  list(X = X, time = separate_ties(time, status), status = status)
}

## tied times are separated by increments that are small compared with the gaps between distinct times; events
## come before censored observations at the same time, as usual
separate_ties <- function(time, status) {
  if (!anyDuplicated(time)) return(time)
  o <- order(time, -status); t <- time[o]; k <- stats::ave(seq_along(t), t, FUN = seq_along) - 1
  gap <- min(diff(sort(unique(t))), t[1]); t <- t + k * gap * 1e-3 / max(k)
  out <- time; out[o] <- t; out
}

check_g <- function(g, times) {
  if (!is.function(g)) stop("'g' must be a function", call. = FALSE)
  v <- g(sort(times))
  if (length(v) != length(times) || !all(is.finite(v))) stop("'g' must return one finite value per event time", call. = FALSE)
  if (max(v) - min(v) <= 0) stop("'g' must not be constant over the event times", call. = FALSE)
}
