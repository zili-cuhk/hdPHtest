#' Grambsch--Therneau-type score tests
#'
#' Score tests for adding the interaction of a covariate with `g(t)` to a Cox
#' model with constant coefficients. They are the procedures with which
#' [hdph_test()] is compared.
#'
#' `marginal_gt()` fits a univariate Cox model to each covariate and tests the
#' proportional hazards assumption of this marginal model. The marginal models
#' are in general not proportional, even if the joint model is.
#'
#' `multivariable_gt()` fits the Cox model with all covariates, which requires
#' that the number of covariates is small compared with the number of events,
#' and tests each covariate by [survival::cox.zph()].
#'
#' `postlasso_gt()` selects covariates by the lasso with the tuning parameter
#' chosen by cross-validation (package \pkg{glmnet}), refits the Cox model, and
#' applies [survival::cox.zph()] to the selected covariates.
#'
#' @inheritParams hdph_test
#' @param nfolds Number of folds of the cross-validation.
#' @return A data frame with one row per covariate, which contains the
#'   coefficient `beta` of the Cox model, the chi-squared `statistic` with one
#'   degree of freedom, its p-value `p`, and the logical column `bh`, which
#'   indicates the covariates rejected by the Benjamini--Hochberg procedure at
#'   level `q`. For `postlasso_gt()`, the columns are `selected` (chosen by the
#'   lasso), `p`, and `bh`.
#' @references
#' Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests and
#' diagnostics based on weighted residuals. *Biometrika* 81, 515--526.
#' @examples
#' set.seed(1)
#' dat <- simulate_hdph(n = 300, p = 20, scenario = "S1")
#' subset(marginal_gt(dat$X, dat$time, dat$status), bh)
#' subset(multivariable_gt(dat$X, dat$time, dat$status), bh)
#' @name gt_tests
NULL

#' @rdname gt_tests
#' @export
marginal_gt <- function(X, time, status, g = log, q = 0.1) {
  dat <- check_data(X, time, status); check_g(g, dat$time[dat$status > 0])
  gt_frame(marginal_gt_all(dat$X, dat$time, dat$status, gfun = g), dat, q)
}

#' @rdname gt_tests
#' @export
multivariable_gt <- function(X, time, status, g = log, q = 0.1) {
  dat <- check_data(X, time, status); check_g(g, dat$time[dat$status > 0])
  if (ncol(dat$X) >= sum(dat$status)) stop("the number of covariates must be smaller than the number of events", call. = FALSE)
  gt_frame(cox_gt_multi(dat$X, dat$time, dat$status, gfun = g), dat, q)
}

#' @rdname gt_tests
#' @export
postlasso_gt <- function(X, time, status, q = 0.1, nfolds = 10) {
  if (!requireNamespace("glmnet", quietly = TRUE)) stop("package 'glmnet' is required", call. = FALSE)
  dat <- check_data(X, time, status)
  r <- postlasso_cv(dat$X, dat$time, dat$status, q = q, nfolds = nfolds)
  if (!r$ok) stop("the Cox model with the selected covariates could not be fitted", call. = FALSE)
  data.frame(selected = seq_len(ncol(dat$X)) %in% r$S, p = r$p, bh = r$sel, row.names = colnames(dat$X))
}

gt_frame <- function(r, dat, q)
  data.frame(beta = as.numeric(r$beta), statistic = as.numeric(r$stat), p = as.numeric(r$p), bh = bh_select(as.numeric(r$p), q), row.names = colnames(dat$X))
