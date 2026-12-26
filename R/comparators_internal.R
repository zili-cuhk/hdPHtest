## ----- comparators ---------------------------------------------------------------
## (i) Marg-GT: univariate Cox model for each covariate and the 1-df score test for adding
##     X_j g(t) (the Grambsch-Therneau-type test of survival::cox.zph); all covariates at once.
marginal_gt_all <- function(X, Y, d, gfun = log, maxit = 30, tol = 1e-10) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  o <- order(-Y); Xs <- X[o, , drop = FALSE]; ev <- which(d[o] > 0)
  csum <- function(A) { A <- apply(A, 2, cumsum); dim(A) <- c(n, p); A[ev, , drop = FALSE] }
  pieces <- function(b) {
    A <- Xs * rep(b, each = n); A <- A - rep(apply(A, 2, max), each = n); E <- exp(A)
    S0 <- csum(E); S1 <- csum(E * Xs); S2 <- csum(E * Xs * Xs)
    xb <- S1 / S0
    list(xb = xb, V = S2 / S0 - xb^2)
  }
  b <- numeric(p); active <- rep(TRUE, p)
  for (it in seq_len(maxit)) {             # Newton for each covariate; stops covariate-wise
    s <- pieces(b)
    st <- colSums(Xs[ev, , drop = FALSE] - s$xb) / colSums(s$V)
    b[active] <- b[active] + st[active]
    active <- active & abs(st) >= tol
    if (!any(active)) break
  }
  s <- pieces(b); g <- gfun(Y[o][ev])
  Ug <- colSums(g * (Xs[ev, , drop = FALSE] - s$xb))
  Veff <- colSums(g^2 * s$V) - colSums(g * s$V)^2 / colSums(s$V)
  stat <- Ug^2 / Veff
  list(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE), beta = b)
}

## (ii) multivariable Cox fit (Newton, Breslow) and per-covariate 1-df score tests for X_j g(t)
cox_gt_multi <- function(X, Y, d, gfun = log, maxit = 60, tol = 1e-9) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  o <- order(-Y); Xs <- X[o, , drop = FALSE]; ev <- which(d[o] > 0)
  jj <- rep(1:p, times = p); ll <- rep(1:p, each = p)          # column (j,l) <-> j + p(l-1)
  XX <- Xs[, jj, drop = FALSE] * Xs[, ll, drop = FALSE]        # n x p^2
  pieces <- function(beta) {
    eta <- drop(Xs %*% beta); w <- exp(eta - max(eta))
    S0 <- cumsum(w)[ev]
    S1 <- matrix(apply(w * Xs, 2, cumsum), n, p)[ev, , drop = FALSE]
    S2 <- matrix(apply(w * XX, 2, cumsum), n, p * p)[ev, , drop = FALSE]
    xb <- S1 / S0
    list(xb = xb, S2 = S2 / S0)
  }
  info <- function(pc, wk) {                                     # sum_k wk V_k
    matrix(colSums(wk * pc$S2), p, p) - crossprod(pc$xb, wk * pc$xb)
  }
  beta <- numeric(p)
  for (it in seq_len(maxit)) {
    pc <- pieces(beta)
    U <- colSums(Xs[ev, , drop = FALSE] - pc$xb)
    st <- solve(info(pc, rep(1, length(ev))) + 1e-8 * diag(p), U); beta <- beta + st
    if (max(abs(st)) < tol) break
  }
  pc <- pieces(beta); g <- gfun(Y[o][ev])
  Ug <- colSums(g * (Xs[ev, , drop = FALSE] - pc$xb))
  Ibb <- info(pc, rep(1, length(ev))); Ibg <- info(pc, g); Igg <- info(pc, g^2)
  Veff <- Igg - t(Ibg) %*% solve(Ibb, Ibg)
  stat <- Ug^2 / diag(Veff)
  list(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE), beta = beta)
}

## (iii) PostLasso-CV with its own standard tuning: glmnet PH lasso with lambda.min of
##      cv.glmnet (10 folds, partial-likelihood deviance), coxph refit,
##      survival::cox.zph (g(t) = log t) for the selected covariates, BH among them.
## cap: at most this many of the selected covariates are kept (those with the largest coefficients).
postlasso_refit <- function(X, Y, d, S, q = 0.1) {          # coxph refit of the covariates S, cox.zph, BH; p: p-values, sel: discoveries
  if (!length(S)) return(list(p = numeric(0), sel = integer(0), ok = TRUE))
  p <- tryCatch({
    df <- data.frame(Y = Y, d = d, X[, S, drop = FALSE])
    fit <- survival::coxph(survival::Surv(Y, d) ~ ., data = df, x = TRUE)
    tab <- survival::cox.zph(fit, transform = function(t) log(t), terms = FALSE)$table
    tab[rownames(tab) != "GLOBAL", "p"]
  }, error = function(e) NULL)
  if (is.null(p)) return(list(p = rep(NA_real_, length(S)), sel = integer(0), ok = FALSE))
  list(p = p, sel = S[bh_select(p, q)], ok = TRUE)
}
postlasso_cv <- function(X, Y, d, q = 0.1, cap = Inf, nfolds = 10) {
  p <- ncol(X); pv <- rep(NA_real_, p); sel <- rep(FALSE, p)
  cv <- tryCatch(glmnet::cv.glmnet(X, survival::Surv(Y, d), family = "cox", nfolds = nfolds),
                 error = function(e) NULL)
  if (is.null(cv)) return(list(S = integer(0), p = pv, sel = sel, lambda = NA_real_, ok = FALSE))
  b <- as.numeric(as.matrix(stats::coef(cv, s = "lambda.min"))); S <- which(b != 0)
  if (length(S) > cap) S <- S[order(-abs(b[S]))[1:cap]]
  S <- sort(S); r <- postlasso_refit(X, Y, d, S, q); pv[S] <- r$p; sel[r$sel] <- TRUE
  list(S = S, p = pv, sel = sel, lambda = cv$lambda.min, ok = r$ok)
}
