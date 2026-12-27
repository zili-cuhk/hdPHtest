## ----- comparators ---------------------------------------------------------------
## (i) Marg-GT: univariate Cox model for each covariate and the 1-df score test for adding
##     X_j g(t) (the Grambsch-Therneau-type test of survival::cox.zph); all covariates at once.
marginal_gt_all <- function(X, Y, d, gfun = log, maxit = 100, tol = 1e-10) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  o <- order(-Y); Xs <- X[o, , drop = FALSE]; ev <- which(d[o] > 0)
  csum <- function(A) { A <- apply(A, 2, cumsum); dim(A) <- c(n, p); A[ev, , drop = FALSE] }
  pieces <- function(b) {
    A <- Xs * rep(b, each = n); A <- A - rep(apply(A, 2, max), each = n); E <- exp(A)
    S0 <- csum(E); ll <- colSums(A[ev, , drop = FALSE] - log(S0)); S1 <- csum(E * Xs); S2 <- csum(E * Xs * Xs)
    xb <- S1 / S0
    list(xb = xb, V = S2 / S0 - xb^2, ll = ll)
  }
  b <- numeric(p); active <- rep(TRUE, p); s <- pieces(b)
  for (it in seq_len(maxit)) {             # Newton with step halving for each covariate; stops covariate-wise
    st <- colSums(Xs[ev, , drop = FALSE] - s$xb) / colSums(s$V); st[!active] <- 0
    for (h in 1:40) {
      e <- pieces(b + st); bad <- !is.finite(e$ll) | e$ll < s$ll - 1e-10 * (1 + abs(s$ll)) | !(colSums(e$V) > 0)
      if (!any(bad & active)) break
      st[bad & active] <- st[bad & active] / 2
    }
    b <- b + st; s <- e; active <- active & abs(st) >= tol
    if (!any(active)) break
  }
  g <- gfun(Y[o][ev])
  Ug <- colSums(g * (Xs[ev, , drop = FALSE] - s$xb))
  Veff <- colSums(g^2 * s$V) - colSums(g * s$V)^2 / colSums(s$V)
  stat <- Ug^2 / Veff
  list(stat = stat, p = pchisq(stat, 1, lower.tail = FALSE), beta = b)
}

## (ii) multivariable Cox model with all covariates by survival::coxph, and the test of each covariate by survival::cox.zph
cox_gt_multi <- function(X, Y, d, gfun = log) {
  p <- ncol(X); colnames(X) <- NULL
  fit <- survival::coxph(survival::Surv(Y, d) ~ X, x = TRUE)
  tab <- survival::cox.zph(fit, transform = gfun, terms = FALSE)$table[seq_len(p), , drop = FALSE]
  list(stat = tab[, "chisq"], p = tab[, "p"], beta = coef(fit))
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
