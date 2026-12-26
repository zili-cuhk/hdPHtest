## R interface of src/fast_steps.c.  The compiled steps solve the same convex problems as the functions in
## reference.R; tests/testthat/test-steps.R compares the two implementations.

## subjects sorted by time; g centred and scaled over the event times
fs_data <- function(X, Y, d, gfun = log) {
  o <- order(Y); X <- as.matrix(X)[o, , drop = FALSE]; storage.mode(X) <- "double"
  Y <- Y[o]; d <- d[o]; ev <- which(d > 0); tk <- Y[ev]
  g <- as.double(gfun(tk)); g <- (g - mean(g)) / sd_pop(g)
  list(X = X, g = g, rk = as.integer(findInterval(tk, Y, left.open = TRUE)), ev = as.integer(ev - 1L),
       n = nrow(X), p = ncol(X), D = length(ev), order = o)
}

## minimizer of -loglik / n + sum(pen * |theta|)
fs_lasso <- function(s, pen, start = numeric(2 * s$p), tol = 1e-8)
  .Call(C_fs_lasso, s$X, s$g, s$rk, s$ev, as.double(rep_len(pen, 2 * s$p)), as.double(start), tol)

## no penalty on the support of th, zero elsewhere
fs_refit <- function(s, th)
  .Call(C_fs_lasso, s$X, s$g, s$rk, s$ev, as.double(ifelse(th != 0, 0, -1)), as.double(th), 1e-8)

## information matrix, score / n, and risk-set means of the covariates at th
fs_info <- function(s, th) {
  o <- .Call(C_fs_info, s$X, s$g, s$rk, s$ev, as.double(th))
  names(o) <- c("H", "U", "xbar"); o
}

fs_nodewise <- function(H, lam, tol = 1e-8) {
  o <- .Call(C_fs_node, H, as.double(lam), NULL, tol)
  list(W = o[[1]], sig2 = pmax(o[[2]], 1e-8))
}

## decorrelated score statistics at the estimate th
fs_stats <- function(s, th, lam_w, keep = FALSE) {
  h <- fs_info(s, th); w <- fs_nodewise(h$H, lam_w)
  z <- sqrt(s$n) * .Call(C_fs_num, s$X, s$g, s$rk, s$ev, as.double(th), list(w$W))[, 1] / sqrt(w$sig2)
  if (keep) list(z = z, W = w$W, sig2 = w$sig2, info = h) else z
}

## statistics of the identification step
fs_id_ph_stats <- function(X, Y, d, lam, c_lasso = 0.7, c_node = 3, gfun = log) {
  s <- fs_data(X, Y, d, gfun)
  fs_stats(s, fs_lasso(s, c_lasso * lam), c_node * lam)
}

## statistics z_j, max test, and sum test
fs_dc_ph_tests <- function(X, Y, d, lam, lam_w = lam / 2, B = 500, gfun = log, refit = TRUE) {
  s <- fs_data(X, Y, d, gfun); n <- s$n; p <- s$p
  th <- fs_lasso(s, lam); if (refit) th <- fs_refit(s, th)
  o <- fs_stats(s, th, lam_w, keep = TRUE)
  out <- list(z = o$z, pval = 2 * pnorm(-abs(o$z)), theta = th, sig2 = o$sig2, events = s$D)
  if (B > 0) {
    dX <- s$X[s$ev + 1L, , drop = FALSE] - o$info$xbar; dZ <- cbind(dX, s$g * dX)
    R <- sweep(dZ[, p + seq_len(p), drop = FALSE] - dZ %*% o$W, 2, sqrt(o$sig2), "/")   # decorrelated Schoenfeld residuals
    out$Tmax <- max(abs(o$z))
    out$Tmax_boot <- apply(abs(matrix(rnorm(B * s$D), B, s$D) %*% R) / sqrt(n), 1, max)
    out$p_max <- mean(out$Tmax_boot >= out$Tmax)
    G <- crossprod(R)
    out$TQ <- (sum(o$z^2) - p) / sqrt(2 * max((sum(G^2) - sum(rowSums(R^2)^2)) / n^2, 1e-12))
    out$p_sum <- pnorm(out$TQ, lower.tail = FALSE)
  }
  out
}
