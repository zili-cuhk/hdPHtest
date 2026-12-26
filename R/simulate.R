#' Simulate data from the simulation designs
#'
#' Generates right-censored survival data with covariates that follow a
#' normal distribution with correlations \eqn{\rho^{|j-l|}} and with a Weibull
#' baseline hazard with shape parameter 1.5. The administrative end of
#' follow-up is 3, and the censoring times are exponential.
#'
#' The scenarios are as follows. In `"S0"`, all covariates have proportional
#' hazards and six covariates are prognostic. In `"S1"`, covariates 1, 5, 10,
#' and 15 have effects that change with the logarithm of time, and the effects
#' of covariates 10 and 15 change sign. Scenario `"S2"` is `"S1"` with the
#' correlation parameter 0.8 instead of 0.5. In `"S3"`, every fifth covariate
#' has a weak time-varying effect. In `"S4"`, the effects have a jump at the
#' median survival time. In `"S5"`, the crossing times of covariates 10 and 15
#' are chosen such that these covariates have almost no effect in a Cox model
#' with constant coefficients. In `"S6"`, all covariates have proportional
#' hazards and 20 correlated covariates are weakly prognostic.
#'
#' @param n Number of subjects.
#' @param p Number of covariates, which must be at least 20.
#' @param scenario Name of the scenario.
#' @param censoring Rate of the exponential censoring times. The values 0.25
#'   and 0.8 give about 23% and 45% censored observations.
#' @return A list with the covariate matrix `X`, the observed times `time`, the
#'   event indicators `status`, and the names `nonproportional` of the
#'   covariates with time-varying effects.
#' @examples
#' set.seed(1)
#' dat <- simulate_hdph(200, 50, "S5")
#' mean(dat$status)
#' dat$nonproportional
#' @export
simulate_hdph <- function(n, p, scenario = c("S0", "S1", "S2", "S3", "S4", "S5", "S6"), censoring = 0.25) {
  scenario <- match.arg(scenario)
  if (p < 20) stop("'p' must be at least 20", call. = FALSE)
  sc <- t1_scenario(scenario, p)
  X <- round(t1_ar1_design(n, p, sc$rho), 3); colnames(X) <- paste0("X", seq_len(p))
  E <- rexp(n); C <- pmin(rexp(n, rate = censoring), 3)
  Tt <- t1_event_times(X, E, sc$beta, sc$gamma1, sc$gamma2, sc$kappa, sc$shape)
  list(X = X, time = pmin(Tt, C), status = as.numeric(Tt <= C), nonproportional = colnames(X)[sc$truth])
}

t1_ar1_design <- function(n, p, rho) {
  Z <- matrix(rnorm(n * p), n, p); X <- Z; s <- sqrt(1 - rho^2)
  if (p > 1) for (j in 2:p) X[, j] <- rho * X[, j - 1] + s * Z[, j]
  X
}

## event times given the unit exponential draws E (deterministic)
t1_event_times <- function(X, E, beta, gamma1, gamma2 = NULL, kappa = 0.57, shape = c("log", "step"),
                           k = 1.5, lam = 1, admin = 3, clipL = 1.5, ngrid = 1500) {
  shape <- match.arg(shape)
  X <- as.matrix(X); n <- nrow(X); tc <- (log(2) / lam)^(1 / k)
  grid <- seq(0, admin, length.out = ngrid + 1)[-1]; dt <- grid[2] - grid[1]; mid <- grid - dt / 2
  a <- drop(X %*% beta); c1 <- drop(X %*% gamma1)
  h1 <- if (shape == "log") pmin(pmax(log(mid / tc), -clipL), clipL) else ifelse(mid <= tc, -0.75, 0.75)
  lp <- outer(c1, h1) + a                                   # n x ngrid linear predictor
  if (!is.null(gamma2) && any(gamma2 != 0)) {
    h2 <- pmin(pmax(log(mid / (kappa * tc)), -clipL), clipL)
    lp <- lp + outer(drop(X %*% gamma2), h2)
  }
  Lam <- exp(lp) * rep(lam * k * mid^(k - 1), each = n) * dt  # hazard x cell width
  for (j in 2:ngrid) Lam[, j] <- Lam[, j - 1] + Lam[, j]      # cumulative hazard at the grid points
  cnt <- rowSums(Lam < E)                                     # number of grid points with Lambda < E
  Tt <- rep(Inf, n); ok <- which(cnt < ngrid)
  if (length(ok)) {
    j <- cnt[ok] + 1                                          # first grid point with Lambda >= E
    prevL <- ifelse(cnt[ok] > 0, Lam[cbind(ok, pmax(cnt[ok], 1))], 0)
    curL <- Lam[cbind(ok, j)]
    Tt[ok] <- grid[j] - dt + ((E[ok] - prevL) / pmax(curL - prevL, 1e-300)) * dt
  }
  Tt
}


t1_scenario <- function(scen, p) {
  beta <- numeric(p); gamma1 <- numeric(p); gamma2 <- numeric(p)
  rho <- 0.5; shape <- "log"; kappa <- 0.57
  if (scen == "S6") beta[1:20] <- 0.3 else beta[1:6] <- c(0.6, -0.6, 0.6, -0.6, 0.6, -0.6)
  if (scen %in% c("S1", "S2", "S4")) gamma1[c(1, 5, 10, 15)] <- 0.5
  if (scen == "S2") rho <- 0.8
  if (scen == "S3") gamma1[seq(1, min(p, 200), by = 5)] <- 0.12
  if (scen == "S4") shape <- "step"
  if (scen == "S5") { gamma1[c(1, 5)] <- 0.5; gamma2[c(10, 15)] <- 0.5 }
  pc <- scen %in% c("S1", "S2", "S4", "S5")
  list(scen = scen, rho = rho, beta = beta, gamma1 = gamma1, gamma2 = gamma2, kappa = kappa,
       shape = shape, truth = which(gamma1 != 0 | gamma2 != 0),
       prog = if (pc) c(1L, 5L) else integer(0), cross = if (pc) c(10L, 15L) else integer(0))
}
