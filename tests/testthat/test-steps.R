sim <- function(seed, n = 200, p = 40, sc = "S1") { set.seed(seed); simulate_hdph(n, p, sc) }

test_that("the compiled steps agree with the reference implementation", {
  for (sc in c("S1", "S4")) {
    d <- sim(1, sc = sc); lam <- hdph_lambda(200, 40)
    set.seed(5); a <- hdPHtest:::dc_ph_tests(d$X, d$time, d$status, lam, B = 200)
    set.seed(5); b <- hdPHtest:::fs_dc_ph_tests(d$X, d$time, d$status, lam, B = 200)
    expect_equal(b$z, a$z, tolerance = 1e-4)
    expect_equal(b$p_max, a$p_max, tolerance = 0.011)
    expect_equal(b$TQ, a$TQ, tolerance = 1e-3)
    expect_equal(hdPHtest:::fs_id_ph_stats(d$X, d$time, d$status, lam),
                 hdPHtest:::id_ph_stats(d$X, d$time, d$status, lam), tolerance = 1e-4)
  }
})

test_that("the refitted estimate solves the score equations on its support", {
  d <- sim(2); s <- hdPHtest:::fs_data(d$X, d$time, d$status)
  th <- hdPHtest:::fs_refit(s, hdPHtest:::fs_lasso(s, hdph_lambda(200, 40)))
  expect_lt(max(abs(hdPHtest:::fs_info(s, th)$U[th != 0])), 1e-6)
})

test_that("the likelihood agrees with survival::coxph", {
  d <- sim(3, p = 20, sc = "S0"); X <- d$X[, 1:4]
  f <- survival::coxph(survival::Surv(d$time, d$status) ~ X, ties = "breslow")
  m <- hdPHtest:::cox_tv_setup(X, d$time, d$status)
  expect_equal(hdPHtest:::cox_tv_ll(m, c(coef(f), numeric(4))), f$loglik[2], tolerance = 1e-8)
})
