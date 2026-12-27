test_that("hdph_test returns a complete object and finds strong violations", {
  set.seed(1); d <- simulate_hdph(400, 60, "S1")
  f <- hdph_test(d$X, d$time, d$status, B = 300)
  expect_s3_class(f, "hdph_test")
  expect_equal(dim(f$covariates), c(60L, 8L))
  expect_true(f$gate)
  expect_true(all(c("X1", "X5") %in% f$selected$liu))
  expect_output(print(f), "max test")
  expect_equal(f$covariates$estimate / f$covariates$se, f$covariates$z)
})

test_that("nothing is selected when the max test does not reject", {
  set.seed(4); d <- simulate_hdph(300, 40, "S0")
  f <- hdph_test(d$X, d$time, d$status, alpha = 0, B = 100)
  expect_length(f$selected$liu, 0); expect_length(f$selected$bh, 0)
})

test_that("the statistics are invariant under affine transformations of g and of the covariates", {
  set.seed(2); d <- simulate_hdph(200, 30, "S1")
  a <- hdph_test(d$X, d$time, d$status, B = 50)
  b <- hdph_test(sweep(d$X, 2, seq_len(30), "*") + 3, d$time, d$status, g = function(t) 5 + 2 * log(t), B = 50)
  expect_equal(a$covariates$z, b$covariates$z, tolerance = 1e-5)
})

test_that("ties are separated without changing the order", {
  t <- c(3, 1, 2, 2, 2, 5); s <- c(1, 1, 0, 1, 1, 0); u <- hdPHtest:::separate_ties(t, s)
  expect_false(anyDuplicated(u) > 0); expect_equal(order(u), order(t, -s)); expect_lt(max(abs(u - t)), 2e-3)
})

test_that("invalid input is rejected", {
  set.seed(3); d <- simulate_hdph(60, 20, "S0")
  expect_error(hdph_test(d$X, d$time, d$status + 1), "status")
  expect_error(hdph_test(d$X, d$time[-1], d$status), "one entry")
  expect_error(hdph_test(cbind(d$X, 1), d$time, d$status), "constant")
  expect_error(hdph_test(d$X, d$time, d$status, g = function(t) 1), "g")
  X <- d$X; X[1, 1] <- NA; expect_error(hdph_test(X, d$time, d$status), "missing")
})

test_that("the comparators agree with survival::cox.zph", {
  set.seed(5); d <- simulate_hdph(250, 20, "S1"); X <- d$X[, 1:5]
  f <- survival::coxph(survival::Surv(d$time, d$status) ~ X)
  z <- survival::cox.zph(f, transform = log, terms = FALSE)$table[1:5, "chisq"]
  expect_equal(multivariable_gt(X, d$time, d$status)$statistic, unname(z), tolerance = 1e-6)
  f1 <- survival::coxph(survival::Surv(d$time, d$status) ~ X[, 2])
  expect_equal(marginal_gt(X, d$time, d$status)$statistic[2],
               unname(survival::cox.zph(f1, transform = log)$table[1, "chisq"]), tolerance = 1e-6)
})

test_that("the marginal tests converge with very skewed covariates", {
  set.seed(3); n <- 150; X <- exp(matrix(rnorm(20 * n, 0, 1.3), n)); y <- rexp(n) * exp(-0.4 * X[, 1]); d <- rbinom(n, 1, 0.7)
  z <- apply(X, 2, function(x) suppressWarnings(survival::cox.zph(survival::coxph(survival::Surv(y, d) ~ x), transform = log))$table[1, "chisq"])
  expect_equal(marginal_gt(X, y, d)$statistic, unname(z), tolerance = 1e-4)
})

test_that("the multivariable test works with many covariates", {
  set.seed(101); d <- simulate_hdph(400, 200, "S0"); r <- multivariable_gt(d$X, d$time, d$status)
  expect_true(all(is.finite(r$p))); expect_equal(dim(r), c(200L, 4L)); expect_equal(rownames(r), colnames(d$X))
})

test_that("the test after the lasso is cox.zph in the model with the selected covariates", {
  skip_if_not_installed("glmnet")
  set.seed(5); d <- simulate_hdph(300, 40, "S1"); set.seed(1); r <- postlasso_gt(d$X, d$time, d$status)
  set.seed(1); cv <- glmnet::cv.glmnet(d$X, survival::Surv(d$time, d$status), family = "cox")
  S <- which(as.numeric(as.matrix(coef(cv, s = "lambda.min"))) != 0); expect_equal(which(r$selected), S)
  f <- survival::coxph(survival::Surv(d$time, d$status) ~ d$X[, S])
  p <- unname(survival::cox.zph(f, transform = log, terms = FALSE)$table[seq_along(S), "p"])
  expect_equal(r$p[S], p, tolerance = 1e-6); expect_true(all(is.na(r$p[-S])))
  expect_equal(which(r$bh), S[p.adjust(p, "BH") <= 0.1])
})

test_that("the selection rules follow their definitions", {
  set.seed(6); z <- rnorm(500) + c(rep(4, 40), rep(0, 460)); p <- 2 * pnorm(-abs(z))
  expect_equal(bh_select(p, 0.1), p.adjust(p, "BH") <= 0.1)
  s <- liu_select(z, 0.1); t <- min(abs(z)[s])
  expect_lte(2 * 500 * pnorm(-t) / sum(s), 0.1 + 1e-12)
})
