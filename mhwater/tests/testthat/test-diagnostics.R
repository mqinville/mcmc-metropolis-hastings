test_that("ESS and MCSE match the AR(1) theory", {
  # For an AR(1) chain with coefficient phi the integrated autocorrelation
  # time is (1 + phi) / (1 - phi), so ESS = n (1 - phi) / (1 + phi).
  set.seed(4000)
  n <- 20000
  phi <- 0.8
  x <- as.numeric(stats::arima.sim(list(ar = phi), n))
  d <- chain_diagnostics(list(x = x, accept_rate = 1))

  expect_equal(d$ess, n * (1 - phi) / (1 + phi), tolerance = 0.15)
  expect_equal(d$mcse_mean, sd(x) / sqrt(d$ess))
  expect_equal(d$acf_lag1, phi, tolerance = 0.05)
})

test_that("burn-in, transform and tail indicator are applied", {
  chain <- list(x = log(c(100, 100, 10, 40, 50, 20)), accept_rate = 0.6)
  d <- chain_diagnostics(chain, burn_in = 2, transform = exp, tail_cut = 30)

  expect_equal(d$n_kept, 4)
  expect_equal(d$mean_est, 30)
  expect_equal(d$tail_est, 0.5)
})

test_that("a constant indicator chain gives NA ESS and MCSE", {
  chain <- list(x = c(1, 2, 3, 2, 1), accept_rate = 1)
  d <- chain_diagnostics(chain, tail_cut = 100)

  expect_equal(d$tail_est, 0)
  expect_true(is.na(d$ess_tail))
  expect_true(is.na(d$mcse_tail))
})

test_that("run_condition replicates are the sampler's chains in order", {
  log_t <- function(z) dnorm(z, 2.656, 1.384, log = TRUE)
  set.seed(4000)
  out <- run_condition(log_t, normal_rw(3.5), x0 = 2.656, n_iter = 1000,
                       burn_in = 100, R = 3, transform = exp, tail_cut = 30,
                       true_mean = exp(2.656 + 1.384^2 / 2),
                       true_tail = plnorm(30, 2.656, 1.384,
                                          lower.tail = FALSE))

  set.seed(4000)
  ref1 <- mh_sampler(log_t, 1000, 2.656, normal_rw(3.5))
  ref2 <- mh_sampler(log_t, 1000, 2.656, normal_rw(3.5))

  expect_equal(out$chain, ref1)
  d2 <- chain_diagnostics(ref2, 100, exp, 30)
  expect_equal(out$results$tail_est[2], d2$tail_est)
  expect_equal(out$results$err_tail,
               out$results$tail_est - out$summary$true_tail)
  expect_equal(out$summary$rmse_tail, sqrt(mean(out$results$err_tail^2)))
  expect_equal(out$summary$mse_tail, mean(out$results$err_tail^2))
  expect_equal(out$summary$mse_mean, out$summary$rmse_mean^2)
  # MSE = bias^2 + variance (variance with divisor R)
  v_tail <- mean((out$results$tail_est - mean(out$results$tail_est))^2)
  expect_equal(out$summary$mse_tail, out$summary$bias_tail^2 + v_tail)
  expect_equal(nrow(out$results), 3)
})

test_that("run_condition stops on invalid sampler inputs", {
  expect_error(
    suppressMessages(capture.output(
      run_condition(function(x) -Inf, normal_rw(1), 0, 100, 10, R = 1)
    )),
    "mh_sampler"
  )
  expect_error(
    run_condition(function(x) 0, normal_rw(1), 0, 100, 10, R = 0),
    "R must be"
  )
})
