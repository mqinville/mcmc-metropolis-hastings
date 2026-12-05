# =============================================================================
# Simulation study (report Sections 2.2 and 3.1): Metropolis-Hastings on
# targets whose truth is known.
#
# Run from the project root (MCMC Research Project/) after
# devtools::install(). Writes tables to ./output and figures to ./figures.
#
# Design (report Table 2.2):
#   targets   Normal(0, 1)               chain on x itself
#             Gamma(shape 0.5, rate 1)   chain on z = log(y)
#             Lognormal(0, 1.4)          chain on z = log(y)
#   proposal  normal_rw(sd = m * sigma), m = 0.1 (small), 2.5 (moderate),
#             10 (large); sigma = target SD on the chain scale
#   lengths   1,000, 5,000, 10,000 iterations; burn-in = first 10%
#   start     target median on the chain scale; plus a dispersed start
#             (median + 5 sigma) for the moderate scale at 10,000 iterations
#   R         100 independent chains per condition; set.seed(4000)
# Accuracy is judged on the original (y) scale: the mean and the upper-tail
# probability P(Y > q95), whose true value is 0.05 for every target.
# =============================================================================
library(mhwater)

set.seed(4000)
dir.create("output",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

R_REPS  <- 100
LENGTHS <- c(1000, 5000, 10000)
SCALES  <- c(small = 0.1, moderate = 2.5, large = 10)

# 1. Targets -----------------------------------------------------------------
# Each target: log density on the chain scale, back-transform, chain-scale SD
# and median, and the true y-scale mean and 95th percentile.
# For Z = log(Y) with Y ~ Gamma(a, b), Var(Z) = trigamma(a).
targets <- list(
  normal = list(
    label     = "Normal(0, 1)",
    log_chain = function(x) stats::dnorm(x, 0, 1, log = TRUE),
    transform = identity,
    sigma     = 1,
    median    = 0,
    true_mean = 0,
    q95       = stats::qnorm(0.95)
  ),
  gamma = list(
    label     = "Gamma(0.5, 1)",
    log_chain = log_target_z(function(y) {
      stats::dgamma(y, shape = 0.5, rate = 1, log = TRUE)
    }),
    transform = exp,
    sigma     = sqrt(trigamma(0.5)),
    median    = log(stats::qgamma(0.5, shape = 0.5, rate = 1)),
    true_mean = 0.5,
    q95       = stats::qgamma(0.95, shape = 0.5, rate = 1)
  ),
  lognormal = list(
    label     = "Lognormal(0, 1.4)",
    log_chain = log_target_z(function(y) {
      stats::dlnorm(y, 0, 1.4, log = TRUE)
    }),
    transform = exp,
    sigma     = 1.4,
    median    = 0,
    true_mean = exp(1.4^2 / 2),
    q95       = stats::qlnorm(0.95, 0, 1.4)
  )
)

# 2. Run every condition -----------------------------------------------------
one_condition <- function(tname, scale, n_iter, start = "median") {
  tg <- targets[[tname]]
  x0 <- if (start == "median") tg$median else tg$median + 5 * tg$sigma
  out <- run_condition(tg$log_chain, normal_rw(SCALES[[scale]] * tg$sigma),
                       x0 = x0, n_iter = n_iter, burn_in = n_iter / 10,
                       R = R_REPS, transform = tg$transform,
                       tail_cut = tg$q95, true_mean = tg$true_mean,
                       true_tail = 0.05)
  list(summary = tibble::tibble(target = tname, scale = scale,
                                multiplier = SCALES[[scale]],
                                prop_sd = SCALES[[scale]] * tg$sigma,
                                start = start, out$summary),
       chain = out$chain)
}

grid <- expand.grid(target = names(targets), scale = names(SCALES),
                    n_iter = LENGTHS, stringsAsFactors = FALSE)
runs <- lapply(seq_len(nrow(grid)), function(i) {
  one_condition(grid$target[i], grid$scale[i], grid$n_iter[i])
})
dispersed <- lapply(names(targets), function(t) {
  one_condition(t, "moderate", 10000, start = "median + 5 sd")
})

summary_tab <- dplyr::bind_rows(lapply(c(runs, dispersed), `[[`, "summary"))
print(summary_tab, n = Inf, width = Inf)
utils::write.csv(summary_tab, "output/sim_summary.csv", row.names = FALSE)

# Compact table for the report (Table 3.1): 10,000 iterations, median
# start. MSE of the tail-probability estimate (true value 0.05) is shown
# raw and x 1e4 as in the report; ESS/sec, RMSE and coverage stay in
# sim_summary.csv.
report_tab <- summary_tab |>
  dplyr::filter(.data$n_iter == 10000, .data$start == "median") |>
  dplyr::transmute(
    target = .data$target, scale = .data$scale,
    accept = round(.data$accept_rate, 3),
    acf1 = round(.data$acf_lag1, 3),
    ess = round(.data$ess),
    mse_tail_x1e4 = round(.data$mse_tail * 1e4, 2),
    mse_tail = signif(.data$mse_tail, 3)
  ) |>
  dplyr::relocate("mse_tail", .before = "mse_tail_x1e4")
print(report_tab, n = Inf, width = Inf)
utils::write.csv(report_tab, "output/sim_report_table.csv", row.names = FALSE)

# 3. Figures -----------------------------------------------------------------
idx <- function(t, s, n) {
  which(grid$target == t & grid$scale == s & grid$n_iter == n)
}

# (a) Trace plots, 10,000 iterations, the three scales, one file per target
# (lognormal in the main text; normal and gamma in the appendix). Plotting
# only: these are the chains already stored in `runs`, no new sampling.
# (b) ACF after burn-in for the same three chains.
# Top margin 3 lines (not 2) so the ACF panel titles are not clipped.
for (t in names(targets)) {
  ylab <- if (t == "normal") "x" else "z = log(y)"

  grDevices::png(paste0("figures/sim_trace_", t, ".png"), width = 7,
                 height = 6.5, units = "in", res = 300)
  graphics::par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
  for (s in names(SCALES)) {
    ch <- runs[[idx(t, s, 10000)]]$chain
    plot(ch$x, type = "l", xlab = "Iteration", ylab = ylab,
         main = sprintf("%s scale (sd = %.2f), acceptance %.2f", s,
                        SCALES[[s]] * targets[[t]]$sigma, ch$accept_rate))
    graphics::abline(v = 1000, lty = 2)
  }
  grDevices::dev.off()

  grDevices::png(paste0("figures/sim_acf_", t, ".png"), width = 7,
                 height = 3, units = "in", res = 300)
  graphics::par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
  for (s in names(SCALES)) {
    ch <- runs[[idx(t, s, 10000)]]$chain
    stats::acf(ch$x[-seq_len(1000)], lag.max = 50, main = paste(s, "scale"))
  }
  grDevices::dev.off()
}

# (c) RMSE of the tail-probability estimate vs chain length, per target.
grDevices::png("figures/sim_rmse_by_length.png", width = 8, height = 3,
               units = "in", res = 300)
graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
cols <- c(small = "#D55E00", moderate = "#0072B2", large = "#009E73")
for (t in names(targets)) {
  sub <- summary_tab[summary_tab$target == t & summary_tab$start == "median", ]
  plot(NULL, xlim = range(LENGTHS), ylim = c(0, max(sub$rmse_tail)),
       log = "x", xlab = "Iterations (log scale)",
       ylab = "RMSE of P(Y > q95)", main = targets[[t]]$label)
  for (s in names(SCALES)) {
    r <- sub[sub$scale == s, ]
    graphics::lines(r$n_iter, r$rmse_tail, type = "b", pch = 19,
                    col = cols[[s]])
  }
  if (t == "normal") {
    graphics::legend("topright", legend = names(SCALES), col = cols,
                     pch = 19, lty = 1, bty = "n")
  }
}
grDevices::dev.off()

# (c2) Same layout for the MSE (= RMSE^2 = bias^2 + variance) of the
# tail-probability estimate, as in report Figure 3.3.
grDevices::png("figures/sim_mse_by_length.png", width = 8, height = 3,
               units = "in", res = 300)
graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (t in names(targets)) {
  sub <- summary_tab[summary_tab$target == t & summary_tab$start == "median", ]
  plot(NULL, xlim = range(LENGTHS), ylim = c(0, max(sub$mse_tail)),
       log = "x", xlab = "Iterations (log scale)",
       ylab = "MSE of P(Y > q95)", main = targets[[t]]$label)
  for (s in names(SCALES)) {
    r <- sub[sub$scale == s, ]
    graphics::lines(r$n_iter, r$mse_tail, type = "b", pch = 19,
                    col = cols[[s]])
  }
  if (t == "normal") {
    graphics::legend("topright", legend = names(SCALES), col = cols,
                     pch = 19, lty = 1, bty = "n")
  }
}
grDevices::dev.off()

# (d) Dispersed start: first 1,000 iterations, moderate scale.
grDevices::png("figures/sim_dispersed_start.png", width = 8, height = 2.8,
               units = "in", res = 300)
graphics::par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (k in seq_along(targets)) {
  ch <- dispersed[[k]]$chain
  plot(ch$x[1:1000], type = "l", xlab = "Iteration",
       ylab = "chain scale", main = targets[[k]]$label)
  graphics::abline(h = targets[[k]]$median, col = "red", lty = 3)
}
grDevices::dev.off()
