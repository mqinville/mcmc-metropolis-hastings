# =============================================================================
# Environmental application (report Sections 3.4-3.6): Metropolis-Hastings on
# the fitted total phosphorus (TP) lognormal target.
#
# Run from the project root (MCMC Research Project/) after
# devtools::install(). Reads output/mh_target.rds written by
# environmental_fit.R (run that first). Writes tables to ./output and
# figures to ./figures. All 449 PWQMN stations are pooled (tp_clean).
# =============================================================================
library(mhwater)

set.seed(4000)
dir.create("output",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

R_REPS  <- 100      # independent replicate chains per proposal scale
N_ITER  <- 10000    # chain length, including the starting value
BURN_IN <- N_ITER / 10   # discard the first 10%: 9,000 draws kept
PWQO_TP <- 30       # Ontario PWQO for total phosphorus, rivers & streams (ug/L)

# 1. Target: lognormal fit (best by AIC), on the Z = log(TP) scale ------------
# Running on Z = log(Y) lets a normal random walk move freely on the real
# line; log_density_z includes the Jacobian term + z (see log_target_z()).
# mh_target.rds is make_target() of the lognormal fit, threshold 30 ug/L.
# (output/tp_fits.rds is the old 01_clean_and_fit_TP.R output and has no
# fitdist objects.)
tgt  <- readRDS("output/mh_target.rds")
stopifnot(tgt$family == "lnorm", tgt$threshold == PWQO_TP)
meanlog <- tgt$params[["meanlog"]]
sigma   <- tgt$params[["sdlog"]]          # SD of the target on the Z scale
true_mean <- exp(meanlog + sigma^2 / 2)   # lognormal mean
true_tail <- tgt$p_exceed                 # exact fitted P(TP > 30)

# Same three proposal scales as the simulation study (multiples of the
# target SD on the chain scale): too small, moderate, too large.
scales <- tibble::tibble(
  scale      = c("small", "moderate", "large"),
  multiplier = c(0.1, 2.5, 10),
  prop_sd    = c(0.1, 2.5, 10) * sigma
)

# 2. R replicate chains per scale --------------------------------------------
# x0 = meanlog is the target median on the Z scale.
runs <- lapply(seq_len(nrow(scales)), function(i) {
  run_condition(tgt$log_density_z, normal_rw(scales$prop_sd[i]),
                x0 = meanlog, n_iter = N_ITER, burn_in = BURN_IN, R = R_REPS,
                transform = exp, tail_cut = PWQO_TP,
                true_mean = true_mean, true_tail = true_tail)
})
names(runs) <- scales$scale

results <- dplyr::bind_rows(lapply(seq_along(runs), function(i) {
  tibble::tibble(scales[i, ], runs[[i]]$results)
}))
summary_tab <- dplyr::bind_rows(lapply(seq_along(runs), function(i) {
  tibble::tibble(scales[i, ], runs[[i]]$summary)
}))
print(summary_tab, width = Inf)
utils::write.csv(results, "output/env_mh_results.csv", row.names = FALSE)
utils::write.csv(summary_tab, "output/env_mh_summary.csv", row.names = FALSE)

# 3. Trace and ACF plots of the representative chain (replicate 1) ------------
for (s in scales$scale) {
  z <- runs[[s]]$chain$x
  grDevices::png(paste0("figures/env_trace_", s, ".png"),
                 width = 7, height = 3.5, units = "in", res = 300)
  plot(z, type = "l", xlab = "Iteration", ylab = "z = log(TP)",
       main = paste0("Trace, ", s, " scale (proposal sd = ",
                     signif(scales$prop_sd[scales$scale == s], 3), ")"))
  abline(v = BURN_IN, lty = 2)
  abline(h = log(PWQO_TP), col = "red", lty = 3)
  grDevices::dev.off()

  grDevices::png(paste0("figures/env_acf_", s, ".png"),
                 width = 5, height = 3.5, units = "in", res = 300)
  stats::acf(z[-seq_len(BURN_IN)], lag.max = 50,
             main = paste0("ACF after burn-in, ", s, " scale"))
  grDevices::dev.off()
}

# 4. Observed vs fitted vs direct vs MH (report 3.5-3.6) ----------------------
observed <- tp_clean$value
mh_y     <- exp(runs$moderate$chain$x[-seq_len(BURN_IN)])
direct_y <- stats::rlnorm(length(mh_y), meanlog, sigma)
mh_diag  <- chain_diagnostics(runs$moderate$chain, BURN_IN, exp, PWQO_TP)

sample_stats <- function(v) {
  c(stats::quantile(v, c(0.5, 0.9, 0.99), names = FALSE), mean(v),
    mean(v > PWQO_TP))
}
comparison <- tibble::tibble(
  statistic = c("median", "q90", "q99", "mean", "P(TP > 30)"),
  observed  = sample_stats(observed),
  fitted    = c(stats::qlnorm(c(0.5, 0.9, 0.99), meanlog, sigma),
                true_mean, true_tail),
  direct    = sample_stats(direct_y),
  mh        = sample_stats(mh_y),
  mh_mcse   = c(NA, NA, NA, NA, mh_diag$mcse_tail)
)
print(comparison, width = Inf)
utils::write.csv(comparison, "output/env_comparison.csv", row.names = FALSE)

# Density overlay on the log10 axis; log10(Y) of the fitted lognormal is
# normal with mean meanlog / log(10) and SD sigma / log(10).
draws <- dplyr::bind_rows(
  tibble::tibble(source = "Observed", log10_tp = log10(observed)),
  tibble::tibble(source = "Direct (rlnorm)", log10_tp = log10(direct_y)),
  tibble::tibble(source = "MH (moderate)", log10_tp = log10(mh_y))
)
grid <- seq(min(draws$log10_tp), max(draws$log10_tp), length.out = 400)
curve <- tibble::tibble(
  log10_tp = grid,
  density  = stats::dnorm(grid, meanlog / log(10), sigma / log(10))
)
overlay <- ggplot2::ggplot(draws, ggplot2::aes(log10_tp)) +
  ggplot2::geom_density(ggplot2::aes(colour = source), linewidth = 0.7) +
  ggplot2::geom_line(data = curve,
                     ggplot2::aes(y = density, colour = "Fitted lognormal"),
                     linetype = "dashed", linewidth = 0.7) +
  ggplot2::geom_vline(xintercept = log10(PWQO_TP), linetype = "dotted") +
  ggplot2::labs(x = "log10(TP, ug/L)", y = "Density", colour = NULL,
                title = "Observed TP vs direct and MH draws from the fit",
                subtitle = "Dotted line: PWQO 30 ug/L") +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "top")
ggplot2::ggsave("figures/env_density_overlay.png", overlay,
                width = 7, height = 4.5, dpi = 300)
