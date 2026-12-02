#' Diagnostics for one Metropolis-Hastings chain
#'
#' Discards the burn-in, back-transforms the kept draws, and summarises them:
#' the estimate of the target mean, its effective sample size (ESS), Monte
#' Carlo standard error (MCSE) and lag-1 autocorrelation, and optionally the
#' estimate of a tail probability \eqn{P(Y > c)}.
#'
#' Successive MH draws are positively correlated, so the naive standard error
#' \eqn{s / \sqrt{n}} is too small. The ESS is the number of independent draws
#' carrying the same information, \eqn{n / (1 + 2\sum_k \rho_k)}, estimated
#' by [coda::effectiveSize()] (spectral density at frequency zero of a fitted
#' AR model). The MCSE of a mean is then \eqn{s / \sqrt{ESS}} (Rizzo 2019,
#' Section 11.3 discusses convergence and correlated draws).
#'
#' The tail probability is the mean of the indicator chain
#' \eqn{I(Y_t > c)}, so its MCSE uses the ESS of the *indicator* chain, not of
#' \eqn{Y_t}: the two can differ a lot.
#'
#' A chain (or indicator chain) with no variation has no estimable ESS; its
#' `ess`/`mcse` values are `NA`.
#'
#' @param chain output of [mh_sampler()] (a list with `x` and `accept_rate`).
#' @param burn_in number of initial values of `chain$x` to discard (the
#'   starting value counts as the first). A whole number, `0 <= burn_in <
#'   length(chain$x) - 1`.
#' @param transform function applied to the kept draws before summarising,
#'   e.g. `exp` for a chain run on \eqn{Z = \log Y}. Default: no change.
#' @param tail_cut optional cut-off \eqn{c}; if given, the tail probability
#'   \eqn{P(Y > c)} is estimated on the back-transformed scale. Default
#'   `NULL` (tail columns are `NA`).
#'
#' @returns A one-row tibble with `accept_rate`, `n_kept`, `mean_est`,
#'   `ess`, `mcse_mean`, `acf_lag1`, `tail_est`, `ess_tail`, `mcse_tail`.
#' @references Rizzo, M. L. (2019). *Statistical Computing with R* (2nd ed.),
#'   Chapter 11. Chapman & Hall/CRC.
#' @importFrom coda effectiveSize mcmc
#' @importFrom stats acf
#' @examples
#' set.seed(4000)
#' chain <- mh_sampler(function(x) dnorm(x, log = TRUE), 5000, 0,
#'                     normal_rw(2.4))
#' chain_diagnostics(chain, burn_in = 500, tail_cut = 1.96)
#' @export
chain_diagnostics <- function(chain, burn_in = 0, transform = identity,
                              tail_cut = NULL) {
  if (!is.list(chain) || !is.numeric(chain$x)) {
    stop("chain must be the output of mh_sampler().")
  }
  n <- length(chain$x)
  if (!is.numeric(burn_in) || length(burn_in) != 1 ||
      burn_in != round(burn_in) || burn_in < 0 || burn_in >= n - 1) {
    stop("burn_in must be a whole number in [0, length(chain$x) - 2].")
  }

  kept <- chain$x
  if (burn_in > 0) {
    kept <- kept[-seq_len(burn_in)]
  }
  y <- transform(kept)

  mean_stats <- ess_mcse(y)
  acf_lag1 <- if (mean_stats$ess_ok) {
    stats::acf(y, lag.max = 1, plot = FALSE)$acf[2]
  } else {
    NA_real_
  }

  tail_est <- NA_real_
  tail_stats <- list(ess = NA_real_, mcse = NA_real_)
  if (!is.null(tail_cut)) {
    indicator <- as.numeric(y > tail_cut)
    tail_est <- mean(indicator)
    tail_stats <- ess_mcse(indicator)
  }

  tibble::tibble(
    accept_rate = chain$accept_rate,
    n_kept      = length(y),
    mean_est    = mean(y),
    ess         = mean_stats$ess,
    mcse_mean   = mean_stats$mcse,
    acf_lag1    = acf_lag1,
    tail_est    = tail_est,
    ess_tail    = tail_stats$ess,
    mcse_tail   = tail_stats$mcse
  )
}

# ESS (coda) and MCSE = sd / sqrt(ESS) of one numeric series; NA when the
# series has no variation (coda cannot fit its AR spectrum to a constant).
ess_mcse <- function(v) {
  if (stats::var(v) == 0) {
    return(list(ess = NA_real_, mcse = NA_real_, ess_ok = FALSE))
  }
  ess <- unname(coda::effectiveSize(coda::mcmc(v)))
  list(ess = ess, mcse = stats::sd(v) / sqrt(ess), ess_ok = TRUE)
}

#' Run one simulation condition: R independent MH chains
#'
#' Runs [mh_sampler()] `R` times with the same target, proposal, start and
#' length, applies [chain_diagnostics()] to each chain, and compares the
#' estimates with the known truth. Replicates run one after another from
#' the current random number stream, so call `set.seed()` once beforehand
#' for reproducibility.
#'
#' Runtime is the elapsed time of the [mh_sampler()] call only, so ESS per
#' second measures sampling efficiency, not diagnostic overhead.
#'
#' @inheritParams mh_sampler
#' @inheritParams chain_diagnostics
#' @param R number of independent replicate chains.
#' @param true_mean known mean of the (back-transformed) target, or `NA`.
#' @param true_tail known \eqn{P(Y > tail\_cut)} under the target, or `NA`.
#'
#' @returns A list with
#'   * `results`: tibble, one row per replicate: `rep`, the
#'     [chain_diagnostics()] columns, `runtime_sec`, `ess_per_sec`,
#'     `err_mean` (`mean_est - true_mean`), `err_tail`
#'     (`tail_est - true_tail`).
#'   * `summary`: one-row tibble: `R`, `n_iter`, `burn_in`, `accept_rate`,
#'     `mean_est` (average over replicates), `true_mean`, `bias_mean`,
#'     `rmse_mean`, `mse_mean`, `sd_mean_est` (between-replicate SD of the
#'     estimate), `mcse_mean` (average within-chain MCSE), `ess`,
#'     `acf_lag1`, `tail_est`, `true_tail`, `bias_tail`, `rmse_tail`,
#'     `mse_tail`, `sd_tail_est`, `mcse_tail`, `ess_tail`, `cover_tail`
#'     (share of replicates with
#'     `abs(err_tail) <= 2 * mcse_tail`), `runtime_sec`, `ess_per_sec`
#'     (averages over replicates; `NA` chains are skipped).
#'     If `sd_mean_est` is close to `mcse_mean`, the within-chain MCSE is
#'     an honest measure of Monte Carlo error. `mse_mean` and `mse_tail`
#'     are the mean squared errors over replicates,
#'     \eqn{\frac{1}{R}\sum_r (\hat\theta_r - \theta)^2}, which equals
#'     squared bias plus variance (variance with divisor `R`); they are the
#'     squares of `rmse_mean` and `rmse_tail`.
#'   * `chain`: the first replicate's [mh_sampler()] output (the
#'     representative chain for trace and ACF plots).
#' @examples
#' set.seed(4000)
#' out <- run_condition(function(x) dnorm(x, log = TRUE), normal_rw(2.4),
#'                      x0 = 0, n_iter = 2000, burn_in = 200, R = 5,
#'                      tail_cut = 1.96, true_mean = 0,
#'                      true_tail = 1 - pnorm(1.96))
#' out$summary
#' @export
run_condition <- function(log_target, proposal, x0, n_iter, burn_in, R,
                          transform = identity, tail_cut = NULL,
                          true_mean = NA_real_, true_tail = NA_real_) {
  if (!is.numeric(R) || length(R) != 1 || R < 1 || R != round(R)) {
    stop("R must be a single whole number, at least 1.")
  }

  rows <- vector("list", R)
  first_chain <- NULL
  for (r in seq_len(R)) {
    start <- proc.time()[["elapsed"]]
    chain <- mh_sampler(log_target, n_iter, x0, proposal)
    runtime <- proc.time()[["elapsed"]] - start
    if (is.null(chain)) {
      stop("mh_sampler() rejected the inputs; see the message above.")
    }
    if (r == 1) {
      first_chain <- chain
    }
    diag <- chain_diagnostics(chain, burn_in, transform, tail_cut)
    rows[[r]] <- tibble::tibble(rep = r, diag, runtime_sec = runtime)
  }

  results <- dplyr::bind_rows(rows) |>
    dplyr::mutate(
      ess_per_sec = .data$ess / .data$runtime_sec,
      err_mean    = .data$mean_est - true_mean,
      err_tail    = .data$tail_est - true_tail
    )

  avg <- function(v) mean(v, na.rm = TRUE)
  mse  <- function(e) mean(e^2, na.rm = TRUE)
  rmse <- function(e) sqrt(mse(e))
  summary <- tibble::tibble(
    R           = R,
    n_iter      = n_iter,
    burn_in     = burn_in,
    accept_rate = avg(results$accept_rate),
    mean_est    = avg(results$mean_est),
    true_mean   = true_mean,
    bias_mean   = avg(results$err_mean),
    rmse_mean   = rmse(results$err_mean),
    mse_mean    = mse(results$err_mean),
    sd_mean_est = stats::sd(results$mean_est),
    mcse_mean   = avg(results$mcse_mean),
    ess         = avg(results$ess),
    acf_lag1    = avg(results$acf_lag1),
    tail_est    = avg(results$tail_est),
    true_tail   = true_tail,
    bias_tail   = avg(results$err_tail),
    rmse_tail   = rmse(results$err_tail),
    mse_tail    = mse(results$err_tail),
    sd_tail_est = stats::sd(results$tail_est),
    mcse_tail   = avg(results$mcse_tail),
    ess_tail    = avg(results$ess_tail),
    cover_tail  = avg(abs(results$err_tail) <= 2 * results$mcse_tail),
    runtime_sec = avg(results$runtime_sec),
    ess_per_sec = avg(results$ess_per_sec)
  )

  list(results = results, summary = summary, chain = first_chain)
}
