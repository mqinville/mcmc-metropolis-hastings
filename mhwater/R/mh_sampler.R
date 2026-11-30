#' Metropolis-Hastings sampler
#'
#' Draws a Markov chain whose stationary distribution is \eqn{\pi}, working
#' entirely with log densities to reduce numerical underflow. At each step a
#' candidate \eqn{Y} is drawn from the proposal \eqn{q(\cdot \mid X_t)} and
#' accepted with probability
#' \deqn{\alpha(x, y) = \min\left\{1,
#'   \frac{\pi(y)\, q(x \mid y)}{\pi(x)\, q(y \mid x)}\right\}}
#' (Chib and Greenberg 1995, eq. 4; Rizzo 2019, Section 11.2.1, eq. 11.3).
#' On the log scale the log ratio is
#' \deqn{\log r = \log\pi(y) + \log q(x \mid y) - \log\pi(x) -
#'   \log q(y \mid x),}
#' and the candidate is accepted when \eqn{\log U \le \min(0, \log r)} with
#' \eqn{U \sim Uniform(0, 1)}. When the candidate is rejected the chain stays
#' at \eqn{X_t}.
#'
#' For a symmetric proposal such as [normal_rw()] the two `log_q` terms
#' cancel and \eqn{\log r = \log\pi(y) - \log\pi(x)}: the random walk
#' Metropolis sampler (Rizzo 2019, Sections 11.2.2-11.2.3).
#'
#' A candidate is rejected when `log_target(y)` is `-Inf` (zero density, e.g.
#' outside the support), `NA` or `NaN`, when the proposal density of the
#' candidate is zero, or when \eqn{\log r} is `NaN`/`NA`/`-Inf`.
#'
#' @details The target only needs to be known up to an additive constant on
#'   the log scale. A starting value with a tiny but positive density is fine
#'   because only its log (finite) is used; the raw density may underflow to
#'   0 without harm.
#'
#'   For positive-valued targets (concentrations) run the chain on
#'   \eqn{Z = \log Y}: pass `make_target(fit)$log_density_z` as `log_target`
#'   with [normal_rw()], then back-transform the draws with `exp()`.
#'
#' @param log_target function of one number returning the log of the target
#'   density, \eqn{\log\pi(x)}; `-Inf` means zero density. Example:
#'   `function(x) dnorm(x, log = TRUE)`.
#' @param n_iter total chain length, **including** the starting value (so
#'   `x[1] == x0`). A single whole number, at least 2.
#' @param x0 starting value; `log_target(x0)` must be finite.
#' @param proposal the proposal distribution: a list with functions
#'   `draw(x)` (one candidate given the current state `x`) and
#'   `log_q(to, from)` (log density of proposing `to` from `from`), as
#'   returned by [normal_rw()], [lognormal_rw()] or [gamma_independence()].
#'
#' @returns A list with elements `x` (numeric vector of length `n_iter`, the
#'   chain), `accept_rate` (proportion of the `n_iter - 1` candidates that
#'   were accepted) and `proposal` (the proposal's `name`, or
#'   `"custom proposal"` if it has none). If an input is invalid, a message
#'   is printed and `NULL` is returned.
#' @references Chib, S. and Greenberg, E. (1995). Understanding the
#'   Metropolis-Hastings algorithm. *The American Statistician*, 49(4),
#'   327-335.
#'
#'   Rizzo, M. L. (2019). *Statistical Computing with R* (2nd ed.),
#'   Chapter 11. Chapman & Hall/CRC.
#' @importFrom stats runif
#' @examples
#' set.seed(1)
#' chain <- mh_sampler(function(x) dnorm(x, log = TRUE),
#'                     n_iter = 5000, x0 = 0, proposal = normal_rw(2.4))
#' chain$accept_rate
#' mean(chain$x[-(1:500)])        # close to 0
#'
#' # Positive target: run on z = log(y), then back-transform with exp().
#' fits <- fit_candidates(tp_clean$value)
#' tgt  <- make_target(fits$lnorm, threshold = 30)
#' chain <- mh_sampler(tgt$log_density_z, n_iter = 10000, x0 = log(14),
#'                     proposal = normal_rw(1))
#' y <- exp(chain$x[-(1:1000)])
#' mean(y > tgt$threshold)        # compare with tgt$p_exceed
#' @export
mh_sampler <- function(log_target, n_iter, x0, proposal) {
  if (!is.numeric(n_iter) || length(n_iter) != 1 || !is.finite(n_iter) ||
      n_iter != round(n_iter)) {
    print("n_iter must be a single whole number, at least 2.")
    return(NULL)
  }
  if (n_iter < 2) {
    print("n_iter must be at least 2.")
    return(NULL)
  }

  if (!is.list(proposal) || !is.function(proposal$draw) ||
      !is.function(proposal$log_q)) {
    print(paste0("proposal must be a list with functions draw(x) and ",
                 "log_q(to, from), e.g. normal_rw(1)."))
    return(NULL)
  }

  current_lp <- log_target(x0)
  if (length(current_lp) != 1 || !is.finite(current_lp)) {
    print(paste0("log_target(x0) is not finite: choose a starting value ",
                 "inside the support of the target."))
    return(NULL)
  }

  x <- numeric(n_iter)
  x[1] <- x0
  n_accept <- 0

  for (i in 2:n_iter) {
    x_t <- x[i - 1]
    y <- proposal$draw(x_t)

    # A NA/NaN log density counts as zero density (-Inf): reject.
    lp_y <- log_target(y)
    if (is.na(lp_y)) {
      lp_y <- -Inf
    }

    # Log MH ratio (Chib and Greenberg 1995; Rizzo 2019 eq. 11.3):
    #   log r = log pi(y) + log q(x|y) - log pi(x) - log q(y|x).
    # A zero proposal density for the drawn candidate (log q(y|x) = -Inf),
    # or an undefined/-Inf ratio, rejects the candidate.
    lq_forward <- proposal$log_q(y, x_t)
    if (is.na(lq_forward) || lq_forward == -Inf) {
      log_r <- -Inf
    } else {
      log_r <- lp_y + proposal$log_q(x_t, y) - current_lp - lq_forward
      if (is.na(log_r)) {
        log_r <- -Inf
      }
    }

    # Accept when log(U) <= min(0, log r); log(U) < 0 always, so the min(0, .)
    # is implicit but written out to match the stated algorithm.
    log_u <- log(stats::runif(1))
    if (log_u <= min(0, log_r)) {
      x[i] <- y
      current_lp <- lp_y
      n_accept <- n_accept + 1
    } else {
      x[i] <- x_t
    }
  }

  proposal_name <- proposal$name
  if (is.null(proposal_name)) {
    proposal_name <- "custom proposal"
  }

  list(x = x, accept_rate = n_accept / (n_iter - 1), proposal = proposal_name)
}
