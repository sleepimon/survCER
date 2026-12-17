#' Simulate two-arm censored cost-effectiveness data
#'
#' In arm \eqn{k}, survival time follows an exponential distribution with
#' rate \eqn{\lambda_k}. Follow-up ends at death, censoring or the time
#' horizon \code{L}, whichever comes first. The exponential censoring rate
#' in each arm is chosen to give the specified censoring proportion.
#' Cost is
#' \deqn{M = M_{init} + b \cdot X + d \cdot 1\{\Delta = 1, T \le \min(t_c, L)\}}
#' with log-normal initial cost \eqn{M_{init}}, uniform annual cost rate
#' \eqn{b}, and log-normal terminal cost \eqn{d}. The target ICER `R0` is
#' attained exactly by shifting the treatment arm's annual cost rate
#' (which keeps every cost positive).
#'
#' The control arm is generated first. Use \code{set.seed()} before
#' calling \code{simulate_icer_data()} to reproduce a simulated data set.
#'
#' @param n0,n1 Sample sizes of the control and treatment arms.
#' @param R0 Target (true) ICER.
#' @param censoring Target censoring proportion in \[0, 1).
#' @param lambda0,lambda1 Exponential hazard rates in the two arms.
#' @param L Administrative horizon (also the restriction time tau).
#' @param terminal_cut Terminal cost is charged only for deaths before
#'   `min(terminal_cut, L)`.
#' @param params Optional list overriding the cost-distribution parameters;
#'   see `survCER:::.default_sim_params()`.
#' @param latent If `TRUE`, also return the latent `T` and `C`.
#'
#' @return A data frame with one row per simulated participant. It contains
#'   observed follow-up (\code{time}), a completion indicator (\code{status},
#'   1 for death or follow-up through \code{L}, 0 for earlier censoring),
#'   accumulated \code{cost} and \code{arm} (0 for control, 1 for treatment).
#'   With \code{latent = TRUE}, the additional columns \code{T} and \code{C}
#'   give survival time truncated at \code{L} and censoring time.
#'   The \code{"truth"} attribute holds the named vector returned by
#'   \code{\link{icer_sim_truth}()}.
#' @examples
#' set.seed(20260910)
#' d <- simulate_icer_data(300, 300, R0 = 1500, censoring = 0.3)
#' attr(d, "truth")
#' head(d)
#' @export
simulate_icer_data <- function(n0, n1, R0 = 3000, censoring = 0,
                               lambda0 = 0.10, lambda1 = 0.05, L = 30,
                               terminal_cut = 10, params = NULL,
                               latent = FALSE) {
  p <- .default_sim_params()
  if (!is.null(params)) p[names(params)] <- params
  if (censoring < 0 || censoring >= 1) stop("`censoring` must be in [0, 1).", call. = FALSE)

  truth <- icer_sim_truth(R0, lambda0, lambda1, L, terminal_cut, p)
  d0 <- .gen_arm(n0, lambda0, censoring, p$M0_0, p$b_0, p$d_0, L, terminal_cut, 0)
  d1 <- .gen_arm(n1, lambda1, censoring, p$M0_1, p$b_1, p$d_1, L, terminal_cut,
                 truth[["rate_shift"]])
  d0$arm <- 0L
  d1$arm <- 1L
  out <- rbind(d0, d1)
  out$time <- pmin(out$T, out$C)
  out$status <- as.integer(out$T <= out$C)
  keep <- c("time", "status", "cost", "arm", if (latent) c("T", "C"))
  out <- out[, keep]
  rownames(out) <- NULL
  attr(out, "truth") <- truth
  out
}

#' True parameter values of the simulation design
#'
#' @inheritParams simulate_icer_data
#' @param p Parameter list as returned by `survCER:::.default_sim_params()`.
#' @return A named numeric vector of nine population values. Suffixes 0 and
#'   1 identify the control and treatment arms. The vector contains the ICER
#'   (\code{R0}), arm-specific ratios (\code{ACER0}, \code{ACER1}), mean
#'   costs (\code{muM0}, \code{muM1}), restricted mean survival times
#'   (\code{muT0}, \code{muT1}), the survival gain
#'   (\code{dT = muT1 - muT0}) and the amount added to the treatment
#'   arm's annual cost rate to attain the target ICER (\code{rate_shift}).
#' @examples
#' icer_sim_truth(R0 = 6000, lambda1 = 0.095)
#' @export
icer_sim_truth <- function(R0, lambda0 = 0.10, lambda1 = 0.05, L = 30,
                           terminal_cut = 10, p = .default_sim_params()) {
  muT0 <- .true_muT(lambda0, L)
  muT1 <- .true_muT(lambda1, L)
  muM0 <- .true_muM(lambda0, p$M0_0, p$b_0, p$d_0, L, terminal_cut)
  muM1_base <- .true_muM(lambda1, p$M0_1, p$b_1, p$d_1, L, terminal_cut)
  premium <- R0 * (muT1 - muT0) - (muM1_base - muM0)
  rate_shift <- premium / muT1
  if (p$b_1$base + rate_shift <= 0) {
    stop("The requested R0 would make some annual cost rates non-positive.",
         call. = FALSE)
  }
  muM1 <- .true_muM(lambda1, p$M0_1, p$b_1, p$d_1, L, terminal_cut, rate_shift)
  c(R0 = (muM1 - muM0) / (muT1 - muT0), ACER0 = muM0 / muT0, ACER1 = muM1 / muT1,
    muM0 = muM0, muM1 = muM1, muT0 = muT0, muT1 = muT1, dT = muT1 - muT0,
    rate_shift = rate_shift)
}

.default_sim_params <- function() {
  list(
    M0_0 = list(mean = 5,   sd = 1,   const = 1000),
    b_0  = list(base = 800, range = 800),
    d_0  = list(mean = 6,   sd = 1.5, const = 1000),
    M0_1 = list(mean = 5.5, sd = 1,   const = 1500),
    b_1  = list(base = 1200, range = 1000),
    d_1  = list(mean = 6.2, sd = 1.5, const = 1200)
  )
}

.true_muT <- function(lambda, L) (1 - exp(-lambda * L)) / lambda

.true_muM <- function(lambda, M0_params, b_params, d_params, L,
                      terminal_cut = 10, rate_shift = 0) {
  E_Minit <- exp(M0_params$mean + M0_params$sd^2 / 2) + M0_params$const
  E_b <- b_params$base + b_params$range / 2 + rate_shift
  E_terminal <- exp(d_params$mean + d_params$sd^2 / 2) + d_params$const
  E_Minit + E_b * .true_muT(lambda, L) +
    E_terminal * (1 - exp(-lambda * min(terminal_cut, L)))
}

.calibrate_censoring_rate <- function(q, lambda, L) {
  if (q == 0) return(0)
  f <- function(g) g / (lambda + g) * (1 - exp(-(lambda + g) * L)) - q
  stats::uniroot(f, interval = c(0, 100 / L), tol = 1e-12)$root
}

# Keep the draw order fixed so seeded simulations remain reproducible.
.gen_arm <- function(n, lambda, q, M0_params, b_params, d_params, L,
                     terminal_cut, rate_shift) {
  T_raw <- stats::rexp(n, lambda)
  T <- pmin(T_raw, L)
  gamma <- .calibrate_censoring_rate(q, lambda, L)
  C <- if (gamma == 0) rep(Inf, n) else stats::rexp(n, gamma)
  X <- pmin(T, C)
  Delta <- as.integer(T <= C)
  M_init <- exp(stats::rnorm(n, M0_params$mean, M0_params$sd)) + M0_params$const
  b_annual <- stats::runif(n, b_params$base, b_params$base + b_params$range) + rate_shift
  d_terminal <- exp(stats::rnorm(n, d_params$mean, d_params$sd)) + d_params$const
  cost <- M_init + b_annual * X +
    d_terminal * as.numeric(Delta == 1L & T_raw <= min(terminal_cut, L))
  data.frame(T = T, C = C, cost = cost)
}
