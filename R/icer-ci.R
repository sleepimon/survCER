#' ICER with an influence-function normal confidence interval
#'
#' Estimates the mean-based incremental cost-effectiveness ratio
#' \deqn{R_0 = \frac{\mu^M_1 - \mu^M_0}{\mu^T_1 - \mu^T_0}}{R0 = (muM1 - muM0) / (muT1 - muT0)}
#' restricted to the horizon `tau`, where \eqn{\mu^M_k} is the mean cost in
#' arm \eqn{k} (Bang-Tsiatis inverse-probability-of-censoring weighted
#' estimator) and \eqn{\mu^T_k} the restricted mean survival time
#' (Kaplan-Meier). The confidence interval is
#' \deqn{\frac{\hat\Delta_M \pm z_{1-\alpha/2}\,\widehat{SE}}{\hat\Delta_T + \hat c / \sqrt{N}}}{(dM +/- z * SE) / (dT + c / sqrt(N))}
#' where \eqn{\hat\Delta_M} and \eqn{\hat\Delta_T} are the treatment-minus-control
#' differences in estimated mean cost and restricted mean survival time.
#' The standard error \eqn{\widehat{SE}} of
#' \eqn{\hat\Delta_M - R_0\hat\Delta_T} is estimated using the influence
#' functions of both estimators. The finite-sample correction
#' \eqn{\hat c / \sqrt{N}} is computed from the Kaplan-Meier influence
#' functions in the two arms, where \eqn{N} is the total sample size.
#' The function also returns the ACER for each arm (see \code{\link{acer_ci}()}).
#'
#' @section Data requirements:
#' One row per subject. `time` is the observed follow-up
#' \eqn{X = \min(T, C)}, `status` is 1 if the terminating event (death) was
#' observed and 0 if censored, and `cost` is the cumulative cost observed
#' over \eqn{[0, \min(X, \tau)]}. Costs incurred after `tau` must be
#' removed by the user before calling this function, because only the
#' user knows how costs accrue between visits (for example, pro-rating a
#' cost record that straddles `tau`). Subjects with `time >= tau` are
#' treated as fully observed on \eqn{[0, \tau]}.
#'
#' @param data A data frame with one row per subject. If \code{NULL},
#'   supply the analysis variables as vectors of equal length.
#' @param time,cost,arm Column names (character) in `data`, or
#'   vectors of equal length when `data = NULL`.
#' @param status Column name in \code{data} or a vector when \code{data = NULL}.
#'   Use 0 for censoring and 1 for an observed event. For factors, the
#'   labels \code{"0"} and \code{"1"} determine the status regardless of
#'   the order of the levels.
#' @param tau Restriction horizon (positive number, same units as `time`).
#' @param treated The value of `arm` that identifies the treatment (new)
#'   group. Defaults to `1` for 0/1 coding, the second level for factors,
#'   and the second sorted unique value otherwise.
#' @param level Confidence level.
#' @param quiet If `TRUE`, suppress diagnostic warnings (useful inside
#'   simulation loops).
#'
#' @return A list of class \code{icer_fit}. The \code{icer} component
#'   contains the incremental ratio, cost and survival differences, and
#'   quantities used to compute confidence intervals. The \code{acer}
#'   component contains the separate \code{control} and \code{treated}
#'   estimates. The \code{arms} data frame gives one row of diagnostics
#'   per arm. The remaining components record the group labels (\code{groups}),
#'   horizon (\code{tau}), confidence level (\code{level}) and original
#'   \code{call}. Use \code{coef()} for the three point estimates and
#'   \code{confint()} for their intervals.
#' @seealso \link{icer-methods} for extracting and summarizing estimates.
#'
#' @references
#' Bang H, Tsiatis AA (2000). Estimating medical costs with censored data.
#' Biometrika 87(2):329-343.
#'
#' Stute W (1995). The central limit theorem under random censorship.
#' Annals of Statistics 23(2):422-439. \doi{10.1214/aos/1176324528}
#'
#' @examples
#' set.seed(1)
#' d <- simulate_icer_data(n0 = 150, n1 = 150, R0 = 3000, censoring = 0.3)
#' fit <- icer_ci(d, time = "time", status = "status", cost = "cost",
#'                arm = "arm", tau = 30)
#' fit
#' confint(fit, level = 0.90)
#' summary(fit)
#' @export
icer_ci <- function(data = NULL, time, status, cost, arm, tau,
                    treated = NULL, level = 0.95, quiet = FALSE) {
  cl <- match.call()
  d <- .collect_inputs(data, time = time, status = status, cost = cost, arm = arm)
  .check_level(level)
  .check_tau(tau)

  a <- d$arm
  levs <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
  if (length(levs) != 2L) {
    stop("`arm` must take exactly two distinct values; found ", length(levs), ".",
         call. = FALSE)
  }
  if (is.null(treated)) {
    treated <- if (all(levs %in% c(0, 1))) 1 else levs[2]
  }
  if (!treated %in% levs) {
    stop("`treated` (", format(treated), ") is not one of the values of `arm`: ",
         paste(levs, collapse = ", "), ".", call. = FALSE)
  }
  control <- levs[levs != treated]
  is1 <- a == treated

  arm0 <- .make_arm(d$time[!is1], d$status[!is1], d$cost[!is1], tau)
  arm1 <- .make_arm(d$time[is1], d$status[is1], d$cost[is1], tau)

  diag0 <- .arm_diagnostics(arm0$arm, arm0$raw, tau, label = paste0("control (", control, ")"), quiet)
  diag1 <- .arm_diagnostics(arm1$arm, arm1$raw, tau, label = paste0("treated (", treated, ")"), quiet)

  icer <- .icer_core(arm0$arm, arm1$arm)
  acer0 <- .acer_core(arm0$arm)
  acer1 <- .acer_core(arm1$arm)

  if (!quiet) {
    z <- stats::qnorm(1 - (1 - level) / 2)
    if (abs(icer$dmuT) < z * icer$se_dmuT) {
      warning("The difference in restricted mean survival is not significantly ",
              "different from zero at the requested level (|dT|/SE = ",
              format(abs(icer$dmuT) / icer$se_dmuT, digits = 3), "). ",
              "Ratio-based intervals can be unreliable in this situation; ",
              "consider reporting incremental net benefit as well.", call. = FALSE)
    }
    if (sign(icer$denom_bc) != sign(icer$dmuT)) {
      warning("The bias-corrected denominator has the opposite sign of the ",
              "estimated survival difference; the CI is not interpretable.",
              call. = FALSE)
    }
  }

  structure(list(
    icer = icer,
    acer = list(control = acer0, treated = acer1),
    arms = rbind(control = diag0, treated = diag1),
    groups = c(control = format(control), treated = format(treated)),
    tau = tau, level = level, call = cl
  ), class = "icer_fit")
}

#' Average cost-effectiveness ratio for one arm
#'
#' Estimates the average cost-effectiveness ratio \eqn{\mu^M / \mu^T}
#' for a single group by dividing the estimated mean cost by the estimated
#' restricted mean survival time. The normal confidence interval uses the
#' influence functions of both estimators to account for their correlation
#' and applies a finite-sample correction to the denominator.
#' See \code{\link{icer_ci}()} for the data requirements.
#'
#' @inheritParams icer_ci
#' @param time,cost Column names in `data`, or vectors when
#'   `data = NULL`.
#' @return A list of class \code{acer_fit}. The \code{acer} component
#'   contains the average cost-effectiveness ratio, estimated mean cost,
#'   restricted mean survival time and quantities used for the confidence
#'   interval. The \code{arm} component is a one-row data frame of
#'   diagnostics. The list also stores \code{tau}, \code{level} and the
#'   original \code{call}. Use \code{coef()} for the point estimate and
#'   \code{confint()} for its interval.
#' @seealso \link{icer-methods} for extracting estimates and intervals.
#' @examples
#' set.seed(2)
#' d <- simulate_icer_data(n0 = 200, n1 = 200, R0 = 3000, censoring = 0.1)
#' acer_ci(d[d$arm == 0, ], "time", "status", "cost", tau = 30)
#' @export
acer_ci <- function(data = NULL, time, status, cost, tau,
                    level = 0.95, quiet = FALSE) {
  cl <- match.call()
  d <- .collect_inputs(data, time = time, status = status, cost = cost)
  .check_level(level)
  .check_tau(tau)
  a <- .make_arm(d$time, d$status, d$cost, tau)
  diag <- .arm_diagnostics(a$arm, a$raw, tau, label = "this arm", quiet)
  structure(list(acer = .acer_core(a$arm), arm = diag, tau = tau, level = level,
                 call = cl), class = "acer_fit")
}

# ---------------------------------------------------------------------------
# Input handling (internal)
# ---------------------------------------------------------------------------

.collect_inputs <- function(data, ...) {
  args <- list(...)
  if (is.null(data)) {
    out <- args
  } else {
    if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
    out <- lapply(names(args), function(nm) {
      col <- args[[nm]]
      if (!is.character(col) || length(col) != 1L) {
        stop("When `data` is supplied, `", nm, "` must be a single column name.",
             call. = FALSE)
      }
      if (!col %in% names(data)) {
        stop("Column `", col, "` (for `", nm, "`) not found in `data`.", call. = FALSE)
      }
      data[[col]]
    })
    names(out) <- names(args)
  }

  n <- length(out$time)
  if (n == 0L) stop("No observations.", call. = FALSE)
  if (any(lengths(out) != n)) stop("All inputs must have the same length.", call. = FALSE)

  # Read 0/1 labels before validation. Integer factor codes depend on level order.
  if (is.factor(out$status)) out$status <- as.character(out$status)
  nas <- Reduce(`|`, lapply(out, is.na))
  if (any(nas)) {
    stop(sum(nas), " row(s) have missing values in the analysis variables. ",
         "Remove or impute them before calling.", call. = FALSE)
  }
  if (!is.numeric(out$time) || any(!is.finite(out$time)) || any(out$time < 0)) {
    stop("`time` must be finite, numeric and non-negative.", call. = FALSE)
  }
  st <- out$status
  if (is.logical(st)) st <- as.integer(st)
  if (!all(st %in% c(0, 1))) stop("`status` must be coded 0 (censored) / 1 (event).",
                                  call. = FALSE)
  out$status <- as.integer(st)
  if (!is.numeric(out$cost) || any(!is.finite(out$cost))) {
    stop("`cost` must be finite and numeric.", call. = FALSE)
  }
  if (any(out$cost < 0)) {
    warning("Some costs are negative; the estimators remain defined but check the data.",
            call. = FALSE)
  }
  out
}

.check_tau <- function(tau) {
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("`tau` must be a single positive number.", call. = FALSE)
  }
}

.check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
}

.make_arm <- function(time, status, cost, tau) {
  if (length(time) < 2L) stop("Each arm needs at least two subjects.", call. = FALSE)
  tr <- truncate_at_tau(time, status, tau)
  list(arm = prepare_arm(tr$time, tr$status, cost),
       raw = list(time = time, status = status))
}

.arm_diagnostics <- function(arm, raw, tau, label, quiet) {
  cens_before_tau <- sum(raw$status == 0L & raw$time < tau)
  K_tau <- km_eval_fast(arm$fitK, tau - 1e-12 * max(1, tau))
  max_time <- max(raw$time)
  last_is_cens <- arm$cens[which.max(arm$X)] == 1L

  if (!quiet) {
    if (sum(arm$Delta) == 0L) {
      warning("No uncensored subjects in the ", label, " group.", call. = FALSE)
    }
    if (max_time < tau && last_is_cens) {
      warning("In the ", label, " group the longest follow-up (", format(max_time),
              ") is shorter than tau and censored, so restricted mean survival ",
              "beyond it is not identified. Consider a smaller tau.", call. = FALSE)
    }
    if (K_tau < 0.10) {
      warning("In the ", label, " group the estimated probability of remaining ",
              "uncensored up to tau is ", format(K_tau, digits = 3),
              "; inverse-probability weights are unstable. Consider a smaller tau.",
              call. = FALSE)
    }
  }

  # complete = died before tau or followed up to tau (status 1 after truncation)
  data.frame(n = arm$n, complete = sum(arm$Delta),
             censored_before_tau = cens_before_tau,
             prop_censored = cens_before_tau / arm$n,
             K_tau = K_tau, mean_cost = arm$muM, rmst = arm$muT)
}
