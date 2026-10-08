#' icerci: Influence-Function Confidence Intervals for Cost-Effectiveness
#' Ratios with Censored Data
#'
#' The main user-facing functions are:
#' \itemize{
#'   \item [icer_ci()]: two-arm mean-based ICER with its bias-corrected
#'     influence-function normal CI, plus both arm-specific ACERs.
#'   \item [acer_ci()]: average cost-effectiveness ratio for a single arm.
#'   \item [simulate_icer_data()]: the data-generating mechanism used in the
#'     simulation study of the accompanying paper.
#' }
#'
#' @keywords internal
#' @importFrom survival survfit Surv
#' @importFrom stats qnorm var pnorm runif rexp rnorm uniroot setNames
"_PACKAGE"

# Numerical floor used throughout (identical to the simulation script).
.EPS <- 1e-10
