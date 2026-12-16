#' survCER: Statistical Inference for Cost-Effectiveness Ratios
#' with Censored Survival Data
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
#' @author
#' The authors are Wenpu Ma,
#' Gengsheng Qin (\email{gqin@gsu.edu},
#' \href{https://orcid.org/0000-0002-8058-3124}{ORCID})
#' and Chi-Kuang Yeh (\href{https://orcid.org/0000-0001-7057-2096}{ORCID}).
#'
#' Chi-Kuang Yeh maintains the package and can be reached at
#' \email{cyeh@gsu.edu}.
#' @keywords internal
#' @importFrom survival survfit Surv
#' @importFrom stats qnorm var pnorm runif rexp rnorm uniroot setNames
"_PACKAGE"

# Numerical floor used throughout (identical to the simulation script).
.EPS <- 1e-10
