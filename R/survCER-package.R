#' survCER: Statistical Inference for Cost-Effectiveness Ratios
#' with Censored Survival Data
#'
#' The package provides four functions.
#' \itemize{
#'   \item \code{\link{icer_ci}()} estimates the incremental cost-effectiveness
#'     ratio (ICER) and both arm-specific average cost-effectiveness ratios
#'     (ACERs), with confidence intervals.
#'   \item \code{\link{acer_ci}()} estimates the ACER and its confidence
#'     interval for one arm.
#'   \item \code{\link{simulate_icer_data}()} generates cost and survival
#'     data for two arms with a specified ICER and censoring proportion.
#'   \item \code{\link{icer_sim_truth}()} computes the population values
#'     of the ratios, mean costs and restricted mean survival times.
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

# Numerical tolerance for near-zero denominators.
.EPS <- 1e-10
