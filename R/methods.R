#' Methods for icer_fit and acer_fit objects
#'
#' @param object,x A fit from \code{\link{icer_ci}()} or \code{\link{acer_ci}()}.
#'   The print method for a two-arm summary accepts \code{summary(fit)}.
#' @param parm For a two-arm fit, select rows of the confidence interval
#'   matrix by name or position. The default returns all three ratios.
#'   A single-arm fit always returns the ACER interval and ignores \code{parm}.
#' @param level Confidence level. The interval is recomputed from the stored
#'   components, so any level can be requested without refitting.
#' @param digits Number of significant digits to print.
#' @param ... Unused.
#'
#' @return
#' \describe{
#'   \item{\code{coef()}}{A named numeric vector of point estimates. A
#'     two-arm fit returns \code{ICER}, \code{ACER_control} and
#'     \code{ACER_treated}, in that order. A single-arm fit returns
#'     one value named \code{ACER}.}
#'   \item{\code{confint()}}{A numeric matrix with one row per requested
#'     ratio and two columns giving the lower and upper confidence limits
#'     at the requested \code{level}. Selecting one ratio still returns
#'     a one-row matrix.}
#'   \item{\code{summary()}}{For a two-arm fit, a list of class
#'     \code{summary.icer_fit}. The \code{ratios} matrix contains estimates
#'     and confidence limits. The \code{increments} data frame gives the
#'     treatment-minus-control differences in mean cost and restricted mean
#'     survival time, their standard errors, z statistics and p-values.
#'     The \code{arms} data frame contains per-arm estimates and diagnostics.
#'     The list also includes \code{tau}, \code{level}, \code{groups}
#'     and the original \code{call}.}
#'   \item{\code{as.data.frame()}}{For a two-arm fit, a three-row data
#'     frame with one row per ratio. The columns are \code{parameter},
#'     \code{estimate}, \code{lower}, \code{upper}, \code{level} and
#'     \code{tau}. The interval limits use the level set when fitting.}
#'   \item{\code{print()}}{Displays the fit or two-arm summary and
#'     returns the input object invisibly.}
#' }
#' @examples
#' set.seed(2026)
#' d <- simulate_icer_data(300, 300, censoring = 0.30)
#' fit <- icer_ci(d, "time", "status", "cost", "arm", tau = 30)
#' coef(fit)
#' confint(fit, parm = "ICER", level = 0.90)
#' summary(fit)$increments
#' as.data.frame(fit)
#'
#' a <- acer_ci(d[d$arm == 1, ], "time", "status", "cost", tau = 30)
#' coef(a)
#' confint(a)
#' @name icer-methods
NULL

.est_table <- function(fit, level) {
  comps <- list(ICER = fit$icer, ACER_control = fit$acer$control,
                ACER_treated = fit$acer$treated)
  out <- t(vapply(comps, function(c) {
    ci <- .ratio_ci(c$num, c$se_num, c$denom_bc, level)
    c(estimate = c$estimate, lower = ci[["lower"]], upper = ci[["upper"]])
  }, numeric(3)))
  out
}

#' @rdname icer-methods
#' @export
coef.icer_fit <- function(object, ...) {
  c(ICER = object$icer$estimate, ACER_control = object$acer$control$estimate,
    ACER_treated = object$acer$treated$estimate)
}

#' @rdname icer-methods
#' @export
confint.icer_fit <- function(object, parm, level = object$level, ...) {
  tab <- .est_table(object, level)[, c("lower", "upper"), drop = FALSE]
  pct <- paste0(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2), trim = TRUE), " %")
  colnames(tab) <- pct
  if (!missing(parm)) tab <- tab[parm, , drop = FALSE]
  tab
}

#' @rdname icer-methods
#' @export
print.icer_fit <- function(x, digits = 4, ...) {
  cat("Mean-based ICER with censored cost and survival data\n")
  cat(sprintf("  Treated: %s   Control: %s   Horizon tau = %s\n",
              x$groups[["treated"]], x$groups[["control"]], format(x$tau)))
  cat(sprintf("  n = %d (treated) / %d (control)\n\n",
              x$icer$n1, x$icer$n0))
  ci <- .ratio_ci(x$icer$num, x$icer$se_num, x$icer$denom_bc, x$level)
  cat(sprintf("  ICER = %s\n", format(x$icer$estimate, digits = digits)))
  cat(sprintf("  %g%% CI (IF normal, bias-corrected): [%s, %s]\n",
              100 * x$level, format(ci[["lower"]], digits = digits),
              format(ci[["upper"]], digits = digits)))
  cat(sprintf("  Incremental cost = %s   Incremental RMST = %s\n",
              format(x$icer$dmuM, digits = digits), format(x$icer$dmuT, digits = digits)))
  invisible(x)
}

#' @rdname icer-methods
#' @export
summary.icer_fit <- function(object, level = object$level, ...) {
  tab <- .est_table(object, level)
  incr <- data.frame(
    estimate = c(object$icer$dmuM, object$icer$dmuT),
    se = c(object$icer$se_dmuM, object$icer$se_dmuT),
    row.names = c("Incremental mean cost", "Incremental RMST")
  )
  incr$z <- incr$estimate / incr$se
  incr$p_value <- 2 * stats::pnorm(-abs(incr$z))
  structure(list(ratios = tab, increments = incr, arms = object$arms,
                 tau = object$tau, level = level, groups = object$groups,
                 call = object$call),
            class = "summary.icer_fit")
}

#' @rdname icer-methods
#' @export
print.summary.icer_fit <- function(x, digits = 4, ...) {
  cat("Call:\n"); print(x$call); cat("\n")
  cat(sprintf("Horizon tau = %s; treated = %s, control = %s\n\n",
              format(x$tau), x$groups[["treated"]], x$groups[["control"]]))
  cat(sprintf("Cost-effectiveness ratios (%g%% IF normal CI, bias-corrected):\n",
              100 * x$level))
  print(signif(x$ratios, digits))
  cat("\nIncrements (treated - control), IF standard errors:\n")
  print(signif(x$increments, digits))
  cat("\nPer-arm summary:\n")
  print(signif(x$arms, digits))
  invisible(x)
}

#' @rdname icer-methods
#' @export
as.data.frame.icer_fit <- function(x, ...) {
  tab <- .est_table(x, x$level)
  data.frame(parameter = rownames(tab), tab, level = x$level, tau = x$tau,
             row.names = NULL)
}

#' @rdname icer-methods
#' @export
coef.acer_fit <- function(object, ...) c(ACER = object$acer$estimate)

#' @rdname icer-methods
#' @export
confint.acer_fit <- function(object, parm, level = object$level, ...) {
  a <- object$acer
  ci <- .ratio_ci(a$num, a$se_num, a$denom_bc, level)
  m <- matrix(ci, nrow = 1, dimnames = list("ACER", paste0(
    format(100 * c((1 - level) / 2, 1 - (1 - level) / 2), trim = TRUE), " %")))
  m
}

#' @rdname icer-methods
#' @export
print.acer_fit <- function(x, digits = 4, ...) {
  a <- x$acer
  ci <- .ratio_ci(a$num, a$se_num, a$denom_bc, x$level)
  cat(sprintf("Average cost-effectiveness ratio (horizon tau = %s, n = %d)\n",
              format(x$tau), a$n))
  cat(sprintf("  ACER = %s   (mean cost %s / RMST %s)\n",
              format(a$estimate, digits = digits), format(a$muM, digits = digits),
              format(a$muT, digits = digits)))
  cat(sprintf("  %g%% CI (IF normal, bias-corrected): [%s, %s]\n", 100 * x$level,
              format(ci[["lower"]], digits = digits), format(ci[["upper"]], digits = digits)))
  invisible(x)
}
