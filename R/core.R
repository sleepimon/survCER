# Core computations on prepared arms. Internal. These return every
# component needed to rebuild the CI at any level (see .ratio_ci()).

# CI endpoints (num +/- z * se_num) / denom_bc, as in the manuscript.
.ratio_ci <- function(num, se_num, denom_bc, level) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  endpoints <- (num + c(-1, 1) * z * se_num) / denom_bc
  c(lower = min(endpoints), upper = max(endpoints))
}

# Two-arm mean-based ICER, Section 3.1.
.icer_core <- function(arm0, arm1) {
  n0 <- arm0$n; n1 <- arm1$n; N <- n0 + n1

  dmuM <- arm1$muM - arm0$muM
  dmuT <- arm1$muT - arm0$muT
  if (abs(dmuT) <= .EPS) {
    stop("Estimated incremental restricted mean survival is (numerically) zero; ",
         "the ICER is not defined.", call. = FALSE)
  }
  R0_hat <- dmuM / dmuT

  if0 <- compute_gT_fast(arm0)
  if1 <- compute_gT_fast(arm1)
  gM0 <- compute_gM_fast(arm0, arm0$muM)
  gM1 <- compute_gM_fast(arm1, arm1$muM)

  sigma2_0 <- stats::var(gM0 - R0_hat * if0$gT)
  sigma2_1 <- stats::var(gM1 - R0_hat * if1$gT)

  # Equal- and unequal-n forms with the manuscript's N^{-1/2} correction.
  if (n0 == n1) {
    se_num <- sqrt((sigma2_0 + sigma2_1) / n0)
    denom_bc <- dmuT + (if0$mu_k0 - if1$mu_k0) / sqrt(n0)
  } else {
    w0 <- sqrt(1 + n1 / n0)
    w1 <- sqrt(1 + n0 / n1)
    se_num <- sqrt((w0^2 * sigma2_0 + w1^2 * sigma2_1) / N)
    denom_bc <- dmuT + (w0 * if0$mu_k0 - w1 * if1$mu_k0) / sqrt(N)
  }
  if (abs(denom_bc) <= .EPS) {
    stop("Bias-corrected CI denominator is (numerically) zero.", call. = FALSE)
  }

  # Diagnostics (not used in the CI): IF-based SEs of the two increments.
  se_dmuT <- sqrt(stats::var(if0$gT) / n0 + stats::var(if1$gT) / n1)
  se_dmuM <- sqrt(stats::var(gM0) / n0 + stats::var(gM1) / n1)

  list(estimate = R0_hat, num = dmuM, se_num = se_num, denom_bc = denom_bc,
       dmuM = dmuM, dmuT = dmuT, se_dmuM = se_dmuM, se_dmuT = se_dmuT,
       mu00 = if0$mu_k0, mu10 = if1$mu_k0,
       sigma2_0 = sigma2_0, sigma2_1 = sigma2_1,
       n0 = n0, n1 = n1)
}

# Single-arm ACER = muM / muT, Section 3.1 Eq. (5) and "CI1".
.acer_core <- function(arm) {
  n <- arm$n
  muM_hat <- arm$muM
  muT_hat <- arm$muT
  if (abs(muT_hat) <= .EPS) {
    stop("Estimated restricted mean survival is (numerically) zero.", call. = FALSE)
  }
  ACER_hat <- muM_hat / muT_hat
  ifT <- compute_gT_fast(arm)
  gM <- compute_gM_fast(arm, muM_hat)

  sigma2_hat <- stats::var(gM - ACER_hat * ifT$gT)
  se_num <- sqrt(sigma2_hat / n)
  denom_bc <- muT_hat - ifT$mu_k0
  if (abs(denom_bc) <= .EPS) {
    stop("Bias-corrected ACER denominator is (numerically) zero.", call. = FALSE)
  }

  list(estimate = ACER_hat, num = muM_hat, se_num = se_num, denom_bc = denom_bc,
       muM = muM_hat, muT = muT_hat,
       se_muM = sqrt(stats::var(gM) / n), se_muT = sqrt(stats::var(ifT$gT) / n),
       mu0 = ifT$mu_k0, sigma2 = sigma2_hat, n = n)
}
