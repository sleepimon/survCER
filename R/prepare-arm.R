# Per-arm setup: both KM fits, point estimates and the censoring-jump table,
# computed once and shared by the ICER and ACER calculations. Internal.
#
# time, status, cost: observed follow-up X = min(T, C), event indicator
# Delta = 1(T <= C), and cost accumulated over [0, X]. Already restricted
# to the horizon by the caller.
prepare_arm <- function(time, status, cost) {
  X <- as.numeric(time)
  Delta <- as.integer(status)
  M <- as.numeric(cost)
  cens <- 1L - Delta
  n <- length(X)

  fitK <- survival::survfit(survival::Surv(X, cens) ~ 1, type = "kaplan-meier")
  fitS <- survival::survfit(survival::Surv(X, Delta) ~ 1, type = "kaplan-meier")

  KhatX <- pmax(km_eval_fast(fitK, X), .EPS)
  muM <- mean(Delta * M / KhatX)                       # Bang-Tsiatis

  tt <- fitS$time
  if (length(tt) == 0L) {
    muT <- 0
  } else {
    S_after <- fitS$surv
    S_before <- c(1, S_after[-length(S_after)])
    muT <- sum(S_before * diff(c(0, tt)))              # KM restricted mean
  }

  cj <- censor_km_jumps_fast(X, Delta)

  list(X = X, Delta = Delta, M = M, cens = cens, n = n,
       fitK = fitK, fitS = fitS, KhatX = KhatX,
       muM = muM, muT = muT, cj = cj)
}
