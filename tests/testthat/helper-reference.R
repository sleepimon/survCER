# Loop-based reference implementations of the Section 3.1 formulas, written
# term by term from the note (order-corrected KM evaluation). Used only to
# check the vectorized package code. Ported from .validate_fast_implementation().

ref_eps <- 1e-10

km_eval_safe <- function(fit, times) {
  vapply(times, function(t) summary(fit, times = t, extend = TRUE)$surv, numeric(1))
}

censor_km_jumps_loop <- function(X, Delta) {
  cens <- 1L - Delta
  u_times <- sort(unique(X[cens == 1L]))
  if (length(u_times) == 0L) return(NULL)
  out <- data.frame(u = u_times, dNc = 0, Y = 0, dLam = 0, K_before = 0,
                    K_after = 0, dKbar = 0)
  K_before <- 1
  for (j in seq_along(u_times)) {
    u <- u_times[j]
    dNc <- sum(X == u & cens == 1L); Y <- sum(X >= u)
    dLam <- dNc / Y; K_after <- K_before * (1 - dLam)
    out[j, -1] <- c(dNc, Y, dLam, K_before, K_after, K_before - K_after)
    K_before <- K_after
  }
  out
}

bt_mean_cost_loop <- function(X, Delta, M) {
  fitK <- survival::survfit(survival::Surv(X, 1L - Delta) ~ 1)
  mean(Delta * M / pmax(km_eval_safe(fitK, X), ref_eps))
}

km_mean_surv_loop <- function(X, Delta) {
  fitS <- survival::survfit(survival::Surv(X, Delta) ~ 1)
  tt <- fitS$time
  if (length(tt) == 0L) return(0)
  S_before <- c(1, fitS$surv[-length(tt)])
  sum(S_before * diff(c(0, tt)))
}

km_influence_loop <- function(X, Delta, muT_hat) {
  n <- length(X); cens <- 1L - Delta
  fitS <- survival::survfit(survival::Surv(X, Delta) ~ 1)
  F_times <- fitS$time; F_mass <- -diff(c(1, fitS$surv))
  Hbar <- function(t) mean(X > t)
  gamma1 <- numeric(n)
  for (i in seq_len(n)) {
    Hb <- Hbar(X[i])
    if (Hb > ref_eps) {
      idx <- F_times >= X[i]
      gamma1[i] <- sum(F_times[idx] * F_mass[idx]) / Hb
    }
  }
  cj <- censor_km_jumps_loop(X, Delta)
  gamma2 <- numeric(n)
  if (!is.null(cj)) {
    Hb_u <- vapply(cj$u, Hbar, numeric(1))
    wt <- ifelse(Hb_u > ref_eps, cj$dKbar / (Hb_u * pmax(cj$K_after, ref_eps)), 0)
    for (i in seq_len(n)) {
      v <- 0
      for (j in seq_along(F_times)) {
        w <- F_times[j]
        v <- v + w * F_mass[j] * sum(wt[cj$u < min(X[i], w)])
      }
      gamma2[i] <- v
    }
  }
  fitK <- survival::survfit(survival::Surv(X, cens) ~ 1)
  KhatX <- pmax(km_eval_safe(fitK, X), ref_eps)
  list(gT = Delta * X / KhatX - muT_hat + gamma1 * cens - gamma2,
       mu_k0 = mean(gamma1 * cens - gamma2))
}

bt_influence_loop <- function(X, Delta, M, muM_hat) {
  n <- length(X); cens <- 1L - Delta
  fitK <- survival::survfit(survival::Surv(X, cens) ~ 1)
  fitS <- survival::survfit(survival::Surv(X, Delta) ~ 1)
  KhatX <- pmax(km_eval_safe(fitK, X), ref_eps)
  cj <- censor_km_jumps_loop(X, Delta)
  if (is.null(cj)) return(M - muM_hat)
  Dhat <- Khat_u <- numeric(nrow(cj))
  for (j in seq_len(nrow(cj))) {
    u <- cj$u[j]
    Khat_u[j] <- max(km_eval_safe(fitK, u), ref_eps)
    Shat_u <- max(km_eval_safe(fitS, u), ref_eps)
    comp <- which(Delta == 1L & X >= u)
    Dhat[j] <- if (length(comp) == 0L) 0 else sum(M[comp] / KhatX[comp]) / (n * Shat_u)
  }
  gM <- numeric(n)
  for (i in seq_len(n)) {
    integ <- 0
    for (j in seq_len(nrow(cj))) {
      dNc_i <- as.numeric(X[i] == cj$u[j] && cens[i] == 1L)
      Y_i <- as.numeric(X[i] >= cj$u[j])
      integ <- integ + ((M[i] - Dhat[j]) / Khat_u[j]) * (dNc_i - Y_i * cj$dLam[j])
    }
    gM[i] <- (M[i] - muM_hat) - integ
  }
  gM
}

relmax <- function(a, b) max(abs(a - b) / pmax(abs(a), abs(b), 1))
