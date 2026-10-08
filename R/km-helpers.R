# Kaplan-Meier helpers. All internal.

# Evaluate a KM step function at arbitrary times, preserving input order.
# (summary.survfit(times = <vector>) sorts its output, which misaligns
# subjects; findInterval() does not.)
km_eval_fast <- function(fit, times) {
  idx <- findInterval(times, fit$time)
  c(1, fit$surv)[idx + 1]
}

# Censoring-KM jump table at the distinct censoring times.
censor_km_jumps_fast <- function(X, Delta) {
  cens <- 1L - Delta
  u_times <- sort(unique(X[cens == 1L]))
  m <- length(u_times)

  if (m == 0L) {
    return(list(u = numeric(0), dNc = numeric(0), Y = numeric(0),
                dLam = numeric(0), K_before = numeric(0),
                K_after = numeric(0), dKbar = numeric(0), m = 0L))
  }

  n <- length(X)
  sortedX <- sort(X)

  dNc <- as.numeric(table(factor(X[cens == 1L], levels = u_times)))
  count_lt <- findInterval(u_times, sortedX, left.open = TRUE)  # #{X_j < u}
  Y <- n - count_lt                                              # #{X_j >= u}
  dLam <- dNc / Y
  K_after <- cumprod(1 - dLam)
  K_before <- c(1, K_after[-m])
  dKbar <- K_before - K_after

  list(u = u_times, dNc = dNc, Y = Y, dLam = dLam,
       K_before = K_before, K_after = K_after, dKbar = dKbar, m = m)
}

# Restrict follow-up to the horizon tau: anyone still under observation at
# tau is treated as fully observed on [0, tau].
truncate_at_tau <- function(time, status, tau) {
  status <- as.integer(status)
  status[time >= tau] <- 1L
  list(time = pmin(time, tau), status = status)
}
