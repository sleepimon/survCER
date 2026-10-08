# Influence functions for the KM restricted mean (Stute) and the
# Bang-Tsiatis mean cost, in prefix/suffix-sum form. Internal.
# Formulas are identical to the Section 3.1 simulation script; see the
# derivation comments there.

compute_gT_fast <- function(arm) {
  X <- arm$X; Delta <- arm$Delta; cens <- arm$cens; n <- arm$n
  fitS <- arm$fitS; KhatX <- arm$KhatX; muT_hat <- arm$muT; cj <- arm$cj

  F_times <- fitS$time
  F_mass <- -diff(c(1, fitS$surv))
  m <- length(F_times)

  sortedX <- sort(X)
  Hbar_vec <- function(t) (n - findInterval(t, sortedX)) / n  # mean(X > t)

  # gamma1(X_i) = [1/Hbar(X_i)] * sum_{w >= X_i} w dF(w)
  if (m == 0L) {
    gamma1 <- numeric(n)
  } else {
    Hb_X <- Hbar_vec(X)
    wF <- F_times * F_mass
    suffix_wF <- c(rev(cumsum(rev(wF))), 0)
    j_start <- findInterval(X, F_times, left.open = TRUE) + 1L
    tail_sum <- suffix_wF[j_start]
    gamma1 <- tail_sum / pmax(Hb_X, .EPS)
    gamma1[Hb_X <= .EPS] <- 0
  }

  # gamma2(X_i) = sum_j w_j dF(w_j) * sum_{u < min(X_i, w_j)} weight(u)
  if (cj$m == 0L || m == 0L) {
    gamma2 <- numeric(n)
  } else {
    Hbar_u <- Hbar_vec(cj$u)
    Khat_u <- pmax(cj$K_after, .EPS)
    w_weight <- ifelse(Hbar_u > .EPS, cj$dKbar / (Hbar_u * Khat_u), 0)

    csum_w <- c(0, cumsum(w_weight))
    S_fun <- function(t) {
      idx <- findInterval(t, cj$u, left.open = TRUE)
      csum_w[idx + 1]
    }

    S_w <- S_fun(F_times)
    a_j <- F_times * F_mass * S_w
    b_j <- F_times * F_mass
    prefixA <- c(0, cumsum(a_j))
    cumB <- c(0, cumsum(b_j))
    totalB <- cumB[m + 1L]

    j_le <- findInterval(X, F_times)
    term1 <- prefixA[j_le + 1L]
    sum_b_le <- cumB[j_le + 1L]
    term2 <- S_fun(X) * (totalB - sum_b_le)

    gamma2 <- term1 + term2
  }

  gT <- Delta * X / KhatX - muT_hat + gamma1 * cens - gamma2
  mu_k0 <- mean(gamma1 * cens - gamma2)
  list(gT = gT, mu_k0 = mu_k0)
}

# g^M_i = (M_i - mu^M) - int (M_i - D(u))/K(u) dMc_i(u)
compute_gM_fast <- function(arm, muM_hat) {
  X <- arm$X; Delta <- arm$Delta; M <- arm$M; cens <- arm$cens
  n <- arm$n; KhatX <- arm$KhatX; cj <- arm$cj; fitS <- arm$fitS

  if (cj$m == 0L) {
    return(M - muM_hat)
  }

  mcj <- cj$m
  Khat_u <- pmax(cj$K_after, .EPS)
  Shat_u <- pmax(km_eval_fast(fitS, cj$u), .EPS)

  event_idx <- which(Delta == 1L)
  if (length(event_idx) == 0L) {
    Dhat <- rep(0, mcj)
  } else {
    Xe <- X[event_idx]
    valE <- M[event_idx] / KhatX[event_idx]
    ord <- order(Xe)
    Xe_sorted <- Xe[ord]
    valE_sorted <- valE[ord]
    suffix_val <- c(rev(cumsum(rev(valE_sorted))), 0)

    idx <- findInterval(cj$u, Xe_sorted, left.open = TRUE) + 1L
    G_u <- suffix_val[idx]
    Dhat <- G_u / (n * Shat_u)
  }

  dLam <- cj$dLam
  c1 <- dLam / Khat_u
  c2 <- Dhat * dLam / Khat_u
  cumC1 <- c(0, cumsum(c1))
  cumC2 <- c(0, cumsum(c2))

  j_le <- findInterval(X, cj$u)
  P1 <- cumC1[j_le + 1L]
  P2 <- cumC2[j_le + 1L]

  dNc_term <- numeric(n)
  is_cens <- cens == 1L
  if (any(is_cens)) {
    match_idx <- match(X[is_cens], cj$u)
    dNc_term[is_cens] <- (M[is_cens] - Dhat[match_idx]) / Khat_u[match_idx]
  }

  integral <- dNc_term - M * P1 + P2
  (M - muM_hat) - integral
}
