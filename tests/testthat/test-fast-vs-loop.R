# The vectorized influence functions must agree with the term-by-term loop
# implementation of the note's formulas (tolerance covers summation-order
# round-off only).

check_case <- function(X, Delta, M, tol = 1e-4) {
  muM <- bt_mean_cost_loop(X, Delta, M)
  muT <- km_mean_surv_loop(X, Delta)
  ref_gT <- km_influence_loop(X, Delta, muT)
  ref_gM <- bt_influence_loop(X, Delta, M, muM)

  arm <- prepare_arm(X, Delta, M)
  fast_gT <- compute_gT_fast(arm)
  fast_gM <- compute_gM_fast(arm, arm$muM)

  expect_lt(relmax(muM, arm$muM), tol)
  expect_lt(relmax(muT, arm$muT), tol)
  expect_lt(relmax(ref_gT$gT, fast_gT$gT), tol)
  expect_lt(relmax(ref_gT$mu_k0, fast_gT$mu_k0), tol)
  expect_lt(relmax(ref_gM, fast_gM), tol)
}

test_that("edge cases: no censoring, heavy censoring, ties, tiny n", {
  set.seed(90210)
  check_case(round(rexp(20, 0.3), 2), rep(1L, 20), round(rgamma(20, 5, 0.01)))
  check_case(round(rexp(30, 0.2), 2), rbinom(30, 1, 0.15), round(rgamma(30, 5, 0.01)))
  Xt <- rep(round(rexp(8, 0.2), 1), 3)
  check_case(Xt, rbinom(length(Xt), 1, 0.5), round(rgamma(length(Xt), 5, 0.01)))
  check_case(c(1, 2, 2, 3.5, 4, 4), c(1, 0, 1, 0, 1, 0), c(100, 250, 300, 150, 500, 90))
})

test_that("random draws of varying size and censoring", {
  for (s in 1:10) {
    set.seed(3000 + s)
    n <- sample(15:250, 1); q <- runif(1, 0, 0.6)
    check_case(round(rexp(n, 0.08), 2), rbinom(n, 1, 1 - q),
               round(exp(rnorm(n, 6, 1)) + 800))
  }
})

test_that("km_eval_fast preserves input order (the summary.survfit pitfall)", {
  set.seed(7)
  X <- rexp(40); D <- rbinom(40, 1, 0.7)
  fit <- survival::survfit(survival::Surv(X, D) ~ 1)
  expect_equal(km_eval_fast(fit, X), km_eval_safe(fit, X))
})
