test_that("ACER uses the observed 0/1 labels regardless of factor level order", {
  fit <- function(status) {
    acer_ci(time = c(1, 2, 3, 5), status = status, cost = c(3, 4, 6, 9), tau = 5)
  }
  s <- c(1L, 0L, 1L, 0L)
  ref <- fit(s)

  # Two deaths and one patient followed through tau give three complete costs.
  expect_equal(ref$arm$complete, 3)
  expect_equal(ref$arm$censored_before_tau, 1)
  expect_equal(ref$arm$mean_cost, (3 + 1.5 * (6 + 9)) / 4)
  expect_equal(ref$arm$rmst, 3.25)
  expect_equal(unname(coef(ref)), 6.375 / 3.25)

  for (x in list(factor(s), factor(s, levels = 1:0), ordered(s, levels = 1:0))) {
    a <- fit(x)
    expect_identical(a$arm, ref$arm)
    expect_identical(coef(a), coef(ref))
    expect_identical(confint(a), confint(ref))
  }
})

test_that("factor status gives the same ICER, ACERs and confidence intervals", {
  d <- data.frame(arm = rep(0:1, each = 4),
                  time = c(1, 2, 3, 5, 2, 3, 4, 5),
                  status = c(1L, 0L, 1L, 0L, 0L, 1L, 1L, 0L),
                  cost = c(3, 4, 6, 9, 4, 7, 10, 13))
  fit <- function(x) icer_ci(x, "time", "status", "cost", "arm", tau = 5, quiet = TRUE)
  ref <- fit(d)
  for (lev in list(0:1, 1:0)) {
    f <- fit(transform(d, status = factor(status, levels = lev)))
    expect_identical(f$arms, ref$arms)
    expect_identical(coef(f), coef(ref))
    expect_identical(confint(f), confint(ref))
  }
})

test_that("invalid or missing status labels are rejected before fitting", {
  fit <- function(status) acer_ci(time = 1:3, status = status, cost = 2:4, tau = 3)
  expect_error(fit(factor(c("0", "1", "2"))), "status")
  expect_error(fit(factor(c("alive", "dead", "alive"))), "status")
  expect_error(fit(factor(c(0, NA, 1))), "missing")
})
