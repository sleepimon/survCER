# External validation: the Bang-Tsiatis mean cost must match the independent
# implementation in ccostr (an R port of the Stata hcost package of
# Chen, Rolfes & Zhao 2015) on its `hcost` example data, horizon 4 years.
# Fixture built by data-raw/make_ccostr_fixture.R.

test_that("BT mean cost agrees with ccostr / Stata hcost", {
  fx <- readRDS(test_path("fixtures", "ccostr_hcost.rds"))
  s <- fx$data; L <- fx$L
  # ccostr pro-rates total cost linearly to L for subjects followed beyond L
  s$cost_L <- ifelse(s$surv > L, s$cost * L / s$surv, s$cost)

  fit <- icer_ci(s, time = "surv", status = "delta", cost = "cost_L",
                 arm = "trt", tau = L, quiet = TRUE)
  expect_equal(fit$acer$control$muM, unname(fx$BT["trt0"]), tolerance = 1e-10)
  expect_equal(fit$acer$treated$muM, unname(fx$BT["trt1"]), tolerance = 1e-10)
})
