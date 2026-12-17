# The fixture stores the input parameters, random seed and reference
# results for each simulation setting.

test_that("seeded costs, estimates and intervals match the reference values", {
  fx <- readRDS(test_path("fixtures", "original_script_results.rds"))
  for (s in fx) {
    set.seed(s$seed)
    d <- simulate_icer_data(s$n0, s$n1, R0 = s$R0, censoring = s$q,
                            lambda1 = s$lambda1)
    expect_equal(head(d$cost[d$arm == 0]), s$cost0_head, tolerance = 1e-12)
    expect_equal(head(d$cost[d$arm == 1]), s$cost1_head, tolerance = 1e-12)

    fit <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
    ci <- confint(fit)
    expect_equal(fit$icer$estimate, s$R0_hat, tolerance = 1e-10)
    expect_equal(unname(ci["ICER", ]), c(s$ci_lo, s$ci_hi), tolerance = 1e-10)
    expect_equal(fit$icer$se_num, s$se_num, tolerance = 1e-10)
    expect_equal(fit$icer$denom_bc, s$denom_bc, tolerance = 1e-10)
    expect_equal(unname(coef(fit)[c("ACER_control", "ACER_treated")]),
                 c(s$ACER0, s$ACER1), tolerance = 1e-10)
    expect_equal(unname(ci["ACER_control", ]), c(s$ACER0_lo, s$ACER0_hi), tolerance = 1e-10)
    expect_equal(unname(ci["ACER_treated", ]), c(s$ACER1_lo, s$ACER1_hi), tolerance = 1e-10)
  }
})

test_that("population truth reproduces the target ICER", {
  for (r in c(1500, 3000, 6000)) {
    expect_equal(unname(icer_sim_truth(r)["R0"]), r, tolerance = 1e-8)
    expect_equal(unname(icer_sim_truth(r, lambda1 = 0.095)["R0"]), r, tolerance = 1e-8)
  }
})
