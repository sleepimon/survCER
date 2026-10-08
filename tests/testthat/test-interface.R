set.seed(11)
d <- simulate_icer_data(120, 140, R0 = 3000, censoring = 0.2)

test_that("data-frame and vector interfaces agree", {
  f1 <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
  f2 <- icer_ci(time = d$time, status = d$status, cost = d$cost, arm = d$arm,
                tau = 30, quiet = TRUE)
  expect_equal(coef(f1), coef(f2))
  expect_equal(confint(f1), confint(f2))
})

test_that("treated level is respected; swapping arms flips nothing in the ratio", {
  d2 <- d
  d2$grp <- factor(ifelse(d$arm == 1, "new", "usual"), levels = c("usual", "new"))
  f1 <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
  f2 <- icer_ci(d2, "time", "status", "cost", "grp", tau = 30, quiet = TRUE)
  expect_equal(unname(coef(f1)), unname(coef(f2)))
  f3 <- icer_ci(d2, "time", "status", "cost", "grp", tau = 30, treated = "usual", quiet = TRUE)
  expect_equal(unname(coef(f3)["ICER"]), unname(coef(f1)["ICER"]))
  expect_equal(unname(coef(f3)["ACER_control"]), unname(coef(f1)["ACER_treated"]))
})

test_that("acer_ci matches the ACER inside icer_ci", {
  f <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
  a <- acer_ci(d[d$arm == 1, ], "time", "status", "cost", tau = 30, quiet = TRUE)
  expect_equal(unname(coef(a)), unname(coef(f)["ACER_treated"]))
  expect_equal(unname(confint(a)), unname(confint(f)["ACER_treated", , drop = FALSE]))
})

test_that("confint level can be changed without refitting", {
  f <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
  w90 <- diff(confint(f, level = 0.90)["ICER", ])
  w95 <- diff(confint(f)["ICER", ])
  expect_lt(w90, w95)
  expect_s3_class(summary(f), "summary.icer_fit")
  expect_output(print(f), "ICER")
  expect_output(print(summary(f)), "Per-arm summary")
  expect_equal(nrow(as.data.frame(f)), 3L)
})

test_that("truncation at tau: shorter horizon uses only [0, tau] information", {
  f <- icer_ci(d, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)
  expect_true(all(f$arms$rmst <= 30))
  # with tau equal to the administrative horizon nothing changes
  dd <- d; dd$time <- pmin(dd$time, 30)
  expect_equal(coef(icer_ci(dd, "time", "status", "cost", "arm", tau = 30, quiet = TRUE)),
               coef(f))
})

test_that("input validation gives clear errors", {
  expect_error(icer_ci(d, "time", "status", "cost", "nope", tau = 30), "not found")
  expect_error(icer_ci(d, "time", "status", "cost", "arm", tau = -1), "tau")
  bad <- d; bad$status[1] <- 2
  expect_error(icer_ci(bad, "time", "status", "cost", "arm", tau = 30), "status")
  bad <- d; bad$cost[3] <- NA
  expect_error(icer_ci(bad, "time", "status", "cost", "arm", tau = 30), "missing")
  three <- d; three$arm[1] <- 2
  expect_error(icer_ci(three, "time", "status", "cost", "arm", tau = 30), "exactly two")
  expect_error(icer_ci(d, "time", "status", "cost", "arm", tau = 30, treated = 5), "treated")
})

test_that("diagnostic warnings fire when appropriate", {
  set.seed(5)
  weak <- simulate_icer_data(60, 60, R0 = 6000, censoring = 0.3, lambda1 = 0.098)
  expect_warning(icer_ci(weak, "time", "status", "cost", "arm", tau = 30),
                 "not significantly")
  short <- d; short$time <- short$time / 3   # nobody reaches tau = 30
  short$status[which.max(short$time)] <- 0L
  expect_warning(icer_ci(short, "time", "status", "cost", "arm", tau = 30),
                 "not identified")
})
