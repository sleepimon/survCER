###############################################################################
# Section 3.1 factorial simulation (350 settings) -- uses the survCER package.
#
# Same design, seeds (MASTER_SEED + cell), DGP and RNG call order as
# final_section31_factorial_IF_rate_shift.R, so every replicate is identical
# to that script; the package's test suite checks this equivalence.
# This folder is excluded from the package build (.Rbuildignore).
###############################################################################

suppressPackageStartupMessages({
  library(survCER)
  library(dplyr)
  library(ggplot2)
})

LEVEL <- 0.95
NSIM <- 1000                 # Use 5 or 10 first, then change to 1000.
MASTER_SEED <- 20260910
OUTPUT_DIR <- "section31_factorial_survCER_output"
N_CORES <- max(1L, parallel::detectCores() - 1L)
CACHE_VERSION <- 5L          # package-based run; never reuse script cells

dir.create(file.path(OUTPUT_DIR, "cells"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "figures"), showWarnings = FALSE)

L <- 30
lambda0 <- 0.10
allocations <- c("1:1", "1:2", "2:1", "1:4", "4:1", "1:9", "9:1")
censoring_levels <- c(0, 0.05, 0.10, 0.30, 0.50)

regular_design <- expand.grid(q = censoring_levels, N = c(300, 600, 1200),
                              allocation = allocations, R0 = c(1500, 3000, 6000),
                              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE) %>%
  mutate(family = "Regular", lambda1 = 0.05)
weak_design <- expand.grid(q = censoring_levels, N = 600, allocation = allocations,
                           R0 = 6000, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE) %>%
  mutate(family = "Weak", lambda1 = 0.095)

design <- bind_rows(regular_design, weak_design) %>%
  mutate(
    allocation_share_0 = vapply(strsplit(allocation, ":", fixed = TRUE),
                                function(x) as.numeric(x[1]) / sum(as.numeric(x)), numeric(1)),
    n0 = as.integer(N * allocation_share_0),
    n1 = N - n0,
    cell = row_number()
  )
truth <- t(mapply(function(r, l1) icer_sim_truth(r, lambda0, l1, L), design$R0, design$lambda1))
design <- bind_cols(design, as.data.frame(truth[, c("dT", "ACER0", "ACER1")])) %>%
  rename(dT_true = dT, ACER0_true = ACER0, ACER1_true = ACER1)
stopifnot(nrow(design) == 350L,
          max(abs(truth[, "R0"] - design$R0)) < 1e-6)
write.csv(design, file.path(OUTPUT_DIR, "simulation_design.csv"), row.names = FALSE)

run_one_setting <- function(setting, nsim, seed) {
  set.seed(seed)
  records <- vector("list", nsim)
  for (replicate in seq_len(nsim)) {
    d <- simulate_icer_data(setting$n0, setting$n1, R0 = setting$R0,
                            censoring = setting$q, lambda0 = lambda0,
                            lambda1 = setting$lambda1, L = L)
    fit <- tryCatch(icer_ci(d, "time", "status", "cost", "arm", tau = L,
                            level = LEVEL, quiet = TRUE),
                    error = function(e) NULL)
    if (is.null(fit)) next
    ci <- confint(fit)
    in_ci <- function(p, truth) ci[p, 1] <= truth && truth <= ci[p, 2]
    records[[replicate]] <- data.frame(
      cell = setting$cell, family = setting$family, q = setting$q, N = setting$N,
      allocation = setting$allocation, n0 = setting$n0, n1 = setting$n1,
      R0_true = setting$R0, dT_true = setting$dT_true, replicate = replicate,
      R0_hat = fit$icer$estimate, ci_lo = ci["ICER", 1], ci_hi = ci["ICER", 2],
      width = diff(ci["ICER", ]), covered = in_ci("ICER", setting$R0),
      ACER0_true = setting$ACER0_true, ACER0_hat = fit$acer$control$estimate,
      ACER0_ci_lo = ci["ACER_control", 1], ACER0_ci_hi = ci["ACER_control", 2],
      ACER0_width = diff(ci["ACER_control", ]),
      ACER0_covered = in_ci("ACER_control", setting$ACER0_true),
      ACER1_true = setting$ACER1_true, ACER1_hat = fit$acer$treated$estimate,
      ACER1_ci_lo = ci["ACER_treated", 1], ACER1_ci_hi = ci["ACER_treated", 2],
      ACER1_width = diff(ci["ACER_treated", ]),
      ACER1_covered = in_ci("ACER_treated", setting$ACER1_true),
      censoring_0 = mean(d$status[d$arm == 0] == 0),
      censoring_1 = mean(d$status[d$arm == 1] == 0),
      dmuT_hat = fit$icer$dmuT, denom_bc = fit$icer$denom_bc,
      se_ratio = fit$icer$se_num / abs(fit$icer$dmuT)
    )
  }
  bind_rows(records)
}

run_cell <- function(i) {
  setting <- design[i, ]
  cell_file <- file.path(OUTPUT_DIR, "cells", sprintf("cell_%03d.rds", setting$cell))
  if (file.exists(cell_file)) {
    old <- readRDS(cell_file)
    if (identical(attr(old, "nsim"), NSIM) &&
        identical(attr(old, "cache_version"), CACHE_VERSION)) return(old)
  }
  res <- run_one_setting(setting, NSIM, MASTER_SEED + setting$cell)
  attr(res, "nsim") <- NSIM
  attr(res, "cache_version") <- CACHE_VERSION
  saveRDS(res, cell_file)
  message(sprintf("Completed cell %03d of %03d", i, nrow(design)))
  res
}

if (.Platform$OS.type == "windows") {
  if (requireNamespace("future.apply", quietly = TRUE) && N_CORES > 1L) {
    future::plan(future::multisession, workers = N_CORES)
    all_results <- future.apply::future_lapply(seq_len(nrow(design)), run_cell,
                                               future.seed = TRUE)
    future::plan(future::sequential)
  } else {
    all_results <- lapply(seq_len(nrow(design)), run_cell)
  }
} else {
  all_results <- parallel::mclapply(seq_len(nrow(design)), run_cell,
                                    mc.cores = N_CORES, mc.preschedule = TRUE)
}
stopifnot(!any(vapply(all_results, inherits, logical(1), "try-error")))
replicate_results <- bind_rows(all_results)
write.csv(replicate_results, file.path(OUTPUT_DIR, "replicate_results.csv"), row.names = FALSE)

###############################################################################
# 8. Summary tables -- unchanged
###############################################################################

summary_results <- replicate_results %>%
  group_by(family, q, N, allocation, n0, n1, R0_true, dT_true) %>%
  summarise(
    valid_replicates = n(),
    censoring_0 = mean(censoring_0),
    censoring_1 = mean(censoring_1),
    mean_R0_hat = mean(R0_hat),
    median_R0_hat = median(R0_hat),
    bias = mean(R0_hat) - first(R0_true),
    relative_bias = 100 * (mean(R0_hat) - first(R0_true)) / first(R0_true),
    empirical_SD = sd(R0_hat),
    coverage = mean(covered),
    MCSE = sqrt(coverage * (1 - coverage) / valid_replicates),
    mean_width = mean(width),
    median_width = median(width),
    mean_estimated_SE = mean(se_ratio),
    negative_dmuT = mean(dmuT_hat <= 0),
    ACER0_coverage = mean(ACER0_covered),
    ACER0_bias = mean(ACER0_hat) - first(ACER0_true),
    ACER0_empirical_SD = sd(ACER0_hat),
    ACER0_mean_width = mean(ACER0_width),
    ACER1_coverage = mean(ACER1_covered),
    ACER1_bias = mean(ACER1_hat) - first(ACER1_true),
    ACER1_empirical_SD = sd(ACER1_hat),
    ACER1_mean_width = mean(ACER1_width),
    .groups = "drop"
  )

write.csv(summary_results, file.path(OUTPUT_DIR, "summary_results.csv"), row.names = FALSE)

###############################################################################
# 9. Figures -- unchanged
###############################################################################

regular_summary <- summary_results %>% filter(family == "Regular") %>%
  mutate(
    allocation = factor(allocation, levels = allocations),
    censoring = factor(100 * q, levels = 100 * censoring_levels,
                       labels = paste0(100 * censoring_levels, "%"))
  )

for (r in c(1500, 3000, 6000)) {
  p <- ggplot(filter(regular_summary, R0_true == r),
              aes(x = N, y = 100 * coverage, colour = censoring,
                  shape = censoring, group = censoring)) +
    geom_hline(yintercept = 95, linetype = 2, colour = "grey35") +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    facet_wrap(~ allocation, ncol = 4) +
    scale_x_continuous(breaks = c(300, 600, 1200)) +
    labs(
      title = paste0("Analytic IF normal-CI coverage: R0 = ", format(r, big.mark = ",")),
      subtitle = "Dashed line: nominal 95% coverage",
      x = "Total sample size N", y = "Coverage (%)",
      colour = "Target censoring", shape = "Target censoring"
    ) +
    theme_bw(base_size = 11)

  ggsave(
    file.path(OUTPUT_DIR, "figures", paste0("coverage_R0_", r, ".png")),
    p, width = 10, height = 6, dpi = 200
  )
}

for (arm in c("0", "1")) {
  acer_plot_data <- regular_summary %>%
    filter(if (arm == "0") R0_true == 1500 else R0_true == 3000) %>%
    mutate(acer_coverage = if (arm == "0") ACER0_coverage else ACER1_coverage)

  p_acer <- ggplot(acer_plot_data,
                   aes(x = N, y = 100 * acer_coverage, colour = censoring,
                       shape = censoring, group = censoring)) +
    geom_hline(yintercept = 95, linetype = 2, colour = "grey35") +
    geom_line(linewidth = 0.6) + geom_point(size = 2) +
    facet_wrap(~ allocation, ncol = 4) +
    scale_x_continuous(breaks = c(300, 600, 1200)) +
    labs(title = paste0("Analytic IF normal-CI coverage: ACER", arm),
         subtitle = "Dashed line: nominal 95% coverage",
         x = "Total sample size N", y = "Coverage (%)",
         colour = "Target censoring", shape = "Target censoring") +
    theme_bw(base_size = 11)
  ggsave(file.path(OUTPUT_DIR, "figures", paste0("coverage_ACER", arm, ".png")),
         p_acer, width = 10, height = 6, dpi = 200)
}

weak_plot_data <- bind_rows(
  regular_summary %>% filter(N == 600, R0_true == 6000) %>%
    transmute(allocation, q, coverage, method = "Regular survival contrast"),
  summary_results %>% filter(family == "Weak") %>%
    transmute(allocation = factor(allocation, levels = allocations), q, coverage,
              method = "Weak survival contrast")
) %>% mutate(method = factor(method, levels = c("Regular survival contrast", "Weak survival contrast")))

p_weak <- ggplot(weak_plot_data,
                 aes(x = 100 * q, y = 100 * coverage, colour = method,
                     shape = method, group = method)) +
  geom_hline(yintercept = 95, linetype = 2, colour = "grey35") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  facet_wrap(~ allocation, ncol = 4) +
  scale_x_continuous(breaks = 100 * censoring_levels) +
  labs(
    title = "Regular versus weak incremental survival contrast: R0 = 6,000, N = 600",
    x = "Target censoring (%)", y = "Coverage (%)", colour = NULL, shape = NULL
  ) +
  theme_bw(base_size = 11)

ggsave(
  file.path(OUTPUT_DIR, "figures", "weak_vs_regular.png"),
  p_weak, width = 10, height = 6, dpi = 200
)

cat("\nFinished. Files written to:", normalizePath(OUTPUT_DIR), "\n")
cat("Settings:", nrow(design), "; requested replications per setting:", NSIM, "\n")
cat("Cores used:", N_CORES, "\n")
