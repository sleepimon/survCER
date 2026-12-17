# survCER 0.1.0

* `icer_ci()` and `acer_ci()` estimate mean-based cost-effectiveness ratios
  and construct normal confidence intervals using influence functions.
* `simulate_icer_data()` generates two-arm cost and survival data.
  `icer_sim_truth()` computes the corresponding population parameters.
* `acer_ci()` and `icer_ci()` now read factor `status` values by their
  `"0"` and `"1"` labels, regardless of the order of the levels.
