survCER: Statistical inference for cost-effectiveness ratios with censored survival data
================
Wenpu Ma (Georgia State University)\
Gengsheng Qin (Georgia State University)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0002--8058--3124-A6CE39?logo=orcid)](https://orcid.org/0000-0002-8058-3124)\
Chi-Kuang Yeh (Georgia State University)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--7057--2096-A6CE39?logo=orcid)](https://orcid.org/0000-0001-7057-2096)

*December 16, 2026*

<!-- badges: start -->

[![R-CMD-check](https://github.com/sleepimon/survCER/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/sleepimon/survCER/actions/workflows/R-CMD-check.yaml)
[![GitHub code size](https://img.shields.io/github/languages/code-size/sleepimon/survCER.svg)](https://github.com/sleepimon/survCER)
[![License](https://img.shields.io/badge/license-GPL--3-blue.svg)](LICENSE)

<!-- badges: end -->

## Description

This is an R package to estimate the average cost-effectiveness ratio
(ACER) and the incremental cost-effectiveness ratio (ICER), and to
construct their confidence intervals when both medical cost and survival
time are subject to right censoring.

## Installation

You may install the development version of `survCER` from GitHub by typing

``` r
devtools::install_github("sleepimon/survCER") # or pak::pkg_install("sleepimon/survCER")
library(survCER)
```

Alternatively, you may download
[`survCER_0.1.0.tar.gz`](https://raw.githubusercontent.com/sleepimon/survCER/main/downloads/survCER_0.1.0.tar.gz)
and type the following in R from the directory where you saved the file.

``` r
install.packages("survCER_0.1.0.tar.gz", repos = NULL, type = "source")
library(survCER)
```

The original version of the package,
[`icerci`](https://raw.githubusercontent.com/sleepimon/survCER/wenpu/downloads/icerci_0.1.0.tar.gz),
is available on the
[`wenpu` branch](https://github.com/sleepimon/survCER/tree/wenpu).
If you have used `icerci` before, you may use the same functions after
loading `survCER` in a new R session.

## Details

Consider two treatments, say, the standard treatment ($k=0$) and a new
treatment ($k=1$). Let $T_k$ be the survival time in years of a patient receiving
treatment $k$ and let $M_k$ be the total medical cost incurred up to
$\min(T_k,\tau)$, where $\tau$ is a prespecified time point. Denote the
mean medical cost and the restricted mean survival time (RMST) by

$$
\mu_{M,k}=E(M_k), \qquad
\mu_{T,k}=E\left\lbrace\min(T_k,\tau)\right\rbrace=\int_0^\tau S_k(t)\thinspace dt,
$$

respectively, where $S_k(t)$ is the survival function for treatment $k$.

Suppose we are interested in the average cost per year of survival for
patients receiving treatment $k$. The ACER is defined as

$$
\mathrm{ACER}_k=\frac{\mu_{M,k}}{\mu_{T,k}},\quad k=0,1.
$$

Now, if we replace the standard treatment by the new treatment, how much
more do we have to spend for each additional year of survival? In this
case, we are interested in the ICER, which is defined as

$$
\mathrm{ICER}=\frac{\mu_{M,1}-\mu_{M,0}}{\mu_{T,1}-\mu_{T,0}}.
$$

In the presence of censoring, we use the inverse probability weighted
estimator of Bang and Tsiatis (2000) to estimate $\mu_{M,k}$ and the
area under the Kaplan–Meier curve up to $\tau$ to estimate $\mu_{T,k}$.
Since the medical cost and the survival time are observed on the same
patient, the two estimators may be correlated. We use their influence
functions to account for this correlation in constructing the normal
approximation confidence intervals. For the Kaplan–Meier integral, we
use the representation given by Stute (1995). We apply the finite-sample
correction to the denominator only when computing the confidence limits.

One might think that we could obtain the ICER by computing the ACER
for each treatment and then taking the difference. Is this the case?
Let us look at an example below.

## Examples

#### Estimation of the ACER for a single treatment

We first generate a data set with 300 patients in each of the two
treatment groups. The censoring proportion is set to be 30%, the true
ICER is 3000 and the time horizon is 30 years.

``` r
set.seed(2026)
my_data <- simulate_icer_data(n0 = 300, n1 = 300, R0 = 3000,
                              censoring = 0.30, L = 30)
round(attr(my_data, "truth")[c("R0", "ACER0", "ACER1")], 3)
#       R0    ACER0    ACER1
# 3000.000 1480.181 2070.532
```

Suppose we only have the data for patients receiving the new treatment.
We may estimate the ACER and obtain its 95% confidence interval by using
the function `acer_ci()`.

``` r
my_acer <- acer_ci(my_data[my_data$arm == 1, ], time = "time",
                   status = "status", cost = "cost", tau = 30)
round(coef(my_acer), 3)
#     ACER
# 1998.246
round(confint(my_acer), 3)
#         2.5 %   97.5 %
# ACER 1934.119 2062.373
```

#### Estimation of the ICER for two treatments

Now we use the observations from both groups. Let us first look at the
estimated mean medical cost and RMST for each treatment.

``` r
my_icer <- icer_ci(my_data, time = "time", status = "status",
                   cost = "cost", arm = "arm", tau = 30)
round(my_icer$arms[, c("mean_cost", "rmst")], 3)
#         mean_cost   rmst
# control  14372.88  9.776
# treated  32802.37 16.416
```

The estimated mean medical cost increases by 18429.49 and the estimated
RMST increases by 6.64 years. Hence, the estimated cost per additional
year of survival is $18429.49/6.64 \approx 2776$ using the rounded values.
We may obtain all three estimates and their corresponding 95% confidence
intervals by typing

``` r
round(summary(my_icer)$ratios, 3)
#              estimate    lower    upper
# ICER         2775.601 2390.705 3160.497
# ACER_control 1470.257 1404.885 1535.629
# ACER_treated 1998.246 1934.119 2062.373
```

In particular, the difference between the two estimated ACERs is
$1998.246-1470.257=527.989$, whereas the estimated ICER is $2775.601$.
Note also that the estimated ACER for the new treatment is **exactly the
same** as the one obtained in the previous example.

If we are only interested in the 90% confidence interval for the ICER,
we may change the argument `level` in `confint()`.

``` r
round(confint(my_icer, parm = "ICER", level = 0.90), 3)
#           5 %     95 %
# ICER 2452.586 3098.616
```

#### What happens if the two treatments have similar survival times?

In the last example, the survival times were generated from exponential
distributions with rates 0.10 and 0.05, respectively.
Let us change the latter to 0.098 and keep the true ICER at 3000.
How much difference does it make to the confidence interval?

``` r
set.seed(2026)
my_data2 <- simulate_icer_data(n0 = 300, n1 = 300, R0 = 3000,
                               censoring = 0.30, L = 30, lambda1 = 0.098)
my_icer2 <- icer_ci(my_data2, time = "time", status = "status",
                    cost = "cost", arm = "arm", tau = 30)
round(summary(my_icer2)$increments[, c("estimate", "se")], 3)
#                       estimate       se
# Incremental mean cost -271.645 1011.839
# Incremental RMST         0.486    0.833
round(confint(my_icer2, parm = "ICER"), 3)
#          2.5 %   97.5 %
# ICER -6331.931 5214.842
```

The estimated difference in RMST is now only 0.486 years with a standard
error of 0.833 years. Although we set the true ICER to be the same in
both examples, the resulting confidence interval is much wider in the
second example. The function `icer_ci()` gives a warning in this case
since the denominator is not significantly different from zero. The
normal approximation for the ratio may be unreliable.

#### Using your own data

For instance, suppose the follow-up time is recorded in years and we
would like to estimate the ICER over a period of four years. For each
patient, `cost_tau` should include the cost incurred up to the end of
the observed follow-up or the fourth year, whichever comes first.

``` r
fit <- icer_ci(mydata, time = "fu_years", status = "death",
               cost = "cost_tau", arm = "treatment", tau = 4)
summary(fit)
```

Here `death` is 1 if death is observed and 0 if the observation is
censored. For details on the preparation of the data, please see the
[package vignette](vignettes/survCER.Rmd).

## Other cost-effectiveness ratios

So far, we have used the mean for both medical cost and survival time.
One might ask what happens if we use the median for one or both of
these variables. For instance, we may be interested in the difference
in median medical costs divided by the difference in mean survival times.

Let $\mu$ and $m$ denote the mean and median, respectively, and let
$\Delta x=x_1-x_0$. In the following table, **the first term refers to
medical cost and the second to survival time**.

| Cost–Survival | ACER for treatment $k$ | ICER |
| --- | --- | --- |
| Mean–Mean | $\mu_{M,k}/\mu_{T,k}$ | $\Delta\mu_M/\Delta\mu_T$ |
| Median–Median | $m_{M,k}/m_{T,k}$ | $\Delta m_M/\Delta m_T$ |
| Median–Mean | $m_{M,k}/\mu_{T,k}$ | $\Delta m_M/\Delta\mu_T$ |
| Mean–Median | $\mu_{M,k}/m_{T,k}$ | $\Delta\mu_M/\Delta m_T$ |

Only the **Mean–Mean** case is available in version 0.1.0. In extending
the methods to the other three cases, we need to account for censoring
when estimating the medians and their influence functions. In particular,
the median survival time may not be estimable during follow-up. If the
two median survival times are equal, the ICER based on their difference
is undefined.

## Numerical studies

You may download the [R code](paper-simulation/section31_factorial.R) to
study the coverage probabilities of the confidence intervals for the
ACER and ICER under 350 settings.

In the [tests](tests/testthat), we compare the influence functions computed
using the vectorized code with those obtained by evaluating the sums
term by term. For fixed random seeds, we also compare the estimates and
confidence intervals with the [reference values](tests/testthat/fixtures/original_script_results.rds).

For related work on censored medical costs, see the Stata command
`hcost` of Chen, Rolfes and Zhao (2015) and its R implementation
[`ccostr`](https://github.com/CLINDA-AAU/ccostr). For net benefit
regression, see [`NetBenReg`](https://github.com/shuaichencode/NetBenReg).

## TODO

- [x] Compute the mean-based ACER and ICER and their confidence intervals.
- [x] Compare the estimated mean medical costs with those obtained using
  [`ccostr`](https://github.com/CLINDA-AAU/ccostr) on the simulated
  `hcost` data of Chen, Rolfes and Zhao (2015).
- [ ] Stop estimation when all patients in a treatment group are censored
  before $\tau$, even when `quiet = TRUE`.
- [ ] Report that the target ICER is undefined when the two groups have
  the same restricted mean survival time in `icer_sim_truth()`.
- [ ] Extend the search for the censoring rate in `simulate_icer_data()`
  to accommodate high censoring proportions, e.g., `censoring = 0.99`.
- [ ] Check that the confidence level is strictly between 0 and 1 in
  `confint()` and `summary()`, as in `acer_ci()` and `icer_ci()`.
- [ ] Extend `acer_ci()` and `icer_ci()` to the Median–Median,
  Median–Mean and Mean–Median cases.
- [ ] Add two arguments, `cost_stat` and `surv_stat`, to specify the
  measure used for each variable. Both would default to `"mean"`.

For example, the following two calls illustrate the proposed syntax
for a future version.

``` r
# Median–Mean ICER (proposed)
# icer_ci(my_data, "time", "status", "cost", "arm", tau = 30,
#         cost_stat = "median", surv_stat = "mean")

# Mean–Median ACER (proposed)
# acer_ci(my_data[my_data$arm == 1, ], "time", "status", "cost", tau = 30,
#         cost_stat = "mean", surv_stat = "median")
```

## Citation

To cite the package, you may type `citation("survCER")` in R.

The package is maintained by Chi-Kuang Yeh ([cyeh@gsu.edu](mailto:cyeh@gsu.edu)).
Copyright © 2026 Wenpu Ma, Gengsheng Qin and Chi-Kuang Yeh.
The package is distributed under [GPL-3](LICENSE). Please see
[the acknowledgements for the test data](inst/COPYRIGHTS).

## Reference

1.  Bang, Heejung and Tsiatis, Anastasios A. (2000). [Estimating medical
    costs with censored data](https://doi.org/10.1093/biomet/87.2.329).
    *Biometrika*, 87, 329–343.
2.  Chen, Shuai, Rolfes, Jennifer and Zhao, Hongwei (2015). [Estimation of
    mean health care costs and incremental cost-effectiveness ratios with
    possibly censored data](https://doi.org/10.1177/1536867X1501500305).
    *The Stata Journal*, 15, 698–711.
3.  Stute, Winfried (1995). [The central limit theorem under random
    censorship](https://doi.org/10.1214/aos/1176324528).
    *The Annals of Statistics*, 23, 422–439.
