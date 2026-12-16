# survCER

**Statistical Inference for Cost-Effectiveness Ratios with Censored Survival Data**

`survCER` estimates cost-effectiveness ratios and their confidence intervals
when medical costs and survival times are right-censored. **Version 0.1.0
supports Mean–Mean only.** [Planned extensions](#planned-extensions) cover
median costs, median survival times and combinations of means and medians.

| Question | Ratio | Function |
| --- | --- | --- |
| What is the average cost per unit of restricted mean survival in one arm? | Average cost-effectiveness ratio (ACER) | `acer_ci()` |
| What is the additional cost per unit of restricted mean survival gained between two arms? | Incremental cost-effectiveness ratio (ICER) | `icer_ci()` |

**Authors**

Wenpu Ma (Georgia State University)

Gengsheng Qin (Georgia State University) · [gqin@gsu.edu](mailto:gqin@gsu.edu)
[![ORCID 0000-0002-8058-3124](https://img.shields.io/badge/ORCID-0000--0002--8058--3124-A6CE39?logo=orcid)](https://orcid.org/0000-0002-8058-3124)

Chi-Kuang Yeh (Georgia State University)
[![ORCID 0000-0001-7057-2096](https://img.shields.io/badge/ORCID-0000--0001--7057--2096-A6CE39?logo=orcid)](https://orcid.org/0000-0001-7057-2096)

**Package maintainer** — Chi-Kuang Yeh ([cyeh@gsu.edu](mailto:cyeh@gsu.edu))

## Installation

### Install from GitHub

```r
install.packages("remotes")
remotes::install_github("sleepimon/survCER", build_vignettes = TRUE)
library(survCER)
```

### Install version 0.1.0 from the source archive

Download [`survCER_0.1.0.tar.gz`](https://raw.githubusercontent.com/sleepimon/survCER/main/downloads/survCER_0.1.0.tar.gz).
Run the following commands in R from the folder containing the archive.

```r
install.packages("survival")
install.packages("survCER_0.1.0.tar.gz", repos = NULL, type = "source")
library(survCER)
```

### Reproducing earlier analyses

The [`wenpu` branch](https://github.com/sleepimon/survCER/tree/wenpu)
preserves the source before the rename, including Wenpu Ma’s original
[`icerci` 0.1.0 archive](https://raw.githubusercontent.com/sleepimon/survCER/wenpu/downloads/icerci_0.1.0.tar.gz).
To switch from `icerci` to `survCER`, start a fresh R session and use
`library(survCER)`. The function names and arguments are unchanged.

## Examples with simulated data

Both examples use the same 30-year horizon.

```r
library(survCER)
set.seed(2026)
d <- simulate_icer_data(n0 = 300, n1 = 300, R0 = 3000, censoring = 0.30, L = 30)
```

### ACER for one treatment arm

For a single group, supply follow-up time, censoring status and cumulative
cost. Here we select the treated group from the simulated data.

```r
treated <- subset(d, arm == 1)
avg <- acer_ci(treated, time = "time", status = "status", cost = "cost",
               tau = 30)
coef(avg)
confint(avg)
```

### ICER for two treatment arms

Use both arms to estimate the incremental ratio. The summary also reports
the ACER for each arm.

```r
fit <- icer_ci(d, time = "time", status = "status", cost = "cost",
               arm = "arm", tau = 30)
summary(fit)
confint(fit)
```

## Using your own data

```r
library(survCER)

# one row per subject: follow-up time, death indicator, cost over [0, min(time, tau)], arm
fit <- icer_ci(mydata, time = "fu_years", status = "death",
               cost = "cost_tau", arm = "treatment", tau = 4)
fit
summary(fit)                 # ICER + both ACERs, increments, per-arm diagnostics
confint(fit, level = 0.90)   # any level, no refit
```

See `vignette("survCER")` for data preparation (choosing τ, truncating costs).

## How Mean–Mean works

For each arm $k$, the package estimates two means over the same time
horizon $\tau$.

- **Mean cost** $\widehat{\mu}_{M,k}$ is the estimated mean cumulative
  medical cost through death or $\tau$, whichever comes first. The
  Bang–Tsiatis (2000) estimator weights complete cost observations by the
  inverse probability of remaining uncensored.
- **Restricted mean survival time (RMST)** $\widehat{\mu}_{T,k}$ is the
  area under the estimated Kaplan–Meier survival curve up to $\tau$.

`acer_ci()` divides the two estimates within one arm. `icer_ci()` first
subtracts the control estimate (arm 0) from the treatment estimate (arm 1)
for each outcome, then divides the two differences.

$$
\widehat{\mathrm{ACER}}_k =
\frac{\widehat{\mu}_{M,k}}{\widehat{\mu}_{T,k}},
\qquad
\widehat{\mathrm{ICER}} =
\frac{\widehat{\mu}_{M,1} - \widehat{\mu}_{M,0}}
     {\widehat{\mu}_{T,1} - \widehat{\mu}_{T,0}}.
$$

Both functions use the joint influence functions of the cost and survival
estimators to account for their dependence within patients. The normal
confidence intervals include a finite-sample correction to the denominator.
This correction affects the interval only. The point estimates use the
ratios above.

## Planned extensions

**Cost comes first and survival second** in every combination. For example,
Median–Mean pairs median cumulative cost with restricted mean survival time.
Together, the four combinations define four types of ACER and four types
of ICER. An ACER describes one arm and an ICER compares two arms.

Let $\mu$ denote a mean and $m$ a median. Subscripts $M$ and $T$ refer to
cost and survival time, respectively. For any arm-specific summary $x_k$,
write $\Delta x = x_1 - x_0$.

| Cost–Survival | ACER in arm $k$ | ICER across arms | Status |
| --- | --- | --- | --- |
| Mean–Mean | $\mu_{M,k}/\mu_{T,k}$ | $\Delta\mu_M/\Delta\mu_T$ | Available in 0.1.0 |
| Median–Median | $m_{M,k}/m_{T,k}$ | $\Delta m_M/\Delta m_T$ | Planned |
| Median–Mean | $m_{M,k}/\mu_{T,k}$ | $\Delta m_M/\Delta\mu_T$ | Planned |
| Mean–Median | $\mu_{M,k}/m_{T,k}$ | $\Delta\mu_M/\Delta m_T$ | Planned |

The median extensions will require estimators and confidence intervals
that account for censoring, including influence functions for the median
estimators. If follow-up ends before the survival curve reaches 50%,
the median survival time may remain unknown. If both arms have the same
median survival time, the ICER using that difference is undefined because
its denominator is zero.

### Proposed R interface

**The following calls illustrate the proposal. Version 0.1.0 does not
accept `cost_stat` or `surv_stat`.** Both arguments would default to
`"mean"` to preserve existing calls. Each could independently take
`"mean"` or `"median"`.

```r
# Proposed Median–Mean ICER using the two arms from the example above
icer_ci(d, time = "time", status = "status", cost = "cost",
        arm = "arm", tau = 30,
        cost_stat = "median", surv_stat = "mean")

# Proposed Mean–Median ACER using the treated arm
acer_ci(treated, time = "time", status = "status", cost = "cost",
        tau = 30, cost_stat = "mean", surv_stat = "median")
```

## Validation

The test suite (`tests/testthat`) checks that the vectorized influence
functions match a term-by-term loop implementation of the formulas, that the
package reproduces the paper's simulation script exactly on identical random
draws, and that the Bang–Tsiatis mean cost agrees with the independent
implementation in [ccostr](https://github.com/CLINDA-AAU/ccostr) (an R port
of the Stata `hcost` command) on its example data.

## Related software

- `hcost` (Stata; Chen, Rolfes & Zhao, 2015, *Stata Journal*): mean costs with
  censored data (Lin, Bang–Tsiatis, Zhao–Tian) and ICER with Fieller CI.
- [ccostr](https://github.com/CLINDA-AAU/ccostr) (R): port of `hcost` mean-cost estimators.
- [NetBenReg](https://github.com/shuaichencode/NetBenReg) (R; Chen, Bang & Hoch, 2024):
  net-benefit regression for censored, possibly observational, CEA data.

`survCER` is complementary: it targets inference on the cost-effectiveness
*ratios* themselves.

## Citation

```r
citation("survCER")
```

## License and test data

Copyright © 2026 Wenpu Ma, Gengsheng Qin and Chi-Kuang Yeh.
The `survCER` code is licensed under the [GNU General Public License,
version 3 only (GPL-3)](LICENSE).

The simulated `hcost` data used for validation come from Shuai Chen,
Jennifer Rolfes and Hongwei Zhao (2015), *The Stata Journal*, via
`ccostr`. See the [third-party notices](inst/COPYRIGHTS) for details.

## Source layout

- `R/`: package functions.
- `man/` and `vignettes/`: function documentation and tutorial.
- `tests/testthat/`: the author's validation tests and reference fixtures.
- `paper-simulation/section31_factorial.R`: Section 3.1 simulation using the package.
- `downloads/survCER_0.1.0.tar.gz`: installable source package.
- `downloads/icerci_0.1.0.tar.gz`: original build supplied by Wenpu Ma, preserved for reproducibility.

For local development checks:

```r
install.packages(c("testthat", "knitr", "rmarkdown", "rcmdcheck"))
testthat::test_local(".")
rcmdcheck::rcmdcheck(".", args = "--no-manual")
```
