# icerci

Influence-function confidence intervals for the mean-based **incremental
cost-effectiveness ratio (ICER)** and the arm-specific **average
cost-effectiveness ratios (ACERs)** when survival time and medical cost are
right-censored.

- Mean cost: Bang–Tsiatis (2000) inverse-probability-of-censoring weighted estimator
- Effectiveness: Kaplan–Meier restricted mean survival up to a horizon τ
- Variance: plug-in influence functions of both estimators (Stute's KM influence function), with a finite-sample correction to the denominator

**Authors**

Wenpu Ma (Georgia State University)

Gengsheng Qin (Georgia State University)

Chi-Kuang Yeh (Georgia State University)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--7057--2096-A6CE39?logo=orcid.png)](https://orcid.org/0000-0001-7057-2096)

## Installation for lab members

This is a **private repository** in the sleepimon lab organization. Sign in to
GitHub with an account that has access before downloading or cloning it.

### Install the supplied package archive

Download [`icerci_0.1.0.tar.gz`](downloads/icerci_0.1.0.tar.gz) and run in R
(adjust the file path to your download location):

```r
install.packages("survival")
install.packages("icerci_0.1.0.tar.gz", repos = NULL, type = "source")
library(icerci)
```

The supplied archive is Wenpu Ma's original package build, preserved unchanged.
The repository source updates repository links and adds these lab instructions.

### Install from GitHub

Authenticate GitHub access locally (for example, provide your own authorized
GitHub token through `GITHUB_PAT`; do not put it in scripts or commit it).

```r
install.packages("remotes")
remotes::install_github("sleepimon/icerci", build_vignettes = TRUE)
```

To install without GitHub authentication in R, download the repository ZIP
while signed in, unzip it, then run:

```r
remotes::install_local("path/to/icerci-main", build_vignettes = TRUE)
```

## Quick reproducible example

```r
library(icerci)
set.seed(2026)
d <- simulate_icer_data(n0 = 300, n1 = 300, R0 = 3000, censoring = 0.30)
fit <- icer_ci(d, time = "time", status = "status", cost = "cost",
               arm = "arm", tau = 30)
summary(fit)
confint(fit)
```

## Usage

```r
library(icerci)

# one row per subject: follow-up time, death indicator, cost over [0, min(time, tau)], arm
fit <- icer_ci(mydata, time = "fu_years", status = "death",
               cost = "cost_tau", arm = "treatment", tau = 4)
fit
summary(fit)                 # ICER + both ACERs, increments, per-arm diagnostics
confint(fit, level = 0.90)   # any level, no refit
```

See `vignette("icerci")` for data preparation (choosing τ, truncating costs).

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

`icerci` is complementary: it targets inference on the cost-effectiveness
*ratios* themselves.

## Citation

```r
citation("icerci")
```

## Source layout

- `R/`: package functions.
- `man/` and `vignettes/`: function documentation and tutorial.
- `tests/testthat/`: the author's validation tests and reference fixtures.
- `paper-simulation/section31_factorial.R`: Section 3.1 simulation using the package.
- `downloads/icerci_0.1.0.tar.gz`: original installable package supplied by Wenpu Ma.

For local development checks:

```r
install.packages(c("testthat", "knitr", "rmarkdown", "rcmdcheck"))
testthat::test_local(".")
rcmdcheck::rcmdcheck(".", args = "--no-manual")
```
