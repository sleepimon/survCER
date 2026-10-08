# Builds tests/testthat/fixtures/ccostr_hcost.rds: subject-level totals of
# the simulated `hcost` example data (from the Stata hcost package of
# Chen, Rolfes & Zhao 2015, as redistributed in the MIT-licensed R package
# ccostr, https://github.com/CLINDA-AAU/ccostr) together with ccostr's
# Bang-Tsiatis estimates at L = 1461 days, per treatment arm.
# ccostr is archived on CRAN; install from GitHub to rerun this script.
library(ccostr)
h <- as.data.frame(hcost)
s <- do.call(rbind, lapply(split(h, h$id), function(d)
  data.frame(id = d$id[1], cost = sum(d$cost), delta = d$delta[1],
             surv = d$surv[1], trt = d$trt[1])))
L <- 1461
bt <- sapply(0:1, function(g)
  ccmean(s[s$trt == g, c("id", "cost", "delta", "surv")], L = L)$First$BT)
saveRDS(list(data = s, L = L, BT = setNames(bt, c("trt0", "trt1"))),
        "tests/testthat/fixtures/ccostr_hcost.rds")
