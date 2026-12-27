# hdPHtest

Simultaneous inference for the proportional hazards (PH) assumption in high-dimensional Cox regression.

A Cox model with many covariates can satisfy the PH assumption for most of them and violate it for a few. `hdPHtest` tests the PH assumption of every covariate *within the joint model* and

- tests the global hypothesis that all covariates have proportional hazards, with a max test (multiplier bootstrap) and a studentized sum test,
- identifies the covariates with non-proportional hazards with control of the false discovery rate.

The number of covariates may exceed the number of subjects. The computations are written in C. With 400 subjects and 200 covariates, one analysis takes less than one second.

## Installation

```r
# install.packages("remotes")
remotes::install_github("zili-cuhk/hdPHtest")
```

A C compiler is required (Xcode command line tools on macOS, Rtools on Windows). A Fortran compiler is not needed on macOS with R from CRAN. The package `glmnet` is needed only for `postlasso_gt()`.

## Example

```r
library(hdPHtest)

set.seed(1)
dat <- simulate_hdph(n = 400, p = 200, scenario = "S1")

fit <- hdph_test(dat$X, dat$time, dat$status)
fit                      # global tests and identified covariates
fit$selected$liu         # names of the identified covariates
dat$nonproportional      # covariates with time-varying effects in the simulation
plot(fit)
```

`X` is a numeric matrix, `time` the observed time, and `status` the event indicator. The time function is `log(t)` by default and can be changed, for example `g = function(t) t`. Set a seed before the call to make the bootstrap reproducible.

## Functions

| Function | Purpose |
|---|---|
| `hdph_test()` | Max test, sum test, and identification of the covariates with non-proportional hazards |
| `hdph_lambda()` | Default tuning parameter of the lasso |
| `liu_select()`, `bh_select()` | Selection rules with control of the false discovery rate |
| `marginal_gt()`, `multivariable_gt()`, `postlasso_gt()` | Grambsch–Therneau tests in marginal, multivariable, and post-selection Cox models |
| `simulate_hdph()` | Data from the simulation designs |

## Notes

- The default tuning parameter was chosen by simulation for standardized covariates. It is not suitable when neighbouring covariates have correlations of about 0.9.
- The working alternative is a change of the log hazard ratio in proportion to `g(t)`. Changes of other shapes are detected only to the extent that they correlate with `g(t)`.

## Author

Zili Liu, The University of Texas MD Anderson Cancer Center (ZLiu20@mdanderson.org)

## License

MIT
