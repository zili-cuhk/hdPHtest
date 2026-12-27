# hdPHtest 0.1.1

* `multivariable_gt()` uses `survival::coxph()` and `survival::cox.zph()`. The previous version could fail with many covariates.
* `marginal_gt()` uses step halving and also converges with very skewed covariates.
* More tests.

# hdPHtest 0.1.0

* First version.
