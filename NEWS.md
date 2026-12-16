# VAJointSurv 0.1.3

* VAJointSurv now uses quadLik for delayed entry and requires R 4.4 or later.
  Use `gh_order` to set the number of Gauss–Hermite nodes per dimension.
  The default is four. If you supply `gh_quad_rule`, only the length of
  the vectors determines the rule. Custom nodes and weights no longer apply.
* `joint_ms_start_val()` now uses the requested Gauss–Hermite order when
  it reports the lower bound. `joint_ms_profile()` uses the order from the fit.

* Speed up fitting by solving triangular systems of size one to four directly.
* When `cache_expansions = TRUE`, `joint_ms_ptr()` now caches basis expansions
  during survival initialization. This saves repeated evaluations and uses more
  memory during initialization.
* For survival models with frailty and no marker random effects, compute the
  frailty contribution once per observation interval.
* Skip eigenvalue checks for finite, positive scalar variances when computing
  starting values.

# VAJointSurv 0.1.2

* The `plot_surv()` example now runs on R versions before 4.1.
* The README now displays model equations with native GitHub math.
* `joint_ms_ptr()` handles empty delayed-entry design matrices without warnings.
