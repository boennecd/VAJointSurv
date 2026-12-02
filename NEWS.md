# VAJointSurv 0.1.3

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
