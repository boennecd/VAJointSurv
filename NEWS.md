# VAJointSurv (development)

* Speed up fits with one or two observed markers by solving the small
  covariance systems directly.
* Reuse basis expansions during survival initialization when
  `cache_expansions = TRUE`. Compute the constant frailty contribution once per
  event interval and skip condition checks for valid scalar variances.

# VAJointSurv 0.1.2

* The `plot_surv()` example now runs on R versions before 4.1.
* The README now displays model equations with native GitHub math.
* `joint_ms_ptr()` handles empty delayed-entry design matrices without warnings.
