test_that(desc = "weighted terms work without delayed entries", code = {
  survival_data <- data.frame(
    id = 1:12,
    time = c(2, 6, 3, 4, 8, 3, 5, 7, 4, 5, 2, 6),
    event = rep(x = c(1, 0, 1, 0), times = 3L),
    weight = seq(from = 0.5, to = 1.5, length.out = 12L)
  )
  marker_data <- data.frame(
    id = rep(x = survival_data$id, each = 2L),
    time = rep(x = 0:1, times = 12L),
    y = c(3, 4, 2, 3, 5, 5, 3, 5, 2, 2, 4, 5,
          2, 4, 3, 3, 2, 3, 1, 3, 4, 4, 1, 2),
    weight = rep(x = survival_data$weight, each = 2L)
  )
  marker <- marker_term(
    formula = y ~ 1, id = id, data = marker_data,
    time_fixef = poly_term(x = time, degree = 1L, raw = TRUE),
    time_rng = weighted_term(
      x = poly_term(x = time, degree = 0L, raw = TRUE, intercept = TRUE),
      weight = weight)
  )
  terminal <- surv_term(
    formula = survival::Surv(time = time, event = event) ~ 1,
    id = id, data = survival_data,
    time_fixef = weighted_term(
      x = poly_term(x = time, degree = 1L, raw = TRUE), weight = weight)
  )

  expect_warning(
    object = model <- joint_ms_ptr(markers = marker, survival_terms = terminal),
    regexp = NA
  )
  bound <- joint_ms_lb(object = model, par = model$start_val)
  expect_true(object = is.finite(x = bound))
})

test_that(desc = "delayed entry uses the selected Gauss-Hermite order", code = {
  dat <- data.frame(
    id = seq_len(length.out = 12L),
    entry = rep(x = c(0, .2, .4), times = 4L),
    exit = c(.6, 1.8, .8, 1.2, 1.9, .9, 1.4, 1.7, 1.1, 1.5, .7, 1.6),
    event = rep(x = c(1, 0), times = 6L))
  term <- surv_term(
    formula = survival::Surv(time = entry, time2 = exit, event = event) ~ 1,
    id = id, data = dat, with_frailty = TRUE, delayed = entry > 0,
    time_fixef = poly_term(x = exit, degree = 1L, raw = TRUE))
  model <- joint_ms_ptr(survival_terms = term, max_threads = 2L)
  par <- numeric(length = length(x = model$start_val))
  par[1:3] <- c(-.5, .1, -.2)

  # VAJointSurv 84a511d, before the move to quadLik. Recheck these values
  # if the default order or the delayed-entry approximation changes.
  expect_identical(object = model$gh_order, expected = 4L)
  gr <- joint_ms_lb_gr(object = model, par = par, n_threads = 1L)
  expect_equal(object = attr(x = gr, which = "value"),
               expected = 17.37499794308735, tolerance = 1e-10)
  expect_equal(object = gr[1:3], tolerance = 1e-10,
               expected = c(8.644844946620424, 5.108845128727042, -6.615049058183859))

  # Only the length of the legacy rule matters.
  legacy <- list(node = 42, weight = 7)
  one <- joint_ms_ptr(survival_terms = term, gh_quad_rule = legacy)
  expect_identical(object = one$gh_order, expected = 1L)
  gr_one <- joint_ms_lb_gr(object = model, par = par, gh_order = 1L,
                           n_threads = 2L, cache_expansions = FALSE)
  expect_equal(object = gr_one, expected = joint_ms_lb_gr(object = one, par = par))
  explicit <- joint_ms_ptr(survival_terms = term, gh_order = 1L)
  expect_equal(object = explicit$gh_quad_rule,
               expected = list(node = 0, weight = sqrt(x = pi)))
  value <- joint_ms_lb(object = model, par = par, gh_quad_rule = legacy)
  expect_equal(object = value, expected = joint_ms_lb(object = explicit, par = par))
  expect_equal(object = attr(x = gr_one, which = "value"), expected = value)
  expect_gt(object = abs(x = value - attr(x = gr, which = "value")), expected = .01)

  expect_equal(object = joint_ms_lb_gr(object = one, par = par, gh_quad_rule = NULL),
               expected = gr)

  start <- joint_ms_start_val(object = model, par = par, gh_order = 1L)
  expect_equal(object = attr(x = start, which = "value"),
               expected = joint_ms_lb(object = model, par = start, gh_order = 1L))

  # Keep the frailty variance fixed and profile the intercept.
  par[3] <- .2
  fit <- joint_ms_opt(object = model, par = par, gh_order = 8L, mask = 2L,
                      pre_method = 1L, n_threads = 1L, gr_tol = .001)
  expect_identical(object = fit$gh_order, expected = 8L)
  profile <- joint_ms_profile(object = model, opt_out = fit, which_prof = 1L,
                              delta = .5, mask = 2L, pre_method = 1L,
                              n_threads = 1L, gr_tol = .001, verbose = FALSE)
  expect_true(object = all(is.finite(x = profile$confs)))
  expect_error(object = joint_ms_profile(
    object = model, opt_out = fit, which_prof = 1L, delta = .5, gh_order = 4L),
    regexp = "must match")

  expect_error(object = joint_ms_lb(object = model, par = par,
                                    gh_order = 2L, gh_quad_rule = legacy),
               regexp = "only one")
  expect_error(object = joint_ms_lb(object = model, par = par,
                                    gh_quad_rule = list(node = 0, weight = c(1, 2))),
               regexp = "length")
  for(invalid in list(0, -1, 1.5, Inf, NA_integer_, c(1, 2), "3"))
    expect_error(object = joint_ms_lb(object = model, par = par, gh_order = invalid),
                 regexp = "positive integer")
})
