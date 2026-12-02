library(survival)
test_that("marker_term fails with singular design matrices", {
  ti <- 1:10
  y <- numeric(length(ti))
  y[1:3] <- 1
  dat <- data.frame(ti = ti, y = y)

  expect_error(
    surv_term(Surv(ti, y) ~ 1, id = ti, data = dat,
                time_fixef = poly_term(ti, intercept = TRUE)),
    regexp = "Design matrix does not have full rank. Perhaps remove an intercept or a time-varying term from 'formula'")
})

test_that(desc = "survival starting values can cache weighted expansions", code = {
  dat <- data.frame(
    id = seq_len(length.out = 12L),
    entry = rep(x = c(0, .2, .4), times = 4L),
    exit = c(.6, 1.8, .8, 1.2, 1.9, .9, 1.4, 1.7, 1.1, 1.5, .7, 1.6),
    event = rep(x = c(1, 0), times = 6L),
    weight = rep(x = c(.75, 1.25, 1.5), each = 4L))
  term <- surv_term(
    formula = Surv(time = entry, time2 = exit, event = event) ~ 1,
    id = id, data = dat, with_frailty = TRUE,
    time_fixef = weighted_term(
      x = poly_term(x = exit, degree = 1L, raw = TRUE), weight = weight))
  rule <- list(node = c(.2, .7), weight = c(.4, .6))
  cached <- joint_ms_ptr(survival_terms = term, quad_rule = rule,
                         cache_expansions = TRUE)
  uncached <- joint_ms_ptr(survival_terms = term, quad_rule = rule,
                           cache_expansions = FALSE)

  expect_true(object = all(is.finite(x = cached$start_val)))
  expect_equal(object = cached$start_val, expected = uncached$start_val,
               tolerance = 1e-12)
})
