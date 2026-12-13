library(package = VAJointSurv)
library(package = survival)

delayed_model <- function(dat) {
  marker_1 <- marker_term(
    formula = Y1 ~ X1_1, id = id,
    data = subset(x = dat$marker_data, subset = !is.na(x = Y1)),
    time_fixef = ns_term(x = time, knots = c(3.33, 6.67), Boundary.knots = c(0, 10)),
    time_rng = ns_term(x = time, knots = numeric(), Boundary.knots = c(0, 10),
                       intercept = TRUE))
  marker_2 <- marker_term(
    formula = Y2 ~ 1, id = id,
    data = subset(x = dat$marker_data, subset = !is.na(x = Y2)),
    time_fixef = poly_term(x = time, degree = 2, raw = TRUE),
    time_rng = poly_term(x = time, degree = 1, raw = TRUE, intercept = TRUE))
  surv_terminal <- surv_term(
    formula = Surv(time = delayed_entry, time2 = y, event = event) ~ Z1,
    id = id, data = dat$terminal_outcome,
    time_fixef = bs_term(x = y, knots = 5, Boundary.knots = c(0, 10)),
    with_frailty = TRUE, delayed = delayed_entry > 0)
  surv_obs <- surv_term(
    formula = Surv(time = lf_trunc, time2 = y, event = event) ~ 1,
    id = id, data = dat$obs_process,
    time_fixef = ns_term(x = y, knots = 5, Boundary.knots = c(0, 10)),
    with_frailty = TRUE)
  joint_ms_ptr(markers = list(marker_1, marker_2),
               survival_terms = list(surv_terminal, surv_obs), max_threads = 4L)
}

if (sys.nframe() == 0L) {
  load(file = "bench-delayed.RData")
  comp_obj <- delayed_model(dat = dat)
  print(x = bench::mark(joint_ms_lb(object = comp_obj, par = comp_obj$start_val)))
  print(x = bench::mark(joint_ms_lb_gr(object = comp_obj, par = comp_obj$start_val)))
  print(x = system.time(expr = opt_out <- joint_ms_opt(
    object = comp_obj, par = comp_obj$start_val, max_it = 100L, pre_method = 3L,
    cg_tol = .2, c2 = .1, gr_tol = 1)))
  print(x = opt_out$value)
  print(x = head(x = opt_out$par, n = 37L))
}
