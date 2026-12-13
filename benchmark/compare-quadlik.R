# Run from the package root with single-threaded BLAS. Install both revisions
# into separate libraries and use the same R and compiler options.
# Rscript --vanilla benchmark/vignette-fits.R prepare inputs.rds
# Rscript --vanilla benchmark/bench-delayed-create-data.R
# Rscript --vanilla benchmark/compare-quadlik.R BASE_LIB PR_LIB inputs.rds bench-delayed.RData 8 results.rds

# Append "seeds" to run fits for seeds 42 to 61, or "defaults" for the
# same seeds with the default optimizer. Append "matched" to any command
# to give the old build the same effective four-node rule as quadLik.

# The small delayed-entry model has a random marker intercept and a frailty.
small_model <- function(seed = 42L) {
  set.seed(seed = seed)
  n <- 60L
  dat <- data.frame(id = seq_len(length.out = n), entry = runif(n = n, max = .7),
                    event = rbinom(n = n, size = 1, prob = .8))
  u <- rnorm(n = n)
  dat$exit <- dat$entry + rexp(n = n, rate = exp(x = .45 * u)) + .05
  term <- surv_term(
    formula = Surv(time = entry, time2 = exit, event = event) ~ 1,
    id = id, data = dat, with_frailty = TRUE, delayed = entry > 0,
    time_fixef = poly_term(x = exit, degree = 1L, raw = TRUE))
  md <- data.frame(id = rep(x = dat$id, each = 3L), t = rep(x = 0:2, times = n),
                   y = rep(x = u, each = 3L) + rnorm(n = 3*n, sd = .5))
  marker <- marker_term(
    formula = y ~ 1, id = id, data = md,
    time_fixef = poly_term(x = t, degree = 1L, raw = TRUE),
    time_rng = poly_term(x = t, degree = 0L, raw = TRUE, intercept = TRUE))
  joint_ms_ptr(markers = marker, survival_terms = term, max_threads = 1L)
}

setup_worker <- function(lib, inputs, delayed, matched, defaults) {
  .libPaths(new = c(lib, .libPaths()))
  library(package = VAJointSurv)
  stopifnot(find.package(package = "VAJointSurv") == file.path(lib, "VAJointSurv"))
  source(file = "benchmark/vignette-fits.R")
  source(file = "benchmark/compare-quadlik.R")
  source(file = "benchmark/bench-delayed.R")
  examples <- readRDS(file = inputs)
  load(file = delayed, envir = environment())
  # Undo the two rounded scaling factors in 84a511d's ghq.cpp. Check the
  # round trip before attributing any remaining differences to the code.
  if (matched && !"gh_order" %in% names(x = formals(fun = joint_ms_ptr))) {
    rule <- quadLik::hermite_rule(order = 4L)
    legacy <- list(node = rule$x / 1.4142135623731,
                   weight = rule$w / 0.564189583547756)
    stopifnot(identical(x = legacy$node * 1.4142135623731, y = rule$x),
              identical(x = legacy$weight * 0.564189583547756, y = rule$w))
  } else legacy <- NULL
  prepare <- function(object) {
    if (!is.null(x = legacy)) object$gh_quad_rule <- legacy
    object
  }
  full <- prepare(object = delayed_model(dat = dat))
  small <- prepare(object = small_model())
  fixed <- numeric(length = length(x = small$start_val))
  fixed[1:8] <- c(.1, .2, -.5, .1, .7, -.4, -.2, .15)

  # Keep the pointers and input data in the worker that created them.
  trial <<- function(case) {
    if (case %in% names(x = examples))
      return(benchmark_fit(example = case, data = examples[[case]], threads = 1L))
    if (startsWith(x = case, prefix = "seed")) {
      seed <- as.integer(x = substring(text = case, first = 5L))
      object <- prepare(object = small_model(seed = seed))
      start <- joint_ms_start_val(object = object, n_threads = 1L)
      fit <- if (defaults)
        joint_ms_opt(object = object, par = start, n_threads = 1L)
      else
        joint_ms_opt(object = object, par = start, gr_tol = .01,
                     n_threads = 1L, pre_method = 1L, cg_tol = .1,
                     strong_wolfe = FALSE)
      return(list(start = start, fit = fit))
    }
    if (case == "fit100") {
      object <- prepare(object = delayed_model(dat = dat))
      fit <- joint_ms_opt(object = object, par = object$start_val, max_it = 100L,
                          n_threads = 4L, pre_method = 3L, cg_tol = .2, c2 = .1,
                          gr_tol = 1)
      return(list(start = object$start_val, fit = fit))
    }
    threads <- if (endsWith(x = case, suffix = "_4")) 4L else 1L
    use_small <- startsWith(x = case, prefix = "small")
    model <- if (use_small) small else full
    par <- if (use_small) fixed else full$start_val
    evaluate <- if (grepl(pattern = "_gr_", x = case)) joint_ms_lb_gr else joint_ms_lb
    evaluate(object = model, par = par, n_threads = threads)
  }
  list(path = find.package(package = "VAJointSurv"), session = sessionInfo())
}

time_trial <- function(case, batch) {
  gc()
  elapsed <- system.time(gcFirst = FALSE, expr = {
    for (i in seq_len(length.out = batch))
      result <- trial(case = case)
  })
  if (startsWith(x = case, prefix = "seed")) {
    model <- small_model(seed = as.integer(x = substring(text = case, first = 5L)))
    result$estimate <- joint_ms_format(object = model, par = result$fit$par)
  }
  list(ms = 1000 * elapsed[["elapsed"]] / batch,
       cpu_ms = 1000 * sum(elapsed[1:2]) / batch, result = result)
}

report_pairs <- function(pairs) {
  ms <- vapply(X = pairs, FUN = function(pair) {
    c(base = pair$base$ms, pr = pair$pr$ms)
  }, FUN.VALUE = c(base = 0, pr = 0))
  times <- apply(X = ms, MARGIN = 1L, FUN = quantile, probs = c(.25, .5, .75))
  print(x = times)
  cat("Change in median elapsed time (%) ",
      100 * (times[2L, "pr"] / times[2L, "base"] - 1), "\n")

  differences <- lapply(X = pairs, FUN = function(pair) {
    a <- pair$base$result
    b <- pair$pr$result
    if (!is.list(x = a))
      return(c(output = max(abs(x = a - b)),
               value = abs(x = attr(x = a, which = "value") - attr(x = b, which = "value"))))
    c(start = max(abs(x = a$start - b$start)),
      objective = abs(x = a$fit$value - b$fit$value),
      parameters = max(abs(x = a$fit$par - b$fit$par)),
      if (length(x = a$estimate))
        c(estimates = max(abs(x = unlist(x = a$estimate) - unlist(x = b$estimate)))),
      if (length(x = a$gradient)) c(gradient = max(abs(x = a$gradient - b$gradient))))
  })
  cat("Maximum absolute differences\n")
  print(x = apply(X = do.call(what = rbind, args = differences), MARGIN = 2L, FUN = max))
  if (is.list(x = pairs[[1L]]$base$result)) {
    cat("Optimizer status and counts\n")
    for (build in c("base", "pr")) {
      counts <- lapply(X = pairs, FUN = function(pair) {
        fit <- pair[[build]]$result$fit
        c(info = fit$info, fit$counts)
      })
      print(x = build)
      print(x = unique(x = do.call(what = rbind, args = counts)))
    }
  }
}

compare_builds <- function(libs, inputs, delayed, reps, output, mode, matched) {
  workers <- parallel::makePSOCKcluster(names = 2L)
  on.exit(expr = parallel::stopCluster(cl = workers))
  sessions <- parallel::clusterApply(cl = workers, x = libs, fun = setup_worker,
                                     inputs = inputs, delayed = delayed,
                                     matched = matched, defaults = mode == "defaults")
  batches <- c(univariate = 1L, two_markers = 1L, recurrent = 1L,
               small_lb_1 = 500L, small_gr_1 = 300L, seed42 = 1L,
               large_lb_1 = 12L, large_gr_1 = 6L,
               large_lb_4 = 20L, large_gr_4 = 12L, fit100 = 1L)
  if (mode != "standard")
    batches <- setNames(object = rep(x = 1L, times = 20L), nm = paste0("seed", 42:61))
  results <- list()
  for (case in names(x = batches)) {
    pairs <- list()
    # Discard one warm-up per worker. Time one worker at a time and
    # alternate which revision goes first in each pair.
    for (i in 0:reps) {
      pair <- list(base = NULL, pr = NULL)
      for (j in if (i %% 2L) 1:2 else 2:1)
        pair[[j]] <- parallel::clusterCall(cl = workers[j], fun = time_trial,
                                          case = case, batch = batches[[case]])[[1L]]
      if (i > 0L) pairs[[i]] <- pair
    }
    results[[case]] <- pairs
    print(x = case)
    report_pairs(pairs = pairs)
  }
  saveRDS(object = list(sessions = sessions, batches = batches, results = results,
                        mode = mode, matched = matched), file = output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  matched <- tail(x = args, n = 1L) == "matched"
  if (isTRUE(x = matched)) args <- head(x = args, n = -1L)
  stopifnot(length(x = args) %in% 6:7)
  mode <- if (length(x = args) == 7L) args[[7L]] else "standard"
  stopifnot(mode %in% c("standard", "seeds", "defaults"))
  reps <- as.integer(x = args[[5L]])
  stopifnot(reps >= 1L)
  compare_builds(libs = normalizePath(path = args[1:2], mustWork = TRUE),
                 inputs = args[[3L]], delayed = args[[4L]], reps = reps,
                 output = args[[6L]], mode = mode, matched = matched)
}
