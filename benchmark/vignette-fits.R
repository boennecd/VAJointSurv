# Run from the package root with an installed VAJointSurv on R_LIBS.
# Rscript --vanilla benchmark/vignette-fits.R prepare inputs.rds
# Rscript --vanilla benchmark/vignette-fits.R run inputs.rds 1 7 base-1.rds
# Set BLAS thread counts to one in the shell before starting R.
library(package = "splines")
library(package = "mvtnorm")
library(package = "SimSurvNMarker")

vignette_inputs <- function(path) {
  lines <- readLines(con = path, warn = FALSE)
  read_chunk <- function(label) {
    start <- grep(pattern = paste0("^```\\{r ", label, "[,}]"), x = lines)
    stopifnot(length(x = start) == 1L)
    end <- which(seq_along(along.with = lines) > start & lines == "```")[[1L]]
    parse(text = lines[seq.int(from = start + 1L, to = end - 1L)])
  }

  # Evaluate the model settings, data generator, seed, and sample size
  # directly from the vignette. Simulation runs outside the benchmark.
  simulate <- function(settings, simulation) {
    env <- new.env()
    for (expr in settings) {
      if (is.call(x = expr) && identical(x = expr[[1L]], y = quote(`<-`))) {
        if (as.character(x = expr[[2L]]) %in% c("tis", "surv_vals"))
          break
        eval(expr = expr, envir = env)
      }
    }

    for (expr in simulation) {
      if (is.call(x = expr) && identical(x = expr[[1L]], y = quote(set.seed)))
        eval(expr = expr, envir = env)
      if (is.call(x = expr) && identical(x = expr[[1L]], y = quote(`<-`))) {
        target <- as.character(x = expr[[2L]])
        if (target %in% c("sim_dat", "dat"))
          eval(expr = expr, envir = env)
        if (target == "dat")
          break
      }
    }
    env$dat
  }

  list(
    univariate = simulate(settings = read_chunk(label = "univariate"),
                          simulation = read_chunk(label = "sim_n_fit_univariate")),
    two_markers = simulate(settings = read_chunk(label = "two_markers"),
                           simulation = read_chunk(label = "sim_n_fit_two_markers")),
    recurrent = simulate(settings = read_chunk(label = "only_recurrent"),
                         simulation = read_chunk(label = "only_recurrent"))
  )
}

vignette_model <- function(example, data, threads) {
  switch(EXPR = example,
    univariate = joint_ms_ptr(
      markers = marker_term(
        formula = y ~ X1, id = id, data = data,
        time_fixef = ns_term(x = time, knots = c(.5, 1.5),
                             Boundary.knots = c(0, 2)),
        time_rng = ns_term(x = time, knots = 1, Boundary.knots = c(0, 2),
                           intercept = TRUE)),
      max_threads = threads),
    two_markers = {
      marker_1 <- marker_term(
        formula = Y1 ~ X1_1, id = id,
        data = subset(x = data, subset = !is.na(x = Y1)),
        time_fixef = ns_term(x = time, knots = c(.5, 1.5),
                             Boundary.knots = c(0, 2)),
        time_rng = ns_term(x = time, knots = numeric(), Boundary.knots = c(0, 2),
                           intercept = TRUE))
      marker_2 <- marker_term(
        formula = Y2 ~ 1, id = id,
        data = subset(x = data, subset = !is.na(x = Y2)),
        time_fixef = poly_term(x = time, degree = 2, raw = TRUE),
        time_rng = poly_term(x = time, degree = 1, raw = TRUE, intercept = TRUE))
      joint_ms_ptr(markers = list(marker_1, marker_2), max_threads = threads)
    },
    recurrent = joint_ms_ptr(
      survival_terms = surv_term(
        formula = Surv(time = lf_trunc, time2 = y, event = event) ~ Z_1,
        id = id, data = data$surv_data,
        time_fixef = bs_term(x = y, knots = 1, Boundary.knots = c(0, 2)),
        with_frailty = TRUE),
      max_threads = threads),
    stop("Unknown vignette example")
  )
}

vignette_fit <- function(example, object, start, threads) {
  joint_ms_opt(object = object, par = start, n_threads = threads,
               max_it = 1000L, pre_method = 3L, cg_tol = .2, c2 = .1,
               gr_tol = if (example == "two_markers") .1 else -1)
}

benchmark_fit <- function(example, data, threads) {
  setup <- system.time(gcFirst = FALSE, expr = {
    object <- vignette_model(example = example, data = data, threads = threads)
  })[["elapsed"]]
  starting_values <- system.time(gcFirst = FALSE, expr = {
    start <- joint_ms_start_val(object = object, n_threads = threads)
  })[["elapsed"]]
  optimize <- system.time(gcFirst = FALSE, expr = {
    fit <- vignette_fit(example = example, object = object, start = start,
                        threads = threads)
  })[["elapsed"]]

  gradient <- joint_ms_lb_gr(object = object, par = fit$par, n_threads = threads)
  list(
    elapsed = c(setup = setup, starting_values = starting_values,
                optimize = optimize, total = setup + starting_values + optimize),
    start = start, fit = fit, gradient = gradient,
    estimate = joint_ms_format(object = object, par = fit$par),
    gradient_norm = sqrt(x = sum(gradient^2))
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(x = args) == 2L && args[[1L]] == "prepare") {
    data <- vignette_inputs(path = "vignettes/VAJointSurv.Rmd")
    saveRDS(object = data, file = args[[2L]])
  } else if (length(x = args) == 5L && args[[1L]] == "run") {
    library(package = "VAJointSurv")
    data <- readRDS(file = args[[2L]])
    threads <- as.integer(x = args[[3L]])
    repetitions <- as.integer(x = args[[4L]])
    stopifnot(threads >= 1L, repetitions >= 1L)
    results <- lapply(X = names(x = data), FUN = function(example) {
      run <- function() benchmark_fit(example = example, data = data[[example]],
                                      threads = threads)
      invisible(x = run()) # warm up the installed build
      trials <- replicate(n = repetitions, expr = run(), simplify = FALSE)
      elapsed <- do.call(what = rbind, args = lapply(X = trials, FUN = `[[`, "elapsed"))
      print(x = example)
      print(x = apply(X = elapsed, MARGIN = 2L, FUN = quantile,
                      probs = c(.25, .5, .75)))
      list(elapsed = elapsed, fits = trials)
    })
    names(results) <- names(x = data)
    saveRDS(object = list(threads = threads, results = results,
                          session = sessionInfo()), file = args[[5L]])
  } else {
    stop("Use prepare INPUTS or run INPUTS THREADS REPETITIONS OUTPUT")
  }
}
