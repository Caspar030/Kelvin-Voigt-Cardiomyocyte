# R/graph_dmod2_model.R
#
# Source after graph_ode_system.R and the modules used by it.
#
#   model <- build_graph_ode_system(graph, fields = fields)
#   compiled <- compile_graph_dmod2(model, times = seq(0, 2, by = 0.01))
#   result <- simulate_graph_dmod2(compiled)
#   head(result$positions)
#
# Initial conditions are at t = 0. Compile for the full time range of
# a paced experiment; individual solves may request subsets of it.
# Change named start values with simulate_graph_dmod2(parameter_values = ...).
# With sensitivities = TRUE in compile_graph_dmod2(), use deriv = TRUE in
# simulate_graph_dmod2() to keep the native dMod2 sensitivity results.
#
# dMod2 reference: https://dmodverse.github.io/dMod2/reference/odemodel.html
# https://dmodverse.github.io/dMod2/reference/Xs.html
# https://dmodverse.github.io/dMod2/reference/Y.html


compile_graph_dmod2 <- function(
    model,
    times = seq(0, 2, by = 0.01),
    sensitivities = FALSE,
    options_ode = list(atol = 1e-9, rtol = 1e-7),
    outdir = NULL
) {
  if (!inherits(model, "graph_ode_system")) {
    stop("model must come from build_graph_ode_system().", call. = FALSE)
  }
  graph_dmod2_check_times(times)
  graph_dmod2_check_flag(sensitivities, "sensitivities")
  
  states <- model$system$state
  rhs <- setNames(model$system$rhs, states)
  available <- c(model$parameter_values, model$initial_values)
  if (anyDuplicated(names(available))) {
    stop("Parameter and initial-value names must be unique.", call. = FALSE)
  }
  
  node_ids <- rownames(model$positions)
  axes <- colnames(model$positions)
  labels <- outer(seq_along(node_ids), axes, function(i, axis) {
    paste("position", i, axis, sep = "_")
  })
  reserved <- unique(c(states, names(available), model$forcings, "time"))
  observation_names <- tail(make.unique(c(reserved, as.vector(labels)), sep = "_"),
                            length(labels))
  labels[] <- observation_names
  dimnames(labels) <- list(node_ids, axes)
  observations <- setNames(as.vector(model$positions), observation_names)
  
  result <- list(
    times = times,
    states = states,
    forcings = model$forcings,
    sensitivity_model = sensitivities,
    observation_labels = labels,
    observations = observations,
    parameter_values = numeric()
  )
  
  # With a completely fixed graph, the positions are constants and
  # there are no equations to compile.
  if (length(rhs) == 0L) {
    return(structure(result, class = "compiled_graph_dmod2"))
  }
  if (!requireNamespace("dMod2", quietly = TRUE)) {
    stop("The dMod2 package is required to compile a moving graph.", call. = FALSE)
  }
  
  if (is.null(outdir)) outdir <- tempfile("graph_dmod2_")
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- normalizePath(outdir, mustWork = TRUE)
  modelname <- basename(tempfile("graph_kv_"))
  
  pacing <- if (length(model$forcings)) {
    graph_dmod2_pacing(model$pacing, max(times))
  } else {
    list(data = NULL, stops = numeric())
  }
  
  ode_args <- list(
    f = rhs, modelname = modelname, backend = "cppDE",
    compile = FALSE, outdir = outdir
  )
  if (length(model$forcings)) ode_args$forcings <- model$forcings
  
  ode_formals <- names(formals(dMod2::odemodel))
  # Older dMod2 versions select the direction and enable sensitivities
  # separately. Newer versions select a value-only build with "none".
  derivative_args <- function(formals) {
    result <- list()
    if ("derivMode" %in% formals) {
      result$derivMode <- if (sensitivities || "deriv" %in% formals) "forward" else "none"
    }
    if ("deriv" %in% formals) result$deriv <- sensitivities
    result
  }
  ode_args <- c(ode_args, derivative_args(ode_formals))
  
  # A dense forcing table alone does not force adaptive steps to stop.
  # No-op events inside the pulses pin an integration endpoint without
  # changing the state. Include the boundaries to break up inactive gaps.
  event_support <- "events" %in% ode_formals
  if (length(pacing$stops) && event_support) {
    ode_args$events <- data.frame(
      var = states[1L], time = pacing$stops, value = 0,
      root = NA_character_, method = "add", stringsAsFactors = FALSE
    )
  }
  
  ode_model <- do.call(dMod2::odemodel, ode_args)
  xs_method <- utils::getS3method("Xs", "cppDE", optional = TRUE,
                                  envir = asNamespace("dMod2"))
  if (is.null(xs_method)) xs_method <- dMod2::Xs
  xs_formals <- names(formals(xs_method))
  option_name <- if ("options" %in% xs_formals ||
                     (!("optionsOde" %in% xs_formals) && "derivMode" %in% ode_formals)) {
    "options"
  } else {
    "optionsOde"
  }
  
  xs_args <- list(ode_model, forcings = pacing$data, condition = "graph")
  xs_args[[option_name]] <- options_ode
  x <- do.call(dMod2::Xs, xs_args)
  
  y_args <- list(observations, x, modelname = paste0(modelname, "_positions"),
                 compile = FALSE, outdir = outdir)
  y_formals <- names(formals(dMod2::Y))
  y_args <- c(y_args, derivative_args(y_formals))
  y <- do.call(dMod2::Y, y_args)
  
  required <- unique(c(dMod2::getParameters(x), dMod2::getParameters(y)))
  missing <- setdiff(required, names(available))
  if (length(missing) > 0L) {
    stop("Missing values for dMod2 parameters: ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }
  parameter_values <- available[required]
  if (any(!is.finite(parameter_values))) {
    stop("All dMod2 start values must be finite.", call. = FALSE)
  }
  
  # Keep the generated model names. The combined-output path in some
  # dMod2 versions looks up modelname<- in the caller's search path.
  # A serial build propagates the compiler error before loading the DLLs.
  dMod2::compile(x, y, cores = 1L)
  result$prediction_function <- x
  result$observation_function <- y
  result$parameter_values <- parameter_values
  result$forcing_data <- pacing$data
  # Older dMod2 versions without model events still get the pacing
  # landmarks as output times. The adaptive solver may step across them.
  if (!event_support) result$extra_times <- pacing$stops
  result$outdir <- outdir
  structure(result, class = "compiled_graph_dmod2")
}


simulate_graph_dmod2 <- function(
    compiled,
    times = compiled$times,
    parameter_values = numeric(),
    deriv = FALSE
) {
  if (!inherits(compiled, "compiled_graph_dmod2")) {
    stop("compiled must come from compile_graph_dmod2().", call. = FALSE)
  }
  graph_dmod2_check_times(times)
  graph_dmod2_check_flag(deriv, "deriv")
  if (deriv && length(compiled$states) && !compiled$sensitivity_model) {
    stop("Compile with sensitivities = TRUE to request derivatives.", call. = FALSE)
  }
  if (length(compiled$forcings) && max(times) > max(compiled$times)) {
    stop("Compile for a longer time range to extend the pacing input.", call. = FALSE)
  }
  if (!is.numeric(parameter_values) || is.complex(parameter_values) ||
      !is.null(dim(parameter_values)) || any(!is.finite(parameter_values)) ||
      (length(parameter_values) &&
       (is.null(names(parameter_values)) || anyNA(names(parameter_values)) ||
        any(!nzchar(names(parameter_values))) || anyDuplicated(names(parameter_values))))) {
    stop("parameter_values must contain uniquely named finite numbers.", call. = FALSE)
  }
  
  parameters <- compiled$parameter_values
  unknown <- setdiff(names(parameter_values), names(parameters))
  if (length(unknown) > 0L) {
    stop("Unknown parameter or initial state: ", paste(unknown, collapse = ", "),
         ".", call. = FALSE)
  }
  parameters[names(parameter_values)] <- parameter_values
  
  prediction <- observed <- NULL
  if (length(compiled$states)) {
    integration_times <- sort(unique(c(0, times, compiled$extra_times[
      compiled$extra_times <= max(times)
    ])))
    prediction <- compiled$prediction_function(integration_times, parameters, deriv = deriv)
    state_table <- graph_dmod2_frame(prediction, times, compiled$states)
    # Xs returns a list by condition. A direct call to Y takes the frame
    # for this condition, including its sensitivity attributes.
    observed <- compiled$observation_function(
      out = prediction[[1L]], pars = parameters, deriv = deriv,
      conditions = names(prediction)
    )
    observation_table <- graph_dmod2_frame(observed, times, names(compiled$observations))
  } else {
    state_table <- matrix(times, ncol = 1L, dimnames = list(NULL, "time"))
    constants <- as.numeric(compiled$observations)
    observation_table <- matrix(
      rep(constants, each = length(times)), nrow = length(times),
      dimnames = list(NULL, names(compiled$observations))
    )
  }
  
  labels <- compiled$observation_labels
  ids <- rownames(labels)
  axes <- colnames(labels)
  positions <- data.frame(time = rep(times, each = length(ids)),
                          node = rep(ids, times = length(times)),
                          stringsAsFactors = FALSE)
  for (axis in axes) {
    positions[[axis]] <- as.vector(t(observation_table[, labels[, axis], drop = FALSE]))
  }
  
  list(
    states = as.data.frame.matrix(state_table),
    positions = positions,
    prediction = prediction,
    observation_prediction = observed,
    parameter_values = parameters
  )
}


graph_dmod2_pacing <- function(pacing, end_time) {
  pace <- pacing_parameters(pacing$parameters)
  period <- unname(pace["pace_period"])
  duration <- period * unname(pace["pace_duty"])
  start <- unname(pace["pace_start"])
  
  first <- max(0, floor(-start / period))
  last <- floor((end_time - start) / period)
  starts <- if (last >= first) start + seq.int(first, last) * period else numeric()
  clipped_start <- pmax(starts, 0)
  clipped_end <- pmin(starts + duration, end_time)
  active <- clipped_end > clipped_start
  starts <- starts[active]
  clipped_start <- clipped_start[active]
  clipped_end <- clipped_end[active]
  
  # Sample each active phase at 100 intervals. Between phases both
  # endpoints are zero, which preserves the inactive portions.
  knots <- if (length(starts)) {
    as.vector(outer(starts, seq(0, duration, length.out = 101L), "+"))
  } else {
    numeric()
  }
  knots <- sort(unique(c(0, end_time, knots[knots > 0 & knots < end_time])))
  values <- pacing_pulse(knots, parameters = pacing$parameters)
  values[knots %in% c(starts, starts + duration)] <- 0
  
  midpoints <- clipped_start + (clipped_end - clipped_start) / 2
  stops <- sort(unique(c(clipped_start, midpoints, clipped_end)))
  stops <- stops[stops > 0 & stops < end_time]
  list(
    data = data.frame(name = pacing$symbol, time = knots, value = values,
                      stringsAsFactors = FALSE),
    stops = stops
  )
}


graph_dmod2_frame <- function(prediction, times, variables) {
  if (length(prediction) != 1L) {
    stop("Expected one prediction from the graph condition.", call. = FALSE)
  }
  frame <- unclass(prediction[[1L]])
  columns <- c("time", variables)
  if (!is.matrix(frame) || !all(columns %in% colnames(frame))) {
    stop("dMod2 did not return the expected prediction variables.", call. = FALSE)
  }
  rows <- match(times, frame[, "time"])
  if (anyNA(rows)) {
    stop("dMod2 did not return all requested time points.", call. = FALSE)
  }
  values <- frame[rows, columns, drop = FALSE]
  if (any(!is.finite(values))) {
    stop("dMod2 returned nonfinite values.", call. = FALSE)
  }
  values
}


graph_dmod2_check_times <- function(times) {
  check_vector(times, "times")
  if (is.complex(times) || any(times < 0) || is.unsorted(times, strictly = TRUE)) {
    stop("times must increase strictly from a nonnegative time.", call. = FALSE)
  }
}


graph_dmod2_check_flag <- function(value, name) {
  if (!is.logical(value) || length(value) != 1L || !is.null(dim(value)) || is.na(value)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}


graph_dmod2_demo <- function() {
  nodes <- list(
    a = list(reference = c(0, 0), fixed = TRUE),
    b = list(reference = c(1.2, 0.1), conditions = list(
      list(type = "fixed", components = "y", value = 0)
    )),
    c = list(reference = c(0.3, 0.9))
  )
  edges <- list(
    ab = list(from = "a", to = "b", properties = list(active = TRUE, tension = "T_ab")),
    bc = list(from = "b", to = "c"),
    ca = list(from = "c", to = "a")
  )
  graph <- create_model_graph(nodes, edges)
  fields <- prepare_graph_fields(
    graph, parameter_values = c(T_ab = 0.15, lambda_D = 0.1, mu_D = 0.1)
  )
  model <- build_graph_ode_system(graph, fields = fields)
  simulate_graph_dmod2(compile_graph_dmod2(model))
}
