# R/graph_fields.R
#
# Source after graph_geometry.R and fields.R.
#
# E[i,j,k,l] and D[i,j,k,l] act on strain component [k,l] to
# produce stress component [i,j]. Use reference axes (x, y, z).
# For a matrix representation matching graph_discretization.R, use
# matrix(C, nrow = dimension^2, ncol = dimension^2).
#
# E and D can each be a numeric fourth-order array, a character array
# of scalar formulas, or a function(X, node) returning either array.
# A node may override each field using node$properties$E or $D.
# No material symmetry, isotropy or positivity is imposed on these arrays.
#
# For example, with graph$dimension == 2:
#   E <- graph_isotropic_tensor(2, "lambda_E", "mu_E")
#   E[1, 1, 1, 1] <- "E_x"
#   E[2, 2, 2, 2] <- "E_y"
#   fields <- prepare_graph_fields(graph, E = E,
#                                 parameter_values = c(E_x = 5, E_y = 8))
#
# Formulas are kept as text. Supply a numeric start value for each custom
# symbol. The supported formula syntax is arithmetic (+, -, *, /, ^),
# parentheses, sqrt, exp, log, sin, cos, tan and tanh. Functions that define
# spatial fields receive X in the original input coordinates. The node
# argument is the normalized model node (its u and v use retained axes).
# If the original tensor is supplied after axis reduction, restricting all
# four indices evaluates the material law at zero omitted strain and
# retains its in-plane stresses (no plane-stress condensation).
#
# Mark active edges with edge$properties$active = TRUE. Set
# edge$properties$tension to a number, a formula or a function
# (X_from, X_to, edge) returning either. The fallback is the shared
# 'tension' argument. The force assembly uses the reference direction:
# +direction * tension at 'from', and the opposite at 'to', scaled by
# the common pulse from fields.R.


graph_isotropic_tensor <- function(dimension, lambda, mu) {
  if (is.numeric(lambda) && !is.complex(lambda) &&
      is.numeric(mu) && !is.complex(mu)) {
    return(isotropic_tensor(dimension, lambda, mu))
  }

  lambda <- graph_field_text(lambda, "lambda", dimensions = NULL)
  mu <- graph_field_text(mu, "mu", dimensions = NULL)
  trace_basis <- isotropic_tensor(dimension, 1, 0)
  shear_basis <- isotropic_tensor(dimension, 0, 1)
  result <- array("0", dim(trace_basis))

  for (i in which(trace_basis != 0 | shear_basis != 0)) {
    terms <- character()
    if (trace_basis[i] != 0) {
      terms <- paste0("(", lambda, ")")
    }
    if (shear_basis[i] != 0) {
      terms <- c(terms, paste0(shear_basis[i], " * (", mu, ")"))
    }
    result[i] <- paste(terms, collapse = " + ")
  }

  result
}


prepare_graph_fields <- function(
    graph,
    E = NULL,
    D = NULL,
    rho = "rho",
    kappa = "kappa",
    tension = "active_tension",
    parameter_values = numeric(),
    pacing = list()
) {
  if (!inherits(graph, "model_graph")) {
    stop("graph must be a model_graph.", call. = FALSE)
  }
  if (is.list(parameter_values) && !is.data.frame(parameter_values)) {
    graph_check_named_list(parameter_values, "parameter_values")
    parameter_values <- vapply(parameter_values, function(value) {
      check_scalar(value, "parameter_values entry")
      value
    }, numeric(1))
  }
  if (!is.numeric(parameter_values) || is.complex(parameter_values) ||
      !is.null(dim(parameter_values)) ||
      any(!is.finite(parameter_values)) ||
      (length(parameter_values) > 0L &&
       (is.null(names(parameter_values)) || anyNA(names(parameter_values)) ||
        any(!nzchar(names(parameter_values))) || anyDuplicated(names(parameter_values))))) {
    stop("parameter_values must contain named finite numeric scalars.", call. = FALSE)
  }

  defaults <- c(lambda_E = 1, mu_E = 1, lambda_D = 1, mu_D = 1,
                rho = 1, kappa = 0.05, active_tension = 1)
  if (length(parameter_values) > 0L) {
    defaults[names(parameter_values)] <- parameter_values
  }

  d <- graph$dimension
  tensor_dimensions <- rep.int(d, 4L)
  input_geometry <- graph$input_geometry
  input_X <- if (is.null(input_geometry)) graph$prepared$reference_position else input_geometry$reference
  restrict_tensor <- function(value) {
    if (ncol(input_X) != d && identical(dim(value), rep.int(ncol(input_X), 4L))) {
      k <- input_geometry$retained
      return(value[k, k, k, k, drop = FALSE])
    }
    value
  }
  if (is.null(E)) E <- graph_isotropic_tensor(d, "lambda_E", "mu_E")
  if (is.null(D)) D <- graph_isotropic_tensor(d, "lambda_D", "mu_D")

  ids <- names(graph$nodes)
  elasticity <- viscosity <- setNames(vector("list", length(ids)), ids)
  mass <- restoring <- setNames(character(length(ids)), ids)
  volume <- vapply(graph$nodes, function(node) {
    graph_get(node$properties, "volume", 1)
  }, numeric(1))

  for (id in ids) {
    node <- graph$nodes[[id]]
    label <- paste0("Node '", id, "'")
    at_node <- function(name, field) {
      value <- graph_get(node$properties, name, field)
      if (is.function(value)) value(input_X[id, ], node) else value
    }

    elasticity[[id]] <- graph_field_text(restrict_tensor(at_node("E", E)), paste(label, "E"), tensor_dimensions)
    viscosity[[id]] <- graph_field_text(restrict_tensor(at_node("D", D)), paste(label, "D"), tensor_dimensions)
    restoring[[id]] <- graph_field_scalar(at_node("kappa", kappa), paste(label, "kappa"))
    explicit_mass <- graph_get(node$properties, "mass")
    if (is.null(explicit_mass)) {
      density <- graph_field_scalar(at_node("rho", rho), paste(label, "rho"), positive = TRUE)
      volume_text <- graph_field_text(volume[[id]], paste(label, "volume"), dimensions = NULL)
      mass[[id]] <- paste0(volume_text, " * (", density, ")")
    } else {
      mass[[id]] <- graph_field_scalar(explicit_mass, paste(label, "mass"), positive = TRUE)
    }
  }

  active_edges <- list()
  X <- input_X
  for (id in names(graph$edges)) {
    edge <- graph$edges[[id]]
    label <- paste0("Edge '", id, "'")
    active <- graph_get(edge$properties, "active", FALSE)
    if (!is.logical(active) || length(active) != 1L || !is.null(dim(active)) || is.na(active)) {
      stop(label, " needs a TRUE or FALSE active flag.", call. = FALSE)
    }
    if (!active) {
      next
    }
    peak <- graph_get(edge$properties, "tension", tension)
    if (is.function(peak)) {
      peak <- peak(X[edge$from, ], X[edge$to, ], edge)
    }
    active_edges[[id]] <- list(
      from = edge$from,
      to = edge$to,
      direction = graph$prepared$edge_direction[id, ],
      tension = graph_field_scalar(peak, paste(label, "tension"))
    )
  }

  # Collect symbols from the actual fields so overwritten defaults and inactive
  # edges do not introduce parameters into the later ODE model.
  expressions <- unique(c(
    unlist(elasticity, use.names = FALSE),
    unlist(viscosity, use.names = FALSE),
    unname(restoring), unname(mass),
    vapply(active_edges, function(edge) edge$tension, character(1))
  ))
  symbols <- unique(unlist(lapply(expressions, graph_field_symbols), use.names = FALSE))
  missing <- setdiff(symbols, names(defaults))
  if (length(missing) > 0L) {
    stop("Missing start values in parameter_values for ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }

  structure(list(
    E = elasticity,
    D = viscosity,
    mass = mass,
    volume = volume,
    kappa = restoring,
    active_edges = active_edges,
    parameter_values = defaults[as.character(symbols)],
    pacing = list(symbol = "pace_input", parameters = as.list(pacing_parameters(pacing)))
  ), class = "graph_fields")
}


graph_field_text <- function(value, label, dimensions) {
  if (!identical(dim(value), dimensions) ||
      (is.null(dimensions) && length(value) != 1L)) {
    expected <- if (is.null(dimensions)) "one scalar" else paste(dimensions, collapse = " x ")
    stop(label, " needs ", expected, ".", call. = FALSE)
  }

  if (is.numeric(value) && !is.complex(value) && all(is.finite(value))) {
    text <- trimws(formatC(as.numeric(value), format = "g", digits = 17L, decimal.mark = "."))
  } else if (is.character(value) && !anyNA(value) && all(nzchar(trimws(value)))) {
    text <- trimws(as.character(value))
  } else {
    stop(label, " needs finite numbers or scalar formulas.", call. = FALSE)
  }

  if (is.null(dimensions)) text else array(text, dimensions, dimnames(value))
}


graph_field_scalar <- function(value, label, positive = FALSE) {
  text <- graph_field_text(value, label, dimensions = NULL)
  literal <- suppressWarnings(as.numeric(text))
  if (!is.na(literal) && (literal < 0 || (positive && literal == 0))) {
    qualifier <- if (positive) "positive" else "nonnegative"
    stop(label, " must be ", qualifier, ".", call. = FALSE)
  }
  text
}


graph_field_symbols <- function(text) {
  invalid <- function() {
    stop("Unsupported coefficient formula: ", text, ".", call. = FALSE)
  }
  # The formula is embedded verbatim later, so reject comments and quoted names.
  if (grepl("[#`]", text)) {
    invalid()
  }
  # Parse each distinct formula once and inspect its tree without evaluating it.
  expression <- tryCatch(str2lang(text), error = function(err) invalid())
  unary <- c("(", "sqrt", "exp", "log", "sin", "cos", "tan", "tanh")
  binary <- c("*", "/", "^")
  reserved <- c("t", "time", "pace_input", "pi", unary, binary)

  check <- function(part) {
    if (is.numeric(part) && !is.complex(part) && length(part) == 1L && is.finite(part)) {
      return(character())
    }
    if (is.name(part)) {
      name <- as.character(part)
      if (!grepl("^[A-Za-z][A-Za-z0-9_]*$", name) || name %in% reserved) {
        invalid()
      }
      return(name)
    }
    if (!is.call(part) || !is.name(part[[1L]])) {
      invalid()
    }

    operator <- as.character(part[[1L]])
    arguments <- as.list(part)[-1L]
    arity <- length(arguments)
    valid <- (operator %in% unary && arity == 1L) ||
      (operator %in% binary && arity == 2L) ||
      (operator %in% c("+", "-") && arity %in% 1:2)
    if (!valid || !is.null(names(arguments))) {
      invalid()
    }

    unlist(lapply(arguments, check), use.names = FALSE)
  }

  check(expression)
}
