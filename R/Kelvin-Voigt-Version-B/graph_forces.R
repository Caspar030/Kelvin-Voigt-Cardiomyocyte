# R/graph_forces.R
#
# Source after graph_discretization.R and graph_fields.R.
#
#   operators <- build_graph_operators(graph)
#   fields <- prepare_graph_fields(graph)
#   forces <- build_graph_forces(operators, fields)
#   forces$total["a", "x"]
#
# Force terms are character matrices with rows in node order and columns
# in axis order. Every term is a nodal force, including at supported nodes.
#
# Displacement and velocity can be supplied as node-by-axis matrices of
# scalar formulas or numeric values. Named dimensions are aligned to the
# operators. The default matrices have symbols such as u_1_x and v_1_x,
# with node indices following operators$node_ids.
#
# Nodal degrees of freedom are ordered by node, then by component.
# At each node, strains and stresses use R's column-major tensor order.
#
#   internal  = -B^T W (E : (B u) + D : (B v))
#   restoring = -volume * kappa * u
#   active    = equal and opposite edge pulls times the pacing symbol
#
# W repeats each nodal volume for all stress components. E and D are the
# full local fourth-order arrays in the same tensor order, independently at
# every node. The active pulls act along the edge's reference direction.


build_graph_forces <- function(
    operators,
    fields,
    displacement = NULL,
    velocity = NULL
) {
  if (!inherits(operators, "graph_operators")) {
    stop("operators must come from build_graph_operators().", call. = FALSE)
  }
  if (!inherits(fields, "graph_fields")) {
    stop("fields must come from prepare_graph_fields().", call. = FALSE)
  }
  
  ids <- operators$node_ids
  axes <- operators$axes
  n <- length(ids)
  d <- length(axes)
  ndof <- n * d
  tensor_size <- d * d
  tensor_dimensions <- rep.int(d, 4L)
  has_nodes <- vapply(fields[c("E", "D", "volume", "kappa")], function(field) {
    setequal(names(field), ids)
  }, logical(1))
  has_tensor_shape <- vapply(c(fields$E, fields$D), function(tensor) {
    identical(dim(tensor), tensor_dimensions)
  }, logical(1))
  if (!all(has_nodes) || !all(has_tensor_shape)) {
    stop("Use fields and operators from the same graph.", call. = FALSE)
  }
  
  state_dimensions <- c(n, d)
  state_names <- list(ids, axes)
  state_matrix <- function(values, prefix, label) {
    if (is.null(values)) {
      values <- outer(seq_len(n), axes, function(i, axis) paste(prefix, i, axis, sep = "_"))
      collisions <- intersect(as.vector(values), names(fields$parameter_values))
      if (length(collisions) > 0L) {
        stop(label, " symbols overlap with material parameters: ",
             paste(collisions, collapse = ", "), ".", call. = FALSE)
      }
      dimnames(values) <- state_names
      return(values)
    }
    
    values <- graph_field_text(values, label, state_dimensions)
    row_labels <- rownames(values)
    col_labels <- colnames(values)
    if (is.null(row_labels)) row_labels <- ids
    if (is.null(col_labels)) col_labels <- axes
    if (!setequal(row_labels, ids) || !setequal(col_labels, axes)) {
      stop(label, " names must match the node IDs and axes.", call. = FALSE)
    }
    dimnames(values) <- list(row_labels, col_labels)
    values[ids, axes, drop = FALSE]
  }
  
  displacement <- state_matrix(displacement, "u", "Displacement")
  velocity <- state_matrix(velocity, "v", "Velocity")
  u <- as.vector(t(displacement))
  v <- as.vector(t(velocity))
  
  # Traverse B by strain row for B u and B v, then by degree of freedom
  # for B^T W stress. Keep the geometric coefficients numeric until
  # they are inserted into a formula.
  B <- methods::as(operators$B, "generalMatrix")
  triplets <- methods::as(B, "TsparseMatrix")
  nonzero <- triplets@x != 0
  # The Matrix slots use zero-based indices, whereas R subsets from one.
  entries <- data.frame(
    i = triplets@i[nonzero] + 1L,
    j = triplets@j[nonzero] + 1L,
    x = triplets@x[nonzero]
  )
  rows <- split(seq_len(nrow(entries)), factor(entries$i, levels = seq_len(n * tensor_size)))
  columns <- split(seq_len(nrow(entries)), factor(entries$j, levels = seq_len(ndof)))
  
  number <- function(value) {
    if (any(!is.finite(value))) {
      stop("Computed force coefficients must be finite.", call. = FALSE)
    }
    trimws(formatC(value, digits = 17L, format = "g", decimal.mark = "."))
  }
  
  weights <- number(entries$x)
  apply_B <- function(state) {
    vapply(rows, function(k) {
      graph_force_dot(weights[k], state[entries$j[k]])
    }, character(1L), USE.NAMES = FALSE)
  }
  strain <- apply_B(u)
  strain_rate <- apply_B(v)
  
  stress <- character(n * tensor_size)
  for (i in seq_along(ids)) {
    id <- ids[i]
    index <- (i - 1L) * tensor_size + seq_len(tensor_size)
    E <- matrix(fields$E[[id]], nrow = tensor_size, ncol = tensor_size)
    D <- matrix(fields$D[[id]], nrow = tensor_size, ncol = tensor_size)
    nodal_kinematics <- c(strain[index], strain_rate[index])
    
    stress[index] <- vapply(seq_len(tensor_size), function(component) {
      graph_force_dot(c(E[component, ], D[component, ]), nodal_kinematics)
    }, character(1L))
  }
  
  volume <- unname(fields$volume[ids])
  stress_volume <- rep(volume, each = tensor_size)
  internal_weights <- number(-entries$x * stress_volume[entries$i])
  internal <- vapply(columns, function(k) {
    graph_force_dot(internal_weights[k], stress[entries$i[k]])
  }, character(1L), USE.NAMES = FALSE)
  
  restoring_amplitude <- vapply(seq_len(n), function(i) {
    graph_force_dot(number(-volume[i]), fields$kappa[[ids[i]]])
  }, character(1L))
  restoring_amplitude <- rep(restoring_amplitude, each = d)
  restoring <- vapply(seq_len(ndof), function(i) {
    graph_force_dot(restoring_amplitude[i], u[i])
  }, character(1L))
  
  edge_terms <- vector("list", ndof)
  for (edge in fields$active_edges) {
    ends <- match(c(edge$from, edge$to), ids)
    direction <- edge$direction
    if (anyNA(ends) || length(direction) != d) {
      stop("Active edge geometry does not match the graph operators.", call. = FALSE)
    }
    direction_text <- number(direction)
    for (axis in which(direction != 0)) {
      from <- (ends[1L] - 1L) * d + axis
      to <- (ends[2L] - 1L) * d + axis
      pull <- graph_force_dot(direction_text[axis], edge$tension)
      edge_terms[[from]] <- c(edge_terms[[from]], pull)
      edge_terms[[to]] <- c(edge_terms[[to]], graph_force_dot("-1", pull))
    }
  }
  active <- vapply(edge_terms, function(terms) {
    peak <- graph_force_dot(rep("1", length(terms)), terms)
    graph_force_dot(fields$pacing$symbol, peak)
  }, character(1L))
  
  total <- vapply(seq_len(ndof), function(i) {
    graph_force_dot(rep("1", 3L), c(internal[i], restoring[i], active[i]))
  }, character(1L))
  
  nodal_matrix <- function(values) {
    matrix(values, nrow = n, ncol = d, byrow = TRUE, dimnames = state_names)
  }
  
  structure(list(
    displacement = displacement,
    velocity = velocity,
    internal = nodal_matrix(internal),
    restoring = nodal_matrix(restoring),
    active = nodal_matrix(active),
    total = nodal_matrix(total)
  ), class = "graph_forces")
}


# Build a scalar product as a formula. Parenthesize compound factors and
# omit literal zero terms before assembling higher-level expressions.
graph_force_dot <- function(weights, values) {
  keep <- weights != "0" & values != "0"
  if (!any(keep)) {
    return("0")
  }
  weights <- weights[keep]
  values <- values[keep]
  terms <- paste0("(", weights, ") * (", values, ")")
  unit_weight <- weights == "1"
  unit_value <- values == "1"
  negative_unit <- weights == "-1" & !unit_value
  terms[unit_weight] <- values[unit_weight]
  terms[unit_value] <- weights[unit_value]
  if (any(negative_unit)) {
    terms[negative_unit] <- paste0("-(", values[negative_unit], ")")
  }
  paste(terms, collapse = " + ")
}
