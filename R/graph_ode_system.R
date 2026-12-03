# R/graph_ode_system.R
#
# Source after graph_conditions.R, graph_discretization.R, graph_fields.R
# and graph_forces.R, with graph_geometry.R and fields.R already loaded.
#
#   fields <- prepare_graph_fields(graph)
#   model <- build_graph_ode_system(graph, fields = fields)
#   rhs <- setNames(model$system$rhs, model$system$state)
#
# Each RHS is a scalar formula in the dynamic states, named parameters
# and (when used) the common pacing input. Positions, displacement and
# velocity are formulas on all nodes, including constrained nodes.
#
# Independently moving components use u' = v and v' = force / mass.
# Fixed components are substituted as constants before building forces.
# A moving planar rigid group uses an angle and angular velocity, with
# two additional position and velocity components if the group is free.
# For a pinned group the origin stays at its anchor.


build_graph_ode_system <- function(
    graph,
    operators = build_graph_operators(graph),
    fields = prepare_graph_fields(graph),
    conditions = prepare_graph_conditions(graph)
) {
  if (!inherits(graph, "model_graph")) {
    stop("graph must be a model_graph.", call. = FALSE)
  }

  X <- graph$prepared$reference_position
  ids <- rownames(X)
  axes <- colnames(X)
  if (!inherits(operators, "graph_operators") ||
      !identical(operators$node_ids, ids) || !identical(operators$axes, axes) ||
      !inherits(fields, "graph_fields") || !setequal(names(fields$mass), ids)) {
    stop("Use operators and fields prepared for this graph.", call. = FALSE)
  }
  fixed <- conditions$fixed$mask
  fixed_values <- conditions$fixed$displacement
  independent <- conditions$independent
  if (!identical(dimnames(fixed), dimnames(X)) ||
      !identical(dimnames(fixed_values), dimnames(X)) ||
      !identical(dimnames(independent), dimnames(X)) ||
      !identical(names(conditions$rigid_group_of), ids)) {
    stop("Use conditions prepared for this graph.", call. = FALSE)
  }

  u_symbols <- outer(seq_along(ids), axes, function(i, axis) paste("u", i, axis, sep = "_"))
  v_symbols <- outer(seq_along(ids), axes, function(i, axis) paste("v", i, axis, sep = "_"))
  initial_values <- c(
    setNames(graph$prepared$initial_states$u$values[independent], u_symbols[independent]),
    setNames(graph$prepared$initial_states$v$values[independent], v_symbols[independent])
  )

  displacement <- velocity <- positions <- matrix(
    "0", nrow(X), ncol(X), dimnames = dimnames(X)
  )
  displacement[independent] <- u_symbols[independent]
  velocity[independent] <- v_symbols[independent]
  displacement[fixed] <- graph_ode_number(fixed_values[fixed])
  positions[independent] <- vapply(which(independent), function(i) {
    graph_ode_sum(c(graph_ode_number(X[i]), displacement[i]))
  }, character(1L))
  positions[fixed] <- graph_ode_number(X[fixed] + fixed_values[fixed])

  moving_groups <- list()
  for (i in seq_along(conditions$rigid_groups)) {
    group_id <- names(conditions$rigid_groups)[i]
    group <- conditions$rigid_groups[[i]]
    if (group$mode == "fixed") {
      next
    }
    members <- group$nodes
    theta <- paste0("theta_", i)
    omega <- paste0("omega_", i)
    initial_values[c(theta, omega)] <- c(group$initial$angle, group$initial$angular_velocity)

    center <- graph_ode_number(group$initial$center)
    speed <- c("0", "0")
    if (group$mode == "free") {
      center <- paste("center", i, axes, sep = "_")
      speed <- paste("speed", i, axes, sep = "_")
      initial_values[c(center, speed)] <- c(group$initial$center, group$initial$velocity)
    }

    offsets <- group$reference_offsets[members, axes, drop = FALSE]
    rotated <- matrix("0", nrow(offsets), 2L, dimnames = dimnames(offsets))
    for (id in members) {
      r <- graph_ode_rotate(graph_ode_number(offsets[id, ]), theta)
      rotated[id, ] <- r
      tangential <- c(graph_force_dot("-1", r[2L]), r[1L])
      for (a in seq_along(axes)) {
        positions[id, a] <- graph_ode_sum(c(center[a], r[a]))
        displacement[id, a] <- graph_ode_difference(
          positions[id, a], graph_ode_number(X[id, a])
        )
        velocity[id, a] <- graph_force_dot(c("1", omega), c(speed[a], tangential[a]))
      }
    }

    moving_groups[[group_id]] <- list(
      mode = group$mode,
      nodes = members,
      offsets = offsets,
      rotated = rotated,
      theta = theta,
      omega = omega,
      center = center,
      speed = speed
    )
  }

  states <- as.character(names(initial_values))
  collisions <- intersect(states, c(names(fields$parameter_values), fields$pacing$symbol))
  if (length(collisions) > 0L) {
    stop("Rename parameters that overlap with ODE states: ",
         paste(collisions, collapse = ", "), ".", call. = FALSE)
  }

  force <- build_graph_forces(operators, fields, displacement, velocity)
  rhs <- setNames(rep(NA_character_, length(states)), states)
  rhs[u_symbols[independent]] <- v_symbols[independent]
  mass_at_dof <- rep(unname(fields$mass[ids]), times = length(axes))
  rhs[v_symbols[independent]] <- vapply(which(independent), function(i) {
    graph_ode_ratio(force$total[i], mass_at_dof[i])
  }, character(1L))

  for (group in moving_groups) {
    members <- group$nodes
    acceleration <- graph_rigid_acceleration(
      group, force$total[members, axes, drop = FALSE], unname(fields$mass[members])
    )
    rhs[group$theta] <- group$omega
    rhs[group$omega] <- acceleration$angular
    if (group$mode == "free") {
      rhs[group$center] <- group$speed
      rhs[group$speed] <- acceleration$translation
    }
  }

  if (anyNA(rhs)) {
    stop("Every dynamic state needs an ODE.", call. = FALSE)
  }
  variables <- all.vars(parse(text = unname(rhs), keep.source = FALSE))
  forcings <- intersect(fields$pacing$symbol, variables)
  coefficients <- setdiff(variables, c(states, forcings))
  missing <- setdiff(coefficients, names(fields$parameter_values))
  if (length(missing) > 0L) {
    stop("Missing numerical start values for ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }

  structure(list(
    system = data.frame(state = states, rhs = unname(rhs), stringsAsFactors = FALSE),
    initial_values = initial_values,
    parameter_values = fields$parameter_values[coefficients],
    forcings = forcings,
    pacing = fields$pacing,
    positions = positions,
    displacement = displacement,
    velocity = velocity,
    forces = force,
    fixed = conditions$fixed,
    rigid_group_of = conditions$rigid_group_of
  ), class = "graph_ode_system")
}


graph_rigid_acceleration <- function(group, force, masses) {
  offsets <- group$offsets
  lever <- group$rotated

  if (group$mode == "free") {
    # The kinematic origin chosen in graph_conditions.R may differ from
    # the center of mass when masses depend on fitted parameters.
    total_mass <- graph_ode_sum(masses)
    center_offset <- vapply(1:2, function(a) {
      graph_ode_ratio(graph_force_dot(masses, graph_ode_number(offsets[, a])), total_mass)
    }, character(1L))
    rotated_center_offset <- graph_ode_rotate(center_offset, group$theta)
    for (a in 1:2) {
      lever[, a] <- vapply(lever[, a], graph_ode_difference, character(1L),
                           b = rotated_center_offset[a], USE.NAMES = FALSE)
    }

    # Take the moment of inertia about the center of mass in the
    # reference coordinates. It is invariant under planar rotation.
    radius_squared <- vapply(seq_len(nrow(offsets)), function(i) {
      offset <- graph_ode_number(offsets[i, ])
      centered <- c(
        graph_ode_difference(offset[1L], center_offset[1L]),
        graph_ode_difference(offset[2L], center_offset[2L])
      )
      graph_ode_sum(paste0("(", centered, ")^2"))
    }, character(1L))
  } else {
    # For a pin, the kinematic origin and the torque center coincide.
    radius_squared <- graph_ode_number(rowSums(offsets^2))
  }

  inertia <- graph_force_dot(masses, radius_squared)
  torque <- vapply(seq_len(nrow(force)), function(i) {
    graph_force_dot(
      c(lever[i, 1L], graph_force_dot("-1", lever[i, 2L])),
      c(force[i, 2L], force[i, 1L])
    )
  }, character(1L))
  angular <- graph_ode_ratio(graph_ode_sum(torque), inertia)

  translation <- c("0", "0")
  if (group$mode == "free") {
    # Acceleration of the origin = acceleration of the center of mass
    # minus alpha J r_bar plus omega^2 r_bar.
    minus_J_offset <- c(
      rotated_center_offset[2L],
      graph_force_dot("-1", rotated_center_offset[1L])
    )
    omega_squared <- paste0("(", group$omega, ")^2")
    for (a in 1:2) {
      translation[a] <- graph_ode_sum(c(
        graph_ode_ratio(graph_ode_sum(force[, a]), total_mass),
        graph_force_dot(angular, minus_J_offset[a]),
        graph_force_dot(omega_squared, rotated_center_offset[a])
      ))
    }
  }

  list(angular = angular, translation = translation)
}


graph_ode_rotate <- function(offset, angle) {
  cosine <- paste0("cos(", angle, ")")
  sine <- paste0("sin(", angle, ")")
  c(
    graph_force_dot(c(cosine, paste0("-", sine)), offset),
    graph_force_dot(c(sine, cosine), offset)
  )
}


graph_ode_sum <- function(terms) {
  graph_force_dot(rep("1", length(terms)), terms)
}


graph_ode_difference <- function(a, b) {
  graph_force_dot(c("1", "-1"), c(a, b))
}


graph_ode_ratio <- function(a, b) {
  if (a == "0" || b == "1") a else paste0("(", a, ") / (", b, ")")
}


graph_ode_number <- function(values) {
  vapply(as.numeric(values), graph_field_text, character(1L),
         label = "Geometry", dimensions = NULL, USE.NAMES = FALSE)
}
