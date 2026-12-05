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
# In 1D a free group translates. Spatial groups use center-of-mass
# translation when free and rigid-body angular momentum balance about
# the center, fixed pivot or hinge. See graph_conditions.R for support modes.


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
    if (length(axes) != 2L) {
      body <- graph_make_rigid_body(group, i, unname(fields$mass[members]), X[members, , drop = FALSE])
      positions[members, ] <- body$positions
      displacement[members, ] <- body$displacement
      velocity[members, ] <- body$velocity
      initial_values <- c(initial_values, body$initial_values)
      moving_groups[[group_id]] <- body
      next
    }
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
    if (length(axes) != 2L) {
      body_rhs <- graph_rigid_body_rhs(group, force$total[members, , drop = FALSE])
      rhs[names(body_rhs)] <- body_rhs
      next
    }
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

# Scalar formula operations for the small rigid-body matrices. Resolve constant
# geometry at construction, retaining dependence on fitted mass parameters.
graph_body_dot <- function(a, b) {
  keep <- a != "0" & b != "0"
  a <- a[keep]
  b <- b[keep]
  aa <- suppressWarnings(as.numeric(a))
  bb <- suppressWarnings(as.numeric(b))
  literal <- !is.na(aa) & !is.na(bb)
  constant <- sum(aa[literal] * bb[literal])
  formula <- graph_force_dot(a[!literal], b[!literal])
  if (constant == 0) return(formula)
  graph_ode_sum(c(graph_ode_number(constant), formula))
}

graph_body_cross <- function(a, b) {
  j <- c(2L, 3L, 1L)
  k <- c(3L, 1L, 2L)
  vapply(1:3, function(i) {
    graph_ode_difference(graph_body_dot(a[j[i]], b[k[i]]), graph_body_dot(a[k[i]], b[j[i]]))
  }, character(1))
}

graph_body_matvec <- function(A, b) apply(A, 1L, graph_body_dot, b = b)

# Point masses may share a fitted density with known volume factors. Factor
# it out so their center and normalized inertia then remain purely numeric.
graph_body_mass_weights <- function(mass) {
  numeric_mass <- suppressWarnings(as.numeric(mass))
  if (all(is.finite(numeric_mass))) return(list(weights = numeric_mass, scale = "1"))
  if (length(unique(mass)) == 1L) return(list(weights = rep(1, length(mass)), scale = mass[1L]))
  parts <- regmatches(mass, regexec("^([0-9.eE+-]+) \\* \\((.+)\\)$", mass))
  if (all(lengths(parts) == 3L)) {
    density <- vapply(parts, `[[`, character(1), 3L)
    if (length(unique(density)) == 1L) {
      return(list(weights = as.numeric(vapply(parts, `[[`, character(1), 2L)),
                  scale = density[1L]))
    }
  }
  list(weights = mass, scale = "1")
}

# Invert a symmetric body-frame inertia (one, two or three observable rotations).
# Numeric geometry is solved once. Symbolic masses use the symmetric adjugate.
graph_body_inverse_inertia <- function(I) {
  n <- nrow(I)
  values <- suppressWarnings(as.numeric(I))
  if (all(is.finite(values))) {
    return(matrix(graph_ode_number(solve(matrix(values, n, n))), n, n))
  }
  if (n == 1L) return(matrix(graph_ode_ratio("1", I[1]), 1L))
  adj <- matrix("0", n, n)
  for (i in seq_len(n)) for (j in i:n) {
    sub <- I[-i, -j, drop = FALSE]
    minor <- if (n == 2L) sub[1L] else graph_ode_difference(
      graph_body_dot(sub[1,1], sub[2,2]), graph_body_dot(sub[1,2], sub[2,1]))
    adj[i,j] <- adj[j,i] <- if ((i+j) %% 2L) graph_force_dot("-1", minor) else minor
  }
  determinant <- graph_body_dot(I[1L, ], adj[, 1L])
  matrix(vapply(adj, graph_ode_ratio, character(1), b = determinant), n, n)
}

graph_body_rotation <- function(id, axes, angular, body_rate) {
  if (ncol(axes) == 1L) {
    angle <- paste0("theta_", id)
    a <- axes[,1L]
    K <- apply(diag(3L), 2L, function(v) graph_cross3(a, v))
    R <- matrix("0", 3, 3)
    for (i in 1:3) for (j in 1:3) {
      # Rodrigues rotation about the line of fixed points.
      R[i,j] <- graph_body_dot(graph_ode_number(c(a[i]*a[j], (i==j)-a[i]*a[j], K[i,j])),
                         c("1", paste0("cos(",angle,")"), paste0("sin(",angle,")")))
    }
    return(list(R = R, initial = setNames(0, angle), rhs = setNames(angular[1L], angle)))
  }

  # Directors are columns of the relative rotation. Integrating R' = R [w]_x
  # from the identity is nonsingular and keeps shared orientation components
  # short in the compiled nodal stress/force formulas.
  R <- outer(1:3, 1:3, function(i,j) paste("rot", id, i, j, sep = "_"))
  rhs <- sapply(1:3, function(j) {
    axis <- as.character(as.integer(1:3 == j))
    graph_body_matvec(R, graph_body_cross(body_rate, axis))
  })
  list(R = R, initial = setNames(as.numeric(diag(3)), as.vector(R)),
       rhs = setNames(as.vector(rhs), as.vector(R)))
}

graph_make_rigid_body <- function(group, id, masses, X) {
  axes <- colnames(X)
  d <- ncol(X)
  n <- nrow(X)
  free <- group$mode == "free"
  offsets <- group$body_offsets
  factors <- graph_body_mass_weights(masses)
  weights <- factors$weights
  numeric_weights <- is.numeric(weights)
  w <- if (numeric_weights) graph_ode_number(weights) else weights
  wsum <- graph_body_dot(rep("1", n), w)
  total_mass <- graph_body_dot(factors$scale, wsum)
  weighted_mean <- function(values) {
    if (numeric_weights) return(graph_ode_number(weighted.mean(values, weights)))
    graph_ode_ratio(graph_body_dot(w, graph_ode_number(values)), wsum)
  }

  rbar <- rep("0", d)
  translation <- group$initial$center
  center <- graph_ode_number(translation)
  center_speed <- rep("0", d)
  initial <- setNames(numeric(0), character(0))
  kinematics <- setNames(character(0), character(0))
  speed_change <- character()
  if (free) {
    if (length(unique(weights)) != 1L) rbar <- apply(offsets, 2L, weighted_mean)
    shift <- paste("shift", id, axes, sep = "_")
    speed_change <- paste("delta_v", id, axes, sep = "_")
    initial[c(shift, speed_change)] <- 0
    v0 <- apply(group$initial$nodal_velocity, 2L, weighted_mean)
    center_speed <- vapply(seq_len(d), function(i) graph_ode_sum(c(v0[i], speed_change[i])), character(1))
    kinematics[shift] <- center_speed
    center <- vapply(seq_len(d), function(i) graph_ode_sum(c(center[i], rbar[i], shift[i])), character(1))
  }

  U <- group$angular_axes
  k <- ncol(U)
  omega <- rep("0", d)
  R <- matrix("1", 1, 1)
  angular <- character()
  if (d == 3L) {
    angular <- paste("spin", id, seq_len(k), sep = "_")
    initial[angular] <- group$initial$angular_speed
    omega <- graph_body_matvec(matrix(graph_ode_number(U), d, k), angular)
    orientation <- graph_body_rotation(id, U, angular, omega)
    R <- orientation$R
    initial <- c(initial, orientation$initial)
    kinematics <- c(kinematics, orientation$rhs)
  }

  position <- displacement <- velocity <- matrix("0", n, d, dimnames = dimnames(X))
  levers <- matrix("0", n, d)
  if (numeric_weights) {
    numeric_levers <- sweep(offsets, 2L, as.numeric(rbar), "-")
    levers[] <- graph_ode_number(numeric_levers)
  } else {
    for (a in seq_len(d)) levers[,a] <- vapply(graph_ode_number(offsets[,a]), graph_ode_difference,
                                               character(1), b = rbar[a], USE.NAMES = FALSE)
  }
  for (i in seq_len(n)) {
    r <- levers[i,]
    rotated <- graph_body_matvec(R, r)
    tangent <- if (d == 3L) graph_body_matvec(R, graph_body_cross(omega, r)) else "0"
    for (a in seq_len(d)) {
      position[i,a] <- graph_ode_sum(c(center[a], rotated[a]))
      displacement[i,a] <- graph_ode_difference(position[i,a], graph_ode_number(X[i,a]))
      velocity[i,a] <- graph_ode_sum(c(center_speed[a], tangent[a]))
    }
  }

  inverse <- gyro <- NULL
  if (d == 3L) {
    # I_ab = sum_i m_i (U_a x r_i) . (U_b x r_i). Use the normalized
    # masses here and divide external torques by their common scale below.
    inertia <- matrix("0", k, k)
    for (a in seq_len(k)) for (b in a:k) {
      entries <- vapply(seq_len(n), function(i) {
        if (numeric_weights) return(graph_ode_number(sum(
          graph_cross3(U[,a], numeric_levers[i,]) * graph_cross3(U[,b], numeric_levers[i,]))))
        graph_body_dot(graph_body_cross(graph_ode_number(U[,a]), levers[i,]),
                 graph_body_cross(graph_ode_number(U[,b]), levers[i,]))
      }, character(1))
      inertia[a,b] <- inertia[b,a] <- graph_body_dot(w, entries)
    }
    inverse <- graph_body_inverse_inertia(inertia)
    # A hinge has no gyroscopic torque along its axis. A collinear free
    # body has equal transverse inertias and no observable axial spin.
    gyro <- if (k == 3L) graph_body_cross(omega, graph_body_matvec(inertia, angular)) else rep("0", k)
  }
  list(nodes = group$nodes, positions = position, displacement = displacement,
       velocity = velocity, initial_values = initial, kinematics = kinematics,
       speed_change = speed_change, total_mass = total_mass, mass_scale = factors$scale,
       angular = angular, axes = U, rotation = R, levers = levers, inverse = inverse, gyro = gyro)
}

graph_rigid_body_rhs <- function(body, forces) {
  rhs <- body$kinematics
  if (length(body$speed_change)) {
    rhs[body$speed_change] <- apply(forces, 2L, function(f) graph_ode_ratio(graph_ode_sum(f), body$total_mass))
  }
  k <- length(body$angular)
  if (k) {
    # Form each mobility row before multiplying by the (much longer) nodal
    # force expressions. Each force component occurs only once per row.
    for (a in seq_len(k)) {
      direction <- graph_body_matvec(matrix(graph_ode_number(body$axes), 3L, k), body$inverse[a, ])
      contributions <- vapply(seq_len(nrow(forces)), function(i) {
        tangent <- graph_body_cross(direction, body$levers[i, ])
        graph_body_dot(graph_body_matvec(body$rotation, tangent), forces[i, ])
      }, character(1))
      rhs[body$angular[a]] <- graph_ode_difference(
        graph_ode_ratio(graph_ode_sum(contributions), body$mass_scale),
        graph_body_dot(body$inverse[a, ], body$gyro))
    }
  }
  rhs
}
