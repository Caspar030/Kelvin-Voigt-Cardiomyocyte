# R/graph_conditions.R
#
# Requires graph_geometry.R.
#
# A node is free by default. node$fixed = TRUE fixes all its components
# at the initial position X + u(0). For selected components or an explicit
# displacement, use:
#
#   node$conditions <- list(
#     list(type = "fixed", components = "x", value = 0)
#   )
#
# Omitting components selects all axes. Omitting value uses u(0).
#
# In 2D, assign a common node$rigid_group ID to at least two nodes, or
# pass rigid_groups = list(patch = list(nodes = c("a", "b"))) to
# create_model_graph(). Set fixed = TRUE in that group definition to
# hold the entire group at its initial pose. One fully fixed member
# serves as a pivot. Two distinct fixed points fix the entire group.
#
# In 3D one immobilized point is a spherical pivot. Collinear fixed points
# define a hinge, and three non-collinear fixed points immobilize the body.
# A collinear group has no observable spin about its own line. In 1D a
# free rigid group translates, and fixing a member immobilizes the group.
#
# This module validates the conditions and returns the initial data and
# kinematic modes for a later reduced ODE model.

prepare_graph_conditions <- function(
    graph,
    position_tolerance = 1e-8,
    velocity_tolerance = 1e-8
) {
  if (!inherits(graph, "model_graph")) {
    stop("graph must be a model_graph.", call. = FALSE)
  }
  for (tolerance in list(position_tolerance, velocity_tolerance)) {
    graph_check_vector(tolerance, "Tolerance", 1L)
    if (tolerance <= 0) {
      stop("Tolerances must be positive.", call. = FALSE)
    }
  }

  ids <- names(graph$nodes)
  axes <- graph$axes
  dimension <- graph$dimension
  read_node_matrix <- function(get_value) {
    values <- do.call(rbind, unname(lapply(graph$nodes, get_value)))
    dimnames(values) <- list(ids, axes)
    values
  }
  X <- read_node_matrix(function(node) node$reference)
  u <- read_node_matrix(function(node) node$initial$u)
  v <- read_node_matrix(function(node) node$initial$v)

  fixed <- matrix(FALSE, length(ids), dimension, dimnames = dimnames(X))
  fixed_values <- matrix(NA_real_, length(ids), dimension, dimnames = dimnames(X))
  group_of <- graph$prepared$rigid_group_of

  read_flag <- function(object, label) {
    value <- graph_get(object, "fixed", FALSE)
    if (!is.logical(value) || length(value) != 1L ||
        !is.null(dim(value)) || is.na(value)) {
      stop(label, "$fixed must be TRUE or FALSE.", call. = FALSE)
    }
    value
  }

  for (id in ids) {
    node <- graph$nodes[[id]]
    label <- paste0("Node '", id, "'")
    group_id <- graph_get(node, "rigid_group")
    if (!is.null(group_id)) {
      graph_check_id(group_id, paste0(label, "$rigid_group"))
      if (!is.na(group_of[id]) && group_of[id] != group_id) {
        stop(label, " is assigned to two rigid groups.", call. = FALSE)
      }
      group_of[id] <- group_id
    }

    conditions <- node$conditions
    if (read_flag(node, label)) {
      conditions <- c(list(list(type = "fixed")), conditions)
    }
    for (condition in conditions) {
      type <- graph_get(condition, "type")
      if (!identical(type, "fixed")) {
        stop(label, " has unsupported condition type '", type, "'.", call. = FALSE)
      }

      components <- graph_get(condition, "components", axes)
      if (!is.character(components) || length(components) == 0L ||
          anyNA(components) || anyDuplicated(components) ||
          !all(components %in% axes)) {
        stop(label, " needs a unique selection of ",
             paste(axes, collapse = ", "), ".", call. = FALSE)
      }
      values <- graph_get(condition, "value", u[id, components])
      graph_check_vector(values, paste0(label, " fixed displacement"), length(components))

      previous <- fixed_values[id, components]
      if (any(abs(previous - values) > position_tolerance, na.rm = TRUE)) {
        stop(label, " has conflicting fixed displacements.", call. = FALSE)
      }
      if (any(abs(u[id, components] - values) > position_tolerance)) {
        stop(label, " has an initial displacement incompatible with its support.", call. = FALSE)
      }
      if (any(abs(v[id, components]) > velocity_tolerance)) {
        stop(label, " must have zero initial velocity in fixed components.", call. = FALSE)
      }

      fixed[id, components] <- TRUE
      fixed_values[id, components] <- values
    }
  }

  group_ids <- unique(unname(group_of[!is.na(group_of)]))
  prepare_group <- if (dimension == 2L) prepare_planar_rigid_group else prepare_axial_or_spatial_group

  # Apply the prescribed displacement exactly before fitting an initial pose.
  u[fixed] <- fixed_values[fixed]
  rigid <- list()
  for (id in group_ids) {
    members <- ids[which(group_of == id)]
    label <- paste0("Rigid group '", id, "'")
    if (length(members) < 2L) {
      stop(label, " needs at least two distinct nodes.", call. = FALSE)
    }

    group <- graph_get(graph$rigid_groups, id, list())
    rigid[[id]] <- prepare_group(
      X = X[members, , drop = FALSE],
      x = X[members, , drop = FALSE] + u[members, , drop = FALSE],
      v = v[members, , drop = FALSE],
      nodes = graph$nodes[members],
      fixed = fixed[members, , drop = FALSE],
      hold_group = read_flag(group, label),
      label = label,
      position_tolerance = position_tolerance,
      velocity_tolerance = velocity_tolerance
    )

    if (rigid[[id]]$mode == "fixed") {
      fixed[members, ] <- TRUE
      fixed_values[members, ] <- u[members, , drop = FALSE]
    }
  }

  # Only these components have independent nodal ODE states. A non-fixed
  # group contributes its own translation and/or rotation states instead.
  independent <- !fixed
  independent[!is.na(group_of), ] <- FALSE

  list(
    fixed = list(mask = fixed, displacement = fixed_values),
    independent = independent,
    rigid_groups = rigid,
    rigid_group_of = group_of,
    tolerances = list(position = position_tolerance, velocity = velocity_tolerance),
    enforced = FALSE
  )
}


prepare_planar_rigid_group <- function(
    X, x, v, nodes, fixed, hold_group, label,
    position_tolerance, velocity_tolerance
) {
  members <- rownames(X)
  fixed_count <- rowSums(fixed)
  anchors <- members[fixed_count == 2L]
  anchor <- NULL
  mode <- "free"
  if (length(anchors) > 0L) {
    anchor <- anchors[1L]
    offsets <- sweep(X[anchors, , drop = FALSE], 2L, X[anchor, ], "-")
    mode <- if (any(offsets != 0)) "fixed" else "pinned"
  }
  if (hold_group) {
    mode <- "fixed"
  }
  if (mode != "fixed" && any(fixed_count == 1L)) {
    stop(label, " has an axis-only support. A moving rigid group requires ",
         "support at a whole node.", call. = FALSE)
  }

  mass <- vapply(nodes, function(node) {
    graph_get(node$properties, "mass", NA_real_)
  }, numeric(1))
  has_mass <- all(is.finite(mass))
  weights <- if (has_mass) mass / max(mass) else rep(1, length(members))
  weights <- weights / sum(weights)
  weighted_center <- function(values) colSums(sweep(values, 1L, weights, "*"))

  if (mode == "pinned") {
    reference_center <- X[anchor, ]
    current_center <- x[anchor, ]
    center_type <- "anchor"
  } else {
    anchor <- NULL
    reference_center <- weighted_center(X)
    current_center <- weighted_center(x)
    center_type <- if (has_mass) "center_of_mass" else "geometric_centroid"
  }

  Q <- sweep(X, 2L, reference_center, "-")
  q <- sweep(x, 2L, current_center, "-")
  if (max(sqrt(rowSums(Q^2))) <= position_tolerance) {
    stop(label, " has insufficient reference extent.", call. = FALSE)
  }

  # Fit a proper rotation in the plane. Q and q store vectors in rows.
  cosine_term <- sum(weights * rowSums(Q * q))
  sine_term <- sum(weights * (Q[, 1L] * q[, 2L] - Q[, 2L] * q[, 1L]))
  angle <- atan2(sine_term, cosine_term)
  rotation <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2L)
  rotated <- Q %*% t(rotation)
  geometry_error <- max(sqrt(rowSums((q - rotated)^2)))
  if (!is.finite(geometry_error) || geometry_error > position_tolerance) {
    stop(label, " is deformed by the initial displacements.", call. = FALSE)
  }

  translation_velocity <- setNames(c(0, 0), colnames(X))
  angular_velocity <- 0

  if (mode != "fixed") {
    if (mode == "free") {
      translation_velocity <- weighted_center(v)
    }
    rotation_direction <- cbind(-rotated[, 2L], rotated[, 1L])
    relative_velocity <- sweep(v, 2L, translation_velocity, "-")
    rotation_denominator <- sum(weights * rowSums(rotation_direction^2))
    if (!is.finite(rotation_denominator) || rotation_denominator <= 0) {
      stop(label, " has a degenerate rotation fit.", call. = FALSE)
    }
    angular_velocity <- sum(weights * rowSums(rotation_direction * relative_velocity)) /
      rotation_denominator
    predicted_velocity <- sweep(angular_velocity * rotation_direction,
                                2L, translation_velocity, "+")
  } else {
    predicted_velocity <- matrix(0, nrow(X), ncol(X))
  }
  velocity_error <- max(sqrt(rowSums((v - predicted_velocity)^2)))
  if (!is.finite(velocity_error) || velocity_error > velocity_tolerance) {
    stop(label, " has initial velocities incompatible with mode '", mode, "'.",
         call. = FALSE)
  }

  list(
    nodes = members,
    mode = mode,
    anchor = anchor,
    reference_center = reference_center,
    reference_offsets = Q,
    initial = list(
      center = current_center,
      angle = angle,
      velocity = translation_velocity,
      angular_velocity = angular_velocity
    ),
    center_type = center_type,
    diagnostics = list(geometry_error = geometry_error, velocity_error = velocity_error)
  )
}

# Use the validated current shape at t=0 as the body frame. This makes
# the initial orientation the identity even for a pre-rotated group.
prepare_axial_or_spatial_group <- function(
    X, x, v, nodes, fixed, hold_group, label,
    position_tolerance, velocity_tolerance
) {
  d <- ncol(X)
  members <- rownames(X)
  fixed_count <- rowSums(fixed)
  anchors <- which(fixed_count == d)
  mode <- if (hold_group) "fixed" else if (length(anchors)) "pinned" else "free"
  if (d == 1L && length(anchors)) mode <- "fixed"

  center <- if (length(anchors)) x[anchors[1L], ] else colMeans(x)
  ref_center <- if (length(anchors)) X[anchors[1L], ] else colMeans(X)
  offsets <- sweep(x, 2L, center)
  ref <- sweep(X, 2L, ref_center)
  if (max(sqrt(rowSums(ref^2))) <= position_tolerance) {
    stop(label, " has insufficient reference extent.", call. = FALSE)
  }
  if (d == 3L) {
    fit <- svd(crossprod(offsets, ref))
    signs <- c(1, 1, sign(det(fit$u %*% t(fit$v))))
    rotation <- fit$u %*% diag(signs) %*% t(fit$v)
    ref <- ref %*% t(rotation)
  }
  geometry_error <- max(sqrt(rowSums((ref - offsets)^2)))
  if (geometry_error > position_tolerance) stop(label, " has a deformed initial shape.")

  affine_basis <- function(rows) {
    fit <- svd(rows, nu = 0L, nv = 3L)
    threshold <- max(position_tolerance, max(fit$d) * 1e-12)
    list(rank = sum(fit$d > threshold), vectors = fit$v)
  }

  angular_axes <- matrix(numeric(), d, 0L)
  if (d == 3L && mode != "fixed") {
    shape <- affine_basis(offsets)
    angular_axes <- if (shape$rank == 1L) shape$vectors[, 2:3, drop = FALSE] else diag(3)
    if (length(anchors) >= 2L) {
      support <- affine_basis(offsets[anchors, , drop = FALSE])
      if (support$rank >= 2L || (support$rank == 1L && shape$rank == 1L)) {
        mode <- "fixed"
      } else if (support$rank == 1L) {
        mode <- "hinge"
        angular_axes <- support$vectors[, 1L, drop = FALSE]
      }
    }
  }
  if (mode != "fixed" && any(fixed_count > 0L & fixed_count < d)) {
    stop(label, " has an axis-only support. A moving rigid group requires support at a whole node.")
  }

  speed <- if (mode == "free") colMeans(v) else numeric(d)
  fitted <- matrix(speed, nrow(v), d, byrow = TRUE)
  angular_speed <- numeric(0)
  if (d == 3L && mode != "fixed") {
    tangent <- do.call(rbind, lapply(seq_len(nrow(offsets)), function(i) {
      apply(angular_axes, 2L, graph_cross3, b = offsets[i, ])
    }))
    angular_speed <- as.numeric(qr.solve(tangent, as.vector(t(v - fitted))))
    fitted <- fitted + matrix(tangent %*% angular_speed, ncol = 3L, byrow = TRUE)
  }
  velocity_error <- max(sqrt(rowSums((v - fitted)^2)))
  if (velocity_error > velocity_tolerance) stop(label, " has incompatible initial rigid velocities.")

  list(nodes = members, mode = mode, body_offsets = offsets, angular_axes = angular_axes,
       initial = list(center = center, velocity = speed, angular_speed = angular_speed,
                      nodal_velocity = v),
       diagnostics = list(geometry_error = geometry_error, velocity_error = velocity_error))
}

graph_cross3 <- function(a, b) {
  c(a[2L]*b[3L] - a[3L]*b[2L], a[3L]*b[1L] - a[1L]*b[3L],
    a[1L]*b[2L] - a[2L]*b[1L])
}
