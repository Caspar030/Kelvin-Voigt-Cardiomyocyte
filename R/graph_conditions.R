# R/graph_conditions.R
#
# ============================================================
# Validation and preparation of graph conditions
# ============================================================
#
# Requires graph_geometry.R to be loaded first.
#
# Supported local conditions:
#
#   list(
#     type = "fixed",
#     components = c("x", "y"),
#     value = c(0, 0)
#   )
#
# "value" specifies constant displacement, not position.
#
# Rigid groups are defined centrally:
#
#   rigid_groups <- list(
#     patch_1 = list(nodes = c("b", "c", "d"))
#   )
#
# This module:
#   - checks conditions and initial-state compatibility;
#   - prepares fixed-component information;
#   - reconstructs initial rigid-body motion.
#
# This module does NOT:
#   - calculate forces;
#   - enforce constraints during integration;
#   - generate reduced ODEs.
#
# First-version restriction:
#   Fixed components inside rigid groups are rejected.
#   Such combinations require support/pivot mechanics later.
# ============================================================


prepare_graph_conditions <- function(
    graph,
    position_tolerance = 1e-8,
    velocity_tolerance = 1e-8
) {
  
  if (!inherits(graph, "model_graph")) {
    stop("graph must be a model_graph.", call. = FALSE)
  }
  
  # Absolute tolerances in the model's length and velocity units.
  for (value in list(position_tolerance, velocity_tolerance)) {
    if (!is.numeric(value) ||
        length(value) != 1L ||
        !is.finite(value) ||
        value <= 0) {
      stop(
        "Tolerances must be positive finite scalars.",
        call. = FALSE
      )
    }
  }
  
  node_ids <- names(graph$nodes)
  n <- length(node_ids)
  
  # Reconstruct from node input rather than relying on cached
  # initial-state matrices.
  positions <- t(vapply(
    graph$nodes,
    function(node) as.numeric(node$reference),
    numeric(2)
  ))
  
  displacement <- t(vapply(
    graph$nodes,
    function(node) as.numeric(node$initial$u),
    numeric(2)
  ))
  
  velocity <- t(vapply(
    graph$nodes,
    function(node) as.numeric(node$initial$v),
    numeric(2)
  ))
  
  dimnames(positions) <- list(node_ids, c("x", "y"))
  dimnames(displacement) <- dimnames(positions)
  dimnames(velocity) <- dimnames(positions)
  
  fixed <- matrix(
    FALSE,
    nrow = n,
    ncol = 2L,
    dimnames = dimnames(positions)
  )
  
  fixed_values <- matrix(
    NA_real_,
    nrow = n,
    ncol = 2L,
    dimnames = dimnames(positions)
  )
  
  
  # ----------------------------------------------------------
  # 1. Local fixed-component conditions
  # ----------------------------------------------------------
  
  for (id in node_ids) {
    
    conditions <- graph$nodes[[id]]$conditions
    
    for (condition in conditions) {
      
      type <- condition[["type", exact = TRUE]]
      
      if (!identical(type, "fixed")) {
        stop(
          "Unsupported local condition type at node '",
          id, "': ", type,
          call. = FALSE
        )
      }
      
      components <- condition[["components", exact = TRUE]]
      values <- condition[["value", exact = TRUE]]
      
      if (!is.character(components) ||
          length(components) == 0L ||
          anyNA(components) ||
          anyDuplicated(components) > 0L ||
          !all(components %in% c("x", "y"))) {
        stop(
          "Fixed components at node '", id,
          "' must be a unique selection of x and y.",
          call. = FALSE
        )
      }
      
      if (!is.numeric(values) ||
          !is.null(dim(values)) ||
          length(values) != length(components) ||
          any(!is.finite(values))) {
        stop(
          "Provide one finite displacement value per fixed ",
          "component at node '", id, "'.",
          call. = FALSE
        )
      }
      
      for (k in seq_along(components)) {
        
        component <- components[k]
        value <- values[k]
        
        if (fixed[id, component] &&
            abs(fixed_values[id, component] - value) >
            position_tolerance) {
          stop(
            "Conflicting fixed conditions at node '",
            id, "', component ", component, ".",
            call. = FALSE
          )
        }
        
        fixed[id, component] <- TRUE
        fixed_values[id, component] <- value
      }
    }
  }
  
  
  # ----------------------------------------------------------
  # 2. Compatibility of fixed conditions and initial states
  # ----------------------------------------------------------
  
  if (any(fixed)) {
    
    if (any(
      abs(displacement[fixed] - fixed_values[fixed]) >
      position_tolerance
    )) {
      stop(
        "Initial displacement violates a fixed condition.",
        call. = FALSE
      )
    }
    
    if (any(abs(velocity[fixed]) > velocity_tolerance)) {
      stop(
        "Initial velocity must be zero in fixed components.",
        call. = FALSE
      )
    }
  }
  
  
  # ----------------------------------------------------------
  # 3. Rigid groups
  #
  # x_i = center + R(theta) * reference_offset_i
  #
  # v_i = translation_velocity
  #       + omega * J * current_offset_i
  #
  # J rotates a vector by +90 degrees.
  # ----------------------------------------------------------
  
  rigid <- list()
  
  for (group_id in names(graph$rigid_groups)) {
    
    members <- graph$rigid_groups[[group_id]]$nodes
    
    if (any(fixed[members, , drop = FALSE])) {
      stop(
        "Rigid group '", group_id,
        "' contains fixed components. ",
        "Combined rigid-group/support conditions are not ",
        "implemented yet.",
        call. = FALSE
      )
    }
    
    X <- positions[members, , drop = FALSE]
    x <- X + displacement[members, , drop = FALSE]
    v <- velocity[members, , drop = FALSE]
    
    # Use center of mass if all masses are supplied.
    # Otherwise use the geometric centroid as a kinematic origin.
    has_mass <- vapply(
      graph$nodes[members],
      function(node) {
        !is.null(node$properties[["mass", exact = TRUE]])
      },
      logical(1)
    )
    
    weights <- if (all(has_mass)) {
      vapply(
        graph$nodes[members],
        function(node) as.numeric(node$properties$mass),
        numeric(1)
      )
    } else {
      rep(1, length(members))
    }
    
    weights <- weights / sum(weights)
    
    reference_center <- colSums(sweep(X, 1, weights, "*"))
    current_center <- colSums(sweep(x, 1, weights, "*"))
    
    Q <- sweep(X, 2, reference_center, "-")
    q <- sweep(x, 2, current_center, "-")
    
    spread <- sum(weights * rowSums(Q^2))
    
    if (spread <= position_tolerance^2) {
      stop(
        "Rigid group '", group_id,
        "' has insufficient reference extent.",
        call. = FALSE
      )
    }
    
    # Best-fitting proper rotation in 2D.
    cosine_term <- sum(
      weights * rowSums(Q * q)
    )
    
    sine_term <- sum(
      weights * (Q[, 1] * q[, 2] - Q[, 2] * q[, 1])
    )
    
    theta <- atan2(sine_term, cosine_term)
    
    R <- matrix(
      c(
        cos(theta), -sin(theta),
        sin(theta),  cos(theta)
      ),
      nrow = 2L,
      byrow = TRUE
    )
    
    # Rows are position vectors, hence multiplication by t(R).
    predicted_offsets <- Q %*% t(R)
    
    geometry_error <- max(sqrt(
      rowSums((q - predicted_offsets)^2)
    ))
    
    if (geometry_error > position_tolerance) {
      stop(
        "Initial displacements deform rigid group '",
        group_id, "'.",
        call. = FALSE
      )
    }
    
    translation_velocity <- colSums(
      sweep(v, 1, weights, "*")
    )
    
    relative_velocity <- sweep(
      v, 2, translation_velocity, "-"
    )
    
    # J * q_i, stored rowwise.
    rotation_direction <- cbind(-q[, 2], q[, 1])
    
    rotation_denominator <- sum(
      weights * rowSums(rotation_direction^2)
    )
    
    if (rotation_denominator <= position_tolerance^2) {
      stop(
        "Cannot determine angular velocity for rigid group '",
        group_id, "'.",
        call. = FALSE
      )
    }
    
    omega <- sum(
      weights * rowSums(
        rotation_direction * relative_velocity
      )
    ) / rotation_denominator
    
    predicted_velocity <- sweep(
      omega * rotation_direction,
      2,
      translation_velocity,
      "+"
    )
    
    velocity_error <- max(sqrt(
      rowSums((v - predicted_velocity)^2)
    ))
    
    if (velocity_error > velocity_tolerance) {
      stop(
        "Initial velocities are incompatible with rigid motion ",
        "in group '", group_id, "'.",
        call. = FALSE
      )
    }
    
    rigid[[group_id]] <- list(
      nodes = members,
      
      reference_center = reference_center,
      reference_offsets = Q,
      
      initial = list(
        center = current_center,
        angle = theta,
        velocity = translation_velocity,
        angular_velocity = omega
      ),
      
      center_type = if (all(has_mass)) {
        "center_of_mass"
      } else {
        "geometric_centroid"
      },
      
      diagnostics = list(
        geometry_error = geometry_error,
        velocity_error = velocity_error
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # 4. Return prepared condition information
  # ----------------------------------------------------------
  
  list(
    fixed = list(
      mask = fixed,
      displacement = fixed_values
    ),
    
    rigid_groups = rigid,
    
    tolerances = list(
      position = position_tolerance,
      velocity = velocity_tolerance
    ),
    
    enforced = FALSE
  )
}

