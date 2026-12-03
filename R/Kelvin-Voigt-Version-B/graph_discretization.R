# R/graph_discretization.R
#
# ============================================================
# Graph-based gradient and linear strain reconstruction
# ============================================================
#
# Requires:
#   graph_geometry.R
#   Matrix package
#
# Supported spatial dimensions:
#   1D, 2D, 3D
#
# Local reconstruction at node i:
#
#   G_i = argmin_G sum_j w_ij *
#         || (u_j - u_i) - G * (X_j - X_i) ||^2
#
# Only direct graph neighbors are used.
# Geometry is evaluated in the reference configuration.
#
# Numerical solution:
#   Singular value decomposition (SVD).
#   No explicit normal-equation inversion.
#
# Rank-deficient neighborhoods:
#   Diagnosed and rejected.
#   No missing directions are filled.
#
# Output operators:
#   H: nodal displacement -> displacement gradients
#   B: nodal displacement -> symmetric linear strains
#
# Displacement-vector ordering:
#   All components of node 1, then node 2, etc.
#
# Tensor ordering at each node:
#   R column-major order: as.vector(G)
#
# For 2D:
#   G_xx, G_yx, G_xy, G_yy
#
# This module does NOT:
#   - evaluate material tensors;
#   - calculate stresses or forces;
#   - apply fixed or rigid-group conditions;
#   - generate ODEs.
#
# Rebuild operators after changing the reference geometry
# or the graph connections.
# ============================================================


# ------------------------------------------------------------
# 1. Inspect local reference neighborhoods
#
# Returns diagnostics even for rank-deficient nodes.
# ------------------------------------------------------------

inspect_graph_neighborhoods <- function(
    graph,
    weighting = c("inverse_distance_squared", "uniform"),
    rank_tolerance = 1e-10,
    condition_limit = 1e8
) {
  
  if (!inherits(graph, "model_graph")) {
    stop("graph must be a model_graph.", call. = FALSE)
  }
  
  weighting <- match.arg(weighting)
  
  if (!is.numeric(rank_tolerance) ||
      length(rank_tolerance) != 1L ||
      !is.finite(rank_tolerance) ||
      rank_tolerance <= 0 ||
      rank_tolerance >= 1) {
    stop(
      "rank_tolerance must lie strictly between 0 and 1.",
      call. = FALSE
    )
  }
  
  if (!is.numeric(condition_limit) ||
      length(condition_limit) != 1L ||
      !is.finite(condition_limit) ||
      condition_limit < 1) {
    stop(
      "condition_limit must be finite and at least 1.",
      call. = FALSE
    )
  }
  
  X <- graph$prepared$reference_position
  ids <- names(graph$nodes)
  d <- graph$dimension
  n <- length(ids)
  
  if (!is.numeric(d) ||
      length(d) != 1L ||
      !(d %in% 1:3)) {
    stop("Graph dimension must be 1, 2 or 3.", call. = FALSE)
  }
  
  d <- as.integer(d)
  
  if (n < 1L ||
      !is.matrix(X) ||
      !is.numeric(X) ||
      nrow(X) != n ||
      ncol(X) != d ||
      any(!is.finite(X)) ||
      !identical(rownames(X), ids)) {
    stop(
      "Invalid prepared reference geometry.",
      call. = FALSE
    )
  }
  
  neighbors <- graph$prepared$neighbors
  
  if (!is.list(neighbors) ||
      !identical(names(neighbors), ids)) {
    stop(
      "Prepared neighbor lists must follow node IDs.",
      call. = FALSE
    )
  }
  
  local_data <- setNames(vector("list", n), ids)
  
  diagnostics <- data.frame(
    node = ids,
    neighbors = integer(n),
    rank = integer(n),
    missing_directions = rep(d, n),
    condition = rep(Inf, n),
    status = rep("rank_deficient", n),
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(n)) {
    
    neighbor_ids <- neighbors[[i]]
    
    if (!is.character(neighbor_ids) ||
        anyNA(neighbor_ids)) {
      stop(
        "Invalid neighbor list at node '", ids[i], "'.",
        call. = FALSE
      )
    }
    
    j <- match(neighbor_ids, ids)
    
    if (anyNA(j) ||
        anyDuplicated(j) > 0L ||
        any(j == i)) {
      stop(
        "Invalid neighbor references at node '", ids[i], "'.",
        call. = FALSE
      )
    }
    
    count <- length(j)
    diagnostics$neighbors[i] <- count
    
    # An isolated node provides no spatial derivative data.
    if (count == 0L) {
      
      local_data[[i]] <- list(
        neighbor_indices = integer(0),
        reference_vectors = matrix(
          numeric(0),
          nrow = 0L,
          ncol = d
        ),
        weights = numeric(0),
        singular_values = numeric(0),
        derivative_map = NULL
      )
      
      next
    }
    
    # Reference vectors:
    # one row for each X_j - X_i.
    r <- sweep(
      X[j, , drop = FALSE],
      MARGIN = 2L,
      STATS = X[i, ],
      FUN = "-"
    )
    
    lengths <- sqrt(rowSums(r^2))
    
    if (any(!is.finite(lengths)) || any(lengths <= 0)) {
      stop(
        "Invalid neighbor separation at node '", ids[i], "'.",
        call. = FALSE
      )
    }
    
    # Normalize geometry before evaluating numerical rank.
    scale <- max(lengths)
    r_scaled <- r / scale
    
    # A common factor in all weights at one node does not
    # change the least-squares solution.
    weights <- switch(
      weighting,
      inverse_distance_squared = (scale / lengths)^2,
      uniform = rep(1, count)
    )
    
    if (any(!is.finite(weights))) {
      stop(
        "Nonfinite weights at node '", ids[i], "'.",
        call. = FALSE
      )
    }
    
    # Weighted reference geometry.
    A <- sweep(
      r_scaled,
      MARGIN = 1L,
      STATS = sqrt(weights),
      FUN = "*"
    )
    
    decomposition <- svd(A)
    singular_values <- decomposition$d
    
    local_rank <- sum(
      singular_values >
        rank_tolerance * max(singular_values)
    )
    
    diagnostics$rank[i] <- local_rank
    diagnostics$missing_directions[i] <- d - local_rank
    
    derivative_map <- NULL
    
    if (local_rank == d) {
      
      local_condition <- max(singular_values) /
        min(singular_values)
      
      diagnostics$condition[i] <- local_condition
      
      diagnostics$status[i] <- if (
        local_condition > condition_limit
      ) {
        "ill_conditioned"
      } else {
        "ok"
      }
      
      # Maps scalar neighbor differences to the gradient:
      #
      # grad(q)_i = P %*% (q_neighbors - q_i)
      #
      # P has dimensions:
      #   spatial_dimension x number_of_neighbors
      inverse_singular <- diag(
        x = 1 / singular_values,
        nrow = d,
        ncol = d
      )
      
      derivative_map <- decomposition$v %*%
        inverse_singular %*%
        t(decomposition$u)
      
      derivative_map <- sweep(
        derivative_map,
        MARGIN = 2L,
        STATS = sqrt(weights),
        FUN = "*"
      ) / scale
      
      if (any(!is.finite(derivative_map))) {
        stop(
          "Nonfinite reconstruction coefficients at node '",
          ids[i], "'.",
          call. = FALSE
        )
      }
    }
    
    local_data[[i]] <- list(
      neighbor_indices = j,
      reference_vectors = r,
      weights = weights,
      singular_values = singular_values,
      derivative_map = derivative_map
    )
  }
  
  list(
    dimension = d,
    node_ids = ids,
    diagnostics = diagnostics,
    local_data = local_data,
    
    settings = list(
      weighting = weighting,
      rank_tolerance = rank_tolerance,
      condition_limit = condition_limit
    )
  )
}


# ------------------------------------------------------------
# 2. Reconstruction policy
#
# Extension point for future handling of missing directions.
# Currently only explicit rejection is implemented.
# ------------------------------------------------------------

check_graph_reconstruction_policy <- function(
    inspection,
    rank_deficient = "error"
) {
  
  if (!identical(rank_deficient, "error")) {
    stop(
      "Only rank_deficient = 'error' is implemented. ",
      "Gradient completion is not implemented.",
      call. = FALSE
    )
  }
  
  diagnostics <- inspection$diagnostics
  
  deficient <- diagnostics$node[
    diagnostics$status == "rank_deficient"
  ]
  
  if (length(deficient) > 0L) {
    stop(
      "Insufficient spatial rank for a full ",
      inspection$dimension,
      "D gradient at node(s): ",
      paste(deficient, collapse = ", "),
      ". Use inspect_graph_neighborhoods() for diagnostics. ",
      "No missing directions have been filled.",
      call. = FALSE
    )
  }
  
  ill_conditioned <- diagnostics$node[
    diagnostics$status == "ill_conditioned"
  ]
  
  if (length(ill_conditioned) > 0L) {
    stop(
      "Ill-conditioned reconstruction at node(s): ",
      paste(ill_conditioned, collapse = ", "),
      ". Inspect the reference neighborhood geometry.",
      call. = FALSE
    )
  }
  
  invisible(TRUE)
}


# ------------------------------------------------------------
# 3. Assemble global gradient and strain operators
# ------------------------------------------------------------

build_graph_operators <- function(
    graph,
    weighting = c("inverse_distance_squared", "uniform"),
    rank_deficient = "error",
    rank_tolerance = 1e-10,
    condition_limit = 1e8
) {
  
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop(
      "The Matrix package is required.",
      call. = FALSE
    )
  }
  
  inspection <- inspect_graph_neighborhoods(
    graph = graph,
    weighting = match.arg(weighting),
    rank_tolerance = rank_tolerance,
    condition_limit = condition_limit
  )
  
  check_graph_reconstruction_policy(
    inspection,
    rank_deficient = rank_deficient
  )
  
  ids <- inspection$node_ids
  n <- length(ids)
  d <- inspection$dimension
  
  axes <- colnames(graph$prepared$reference_position)
  
  if (is.null(axes)) {
    axes <- c("x", "y", "z")[seq_len(d)]
  }
  
  blocks <- vector("list", n)
  
  for (i in seq_len(n)) {
    
    neighborhood <- inspection$local_data[[i]]
    
    j <- neighborhood$neighbor_indices
    P <- neighborhood$derivative_map
    
    rows <- integer(0)
    columns <- integer(0)
    values <- numeric(0)
    
    for (a in seq_len(d)) {
      for (b in seq_len(d)) {
        
        # G[a,b] = derivative of u[a] with respect to X[b].
        tensor_row <- a + (b - 1L) * d
        
        dof_columns <- c(
          (j - 1L) * d + a,
          (i - 1L) * d + a
        )
        
        coefficients <- c(
          P[b, ],
          -sum(P[b, ])
        )
        
        rows <- c(
          rows,
          rep(tensor_row, length(dof_columns))
        )
        
        columns <- c(columns, dof_columns)
        values <- c(values, coefficients)
      }
    }
    
    blocks[[i]] <- Matrix::sparseMatrix(
      i = rows,
      j = columns,
      x = values,
      dims = c(d * d, n * d)
    )
  }
  
  H <- do.call(rbind, blocks)
  
  # Local symmetrizer:
  #
  # epsilon[a,b] = (G[a,b] + G[b,a]) / 2
  S <- matrix(
    0,
    nrow = d * d,
    ncol = d * d
  )
  
  for (a in seq_len(d)) {
    for (b in seq_len(d)) {
      
      ab <- a + (b - 1L) * d
      ba <- b + (a - 1L) * d
      
      S[ab, ab] <- S[ab, ab] + 0.5
      S[ab, ba] <- S[ab, ba] + 0.5
    }
  }
  
  global_symmetrizer <- Matrix::bdiag(
    rep(list(S), n)
  )
  
  B <- global_symmetrizer %*% H
  
  structure(
    list(
      dimension = d,
      axes = axes,
      node_ids = ids,
      
      H = H,
      B = B,
      
      diagnostics = inspection$diagnostics,
      
      settings = c(
        inspection$settings,
        list(rank_deficient = rank_deficient)
      ),
      
      conditions_applied = FALSE
    ),
    
    class = "graph_operators"
  )
}


# ------------------------------------------------------------
# 4. Evaluate gradients and strains
#
# displacement:
#   Numeric matrix: n_nodes x spatial_dimension
#
# Named rows/columns are aligned by node ID / axis name.
# Unnamed rows/columns must already use the correct order.
#
# Return:
#   gradient[a,b,i]
#   strain[a,b,i]
# ------------------------------------------------------------

evaluate_graph_kinematics <- function(
    operators,
    displacement
) {
  
  if (!inherits(operators, "graph_operators")) {
    stop("operators must be graph_operators.", call. = FALSE)
  }
  
  n <- length(operators$node_ids)
  d <- operators$dimension
  
  if (!is.matrix(displacement) ||
      !is.numeric(displacement) ||
      nrow(displacement) != n ||
      ncol(displacement) != d ||
      any(!is.finite(displacement))) {
    stop(
      "displacement must be a finite numeric ",
      "n_nodes x dimension matrix.",
      call. = FALSE
    )
  }
  
  if (!is.null(rownames(displacement))) {
    
    labels <- rownames(displacement)
    
    if (anyNA(labels) ||
        anyDuplicated(labels) > 0L ||
        !setequal(labels, operators$node_ids)) {
      stop(
        "Displacement row names must match node IDs.",
        call. = FALSE
      )
    }
    
    displacement <- displacement[
      operators$node_ids, , drop = FALSE
    ]
  }
  
  if (!is.null(colnames(displacement))) {
    
    labels <- colnames(displacement)
    
    if (anyNA(labels) ||
        anyDuplicated(labels) > 0L ||
        !setequal(labels, operators$axes)) {
      stop(
        "Displacement columns must match spatial axes.",
        call. = FALSE
      )
    }
    
    displacement <- displacement[
      , operators$axes, drop = FALSE
    ]
  }
  
  # Node-major displacement vector.
  U <- as.vector(t(displacement))
  
  tensor_dimensions <- c(d, d, n)
  
  tensor_names <- list(
    operators$axes,
    operators$axes,
    operators$node_ids
  )
  
  gradient <- array(
    as.numeric(operators$H %*% U),
    dim = tensor_dimensions,
    dimnames = tensor_names
  )
  
  strain <- array(
    as.numeric(operators$B %*% U),
    dim = tensor_dimensions,
    dimnames = tensor_names
  )
  
  list(
    gradient = gradient,
    strain = strain
  )
}
