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
# Uses direct neighbors from the reference graph.
#
# Reconstruction:
#   u_j - u_i approximately equals G_i * (X_j - X_i)
#
# Supported spatial dimensions:
#   1, 2, 3
#
# Current rank-deficiency policy:
#   "error"
#
# Missing gradient directions are NOT filled.
# The policy interface is reserved for future extensions.
#
# Outputs:
#   H: nodal displacement -> full displacement gradient
#   B: nodal displacement -> symmetric linear strain
#
# DOF ordering:
#   All spatial components of node 1,
#   then all components of node 2, etc.
#
# Tensor ordering at each node:
#   R column-major order: as.vector(G)
#
# No material law, force assembly or condition enforcement here.
# ============================================================


# ------------------------------------------------------------
# 1. Inspect local neighborhoods
#
# This function does not require full local rank.
# It therefore also returns diagnostics for deficient nodes.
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
  
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The Matrix package is required.", call. = FALSE)
  }
  
  weighting <- match.arg(weighting)
  
  if (!is.numeric(rank_tolerance) ||
      length(rank_tolerance) != 1L ||
      !is.finite(rank_tolerance) ||
      rank_tolerance <= 0 ||
      rank_tolerance >= 1) {
    stop("rank_tolerance must lie strictly between 0 and 1.")
  }
  
  if (!is.numeric(condition_limit) ||
      length(condition_limit) != 1L ||
      !is.finite(condition_limit) ||
      condition_limit < 1) {
    stop("condition_limit must be finite and at least 1.")
  }
  
  X <- graph$prepared$reference_position
  ids <- names(graph$nodes)
  d <- graph$dimension
  n <- length(ids)
  
  if (!(d %in% 1:3) ||
      !is.matrix(X) ||
      !is.numeric(X) ||
      nrow(X) != n ||
      ncol(X) != d ||
      any(!is.finite(X)) ||
      !identical(rownames(X), ids)) {
    stop("Invalid prepared reference geometry.")
  }
  
  local_data <- setNames(vector("list", n), ids)
  
  diagnostics <- data.frame(
    node = ids,
    neighbors = integer(n),
    rank = integer(n),
    missing_directions = integer(n),
    condition = rep(Inf, n),
    status = rep("rank_deficient", n),
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(n)) {
    
    neighbor_ids <- graph$prepared$neighbors[[ids[i]]]
    j <- match(neighbor_ids, ids)
    
    if (anyNA(j) ||
        anyDuplicated(j) ||
        any(j == i)) {
      stop("Invalid neighbor list at node '", ids[i], "'.")
    }
    
    count <- length(j)
    diagnostics$neighbors[i] <- count
    
    if (count == 0L) {
      
      diagnostics$missing_directions[i] <- d
      
      local_data[[i]] <- list(
        neighbor_indices = integer(0),
        derivative_map = NULL
      )
      
      next
    }
    
    # Reference vectors: one row per neighbor.
    r <- sweep(
      X[j, , drop = FALSE],
      MARGIN = 2L,
      STATS = X[i, ],
      FUN = "-"
    )
    
    lengths <- sqrt(rowSums(r^2))
    
    if (any(!is.finite(lengths)) || any(lengths <= 0)) {
      stop("Invalid neighbor separation at node '", ids[i], "'.")
    }
    
    # Scale geometry before evaluating its numerical rank.
    scale <- max(lengths)
    r_scaled <- r / scale
    
    weights <- switch(
      weighting,
      inverse_distance_squared = (scale / lengths)^2,
      uniform = rep(1, count)
    )
    
    if (any(!is.finite(weights))) {
      stop("Invalid reconstruction weights at node '", ids[i], "'.")
    }
    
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
      
      # P maps scalar neighbor differences to a spatial gradient:
      #
      # grad(q)_i = P %*% (q_neighbors - q_i)
      #
      # Only constructed for full-rank neighborhoods.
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
    }
    
    local_data[[i]] <- list(
      neighbor_indices = j,
      reference_vectors = r,
      weights = weights,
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
# 2. Rank-deficiency policy
#
# Future extension point.
#
# No extrapolation, neighbor-gradient continuation or
# minimum-norm completion is implemented.
# ------------------------------------------------------------

check_graph_reconstruction_policy <- function(
    inspection,
    rank_deficient = "error"
) {
  
  if (!identical(rank_deficient, "error")) {
    stop(
      "Only rank_deficient = 'error' is implemented. ",
      "Gradient completion is reserved for a future extension.",
      call. = FALSE
    )
  }
  
  diagnostics <- inspection$diagnostics
  
  deficient <- diagnostics$node[
    diagnostics$status == "rank_deficient"
  ]
  
  if (length(deficient) > 0L) {
    stop(
      "Underestimated spatial rank: a full ",
      inspection$dimension,
      "D gradient cannot be reconstructed at node(s): ",
      paste(deficient, collapse = ", "),
      ". Inspect with inspect_graph_neighborhoods(). ",
      "No missing directions have been filled.",
      call. = FALSE
    )
  }
  
  ill_conditioned <- diagnostics$node[
    diagnostics$status == "ill_conditioned"
  ]
  
  if (length(ill_conditioned) > 0L) {
    stop(
      "Ill-conditioned gradient reconstruction at node(s): ",
      paste(ill_conditioned, collapse = ", "),
      ". Inspect the neighborhood geometry.",
      call. = FALSE
    )
  }
  
  invisible(TRUE)
}


# ------------------------------------------------------------
# 3. Assemble gradient and strain operators
# ------------------------------------------------------------

build_graph_operators <- function(
    graph,
    weighting = c("inverse_distance_squared", "uniform"),
    rank_deficient = "error",
    rank_tolerance = 1e-10,
    condition_limit = 1e8
) {
  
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
  
  # Assemble one sparse block per node.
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
        
        # Local row for G[a,b].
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
  
  # Local tensor symmetrization:
  # epsilon[a,b] = (G[a,b] + G[b,a]) / 2
  S <- matrix(0, nrow = d * d, ncol = d * d)
  
  for (a in seq_len(d)) {
    for (b in seq_len(d)) {
      
      ab <- a + (b - 1L) * d
      ba <- b + (a - 1L) * d
      
      S[ab, ab] <- S[ab, ab] + 0.5
      S[ab, ba] <- S[ab, ba] + 0.5
    }
  }
  
  global_symmetrizer <- Matrix::bdiag(rep(list(S), n))
  
  B <- global_symmetrizer %*% H
  
  structure(
    list(
      dimension = d,
      axes = colnames(graph$prepared$reference_position),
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
# 4. Evaluate reconstructed gradients and strains
#
# Input:
#   displacement matrix: n_nodes x dimension
#
# Named rows are aligned by node ID.
# Unnamed rows must already follow operators$node_ids.
# ------------------------------------------------------------

evaluate_graph_kinematics <- function(
    operators,
    displacement
) {
  
  if (!inherits(operators, "graph_operators")) {
    stop("operators must be graph_operators.")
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
      "n_nodes x dimension matrix."
    )
  }
  
  if (!is.null(rownames(displacement))) {
    
    labels <- rownames(displacement)
    
    if (anyNA(labels) ||
        anyDuplicated(labels) ||
        !setequal(labels, operators$node_ids)) {
      stop("Displacement row names must match node IDs.")
    }
    
    displacement <- displacement[
      operators$node_ids, , drop = FALSE
    ]
  }
  
  if (!is.null(colnames(displacement))) {
    
    labels <- colnames(displacement)
    
    if (anyNA(labels) ||
        anyDuplicated(labels) ||
        !setequal(labels, operators$axes)) {
      stop("Displacement columns must match spatial axes.")
    }
    
    displacement <- displacement[
      , operators$axes, drop = FALSE
    ]
  }
  
  # Node-major ordering.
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
