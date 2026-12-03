# R/graph_geometry.R
#
# ============================================================
# Node-oriented graph input: 1D, 2D and 3D
# ============================================================
#
# By default, exactly constant reference-coordinate columns are omitted
# from a varying geometry. Axis labels are preserved (e.g. x,z).
# Use check_dimension = FALSE to keep the input embedding.
#
# Coordinate/component order:
#   1D: x
#   2D: x, y
#   3D: x, y, z
#
# Additional node/edge attributes are preserved.
# Conditions are stored, not enforced.
#
# Rebuild this object after changing its input geometry.
# ============================================================


graph_get <- function(x, name, default = NULL) {
  value <- x[[name, exact = TRUE]]
  if (is.null(value)) default else value
}


graph_check_named_list <- function(x, name, allow_empty = TRUE) {
  
  if (!is.list(x) || is.data.frame(x)) {
    stop(name, " must be a list.", call. = FALSE)
  }
  
  if (length(x) == 0L) {
    if (!allow_empty) {
      stop(name, " must not be empty.", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  
  labels <- names(x)
  
  if (is.null(labels) ||
      anyNA(labels) ||
      any(!nzchar(trimws(labels))) ||
      anyDuplicated(labels) > 0L) {
    stop(
      name, " needs unique, nonempty names.",
      call. = FALSE
    )
  }
  
  invisible(TRUE)
}


graph_check_vector <- function(x, name, size = NULL) {
  
  if (!is.numeric(x) ||
      !is.null(dim(x)) ||
      length(x) == 0L ||
      any(!is.finite(x))) {
    stop(name, " must be a finite numeric vector.", call. = FALSE)
  }
  
  if (!is.null(size) && length(x) != size) {
    stop(name, " has the wrong component count.", call. = FALSE)
  }
  
  invisible(TRUE)
}


graph_check_id <- function(x, name) {
  
  if (!is.character(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !nzchar(trimws(x))) {
    stop(name, " must be one nonempty character ID.", call. = FALSE)
  }
  
  invisible(TRUE)
}


graph_reduce_node_axes <- function(node, axes, keep) {
  for (state in c("u", "v")) {
    if (any(node$initial[[state]][-keep] != 0)) {
      stop("Nonzero initial ", state, " along an omitted axis. Supply an ",
           "explicit mechanical embedding or set check_dimension = FALSE.")
    }
    node$initial[[state]] <- node$initial[[state]][keep]
  }
  node$reference <- node$reference[keep]
  node$conditions <- Filter(Negate(is.null), lapply(node$conditions, function(bc) {
    if (!identical(bc$type, "fixed")) return(bc)
    components <- graph_get(bc, "components", axes)
    if (!is.character(components) || !length(components) || anyNA(components) ||
        anyDuplicated(components) || !all(components %in% axes)) {
      stop("Invalid fixed components in the input coordinates.")
    }
    retained <- components %in% axes[keep]
    if (!is.null(bc$value)) {
      graph_check_vector(bc$value, "Fixed displacement", length(components))
      if (any(bc$value[!retained] != 0)) stop("Nonzero displacement on an omitted axis.")
      bc$value <- bc$value[retained]
    }
    if (!any(retained)) return(NULL)
    bc$components <- components[retained]
    bc
  }))
  node
}

create_model_graph <- function(
    nodes,
    edges = list(),
    rigid_groups = list(),
    metadata = list(),
    check_dimension = TRUE
) {
  
  graph_check_named_list(nodes, "nodes", allow_empty = FALSE)
  graph_check_named_list(edges, "edges")
  graph_check_named_list(rigid_groups, "rigid_groups")
  
  if (!is.list(metadata) || is.data.frame(metadata)) {
    stop("metadata must be a list.", call. = FALSE)
  }
  if (!is.logical(check_dimension) || length(check_dimension) != 1L ||
      is.na(check_dimension)) stop("check_dimension must be TRUE or FALSE.")
  
  node_ids <- names(nodes)
  edge_ids <- names(edges)
  
  n <- length(nodes)
  m <- length(edges)
  
  # ----------------------------------------------------------
  # Infer dimension from first reference position
  # ----------------------------------------------------------
  
  graph_check_named_list(nodes[[1]], "First node", FALSE)
  
  first_position <- graph_get(nodes[[1]], "reference")
  graph_check_vector(first_position, "First reference position")
  
  dimension <- length(first_position)
  
  if (!(dimension %in% 1:3)) {
    stop("Reference positions must have 1, 2 or 3 components.")
  }
  
  axes <- c("x", "y", "z")[seq_len(dimension)]
  
  spatial_vector <- function(value, label) {
    
    graph_check_vector(value, label, dimension)
    
    # If named, require the declared axis order.
    if (!is.null(names(value)) &&
        !identical(names(value), axes)) {
      stop(
        label, ": expected component order ",
        paste(axes, collapse = ", "), ".",
        call. = FALSE
      )
    }
    
    setNames(as.numeric(value), axes)
  }
  
  # ----------------------------------------------------------
  # Normalize nodes
  # ----------------------------------------------------------
  
  for (id in node_ids) {
    
    node <- nodes[[id]]
    label <- paste0("Node '", id, "'")
    
    graph_check_named_list(node, label, FALSE)
    
    node$reference <- spatial_vector(
      graph_get(node, "reference"),
      paste0(label, "$reference")
    )
    
    initial <- graph_get(node, "initial", list())
    graph_check_named_list(initial, paste0(label, "$initial"))
    
    for (state in c("u", "v")) {
      initial[[state]] <- spatial_vector(
        graph_get(initial, state, rep(0, dimension)),
        paste0(label, "$initial$", state)
      )
    }
    
    for (state in names(initial)) {
      graph_check_vector(
        initial[[state]],
        paste0(label, "$initial$", state)
      )
    }
    
    properties <- graph_get(node, "properties", list())
    graph_check_named_list(
      properties, paste0(label, "$properties")
    )
    
    for (attribute in c("mass", "volume")) {
      value <- properties[[attribute, exact = TRUE]]
      
      if (!is.null(value)) {
        graph_check_vector(value, attribute, 1L)
        
        if (value <= 0) {
          stop(attribute, " must be positive.", call. = FALSE)
        }
      }
    }
    
    conditions <- graph_get(node, "conditions", list())
    
    if (!is.list(conditions) || is.data.frame(conditions)) {
      stop(label, "$conditions must be a list.")
    }
    
    for (condition in conditions) {
      graph_check_named_list(condition, "Condition", FALSE)
      graph_check_id(
        graph_get(condition, "type"),
        "Condition type"
      )
    }
    
    node$initial <- initial
    node$properties <- properties
    node$conditions <- conditions
    
    nodes[[id]] <- node
  }
  
  X <- do.call(rbind, lapply(nodes, function(node) node$reference))
  dimnames(X) <- list(node_ids, axes)
  input_geometry <- list(axes = axes, retained = seq_len(dimension),
                         affine_rank = NA_integer_, reference = X)
  if (check_dimension) {
    centered <- sweep(X, 2L, X[1L, ], "-")
    singular <- svd(centered, nu = 0L, nv = 0L)$d
    input_geometry$affine_rank <- sum(singular > max(singular) * 1e-10)
    keep <- which(colSums(centered != 0) > 0L)
    if (length(keep) > 0L && length(keep) < dimension) {
      input_geometry$retained <- keep
      nodes <- lapply(nodes, graph_reduce_node_axes, axes = axes, keep = keep)
      message("Reference coordinates: ", dimension, "D input, using ",
              length(keep), "D (", paste(axes[keep], collapse = ", "), ").")
      axes <- axes[keep]
      dimension <- length(axes)
      X <- X[, keep, drop = FALSE]
    }
    if (input_geometry$affine_rank < dimension) {
      message("Reference positions span ", input_geometry$affine_rank,
              " of ", dimension, " dimensions. For a lower-dimensional ",
              "model, supply intrinsic coordinates; no axes are rotated automatically.")
    }
  }
  
  # ----------------------------------------------------------
  # Validate edges
  # ----------------------------------------------------------
  
  from <- to <- integer(m)
  
  for (e in seq_along(edges)) {
    
    edge <- edges[[e]]
    graph_check_named_list(edge, "Edge", FALSE)
    
    graph_check_id(graph_get(edge, "from"), "Edge from")
    graph_check_id(graph_get(edge, "to"), "Edge to")
    
    from[e] <- match(edge$from, node_ids)
    to[e] <- match(edge$to, node_ids)
    
    if (is.na(from[e]) || is.na(to[e])) {
      stop("Edge references an unknown node.", call. = FALSE)
    }
    
    if (from[e] == to[e]) {
      stop("Self-edges are not supported.", call. = FALSE)
    }
    
    edge$properties <- graph_get(edge, "properties", list())
    graph_check_named_list(edge$properties, "Edge properties")
    
    edges[[e]] <- edge
  }
  
  keys <- paste(pmin(from, to), pmax(from, to), sep = ":")
  
  if (anyDuplicated(keys)) {
    stop("Duplicate undirected connections are not supported.")
  }
  
  edge_vector <- X[to, , drop = FALSE] - X[from, , drop = FALSE]
  rownames(edge_vector) <- edge_ids
  
  edge_length <- sqrt(rowSums(edge_vector^2))
  names(edge_length) <- edge_ids
  
  if (any(!is.finite(edge_length)) || any(edge_length <= 0)) {
    stop("Connected nodes need positive finite separation.")
  }
  
  edge_direction <- edge_vector
  
  if (m > 0L) {
    edge_direction <- sweep(edge_vector, 1, edge_length, "/")
  }
  
  # ----------------------------------------------------------
  # Adjacency
  # ----------------------------------------------------------
  
  neighbors <- setNames(rep(list(character(0)), n), node_ids)
  incident_edges <- setNames(rep(list(character(0)), n), node_ids)
  
  for (e in seq_along(edges)) {
    
    i <- edges[[e]]$from
    j <- edges[[e]]$to
    
    neighbors[[i]] <- c(neighbors[[i]], j)
    neighbors[[j]] <- c(neighbors[[j]], i)
    
    incident_edges[[i]] <- c(incident_edges[[i]], edge_ids[e])
    incident_edges[[j]] <- c(incident_edges[[j]], edge_ids[e])
  }
  
  # ----------------------------------------------------------
  # Rigid-group membership only
  # ----------------------------------------------------------
  
  rigid_group_of <- setNames(rep(NA_character_, n), node_ids)
  
  for (group_id in names(rigid_groups)) {
    
    group <- rigid_groups[[group_id]]
    graph_check_named_list(group, "Rigid group", FALSE)
    
    members <- graph_get(group, "nodes")
    
    if (!is.character(members) ||
        length(members) < 2L ||
        anyNA(members) ||
        anyDuplicated(members) ||
        !all(members %in% node_ids)) {
      stop("Rigid groups need distinct, existing node IDs.")
    }
    
    if (any(!is.na(rigid_group_of[members]))) {
      stop("Overlapping rigid groups are not supported.")
    }
    
    rigid_group_of[members] <- group_id
  }
  
  # ----------------------------------------------------------
  # Initial-state matrices
  # ----------------------------------------------------------
  
  state_names <- unique(unlist(
    lapply(nodes, function(node) names(node$initial)),
    use.names = FALSE
  ))
  
  prepared_states <- setNames(
    vector("list", length(state_names)),
    state_names
  )
  
  for (state in state_names) {
    
    active <- vapply(
      nodes,
      function(node) !is.null(node$initial[[state, exact = TRUE]]),
      logical(1)
    )
    
    sizes <- vapply(
      nodes[active],
      function(node) length(node$initial[[state]]),
      integer(1)
    )
    
    if (length(unique(sizes)) != 1L) {
      stop("Inconsistent component count for state '", state, "'.")
    }
    
    count <- unname(sizes[1])
    
    values <- matrix(
      NA_real_, nrow = n, ncol = count,
      dimnames = list(
        node_ids,
        if (state %in% c("u", "v")) axes else
          paste0("component_", seq_len(count))
      )
    )
    
    for (id in node_ids[active]) {
      values[id, ] <- nodes[[id]]$initial[[state]]
    }
    
    prepared_states[[state]] <- list(
      values = values,
      active = active,
      n_components = count
    )
  }
  
  structure(
    list(
      dimension = dimension,
      axes = axes,
      input_geometry = input_geometry,
      
      nodes = nodes,
      edges = edges,
      rigid_groups = rigid_groups,
      metadata = metadata,
      
      prepared = list(
        node_index = setNames(seq_len(n), node_ids),
        reference_position = X,
        
        edge_from_index = from,
        edge_to_index = to,
        edge_vector = edge_vector,
        edge_length = edge_length,
        edge_direction = edge_direction,
        
        neighbors = neighbors,
        incident_edges = incident_edges,
        rigid_group_of = rigid_group_of,
        
        initial_states = prepared_states
      )
    ),
    class = "model_graph"
  )
}


print.model_graph <- function(x, ...) {
  
  cat(
    "Model graph\n",
    "  Dimension: ", x$dimension, "\n",
    "  Nodes: ", length(x$nodes), "\n",
    "  Edges: ", length(x$edges), "\n",
    "  Rigid groups: ", length(x$rigid_groups), "\n",
    sep = ""
  )
  
  invisible(x)
}
