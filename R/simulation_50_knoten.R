# Beispiel für das Kelvin–Voigt-Graphmodell mit 50 Knoten.
# Im Projektordner R ausführen:
#   source("simulation_50_knoten.R")
#   demo50 <- simulate_tissue50()
#   animate_tissue50(demo50)
#
# model_dir kann auf einen anderen Ordner mit den acht Moduldateien zeigen.
# Für den MP4-Export muss ffmpeg mit libx264 verfügbar sein.

tissue50_mesh <- function() {
  # Referenzkoordinaten (x, y). Die Zeilennummer ist die Knotennummer.
  reference <- matrix(c(
    0.08773958386121894, -1.04941766111246,
    0.3504761061975553, -1.04941766111246,
    0.8243877520912802, -1.04941766111246,
    -0.9187111140502553, -0.8147704557001392,
    -0.4608222406881051, -0.8147704557001392,
    -0.07610298914770403, -0.8147704557001392,
    0.6304045093136802, -0.8147704557001392,
    1.203615171628947, -0.8147704557001392,
    -1.575155066308691, -0.4438472608794776,
    -1.122082117187755, -0.4438472608794776,
    -0.6011411016788093, -0.4438472608794776,
    -0.2582662226010124, -0.4438472608794776,
    0.391315118816042, -0.3378595831333238,
    0.9906180297903505, -0.3378595831333238,
    1.506272895675099, -0.3378595831333238,
    -1.691440333603483, -0.1027005366925404,
    -1.289296891137337, -0.1027005366925404,
    -1.095277791040775, -0.1027005366925404,
    -0.7495823830227754, -0.1027005366925404,
    -0.4292962927511101, -0.2043316861058372,
    -0.002283231470890601, -0.2043316861058372,
    0.3371745932744348, -0.2043316861058372,
    0.8447052818468885, -0.2043316861058372,
    1.356174566169742, -0.2043316861058372,
    1.778485680974406, -0.2043316861058372,
    -1.491737122929484, 0.03632844055927843,
    -1.036635743175171, 0.03632844055927843,
    -0.6311545085157015, 0.03632844055927843,
    -0.4148527838370411, 0.03632844055927843,
    -0.005832819505772677, 0.1193890160537728,
    0.3660919937311898, 0.1193890160537728,
    0.8555369923828483, 0.1193890160537728,
    1.580895652428778, 0.1193890160537728,
    -1.56576835335534, 0.5958399434082268,
    -1.066273660578571, 0.5958399434082268,
    -0.8461075611910456, 0.5958399434082268,
    -0.324003834337682, 0.474183859722239,
    0.03915478841804948, 0.474183859722239,
    0.3428598916257607, 0.474183859722239,
    0.6545881332393927, 0.474183859722239,
    1.217058220798985, 0.474183859722239,
    -1.186012817972281, 0.9222759825398609,
    -0.7804604784868003, 0.9222759825398609,
    -0.497033110859707, 0.9222759825398609,
    -0.1483316963237647, 1.037871208635887,
    0.12452850561806, 1.037871208635887,
    0.6173749946757761, 1.037871208635887,
    -0.5330280116248483, 0.9969914418470452,
    -0.2377920126934511, 0.9969914418470452,
    0.1478199315337133, 0.9969914418470452
  ), ncol = 2L, byrow = TRUE)

  # Die Dreiecke liefern Nachbarschaften, Knotenflächen und die Gewebefläche.
  triangles <- matrix(c(
    24L, 41L, 32L,
    26L, 34L, 16L,
    33L, 24L, 25L,
    24L, 33L, 41L,
    24L, 15L, 25L,
    7L, 2L, 3L,
    14L, 15L, 24L,
    26L, 35L, 34L,
    9L, 17L, 16L,
    17L, 26L, 16L,
    35L, 42L, 34L,
    42L, 35L, 43L,
    38L, 50L, 45L,
    41L, 40L, 32L,
    47L, 40L, 41L,
    49L, 38L, 45L,
    49L, 37L, 38L,
    8L, 7L, 3L,
    8L, 14L, 7L,
    14L, 8L, 15L,
    15L, 8L, 25L,
    4L, 10L, 9L,
    10L, 17L, 9L,
    48L, 42L, 43L,
    48L, 49L, 45L,
    50L, 46L, 45L,
    46L, 50L, 47L,
    39L, 50L, 38L,
    50L, 39L, 47L,
    39L, 40L, 47L,
    35L, 36L, 43L,
    37L, 36L, 28L,
    23L, 24L, 32L,
    23L, 14L, 24L,
    14L, 23L, 7L,
    5L, 4L, 1L,
    27L, 35L, 26L,
    17L, 27L, 26L,
    27L, 19L, 28L,
    36L, 27L, 28L,
    27L, 36L, 35L,
    44L, 37L, 49L,
    48L, 44L, 49L,
    44L, 36L, 37L,
    44L, 48L, 43L,
    36L, 44L, 43L,
    30L, 21L, 22L,
    37L, 30L, 38L,
    31L, 23L, 32L,
    23L, 31L, 22L,
    40L, 31L, 32L,
    39L, 31L, 40L,
    31L, 30L, 22L,
    31L, 39L, 38L,
    30L, 31L, 38L,
    23L, 13L, 7L,
    13L, 23L, 22L,
    13L, 2L, 7L,
    21L, 13L, 22L,
    6L, 5L, 1L,
    5L, 6L, 12L,
    2L, 6L, 1L,
    13L, 6L, 2L,
    6L, 21L, 12L,
    6L, 13L, 21L,
    11L, 5L, 12L,
    5L, 11L, 4L,
    11L, 10L, 4L,
    10L, 11L, 19L,
    18L, 10L, 19L,
    27L, 18L, 19L,
    10L, 18L, 17L,
    18L, 27L, 17L,
    29L, 37L, 28L,
    29L, 30L, 37L,
    30L, 29L, 21L,
    20L, 11L, 12L,
    21L, 20L, 12L,
    29L, 20L, 21L,
    11L, 20L, 19L,
    19L, 20L, 28L,
    20L, 29L, 28L
  ), ncol = 3L, byrow = TRUE)

  # Aktive Kanten: Startknoten, Endknoten, maximale Zugkraft.
  active_bonds <- matrix(c(
    1, 2, 0.1626883646891389,
    2, 3, 0.1141079807619977,
    4, 5, 0.08525064832458949,
    5, 6, 0.06753172624568321,
    7, 8, 0.1160910443050405,
    9, 10, 0.1147607503840938,
    10, 11, 0.09619890022145454,
    11, 12, 0.01828077632384359,
    16, 17, 0.09625922430558363,
    17, 18, 0.1277454097449713,
    18, 19, 0.09952839472507594,
    20, 21, 0.01022405224341453,
    21, 22, 0.1727328103318788,
    22, 23, 0.2726715176550265,
    23, 24, 0.15733188257065,
    24, 25, 0.1053858434778916,
    26, 27, 0.136981566059478,
    27, 28, 0.06126902418291819,
    30, 31, 0.1219896026892606,
    31, 32, 0.1121269157594411,
    34, 35, 0.09219769345011211,
    35, 36, 0.09633874220444578,
    37, 38, 0.04160104870558497,
    38, 39, 0.2235009619291609,
    39, 40, 0.2512200118949475,
    40, 41, 0.06348962797160518,
    42, 43, 0.08916102660851868,
    43, 44, 0.07017054123306515,
    45, 46, 0.08168514108522061,
    46, 47, 0.1521348835336486,
    48, 49, 0.006619708306118094
  ), ncol = 3L, byrow = TRUE)
  colnames(reference) <- c("x", "y")
  colnames(active_bonds) <- c("from", "to", "peak_tension")
  list(reference = reference, triangles = triangles, active_bonds = active_bonds)
}

tissue50_load_model <- function(model_dir) {
  files <- c(
    "fields.R", "graph_geometry.R", "graph_conditions.R",
    "graph_discretization.R", "graph_fields.R", "graph_forces.R",
    "graph_ode_system.R", "graph_dmod2_model.R"
  )
  paths <- file.path(path.expand(model_dir), files)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("Diese Modelldateien fehlen: ", paste(missing, collapse = ", "),
         ". Gib ihren Ordner als model_dir an.", call. = FALSE)
  }
  model <- new.env(parent = globalenv())
  for (path in paths) sys.source(path, envir = model)
  model
}

tissue50_mesh_geometry <- function(reference, triangles) {
  a <- reference[triangles[, 1L], , drop = FALSE]
  ab <- reference[triangles[, 2L], , drop = FALSE] - a
  ac <- reference[triangles[, 3L], , drop = FALSE] - a
  area <- (ab[, 1L] * ac[, 2L] - ab[, 2L] * ac[, 1L]) / 2
  if (any(area <= 0)) {
    stop("Referenzdreiecke müssen positiv orientiert sein.", call. = FALSE)
  }

  volume <- numeric(nrow(reference))
  for (i in seq_len(nrow(triangles))) {
    vertices <- triangles[i, ]
    volume[vertices] <- volume[vertices] + area[i] / 3
  }

  sides <- rbind(triangles[, c(1L, 2L)], triangles[, c(2L, 3L)],
                 triangles[, c(3L, 1L)])
  ordered <- cbind(pmin(sides[, 1L], sides[, 2L]), pmax(sides[, 1L], sides[, 2L]))
  keys <- paste(ordered[, 1L], ordered[, 2L], sep = "_")
  edges <- unique(ordered)
  boundary <- sides[!duplicated(keys) & !duplicated(keys, fromLast = TRUE), ]
  outline <- integer(nrow(boundary) + 1L)
  outline[1L] <- boundary[1L, 1L]
  for (i in seq_len(nrow(boundary))) {
    outline[i + 1L] <- boundary[match(outline[i], boundary[, 1L]), 2L]
  }
  stopifnot(outline[1L] == tail(outline, 1L), !anyDuplicated(head(outline, -1L)))
  list(volume = volume, edges = edges, outline = outline)
}

simulate_tissue50 <- function(
    model_dir = ".",
    n_cycles = 5L,
    period = 1,
    duty = 0.44,
    tension_scale = 1,
    samples_per_cycle = 120L,
    E = NULL,
    D = NULL
) {
  stopifnot(length(n_cycles) == 1L, is.finite(n_cycles),
            n_cycles >= 1, n_cycles == floor(n_cycles),
            length(samples_per_cycle) == 1L, is.finite(samples_per_cycle),
            samples_per_cycle >= 20, samples_per_cycle == floor(samples_per_cycle),
            length(tension_scale) == 1L, is.finite(tension_scale), tension_scale >= 0)
  model <- tissue50_load_model(model_dir)
  pacing <- as.list(model$pacing_parameters(list(
    pace_period = period, pace_duty = duty, pace_start = 0
  )))

  mesh <- tissue50_mesh()
  X <- mesh$reference
  triangles <- mesh$triangles
  bonds <- mesh$active_bonds
  geometry <- tissue50_mesh_geometry(X, triangles)
  edges_index <- geometry$edges
  ids <- sprintf("n%02d", seq_len(nrow(X)))
  rownames(X) <- ids

  # Keine Einspannung oder Rückstellkraft gegen den Raum.
  nodes <- setNames(lapply(seq_along(ids), function(i) {
    list(reference = X[i, ], properties = list(volume = geometry$volume[i]))
  }), ids)

  edge_ids <- paste(ids[edges_index[, 1L]], ids[edges_index[, 2L]], sep = "_")
  active_ids <- paste(ids[bonds[, "from"]], ids[bonds[, "to"]], sep = "_")
  active_index <- match(active_ids, edge_ids)
  stopifnot(!anyNA(active_index), !anyDuplicated(active_index),
            all(bonds[, "peak_tension"] > 0),
            all(X[bonds[, "from"], "y"] == X[bonds[, "to"], "y"]))
  peak_tension <- numeric(nrow(edges_index))
  peak_tension[active_index] <- bonds[, "peak_tension"]

  edges <- setNames(lapply(seq_len(nrow(edges_index)), function(i) {
    edge <- list(from = ids[edges_index[i, 1L]], to = ids[edges_index[i, 2L]])
    if (peak_tension[i] > 0) {
      coefficient <- formatC(peak_tension[i], digits = 16, format = "g",
                             decimal.mark = ".")
      edge$properties <- list(active = TRUE,
                              tension = paste(coefficient, "* tension_scale"))
    }
    edge
  }), edge_ids)

  graph <- model$create_model_graph(nodes, edges)
  # Isotrope Materialparameter für dieses Beispiel. E und D können wie
  # gewohnt über prepare_graph_fields() pro Knoten vorgegeben werden.
  fields <- model$prepare_graph_fields(
    graph, E = E, D = D, kappa = 0, pacing = pacing,
    parameter_values = c(
      lambda_E = 0.47, mu_E = 1, lambda_D = 0.47 * 0.115, mu_D = 0.115,
      rho = 0.007, tension_scale = tension_scale
    )
  )
  operators <- model$build_graph_operators(graph)
  ode <- model$build_graph_ode_system(graph, operators = operators, fields = fields)
  times <- seq(0, n_cycles * period, length.out = n_cycles * samples_per_cycle + 1L)

  message("Kompiliere das 50-Knoten-Modell mit dMod2 ...")
  compiled <- model$compile_graph_dmod2(ode, times = times)
  message("Integriere die Graphgleichungen ...")
  result <- model$simulate_graph_dmod2(compiled)

  # Die Modellschnittstelle liefert alle Knoten je Zeitpunkt in Eingabereihenfolge.
  positions <- result$positions
  stopifnot(identical(as.character(positions$node), rep(ids, times = length(times))),
            identical(positions$time, rep(times, each = length(ids))))
  x <- matrix(positions$x, nrow = length(ids))
  y <- matrix(positions$y, nrow = length(ids))

  # B hat knotenweise die Reihenfolge (xx, yx, xy, yy).
  # Seine Eingabe ordnet x- und y-Verschiebung je Knoten nebeneinander an.
  n <- length(ids)
  u <- matrix(0, nrow = 2L * n, ncol = length(times))
  u[seq.int(1L, 2L * n, by = 2L), ] <- sweep(x, 1L, X[, "x"], "-")
  u[seq.int(2L, 2L * n, by = 2L), ] <- sweep(y, 1L, X[, "y"], "-")
  strain_x <- as.matrix(operators$B %*% u)[seq.int(1L, 4L * n, by = 4L), , drop = FALSE]
  triangle_strain <- (strain_x[triangles[, 1L], ] + strain_x[triangles[, 2L], ] +
                      strain_x[triangles[, 3L], ]) / 3
  width <- apply(x, 2L, function(xx) diff(range(xx)))
  reference_width <- diff(range(X[, "x"]))

  result$width <- data.frame(time = times, width = width,
                             change_pct = 100 * (width / reference_width - 1))
  result$mesh <- list(reference = X, triangles = triangles, edges = edges_index,
                      active_bonds = bonds, outline = geometry$outline)
  result$frames <- list(x = x, y = y, triangle_strain = triangle_strain,
                        pulse = model$pacing_pulse(times, pacing))
  result$pacing <- pacing
  result$n_cycles <- n_cycles
  result$tension_scale <- tension_scale
  result
}

animate_tissue50 <- function(
    demo50,
    file = "kontraktion_50_knoten.mp4",
    fps = 30L,
    playback_seconds = 12,
    ffmpeg = Sys.which("ffmpeg")
) {
  if (!nzchar(ffmpeg)) {
    stop("MP4-Export braucht ffmpeg mit libx264 (unter Ubuntu: sudo apt install ffmpeg).",
         call. = FALSE)
  }
  stopifnot(length(fps) == 1L, is.finite(fps), fps >= 1, fps == floor(fps),
            length(playback_seconds) == 1L, is.finite(playback_seconds),
            playback_seconds > 0)

  output <- path.expand(file)
  if (!dir.exists(dirname(output))) {
    stop("Der Zielordner existiert nicht: ", dirname(output), call. = FALSE)
  }
  frame_dir <- tempfile("tissue50_frames_")
  dir.create(frame_dir)
  on.exit(unlink(frame_dir, recursive = TRUE), add = TRUE)
  temp_video <- tempfile(".tissue50_", tmpdir = dirname(output), fileext = ".mp4")
  on.exit(unlink(temp_video), add = TRUE)

  x <- demo50$frames$x
  y <- demo50$frames$y
  strain <- demo50$frames$triangle_strain
  times <- demo50$width$time
  delta <- demo50$width$change_pct
  X <- demo50$mesh$reference
  outline <- demo50$mesh$outline
  triangles <- demo50$mesh$triangles
  polygon_index <- as.vector(t(cbind(triangles, NA_integer_)))
  edges <- demo50$mesh$edges
  bonds <- demo50$mesh$active_bonds
  active_from <- bonds[, "from"]
  active_to <- bonds[, "to"]
  peak <- bonds[, "peak_tension"]
  force_size <- sqrt(peak / max(peak))
  period <- demo50$pacing$pace_period
  duty <- demo50$pacing$pace_duty
  n_cycles <- demo50$n_cycles
  phase_starts <- seq_len(n_cycles) * period - period
  pulse <- demo50$frames$pulse
  if (demo50$tension_scale == 0) pulse[] <- 0
  frame_indices <- round(seq(1, length(times),
                             length.out = max(2, round(fps * playback_seconds))))

  bg <- "#F8F4EB"
  ink <- "#1B3331"
  muted <- "#52645E"
  teal <- "#255E57"
  ref <- "#7C8A83"
  orange <- "#A64022"
  palette <- grDevices::colorRampPalette(c("#DFE8D8", "#9AC1AD", "#4D8E81", "#1C5B55"))(100L)
  tissue_xlim <- extendrange(c(X[, "x"], x), f = 0.07)
  tissue_ylim <- extendrange(c(X[, "y"], y), f = 0.07)
  chart_ylim <- c(min(-3, min(delta) - 0.9), max(1, max(delta) + 0.5))
  percent <- function(value) {
    if (abs(value) < 0.05) value <- 0
    paste0(formatC(value, format = "f", digits = 1L, decimal.mark = ","), " %")
  }

  blank_panel <- function() {
    plot.new()
    plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  }

  draw_frame <- function(i) {
    layout(matrix(c(1, 1, 2, 3, 4, 4), ncol = 2L, byrow = TRUE),
           widths = c(3.5, 1), heights = c(0.18, 0.56, 0.26))
    par(bg = bg, fg = ink, col = ink, family = "sans")

    par(mai = c(0.02, 0.67, 0.20, 0.50))
    blank_panel()
    text(0, 0.80, "KELVIN–VOIGT / GRAPHSIMULATION", adj = 0,
         cex = 0.78, col = teal, font = 2)
    text(0, 0.42, "Kontraktion eines Gewebeflecks", adj = 0,
         cex = 2.50, family = "serif")
    text(0, 0.10, paste("50 Knoten  ·  horizontale Zugkräfte  ·",
                        n_cycles, "Kontraktionszyklen"),
         adj = 0, cex = 0.90, col = muted)

    par(mai = c(0.11, 0.33, 0.04, 0.08))
    plot.new()
    plot.window(tissue_xlim, tissue_ylim, xaxs = "i", yaxs = "i", asp = 1)
    lines(X[outline, ], col = ref, lwd = 1.6, lty = 2)
    local_shortening <- pmin(1, pmax(0, -strain[, i]) / 0.125)
    fill <- palette[1L + floor(99 * local_shortening)]
    xx <- x[, i]
    yy <- y[, i]
    polygon(xx[polygon_index], yy[polygon_index], col = fill, border = NA)
    segments(xx[edges[, 1L]], yy[edges[, 1L]], xx[edges[, 2L]], yy[edges[, 2L]],
             col = grDevices::adjustcolor("#4A766D", alpha.f = 0.58), lwd = 0.65)
    lines(xx[outline], yy[outline], col = teal, lwd = 1.5)
    segments(xx[active_from], yy[active_from], xx[active_to], yy[active_to],
             col = grDevices::adjustcolor(orange, alpha.f = 0.25 + 0.70 * pulse[i]),
             lwd = 0.85 + force_size * (0.45 + 1.9 * pulse[i]))
    points(xx, yy, pch = 21, bg = ink, col = bg, lwd = 0.55, cex = 0.66)

    par(mai = c(0.11, 0.05, 0.16, 0.40))
    blank_panel()
    cycle <- min(floor(times[i] / period) + 1L, n_cycles)
    text(0, 0.87, "BREITENÄNDERUNG", adj = 0, cex = 0.73, col = muted, font = 2)
    text(0, 0.72, percent(delta[i]), adj = 0, cex = 2.35, col = teal, family = "serif")
    text(0, 0.61, "gegenüber der Ausgangsform", adj = 0, cex = 0.70, col = muted)
    segments(0, 0.54, 1, 0.54, col = "#DCDDD2")
    text(0, 0.46, sprintf("ZYKLUS %d / %d", cycle, n_cycles), adj = 0,
         cex = 0.72, font = 2)
    clock <- formatC(times[i], format = "f", digits = 2L, decimal.mark = ",")
    text(1, 0.46, paste(clock, "s"), adj = 1, cex = 0.72)
    phase <- if (pulse[i] > 1e-8) "Aktive Zugkräfte" else "Entspannung"
    text(0, 0.37, phase, adj = 0, cex = 0.74,
         col = if (pulse[i] > 1e-8) orange else muted)
    segments(0, 0.29, 1, 0.29, col = "#DCDDD2")
    segments(0, 0.22, 0.16, 0.22, col = orange, lwd = 2)
    text(0.22, 0.22, "Aktive Kante", adj = 0, cex = 0.72, col = muted)
    segments(0, 0.14, 0.16, 0.14, col = ref, lty = 2, lwd = 1.6)
    text(0.22, 0.14, "Referenzkontur", adj = 0, cex = 0.72, col = muted)
    text(0, 0.045, "Dunkelgrün: stärkere lokale\nVerkürzung in x-Richtung",
         adj = 0, cex = 0.67, col = muted)

    par(mai = c(0.42, 0.76, 0.35, 0.50))
    plot.new()
    plot.window(range(times), chart_ylim, xaxs = "i", yaxs = "i")
    if (demo50$tension_scale > 0) {
      rect(phase_starts, chart_ylim[1L], phase_starts + period * duty,
           chart_ylim[2L], col = "#F1E1CB", border = NA)
    }
    ticks <- pretty(chart_ylim, n = 3)
    abline(h = ticks, col = "#DCDDD2", lwd = 0.75)
    lines(times, delta, col = "#92AEA5", lwd = 1.2)
    lines(times[seq_len(i)], delta[seq_len(i)], col = teal, lwd = 2)
    abline(v = times[i], col = "#7B9A92", lwd = 0.85)
    points(times[i], delta[i], pch = 21, bg = teal, col = bg, cex = 0.82)
    axis(1L, at = seq(0, max(times), length.out = min(n_cycles, 8L) + 1L),
         col.axis = muted, col = NA, cex.axis = 0.76, mgp = c(2, 0.35, 0))
    axis(2L, at = ticks, labels = paste(ticks, "%"), las = 1, col.axis = muted,
         col = NA, cex.axis = 0.76, mgp = c(2, 0.36, 0))
    mtext("Horizontale Breite über die Zeit", side = 3L, line = 0.5,
          adj = 0, family = "serif", cex = 1.17, col = ink)
    mtext("Simulationszeit (s)", side = 1L, line = 1.2, adj = 1,
          cex = 0.69, col = muted)
  }

  message("Zeichne ", length(frame_indices), " Bilder ...")
  png_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType")
  for (frame in seq_along(frame_indices)) {
    frame_path <- file.path(frame_dir, sprintf("frame_%05d.png", frame))
    grDevices::png(frame_path, width = 1440, height = 900, res = 120,
                   bg = bg, type = png_type)
    tryCatch(draw_frame(frame_indices[frame]), finally = grDevices::dev.off())
  }

  args <- c("-hide_banner", "-loglevel", "error", "-y", "-framerate", fps,
            "-start_number", "1", "-i", shQuote(file.path(frame_dir, "frame_%05d.png")),
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
            "-movflags", "+faststart", shQuote(temp_video))
  status <- system2(ffmpeg, args)
  if (status != 0L || !file.exists(temp_video) || file.size(temp_video) <= 0) {
    stop("ffmpeg konnte das Video nicht schreiben.", call. = FALSE)
  }
  if (!file.rename(temp_video, output) && !file.copy(temp_video, output, overwrite = TRUE)) {
    stop("Das Video konnte nicht unter ", output, " gespeichert werden.", call. = FALSE)
  }
  output <- normalizePath(output)
  message("Animation: ", output)
  invisible(output)
}
