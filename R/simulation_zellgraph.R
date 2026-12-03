# Kelvin–Voigt simulation with bilateral shortening and a maintained plateau.
# Run in the directory of the graph model modules used by the earlier demo.
# source("simulation_zellgraph_plateau.R")
# cell <- simulate_cell_image()
# animate_cell_image(cell)
#
# stiffness_scale multiplies E. D = relaxation_time * E.
# density is the effective inertia of this synthetic example.
# Between 0.15 and 0.40 s the cell holds its contracted shape, then relaxes by 0.65 s.
# With the default pacing, ffmpeg encodes four cycles of 1 s at half speed.

# Refined reference mesh of the relaxed image.
cell_image_mesh <- function() {
  # Pixel coordinates in the relaxed image. Rows are node IDs.
  pixels <- matrix(c(
    67, 29,
    109, 27,
    151, 25,
    196.5, 25,
    242, 25,
    272, 31.5,
    302, 38,
    361, 51.5,
    420, 65,
    465, 71.5,
    510, 78,
    547.5, 83,
    585, 88,
    635, 105,
    685, 135,
    717, 161,
    730, 199,
    732, 252,
    724.5, 282,
    717, 312,
    686, 334,
    655, 343.5,
    624, 353,
    574, 351,
    522, 330,
    468, 310,
    437.5, 306.5,
    407, 303,
    370, 299.5,
    333, 296,
    298, 299.5,
    263, 303,
    219, 308,
    163, 297,
    108, 277,
    89, 240,
    74, 184,
    48, 158,
    27, 143,
    28, 110,
    58, 79,
    113, 72,
    194, 72,
    281, 72,
    356, 72,
    86, 122,
    151, 122,
    234, 122,
    303, 122,
    380, 122,
    458, 122,
    541, 122,
    613, 122,
    111, 173,
    221, 173,
    295, 173,
    374, 173,
    453, 173,
    530, 173,
    601, 173,
    673, 173,
    137, 225,
    211, 225,
    296, 225,
    376, 225,
    451, 225,
    530, 225,
    604, 225,
    677, 225,
    154, 272,
    199, 272,
    281, 272,
    353, 272,
    430, 272,
    514, 272,
    608, 272,
    677, 272,
    565, 315,
    614, 315,
    673, 315,
    228, 148,
    216, 199,
    205, 249,
    209, 294,
    603, 199,
    606, 249,
    611, 294,
    619, 334,
    168, 173,
    334, 199,
    490, 199,
    412, 199,
    415, 148,
    493, 148,
    559, 272,
    237, 72,
    337, 148,
    262, 199,
    247, 249,
    193, 122,
    562, 199,
    153, 72,
    571, 148,
    643, 148,
    475, 272,
    646, 199,
    265, 148,
    643, 249,
    325, 249,
    403, 249,
    321, 72,
    172, 225,
    404, 97,
    644, 294,
    260, 97,
    133, 148,
    712, 225,
    536, 294,
    694, 199,
    212, 97,
    440, 97,
    175, 47,
    482, 97,
    387, 72,
    134, 97,
    170, 97,
    338, 97,
    217, 47,
    511, 122,
    55, 122,
    154, 199,
    493, 249,
    229, 272,
    385, 272,
    497, 315,
    124, 199,
    115, 122,
    577, 249
  ), ncol = 2L, byrow = TRUE)
  
  # Each row is one triangle, used for adjacency and nodal area.
  triangles <- matrix(c(
    35L, 70L, 62L,
    70L, 35L, 34L,
    36L, 62L, 136L,
    62L, 36L, 35L,
    62L, 70L, 112L,
    34L, 84L, 71L,
    84L, 34L, 33L,
    83L, 70L, 71L,
    133L, 83L, 71L,
    83L, 99L, 63L,
    71L, 70L, 34L,
    112L, 70L, 83L,
    37L, 136L, 54L,
    37L, 36L, 136L,
    54L, 46L, 37L,
    37L, 46L, 38L,
    131L, 54L, 136L,
    131L, 82L, 89L,
    63L, 112L, 83L,
    54L, 89L, 116L,
    54L, 131L, 89L,
    131L, 112L, 82L,
    55L, 81L, 89L,
    112L, 63L, 82L,
    131L, 136L, 62L,
    112L, 131L, 62L,
    137L, 54L, 116L,
    133L, 71L, 84L,
    33L, 32L, 133L,
    133L, 72L, 99L,
    72L, 133L, 32L,
    32L, 31L, 72L,
    99L, 83L, 133L,
    73L, 72L, 30L,
    73L, 30L, 29L,
    73L, 134L, 110L,
    30L, 72L, 31L,
    72L, 73L, 109L,
    63L, 98L, 82L,
    99L, 64L, 63L,
    55L, 98L, 56L,
    98L, 55L, 82L,
    64L, 98L, 63L,
    82L, 55L, 89L,
    109L, 65L, 64L,
    99L, 72L, 109L,
    56L, 90L, 57L,
    56L, 98L, 90L,
    90L, 64L, 65L,
    107L, 55L, 56L,
    65L, 92L, 90L,
    90L, 98L, 64L,
    109L, 64L, 99L,
    81L, 116L, 89L,
    73L, 29L, 134L,
    133L, 84L, 33L,
    97L, 56L, 57L,
    39L, 130L, 40L,
    39L, 38L, 130L,
    46L, 41L, 130L,
    130L, 41L, 40L,
    46L, 130L, 38L,
    137L, 47L, 125L,
    47L, 137L, 116L,
    126L, 47L, 100L,
    47L, 126L, 125L,
    116L, 100L, 47L,
    46L, 137L, 42L,
    46L, 54L, 137L,
    125L, 42L, 137L,
    41L, 42L, 1L,
    41L, 46L, 42L,
    2L, 1L, 42L,
    42L, 3L, 2L,
    102L, 126L, 43L,
    102L, 42L, 125L,
    102L, 122L, 3L,
    122L, 102L, 43L,
    122L, 43L, 128L,
    3L, 122L, 4L,
    43L, 126L, 120L,
    102L, 3L, 42L,
    126L, 102L, 125L,
    126L, 100L, 120L,
    48L, 120L, 100L,
    48L, 81L, 107L,
    96L, 128L, 43L,
    115L, 96L, 120L,
    120L, 48L, 115L,
    48L, 100L, 81L,
    97L, 107L, 56L,
    107L, 97L, 49L,
    49L, 127L, 115L,
    115L, 48L, 49L,
    49L, 97L, 50L,
    96L, 115L, 44L,
    50L, 127L, 49L,
    49L, 48L, 107L,
    81L, 55L, 107L,
    44L, 127L, 111L,
    96L, 6L, 5L,
    5L, 128L, 96L,
    5L, 4L, 128L,
    4L, 122L, 128L,
    44L, 111L, 7L,
    115L, 127L, 44L,
    111L, 8L, 7L,
    8L, 111L, 45L,
    124L, 8L, 45L,
    111L, 127L, 45L,
    44L, 7L, 6L,
    44L, 6L, 96L,
    113L, 127L, 50L,
    43L, 120L, 96L,
    116L, 81L, 100L,
    93L, 97L, 57L,
    74L, 28L, 27L,
    74L, 134L, 28L,
    28L, 134L, 29L,
    105L, 27L, 26L,
    25L, 78L, 135L,
    25L, 135L, 26L,
    78L, 87L, 118L,
    118L, 135L, 78L,
    25L, 24L, 78L,
    26L, 135L, 105L,
    118L, 75L, 135L,
    105L, 132L, 74L,
    74L, 110L, 134L,
    65L, 66L, 92L,
    66L, 65L, 110L,
    110L, 74L, 132L,
    65L, 109L, 110L,
    105L, 75L, 132L,
    75L, 105L, 135L,
    138L, 75L, 95L,
    138L, 132L, 75L,
    132L, 138L, 67L,
    132L, 67L, 66L,
    75L, 118L, 95L,
    132L, 66L, 110L,
    74L, 27L, 105L,
    66L, 67L, 91L,
    87L, 95L, 118L,
    73L, 110L, 109L,
    24L, 23L, 88L,
    79L, 88L, 22L,
    88L, 79L, 24L,
    23L, 22L, 88L,
    79L, 87L, 78L,
    22L, 21L, 80L,
    79L, 80L, 114L,
    20L, 80L, 21L,
    22L, 80L, 79L,
    77L, 80L, 20L,
    86L, 76L, 108L,
    76L, 138L, 95L,
    138L, 68L, 67L,
    86L, 138L, 76L,
    76L, 87L, 114L,
    95L, 87L, 76L,
    80L, 77L, 114L,
    77L, 20L, 19L,
    69L, 108L, 77L,
    108L, 76L, 77L,
    18L, 77L, 19L,
    68L, 86L, 108L,
    77L, 76L, 114L,
    87L, 79L, 114L,
    68L, 138L, 86L,
    78L, 24L, 79L,
    18L, 117L, 77L,
    58L, 93L, 57L,
    66L, 91L, 92L,
    50L, 93L, 51L,
    97L, 93L, 50L,
    58L, 94L, 93L,
    92L, 58L, 57L,
    59L, 94L, 58L,
    67L, 101L, 91L,
    51L, 94L, 129L,
    93L, 94L, 51L,
    103L, 94L, 59L,
    58L, 91L, 59L,
    58L, 92L, 91L,
    51L, 121L, 113L,
    113L, 121L, 9L,
    51L, 113L, 50L,
    124L, 9L, 8L,
    9L, 124L, 113L,
    121L, 10L, 9L,
    45L, 113L, 124L,
    129L, 52L, 11L,
    129L, 94L, 52L,
    10L, 123L, 11L,
    123L, 10L, 121L,
    11L, 123L, 129L,
    52L, 12L, 11L,
    123L, 121L, 51L,
    123L, 51L, 129L,
    103L, 52L, 94L,
    45L, 127L, 113L,
    101L, 68L, 85L,
    91L, 101L, 59L,
    60L, 85L, 106L,
    85L, 60L, 101L,
    68L, 106L, 85L,
    60L, 103L, 59L,
    69L, 117L, 119L,
    117L, 69L, 77L,
    106L, 61L, 60L,
    119L, 106L, 69L,
    17L, 119L, 117L,
    61L, 106L, 119L,
    117L, 18L, 17L,
    68L, 108L, 69L,
    69L, 106L, 68L,
    16L, 119L, 17L,
    53L, 13L, 52L,
    60L, 104L, 103L,
    12L, 52L, 13L,
    53L, 14L, 13L,
    103L, 53L, 52L,
    61L, 16L, 15L,
    16L, 61L, 119L,
    14L, 104L, 15L,
    104L, 14L, 53L,
    15L, 104L, 61L,
    103L, 104L, 53L,
    61L, 104L, 60L,
    59L, 101L, 60L,
    101L, 67L, 68L,
    57L, 90L, 92L
  ), ncol = 3L, byrow = TRUE)
  
  # From, to and peak tension at unit stiffness.
  active <- matrix(c(
    4, 5, 0.0055876912551,
    17, 119, 0.0388375503524,
    42, 102, 0.00280544491058,
    43, 96, 0.012552460812,
    43, 102, 0.00471182697881,
    44, 96, 0.0167020778125,
    44, 111, 0.0167998176369,
    45, 111, 0.0232547299415,
    45, 124, 0.00800484367031,
    46, 130, 0.00158924812854,
    46, 137, 0.00789248924114,
    47, 100, 0.0158367361625,
    47, 137, 0.0151796751354,
    48, 49, 0.00937060208872,
    48, 100, 0.0310847463575,
    49, 50, 0.019191052282,
    50, 51, 0.0248489910102,
    51, 129, 0.0285166807697,
    52, 53, 0.0154648059378,
    52, 129, 0.0248604978398,
    54, 89, 0.0010608761014,
    55, 56, 0.070822749395,
    55, 89, 0.00995953718676,
    56, 57, 0.0708863855271,
    57, 58, 0.0717327855962,
    58, 59, 0.0681532366658,
    59, 60, 0.0618196405235,
    60, 61, 0.0270830252914,
    62, 112, 0.000204855959933,
    63, 112, 0.00941452469485,
    64, 65, 0.00297624078864,
    65, 66, 0.00865533146695,
    66, 67, 0.00859586071342,
    67, 68, 0.00701342971086,
    68, 69, 0.0364091710145,
    69, 117, 0.0216150713941,
    70, 71, 0.00276986092079,
    72, 73, 0.00858401804185,
    72, 133, 0.00332863819275,
    73, 134, 0.0254053519573,
    74, 105, 0.035672472619,
    74, 134, 0.0397258841212,
    75, 95, 0.0500441269592,
    75, 105, 0.0555936250588,
    76, 77, 0.0408821614268,
    76, 95, 0.0613422808179,
    78, 79, 0.030663548293,
    78, 135, 0.0199953933224,
    79, 80, 0.0361983009453,
    81, 107, 0.0164788522682,
    81, 116, 0.00279862619828,
    82, 98, 0.0187208116308,
    82, 131, 0.00111390214215,
    83, 99, 0.0333690961848,
    85, 101, 0.0354265319251,
    85, 106, 0.0553316727084,
    86, 108, 0.0250567620104,
    86, 138, 0.00324562696579,
    87, 114, 0.0359613094936,
    87, 118, 0.020163143736,
    90, 92, 0.0254447510213,
    90, 98, 0.0234991756839,
    91, 92, 0.0240062480471,
    91, 101, 0.0213480164708,
    93, 94, 0.0274807509798,
    93, 97, 0.0253529475596,
    94, 103, 0.0384335391628,
    97, 107, 0.0206355173798,
    99, 109, 0.0267860117314,
    103, 104, 0.0330201875805,
    106, 119, 0.0475994611039,
    109, 110, 0.027828564638,
    110, 132, 0.0157046557929,
    113, 121, 0.00555118098318,
    113, 127, 0.0162286114264,
    115, 120, 0.025341965925,
    115, 127, 0.0234830572121,
    120, 126, 0.00998381863489,
    121, 123, 0.0138906235613,
    122, 128, 0.00259789312048,
    125, 126, 0.00264642645419
  ), ncol = 3L, byrow = TRUE)
  left <- c(48L, 55L, 63L, 71L, 33L, 81L, 82L, 83L, 84L)
  right <- c(60L, 68L, 76L, 79L, 23L, 85L, 86L, 87L, 88L)
  outline <- c(seq_len(41L), 1L)
  reference <- sweep(pixels, 2L, c(380, 190), "-") / 210
  reference[, 2L] <- -reference[, 2L]
  colnames(reference) <- c("x", "y")
  list(reference = reference, triangles = triangles, outline = outline,
       active = active, left = left, right = right)
}

# One smooth ramp up, a constant plateau, and a smooth ramp down.
cell_image_plateau_pacing <- function(symbol, end_time, period, rise, release, fall) {
  ease <- function(s) s^3 * (10 + s * (-15 + 6 * s))
  phase_limit <- release + fall
  if (phase_limit >= period) {
    stop("Anstieg, Haltephase und Abfall müssen in eine Periode passen.", call. = FALSE)
  }
  starts <- (seq_len(ceiling(end_time / period)) - 1L) * period
  ramp <- seq(0, 1, length.out = 151L)
  phase <- c(rise * ramp, release + fall * ramp)
  sample_time <- as.vector(outer(phase, starts, "+"))
  sample_value <- rep(c(ease(ramp), 1 - ease(ramp)), times = length(starts))
  keep <- sample_time < end_time
  landmarks <- c(0, rise / 2, rise, release, release + fall / 2, phase_limit)
  stops <- as.vector(outer(landmarks, starts, "+"))
  stops <- sort(unique(stops[stops > 0 & stops < end_time]))
  list(
    data = data.frame(name = symbol, time = c(sample_time[keep], end_time),
                      value = c(sample_value[keep], 0), stringsAsFactors = FALSE),
    stops = stops
  )
}

simulate_cell_image <- function(
    model_dir = ".",
    n_cycles = 4L,
    period = 1,
    rise = 0.105,
    release = 0.40,
    fall = 0.215,
    tension_scale = 1,
    stiffness_scale = 6,
    relaxation_time = 0.012,
    density = 0.000002,
    samples_per_cycle = 200L,
    outdir = NULL
) {
  stopifnot(length(n_cycles) == 1L, is.finite(n_cycles),
            n_cycles >= 1, n_cycles == floor(n_cycles),
            length(samples_per_cycle) == 1L, is.finite(samples_per_cycle),
            samples_per_cycle >= 20, samples_per_cycle == floor(samples_per_cycle),
            length(tension_scale) == 1L, is.finite(tension_scale), tension_scale >= 0,
            length(stiffness_scale) == 1L, is.finite(stiffness_scale), stiffness_scale > 0,
            length(relaxation_time) == 1L, is.finite(relaxation_time), relaxation_time > 0,
            length(density) == 1L, is.finite(density), density > 0,
            length(period) == 1L, is.finite(period), period > 0,
            length(rise) == 1L, is.finite(rise), rise > 0,
            length(release) == 1L, is.finite(release), release > rise,
            length(fall) == 1L, is.finite(fall), fall > 0,
            release + fall < period)
  files <- c(
    "fields.R", "graph_geometry.R", "graph_conditions.R",
    "graph_discretization.R", "graph_fields.R", "graph_forces.R",
    "graph_ode_system.R", "graph_dmod2_model.R"
  )
  paths <- file.path(path.expand(model_dir), files)
  missing <- files[!file.exists(paths)]
  if (length(missing)) {
    stop("Fehlende Modelldateien in ", model_dir, ": ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  model <- new.env(parent = globalenv())
  for (path in paths) sys.source(path, envir = model)
  
  mesh <- cell_image_mesh()
  X <- mesh$reference
  triangles <- mesh$triangles
  n <- nrow(X)
  ids <- sprintf("n%03d", seq_len(n))
  stopifnot(!any(mesh$left %in% mesh$right))
  
  # Lump each triangle's area equally to its three vertices.
  first <- X[triangles[, 1L], , drop = FALSE]
  ab <- X[triangles[, 2L], , drop = FALSE] - first
  ac <- X[triangles[, 3L], , drop = FALSE] - first
  area <- (ab[, 1L] * ac[, 2L] - ab[, 2L] * ac[, 1L]) / 2
  stopifnot(all(area > 0))
  volume <- numeric(n)
  for (i in seq_len(nrow(triangles))) {
    vertices <- triangles[i, ]
    volume[vertices] <- volume[vertices] + area[i] / 3
  }
  
  sides <- rbind(triangles[, c(1L, 2L)], triangles[, c(2L, 3L)], triangles[, c(3L, 1L)])
  mesh$edges <- unique(cbind(pmin(sides[, 1L], sides[, 2L]), pmax(sides[, 1L], sides[, 2L])))
  edge_from <- mesh$edges[, 1L]
  edge_to <- mesh$edges[, 2L]
  edge_ids <- paste(ids[edge_from], ids[edge_to], sep = "_")
  active_from <- mesh$active[, 1L]
  active_to <- mesh$active[, 2L]
  active_ids <- paste(ids[active_from], ids[active_to], sep = "_")
  active_index <- match(active_ids, edge_ids)
  stopifnot(!anyNA(active_index), all(X[active_from, "y"] == X[active_to, "y"]))
  
  tension <- numeric(nrow(mesh$edges))
  # Scale the active force with E to keep the shortening comparable.
  tension[active_index] <- tension_scale * stiffness_scale * mesh$active[, 3L]
  nodes <- setNames(lapply(seq_len(n), function(i) {
    list(reference = X[i, ], fixed = i %in% mesh$right, properties = list(volume = volume[i]))
  }), ids)
  edges <- setNames(lapply(seq_along(edge_ids), function(i) {
    list(from = ids[edge_from[i]], to = ids[edge_to[i]],
         properties = list(active = i %in% active_index, tension = tension[i]))
  }), edge_ids)
  graph <- model$create_model_graph(
    nodes, edges, rigid_groups = list(left_tube = list(nodes = ids[mesh$left]))
  )
  # Override pacing only in this simulation's module environment.
  model$graph_dmod2_pacing <- function(pacing, end_time) {
    cell_image_plateau_pacing(pacing$symbol, end_time, period, rise, release, fall)
  }
  pacing <- list(pace_period = period, pace_duty = (release + fall) / period, pace_start = 0)
  E <- model$graph_isotropic_tensor(2L, lambda = 0.47 * stiffness_scale, mu = stiffness_scale)
  D <- relaxation_time * E
  fields <- model$prepare_graph_fields(graph, E = E, D = D, rho = density,
                                       kappa = 0, pacing = pacing)
  ode <- model$build_graph_ode_system(graph, fields = fields)
  times <- seq(0, n_cycles * period, length.out = n_cycles * samples_per_cycle + 1L)
  # cppDE returns the exact event time when an output sample coincides with it.
  # Use the same floating-point value at those samples before matching results.
  for (event_time in model$graph_dmod2_pacing(ode$pacing, max(times))$stops) {
    tolerance <- 8 * .Machine$double.eps * max(1, abs(event_time))
    times[abs(times - event_time) <= tolerance] <- event_time
  }
  compiled <- model$compile_graph_dmod2(ode, times = times, outdir = outdir)
  result <- model$simulate_graph_dmod2(compiled)
  stopifnot(identical(result$positions$node, rep(ids, times = length(times))),
            identical(result$positions$time, rep(times, each = n)))
  
  result$graph <- graph
  result$mesh <- mesh
  result$times <- times
  result$protocol <- c(period = period, rise = rise, release = release, fall = fall)
  result$pulse <- stats::approx(compiled$forcing_data$time, compiled$forcing_data$value, times)$y
  result$x <- matrix(result$positions$x, nrow = n)
  result$y <- matrix(result$positions$y, nrow = n)
  result
}

animate_cell_image <- function(
    result,
    file = "zellgraph_kontraktion_plateau.gif",
    fps = 20L,
    speed = 0.5,
    ffmpeg = Sys.which("ffmpeg")
) {
  stopifnot(length(fps) == 1L, is.finite(fps), fps > 0, fps == floor(fps),
            length(speed) == 1L, is.finite(speed), speed > 0)
  if (!nzchar(ffmpeg)) stop("Für den GIF-Export wird ffmpeg benötigt.", call. = FALSE)
  
  output <- path.expand(file)
  if (!dir.exists(dirname(output))) stop("Der Zielordner existiert nicht.", call. = FALSE)
  frames_path <- tempfile("cell_frames_")
  dir.create(frames_path)
  on.exit(unlink(frames_path, recursive = TRUE), add = TRUE)
  temporary <- tempfile(".cell_", tmpdir = dirname(output), fileext = ".gif")
  on.exit(unlink(temporary), add = TRUE)
  
  mesh <- result$mesh
  edges <- mesh$edges
  free <- setdiff(seq_len(nrow(mesh$reference)), c(mesh$left, mesh$right))
  xlim <- extendrange(c(mesh$reference[, 1L], result$x), f = 0.046)
  ylim <- extendrange(c(mesh$reference[, 2L], result$y), f = 0.075)
  frame_count <- max(2L, round(diff(range(result$times)) * fps / speed))
  frame_indices <- round(seq(1, length(result$times), length.out = frame_count))
  png_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType")
  
  draw_frame <- function(i) {
    layout(matrix(1:2, ncol = 1L), heights = c(0.15, 0.85))
    par(mar = rep(0, 4L), xaxs = "i", yaxs = "i", family = "sans")
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    time_label <- formatC(result$times[i], digits = 2L, format = "f", decimal.mark = ",")
    text(0.065, 0.46, paste0("t = ", time_label, " s"), adj = 0, cex = 1.25, col = "#222222")
    
    plot.new()
    plot.window(xlim, ylim, asp = 1)
    xx <- result$x[, i]
    yy <- result$y[, i]
    polygon(xx[mesh$outline], yy[mesh$outline], col = "#F5F5F5", border = NA)
    segments(xx[edges[, 1L]], yy[edges[, 1L]], xx[edges[, 2L]], yy[edges[, 2L]],
             col = "#999999", lwd = 0.72)
    lines(xx[mesh$outline], yy[mesh$outline], col = "#222222", lwd = 1.7)
    points(xx[free], yy[free], pch = 16, col = "#333333", cex = 0.48)
    points(xx[mesh$left], yy[mesh$left], pch = 21, bg = "white", col = "#222222",
           cex = 0.91, lwd = 1.35)
    points(xx[mesh$right], yy[mesh$right], pch = 15, col = "#111111", cex = 0.86)
  }
  
  for (frame in seq_along(frame_indices)) {
    path <- file.path(frames_path, sprintf("frame_%05d.png", frame))
    grDevices::png(path, width = 900, height = 475, res = 120, bg = "white", type = png_type)
    tryCatch(draw_frame(frame_indices[frame]), finally = grDevices::dev.off())
  }
  
  palette_filter <- paste0("split[frames][source];[source]palettegen=max_colors=32[p];",
                           "[frames][p]paletteuse=dither=none")
  args <- c("-hide_banner", "-loglevel", "error", "-y", "-framerate", fps,
            "-start_number", 1L, "-i", shQuote(file.path(frames_path, "frame_%05d.png")),
            "-filter_complex_threads", 1L, "-filter_complex", shQuote(palette_filter),
            "-loop", 0L, shQuote(temporary))
  status <- system2(ffmpeg, args)
  if (status != 0L || !file.exists(temporary) || file.size(temporary) <= 0) {
    stop("ffmpeg konnte das GIF nicht schreiben.", call. = FALSE)
  }
  if (!file.rename(temporary, output) && !file.copy(temporary, output, overwrite = TRUE)) {
    stop("Das GIF konnte nicht unter ", output, " gespeichert werden.", call. = FALSE)
  }
  invisible(normalizePath(output))
}
