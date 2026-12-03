# Im entpackten Projektordner ausführen: source("beispiel_3d.R")
for (datei in c("fields.R", "graph_geometry.R", "graph_conditions.R",
                "graph_discretization.R", "graph_fields.R", "graph_forces.R",
                "graph_ode_system.R", "graph_dmod2_model.R")) {
  source(datei)
}

# Drei Messspalten für eine Kette. x ist die einzige variable Koordinate.
kette <- create_model_graph(
  nodes = list(A = list(reference = c(0, 0, 0)),
               B = list(reference = c(1, 0, 0)),
               C = list(reference = c(2, 0, 0))),
  edges = list(AB = list(from = "A", to = "B"),
               BC = list(from = "B", to = "C"))
)
stopifnot(kette$dimension == 1L)

# Ein Tetraeder hat an jedem Knoten drei unabhängige Kantenrichtungen.
# A und B sind fest. Die starre Gruppe ABC kann um die Gerade AB rotieren.
# Die aktive Kante CD zieht C aus der ursprünglichen x-y-Ebene heraus.
knoten <- list(A = list(reference = c(0, 0, 0), fixed = TRUE),
               B = list(reference = c(1, 0, 0), fixed = TRUE),
               C = list(reference = c(0, 1, 0)),
               D = list(reference = c(0, 0, 1)))
kanten <- list(AB = list(from = "A", to = "B"),
               AC = list(from = "A", to = "C"),
               AD = list(from = "A", to = "D"),
               BC = list(from = "B", to = "C"),
               BD = list(from = "B", to = "D"),
               CD = list(from = "C", to = "D",
                         properties = list(active = TRUE, tension = 1)))
graph <- create_model_graph(knoten, kanten,
                            rigid_groups = list(ABC = list(nodes = c("A", "B", "C"))))
modell <- build_graph_ode_system(graph)
zeiten <- seq(0, 0.1, by = 0.01)
positionen <- simulate_graph_dmod2(compile_graph_dmod2(modell, zeiten))$positions
print(subset(positionen, node == "C", select = c(time, x, y, z)))

plot_graph_3d <- function(graph) {
  library(rgl)
  
  X <- graph$prepared$reference_position
  
  open3d()
  
  plot3d(
    X[, 1], X[, 2], X[, 3],
    type = "s",
    radius = 0.03,
    col = "black",
    xlab = "x",
    ylab = "y",
    zlab = "z",
    aspect = TRUE
  )
  
  for (edge in graph$edges) {
    segments3d(
      rbind(X[edge$from, ], X[edge$to, ]),
      col = "blue",
      lwd = 2
    )
  }
  
  text3d(X, texts = rownames(X), adj = 1.5)
}
