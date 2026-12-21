# c3_dimnames_mechanism.R -- why MST_Outlier.R gives different labels for the same numbers with and without dimnames.
# Uses replicate 2 of the Thomas d=5 stream (dump from c3_run_driver.R with C3_DUMP). Single process, short.
suppressMessages(library(igraph))
REF <- "G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/wt_main"
source(file.path(REF, "simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/MST_Outlier.R"))
x <- readRDS("G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/work/c3/logs/dump_MST_Thomas_5d_K5.rds")
B <- x$data.list[[2]]; A <- unname(B)
for (nm in c("with dimnames (driver)", "unname()")) {
  D <- if (nm == "unname()") A else B
  g <- graph_from_adjacency_matrix(as.matrix(dist(D)), mode = "undirected", weighted = TRUE)
  m <- mst(g); e <- ends(m, E(m))
  cat(sprintf("%-24s vertex attr 'name': %s | unique names %d of %d | class(ends) = %s | e[1,] = %s\n", nm, "name" %in% vertex_attr_names(g),
              if ("name" %in% vertex_attr_names(g)) length(unique(V(g)$name)) else NA_integer_, vcount(g), class(e[1, 1]), paste(e[1, ], collapse = ",")))
  # number of edges for which the adjacency test (sum(row == end1 | row == end2) == 1) is TRUE for the first edge
  e1 <- e[1, ]; adj <- apply(e, 1, function(row) sum(row == e1[1] | row == e1[2]) == 1)
  cat(sprintf("%-24s edges counted as adjacent to edge 1: %d of %d\n", nm, sum(adj), nrow(e)))
  cat(sprintf("%-24s MST_Outlier(0.04, 1.4): %d zero labels\n", nm, sum(MST_Outlier(D, 0.04, 1.4) == 0)))
}
