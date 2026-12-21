REF <- "G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/wt_main"
x <- readRDS("G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/work/c3/logs/dump_MST_Thomas_5d_K5.rds")
source(file.path(REF, "R/general_functions/Uni-Gau_cls.R"))
suppressMessages({library(MASS); library(igraph)})
source(file.path(REF, "simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/MST_Outlier.R"))
for (rep in 1:3) {
  a <- MST_Outlier(x$data.list[[rep]], 0.04, 1.4)
  b <- MST_Outlier(x$data.list[[rep]], 0.04, 1.4)
  cat("rep", rep, "same call twice identical:", identical(a, b), " zeros:", sum(a == 0), sum(b == 0), " driver:", sum(x$labels_list[[rep]] == 0), " equal driver:", identical(unname(a), unname(x$labels_list[[rep]])), "\n")
}
# with the variables of the variants script defined
scale <- 0.005; r <- 0.1; d <- 5
a <- MST_Outlier(x$data.list[[2]], 0.04, 1.4); cat("with scale/r/d defined: zeros", sum(a == 0), "\n")
cont <- 0.04; th <- 1.4
a <- MST_Outlier(x$data.list[[2]], cont, th); cat("with cont, th variables: zeros", sum(a == 0), "\n")
