REF <- "G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/wt_main"
x <- readRDS("G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/work/c3/logs/dump_MST_Thomas_5d_K5.rds")
source(file.path(REF, "R/general_functions/Uni-Gau_cls.R"))
suppressMessages({library(MASS); library(igraph)})
rpoisball.unit <- rpoisball_unit
source(file.path(REF, "R/general_functions/ratio2.R"))
source(file.path(REF, "simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/MST_Outlier.R"))
set.seed(1234)
d <- 5; kappa1 <- 0; kappa2 <- 6; mu1 <- ratio[3]; mu2 <- ratio[3]; expand1 <- 0; expand2 <- 0; r <- 0.1; scale <- 0.005; slen <- 1; kappa_O <- 20
mine <- lapply(1:5, function(k) { ds <- Uni.Gau_cls(d, kappa1, r, mu1, expand1, kappa2, scale, mu2, expand2, slen, kappa_O); rbind(ds$Matérn_children, ds$Thomas_children, ds$noise, ds$Outlier) })
for (k in 1:5) cat("rep", k, "data identical to driver dump:", isTRUE(all.equal(unname(mine[[k]]), unname(x$data.list[[k]]))), " dims", paste(dim(mine[[k]]), collapse="x"), "\n")
l1 <- MST_Outlier(x$data.list[[2]], 0.04, 1.4)
cat("labels on the driver's rep-2 data, thresh 1.4, cont 0.04: zeros =", sum(l1 == 0), " zeros among last 23 =", sum(tail(l1, 23) == 0), "\n")
cat("driver's own labels: zeros =", sum(x$labels_list[[2]] == 0), "\n")
cat("identical labels:", identical(unname(l1), unname(x$labels_list[[2]])), "\n")
l2 <- MST_Outlier(x$data.list[[2]], 0.04, 1.2)
cat("thresh 1.2 -> zeros =", sum(l2 == 0), "zeros among last 23 =", sum(tail(l2, 23) == 0), "\n")
