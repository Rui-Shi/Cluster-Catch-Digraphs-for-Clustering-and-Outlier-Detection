# c3_mst_variants.R -- MST outlier detector on the Neyman-Scott data of the driver MST/Simulation/Complex_Clusters/<proc>/<d>d_clx_cls.R
# (set.seed(1234), same generator and parameters as the driver), first K replicates, several (cont, thresh) variants.
# Single-threaded, sources only from REF (read-only); writes nothing but stdout (caller redirects into work/c3).
# Usage: Rscript c3_mst_variants.R <proc: Matern|Thomas|Mix> <d: 2|3|5|10|20|50|100> <K> "<cont:thresh;cont:thresh;...|driver>"
args <- commandArgs(trailingOnly = TRUE)
proc <- args[1]; d <- as.integer(args[2]); K <- as.integer(args[3])
REF <- "G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/wt_main"
ratiofile <- c(Matern = "ratio1.R", Thomas = "ratio2.R", Mix = "ratio3.R")[[proc]]
source(file.path(REF, "R/general_functions/Uni-Gau_cls.R"))
suppressMessages({library(MASS); library(igraph)})   # AFTER Uni-Gau_cls.R (spatstat), as in the drivers: igraph must mask spatstat, not the reverse
rpoisball.unit <- rpoisball_unit   # as tr1/103_ns_baseline_driver.R: the baseline drivers never source it (the 2024 session had it)
source(file.path(REF, "R/general_functions", ratiofile))
source(file.path(REF, "simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/MST_Outlier.R"))
source(file.path(REF, "simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/Ratio.R"))
di <- match(d, c(2, 3, 5, 10, 20, 50, 100))
kap <- list(Matern = c(6, 0), Thomas = c(0, 6), Mix = c(3, 3))[[proc]]
kappa1 <- kap[1]; kappa2 <- kap[2]
mu1 <- ratio[di]; mu2 <- ratio[di]; expand1 <- 0; expand2 <- 0; r <- 0.1; scale <- 0.005; slen <- 1; kappa_O <- 20
variants <- strsplit(args[4], ";")[[1]]
faithful <- Sys.getenv("C3_FAITHFUL", "1") == "1"
hasnames <- logical(K); anyvec <- logical(K)
set.seed(1234)
t0 <- Sys.time()
dat <- vector("list", K); num <- vector("list", K)
for (k in 1:K) {
  ds <- Uni.Gau_cls(d, kappa1, r, mu1, expand1, kappa2, scale, mu2, expand2, slen, kappa_O)
  cls1 <- ds$Matérn_children; cls2 <- ds$Thomas_children; cls3 <- ds$noise; outlier <- ds$Outlier
  m <- rbind(cls1, cls2, cls3, outlier)          # as the driver: rbind of SYMBOLS, so a one-row component (a vector) puts its symbol into dimnames
  dat[[k]] <- if (faithful) m else unname(m)     # faithful = the driver's matrix with its dimnames; otherwise dimnames dropped
  hasnames[k] <- !is.null(dimnames(m))
  anyvec[k] <- any(vapply(list(cls1, cls2, cls3, outlier), function(z) is.null(dim(z)), logical(1)))   # a one-row component is a plain vector
  num[[k]] <- ds$num
}
cat(sprintf("faithful (driver dimnames kept) = %s; data sets with non-NULL dimnames: %d of %d\n", faithful, sum(hasnames), K))
cat(sprintf("dimnames present in %d of %d data sets; a one-row (vector) component present in %d; both in %d\n", sum(hasnames), K, sum(anyvec), sum(hasnames & anyvec)))
if (Sys.getenv("C3_GENONLY") == "1") quit(save = "no")
cat(sprintf("generated %d data sets in %.1f s; mean n = %.1f, mean n0 = %.2f\n", K, as.numeric(difftime(Sys.time(), t0, units = "secs")),
            mean(sapply(num, function(x) x[1] + x[2])), mean(sapply(num, function(x) x[2]))))
for (v in variants) {
  if (v == "driver") { cont <- 0.04; th <- Ratio[di] } else { s <- as.numeric(strsplit(v, ":")[[1]]); cont <- s[1]; th <- s[2] }
  t1 <- Sys.time()
  res <- t(sapply(1:K, function(k) count_MST2(num[[k]][1], num[[k]][2], MST_Outlier(dat[[k]], cont, th))))
  if (v == "driver") { cat("first 5 replicates (TPR TNR BA F2):\n"); print(round(res[1:5, ], 6)); cat("n, n0 of first 5:", unlist(lapply(num[1:5], paste, collapse = "/")), "\n") }
  m <- colMeans(res); se <- apply(res, 2, sd) / sqrt(K)
  cat(sprintf("%s d=%d K=%d cont=%.3f thresh=%.3f : TPR %.4f (se %.4f) TNR %.4f (se %.4f) BA %.4f F2 %.4f  [%.1f s]\n", proc, d, K, cont, th, m[1], se[1], m[2], se[2], m[3], m[4],
              as.numeric(difftime(Sys.time(), t1, units = "secs"))))
}
