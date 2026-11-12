#!/usr/bin/env Rscript
# 103_ns_baseline_driver.R -- run one Neyman-Scott baseline driver
# (simulations/outlier_detection/Algo_Compare_OutlierDetection/<method>/Simulation/Complex_Clusters/...)
# as written and keep its per-replicate results.
#
# Why: the baseline drivers print only the four means (their published values are the
# mean lines of the knitted .html files) and stop as committed (see below); this wrapper
# runs them unchanged, in one process, and keeps the per-replicate rows. A DBSCAN driver
# takes a few seconds, so tr1/100_rerun_driver.R's chunked resume is not needed.
#
# What it does, and the one thing it adds to the driver:
#   - defines rpoisball.unit as R/general_functions/Uni-Gau_cls.R's rpoisball_unit.
#     Uni-Gau_cls.R defines rpoisball_unit but its Neyman-Scott generator (line 114)
#     calls rpoisball.unit, which the baseline drivers never source (the proposed-method
#     drivers get it from R/ccds/Kest.R or NN_Dist_Est.R, whose bodies are identical);
#     the 2024 runs had it in the session. Without it the drivers stop.
#   - sources the driver in the global environment, as Rscript would (its own seed,
#     settings, detector and count function; its mean line is printed unchanged);
#   - writes the driver's per-replicate matrix `count.result` (one row per data set:
#     TPR, TNR, BA, F2) to --out, and <out>.done when finished.
# Usage (from the repository root):
#   Rscript revision_experiments/tr1/103_ns_baseline_driver.R --driver=<path from repo root> --out=<csv path>
suppressPackageStartupMessages(library(here))
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name) {
  h <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", name, "="), "", h) else NULL
}
DRIVER <- arg("driver"); OUT <- arg("out")
if (is.null(DRIVER) || is.null(OUT)) stop("usage: --driver=<path from repo root> --out=<csv path>")
path <- here::here(DRIVER)
stopifnot(file.exists(path), !file.exists(OUT))
source(here::here("R/general_functions/Uni-Gau_cls.R"))
rpoisball.unit <- rpoisball_unit
source(path, local = globalenv(), echo = FALSE)
stopifnot(exists("count.result"), ncol(count.result) == 4)
res <- data.frame(rep = seq_len(nrow(count.result)), count.result, row.names = NULL)
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
write.csv(res, OUT, row.names = FALSE)
cat(sprintf("driver %s: %d replicates; means TPR %.15g TNR %.15g BA %.15g F2 %.15g\n", DRIVER, nrow(res),
            mean(res[[2]]), mean(res[[3]]), mean(res[[4]]), mean(res[[5]])))
writeLines(format(Sys.time()), paste0(OUT, ".done"))
