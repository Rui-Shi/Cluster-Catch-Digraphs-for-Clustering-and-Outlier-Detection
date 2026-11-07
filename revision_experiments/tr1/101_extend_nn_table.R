#!/usr/bin/env Rscript
# 101_extend_nn_table.R -- extend a shipped NND quantile table past its last entry.
#
# Why (user decision 2026-11-07): the UN-MCCD Neyman-Scott Thomas d = 100 driver, on its original seed
# 1234, generates one data set (replicate 2) of 1032 points, while R/NN-test_quantile/NN-test-simul_100d_999%.RData
# covers 1000; the descending radius search then reads missing entries and stops.
#
# What: entry m of an NND table is the lower (1 - level) quantile, over niter Monte Carlo draws, of the mean
# and of the median nearest-neighbour distance among m uniform points in the unit d-ball
# (NNDestP.simpois.lower.quant, R/ccds/NN_Dist_Est.R, shape "sphere"; the shipped d = 50 and 100 tables were made
# with niter = 10000, R/NN-test_quantile/50100d_999%.R). Each entry depends only on its own m, so entries
# L+1..to are simulated here on their own, with the original per-size body, and appended to the shipped entries
# 1..L, which are kept unchanged.
# Check: sizes L-9..L are simulated in the same way and compared with the shipped entries; they must agree up
# to Monte Carlo error.
#
# Usage (from the repository root):
#   Rscript revision_experiments/tr1/101_extend_nn_table.R --d=100 --level=999 --to=1032
#           [--niter=10000] [--cores=12] [--seed=20261107] [--out=<.RData>] [--csv=<.csv>]
# Output: R/NN-test_quantile/extended/NN-test-simul_<d>d_<level>%_n<to>.RData (`simul`, entries 1..to)
#         revision_experiments/results/tr1/rerun_fixidx/101_extend_<d>d_<level>_n<to>.csv (check and new entries)
# Reproducible for a fixed (niter, cores, seed): parLapply over a PSOCK cluster seeded by clusterSetRNGStream.

suppressPackageStartupMessages({ library(here); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  h <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", name, "="), "", h) else default
}
d     <- as.integer(arg("d"))
level <- arg("level")
TO    <- as.integer(arg("to"))
niter <- as.integer(arg("niter", "10000"))
cores <- as.integer(arg("cores", "12"))
seed  <- as.integer(arg("seed", "20261107"))
stopifnot(is.finite(d), !is.null(level), grepl("^[0-9]+$", level), is.finite(TO), niter >= 2, cores >= 1)
quant <- as.numeric(paste0("0.", level))                  # "999" -> 0.999, as in the file names
src <- here::here(sprintf("R/NN-test_quantile/NN-test-simul_%dd_%s%%.RData", d, level))
out <- arg("out", here::here(sprintf("R/NN-test_quantile/extended/NN-test-simul_%dd_%s%%_n%d.RData", d, level, TO)))
csv <- arg("csv", here::here(sprintf("revision_experiments/results/tr1/rerun_fixidx/101_extend_%dd_%s_n%d.csv", d, level, TO)))

e <- new.env(); load(src, envir = e); s <- e$simul
L <- as.integer(min(length(s$average), length(s$median)))
stopifnot(TO > L, L >= 10, all(is.finite(s$average)), all(is.finite(s$median)))
check <- (L - 9L):L
sizes <- c(check, (L + 1L):TO)
cat(sprintf("%s: %d entries; simulating sizes %d-%d (check) and %d-%d (new), niter %d, cores %d, seed %d\n",
            basename(src), L, min(check), L, L + 1L, TO, niter, cores, seed))

# one Monte Carlo draw: mean and median NN distance at each size (body of SimuOnce in NNDestP.simpois.lower.quant)
once <- function(sizes, d) {
  rpoisball.unit <- function(n,d){
    # inner ball and outer ball values
    r1 <- runif(n,0,1)^(1/d)
    norm.data <- matrix(mvrnorm(n,rep(0,d),diag(d)),ncol=d,byrow=T)
    data1 <- apply(norm.data,1,function(x) x/sqrt(sum(x^2)))
    data1 <- apply(data1,1,function(x) x*r1)
    return(data1)
  }
  vapply(sizes, function(m) {
    data.temp = rpoisball.unit(m, d)
    data.dist = as.matrix(dist(data.temp))
    diag(data.dist) = Inf
    NN.dist.ttemp = apply(data.dist, 1, min) # the Nearest Neighbor distance for each points
    c(mean(NN.dist.ttemp), median(NN.dist.ttemp))
  }, numeric(2))
}

t0 <- Sys.time()
cl <- makeCluster(cores)
clusterSetRNGStream(cl, seed)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(MASS))))
clusterExport(cl, c("once", "sizes", "d"))
draws <- parLapply(cl, seq_len(niter), function(i) once(sizes, d))
stopCluster(cl)
ave <- do.call(rbind, lapply(draws, function(z) z[1, ]))   # niter x length(sizes)
med <- do.call(rbind, lapply(draws, function(z) z[2, ]))
q.ave <- apply(ave, 2, function(x) quantile(x, 1 - quant)); names(q.ave) <- NULL
q.med <- apply(med, 2, function(x) quantile(x, 1 - quant)); names(q.med) <- NULL
cat(sprintf("simulated in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

rep_rows <- data.frame(size = sizes, part = ifelse(sizes <= L, "check", "new"),
                       shipped_average = ifelse(sizes <= L, s$average[pmin(sizes, L)], NA), new_average = q.ave,
                       shipped_median = ifelse(sizes <= L, s$median[pmin(sizes, L)], NA), new_median = q.med)
rep_rows$reldiff_average <- rep_rows$new_average / rep_rows$shipped_average - 1
rep_rows$reldiff_median  <- rep_rows$new_median / rep_rows$shipped_median - 1
dir.create(dirname(csv), recursive = TRUE, showWarnings = FALSE)
write.csv(rep_rows, csv, row.names = FALSE)
ck <- rep_rows[rep_rows$part == "check", ]
cat(sprintf("check sizes %d-%d: relative difference new/shipped, average: median %.5f, max |.| %.5f; median: median %.5f, max |.| %.5f\n",
            min(check), L, median(ck$reldiff_average), max(abs(ck$reldiff_average)),
            median(ck$reldiff_median), max(abs(ck$reldiff_median))))
print(rep_rows[rep_rows$size %in% c((L - 2L):(L + 3L), TO), c("size", "part", "shipped_average", "new_average", "shipped_median", "new_median")], row.names = FALSE)

nw <- sizes > L
simul <- list(average = c(s$average[seq_len(L)], q.ave[nw]), median = c(s$median[seq_len(L)], q.med[nw]))
stopifnot(length(simul$average) == TO, length(simul$median) == TO, all(is.finite(simul$average)), all(is.finite(simul$median)),
          identical(simul$average[seq_len(L)], s$average[seq_len(L)]), identical(simul$median[seq_len(L)], s$median[seq_len(L)]))
attr(simul, "extended") <- list(source = basename(src), shipped_entries = L, to = TO, level = quant, niter = niter,
                                cores = cores, seed = seed, date = format(Sys.time()), R = R.version.string,
                                script = "revision_experiments/tr1/101_extend_nn_table.R")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
save(simul, file = out)
cat("wrote", out, "\n")
