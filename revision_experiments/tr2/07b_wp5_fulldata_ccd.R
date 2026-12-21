# 07b_wp5_fulldata_ccd.R -- FULL-data Musk/Speech UNCCD with the spliced exact-n quantile tables.
#
# RERUN 2026-12-19 (descend-index rerun; decision A of rerun_plan/DECISIONS.md). This file used to carry a private
# 20-worker copy of nnccd.radi that read the table entry rev(...)[j + 2] (the old descending-search index), clamped
# table indices with pmin(), and cached radii in results/scores_cache/radi_chunks/ under a key without a code
# version. All of that is deleted. The scores now come from the shared, fixed, single-core nnccd.radi of
# R/ccds/UN_CCD.R (table entry [j + 1], O(n^3) with sorted neighbour lists). The radius search of one data set
# took 376 s (Musk) and 686 s (Speech) on one core in the 2026-11-04 benchmark (REPORT_rerun_assessment).
#
# What is kept: the spliced tables (n = 3062 for Musk, 3686 for Speech: no clamp is needed because the table
# length equals n), the memoised construction (OOS and IOS share ONE construction per process), the threshold
# and the metrics (REAL_DATA_THRESHOLDS, evaluate()).
#
# What is new: a radius RECORDER (not a search). It forwards every call to the shared nnccd.radi and keeps the
# radii it returns; after the OOS score the radii are saved to
#   results/tr2/descend_rerun/scores_cache/radi_fixed/<Musk|Speech>_radii.rds
# together with the fingerprint of the search code. 16_speech_ios_clusters.R and 19_musk_geometry_audit.R read
# exactly this file and stop if it is missing or its fingerprint differs; they never look at the old radi_chunks.
#
# Output goes to results/tr2/descend_rerun/ only (30_paths.R): wp5_fulldata_raw.csv (a NEW file, columns as
# before, cores = 1), scores_cache/<Dataset>_full_<method>.rds. Rows are appended once, after both scores are
# done, and a data set with OK rows is not run again.
#
# MODES (PowerShell; Rscript under Bash segfaults):
#   Rscript "revision_experiments/tr2/07b_wp5_fulldata_ccd.R" validate
#   Rscript "revision_experiments/tr2/07b_wp5_fulldata_ccd.R" run <musk|speech>
# (a trailing [cores] argument is accepted and ignored). Prints "DONE run <dataset>" / "ERROR ..." lines.

suppressPackageStartupMessages({ library(here) })

args  <- commandArgs(trailingOnly = TRUE)
MODE  <- if (length(args) >= 1) args[[1]] else stop("mode required: validate | run")
CORES <- 1L   # the shared radius search is single-core; a [cores] argument is ignored

Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")

source(here::here("revision_experiments/shared/harness.R"))
source(here::here("revision_experiments/tr2/30_paths.R"))   # RERUN_DIR, RERUN_CACHE, RERUN_DATASETS
assert_fixed_search()

RESULTS_DIR      <- RERUN_DIR                     # NEW folder; the tracked results/tr2/wp5_fulldata_raw.csv is not touched
DATASETS_CSV_DIR <- RERUN_DATASETS
CACHE_DIR        <- RERUN_CACHE                   # NEW folder, empty at the start: no old score or radius cache can be read
RADI_DIR         <- file.path(CACHE_DIR, "radi_fixed")
RAW_CSV          <- file.path(RESULTS_DIR, "wp5_fulldata_raw.csv")
dir.create(RADI_DIR, recursive = TRUE, showWarnings = FALSE)

FULL_SPECS <- list(
  musk   = list(csv = "Musk",   d = 166, nmax = 3062,
                spliced = "NN-test-simul_166d_999%_n3062_spliced.RData"),
  speech = list(csv = "Speech", d = 400, nmax = 3686,
                spliced = "NN-test-simul_400d_999%_n3686_spliced.RData")
)

# ---------------------------------------------------------------------------
# (a) Radius recorder. NOT a search: every call is forwarded unchanged to the shared nnccd.radi of
# R/ccds/UN_CCD.R (the fixed descending search); the radii it returns are kept in .radi_log so that run mode
# can save them for 16 and 19.
# ---------------------------------------------------------------------------
nnccd.radi.shared <- nnccd.radi
.radi_log <- new.env()
nnccd.radi <- function(...) {
  t0  <- Sys.time()
  out <- nnccd.radi.shared(...)
  mc  <- match.call(nnccd.radi.shared, sys.call())     # the call, arguments matched by name
  pf  <- parent.frame()
  .radi_log$last <- list(
    R = out$R, n = length(out$R),
    method  = if (is.null(mc$method)) "ascend" else eval(mc$method, pf),
    low.num = eval(mc$low.num, pf),
    scores  = !is.null(mc$scores) && isTRUE(eval(mc$scores, pf)),
    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(sprintf("  [radi] shared nnccd.radi: n=%d method=%s wall=%.1f s (single core)\n",
              length(out$R), .radi_log$last$method, .radi_log$last$seconds))
  out
}

# ---------------------------------------------------------------------------
# (b) Memoize nnccd_clustering_quantile: OOS and IOS call it with identical
# arguments; first call computes, second returns the cached graph.
# ---------------------------------------------------------------------------
nnccd_clustering_quantile_orig <- nnccd_clustering_quantile
.graph_cache <- new.env()
nnccd_clustering_quantile <- function(datax, ...) {
  key <- sprintf("%d_%d", nrow(datax), ncol(datax))
  if (!is.null(.graph_cache[[key]])) {
    cat("  [memo] reusing cached construction\n")
    return(.graph_cache[[key]])
  }
  g <- nnccd_clustering_quantile_orig(datax, ...)
  .graph_cache[[key]] <- g
  g
}

# ---------------------------------------------------------------------------
# Shared helpers (identical conventions to 07_wp5_subsample_ccd.R)
# ---------------------------------------------------------------------------
load_csv <- function(name) {
  path <- file.path(DATASETS_CSV_DIR, paste0(name, ".csv"))
  stopifnot("dataset CSV not found" = file.exists(path))
  df <- read.csv(path)
  stopifnot(colnames(df)[ncol(df)] == "label")
  d <- ncol(df) - 1
  list(X = as.matrix(df[, seq_len(d), drop = FALSE]), Y = df[[ncol(df)]],
       d = d, n = nrow(df), n_outliers = sum(df[[ncol(df)]] == 0))
}

score_problem <- function(score, n, method) {
  if (!is.numeric(score)) return("score not numeric")
  if (length(score) != n) return(sprintf("score length %d != n %d", length(score), n))
  if (any(is.na(score))) return(sprintf("%d NA/NaN scores", sum(is.na(score))))
  bad <- is.infinite(score) & !(identical(method, "UNCCD-OOS") & score > 0)
  if (any(bad)) return(sprintf("%d unexpected non-finite scores", sum(bad)))
  NULL
}

append_row <- function(row) append_result(RAW_CSV, row)

# ---------------------------------------------------------------------------
if (MODE == "validate") {
  # wiring check only (the radii of the shared search are checked against a brute-force reference by
  # PLAN/work/code/check_search_reference.R, which is not part of the repository)
  cat("=== 07b validate (wiring) ===\n")
  assert_fixed_search()
  ds  <- load_csv("Arrhythmia")
  idx <- seq_len(120)                                       # a small sub-sample: seconds, not minutes
  X   <- ds$X[idx, , drop = FALSE]
  tab <- get_simul("NN", ds$d, nn_quant_label_paper_UN(ds$d), n = nrow(X))
  Rd  <- nnccd.radi.shared(X, quantile = "lower", method = "descend", low.num = 3,
                           quant = tab$quant, simul = tab$simul, niter = 1000, scores = TRUE)
  Rr  <- nnccd.radi(X, quantile = "lower", method = "descend", low.num = 3,
                    quant = tab$quant, simul = tab$simul, niter = 1000, scores = TRUE)
  ok1 <- identical(Rd$R, Rr$R)
  ok2 <- !is.null(.radi_log$last) && identical(.radi_log$last$R, Rd$R) && .radi_log$last$method == "descend"
  ok3 <- all(is.finite(Rr$R)) && all(Rr$R > 0)
  cat(sprintf("[%s] recorder returns the shared function's radii unchanged (n=%d, d=%d)\n", if (ok1) "PASS" else "FAIL", nrow(X), ds$d))
  cat(sprintf("[%s] recorder kept them (method %s)\n", if (ok2) "PASS" else "FAIL", .radi_log$last$method))
  cat(sprintf("[%s] radii finite and positive\n", if (ok3) "PASS" else "FAIL"))
  cat(sprintf("search fingerprint %s; outputs go to %s\n", search_fingerprint(), RESULTS_DIR))
  if (ok1 && ok2 && ok3) cat("VALIDATE PASS\n") else { cat("VALIDATE FAIL\n"); quit(status = 1) }

} else if (MODE == "run") {
  spec_name <- args[[2]]
  spec <- FULL_SPECS[[spec_name]]
  stopifnot(!is.null(spec))
  ds_label <- paste0(spec$csv, "_full")
  cat(sprintf("=== 07b run === %s full data, shared single-core search\nStart: %s\n",
              spec_name, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  if (file.exists(RAW_CSV)) {
    prev <- read.csv(RAW_CSV, stringsAsFactors = FALSE)
    if (any(prev$dataset == ds_label & prev$status == "OK")) {
      cat(sprintf("%s already has OK rows in %s -- nothing to do.\nDONE run %s\n", ds_label, RAW_CSV, spec_name))
      quit(save = "no", status = 0)
    }
  }

  e <- new.env(); load(file.path(here::here("R/NN-test_quantile"), spec$spliced), envir = e)
  simul_spliced <- e$simul
  stopifnot(length(simul_spliced$average) == spec$nmax, length(simul_spliced$median) == spec$nmax)

  ds <- load_csv(spec$csv)
  stopifnot(ds$n == spec$nmax, ds$d == spec$d)           # table length == n: the shared search needs no clamp
  cat(sprintf("  loaded: n=%d, d=%d, n_outliers=%d (%.2f%%); table entries %d\n",
              ds$n, ds$d, ds$n_outliers, 100 * ds$n_outliers / ds$n, length(simul_spliced$average)))
  dir <- "descend"
  fp  <- search_fingerprint()
  rows <- list()

  for (m in c("UNCCD-OOS", "UNCCD-IOS")) {
    res <- tryCatch({
      t0 <- Sys.time()
      sc <- if (m == "UNCCD-OOS") NNCCD_OOS(datax = ds$X, simul = simul_spliced, method = dir, d = ds$d)
            else                  NNCCD_IOS(datax = ds$X, simul = simul_spliced, method = dir, d = ds$d, min.cls = 0)
      wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      prob <- score_problem(sc, ds$n, m)
      if (!is.null(prob)) stop(prob, call. = FALSE)
      if (m == "UNCCD-OOS") {                              # the construction ran here (IOS reuses it)
        lg <- .radi_log$last
        stopifnot(!is.null(lg), lg$n == ds$n, lg$method == dir, lg$low.num == 3, isTRUE(lg$scores),
                  all(is.finite(lg$R)), all(lg$R > 0))
        rf <- file.path(RADI_DIR, sprintf("%s_radii.rds", spec$csv)); tmp <- paste0(rf, ".tmp")
        saveRDS(list(R = lg$R, dataset = spec$csv, n = ds$n, d = ds$d, method = dir, low.num = 3L, scores = TRUE,
                     radi_seconds = lg$seconds, search_fp = fp,
                     source = "shared nnccd.radi, R/ccds/UN_CCD.R (fixed descending search, table entry [j + 1])",
                     saved = format(Sys.time(), "%Y-%m-%d %H:%M:%S")), tmp)
        stopifnot(file.rename(tmp, rf))
        cat(sprintf("  radii saved: %s (radius search %.1f s)\n", rf, lg$seconds))
      }
      saveRDS(list(score = sc, dataset = ds_label, method = m, n = ds$n, d = ds$d, t_wall = wall, search_fp = fp),
              file.path(CACHE_DIR, sprintf("%s_full_%s.rds", spec$csv, m)))
      thr <- REAL_DATA_THRESHOLDS[[m]]
      v <- evaluate(ds$Y, sc, thr)
      rows[[length(rows) + 1]] <- list(dataset = ds_label, method = m, n = ds$n, d = ds$d,
                      n_outliers = ds$n_outliers, cores = CORES,
                      wall_seconds = round(wall, 2),
                      TPR = round(v[["TPR"]], 4), TNR = round(v[["TNR"]], 4),
                      BA = round(v[["BA"]], 4), F2 = round(v[["F2"]], 4),
                      status = "OK", timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
      cat(sprintf("  OK %s TPR=%.3f TNR=%.3f BA=%.3f F2=%.3f wall=%.1fs\n",
                  m, v["TPR"], v["TNR"], v["BA"], v["F2"], wall))
      NULL
    }, error = function(err) err)
    if (!is.null(res)) {
      msg <- gsub("[\r\n]+", " ", conditionMessage(res))
      cat(sprintf("ERROR run %s %s: %s\n", spec_name, m, msg))
      rows[[length(rows) + 1]] <- list(dataset = ds_label, method = m, n = ds$n, d = ds$d,
                      n_outliers = ds$n_outliers, cores = CORES, wall_seconds = NA,
                      TPR = NA, TNR = NA, BA = NA, F2 = NA,
                      status = paste0("ERROR: ", substr(msg, 1, 200)),
                      timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    }
  }
  for (r in rows) append_row(r)                          # both rows at the end: no half-finished data set
  if (any(vapply(rows, function(r) r$status != "OK", logical(1)))) { cat(sprintf("FAILED run %s\n", spec_name)); quit(save = "no", status = 1) }
  cat(sprintf("DONE run %s\n", spec_name))

} else {
  stop("Unknown mode. Use validate | run <musk|speech>")
}
