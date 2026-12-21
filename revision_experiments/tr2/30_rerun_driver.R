#!/usr/bin/env Rscript
# 30_rerun_driver.R -- run one published UNCCD_OOS_IOS first-cycle driver (Gaussian, Uniform, Complex_Clusters)
# with the current code, keeping per-replicate results on disk as it goes.
#
# Same principle as revision_experiments/tr1/100_rerun_driver.R (read its header), which it is a copy of, with the
# changes below. Why a second runner: 100_rerun_driver.R pairs each `%dopar%` block with the first `%do%` count
# that FOLLOWS it. The UNCCD drivers put BOTH `%dopar%` blocks (OOS_scores, IOS_scores) before BOTH counts, so the
# IOS block was counted with the OOS count call on already-freed scores: it exits 0, writes a .done file, and
# every IOS row is TPR = TNR = BA = F2 = 0 (tested 2026-12-19 on Gaussian/2d/2d_2cls_n50_cont5%.R).
#
# What it does: evaluates the driver's own top-level expressions in order, in the global environment, exactly as
# Rscript would, with these changes:
#   1. `cores` is set to --cores just before each makeCluster() call;
#   2. each `<lhs> = foreach(<iter> = <list>, ...) %dopar% <call>` is run on chunks of the list with the same
#      foreach call; after each chunk the driver's own count function is applied to those replicates and the rows
#      are appended to the CSV (block, rep, smin, TPR, TNR, BA, F2); replicates already in the CSV are skipped, so
#      a rerun resumes. A block is one %dopar% call: in the UNCCD drivers block 1 = OOS_scores, block 2 = IOS_scores;
#   3. the block's count call is found by NAME: it is the `<res> = foreach(x = 1:iteN, ...) %do% <count>(...)`
#      whose count call mentions the block's <lhs> (e.g. scores = OOS_scores). Exactly one such call must exist.
#      It is not evaluated; <res> is set to the per-replicate matrix read back from the CSV, so the driver's own
#      mean/print lines run unchanged;
#   4. save.image() is not evaluated;
#   5. count functions that return an unnamed vector (count_scores1 of the random-cluster drivers) get the names
#      TPR, TNR, BA, F2; any other column set stops the run;
#   6. every chunk is checked: a non-finite value, or a chunk in which every replicate has TPR = TNR = 0, stops
#      the run before anything is written (the failure mode of 100_rerun_driver.R on these drivers);
#   7. --tiebreak=eq10|legacy sets options(ccd.tiebreak = ...) on the master AND on the workers (the option is read
#      by NNCCD_OOS/IOS inside the PSOCK workers, so options() in the master alone does nothing). The workers' value
#      is queried and logged after registerDoParallel(). Without the flag the code default (eq10) applies.
# Data generation, seeds, cutoffs (Threshold.R), the scoring calls and the count function are the driver's own.
#
# Output (default --outdir = results/tr2/descend_rerun/sim_replicates):
#   <outdir>/<driver path without .R>.csv    columns: block, rep, smin, TPR, TNR, BA, F2
#   <same>.done                              written when every block is complete (key=value lines: driver, finished,
#                                            blocks, rows, reps, tiebreak, workers_tiebreak, search_fp, cores,
#                                            seeds, block<k>=<scores variable>;cutoff=<value>;smin=<value>)
#   <same>.reps<N>.done                      with --reps=N (replicates 1..N only; a later run without --reps extends
#                                            the same CSV)
#   smin is the min.cls of the block (NA when the block's call has no min.cls).
# Usage:  Rscript revision_experiments/tr2/30_rerun_driver.R --driver=<path from repo root> [--cores=22] [--chunk=<2*cores>]
#         [--reps=<N>] [--rep-from=<A>] [--outdir=<absolute folder>] [--tiebreak=legacy]
#         run from the repository root (PowerShell; Rscript segfaults under Git Bash).

suppressPackageStartupMessages(library(here))
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  h <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", name, "="), "", h[1]) else default
}
DRIVER <- arg("driver"); if (is.null(DRIVER)) stop("--driver=<path> is required")
Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", NUMEXPR_NUM_THREADS = "1")
source(here::here("revision_experiments/tr2/30_paths.R"))     # CCD_QUANTILE_GENERATE=FALSE, RERUN_DIR, assert/fingerprint helpers

.RR <- new.env()                       # the runner's own state, kept out of the driver's way
.RR$CORES <- as.integer(arg("cores", "22"))
.RR$CHUNK <- as.integer(arg("chunk", as.character(2L * .RR$CORES)))
.RR$TIE   <- arg("tiebreak", NULL)
if (!is.null(.RR$TIE)) stopifnot(.RR$TIE %in% c("eq10", "legacy"))
.RR$abs   <- grepl("^([A-Za-z]:|/)", DRIVER)
.RR$path  <- if (.RR$abs) DRIVER else here::here(DRIVER)
stopifnot(file.exists(.RR$path))
.RR$outdir <- arg("outdir", file.path(RERUN_DIR, "sim_replicates"))
.RR$out   <- file.path(.RR$outdir, sub("\\.R$", ".csv", if (.RR$abs) basename(DRIVER) else DRIVER))
.RR$REPS  <- arg("reps", NULL)
if (!is.null(.RR$REPS)) { .RR$REPS <- as.integer(.RR$REPS); stopifnot(is.finite(.RR$REPS), .RR$REPS >= 1L) }
.RR$FROM  <- as.integer(arg("rep-from", "1")); stopifnot(is.finite(.RR$FROM), .RR$FROM >= 1L)
if (.RR$FROM > 1L && is.null(.RR$REPS)) stop("--rep-from needs --reps")
.RR$done_full <- sub("\\.csv$", ".done", .RR$out)
.RR$done  <- if (is.null(.RR$REPS)) .RR$done_full else
  sub("\\.csv$", sprintf(".reps%d%s.done", .RR$REPS, if (.RR$FROM > 1L) sprintf(".from%d", .RR$FROM) else ""), .RR$out)
dir.create(dirname(.RR$out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(.RR$done) || file.exists(.RR$done_full)) { cat("already done:", DRIVER, "\n"); quit(save = "no") }

.RR$exprs <- parse(.RR$path, keep.source = FALSE, encoding = "UTF-8")
.RR$has <- function(e, op) any(all.names(e) == op)
.RR$dop <- which(vapply(.RR$exprs, .RR$has, logical(1), op = "%dopar%"))
.RR$do  <- which(vapply(.RR$exprs, .RR$has, logical(1), op = "%do%"))
cat(sprintf("driver %s: %d expressions, %d %%dopar%% blocks, %d %%do%% counts, cores %d, chunk %d, tiebreak %s\n",
            DRIVER, length(.RR$exprs), length(.RR$dop), length(.RR$do), .RR$CORES, .RR$CHUNK,
            if (is.null(.RR$TIE)) "code default" else .RR$TIE))
stopifnot(length(.RR$dop) >= 1, length(.RR$do) == length(.RR$dop))

# the data seeds of the driver (for the done file)
.RR$seeds <- unlist(lapply(.RR$exprs, function(e)
  if (is.call(e) && identical(e[[1]], as.name("set.seed"))) as.character(e[[2]]) else NULL))

# pair each %dopar% block with its %do% count call by the <lhs> name
.RR$pair <- list()
for (.rr_i in .RR$dop) {
  .rr_lhs <- as.character(.RR$exprs[[.rr_i]][[2]])
  .rr_j <- .RR$do[vapply(.RR$do, function(j) .rr_lhs %in% all.names(.RR$exprs[[j]][[3]][[3]]), logical(1))]
  if (length(.rr_j) != 1L) stop("block '", .rr_lhs, "': expected exactly one %do% count call that mentions it, found ", length(.rr_j))
  .RR$pair[[as.character(.rr_i)]] <- .rr_j
}
if (anyDuplicated(unlist(.RR$pair))) stop("two blocks share one count call")
.RR$skip <- unlist(.RR$pair)           # every paired count call is replaced by the runner

.RR$STD <- c("TPR", "TNR", "BA", "F2")
.RR$read_done <- function() {
  if (!file.exists(.RR$out)) return(NULL)
  x <- read.csv(.RR$out, check.names = FALSE)
  x[!duplicated(x[, c("block", "rep")]), , drop = FALSE]
}
# A crash or a drop of the G: drive during an append can leave an unterminated or short last line. read.csv would count that replicate as done
# (missing fields become NA) and the next append would be glued onto it. Before anything is read, drop every line that is not complete.
.RR$repair <- function() {
  if (!file.exists(.RR$out)) return(invisible(0L))
  sz <- file.info(.RR$out)$size
  if (is.na(sz) || sz == 0) { unlink(.RR$out); return(invisible(0L)) }
  raw <- readBin(.RR$out, "raw", sz)
  ln <- sub("\r$", "", strsplit(rawToChar(raw), "\n", fixed = TRUE)[[1]])
  terminated <- raw[length(raw)] == as.raw(0x0a)
  if (!terminated) ln <- ln[-length(ln)]                       # unterminated last line: dropped whatever it holds
  header <- "\"block\",\"rep\",\"smin\",\"TPR\",\"TNR\",\"BA\",\"F2\""
  if (length(ln) == 0L) { unlink(.RR$out); cat("[runner] repair: the csv held only a partial header; removed\n"); return(invisible(1L)) }
  if (!identical(ln[1], header)) stop("unexpected header in ", .RR$out, ": ", ln[1])
  good <- c(TRUE, vapply(ln[-1], function(l) {
    f <- strsplit(l, ",", fixed = TRUE)[[1]]
    length(f) == 7L && !grepl(",$", l) && !anyNA(suppressWarnings(as.numeric(f[c(1, 2, 4:7)])))
  }, logical(1)))
  nbad <- sum(!good) + as.integer(!terminated)
  if (nbad > 0L) {
    cat(sprintf("[runner] repair: dropped %d incomplete line(s) of %s (the replicates are run again)\n", nbad, basename(.RR$out)))
    tmp <- paste0(.RR$out, ".tmp"); writeLines(ln[good], tmp); file.copy(tmp, .RR$out, overwrite = TRUE); unlink(tmp)
  }
  invisible(nbad)
}
.RR$repair()
.RR$workers_tie <- NA_character_
.RR$meta <- character(0)
.RR$checked <- FALSE

.RR$block <- 0L
for (.rr_i in seq_along(.RR$exprs)) {
  .RR$i <- .rr_i
  .RR$e <- .RR$exprs[[.RR$i]]

  if (.RR$has(.RR$e, "save.image")) { cat("[runner] save.image skipped\n"); next }
  if (.RR$i %in% .RR$skip) next                      # the driver's own count calls are replaced

  if (.RR$has(.RR$e, "makeCluster")) assign("cores", .RR$CORES, envir = globalenv())

  if (.RR$has(.RR$e, "%dopar%")) {
    if (!.RR$checked) {                              # the driver's sources have run: check the search it will use
      if (exists("nnccd.radi.descend.one", mode = "function")) {
        assert_fixed_search()
        .RR$fp <- search_fingerprint()
        cat(sprintf("[runner] UN-CCD search: fixed shared nnccd.radi, fingerprint %s\n", .RR$fp))
      } else .RR$fp <- NA_character_
      .RR$checked <- TRUE
    }
    stopifnot(as.character(.RR$e[[1]]) %in% c("=", "<-"))
    .RR$rhs <- .RR$e[[3]]
    stopifnot(identical(.RR$rhs[[1]], as.name("%dopar%")), identical(.RR$rhs[[2]][[1]], as.name("foreach")))
    .RR$fe <- .RR$rhs[[2]]
    .RR$iter <- setdiff(names(.RR$fe)[-1], c("", ".packages", ".export", ".combine", ".noexport"))[1]
    .RR$src <- .RR$fe[[.RR$iter]]
    .RR$lhs <- as.character(.RR$e[[2]])
    .RR$block <- .RR$block + 1L
    .RR$j <- .RR$pair[[as.character(.RR$i)]]
    .RR$ce <- .RR$exprs[[.RR$j]]
    .RR$cres <- as.character(.RR$ce[[2]])
    .RR$ccall <- .RR$ce[[3]][[3]]                       # e.g. count_scores(x=x, scores=OOS_scores, ...)
    .RR$cvar <- setdiff(names(.RR$ce[[3]][[2]])[-1], c("", ".combine", ".packages", ".export"))[1]
    .RR$uses_mincls <- "min.cls" %in% all.names(.RR$rhs[[3]])
    .RR$smin <- if (.RR$uses_mincls) get0("min.cls", envir = globalenv(), inherits = FALSE) else NA_real_
    if (is.null(.RR$smin)) .RR$smin <- NA_real_
    .RR$cut <- if (!is.null(.RR$ccall$threshold)) eval(.RR$ccall$threshold, globalenv()) else NA_real_
    .RR$meta <- c(.RR$meta, sprintf("block%d=%s;cutoff=%s;smin=%s", .RR$block, .RR$lhs, format(.RR$cut), format(.RR$smin)))
    cat(sprintf("[runner] block %d: %s, count call %s, cutoff %s, min.cls %s\n", .RR$block, .RR$lhs,
                paste(deparse(.RR$ccall), collapse = ""), format(.RR$cut), format(.RR$smin)))
    .RR$N <- length(eval(.RR$src, globalenv()))
    .RR$NR <- if (is.null(.RR$REPS)) .RR$N else min(.RR$REPS, .RR$N)   # replicates 1..NR are run
    .RR$prev <- .RR$read_done()
    .RR$have <- if (is.null(.RR$prev)) integer(0) else .RR$prev$rep[.RR$prev$block == .RR$block]
    .RR$todo <- if (.RR$FROM <= .RR$NR) setdiff(seq.int(.RR$FROM, .RR$NR), .RR$have) else integer(0)
    cat(sprintf("[runner] block %d: %s over %s (%d replicates, %d used, %d to run): %s\n", .RR$block, .RR$lhs,
                deparse(.RR$src), .RR$N, .RR$NR, length(.RR$todo), paste(deparse(.RR$rhs[[3]]), collapse = " ")))
    assign(.RR$lhs, vector("list", .RR$N), envir = globalenv())
    # rows of the count function for replicates ks (their detector results already in <lhs>), appended to the CSV
    .RR$make_rows <- function(ks) {
      do.call(rbind, lapply(ks, function(k) {
        v <- eval(do.call(substitute, list(.RR$ccall, setNames(list(k), .RR$cvar))), globalenv())
        if (is.null(names(v)) && length(v) == 4L) names(v) <- .RR$STD
        if (!identical(names(v), .RR$STD)) stop("the count function returned columns ", paste(names(v), collapse = ","),
                                                "; expected ", paste(.RR$STD, collapse = ","))
        data.frame(block = .RR$block, rep = k, smin = .RR$smin, t(v), check.names = FALSE)
      }))
    }
    .RR$write_rows <- function(ks) {
      rows <- .RR$make_rows(ks)
      m <- as.matrix(rows[, .RR$STD])
      if (anyNA(m) || any(!is.finite(m))) stop("block ", .RR$block, ": non-finite metric in replicates ", min(ks), "-", max(ks))
      if (all(rows$TPR == 0 & rows$TNR == 0)) stop("block ", .RR$block, ": every replicate of ", min(ks), "-", max(ks),
                                                   " has TPR = TNR = 0 (scores lost or wrong count call?); nothing written")
      write.table(rows, .RR$out, sep = ",", row.names = FALSE,
                  append = file.exists(.RR$out), col.names = !file.exists(.RR$out))
      full <- get(.RR$lhs, envir = globalenv()); full[ks] <- list(NULL)   # free memory
      assign(.RR$lhs, full, envir = globalenv())
    }
    .RR$t0 <- Sys.time()
    for (.rr_ch in split(.RR$todo, ceiling(seq_along(.RR$todo) / .RR$CHUNK))) {
      .RR$ch <- .rr_ch
      assign(".rr_chunk", .RR$ch, envir = globalenv())
      .RR$fe2 <- .RR$fe
      .RR$fe2[[.RR$iter]] <- call("[", .RR$src, as.name(".rr_chunk"))
      .RR$rhs2 <- .RR$rhs; .RR$rhs2[[2]] <- .RR$fe2
      .RR$res <- eval(.RR$rhs2, globalenv())
      .RR$full <- get(.RR$lhs, envir = globalenv()); .RR$full[.RR$ch] <- .RR$res
      assign(.RR$lhs, .RR$full, envir = globalenv()); rm(list = "full", envir = .RR)
      .RR$write_rows(.RR$ch)
      cat(sprintf("[runner] block %d reps %d-%d done (%.1f min)\n", .RR$block, min(.RR$ch), max(.RR$ch),
                  as.numeric(difftime(Sys.time(), .RR$t0, units = "mins"))))
      flush.console()
    }
    # put the block's per-replicate matrix where the driver's count result would be
    .RR$x <- .RR$read_done()
    .RR$x <- .RR$x[.RR$x$block == .RR$block & .RR$x$rep >= .RR$FROM & .RR$x$rep <= .RR$NR, , drop = FALSE]
    .RR$x <- .RR$x[order(.RR$x$rep), , drop = FALSE]
    stopifnot(identical(as.integer(.RR$x$rep), seq.int(.RR$FROM, .RR$NR)))
    .RR$m <- as.matrix(.RR$x[, .RR$STD, drop = FALSE])
    assign(.RR$cres, .RR$m, envir = globalenv())
    next
  }

  eval(.RR$e, globalenv())

  # the cluster now exists and is registered: tell the workers which tie-break to use, and log what they report
  if (.RR$has(.RR$e, "registerDoParallel") && exists("cl", envir = globalenv(), inherits = FALSE)) {
    .RR$cl <- get("cl", envir = globalenv())
    if (!is.null(.RR$TIE)) {
      options(ccd.tiebreak = .RR$TIE)
      parallel::clusterCall(.RR$cl, function(v) { options(ccd.tiebreak = v); invisible(NULL) }, .RR$TIE)
    }
    .RR$wt <- unique(unlist(parallel::clusterCall(.RR$cl, function() getOption("ccd.tiebreak", "eq10"))))
    .RR$workers_tie <- paste(.RR$wt, collapse = ",")
    cat(sprintf("[runner] workers report ccd.tiebreak = %s (master %s)\n", .RR$workers_tie, getOption("ccd.tiebreak", "eq10")))
    if (!is.null(.RR$TIE) && !identical(.RR$wt, .RR$TIE)) stop("workers did not take ccd.tiebreak = ", .RR$TIE)
  }
}

.RR$x <- .RR$read_done()
stopifnot(!is.null(.RR$x), length(unique(.RR$x$block)) == length(.RR$dop))
writeLines(c(sprintf("driver=%s", DRIVER), sprintf("finished=%s", format(Sys.time())),
             sprintf("blocks=%d", length(.RR$dop)), sprintf("rows=%d", nrow(.RR$x)),
             sprintf("reps=%s", if (is.null(.RR$REPS)) "all" else .RR$REPS),
             sprintf("tiebreak=%s", if (is.null(.RR$TIE)) "code default (eq10)" else .RR$TIE),
             sprintf("workers_tiebreak=%s", .RR$workers_tie),
             sprintf("search_fp=%s", .RR$fp), sprintf("cores=%d", .RR$CORES),
             sprintf("seeds=%s", paste(.RR$seeds, collapse = ",")), .RR$meta), .RR$done)
cat("[runner] done:", DRIVER, "\n")
