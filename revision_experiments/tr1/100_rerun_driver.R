#!/usr/bin/env Rscript
# 100_rerun_driver.R -- run one published simulation driver with the current code,
# keeping per-replicate results on disk as it goes.
#
# Why: the UN-MCCD and SUN-MCCD drivers at d >= 10 used the descending radius
# search, whose quantile index was wrong until commit ff343d6. They are rerun
# with the fixed code. Run as written, a driver keeps all 1000 replicates in
# memory, prints only the means and saves one large .RData at the end; a drop of
# the G: drive loses the whole cell, and no per-replicate result survives.
#
# What it does: evaluates the driver's own top-level expressions in order, in
# the global environment, exactly as Rscript would, with four changes:
#   1. `cores` is set to --cores just before each makeCluster() call;
#   2. each `<lhs> = foreach(<iter> = <list>, ...) %dopar% <call>` is run on
#      chunks of the list with the same foreach call (so the workers get the
#      same exports as in the driver), and after each chunk the driver's own
#      count function is applied to those replicates and the rows are appended
#      to the output CSV (block, rep, the count function's named columns);
#      replicates already in the CSV are skipped, so a rerun resumes;
#   3. the driver's `<res> = foreach(...) %do% <count>(x)` is not evaluated;
#      <res> is set to the per-replicate matrix read back from the CSV, so the
#      driver's own mean/print lines that follow run unchanged;
#   4. save.image() is not evaluated.
# A block is one %dopar% call (robustness drivers run several contamination
# levels in one file, one block each). Data generation, seeds, settings, the
# detector and the count function are the driver's own.
#
# Output: revision_experiments/results/tr1/sim_replicates/<driver path without .R>.csv
#         and <same>.done (written when every block is complete).
# Usage:  Rscript revision_experiments/tr1/100_rerun_driver.R --driver=<path from repo root> [--cores=24] [--chunk=48]
#         [--smin-rule=half] [--reps=<N>] [--outdir=<absolute folder>]; run from the repository root.
# --reps=N runs only replicates 1..N of each block: the first N of the driver's own
# data sets (same seed), so a later run without --reps extends the same CSV to the
# full count. It is complete when <same>.reps<N>.done is written (user decision
# 2026-11-05: 100 replicates for SU-MCCD at d <= 5, whose 1000 would take 6-12 days).
# --rep-from=A (default 1) runs only replicates A..N of each block (with --reps=N), so that
# several machines can each run a disjoint range of the same driver (user decision 2026-11-08:
# the two slowest cells run on Colab); the done file is then <same>.reps<N>.from<A>.done and
# the parts are merged afterwards. Replicate k always uses the driver's own k-th data set.

suppressPackageStartupMessages(library(here))
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  h <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(h)) sub(paste0("^--", name, "="), "", h) else default
}
DRIVER <- arg("driver"); if (is.null(DRIVER)) stop("--driver=<path> is required")
.RR <- new.env()                       # the runner's own state, kept out of the driver's way
.RR$CORES <- as.integer(arg("cores", "24"))
.RR$CHUNK <- as.integer(arg("chunk", as.character(2L * .RR$CORES)))
# --smin-rule=half: just before each %dopar% block, set min.cls <- 0.5 * cont (the
# block's contamination level), the rule the manuscript states for SU-/SUN-MCCD in
# the Section 5 simulations (user decision 2026-11-05); the block's detector call
# must use min.cls. Without the option the driver's own min.cls is kept. Every
# output row records the min.cls in effect for its block (NA if the call has none).
.RR$SMIN_RULE <- arg("smin-rule", "none")
stopifnot(.RR$SMIN_RULE %in% c("none", "half"))
.RR$abs   <- grepl("^([A-Za-z]:|/)", DRIVER)          # an absolute path is for tests of a copied driver
.RR$path  <- if (.RR$abs) DRIVER else here::here(DRIVER)
stopifnot(file.exists(.RR$path))
.RR$outdir <- arg("outdir", here::here("revision_experiments/results/tr1/sim_replicates"))   # absolute path
.RR$out   <- file.path(.RR$outdir, sub("\\.R$", ".csv", if (.RR$abs) basename(DRIVER) else DRIVER))
.RR$REPS  <- arg("reps", NULL)
if (!is.null(.RR$REPS)) { .RR$REPS <- as.integer(.RR$REPS); stopifnot(is.finite(.RR$REPS), .RR$REPS >= 1L) }
.RR$FROM  <- as.integer(arg("rep-from", "1")); stopifnot(is.finite(.RR$FROM), .RR$FROM >= 1L)
if (.RR$FROM > 1L && is.null(.RR$REPS)) stop("--rep-from needs --reps")
# --save-each=<absolute folder>: each worker saves its replicate's detector result as b<block>_r<rep>.rds the
# moment it finishes (write to .tmp, then rename), so a killed machine loses only the replicates in progress;
# on a restart the saved results are turned into CSV rows by the driver's own count function and skipped.
.RR$SAVE  <- arg("save-each", NULL)
.RR$done_full <- sub("\\.csv$", ".done", .RR$out)
.RR$done  <- if (is.null(.RR$REPS)) .RR$done_full else
  sub("\\.csv$", sprintf(".reps%d%s.done", .RR$REPS, if (.RR$FROM > 1L) sprintf(".from%d", .RR$FROM) else ""), .RR$out)
dir.create(dirname(.RR$out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(.RR$done) || file.exists(.RR$done_full)) { cat("already done:", DRIVER, "\n"); quit(save = "no") }

.RR$exprs <- parse(.RR$path, keep.source = FALSE)
.RR$has <- function(e, op) any(all.names(e) == op)
.RR$n_dopar <- sum(vapply(.RR$exprs, .RR$has, logical(1), op = "%dopar%"))
.RR$n_do    <- sum(vapply(.RR$exprs, .RR$has, logical(1), op = "%do%"))
cat(sprintf("driver %s: %d expressions, %d %%dopar%% blocks, %d %%do%% counts, cores %d, chunk %d\n",
            DRIVER, length(.RR$exprs), .RR$n_dopar, .RR$n_do, .RR$CORES, .RR$CHUNK))
stopifnot(.RR$n_dopar >= 1, .RR$n_do == .RR$n_dopar)

.RR$read_done <- function() {
  if (!file.exists(.RR$out)) return(NULL)
  x <- read.csv(.RR$out, check.names = FALSE)
  x[!duplicated(x[, c("block", "rep")]), , drop = FALSE]
}

.RR$block <- 0L
for (.rr_i in seq_along(.RR$exprs)) {
  .RR$i <- .rr_i
  .RR$e <- .RR$exprs[[.RR$i]]

  if (.RR$has(.RR$e, "save.image")) { cat("[runner] save.image skipped\n"); next }

  if (.RR$has(.RR$e, "makeCluster")) assign("cores", .RR$CORES, envir = globalenv())

  if (.RR$has(.RR$e, "%dopar%")) {
    # <lhs> = foreach(<iter> = <list>, ...) %dopar% <call>
    stopifnot(as.character(.RR$e[[1]]) %in% c("=", "<-"))
    .RR$rhs <- .RR$e[[3]]
    stopifnot(identical(.RR$rhs[[1]], as.name("%dopar%")), identical(.RR$rhs[[2]][[1]], as.name("foreach")))
    .RR$fe <- .RR$rhs[[2]]
    .RR$iter <- setdiff(names(.RR$fe)[-1], c("", ".packages", ".export", ".combine", ".noexport"))[1]
    .RR$src <- .RR$fe[[.RR$iter]]
    .RR$lhs <- as.character(.RR$e[[2]])
    .RR$block <- .RR$block + 1L
    # the count call that follows this block: <res> = foreach(x = 1:iteN, ...) %do% <count>(x)
    .RR$j <- which(vapply(.RR$exprs, .RR$has, logical(1), op = "%do%"))
    .RR$j <- .RR$j[.RR$j > .RR$i][1]
    .RR$ce <- .RR$exprs[[.RR$j]]
    .RR$cres <- as.character(.RR$ce[[2]])
    .RR$ccall <- .RR$ce[[3]][[3]]                       # e.g. count(x)
    .RR$cvar <- setdiff(names(.RR$ce[[3]][[2]])[-1], c("", ".combine", ".packages", ".export"))[1]
    .RR$uses_mincls <- "min.cls" %in% all.names(.RR$rhs[[3]])
    if (.RR$SMIN_RULE == "half") {
      if (!.RR$uses_mincls) stop("--smin-rule=half: block ", .RR$block, " does not pass min.cls to its detector")
      .RR$cont <- get0("cont", envir = globalenv(), inherits = FALSE)
      stopifnot(is.numeric(.RR$cont), length(.RR$cont) == 1, is.finite(.RR$cont), .RR$cont > 0, .RR$cont < 1)
      assign("min.cls", 0.5 * .RR$cont, envir = globalenv())
    }
    .RR$smin <- if (.RR$uses_mincls) get0("min.cls", envir = globalenv(), inherits = FALSE) else NA_real_
    if (is.null(.RR$smin)) .RR$smin <- NA_real_
    cat(sprintf("[runner] block %d: min.cls = %s (rule %s)\n", .RR$block, format(.RR$smin), .RR$SMIN_RULE))
    .RR$N <- length(eval(.RR$src, globalenv()))
    .RR$NR <- if (is.null(.RR$REPS)) .RR$N else min(.RR$REPS, .RR$N)   # replicates 1..NR are run
    .RR$prev <- .RR$read_done()
    .RR$have <- if (is.null(.RR$prev)) integer(0) else .RR$prev$rep[.RR$prev$block == .RR$block]
    .RR$todo <- if (.RR$FROM <= .RR$NR) setdiff(seq.int(.RR$FROM, .RR$NR), .RR$have) else integer(0)
    cat(sprintf("[runner] block %d: %s over %s (%d replicates, %d used, %d to run): %s\n", .RR$block, .RR$lhs,
                deparse(.RR$src), .RR$N, .RR$NR, length(.RR$todo), paste(deparse(.RR$rhs[[3]]), collapse = " ")))
    assign(.RR$lhs, vector("list", .RR$N), envir = globalenv())
    # rows of the count function for replicates ks (their detector results already in <lhs>), appended to the CSV
    .RR$write_rows <- function(ks) {
      rows <- do.call(rbind, lapply(ks, function(k) {
        v <- eval(do.call(substitute, list(.RR$ccall, setNames(list(k), .RR$cvar))), globalenv())
        data.frame(block = .RR$block, rep = k, smin = .RR$smin, t(v), check.names = FALSE)
      }))
      write.table(rows, .RR$out, sep = ",", row.names = FALSE,
                  append = file.exists(.RR$out), col.names = !file.exists(.RR$out))
      full <- get(.RR$lhs, envir = globalenv()); full[ks] <- list(NULL)   # free memory
      assign(.RR$lhs, full, envir = globalenv())
    }
    if (!is.null(.RR$SAVE)) {
      dir.create(.RR$SAVE, recursive = TRUE, showWarnings = FALSE)
      assign(".rr_dir", .RR$SAVE, envir = globalenv()); assign(".rr_b", .RR$block, envir = globalenv())
      .RR$got <- integer(0)
      for (.rr_k in .RR$todo) {
        .RR$f <- file.path(.RR$SAVE, sprintf("b%d_r%d.rds", .RR$block, .rr_k))
        if (!file.exists(.RR$f)) next
        .RR$v <- tryCatch(readRDS(.RR$f), error = function(e) NULL)
        if (is.null(.RR$v)) next
        .RR$full <- get(.RR$lhs, envir = globalenv()); .RR$full[[.rr_k]] <- .RR$v
        assign(.RR$lhs, .RR$full, envir = globalenv()); rm(list = c("full", "v"), envir = .RR)
        .RR$got <- c(.RR$got, .rr_k)
      }
      if (length(.RR$got)) {
        .RR$write_rows(.RR$got)
        .RR$todo <- setdiff(.RR$todo, .RR$got)
        cat(sprintf("[runner] block %d: %d replicates recovered from %s, %d left to run\n", .RR$block,
                    length(.RR$got), .RR$SAVE, length(.RR$todo)))
      }
    }
    .RR$t0 <- Sys.time()
    for (.rr_ch in split(.RR$todo, ceiling(seq_along(.RR$todo) / .RR$CHUNK))) {
      .RR$ch <- .rr_ch
      assign(".rr_chunk", .RR$ch, envir = globalenv())
      .RR$fe2 <- .RR$fe
      .RR$fe2[[.RR$iter]] <- call("[", .RR$src, as.name(".rr_chunk"))
      .RR$rhs2 <- .RR$rhs; .RR$rhs2[[2]] <- .RR$fe2
      if (!is.null(.RR$SAVE)) {   # second iterator rr_k = the replicate number; the worker saves its result
        .RR$fe2[["rr_k"]] <- as.name(".rr_chunk"); .RR$rhs2[[2]] <- .RR$fe2
        .RR$rhs2[[3]] <- bquote({
          rr_v <- .(.RR$rhs[[3]])
          rr_f <- file.path(.rr_dir, paste0("b", .rr_b, "_r", rr_k, ".rds"))
          saveRDS(rr_v, paste0(rr_f, ".tmp")); file.rename(paste0(rr_f, ".tmp"), rr_f)
          rr_v
        })
      }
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
    .RR$m <- as.matrix(.RR$x[, setdiff(names(.RR$x), c("block", "rep", "smin")), drop = FALSE])
    assign(.RR$cres, .RR$m, envir = globalenv())
    .RR$skip <- .RR$j
    next
  }

  if (!is.null(.RR$skip) && .RR$i == .RR$skip) { .RR$skip <- NULL; next }   # the driver's count call
  eval(.RR$e, globalenv())
}

.RR$x <- .RR$read_done()
stopifnot(!is.null(.RR$x), length(unique(.RR$x$block)) == .RR$n_dopar)
writeLines(c(sprintf("driver=%s", DRIVER), sprintf("finished=%s", format(Sys.time())),
             sprintf("blocks=%d", .RR$n_dopar), sprintf("rows=%d", nrow(.RR$x)),
             sprintf("reps=%s", if (is.null(.RR$REPS)) "all" else .RR$REPS)), .RR$done)
cat("[runner] done:", DRIVER, "\n")
