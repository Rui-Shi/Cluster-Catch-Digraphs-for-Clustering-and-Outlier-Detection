# c3_run_driver.R -- run one Neyman-Scott baseline driver of REF unchanged, single process, no cluster.
# Usage: Rscript c3_run_driver.R <driver path relative to REF root> <outcsv> [iteN override]
# What is changed in a temporary copy of the driver (nothing is written to REF):
#   here::here(...)  -> file.path(REF, ...)           (REF is read-only; the working directory is not the repository)
#   makeCluster / registerDoParallel / stopCluster removed, %dopar% -> %do%   (one R process only)
#   iteN = 1000 -> iteN = <override> if given (first K replicates of the same random stream; the data sets are generated in order)
# as tr1/103_ns_baseline_driver.R: rpoisball.unit <- rpoisball_unit (the baseline drivers never source it).
args <- commandArgs(trailingOnly = TRUE)
REF <- "G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/wt_main"
drv <- args[1]; out <- args[2]; K <- if (length(args) >= 3) as.integer(args[3]) else NA
txt <- readLines(file.path(REF, drv), warn = FALSE)
txt <- gsub("here::here\\(", ".H(", txt)
txt <- txt[!grepl("^\\s*cl\\s*<-\\s*makeCluster|^\\s*registerDoParallel|^\\s*stopCluster", txt)]
txt <- gsub("%dopar%", "%do%", txt, fixed = TRUE)
txt <- gsub("^cores\\s*=\\s*detectCores\\(\\)", "cores = 1", txt)
if (!is.na(K)) txt <- sub("^iteN\\s*=\\s*1000", paste0("iteN = ", K), txt)
.H <- function(...) file.path(REF, ...)
suppressMessages(source(.H("R/general_functions/Uni-Gau_cls.R")))
rpoisball.unit <- rpoisball_unit
t0 <- Sys.time()
eval(parse(text = txt), envir = globalenv())
stopifnot(exists("count.result"))
write.csv(data.frame(rep = seq_len(nrow(count.result)), count.result), out, row.names = FALSE)
cat(sprintf("driver %s: %d replicates; means TPR %.15g TNR %.15g BA %.15g F2 %.15g; %.1f s\n", drv, nrow(count.result),
            mean(count.result[, 1]), mean(count.result[, 2]), mean(count.result[, 3]), mean(count.result[, 4]),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
# optional debug dump: Sys.setenv(C3_DUMP = "<rds path>") -> saves the generated data sets, sizes and the detector's labels
dumpf <- Sys.getenv("C3_DUMP", "")
if (nzchar(dumpf)) saveRDS(list(data.list = data.list, data.num = data.num, labels_list = if (exists("labels_list")) labels_list else NULL), dumpf)
