# revision_experiments/tr2/30_paths.R
#
# Where the descend-index rerun reads and writes. Sourced (after the harness) by the tr2 scripts that were
# changed for the rerun: 04, 06, 07b, 09, 10, 11b, 16, 19, 20 (and by 30_rerun_driver.R). 11c is not changed: its panels use the ascending search.
#
# Why this file exists. The UN-CCD descending radius search used the wrong table entry (rev(...)[j + 2]; fixed
# in R/ccds/UN_CCD.R as [j + 1]) in every UN-CCD run at d >= 10, and three tr2 scripts carried private copies
# of the old search. Old results and caches carry no code version in their names, so a rerun must not be able
# to read or append to them. Everything the rerun writes goes into ONE new folder,
#   revision_experiments/results/tr2/descend_rerun/
# and every cache a rerun script reads lives there too, so the old files (tracked CSVs under results/tr2/, the
# untracked scores_cache/ and radi_chunks/ of the stale clone) are never touched and never read.
#
#   RERUN_DIR       output folder (result CSVs, figures, per-replicate simulation CSVs)
#   RERUN_CACHE     score / radius caches written by the rerun scripts (a new folder, empty at the start)
#   RERUN_DATASETS  the real-data CSVs (Arrhythmia, Musk, Speech, ...): a COPY of the clone's
#                   results/datasets_csv with a SHA256SUMS.txt, made by PLAN\work\code\copy_datasets.ps1
#
# Environment overrides (used by the smoke tests so that they never write into the production folder):
#   TR2_RERUN_DIR, TR2_DATASETS_DIR
#
# Quantile tables: a table that is shorter than the data used to be completed or regenerated silently by
# get_simul(). The rerun forbids that (CCD_QUANTILE_GENERATE=FALSE) unless TR2_ALLOW_TABLE_GENERATION=1; then a
# table that is too short stops the run (check_simul_extent) instead of being replaced.

if (!requireNamespace("here", quietly = TRUE)) stop("30_paths.R needs the 'here' package")

RERUN_DIR      <- Sys.getenv("TR2_RERUN_DIR", unset = here::here("revision_experiments/results/tr2/descend_rerun"))
RERUN_CACHE    <- file.path(RERUN_DIR, "scores_cache")
RERUN_DATASETS <- Sys.getenv("TR2_DATASETS_DIR", unset = file.path(RERUN_DIR, "datasets_csv"))
dir.create(RERUN_DIR,   recursive = TRUE, showWarnings = FALSE)
dir.create(RERUN_CACHE, recursive = TRUE, showWarnings = FALSE)

if (!nzchar(Sys.getenv("TR2_ALLOW_TABLE_GENERATION", ""))) {
  Sys.setenv(CCD_QUANTILE_GENERATE = "FALSE")      # inherited by PSOCK workers (they read the environment)
  options(ccd.quantile.generate = FALSE)
}

# Tie-break switch for the tr2 scripts (not for 30_rerun_driver.R, which has --tiebreak). TR2_TIEBREAK=legacy|eq10 sets
# options(ccd.tiebreak) in this process; PSOCK workers that source this file (09) set it too, because they inherit the
# variable. Needed because the printed Musk UNCCD-OOS AUC (0.736) is reproduced only with "legacy" (0.7370) and not with the
# default "eq10" (0.2538), from the same radii (PLAN\work\code\musk_oos_check.R). The score caches do NOT record the tie-break,
# so a non-default value is accepted only together with its own TR2_RERUN_DIR.
.tr2_tb <- Sys.getenv("TR2_TIEBREAK", "")
if (nzchar(.tr2_tb)) {
  if (!(.tr2_tb %in% c("eq10", "legacy"))) stop("TR2_TIEBREAK must be eq10 or legacy, not '", .tr2_tb, "'")
  if (.tr2_tb != "eq10" && !nzchar(Sys.getenv("TR2_RERUN_DIR", ""))) stop("TR2_TIEBREAK=", .tr2_tb, " needs its own TR2_RERUN_DIR (caches do not record the tie-break)")
  options(ccd.tiebreak = .tr2_tb)
  cat(sprintf("[30_paths] ccd.tiebreak = %s (TR2_TIEBREAK); output folder %s\n", .tr2_tb, RERUN_DIR))
}

# The shared search must be the fixed one. Descending search of R/ccds/UN_CCD.R: at step j the ball has n - j
# members, so the table entry is n - j = env.*.rev[j + 1]. The old index was [j + 2].
search_source <- function() paste(deparse(nnccd.radi.descend.one), collapse = "\n")
assert_fixed_search <- function() {
  if (!exists("nnccd.radi.descend.one", mode = "function"))
    stop("assert_fixed_search(): nnccd.radi.descend.one is not defined (R/ccds/UN_CCD.R not sourced?)")
  src <- search_source()
  if (!grepl("env.ave.rev[j + 1]", src, fixed = TRUE) || !grepl("env.med.rev[j + 1]", src, fixed = TRUE) ||
      grepl("[j + 2]", src, fixed = TRUE))
    stop("assert_fixed_search(): the descending search in this session does not read the table entry [j + 1]")
  invisible(TRUE)
}
# A short fingerprint of the search code, stored next to every cache that depends on it; a cache whose
# fingerprint differs from the current one (or has none) is not used.
search_fingerprint <- function() {
  f <- tempfile(fileext = ".txt"); on.exit(unlink(f), add = TRUE)
  writeLines(c(search_source(),
               paste(deparse(nnccd.radi.ascend.one), collapse = "\n"),
               paste(deparse(nnccd.sorted.nbrs), collapse = "\n")), f)
  unname(substr(tools::md5sum(f), 1, 12))
}
