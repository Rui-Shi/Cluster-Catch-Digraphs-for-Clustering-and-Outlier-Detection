# tr2 -- Pattern Recognition PR-D-26-05767 (OOS/IOS scores)

Scripts are numbered in run order; a letter suffix is a later step of the same number. Run R scripts with
`Rscript` from the repo root (they find it with `here::here()`, which needs the `.here` marker in a worktree).
Run Python with `python -B -I`.

## Revision experiments (first revision, 2026-07 to 2026-08)

| Scripts | Purpose |
|---|---|
| `00_env_check.R` | package and environment check |
| `01_gen_quantile_table.R`, `01e_nn_fast.R`, `01g_nn_sizes_quant.R`, `01i_nn_d500_quant.R` | NN null-quantile tables for UN-CCD (see `USER_RUN_TABLES.md`) |
| `02_load_data.R`, `02b_convert_highdim.py`, `03_smoke_test.R` | data loading, high-dimensional data conversion, smoke test |
| `04_wp4_runtime.R`, `05_wp4_runtime_pyod.py` | WP4 runtime (R methods; PyOD methods) |
| `06_wp5_highdim.R`, `07b_wp5_fulldata_ccd.R` | WP5 high-dimensional data sets (Arrhythmia; full Musk and Speech) |
| `08_wp6_pyod_baselines.py`, `08b_wp6_metrics.R` | WP6 newer baselines and their metrics |
| `09_wp3_synthetic.R`, `10_wp3_real.R`, `11b_wp3_synthetic_f2_plot.R`, `11c_wp3_real_f2_plot.R` | WP3 cutoff sensitivity and its two F2 figures |
| `13_glass_os_regen.R`, `14_patch_manuscript_tables.ps1` | glass OS rows; table patching for the submitted version |
| `16_speech_ios_clusters.R`, `19_musk_geometry_audit.R` | Speech IOS collapse; Musk geometry audit |
| `20_wp_collinearity.R` | collinearity experiment |
| `test_*.R`, `verify_endpoint_ties.R` | regression tests and a tie-rule check |

`FINDINGS.md` is the running findings log of that round.

## Descend-index rerun (2026-12-19)

The shared descending radius search of UN-CCD read table entry `[j + 2]` instead of `[j + 1]`. Every UN-CCD
result at d >= 10 that used it is rerun with the fixed search, into `results/tr2/descend_rerun/` (a new folder;
the old result files are not read or written). Decisions and their reasons are in the manuscript repo,
`rerun_plan/DECISIONS.md`.

| Scripts | Purpose |
|---|---|
| `30_paths.R` | rerun output and cache folders; `assert_fixed_search()` and the search fingerprint on caches |
| `30_rerun_driver.R` | runs one first-cycle simulation driver with per-replicate output |
| `04`, `07b`, `20` | now use the shared single-core `nnccd.radi`; their private old-index copies are deleted |
| `06`, `09`, `10`, `11b`, `16`, `19` | read and write the rerun folder; 16 and 19 use the radii 07b saves |
| `31_common.py`, `31_tables.py`, `31a`..`31e` | table builder: parse printed tables, build corrections, write tables with changed cells in red, verify |
| `31f_test_rerun_fixture.py` | test of the builder |
| `31g_lineplots.py`, `31h_compare_pngs.py`, `31i_test_lineplot_fixture.py` | line plots from the rerun cell means; PNG comparison; test |
| `31j_adapters.py`, `31j_apply_highdim.py`, `31j_list_quotes.py`, `31j_test_adapters.py` | UNCCD rows of Tables S2, S3 (runtime) and S12 (high-dimensional) |

### Committed rerun files

The 2026-12 rerun package contains 58 scripts and 212 result files (270 files total,
including this README and the queue/build helpers). The result files are under
`results/tr2/descend_rerun/`: per-replicate simulation and gate outputs, runtime and
high-dimensional tables, score caches, figures, and queue markers. They are force-added
to git because `revision_experiments/results/` is gitignored. The authoritative file list
and SHA-256 hashes are in the manuscript repo at `rerun_plan/work/post_august_inventory.csv`;
verify the copied files with `python work/verify_post_august.py` from `rerun_plan/`.

### `rerun_queue/` -- the job queue

Versioned copies. The live copies run from the manuscript repo's `rerun_plan/` folder, because they keep their job
list, logs, locks and done markers next to themselves (`$PSScriptRoot`). Run them from there, in PowerShell.

| File | Purpose |
|---|---|
| `run_queue_jobs.csv` | the 96 jobs: order, id, group, script, arguments, done marker, dependencies, time estimate |
| `run_queue.ps1` | runs the jobs of one lane in order; skips jobs with a done marker |
| `run_chain.ps1` | phase 1: simulation lane (24 workers) beside the serial lane; phase 2: the timing lane alone, after 5 quiet minutes |
| `watch_queue.ps1` | waits until phase 1 ends, the chain finishes, a job fails or the chain stops |
| `queue_status.py`, `queue_remaining.py` | per-job status; remaining jobs (run with cwd = `rerun_plan`) |
| `check_replicate_csvs.py` | integrity of the per-replicate CSVs |
| `chunk_rate.py` | replicates per minute per log segment |
| `invariance_test.ps1`, `invariance_compare.py` | check that results do not depend on the worker count |

### `rerun_build/` -- corrections outside the rerun

| File | Purpose |
|---|---|
| `make_corrections_c3.py` | the 80 TR1-vs-TR2 cells (TR1's published values) and the 16 MST d = 50, 100 cells (driver output); writes `corrections_c3.csv` and `corrections_all.csv` |
| `check_red_diff.py` | every change to a tex file against `fea5655` (state as submitted) must lie inside `\red{...}` |
| `c3/` | the investigation behind those cells: TR1 history, the 2024 workbook, the html outputs, the MST row-name defect (`c3_findings.md`) |

These read their inputs relative to `rerun_plan/` (see the path constants at the top of each file).
