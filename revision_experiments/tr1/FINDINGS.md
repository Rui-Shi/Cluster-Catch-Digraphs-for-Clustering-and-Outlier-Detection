# tr1 findings index

Shi, R., Ceyhan, E., Billor, N. *Shape-Adaptive Outlier Detection Using
Cluster and Mutual Catch Digraphs.* Neurocomputing (in revision, 2026).

This file maps every table and headline number of the paper and its
supplementary material that comes from a tr1 experiment to the script that
produced it and the committed file that holds it. Script names are in
`revision_experiments/tr1/`; result paths are relative to
`revision_experiments/results/tr1/`. `revision_experiments/README.md` lists
every script with its purpose and outputs.

## 0. How to read this file

- Authority: a committed result file beats a findings note (`*_findings.md`,
  `WP*_FINDINGS*.md`), which beats this index.
- Scripts and files that no published result rests on (probes, audits of
  the submitted tables, checks of intermediate runs, superseded runs, console
  logs) were removed from `main` on 2026-10-24 and are kept on the branch
  `tr1-revision-experiments` (commit `b9a77d7`); the log in section 5
  still names some of them.
- Most drivers checkpoint per cell, so rerunning one against a committed
  file computes nothing new; move the file aside first.
- The Monte Carlo quantile tables are not in the repository. A missing table
  is generated on the spot by `R/ccds/quantile_table.R`, so a rerun
  reproduces a published number up to Monte Carlo error, not bit for bit.
- Every value of the Section 5 and supplementary simulation tables is listed
  in `tr1/section5_cells.csv` with its source, and `104_section5_check.py`
  recomputes it (see section 1a). The drivers under
  `simulations/outlier_detection/` are the simulation code; their SLURM logs
  (`slurm-*.out`) and rendered `.html` files are the outputs of the original
  cluster runs, which hold means only and are superseded wherever
  `sim_replicates/` has the driver's file.

## 1. Main text

| Item | Reports | Script(s) | Committed file(s) | Notes |
|---|---|---|---|---|
| `tab:alpha_sim` | MC-SRT level by method family and simulation dimension | `shared/harness.R` resolvers; `68` (grid check) | `wp2a_verify_sim_grid.csv` | SUN-MCCD Neyman-Scott d = 10 drivers now load the 0.1% table (see `97`). |
| `tab:alpha_real` | MC-SRT level per real data set | `63`-`68`, `71`-`78` | `wp2a_provenance_verify.csv`, `wp2a_verify_rk_distinct.csv`, `wp2c_manuscript_tables.csv` | `tr1/INSTALLED_REGEN999_TABLES.md` records the regenerated 0.1% NN tables. |
| `tab:Real_Data` | n, d, contamination of the 16 real data sets | `32`, `80` | `dataset_inventory.csv`, `wp4/data/manifest.csv` | Inclusion rule: `tr1/BENCHMARK_EXPANSION_RULE.md`. |
| `tab:Real_Data_Result_Summary` | F2 ranks over 17 methods | `82` | `wp4/WP4_FINDINGS.md`, `wp4/wp4_metrics_main.csv`; the nine original methods from their raw result files (see `SM-tab:Real_Data_Result2.1`) | Mutual-kNN and SNN at k = round(sqrt(n)); values rounded half up. |
| `tab:Real_Data_Aggregate` | Mean/median F2 and BA, two method groups | `82` | `wp4/WP4_FINDINGS.md`, `wp4/wp4_metrics_main.csv` | Label-chosen k rows: `MutualKNN-oracle`, `SNN-oracle`. Exact means and medians of the half-up per-data-set values, rounded half up; `82` stops unless all 76 printed values are reproduced. |
| `tab:wp5_highd` | Results above d = 21 (letter, mnist, musk, arrhythmia) | `84`, `84b` | `wp5/wp5_metrics_main.csv`, `wp5/wp5_highd_results.csv` | U-/SU-MCCD n/a at musk and arrhythmia. |
| `tab:wp6_runtime` | Median time and memory | `91`, `91b`, `91c`, `95` | `wp6/91_wp6_runtime_n.csv`, `wp6/91_wp6_runtime_d.csv`, `wp6/91b_wp6_runtime_py_summary.csv`, `wp6/91c_wp6_runtime_ksqrt_summary.csv`, `wp6_incr/95_ab_runtime_n.csv`, `wp6_incr/95_ab_runtime_d.csv` | UN-/SUN-MCCD rows from `94`'s paired run through `95`. Mutual-kNN and SNN rows from `91c` (rule `ksqrt`, k = round(sqrt(n))). |
| `tab:Complex_Cluster_Compact` | Neyman-Scott F2 ranks | `100`, `97`, `103`; original runs | `sim_replicates/`, `ns_sun_d10/97_{Matern,Thomas,Mix}_d10_999_sun_fixidx_smin0.csv`, `ns_baseline_fix/DBSCAN/` | Source of each value in `section5_cells.csv`. |
| Wilcoxon, 5 of 32 | SUN-MCCD against 16 methods on F2 and BA, Holm per block | `92` | `wp3/wilcoxon_real.csv` | Significant: UN-MCCD on F2; DBSCAN, DIF, ODIN, MST on BA. |
| Mutual-kNN, 11 of 16 | SUN-MCCD F2 above mutual-kNN (both k rules) | `82` | `wp4/wp4_metrics_main.csv`, `wp4/WP4_FINDINGS.md` | UN-MCCD above it on 7 of 16. |
| Runtime exponents | log-log slopes of time and memory in n | `91`, `95` | `wp6/91_wp6_slope.csv` (U-/SU-MCCD 1.927/1.899), `wp6_incr/95_ab_slope.csv` (UN-/SUN-MCCD 1.988/1.932) | |
| Search direction | n = 500, d = 10: descending 4.92/6.09 s, ascending 0.97/2.10 s (UN-/SUN-MCCD) | `96 --tag=_fixidx`, `95` | `wp6_incr/96_direction_raw_fixidx.csv`, `wp6_incr/95_direction_summary_fixidx.csv` | Medians of 10 reps. |
| Neyman-Scott d = 10 SUN-MCCD | F2 0.943 (Matern), 0.891 (Thomas), 0.901 (mixed) at 0.1%, S_min = 0 | `97 --tag=_fixidx_smin0` | `ns_sun_d10/97_*_d10_999_sun_fixidx_smin0.csv` | 1000 reps each. |
| RK zero-quantile share | 51.3%, 91.4%, 100%, 100% at d = 32, 100, 166, 274 | `84` | `wp5/rk_degeneracy.csv` | |
| Section 5 tables and line figures | Uniform and Gaussian grid, robustness checks, Neyman-Scott | `100` (`100b` queue), `97`, `103`, `104` | `sim_replicates/`, `ns_sun_d10/`, `ns_baseline_fix/`, `tr1/section5_cells.csv` | See section 1a. |

The four remaining main-text tables (`tab:delta-lineage`, `tab:acronym`,
`tab:mccd-design-family`, `tab:space_time`) hold definitions and proved
bounds, not results.

## 1a. Section 5 and supplementary simulation values

`tr1/section5_cells.csv` has one row per printed value (3228): table unit,
setting, d, level, method, metric, printed value, and its source:

- `rerun_csv` (2774): a per-replicate file, its block and replicate count,
  and the command that writes it. `sim_replicates/<driver path>.csv` is
  written by `100_rerun_driver.R`, which runs the driver's own code and
  data and keeps one row per replicate (`block`, `rep`, `smin` and the
  driver's count columns: `success_rate` = TPR, `true_positive` = TNR,
  `BA`, `F2_score`; the Neyman-Scott drivers give `false_positive` = 1 - TNR
  instead of `true_positive` and `BA`). `--smin-rule=half` sets S_min to
  half the block's contamination level; `--reps=100` keeps the first 100
  of the driver's data sets (U-MCCD and SU-MCCD at d < 10). The two
  uniform d = 2, n = 1000 cells of U-MCCD and SU-MCCD were run in parts
  (`102_colab_orchestrator.py` on Colab, `--rep-from` locally) and merged.
- `original_run_output` (14): a SLURM log or rendered `.html` of the
  original cluster runs.
- `as_published` (440, all in the Neyman-Scott tables: the five baselines
  and the proposed-method cells that were not rerun): values of the
  original runs, printed as they were.

A value is the mean over replicates of the per-replicate metric, rounded
half up to three decimals; in the Neyman-Scott tables BA is the average of
the printed TPR and TNR. `python revision_experiments/tr1/104_section5_check.py`
recomputes every `rerun_csv` value and checks replicate counts and S_min:
2774 of 2774 reproduced.

## 2. Supplementary material

| Label | Reports | Script(s) | Committed file(s) |
|---|---|---|---|
| `SM-tab:Real_Data_Result2.1`, `2.2` | TPR/TNR and BA/F2 of the nine original methods on 16 sets | `23`, `28`, `33`, `38`, `44`, `51`, `78b`, `82` | exact values: `regen_final_*.csv`, `wp2c_rerun_alpha001.csv` (UN-MCCD waveform), `wp2a_smin_sweep16.csv` and `wp2a_smin_bigfour.csv` (SU-MCCD at S_min = 0.05), `wp2c_sun_smin_rerun_fixed.csv` (SUN-MCCD at S_min = 0.05), `lof_original8.csv`, `regen_baselines.csv`, `final_baselines.csv`; rounded half up by `82` |
| `SM-tab:WP4_Aggregate17`, `WP4_T2`, `WP4_Result1`, `WP4_Result2`, `WP4_mkNN`, `WP4_native`, `WP4_seeds` | The 17-method comparison, at contamination 0.1 and at the true rate; native labels; DIF/LUNAR seed spread | `81`, `82`, `83` | `wp4/wp4_metrics_main.csv`, `wp4/wp4_metrics_long.csv`, `wp4/scores/`, `wp4/WP4_FINDINGS.md` |
| `SM-tab:stability` | Label changes and BA spread under perturbation | `45` | `wp2b_stability_summary_smin005.csv`, `wp2b_determinism_smin005.csv`, `wp2b_seed_stability_smin005.csv` |
| `SM-sec:stability` (paragraph "Determinism and perturbations") | UN-MCCD and SUN-MCCD rerun on NND tables built from new random draws: 25 comparisons, labels unchanged except 2 of 1452 on vowels (UN-MCCD), cluster counts unchanged | `99` | `table_seed/table_seed_summary.csv`, `table_seed/table_seed_comparisons.csv`, `table_seed/table_seed_cells.csv`, `table_seed/tables.csv` |
| `SM-tab:alpha_rk_real` | RK-based detectors over the alpha range | `42 --smin=0.05 --tag=_smin005`, `46`, `47 --tag=_smin005` | `wp2a_alpha_sweep_smin005.csv`, `wp2a_alpha_summary_smin005.csv`, `wp2a_alpha_operating_range_smin005.csv` (S_min = 0.05) |
| `SM-sec:param_sensitivity` (density-search tolerance) | KS-CCD tolerance from 0.001 to 1 | `40 --smin=0.05 --tag=_smin005` | `wp2a_tolerance_sweep_smin005.csv`, `wp2a_tolerance_summary_smin005.csv` |
| `SM-sec:param_sensitivity` (search direction) | Ascending against descending radius search, UN-MCCD and SUN-MCCD, 16 real data sets | `43 --smin=0.05` (the seven largest data sets in separate runs, concatenated), `52 --tag=_fixidx16` | `wp2a_direction_sweep_fixidx16.csv`, `wp2a_direction_summary_fixidx16.csv`, `wp2a_direction_findings_fixidx16.md` |
| `SM-tab:alpha_nn_real` | NND-based detectors, wilt and pageblocks | `50` | `wp2a_nn_alpha_bigsets.csv` |
| `SM-tab:rk_degeneracy` | Share of zero RK critical values, d = 5-50 | `49` | `wp2a_rk_table_degeneracy.csv` |
| `SM-tab:rk_behaviour` | RK-based detectors on a synthetic dimension grid | `49` | `wp2a_rk_saturation_summary.csv`, `wp2a_rk_saturation.csv` |
| `SM-tab:smin_plateau` | S_min sensitivity, five largest sets | `51`, `54`, `78b` | `wp2a_smin_bigfour.csv`, `wp2c_plateau_table.csv`, `wp2c_sun_smin_rerun_fixed.csv` |
| `SM-tab:smin_rules` | Six S_min rules on simulated data | `55`, `59` | `wp2c_simulation_summary.csv`, `wp2c_simulation_arm.csv` |
| `SM-tab:smin_zero_real` | Real-data means at four S_min values | `60`, `78b` | `wp2c_smin_zero_real.csv`, `wp2c_sun_smin_rerun_fixed.csv` |
| `SM-tab:param_provenance` | Parameter source per method | `92` | `wp3/parameter_provenance.csv` |
| `SM-tab:wp9-ablation`, `wp9-paired` | SUN-MCCD component ablation | `89` | `wp9/wp9_ablation_summary.csv`, `wp9/wp9_paired_diff.csv`, `wp9/wp9_ablation.csv` |
| `SM-tab:wilcoxon`, `wilcoxon_U`, `wilcoxon_SU`, `wilcoxon_UN` | Paired Wilcoxon tests, Holm per block | `92` | `wp3/wilcoxon_real.csv` |
| `SM-tab:wp5_datasets` | Data sets above d = 21 | `84a` | `wp5/data/manifest.csv` |
| `SM-tab:wp5_rk` | Zero RK critical values above d = 21 | `84` | `wp5/rk_degeneracy.csv` |
| `SM-tab:wp5_full` | All methods above d = 21 | `84`, `84b` | `wp5/wp5_metrics_long.csv`, `wp5/wp5_metrics_main.csv` |
| `SM-tab:Matern_*`, `Thomas_*`, `Matern-Thomas_*`, `Complex_Cluster_Ranking` | Neyman-Scott results and ranks | `100`, `97`, `103`; original runs | `sim_replicates/`, `ns_sun_d10/`, `ns_baseline_fix/`; per value in `section5_cells.csv` |
| Uniform and Gaussian grid, robustness tables (`SM-tab:robust-*`) | All four proposed methods | `100` | `sim_replicates/`; per value in `section5_cells.csv` |
| `SM-tab:wp8-boundary-gradient`, `wp8-boundary-overall` | Boundary false positives | `85` | `wp8/85_boundary_fp_summary.csv`, `wp8/85_boundary_fp.csv` |
| `SM-tab:wp8-outliertypes` | Outlier types | `86` | `wp8/86_outlier_types_summary.csv` |
| `SM-tab:wp8-smallcluster-flag`, `wp8-smallcluster-p3` | A small third cluster | `87` | `wp8/87_small_cluster_summary.csv` |
| `SM-tab:wp8-csr-alpha`, `wp8-csr-flagmatrix` | Departures from spatial randomness | `88` | `wp8/88_csr_violation_summary.csv` |
| `SM-tab:wp7-ari`, `wp7-khat` | Clustering quality | `90` | `wp7/wp7_summary_metrics.csv`, `wp7/wp7_khat_table.csv`, `wp7/wp7_metrics_long.csv` |
| `SM-tab:wp6-n-r`, `wp6-d-r` | Runtime of the R methods | `91`, `95` | `wp6/91_wp6_runtime_n.csv`, `wp6/91_wp6_runtime_d.csv`, `wp6_incr/95_ab_runtime_n.csv`, `wp6_incr/95_ab_runtime_d.csv` |
| `SM-tab:wp6-n-py`, `wp6-d-py` | Runtime of the Python competitors | `91b`, `91c` | `wp6/91b_wp6_runtime_py_summary.csv`; mutual-kNN and SNN rows from `wp6/91c_wp6_runtime_ksqrt_summary.csv` (rule `ksqrt`) |
| `SM-tab:wp6-slope` | Log-log exponents | `91`, `95` | `wp6/91_wp6_slope.csv`, `wp6_incr/95_ab_slope.csv` |

`SM-tab:focused-mc-settings` summarizes the legacy simulation settings.

## 3. Supersessions and overrides

- `wp2c_sun_smin_rerun_fixed.csv` (`78b`, repaired 0.1% NN tables)
  supersedes the SUN-MCCD cells of `wp2c_smin_zero_real.csv` and the SUN-MCCD
  waveform and PenDigits cells of `wp2a_smin_sweep16.csv` and
  `wp2a_smin_bigfour.csv` at the values it covers.
- The published stability results are the S_min = 0.05 vintage
  (`wp2b_*_smin005.csv`); the earlier S_min = 0.0625 run is on the archive
  branch.
- `wp2c_rerun_alpha001.csv` (six cells rerun with the regenerated 0.1% NN
  tables) and `wp2c_manuscript_tables.csv` (`78`) supersede the matching
  cells of `final_comparison.csv`. The printed real-data values are those of
  `82`, which reads the exact values of the raw result files and rounds
  exact ties half up; `final_comparison.csv` and `wp2c_manuscript_tables.csv`
  hold the earlier 3-decimal values, which differ at ties (four per-data-set
  cells of the nine methods, and some aggregates).
- `wp2a_alpha_claim_audit.csv` is the record before the table repair;
  `wp2a_provenance_verify.csv` is the check after it.
- `wp6_incr/94_ab_raw.csv` (paired timing) supersedes the `wp6_incr/91_*`
  re-timing of 2026-09-23, which ran on another day and is on the archive
  branch; `95` summarizes `94`.
- `wp6/91c_wp6_runtime_ksqrt_summary.csv` (rule `ksqrt`, k = round(sqrt(n)))
  supersedes the MutualKNN and SNN `k10` rows of
  `wp6/91b_wp6_runtime_py_summary.csv` in `tab:wp6_runtime` and
  `SM-tab:wp6-n-py` / `wp6-d-py`; `91b`'s k grid is kept as a record.
- `sim_replicates/` supersedes the SLURM logs and `.html` outputs of every
  driver it has a file for. Fourteen drivers were corrected in place
  (2026-11-14; SU-MCCD inter-cluster distance, UN-MCCD Gaussian proximity,
  SUN-MCCD Gaussian noise and number of clusters at d = 10, SU-MCCD mixed
  Neyman-Scott d = 20, DBSCAN Neyman-Scott d = 3); the logs beside them are
  those of the earlier settings.
- `wp2a_direction_*_fixidx16` (all sixteen data sets, descending-search
  index fixed in `ff343d6`), `wp6_incr/*_fixidx`, `ns_sun_d10/*_fixidx_smin0`
  and the `direction_descend` rows of `wp9/wp9_ablation.csv` replace the runs
  made with the earlier index; the alpha and tolerance sweeps at S_min = 0.05
  (`*_smin005`) replace those at 0.0625. The replaced files are in the
  history of `main`.
- The tr1 table-provenance scripts (`63`-`78`) record which duplicated NN
  tables were deleted and which 0.1% tables were installed in
  `tr1/DELETED_DUPLICATE_TABLES.md` and `tr1/INSTALLED_REGEN999_TABLES.md`.

## 4. Not in the repository, and how to get it

| What | How |
|---|---|
| Quantile tables (`R/RK-test_quantile/*.RData`, `R/NN-test_quantile/*.RData`) | Generated on the spot by `R/ccds/quantile_table.R` (settings and costs in `revision_experiments/README.md`). The original RK tables also hold the raw draws `Kest.m` that `42`, `46` and `49` re-reduce; those three need the original files. |
| Uncompressed WP8 cluster files | `gunzip -k wp8/*_clusters.csv.gz` (needed by `90`). |
| WP4 data CSVs | `80` rebuilds them from `data/outlier_detection/`. |
| Console logs, checkpoint files, smoke runs | Rerun the script. |
| Per-replicate labels of the Section 5 reruns (`--save-each` `.rds` files) | Not committed; rerun the driver with `100_rerun_driver.R`. The per-replicate metrics are in `sim_replicates/`. |
| Per-replicate output of the original Section 5 runs | Never kept; the SLURM logs hold the means only. `wp3/sim_variability_INVENTORY.md` records the search. |

## 5. Log

- **2026-08-09.** The nine original methods were regenerated on the 16 real
  data sets through the harness (`13`-`39`). Two loaders sort by the wrong
  column (glass, ecoli; `26`), which breaks positional scoring; all scoring
  now uses `evaluate()`.
- **2026-08-10.** Several NN tables were byte-identical at two levels (`62`,
  `70`); their true levels were estimated (`63`-`69`). S_min changed from
  0.0625 to the label-free constant 0.05 (`54`, `55`, `60`, `61`).
- **2026-08-11 to 12.** Genuine 0.1% NN tables were generated for d = 12,
  16, 18, 19 and 21 (`71`-`75`) and the six affected cells rerun
  (`wp2c_rerun_alpha001.csv`).
- **2026-09-05.** Harness audit: the NND test is a union of two marginal
  level-alpha tests (no Holm step); `get_simul()` requires an explicit
  level; tables shorter than the data are refused (`79`). WP3-WP9 ran under
  their protocols; the stability runs were repeated at S_min = 0.05.
- **2026-09-22 to 23.** SUN-MCCD S_min cells rerun on the repaired tables
  (`78b`). The NND radius search became incremental; radii and detector
  outputs are identical to the per-step search (`92b`, `93`) and the search
  is faster (`94`).
- **2026-09-24.** Ascending against descending radius search timed (`96`).
- **2026-09-26.** SUN-MCCD in the three Neyman-Scott settings at d = 10
  rerun at the stated 0.1% level (`97`; the drivers had loaded the 1%
  table). Mutual-kNN and SNN take k = round(sqrt(n)) as the primary rule.
  Two groups of SU-MCCD simulation drivers were fixed and checked with `98`
  (`su_driver_fix/`):
  - the d = 3, n = 1000 drivers had set d = 2. Rerun at d = 3 (22
    replicates): uniform TPR 1.000, TNR 0.99995 against 1.000 and 0.99984 in
    the paper's line figures; Gaussian F2 0.736 against 0.731. The figure
    points agree with the fixed drivers to three decimals and were kept;
  - the d = 50, n = 50 drivers had loaded the d = 2, 1% RK table; with that
    table the rerun reproduces those drivers' SLURM logs (uniform TNR 0.216).
    With the d = 50, 0.1% table (1000 replicates): uniform TNR 0.591,
    F2 0.379; Gaussian TNR 0.588, F2 0.369. The line figures had held
    uniform TNR 0.568, F2 0.379 and Gaussian TNR 0.581, F2 0.386: F2 agrees,
    but the TNR gap exceeds Monte Carlo error (standard error about 0.006),
    so those points came from a run the committed code does not reproduce.
    In the revised figures (2026-09-28) the two points hold the fixed-driver
    values (`su_driver_fix/98_*_d50_n50_RK-test-simul_50d_999%_su.csv`).
- **2026-09-27.** tr1 scripts consolidated in `tr1/`; results committed.
- **2026-09-28.** Missing quantile tables are generated on the spot
  (`R/ccds/quantile_table.R`).
- **2026-10-10.** Table-seed stability (`99`, protocol
  `TABLE_SEED_STABILITY_PROTOCOL.md`): five new 10,000-draw NND tables
  at d = 18 and d = 19 and one at d = 12, plus, for UN-MCCD, the 1% table
  from the draws behind the stored 0.1% table; 25 comparisons on
  hepatitis, lymphography and vowels. Labels and cluster counts unchanged
  except 2 of 1452 vowels labels under UN-MCCD (Jaccard 0.997, BA
  -0.0007). Radii move for a few points (`radius_max_rel_change` up to 1).
  The new tables are not committed (`R/NN-test_quantile_seedstab/`).

- **2026-11-04 to 11.** The descending radius search read the quantile
  entry for one point fewer until `ff343d6`. Every Section 5 setting of the
  four proposed methods was rerun with per-replicate output (`100`, queues
  through `100b`): UN-MCCD and SUN-MCCD for the index fix; S_min half the
  contamination level at d < 10 (0.05 in the Neyman-Scott settings) and 0
  at d >= 10; U-MCCD and SU-MCCD at d < 10 on the first 100 data sets of
  each driver. The Gaussian drivers of the four methods set
  sigma = 1/sqrt(chi^2_{d,0.99}) (99% of each cluster inside a hypersphere).
  The real-data direction comparison, the WP9 descending variant and the
  direction timing were rerun with the fixed index; the alpha and
  tolerance sweeps at S_min = 0.05.
- **2026-11-14.** Corrected drivers moved in place of the originals;
  per-replicate files published in `sim_replicates/` with
  `section5_cells.csv` and `104`.

## 6. Protocols

Each package's design was committed before, or with, its driver:

| Protocol | Committed | Driver | Driver committed |
|---|---|---|---|
| `BENCHMARK_EXPANSION_RULE.md` | 294f8a5, 2026-08-09 00:29 | `33_final_baselines.R` (baselines on the eight added data sets) | 03fc090, 00:30 |
| `WP4_PROTOCOL.md` | 7653a17, 2026-09-05 17:18 | `81_wp4_baselines.py` | 8380363, 17:27 |
| `WP9_PROTOCOL.md` | c3afa38, 2026-09-05 18:45 | `89_wp9_ablation.R` | c3afa38 (same commit) |
| `WP3_PROTOCOL.md` | 29d1bdf, 2026-09-05 18:55 | `92_wp3_stats.R` | c9c23ea, 18:59 |
| `WP5_PROTOCOL.md` | d0594ab, 2026-09-05 18:55 | `84_wp5_highd.R` | c64985d, 19:00 |
| `WP8_PROTOCOL.md` | 5ed690c, 2026-09-05 18:59 | `85_wp8_boundary_fp.R` | 5ed690c (same commit) |
| `WP6_PROTOCOL.md` | caecfe8, 2026-09-05 23:06 | `91_wp6_runtime.R` | bd0681d, 23:12 |
| `WP7_PROTOCOL.md` | a0ee266, 2026-09-05 23:12 | `90_wp7_clustering_quality.R` | 7b1d350, 23:18 |

Changes made after a run are appended to each protocol as dated notes.
