# Cluster Catch Digraphs (CCDs) for Outlier Detection and Clustering

Source code, simulation scripts, and benchmark datasets accompanying the
following work on Cluster Catch Digraphs:

- Shi, R., Ceyhan, E., Billor, N. **Shape-Adaptive Outlier Detection Using
  Cluster and Mutual Catch Digraphs.** *Neurocomputing* (in revision, 2026).
- Shi, R., Ceyhan, E., Billor, N. **Outlyingness Scores with Cluster Catch
  Digraphs for Identifying High-Dimensional and Collective Outliers.**
  *Pattern Recognition* (revision submitted, 2026).
- Shi, R., Ceyhan, E., Billor, N. **Outlier Detection with Cluster Catch
  Digraphs.** arXiv:2409.11596, 2024 (the preprint of the Neurocomputing
  paper). <https://arxiv.org/abs/2409.11596>
- Shi, R., Ceyhan, E. **Clustering with Uniformity- and Neighbor-Based
  Random Geometric Graphs.** arXiv:2501.06268, 2025.
  <https://arxiv.org/abs/2501.06268>

The repository is structured so that any external researcher can locate
and re-run the exact scripts and data used in the four works listed
above. Every `source()`, `load()`, `setwd()`, and `save.image()` call
has been rewritten to use
[`here::here()`](https://here.r-lib.org/), so the scripts run as-is from
a fresh clone after `install.packages("here")`.

### Revision experiments

The experiments run for the journal revisions are in
`revision_experiments/` (see its README):

- `revision_experiments/tr1/` -- the Neurocomputing paper.
  `revision_experiments/tr1/FINDINGS.md` maps every published table and
  number to its script and result file.
- `revision_experiments/tr2/` -- the Pattern Recognition paper. The tr2
  section of `revision_experiments/README.md` maps the results of the
  revision experiments to their scripts and committed result files;
  `revision_experiments/tr2/FINDINGS.md` is the running log. Run the
  scripts from `main`; the tag `pattern-recognition-revision` keeps a
  snapshot of the code and result files as submitted.

> ### ⚠️ Files under `simulations/` that are **outputs**, not source
>
> Two kinds of files in the simulation tree are captured outputs from
> previous runs, not inputs you should edit:
>
> - **~275 `*.html` files** (e.g. `Real_Data_DBSCAN.html`) — R Markdown
>   / R Notebook knit outputs of the matching `*.R` scripts.
> - **~2,685 `slurm-*.out` files** — stdout/stderr captured from the
>   SLURM HPC jobs of the original runs. For the Neurocomputing paper the
>   simulation values of the four proposed methods come from per-replicate
>   reruns in `revision_experiments/results/tr1/sim_replicates/`
>   (`revision_experiments/tr1/FINDINGS.md`, section 1a).
>
> Both are kept for reference (so you can see what a successful run
> produced and inspect the original numerical output) but they are
> **not** source, inputs, or documentation. **Only the `*.R` files in
> those directories are runnable.** If you regenerate results, the
> `.html` and `.out` files will be overwritten or replaced.

---

## Repository layout

```
.
├── R/                              shared library code (sourced by everything else)
│   ├── ccds/                       core CCD function libraries
│   │   ├── NN-test_quantile/       per-dimension NN test quantile R scripts
│   │   └── RK-test_quantile/       per-dimension RK test quantile R scripts
│   ├── general_functions/          generation, counting, ratio helpers
│   ├── NN-test_quantile/           cluster-tree NN test quantile R scripts
│   └── RK-test_quantile/           cluster-tree RK test quantile R scripts
│
├── methods/                        method definitions / driver wrappers
│   ├── clustering/                 RK-, UN-, KS-CCDs clustering wrappers (arXiv:2501.06268)
│   ├── outlier_detection/          RU-, SU-, UN-, SUN-MCCDs (Neurocomputing; arXiv:2409.11596)
│   └── outlyingness_scores/        OOS / IOS scoring wrappers (Pattern Recognition manuscript)
│
├── simulations/                    Monte-Carlo experiments grouped by task
│   ├── clustering/                 RK_CCDs, UN_CCDs, KS_CCDs + baselines
│   ├── outlier_detection/          RU-, SU-, UN-, SUN-MCCDs, D-MCGs + baselines
│   └── outlyingness_scores/        OOS / IOS simulations + cutoff-calibration runs
│
├── data/                           benchmark real-world datasets
│   ├── clustering/                 datasets used for clustering benchmarks
│   └── outlier_detection/          datasets used for outlier-detection benchmarks
│
├── revision_experiments/           revision-cycle experiment pipelines: shared/ harness,
│                                   tr1/ (NEUCOM-D-26-15191), tr2/ (PR-D-26-05767);
│                                   see revision_experiments/README.md
│
├── rewrite_paths.py                one-shot path rewriter used during reorganization
│                                   (kept for reviewer audit; not used at runtime)
└── README.md                       this file
```

---

## Mapping: scripts → algorithms

### Algorithms proposed in this body of work

| Algorithm | Description | Method file (definition) | Simulation tree |
|---|---|---|---|
| **RK-CCDs** | Clustering via Ripley's *K*–function spatial-randomness test | `methods/clustering/RK-CCDs.R` | `simulations/clustering/RK_CCDs/` |
| **UN-CCDs** | Clustering via Nearest-Neighbour Distance (NND) spatial-randomness test | `methods/clustering/UN-CCDs.R` | `simulations/clustering/UN_CCDs/` |
| **KS-CCDs** | Clustering via Kolmogorov–Smirnov-type density statistic | `methods/clustering/KS-CCDs.R` | `simulations/clustering/KS_CCDs/` |
| **D-MCGs** | Density-based Mutual Catch Graphs for single-cluster outlier detection | (defined inside the simulation tree) | `simulations/outlier_detection/D-MCGs/` |
| **RU-MCCDs** | Rapid Uniformity-Based CCDs with Mutual Catch Graphs (RK-CCD + MCG); called U-MCCD in the Neurocomputing paper | `methods/outlier_detection/RU-MCCDs.R` | `simulations/outlier_detection/RU-MCCDs/` |
| **UN-MCCDs** | Uniformity- and Neighbour-based CCDs adapted for outlier detection | `methods/outlier_detection/UN-MCCD.R` | `simulations/outlier_detection/UN-MCCDs/` |
| **SU-MCCDs** | Shape-adaptive variant of RU-MCCDs | `methods/outlier_detection/SU-MCCDs.R` | `simulations/outlier_detection/SU-MCCDs/` |
| **SUN-MCCDs** | Shape-adaptive variant of UN-MCCDs | `methods/outlier_detection/SUN-MCCD.R` | `simulations/outlier_detection/SUN-MCCDs/` |
| **OOS** | Outbound Outlyingness Score: ratio of mean neighbour-density to a point's vicinity density | `methods/outlyingness_scores/Outlyingness_Score.R` | `simulations/outlyingness_scores/RKCCD_OOS_IOS/`, `simulations/outlyingness_scores/UNCCD_OOS_IOS/` |
| **IOS** | Inbound Outlyingness Score: inverse of cumulative inbound-neighbour influence; substantially more resistant than OOS to masking when collective outliers receive less weighted inbound support than genuine cluster members | `methods/outlyingness_scores/Outlyingness_Score.R` (shared with OOS) | same as OOS |
| **RKCCD-OOS / RKCCD-IOS** | OOS / IOS computed on the RK-CCD covering-ball digraph | `methods/outlyingness_scores/RKCCD_OOS_IOS.R` | `simulations/outlyingness_scores/RKCCD_OOS_IOS/` |
| **UNCCD-OOS / UNCCD-IOS** | OOS / IOS computed on the UN-CCD covering-ball digraph | `methods/outlyingness_scores/UNCCD_OOS_IOS.R` | `simulations/outlyingness_scores/UNCCD_OOS_IOS/` |

### Baseline methods benchmarked against the proposals

| Baseline | Used for | Implementation |
|---|---|---|
| DBSCAN | clustering & outlier detection | `simulations/clustering/Algo_Compare_Clustering/DBSCAN/`, `simulations/outlier_detection/Algo_Compare_OutlierDetection/DBSCAN/` |
| K-means++ | clustering | `simulations/clustering/Algo_Compare_Clustering/K-means++/` |
| Louvain clustering | clustering | `simulations/clustering/Algo_Compare_Clustering/Louvain/` |
| Spectral clustering | clustering | `simulations/clustering/Algo_Compare_Clustering/Spectral_Clustering/` |
| Minimum Spanning Tree (MST) | clustering & outlier detection | `simulations/clustering/Algo_Compare_Clustering/MST/`, `simulations/outlier_detection/Algo_Compare_OutlierDetection/MST/` |
| Local Outlier Factor (LOF) | outlier detection | `simulations/outlier_detection/Algo_Compare_OutlierDetection/LOF/` |
| Isolation Forest (iForest) | outlier detection | `simulations/outlier_detection/Algo_Compare_OutlierDetection/Isolation Forest/` |
| ODIN (in-degree number) | outlier detection | `simulations/outlier_detection/Algo_Compare_OutlierDetection/ODIN/` |

The Neurocomputing paper's real-data study adds eight more competitors
(ECOD, COPOD, DIF, LUNAR, HDBSCAN with GLOSH, OPTICS, mutual-kNN and SNN),
run in Python by `revision_experiments/tr1/81_wp4_baselines.py`; see
`revision_experiments/README.md`. The Pattern Recognition paper adds three
PyOD detectors (ECOD, LUNAR and a deep autoencoder), run by
`revision_experiments/tr2/08_wp6_pyod_baselines.py`.

### Cutoff calibration (OOS / IOS thresholds)

| Cluster-process model | Folder |
|---|---|
| Uniform clusters | `simulations/outlyingness_scores/Uniform_cutoffs/` |
| Gaussian clusters | `simulations/outlyingness_scores/Gaussian_cutoffs/` |

The two scripts used by the OOS/IOS manuscript are
`RKCCD_OOS_IOS_cutoff.R` (RKCCD-based OOS/IOS thresholds) and
`NNCCD_OOS_IOS_cutoff.R` (UNCCD-based OOS/IOS thresholds — `NNCCD` is
the legacy name for UNCCD on disk). `FCCD_IOS_cutoff.R` and
`FNNCCD_IOS_cutoff.R` are calibrations for earlier shape-adaptive CCD
variants and are kept for reference.

---

## Mapping: datasets → benchmark experiments

### Outlier-detection real datasets — `data/outlier_detection/`

The 13 datasets used in the OOS/IOS manuscript are listed first; the
remaining datasets are archived alongside them and used in extended
benchmarks for the MCCD-family methods (arXiv:2409.11596). The
Neurocomputing paper uses 16 of them, all but Yeast. Its four data sets
above d = 21 (letter, mnist, musk, arrhythmia) are in
`revision_experiments/results/tr1/wp5/data/`, prepared by
`revision_experiments/tr1/84a_wp5_fetch_convert.py`.

**Used in the OOS/IOS manuscript:**

| Dataset | File(s) |
|---|---|
| Hepatitis | `Hepatitis_withoutdupl_10_v01.arff` |
| Lymphography | `Lymphography_withoutdupl_norm_idf.arff` |
| Glass | `glass.mat`, `glass_desc.pdf` |
| WBC (Wisconsin Breast Cancer) | `WBC_withoutdupl_norm_v02.arff` |
| Vertebral | `vertebral.mat`, `Vertebral_desc.pdf` |
| Stamps | `Stamps_withoutdupl_norm_09.arff` |
| WDBC (Diagnostic Breast Cancer) | `WDBC_withoutdupl_norm_v02.arff` |
| Vowels | `vowels.mat`, `Vowels_desc.pdf` |
| Thyroid | `thyroid.mat`, `Thyroid_desc.pdf` |
| Wilt | `Wilt_withoutdupl_05.arff` |
| Arrhythmia | `arrhythmia.mat`, `arrhythmia_raw.csv` |
| Musk | `musk.npz`, `musk_raw.csv` |
| Speech | `speech.npz`, `speech_raw.csv` |

The `*_raw.csv` files are written from the `.mat`/`.npz` originals by
`revision_experiments/tr2/02b_convert_highdim.py`. `internetads.npz` is
loaded by the same pipeline but not reported in the paper.

**Additional datasets (extended MCCD benchmarks):**

| Dataset | File(s) |
|---|---|
| PageBlocks | `PageBlocks_withoutdupl_09.arff` |
| PenDigits | `PenDigits_withoutdupl_norm_v01.arff` |
| Pima | `Pima_withoutdupl_norm_10_v01.arff` |
| Shuttle | `Shuttle_withoutdupl_norm_v01.arff` |
| Waveform | `Waveform_withoutdupl_v01.arff` |
| Ecoli | `ecoli.csv`, `ecoli.mat` |
| Yeast | `yeast.data` |

`data/outlier_detection/RealData_Collection.R` and `LoadData.R` are
loader scripts that read each dataset into a uniform format. Per-dataset
descriptive PDFs sit alongside the data files.

### Clustering real datasets — `data/clustering/`

| Dataset | File(s) |
|---|---|
| Iris | `iris.data`, `Iris.pdf` |
| Wisconsin Breast Cancer (clustering) | `breast-cancer-wisconsin.data`, `Breast Cancer Wisconsin.pdf` |
| Lymphography | `lymphography.data`, `Lymphography .pdf` |
| Hepatitis | `hepatitis.data` |
| Glass | `glass.txt`, `glass_desc.pdf` |
| Yeast | `yeast.data`, `Yeast.pdf` |
| Seeds | `seeds_dataset.txt`, `seeds.pdf` |
| Wholesale Customers | `Wholesale customers data.csv`, `Wholesale customers.pdf` |
| Wine Quality | `winequality-red.csv`, `winequality-white.csv`, `wine_quality.pdf` |
| Blood Transfusion | `transfusion.data`, `Blood Transfusion Service Center.pdf` |
| Travel Reviews | `Travel Reviews.pdf` |
| User Knowledge Modeling | `user_knowlege.xls`, `User Knowledge Modeling.pdf` |
| Website Phishing | `PhishingData.arff`, `Website Phishing.pdf` |
| Waveform | `Waveform_withoutdupl_v01.arff`, `Waveform_desc.pdf` |
| Synthetic 2-D shapes | `D31.txt`, `R15.txt`, `aggregation.txt`, `compound.txt`, `jain.txt`, `asymmetric.txt`, `asymmetric_label.txt` |

`data/clustering/Real_Data_Collection.R` and
`Real_Data_Collection_full.R` load these into a uniform format.

---

## Reproducing the simulations

### Prerequisites

Install R (>= 4.1) and the `here` package, which is used by every script
to resolve paths relative to the repository root:

```r
install.packages("here")
```

The other R packages used across the simulations include `mclust`,
`igraph`, `parallel`, `doParallel`, `MASS`, `dbscan`, `isotree`,
`solitude`, `cluster`, `mvtnorm`, `spatstat`, and `farff`. Install
on demand as scripts complain.

### Running a single simulation

From any working directory, after cloning the repo:

```bash
cd Cluster-Catch-Digraphs-for-Clustering-and-Outlier-Detection
Rscript "simulations/outlyingness_scores/RKCCD_OOS_IOS/Simulation/Gaussian/3d/3d_2cls_n500_cont5%.R"
```

(The filename contains `%`, so quote it.) `here::here(...)` resolves
paths against the repository root (anchored by the `.git` directory),
so this is independent of the current working directory at invocation
time.

**Quantile tables**: the scripts read Monte Carlo quantile tables
(`*.RData`). The NN tables are in the repository; the RK tables are not
(they are 100-700 MB each). A missing table is generated on the spot the
first time a script needs it, and cached; see "Quantile tables" below.

### Running an entire experiment family

Each simulation folder contains the per-dimension and per-sample-size
scripts together with their SLURM `.out` job logs from the original HPC
runs. The folder layout typically reads:

```
<method>/Simulations/<distribution>/<dim>d/<dim>d_<setting>_n<size>.R
```

so a depth-first walk in `xargs Rscript` will reproduce the entire grid.
Expect long run times (hours to days) for the high-dimensional settings.

### Quantile tables

The simulation and real-data scripts load their tables through
`load_quantile_table()` in `R/ccds/quantile_table.R`. It loads the file
when it is in `R/NN-test_quantile/` or `R/RK-test_quantile/`, exactly as
`load()` did. Otherwise the table is generated on the spot with the
original Monte Carlo estimator, at the size of the data it serves, and
cached in `R/<RK|NN>-test_quantile/generated/`. A generated table
reproduces published numbers up to Monte Carlo error, not bit for bit.
Iterations, cores, seed and cache folder are set by environment
variables listed under "Quantile tables" in `revision_experiments/README.md`,
which also gives rough costs. The `*.R` scripts in `R/NN-test_quantile/`,
`R/RK-test_quantile/` and the subfolders under `R/ccds/` are the original
generator drivers. The repository ships 54 NN tables and no RK tables:
24 in `R/NN-test_quantile/` (the five Pattern Recognition revision tables
at 0.1%, d = 166, 274 and 400, plus 19 behind the TR3 results) and 30 in
`revision_experiments/results/tr3/alpha_tables/` (d = 2, 4, 5, 6, 7 and 9
at 80% to 99%).

---

## Notes on bundled vs missing artifacts

The MCCD simulation trees originally `source()`d files named `M-CCDs.R`,
`M-FCCDs.R`, `M-FNNCCDs.R`, and `M-NNCCDs.R`. These are earlier names for
the outlier-detection method wrappers and have been re-pointed at their
present-day equivalents. Similarly, `R/ccds/NN_CCD.R` was the legacy
filename for the UN-CCD function library:

| Old name | Present-day file |
|---|---|
| `M-CCDs.R` | `methods/outlier_detection/RU-MCCDs.R` |
| `M-FCCDs.R` | `methods/outlier_detection/SU-MCCDs.R` |
| `M-NNCCDs.R` | `methods/outlier_detection/UN-MCCD.R` |
| `M-FNNCCDs.R` | `methods/outlier_detection/SUN-MCCD.R` |
| `ccds/NN_CCD.R` | `R/ccds/UN_CCD.R` |

The only `source()` references that remain unmappable are NNCCD
threshold scripts referenced from deprecated `_old` simulation folders:

| Missing target | Where it would live | Affected simulations |
|---|---|---|
| NNCCD threshold scripts | `simulations/outlyingness_scores/NNCCD_OOS_IOS/Simulation/...` | only deprecated `_old/` runs under `simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/` |

The OOS/IOS results reported in the manuscript do not depend on these
missing files; the active RKCCD- and UNCCD-based simulation trees are
fully reproducible.

---

## Citation

If you use this code, please cite the manuscript and the relevant arXiv
preprints listed at the top of this file.
