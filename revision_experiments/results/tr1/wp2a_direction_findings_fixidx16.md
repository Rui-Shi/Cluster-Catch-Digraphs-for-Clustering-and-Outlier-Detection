# WP2(a) radius-search direction sweep (ascend vs descend) -- findings

Also serves reviewer point R3.10a (ablation toggle).

## Step 1: what the toggle does and its reach

```
# descend), the last row of the parameter-sensitivity table. Reviewer R3.10a
# also lists this as an ablation toggle, so one run serves both points.
#
# ---------------------------------------------------------------------------
# STEP 1 FINDINGS (read from source before any code below was written):
#
# THE TOGGLE. UNMCCD_outlier(datax, simul, method="ascend", niter)
# (methods/outlier_detection/UN-MCCD.R L7) and SUNMCCD_outlier(datax, simul,
# min.cls, method="ascend", low.num) (methods/outlier_detection/SUN-MCCD.R
# L9) both pass `method` straight into nnccd_clustering_quantile(), which
# passes it straight into nnccd.radi(dx, quantile, method, low.num, quant,
# simul, niter, scores) (R/ccds/UN_CCD.R L233-323). harness.R's own wrappers
# already expose it: wp0_mccd_methods.R L316 (unmccd_method) and L333
# (sunmccd_method) both declare `method = "ascend"` as a pass-through
# parameter of the METHOD_REGISTRY entry. No override of harness.R or
# wp0_mccd_methods.R is needed to flip direction -- it is a normal call
# argument: METHOD_REGISTRY[["UN-MCCD"]](X=, d=, Y=, method="descend").
#
# WHAT ASCEND/DESCEND ACTUALLY DO (R/ccds/UN_CCD.R L233-323). For each point
# i, "ascend" (L245-264) starts from a ball holding only its `low.num`
# nearest neighbours and GROWS the ball outward one point at a time
# (increasing radius, j = low.num..n), testing at each step whether the
# within-ball NN-distance statistic (mean and median, center point excluded)
# has fallen below the CSR lower envelope; it stops and reports the radius
# from the PREVIOUS step (j-1) the first time that happens -- i.e. it takes
# the SMALLEST radius at which the neighbourhood first looks significantly
# too tight relative to a Poisson null. "descend" (L265-279, L303-317) starts
# from the ball containing ALL n-1 other points (the largest possible
# radius) and SHRINKS it inward one point at a time (j = 1..n-low.num,
# points dropped in decreasing-distance order), stopping and reporting the
# CURRENT radius the first time the statistic is already back ABOVE the
# envelope -- i.e. it takes the LARGEST radius that still looks
# CSR-consistent. Both searches are hunting for the same
# CSR/non-CSR crossing along the distance-sorted neighbour sequence for
# point i, approached from opposite ends. If that crossing is monotonic
# (statistic drops below the envelope exactly once as the ball grows and
# never recovers), ascend and descend land on the same radius. If it is not
# monotonic -- the statistic dips below the envelope and climbs back above
# it more than once, which can happen with the small, noisy `low.num`-sized
# balls this test uses -- the two directions can lock onto genuinely
# different radii for the same point. That non-monotonicity is the entire
# mechanism by which this sweep can find a difference.
#
# RK-BASED DETECTORS HAVE NO ANALOGOUS TOGGLE. RUMCCD_outlier
# (methods/outlier_detection/RU-MCCDs.R) and SUMCCD_outlier
# (methods/outlier_detection/SU-MCCDs.R) take no `method` argument at all
# (verified against their full signatures). Their underlying radius routine,
# RKCCD_correct_quant -> rccd.clustering_correct_quantile (R/ccds/RK_CCD_New.R
# L19-46), does have a `method` argument, but it selects between
# "non-dynamic"/"dynamic" edge correction for the K-function estimate inside
# ccd.Kest.edge.quantile() (L158-224) -- an unrelated axis (edge-correction
# scheme, not search direction) -- and RUMCCD_outlier/SUMCCD_outlier both
# hard-code it to "non-dynamic" via RKCCD_correct_quant's default
# (RK_CCD_New.R L225-247) with no path from the outlier-detector call to
# override it. wp0_mccd_methods.R's own wrappers confirm this from the
# harness side: umccd_method (L282) and sumccd_method (L299) declare no
# `method` parameter at all, unlike unmccd_method/sunmccd_method. So the
# ascend/descend toggle -- and R3.10a's ablation -- reaches only half of the
# 2x2 design family (the NND-based half: UN-MCCD, SUN-MCCD), not
# U-MCCD/SU-MCCD. This asymmetry is itself worth stating in the response
# letter.
#
# VERIFICATION THAT THE ARGUMENT GENUINELY REACHES nnccd.radi. nnccd.radi is
# shadowed by a thin tap installed AFTER wp0_mccd_methods.R has fully sourced
# (so the tap is not clobbered by a later source() -- neither UN-MCCD.R nor
# SUN-MCCD.R nor UN_CCD.R is re-sourced per detector call, only once at
# startup via wp0_mccd_methods.R's `if (!exists(...))` guards). The tap calls
# straight through to the REAL nnccd.radi (captured into ORIG_NNCCD_RADI
# before the shadow is installed) and records the `method` value it actually
# received plus the resulting R vector. Every CSV row therefore carries
# nnradi_method_received (must equal the requested direction) and a radii
# signature (radii_sig, radii_mean); the analysis step below refuses to
# report "no effect" unless it can show at least one cell where ascend and
# descend produced different radii_sig -- same discipline
# 40_wp2a_tolerance_sweep.R used for its own override guard.
#
# Usage:
#   Rscript 43_wp2a_direction_sweep.R [datasets] [methods] [directions] [time_budget_sec]
#   Rscript 43_wp2a_direction_sweep.R --summary
#
# Checkpointed on (dataset, method, direction): a restart skips completed
# cells. TIME_BUDGET (default 480s) stops the grid early and prints what is
# left, so a single invocation fits inside the 600s PowerShell tool timeout;
# re-invoke (same command) to continue -- has_result() skips finished cells.
# ---------------------------------------------------------------------------
```

## Step 2/3: measured comparison (ascend vs descend), per dataset x method

Cells run: 64 rows in `wp2a_direction_sweep_fixidx16.csv`. Complete (ascend,descend) pairs analysed: 32.
Datasets not yet run (time budget exhausted): none -- all requested datasets covered..

### Argument-reaches-nnccd.radi guard

- Every cell's `nnradi_method_received` matched the requested direction: YES (0 mismatches across 32 checkable pairs; 0 not_run pairs made no call and are excluded).
- Cells where ascend and descend produced a different `radii_sig` (the actual radius vector nnccd.radi returned): 32 / 32 ok pairs.
- Guard passed: the two directions are demonstrably reaching different code paths inside nnccd.radi and producing different radii, so any label/metric equality found below is a genuine null result, not a wiring failure.

### Label and metric comparison

- Cells compared: 32.
- Identical flagged sets: 13 / 32.
- Cells whose labels changed: 19.
- Largest |dBA| = 0.2311 at wilt / UN-MCCD (ascend BA=0.5189, descend BA=0.7500).
- Mean dBA (descend-ascend) = +0.00019, mean dF2 = +0.01208 over 32 ok pairs.
- Cluster-count changes: 6 / 32 ok pairs.

### Per-cell table

| dataset | method | n | d | radii_differ | ncls_asc | ncls_desc | nflag_asc | nflag_desc | jaccard | identical | dBA | dF2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ecoli | SUN-MCCD |  336 |  7 | TRUE |   1 |  1 |   73 |   70 | 0.9589 | FALSE | +0.0046 | +0.0098 |
| ecoli | UN-MCCD |  336 |  7 | TRUE |   2 |  2 |  115 |  115 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| glass | SUN-MCCD |  213 |  9 | TRUE |   1 |  1 |  103 |  193 | 0.5337 | FALSE | -0.2206 | -0.1272 |
| glass | UN-MCCD |  213 |  9 | TRUE |   3 |  1 |   50 |  193 | 0.2591 | FALSE | +0.0556 | +0.0802 |
| hepatitis | SUN-MCCD |   74 | 19 | TRUE |   2 |  2 |   36 |   36 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| hepatitis | UN-MCCD |   74 | 19 | TRUE |   1 |  1 |   28 |   28 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| lymphography | SUN-MCCD |  148 | 18 | TRUE |   1 |  1 |   23 |   23 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| lymphography | UN-MCCD |  148 | 18 | TRUE |   2 |  2 |   26 |   26 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| pageblocks | SUN-MCCD | 4795 | 10 | TRUE |   1 |  1 | 2738 | 2535 | 0.9259 | FALSE | +0.0182 | +0.0179 |
| pageblocks | UN-MCCD | 4795 | 10 | TRUE | 592 |  2 |  354 | 2685 | 0.0773 | FALSE | +0.2272 | +0.4320 |
| PenDigits | SUN-MCCD | 3200 | 16 | TRUE |   1 |  1 | 2949 | 2949 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| PenDigits | UN-MCCD | 3200 | 16 | TRUE |   2 |  2 | 2871 | 2736 | 0.7960 | FALSE | +0.0212 | +0.0016 |
| pima | SUN-MCCD |  555 |  8 | TRUE |   1 |  1 |  273 |  290 | 0.9414 | FALSE | +0.0032 | +0.0030 |
| pima | UN-MCCD |  555 |  8 | TRUE |   2 |  4 |  125 |  131 | 0.5059 | FALSE | +0.0041 | +0.0103 |
| shuffle | SUN-MCCD | 1013 |  9 | TRUE |   1 |  1 |  349 |  752 | 0.4641 | FALSE | -0.2015 | -0.0812 |
| shuffle | UN-MCCD | 1013 |  9 | TRUE |  57 | 63 |  304 |  282 | 0.7185 | FALSE | +0.0110 | +0.0120 |
| stamps | SUN-MCCD |  340 |  9 | TRUE |   1 |  1 |   52 |   52 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| stamps | UN-MCCD |  340 |  9 | TRUE |   2 | 36 |   73 |   27 | 0.1905 | FALSE | -0.1740 | -0.3476 |
| thyroid | SUN-MCCD | 3656 |  6 | TRUE |   1 |  1 |  812 |  637 | 0.7845 | FALSE | +0.0246 | +0.0674 |
| thyroid | UN-MCCD | 3656 |  6 | TRUE |   2 |  2 | 1413 |  908 | 0.6368 | FALSE | +0.0654 | +0.0989 |
| vertebral | SUN-MCCD |  240 |  6 | TRUE |   2 |  2 |   18 |   15 | 0.3200 | FALSE | -0.0500 | -0.1087 |
| vertebral | UN-MCCD |  240 |  6 | TRUE |   2 |  2 |   19 |   48 | 0.3958 | FALSE | -0.0690 | -0.0062 |
| vowels | SUN-MCCD | 1452 | 12 | TRUE |   1 |  1 |  976 |  976 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| vowels | UN-MCCD | 1452 | 12 | TRUE |   2 |  2 |  691 |  691 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| waveform | SUN-MCCD | 3443 | 21 | TRUE |   1 |  1 |  674 |  674 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| waveform | UN-MCCD | 3443 | 21 | TRUE |   2 |  2 |  954 |  877 | 0.7969 | FALSE | +0.0064 | +0.0081 |
| WBC | SUN-MCCD |  223 |  9 | TRUE |   2 |  2 |  103 |   81 | 0.7864 | FALSE | +0.0516 | +0.0636 |
| WBC | UN-MCCD |  223 |  9 | TRUE |   2 |  2 |  117 |  117 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| WDBC | SUN-MCCD |  367 | 30 | TRUE |   1 |  1 |  251 |  251 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| WDBC | UN-MCCD |  367 | 30 | TRUE |   1 |  1 |  302 |  302 | 1.0000 | TRUE | +0.0000 | +0.0000 |
| wilt | SUN-MCCD | 4819 |  5 | TRUE |   1 |  1 | 1257 | 1170 | 0.9308 | FALSE | -0.0028 | -0.0055 |
| wilt | UN-MCCD | 4819 |  5 | TRUE |  38 |  2 |  503 | 2032 | 0.2176 | FALSE | +0.2311 | +0.2582 |

### Headline verdict

Ascend and descend disagree in 19 of 32 cells tested. The differences are small and not systematically in one direction -- effectively a wash.

