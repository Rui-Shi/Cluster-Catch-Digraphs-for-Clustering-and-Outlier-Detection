"""104_section5_check.py -- recompute the Section 5 and Supplement simulation values from the per-replicate files.

tr1/section5_cells.csv has one row per printed simulation value (unit, setting, d, level, method, metric, printed).
Its source_class says where the value comes from:
  rerun_csv            a per-replicate CSV in this repository (file, block, n_reps; command writes the file);
  original_run_output  a log or rendered output of the original cluster runs (file);
  as_published         a value of the original runs that is printed as it was (no per-replicate file).
For every rerun_csv row this script takes the block's replicates from the file, checks that there are n_reps of them
and that the S_min recorded in the file is the one listed, averages the per-replicate metric, rounds the mean half up
to three decimals and compares it with the printed value. Metric columns:
  tr1/100_rerun_driver.R output: TPR = success_rate, TNR = true_positive, BA, F2 = F2_score (the drivers' own names;
    the Neyman-Scott drivers return false_positive instead of true_positive and BA: TNR = 1 - false_positive, and
    BA is the average of the printed three-decimal TPR and TNR, as in the Neyman-Scott tables);
  tr1/97_sun_ns_d10_rerun.R output: TPR, TNR = 1 - FPR, BA = (TPR + TNR) / 2 per replicate, F2;
  tr1/103_ns_baseline_driver.R output: TPR, TNR, BA, F2.
For original_run_output rows it checks that the file exists. as_published rows are only counted.
Usage (from the repository root): python revision_experiments/tr1/104_section5_check.py
Exit code 1 if any value is not reproduced or any file is missing."""
import csv
import os
import sys
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MAP = os.path.join(ROOT, "revision_experiments", "tr1", "section5_cells.csv")
RUNNER = {"TPR": "success_rate", "TNR": "true_positive", "BA": "BA", "F2": "F2_score"}


def p3(x):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


cache = {}


def load(path):
    if path not in cache:
        d = pd.read_csv(os.path.join(ROOT, path))
        if "FPR" in d.columns:                      # tr1/97
            d["TNR"] = 1 - d["FPR"]
            d["BA"] = (d["TPR"] + d["TNR"]) / 2
        if "false_positive" in d.columns:           # Neyman-Scott drivers: their count function returns the FPR
            d["true_positive"] = 1 - d["false_positive"]
            d["BA"] = (d["success_rate"] + d["true_positive"]) / 2
        cache[path] = d
    return cache[path]


count = Counter()
bad = []
for r in csv.DictReader(open(MAP, encoding="utf-8")):
    cls = r["source_class"]
    if cls == "as_published":
        count["as_published"] += 1
        continue
    if not os.path.exists(os.path.join(ROOT, r["file"])):
        count[cls + ": file missing"] += 1
        bad.append(("missing", r["file"]))
        continue
    if cls == "original_run_output":
        count["original_run_output: file present"] += 1
        continue
    d = load(r["file"])
    if "block" in d.columns and r["block"]:
        d = d[d["block"] == int(float(r["block"]))]
    col = RUNNER[r["metric"]] if "success_rate" in d.columns else r["metric"]
    key = (r["unit"], r["setting"], r["d"], r["level"], r["method"], r["metric"])
    if len(d) != int(r["n_reps"]):
        count["rerun_csv: replicate count differs"] += 1
        bad.append(("n_reps", key, len(d), r["n_reps"]))
        continue
    if r["smin"] and "smin" in d.columns:
        s = set(d["smin"].dropna().round(12))
        want = {round(float(r["smin"]), 12)} if r["smin"] not in ("NA", "") else set()
        if s != want:
            count["rerun_csv: S_min differs"] += 1
            bad.append(("smin", key, sorted(s), r["smin"]))
            continue
    if r["metric"] == "BA" and "false_positive" in d.columns:
        # Neyman-Scott tables: BA is the average of the printed (3-decimal) TPR and TNR, rounded half up
        tpr, tnr = Decimal(p3(d["success_rate"].mean())), Decimal(p3(d["true_positive"].mean()))
        got = str(((tpr + tnr) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
    else:
        got = p3(d[col].mean())
    if got == r["printed"]:
        count["rerun_csv: reproduced"] += 1
    else:
        count["rerun_csv: differs"] += 1
        bad.append(("value", key, got, r["printed"]))

for k, v in sorted(count.items()):
    print(f"{v:6d}  {k}")
for b in bad[:50]:
    print("  ", b)
sys.exit(1 if bad else 0)
