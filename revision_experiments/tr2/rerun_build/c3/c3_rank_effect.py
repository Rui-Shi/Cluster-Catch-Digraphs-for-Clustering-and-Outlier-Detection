"""c3_rank_effect.py -- how much would the printed F2 ranking table (main text Table 1, tab:Complex_Cluster_Ranking2) move if the 80 cells
were replaced by TR1's / the html values?  Read-only; no table is edited.

1. Recompute the 13-method F2 ranks of every (process, d) column from the printed F2 values (PLAN\\build\\printed_values.csv, metric F2) and
   compare with the printed ranks (metric F2_rank). Ties get the best (minimum) rank; the check below says whether this reproduces the print.
2. Scenario A: the 80 cells replaced by TR1's published value for all groups except SU-/SUN-MCCD d=5, plus the MST d=50, 100 cells (Thomas, Mixed)
   replaced by the html means (half-up).
   Scenario B: A and, in addition, SU-/SUN-MCCD d=5 replaced by TR1's S_min = 0.05 values.
Writes c3_rank_effect.csv (one row per changed rank cell) and prints counts. Usage: python -B -I c3_rank_effect.py
"""
import csv
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
HERE = PLAN / "work" / "c3"
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8")))
PV = [r for r in rd(PLAN / "build" / "printed_values.csv") if r["kind"] == "data" and r["table_label"] == "tab:Complex_Cluster_Ranking2" or (r["kind"] == "data" and r["metric"] == "F2" and r["setting"] in ("Matern", "Thomas", "Mixed"))]
F2, RANK = {}, {}
for r in rd(PLAN / "build" / "printed_values.csv"):
    if r["kind"] != "data" or r["setting"] not in ("Matern", "Thomas", "Mixed") or not r["d"]:
        continue
    key = (r["setting"], int(r["d"]), r["row_label"])
    if r["metric"] == "F2":
        F2[key] = float(r["value"])
    elif r["metric"] == "F2_rank":
        RANK[key] = int(float(r["value"]))
cols = sorted({(k[0], k[1]) for k in F2})
methods = sorted({k[2] for k in F2})
print("columns", len(cols), "methods", len(methods))


def ranks(f2):
    out = {}
    for c in cols:
        vals = {m: f2.get((c[0], c[1], m)) for m in methods}
        for m, v in vals.items():
            out[(c[0], c[1], m)] = 1 + sum(1 for w in vals.values() if w is not None and w > v)
    return out


base = ranks(F2)
bad = [k for k in RANK if base.get(k) != RANK[k]]
print("printed F2_rank cells:", len(RANK), " reproduced from printed F2 (ties = min rank):", len(RANK) - len(bad))
for k in bad[:12]:
    print("  not reproduced:", k, "printed", RANK[k], "recomputed", base[k])
diff = [r for r in rd(PLAN / "build" / "tr1_vs_tr2_diff.csv") if r["applied"] == "no" and r["metric"] == "F2"]
html = {(r["setting"], int(r["d"])): r for r in rd(HERE / "c3_baseline_html_compare.csv") if r["method"] == "MST"}
A = dict(F2)
B = dict(F2)
for r in diff:
    k = (r["setting"], int(r["d"]), r["row_label"])
    B[k] = float(r["tr1_published"])
    if not (r["row_label"] in ("SU-MCCDs", "SUN-MCCDs") and r["d"] == "5"):
        A[k] = float(r["tr1_published"])
for s in ("Thomas", "Mixed"):
    for d in (50, 100):
        v = float(html[(s, d)]["html_halfup_F2"])
        A[(s, d, "MST")] = v
        B[(s, d, "MST")] = v
rows = []
for name, scen in (("A", A), ("B", B)):
    rk = ranks(scen)
    ch = [k for k in rk if rk[k] != base[k]]
    print("scenario %s: F2 cells replaced %d, rank cells changed %d of %d; top-3 (bold) membership changes in %d cells" % (name, sum(scen[k] != F2[k] for k in F2), len(ch), len(rk), sum((base[k] <= 3) != (rk[k] <= 3) for k in ch)))
    for k in sorted(ch):
        rows.append([name, k[0], k[1], k[2], RANK.get(k, ""), base[k], rk[k], "yes" if (base[k] <= 3) != (rk[k] <= 3) else "no"])
with open(HERE / "c3_rank_effect.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["scenario", "setting", "d", "method", "printed_rank", "recomputed_rank_now", "rank_after_replacement", "top3_membership_changes"])
    w.writerows(rows)
print("changed rank cells in B (setting, d, method: now -> after):")
for r in rows:
    if r[0] == "B":
        print("  ", r[1], r[2], r[3], r[5], "->", r[6])
