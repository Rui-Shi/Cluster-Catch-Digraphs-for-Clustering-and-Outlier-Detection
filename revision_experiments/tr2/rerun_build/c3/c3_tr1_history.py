"""c3_tr1_history.py -- TR1's Neyman-Scott tables (SupplementaryMaterial.tex) at several commits of the TR1 manuscript
repository, compared with TR2's printed values (fea5655 baseline) cell by cell.

Read-only: `git show` on G:\\Submissions\\TR1\\TR1_Neurocomputing_final (no checkout), reads
PLAN\\build\\printed_values.csv and PLAN\\build\\tr1_vs_tr2_diff.csv.
Writes PLAN\\work\\c3\\c3_tr1_history.csv: one row per (process, method, d, metric) of the 80 unapplied cells, with
TR2 printed, TR1 value at each commit, and the first TR1 commit from which the TR1 final value holds.
Also prints, for each commit, how many of the 80 + all 140 cells equal TR2's printed value.
Usage: python -B -I c3_tr1_history.py
"""
import csv
import re
import subprocess
import sys
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
TR1M = Path(r"G:\Submissions\TR1\TR1_Neurocomputing_final")
OUT = PLAN / "work" / "c3" / "c3_tr1_history.csv"

TR1_TABLES = {
    "SM-tab:Matern_Result1": ("Matern", ("TPR", "TNR")), "SM-tab:Matern_Result2": ("Matern", ("BA", "F2")),
    "SM-tab:Thomas_Result1": ("Thomas", ("TPR", "TNR")), "SM-tab:Thomas_Result2": ("Thomas", ("BA", "F2")),
    "SM-tab:Matern-Thomas_Result1": ("Mixed", ("TPR", "TNR")), "SM-tab:Matern-Thomas_Result2": ("Mixed", ("BA", "F2")),
}
TR1_D = [2, 3, 5, 10, 20]
TR1_METHODS = ["U-MCCD", "SU-MCCD", "UN-MCCD", "SUN-MCCD", "LOF", "DBSCAN", "MST", "ODIN", "iForest"]
COMMITS = [  # (short id, what it is)
    ("946a59b", "2026-11-07 as last submitted (major revision)"),
    ("1908bf1", "2026-11-08 Section 5 new simulation results (S_min by dimension, fixed search)"),
    ("cfe69ef", "2026-11-11 thirteen cells set to their run output; DBSCAN d=3"),
    ("bf29afb", "2026-11-11 SU-MCCD mixed d=20 r=0.1"),
    ("cae3a52", "2026-11-16 final (HEAD)"),
]


def git_show(rev, path):
    p = subprocess.run(["git", "show", "%s:%s" % (rev, path)], cwd=str(TR1M), capture_output=True)
    if p.returncode != 0:
        raise SystemExit("git show %s:%s failed: %s" % (rev, path, p.stderr.decode()[:200]))
    return p.stdout.decode("utf-8")


def parse(text):
    out = {}
    for label, (proc, mets) in TR1_TABLES.items():
        i = text.index("\\label{%s}" % label)
        j = text.rindex("\\begin{table}", 0, i)
        env = text[j:i]
        for ln in env.split("\n"):
            if "&" not in ln:
                continue
            cells = [c.strip() for c in ln.replace("\\\\", "").replace("\\hline", "").split("&")]
            if cells[0] not in TR1_METHODS:
                continue
            vals = [re.sub(r"^\\revised\{(.*)\}$", r"\1", c) for c in cells[1:]]
            assert len(vals) == 2 * len(TR1_D), (label, cells[0], vals)
            for k, v in enumerate(vals):
                out[(proc, cells[0], TR1_D[k // 2], mets[k % 2])] = v
    return out


def main():
    tabs = {}
    for rev, what in COMMITS:
        tabs[rev] = parse(git_show(rev, "SupplementaryMaterial.tex"))
        print("%s  %-80s cells parsed: %d" % (rev, what, len(tabs[rev])))
    diff = list(csv.DictReader(open(PLAN / "build" / "tr1_vs_tr2_diff.csv", encoding="utf-8")))
    final = tabs["cae3a52"]
    rows = []
    for r in diff:
        m = r["row_label"][:-1] if r["row_label"].endswith("MCCDs") else r["row_label"]
        key = (r["setting"], m, int(r["d"]), r["metric"])
        vals = {rev: tabs[rev][key] for rev, _ in COMMITS}
        first = next((rev for rev, _ in COMMITS if vals[rev] == final[key]), "")
        # all commits from `first` onwards hold the final value?
        stable = all(vals[rev] == final[key] for rev, _ in COMMITS[[c for c, _ in COMMITS].index(first):]) if first else False
        rows.append([r["setting"], r["row_label"], r["d"], r["metric"], r["applied"], r["tr2_printed"]] +
                    [vals[rev] for rev, _ in COMMITS] + [first, "yes" if stable else "no",
                                                         "yes" if vals["946a59b"] == r["tr2_printed"] else "no"])
    hdr = ["setting", "row_label", "d", "metric", "applied", "tr2_printed"] + ["tr1@" + rev for rev, _ in COMMITS] + \
          ["first_commit_with_final_value", "stable_after", "tr1@946a59b_equals_tr2_printed"]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(hdr)
        w.writerows(rows)
    print("wrote", OUT, len(rows), "rows")
    # summary: for the 80 unapplied cells, the first commit with the final value, by method
    from collections import Counter
    c = Counter()
    for r in rows:
        if r[4] == "no":
            c[(r[1], r[-3], r[-1])] += 1
    print("unapplied cells by (row, first commit with TR1 final value, TR1@946a59b == TR2 printed):")
    for k, v in sorted(c.items()):
        print("  ", k, v)
    n_eq = sum(1 for r in rows if r[-1] == "yes")
    print("cells (of %d differing) where TR1@946a59b already equals TR2 printed: %d" % (len(rows), n_eq))
    # also: all TR1 cells (not only differing ones) equal to TR2 printed at 946a59b
    base = {}
    for r in csv.DictReader(open(PLAN / "build" / "printed_values.csv", encoding="utf-8")):
        if r["kind"] == "data" and r["setting"] in ("Matern", "Thomas", "Mixed") and r["d"] in ("2", "3", "5", "10", "20"):
            base[(r["setting"], r["row_label"], int(r["d"]), r["metric"])] = r["value"]
    for rev, what in COMMITS:
        n = ne = 0
        for (proc, m, d, met), v in tabs[rev].items():
            lab = m + "s" if m.endswith("MCCD") else m
            b = base.get((proc, lab, d, met))
            if b is None:
                continue
            n += 1
            ne += int(b == v)
        print("TR1@%s equals TR2 printed in %d of %d cells (d <= 20, 9 methods)" % (rev, ne, n))


if __name__ == "__main__":
    main()
