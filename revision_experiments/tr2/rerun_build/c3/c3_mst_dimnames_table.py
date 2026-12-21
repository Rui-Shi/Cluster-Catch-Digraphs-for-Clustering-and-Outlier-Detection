"""c3_mst_dimnames_table.py -- how many MST Neyman-Scott data sets carry dimnames (which make MST_Outlier.R mis-identify adjacent edges),
and what the MST means become when the dimnames are dropped (same data stream, 1000 replicates, shipped cont and thresholds).

Inputs: logs\\dimnames_count_k1000.log, logs\\dimnames_count_k1000_mix.log (generation only; c3_mst_variants.R with C3_GENONLY=1),
        logs\\mst_<proc>_d<d>_k1000_unnamed_vs_driver.log (C3_FAITHFUL=0), c3_baseline_html_compare.csv (html means of the shipped drivers).
Writes c3_mst_dimnames_effect.csv; prints it. Usage: python -B -I c3_mst_dimnames_table.py
"""
import csv
import re
from pathlib import Path

HERE = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan\work\c3")
PNAME = {"Matern": "Matern", "Thomas": "Thomas", "Mix": "Mixed"}
cnt = {}
for f in ("dimnames_count_k1000.log", "dimnames_count_k1000_mix.log"):
    p = HERE / "logs" / f
    if not p.exists():
        continue
    for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.search(r"(\w+) d=(\d+) : .*dimnames present in (\d+) of (\d+) data sets", ln.replace("\x00", ""))
        if m:
            cnt[(PNAME[m.group(1)], int(m.group(2)))] = (int(m.group(3)), int(m.group(4)))
clean = {}
for p in (HERE / "logs").glob("mst_*_k1000_unnamed_vs_driver.log"):
    txt = p.read_text(encoding="utf-8", errors="replace").replace("\x00", "")
    m = re.search(r"(\w+) d=(\d+) K=1000 cont=([\d.]+) thresh=([\d.]+) : TPR ([\d.]+) \(se [\d.]+\) TNR ([\d.]+) \(se [\d.]+\) BA ([\d.]+) F2 ([\d.]+)", txt)
    if m:
        clean[(PNAME[m.group(1)], int(m.group(2)))] = tuple(float(x) for x in m.groups()[2:])
html = {(r["setting"], int(r["d"])): r for r in csv.DictReader(open(HERE / "c3_baseline_html_compare.csv", encoding="utf-8")) if r["method"] == "MST"}
rows = []
for (s, d) in sorted(cnt, key=lambda k: (["Matern", "Thomas", "Mixed"].index(k[0]), k[1])):
    n, K = cnt[(s, d)]
    h = html[(s, d)]
    c = clean.get((s, d))
    rows.append(dict(setting=s, d=d, data_sets_with_dimnames=n, of=K,
                     html_TPR=float(h["html_TPR"]), html_TNR=float(h["html_TNR"]), html_F2=float(h["html_F2"]),
                     clean_TPR=c[2] if c else "", clean_TNR=c[3] if c else "", clean_F2=c[5] if c else "",
                     clean_minus_html_F2=("%.4f" % (c[5] - float(h["html_F2"]))) if c else "",
                     tr2_printed_F2=h["tr2_F2"], tr1_printed_F2=h["tr1_F2"]))
with open(HERE / "c3_mst_dimnames_effect.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
