"""c3_baseline_html_compare.py -- the five baselines (LOF, DBSCAN, MST, ODIN, iForest) of the Neyman-Scott tables:
driver and html output in REF (origin/main) vs OLD2024 (G:\\code_working_folder), the html mean line, and the
comparison with TR2's printed value (fea5655 baseline) and TR1's published value (final manuscript).

Read-only. Inputs: REF and OLD2024 folders, PLAN\\build\\printed_values.csv, TR1 manuscript git (via git show), the CLONE html if present.
Output: PLAN\\work\\c3\\c3_baseline_html_compare.csv (one row per method, process, d; metric means from the html and the
comparison for TPR, TNR, BA, F2) and a summary on stdout.
Usage: python -B -I c3_baseline_html_compare.py
"""
import csv
import hashlib
import re
import subprocess
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
ROOT = PLAN.parent
REF = PLAN / "wt_main"
OLD = Path(r"G:\code_working_folder")
CLONE = ROOT / "Cluster-Catch-Digraphs-for-Clustering-and-Outlier-Detection"
TR1M = Path(r"G:\Submissions\TR1\TR1_Neurocomputing_final")
OUT = PLAN / "work" / "c3" / "c3_baseline_html_compare.csv"

METH = {  # TR2 row label -> (folder name under Algo_Compare_OutlierDetection, TR1 row label)
    "LOF": ("LOF", "LOF"), "DBSCAN": ("DBSCAN", "DBSCAN"), "MST": ("MST", "MST"),
    "ODIN": ("ODIN", "ODIN"), "iForest": ("Isolation Forest", "iForest"),
}
PROC = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}
DS = [2, 3, 5, 10, 20, 50, 100]
REF_BASE = REF / "simulations" / "outlier_detection" / "Algo_Compare_OutlierDetection"
OLD_BASE = OLD / "Algo_Compare_OutlierDetection"
CLONE_BASE = CLONE / "simulations" / "outlier_detection" / "Algo_Compare_OutlierDetection"
LINE = re.compile(r"the mean TPR is ([0-9.eE+-]+) , the mean TNR ([0-9.eE+-]+) , the mean BA ([0-9.eE+-]+) , the mean F2 ([0-9.eE+-]+)")


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def norm_driver(path):
    """driver text without comment lines, blank lines and path plumbing (source/library/here/save.image)."""
    out = []
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").replace("\r", "").split("\n"):
        ln = re.sub(r"#.*$", "", ln)
        if re.search(r"source\(|library\(|save\.image|Sys\.time", ln):
            continue
        ln = re.sub(r"\s+", " ", ln).strip()
        if ln:
            out.append(ln)
    return out


def html_means(path):
    if not Path(path).exists():
        return None
    t = Path(path).read_text(encoding="utf-8", errors="replace")
    m = LINE.findall(t)
    return [tuple(float(x) for x in g) for g in m]


def halfup(x):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def trunc(x):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_DOWN))


def tr1_final():
    p = subprocess.run(["git", "show", "cae3a52:SupplementaryMaterial.tex"], cwd=str(TR1M), capture_output=True)
    text = p.stdout.decode("utf-8")
    labs = {"SM-tab:Matern_Result1": ("Matern", ("TPR", "TNR")), "SM-tab:Matern_Result2": ("Matern", ("BA", "F2")),
            "SM-tab:Thomas_Result1": ("Thomas", ("TPR", "TNR")), "SM-tab:Thomas_Result2": ("Thomas", ("BA", "F2")),
            "SM-tab:Matern-Thomas_Result1": ("Mixed", ("TPR", "TNR")), "SM-tab:Matern-Thomas_Result2": ("Mixed", ("BA", "F2"))}
    out = {}
    for label, (proc, mets) in labs.items():
        i = text.index("\\label{%s}" % label)
        j = text.rindex("\\begin{table}", 0, i)
        for ln in text[j:i].split("\n"):
            if "&" not in ln:
                continue
            cells = [c.strip() for c in ln.replace("\\\\", "").replace("\\hline", "").split("&")]
            if cells[0] not in [v[1] for v in METH.values()]:
                continue
            vals = [re.sub(r"^\\revised\{(.*)\}$", r"\1", c) for c in cells[1:]]
            for k, v in enumerate(vals):
                out[(proc, cells[0], [2, 3, 5, 10, 20][k // 2], mets[k % 2])] = v
    return out


def main():
    base = {}
    for r in csv.DictReader(open(PLAN / "build" / "printed_values.csv", encoding="utf-8")):
        if r["kind"] == "data" and r["setting"] in PROC and r["row_label"] in METH and r["d"]:
            base[(r["setting"], r["row_label"], int(r["d"]), r["metric"])] = r["value"]
    tr1 = tr1_final()
    rows = []
    summ = {}
    for lab, (folder, tr1lab) in METH.items():
        for proc, pdir in PROC.items():
            for d in DS:
                f_ref_r = REF_BASE / folder / "Simulation" / "Complex_Clusters" / pdir / ("%dd_clx_cls.R" % d)
                f_old_r = OLD_BASE / folder / "Simulation" / "Complex_Clusters" / pdir / ("%dd_clx_cls.R" % d)
                f_ref_h = f_ref_r.with_suffix(".html")
                f_old_h = f_old_r.with_suffix(".html")
                f_clo_h = CLONE_BASE / folder / "Simulation" / "Complex_Clusters" / pdir / ("%dd_clx_cls.html" % d)
                drv_same = (norm_driver(f_ref_r) == norm_driver(f_old_r)) if (f_ref_r.exists() and f_old_r.exists()) else "n/a"
                h_same = (md5(f_ref_h) == md5(f_old_h)) if (f_ref_h.exists() and f_old_h.exists()) else "n/a"
                hr, ho = html_means(f_ref_h), html_means(f_old_h)
                hc = html_means(f_clo_h) if f_clo_h.exists() else None
                m = (hr or ho or [None])[-1] if (hr or ho) else None
                row = dict(method=lab, setting=proc, d=d, driver_same_ref_old2024=drv_same, html_same_ref_old2024=h_same,
                           html_ref_n_means=(len(hr) if hr is not None else "no file"), html_old_n_means=(len(ho) if ho is not None else "no file"),
                           html_clone_equal=(("yes" if hc == hr else "no") if hc is not None else "no file"))
                if m is None:
                    row.update({k: "" for k in ("html_TPR", "html_TNR", "html_BA", "html_F2")})
                else:
                    row.update(html_TPR=m[0], html_TNR=m[1], html_BA=m[2], html_F2=m[3])
                for met, idx in (("TPR", 0), ("TNR", 1), ("BA", 2), ("F2", 3)):
                    tr2v = base.get((proc, lab, d, met), "")
                    row["tr2_" + met] = tr2v
                    row["tr1_" + met] = tr1.get((proc, tr1lab, d, met), "")
                    if m is not None:
                        row["html_halfup_" + met] = halfup(m[idx])
                        if tr2v:
                            row["tr2_vs_html_" + met] = "halfup" if tr2v == halfup(m[idx]) else ("trunc" if tr2v == trunc(m[idx]) else "DIFF")
                        else:
                            row["tr2_vs_html_" + met] = ""
                        if row["tr1_" + met]:
                            row["tr1_vs_html_" + met] = "halfup" if row["tr1_" + met] == halfup(m[idx]) else ("trunc" if row["tr1_" + met] == trunc(m[idx]) else "DIFF")
                        else:
                            row["tr1_vs_html_" + met] = "(not in TR1 table)"
                    else:
                        row["html_halfup_" + met] = ""
                        row["tr2_vs_html_" + met] = "no html"
                        row["tr1_vs_html_" + met] = "no html"
                rows.append(row)
    cols = ["method", "setting", "d", "driver_same_ref_old2024", "html_same_ref_old2024", "html_ref_n_means", "html_old_n_means",
            "html_clone_equal", "html_TPR", "html_TNR", "html_BA", "html_F2"]
    for met in ("TPR", "TNR", "BA", "F2"):
        cols += ["html_halfup_" + met, "tr2_" + met, "tr2_vs_html_" + met, "tr1_" + met, "tr1_vs_html_" + met]
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT, len(rows))
    # summary by method x process: counts of TR2 cells (all d, 4 metrics) equal halfup / trunc / DIFF to html
    from collections import Counter
    for lab in METH:
        for proc in PROC:
            c2, c1 = Counter(), Counter()
            for r in rows:
                if r["method"] != lab or r["setting"] != proc:
                    continue
                for met in ("TPR", "TNR", "BA", "F2"):
                    c2[r["tr2_vs_html_" + met]] += 1
                    if int(r["d"]) <= 20:
                        c1[r["tr1_vs_html_" + met]] += 1
            print("%-8s %-7s TR2 printed vs html: %s | TR1 vs html: %s" % (lab, proc, dict(c2), dict(c1)))
    print("drivers equal REF/OLD2024 (normalised):", Counter(r["driver_same_ref_old2024"] for r in rows))
    print("html md5 equal REF/OLD2024:", Counter(r["html_same_ref_old2024"] for r in rows))


if __name__ == "__main__":
    main()
