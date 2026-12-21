"""c3_mccd_logs.py -- the four MCCD rows (U-, SU-, UN-, SUN-MCCDs) of the Neyman-Scott tables: original SLURM logs of the 2024-25
cluster runs (REF), TR1's per-replicate rerun CSVs (REF\\revision_experiments\\results\\tr1\\sim_replicates), TR2's printed value
and TR1's published value, cell by cell for d = 2, 3, 5, 10, 20.

The logs of one driver family and process are numbered in the order d = 2, 3, 5, 10, 20, 50, 100 (checked below: the log value of
every cell equals TR2's printed value to three decimals, or its truncation, except the cells that are listed as differing).
A log gives TPR, TNR and F2 (means over 1000 replicates); BA is not in a log: BA = average of the printed TPR and TNR, half up.

Writes c3_mccd_logs_compare.csv and prints counts. Read-only. Usage: python -B -I c3_mccd_logs.py
"""
import csv
import re
import subprocess
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
REF = PLAN / "wt_main"
SIM = REF / "simulations" / "outlier_detection"
RES = REF / "revision_experiments" / "results" / "tr1" / "sim_replicates" / "simulations" / "outlier_detection"
TR1M = Path(r"G:\Submissions\TR1\TR1_Neurocomputing_final")
OUT = PLAN / "work" / "c3" / "c3_mccd_logs_compare.csv"
FAM = {"U-MCCDs": ("RU-MCCDs", "U-MCCD"), "SU-MCCDs": ("SU-MCCDs", "SU-MCCD"), "UN-MCCDs": ("UN-MCCDs", "UN-MCCD"), "SUN-MCCDs": ("SUN-MCCDs", "SUN-MCCD")}
PROC = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}
DS = [2, 3, 5, 10, 20, 50, 100]
LINE = re.compile(r"The mean success rate is ([0-9.eE+-]+) , the mean true negative rate is ([0-9.eE+-]+) , and the mean F2-score is ([0-9.eE+-]+)")


def q(x, mode):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=mode))


def tr1_final():
    text = subprocess.run(["git", "show", "cae3a52:SupplementaryMaterial.tex"], cwd=str(TR1M), capture_output=True).stdout.decode("utf-8")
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
            if cells[0] not in [v[1] for v in FAM.values()]:
                continue
            vals = [re.sub(r"^\\revised\{(.*)\}$", r"\1", c) for c in cells[1:]]
            for k, v in enumerate(vals):
                out[(proc, cells[0], [2, 3, 5, 10, 20][k // 2], mets[k % 2])] = v
    return out


def rerun_csv(fam, pdir, d):
    f = RES / fam / "Simulation" / "Complex_Clusters" / pdir / ("%dd_clx_cls.csv" % d)
    if not f.exists():
        return None, None
    rows = [r for r in csv.DictReader(open(f, encoding="utf-8")) if r["block"] == "1"]
    seen, uniq = set(), []
    for r in rows:
        if r["rep"] not in seen:
            seen.add(r["rep"])
            uniq.append(r)
    n = len(uniq)
    tpr = sum(float(r["success_rate"]) for r in uniq) / n
    tnr = sum(1 - float(r["false_positive"]) for r in uniq) / n
    f2 = sum(float(r["F2_score"]) for r in uniq) / n
    return dict(TPR=tpr, TNR=tnr, F2=f2, n=n, smin="|".join(sorted({r["smin"] for r in uniq}))), f


def main():
    printed = {}
    for r in csv.DictReader(open(PLAN / "build" / "printed_values.csv", encoding="utf-8")):
        if r["kind"] == "data" and r["setting"] in PROC and r["d"] and r["row_label"] in FAM:
            printed[(r["setting"], r["row_label"], int(r["d"]), r["metric"])] = r["value"]
    unapplied = set()
    for r in csv.DictReader(open(PLAN / "build" / "tr1_vs_tr2_diff.csv", encoding="utf-8")):
        if r["applied"] == "no":
            unapplied.add((r["setting"], r["row_label"], int(r["d"]), r["metric"]))
    tr1 = tr1_final()
    rows = []
    for lab, (famdir, tr1lab) in FAM.items():
        for proc, pdir in PROC.items():
            d_dir = SIM / famdir / "Simulation" / "Complex_Clusters" / pdir
            logs = sorted(d_dir.glob("slurm-*.out"), key=lambda p: int(re.search(r"slurm-(\d+)", p.name).group(1)))
            vals = []
            for lg in logs:
                m = LINE.findall(lg.read_text(encoding="utf-8", errors="replace"))
                vals.append((lg.name, tuple(float(x) for x in m[0])) if m else (lg.name, None))
            for k, d in enumerate(DS[:5]):
                if k >= len(vals) or vals[k][1] is None:
                    continue
                name, (tpr, tnr, f2) = vals[k]
                logv = {"TPR": tpr, "TNR": tnr, "F2": f2}
                csvm, csvf = rerun_csv(famdir, pdir, d)
                for met in ("TPR", "TNR", "BA", "F2"):
                    key = (proc, lab, d, met)
                    tr2v = printed.get(key, "")
                    if met == "BA":
                        a, b = printed.get((proc, lab, d, "TPR")), printed.get((proc, lab, d, "TNR"))
                        logq = str(((Decimal(q(tpr, ROUND_HALF_UP)) + Decimal(q(tnr, ROUND_HALF_UP))) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
                        trunc_ = ""
                    else:
                        logq, trunc_ = q(logv[met], ROUND_HALF_UP), q(logv[met], ROUND_DOWN)
                    tr1v = tr1.get((proc, tr1lab, d, met), "")
                    csvq = ""
                    if csvm is not None and met != "BA":
                        csvq = q(csvm[met], ROUND_HALF_UP)
                    elif csvm is not None:
                        csvq = str(((Decimal(q(csvm["TPR"], ROUND_HALF_UP)) + Decimal(q(csvm["TNR"], ROUND_HALF_UP))) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
                    rows.append(dict(setting=proc, row_label=lab, d=d, metric=met, in_80="yes" if key in unapplied else "no",
                                     tr2_printed=tr2v, log_file=("%s/Simulation/Complex_Clusters/%s/%s" % (famdir, pdir, name)),
                                     log_value_raw=("%.6f" % logv[met]) if met != "BA" else "", log_halfup=logq,
                                     tr2_vs_log=("equal" if tr2v == logq else ("truncation" if (trunc_ and tr2v == trunc_) else "DIFFERS")),
                                     tr1_published=tr1v, tr1_vs_log=("equal" if tr1v == logq else "differs"),
                                     tr1_rerun_csv=(str(csvf.relative_to(REF)).replace("\\", "/") if csvf else ""),
                                     tr1_rerun_n=(csvm["n"] if csvm else ""), tr1_rerun_smin=(csvm["smin"] if csvm else ""),
                                     tr1_rerun_halfup=csvq, tr1_published_vs_rerun=("" if not csvq else ("equal" if tr1v == csvq else "differs"))))
    cols = list(rows[0].keys())
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT, len(rows))
    from collections import Counter
    c = Counter((r["row_label"], r["tr2_vs_log"]) for r in rows)
    for k, v in sorted(c.items()):
        print("  TR2 printed vs original log (d <= 20):", k, v)
    print("--- the 80 unapplied cells in the MCCD rows (TR2 printed vs log; TR1 published vs log; TR1 rerun csv vs published)")
    for r in rows:
        if r["in_80"] == "yes":
            print("  %-7s %-9s d=%-2s %-3s tr2 %s log %s (%s) | tr1 %s (%s) | rerun[n=%s smin=%s] %s (%s)" % (
                r["setting"], r["row_label"], r["d"], r["metric"], r["tr2_printed"], r["log_halfup"], r["tr2_vs_log"],
                r["tr1_published"], r["tr1_vs_log"], r["tr1_rerun_n"], r["tr1_rerun_smin"], r["tr1_rerun_halfup"], r["tr1_published_vs_rerun"]))
    print("--- cells where TR2 printed differs from the original log and is not one of the 80:")
    for r in rows:
        if r["tr2_vs_log"] == "DIFFERS" and r["in_80"] == "no":
            print("  ", r["setting"], r["row_label"], r["d"], r["metric"], "tr2", r["tr2_printed"], "log", r["log_halfup"], "tr1", r["tr1_published"])


if __name__ == "__main__":
    main()
