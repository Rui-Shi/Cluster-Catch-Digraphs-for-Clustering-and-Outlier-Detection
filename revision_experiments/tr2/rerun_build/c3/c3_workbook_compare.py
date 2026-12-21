"""c3_workbook_compare.py -- is TR2's printed Neyman-Scott table (fea5655) the 2024 results workbook?

Reads G:\\code_working_folder\\Simulation_Results\\Simulation_Results.xlsx (sheets Matern, Thomas, Mix; cached cell values; stdlib xlsx
reader of PLAN\\wt_rerun\\revision_experiments\\tr2\\31_common.py) and compares every data cell of the six TR2 random-cluster tables
(PLAN\\build\\printed_values.csv) with the workbook: TPR, TNR and F-score as stored, BA as the half-up rounding of the cached
AVERAGE(TPR, TNR). Writes c3_workbook_compare.csv (one row per differing cell) and prints counts, overall and for the 80 unapplied cells.
Usage: python -B -I c3_workbook_compare.py
"""
import csv
import importlib
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
sys.path.insert(0, str(PLAN / "wt_rerun" / "revision_experiments" / "tr2"))
C = importlib.import_module("31_common")
WB = r"G:\code_working_folder\Simulation_Results\Simulation_Results.xlsx"
OUT = PLAN / "work" / "c3" / "c3_workbook_compare.csv"
ROWMAP = {"M-CCDs": "U-MCCDs", "M-FCCDs": "SU-MCCDs", "M-NNCCDs": "UN-MCCDs", "M-FNNCCDs": "SUN-MCCDs", "RKCCD_OOS": "RKCCD-OOS",
          "RKCCD_IOS": "RKCCD-IOS", "NNCCD_OOS": "UNCCD-OOS", "NNCCD_IOS": "UNCCD-IOS", "LOF": "LOF", "DBSCAN": "DBSCAN", "MST": "MST",
          "ODIN": "ODIN", "ISO": "iForest"}
SHEET_NAME = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}


def sheet_index():
    import re
    import zipfile
    with zipfile.ZipFile(WB) as z:
        names = re.findall(r'<sheet [^>]*name="([^"]+)"', z.read("xl/workbook.xml").decode("utf-8"))
    return {p: names.index(n) for p, n in SHEET_NAME.items()}, names


SHEET, ALL_SHEETS = sheet_index()
DS = [2, 3, 5, 10, 20, 50, 100]


def fmt(x):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def wb_cells(proc):
    g = C.read_xlsx(WB, SHEET[proc])
    # header rows 0..2 (excel rows 1-3); data from excel row 4 (index 3); column A = label, B.. = TPR/TNR pairs, R.. (index 17..) = BA/F pairs
    out = {}
    for r in range(3, len(g)):
        lab = g[r][0]
        if lab not in ROWMAP:
            continue
        for k, d in enumerate(DS):
            tpr, tnr = g[r][1 + 2 * k], g[r][2 + 2 * k]
            ba, f2 = g[r][17 + 2 * k], g[r][18 + 2 * k]
            out[(ROWMAP[lab], d, "TPR")] = fmt(tpr)
            out[(ROWMAP[lab], d, "TNR")] = fmt(tnr)
            out[(ROWMAP[lab], d, "BA")] = fmt(ba)
            out[(ROWMAP[lab], d, "F2")] = fmt(f2)
    return out


def main():
    print("workbook sheets:", ALL_SHEETS)
    wb = {p: wb_cells(p) for p in SHEET}
    printed = {}
    for r in csv.DictReader(open(PLAN / "build" / "printed_values.csv", encoding="utf-8")):
        if r["kind"] == "data" and r["setting"] in SHEET and r["d"]:
            printed[(r["setting"], r["row_label"], int(r["d"]), r["metric"])] = r["value"]
    unapplied = set()
    for r in csv.DictReader(open(PLAN / "build" / "tr1_vs_tr2_diff.csv", encoding="utf-8")):
        if r["applied"] == "no":
            unapplied.add((r["setting"], r["row_label"], int(r["d"]), r["metric"]))
    rows = []
    n = ne = 0
    for (proc, lab, d, met), v in sorted(printed.items()):
        w = wb[proc].get((lab, d, met))
        if w is None:
            continue
        n += 1
        if w != v:
            rows.append([proc, lab, d, met, v, w, "yes" if (proc, lab, d, met) in unapplied else "no"])
        else:
            ne += 1
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["setting", "row_label", "d", "metric", "tr2_printed", "workbook", "in_the_80_unapplied"])
        wr.writerows(rows)
    print("TR2 printed cells compared with the workbook: %d; equal: %d; differ: %d" % (n, ne, len(rows)))
    for r in rows:
        print("  differs:", r)
    miss = [k for k in unapplied if printed.get(k) != wb[k[0]].get((k[1], k[2], k[3]))]
    print("of the 80 unapplied cells, TR2 printed != workbook in %d cells" % len(miss))
    print("workbook sheet file modified: see ls; sheet layout: columns B..O TPR/TNR (d = 2..100), R..AE BA/F-score")


if __name__ == "__main__":
    main()
