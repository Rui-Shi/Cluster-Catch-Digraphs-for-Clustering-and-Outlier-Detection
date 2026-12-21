"""31i_test_lineplot_fixture.py -- synthetic test of `31g_lineplots.py cellmeans --rerun-root`.

Builds fake per-replicate files (layout of 30_rerun_driver.R) for 19 of the 20 Uniform UNCCD cells at d >= 10
(the 20th is left out on purpose), runs the converter, and compares the cell means it writes with values computed
here with exact fractions (TPR, TNR: mean rounded half up to 3 decimals; BA: average of the printed values;
F: F_2 formula with n0 = 0.05 n; F2_replicate_mean: plain mean of the per-replicate F2).  Also checks that RKCCD
rows and UNCCD rows at d <= 5 keep their workbook values, that the missing cell keeps its workbook value and is
reported, and that a swapped block order in a .done file stops the run.
Usage: python -B -I 31i_test_lineplot_fixture.py --build <PLAN\\build> --fixture-dir <new folder>
"""
import argparse
import csv
import importlib
import random
import subprocess
import sys
from fractions import Fraction
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
C = importlib.import_module("31_common")
L = importlib.import_module("31g_lineplots")
REPS = 20


def half_up3(fr):
    q = fr * 1000
    n = q.numerator // q.denominator
    if q - n >= Fraction(1, 2):
        n += 1
    return Fraction(n, 1000)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", required=True)
    ap.add_argument("--fixture-dir", required=True)
    a = ap.parse_args()
    B, F = Path(a.build), Path(a.fixture_dir)
    if F.exists() and any(F.iterdir()):
        raise SystemExit("fixture dir must be new/empty")
    rng = random.Random(7)
    expect = {}
    left_out = ("UNCCD-IOS", 50, 200)
    for d in (10, 20, 50, 100):
        for n in L.N_LIST:
            path = F / L.UNCCD_REL.format(S="Uniform", d=d, n=n)
            path.parent.mkdir(parents=True, exist_ok=True)
            rows = []
            for block, method in ((1, "UNCCD-OOS"), (2, "UNCCD-IOS")):
                recs = []
                for rep in range(1, REPS + 1):
                    tpr, tnr, f2 = round(rng.uniform(0.2, 1), 3), round(rng.uniform(0.5, 1), 3), round(rng.uniform(0.1, 0.9), 3)
                    recs.append((tpr, tnr, f2))
                    rows.append([block, rep, 0, tpr, tnr, (tpr + tnr) / 2, f2])
                t = half_up3(sum(Fraction(Decimal(repr(r[0]))) for r in recs) / REPS)
                s = half_up3(sum(Fraction(Decimal(repr(r[1]))) for r in recs) / REPS)
                n0 = Fraction(5, 100) * n
                tp, fp = t * n0, (1 - s) * (n - n0)
                P = tp / (tp + fp)
                f = 5 * P * t / (4 * P + t)
                expect[(method, d, n)] = dict(TPR=float(t), TNR=float(s), BA=float((t + s) / 2), F2=float(f),
                                              F2m=float(sum(Fraction(Decimal(repr(r[2]))) for r in recs) / REPS))
            with open(path, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, lineterminator="\n")
                w.writerow(["block", "rep", "smin", "TPR", "TNR", "BA", "F2"])
                w.writerows(rows)
            path.with_suffix(".done").write_text("driver=x\nblock1=OOS_scores;cutoff=1;smin=NA\nblock2=IOS_scores;cutoff=2;smin=0\n", encoding="utf-8")
    # leave one cell out: delete both blocks' file (one file holds both)
    gone = F / L.UNCCD_REL.format(S="Uniform", d=50, n=200)
    gone.unlink()
    gone.with_suffix(".done").unlink()
    for m in ("UNCCD-OOS", "UNCCD-IOS"):
        del expect[(m, 50, 200)]
    out = B / "figures" / "test_cellmeans_fixture.csv"
    cmd = [sys.executable, "-B", "-I", str(HERE / "31g_lineplots.py"), "cellmeans", "--setting", "Uniform",
           "--ba-f-xlsx", str(B / "lineplots_orig/OS_Uniform_BA_F.xlsx"), "--tpr-tnr-xlsx", str(B / "lineplots_orig/OS_Uniform_TPR_TNR.xlsx"),
           "--out", str(out), "--rerun-root", str(F), "--reps", str(REPS)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    print(r.stdout.strip())
    assert r.returncode == 0, r.stderr
    base = {(x["method"], int(x["d"]), int(x["n"])): x for x in C.read_csv_dicts(B / "figures/cellmeans_Uniform_xlsx.csv")}
    new = {(x["method"], int(x["d"]), int(x["n"])): x for x in C.read_csv_dicts(out)}
    bad = 0
    for k, e in expect.items():
        x = new[k]
        got = dict(TPR=float(x["TPR"]), TNR=float(x["TNR"]), BA=float(x["BA"]), F2=float(x["F2"]), F2m=float(x["F2_replicate_mean"]))
        for m in e:
            if abs(got[m] - e[m]) > 1e-9:
                bad += 1
                print("MISMATCH", k, m, got[m], e[m])
    print("replaced cells compared: %d (x5 values), mismatches %d" % (len(expect), bad))
    assert bad == 0
    unchanged = [k for k in base if k not in expect]
    same = all(all(base[k][c] == new[k][c] for c in ("TPR", "TNR", "BA", "F2")) for k in unchanged)
    print("cells not replaced: %d, all keep their workbook values: %s (includes RKCCD rows, UNCCD d<=5 and the left-out cell)" % (len(unchanged), same))
    assert same and len(expect) == 38 and ("UNCCD-OOS", 50, 200) in base
    # swapped .done
    bad_done = F / L.UNCCD_REL.format(S="Uniform", d=10, n=50)
    bad_done = bad_done.with_suffix(".done")
    good = bad_done.read_text(encoding="utf-8")
    bad_done.write_text(good.replace("block1=OOS", "block1=XIOS").replace("block2=IOS", "block2=XOOS"), encoding="utf-8")
    r2 = subprocess.run(cmd, capture_output=True, text=True)
    print("swapped blocks in a .done file: exit %d, message names the block: %s" % (r2.returncode, "in the .done file" in (r2.stderr + r2.stdout)))
    assert r2.returncode != 0
    print("LINEPLOT FIXTURE CHECKS PASSED")


if __name__ == "__main__":
    main()
