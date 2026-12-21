"""31f_test_rerun_fixture.py -- synthetic-fixture test of the rerun ingestion of 31d_build_tables.py.

No real rerun data exist yet, and the layout of the UNCCD rerun (30_rerun_driver.R) differs from the one of
tr1/100_rerun_driver.R, so this script builds fake per-replicate CSVs in three layouts under --fixture-dir and checks
that the builder reads them, that the numbers it prints equal numbers computed here independently (exact rational
arithmetic, half-up rounding; the builder uses floats), and that the failure modes stop the run.

Layouts built:  UNCCD Matern d=10  named columns block,rep,smin,TPR,TNR,BA,F2  + .done file (block1=OOS_scores, block2=IOS_scores)
                UNCCD Thomas d=10  unnamed count_scores1 columns X1..X4
                UNCCD Mix    d=10  named columns, no .done
                UN-MCCDs / SUN-MCCDs d=50 (three processes)  block,rep,smin,success_rate,false_positive,F2_score
Checks:  (1) every cell value the builder wrote equals the independent value; a Matern-OOS TPR designed as an exact
             tie (alternating 0.900 / 0.901 -> mean 0.9005) prints 0.901 (half up);
         (2) a cell whose fixture equals the baseline string is not red and not in the changes CSV;
         (3) 31e_verify_output.py passes; a second pass on the output changes nothing;
         (4) a missing file stops the run (exit != 0) unless --allow-missing-rerun, which leaves the cells unchanged;
         (5) a wrong block order in the .done file stops the run;
         (6) a cell supplied by two sources stops the run;
         (7) a file with the wrong number of replicates stops the run.
Usage: python -B -I 31f_test_rerun_fixture.py --build <PLAN\\build folder> --fixture-dir <new empty folder>
"""
import argparse
import csv
import importlib
import json
import random
import shutil
import subprocess
import sys
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")
P = importlib.import_module("31a_parse_tables")

NREP = 20
PROC_DIR = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}
UN = "simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/Complex_Clusters/{p}/10d_clx_cls.csv"
MC = "simulations/outlier_detection/{f}/Simulation/Complex_Clusters/{p}/50d_clx_cls.csv"


def half_up3(fr):
    """Exact rational -> three decimals, half up (no float involved)."""
    q = (fr * 1000)
    n = q.numerator // q.denominator
    if q - n >= Fraction(1, 2):
        n += 1
    return "%d.%03d" % (n // 1000, n % 1000)


def fmean(vals):
    return sum(Fraction(Decimal(repr(v))) for v in vals) / len(vals)


def write(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def run(args, expect_ok=True):
    r = subprocess.run([sys.executable, "-B", "-I", str(HERE / "31d_build_tables.py")] + args, capture_output=True, text=True)
    if expect_ok and r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:])
        raise SystemExit("builder failed unexpectedly")
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", required=True)
    ap.add_argument("--fixture-dir", required=True)
    a = ap.parse_args()
    B, F = Path(a.build), Path(a.fixture_dir)
    if F.exists() and any(F.iterdir()):
        raise SystemExit("fixture dir must be empty/new: " + str(F))
    base_csv = B / "printed_values.csv"
    base = {(r["table_label"], r["row_label"], r["setting"], r["d"], r["metric"]): r["value"]
            for r in C.read_csv_dicts(base_csv) if r["kind"] == "data"}
    TL = {("Matern", "TPR"): "tab:Matern_score1", ("Matern", "TNR"): "tab:Matern_score1", ("Matern", "BA"): "Matern_score2", ("Matern", "F2"): "Matern_score2",
          ("Thomas", "TPR"): "Thomas_score1", ("Thomas", "TNR"): "Thomas_score1", ("Thomas", "BA"): "Thomas_score2", ("Thomas", "F2"): "Thomas_score2",
          ("Mixed", "TPR"): "Matern-Thomas_score1", ("Mixed", "TNR"): "Matern-Thomas_score1", ("Mixed", "BA"): "tab:Matern-Thomas_score2", ("Mixed", "F2"): "tab:Matern-Thomas_score2"}
    rng = random.Random(20261219)
    expected = {}   # (proc, row_label, d, metric) -> string
    HDR_NAMED = ["block", "rep", "smin", "TPR", "TNR", "BA", "F2"]

    def three(x):
        return round(x, 3)

    # ---- UNCCD d=10
    for proc, layout in (("Matern", "named+done"), ("Thomas", "X"), ("Mixed", "named")):
        rows = []
        exp_by_block = {}
        for block, row_label in ((1, "UNCCD-OOS"), (2, "UNCCD-IOS")):
            recs = []
            for rep in range(1, NREP + 1):
                if proc == "Matern" and block == 1:
                    tpr = 0.900 if rep % 2 else 0.901            # exact tie: mean 0.9005
                else:
                    tpr = three(rng.uniform(0.6, 1.0))
                tnr = three(rng.uniform(0.3, 1.0))
                f2 = three(rng.uniform(0.3, 0.9)) if not (proc == "Matern" and block == 2) else 0.995   # IOS Matern: top F2 -> rank 1
                if proc == "Mixed" and block == 2:                # equal to the baseline string: must stay black
                    tpr = float(base[(TL[("Mixed", "TPR")], "UNCCD-IOS", "Mixed", "10", "TPR")])
                ba = (tpr + tnr) / 2
                recs.append((tpr, tnr, ba, f2))
                rows.append([block, rep, "" if layout != "named+done" else 0] + list(recs[-1]))
            exp_by_block[row_label] = recs
            tpr_p = half_up3(fmean([r[0] for r in recs]))
            tnr_p = half_up3(fmean([r[1] for r in recs]))
            ba_p = str(((Decimal(tpr_p) + Decimal(tnr_p)) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
            expected[(proc, row_label, 10, "TPR")] = tpr_p
            expected[(proc, row_label, 10, "TNR")] = tnr_p
            expected[(proc, row_label, 10, "BA")] = ba_p
            expected[(proc, row_label, 10, "F2")] = half_up3(fmean([r[3] for r in recs]))
        hdr = HDR_NAMED if layout != "X" else ["block", "rep", "smin", "X1", "X2", "X3", "X4"]
        p = F / UN.format(p=PROC_DIR[proc])
        write(p, hdr, rows)
        if layout == "named+done":
            p.with_suffix(".done").write_text("driver=x\nblock1=OOS_scores;cutoff=1;smin=NA\nblock2=IOS_scores;cutoff=2;smin=0\n", encoding="utf-8")
    # ---- MCCD d=50
    for proc in ("Matern", "Thomas", "Mixed"):
        for fam in ("UN-MCCDs", "SUN-MCCDs"):
            recs = []
            rows = []
            for rep in range(1, NREP + 1):
                tpr, fp, f2 = three(rng.uniform(0.6, 1.0)), three(rng.uniform(0.0, 0.7)), three(rng.uniform(0.2, 0.9))
                recs.append((tpr, 1 - fp, f2))
                rows.append([1, rep, 0, tpr, fp, f2])
            write(F / MC.format(f=fam, p=PROC_DIR[proc]), ["block", "rep", "smin", "success_rate", "false_positive", "F2_score"], rows)
            expected[(proc, fam, 50, "TPR")] = half_up3(fmean([r[0] for r in recs]))
            expected[(proc, fam, 50, "F2")] = half_up3(fmean([r[2] for r in recs]))
    # TNR = 1 - false_positive in exact decimals (read back from the written files), then BA from the printed TPR, TNR
    for proc in ("Matern", "Thomas", "Mixed"):
        for fam in ("UN-MCCDs", "SUN-MCCDs"):
            with open(F / MC.format(f=fam, p=PROC_DIR[proc]), newline="", encoding="utf-8") as fh:
                rr = list(csv.DictReader(fh))
            tnr = sum(1 - Fraction(Decimal(r["false_positive"])) for r in rr) / len(rr)
            expected[(proc, fam, 50, "TNR")] = half_up3(tnr)
            tp = expected[(proc, fam, 50, "TPR")]
            expected[(proc, fam, 50, "BA")] = str(((Decimal(tp) + Decimal(expected[(proc, fam, 50, "TNR")])) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
    # a cell that equals the baseline: UN-MCCDs Matern d=50 TPR
    bkey = (TL[("Matern", "TPR")], "UN-MCCDs", "Matern", "50", "TPR")
    bval = float(base[bkey])
    pth = F / MC.format(f="UN-MCCDs", p="Matern")
    with open(pth, newline="", encoding="utf-8") as fh:
        rr = list(csv.reader(fh))
    for r in rr[1:]:
        r[3] = repr(bval)
    write(pth, rr[0], rr[1:])
    expected[("Matern", "UN-MCCDs", 50, "TPR")] = base[bkey]
    # BA of that row depends on the TPR: recompute
    with open(pth, newline="", encoding="utf-8") as fh:
        rr = list(csv.DictReader(fh))
    tnr = half_up3(sum(1 - Fraction(Decimal(r["false_positive"])) for r in rr) / len(rr))
    expected[("Matern", "UN-MCCDs", 50, "TNR")] = tnr
    expected[("Matern", "UN-MCCDs", 50, "BA")] = str(((Decimal(base[bkey]) + Decimal(tnr)) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))

    layout = F / "layout.json"
    layout.write_text(json.dumps({"n_reps": NREP, "unccd_d": [10], "mccd_d": [50]}), encoding="utf-8")
    out = B / "test_rerun_fixture_out"
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    common = ["--baseline-csv", str(base_csv), "--main", str(B / "baseline/CCDwScores.tex"), "--supp", str(B / "baseline/CCDwScores_Supplement.tex"),
              "--rerun-root", str(F), "--rerun-layout", str(layout), "--define-red"]
    outs = ["--out-main", str(out / "CCDwScores.tex"), "--out-supp", str(out / "CCDwScores_Supplement.tex"), "--changes", str(out / "changed_cells.csv")]
    r = run(common + outs + ["--report", str(out / "report.txt")])
    print(r.stdout)

    # ---- (1) compare every ingested cell with the independent value
    text = C.read_text_exact(out / "CCDwScores_Supplement.tex")
    recs, _ = T.parse_body(text, "supp", "supp", P.IN_SCOPE["supp"])
    got = {}
    for rec in recs:
        if rec["kind"] == "data":
            got[(rec["table_label"], rec["row_label"], rec["setting"], str(rec["d"]), rec["metric"])] = T.unwrap(rec["printed"])
    nbad = 0
    for (proc, row, d, met), want in sorted(expected.items()):
        g = got[(TL[(proc, met)], row, proc, str(d), met)]
        if g[0] != want:
            nbad += 1
            print("MISMATCH", proc, row, d, met, "builder", g[0], "independent", want)
    print("(1) ingested cells compared with the independent computation: %d, mismatches %d" % (len(expected), nbad))
    assert nbad == 0
    tie = got[(TL[("Matern", "TPR")], "UNCCD-OOS", "Matern", "10", "TPR")]
    print("    designed tie (mean 0.9005) prints", tie[0])
    assert tie[0] == "0.901"
    # (2) baseline-equal cell stays black and unlisted
    g = got[bkey]
    ch = {(c["table_label"], c["row_label"], c["setting"], c["d"], c["metric"]) for c in C.read_csv_dicts(out / "changed_cells.csv")}
    print("(2) fixture cell equal to baseline: printed %r, red %s, in changes csv %s" % (g[0], g[2], bkey in ch))
    assert g[0] == base[bkey] and not g[2] and bkey not in ch
    # (3) verify + idempotency
    v = subprocess.run([sys.executable, "-B", "-I", str(HERE / "31e_verify_output.py"), "--baseline-csv", str(base_csv), "--changes", str(out / "changed_cells.csv"),
                        "--in-main", str(B / "baseline/CCDwScores.tex"), "--in-supp", str(B / "baseline/CCDwScores_Supplement.tex"),
                        "--out-main", str(out / "CCDwScores.tex"), "--out-supp", str(out / "CCDwScores_Supplement.tex")], capture_output=True, text=True)
    print("(3) verify:", v.stdout.strip().splitlines()[-2:], "exit", v.returncode)
    assert v.returncode == 0
    p2 = out / "pass2"
    p2.mkdir()
    r2 = subprocess.run([sys.executable, "-B", "-I", str(HERE / "31d_build_tables.py"), "--baseline-csv", str(base_csv), "--main", str(out / "CCDwScores.tex"), "--supp", str(out / "CCDwScores_Supplement.tex"),
                         "--rerun-root", str(F), "--rerun-layout", str(layout), "--define-red", "--out-main", str(p2 / "CCDwScores.tex"), "--out-supp", str(p2 / "CCDwScores_Supplement.tex"),
                         "--changes", str(p2 / "changed_cells.csv")], capture_output=True, text=True)
    same = all(C.read_text_exact(out / n) == C.read_text_exact(p2 / n) for n in ("CCDwScores.tex", "CCDwScores_Supplement.tex"))
    print("    second pass exit %d, files identical to first pass: %s" % (r2.returncode, same))
    assert r2.returncode == 0 and same
    # (4) missing file
    victim = F / MC.format(f="SUN-MCCDs", p="Thomas")
    keep = victim.read_bytes()
    victim.unlink()
    rm = run(common + outs, expect_ok=False)
    print("(4) missing file: exit %d (expect != 0) ; message: %s" % (rm.returncode, (rm.stderr or rm.stdout).strip().splitlines()[0][:110]))
    assert rm.returncode != 0
    rm2 = run(common + outs + ["--allow-missing-rerun"], expect_ok=False)
    print("    with --allow-missing-rerun: exit %d, %s" % (rm2.returncode, [l for l in rm2.stdout.splitlines() if "missing" in l][:2]))
    assert rm2.returncode == 0
    victim.write_bytes(keep)
    # (5) wrong block order
    d5 = (F / UN.format(p="Matern")).with_suffix(".done")
    good = d5.read_text(encoding="utf-8")
    d5.write_text(good.replace("block1=OOS_scores", "block1=IOS_scores").replace("block2=IOS_scores", "block2=OOS_scores"), encoding="utf-8")
    r5 = run(common + outs, expect_ok=False)
    msg5 = (r5.stderr + r5.stdout)
    print("(5) swapped blocks in .done: exit %d ; message mentions the .done block check: %s" % (r5.returncode, "in the .done file" in msg5))
    assert r5.returncode != 0 and "in the .done file" in msg5
    d5.write_text(good, encoding="utf-8")
    # (6) two sources
    lay2 = F / "layout2.json"
    lay2.write_text(json.dumps({"n_reps": NREP, "unccd_d": [], "mccd_d": [10]}), encoding="utf-8")
    for fam in ("UN-MCCDs", "SUN-MCCDs"):
        for proc in ("Matern", "Thomas", "Mixed"):
            write(F / MC.format(f=fam, p=PROC_DIR[proc]).replace("50d_", "10d_"), ["block", "rep", "smin", "success_rate", "false_positive", "F2_score"],
                  [[1, k, 0, 0.9, 0.1, 0.5] for k in range(1, NREP + 1)])
    c6 = common[:]
    c6[c6.index("--rerun-layout") + 1] = str(lay2)
    r6 = run(c6 + ["--corrections", str(B / "corrections.csv")] + outs, expect_ok=False)
    msg6 = r6.stderr + r6.stdout
    print("(6) rerun and corrections both supply UN-MCCDs/SUN-MCCDs d=10: exit %d ; message says 'two sources': %s" % (r6.returncode, "two sources" in msg6))
    assert r6.returncode != 0 and "two sources" in msg6
    # (7) wrong replicate count
    pth7 = F / MC.format(f="UN-MCCDs", p="Mix")
    keep7 = pth7.read_bytes()
    with open(pth7, newline="", encoding="utf-8") as fh:
        rr7 = list(csv.reader(fh))
    write(pth7, rr7[0], rr7[1:-1])
    r7 = run(common + outs, expect_ok=False)
    msg7 = r7.stderr + r7.stdout
    print("(7) 19 replicates instead of %d: exit %d ; message names the replicate count: %s" % (NREP, r7.returncode, "19 replicates" in msg7))
    assert r7.returncode != 0 and "19 replicates" in msg7
    pth7.write_bytes(keep7)
    print("ALL FIXTURE CHECKS PASSED")


if __name__ == "__main__":
    main()
