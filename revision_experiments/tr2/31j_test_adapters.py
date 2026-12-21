"""31j_test_adapters.py -- tests of 31j_adapters.py and 31j_apply_highdim.py.

Usage (python -B -I; one short Rscript is started at a time, only for dump_scores.R and make_fixture_rds.R):
  python 31j_test_adapters.py --rscript "C:\\Program Files\\R\\R-4.6.1\\bin\\Rscript.exe" [--part old|new|live|all]

Everything is written under PLAN\\build\\adapters\\ (fixtures\\, test_old\\, test_new\\, test_live\\); nothing in ROOT is written, the
live files of ROOT are only copied.

Part old   The OLD result files, copied into the layout of the rerun (fixtures\\old_layout): the adapters must emit, for the 20 UNCCD
           cells of S2, S3 and the 30 UNCCD cells of S12, exactly the printed strings; the builder (31d, S2/S3) and the S12
           applier on copies of the submitted files must then change nothing.  Also shown: 31d stops on S12 values (key clash).
Part new   A synthetic fixture in the new layout (fixtures\\new_layout\\descend_rerun).  Expected values are computed here with
           integer / Fraction arithmetic that does not use the code under test (brute-force pair counting for the AUC, integer half-up for
           the formats).  Checks: values, UNCCD-only, red marks on exactly the changed cells, 31e_verify_output.py passes on both
           steps, a second pass changes nothing, flags (FORMAT_AMBIGUOUS, TIE_SENSITIVE), and the guards (missing cell,
           FLAGGED_TIMEOUT, wrong n_reps_ok, duplicate rows, wrong n_outliers, no search fingerprint, raw/aggregate mismatch,
           stale or missing score dump, --allow-incomplete).
Part live  The same fixture values applied to a COPY of the live ROOT supplement (S4/S5 and text edited by other agents).
"""
import argparse
import csv
import hashlib
import importlib
import random
import shutil
import subprocess
import sys
from decimal import Decimal, ROUND_HALF_EVEN
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
C = importlib.import_module("31_common")

AD = C.BUILD / "adapters"
FIX = AD / "fixtures"
BASE_CSV = C.BUILD / "printed_values.csv"
BASE_MAIN = C.BUILD / "baseline" / "CCDwScores.tex"
BASE_SUPP = C.BUILD / "baseline" / "CCDwScores_Supplement.tex"
CLONE_RES = C.ROOT / "Cluster-Catch-Digraphs-for-Clustering-and-Outlier-Detection" / "revision_experiments" / "results"
TRACKED = C.WORK / "revision_experiments" / "results" / "tr2"
PY = [sys.executable, "-B", "-I"]
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print("[%s] %s%s" % ("PASS" if cond else "FAIL", name, ("  -- " + detail) if (detail and not cond) else ""))
    return cond


def run(args, cwd=None, expect=None):
    r = subprocess.run([str(x) for x in args], capture_output=True, text=True, cwd=cwd or str(C.WORK))
    if expect is not None and r.returncode != expect:
        print("  command returned %d (expected %d):\n%s%s" % (r.returncode, expect, r.stdout[-1500:], r.stderr[-1500:]))
    return r


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_rows(path):
    return list(csv.DictReader(open(path, newline="", encoding="utf-8")))


def same_ignoring_red(a, b):
    drop = "\\newcommand{\\red}[1]{\\textcolor{red}{#1}}"
    return [l for l in Path(a).read_text(encoding="utf-8").split("\n") if l != drop] == [l for l in Path(b).read_text(encoding="utf-8").split("\n") if l != drop]


def baseline_values():
    return {(r["table_label"], r["row_label"], r["setting"], str(r["d"]), str(r["n"]), r["metric"]): r["value"]
            for r in C.read_csv_dicts(BASE_CSV) if r["kind"] == "data"}


def key_of(r):
    return (r["table_label"], r["row_label"], r["setting"], r["d"], r["n"], r["metric"])


def adapters_cmd(rerun, s2s3, s12, dump, rscript, datasets, report=None, extra=()):
    a = PY + [HERE / "31j_adapters.py", "extra", "--baseline-csv", BASE_CSV, "--rerun-dir", rerun, "--out-s2s3", s2s3, "--out-s12", s12,
              "--dump-dir", dump, "--datasets-dir", datasets]
    if rscript:
        a += ["--rscript", rscript]
    if report:
        a += ["--report", report]
    return a + list(extra)


def build_and_verify(tag, outdir, s2s3_csv, s12_csv, supp_in=BASE_SUPP, main_in=BASE_MAIN, skip=(), mark="red"):
    """31d (S2/S3 extras) -> 31j_apply_highdim -> 31e on both steps.  Returns dict of paths and the parsed changes.
    mark selects the colour wrapper (default red); the live part passes blue because the live files carry blue marks."""
    outdir.mkdir(parents=True, exist_ok=True)
    o = {k: outdir / v for k, v in dict(main1="main1.tex", supp1="supp1.tex", ch1="changes1.csv", supp2="supp2.tex", ch2="changes2.csv",
                                       main_b="main_b.tex", supp_b="supp_b.tex", ch_b="changes_b.csv", supp_c="supp_c.tex", ch_c="changes_c.csv").items()}
    r1 = run(PY + [HERE / "31d_build_tables.py", "--baseline-csv", BASE_CSV, "--main", main_in, "--supp", supp_in, "--out-main", o["main1"],
                   "--out-supp", o["supp1"], "--changes", o["ch1"], "--extra-values", s2s3_csv, "--define-red", "--mark-color", mark])
    r2 = run(PY + [HERE / "31j_apply_highdim.py", "--baseline-csv", BASE_CSV, "--supp", o["supp1"], "--out-supp", o["supp2"], "--extra", s12_csv,
                   "--changes", o["ch2"], "--mark-color", mark])
    res = dict(paths=o, r1=r1, r2=r2)
    if r1.returncode or r2.returncode:
        return res
    v1 = run(PY + [HERE / "31e_verify_output.py", "--baseline-csv", BASE_CSV, "--changes", o["ch1"], "--in-main", main_in, "--in-supp", supp_in,
                   "--out-main", o["main1"], "--out-supp", o["supp1"], "--mark-color", mark] + (["--skip-labels"] + list(skip) if skip else []))
    v2 = run(PY + [HERE / "31e_verify_output.py", "--baseline-csv", BASE_CSV, "--changes", o["ch2"], "--in-main", o["main1"], "--in-supp", o["supp1"],
                   "--out-main", o["main1"], "--out-supp", o["supp2"], "--mark-color", mark] + (["--skip-labels"] + list(skip) if skip else []))
    res.update(v1=v1, v2=v2)
    # second pass on the output: nothing may change
    r1b = run(PY + [HERE / "31d_build_tables.py", "--baseline-csv", BASE_CSV, "--main", o["main1"], "--supp", o["supp2"], "--out-main", o["main_b"],
                    "--out-supp", o["supp_b"], "--changes", o["ch_b"], "--extra-values", s2s3_csv, "--mark-color", mark])
    r2b = run(PY + [HERE / "31j_apply_highdim.py", "--baseline-csv", BASE_CSV, "--supp", o["supp_b"], "--out-supp", o["supp_c"], "--extra", s12_csv,
                    "--changes", o["ch_c"], "--mark-color", mark])
    res.update(r1b=r1b, r2b=r2b)
    return res


# ======================================================================================== part old
def part_old(rscript):
    print("\n==== part old: old result files in the layout of the rerun ====")
    old = FIX / "old_layout"
    if old.exists():
        shutil.rmtree(old)
    (old / "wp4").mkdir(parents=True)
    (old / "scores_cache").mkdir()
    for f in ("wp4_runtime2_n.csv", "wp4_runtime2_d.csv"):
        shutil.copy2(TRACKED / f, old / "wp4" / f)
    shutil.copy2(CLONE_RES / "tr2" / "wp4_runtime2_raw.csv", old / "wp4" / "wp4_runtime2_raw.csv")
    for f in ("wp5_highdim_metrics.csv", "wp5_fulldata_raw.csv"):
        shutil.copy2(TRACKED / f, old / f)
    for nm in ("Arrhythmia_UNCCD-OOS", "Arrhythmia_UNCCD-IOS", "Musk_full_UNCCD-OOS", "Musk_full_UNCCD-IOS", "Speech_full_UNCCD-OOS", "Speech_full_UNCCD-IOS"):
        shutil.copy2(CLONE_RES / "scores_cache" / (nm + ".rds"), old / "scores_cache" / (nm + ".rds"))
    out = AD / "test_old"
    out.mkdir(exist_ok=True)
    dump = AD / "dumps_old_layout"
    if dump.exists():
        shutil.rmtree(dump)
    s2s3, s12, rep = out / "extra_S2S3.csv", out / "extra_S12.csv", out / "adapter_report.txt"
    r = run(adapters_cmd(old, s2s3, s12, dump, rscript, CLONE_RES / "datasets_csv", rep, ["--no-require-fingerprint"]), expect=0)
    check("old: adapter exits 0 (no problem, no missing cell)", r.returncode == 0, r.stdout[-800:])
    base = baseline_values()
    rows = read_rows(s2s3) + read_rows(s12)
    check("old: 20 S2/S3 + 30 S12 UNCCD cells emitted", len(read_rows(s2s3)) == 20 and len(read_rows(s12)) == 30, "%d, %d" % (len(read_rows(s2s3)), len(read_rows(s12))))
    bad = [(key_of(x), x["new_value"], base[key_of(x)]) for x in rows if x["new_value"] != base[key_of(x)]]
    check("old: every emitted value equals the printed string", not bad, str(bad[:5]))
    check("old: only UNCCD rows emitted", {x["row_label"] for x in rows} == {"UNCCD-OOS", "UNCCD-IOS"})
    # builder + applier: nothing may change on the submitted files
    res = build_and_verify("old", out / "build", s2s3, s12)
    for k in ("r1", "r2"):
        check("old: %s exit 0" % k, res[k].returncode == 0, res[k].stdout[-500:] + res[k].stderr[-500:])
    ch1, ch2 = read_rows(res["paths"]["ch1"]), read_rows(res["paths"]["ch2"])
    check("old: 31d changes no cell (S2/S3 extras equal the print)", len(ch1) == 0, "%d changes" % len(ch1))
    check("old: S12 applier changes no cell", len(ch2) == 0, "%d changes" % len(ch2))
    check("old: output files identical to the submitted files (apart from the inserted \\red macro line)",
          same_ignoring_red(res["paths"]["supp2"], BASE_SUPP) and same_ignoring_red(res["paths"]["main1"], BASE_MAIN))
    # 31d with the S12 CSV: expected to stop (key clash)
    r = run(PY + [HERE / "31d_build_tables.py", "--baseline-csv", BASE_CSV, "--main", BASE_MAIN, "--supp", BASE_SUPP, "--out-main", out / "x_main.tex",
                  "--out-supp", out / "x_supp.tex", "--changes", out / "x_changes.csv", "--extra-values", s12])
    msg = (r.stdout + r.stderr).strip().splitlines()
    check("old: 31d_build_tables.py cannot take S12 values (key clash, stops)", r.returncode != 0 and any("two sources" in l for l in msg), " | ".join(msg[-2:]))
    print("   31d message: " + (msg[-1] if msg else "(none)")[:300])


# ======================================================================================== part new: fixture
S2_COLS = [("n", "100"), ("n", "250"), ("n", "500"), ("n", "1000"), ("n", "2000")]
S3_COLS = [("d", "5"), ("d", "10"), ("d", "50"), ("d", "100"), ("d", "500")]
# new_value in units of 1e-4 seconds (the aggregated CSV has 4 decimals); the second entry of a pair is the OOS / IOS value
RT_UNITS = {
    ("n", "100"): (5043, 4912), ("n", "250"): (26050, 24417), ("n", "500"): (172500, 610001), ("n", "1000"): (2504000, 5418091),
    ("n", "2000"): (123456784, 94042881),
    ("d", "5"): (11614, 14112), ("d", "10"): (363667, 364926), ("d", "50"): (87000, 999990), ("d", "100"): (365000, 368000), ("d", "500"): (7000, 365000),
}
TIE_CELL = ("n", "250", "UNCCD-OOS")          # raw exact mean 2.60495, aggregate 2.6050 -> prints 2.61 from the aggregate, 2.60 from the raw
TIE_RAW_UNITS_SUM = 260495                    # sum of the ten per-rep values (units of 1e-4) = 10 * 2.60495 / ... see make_raw
STALE_MARKER_CELL = ("d", "500")
DS = {"Arrhythmia": dict(n=452, d=274, n0=66, seed=11), "Musk": dict(n=3062, d=166, n0=97, seed=12), "Speech": dict(n=3686, d=400, n0=61, seed=13)}
# confusion matrices (TP, TN) of the UNCCD rows
CM = {("Arrhythmia", "UNCCD-OOS"): (36, 340), ("Arrhythmia", "UNCCD-IOS"): (12, 366),
      ("Musk", "UNCCD-OOS"): (7, 2965), ("Musk", "UNCCD-IOS"): (7, 2577),
      ("Speech", "UNCCD-OOS"): (12, 3625 - 58), ("Speech", "UNCCD-IOS"): (4, 3625 - 160)}
FP = "fixturefp0001"


def fmt_units(units, k):
    """value = units * 1e-4; print with k decimals, half up, by integer arithmetic only."""
    scale = 10 ** (4 - k)
    nn = (units + scale // 2) // scale
    s = str(nn).rjust(k + 1, "0")
    return s if k == 0 else s[:-k] + "." + s[-k:]


def expected_runtime(units):
    if units < 100:
        return "$<$0.01"
    if units < 100000:
        return fmt_units(units, 2)
    if units < 1000000:
        return fmt_units(units, 1)
    return fmt_units(units, 0)


def half_up_frac(fr, places):
    n = (fr * 10 ** places * 2 + 1) // 2        # floor(x + 1/2)
    n = n.numerator // n.denominator if isinstance(n, Fraction) else n
    s = str(n).rjust(places + 1, "0")
    return s[:-places] + "." + s[-places:]


def gen_labels(ds):
    sp = DS[ds]
    lab = [0] * sp["n0"] + [1] * (sp["n"] - sp["n0"])
    random.Random(sp["seed"]).shuffle(lab)
    return lab


def gen_scores(ds, method, lab):
    """integer scores k (the cached value is k/64); outliers get larger k on average; OOS gets two +Inf outliers (k = None)."""
    rnd = random.Random(DS[ds]["seed"] * 100 + (1 if method.endswith("OOS") else 2))
    ks = []
    for y in lab:
        base = rnd.randint(0, 120) if y == 1 else rnd.randint(40, 200)
        if method.endswith("IOS") and ds == "Musk":
            base = rnd.randint(40, 200) if y == 1 else rnd.randint(0, 120)       # inverted ordering as on Musk
        ks.append(base)
    if method.endswith("OOS"):
        idx = [i for i, y in enumerate(lab) if y == 0][:2]
        for i in idx:
            ks[i] = None
    return ks


def expected_auc(lab, ks):
    big = 10 ** 9
    v = [big if k is None else k for k in ks]
    pos = [s for y, s in zip(lab, v) if y == 0]
    neg = [s for y, s in zip(lab, v) if y == 1]
    u2 = sum(2 if p > q else (1 if p == q else 0) for p in pos for q in neg)
    return Fraction(u2, 2 * len(pos) * len(neg))


def rates(ds, method):
    sp = DS[ds]
    tp, tn = CM[(ds, method)]
    n0, nr = sp["n0"], sp["n"] - sp["n0"]
    tpr, tnr = Fraction(tp, n0), Fraction(tn, nr)
    f2 = Fraction(5 * tp, 5 * tp + 4 * (n0 - tp) + (nr - tn)) if tp else Fraction(0)
    return dict(TPR=tpr, TNR=tnr, BA=(tpr + tnr) / 2, F2=f2)


def csv4(fr):
    """4-decimal text of an exact value, written like R's write.csv (no trailing zeros)."""
    d = (Decimal(fr.numerator) / Decimal(fr.denominator)).quantize(Decimal("0.0001"), rounding=ROUND_HALF_EVEN)
    t = format(d, "f").rstrip("0").rstrip(".") if "." in format(d, "f") else format(d, "f")
    return t or "0"


def write_csv_quoted(path, header, rows, quote_cols=()):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        fh.write(",".join('"%s"' % h for h in header) + "\n")
        for r in rows:
            fh.write(",".join(('"%s"' % v) if (isinstance(v, str) and v not in ("NA",)) else str(v) for v in r) + "\n")


def build_fixture(rr, rscript, with_nofp=True):
    """Write the new-layout fixture into rr (= .../descend_rerun) and return the expected-values dict."""
    if rr.exists():
        shutil.rmtree(rr)
    wp4 = rr / "wp4"
    wp4.mkdir(parents=True)
    exp = {}
    # ---- runtime: aggregated and raw files (UNCCD rows only, as with methods=UNCCD-OOS,UNCCD-IOS)
    agg_n, agg_d, raw = [], [], []
    rnd = random.Random(2026)
    for grid, cv in S2_COLS + S3_COLS:
        n_, d_ = (int(cv), 10) if grid == "n" else (500, int(cv))
        nreps = 3 if (grid, cv) == ("n", "2000") else 10
        for mi, method in enumerate(("UNCCD-OOS", "UNCCD-IOS")):
            units = RT_UNITS[(grid, cv)][mi]
            total = units * nreps                          # sum of the per-rep values in units of 1e-4 (exact mean = units * 1e-4)
            if (grid, cv, method) == TIE_CELL:
                total = TIE_RAW_UNITS_SUM                    # raw mean 2.60495 -> the aggregate is rounded half up to 2.6050
            reps = [max(1, units + rnd.randint(-40, 40)) for _ in range(nreps - 1)]
            reps.append(total - sum(reps))
            nonc = (grid, cv) in (("n", "1000"), ("n", "2000"))
            statuses = []
            for r, v in enumerate(reps, start=1):
                st = "OK_NOCONSTRUCT" if (nonc and r > 1) else "OK"
                statuses.append(st)
                raw.append(["%s" % grid, cv, n_, d_, method, r, 1000 * r + 1, "NA", "%.4f" % (v / 10000), "%.4f" % (2 * v / 10000), st, "2026-12-20 10:00:00"])
            st_set = ";".join(sorted(set(statuses)))
            if (grid, cv) == STALE_MARKER_CELL:
                raw.append([grid, cv, n_, d_, method, 0, "NA", "NA", "NA", "NA", "SKIPPED_NO_TABLE", "2026-07-01 10:00:00"])
                st_set = "OK;SKIPPED_NO_TABLE"
            mean_units = Fraction(sum(reps), nreps)          # in units of 1e-4
            agg_units = int((mean_units + Fraction(1, 2)).numerator // (mean_units + Fraction(1, 2)).denominator)   # round half up to 4 decimals
            exp[(grid, cv, method)] = dict(agg_units=agg_units, nreps=nreps, mean_exact=mean_units)
            row = [grid, cv, n_, d_, method, nreps, "%.4f" % (agg_units / 10000), "0.01", "NA", "NA", "NA", "NA", st_set]
            (agg_n if grid == "n" else agg_d).append(row)
    hdr_agg = ["grid", "cell_value", "n", "d", "method", "n_reps_ok", "mean_t_total", "sd_t_total", "mean_t_construct", "sd_t_construct", "mean_seconds", "sd_seconds", "statuses"]
    hdr_raw = ["grid", "cell_value", "n", "d", "method", "rep", "seed", "t_construct", "t_total", "seconds", "status", "timestamp"]
    for path, rows in ((wp4 / "wp4_runtime2_n.csv", agg_n), (wp4 / "wp4_runtime2_d.csv", agg_d)):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            fh.write(",".join('"%s"' % h for h in hdr_agg) + "\n")
            for r in rows:
                fh.write('"%s",%s,%s,%s,"%s",%s,%s,%s,%s,%s,%s,%s,"%s"\n' % tuple(r))
    with open(wp4 / "wp4_runtime2_raw.csv", "w", newline="", encoding="utf-8") as fh:
        fh.write(",".join('"%s"' % h for h in hdr_raw) + "\n")
        for r in raw:
            fh.write('"%s","%s",%s,%s,"%s",%s,%s,%s,%s,%s,"%s","%s"\n' % tuple(r))
    # ---- wp5 files
    hdr6 = ["dataset", "method", "n", "d", "n_outliers", "t_construct", "t_total", "wall_seconds", "TPR", "TNR", "BA", "F2", "status", "timestamp"]
    hdr7 = ["dataset", "method", "n", "d", "n_outliers", "cores", "wall_seconds", "TPR", "TNR", "BA", "F2", "status", "timestamp"]
    rows6, rows7 = [], []
    for (ds, m), _ in CM.items():
        sp, rt = DS[ds], rates(ds, m)
        vals = [csv4(rt[k]) for k in ("TPR", "TNR", "BA", "F2")]
        if ds == "Arrhythmia":
            rows6.append([ds, m, sp["n"], sp["d"], sp["n0"], 10.5, 10.5, 12.0] + vals + ["OK", "2026-12-20 10:00:00"])
        else:
            rows7.append([ds + "_full", m, sp["n"], sp["d"], sp["n0"], 1, 900.0] + vals + ["OK", "2026-12-20 10:00:00"])
    rows6.append(["Arrhythmia", "LOF", 452, 274, 66, "NA", 0.7, 0.7, 0.6212, 0.785, 0.7031, 0.5284, "OK", "2026-12-20 10:00:00"])   # must be ignored
    for path, h, rows in ((rr / "wp5_highdim_metrics.csv", hdr6, rows6), (rr / "wp5_fulldata_raw.csv", hdr7, rows7)):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            fh.write(",".join('"%s"' % x for x in h) + "\n")
            for r in rows:
                fh.write(",".join(('"%s"' % v) if isinstance(v, str) and v != "NA" else str(v) for v in r) + "\n")
    # ---- datasets and score sources
    dsdir = rr / "datasets_csv"
    src = rr.parent / "_score_src"
    dsdir.mkdir(parents=True)
    src.mkdir(parents=True, exist_ok=True)
    manifest = []
    for ds, sp in DS.items():
        lab = gen_labels(ds)
        with open(dsdir / (ds + ".csv"), "w", newline="", encoding="utf-8") as fh:
            fh.write("V1,label\n")
            for i, y in enumerate(lab):
                fh.write("%d,%d\n" % (i, y))
        for m in ("UNCCD-OOS", "UNCCD-IOS"):
            ks = gen_scores(ds, m, lab)
            nm = ("%s_%s" % (ds, m)) if ds == "Arrhythmia" else ("%s_full_%s" % (ds, m))
            with open(src / (nm + ".csv"), "w", newline="", encoding="utf-8") as fh:
                fh.write("score\n")
                for k in ks:
                    fh.write(("Inf" if k is None else repr(k / 64)) + "\n")
            manifest.append([nm + ".rds", nm + ".csv", ds if ds == "Arrhythmia" else ds + "_full", m, str(sp["d"]), FP])
            exp[("auc", ds, m)] = expected_auc(lab, ks)
    if with_nofp:
        nm = "Speech_full_UNCCD-OOS"
        manifest.append([nm + "__nofp.rds", nm + ".csv", "Speech_full", "UNCCD-OOS", "400", ""])
    with open(src / "manifest.csv", "w", newline="", encoding="utf-8") as fh:
        fh.write("rds,csv,dataset,method,d,fp\n")
        for r in manifest:
            fh.write(",".join(r) + "\n")
    r = run([rscript, AD / "make_fixture_rds.R", src, rr / "scores_cache"], expect=0)
    if r.returncode:
        raise SystemExit("make_fixture_rds.R failed:\n" + r.stdout + r.stderr)
    return exp


def part_new(rscript):
    print("\n==== part new: synthetic fixture in the new layout ====")
    rr = FIX / "new_layout" / "descend_rerun"
    exp = build_fixture(rr, rscript)
    out = AD / "test_new"
    out.mkdir(exist_ok=True)
    dump = AD / "dumps_new_layout"
    if dump.exists():
        shutil.rmtree(dump)
    s2s3, s12, rep = out / "extra_S2S3.csv", out / "extra_S12.csv", out / "adapter_report.txt"
    r = run(adapters_cmd(rr, s2s3, s12, dump, rscript, rr / "datasets_csv", rep), expect=0)
    check("new: adapter exits 0 on the complete fixture", r.returncode == 0, r.stdout[-1200:])
    report = rep.read_text(encoding="utf-8")
    rows23, rows12 = read_rows(s2s3), read_rows(s12)
    check("new: 20 S2/S3 + 30 S12 cells emitted, no other row", len(rows23) == 20 and len(rows12) == 30, "%d %d" % (len(rows23), len(rows12)))
    # S2/S3 values
    got = {(x["table_label"], x["row_label"], x["d"], x["n"]): x["new_value"] for x in rows23}
    bad = []
    for (grid, cv), (uo, ui) in RT_UNITS.items():
        for mi, method in enumerate(("UNCCD-OOS", "UNCCD-IOS")):
            agg_units = exp[(grid, cv, method)]["agg_units"]
            want = expected_runtime(agg_units)
            key = ("tab:runtime_n_full", method, "10", cv) if grid == "n" else ("tab:runtime_d_full", method, cv, "500")
            if got.get(key) != want:
                bad.append((key, got.get(key), want))
    check("new: S2/S3 values equal the independently formatted aggregates (integer half-up)", not bad, str(bad[:4]))
    check("new: tie cell prints from the aggregate (2.6050 -> 2.61)", got[("tab:runtime_n_full", "UNCCD-OOS", "10", "250")] == "2.61")
    check("new: report has the runtime tie line for S2 UNCCD-OOS n=250 (aggregate 2.6050 -> 2.61, raw exact mean -> 2.60)",
          "S2 UNCCD-OOS n=250: TIE_SENSITIVE aggregate 2.6050 prints 2.61, the exact mean of the raw per-rep t_total prints 2.60" in report, report[:1500])
    check("new: report flags FORMAT_AMBIGUOUS for 17.2500, 250.4000, 61.0001, 99.9990",
          all(x in report for x in ("FORMAT_AMBIGUOUS value 17.2500", "FORMAT_AMBIGUOUS value 250.4000", "FORMAT_AMBIGUOUS value 61.0001", "FORMAT_AMBIGUOUS value 99.9990")), report[-1500:])
    check("new: report notes the stale SKIPPED_NO_TABLE marker at d = 500 (flag, not a problem)", "stale SKIPPED_NO_TABLE" in report and "problems (0)" in report)
    # S12 values
    got12 = {(x["setting"], x["row_label"], x["metric"]): x["new_value"] for x in rows12}
    bad = []
    for (ds, m), _ in CM.items():
        rt = rates(ds, m)
        want = {k: half_up_frac(rt[k], 3) for k in rt}
        want["AUC"] = half_up_frac(exp[("auc", ds, m)], 3)
        for met, w in want.items():
            if got12.get((ds, m, met)) != w:
                bad.append(((ds, m, met), got12.get((ds, m, met)), w))
    check("new: S12 values equal the independent values (brute-force AUC, exact rates)", not bad, str(bad[:5]))
    check("new: Arrhythmia UNCCD-OOS TPR = 36/66 prints 0.545 and is flagged TIE_SENSITIVE (4-decimal text 0.5455 would give 0.546)",
          got12[("Arrhythmia", "UNCCD-OOS", "TPR")] == "0.545"
          and "S12 Arrhythmia UNCCD-OOS TPR: TIE_SENSITIVE (exact rounding gives 0.545, half up on the 4-decimal CSV text gives 0.546)" in report, report[:1500])
    check("new: the stray LOF row in the metrics file is not emitted", all(x["row_label"] in ("UNCCD-OOS", "UNCCD-IOS") for x in rows12 + rows23))
    check("new: an OOS score with +Inf values is handled (AUC cell present for Arrhythmia/Musk/Speech OOS)", all(("%s" % ds, "UNCCD-OOS", "AUC") in got12 for ds in DS))
    # build, verify, idempotence
    res = build_and_verify("new", out / "build", s2s3, s12)
    for k in ("r1", "r2", "v1", "v2", "r1b", "r2b"):
        check("new: %s exit 0" % k, res[k].returncode == 0, (res[k].stdout[-600:] + res[k].stderr[-600:]))
    check("new: 31e_verify_output passes (31d step)", "RESULT: OK" in res["v1"].stdout, res["v1"].stdout[-600:])
    check("new: 31e_verify_output passes (S12 step)", "RESULT: OK" in res["v2"].stdout, res["v2"].stdout[-600:])
    ch1, ch2 = read_rows(res["paths"]["ch1"]), read_rows(res["paths"]["ch2"])
    base = baseline_values()
    want_changed23 = [k for k in got if got[k] != base[(k[0], k[1], "Gaussian", k[2], k[3], "runtime_s")]]
    got_changed23 = [(c["table_label"], c["row_label"], c["d"], c["n"]) for c in ch1]
    check("new: 31d marks exactly the S2/S3 cells whose new string differs from the print (%d of 20)" % len(want_changed23), sorted(want_changed23) == sorted(got_changed23),
          "%d vs %d" % (len(want_changed23), len(got_changed23)))
    check("new: unchanged value (d=10 UNCCD 36.4 / 36.5) is not red", ("tab:runtime_d_full", "UNCCD-OOS", "10", "500") not in got_changed23)
    want_changed12 = [k for k in got12 if got12[k] != base[(S12, k[1], k[0], str(DS[k[0]]["d"]), str(DS[k[0]]["n"]), k[2])]]
    check("new: S12 applier marks exactly the S12 cells whose new string differs from the print (%d of 30)" % len(want_changed12), len(ch2) == len(want_changed12), "%d vs %d" % (len(ch2), len(want_changed12)))
    check("new: every changed cell is \\red{...}", all(c["new_printed"].startswith("\\red{") and c["new_printed"].endswith("}") for c in ch1 + ch2))
    t = res["paths"]["supp2"].read_text(encoding="utf-8")
    check("new: no \\red{ nested twice, braces balanced in the output", "\\red{\\red{" not in t and t.count("{") == t.count("}"))
    check("new: second pass of 31d and of the S12 applier changes nothing", len(read_rows(res["paths"]["ch_b"])) == len(ch1) and sha(res["paths"]["supp_b"]) == sha(res["paths"]["supp2"])
          and sha(res["paths"]["supp_c"]) == sha(res["paths"]["supp2"]), "")
    check("new: the only lines that differ from the submitted supplement are UNCCD rows inside the S2, S3, S12 table environments", only_bodies_differ(BASE_SUPP, res["paths"]["supp2"]))
    # the check above must be able to fail: one prose line changed, and one non-UNCCD table row changed
    t_ok = res["paths"]["supp2"].read_text(encoding="utf-8")
    tam1 = out / "tamper_prose.tex"
    tam1.write_text(t_ok.replace("Entries are mean wall-clock seconds", "Entries are median wall-clock seconds", 1), encoding="utf-8")
    tam2 = out / "tamper_row.tex"
    tam2.write_text(t_ok.replace("RKCCD-OOS & 0.18", "RKCCD-OOS & 0.19", 1), encoding="utf-8")
    check("new: only_bodies_differ rejects a changed prose line and a changed non-UNCCD row", not only_bodies_differ(BASE_SUPP, tam1) and not only_bodies_differ(BASE_SUPP, tam2))
    # ---- guards
    guards(rr, exp, rscript, out, dump)
    return exp


def table_spans(lines):
    """0-based (first, last) line of the table environment holding each of the three labels."""
    spans = []
    for i, l in enumerate(lines):
        if any("\\label{%s}" % lab in l for lab in ("tab:runtime_n_full", "tab:runtime_d_full", "tab:highdim")):
            a = i
            while a > 0 and "\\begin{table}" not in lines[a]:
                a -= 1
            z = i
            while z + 1 < len(lines) and "\\end{table}" not in lines[z]:
                z += 1
            spans.append((a, z))
    return spans


def only_bodies_differ(a, b):
    """Every line that differs from the submitted supplement lies inside the S2 / S3 / S12 table environments and is a UNCCD row."""
    la = a.read_text(encoding="utf-8").split("\n")
    lb = [l for l in b.read_text(encoding="utf-8").split("\n") if l != "\\newcommand{\\red}[1]{\\textcolor{red}{#1}}"]
    if len(la) != len(lb):
        return False
    spans = table_spans(la)
    if len(spans) != 3:
        return False
    diff = [i for i, (x, y) in enumerate(zip(la, lb)) if x != y]
    return bool(diff) and all(any(s0 <= i <= s1 for s0, s1 in spans) and "UNCCD-" in la[i] for i in diff)


def variant(src_rr, name, edit):
    """Copy the fixture folder to a sibling `name`, apply edit(root) and return the path."""
    dst = FIX / "new_layout" / name / "descend_rerun"
    if dst.parent.exists():
        shutil.rmtree(dst.parent)
    shutil.copytree(src_rr, dst)
    edit(dst)
    return dst


def sub_in(path, old, new):
    t = path.read_text(encoding="utf-8")
    assert old in t, (path, old)
    path.write_text(t.replace(old, new, 1), encoding="utf-8")


def guards(rr, exp, rscript, out, dump):
    print("---- guards")
    ds = rr / "datasets_csv"

    def go(name, edit, extra=(), rscript_=None, dump_=None, expect_rc=2):
        v = variant(rr, name, edit)
        o2, o12, rp = out / (name + "_S2S3.csv"), out / (name + "_S12.csv"), out / (name + "_report.txt")
        r = run(adapters_cmd(v, o2, o12, dump_ or dump, rscript_, v / "datasets_csv", rp, extra))
        return r, rp.read_text(encoding="utf-8") if rp.exists() else r.stdout + r.stderr, o2, o12

    # missing cell
    def e1(v):
        p = v / "wp4" / "wp4_runtime2_n.csv"
        lines = [l for l in p.read_text(encoding="utf-8").split("\n") if not (l.startswith('"n",1000,') and '"UNCCD-OOS"' in l)]
        p.write_text("\n".join(lines), encoding="utf-8")
    r, rep, o2, o12 = go("g_missing", e1)
    check("guard: a missing runtime row -> exit 2, cell listed, no value emitted", r.returncode == 2 and "S2 UNCCD-OOS n=1000" in rep and len(read_rows(o2)) == 19, rep[-600:])
    # FLAGGED_TIMEOUT
    def e2(v):
        p = v / "wp4" / "wp4_runtime2_d.csv"
        t = p.read_text(encoding="utf-8").split("\n")
        for i, l in enumerate(t):
            if l.startswith('"d",50,500,50,"UNCCD-IOS"'):
                parts = l.split(",")
                parts[5] = "4"
                parts[-1] = '"FLAGGED_TIMEOUT;OK"'
                t[i] = ",".join(parts)
        p.write_text("\n".join(t), encoding="utf-8")
    r, rep, o2, o12 = go("g_timeout", e2)
    check("guard: FLAGGED_TIMEOUT in the statuses -> problem, no value for that cell", r.returncode == 2 and "FLAGGED_TIMEOUT" in rep and len(read_rows(o2)) == 19, rep[-600:])
    # wrong n_reps_ok
    def e3(v):
        sub_in(v / "wp4" / "wp4_runtime2_n.csv", '"n",100,100,10,"UNCCD-OOS",10', '"n",100,100,10,"UNCCD-OOS",9')
    r, rep, o2, o12 = go("g_reps", e3)
    check("guard: n_reps_ok 9 instead of 10 -> problem, no value", r.returncode == 2 and "n_reps_ok 9, expected 10" in rep and len(read_rows(o2)) == 19, rep[-600:])
    r, rep, o2, o12 = go("g_reps_ok", e3, extra=["--allow-fewer-reps", "--allow-incomplete"])
    # the aggregate still says 9 reps while raw has 10 OK rows: the raw cross-check must catch it
    check("guard: --allow-fewer-reps still cross-checks against the raw file", "disagrees with the raw file" in rep, rep[-500:])
    # raw / aggregate mismatch
    def e4(v):
        p = v / "wp4" / "wp4_runtime2_raw.csv"
        t = p.read_text(encoding="utf-8").split("\n")
        for i, l in enumerate(t):
            if l.startswith('"n","500",500,10,"UNCCD-IOS",3,'):
                parts = l.split(",")
                parts[8] = "99.0000"
                t[i] = ",".join(parts)
        p.write_text("\n".join(t), encoding="utf-8")
    r, rep, o2, o12 = go("g_raw", e4)
    check("guard: aggregate disagrees with the raw per-rep file -> problem", r.returncode == 2 and "disagrees with the raw file" in rep and len(read_rows(o2)) == 19, rep[-500:])
    # duplicate OK row in the fulldata file
    def e5(v):
        p = v / "wp5_fulldata_raw.csv"
        t = p.read_text(encoding="utf-8").rstrip("\n").split("\n")
        t.append(t[1])
        p.write_text("\n".join(t) + "\n", encoding="utf-8")
    r, rep, o2, o12 = go("g_dup", e5)
    check("guard: two OK rows for one (dataset, method) -> problem, no Musk OOS cells", r.returncode == 2 and "2 OK rows" in rep and not any(x["setting"] == "Musk" and x["row_label"] == "UNCCD-OOS" for x in read_rows(o12)), rep[-500:])
    # wrong n_outliers
    def e6(v):
        t = (v / "wp5_highdim_metrics.csv").read_text(encoding="utf-8")
        i = t.index('"Arrhythmia","UNCCD-IOS",452,274,66')
        (v / "wp5_highdim_metrics.csv").write_text(t[:i] + t[i:].replace(",66,", ",65,", 1), encoding="utf-8")
    r, rep, o2, o12 = go("g_nout", e6)
    check("guard: n_outliers differing from the printed header -> problem", r.returncode == 2 and "says n=452 d=274 outliers=65" in rep, rep[-500:])
    # a status that is not OK
    def e7(v):
        t = (v / "wp5_fulldata_raw.csv").read_text(encoding="utf-8").split("\n")
        for i, l in enumerate(t):
            if l.startswith('"Speech_full","UNCCD-IOS"'):
                t[i] = l.replace('"OK"', '"ERROR: boom"')
        (v / "wp5_fulldata_raw.csv").write_text("\n".join(t), encoding="utf-8")
    r, rep, o2, o12 = go("g_err", e7)
    check("guard: an ERROR row is not a value (0 OK rows) -> problem", r.returncode == 2 and "Speech UNCCD-IOS: 0 OK rows" in rep, rep[-500:])
    # no search fingerprint
    def e8(v):
        shutil.copy2(v / "scores_cache" / "Speech_full_UNCCD-OOS__nofp.rds", v / "scores_cache" / "Speech_full_UNCCD-OOS.rds")
    r, rep, o2, o12 = go("g_nofp", e8, rscript_=rscript, dump_=AD / "dumps_g_nofp")
    check("guard: a UN-CCD score cache without search fingerprint -> problem", r.returncode == 2 and "no search fingerprint" in rep, rep[-500:])
    r2 = run(adapters_cmd(FIX / "new_layout" / "g_nofp" / "descend_rerun", out / "g_nofp2_S2S3.csv", out / "g_nofp2_S12.csv", AD / "dumps_g_nofp", rscript, ds, out / "g_nofp2_report.txt", ["--no-require-fingerprint"]))
    check("guard: --no-require-fingerprint accepts it", r2.returncode == 0, (out / "g_nofp2_report.txt").read_text(encoding="utf-8")[-400:])
    # stale / missing dump, no Rscript given
    r, rep, o2, o12 = go("g_nodump", lambda v: None, dump_=AD / "dumps_g_empty")
    check("guard: no score dump and no --rscript -> problem naming the R command, S2/S3 still emitted", r.returncode == 2 and "dump_scores.R" in rep and len(read_rows(o2)) == 20 and len(read_rows(o12)) == 0, rep[-700:])
    # allow-incomplete
    r, rep, o2, o12 = go("g_partial", e1, extra=["--allow-incomplete"])
    check("guard: --allow-incomplete exits 0 and still lists the missing cell", r.returncode == 0 and "S2 UNCCD-OOS n=1000" in rep)
    # old caches never silently accepted: a dump whose md5 no longer matches the rds is refused without Rscript
    stale = AD / "dumps_g_stale"
    if stale.exists():
        shutil.rmtree(stale)
    shutil.copytree(dump, stale)
    idx = stale / "dump_index.csv"
    t = idx.read_text(encoding="utf-8")
    import re as _re
    t = _re.sub(r'"[0-9a-f]{32}"', '"00000000000000000000000000000000"', t, count=1)
    idx.write_text(t, encoding="utf-8")
    r, rep, o2, o12 = go("g_stale", lambda v: None, dump_=stale)
    check("guard: a dump index whose md5 does not match the .rds is refused (stale dump)", r.returncode == 2 and "no current dump" in rep, rep[-500:])


# ======================================================================================== part live
def part_live(rscript):
    print("\n==== part live: fixture values applied to a copy of the live ROOT supplement ====")
    exp_dir = AD / "test_new"
    s2s3, s12 = exp_dir / "extra_S2S3.csv", exp_dir / "extra_S12.csv"
    if not s2s3.exists():
        raise SystemExit("run part new first")
    out = AD / "test_live"
    (out / "input").mkdir(parents=True, exist_ok=True)
    for f in ("CCDwScores.tex", "CCDwScores_Supplement.tex"):
        shutil.copy2(C.ROOT / f, out / "input" / f)
    res = build_and_verify("live", out / "build", s2s3, s12, supp_in=out / "input" / "CCDwScores_Supplement.tex", main_in=out / "input" / "CCDwScores.tex",
                           skip=("tab:Outlying_Score_NThreshold", "tab:Outlying_Score_GThreshold"), mark="blue")
    for k in ("r1", "r2"):
        check("live: %s exit 0" % k, res[k].returncode == 0, (res[k].stdout[-600:] + res[k].stderr[-600:]))
    if res["r1"].returncode or res["r2"].returncode:
        return
    check("live: 31e passes (31d step)", "RESULT: OK" in res["v1"].stdout, res["v1"].stdout[-500:])
    check("live: 31e passes (S12 step)", "RESULT: OK" in res["v2"].stdout, res["v2"].stdout[-500:])
    ch = read_rows(res["paths"]["ch1"]) + read_rows(res["paths"]["ch2"])
    # the changes CSVs list every managed cell that differs from the SUBMITTED baseline, including the 4.1 table
    # updates already present in the live files (applied_this_run = "no"); this check is about what THIS run changed
    ch_applied = [c for c in ch if c["applied_this_run"] == "yes"]
    check("live: all %d changed cells are UNCCD cells of S2, S3, S12" % len(ch_applied), all(c["row_label"] in ("UNCCD-OOS", "UNCCD-IOS") and c["table_label"] in ("tab:runtime_n_full", "tab:runtime_d_full", S12) for c in ch_applied))


S12 = "tab:highdim"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--part", default="all", choices=["old", "new", "live", "all"])
    ap.add_argument("--summary", default=str(AD / "test_summary.txt"))
    a = ap.parse_args()
    if a.part in ("old", "all"):
        part_old(a.rscript)
    if a.part in ("new", "all"):
        part_new(a.rscript)
    if a.part in ("live", "all"):
        part_live(a.rscript)
    n_ok = sum(1 for _, ok in RESULTS if ok)
    lines = ["%s %s" % ("PASS" if ok else "FAIL", nm) for nm, ok in RESULTS] + ["", "%d of %d checks pass" % (n_ok, len(RESULTS))]
    Path(a.summary).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n%d of %d checks pass (summary in %s)" % (n_ok, len(RESULTS), a.summary))
    sys.exit(0 if n_ok == len(RESULTS) else 1)


if __name__ == "__main__":
    main()
