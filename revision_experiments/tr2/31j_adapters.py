"""31j_adapters.py -- adapters for the UNCCD rows of Tables S2, S3 (runtime) and S12 (high-dimensional datasets).

Run with `python -B -I` (no third-party packages).  Two sub-commands:

  repro   Reproduce EVERY printed cell of S2, S3 and S12 from the OLD result files (tracked results/tr2/ and the stale clone)
          and write one row per cell: table, row, setting, d, n, metric, printed, reproduced, equal, source/rule.
          python -B -I 31j_adapters.py repro --baseline-csv <printed_values.csv> --out <repro_check.csv>
                 [--dump-dir <dir with dump_scores.R output of the old caches>] [--rscript <Rscript.exe>]

  extra   Turn the NEW result files of the rerun (scripts 04, 06, 07b) into --extra-values CSVs for the UNCCD rows only.
          python -B -I 31j_adapters.py extra --baseline-csv <printed_values.csv> --rerun-dir <descend_rerun folder>
                 --out-s2s3 <csv> --out-s12 <csv> [--dump-dir <dir>] [--rscript <Rscript.exe>] [--allow-incomplete] ...

What is derived from what (all verified against the old files by `repro`, see PLAN\\build\\adapters\\repro_check.csv)
  S2 / S3, R methods : column mean_t_total of wp4_runtime2_n.csv (S2, grid n, d = 10, cell value = n) and wp4_runtime2_d.csv
                       (S3, grid d, n = 500, cell value = d).  n_reps_ok = 0 (SKIPPED_NO_TABLE) is printed "n/a".
  S2 / S3, PyOD rows : mean of fit_seconds over reps >= 2 of wp4_runtime2_pyod_raw.csv (rep 1 is dropped as warm-up; the
                       aggregated wp4_runtime2_pyod.csv, which averages all reps, does NOT reproduce the print).
  number format      : value < 0.01 -> "$<$0.01"; < 10 -> 2 decimals; < 100 -> 1 decimal; else 0 decimals; round half up on the
                       decimal text of the CSV, never on a float.  One printed cell contradicts a threshold of 10 (RKCCD-OOS d = 5,
                       10.0301 printed "10.03"); the old cells fix the 2-decimal/1-decimal switch only to (10.03, 35.69] and the
                       1-decimal/0-decimal switch to (53.78, 541.81].  A new value that falls where the old cells do not decide
                       is flagged FORMAT_AMBIGUOUS in the report (the value is still emitted with the stated rule).
  S12 TPR TNR BA F2  : wp5_highdim_metrics.csv (Arrhythmia, all baselines, Musk and Speech baselines) and wp5_fulldata_raw.csv
                       (rows Musk_full / Speech_full for UNCCD), half-up to 3 decimals of the 4-decimal CSV text.
  S12 AUC            : rank AUC of the cached score vector (scores_cache/<Dataset>_<method>.rds, UNCCD of Musk and Speech:
                       <Dataset>_full_<method>.rds), outliers = label 0, mid-ranks for ties, half-up to 3 decimals; "n/a" for
                       DBSCAN, MST, ODIN (binary decisions).  The .rds files are read by dump_scores.R (R), not by Python.
  S12 header cell    : "<name> / $n \\times d$ / <outliers> (<pct>\\%)", pct = 100 * outliers / n to one decimal, half up.
"""
import argparse
import bisect
import csv
import hashlib
import importlib
import re
import subprocess
import sys
from collections import defaultdict
from decimal import ROUND_HALF_UP, Decimal, InvalidOperation, getcontext
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")

getcontext().prec = 60

S2, S3, S12 = "tab:runtime_n_full", "tab:runtime_d_full", "tab:highdim"
CLONE = C.ROOT / "Cluster-Catch-Digraphs-for-Clustering-and-Outlier-Detection"
CLONE_RES = CLONE / "revision_experiments" / "results"
TRACKED_RES = C.WORK / "revision_experiments" / "results" / "tr2"
ADAPTERS = C.BUILD / "adapters"
HERE = Path(__file__).resolve().parent
DUMP_R = ADAPTERS / "dump_scores.R"

UNCCD_ROWS = ["UNCCD-OOS", "UNCCD-IOS"]
PYOD_ROWS = {"ECOD (fit only)": "ECOD", "LUNAR (fit only)": "LUNAR", "AutoEncoder (fit only)": "AutoEncoder"}
AUC_ROWS = {"LOF", "iForest", "UNCCD-OOS", "UNCCD-IOS"}          # graded scores; DBSCAN, MST, ODIN return decisions
S12_METRICS = ["AUC", "TPR", "TNR", "BA", "F2"]
OK_STATUS = {"OK", "OK_NOCONSTRUCT"}
EXTRA_COLS = ["table_label", "row_label", "setting", "d", "n", "metric", "new_value", "source"]
LT001 = "$<$0.01"


# ------------------------------------------------------------------------------------ number formatting
def dec(s):
    """Decimal of CSV text (also 8e-04); None for NA / empty."""
    s = (s or "").strip()
    if s in ("", "NA", "NaN"):
        return None
    try:
        return Decimal(s)
    except InvalidOperation:
        raise ValueError("not a number: %r" % s)


def half_up(x, places):
    """x is a Decimal or Fraction; round half up to `places` decimals; returns the plain string."""
    if isinstance(x, Fraction):
        x = Decimal(x.numerator) / Decimal(x.denominator)
    return str(x.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))


def fmt_runtime(v, t1=Decimal(10), t2=Decimal(100)):
    """Printed string of a runtime (seconds) given as Decimal."""
    if v < Decimal("0.01"):
        return LT001
    return half_up(v, 2 if v < t1 else (1 if v < t2 else 0))


def printed_decimals(s):
    return len(s.split(".")[1]) if "." in s else 0


def old_format_intervals(pairs):
    """pairs: [(Decimal value, printed string)] of the OLD R-method runtime cells (numeric prints only).
    Returns dict(max2, min1, max1, min0): the largest value printed with 2 decimals, the smallest printed with 1, etc.
    (the threshold between 2 and 1 decimals lies in (max2, min1], between 1 and 0 decimals in (max1, min0])."""
    by = defaultdict(list)
    for v, p in pairs:
        if p == LT001 or p == "n/a":
            continue
        by[printed_decimals(p)].append(v)
    return dict(max2=max(by[2]), min1=min(by[1]), max1=max(by[1]), min0=min(by[0]))


def format_ambiguous(v, iv, t1=Decimal(10), t2=Decimal(100)):
    """True if the old cells allow more than one printed format for the value v (see module docstring)."""
    if v < Decimal("0.01"):
        return False
    eps = Decimal("0.0001")
    opts = {fmt_runtime(v, t1, t2),
            fmt_runtime(v, iv["max2"] + eps, t2), fmt_runtime(v, iv["min1"], t2),
            fmt_runtime(v, t1, iv["max1"] + eps), fmt_runtime(v, t1, iv["min0"])}
    return len(opts) > 1


# ------------------------------------------------------------------------------------ AUC
def rank_auc_exact(labels, scores):
    """P(score_outlier > score_regular) + 0.5 P(tie) as an exact Fraction; outliers are label 0 (the rank_auc of
    19_musk_geometry_audit.R: mid-ranks, positives = score[Y == 0])."""
    pos = [s for y, s in zip(labels, scores) if y == 0]
    neg = sorted(s for y, s in zip(labels, scores) if y == 1)
    if not pos or not neg or len(pos) + len(neg) != len(scores):
        raise ValueError("labels must be 0/1 with both groups present")
    u2 = 0
    for s in pos:
        lo, hi = bisect.bisect_left(neg, s), bisect.bisect_right(neg, s)
        u2 += 2 * lo + (hi - lo)
    return Fraction(u2, 2 * len(pos) * len(neg))


def read_scores_csv(path):
    out = []
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        if hdr != ["score"]:
            raise ValueError("%s: header %r, expected ['score']" % (path, hdr))
        for row in rd:
            if row[0] in ("NA", "NaN", ""):
                raise ValueError("%s: NA score" % path)
            out.append(float(row[0]))        # %.17g text, Inf / -Inf allowed
    return out


def read_labels(path):
    """Last column of a dataset CSV (named `label`; 1 = regular, 0 = outlier) as a list of ints."""
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        if hdr[-1] != "label":
            raise ValueError("%s: last column is %r, not 'label'" % (path, hdr[-1]))
        lab = [int(float(r[-1])) for r in rd]
    if set(lab) - {0, 1}:
        raise ValueError("%s: labels other than 0/1" % path)
    return lab


def confusion_exact(row):
    """Exact TPR, TNR, BA, F2 (Fractions) rebuilt from the 4-decimal values of an evaluate() row and n, n_outliers.
    TP = TPR * n0 and TN = TNR * (n - n0) are integers, uniquely determined by the 4-decimal text because n < 10^4.
    BA = (TPR + TNR) / 2; F2 = 5 TP / (5 TP + 4 FN + FP), 0 when TP = 0 (count_scores2 of R/general_functions/count.R).
    Returns (dict, consistent): consistent is False unless all four CSV values are the 4-decimal roundings of the rebuilt ones."""
    n, n0 = int(row["n"]), int(row["n_outliers"])
    nr = n - n0
    tp = int((dec(row["TPR"]) * n0).to_integral_value(ROUND_HALF_UP))
    tn = int((dec(row["TNR"]) * nr).to_integral_value(ROUND_HALF_UP))
    tpr, tnr = Fraction(tp, n0), Fraction(tn, nr)
    f2 = Fraction(5 * tp, 5 * tp + 4 * (n0 - tp) + (nr - tn)) if tp > 0 else Fraction(0)
    ex = {"TPR": tpr, "TNR": tnr, "BA": (tpr + tnr) / 2, "F2": f2}
    ok = all(abs(ex[k] - Fraction(dec(row[k]))) <= Fraction(5, 10 ** 5) for k in ex)
    return ex, ok


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class ScoreDumps:
    """Score vectors of .rds caches via dump_scores.R.  `cache_dir` holds the .rds files, `dump_dir` the CSV dumps."""

    def __init__(self, cache_dir, dump_dir, rscript=None):
        self.cache_dir, self.dump_dir, self.rscript = Path(cache_dir), Path(dump_dir), rscript
        self.index = {}
        self._load_index()

    def _load_index(self):
        p = self.dump_dir / "dump_index.csv"
        self.index = {r["file"]: r for r in C.read_csv_dicts(p)} if p.exists() else {}

    def ensure(self, names):
        """Make sure a current dump exists for every cache name (without .rds); run R once if allowed."""
        missing = []
        for nm in names:
            rds = self.cache_dir / (nm + ".rds")
            if not rds.exists():
                raise FileNotFoundError("score cache not found: %s" % rds)
            row = self.index.get(nm + ".rds")
            if row is None or row["rds_md5"] != md5_file(rds) or not (self.dump_dir / (nm + ".scores.csv")).exists():
                missing.append(rds)
        if missing:
            if not self.rscript:
                raise FileNotFoundError(
                    "no current dump for %d score cache(s) in %s (e.g. %s): run  Rscript \"%s\" \"%s\" %s  or pass --rscript"
                    % (len(missing), self.dump_dir, missing[0].name, DUMP_R, self.dump_dir, " ".join('"%s"' % m for m in missing)))
            cmd = [str(self.rscript), str(DUMP_R), str(self.dump_dir)] + [str(m) for m in missing]
            env = dict(__import__("os").environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
            r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(C.WORK))
            if r.returncode != 0:
                raise RuntimeError("dump_scores.R failed:\n" + r.stdout + r.stderr)
            self._load_index()
            for rds in missing:
                row = self.index.get(rds.name)
                if row is None or row["rds_md5"] != md5_file(rds):
                    raise RuntimeError("dump index does not cover %s after the R run" % rds.name)

    def scores(self, nm):
        return read_scores_csv(self.dump_dir / (nm + ".scores.csv"))

    def meta(self, nm):
        return self.index[nm + ".rds"]


# ------------------------------------------------------------------------------------ baseline (printed) cells
def load_baseline(path):
    """Printed cells of S2, S3, S12 from printed_values.csv.  Returns (cells, headers); cells: list of dicts."""
    cells, headers = [], {}
    for r in C.read_csv_dicts(path):
        if r["table_label"] not in (S2, S3, S12):
            continue
        if r["kind"] == "data":
            cells.append(r)
        elif r["kind"] == "dataset":
            headers[r["setting"]] = r
    return cells, headers


def parse_header_cell(printed):
    """-> (name, n, d, n_outliers, pct string) from the multirow cell of S12."""
    m = re.search(r"\\begin\{tabular\}\[c\]\{@\{\}l@\{\}\}([^\\]*)\\\\\s*\$(\d+)\s*\\times\s*(\d+)\$\\\\\s*(\d+) \(([\d.]+)\\%\)\\end\{tabular\}", printed)
    if not m:
        raise ValueError("cannot parse the dataset cell: %r" % printed)
    return m.group(1).strip(), int(m.group(2)), int(m.group(3)), int(m.group(4)), m.group(5)


def header_cell_text(name, n, d, n_out):
    pct = half_up(Decimal(100 * n_out) / Decimal(n), 1)
    return "\\multirow{7}{*}{\\begin{tabular}[c]{@{}l@{}}%s\\\\ $%d \\times %d$\\\\ %d (%s\\%%)\\end{tabular}}" % (name, n, d, n_out, pct)


def cell_label(c):
    return "%s | %s | %s" % (c["table_id"], c["row_label"], {S2: "n=%s" % c["n"], S3: "d=%s" % c["d"]}.get(c["table_label"], "%s %s" % (c["setting"], c["metric"])))


# ------------------------------------------------------------------------------------ runtime sources (S2, S3)
def read_wp4_agg(path):
    """{(grid, cell_value, method): row} of wp4_runtime2_{n,d}.csv (the two grids may be in separate files)."""
    out = {}
    for r in C.read_csv_dicts(path):
        key = (r["grid"], r["cell_value"], r["method"])
        if key in out:
            raise ValueError("%s: duplicate row %s" % (path, key))
        out[key] = r
    return out


def read_wp4_raw(path):
    out = defaultdict(list)
    for r in C.read_csv_dicts(path):
        out[(r["grid"], r["cell_value"], r["method"])].append(r)
    return out


def runtime_from_agg(row):
    """printed-string input of one aggregated row: Decimal, or None for 'n/a' (no OK repetition)."""
    if int(row["n_reps_ok"]) == 0:
        return None
    return dec(row["mean_t_total"])


def raw_mean_total(rows):
    """Mean of t_total over OK / OK_NOCONSTRUCT repetitions, from the raw rows (exact, as Fraction); None if there is none."""
    vals = [Fraction(dec(r["t_total"])) for r in rows if r["status"] in OK_STATUS and dec(r["t_total"]) is not None]
    return sum(vals) / len(vals) if vals else None


def pyod_mean_from_rep2(rows):
    vals = [Fraction(dec(r["fit_seconds"])) for r in sorted(rows, key=lambda r: int(r["rep"])) if r["status"] == "OK" and int(r["rep"]) >= 2]
    return sum(vals) / len(vals) if vals else None


# ------------------------------------------------------------------------------------ S12 sources
class HighDim:
    """TPR/TNR/BA/F2 and AUC sources for S12.  `metrics_csv`: 06's file, `fulldata_csv`: 07b's file."""

    def __init__(self, metrics_csv, fulldata_csv, dumps, datasets_dir):
        self.metrics = C.read_csv_dicts(metrics_csv) if metrics_csv and Path(metrics_csv).exists() else []
        self.full = C.read_csv_dicts(fulldata_csv) if fulldata_csv and Path(fulldata_csv).exists() else []
        self.metrics_csv, self.fulldata_csv = str(metrics_csv), str(fulldata_csv)
        self.dumps, self.datasets_dir = dumps, Path(datasets_dir)
        self._labels = {}

    def rates_row(self, dataset, method):
        """The one OK row with the rates of (dataset, method): (row, file).  UNCCD on Musk and Speech: wp5_fulldata_raw.csv."""
        if method in UNCCD_ROWS and dataset != "Arrhythmia":
            rows = [r for r in self.full if r["dataset"] == dataset + "_full" and r["method"] == method and r["status"] == "OK"]
            src = self.fulldata_csv
        else:
            rows = [r for r in self.metrics if r["dataset"] == dataset and r["method"] == method and r["status"] == "OK"]
            src = self.metrics_csv
        if len(rows) != 1:
            raise LookupError("%s %s: %d OK rows in %s (need exactly one)" % (dataset, method, len(rows), src))
        return rows[0], src

    def cache_name(self, dataset, method):
        return "%s_full_%s" % (dataset, method) if (method in UNCCD_ROWS and dataset != "Arrhythmia") else "%s_%s" % (dataset, method)

    def labels(self, dataset):
        if dataset not in self._labels:
            self._labels[dataset] = read_labels(self.datasets_dir / (dataset + ".csv"))
        return self._labels[dataset]

    def auc(self, dataset, method):
        nm = self.cache_name(dataset, method)
        sc = self.dumps.scores(nm)
        lab = self.labels(dataset)
        if len(sc) != len(lab):
            raise ValueError("%s: %d scores but %d labels in %s.csv" % (nm, len(sc), len(lab), dataset))
        return rank_auc_exact(lab, sc), nm

    def value(self, dataset, method, metric):
        """(printed string, alternative printed string or None, source text, note).
        Rates: the primary string is the exact rounding of the value rebuilt from the confusion matrix (TP, TN are integers
        that the 4-decimal CSV values determine uniquely), the alternative is half-up on the 4-decimal CSV text; they differ
        only when the CSV text ends in 5 and the exact value lies on the other side (note = "TIE_SENSITIVE")."""
        if metric == "AUC":
            if method not in AUC_ROWS:
                return "n/a", None, "binary decision: no AUC", ""
            a, nm = self.auc(dataset, method)
            return half_up(a, 3), None, "rank AUC of scores_cache/%s.rds (via dump_scores.R), labels %s.csv" % (nm, dataset), ""
        row, src = self.rates_row(dataset, method)
        ex, consistent = confusion_exact(row)
        text = half_up(dec(row[metric]), 3)
        src_txt = "%s row %s/%s column %s = %s" % (Path(src).name, row["dataset"], method, metric, row[metric])
        if not consistent:
            return text, None, src_txt + " (values do not reconstruct from a confusion matrix: CSV text rounded)", "NOT_RECONSTRUCTIBLE"
        prim = half_up(ex[metric], 3)
        return prim, text, src_txt + ", exact value from TP/TN", "TIE_SENSITIVE" if prim != text else ""


# ------------------------------------------------------------------------------------ repro
REPRO_COLS = ["table_id", "table_label", "row_label", "setting", "d", "n", "metric", "cell", "printed", "reproduced", "equal",
              "alt_reproduced", "alt_equal", "source_or_rule"]


def run_repro(a):
    cells, headers = load_baseline(a.baseline_csv)
    agg = {}
    agg.update(read_wp4_agg(TRACKED_RES / "wp4_runtime2_n.csv"))
    agg.update(read_wp4_agg(TRACKED_RES / "wp4_runtime2_d.csv"))
    raw = read_wp4_raw(CLONE_RES / "tr2" / "wp4_runtime2_raw.csv")
    pyraw = read_wp4_raw(CLONE_RES / "tr2" / "wp4_runtime2_pyod_raw.csv")
    out = []

    def add(c, reproduced, source, alt=None):
        printed = c["value"]
        out.append([c["table_id"], c["table_label"], c["row_label"], c["setting"], c["d"], c["n"], c["metric"], cell_label(c),
                    printed, reproduced, "True" if printed == reproduced else "False",
                    "" if alt is None else alt, "" if alt is None else ("True" if printed == alt else "False"), source])

    def tofrac_dec(fr):
        return Decimal(fr.numerator) / Decimal(fr.denominator)

    # runtime tables: first pass collects (value, printed) of the R-method cells for the format intervals
    rt = [c for c in cells if c["table_label"] in (S2, S3)]
    pairs = []
    for c in rt:
        grid, cv = ("n", c["n"]) if c["table_label"] == S2 else ("d", c["d"])
        if c["row_label"] not in PYOD_ROWS:
            v = runtime_from_agg(agg[(grid, cv, c["row_label"])])
            if v is not None:
                pairs.append((v, c["value"]))
    iv = old_format_intervals(pairs)
    for c in rt:
        grid, cv = ("n", c["n"]) if c["table_label"] == S2 else ("d", c["d"])
        if c["row_label"] in PYOD_ROWS:
            rows = pyraw[(grid, cv, PYOD_ROWS[c["row_label"]])]
            m = pyod_mean_from_rep2(rows)
            allm = [Fraction(dec(r["fit_seconds"])) for r in rows if r["status"] == "OK"]
            alt = fmt_runtime(tofrac_dec(sum(allm) / len(allm))) if allm else "n/a"
            add(c, fmt_runtime(tofrac_dec(m)) if m is not None else "n/a",
                "wp4_runtime2_pyod_raw.csv (clone): mean fit_seconds over reps >= 2 (rep 1 dropped as warm-up); rule: value < 0.01 -> $<$0.01, < 10 -> 2 dp, < 100 -> 1 dp, else 0 dp; "
                "alt = mean over ALL reps (what wp4_runtime2_pyod.csv holds): does not reproduce the print", alt)
        else:
            row = agg[(grid, cv, c["row_label"])]
            v = runtime_from_agg(row)
            src = "wp4_runtime2_%s.csv (tracked) mean_t_total=%s n_reps_ok=%s statuses=%s" % (grid, row["mean_t_total"], row["n_reps_ok"], row["statuses"])
            if v is None:
                add(c, "n/a", src)
            else:
                rm = raw_mean_total(raw.get((grid, cv, c["row_label"]), []))
                alt = fmt_runtime(tofrac_dec(rm)) if rm is not None else None
                add(c, fmt_runtime(v), src + "; rule: value < 0.01 -> $<$0.01, < 10 -> 2 dp, < 100 -> 1 dp, else 0 dp, half up on the CSV text; alt = same rule on the exact mean of the raw per-rep t_total (clone)", alt)
    # cross-check of the aggregated file against the raw file (R methods)
    raw_mismatch = []
    for (grid, cv, m), row in sorted(agg.items()):
        rows = raw.get((grid, cv, m), [])
        mean = raw_mean_total(rows)
        if mean is None:
            if int(row["n_reps_ok"]) != 0:
                raw_mismatch.append((grid, cv, m, "no OK raw rows but n_reps_ok=%s" % row["n_reps_ok"]))
            continue
        aggv = dec(row["mean_t_total"])
        if abs(Fraction(aggv) - mean) > Fraction(5, 10 ** 5):    # the aggregate is rounded to 4 decimals
            raw_mismatch.append((grid, cv, m, "aggregate %s vs raw mean %s" % (aggv, float(mean))))
    # S12
    dumps = ScoreDumps(CLONE_RES / "scores_cache", a.dump_dir, a.rscript)
    ds_names = sorted({c["setting"] for c in cells if c["table_label"] == S12})
    need = sorted({HighDim(None, None, None, ".").cache_name(c["setting"], c["row_label"]) for c in cells
                   if c["table_label"] == S12 and c["metric"] == "AUC" and c["row_label"] in AUC_ROWS})
    dumps.ensure(need)
    hd = HighDim(TRACKED_RES / "wp5_highdim_metrics.csv", TRACKED_RES / "wp5_fulldata_raw.csv", dumps, CLONE_RES / "datasets_csv")
    for c in cells:
        if c["table_label"] != S12:
            continue
        val, alt, src, note = hd.value(c["setting"], c["row_label"], c["metric"])
        add(c, val, src + "; half up to 3 decimals" + ("; alt = half up on the 4-decimal CSV text" if alt is not None else "") + ("; " + note if note else ""), alt)
    for name in ds_names:
        hc = headers[name]
        row, src = hd.rates_row(name, "LOF")
        repro = header_cell_text(name, int(row["n"]), int(row["d"]), int(row["n_outliers"]))
        out.append([hc["table_id"], S12, "(dataset cell)", name, hc["d"], hc["n"], "name, n x d, outliers (rate)", "%s | dataset cell | %s" % (hc["table_id"], name),
                    hc["printed"], repro, "True" if hc["printed"] == repro else "False", "", "",
                    "%s n, d, n_outliers of %s/LOF; rate = 100*n_outliers/n half up to 1 decimal" % (Path(src).name, name)])
    C.write_csv(a.out, REPRO_COLS, out)
    ci = REPRO_COLS.index
    n_eq = sum(1 for r in out if r[ci("equal")] == "True")
    print("repro: %d cells, %d equal, %d not equal -> %s" % (len(out), n_eq, len(out) - n_eq, a.out))
    for tl in (S2, S3, S12):
        sub = [r for r in out if r[1] == tl]
        print("   %-22s %3d cells, %3d equal" % (tl, len(sub), sum(1 for r in sub if r[ci("equal")] == "True")))
    for r in out:
        if r[ci("equal")] != "True":
            print("   NOT EQUAL: %s printed %r reproduced %r alt %r" % (r[ci("cell")], r[ci("printed")], r[ci("reproduced")], r[ci("alt_reproduced")]))
    alts = [r for r in out if r[ci("alt_equal")] != ""]
    print("alternative derivation: %d cells carry one, %d of them equal the print" % (len(alts), sum(1 for r in alts if r[ci("alt_equal")] == "True")))
    for r in alts:
        if r[ci("alt_equal")] != r[ci("equal")]:
            print("   primary/alt disagree on the print: %s printed %r primary %r alt %r" % (r[ci("cell")], r[ci("printed")], r[ci("reproduced")], r[ci("alt_reproduced")]))
    print("format intervals from the old R-method cells: 2 dp up to %s, 1 dp from %s to %s, 0 dp from %s" % (iv["max2"], iv["min1"], iv["max1"], iv["min0"]))
    print("aggregate vs raw (R methods, %d cells checked): %d mismatches" % (len(agg), len(raw_mismatch)))
    for m in raw_mismatch:
        print("   ", m)
    return out


# ------------------------------------------------------------------------------------ extra (new files -> extra-values CSV)
EXPECTED_REPS_DEFAULT = 10
EXPECTED_REPS = {("n", "2000"): 3}          # the queue runs n = 2000 with reps = 3 (run_queue_jobs.csv job WP4-n-2000)


def run_extra(a):
    cells, headers = load_baseline(a.baseline_csv)
    rr = Path(a.rerun_dir)
    problems, flags, s2s3, s12 = [], [], [], []
    old_pairs = []
    # format intervals from the OLD printed R-method cells (same derivation as in `repro`)
    old_agg = {}
    old_agg.update(read_wp4_agg(TRACKED_RES / "wp4_runtime2_n.csv"))
    old_agg.update(read_wp4_agg(TRACKED_RES / "wp4_runtime2_d.csv"))
    for c in cells:
        if c["table_label"] in (S2, S3) and c["row_label"] not in PYOD_ROWS:
            grid, cv = ("n", c["n"]) if c["table_label"] == S2 else ("d", c["d"])
            v = runtime_from_agg(old_agg[(grid, cv, c["row_label"])])
            if v is not None:
                old_pairs.append((v, c["value"]))
    iv = old_format_intervals(old_pairs)

    # ---- S2, S3
    wp4 = rr / "wp4"
    agg, raw = {}, {}
    for f in ("wp4_runtime2_n.csv", "wp4_runtime2_d.csv"):
        if (wp4 / f).exists():
            agg.update(read_wp4_agg(wp4 / f))
    if (wp4 / "wp4_runtime2_raw.csv").exists():
        raw = read_wp4_raw(wp4 / "wp4_runtime2_raw.csv")
    for c in cells:
        if c["table_label"] not in (S2, S3) or c["row_label"] not in UNCCD_ROWS:
            continue
        grid, cv = ("n", c["n"]) if c["table_label"] == S2 else ("d", c["d"])
        key = (grid, cv, c["row_label"])
        where = "%s %s" % (c["table_id"], c["row_label"]) + (" n=%s" % cv if grid == "n" else " d=%s" % cv)
        row = agg.get(key)
        if row is None:
            problems.append("%s: no row in %s" % (where, wp4))
            continue
        want = EXPECTED_REPS.get((grid, cv), EXPECTED_REPS_DEFAULT) if a.expected_reps is None else a.expected_reps
        stats = set(row["statuses"].split(";"))
        bad = stats - OK_STATUS - {"SKIPPED_NO_TABLE"}
        nok = int(row["n_reps_ok"])
        if bad or nok == 0:
            problems.append("%s: statuses %s, n_reps_ok %d (a FLAGGED_TIMEOUT / ERROR cell has no value; nothing emitted)" % (where, row["statuses"], nok))
            continue
        if nok != want:
            problems.append("%s: n_reps_ok %d, expected %d" % (where, nok, want))
            if not a.allow_fewer_reps:
                continue
        if "SKIPPED_NO_TABLE" in stats:
            flags.append("%s: statuses contain a stale SKIPPED_NO_TABLE marker next to %d OK reps (old d=500 file had the same)" % (where, nok))
        # cross-check with the raw file
        if raw:
            rows = raw.get(key, [])
            mean = raw_mean_total(rows)
            reps = [int(r["rep"]) for r in rows if r["status"] in OK_STATUS]
            if mean is None or abs(Fraction(dec(row["mean_t_total"])) - mean) > Fraction(5, 10 ** 5) or len(set(reps)) != len(reps) or len(reps) != nok:
                problems.append("%s: aggregate mean_t_total %s disagrees with the raw file (%d OK rows, raw mean %s)"
                                % (where, row["mean_t_total"], len(reps), None if mean is None else float(mean)))
                continue
            alt = fmt_runtime(Decimal(mean.numerator) / Decimal(mean.denominator))
            if alt != fmt_runtime(dec(row["mean_t_total"])):
                flags.append("%s: TIE_SENSITIVE aggregate %s prints %s, the exact mean of the raw per-rep t_total prints %s"
                             % (where, row["mean_t_total"], fmt_runtime(dec(row["mean_t_total"])), alt))
        else:
            flags.append("%s: raw file wp4_runtime2_raw.csv not found; aggregate not cross-checked" % where)
        v = dec(row["mean_t_total"])
        if format_ambiguous(v, iv):
            flags.append("%s: FORMAT_AMBIGUOUS value %s (old cells fix the decimals only outside [%s, %s) and (%s, %s)); printed %s by the stated rule"
                         % (where, v, 10, iv["min1"], iv["max1"], iv["min0"], fmt_runtime(v)))
        s2s3.append([c["table_label"], c["row_label"], c["setting"], c["d"], c["n"], c["metric"], fmt_runtime(v),
                     "%s/wp4/wp4_runtime2_%s.csv mean_t_total=%s n_reps_ok=%d (%s)" % (rr.name, grid, row["mean_t_total"], nok, row["statuses"])])

    # ---- S12
    dump_dir = Path(a.dump_dir)
    dumps = ScoreDumps(rr / "scores_cache", dump_dir, a.rscript)
    hd = HighDim(rr / "wp5_highdim_metrics.csv", rr / "wp5_fulldata_raw.csv", dumps, a.datasets_dir or (rr / "datasets_csv"))
    ds_names = sorted({c["setting"] for c in cells if c["table_label"] == S12})
    fps = {}
    for name in ds_names:
        pname, pn, pd_, pout, ppct = parse_header_cell(headers[name]["printed"])
        for m in UNCCD_ROWS:
            where = "S12 %s %s" % (name, m)
            try:
                row, src = hd.rates_row(name, m)
            except LookupError as e:
                problems.append("%s: %s" % (where, e))
                continue
            if (int(row["n"]), int(row["d"]), int(row["n_outliers"])) != (pn, pd_, pout):
                problems.append("%s: file says n=%s d=%s outliers=%s, the printed header says %d x %d, %d" % (where, row["n"], row["d"], row["n_outliers"], pn, pd_, pout))
                continue
            try:
                nm = hd.cache_name(name, m)
                dumps.ensure([nm])
                meta = dumps.meta(nm)
                if a.require_fingerprint:
                    if meta["search_fp"] in ("", "NA"):
                        problems.append("%s: cache %s.rds has no search fingerprint (a score of the old search?)" % (where, nm))
                        continue
                    fps[nm] = meta["search_fp"]
                auc, _ = hd.auc(name, m)
            except (FileNotFoundError, ValueError, RuntimeError) as e:
                problems.append("%s: %s" % (where, str(e).splitlines()[0]))
                continue
            for met in S12_METRICS:
                val, alt, vsrc, note = hd.value(name, m, met)
                if note:
                    flags.append("%s %s: %s (exact rounding gives %s, half up on the 4-decimal CSV text gives %s)" % (where, met, note, val, alt))
                s12.append([S12, m, name, str(pd_), str(pn), met, val, vsrc])
    if a.require_fingerprint and len(set(fps.values())) > 1:
        problems.append("the UNCCD score caches carry different search fingerprints: %s" % sorted(fps.items()))
    # ---- Musk AUC against the audit file of script 19, if present
    audit = rr / "musk_geometry_audit.csv"
    if audit.exists():
        got = {r["quantity"]: float(r["recomputed"]) for r in C.read_csv_dicts(audit)}
        for q, m in (("auc_oos", "UNCCD-OOS"), ("auc_ios", "UNCCD-IOS")):
            try:
                mine = float(hd.auc("Musk", m)[0])
            except Exception:
                continue
            if q in got and abs(mine - got[q]) > 1e-9:
                problems.append("Musk %s AUC %.10f differs from %s (%.10f)" % (m, mine, audit.name, got[q]))
    # ---- coverage
    want_s2s3 = [c for c in cells if c["table_label"] in (S2, S3) and c["row_label"] in UNCCD_ROWS]
    want_s12 = [(n, m, met) for n in ds_names for m in UNCCD_ROWS for met in S12_METRICS]
    got_s2s3 = {(r[0], r[1], r[3], r[4]) for r in s2s3}
    got_s12 = {(r[2], r[1], r[5]) for r in s12}
    miss_s2s3 = [c for c in want_s2s3 if (c["table_label"], c["row_label"], c["d"], c["n"]) not in got_s2s3]
    miss_s12 = [k for k in want_s12 if k not in got_s12]
    C.write_csv(a.out_s2s3, EXTRA_COLS, s2s3)
    C.write_csv(a.out_s12, EXTRA_COLS, s12)
    rep = ["adapter report", "  S2/S3 UNCCD cells expected %d, emitted %d -> %s" % (len(want_s2s3), len(s2s3), a.out_s2s3),
           "  S12 UNCCD cells expected %d, emitted %d -> %s" % (len(want_s12), len(s12), a.out_s12),
           "  cells WITHOUT a new value (the old printed number stays in the table): %d" % (len(miss_s2s3) + len(miss_s12))]
    rep += ["     S2/S3 %s %s d=%s n=%s" % (c["table_id"], c["row_label"], c["d"], c["n"]) for c in miss_s2s3]
    rep += ["     S12 %s %s %s" % k for k in miss_s12]
    rep += ["  problems (%d):" % len(problems)] + ["     " + p for p in problems]
    rep += ["  flags (%d):" % len(flags)] + ["     " + f for f in flags]
    text = "\n".join(rep)
    print(text)
    if a.report:
        Path(a.report).write_text(text + "\n", encoding="utf-8")
    if (problems or miss_s2s3 or miss_s12) and not a.allow_incomplete:
        print("exit 2: incomplete (use --allow-incomplete to accept a partial CSV)")
        return 2
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("repro")
    p.add_argument("--baseline-csv", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--dump-dir", default=str(ADAPTERS / "dumps_old"))
    p.add_argument("--rscript", default=None)
    p = sub.add_parser("extra")
    p.add_argument("--baseline-csv", required=True)
    p.add_argument("--rerun-dir", required=True, help="the descend_rerun folder (or a fixture with the same layout)")
    p.add_argument("--out-s2s3", required=True)
    p.add_argument("--out-s12", required=True)
    p.add_argument("--dump-dir", required=True, help="where dump_scores.R writes the score dumps of the new caches")
    p.add_argument("--datasets-dir", default=None, help="folder with Arrhythmia.csv, Musk.csv, Speech.csv (default <rerun-dir>/datasets_csv)")
    p.add_argument("--rscript", default=None)
    p.add_argument("--expected-reps", type=int, default=None, help="override the expected n_reps_ok of every runtime cell")
    p.add_argument("--allow-fewer-reps", action="store_true")
    p.add_argument("--allow-incomplete", action="store_true")
    p.add_argument("--no-require-fingerprint", dest="require_fingerprint", action="store_false")
    p.add_argument("--report", default=None)
    a = ap.parse_args()
    if a.cmd == "repro":
        run_repro(a)
    else:
        sys.exit(run_extra(a))


if __name__ == "__main__":
    main()
