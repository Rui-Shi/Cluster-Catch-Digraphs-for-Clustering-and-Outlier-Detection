"""31g_lineplots.py -- the four OS_{Gaussian,Uniform}_{BA,F,TNR,TPR}_Lines figures from a CSV of cell means.

Modes (python -B -I; needs numpy + matplotlib only; the xlsx are read with the stdlib reader of 31_common.py):

  cellmeans  --setting S --ba-f-xlsx A --tpr-tnr-xlsx B --out cellmeans.csv
        Convert the two xlsx files behind the printed figures into a long CSV
        (setting, d, n, method, TPR, TNR, BA, F2, F2_replicate_mean, source).  With --rerun-root the UNCCD rows of
        d >= 10 are replaced by the per-replicate files of 30_rerun_driver.R (see --help-layout); every cell that
        is not replaced keeps its xlsx value and is reported.
  check      --cellmeans cellmeans.csv
        Test the claim that the xlsx BA and F columns are functions of the printed 3-decimal TPR and TNR:
        BA = (TPR + TNR) / 2 and F = F_beta from TP = TPR * n0, FP = (1 - TNR) * (n - n0), n0 = 0.05 n (not rounded:
        2.5 for n = 50).  Prints the number of cells that agree for beta = 1 and beta = 2.
  plot       --cellmeans cellmeans.csv --setting S --outdir D [--dpi 300] [--f2 xlsx|replicate_mean]
        Draw the four figures with the layout of OS_Gaussian_BA.py (recovered from git 82b22dbc):
        2 x 2 panels RKCCD-OOS, UNCCD-OOS, RKCCD-IOS, UNCCD-IOS, figsize (15, 7), shared axes, categorical d,
        lines per n with styles - -- -. : and colours black dimgray darkgray (cycled), legend title "Data Size $n$",
        ylabel fontsize 16, panel titles fontsize 14, suptitle fontsize 16, tight_layout.
        Files: OS_<S>_BA_Lines.png, OS_<S>_F_Lines.png, OS_<S>_TNR_Lines.png, OS_<S>_TPR_Lines.png.

Per-replicate layout for --rerun-root (30_rerun_driver.R): <root>/simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/
  <S>/<d>d/<d>d_2cls_n<n>_cont5%.csv with columns block, rep, smin, TPR, TNR, BA, F2; block 1 = OOS, block 2 = IOS
  (verified against the sibling .done file when it exists).  Cell means follow the convention that reproduces the
  xlsx: TPR and TNR = mean over replicates, rounded half up to 3 decimals; BA = average of the printed TPR, TNR;
  F2 = formula from the printed TPR, TNR (column F2); the mean of the per-replicate F2 is kept in F2_replicate_mean.
"""
import argparse
import importlib
import math
import os
import re
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")

METHODS = ["RKCCD-OOS", "UNCCD-OOS", "RKCCD-IOS", "UNCCD-IOS"]
D_LIST = [2, 3, 5, 10, 20, 50, 100]
N_LIST = [50, 100, 200, 500, 1000]
CONTAM = 0.05
UNCCD_REL = "simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/{S}/{d}d/{d}d_2cls_n{n}_cont5%.csv"
FIELDS = ["setting", "d", "n", "method", "TPR", "TNR", "BA", "F2", "F2_replicate_mean", "source"]
YLAB = {"BA": ("BA", "BAs"), "F2": ("$F_2$-score", "$F_2$-scores"), "TNR": ("TNR", "TNRs"), "TPR": ("TPR", "TPRs")}
FILE_TAG = {"BA": "BA", "F2": "F", "TNR": "TNR", "TPR": "TPR"}


def p3(x):
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def f_from_rates(tpr, tnr, n, beta):
    # n0 = 0.05 n WITHOUT rounding (n = 50 gives 2.5): the only reading under which the workbook's F column is
    # reproduced for n = 50 (rounded n0 = 2 or 3 does not give the workbook values; checked by the `check` mode)
    n0 = CONTAM * n
    n_in = n - n0
    tp = tpr * n0
    fp = (1 - tnr) * n_in
    if tp + fp == 0 or tpr == 0:
        return 0.0
    prec, rec = tp / (tp + fp), tpr
    b2 = beta * beta
    return (1 + b2) * prec * rec / (b2 * prec + rec)


# ------------------------------------------------------------------ xlsx -> cell means
def read_block(grid):
    """-> {(d, method, n): {metric_name: value}} for one of the two xlsx layouts."""
    sizes = {}
    for c in range(2, len(grid[1]), 2):
        sizes[c] = int(grid[1][c])
    names = grid[2]
    out, cur_d = {}, None
    for r in range(3, len(grid)):
        row = grid[r] + [None] * (len(grid[1]) - len(grid[r]))
        if row[0] is not None:
            cur_d = int(str(row[0]).split("=")[1])
        m = str(row[1]).strip()
        for c, n in sizes.items():
            out[(cur_d, m, n)] = {str(names[c]): float(row[c]), str(names[c + 1]): float(row[c + 1])}
    return out


def cellmeans_from_xlsx(setting, ba_f, tpr_tnr):
    a = read_block(C.read_xlsx(ba_f))
    b = read_block(C.read_xlsx(tpr_tnr))
    assert set(a) == set(b), "the two workbooks do not cover the same cells"
    rows = []
    for (d, m, n) in sorted(a, key=lambda k: (D_LIST.index(k[0]), METHODS.index(k[1]), k[2])):
        rows.append({"setting": setting, "d": d, "n": n, "method": m,
                     "TPR": b[(d, m, n)]["TPR"], "TNR": b[(d, m, n)]["TNR"], "BA": a[(d, m, n)]["BA"], "F2": a[(d, m, n)]["F-score"],
                     "F2_replicate_mean": "", "source": "xlsx"})
    return rows


def replicate_cell(path, block, expect_reps):
    import csv
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if int(float(r["block"])) == block]
    seen, uniq = set(), []
    for r in rows:
        if r["rep"] not in seen:
            seen.add(r["rep"])
            uniq.append(r)
    if len(uniq) != expect_reps:
        raise SystemExit("%s block %d: %d replicates, expected %d" % (path, block, len(uniq), expect_reps))
    tpr = sum(float(r["TPR"]) for r in uniq) / len(uniq)
    tnr = sum(float(r["TNR"]) for r in uniq) / len(uniq)
    f2 = sum(float(r["F2"]) for r in uniq) / len(uniq)
    return tpr, tnr, f2


def apply_rerun(rows, root, setting, expect_reps):
    root = Path(root)
    replaced, kept = [], []
    for r in rows:
        if r["method"].startswith("UNCCD") and r["d"] >= 10:
            path = root / UNCCD_REL.format(S=setting, d=r["d"], n=r["n"])
            if not path.exists():
                kept.append((r["method"], r["d"], r["n"]))
                continue
            block = 1 if r["method"].endswith("OOS") else 2
            done = path.with_suffix(".done")
            if done.exists():
                var = {m.group(1): m.group(2) for m in re.finditer(r"^block(\d+)=([^;\r\n]+)", done.read_text(encoding="utf-8"), flags=re.M)}
                if ("OOS" if block == 1 else "IOS") not in var.get(str(block), ""):
                    raise SystemExit("%s: block %d is %r in the .done file" % (path, block, var.get(str(block))))
            tpr, tnr, f2m = replicate_cell(path, block, expect_reps)
            t, nn = p3(tpr), p3(tnr)
            r["TPR"], r["TNR"] = float(t), float(nn)
            r["BA"] = float((Decimal(t) + Decimal(nn)) / 2)
            r["F2"] = f_from_rates(float(t), float(nn), r["n"], 2)
            r["F2_replicate_mean"] = f2m
            r["source"] = str(path).replace("\\", "/")
            replaced.append((r["method"], r["d"], r["n"]))
    return replaced, kept


# ------------------------------------------------------------------ check
def check(rows):
    nba = 0
    f_ok = {1: 0, 2: 0}
    worst = {1: 0.0, 2: 0.0}
    for r in rows:
        nba += abs((float(r["TPR"]) + float(r["TNR"])) / 2 - float(r["BA"])) < 1e-9
        for beta in (1, 2):
            diff = abs(f_from_rates(float(r["TPR"]), float(r["TNR"]), int(r["n"]), beta) - float(r["F2"]))
            f_ok[beta] += diff < 1e-9
            worst[beta] = max(worst[beta], diff)
    print("cells: %d" % len(rows))
    print("BA == (TPR+TNR)/2 within 1e-9: %d of %d" % (nba, len(rows)))
    for beta in (1, 2):
        print("F equals F_%d computed from the 3-decimal TPR/TNR (n0 = 0.05 n unrounded, n_in = n - n0): %d of %d (largest difference %.2e)"
              % (beta, f_ok[beta], len(rows), worst[beta]))
    return nba, f_ok


# ------------------------------------------------------------------ plot
def draw(rows, metric, setting, out, dpi, f2_col):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"BA": "BA", "TNR": "TNR", "TPR": "TPR", "F2": f2_col}[metric]
    sizes = sorted({int(r["n"]) for r in rows})
    dims = [d for d in D_LIST if d in {int(r["d"]) for r in rows}]
    val = {(r["method"], int(r["d"]), int(r["n"])): float(r[col]) for r in rows}
    line_styles = ["-", "--", "-.", ":"]
    colors = ["black", "dimgray", "darkgray"]
    fig, axes = plt.subplots(2, 2, figsize=(15, 7), sharex=True, sharey=True)
    axes = axes.flatten()
    xs = [str(d) for d in dims]
    for ax, method in zip(axes, METHODS):
        for i, n in enumerate(sizes):
            ax.plot(xs, [val[(method, d, n)] for d in dims], linestyle=line_styles[i % len(line_styles)],
                    color=colors[i % len(colors)], label="%d" % n)
        ax.set_title(method, fontsize=14)
        ax.set_xlabel("Dimension $d$")
        ax.set_ylabel(YLAB[metric][0], fontsize=16)
        ax.legend(title="Data Size $n$")
    plt.suptitle("%s with %s Clusters" % (YLAB[metric][1], setting), fontsize=16)
    plt.tight_layout(rect=[0, 0, 1, 1])
    fig.savefig(out, dpi=dpi)
    plt.close(fig)


def read_cellmeans(path):
    rows = C.read_csv_dicts(path)
    for r in rows:
        r["d"], r["n"] = int(r["d"]), int(r["n"])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    a1 = sub.add_parser("cellmeans")
    a1.add_argument("--setting", required=True, choices=["Gaussian", "Uniform"])
    a1.add_argument("--ba-f-xlsx", required=True)
    a1.add_argument("--tpr-tnr-xlsx", required=True)
    a1.add_argument("--out", required=True)
    a1.add_argument("--rerun-root", default=None)
    a1.add_argument("--reps", type=int, default=1000)
    a2 = sub.add_parser("check")
    a2.add_argument("--cellmeans", required=True)
    a3 = sub.add_parser("plot")
    a3.add_argument("--cellmeans", required=True)
    a3.add_argument("--setting", required=True, choices=["Gaussian", "Uniform"])
    a3.add_argument("--outdir", required=True)
    a3.add_argument("--dpi", type=int, default=300)
    a3.add_argument("--f2", default="xlsx", choices=["xlsx", "replicate_mean"],
                    help="xlsx: the F column of the workbook / formula from the printed TPR and TNR (current figures); replicate_mean: mean of the per-replicate F2")
    a = ap.parse_args()
    if a.mode == "cellmeans":
        rows = cellmeans_from_xlsx(a.setting, a.ba_f_xlsx, a.tpr_tnr_xlsx)
        print("cells read from the workbooks: %d" % len(rows))
        if a.rerun_root:
            rep, kept = apply_rerun(rows, a.rerun_root, a.setting, a.reps)
            print("UNCCD cells (d >= 10) replaced from per-replicate files: %d; not replaced (file missing, xlsx value kept): %d" % (len(rep), len(kept)))
            for m, d, n in kept:
                print("   kept xlsx: %s d=%d n=%d" % (m, d, n))
        C.write_csv(a.out, FIELDS, [[r[k] for k in FIELDS] for r in rows])
        print("wrote", a.out)
    elif a.mode == "check":
        nba, f_ok = check(read_cellmeans(a.cellmeans))
    else:
        rows = read_cellmeans(a.cellmeans)
        rows = [r for r in rows if r["setting"] == a.setting]
        f2_col = "F2" if a.f2 == "xlsx" else "F2_replicate_mean"
        if a.f2 == "replicate_mean" and any(r["F2_replicate_mean"] == "" for r in rows):
            raise SystemExit("F2_replicate_mean is empty for cells that come from the workbook; only cells replaced from per-replicate files have it")
        Path(a.outdir).mkdir(parents=True, exist_ok=True)
        for metric in ("BA", "F2", "TNR", "TPR"):
            out = Path(a.outdir) / ("OS_%s_%s_Lines.png" % (a.setting, FILE_TAG[metric]))
            draw(rows, metric, a.setting, out, a.dpi, f2_col)
            print("wrote", out)


if __name__ == "__main__":
    main()
