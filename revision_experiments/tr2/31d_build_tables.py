"""31d_build_tables.py -- rewrite the tabular bodies of the two manuscript files from data files.

Usage (python -B -I; no third-party packages):
  python 31d_build_tables.py --baseline-csv <printed_values.csv> --main <tex> --supp <tex>
      --out-main <tex> --out-supp <tex> --changes <changed_cells.csv>
      [--corrections <corrections.csv>] [--rerun-root <folder>] [--rerun-layout <layout.json>]
      [--extra-values <csv>] [--ba-rule avg_printed|mean_replicate] [--define-red] [--allow-missing-rerun]
      [--mark-color {red,blue}]  (default red; blue wraps changed cells in \\blue{...} instead of \\red{...})

What it does
  * Cells are located by (table label, row label, column index), never by line number.
  * New values come from (a) corrections.csv (TR1 values, decisions 2 and 4), (b) per-replicate rerun CSVs
    (layout below), (c) an optional extra-values CSV (table_label,row_label,setting,d,metric,new_value,source) for
    tables whose source is not per-replicate (runtime, high-dimensional).  A cell that appears in two sources aborts.
  * Table 1 (tab:Complex_Cluster_Ranking2) is recomputed from the F2 cells of S7, S9, S11 *as they will be printed*:
    competition ranking (ties share the lowest rank, the next rank is skipped) on the printed three-decimal F2
    strings, descending; a cell is bold iff its rank is <= 3.  (Verified: reproduces all 273 printed cells.)
  * A cell is marked \\red{...} iff its new printed string differs from the BASELINE string (the csv made from the
    manuscript as submitted), never from the file being rewritten.  So the output is a function of
    (baseline csv, data) only: running it on its own output changes nothing (idempotent), a value that returns to the
    baseline loses its mark, and nothing is wrapped twice.  Bold is kept inside:  \\red{\\textbf{2}}.
  * Cells with no new value are left byte-identical.  A cell with a new value must currently hold either the baseline
    string or the new string (red or not); anything else aborts, because somebody else edited it.
  * Writes a CSV of every cell whose new string differs from the baseline: table, row, column, old, new, source.

Rerun layout (default; override with --rerun-layout JSON)
  <rerun-root>/<driver path without .R>.csv  as written by revision_experiments/tr1/100_rerun_driver.R: columns block, rep,
  smin, then the driver's count columns.  UN-CCD score rows: block 1 = OOS, block 2 = IOS (the order of the two
  %dopar% blocks of the UNCCD_OOS_IOS random-cluster drivers) unless the file has a `score` column.  Column aliases:
  TPR: TPR | success_rate | X1 | V1;  TNR: TNR | true_positive | X2 | V2;  FPR (TNR = 1 - FPR): false_positive | FPR;
  BA: BA | X3 | V3;  F2: F2 | F2_score | X4 | V4.   Means are formatted as TR1's check does: Decimal half up on the
  float rounded to 12 places.  BA rule: avg_printed (default; the half-up average of the printed TPR and TNR, which
  reproduces 272 of the 273 printed random-cluster BA cells) or mean_replicate.
"""
import argparse
import csv
import importlib
import io
import json
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")
P = importlib.import_module("31a_parse_tables")
C2 = importlib.import_module("31c2_build_corrections")

RANK_LABEL = "tab:Complex_Cluster_Ranking2"
F2_TABLES = {"Matern": "Matern_score2", "Thomas": "Thomas_score2", "Mixed": "tab:Matern-Thomas_score2"}
RED_DEF = "\\newcommand{\\red}[1]{\\textcolor{red}{#1}}"
BLUE_DEF = "\\newcommand{\\blue}[1]{\\textcolor{blue}{#1}}"
MARK_DEF = {"red": RED_DEF, "blue": BLUE_DEF}

DEFAULT_LAYOUT = {
    # paths under --rerun-root.  UNCCD: the layout of 30_rerun_driver.R (code_NOTES.md / its header, read 2026-12-19):
    # <outdir>/<driver path from the repository root without .R>.csv with columns block, rep, smin, TPR, TNR, BA, F2
    # and a sibling .done file listing block<k>=<scores variable>;...  MCCD d = 50, 100: the same relative path
    # (100_rerun_driver.R layout, columns of the driver's count function); the run that produces them is not set up yet.
    "unccd": "simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/Complex_Clusters/{proc}/{d}d_clx_cls.csv",
    "mccd": "simulations/outlier_detection/{fam}/Simulation/Complex_Clusters/{proc}/{d}d_clx_cls.csv",
    "unccd_blocks": {"UNCCD-OOS": 1, "UNCCD-IOS": 2},
    "aliases": {"TPR": ["TPR", "success_rate", "X1", "V1"], "TNR": ["TNR", "true_positive", "X2", "V2"],
                "FPR": ["false_positive", "FPR"], "BA": ["BA", "X3", "V3"], "F2": ["F2", "F2_score", "X4", "V4"]},
    # which (row label, d) the rerun supplies for the random-cluster tables
    "unccd_rows": ["UNCCD-OOS", "UNCCD-IOS"], "unccd_d": [10, 20, 50, 100],
    "mccd_rows": {"UN-MCCDs": "UN-MCCDs", "SUN-MCCDs": "SUN-MCCDs"}, "mccd_d": [50, 100],
    "n_reps": 1000,
}
PROC_DIR = C2.PROC_DIR


# ------------------------------------------------------------------ rerun ingestion
def _col(header, names):
    for n in names:
        if n in header:
            return n
    return None


def cell_from_replicates(path, block, layout, ba_rule):
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError("empty file " + str(path))
    hdr = list(rows[0].keys())
    if "block" in hdr and block is not None:
        rows = [r for r in rows if int(float(r["block"])) == block]
    seen, uniq = set(), []
    for r in rows:
        key = r.get("rep")
        if key in seen:
            continue
        seen.add(key)
        uniq.append(r)
    rows = uniq
    if len(rows) != layout["n_reps"]:
        raise ValueError("%s block %s: %d replicates, expected %d" % (path, block, len(rows), layout["n_reps"]))
    al = layout["aliases"]
    ctpr, cf2 = _col(hdr, al["TPR"]), _col(hdr, al["F2"])
    ctnr, cfpr, cba = _col(hdr, al["TNR"]), _col(hdr, al["FPR"]), _col(hdr, al["BA"])
    if ctpr is None or cf2 is None or (ctnr is None and cfpr is None):
        raise ValueError("%s: cannot map columns %s with aliases %s" % (path, hdr, al))
    n = len(rows)
    tpr = sum(float(r[ctpr]) for r in rows) / n
    tnr = sum((float(r[ctnr]) if ctnr else 1 - float(r[cfpr])) for r in rows) / n
    f2 = sum(float(r[cf2]) for r in rows) / n
    t, nn = C2.p3(tpr), C2.p3(tnr)
    ba_avg = C2.ba_from_printed(t, nn)
    ba_mean = C2.p3(sum(float(r[cba]) for r in rows) / n) if cba else C2.p3((tpr + tnr) / 2)
    ba = ba_avg if ba_rule == "avg_printed" else ba_mean
    return dict(TPR=t, TNR=nn, BA=ba, F2=C2.p3(f2), BA_other=ba_mean if ba_rule == "avg_printed" else ba_avg,
                n=n, file=str(path))


def rerun_values(root, layout, ba_rule, allow_missing):
    """-> ({(proc, row_label, d, metric): (string, source)}, [missing cell descriptions])"""
    out, missing = {}, []
    root = Path(root)
    for proc in ("Matern", "Thomas", "Mixed"):
        for d in layout["unccd_d"]:
            rel = layout["unccd"].format(proc=PROC_DIR[proc], d=d)
            for row in layout["unccd_rows"]:
                path = root / rel
                if not path.exists():
                    missing.append("%s %s d=%d  (%s)" % (row, proc, d, rel))
                    continue
                hdr = open(path, newline="", encoding="utf-8").readline()
                block = layout["unccd_blocks"][row]
                if "score" in hdr:
                    raise NotImplementedError("score column layout: set it in --rerun-layout")
                done = path.with_suffix(".done")
                if done.exists():       # block<k>=<scores variable>;cutoff=...;smin=...  (30_rerun_driver.R)
                    var = {m.group(1): m.group(2) for m in re.finditer(r"^block(\d+)=([^;\r\n]+)", done.read_text(encoding="utf-8"), flags=re.M)}
                    want = "OOS" if row.endswith("OOS") else "IOS"
                    if want not in var.get(str(block), ""):
                        raise SystemExit("%s: block %d is '%s' in the .done file, expected a %s score variable; fix unccd_blocks in the layout"
                                         % (path, block, var.get(str(block)), want))
                v = cell_from_replicates(path, block, layout, ba_rule)
                for met in C2.METRICS:
                    out[(proc, row, d, met)] = (v[met], "%s block %d (%d replicates)" % (str(path).replace("\\", "/"), block, v["n"]), v["BA_other"] if met == "BA" else "")
        for d in layout["mccd_d"]:
            for row, fam in layout["mccd_rows"].items():
                rel = layout["mccd"].format(fam=fam.replace("MCCDs", "MCCDs"), proc=PROC_DIR[proc], d=d)
                path = root / rel
                if not path.exists():
                    missing.append("%s %s d=%d  (%s)" % (row, proc, d, rel))
                    continue
                v = cell_from_replicates(path, 1, layout, ba_rule)
                for met in C2.METRICS:
                    out[(proc, row, d, met)] = (v[met], "%s block 1 (%d replicates)" % (str(path).replace("\\", "/"), v["n"]), v["BA_other"] if met == "BA" else "")
    if missing and not allow_missing:
        raise SystemExit("missing rerun files (%d):\n  %s\n(use --allow-missing-rerun to leave those cells unchanged)" % (len(missing), "\n  ".join(missing)))
    return out, missing


# ------------------------------------------------------------------ ranks
def competition_ranks(values):
    """{method: printed F2 string} -> {method: rank}; descending, ties share the lowest rank."""
    return {m: 1 + sum(1 for w in values.values() if float(w) > float(v)) for m, v in values.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--baseline-csv", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--supp", required=True)
    ap.add_argument("--out-main", required=True)
    ap.add_argument("--out-supp", required=True)
    ap.add_argument("--changes", required=True)
    ap.add_argument("--corrections", default=None)
    ap.add_argument("--rerun-root", default=None)
    ap.add_argument("--rerun-layout", default=None)
    ap.add_argument("--extra-values", default=None)
    ap.add_argument("--ba-rule", default="avg_printed", choices=["avg_printed", "mean_replicate"])
    ap.add_argument("--define-red", action="store_true", help="insert the mark macro (\\red or \\blue, per --mark-color) after \\usepackage{color} if it is missing")
    ap.add_argument("--mark-color", default="red", choices=["red", "blue"], help="colour wrapper for changed cells (default red)")
    ap.add_argument("--allow-missing-rerun", action="store_true")
    ap.add_argument("--report", default=None, help="write the console report to this file as well")
    a = ap.parse_args()
    rep = io.StringIO()

    def say(s=""):
        print(s)
        rep.write(s + "\n")

    layout = dict(DEFAULT_LAYOUT)
    if a.rerun_layout:
        layout.update(json.loads(Path(a.rerun_layout).read_text(encoding="utf-8")))

    # ---- baseline
    base_rows = C.read_csv_dicts(a.baseline_csv)
    base = {}     # (table, row_label, col_idx) -> baseline record (data cells only)
    meaning = {}  # (table, row_label, setting, d, metric) -> col_idx
    for r in base_rows:
        if r["kind"] == "data":
            base[(r["table_label"], r["row_label"], int(r["col_idx"]))] = r
            meaning[(r["table_label"], r["row_label"], r["setting"], r["d"], r["n"], r["metric"])] = int(r["col_idx"])

    # ---- desired values
    desired = {}   # key -> dict(new, source, group, other)

    def add(key, new, source, group, other=""):
        if key in desired and desired[key]["new"] != new:
            raise SystemExit("cell %s has two sources with different values: %s (%s) and %s (%s)" % (key, desired[key]["new"], desired[key]["source"], new, source))
        if key in desired and desired[key]["group"] != group:
            raise SystemExit("cell %s has two sources: %s and %s" % (key, desired[key]["group"], group))
        desired[key] = dict(new=new, source=source, group=group, other=other)

    n_corr = n_rerun = n_extra = 0
    if a.corrections:
        for r in C.read_csv_dicts(a.corrections):
            key = (r["table_label"], r["row_label"], meaning[(r["table_label"], r["row_label"], r["setting"], str(r["d"]), "variable", r["metric"])])
            add(key, r["new_value"], r["source_file"], "corrections:" + r["group"])
            n_corr += 1
    missing = []
    if a.rerun_root:
        rv, missing = rerun_values(a.rerun_root, layout, a.ba_rule, a.allow_missing_rerun)
        for (proc, row, d, met), (val, src, other) in rv.items():
            tl = C2.TR2_TABLE[(proc, met)]
            add((tl, row, meaning[(tl, row, proc, str(d), "variable", met)]), val, src, "rerun", other)
            n_rerun += 1
    if a.extra_values:
        for r in C.read_csv_dicts(a.extra_values):
            add((r["table_label"], r["row_label"], meaning[(r["table_label"], r["row_label"], r["setting"], r["d"], r["n"], r["metric"])]),
                r["new_value"], r["source"], "extra")
            n_extra += 1
    say("new values: %d from corrections, %d from rerun CSVs, %d from extra-values; %d rerun cells missing (left unchanged)"
        % (n_corr, n_rerun, n_extra, len(missing)))
    for m in missing[:60]:
        say("   missing: " + m)
    if RANK_LABEL in {k[0] for k in desired}:
        raise SystemExit("Table 1 is computed, not supplied")

    # ---- current files: only the tables this run owns are parsed and checked against the baseline structure;
    # every other table (e.g. S4, S5, which the text agent edits) is left byte-identical and may have any structure
    owned = {k[0] for k in desired} | {RANK_LABEL} | set(F2_TABLES.values())
    files = {}
    for tag, path in (("main", a.main), ("supp", a.supp)):
        text = C.read_text_exact(path)
        recs, _ = T.parse_body(text, tag, Path(path).name, owned & P.IN_SCOPE[tag])
        files[tag] = dict(path=path, text=text, recs=recs, name=Path(path).name)
    cur = {}      # (table, row_label, col_idx) -> (tag, record)
    for tag, f in files.items():
        for r in f["recs"]:
            if r["kind"] == "data":
                cur[(r["table_label"], r["row_label"], int(r["col_idx"]))] = (tag, r)
    base_owned = {k for k in base if k[0] in owned}
    if set(cur) != base_owned:
        diff = set(cur) ^ base_owned
        raise SystemExit("structure of the owned tables differs from the baseline in %d cells, e.g. %s" % (len(diff), sorted(diff)[:5]))
    say("tables owned by this run (rewritten): %s" % ", ".join(sorted(owned)))

    # ---- plain value of every F2 cell after the update -> Table 1
    def cur_plain(key):
        return T.unwrap(cur[key][1]["printed"])[0]

    f2_after = {}   # (proc, d) -> {method: string}
    for (tl, row, col), (tag, r) in cur.items():
        if r["metric"] == "F2" and tl in F2_TABLES.values():
            val = desired[(tl, row, col)]["new"] if (tl, row, col) in desired else cur_plain((tl, row, col))
            f2_after.setdefault((r["setting"], int(r["d"])), {})[row] = val
    f2_base = {}
    for (tl, row, col), r in base.items():
        if r["metric"] == "F2" and tl in F2_TABLES.values():
            f2_base.setdefault((r["setting"], int(r["d"])), {})[row] = r["value"]
    rank_new, rank_base = {}, {}
    for pd_, vals in f2_after.items():
        for m, rk in competition_ranks(vals).items():
            rank_new[(pd_, m)] = rk
    for pd_, vals in f2_base.items():
        for m, rk in competition_ranks(vals).items():
            rank_base[(pd_, m)] = rk
    # ranks implied by the CURRENT input F2 cells (before this run's desired values). Needed because passes are
    # chained: each pass takes the previous pass's output as input, so a Table 1 rank cell may hold an intermediate
    # rank that is neither the baseline rank nor the new rank.
    f2_cur = {}
    for (tl, row, col), (tag, r) in cur.items():
        if r["metric"] == "F2" and tl in F2_TABLES.values():
            f2_cur.setdefault((r["setting"], int(r["d"])), {})[row] = cur_plain((tl, row, col))
    rank_cur = {}
    for pd_, vals in f2_cur.items():
        for m, rk in competition_ranks(vals).items():
            rank_cur[(pd_, m)] = rk
    # check: the baseline ranks printed in Table 1 equal the ranks computed from the baseline F2 strings
    bad = 0
    for (tl, row, col), r in base.items():
        if tl == RANK_LABEL:
            rk = rank_base[((r["setting"], int(r["d"])), row)]
            bad += int(str(rk) != r["value"] or (rk <= 3) != bool(r["bold"]))
    say("Table 1 check: %d of %d baseline rank cells differ from the ranks recomputed from the baseline F2 strings" % (bad, sum(1 for k in base if k[0] == RANK_LABEL)))
    if bad:
        raise SystemExit("rank rule does not reproduce the baseline Table 1")
    for (tl, row, col), r in base.items():
        if tl == RANK_LABEL:
            rk = rank_new[((r["setting"], int(r["d"])), row)]
            plain = str(rk)
            add((tl, row, col), plain + ("|bold" if rk <= 3 else ""), "recomputed from the F2 cells of S7, S9, S11", "rank")

    # ---- decide the new printed string of every managed cell
    changes, new_pieces = [], {}   # new_pieces[(tag, line, piece_idx)] = (prefix, printed, suffix)
    for key, dv in sorted(desired.items()):
        tl, row, col = key
        brec = base[key]
        tag, crec = cur[key]
        want_plain, _, want_bold = dv["new"].partition("|")
        want_bold = bool(want_bold)
        base_printed = brec["printed"]
        base_plain = brec["value"]
        base_bold = bool(brec["bold"])
        cur_plain_, cur_bold, cur_red = T.unwrap(crec["printed"])
        if tl == RANK_LABEL:
            # chained passes: the current rank may be the baseline rank, the rank implied by the input F2 cells,
            # or already the new rank
            rk_cur = str(rank_cur[((crec["setting"], int(crec["d"])), row)])
            if cur_plain_ not in (base_plain, rk_cur, want_plain):
                raise SystemExit("cell %s %s: current rank %r is neither the baseline %r nor the rank %r implied by the input F2 cells"
                                 % (tl, row, cur_plain_, base_plain, rk_cur))
        elif cur_plain_ not in (base_plain, want_plain):
            raise SystemExit("cell %s %s %s: current text %r is neither the baseline %r nor the new %r; somebody edited it - resolve by hand"
                             % (tl, row, brec["metric"], crec["printed"], base_plain, want_plain))
        bold = want_bold if tl == RANK_LABEL else base_bold
        plain_new_printed = T.wrap(want_plain, bold=bold, red=False)
        changed_vs_base = plain_new_printed != base_printed
        new_printed = T.wrap(want_plain, bold=bold, mark=a.mark_color) if changed_vs_base else base_printed
        if changed_vs_base:
            changes.append([brec["table_id"], tl, row, brec["setting"], brec["d"], brec["n"], brec["metric"], base_printed, new_printed,
                            dv["group"], dv["source"], dv["other"], "yes" if new_printed != crec["printed"] else "no", crec["line"]])
        if new_printed != crec["printed"]:
            new_pieces[(tag, int(crec["line"]), int(crec["piece_idx"]))] = (crec["prefix"], new_printed, crec["suffix"])
    # ---- write the files
    out_paths = {"main": a.out_main, "supp": a.out_supp}
    n_applied = 0
    for tag, f in files.items():
        lines = f["text"].split("\n")
        by_line = defaultdict(dict)
        for (tg, ln, pi), val in new_pieces.items():
            if tg == tag:
                by_line[ln][pi] = val
                n_applied += 1
        for ln, mods in by_line.items():
            pieces = sorted((r for r in f["recs"] if int(r["line"]) == ln), key=lambda r: int(r["piece_idx"]))
            lines[ln - 1] = "&".join("".join(mods.get(int(r["piece_idx"]), (r["prefix"], r["printed"], r["suffix"]))) for r in pieces)
        text = "\n".join(lines)
        macro_cmd = "\\newcommand{\\%s}" % a.mark_color
        if a.define_red and macro_cmd not in text:
            text, k = re.subn(r"^(\\usepackage\{color\}[^\n]*)$", lambda m: m.group(1) + "\n" + MARK_DEF[a.mark_color], text, count=1, flags=re.M)
            say("%s: \\%s macro inserted on its own line after the \\usepackage{color} line" % (f["name"], a.mark_color) if k else
                "WARNING %s: no \\usepackage{color} line found, \\%s not defined" % (f["name"], a.mark_color))
        elif macro_cmd not in text and any(t == tag for (t, _, _) in new_pieces):
            say("WARNING %s: \\%s is not defined in this file; add  %s  to the preamble (or use --define-red)" % (f["name"], a.mark_color, MARK_DEF[a.mark_color]))
        C.write_text_exact(out_paths[tag], text)
    C.write_csv(a.changes, ["table_id", "table_label", "row_label", "setting", "d", "n", "metric", "old_printed", "new_printed", "group",
                            "source", "ba_other_convention", "applied_this_run", "line_in_input"], changes)
    say("cells whose printed string differs from the baseline: %d (written to %s); text pieces rewritten in this run: %d" % (len(changes), a.changes, n_applied))
    byt = Counter((c[0], c[9].split(":")[0]) for c in changes)
    for (tid, grp), n in sorted(byt.items()):
        say("   %-9s %-12s %3d" % (tid, grp, n))
    # rank report
    moved = [(k, rank_base[k], rank_new[k]) for k in rank_new if rank_new[k] != rank_base[k]]
    say("Table 1: %d of %d rank cells move" % (len(moved), len(rank_new)))
    for ((proc, d), m), o, n in sorted(moved, key=lambda x: (x[0][0][0], x[0][0][1], x[0][1])):
        say("   %-7s d=%-3d %-10s %2d -> %2d" % (proc, d, m, o, n))
    for lab, rk in (("baseline", rank_base), ("new", rank_new)):
        firsts = Counter(m for (pd_, m), v in rk.items() if v == 1)
        top3 = Counter(m for (pd_, m), v in rk.items() if v <= 3)
        say("   %-8s rank-1 cells: %s | top-3 cells: %s" % (lab, dict(firsts.most_common(4)), dict(top3.most_common(4))))
    if a.report:
        Path(a.report).write_text(rep.getvalue(), encoding="utf-8")


if __name__ == "__main__":
    main()
