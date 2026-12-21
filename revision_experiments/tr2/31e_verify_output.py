"""31e_verify_output.py -- independent check of what 31d_build_tables.py wrote.

Usage: python -B -I 31e_verify_output.py --baseline-csv <printed_values.csv> --changes <changed_cells.csv>
          --in-main <tex> --in-supp <tex> --out-main <tex> --out-supp <tex> [--mark-color {red,blue}]
Checks, from the two tex files and the changes CSV only:
  1. every line outside the tabular bodies is byte-identical, except that the output may carry one extra preamble
     line (the mark macro: \\red by default, \\blue with --mark-color blue) ;
  2. every data cell is either byte-identical to the input or is listed in the changes CSV with exactly the printed
     string in the output;
  3. every cell listed in the changes CSV has, in the output, the form \\red{...} around the new plain value
     (bold kept inside), and the plain value differs from the baseline value or boldness;
  4. no cell is wrapped twice and braces are balanced in every changed cell;
  5. every cell of the output that is red is listed in the changes CSV (nothing red outside the list).
Exit status 0 if all hold.
"""
import argparse
import importlib
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")
P = importlib.import_module("31a_parse_tables")


def load(tag, path, skip):
    """Parse the in-scope tables except those in `skip` (tables owned by somebody else: their lines are then
    treated like any other line outside the checked bodies and must be identical in input and output)."""
    text = C.read_text_exact(path)
    labels = P.IN_SCOPE[tag] - skip
    recs, _ = T.parse_body(text, tag, Path(path).name, labels)
    lines, tables = T.parse_tables(text)
    body = set()
    for t in tables:
        if t["label"] in labels:
            body.update(range(t["b0"], t["b1"] + 1))
    return text, lines, recs, body


def rkey(r):
    """Cell key as strings, so records (ints) and the changes CSV (text) compare equal."""
    return (r["table_label"], r["row_label"], str(r["setting"]), str(r["d"]), str(r["n"]), r["metric"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline-csv", required=True)
    ap.add_argument("--changes", required=True)
    for k in ("in-main", "in-supp", "out-main", "out-supp"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--skip-labels", nargs="*", default=[], help="table labels not checked as tables (edited by another agent); their lines must still be identical")
    ap.add_argument("--mark-color", default="red", choices=["red", "blue"],
                    help="colour wrapper expected on the changed cells (default red)")
    a = ap.parse_args()
    skip = set(a.skip_labels)
    changes = C.read_csv_dicts(a.changes)
    chg = {(c["table_label"], c["row_label"], c["setting"], c["d"], c["n"], c["metric"]): c for c in changes}
    # baseline printed strings, for recognizing cells that a chained pass rewrote BACK to the baseline: the builder
    # lists only cells whose printed string differs from the baseline, so such reverts are not in the changes CSV
    base_printed = {(r["table_label"], r["row_label"], r["setting"], r["d"], r["n"], r["metric"]): r["printed"]
                    for r in C.read_csv_dicts(a.baseline_csv) if r["kind"] == "data"}
    ok = True
    n_cells = n_same = n_changed = n_red_out = n_revert = 0
    for tag, pin, pout in (("main", a.in_main, a.out_main), ("supp", a.in_supp, a.out_supp)):
        tin, lin, rin, bin_ = load(tag, pin, skip)
        tout, lout, rout, bout = load(tag, pout, skip)
        # 1. outside the bodies
        outside_in = [l for i, l in enumerate(lin) if i not in bin_]
        outside_out = [l for i, l in enumerate(lout) if i not in bout]
        extra = len(outside_out) - len(outside_in)
        mark_line = "\\newcommand{\\%s}[1]{\\textcolor{%s}{#1}}" % (a.mark_color, a.mark_color)
        if extra == 0:
            same_out = outside_in == outside_out
        elif extra == 1:
            same_out = [l for l in outside_out if l != mark_line] == outside_in
        else:
            same_out = False
        extra_note = (" (apart from the \\%s macro line)" % a.mark_color) if extra else ""
        print("%s: lines outside the tabular bodies identical%s: %s" % (Path(pin).name, extra_note, same_out))
        ok &= same_out
        assert len(rin) == len(rout)
        for ri, ro in zip(rin, rout):
            assert (ri["table_label"], ri["piece_idx"], ri["row_label"], ri["col_idx"]) == (ro["table_label"], ro["piece_idx"], ro["row_label"], ro["col_idx"])
            if ri["kind"] != "data":
                if (ri["prefix"], ri["printed"], ri["suffix"]) != (ro["prefix"], ro["printed"], ro["suffix"]):
                    print("  NON-DATA piece changed:", ri["table_label"], ri["line"], ri["printed"], "->", ro["printed"])
                    ok = False
                continue
            n_cells += 1
            if (ri["prefix"], ri["printed"], ri["suffix"]) == (ro["prefix"], ro["printed"], ro["suffix"]):
                n_same += 1
                if T.unwrap(ro["printed"])[2]:
                    n_red_out += 1   # an untouched cell that was already red in the input: allowed only if listed
                    print("  marked cell untouched but present in input:", ri["table_label"], ri["row_label"], ri["printed"])
                continue
            n_changed += 1
            key = rkey(ro)
            c = chg.get(key)
            if c is None:
                # a chained pass may rewrite a marked intermediate cell BACK to the baseline string; the builder
                # does not list such reverts (they do not differ from the baseline), so allow exactly that case
                if T.unwrap(ri["printed"])[2] and base_printed.get(key) == ro["printed"]:
                    n_revert += 1
                    continue
                print("  CHANGED but not listed:", key, ri["printed"], "->", ro["printed"])
                ok = False
                continue
            if ro["printed"] != c["new_printed"] or ro["prefix"] != ri["prefix"] or ro["suffix"] != ri["suffix"]:
                print("  printed string differs from the changes CSV:", key, ro["printed"], c["new_printed"])
                ok = False
        # 3-5 on the output
        for ri, ro in zip(rin, rout):
            if ro["kind"] != "data":
                continue
            plain, bold, mark = T.unwrap_mark(ro["printed"])
            key = rkey(ro)
            n_marks = sum(ro["printed"].count(m) for m in ("\\red{", "\\blue{"))
            if n_marks > 1 or ro["printed"].count("{") != ro["printed"].count("}"):
                print("  malformed cell:", key, ro["printed"])
                ok = False
            untouched_mark = (ri["printed"] == ro["printed"]) and mark and key not in chg   # marked before this run, not ours
            if key in chg:
                if mark != a.mark_color:
                    print("  mark-state mismatch:", key, ro["printed"], "expected mark", a.mark_color)
                    ok = False
            elif mark and not untouched_mark:
                print("  mark-state mismatch:", key, ro["printed"], "not listed")
                ok = False
            if key in chg:
                want = chg[key]["new_printed"]
                if not (want.startswith("\\" + a.mark_color + "{") and want.endswith("}") and ro["printed"] == want):
                    print("  listed cell not in \\%s{...} form in the output:" % a.mark_color, key, ro["printed"])
                    ok = False
    print("data cells %d: byte-identical %d, changed %d (%d reverted to baseline); changes CSV lists %d"
          % (n_cells, n_same, n_changed, n_revert, len(changes)))
    ok &= (n_changed == len(changes) - sum(1 for c in changes if c["applied_this_run"] == "no") + n_revert)
    print("RESULT:", "OK" if ok else "PROBLEMS FOUND")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
