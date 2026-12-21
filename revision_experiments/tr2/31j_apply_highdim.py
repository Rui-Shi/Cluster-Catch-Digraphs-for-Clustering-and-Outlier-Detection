"""31j_apply_highdim.py -- put the new UNCCD cells into Table S12 (tab:highdim) of the Supplement.

Why this script exists: 31d_build_tables.py addresses a cell by (table label, row label, column index).  In Table S12 the row
labels UNCCD-OOS and UNCCD-IOS occur three times (Arrhythmia, Musk, Speech) with the same column indexes, so the three data sets
share one key there and 31d cannot take S12 values (two data sets supply different values for the same key -> it stops; one
supplies and the baseline record is the last data set's).  This script keys the cells of S12 by (data set, row label, metric).
Tables S2 and S3 have no such clash and go through 31d_build_tables.py --extra-values.

Same conventions as 31d: a cell with a new value is wrapped in \\red{...} iff its new plain string differs from the BASELINE string
(printed_values.csv, the manuscript as submitted), never from the file being rewritten, so the script is idempotent and a value
that returns to the baseline loses its mark; boldness of the baseline cell is kept inside; every other cell and line stays
byte-identical; a cell with a new value must currently hold the baseline or the new plain string, otherwise the run stops.

Usage (python -B -I):
  python 31j_apply_highdim.py --baseline-csv <printed_values.csv> --supp <in.tex> --out-supp <out.tex> --extra <extra_values_S12.csv>
                              --changes <changed_cells_S12.csv>
The extra CSV has the columns of 31j_adapters.py (table_label, row_label, setting, d, n, metric, new_value, source); the setting is the
data set name and d, n are the baseline strings (274 / 452 for Arrhythmia).  The changes CSV has the columns of 31d's
changes CSV, so 31e_verify_output.py can check the output (give it the same --supp as --in-supp and the main file twice).
"""
import argparse
import importlib
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")

S12 = "tab:highdim"
CHANGE_COLS = ["table_id", "table_label", "row_label", "setting", "d", "n", "metric", "old_printed", "new_printed", "group",
               "source", "ba_other_convention", "applied_this_run", "line_in_input"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--baseline-csv", required=True)
    ap.add_argument("--supp", required=True)
    ap.add_argument("--out-supp", required=True)
    ap.add_argument("--extra", required=True)
    ap.add_argument("--changes", required=True)
    ap.add_argument("--mark-color", default="red", choices=["red", "blue"], help="colour wrapper for changed cells (default red)")
    a = ap.parse_args()

    base = {}
    for r in C.read_csv_dicts(a.baseline_csv):
        if r["table_label"] == S12 and r["kind"] == "data":
            base[(r["setting"], r["row_label"], r["metric"])] = r
    if not base:
        raise SystemExit("no S12 data cells in the baseline csv")

    text = C.read_text_exact(a.supp)
    recs, _ = T.parse_body(text, "supp", Path(a.supp).name, {S12})
    cur = {}
    for r in recs:
        if r["kind"] == "data":
            cur[(r["setting"], r["row_label"], r["metric"])] = r
    if set(cur) != set(base):
        diff = sorted(set(cur) ^ set(base))
        raise SystemExit("structure of Table S12 differs from the baseline in %d cells, e.g. %s" % (len(diff), diff[:4]))

    desired = {}
    for r in C.read_csv_dicts(a.extra):
        if r["table_label"] != S12:
            raise SystemExit("extra row for table %r: this script handles only %s" % (r["table_label"], S12))
        key = (r["setting"], r["row_label"], r["metric"])
        if key not in base:
            raise SystemExit("extra row %s matches no S12 cell" % (key,))
        b = base[key]
        if (str(b["d"]), str(b["n"])) != (r["d"], r["n"]):
            raise SystemExit("extra row %s has d=%s n=%s, the baseline cell has d=%s n=%s" % (key, r["d"], r["n"], b["d"], b["n"]))
        if key in desired:
            raise SystemExit("cell %s is supplied twice" % (key,))
        if "|" in r["new_value"] or "\\" in r["new_value"] or "{" in r["new_value"]:
            raise SystemExit("new_value must be a plain number string: %r" % r["new_value"])
        desired[key] = r

    changes, new_pieces = [], {}
    for key, dv in sorted(desired.items()):
        brec, crec = base[key], cur[key]
        want = dv["new_value"]
        base_plain, base_bold, base_printed = brec["value"], bool(brec["bold"]), brec["printed"]
        cur_plain, cur_bold, cur_red = T.unwrap(crec["printed"])
        if cur_plain not in (base_plain, want):
            raise SystemExit("cell %s: current text %r is neither the baseline %r nor the new %r; somebody edited it - resolve by hand"
                             % (key, crec["printed"], base_plain, want))
        plain_new = T.wrap(want, bold=base_bold, red=False)
        changed = plain_new != base_printed
        new_printed = T.wrap(want, bold=base_bold, mark=a.mark_color) if changed else base_printed
        if changed:
            changes.append([brec["table_id"], S12, key[1], key[0], brec["d"], brec["n"], key[2], base_printed, new_printed,
                            "extra", dv["source"], "", "yes" if new_printed != crec["printed"] else "no", crec["line"]])
        if new_printed != crec["printed"]:
            new_pieces[(int(crec["line"]), int(crec["piece_idx"]))] = (crec["prefix"], new_printed, crec["suffix"])

    lines = text.split("\n")
    by_line = defaultdict(dict)
    for (ln, pi), val in new_pieces.items():
        by_line[ln][pi] = val
    for ln, mods in by_line.items():
        pieces = sorted((r for r in recs if int(r["line"]) == ln), key=lambda r: int(r["piece_idx"]))
        lines[ln - 1] = "&".join("".join(mods.get(int(r["piece_idx"]), (r["prefix"], r["printed"], r["suffix"]))) for r in pieces)
    if new_pieces and ("\\newcommand{\\%s}" % a.mark_color) not in text:
        print("WARNING: \\%s is not defined in %s; add the macro to the preamble" % (a.mark_color, Path(a.out_supp).name))
    C.write_text_exact(a.out_supp, "\n".join(lines))
    C.write_csv(a.changes, CHANGE_COLS, changes)
    print("S12: %d cells supplied, %d differ from the baseline (written %s), %d text pieces rewritten in this run -> %s"
          % (len(desired), len(changes), a.mark_color, len(new_pieces), a.out_supp))


if __name__ == "__main__":
    main()
