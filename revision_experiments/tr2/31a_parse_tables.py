"""31a_parse_tables.py -- parse the simulation tables of the two manuscript files into one long CSV.

Usage (run with `python -B -I`; no third-party packages):
  python -B -I 31a_parse_tables.py --main <CCDwScores.tex> --supp <CCDwScores_Supplement.tex> --out <printed_values.csv>

One CSV row per piece (cell) of every tabular body in scope: file, table label, table id, row (method),
column meaning (setting, d, n, metric), printed string, line number, plus the whitespace around the printed
string (prefix, suffix) so that 31b_regen_check.py can rebuild the bodies byte for byte.
Out of scope on purpose: Table 2 and S14 (real data, on hold), S1 (acronyms), S13 (dataset description),
S15 (PyOD real data).
"""
import argparse
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")

IN_SCOPE = {
    "main": {"tab:Complex_Cluster_Ranking2"},
    "supp": {"tab:runtime_n_full", "tab:runtime_d_full", "tab:Outlying_Score_NThreshold",
             "tab:Outlying_Score_GThreshold", "tab:Matern_score1", "Matern_score2", "Thomas_score1",
             "Thomas_score2", "Matern-Thomas_score1", "tab:Matern-Thomas_score2", "tab:highdim"},
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", required=True)
    ap.add_argument("--supp", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    records, inventory = [], []
    for tag, path in (("main", a.main), ("supp", a.supp)):
        text = C.read_text_exact(path)
        recs, seen = T.parse_body(text, tag, Path(path).name, IN_SCOPE[tag])
        lines, tables = T.parse_tables(text)
        ids = T.table_label_id(tag, tables)
        missing = IN_SCOPE[tag] - set(seen)
        assert not missing, "in-scope tables not found: %s" % missing
        for t in tables:
            lab = t["label"]
            inventory.append((Path(path).name, ids[lab], lab, "IN" if lab in IN_SCOPE[tag] else "out", t["env_start"] + 1))
        records.extend(recs)
    C.write_csv(a.out, T.CSV_COLUMNS, [[r[c] for c in T.CSV_COLUMNS] for r in records])
    print("wrote %d rows to %s" % (len(records), a.out))
    for row in inventory:
        print("  %-26s %-9s %-34s %-4s (env at line %d)" % row)
    ncells = sum(1 for r in records if r["kind"] == "data")
    print("data cells: %d" % ncells)


if __name__ == "__main__":
    main()
