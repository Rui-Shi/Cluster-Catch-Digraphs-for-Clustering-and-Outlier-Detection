"""make_corrections_c3.py -- correction rows for decisions 14 and 15 (2026-12-19), in the format of corrections.csv.

Decision 14: the 80 random-cluster cells in which TR2's print differs from TR1's published Supplement and which
             corrections.csv does not cover (tr1_vs_tr2_diff.csv, applied = no) take TR1's published string, read
             again here from G:\\Submissions\\TR1\\TR1_Neurocomputing_final\\SupplementaryMaterial.tex (and checked
             against the copy in the final submission package).
Decision 15: the 16 MST cells Thomas and Mixed, d = 50 and 100 (not in TR1's tables) take the shipped driver's
             html output (work\\c3\\c3_baseline_html_compare.csv, read by the C3 investigation from OLD2024 and the
             clone): TPR, TNR, F2 = mean rounded half up; BA = half-up average of those printed TPR and TNR, the rule of
             the TR2 tables and of TR1's Neyman-Scott tables.

Writes build\\corrections_c3.csv (new rows only) and build\\corrections_all.csv (corrections.csv + new rows; the file
to pass to 31d_build_tables.py --corrections). Stops on any mismatch. Read-only on TR1, WORK and ROOT.
Usage: python -B build\\make_corrections_c3.py
"""
import csv
import importlib
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLAN = HERE.parent
sys.path.insert(0, str(PLAN / "wt_rerun" / "revision_experiments" / "tr2"))
C = importlib.import_module("31_common")
C2 = importlib.import_module("31c2_build_corrections")

TR1_DIR = Path(r"G:\Submissions\TR1\TR1_Neurocomputing_final")
TR1_TEX = TR1_DIR / "SupplementaryMaterial.tex"
TR1_ZIP = TR1_DIR / "FinalSubmission_Package" / "7_Supplementary_material" / "Supplementary_material_source.zip"
DIFF = HERE / "tr1_vs_tr2_diff.csv"
PRINTED = HERE / "printed_values.csv"
HTML = PLAN / "work" / "c3" / "c3_baseline_html_compare.csv"
OLD = HERE / "corrections.csv"


def main():
    header = list(C.read_csv_dicts(OLD)[0].keys())
    old = C.read_csv_dicts(OLD)

    # TR1 published strings, root tex and the final package copy
    pub = C2.parse_tr1_tables(C.read_text_exact(TR1_TEX))
    with zipfile.ZipFile(TR1_ZIP) as z:
        name = [n for n in z.namelist() if n.endswith("SupplementaryMaterial.tex")][0]
        pub_zip = C2.parse_tr1_tables(z.read(name).decode("utf-8"))
    if pub != pub_zip:
        raise SystemExit("TR1 root SupplementaryMaterial.tex and the final-package copy differ in the parsed tables")

    # TR2 printed cells of the six random-cluster tables
    cell = {}
    for r in C.read_csv_dicts(PRINTED):
        if r["kind"] == "data" and r["table_label"] in set(C2.TR2_TABLE.values()):
            cell[(r["table_label"], r["row_label"], r["setting"], int(r["d"]), r["metric"])] = r

    new = []

    def row(group, proc, label, d, met, value, source, how):
        tl = C2.TR2_TABLE[(proc, met)]
        c = cell[(tl, label, proc, d, met)]
        new.append({**{k: "" for k in header},
                    "group": group, "file": c["file"], "table_label": tl, "table_id": c["table_id"], "row_label": label,
                    "setting": proc, "d": str(d), "metric": met, "baseline_printed": c["printed"], "new_value": value,
                    "changes_printed": "yes" if value != c["printed"] else "no", "source_file": source,
                    "how_computed": how})

    # decision 14
    n14 = 0
    for r in C.read_csv_dicts(DIFF):
        if r["applied"] != "no":
            continue
        proc, label, d, met = r["setting"], r["row_label"], int(r["d"]), r["metric"]
        m1 = label[:-1] if label.endswith("MCCDs") else label
        v = pub[(proc, m1, d, met)]
        if v != r["tr1_published"]:
            raise SystemExit("TR1 string changed since tr1_vs_tr2_diff.csv: %s %s d=%d %s: %s vs %s" % (proc, label, d, met, v, r["tr1_published"]))
        tl = C2.TR2_TABLE[(proc, met)]
        if cell[(tl, label, proc, d, met)]["printed"] != r["tr2_printed"]:
            raise SystemExit("TR2 printed value differs from tr1_vs_tr2_diff.csv: %s %s d=%d %s" % (proc, label, d, met))
        row("C3_TR1_published", proc, label, d, met, v, str(TR1_TEX),
            "decision 14: TR1 published string (SupplementaryMaterial.tex, row %s, d=%d); TR2 printed %s" % (m1, d, r["tr2_printed"]))
        n14 += 1

    # decision 15
    n15 = 0
    html = {(r["method"], r["setting"], int(r["d"])): r for r in C.read_csv_dicts(HTML)}
    for proc in ("Thomas", "Mixed"):
        for d in (50, 100):
            h = html[("MST", proc, d)]
            tpr, tnr, f2 = h["html_halfup_TPR"], h["html_halfup_TNR"], h["html_halfup_F2"]
            for k, raw in (("TPR", "html_TPR"), ("TNR", "html_TNR"), ("F2", "html_F2")):
                if C2.p3(h[raw]) != h["html_halfup_" + k]:
                    raise SystemExit("html rounding check failed: MST %s d=%d %s" % (proc, d, k))
            ba = C2.ba_from_printed(tpr, tnr)
            for met, v, how in (("TPR", tpr, "html mean %s, half up" % h["html_TPR"]),
                                ("TNR", tnr, "html mean %s, half up" % h["html_TNR"]),
                                ("BA", ba, "half-up average of the printed TPR %s and TNR %s (html BA %s)" % (tpr, tnr, h["html_BA"])),
                                ("F2", f2, "html mean %s, half up" % h["html_F2"])):
                if h["tr2_" + met] != cell[(C2.TR2_TABLE[(proc, met)], "MST", proc, d, met)]["printed"]:
                    raise SystemExit("TR2 printed value differs from the C3 file: MST %s d=%d %s" % (proc, d, met))
                row("C3_MST_html", proc, "MST", d, met, v, str(HTML), "decision 15: shipped MST driver, " + how)
                n15 += 1

    # no cell twice; no overlap with corrections.csv
    key = lambda r: (r["table_label"], r["row_label"], r["setting"], r["d"], r["metric"])
    seen = {key(r) for r in old}
    for r in new:
        if key(r) in seen:
            raise SystemExit("cell already in corrections.csv or twice in the new rows: %s" % (key(r),))
        seen.add(key(r))

    C.write_csv(HERE / "corrections_c3.csv", header, [[r[h] for h in header] for r in new])
    C.write_csv(HERE / "corrections_all.csv", header, [[r[h] for h in header] for r in old + new])
    nchg = sum(r["changes_printed"] == "yes" for r in new)
    print("decision 14: %d cells from TR1 (%s); decision 15: %d MST html cells; %d of %d new rows change the printed string"
          % (n14, TR1_TEX, n15, nchg, len(new)))
    print("corrections_all.csv: %d rows (%d old + %d new)" % (len(old) + len(new), len(old), len(new)))


if __name__ == "__main__":
    main()
