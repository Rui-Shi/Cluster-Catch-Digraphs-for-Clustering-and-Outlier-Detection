"""31c2_build_corrections.py -- corrections that need no rerun (decisions 2 and 4).

Cells replaced (every metric of the cell, TPR/TNR in the TPR-TNR table, BA/F2 in the BA-F2 table):
  SUN_d10        SUN-MCCDs d = 10, Matern/Thomas/Mixed   decision 2: TR1's published (0.1% NN table) values
  UN_d10_d20     UN-MCCDs  d = 10 and 20, three processes  fixed descending search (TR1 rerun)
  SUN_d20        SUN-MCCDs d = 20, three processes         fixed descending search (TR1 rerun)
  SU_Matern_d10_F2   SU-MCCDs Matern d = 10, F2 only       decision 4: printed 0.886 is the d = 5 value
  SU_Mixed_d20   SU-MCCDs Mixed d = 20                     decision 4: driver radius r = 0.15 -> 0.1 (b828edf5)
  DBSCAN_d3      DBSCAN d = 3, three processes             decision 4: d = 3 parent-intensity ratio (b828edf5)
Nothing else in TR1's published tables is applied; the full TR2-vs-TR1 difference is written to
tr1_vs_tr2_diff.csv with an `applied` flag so every unapplied difference is visible.

new_value is always TR1's *printed* string (its supplementary table). It is cross-checked against the mean of
TR1's per-replicate CSV, formatted exactly as TR1's own 104_section5_check.py does: mean of the replicate metric,
rounded half up to three decimals (Decimal of the float rounded to 12 places); TNR = 1 - false_positive; BA of the
Neyman-Scott tables = average of the printed 3-decimal TPR and TNR, rounded half up.

Usage: python -B -I 31c2_build_corrections.py --baseline <printed_values.csv> --settings <driver_settings_check.csv>
          --outdir <folder>      (writes corrections.csv, tr1_vs_tr2_diff.csv, corrections_log.txt)
Read-only on TR1 and on the worktree results.
"""
import argparse
import csv
import importlib
import io
import re
import sys
import zipfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")

TR1_DIR = C.TR1 / "TR1_Neurocomputing_final"
TR1_TEX = TR1_DIR / "SupplementaryMaterial.tex"
TR1_ZIP = TR1_DIR / "FinalSubmission_Package" / "7_Supplementary_material" / "Supplementary_material_source.zip"
RES = C.WORK / "revision_experiments" / "results" / "tr1"
SIM = RES / "sim_replicates" / "simulations" / "outlier_detection"

TR1_TABLES = {
    "SM-tab:Matern_Result1": ("Matern", ("TPR", "TNR")), "SM-tab:Matern_Result2": ("Matern", ("BA", "F2")),
    "SM-tab:Thomas_Result1": ("Thomas", ("TPR", "TNR")), "SM-tab:Thomas_Result2": ("Thomas", ("BA", "F2")),
    "SM-tab:Matern-Thomas_Result1": ("Mixed", ("TPR", "TNR")), "SM-tab:Matern-Thomas_Result2": ("Mixed", ("BA", "F2")),
}
TR1_D = [2, 3, 5, 10, 20]
TR1_METHODS = ["U-MCCD", "SU-MCCD", "UN-MCCD", "SUN-MCCD", "LOF", "DBSCAN", "MST", "ODIN", "iForest"]
PROC_DIR = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}
# TR2 table labels (baseline CSV) by process and metric pair
TR2_TABLE = {("Matern", "TPR"): "tab:Matern_score1", ("Matern", "TNR"): "tab:Matern_score1",
             ("Matern", "BA"): "Matern_score2", ("Matern", "F2"): "Matern_score2",
             ("Thomas", "TPR"): "Thomas_score1", ("Thomas", "TNR"): "Thomas_score1",
             ("Thomas", "BA"): "Thomas_score2", ("Thomas", "F2"): "Thomas_score2",
             ("Mixed", "TPR"): "Matern-Thomas_score1", ("Mixed", "TNR"): "Matern-Thomas_score1",
             ("Mixed", "BA"): "tab:Matern-Thomas_score2", ("Mixed", "F2"): "tab:Matern-Thomas_score2"}
METRICS = ("TPR", "TNR", "BA", "F2")


def p3(x):
    """TR1's rounding (104_section5_check.py): half up on the float rounded to 12 places."""
    return str(Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def ba_from_printed(tpr, tnr):
    return str(((Decimal(tpr) + Decimal(tnr)) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def tr2_name(m):
    return m + "s" if m.endswith("MCCD") else m


# ------------------------------------------------------------------ TR1 published strings
def parse_tr1_tables(text):
    out = {}
    for label, (proc, mets) in TR1_TABLES.items():
        i = text.index("\\label{%s}" % label)
        j = text.rindex("\\begin{table}", 0, i)
        env = text[j:i]
        for ln in env.split("\n"):
            if "&" not in ln:
                continue
            cells = [c.strip() for c in ln.replace("\\\\", "").replace("\\hline", "").split("&")]
            if cells[0] not in TR1_METHODS:
                continue
            vals = [re.sub(r"^\\revised\{(.*)\}$", r"\1", c) for c in cells[1:]]
            assert len(vals) == 2 * len(TR1_D), (label, cells[0], vals)
            for k, v in enumerate(vals):
                out[(proc, cells[0], TR1_D[k // 2], mets[k % 2])] = v
    return out


# ------------------------------------------------------------------ TR1 per-replicate means
def read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def csv_cell(path, kind):
    """-> dict(TPR,TNR,BA,F2, n, smin) as TR1 prints them."""
    rows = read_rows(path)
    if kind == "sim":       # block, rep, smin, success_rate, false_positive, F2_score
        rows = [r for r in rows if r["block"] == "1"]
        seen, uniq = set(), []
        for r in rows:
            if r["rep"] not in seen:
                seen.add(r["rep"])
                uniq.append(r)
        rows = uniq
        tpr = sum(float(r["success_rate"]) for r in rows) / len(rows)
        tnr = sum(1 - float(r["false_positive"]) for r in rows) / len(rows)
        f2 = sum(float(r["F2_score"]) for r in rows) / len(rows)
        smin = sorted({r["smin"] for r in rows})
        t, n_ = p3(tpr), p3(tnr)
        return dict(TPR=t, TNR=n_, BA=ba_from_printed(t, n_), F2=p3(f2), n=len(rows), smin="|".join(smin))
    if kind == "sun10":     # rep, n, n0, TPR, FPR, F2
        # TR1's 104_section5_check.py: BA = (TPR + TNR) / 2 per replicate, then the mean (not the average of the printed values)
        tpr = sum(float(r["TPR"]) for r in rows) / len(rows)
        tnr = sum(1 - float(r["FPR"]) for r in rows) / len(rows)
        f2 = sum(float(r["F2"]) for r in rows) / len(rows)
        ba = sum((float(r["TPR"]) + 1 - float(r["FPR"])) / 2 for r in rows) / len(rows)
        return dict(TPR=p3(tpr), TNR=p3(tnr), BA=p3(ba), F2=p3(f2), n=len(rows), smin="0 (file name smin0)")
    if kind == "dbscan":    # rep, TPR, TNR, BA, F2
        tpr = sum(float(r["TPR"]) for r in rows) / len(rows)
        tnr = sum(float(r["TNR"]) for r in rows) / len(rows)
        f2 = sum(float(r["F2"]) for r in rows) / len(rows)
        ba = sum(float(r["BA"]) for r in rows) / len(rows)     # the file's own BA column, as in 104_section5_check.py
        return dict(TPR=p3(tpr), TNR=p3(tnr), BA=p3(ba), F2=p3(f2), n=len(rows), smin="n/a")
    raise ValueError(kind)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--settings", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    outdir = Path(a.outdir)
    log = io.StringIO()

    def say(s=""):
        print(s)
        log.write(s + "\n")

    base = C.read_csv_dicts(a.baseline)
    cell = {}
    for r in base:
        if r["kind"] == "data" and r["table_label"] in set(TR2_TABLE.values()):
            cell[(r["table_label"], r["row_label"], r["setting"], int(r["d"]), r["metric"])] = r
    say("baseline cells in the six random-cluster tables: %d" % len(cell))

    # 1. TR1 published strings; root tex vs the clean copy of the final package
    root_text = C.read_text_exact(TR1_TEX)
    pub = parse_tr1_tables(root_text)
    with zipfile.ZipFile(TR1_ZIP) as z:
        names = [n for n in z.namelist() if n.endswith("SupplementaryMaterial.tex")]
        zip_text = z.read(names[0]).decode("utf-8")
    pub_zip = parse_tr1_tables(zip_text)
    say("TR1 published strings parsed: root tex %d, final-package clean copy (%s) %d; identical after stripping \\revised: %s"
        % (len(pub), names[0], len(pub_zip), pub == pub_zip))

    # 2. TR2 baseline convention check: BA = average of printed TPR and TNR (half up)
    nba = nbad = 0
    for proc in ("Matern", "Thomas", "Mixed"):
        for m in ["U-MCCDs", "SU-MCCDs", "UN-MCCDs", "SUN-MCCDs", "RKCCD-OOS", "RKCCD-IOS", "UNCCD-OOS", "UNCCD-IOS", "LOF", "DBSCAN", "MST", "ODIN", "iForest"]:
            for d in (2, 3, 5, 10, 20, 50, 100):
                g = lambda met: cell[(TR2_TABLE[(proc, met)], m, proc, d, met)]["value"]
                nba += 1
                nbad += int(ba_from_printed(g("TPR"), g("TNR")) != g("BA"))
    say("TR2 baseline: BA equals the half-up average of the printed TPR and TNR in %d of %d (process, method, d) cells" % (nba - nbad, nba))

    # 3. groups
    settings = {(r["family"], r["process"], int(r["d"])): r for r in C.read_csv_dicts(a.settings)}
    groups = []   # (group, proc, tr1 method, tr2 row label, d, csv path, csv kind, only_metrics, settings family key)
    for proc in ("Matern", "Thomas", "Mixed"):
        pd_ = PROC_DIR[proc]
        for d in (10, 20):
            groups.append(("UN_d10_d20", proc, "UN-MCCD", d, SIM / "UN-MCCDs/Simulation/Complex_Clusters" / pd_ / ("%dd_clx_cls.csv" % d), "sim", METRICS, ("UN-MCCDs", pd_, d)))
        groups.append(("SUN_d20", proc, "SUN-MCCD", 20, SIM / "SUN-MCCDs/Simulation/Complex_Clusters" / pd_ / "20d_clx_cls.csv", "sim", METRICS, ("SUN-MCCDs", pd_, 20)))
        groups.append(("SUN_d10", proc, "SUN-MCCD", 10, RES / "ns_sun_d10" / ("97_%s_d10_999_sun_fixidx_smin0.csv" % pd_), "sun10", METRICS, ("SUN-MCCDs", pd_, 10)))
        groups.append(("DBSCAN_d3", proc, "DBSCAN", 3, RES / "ns_baseline_fix/DBSCAN" / ("%s_3d.csv" % pd_), "dbscan", METRICS, ("DBSCAN", pd_, 3)))
    groups.append(("SU_Mixed_d20", "Mixed", "SU-MCCD", 20, SIM / "SU-MCCDs/Simulation/Complex_Clusters/Mix/20d_clx_cls.csv", "sim", METRICS, ("SU-MCCDs", "Mix", 20)))

    SETTINGS_NOTE = {
        "UN_d10_d20": ("yes", "driver unchanged since 82b22dbc (substantive lines identical: table 10d_99% / 20d_999%, seed 1234, descend); TR1 CSV from 100_rerun_driver.R at f7500a40 after the index fix ff343d64"),
        "SUN_d20": ("yes", "driver unchanged since 82b22dbc (table 20d_999%, min.cls 0, seed 1234, descend); TR1 CSV from 100_rerun_driver.R at f7500a40 after the index fix"),
        "SUN_d10": ("no", "NN table differs: printed TR2 cell used 10d_99%/quant 0.99 (driver at 82b22dbc), TR1 file and TR1 published value use 10d_999%/quant 0.999 (commit 2493ba66, 2026-09-26). Taken anyway because decision 2 says so (user, 2026-12-19)"),
        "SU_Mixed_d20": ("yes, after TR1 correction", "driver differs by one line: Matern radius r = 0.15 at 82b22dbc, r = 0.1 since b828edf5 (2026-11-14), as in the other drivers of the family; the printed TR2 row came from r = 0.15 (stale). Decision 4"),
        "DBSCAN_d3": ("yes, after TR1 correction", "driver differs: d = 3 parent-intensity ratio ratio[1] -> ratio[2] (and for Mix kappa 6/0 -> 3/3) since b828edf5; the printed TR2 rows came from the old settings. Decision 4"),
    }

    rows_out, applied_keys = [], set()
    n_csv_ne_pub = 0
    for grp, proc, m1, d, path, kind, mets, skey in groups:
        cv = csv_cell(path, kind)
        sm = settings.get(skey)
        if sm is None:
            raise SystemExit("no driver_settings_check row for %s (family, process, d): the join keys do not match" % (skey,))
        sm_match, sm_note = SETTINGS_NOTE[grp]
        for met in mets:
            row_label = tr2_name(m1)
            k = (TR2_TABLE[(proc, met)], row_label, proc, d, met)
            b = cell[k]
            pubv = pub[(proc, m1, d, met)]
            csvv = cv[met]
            if pubv != csvv:
                n_csv_ne_pub += 1
            how = ("TR1 published string (SupplementaryMaterial.tex, %s, row %s, d=%d); recomputed from %s (%d replicates, smin %s) as p3(mean), BA per TR1's 104_section5_check.py (Neyman-Scott driver files: half-up average of the printed TPR and TNR; ns_sun_d10 and DBSCAN files: mean of the per-replicate BA): %s"
                   % ([lab for lab, (p_, ms) in TR1_TABLES.items() if p_ == proc and met in ms][0], m1, d, path.name, cv["n"], cv["smin"], csvv))
            rows_out.append(dict(
                group=grp, file=b["file"], table_label=b["table_label"], table_id=b["table_id"], row_label=row_label,
                setting=proc, d=d, metric=met, baseline_printed=b["value"], new_value=pubv,
                changes_printed="yes" if pubv != b["value"] else "no",
                source_file=str(TR1_TEX).replace("\\", "/") + " ; " + str(path).replace("\\", "/"),
                how_computed=how, csv_recomputed=csvv, published_equals_csv="yes" if pubv == csvv else "NO",
                n_replicates=cv["n"], settings_match=sm_match, settings_note=sm_note,
                driver_diff_lines=sm["n_substantive_diff_lines"], driver_substantive_diff=sm["substantive_diff"]))
            applied_keys.add((proc, m1, d, met))
    # SU-MCCD Matern d=10 F2 only
    k = (TR2_TABLE[("Matern", "F2")], "SU-MCCDs", "Matern", 10, "F2")
    b = cell[k]
    pubv = pub[("Matern", "SU-MCCD", 10, "F2")]
    rows_out.append(dict(
        group="SU_Matern_d10_F2", file=b["file"], table_label=b["table_label"], table_id=b["table_id"], row_label="SU-MCCDs",
        setting="Matern", d=10, metric="F2", baseline_printed=b["value"], new_value=pubv,
        changes_printed="yes" if pubv != b["value"] else "no",
        source_file=str(TR1_TEX).replace("\\", "/") + " ; " + str(C.WORK / "simulations/outlier_detection/SU-MCCDs/Simulation/Complex_Clusters/Matern/slurm-1011304.out").replace("\\", "/"),
        how_computed="TR1 published string (SM-tab:Matern_Result2, SU-MCCD, d=10, F2); the log slurm-1011304.out (TPR 0.98162, TNR 0.84876 = printed d=10 TPR/TNR) gives mean F2 0.768998 -> 0.769; the printed 0.886 is the F2 of the d=5 log slurm-1011303.out (0.886408, TPR 0.9708, TNR 0.9448 = printed d=5 TPR/TNR)",
        csv_recomputed="0.769 (log value 0.768998259966992)", published_equals_csv="yes", n_replicates="1000 (log)",
        settings_match="yes", settings_note="transcription error in the printed cell; driver unchanged since 82b22dbc",
        driver_diff_lines=settings[("SU-MCCDs", "Matern", 10)]["n_substantive_diff_lines"],
        driver_substantive_diff=settings[("SU-MCCDs", "Matern", 10)]["substantive_diff"]))
    applied_keys.add(("Matern", "SU-MCCD", 10, "F2"))

    cols = ["group", "file", "table_label", "table_id", "row_label", "setting", "d", "metric", "baseline_printed", "new_value",
            "changes_printed", "source_file", "how_computed", "csv_recomputed", "published_equals_csv", "n_replicates",
            "settings_match", "settings_note", "driver_diff_lines", "driver_substantive_diff"]
    C.write_csv(outdir / "corrections.csv", cols, [[r[c] for c in cols] for r in rows_out])
    say("corrections.csv: %d rows (replaced cells), %d of them change the printed string; published string != recomputed CSV mean in %d rows"
        % (len(rows_out), sum(r["changes_printed"] == "yes" for r in rows_out), n_csv_ne_pub))
    for g in dict.fromkeys(r["group"] for r in rows_out):
        rs = [r for r in rows_out if r["group"] == g]
        say("  %-18s rows %2d, changing %2d, settings_match=%s" % (g, len(rs), sum(r["changes_printed"] == "yes" for r in rs), rs[0]["settings_match"]))

    # 4. every difference between TR1 published and TR2 printed (d <= 20), applied or not
    diff_rows = []
    for (proc, m1, d, met), pubv in sorted(pub.items(), key=lambda kv: (kv[0][0], TR1_METHODS.index(kv[0][1]), kv[0][2], kv[0][3])):
        k = (TR2_TABLE[(proc, met)], tr2_name(m1), proc, d, met)
        b = cell[k]
        if b["value"] != pubv:
            diff_rows.append([proc, tr2_name(m1), d, met, b["value"], pubv, "yes" if (proc, m1, d, met) in applied_keys else "no"])
    C.write_csv(outdir / "tr1_vs_tr2_diff.csv", ["setting", "row_label", "d", "metric", "tr2_printed", "tr1_published", "applied"], diff_rows)
    na = [r for r in diff_rows if r[6] == "no"]
    say("TR1 published vs TR2 printed (d = 2..20, 9 methods, 4 metrics, 3 processes = %d cells): %d differ; %d are applied, %d are NOT applied"
        % (len(pub), len(diff_rows), len(diff_rows) - len(na), len(na)))
    from collections import Counter
    cnt = Counter((r[1], r[2]) for r in na)
    say("  unapplied differences by (method, d): " + "; ".join("%s d=%d: %d" % (m, d, n) for (m, d), n in sorted(cnt.items())))
    (outdir / "corrections_log.txt").write_text(log.getvalue(), encoding="utf-8")


if __name__ == "__main__":
    main()
