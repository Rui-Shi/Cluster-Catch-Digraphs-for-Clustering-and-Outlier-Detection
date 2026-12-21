"""c3_build_findings.py -- builds c3_findings.csv and c3_findings.md (item C3) from the check outputs of this folder.

Inputs (all produced by scripts in this folder, plus read-only git):
  PLAN\\build\\tr1_vs_tr2_diff.csv          the 140 cells where TR1's published value differs from TR2's printed value (80 with applied = no)
  c3_tr1_history.csv                       the same cells at five TR1 commits (c3_tr1_history.py)
  c3_baseline_html_compare.csv             baseline drivers REF vs OLD2024, html means, TR2 printed, TR1 final (c3_baseline_html_compare.py)
  c3_mccd_logs_compare.csv                 U-/SU-/UN-/SUN-MCCD: original SLURM logs and TR1 rerun CSVs (c3_mccd_logs.py)
  c3_workbook_compare.csv                  TR2 printed vs the 2024 results workbook, differing cells only (c3_workbook_compare.py)
  logs\\rep_*.log                           unchanged REF drivers re-run here (c3_run_driver.R), single process
Group texts (cause, sources, recommendation) are written below; every number in the evidence column is computed from the inputs.
Usage: python -B -I c3_build_findings.py
"""
import csv
import re
import subprocess
from collections import Counter
from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
from pathlib import Path

PLAN = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit\rerun_plan")
HERE = PLAN / "work" / "c3"
TR1M = Path(r"G:\Submissions\TR1\TR1_Neurocomputing_final")
OUT_CSV, OUT_MD = HERE / "c3_findings.csv", HERE / "c3_findings.md"


def rd(p):
    return list(csv.DictReader(open(p, encoding="utf-8")))


def hu(x):
    return Decimal(repr(round(float(x), 12))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)


def ba_conv(tpr, tnr):
    return str(((Decimal(tpr) + Decimal(tnr)) / 2).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def git_subject(h):
    return subprocess.run(["git", "log", "--format=%h %ad %s", "--date=short", "-1", h], cwd=str(TR1M), capture_output=True).stdout.decode("utf-8").strip()


DIFF = rd(PLAN / "build" / "tr1_vs_tr2_diff.csv")
HIST = {(r["setting"], r["row_label"], int(r["d"]), r["metric"]): r for r in rd(HERE / "c3_tr1_history.csv")}
HTML = {(r["method"], r["setting"], int(r["d"])): r for r in rd(HERE / "c3_baseline_html_compare.csv")}
MCCD = {(r["setting"], r["row_label"], int(r["d"]), r["metric"]): r for r in rd(HERE / "c3_mccd_logs_compare.csv")}
WBDIFF = {(r["setting"], r["row_label"], int(r["d"]), r["metric"]) for r in rd(HERE / "c3_workbook_compare.csv")}
CELLS80 = {(r["setting"], r["row_label"], int(r["d"]), r["metric"]): r for r in DIFF if r["applied"] == "no"}
assert len(CELLS80) == 80, len(CELLS80)

# ---- re-runs of unchanged REF drivers (this folder, single process) against the html means
REPRO = []
for lg in sorted((HERE / "logs").glob("rep_*.log")):
    last = [ln for ln in lg.read_text(encoding="utf-8", errors="replace").splitlines() if ln.startswith("driver ")]
    if not last:
        continue
    m = re.search(r"Algo_Compare_OutlierDetection/([^/]+)/Simulation/Complex_Clusters/([^/]+)/(\d+)d_clx_cls\.R: (\d+) replicates; means TPR (\S+) TNR (\S+) BA (\S+) F2 (\S+);", last[-1])
    meth, proc, d, n, tpr, tnr, ba, f2 = m.groups()
    proc = "Mixed" if proc == "Mix" else proc
    h = HTML[(meth, proc, int(d))]
    diffs = [abs(float(a) - float(h["html_" + k])) for a, k in ((tpr, "TPR"), (tnr, "TNR"), (ba, "BA"), (f2, "F2"))]
    REPRO.append((meth, proc, int(d), int(n), max(diffs), lg.name))


def repro_text(meth, proc):
    t = ["%s %s d=%d: %d replicates, max |re-run - html mean| = %.1e (%s)" % (a, b, c, n, e, f) for a, b, c, n, e, f in REPRO if a == meth and b == proc]
    return "; ".join(t)


def cells_of(method, setting, flt=lambda d, m: True):
    return sorted([k for k in CELLS80 if k[1] == method and k[0] == setting and flt(k[2], k[3])], key=lambda k: (k[2], ["TPR", "TNR", "BA", "F2"].index(k[3])))


def src_value(key):
    """value the original run output gives for this cell (half-up): MCCD rows from the original SLURM log, others from the html mean line"""
    s, lab, d, met = key
    if key in MCCD:
        return MCCD[key]["log_halfup"]
    h = HTML.get((lab, s, d))
    if not h:
        return ""
    if met == "BA":
        return ba_conv(h["html_halfup_TPR"], h["html_halfup_TNR"])
    return h["html_halfup_" + met]


def tally(keys):
    n = len(keys)
    tr2_ok = sum(CELLS80[k]["tr2_printed"] == src_value(k) for k in keys)
    tr1_ok = sum(CELLS80[k]["tr1_published"] == src_value(k) for k in keys)
    wb_ok = sum(k not in WBDIFF for k in keys)
    return n, tr2_ok, tr1_ok, wb_ok


def first_commit(keys):
    return dict(Counter(HIST[k]["first_commit_with_final_value"] for k in keys))


def cell_list(keys, with_src=True):
    out = []
    for k in keys:
        r = CELLS80[k]
        out.append("d=%d %s TR2 %s / TR1 %s%s" % (k[2], k[3], r["tr2_printed"], r["tr1_published"], (" / source %s" % src_value(k)) if with_src else ""))
    return "; ".join(out)


SUBJ = {h: git_subject(h) for h in ("946a59b", "1908bf1", "cfe69ef", "bf29afb")}
TR1_TABLE = {"Matern": "SM-tab:Matern_Result1/2", "Thomas": "SM-tab:Thomas_Result1/2", "Mixed": "SM-tab:Matern-Thomas_Result1/2"}
SHEET = {"Matern": "Matern", "Thomas": "Thomas", "Mixed": "Mix"}
SLURMDIR = {"U-MCCDs": "RU-MCCDs", "SU-MCCDs": "SU-MCCDs", "UN-MCCDs": "UN-MCCDs", "SUN-MCCDs": "SUN-MCCDs"}
WBROW = {"U-MCCDs": "M-CCDs", "SU-MCCDs": "M-FCCDs", "UN-MCCDs": "M-NNCCDs", "SUN-MCCDs": "M-FNNCCDs"}
BASE = "simulations/outlier_detection/"
HTMLDIR = BASE + "Algo_Compare_OutlierDetection/%s/Simulation/Complex_Clusters/%s/%dd_clx_cls.html"
WB = "G:/code_working_folder/Simulation_Results/Simulation_Results.xlsx"
GROUPS = []


def add(gid, method, setting, flt, same, tr2_src, tr1_src, cause, rec, extra=""):
    keys = cells_of(method, setting, flt)
    GROUPS.append(dict(gid=gid, method=method, setting=setting, keys=keys, same=same, tr2_src=tr2_src, tr1_src=tr1_src, cause=cause, rec=rec, extra=extra))


# ---------------- SU / SUN d = 5
for meth, famdir, nrep_note in (("SU-MCCDs", "SU-MCCDs", "SU-MCCD d=5: 100 replicates"), ("SUN-MCCDs", "SUN-MCCDs", "SUN-MCCD d=5: 1000 replicates")):
    for proc in ("Matern", "Thomas", "Mixed"):
        keys = cells_of(meth, proc, lambda d, m: d == 5)
        logf = MCCD[keys[0]]["log_file"]
        csvf = MCCD[keys[0]]["tr1_rerun_csv"]
        nrep = MCCD[keys[0]]["tr1_rerun_n"]
        smin = MCCD[keys[0]]["tr1_rerun_smin"]
        t_eq = sum(MCCD[k]["tr1_published_vs_rerun"] == "equal" for k in keys)
        s5 = [r for r in rd(PLAN / "wt_rerun" / "revision_experiments" / "tr1" / "section5_cells.csv") if r["unit"] == "1" and r["setting"] == proc and r["d"] == "5" and r["method"] == meth.replace("MCCDs", "MCCD") and r["metric"] == "F2"][0]
        blk = Counter()
        for rr in rd(PLAN / "wt_main" / csvf):
            blk[(rr["block"], rr["smin"])] += 1
        blk_txt = ", ".join("block %s smin %s: %d rows" % (b, s, n) for (b, s), n in sorted(blk.items()))
        add("%s_%s_d5" % (meth, proc), meth, proc, lambda d, m: d == 5, "partly",
            "Workbook %s sheet '%s' row %s (hand-entered; = printed in all cells). Original cluster run, SLURM log %s (1000 replicates; log value half-up = printed in all 4 cells). Shipped driver %s/Simulation/Complex_Clusters/%s/5d_clx_cls.R has min.cls = 0; TR1's S_min audit (TR1_Neurocomputing_resubmit/SMIN_SIMULATION_AUDIT.md, code at commit 1d2fed3, row '%s Neyman-Scott 5') also lists S_min 0 for the shipped d=5 drivers and half the contamination at d = 2, 3." % (WB, SHEET[proc], WBROW[meth], logf, famdir, "Mix" if proc == "Mixed" else proc, meth.replace("MCCDs", "MCCD")),
            "TR1 SupplementaryMaterial.tex table %s (commit %s). Source class %s in revision_experiments/tr1/section5_cells.csv: %s; rows of the rerun CSV: %s (%s replicates, S_min %s); recomputed here with the half-up rule the CSV equals the published value in %d of %d cells. Command recorded there: %s" % (TR1_TABLE[proc], "1908bf1", s5["source_class"], csvf, blk_txt, nrep, smin, t_eq, len(keys), s5["command"]),
            "Same data generator, seed 1234, n and d. The two sets of numbers differ in three things at once: S_min (0 in the 2024-25 cluster run and the shipped driver, 0.05 in TR1's rerun, which TR1 ran with --smin-rule=half after its S_min audit), the code version (2024-25 SLURM jobs vs the current repository code at TR1's rerun) and, for SU-MCCD, the replicate count (1000 vs 100). The repository holds no current-code S_min = 0 rerun at d=5 (every rerun CSV at d=5 has smin 0.05), so attributing the whole gap to S_min is an inference, not a measured effect. TR1 changed these cells in commit %s ('%s') to follow its stated rule (S_min = half the contamination at d < 10, 0.05 in the Neyman-Scott experiments: TR1 CCD_OutlierDetection_Neurocomputing.tex l.858; Supplement table SM-tab:settings). TR1 text itself says SU-MCCD shows gains over U-MCCD except in the Neyman-Scott experiments at d=5 (same l.858-860). TR2's printed S_min differs across d for these rows (d=2,3 drivers use max(0.04, cont/2), d=5 and d>=10 use 0); TR2 text states S_min only for the two IOSs (S_min = 0.04, main text l.999-1001), not for the MCCD rows." % ("1908bf1", SUBJ["1908bf1"].split(" ", 2)[2]),
            "TR1 rerun value (default) -- TR2 l.984 says it repeats the three Neyman-Scott processes of the previous work and compares against the same methods used there, and gives no S_min for the MCCD rows, so the setting as the paper describes it is TR1's. Departing from that (keeping the 2024-25 S_min = 0 runs) is the user's decision; the d=5 rows would then have to be labelled S_min = 0. SU d=5 has only 100 TR1 replicates (not rerun at 1000 here).")

# ---------------- E1 corrections (TR1 audit: 13 cells set to run output, DBSCAN d=3) plus the one more cell found here
add("SUN-MCCDs_Matern_d2", "SUN-MCCDs", "Matern", lambda d, m: d == 2, "yes",
    "Workbook sheet 'Matern' row M-FNNCCDs d=2 (TPR 0.952; BA derived 0.950). Original SLURM log %s gives TPR %s (half-up), i.e. the printed value is the truncation." % (MCCD[("Matern", "SUN-MCCDs", 2, "TPR")]["log_file"], MCCD[("Matern", "SUN-MCCDs", 2, "TPR")]["log_halfup"]),
    "TR1 SupplementaryMaterial.tex SM-tab:Matern_Result1/2; value set to the run output in commit cfe69ef ('%s'); TR1@946a59b still equalled TR2's printed value." % SUBJ["cfe69ef"].split(" ", 2)[2],
    "Truncation instead of rounding when the workbook was filled by hand (TR1 audit issue E1: 9 of the 13 cells were truncated, 4 transcribed wrongly); BA is the average of the printed TPR and TNR, so it follows TPR. Same experiment: the printed TR2 value is the truncated run output.",
    "TR1 value -- half-up of the original SLURM log.")
add("U-MCCDs_Thomas_d2", "U-MCCDs", "Thomas", lambda d, m: True, "yes",
    "Workbook sheet 'Thomas' row M-CCDs d=2 TPR 0.924; original SLURM log %s gives %s (half-up)." % (MCCD[("Thomas", "U-MCCDs", 2, "TPR")]["log_file"], MCCD[("Thomas", "U-MCCDs", 2, "TPR")]["log_halfup"]),
    "TR1 SupplementaryMaterial.tex SM-tab:Thomas_Result1; value set to run output in commit cfe69ef (TR1@946a59b equalled TR2).",
    "Truncation instead of rounding (TR1 audit E1).", "TR1 value -- half-up of the original SLURM log.")
add("UN-MCCDs_Thomas_d5", "UN-MCCDs", "Thomas", lambda d, m: True, "yes",
    "Workbook sheet 'Thomas' row M-NNCCDs d=5 F2 0.756; original SLURM log %s gives F2 %s (half-up)." % (MCCD[("Thomas", "UN-MCCDs", 5, "F2")]["log_file"], MCCD[("Thomas", "UN-MCCDs", 5, "F2")]["log_halfup"]),
    "TR1 SupplementaryMaterial.tex SM-tab:Thomas_Result2; value set to run output in commit cfe69ef (TR1@946a59b equalled TR2).",
    "Transcription error in the workbook (0.756 for 0.766), not a rounding rule (TR1 audit E1, 'transcription errors').", "TR1 value -- half-up of the original SLURM log.")
for meth in ("LOF", "DBSCAN", "iForest"):
    for proc in ("Matern", "Thomas", "Mixed"):
        if cells_of(meth, proc):
            ks = cells_of(meth, proc)
            add("%s_%s" % (meth, proc), meth, proc, lambda d, m: True, "yes",
                "Workbook sheet '%s' row %s (printed = workbook). Driver %s html mean line gives the value in the evidence column (REF and OLD2024 html identical, same md5/means)." % (SHEET[proc], {"LOF": "LOF", "DBSCAN": "DBSCAN", "iForest": "ISO"}[meth], HTMLDIR % ({"LOF": "LOF", "DBSCAN": "DBSCAN", "iForest": "Isolation Forest"}[meth], "Mix" if proc == "Mixed" else proc, ks[0][2])),
                "TR1 SupplementaryMaterial.tex %s; value set to the run output in commit cfe69ef ('%s'); TR1@946a59b equalled TR2." % (TR1_TABLE[proc], SUBJ["cfe69ef"].split(" ", 2)[2]),
                "Truncation instead of rounding (LOF TPR 0.9998 -> 0.999, Thomas d=10 TNR) or transcription error in the workbook (DBSCAN Thomas d=2 F2 0.740 for 0.755) (TR1 audit E1); BA/F2 otherwise unchanged. Same driver and data, so same experiment.",
                "TR1 value -- half-up of the html mean line.")
# DBSCAN d=3 is handled by decision 4 and is not among the 80

# ---------------- ODIN Matern d=2
add("ODIN_Matern_d2", "ODIN", "Matern", lambda d, m: True, "yes",
    "Workbook sheet 'Matern' row ODIN d=2 (TPR 0.912, TNR 0.937, BA 0.925 = average of those; F2 0.783 equals the html). Not reproducible from the driver output.",
    "TR1 SupplementaryMaterial.tex SM-tab:Matern_Result1/2: equals the html mean line of REF %s and was the value from commit 946a59b onward (TR1@946a59b already differed from TR2)." % (HTMLDIR % ("ODIN", "Matern", 2)),
    "Workbook TPR/TNR cells for this one entry do not equal the run output (html TPR 0.91092, TNR 0.96215, BA 0.93654, F2 0.78325); the TR2 TNR 0.937 equals the html BA (0.93654 -> 0.937), which suggests a slip between adjacent cells, but this is a guess; BA 0.925 is derived from the wrong TPR/TNR. The unchanged driver re-run here reproduces the html means. " + "", "TR1 value -- html mean line, reproduced by re-run.", extra=repro_text("ODIN", "Matern"))
# ---------------- MST (split by dimnames exposure: d <= 5 data sets can carry dimnames, d >= 10 essentially none)
DIMEFF = rd(HERE / "c3_mst_dimnames_effect.csv") if (HERE / "c3_mst_dimnames_effect.csv").exists() else []
DIMN = {(r["setting"], int(r["d"])): r for r in DIMEFF}


def dim_text(proc, ds):
    out = []
    for d in ds:
        r = DIMN.get((proc, d))
        if r:
            out.append("d=%d: %s of %s data sets carry dimnames" % (d, r["data_sets_with_dimnames"], r["of"]) + ((", html F2 %.3f vs defect-free F2 %.3f" % (float(r["html_F2"]), float(r["clean_F2"]))) if r["clean_F2"] != "" else ""))
    return "; ".join(out)


for proc in ("Thomas", "Mixed"):
    for tag, flt, ds in (("d<=5", lambda d, m: d <= 5, (2, 3, 5)), ("d>=10", lambda d, m: d >= 10, (10, 20))):
        low = tag == "d<=5"
        add("MST_%s_%s" % (proc, tag.replace("<=", "le").replace(">=", "ge")), "MST", proc, flt, "no",
            "Workbook sheet '%s' row MST, all d (= printed in all cells, also d=50, 100). No text file in OLD2024 (including Code_Working_Folder_4Box) or the clone has a TPR/success-rate line equal to the workbook TPR at d=2, 3, 5 (%s, to within rounding; ripgrep over all text files); OLD2024 MST folders hold no .RData/.rds/.rda. Generating run and setting: Unknown." % (SHEET[proc], ", ".join(CELLS80[(proc, "MST", d, "TPR")]["tr2_printed"] for d in (2, 3, 5))),
            "TR1 SupplementaryMaterial.tex %s; values are the html mean lines of the MST drivers (%s ...); TR1 used these html values from the JMLR V0 version onward (TR1@946a59b already differed from TR2 in %d of the %d cells of this group)." % (TR1_TABLE[proc], HTMLDIR % ("MST", "Mix" if proc == "Mixed" else proc, 2), sum(HIST[k]["tr1@946a59b_equals_tr2_printed"] == "no" for k in cells_of("MST", proc, flt)), len(cells_of("MST", proc, flt))),
            "The workbook's MST rows for Thomas and Mix are not the output of the shipped MST driver (the Matern MST rows are: no Matern MST cell differs from the html). The shipped drivers (cont = 0.04, threshold Ratio[d] = 1.7,1.7,1.4,1.2,1.1,1.05,1.05 for d = 2,3,5,10,20,50,100; MST_Outlier.R): the unchanged drivers re-run here for the cells named in the evidence column (MST Thomas d=2, 5; MST Mixed d=5) reproduce the html means to 15 digits; the other MST cells were not re-run. TR2 Supplement l.596 ('threshold of 1.2 ... clusters smaller than 2%') describes neither the drivers nor the workbook. Not reproduced by any MST setting tried here (cont 0.02-0.05, threshold 1.2-2.0 at d=2,3,5; indicative only). "
            + ("Mixed d=5 F2 is also one of the TR1 audit E1 cells (0.535 -> 0.552). " if (proc == "Mixed" and low) else "")
            + ("DEFECT in the html values at d <= 5: MST_Outlier.R mis-identifies adjacent edges when the data matrix carries duplicated row names, which the drivers' rbind(cls1, cls2, cls3, outlier) produces in some data sets (logs/dimnames_mechanism.log). " + dim_text(proc, ds) + ". " if low else "No dimnames defect expected here: " + dim_text(proc, ds) + " (d >= 50: see c3_mst_dimnames_effect.csv for the counts obtained)."),
            ("DECISION: html/TR1 value (reproducible, includes the dimnames defect) or defect-free value (c3_mst_dimnames_effect.csv, 1000 replicates, same stream) -- the html/TR1 value is what TR1 published and what the shipped driver gives; the defect-free value is what the MST algorithm as described gives. Choosing the defect-free value also changes TR1's published MST cells and the Matern MST rows (d=2, 3, 5), outside this item's 80 cells." if low else "TR1 value -- html mean line, reproducible with the shipped driver; the dimnames defect does not act here. The 8 cells at d=50, 100 (both processes, counted over the two groups) are not in TR1's tables; their html values are in the evidence column."),
            extra=repro_text("MST", proc))

# ---------------- per-cell classification of TR2's printed value against the raw source value (computed, not typed)
def raw_value(key):
    s, lab, d, met = key
    if key in MCCD and met != "BA":
        return float(MCCD[key]["log_value_raw"])
    h = HTML.get((lab, s, d))
    return float(h["html_" + met]) if h and met != "BA" else None


def classify(key):
    raw = raw_value(key)
    tr2 = CELLS80[key]["tr2_printed"]
    if raw is None:
        return "BA = average of the printed TPR and TNR of the same cell group"
    up, dn = str(hu(raw)), str(Decimal(repr(round(raw, 12))).quantize(Decimal("0.001"), rounding=ROUND_DOWN))
    if tr2 == up:
        return "equals half-up"
    if tr2 == dn:
        return "truncation of %.5f (half-up %s)" % (raw, up)
    return "neither half-up nor truncation of %.5f (half-up %s, TR2 %s)" % (raw, up, tr2)


E1_GIDS = ("SUN-MCCDs_Matern_d2", "U-MCCDs_Thomas_d2", "UN-MCCDs_Thomas_d5", "LOF_Matern", "LOF_Thomas", "DBSCAN_Thomas", "DBSCAN_Mixed", "iForest_Mixed", "ODIN_Matern_d2")
for g in GROUPS:
    if g["gid"] in E1_GIDS:
        g["cause"] = (("TR1 already had the run output in 946a59b (no E1 correction needed). " if g["gid"] == "ODIN_Matern_d2" else "Cells set to the run output by TR1 in cfe69ef (TR1 audit issue E1). ") + "Same driver and data. Printed TR2 value against the raw run output: "
                      + "; ".join("d=%d %s: %s" % (k[2], k[3], classify(k)) for k in g["keys"]) + ".")
        if g["gid"] == "ODIN_Matern_d2":
            g["cause"] += " The TR2 TNR 0.937 equals the html BA (0.93654 -> 0.937), which suggests a slip between adjacent workbook cells, but this is a guess; BA 0.925 is the average of the printed TPR and TNR."
n_cfe = [k for k in CELLS80 if HIST[k]["first_commit_with_final_value"] == "cfe69ef"]
CFE_NOTE = "%d of the 80 cells first take TR1's final value in cfe69ef (commit message: 'thirteen cells'); BA cells among them: %d (a BA cell follows its changed TPR/TNR), leaving %d independent cells." % (len(n_cfe), sum(k[3] == "BA" for k in n_cfe), sum(k[3] != "BA" for k in n_cfe))

# ---------------- check the partition
used = [k for g in GROUPS for k in g["keys"]]
assert len(used) == len(set(used)) == 80, (len(used), len(set(used)), sorted(set(CELLS80) - set(used)))

# ---------------- evidence and CSV
unk_notes = {}


def evidence(g):
    keys = g["keys"]
    n, a2, a1, aw = tally(keys)
    parts = ["%d cells; TR2 printed == source value in %d, TR1 published == source value in %d; TR2 printed == workbook in %d" % (n, a2, a1, aw)]
    fc = first_commit(keys)
    parts.append("first TR1 commit with the final value: " + ", ".join("%s x%d" % kv for kv in sorted(fc.items())))
    if g["gid"].startswith(("SU-MCCDs", "SUN-MCCDs_Matern_d2")) or "d5" in g["gid"]:
        pass
    if g["method"] in ("SU-MCCDs", "SUN-MCCDs") and g["gid"].endswith("_d5"):
        sm = {MCCD[k]["tr1_rerun_smin"] for k in keys}
        nr = {MCCD[k]["tr1_rerun_n"] for k in keys}
        parts.append("TR1 rerun csv smin=%s n=%s; original log file %s" % ("/".join(sorted(sm)), "/".join(sorted(nr)), MCCD[keys[0]]["log_file"]))
    if g["method"] == "MST":
        base = [k for k in keys]
        mx = max(abs(float(CELLS80[k]["tr2_printed"]) - float(CELLS80[k]["tr1_published"])) for k in base)
        parts.append("max |TR2 - TR1| over these cells = %.3f" % mx)
        ext = []
        for d in ((50, 100) if g["gid"].endswith("ge") else ()):
            h = HTML.get(("MST", g["setting"], d))
            if h:
                ext.append("d=%d html TPR %s TNR %s F2 %s vs TR2 %s/%s/%s" % (d, h["html_halfup_TPR"], h["html_halfup_TNR"], h["html_halfup_F2"], h["tr2_TPR"], h["tr2_TNR"], h["tr2_F2"]))
        if ext:
            parts.append("outside TR1's tables: " + "; ".join(ext))
    if g["extra"] and g["extra"] != "TR1 value -- half-up of the original SLURM log.":
        parts.append("re-run of the unchanged driver here: " + g["extra"])
    if len(keys) <= 12:
        parts.append("cells: " + cell_list(keys))
    return " | ".join(parts)


rows = []
for g in GROUPS:
    ks = g["keys"]
    rows.append(dict(group=g["gid"], method=g["method"], setting=g["setting"], n_cells=len(ks),
                     cells=" ".join("d%d:%s" % (k[2], k[3]) for k in ks),
                     same_experiment=g["same"], tr2_source=g["tr2_src"], tr1_source=g["tr1_src"], cause=g["cause"],
                     recommended_value_source=g["rec"], evidence=evidence(g)))
cols = ["group", "method", "setting", "n_cells", "cells", "same_experiment", "tr2_source", "tr1_source", "cause", "recommended_value_source", "evidence"]
with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print("wrote", OUT_CSV, len(rows), "rows,", sum(int(r["n_cells"]) for r in rows), "cells")

# ---------------- MD, generated from the CSV
rows = rd(OUT_CSV)
tot = Counter()
for r in rows:
    tot[r["same_experiment"]] += int(r["n_cells"])
mccd_all = [r for r in MCCD.values()]
n_ext = 4 * sum(1 for (m, s, d) in HTML if m == "MST" and s in ("Thomas", "Mixed") and d in (50, 100))
n_mst = sum(int(r["n_cells"]) for r in rows if r["method"] == "MST")
mapped_ok = sum(r["tr2_vs_log"] in ("equal", "truncation") for r in mccd_all)
md = []
md.append("# C3: why 80 random-cluster cells differ between TR1 and TR2 (generated by c3_build_findings.py from c3_findings.csv)\n")
md.append("## Unknown or unverified (read first)\n")
md.append("- Generating run of the workbook MST Thomas and Mixed rows (%d TR2 cells, d = 2..100): Unknown. No text file in OLD2024 (including Code_Working_Folder_4Box) or in the clone has a TPR or success-rate line equal to the workbook TPR of Thomas d=2, 3, 5 (0.405, 0.336, 0.587) or Mixed d=2, 3, 5 (0.443, 0.382, 0.576), to within rounding (ripgrep over all text files); OLD2024 MST folders hold no .RData/.rds/.rda; the clone holds only real-data score caches (.rds) for MST. Grids of MST settings (cont 0.02-0.05, threshold 1.2-2.0, 150-200 replicates, d = 2, 3, 5, logs in logs/mst_thomas_*_faithful*.log) did not reproduce the workbook at all three d with one setting; they are indicative only (sampling error about 0.02 in TPR)." % (n_mst + n_ext))
md.append("- MST at d <= 5: the html values (= TR1's published values, and TR2's Matern MST rows) come from a driver whose MST_Outlier.R mis-identifies adjacent edges for the data sets that carry dimnames (table below). Which MST value the paper should show at d <= 5 is open; the defect-free values are computed here but not adopted anywhere. Whether the same dimnames reach and affect the other methods (LOF, DBSCAN, ODIN, iForest, the CCD-based ones) was not tested.")
md.append("- Why the workbook ODIN Matern d=2 TPR/TNR cells hold 0.912/0.937 instead of 0.911/0.962: Unknown. TNR 0.937 equals the html BA; this is a guess.")
md.append("- That the d=5 SU/SUN-MCCD SLURM jobs ran a driver with min.cls = 0: inferred (the REF driver text says min.cls = 0 and the log values equal the printed values; the job script at run time was not captured).")
md.append("- The k-th SLURM log of a driver family is taken to be the k-th d (2, 3, 5, 10, 20, ...): checked by value only (%d of %d MCCD cells at d <= 20 have a printed value equal to the log value or its truncation)." % (mapped_ok, len(mccd_all)))
md.append("- SU-MCCD d=5 with S_min = 0.05 at 1000 replicates: not run (TR1's rerun has 100 replicates; no run was started here because the queue is using the machine).")
md.append("- Reconciliation with the TR1 commit message: " + CFE_NOTE)
md.append("- No change was made to any manuscript, supplement or code file. Which value to print is a decision for the user (see Decisions).\n")
md.append("## Result by group\n")
md.append("| group | cells | same experiment | recommended value source |")
md.append("|---|---|---|---|")
for r in rows:
    md.append("| %s | %s | %s | %s |" % (r["group"], r["n_cells"], r["same_experiment"], r["recommended_value_source"].split(" -- ")[0].replace("|", "/")))
md.append("")
md.append("Cells by same_experiment: " + ", ".join("%s = %d" % kv for kv in sorted(tot.items())) + " (total %d)\n" % sum(tot.values()))
md.append("TR1 commits referred to (git log of %s): " % TR1M)
for h in ("946a59b", "1908bf1", "cfe69ef", "bf29afb"):
    md.append("- %s" % SUBJ[h])
md.append("")
ranks_rows = rd(HERE / "c3_rank_effect.csv")
nA = sum(r["scenario"] == "A" for r in ranks_rows)
nB = sum(r["scenario"] == "B" for r in ranks_rows)
tB = sum(r["scenario"] == "B" and r["top3_membership_changes"] == "yes" for r in ranks_rows)
tA = sum(r["scenario"] == "A" and r["top3_membership_changes"] == "yes" for r in ranks_rows)
md.append("## Decisions for the user\n")
md.append("1. E1 cells and ODIN Matern d=2 (%d cells, same experiment, TR2 holds a truncated, mistyped or stale workbook entry): adopt TR1's value. Evidence is direct: the TR1 value equals the half-up of the original log or html mean line." % tot["yes"])
md.append("2. MST Thomas and Mixed (%d cells in the 80, plus %d cells at d = 50, 100 that TR1 does not print): TR2's printed numbers cannot be reproduced; the shipped drivers give TR1's html values. For d >= 10 adopt the html (= TR1's) values. For d <= 5 the html values include the dimnames defect (section below): choose html/TR1 (reproducible, as published by TR1) or the defect-free values (algorithm as described; also changes TR1's published cells and the Matern MST rows at d = 2, 3, 5). Either way the Supplement sentence at l.596 (MST threshold 1.2, clusters below 2%%) needs the simulation settings (cont 0.04, thresholds 1.7, 1.7, 1.4, 1.2, 1.1, 1.05, 1.05 for d = 2, 3, 5, 10, 20, 50, 100)." % (n_mst, n_ext))
md.append("3. SU-MCCD and SUN-MCCD at d=5 (%d cells): choose between TR1's S_min = 0.05 reruns (TR1's rule; SU has 100 replicates) and the original S_min = 0 runs (matches the shipped d=5 drivers). The two are different method settings, not a correction." % tot["partly"])
top3 = sorted("%s d=%s %s %s->%s" % (r["setting"], r["d"], r["method"], r["recomputed_rank_now"], r["rank_after_replacement"]) for r in ranks_rows if r["scenario"] == "B" and r["top3_membership_changes"] == "yes")
md.append("4. Effect on the printed F2 ranking table (main text Table 1), from c3_rank_effect.py (the recomputation reproduces all printed ranks, 273 of 273). Replacing the cells of items 1 and 2 moves %d rank cells and changes the top-3 membership in %d of them; adding item 3 moves %d rank cells and changes the top-3 membership in %d cells (%s). The six Supplement grids (S6-S11) and the sentences quoting them change with the same cells.\n" % (nA, tA, nB, tB, "; ".join(top3)))
md.append("## MST dimnames defect (found while looking for the workbook's MST setting)\n")
md.append("MST_Outlier.R builds the graph from as.matrix(dist(data)). When the data matrix has row names, igraph stores them as vertex names and ends() returns names instead of indices. The shipped drivers build the data with rbind(cls1, cls2, cls3, outlier); when a component is a single row (a plain vector) its symbol becomes a row name and every other row gets the empty name. Replicate 2 of the Thomas d=5 stream (logs/dimnames_mechanism.log): with the driver's dimnames the graph has 2 distinct vertex names for 259 vertices and edge 1 has the end points ('', ''); the adjacent-edge test then counts 2 edges instead of 4 and the call returns 23 zero labels; the same numbers after unname() give 45. Data sets carrying dimnames and the effect on the 1000-replicate means (c3_mst_dimnames_table.py; 'clean' = dimnames dropped, same stream and settings):\n")
md.append("| process | d | data sets with dimnames (of 1000) | html TPR / TNR / F2 | defect-free TPR / TNR / F2 | defect-free minus html F2 | TR2 printed F2 | TR1 printed F2 |")
md.append("|---|---|---|---|---|---|---|---|")
for r in DIMEFF:
    cl = ("%.3f / %.3f / %.3f" % (float(r["clean_TPR"]), float(r["clean_TNR"]), float(r["clean_F2"]))) if r["clean_F2"] != "" else "not run"
    md.append("| %s | %s | %s | %.3f / %.3f / %.3f | %s | %s | %s | %s |" % (r["setting"], r["d"], r["data_sets_with_dimnames"], float(r["html_TPR"]), float(r["html_TNR"]), float(r["html_F2"]), cl, r["clean_minus_html_F2"] or "", r["tr2_printed_F2"], r["tr1_printed_F2"]))
md.append("")
md.append("Not counted: Thomas d=100, Mixed d=50, 100 (generation too slow here). The defect does not explain the workbook values (at d >= 10 at most 2 of 1000 data sets carry dimnames, yet the workbook differs from the html there, e.g. Thomas d=20 F2 0.623 vs 0.582). Cause inside the CCD-based and other methods' code paths: not examined.\n")
md.append("## Details\n")
for r in rows:
    md.append("### %s (%s cells: %s)\n" % (r["group"], r["n_cells"], r["cells"]))
    for k in ("same_experiment", "tr2_source", "tr1_source", "cause", "recommended_value_source", "evidence"):
        md.append("- **%s**: %s" % (k, r[k]))
    md.append("")
OUT_MD.write_text("\n".join(md), encoding="utf-8")
print("wrote", OUT_MD)
print("same_experiment cells:", dict(tot))
print("repro:", REPRO)
