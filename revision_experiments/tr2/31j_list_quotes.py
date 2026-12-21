"""31j_list_quotes.py -- list the sentences of the manuscript files that quote a number of Table S2, S3 or S12 (or a figure derived from them).

Usage (python -B -I):
  python 31j_list_quotes.py --out <quoted_numbers.csv> [--main F] [--supp F] [--extra-file F ...] [--baseline-csv F]

Line numbers are read from the files as they are when the script runs (the files change while other agents edit them), so
run it again after any edit.  The output has one row per sentence (a sentence is the run of source lines between two
sentence ends; at most 8 lines).  Columns:
  file, line_start, line_end, table (S2/S3/S12/S2+S3/derived), kind, rule_ids, matched, depends_on, action, sentence
kind
  DIRECT       quotes a printed UNCCD cell (the number itself is found among the printed S2/S3/S12 UNCCD strings)
  DERIVED      a figure computed from cells (ratio, exponent, share, order of magnitude, hours, CV)
  COMPARATIVE  a ranking or comparison that rests on the cells (better than, ahead of, behind)
  SETUP        a statement about how the runs were made (workers, cores, search order) that the rerun changes
  DIAGNOSTIC   a number from the Musk / Speech geometry audits or the wall times in wp5_fulldata_raw.csv (same rerun, not a cell)
  QUALITATIVE  refers to the high-dimensional or runtime results without a number; recheck the wording against the new cells
  UNCHANGED    quotes a cell or figure of a row that is NOT rerun (RK-CCD, LOF, PyOD, baselines); kept so the rewrite does not touch it
  AUTO         found by the token scan only; no curated rule matched (review by hand)
  TABLE        location of the table itself (cells are replaced by 31d_build_tables.py and 31j_apply_highdim.py, not by hand)
Nothing is written but the CSV.  The curated rules are in RULES below; each has the reason it applies.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import importlib
C = importlib.import_module("31_common")

S2, S3, S12 = "tab:runtime_n_full", "tab:runtime_d_full", "tab:highdim"
RUNTIME_WORDS = re.compile(r"second|hour|minute|runtime|run time|wall|\bs\b|slowest|fastest|cost", re.I)
RATE_WORDS = re.compile(r"AUC|TPR|TNR|\bBA\b|balanced accuracy|F_2|F_\{2\}", re.I)
HD_WORDS = re.compile(r"Musk|Speech|Arrhythmia", re.I)

# (rule_id, file key m/s/x, regex on ONE source line, table, kind, depends_on, action)
RULES = [
    # ---------------- main manuscript
    ("M01", "m", r"Every method runs single-threaded except the UN-CCD radius search", "S2+S3", "SETUP",
     "04_wp4_runtime.R header: UN-CCD is now timed with the shared single-core nnccd.radi",
     "rewrite: every method, UN-CCD included, runs single-threaded; the 22-worker statement is obsolete"),
    ("M02", "m", r"which we distribute over 22 worker processes", "S2+S3", "SETUP", "same", "delete with M01"),
    ("M03", "m", r"Each cell averages 10 repetitions, except \$n = 2000\$", "S2", "SETUP",
     "queue: WP4 n=2000 UNCCD cell runs reps=3 with a 36000 s cap per rep", "keep if the n=2000 cell finishes with 3 reps; else say what was run"),
    ("M04", "m", r"Scoring adds less than three percent of runtime", "S2", "DERIVED",
     "mean_t_construct / mean_t_total of the wp4 aggregate (n >= 500, CCD-based rows)", "recompute from the new aggregate (UNCCD rows) and the old RKCCD rows"),
    ("M05", "m", r"UN-CCD searches for the best radius in inverse order when \$d \\geq 10\$", "S2+S3", "SETUP",
     "descend-index fix; the search order itself is unchanged", "keep the wording; the bug is the index, not the order"),
    ("M06", "m", r"it is the slowest at", "S2", "DIRECT", "S2 UNCCD-OOS row, five n", "replace the five numbers with the new S2 UNCCD-OOS cells"),
    ("M07", "m", r"which scale the runtime by \$13\.7\$", "S2", "DERIVED", "ratios of S2 UNCCD-OOS: 500/250, 1000/500, 2000/1000", "recompute the three ratios"),
    ("M08", "m", r"gives \$k = 3\.8\$", "S2", "DERIVED", "k = log2(ratio)", "recompute k"),
    ("M09", "m", r"\$n = 100\$ entry is excluded, because", "S2", "SETUP",
     "the 0.58 s at n=100 was the cost of makeCluster(22); with no workers the reason disappears", "rewrite or delete: decide with the new n=100 cell"),
    ("M10", "m", r"This runs a little steeper than the \$O\(n\^3 \\log n\)\$", "S2", "DERIVED", "k from M08 against the bound exponent about 3.2", "recheck the comparison with the new k"),
    ("M11", "m", r"RK-CCD is about two orders of magnitude cheaper", "S2", "COMPARATIVE", "UN-CCD n=2000 cell against RK-CCD 53.3 s", "recompute the ratio with the new n=2000 UNCCD cell"),
    ("M12", "m", r"where UN-CCD needs more than two and a half hours", "S2", "DERIVED", "S2 UNCCD n=2000 cell / 3600", "recompute (single-core time is the cell value)"),
    ("M13", "m", r"UN-CCD costs about 36 seconds at every dimension", "S3", "DERIVED", "S3 UNCCD row, d = 10..500", "recompute from the new d-grid"),
    ("M14", "m", r"its radius search depends on \$n\$, not on \$d\$", "S3", "COMPARATIVE", "flatness of the S3 UNCCD row", "keep only if the new d-grid is still flat"),
    ("M15", "m", r"LOF grows with \$d\$, but only sublinearly", "S3", "UNCHANGED", "S3 LOF row (not rerun)", "no change"),
    ("M16", "m", r"RK-CCD instead gets \\emph\{cheaper\} as \$d\$ grows, from \$10\.0\$", "S3", "UNCHANGED", "S3 RKCCD row (not rerun)", "no change"),
    ("M17", "m", r"or by parallelization", "S2+S3", "SETUP", "the parallel radius search was removed", "rewrite: parallelization is no longer used by the timed runs"),
    ("M18", "m", r"since the per-point radius search is independent across points", "S2+S3", "SETUP", "same", "rewrite with M17"),
    ("M19", "m", r"OOS is better on Musk and Speech and IOS on Arrhythmia", "S12", "COMPARATIVE", "S12 AUC cells (OOS vs IOS, three data sets)", "recheck after the rerun"),
    ("M20", "m", r"a dense anomalous group reverses the inbound-support ordering on Musk", "S12", "COMPARATIVE", "S12 Musk UNCCD-IOS AUC below 0.5", "recheck after the rerun"),
    ("M21", "m", r"CCD fragmentation makes within-cluster standardization uninformative on Speech", "S12", "DIAGNOSTIC", "Speech CCD (clusters, pairs, zeroed share)", "recheck after the rerun"),
    ("M22", "m", r"RK-CCD gets \\emph\{faster\} as \$d\$ grows", "S3", "UNCHANGED", "S3 RKCCD row (not rerun)", "no change"),
    ("M23", "m", r"UNCCD-OOS ranks well on all three: AUC", "S12", "DIRECT", "S12 UNCCD-OOS AUC (Musk, Speech, Arrhythmia)", "replace the three AUCs; rewrite 'ranks well' if the new values do not support it"),
    ("M24", "m", r"UNCCD-IOS is the better of the two scores on Arrhythmia", "S12", "DIRECT", "S12 Arrhythmia UNCCD-IOS AUC and the iForest / LOF AUCs", "replace 0.728 and recheck 'behind iForest and LOF'"),
    ("M25", "m", r"every covering ball catches just two points|breaks into \$1336\$ clusters", "S12", "DIAGNOSTIC", "Speech CCD (ball sizes, 1336 clusters, 1100 pairs)", "recompute from the new Speech construction"),
    ("M26", "m", r"so their scores are equal and the convention below Equation", "S12", "DIAGNOSTIC", "share of Speech UNCCD-IOS scores zeroed (57%)", "recompute"),
    ("M27", "m", r"On Musk it inverts, with an AUC of", "S12", "DIRECT", "S12 Musk UNCCD-IOS AUC", "replace 0.085 or rewrite if the sign no longer inverts"),
    ("M28", "m", r"OOS held up better on Musk and Speech", "S12", "COMPARATIVE", "S12 AUC (OOS vs IOS)", "recheck"),
    ("M29", "m", r"as it does at \$d = 400\$ on the Speech data", "S12", "DIAGNOSTIC", "Speech CCD", "recheck"),
    ("M30", "m", r"which is what happens on Musk", "S12", "COMPARATIVE", "Musk inversion", "recheck"),
    ("M31", "m", r"The cutoff of \$2\$ was calibrated at much lower dimensions", "S12", "COMPARATIVE", "S12 TPR/TNR/BA/F2 at the fixed cutoff", "recheck against the new fixed-cutoff cells"),
    ("M32", "m", r"RK-CCD cannot be built on any of them", "S12", "UNCHANGED", "RK-CCD absent from S12", "no change"),
    # ---------------- supplement
    ("S01", "s", r"Every method runs in a single thread except the UN-CCD radius search", "S2+S3", "SETUP", "04_wp4_runtime.R header", "rewrite with M01"),
    ("S02", "s", r"which is distributed over 22 worker processes", "S2+S3", "SETUP", "same", "delete with S01"),
    ("S03", "s", r"Every cell averages 10 repetitions, except \$n = 2000\$", "S2", "SETUP", "n=2000 runs reps=3", "as M03"),
    ("S04", "s", r"coefficient of variation stays below \$2\\%\$ at every UN-CCD cell", "S2", "DERIVED", "sd_t_total / mean_t_total of the new aggregate (UNCCD, n >= 500)", "recompute from the new aggregate"),
    ("S05", "s", r"UN-CCD is cheap at \$d = 5\$ only because", "S3", "COMPARATIVE", "S3 UNCCD d=5 cell against d >= 10", "recheck with the new d=5 cell"),
    ("S06", "s", r"we could not run RKCCD-OOS or RKCCD-IOS at \$d = 500\$", "S3", "UNCHANGED", "S3 RKCCD d=500 'n/a'", "no change"),
    ("S07", "s", r"Their first repetition is discarded", "S2+S3", "UNCHANGED",
     "PyOD rows (not rerun): printed values are means over reps >= 2 of wp4_runtime2_pyod_raw.csv (clone only); the tracked aggregate averages all reps",
     "no change to the sentence; the source file for the printed PyOD cells is the untracked raw file"),
    ("S08", "s", r"UNCCD-OOS reaches AUCs of \$0\.736\$ on Musk", "S12", "DIRECT", "S12 UNCCD-OOS AUC Musk and Speech", "replace both AUCs; recheck 'ahead of every established method on Speech'"),
    ("S09", "s", r"Its balanced accuracy at the adopted cutoff is only", "S12", "DIRECT", "S12 UNCCD-OOS BA Musk and Speech", "replace 0.536 and 0.590"),
    ("S10", "s", r"UNCCD-IOS on Musk is the one clear failure", "S12", "COMPARATIVE", "S12 Musk UNCCD-IOS AUC", "recheck"),
    ("S11", "s", r"At an AUC of \$0\.085\$ the score still separates", "S12", "DIRECT", "S12 Musk UNCCD-IOS AUC", "replace"),
    ("S12", "s", r"Their balls are therefore small, with median radius", "S12", "DIAGNOSTIC", "musk_geometry_audit.csv (median radii)", "recompute from the new audit"),
    ("S13", "s", r"the median share of inbound neighbors that are themselves outliers", "S12", "DIAGNOSTIC", "musk_geometry_audit.csv", "recompute"),
    ("S14", "s", r"The median of \$C_I \+ \\rho\$ is", "S12", "DIAGNOSTIC", "musk_geometry_audit.csv", "recompute"),
    ("S15", "s", r"Speech has more dimensions than Musk, yet IOS keeps the right sign", "S12", "COMPARATIVE", "S12 Speech UNCCD-IOS AUC above 0.5", "recheck"),
    ("S16", "s", r"interquartile range of \$16\.27\$", "S12", "DIAGNOSTIC", "Speech covering radii", "recompute"),
    ("S17", "s", r"every one of the \$3686\$ balls catches exactly two points", "S12", "DIAGNOSTIC", "Speech digraph", "recompute"),
    ("S18", "s", r"returns \$1336\$ clusters with a median size", "S12", "DIAGNOSTIC", "Speech clustering", "recompute"),
    ("S19", "s", r"This happens in \$939\$ of the \$1100\$ pairs", "S12", "DIAGNOSTIC", "Speech clustering", "recompute"),
    ("S20", "s", r"Fourteen of the \$61\$ outliers sit in such pairs", "S12", "DIAGNOSTIC", "Speech clustering", "recompute"),
    ("S21", "s", r"IOS takes \$3335\$ distinct values", "S12", "DIAGNOSTIC", "Speech UNCCD-IOS scores", "recompute"),
    ("S22", "s", r"which is also why UNCCD-OOS reaches \$0\.741\$", "S12", "DIRECT", "S12 Speech UNCCD-OOS AUC", "replace"),
    ("S23", "s", r"The per-point radius search dominates: \$53", "S12", "DIAGNOSTIC",
     "source of 53,006 s / 112,968 s NOT established: they are not wall_seconds of the old wp5_fulldata_raw.csv (Musk 158.43 s on a cached radii run, Speech OOS 113,303.22 s); "
     "07b now stores radi_seconds in scores_cache/radi_fixed/<Dataset>_radii.rds and runs the shared single-core search (cores = 1)",
     "rewrite from the new run: say which quantity is reported (radius-search seconds or wall time); the 'on 20 cores' wording is obsolete"),
    ("S24", "s", r"Both scores share a single construction", "S12", "SETUP", "07b runs one construction per data set", "keep"),
    ("S25", "s", r"First, we give the rank-AUC only for methods that return a score", "S12", "UNCHANGED", "S12 'n/a' cells of DBSCAN, MST, ODIN", "no change"),
    ("S26", "s", r"the behavior observed in the high-dimensional experiments", "S12", "QUALITATIVE", "S12", "recheck wording"),
    ("S27", "s", r"that OOS and IOS can behave differently in high-dimensional settings", "S12", "QUALITATIVE", "S12", "recheck wording"),
    ("M33", "m", r"Arrhythmia \(\$452 \\times 274\$\)", "S12", "UNCHANGED", "S12 header cell (n x d), not rerun-dependent", "no change"),
    ("S28", "s", r"The \$?97\$? Musk outliers instead form one tight class", "S12", "UNCHANGED", "S12 header cell (outlier count)", "no change"),
    # ---------------- response letter (outside the two requested files; same numbers)
    ("X01", "x", r"averaged over ten repetitions per cell, except the \$n=2000\$ column", "S2", "SETUP", "n=2000 runs reps=3", "as M03"),
    ("X02", "x", r"Scoring is cheap: once \$n \\geq 500\$", "S2", "DERIVED", "mean_t_construct / mean_t_total", "as M04"),
    ("X03", "x", r"UN-CCD takes \$0\.58\$", "S2", "DIRECT", "S2 UNCCD-OOS row; exponents 3.8 to 4.1 from its ratios", "as M06-M08, M10"),
    ("X04", "x", r"RK-CCD is about two orders of magnitude cheaper", "S2", "COMPARATIVE", "S2 n=2000", "as M11"),
    ("X05", "x", r"RK-CCD gets \\emph\{faster\} as the dimension grows", "S3", "UNCHANGED", "S3 RKCCD row (not rerun)", "no change"),
    ("X06", "x", r"scoring costs under three percent of the total once", "S2", "DERIVED", "as M04", "as M04"),
    ("X07", "x", r"while UN-CCD construction grows empirically like", "S2", "DIRECT", "S2 UNCCD n=2000 (9427 s) and the growth exponents", "as M06-M08"),
    ("X08", "x", r"parallelizing the per-point radius search", "S2+S3", "SETUP", "parallel radius search removed from the timed runs", "as M17"),
    ("X09", "x", r"UNCCD-OOS ranks well on all three, with AUC", "S12", "DIRECT", "S12 UNCCD-OOS AUC", "as M23"),
    ("X10", "x", r"UNCCD-IOS is the better of the two scores on Arrhythmia at", "S12", "DIRECT", "S12 Arrhythmia AUCs", "as M24"),
    ("X11", "x", r"the digraph breaks into 1336 clusters of which 1100", "S12", "DIAGNOSTIC", "Speech CCD", "as M25"),
    ("X12", "x", r"On Musk the ranking inverts, AUC", "S12", "DIRECT", "S12 Musk UNCCD-IOS AUC", "as M27"),
    ("X13", "x", r"At high dimension the two scores do not agree, and neither dominates", "S12", "COMPARATIVE", "S12 AUC (OOS vs IOS)", "recheck"),
    ("M34", "m", r"On Speech it degenerates, and the cause is the construction, not the score", "S12", "QUALITATIVE", "S12 Speech UNCCD-IOS (and the Speech CCD)", "recheck"),
    ("M35", "m", r"This is masking taken to its limit", "S12", "QUALITATIVE", "S12 Musk UNCCD-IOS inversion", "recheck (decision 13: Musk sentences are rewritten)"),
    ("S29", "s", r"So the ranking is useful even where the cutoff brought over from low dimensions is not reliable", "S12", "QUALITATIVE", "S12 AUC against BA", "recheck against the new AUC and BA cells"),
    ("S30", "s", r"Reading the fixed-cutoff columns alone would understate the CCD-based scores", "S12", "QUALITATIVE", "S12 AUC against BA", "recheck"),
    ("S31", "s", r"What breaks IOS here is the shape of the outlying group", "S12", "QUALITATIVE", "S12 Musk and Speech UNCCD-IOS", "recheck"),
    ("S32", "s", r"The condition to watch for is an outlying group that is denser than the regular points", "S12", "QUALITATIVE", "S12 Musk UNCCD-IOS", "recheck"),
]


def read_lines(p):
    return Path(p).read_text(encoding="utf-8").split("\n")


def is_table_body(line):
    s = line.strip()
    return s.endswith("\\\\") or s.endswith("\\\\ \\midrule") or ("&" in s and "\\\\" in s)


def sentence_span(lines, i):
    """Return (start, end) 0-based inclusive, from the first line after the previous sentence end to the line that ends this sentence."""
    end_re = re.compile(r"[.!?]\s*(\\red\{|\})?\s*(%.*)?$|[.!?]\$?\s*(%.*)?$")
    s = i
    for _ in range(8):
        if s == 0:
            break
        prev = lines[s - 1].strip()
        if not prev or prev.startswith(("\\begin", "\\end", "\\section", "\\subsection", "\\paragraph", "\\item", "\\caption", "%")):
            break
        if end_re.search(prev):
            break
        s -= 1
    e = i
    for _ in range(8):
        cur = lines[e].strip()
        if end_re.search(cur) or e + 1 >= len(lines):
            break
        nxt = lines[e + 1].strip()
        if not nxt or nxt.startswith(("\\begin", "\\end", "\\section", "\\paragraph", "\\item")):
            break
        e += 1
    return s, e


def printed_tokens(baseline_csv):
    """{token: set of (table, row, setting, d, n, metric)} over ALL data cells of S2, S3, S12 (tokens of at least 3 characters)."""
    out = {}
    for r in C.read_csv_dicts(baseline_csv):
        if r["kind"] != "data" or r["table_label"] not in (S2, S3, S12):
            continue
        tok = r["value"].replace("$<$", "").replace("\\red{", "").rstrip("}")
        if len(tok) >= 3 and tok != "n/a":
            out.setdefault(tok, set()).add((r["table_label"], r["row_label"], r["setting"], r["d"], r["n"], r["metric"]))
    return out


def find_tables(lines):
    """(label, first line, last line) of the three tables, 0-based, by their \\label."""
    res = {}
    for i, l in enumerate(lines):
        for lab in (S2, S3, S12):
            if "\\label{%s}" % lab in l:
                a = i
                while a > 0 and "\\begin{table}" not in lines[a]:
                    a -= 1
                b = i
                while b + 1 < len(lines) and "\\end{table}" not in lines[b]:
                    b += 1
                res[lab] = (a, b)
    return res


def scan(path, fkey, label, tokens, rules, use_rules=True):
    lines = read_lines(path)
    tables = find_tables(lines)
    skip = set()
    for (a, b) in tables.values():
        skip.update(range(a, b + 1))
    sent = {}          # (start, end) -> dict
    def add(i, rid, table, kind, matched, dep, action):
        a, b = sentence_span(lines, i)
        d = sent.setdefault((a, b), dict(rule_ids=[], tables=set(), kinds=[], matched=[], dep=[], action=[]))
        if rid not in d["rule_ids"]:
            d["rule_ids"].append(rid)
            d["tables"].add(table)
            d["kinds"].append(kind)
            d["dep"].append(dep)
            d["action"].append(action)
        for m in matched:
            if m not in d["matched"]:
                d["matched"].append(m)

    hit_rules = {}
    for i, l in enumerate(lines):
        if i in skip or l.lstrip().startswith("%") or is_table_body(l):
            continue
        if use_rules:
            for (rid, fk, rx, table, kind, dep, action) in rules:
                if fk == fkey and re.search(rx, l):
                    add(i, rid, table, kind, [], dep, action)
                    hit_rules[rid] = hit_rules.get(rid, 0) + 1
    # token scan over whole sentences of lines with a runtime or rate keyword
    for i, l in enumerate(lines):
        if i in skip or l.lstrip().startswith("%") or is_table_body(l):
            continue
        a, b = sentence_span(lines, i)
        text = " ".join(x.strip() for x in lines[a:b + 1])
        runtime_ctx = bool(RUNTIME_WORDS.search(text))
        near = " ".join(x.strip() for x in lines[max(0, a - 6):b + 7])
        rate_ctx = bool(RATE_WORDS.search(text) and HD_WORDS.search(near))
        if not (runtime_ctx or rate_ctx):
            continue
        for tok, cells in tokens.items():
            # the token as a whole number: not preceded / followed by a digit or a dot-digit
            for m in re.finditer(r"(?<![\d.])" + re.escape(tok).replace(r"\{", "{") + r"(?![\d]|\.\d)", l):
                rel = [c for c in cells if (c[0] in (S2, S3) and runtime_ctx) or (c[0] == S12 and rate_ctx)]
                if not rel:
                    continue
                tabs = sorted({c[0] for c in rel})
                tname = "+".join({S2: "S2", S3: "S3", S12: "S12"}[t] for t in tabs)
                add(i, "AUTO", tname, "AUTO", ["%s" % tok], "equals a printed cell (%s)" % "; ".join(sorted("%s %s d=%s n=%s %s" % (c[1], c[2], c[3], c[4], c[5]) for c in rel)[:2]), "review")
    rows = []
    for (a, b), d in sorted(sent.items()):
        kinds = d["kinds"]
        curated = [k for k in kinds if k != "AUTO"]
        kind = "/".join(sorted(set(curated))) if curated else "AUTO"
        # AUTO hits that a curated rule already covers are not shown as a separate rule
        rids = [r for r in d["rule_ids"] if not (r == "AUTO" and curated)]
        deps = [x for r, x in zip(d["rule_ids"], d["dep"]) if r in rids]
        acts = [x for r, x in zip(d["rule_ids"], d["action"]) if r in rids]
        tabs = sorted({x for t in d["tables"] if t for x in t.split("+")})
        rows.append(dict(file=label, line_start=a + 1, line_end=b + 1, table="+".join(tabs) if tabs else "", kind=kind, rule_ids=";".join(rids),
                         matched=";".join(d["matched"]), depends_on=" | ".join(dict.fromkeys(deps)), action=" | ".join(dict.fromkeys(acts)),
                         sentence=" ".join(x.strip() for x in lines[a:b + 1])))
    for lab, (a, b) in sorted(tables.items(), key=lambda kv: kv[1]):
        rows.append(dict(file=label, line_start=a + 1, line_end=b + 1, table={S2: "S2", S3: "S3", S12: "S12"}[lab], kind="TABLE", rule_ids="",
                         matched="", depends_on="UNCCD rows only (decision 5)", action="cells replaced by 31d_build_tables.py (S2, S3) and 31j_apply_highdim.py (S12); text rows untouched",
                         sentence="table %s" % lab))
    rows.sort(key=lambda r: (r["file"], r["line_start"]))
    return rows, hit_rules


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--main", default=str(C.ROOT / "CCDwScores.tex"))
    ap.add_argument("--supp", default=str(C.ROOT / "CCDwScores_Supplement.tex"))
    ap.add_argument("--extra-file", action="append", default=[], help="further file to scan with the token scan only (e.g. Author Response.tex)")
    ap.add_argument("--baseline-csv", default=str(C.BUILD / "printed_values.csv"))
    a = ap.parse_args()
    tokens = printed_tokens(a.baseline_csv)
    rows, unused = [], []
    allhits = {}
    for path, fkey in ((a.main, "m"), (a.supp, "s")):
        r, hits = scan(path, fkey, Path(path).name, tokens, RULES)
        rows += r
        allhits.update(hits)
    for p in a.extra_file:
        r, hits = scan(p, "x", Path(p).name, tokens, RULES)
        allhits.update(hits)
        for x in r:
            if x["kind"] != "TABLE":
                x["action"] = "outside the two requested files; same numbers, update with the rest"
        rows += [x for x in r if x["kind"] != "TABLE"]
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "line_start", "line_end", "table", "kind", "rule_ids", "matched", "depends_on", "action", "sentence"])
        w.writeheader()
        w.writerows(rows)
    import hashlib, time
    srcs = [a.main, a.supp] + list(a.extra_file)
    with open(str(a.out) + ".sources.txt", "w", encoding="utf-8") as fh:
        fh.write("sha256 and size of the files this list was generated from (line numbers are only valid for exactly these files)\n")
        for pth in srcs:
            b = Path(pth).read_bytes()
            fh.write("%s  %d bytes  mtime %s  %s\n" % (hashlib.sha256(b).hexdigest(), len(b), time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(Path(pth).stat().st_mtime)), pth))
        fh.write("baseline printed values: %s\n" % a.baseline_csv)
    missing = [r[0] for r in RULES if r[0] not in allhits]
    kinds = {}
    for r in rows:
        kinds[r["kind"]] = kinds.get(r["kind"], 0) + 1
    print("wrote %d rows to %s" % (len(rows), a.out))
    print("rows by kind: " + ", ".join("%s %d" % kv for kv in sorted(kinds.items())))
    print("curated rules that matched no line (the sentence changed or is gone): %s" % (", ".join(missing) if missing else "none"))
    auto = [r for r in rows if r["kind"] == "AUTO"]
    print("AUTO rows (token scan only, review by hand): %d" % len(auto))
    for r in auto:
        print("   %s %d-%d [%s] %s :: %s" % (r["file"], r["line_start"], r["line_end"], r["table"], r["matched"], r["sentence"][:140]))


if __name__ == "__main__":
    main()
