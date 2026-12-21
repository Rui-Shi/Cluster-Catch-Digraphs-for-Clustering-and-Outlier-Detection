"""31_tables.py -- parse the tabular environments of the two TR2 manuscript files into cells and
rebuild them byte for byte.

The unit is a *piece*: one line of a tabular body, cut at the top-level `&`.  Joining the pieces of a
line with `&` gives the line back exactly, so a piece is stored as (prefix, printed, suffix):
  prefix   leading whitespace (the line indentation for piece 0; literal tabs are kept)
  printed  the cell text, stripped (e.g. `0.949`, `\\textbf{3}`, `\\red{0.886}`, `$<$0.01`, `n/a`)
  suffix   trailing whitespace; for the last piece of a line also the row terminator
           (`\\\\`, `\\\\ \\midrule`, `\\\\\\midrule`, `\\\\ \\cline{1-8}`, ...)
Cells are addressed by (file, table label, row label, data-column index), never by line number.
"""
import re

# The row labels of the data rows of every simulation table that is in scope.
METHOD_ROWS = {
    "U-MCCDs", "SU-MCCDs", "UN-MCCDs", "SUN-MCCDs", "RKCCD-OOS", "RKCCD-IOS", "UNCCD-OOS",
    "UNCCD-IOS", "LOF", "DBSCAN", "MST", "ODIN", "iForest",
    "ECOD (fit only)", "LUNAR (fit only)", "AutoEncoder (fit only)",
}
D_LIST = [2, 3, 5, 10, 20, 50, 100]
PROCESSES = ["Matern", "Thomas", "Mixed"]


# --------------------------------------------------------------------------------------
# low-level scanning
# --------------------------------------------------------------------------------------
def top_level_split(s, sep="&"):
    """Split s at `sep` outside braces; a backslash escapes the next character."""
    pieces, depth, start, i = [], 0, 0, 0
    while i < len(s):
        c = s[i]
        if c == "\\":
            i += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
        elif c == sep and depth == 0:
            pieces.append(s[start:i])
            start = i + 1
        i += 1
    pieces.append(s[start:])
    return pieces


def find_row_terminator(s):
    """Index of the first `\\\\` outside braces, or -1."""
    depth, i = 0, 0
    while i < len(s):
        c = s[i]
        if c == "\\":
            if i + 1 < len(s) and s[i + 1] == "\\" and depth == 0:
                return i
            i += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
        i += 1
    return -1


def split_piece(raw, is_last):
    """(prefix, printed, suffix) of one piece; prefix+printed+suffix == raw."""
    m = re.match(r"\s*", raw)
    prefix = raw[: m.end()]
    rest = raw[m.end():]
    if is_last:
        t = find_row_terminator(rest)
        if t >= 0:
            core, term = rest[:t], rest[t:]
            core_stripped = core.rstrip()
            return prefix, core_stripped, core[len(core_stripped):] + term
    core = rest.rstrip()
    return prefix, core, rest[len(core):]


def _peel(printed):
    """-> (plain value, bold, mark). Peels \\textbf{..}, \\red{..} and \\blue{..} wrappers, in any order.
    mark is 'red', 'blue' or '' (no colour wrapper)."""
    s, bold, mark = printed.strip(), False, ""
    changed = True
    while changed:
        changed = False
        for cmd, name in (("\\textbf{", "bold"), ("\\red{", "red"), ("\\blue{", "blue")):
            if s.startswith(cmd) and s.endswith("}"):
                inner = s[len(cmd):-1]
                if inner.count("{") == inner.count("}"):
                    s = inner
                    if name == "bold":
                        bold = True
                    else:
                        mark = name
                    changed = True
    return s, bold, mark


def unwrap(printed):
    """-> (plain value, bold, marked). marked is True if a colour wrapper (\\red or \\blue) was peeled.
    Backward compatible: the third element is the boolean 'marked', as before for \\red."""
    s, bold, mark = _peel(printed)
    return s, bold, mark != ""


def unwrap_mark(printed):
    """-> (plain value, bold, mark) with mark 'red', 'blue' or '' (see _peel)."""
    return _peel(printed)


def wrap(plain, bold=False, red=False, mark=None):
    """Wrap plain in \\textbf (if bold) and in the colour wrapper. mark='red'/'blue' selects the wrapper;
    if mark is None it follows the legacy red flag (red=True -> 'red', otherwise no colour wrapper)."""
    if mark is None:
        mark = "red" if red else ""
    s = plain
    if bold:
        s = "\\textbf{%s}" % s
    if mark:
        s = "\\%s{%s}" % (mark, s)
    return s


# --------------------------------------------------------------------------------------
# table discovery
# --------------------------------------------------------------------------------------
def parse_tables(text):
    """All table environments of a tex text. Returns a list of dicts:
    label, caption, env_start, env_end (0-based line indexes), b0, b1 (0-based index of the first and the
    last body line of the OUTER tabular), lines (the list of all lines)."""
    lines = text.split("\n")
    tables, i, n = [], 0, len(lines)
    while i < n:
        if re.search(r"\\begin\{table\*?\}", lines[i]) and not lines[i].lstrip().startswith("%"):
            j = i
            while not re.search(r"\\end\{table\*?\}", lines[j]):
                j += 1
            env = lines[i:j + 1]
            depth, outer_b, outer_e = 0, None, None
            for k, ln in enumerate(env):
                for tok in re.finditer(r"\\(begin|end)\{tabular\}", ln):
                    if tok.group(1) == "begin":
                        if depth == 0 and outer_b is None:
                            outer_b = k
                        depth += 1
                    else:
                        depth -= 1
                        if depth == 0 and outer_e is None and outer_b is not None:
                            outer_e = k
            label = None
            for ln in env:
                m = re.search(r"\\label\{([^}]*)\}", ln)
                if m:
                    label = m.group(1)
                    break
            caption = " ".join(ln for ln in env if "\\caption" in ln)
            t = dict(label=label, caption=caption, env_start=i, env_end=j, b0=None, b1=None)
            if outer_b is not None and outer_e is not None:
                bl, el = env[outer_b], env[outer_e]
                assert re.search(r"\\begin\{tabular\}\{[^}]*\}\s*$", bl), (label, bl)
                assert el.lstrip().startswith("\\end{tabular}"), (label, el)
                t["b0"], t["b1"] = i + outer_b + 1, i + outer_e - 1
            tables.append(t)
            i = j + 1
        else:
            i += 1
    return lines, tables


def table_label_id(file_tag, tables):
    """Number the tables in order of appearance: main 'Table k', supplement 'S k'."""
    ids = {}
    for k, t in enumerate(tables, start=1):
        ids[t["label"] or "env@%d" % t["env_start"]] = ("Table %d" % k) if file_tag == "main" else ("S%d" % k)
    return ids


# --------------------------------------------------------------------------------------
# semantic columns
# --------------------------------------------------------------------------------------
def _norm_metric(s):
    s = s.strip()
    if s.startswith("$F_2$"):      # "$F_2$-score" and "$F_2$"
        return "F2"
    return s


def _proc_from_caption(caption):
    c = caption.lower()
    if "mixed" in c:
        return "Mixed"
    if "thomas" in c:
        return "Thomas"
    if "rn cluster" in c or "mat" in c:
        return "Matern"
    raise AssertionError("no process in caption: " + caption)


def classify_table(label, caption, header_lines_pieces):
    """Return a spec dict {family, setting, n, ncols, cols: [dict(setting,d,n,metric)], label_piece}
    from the (already split) header pieces of the table. Asserts that the printed header agrees."""
    hdr = ["&".join(p) for p in header_lines_pieces]
    htext = " ".join(hdr)
    if label == "tab:Complex_Cluster_Ranking2":
        procs = re.findall(r"multicolumn\{7\}\{c\}\{(.*?)\}\s*(?:&|\\\\)", hdr[0])
        procs = ["Matern" if "Mat" in x else x for x in procs]
        assert procs == PROCESSES, procs
        ds = [int(x) for x in re.findall(r"&\s*(\d+)\s*(?=&|\\\\)", hdr[1])]
        assert ds == D_LIST * 3, ds
        cols = [dict(setting=p, d=d, n="variable", metric="F2_rank") for p in PROCESSES for d in D_LIST]
        return dict(family="rank", label_piece=0, cols=cols, first_data_piece=1)
    if label in ("tab:Matern_score1", "Matern_score2", "Thomas_score1", "Thomas_score2",
                 "Matern-Thomas_score1", "tab:Matern-Thomas_score2"):
        proc = _proc_from_caption(caption)
        ds = [int(x) for x in re.findall(r"\$d=(\d+)\$", hdr[0])]
        assert ds == D_LIST, ds
        # metric header: the last header line with TPR/TNR or BA/F2 cells (piece 0 is blank)
        mets = [_norm_metric(re.sub(r"\\\\.*$", "", p).strip()) for p in header_lines_pieces[-1][1:]]
        assert mets in (["TPR", "TNR"] * 7, ["BA", "F2"] * 7), mets
        cols = [dict(setting=proc, d=D_LIST[c // 2], n="variable", metric=mets[c]) for c in range(14)]
        return dict(family="grid", label_piece=0, cols=cols, first_data_piece=1)
    if label in ("tab:runtime_n_full", "tab:runtime_d_full"):
        if label.endswith("n_full"):
            ns = [int(x) for x in re.findall(r"\$n=(\d+)\$", hdr[0])]
            assert ns == [100, 250, 500, 1000, 2000], ns
            cols = [dict(setting="Gaussian", d=10, n=n, metric="runtime_s") for n in ns]
        else:
            ds = [int(x) for x in re.findall(r"\$d=(\d+)\$", hdr[0])]
            assert ds == [5, 10, 50, 100, 500], ds
            cols = [dict(setting="Gaussian", d=d, n=500, metric="runtime_s") for d in ds]
        return dict(family="runtime", label_piece=0, cols=cols, first_data_piece=1)
    if label in ("tab:Outlying_Score_NThreshold", "tab:Outlying_Score_GThreshold"):
        setting = "Uniform" if "NThreshold" in label else "Gaussian"
        assert ("uniform" if setting == "Uniform" else "Gaussian") in caption
        ds = [int(x) for x in re.findall(r"\$(\d+)\$", hdr[-1])]
        assert ds == D_LIST, ds
        cols = [dict(setting=setting, d=d, n="n/a", metric="cutoff") for d in ds]
        return dict(family="cutoff", label_piece=0, cols=cols, first_data_piece=1)
    if label == "tab:highdim":
        mets = [_norm_metric(re.sub(r"\\\\.*$", "", p).strip()) for p in header_lines_pieces[-1][2:]]
        assert mets == ["AUC", "TPR", "TNR", "BA", "F2"], mets
        cols = [dict(setting=None, d=None, n=None, metric=m) for m in mets]
        return dict(family="highdim", label_piece=1, cols=cols, first_data_piece=2)
    return None


def parse_dataset_cell(printed):
    m = re.search(r"\\begin\{tabular\}\[c\]\{@\{\}l@\{\}\}([^\\]*)\\\\\s*\$(\d+)\s*\\times\s*(\d+)\$", printed)
    assert m, printed
    return m.group(1).strip(), int(m.group(3)), int(m.group(2))   # name, d, n


# --------------------------------------------------------------------------------------
# cell records
# --------------------------------------------------------------------------------------
CSV_COLUMNS = ["file", "table_label", "table_id", "line", "piece_idx", "kind", "row_idx", "row_label",
               "col_idx", "setting", "d", "n", "metric", "prefix", "printed", "suffix", "value", "bold"]


def parse_body(text, file_tag, file_name, wanted_labels):
    """Records (dicts with CSV_COLUMNS) for the body of every table in wanted_labels, plus the list of
    excluded table labels. `wanted_labels` is a set; every table of the file must be accounted for by the
    caller (in or out)."""
    lines, tables = parse_tables(text)
    ids = table_label_id(file_tag, tables)
    records, seen = [], []
    for t in tables:
        label = t["label"]
        seen.append(label)
        if label not in wanted_labels:
            continue
        assert t["b0"] is not None, label
        tid = ids[label]
        body = list(range(t["b0"], t["b1"] + 1))
        # split every body line
        split = []
        for li in body:
            ln = lines[li]
            assert not ln.lstrip().startswith("%"), (label, li + 1)
            raw_pieces = top_level_split(ln, "&")
            parts = [split_piece(p, k == len(raw_pieces) - 1) for k, p in enumerate(raw_pieces)]
            split.append(parts)
        # find the header lines: all lines with '&' before the first data row
        def is_data_row(parts, lp):
            return len(parts) > lp and parts[lp][1] in METHOD_ROWS and len(parts) > lp + 1
        # label piece index: 0 normally, 1 for highdim; decide from the first line that contains a method name
        lp = 1 if label == "tab:highdim" else 0
        first_data = next(k for k, parts in enumerate(split) if is_data_row(parts, lp))
        header_pieces = [[a + b + c for (a, b, c) in split[k]] for k in range(first_data) if len(split[k]) > 1]
        spec = classify_table(label, t["caption"], header_pieces)
        assert spec is not None, label
        data_row_idx, dataset = -1, None
        for k, (li, parts) in enumerate(zip(body, split)):
            row = dict(file=file_name, table_label=label, table_id=tid, line=li + 1)
            if len(parts) == 1:
                core = parts[0][1]
                kind = "raw"
                if label == "tab:highdim" and "\\multirow" in core:
                    kind = "dataset"
                    dataset = parse_dataset_cell(core)
                records.append({**row, "piece_idx": 0, "kind": kind, "row_idx": "", "row_label": "", "col_idx": "",
                                "setting": dataset[0] if kind == "dataset" else "", "d": dataset[1] if kind == "dataset" else "",
                                "n": dataset[2] if kind == "dataset" else "", "metric": "",
                                "prefix": parts[0][0], "printed": parts[0][1], "suffix": parts[0][2], "value": "", "bold": ""})
                continue
            if k < first_data:
                for p, (a, b, c) in enumerate(parts):
                    records.append({**row, "piece_idx": p, "kind": "header", "row_idx": "", "row_label": "", "col_idx": "",
                                    "setting": "", "d": "", "n": "", "metric": "", "prefix": a, "printed": b,
                                    "suffix": c, "value": "", "bold": ""})
                continue
            assert is_data_row(parts, spec["label_piece"]), (label, li + 1, parts)
            data_row_idx += 1
            row_label = parts[spec["label_piece"]][1]
            fdp = spec["first_data_piece"]
            ncols = len(spec["cols"])
            assert len(parts) == fdp + ncols, (label, li + 1, len(parts), fdp + ncols)
            for p, (a, b, c) in enumerate(parts):
                if p < spec["label_piece"]:
                    kind, col, setting, d, n, metric = "blank", "", "", "", "", ""
                elif p == spec["label_piece"]:
                    kind, col, setting, d, n, metric = "label", "", "", "", "", ""
                else:
                    kind, col = "data", p - fdp
                    cs = spec["cols"][col]
                    setting, d, n, metric = cs["setting"], cs["d"], cs["n"], cs["metric"]
                    if spec["family"] == "highdim":
                        setting, d, n = dataset[0], dataset[1], dataset[2]
                val, bold = "", ""
                if kind == "data":
                    val, bd, rd = unwrap(b)
                    bold = "1" if bd else ""
                records.append({**row, "piece_idx": p, "kind": kind, "row_idx": data_row_idx, "row_label": row_label,
                                "col_idx": col, "setting": setting, "d": d, "n": n, "metric": metric,
                                "prefix": a, "printed": b, "suffix": c, "value": val, "bold": bold})
    return records, seen


def regenerate_lines(records):
    """{(file, table_label): {line_no: text}} rebuilt from records only."""
    out = {}
    bykey = {}
    for r in records:
        bykey.setdefault((r["file"], r["table_label"], int(r["line"])), []).append(r)
    for (f, lab, ln), recs in bykey.items():
        recs.sort(key=lambda r: int(r["piece_idx"]))
        text = "&".join(r["prefix"] + r["printed"] + r["suffix"] for r in recs)
        out.setdefault((f, lab), {})[ln] = text
    return out
