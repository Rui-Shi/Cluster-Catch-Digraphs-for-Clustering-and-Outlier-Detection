"""31_common.py -- shared helpers for the 31_* scripts (table parsing/rebuilding, xlsx reading).

No third-party packages: the xlsx reader uses zipfile + xml.etree, so the scripts run with the
bare python of this machine (numpy and matplotlib are only needed by 31e_lineplots.py).
"""
import csv
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(r"G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit")
PLAN = ROOT / "rerun_plan"
WORK = PLAN / "wt_rerun"
BUILD = PLAN / "build"
TR1 = Path(r"G:\Submissions\TR1")


def read_text_exact(path):
    """Read a text file without any newline translation (CRLF/LF kept as is)."""
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8")


def write_text_exact(path, text):
    with open(path, "wb") as fh:
        fh.write(text.encode("utf-8"))


# --------------------------------------------------------------------------------------
# xlsx (stdlib only)
# --------------------------------------------------------------------------------------
_NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
       "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}


def _col_to_idx(ref):
    letters = re.match(r"([A-Z]+)", ref).group(1)
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx(path, sheet=0):
    """Return (rows, cellrefs): rows[r][c] is a str/float/None; first sheet unless `sheet` given."""
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        shared = []
        if "xl/sharedStrings.xml" in names:
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", _NS):
                shared.append("".join(t.text or "" for t in si.iter("{%s}t" % _NS["m"])))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        sheets = wb.find("m:sheets", _NS).findall("m:sheet", _NS)
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid2target = {r.get("Id"): r.get("Target") for r in rels}
        sh = sheets[sheet]
        rid = sh.get("{%s}id" % _NS["r"])
        target = rid2target[rid]
        target = target.lstrip("/")
        if not target.startswith("xl/"):
            target = "xl/" + target
        sroot = ET.fromstring(z.read(target))
    rows = {}
    maxc = 0
    for row in sroot.find("m:sheetData", _NS).findall("m:row", _NS):
        r = int(row.get("r")) - 1
        for c in row.findall("m:c", _NS):
            ci = _col_to_idx(c.get("r"))
            t = c.get("t")
            v = c.find("m:v", _NS)
            val = None
            if t == "s" and v is not None:
                val = shared[int(v.text)]
            elif t == "inlineStr":
                val = "".join(x.text or "" for x in c.iter("{%s}t" % _NS["m"]))
            elif v is not None and v.text is not None:
                if t in ("str", "e", "b"):
                    val = v.text
                else:
                    val = float(v.text)
            rows.setdefault(r, {})[ci] = val
            maxc = max(maxc, ci + 1)
    nrows = (max(rows) + 1) if rows else 0
    grid = [[rows.get(r, {}).get(c) for c in range(maxc)] for r in range(nrows)]
    return grid


def write_csv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read_csv_dicts(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))
