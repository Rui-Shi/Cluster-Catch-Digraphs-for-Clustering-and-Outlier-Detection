"""31b_regen_check.py -- prove that the tabular bodies can be regenerated from the printed-value CSV
byte for byte.

Usage: python -B -I 31b_regen_check.py --csv <printed_values.csv> --main <tex> --supp <tex> [--outdir <folder>]

For every in-scope table the body lines are rebuilt from the CSV alone (prefix + printed + suffix of
each piece, joined by `&`), written into a copy of the tex file in place of the original body lines, and
compared with the original: per body line, per table, and as a whole-file SHA-256. The script also checks
that the CSV covers every body line of every in-scope table (otherwise the comparison would be vacuous).
Exit status 0 only if everything is identical.
"""
import argparse
import hashlib
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")
T = importlib.import_module("31_tables")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--supp", required=True)
    ap.add_argument("--outdir", default=None, help="write the regenerated tex files here")
    a = ap.parse_args()
    rows = C.read_csv_dicts(a.csv)
    regen = T.regenerate_lines(rows)
    ok_all = True
    for tag, path in (("main", a.main), ("supp", a.supp)):
        name = Path(path).name
        text = C.read_text_exact(path)
        lines, tables = T.parse_tables(text)
        new_lines = list(lines)
        nbody = nlines_same = 0
        for t in tables:
            key = (name, t["label"])
            if key not in regen:
                continue
            want = set(range(t["b0"] + 1, t["b1"] + 2))           # 1-based body line numbers
            have = set(regen[key])
            covered = want == have
            same = 0
            for ln in sorted(want & have):
                new_lines[ln - 1] = regen[key][ln]
                same += int(regen[key][ln] == lines[ln - 1])
            nbody += len(want)
            nlines_same += same
            ok = covered and same == len(want)
            ok_all &= ok
            print("  %-9s %-32s body lines %3d, covered %s, identical %3d  %s" %
                  (name[:9], t["label"], len(want), covered, same, "OK" if ok else "MISMATCH"))
        new_text = "\n".join(new_lines)
        h0 = hashlib.sha256(text.encode("utf-8")).hexdigest()
        h1 = hashlib.sha256(new_text.encode("utf-8")).hexdigest()
        same_file = new_text == text
        ok_all &= same_file
        print("%s: %d body lines regenerated, %d identical; whole file identical: %s\n  sha256 original    %s\n  sha256 regenerated %s" %
              (name, nbody, nlines_same, same_file, h0, h1))
        if a.outdir:
            C.write_text_exact(Path(a.outdir) / name, new_text)
    print("RESULT:", "byte-for-byte identical" if ok_all else "DIFFERENCES FOUND")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
