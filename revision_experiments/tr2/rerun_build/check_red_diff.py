"""Check that every change to a tex file against fea5655 lies inside a closed \\red{...} span.

For file F (CCDwScores.tex or CCDwScores_Supplement.tex):
 1. the macro definition line is removed from the working file (exactly one, asserted);
 2. every \\red{...} span is found by brace matching (escapes honoured); each must be closed, contain no
    '&' (cell boundary), no '\\\\', no blank line / \\par; spans must not be nested;
 3. the working file with all spans replaced by one sentinel must be derivable from the submitted
    file by deletions only (every difflib opcode: new side is empty or only sentinels);
 4. deletions that touch no span are listed (unmarked deletions: removed text cannot be coloured);
 5. braces balance in both files; no open '{\\color{red}' group.
Exit code 1 on any violation.
"""
import difflib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(r"G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit")
MACRO = r"\newcommand{\red}[1]{\textcolor{red}{#1}} % marks every change of the 2026-12 revision round" + "\n"
S = "\x00"
# whitespace and the table skeleton around new red cells cannot be coloured themselves
SCAFFOLD = re.compile(r"\\multicolumn\{8\}\{l\}\{\x00\}|&|\\\\|\\cline\{1-8\}|\s")


def git_old(name):
    return subprocess.run(["git", "-C", str(ROOT), "show", f"fea5655:{name}"],
                          capture_output=True, text=True, encoding="utf-8", check=True).stdout


def balance(text):
    """net brace count ignoring escaped braces and % comments"""
    n = 0
    for line in text.splitlines():
        i = 0
        while i < len(line):
            c = line[i]
            if c == "\\":
                i += 2
                continue
            if c == "%":
                break
            if c == "{":
                n += 1
            elif c == "}":
                n -= 1
            i += 1
    return n


def find_spans(text):
    spans = []
    i = 0
    while True:
        j = text.find("\\red{", i)
        if j < 0:
            break
        k = j + len("\\red{")
        depth = 1
        while k < len(text) and depth:
            c = text[k]
            if c == "\\":
                k += 2
                continue
            if c == "{":
                depth += 1
            elif c == "}":
                depth -= 1
            k += 1
        if depth:
            raise SystemExit(f"unclosed \\red{{ at offset {j}")
        spans.append((j, k))
        i = k
    return spans


def check(name):
    errs = []
    old = git_old(name)
    new = (ROOT / name).read_text(encoding="utf-8")
    if new.count(MACRO) != 1:
        errs.append(f"macro definition line occurs {new.count(MACRO)} times")
    new_nomacro = new.replace(MACRO, "", 1)
    if re.search(r"\{\\color\{red\}|\\color\{red\}", new_nomacro):
        errs.append("open color group found")
    if balance(old) != 0:
        errs.append(f"old file brace balance {balance(old)}")
    if balance(new) != 0:
        errs.append(f"new file brace balance {balance(new)}")
    spans = find_spans(new_nomacro)
    # span content checks
    for a, b in spans:
        inner = new_nomacro[a + 5:b - 1]
        line_no = new_nomacro.count("\n", 0, a) + 1
        if re.search(r"(?<!\\)&", inner):
            errs.append(f"line ~{line_no}: '&' inside span: {inner[:60]!r}")
        if "\\\\" in inner:
            errs.append(f"line ~{line_no}: line break inside span: {inner[:60]!r}")
        if re.search(r"\n\s*\n", inner) or "\\par" in inner:
            errs.append(f"line ~{line_no}: paragraph break inside span")
        if "\\red{" in inner:
            errs.append(f"line ~{line_no}: nested \\red")
        if re.search(r"\\(begin|end)\{", inner):
            errs.append(f"line ~{line_no}: environment boundary inside span: {inner[:60]!r}")
    # build sentinel version
    out = []
    last = 0
    for a, b in spans:
        out.append(new_nomacro[last:a])
        out.append(S)
        last = b
    out.append(new_nomacro[last:])
    ns = "".join(out)
    # line-level alignment first, then characters inside replaced blocks
    ol, nl = old.splitlines(keepends=True), ns.splitlines(keepends=True)
    sm = difflib.SequenceMatcher(None, ol, nl, autojunk=False)
    unmarked = []
    n_ops = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        o = "".join(ol[i1:i2])
        n = "".join(nl[j1:j2])
        cm = difflib.SequenceMatcher(None, o, n, autojunk=False)
        for t2, a1, a2, b1, b2 in cm.get_opcodes():
            if t2 == "equal":
                continue
            n_ops += 1
            newside = n[b1:b2]
            residue = SCAFFOLD.sub("", newside).replace(S, "")
            if residue != "":
                errs.append(f"unmarked insertion/replacement: old={o[a1:a2]!r} new={newside!r}")
            # unmarked pure deletion: no sentinel adjacent
            if S not in newside and a2 > a1:
                left = n[b1 - 1] if b1 > 0 else ""
                right = n[b1] if b1 < len(n) else ""
                if left != S and right != S:
                    lineno = old.count("\n", 0, sum(len(x) for x in ol[:i1]) + a1) + 1
                    unmarked.append((lineno, o[a1:a2]))
    return dict(name=name, spans=len(spans), ops=n_ops, errs=errs, unmarked=unmarked,
                bal_old=balance(old), bal_new=balance(new))


bad = 0
for nm in ("CCDwScores.tex", "CCDwScores_Supplement.tex"):
    r = check(nm)
    print(f"{nm}: red spans={r['spans']} changed char-ops={r['ops']} brace balance old/new={r['bal_old']}/{r['bal_new']} violations={len(r['errs'])}")
    for e in r["errs"]:
        print("   VIOLATION:", e)
    for ln, t in r["unmarked"]:
        print(f"   unmarked deletion (old line {ln}): {t!r}")
    bad += len(r["errs"])
sys.exit(1 if bad else 0)
