"""31c1_driver_settings.py -- settings re-check for the cells that are taken from TR1 or whose driver was
touched after the first cycle.

For every driver family it compares the driver as of the code repository's first commit (82b22dbc, the
2024 state that produced TR2's printed values) with the driver at HEAD of the worktree (the version TR1's
rerun used): comment lines, blank lines and path plumbing (source/library/here::here/save.image/load) are
dropped, whitespace is collapsed, and the remaining lines are compared as sequences. The substantive
settings (NN table file, seeds, S_min, radii, kappas, method, d, iteN, thresholds) are listed as well.

Usage: python -B -I 31c1_driver_settings.py --out <settings_check.csv>
Read-only: only `git show` / `git log` are run, in the WORK worktree.
"""
import argparse
import difflib
import importlib
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("31_common")

OLD_REV = "82b22dbc"
# driver path (relative to the repo root at HEAD) -> path at OLD_REV
DRIVERS = []
for fam, old_prefix in (("UN-MCCDs", "CCDs_Outlier_Detection/UN-MCCDs"), ("SUN-MCCDs", "CCDs_Outlier_Detection/SUN-MCCDs"),
                        ("SU-MCCDs", "CCDs_Outlier_Detection/SU-MCCDs")):
    for proc in ("Matern", "Thomas", "Mix"):
        for d in (5, 10, 20, 50, 100):
            DRIVERS.append((fam, proc, d,
                            "simulations/outlier_detection/%s/Simulation/Complex_Clusters/%s/%dd_clx_cls.R" % (fam, proc, d),
                            "%s/Simulation/Complex_Clusters/%s/%dd_clx_cls.R" % (old_prefix, proc, d)))
for proc in ("Matern", "Thomas", "Mix"):
    DRIVERS.append(("DBSCAN", proc, 3,
                    "simulations/outlier_detection/Algo_Compare_OutlierDetection/DBSCAN/Simulation/Complex_Clusters/%s/3d_clx_cls.R" % proc,
                    "CCDs_Outlier_Detection/Algo_Compare_OutlierDetection/DBSCAN/Simulation/Complex_Clusters/%s/3d_clx_cls.R" % proc))

NOISE = re.compile(r"(^\s*#)|(^\s*$)|source\(|library\(|here::here|save\.image|^\s*load\(|Sys\.time|print\(|stopCluster|registerDoParallel|makeCluster")
KEY = re.compile(r"NN-test-simul_([^\"]+)\.RData|set\.seed\(\s*(\d+)|^\s*(d|iteN|method|min\.cls|s_min|S_min|r|kappa\d|kappa_O|alpha|niter|low\.num|scale|slen|expand\d|mu\d|cont|quant)\s*=[^=]")


def git_show(rev, path):
    p = subprocess.run(["git", "show", "%s:%s" % (rev, path)], cwd=str(C.WORK), capture_output=True)
    return p.stdout.decode("utf-8", errors="replace") if p.returncode == 0 else None


def normalise(text):
    out = []
    for ln in text.splitlines():
        ln = re.sub(r"#.*$", "", ln)
        if NOISE.search(ln):
            # keep the NN-table line: it is both a source() and a load_quantile_table() line
            m = re.search(r"NN-test-simul_([^\"]+)\.RData", ln)
            if m:
                out.append("NNTABLE=" + m.group(1))
            continue
        ln = re.sub(r"\s+", " ", ln).strip()
        if ln:
            out.append(ln)
    return out


def key_settings(lines):
    ks = []
    for ln in lines:
        if ln.startswith("NNTABLE="):
            ks.append(ln)
            continue
        m = re.search(r"set\.seed\(\s*(\d+)", ln)
        if m:
            ks.append("seed=" + m.group(1))
            continue
        m = re.match(r"^(d|iteN|method|min\.cls|s_min|S_min|r|kappa\d|kappa_O|alpha|niter|low\.num|scale|slen|expand\d|mu\d|cont|quant)\s*=\s*([^;]*)", ln)
        if m:
            ks.append("%s=%s" % (m.group(1), m.group(2).strip()))
    return ks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for fam, proc, d, new_path, old_path in DRIVERS:
        new, old = git_show("HEAD", new_path), git_show(OLD_REV, old_path)
        if new is None or old is None:
            rows.append([fam, proc, d, new_path, "missing at HEAD" if new is None else "", "missing at %s" % OLD_REV if old is None else "",
                         "", "", "", "unknown"])
            continue
        n_new, n_old = normalise(new), normalise(old)
        diff = [l for l in difflib.unified_diff(n_old, n_new, lineterm="", n=0) if l[:1] in "+-" and l[:3] not in ("+++", "---")]
        log = subprocess.run(["git", "log", "--follow", "--format=%h %ad %s", "--date=short", "%s..HEAD" % OLD_REV, "--", new_path],
                             cwd=str(C.WORK), capture_output=True).stdout.decode("utf-8", errors="replace").strip().replace("\n", " || ")
        ks_new, ks_old = key_settings(n_new), key_settings(n_old)
        rows.append([fam, proc, d, new_path, log, " ; ".join(ks_old), " ; ".join(ks_new), len(diff), " | ".join(diff),
                     "yes" if not diff else "changed"])
    C.write_csv(a.out, ["family", "process", "d", "driver_path_at_HEAD", "commits_since_%s" % OLD_REV, "settings_at_%s" % OLD_REV,
                        "settings_at_HEAD", "n_substantive_diff_lines", "substantive_diff", "driver_unchanged_since_2024"], rows)
    print("wrote", a.out, len(rows), "drivers")
    for r in rows:
        print("%-9s %-7s d=%-3s unchanged=%-8s ndiff=%s" % (r[0], r[1], r[2], r[9], r[7]))


if __name__ == "__main__":
    main()
