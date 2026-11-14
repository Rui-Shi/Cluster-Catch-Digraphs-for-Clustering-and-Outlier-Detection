"""100b_rerun_queue.py -- run the descending-search rerun queue one job at a time.

Each non-comment line of the queue file is one job, the arguments to Rscript (first the script path,
relative to the repository root). A job whose arguments include --driver=<path> is complete when
tr1/100_rerun_driver.R has written its .done marker (.reps<N>.done for a job with --reps=N), in the job's --outdir folder if it has one; any other job is complete when it last exited
with code 0 (recorded in the progress file). Completed jobs are skipped, so the queue resumes after an
interruption. Every job's console output goes to its own log; one line per job start and end is
appended to the progress file.

Usage (from the repository root):
  python revision_experiments/tr1/100b_rerun_queue.py <queue file> [--rscript=<path to Rscript>]
Outputs: revision_experiments/results/tr1/sim_replicates/_logs/<job>.log and _progress.tsv
"""
import hashlib
import os
import re
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "revision_experiments", "results", "tr1", "sim_replicates")
LOGS = os.path.join(OUT, "_logs")
PROGRESS = os.path.join(OUT, "_progress.tsv")


def out_root(args):
    # a runner job with --outdir=<folder> writes its CSV and .done marker there instead of OUT
    # (2026-11-07: the SUN-MCCD d >= 10 rerun at S_min = 0 writes to rerun_fixidx_smin0, beside the S_min = half outputs)
    m = re.search(r"--outdir=(\S+)", " ".join(args))
    return os.path.normpath(m.group(1)) if m else OUT


def job_name(args):
    s = " ".join(args)
    m = re.search(r"--driver=(\S+)", s)
    base = m.group(1)[:-2] if m else s
    if m and out_root(args) != OUT:   # the same driver run into another folder is a different job
        base = os.path.basename(out_root(args)) + "__" + base
    return re.sub(r"[^A-Za-z0-9_.%-]+", "_", base).strip("_")[:180]


def log_path(name):
    # Windows limits a path to 260 characters unless long paths are enabled; a job name that would pass it
    # (2026-11-07: the tr1/97 and tr1/43 jobs, whose log open() failed and stopped the queue) is cut and given a
    # short hash of the full name, so the log path stays under 250 characters and distinct jobs keep distinct logs
    room = 250 - len(os.path.join(LOGS, "")) - len(".log")
    if len(name) > room:
        name = name[:room - 9] + "_" + hashlib.md5(name.encode("utf-8")).hexdigest()[:8]
    return os.path.join(LOGS, name + ".log")


def finished_ok(name):
    if not os.path.exists(PROGRESS):
        return False
    for line in open(PROGRESS, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4 and f[1] == "end" and f[2] == name and f[3] == "0":
            return True
    return False


def main():
    queue = sys.argv[1]
    rscript = next((a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--rscript=")),
                   r"C:\Program Files\R\R-4.6.1\bin\Rscript.exe")
    os.makedirs(LOGS, exist_ok=True)
    jobs = [l.split() for l in open(queue, encoding="utf-8") if l.strip() and not l.lstrip().startswith("#")]
    for k, args in enumerate(jobs, 1):
        name = job_name(args)
        m = re.search(r"--driver=(\S+)", " ".join(args))
        if m:
            done = os.path.join(out_root(args), m.group(1)[:-2] + ".done")
            r = re.search(r"--reps=(\d+)", " ".join(args))   # a --reps=N job is complete at .reps<N>.done
            if os.path.exists(done) or (r and os.path.exists(done[:-5] + f".reps{r.group(1)}.done")):
                continue
        elif finished_ok(name):
            continue
        with open(PROGRESS, "a", encoding="utf-8") as p:
            p.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}\tstart\t{name}\t{k}/{len(jobs)}\n")
        with open(log_path(name), "a", encoding="utf-8") as log:
            log.write(f"=== {time.strftime('%Y-%m-%d %H:%M:%S')} {' '.join(args)}\n")
            log.flush()
            rc = subprocess.run([rscript] + args, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT).returncode
        with open(PROGRESS, "a", encoding="utf-8") as p:
            p.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}\tend\t{name}\t{rc}\n")
    with open(PROGRESS, "a", encoding="utf-8") as p:
        p.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}\tqueue_finished\t{os.path.basename(queue)}\t{len(jobs)}\n")


if __name__ == "__main__":
    main()
