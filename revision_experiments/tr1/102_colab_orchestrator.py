#!/usr/bin/env python3
"""102_colab_orchestrator.py -- run single Section 5 simulation drivers on Google Colab TPU v5e1 runtimes
(24 vCPUs each), one runtime per job, with every replicate copied back to this machine.

Why (user, 2026-11-08): the two slowest queue-5 cells, U-MCCD and SU-MCCD with uniform clusters at d = 2,
n = 1000 (100 replicates each), run on Colab while the rest of queue 5 runs locally. A Colab runtime can be
reclaimed at any time (at most about 12 h), and mounting Google Drive needs a browser authorization for every
runtime, so results are pulled to this machine instead.

How: for each job the runtime gets the code (R/ccds, R/general_functions, methods/outlier_detection, the runner
tr1/100_rerun_driver.R and the driver), the driver's RK quantile table (uploaded in parts and joined) and the R
packages; the runner is started in the background with --save-each, so each worker saves its replicate the
moment it finishes. Every --interval seconds this script runs a short cell on each runtime (which also keeps it
active) that packs the saved replicates and the runner's log into one tar file, downloads it and unpacks it
into the local store. If a runtime is gone, a new one is created, the replicates already in the local store are
uploaded back, and the runner resumes (it skips saved replicates). When the runner's .done marker appears, the
last tar is pulled and the runtime is stopped. Afterwards the local CSV is built by running the runner locally
with --save-each on the local store (every replicate is then recovered, none recomputed).

Run inside WSL (the colab CLI is Linux-only), from anywhere:
  python3 revision_experiments/tr1/102_colab_orchestrator.py [--interval=600] [--once]
Local store: revision_experiments/results/tr1/rerun_q5_colab/<job>/{rds/, log/, status.log}
"""
import glob, io, json, os, re, shlex, subprocess, sys, tarfile, time, datetime as dt

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
STORE = os.path.join(ROOT, "revision_experiments", "results", "tr1", "rerun_q5_colab")
COLAB = os.path.expanduser("~/.local/bin/colab")
PARTS_MB = 25
PKGS = ["here", "foreach", "iterators", "doParallel", "igraph"]

# U-MCCD runs 12 workers (2026-11-09): the TPU v5e1 host is an AMD EPYC 7B13 with 12 physical cores and 24
# threads; its first runtime was reclaimed after 6 h 40 min with no replicate finished at 24 workers, so one
# worker per physical core shortens each replicate and gets saves to disk sooner (the worker count does not
# change any replicate's result).
JOBS = [
    dict(name="u_unif_d2_n1000", session="q5u", session_pair=("q5u", "q5u2"), partner="u_unif_d2_n1000_cpu",
         driver="simulations/outlier_detection/RU-MCCDs/Simulation/Uniform/2d/2d_2cls_n1000_cont5%.R",
         args=["--reps=100", "--cores=12", "--chunk=100"]),
    dict(name="su_unif_d2_n1000", session="q5su", session_pair=("q5su", "q5su2"), partner="su_unif_d2_n1000_cpu",
         driver="simulations/outlier_detection/SU-MCCDs/Simulation/Uniform/2d/2d_2cls_n1000_cont5%.R",
         args=["--reps=100", "--cores=24", "--chunk=100", "--smin-rule=half"]),
    # high-RAM CPU runtimes (user, 2026-11-09): the same two cells from replicate 81 upward, one worker per physical
    # core; each job's launches upload the partner's saved replicates too, so neither runtime repeats a saved one
    dict(name="u_unif_d2_n1000_cpu", session="q5uc", session_pair=("q5uc", "q5uc2"), partner="u_unif_d2_n1000",
         upload="u_unif_d2_n1000", machine=["--high-mem"],
         driver="simulations/outlier_detection/RU-MCCDs/Simulation/Uniform/2d/2d_2cls_n1000_cont5%.R",
         args=["--reps=100", "--rep-from=81", "--cores=auto", "--chunk=100"]),
    dict(name="su_unif_d2_n1000_cpu", session="q5suc", session_pair=("q5suc", "q5suc2"), partner="su_unif_d2_n1000",
         upload="su_unif_d2_n1000", machine=["--high-mem"],
         driver="simulations/outlier_detection/SU-MCCDs/Simulation/Uniform/2d/2d_2cls_n1000_cont5%.R",
         args=["--reps=100", "--rep-from=81", "--cores=auto", "--chunk=100", "--smin-rule=half"]),
]
ARG = {a.split("=", 1)[0]: (a.split("=", 1)[1] if "=" in a else True) for a in sys.argv[1:]}
INTERVAL = int(ARG.get("--interval", 600))
# refresh (user, 2026-11-09): once a runtime has saved REFRESH replicates, the job moves to a new runtime, so the
# next batch starts with a full session ahead of it instead of running into the session limit. The new runtime is
# created under the job's other session name before the old one is stopped; if none can be had (e.g. 503), the old
# runtime keeps running and the refresh is tried again next cycle.
REFRESH = int(ARG.get("--refresh-after", 24))


def state_path(job):
    return os.path.join(STORE, job["name"], "state.json")


def load_state(job):
    """current session name and the set of replicate files already saved (by this job or its partner) when its
    runtime was launched (None if unknown); a count of 0 from the earlier state format means the empty set"""
    p = state_path(job)
    if not os.path.exists(p):
        return None
    s = json.load(open(p))
    job["session"] = s.get("session", job["session"])
    at = s.get("at_launch")
    if isinstance(at, int):
        return set() if at == 0 else None
    return None if at is None else set(at)


def save_state(job, at):
    p = state_path(job)
    with open(p + ".tmp", "w") as f:
        json.dump({"session": job["session"], "at_launch": None if at is None else sorted(at)}, f)
    os.replace(p + ".tmp", p)


def base_now(job):
    return {os.path.basename(f) for f in shared_rds(job)}


def gained_since(job, base):
    """replicates this job's runtime saved that were not already saved when it was launched"""
    return len({os.path.basename(f) for f in local_rds(job)} - base)


def other_session(job):
    a, b = job["session_pair"]
    return b if job["session"] == a else a


def now():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(job, msg):
    line = f"{now()} [{job['name'] if job else '-'}] {msg}"
    print(line, flush=True)
    d = os.path.join(STORE, job["name"]) if job else STORE
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "status.log"), "a") as f:
        f.write(line + "\n")


def colab(*args, timeout=180):
    try:
        r = subprocess.run([COLAB, *args], capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL)
        return r.returncode, (r.stdout or "") + (r.stderr or "")
    except subprocess.TimeoutExpired:
        return 124, "timeout"


def exec_py(job, code, timeout=300):
    d = os.path.join(STORE, job["name"], "cells"); os.makedirs(d, exist_ok=True)
    f = os.path.join(d, "cell.py")
    open(f, "w").write(code)
    return colab("exec", "-s", job["session"], "-f", f, timeout=timeout)


def table_of(driver):
    src = open(os.path.join(ROOT, driver), encoding="utf-8").read()
    m = re.search(r'load_quantile_table\(here::here\("([^"]+)"\)\)', src)
    assert m, "driver loads no quantile table"
    return m.group(1)


def bundle(job):
    """code tar (no tables) and the table split into parts, built once per job in the local store"""
    d = os.path.join(STORE, job.get("upload", job["name"]), "upload"); os.makedirs(d, exist_ok=True)
    b = os.path.join(d, "bundle.tar.gz")
    if not os.path.exists(b):
        paths = []
        for sub in ("R/ccds", "R/general_functions", "methods/outlier_detection"):
            paths += [f"{sub}/{f}" for f in sorted(os.listdir(os.path.join(ROOT, sub))) if f.endswith(".R")]
        paths += ["revision_experiments/tr1/100_rerun_driver.R", job["driver"]]
        with tarfile.open(b + ".tmp", "w:gz") as t:
            for p in paths:
                t.add(os.path.join(ROOT, p), arcname=f"ccd/{p}")
            ti = tarfile.TarInfo("ccd/.here"); ti.size = 0; t.addfile(ti, io.BytesIO(b""))
        os.replace(b + ".tmp", b)
    tab = table_of(job["driver"])
    parts = sorted(glob.glob(os.path.join(d, "table.part*")))
    if not parts:
        raw = open(os.path.join(ROOT, tab), "rb").read()
        step = PARTS_MB * 2**20
        for i in range(0, len(raw), step):
            open(os.path.join(d, f"table.part{i // step:03d}"), "wb").write(raw[i:i + step])
        parts = sorted(glob.glob(os.path.join(d, "table.part*")))
    return b, tab, parts


def alive(job):
    """a runtime counts as gone only if `colab status` fails and, a minute later, `colab sessions` does not list it
    (a transient CLI or network error must not lead to stopping a healthy runtime)"""
    rc, out = colab("status", "-s", job["session"], timeout=120)
    if rc == 0 and "Status:" in out:
        return True
    time.sleep(60)
    rc, out = colab("sessions", timeout=120)
    return rc == 0 and f"[{job['session']}]" in out


def local_rds(job):
    return sorted(glob.glob(os.path.join(STORE, job["name"], "rds", "*.rds")))


def shared_rds(job):
    """replicates saved for this cell by this job, its partner job (the other runtime type on the same driver) or
    the local machine (<cell>_local/rds, user 2026-11-10: the PC runs replicates 51-80 of both cells)"""
    files = {}
    cell = job["name"].replace("_cpu", "")
    for name in [job["name"]] + ([job["partner"]] if job.get("partner") else []) + [cell + "_local"]:
        for f in glob.glob(os.path.join(STORE, name, "rds", "*.rds")):
            files.setdefault(os.path.basename(f), f)
    return [files[k] for k in sorted(files)]


def setup_and_launch(job):
    b, tab, parts = bundle(job)
    colab("stop", "-s", job["session"], timeout=120)   # clear a stale local record of a reclaimed runtime
    rc, out = colab("new", "-s", job["session"], *job.get("machine", ["--tpu", "v5e1"]), timeout=600)
    if rc != 0 or "READY" not in out:
        log(job, f"colab new failed (rc {rc}): {out.strip()[-300:]}")
        colab("stop", "-s", job["session"], timeout=120)
        return False
    log(job, "runtime READY")
    for local, remote in [(b, "/content/bundle.tar.gz")] + [(p, f"/content/{os.path.basename(p)}") for p in parts]:
        rc, out = colab("upload", "-s", job["session"], local, remote, timeout=900)
        if rc != 0 or "Uploaded" not in out:
            log(job, f"upload of {os.path.basename(local)} failed: {out.strip()[-300:]}")
            return False
    have = shared_rds(job)
    if have:   # replicates saved by earlier runtimes (of this job or its partner) go back so the runner skips them
        t = os.path.join(STORE, job["name"], "resume.tar")
        with tarfile.open(t, "w") as tf:
            for f in have:
                tf.add(f, arcname=os.path.basename(f))
        rc, out = colab("upload", "-s", job["session"], t, "/content/resume.tar", timeout=900)
        if rc != 0 or "Uploaded" not in out:
            log(job, f"upload of resume.tar failed: {out.strip()[-300:]}")
            return False
    out_dir = f"/content/out/{job['name']}"
    cmd = ["Rscript", "revision_experiments/tr1/100_rerun_driver.R", f"--driver={job['driver']}", *job["args"],
           f"--save-each={out_dir}/rds", f"--outdir={out_dir}/csv"]
    pk = ", ".join(f'"{p}"' for p in PKGS)
    install = "Rscript -e " + shlex.quote(f"install.packages(c({pk}), Ncpus=24, quiet=TRUE); "
                                          f"cat('PKGS_OK', all(sapply(c({pk}), requireNamespace, quietly=TRUE)))")
    code = f"""
import subprocess, os, tarfile, glob, json
def sh(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True); return r.returncode, (r.stdout + r.stderr)[-800:]
os.makedirs('{out_dir}/rds', exist_ok=True); os.makedirs('{out_dir}/csv', exist_ok=True)
print(sh('cd /content && tar xzf bundle.tar.gz'))
tab = '/content/ccd/{tab}'
os.makedirs(os.path.dirname(tab), exist_ok=True)
parts = sorted(glob.glob('/content/table.part*'))
with open(tab, 'wb') as o:
    for p in parts: o.write(open(p, 'rb').read())
print('table bytes', os.path.getsize(tab), 'parts', len(parts))
if os.path.exists('/content/resume.tar'):
    with tarfile.open('/content/resume.tar') as t: t.extractall('{out_dir}/rds')
    print('resumed rds', len(glob.glob('{out_dir}/rds/*.rds')))
print(sh({install!r}))
cmd = {json.dumps(cmd)}
if '--cores=auto' in cmd:   # one worker per physical core
    pc = len(set(l for l in subprocess.run('lscpu -p=core,socket', shell=True, capture_output=True,
                                            text=True).stdout.splitlines() if l and not l.startswith('#')))
    cmd = ['--cores=%d' % pc if c == '--cores=auto' else c for c in cmd]
print('CORES', [c for c in cmd if c.startswith('--cores=')], 'CPUS', os.cpu_count())
logf = open('{out_dir}/runner.log', 'a')
p = subprocess.Popen(cmd, cwd='/content/ccd', stdout=logf, stderr=subprocess.STDOUT, start_new_session=True)
open('{out_dir}/pid', 'w').write(str(p.pid))
print('LAUNCHED', p.pid)
"""
    rc, out = exec_py(job, code, timeout=1500)
    log(job, f"setup/launch rc {rc}: {' '.join(out.split())[-600:]}")
    exp = os.path.getsize(os.path.join(ROOT, tab))
    if "LAUNCHED" not in out or f"table bytes {exp}" not in out or "PKGS_OK TRUE" not in out:
        log(job, "launch not confirmed (packages, table size or start missing)")
        return False
    return True


def sync(job):
    out_dir = f"/content/out/{job['name']}"
    code = f"""
import os, glob, tarfile
pid = int(open('{out_dir}/pid').read())
st = open(f'/proc/{{pid}}/stat').read().split()[2] if os.path.exists(f'/proc/{{pid}}') else 'gone'
files = sorted(glob.glob('{out_dir}/rds/*.rds'))
done = glob.glob('{out_dir}/csv/**/*.done', recursive=True)
with tarfile.open('{out_dir}/sync.tar', 'w') as t:
    for f in files: t.add(f, arcname='rds/' + os.path.basename(f))
    for f in glob.glob('{out_dir}/csv/**/*', recursive=True):
        if os.path.isfile(f): t.add(f, arcname='csv/' + os.path.relpath(f, '{out_dir}/csv'))
    t.add('{out_dir}/runner.log', arcname='log/runner.log')
print('STATUS proc=%s rds=%d done=%d' % (st, len(files), len(done)))
"""
    rc, out = exec_py(job, code, timeout=300)
    m = re.search(r"STATUS proc=(\S+) rds=(\d+) done=(\d+)", out)
    if not m:
        log(job, f"status cell failed (rc {rc}): {' '.join(out.split())[-300:]}")
        return None
    loc = os.path.join(STORE, job["name"], "sync.tar")
    rc2, out2 = colab("download", "-s", job["session"], f"{out_dir}/sync.tar", loc + ".tmp", timeout=900)
    if rc2 == 0 and os.path.exists(loc + ".tmp"):
        os.replace(loc + ".tmp", loc)
        with tarfile.open(loc) as t:
            t.extractall(os.path.join(STORE, job["name"]))
    else:
        log(job, f"download failed: {' '.join(out2.split())[-300:]}")
    proc, n, done = m.group(1), int(m.group(2)), int(m.group(3))
    log(job, f"runtime process {proc}, saved replicates on runtime {n}, local {len(local_rds(job))}, done {done}")
    return proc, n, done


def main():
    os.makedirs(STORE, exist_ok=True)
    log(None, f"orchestrator start, interval {INTERVAL}s, jobs {[j['name'] for j in JOBS]}")
    finished = set()
    relaunches = {j["name"]: 0 for j in JOBS}
    # a runtime launched by this process that disappears before any new replicate reached the local store is a
    # stall; after two stalls in a row the job stops (marker NOPROGRESS) instead of cycling runtimes that never
    # finish a replicate. A failed `colab new` (e.g. 503, no TPU free) is retried next cycle and is not counted.
    at_launch = {j["name"]: load_state(j) for j in JOBS}
    stalls = {j["name"]: 0 for j in JOBS}
    while len(finished) < len(JOBS):
        for job in JOBS:
            if job["name"] in finished:
                continue
            if os.path.exists(os.path.join(STORE, job["name"], "FINISHED")):
                finished.add(job["name"]); continue
            if not alive(job):
                if at_launch[job["name"]] is not None:
                    gained = gained_since(job, at_launch[job["name"]])
                    stalls[job["name"]] = 0 if gained > 0 else stalls[job["name"]] + 1
                    log(job, f"runtime gone; {gained} replicate(s) gained since its launch, stalls {stalls[job['name']]}")
                    at_launch[job["name"]] = None
                    save_state(job, None)
                    if stalls[job["name"]] >= 2:
                        open(os.path.join(STORE, job["name"], "NOPROGRESS"), "w").write(now() + "\n")
                        log(job, "giving up: two runtimes in a row ended with no replicate finished")
                        finished.add(job["name"]); continue
                log(job, "no live runtime; creating one")
                if not setup_and_launch(job):
                    colab("stop", "-s", job["session"], timeout=120)
                    continue
                at_launch[job["name"]] = base_now(job)
                save_state(job, at_launch[job["name"]])
            elif at_launch[job["name"]] is None:   # a runtime launched by an earlier run of this script
                at_launch[job["name"]] = base_now(job)
                save_state(job, at_launch[job["name"]])
            r = sync(job)
            if r is None:
                continue
            proc, n, done = r
            if done:
                open(os.path.join(STORE, job["name"], "FINISHED"), "w").write(now() + "\n")
                colab("stop", "-s", job["session"], timeout=120)
                log(job, "runner finished; runtime stopped")
                finished.add(job["name"])
            elif proc in ("gone", "Z"):
                relaunches[job["name"]] += 1
                log(job, f"runner process ended without the done marker (relaunch {relaunches[job['name']]})")
                colab("stop", "-s", job["session"], timeout=120)
                if relaunches[job["name"]] > 3:
                    open(os.path.join(STORE, job["name"], "FAILED"), "w").write(now() + "\n")
                    log(job, "giving up after 3 relaunches; see log/runner.log")
                    finished.add(job["name"])
            elif gained_since(job, at_launch[job["name"]]) >= REFRESH:
                old, gained = job["session"], gained_since(job, at_launch[job["name"]])
                job["session"] = other_session(job)
                log(job, f"runtime {old} has saved {gained} replicates; refreshing on new runtime {job['session']}")
                if setup_and_launch(job):
                    colab("stop", "-s", old, timeout=120)
                    at_launch[job["name"]] = base_now(job)
                    save_state(job, at_launch[job["name"]])
                    log(job, f"refreshed: {job['session']} resumes from {len(at_launch[job['name']])} replicates; {old} stopped")
                else:
                    colab("stop", "-s", job["session"], timeout=120)
                    job["session"] = old
                    log(job, f"refresh deferred: no new runtime; {old} keeps running")
        rc, out = colab("usage", timeout=120)
        log(None, "usage: " + " | ".join(l.strip() for l in out.splitlines() if l.strip()))
        if "--once" in ARG or len(finished) == len(JOBS):
            break
        time.sleep(INTERVAL)
    log(None, "orchestrator end")


if __name__ == "__main__":
    main()
