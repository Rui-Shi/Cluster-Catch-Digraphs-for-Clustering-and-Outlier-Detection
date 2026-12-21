"""Status of every queue job from its done marker (not from run_queue.log)."""
import csv, os, collections
WORK = 'wt_rerun'
RERUN = os.path.join(WORK, 'revision_experiments', 'results', 'tr2', 'descend_rerun')
rows = list(csv.DictReader(open('run_queue_jobs.csv', newline='')))
st = collections.OrderedDict()
for r in rows:
    m = r['done_marker'].replace('{RERUN}', RERUN).replace('{WORK}', WORK).replace('\\', '/')
    done = os.path.exists(m)
    extra = ''
    if done and m.endswith('.done'):
        kv = dict(l.split('=', 1) for l in open(m).read().splitlines() if '=' in l)
        extra = f"reps={kv.get('reps')} rows={kv.get('rows')} cores={kv.get('cores')} tiebreak={kv.get('tiebreak')}"
    st.setdefault(r['group'], []).append((r['job_id'], done, extra))
for g, js in st.items():
    d = sum(x[1] for x in js)
    print(f"{g}: {d}/{len(js)} complete")
    for j, done, extra in js:
        if g in ('gate', 'rc_lowd', 'rk_matern_lowd') or not done:
            print('   ', 'done ' if done else 'todo ', j, extra)
