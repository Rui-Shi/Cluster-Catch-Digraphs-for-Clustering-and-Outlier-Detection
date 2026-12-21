"""Remaining queue jobs by group, with estimated hours. Reads run_queue_jobs.csv and run_queue.log."""
import csv, collections, sys
rows = list(csv.DictReader(open('run_queue_jobs.csv', newline='')))
done = {r['job_id']: r for r in csv.DictReader(open('run_queue.log', newline=''))}
def num(x):
    try: return float(x)
    except Exception: return None
g = collections.OrderedDict()
for r in rows:
    a = g.setdefault(r['group'], dict(jobs=0, est=0.0, unk=0, rem=0, rem_est=0.0, rem_unk=0, used_s=0.0))
    e = num(r['est_hours'])
    a['jobs'] += 1
    if e is None: a['unk'] += 1
    else: a['est'] += e
    if r['job_id'] in done:
        a['used_s'] += float(done[r['job_id']]['seconds'])
    else:
        a['rem'] += 1
        if e is None: a['rem_unk'] += 1
        else: a['rem_est'] += e
print('group | jobs | est_h | unknown | done_seconds | remaining | remaining_est_h | remaining_unknown')
for k, a in g.items():
    print(f"{k} | {a['jobs']} | {a['est']:.2f} | {a['unk']} | {a['used_s']:.0f} | {a['rem']} | {a['rem_est']:.2f} | {a['rem_unk']}")
print('TOTAL remaining est h:', round(sum(a['rem_est'] for a in g.values()), 2), 'unknown jobs:', sum(a['rem_unk'] for a in g.values()))
if '-v' in sys.argv:
    for r in rows:
        if r['job_id'] not in done and not r['job_id'].startswith(('G-', 'U-', 'M-')):
            print(r['order'], r['job_id'], r['group'], r['est_hours'], '|', r['args'][:150], '| needs', r['needs'], '|', r['notes'][:110])
