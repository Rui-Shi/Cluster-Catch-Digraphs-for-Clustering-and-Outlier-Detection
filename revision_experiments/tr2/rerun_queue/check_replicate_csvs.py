"""Integrity of every per-replicate CSV under descend_rerun: header, 7 fields per row, numeric, file ends in a newline,
no duplicate (block, rep). Reports the state of each unfinished file (no .done beside it)."""
import csv, os, sys
base = 'wt_rerun/revision_experiments/results/tr2/descend_rerun'
HDR = ['block', 'rep', 'smin', 'TPR', 'TNR', 'BA', 'F2']
bad = 0; n = 0
for d, _, fs in os.walk(base):
    for f in fs:
        if not f.endswith('.csv') or ('sim_replicates' not in d and 'gate' not in d): continue
        p = os.path.join(d, f); n += 1
        raw = open(p, 'rb').read()
        rows = list(csv.reader(raw.decode().splitlines()))
        probs = []
        if not raw.endswith(b'\n'): probs.append('no final newline')
        if rows[0] != HDR: probs.append('header ' + str(rows[0]))
        seen = set()
        for i, r in enumerate(rows[1:], 2):
            if len(r) != 7: probs.append(f'line {i}: {len(r)} fields'); continue
            try: [float(x) for x in r[3:]]; k = (int(r[0]), int(r[1]))
            except ValueError: probs.append(f'line {i}: not numeric'); continue
            if k in seen: probs.append(f'line {i}: duplicate {k}')
            seen.add(k)
        done = os.path.exists(p[:-4] + '.done')
        if probs or not done:
            per = {}
            for b, r in seen: per[b] = per.get(b, 0) + 1
            print(('BAD ' if probs else 'open') + ' ' + os.path.relpath(p, base), '| rows per block', per, '|', probs[:3])
        bad += bool(probs)
print(f'{n} files checked, {bad} with problems')
sys.exit(1 if bad else 0)
