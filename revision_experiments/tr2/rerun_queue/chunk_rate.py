"""Replicates per minute of one job's log, per run segment (a segment starts at each 'driver ...' header line).
Rate = replicates done in the segment / minutes the segment's last chunk reports (per block, the runner's clock
restarts at each block)."""
import re, sys
log = sys.argv[1]
seg = -1; data = {}
for line in open(log, encoding='utf-8', errors='replace'):
    m = re.match(r'driver .*cores (\d+), chunk (\d+)', line)
    if m: seg += 1; data[seg] = {'cores': int(m[1]), 'chunk': int(m[2]), 'blocks': {}}; continue
    m = re.match(r'\[runner\] block (\d+) reps (\d+)-(\d+) done \(([\d.]+) min\)', line)
    if m and seg >= 0:
        b = data[seg]['blocks'].setdefault(int(m[1]), [0, 0.0])
        b[0] += int(m[3]) - int(m[2]) + 1; b[1] = float(m[4])
for s, d in data.items():
    for b, (n, t) in d['blocks'].items():
        print(f"segment {s}: cores {d['cores']} chunk {d['chunk']} block {b}: {n} replicates in {t} min -> {n / t:.0f} per min" if t else f"segment {s}: block {b}: {n} replicates, time 0")
