"""Compare the queue's per-replicate CSV (22 workers) with the scratch rerun at 24 workers. Row-for-row, exact strings."""
import csv, sys
rel = 'simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/Gaussian/10d/10d_2cls_n50_cont5%.csv'
a = list(csv.reader(open('wt_rerun/revision_experiments/results/tr2/descend_rerun/sim_replicates/' + rel, newline='')))
b = list(csv.reader(open('work/invariance_w24/' + rel, newline='')))
key = lambda r: (int(r[0]), int(r[1]))
ha, hb = a[0], b[0]
ra, rb = sorted(a[1:], key=key), sorted(b[1:], key=key)
print('header equal:', ha == hb, ha)
print('rows:', len(ra), len(rb))
diff = [(x, y) for x, y in zip(ra, rb) if x != y]
print('rows that differ (exact string compare):', len(diff))
for x, y in diff[:5]: print(' ', x, y)
sys.exit(0 if (ha == hb and len(ra) == len(rb) and not diff) else 1)
