#!/usr/bin/env python3
"""List of the simulated T1w/T2w surrogate chunks (data/derived/model/t1t2_surrogate_tasks.txt).

The campaign was planned as 1000 surrogates x 200 runs per condition, but only part of it was simulated
(the real map: 200 runs; per condition several hundred surrogates, some with fewer than 200 runs).
Table 1 uses every chunk that exists. One line per chunk: <cond> <surrogate index> <first seed> <last seed>,
in the order of pipeline/sim/t1t2_surrogates/run_surr_task.m (task t = line t).
"""
import os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import config as C

if not C.RAW_DIR:
    sys.exit('Set WBM_RAW_ROOT to the original project folder.')
out = os.path.join(C.RAW_DIR, 'pipelines', 't1t2_surrogates_v2', 'out')
order = {c: i for i, c in enumerate(['real', 'global', 'locE', 'locPV', 'locSST', 'th', 'ffb'])}
rows = []
for fn in os.listdir(out):
    m = re.fullmatch(r'(\w+?)_s(\d+)_(\d+)-(\d+)\.mat', fn)
    if m: rows.append((m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))))
rows.sort(key=lambda r: (order[r[0]], r[1], r[2]))
with open(os.path.join(C.DERIVED_DIR, 'model', 't1t2_surrogate_tasks.txt'), 'w') as f:
    f.write(''.join(f'{c} {s} {a} {b}\n' for c, s, a, b in rows))
print(f'{len(rows)} chunks, {sum(b - a + 1 for _, _, a, b in rows)} runs')
