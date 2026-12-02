"""Choose the points for the Sage baseline and write the descended model (step 1 of Algorithm A) of each.
Points: every miss of the three samples, and a random sample (150 per shell at H<=5, 200 per held-out sample), seed 0.
Run from the repository root."""
import sys; sys.path[:0] = ['code/enumerate', 'code/algorithm', 'code/checks']
import numpy as np, pandas as pd
from descent import descend
R = 'results/'
rng = np.random.default_rng(0)
rows = []
for s in ['B5', 'B6u', 'B7']:
    d = pd.read_csv(R + f'b3_all_{s}.tsv', sep='\t')
    d['miss'] = d.h_best < d.b3A
    if s == 'B5':
        xi = np.array([[int(v) for v in k.split(':')] for k in d.key])
        H = np.max(np.abs(xi) ** (1 / np.array([2, 2, 3, 3, 4, 6])), axis=1)
        shell = np.digitize(H, [2 + 1e-9, 3 + 1e-9, 4 + 1e-9])
        rnd = np.concatenate([rng.choice(np.where(shell == k)[0], 150, replace=False) for k in range(4)])
    else:
        rnd = rng.choice(len(d), 200, replace=False)
    pick = set(np.where(d.miss)[0]) | set(rnd)
    for i in sorted(pick):
        rows.append(dict(sample=s, key=d.key[i], random=int(i in set(rnd)), miss=int(d.miss[i]), b3A=d.b3A[i], h_best=d.h_best[i]))
P = pd.DataFrame(rows)
out = []
for r in P.itertuples():
    m = descend([int(v) for v in r.key.split(':')])
    out.append(','.join(map(str, m)))
P['descended'] = out
P.to_csv(sys.argv[1], sep='\t', index=False)
print(P.groupby('sample')[['random', 'miss']].sum(), len(P))
