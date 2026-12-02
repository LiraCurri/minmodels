"""Compare exhaustive minimal heights (from certify_enum hits) with Algorithm A's answer and the reference search's best.
Usage: python3 certify_compare.py H hits1.tsv [hits2.tsv ...]"""
import sys, numpy as np, pandas as pd
R = 'results/'
H = int(sys.argv[1])
hits = pd.concat([pd.read_csv(f, sep='\t', header=None, names=['key', 'h', 'c']) for f in sys.argv[2:]])
hmin = hits.groupby('key').h.min()
rows = []
for s in ['B5', 'B6u', 'B7']:
    d = pd.read_csv(R + f'b3_all_{s}.tsv', sep='\t')
    d['hit'] = d.key.map(hmin)                           # smallest height <= H found by the enumeration; NaN: h_min > H
    best_known = d[['b3A', 'h_best']].min(axis=1)       # a verified model of this height exists
    # certified h_min: the enumeration's minimum if it found one; otherwise H+1 when a verified model of height H+1 is known
    d['hmin'] = d.hit.where(d.hit.notna(), np.where(best_known == H + 1, H + 1, np.nan))
    cert = d.hmin.notna()
    bad_A = cert & (d.hmin < d.b3A); bad_ref = cert & (d.hmin < d.h_best); bad_both = cert & (d.hmin < best_known)
    rows.append(dict(sample=s, points=len(d), certified=int(cert.sum()), hmin_le_4=int((d.hmin <= 4).sum()), hmin_eq_5=int((d.hmin == 5).sum()),
                     A_above_hmin=int(bad_A.sum()), ref_above_hmin=int(bad_ref.sum()), both_above_hmin=int(bad_both.sum())))
    for lab, m in [('Algorithm A above h_min', bad_A), ('reference above h_min', bad_ref), ('both above h_min', bad_both)]:
        if m.any():
            print(s, lab + ':'); print(d.loc[m, ['key', 'b3A', 'h_best', 'hmin', 'primes_used']].to_string(index=False))
print(pd.DataFrame(rows).to_string(index=False))
