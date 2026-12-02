"""Summarise the Sage baseline against Algorithm A, Algorithm A+ (exact rule) and the reference search.
Every model Sage returns is verified by recomputing its canonical invariants. Run from the repository root."""
import sys, glob; sys.path[:0] = ['code/enumerate', 'code/algorithm']
import numpy as np, pandas as pd
from aplus import verified
W = 'results/checks/'
SUB = ''
# The raw records of the 300-point design, all under the stated protocol (60 s, one retry with prec=1000); see SAGE_PROVENANCE.md.
RAW = ['run2_protocol60s_retry.tsv', 'sage_rerun34_0.tsv', 'sage_rerun34_1.tsv', 'sage_out_0.tsv', 'sage_out_1.tsv', 'sage_out_2.tsv']
S = pd.concat([pd.read_csv(W + SUB + f, sep='\t') for f in RAW])
# the two last workers (sage_out_1, sage_out_2) overlapped on a few points: keep the first record
S = S.drop_duplicates(['sample', 'key'], keep='first')
DESIGN = pd.read_csv(W + SUB + 'sage_design.tsv', sep='\t')
assert len(S) == len(DESIGN) == 300 and set(zip(S['sample'], S.key)) == set(zip(DESIGN['sample'], DESIGN.key)), 'raw records do not match the design'
P = pd.read_csv(W + SUB + 'points.tsv', sep='\t')[['sample', 'key', 'random', 'miss']]
sc = pd.concat([pd.read_csv(W + f'scores_{s}.csv').assign(sample=s) for s in ['B5', 'B6u', 'B7']])
d = S.merge(P, on=['sample', 'key']).merge(sc, on=['sample', 'key'], suffixes=('', '_sc'))
d['locus'] = d.mult >= 2
d['A_plus'] = np.where(d.locus, np.minimum(np.minimum(d.b3A, d.h_rep.fillna(np.inf)), d.h_best), np.minimum(d.b3A, d.h_rep.fillna(np.inf)))
ok = d.status.str.startswith('ok')
d['sage_ok_verified'] = False
for i in d.index[ok]:
    m = [int(v) for v in str(d.at[i, 'model']).split(',')]
    d.at[i, 'sage_ok_verified'] = verified(m, [int(v) for v in d.at[i, 'key'].split(':')])
assert d.loc[ok, 'sage_ok_verified'].all(), d.loc[ok & ~d.sage_ok_verified, ['sample', 'key']]
d['outcome'] = np.where(ok, 'ok', np.where(d.status.str.startswith('timeout'), 'timeout', 'error'))

def summary(g, name):
    o = g[g.outcome == 'ok']
    r = dict(group=name, points=len(g), ok=len(o), timeout=int((g.outcome == 'timeout').sum()), error=int((g.outcome == 'error').sum()))
    if len(o):
        r.update(sage_lt_A=int((o.h_reduced < o.b3A).sum()), sage_eq_A=int((o.h_reduced == o.b3A).sum()), sage_gt_A=int((o.h_reduced > o.b3A).sum()),
                 sage_le_ref=int((o.h_reduced <= o.h_best).sum()), sage_le_Aplus=int((o.h_reduced <= o.A_plus).sum()),
                 sage_lt_Aplus=int((o.h_reduced < o.A_plus).sum()),
                 median_sage_over_A=round(float(np.median(o.h_reduced / o.b3A)), 3), p90_sage_over_A=round(float(np.quantile(o.h_reduced / o.b3A, 0.9)), 2),
                 median_t_sage=round(float((o.t_minmodel + o.t_reduced).median()), 2))
    return r

rows = []
for s in ['B5', 'B6u', 'B7']:
    g = d[d['sample'] == s]
    rows.append(summary(g[g.random == 1], f'{s} random'))
    rows.append(summary(g[(g.random == 1) & ~g.locus], f'{s} random, off the locus'))
    rows.append(summary(g[(g.random == 1) & g.locus], f'{s} random, on the locus'))
    rows.append(summary(g[g.miss == 1], f'{s} misses of A'))
rows.append(summary(d[d.random == 1], 'all random'))
rows.append(summary(d[(d.random == 1) & ~d.locus], 'all random, off the locus'))
rows.append(summary(d[(d.random == 1) & d.locus], 'all random, on the locus'))
rows.append(summary(d[d.miss == 1], 'all misses of A'))
rows.append(summary(d[(d.miss == 1) & d.locus], 'misses of A on the locus'))
rows.append(summary(d[(d.miss == 1) & ~d.locus], 'misses of A off the locus'))
T = pd.DataFrame(rows); pd.set_option('display.width', 250)
print(T.to_string(index=False)); T.to_csv(W + 'sage_summary.csv', index=False)
print('errors:', d[d.outcome == 'error'].status.str[:60].value_counts().to_dict())
print('outcome by multiplicity:'); print(pd.crosstab(d.mult, d.outcome))
print('prec retry used:', int((d.status == 'ok_prec1000').sum()))
print(d[(d.outcome == 'ok') & (d.h_reduced < d.A_plus)][['sample', 'key', 'b3A', 'A_plus', 'h_best', 'h_reduced']].to_string())
d.to_csv(W + 'sage_merged.csv', index=False)
