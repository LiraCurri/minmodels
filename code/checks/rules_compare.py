"""Selection rules of Algorithm A+ compared at equal budget, on the three samples.

Per point: Algorithm A's answer (b3A), the reference search's best (h_best), the targeted repair's answer, the classifier score and the
multiplicity class. Algorithm A+ with a rule recovers a miss when min(A, repair, deep if selected) <= h_best.
Scores: H<=5 out-of-fold (recomputed here as in analysis.ipynb, cell 12), held-out samples from results/final_flags_heldout.csv (stored).
Costs: share of points searched, and mean time per point on the benchmark points (B5, B6u), as in the paper.
Writes results/rules_*.csv and prints the tables. Run from the repository root with PYTHONPATH=code/ml.
"""
import sys; sys.path[:0] = ["code/ml", "code/enumerate"]
import numpy as np, pandas as pd, json
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from features import feats, NAMES

R = 'results/'
OUT = sys.argv[1] if len(sys.argv) > 1 else 'results/checks'
import os; os.makedirs(OUT, exist_ok=True)

def clf():
    return HistGradientBoostingClassifier(class_weight='balanced', learning_rate=0.05, max_iter=300, random_state=0)

def load(s):
    d = pd.read_csv(R + f'b3_all_{s}.tsv', sep='\t')
    xi = np.array([[int(v) for v in k.split(':')] for k in d.key])
    d['mult'] = np.where((xi[:, 1] == 0) & (xi[:, 2] == 0), 3, np.where(xi[:, 1] ** 3 == 6 * xi[:, 2] ** 2, 2, 1))
    d['miss'] = d.h_best < d.b3A
    d['genuine'] = d.h_best < np.minimum(d.b3A, d.b3_ref)
    return d

def repair_heights(s):
    if s == 'B5':
        fs = ['targeted_B5_misses.tsv', 'targeted_B5_extra.tsv', 'targeted_B5_genuine.tsv', 'targeted_B5_surface.tsv', 'targeted_B5_sample.tsv']
    else:
        fs = [f'targeted_{s}.tsv']
    t = pd.concat([pd.read_csv(R + f, sep='\t') for f in fs])
    t['h_rep'] = t[['h_targeted', 'h_targeted_then_step5']].min(axis=1)
    return t.groupby('key').h_rep.min()

D = json.load(open('/dev/stdin')) if False else None
tri = __import__('joblib').load(R + 'final_triage_classifier.joblib')
DCOLS = tri['D']

data = {s: load(s) for s in ['B5', 'B6u', 'B7']}
for s, d in data.items():
    d['h_rep'] = d.key.map(repair_heights(s))
    assert d.loc[d.miss, 'h_rep'].notna().all(), s

# scores
d5 = data['B5']
X5 = np.array([feats([int(v) for v in k.split(':')]) for k in d5.key], dtype=float)[:, DCOLS]
Xg = np.c_[X5, np.log10(d5.b3A.values)]
y5 = d5.genuine.values.astype(int)
d5['score'] = cross_val_predict(clf(), Xg, y5, cv=StratifiedKFold(5, shuffle=True, random_state=0), method='predict_proba')[:, 1]
THR = float(np.quantile(d5.score, 0.95))
print('recomputed threshold', round(THR, 4), '(paper 0.4824)')
fl = pd.read_csv(R + 'final_flags_heldout.csv')
for s, lab in [('B6u', '5<H<=6'), ('B7', '6<H<=7')]:
    m = fl[fl['sample'] == lab].set_index('key').score
    data[s]['score'] = data[s].key.map(m)
    assert data[s].score.notna().all()
# exploratory: the classifier with the multiplicity class as an extra feature (trained on H<=5 only)
def with_mult(s):
    d = data[s]; X = np.array([feats([int(v) for v in k.split(':')]) for k in d.key], dtype=float)[:, DCOLS]
    return np.c_[X, np.log10(d.b3A.values), d.mult.values]
Xm5 = with_mult('B5')
d5['score_m'] = cross_val_predict(clf(), Xm5, y5, cv=StratifiedKFold(5, shuffle=True, random_state=0), method='predict_proba')[:, 1]
cm = clf().fit(Xm5, y5)
for s in ['B6u', 'B7']:
    data[s]['score_m'] = cm.predict_proba(with_mult(s))[:, 1]

for s, d in data.items():
    d[['key', 'mult', 'miss', 'genuine', 'b3A', 'b3_ref', 'h_best', 'h_rep', 'score', 'score_m']].to_csv(f'{OUT}/scores_{s}.csv', index=False)
# benchmark times
bench = {}
for s, f in [('B5', 'benchmark.tsv'), ('B6u', 'benchmark_B6u.tsv')]:
    b = pd.read_csv(R + f, sep='\t'); b['tA'] = b.t_step14 + b.t_step5; bench[s] = b.set_index('key')

def evaluate(d, sel, s, name):
    best = np.minimum(d.b3A, d.h_rep.fillna(np.inf))
    best = np.where(sel, np.minimum(best, d.h_best), best)
    rec = (best <= d.h_best)
    out = dict(sample=s, rule=name, searched=round(100 * sel.mean(), 1),
               misses=f"{int(rec[d.miss].sum())}/{int(d.miss.sum())}", misses_pct=round(100 * rec[d.miss].mean(), 1),
               genuine=f"{int(rec[d.genuine].sum())}/{int(d.genuine.sum())}", genuine_pct=round(100 * rec[d.genuine].mean(), 1))
    if s in bench:
        b = bench[s]; k = d.key.isin(b.index); ss = pd.Series(sel, index=d.key)[b.index]
        t = (b.tA + b.t_repair + ss.values * b.t_deep).mean() / b.tA.mean()
        out['time_x_A'] = round(t, 2)
    return out

rows = []
for s, d in data.items():
    loc = (d.mult >= 2).values
    sc = d.score.values; scm = d.score_m.values
    def top(v, q):  # top q share by score v
        return v >= np.quantile(v, 1 - q)
    share_loc = loc.mean()
    thr = THR if s == 'B5' else tri['threshold']          # held-out samples: the stored threshold t = 0.4824, as in the paper
    rules = [('classifier, t fixed (as published)', sc >= thr),
             ('exact rule (multiple fixed point)', loc),
             ('either rule', loc | (sc >= thr)),
             ('classifier, top share = exact rule', top(sc, share_loc)),
             ('locus ranked by classifier, top 5%', loc & top(np.where(loc, sc, -1), 0.05)),
             ('classifier top 2.5% + locus', loc | top(sc, 0.025)),
             ('exploratory: classifier with multiplicity, t at 95th pct', scm >= np.quantile(data['B5'].score_m, 0.95)),
             ('exploratory: classifier with multiplicity, top share = exact rule', top(scm, share_loc)),
             ('repair only (no deep search)', np.zeros(len(d), bool)),
             ('deep search everywhere', np.ones(len(d), bool))]
    for name, sel in rules:
        rows.append(evaluate(d, np.asarray(sel), s, name))
T = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(T.to_string(index=False))
T.to_csv(f'{OUT}/rules_compare.csv', index=False)

# recall curves vs share for the classifier, with the exact rule's points
curve = []
for s, d in data.items():
    for q in [0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3]:
        sel = d.score.values >= np.quantile(d.score.values, 1 - q)
        r = evaluate(d, sel, s, f'classifier top {q:.3f}'); curve.append(r)
pd.DataFrame(curve).to_csv(f'{OUT}/rules_curve.csv', index=False)
print(pd.DataFrame(curve)[['sample', 'rule', 'searched', 'misses_pct', 'genuine_pct'] + (['time_x_A'] if 'time_x_A' in curve[0] else [])].to_string(index=False))
# misses outside the locus that only the classifier catches, and vice versa
for s, d in data.items():
    loc = d.mult >= 2; cl = d.score >= (THR if s == 'B5' else tri['threshold'])
    g = d.genuine
    print(s, 'genuine misses: locus only', int((g & loc & ~cl).sum()), 'classifier only', int((g & cl & ~loc).sum()),
          'both', int((g & cl & loc).sum()), 'neither', int((g & ~cl & ~loc).sum()))
