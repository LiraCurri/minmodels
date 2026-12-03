"""Compare the resultants of Algorithm A's model and Sage's model where Algorithm A's is smaller.

Sage's reduced_form() searches for the smallest model among the models of minimal resultant. Where Algorithm A
returns a smaller model, this script checks whether that model has a larger resultant than Sage's (so it lies off
the minimal-resultant locus) or the same one.

Reads results/checks/sage_merged.csv.gz and results/b3_all_{B5,B6u,B7}.tsv; run from the repository root:
    python3 code/checks/sage_resultants.py
"""
import pandas as pd
import sympy as sp


def resultant(c):
    """|Res(f0, f1)| of the binary cubics with coefficients c[0:4] and c[4:8], by the Sylvester matrix."""
    a, b = c[:4], c[4:]
    rows = [[0] * i + a + [0] * (2 - i) for i in range(3)] + [[0] * i + b + [0] * (2 - i) for i in range(3)]
    return abs(sp.Matrix(rows).det())


def parse(s):
    return [int(t) for t in s.split(',')]


d = pd.read_csv('results/checks/sage_merged.csv.gz')
d = d[d.h_reduced.notna()]
b = pd.concat([pd.read_csv(f'results/b3_all_{s}.tsv', sep='\t').assign(sample=s) for s in ['B5', 'B6u', 'B7']])
m = d.merge(b[['sample', 'key', 'model']].rename(columns={'model': 'model_A'}), on=['sample', 'key'], how='left')
assert (m.model_A.map(lambda s: max(map(abs, parse(s)))) == m.b3A).all(), 'model_A must have height b3A'
m['res_A'] = m.model_A.map(lambda s: resultant(parse(s)))
m['res_sage'] = m.model.map(lambda s: resultant(parse(s)))

smaller = m[m.b3A < m.h_reduced]
print(f'points where Sage finished: {len(m)}; Algorithm A smaller than Sage: {len(smaller)}')
print(f'  of these, Algorithm A model has larger resultant: {(smaller.res_A > smaller.res_sage).sum()}, '
      f'equal: {(smaller.res_A == smaller.res_sage).sum()}, smaller: {(smaller.res_A < smaller.res_sage).sum()}')
for flag in ['random', 'miss']:
    g = smaller[smaller[flag] == 1]
    print(f'  {flag}: {len(g)}; larger resultant {(g.res_A > g.res_sage).sum()}, equal {(g.res_A == g.res_sage).sum()}')
equal = m[m.b3A == m.h_reduced]
print(f'equal heights: {len(equal)}; same resultant: {(equal.res_A == equal.res_sage).sum()}')
