"""Algorithm A with a different step 4, against the stored reference search (the experiment requested in review, M1).

For each selected point, run steps 1-4 of Algorithm A with each step-4 variant of code/algorithm/step4_variants.py --
  float    reduce.py as used for the paper (double precision; the point of the fixed-point quartic with the 1e-12 cutoff)
  hp       60 significant digits when a coefficient exceeds 1e9, as specified in [m3, Alg. 7.1(4)]
  replace  that point of the fixed-point quartic replaced by the covariant point of Hutz and Stoll of the period-two form Phi_2^*
  add      the covariant point of Phi_2^* added to the covariant points of reduce.py
-- then step 5 as published (reduce.local_search_best) from the model after step 4, and verify every final model. The output records the heights
after step 4 and after step 5 for each variant, whether the step-4 model differs from the float one, whether Phi_2^* is stable, and the stored
answer of Algorithm A (b3A) and best height of the reference search (h_best), so that the miss rates can be compared variant by variant.

  PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/step4_check.py \\
      --deep results/deep5_B6_56u_locus.tsv --b3 results/b3_all_B6u.tsv --select locus --out results/step4_B6u.tsv --workers 12
--select locus: every point with a multiple fixed point (xi1^3 = 6 xi2^2); misses: every miss of Algorithm A; sample: --n random points.
--redo: recompute only the rows of an existing --out file whose status is not ok, and rewrite the file with them.
"""
import argparse, os, random, sys, time
from multiprocessing import Pool
VARIANTS = ['v1', 'float', 'hp', 'replace', 'add']          # v1, step 4 of [m3, arXiv v1], is Algorithm A as used; the others are compared with it
OTHERS = VARIANTS[1:]
COLS = ['key', 'mult', 'h_A_stored', 'h_best'] + [f'h4_{v}' for v in VARIANTS] + [f'hA_{v}' for v in VARIANTS] + \
       [f'm4_differs_{v}' for v in OTHERS] + ['phi2_stable', 'verified', 'secs', 'status']

def mult(v):
    return 2 if (v[1] == 0 and v[2] == 0) else (1 if v[1] ** 3 == 6 * v[2] ** 2 else 0)

def work(row):
    key, hA_stored, h_best = row; t = time.time(); v = [int(u) for u in key.split(':')]
    try:
        from descent import descend
        import reduce as R, step4_variants as V, gen, fastinv as FI
        q = descend(v); m4 = {}; out = {}
        for var in VARIANTS: m4[var], _ = V.small_model_variant(q, var)
        verified = 1
        for var in VARIANTS:
            if var != 'v1' and m4[var] == m4['v1']: out[var] = out['v1']; continue
            mA, _ = R.local_search_best(m4[var], 3)
            verified &= int(gen.canonical(FI.inv(mA)) == v); out[var] = R.height(mA)
        stable = int(V.is_stable(V.phi2_star(m4['v1'])))
        vals = [key, mult(v), hA_stored, h_best] + [R.height(m4[x]) for x in VARIANTS] + [out[x] for x in VARIANTS] + \
               [int(m4[x] != m4['v1']) for x in OTHERS] + [stable, verified, f'{time.time()-t:.2f}', 'ok' if verified else 'unverified']
    except Exception as e:
        vals = [key, mult(v), hA_stored, h_best] + [''] * (2 * len(VARIANTS) + len(OTHERS) + 2) + [f'{time.time()-t:.2f}', f'error:{type(e).__name__}']
    return '\t'.join(map(str, vals)) + '\n'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--deep', required=True); ap.add_argument('--b3', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--select', default='locus', choices=['locus', 'misses', 'sample']); ap.add_argument('--n', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=0); ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--redo', action='store_true', help='recompute only the rows of --out whose status is not ok')
    a = ap.parse_args()
    import pandas as pd
    b3 = pd.read_csv(a.b3, sep='\t'); b3 = b3[b3.status == 'ok'].set_index('key').b3A
    dp = pd.read_csv(a.deep, sep='\t', dtype=str); dp = dp[dp.status.isin(['complete', 'truncated'])]
    rows = [(k, int(b3[k]), int(float(hb))) for k, hb in zip(dp.key, dp.h_best) if k in b3.index]
    if a.select == 'locus': rows = [r for r in rows if mult([int(u) for u in r[0].split(':')]) > 0]
    elif a.select == 'misses': rows = [r for r in rows if r[2] < r[1]]
    else: random.Random(a.seed).shuffle(rows); rows = rows[:a.n]
    keep = []
    if a.redo:
        old = pd.read_csv(a.out, sep='\t', dtype=str); bad = set(old.key[old.status != 'ok'])
        keep = ['\t'.join(r) + '\n' for r in old[old.status == 'ok'][COLS].fillna('').values.tolist()]
        rows = [r for r in rows if r[0] in bad]
    print(f'{len(rows)} points', file=sys.stderr); t0 = time.time()
    with open(a.out, 'w') as f, Pool(a.workers, maxtasksperchild=50) as pool:
        f.write('\t'.join(COLS) + '\n')
        for line in keep: f.write(line)
        for i, line in enumerate(pool.imap_unordered(work, rows, chunksize=4), 1):
            f.write(line)
            if i % 500 == 0: print(f'{i}/{len(rows)}  {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    t = pd.read_csv(a.out, sep='\t'); t = t[t.status == 'ok']
    print(f'finished in {(time.time()-t0)/60:.1f} min; {len(t)} points ok, Phi_2^* stable on {t.phi2_stable.mean():.1%}')
    for var in VARIANTS:
        miss = t.h_best < t[f'hA_{var}']; beats = t[f'hA_{var}'] < t.h_best
        diff = '' if var == 'v1' else f', step-4 model differs from v1 on {int(t[f"m4_differs_{var}"].sum())}'
        print(f'{var:8s} misses {int(miss.sum())}/{len(t)} ({miss.mean():.2%}), below the reference on {int(beats.sum())}{diff}')
    print(f'v1 reproduces the stored answer of Algorithm A on {int((t.hA_v1 == t.h_A_stored).sum())}/{len(t)}')

if __name__ == '__main__':
    main()
