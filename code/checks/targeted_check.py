"""Targeted repair, a component of Algorithm A+. From the model after step 4: every chain of zero to three conjugations at 2 and 3, followed by
every word of length at most two in z+1, z-1, -1/z, -z ((1+7+7^2+7^3)(1+4+4^2) = 8400 candidates); then a local search with step 5's eleven
moves from the best candidate. That final local search is the first-improvement search reduce.local_search (it moves at the first depth where an
improvement appears), not the best-of-neighbourhood step 5 of [m3, Alg. 7.1]; Algorithm A+ keeps the smallest verified candidate, so the choice
affects only how much the repair finds, never the correctness of the result.

Targeted search from the step-4 model: every chain of 1..3 moves at the primes 2 and 3 (the matrices (p a; 0 1) and diag(1, p)),
followed by every word of length <= 2 in z+1, z-1, -1/z, -z. This mirrors the improving paths of the genuine misses on the surface
xi1 = xi2 = 0 (a 2-adic step of determinant up to 8, then S and T+), at about 8,400 candidates per point instead of the ~235,000 nodes of
the depth-5 search.

Reads a deep-search result file (deep_check.py output, start = locus) and reports, per point, Algorithm A's answer, the deep-search best,
and the best model of the targeted search (and of the targeted search followed by step 5).
Usage (repository root):
  PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/targeted_check.py \
      --deep results/deep5_B5_v3_locus_all.tsv --select surface --out results/targeted_B5_surface.tsv --workers 8
  --select surface | genuine | misses | sample | keys   (keys: the points listed, one key per line, in --keys FILE)
  (sample: --n random points; genuine: the points where the deep search beats the best within
  depth 3; misses: every point where the deep search beats Algorithm A)
"""
import argparse, itertools, os, random, sys, time
from multiprocessing import Pool

def apply_word(q, w, base, conj):
    for i in w: q = conj(q, *base[i])
    return q

def targeted(m4):
    from reduce import conj, height, pmoves, GENS
    base = list(GENS[:4]); P = pmoves(2) + pmoves(3)
    words = [()] + [w for L in (1, 2) for w in itertools.product(range(4), repeat=L)]
    best = list(m4); n = 0
    for L in (0, 1, 2, 3):                      # L = 0: the words alone, from the step-4 model
        for ch in itertools.product(range(len(P)), repeat=L):
            q = m4
            for i in ch: q = conj(q, *P[i])
            for w in words:
                c = apply_word(q, w, base, conj); n += 1
                if height(c) < height(best): best = c
    return best, n

def work(row):
    key, h_alg, h_best, best_d3 = row
    t = time.time()
    try:
        from descent import descend
        from reduce import small_model, local_search, height
        v = [int(u) for u in key.split(':')]
        m4, _ = small_model(descend(v), use_local=False)
        import gen, fastinv as FI
        tb, n = targeted(m4)
        m5 = local_search(tb, depth=3); best = m5 if height(m5) <= height(tb) else tb
        ok = int(gen.canonical(FI.inv(best)) == v)               # certificate: the repaired model lies in the class
        status = 'ok' if ok else 'unverified'                    # a model that fails verification is rejected, never reported as ok
        return (f"{key}\t{h_alg}\t{h_best}\t{best_d3}\t{height(m4)}\t{height(tb)}\t{height(best)}\t{n}\t{time.time()-t:.2f}\t"
                f"{ok}\t{','.join(map(str, best))}\t{status}\n")
    except Exception as e:
        return f"{key}\t{h_alg}\t{h_best}\t{best_d3}\t\t\t\t\t{time.time()-t:.2f}\t\t\terror:{type(e).__name__}\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--deep', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--select', default='surface', choices=['surface', 'genuine', 'misses', 'sample', 'keys'])
    ap.add_argument('--keys', help='with --select keys: a file with one moduli-point key per line')
    ap.add_argument('--n', type=int, default=2000); ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    a = ap.parse_args()
    rows = []; wanted = set(l.strip() for l in open(a.keys) if l.strip()) if a.select == 'keys' else None
    with open(a.deep) as f:
        cols = f.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(cols)}
        for line in f:
            r = line.rstrip('\n').split('\t')
            if len(r) != len(cols) or r[ix['status']] not in ('complete', 'truncated'): continue
            key = r[ix['key']]; v = [int(u) for u in key.split(':')]
            ha = int(r[ix['h_alg']]); hb = int(r[ix['h_best']])
            bbd = [x for x in r[ix['best_by_depth']].split(',') if x]; b3 = int(float(bbd[2])) if len(bbd) > 2 else ha
            on = v[1] == 0 and v[2] == 0; genuine = hb < min(ha, b3)
            if a.select == 'surface' and not on: continue
            if a.select == 'genuine' and not genuine: continue
            if a.select == 'misses' and not hb < ha: continue
            if a.select == 'keys' and key not in wanted: continue
            rows.append((key, ha, hb, b3))
    if a.select == 'sample':
        random.Random(a.seed).shuffle(rows); rows = rows[:a.n]
    print(f'{len(rows)} points selected ({a.select})', file=sys.stderr)
    t0 = time.time()
    with open(a.out, 'w') as out, Pool(a.workers, maxtasksperchild=200) as pool:
        out.write('key\th_alg\th_best\tbest_d3\th_step4\th_targeted\th_targeted_then_step5\tcandidates\tsecs\tverified\tmodel\tstatus\n')
        for n, r in enumerate(pool.imap_unordered(work, rows, chunksize=4), 1):
            out.write(r)
            if n % 500 == 0: out.flush(); print(f'{n}/{len(rows)}  {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    print(f'finished in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
