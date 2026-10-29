"""Reconcile the greedy / genuine split with Algorithm A's own move set.

The reference search (deep_check.py) records b3_ref, the best height within depth 3 of the step-4 model, over z+1, z-1, -1/z, -z and the
p-adic moves at 2, 3 and every prime p <= 13 with p^2 | Res. Step 5 of Algorithm A (as published, and in its first-improvement variant) moves only at 2 and 3.
For every miss of the first-improvement implementation (improved == 1), or with --all for every point, this script recomputes, from the
step-4 model and with exactly step 5's eleven moves:
  b3A1  the best height in one ball of radius 3 (directly comparable with b3_ref; equal to it when the search moved only at 2 and 3)
  b3A   step 5 as published in [m3, Alg. 7.1]: the best of the depth-3 ball, repeated while it improves (reduce.local_search_best);
        its model is written to the column model and verified by recomputing the canonical invariants (column verified);
        with --all, b3A is the height Algorithm A returns as published, at every point
Usage (repository root):
  PYTHONPATH=code/enumerate:code/algorithm:code/checks:code/ml python3 code/checks/b3_check.py \
      --deep results/deep5_B5_v3_locus_all.tsv --out results/b3_check_B5.tsv --workers 12
"""
import argparse, os, sys, time
from multiprocessing import Pool

def ball_best(q, depth=3):
    from reduce import conj, height, pmoves, GENS
    moves = GENS[:4] + pmoves(2) + pmoves(3)
    frontier = [q]; seen = {tuple(q)}; best = q
    for _ in range(depth):
        nxt = []
        for s in frontier:
            for M in moves:
                c = conj(s, *M); t = tuple(c)
                if t in seen: continue
                seen.add(t); nxt.append(c)
                if height(c) < height(best): best = c
        frontier = nxt
    return best

def work(row):
    key, h_alg, h_best, b3_ref, primes = row
    try:
        from descent import descend
        from reduce import small_model, height, local_search_best
        import fastinv as FI, gen
        v = [int(u) for u in key.split(':')]
        m4, _ = small_model(descend(v), use_local=False)
        b1 = height(ball_best(m4, 3)); bA, _ = local_search_best(m4, 3)
        ok = int(gen.canonical(FI.inv(bA)) == v)                # certificate: Algorithm A's model lies in the class
        status = 'ok' if ok else 'unverified'                   # a model that fails verification is never reported as ok
        return f"{key}\t{h_alg}\t{h_best}\t{b3_ref}\t{b1}\t{height(bA)}\t{primes}\t{','.join(map(str, bA))}\t{ok}\t{status}\n"
    except Exception as e:
        return f"{key}\t{h_alg}\t{h_best}\t{b3_ref}\t\t\t{primes}\t\t\terror:{type(e).__name__}\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--deep', required=True); ap.add_argument('--out', required=True); ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--all', action='store_true', help='every point, not only the misses of the first-improvement implementation')
    a = ap.parse_args(); rows = []
    with open(a.deep) as f:
        cols = f.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(cols)}
        for line in f:
            r = line.rstrip('\n').split('\t')
            if len(r) != len(cols) or r[ix['status']] not in ('complete', 'truncated') or (not a.all and r[ix['improved']] != '1'): continue
            bbd = [x for x in r[ix['best_by_depth']].split(',') if x]
            b3 = int(float(bbd[2])) if len(bbd) > 2 else int(r[ix['h_alg']])
            rows.append((r[ix['key']], int(r[ix['h_alg']]), int(r[ix['h_best']]), b3, r[ix['primes_used']]))
    print(f'{len(rows)} points', file=sys.stderr); t0 = time.time()
    with open(a.out, 'w') as out, Pool(a.workers, maxtasksperchild=100) as pool:
        out.write('key\th_alg\th_best\tb3_ref\tb3A1\tb3A\tprimes_used\tmodel\tverified\tstatus\n')
        for r in pool.imap_unordered(work, rows, chunksize=4): out.write(r)
    print(f'finished in {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    import pandas as pd
    t = pd.read_csv(a.out, sep='\t'); t = t[t.status == 'ok']
    if a.all:
        print(f'published Algorithm A (b3A) on all {len(t)} points: misses against the reference {int((t.b3A > t.h_best).sum())} '
              f'| below the reference {int((t.b3A < t.h_best).sum())} | smaller than the first-improvement answer {int((t.b3A < t.h_alg).sum())} '
              f'| larger than it {int((t.b3A > t.h_alg).sum())} | misses where the first-improvement answer reached the reference '
              f'{int(((t.b3A > t.h_best) & (t.h_alg <= t.h_best)).sum())}')
        t = t[t.h_best < t.h_alg]
    greedy_ref = t.b3_ref < t.h_alg; genuine_ref = t.h_best < t[['h_alg', 'b3_ref']].min(axis=1)
    greedy_A = t.b3A1 < t.h_alg; genuine_A = t.h_best < t[['h_alg', 'b3A1']].min(axis=1)
    resolved = t.b3A <= t.h_best
    print(f'misses {len(t)} | b3A1 differs from b3_ref on {int((t.b3A1 != t.b3_ref).sum())} '
          f'(on points moving only at 2,3: {int(((t.b3A1 != t.b3_ref) & (t.primes_used == "2,3")).sum())})')
    print(f'greedy: reference {int(greedy_ref.sum())}, step-5 moves {int(greedy_A.sum())} | genuine: reference {int(genuine_ref.sum())}, '
          f'step-5 moves {int(genuine_A.sum())} | changed label: {int((genuine_ref != genuine_A).sum())}')
    print(f'step 5 as published (best of depth 3, repeated, moves at 2,3 only) reaches the best of the reference search on {int(resolved.sum())} misses; '
          f'below it on {int((t.b3A < t.h_best).sum())}')

if __name__ == '__main__':
    main()
