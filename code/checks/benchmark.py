"""Uniform timing benchmark: Algorithm A and every component of Algorithm A+ on the same points, machine and worker count.

For each point (drawn from a deep-search result file, so that h_best of the reference search is known), in one worker process:
  t_step14   descent and steps 2-4 of Algorithm A (the model after step 4)
  t_step5    step 5 as implemented (greedy, depth 3)              -> h_alg ;  t_A = t_step14 + t_step5
  t_best3    step 5 keeping the best model of the whole depth-3 neighbourhood, repeated while it improves -> h_best3
  t_repair   the targeted repair (chains of 1..3 moves at 2 and 3, then a word of length <= 2), then greedy step 5 -> h_repair
  t_feat     the 61 features of the moduli point (classifier inference is timed separately in the notebook; it is ~1 ms)
  t_deep     the depth-5 reference search from the model after step 4 (only with --with-deep) -> h_deep
Algorithm A+ per point: t_A + t_best3 + t_repair + t_feat + inference, plus t_deep on the flagged points.

Run with nothing else on the machine and a fixed --workers, e.g.
  PYTHONPATH=code/enumerate:code/algorithm:code/checks:code/ml python3 code/checks/benchmark.py \
      --deep results/deep5_B5_v3_locus_all.tsv results/deep5_B6_56_locus.tsv --n 1000 --with-deep --workers 8 --out results/benchmark.tsv
"""
import argparse, os, random, sys, time
from multiprocessing import Pool

def local_search_best(q, depth=3):
    from reduce import conj, height, pmoves, GENS
    moves = GENS[:4] + pmoves(2) + pmoves(3); best = q; nodes = 0
    while True:
        frontier = [best]; seen = {tuple(best)}; cand = best
        for _ in range(depth):
            nxt = []
            for s in frontier:
                for M in moves:
                    c = conj(s, *M); t = tuple(c)
                    if t in seen: continue
                    seen.add(t); nxt.append(c)
                    if height(c) < height(cand): cand = c
            frontier = nxt
        nodes += len(seen) - 1
        if height(cand) >= height(best): return best, nodes
        best = cand

def work(args):
    key, src, with_deep = args
    try:
        from descent import descend
        from reduce import small_model, local_search, height
        from targeted_check import targeted
        from features import feats
        v = [int(u) for u in key.split(':')]
        t0 = time.perf_counter(); m4, _ = small_model(descend(v), use_local=False); t1 = time.perf_counter()
        ha = height(local_search(m4, depth=3)); t2 = time.perf_counter()
        b3, n3 = local_search_best(m4, depth=3); t3 = time.perf_counter()
        tb, nc = targeted(m4); hr = height(local_search(tb, depth=3)); t4 = time.perf_counter()
        feats(v); t5 = time.perf_counter()
        hd = ''; nd = ''; td = ''
        if with_deep:
            from deep_check import bfs, primes_for
            used, _ = primes_for(m4, 13)
            st, per, nodes, ntb, hbest, best, path = bfs(m4, 5, used, 2_000_000); t6 = time.perf_counter()
            hd, nd, td = hbest, nodes, f'{t6 - t5:.4f}'
        return (f"{key}\t{src}\t{t1-t0:.4f}\t{t2-t1:.4f}\t{t3-t2:.4f}\t{t4-t3:.4f}\t{t5-t4:.5f}\t{td}\t"
                f"{height(m4)}\t{ha}\t{height(b3)}\t{min(ha, hr)}\t{hd}\t{n3}\t{nc}\t{nd}\tok\n")
    except Exception as e:
        return f"{key}\t{src}\t\t\t\t\t\t\t\t\t\t\t\t\t\t\terror:{type(e).__name__}\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--deep', nargs='+', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--n', type=int, default=1000, help='points per input file'); ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--with-deep', action='store_true'); ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args(); todo = []
    for f in a.deep:
        keys = []
        with open(f) as fh:
            cols = fh.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(cols)}
            for line in fh:
                r = line.rstrip('\n').split('\t')
                if len(r) == len(cols) and r[ix['status']] in ('complete', 'truncated'): keys.append(r[ix['key']])
        random.Random(a.seed).shuffle(keys); todo += [(k, os.path.basename(f), a.with_deep) for k in keys[:a.n]]
    print(f'{len(todo)} points, {a.workers} workers, deep search: {a.with_deep}', file=sys.stderr); t0 = time.time()
    with open(a.out, 'w') as out, Pool(a.workers, maxtasksperchild=100) as pool:
        out.write('key\tsource\tt_step14\tt_step5\tt_best3\tt_repair\tt_feat\tt_deep\th_step4\th_alg\th_best3\th_repair\th_deep\t'
                  'nodes_best3\tcandidates_repair\tnodes_deep\tstatus\n')
        for n, r in enumerate(pool.imap_unordered(work, todo, chunksize=2), 1):
            out.write(r)
            if n % 100 == 0: out.flush(); print(f'{n}/{len(todo)}  {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    print(f'finished in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
