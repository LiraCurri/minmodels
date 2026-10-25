"""Depth-D check of Algorithm A: is h_alg beatable by a deeper search?

For each point of a pipeline output file (results of run_pipeline.py), start from the final model returned by
Algorithm A and run a breadth-first search to depth D (default 5) over the moves of step 5
(z -> z+1, z-1, -1/z, -z and the conjugations by (p a; 0 1), (1 0; 0 p)), at p = 2, 3 AND at every prime p with
p^2 | Res of the starting model -- unlike step 5, which moves only at 2 and 3 -- with duplicate detection.
Records the best height found at each depth and the number of nodes (conjugations evaluated) at which it was found,
so the same output is the breadth-first baseline curve for the learned search (T3).

Usage (from the repository root):
    PYTHONPATH=code/enumerate:code/algorithm python3 code/checks/deep_check.py \
        --pipeline results/pipeline_B5_v2.tsv --out results/deep5_B5_v2.tsv --per-shell 1000 --depth 5 --workers 8
Resumable like run_pipeline.py. Output columns:
    key, H, h_alg, best_d1, ..., best_dD, nodes_total, nodes_to_best, best_model, secs
"""
import argparse, os, random, sys, time
from multiprocessing import Pool

def search_primes(model):
    """2, 3 and every prime p with p^2 | Res (the primes where the minimal-resultant locus can be a segment)"""
    import cypari2, fastinv as FI
    R = abs(FI.I6(model)); ps = {2, 3}
    if R > 1:
        F = cypari2.Pari().factor(R)
        ps |= {int(F[0][i]) for i in range(len(F[0])) if int(F[1][i]) >= 2}
    return sorted(ps)

def bfs(model, D, primes=None):
    from reduce import conj, height, GENS, pmoves
    primes = primes or search_primes(model)
    moves = GENS[:4] + [M for p in primes for M in pmoves(p)]
    best = list(model); hb = height(model); seen = {tuple(model)}; frontier = [list(model)]
    nodes = 0; nodes_to_best = 0; per_depth = []
    for d in range(D):
        nxt = []
        for s in frontier:
            for M in moves:
                c = conj(s, *M); nodes += 1; t = tuple(c)
                if t in seen: continue
                seen.add(t); nxt.append(c)
                h = height(c)
                if h < hb: hb, best, nodes_to_best = h, c, nodes
        per_depth.append(hb); frontier = nxt
    return per_depth, nodes, nodes_to_best, best

def work(args):
    line, D = args
    key, H, status, hd, hl, ha, model, secs = line.rstrip('\n').split('\t')
    t = time.time()
    m = [int(v) for v in model.split(',')]
    per_depth, nodes, ntb, best = bfs(m, D)
    return f"{key}\t{H}\t{ha}\t" + "\t".join(map(str, per_depth)) + f"\t{nodes}\t{ntb}\t{','.join(map(str, best))}\t{time.time()-t:.2f}\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pipeline', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--per-shell', type=int, default=1000); ap.add_argument('--depth', type=int, default=5)
    ap.add_argument('--workers', type=int, default=os.cpu_count()); ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    shells = {0: [], 1: [], 2: [], 3: []}
    for line in open(a.pipeline):
        f = line.rstrip('\n').split('\t')
        if len(f) < 8 or f[2] != 'ok': continue
        H = float(f[1]); shells[0 if H <= 2 else 1 if H <= 3 else 2 if H <= 4 else 3].append(line)
    rng = random.Random(a.seed); todo = []
    for sh, pts in shells.items():
        pts.sort(); rng.shuffle(pts); todo += pts[:a.per_shell]
        print(f'shell {sh}: {len(pts)} available, {min(len(pts), a.per_shell)} selected', file=sys.stderr)
    done = set()
    if os.path.exists(a.out):
        done = {l.split('\t', 1)[0] for l in open(a.out) if l.strip()}
    todo = [l for l in todo if l.split('\t', 1)[0] not in done]
    print(f'{len(done)} already done, {len(todo)} to do, depth {a.depth}, {a.workers} workers', file=sys.stderr)
    t0 = time.time(); n = 0
    with open(a.out, 'a') as out, Pool(a.workers) as pool:
        for r in pool.imap_unordered(work, [(l, a.depth) for l in todo], chunksize=4):
            out.write(r); n += 1
            if n % 100 == 0:
                out.flush(); rate = n / (time.time() - t0)
                print(f'{n}/{len(todo)}  {rate:.2f} pts/s  eta {(len(todo)-n)/rate/60:.0f} min', file=sys.stderr)
    print(f'finished {n} points in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
