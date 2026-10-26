"""Depth-D check of Algorithm A: is h_alg beatable by a deeper search?

For each point of a pipeline output file (run_pipeline.py), start either from Algorithm A's final model (--start final)
or from the model after step 4, where step 5 starts (--start locus, recomputed from the moduli point by descent and
steps 2-4), and search breadth-first to depth D over
    z -> z+1, z-1, -1/z, -z   and the conjugations by (p a; 0 1), (1 0; 0 p)
at p = 2, 3 and at every prime p <= --max-prime with p^2 | Res of the start model (primes above the cap are recorded,
not used). Duplicates are detected; each node keeps its parent and move, so the path to the best model is recorded.

Safety: a node budget (--max-nodes; status 'truncated' when reached), a per-point timeout (--timeout; status 'timeout'),
and every improvement is verified by recomputing the canonical invariants of the improved model (column 'verified').

Usage (from the repository root):
    PYTHONPATH=code/enumerate:code/algorithm python3 code/checks/deep_check.py \
        --pipeline results/pipeline_B5_v2.tsv --out results/deep5_B5_v2.tsv --per-shell 1000 --depth 5 --workers 8

Output columns (tab-separated, header line first):
    key H start h_start h_alg status depth_done primes_used primes_skipped best_by_depth nodes nodes_to_best
    h_best improved verified path best_model secs
best_by_depth is comma-separated, one entry per completed depth; path is the move sequence from the start model
(T+ T- S N for z+1, z-1, -1/z, -z; p{p}a{a} for (p a; 0 1); p{p}v for (1 0; 0 p)).
"""
import argparse, os, random, signal, sys, time
from multiprocessing import Pool
import cypari2   # imported before our SIGALRM handler: cypari2 (cysignals) installs its own signal handlers on import

COLS = ['key', 'H', 'start', 'h_start', 'h_alg', 'status', 'depth_done', 'primes_used', 'primes_skipped',
        'best_by_depth', 'nodes', 'nodes_to_best', 'h_best', 'improved', 'verified', 'path', 'best_model', 'secs']

class Timeout(Exception):
    pass

def _alarm(signum, frame):
    raise Timeout()

def primes_for(model, max_prime):
    import cypari2, fastinv as FI
    R = abs(FI.I6(model)); ps = {2, 3}; skipped = set()
    if R > 1:
        F = cypari2.Pari().factor(R)
        for i in range(len(F[0])):
            p, e = int(F[0][i]), int(F[1][i])
            if e >= 2 and p > 3:
                (ps if p <= max_prime else skipped).add(p)
    return sorted(ps), sorted(skipped)

def move_set(primes):
    from reduce import GENS, pmoves
    names = ['T+', 'T-', 'S', 'N']; mats = list(GENS[:4])
    for p in primes:
        for M in pmoves(p):
            mats.append(M); names.append(f'p{p}a{M[1]}' if M[0] == p else f'p{p}v')
    return mats, names

def bfs(start, D, primes, max_nodes):
    from reduce import conj, height
    mats, names = move_set(primes)
    s0 = tuple(start); parent = {s0: None}; frontier = [s0]
    hb = height(start); best = s0; nodes = 0; nodes_to_best = 0; per_depth = []; status = 'complete'
    for d in range(D):
        nxt = []
        for s in frontier:
            for k, M in enumerate(mats):
                if nodes >= max_nodes:
                    status = 'truncated'; break
                c = tuple(conj(list(s), *M)); nodes += 1
                if c in parent: continue
                parent[c] = (s, k); nxt.append(c)
                h = max(abs(v) for v in c)
                if h < hb: hb, best, nodes_to_best = h, c, nodes
            if status == 'truncated': break
        if status == 'truncated': break
        per_depth.append(hb); frontier = nxt
    path = []; t = best
    while parent[t] is not None:
        t, k = parent[t]; path.append(names[k])
    return status, per_depth, nodes, nodes_to_best, hb, list(best), '.'.join(reversed(path))

def work(args):
    line, a = args
    key, H, status, hd, hl, ha, model, secs = line.rstrip('\n').split('\t')
    t = time.time(); signal.signal(signal.SIGALRM, _alarm); signal.alarm(a.timeout)
    row = dict(key=key, H=H, start=a.start, h_alg=ha, status='', depth_done=0, primes_used='', primes_skipped='',
               best_by_depth='', nodes=0, nodes_to_best=0, h_best='', improved=0, verified='', path='', best_model='', h_start='')
    try:
        import gen, fastinv as FI
        from reduce import height
        if a.start == 'final':
            m = [int(v) for v in model.split(',')]
        else:
            from descent import descend
            from reduce import small_model
            m, _ = small_model(descend([int(v) for v in key.split(':')]), use_local=False)
        row['h_start'] = height(m)
        used, skipped = primes_for(m, a.max_prime)
        row['primes_used'] = ','.join(map(str, used)); row['primes_skipped'] = ','.join(map(str, skipped))
        st, per_depth, nodes, ntb, hb, best, path = bfs(m, a.depth, used, a.max_nodes)
        row.update(status=st, depth_done=len(per_depth), best_by_depth=','.join(map(str, per_depth)), nodes=nodes,
                   nodes_to_best=ntb, h_best=hb, path=path, best_model=','.join(map(str, best)))
        row['improved'] = int(hb < int(ha))
        if hb < height(m) or row['improved']:
            row['verified'] = int(gen.canonical(FI.inv(best)) == [int(v) for v in key.split(':')])
    except (Timeout, KeyboardInterrupt):   # inside PARI calls cysignals raises AlarmInterrupt, a KeyboardInterrupt
        row['status'] = 'timeout'
    except Exception as e:
        row['status'] = f'error:{type(e).__name__}'
    finally:
        signal.alarm(0)
    row['secs'] = f'{time.time()-t:.2f}'
    return '\t'.join(str(row[c]) for c in COLS) + '\n'

def sanitise(path):
    """keep the header and complete, well-formed lines; drop a partial last line from an interrupted run"""
    if not os.path.exists(path): return set()
    good = [l for l in open(path) if l.endswith('\n') and len(l.rstrip('\n').split('\t')) == len(COLS)]
    with open(path, 'w') as f: f.writelines(good)
    return {l.split('\t', 1)[0] for l in good if not l.startswith('key\t')}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pipeline', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--per-shell', type=int, default=1000); ap.add_argument('--depth', type=int, default=5)
    ap.add_argument('--start', choices=['final', 'locus'], default='final')
    ap.add_argument('--max-prime', type=int, default=13); ap.add_argument('--max-nodes', type=int, default=2_000_000)
    ap.add_argument('--timeout', type=int, default=600)
    ap.add_argument('--workers', type=int, default=os.cpu_count()); ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    shells = {0: [], 1: [], 2: [], 3: []}
    for line in open(a.pipeline):
        f = line.rstrip('\n').split('\t')
        if not line.endswith('\n') or len(f) != 8 or f[2] != 'ok': continue
        H = float(f[1]); shells[0 if H <= 2 else 1 if H <= 3 else 2 if H <= 4 else 3].append(line)
    rng = random.Random(a.seed); todo = []
    for sh, pts in shells.items():
        pts.sort(); rng.shuffle(pts); todo += pts[:a.per_shell]
        print(f'shell {sh}: {len(pts)} available, {min(len(pts), a.per_shell)} selected', file=sys.stderr)
    done = sanitise(a.out)
    todo = [l for l in todo if l.split('\t', 1)[0] not in done]
    print(f'{len(done)} already done, {len(todo)} to do; depth {a.depth}, start {a.start}, primes <= {a.max_prime}, '
          f'max {a.max_nodes} nodes, timeout {a.timeout}s, {a.workers} workers', file=sys.stderr)
    new = not os.path.exists(a.out) or os.path.getsize(a.out) == 0
    t0 = time.time(); n = 0
    import gc; gc.collect(); gc.freeze()
    with open(a.out, 'a') as out, Pool(a.workers, maxtasksperchild=50) as pool:
        if new: out.write('\t'.join(COLS) + '\n')
        for r in pool.imap_unordered(work, [(l, a) for l in todo], chunksize=2):
            out.write(r); n += 1
            if n % 100 == 0:
                out.flush(); rate = n / (time.time() - t0)
                print(f'{n}/{len(todo)}  {rate:.2f} pts/s  eta {(len(todo)-n)/rate/60:.0f} min', file=sys.stderr)
    print(f'finished {n} points in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
