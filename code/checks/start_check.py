"""Start-sensitivity (metamorphic) test of Algorithm A and of the miss label.

Any two rational models of a class with trivial automorphism group differ by a unique element of PGL2(Q); so taking another
rational point on the descent conic is the same as starting from a rational conjugate of the descended model. For each sampled
point we take the descended model q0 (step 1) and K random rational conjugates q_k = q0^M_k (M_k with small integer entries,
det != 0), and for each start run steps 2-4 (step-4 model), step 5 at depth 3 (h_alg), and the depth-5 search from the step-4
model (h_best, and the best within depth 3). The miss label of each start is h_best < h_alg; the genuine-miss label is
h_best < min(h_alg, best within depth 3). If Algorithm A were insensitive to the start, all rows of a point would agree.

Usage (repository root):
    PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/start_check.py \
        --pipeline results/pipeline_B5_v3.tsv --out results/start_check.tsv --per-shell 500 --starts 2 --workers 16
Output columns: key, H, start (0 = original), h_step4, h_alg, best_d3, h_best, status, secs
"""
import argparse, os, random, signal, sys, time
from multiprocessing import Pool
import cypari2   # before our SIGALRM handler (cysignals installs its own on import)

COLS = ['key', 'H', 'start', 'h_step4', 'h_alg', 'best_d3', 'h_best', 'status', 'secs']

class Timeout(Exception):
    pass

def _alarm(signum, frame):
    raise Timeout()

def random_matrix(rng, B=4):
    while True:
        a, b, c, d = (rng.randint(-B, B) for _ in range(4))
        if a * d - b * c != 0:
            return a, b, c, d

def work(args):
    key, H, a = args
    from descent import descend
    from reduce import small_model, local_search, height, conj
    from deep_check import bfs, primes_for
    rows = []; rng = random.Random(f'{key}:{a.seed}')
    signal.signal(signal.SIGALRM, _alarm); signal.alarm(a.timeout)
    try:
        q0 = descend([int(v) for v in key.split(':')])
        starts = [list(q0)] + [conj(list(q0), *random_matrix(rng)) for _ in range(a.starts)]
        for k, q in enumerate(starts):
            t = time.time()
            m4, _ = small_model(q, use_local=False)                 # steps 2-4
            ha = height(local_search(m4, depth=3))                  # step 5 at depth 3
            used, _ = primes_for(m4, a.max_prime)
            st, per_depth, nodes, ntb, hb, best, path = bfs(m4, a.depth, used, a.max_nodes)
            d3 = per_depth[2] if len(per_depth) > 2 else ''
            rows.append([key, H, k, height(m4), ha, d3, hb, st, f'{time.time()-t:.2f}'])
    except (Timeout, KeyboardInterrupt):
        rows.append([key, H, -1, '', '', '', '', 'timeout', ''])
    except Exception as e:
        rows.append([key, H, -1, '', '', '', '', f'error:{type(e).__name__}', ''])
    finally:
        signal.alarm(0)
    return ''.join('\t'.join(map(str, r)) + '\n' for r in rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pipeline', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--per-shell', type=int, default=500); ap.add_argument('--starts', type=int, default=2)
    ap.add_argument('--depth', type=int, default=5); ap.add_argument('--max-prime', type=int, default=13)
    ap.add_argument('--max-nodes', type=int, default=2_000_000); ap.add_argument('--timeout', type=int, default=1800)
    ap.add_argument('--workers', type=int, default=os.cpu_count()); ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    shells = {0: [], 1: [], 2: [], 3: []}
    for line in open(a.pipeline):
        f = line.rstrip('\n').split('\t')
        if len(f) != 8 or f[2] != 'ok': continue
        H = float(f[1]); shells[0 if H <= 2 else 1 if H <= 3 else 2 if H <= 4 else 3].append((f[0], f[1]))
    rng = random.Random(a.seed); todo = []
    for sh, pts in shells.items():
        pts.sort(); rng.shuffle(pts); todo += pts[:a.per_shell]
        print(f'shell {sh}: {len(pts)} available, {min(len(pts), a.per_shell)} selected', file=sys.stderr)
    done = set()
    if os.path.exists(a.out):
        good = [l for l in open(a.out) if l.endswith('\n') and len(l.split('\t')) == len(COLS)]
        with open(a.out, 'w') as f: f.writelines(good)
        done = {l.split('\t', 1)[0] for l in good if not l.startswith('key\t')}
    new = not os.path.exists(a.out) or os.path.getsize(a.out) == 0
    todo = [p for p in todo if p[0] not in done]
    print(f'{len(done)} already done, {len(todo)} to do; {a.starts} extra starts per point, {a.workers} workers', file=sys.stderr)
    import gc; gc.collect(); gc.freeze()
    t0 = time.time(); n = 0
    with open(a.out, 'a') as out, Pool(a.workers, maxtasksperchild=50) as pool:
        if new: out.write('\t'.join(COLS) + '\n')
        for r in pool.imap_unordered(work, [(k, H, a) for k, H in todo], chunksize=1):
            out.write(r); out.flush(); n += 1
            if n % 50 == 0:
                rate = n / (time.time() - t0)
                print(f'{n}/{len(todo)}  {rate:.2f} pts/s  eta {(len(todo)-n)/rate/60:.0f} min', file=sys.stderr)
    print(f'finished {n} points in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
