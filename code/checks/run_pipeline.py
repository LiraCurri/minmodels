"""Run Algorithm A (explicit descent + steps 2-5) on fine generic census points, in parallel, resumably.

Usage (from the repository root):
    PYTHONPATH=code/enumerate:code/algorithm python3 code/checks/run_pipeline.py \
        --census data/census/census_B5_points_classified.tsv.gz \
        --out results/pipeline_B5.tsv --per-shell 25000 --workers 8

Selects fine generic points with xi0*m12 != 0, stratified by shell of the weighted height
(H<=2, 2<H<=3, 3<H<=4, 4<H<=5; all points if a shell has fewer than --per-shell), in a fixed random
order (--seed). Appends one line per point to --out; rerunning skips points already done, so the job can be
interrupted and restarted at any time.
Output columns: key, H, status, h_descent, h_locus, h_alg, model (c0..c7 of the final map), secs.
"""
import argparse, gzip, os, random, signal, sys, time
from multiprocessing import Pool
from fractions import Fraction as Fr
import cypari2   # imported before our SIGALRM handler: cypari2 (cysignals) installs its own signal handlers on import

TIMEOUT = 600
class Timeout(Exception):
    pass
STEP5 = 'published'
def _alarm(signum, frame):
    raise Timeout()

def m12(x): return Fr(1, 3) * x[0]**2 * x[1] + x[0] * x[4] - x[3]**2

def work(item):
    key, H = item
    t = time.time(); signal.signal(signal.SIGALRM, _alarm); signal.alarm(TIMEOUT)
    try:
        from descent import descend
        from reduce import small_model, height
        xi = [int(v) for v in key.split(':')]
        q = descend(xi)
        if q is None:
            return f"{key}\t{H}\tdescent_failed\t\t\t\t\t{time.time()-t:.3f}\n"
        b, hl = small_model(q, step5=STEP5)
        return f"{key}\t{H}\tok\t{height(q)}\t{hl}\t{height(b)}\t{','.join(map(str, b))}\t{time.time()-t:.3f}\n"
    except (Timeout, KeyboardInterrupt):   # inside PARI calls cysignals raises AlarmInterrupt, a KeyboardInterrupt
        return f"{key}\t{H}\ttimeout\t\t\t\t\t{time.time()-t:.3f}\n"
    except Exception as e:
        return f"{key}\t{H}\terror:{type(e).__name__}\t\t\t\t\t{time.time()-t:.3f}\n"
    finally:
        signal.alarm(0)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--census', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--per-shell', type=int, default=25000)
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--timeout', type=int, default=600)
    ap.add_argument('--min-h', type=float, default=0.0, help='use only points with H > min-h (e.g. 5 for the shell 5 < H <= 6)')
    ap.add_argument('--step5', default='published', choices=['published', 'first'],
                    help="step 5 of Algorithm A: 'published' (default), or 'first', the first-improvement variant that produced the stored pipeline_*.tsv files")
    a = ap.parse_args()
    global TIMEOUT, STEP5; TIMEOUT = a.timeout; STEP5 = a.step5

    shells = {0: [], 1: [], 2: [], 3: []}
    opener = gzip.open if a.census.endswith('.gz') else open
    with opener(a.census, 'rt') as f:
        for line in f:
            key, st, fine, S, H = line.rstrip('\n').split('\t')
            if st != 'U' or fine != '1':
                continue
            xi = [int(v) for v in key.split(':')]
            if xi[0] == 0 or m12(xi) == 0:
                continue
            H = float(H)
            if H <= a.min_h:
                continue
            sh = 0 if H <= 2 else 1 if H <= 3 else 2 if H <= 4 else 3
            shells[sh].append((key, H))
    rng = random.Random(a.seed)
    todo = []
    for sh, pts in shells.items():
        rng.shuffle(pts)
        todo += pts[:a.per_shell]
        print(f'shell {sh}: {len(pts)} eligible, {min(len(pts), a.per_shell)} selected', file=sys.stderr)
    del shells, pts            # the full list of eligible census points (millions) is no longer needed
    import gc; gc.collect()

    done = set()
    if os.path.exists(a.out):      # keep only complete, well-formed lines (an interrupted run can leave a partial last line)
        good = [l for l in open(a.out) if l.endswith('\n') and len(l.rstrip('\n').split('\t')) == 8]
        with open(a.out, 'w') as f: f.writelines(good)
        done = {l.split('\t', 1)[0] for l in good}
    todo = [p for p in todo if p[0] not in done]
    print(f'{len(done)} already done, {len(todo)} to do, {a.workers} workers', file=sys.stderr)

    t0 = time.time(); n = 0
    gc.collect(); gc.freeze()   # workers are forked from this process: keep their copy small and untouched
    # maxtasksperchild: each worker is replaced after 200 points, so memory cannot creep up over a long run
    with open(a.out, 'a') as out, Pool(a.workers, maxtasksperchild=200) as pool:
        for line in pool.imap_unordered(work, todo, chunksize=20):
            out.write(line); n += 1
            if n % 100 == 0:
                out.flush()
            if n % 1000 == 0:
                rate = n / (time.time() - t0)
                print(f'{n}/{len(todo)}  {rate:.1f} pts/s  eta {(len(todo)-n)/rate/60:.0f} min', file=sys.stderr)
    print(f'finished {n} points in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
