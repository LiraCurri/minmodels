"""Remedy for the surface xi1 = xi2 = 0 (maps with a fixed point of multiplicity >= 3).

On the surface the fixed-point quartic I has a rational triple root p and a rational simple root s. Conjugating by
gamma = [[p1, s1], [p2, s2]] (p = (p1:p2), s = (s1:s2)) moves p to infinity and s to 0, and the map takes the normal form
    phi(z) = z (A z^2 + B z + C) / (A z^2 + B z + E),
whose only remaining freedom (fixing infinity and 0) is z -> lambda z, acting by (A, B, C, E) -> (A l^2, B l, C, E).
The remedy replaces the reduction at infinity (step 4), which is undefined for a quartic with a triple root, by an exact
search over the scalings lambda = r/s, followed by the local search of step 5 (depth 3) from the best normal forms.

For each point: h_alg (Algorithm A), the deep-search best from the step-4 model (as in deep_check.py), and h_rem (remedy).
Usage (repository root):
    PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/remedy_check.py \
        --census data/census/census_B5_points_classified.tsv.gz --out results/remedy_B5.tsv --n 400 --workers 12
Output: key, H, sign_xi5, h_alg, h_best_deep, h_remedy, h_normal_form, secs
"""
import argparse, gzip, os, random, sys, time
from fractions import Fraction
from math import gcd, isqrt
from multiprocessing import Pool
import cypari2

def triple_and_simple_roots(q):
    """roots (as homogeneous integer pairs) of I = y f0 - x f1: the root of multiplicity >= 3 and the other one"""
    import sympy as sp
    x, y = sp.symbols('x y')
    f0 = sum(q[i] * x**(3 - i) * y**i for i in range(4)); f1 = sum(q[4 + i] * x**(3 - i) * y**i for i in range(4))
    _, fl = sp.factor_list(sp.expand(y * f0 - x * f1))
    lin = [(sp.Poly(f, x, y), int(e)) for f, e in fl if sp.Poly(f, x, y).total_degree() == 1]
    trip = [L for L, e in lin if e >= 3]; simp = [L for L, e in lin if e == 1]
    if not trip: return None
    def root(L):            # a x + b y = 0  ->  (x:y) = (-b : a)
        a, b = int(L.coeff_monomial(x)), int(L.coeff_monomial(y)); return (-b, a)
    p = root(trip[0])
    s = root(simp[0]) if simp else None
    if s is None:           # multiplicity 4: any other point works as the second base point
        s = (0, 1) if p != (0, 1) else (1, 1)
    return p, s

def scaled(nf, r, s):
    """apply z -> (r/s) z to the normal form (A, B, C, E) and return the primitive coefficient vector of the map"""
    A, B, C, E = nf
    v = [A * r * r, B * r * s, C * s * s, 0, 0, A * r * r, B * r * s, E * s * s]
    g = 0
    for t in v: g = gcd(g, abs(t))
    v = [t // g for t in v]
    if next(t for t in v if t) < 0: v = [-t for t in v]
    return v

def candidates(nf, R=40):
    A, B, C, E = nf
    lam = set()
    for num, den, root in ((C, A, 2), (E, A, 2), (C, B, 1), (E, B, 1), (B, A, 1)):
        if num and den:
            t = abs(num / den) ** (1 / root)
            for md in (1, 2, 3, 5, 10, 50, 1000):
                fr = Fraction(t).limit_denominator(md)
                if fr: lam.add((fr.numerator, fr.denominator))
    for r in range(1, R + 1):
        for s in range(1, R + 1):
            if gcd(r, s) == 1: lam.add((r, s))
    out = []
    for r, s in lam:
        for sg in (1, -1):
            out.append(scaled(nf, sg * r, s))
    return out

def work(args):
    key, H, depth = args
    t = time.time()
    try:
        from descent import descend
        from reduce import small_model, local_search, height, conj
        from deep_check import bfs, primes_for
        v = [int(u) for u in key.split(':')]
        q0 = descend(v)
        m4, _ = small_model(q0, use_local=False)
        ha = height(local_search(m4, depth=3))
        used, _ = primes_for(m4, 13)
        st, per_depth, nodes, ntb, hb, best, path = bfs(m4, depth, used, 2_000_000)
        rs = triple_and_simple_roots(m4)
        if rs is None:
            return f"{key}\t{H}\t{int(v[5] > 0) - int(v[5] < 0)}\t{ha}\t{hb}\t\t\t{time.time()-t:.2f}\tno_triple_root\n"
        (p1, p2), (s1, s2) = rs
        n = conj(m4, p1, s1, p2, s2)                           # triple fixed point -> infinity, simple -> 0
        nf = (n[0], n[1], n[2], n[7])
        assert n[3] == 0 and n[4] == 0 and n[0] == n[5] and n[1] == n[6], n
        cands = sorted(candidates(nf), key=height)
        h_nf = height(cands[0])
        h_rem = min(height(local_search(c, depth=3)) for c in cands[:5])
        return f"{key}\t{H}\t{int(v[5] > 0) - int(v[5] < 0)}\t{ha}\t{hb}\t{h_rem}\t{h_nf}\t{time.time()-t:.2f}\tok\n"
    except Exception as e:
        return f"{key}\t{H}\t\t\t\t\t\t{time.time()-t:.2f}\terror:{type(e).__name__}:{e}\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--census', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--n', type=int, default=400); ap.add_argument('--depth', type=int, default=5)
    ap.add_argument('--workers', type=int, default=os.cpu_count()); ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    pts = []
    opener = gzip.open if a.census.endswith('.gz') else open
    with opener(a.census, 'rt') as f:
        for line in f:
            key, st, fine, S, H = line.rstrip('\n').split('\t')[:5]
            if st != 'U' or fine != '1': continue
            v = [int(u) for u in key.split(':')]
            if v[1] != 0 or v[2] != 0 or v[0] == 0 or (v[0] * v[0] * v[1] + 3 * v[0] * v[4] - 3 * v[3] * v[3]) == 0: continue
            pts.append((key, H))
    rng = random.Random(a.seed); pts.sort(); rng.shuffle(pts); todo = pts[:a.n]
    print(f'{len(pts)} surface points available, {len(todo)} selected', file=sys.stderr)
    t0 = time.time()
    with open(a.out, 'w') as out, Pool(a.workers, maxtasksperchild=50) as pool:
        out.write('key\tH\tsign_xi5\th_alg\th_best_deep\th_remedy\th_normal_form\tsecs\tstatus\n')
        for n, r in enumerate(pool.imap_unordered(work, [(k, H, a.depth) for k, H in todo], chunksize=1), 1):
            out.write(r); out.flush()
            if n % 50 == 0: print(f'{n}/{len(todo)}  {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    print(f'finished in {(time.time()-t0)/60:.1f} min', file=sys.stderr)

if __name__ == '__main__':
    main()
