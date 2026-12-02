"""The blind spot of the reference search: primes p > 13 with p^2 | Res, at which it does not move.
For a random sample of points that have such a prime, from the model after step 4: every conjugation at each such prime p <= PMAX
(by (p a; 0 1), 0 <= a < p, and (1 0; 0 p)), each followed by step 5 as published (depth-3 best-of-neighbourhood, repeated);
the smallest verified model is compared with the reference's best and Algorithm A's answer.
Usage (repository root): python3 -I bigprime_check.py out.tsv n_B5 n_B6u n_B7 [PMAX] [worker k of K]"""
import sys; sys.path[:0] = ['code/enumerate', 'code/algorithm', 'code/checks']
import time, numpy as np, pandas as pd
from aplus import algorithm_a, verified
from deep_check import primes_for
from reduce import conj, height, local_search_best

out = sys.argv[1]; NS = dict(B5=int(sys.argv[2]), B6u=int(sys.argv[3]), B7=int(sys.argv[4]))
PMAX = int(sys.argv[5]) if len(sys.argv) > 5 else 400
k, K = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 1)
rng = np.random.default_rng(1)
todo = []
for s, n in NS.items():
    d = pd.read_csv(f'results/b3_all_{s}.tsv', sep='\t')
    todo += [(s, r) for r in d.sample(frac=1, random_state=1).itertuples()][:6 * n]   # candidates; those without a big prime are skipped
done = {}
with open(out + f'.{k}', 'w') as fh:
    fh.write('sample\tkey\tbig_primes\ttested_primes\tb3A\th_best\th_step4\th_big\tsecs\tverified\tmodel\n')
    for i, (s, r) in enumerate(todo):
        if i % K != k or done.get(s, 0) >= NS[s]: continue
        xi = [int(v) for v in r.key.split(':')]
        t = time.time()
        hA_model, m4 = algorithm_a(xi)
        _, big = primes_for(m4, 13)
        if not big: continue
        done[s] = done.get(s, 0) + 1
        tested = [p for p in big if p <= PMAX]
        best, hb = None, None
        for p in tested:
            moves = [(p, a, 0, 1) for a in range(p)] + [(1, 0, 0, p)]
            for M in moves:
                c = conj(list(m4), *M)
                c = local_search_best(c, depth=3)[0]
                if hb is None or height(c) < hb:
                    best, hb = c, height(c)
        ok = int(verified(best, xi)) if best is not None else ''
        fh.write(f"{s}\t{r.key}\t{','.join(map(str, big))}\t{','.join(map(str, tested))}\t{r.b3A}\t{r.h_best}\t{height(m4)}\t{hb if hb is not None else ''}\t"
                 f"{time.time() - t:.1f}\t{ok}\t{','.join(map(str, best)) if best is not None else ''}\n"); fh.flush()
