"""Algorithm A+ as one callable (Section 8 of the paper).

    Algorithm A ([m3, Alg. 7.1], step 5 as published)      -> candidate 'A'
    the targeted repair, from the model after step 4      -> candidate 'repair'
    the selection rule; if it selects the point, the
    depth-5 reference search from the model after step 4  -> candidate 'deep'

The selection rule is the exact rule xi1^3 = 6 xi2^2, a multiple fixed point (rule='exact', Section 8.2; the default: at equal cost it
recovers at least as many smaller models as the classifier, see results/checks/rules_compare.csv), the triage classifier with its threshold t
(rule='classifier', Algorithm A+ as evaluated in Section 9), or either of the two (rule='either').

Every candidate is verified by recomputing its canonical invariants, and the smallest verified one is returned, so the answer is never
larger than Algorithm A's (Remark 1). The components are the functions that produced the paper's results: reduce.small_model and
reduce.local_search_best, targeted_check.targeted, deep_check.primes_for and deep_check.bfs, and the classifier saved by analysis.ipynb in
results/final_triage_classifier.joblib (features.feats on the columns D, plus log10 of Algorithm A's height; threshold t).
The deep search here is limited by the node budget only; the experiments (deep_check.py) also stopped each search after 600 s,
so on points where that timeout was reached this function may search further and return an equal or smaller model.

Usage (from the repository root, PYTHONPATH=code/enumerate:code/algorithm:code/checks:code/ml):
    python3 code/algorithm/aplus.py --key 23:0:0:22:-32:-128 [--rule classifier|exact|either] [--triage results/final_triage_classifier.joblib]
"""
import argparse, json, math

ORDER = ['A', 'repair', 'deep']            # ties are resolved in this order, so Algorithm A's own answer is kept when nothing is smaller

def verified(model, xi):
    """True when the model lies in the class of the canonical moduli point xi."""
    import gen, fastinv as FI
    return gen.canonical(FI.inv(model)) == list(xi)

def algorithm_a(xi):
    """Algorithm A as published. Returns (its model, the model after step 4)."""
    from descent import descend
    from reduce import small_model, local_search_best
    m4, _ = small_model(descend(list(xi)), use_local=False)
    return local_search_best(m4, depth=3)[0], m4

def targeted_repair(m4):
    """The 8,400 composite moves from the model after step 4, then the first-improvement local search, as in targeted_check.py."""
    from targeted_check import targeted
    from reduce import local_search, height
    tb, _ = targeted(m4)
    m5 = local_search(tb, depth=3)
    return m5 if height(m5) <= height(tb) else tb

def deep_search(m4, depth=5, max_prime=13, max_nodes=2_000_000):
    """The reference search: breadth-first to depth 5 at 2, 3 and every prime p <= 13 with p^2 | Res, as in deep_check.py."""
    from deep_check import primes_for, bfs
    used, _ = primes_for(m4, max_prime)
    return bfs(m4, depth, used, max_nodes)[5]

def load_triage(path):
    import joblib
    return joblib.load(path)

def triage_score(xi, h_A, triage):
    import numpy as np
    from features import feats
    x = np.asarray(feats(list(xi)), dtype=np.float32)[triage['D']]
    return float(triage['model'].predict_proba(np.r_[x, np.float32(math.log10(h_A))].reshape(1, -1))[0, 1])

def multiple_fixed_point(xi):
    """True when the fixed-point quartic has a repeated root: xi1^3 = 6 xi2^2 (Section 6.1)."""
    return xi[1] ** 3 == 6 * xi[2] ** 2

def algorithm_a_plus(xi, triage=None, rule='exact'):
    """Algorithm A+ on a fine generic point with xi0*m12 != 0, given by its canonical key xi (six integers).
    rule: 'classifier' (needs triage, the dict of load_triage()), 'exact' (a multiple fixed point) or 'either'.
    The rules 'classifier' and 'either' require triage; without it a ValueError is raised rather than silently skipping the deep search.
    Returns (model, info)."""
    from reduce import height
    if rule not in ('classifier', 'exact', 'either'): raise ValueError(f"rule must be 'classifier', 'exact' or 'either', not {rule!r}")
    if rule in ('classifier', 'either') and triage is None: raise ValueError(f"rule={rule!r} needs the triage classifier (load_triage)")
    mA, m4 = algorithm_a(xi)
    cands = {'A': mA, 'repair': targeted_repair(m4)}
    info = {'h_step4': height(m4), 'rule': rule, 'multiple_fixed_point': multiple_fixed_point(xi)}
    cls = False
    if triage is not None and rule in ('classifier', 'either'):
        info['score'] = triage_score(xi, height(mA), triage); cls = info['score'] >= triage['threshold']
    info['flagged'] = bool(cls) if rule == 'classifier' else (info['multiple_fixed_point'] if rule == 'exact' else bool(cls) or info['multiple_fixed_point'])
    if info['flagged']: cands['deep'] = deep_search(m4)
    ok = {k: m for k, m in cands.items() if verified(m, xi)}
    if 'A' not in ok: raise RuntimeError("Algorithm A's model failed verification")
    win = min(ok, key=lambda k: (height(ok[k]), ORDER.index(k)))
    info.update({f'h_{k}': height(m) for k, m in cands.items()}, verified=sorted(ok), rejected=sorted(set(cands) - set(ok)), winner=win)
    return ok[win], info

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--key', required=True, help='canonical moduli point xi0:xi1:xi2:xi3:xi4:xi5')
    ap.add_argument('--rule', default='exact', choices=['exact', 'classifier', 'either'])
    ap.add_argument('--triage', help="results/final_triage_classifier.joblib; required for --rule classifier and --rule either")
    a = ap.parse_args()
    if a.rule != 'exact' and not a.triage: ap.error('--triage is required for this rule')
    model, info = algorithm_a_plus([int(v) for v in a.key.split(':')], load_triage(a.triage) if a.triage else None, rule=a.rule)
    print(json.dumps(dict(model=model, **info)))
