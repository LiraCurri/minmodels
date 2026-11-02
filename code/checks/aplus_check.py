"""Check that the callable Algorithm A+ (code/algorithm/aplus.py) reproduces the stored evaluation of the paper.

On points of a held-out sample (where the evaluation used the same refitted classifier), run algorithm_a_plus and compare with the stored runs:
Algorithm A's height with b3A (b3_all_*), the repair's height with targeted_*, and, on flagged points, the deep search's height with the
reference search (deep5_*). The answer must equal the minimum of the stored candidates that the notebook uses. Every point of the selection
is checked; all misses of Algorithm A in the sample are included, plus --n random others.

  PYTHONPATH=code/enumerate:code/algorithm:code/checks:code/ml python3 code/checks/aplus_check.py \\
      --b3 results/b3_all_B6u.tsv --targeted results/targeted_B6u.tsv --deep results/deep5_B6_56u_locus.tsv \\
      --triage results/final_triage_classifier.joblib --n 200 --workers 12
"""
import argparse, os, random, sys, time
from multiprocessing import Pool
TRIAGE = None; RULE = 'classifier'

def init(path, rule):
    global TRIAGE, RULE
    from aplus import load_triage
    TRIAGE = load_triage(path) if path else None; RULE = rule

def work(key):
    try:
        from aplus import algorithm_a_plus
        from reduce import height
        model, info = algorithm_a_plus([int(v) for v in key.split(':')], TRIAGE, rule=RULE)
        return key, height(model), info, ''
    except Exception as e:
        return key, None, {}, f'{type(e).__name__}: {e}'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--b3', required=True); ap.add_argument('--targeted', required=True); ap.add_argument('--deep', required=True)
    ap.add_argument('--triage', help='needed for --rule classifier and either'); ap.add_argument('--rule', default='classifier', choices=['classifier', 'exact', 'either'])
    ap.add_argument('--n', type=int, default=200); ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--flags', help="results/final_flags_heldout.csv: the classifier's decisions stored by the notebook, compared with the ones made here")
    ap.add_argument('--max-misses', type=int, default=None, help='include at most this many misses (default: all)')
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    a = ap.parse_args()
    import pandas as pd
    b3 = pd.read_csv(a.b3, sep='\t'); b3 = b3[b3.status == 'ok'].set_index('key')
    tg = pd.read_csv(a.targeted, sep='\t'); tg = tg[tg.status == 'ok'].set_index('key')
    dp = pd.read_csv(a.deep, sep='\t', dtype=str); dp = dp[dp.status.isin(['complete', 'truncated'])].set_index('key')
    keys = sorted(set(b3.index) & set(tg.index) & set(dp.index))
    misses = [k for k in keys if int(dp.loc[k, 'h_best']) < int(b3.loc[k, 'b3A'])]
    rest = [k for k in keys if k not in set(misses)]; random.Random(a.seed).shuffle(rest)
    if a.max_misses is not None: random.Random(a.seed).shuffle(misses); misses = misses[:a.max_misses]
    sel = misses + rest[:a.n]
    print(f'{len(sel)} points: {len(misses)} misses of Algorithm A and {min(a.n, len(rest))} others', file=sys.stderr); t0 = time.time()
    bad = []; agree = dict(A=0, repair=0, deep=0, answer=0); flagged = 0; errors = 0
    if a.rule != 'exact' and not a.triage: ap.error('--triage is needed for this rule')
    stored_flags = None; flag_agree = 0; thr = None
    if a.triage:
        from aplus import load_triage
        thr = load_triage(a.triage)['threshold']
    if a.flags:                                                     # the notebook's own record of the classifier's decisions, point by point
        fl = pd.read_csv(a.flags, dtype={'key': str}); stored_flags = dict(zip(fl.key, fl.flagged.astype(bool)))
        missing = [k for k in sel if k not in stored_flags]
        if missing: ap.error(f'{len(missing)} selected points are not in {a.flags}')
    with Pool(a.workers, initializer=init, initargs=(a.triage, a.rule), maxtasksperchild=50) as pool:
        for i, (k, h, info, err) in enumerate(pool.imap_unordered(work, sel, chunksize=2), 1):
            if err: errors += 1; bad.append((k, err)); continue
            hA, hr, hb = int(b3.loc[k, 'b3A']), int(tg.loc[k, 'h_targeted_then_step5']), int(dp.loc[k, 'h_best'])
            exp = min([hA, hr] + ([hb] if info['flagged'] else []))
            agree['A'] += info['h_A'] == hA; agree['repair'] += info['h_repair'] == hr
            if info['flagged']: flagged += 1; agree['deep'] += info['h_deep'] == hb
            agree['answer'] += h == exp
            cls_here = (info.get('score') is not None and info['score'] >= thr) if a.rule != 'exact' else None
            if stored_flags is not None and a.rule != 'exact':
                if cls_here == stored_flags[k]: flag_agree += 1
                else: bad.append((k, dict(classifier_decision=cls_here, stored_decision=stored_flags[k], score=info.get('score'))))
            if h != exp or info['h_A'] != hA or info['h_repair'] != hr or (info['flagged'] and info['h_deep'] != hb) or info['rejected']:
                bad.append((k, dict(answer=h, expected=exp, **{x: info.get(x) for x in ('h_A', 'h_repair', 'h_deep', 'flagged', 'rejected')},
                                    stored=dict(A=hA, repair=hr, deep=hb))))
            if i % 50 == 0: print(f'{i}/{len(sel)}  {(time.time()-t0)/60:.1f} min', file=sys.stderr)
    n = len(sel) - errors
    print(f'{n} points checked ({errors} errors), {flagged} flagged: Algorithm A agrees on {agree["A"]}, the repair on {agree["repair"]}, '
          f'the deep search on {agree["deep"]} of {flagged}, and the answer of A+ equals the stored minimum on {agree["answer"]}'
          + (f'; the classifier decision agrees with the stored one on {flag_agree} of {n}' if stored_flags is not None and a.rule != 'exact' else ''))
    for k, d in bad[:20]: print('  differs:', k, d)

if __name__ == '__main__':
    main()
