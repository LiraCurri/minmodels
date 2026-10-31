"""Rebase the stored runs to Algorithm A as specified in arXiv:2610.33990v1 [m3, Alg. 7.1].

The runs before this rebase used step 4 as implemented in reduce.py with STEP4 = 'float'. arXiv v1 differs at two points: the covariant point built
from the roots of the fixed-point quartic is not used when the quartic has a repeated root, and the covariant points are computed with 60 significant
digits when a coefficient exceeds 1e9 (reduce.py, STEP4 = 'v1', now the default). Everything else downstream starts from the model after step 4, so
only the points whose step-4 model changes need recomputing.

  phase 1 (detect):    for every point of the deep file, the step-4 model under 'float' and under 'v1'   -> <out>/detect_<label>.tsv
  phase 2 (recompute): for the points whose model changes, with the existing workers and v1:
                         the reference search from the new step-4 model         (deep_check.work, start 'locus')
                         Algorithm A's answer as published and the depth-3 ball  (b3_check.work)
                         the first-improvement reading of step 5                 (for the h_alg column of the deep and b3 files)
                         the targeted repair                                      (targeted_check.work)                -> <out>/recompute_<label>.tsv
  phase 3 (merge):     every input file F is written as F_v1.tsv, with the rows of the affected points replaced and all others copied unchanged

Each phase resumes from its output file if it exists. Example (5 < H <= 6):
  PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/rebase_v1.py --label B6u \\
      --deep results/deep5_B6_56u_locus.tsv --b3 results/b3_all_B6u.tsv --targeted results/targeted_B6u.tsv --workers 12
"""
import argparse, os, sys, time, types
from multiprocessing import Pool

DEEP_ARGS = types.SimpleNamespace(start='locus', depth=5, max_prime=13, max_nodes=2_000_000, timeout=600)   # as in the stored reference runs


def detect(key):
    try:
        from descent import descend
        import reduce as R
        v = [int(u) for u in key.split(':')]; q = descend(v)
        R.STEP4 = 'float'; mf, _ = R.small_model(q, use_local=False)
        R.STEP4 = 'v1';    mv, _ = R.small_model(q, use_local=False)
        return f"{key}\t{R.height(mf)}\t{R.height(mv)}\t{int(mf != mv)}\tok\n"
    except Exception as e:
        return f"{key}\t\t\t\terror:{type(e).__name__}\n"


def recompute(args):
    key, H = args
    t = time.time()
    try:
        from descent import descend
        import reduce as R
        import deep_check, b3_check, targeted_check
        R.STEP4 = 'v1'
        v = [int(u) for u in key.split(':')]
        m4, _ = R.small_model(descend(v), use_local=False)
        h_fi = R.height(R.local_search(m4, depth=3))                                  # first-improvement reading of step 5, from the v1 model
        deep_line = deep_check.work((f"{key}\t{H}\tok\t\t\t{h_fi}\t\t\n", DEEP_ARGS))
        d = dict(zip(deep_check.COLS, deep_line.rstrip('\n').split('\t')))
        if d['status'] not in ('complete', 'truncated'):
            return '\t'.join([key, deep_line.rstrip('\n'), '', '', f'{time.time()-t:.1f}', f"deep:{d['status']}"]) + '\n'
        bbd = [x for x in d['best_by_depth'].split(',') if x]
        b3 = int(float(bbd[2])) if len(bbd) > 2 else h_fi
        b3_line = b3_check.work((key, h_fi, int(d['h_best']), b3, d['primes_used']))
        tg_line = targeted_check.work((key, h_fi, int(d['h_best']), b3))
        ok = b3_line.rstrip('\n').endswith('\tok') and tg_line.rstrip('\n').endswith('\tok')
        return '\t'.join([key, deep_line.rstrip('\n'), b3_line.rstrip('\n'), tg_line.rstrip('\n'), f'{time.time()-t:.1f}', 'ok' if ok else 'unverified']) + '\n'
    except Exception as e:
        return '\t'.join([key, '', '', '', f'{time.time()-t:.1f}', f'error:{type(e).__name__}']) + '\n'


def done_keys(path):
    if not os.path.exists(path): return set()
    with open(path) as f: return {l.split('\t', 1)[0] for l in f if l.strip() and not l.startswith('key\t')}


def run(fn, items, path, header, workers, label):
    done = done_keys(path); todo = [x for x in items if (x if isinstance(x, str) else x[0]) not in done]
    print(f'{label}: {len(done)} done, {len(todo)} to do', file=sys.stderr)
    new = not os.path.exists(path)
    t0 = time.time()
    with open(path, 'a') as out, Pool(workers, maxtasksperchild=50) as pool:
        if new: out.write(header)
        for i, line in enumerate(pool.imap_unordered(fn, todo, chunksize=2), 1):
            out.write(line)
            if i % 200 == 0:
                out.flush(); r = i / (time.time() - t0)
                print(f'  {i}/{len(todo)}  eta {(len(todo) - i) / r / 60:.0f} min', file=sys.stderr)
    print(f'{label}: finished in {(time.time()-t0)/60:.1f} min', file=sys.stderr)


def merge(path, new_rows, key_col='key'):
    """write path_v1.tsv: the rows of path whose key is in new_rows replaced by new_rows[key], the others unchanged"""
    out_path = path[:-4] + '_v1.tsv'; n = 0
    with open(path) as f:
        width = len(f.readline().rstrip('\n').split('\t'))
    for key, row in new_rows.items():                     # never write a file whose rows do not match its columns
        if len(row.rstrip('\n').split('\t')) != width:
            raise SystemExit(f'{path} has {width} columns but the recomputed row of {key} has {len(row.rstrip(chr(10)).split(chr(9)))}: '
                             f'is it an older version of the file?')
    with open(path) as f, open(out_path, 'w') as out:
        header = f.readline(); out.write(header); k = header.rstrip('\n').split('\t').index(key_col)
        for line in f:
            key = line.split('\t')[k]
            if key in new_rows: out.write(new_rows[key]); n += 1
            else: out.write(line)
    return out_path, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--label', required=True); ap.add_argument('--deep', required=True); ap.add_argument('--b3', required=True)
    ap.add_argument('--targeted', nargs='+', required=True); ap.add_argument('--out-dir', default='results/rebase_v1')
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    import pandas as pd, deep_check
    deep = pd.read_csv(a.deep, sep='\t', dtype=str)
    det_path = f'{a.out_dir}/detect_{a.label}.tsv'
    run(detect, list(deep.key), det_path, 'key\th4_float\th4_v1\tchanged\tstatus\n', a.workers, 'phase 1, detect')
    det = pd.read_csv(det_path, sep='\t', dtype=str)
    assert (det.status == 'ok').all(), f'{(det.status != "ok").sum()} points failed in phase 1; rerun to resume'
    changed = set(det.key[det.changed == '1']); H = dict(zip(deep.key, deep.H))
    print(f'{len(changed)} of {len(det)} points have a different step-4 model under v1', file=sys.stderr)

    rec_path = f'{a.out_dir}/recompute_{a.label}.tsv'
    run(recompute, [(k, H[k]) for k in sorted(changed)], rec_path, 'key\tdeep\tb3\ttargeted\tsecs\tstatus\n', a.workers, 'phase 2, recompute')
    # each line: key, then the deep row (len(COLS) fields), the b3 row (10 fields), the targeted row (12 fields), secs, status
    nd, nb, nt = len(deep_check.COLS), 10, 12
    deep_rows, b3_rows, tg_rows, bad = {}, {}, {}, []
    with open(rec_path) as f:
        f.readline()
        for line in f:
            r = line.rstrip('\n').split('\t')
            if r[-1] != 'ok' or len(r) != 1 + nd + nb + nt + 2: bad.append((r[0], r[-1])); continue
            key = r[0]
            deep_rows[key] = '\t'.join(r[1:1 + nd]) + '\n'
            b3_rows[key] = '\t'.join(r[1 + nd:1 + nd + nb]) + '\n'
            tg_rows[key] = '\t'.join(r[1 + nd + nb:1 + nd + nb + nt]) + '\n'
    if bad:
        print(f'{len(bad)} points not ok in phase 2 (for example {bad[:3]}); their old rows are kept. Delete those lines from {rec_path} '
              f'and rerun to retry them.', file=sys.stderr)
    for path, rows in [(a.deep, deep_rows), (a.b3, b3_rows)] + [(t, tg_rows) for t in a.targeted]:
        out_path, n = merge(path, rows)
        print(f'phase 3: {out_path}: {n} rows replaced', file=sys.stderr)
    print(f'{a.label}: {len(changed)} points with a new step-4 model, {len(deep_rows)} recomputed, {len(bad)} kept from the float runs')


if __name__ == '__main__':
    main()
