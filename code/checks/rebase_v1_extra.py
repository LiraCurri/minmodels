"""The two parts of the rebase to arXiv v1 (rebase_v1.py) that concern the sample with H <= 5 only.

  phase A: the first-improvement pipeline file (pipeline_B5_v3.tsv, no header) has a row for every point; the rows of the points whose step-4 model
           changes under v1 (from rebase_v1.py's detect file) are recomputed with run_pipeline's worker, step 4 as in v1 and step 5 read as first
           improvement, as the original run did -> <pipeline>_v1.tsv
  phase B: the repair files of this sample cover chosen subsets of the points; every miss of Algorithm A under v1 (h_best < b3A in the rebased b3 file)
           that has no ok row in any rebased repair file is repaired with targeted_check's worker, and the rows are appended to the --extra file

  PYTHONPATH=code/enumerate:code/algorithm:code/checks python3 code/checks/rebase_v1_extra.py --label B5 \\
      --pipeline results/pipeline_B5_v3.tsv --b3 results/b3_all_B5_v1.tsv \\
      --targeted results/targeted_B5_misses_v1.tsv results/targeted_B5_extra_v1.tsv results/targeted_B5_genuine_v1.tsv \\
                 results/targeted_B5_surface_v1.tsv results/targeted_B5_sample_v1.tsv \\
      --extra results/targeted_B5_extra_v1.tsv --workers 12
"""
import argparse, os, sys, time
from multiprocessing import Pool


def pipeline_row(item):
    import run_pipeline as RP, reduce as R
    R.STEP4 = 'v1'; RP.STEP5 = 'first'; RP.TIMEOUT = 600
    return RP.work(item)


def repair_row(row):
    import targeted_check as TC, reduce as R
    R.STEP4 = 'v1'
    return TC.work(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--label', required=True); ap.add_argument('--pipeline', required=True); ap.add_argument('--b3', required=True)
    ap.add_argument('--targeted', nargs='+', required=True); ap.add_argument('--extra', required=True)
    ap.add_argument('--out-dir', default='results/rebase_v1'); ap.add_argument('--workers', type=int, default=os.cpu_count())
    a = ap.parse_args()
    import pandas as pd
    det = pd.read_csv(f'{a.out_dir}/detect_{a.label}.tsv', sep='\t', dtype=str)
    assert (det.status == 'ok').all(), 'run rebase_v1.py first'
    changed = set(det.key[det.changed == '1'])

    # phase A: the pipeline file
    rows, todo = [], []
    with open(a.pipeline) as f:
        for line in f:
            r = line.rstrip('\n').split('\t'); rows.append(line)
            if r[0] in changed: todo.append((r[0], r[1]))
    print(f'phase A: {len(todo)} pipeline rows to recompute', file=sys.stderr); t0 = time.time()
    with Pool(a.workers, maxtasksperchild=50) as pool: new = dict((l.split('\t', 1)[0], l) for l in pool.imap_unordered(pipeline_row, todo, chunksize=2))
    bad = [k for k, l in new.items() if l.split('\t')[2] != 'ok']
    out_path = a.pipeline[:-4] + '_v1.tsv'
    with open(out_path, 'w') as out:
        for line in rows: out.write(new.get(line.split('\t', 1)[0], line))
    print(f'phase A: {out_path}: {len(new)} rows replaced, {len(bad)} not ok {bad[:3]}, {(time.time()-t0)/60:.1f} min', file=sys.stderr)

    # phase B: misses without a repair row
    b3 = pd.read_csv(a.b3, sep='\t'); b3 = b3[b3.status == 'ok']
    misses = b3[b3.h_best < b3.b3A]
    covered = set()
    for t in a.targeted:
        tt = pd.read_csv(t, sep='\t', dtype=str); covered |= set(tt.key[tt.status == 'ok'])
    need = misses[~misses.key.isin(covered)]
    print(f'phase B: {len(misses)} misses, {len(need)} without a repair row', file=sys.stderr)
    if len(need):
        items = [(r.key, int(r.h_alg), int(r.h_best), int(r.b3_ref)) for r in need.itertuples()]
        with Pool(a.workers, maxtasksperchild=50) as pool: lines = list(pool.imap_unordered(repair_row, items, chunksize=2))
        width = len(open(a.extra).readline().rstrip('\n').split('\t'))
        assert all(len(l.rstrip('\n').split('\t')) == width for l in lines), 'repair rows do not match the columns of --extra'
        with open(a.extra, 'a') as out:
            for l in lines: out.write(l)
        print(f'phase B: {len(lines)} rows appended to {a.extra}, {sum(not l.rstrip().endswith(chr(9)+"ok") for l in lines)} not ok', file=sys.stderr)
    print(f'{a.label}: pipeline rows recomputed {len(new)} ({len(bad)} not ok); misses repaired now {len(need)}')


if __name__ == '__main__':
    main()
