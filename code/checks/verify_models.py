"""Verify that every model in a pipeline file lies in its class: canonical(invariants(model)) == key.
Usage (repository root):  PYTHONPATH=code/enumerate:code/algorithm python3 code/checks/verify_models.py results/pipeline_B5_v3.tsv results/pipeline_B6_56.tsv
Pipeline files have no header: key, H, status, h_descent, h_locus, h_alg, model (c0..c7), secs."""
import sys, gen, fastinv as FI
for path in sys.argv[1:]:
    n = ok = bad = skipped = 0; bad_keys = []
    for line in open(path):
        r = line.rstrip('\n').split('\t')
        if len(r) < 7 or r[2] != 'ok': skipped += 1; continue
        key = [int(u) for u in r[0].split(':')]; model = [int(u) for u in r[6].split(',')]; n += 1
        if gen.canonical(FI.inv(model)) == key: ok += 1
        else: bad += 1; bad_keys.append(r[0])
    print(f'{path}: {n} models, {ok} verified, {bad} not in their class, {skipped} rows skipped' + (f'; first failures: {bad_keys[:5]}' if bad else ''))
