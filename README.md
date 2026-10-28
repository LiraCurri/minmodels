# minmodels

Code and results for the paper *Where the search for minimal models fails: cubic rational maps with a triple fixed point*
(E. Shaska). Given a rational point P of the moduli space M3 of cubic rational maps over Q, the problem is to find a map in the
class of P with the smallest possible integer coefficients. Algorithm A (the explicit descent, minimisation, reduction and local
search of the M3 paper, Alg. 7.1) returns an upper bound h_alg for the minimal height. This repository measures where it fails,
locates the failures, and evaluates Algorithm A+, which adds a corrected step 5, a targeted repair and a classifier-guided deep
search.

Everything here is computed from the formulas of Badr–Shaska–Shaska (invariants, strata) and of the M3 paper (canonical
representatives, Algorithm A), independently of the production code of those papers. Every model reported as an improvement is
verified by recomputing its canonical invariants.

## Where things are

```
code/
  enumerate/  census3.c, inv_gen.h  C enumerator of maps by naive height (exact invariants, canonical class key)
              m3census.c            C enumerator of the points of M3(Q) by weighted moduli height
              fastinv.py            exact invariants (reference implementation; inv_gen.h comes from the same formulas)
              gen.py                Python enumerator, canonical form, stratum (slow; cross-checks the C code)
              classes.py            in-memory class aggregation for small runs
  algorithm/  descent.py            step 1: explicit descent from a fine moduli point (PARI qfsolve)
              resmin.py             conjugation, tree moves, resultant-minimality test (step 2)
              reduce.py             steps 2-5: minimal-resultant locus, reduction at infinity, local search; small_model()
              perclass.py           per-class minimal model and off-locus flag
  checks/     run_pipeline.py       Algorithm A on a sample of census points             -> results/pipeline_*.tsv
              verify_models.py      checks that every model of a pipeline file lies in its class
              deep_check.py         the depth-5 reference search from the step-4 model    -> results/deep5_*_locus*.tsv
              targeted_check.py     the targeted repair (8,400 composite moves), verified  -> results/targeted_*.tsv
              b3_check.py           the corrected step 5 with step 5's own moves          -> results/b3_check_*.tsv
              benchmark.py          timing of every component of Algorithm A+             -> results/benchmark*.tsv
              start_check.py        dependence on the starting model                       -> results/start_check.tsv
              remedy_check.py       the normal-form remedy on the surface (negative result)
              classify5.py          fineness and stratum of census points
              validate.py, depthlabel.py, run_census*.py, hard.py, fine.py   earlier label and validation scripts
  ml/         features.py           the 61 features of a moduli point
              experiments_v4.ipynb  recomputes every number, table and figure of the paper from the files below
              experiments_v3.ipynb, experiments_E1_E2*.ipynb   superseded
run_slice7.sh                       0.1% sampling of the census shell 6 < H <= 7 during enumeration
results/                            tables written by the scripts and the notebook (v4_* are current; v3_* are superseded)
results/archive/                    the first sample of 5 < H <= 6, which was not uniform (see README.txt there)
```

The large data files are not in the repository: they are in the release **data-v1** (`gh release view data-v1` lists them,
`gh release download data-v1` fetches them). The notebook expects them under `data/` and `results/` as below.

## Data used by the paper

| file | location | content |
|---|---|---|
| `perclass_h4.tsv.gz`, `perclass_h5_sample3pct.tsv.gz` | `data/labels/` | exact minimal heights (h_min <= 4, and a 3% sample of h_min = 5) |
| `census_B5_points_classified.tsv.gz`, `census_B6_points_classified.tsv.gz` | `data/census/` | the census of M3(Q) to H <= 5 and H <= 6 |
| `B6_shell56_uniform10k.tsv`, `B7s/sample7_classified.tsv` | `data/census/` | the held-out samples at 5 < H <= 6 (uniform) and 6 < H <= 7 (0.1% thinning) |
| `pipeline_B5_v3.tsv` | `results/` | Algorithm A on the 61,725 points with H <= 5 |
| `deep5_B5_v3_locus_all.tsv` | `results/` | the reference search on the same points |
| `pipeline_B6_56u.tsv`, `deep5_B6_56u_locus.tsv`, `targeted_B6u.tsv`, `b3_check_B6u.tsv` | `results/` | held-out shell 5 < H <= 6 |
| `pipeline_B7_67.tsv`, `deep5_B7_67_locus.tsv`, `targeted_B7.tsv`, `b3_check_B7.tsv` | `results/` | held-out shell 6 < H <= 7 |
| `targeted_B5_*.tsv`, `b3_check_B5.tsv`, `benchmark.tsv`, `benchmark_B6u.tsv`, `start_check.tsv` | `results/` | repair, corrected step 5, timing and start-dependence runs |

## Requirements

Python 3.12 with numpy, pandas, scikit-learn, matplotlib, sympy and cypari2; gcc for the C enumerators. The search scripts use
`fork` and `SIGALRM`, so they run on Linux, macOS or WSL, not under native Windows; the notebook runs anywhere. The modules import
each other by bare name; from the repository root set

```
export PYTHONPATH=code/enumerate:code/algorithm:code/checks:code/ml
```

## Reproducing the results

For one sample (here the held-out shell 5 < H <= 6; the other samples are analogous):

```
python3 code/checks/run_pipeline.py   --census data/census/B6_shell56_uniform10k.tsv --out results/pipeline_B6_56u.tsv --per-shell 10000 --min-h 5 --workers 12
python3 code/checks/verify_models.py  results/pipeline_B6_56u.tsv
python3 code/checks/deep_check.py     --pipeline results/pipeline_B6_56u.tsv --out results/deep5_B6_56u_locus.tsv --per-shell 10000 --depth 5 --start locus --workers 12
python3 code/checks/targeted_check.py --deep results/deep5_B6_56u_locus.tsv --select sample --n 10000 --out results/targeted_B6u.tsv --workers 12
python3 code/checks/b3_check.py       --deep results/deep5_B6_56u_locus.tsv --out results/b3_check_B6u.tsv --workers 12
python3 code/checks/benchmark.py      --deep results/deep5_B6_56u_locus.tsv --n 1000 --with-deep --workers 8 --out results/benchmark_B6u.tsv
```

Then run `code/ml/experiments_v4.ipynb` from top to bottom (two to three hours). It writes every table to `results/v4_*.csv`,
the figures to `results/v4_fig_*.pdf`, and the numbers quoted in the text to `results/v4_paper_numbers.json`.

Other entry points:

- census points: `gcc -O2 -o m3census code/enumerate/m3census.c -lm && ./m3census 4`; larger heights are enumerated in slices
  of xi0 (`./m3census B lo hi`), as in `run_slice7.sh`.
- maps of small naive height: `gcc -O2 -o census3 code/enumerate/census3.c && for c in 0 1 2 3 4; do ./census3 4 $c $((c+1)); done > records.tsv`.
- one point: `from descent import descend; from reduce import small_model; model, h_locus = small_model(descend(xi))`.

## File formats

- census (classified): `key \t stratum \t fine \t S \t H`, where key is the canonical representative `xi0:xi1:xi2:xi3:xi4:xi5`.
- pipeline (no header): `key, H, status, h_descent, h_locus, h_alg, model (c0,...,c7), secs`.
- reference search: `key, H, start, h_start, h_alg, status, depth_done, primes_used, primes_skipped, best_by_depth, nodes,
  nodes_to_best, h_best, improved, verified, path, best_model, secs`; `path` lists the moves (`T+`, `T-`, `S`, `N`, `p<p>a<a>`, `p<p>v`).
- targeted repair: `key, h_alg, h_best, best_d3, h_step4, h_targeted, h_targeted_then_step5, candidates, secs, verified, model, status`.
- corrected step 5: `key, h_alg, h_best, b3_ref, b3A1, b3A, primes_used, status`.
- records: `key \t h \t stratum \t c0,...,c7`; classes: `key \t h_min \t stratum \t n_records`;
  perclass: `key \t h_min \t stratum \t n_hmin_reps \t res_hmin \t res_min \t hmin_model_is_resmin \t model`.
- strata: U generic, L1 C2 (xi2 = xi3 = 0), L2 C2 (xi5 = m12 = 0), L3 C3, L4 V4, L5 V4, L6 A4, L7 D4.
