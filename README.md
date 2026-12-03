# minmodels

Code and results for the paper *Where models of minimal height are hard to find: cubic rational maps with a multiple fixed point*
(E. Shaska). Given a rational point P of the moduli space M3 of cubic rational maps over Q, the problem is to find a map in the
class of P with the smallest possible integer coefficients. Algorithm A (the explicit descent, minimisation, reduction and local
search of the M3 paper, Alg. 7.1) returns an upper bound h_alg for the minimal height. This repository measures where it fails,
locates the failures, and evaluates Algorithm A+, which adds a targeted repair and a deep search on the maps with a multiple fixed point (the exact rule, the default; a classifier rule is also available).

**Which answer is Algorithm A's.** Algorithm A follows Alg. 7.1 as published: step 5 keeps the best model of the whole depth-3
neighbourhood and repeats while the height decreases. The `h_alg` column of the `pipeline_*`, `deep5_*` and `targeted_*` files is the
answer of our first implementation, whose step 5 moved at the first depth containing a smaller model (the "first-improvement variant").
Algorithm A's own answer is the column `b3A` of `results/b3_all_*.tsv` (from `b3_check.py --all`), and `analysis.ipynb` uses it
everywhere; the variant appears in the paper only as a labelled comparison.

**Step 4 as in arXiv v1.** All stored runs follow step 4 of Algorithm 7.1 as specified in arXiv:2610.33990v1 (`reduce.py`, `STEP4 = 'v1'`):
the covariant point built from the roots of the fixed-point quartic is not used when the quartic has a repeated root (decided exactly by its
discriminant), and the covariant points are computed with 60 significant digits when a coefficient exceeds 1e9. An earlier implementation
(`STEP4 = 'float'`) used that point at repeated roots too, with a cutoff, in double precision; the runs made with it were rebased to v1 by
`rebase_v1.py` and `rebase_v1_extra.py` (only the points whose step-4 model changes were recomputed, with the same workers), and the rebase's
working files are in `results/rebase_v1/`. The other result files (`start_check.tsv`,
`benchmark*.tsv`, `step4_*.tsv`) were rerun under v1.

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
              reduce.py             steps 2-5: minimal-resultant locus, reduction at infinity, local search; small_model() runs
                                    Algorithm A with step 5 as published (local_search_best); step5='first' gives the first-improvement variant
              step4_variants.py     step 4 variants for the step-4 experiment: the earlier implementation ('float'), 60 digits, the period-two
                                    covariant of Hutz and Stoll; 'v1' is step 4 of reduce.py as in arXiv v1
              aplus.py              ALGORITHM A+ AS ONE FUNCTION: algorithm_a_plus(xi, triage, rule), every candidate verified;
                                    rule = classifier (as evaluated), exact (a multiple fixed point, xi1^3 = 6 xi2^2) or either
              perclass.py           per-class minimal model and off-locus flag
  checks/     run_pipeline.py       Algorithm A on a sample of census points (--step5 published | first) -> results/pipeline_*.tsv
              aplus_check.py        checks that algorithm_a_plus reproduces the stored evaluation of the paper (--rule as above); with
                                    --flags results/final_flags_heldout.csv it also compares its classifier decisions, point by point, with the
                                    ones the notebook stored independently
              step4_check.py        Algorithm A with each step-4 variant against the stored reference search -> results/step4_*.tsv
                                    The paper (Table 6) reports 'replace': on the locus of multiple fixed points it is step 4 as published plus the
                                    covariant point of Phi_2^* (in double precision). 'add' also keeps the point of I with bounded weights of the
                                    earlier implementation, which is why its counts differ slightly (617 against 618 misses at H <= 5).
              rebase_v1.py          rebase of the stored runs to step 4 as in arXiv v1 (detect the changed step-4 models, recompute, merge)
              rebase_v1_extra.py    the H <= 5 part of the rebase: the pipeline file and the misses without a repair row
              multiplicity_check.py the multiple-fixed-point classes read off the invariants against exact factorisation (Section 6.1)
              verify_models.py      checks that every model of a pipeline file lies in its class
              deep_check.py         the depth-5 reference search from the step-4 model    -> results/deep5_*_locus*.tsv
              targeted_check.py     the targeted repair (8,400 composite moves), verified  -> results/targeted_*.tsv
              b3_check.py           step 5 as published, from the step-4 model; with --all at every point -> results/b3_all_*.tsv
                                    (without --all only on the variant's misses -> results/b3_check_*.tsv)
              benchmark.py          timing of every component of Algorithm A+             -> results/benchmark*.tsv
              start_check.py        dependence on the starting model                       -> results/start_check.tsv
              remedy_check.py       the normal-form remedy on the surface (negative result)
              classify5.py          fineness and stratum of census points
              validate.py, depthlabel.py, run_census*.py, hard.py, fine.py   earlier label and validation scripts
  ml/         features.py           the 61 features of a moduli point
              analysis.ipynb        THE AUTHORITATIVE ANALYSIS: recomputes every number, table and figure of the paper
              fig_surface_section.py   the schematic of Figure 2a
run_slice7.sh                       0.1% sampling of the census shell 6 < H <= 7 during enumeration
results/final_*                     THE AUTHORITATIVE RESULT SET, written by analysis.ipynb (tables, figures, held-out evaluations, numbers)
results/                            the stored runs the notebook reads (pipeline_*, deep5_*, targeted_*, b3_check_*, benchmark*)
results/rebase_v1/                  the rebase's working files: detect_*.tsv (step-4 heights under both implementations, per point) and
                                    recompute_*.tsv (the recomputed rows)
```

The large data files are not in the repository: they are in the release **data-v1** (`gh release view data-v1` lists them,
`gh release download data-v1` fetches them). The notebook expects every file in the table below under `data/` or `results/`. In the
repository itself are the `b3_all_*`, `b3_check_*`, `targeted_*`, `benchmark*` and `final_*` files and `extra_keys_B5.txt`; everything else in
the table (the labels, the census files and samples, the `pipeline_*` and `deep5_*` runs, `start_check.tsv`) comes from the release.

## Data used by the paper

| file | location | content |
|---|---|---|
| `perclass_h4.tsv.gz`, `perclass_h5_sample3pct.tsv.gz` | `data/labels/` | exact minimal heights (h_min <= 4, and a 3% sample of h_min = 5) |
| `census_B5_points_classified.tsv.gz`, `census_B6_points_classified.tsv.gz` | `data/census/` | the census of M3(Q) to H <= 5 and H <= 6 |
| `B6_shell56_uniform10k.tsv`, `B7s/sample7_classified.tsv` | `data/census/` | the held-out samples at 5 < H <= 6 (uniform) and 6 < H <= 7 (0.1% thinning) |
| `pipeline_B5_v3.tsv` | `results/` | Algorithm A on the 61,725 points with H <= 5 |
| `deep5_B5_v3_locus_all.tsv` | `results/` | the reference search on the same points |
| `deep5_B5_v3_all.tsv`, `deep5_B5_v2.tsv`, `deep5_B5_v3.tsv` | `results/` | searches from the first-improvement variant's final model; historical controls only, but the notebook reads them |
| `b3_all_B5.tsv`, `b3_all_B6u.tsv`, `b3_all_B7.tsv` | `results/` | Algorithm A's answer (`b3A`) at every point of the three samples |
| `pipeline_B6_56u.tsv`, `deep5_B6_56u_locus.tsv`, `targeted_B6u.tsv` | `results/` | held-out shell 5 < H <= 6 |
| `pipeline_B7_67.tsv`, `deep5_B7_67_locus.tsv`, `targeted_B7.tsv` | `results/` | held-out shell 6 < H <= 7 |
| `targeted_B5_{misses,extra,genuine,surface,sample}.tsv` | `results/` | the repair below H = 5; together they cover every miss of Algorithm A (`extra`: its misses where the variant succeeded) |
| `benchmark.tsv`, `benchmark_B6u.tsv`, `start_check.tsv`, `b3_check_*.tsv` | `results/` | timing, start dependence, and the step-5 comparison on the variant's misses |

## Requirements

Python 3.12 with numpy, scipy, pandas, scikit-learn, matplotlib, sympy, mpmath and cypari2 (the Python interface to PARI/GP, which it bundles); gcc for the C enumerators. The search scripts use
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
python3 code/checks/b3_check.py --all --deep results/deep5_B6_56u_locus.tsv --out results/b3_all_B6u.tsv --workers 12
python3 code/checks/benchmark.py      --deep results/deep5_B6_56u_locus.tsv --n 1000 --with-deep --workers 8 --out results/benchmark_B6u.tsv
```

Below H = 5 the repair ran on the variant's misses, the surface and a sample; the misses of Algorithm A outside these were added with
`targeted_check.py --select keys --keys results/extra_keys_B5.txt --out results/targeted_B5_extra.tsv`. The notebook stops with an assertion
if any miss of Algorithm A lacks a verified repair run.

The stored `pipeline_*.tsv` files were produced with the first-improvement variant (`--step5 first`); Algorithm A's own answers and verified
models are those of `b3_all_*.tsv`.

**Algorithm A+ as a program.** `code/algorithm/aplus.py` runs Algorithm A+ on one point
(`python3 code/algorithm/aplus.py --key 23:0:0:22:-32:-128`). By default it selects the points for the deep search by the exact rule of
Section 8.2 (a multiple fixed point, the locus of Section 6.1; no classifier needed), which, compared at equal cost, recovers at least as many
smaller models as the classifier (`results/checks/rules_compare.csv`). `--rule classifier --triage results/final_triage_classifier.joblib`
uses the classifier and threshold that `analysis.ipynb` saves, as in the paper's evaluation, and `--rule either` either rule. Negative keys
need `--key=-23:0:0:168:-512:-8192`. The rules `classifier` and `either` require `--triage`; without it the
program stops with an error rather than silently skipping the deep search. `code/checks/aplus_check.py` runs it on a held-out sample and checks that every component and the answer agree with
the stored runs.

Then run `code/ml/analysis.ipynb` from top to bottom (two to three hours). It is the only analysis notebook: it writes every table
to `results/final_*.csv`, the figures to `results/final_fig_*.pdf`, the held-out evaluations to `results/final_H56_evaluation.json`
and `results/final_H67_evaluation.json`, and every number quoted in the text to `results/final_paper_numbers.json`. The figures of the paper are `final_fig_multiplicity.pdf` (Figure 1), `final_fig_surface3d.pdf` (Figure 2b) and `final_fig_surface_halves.pdf` (Figure 3); Figure 2a, a schematic, is drawn by `code/ml/fig_surface_section.py`, which reads its two rates from `final_paper_numbers.json`. The notebook also writes `final_fig_halg_pred.pdf`, which the paper does not use. The held-out
shell 5 < H <= 6 is always the uniform sample (`*_B6_56u*`, `*_B6u*`); the files of the first, non-uniform sample
(`pipeline_B6_56.tsv`, `deep5_B6_56_locus.tsv` in the release) are superseded: that sample had 0.76% of its points on the surface
xi1 = xi2 = 0, against 1.91% in the census.

Other entry points:

- census points: `gcc -O2 -o m3census code/enumerate/m3census.c -lm && ./m3census 4`; larger heights are enumerated in slices
  of xi0 (`./m3census B lo hi`), as in `run_slice7.sh`.
- maps of small naive height: `gcc -O2 -o census3 code/enumerate/census3.c && for c in 0 1 2 3 4; do ./census3 4 $c $((c+1)); done > records.tsv`.
- one point: `from descent import descend; from reduce import small_model; model, h_locus = small_model(descend(xi))`.

## Additional checks

Four checks beyond the analysis notebook: exact minimal heights by exhaustive enumeration, the selection rules of Algorithm A+ compared
at equal cost, the primes above 13 at which the reference search does not move, and a baseline with SageMath. The scripts are in
`code/checks/`, the outputs in `results/checks/`; all scripts run from the repository root.

| script | what it does | output |
|---|---|---|
| `certify_enum.c` | exhaustive enumeration of the primitive maps with \|c_i\| <= H, filtered to the moduli points of the three samples (exact absolute invariants as a hash prefilter, then the canonical representative of `census3.c`) | `results/checks/h7.tsv.gz` |
| `certify_compare.py` | exact h_min from those hits, against Algorithm A's answer and the reference search's best | printed |
| `rules_compare.py` | the selection rules of Algorithm A+ at equal budget (points searched and benchmark time); recomputes the H <= 5 out-of-fold scores, uses the stored held-out scores | `results/checks/rules_compare.csv`, `rules_curve.csv`, `scores_*.csv` |
| `bigprime_check.py` | the blind spot of the reference search: one conjugation at each prime 13 < p <= 400 with p^2 \| Res, then step 5 as published | `results/checks/bigprime*.tsv` |
| `sage_points.py`, `sage_baseline.py`, `sage_compare.py` | the Sage baseline: `minimal_model()` then `reduced_form()` (passagemath 10.8, default options, 60 s per point, one retry with `prec=1000`), from the descended model | `results/checks/sage_out*.tsv`, `sage_summary.csv` |

```
gcc -O3 -march=native -Icode/enumerate -o certify_enum code/checks/certify_enum.c
tail -q -n +2 results/b3_all_B5.tsv results/b3_all_B6u.tsv results/b3_all_B7.tsv | cut -f1 | sort -u > targets.txt
./certify_enum 7 0 8 targets.txt | gzip > results/checks/h7.tsv.gz   # about 25 CPU-minutes; split the range 0..8 of c0 across cores
python3 code/checks/certify_compare.py 7 results/checks/h7.tsv.gz
python3 code/checks/rules_compare.py results/checks
python3 code/checks/bigprime_check.py results/checks/bigprime.tsv 54 0 0 400
python3 code/checks/bigprime_check.py results/checks/bigprime_ho.tsv 0 50 50 400   # each writes OUT.0; the stored files are renamed to OUT
pip install passagemath-schemes passagemath-flint passagemath-pari passagemath-symbolics   # in a separate virtual environment
python3 code/checks/sage_points.py results/checks/points.tsv
SAGE_PYTHON=/path/to/sage-venv/bin/python code/checks/sage_watchdog.sh results/checks/points3_0.tsv results/checks/sage_out_0.tsv 180
python3 code/checks/sage_compare.py
```

The Sage experiment uses the 300-point design of `results/checks/sage_design.tsv`; which raw file holds which points, and why the first run
was redone, is in `results/checks/SAGE_PROVENANCE.md`. `sage_compare.py` reads exactly those raw files and stops if they do not cover the design.
Long Sage runs should go through `sage_watchdog.sh` (some Sage calls ignore the 60 s alarm).

`certify_compare.py` certifies h_min = H+1 whenever no model of height <= H exists and Algorithm A or the reference search has one of
height H+1, and counts the failures of Algorithm A and of the reference search over all certified points (it reports the one failure of
Algorithm A, at h_min = 8).


## File formats

- census (classified): `key \t stratum \t fine \t S \t H`, where key is the canonical representative `xi0:xi1:xi2:xi3:xi4:xi5`.
- pipeline (no header): `key, H, status, h_descent, h_locus, h_alg, model (c0,...,c7), secs`; here `h_alg` is the first-improvement variant's answer.
- reference search: `key, H, start, h_start, h_alg, status, depth_done, primes_used, primes_skipped, best_by_depth, nodes,
  nodes_to_best, h_best, improved, verified, path, best_model, secs`; `path` lists the moves (`T+`, `T-`, `S`, `N`, `p<p>a<a>`, `p<p>v`).
- targeted repair: `key, h_alg, h_best, best_d3, h_step4, h_targeted, h_targeted_then_step5, candidates, secs, verified, model, status`;
  `status` is `ok` only if the repaired model passes verification (`verified = 1`), otherwise `unverified`, and such rows are never used.
- step 5 (`b3_check.py`): `key, h_alg, h_best, b3_ref, b3A1, b3A, primes_used, model, verified, status`; `model` is Algorithm A's model,
  verified by recomputing its invariants (`status` is `ok` only if `verified = 1`); `b3A` is Algorithm A's answer (step 5 as published),
  `b3A1` the best of a single depth-3 neighbourhood with step 5's moves, `b3_ref` the same with the reference search's moves, `h_alg` the variant's answer.
- records: `key \t h \t stratum \t c0,...,c7`; classes: `key \t h_min \t stratum \t n_records`;
  perclass: `key \t h_min \t stratum \t n_hmin_reps \t res_hmin \t res_min \t hmin_model_is_resmin \t model`.
- strata: U generic, L1 C2 (xi2 = xi3 = 0), L2 C2 (xi5 = m12 = 0), L3 C3, L4 V4, L5 V4, L6 A4, L7 D4.
