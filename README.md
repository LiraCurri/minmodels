# minmodels — learning minimal models of cubic rational maps

Working repository for the ML paper. Everything here was generated from the formulas in
Badr–Shaska–Shaska (JSC, invariants and strata) and the M3 paper (canonical representatives,
Algorithm 8.1), independently of the production code of those papers.

## Layout

```
code/
  enumerate/   census3.c, inv_gen.h   C enumerator of maps by naive height (exact invariants, canonical class key)
               m3census.c             C enumerator of M3(Q) points by weighted moduli height
               fastinv.py             exact invariants in Python (reference implementation; inv_gen.h is generated from the same formulas)
               gen.py                 Python enumerator + canonical form + stratum (slow; used for cross-checking the C code)
               classes.py             in-memory class aggregation for small runs (use sort+awk for h >= 4, see results/REPRODUCTION_NOTES.md)
  algorithm/   descent.py             step 1: explicit descent from a fine moduli point (PARI qfsolve)
               resmin.py              conjugation, tree moves, resultant-minimality test, greedy descent (step 2)
               reduce.py              steps 2-5: minimal-resultant locus, reduction at infinity, local search; small_model()
               perclass.py            per-class minimal model + off-locus flag from the records
  ml/          features.py            moduli-point features (invariants, weight-zero coords, m12, I6, valuations, residues)
  checks/      validate.py, depthlabel.py, run_census*.py, hard.py, fine.py   scripts that produced results/ and data/labels/
data/
  classes/     records_h4.tsv.gz (20.5M maps), classes_h4.tsv.gz (4.79M classes), classes_h5.tsv.gz (24.4M classes)
  labels/      perclass_h4.tsv.gz (minimal model, resultants, off-locus flag per class, h<=4)
               perclass_h5_sample3pct.tsv.gz (same for 587,707 classes with h_min=5)
               depth_labels.csv (6,994 off-locus classes: h_locus, local-search depth needed)
  census/      census_B4_points.txt.gz (1,567,962 points of M3(Q), weighted height <= 4)
               census_h_alg_15k.csv (15,075 fine points with descended height and reduced height h_alg)
results/       validate_h4.csv, hard.csv, census_models_stratified_4725.csv, REPRODUCTION_NOTES.md
paper/         main.tex (draft), RUNPLAN.md (experiments to run, in order)
```

## Running

Python 3.12, numpy, pandas, scikit-learn; `pip install cypari2` for descent.py and for factoring in reduce.py.
The Python modules import each other by bare name; set `PYTHONPATH=code/enumerate:code/algorithm:code/ml` from the repo root.

- Regenerate the h<=4 records: `gcc -O2 -o census3 code/enumerate/census3.c && for c in 0 1 2 3 4; do ./census3 4 $c $((c+1)); done > records.tsv` (42 s).
- Classes: `cut -f1-3 records.tsv | LC_ALL=C sort -k1,1 | awk ...` (see results/REPRODUCTION_NOTES.md for the awk).
- Census points: `gcc -O2 -o m3census code/enumerate/m3census.c -lm && ./m3census 4` (43 s).
- Full pipeline on a point: `from descent import descend; from reduce import small_model; q = descend(xi); model, h_locus = small_model(q)`.

## Data formats

- records: `key \t h \t stratum \t c0,...,c7` where key = canonical representative `xi0:xi1:xi2:xi3:xi4:xi5`.
- classes: `key \t h_min \t stratum \t n_records`.
- perclass: `key \t h_min \t stratum \t n_hmin_reps \t res_hmin \t res_min \t hmin_model_is_resmin \t model`.
- Strata: U generic, L1 C2 (xi2=xi3=0), L2 C2 (xi5=m12=0 + two equations), L3 C3, L4 V4, L5 V4, L6 A4, L7 D4.
