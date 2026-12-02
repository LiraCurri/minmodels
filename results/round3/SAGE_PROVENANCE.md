# Provenance of the Sage baseline (Table 11)

**Design.** `sage_design.tsv` lists the 300 points of Table 11 (140 random points: 60 at H <= 5, 40 in each held-out sample; 162 random misses
of Algorithm A: 81, 40 and 41; two points are both). The design was not drawn in one step: it is the union of the points already run when the
Sage experiment was cut down for time (the first 60 below) and a seeded random completion (`points3_*.tsv`, numpy seed 4). It is fixed by
this file, not by a seed.

**Raw records, all under the protocol of the paper** (passagemath 10.8.15, `minimal_model()` then `reduced_form()` with default options,
60 s per point with `cysignals.alarm`, one retry with `prec=1000` when Sage reports insufficient precision, a watchdog that kills a worker
stuck for more than 180 s on one point and records `timeout_hard`):

| file | points | how produced |
|---|---|---|
| `run2_protocol60s_retry.tsv` | 26 | the second run, already under the protocol |
| `sage_rerun34_0.tsv`, `sage_rerun34_1.tsv` | 34 | rerun on 2026-12-01 of the 34 points of the first run (inputs `rerun34_*.tsv`) |
| `sage_out_0.tsv` | 120 | worker 0 on `points3_0.tsv` |
| `sage_out_1.tsv`, `sage_out_2.tsv` | 96 + 24 | worker 1 on `points3_1.tsv`; worker 2 on the rest of it in reverse order (`points3_2.tsv`); they overlap on one point, with the same result, and the first record is kept |

**Superseded.** `sage_out.tsv` is the original output of the first two runs (60 points). Its first 34 records
(`run1_protocol120s_noretry.tsv`) were produced with a 120 s limit and no precision retry, which is not the protocol of the paper; they are
kept for the record and not used. Under the protocol, 5 of the 6 errors among those 34 points succeed with the retry; the 2 timeouts remain.

**Regeneration.** `python3 code/checks/sage_compare.py` reads exactly the six raw files above, checks that they cover the 300 points of the
design and nothing else, verifies every returned model by recomputing its canonical invariants, and writes `sage_summary.csv` and
`sage_merged.csv`.
