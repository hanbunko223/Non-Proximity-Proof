# LFP: low false positives

LFP uses the same E8-product hashing and weighted empty-table classifier as
LLSH, tuned to **fewer than 50 false positives** on the existing 1,000 SIFT
queries. It shares the preserved native decoder, runtime, and exact projection
manifest in `../llsh/`; its distinct frozen parameters are in `profile.json`.

| Table IDs (zero-based, inclusive) | Count | Width multiplier alpha | Weight |
|---|---:|---:|---:|
| 0–31 | 32 | 3.4 | 3 |
| 32–63 | 32 | 3.6 | 2 |
| 64–127 | 64 | 3.8 | 4 |

Classify far iff `3*e1 + 2*e2 + 4*e3 >= 402`, where each `ei` is the number
of empty tables in the corresponding group. Each hash projects SIFT128 into
32 dimensions, divides by `alpha * sqrt(49460)`, adds the frozen shift, and
decodes to `E8^4`. Seed 7 and the 128-table limit are unchanged.

The result is **49 FP, 184 FN, 315 TP, 452 TN: 76.7% accuracy**. The false-positive
rate is 49/501 = 9.78%; genuine-far acceptance is 315/499 = 63.13%.
Relative to the preserved LLSH profile, this removes 65 false positives at the
cost of 119 additional false negatives and 5.4 percentage points of accuracy.

The bounded search rescored 19,610 distinct previously explored E8 profiles at
the strict FP cap of 49. It then searched primitive positive weights 1–12 on
the three leading distinct width/allocation profiles and the original LLSH
allocation, for 23,114 distinct models in total. Selection maximizes true-far
acceptance subject to the cap, then prefers fewer false positives and smaller
models. Merely raising LLSH's threshold to 614 gives only 276 TP with the same
49 FP (72.8% accuracy); tuning widths and weights retains 39 more true-far
queries. This is the best result in the bounded search, not a global optimum.

```bash
# From the repository root, using Python with NumPy installed:
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp/run.py
```

The new entry point measured 5.501 s of index preprocessing, 0.849 ms for the
first query, 0.174 ms median for subsequent queries, and 648.9 MiB peak process
RAM. These are **hash-index timings**, excluding cryptographic proofs. The
classifier runtime is shared with LLSH. A separate KZH proof path is now
available through `python3 lfp/proof.py`; see [../llsh/PROOFS.md](../llsh/PROOFS.md)
for the protocol, preprocessing, query benchmark and validation instructions.

All 1,000 queries were used for tuning. The observed FP bound is not a
guarantee on held-out or adversarial queries. The SIFT data and prior method
implementations are unchanged. Full reproduction and validation instructions
are in `../llsh/README.md`; search artifacts are in `artifacts/lfp_tuning/` from
the repository root.
