# LFP32: 32 tables, one width, equal weights

This simpler low-FP profile uses the existing seed-7 `E8^4` lattice hash with
32-dimensional Gaussian projections, the first 32 tables from
`../llsh/projections.npz`, width multiplier **4.6**, and weight **1** per table.
The database is the unchanged 100,000 centered SIFT128 vectors and squared
radius is **49,460**. Labels retain checked 196-bit injective packing.

Classify far iff **at least 27 of 32 tables are empty**. The saved single-width
configuration used threshold 24. Only the threshold was retuned; the width,
seed, projections, weights and table count were fixed. We evaluated thresholds
1 through 32 and chose the FP count closest to 50 (ties favor fewer FP, then
more TP, then the lower threshold). `profile.json` freezes the result.

| Threshold | TP | FP | TN | FN | Accuracy |
|---|---:|---:|---:|---:|---:|
| 24, earlier configuration | 387 | 100 | 401 | 112 | 78.8% |
| **27, LFP32** | **254** | **47** | **454** | **245** | **70.8%** |

Positive means classified far. There are 501 actually near and 499 actually
far queries. FP rate is 47/501 = 9.38%; far recall is 254/499 = 50.90%.
All 1,000 queries are tuning queries, including in the earlier width search.
These are not held-out guarantees or cryptographic exact-farness guarantees.

## Proof system and measured performance

The shared prepared KZH-4 backend commits all 32 characteristic polynomials
before queries. An accepted request opens the **first 27 empty tables in
ascending ID order**. Rejections produce no openings. The compact v2 format
omits static `C,D_X`, taking them from the authenticated verifier snapshot.
Public query labels, snapshot identity, distinct table IDs, nonzero evaluations,
threshold and all query-dependent KZH equations are verified. Database-to-table
preprocessing remains trusted, as in LLSH/LFP. See `../llsh/PROOFS.md`.

On the local Apple M1 Pro, eight workers, 100,000 vectors and query 574:

| Measurement | LFP32 |
|---|---:|
| Query proving, median of 20 subsequent requests | 83.9 ms |
| Verification, median of 20 | 56.8 ms |
| First proof after readiness | 86.8 ms |
| Complete proof payload | 63.9 KiB |
| KZH openings for query 574 | 27 |
| Prover peak RAM, including initialization | 0.410 GiB |
| Verifier peak RAM, including initialization | 34.5 MiB |
| Database preprocessing, reusing SRS | 26.584 s (new) |
| Prover initialization before queries | 0.365 s |
| Verifier initialization before queries | 0.278 s |

Query timing includes hashing, bucket lookup, subset selection, fresh openings,
serialization, file output and local IPC. Verification is separate. Setup,
initialization and network transfer are excluded. Size includes the envelope
and all referenced artifacts, excluding the preinstalled snapshot and SRS.
RAM is the complete backend process peak; the Python client is excluded.

Query 574 is truly far and has 30 empty tables. All 1,000 decisions, scores
and 32,000 bucket flags match the saved experiment. All 32,000 query labels
also agree between Go and the preserved C++/NumPy hash. Ten other accepted
queries verified successfully. Small/full proof and snapshot-tampering checks
pass. Raw records are under `artifacts/lattice_compact/lfp32/`; the prepared
snapshot is under `artifacts/lattice_proofs/lfp32/snapshot/`.

## Run

From the repository root, using Python with NumPy and Go on PATH:

```bash
# Generate and verify a proof (setup runs only if no snapshot exists).
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp32/proof.py
# Optional index-only classification benchmark.
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp32/run.py
# Reproduce the threshold selection from saved table flags.
python3 lfp32/tune.py
# Full proof measurement and validation.
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/benchmark_proof.py --method LFP32
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/validate_proof.py
```

The measured interpreter is `/opt/anaconda3/bin/python3`. Original methods,
LLSH/LFP frozen profiles, projection coefficients and dataset files are
unchanged. Both 32-table thresholds now have a measured Exact-Flock hybrid benchmark; see below.


## Completed mean prover times

| Hybrid | Mean prover time over 499 far queries |
|---|---:|
| 32 tables, E=24 + Exact-Flock | **2.63 s** |
| 32 tables, E=27 + Exact-Flock | **5.91 s** |

All 998 certificates verified. These are measured response means, including
fallback classification, distance scan, fresh proving, serialization, output
and IPC. Setup, initialization and verification are excluded.

Run `python3 lfp32/hybrid.py` from the repository root; use `--threshold 24`
or `--threshold 27` to select one run. Raw records are in `artifacts/hybrid32/`.
