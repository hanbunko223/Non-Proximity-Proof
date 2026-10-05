# LLSH

LLSH preserves the most recent 82.1% lattice-LSH classifier: 114 false positives
and 65 false negatives on the 1,000 SIFT queries. The earlier 82.1% variant with
126 false positives remains unchanged in `artifacts/lattice_lsh_accuracy/`.
The original 16-table KZH proof implementation remains unchanged in `lsh/`.
Both named lattice methods now also have a separate polynomial-opening proof
path: see [PROOFS.md](PROOFS.md), `llsh/proof.py`, and `lfp/proof.py`.
The current certificate format omits static `C,D_X` already held in the
verifier snapshot. Updated measurements are in `artifacts/lattice_compact/`;
the simpler 32-table low-FP profile is documented in `../lfp32/README.md`.

The database is the existing 100,000 centered SIFT128 vectors, with coordinates
in `[-128,127]`. Exact far labels mean nearest squared distance **greater than**
49,460. Positive means **classified far**: a false positive is an actually near
query accepted as far; a false negative is an actually far query rejected.

## Frozen parameters

Each of 128 tables uses a 32-dimensional Gaussian projection, a shift, and
nearest-point decoding in the product lattice `E8^4`. Hash labels are exact
packed lattice coordinates, not a lossy secondary hash. For table `t`:

`h_t(x) = CV_E8^4((x @ A_t)/(alpha * sqrt(49460)) + b_t)`.

| Table IDs (zero-based, inclusive) | Count | Width multiplier alpha | Weight |
|---|---:|---:|---:|
| 0–31 | 32 | 3.6 | 7 |
| 32–95 | 64 | 3.8 | 5 |
| 96–127 | 32 | 4.2 | 3 |

Let `e1,e2,e3` be the empty-table counts in these groups. Classify far iff
`7*e1 + 5*e2 + 3*e3 >= 585`. Tables are empty when the query's bucket contains
no database vector. The entire index is built before queries arrive.

`profile.json` freezes the parameters, encoding bounds, dataset digests, and
projection digest. `projections.npz` contains the exact seed-7 coefficients and
shifts copied byte-for-byte from the accuracy experiment. `lattice.cpp` is the
unchanged native decoder and index from that experiment. Each label uses 196
bits, stored in four 64-bit limbs with checked injective packing. The shared
Python runtime verifies profile bounds, digests, and signed-int8 coordinates.

## Run

Requires Python with NumPy and a C++17 compiler. No experimental scripts or
cached bucket files are required to run either named method.

```bash
# From the repository root. Use a Python installation that has NumPy.
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/run.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp/run.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/validate.py
```

On the development machine, the NumPy-equipped interpreter is
`/opt/anaconda3/bin/python3`. Native compilation happens automatically into
`artifacts/llsh_build/`. Results and per-query decisions go to `artifacts/llsh/`
and `artifacts/lfp/`; `--output-dir` changes the destination. `--rounds` defaults
to three passes over all 1,000 queries for single-query timings. There is no
query-result cache. The validator independently rebuilds every distinct table
using NumPy decoding and unpacked coordinate tuples, and checks wide packing,
threshold decisions, malformed inputs, and both confusion matrices.

For a long-lived process, construct `llsh.runtime.PreparedIndex(profile_path,
database_path)` once and call `.query(vector)` within its context manager.
The instance holds reusable buffers and is not thread-safe. The saved profile
is tied to the benchmark database digest. Query vectors can be new signed-int8
vectors; the classifier does not require their exact nearest distances.

## Results

| Method | TP | FP | TN | FN | Accuracy |
|---|---:|---:|---:|---:|---:|
| LLSH | 434 | 114 | 387 | 65 | 82.1% |
| LFP | 315 | 49 | 452 | 184 | 76.7% |

Both use the same 1,000 tuning queries (499 far, 501 near); these are not
held-out error guarantees. In particular, `FP < 50` is an observed constraint
on this benchmark, not a worst-case guarantee for future queries.

On the local Apple M1 Pro, isolated runs of the new entry points measured:

| Measurement | LLSH | LFP |
|---|---:|---:|
| Index preprocessing | 5.377 s | 5.501 s |
| First query | 1.518 ms | 0.849 ms |
| Subsequent query median | 0.170 ms | 0.174 ms |
| Subsequent query p95 | 0.326 ms | 0.332 ms |
| Peak process RAM, including setup | 641.1 MiB | 648.9 MiB |

Preprocessing includes loading and checking the profile/projections/database,
projecting database vectors, decoding, sorting, and storing all table indices.
Queries include coordinate validation, projection, decoding, exact bucket
lookups, scoring, and construction of the result. Timings exclude compilation;
medians/p95 use 2,999 subsequent calls after the first call, without caching.

The `run.py` entry points implement **classifiers only**. The separate
`proof.py` entry points construct PCS commitments and generate and verify
weighted non-membership certificates, documented in [PROOFS.md](PROOFS.md).
The hash-index timings above and original 16-table proof timings must not be
attributed to the new proof path. Scores such as 585 or 402 are not numbers
of polynomial openings.

Search details, measurements, and validation are under
`artifacts/lfp_tuning/`. See also `../lfp/README.md` for the low-FP profile.
