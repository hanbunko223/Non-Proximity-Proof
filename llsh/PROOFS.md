# Compact LLSH, LFP and LFP32 polynomial-opening proofs

The frozen classifiers share a compact KZH-4 proof path. Run from the repository
root with a Python installation containing NumPy and Go available on PATH:

```bash
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/proof.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp/proof.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp32/proof.py
# Full query benchmark, 20 subsequent repetitions plus 10 distinct queries:
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/benchmark_proof.py
# Cross-language hashing and small adversarial integration checks:
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/validate_proof.py
```

## Measured performance

On the existing 100,000-vector SIFT128 database, query 574, eight Go workers:

| Measurement | LLSH | LFP | LFP32 |
|---|---:|---:|---:|
| Query proving, median of 20 subsequent requests | 318.4 ms | 353.6 ms | 83.9 ms |
| Verification, median of 20 | 218.3 ms | 240.8 ms | 56.8 ms |
| First proof after readiness | 334.1 ms | 362.9 ms | 86.8 ms |
| Complete proof payload | 259.5 KiB | 287.8 KiB | 63.9 KiB |
| KZH openings for query 574 | 110 | 122 | 27 |
| Prover peak RAM, including initialization | 1.566 GiB | 1.654 GiB | 0.410 GiB |
| Verifier peak RAM, including initialization | 33.8 MiB | 35.8 MiB | 34.5 MiB |
| Database preprocessing, reusing SRS | 104.979 s (previous) | 105.286 s (previous) | 26.584 s (new) |
| Prover initialization before queries | 1.574 s | 1.278 s | 0.365 s |
| Verifier initialization before queries | 1.015 s | 1.025 s | 0.278 s |

All certificates verified successfully, including ten additional accepted
queries per method. All 1,000 classifier results match the saved experiments.
Across accepted queries, opening counts are 110–117, 121–124 and exactly 27,
respectively. Full measurements and validation are in
`artifacts/lattice_compact/REPORT.md`. Historical full-format measurements in
`artifacts/lattice_proofs/` are preserved; the existing 128-table snapshots
were reused without changes. LFP32 setup was measured from raw database input.

The development machine uses `/opt/anaconda3/bin/python3`. The default query
index is 574; all three methods accept it. `--query-index` selects a different query.
`--setup-only` builds a snapshot without receiving a query. `--workers` defaults
to eight. The separate `run.py` entry points remain accuracy/index benchmarks.

## Statement and certificate

For each of 128 tables (32 for LFP32), trusted preprocessing builds
`P_t(X) = product_i (X - h_t(v_i))` and commits to the coefficient vector with
the existing KZH-4 implementation. Every database vector contributes a root,
including repeated labels. At N=100,000, each coefficient vector is padded to
131,072 field elements. Labels use checked 196-bit packing into BLS12-381 Fr.
The query-independent projection coefficients, shifts, widths, weights,
threshold, encoding bounds, and commitments belong to the expected snapshot.

On receiving a query, the prover computes its labels and looks them up in
preprocessed exact bucket indexes. Among empty tables it chooses the largest
weights first, breaking ties by table ID, until their sum reaches the frozen
threshold. This minimizes the number of openings for that query. The selected
IDs are serialized in ascending order. The prover then generates fresh KZH
openings and nonzero evaluations for those tables. No query or opening cache
is used. A query below threshold returns "not proven far" and no certificate.

The verifier recomputes labels from the public query and expected snapshot.
It checks unique, ascending table IDs, their total weight against the expected
threshold, canonical nonzero evaluations, the univariate-to-multilinear
evaluation relation, all KZH openings, and matching snapshot commitments.
The envelope binds the query and snapshot. Neither the threshold nor the
claimed total empty-table count is accepted from the prover. No circuit is
used, and the database-to-polynomial transformation remains trusted.

LFP32 uses one width, `alpha=4.6`, equal weights and threshold 27. Thus the
shared selector generates openings for the first 27 empty tables by ID.
Its profile and tuning results are documented in `lfp32/README.md`.

New certificates identify `lattice-weighted-kzh4-compact-v2`. Each binary
artifact starts with `LKZHC002` and contains only `DY`, `DZ` and `FStar`.
The verifier supplies the omitted `C` and `DX` from the expected snapshot,
whose static pairing relation is checked at initialization. It validates
exact artifact sizes and dimensions before allocation, subgroup membership,
canonical field encodings, and all online equations. The legacy v1 envelope
and full artifacts are still accepted through an explicit separate decoder;
changing an envelope's version cannot reinterpret a compact artifact as full.

Any set of distinct, valid, nonzero openings whose weights reach the threshold
proves classifier acceptance: all weights are positive, so omitted tables
cannot reduce the total score. The verifier need not know whether the prover
chose a minimum-size certificate. A valid certificate proves this lattice
predicate; it does not remove the classifier's empirical false positives.

The KZH univariate reduction opens the multilinear extension of coefficients
at coordinates derived from powers of the packed label. Its denominator is
checked for zero. Unsupported exceptional points fail closed. The original
KZH primitives, product tree, prepared MSMs and strict opening decoder are
copied into `llsh/kzh_gnark/`; the original `lsh/` and original Go backend are
unchanged. The isolated module references the existing vendored Go dependencies.

## Preprocessing versus query work

Database preprocessing constructs all table polynomials, commitments, sorted
bucket indexes and auxiliary KZH state. It reuses the existing n17 SRS in
`artifacts/lsh_optimized/kzh_n17.srs`; if absent, setup generates it. Fresh
setup is local trusted benchmark setup, not a multiparty ceremony. Results
under `artifacts/lattice_proofs/{llsh,lfp}/` record the actual setup/SRS timing.

Before readiness, the persistent prover loads polynomial coefficients and
indexes, checks snapshot bindings, allocates scratch space, and constructs
fixed-basis MSM tables. The verifier loads only public snapshot files and
public SRS material, checks static commitment relationships, and prepares
pairing tables. Both initialization times are reported separately. No
query-dependent initialization is deferred past readiness.

Reported query response includes hashing, index lookup, subset selection,
fresh openings, serialization, writing all referenced proof files, and local
JSON IPC. Verification includes query hashing, proof-file reads, commitment
matching and every query-dependent KZH check. Network transmission is excluded.
Proof size includes the JSON envelope and every referenced compact binary
artifact. Static C/DX are not repeated; public snapshots and the SRS are
excluded from per-query size. At this database size, each artifact shrinks
from 3,668 to 2,080 bytes, saving 1,588 bytes per opening. Total LLSH/LFP
payloads shrink by approximately 39.7%; the arithmetic is unchanged.
RAM is the peak
RSS of each whole Go process; setup and online processes are measured separately.

## Snapshot layout and validation

Public verifier files are `metadata.json`, `profile.json`, `projections.bin`
and `commitments/`. Files in `prover_state/` are unnecessary for verification.
The snapshot ID binds metadata, the profile/projection/SRS digests, and every
public commitment artifact. Snapshot initialization also checks the expected
external classifier-profile digest, preventing a silently changed threshold.

The LLSH/LFP classifier `profile.json` files are retained byte-for-byte, including their
historical `proof_system_implemented: false` calibration annotation. The new
proof protocol is identified separately by `lattice-weighted-kzh4-v1` in
snapshot metadata; that historical annotation is not a runtime capability flag.
The compact query format has its own v2 version and does not change snapshot
metadata or snapshot identities. LFP32 has a new independently frozen profile.

Go and the original C++/NumPy implementation agree on every one of the 128,000
query labels for each 128-table method, plus all 32,000 labels for LFP32.
Go uses fixed-order binary64 projections with
explicit rounding at operations; setup and online hashing use the same code.
The frozen coefficient file is exported without quantization. Full snapshot
validation also compares every empty-table flag and all 1,000 decisions
for each method against the saved experiments.

Tests cover greedy minimum opening counts, wide packing, KZH arithmetic and
prepared/unprepared agreement, valid small and full certificates, zero
evaluations, duplicate/missing/out-of-range IDs, altered labels and opening
values, altered commitments, truncated artifacts, wrong queries/snapshots,
prover-supplied thresholds, mismatched expected profiles, public-only
verification and rejected database-member queries. Compact-format tests also
reject bad headers, oversized dimensions, noncanonical field values, trailing
bytes, other-table openings, and substituted snapshot commitments. Full
measurements and validation records are under `artifacts/lattice_compact/`.
