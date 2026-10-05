# Verifiable Vector Farness

This repository contains five proof systems for demonstrating that a query is
far from a 100,000-vector centered SIFT database. The fixed benchmark uses
128-dimensional signed 8-bit vectors, SIFT query 574, seed 7, and global radius
`r² = 49,460`.

Generated proofs, trusted setup material, compiled binaries, and logs are placed
under ignored build or `artifacts/` directories. Each launcher takes no
arguments and compiles a missing native backend automatically.

## LSH

LSH uses `T=16`, `k=16`, bucket width `w=32768`, and signed 8-bit deterministic
projections. It has no distance circuit: the proof consists of 16 KZH openings
showing that the query has no collision in any committed LSH table. The radius
is used only to measure empirical accuracy.

```bash
./scripts/lsh.sh
```

The launcher now uses a persistent Go prover with KZH-4 preprocessing. Database
setup builds the same characteristic polynomials with a balanced FFT product tree
and saves their commitments and auxiliary data. Before receiving queries, the
prover loads these files, prepares fixed-base MSM lookup tables, and allocates
reusable evaluation buffers. Each query then computes its 16 labels and openings;
it does not reconstruct commitments or reload the SRS. The original native path
remains available through `lsh/run.py --legacy` with the same benchmark arguments.

On the Apple M1 Pro (8 cores), the optimized 100,000-vector SIFT benchmark for
query 574 measured:

| Measurement | Time / size |
|---|---:|
| Database preprocessing, including fresh SRS generation | 15.592 s |
| Prover process initialization, before queries | 0.102 s |
| First query response after initialization | 58.8 ms |
| Subsequent query response, median of 20 | 55.9 ms |
| Verifier process initialization, before queries | 0.141 s |
| Query verification, median of 20 | 39.5 ms |
| Complete proof payload, 16 openings plus JSON | 61.465 KiB |
| Prover peak RSS during measured queries | 176.38 MiB |
| Database preprocessing peak RSS | 304.53 MiB |

Query response includes labels, polynomial evaluation, opening generation,
serialization, writing the proof, and local request/response IPC. It excludes
database preprocessing and process initialization, which finish before the
service receives the query. No query results or query-dependent openings are
cached. The first query has no additional deferred preprocessing. These are local
timings; network transfer is not measured. Peak RSS is measured in the complete
single-process Go backend, separately from the benchmark client.

The original prover was remeasured three times against the same snapshot: median
13.5065 s proving and 593.647 ms verification. The optimized prover is about
242 times faster. All 16 binary opening artifacts are byte-identical between
implementations; the JSON envelope has slightly different whitespace. The proof
format, KZH scheme, LSH parameters, polynomial root multiplicities, and trusted
preprocessing assumption are unchanged. Only the transformed LSH polynomials
need to be committed; this setup does not produce a proof that they were derived
from the original database.

Full measurements and validation results are in
`artifacts/lsh_optimized/benchmark.json`. To reproduce the benchmark after running
the launcher (the legacy native binaries must also be built for the comparison):

```bash
cmake -S SNARKPEG_Commit -B SNARKPEG_Commit/cmake-build-release -DCMAKE_BUILD_TYPE=Release
cmake --build SNARKPEG_Commit/cmake-build-release --target lsh_query_p lsh_verify_query --parallel 6
python3 lsh/benchmark_prepared.py \
  --snapshot artifacts/lsh/snapshot_sift100k_T16_k16_w32768_p8 \
  --srs artifacts/kzh_srs/bls12_381_KZH4_gnark_n17.srs
```

For repeated requests in one process, use `lsh.prepared.PreparedLSH` as a context
manager and call `request("prove", query, proof_path)` after construction returns.
Use a separate instance with `mode="verifier"` and `request("verify", query,
proof_path)` for verification. The verifier loads only public snapshot artifacts
and SRS verification material. It validates static commitment relationships once,
checks them against every received proof, and fully checks the query-dependent
points and equations on every request.

Validation includes agreement with independent Python labels for all 1,000 SIFT
queries, original-verifier compatibility, multiple distinct accepted queries,
database-member rejection, malformed/tampered proof rejection, product-tree and
MSM arithmetic cross-checks, and Go race-detector checks.

## LLSH and LFP: lattice classifiers

The preserved 82.1% lattice-LSH method is named **LLSH**. Its new low-false-positive
profile is named **LFP**. Both use 128 E8-product tables with multiple widths and
weighted empty-table thresholds on the same 100,000-vector SIFT database.

| Method | False positives (near accepted as far) | False negatives (far rejected) | Accuracy |
|---|---:|---:|---:|
| LLSH | 114 | 65 | 82.1% |
| LFP | 49 | 184 | 76.7% |

```bash
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 llsh/run.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 lfp/run.py
```

These entry points preserve and evaluate the **classifiers**; the original
16-table KZH proof implementation above is unchanged. The 128-table profiles
also have separate KZH proof entry points, `llsh/proof.py` and `lfp/proof.py`,
with full query benchmarks in `llsh/benchmark_proof.py`; see
[llsh/PROOFS.md](../llsh/PROOFS.md). LFP's strict `FP < 50` constraint is measured
on the 1,000 tuning queries, not guaranteed on unseen queries.
Frozen parameters, code, timings, and validation instructions are in
[llsh/README.md](../llsh/README.md) and [lfp/README.md](../lfp/README.md).

## V3DB

V3DB uses IVF-PQ with `n_list=2048`, `n_probe=16`, `M=8`, 256 codewords, and
top-1. The adapted full-root Plonky2 proof verifies the IVF and codebook
commitments and proves that the minimum approximate distance is greater than
the public radius squared.

```bash
./scripts/v3db.sh
```

The compiled Python module name `zk_IVF_PQ` comes from the original
[V3DB](https://github.com/Relaxed-System-Lab/V3DB) Rust crate. The top-level
`zk_IVF_PQ` package in this repository is a local loader for that extension, not
a separate method.

## Quantized JL-KZH

Quantized JL applies a seed-7 Rademacher projection to 32 dimensions, rounds
`Sx/462` to the nearest integer with half values away from zero, and clips to
signed 8-bit coordinates. The transformed radius squared is 7. JL-KZH proves
that every quantized projected distance is greater than 7 using GKR and KZH,
with 21 slack bits.

```bash
./scripts/jl_kzh.sh
```

## Quantized JL-Flock

JL-Flock proves the same 32-dimensional quantized predicate and uses exactly
the same transformed database, query, and threshold as JL-KZH. Its backend is
[Flock](https://github.com/succinctlabs/flock) with the Ligerito polynomial
commitment scheme.

```bash
./scripts/jl_flock.sh
```

## Exact-Flock

Exact-Flock works directly on the original 128-dimensional signed 8-bit
vectors. It proves that every exact squared Euclidean distance is greater than
49,460, using 9-bit differences and a 23-bit distance accumulator.

```bash
./scripts/exact_flock.sh
```

## Accuracy benchmark

The accuracy benchmark recomputes all five predicates over the 1,000 SIFT
queries. It does not build or run any proof system and writes no result files.

```bash
./scripts/benchmark.sh
```

| Method | Accuracy | TP | FP | TN | FN |
|---|---:|---:|---:|---:|---:|
| LSH | 69.4% | 364 | 171 | 330 | 135 |
| V3DB | 66.5% | 499 | 335 | 166 | 0 |
| Quantized JL-KZH | 75.2% | 354 | 103 | 398 | 145 |
| Quantized JL-Flock | 75.2% | 354 | 103 | 398 | 145 |
| Exact-Flock | 100.0% | 499 | 0 | 501 | 0 |

Accuracy uses exact nearest-neighbor farness as ground truth. JL-KZH and
JL-Flock necessarily have identical accuracy because they prove the same
quantized-space predicate.
