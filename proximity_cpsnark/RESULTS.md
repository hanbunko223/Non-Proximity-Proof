# Measured exact-proximity performance

Apple M1 Pro, 8 physical cores / 8 Rayon threads, 16 GiB RAM, macOS 15.6.1, rustc 1.90.0 (1159e78c4 2025-09-14). Release builds with thin LTO. Methods ran sequentially. One warmup and five measured proofs per method; all accepted. The table shows medians, except RAM is the whole process peak. Units are binary (KiB = 1,024 bytes; GiB = 1,073,741,824 bytes).

The existing database has 100,000 SIFT128 vectors. Local query 0 / original query 3 has witness row 12,464 at exact squared distance 30,863, within squared radius 49,460. Both implementations prove this exact relation. There is no accuracy experiment.

| Method | Repeated prover | Proof bytes | Proof KiB | Repeated verifier | Prover peak RSS | Separate verifier peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| CPSNARK (private) | 0.607413 s | 4847–4848 | 4.734 | 26.707 ms | 0.2817 GiB | 3.578 MiB |
| Flock (not ZK) | 0.365573 s | 294575 | 287.671 | 45.675 ms | 1.4551 GiB | 1.3515 GiB |

Prover ranges: CPSNARK 0.603002–0.621252 s; Flock 0.363980–0.372698 s. Verifier ranges: CPSNARK 26.525–26.803 ms; Flock 45.609–47.725 ms.

## Startup and first-use cost

Repeated timings assume keys/circuit data are already in memory and backend caches are initialized. In particular, the Flock verifier samples in the repeated benchmark share an initialized circuit with the prover. They are not fresh-process verifier timings.

| Measured operation | CPSNARK | Flock |
|---|---:|---:|
| Initial checked proving-key load / circuit construction | 79.363566 s | 1.100356 s |
| First proof after that initialization | 0.595298 s | 1.472253 s |
| Verification call in a fresh process | 0.026240 s | 1.084053 s |
| Full fresh verifier process, including loading/construction and decoding | 0.455603 s | 2.622041 s |

CPSNARK's legacy checked compressed-key deserialization is expensive; its 79.364-second load is excluded from the online proof median, not hidden or amortized into it. No unchecked key-deserialization shortcut was used. Flock builds the transposed matrices during circuit construction, then lazily computes its circuit statement digest inside the first proof or fresh verification. These are circuit-dependent caches, not a cached proof. Fresh Flock verification also constructs circuit matrices in 1.094821 seconds, outside its verification-call timer.

## Database setup and member-witness preparation

| Operation | CPSNARK | Flock |
|---|---:|---:|
| Generate database representatives / build Merkle tree | 11.143485 s | 0.249038 s |
| Multiply prime representatives | 0.140437 s | — |
| Compute RSA accumulator commitment | 18.681033 s | included in tree construction |
| Create circuit-specific CRS | 1.248363 s | no trusted CRS |
| Prepare selected member witness / extract cached Merkle path | 18.652965 s | 2.250 µs |
| Exact witness search | 0.004796 s | 0.004653 s |
| Setup process peak RSS | 0.3469 GiB | 0.1807 GiB |

CPSNARK database preprocessing plus circuit CRS takes 31.213318 seconds before constructing the selected member witness. Generating that witness is a separate 18.652965-second cost. Only the selected RSA witness is prepared; this is not an all-members witness-generation benchmark. A different uncached member requires another witness. The full CPSNARK setup process, including input parsing, cache writes and validation, took 50.524828 seconds. Flock's path extraction assumes the full tree is already cached.

## What is included

Online proving includes fresh cryptographic proof generation and circuit witness generation. It excludes database setup, exact nearest-member search, membership-witness preprocessing, initial key/circuit loading, serialization, disk I/O, and verification. Verifier call times exclude file decoding and initial parameter/circuit loading. Proof sizes are actual serialized certificate sizes, including the per-query commitment, excluding reusable public database commitments/keys and the public query. RSS includes the whole process and all measured/warmup operations; verifier RSS comes from a separate process. No memory-use subtraction was applied.

The Flock circuit has 1,264,904 useful rows padded to 2,097,152, one logical instance padded to eight lanes, and a depth-17 SHA-256 Merkle path. CPSNARK's new BLAKE2s/distance circuit has 66,195 constraints, in addition to the library membership subproofs. Flock uses the existing Fast / 100-bit target profile; CPSNARK uses RSA-2048 and BLS12-381 with the paper library's prime-membership parameters. These are not matched security profiles. Flock provides no zero-knowledge guarantee in this benchmark; CPSNARK is the private construction.

## Validation and artifacts

- Full exact-distance scan and all 100,000 SHA-256 leaves/root independently recomputed in Python; agree with native results.
- CPSNARK native/circuit/Python representative agreement and correct commitment linking.
- Inclusive threshold, off-by-one failure, zero distance; Flock additionally tests signed extremes and rejects padded indices.
- Actual proofs reject wrong queries, bounds, database commitments, and mismatched proof components.
- All measured proofs verified; final serialized certificates also verified by separate processes.
- SHA-256 comparison confirms all 185 original source/data files in the pre-change manifest remain unchanged.

Each directory contains `README.md`, `src/main.rs`, locked build configuration, `run.py`, and `artifacts/` with `setup.json`, `metrics.json`, `verify.json`, `proof.bin`, snapshots, raw logs, and process wall times. `artifacts/comparison.json` records these statistics and source hashes. `python3 proximity_cpsnark/summarize.py` rechecks the data/original-file invariants and regenerates this report from saved measurements. Local private witness/setup caches are not part of the certificate.
