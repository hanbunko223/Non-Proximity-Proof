# Flock: explicit preprocessing and per-query proving

The previous “first proof after initialization” included a lazy circuit digest. Circuit construction already prepared the transposed sparse matrices, but `BlockR1cs::statement_digest()` hashed the circuit parameters and all three R1CS matrices on its first use inside proving. This digest depends only on the fixed circuit, not the query, member vector, Merkle path, or database root. Its cached value is reusable across queries using that circuit.

The `bench-preprocessed` command now computes and times this digest before any query proof. It makes no change to the proof relation or cryptographic protocol. The original measurements and certificate remain preserved separately.

## Measured split

Same Apple M1 Pro, eight threads, 100,000 SIFT128 database rows. Five newly generated and verified proofs for the same benchmark query; **no proof warmup is discarded**.

| Phase | Time | Reuse |
|---|---:|---|
| Build the database Merkle tree | 0.249038 s | Once per database; saved tree can be reused |
| Build circuit, transposed matrices, and initialize buffers | 1.092906 s | Once per circuit/prover process |
| Compute and cache circuit digest | 1.009370 s | Once per circuit/prover process |
| **Total preprocessing** | **2.351313 s** | Before query proofs |
| **Per-query prover time, median** | **0.353663 s** | Every query, given member/path |

The database-tree measurement is reused from the previous setup run; the circuit and five query proofs were newly measured. File parsing, disk I/O, and compilation are outside these timers.

First query after complete preprocessing: **0.371293 s**. Five proof times: 0.371293, 0.353826, 0.353663, 0.351505, 0.351466 seconds. The previous warm median was 0.365573 seconds; the new median is consistent with modest run-to-run variation.

The query timer includes complete circuit witness generation, witness commitment, Flock proving, and polynomial openings. It excludes searching for the nearby member and retrieving its Merkle path. Previously measured exact search was 4.652792 ms and cached path extraction was 2.250 microseconds. Adding those separately measured operations gives approximately 0.358318 seconds per query; that sum is not a new end-to-end measurement.

Keeping the process and circuit alive avoids repeating circuit preprocessing. Changing only the query or selected member does not invalidate the circuit digest. Circuit shape changes require preprocessing again; database updates require updating the tree.

## Reproduce

```sh
python3 proximity_flock/run.py bench-preprocessed
```

Results: `artifacts/preprocessed_metrics.json`, `preprocessed_summary.json`, `preprocessed_bench.log`, and `preprocessed_proof.bin`. This command runs the existing proof rejection checks as well as verifying every generated proof. The baseline Flock backend remains non-zero-knowledge.
