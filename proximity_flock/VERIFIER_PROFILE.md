# Why proximity-Flock verification exceeds Exact-Flock verification

The current wrappers use the same Flock core, but very different base circuits. Exact-Flock repeats a distance-only circuit over the database. Proximity-Flock uses one larger circuit that authenticates a selected vector against a SHA-256 Merkle root and checks its distance.

| Property | Exact-Flock | Proximity-Flock |
|---|---:|---:|
| Useful base-circuit rows | 35,030 | 1,264,904 |
| Padded base-circuit width K | 65,536 | 2,097,152 |
| Logical instances | 100,000 | 1 |
| Padded instances | 131,072 | 8 |
| Circuit authentication hash work | none | leaf + depth-17 Merkle path |

The base width is 32 times larger, even though the total packed witness is smaller. In `flock-core/src/lincheck.rs`, verifier lines 1446–1486 build a length-K challenge table, traverse the sparse A/B matrices through `fold_alpha_batched`, and repeatedly fold a length-K field vector. The cost is approximately linear in the base-circuit nonzero entries and K. The repeated-instance dimension is batched; the verifier does not separately run this matrix traversal 100,000 times for Exact-Flock.

The fixed circuit matrices, their column-oriented form and their statement digest are preprocessing. Their evaluations at fresh Fiat–Shamir challenges depend on the current proof, so the existing implementation recomputes them during verification. The core verifier executes in a dedicated one-thread pool. The wrappers directly call the mixed PCS verifier afterward.

## Diagnostic measurements

A new five-proof run with `VERIFY_TRACE=1` and `LIG_VERIFY_TRACE=1` produced these medians:

| Component | Milliseconds |
|---|---:|
| Build challenge-weight table | 5.930 |
| Traverse/combine sparse circuit matrices | 50.050 |
| Sumcheck replay and field-vector folding | 2.790 |
| Complete lincheck (contains the three rows above) | 60.180 |
| Zerocheck | 0.323 |
| Ligerito verification subroutine | 1.200 |
| Complete verifier | 62.242 |

These are medians of separate timers, not additive samples. The complete PCS wrapper has additional work outside the Ligerito timer. All five proofs verified. The diagnostic run was slower than the earlier 45.675-ms baseline; it should not be read as the exact breakdown of that historical timing. It confirms that lincheck, especially the sparse-matrix traversal, is the bottleneck. The fixed circuit digest was already cached: transcript binding took less than a microsecond in this run.

The committed `report/main.tex` lists 4.6 ms for Exact-Flock and 2.8 ms for JL-Flock, rather than 2 ms for Exact-Flock. Other historical runs may differ; no full Exact-Flock rerun was performed for this diagnostic.

The current Exact-Flock implementation commits to its query-time repeated witness trace and contains no Merkle authentication against a separately committed pre-query database root. This is another distinction between the relations being measured; proximity-Flock includes that authentication in its circuit.

Original source and baseline measurement artifacts were preserved. Trace files: `artifacts/verifier_warm_breakdown.log`, `verifier_warm_metrics.json`, and `verifier_profile_summary.json`. A separate cold-verifier trace is saved as `verifier_breakdown.log`; its roughly one-second first-use circuit digest is a separate initialization cost.
