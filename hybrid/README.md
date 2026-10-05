# Mean hybrid prover-time benchmark

Run either hybrid, or both sequentially:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 /opt/anaconda3/bin/python3 llsh/hybrid.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 /opt/anaconda3/bin/python3 lfp/hybrid.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 /opt/anaconda3/bin/python3 hybrid/benchmark.py
```

The workload is the 499 queries whose previously verified exact nearest squared
distance to the existing 100,000-vector SIFT128 database exceeds 49,460. Queries
are submitted sequentially in ascending index order. Neither hybrid's runtime
receives truth labels or benchmark query indices. Its existing frozen classifier
alone chooses the proof backend. An accepted query gets a lattice certificate;
a rejected query generates no lattice openings and proceeds to Exact-Flock.

`runtime.py` manages persistent prover and verifier services. The lattice service
is reused unchanged. `exact_flock/` contains an isolated copy of the original
Exact-Flock circuit, witness generation, proof algorithm, and verification code.
The service supplies arbitrary public queries, a fixed public radius, cached
circuit/PCS configuration, and a read-only database. Both native backends use
eight workers. Each hybrid has its own service lifetime, including when the same
query needs Exact-Flock in both hybrids. Every request computes a new proof;
there is no cache of query results or certificates.

Database and snapshot loading, circuit construction, worker initialization, and
query-independent configuration finish before requests begin. The isolated
service prewarms and retains one large and one small scratch buffer instead of
the upstream all-phase scratch pool, which reserves 21 GiB at this circuit size.
The verifier does not reserve prover scratch. Additional transient buffers are
released before the response. This bounds persistent memory growth without
changing the circuit or proof algorithm; query-dependent allocation and cleanup
remain inside the measured elapsed time.

For each query the timer starts on entry to `HybridProver.prove` and ends when
its completed response is available. It includes classification, routing,
native exact-distance scanning on fallback, witness generation, commitments and
openings, serialization, proof and envelope file writes, local IPC, and scratch
cleanup. It excludes preprocessing, compilation, initialization, and certificate
verification. Verification occurs immediately after each response, outside its
prover timer. The reported mean is the direct sum of all 499 elapsed times
divided by 499, not an estimate from branch averages.

Results and checkpoints live in `artifacts/hybrid_farness/{llsh,lfp}/`:

- `queries.jsonl`: raw per-query measurements appended only after verification.
- `proofs/<query_index>/`: native proof and hybrid envelope for every request.
- `fingerprint.json`: frozen workload, source, binary, profile, and input hashes.
- `initialization_*.json`: readiness records for persistent services.
- `progress.json`: latest verified checkpoint.
- `summary.json`: measured mean and route-count validation.

The benchmark requires 434 lattice and 65 exact proofs for LLSH, and 315 lattice
and 184 exact proofs for LFP. All 501 actually near queries are excluded. A
restart can resume a verified ordered prefix only with an identical fingerprint.
Diagnostic runs under `memory_pressure_pilot/`, `memory_validation/`, and
`memory_validation_bounded/` are excluded from final benchmark summaries.

Completed results (mean elapsed prover time over all 499 far queries):

| Hybrid | Mean prover time |
| --- | ---: |
| LLSH + Exact-Flock | 1.9697989769265842 s |
| LFP + Exact-Flock | 4.8781865126687105 s |

All 998 certificates verified, with the exact routing counts required above.
`full_validation/results.json` records additional full-size query-binding and
malformed-proof rejection checks for both backends in both hybrids, plus an
independent audit of workload ordering, routing, source fingerprints, and means.

A filesystem-full interruption was resumed from the last verified checkpoint.
To recover space, four reproducible projection caches in
`artifacts/thresh_accuracy_128_multi/` and `artifacts/thresh_accuracy_64/` were
losslessly archived as `.npy.gz`. `space_recovery.json` records their original
SHA-256 hashes, verified archive contents, and `gzip -dk` restoration commands.
Accuracy results, projection manifests, frozen profiles, datasets, and source
files were preserved. The failed request was retried with a newly generated
proof; incomplete requests are not counted as completed benchmark observations.

`test_hybrid.py` checks real small Exact-Flock proof round trips, query/radius
binding, malformed and truncated proof rejection, non-far rejection, and hybrid
dispatch/envelope checks. The copied Rust tests cover arithmetic and comparator
boundaries. Final preservation checks verify original source hashes, frozen
profiles and projections, and dataset hashes.

This benchmark intentionally preserves the existing Exact-Flock prototype's
database-binding semantics. An Exact-Flock certificate proves the circuit
statement against its query-dependent witness commitment; adding a binding to a
previously published database commitment is outside this experiment.
