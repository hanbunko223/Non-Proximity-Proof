# Exact private proximity with CPSNARK set membership

**Timing model:** The verifier chooses the query after database commitment. See [QUERY_TIMING.md](QUERY_TIMING.md) for preprocessing independent of the query and the full online work, including selected-member authentication-witness preparation. Earlier prover timings measure proof generation with that witness already available.

This implementation uses the cloned `../cpsnarks-set` paper implementation, copied unchanged into `vendor/cpsnarks-set`, with its RSA prime-set membership protocol (`CPMemRSAPrm`) and a new LegoGroth16 circuit. It proves that a committed database contains a vector whose squared Euclidean distance from the public query is at most the public squared radius.

## Run

```sh
python3 proximity_cpsnark/run.py
# Individual stages:
python3 proximity_cpsnark/run.py setup
python3 proximity_cpsnark/run.py test
python3 proximity_cpsnark/run.py bench
python3 proximity_cpsnark/run.py verify
# Verify against a separately supplied expected statement:
python3 proximity_cpsnark/run.py verify /absolute/path/to/expected_snapshot.json
```

The launcher builds a locked release binary and defaults to eight Rayon threads. Default execution performs the circuit test, full setup, negative tests, one warmup plus five measured proofs, and a separate verifier process. The data is read from `../data/sift_100k_1k` and never modified. No accuracy tuning is involved.

## Relation and binding

The benchmark uses all 100,000 existing SIFT128 vectors, local query 0 (original SIFT query 3), squared radius 49,460, and witness row 12,464. An exact integer scan finds squared distance 30,863. All row indices are zero based. Signed coordinates are encoded as the injective bytes `v + 128`; translating both vectors preserves distance.

During trusted preprocessing, each row is mapped to the first probable prime obtained from BLAKE2s of `"proximity-cpsnark-row-v1\0" || counter_le_u32 || encoded_row`. The 252-bit representative takes the low 252 digest bits, with bits 251 and 0 set. Primality uses GMP with 64 repetitions. Duplicate rows are deduplicated; a representative collision between different rows aborts setup. This dataset has 99,859 distinct rows. The RSA accumulator is `A = 2^(product of distinct primes)` in the library's RSA-2048 quotient group. The selected member witness is `W = 2^(product/e)`.

Each query proof consists of:

1. The paper's private prime-membership proof, using a fresh Pedersen commitment `Ce = g^e h^rho`, an RSA root proof, modular-equality proof, and LegoGroth16 range proof.
2. A new LegoGroth16 circuit that computes the same representative from private vector and counter, range checks the vector and query coordinates, and enforces `sum((v_i-q_i)^2) + slack = radius_squared` with nonnegative 23-bit slack.
3. A commitment equality linking that circuit to **the same `Ce`**. The circuit commitment includes the verifier's expected query and radius using independent commitment bases. Its value must equal `B0 + Ce + sum(Bq_i*q_i) + BR*radius_squared`.

The representative is below the BLS12-381 scalar modulus, and bounded distances/slack cannot wrap that field. Query and radius are bound both by the linking commitment and the membership Fiat–Shamir transcript. The transcript also binds the expected accumulator and snapshot parameters. The verifier takes its snapshot and setup keys from trusted local files; these are not authenticated by a prover-supplied claim. Database-to-prime preprocessing is trusted, as requested.

The certificate contains neither the vector, row index, representative, counter, nor RSA member witness in the clear. The two randomized proofs establish membership and distance for the same private representative. Setup material and the local `private_witness.json`, `representatives.bin`, and `product.bin` are benchmark inputs/caches, not certificate payloads. The certificate is `artifacts/proof.bin`.

## Parameters and scope

- Original paper code revision: `f8c7db66b7519b91dcda16caee6cb84949e8911b`.
- RSA-2048 group from that code; BLS12-381 for both LegoGroth16 components.
- Library parameter fields: security level 127, statistical ZK 124, soundness 125, representative width 252. The library truncates transcript challenges to whole bytes (120 bits here); these labels are **not a claim of uniform 128-bit security**, particularly with RSA-2048.
- New proximity circuit: 66,195 constraints. Circuit-specific trusted setup is generated locally for the experiment.
- Integer blinding and curve randomness use OS randomness. GMP randomness is backed by an OS-random callback.
- This is an experimental integration, not a security-audited deployment.

The isolated lockfile updates Rug/GMP for ARM macOS compatibility. A vendored `num-bigint 0.3.2` copy has four `div_ceil` call compatibility changes for Rust 1.90. Neither the original cloned library nor the original proof methods were modified.

## Measurements and validation

See [RESULTS.md](RESULTS.md) for measured performance and the comparison. `artifacts/metrics.json` contains the warmup and all five samples. `setup.json` separates representative generation, accumulator construction, selected-member witness construction, circuit setup, and exact search. `verify.json` records a separate verifier process and its peak RSS. Raw logs and complete process wall times are also retained.

Prover timing includes fresh randomness, commitment creation, membership proving, circuit witness generation and distance proving. It excludes initial checked key loading, setup, member-witness construction, search, serialization, file writes, verification, and negative tests. The **checked proving-key load is timed separately**, since this older library performs expensive per-point checks. Verification timing includes both proof protocols and linking checks, with already loaded/deserialized inputs. Fresh-process wall time additionally includes loading and decoding. Peak RSS is macOS `getrusage`, reported in binary units, and includes process startup/key loading and all repetitions.

Tests cover native/circuit representative agreement, inclusive distance equality, an off-by-one rejection, zero distance, malformed encoding, altered query/radius/accumulator, and swapping the distance proof between distinct randomized commitments. Every measured proof is verified, serialized, deserialized, and verified again. The final certificate is also checked in a separate process.
