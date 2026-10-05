# Exact proximity with one Flock circuit

**Timing model:** The verifier chooses the query after database commitment. See [QUERY_TIMING.md](QUERY_TIMING.md) for preprocessing independent of the query and the full online work, including selected-member authentication-witness preparation. Earlier prover timings measure proof generation with that witness already available.

This directory implements one combined Merkle-membership and exact-distance circuit using the existing `../flock` library. It proves existence of one member vector within the public squared radius of the public query. The measured Flock backend is **not zero knowledge**; this is the explicitly accepted performance baseline, not a private deployment.

## Run

```sh
python3 proximity_flock/run.py
# Individual stages:
python3 proximity_flock/run.py setup
python3 proximity_flock/run.py test
python3 proximity_flock/run.py bench
python3 proximity_flock/run.py verify
# Verify against a separately supplied expected statement:
python3 proximity_flock/run.py verify /absolute/path/to/expected_snapshot.json
```

The launcher uses a locked release build and defaults to eight Rayon threads. It reads the existing `../data/sift_100k_1k` data without changing it. Default execution performs setup, tests, one warmup plus five measured proofs, then verification in a separate process.

## Relation

The benchmark uses the same 100,000 SIFT128 rows, local query 0 (original SIFT query 3), squared radius 49,460, and witness row 12,464 as the CPSNARK method. Exact squared distance is 30,863. Coordinates are signed eight-bit integers; all indices are zero based.

Trusted database preprocessing builds a SHA-256 Merkle tree with 131,072 leaves, depth 17:

- Real leaf: `SHA256(0x00 || bytes(v + 128))`.
- Padding leaf: `SHA256(0x02 || index_le_u32)`.
- Internal node: `SHA256(0x01 || left_digest || right_digest)`.

The single Boolean R1CS circuit computes the full standard SHA-256 padding and chaining, verifies the member path, enforces `index < 100000` (excluding padded leaves), and computes exact squared Euclidean distance. The same vector bits feed both hashing and distance. The same private index bits choose path directions and feed the index bound. The public distance predicate is inclusive, encoded as `distance < radius_squared + 1`.

The root, query, bound, and required success bits occupy a public witness region. A mixed PCS opening checks that region against the verifier's independently loaded expected statement; the Fiat–Shamir transcript also binds the full public region. A supplied proof cannot choose a different root or query. The verifier enforces the protocol version, dimension, row count, and range. Trusted database preprocessing is not re-proven.

Flock's packing requires eight instances, so the one logical circuit is repeated to fill eight lanes. It uses 1,264,904 useful circuit rows, padded to 2,097,152 per lane. This overhead is included in the reported measurements. The backend uses the existing Fast profile with a 100-bit target and Ligerito openings. It is not a security-matched comparison with the CPSNARK construction.

## Measurements and validation

See [RESULTS.md](RESULTS.md). `artifacts/metrics.json` retains all samples, circuit dimensions, profile, witness-generation/core/opening timings, proof size, and peak RAM. `setup.json` records tree construction, exact witness search and cached-path extraction. `verify.json` is from a separate verifier process. Raw logs and process wall times are retained.

Online proving includes witness generation, the Flock core, PCS commitment/opening work, and per-proof allocation/deallocation. It excludes building the reusable circuit matrices, database-tree construction, search/path lookup, verification, serialization, and disk I/O. Verification time uses loaded circuit parameters and a deserialized proof. Fresh-process wall time also includes rebuilding circuit matrices and reading/decoding files. RAM is the full process peak RSS in binary units, including the circuit and repetitions; an additional Rust allocation high-water mark is recorded separately.

Validation covers the complete native/circuit SHA-256 path, altered member and sibling, padded-index rejection, inclusive threshold and off-by-one rejection, signed-coordinate extremes, and zero distance. Actual proof checks reject changes to the root, query, radius and PCS commitment, and reject malformed serialization. Every measured proof is verified; the final serialized certificate is verified in a fresh process.

Only `artifacts/proof.bin` is the certificate. The saved tree and private witness are local benchmark caches. Even though the vector and path are represented as circuit witnesses rather than public inputs, this Flock backend does not provide a zero-knowledge guarantee.

## Explicit preprocessing split

[PREPROCESSING.md](PREPROCESSING.md) measures reusable circuit hashing separately from query proving. Run `python3 proximity_flock/run.py bench-preprocessed` for five query proofs after explicit circuit preprocessing, without discarding a proof warmup.
