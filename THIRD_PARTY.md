# Source provenance and adaptations

This repository combines research code and local reproductions. The linked upstream authors did not produce or certify these benchmark results. Each upstream component retains its own license. Inclusion here grants no additional rights.

| Component | Source | How this repository uses it |
|---|---|---|
| SIFT1M | [ANN-Benchmarks SIFT-128 Euclidean](https://ann-benchmarks.com/sift-128-euclidean.hdf5) | The runner downloads the database separately. The panel includes ten public statements. |
| Plonky3 | [Snapshot 458ef54](https://github.com/Plonky3/Plonky3/tree/458ef546a251ab4d9d73c453d24a414334786ca0) | Local Rust workspace with the WHIR adaptations in [third_party/plonky3](third_party/plonky3). [MIT](third_party/plonky3/LICENSE-MIT) and [Apache 2.0](third_party/plonky3/LICENSE-APACHE). |
| V3DB | [Relaxed-System-Lab/V3DB at a82ac73](https://github.com/Relaxed-System-Lab/V3DB/tree/a82ac732828591bd49b83d8f31c56fa4bd1cd9b2) | Downloaded on demand. The benchmark builds the original Rust modules with a [standalone top-100 driver](experiments/v3db/driver/src/main.rs). The CPU trainer reuses the upstream rebalancing routine with an equivalent distance identity. |
| Plonky2 | [Version 1.1.0](https://crates.io/crates/plonky2/1.1.0) | [Local memory patch](experiments/v3db/cosets.patch) for the V3DB driver only. VISTA uses its own dependency lock. |
| VeriRAG | [Protocol description](https://opencryptology.org/2026/637.pdf) | Local C++ implementation of the retrieval stages with a committed result. |
| zkGPT | [Revision 8fcde84](https://github.com/security-Anonymous/zkGPT/tree/8fcde848e96da815ce3324fa5e25f605d290402c) | Adapted arithmetic, GKR and commitment routines in [VeriRAG](experiments/verirag). [MIT notice](experiments/verirag/LICENSE.zkGPT). |
| mcl | [Revision 0ede57b](https://github.com/herumi/mcl/tree/0ede57b846f02298bd80995533fb789f9067d86e) | BN254 arithmetic for VeriRAG. The runner builds the pinned source with LLVM. [Copyright](experiments/verirag/mcl.COPYRIGHT). |
| zkRAG | [Protocol description](https://opencryptology.org/2026/709.pdf) | Local Rust retrieval reconstruction with trusted CPU setup. |
| Atlas | [Protocol description](https://arxiv.org/abs/2609.11841v2) | Local top-100 Rust reconstruction using halo2-axiom 0.5.3 and compressed quotient tables. |
| VISTA | [zkRPF at 7a67452](https://github.com/TabibitoQZP/zkRPF/tree/7a67452ae8fbbed6920e5375714edcc086489d88) | Downloaded on demand. The [adapter](experiments/replication/vista_online.py) generates a query-only harness for its integer SIFT implementation. |

Archive URLs and SHA-256 pins are in [tools/dependencies.py](tools/dependencies.py). The local WHIR enrollment generates fresh randomness and a new pinned key. The v3 security notes describe the earlier transcript and its assumptions. Use [the lookup argument](moment_whir/lookup/ARGUMENT.md) for the active profile. Neither the local setup nor these notes constitute a production security review.
