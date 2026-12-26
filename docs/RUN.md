# Running the SIFT1M experiments

## Environment

The reference host was an Apple M1 Pro with 16 GiB RAM and eight CPU workers. The runner targets macOS and Linux, including WSL2. Native Windows is unsupported. The Unix file APIs and the local randomness source require a Unix environment. Linux and Windows timings should be reported separately from the Mac results.

Use Python 3.11 or 3.12, Git, curl, C++20, Clang with LLVM IR support, GMP, OpenSSL 3 and Rust via rustup. The original host used Rust stable 1.90.0 and nightly with rustc commit `9ec5d5f32`. Keep the Cargo lockfiles. For Ubuntu follow the [README](../README.md).

On macOS install Xcode Command Line Tools, Homebrew and [rustup](https://rustup.rs/), then run

```sh
brew install python@3.12 gmp openssl@3
git clone --depth 1 https://github.com/hanbunko223/Non-Proximity-Proof.git
cd Non-Proximity-Proof
rustup toolchain install stable nightly --profile minimal
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python bench.py doctor
```

On Linux, check `free -h` and `df -h .` inside the environment running the proofs. On a 32 GiB host, allow roughly 24 GiB for Linux if running V3DB. A WSL virtual machine can have a lower memory limit than its host. Run one prover at a time. Use the Python CLI with assertions enabled. Avoid running setup as root.

## Dataset and dependencies

`python bench.py data` fetches the [ANN-Benchmarks SIFT HDF5](https://ann-benchmarks.com/sift-128-euclidean.hdf5). To use an existing copy, place it at `data/sift-128-euclidean.hdf5` and run the same check. The expected SHA-256 is

```text
dd6f0a6ed6b7ebb8934680f861a33ed01ff33991eaee4fd60914d854a0ca5984
```

`prepare` also checks this digest. Rust dependencies and required upstream archives are fetched on first use. The [dependency helper](../tools/dependencies.py) checks the archives by SHA-256. The ten small `.pub` files are public input fixtures, each containing two 32-byte context values, a centered query, k and 100 ID/vector pairs.

The panel uses test rows 6194, 5624, 3762, 2129, 6438, 7729, 2628, 8319, 9636 and 4838 in that order. The panel is distinct from the full 10,000-query native recall workload. The CLI runs the proof panel. It does not claim a new full-workload recall measurement.

## Commands

- `doctor` lists tools and packages, checks the ten public fixtures and reports whether the database is present and matches.
- `prepare NAME` builds release binaries, prepares trusted local input and registers keys. Run it before the first proof. Setup can take minutes and is excluded from online measurements.
- `run NAME` proves query 6194. `--panel` selects all ten frozen requests. VISTA uses all ten in both cases. A fresh directory appears under `runs/`. A final success message requires successful verifier processes.
- `test NAME FILE` runs the WHIR regression suite after generating a fresh packet. Pass the 6194 packet generated with the same registration. After running Moment-WHIR, use `python bench.py test moment "$(ls -td runs/moment-* | head -1)/6194.bin"`. The `bruteforce`, `kd` and `tree` suites use the same interface.

## Exact systems

The [exact runner](../tools/exact.py) builds the deterministic two-means ordering and any required C++ witness helper, recreates the pinned row files and generates a fresh salted answer tree and blinded Ristretto commitments. The Bruteforce-WHIR and Moment-WHIR fixtures retain the historical public context. The trusted local key binds the fresh answer root and ordered data. For the tree variants, the second public digest is replaced by the SHA-256 of the newly enrolled tree key. All four verifier builds pin the appropriate local key before any proof is accepted.

Each WHIR run stores a packet, expected statement, prover record and verification record per query. The prover record includes the internal phases and client wall time. Verifier process time includes startup and key parsing. This can be considerably longer than verification inside an already prepared service. A fixed profile can reject a query whose certificate exceeds capacity. The default Moment-WHIR and Moment Tree profiles each allow up to 32,768 records.

[Bruteforce-WHIR](../experiments/bruteforce_whir) can be prepared first or after Moment-WHIR. Its Rust service scans every registered row once per query, selects the top 100 and proves every singleton. The field `route` includes the full scan and selection. For this profile `intervals` and `checked_points` are 1,000,000, `skipped_points` is zero, `padded_rows` is 1,048,576 and `whir_elements` is 8,388,608. The padded domain and witness size count different objects. The packet includes a 13,396-byte statement followed by a 624 KiB proof frame.

```sh
python bench.py prepare bruteforce
python bench.py run bruteforce --panel
python bench.py test bruteforce "$(ls -td runs/bruteforce-* | head -1)/6194.bin"
```

The Moment Tree index can occupy about 6.7 GiB. Search uses sampled estimates to propose ranges. The proof uses exact checks. KDTree-WHIR uses a single balanced tree. The historical forest manifest provides a context digest. All four exact systems have no runtime dependency on a rotated forest.

## IVF-PQ systems

[The shared trainer](../tools/ivf.py) uses FAISS CPU, seed 7, 64 iterations, 4,096 lists, 24 probes, capacity 512, 64 subquantizers, 256 codewords and the original 16-bit score mapping. No exact reranking is added. Both systems use one generated snapshot and the same expected results. Multithreaded reconstruction can vary by host. Compare the saved input hashes before comparing measurements.

V3DB writes `prove.log`, serialized proofs, public roots and verification records. A second process checks each compressed proof against the expected query and answers. The Plonky2 patch applies the memory-saving prover schedule used in the laptop comparison. VeriRAG uses a separate registration and verification directory. Its non-hiding proof commits to result IDs. A separate audit compares those commitments to the expected IDs outside the proof and verification timers.

## Graph and projection systems

Atlas uses FAISS M = 32, construction width 800, beam width 128 and fixed traversal budgets 11 and 130. It stores compressed cached commitments. zkRAG uses M = 32, construction width 200 and search width 128. The two graphs are independent. The runner checks the registered graph headers. If these checks fail, verify the FAISS version and use a fresh working directory. Parallel FAISS construction can change edges even with identical settings.

Both protocols use the trusted CPU setup for these online experiments. Atlas needs about 6.4 GiB of quotient tables and zkRAG about 12.3 GiB of basis data. The runner checks for 9 and 16 GiB free respectively before setup. Each verifier starts separately. The run directories contain response files, proof files and JSONL timings. Per-query zkRAG output includes the heap boundary terms and traversal counts.

VISTA runs the upstream seed-0, eight-tree integer profile. The trusted registration replaces offline construction phases P1 and P2. Each result uses eight P3 proofs and one P4 proof. The independent verifier uses the pinned public files, keys and certificates. The ranking is compared to the exported native oracle. The summary in `online.json` combines routing and the two online stages. This interface reveals padded ranked candidate IDs.

## Storage and reruns

The clone omits caches, measurements, historical binaries and the dataset. Treat `private_registration/`, `.local/`, `runs/`, `results/` and all generated `private/`, `evidence/` and `work/` directories as local state. A run directory may contain links to private data. Do not upload these folders or force-add ignored files. Keep an independent record of trusted public key fingerprints before sharing verification results.

If a large setup is interrupted, preserve the partial directory separately and use a fresh shallow checkout for a clean retry. Registration and proof files from different enrollments cannot be mixed.
