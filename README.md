# Non-Proximity Proof

Nine CPU benchmarks for proving top-100 retrieval on **SIFT1M**. The four WHIR systems certify exact results under trusted registration. The other five certify specific approximate search procedures. A valid proof of an approximate search can still omit a closer point.

Start with **Moment-WHIR** to check a new machine. The runner downloads the dataset, creates fresh registration material locally, generates a proof and checks it in a separate process. No files from the original laptop are required.

## Moment-WHIR on Windows and GIST1M

Use the separate [Moment-WHIR ordering benchmark](experiments/moment_order_whir/README.md) for native Windows, Linux or macOS. It supports both SIFT1M and 8-bit GIST1M, original and refined two-means orderings, explicit worker counts and independent verification. To run the refined GIST configuration with 16 workers after [setup](experiments/moment_order_whir/README.md#native-windows), use `python experiments/moment_order_whir/run.py gist --order center --workers 16`. The original nine-method CLI below is unchanged.

## Quick start

For the full nine-method suite on Windows use Ubuntu 24.04 under **WSL2**. Clone inside the Linux home directory so builds, permissions and symbolic links use the Linux filesystem. Run these commands in Bash. On macOS see the [alternative prerequisites](docs/RUN.md).

```bash
sudo apt update
sudo apt install -y git curl ca-certificates build-essential clang libssl-dev libgmp-dev python3-dev python3-venv
cd ~
git clone --depth 1 https://github.com/hanbunko223/Non-Proximity-Proof.git
cd Non-Proximity-Proof
```

Install [rustup](https://rustup.rs/) if needed. Then run the following from the repository root with Python 3.11 or 3.12.

```bash
rustup toolchain install stable nightly --profile minimal
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python bench.py doctor
python bench.py data
python bench.py prepare moment
python bench.py run moment
```

The first request uses query **6194**. A successful run prints the output directory and verifies the entire expected public statement. To run all ten frozen queries, use `python bench.py run moment --panel`.

## The nine methods

Use the first column with `prepare` and then `run`. VISTA always runs all ten queries. Atlas uses a separate FAISS version.

| CLI name | Method and code | Search and proof |
|---|---|---|
| `bruteforce` | [Bruteforce-WHIR](experiments/bruteforce_whir) | All 1,000,000 singleton intervals, exact signed gap checks and zero pruning |
| `moment` | [Moment-WHIR](moment_whir/lookup/src) | Recursive two-means order, greedy moment intervals, specialized sumchecks, Artemis-style binding and hiding WHIR |
| `kd` | [KDTree-WHIR](experiments/kdtree_whir/src) | One balanced k-d tree, bucket size four, exact enclosing boxes and point checks |
| `tree` | [Moment Tree–WHIR](experiments/moment_tree_whir/src) | Guarded indexed moment search, exact integer checks and authenticated boxes |
| `v3db` | [V3DB](experiments/v3db) | Pinned upstream IVF-PQ, Plonky2 and the local memory-saving prover schedule |
| `verirag` | [VeriRAG](experiments/verirag) | Local non-hiding C++/mcl reconstruction, adapted zkGPT and committed result IDs |
| `zkrag` | [zkRAG](experiments/zkrag_fidelity/src) | Local masked HNSW retrieval reconstruction with cached lookup bases |
| `atlas` | [Atlas](experiments/atlas_fidelity/src) | Revised masked Halo2 reconstruction, fixed-budget HNSW and cached quotients |
| `vista` | [VISTA](experiments/replication/vista_online.py) | Pinned upstream integer random-projection trees and Plonky2 P3/P4 query proofs |

## Other methods

Prepare and run one method at a time. Allow about **45 GiB of free space** if keeping all indexes, dependency caches and builds. V3DB can put heavy pressure on a 16 GiB machine. Check memory available to Linux inside WSL2 before running it. These CPU profiles use eight workers and require no CUDA.

```bash
python bench.py prepare bruteforce
python bench.py run bruteforce --panel

python bench.py prepare kd
python bench.py run kd --panel

python bench.py prepare tree
python bench.py run tree --panel

python bench.py prepare v3db
python bench.py run v3db --panel

python bench.py prepare verirag
python bench.py run verirag --panel

python bench.py prepare zkrag
python bench.py run zkrag --panel

python bench.py prepare vista
python bench.py run vista --panel
```

### Atlas

Use a second environment for FAISS 1.13.2. The other HNSW and IVF-PQ experiments used 1.12.0.

```bash
python3 -m venv .venv-atlas
.venv-atlas/bin/python -m pip install -r requirements-atlas.txt
.venv-atlas/bin/python bench.py prepare atlas
.venv-atlas/bin/python bench.py run atlas --panel
```

## What the results mean

The [frozen workload](data/top100/protocol.json) uses 1,000,000 vectors, 128 coordinates, squared Euclidean distance and ten proof queries. For the exact methods let $T$ be the largest squared distance among the 100 distinct returned rows. The proof establishes that every omitted row has squared distance at least $T$. Different choices among tied rows are valid. The regression driver checks the specific frozen answers, including their IDs.

Bruteforce-WHIR checks one signed distance gap per registered row. It proves that the number of strictly closer rows in the entire database equals the number of strictly closer authenticated answers. It shares the registration with Moment-WHIR, so both methods can use the same keys. See the [singleton proof and test commands](experiments/bruteforce_whir/README.md).

For a consecutive interval with $m$ gaps $g_i=\lVert x_i-q\rVert^2-T$, Moment-WHIR uses $U=\sum_i g_i$ and $V=\sum_i g_i^2$. When $U\ge0$ and $U^2\ge(m-1)V$, Cauchy–Schwarz rules out a negative gap. The proof handles strictly closer returned rows separately. See the [lookup argument](moment_whir/lookup/ARGUMENT.md) and [integer lemma](moment_whir/security/Moment.lean).

**Research scope.** These are online experiments with trusted preprocessing. They have different public outputs, privacy assumptions and setup procedures. They have no independent security audit. The runner keeps generated keys, tables, private witnesses, datasets and proofs out of Git. Each new registration has its own key.

[Run details and troubleshooting](docs/RUN.md) · [Upstream sources and adaptations](THIRD_PARTY.md) · [Benchmark CLI](bench.py)
