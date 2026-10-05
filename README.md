# Proximity and Non-Proximity Proofs

Research implementations for **Table 12** of
[the extended report](report/main_extended.pdf), with
[LaTeX source](report/main_extended.tex).

Given a database `V`, public query `q`, and squared radius `r²`, a proximity
proof establishes that **some** database vector is within the radius.
Non-proximity means **every** database vector is outside the radius.
The approximate methods prove their committed transformed-database predicate;
this does not make approximate classification errors cryptographically impossible.

The frozen benchmark uses **100,000 SIFT128 database vectors**, **1,000 queries**,
seed **7**, and **r² = 49,460**. Coordinates are centered into `[-128, 127]`.
Exactly 499 benchmark queries are far (`distance² > r²`), and 501 are near.

## Methods in Table 12

| Table 12 row | Implementation | Brief description |
|---|---|---|
| CP-SNARK | [`proximity_cpsnark/`](proximity_cpsnark/) | Private RSA-accumulator membership plus an exact-distance LegoGroth16 circuit, linked through the same commitment. |
| Ours (Flock + Merkle) | [`proximity_flock/`](proximity_flock/) | One Flock circuit checks SHA-256 Merkle membership and exact distance for the same witness vector. |
| V3DB (trained) | [`v3db/table12.py`](v3db/table12.py) | Trained residual IVF-PQ with a Plonky2 proof of the approximate farness predicate; `M=8`, `K=256`, `n_list=2048`, `n_probe=16`, top-1, list capacity 64. |
| Ours 1 | [`lfp/`](lfp/), [`llsh/`](llsh/) | 128-table lattice LSH with weighted empty-table threshold 402; KZH openings prove non-membership without a distance circuit. |
| Ours 2 | [`hybrid/`](hybrid/) | Ours 1, with Exact-Flock fallback whenever the lattice classifier cannot prove far. |
| Ours 3 | [`lfp32/profile.json`](lfp32/profile.json) | 32 tables, one width (`alpha=4.6`), equal weights, threshold `E=27`, with Exact-Flock fallback. |
| Ours 4 | [`lfp32/profile_e29.json`](lfp32/profile_e29.json) | Same 32-table hybrid, `E=29`: empirical FPR **3.19%**, meeting the ≤5% target. |
| Ours 5 | [`lfp32/profile_e30.json`](lfp32/profile_e30.json) | Same hybrid, `E=30`: empirical FPR **1.40%**, meeting the ≤3% target. |
| Ours 6 | [`lfp32/profile_e31.json`](lfp32/profile_e31.json) | Same hybrid, `E=31`: empirical FPR **0.60%**, meeting the ≤1% target. |

Ours 1 uses the **LFP** profile, historically called `LSH_2`; it is not the
separate 82.1%-accuracy **LLSH** profile. Both original profiles are retained.
For the equal-weight 32-table methods, `E` is the required number of empty
tables, hence the number of openings in an accepted lattice certificate.
For the weighted 128-table profile, threshold 402 is a **score**, not 402 openings.

A false positive is an actually near query classified as far. Exact-Flock
fallback addresses false negatives; it cannot remove false positives already
accepted by LSH. All FPRs above are measured on the 501 near **tuning queries**,
not held-out or worst-case guarantees.

## Requirements

The measured platform was Apple M1 Pro, macOS, with eight workers. These are
research prototypes; the full proof workloads can require substantial RAM and
disk space. In particular, the historical trained V3DB run reached about
35 GiB memory footprint including compressed/swapped memory.

Install:

- Python **3.11 or 3.12**, with the packages in `requirements.txt`.
- Rust/Cargo (the Flock sources use Rust 2024; Rust **1.90** was used for the
  proximity integration), plus **nightly** for V3DB/Plonky2.
- Go **1.24.1 or newer** for the KZH backend.
- A C/C++ toolchain and `make`; CMake for the optional legacy methods.
- Optional: `faiss-cpu==1.12.0` to retrain V3DB, and `latexmk`/TeX Live to build
  the report. The frozen trained index requires no Faiss installation.

Run all commands below from the repository root:

```bash
git clone https://github.com/hanbunko223/Non-Proximity-Proof.git
cd Non-Proximity-Proof
python3.12 -m venv .venv  # Python 3.11 is also supported.
source .venv/bin/activate
python -m pip install -r requirements.txt
rustup toolchain install nightly

export RAYON_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=4
export OMP_NUM_THREADS=4

# Populate Cargo's cache once; the historical hybrid build uses --offline.
cargo fetch --locked --manifest-path hybrid/exact_flock/Cargo.toml
```

The first execution builds the required native backend and creates local
setup material. Build time and database preprocessing are separate from query
proving. The local experimental SRS/setup generation is not a deployment
ceremony.

## Prepare the SIFT data

Large vectors and the original HDF5 are deliberately excluded from Git.
Small frozen sampling indices, verified exact-distance labels, and file hashes
are included in [`data/sift_100k_1k/`](data/sift_100k_1k/).

```bash
# Download the public ANN-Benchmarks SIFT128 HDF5 (about 501 MiB),
# restore exactly the frozen subset, and validate its hashes.
python scripts/prepare_data.py --download

# Or use a file you already downloaded:
python scripts/prepare_data.py --source /path/to/sift-128-euclidean.hdf5

# Check every prepared input without regenerating it:
python scripts/prepare_data.py --check
```

The script reads the saved original row indices, rounds the SIFT coordinates,
subtracts 128, and reconstructs both NumPy and text input files. It refuses to
overwrite different existing inputs. It uses the previously verified labels;
it does not run another nearest-neighbor benchmark. The fixed dataset and
projection digests are checked again by the lattice launchers.

## Run the proximity methods

Both proximity examples use benchmark query **0**, whose nearest database
vector is within the radius. They use the same database and radius as the
non-proximity experiments.

### CP-SNARK

```bash
python proximity_cpsnark/run.py setup
python proximity_cpsnark/run.py prove
python proximity_cpsnark/run.py verify
# Optional repeated measurement and validation:
python proximity_cpsnark/run.py bench
python proximity_cpsnark/run.py test
```

The selected member's RSA witness is prepared by the benchmark's setup command.
When the member is unknown before the query, that work belongs to online query
cost: Table 12 includes **18.653 + 0.607 = 19.260 s**. The `prove` command alone
uses the prepared member witness and therefore does not measure all online work.
Certificates and private local setup files are written under
`proximity_cpsnark/artifacts/`, which is ignored by Git.
See [the method README](proximity_cpsnark/README.md) and
[the timing definition](proximity_cpsnark/QUERY_TIMING.md).

### Flock + Merkle

```bash
python proximity_flock/run.py setup
python proximity_flock/run.py prove
python proximity_flock/run.py verify
# Explicitly prepare reusable circuit data, then measure query proofs:
python proximity_flock/run.py bench-preprocessed
```

The circuit binds membership and distance to the same vector. This Flock
backend **does not provide a zero-knowledge guarantee**. Its 0.366 s report
figure has the specific timing scope documented in
[QUERY_TIMING.md](proximity_flock/QUERY_TIMING.md), rather than fresh-process
wall time. Outputs are under `proximity_flock/artifacts/`.

## Run trained V3DB

The tracked [`v3db/trained_index.npz`](v3db/trained_index.npz) contains the exact
trained, capacity-64 index used for the updated Table 12 result. It is a small
reproducibility input, not a compiled binary or proof.

```bash
# Inspect one query without building Rust or generating a proof:
python v3db/table12.py inspect --query-index 574

# Reproduce the classifier accuracy over all 1,000 queries:
python v3db/table12.py accuracy

# Build the extension, commit every list, generate and verify the proof:
python v3db/table12.py prove --query-index 574
```

Expected frozen-index accuracy: **88.8%**, with TP=413, FP=26, TN=475, FN=86.
The proof command uses the existing native radius circuit and writes metrics
to `artifacts/v3db_table12/prove.json`. The native API verifies the proof in
memory and returns timings and compressed size; it does not export a standalone
certificate. Its build/prover/verifier timers have different scopes from full
process time; the report documents these distinctions.

Optional database-only retraining uses the same k-means, integer rounding,
capacity assignment, and residual-PQ procedure:

```bash
python -m pip install faiss-cpu==1.12.0
python v3db/train_codebooks.py
python v3db/table12.py accuracy --index artifacts/v3db_retrained/trained_index.npz
python v3db/table12.py prove --index artifacts/v3db_retrained/trained_index.npz
```

Use the frozen index when reproducing the exact report configuration; numerical
training results may vary across platforms. The older `scripts/v3db.sh` launcher
is retained for the **untrained historical baseline**, not the updated Table 12 row.

## Run Ours 1–6

The common launcher takes the method name and a zero-based query index. Query
574 is the historical far example. Ours 6 uses Exact-Flock for this query because
its 30 empty tables do not reach `E=31`.

```bash
python scripts/run_table12.py ours1 --query-index 574
python scripts/run_table12.py ours2 --query-index 574
python scripts/run_table12.py ours3 --query-index 574
python scripts/run_table12.py ours4 --query-index 574
python scripts/run_table12.py ours5 --query-index 574
python scripts/run_table12.py ours6 --query-index 574

# Only construct the database snapshot and build the backends:
python scripts/run_table12.py ours6 --setup-only
```

For Ours 1, a rejected classifier result means “not proven far.” For Ours 2–6,
a rejection generates no lattice openings and dispatches immediately to
Exact-Flock. Routing receives only the query, not its ground-truth label.
Accepted certificates are verified before the launcher returns.

Outputs are under `artifacts/table12/<method>/`: the authenticated snapshot,
query certificate and referenced proof files, and `queries/<index>/result.json`.
Keep the complete certificate payload together. All lattice proofs use the
compact format: static commitments `C,D_X` reside in the verifier snapshot
instead of being repeated in every opening. Services finish initialization
before the per-query prover timer begins. The Python service APIs in
[`hybrid/runtime.py`](hybrid/runtime.py) and [`llsh/proof.py`](llsh/proof.py)
can keep the same prover/verifier alive across requests.

The new launcher needs no saved search artifacts or historical proofs. Older
`hybrid.py`, audit, and tuning scripts remain as experiment records; some expect
the original ignored artifact/checkpoint directories and are not the fresh-clone
entry points.

## Reported results and scope

[`benchmarks/table12/`](benchmarks/table12/) retains compact historical summaries.
The report includes full cost figures and timing qualifications. In particular:

- Ours 2 and Ours 3 have measured hybrid prover means over **499 actually far
  queries**: 4.88 s and 5.91 s. No near-query proofs are included in those means.
- Ours 4–6 cost figures are **estimates**, not completed new benchmarks:
  approximately **8.98 s, 10.12 s, and 11.00 s** mean prover time. They weight
  historical LSH/Exact-Flock branch costs by the new routing counts, scaling
  LSH cost with opening count. The partial cancelled run is not used.
- Historical rows can use different proof formats and timing scopes. The
  current launcher always uses compact KZH openings; running it is not a claim
  that every historical number has been remeasured.
- Database-to-transformed-index preprocessing is trusted. The existing
  Exact-Flock prototype does **not** add binding to a separately published
  prior database commitment. The repository preserves this experimental
  assumption; it is not a production soundness claim for that stronger statement.

To rebuild the report:

```bash
cd report
latexmk -pdf -interaction=nonstopmode -halt-on-error main_extended.tex
```

The earlier 16-table LSH, quantized JL-KZH, JL-Flock, and standalone Exact-Flock
implementations are also retained; see [the legacy-method guide](docs/legacy_methods.md).
Upstream attribution and existing license locations are listed in
[THIRD_PARTY.md](THIRD_PARTY.md). No raw dataset vectors, prover secrets, SRS files,
compiled backends, or multi-gigabyte benchmark caches are published.
