# Moment-WHIR ordering benchmark

This runner proves exact top-100 retrieval for one million SIFT or GIST vectors. It compares the original recursive two-means order (`base`) with the 256-row refinement (`center`). It is independent of the root `bench.py` runner and can start from a fresh clone with no existing registrations.

By default the runner uses the [compact prover](COMPACT.md) with `--order center` and 65,536 interval slots on both datasets. Select `--variant original --order both` to run the earlier two-order benchmark.

## Native Windows

Use a native Windows x64 checkout, 64-bit Python 3.11 or 3.12, Git, curl, [rustup](https://rustup.rs/), Visual Studio 2022 Build Tools with **Desktop development with C++** and the Windows SDK, and LLVM with `clang++.exe` on PATH. Open the x64 Developer PowerShell in the repository root. The C++ helper uses Clang's 128-bit integer type. Keep the checkout path short, for example `C:\src\Non-Proximity-Proof`.

The following commands keep the Python environment separate and work without PowerShell activation scripts.

```powershell
git pull --ff-only origin main
rustup toolchain install nightly-x86_64-pc-windows-msvc --profile minimal
clang++ --version
py -3.12 -m venv .venv-moment
$py = ".\.venv-moment\Scripts\python.exe"
& $py -m pip install -r experiments/moment_order_whir/requirements.txt
& $py experiments/moment_order_whir/run.py gist --order center --workers 16 --smoke --tests
```

If Python 3.11 is installed, use `py -3.11`. The Windows runner selects the x64 MSVC Rust toolchain explicitly for this experiment. If you use multiple LLVM installations you can set `$env:CXX = "C:\Program Files\LLVM\bin\clang++.exe"`.

Run the following for both orders and the same panel sizes as the reference. The reference machine used eight workers. Use `--workers 8` for that setting or keep 16 to measure the Windows laptop.

```powershell
& $py experiments/moment_order_whir/run.py gist --variant original --order both --workers 16 --panel both
& $py experiments/moment_order_whir/run.py sift --variant original --order both --workers 16
```

The first run downloads the pinned ANN-Benchmarks HDF5 file into the repository's `data` directory. If you already have the files, append `--data-dir "D:\datasets"` to each command. Use the original names `gist-960-euclidean.hdf5` and `sift-128-euclidean.hdf5`. The runner checks each file's SHA-256. Allow about 12 GiB free for both datasets, ordered copies, the two sets of keys, compilation and initial results. Rustup and the Windows toolchain require their own space.

The release runner has been exercised on macOS. Native Windows builds and timings still need confirmation on a Windows host. Windows support includes binary pipes, portable OS randomness, executable suffixes and peak working-set accounting. The two OS environments should have separate checkouts and build directories if you also use WSL.

## macOS, Linux or WSL2

Use C++20, curl, rustup and Python 3.11 or 3.12. Launch from the repository root. In WSL use the Linux filesystem.

```bash
rustup toolchain install nightly --profile minimal
python3 -m venv .venv-moment
source .venv-moment/bin/activate
python -m pip install -r experiments/moment_order_whir/requirements.txt
python experiments/moment_order_whir/run.py gist --variant original --order both --workers 8 --panel both
python experiments/moment_order_whir/run.py sift --variant original --order both --workers 8
```

## Experiment options

| Option | Behavior |
|---|---|
| `--variant compact`, `--variant original` | Compact reuses the distance scan and groups lookup inverses. Original reproduces the earlier proof layout. |
| `--order base`, `--order center`, `--order both` | Original order, refined order, or both serially. Center is the default and also creates the base ID permutation. |
| `--workers 16` | Set Rayon and native search workers together. Default 8. The service checks the actual Rayon pool size. |
| `--panel primary`, `second`, `both` | The primary ten queries are the default. GIST has an additional ten disjoint queries. |
| `--reps 4` | One initial pass and three repeated passes by default. |
| `--smoke` | One request on the first query of each selected panel. |
| `--slots 131072` | Use 131,072 to compare both GIST orders at the same capacity. Compact supports 65,536 and 131,072. The original SIFT variant defaults to 32,768. |
| `--tests` | Also test transcript mutations, proof frame capacity and overflow handling. |
| `--counts` | Check native retrieval and cover lengths for all 10,000 SIFT or 1,000 GIST queries outside the timed panels. |

## Inputs, output and measurement

The [SIFT panel](../../data/top100/protocol.json) uses original 128-dimensional byte coordinates. [GIST](gist_protocol.json) uses 960 coordinates, scaled using the pinned training minimum and maximum, rounded to nearest even and clipped to unsigned bytes. Exactness applies to the quantized database. All GIST database and query rows must have squared byte norm at most 2²¹ to preserve the integer bounds. The runner computes the exact [GIST reference](preprocessing/reference.cpp) on original rows offline, checks its two hashes and caches it. The [second panel](second_panel.json) is disjoint from the first.

The [refinement](preprocessing/reorder.cpp) sorts consecutive groups of 256 rows in the two-means order by increasing distance to the global database mean with original row ID as tie breaker. The last group contains 64 rows. The original and refined permutations are [pinned](order_hashes.json). The registrar checks row identity and permutation completeness, shares the original row commitment between orders and produces fresh blinded commitments per order. No query changes the permutation. Trusted registration and the public key are local to a checkout.

The service computes exact top-100 results, constructs greedy intervals, and proves them via the specialized sumchecks, Artemis authentication and hiding WHIR. For the largest returned squared distance T, all omitted distances are at least T. Strictly closer points are accounted for separately. The benchmark also compares the entire public answer to the expected IDs and vectors and verifies every proof in a separate process. Its transcript domain and registration are independent of the older SIFT-only runner. This is a research implementation under trusted registration.

Every run prints its summary JSON path under `experiments/moment_order_whir/results/`. Detailed files include `summary.json`, `prover.jsonl`, `verifier.jsonl`, expected public inputs and proof packets. Mean prover time includes distance computation, interval selection, online commitments, proving and local serialization. Only the original variant and compact audit runs recompute all distances. Verification and setup are timed separately. Proof bytes exclude public inputs. Peaks are in bytes for the Rust service, C++ helper and verifier separately. Generated datasets, proofs, indexes and private blinding material stay out of Git. Keep `work/` private.

## Reference measurements

These measurements use `--variant original` on an Apple M1 Pro with eight workers. Each row has 40 verified requests covering ten queries. The first ten GIST queries informed the refinement choice. The additional ten were sampled separately. Full diagnostic counts had been inspected.

| Dataset | Order | Slots | Mean intervals | Prover ms | Verify ms | Proof KiB |
|---|---|---:|---:|---:|---:|---:|
| SIFT primary | Base | 32,768 | 21,429 | 428.8 | 39.2 | 576 |
| SIFT primary | Center | 32,768 | 23,922 | 428.9 | 37.0 | 576 |
| GIST primary | Base | 131,072 | 55,963 | 1,284.3 | 49.1 | 672 |
| GIST primary | Center control | 131,072 | 34,371 | 1,271.1 | 50.5 | 672 |
| GIST primary | Center | 65,536 | 34,371 | 740.4 | 46.2 | 624 |
| GIST second | Base | 131,072 | 51,972 | 1,362.0 | 50.5 | 672 |
| GIST second | Center | 65,536 | 32,095 | 737.0 | 46.2 | 624 |

The new order allowed a smaller fixed profile on GIST. Both SIFT orders fit the historical 32,768-slot ten-query panel. Across all 10,000 SIFT queries, two base and thirteen refined certificates exceed that profile. A fixed 65,536 slots covers all observed SIFT cases. GIST required 131,072 for base and 65,536 for center. An oversized certificate is refused. Future queries can exceed the observed maxima.

[All reference profiles](reference/summary.csv) · [Per-query means](reference/per_query.csv) · [Native coverage and rejection checks](reference/checks.json)
