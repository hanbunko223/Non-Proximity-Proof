#!/usr/bin/env python3
"""Verify independent data invariants and summarize the two completed benchmarks."""
import datetime
import hashlib
import json
import pathlib
import statistics
import subprocess

BASE = pathlib.Path(__file__).resolve().parent.parent
METHODS = ('proximity_cpsnark', 'proximity_flock')

def read(method, name):
    return json.loads((BASE / method / 'artifacts' / name).read_text())

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()

original = read(METHODS[0], 'original_hashes.json')
changed = [name for name, expected in original.items() if digest(BASE / name) != expected]
assert not changed, changed

# Independent SHA-256 implementation and exact arithmetic, outside both Rust provers.
data = BASE / 'data/sift_100k_1k'
query = list(map(int, (data / 'queries_centered.txt').open().readline().split()))
leaves = []
nearest = None
for index, line in enumerate((data / 'database_centered.txt').open()):
    v = list(map(int, line.split()))
    assert len(v) == 128 and all(-128 <= x <= 127 for x in v)
    distance = sum((a-b)**2 for a, b in zip(v, query))
    if nearest is None or distance < nearest[1]:
        nearest = (index, distance)
    leaves.append(hashlib.sha256(b'\x00' + bytes(x+128 for x in v)).digest())
assert len(leaves) == 100000 and nearest == (12464, 30863)
leaves.extend(hashlib.sha256(b'\x02' + i.to_bytes(4, 'little')).digest() for i in range(100000, 131072))
while len(leaves) > 1:
    leaves = [hashlib.sha256(b'\x01' + a + b).digest() for a, b in zip(leaves[::2], leaves[1::2])]
assert list(leaves[0]) == read(METHODS[1], 'snapshot.json')['root']

w = read(METHODS[0], 'private_witness.json')
d = hashlib.blake2s(b'proximity-cpsnark-row-v1\0' + w['counter'].to_bytes(4, 'little') + bytes(w['vector'])).digest()
e = (int.from_bytes(d, 'little') & ((1 << 252)-1)) | (1 << 251) | 1
assert e == int(w['prime'])
assert sum((a-(b+128))**2 for a, b in zip(w['vector'], query)) == 30863
assert (BASE / METHODS[0] / 'artifacts/representatives.bin').stat().st_size == 3600000

summary = {'host': {'cpu': 'Apple M1 Pro', 'physical_cores': 8, 'ram_gib': 16, 'rayon_threads': 8,
                    'os': subprocess.check_output(['sw_vers', '-productVersion'], text=True).strip(),
                    'compiler': subprocess.check_output(['rustc', '-V'], text=True).strip()},
           'dataset': {'rows': 100000, 'dimension': 128, 'query_index': 0, 'source_query_index': 3,
                       'member_index': 12464, 'squared_radius': 49460, 'squared_distance': 30863},
           'validation': {'original_files_checked': len(original), 'original_files_changed': changed,
                          'python_full_merkle_root_agreement': True, 'python_exact_nearest_agreement': True,
                          'python_representative_agreement': True}, 'methods': {}}
for method in METHODS:
    metrics = read(method, 'metrics.json')
    samples = [x for x in metrics['samples'] if not x['warmup']]
    assert len(samples) == 5 and sum(x['warmup'] for x in metrics['samples']) == 1
    assert read(method, 'verify.json')['valid']
    timings = [x.get('timings', x) for x in samples]
    result = {'prover_sec_median': statistics.median(x['prover_time_sec'] for x in timings),
              'prover_sec_min': min(x['prover_time_sec'] for x in timings),
              'prover_sec_max': max(x['prover_time_sec'] for x in timings),
              'verifier_sec_median': statistics.median(x['verifier_time_sec'] for x in timings),
              'verifier_sec_min': min(x['verifier_time_sec'] for x in timings),
              'verifier_sec_max': max(x['verifier_time_sec'] for x in timings),
              'proof_bytes_min': min(x['proof_size_bytes'] for x in samples),
              'proof_bytes_max': max(x['proof_size_bytes'] for x in samples),
              'proof_bytes_median': statistics.median(x['proof_size_bytes'] for x in samples),
              'peak_prover_rss_gib': max(x['peak_ram_gib'] for x in metrics['samples']),
              'cold_verify': read(method, 'verify.json'),
              'warmup': metrics['samples'][0], 'setup': read(method, 'setup.json'),
              'process_wall_times': read(method, 'command_wall_times.json'),
              'initialization_sec': metrics.get('proving_key_load_sec', metrics.get('circuit_setup_sec')),
              'zero_knowledge': metrics['zero_knowledge']}
    assert (BASE/method/'artifacts/proof.bin').stat().st_size == metrics['samples'][-1]['proof_size_bytes']
    result['source_hashes'] = {str(p.relative_to(BASE)): digest(p) for name in ('src/main.rs','Cargo.toml','Cargo.lock','run.py') for p in [BASE/method/name]}
    summary['methods'][method] = result

c = summary['methods'][METHODS[0]]
f = summary['methods'][METHODS[1]]
cs = c['setup']; fs = f['setup']
report = f'''# Measured exact-proximity performance

Apple M1 Pro, 8 physical cores / 8 Rayon threads, 16 GiB RAM, macOS {summary['host']['os']}, {summary['host']['compiler']}. Release builds with thin LTO. Methods ran sequentially. One warmup and five measured proofs per method; all accepted. The table shows medians, except RAM is the whole process peak. Units are binary (KiB = 1,024 bytes; GiB = 1,073,741,824 bytes).

The existing database has 100,000 SIFT128 vectors. Local query 0 / original query 3 has witness row 12,464 at exact squared distance 30,863, within squared radius 49,460. Both implementations prove this exact relation. There is no accuracy experiment.

| Method | Repeated prover | Proof bytes | Proof KiB | Repeated verifier | Prover peak RSS | Separate verifier peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| CPSNARK (private) | {c['prover_sec_median']:.6f} s | {c['proof_bytes_min']}–{c['proof_bytes_max']} | {c['proof_bytes_median']/1024:.3f} | {1000*c['verifier_sec_median']:.3f} ms | {c['peak_prover_rss_gib']:.4f} GiB | {1024*c['cold_verify']['peak_ram_gib']:.3f} MiB |
| Flock (not ZK) | {f['prover_sec_median']:.6f} s | {f['proof_bytes_median']} | {f['proof_bytes_median']/1024:.3f} | {1000*f['verifier_sec_median']:.3f} ms | {f['peak_prover_rss_gib']:.4f} GiB | {f['cold_verify']['peak_ram_gib']:.4f} GiB |

Prover ranges: CPSNARK {c['prover_sec_min']:.6f}–{c['prover_sec_max']:.6f} s; Flock {f['prover_sec_min']:.6f}–{f['prover_sec_max']:.6f} s. Verifier ranges: CPSNARK {1000*c['verifier_sec_min']:.3f}–{1000*c['verifier_sec_max']:.3f} ms; Flock {1000*f['verifier_sec_min']:.3f}–{1000*f['verifier_sec_max']:.3f} ms.

## Startup and first-use cost

Repeated timings assume keys/circuit data are already in memory and backend caches are initialized. In particular, the Flock verifier samples in the repeated benchmark share an initialized circuit with the prover. They are not fresh-process verifier timings.

| Measured operation | CPSNARK | Flock |
|---|---:|---:|
| Initial checked proving-key load / circuit construction | {c['initialization_sec']:.6f} s | {f['initialization_sec']:.6f} s |
| First proof after that initialization | {c['warmup']['prover_time_sec']:.6f} s | {f['warmup']['timings']['prover_time_sec']:.6f} s |
| Verification call in a fresh process | {c['cold_verify']['verifier_time_sec']:.6f} s | {f['cold_verify']['verifier_time_sec']:.6f} s |
| Full fresh verifier process, including loading/construction and decoding | {c['process_wall_times'][-1]['wall_sec']:.6f} s | {f['process_wall_times'][-1]['wall_sec']:.6f} s |

CPSNARK's legacy checked compressed-key deserialization is expensive; its {c['initialization_sec']:.3f}-second load is excluded from the online proof median, not hidden or amortized into it. No unchecked key-deserialization shortcut was used. Flock builds the transposed matrices during circuit construction, then lazily computes its circuit statement digest inside the first proof or fresh verification. These are circuit-dependent caches, not a cached proof. Fresh Flock verification also constructs circuit matrices in {f['cold_verify']['circuit_setup_sec']:.6f} seconds, outside its verification-call timer.

## Database setup and member-witness preparation

| Operation | CPSNARK | Flock |
|---|---:|---:|
| Generate database representatives / build Merkle tree | {cs['prime_generation_sec']:.6f} s | {fs['database_preprocessing_sec']:.6f} s |
| Multiply prime representatives | {cs['product_tree_sec']:.6f} s | — |
| Compute RSA accumulator commitment | {cs['commitment_sec']:.6f} s | included in tree construction |
| Create circuit-specific CRS | {cs['membership_crs_sec']+cs['distance_crs_sec']:.6f} s | no trusted CRS |
| Prepare selected member witness / extract cached Merkle path | {cs['membership_witness_sec']:.6f} s | {1e6*fs['membership_witness_sec']:.3f} µs |
| Exact witness search | {cs['search_sec']:.6f} s | {fs['search_sec']:.6f} s |
| Setup process peak RSS | {cs['peak_ram_gib']:.4f} GiB | {fs['peak_ram_gib']:.4f} GiB |

CPSNARK database preprocessing plus circuit CRS takes {cs['prime_generation_sec']+cs['product_tree_sec']+cs['commitment_sec']+cs['membership_crs_sec']+cs['distance_crs_sec']:.6f} seconds before constructing the selected member witness. Generating that witness is a separate {cs['membership_witness_sec']:.6f}-second cost. Only the selected RSA witness is prepared; this is not an all-members witness-generation benchmark. A different uncached member requires another witness. The full CPSNARK setup process, including input parsing, cache writes and validation, took {c['process_wall_times'][0]['wall_sec']:.6f} seconds. Flock's path extraction assumes the full tree is already cached.

## What is included

Online proving includes fresh cryptographic proof generation and circuit witness generation. It excludes database setup, exact nearest-member search, membership-witness preprocessing, initial key/circuit loading, serialization, disk I/O, and verification. Verifier call times exclude file decoding and initial parameter/circuit loading. Proof sizes are actual serialized certificate sizes, including the per-query commitment, excluding reusable public database commitments/keys and the public query. RSS includes the whole process and all measured/warmup operations; verifier RSS comes from a separate process. No memory-use subtraction was applied.

The Flock circuit has 1,264,904 useful rows padded to 2,097,152, one logical instance padded to eight lanes, and a depth-17 SHA-256 Merkle path. CPSNARK's new BLAKE2s/distance circuit has 66,195 constraints, in addition to the library membership subproofs. Flock uses the existing Fast / 100-bit target profile; CPSNARK uses RSA-2048 and BLS12-381 with the paper library's prime-membership parameters. These are not matched security profiles. Flock provides no zero-knowledge guarantee in this benchmark; CPSNARK is the private construction.

## Validation and artifacts

- Full exact-distance scan and all 100,000 SHA-256 leaves/root independently recomputed in Python; agree with native results.
- CPSNARK native/circuit/Python representative agreement and correct commitment linking.
- Inclusive threshold, off-by-one failure, zero distance; Flock additionally tests signed extremes and rejects padded indices.
- Actual proofs reject wrong queries, bounds, database commitments, and mismatched proof components.
- All measured proofs verified; final serialized certificates also verified by separate processes.
- SHA-256 comparison confirms all {len(original)} original source/data files in the pre-change manifest remain unchanged.

Each directory contains `README.md`, `src/main.rs`, locked build configuration, `run.py`, and `artifacts/` with `setup.json`, `metrics.json`, `verify.json`, `proof.bin`, snapshots, raw logs, and process wall times. `artifacts/comparison.json` records these statistics and source hashes. `python3 proximity_cpsnark/summarize.py` rechecks the data/original-file invariants and regenerates this report from saved measurements. Local private witness/setup caches are not part of the certificate.
'''
for method in METHODS:
    (BASE/method/'RESULTS.md').write_text(report)
    (BASE/method/'artifacts/comparison.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
