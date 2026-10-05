# Upstream code and data

This repository combines local research integrations with third-party code.
Existing copyright notices and license files are retained in their directories.

- **Flock**: https://github.com/succinctlabs/flock, under `flock/`.
  See `flock/LICENSE-MIT` and `flock/LICENSE-APACHE`.
- **CP-SNARK set membership**: https://github.com/kobigurk/cpsnarks-set,
  revision `f8c7db66b7519b91dcda16caee6cb84949e8911b`, vendored under
  `proximity_cpsnark/vendor/cpsnarks-set/` with its MIT and Apache licenses.
  The separate local upstream Git clone is intentionally excluded.
- **num-bigint 0.3.2**: vendored under `proximity_cpsnark/vendor/num-bigint/`
  with its MIT and Apache licenses and the documented Rust compatibility fixes.
- **V3DB**: https://github.com/Relaxed-System-Lab/V3DB; adapted native sources
  are under `v3db/src/`. The report describes the local changes.
- **KZH/GKR and Hyrax support**: existing sources under `SNARKPEG_Commit/`,
  with the prepared lattice KZH integration under `llsh/kzh_gnark/`.
  Existing upstream notices are retained; this repository does not grant a
  replacement license for third-party code.
- **gnark-crypto**, Arkworks, LegoGroth16, Plonky2, and other dependencies are
  identified in the Go/Cargo manifests and lockfiles; their licenses apply.
- **SIFT128 data**: the public ANN-Benchmarks SIFT128 Euclidean dataset,
  https://ann-benchmarks.com/. The raw vectors are downloaded separately.
  Frozen sampling indices, exact-distance labels, projection coefficients,
  and the trained IVF-PQ index are included for reproducibility.

No blanket license is assigned here to locally authored research integrations.
Refer to each third-party component's own license for its terms.
