#!/usr/bin/env python3
"""Restore the frozen SIFT benchmark inputs; never run a proof or retune a profile."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/sift_100k_1k"
URL = "https://ann-benchmarks.com/sift-128-euclidean.hdf5"


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT / "sift-128-euclidean.hdf5")
    parser.add_argument("--download", action="store_true", help="Download the public 501 MiB HDF5 if missing")
    parser.add_argument("--check", action="store_true", help="Only check existing prepared-file hashes")
    parser.add_argument("--output-dir", type=Path, default=DATA)
    args = parser.parse_args()
    manifest = json.loads((DATA / "sha256.json").read_text())
    if args.check:
        bad = [name for name, h in manifest.items()
               if not (args.output_dir / name).is_file() or digest(args.output_dir / name) != h]
        if bad:
            parser.error("Missing or changed prepared files: " + ", ".join(bad))
        print(f"Verified {len(manifest)} frozen SIFT input files.")
        return
    if not args.source.exists():
        if not args.download:
            parser.error("Supply --source /path/to/sift-128-euclidean.hdf5 or use --download")
        args.source.parent.mkdir(parents=True, exist_ok=True)
        partial = args.source.with_suffix(args.source.suffix + ".part")
        print(f"Downloading {URL}", flush=True)
        urllib.request.urlretrieve(URL, partial)
        partial.replace(args.source)

    import h5py
    import numpy as np

    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Sampling indices and previously integer-verified labels are included in Git.
    for name in manifest:
        if name.startswith(("database_centered", "queries_centered")):
            continue
        original = DATA / name
        if digest(original) != manifest[name]:
            raise ValueError(f"Frozen sampling/label file changed: {name}")
        destination = args.output_dir / name
        if destination.resolve() != original.resolve():
            if destination.exists() and digest(destination) != manifest[name]:
                raise ValueError(f"Refusing to replace changed data: {destination}")
            shutil.copy2(original, destination)

    with h5py.File(args.source, "r") as source:
        for key, prefix, index_name, count in (
            ("train", "database", "database_original_indices.npy", 100000),
            ("test", "queries", "query_original_indices.npy", 1000),
        ):
            indices = np.load(DATA / index_name)
            assert len(indices) == count and np.all(indices[1:] > indices[:-1])
            assert source[key].shape[1] == 128 and indices[-1] < len(source[key])
            vectors = np.empty((count, 128), dtype="<i2")
            # Contiguous HDF5 reads avoid expensive 100,000-point fancy indexing.
            for start in range(0, len(source[key]), 8192):
                end = min(start + 8192, len(source[key]))
                a, b = np.searchsorted(indices, [start, end])
                if a == b:
                    continue
                rounded = np.rint(np.asarray(source[key][start:end])[indices[a:b] - start])
                assert np.isfinite(rounded).all() and rounded.min() >= 0 and rounded.max() <= 255
                vectors[a:b] = rounded.astype("<i2") - 128
            for suffix in ("_centered_int16.npy", "_centered.txt"):
                name = prefix + suffix
                destination = args.output_dir / name
                if destination.exists():
                    if digest(destination) != manifest[name]:
                        raise ValueError(f"Refusing to overwrite changed data: {destination}")
                    continue
                temporary = destination.with_name(destination.name + ".tmp")
                if suffix.endswith(".npy"):
                    with temporary.open("wb") as stream:
                        np.save(stream, vectors)
                else:
                    np.savetxt(temporary, vectors, fmt="%d")
                if digest(temporary) != manifest[name]:
                    temporary.unlink()
                    raise ValueError(f"Recreated data differs from benchmark: {name}")
                temporary.replace(destination)
            print(f"Prepared and hash-checked {count:,} {prefix} vectors.")


if __name__ == "__main__":
    main()
