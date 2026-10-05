from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from lsh.run import validate_snapshot_input, validate_snapshot_metadata


class LshSnapshotMetadataTests(unittest.TestCase):
    def test_matching_v1_metadata_is_accepted(self):
        expected = {
            "protocol_version": "lsh-farness-v1",
            "N": 64,
            "dimension": 16,
            "tables": 2,
            "hashes_per_table": 2,
            "bucket_width": 8,
            "seed": 7,
            "coordinate_bit_width": 8,
            "projection_coefficient_bit_width": 8,
        }
        with tempfile.TemporaryDirectory() as tmp:
            snapshot = Path(tmp)
            (snapshot / "metadata.json").write_text(json.dumps(expected), encoding="utf-8")
            validate_snapshot_metadata(snapshot, expected)

    def test_parameter_mismatch_is_rejected(self):
        legacy_t8 = {
            "protocol_version": "lsh-farness-v1",
            "N": 100000,
            "dimension": 128,
            "tables": 8,
            "hashes_per_table": 8,
            "bucket_width": 4,
            "seed": 7,
            "coordinate_bit_width": 8,
            "projection_coefficient_bit_width": 8,
        }
        requested = {
            "protocol_version": "lsh-farness-v1",
            "N": 100000,
            "dimension": 128,
            "tables": 16,
            "hashes_per_table": 16,
            "bucket_width": 32768,
            "seed": 7,
            "coordinate_bit_width": 8,
            "projection_coefficient_bit_width": 8,
        }
        with tempfile.TemporaryDirectory() as tmp:
            snapshot = Path(tmp)
            (snapshot / "metadata.json").write_text(json.dumps(legacy_t8), encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "tables: expected 16, found 8"):
                validate_snapshot_metadata(snapshot, requested)

    def test_external_snapshot_digest_is_bound(self):
        shared = {
            "input_source": "external_files",
            "dataset_name": "sift_100k_1k_centered",
            "database_sha256": "abc123",
        }
        with tempfile.TemporaryDirectory() as tmp:
            snapshot = Path(tmp)
            (snapshot / "input_manifest.json").write_text(
                json.dumps({"dataset_name": "sift_100k_1k_centered", "database_sha256": "abc123"}),
                encoding="utf-8",
            )
            validate_snapshot_input(snapshot, shared)
            shared["database_sha256"] = "changed"
            with self.assertRaisesRegex(RuntimeError, "incompatible database_sha256"):
                validate_snapshot_input(snapshot, shared)


if __name__ == "__main__":
    unittest.main()
