from __future__ import annotations

import argparse
import json
import tempfile
import unittest
from pathlib import Path

from common.far_common import (
    choose_radius_squared,
    common_benchmark_record,
    generate_database,
    generate_queries,
    percentile,
    prepare_shared_inputs,
)


def args(**overrides):
    base = {
        "n": 16,
        "d": 4,
        "seed": 7,
        "coord_bits": 8,
        "queries": 5,
        "query_index": -1,
        "radius_percentile": 50.0,
        "output_dir": Path("/tmp/far-test"),
        "json_log": None,
    }
    base.update(overrides)
    return argparse.Namespace(**base)


class FarCommonTests(unittest.TestCase):
    def test_shared_inputs_are_deterministic(self):
        first = prepare_shared_inputs(args())
        second = prepare_shared_inputs(args())

        self.assertEqual(first["database"], second["database"])
        self.assertEqual(first["queries"], second["queries"])
        self.assertEqual(first["query_index"], second["query_index"])
        self.assertEqual(first["radius_squared"], second["radius_squared"])
        self.assertEqual(first["exact_info"], second["exact_info"])

    def test_radius_percentile_selection_is_deterministic(self):
        db = generate_database(16, 4, 11, 8)
        queries = generate_queries(5, 4, 11, 8)

        r1, info1 = choose_radius_squared(db, queries, 50.0)
        r2, info2 = choose_radius_squared(db, queries, 50.0)

        self.assertEqual(r1, r2)
        self.assertEqual(info1, info2)
        self.assertEqual(percentile([1, 3, 5, 7], 50.0), 4)

    def test_common_record_logs_exact_metadata_without_vectors(self):
        local_args = args()
        shared = prepare_shared_inputs(local_args)
        record = common_benchmark_record(
            "method",
            "backend",
            {"N": local_args.n, "d": local_args.d, "radius_squared": shared["radius_squared"]},
            {
                "prover_time_sec": 1.0,
                "verifier_time_sec": 2.0,
                "proof_size_kb": 3.0,
                "peak_ram_gib": 4.0,
            },
            True,
            "claim",
            local_args,
            shared,
        )
        encoded = json.dumps(record, sort_keys=True)

        self.assertIn("nearest_distance_squared", record)
        self.assertIn("nearest_index", record)
        self.assertIn("actual_exact_far", record)
        self.assertNotIn("database", record)
        self.assertNotIn("queries", record)
        self.assertNotIn(json.dumps(shared["database"][0]), encoded)
        self.assertNotIn(json.dumps(shared["query"]), encoded)

    def test_radius_squared_override_updates_exact_far_flags(self):
        shared = prepare_shared_inputs(args(query_index=0, radius_squared=1))

        self.assertEqual(shared["radius_squared"], 1)
        self.assertEqual(shared["exact_info"]["radius_squared"], 1)
        self.assertTrue(shared["exact_info"]["actual_exact_far"])

    def test_external_inputs_validate_and_log_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            database = root / "database.txt"
            queries = root / "queries.txt"
            database.write_text("0 0\n1 1\n", encoding="utf-8")
            queries.write_text("3 4\n", encoding="utf-8")
            shared = prepare_shared_inputs(args(
                n=2,
                d=2,
                queries=1,
                query_index=0,
                radius_squared=10,
                database_file=database,
                queries_file=queries,
                database_original_indices_file=None,
                query_original_indices_file=None,
                dataset_name="external_test",
            ))
            self.assertEqual(shared["dataset_name"], "external_test")
            self.assertEqual(shared["exact_info"]["nearest_distance_squared"], 13)
            self.assertTrue(shared["exact_info"]["actual_exact_far"])
            self.assertEqual(len(shared["database_sha256"]), 64)

if __name__ == "__main__":
    unittest.main()
