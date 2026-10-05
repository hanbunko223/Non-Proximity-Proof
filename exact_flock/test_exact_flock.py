from __future__ import annotations

import unittest
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
class ExactFlockPythonTests(unittest.TestCase):
    def test_sift_accuracy_and_query_identity(self):
        sift = ROOT / "data" / "sift_100k_1k"
        nearest = np.load(sift / "nearest_distance_squared.npy")
        q_original = np.load(sift / "query_original_indices.npy")
        nearest_subset = np.load(sift / "nearest_subset_indices.npy")
        nearest_original = np.load(sift / "nearest_original_db_indices.npy")
        far = nearest > 49_460
        self.assertEqual((int(np.sum(far)), int(np.sum(~far))), (499, 501))
        self.assertEqual(int(q_original[574]), 5_762)
        self.assertEqual(int(nearest_subset[574]), 6_850)
        self.assertEqual(int(nearest_original[574]), 69_048)
        self.assertEqual(int(nearest[574]), 87_226)

if __name__ == "__main__":
    unittest.main()
