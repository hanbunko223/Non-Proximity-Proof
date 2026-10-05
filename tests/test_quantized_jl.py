from __future__ import annotations

import unittest

from common.far_common import (
    jl_quantized_project_vector,
    quantize_signed,
    quantized_jl_threshold,
    round_half_away_from_zero,
)


class QuantizedJlTest(unittest.TestCase):
    def test_round_half_away_from_zero(self) -> None:
        self.assertEqual(round_half_away_from_zero(230, 462), 0)
        self.assertEqual(round_half_away_from_zero(231, 462), 1)
        self.assertEqual(round_half_away_from_zero(-230, 462), 0)
        self.assertEqual(round_half_away_from_zero(-231, 462), -1)

    def test_signed_int8_clipping(self) -> None:
        self.assertEqual(quantize_signed(127, 1), (127, False))
        self.assertEqual(quantize_signed(-128, 1), (-128, False))
        self.assertEqual(quantize_signed(128, 1), (127, True))
        self.assertEqual(quantize_signed(-129, 1), (-128, True))

    def test_m32_divisor462_radius(self) -> None:
        self.assertEqual(quantized_jl_threshold(49_460, 32, 462), 7)
        self.assertFalse(7 > quantized_jl_threshold(49_460, 32, 462))
        self.assertTrue(8 > quantized_jl_threshold(49_460, 32, 462))

    def test_projection_is_deterministic_and_int8(self) -> None:
        vector = list(range(-64, 64))
        first, clipped_first = jl_quantized_project_vector(vector, 32, 7, 462, 8)
        second, clipped_second = jl_quantized_project_vector(vector, 32, 7, 462, 8)
        self.assertEqual(first, second)
        self.assertEqual(clipped_first, clipped_second)
        self.assertTrue(all(-128 <= value <= 127 for value in first))


if __name__ == "__main__":
    unittest.main()
