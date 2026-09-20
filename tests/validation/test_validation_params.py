#!/usr/bin/env python3
"""Tests for the public-basis generator, using small hand-checked curve points."""

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("gen_validation_params.py")


class ValidationParamsTest(unittest.TestCase):
    def setUp(self):
        spec = importlib.util.spec_from_file_location("validation_params", SCRIPT)
        self.module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.module)

    def test_known_multiples_and_infinity(self):
        curve = self.module.Curve(19)
        # y^2=x^3+x: (5,4) has order 5, and [2](5,4)=(9,15).
        for scalar, want in [(0, None), (1, (5, 0)), (2, (9, 0)),
                             (3, (9, 0)), (4, (5, 0)), (5, None), (7, (9, 0))]:
            self.assertEqual(curve.multiply((5, 0), scalar), want)
        # The automorphism (x,y) -> (-x,i*y) commutes with multiplication.
        self.assertEqual(curve.multiply((14, 0), 2), (10, 0))
        self.assertEqual(curve.multiply((0, 0), 2), None)

    def test_nonreal_point(self):
        curve = self.module.Curve(19)
        # x=1+2i, y=3: y^2=9=x^3+x (mod 19).
        # The affine doubling slope is 5+2i, giving x([2]P)=16i.
        self.assertEqual(curve.multiply((1, 2), 2), (0, 16))

    def test_membership_and_exact_order_rejections(self):
        curve = self.module.Curve(19)
        curve.check_order((5, 0), 5)
        with self.assertRaisesRegex(ValueError, "not killed"):
            curve.check_order((5, 0), 3)
        with self.assertRaisesRegex(ValueError, "full declared order"):
            curve.check_order((5, 0), 10)
        # For x=1+i, x^3+x=-1+3i has nonsquare norm 10 in F19.
        with self.assertRaisesRegex(ValueError, "not on E0"):
            curve.check_order((1, 1), 5)

    def test_seed_is_reproducible_and_a_unit(self):
        import math
        a = self.module.scalar_from_seed("one", 2**256 * 3**324 * 5**36 * 547)
        self.assertEqual(a, self.module.scalar_from_seed("one", 2**256 * 3**324 * 5**36 * 547))
        self.assertNotEqual(a, self.module.scalar_from_seed("two", 2**256 * 3**324 * 5**36 * 547))
        self.assertEqual(math.gcd(a, 2**256 * 3**324 * 5**36 * 547), 1)

    def test_rejects_in_place_output(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaises(ValueError):
                self.module.generate(Path(temp), Path(temp), "one")


if __name__ == "__main__":
    unittest.main()
