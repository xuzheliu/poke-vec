#!/usr/bin/env python3
"""Prove emitted public schedules as integer exponents, independently of Fp."""

from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "scripts"))

from gen_fp_exp import choose_plan, candidates


class ExponentChains(unittest.TestCase):
    def check_plan(self, p, plan):
        # Multiplication adds exponents; squaring doubles them. This oracle
        # never reduces exponents modulo p-1, so it also protects zero inputs.
        powers = [2 * i + 1 for i in range(plan["odd_count"])]
        squares = int(len(powers) > 1)
        multiplies = len(powers) - 1
        if plan["block_doublings"]:
            block = (1 << plan["window"]) - 1
            width = plan["window"]
            for _ in range(plan["block_doublings"]):
                block = (block << width) + block
                squares += width
                multiplies += 1
                width *= 2
            powers.append(block)
        value = powers[plan["initial"]]
        for count, index in plan["steps"]:
            value <<= count
            squares += count
            if index != 255:
                self.assertLess(index, len(powers))
                value += powers[index]
                multiplies += 1
        self.assertEqual(value, (p - 3) // 4)
        self.assertEqual(squares, plan["squares"])
        self.assertEqual(multiplies, plan["multiplies"])

    def test_all_production_candidates_compute_exact_exponent(self):
        for level in (1, 3, 5):
            text = (ROOT / f"src/precomp/ref/poke_lvl{level}/poke_parameters.txt").read_text()
            p = int(next(s.partition("=")[2].strip() for s in text.splitlines() if s.startswith("p =")), 0)
            for plan in candidates(p):
                with self.subTest(level=level, window=plan["window"], blocks=plan["block_doublings"]):
                    self.check_plan(p, plan)
            best = choose_plan(p)
            self.assertLessEqual(best["squares"] + 2, p.bit_length() + 32)
            self.assertLess(best["multiplies"] + 1, p.bit_length() // 3)

    def test_window_edges_and_long_ones(self):
        # Odd h values produce zeros, short windows and runs at either end.
        for h in (1, 3, 9, 17, 33, 127, 257, 1025):
            for e in (4, 5, 7, 8, 13, 19, 33, 66):
                p = (h << e) - 1
                for plan in candidates(p):
                    self.check_plan(p, plan)


if __name__ == "__main__":
    unittest.main()
