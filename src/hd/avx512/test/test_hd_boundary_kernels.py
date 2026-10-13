"""Check extracted benchmark boundaries against the current production source."""
from pathlib import Path
import re
import unittest

import hd_boundary_kernels as kernels

ROOT = Path(__file__).resolve().parents[4]


class Boundaries(unittest.TestCase):
    def test_prepared_basis_preserves_arithmetic(self):
        for backend in ('r51p431', 'r51p648', 'r51p863'):
            with self.subTest(backend=backend):
                source = (ROOT / 'src/hd/avx512' / backend / 'hdx/gluing_step.c').read_text()
                prepared = kernels.basis_kernel(source)
                self.assertNotIn('xDBL_', prepared)
                self.assertEqual(len(re.findall(r'\bfp2_mul_8x1x1w\(', prepared)), 9)
                self.assertEqual(len(re.findall(r'\bfp2_mul_4x2x1w\(', prepared)), 1)
                self.assertEqual(prepared.count('fp2_batched_inv(inverse, 8)'), 1)
                original = kernels.function(source, 'changeofbasis_1x8x1x1w')
                marker = '    {\n        const int re_lane'
                self.assertEqual(prepared[prepared.index(marker):], original[original.index(marker):])

    def test_splitting_retains_complete_production_suffix(self):
        for backend in ('r51p431', 'r51p648', 'r51p863'):
            with self.subTest(backend=backend):
                source = (ROOT / 'src/hd/avx512' / backend / 'hdx/chain.c').read_text()
                writeback = source if backend == 'r51p431' else (ROOT / 'src/poke/avx512' / backend / 'pokex/poke.c').read_text()
                result = kernels.split_kernel(source, writeback)
                for name in ('get_index_splitting_zero_mask_1x',
                             'theta_to_product_1x4x2x1w',
                             'theta_product_point_to_montgomery_2x',
                             'out_point1[out].X.re', 'out_point2[out].Z.im'):
                    self.assertIn(name, result)
                self.assertIn('slot < 3', result)
                self.assertNotIn('gluingisogeny(', result)
                self.assertNotIn('generic_eval_hp(', result)


if __name__ == '__main__':
    unittest.main()
