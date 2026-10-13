"""Run real HD binaries and check the published mathematical boundaries.

Set HD_FAIR_BUILD_DIR to an opt build containing all three HD benchmarks.
Each executable also checks scalar adapter outputs against independent HD
oracles and raw vector range/consumer contracts before emitting its samples.
"""
import json
import os
from pathlib import Path
import subprocess
import unittest

import hd_fair_bench as bench


@unittest.skipUnless(os.environ.get('HD_FAIR_BUILD_DIR'), 'set HD_FAIR_BUILD_DIR for real kernel tests')
class Kernels(unittest.TestCase):
    def samples(self, level, suite):
        build = Path(os.environ['HD_FAIR_BUILD_DIR'])
        matches = [p for p in build.rglob(f'hd-bench_poke_lvl{level}') if p.is_file()]
        self.assertEqual(len(matches), 1)
        result = subprocess.run([str(matches[0]), '--case', suite, '2', '2', '1'],
                                capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return bench.parse_records(result.stdout, level=level, case=suite,
                                   samples=2, reps=2, pairs=None)

    def test_complete_splitting_and_prepared_basis(self):
        for level in (1, 3, 5):
            for case, outputs, frame, cache in (
                ('splitting-isogeny', 6, 'two-curves-six-xonly-pairs',
                 'prepared-theta-writeback-included'),
                ('changeofbasis', 1, 'matrix-N', 'prepared-K4-K2-BatchInv8-included'),
            ):
                with self.subTest(level=level, case=case):
                    rows = self.samples(level, case)
                    self.assertEqual({r['case'] for r in rows}, {case})
                    self.assertEqual({r['outputs'] for r in rows}, {outputs})
                    self.assertEqual({r['frame'] for r in rows}, {frame})
                    self.assertEqual({r['cache'] for r in rows}, {cache})
                    self.assertEqual({r['backend'] for r in rows}, {'asm', 'vector'})
                    self.assertEqual(len({r['fixture'] for r in rows}), 2)

    def test_gluing_uses_projective_outputs_and_prepared_inputs(self):
        for level in (1, 3, 5):
            with self.subTest(level=level):
                rows = self.samples(level, 'fair-gluing')
                self.assertEqual({r['case'] for r in rows}, {
                    'gluing-codomain-fixed-N', 'gluing-eval-general',
                    'gluing-eval-special', 'gluing-eval-general-sqisign',
                    'gluing-eval-core-sqisign'})
                codomain = [r for r in rows if r['case'] == 'gluing-codomain-fixed-N']
                self.assertEqual({r['frame'] for r in codomain}, {'projective-L'})
                self.assertEqual({r['outputs'] for r in codomain}, {1})
                self.assertEqual({r['cache'] for r in codomain}, {'prepared-native-N'})
                self.assertTrue(all(r['outputs'] == 2 for r in rows if r not in codomain))

    def test_generic_direct_codomain_and_reset_free_dispatch(self):
        for level in (1, 3, 5):
            with self.subTest(level=level):
                rows = self.samples(level, 'fair-generic')
                codomain = [r for r in rows if r['case'] == 'generic-codomain']
                self.assertTrue(codomain)
                self.assertEqual({r['cache'] for r in codomain}, {'direct'})
                self.assertEqual({r['frame'] for r in codomain}, {'hadamard'})
                dispatch = [r for r in rows if r['case'] == 'generic-dispatch']
                self.assertTrue(dispatch)
                self.assertEqual({r['cache'] for r in dispatch}, {'reset-excluded'})
                self.assertIn('no_h', {r['frame'] for r in dispatch})
                self.assertEqual({r['outputs'] for r in rows if r['case'] == 'generic-double'}, {2})


if __name__ == '__main__':
    unittest.main()
