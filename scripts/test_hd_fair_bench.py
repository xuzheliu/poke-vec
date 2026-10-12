"""Contract tests for the fair HD benchmark campaign collector."""
import json
import io
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import hd_fair_bench as bench


def row(backend='asm', sample=0, ticks=100, **updates):
    result = dict(kind='hd_sample', case='fair-gluing', backend=backend,
                  frame='kernel', cache='warm', fixture='fixed', sample=sample,
                  order='BA' if sample & 1 else 'AB', ticks=ticks, reps=2, outputs=1, unit='tsc_ticks', level=1)
    result.update(updates)
    return result


def parse(rows, samples=1):
    return bench.parse_records('\n'.join(json.dumps(r) for r in rows),
                               level=1, case='fair-gluing', samples=samples,
                               reps=2, pairs=[('asm', 'vector')])


class Records(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(len(parse([row(), row('vector')])), 2)

    def test_malformed(self):
        for update in ({'ticks': -1}, {'ticks': True}, {'ticks': 1.5},
                       {'reps': 0}, {'reps': 3}, {'outputs': 0}, {'unit': 'ns'},
                       {'kind': 'other'}, {'level': 3}, {'sample': 1},
                       {'order': 'AA'}, {'backend': 'unknown'}, {'frame': ''},
                       {'case': 'fair-generic'}):
            with self.subTest(update=update), self.assertRaises(ValueError):
                parse([row(**update), row('vector')])
        with self.assertRaises(ValueError):
            bench.parse_records('not JSON', level=1, case='fair-gluing',
                                samples=1, reps=2, pairs=[('asm', 'vector')])
        bad = row()
        del bad['cache']
        with self.assertRaises(ValueError):
            parse([bad, row('vector')])

    def test_duplicates_missing_and_mismatches(self):
        cases = [[row()], [row(), row(), row('vector')],
                 [row(), row('vector', order='BA')],
                 [row(), row('vector', outputs=2)],
                 [row(), row('vector', fixture='other')],
                 [row(), row('vector', frame='other')],
                 [row(), row('vector', cache='other')]]
        for records in cases:
            with self.subTest(records=records), self.assertRaises(ValueError):
                parse(records)
        with self.assertRaises(ValueError):
            parse([row(), row('vector')], samples=2)

    def test_order_must_alternate_even_when_both_backends_agree(self):
        records = [row(sample=i, backend=b, order='AB')
                   for i in range(3) for b in ('asm', 'vector')]
        with self.assertRaisesRegex(ValueError, 'unexpected record metadata'):
            parse(records, samples=3)
        with self.assertRaises(ValueError):
            parse([row(order='BA'), row('vector', order='BA')])

    def test_ratio_of_medians_is_separate_from_paired_ratios(self):
        records = []
        for i, (a, b) in enumerate([(10, 1), (20, 100), (30, 10)]):
            records += [row(sample=i, ticks=a), row('vector', sample=i, ticks=b)]
        validated = parse(records, samples=3)
        result = bench.summarize([validated], [('asm', 'vector')])[0]
        self.assertEqual(result['median_ticks_per_rep']['asm'], 10)
        self.assertEqual(result['ratio_of_medians'], 2)
        self.assertEqual(result['median_paired_ratio'], 3)
        self.assertEqual(result['paired_ratios'], [10, .2, 3])

    def test_processes_remain_identifiable(self):
        records = parse([row(), row('vector', ticks=50)])
        result = bench.summarize([records, records], [('asm', 'vector')])[0]
        self.assertEqual(result['processes'], 2)
        self.assertEqual(result['observations'], 2)
        self.assertEqual(len(result['per_process']), 2)

    def test_successful_campaign(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            bindir = root / 'src' / 'hd' / 'r51p431'
            bindir.mkdir(parents=True)
            binary = bindir / 'hd-bench_poke_lvl1'
            records = [row(), row('vector', ticks=50)]
            payload = '\n'.join(json.dumps(r) for r in records)
            binary.write_text('#!/usr/bin/env python3\nprint(' + repr(payload) + ')\n')
            binary.chmod(0o755)
            out = root / 'results'
            with patch.object(bench, 'provenance', return_value={}):
                rc = bench.main(['--build-dir', str(root), '--output', str(out),
                                 '--levels', '1', '--cases', 'fair-gluing',
                                 '--processes', '2', '--samples', '1', '--reps', '2'])
            self.assertEqual(rc, 0)
            manifest = json.loads((out / 'campaign.json').read_text())
            self.assertEqual(manifest['status'], 'complete')
            self.assertEqual(len(manifest['runs']), 2)
            summary = json.loads((out / 'summary.json').read_text())['groups'][0]
            self.assertEqual(summary['ratio_of_medians'], 2)
            self.assertEqual(summary['observations'], 2)
            before = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in out.iterdir()}
            stream = io.StringIO()
            with patch.object(bench.subprocess, 'run', side_effect=AssertionError('must not execute')), redirect_stdout(stream):
                self.assertEqual(bench.main(['--recompute', str(out)]), 0)
            self.assertEqual(json.loads(stream.getvalue()), json.loads((out / 'summary.json').read_text()))
            self.assertEqual(before, {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in out.iterdir()})
            original = (out / 'campaign.json').read_text()
            for mutation in ('status', 'missing-run', 'duplicate-run', 'nonzero-exit', 'config', 'command'):
                changed = json.loads(original)
                if mutation == 'status':
                    changed['status'] = 'failed'
                elif mutation == 'missing-run':
                    changed['runs'].pop()
                elif mutation == 'duplicate-run':
                    changed['runs'][1] = changed['runs'][0]
                elif mutation == 'nonzero-exit':
                    changed['runs'][1]['returncode'] = 9
                elif mutation == 'config':
                    changed['configuration']['samples'] = 2
                else:
                    changed['runs'][0]['command'][-1] = '999'
                (out / 'campaign.json').write_text(json.dumps(changed))
                with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                    bench.recompute(out)
            (out / 'campaign.json').write_text(original)
            changed_rows = [row(fixture='changed'), row('vector', fixture='changed')]
            (out / 'lvl1-fair-gluing-process1.stdout').write_text('\n'.join(json.dumps(r) for r in changed_rows))
            with self.assertRaisesRegex(ValueError, 'groups changed'):
                bench.recompute(out)

    def test_automatic_comparisons_do_not_cross_frames(self):
        rows = [row(), row('vector'), row('sqisign', frame='generic'),
                row('vector', frame='generic'), row('vector2', frame='layout'),
                row('vector4', frame='layout'), row('vector8', frame='layout')]
        parsed = bench.parse_records('\n'.join(json.dumps(r) for r in rows),
                                     level=1, case='fair-gluing', samples=1,
                                     reps=2, pairs=None)
        result = bench.summarize([parsed], None)
        self.assertEqual({(r['frame'], r['numerator'], r['denominator']) for r in result},
                         {('kernel', 'asm', 'vector'), ('generic', 'sqisign', 'vector'),
                          ('layout', 'vector2', 'vector4'), ('layout', 'vector2', 'vector8')})
        with self.assertRaises(ValueError):
            bench.parse_records(json.dumps(row('vector')), level=1, case='fair-gluing',
                                samples=1, reps=2, pairs=None)

    def test_suite_microcase_and_direct_equal_eight_layout(self):
        records = []
        for width, ticks in ((4, 60), (8, 30)):
            records.extend([row('vector2', case=f'generic-equal8-2x-vs-{width}x', outputs=8, ticks=120),
                            row(f'vector{width}', case=f'generic-equal8-2x-vs-{width}x', outputs=8, ticks=ticks)])
        parsed = bench.parse_records('\n'.join(json.dumps(r) for r in records),
                                     level=1, case='fair-generic', samples=1,
                                     reps=2, pairs=None)
        results = bench.layout_summaries([parsed])
        self.assertEqual([r['ratio_of_medians'] for r in results], [2, 4])
        self.assertEqual([r['median_paired_ratio'] for r in results], [2, 4])
        self.assertTrue(all(r['outputs'] == 8 for r in results))
        broken = [dict(r, order='BA') if r['backend'] == 'vector4' else r for r in records]
        with self.assertRaises(ValueError):
            bench.parse_records('\n'.join(json.dumps(r) for r in broken),
                                level=1, case='fair-generic', samples=1, reps=2, pairs=None)
        legacy = [row('vector', case=f'generic-eval-{width}x', outputs=8) for width in (2, 4, 8)]
        self.assertEqual(bench.layout_summaries([legacy]), [])

    def test_compiler_provenance_accepts_string_cache(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'CMakeCache.txt').write_text('CMAKE_C_COMPILER:STRING=/usr/bin/gcc\n')
            def fake_capture(command, cwd=None):
                return dict(command=command, returncode=0, stdout='', stderr='')
            with patch.object(bench, 'capture', side_effect=fake_capture):
                result = bench.provenance(root, root, [])
            self.assertEqual(result['compiler_versions'][0]['command'], ['/usr/bin/gcc', '--version'])

    def test_explicit_layout_comparison(self):
        rows = [row('vector2'), row('vector4', ticks=25)]
        parsed = bench.parse_records('\n'.join(json.dumps(r) for r in rows),
                                     level=1, case='fair-gluing', samples=1,
                                     reps=2, pairs=[('vector2', 'vector4')])
        self.assertEqual(bench.summarize([parsed], [('vector2', 'vector4')])[0]['ratio_of_medians'], 4)

    def test_failed_process_preserves_logs_without_summary(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            binary = root / 'hd-bench_poke_lvl1'
            binary.write_text('#!/bin/sh\necho broken\necho failure >&2\nexit 9\n')
            binary.chmod(0o755)
            out = root / 'results'
            with patch.object(bench, 'provenance', return_value={}):
                rc = bench.main(['--build-dir', str(root), '--output', str(out),
                                 '--levels', '1', '--cases', 'fair-gluing',
                                 '--processes', '1'])
            self.assertEqual(rc, 1)
            self.assertFalse((out / 'summary.json').exists())
            self.assertEqual((out / 'lvl1-fair-gluing-process0.stderr').read_text(), 'failure\n')
            self.assertEqual(json.loads((out / 'campaign.json').read_text())['status'], 'failed')


if __name__ == '__main__':
    unittest.main()
