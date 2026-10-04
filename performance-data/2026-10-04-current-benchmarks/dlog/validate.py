"""Independently check dlog raw logs, fingerprints and document cells."""
from pathlib import Path
import hashlib, json, re, statistics

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
records = json.loads((OUT / 'records.json').read_text())
summary = json.loads((OUT / 'summary.json').read_text())
env = json.loads((OUT / 'environment.json').read_text())
end = json.loads((OUT / 'end-audit.json').read_text())
assert len(records) == end['invocations'] == 15
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert end['sources_unchanged'] and end['binaries_unchanged']
assert all(sha(ROOT / p) == h for p, h in env['source_hashes'].items())
assert all(sha(Path(p)) == h for p, h in env['binary_hashes'].items())
assert all(end['controls_after'][k] == v for k, v in env['controls_before'].items() if not k.endswith('scaling_cur_freq'))
assert '0 tests failed out of 3' in (OUT / 'correctness.log').read_text()
checks = 0
for level in (1, 3, 5):
    runs = [r for r in records if r['level'] == level]
    assert len(runs) == 5 and {r['run'] for r in runs} == set(range(5))
    values = {}
    for r in runs:
        assert r['returncode'] == 0
        assert r['command'][-4:] == ['--case', 'dlog', '21', '10']
        assert r['command'][:6] == ['setarch', 'x86_64', '-R', 'taskset', '-c', '7']
        s = (OUT / r['log']).read_text()
        assert 'outer=21 inner=10' in s
        assert 'CURVE_BENCH_STATUS=PASS' in s
        assert all(f'ec_dlog_weil_{order} correctness: PASS' in s for order in ('5', '35'))
        parsed = {}
        for line in s.splitlines():
            if 'checksum=' not in line or 'median=' not in line:
                continue
            name = line.split()[0]
            fields = dict(re.findall(r'(\w+)=\s*([^\s]+)', line))
            parsed[name] = fields
            values.setdefault(name, []).append((float(fields['median']), float(fields['avg'])))
        assert len(parsed) == 8
        for order in ('5', '35'):
            assert parsed[f'ref_ec_dlog_weil_{order}']['checksum'] == parsed[f'opt_ec_dlog_weil_{order}_pairing_parallel']['checksum']
    for name, vs in values.items():
        d = summary[str(level)][name]
        assert abs(d['median']-statistics.median(v[0] for v in vs)) < 1e-6
        assert abs(d['average']-statistics.mean(v[1] for v in vs)) < 1e-6
        assert d['round_median_min'] == min(v[0] for v in vs)
        assert d['round_median_max'] == max(v[0] for v in vs)
        checks += 4
text = (OUT.parent / 'performance.md').read_text()
section = text.split('### ec_dlog_weil 完整调用\n')[1].split('### ')[0]
rows = [line for line in section.splitlines() if line.startswith(('| I |', '| III |', '| V |'))]
assert len(rows) == 6
for row, (level, label, order) in zip(rows, [(n, label, order) for n, label in ((1, 'I'), (3, 'III'), (5, 'V')) for order in ('5', '35')]):
    d = summary[str(level)]
    a = d[f'ref_ec_dlog_weil_{order}']['median']
    b = d[f'opt_ec_dlog_weil_{order}_pairing_parallel']['median']
    cells = [c.strip() for c in row.strip('|').split('|')]
    assert cells == [label, f'ec_dlog_weil_{order}', f'{a:,.2f}', f'{b:,.2f}', f'{a/b:.2f}×']
    checks += 3
result = dict(status='PASS', invocations=15, raw_logs_checked=15, numeric_checks=checks,
              document_rows=6, correctness_tests=3, source_hashes='PASS', binary_hashes='PASS',
              checksums='PASS', unit='TSC ticks', interface='ordinary, non-_51')
(OUT / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
print('PASS:', checks, 'numeric checks, all 15 fresh logs, 6 document rows and source/binary hashes')
