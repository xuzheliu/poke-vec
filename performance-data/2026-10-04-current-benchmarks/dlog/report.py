"""Summarize only the newly measured complete dlog invocations."""
from pathlib import Path
import json, re, statistics

OUT = Path(__file__).resolve().parent
records = json.loads((OUT / 'records.json').read_text())
assert len(records) == 15 and all(r['returncode'] == 0 for r in records)
summary, samples = {}, {}
for level in (1, 3, 5):
    runs = sorted((r for r in records if r['level'] == level), key=lambda r: r['run'])
    assert [r['run'] for r in runs] == list(range(5))
    values = {}
    for r in runs:
        s = (OUT / r['log']).read_text()
        assert 'CURVE_BENCH_STATUS=PASS' in s
        assert 'outer=21 inner=10' in s
        assert 'ec_dlog_weil_5 correctness: PASS' in s
        assert 'ec_dlog_weil_35 correctness: PASS' in s
        rows = {m[1]: dict(median=float(m[2]), average=float(m[3]), checksum=m[4])
                for m in re.finditer(r'^\s+(\S+)\s+median=\s*([\d.]+) avg=\s*([\d.]+)(?: speedup=\s*[\d.]+x)? checksum=(\w+)$', s, re.M)}
        assert len(rows) == 8, (r['log'], rows)
        for order in ('5', '35'):
            assert rows[f'ref_ec_dlog_weil_{order}']['checksum'] == rows[f'opt_ec_dlog_weil_{order}_pairing_parallel']['checksum']
        for name, row in rows.items():
            values.setdefault(name, []).append(row)
    samples[str(level)] = values
    summary[str(level)] = {
        name: dict(median=statistics.median(v['median'] for v in vs),
                   average=statistics.mean(v['average'] for v in vs),
                   round_median_min=min(v['median'] for v in vs),
                   round_median_max=max(v['median'] for v in vs))
        for name, vs in values.items()}
for name, data in [('summary.json', summary), ('samples.json', samples)]:
    (OUT / name).write_text(json.dumps(data, indent=2) + '\n')
print('Parsed 15 fresh dlog logs and matching scalar/vector outputs')
