import ast, contextlib, io, json, re, statistics
from pathlib import Path
root = Path(__file__).resolve().parents[1]
base = root / 'performance-data'
results = {}
class Offline(ast.NodeTransformer):
    # Retain numerical/log/document assertions. Live fingerprints are tied to
    # the original snapshot and are recorded separately in environment.json.
    def visit_Assert(self, node):
        if 'sha(' in ast.unparse(node): return None
        return self.generic_visit(node)
    def visit_If(self, node):
        self.generic_visit(node)
        if not node.body: node.body = [ast.Pass()]
        return node
    def visit_For(self, node):
        if "env['source_hashes']" in ast.unparse(node.iter) or "env['binary_hashes']" in ast.unparse(node.iter):
            return None
        self.generic_visit(node)
        if not node.body: node.body = [ast.Pass()]
        return node
    def visit_Expr(self, node):
        s = ast.unparse(node)
        if '.write_text(' in s or s.startswith('print('): return None
        if s.startswith('subprocess.run('): return None
        if 'require(hashlib.sha256' in s and "'after.patch'" not in s: return None
        return self.generic_visit(node)

def run(rel):
    p = base / rel
    tree = Offline().visit(ast.parse(p.read_text()))
    ast.fix_missing_locations(tree)
    scope = {'__file__': str(p), '__name__': '__main__'}
    exec(compile(tree, str(p), 'exec'), scope)
    return scope

s = run('2026-10-04-current-benchmarks/dlog/validate.py')
results['dlog'] = {'raw_logs': len(s['records']), 'numeric_checks': s['checks']}
s = run('2026-10-04-current-benchmarks/validate.py')
results['current_benchmarks'] = {'raw_logs': s['count'], 'numeric_checks': s['checks']}
s = run('2026-10-04-xdbmul4-integration/validate.py')
results['xdbmul4'] = {'raw_logs': len(s['records']), 'checks': s['checks']}
d = base / '2026-10-04-xmul8'
summary = json.loads((d/'summary.json').read_text())
checks = 0
for level, tags in summary.items():
    for tag, cases in tags.items():
        raw = {}
        for n in range(5):
            text = (d/f'{tag}-{level}-{n}.log').read_text()
            assert 'CURVE_BENCH_STATUS=PASS' in text
            for line in text.splitlines():
                rows = line.split()
                if rows and rows[0] in cases:
                    raw.setdefault(rows[0], []).append(float(rows[2]))
        for name, values in raw.items():
            case = cases[name]
            assert case['samples'] == values
            assert case['median'] == statistics.median(values)
            lanes = int(name.split('_')[1].split('x')[0])
            assert case['per_instance'] == case['median']/lanes
            checks += 3
        assert set(raw) == set(cases)
text = (root/'performance.md').read_text()
section = text.split('## 2026-10-04：III/V 真八路 xMUL 接入')[1]
rows = [line for line in section.splitlines() if line.startswith(('| III |', '| V |'))]
assert len(rows) == 2
for row, level in zip(rows, ('3','5')):
    cells = [x.strip() for x in row.strip('|').split('|')]
    eight = summary[level]['after']['xMUL_8x1x1x1w']['per_instance']
    two = summary[level]['after']['xMUL_2x4x1x1w']['per_instance']
    assert float(cells[1].replace(',', '')) == eight
    assert float(cells[2].replace(',', '')) == two
    assert abs(float(cells[3].strip('%'))-(1-eight/two)*100) < .005
    checks += 3
results['xmul8'] = {'raw_logs':20, 'numeric_checks': checks}
manifest = json.loads((base/'submission-manifest.json').read_text())['files']
import hashlib
for rel, item in manifest.items():
    path = root/rel
    assert path.stat().st_size == item['bytes'], rel
    assert hashlib.sha256(path.read_bytes()).hexdigest() == item['sha256'], rel
links = 0
for doc in (root/'performance.md', base/'submission-README.md'):
    for target in re.findall(r'\]\(([^)]+)\)', doc.read_text()):
        if target.startswith(('http:', 'https:', '#')): continue
        path = (doc.parent/target.split('#')[0]).resolve()
        rel = str(path.relative_to(root))
        assert path.exists(), (doc, target)
        assert not rel.startswith('performance-data/') or rel in manifest or path.name in ('submission-manifest.json', 'submission-validation.json'), rel
        links += 1
results['package'] = {'file_hashes': len(manifest), 'document_links': links}
(base/'submission-validation.json').write_text(json.dumps({'status':'PASS', 'scope':'Archived numerical/log/document assertions plus package hashes and root document links. Historical live-source/binary checks are not rerun against a later checkout.', 'results':results},indent=2)+'\n')
print(json.dumps(results))
