import hashlib,json,math,re,statistics
from pathlib import Path
out=Path(__file__).resolve().parent; root=out.parents[1]
(out/'validation.json').write_text(json.dumps({'status':'RUNNING'})+'\n')
records=json.loads((out/'records.json').read_text()); summary=json.loads((out/'summary.json').read_text()); env=json.loads((out/'environment.json').read_text()); checks=0

def require(condition,message):
 global checks
 checks+=1
 if not condition: raise AssertionError(message)

require(len(records)==45,'expected 15 kernel and 30 paired profile runs')
require(len({r['log'] for r in records})==45,'log names must be unique')
for rec in records:
 require(rec['returncode']==0,rec['log']+' exit code')
 text=(out/rec['log']).read_text(); level=str(rec['level']); data=summary[level]
 require(rec['command'][0:6]==['setarch','x86_64','-R','taskset','-c','7'],'affinity/ASLR command')
 if rec['kind']=='curve':
  require('CURVE_BENCH_STATUS=PASS' in text,'kernel oracle gate')
  require('bits='+str({1:128,3:192,5:256}[int(level)]) in text,'kernel width')
  for line in text.splitlines():
   row=line.split()
   if len(row)!=8 or row[0] not in data['kernels']:continue
   case=data['kernels'][row[0]]; med=float(row[2]); count=int(row[1])
   require(case['run_medians'][rec['run']]==med,'raw median')
   require(case['lanes']==count,'lane count')
   require(abs(float(row[4])-med/count)<=.01,'raw per-output arithmetic')
   require(case['checksums'][rec['run']]==row[7],'checksum retention')
 else:
  raw={}
  for line in text.splitlines():
   if not line.startswith('poke_component_profile '): continue
   row=dict(x.split('=',1) for x in line.split()[1:]); key=row['operation']+'/'+row['category']; raw[key]=float(row['mean'])
   value=data['profiles'][rec['tag']][key]
   require(int(row['samples'])==20,'profile sample count')
   require(value['run_means'][rec['run']]==raw[key],'profile raw means')
   require(value['calls']==float(row['calls']),'profile call counts')
  require(len(raw)==39,'three operations with thirteen categories')
  for operation in ('keygen','encrypt','decrypt'):
   # covered_subtotal excludes residual Other; use all nine source stages once.
   categories=('integer_representation','three_isogeny_chain','two_two_isogeny_chain',
     'torsion_basis_generation','weil_pairing_discrete_logarithms','double_scalar_multiplication',
     'scalar_multiplication','integer_modular_inversion','hash_xof')
   covered=sum(raw[operation+'/'+key] for key in categories)
   require(abs(covered-raw[operation+'/covered_subtotal'])<.02,'covered sum')
   require(abs(covered+raw[operation+'/other_uninstrumented']-raw[operation+'/full'])<.02,'full closure')
  require(data['profiles'][rec['tag']]['keygen/double_scalar_multiplication']['calls']==6,'six KeyGen scopes')

for level,d in summary.items():
 for case,k in d['kernels'].items():
  require(len(k['run_medians'])==5,'five kernel rounds')
  require(statistics.median(k['run_medians'])==k['median_total'],'summary kernel median')
  require(k['median_per_point']==k['median_total']/k['lanes'],'summary per-output')
  require(len(set(k['checksums']))==1,'deterministic fixture raw outputs')
 for tag,groups in d['profiles'].items():
  for category,p in groups.items():
   require(p['samples']==100,'five profile rounds')
   require(math.isclose(statistics.mean(p['run_means']),p['mean'],abs_tol=.001),'aggregate mean')
 for key in ('xDBLMUL_4x2x1x1w','xDBLMUL_6x_2+2+2','xDBLMUL_6x_4+2'): require(key in d['kernels'],'new benchmark cases')

for rel,sha in env['source_hashes'].items():require(hashlib.sha256((root/rel).read_bytes()).hexdigest()==sha,'current source fingerprint '+rel)
for rel,sha in env['binary_hashes'].items():require(hashlib.sha256((root/rel).read_bytes()).hexdigest()==sha,'binary fingerprint '+rel)
require(hashlib.sha256((out/'after.patch').read_bytes()).hexdigest()==env['git_diff_sha256'],'reproducible after patch')
require('100% tests passed, 0 tests failed out of 62' in (out/'all-tests.log').read_text(),'full CTest gate')
audit=json.loads((out/'routing-audit.json').read_text())
require(len({x['endomorphism_sha256'] for x in audit.values()})==1,'same six-result function')
require(len({tuple(x['double_scalar_calls']) for x in audit.values()})==1,'same complete double-scalar routing')
for back,info in audit.items():
 s=(root/f'src/poke/{back}/pokex/poke.c').read_text(); a=s.index('static int\nendomorphism_apply_basis('); b=s.index('\nint ibz_random_matrix',a)
 require(hashlib.sha256(s[a:b].encode()).hexdigest()==info['endomorphism_sha256'],'live routing fingerprint')

performance=(root/'performance.md').read_text(); section=performance[performance.index('## xDBLMUL 四路内核集成后'):]
for lvl,label in ((1,'I'),(3,'III'),(5,'V')):
 d=summary[str(lvl)]; k=d['kernels']; a=k['xDBLMUL_6x_2+2+2']['median_total']; b=k['xDBLMUL_6x_4+2']['median_total']; four=k['xDBLMUL_4x2x1x1w']['median_total']
 require(f'| {label} | {four:,.2f} | {a:,.2f} | {b:,.2f} | {a/b:.3f}× |' in section,'displayed kernel row')
 p=d['profiles']; before=p['before']['keygen/double_scalar_multiplication']['mean']; after=p['after']['keygen/double_scalar_multiplication']['mean']; total=p['after']['keygen/full']['mean']
 require(f'| {label} | {before/1e6:.3f} | {after/1e6:.3f} | {(1-after/before)*100:.2f}% | {total/1e6:.3f} |' in section,'displayed production row')
for doc in (out/'README.md',out/'results.md',root/'performance.md'):
 for target in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
  if target.startswith(('https://','http://','#')):continue
  require((doc.parent/target.split('#')[0]).exists(),'local link '+target)
(out/'validation.json').write_text(json.dumps({'status':'PASS','checks':checks,'measurement_invocations':45,'ctest':'62/62','table_rows':6,'source_fingerprints':len(env['source_hashes']),'notes':'range proofs are documented separately; executed oracle/range/alias checks and six-result production routing passed'},indent=2)+'\n')
print('PASS',checks,'checks')
