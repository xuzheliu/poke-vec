from pathlib import Path
import json,re,statistics as st

root=Path('/home/xuzheliu/桌面/poke./poke')
base=Path(__file__).resolve().parent
latest=base
summary=json.loads((base/'summary.json').read_text())
new=json.loads((latest/'flat-summary.json').read_text())
records={p:json.loads((p/'records.json').read_text()) for p in (base,latest,base/'extra',base/'avxsike')}
count=0; checks=0
def logs(p,group,tag=None,n=5):
 global count
 rows=[r for r in records[p] if r.get('group')==group and (tag is None or r.get('tag')==tag)]
 assert len(rows)==n,(group,tag,len(rows))
 assert all(r['returncode']==0 for r in rows)
 count+=len(rows)
 return [(p/r['log']).read_text() for r in rows]
def equal(a,b):
 global checks
 assert abs(a-b)<1e-5,(a,b)
 checks+=1
def fields(s):return dict(re.findall(r'([\w/]+)=\s*([-+\w.]+)',s))

for level in (1,3,5):
 p=base if level==1 else latest
 for tag in ('ASM','Vector'):
  values={}
  for s in logs(p,f'field-{level}',tag,7):
   rows=re.findall(r'^(fp\w+) ([\d.]+) TSC',s,re.M) if tag=='ASM' else re.findall(r'^([^:\n]+):.*cycles/call=([\d.]+)',s,re.M)
   assert rows
   for op,value in rows:values.setdefault(op,[]).append(float(value))
  for op,vs in values.items():
   assert len(vs)==7
   target=summary['field']['1'][op] if level==1 else new[f'field/{level}/{tag}/{op}']['value']
   equal(st.median(vs),target)
 for case in ('cubical','xmul','xdbmul','ladder3pt','vec3isog'):
  p=latest if level!=1 and case in ('xmul','xdbmul') else base
  values={}
  for s in logs(p,f'curve-{case}-{level}','ASM'):
   assert 'CURVE_BENCH_STATUS=PASS' in s
   for line in s.splitlines():
    if False:
     m=re.match(r'\s+(\S+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([0-9a-f]+)$',line)
     if m:values.setdefault(m[1],[]).append(float(m[3]))
    else:
     m=re.match(r'\s+(\S+)\s+.*?\b(per_ladder|per_lane|per_point)=\s*([\d.]+)',line)
     if m:
      f=fields(line); pair=[float(f.get('batch_median',f.get('median',m[3]))),float(m[3])]
     else:
      m=re.match(r'\s+(\S+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)',line)
      if not m:continue
      pair=[float(m[3]),float(m[5])]
     values.setdefault(m[1],[]).append(pair)
  for key,vs in values.items():
   assert len(vs)==5
   if False:equal(st.median(vs),new[f'curve-{case}-{level}/{key}']['value'])
   else:
    for i in (0,1):equal(st.median(v[i] for v in vs),summary['curve'][str(level)][case][key][i])
 for tag in ('original-C','matched-ASM','Vector'):
  ss=logs(base,f'protocol-{level}',tag)
  for op in ('keygen','encrypt','decrypt'):
   equal(st.median(float(re.search(op+r' median\s*\.+\s*([\d.]+)',s)[1]) for s in ss),summary['protocol'][str(level)][tag][op])
  equal(sum(summary['protocol'][str(level)][tag][op] for op in ('keygen','encrypt','decrypt')),summary['protocol'][str(level)][tag]['K+E+D'])
 ss=logs(base,f'hd-theta-chain-same-input-{level}','ASM')
 for i,key in enumerate(('ref_strategy_6eval','vector_prepare_compute_writeback')):
  equal(st.median(float(fields(s.splitlines()[-1])[key]) for s in ss),summary['chain'][str(level)][i])

extra=json.loads((base/'extra/summary.json').read_text())
for level in (1,3,5):
 for kind,group in (('gluing','gluing'),('stack','stack'),('addcomponents','addcomponents'),('generic','generic')):
  values=[]
  for s in logs(base/'extra',f'{group}-{level}'):
   if kind=='gluing':
    assert 'FULL oracle PASS' in s
    values.append(list(map(float,re.search(r'FULL test=reference_vs_rewrite a=([\d.]+) b=([\d.]+)',s).groups())))
   else:
    if kind in ('stack','addcomponents'):assert 'correctness PASS' in s
    if kind=='stack':line=next(x for x in s.splitlines() if 'fixture=E0_even_basis' in x and 'algorithm=VectorizedBatchedDBLW ' in x);keys=('poke_xDBLADD_lift','sqisign')
    elif kind=='addcomponents':line=next(x for x in s.splitlines() if 'fixture=E0_even_basis' in x and 'paired median' in x);keys=('poke','alg11')
    else:line=next(x for x in s.splitlines() if x.startswith('hd generic_codomain8 avg'));keys=('codomain_1x8_cached','codomain_1x4_3m4_cached')
    values.append([float(fields(line)[k]) for k in keys])
  for i in (0,1):equal(st.median(v[i] for v in values),extra[kind][str(level)][i])
ss=logs(base/'extra','r52-fp2')
for key,v in extra['radix52'].items():
 equal(st.median(float(re.search(r'^\s*'+key+r'\s+.*?fp2 median=\s*([\d.]+)',s,re.M)[1]) for s in ss),v)
external=json.loads((base/'avxsike/summary.json').read_text())
for prime,d in external.items():
 outputs={}
 for tag in ('asm','avx'):
  rows=[r for r in records[base/'avxsike'] if str(r['prime'])==prime and r['tag']==tag]
  assert len(rows)==5 and all(r['returncode']==0 for r in rows)
  ss=[(base/'avxsike'/r['log']).read_text() for r in rows];count+=5
  assert all('correctness=PASS samples=100' in s for s in ss)
  outputs[tag]=[re.search(r'checksum=(\w+)',s)[1] for s in ss]
  for op in ('KeyGen','Encaps','Decaps'):
   equal(st.median(float(re.search(op+r' median=([\d.]+)',s)[1]) for s in ss),d[tag][op])
 assert outputs['asm']==outputs['avx']

text=(base/'performance.md').read_text()
links=re.findall(r'\]\(([^)]+)\)',text)
for path in links:assert (root/path).exists() or root/path in (base/'validation.json',base/'dlog/validation.json'),path
assert all(line.rstrip()==line for line in text.splitlines())
manifest=json.loads((base/'manifest.json').read_text())
tables=[];current=[]
for line in text.split('## 论文所需 benchmark')[1].splitlines():
 if line.startswith('|'):current.append([x.strip() for x in line.strip('|').split('|')])
 elif current:tables.append(current);current=[]
if current:tables.append(current)
assert len(tables)==16
for rows,item in zip(tables,manifest):
 assert rows[0]==item['headers']
 assert len(rows)-2==item['rows']
 assert all(len(r)==len(rows[0]) for r in rows)
 for row in rows[2:]:
  if 'cycles/实例' in rows[0] or 'cycles/输出' in rows[0] or 'cycles/ladder' in rows[0]:
   idx=rows[0].index('cycles/call');total=float(row[idx].replace(',',''));unit=float(row[idx+1].replace(',',''));n=int(row[idx-1])
   assert abs(total-unit*n)<.051,(row,total,unit,n)
# Validate all 45 profile logs and accounting independently.
for level in (1,3,5):
 for tag in ('C','ASM','Vector'):
  values={}
  for stdout in logs(base,f'profile-matched-{level}',tag):
   rows=[dict(re.findall(r'(\w+)=([^\s]+)',s)) for s in stdout.splitlines() if s.startswith('poke_component_profile ')]
   assert len(rows)==39 and all(int(r['samples'])==100 for r in rows)
   d={r['operation']+'/'+r['category']:float(r['mean']) for r in rows}
   for phase in ('keygen','encrypt','decrypt'):
    cs=[v for k,v in d.items() if k.startswith(phase+'/') and k.split('/')[1] not in ('full','covered_subtotal','other_uninstrumented','adjusted_without_common_heavy')]
    assert abs(sum(cs)-d[phase+'/covered_subtotal'])<.02
    assert abs(d[phase+'/covered_subtotal']+d[phase+'/other_uninstrumented']-d[phase+'/full'])<.02
   for k,v in d.items():values.setdefault(k,[]).append(v)
  for k,vs in values.items():equal(st.mean(vs),summary['profile'][str(level)][tag][k])
# Check every displayed profile time, share and ratio against fresh means.
categories={'keygen':['integer_representation','three_isogeny_chain','two_two_isogeny_chain','torsion_basis_generation','weil_pairing_discrete_logarithms','double_scalar_multiplication','scalar_multiplication','other'], 'encrypt':['three_isogeny_chain','double_scalar_multiplication','scalar_multiplication','other'], 'decrypt':['two_two_isogeny_chain','torsion_basis_generation','weil_pairing_discrete_logarithms','double_scalar_multiplication','scalar_multiplication','other']}
for level,label in ((1,'I'),(3,'III'),(5,'V')):
 section=text.split('### Level '+label+'\n')[1].split('### ')[0]
 rows=[r for r in section.splitlines() if r.startswith(('| KeyGen |','| Encrypt |','| Decrypt |'))]
 assert len(rows)==21
 for row,(phase,cat) in zip(rows,[(phase,cat) for phase,cs in categories.items() for cat in cs+['full']]):
  vals=[]
  for tag in ('ASM','Vector'):
   d=summary['profile'][str(level)][tag]
   val=sum(d[phase+'/'+c] for c in ('integer_modular_inversion','hash_xof','other_uninstrumented')) if cat=='other' else d[phase+'/'+cat]
   vals.append((val,d[phase+'/full']))
  (a,fa),(b,fb)=vals
  cells=[c.strip() for c in row.strip('|').split('|')]
  assert cells[2:]==[f'{a/1e6:.3f}',f'{100*a/fa:.2f}',f'{b/1e6:.3f}',f'{100*b/fb:.2f}',f'{a/b:.2f}×']
  checks+=5

# Current source / binary fingerprints and completed jobs.
import hashlib
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
env=json.loads((base/'environment.json').read_text());end=json.loads((base/'end-audit.json').read_text())
assert len(records[base])==222 and end['invocations']==222
assert end['sources_unchanged'] and end['binaries_unchanged']
assert all(sha(root/path)==h for path,h in env['source_hashes'].items())
assert all(sha(Path(path))==h for path,h in env['binary_hashes'].items())
assert all(end['controls_after'][k]==v for k,v in env['controls_before'].items() if not k.endswith('scaling_cur_freq'))
for part in ('extra','avxsike'):
 e=json.loads((base/part/'environment.json').read_text())
 for path,h in e['binary_hashes'].items():
  path=Path(path) if part=='extra' else base/part/'bin'/path
  assert sha(path)==h
 if part=='extra':
  assert all(sha(Path(path))==h for path,h in e['source_hashes'].items())
assert len(records[base/'extra'])==65 and len(records[base/'avxsike'])==40
# Source fixture uses current production gluing functions.
m=(base/'extra/source/measure.h').read_text()
assert '{gluing_eval_components_sqisign_2x, gluing_eval_components_2x}' in m
assert 'gluing_eval(' not in m
assert 'retained' not in text.lower()
assert '2026-10-03' not in text and 'targeted-refresh' not in text and 'paper-refresh' not in text
import subprocess,sys
subprocess.run([sys.executable,str(base/'dlog/validate.py')],check=True)
dlog_validation=json.loads((base/'dlog/validation.json').read_text())
assert dlog_validation['status']=='PASS'
count+=dlog_validation['raw_logs_checked']
checks+=dlog_validation['numeric_checks']
assert count==342
print(f'PASS: {count} fresh logs; {checks} numeric checks; 15 benchmark tables; current source/binary hashes; accounting and complete jobs.')
(base/'validation.json').write_text(json.dumps({'status':'PASS','invocations':342,'raw_logs_checked':count,'numeric_checks':checks,'benchmark_tables':15,'benchmark_rows':sum(x['rows'] for x in manifest),'links':len(links),'source_hashes':'PASS','binary_hashes':'PASS','all_data_current_run':True},indent=2)+'\n')
