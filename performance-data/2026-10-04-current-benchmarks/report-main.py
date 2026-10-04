"""Parse fresh logs and refresh manuscript table cells with a provenance manifest."""
from pathlib import Path
import json,re,statistics as st,shutil
O=Path(__file__).resolve().parent
P=O/'paper-updated'

R=json.loads((O/'records.json').read_text())
ops=['keygen','encrypt','decrypt']; levels=[1,3,5]
def logs(g,t,count=5):
 r=[x for x in R if x['group']==g and x['tag']==t]
 assert len(r)==count and all(x['returncode']==0 for x in r),(g,t,len(r))
 return [(O/x['log']).read_text() for x in sorted(r,key=lambda x:x['run'])]
def fields(s):return dict(re.findall(r'([\w/]+)=\s*([-+\w.]+)',s))
f={};c={};h={};p={};prof={};raw={}
for n in levels:
 f[n]={}
 for op in ['fp_mul','fp_sqr','fp2_mul','fp2_sqr']:
  vals=[float(re.search(r'^'+op+r' ([\d.]+) TSC',s,re.M)[1]) for s in logs(f'field-{n}','ASM',7)]
  f[n][op]=st.median(vals);raw[f'field/{n}/{op}']=vals
 v={}
 for s in logs(f'field-{n}','Vector',7):
  for line in s.splitlines():
   m=re.match(r'([^:]+):.*cycles/call=([\d.]+).*cycles/Fp2?=([\d.]+)',line)
   if m:v.setdefault(m[1],[]).append(float(m[2]))
 for k,vals in v.items():
  assert len(vals)==7
  f[n][k]=st.median(vals);raw[f'field/{n}/{k}']=vals
 c[n]={}
 for case in ['cubical','xmul','xdbmul','ladder3pt','vec3isog']:
  d={}
  for s in logs(f'curve-{case}-{n}','ASM'):
   assert 'CURVE_BENCH_STATUS=PASS' in s
   for line in s.splitlines():
    m=re.match(r'\s+(\S+)\s+.*?\b(per_ladder|per_lane|per_point)=\s*([\d.]+)',line)
    if m:
     fs=fields(line); val=[float(fs.get('batch_median',fs.get('median',m[3]))),float(m[3])]
    else:
     m=re.match(r'\s+(\S+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)',line)
     if not m:continue
     val=[float(m[3]),float(m[5])]
    d.setdefault(m[1],[]).append(val)
  c[n][case]={k:[st.median(x[i] for x in vs) for i in [0,1]] for k,vs in d.items()}
  raw[f'curve/{n}/{case}']=d
 hs=[fields(s.splitlines()[-1]) for s in logs(f'hd-theta-chain-same-input-{n}','ASM')]
 h[n]=[st.median(float(x[k]) for x in hs) for k in ['ref_strategy_6eval','vector_prepare_compute_writeback']]
 raw[f'chain/{n}']=hs
 p[n]={}
 for tag in ['original-C','matched-ASM','Vector']:
  d={op:[float(re.search(op+r' median\s*\.+\s*([\d.]+)',s)[1]) for s in logs(f'protocol-{n}',tag)] for op in ops}
  raw[f'protocol/{n}/{tag}']=d
  p[n][tag]={op:st.median(v) for op,v in d.items()}
  p[n][tag]['K+E+D']=sum(p[n][tag].values())
 prof[n]={}
 for tag in ['C','ASM','Vector']:
  ds=[]
  for s in logs(f'profile-matched-{n}',tag):
   fs=[fields(l) for l in s.splitlines() if l.startswith('poke_component_profile ')]
   assert len(fs)==39 and all(int(x['samples'])==100 for x in fs)
   d={x['operation']+'/'+x['category']:float(x['mean']) for x in fs}
   for op in ops:assert abs(d[op+'/covered_subtotal']+d[op+'/other_uninstrumented']-d[op+'/full'])<.01
   ds.append(d)
  prof[n][tag]={k:st.mean(d[k] for d in ds) for k in ds[0]}
  raw[f'profile/{n}/{tag}']=ds
summary=dict(field=f,curve=c,chain=h,protocol=p,profile=prof)
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
(O/'samples.json').write_text(json.dumps(raw,indent=2)+'\n')

flat={}
for n,ds in f.items():
 for key,val in ds.items(): flat[f'field/{n}/{"ASM" if key in ("fp_mul","fp_sqr","fp2_mul","fp2_sqr") else "Vector"}/{key}']={'value':val}
for n,cases in c.items():
 for case,ds in cases.items():
  for key,(total,unit) in ds.items():flat[f'curve-{case}-{n}/{key}']={'value':total}
for n,tags in prof.items():
 for tag,ds in tags.items():
  for key,val in ds.items():flat[f'profile/{n}/{tag}/{key}']={'value':val}
(O/'flat-summary.json').write_text(json.dumps(flat,indent=2)+'\n')
print('All fresh main data parsed',len(R),'invocations',flush=True)
