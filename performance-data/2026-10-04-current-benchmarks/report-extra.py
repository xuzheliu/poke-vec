from pathlib import Path
import re,json,statistics as st,math
O=Path(__file__).resolve().parent;E=O/'extra';P=O/'paper-updated';levels=[1,3,5]
f=json.loads((O/'summary.json').read_text())['field'];rows=json.loads((E/'records.json').read_text())
def logs(g):
 rs=[x for x in rows if x['group']==g];assert len(rs)==5 and all(x['returncode']==0 for x in rs)
 return [(E/x['log']).read_text() for x in rs]
def fields(s):return dict(re.findall(r'([\w/]+)=\s*([-+\w.]+)',s))
glu={};stack={};add={};generic={};samples={}
for n in levels:
 d=[]
 for s in logs(f'gluing-{n}'):
  assert 'FULL oracle PASS' in s
  m=re.search(r'FULL test=reference_vs_rewrite a=([\d.]+) b=([\d.]+)',s);d.append(list(map(float,m.groups())))
 glu[n]=[st.median(x[i] for x in d) for i in [0,1]]
 samples[f'gluing/{n}']=d
 d=[]
 for s in logs(f'stack-{n}'):
  assert 'correctness PASS' in s
  line=next(x for x in s.splitlines() if 'fixture=E0_even_basis' in x and 'algorithm=VectorizedBatchedDBLW ' in x)
  x=fields(line);d.append([float(x['poke_xDBLADD_lift']),float(x['sqisign'])])
 stack[n]=[st.median(x[i] for x in d) for i in [0,1]]
 samples[f'stack/{n}']=d
 d=[]
 for s in logs(f'addcomponents-{n}'):
  assert 'correctness PASS' in s
  line=next(x for x in s.splitlines() if 'fixture=E0_even_basis' in x and 'paired median' in x)
  x=fields(line);d.append([float(x['poke']),float(x['alg11'])])
 add[n]=[st.median(x[i] for x in d) for i in [0,1]]
 samples[f'addcomponents/{n}']=d
 d=[]
 for s in logs(f'generic-{n}'):
  line=next(x for x in s.splitlines() if x.startswith('hd generic_codomain8 avg'))
  x=fields(line);d.append([float(x[k]) for k in ['codomain_1x8_cached','codomain_1x4_3m4_cached']])
 generic[n]=[st.median(x[i] for x in d) for i in [0,1]]
 samples[f'generic/{n}']=d
summary=dict(gluing=glu,stack=stack,addcomponents=add,generic=generic)
(E/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')

r52={}
for key in ('fp2_mul_8x1x1w','fp2_sqr_8x1x1w','fp2_mul_4x2x1w'):
 r52[key]=st.median(float(re.search(r'^\s*'+key+r'\s+.*?fp2 median=\s*([\d.]+)',s,re.M)[1]) for s in logs('r52-fp2'))
summary['radix52']=r52
(E/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
(E/'samples.json').write_text(json.dumps(samples,indent=2)+'\n')
print('All fresh extra data parsed',len(rows),'invocations',flush=True)
