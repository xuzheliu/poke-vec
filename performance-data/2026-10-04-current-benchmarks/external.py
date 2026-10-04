from pathlib import Path
import subprocess,json,hashlib,re,statistics as st,time
O=Path(__file__).resolve().parent;E=O/'avxsike'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
hashes={p.name:sha(p) for p in (E/'bin').iterdir()}
(E/'environment.json').write_text(json.dumps(dict(cpu=7,unit='TSC ticks',ASLR='disabled',note='All third-party binaries freshly rebuilt from copied local source. All timing rerun.',binary_hashes=hashes),indent=2)+'\n')
rows=[]
for n in [434,503,610,751]:
 for i in range(5):
  checks=[]
  for tag in ['asm','avx'] if i%2==0 else ['avx','asm']:
   cmd=['setarch','x86_64','-R','taskset','-c','7',str(E/'bin'/f'{tag}-{n}'),'100']
   start=time.monotonic();r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   log=f'run-{tag}-{n}-{i}.txt';(E/log).write_text(r.stdout)
   rows.append(dict(prime=n,tag=tag,run=i,command=cmd,log=log,returncode=r.returncode,seconds=time.monotonic()-start))
   (E/'records.json').write_text(json.dumps(rows,indent=2)+'\n')
   assert r.returncode==0 and 'correctness=PASS' in r.stdout
   checks.append(re.search(r'checksum=(\w+)',r.stdout)[1])
  assert checks[0]==checks[1],(n,i,checks)
 print('AVXSIKE',n,'PASS',flush=True)
assert all(sha(E/'bin'/n)==h for n,h in hashes.items())
data={}
for n in [434,503,610,751]:
 d={tag:{op:st.median(float(re.search(op+r' median=([\d.]+)',(E/r['log']).read_text())[1]) for r in rows if r['prime']==n and r['tag']==tag) for op in ['KeyGen','Encaps','Decaps']} for tag in ['asm','avx']}
 d['speedup']={op:d['asm'][op]/d['avx'][op] for op in ['KeyGen','Encaps','Decaps']}
 d['speedup']['KEM']=sum(d['asm'].values())/sum(d['avx'].values());data[n]=d
(E/'summary.json').write_text(json.dumps(data,indent=2)+'\n')
print('All 40 external invocations and paired checksums passed',flush=True)
