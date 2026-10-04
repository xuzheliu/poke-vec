from pathlib import Path
import json,subprocess,hashlib,datetime
O=Path(__file__).resolve().parent;ROOT=O.parents[1];E=O/'extra'
assert not (E/'records.json').exists()
assert (O/'end-audit.json').exists()
jobs=json.loads((E/'jobs.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
hashes=json.loads((E/'environment.json').read_text())['binary_hashes']
records=[]
for i in range(5):
 for name,path,argv in jobs if i%2==0 else reversed(jobs):
  command=['setarch','x86_64','-R','taskset','-c','7',str(path),*argv]
  start=datetime.datetime.now().astimezone();r=subprocess.run(command,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  log=f'run-{name}-{i}.txt';(E/log).write_text(r.stdout)
  records.append(dict(group=name,run=i,command=command,log=log,returncode=r.returncode,seconds=(datetime.datetime.now().astimezone()-start).total_seconds()))
  (E/'records.json').write_text(json.dumps(records,indent=2)+'\n')
  assert r.returncode==0,(name,r.stdout[-1000:])
 print('Extra round',i+1,'/5',flush=True)
assert all(sha(Path(p))==v for p,v in hashes.items())
(E/'end-audit.json').write_text(json.dumps(dict(binaries_unchanged=True,invocations=len(records)),indent=2)+'\n')
