import subprocess,json,time
from pathlib import Path
out=Path(__file__).resolve().parent
records=[]
for run in range(5):
 for lvl in (1,3,5):
  jobs=[('curve',None,f'curve-{lvl}',['--case','xdbmul','20','5'])]
  for tag in (('before','after') if run%2==0 else ('after','before')):
   jobs.append(('paired-profile',tag,f'profile-before-{lvl}' if tag=='before' else f'profile-{lvl}',['20']))
  for kind,tag,binary,args in jobs:
   cmd=['setarch','x86_64','-R','taskset','-c','7',str(out/'bin'/binary)]+args
   started=time.monotonic(); p=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   log=f'curve-{lvl}-{run}.log' if kind=='curve' else f'paired-{tag}-{lvl}-{run}.log'
   (out/log).write_text(p.stdout)
   records.append({'level':lvl,'kind':kind,'tag':tag,'run':run,'command':cmd,'log':log,'returncode':p.returncode,'seconds':time.monotonic()-started})
   (out/'records.json').write_text(json.dumps(records,indent=2)+'\n')
   print(log,p.returncode,flush=True)
   if p.returncode: raise SystemExit(p.stdout)
