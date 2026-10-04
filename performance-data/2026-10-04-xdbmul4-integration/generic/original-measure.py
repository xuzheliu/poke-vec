import subprocess,json,time,datetime
from pathlib import Path
out=Path('performance-data/2026-10-04-xdbmul4-integration')
records=[]
for run in range(5):
 for lvl in (1,3,5):
  for kind in ('curve','profile'):
   cmd=['setarch','x86_64','-R','taskset','-c','7',str((out/'bin'/f'{kind}-{lvl}').resolve())]
   cmd+=['--case','xdbmul','20','5'] if kind=='curve' else ['20']
   started=time.monotonic(); p=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   log=f'{kind}-{lvl}-{run}.log'; (out/log).write_text(p.stdout)
   records.append({'level':lvl,'kind':kind,'run':run,'command':cmd,'log':log,'returncode':p.returncode,'seconds':time.monotonic()-started})
   (out/'records.json').write_text(json.dumps(records,indent=2)+'\n')
   print(kind,lvl,run,p.returncode,flush=True)
   if p.returncode: raise SystemExit(p.stdout)
