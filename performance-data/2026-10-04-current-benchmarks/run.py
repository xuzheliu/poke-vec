"""Sequential publication-data refresh; refuses to overwrite any raw log.

Call only after all builds/smoke tests finish. Source/binary fingerprints and
every command are archived. All measurements are from the current build.
"""
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess

OUT=Path(__file__).resolve().parent
ROOT=Path('/home/xuzheliu/桌面/poke./poke')
OLD=OUT
CPU=7

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name,obj): (OUT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
def controls():
    paths=[Path('/sys/devices/system/cpu/cpufreq/boost'),Path('/sys/devices/system/cpu/smt/active'),
           *Path(f'/sys/devices/system/cpu/cpu{CPU}/cpufreq').glob('scaling_*')]
    return {str(p):p.read_text().strip() for p in paths if p.is_file()}

jobs=[]
def group(name,variants,args,runs):
    jobs.append({'group':name,'variants':[(t,str(p)) for t,p in variants], 'args':args,'runs':runs})

for n in [1,3,5]:
    group(f'field-{n}',[(t,OUT/'bin'/f'gf-{t if t != "Vector" else "vector"}-{n}') for t in ['ASM','Vector']],['1000000'],7)
    group(f'hd-theta-chain-same-input-{n}',[('ASM',OUT/'bin'/f'hd-ASM-{n}')],['--case','theta-chain-same-input','200','200'],5)
    for case in ['cubical','ladder3pt','vec3isog']:
        group(f'curve-{case}-{n}',[('ASM',OUT/'bin'/f'curve-ASM-{n}')],['--case',case,'21','10'],5)
    for case in ['xmul','xdbmul']:
        group(f'curve-{case}-{n}',[('ASM',OUT/'native-interface/bin'/f'curve-ASM-{n}')],['--case',case,'21','10'],5)
    variants=[('original-C',OUT/'bin'/f'protocol-original-C-{n}'),('matched-ASM',OUT/'bin'/f'protocol-matched-ASM-{n}'),('Vector',OUT/'bin'/f'protocol-Vector-{n}')]
    group(f'protocol-{n}',variants,['100'],5)
    group(f'profile-matched-{n}',[(t,OUT/'bin'/f'profile-{t}-{n}') for t in ['C','ASM','Vector']],['100'],5)

jobs.sort(key=lambda j: (0 if j['group'].startswith('field-') else 1 if j['group'].startswith('protocol-') else 2))
assert CPU in os.sched_getaffinity(0)
assert 'microsoft' not in platform.release().lower()
paths={p for j in jobs for _,p in j['variants']}
assert all(Path(p).is_file() for p in paths),[p for p in paths if not Path(p).exists()]
assert not (OUT/'records.json').exists()
source_hashes={str(p.relative_to(ROOT)):sha(p) for d in ['src','.cmake','include','scripts'] for p in (ROOT/d).rglob('*') if p.is_file()}
source_hashes['CMakeLists.txt']=sha(ROOT/'CMakeLists.txt')
meta={'started':datetime.datetime.now().astimezone().isoformat(), 'cpu':CPU,
      'unit':'TSC ticks','uname':platform.uname()._asdict(),
      'lscpu':subprocess.check_output(['lscpu'],text=True), 'os_release':Path('/etc/os-release').read_text(), 'compiler':subprocess.check_output(['clang','--version'],text=True),
      'git_head':subprocess.check_output(['git','rev-parse','HEAD'],text=True,cwd=ROOT).strip(),
      'controls_before':controls(), 'source_hashes':source_hashes,
      'binary_hashes':{p:sha(Path(p)) for p in paths}, 'jobs':jobs,
      'ASLR':'disabled for each new measured process using setarch -R',
      'vector_reuse':'Same five Vector protocol samples are used in original and matched comparisons; the vector code is identical.',
      'retained_data':'None. Every measurement in this campaign was rebuilt and remeasured from current source.'}
assert meta['controls_before']['/sys/devices/system/cpu/cpufreq/boost']=='0'
assert meta['controls_before']['/sys/devices/system/cpu/smt/active']=='0'
dump('environment.json',meta)
records=[]
for job in jobs:
    for run in range(job['runs']):
        variants=job['variants'] if run%2==0 else list(reversed(job['variants']))
        for tag,path in variants:
            log=OUT/f"run-{job['group']}-{run}-{tag}.txt"
            assert not log.exists(),log
            command=['setarch','x86_64','-R','taskset','-c',str(CPU),path,*job['args']]
            started=datetime.datetime.now().astimezone()
            result=subprocess.run(command,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if job['group'].startswith('avxsike-'):
                assert 'correctness=PASS' in result.stdout
            log.write_text(result.stdout)
            records.append({'group':job['group'],'run':run,'tag':tag,'command':command,'log':log.name,
                            'started':started.isoformat(),'seconds':(datetime.datetime.now().astimezone()-started).total_seconds(),
                            'returncode':result.returncode})
            dump('records.json',records)
            assert result.returncode==0,(log,result.returncode)
        print(job['group'],run+1,'/',job['runs'],flush=True)
end={'finished':datetime.datetime.now().astimezone().isoformat(),'controls_after':controls(),
     'sources_unchanged':all(sha(ROOT/p)==h for p,h in source_hashes.items()),
     'binaries_unchanged':all(sha(Path(p))==h for p,h in meta['binary_hashes'].items()),'invocations':len(records)}
dump('end-audit.json',end)
assert end['sources_unchanged'] and end['binaries_unchanged']
assert end['controls_after']['/sys/devices/system/cpu/cpufreq/boost']=='0'
