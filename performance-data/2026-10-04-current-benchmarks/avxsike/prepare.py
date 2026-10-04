from pathlib import Path
import shutil,hashlib,json
HERE=Path(__file__).resolve().parent
EXTERNAL=Path('/home/xuzheliu/Documents/Codex/2026-09-25/new-chat-3/work/external')
SRC=HERE/'source'
SRC.mkdir(exist_ok=True)
for name in ('avxsike-41b537440f90ac2cc3d3d672734cf82e2fdeaf57','PQCrypto-SIDH-3.4-gcc'):
    shutil.copytree(EXTERNAL/name,SRC/name,ignore=shutil.ignore_patterns('*.o','*.a','*.so','.git','*.log'))
SH=Path('/home/xuzheliu/桌面/poke./poke/performance-data/2026-09-25-paper-refresh/avxsike/sike-bench.c')
shutil.copy2(SH,HERE/'sike-bench.c')
(HERE/'source-origin.json').write_text(json.dumps({'location':str(EXTERNAL),'source_hashes':{str(p.relative_to(SRC)):hashlib.sha256(p.read_bytes()).hexdigest() for p in SRC.rglob('*') if p.is_file()},'harness_hash':hashlib.sha256(SH.read_bytes()).hexdigest()},indent=2)+'\n')
from pathlib import Path
import hashlib,json,subprocess,shutil
BASE=Path(__file__).resolve().parent
OUT=BASE
OUT.mkdir(exist_ok=True)
BIN=OUT/'bin'; BIN.mkdir(exist_ok=True)
EXT=BASE/'source'
AVX=EXT/'avxsike-41b537440f90ac2cc3d3d672734cf82e2fdeaf57'
SIDH=EXT/'PQCrypto-SIDH-3.4-gcc'
SOURCE=BASE/'sike-bench.c'

commands=[]
def run(args,name,cwd=BASE):
    args=list(map(str,args)); log=OUT/(name+'.log')
    commands.append({'command':args,'cwd':str(cwd),'log':log.name})
    (OUT/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
    with log.open('w') as f:r=subprocess.run(args,cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    if r.returncode:print(log.read_text()[-5000:],flush=True);raise RuntimeError(name)
    print(name+' PASS',flush=True)
run(['make','-j','4','lib434','lib503','lib610','lib751','CC=gcc',
     'OPT=-O3 -fno-tree-vectorize -fno-tree-slp-vectorize -mtune=native'],'build-sidh',SIDH)
for p in (434,503,610,751):
    src=AVX/f'AVXSIKE-LL/SIKEp{p}/src'
    files=[x for x in src.glob('*.c') if x.name not in ('main.c','random.c')]
    files+=list(src.glob('*.S'))
    flags=['gcc','-O3','-march=native','-mtune=native','-fno-tree-vectorize','-fno-tree-slp-vectorize',
           '-mavx512ifma','-m64','-mbmi2','-fwrapv','-fomit-frame-pointer']
    run(flags+['-I'+str(src),'-DBENCH_HEADER="sike.h"','-DKEYGEN=crypto_kem_keypair',
               '-DENCAPS=crypto_kem_enc_opt','-DDECAPS=crypto_kem_dec',SOURCE,*files,
               '-o',BIN/f'avx-{p}'],f'build-avx-{p}')
    run(['gcc','-O3','-march=native','-mtune=native','-fno-tree-vectorize','-fno-tree-slp-vectorize',
         '-I'+str(SIDH/f'src/P{p}'),f'-DBENCH_HEADER="P{p}_api.h"',
         f'-DKEYGEN=crypto_kem_keypair_SIKEp{p}',f'-DENCAPS=crypto_kem_enc_SIKEp{p}',
         f'-DDECAPS=crypto_kem_dec_SIKEp{p}',SOURCE,SIDH/f'lib{p}/libsidh.a',
         '-o',BIN/f'asm-{p}'],f'build-asm-{p}')
    for tag in ('avx','asm'):run(['taskset','-c','7',BIN/f'{tag}-{p}','3'],f'correctness-{tag}-{p}')
    import re
    digests=[re.search(r'checksum=(\w+)',(OUT/f'correctness-{tag}-{p}.log').read_text())[1] for tag in ('avx','asm')]
    assert len(set(digests))==1,(p,digests)
meta={'avxsike_commit':'41b537440f90ac2cc3d3d672734cf82e2fdeaf57','sidh_tag':'v3.4',
      'archives':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in EXT.glob('*.tar.gz')},
      'scope':'SIKE KEM single instance low latency, deterministic identical input stream, optimized encapsulation, same common harness',
      'compiler':subprocess.check_output(['gcc','--version'],text=True)}
(OUT/'build.json').write_text(json.dumps(meta,indent=2)+'\n')
print('ALL FOUR SAME-INPUT SIKE COMPARISONS READY',flush=True)
