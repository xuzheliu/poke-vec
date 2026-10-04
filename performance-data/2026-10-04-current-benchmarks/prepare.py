from pathlib import Path
import datetime, hashlib, json, shlex, shutil, subprocess

ROOT = Path('/home/xuzheliu/桌面/poke./poke')
BASE = Path(__file__).resolve().parent
OUT = BASE
WORK = BASE/'builds'
BIN = OUT/'bin'
for p in (OUT, WORK, BIN, OUT/'build-evidence'):
    p.mkdir(parents=True, exist_ok=True)
commands = []
def run(args, label, cwd=ROOT):
    args = list(map(str,args))
    log = OUT/'build-evidence'/f'{label}.log'
    commands.append({'command':args, 'cwd':str(cwd), 'log':str(log.relative_to(OUT))})
    (OUT/'build-commands.json').write_text(json.dumps(commands,indent=2)+'\n')
    with log.open('w') as f:
        result = subprocess.run(args,cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode:
        print(log.read_text()[-7000:],flush=True)
        raise RuntimeError((label,result.returncode))
    print(label+' PASS',flush=True)

def freeze(build,target,dest):
    source, = build.rglob(target)
    shutil.copy2(source,BIN/dest)

def link_info(build,target):
    file, = build.rglob(target+'.dir/link.txt')
    args=shlex.split(file.read_text())
    if '-Xlinker' in args:
        i=args.index('-Xlinker')
        assert args[i+1].startswith('--dependency-file=')
        del args[i:i+2]
    flags=dict(x.split(' = ',1) for x in (file.parent/'flags.make').read_text().splitlines() if ' = ' in x)
    return file.parents[2],args,flags

configs = [('original-C','ref',False,False),('original-ASM','asm',False,False),
           ('matched-C','ref',True,False),('matched-ASM','asm',True,False),
           ('Vector','opt',False,False),('profile-C','ref',True,True),
           ('profile-ASM','asm',True,True),('profile-Vector','opt',False,True),
           ('r52','opt',False,False)]
for name,mode,matched,profile in configs:
    build=WORK/name
    opts=['cmake','-S',ROOT,'-B',build,'-DCMAKE_C_COMPILER=clang','-DCMAKE_BUILD_TYPE=Release',
          '-DCMAKE_EXPORT_COMPILE_COMMANDS=ON',
          '-DCMAKE_C_FLAGS=-march=native -mtune=native -fno-vectorize -fno-slp-vectorize',
          '-DPOKE_BUILD_TYPE='+mode,'-DPOKE_MATCHED_BASELINE='+('ON' if matched else 'OFF'),
          '-DPOKE_COMPONENT_PROFILE='+('ON' if profile else 'OFF'),'-DPOKE_REF_PROFILE=OFF']
    if name=='r52':opts += ['-DPOKE_ACTIVE_VARIANTS=poke_lvl1','-DPOKE_OPT_LVL1_BACKEND=r52p431']
    run(opts,'configure-'+name)
    args=['cmake','--build',build,'-j','6']
    if profile:args += ['--target',*[f'poke-component-profile_poke_lvl{n}' for n in (1,3,5)]]
    elif name.startswith('matched'):args += ['--target',*[f'poke-test_poke_lvl{n}' for n in (1,3,5)]]
    run(args,'build-'+name)
    for f in ('CMakeCache.txt','compile_commands.json'):
        shutil.copy2(build/f,OUT/'build-evidence'/f'{name}-{f}')
    (OUT/'build-evidence'/f'{name}-flags-links.json').write_text(json.dumps({str(p.relative_to(build)):p.read_text() for pat in ('flags.make','link.txt') for p in build.rglob(pat)},indent=2)+'\n')
    if name=='r52':
        for kind in ('fp','fp2'):
            freeze(build,f'poke_bench_gf_poke_lvl1_{kind}_interfaces','r52-'+kind)
    else:
        for n in (1,3,5):
            if profile:freeze(build,f'poke-component-profile_poke_lvl{n}',f'{name}-{n}')
            else:freeze(build,f'poke-test_poke_lvl{n}',f'protocol-{name}-{n}')
    if name in ('original-C','original-ASM','Vector','r52'):
        run(['ctest','--test-dir',build,'-N'],'test-list-'+name)
        run(['ctest','--test-dir',build,'--output-on-failure','-j','4','-R',
             '(^poke_test_gf|curve-correctness|hd-correctness|poke-pke-kat|hd-.*(contract|boundary|generic-step|gluing-step)|xdbmul-path-contract)'],
             'correctness-'+name)
    if name=='Vector':
        for n in (1,3,5):
            freeze(build,f'poke_bench_gf_poke_lvl{n}_fp2_51_vec',f'gf-vector-{n}')
            freeze(build,f'hd-bench_poke_lvl{n}',f'hd-ASM-{n}')
            freeze(build,f'curve-bench_poke_lvl{n}',f'curve-ASM-{n}')

for tag in ('C','ASM'):
    build=WORK/('original-'+tag)
    for n in (1,3,5):
        gf,=build.rglob(f'libpoke_gf_poke_lvl{n}.a')
        args=['clang','-O3','-DNDEBUG','-march=native','-mtune=native','-fno-vectorize',
              '-fno-slp-vectorize','-funroll-loops','-DRADIX_64','-DTARGET_AMD64','-DTARGET_OS_UNIX']
        for inc in ['src/gf/ref/include',f'src/gf/ref/poke_lvl{n}/include',
                    'src/common/generic/include',f'src/precomp/ref/poke_lvl{n}/include','include']:
            args += ['-I'+str(ROOT/inc)]
        run(args+[ROOT/'src/gf/asm/test/bench_fp.c',gf,'-o',BIN/f'gf-{tag}-{n}'],f'compile-gf-{tag}-{n}')

print('BASE BUILD AND CORRECTNESS COMPLETE',flush=True)
