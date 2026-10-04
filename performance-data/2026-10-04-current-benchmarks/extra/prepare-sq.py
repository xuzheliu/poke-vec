"""Freeze the current SQ schedule harness, requiring all output writes in timing.

Run after configuring /tmp/poke-paper22-opt with the archived Release flags.
No production source is edited. All compilation finishes before measurement.
"""
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess

OUT = Path('/home/xuzheliu/桌面/poke./poke/performance-data/2026-10-04-current-benchmarks/extra')
ROOT = Path('/home/xuzheliu/桌面/poke./poke')
BUILD = Path('/home/xuzheliu/桌面/poke./poke/performance-data/2026-10-04-current-benchmarks/builds/Vector')
BIN = OUT / 'bin'
BIN.mkdir(exist_ok=True)
SNAP = OUT / 'source-snapshot'
SNAP.mkdir(exist_ok=True)
commands = []

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

for name in ['sqisign-schedule-test.c', 'sqisign_schedule.c', 'sqisign_schedule.h']:
    shutil.copy2(ROOT/'src/hd/test'/name, SNAP/name)
source = (SNAP/'sqisign-schedule-test.c').read_text()
needle = '    const uint64_t elapsed = (uint64_t)cpucycles() - start;'
assert source.count(needle) == 2
# A compiler barrier does not execute instructions. It makes each complete
# output observable before the timer, including every stored stack XYZ value.
source = source.replace(needle, '    __asm__ volatile("" : : "m" (U), "m" (V), "m" (W) : "memory");\n'+needle, 1)
pos = source.index(needle, source.index('measure_stack('))
source = source[:pos] + '    __asm__ volatile("" : : "m" (*(packed_jacobian_t (*)[STACK_CAPACITY])out) : "memory");\n' + source[pos:]
(SNAP/'sqisign-measure.c').write_text(source)

for n in [1, 3, 5]:
    target = f'hd-sqisign-schedule_poke_lvl{n}'
    link, = BUILD.rglob(target+'.dir/link.txt')
    cwd = link.parent.parent.parent
    flags = dict(l.split(' = ', 1) for l in (link.parent/'flags.make').read_text().splitlines() if ' = ' in l)
    args = shlex.split(link.read_text())
    if '-Xlinker' in args:
        i=args.index('-Xlinker'); del args[i:i+2]
    objs=[]
    for file in ['sqisign-measure.c', 'sqisign_schedule.c']:
        obj=BIN/f'{file}-{n}.o'; objs.append(str(obj))
        command=[args[0], *shlex.split(flags['C_DEFINES']), '-I'+str(SNAP),
                 *shlex.split(flags['C_INCLUDES']), *shlex.split(flags['C_FLAGS']),
                 '-c', str(SNAP/file), '-o', str(obj)]
        commands.append({'command':command,'cwd':str(ROOT)})
        subprocess.run(command,cwd=ROOT,check=True)
    args=[a for a in args if not a.endswith('.o')]
    args[1:1]=objs
    args[args.index('-o')+1]=str(BIN/f'sqisign-{n}')
    commands.append({'command':args,'cwd':str(cwd)})
    subprocess.run(args,cwd=cwd,check=True)
    # Predeclare all copies before observing any timings. Retain every result.
    for copy in range(3):
        shutil.copy2(BIN/f'sqisign-{n}', BIN/f'sqisign-{n}-copy{copy}')
    result=subprocess.run([str(BIN/f'sqisign-{n}')],capture_output=True,text=True)
    (OUT/f'correctness-sqisign-{n}.log').write_text(result.stdout+result.stderr)
    assert result.returncode == 0 and 'correctness PASS' in result.stdout
    print('SQ correctness PASS level',n,flush=True)

(OUT/'sqisign-build.json').write_text(json.dumps({
    'commands':commands,
    'source_hashes':{str(p.relative_to(OUT)):sha(p) for p in SNAP.iterdir()},
    'binary_hashes':{str(p.relative_to(OUT)):sha(p) for p in BIN.glob('sqisign-*') if p.suffix != '.o'},
},indent=2)+'\n')
evidence=OUT/'build-evidence'; evidence.mkdir(exist_ok=True)
shutil.copy2(BUILD/'CMakeCache.txt',evidence/'opt-CMakeCache.txt')
(evidence/'opt-flags-and-links.json').write_text(json.dumps({str(p.relative_to(BUILD)):p.read_text() for pat in ['flags.make','link.txt'] for p in BUILD.rglob(pat)},indent=2)+'\n')
