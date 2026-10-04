"""Rebuild formula-comparison fixtures against current libraries, then measure."""
from pathlib import Path
import json,subprocess,shlex,shutil,hashlib,datetime
O=Path(__file__).resolve().parent;ROOT=O.parents[1];B=O/'builds/Vector';E=O/'extra'

E.mkdir(exist_ok=True);(E/'bin').mkdir(exist_ok=True)
old=ROOT/'performance-data/2026-09-26-gluing-full-8way'
shutil.copytree(old/'source',E/'source',dirs_exist_ok=True)
# gluing_comput does not populate theta_gluing_t.domain. The fixture's
# scalar ADDComponents reference reads it; initialize it before that use.
for n in (1,3,5):
 file=E/f'source/fixture-{n}.c';text=file.read_text()
 needle='    gluing_comput(phi, &E12, &xyK1_8, &xyK2_8);'
 assert text.count(needle)==1
 file.write_text(text.replace(needle,needle+'\n    phi->domain = E12;'))

# Bind the timed comparisons directly to current production gluing entry points.
measure=E/'source/measure.h'
text=measure.read_text()
text=text.replace('{gluing_reference, gluing_rewrite}', '{gluing_eval_components_sqisign_2x, gluing_eval_components_2x}')
text=text.replace('gluing_eval(&out, &in.U, &in.V, &in.W, &in.yyxx, in.N, gluing_methods[method]);', 'gluing_methods[method](&out, &in.U, &in.V, &in.W, &in.yyxx, in.N);')
text=text.replace('gluing_eval(&out, &in->U, &in->V, &in->W, &in->yyxx, in->N, core);', 'core(&out, &in->U, &in->V, &in->W, &in->yyxx, in->N);')
assert 'gluing_eval(' not in text
measure.write_text(text)

commands=[]
def run(args,cwd,label):
 r=subprocess.run(list(map(str,args)),cwd=cwd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 (E/(label+'.log')).write_text(r.stdout)
 commands.append(dict(command=list(map(str,args)),cwd=str(cwd),log=label+'.log',returncode=r.returncode))
 (E/'build.json').write_text(json.dumps(commands,indent=2)+'\n')
 assert r.returncode==0,(label,r.stdout[-2000:])
 return r.stdout
run(['ctest','--test-dir',O/'builds/original-C','--output-on-failure','-R','^(biextension|xmulv3|add-components)\\.test_poke_lvl[135]$'],ROOT,'correctness-reference-C')
for n in (1,3,5):
 link,=B.rglob(f'hd-bench_poke_lvl{n}.dir/link.txt');cwd=link.parents[2]
 flags=dict(x.split(' = ',1) for x in (link.parent/'flags.make').read_text().splitlines() if ' = ' in x)
 args=shlex.split(link.read_text())
 if '-Xlinker' in args:i=args.index('-Xlinker');del args[i:i+2]
 for name in ['fixture']:
  run(['clang',*shlex.split(flags['C_DEFINES']),*shlex.split(flags['C_INCLUDES']),*shlex.split(flags['C_FLAGS']),'-c',E/f'source/{name}-{n}.c','-o',E/f'bin/{name}-{n}.o'],ROOT,f'compile-{name}-{n}')
 args=[a for a in args if not a.endswith('gluing-step-test.c.o')]
 args[1:1]=[str(E/f'bin/{name}-{n}.o') for name in ['fixture']]
 args[args.index('-o')+1]=str(E/f'bin/gluing-{n}')
 run(args,cwd,f'link-gluing-{n}')
 s=run([E/f'bin/gluing-{n}','--case','gluing','3'],ROOT,f'oracle-gluing-{n}')
 assert 'FULL oracle PASS' in s
# Current SQ benchmark with full output compiler barriers.
s=(ROOT/'performance-data/2026-09-25-paper-refresh/prepare-sq.py').read_text()
s=s.replace("OUT = Path(__file__).resolve().parent",'OUT = Path('+repr(str(E))+')')
s=s.replace("BUILD = Path('/home/xuzheliu/Documents/Codex/2026-09-25/new-chat-3/work/builds/Vector')",'BUILD = Path('+repr(str(B))+')')
(E/'prepare-sq.py').write_text(s)
run(['python3',E/'prepare-sq.py'],ROOT,'prepare-sq')
jobs=[]
for n in [1,3,5]:
 jobs += [(f'gluing-{n}',E/f'bin/gluing-{n}',['--case','gluing','2001']), (f'stack-{n}',E/f'bin/sqisign-{n}',['--bench','1001']), (f'addcomponents-{n}',E/f'bin/sqisign-{n}',['--bench-addcomponents','2001']), (f'generic-{n}',O/f'bin/hd-ASM-{n}',['--case','generic','2001','20'])]
jobs.append(('r52-fp2',O/'bin/r52-fp2',['10000','21']))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
hashes={str(p):sha(p) for _,p,_ in jobs}
(E/'environment.json').write_text(json.dumps(dict(binary_hashes=hashes,source_hashes={str(p):sha(p) for p in (E/'source').iterdir()},cpu=7,unit='TSC ticks',boundary='Archived formula comparison fixtures rebuilt with current field and protocol libraries; main tables use current production paths'),indent=2)+'\n')
(E/'jobs.json').write_text(json.dumps([(name,str(path),args) for name,path,args in jobs],indent=2)+'\n')
print('All extra builds and oracles complete',flush=True)
