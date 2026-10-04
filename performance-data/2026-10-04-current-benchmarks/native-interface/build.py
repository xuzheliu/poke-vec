"""Fresh xMUL/xDBLMUL native-domain interface comparison, after main campaign.

Charge vector algorithm preparation and scalar recoding; omit domain conversion
from both sides. Preserve complete outputs before timer reads. Production source
is copied, never edited. Existing scalar-oracle checks run before measurement.
"""
import datetime,hashlib,json,re,shlex,subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent;OUT=HERE.parent
ROOT=Path('/home/xuzheliu/桌面/poke./poke')
BUILD=OUT/'builds/Vector'

assert not (HERE/'records.json').exists()
SRC=HERE/'source';BIN=HERE/'bin'
for p in (SRC,BIN):p.mkdir(exist_ok=True)
commands=[]
def run(args,cwd,label):
 r=subprocess.run(args,cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 (HERE/(label+'.log')).write_text(r.stdout)
 commands.append({'command':args,'cwd':str(cwd),'returncode':r.returncode,'log':label+'.log'})
 (HERE/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
 assert r.returncode==0,(label,r.returncode,r.stdout[-2000:])
 return r.stdout

def replace_body(s,name,new):
 m=re.search(r'\n'+name+r'\([^;{]+\)\n\{',s)
 assert m,name
 start=m.end();level=1;i=start
 while level:
  if s[i]=='{':level+=1
  elif s[i]=='}':level-=1
  i+=1
 return s[:start]+'\n'+new+'\n'+s[i-1:]

prep2='''    ec_point_51t pn[2], qn[2], ppqn[2], pmqn[2];
    fp2_vec_t aa[2];
    const unsigned bits[2] = {XDBLMUL_BENCH_BITS, XDBLMUL_BENCH_BITS};
    if (!xDBLMUL_2x4x1x1w_prepare(pn, qn, ppqn, pmqn, aa,
            &in->P51[OFFSET], &in->Q51[OFFSET], &in->PmQ51[OFFSET],
            &in->A24plus[OFFSET], &in->C24[OFFSET])) abort();
    if (!xDBLMUL_2x4x1x1w(&out[OFFSET], pn, &in->k[OFFSET], qn,
            &in->l[OFFSET], ppqn, pmqn, bits, aa)) abort();'''
for n,bits in ((1,431),(3,648),(5,863)):
 source=ROOT/f'src/ec/r51p{bits}/test/curve-bench.c';s=source.read_text()
 for kind in ('xmul','xdbmul'):
  start=s.index(f'bench_case(const {kind}_vector_input_t *in,')
  brace=s.index('{',start)
  point=s.index('    uint64_t checksum = 0;',brace)+len('    uint64_t checksum = 0;')
  if kind=='xmul':
   condition='bench_case->run == run_scalar_1x'
   calculation='xMULv2(&native_out[0], &in->scalar_in[0], in->scalar[0], XMUL_BENCH_BITS, &in->A24);'
   checksum='checksum_ec52_array'
  else:
   condition='bench_case->run == run_scalar_1x || bench_case->run == run_scalar_2x'
   calculation='''for (unsigned lane=0; lane<bench_case->lanes; ++lane)
                    xDBLMUL_bounded(&native_out[lane], &in->P[lane], in->k[lane],
                        &in->Q[lane], in->l[lane], &in->PmQ[lane],
                        &in->curve, XDBLMUL_BENCH_BITS);'''
   checksum='checksum_ec51_array'
  block='''
    /* Native scalar output; all 64-to-51 conversion is after timing. */
    if (CONDITION) {
        for (int i=0; i<outer_loops; ++i) {
            ec_point_t native_out[2] = {0};
            ec_point_51t converted[2];
            const uint64_t start=(uint64_t)cpucycles();
            for (int j=0; j<inner_loops; ++j) { CALCULATION }
            __asm__ volatile("" : : "m"(native_out) : "memory");
            runs[i]=(uint64_t)cpucycles()-start;
            for (unsigned lane=0; lane<bench_case->lanes; ++lane)
                ec64to51(&converted[lane], &native_out[lane]);
            checksum=mix_u64(checksum, CHECKSUM(converted, bench_case->lanes));
        }
        return checksum;
    }
'''.replace('CONDITION',condition).replace('CALCULATION',calculation).replace('CHECKSUM',checksum)
  s=s[:point]+block+s[point:]
  end=s.index('\nstatic double\nmedian_per_call',point)
  segment=s[point:end]
  needle='        runs[i] = (uint64_t)cpucycles() - start;'
  assert segment.count(needle)==1
  segment=segment.replace(needle,'        __asm__ volatile("" : : "m"(out) : "memory");\n'+needle)
  s=s[:point]+segment+s[end:]
 s=replace_body(s,'run_xdbmul1_1x4','''    xdbmul_1x4x2x1w_package_t package;
    if (!xDBLMUL_1x4x2x1w_prepare(&package, &in->P51[0], in->k[0],
            &in->Q51[0], in->l[0], &in->PmQ51[0], XDBLMUL_BENCH_BITS,
            &in->A24plus[0], &in->C24[0])) abort();
    if (!xDBLMUL_1x4x2x1w(&out[0], &package)) abort();''')
 s=replace_body(s,'run_xdbmul2_2x4',prep2.replace('OFFSET','0'))
 if n==1:
  s=replace_body(s,'run_xdbmul4_4x2','''    vfp2_t pp, qq, pq, ac, packed_out;
    ec_point_51t constants[4];
    for (int lane=0;lane<4;++lane) {
        constants[lane].X=in->A24plus[lane]; constants[lane].Z=in->C24[lane];
    }
    pack_eval4_local(&pp,in->P51); pack_eval4_local(&qq,in->Q51);
    pack_eval4_local(&pq,in->PmQ51); pack_eval4_local(&ac,constants);
    xDBLMUL_4x2x1x1w(&packed_out,&pp,in->k,&qq,in->l,&pq,
        XDBLMUL_BENCH_BITS,&ac);
    unpack_eval4_local(out,&packed_out);''')
  s=replace_body(s,'run_xdbmul6_222','    for (int offset=0;offset<6;offset+=2) {\n'+prep2.replace('OFFSET','offset')+'\n    }')
  s=replace_body(s,'run_xdbmul6_42','    run_xdbmul4_4x2(in,out);\n'+prep2.replace('OFFSET','4'))

 if n==1:
  added_functions = r"""
static void
paper_run_xdbmul3_21(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    xdbmul_1x4x2x1w_package_t package;
    run_xdbmul2_2x4(in,out);
    if (!xDBLMUL_1x4x2x1w_prepare(&package, &in->P51[2], in->k[2],
            &in->Q51[2], in->l[2], &in->PmQ51[2], XDBLMUL_BENCH_BITS,
            &in->A24plus[2], &in->C24[2])) abort();
    if (!xDBLMUL_1x4x2x1w(&out[2], &package)) abort();
}
static void
paper_run_xdbmul8_44(const xdbmul_vector_input_t *in, ec_point_51t out[8])
{
    for(int offset=0;offset<8;offset+=4) {
        vfp2_t pp, qq, pq, ac, packed_out;
        ec_point_51t constants[4];
        for(int lane=0;lane<4;++lane) {
            constants[lane].X=in->A24plus[offset+lane];
            constants[lane].Z=in->C24[offset+lane];
        }
        pack_eval4_local(&pp,&in->P51[offset]);
        pack_eval4_local(&qq,&in->Q51[offset]);
        pack_eval4_local(&pq,&in->PmQ51[offset]);
        pack_eval4_local(&ac,constants);
        xDBLMUL_4x2x1x1w(&packed_out,&pp,&in->k[offset],&qq,&in->l[offset],
            &pq,XDBLMUL_BENCH_BITS,&ac);
        unpack_eval4_local(&out[offset],&packed_out);
    }
}
"""
  insertion='static int\ncheck_case(const xdbmul_vector_input_t *in,'
  assert s.count(insertion)==1
  s=s.replace(insertion,added_functions+'\n'+insertion)
  insertion='        { "vec_biscalar_8x1w", 8, run_vec_biscalar_8x },'
  assert s.count(insertion)==1
  s=s.replace(insertion,insertion+'\n        { "xDBLMUL_3x_2+1", 3, paper_run_xdbmul3_21 },\n        { "xDBLMUL_3x_4pad", 3, run_xdbmul4_4x2 },\n        { "xDBLMUL_8x_4+4", 8, paper_run_xdbmul8_44 },')
 insertion='        { "vec_biscalar_8x1w", 8, run_vec_biscalar_8x },'
 assert s.count(insertion)==1
 s=s.replace(insertion, '        { "vec_biscalar_7of8", 7, run_vec_biscalar_8x },\n'+insertion)
 source_copy=SRC/f'curve-bench-{n}.c';source_copy.write_text(s)
 target=f'curve-bench_poke_lvl{n}'
 link,=BUILD.rglob(target+'.dir/link.txt');cwd=link.parents[2]
 flags=dict(l.split(' = ',1) for l in (link.parent/'flags.make').read_text().splitlines() if ' = ' in l)
 obj=BIN/f'curve-{n}.o'
 run(['/usr/bin/clang',*shlex.split(flags['C_DEFINES']),*shlex.split(flags['C_INCLUDES']),*shlex.split(flags['C_FLAGS']),'-c',str(source_copy),'-o',str(obj)],ROOT,f'compile-{n}')
 for tag in ('ASM',):
  if tag=='C':
   lm=json.loads((OUT/f'build-evidence/link-curve-C-{n}.json').read_text());args=lm['args'];linkcwd=lm['cwd']
  else:
   args=shlex.split(link.read_text());linkcwd=cwd
   if '-Xlinker' in args:
    i=args.index('-Xlinker');del args[i:i+2]
  args=[str(obj) if a.endswith('.c.o') else a for a in args]
  args=[a for a in args if not a.startswith('-Wl,-Map=')]
  args[args.index('-o')+1]=str(BIN/f'curve-{tag}-{n}')
  args += ['-Wl,-Map='+str(BIN/f'curve-{tag}-{n}.map')]
  run(args,linkcwd,f'link-{tag}-{n}')
  for case in ('xmul','xdbmul'):
   text=run([str(BIN/f'curve-{tag}-{n}'),'--case',case,'1','1'],ROOT,f'correctness-{case}-{tag}-{n}')
   assert 'CURVE_BENCH_STATUS=PASS' in text
print('ALL NATIVE INTERFACE BUILDS AND ORACLES PASS',flush=True)
