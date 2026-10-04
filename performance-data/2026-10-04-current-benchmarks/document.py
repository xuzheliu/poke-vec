from pathlib import Path
import json, re

ROOT = Path('/home/xuzheliu/桌面/poke./poke')
BASE = Path(__file__).resolve().parent
LATEST = BASE
ARCHIVE = BASE
ARCHIVE.mkdir(exist_ok=True)
old = (BASE/'profile.md').read_text()

base = json.loads((BASE/'summary.json').read_text())
latest = json.loads((LATEST/'flat-summary.json').read_text())
extra = json.loads((BASE/'extra/summary.json').read_text())
external = json.loads((BASE/'avxsike/summary.json').read_text())
dlog = json.loads((BASE/'dlog/summary.json').read_text())
levels = (1,3,5)
label = {1:'I',3:'III',5:'V'}
lines = []
manifest = []

def paragraph(s):
    lines.extend(s.splitlines()); lines.append('')

def table(name, headers, rows):
    lines.append('| '+' | '.join(headers)+' |')
    lines.append('| '+' | '.join(['---']*len(headers))+' |')
    for row in rows:
        lines.append('| '+' | '.join(map(str,row))+' |')
    lines.append('')
    manifest.append({'name':name,'rows':len(rows),'headers':headers})

def field(n,op):
    if n == 1: return base['field'][str(n)][op]
    tag = 'ASM' if op in ('fp_mul','fp_sqr','fp2_mul','fp2_sqr') else 'Vector'
    return latest[f'field/{n}/{tag}/{op}']['value']

def curve(n,case,key,k=1):
    if n != 1 and case in ('xmul','xdbmul'):
        total = latest[f'curve-{case}-{n}/{key}']['value']
        return total,total/k
    return base['curve'][str(n)][case][key]

def prof(n,tag,phase,cat):
    if n == 1: return base['profile']['1'][tag][phase+'/'+cat]
    return latest[f'profile/{n}/{tag}/{phase}/{cat}']['value']

def fmt(v): return f'{v:,.2f}'
def speed(v): return f'{v:.2f}×'
def date(n,case='field'): return '10-04'

paragraph('''## 论文所需 benchmark：当前源码重测

本节按论文的字段、曲线、theta 链、协议和比较实验记录本轮测量。

所有 POKÉ 二进制均从当前工作区重新构建，所有数据均在本轮采集。
平台、编译器、绑定 CPU 和频率控制与前文 profile 相同。表中的日期均为 2026 年。

字段主表结果为七轮中位数，每轮 1,000,000 次调用；曲线为五轮中位数，每轮 21 个外层样本、每样本 10 次调用。
完整 theta 链为五轮中位数，每轮 200 次；协议为五轮中位数，每轮 100 次。profile 采用前文的 500 次算术均值。
本节的 **cycles** 沿用论文标签，数值来自原始 TSC ticks；**Mcycles = TSC ticks / 10⁶**。
批量例程同时列出完整调用和每个有效实例耗时，加速比使用 ASM 单实例耗时除以向量每实例耗时。

### 论文项目与数据来源
''')
table('coverage',['论文表格或正文项目','本文件记录','最新数据'],[
 ['field-benchmarks','Fp/Fp² mul、sqr，各布局','10-04'],
 ['cubical-level1、cubical-higher-levels','四种 cubical 布局','10-04'],
 ['xonly-level1、xonly-higher-levels','xMUL、xDBLMUL、七/八输出 biscalar','10-04'],
 ['curve-other','ladder3pt、六点评估的 3-isogeny 链','10-04'],
 ['ec_dlog_weil 完整调用','5/35 两种阶的完整配对及离散对数','10-04'],
 ['theta-chain','完整 (2,2)-isogeny 链','10-04'],
 ['protocol-matched','Public、ASM、AVX-512 的 K/E/D','10-04'],
 ['profile-level1','前文三个等级的组件 profile','10-04'],
 ['cross-level','各例程及协议向量化区域的加速比','按上述项目重新计算'],
 ['theta-compare、gluing-comparison','DBLW、ADDComponents、GluingEval、generic codomain','10-04'],
 ['字段正文','Level V 的 K=2/4/8 平方、RADIX-51/52','10-04'],
 ['性能正文的 AVXSIKE 比较','p434/p503/p610/p751 的 KEM','10-04']])
paragraph('''本轮数据用于后续论文 benchmark 更新。Level V 四实例 xMUL 已采用 `4×2×1×1` 布局的八个 Fp lane；该次重测的协议组件 profile 也已记录在前文。
完整协议与组件 profile 均在本轮测量，分别使用未插桩中位数和插桩均值。

### 有限域 mul 与 sqr

每实例指一个 Fp 或 Fp² 元素；ASM 行为单元素调用。
''')
rows=[]
for n in levels:
 for op,keys in [('fp_mul',[('fpmul_mont_8x1w',8),('fp4_mont_mul',4)]),('fp2_mul',[(f'fp2_mul_{s}',k) for s,k in [('8x1x1w',8),('4x2x1w',4),('2x2x2w',2)]]),('fp2_sqr',[(f'fp2_sqr_{s}',k) for s,k in [('8x1x1w',8),('4x2x1w',4),('2x2x2w',2)]])]:
  a=field(n,op)
  rows.append([label[n],op,'ASM',1,fmt(a),fmt(a),speed(1),date(n)])
  for key,k in keys:
   t=field(n,key);rows.append([label[n],key,'AVX-512',k,fmt(t),fmt(t/k),speed(a*k/t),date(n)])
table('field-benchmarks',['等级','入口','实现','实例数','cycles/call','cycles/实例','ASM/AVX','日期'],rows)
paragraph('''### Level V 平方的输入范围

K 表示入口接受的各分量上界 Kp。计时采用连续平方依赖链，输出保持 <2p，K=4/8 的输入范围由归档中的字段范围测试覆盖。
K=2/4/8 是不同的输入契约；下面分别给出 8×1×1 和 4×2×1 的完整调用及每元素耗时，数据日期为 10-04。
''')
rows=[]
for k in (2,4,8):
 keys=[f'fp2_sqr{str(k)+"p" if k!=8 else ""}_{s}' for s in ('8x1x1w','4x2x1w')]
 a,b=[field(5,key) for key in keys]
 rows.append([k,fmt(a),fmt(a/8),fmt(b),fmt(b/4)])
table('level-v-square',['K','8×1×1 cycles/call','cycles/Fp²','4×2×1 cycles/call','cycles/Fp²'],rows)
paragraph('''### Level I RADIX-51 与 RADIX-52

下表单位为 cycles/Fp²，数据日期为 10-04。RADIX-52 采用五轮中位数，基准数值已按元素折算。
''')
table('radix-comparison',['入口','RADIX-51','RADIX-52','RADIX-52/RADIX-51'],[
 [key,fmt(field(1,key)/k),fmt(extra['radix52'][key]),speed(extra['radix52'][key]/(field(1,key)/k))]
 for key,k in [('fp2_mul_8x1x1w',8),('fp2_sqr_8x1x1w',8),('fp2_mul_4x2x1w',4)]])
paragraph('''### ec_dlog_weil 完整调用

本表补测 `ec_dlog_weil_5`、`ec_dlog_weil_35` 的完整调用，ASM 列为标量入口，AVX-512 列为对应的 `*_pairing_parallel` 入口；标量 Fp/Fp² 使用 BMI2/ADX 汇编。
两侧均从普通 `ec_basis_t` / `ec_curve_t` 输入开始，包含输入副本、输出初始化、完整 Weil 配对、字段离散对数、标量重构及输出写回；向量入口内部的表示转换也计入耗时。
fixture 构造和计时后的 checksum 位于计时外，四个标量输出均被消费。每次完整调用返回四个标量，下表直接报告完整调用耗时。
fixture 为 E0，5 型使用 `BASIS_C` / `FIVEpF`，35 型使用 `BASIS_CHALLENGE` / `THREE_FIVE_pF`。
本表使用普通输入接口；前文协议组件 profile 对应实际协议的 `*_pairing_parallel_51` 输入接口。

数据日期为 10-04，平台和编译设置与前文相同。本次新建 Release 构建目录，每个等级运行五轮；每轮 21 个外层样本，每个样本连续调用 10 次。
表中取五轮每调用中位数的中位数，加速比由该汇总值计算。原始单位为 TSC ticks，表中沿用 cycles/call 标签。
''')
rows=[]
for n in levels:
 for order in ('5','35'):
  a=dlog[str(n)][f'ref_ec_dlog_weil_{order}']['median']
  b=dlog[str(n)][f'opt_ec_dlog_weil_{order}_pairing_parallel']['median']
  rows.append([label[n],f'ec_dlog_weil_{order}',fmt(a),fmt(b),speed(a/b)])
table('dlog-weil',['等级','完整操作','ASM cycles/call','AVX-512 cycles/call','ASM/AVX'],rows)
paragraph('''三个等级的曲线正确性检查 3/3 和独立 smoke 均通过；每轮 5/35 型的四个标量均与标量 oracle 一致，计时输出 checksum 也一致。
[dlog 原始命令与日志](performance-data/2026-10-04-current-benchmarks/dlog/records.json)、[环境与源码指纹](performance-data/2026-10-04-current-benchmarks/dlog/environment.json)、[未作表格舍入的汇总](performance-data/2026-10-04-current-benchmarks/dlog/summary.json)、[独立校验](performance-data/2026-10-04-current-benchmarks/dlog/validation.json)。
''')
paragraph('''### Cubical ladder

输入采用协议 Weil 配对 fixture；实例指一条有向 ladder。`cladder2x` 和 direct 的原始批量为五对、十条 ladder，下表按一次双 ladder 调用折算；4/8 路保留其完整调用。
数据日期为 10-04，加速比沿用论文的 `ref_biext_2x` 每条 ladder 基线。
''')
rows=[]
for n in levels:
 a=curve(n,'cubical','ref_biext_2x')[1]
 rows.append([label[n],'ASM',1,fmt(a),fmt(a),speed(1)])
 for key,k in [('cladder2x',2),('cladder2x_direct',2),('cladder4x',4),('cladder8x',8)]:
  u=curve(n,'cubical',key)[1];rows.append([label[n],key,k,fmt(u*k),fmt(u),speed(a/u)])
table('cubical',['等级','入口','实例数','cycles/call','cycles/ladder','ASM/AVX'],rows)
paragraph('''### xMUL 与 xDBLMUL

标量位长依次为 I: 128、III: 192、V: 256 bit，fixture 为 E0。
两侧均采用原生 Montgomery 域输入和完整输出；域转换放在计时外，计时包含打包、准备、标量重编码、归一化和输出写回。
七输出 biscalar 仍执行完整八路计算，按七个有效结果折算；四实例与八实例使用各自的有效输出数。
''')
rows=[]
for n in levels:
 for case,baseline,keys in [
  ('xmul','scalar_xMULv2_1x',[('xMUL_2x4x1x1w',2),('xMUL_4x2x1x1w',4),('xMUL_8x1x1x1w',8)]),
  ('xdbmul','scalar_xDBLMUL_1x',[('xDBLMUL_1x4x2x1w',1),('xDBLMUL_2x4x1x1w',2)]+([('xDBLMUL_4x_4x2x1w',4),('xDBLMUL_4x2x1x1w',4)] if n==1 else [('xDBLMUL_4x',4),('vec_biscalar_7of8',7)])+[('vec_biscalar_8x1w',8)])]:
  a=curve(n,case,baseline)[1]
  rows.append([label[n],baseline,1,fmt(a),fmt(a),speed(1),date(n,case)])
  for key,k in keys:
   t,u=curve(n,case,key,k);rows.append([label[n],key,k,fmt(t),fmt(u),speed(a/u),date(n,case)])
table('xonly',['等级','入口','有效输出','cycles/call','cycles/输出','ASM/AVX','日期'],rows)
paragraph('''### ladder3pt 与 3-isogeny 链

ladder3pt 使用 448/704/896-bit 标量，向量调用返回两个结果；3-isogeny 行为完整六点评估链，每实例指一条完整链。
数据日期为 10-04。
''')
rows=[]
for n in levels:
 for case,baseline,key,k in [('ladder3pt','ec_ladder3pt_1x','ladder3pt_2x4x1x1w',2),('vec3isog','ec_eval_three','vec_3isog_strategy',1)]:
  a=curve(n,case,baseline)[0];t,u=curve(n,case,key,k)
  if case=='vec3isog':u=t
  rows.extend([[label[n],baseline,1,fmt(a),fmt(a),speed(1)],[label[n],key,k,fmt(t),fmt(u),speed(a/u)]])
table('curve-other',['等级','入口','实例数','cycles/call','cycles/实例','ASM/AVX'],rows)
paragraph('''### 完整 theta 链

两侧从相同输入表示开始，包含准备、完整计算和输出转换；每次调用评估一条完整链。数据日期为 10-04。
''')
table('theta-chain',['等级','ASM cycles/call','AVX-512 cycles/call','ASM/AVX'],[
 [label[n],fmt(base['chain'][str(n)][0]),fmt(base['chain'][str(n)][1]),speed(base['chain'][str(n)][0]/base['chain'][str(n)][1])] for n in levels])
paragraph('''### 完整 POKÉ 协议

Public 使用 INKE 仓库公开实现的 C 字段运算和原协议序列；ASM 使用匹配的 `poke_modified.c`；AVX-512 使用向量协议。
Public/ASM 包含字段实现及协议序列的变化，ASM/AVX 对应匹配协议的向量化比较。K+E+D 是三个操作中位数之和。
下表为未插桩测量，单位 Mcycles，数据日期为 10-04。
''')
rows=[]
for n in levels:
 for op in ('keygen','encrypt','decrypt','K+E+D'):
  a,b,c=[base['protocol'][str(n)][tag][op] for tag in ('original-C','matched-ASM','Vector')]
  rows.append([label[n],op,f'{a/1e6:.3f}',f'{b/1e6:.3f}',speed(a/b),f'{c/1e6:.3f}',speed(b/c)])
table('protocol-matched',['等级','操作','Public','ASM','Public/ASM','AVX-512','ASM/AVX'],rows)
paragraph("""### 匹配协议的 C / ASM / AVX-512 profile

三侧使用匹配协议工作量，以下为每项操作 500 次插桩执行的均值，单位 Mcycles。
C/ASM 衡量匹配序列下的标量实现变化，ASM/AVX-512 衡量向量化变化。
""")
rows=[]
for n in levels:
 for phase in ('keygen','encrypt','decrypt'):
  a,b,c=[prof(n,tag,phase,'full') for tag in ('C','ASM','Vector')]
  rows.append([label[n],phase,f'{a/1e6:.3f}',f'{b/1e6:.3f}',speed(a/b),f'{c/1e6:.3f}',speed(b/c)])
table('matched-profile',['等级','操作','Matched C','ASM','C/ASM','AVX-512','ASM/AVX'],rows)

paragraph('''### 协议中的向量化区域

区域为 3-isogeny 链、(2,2)-isogeny 链、Weil 配对与离散对数、双标量乘和标量乘五类互不重叠作用域的总和，包含作用域内部的准备和表示转换。
这里使用前文组件 profile 的均值，单位 Mcycles。
''')
regioncats=('three_isogeny_chain','two_two_isogeny_chain','weil_pairing_discrete_logarithms','double_scalar_multiplication','scalar_multiplication')
region={}
rows=[]
for n in levels:
 for phase in ('keygen','encrypt','decrypt'):
  a,b=[sum(prof(n,tag,phase,cat) for cat in regioncats) for tag in ('ASM','Vector')]
  region[n,phase]=(a,b);rows.append([label[n],phase,f'{a/1e6:.3f}',f'{b/1e6:.3f}',speed(a/b),date(n,'profile')])
 a,b=[sum(region[n,p][i] for p in ('keygen','encrypt','decrypt')) for i in (0,1)]
 region[n,'K+E+D']=(a,b);rows.append([label[n],'K+E+D',f'{a/1e6:.3f}',f'{b/1e6:.3f}',speed(a/b),date(n,'profile')])
table('vectorized-region',['等级','操作','ASM','AVX-512','ASM/AVX','日期'],rows)
paragraph('''### 跨等级加速比

各项使用本文件的最新测量。括号内是该例程加速比除以同等级 Fp² 8×1×1 乘法加速比；K+E+D 使用上表五类区域总和。
''')
fs={n:field(n,'fp2_mul')*8/field(n,'fp2_mul_8x1x1w') for n in levels}
cross=[('Fp² mul','8×1×1',[fs[n] for n in levels]),('Fp² sqr','8×1×1',[field(n,'fp2_sqr')*8/field(n,'fp2_sqr_8x1x1w') for n in levels])]
for name,layout,case,key,baseline,k in [
 ('Cubical','8×1×1×1','cubical','cladder8x','ref_biext_2x',8),
 ('xMUL','8×1×1×1','xmul','xMUL_8x1x1x1w','scalar_xMULv2_1x',8),
 ('xMUL','2×4×1×1','xmul','xMUL_2x4x1x1w','scalar_xMULv2_1x',2),
 ('ladder3pt','2×4×1×1','ladder3pt','ladder3pt_2x4x1x1w','ec_ladder3pt_1x',2)]:
 cross.append((name,layout,[curve(n,case,baseline)[1]/curve(n,case,key,k)[1] for n in levels]))
cross.append(('(2,2)-chain','mixed',[base['chain'][str(n)][0]/base['chain'][str(n)][1] for n in levels]))
for name,layout,case,key,baseline,k in [('Cubical','2×4×1×1','cubical','cladder2x','ref_biext_2x',2),('xDBLMUL','2×4×1×1','xdbmul','xDBLMUL_2x4x1x1w','scalar_xDBLMUL_1x',2),('3-isogeny chain','mixed','vec3isog','vec_3isog_strategy','ec_eval_three',1)]:
 cross.append((name,layout,[curve(n,case,baseline)[0 if case=='vec3isog' else 1]/curve(n,case,key,k)[0 if case=='vec3isog' else 1] for n in levels]))
cross.append(('K+E+D 向量化区域','—',[region[n,'K+E+D'][0]/region[n,'K+E+D'][1] for n in levels]))
table('cross-level',['组件','布局','I','III','V'],[[name,layout]+[speed(s)+(f' ({s/fs[n]:.2f})' if 2<=i<=9 else '') for n,s in zip(levels,values)] for i,(name,layout,values) in enumerate(cross)])
paragraph('''### Theta 子步骤的比较

以下比较把对应公式放在本项目的 AVX-512 字段后端测量，数据日期为 10-04。
DBLW 从已打包的 projective kernel、affine seed 和曲线常数开始，包含 stack 倍点、恢复或逐段坐标转换及全部 Jacobian 输出；共同的初始 seed lift、输入打包和曲线常数打包位于计时外。
ADDComponents 从已打包的 Jacobian P/Q/A 到已打包的 U/V/W，包含字段约简。GluingEval 直接调用当前生产的两种公式入口，从相同 ADDComponents 输出到两组 theta 输出，包含矩阵作用、线性运算和范围修正。
generic codomain 比较采用两侧的 cached 入口。
''')
rows=[]
for n in levels:
 for kind,a_name,b_name,ratio_name in [('stack','x-only ladder + recovery','DBLW','A/B'),('addcomponents','本项目 packed 公式','Alg.11','B/A'),('gluing','Alg.13: 10M8+2S8','本项目: 11M8','A/B'),('generic','2M8 cached','3M4 cached','A/B')]:
  a,b=extra[kind][str(n)]; ratio=b/a if kind=='addcomponents' else a/b
  rows.append([label[n],kind,a_name,fmt(a),b_name,fmt(b),ratio_name,f'{ratio:.3f}'])
table('theta-compare',['等级','步骤','A','A cycles/call','B','B cycles/call','比值方向','比值'],rows)
paragraph('''GluingEval 每次调用处理两个 theta 点；上表 gluing 的每点耗时为完整调用耗时除以 2，对应论文 `gluing-comparison`。

### AVXSIKE-LL 与 PQCrypto-SIDH v3.4

在同一机器上比较 AVXSIKE-LL 与 PQCrypto-SIDH 的 x64 ASM 后端，数据日期为 10-04，第三方程序使用 GCC 15.2.0。
每组取五轮中位数，每轮 100 次；每对 ASM/AVX 输出 checksum 相同。本轮从本地第三方源码重新编译两个后端，构建来源见 [第三方环境记录](performance-data/2026-10-04-current-benchmarks/avxsike/environment.json)。
单位为 Mcycles；KEM 汇总为 KeyGen、Encaps、Decaps 三个中位数之和。
''')
rows=[]
for prime,d in external.items():
 for op in ('KeyGen','Encaps','Decaps','KEM'):
  a,b=[sum(d[tag].values()) if op=='KEM' else d[tag][op] for tag in ('asm','avx')]
  rows.append(['p'+prime,op,f'{a/1e6:.3f}',f'{b/1e6:.3f}',speed(a/b)])
table('avxsike',['参数','操作','ASM','AVXSIKE-LL','ASM/AVX'],rows)
paragraph('''### 原始数据、命令与验证

| 归档 | 数值和原始记录 | 验证 |
|---|---|---|
| 10-04 主测量 | [summary](performance-data/2026-10-04-current-benchmarks/summary.json)、[命令与日志](performance-data/2026-10-04-current-benchmarks/records.json) | [validation](performance-data/2026-10-04-current-benchmarks/validation.json) |
| 10-04 theta/RADIX 补充 | [summary](performance-data/2026-10-04-current-benchmarks/extra/summary.json)、[命令与日志](performance-data/2026-10-04-current-benchmarks/extra/records.json) | 上述 validation，含公式 oracle |
| 10-04 AVXSIKE | [summary](performance-data/2026-10-04-current-benchmarks/avxsike/summary.json)、[命令与日志](performance-data/2026-10-04-current-benchmarks/avxsike/records.json) | 上述 validation，含 checksum 比对 |
| 10-04 ec_dlog_weil 补测 | [summary](performance-data/2026-10-04-current-benchmarks/dlog/summary.json)、[命令与日志](performance-data/2026-10-04-current-benchmarks/dlog/records.json) | [dlog validation](performance-data/2026-10-04-current-benchmarks/dlog/validation.json) |


本次文档使用本轮重建和重测的结果，共 342 次测量调用：主实验 222 次、补充实验 65 次、第三方实验 40 次、ec_dlog_weil 补测 15 次。Vector 完整 CTest 62/62、ASM 相关检查 6/6、RADIX-52 相关检查 3/3、参考 C 曲线检查 5/5，以及三个等级的 C/ASM/Vector profile smoke 共 9/9 均已通过；ec_dlog_weil 新构建的曲线正确性检查 3/3 也已通过。每条实际命令、循环参数、退出码、运行时长和原始 stdout 路径均记录在对应 `records.json`。
本轮覆盖和表格行数见 [文档清单](performance-data/2026-10-04-current-benchmarks/manifest.json)。
''')
new = old.replace('# POKÉ 三个等级的组件 Profile','# POKÉ 性能记录与论文 Benchmark',1)
(BASE/'performance.md').write_text(new+'\n'.join(lines).rstrip()+'\n')
(ARCHIVE/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
print('Wrote fresh benchmark document:',len(manifest),'tables,',sum(x['rows'] for x in manifest),'rows.')
