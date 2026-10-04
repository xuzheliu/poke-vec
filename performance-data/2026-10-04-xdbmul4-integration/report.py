import json,re,statistics
from pathlib import Path
out=Path(__file__).resolve().parent
records=json.loads((out/'records.json').read_text())
summary={}
for level in (1,3,5):
 data={'kernels':{},'profiles':{}}
 for rec in records:
  if rec['level']!=level: continue
  txt=(out/rec['log']).read_text()
  if rec['kind']=='curve':
   for line in txt.splitlines():
    m=re.match(r'\s+(\S+)\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+([0-9a-f]+)$',line)
    if m:data['kernels'].setdefault(m[1],[]).append({'lanes':int(m[2]),'median':float(m[3]),'average':float(m[4]),'checksum':m[7]})
  elif rec['kind']=='paired-profile':
   for line in txt.splitlines():
    if not line.startswith('poke_component_profile '):continue
    props=dict(word.split('=',1) for word in line.split()[1:]); key=props['operation']+'/'+props['category']; data['profiles'].setdefault(rec['tag'],{}).setdefault(key,[]).append({'samples':int(props['samples']),'mean':float(props['mean']),'calls':float(props['calls'])})
 for key,rows in data['kernels'].items():
  data['kernels'][key]={'lanes':rows[0]['lanes'],'median_total':statistics.median(x['median'] for x in rows),'median_per_point':statistics.median(x['median'] for x in rows)/rows[0]['lanes'],'run_medians':[x['median'] for x in rows],'checksums':[x['checksum'] for x in rows]}
 for tag,groups in data['profiles'].items():
  for key,rows in groups.items():
   groups[key]={'samples':sum(x['samples'] for x in rows),'mean':sum(x['samples']*x['mean'] for x in rows)/sum(x['samples'] for x in rows),'run_means':[x['mean'] for x in rows],'calls':rows[0]['calls']}
 summary[str(level)]=data
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
lines=['## xDBLMUL 四路内核集成后（2026-10-04）','',
 '三个等级均已提供 `xDBLMUL_4x2x1x1w`。`endomorphism_apply_basis` 的六个结果统一为四路加两路：四路计算 three-basis 的 P/Q/P−Q 和 even-basis 的 P，使用 257/386/514 bit；两路尾批计算 even-basis 的 Q/P−Q，使用 128/192/256 bit。三个等级该生产函数的源码相同。','',
 '四路入口的 scalar row 使用 `NWORDS_ORDER`（7/11/14 words），状态复制覆盖 `FP51_LIMBS`（9/13/17 limbs）；lane 7..0 为 X0/Z0/X1/Z1/X2/Z2/X3/Z3。E0 曲线批次采用一次乘法的倍点公式；含非 E0 曲线的批次采用通用公式。','',
 '### 新源码测量','',
 '原生 Linux、Ryzen 7 9700X、CPU 7、SMT/boost 关闭、Clang 21.1.8、Release，flags 与前述测量一致。原始单位为 TSC ticks；表格沿用 cycles 显示。内核使用未插桩构建，五次运行各含 20×5 次调用，取各次中位数的中位数。该表为 E0、128/192/256 bit；两种六实例组合都预先完成输入规范化和打包，计时包含重编码、运算、解包和输出写回。','',
 '| 等级 | 四路 cycles/call | 2+2+2 cycles/六结果 | 4+2 cycles/六结果 | (2+2+2)/(4+2) |',
 '| --- | --- | --- | --- | --- |']
for lvl,label in ((1,'I'),(3,'III'),(5,'V')):
 k=summary[str(lvl)]['kernels']; a=k['xDBLMUL_6x_2+2+2']['median_total']; b=k['xDBLMUL_6x_4+2']['median_total']; four=k['xDBLMUL_4x2x1x1w']['median_total']; lines.append(f'| {label} | {four:,.2f} | {a:,.2f} | {b:,.2f} | {a/b:.3f}× |')
lines += ['',
 '生产 profile 从本轮开始时保存的工作区重建修改前对照，每个等级交替运行 before/after 五轮，每轮 20 个样本。下表取 100 个样本均值，单位 Mcycles。Double-scalar 是完整 KeyGen 类别，含 endomorphism 内的矩阵计算、输入准备、打包和转换，以及其他双标量作用域；每次 KeyGen 均为六个计时作用域。Full 含随机整数表示流程，其轮间波动见原始数据。','',
 '| 等级 | Double-scalar 修改前 | Double-scalar 修改后 | 耗时下降 | 修改后 KeyGen Full |',
 '| --- | --- | --- | --- | --- |']
for lvl,label in ((1,'I'),(3,'III'),(5,'V')):
 p=summary[str(lvl)]['profiles']; a=p['before']['keygen/double_scalar_multiplication']['mean']; b=p['after']['keygen/double_scalar_multiplication']['mean']; total=p['after']['keygen/full']['mean']; lines.append(f'| {label} | {a/1e6:.3f} | {b/1e6:.3f} | {(1-b/a)*100:.2f}% | {total/1e6:.3f} |')
lines += ['',
 '### Level V 范围与调用审查','',
 '`[Kp]` 表示每个 carried 实部/虚部在 `[0,Kp)`。倍点和加法的状态入口/出口均为 `[2p]`，Hadamard 的差使用 `+2p`，得到 `[4p]`。最大乘法为 `[4p]×[4p]`，`AB=16`；使用普通 `fp2_mul` 将虚部可能的 `[3p]` 收回 `[2p]`。平方采用 `fp2_sqr4p`，输出 `[2p]`。通用倍点及 E0 倍点的每个式子已在代码旁标注范围。','',
 'Level V 的 `R=2^867`、`R/p≈27.6143`。乘法实部绝对分子 `<16p²`，虚部 `<32p²`；带 `4p` 偏置的平方实部 `<36p²`、虚部 `<32p²`，REDC 后均 `<3p`，一次减 `2p` 即闭合到 `[2p]`。所有最大 `[8p]` 字段内加减结果都 `<R`，carry 后每个 limb `<2^51`。整数界限和逐式推导见归档。','',
 '生产双标量调用序列现在在三个等级相同：六实例用 4+2，三实例用 2+1，单实例用 1x4，八实例用八路 biscalar。Level III 的旧 `fp8_t` xADD/xDBL 接口统一命名为 `4x1x2x1w`，相关 HD 调用和测试已同步。剩余四实例 xMUL 差异对应既有调优：I 采用八路入口的四个有效结果，III/V 采用两次两路；Level V 的范围收缩与专用平方也有实际范围依据。','',
 '验证：Release 全部 62 项 CTest 通过，包括三等级 GF/EC/HD、KAT、协议往返和生产输入 oracle。新增检查覆盖四种标量奇偶组合、零/一位标量、协议长位宽、七类接近 p/2p 的输入、非规范代表、全部输出别名，以及 E0/非 E0 混合曲线。三个等级生产测试捕获每次 KeyGen 的一个四路批次和一个短位宽两路尾批，并逐一比较六个结果。','',
 '[完整范围推导、构建与审查记录](performance-data/2026-10-04-xdbmul4-integration/README.md)、[原始命令与日志](performance-data/2026-10-04-xdbmul4-integration/records.json)、[源码/二进制指纹](performance-data/2026-10-04-xdbmul4-integration/environment.json)、[未舍入汇总](performance-data/2026-10-04-xdbmul4-integration/summary.json)、[独立校验](performance-data/2026-10-04-xdbmul4-integration/validation.json)。','']
section='\n'.join(lines)
(out/'results.md').write_text(section.replace('performance-data/2026-10-04-xdbmul4-integration/',''))
root=out.parents[1]; perf=root/'performance.md'; txt=perf.read_text(); marker='## xDBLMUL 四路内核集成后（2026-10-04）'; pos=txt.find(marker)
if pos>=0:txt=txt[:pos].rstrip()+'\n\n'
else:txt=txt.rstrip()+'\n\n'
txt=txt.replace('本节根据当前源码重新测量 Level I、III、V 的组件 profile，分别记录 KeyGen、Encrypt、Decrypt 的 ASM 和向量化耗时、占比及加速比。','本节记录四路内核集成前的 2026-10-04 源码快照：Level I、III、V 的 KeyGen、Encrypt、Decrypt 组件 profile。集成后的新测量见文末“xDBLMUL 四路内核集成后”部分。',1)
txt=txt.replace('两侧均采用原生 Montgomery 域输入和完整输出；域转换放在计时外，计时包含打包、准备、标量重编码、归一化和输出写回。','两侧均采用原生 Montgomery 域输入和完整输出，域转换放在计时外。xMUL、旧四路及八路 xDBLMUL 入口包含内部打包；1x4/2x4 与 packed 四路入口的输入准备在计时外，计时包含重编码、内核运算和输出写回。',1)
txt=txt.replace('## ASM 与 AVX-512 对比\n','## ASM 与 AVX-512 对比（集成前快照）\n',1)
txt=txt.replace('## 论文所需 benchmark：当前源码重测','## 论文所需 benchmark：集成前源码快照',1)
txt=txt.replace('本次文档使用本轮重建和重测的结果，共 342 次测量调用：','上述集成前快照包含 342 次测量调用：',1)
txt=txt.replace('本轮覆盖和表格行数见','集成前快照的覆盖和表格行数见',1)
perf.write_text(txt+section)
print('generated summary.json, results.md, performance.md')
