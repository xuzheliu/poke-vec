# POKÉ 性能记录与论文 Benchmark

## ASM 与 AVX-512 对比

本节根据当前源码重新测量 Level I、III、V 的组件 profile，分别记录 KeyGen、Encrypt、Decrypt 的 ASM 和向量化耗时、占比及加速比。
ASM 使用匹配协议源码 [poke_modified.c](src/poke/ref/pokex/poke_modified.c)，通过 `POKE_BUILD_TYPE=asm`、`POKE_MATCHED_BASELINE=ON`、`POKE_COMPONENT_PROFILE=ON` 构建。
其 Fp/Fp² 运算使用 BMI2/ADX 汇编。AVX-512 使用各等级的向量协议源码，向量后端依次为 `r51p431`、`r51p648`、`r51p863`；两侧采用匹配的协议工作量。

### 数据与统计口径

| 等级 | 测量日期 | 数据来源 |
|---|---|---|
| I | 2026-10-07 | [本轮重测数据](performance-data/2026-10-07-lazy-reduction/README.md) |
| III | 2026-10-07 | [本轮重测数据](performance-data/2026-10-07-lazy-reduction/README.md) |
| V | 2026-10-07 | [本轮重测数据](performance-data/2026-10-07-lazy-reduction/README.md) |

平台为原生 Linux（Ubuntu 26.04.1 LTS、Linux 7.0）、AMD Ryzen 7 9700X，绑定 CPU 7，SMT 和 boost 关闭。
编译器为 Clang 21.1.8，Release 使用 `-O3 -march=native -mtune=native -funroll-loops -fno-vectorize -fno-slp-vectorize`。
每个等级、每个实现运行十轮；每个进程先预热 8 轮完整协议往返，再对每项操作采集 101 个插桩样本。表格使用全部 1,010 次插桩执行的算术均值。
归档基于 HEAD `ff3c080` 加当前工作区 lazy reduction 与 change of basis 修改；实际源码差异见 [source.patch](performance-data/2026-10-07-lazy-reduction/source.patch)，源码与二进制指纹见 [environment.json](performance-data/2026-10-07-lazy-reduction/environment.json)。

所有实现均在预热前采用受控装载：从 2 MiB 块分配代码后备存储，保持指令字节和原虚拟地址，并逐次校验。该方法不表示计时期间保留完整大页页表映射。

耗时单位为 **Mcycles**，沿用论文显示方式：原始 TSC ticks 除以 10⁶。TSC 计数与实际 CPU 核心周期有不同的计时含义。
ASM 占比和 AVX-512 占比分别用该类别耗时除以各自对应阶段的 Full；加速比为 **ASM 耗时 / AVX-512 耗时**，大于 1 表示向量实现更快。
所有比值均由未作表格舍入的数值计算，再显示为三位小数的耗时和两位小数的百分比、加速比。

类别沿用论文：`Other = integer_modular_inversion + hash_xof + other_uninstrumented`。
[profile 驱动](src/poke/ref/pokex/test/poke-component-profile.c)检查加解密往返和预期调用次数；[统计器](src/poke/ref/pokex/poke_component_profile.c)抑制嵌套计时，使各类别互不重叠。
未舍入的各类别之和等于 Full，表格舍入可能产生末位差异；打包、转换和准备工作按其所在的计时作用域归入对应类别，其余工作归入 Other。
Full 是插桩执行的均值，可与论文的完整协议 benchmark 区分：后者使用未插桩运行的中位数。

### 三个等级的阶段总耗时

| 等级 | 阶段 | ASM (Mcycles) | AVX-512 (Mcycles) | ASM/AVX-512 |
|---|---|---:|---:|---:|
| I | KeyGen | 81.712 | 33.896 | 2.41× |
| I | Encrypt | 19.460 | 6.338 | 3.07× |
| I | Decrypt | 24.373 | 9.525 | 2.56× |
| III | KeyGen | 306.171 | 109.280 | 2.80× |
| III | Encrypt | 77.840 | 18.938 | 4.11× |
| III | Decrypt | 92.940 | 32.676 | 2.84× |
| V | KeyGen | 692.671 | 278.984 | 2.48× |
| V | Encrypt | 166.293 | 44.823 | 3.71× |
| V | Decrypt | 199.424 | 73.874 | 2.70× |

### Level I

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 12.485 | 15.28 | 12.584 | 37.13 | 0.99× |
| KeyGen | 3-isogeny 链 | 4.154 | 5.08 | 1.839 | 5.42 | 2.26× |
| KeyGen | (2,2)-isogeny 链 | 11.421 | 13.98 | 2.940 | 8.67 | 3.88× |
| KeyGen | 挠点基生成 | 4.033 | 4.94 | 4.133 | 12.19 | 0.98× |
| KeyGen | Weil 配对与离散对数 | 23.366 | 28.60 | 5.441 | 16.05 | 4.29× |
| KeyGen | 双标量乘 | 13.956 | 17.08 | 2.851 | 8.41 | 4.89× |
| KeyGen | 标量乘 | 11.680 | 14.29 | 3.237 | 9.55 | 3.61× |
| KeyGen | Other | 0.617 | 0.76 | 0.871 | 2.57 | 0.71× |
| KeyGen | **Full** | 81.712 | 100.00 | 33.896 | 100.00 | 2.41× |
| Encrypt | 3-isogeny 链 | 10.013 | 51.45 | 3.992 | 62.97 | 2.51× |
| Encrypt | 双标量乘 | 5.723 | 29.41 | 1.280 | 20.19 | 4.47× |
| Encrypt | 标量乘 | 3.481 | 17.89 | 0.920 | 14.51 | 3.78× |
| Encrypt | Other | 0.243 | 1.25 | 0.147 | 2.32 | 1.65× |
| Encrypt | **Full** | 19.460 | 100.00 | 6.338 | 100.00 | 3.07× |
| Decrypt | (2,2)-isogeny 链 | 11.422 | 46.86 | 2.937 | 30.83 | 3.89× |
| Decrypt | 挠点基生成 | 3.914 | 16.06 | 3.927 | 41.23 | 1.00× |
| Decrypt | Weil 配对与离散对数 | 4.707 | 19.31 | 1.264 | 13.27 | 3.73× |
| Decrypt | 双标量乘 | 1.670 | 6.85 | 0.339 | 3.56 | 4.92× |
| Decrypt | 标量乘 | 2.539 | 10.42 | 0.748 | 7.86 | 3.39× |
| Decrypt | Other | 0.122 | 0.50 | 0.309 | 3.25 | 0.39× |
| Decrypt | **Full** | 24.373 | 100.00 | 9.525 | 100.00 | 2.56× |

### Level III

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 45.350 | 14.81 | 42.695 | 39.07 | 1.06× |
| KeyGen | 3-isogeny 链 | 17.388 | 5.68 | 5.393 | 4.94 | 3.22× |
| KeyGen | (2,2)-isogeny 链 | 44.048 | 14.39 | 9.381 | 8.58 | 4.70× |
| KeyGen | 挠点基生成 | 15.721 | 5.13 | 15.787 | 14.45 | 1.00× |
| KeyGen | Weil 配对与离散对数 | 91.025 | 29.73 | 16.445 | 15.05 | 5.54× |
| KeyGen | 双标量乘 | 45.639 | 14.91 | 8.065 | 7.38 | 5.66× |
| KeyGen | 标量乘 | 44.976 | 14.69 | 8.848 | 8.10 | 5.08× |
| KeyGen | Other | 2.024 | 0.66 | 2.665 | 2.44 | 0.76× |
| KeyGen | **Full** | 306.171 | 100.00 | 109.280 | 100.00 | 2.80× |
| Encrypt | 3-isogeny 链 | 41.576 | 53.41 | 12.157 | 64.19 | 3.42× |
| Encrypt | 双标量乘 | 21.997 | 28.26 | 3.691 | 19.49 | 5.96× |
| Encrypt | 标量乘 | 13.478 | 17.31 | 2.643 | 13.96 | 5.10× |
| Encrypt | Other | 0.790 | 1.01 | 0.447 | 2.36 | 1.77× |
| Encrypt | **Full** | 77.840 | 100.00 | 18.938 | 100.00 | 4.11× |
| Decrypt | (2,2)-isogeny 链 | 44.020 | 47.36 | 9.276 | 28.39 | 4.75× |
| Decrypt | 挠点基生成 | 14.981 | 16.12 | 15.250 | 46.67 | 0.98× |
| Decrypt | Weil 配对与离散对数 | 17.501 | 18.83 | 4.032 | 12.34 | 4.34× |
| Decrypt | 双标量乘 | 6.281 | 6.76 | 0.888 | 2.72 | 7.07× |
| Decrypt | 标量乘 | 9.759 | 10.50 | 2.213 | 6.77 | 4.41× |
| Decrypt | Other | 0.397 | 0.43 | 1.016 | 3.11 | 0.39× |
| Decrypt | **Full** | 92.940 | 100.00 | 32.676 | 100.00 | 2.84× |

### Level V

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 117.580 | 16.97 | 119.934 | 42.99 | 0.98× |
| KeyGen | 3-isogeny 链 | 37.426 | 5.40 | 12.789 | 4.58 | 2.93× |
| KeyGen | (2,2)-isogeny 链 | 95.549 | 13.79 | 22.529 | 8.08 | 4.24× |
| KeyGen | 挠点基生成 | 34.055 | 4.92 | 33.906 | 12.15 | 1.00× |
| KeyGen | Weil 配对与离散对数 | 195.218 | 28.18 | 41.767 | 14.97 | 4.67× |
| KeyGen | 双标量乘 | 111.040 | 16.03 | 20.857 | 7.48 | 5.32× |
| KeyGen | 标量乘 | 97.768 | 14.11 | 21.874 | 7.84 | 4.47× |
| KeyGen | Other | 4.035 | 0.58 | 5.330 | 1.91 | 0.76× |
| KeyGen | **Full** | 692.671 | 100.00 | 278.984 | 100.00 | 2.48× |
| Encrypt | 3-isogeny 链 | 89.064 | 53.56 | 28.213 | 62.94 | 3.16× |
| Encrypt | 双标量乘 | 46.488 | 27.96 | 8.887 | 19.83 | 5.23× |
| Encrypt | 标量乘 | 29.165 | 17.54 | 6.841 | 15.26 | 4.26× |
| Encrypt | Other | 1.576 | 0.95 | 0.883 | 1.97 | 1.79× |
| Encrypt | **Full** | 166.293 | 100.00 | 44.823 | 100.00 | 3.71× |
| Decrypt | (2,2)-isogeny 链 | 95.523 | 47.90 | 22.509 | 30.47 | 4.24× |
| Decrypt | 挠点基生成 | 32.354 | 16.22 | 32.130 | 43.49 | 1.01× |
| Decrypt | Weil 配对与离散对数 | 36.412 | 18.26 | 8.964 | 12.13 | 4.06× |
| Decrypt | 双标量乘 | 13.112 | 6.57 | 2.550 | 3.45 | 5.14× |
| Decrypt | 标量乘 | 21.233 | 10.65 | 5.687 | 7.70 | 3.73× |
| Decrypt | Other | 0.789 | 0.40 | 2.035 | 2.75 | 0.39× |
| Decrypt | **Full** | 199.424 | 100.00 | 73.874 | 100.00 | 2.70× |

## 论文所需 benchmark：当前源码重测

本节按远端论文 `main` 的 `a422e1d` 快照所需的字段、曲线、theta 链、协议和比较实验记录本轮测量。

本轮从 HEAD `ff3c080` 加当前工作区的 lazy reduction 与 change of basis 修改重新构建字段、曲线、完整链、匹配 ASM/AVX 协议和组件 profile。原始协议、Matched C、C profile 与 AVXSIKE 保留各表注明的归档；本轮源码差异和指纹见 [测量记录](performance-data/2026-10-07-lazy-reduction/README.md)。
平台、编译器、绑定 CPU 和频率控制与前文 profile 相同。表中的日期均为 2026 年，采用北京时间。

所有测量采用前文的受控代码装载，并保存完整执行段校验值和调度记录。字段主表使用下述固定栈与 64 偏移集合，报告 **192 个批次每调用均值的中位数**：每个入口先预热 1,000 次，再计时 100,000 次连续调用。
曲线每进程、每入口预热 8 次，随后记录 101 个原始入口区间；10 轮合并后报告 **1,010 个原始区间的中位数**，按各入口实际有效实例数折算。
完整 theta 链每侧、每进程预热 8 条链，再采集 101 条链；10 轮合并后报告 **1,010 条链的中位数**。
协议每进程预热 8 轮完整往返，再记录每项 101 次执行；10 轮合并后报告 **1,010 次单次执行的中位数**。profile 采用前文的 1,010 次算术均值。
协议沿用正常随机输入，各实现独立采样；KeyGen 的随机重试工作量计入耗时。全部单次原始样本、各轮分布和前段/后段统计保存在本轮归档。
本节的 **cycles** 沿用论文标签，数值来自原始 TSC ticks；**Mcycles = TSC ticks / 10⁶**。
批量例程同时列出完整调用和每个有效实例耗时，加速比使用 ASM 单实例耗时除以向量每实例耗时。

### 论文项目与数据来源

| 论文表格或正文项目 | 本文件记录 | 最新数据 |
| --- | --- | --- |
| field-benchmarks | Fp/Fp² mul、sqr，各布局 | 10-07 |
| cubical-level1、cubical-higher-levels | 2/4/8 路及 direct、mixed、fused 变体 | 10-07 |
| xonly-level1、xonly-higher-levels | xMUL、xDBLMUL、七/八输出 biscalar | 10-07 |
| curve-other | ladder3pt、六点评估的 3-isogeny 链 | 10-07 |
| ec_dlog_weil 完整调用 | 5/35 两种阶的完整配对及离散对数 | 10-07 |
| theta-chain | 完整 (2,2)-isogeny 链 | 10-07 |
| protocol-matched | Public、ASM、AVX-512 的 K/E/D | 10-07 |
| profile-level1 | 前文三个等级的组件 profile | 10-07 |
| cross-level | 各例程及协议向量化区域的加速比 | 按上述项目重新计算 |
| theta-compare、gluing-comparison | DBLW、ADDComponents、GluingEval、generic codomain | 10-07 |
| 字段正文 | Level V 的 K=2/4/8 平方、RADIX-51/52 | 10-07 |
| 性能正文的 AVXSIKE 比较 | p434/p503/p610/p751 的 KEM | 10-06 |
| POKÉ ASM / AVXSIKE 所用 ASM 底层 | 相同 limb 的 p431/p434 Fp/Fp²、GCC 对照及邻近位长参考 | 10-07 |

本轮数据用于后续论文 benchmark 更新。四实例 xMUL 使用当前 `xMUL_4x1x2x1w` 入口；协议组件 profile 同时覆盖当前生产四路及四加二路调用。
三个等级的匹配 ASM/AVX 协议、profile、完整链均使用本轮重测，分别使用未插桩单次执行中位数和插桩均值。Matched C 保留此前注明的测量。K+E+D 为三个操作统计值之和。

### 有限域 mul 与 sqr

每实例指一个 Fp 或 Fp² 元素；ASM 行为单元素调用。

| 等级 | 入口 | 实现 | 实例数 | cycles/call | cycles/实例 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | fp_mul | ASM | 1 | 97.03 | 97.03 | 1.00× | 10-07 |
| I | fpmul_mont_8x1w | AVX-512 | 8 | 186.27 | 23.28 | 4.17× | 10-07 |
| I | fp4_mont_mul | AVX-512 | 4 | 191.26 | 47.81 | 2.03× | 10-07 |
| I | fp2_mul | ASM | 1 | 302.11 | 302.11 | 1.00× | 10-07 |
| I | fp2_mul_8x1x1w | AVX-512 | 8 | 517.52 | 64.69 | 4.67× | 10-07 |
| I | fp2_mul_4x2x1w | AVX-512 | 4 | 351.30 | 87.83 | 3.44× | 10-07 |
| I | fp2_mul_2x2x2w | AVX-512 | 2 | 343.54 | 171.77 | 1.76× | 10-07 |
| I | fp2_sqr | ASM | 1 | 215.74 | 215.74 | 1.00× | 10-07 |
| I | fp2_sqr_8x1x1w | AVX-512 | 8 | 399.62 | 49.95 | 4.32× | 10-07 |
| I | fp2_sqr_4x2x1w | AVX-512 | 4 | 242.18 | 60.54 | 3.56× | 10-07 |
| I | fp2_sqr_2x2x2w | AVX-512 | 2 | 250.68 | 125.34 | 1.72× | 10-07 |
| III | fp_mul | ASM | 1 | 249.55 | 249.55 | 1.00× | 10-07 |
| III | fpmul_mont_8x1w | AVX-512 | 8 | 313.32 | 39.16 | 6.37× | 10-07 |
| III | fp4_mont_mul | AVX-512 | 4 | 363.14 | 90.79 | 2.75× | 10-07 |
| III | fp2_mul | ASM | 1 | 761.76 | 761.76 | 1.00× | 10-07 |
| III | fp2_mul_8x1x1w | AVX-512 | 8 | 1,095.42 | 136.93 | 5.56× | 10-07 |
| III | fp2_mul_4x2x1w | AVX-512 | 4 | 621.96 | 155.49 | 4.90× | 10-07 |
| III | fp2_mul_2x2x2w | AVX-512 | 2 | 623.94 | 311.97 | 2.44× | 10-07 |
| III | fp2_sqr | ASM | 1 | 531.30 | 531.30 | 1.00× | 10-07 |
| III | fp2_sqr_8x1x1w | AVX-512 | 8 | 689.64 | 86.21 | 6.16× | 10-07 |
| III | fp2_sqr_4x2x1w | AVX-512 | 4 | 387.52 | 96.88 | 5.48× | 10-07 |
| III | fp2_sqr_2x2x2w | AVX-512 | 2 | 434.76 | 217.38 | 2.44× | 10-07 |
| V | fp_mul | ASM | 1 | 413.85 | 413.85 | 1.00× | 10-07 |
| V | fpmul_mont_8x1w | AVX-512 | 8 | 547.66 | 68.46 | 6.05× | 10-07 |
| V | fp4_mont_mul | AVX-512 | 4 | 524.74 | 131.19 | 3.15× | 10-07 |
| V | fp2_mul | ASM | 1 | 1,304.40 | 1,304.40 | 1.00× | 10-07 |
| V | fp2_mul_8x1x1w | AVX-512 | 8 | 1,817.45 | 227.18 | 5.74× | 10-07 |
| V | fp2_mul_4x2x1w | AVX-512 | 4 | 1,052.38 | 263.09 | 4.96× | 10-07 |
| V | fp2_mul_2x2x2w | AVX-512 | 2 | 942.39 | 471.20 | 2.77× | 10-07 |
| V | fp2_sqr | ASM | 1 | 871.64 | 871.64 | 1.00× | 10-07 |
| V | fp2_sqr_8x1x1w | AVX-512 | 8 | 1,185.70 | 148.21 | 5.88× | 10-07 |
| V | fp2_sqr_4x2x1w | AVX-512 | 4 | 691.57 | 172.89 | 5.04× | 10-07 |
| V | fp2_sqr_2x2x2w | AVX-512 | 2 | 604.27 | 302.13 | 2.88× | 10-07 |

字段采用固定地址的 8 MiB 专用栈和保护区，核验大页后备存储；覆盖 4 KiB 页内全部 64 个缓存行偏移，每个偏移独立启动三轮，第二轮使用哈希相同的副本。每入口预热 1,000 次，再测 100,000 次连续调用；报告 **192 个批次每调用均值的中位数**（每入口 19,200,000 次正式调用），全部布局均保留。

V 级 `fp4_mont_mul` 三轮布局中位数为 524.761, 524.881, 524.459 TSC ticks，跨轮极差 0.0804%；全集合中位数 524.741，各布局范围 523.47–686.61。稳定性判断针对预先规定的布局集合。[本轮设置与命令](performance-data/2026-10-07-lazy-reduction/README.md)、[完整布局分布](performance-data/2026-10-07-lazy-reduction/fields/stability.json)。

Fp 8×1 的本次计时链输出为三个等级均 `<2p`；ASM 全等级 `<p`。V 的正式入口直接完成 Montgomery 乘法。输入乘积 `<pR` 时返回 `<2p`，完整宽输入契约下返回 `<7p`。本表三个等级均从规范输入开始；固定乘数乘法链及连续平方链保持 `<2p`，入口均包含乘法与 Montgomery 约减。Fp² 与曲线调用点按所需范围负责条件减法。

### Fp 8×1 的稳定性与跨等级解释

V 的正式入口 `fpmul_mont_8x1w` 直接执行乘法与 Montgomery 约减。三等级 Fp² 主乘平方入口传播自然输出范围；`2x4x1w` 混合收尾保留宽输出，由曲线调用点在需要时收缩。曲线侧 A/3 的乘积界 `<pR`，直接得到 `<2p`。

| 等级 | ticks/call 中位数 | ticks/call 均值 | 保留的布局范围 | 中位数加速比 | 均值加速比 | 同轮同偏移加速比范围 |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| I | 186.271 | 191.247 | 183.78–235.72 | 4.17× | 4.06× | 3.29–4.26× |
| III | 313.319 | 323.577 | 312.24–400.43 | 6.37× | 6.17× | 4.98–6.40× |
| V | 547.659 | 568.901 | 545.48–656.27 | 6.05× | 5.83× | 5.18–6.08× |

上述值来自 64 个偏移 × 3 轮的完整集合，全部布局保留。汇总中位数和均值均给出 III > V > I；单个布局的 III/V 加速比范围存在重叠。跨等级排序使用相同的计时链和统计口径；范围修正由调用者承担。

此前 35.20% 是旧 canonical 包装与旧 lazy 核心在诊断链上的配对差值比例。该包装现已移除；旧数据保留在此前归档，当前表格采用新入口的实际重测值。

[入口调整、范围证明和验证](performance-data/2026-10-07-lazy-reduction/README.md)、[完整布局统计](performance-data/2026-10-07-lazy-reduction/fields/stability.json)、[逐项加速比](performance-data/2026-10-07-lazy-reduction/layout-ratios.json)。

### Level V 平方的输入范围

K 表示入口接受的各分量上界 Kp。计时采用连续平方依赖链，输出保持 <2p，K=4/8 的输入范围由归档中的字段范围测试覆盖。
K=2/4/8 是不同的输入契约；下面分别给出 8×1×1 和 4×2×1 的完整调用及每元素耗时，数据日期为 10-07。

| K | 8×1×1 cycles/call | cycles/Fp² | 4×2×1 cycles/call | cycles/Fp² |
| --- | --- | --- | --- | --- |
| 2 | 1,186.48 | 148.31 | 707.97 | 176.99 |
| 4 | 1,185.94 | 148.24 | 691.70 | 172.93 |
| 8 | 1,185.70 | 148.21 | 691.57 | 172.89 |

### Level I RADIX-51 与 RADIX-52

下表单位为 cycles/Fp²，数据日期为 10-07。RADIX-52 每个进程、每入口预热 8 个批次，每轮 21 个批次、每批 10,000 次调用；每个栈位置先取 21 个批次均值的中位数，再对三轮全部 64 个栈位置的 192 个值取中位数，数值按元素折算。栈控制和偏移集合与 RADIX-51 相同。

| 入口 | RADIX-51 | RADIX-52 | RADIX-52/RADIX-51 |
| --- | --- | --- | --- |
| fp2_mul_8x1x1w | 64.69 | 90.28 | 1.40× |
| fp2_sqr_8x1x1w | 49.95 | 71.63 | 1.43× |
| fp2_mul_4x2x1w | 87.83 | 95.99 | 1.09× |

### ec_dlog_weil 完整调用

本表补测 `ec_dlog_weil_5`、`ec_dlog_weil_35` 的完整调用，ASM 列为标量入口，AVX-512 列为对应的 `*_pairing_parallel` 入口；标量 Fp/Fp² 使用 BMI2/ADX 汇编。
两侧均从普通 `ec_basis_t` / `ec_curve_t` 输入开始，包含输入副本、输出初始化、完整 Weil 配对、字段离散对数、标量重构及输出写回；向量入口内部的表示转换也计入耗时。
fixture 构造和计时后的 checksum 位于计时外，四个标量输出均被消费。每次完整调用返回四个标量，下表直接报告完整调用耗时。
fixture 为 E0，5 型使用 `BASIS_C` / `FIVEpF`，35 型使用 `BASIS_CHALLENGE` / `THREE_FIVE_pF`。
本表使用普通输入接口；前文协议组件 profile 对应实际协议的 `*_pairing_parallel_51` 输入接口。

数据日期为 10-07，平台和编译设置与前文相同。本次新建 Release 构建目录，每个等级运行十轮；每入口每进程预热 8 次，随后记录 101 个单次调用样本。
表中合并原始样本后取 1,010 次完整调用的中位数，加速比由该汇总值计算。原始单位为 TSC ticks，表中沿用 cycles/call 标签。

| 等级 | 完整操作 | ASM cycles/call | AVX-512 cycles/call | ASM/AVX |
| --- | --- | --- | --- | --- |
| I | ec_dlog_weil_5 | 4,848,819.00 | 1,359,260.00 | 3.57× |
| I | ec_dlog_weil_35 | 17,781,872.00 | 5,527,822.00 | 3.22× |
| III | ec_dlog_weil_5 | 16,288,776.00 | 4,336,522.00 | 3.76× |
| III | ec_dlog_weil_35 | 64,773,375.00 | 16,683,900.00 | 3.88× |
| V | ec_dlog_weil_5 | 38,076,513.00 | 9,603,189.00 | 3.96× |
| V | ec_dlog_weil_35 | 142,060,587.00 | 42,170,975.00 | 3.37× |

三个等级的曲线正确性检查 3/3 和独立 smoke 均通过；每轮 5/35 型的四个标量均与标量 oracle 一致，计时输出 checksum 也一致。
[dlog 原始命令与日志](performance-data/2026-10-07-lazy-reduction/dlog/records.json)、[环境与源码指纹](performance-data/2026-10-07-lazy-reduction/dlog/environment.json)、[未作表格舍入的汇总](performance-data/2026-10-07-lazy-reduction/dlog/summary.json)、[独立校验](performance-data/2026-10-07-lazy-reduction/dlog/validation.json)。

### Cubical ladder

输入采用协议 Weil 配对 fixture；实例指一条有向 ladder。`cladder2x` 和 direct 的原始批量为五对、十条 ladder，下表按一次双 ladder 调用折算；4/8 路保留其完整调用。
数据日期为 10-07，加速比沿用论文的 `ref_biext_2x` 每条 ladder 基线。

| 等级 | 入口 | 实例数 | cycles/call | cycles/ladder | ASM/AVX |
| --- | --- | --- | --- | --- | --- |
| I | ASM | 1 | 1,329,551.60 | 1,329,551.60 | 1.00× |
| I | cladder2x | 2 | 649,982.40 | 324,991.20 | 4.09× |
| I | cladder2x_mixed | 2 | 802,119.20 | 401,059.60 | 3.32× |
| I | cladder2x_direct | 2 | 1,162,876.00 | 581,438.00 | 2.29× |
| I | cladder4x | 4 | 1,388,444.00 | 347,111.00 | 3.83× |
| I | cladder8x | 8 | 2,247,662.00 | 280,957.75 | 4.73× |
| III | ASM | 1 | 4,894,168.20 | 4,894,168.20 | 1.00× |
| III | cladder2x | 2 | 1,973,647.80 | 986,823.90 | 4.96× |
| III | cladder2x_direct | 2 | 2,816,738.60 | 1,408,369.30 | 3.48× |
| III | cladder4x | 4 | 3,751,246.00 | 937,811.50 | 5.22× |
| III | cladder8x | 8 | 6,569,649.00 | 821,206.12 | 5.96× |
| V | ASM | 1 | 10,943,760.60 | 10,943,760.60 | 1.00× |
| V | cladder2x | 2 | 5,142,483.00 | 2,571,241.50 | 4.26× |
| V | cladder2x_direct | 2 | 6,622,051.00 | 3,311,025.50 | 3.31× |
| V | cladder4x | 4 | 9,687,017.00 | 2,421,754.25 | 4.52× |
| V | cladder8x | 8 | 16,069,459.00 | 2,008,682.38 | 5.45× |
| I (R52) | ASM | 1 | 2,962,860.00 | 2,962,860.00 | 1.00× |
| I (R52) | cladder2x | 2 | 972,306.00 | 486,153.00 | 6.09× |
| I (R52) | cladder2x_fused | 2 | 969,387.60 | 484,693.80 | 6.11× |
| I (R52) | cladder2x_direct | 2 | 1,531,213.80 | 765,606.90 | 3.87× |
| I (R52) | cladder4x | 4 | 1,706,086.00 | 426,521.50 | 6.95× |
| I (R52) | cladder8x | 8 | 3,122,251.00 | 390,281.38 | 7.59× |

### xMUL 与 xDBLMUL

标量位长依次为 I: 128、III: 192、V: 256 bit，fixture 为 E0。
两侧均采用原生 Montgomery 域输入和完整输出，域转换放在计时外。xMUL 计入准备和输出；xDBLMUL 沿用当前驱动：预先生成 P+Q，标量侧保留重编码、状态初始化、主循环和输出，双路向量侧的归一化输入预先提供。各布局更细的准备边界见归档源码。
七输出 biscalar 仍执行完整八路计算，按七个有效结果折算；四实例与八实例使用各自的有效输出数。

v3 行按四次标量 xMULv3 的每实例耗时比较，标量与向量均输出主点及 successor。active1/2 和七输出行仍执行各自完整四/八路例程，只按实际有效输出折算。

| 等级 | 入口 | 有效输出 | cycles/call | cycles/输出 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- | --- |
| I | scalar_xMULv2_1x | 1 | 448,001.00 | 448,001.00 | 1.00× | 10-07 |
| I | xMUL_2x4x1x1w | 2 | 224,371.00 | 112,185.50 | 3.99× | 10-07 |
| I | xMUL_4x1x2x1w | 4 | 465,994.00 | 116,498.50 | 3.85× | 10-07 |
| I | xMUL_8x1x1x1w | 8 | 801,648.00 | 100,206.00 | 4.47× | 10-07 |
| I | scalar_xMULv3_4calls | 4 | 6,262,552.00 | 1,565,638.00 | 1.00× | 10-07 |
| I | vector_xMULv3_4x1x2x1w | 4 | 1,634,950.00 | 408,737.50 | 3.83× | 10-07 |
| I | scalar_xDBLMUL_1x | 1 | 646,722.00 | 646,722.00 | 1.00× | 10-07 |
| I | scalar_xDBLMUL_2x | 2 | 1,293,881.00 | 646,940.50 | 1.00× | 10-07 |
| I | xDBLMUL_1x_4x2x1w | 1 | 291,612.00 | 291,612.00 | 2.22× | 10-07 |
| I | xDBLMUL_1x4x2x1w | 1 | 179,360.00 | 179,360.00 | 3.61× | 10-07 |
| I | xDBLMUL_2x_4x2x1w | 2 | 533,729.00 | 266,864.50 | 2.42× | 10-07 |
| I | xDBLMUL_2x4x1x1w | 2 | 285,836.00 | 142,918.00 | 4.53× | 10-07 |
| I | xDBLMUL_4x_active1 | 1 | 759,620.00 | 759,620.00 | 0.85× | 10-07 |
| I | xDBLMUL_4x_active2 | 2 | 759,601.00 | 379,800.50 | 1.70× | 10-07 |
| I | xDBLMUL_4x_4x2x1w | 4 | 759,772.00 | 189,943.00 | 3.40× | 10-07 |
| I | xDBLMUL_4x2x1x1w | 4 | 585,067.00 | 146,266.75 | 4.42× | 10-07 |
| I | xDBLMUL_6x_2+2+2 | 6 | 857,926.00 | 142,987.67 | 4.52× | 10-07 |
| I | xDBLMUL_6x_4+2 | 6 | 870,884.00 | 145,147.33 | 4.46× | 10-07 |
| I | vec_biscalar_7of8 | 7 | 1,175,188.00 | 167,884.00 | 3.85× | 10-07 |
| I | vec_biscalar_8x1w | 8 | 1,174,998.00 | 146,874.75 | 4.40× | 10-07 |
| III | scalar_xMULv2_1x | 1 | 1,726,910.00 | 1,726,910.00 | 1.00× | 10-07 |
| III | xMUL_2x4x1x1w | 2 | 665,456.00 | 332,728.00 | 5.19× | 10-07 |
| III | xMUL_4x1x2x1w | 4 | 1,296,218.00 | 324,054.50 | 5.33× | 10-07 |
| III | xMUL_8x1x1x1w | 8 | 2,344,011.00 | 293,001.38 | 5.89× | 10-07 |
| III | scalar_xMULv3_4calls | 4 | 6,687,525.00 | 1,671,881.25 | 1.00× | 10-07 |
| III | vector_xMULv3_4x1x2x1w | 4 | 1,308,150.00 | 327,037.50 | 5.11× | 10-07 |
| III | scalar_xDBLMUL_1x | 1 | 2,321,743.00 | 2,321,743.00 | 1.00× | 10-07 |
| III | scalar_xDBLMUL_2x | 2 | 4,645,462.00 | 2,322,731.00 | 1.00× | 10-07 |
| III | xDBLMUL_1x_4x2x1w | 1 | 834,100.00 | 834,100.00 | 2.78× | 10-07 |
| III | xDBLMUL_1x4x2x1w | 1 | 446,994.00 | 446,994.00 | 5.19× | 10-07 |
| III | xDBLMUL_2x_4x2x1w | 2 | 1,634,000.00 | 817,000.00 | 2.84× | 10-07 |
| III | xDBLMUL_2x4x1x1w | 2 | 852,758.00 | 426,379.00 | 5.45× | 10-07 |
| III | xDBLMUL_4x_active1 | 1 | 2,069,670.00 | 2,069,670.00 | 1.12× | 10-07 |
| III | xDBLMUL_4x_active2 | 2 | 2,070,810.00 | 1,035,405.00 | 2.24× | 10-07 |
| III | xDBLMUL_4x_4x2x1w | 4 | 2,069,632.00 | 517,408.00 | 4.49× | 10-07 |
| III | xDBLMUL_4x2x1x1w | 4 | 1,711,349.00 | 427,837.25 | 5.43× | 10-07 |
| III | xDBLMUL_6x_2+2+2 | 6 | 2,558,217.00 | 426,369.50 | 5.45× | 10-07 |
| III | xDBLMUL_6x_4+2 | 6 | 2,555,082.00 | 425,847.00 | 5.45× | 10-07 |
| III | vec_biscalar_7of8 | 7 | 3,344,874.00 | 477,839.14 | 4.86× | 10-07 |
| III | vec_biscalar_8x1w | 8 | 3,345,026.00 | 418,128.25 | 5.55× | 10-07 |
| V | scalar_xMULv2_1x | 1 | 3,816,948.00 | 3,816,948.00 | 1.00× | 10-07 |
| V | xMUL_2x4x1x1w | 2 | 1,692,596.00 | 846,298.00 | 4.51× | 10-07 |
| V | xMUL_4x1x2x1w | 4 | 3,392,583.00 | 848,145.75 | 4.50× | 10-07 |
| V | xMUL_8x1x1x1w | 8 | 5,630,992.00 | 703,874.00 | 5.42× | 10-07 |
| V | scalar_xMULv3_4calls | 4 | 15,040,571.00 | 3,760,142.75 | 1.00× | 10-07 |
| V | vector_xMULv3_4x1x2x1w | 4 | 3,415,098.00 | 853,774.50 | 4.40× | 10-07 |
| V | scalar_xDBLMUL_1x | 1 | 5,324,484.00 | 5,324,484.00 | 1.00× | 10-07 |
| V | scalar_xDBLMUL_2x | 2 | 10,648,569.00 | 5,324,284.50 | 1.00× | 10-07 |
| V | xDBLMUL_1x_4x2x1w | 1 | 2,437,320.00 | 2,437,320.00 | 2.18× | 10-07 |
| V | xDBLMUL_1x4x2x1w | 1 | 1,314,268.00 | 1,314,268.00 | 4.05× | 10-07 |
| V | xDBLMUL_2x_4x2x1w | 2 | 4,263,828.00 | 2,131,914.00 | 2.50× | 10-07 |
| V | xDBLMUL_2x4x1x1w | 2 | 2,223,304.00 | 1,111,652.00 | 4.79× | 10-07 |
| V | xDBLMUL_4x_active1 | 1 | 5,062,550.00 | 5,062,550.00 | 1.05× | 10-07 |
| V | xDBLMUL_4x_active2 | 2 | 5,062,208.00 | 2,531,104.00 | 2.10× | 10-07 |
| V | xDBLMUL_4x_4x2x1w | 4 | 5,062,968.00 | 1,265,742.00 | 4.21× | 10-07 |
| V | xDBLMUL_4x2x1x1w | 4 | 4,177,454.00 | 1,044,363.50 | 5.10× | 10-07 |
| V | xDBLMUL_6x_2+2+2 | 6 | 6,666,378.00 | 1,111,063.00 | 4.79× | 10-07 |
| V | xDBLMUL_6x_4+2 | 6 | 6,398,820.00 | 1,066,470.00 | 4.99× | 10-07 |
| V | vec_biscalar_7of8 | 7 | 7,918,668.00 | 1,131,238.29 | 4.71× | 10-07 |
| V | vec_biscalar_8x1w | 8 | 7,917,110.00 | 989,638.75 | 5.38× | 10-07 |
| I (R52) | scalar_xMULv2_1x | 1 | 994,745.00 | 994,745.00 | 1.00× | 10-07 |
| I (R52) | xMUL_2x4x1x1w | 2 | 301,492.00 | 150,746.00 | 6.60× | 10-07 |
| I (R52) | xMUL_4x1x2x1w | 4 | 589,798.00 | 147,449.50 | 6.75× | 10-07 |
| I (R52) | xMUL_8x1x1x1w | 8 | 1,100,860.00 | 137,607.50 | 7.23× | 10-07 |
| I (R52) | scalar_xMULv3_4calls | 4 | 13,934,638.00 | 3,483,659.50 | 1.00× | 10-07 |
| I (R52) | vector_xMULv3_4x1x2x1w | 4 | 2,089,468.00 | 522,367.00 | 6.67× | 10-07 |

### ladder3pt 与 3-isogeny 链

ladder3pt 使用 448/704/896-bit 标量，向量调用返回两个结果；3-isogeny 行为完整六点评估链，每实例指一条完整链。
数据日期为 10-07。

| 等级 | 入口 | 实例数 | cycles/call | cycles/实例 | ASM/AVX |
| --- | --- | --- | --- | --- | --- |
| I | ec_ladder3pt_1x | 1 | 1,445,482.00 | 1,445,482.00 | 1.00× |
| I | ladder3pt_2x4x1x1w | 2 | 798,418.00 | 399,209.00 | 3.62× |
| I | ec_eval_three | 1 | 4,981,306.00 | 4,981,306.00 | 1.00× |
| I | vec_3isog_strategy | 1 | 1,996,273.00 | 1,996,273.00 | 2.50× |
| III | ec_ladder3pt_1x | 1 | 5,876,795.00 | 5,876,795.00 | 1.00× |
| III | ladder3pt_2x4x1x1w | 2 | 2,472,204.00 | 1,236,102.00 | 4.75× |
| III | ec_eval_three | 1 | 19,418,418.00 | 19,418,418.00 | 1.00× |
| III | vec_3isog_strategy | 1 | 6,041,031.00 | 6,041,031.00 | 3.21× |
| V | ec_ladder3pt_1x | 1 | 12,117,041.00 | 12,117,041.00 | 1.00× |
| V | ladder3pt_2x4x1x1w | 2 | 6,070,310.00 | 3,035,155.00 | 3.99× |
| V | ec_eval_three | 1 | 44,807,092.00 | 44,807,092.00 | 1.00× |
| V | vec_3isog_strategy | 1 | 14,055,326.00 | 14,055,326.00 | 3.19× |

### 完整 theta 链

两侧从相同 RADIX-64 fixture 开始，计时包含准备和完整计算，change of basis 在链内。ASM 写出 RADIX-64 点；AVX 的 `theta_chain_writeback_ec_point_51` 写出原生 RADIX-51 曲线及六个评估点。fixture 构造和向量 work 副本在计时外；每次调用评估一条完整链。数据日期为 10-07。

| 等级 | ASM cycles/call | AVX-512 cycles/call | ASM/AVX |
| --- | --- | --- | --- |
| I | 11,017,492.00 | 2,948,040.00 | 3.74× |
| III | 42,637,900.00 | 9,389,857.00 | 4.54× |
| V | 94,123,549.00 | 22,358,497.00 | 4.21× |

### 完整 POKÉ 协议

三侧均采用匹配协议工作量：C 与 ASM 使用 `POKE_MATCHED_BASELINE=ON`，分别选择 reference C 和 BMI2/ADX 字段后端；AVX-512 使用当前向量协议。
C/ASM 比较匹配工作量下的标量实现，ASM/AVX 对应匹配协议的向量化比较。K+E+D 是三个操作中位数之和。
下表为未插桩测量，单位 Mcycles，数据日期为 10-07。

| 等级 | 操作 | Matched C | ASM | C/ASM | AVX-512 | ASM/AVX |
| --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 162.955 | 78.638 | 2.07× | 30.367 | 2.59× |
| I | encrypt | 43.199 | 19.450 | 2.22× | 6.336 | 3.07× |
| I | decrypt | 54.109 | 24.014 | 2.25× | 9.064 | 2.65× |
| I | K+E+D | 260.263 | 122.101 | 2.13× | 45.767 | 2.67× |
| III | keygen | 566.877 | 290.328 | 1.95× | 99.580 | 2.92× |
| III | encrypt | 154.435 | 75.523 | 2.04× | 18.900 | 4.00× |
| III | decrypt | 194.573 | 90.142 | 2.16× | 30.608 | 2.95× |
| III | K+E+D | 915.884 | 455.994 | 2.01× | 149.088 | 3.06× |
| V | keygen | 1307.462 | 660.042 | 1.98× | 240.560 | 2.74× |
| V | encrypt | 330.487 | 165.836 | 1.99× | 44.845 | 3.70× |
| V | decrypt | 463.530 | 195.677 | 2.37× | 70.189 | 2.79× |
| V | K+E+D | 2101.479 | 1021.554 | 2.06× | 355.594 | 2.87× |

### 原始协议的 C / ASM

两侧均采用原始协议工作量。每项 1,010 次单次执行，直接取合并后的 median；单位 Mcycles。
下表 C/ASM 表示 ASM 配置相对于原始 C 配置的加速比。构建记录确认 ASM 和 Vector 同时启用 `POKE_GF_EXP_CHAIN`，C 配置采用原有指数运算路径，因此此比值包含字段后端与指数链的配置差异。

| 等级 | 操作 | Original C | Original ASM | C/ASM |
| --- | --- | --- | --- | --- |
| I | keygen | 217.947 | 102.656 | 2.12× |
| I | encrypt | 53.201 | 24.326 | 2.19× |
| I | decrypt | 75.408 | 33.631 | 2.24× |
| I | K+E+D | 346.556 | 160.613 | 2.16× |
| III | keygen | 776.200 | 388.890 | 2.00× |
| III | encrypt | 188.288 | 92.974 | 2.03× |
| III | decrypt | 269.412 | 126.366 | 2.13× |
| III | K+E+D | 1233.900 | 608.230 | 2.03× |
| V | keygen | 1720.830 | 861.376 | 2.00× |
| V | encrypt | 401.776 | 202.297 | 1.99× |
| V | decrypt | 617.422 | 275.514 | 2.24× |
| V | K+E+D | 2740.028 | 1339.187 | 2.05× |

### 论文表格中的 Public / Matched ASM / AVX-512

Public 列（原始 C）沿用 10-06 数据，Matched ASM 和 Vector 使用 10-07 同批次重测。Public/ASM 同时包含协议序列与标量后端变化；向量化的匹配比较见前表。

| 等级 | 操作 | Public | Matched ASM | Public/ASM | AVX-512 | ASM/AVX |
| --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 217.947 | 78.638 | 2.77× | 30.367 | 2.59× |
| I | encrypt | 53.201 | 19.450 | 2.74× | 6.336 | 3.07× |
| I | decrypt | 75.408 | 24.014 | 3.14× | 9.064 | 2.65× |
| I | K+E+D | 346.556 | 122.101 | 2.84× | 45.767 | 2.67× |
| III | keygen | 776.200 | 290.328 | 2.67× | 99.580 | 2.92× |
| III | encrypt | 188.288 | 75.523 | 2.49× | 18.900 | 4.00× |
| III | decrypt | 269.412 | 90.142 | 2.99× | 30.608 | 2.95× |
| III | K+E+D | 1233.900 | 455.994 | 2.71× | 149.088 | 3.06× |
| V | keygen | 1720.830 | 660.042 | 2.61× | 240.560 | 2.74× |
| V | encrypt | 401.776 | 165.836 | 2.42× | 44.845 | 3.70× |
| V | decrypt | 617.422 | 195.677 | 3.16× | 70.189 | 2.79× |
| V | K+E+D | 2740.028 | 1021.554 | 2.68× | 355.594 | 2.87× |

### 匹配协议的 C / ASM / AVX-512 profile

三侧使用匹配协议工作量，以下为每项操作 1,010 次插桩执行的均值，单位 Mcycles。C profile 沿用 10-06；ASM/AVX profile 为 10-07 重测，C/ASM 包含日期差异。C profile 沿用 10-06；ASM/AVX profile 为 10-07 重测，C/ASM 包含日期差异。C profile 沿用 10-06；ASM/AVX profile 为 10-07 重测，C/ASM 包含日期差异。
C/ASM 衡量匹配序列下的标量实现变化，ASM/AVX-512 衡量向量化变化。

| 等级 | 操作 | Matched C | ASM | C/ASM | AVX-512 | ASM/AVX |
| --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 167.321 | 81.712 | 2.05× | 33.896 | 2.41× |
| I | encrypt | 43.132 | 19.460 | 2.22× | 6.338 | 3.07× |
| I | decrypt | 55.014 | 24.373 | 2.26× | 9.525 | 2.56× |
| III | keygen | 576.155 | 306.171 | 1.88× | 109.280 | 2.80× |
| III | encrypt | 154.250 | 77.840 | 1.98× | 18.938 | 4.11× |
| III | decrypt | 197.801 | 92.940 | 2.13× | 32.676 | 2.84× |
| V | keygen | 1326.769 | 692.671 | 1.92× | 278.984 | 2.48× |
| V | encrypt | 327.669 | 166.293 | 1.97× | 44.823 | 3.71× |
| V | decrypt | 458.627 | 199.424 | 2.30× | 73.874 | 2.70× |

### 协议中的向量化区域

区域为 3-isogeny 链、(2,2)-isogeny 链、Weil 配对与离散对数、双标量乘和标量乘五类互不重叠作用域的总和，包含作用域内部的准备和表示转换。
这里使用前文组件 profile 的均值，单位 Mcycles；C profile 为 10-06，ASM/AVX 为 10-07。

| 等级 | 操作 | Matched C | ASM | C/ASM | AVX-512 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 142.805 | 64.577 | 2.21× | 16.308 | 3.96× | 10-07 |
| I | encrypt | 42.559 | 19.217 | 2.21× | 6.191 | 3.10× | 10-07 |
| I | decrypt | 45.791 | 20.338 | 2.25× | 5.288 | 3.85× | 10-07 |
| I | K+E+D | 231.154 | 104.131 | 2.22× | 27.788 | 3.75× | 10-07 |
| III | keygen | 492.579 | 243.076 | 2.03× | 48.132 | 5.05× | 10-07 |
| III | encrypt | 152.171 | 77.051 | 1.97× | 18.490 | 4.17× | 10-07 |
| III | decrypt | 164.602 | 77.562 | 2.12× | 16.409 | 4.73× | 10-07 |
| III | K+E+D | 809.352 | 397.689 | 2.04× | 83.032 | 4.79× | 10-07 |
| V | keygen | 1106.871 | 537.001 | 2.06× | 119.815 | 4.48× | 10-07 |
| V | encrypt | 321.068 | 164.717 | 1.95× | 43.940 | 3.75× | 10-07 |
| V | decrypt | 383.602 | 166.281 | 2.31× | 39.710 | 4.19× | 10-07 |
| V | K+E+D | 1811.541 | 867.999 | 2.09× | 203.465 | 4.27× | 10-07 |

### 跨等级加速比

字段、曲线和完整链均使用本轮 10-07 重测。括号内是该例程加速比除以同等级 Fp² 8×1×1 乘法加速比；K+E+D 使用上表五类区域总和。

| 组件 | 布局 | I | III | V |
| --- | --- | --- | --- | --- |
| Fp² mul | 8×1×1 | 4.67× | 5.56× | 5.74× |
| Fp² sqr | 8×1×1 | 4.32× | 6.16× | 5.88× |
| Cubical | 8×1×1×1 | 4.73× (1.01) | 5.96× (1.07) | 5.45× (0.95) |
| xMUL | 8×1×1×1 | 4.47× (0.96) | 5.89× (1.06) | 5.42× (0.94) |
| xMUL | 2×4×1×1 | 3.99× (0.86) | 5.19× (0.93) | 4.51× (0.79) |
| ladder3pt | 2×4×1×1 | 3.62× (0.78) | 4.75× (0.85) | 3.99× (0.70) |
| (2,2)-chain | mixed | 3.74× (0.80) | 4.54× (0.82) | 4.21× (0.73) |
| Cubical | 2×4×1×1 | 4.09× (0.88) | 4.96× (0.89) | 4.26× (0.74) |
| xDBLMUL | 2×4×1×1 | 4.53× (0.97) | 5.45× (0.98) | 4.79× (0.83) |
| 3-isogeny chain | mixed | 2.50× (0.53) | 3.21× (0.58) | 3.19× (0.56) |
| K+E+D 向量化区域 | — | 3.75× | 4.79× | 4.27× |

### Lazy reduction 的范围契约与条件减次数

本次迁移的向量 Fp/Fp² 调用点使用无模约简的 `mp`/`mp2` 整数加减接口，沿公式保留宽范围，在后续乘平方不能接受该范围、固定偏置减法需要非负输入，或公开输出契约要求收缩时调用 condsub。
M8/M4 表示 8/4 路 Fp² 乘法；以下 A、B 表示两个输入的分量上界倍数 `<Ap`、`<Bp`。对称界使用 `A,B≤12`、`AB≤24`；分量不对称或相关时，调用点直接证明实部与虚部的原始分子界。这里 S4/S8 的 4/8 指输入分量 `<4p`/`<8p`。

V 主 M8/M4 的自然输出为实部 `<2p`、虚部 `<(1+2AB/ρ)p`，`ρ=R/p=27.6142555167`；S4 为 `<(2.304,2.159)p`，S8 为 `<(6.215,5.636)p`。S8 后乘 `<2p` 可自然回到双分量 `<2p`。I/III 主平方接受 `<12p`；三等级 2x4 混合收尾保留 `<4p` 宽输出。V 两个比较乘法 `_2rdc`/`_1rdc` 也采用自然输出范围。

下表统计本轮显式向量 condsub 调用，包含出口新增修正，n 为实际循环位数；零位 direct/R52 cubical 均执行零次。计数由源码得出，修改前后的起始状态见 [本轮对照差异](performance-data/2026-10-07-lazy-reduction/comparison-changes.patch)。

| 等级与路径 | 修改前 | 修改后 |
|---|---:|---:|
| I R51、III、I R52 direct 2x ladder | 6n | 2 |
| I R52 cubical 普通/fused | 3n | 3 |
| I R51 mixed cubical 出口 | 8 | 3 |
| V cladder4 / cladder8 | 8n / 11n | 3n / 6n |
| V xMUL4、xMULv3及 successor | 2n | n |
| V xMUL8 | 3n | 2n |
| V benchmark 私有 xDBLMUL 1x / 2x step | 每轮7 / 12 | 每轮1 / 1 |
| V benchmark 私有初始 xADD | 5 | 0 |
| I/III SQ DBL / DBLW | 14 / 12 | 8 / 6 |
| V SQ DBL / DBLW | 14 / 12 | 11 / 10 |
| I/III/V SQ AddComponents | 5 | 3 |
| V GF 比较乘法 _2rdc / _1rdc | 每次1 / 1 | 0 / 0 |

V generic doubling 的末次虚部分子利用实虚分量的相关界限，得到 `<27.459p²<pR`；私有 xDBLMUL 的对应界为 `<27.477p²<pR`，因此末次乘法自然收回 `<2p`。V direct2x 的下一轮分量乘积上界限制其循环状态，相关修正仍由调用点保留；Lv1 `fp8_rdcaddp` 按既定设计保留。

[完整调用覆盖、范围证明及边界测试](performance-data/2026-10-07-lazy-reduction/range-audit.md)、[由当前常量复算的界限](performance-data/2026-10-07-lazy-reduction/range-proof.json)、[精确有理数核对](performance-data/2026-10-07-lazy-reduction/proof-validation.json)、[本轮正确性和计时校验](performance-data/2026-10-07-lazy-reduction/validation.json)。

### Theta 子步骤的比较

以下比较把对应公式放在本项目的 AVX-512 字段后端测量，数据日期为 10-07。
DBLW 从已打包的 projective kernel、affine seed 和曲线常数开始，包含 stack 倍点、恢复或逐段坐标转换及全部 Jacobian 输出；共同的初始 seed lift、输入打包和曲线常数打包位于计时外。
ADDComponents 从已打包的 Jacobian P/Q/A 到已打包的 U/V/W，包含字段约简。GluingEval 直接调用当前生产的两种公式入口，从相同 ADDComponents 输出到两组 theta 输出，包含矩阵作用、线性运算和范围修正。
generic codomain 比较采用两侧的 cached 入口；各入口先预热 1,000 次，报告 10 个批次均值的中位数，每批 101×256 次调用。
DBLW 每进程 4 对预热，合并 1,010 对单次完整调用的耗时取中位数。ADDComponents 每进程 4 对预热，合并 1,010 个批次均值取中位数，每批含 64 次调用。GluingEval 每进程 32 对预热，合并 1,010 对各侧单次调用取中位数。

| 等级 | 步骤 | A | A cycles/call | B | B cycles/call | 比值方向 | 比值 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | stack | x-only ladder + recovery | 478,895.00 | DBLW | 318,744.00 | A/B | 1.502 |
| I | addcomponents | 本项目 packed 公式 | 4,991.66 | Alg.11 | 4,891.31 | B/A | 0.980 |
| I | gluing | Alg.13: 10M8+2S8 | 7,410.00 | 本项目: 11M8 | 6,384.00 | A/B | 1.161 |
| I | generic | 2M8 cached | 1,681.19 | 3M4 cached | 1,716.51 | A/B | 0.979 |
| III | stack | x-only ladder + recovery | 1,322,704.00 | DBLW | 1,047,793.00 | A/B | 1.262 |
| III | addcomponents | 本项目 packed 公式 | 9,054.09 | Alg.11 | 9,158.30 | B/A | 1.012 |
| III | gluing | Alg.13: 10M8+2S8 | 14,364.00 | 本项目: 11M8 | 12,920.00 | A/B | 1.112 |
| III | generic | 2M8 cached | 3,324.94 | 3M4 cached | 3,041.93 | A/B | 1.093 |
| V | stack | x-only ladder + recovery | 3,632,629.00 | DBLW | 2,421,341.00 | A/B | 1.500 |
| V | addcomponents | 本项目 packed 公式 | 16,349.80 | Alg.11 | 16,803.12 | B/A | 1.028 |
| V | gluing | Alg.13: 10M8+2S8 | 26,182.00 | 本项目: 11M8 | 23,978.00 | A/B | 1.092 |
| V | generic | 2M8 cached | 6,477.25 | 3M4 cached | 6,008.56 | A/B | 1.078 |

GluingEval 每次调用处理两个 theta 点；上表 gluing 的每点耗时为完整调用耗时除以 2，对应论文 `gluing-comparison`。

### POKÉ ASM 与 AVXSIKE 所用 ASM 底层的 Fp/Fp² 对比

本节比较 **POKÉ 的标量 ASM 实现与 AVXSIKE 内置的单路 radix-64 ASM 底层**，数据日期为 10-07。POKÉ 使用提交 `ff3c080adc8c44661a3603d54b358fc8ec3483e7` 的 `src/gf/asm/poke_lvl*/fp.S`、`fp2.S`；AVXSIKE 使用快照 `41b537440f90ac2cc3d3d672734cf82e2fdeaf57` 中的 `AVXSIKE-LL/SIKEp*/src/fp.c`、`fpx.c`、`fp_x64_asm.S`。该单路代码在源码中注明来自 **PQCrypto-SIDH 3.4**：整数乘法和 Montgomery 约减由汇编完成，Fp/Fp² 的调用与 Karatsuba 组合由 C 完成。

原生 Linux，AMD Ryzen 7 9700X，绑定 CPU 7，boost/SMT 关闭。主测为 Clang 21.1.8，GCC 15.2.0 复测 p431/p434。两侧共用测量驱动和 `-O3 -DNDEBUG -march=native -mtune=native -funroll-loops -fomit-frame-pointer -fwrapv` 设置，并禁用自动向量化；无 LTO。完整构建选项见 [构建命令](performance-data/2026-10-07-avxsike-asm-fields/build-commands.json)。

每项为原地依赖链，先预热 1,000 次，再连续调用 1,000,000 次；正序、逆序交替启动 10 轮，取 **10 个批次每调用均值的中位数**。计时包含函数调用、约减和完整输出存储，初始 Montgomery 转换在计时外。使用进程默认栈、关闭 ASLR，并采用相同的受控代码装载设置。下表单位为 **TSC ticks/call**，越小越快。

POKÉ 接口输入、输出均为 `<p`；AVXSIKE 原始接口保持 `<2p`。规范化列在每次运算后调用 AVXSIKE 自带的 `fpcorrection`，Fp² 两个分量均计入。AVXSIKE p434/p610 默认开启 `_MULX_`、未定义 `_ADX_`；p503/p751 默认同时开启两者。ADX 列为显式定义 `_ADX_=1` 的构建，`-madx` 本身不设置该源码开关。

**相同 limb 的配对为 POKÉ p431 与 AVXSIKE p434：两边均为 7 个 64-bit limb，R=2^448。** Clang 结果如下：

| 运算 | POKÉ ASM `<p` | AVXSIKE 默认 ASM `<2p` | AVXSIKE 默认 ASM 规范化 `<p` | AVXSIKE ADX ASM `<2p` | AVXSIKE ADX ASM 规范化 `<p` |
|---|---:|---:|---:|---:|---:|
| Fp 乘法 | 96.70 | 107.49 | 142.62 | 109.70 | 151.22 |
| Fp 平方 | 96.71 | 110.37 | 151.68 | 111.25 | 151.44 |
| Fp² 乘法 | 299.62 | 319.64 | 371.45 | 325.79 | 378.28 |
| Fp² 平方 | 215.93 | 238.38 | 290.92 | 239.77 | 293.72 |

加速比定义为 AVXSIKE 耗时 / POKÉ 耗时。按表中运算顺序，相对 AVXSIKE 默认原始接口，POKÉ 分别为 **1.112×**、**1.141×**、**1.067×**、**1.104×**；两边都启用 ADX、返回规范值 `<p` 时，分别为 **1.564×**、**1.566×**、**1.263×**、**1.360×**。

GCC 复测采用相同边界，结果如下：

| 运算 | POKÉ ASM `<p` | AVXSIKE 默认 ASM `<2p` | AVXSIKE 默认 ASM 规范化 `<p` | AVXSIKE ADX ASM `<2p` | AVXSIKE ADX ASM 规范化 `<p` |
|---|---:|---:|---:|---:|---:|
| Fp 乘法 | 96.46 | 109.36 | 156.81 | 111.29 | 158.14 |
| Fp 平方 | 97.11 | 112.58 | 171.24 | 113.55 | 164.24 |
| Fp² 乘法 | 299.85 | 321.86 | 395.66 | 326.68 | 396.97 |
| Fp² 平方 | 215.66 | 239.81 | 309.75 | 241.59 | 313.52 |

邻近位长的 Clang 参考如下，均启用 BMI2/ADX 并计入返回 `<p` 的成本。POKÉ p648/p863 使用 11/14 个 limb；AVXSIKE 参数使用 7/8/10/12 个 limb，因此这两级的下表记录用于邻近位长参考。

| 实现 | 位长 | 64-bit limb 数 | Fp 乘法 | Fp 平方 | Fp² 乘法 | Fp² 平方 |
|---|---:|---:|---:|---:|---:|---:|
| AVXSIKE p610 ADX ASM | 610 | 10 | 251.97 | 255.88 | 654.25 | 516.80 |
| POKÉ p648 ASM | 648 | 11 | 248.90 | 239.25 | 760.75 | 531.57 |
| AVXSIKE p751 ASM | 751 | 12 | 329.53 | 331.95 | 876.27 | 675.20 |
| POKÉ p863 ASM | 863 | 14 | 412.81 | 365.20 | 1302.73 | 871.90 |

相同 limb 的 p431/p434 仍有不同约减工作量：p431+1 的低位有两个完整零 limb，p434+1 有三个。POKÉ 的乘法融合乘积与约减；AVXSIKE 将整数乘法和约减分开，Fp² 乘法采用三乘积 Karatsuba。上述比值描述这两个素数上的实际实现与调用边界。

12 个驱动的 GMP 校验共检查 **218,400 个结果**，覆盖边界、随机值、原地别名和输出范围；同参数的原始/规范化、默认/ADX、Clang/GCC 结果 checksum 一致。全部 120 次正式启动完成，无调度重试，各项十轮极差最大为中位数的 4.23%。详细设置与全部样本见 [测量说明](performance-data/2026-10-07-avxsike-asm-fields/README.md) 和 [summary](performance-data/2026-10-07-avxsike-asm-fields/summary.json)。

### AVXSIKE-LL 与 PQCrypto-SIDH v3.4

在同一机器上比较 AVXSIKE-LL 与 PQCrypto-SIDH 的 x64 ASM 后端，数据日期为 10-06，第三方程序使用 GCC 15.2.0。
每个进程先预热 10 次完整 KEM，随后每项采集 101 个单次样本；合并 10 轮的 1,010 个原始耗时取中位数。每对 ASM/AVX 输出 checksum 相同。本轮从本地第三方源码重新编译两个后端，构建来源见 [第三方环境记录](performance-data/2026-10-06-controlled-benchmarks/avxsike/environment.json)。
单位为 Mcycles；KEM 汇总为 KeyGen、Encaps、Decaps 三个中位数之和。

| 参数 | 操作 | ASM | AVXSIKE-LL | ASM/AVX |
| --- | --- | --- | --- | --- |
| p434 | KeyGen | 4.429 | 1.877 | 2.36× |
| p434 | Encaps | 7.250 | 2.040 | 3.55× |
| p434 | Decaps | 7.740 | 3.255 | 2.38× |
| p434 | KEM | 19.419 | 7.172 | 2.71× |
| p503 | KeyGen | 6.654 | 2.399 | 2.77× |
| p503 | Encaps | 10.945 | 2.772 | 3.95× |
| p503 | Decaps | 11.663 | 4.247 | 2.75× |
| p503 | KEM | 29.262 | 9.417 | 3.11× |
| p610 | KeyGen | 11.101 | 6.138 | 1.81× |
| p610 | Encaps | 20.407 | 7.577 | 2.69× |
| p610 | Decaps | 20.539 | 11.570 | 1.78× |
| p610 | KEM | 52.046 | 25.285 | 2.06× |
| p751 | KeyGen | 18.586 | 7.356 | 2.53× |
| p751 | Encaps | 30.055 | 8.510 | 3.53× |
| p751 | Decaps | 32.376 | 12.706 | 2.55× |
| p751 | KEM | 81.018 | 28.572 | 2.84× |

### 采样方式与计时边界审计

[本轮配置、采样及布局规则](performance-data/2026-10-07-lazy-reduction/README.md)；[10-06 其余测量的规则](performance-data/2026-10-06-controlled-benchmarks/README.md)。

### 原始数据、命令与验证

| 归档 | 数值和原始记录 | 验证 |
|---|---|---|
| 10-07 lazy reduction：字段、曲线、完整链、匹配 ASM/AVX 协议/profile、SQ 比较 | [汇总](performance-data/2026-10-07-lazy-reduction/summary.json)、[命令与日志](performance-data/2026-10-07-lazy-reduction/records.json)、[字段布局](performance-data/2026-10-07-lazy-reduction/fields/records.json) | [本轮校验](performance-data/2026-10-07-lazy-reduction/validation.json) |
| 10-07 Fp 入口调整后：V 协议/profile/完整链，I/III/V RADIX-51 域运算 | [汇总](performance-data/2026-10-07-fp-entry/summary.json)、[命令与日志](performance-data/2026-10-07-fp-entry/records.json)、[域布局](performance-data/2026-10-07-fp-entry/fields/records.json) | [本轮校验](performance-data/2026-10-07-fp-entry/validation.json) |
| 10-07 首轮协议、ASM/AVX profile、完整链、全域运算表 | [汇总](performance-data/2026-10-07-remeasurement/summary.json)、[命令与日志](performance-data/2026-10-07-remeasurement/records.json)、[域布局](performance-data/2026-10-07-remeasurement/fields/records.json) | [本轮校验](performance-data/2026-10-07-remeasurement/validation.json) |
| 10-06 字段布局补测（覆盖字段主表、K 范围、RADIX 对比与字段归一化比值） | [summary](performance-data/2026-10-06-fixed-stack-fields/summary.json)、[命令与日志](performance-data/2026-10-06-fixed-stack-fields/records.json)、[R52 日志](performance-data/2026-10-06-fixed-stack-fields/r52-records.json) | [validation](performance-data/2026-10-06-fixed-stack-fields/validation.json) |
| 10-06 主测量 | [summary](performance-data/2026-10-06-controlled-benchmarks/summary.json)、[命令与日志](performance-data/2026-10-06-controlled-benchmarks/records.json) | [validation](performance-data/2026-10-06-controlled-benchmarks/validation.json) |
| 10-06 theta/RADIX 补充 | [summary](performance-data/2026-10-06-controlled-benchmarks/extra/summary.json)、[命令与日志](performance-data/2026-10-06-controlled-benchmarks/extra/records.json) | 上述 validation，含公式 oracle |
| 10-06 AVXSIKE | [summary](performance-data/2026-10-06-controlled-benchmarks/avxsike/summary.json)、[命令与日志](performance-data/2026-10-06-controlled-benchmarks/avxsike/records.json) | 上述 validation，含 checksum 比对 |
| 10-07 POKÉ ASM / AVXSIKE 所用 ASM 底层 | [summary](performance-data/2026-10-07-avxsike-asm-fields/summary.json)、[构建命令](performance-data/2026-10-07-avxsike-asm-fields/build-commands.json)、[命令与日志](performance-data/2026-10-07-avxsike-asm-fields/records.json) | [validation](performance-data/2026-10-07-avxsike-asm-fields/validation.json)，含 GMP、指纹与 checksum 检查 |
| 10-06 ec_dlog_weil 补测 | [summary](performance-data/2026-10-06-controlled-benchmarks/dlog/summary.json)、[命令与日志](performance-data/2026-10-06-controlled-benchmarks/dlog/records.json) | [dlog validation](performance-data/2026-10-06-controlled-benchmarks/dlog/validation.json) |


本次结果覆盖远端论文所需的测量项目。正式计时顺序执行，CPU 7 上同时只有一个测量进程；完整命令、样本数、预热、原始 stdout 与返回码保存在 `records.json`。正确性覆盖、源码和二进制哈希、样本聚合与表格核对结果见本轮 `validation.json`。旧结果保存于 `performance-before.md`。

## 预热后样本的分布

Matched ASM/AVX 为本轮重测，Matched C 为此前 10-07，Original C/ASM 为 10-06。每轮最初 10 个正式样本与其余正式样本分别合并取中位数，early delta 为前者相对于后者的百分比差。这个比较用于检查分布漂移；随机 KeyGen 的输入分布也会改变统计值。各轮极差和四分位数来自全部样本，未剔除离群值。

| 等级 | 实现 | 操作 | N | median (M TSC ticks) | Q1 | Q3 | 各轮 median 极差 (%) | early delta (%) |
|---|---|---|---|---|---|---|---|---|
| 1 | original-C | keygen | 1010 | 217.947 | 212.936 | 225.796 | 1.54 | -0.95 |
| 1 | original-C | encrypt | 1010 | 53.201 | 53.176 | 53.233 | 0.12 | 0.02 |
| 1 | original-C | decrypt | 1010 | 75.408 | 75.182 | 76.159 | 0.21 | 0.03 |
| 1 | original-ASM | keygen | 1010 | 102.656 | 98.147 | 110.789 | 2.95 | -1.42 |
| 1 | original-ASM | encrypt | 1010 | 24.326 | 24.303 | 24.347 | 0.23 | 0.01 |
| 1 | original-ASM | decrypt | 1010 | 33.631 | 33.535 | 35.012 | 0.24 | 0.01 |
| 1 | matched-C | keygen | 1010 | 162.955 | 158.166 | 171.078 | 3.21 | 1.55 |
| 1 | matched-C | encrypt | 1010 | 43.199 | 43.163 | 43.230 | 0.14 | 0.05 |
| 1 | matched-C | decrypt | 1010 | 54.109 | 53.885 | 55.351 | 0.36 | -0.08 |
| 1 | matched-ASM | keygen | 1010 | 78.638 | 74.395 | 85.622 | 3.28 | -1.50 |
| 1 | matched-ASM | encrypt | 1010 | 19.450 | 19.435 | 19.470 | 0.15 | -0.03 |
| 1 | matched-ASM | decrypt | 1010 | 24.014 | 23.927 | 24.255 | 0.48 | -0.16 |
| 1 | Vector | keygen | 1010 | 30.367 | 26.084 | 38.107 | 10.81 | 3.57 |
| 1 | Vector | encrypt | 1010 | 6.336 | 6.329 | 6.344 | 0.26 | -0.05 |
| 1 | Vector | decrypt | 1010 | 9.064 | 8.995 | 9.326 | 0.67 | -0.06 |
| 3 | original-C | keygen | 1010 | 776.200 | 756.709 | 801.029 | 1.22 | 0.42 |
| 3 | original-C | encrypt | 1010 | 188.288 | 188.237 | 188.350 | 0.07 | -0.00 |
| 3 | original-C | decrypt | 1010 | 269.412 | 268.630 | 272.513 | 0.32 | -0.05 |
| 3 | original-ASM | keygen | 1010 | 388.890 | 372.472 | 416.371 | 1.95 | -2.71 |
| 3 | original-ASM | encrypt | 1010 | 92.974 | 92.774 | 93.101 | 0.51 | 0.04 |
| 3 | original-ASM | decrypt | 1010 | 126.366 | 126.022 | 127.285 | 0.27 | -0.10 |
| 3 | matched-C | keygen | 1010 | 566.877 | 547.391 | 596.047 | 1.92 | 0.04 |
| 3 | matched-C | encrypt | 1010 | 154.435 | 154.318 | 154.525 | 0.12 | -0.01 |
| 3 | matched-C | decrypt | 1010 | 194.573 | 193.823 | 197.197 | 0.45 | 0.08 |
| 3 | matched-ASM | keygen | 1010 | 290.328 | 273.863 | 315.835 | 4.52 | 0.47 |
| 3 | matched-ASM | encrypt | 1010 | 75.523 | 75.445 | 75.607 | 0.19 | 0.05 |
| 3 | matched-ASM | decrypt | 1010 | 90.142 | 89.824 | 90.954 | 0.33 | -0.02 |
| 3 | Vector | keygen | 1010 | 99.580 | 82.111 | 124.499 | 10.74 | 4.25 |
| 3 | Vector | encrypt | 1010 | 18.900 | 18.881 | 18.917 | 0.22 | 0.00 |
| 3 | Vector | decrypt | 1010 | 30.608 | 30.358 | 31.430 | 0.87 | -0.14 |
| 5 | original-C | keygen | 1010 | 1720.830 | 1673.498 | 1789.729 | 2.17 | 0.04 |
| 5 | original-C | encrypt | 1010 | 401.776 | 401.628 | 401.957 | 0.06 | 0.02 |
| 5 | original-C | decrypt | 1010 | 617.422 | 615.088 | 623.650 | 0.28 | -0.01 |
| 5 | original-ASM | keygen | 1010 | 861.376 | 820.507 | 933.097 | 3.08 | -0.53 |
| 5 | original-ASM | encrypt | 1010 | 202.297 | 202.185 | 202.466 | 0.16 | -0.01 |
| 5 | original-ASM | decrypt | 1010 | 275.514 | 274.894 | 277.770 | 0.19 | -0.01 |
| 5 | matched-C | keygen | 1010 | 1307.462 | 1258.994 | 1380.649 | 3.28 | 0.74 |
| 5 | matched-C | encrypt | 1010 | 330.487 | 330.101 | 330.776 | 0.28 | -0.01 |
| 5 | matched-C | decrypt | 1010 | 463.530 | 461.086 | 475.988 | 0.55 | 0.33 |
| 5 | matched-ASM | keygen | 1010 | 660.042 | 612.111 | 724.417 | 4.73 | 3.25 |
| 5 | matched-ASM | encrypt | 1010 | 165.836 | 165.709 | 165.966 | 0.18 | -0.05 |
| 5 | matched-ASM | decrypt | 1010 | 195.677 | 195.041 | 197.116 | 0.34 | -0.00 |
| 5 | Vector | keygen | 1010 | 240.560 | 203.050 | 305.859 | 15.84 | -0.64 |
| 5 | Vector | encrypt | 1010 | 44.845 | 44.819 | 44.874 | 0.13 | 0.05 |
| 5 | Vector | decrypt | 1010 | 70.189 | 69.703 | 72.028 | 0.72 | 0.39 |

[本轮匹配协议、曲线和完整链的分布](performance-data/2026-10-07-lazy-reduction/stability.json)；Original C/ASM 与 C profile 见 [10-06 分布](performance-data/2026-10-06-controlled-benchmarks/stability.json)，Matched C 见此前 10-07 归档；本轮曲线和 cached 原始数据见当前归档。

### 曲线、链和 cached codomain 的独立启动变化

曲线与链的中心值为合并原始区间的 median，范围为十次启动各自 median 的最小值至最大值；cached codomain 为十个批次每调用均值及其范围。单位均为 TSC ticks。极差除以对应中心值，仅用于描述此次复测，未按耗时筛选进程。

| 等级 | 入口 | 中心值 | 各次最小 | 各次最大 | 跨次极差 (%) |
|---|---|---:|---:|---:|---:|
| 1 | cubical 双路，每对 | 649,982.40 | 649,359.20 | 650,651.20 | 0.199 |
| 1 | ladder3pt 双路 | 798,418.00 | 795,682.00 | 800,812.00 | 0.643 |
| 1 | theta 完整向量链 | 2,948,040.00 | 2,944,962.00 | 2,955,602.00 | 0.361 |
| 1 | generic 2M8 cached | 1,681.19 | 1,672.04 | 1,691.25 | 1.143 |
| 1 | generic 3M4 cached | 1,716.51 | 1,713.71 | 1,720.50 | 0.396 |
| 3 | cubical 双路，每对 | 1,973,647.80 | 1,968,650.80 | 1,977,748.00 | 0.461 |
| 3 | ladder3pt 双路 | 2,472,204.00 | 2,458,486.00 | 2,485,428.00 | 1.090 |
| 3 | theta 完整向量链 | 9,389,857.00 | 9,377,146.00 | 9,403,822.00 | 0.284 |
| 3 | generic 2M8 cached | 3,324.94 | 3,318.64 | 3,330.10 | 0.345 |
| 3 | generic 3M4 cached | 3,041.93 | 3,038.49 | 3,050.65 | 0.400 |
| 5 | cubical 双路，每对 | 5,142,483.00 | 5,140,244.80 | 5,144,462.80 | 0.082 |
| 5 | ladder3pt 双路 | 6,070,310.00 | 6,062,862.00 | 6,073,160.00 | 0.170 |
| 5 | theta 完整向量链 | 22,358,497.00 | 22,337,008.00 | 22,376,718.00 | 0.178 |
| 5 | generic 2M8 cached | 6,477.25 | 6,471.36 | 6,485.49 | 0.218 |
| 5 | generic 3M4 cached | 6,008.56 | 6,004.28 | 6,040.22 | 0.598 |

KeyGen 的随机取样及重试使执行工作量随输入变化；因此独立启动间的变化包含工作量分布和机器状态两部分。完整协议另保存 [median 的顺序统计量区间](performance-data/2026-10-07-lazy-reduction/median-intervals.json)（约 95%，假设样本独立同分布），并保留上表之前的跨次分布。该区间不用于证明消除了系统性计时偏差。
