# POKÉ 性能记录与论文 Benchmark

各节结果对应所列测量日期和源码指纹；集成前、四路 xDBLMUL 集成后及后续八路 xMUL 修改分别保留自己的测量快照。原始日志与归档保存在测量机器的本地 `performance-data/` 下，性能材料以本文提交。

## ASM 与 AVX-512 对比（集成前快照）

本节记录四路内核集成前的 2026-10-04 源码快照：Level I、III、V 的 KeyGen、Encrypt、Decrypt 组件 profile。集成后的新测量见文末“xDBLMUL 四路内核集成后”部分。
ASM 使用匹配协议源码 [poke_modified.c](src/poke/ref/pokex/poke_modified.c)，通过 `POKE_BUILD_TYPE=asm`、`POKE_MATCHED_BASELINE=ON`、`POKE_COMPONENT_PROFILE=ON` 构建。
其 Fp/Fp² 运算使用 BMI2/ADX 汇编。AVX-512 使用各等级的向量协议源码，向量后端依次为 `r51p431`、`r51p648`、`r51p863`；两侧采用匹配的协议工作量。

### 数据与统计口径

| 等级 | 测量日期 | 数据来源 |
|---|---|---|
| I | 2026-10-04 | 本轮重测数据 |
| III | 2026-10-04 | 本轮重测数据 |
| V | 2026-10-04 | 本轮重测数据 |

平台为原生 Linux（Ubuntu 26.04.1 LTS、Linux 7.0）、AMD Ryzen 7 9700X，绑定 CPU 7，SMT 和 boost 关闭。
编译器为 Clang 21.1.8，Release 使用 `-O3 -march=native -mtune=native -funroll-loops -fno-vectorize -fno-slp-vectorize`。
每个等级、每个实现运行五轮，每轮每项协议操作采集 100 个样本；表格使用全部 500 次插桩执行的算术均值。
归档基于提交 `1559a8b2ef3d30a40aa24c533e778df48b829ab6`，各次测量的实际源码和二进制指纹见对应目录的 `environment.json`，本轮包含当前工作区的本地修改。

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
| I | KeyGen | 81.704 | 34.954 | 2.34× |
| I | Encrypt | 19.366 | 6.345 | 3.05× |
| I | Decrypt | 24.332 | 9.596 | 2.54× |
| III | KeyGen | 329.272 | 111.069 | 2.96× |
| III | Encrypt | 83.846 | 18.901 | 4.44× |
| III | Decrypt | 99.165 | 34.432 | 2.88× |
| V | KeyGen | 753.136 | 274.064 | 2.75× |
| V | Encrypt | 183.618 | 45.713 | 4.02× |
| V | Decrypt | 215.597 | 77.252 | 2.79× |

### Level I

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 12.554 | 15.36 | 12.733 | 36.43 | 0.99× |
| KeyGen | 3-isogeny 链 | 4.135 | 5.06 | 1.838 | 5.26 | 2.25× |
| KeyGen | (2,2)-isogeny 链 | 11.379 | 13.93 | 2.964 | 8.48 | 3.84× |
| KeyGen | 挠点基生成 | 4.221 | 5.17 | 4.122 | 11.79 | 1.02× |
| KeyGen | Weil 配对与离散对数 | 23.315 | 28.54 | 5.423 | 15.51 | 4.30× |
| KeyGen | 双标量乘 | 13.809 | 16.90 | 3.694 | 10.57 | 3.74× |
| KeyGen | 标量乘 | 11.676 | 14.29 | 3.367 | 9.63 | 3.47× |
| KeyGen | Other | 0.615 | 0.75 | 0.814 | 2.33 | 0.76× |
| KeyGen | **Full** | 81.704 | 100.00 | 34.954 | 100.00 | 2.34× |
| Encrypt | 3-isogeny 链 | 9.961 | 51.43 | 3.984 | 62.79 | 2.50× |
| Encrypt | 双标量乘 | 5.682 | 29.34 | 1.279 | 20.15 | 4.44× |
| Encrypt | 标量乘 | 3.482 | 17.98 | 0.936 | 14.74 | 3.72× |
| Encrypt | Other | 0.241 | 1.25 | 0.147 | 2.32 | 1.64× |
| Encrypt | **Full** | 19.366 | 100.00 | 6.345 | 100.00 | 3.05× |
| Decrypt | (2,2)-isogeny 链 | 11.412 | 46.90 | 2.959 | 30.84 | 3.86× |
| Decrypt | 挠点基生成 | 3.910 | 16.07 | 3.917 | 40.82 | 1.00× |
| Decrypt | Weil 配对与离散对数 | 4.695 | 19.30 | 1.260 | 13.14 | 3.72× |
| Decrypt | 双标量乘 | 1.657 | 6.81 | 0.373 | 3.89 | 4.44× |
| Decrypt | 标量乘 | 2.537 | 10.43 | 0.778 | 8.10 | 3.26× |
| Decrypt | Other | 0.121 | 0.50 | 0.309 | 3.22 | 0.39× |
| Decrypt | **Full** | 24.332 | 100.00 | 9.596 | 100.00 | 2.54× |

### Level III

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 43.372 | 13.17 | 41.986 | 37.80 | 1.03× |
| KeyGen | 3-isogeny 链 | 18.577 | 5.64 | 5.528 | 4.98 | 3.36× |
| KeyGen | (2,2)-isogeny 链 | 45.818 | 13.91 | 9.371 | 8.44 | 4.89× |
| KeyGen | 挠点基生成 | 17.876 | 5.43 | 17.440 | 15.70 | 1.03× |
| KeyGen | Weil 配对与离散对数 | 101.868 | 30.94 | 16.408 | 14.77 | 6.21× |
| KeyGen | 双标量乘 | 48.494 | 14.73 | 8.859 | 7.98 | 5.47× |
| KeyGen | 标量乘 | 51.236 | 15.56 | 8.808 | 7.93 | 5.82× |
| KeyGen | Other | 2.032 | 0.62 | 2.671 | 2.40 | 0.76× |
| KeyGen | **Full** | 329.272 | 100.00 | 111.069 | 100.00 | 2.96× |
| Encrypt | 3-isogeny 链 | 44.256 | 52.78 | 12.094 | 63.99 | 3.66× |
| Encrypt | 双标量乘 | 23.424 | 27.94 | 3.691 | 19.53 | 6.35× |
| Encrypt | 标量乘 | 15.379 | 18.34 | 2.669 | 14.12 | 5.76× |
| Encrypt | Other | 0.787 | 0.94 | 0.447 | 2.36 | 1.76× |
| Encrypt | **Full** | 83.846 | 100.00 | 18.901 | 100.00 | 4.44× |
| Decrypt | (2,2)-isogeny 链 | 45.793 | 46.18 | 9.373 | 27.22 | 4.89× |
| Decrypt | 挠点基生成 | 16.916 | 17.06 | 16.773 | 48.71 | 1.01× |
| Decrypt | Weil 配对与离散对数 | 18.297 | 18.45 | 4.018 | 11.67 | 4.55× |
| Decrypt | 双标量乘 | 6.629 | 6.68 | 1.006 | 2.92 | 6.59× |
| Decrypt | 标量乘 | 11.134 | 11.23 | 2.246 | 6.52 | 4.96× |
| Decrypt | Other | 0.395 | 0.40 | 1.016 | 2.95 | 0.39× |
| Decrypt | **Full** | 99.165 | 100.00 | 34.432 | 100.00 | 2.88× |

### Level V

| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |
|---|---|---:|---:|---:|---:|---:|
| KeyGen | 整数表示 | 117.857 | 15.65 | 106.289 | 38.78 | 1.11× |
| KeyGen | 3-isogeny 链 | 41.743 | 5.54 | 13.376 | 4.88 | 3.12× |
| KeyGen | (2,2)-isogeny 链 | 101.827 | 13.52 | 22.681 | 8.28 | 4.49× |
| KeyGen | 挠点基生成 | 37.504 | 4.98 | 35.796 | 13.06 | 1.05× |
| KeyGen | Weil 配对与离散对数 | 219.043 | 29.08 | 42.574 | 15.53 | 5.14× |
| KeyGen | 双标量乘 | 120.171 | 15.96 | 26.207 | 9.56 | 4.59× |
| KeyGen | 标量乘 | 110.970 | 14.73 | 21.801 | 7.95 | 5.09× |
| KeyGen | Other | 4.022 | 0.53 | 5.341 | 1.95 | 0.75× |
| KeyGen | **Full** | 753.136 | 100.00 | 274.064 | 100.00 | 2.75× |
| Encrypt | 3-isogeny 链 | 98.926 | 53.88 | 28.803 | 63.01 | 3.43× |
| Encrypt | 双标量乘 | 50.017 | 27.24 | 9.137 | 19.99 | 5.47× |
| Encrypt | 标量乘 | 33.111 | 18.03 | 6.896 | 15.09 | 4.80× |
| Encrypt | Other | 1.564 | 0.85 | 0.877 | 1.92 | 1.78× |
| Encrypt | **Full** | 183.618 | 100.00 | 45.713 | 100.00 | 4.02× |
| Decrypt | (2,2)-isogeny 链 | 101.759 | 47.20 | 23.053 | 29.84 | 4.41× |
| Decrypt | 挠点基生成 | 36.191 | 16.79 | 34.757 | 44.99 | 1.04× |
| Decrypt | Weil 配对与离散对数 | 38.764 | 17.98 | 9.059 | 11.73 | 4.28× |
| Decrypt | 双标量乘 | 14.012 | 6.50 | 2.793 | 3.62 | 5.02× |
| Decrypt | 标量乘 | 24.083 | 11.17 | 5.554 | 7.19 | 4.34× |
| Decrypt | Other | 0.786 | 0.36 | 2.036 | 2.64 | 0.39× |
| Decrypt | **Full** | 215.597 | 100.00 | 77.252 | 100.00 | 2.79× |
## 论文所需 benchmark：集成前源码快照

本节按论文的字段、曲线、theta 链、协议和比较实验记录本轮测量。

所有 POKÉ 二进制均从当前工作区重新构建，所有数据均在本轮采集。
平台、编译器、绑定 CPU 和频率控制与前文 profile 相同。表中的日期均为 2026 年。

字段主表结果为七轮中位数，每轮 1,000,000 次调用；曲线为五轮中位数，每轮 21 个外层样本、每样本 10 次调用。
完整 theta 链为五轮中位数，每轮 200 次；协议为五轮中位数，每轮 100 次。profile 采用前文的 500 次算术均值。
本节的 **cycles** 沿用论文标签，数值来自原始 TSC ticks；**Mcycles = TSC ticks / 10⁶**。
批量例程同时列出完整调用和每个有效实例耗时，加速比使用 ASM 单实例耗时除以向量每实例耗时。

### 论文项目与数据来源

| 论文表格或正文项目 | 本文件记录 | 最新数据 |
| --- | --- | --- |
| field-benchmarks | Fp/Fp² mul、sqr，各布局 | 10-04 |
| cubical-level1、cubical-higher-levels | 四种 cubical 布局 | 10-04 |
| xonly-level1、xonly-higher-levels | xMUL、xDBLMUL、七/八输出 biscalar | 10-04 |
| curve-other | ladder3pt、六点评估的 3-isogeny 链 | 10-04 |
| ec_dlog_weil 完整调用 | 5/35 两种阶的完整配对及离散对数 | 10-04 |
| theta-chain | 完整 (2,2)-isogeny 链 | 10-04 |
| protocol-matched | Public、ASM、AVX-512 的 K/E/D | 10-04 |
| profile-level1 | 前文三个等级的组件 profile | 10-04 |
| cross-level | 各例程及协议向量化区域的加速比 | 按上述项目重新计算 |
| theta-compare、gluing-comparison | DBLW、ADDComponents、GluingEval、generic codomain | 10-04 |
| 字段正文 | Level V 的 K=2/4/8 平方、RADIX-51/52 | 10-04 |
| 性能正文的 AVXSIKE 比较 | p434/p503/p610/p751 的 KEM | 10-04 |

本轮数据用于后续论文 benchmark 更新。Level V 四实例 xMUL 已采用 `4×2×1×1` 布局的八个 Fp lane；该次重测的协议组件 profile 也已记录在前文。
完整协议与组件 profile 均在本轮测量，分别使用未插桩中位数和插桩均值。

### 有限域 mul 与 sqr

每实例指一个 Fp 或 Fp² 元素；ASM 行为单元素调用。

| 等级 | 入口 | 实现 | 实例数 | cycles/call | cycles/实例 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | fp_mul | ASM | 1 | 96.40 | 96.40 | 1.00× | 10-04 |
| I | fpmul_mont_8x1w | AVX-512 | 8 | 227.24 | 28.41 | 3.39× | 10-04 |
| I | fp4_mont_mul | AVX-512 | 4 | 190.21 | 47.55 | 2.03× | 10-04 |
| I | fp2_mul | ASM | 1 | 301.43 | 301.43 | 1.00× | 10-04 |
| I | fp2_mul_8x1x1w | AVX-512 | 8 | 517.35 | 64.67 | 4.66× | 10-04 |
| I | fp2_mul_4x2x1w | AVX-512 | 4 | 350.86 | 87.72 | 3.44× | 10-04 |
| I | fp2_mul_2x2x2w | AVX-512 | 2 | 343.22 | 171.61 | 1.76× | 10-04 |
| I | fp2_sqr | ASM | 1 | 215.38 | 215.38 | 1.00× | 10-04 |
| I | fp2_sqr_8x1x1w | AVX-512 | 8 | 397.50 | 49.69 | 4.33× | 10-04 |
| I | fp2_sqr_4x2x1w | AVX-512 | 4 | 241.40 | 60.35 | 3.57× | 10-04 |
| I | fp2_sqr_2x2x2w | AVX-512 | 2 | 250.24 | 125.12 | 1.72× | 10-04 |
| III | fp_mul | ASM | 1 | 247.44 | 247.44 | 1.00× | 10-04 |
| III | fpmul_mont_8x1w | AVX-512 | 8 | 312.23 | 39.03 | 6.34× | 10-04 |
| III | fp4_mont_mul | AVX-512 | 4 | 362.11 | 90.53 | 2.73× | 10-04 |
| III | fp2_mul | ASM | 1 | 760.38 | 760.38 | 1.00× | 10-04 |
| III | fp2_mul_8x1x1w | AVX-512 | 8 | 1,085.28 | 135.66 | 5.61× | 10-04 |
| III | fp2_mul_4x2x1w | AVX-512 | 4 | 620.89 | 155.22 | 4.90× | 10-04 |
| III | fp2_mul_2x2x2w | AVX-512 | 2 | 621.78 | 310.89 | 2.45× | 10-04 |
| III | fp2_sqr | ASM | 1 | 524.34 | 524.34 | 1.00× | 10-04 |
| III | fp2_sqr_8x1x1w | AVX-512 | 8 | 687.94 | 85.99 | 6.10× | 10-04 |
| III | fp2_sqr_4x2x1w | AVX-512 | 4 | 386.93 | 96.73 | 5.42× | 10-04 |
| III | fp2_sqr_2x2x2w | AVX-512 | 2 | 434.02 | 217.01 | 2.42× | 10-04 |
| V | fp_mul | ASM | 1 | 412.86 | 412.86 | 1.00× | 10-04 |
| V | fpmul_mont_8x1w | AVX-512 | 8 | 839.52 | 104.94 | 3.93× | 10-04 |
| V | fp4_mont_mul | AVX-512 | 4 | 543.50 | 135.88 | 3.04× | 10-04 |
| V | fp2_mul | ASM | 1 | 1,301.78 | 1,301.78 | 1.00× | 10-04 |
| V | fp2_mul_8x1x1w | AVX-512 | 8 | 2,039.03 | 254.88 | 5.11× | 10-04 |
| V | fp2_mul_4x2x1w | AVX-512 | 4 | 1,137.88 | 284.47 | 4.58× | 10-04 |
| V | fp2_mul_2x2x2w | AVX-512 | 2 | 1,071.89 | 535.95 | 2.43× | 10-04 |
| V | fp2_sqr | ASM | 1 | 865.58 | 865.58 | 1.00× | 10-04 |
| V | fp2_sqr_8x1x1w | AVX-512 | 8 | 1,442.48 | 180.31 | 4.80× | 10-04 |
| V | fp2_sqr_4x2x1w | AVX-512 | 4 | 868.79 | 217.20 | 3.99× | 10-04 |
| V | fp2_sqr_2x2x2w | AVX-512 | 2 | 723.10 | 361.55 | 2.39× | 10-04 |

### Level V 平方的输入范围

K 表示入口接受的各分量上界 Kp。计时采用连续平方依赖链，输出保持 <2p，K=4/8 的输入范围由归档中的字段范围测试覆盖。
K=2/4/8 是不同的输入契约；下面分别给出 8×1×1 和 4×2×1 的完整调用及每元素耗时，数据日期为 10-04。

| K | 8×1×1 cycles/call | cycles/Fp² | 4×2×1 cycles/call | cycles/Fp² |
| --- | --- | --- | --- | --- |
| 2 | 1,182.26 | 147.78 | 705.36 | 176.34 |
| 4 | 1,286.90 | 160.86 | 756.98 | 189.25 |
| 8 | 1,442.48 | 180.31 | 868.79 | 217.20 |

### Level I RADIX-51 与 RADIX-52

下表单位为 cycles/Fp²，数据日期为 10-04。RADIX-52 采用五轮中位数，基准数值已按元素折算。

| 入口 | RADIX-51 | RADIX-52 | RADIX-52/RADIX-51 |
| --- | --- | --- | --- |
| fp2_mul_8x1x1w | 64.67 | 90.13 | 1.39× |
| fp2_sqr_8x1x1w | 49.69 | 71.56 | 1.44× |
| fp2_mul_4x2x1w | 87.72 | 100.21 | 1.14× |

### ec_dlog_weil 完整调用

本表补测 `ec_dlog_weil_5`、`ec_dlog_weil_35` 的完整调用，ASM 列为标量入口，AVX-512 列为对应的 `*_pairing_parallel` 入口；标量 Fp/Fp² 使用 BMI2/ADX 汇编。
两侧均从普通 `ec_basis_t` / `ec_curve_t` 输入开始，包含输入副本、输出初始化、完整 Weil 配对、字段离散对数、标量重构及输出写回；向量入口内部的表示转换也计入耗时。
fixture 构造和计时后的 checksum 位于计时外，四个标量输出均被消费。每次完整调用返回四个标量，下表直接报告完整调用耗时。
fixture 为 E0，5 型使用 `BASIS_C` / `FIVEpF`，35 型使用 `BASIS_CHALLENGE` / `THREE_FIVE_pF`。
本表使用普通输入接口；前文协议组件 profile 对应实际协议的 `*_pairing_parallel_51` 输入接口。

数据日期为 10-04，平台和编译设置与前文相同。本次新建 Release 构建目录，每个等级运行五轮；每轮 21 个外层样本，每个样本连续调用 10 次。
表中取五轮每调用中位数的中位数，加速比由该汇总值计算。原始单位为 TSC ticks，表中沿用 cycles/call 标签。

| 等级 | 完整操作 | ASM cycles/call | AVX-512 cycles/call | ASM/AVX |
| --- | --- | --- | --- | --- |
| I | ec_dlog_weil_5 | 4,835,712.80 | 1,355,574.00 | 3.57× |
| I | ec_dlog_weil_35 | 17,733,368.80 | 5,514,138.20 | 3.22× |
| III | ec_dlog_weil_5 | 17,679,127.60 | 4,358,725.40 | 4.06× |
| III | ec_dlog_weil_35 | 73,619,759.80 | 16,710,595.00 | 4.41× |
| V | ec_dlog_weil_5 | 40,328,457.60 | 9,683,711.00 | 4.16× |
| V | ec_dlog_weil_35 | 156,616,886.00 | 42,754,651.20 | 3.66× |

三个等级的曲线正确性检查 3/3 和独立 smoke 均通过；每轮 5/35 型的四个标量均与标量 oracle 一致，计时输出 checksum 也一致。
原始命令、日志、环境指纹、未舍入汇总及独立校验保存在本地 `2026-10-04-current-benchmarks/dlog/` 归档中。

### Cubical ladder

输入采用协议 Weil 配对 fixture；实例指一条有向 ladder。`cladder2x` 和 direct 的原始批量为五对、十条 ladder，下表按一次双 ladder 调用折算；4/8 路保留其完整调用。
数据日期为 10-04，加速比沿用论文的 `ref_biext_2x` 每条 ladder 基线。

| 等级 | 入口 | 实例数 | cycles/call | cycles/ladder | ASM/AVX |
| --- | --- | --- | --- | --- | --- |
| I | ASM | 1 | 1,329,053.04 | 1,329,053.04 | 1.00× |
| I | cladder2x | 2 | 648,450.24 | 324,225.12 | 4.10× |
| I | cladder2x_direct | 2 | 1,310,601.76 | 655,300.88 | 2.03× |
| I | cladder4x | 4 | 1,385,913.20 | 346,478.30 | 3.84× |
| I | cladder8x | 8 | 2,243,911.36 | 280,488.92 | 4.74× |
| III | ASM | 1 | 5,586,719.34 | 5,586,719.34 | 1.00× |
| III | cladder2x | 2 | 1,975,974.16 | 987,987.08 | 5.65× |
| III | cladder2x_direct | 2 | 3,265,361.28 | 1,632,680.64 | 3.42× |
| III | cladder4x | 4 | 3,739,523.00 | 934,880.75 | 5.98× |
| III | cladder8x | 8 | 6,608,101.20 | 826,012.65 | 6.76× |
| V | ASM | 1 | 12,110,927.56 | 12,110,927.56 | 1.00× |
| V | cladder2x | 2 | 8,996,962.84 | 4,498,481.42 | 2.69× |
| V | cladder2x_direct | 2 | 10,034,447.96 | 5,017,223.98 | 2.41× |
| V | cladder4x | 4 | 9,995,352.80 | 2,498,838.20 | 4.85× |
| V | cladder8x | 8 | 32,134,928.00 | 4,016,866.00 | 3.02× |

### xMUL 与 xDBLMUL

标量位长依次为 I: 128、III: 192、V: 256 bit，fixture 为 E0。
两侧均采用原生 Montgomery 域输入和完整输出，域转换放在计时外。xMUL、旧四路及八路 xDBLMUL 入口包含内部打包；1x4/2x4 与 packed 四路入口的输入准备在计时外，计时包含重编码、内核运算和输出写回。
七输出 biscalar 仍执行完整八路计算，按七个有效结果折算；四实例与八实例使用各自的有效输出数。

| 等级 | 入口 | 有效输出 | cycles/call | cycles/输出 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- | --- |
| I | scalar_xMULv2_1x | 1 | 447,814.80 | 447,814.80 | 1.00× | 10-04 |
| I | xMUL_2x4x1x1w | 2 | 232,529.60 | 116,264.80 | 3.85× | 10-04 |
| I | xMUL_4x2x1x1w | 4 | 466,092.80 | 116,523.20 | 3.84× | 10-04 |
| I | xMUL_8x1x1x1w | 8 | 799,261.60 | 99,907.70 | 4.48× | 10-04 |
| I | scalar_xDBLMUL_1x | 1 | 644,734.60 | 644,734.60 | 1.00× | 10-04 |
| I | xDBLMUL_1x4x2x1w | 1 | 253,205.40 | 253,205.40 | 2.55× | 10-04 |
| I | xDBLMUL_2x4x1x1w | 2 | 427,036.40 | 213,518.20 | 3.02× | 10-04 |
| I | xDBLMUL_4x_4x2x1w | 4 | 758,202.60 | 189,550.65 | 3.40× | 10-04 |
| I | xDBLMUL_4x2x1x1w | 4 | 660,782.00 | 165,195.50 | 3.90× | 10-04 |
| I | vec_biscalar_8x1w | 8 | 1,174,150.60 | 146,768.83 | 4.39× | 10-04 |
| III | scalar_xMULv2_1x | 1 | 1,987,707.80 | 1,987,707.80 | 1.00× | 10-04 |
| III | xMUL_2x4x1x1w | 2 | 675,370.20 | 337,685.10 | 5.89× | 10-04 |
| III | xMUL_4x2x1x1w | 4 | 1,294,865.20 | 323,716.30 | 6.14× | 10-04 |
| III | xMUL_8x1x1x1w | 8 | 2,933,303.60 | 366,662.95 | 5.42× | 10-04 |
| III | scalar_xDBLMUL_1x | 1 | 2,631,017.40 | 2,631,017.40 | 1.00× | 10-04 |
| III | xDBLMUL_1x4x2x1w | 1 | 708,776.00 | 708,776.00 | 3.71× | 10-04 |
| III | xDBLMUL_2x4x1x1w | 2 | 1,291,015.80 | 645,507.90 | 4.08× | 10-04 |
| III | xDBLMUL_4x | 4 | 2,069,628.20 | 517,407.05 | 5.09× | 10-04 |
| III | vec_biscalar_7of8 | 7 | 3,339,063.80 | 477,009.11 | 5.52× | 10-04 |
| III | vec_biscalar_8x1w | 8 | 3,337,376.60 | 417,172.08 | 6.31× | 10-04 |
| V | scalar_xMULv2_1x | 1 | 4,257,033.60 | 4,257,033.60 | 1.00× | 10-04 |
| V | xMUL_2x4x1x1w | 2 | 1,671,293.20 | 835,646.60 | 5.09× | 10-04 |
| V | xMUL_4x2x1x1w | 4 | 3,479,120.40 | 869,780.10 | 4.89× | 10-04 |
| V | xMUL_8x1x1x1w | 8 | 7,132,246.60 | 891,530.82 | 4.77× | 10-04 |
| V | scalar_xDBLMUL_1x | 1 | 5,745,562.00 | 5,745,562.00 | 1.00× | 10-04 |
| V | xDBLMUL_1x4x2x1w | 1 | 1,897,313.40 | 1,897,313.40 | 3.03× | 10-04 |
| V | xDBLMUL_2x4x1x1w | 2 | 2,957,293.00 | 1,478,646.50 | 3.89× | 10-04 |
| V | xDBLMUL_4x | 4 | 5,247,382.00 | 1,311,845.50 | 4.38× | 10-04 |
| V | vec_biscalar_7of8 | 7 | 8,131,855.60 | 1,161,693.66 | 4.95× | 10-04 |
| V | vec_biscalar_8x1w | 8 | 8,130,134.20 | 1,016,266.78 | 5.65× | 10-04 |

### ladder3pt 与 3-isogeny 链

ladder3pt 使用 448/704/896-bit 标量，向量调用返回两个结果；3-isogeny 行为完整六点评估链，每实例指一条完整链。
数据日期为 10-04。

| 等级 | 入口 | 实例数 | cycles/call | cycles/实例 | ASM/AVX |
| --- | --- | --- | --- | --- | --- |
| I | ec_ladder3pt_1x | 1 | 1,442,936.00 | 1,442,936.00 | 1.00× |
| I | ladder3pt_2x4x1x1w | 2 | 829,657.80 | 414,828.90 | 3.48× |
| I | ec_eval_three | 1 | 4,982,081.20 | 4,982,081.20 | 1.00× |
| I | vec_3isog_strategy | 1 | 2,067,523.00 | 2,067,523.00 | 2.41× |
| III | ec_ladder3pt_1x | 1 | 6,761,248.80 | 6,761,248.80 | 1.00× |
| III | ladder3pt_2x4x1x1w | 2 | 2,578,364.60 | 1,289,182.30 | 5.24× |
| III | ec_eval_three | 1 | 22,076,457.20 | 22,076,457.20 | 1.00× |
| III | vec_3isog_strategy | 1 | 6,022,426.20 | 6,022,426.20 | 3.67× |
| V | ec_ladder3pt_1x | 1 | 13,740,518.80 | 13,740,518.80 | 1.00× |
| V | ladder3pt_2x4x1x1w | 2 | 11,461,879.20 | 5,730,939.60 | 2.40× |
| V | ec_eval_three | 1 | 49,520,859.00 | 49,520,859.00 | 1.00× |
| V | vec_3isog_strategy | 1 | 20,705,649.00 | 20,705,649.00 | 2.39× |

### 完整 theta 链

两侧从相同输入表示开始，包含准备、完整计算和输出转换；每次调用评估一条完整链。数据日期为 10-04。

| 等级 | ASM cycles/call | AVX-512 cycles/call | ASM/AVX |
| --- | --- | --- | --- |
| I | 10,990,470.96 | 3,009,366.49 | 3.65× |
| III | 45,133,939.12 | 9,464,905.48 | 4.77× |
| V | 100,155,157.90 | 22,937,996.81 | 4.37× |

### 完整 POKÉ 协议

Public 使用 INKE 仓库公开实现的 C 字段运算和原协议序列；ASM 使用匹配的 `poke_modified.c`；AVX-512 使用向量协议。
Public/ASM 包含字段实现及协议序列的变化，ASM/AVX 对应匹配协议的向量化比较。K+E+D 是三个操作中位数之和。
下表为未插桩测量，单位 Mcycles，数据日期为 10-04。

| 等级 | 操作 | Public | ASM | Public/ASM | AVX-512 | ASM/AVX |
| --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 219.415 | 78.970 | 2.78× | 31.808 | 2.48× |
| I | encrypt | 53.159 | 19.544 | 2.72× | 6.348 | 3.08× |
| I | decrypt | 75.442 | 23.889 | 3.16× | 9.140 | 2.61× |
| I | K+E+D | 348.017 | 122.403 | 2.84× | 47.295 | 2.59× |
| III | keygen | 776.792 | 308.424 | 2.52× | 101.236 | 3.05× |
| III | encrypt | 188.378 | 82.667 | 2.28× | 19.198 | 4.31× |
| III | decrypt | 269.166 | 95.963 | 2.80× | 32.136 | 2.99× |
| III | K+E+D | 1234.336 | 487.054 | 2.53× | 152.570 | 3.19× |
| V | keygen | 1700.544 | 724.804 | 2.35× | 253.656 | 2.86× |
| V | encrypt | 401.199 | 183.723 | 2.18× | 45.505 | 4.04× |
| V | decrypt | 613.847 | 210.999 | 2.91× | 73.883 | 2.86× |
| V | K+E+D | 2715.589 | 1119.526 | 2.43× | 373.045 | 3.00× |

### 匹配协议的 C / ASM / AVX-512 profile

三侧使用匹配协议工作量，以下为每项操作 500 次插桩执行的均值，单位 Mcycles。
C/ASM 衡量匹配序列下的标量实现变化，ASM/AVX-512 衡量向量化变化。

| 等级 | 操作 | Matched C | ASM | C/ASM | AVX-512 | ASM/AVX |
| --- | --- | --- | --- | --- | --- | --- |
| I | keygen | 165.623 | 81.704 | 2.03× | 34.954 | 2.34× |
| I | encrypt | 42.816 | 19.366 | 2.21× | 6.345 | 3.05× |
| I | decrypt | 54.799 | 24.332 | 2.25× | 9.596 | 2.54× |
| III | keygen | 572.358 | 329.272 | 1.74× | 111.069 | 2.96× |
| III | encrypt | 154.277 | 83.846 | 1.84× | 18.901 | 4.44× |
| III | decrypt | 198.232 | 99.165 | 2.00× | 34.432 | 2.88× |
| V | keygen | 1332.571 | 753.136 | 1.77× | 274.064 | 2.75× |
| V | encrypt | 329.397 | 183.618 | 1.79× | 45.713 | 4.02× |
| V | decrypt | 469.327 | 215.597 | 2.18× | 77.252 | 2.79× |

### 协议中的向量化区域

区域为 3-isogeny 链、(2,2)-isogeny 链、Weil 配对与离散对数、双标量乘和标量乘五类互不重叠作用域的总和，包含作用域内部的准备和表示转换。
这里使用前文组件 profile 的均值，单位 Mcycles。

| 等级 | 操作 | ASM | AVX-512 | ASM/AVX | 日期 |
| --- | --- | --- | --- | --- | --- |
| I | keygen | 64.315 | 17.285 | 3.72× | 10-04 |
| I | encrypt | 19.125 | 6.198 | 3.09× | 10-04 |
| I | decrypt | 20.300 | 5.370 | 3.78× | 10-04 |
| I | K+E+D | 103.740 | 28.854 | 3.60× | 10-04 |
| III | keygen | 265.992 | 48.974 | 5.43× | 10-04 |
| III | encrypt | 83.059 | 18.455 | 4.50× | 10-04 |
| III | decrypt | 81.854 | 16.643 | 4.92× | 10-04 |
| III | K+E+D | 430.905 | 84.071 | 5.13× | 10-04 |
| V | keygen | 593.753 | 126.639 | 4.69× | 10-04 |
| V | encrypt | 182.054 | 44.836 | 4.06× | 10-04 |
| V | decrypt | 178.619 | 40.460 | 4.41× | 10-04 |
| V | K+E+D | 954.426 | 211.935 | 4.50× | 10-04 |

### 跨等级加速比

各项使用本文件的最新测量。括号内是该例程加速比除以同等级 Fp² 8×1×1 乘法加速比；K+E+D 使用上表五类区域总和。

| 组件 | 布局 | I | III | V |
| --- | --- | --- | --- | --- |
| Fp² mul | 8×1×1 | 4.66× | 5.61× | 5.11× |
| Fp² sqr | 8×1×1 | 4.33× | 6.10× | 4.80× |
| Cubical | 8×1×1×1 | 4.74× (1.02) | 6.76× (1.21) | 3.02× (0.59) |
| xMUL | 8×1×1×1 | 4.48× (0.96) | 5.42× (0.97) | 4.77× (0.93) |
| xMUL | 2×4×1×1 | 3.85× (0.83) | 5.89× (1.05) | 5.09× (1.00) |
| ladder3pt | 2×4×1×1 | 3.48× (0.75) | 5.24× (0.94) | 2.40× (0.47) |
| (2,2)-chain | mixed | 3.65× (0.78) | 4.77× (0.85) | 4.37× (0.85) |
| Cubical | 2×4×1×1 | 4.10× (0.88) | 5.65× (1.01) | 2.69× (0.53) |
| xDBLMUL | 2×4×1×1 | 3.02× (0.65) | 4.08× (0.73) | 3.89× (0.76) |
| 3-isogeny chain | mixed | 2.41× (0.52) | 3.67× (0.65) | 2.39× (0.47) |
| K+E+D 向量化区域 | — | 3.60× | 5.13× | 4.50× |

### Theta 子步骤的比较

以下比较把对应公式放在本项目的 AVX-512 字段后端测量，数据日期为 10-04。
DBLW 从已打包的 projective kernel、affine seed 和曲线常数开始，包含 stack 倍点、恢复或逐段坐标转换及全部 Jacobian 输出；共同的初始 seed lift、输入打包和曲线常数打包位于计时外。
ADDComponents 从已打包的 Jacobian P/Q/A 到已打包的 U/V/W，包含字段约简。GluingEval 直接调用当前生产的两种公式入口，从相同 ADDComponents 输出到两组 theta 输出，包含矩阵作用、线性运算和范围修正。
generic codomain 比较采用两侧的 cached 入口。

| 等级 | 步骤 | A | A cycles/call | B | B cycles/call | 比值方向 | 比值 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | stack | x-only ladder + recovery | 477,470.00 | DBLW | 336,338.00 | A/B | 1.420 |
| I | addcomponents | 本项目 packed 公式 | 4,980.97 | Alg.11 | 4,988.09 | B/A | 1.001 |
| I | gluing | Alg.13: 10M8+2S8 | 7,372.00 | 本项目: 11M8 | 6,460.00 | A/B | 1.141 |
| I | generic | 2M8 cached | 1,681.35 | 3M4 cached | 1,714.59 | A/B | 0.981 |
| III | stack | x-only ladder + recovery | 1,316,092.00 | DBLW | 1,115,110.00 | A/B | 1.180 |
| III | addcomponents | 本项目 packed 公式 | 9,131.28 | Alg.11 | 9,157.41 | B/A | 1.003 |
| III | gluing | Alg.13: 10M8+2S8 | 14,554.00 | 本项目: 11M8 | 12,996.00 | A/B | 1.120 |
| III | generic | 2M8 cached | 3,225.73 | 3M4 cached | 3,062.45 | A/B | 1.053 |
| V | stack | x-only ladder + recovery | 3,521,840.00 | DBLW | 2,590,042.00 | A/B | 1.360 |
| V | addcomponents | 本项目 packed 公式 | 16,710.50 | Alg.11 | 18,849.19 | B/A | 1.128 |
| V | gluing | Alg.13: 10M8+2S8 | 27,018.00 | 本项目: 11M8 | 24,890.00 | A/B | 1.085 |
| V | generic | 2M8 cached | 6,500.26 | 3M4 cached | 6,047.72 | A/B | 1.075 |

GluingEval 每次调用处理两个 theta 点；上表 gluing 的每点耗时为完整调用耗时除以 2，对应论文 `gluing-comparison`。

### AVXSIKE-LL 与 PQCrypto-SIDH v3.4

在同一机器上比较 AVXSIKE-LL 与 PQCrypto-SIDH 的 x64 ASM 后端，数据日期为 10-04，第三方程序使用 GCC 15.2.0。
每组取五轮中位数，每轮 100 次；每对 ASM/AVX 输出 checksum 相同。本轮从本地第三方源码重新编译两个后端，构建来源记录在本地归档的 `avxsike/environment.json`。
单位为 Mcycles；KEM 汇总为 KeyGen、Encaps、Decaps 三个中位数之和。

| 参数 | 操作 | ASM | AVXSIKE-LL | ASM/AVX |
| --- | --- | --- | --- | --- |
| p434 | KeyGen | 4.429 | 1.881 | 2.35× |
| p434 | Encaps | 7.261 | 2.043 | 3.55× |
| p434 | Decaps | 7.750 | 3.260 | 2.38× |
| p434 | KEM | 19.440 | 7.183 | 2.71× |
| p503 | KeyGen | 6.645 | 2.412 | 2.76× |
| p503 | Encaps | 10.941 | 2.768 | 3.95× |
| p503 | Decaps | 11.644 | 4.254 | 2.74× |
| p503 | KEM | 29.231 | 9.434 | 3.10× |
| p610 | KeyGen | 11.096 | 6.135 | 1.81× |
| p610 | Encaps | 20.361 | 7.570 | 2.69× |
| p610 | Decaps | 20.520 | 11.570 | 1.77× |
| p610 | KEM | 51.976 | 25.275 | 2.06× |
| p751 | KeyGen | 18.602 | 7.363 | 2.53× |
| p751 | Encaps | 30.039 | 8.521 | 3.53× |
| p751 | Decaps | 32.319 | 12.783 | 2.53× |
| p751 | KEM | 80.960 | 28.666 | 2.82× |

### 本地原始数据、命令与验证

本节记录对应的本地归档位置：

- 集成前测量：`performance-data/2026-10-04-current-benchmarks/`，其中 `extra/`、`avxsike/`、`dlog/` 分别保存补充、第三方和完整 Weil 离散对数记录。
- 四路 xDBLMUL 集成：`performance-data/2026-10-04-xdbmul4-integration/`。
- 八路 xMUL 接入：`performance-data/2026-10-04-xmul8/`。

各目录中的 `summary.json`、`records.json`、`environment.json` 和验证日志保存数值、命令、指纹及执行结果。

| 归档 | 数值和原始记录 | 验证 |
|---|---|---|
| 10-04 主测量 | `summary.json`、`records.json` | `validation.json` |
| 10-04 theta/RADIX 补充 | `summary.json`、`records.json` | 主测量 `validation.json`，含公式 oracle |
| 10-04 AVXSIKE | `summary.json`、`records.json` | 主测量 `validation.json`，含 checksum 比对 |
| 10-04 ec_dlog_weil 补测 | `summary.json`、`records.json` | `dlog/validation.json` |


上述集成前快照包含 342 次测量调用：主实验 222 次、补充实验 65 次、第三方实验 40 次、ec_dlog_weil 补测 15 次。Vector 完整 CTest 62/62、ASM 相关检查 6/6、RADIX-52 相关检查 3/3、参考 C 曲线检查 5/5，以及三个等级的 C/ASM/Vector profile smoke 共 9/9 均已通过；ec_dlog_weil 新构建的曲线正确性检查 3/3 也已通过。每条实际命令、循环参数、退出码、运行时长和原始 stdout 路径均记录在对应 `records.json`。
集成前快照的覆盖和表格行数记录在本地归档的 `manifest.json`。

## xDBLMUL 四路内核集成后（2026-10-04）

三个等级均已提供 `xDBLMUL_4x2x1x1w`。`endomorphism_apply_basis` 的六个结果统一为四路加两路：四路计算 three-basis 的 P/Q/P−Q 和 even-basis 的 P，使用 257/386/514 bit；两路尾批计算 even-basis 的 Q/P−Q，使用 128/192/256 bit。三个等级该生产函数的源码相同。

四路入口的 scalar row 使用 `NWORDS_ORDER`（7/11/14 words），状态复制覆盖 `FP51_LIMBS`（9/13/17 limbs）；lane 7..0 为 X0/Z0/X1/Z1/X2/Z2/X3/Z3。E0 曲线批次采用一次乘法的倍点公式；含非 E0 曲线的批次采用通用公式。

### 新源码测量

原生 Linux、Ryzen 7 9700X、CPU 7、SMT/boost 关闭、Clang 21.1.8、Release，flags 与前述测量一致。原始单位为 TSC ticks；表格沿用 cycles 显示。内核使用未插桩构建，五次运行各含 20×5 次调用，取各次中位数的中位数。该表为 E0、128/192/256 bit；两种六实例组合都预先完成输入规范化和打包，计时包含重编码、运算、解包和输出写回。

| 等级 | 四路 cycles/call | 2+2+2 cycles/六结果 | 4+2 cycles/六结果 | (2+2+2)/(4+2) |
| --- | --- | --- | --- | --- |
| I | 583,490.00 | 1,048,754.40 | 939,246.00 | 1.117× |
| III | 1,702,726.80 | 3,121,798.80 | 2,738,409.20 | 1.140× |
| V | 4,360,424.00 | 7,480,018.80 | 6,842,371.20 | 1.093× |

生产 profile 从本轮开始时保存的工作区重建修改前对照，每个等级交替运行 before/after 五轮，每轮 20 个样本。下表取 100 个样本均值，单位 Mcycles。Double-scalar 是完整 KeyGen 类别，含 endomorphism 内的矩阵计算、输入准备、打包和转换，以及其他双标量作用域；每次 KeyGen 均为六个计时作用域。Full 含随机整数表示流程，其轮间波动见原始数据。

| 等级 | Double-scalar 修改前 | Double-scalar 修改后 | 耗时下降 | 修改后 KeyGen Full |
| --- | --- | --- | --- | --- |
| I | 3.701 | 3.116 | 15.81% | 37.808 |
| III | 8.852 | 8.754 | 1.11% | 108.610 |
| V | 26.227 | 22.619 | 13.75% | 275.438 |

### Level V 范围与调用审查

`[Kp]` 表示每个 carried 实部/虚部在 `[0,Kp)`。倍点和加法的状态入口/出口均为 `[2p]`，Hadamard 的差使用 `+2p`，得到 `[4p]`。最大乘法为 `[4p]×[4p]`，`AB=16`；使用普通 `fp2_mul` 将虚部可能的 `[3p]` 收回 `[2p]`。平方采用 `fp2_sqr4p`，输出 `[2p]`。通用倍点及 E0 倍点的每个式子已在代码旁标注范围。

Level V 的 `R=2^867`、`R/p≈27.6143`。乘法实部绝对分子 `<16p²`，虚部 `<32p²`；带 `4p` 偏置的平方实部 `<36p²`、虚部 `<32p²`，REDC 后均 `<3p`，一次减 `2p` 即闭合到 `[2p]`。所有最大 `[8p]` 字段内加减结果都 `<R`，carry 后每个 limb `<2^51`。整数界限和逐式推导见归档。

生产双标量调用序列现在在三个等级相同：六实例用 4+2，三实例用 2+1，单实例用 1x4，八实例用八路 biscalar。Level III 的旧 `fp8_t` xADD/xDBL 接口统一命名为 `4x1x2x1w`，相关 HD 调用和测试已同步。剩余四实例 xMUL 差异对应既有调优：I 采用八路入口的四个有效结果，III/V 采用两次两路；Level V 的范围收缩与专用平方也有实际范围依据。

验证：Release 全部 62 项 CTest 通过，包括三等级 GF/EC/HD、KAT、协议往返和生产输入 oracle。新增检查覆盖四种标量奇偶组合、零/一位标量、协议长位宽、七类接近 p/2p 的输入、非规范代表、全部输出别名，以及 E0/非 E0 混合曲线。三个等级生产测试捕获每次 KeyGen 的一个四路批次和一个短位宽两路尾批，并逐一比较六个结果。

完整范围推导、构建与审查说明保存在四路集成的本地归档 `README.md`；原始命令、未舍入汇总和源码/二进制指纹分别保存在 `records.json`、`summary.json` 和 `environment.json`。

## 2026-10-04：III/V 真八路 xMUL 接入

III/V `xMUL_8x1x1x1w` 已改为八个独立 lane 的 Montgomery ladder，删除批量求逆及四次双路转发。KeyGen 第一批为六个有效输出加两个 dummy，第二批合并 PQ2.P/Q，产出八个有效结果；scalar profile 的 KeyGen 调用数为 3。最终 66 项 CTest 和两项 III/V profile 检查通过。

本轮五进程中位数，CPU 7、Clang Release，完整入口含内部打包和输出写回：

| 等级 | 真八路 TSC ticks/结果 | 同轮 2×4 TSC ticks/结果 | 每结果耗时下降 |
|---|---:|---:|---:|
| III | 293,419.85 | 341,160.20 | 13.99% |
| V | 723,189.875 | 844,261.20 | 14.34% |

以上为开发重测的实际接口比较，2×4 使用预备仿射 A，八路使用预备射影 A24/C24；完整协议本轮只验证接入和计数，未测定 KeyGen 加速比。此前表中 III/V 八路数值对应旧转发实现，保留为历史快照。原始记录、边界、哈希及验证保存在八路接入的本地归档中，其他入口及旧四路命名的检查记录在其 `audit.md`。

### 2026-10-04: existing 4x1x2x1 + 2x4x1x1 versus 8x1x1x1, six results

On a common legal six-instance workload, existing four-plus-two reduced batch
TSC ticks by 13.19% / 15.59% / 11.27% at levels I / III / V with affine tail
coefficients ready. Including one E1 affine preparation gives reductions of
6.22% / 7.58% / 4.61%. All six outputs passed scalar oracles; five repeated
processes, three saved fixtures, CPU 7, Release Clang 21.1.8.

The existing four-way API couples `[E0,E0,E1,E1]` curves with `[k0,k1,k0,k1]`
scalars. It cannot directly express four of KeyGen's three `E0/q` plus three
`E1/inverse` tasks. The benchmark changes two scalar assignments to obtain a
legal common workload, so these numbers are not a production KeyGen speedup.
See [inputs, boundaries and raw results](performance-data/2026-10-04-xmul6/README.md).

### 2026-10-05: independent four-way API, actual KeyGen six-instance inputs

Generalized `xMUL_4x1x2x1w` to four independent scalar/curve inputs on all four
vector backends; existing production callers and profile wrappers are adapted.
With the original captured KeyGen first batches (no altered scalar assignment),
four-plus-two reduces six-result batch TSC ticks by 13.17% / 12.80% / 10.38%
at levels I / III / V when E1 affine coefficients are ready. Charging one E1
normalization gives 6.24% / 4.88% / 3.84%. KeyGen routing is unchanged; these
are batch measurements, not full-protocol speedups. This supersedes the input
restriction in the preceding 2026-10-04 entry.
See [implementation, validation and raw data](performance-data/2026-10-05-xmul4-independent/README.md).

### 2026-10-05: KeyGen first-batch production routing

RADIX-51 I/III/V now route the first six-instance batch through four-plus-two.
III/V reuse E01_aff[1]; I prepares E1 affine A once. Six points are updated in
place with two scalar arrays; dummy inputs are removed. Production scalar-oracle
checks and protocol/KAT coverage pass; component-profile counts are updated.
[Validation logs](performance-data/2026-10-05-keygen42/README.md).
