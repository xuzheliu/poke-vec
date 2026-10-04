from pathlib import Path
import json

root = Path('/home/xuzheliu/桌面/poke./poke')
dirs = {n:'2026-10-04-current-benchmarks' for n in (1,3,5)}
cats = {
    'keygen': ['integer_representation', 'three_isogeny_chain', 'two_two_isogeny_chain', 'torsion_basis_generation', 'weil_pairing_discrete_logarithms', 'double_scalar_multiplication', 'scalar_multiplication', 'other'],
    'encrypt': ['three_isogeny_chain', 'double_scalar_multiplication', 'scalar_multiplication', 'other'],
    'decrypt': ['two_two_isogeny_chain', 'torsion_basis_generation', 'weil_pairing_discrete_logarithms', 'double_scalar_multiplication', 'scalar_multiplication', 'other'],
}
labels = {'integer_representation': '整数表示', 'three_isogeny_chain': '3-isogeny 链', 'two_two_isogeny_chain': '(2,2)-isogeny 链', 'torsion_basis_generation': '挠点基生成', 'weil_pairing_discrete_logarithms': 'Weil 配对与离散对数', 'double_scalar_multiplication': '双标量乘', 'scalar_multiplication': '标量乘', 'other': 'Other', 'full': '**Full**'}
phases = {'keygen': 'KeyGen', 'encrypt': 'Encrypt', 'decrypt': 'Decrypt'}
profiles = {}
for level, name in dirs.items():
    summary = json.loads((root / 'performance-data' / name / 'summary.json').read_text())
    profiles[level] = {}
    for tag in ('ASM', 'Vector'):
        profiles[level][tag] = summary['profile'][str(level)][tag]

def value(level, tag, phase, category):
    p = profiles[level][tag]
    if category == 'other':
        return sum(p[f'{phase}/{c}'] for c in ('integer_modular_inversion', 'hash_xof', 'other_uninstrumented'))
    return p[f'{phase}/{category}']

lines = '''# POKÉ 三个等级的组件 Profile

## ASM 与 AVX-512 对比

本节根据当前源码重新测量 Level I、III、V 的组件 profile，分别记录 KeyGen、Encrypt、Decrypt 的 ASM 和向量化耗时、占比及加速比。
ASM 使用匹配协议源码 [poke_modified.c](src/poke/ref/pokex/poke_modified.c)，通过 `POKE_BUILD_TYPE=asm`、`POKE_MATCHED_BASELINE=ON`、`POKE_COMPONENT_PROFILE=ON` 构建。
其 Fp/Fp² 运算使用 BMI2/ADX 汇编。AVX-512 使用各等级的向量协议源码，向量后端依次为 `r51p431`、`r51p648`、`r51p863`；两侧采用匹配的协议工作量。

### 数据与统计口径

| 等级 | 测量日期 | 数据来源 |
|---|---|---|
| I | 2026-10-04 | [本轮重测数据](performance-data/2026-10-04-current-benchmarks/README.md) |
| III | 2026-10-04 | [本轮重测数据](performance-data/2026-10-04-current-benchmarks/README.md) |
| V | 2026-10-04 | [本轮重测数据](performance-data/2026-10-04-current-benchmarks/README.md) |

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
'''.splitlines()
for level in (1, 3, 5):
    for phase in phases:
        a, b = [value(level, tag, phase, 'full') for tag in ('ASM', 'Vector')]
        lines.append(f'| { {1:"I",3:"III",5:"V"}[level]} | {phases[phase]} | {a/1e6:.3f} | {b/1e6:.3f} | {a/b:.2f}× |')
for level in (1, 3, 5):
    lines += ['', f'### Level { {1:"I",3:"III",5:"V"}[level]}', '', '| 阶段 | 类别 | ASM (Mcycles) | ASM 占比 (%) | AVX-512 (Mcycles) | AVX-512 占比 (%) | ASM/AVX-512 |', '|---|---|---:|---:|---:|---:|---:|']
    for phase, categories in cats.items():
        for category in categories + ['full']:
            a, b = [value(level, tag, phase, category) for tag in ('ASM', 'Vector')]
            fa, fb = [value(level, tag, phase, 'full') for tag in ('ASM', 'Vector')]
            lines.append(f'| {phases[phase]} | {labels[category]} | {a/1e6:.3f} | {100*a/fa:.2f} | {b/1e6:.3f} | {100*b/fb:.2f} | {a/b:.2f}× |')

(root/'performance-data/2026-10-04-current-benchmarks/profile.md').write_text('\n'.join(lines)+'\n')
