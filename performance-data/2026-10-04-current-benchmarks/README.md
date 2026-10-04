# 2026-10-04 当前工作区 benchmark 重测

本目录记录从当前 POKÉ 工作区重新构建、检查和测量的结果。正式计时包含本地未提交的修改；工作区差异保存于 `worktree.patch`，完整源码指纹保存于 `environment.json`。

## 测量范围

- 三个等级的 ASM / AVX-512 字段 mul、sqr 和各向量布局，Level V 的 K=2/4/8 平方。
- Cubical ladder、xMUL、xDBLMUL、七/八输出 biscalar、ladder3pt、完整六点评估 3-isogeny 链。
- `ec_dlog_weil_5/35` 的普通输入接口完整调用：标量 ASM 与 `*_pairing_parallel`，另建当前源码构建和五轮补测。
- 完整 theta 链、Public / matched ASM / Vector 的 KeyGen、Encrypt、Decrypt。
- 三个等级的 matched C / ASM / Vector 组件 profile，每轮 100 次、五轮均值。
- 当前生产 GluingEval、DBLW/ADDComponents 公式对照、cached generic codomain、Level I RADIX-52。
- 从本地第三方源码重建的 AVXSIKE-LL / PQCrypto-SIDH v3.4，四组参数的 KEM。

原始单位为 TSC ticks，计时程序绑定 CPU 7 并关闭进程 ASLR。SMT/boost 状态、平台和编译参数在环境与构建记录中保存。每组重复次数见 `environment.json` 的 jobs；主实验 222 次、补充 65 次、第三方 40 次，另有 `dlog/` 的 15 次完整调用补测，总计 342 次。

## 复现

新测量应使用新目录，运行脚本拒绝覆盖已有原始记录。

1. `python3 prepare.py` 新建九套构建配置，运行所选正确性检查并冻结可执行文件。
2. `python3 native-interface/build.py` 从当前 curve-bench.c 生成对称计时边界的 benchmark，执行标量 oracle。
3. `python3 prepare-extra.py` 重建补充驱动，GluingEval 计时直接调用当前生产入口，运行公式和坐标 oracle。
4. `python3 avxsike/prepare.py` 复制本地第三方源码并重新编译，验证两侧 checksum。
5. 运行三个 profile 构建的 CTest；新鲜 Vector 构建还运行完整 62 项 CTest。
6. `python3 campaign.py` 顺序运行主实验、补充实验和第三方测量。
7. `python3 report-main.py`、`python3 report-extra.py` 从本轮 stdout 生成 summary 与 samples。
8. 在新建的 `dlog/` 目录运行 `python3 run.py`、`python3 report.py`，补测普通输入接口的完整配对与离散对数，参见 [dlog 说明](dlog/README.md)。
9. `python3 profile-document.py`、`python3 document.py` 生成三个等级的 profile 及论文 benchmark 文档。
10. `python3 validate.py` 独立复核原始日志、表格数值、计时归属、链接及源码/二进制哈希，并调用 dlog 的独立校验；通过后将本目录的 `performance.md` 安装到根目录。

命令从本目录执行。源码和二进制在测量前后进行哈希比较；每条实际命令和返回码保存于 records.json 或各子目录对应文件。

## Profile 调用次数修正

首次 profile smoke 在 III/V KeyGen 上复现 `scalar_multiplication expected=4 actual=8`。当前 KeyGen 包含两组三次双路 xMUL 和两次其他 xMUL，作用域数应为 8；Level I 维持 4。
`src/poke/ref/pokex/test/poke-component-profile.c` 的预期按等级更新。失败和修正后日志分别为 `build-evidence/profile-smoke-Vector-before.log` 与 `build-evidence/profile-smoke-Vector.log`。
