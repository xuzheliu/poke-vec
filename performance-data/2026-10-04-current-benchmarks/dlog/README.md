# ec_dlog_weil 完整 benchmark 补测

本目录以当前工作区源码新建 Clang Release 构建，运行已有 `curve-bench --case dlog`。标量入口 `ec_dlog_weil_5/35` 使用 BMI2/ADX Fp/Fp²，向量入口为对应的 `*_pairing_parallel`。

两侧使用普通 `ec_basis_t` / `ec_curve_t` 输入，计时覆盖输入副本、输出初始化、完整配对、离散对数、标量重构和写回；向量内部表示转换也在计时内。每次完整调用返回四个标量。fixture 构造和结果 checksum 在计时外。协议 profile 使用 `*_pairing_parallel_51` 接口，其数值按协议实际输入边界计时。

原生 Linux、CPU 7、SMT/boost 关闭、每次进程使用 `setarch -R`；原始单位为 TSC ticks。三个等级分别执行五轮，每轮 21 个样本、每样本 10 次调用，表格取五轮中位数的中位数。`samples.json` 保存各轮中位数与均值，`summary.json` 还保存中位数的跨轮最小值和最大值。

运行 `run.py` 前需使用新目录；脚本拒绝覆盖已有构建或测量。构建日志、三个曲线正确性测试和 smoke 日志保存在本目录，正式测量的命令与 stdout 见 `records.json`。源代码差异见 `worktree.patch`，源码、二进制和平台指纹见 `environment.json`，测量结束复核见 `end-audit.json`。

运行 `python3 report.py` 汇总本轮日志，再运行上级目录的 `document.py` 生成性能文档。`python3 validate.py` 独立核对 15 个日志、标量/向量输出一致性、源码和二进制哈希及文档中的六行结果；上级 `validate.py` 将该补测并入总体校验。

驱动 stdout 中的 `total minus dlog-only` 是分别计时所得差值；完整调用表直接使用总耗时。
