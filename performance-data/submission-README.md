# Performance 提交材料

根目录 [performance.md](../performance.md) 汇总三个等级的 ASM/AVX-512 profile、论文 benchmark、完整 ec_dlog_weil 调用与生产批次测量。各表按对应日期、源码快照和计时边界解释。

- [当前工作区重测](2026-10-04-current-benchmarks/README.md)：342 次测量，包含三个等级的完整 profile、字段/曲线/协议、Weil 离散对数和第三方对照。
- [四路 xDBLMUL 集成](2026-10-04-xdbmul4-integration/README.md)：45 次最终测量、4+2 调度、Level V 范围分析、原始日志与 62 项测试记录。
- `2026-10-04-xmul8/` 保存后续八路 xMUL 修改的独立日志、汇总和环境信息。

提交保留原始 stdout、records/summary/environment/validation JSON、构建与测试日志、测量驱动和源码差异。构建目录、可执行文件以及第三方完整源码树保留在本地；二进制 SHA-256 和第三方版本仍保存于环境记录。原始脚本中的绝对路径对应测量机器，重测时应在新目录重新构建并更新路径及指纹。

各目录的 validation.json 是该次测量完成时的校验记录。原始 validate.py 会比较当时的源码和二进制，需使用对应快照及重建的二进制运行。后续源码改动不会重新归属既有测量。提交校验另行核对原始日志、汇总数值、表格、材料 SHA-256 及根文档链接，运行 `python3 performance-data/submission-check.py` 重查归档数值，结果记录于 submission-validation.json；材料清单见 submission-manifest.json。
