# POKÉ 性能记录与论文 Benchmark

## 2026-10-14 Table 4 三等级重测

以下十项对应论文 `tab:chain-steps`。ASM 为同一 opt 构建内、使用 BMI2/ADX 有限域汇编的标量数学调度；AVX 为对应的 RADIX-51 AVX-512 入口。数据来自当前工作区重新构建的源码快照。时间单位为 **TSC ticks/实例**，加速比为未舍入的 ASM 中位数除以 AVX 中位数。Gluing/Generic Eval 和 ThetaDBL 按点计；codomain 按余域计；SplittingIsogeny 按一次完整拆分计。

| Operation | #Inst. | I ASM | I AVX | I ASM/AVX | III ASM | III AVX | III ASM/AVX | V ASM | V AVX | V ASM/AVX |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GluingCodomain1x | 1 | 16,302.00 | 3,918.75 | 4.1600× | 40,795.38 | 7,863.62 | 5.1879× | 68,737.25 | 14,354.50 | 4.7886× |
| GluingEval2x | 2 | 24,667.94 | 5,587.19 | 4.4151× | 62,188.19 | 10,971.31 | 5.6683× | 104,845.56 | 19,840.75 | 5.2844× |
| GluingEvalSpecial2x | 2 | 8,789.88 | 1,923.75 | 4.5691× | 22,186.06 | 3,878.38 | 5.7205× | 36,956.19 | 7,158.25 | 5.1627× |
| GenericCodomain8Torsion | 1 | 5,619.25 | 1,543.75 | 3.6400× | 14,031.50 | 2,935.50 | 4.7799× | 22,966.25 | 5,814.00 | 3.9502× |
| ThetaPrecomp | 1 | 4,678.75 | 1,277.75 | 3.6617× | 12,022.25 | 2,427.25 | 4.9530× | 19,733.88 | 4,811.75 | 4.1012× |
| ThetaDBL2x | 2 | 4,516.06 | 960.69 | 4.7009× | 11,433.25 | 1,928.50 | 5.9286× | 18,601.00 | 3,665.81 | 5.0742× |
| GenericEval2x | 2 | 2,484.25 | 523.69 | 4.7438× | 6,235.56 | 1,065.19 | 5.8540× | 9,819.44 | 2,193.31 | 4.4770× |
| GenericEval4x | 4 | 2,474.75 | 496.97 | 4.9797× | 6,241.50 | 992.16 | 6.2908× | 9,834.88 | 2,005.69 | 4.9035× |
| GenericEval8x | 8 | 2,468.22 | 484.80 | 5.0912× | 6,215.67 | 973.16 | 6.3871× | 9,829.83 | 1,954.62 | 5.0290× |
| SplittingIsogeny | 1 | 52,793.88 | 15,468.38 | 3.4130× | 127,195.50 | 29,578.25 | 4.3003× | 212,208.62 | 51,143.25 | 4.1493× |

主表 Gluing、Splitting 和 ChangeOfBasis 使用未缩放的真实输入；Generic 各项汇总全部正常 Hadamard 帧的真实链状态，按 fixture 等权，未混入末步 no_h 或多次调用组合。每个主表格单元使用三轮 × 五进程 × 101 对样本；有多个 fixture 时合并它们的全部样本。先对 ticks/reps 汇总，再除以每次调用的实例数。Splitting 日志的 outputs=6 表示六对点，主表 #Inst.=1 表示整个拆分；两条曲线输出同样计时。

**计时边界。** GluingCodomain 从已准备的 N 和原生乘积开始，到原生 L 写回；GluingEval 从已准备的 N/J、曲线与点输入开始，到原生 theta 输出。GluingEvalSpecial 使用通用 special 入口的对应标量公式。GenericCodomain 包括 B/I 输出；ThetaPrecomp 包括 N/D 输出；ThetaDBL 和 GenericEval 使用已打包的点与帧，到原生向量输出。输入生成、外部打包、表示转换及准备在这些内核的计时外；入口内部的范围修正、Hadamard、布局操作和输出均计时。

SplittingIsogeny 从最终 theta null 与六个 theta 点开始，包括十个零测试、矩阵选择与应用、两条曲线参数恢复、六对 x-only 点转换及全部原生输出写回；输出为两组 (A:C) 和六对 (X:Z)。初始输入打包在计时外，内部布局转换与拆包在计时内。输出保持射影形式。测试构建从当前生产代码提取完整拆分及写回段，结果对应该测试边界的机器码。

**环境与采样。** AMD Ryzen 7 9700X，Linux，Clang 21.1.8，Release -O3；保留 CMake 的 BMI2/ADX/AVX-512 ISA 选项，使用 -fno-vectorize -fno-slp-vectorize 关闭自动向量化。CPU 7，powersave governor，boost 关闭，每核一个硬件线程。三轮，每轮每项五个独立进程；每进程八组预热、101 组 AB/BA，每时间区间重复 16 次。保留全部已接受进程的样本；CPU 时间/墙钟时间低于 0.95 的整个进程按预定规则拒收并保留。采用现有测试栈布局，ASLR 开启；本轮没有受控栈偏移扫描，以下范围描述该构建的跨轮/跨进程变化。

| Operation | I 三轮倍率范围 | III 三轮倍率范围 | V 三轮倍率范围 |
| --- | ---: | ---: | ---: |
| GluingCodomain1x | 4.1486–4.1644× | 5.1757–5.2005× | 4.7326–4.8280× |
| GluingEval2x | 4.4127–4.4162× | 5.6633–5.6720× | 5.2517–5.2930× |
| GluingEvalSpecial2x | 4.5607–4.5766× | 5.7149–5.7233× | 5.1325–5.1889× |
| GenericCodomain8Torsion | 3.6288–3.6481× | 4.7684–4.7877× | 3.9401–3.9713× |
| ThetaPrecomp | 3.6524–3.6673× | 4.9443–4.9589× | 4.0910–4.1073× |
| ThetaDBL2x | 4.6972–4.7095× | 5.8911–5.9383× | 5.0709–5.0861× |
| GenericEval2x | 4.7279–4.7619× | 5.8486–5.8573× | 4.4681–4.4846× |
| GenericEval4x | 4.9690–4.9940× | 6.2721–6.3034× | 4.9005–4.9088× |
| GenericEval8x | 5.0807–5.1006× | 6.3830–6.3912× | 4.9974–5.0572× |
| SplittingIsogeny | 3.4081–3.4173× | 4.2920–4.3067× | 4.1391–4.1545× |

**ChangeOfBasis 与等八点布局附加数据。** ChangeOfBasis 从已准备的四阶点及二阶倍点开始，到全部十六个 N 元素输出。两侧都包含 BatchInv₈ 和四个乘逆元操作；初始倍点在计时外，向量入口内部转换、打包及批量求逆在计时内。这里 BatchInv₈=21M+I，I 是一次 Fp2 求逆；对应成本为 76M+BatchInv₈ 与 9M₈+M₄+BatchInv₈。

| 等级 | ChangeOfBasis ASM ticks | AVX ticks | ASM/AVX | 三轮倍率范围 | 四次 Eval2x / 两次 Eval4x | 四次 Eval2x / 一次 Eval8x |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| I | 84,153.38 | 73,625.00 | 1.1430× | 1.1415–1.1430× | 1.0504× | 1.0716× |
| III | 261,081.38 | 228,076.00 | 1.1447× | 1.1445–1.1449× | 1.0789× | 1.0868× |
| V | 506,428.38 | 451,919.75 | 1.1206× | 1.1203–1.1212× | 1.0938× | 1.1193× |

Eval2x/4x/8x 附加比较直接成对计时八个相同输出，使用真实链状态的正常 Hadamard 帧。逐 fixture、逐进程、射影缩放输入、no_h 和 dispatcher 的全部结果保存在原始汇总中。

本轮通过 15/15 HD CTest 和 17/17 Python 检查。180 个正式进程均完成每次启动的独立标量 oracle、向量范围与输出检查；Splitting 检查十个拆分矩阵类及射影缩放输入，ChangeOfBasis 检查全部矩阵元素与重复通道。三个原始 campaign 逐条复算与保存汇总一致；当前编译输入、源码副本、生成边界、链接库及二进制的最终 SHA-256 核对通过。

完整数据见 [本轮报告](performance-data/2026-10-14-table4/README.md)、[未舍入 Table 4 与附加结果](performance-data/2026-10-14-table4/table4.json)、[全部 fixture 汇总](performance-data/2026-10-14-table4/summary.json)、[预定采样配置](performance-data/2026-10-14-table4/plan.json)、[源码与二进制结束核对](performance-data/2026-10-14-table4/end-audit.json) 和 [文档验证](performance-data/2026-10-14-table4/document-validation.json)。旧 HD 表格保留各自历史日期与边界；本轮 Table 4 采用本节完整拆分的数据。

## 2026-10-13 实际调用点：三实例 xDBLMUL 与六实例 xMUL，包含求逆

从已迁移至 `src/*/avx512/` 的当前源码重新构建，三个等级各新捕获三个真实 KeyGen/Encrypt/Decrypt 输入。计时从原始射影点及标量开始，到全部有效原生 RADIX-64 输出写回结束。比较单位为百万 TSC ticks；时间减少为 `1 - split / wide`，使用全部矩阵样本的中位数比值。

三实例 xDBLMUL 的 wide 为一调用 `(4×2×1×1)`、一个空闲实例；split 为一调用 `(2×4×1×1)` 加一调用 `(1×4×2×1)`。split 的 P+Q 构造、四点共享批量求逆与归一化、表示转换、打包、重编码、循环和输出均计入；wide 的曲线常量准备、表示转换、打包、内部 P+Q 构造、重编码、循环和输出均计入。两侧共同的仿射曲线系数在调用点已就绪。捕获输入中 P、Q 已仿射，实际批量求逆处理 P+Q、P-Q 两个非单位分母，保留生产代码跳过单位分母的行为。

| 等级 | 调用点 | 标量位长 | 四路 / M ticks | 2+1 / M ticks | 四路 / 2+1 | 耗时减少 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| I | keygen3 | 299 | 1.563814 | 1.139962 | 1.3718× | 27.10% |
| I | decrypt3 | 42 | 0.226974 | 0.216904 | 1.0464× | 4.44% |
| III | keygen3 | 448 | 4.494070 | 3.301934 | 1.3610× | 26.53% |
| III | decrypt3 | 63 | 0.648774 | 0.646874 | 1.0029× | 0.29% |
| V | keygen3 | 598 | 11.155280 | 8.577208 | 1.3006× | 23.11% |
| V | decrypt3 | 84 | 1.594442 | 1.568108 | 1.0168× | 1.65% |

Decrypt Level III 接近持平：64 个偏移的 split/wide 中位数比值范围为 0.9861–1.0121，排序随偏移变化。不能用一个统一的百分比描述 KeyGen 和 Decrypt：两者实际位长分别为 299/448/598 和 42/63/84。

六实例 xMUL 的 wide 为八路调用、两个空闲实例；split 为四路加两路。使用原样捕获的六个点、q 与 inverse 标量，保持三个 E0/q、三个 E1/inverse 的真实任务和原位长。两侧都计入输入转换、打包、循环和六个原生输出写回，split 额外计入 `fp2_inv(E1.C)`、乘 E1.A 和仿射系数转换。

| 等级 | 位长 | 八路 / M ticks | 4+2 含求逆 / M ticks | 八路 / 4+2 | 耗时减少 |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 126 | 0.775846 | 0.682936 | 1.1360× | 11.98% |
| III | 189 | 2.327728 | 2.055838 | 1.1323× | 11.68% |
| V | 256 | 5.931496 | 5.236058 | 1.1328× | 11.72% |

这是各自调用点的实测耗时减少。论文中 Table 6 的 20.0%/19.4%/15.7% 来自单标量乘内核表的组合，不能直接当作包含曲线求逆的调用点结果；三实例双标量乘段落中的 20.0%/21.6%/16.4% 也不能作为这两个真实调用点统一的实测结果。

环境为 AMD Ryzen 7 9700X、Clang 21.1.8、Release -O3、CMake 原 ISA 选项、关闭自动向量化。固定 CPU 7、powersave governor、boost 关闭；全部频率设置保存在 frequency.json。三轮 × 64 个栈偏移（0..4032，步长 64）× 三个夹具；每格八对预热、31 对 AB/BA，每等级每调用点 17,856 对。保留全部原始样本和偏移范围，未删去慢样本。CPU 7 正式矩阵中的调度拒收尝试单独保留；此前 CPU 6 争用和迁移前未完成的矩阵分别归档。

六项曲线/协议输入 CTest、九次实际协议往返、调用点标量 oracle、双标量乘射影缩放和小标量检查均通过；报告检查了全部矩阵和源码/二进制哈希，297 个实际编译输入结束时与工作区一致。原始日志中 stderr 的固定 checksum 标记有时插入 stdout 行中，报告只移除该已知标记再解析，原始日志保留，逐对完整性检查通过。

完整数据见 [本轮报告](performance-data/2026-10-13-ec-callsite-inversion-final/README.md)、[结果与偏移范围](performance-data/2026-10-13-ec-callsite-inversion-final/summary.json) 和 [最终哈希核对](performance-data/2026-10-13-ec-callsite-inversion-final/end-audit.json)。

## 2026-10-11 单测复用协议 ASM 库：最新短测

按最终选择保留三种构建家族和原 ISA 选项，两边关闭自动向量化；通过 `POKE_BENCH_ASM_BUILD_DIR` 导入同次 matched-ASM 库。未采用全局标量 no-AVX 或拆分函数方案。生产实现、位长和调用顺序与本轮开始一致；Level V 的过期八路测试断言已修正。本轮未写入论文；结束核对发现论文两处并行变化，记录于本轮归档。

本轮重新编译、验证并计时；完整协议/profile 三轮，每轮 I/III/V 为 100/50/30 次、8 次预热。完整协议取中位数，profile 取均值。真实输入双标量单测使用三轮八个固定栈偏移、每格 30 次，以均值与 profile 对照。原曲线单测也重新测量，其 prepared 展开、固定 128/192/256 bit 与输入生成保留。详见 [本轮验证和来源](performance-data/2026-10-11-shared-asm-short/README.md)、[协议/profile 逐轮结果](performance-data/2026-10-11-shared-asm-short/results.md) 和 [双标量全部新结果](performance-data/2026-10-11-shared-asm-short/double-scalar.md)。

| 等级 | KeyGen ASM/Vector | Encrypt ASM/Vector | Decrypt ASM/Vector | 同输入真实双标量入口 | Encrypt 双标量 profile | 倍率差 |
|---|---:|---:|---:|---:|---:|---:|
| I | 2.602× | 2.897× | 2.654× | 4.795× | 4.833× | -0.80% |
| III | 3.055× | 3.693× | 2.926× | 6.408× | 6.429× | -0.32% |
| V | 2.813× | 3.520× | 2.805× | 5.251× | 5.264× | -0.25% |

本轮三个等级均为 Encrypt 的完整协议加速比最高。 共库解决了原单测/协议 ASM 对象来源不一致的问题；当前同输入真实入口和 profile 的剩余差距见上表。两端相同位长；profile 不包含调用点外归一化和表示转换。ASM 内部 P+Q 仍计入分项，Vector 外部 P+Q 位于 Other。统计口径对齐不会令不同输入、代码位置和边界的倍率精确相等。

最新 matched 协议及三等级 profile 已更新到下文。其他有限域、HD、(2,2) 链及此前曲线矩阵仍为各自历史构建，尚未按新共库选项重测；不要与本轮数据混作同一基线。

此前审计记录：[当时 benchmark 构建、输入、计时与统计约定审计](performance-data/2026-10-11-benchmark-contract-audit/README.md)。已在三等级配置确认 opt 内标量 C 代码与独立 ASM GF 的编译目标不同；统一“ASM”标签不足以证明相同基线。审计还记录固定种子的实际 RNG 后端、prepared/full 边界、有效输出、生产位长补零及统计量差异，并给出复用协议标量库的测试方案。本次为审计，未重测或替换历史数值。

## 2026-10-11 此前生产实现 profile 审计与短测

已确认 profile 直接插桩当前生产源码：九份生产翻译单元在只移除计时宏展开后，与普通构建逐 token 相同；21 个包装器原样传参并各调用一次原函数。旧参考 profiler 未参与构建，ASM 偶数阶基的旧位长覆盖已不存在。唯一源码修正为 Vector Encrypt 的过期 profile 断言：由一次改为五个计时区间（三次两路、一次单路打包、一次单路计算），对应七个双标量结果。

当前 Encrypt 两端均执行两个长实例、五个短实例，I/III/V 的位长分别为 126/42、190/63、254/84。KeyGen 当前四路 q/inverse 和最后八路 xMUL 仍有短标量补零到同批最长位长的生产开销；profile 如实记录。两端各自的调用顺序保留，Vector 的批处理顺序与 ASM 不同。详见 [本次源码审计和测量记录](performance-data/2026-10-11-profile-current-short/README.md)。

此前该轮刷新过 matched 完整协议和 profile；对应下文现已由顶部的新短测替换，以下旧数值只保留作历史记录。三轮，每轮 I/III/V 各 100/50/30 次、8 次预热，CPU 6，Clang 21.1.8，SMT/boost 关闭。完整协议取全部单调用中位数，profile 取均值，保留正常系统 RNG。短测用于确认当前趋势；[未舍入汇总与逐轮范围](performance-data/2026-10-11-profile-current-short/results.md) 可追溯。

| 等级 | KeyGen ASM/Vector | Encrypt ASM/Vector | Decrypt ASM/Vector | Encrypt 双标量 ASM/Vector |
|---|---:|---:|---:|---:|
| I | 2.549× | 2.901× | 2.659× | 4.758× |
| III | 2.837× | 3.756× | 2.977× | 6.417× |
| V | 2.901× | 3.491× | 2.774× | 5.203× |

三个等级的 Encrypt 在本次无插桩完整协议比较中均为加速比最高。Encrypt 双标量分项的低加速比已改善；原八路统一按长位长执行短实例的成本，在当前 2+2+2+1 调度中消除。按实际标量长度分组的收益由下节完整调用点对照支持。ASM 内部构造 P+Q 而 Vector 在调用点预制，该成本分别记入双标量和 Other；含 Other 的汇总也保存在本次结果中。另经下述核对，曲线单测的标量库与独立 ASM profile 的标量库不同，因此 6.417× 不能直接作为与 Table 单测相同基线的内核提升。完整 Encrypt 倍率还包含两条 3-isogeny、xMUL 和准备成本。该短测不用于判定所有可能拆分的全局最优性。

### 此前 6.417× 与 Table 6 的基线诊断

论文 Table 6 是 Level I，双标量两路为 4.91×，当前同等级 profile 为 4.758×；6.417× 属于 Level III。对齐等级后仍存在实质差异：曲线单测标量入口链接 Vector 构建中的标量库，profile ASM 列链接独立 matched-ASM 库。两者手写 Fp/Fp2 汇编对象相同，但 GF C 辅助代码的编译目标不同，`fp.c` 的复制、清零等生成不同指令。

新增同输入短测固定相同 `bench.o`，替换链接库；Level III、三个真实 Encrypt 输入、190/63 bit、每格 8 次预热和 30 次计时，三轮八个固定栈偏移。下面是四组各自中位数相加的七结果合计，单位 M TSC ticks。该诊断只覆盖局部入口，完整准备成本见下一节。

| 标量链接配置 | Table 标量展开 | 真实标量入口 | 向量 | Table 展开/向量 | 真实入口/向量 |
|---|---:|---:|---:|---:|---:|
| Vector 构建的标量库 | 9.433956 | 9.506669 | 1.591212 | 5.9288× | 5.9745× |
| 只换独立 ASM GF 库 | 10.154873 | 10.283256 | 1.600560 | 6.3446× | 6.4248× |
| 换独立 ASM 标量库 | 10.093503 | 10.231481 | 1.576753 | 6.4014× | 6.4890× |

只换 GF 库，标量展开耗时增加 7.642%，向量耗时增加 0.587%，复现主要差距。原 Vector 库下，将全部实例填充为 192 bit 后仍为 5.9311×；真实入口/P+Q 边界差约 0.77%。因此位长与 P+Q 边界不足以单独解释 6.417×。额外逐调用 profile 确认 ASM 七次、Vector 五个计时区间的合计逐样本准确，无重复或漏计。构建替换也改变代码位置，不将差距全归因于某一条指令。

此前 `2.76→6.417` 表示对应归档下生产分项倍率的变化；不能将其解释为与 Table 单测共用标量基线的纯 SIMD 增益。完整协议的实测排序仍成立。原始记录、全部四种链接配置、输出检查和源码/二进制结束审计见 [本次基线诊断](performance-data/2026-10-11-profile-table6-audit/README.md)。

统计规则复核：原 Level III profile 的 150 个样本从均值改按中位数比较，6.417× 变为 6.365×；同输入 Table 展开从中位数改用均值，5.929× 变为 5.934×。统计量差异只能解释部分变化。两路单测和 profile 向量入口均接收归一化输入，计时覆盖完整入口内部工作；profile 调用前归一化及调用后表示转换归入 Other。三个两路调用各自以含 `lfence` 的时钟读数计时，不能用三个完整循环跨计时段并发来解释倍率。详见归档的统计规则核对及 `statistics-audit.json`。

## 2026-10-11 Encrypt 七个双标量乘改用 2+2+2+1

三个RADIX-51生产后端（r51p431/r51p648/r51p863）的Encrypt现按两个长实例＋五个短实例调度：长2，短2+2+1。四套基点和两条曲线共18个分母，只做一次输入批量求逆；保留原四路xMUL和末尾两个哈希输入的独立归一化。

下面是本调用点的新实测：从射影输入、标量、A24已就绪，到七个原生RADIX-64输出写回。新方案的全部批量求逆乘法、基点/曲线归一化、P+Q构造、表示转换、重编码、打包及循环均在计时内；比较的是原八路和生产2+2+2+1。单位为百万TSC ticks。

| 等级 | 原八路 / M ticks | 生产 2+2+2+1 / M ticks | 加速比 | 时间减少 |
|---|---:|---:|---:|---:|
| 1 | 1.2436 | 0.6436 | 1.932× | 48.25% |
| 3 | 3.6919 | 1.8949 | 1.948× | 48.67% |
| 5 | 8.9587 | 4.6910 | 1.910× | 47.64% |

平台为原生Linux、Ryzen7 9700X、Clang21.1.8、opt Release -O3、CPU7。三份真实输入×32固定栈偏移×三轮，每单元一次预热、三次计时。单元中位数→每轮完整布局/输入均值→三轮均值的中位数。5184个原始计时样本，含预热6912次区段调用。七个输出与原八路/标量oracle一致，射影缩放及加p表示校验通过，结束源码/二进制审计通过。

benchmark源码、复现步骤和新结果见[生产调用点归档](performance-data/2026-10-11-encrypt-biscalar-production/README.md)；原有各拆分方案的结果及benchmark保存在[原拆分比较](performance-data/2026-10-11-encrypt-biscalar-split/README.md)，本次也备份了其summary与报告。本节记录七个 xDBLMUL 区段；当前完整协议和 profile 已按顶部说明刷新。

## 2026-10-11 此前完整矩阵重测

本轮仅刷新 performance 和测试记录，论文文件暂不修改。随后完成 P+Q 移出计时后的 xDBLMUL 局部重测，最新两路/八路数字见 [准备后入口记录](performance-data/2026-10-11-xdbmul8-prepared/README.md)，其余完整重测数字保留原归档的来源。该轮数据覆盖三等级 Public、Modified C、ASM、Vector、独立组件 profile、有限域、全部曲线布局、完整 (2,2) 链、新 HD 公平比较和外部基线。其中 matched 协议和 profile 已被本页顶部当前短测更新，其余表格保持该轮来源。该轮全部表格重新构建和测量，原始记录见 [本轮归档](performance-data/2026-10-11-paper-refresh/README.md)。

平台：原生 Linux，AMD Ryzen 7 9700X，CPU 6，SMT/boost 关闭，performance governor。POKÉ 使用 Clang 21.1.8，Release、-O3、native、禁用自动向量化，保留项目 ISA/unroll 设置；完整配置及编译命令保存在 build-evidence。外部 KEM 使用同一 GCC 驱动，字段比较分别记录 Clang/GCC。原始单位为 TSC ticks，百万计数为 ticks/10⁶。

全部协议和除 xMUL 外的曲线每入口十轮、每轮八次预热后 101 个单调用样本，保留全部 1,010 个样本并取中位数。协议保留正常系统 RNG 和随机重试。profile 为十轮独立插桩执行的算术均值。R51 字段保留三轮×64 个固定栈偏移，每入口预热 1,000 次并连续测量 2,000,000 次，取完整 192 个每调用均值的中位数。RADIX-51 xMUL 全部布局及 gluing 栈使用三轮×64 偏移，每偏移 31 个样本/AB-BA 对，全部保留。

新 HD 公平比较每等级每套十个进程，八轮预热、101 对 AB/BA、每区间 16 次相同工作量。计时边界、有效输出数、域/布局、准备状态和真实夹具标识分别记录；真实输出验证、原始范围、oracle、完整派发和等八输出比较均在采集器中检查。固定 N 的 gluing codomain 计时到原生 L，含批量求逆的完整记录不混入该行。具体边界见 [FAIR-BENCHMARK.md](src/hd/avx512/test/FAIR-BENCHMARK.md)。

本轮 Decrypt 采用一次 xMUL_4x2x1x1w 和后续两次两路；profile 断言已由旧四次修正为三次。Gluing 生产路径采用 DBLW，比较路径的新四路 ladder 保留全部相邻点并完成 recovery、转换及所有 Jacobian X/Y/Z 写回。旧四路路径仍保留在完整栈对比中。

Modified C 未开启 POKE_GF_EXP_CHAIN；matched ASM 和 Vector 均开启 POKE_GF_ASM 与 POKE_GF_EXP_CHAIN。C/ASM 的比值包含汇编字段和固定指数链两个变化，ASM/Vector 共享这两个构建定义。标量数学调度和宽核的位长、输入准备状态及有效输出数按实际入口记录。

历史文档完整保存在 [刷新前记录](performance-data/2026-10-11-paper-refresh/performance-before.md)；当中的日期、实验候选和旧快照数值用于追溯。当前源码及未提交/未跟踪修改、二进制、计时命令和末次审计均保存在本轮目录。

## 完整协议

以下 Modified C、matched ASM、Vector 为当前实现的短测：三轮，每轮 I/III/V 各 100/50/30 次、8 次预热，全部单调用取中位数。单位为百万 TSC ticks。C/ASM 包含标量汇编与固定指数链两个变化；ASM/Vector 共享这两个构建定义。原始 C/ASM 表保留上一轮完整测量，来源不变。

| 等级 | 操作 | Modified C | ASM | C/ASM | Vector | ASM/Vector |
|---|---|---:|---:|---:|---:|---:|
| I | keygen | 161.313 | 78.337 | 2.06× | 30.103 | 2.60× |
| I | encrypt | 36.563 | 16.398 | 2.23× | 5.660 | 2.90× |
| I | decrypt | 54.632 | 24.147 | 2.26× | 9.098 | 2.65× |
| I | K+E+D | 252.508 | 118.883 | 2.12× | 44.861 | 2.65× |
| III | keygen | 574.861 | 296.416 | 1.94× | 97.017 | 3.06× |
| III | encrypt | 132.101 | 64.879 | 2.04× | 17.570 | 3.69× |
| III | decrypt | 196.694 | 91.787 | 2.14× | 31.365 | 2.93× |
| III | K+E+D | 903.656 | 453.082 | 1.99× | 145.951 | 3.10× |
| V | keygen | 1322.878 | 671.275 | 1.97× | 238.656 | 2.81× |
| V | encrypt | 299.289 | 142.147 | 2.11× | 40.387 | 3.52× |
| V | decrypt | 475.474 | 197.080 | 2.41× | 70.252 | 2.81× |
| V | K+E+D | 2097.641 | 1010.502 | 2.08× | 349.295 | 2.89× |

### 原始 C / 原始 ASM

| 等级 | 操作 | 原始 C / M ticks | 原始 ASM / M ticks | 比值 |
| --- | --- | --- | --- | --- |
| I | keygen | 220.24 | 103.96 | 2.12× |
| I | encrypt | 53.40 | 24.25 | 2.20× |
| I | decrypt | 76.27 | 34.08 | 2.24× |
| I | K+E+D | 349.92 | 162.28 | 2.16× |
| III | keygen | 782.90 | 390.09 | 2.01× |
| III | encrypt | 190.09 | 93.48 | 2.03× |
| III | decrypt | 273.02 | 127.76 | 2.14× |
| III | K+E+D | 1,246.01 | 611.32 | 2.04× |
| V | keygen | 1,733.62 | 874.00 | 1.98× |
| V | encrypt | 405.80 | 204.23 | 1.99× |
| V | decrypt | 625.83 | 279.75 | 2.24× |
| V | K+E+D | 2,765.25 | 1,357.99 | 2.04× |

## 组件 profile

以下各列均为本次短测；每个样本完整执行当前 keygen/encrypt/decrypt，九个分项以不重叠计时记录，取全部样本算术均值。Full 含插桩开销；完整协议性能使用上节无插桩结果。外层批量求逆、基点/曲线归一化、P+Q 构造和表示转换落在 Other；双标量入口内部的重编码、打包和循环计入 double_scalar_multiplication。ASM 入口内部的 P+Q 构造仍计入双标量，Vector 调用点的 P+Q 构造计入 Other，故这一列是当前接口归属统计；含准备的宽边界汇总见本次 results.md。原始整数样本逐项验证 `covered_subtotal + other_uninstrumented = full`。单位为百万 TSC ticks。

### Level I

| 操作 | 类别 | C | ASM | Vector | ASM/Vector |
|---|---|---:|---:|---:|---:|
| keygen | integer_representation | 12.31 | 12.13 | 13.17 | 0.92× |
| keygen | three_isogeny_chain | 9.30 | 4.18 | 1.88 | 2.23× |
| keygen | two_two_isogeny_chain | 25.47 | 11.62 | 2.98 | 3.90× |
| keygen | torsion_basis_generation | 9.92 | 3.97 | 4.18 | 0.95× |
| keygen | weil_pairing_discrete_logarithms | 53.16 | 23.55 | 5.52 | 4.27× |
| keygen | double_scalar_multiplication | 25.38 | 11.75 | 2.81 | 4.19× |
| keygen | scalar_multiplication | 25.91 | 11.68 | 2.99 | 3.91× |
| keygen | integer_modular_inversion | 0.01 | 0.01 | 0.01 | 1.17× |
| keygen | hash_xof | 0.00 | 0.00 | 0.00 | — |
| keygen | other_uninstrumented | 2.35 | 0.86 | 0.98 | 0.88× |
| keygen | full | 163.81 | 79.73 | 34.50 | 2.31× |
| encrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| encrypt | three_isogeny_chain | 22.45 | 10.09 | 4.07 | 2.48× |
| encrypt | two_two_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| encrypt | torsion_basis_generation | 0.00 | 0.00 | 0.00 | — |
| encrypt | weil_pairing_discrete_logarithms | 0.00 | 0.00 | 0.00 | — |
| encrypt | double_scalar_multiplication | 5.73 | 2.65 | 0.55 | 4.83× |
| encrypt | scalar_multiplication | 7.66 | 3.45 | 0.88 | 3.92× |
| encrypt | integer_modular_inversion | 0.00 | 0.00 | 0.00 | 1.02× |
| encrypt | hash_xof | 0.00 | 0.00 | 0.00 | 1.20× |
| encrypt | other_uninstrumented | 0.99 | 0.30 | 0.25 | 1.21× |
| encrypt | full | 36.84 | 16.50 | 5.75 | 2.87× |
| decrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| decrypt | three_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| decrypt | two_two_isogeny_chain | 25.47 | 11.59 | 3.03 | 3.83× |
| decrypt | torsion_basis_generation | 8.85 | 3.80 | 4.03 | 0.94× |
| decrypt | weil_pairing_discrete_logarithms | 11.42 | 4.75 | 1.30 | 3.66× |
| decrypt | double_scalar_multiplication | 3.16 | 1.45 | 0.34 | 4.22× |
| decrypt | scalar_multiplication | 5.59 | 2.51 | 0.71 | 3.53× |
| decrypt | integer_modular_inversion | 0.01 | 0.01 | 0.01 | 1.01× |
| decrypt | hash_xof | 0.00 | 0.00 | 0.00 | 1.15× |
| decrypt | other_uninstrumented | 0.83 | 0.33 | 0.30 | 1.10× |
| decrypt | full | 55.33 | 24.44 | 9.72 | 2.51× |

### Level III

| 操作 | 类别 | C | ASM | Vector | ASM/Vector |
|---|---|---:|---:|---:|---:|
| keygen | integer_representation | 41.67 | 42.85 | 41.93 | 1.02× |
| keygen | three_isogeny_chain | 34.28 | 16.88 | 5.46 | 3.09× |
| keygen | two_two_isogeny_chain | 94.22 | 43.82 | 9.47 | 4.63× |
| keygen | torsion_basis_generation | 35.41 | 15.18 | 15.26 | 0.99× |
| keygen | weil_pairing_discrete_logarithms | 196.00 | 91.48 | 16.94 | 5.40× |
| keygen | double_scalar_multiplication | 88.26 | 46.60 | 7.67 | 6.08× |
| keygen | scalar_multiplication | 91.68 | 44.42 | 8.89 | 5.00× |
| keygen | integer_modular_inversion | 0.02 | 0.02 | 0.01 | 1.50× |
| keygen | hash_xof | 0.00 | 0.00 | 0.00 | — |
| keygen | other_uninstrumented | 10.06 | 2.82 | 2.95 | 0.96× |
| keygen | full | 591.61 | 304.06 | 108.57 | 2.80× |
| encrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| encrypt | three_isogeny_chain | 82.31 | 40.45 | 12.20 | 3.32× |
| encrypt | two_two_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| encrypt | torsion_basis_generation | 0.00 | 0.00 | 0.00 | — |
| encrypt | weil_pairing_discrete_logarithms | 0.00 | 0.00 | 0.00 | — |
| encrypt | double_scalar_multiplication | 20.03 | 10.51 | 1.64 | 6.43× |
| encrypt | scalar_multiplication | 27.04 | 13.36 | 2.64 | 5.06× |
| encrypt | integer_modular_inversion | 0.01 | 0.00 | 0.00 | 1.04× |
| encrypt | hash_xof | 0.01 | 0.00 | 0.00 | 1.28× |
| encrypt | other_uninstrumented | 4.31 | 0.98 | 0.74 | 1.32× |
| encrypt | full | 133.70 | 65.31 | 17.22 | 3.79× |
| decrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| decrypt | three_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| decrypt | two_two_isogeny_chain | 94.09 | 43.73 | 9.50 | 4.60× |
| decrypt | torsion_basis_generation | 32.59 | 14.65 | 15.05 | 0.97× |
| decrypt | weil_pairing_discrete_logarithms | 45.61 | 17.62 | 4.05 | 4.36× |
| decrypt | double_scalar_multiplication | 10.99 | 5.79 | 0.91 | 6.36× |
| decrypt | scalar_multiplication | 19.86 | 9.64 | 2.18 | 4.43× |
| decrypt | integer_modular_inversion | 0.01 | 0.01 | 0.01 | 1.09× |
| decrypt | hash_xof | 0.01 | 0.00 | 0.00 | 1.25× |
| decrypt | other_uninstrumented | 3.67 | 1.14 | 1.01 | 1.13× |
| decrypt | full | 206.82 | 92.58 | 32.71 | 2.83× |

### Level V

| 操作 | 类别 | C | ASM | Vector | ASM/Vector |
|---|---|---:|---:|---:|---:|
| keygen | integer_representation | 109.36 | 119.66 | 120.68 | 0.99× |
| keygen | three_isogeny_chain | 76.23 | 37.83 | 13.29 | 2.85× |
| keygen | two_two_isogeny_chain | 209.52 | 96.89 | 22.84 | 4.24× |
| keygen | torsion_basis_generation | 71.37 | 36.10 | 33.22 | 1.09× |
| keygen | weil_pairing_discrete_logarithms | 434.56 | 196.76 | 41.63 | 4.73× |
| keygen | double_scalar_multiplication | 190.13 | 95.53 | 20.34 | 4.70× |
| keygen | scalar_multiplication | 194.81 | 98.68 | 21.54 | 4.58× |
| keygen | integer_modular_inversion | 0.03 | 0.03 | 0.02 | 1.48× |
| keygen | hash_xof | 0.00 | 0.00 | 0.00 | — |
| keygen | other_uninstrumented | 26.74 | 5.63 | 5.93 | 0.95× |
| keygen | full | 1,312.75 | 687.11 | 279.48 | 2.46× |
| encrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| encrypt | three_isogeny_chain | 181.58 | 91.10 | 28.41 | 3.21× |
| encrypt | two_two_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| encrypt | torsion_basis_generation | 0.00 | 0.00 | 0.00 | — |
| encrypt | weil_pairing_discrete_logarithms | 0.00 | 0.00 | 0.00 | — |
| encrypt | double_scalar_multiplication | 43.42 | 21.57 | 4.10 | 5.26× |
| encrypt | scalar_multiplication | 57.40 | 29.35 | 6.57 | 4.47× |
| encrypt | integer_modular_inversion | 0.01 | 0.01 | 0.01 | 1.03× |
| encrypt | hash_xof | 0.01 | 0.01 | 0.01 | 1.33× |
| encrypt | other_uninstrumented | 11.57 | 1.97 | 1.46 | 1.34× |
| encrypt | full | 293.98 | 143.99 | 40.55 | 3.55× |
| decrypt | integer_representation | 0.00 | 0.00 | 0.00 | — |
| decrypt | three_isogeny_chain | 0.00 | 0.00 | 0.00 | — |
| decrypt | two_two_isogeny_chain | 209.66 | 96.85 | 22.76 | 4.26× |
| decrypt | torsion_basis_generation | 76.37 | 32.69 | 31.65 | 1.03× |
| decrypt | weil_pairing_discrete_logarithms | 112.15 | 36.83 | 8.99 | 4.10× |
| decrypt | double_scalar_multiplication | 23.70 | 11.87 | 2.51 | 4.73× |
| decrypt | scalar_multiplication | 42.00 | 21.38 | 5.34 | 4.00× |
| decrypt | integer_modular_inversion | 0.02 | 0.01 | 0.01 | 1.02× |
| decrypt | hash_xof | 0.01 | 0.01 | 0.00 | 1.37× |
| decrypt | other_uninstrumented | 9.81 | 2.31 | 2.05 | 1.13× |
| decrypt | full | 473.70 | 201.95 | 73.32 | 2.75× |

### 协议内向量化区域与非向量化占比

五类区域为 3-isogeny、(2,2)-isogeny、pairing/DLOG、双标量乘和单标量乘的 profile 分项之和。区域外保留整数表示、基生成和 Other；Other 包括 integer_modular_inversion、hash_xof、other_uninstrumented。

| 等级 | 操作 | C / M ticks | ASM / M ticks | Vector / M ticks | C/ASM | ASM/Vector |
|---|---|---:|---:|---:|---:|---:|
| I | keygen | 139.21 | 62.78 | 16.17 | 2.22× | 3.88× |
| I | encrypt | 35.84 | 16.20 | 5.50 | 2.21× | 2.95× |
| I | decrypt | 45.64 | 20.30 | 5.38 | 2.25× | 3.77× |
| I | K+E+D | 220.70 | 99.28 | 27.05 | 2.22× | 3.67× |
| III | keygen | 504.44 | 243.20 | 48.42 | 2.07× | 5.02× |
| III | encrypt | 129.38 | 64.33 | 16.47 | 2.01× | 3.90× |
| III | decrypt | 170.55 | 76.78 | 16.63 | 2.22× | 4.62× |
| III | K+E+D | 804.36 | 384.30 | 81.53 | 2.09× | 4.71× |
| V | keygen | 1,105.25 | 525.69 | 119.63 | 2.10× | 4.39× |
| V | encrypt | 282.39 | 142.01 | 39.08 | 1.99× | 3.63× |
| V | decrypt | 387.49 | 166.92 | 39.60 | 2.32× | 4.22× |
| V | K+E+D | 1,775.13 | 834.63 | 198.30 | 2.13× | 4.21× |

| 等级 | 实现 | profile Full / M ticks | 五类区域 / M ticks | 非向量化占比 |
|---|---|---:|---:|---:|
| I | ASM | 120.68 | 99.28 | 17.73% |
| I | Vector | 49.97 | 27.05 | 45.87% |
| III | ASM | 461.95 | 384.30 | 16.81% |
| III | Vector | 158.51 | 81.53 | 48.57% |
| V | ASM | 1,033.05 | 834.63 | 19.21% |
| V | Vector | 393.35 | 198.30 | 49.59% |

## 有限域全布局

| 等级 | 入口 | 有效元素 | ticks/call | ticks/元素 | ASM/Vector |
| --- | --- | --- | --- | --- | --- |
| I | fp_mul | 1 | 97.86 | 97.86 | 1.00× |
| I | fpmul_mont_8x1w | 8 | 187.87 | 23.48 | 4.17× |
| I | fp4_mont_mul | 4 | 192.61 | 48.15 | 2.03× |
| I | fp2_mul | 1 | 304.57 | 304.57 | 1.00× |
| I | fp2_mul_8x1x1w | 8 | 521.95 | 65.24 | 4.67× |
| I | fp2_mul_4x2x1w | 4 | 353.99 | 88.50 | 3.44× |
| I | fp2_mul_2x2x2w | 2 | 346.32 | 173.16 | 1.76× |
| I | fp2_sqr | 1 | 217.61 | 217.61 | 1.00× |
| I | fp2_sqr_8x1x1w | 8 | 403.42 | 50.43 | 4.32× |
| I | fp2_sqr_4x2x1w | 4 | 244.17 | 61.04 | 3.56× |
| I | fp2_sqr_2x2x2w | 2 | 252.54 | 126.27 | 1.72× |
| III | fp_mul | 1 | 251.20 | 251.20 | 1.00× |
| III | fpmul_mont_8x1w | 8 | 316.22 | 39.53 | 6.36× |
| III | fp4_mont_mul | 4 | 366.35 | 91.59 | 2.74× |
| III | fp2_mul | 1 | 768.63 | 768.63 | 1.00× |
| III | fp2_mul_8x1x1w | 8 | 1,102.77 | 137.85 | 5.58× |
| III | fp2_mul_4x2x1w | 4 | 627.39 | 156.85 | 4.90× |
| III | fp2_mul_2x2x2w | 2 | 629.07 | 314.53 | 2.44× |
| III | fp2_sqr | 1 | 535.83 | 535.83 | 1.00× |
| III | fp2_sqr_8x1x1w | 8 | 696.54 | 87.07 | 6.15× |
| III | fp2_sqr_4x2x1w | 4 | 390.75 | 97.69 | 5.49× |
| III | fp2_sqr_2x2x2w | 2 | 438.47 | 219.23 | 2.44× |
| V | fp_mul | 1 | 416.76 | 416.76 | 1.00× |
| V | fpmul_mont_8x1w | 8 | 558.23 | 69.78 | 5.97× |
| V | fp4_mont_mul | 4 | 529.71 | 132.43 | 3.15× |
| V | fp2_mul | 1 | 1,316.62 | 1,316.62 | 1.00× |
| V | fp2_mul_8x1x1w | 8 | 1,874.09 | 234.26 | 5.62× |
| V | fp2_mul_4x2x1w | 4 | 1,063.43 | 265.86 | 4.95× |
| V | fp2_mul_2x2x2w | 2 | 953.53 | 476.77 | 2.76× |
| V | fp2_sqr | 1 | 879.08 | 879.08 | 1.00× |
| V | fp2_sqr_8x1x1w | 8 | 1,201.75 | 150.22 | 5.85× |
| V | fp2_sqr_4x2x1w | 4 | 701.30 | 175.32 | 5.01× |
| V | fp2_sqr_2x2x2w | 2 | 609.70 | 304.85 | 2.88× |

### 字段附加入口与范围变体

| 等级 | 入口 | 完整矩阵中位数 | 三轮中位数极差 | 全部偏移范围 |
| --- | --- | --- | --- | --- |
| I | fpmul_mont_8x1w | 187.87 | 0.414% | 185.65–245.40 |
| I | fp8_rdc | 93.39 | 0.544% | 92.47–97.99 |
| I | fpmul_mont_8x1w(a,a) | 201.92 | 0.469% | 200.18–260.88 |
| I | fp4_mont_mul | 192.61 | 0.450% | 190.05–210.79 |
| I | fp4_redc(copy) | 127.81 | 0.338% | 125.67–135.44 |
| I | fp_ref_frommont | 45.59 | 0.228% | 45.22–48.64 |
| I | fp2_mul_8x1x1w | 521.95 | 0.408% | 518.89–562.89 |
| I | fp2_mul_8x1x1w_2rdc | 961.49 | 0.483% | 956.61–1,044.35 |
| I | fp2_sqr_8x1x1w | 403.42 | 0.496% | 400.26–518.55 |
| I | fp2_mul_4x2x1w | 353.99 | 0.515% | 351.86–375.75 |
| I | fp2_mul_4x2x1w_1rdc | 635.24 | 0.560% | 631.80–678.52 |
| I | fp2_sqr_4x2x1w | 244.17 | 0.413% | 242.33–317.24 |
| I | fp2_mul_2x2x2w | 346.32 | 0.415% | 343.87–417.98 |
| I | fp2_sqr_2x2x2w | 252.54 | 0.431% | 250.81–266.47 |
| III | fpmul_mont_8x1w | 316.22 | 0.421% | 312.85–402.47 |
| III | fp8_rdc | 159.35 | 0.405% | 158.09–212.67 |
| III | fpmul_mont_8x1w(a,a) | 327.11 | 0.415% | 324.45–408.05 |
| III | fp4_mont_mul | 366.35 | 0.476% | 363.34–411.26 |
| III | fp4_redc | 161.34 | 0.251% | 159.77–214.19 |
| III | fp_ref_frommont | 118.42 | 0.466% | 117.36–133.26 |
| III | fp2_mul_8x1x1w | 1,102.77 | 0.360% | 1,090.33–1,237.81 |
| III | fp2_mul_8x1x1w_2rdc | 1,979.78 | 0.459% | 1,970.07–2,108.04 |
| III | fp2_sqr_8x1x1w | 696.54 | 0.460% | 690.82–860.26 |
| III | fp2_mul_4x2x1w | 627.39 | 0.500% | 623.47–709.31 |
| III | fp2_mul_4x2x1w_1rdc | 1,280.90 | 0.408% | 1,274.37–1,342.09 |
| III | fp2_sqr_4x2x1w | 390.75 | 0.569% | 387.93–525.81 |
| III | fp2_mul_2x2x2w | 629.07 | 0.490% | 625.09–749.73 |
| III | fp2_sqr_2x2x2w | 438.47 | 0.405% | 435.10–498.06 |
| V | fpmul_mont_8x1w | 558.23 | 0.289% | 547.31–662.89 |
| V | fp8_rdc | 243.79 | 0.448% | 242.02–346.23 |
| V | fpmul_mont_8x1w(a,a) | 556.15 | 0.925% | 547.69–679.09 |
| V | fp4_mont_mul | 529.71 | 0.333% | 525.08–693.30 |
| V | fp4_redc | 242.27 | 0.297% | 240.52–396.78 |
| V | fp_ref_frommont | 187.65 | 0.336% | 186.32–213.05 |
| V | fp2_mul_8x1x1w | 1,874.09 | 0.335% | 1,861.22–2,050.74 |
| V | fp2_mul_8x1x1w_2rdc | 3,860.19 | 0.219% | 3,831.04–3,978.13 |
| V | fp2_sqr_8x1x1w | 1,201.75 | 0.561% | 1,184.53–1,390.38 |
| V | fp2_mul_4x2x1w | 1,063.43 | 0.285% | 1,054.87–1,172.07 |
| V | fp2_mul_4x2x1w_1rdc | 2,264.75 | 0.279% | 2,251.43–2,411.85 |
| V | fp2_sqr_4x2x1w | 701.30 | 0.376% | 690.86–828.75 |
| V | fp2_mul_2x2x2w | 953.53 | 0.124% | 944.47–1,144.71 |
| V | fp2_sqr_2x2x2w | 609.70 | 0.341% | 605.14–772.08 |
| V | fp2_sqr2p_8x1x1w | 1,204.14 | 0.020% | 1,184.16–1,380.67 |
| V | fp2_sqr4p_8x1x1w | 1,204.27 | 0.398% | 1,185.44–1,381.74 |
| V | fp2_sqr2p_4x2x1w | 716.38 | 0.509% | 691.95–841.13 |
| V | fp2_sqr4p_4x2x1w | 700.48 | 0.131% | 691.78–827.37 |

### RADIX-51 / RADIX-52，Level I

R52 保留原驱动返回的全部 192 个布局中位数及完整 stdout，每值来自 21 批、每批 10 万次调用；返回值为两位小数，跨轮检查在这些值上进行。R51 ASM 记录三位小数的批次均值，Vector 保留整数总计数和实际调用数。

| 入口 | R51 ticks/元素 | R52 ticks/元素 | R52/R51 |
| --- | --- | --- | --- |
| fp2_mul_8x1x1w | 65.24 | 90.88 | 1.39× |
| fp2_sqr_8x1x1w | 50.43 | 72.02 | 1.43× |
| fp2_mul_4x2x1w | 88.50 | 96.70 | 1.09× |

## 曲线各项对比

### cubical

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | ref_biext_2x | 13,317,860.00 | 1,331,786.00 | 1.00× |
| I | cladder2x | 3,260,742.00 | 326,074.20 | 4.08× |
| I | cladder2x_mixed | 3,991,539.00 | 399,153.90 | 3.34× |
| I | cladder2x_direct | 5,795,076.00 | 579,507.60 | 2.30× |
| I | ref_biext_4x | 5,321,976.00 | 1,330,494.00 | 1.00× |
| I | cladder4x | 1,388,520.00 | 347,130.00 | 3.84× |
| I | ref_biext_8x | 10,650,108.00 | 1,331,263.50 | 1.00× |
| I | cladder8x | 2,252,146.00 | 281,518.25 | 4.73× |
| III | ref_biext_2x | 49,016,238.00 | 4,901,623.80 | 1.00× |
| III | cladder2x | 9,960,579.00 | 996,057.90 | 4.92× |
| III | cladder2x_direct | 14,119,166.00 | 1,411,916.60 | 3.47× |
| III | ref_biext_4x | 19,577,809.00 | 4,894,452.25 | 1.00× |
| III | cladder4x | 3,762,703.00 | 940,675.75 | 5.21× |
| III | ref_biext_8x | 39,191,376.00 | 4,898,922.00 | 1.00× |
| III | cladder8x | 6,597,940.00 | 824,742.50 | 5.94× |
| V | ref_biext_2x | 110,178,815.00 | 11,017,881.50 | 1.00× |
| V | cladder2x | 24,896,365.00 | 2,489,636.50 | 4.43× |
| V | cladder2x_direct | 33,433,958.00 | 3,343,395.80 | 3.30× |
| V | ref_biext_4x | 43,986,064.00 | 10,996,516.00 | 1.00× |
| V | cladder4x | 9,612,803.00 | 2,403,200.75 | 4.58× |
| V | ref_biext_8x | 88,185,536.00 | 11,023,192.00 | 1.00× |
| V | cladder8x | 15,808,855.00 | 1,976,106.88 | 5.58× |

### xmul

普通 xMUL 行采用一般非零 A 曲线、128/192/256 位标量和各自原生输出。完整 v3 组采用 E0 的基点，Level I 为 448 位、III/V 为 192/256 位；每实例同时返回主点与 successor，向量的 51→64 输出转换计入该组时钟。普通表内的 +succ 行保留额外相邻点计算的绝对耗时。

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | scalar_xMULv2_1x | 447,697.00 | 447,697.00 | 1.00× |
| I | xMUL_2x4x1x1w | 224,314.00 | 112,157.00 | 3.99× |
| I | xMUL_4x1x2x1w | 465,576.00 | 116,394.00 | 3.85× |
| I | xMUL_4x2x1x1w | 413,782.00 | 103,445.50 | 4.33× |
| I | 2*xMUL_2x4x1x1w | 448,818.00 | 112,204.50 | 3.99× |
| I | xMUL_8x1x1x1w | 800,812.00 | 100,101.50 | 4.47× |
| I | xMULv3_4x1x2x1w+succ | 465,424.00 | 116,356.00 | — |
| I | scalar_xMULv3_4calls | 6,278,588.00 | 1,569,647.00 | 1.00× |
| I | vector_xMULv3_4x1x2x1w | 1,634,114.00 | 408,528.50 | 3.84× |
| III | scalar_xMULv2_1x | 1,669,492.00 | 1,669,492.00 | 1.00× |
| III | xMUL_2x4x1x1w | 653,980.00 | 326,990.00 | 5.11× |
| III | xMUL_4x1x2x1w | 1,305,528.00 | 326,382.00 | 5.12× |
| III | xMUL_4x2x1x1w | 1,226,412.00 | 306,603.00 | 5.45× |
| III | 2*xMUL_2x4x1x1w | 1,308,853.00 | 327,213.25 | 5.10× |
| III | xMUL_8x1x1x1w | 2,358,242.00 | 294,780.25 | 5.66× |
| III | xMULv3_4x1x2x1w+succ | 1,307,884.00 | 326,971.00 | — |
| III | scalar_xMULv3_4calls | 6,681,084.00 | 1,670,271.00 | 1.00× |
| III | vector_xMULv3_4x1x2x1w | 1,316,358.00 | 329,089.50 | 5.08× |
| V | scalar_xMULv2_1x | 3,764,736.00 | 3,764,736.00 | 1.00× |
| V | xMUL_2x4x1x1w | 1,676,864.00 | 838,432.00 | 4.49× |
| V | xMUL_4x1x2x1w | 3,401,361.00 | 850,340.25 | 4.43× |
| V | xMUL_4x2x1x1w | 3,044,256.00 | 761,064.00 | 4.95× |
| V | 2*xMUL_2x4x1x1w | 3,353,006.00 | 838,251.50 | 4.49× |
| V | xMUL_8x1x1x1w | 5,597,362.00 | 699,670.25 | 5.38× |
| V | xMULv3_4x1x2x1w+succ | 3,404,477.00 | 851,119.25 | — |
| V | scalar_xMULv3_4calls | 15,076,405.00 | 3,769,101.25 | 1.00× |
| V | vector_xMULv3_4x1x2x1w | 3,420,266.00 | 855,066.50 | 4.41× |

### xdbmul：共用协议 ASM 基线的本轮短测

原单测 prepared 入口，固定 128/192/256 bit，三轮各 30 次、inner=1；按每有效输出取全部样本中位数。标量 EC/GF 来自本轮协议 ASM 库。以下为常用两路布局，全部布局和同输入真实入口对照见 [本轮双标量结果](performance-data/2026-10-11-shared-asm-short/double-scalar.md)。

| 等级 | prepared ASM 每输出 / M ticks | 两路每输出 / M ticks | 加速比 |
|---|---:|---:|---:|
| 1 | 0.72449 | 0.14718 | 4.922× |
| 3 | 2.78198 | 0.43557 | 6.387× |
| 5 | 5.88069 | 1.09943 | 5.349× |

下面两个历史 xdbmul 表保留旧基线记录；不视为本轮共库后的测量。

### xdbmul：此前 P+Q 移出计时后的局部重测

本节为最新的双标量乘 kernel 记录，原始数据见 [局部重测归档](performance-data/2026-10-11-xdbmul8-prepared/README.md)。三等级均使用 general A≠0、128/192/256 bit、同一组八个点和标量。八路接收准备好的射影 P、Q、P−Q、P+Q；两路接收规范化点和仿射曲线系数。所有准备工作在计时外，标量重编码、入口打包、循环和全部有效输出写回在计时内。`vec_biscalar_init8` 保留入口内计算 P+Q，用于直接比较这次计时边界变动。`xDBLMUL_8x_2+2+2+2` 在同一计时区间内调用四次两路，产生与八路相同的八个结果。

本节“ASM/Vector”使用 Vector 构建中链接的标量 ASM 库，不能直接与独立 matched-ASM 构建的协议 profile 倍率比较。Level III 的构建差异及同输入替换库证据见文首“6.417× 与 Table 6 的基线差异”；本节原测量值保留原归档口径。

平台、编译配置与本日完整重测一致。三轮 × 64 个固定栈偏移（0..4032，步长 64），每入口八次预热、31 个单调用样本，顺序交替；每入口共 5,952 个样本，全部保留，取合并中位数。没有按排名或离群值筛选样本，也没有追加采样来强行满足稳定性阈值。

| 等级 | 入口 | ticks/call | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | scalar_xDBLMUL_1x | 718,238.00 | 718,238.00 | 1.00× |
| I | xDBLMUL_2x4x1x1w | 293,094.00 | 146,547.00 | 4.90× |
| I | vec_biscalar_8x1w | 1,267,756.00 | 158,469.50 | 4.53× |
| I | vec_biscalar_init8 | 1,271,157.00 | 158,894.62 | 4.52× |
| I | xDBLMUL_8x_2+2+2+2 | 1,176,898.00 | 147,112.25 | 4.88× |
| III | scalar_xDBLMUL_1x | 2,621,316.00 | 2,621,316.00 | 1.00× |
| III | xDBLMUL_2x4x1x1w | 880,308.00 | 440,154.00 | 5.96× |
| III | vec_biscalar_8x1w | 3,664,625.00 | 458,078.12 | 5.72× |
| III | vec_biscalar_init8 | 3,690,484.00 | 461,310.50 | 5.68× |
| III | xDBLMUL_8x_2+2+2+2 | 3,525,792.00 | 440,724.00 | 5.95× |
| V | scalar_xDBLMUL_1x | 5,919,374.00 | 5,919,374.00 | 1.00× |
| V | xDBLMUL_2x4x1x1w | 2,211,600.00 | 1,105,800.00 | 5.35× |
| V | vec_biscalar_8x1w | 8,863,538.00 | 1,107,942.25 | 5.34× |
| V | vec_biscalar_init8 | 8,872,316.00 | 1,109,039.50 | 5.34× |
| V | xDBLMUL_8x_2+2+2+2 | 8,845,564.00 | 1,105,695.50 | 5.35× |

| 等级 | 移出 P+Q 后 ticks 减少 | 八路 / 四次两路 | 两路轮中位数跨度 | 八路轮中位数跨度 |
| --- | --- | --- | --- | --- |
| I | 0.268% | 1.0772 | 0.194% | 0.036% |
| III | 0.701% | 1.0394 | 0.086% | 0.069% |
| V | 0.099% | 1.0020 | 0.043% | 0.064% |

I、III 的全部 64 个偏移中八路都慢于四次两路；V 的差距很小，64 个偏移中有 14 个是八路更快，其余偏移是四次两路更快，应结合轮间和偏移变化阅读。移出一次初始 xADD 的数值变化较小，不能由这些结果宣称八路相对两路的排序反转。

LV5 通用八路在本次修改前已经采用 X<2p、Z<3p 的 lazy 循环，xADD 输出自然 <2p，通用 xDBL 输出 X<2p、Z<3p，每 bit 条件修正数为 0；输出时才对 Z.re、Z.im 各做一次修正。本次没有再次删除已不存在的循环修正。新增完整入口计数覆盖 1、8、256 bit 和 ff/f0/0f/00 曲线掩码，确认通用 0/bit、E0/混合 1/bit、最后 Z 两次修正。45 条精确有理不等式、GMP 原始乘积检查及反复反馈测试通过。

E0 快速倍点保留一次修正以维持自身 <2p 反馈。不能直接将其删掉并套用通用 lazy 界：若改用 S6 的界 r=1+64/rho、i=1+50/rho，则 X=2uv 的虚部现有上界为 (1+4ri/rho)p≈2.351p，无法证明 X<2p。这个上界说明现有证明不足以允许直接删除，并不表示该界一定可达。

本次 90 项正确性测试全部通过；另有新增完整入口修正计数测试通过。整个上层协议的算法与生产入口保持原有调用，协议性能表继续引用此前完整重测快照。本次只更新准备后 kernel 的计时边界与比较记录。

### xdbmul：此前完整布局记录

以下为本日首次完整重测快照，其中八路入口内仍计算初始 P+Q；最新准备后入口数字以上表为准。

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | scalar_xDBLMUL_1x | 719,340.00 | 719,340.00 | 1.00× |
| I | scalar_xDBLMUL_2x | 1,440,637.00 | 720,318.50 | 1.00× |
| I | xDBLMUL_1x_4x2x1w | 291,726.00 | 291,726.00 | 2.47× |
| I | xDBLMUL_1x4x2x1w | 182,210.00 | 182,210.00 | 3.95× |
| I | xDBLMUL_2x_4x2x1w | 533,995.00 | 266,997.50 | 2.69× |
| I | xDBLMUL_2x4x1x1w | 293,189.00 | 146,594.50 | 4.91× |
| I | xDBLMUL_4x_active1 | 767,562.00 | 767,562.00 | 0.94× |
| I | xDBLMUL_4x_active2 | 767,600.00 | 383,800.00 | 1.87× |
| I | xDBLMUL_4x1x2x1w | 767,524.00 | 191,881.00 | 3.75× |
| I | xDBLMUL_4x2x1x1w | 670,814.00 | 167,703.50 | 4.29× |
| I | xDBLMUL_6x_2+2+2 | 881,752.00 | 146,958.67 | 4.89× |
| I | xDBLMUL_6x_4+2 | 968,107.00 | 161,351.17 | 4.46× |
| I | vec_biscalar_7of8 | 1,269,732.00 | 181,390.29 | 3.97× |
| I | vec_biscalar_8x1w | 1,269,542.00 | 158,692.75 | 4.53× |
| III | scalar_xDBLMUL_1x | 2,651,982.00 | 2,651,982.00 | 1.00× |
| III | scalar_xDBLMUL_2x | 5,311,925.00 | 2,655,962.50 | 1.00× |
| III | xDBLMUL_1x_4x2x1w | 838,204.00 | 838,204.00 | 3.16× |
| III | xDBLMUL_1x4x2x1w | 450,870.00 | 450,870.00 | 5.88× |
| III | xDBLMUL_2x_4x2x1w | 1,649,713.00 | 824,856.50 | 3.22× |
| III | xDBLMUL_2x4x1x1w | 864,576.00 | 432,288.00 | 6.13× |
| III | xDBLMUL_4x_active1 | 2,088,385.00 | 2,088,385.00 | 1.27× |
| III | xDBLMUL_4x_active2 | 2,088,803.00 | 1,044,401.50 | 2.54× |
| III | xDBLMUL_4x1x2x1w | 2,087,815.00 | 521,953.75 | 5.08× |
| III | xDBLMUL_4x2x1x1w | 1,926,106.00 | 481,526.50 | 5.51× |
| III | xDBLMUL_6x_2+2+2 | 2,598,041.00 | 433,006.83 | 6.12× |
| III | xDBLMUL_6x_4+2 | 2,793,437.00 | 465,572.83 | 5.70× |
| III | vec_biscalar_7of8 | 3,682,960.00 | 526,137.14 | 5.04× |
| III | vec_biscalar_8x1w | 3,682,238.00 | 460,279.75 | 5.76× |
| V | scalar_xDBLMUL_1x | 5,822,113.00 | 5,822,113.00 | 1.00× |
| V | scalar_xDBLMUL_2x | 11,650,705.00 | 5,825,352.50 | 1.00× |
| V | xDBLMUL_1x_4x2x1w | 2,405,894.00 | 2,405,894.00 | 2.42× |
| V | xDBLMUL_1x4x2x1w | 1,264,735.00 | 1,264,735.00 | 4.60× |
| V | xDBLMUL_2x_4x2x1w | 4,269,034.00 | 2,134,517.00 | 2.73× |
| V | xDBLMUL_2x4x1x1w | 2,194,633.00 | 1,097,316.50 | 5.31× |
| V | xDBLMUL_4x_active1 | 5,136,346.00 | 5,136,346.00 | 1.13× |
| V | xDBLMUL_4x_active2 | 5,137,828.00 | 2,568,914.00 | 2.27× |
| V | xDBLMUL_4x1x2x1w | 5,136,441.00 | 1,284,110.25 | 4.53× |
| V | xDBLMUL_4x2x1x1w | 4,741,545.00 | 1,185,386.25 | 4.91× |
| V | xDBLMUL_6x_2+2+2 | 6,585,229.00 | 1,097,538.17 | 5.30× |
| V | xDBLMUL_6x_4+2 | 6,944,861.00 | 1,157,476.83 | 5.03× |
| V | vec_biscalar_7of8 | 8,828,977.00 | 1,261,282.43 | 4.62× |
| V | vec_biscalar_8x1w | 8,819,249.00 | 1,102,406.12 | 5.28× |

### ladder3pt

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | ec_ladder3pt_1x | 1,444,855.00 | 1,444,855.00 | 1.00× |
| I | ec_ladder3pt_2calls | 2,891,724.00 | 1,445,862.00 | 1.00× |
| I | ladder3pt_2x4x1x1w | 800,014.00 | 400,007.00 | 3.61× |
| III | ec_ladder3pt_1x | 5,864,464.00 | 5,864,464.00 | 1.00× |
| III | ec_ladder3pt_2calls | 11,731,151.00 | 5,865,575.50 | 1.00× |
| III | ladder3pt_2x4x1x1w | 2,469,392.00 | 1,234,696.00 | 4.75× |
| V | ec_ladder3pt_1x | 12,100,986.00 | 12,100,986.00 | 1.00× |
| V | ec_ladder3pt_2calls | 24,202,732.00 | 12,101,366.00 | 1.00× |
| V | ladder3pt_2x4x1x1w | 6,002,176.00 | 3,001,088.00 | 4.03× |

### vec3isog

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | ec_eval_three | 5,009,160.00 | 834,860.00 | 1.00× |
| I | vec_3isog | 28,702,882.00 | 4,783,813.67 | 0.17× |
| I | vec_3isog_strategy | 1,996,273.00 | 332,712.17 | 2.51× |
| III | ec_eval_three | 19,452,732.00 | 3,242,122.00 | 1.00× |
| III | vec_3isog | 112,172,143.00 | 18,695,357.17 | 0.17× |
| III | vec_3isog_strategy | 6,072,780.00 | 1,012,130.00 | 3.20× |
| V | ec_eval_three | 44,779,485.00 | 7,463,247.50 | 1.00× |
| V | vec_3isog | 338,417,759.00 | 56,402,959.83 | 0.13× |
| V | vec_3isog_strategy | 14,086,771.00 | 2,347,795.17 | 3.18× |

### dlog

| 等级 | 入口 | ticks/call或原始批次 | ticks/有效实例 | ASM/Vector |
| --- | --- | --- | --- | --- |
| I | ref_ec_dlog_weil_5 | 4,847,736.00 | 4,847,736.00 | 1.00× |
| I | opt_ec_dlog_weil_5_pairing_parallel | 1,357,417.00 | 1,357,417.00 | 3.57× |
| I | ref_ec_dlog_weil_35 | 21,471,976.00 | 21,471,976.00 | 1.00× |
| I | opt_ec_dlog_weil_35_pairing_parallel | 5,528,943.00 | 5,528,943.00 | 3.88× |
| I | fp2_dlog_5e_4x_only | 149,416.00 | 149,416.00 | — |
| I | fp2_dlog_35_4x_only | 1,832,759.00 | 1,832,759.00 | — |
| I | mp4_reconstruct_5_digits | 5,218.65 | 5,218.65 | — |
| I | mp4_reconstruct_35_digits | 35,210.88 | 35,210.88 | — |
| III | ref_ec_dlog_weil_5 | 16,311,006.00 | 16,311,006.00 | 1.00× |
| III | opt_ec_dlog_weil_5_pairing_parallel | 4,347,181.00 | 4,347,181.00 | 3.75× |
| III | ref_ec_dlog_weil_35 | 79,778,226.00 | 79,778,226.00 | 1.00× |
| III | opt_ec_dlog_weil_35_pairing_parallel | 16,776,392.00 | 16,776,392.00 | 4.76× |
| III | fp2_dlog_5e_4x_only | 461,168.00 | 461,168.00 | — |
| III | fp2_dlog_35_4x_only | 5,441,106.00 | 5,441,106.00 | — |
| III | mp4_reconstruct_5_digits | 11,391.07 | 11,391.07 | — |
| III | mp4_reconstruct_35_digits | 84,079.92 | 84,079.92 | — |
| V | ref_ec_dlog_weil_5 | 38,213,769.00 | 38,213,769.00 | 1.00× |
| V | opt_ec_dlog_weil_5_pairing_parallel | 9,576,475.00 | 9,576,475.00 | 3.99× |
| V | ref_ec_dlog_weil_35 | 177,807,795.00 | 177,807,795.00 | 1.00× |
| V | opt_ec_dlog_weil_35_pairing_parallel | 41,964,065.00 | 41,964,065.00 | 4.24× |
| V | fp2_dlog_5e_4x_only | 1,296,997.00 | 1,296,997.00 | — |
| V | fp2_dlog_35_4x_only | 15,764,262.00 | 15,764,262.00 | — |
| V | mp4_reconstruct_5_digits | 19,950.97 | 19,950.97 | — |
| V | mp4_reconstruct_35_digits | 149,652.83 | 149,652.83 | — |

### R52 曲线完整记录

| 类别 | 入口 | ticks/原始批次 | ticks/输出 |
| --- | --- | --- | --- |
| cubical | ref_biext_2x | 29,564,000.00 | 2,956,400.00 |
| cubical | cladder2x | 4,857,426.00 | 485,742.60 |
| cubical | cladder2x_fused | 4,806,525.00 | 480,652.50 |
| cubical | cladder2x_direct | 7,653,751.00 | 765,375.10 |
| cubical | ref_biext_4x | 11,798,411.00 | 2,949,602.75 |
| cubical | cladder4x | 1,701,431.00 | 425,357.75 |
| cubical | ref_biext_8x | 23,611,699.00 | 2,951,462.38 |
| cubical | cladder8x | 3,123,676.00 | 390,459.50 |
| xmul | scalar_xMULv2_1x | 986,632.00 | 986,632.00 |
| xmul | xMUL_2x4x1x1w | 301,454.00 | 150,727.00 |
| xmul | xMUL_4x1x2x1w | 574,085.00 | 143,521.25 |
| xmul | xMUL_8x1x1x1w | 1,097,858.00 | 137,232.25 |
| xmul | xMULv3_4x1x2x1w+succ | 581,362.00 | 145,340.50 |
| xmul | scalar_xMULv3_4calls | 13,833,824.00 | 3,458,456.00 |
| xmul | vector_xMULv3_4x1x2x1w | 2,017,268.00 | 504,317.00 |

## 完整 (2,2) 链

| 等级 | ASM | Vector | ASM/Vector |
| --- | --- | --- | --- |
| I | 11,041,242.00 | 2,958,870.00 | 3.73× |
| III | 42,840,022.00 | 9,322,255.00 | 4.60× |
| V | 94,593,723.00 | 22,539,377.00 | 4.20× |

### 跨等级实测与字段预算模型

模型按每位循环的 M/S 数量，以字段主表的一般入口成本估算；完整入口的测量计入准备、循环中的线性运算、排列、范围管理与输出。

| 等级 | 入口 | 实测 ASM/Vector | 字段预算 | 实测/预算 |
| --- | --- | --- | --- | --- |
| I | xMUL_8x1x1x1w | 4.47× | 4.57× | 97.9% |
| III | xMUL_8x1x1x1w | 5.66× | 5.71× | 99.1% |
| V | xMUL_8x1x1x1w | 5.38× | 5.68× | 94.8% |
| I | xMUL_4x1x2x1w | 3.85× | 3.47× | 110.7% |
| III | xMUL_4x1x2x1w | 5.12× | 5.04× | 101.5% |
| V | xMUL_4x1x2x1w | 4.43× | 4.97× | 89.1% |
| I | xMUL_4x2x1x1w | 4.33× | 4.57× | 94.7% |
| III | xMUL_4x2x1x1w | 5.45× | 5.71× | 95.3% |
| V | xMUL_4x2x1x1w | 4.95× | 5.68× | 87.1% |
| I | xMUL_2x4x1x1w | 3.99× | 4.57× | 87.3% |
| III | xMUL_2x4x1x1w | 5.11× | 5.71× | 89.3% |
| V | xMUL_2x4x1x1w | 4.49× | 5.68× | 79.1% |
| I | ladder3pt_2x4x1x1w | 3.61× | 4.15× | 87.1% |
| III | ladder3pt_2x4x1x1w | 4.75× | 5.19× | 91.6% |
| V | ladder3pt_2x4x1x1w | 4.03× | 5.14× | 78.4% |
| I | cladder8x | 4.73× | 4.55× | 104.0% |
| III | cladder8x | 5.94× | 5.75× | 103.4% |
| V | cladder8x | 5.58× | 5.69× | 98.0% |
| I | cladder2x | 4.08× | 4.37× | 93.4% |
| III | cladder2x | 4.92× | 5.63× | 87.4% |
| V | cladder2x | 4.43× | 5.57× | 79.5% |
| I | xDBLMUL_4x2x1x1w | 4.29× | 4.57× | 93.9% |
| III | xDBLMUL_4x2x1x1w | 5.51× | 5.71× | 96.4% |
| V | xDBLMUL_4x2x1x1w | 4.91× | 5.68× | 86.5% |
| I | xDBLMUL_2x4x1x1w | 4.91× | 5.36× | 91.5% |
| III | xDBLMUL_2x4x1x1w | 6.13× | 6.91× | 88.7% |
| V | xDBLMUL_2x4x1x1w | 5.31× | 6.85× | 77.4% |

## 新四路 xMUL 的完整偏移比较

| 等级 | 比较入口 | 比较入口 ticks | 新四路 ticks | 比较/新 | 64 偏移比值范围 |
| --- | --- | --- | --- | --- | --- |
| I | xMUL_4x1x2x1w | 465,576.00 | 413,782.00 | 1.13× | 1.117–1.130× |
| I | 2*xMUL_2x4x1x1w | 448,818.00 | 413,782.00 | 1.08× | 1.080–1.091× |
| III | xMUL_4x1x2x1w | 1,305,528.00 | 1,226,412.00 | 1.06× | 1.033–1.169× |
| III | 2*xMUL_2x4x1x1w | 1,308,853.00 | 1,226,412.00 | 1.07× | 1.038–1.100× |
| V | xMUL_4x1x2x1w | 3,401,361.00 | 3,044,256.00 | 1.12× | 1.107–1.136× |
| V | 2*xMUL_2x4x1x1w | 3,353,006.00 | 3,044,256.00 | 1.10× | 1.095–1.111× |

### 实际协议输入的批次分组

每等级重新捕获三个完整协议输入，运行三轮×64 偏移，每夹具八对预热、31 对 AB/BA。KeyGen 对比一次八路与两次新四路，均计算八个有效结果；Decrypt 对比原两次两路与一次新四路，均计算三个有效结果。两侧均计入各自准备、打包、完整循环、解包和结果写回；Decrypt 还计入三个密文点的 64→51 表示转换。共同仿射曲线准备在计时外。KeyGen 两侧共同循环位长为 299/448/598，Decrypt 为 124/188/252。位长、夹具哈希和独立 oracle/range 结果见 protocol-batches。

| 等级 | 批次 | 有效对数 | 原方案 ticks | 新方案 ticks | 逐对原/新中位数 | 64 偏移比值范围 |
| --- | --- | --- | --- | --- | --- | --- |
| I | decrypt3 | 17856 | 436,962.00 | 403,066.00 | 1.08× | 1.022–1.146× |
| I | keygen8 | 17856 | 1,883,166.00 | 1,943,700.00 | 0.97× | 0.908–0.996× |
| III | decrypt3 | 17856 | 1,299,562.00 | 1,204,106.00 | 1.08× | 1.045–1.108× |
| III | keygen8 | 17856 | 5,502,818.00 | 5,727,740.00 | 0.96× | 0.932–0.981× |
| V | decrypt3 | 17856 | 3,331,042.00 | 3,002,475.00 | 1.11× | 1.104–1.117× |
| V | keygen8 | 17856 | 13,171,674.00 | 14,257,866.00 | 0.93× | 0.919–0.930× |

## Gluing 倍点完整栈：新四路 ladder + recovery / DBLW

| 等级 | 夹具 | 对照方法 | 新 ladder ticks | 对照 ticks | 中位数 ladder/对照 | 逐对 ladder/对照 | 64 偏移比值范围 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | E0_even_basis | xDBLADD_4x1x2x1w+recovery | 431,946.00 | 478,724.00 | 0.90× | 0.90× | 0.892–0.910× |
| I | E0_even_basis | previous_DBLW | 431,756.00 | 319,466.00 | 1.35× | 1.35× | 1.341–1.368× |
| I | E0_even_basis | VectorizedBatchedDBL | 431,756.00 | 455,734.00 | 0.95× | 0.95× | 0.941–0.954× |
| I | E0_even_basis | VectorizedBatchedDBLW | 431,718.00 | 317,376.00 | 1.36× | 1.36× | 1.344–1.374× |
| I | E0_even_basis | VectorizedBatchedDoubleIter | 431,718.00 | 317,642.00 | 1.36× | 1.36× | 1.347–1.373× |
| I | nonzero_A | xDBLADD_4x1x2x1w+recovery | 432,003.00 | 478,876.00 | 0.90× | 0.90× | 0.893–0.912× |
| I | nonzero_A | previous_DBLW | 431,794.00 | 319,504.00 | 1.35× | 1.35× | 1.336–1.363× |
| I | nonzero_A | VectorizedBatchedDBL | 431,832.00 | 455,734.00 | 0.95× | 0.95× | 0.942–0.954× |
| I | nonzero_A | VectorizedBatchedDBLW | 431,718.00 | 317,338.00 | 1.36× | 1.36× | 1.348–1.375× |
| I | nonzero_A | VectorizedBatchedDoubleIter | 431,718.00 | 317,414.00 | 1.36× | 1.36× | 1.350–1.370× |
| III | E0_even_basis | xDBLADD_4x1x2x1w+recovery | 1,249,706.00 | 1,328,176.00 | 0.94× | 0.94× | 0.859–0.971× |
| III | E0_even_basis | previous_DBLW | 1,250,010.00 | 1,029,515.00 | 1.21× | 1.22× | 1.195–1.255× |
| III | E0_even_basis | VectorizedBatchedDBL | 1,249,706.00 | 1,439,668.00 | 0.87× | 0.87× | 0.849–0.900× |
| III | E0_even_basis | VectorizedBatchedDBLW | 1,249,592.00 | 1,075,590.00 | 1.16× | 1.16× | 1.148–1.202× |
| III | E0_even_basis | VectorizedBatchedDoubleIter | 1,249,630.00 | 1,075,628.00 | 1.16× | 1.16× | 1.150–1.202× |
| III | nonzero_A | xDBLADD_4x1x2x1w+recovery | 1,249,706.00 | 1,328,138.00 | 0.94× | 0.94× | 0.860–0.968× |
| III | nonzero_A | previous_DBLW | 1,250,048.00 | 1,029,610.00 | 1.21× | 1.21× | 1.193–1.252× |
| III | nonzero_A | VectorizedBatchedDBL | 1,249,744.00 | 1,439,478.00 | 0.87× | 0.87× | 0.847–0.898× |
| III | nonzero_A | VectorizedBatchedDBLW | 1,249,440.00 | 1,075,552.00 | 1.16× | 1.16× | 1.145–1.201× |
| III | nonzero_A | VectorizedBatchedDoubleIter | 1,249,630.00 | 1,076,122.00 | 1.16× | 1.16× | 1.142–1.200× |
| V | E0_even_basis | xDBLADD_4x1x2x1w+recovery | 3,104,448.00 | 3,441,622.00 | 0.90× | 0.90× | 0.886–0.908× |
| V | E0_even_basis | previous_DBLW | 3,102,681.00 | 2,557,704.00 | 1.21× | 1.21× | 1.197–1.219× |
| V | E0_even_basis | VectorizedBatchedDBL | 3,104,448.00 | 3,338,984.00 | 0.93× | 0.93× | 0.917–0.933× |
| V | E0_even_basis | VectorizedBatchedDBLW | 3,104,030.00 | 2,416,648.00 | 1.28× | 1.28× | 1.271–1.290× |
| V | E0_even_basis | VectorizedBatchedDoubleIter | 3,103,840.00 | 2,417,142.00 | 1.28× | 1.28× | 1.272–1.290× |
| V | nonzero_A | xDBLADD_4x1x2x1w+recovery | 3,104,334.00 | 3,441,052.00 | 0.90× | 0.90× | 0.886–0.908× |
| V | nonzero_A | previous_DBLW | 3,103,422.00 | 2,557,666.00 | 1.21× | 1.21× | 1.197–1.219× |
| V | nonzero_A | VectorizedBatchedDBL | 3,104,486.00 | 3,339,402.00 | 0.93× | 0.93× | 0.917–0.933× |
| V | nonzero_A | VectorizedBatchedDBLW | 3,104,106.00 | 2,416,686.00 | 1.28× | 1.28× | 1.272–1.290× |
| V | nonzero_A | VectorizedBatchedDoubleIter | 3,105,341.00 | 2,417,047.00 | 1.28× | 1.28× | 1.273–1.290× |

## (2,2) 同源新增公平测试完整记录

各行分开记录准备状态、有效输出数和真实输入，ASM 为同一 x86 BMI2/ADX 字段上的标量数学调度；sqisign 为同字段上的 Alg.13 调度，vector2/4/8 为直接等八输出布局比较。比值同时包含公式、范围管理与接口差异。所有逐对比值、各进程统计和 fixture 标签见 hd-fair/summary.json；下表列全部分组。

| 等级 | case | frame | cache/边界 | fixture | 输出 | 比值方向 | 分子 ticks/rep | 分母 ticks/rep | 中位数之比 | 逐对比值中位数 | 十进程比值范围 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 1 | asm/vector | 5,624.00 | 1,605.50 | 3.50× | 3.51× | 3.493–3.536× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 1 | asm/vector | 5,626.38 | 1,598.38 | 3.52× | 3.52× | 3.478–3.541× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 1 | asm/vector | 5,626.38 | 1,603.12 | 3.51× | 3.51× | 3.487–3.537× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 1 | asm/vector | 5,621.62 | 1,598.38 | 3.52× | 3.51× | 3.490–3.536× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 1 | asm/vector | 5,626.38 | 1,598.38 | 3.52× | 3.52× | 3.501–3.535× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 1 | asm/vector | 5,624.00 | 1,598.38 | 3.52× | 3.52× | 3.495–3.536× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 1 | asm/vector | 5,621.62 | 1,596.00 | 3.52× | 3.52× | 3.492–3.539× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 1 | asm/vector | 5,624.00 | 1,598.38 | 3.52× | 3.52× | 3.485–3.536× |
| I | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 1 | asm/vector | 5,621.62 | 1,596.00 | 3.52× | 3.52× | 3.499–3.529× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 22 | asm/vector | 54,843.50 | 12,005.62 | 4.57× | 4.57× | 4.524–4.581× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 20 | asm/vector | 49,846.50 | 10,936.88 | 4.56× | 4.55× | 4.514–4.569× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 18 | asm/vector | 44,873.25 | 9,846.75 | 4.56× | 4.56× | 4.516–4.565× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 12 | asm/vector | 29,900.06 | 6,673.75 | 4.48× | 4.47× | 4.428–4.496× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 16 | asm/vector | 39,866.75 | 8,775.62 | 4.54× | 4.52× | 4.506–4.555× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 10 | asm/vector | 24,821.12 | 5,590.75 | 4.44× | 4.44× | 4.426–4.478× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 10 | asm/vector | 24,905.44 | 5,588.38 | 4.46× | 4.45× | 4.427–4.480× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 14 | asm/vector | 34,904.19 | 7,744.88 | 4.51× | 4.49× | 4.449–4.515× |
| I | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | asm/vector | 19,888.25 | 4,519.62 | 4.40× | 4.40× | 4.386–4.432× |
| I | generic-dispatch | no_h | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 6 | asm/vector | 13,834.38 | 3,182.50 | 4.35× | 4.34× | 4.304–4.371× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.54× | 4.535–4.554× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 2 | asm/vector | 9,025.00 | 1,985.50 | 4.55× | 4.55× | 4.540–4.554× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.54× | 4.535–4.551× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 2 | asm/vector | 9,025.00 | 1,985.50 | 4.55× | 4.55× | 4.541–4.550× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.55× | 4.535–4.553× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.55× | 4.541–4.554× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.54× | 4.541–4.551× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 2 | asm/vector | 9,022.62 | 1,985.50 | 4.54× | 4.55× | 4.542–4.551× |
| I | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 2 | asm/vector | 9,020.25 | 1,985.50 | 4.54× | 4.54× | 4.539–4.547× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 8 | vector2/vector4 | 4,286.88 | 4,087.38 | 1.05× | 1.05× | 1.046–1.054× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 8 | vector2/vector4 | 4,286.88 | 4,087.38 | 1.05× | 1.05× | 1.046–1.054× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 8 | vector2/vector4 | 4,286.88 | 4,089.75 | 1.05× | 1.05× | 1.046–1.049× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 8 | vector2/vector4 | 4,286.88 | 4,089.75 | 1.05× | 1.05× | 1.046–1.049× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 8 | vector2/vector4 | 4,286.88 | 4,092.12 | 1.05× | 1.05× | 1.046–1.050× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 8 | vector2/vector4 | 4,286.88 | 4,092.12 | 1.05× | 1.05× | 1.047–1.049× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 8 | vector2/vector4 | 4,286.88 | 4,089.75 | 1.05× | 1.05× | 1.046–1.049× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 8 | vector2/vector4 | 4,286.88 | 4,092.12 | 1.05× | 1.05× | 1.046–1.049× |
| I | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | vector2/vector4 | 4,286.88 | 4,092.12 | 1.05× | 1.05× | 1.046–1.049× |
| I | generic-equal8-2x-vs-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 8 | vector2/vector4 | 4,089.75 | 3,841.56 | 1.06× | 1.06× | 1.064–1.067× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 8 | vector2/vector8 | 4,286.88 | 4,009.00 | 1.07× | 1.07× | 1.065–1.071× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 8 | vector2/vector8 | 4,286.88 | 4,009.00 | 1.07× | 1.07× | 1.067–1.072× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 8 | vector2/vector8 | 4,286.88 | 4,011.38 | 1.07× | 1.07× | 1.066–1.071× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 8 | vector2/vector8 | 4,286.88 | 4,011.38 | 1.07× | 1.07× | 1.065–1.071× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 8 | vector2/vector8 | 4,286.88 | 4,011.38 | 1.07× | 1.07× | 1.067–1.071× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 8 | vector2/vector8 | 4,286.88 | 4,011.38 | 1.07× | 1.07× | 1.066–1.072× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 8 | vector2/vector8 | 4,286.88 | 4,011.38 | 1.07× | 1.07× | 1.066–1.072× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 8 | vector2/vector8 | 4,286.88 | 4,009.00 | 1.07× | 1.07× | 1.067–1.071× |
| I | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | vector2/vector8 | 4,286.88 | 4,009.00 | 1.07× | 1.07× | 1.067–1.072× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 2 | asm/vector | 4,970.88 | 1,078.25 | 4.61× | 4.60× | 4.591–4.626× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 4 | asm/vector | 9,937.00 | 2,149.38 | 4.62× | 4.63× | 4.614–4.652× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 8 | asm/vector | 19,798.00 | 4,284.50 | 4.62× | 4.63× | 4.614–4.660× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 2 | asm/vector | 4,973.25 | 1,078.25 | 4.61× | 4.61× | 4.585–4.678× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 4 | asm/vector | 9,937.00 | 2,149.38 | 4.62× | 4.63× | 4.613–4.684× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 8 | asm/vector | 19,805.12 | 4,284.50 | 4.62× | 4.63× | 4.609–4.673× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 2 | asm/vector | 4,970.88 | 1,078.25 | 4.61× | 4.61× | 4.582–4.670× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 4 | asm/vector | 9,928.69 | 2,149.38 | 4.62× | 4.62× | 4.610–4.677× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 8 | asm/vector | 19,793.25 | 4,284.50 | 4.62× | 4.63× | 4.614–4.674× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 2 | asm/vector | 4,973.25 | 1,078.25 | 4.61× | 4.61× | 4.597–4.676× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 4 | asm/vector | 9,932.25 | 2,149.38 | 4.62× | 4.63× | 4.613–4.684× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 8 | asm/vector | 19,795.62 | 4,284.50 | 4.62× | 4.63× | 4.615–4.680× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 2 | asm/vector | 4,970.88 | 1,080.62 | 4.60× | 4.61× | 4.583–4.666× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 4 | asm/vector | 9,927.50 | 2,149.38 | 4.62× | 4.62× | 4.608–4.683× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 8 | asm/vector | 19,786.12 | 4,282.12 | 4.62× | 4.62× | 4.612–4.674× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 2 | asm/vector | 4,979.19 | 1,080.62 | 4.61× | 4.61× | 4.599–4.666× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 4 | asm/vector | 9,932.25 | 2,149.38 | 4.62× | 4.62× | 4.610–4.687× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 8 | asm/vector | 19,795.62 | 4,282.12 | 4.62× | 4.63× | 4.616–4.674× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 2 | asm/vector | 4,982.75 | 1,078.25 | 4.62× | 4.61× | 4.602–4.663× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 4 | asm/vector | 9,932.25 | 2,149.38 | 4.62× | 4.63× | 4.612–4.682× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 8 | asm/vector | 19,793.25 | 4,284.50 | 4.62× | 4.63× | 4.610–4.674× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 2 | asm/vector | 4,970.88 | 1,080.62 | 4.60× | 4.60× | 4.587–4.662× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 4 | asm/vector | 9,927.50 | 2,149.38 | 4.62× | 4.62× | 4.611–4.678× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 8 | asm/vector | 19,788.50 | 4,284.50 | 4.62× | 4.62× | 4.614–4.673× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 2 | asm/vector | 4,978.00 | 1,080.62 | 4.61× | 4.61× | 4.589–4.664× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 4 | asm/vector | 9,932.25 | 2,149.38 | 4.62× | 4.63× | 4.611–4.682× |
| I | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | asm/vector | 19,795.62 | 4,284.50 | 4.62× | 4.63× | 4.616–4.679× |
| I | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 2 | asm/vector | 4,581.38 | 1,030.75 | 4.44× | 4.45× | 4.429–4.483× |
| I | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 4 | asm/vector | 9,155.62 | 2,054.38 | 4.46× | 4.46× | 4.448–4.487× |
| I | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 8 | asm/vector | 18,339.75 | 4,092.12 | 4.48× | 4.46× | 4.447–4.498× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 4 | asm/vector | 9,927.50 | 2,054.38 | 4.83× | 4.84× | 4.816–4.887× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 8 | asm/vector | 19,798.00 | 4,104.00 | 4.82× | 4.83× | 4.813–5.680× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 4 | asm/vector | 9,929.88 | 2,054.38 | 4.83× | 4.84× | 4.814–4.903× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 8 | asm/vector | 19,811.06 | 4,106.38 | 4.82× | 4.84× | 4.813–5.695× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 4 | asm/vector | 9,929.88 | 2,052.00 | 4.84× | 4.84× | 4.816–4.937× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 8 | asm/vector | 19,812.25 | 4,101.62 | 4.83× | 4.84× | 4.811–4.899× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 4 | asm/vector | 9,920.38 | 2,049.62 | 4.84× | 4.85× | 4.815–4.928× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 8 | asm/vector | 19,786.12 | 4,099.25 | 4.83× | 4.84× | 4.803–4.897× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 4 | asm/vector | 9,927.50 | 2,049.62 | 4.84× | 4.84× | 4.814–4.926× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 8 | asm/vector | 19,795.62 | 4,101.62 | 4.83× | 4.84× | 4.808–4.904× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 4 | asm/vector | 9,925.12 | 2,049.62 | 4.84× | 4.85× | 4.818–4.930× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 8 | asm/vector | 19,788.50 | 4,099.25 | 4.83× | 4.83× | 4.805–4.900× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 4 | asm/vector | 9,922.75 | 2,047.25 | 4.85× | 4.85× | 4.816–4.929× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 8 | asm/vector | 19,783.75 | 4,096.88 | 4.83× | 4.84× | 4.809–4.897× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 4 | asm/vector | 9,925.12 | 2,049.62 | 4.84× | 4.85× | 4.821–4.934× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 8 | asm/vector | 19,786.12 | 4,099.25 | 4.83× | 4.83× | 4.814–4.899× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 4 | asm/vector | 9,920.38 | 2,044.88 | 4.85× | 4.86× | 4.821–4.938× |
| I | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | asm/vector | 19,786.12 | 4,094.50 | 4.83× | 4.84× | 4.802–4.903× |
| I | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 4 | asm/vector | 9,153.25 | 1,928.50 | 4.75× | 4.75× | 4.722–4.772× |
| I | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 8 | asm/vector | 18,286.31 | 3,845.12 | 4.76× | 4.75× | 4.735–4.785× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 8 | asm/vector | 19,707.75 | 4,011.38 | 4.91× | 4.92× | 4.903–4.983× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 8 | asm/vector | 19,710.12 | 4,011.38 | 4.91× | 4.92× | 4.906–4.918× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 8 | asm/vector | 19,710.12 | 4,011.38 | 4.91× | 4.92× | 4.905–4.919× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 8 | asm/vector | 19,705.38 | 4,011.38 | 4.91× | 4.92× | 4.905–4.918× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 8 | asm/vector | 19,713.69 | 4,013.75 | 4.91× | 4.92× | 4.908–4.971× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 8 | asm/vector | 19,710.12 | 4,011.38 | 4.91× | 4.92× | 4.910–4.919× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 8 | asm/vector | 19,707.75 | 4,011.38 | 4.91× | 4.92× | 4.906–4.921× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 8 | asm/vector | 19,710.12 | 4,011.38 | 4.91× | 4.92× | 4.909–4.921× |
| I | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 8 | asm/vector | 19,707.75 | 4,011.38 | 4.91× | 4.92× | 4.905–4.922× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-0-points-22-fnv64-721f67bfde76b8d5 | 1 | asm/vector | 4,683.50 | 1,315.75 | 3.56× | 3.56× | 3.552–3.568× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-1-points-20-fnv64-a829dbc4e5cacf27 | 1 | asm/vector | 4,685.88 | 1,313.38 | 3.57× | 3.56× | 3.561–3.568× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-2-points-18-fnv64-8e84af378ea39336 | 1 | asm/vector | 4,685.88 | 1,313.38 | 3.57× | 3.57× | 3.558–3.571× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-20-points-12-fnv64-c3be6a58c2fb267e | 1 | asm/vector | 4,683.50 | 1,313.38 | 3.57× | 3.56× | 3.552–3.570× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-4-points-16-fnv64-2e75b4533a4b96aa | 1 | asm/vector | 4,685.88 | 1,313.38 | 3.57× | 3.57× | 3.561–3.570× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-41-points-10-fnv64-ecb2e8516cb75ac2 | 1 | asm/vector | 4,685.88 | 1,313.38 | 3.57× | 3.57× | 3.560–3.571× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-62-points-10-fnv64-cda43e229b34f72a | 1 | asm/vector | 4,683.50 | 1,313.38 | 3.57× | 3.56× | 3.558–3.570× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-7-points-14-fnv64-9dd1f5edd53d33cf | 1 | asm/vector | 4,682.31 | 1,313.38 | 3.57× | 3.56× | 3.550–3.570× |
| I | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-75-points-8-fnv64-52a0a44bfce569f5 | 1 | asm/vector | 4,683.50 | 1,313.38 | 3.57× | 3.57× | 3.560–3.568× |
| I | generic-precomp | no_h | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-124-points-6-fnv64-25daad8dd58da9ac | 1 | asm/vector | 4,683.50 | 1,313.38 | 3.57× | 3.56× | 3.561–3.570× |
| I | gluing-codomain-fixed-N | projective-L | prepared-native-N | real-basis | 1 | asm/vector | 16,302.00 | 3,952.00 | 4.12× | 4.13× | 4.111–4.134× |
| I | gluing-codomain-fixed-N | projective-L | prepared-native-N | real-rescaled | 1 | asm/vector | 16,302.00 | 3,952.00 | 4.12× | 4.13× | 4.107–4.134× |
| I | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | real-basis | 2 | sqisign/vector | 7,267.50 | 6,348.38 | 1.14× | 1.14× | 1.141–1.146× |
| I | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | real-rescaled | 2 | sqisign/vector | 7,267.50 | 6,348.38 | 1.14× | 1.14× | 1.140–1.147× |
| I | gluing-eval-general | theta-standard | prepared-native-N-and-frame | real-basis | 2 | asm/vector | 49,457.00 | 11,378.62 | 4.35× | 4.35× | 4.337–4.355× |
| I | gluing-eval-general | theta-standard | prepared-native-N-and-frame | real-rescaled | 2 | asm/vector | 49,454.62 | 11,376.25 | 4.35× | 4.35× | 4.336–4.355× |
| I | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | real-basis | 2 | sqisign/vector | 12,291.81 | 11,371.50 | 1.08× | 1.08× | 1.078–1.086× |
| I | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | real-rescaled | 2 | sqisign/vector | 12,288.25 | 11,369.12 | 1.08× | 1.08× | 1.079–1.087× |
| I | gluing-eval-special | theta-standard | prepared-native-N-and-I | real-basis | 2 | asm/vector | 17,565.50 | 3,864.12 | 4.55× | 4.55× | 4.538–4.552× |
| I | gluing-eval-special | theta-standard | prepared-native-N-and-I | real-rescaled | 2 | asm/vector | 17,563.12 | 3,866.50 | 4.54× | 4.55× | 4.536–4.551× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 1 | asm/vector | 13,720.38 | 2,916.50 | 4.70× | 4.71× | 4.685–4.716× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 1 | asm/vector | 13,713.25 | 2,918.88 | 4.70× | 4.70× | 4.685–4.710× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 1 | asm/vector | 13,720.38 | 2,921.25 | 4.70× | 4.70× | 4.658–4.716× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 1 | asm/vector | 13,706.12 | 2,916.50 | 4.70× | 4.70× | 4.657–4.708× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 1 | asm/vector | 13,715.62 | 2,916.50 | 4.70× | 4.71× | 4.688–4.713× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 1 | asm/vector | 13,706.12 | 2,916.50 | 4.70× | 4.70× | 4.665–4.709× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 1 | asm/vector | 13,715.62 | 2,918.88 | 4.70× | 4.70× | 4.650–4.710× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 1 | asm/vector | 13,708.50 | 2,916.50 | 4.70× | 4.70× | 4.652–4.709× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 1 | asm/vector | 13,722.75 | 2,916.50 | 4.71× | 4.71× | 4.690–4.718× |
| III | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 1 | asm/vector | 13,718.00 | 2,918.88 | 4.70× | 4.71× | 4.662–4.708× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 24 | asm/vector | 145,830.94 | 25,077.62 | 5.82× | 5.68× | 5.647–5.996× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 22 | asm/vector | 130,508.62 | 23,557.62 | 5.54× | 5.53× | 5.493–5.851× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 14 | asm/vector | 83,006.25 | 15,145.38 | 5.48× | 5.48× | 5.450–5.791× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | asm/vector | 47,578.38 | 8,531.00 | 5.58× | 5.56× | 5.521–5.873× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 20 | asm/vector | 118,194.25 | 21,284.75 | 5.55× | 5.55× | 5.528–5.887× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 12 | asm/vector | 71,169.25 | 12,877.25 | 5.53× | 5.52× | 5.477–5.842× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 18 | asm/vector | 106,410.69 | 19,057.00 | 5.58× | 5.58× | 5.559–5.916× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 10 | asm/vector | 59,367.88 | 10,765.88 | 5.51× | 5.52× | 5.468–5.813× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 16 | asm/vector | 94,709.06 | 16,767.50 | 5.65× | 5.65× | 5.626–5.971× |
| III | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 16 | asm/vector | 94,692.44 | 16,755.62 | 5.65× | 5.65× | 5.612–5.979× |
| III | generic-dispatch | no_h | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 6 | asm/vector | 33,573.00 | 6,037.25 | 5.56× | 5.55× | 5.553–5.595× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 2 | asm/vector | 22,163.50 | 3,852.25 | 5.75× | 5.78× | 5.721–5.814× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 2 | asm/vector | 22,168.25 | 3,859.38 | 5.74× | 5.78× | 5.723–5.813× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 2 | asm/vector | 22,163.50 | 3,833.25 | 5.78× | 5.79× | 5.719–5.827× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 2 | asm/vector | 22,154.00 | 3,823.75 | 5.79× | 5.80× | 5.721–5.832× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 2 | asm/vector | 22,173.00 | 3,823.75 | 5.80× | 5.79× | 5.730–5.832× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 2 | asm/vector | 22,156.38 | 3,828.50 | 5.79× | 5.79× | 5.727–5.825× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 2 | asm/vector | 22,158.75 | 3,852.25 | 5.75× | 5.78× | 5.719–5.832× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 2 | asm/vector | 22,154.00 | 3,826.12 | 5.79× | 5.79× | 5.719–5.833× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 2 | asm/vector | 22,164.69 | 3,854.62 | 5.75× | 5.79× | 5.737–5.927× |
| III | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 2 | asm/vector | 22,154.00 | 3,821.38 | 5.80× | 5.80× | 5.724–5.832× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 8 | vector2/vector4 | 8,355.25 | 8,067.88 | 1.04× | 1.04× | 1.031–1.042× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 8 | vector2/vector4 | 8,352.88 | 8,058.38 | 1.04× | 1.04× | 1.032–1.042× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 8 | vector2/vector4 | 8,350.50 | 8,039.38 | 1.04× | 1.04× | 1.031–1.043× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | vector2/vector4 | 8,357.62 | 8,046.50 | 1.04× | 1.04× | 1.030–1.047× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 8 | vector2/vector4 | 8,355.25 | 8,058.38 | 1.04× | 1.04× | 1.031–1.046× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 8 | vector2/vector4 | 8,352.88 | 8,037.00 | 1.04× | 1.04× | 1.032–1.047× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 8 | vector2/vector4 | 8,352.88 | 8,053.62 | 1.04× | 1.04× | 1.030–1.043× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 8 | vector2/vector4 | 8,358.81 | 8,045.31 | 1.04× | 1.04× | 1.031–1.049× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 8 | vector2/vector4 | 8,357.62 | 8,060.75 | 1.04× | 1.04× | 1.032–1.043× |
| III | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 8 | vector2/vector4 | 8,367.12 | 8,044.12 | 1.04× | 1.04× | 1.031–1.048× |
| III | generic-equal8-2x-vs-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 8 | vector2/vector4 | 7,778.12 | 7,478.88 | 1.04× | 1.04× | 1.037–1.044× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 8 | vector2/vector8 | 8,333.88 | 7,782.88 | 1.07× | 1.07× | 1.067–1.075× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 8 | vector2/vector8 | 8,324.38 | 7,773.38 | 1.07× | 1.07× | 1.060–1.076× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 8 | vector2/vector8 | 8,331.50 | 7,778.12 | 1.07× | 1.07× | 1.061–1.076× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | vector2/vector8 | 8,333.88 | 7,768.62 | 1.07× | 1.07× | 1.066–1.076× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 8 | vector2/vector8 | 8,319.62 | 7,773.38 | 1.07× | 1.07× | 1.060–1.075× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 8 | vector2/vector8 | 8,336.25 | 7,778.12 | 1.07× | 1.07× | 1.069–1.075× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 8 | vector2/vector8 | 8,336.25 | 7,768.62 | 1.07× | 1.07× | 1.065–1.076× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 8 | vector2/vector8 | 8,341.00 | 7,792.38 | 1.07× | 1.07× | 1.069–1.075× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 8 | vector2/vector8 | 8,336.25 | 7,773.38 | 1.07× | 1.07× | 1.065–1.075× |
| III | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 8 | vector2/vector8 | 8,333.88 | 7,766.25 | 1.07× | 1.07× | 1.069–1.076× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 2 | asm/vector | 11,770.50 | 2,139.88 | 5.50× | 5.58× | 5.469–5.765× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 4 | asm/vector | 23,567.12 | 4,251.25 | 5.54× | 5.64× | 5.523–5.839× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 8 | asm/vector | 47,162.75 | 8,485.88 | 5.56× | 5.63× | 5.525–5.762× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 2 | asm/vector | 11,768.12 | 2,144.62 | 5.49× | 5.51× | 5.473–5.672× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 4 | asm/vector | 23,562.38 | 4,260.75 | 5.53× | 5.55× | 5.508–5.773× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 8 | asm/vector | 47,112.88 | 8,500.12 | 5.54× | 5.57× | 5.529–5.644× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 2 | asm/vector | 11,772.88 | 2,139.88 | 5.50× | 5.58× | 5.477–5.652× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 4 | asm/vector | 23,552.88 | 4,245.31 | 5.55× | 5.60× | 5.504–5.794× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 8 | asm/vector | 47,122.38 | 8,445.50 | 5.58× | 5.64× | 5.534–5.785× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 2 | asm/vector | 11,765.75 | 2,132.75 | 5.52× | 5.61× | 5.482–5.737× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 4 | asm/vector | 23,545.75 | 4,244.12 | 5.55× | 5.65× | 5.504–5.765× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | asm/vector | 47,092.69 | 8,445.50 | 5.58× | 5.67× | 5.522–5.753× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 2 | asm/vector | 11,772.88 | 2,142.25 | 5.50× | 5.52× | 5.477–5.653× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 4 | asm/vector | 23,560.00 | 4,258.38 | 5.53× | 5.56× | 5.501–5.714× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 8 | asm/vector | 47,128.31 | 8,493.00 | 5.55× | 5.60× | 5.515–5.726× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 2 | asm/vector | 11,770.50 | 2,135.12 | 5.51× | 5.58× | 5.470–5.776× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 4 | asm/vector | 23,557.62 | 4,237.00 | 5.56× | 5.65× | 5.518–5.827× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 8 | asm/vector | 47,105.75 | 8,452.62 | 5.57× | 5.66× | 5.533–5.874× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 2 | asm/vector | 11,772.88 | 2,142.25 | 5.50× | 5.52× | 5.476–5.820× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 4 | asm/vector | 23,564.75 | 4,256.00 | 5.54× | 5.61× | 5.517–5.755× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 8 | asm/vector | 47,139.00 | 8,481.12 | 5.56× | 5.65× | 5.528–5.749× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 2 | asm/vector | 11,770.50 | 2,142.25 | 5.49× | 5.58× | 5.475–5.680× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 4 | asm/vector | 23,552.88 | 4,253.62 | 5.54× | 5.64× | 5.505–5.802× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 8 | asm/vector | 47,104.56 | 8,474.00 | 5.56× | 5.66× | 5.523–5.749× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 2 | asm/vector | 11,770.50 | 2,144.62 | 5.49× | 5.52× | 5.473–5.643× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 4 | asm/vector | 23,548.12 | 4,253.62 | 5.54× | 5.59× | 5.514–5.707× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 8 | asm/vector | 47,160.38 | 8,497.75 | 5.55× | 5.61× | 5.531–5.774× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 2 | asm/vector | 11,768.12 | 2,139.88 | 5.50× | 5.52× | 5.474–5.662× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 4 | asm/vector | 23,548.12 | 4,260.75 | 5.53× | 5.57× | 5.500–5.731× |
| III | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 8 | asm/vector | 47,101.00 | 8,493.00 | 5.55× | 5.60× | 5.532–5.795× |
| III | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 2 | asm/vector | 11,105.50 | 1,983.12 | 5.60× | 5.61× | 5.251–5.694× |
| III | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 4 | asm/vector | 22,184.88 | 3,914.00 | 5.67× | 5.68× | 5.262–5.721× |
| III | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 8 | asm/vector | 44,384.00 | 7,858.88 | 5.65× | 5.67× | 5.294–5.713× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 4 | asm/vector | 23,611.06 | 4,063.62 | 5.81× | 5.82× | 5.792–5.870× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 8 | asm/vector | 47,276.75 | 8,096.38 | 5.84× | 5.85× | 5.807–5.901× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 4 | asm/vector | 23,595.62 | 4,066.00 | 5.80× | 5.81× | 5.793–5.831× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 8 | asm/vector | 47,181.75 | 8,094.00 | 5.83× | 5.84× | 5.804–5.897× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 4 | asm/vector | 23,655.00 | 4,056.50 | 5.83× | 5.85× | 5.784–5.909× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 8 | asm/vector | 47,476.25 | 8,072.62 | 5.88× | 5.88× | 5.824–5.917× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 4 | asm/vector | 23,707.25 | 4,063.62 | 5.83× | 5.84× | 5.809–5.869× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | asm/vector | 47,500.00 | 8,084.50 | 5.88× | 5.87× | 5.815–5.907× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 4 | asm/vector | 23,605.12 | 4,066.00 | 5.81× | 5.82× | 5.794–5.842× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 8 | asm/vector | 47,234.00 | 8,077.38 | 5.85× | 5.86× | 5.802–5.899× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 4 | asm/vector | 23,707.25 | 4,058.88 | 5.84× | 5.85× | 5.793–5.923× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 8 | asm/vector | 47,496.44 | 8,077.38 | 5.88× | 5.88× | 5.842–5.905× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 4 | asm/vector | 23,617.00 | 4,061.25 | 5.82× | 5.84× | 5.785–5.871× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 8 | asm/vector | 47,357.50 | 8,075.00 | 5.86× | 5.87× | 5.825–5.898× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 4 | asm/vector | 23,709.62 | 4,063.62 | 5.83× | 5.83× | 5.787–5.864× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 8 | asm/vector | 47,507.12 | 8,079.75 | 5.88× | 5.88× | 5.843–5.911× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 4 | asm/vector | 23,652.62 | 4,066.00 | 5.82× | 5.84× | 5.785–5.879× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 8 | asm/vector | 47,370.56 | 8,083.31 | 5.86× | 5.87× | 5.816–5.916× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 4 | asm/vector | 23,701.31 | 4,066.00 | 5.83× | 5.83× | 5.790–5.871× |
| III | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 8 | asm/vector | 47,489.31 | 8,077.38 | 5.88× | 5.88× | 5.852–5.923× |
| III | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 4 | asm/vector | 22,313.12 | 3,752.50 | 5.95× | 5.94× | 5.921–6.088× |
| III | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 8 | asm/vector | 44,482.56 | 7,488.38 | 5.94× | 5.94× | 5.909–6.115× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 8 | asm/vector | 48,452.38 | 7,700.94 | 6.29× | 6.21× | 6.176–6.365× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 8 | asm/vector | 48,441.69 | 7,697.38 | 6.29× | 6.22× | 6.160–6.337× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 8 | asm/vector | 48,311.06 | 7,704.50 | 6.27× | 6.20× | 6.187–6.333× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 8 | asm/vector | 48,459.50 | 7,697.38 | 6.30× | 6.22× | 6.159–6.334× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 8 | asm/vector | 48,383.50 | 7,699.75 | 6.28× | 6.21× | 6.189–6.330× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 8 | asm/vector | 48,425.06 | 7,695.00 | 6.29× | 6.22× | 6.176–6.344× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 8 | asm/vector | 48,578.25 | 7,695.00 | 6.31× | 6.24× | 6.184–6.347× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 8 | asm/vector | 48,245.75 | 7,711.62 | 6.26× | 6.21× | 6.179–6.383× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 8 | asm/vector | 48,448.81 | 7,704.50 | 6.29× | 6.21× | 6.173–6.352× |
| III | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 8 | asm/vector | 48,480.88 | 7,692.62 | 6.30× | 6.22× | 6.189–6.364× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-0-points-24-fnv64-dad3fc0bfb54f5bc | 1 | asm/vector | 11,718.25 | 2,461.69 | 4.76× | 4.77× | 4.724–4.899× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-1-points-22-fnv64-d67f26acbfcff774 | 1 | asm/vector | 11,718.25 | 2,465.25 | 4.75× | 4.75× | 4.718–4.885× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-12-points-14-fnv64-24bb313c566f4935 | 1 | asm/vector | 11,705.19 | 2,460.50 | 4.76× | 4.76× | 4.719–4.887× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-122-points-8-fnv64-90826dff21659e2c | 1 | asm/vector | 11,689.75 | 2,462.88 | 4.75× | 4.74× | 4.715–4.894× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-2-points-20-fnv64-511089bda5a7db4c | 1 | asm/vector | 11,720.62 | 2,460.50 | 4.76× | 4.78× | 4.728–4.893× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-33-points-12-fnv64-05f2832776a63bea | 1 | asm/vector | 11,705.19 | 2,462.88 | 4.75× | 4.75× | 4.718–4.902× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-4-points-18-fnv64-33d9ddec00d22a85 | 1 | asm/vector | 11,702.81 | 2,465.25 | 4.75× | 4.74× | 4.719–4.871× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-67-points-10-fnv64-ac42e782a629b6e0 | 1 | asm/vector | 11,694.50 | 2,465.25 | 4.74× | 4.75× | 4.721–4.890× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-7-points-16-fnv64-66c7d922a88641c1 | 1 | asm/vector | 11,711.12 | 2,462.88 | 4.76× | 4.75× | 4.724–4.891× |
| III | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-94-points-16-fnv64-7562d20b5e55e640 | 1 | asm/vector | 11,689.75 | 2,462.88 | 4.75× | 4.74× | 4.716–4.872× |
| III | generic-precomp | no_h | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-188-points-6-fnv64-332fa3abddc19a71 | 1 | asm/vector | 11,687.38 | 2,460.50 | 4.75× | 4.75× | 4.720–4.892× |
| III | gluing-codomain-fixed-N | projective-L | prepared-native-N | real-basis | 1 | asm/vector | 40,581.62 | 7,875.50 | 5.15× | 5.15× | 5.149–5.155× |
| III | gluing-codomain-fixed-N | projective-L | prepared-native-N | real-rescaled | 1 | asm/vector | 40,586.38 | 7,873.12 | 5.16× | 5.16× | 5.148–5.171× |
| III | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | real-basis | 2 | sqisign/vector | 14,081.38 | 12,848.75 | 1.10× | 1.10× | 1.092–1.099× |
| III | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | real-rescaled | 2 | sqisign/vector | 14,079.00 | 12,851.12 | 1.10× | 1.10× | 1.092–1.100× |
| III | gluing-eval-general | theta-standard | prepared-native-N-and-frame | real-basis | 2 | asm/vector | 123,285.06 | 22,139.75 | 5.57× | 5.56× | 5.564–5.573× |
| III | gluing-eval-general | theta-standard | prepared-native-N-and-frame | real-rescaled | 2 | asm/vector | 123,253.00 | 22,144.50 | 5.57× | 5.56× | 5.561–5.570× |
| III | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | real-basis | 2 | sqisign/vector | 23,446.00 | 22,132.62 | 1.06× | 1.06× | 1.058–1.061× |
| III | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | real-rescaled | 2 | sqisign/vector | 23,443.62 | 22,135.00 | 1.06× | 1.06× | 1.058–1.060× |
| III | gluing-eval-special | theta-standard | prepared-native-N-and-I | real-basis | 2 | asm/vector | 43,529.00 | 7,839.88 | 5.55× | 5.56× | 5.534–5.585× |
| III | gluing-eval-special | theta-standard | prepared-native-N-and-I | real-rescaled | 2 | asm/vector | 43,526.62 | 7,839.88 | 5.55× | 5.56× | 5.535–5.585× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 1 | asm/vector | 23,039.88 | 5,771.25 | 3.99× | 3.99× | 3.981–3.998× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 1 | asm/vector | 23,031.56 | 5,773.62 | 3.99× | 3.99× | 3.967–3.995× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 1 | asm/vector | 23,020.88 | 5,773.62 | 3.99× | 3.99× | 3.964–3.995× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 1 | asm/vector | 23,025.62 | 5,773.62 | 3.99× | 3.99× | 3.963–3.996× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 1 | asm/vector | 23,030.38 | 5,776.00 | 3.99× | 3.99× | 3.963–3.997× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 1 | asm/vector | 23,026.81 | 5,773.62 | 3.99× | 3.99× | 3.964–3.994× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 1 | asm/vector | 23,039.88 | 5,776.00 | 3.99× | 3.99× | 3.964–3.995× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 1 | asm/vector | 23,023.25 | 5,776.00 | 3.99× | 3.99× | 3.964–3.997× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 1 | asm/vector | 23,025.62 | 5,776.00 | 3.99× | 3.99× | 3.966–3.994× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 1 | asm/vector | 23,013.75 | 5,773.62 | 3.99× | 3.99× | 3.962–3.994× |
| V | generic-codomain | hadamard | direct | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 1 | asm/vector | 23,020.88 | 5,773.62 | 3.99× | 3.99× | 3.962–3.997× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 26 | asm/vector | 257,744.50 | 51,290.50 | 5.03× | 5.02× | 5.019–5.041× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 24 | asm/vector | 238,008.25 | 46,970.38 | 5.07× | 5.06× | 5.060–5.080× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 10 | asm/vector | 99,066.00 | 20,256.38 | 4.89× | 4.89× | 4.861–4.910× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 16 | asm/vector | 158,531.25 | 31,478.25 | 5.04× | 5.04× | 5.029–5.049× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 14 | asm/vector | 138,738.00 | 28,419.25 | 4.88× | 4.88× | 4.875–4.893× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | asm/vector | 79,251.38 | 16,014.62 | 4.95× | 4.95× | 4.925–4.962× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 22 | asm/vector | 218,191.25 | 44,013.50 | 4.96× | 4.96× | 4.950–5.074× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 14 | asm/vector | 138,701.19 | 28,416.88 | 4.88× | 4.88× | 4.876–4.892× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 20 | asm/vector | 198,345.75 | 39,674.38 | 5.00× | 5.00× | 4.989–5.166× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 12 | asm/vector | 118,880.62 | 24,125.25 | 4.93× | 4.93× | 4.924–4.936× |
| V | generic-dispatch | hadamard | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 18 | asm/vector | 178,357.75 | 35,788.88 | 4.98× | 4.98× | 4.974–4.993× |
| V | generic-dispatch | no_h | reset-excluded | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 6 | asm/vector | 55,838.62 | 12,000.88 | 4.65× | 4.65× | 4.642–4.671× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 2 | asm/vector | 37,171.12 | 7,369.62 | 5.04× | 5.04× | 5.011–5.050× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 2 | asm/vector | 37,166.38 | 7,367.25 | 5.04× | 5.04× | 5.031–5.055× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 2 | asm/vector | 37,166.38 | 7,369.62 | 5.04× | 5.04× | 5.039–5.053× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 2 | asm/vector | 37,159.25 | 7,367.25 | 5.04× | 5.04× | 5.040–5.054× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 2 | asm/vector | 37,166.38 | 7,367.25 | 5.04× | 5.04× | 5.041–5.055× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 2 | asm/vector | 37,168.75 | 7,367.25 | 5.05× | 5.04× | 5.041–5.052× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 2 | asm/vector | 37,178.25 | 7,367.25 | 5.05× | 5.05× | 5.039–5.052× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 2 | asm/vector | 37,168.75 | 7,369.62 | 5.04× | 5.04× | 5.039–5.052× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 2 | asm/vector | 37,166.38 | 7,367.25 | 5.04× | 5.04× | 5.039–5.051× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 2 | asm/vector | 37,159.25 | 7,367.25 | 5.04× | 5.04× | 5.040–5.050× |
| V | generic-double | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 2 | asm/vector | 37,161.62 | 7,367.25 | 5.04× | 5.04× | 5.041–5.054× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 8 | vector2/vector4 | 17,788.75 | 15,888.75 | 1.12× | 1.12× | 1.118–1.122× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 8 | vector2/vector4 | 17,784.00 | 15,895.88 | 1.12× | 1.12× | 1.116–1.120× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 8 | vector2/vector4 | 17,786.38 | 15,891.12 | 1.12× | 1.12× | 1.118–1.120× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 8 | vector2/vector4 | 17,798.25 | 15,891.12 | 1.12× | 1.12× | 1.118–1.121× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 8 | vector2/vector4 | 17,798.25 | 15,891.12 | 1.12× | 1.12× | 1.118–1.120× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | vector2/vector4 | 17,793.50 | 15,888.75 | 1.12× | 1.12× | 1.117–1.122× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 8 | vector2/vector4 | 17,791.12 | 15,894.69 | 1.12× | 1.12× | 1.119–1.121× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 8 | vector2/vector4 | 17,793.50 | 15,888.75 | 1.12× | 1.12× | 1.118–1.122× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 8 | vector2/vector4 | 17,784.00 | 15,888.75 | 1.12× | 1.12× | 1.117–1.122× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 8 | vector2/vector4 | 17,793.50 | 15,891.12 | 1.12× | 1.12× | 1.117–1.121× |
| V | generic-equal8-2x-vs-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 8 | vector2/vector4 | 17,786.38 | 15,888.75 | 1.12× | 1.12× | 1.118–1.122× |
| V | generic-equal8-2x-vs-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 8 | vector2/vector4 | 17,021.62 | 15,601.38 | 1.09× | 1.09× | 1.086–1.093× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 8 | vector2/vector8 | 17,791.12 | 15,463.62 | 1.15× | 1.15× | 1.148–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 8 | vector2/vector8 | 17,800.62 | 15,458.88 | 1.15× | 1.15× | 1.149–1.152× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 8 | vector2/vector8 | 17,803.00 | 15,461.25 | 1.15× | 1.15× | 1.149–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 8 | vector2/vector8 | 17,791.12 | 15,455.31 | 1.15× | 1.15× | 1.149–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 8 | vector2/vector8 | 17,805.38 | 15,458.88 | 1.15× | 1.15× | 1.150–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | vector2/vector8 | 17,805.38 | 15,461.25 | 1.15× | 1.15× | 1.150–1.152× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 8 | vector2/vector8 | 17,803.00 | 15,463.62 | 1.15× | 1.15× | 1.149–1.152× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 8 | vector2/vector8 | 17,798.25 | 15,458.88 | 1.15× | 1.15× | 1.149–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 8 | vector2/vector8 | 17,803.00 | 15,461.25 | 1.15× | 1.15× | 1.149–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 8 | vector2/vector8 | 17,798.25 | 15,456.50 | 1.15× | 1.15× | 1.149–1.153× |
| V | generic-equal8-2x-vs-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 8 | vector2/vector8 | 17,795.88 | 15,458.88 | 1.15× | 1.15× | 1.149–1.152× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 2 | asm/vector | 19,859.75 | 4,481.62 | 4.43× | 4.44× | 4.429–4.441× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 4 | asm/vector | 39,655.38 | 8,913.38 | 4.45× | 4.45× | 4.424–4.458× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 8 | asm/vector | 79,344.00 | 17,845.75 | 4.45× | 4.45× | 4.418–4.452× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 2 | asm/vector | 19,857.38 | 4,448.38 | 4.46× | 4.46× | 4.428–4.479× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 4 | asm/vector | 39,657.75 | 8,911.00 | 4.45× | 4.45× | 4.420–4.459× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 8 | asm/vector | 79,313.12 | 17,843.38 | 4.44× | 4.45× | 4.416–4.451× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 2 | asm/vector | 19,859.75 | 4,448.38 | 4.46× | 4.46× | 4.459–4.479× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 4 | asm/vector | 39,660.12 | 8,911.00 | 4.45× | 4.45× | 4.442–4.456× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 8 | asm/vector | 79,307.19 | 17,838.62 | 4.45× | 4.45× | 4.440–4.457× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 2 | asm/vector | 19,857.38 | 4,448.38 | 4.46× | 4.46× | 4.429–4.481× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 4 | asm/vector | 39,653.00 | 8,913.38 | 4.45× | 4.45× | 4.431–4.461× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 8 | asm/vector | 79,319.06 | 17,843.38 | 4.45× | 4.45× | 4.419–4.451× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 2 | asm/vector | 19,864.50 | 4,448.38 | 4.47× | 4.46× | 4.458–4.477× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 4 | asm/vector | 39,658.94 | 8,913.38 | 4.45× | 4.45× | 4.445–4.459× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 8 | asm/vector | 79,304.81 | 17,841.00 | 4.45× | 4.45× | 4.440–4.454× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 2 | asm/vector | 19,855.00 | 4,448.38 | 4.46× | 4.46× | 4.458–4.481× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 4 | asm/vector | 39,656.56 | 8,913.38 | 4.45× | 4.45× | 4.441–4.459× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | asm/vector | 79,330.94 | 17,836.25 | 4.45× | 4.45× | 4.439–4.455× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 2 | asm/vector | 19,866.88 | 4,450.75 | 4.46× | 4.46× | 4.430–4.481× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 4 | asm/vector | 39,662.50 | 8,918.12 | 4.45× | 4.45× | 4.420–4.458× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 8 | asm/vector | 79,341.62 | 17,852.88 | 4.44× | 4.45× | 4.427–4.452× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 2 | asm/vector | 19,847.88 | 4,448.38 | 4.46× | 4.46× | 4.438–4.479× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 4 | asm/vector | 39,658.94 | 8,915.75 | 4.45× | 4.45× | 4.425–4.458× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 8 | asm/vector | 79,292.94 | 17,845.75 | 4.44× | 4.45× | 4.420–4.451× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 2 | asm/vector | 19,864.50 | 4,448.38 | 4.47× | 4.46× | 4.439–4.480× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 4 | asm/vector | 39,655.38 | 8,913.38 | 4.45× | 4.45× | 4.424–4.459× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 8 | asm/vector | 79,315.50 | 17,843.38 | 4.45× | 4.45× | 4.421–4.457× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 2 | asm/vector | 19,852.62 | 4,450.75 | 4.46× | 4.46× | 4.433–4.476× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 4 | asm/vector | 39,650.62 | 8,913.38 | 4.45× | 4.45× | 4.425–4.458× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 8 | asm/vector | 79,296.50 | 17,845.75 | 4.44× | 4.45× | 4.418–4.451× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 2 | asm/vector | 19,859.75 | 4,450.75 | 4.46× | 4.46× | 4.430–4.474× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 4 | asm/vector | 39,657.75 | 8,915.75 | 4.45× | 4.45× | 4.423–4.458× |
| V | generic-eval-2x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 8 | asm/vector | 79,296.50 | 17,850.50 | 4.44× | 4.45× | 4.421–4.451× |
| V | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 2 | asm/vector | 18,608.12 | 4,251.25 | 4.38× | 4.38× | 4.310–4.392× |
| V | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 4 | asm/vector | 37,202.00 | 8,521.50 | 4.37× | 4.37× | 4.356–4.378× |
| V | generic-eval-2x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 8 | asm/vector | 74,381.44 | 17,031.12 | 4.37× | 4.37× | 4.348–4.380× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 4 | asm/vector | 39,667.25 | 7,988.31 | 4.97× | 4.97× | 4.955–4.988× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 8 | asm/vector | 79,313.12 | 15,931.50 | 4.98× | 4.99× | 4.961–4.996× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 4 | asm/vector | 39,667.25 | 7,984.75 | 4.97× | 4.98× | 4.957–5.006× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 8 | asm/vector | 79,336.88 | 15,941.00 | 4.98× | 4.98× | 4.959–4.999× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 4 | asm/vector | 39,664.88 | 7,980.00 | 4.97× | 4.99× | 4.957–5.002× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 8 | asm/vector | 79,339.25 | 15,945.75 | 4.98× | 4.98× | 4.961–4.998× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 4 | asm/vector | 39,657.75 | 7,953.88 | 4.99× | 4.99× | 4.957–5.001× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 8 | asm/vector | 79,321.44 | 15,912.50 | 4.98× | 4.98× | 4.962–4.997× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 4 | asm/vector | 39,660.12 | 7,975.25 | 4.97× | 4.99× | 4.958–5.000× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 8 | asm/vector | 79,414.06 | 15,950.50 | 4.98× | 4.98× | 4.960–4.998× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 4 | asm/vector | 39,662.50 | 7,977.62 | 4.97× | 4.99× | 4.955–5.004× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | asm/vector | 79,351.12 | 15,931.50 | 4.98× | 4.98× | 4.961–5.000× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 4 | asm/vector | 39,669.62 | 7,963.38 | 4.98× | 4.99× | 4.953–5.001× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 8 | asm/vector | 79,340.44 | 15,919.62 | 4.98× | 4.99× | 4.960–5.002× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 4 | asm/vector | 39,660.12 | 7,949.12 | 4.99× | 4.99× | 4.956–5.002× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 8 | asm/vector | 79,329.75 | 15,917.25 | 4.98× | 4.99× | 4.965–4.999× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 4 | asm/vector | 39,669.62 | 7,977.62 | 4.97× | 4.99× | 4.958–4.999× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 8 | asm/vector | 79,347.56 | 15,913.69 | 4.99× | 4.99× | 4.962–5.011× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 4 | asm/vector | 39,653.00 | 7,977.62 | 4.97× | 4.99× | 4.954–5.003× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 8 | asm/vector | 79,308.38 | 15,943.38 | 4.97× | 4.98× | 4.958–4.998× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 4 | asm/vector | 39,660.12 | 7,975.25 | 4.97× | 4.99× | 4.956–4.999× |
| V | generic-eval-4x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 8 | asm/vector | 79,373.69 | 15,931.50 | 4.98× | 4.99× | 4.961–4.997× |
| V | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 4 | asm/vector | 37,234.06 | 7,806.62 | 4.77× | 4.77× | 4.760–4.784× |
| V | generic-eval-4x | no_h | prepared | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 8 | asm/vector | 74,401.62 | 15,618.00 | 4.76× | 4.76× | 4.750–4.786× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 8 | asm/vector | 78,706.31 | 15,468.38 | 5.09× | 5.08× | 5.082–5.096× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 8 | asm/vector | 78,684.94 | 15,466.00 | 5.09× | 5.08× | 5.080–5.096× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 8 | asm/vector | 78,681.38 | 15,463.62 | 5.09× | 5.08× | 5.064–5.097× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 8 | asm/vector | 78,708.69 | 15,463.62 | 5.09× | 5.08× | 5.072–5.093× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 8 | asm/vector | 78,712.25 | 15,466.00 | 5.09× | 5.08× | 5.079–5.095× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 8 | asm/vector | 78,726.50 | 15,468.38 | 5.09× | 5.09× | 5.085–5.098× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 8 | asm/vector | 78,745.50 | 15,467.19 | 5.09× | 5.09× | 5.083–5.108× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 8 | asm/vector | 78,712.25 | 15,466.00 | 5.09× | 5.08× | 5.080–5.100× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 8 | asm/vector | 78,721.75 | 15,466.00 | 5.09× | 5.08× | 5.080–5.096× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 8 | asm/vector | 78,702.75 | 15,463.62 | 5.09× | 5.08× | 5.072–5.096× |
| V | generic-eval-8x | hadamard | prepared | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 8 | asm/vector | 78,702.75 | 15,466.00 | 5.09× | 5.08× | 5.074–5.099× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-0-points-26-fnv64-3bc0cd7d8e07385f | 1 | asm/vector | 19,826.50 | 4,814.12 | 4.12× | 4.12× | 4.047–4.159× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-1-points-24-fnv64-4c7ab71c285e961b | 1 | asm/vector | 19,812.25 | 4,815.31 | 4.11× | 4.12× | 4.044–4.171× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-108-points-10-fnv64-d480237cbc5e9dc0 | 1 | asm/vector | 19,831.25 | 4,799.88 | 4.13× | 4.15× | 4.053–4.185× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-12-points-16-fnv64-62a3bb9635e0786d | 1 | asm/vector | 19,805.12 | 4,802.25 | 4.12× | 4.13× | 4.047–4.185× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-126-points-14-fnv64-67faa372f8fc8251 | 1 | asm/vector | 19,831.25 | 4,769.00 | 4.16× | 4.16× | 4.048–4.185× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-163-points-8-fnv64-7ceeacf315e83a73 | 1 | asm/vector | 19,836.00 | 4,797.50 | 4.13× | 4.15× | 4.051–4.184× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-2-points-22-fnv64-7e10dbc3c8f65eef | 1 | asm/vector | 19,817.00 | 4,807.00 | 4.12× | 4.12× | 4.047–4.171× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-33-points-14-fnv64-547c6342ea7ff74a | 1 | asm/vector | 19,824.12 | 4,802.25 | 4.13× | 4.13× | 4.054–4.185× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-4-points-20-fnv64-1edd3541e9fc33f4 | 1 | asm/vector | 19,812.25 | 4,807.00 | 4.12× | 4.13× | 4.046–4.170× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-67-points-12-fnv64-98440b398cea3160 | 1 | asm/vector | 19,819.38 | 4,802.25 | 4.13× | 4.13× | 4.057–4.184× |
| V | generic-precomp | hadamard | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-7-points-18-fnv64-87174b468aed08ab | 1 | asm/vector | 19,809.88 | 4,802.25 | 4.13× | 4.14× | 4.051–4.169× |
| V | generic-precomp | no_h | prepared-null | seed-poke-hd-fair-generic-v1-zero48-round-252-points-6-fnv64-47893a399f3766bf | 1 | asm/vector | 19,831.25 | 4,807.00 | 4.13× | 4.13× | 4.072–4.185× |
| V | gluing-codomain-fixed-N | projective-L | prepared-native-N | seed-poke-hd-fair-gluing-v1 | 1 | asm/vector | 68,842.94 | 14,178.75 | 4.86× | 4.87× | 4.841–4.874× |
| V | gluing-codomain-fixed-N | projective-L | prepared-native-N | seed-poke-hd-fair-gluing-v1-rescaled | 1 | asm/vector | 68,867.88 | 14,200.12 | 4.85× | 4.87× | 4.839–4.874× |
| V | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | seed-poke-hd-fair-gluing-v1 | 2 | sqisign/vector | 25,488.50 | 22,657.50 | 1.12× | 1.13× | 1.123–1.128× |
| V | gluing-eval-core-sqisign | theta-standard | U-V-W+N+J;packed-input | seed-poke-hd-fair-gluing-v1-rescaled | 2 | sqisign/vector | 25,505.12 | 22,659.88 | 1.13× | 1.13× | 1.124–1.128× |
| V | gluing-eval-general | theta-standard | prepared-native-N-and-frame | seed-poke-hd-fair-gluing-v1 | 2 | asm/vector | 210,134.06 | 39,337.12 | 5.34× | 5.34× | 5.333–5.352× |
| V | gluing-eval-general | theta-standard | prepared-native-N-and-frame | seed-poke-hd-fair-gluing-v1-rescaled | 2 | asm/vector | 210,094.88 | 39,330.00 | 5.34× | 5.34× | 5.330–5.354× |
| V | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | seed-poke-hd-fair-gluing-v1 | 2 | sqisign/vector | 42,187.12 | 39,320.50 | 1.07× | 1.07× | 1.071–1.074× |
| V | gluing-eval-general-sqisign | theta-standard | prepared-native-N-and-frame | seed-poke-hd-fair-gluing-v1-rescaled | 2 | sqisign/vector | 42,191.88 | 39,311.00 | 1.07× | 1.07× | 1.071–1.074× |
| V | gluing-eval-special | theta-standard | prepared-native-N-and-I | seed-poke-hd-fair-gluing-v1 | 2 | asm/vector | 74,094.06 | 14,147.88 | 5.24× | 5.25× | 5.231–5.246× |
| V | gluing-eval-special | theta-standard | prepared-native-N-and-I | seed-poke-hd-fair-gluing-v1-rescaled | 2 | asm/vector | 74,096.44 | 14,147.88 | 5.24× | 5.25× | 5.231–5.251× |

### 其他 HD 原有边界

以下保留 prepared algebraic/cached 接口的原计时边界；新增真实输入、直接 codomain 和完整 dispatch 的结果列在上节。原 generic 采用十个进程，每次 101 基础重复；precomp/splitting/codomain 为 25,856 次。汇总取十个打印均值的中位数（两位小数），各入口除数和初始化步骤见原始日志与源码。

| 类别 | 等级 | A ticks | B ticks | A/B |
| --- | --- | --- | --- | --- |
| generic | I | 1,674.02 | 1,723.35 | 0.97× |
| generic | III | 3,360.31 | 3,046.81 | 1.10× |
| generic | V | 6,312.39 | 6,092.61 | 1.04× |
| addcomponents | I | 4,984.53 | 4,890.12 | 1.02× |
| addcomponents | III | 9,040.44 | 9,016.09 | 1.00× |
| addcomponents | V | 16,374.44 | 16,879.42 | 0.97× |

| 等级 | 原 HD 接口/字段 | 十批次中位数 ticks | 十轮极差 |
| --- | --- | --- | --- |
| I | generic_step/eval_scalar_point | 2,482.89 | 6.277% |
| I | generic_step/eval_2x_batch | 1,072.51 | 1.833% |
| I | generic_step/eval_2x_point | 536.25 | 1.831% |
| I | generic_step/eval_4x_batch | 2,037.61 | 1.154% |
| I | generic_step/eval_4x_point | 509.40 | 1.154% |
| I | generic_step/eval_8x_batch | 3,995.08 | 15.605% |
| I | generic_step/eval_8x_point | 499.38 | 15.603% |
| I | generic_step/dbl_scalar_point | 4,514.57 | 7.428% |
| I | generic_step/dbl_2x_batch | 1,985.22 | 18.336% |
| I | generic_step/dbl_2x_point | 992.61 | 18.335% |
| I | generic_eval_slots/direct_2x_8points | 4,290.05 | 1.833% |
| I | generic_eval_slots/direct_2x_point | 536.25 | 1.831% |
| I | generic_eval_slots/from2x_4x_8points | 4,344.41 | 2.745% |
| I | generic_eval_slots/from2x_4x_point | 543.06 | 2.744% |
| I | generic_eval_slots/from2x_8x_8points | 4,510.34 | 1.777% |
| I | generic_eval_slots/from2x_8x_point | 563.79 | 1.777% |
| I | theta_precomp/ref_scalar | 4,693.51 | 1.970% |
| I | theta_precomp/precomp_1x8x1x1w | 1,993.61 | 2.241% |
| I | theta_precomp/precomp_1x4x2x1w_2s2m | 1,564.36 | 2.395% |
| I | theta_precomp/precomp_1x4x2x1w_3m1s | 1,343.77 | 2.009% |
| I | theta_to_product/ref_scalar | 3,234.51 | 4.641% |
| I | theta_to_product/opt_1x4x2x1w | 698.46 | 4.414% |
| I | theta_point_to_montgomery/ref_scalar_point | 1,332.59 | 16.538% |
| I | theta_point_to_montgomery/mont_2x_batch | 715.93 | 40.071% |
| I | theta_point_to_montgomery/mont_2x_point | 357.97 | 40.070% |
| I | theta_point_to_montgomery/mont_4x_batch | 1,440.71 | 1.436% |
| I | theta_point_to_montgomery/mont_4x_point | 360.18 | 1.435% |
| I | theta_point_to_montgomery/mont_4x2x1w_batch | 1,420.11 | 25.738% |
| I | theta_point_to_montgomery/mont_4x2x1w_point | 355.02 | 25.739% |
| I | theta_point_to_montgomery/mont_8x_batch | 2,366.35 | 0.827% |
| I | theta_point_to_montgomery/mont_8x_point | 295.79 | 0.828% |
| I | get_index_splitting/ref_mask | 27,479.05 | 3.510% |
| I | get_index_splitting/opt_mask | 1,825.06 | 3.838% |
| I | generic_codomain8/ref_direct | 6,642.89 | 1.784% |
| I | generic_codomain8/codomain_1x8_direct | 1,674.47 | 4.125% |
| I | generic_codomain8/codomain_1x4_3m4_direct | 1,680.58 | 2.501% |
| I | generic_codomain8/ref_cached | 5,720.26 | 1.609% |
| I | generic_codomain8/codomain_1x8_cached | 1,674.02 | 4.334% |
| I | generic_codomain8/codomain_1x4_3m4_cached | 1,723.35 | 2.557% |
| III | generic_step/eval_scalar_point | 6,283.40 | 3.477% |
| III | generic_step/eval_2x_batch | 2,087.69 | 12.530% |
| III | generic_step/eval_2x_point | 1,043.85 | 12.530% |
| III | generic_step/eval_4x_batch | 4,026.40 | 38.162% |
| III | generic_step/eval_4x_point | 1,006.60 | 38.162% |
| III | generic_step/eval_8x_batch | 7,791.51 | 16.742% |
| III | generic_step/eval_8x_point | 973.94 | 16.741% |
| III | generic_step/dbl_scalar_point | 11,371.78 | 9.916% |
| III | generic_step/dbl_2x_batch | 3,832.07 | 12.076% |
| III | generic_step/dbl_2x_point | 1,916.03 | 12.077% |
| III | generic_eval_slots/direct_2x_8points | 8,350.78 | 12.530% |
| III | generic_eval_slots/direct_2x_point | 1,043.85 | 12.530% |
| III | generic_eval_slots/from2x_4x_8points | 8,668.33 | 8.286% |
| III | generic_eval_slots/from2x_4x_point | 1,083.54 | 8.286% |
| III | generic_eval_slots/from2x_8x_8points | 8,296.42 | 19.092% |
| III | generic_eval_slots/from2x_8x_point | 1,037.05 | 19.092% |
| III | theta_precomp/ref_scalar | 12,091.80 | 2.773% |
| III | theta_precomp/precomp_1x8x1x1w | 3,724.92 | 2.625% |
| III | theta_precomp/precomp_1x4x2x1w_2s2m | 2,932.60 | 2.370% |
| III | theta_precomp/precomp_1x4x2x1w_3m1s | 2,437.45 | 2.480% |
| III | theta_to_product/ref_scalar | 8,492.92 | 2.179% |
| III | theta_to_product/opt_1x4x2x1w | 1,029.72 | 4.968% |
| III | theta_point_to_montgomery/ref_scalar_point | 3,283.76 | 2.585% |
| III | theta_point_to_montgomery/mont_2x_batch | 1,390.48 | 1.448% |
| III | theta_point_to_montgomery/mont_2x_point | 695.24 | 1.447% |
| III | theta_point_to_montgomery/mont_4x_batch | 2,766.95 | 1.333% |
| III | theta_point_to_montgomery/mont_4x_point | 691.74 | 1.333% |
| III | theta_point_to_montgomery/mont_4x2x1w_batch | 2,721.80 | 2.398% |
| III | theta_point_to_montgomery/mont_4x2x1w_point | 680.44 | 2.397% |
| III | theta_point_to_montgomery/mont_8x_batch | 4,827.32 | 0.390% |
| III | theta_point_to_montgomery/mont_8x_point | 603.41 | 0.389% |
| III | get_index_splitting/ref_mask | 66,520.04 | 1.524% |
| III | get_index_splitting/opt_mask | 2,935.51 | 7.004% |
| III | generic_codomain8/ref_direct | 16,522.55 | 2.793% |
| III | generic_codomain8/codomain_1x8_direct | 3,342.47 | 2.129% |
| III | generic_codomain8/codomain_1x4_3m4_direct | 3,066.86 | 3.749% |
| III | generic_codomain8/ref_cached | 14,169.02 | 1.589% |
| III | generic_codomain8/codomain_1x8_cached | 3,360.31 | 2.957% |
| III | generic_codomain8/codomain_1x4_3m4_cached | 3,046.81 | 3.978% |
| V | generic_step/eval_scalar_point | 9,872.19 | 12.882% |
| V | generic_step/eval_2x_batch | 4,451.93 | 0.873% |
| V | generic_step/eval_2x_point | 2,225.97 | 0.872% |
| V | generic_step/eval_4x_batch | 7,999.56 | 7.490% |
| V | generic_step/eval_4x_point | 1,999.89 | 7.490% |
| V | generic_step/eval_8x_batch | 15,623.46 | 12.429% |
| V | generic_step/eval_8x_point | 1,952.93 | 12.429% |
| V | generic_step/dbl_scalar_point | 18,675.92 | 17.524% |
| V | generic_step/dbl_2x_batch | 7,407.46 | 28.525% |
| V | generic_step/dbl_2x_point | 3,703.73 | 28.524% |
| V | generic_eval_slots/direct_2x_8points | 17,807.70 | 0.873% |
| V | generic_eval_slots/direct_2x_point | 2,225.97 | 0.872% |
| V | generic_eval_slots/from2x_4x_8points | 16,818.95 | 22.956% |
| V | generic_eval_slots/from2x_4x_point | 2,102.37 | 22.956% |
| V | generic_eval_slots/from2x_8x_8points | 16,460.58 | 14.356% |
| V | generic_eval_slots/from2x_8x_point | 2,057.57 | 14.356% |
| V | theta_precomp/ref_scalar | 19,994.00 | 1.858% |
| V | theta_precomp/precomp_1x8x1x1w | 6,655.42 | 5.068% |
| V | theta_precomp/precomp_1x4x2x1w_2s2m | 5,640.14 | 10.875% |
| V | theta_precomp/precomp_1x4x2x1w_3m1s | 4,801.46 | 36.029% |
| V | theta_to_product/ref_scalar | 13,191.50 | 3.099% |
| V | theta_to_product/opt_1x4x2x1w | 1,774.97 | 3.407% |
| V | theta_point_to_montgomery/ref_scalar_point | 5,572.60 | 8.820% |
| V | theta_point_to_montgomery/mont_2x_batch | 2,604.41 | 2.799% |
| V | theta_point_to_montgomery/mont_2x_point | 1,302.20 | 2.799% |
| V | theta_point_to_montgomery/mont_4x_batch | 5,262.35 | 16.458% |
| V | theta_point_to_montgomery/mont_4x_point | 1,315.59 | 16.458% |
| V | theta_point_to_montgomery/mont_4x2x1w_batch | 4,813.49 | 2.114% |
| V | theta_point_to_montgomery/mont_4x2x1w_point | 1,203.38 | 2.115% |
| V | theta_point_to_montgomery/mont_8x_batch | 8,512.19 | 1.229% |
| V | theta_point_to_montgomery/mont_8x_point | 1,064.02 | 1.228% |
| V | get_index_splitting/ref_mask | 111,918.68 | 1.779% |
| V | get_index_splitting/opt_mask | 5,018.51 | 7.901% |
| V | generic_codomain8/ref_direct | 27,431.47 | 2.111% |
| V | generic_codomain8/codomain_1x8_direct | 6,305.22 | 7.396% |
| V | generic_codomain8/codomain_1x4_3m4_direct | 6,099.65 | 46.747% |
| V | generic_codomain8/ref_cached | 23,585.67 | 4.482% |
| V | generic_codomain8/codomain_1x8_cached | 6,312.39 | 6.788% |
| V | generic_codomain8/codomain_1x4_3m4_cached | 6,092.61 | 46.968% |

## 稳定性与样本分布

本节保留此前完整矩阵的分布；当前 matched 协议/profile 短测的三轮范围见 [本次结果](performance-data/2026-10-11-profile-current-short/results.md)。

| 等级 | 实现 | 操作 | 样本数 | 中位数 / M ticks | Q1 | Q3 | 全部进程中位数极差 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I | original-C | keygen | 1010 | 220.24 | 214.98 | 228.17 | 1.42% |
| I | original-C | encrypt | 1010 | 53.40 | 53.33 | 53.87 | 0.90% |
| I | original-C | decrypt | 1010 | 76.27 | 75.67 | 77.86 | 1.23% |
| I | original-ASM | keygen | 1010 | 103.96 | 99.43 | 111.17 | 2.32% |
| I | original-ASM | encrypt | 1010 | 24.25 | 24.21 | 24.53 | 0.43% |
| I | original-ASM | decrypt | 1010 | 34.08 | 33.70 | 35.20 | 1.80% |
| I | matched-C | keygen | 1010 | 160.60 | 155.05 | 169.12 | 1.89% |
| I | matched-C | encrypt | 1010 | 36.51 | 36.45 | 36.90 | 1.27% |
| I | matched-C | decrypt | 1010 | 54.54 | 53.98 | 57.25 | 1.91% |
| I | matched-ASM | keygen | 1010 | 77.35 | 73.25 | 85.89 | 4.52% |
| I | matched-ASM | encrypt | 1010 | 16.42 | 16.40 | 16.50 | 0.39% |
| I | matched-ASM | decrypt | 1010 | 24.18 | 23.94 | 25.14 | 1.98% |
| I | Vector | keygen | 1010 | 31.02 | 26.09 | 38.93 | 13.66% |
| I | Vector | encrypt | 1010 | 6.26 | 6.25 | 6.27 | 0.28% |
| I | Vector | decrypt | 1010 | 9.08 | 8.97 | 9.65 | 1.71% |
| III | original-C | keygen | 1010 | 782.90 | 761.63 | 812.37 | 2.90% |
| III | original-C | encrypt | 1010 | 190.09 | 189.16 | 191.48 | 2.58% |
| III | original-C | decrypt | 1010 | 273.02 | 270.92 | 281.88 | 2.89% |
| III | original-ASM | keygen | 1010 | 390.09 | 374.32 | 418.41 | 4.03% |
| III | original-ASM | encrypt | 1010 | 93.48 | 93.17 | 94.25 | 1.30% |
| III | original-ASM | decrypt | 1010 | 127.76 | 126.81 | 131.88 | 1.37% |
| III | matched-C | keygen | 1010 | 571.02 | 554.30 | 599.67 | 3.00% |
| III | matched-C | encrypt | 1010 | 132.21 | 131.41 | 133.41 | 2.30% |
| III | matched-C | decrypt | 1010 | 196.83 | 195.09 | 205.68 | 3.77% |
| III | matched-ASM | keygen | 1010 | 292.13 | 276.81 | 319.33 | 3.59% |
| III | matched-ASM | encrypt | 1010 | 64.27 | 63.83 | 65.00 | 2.12% |
| III | matched-ASM | decrypt | 1010 | 91.34 | 90.26 | 95.25 | 3.07% |
| III | Vector | keygen | 1010 | 100.10 | 83.99 | 127.46 | 22.92% |
| III | Vector | encrypt | 1010 | 18.98 | 18.77 | 19.22 | 2.41% |
| III | Vector | decrypt | 1010 | 31.28 | 30.77 | 33.14 | 2.52% |
| V | original-C | keygen | 1010 | 1,733.62 | 1,688.96 | 1,806.45 | 1.38% |
| V | original-C | encrypt | 1010 | 405.80 | 404.64 | 407.31 | 0.87% |
| V | original-C | decrypt | 1010 | 625.83 | 621.48 | 639.57 | 1.51% |
| V | original-ASM | keygen | 1010 | 874.00 | 830.14 | 950.67 | 3.07% |
| V | original-ASM | encrypt | 1010 | 204.23 | 203.24 | 206.30 | 2.21% |
| V | original-ASM | decrypt | 1010 | 279.75 | 277.72 | 289.86 | 2.08% |
| V | matched-C | keygen | 1010 | 1,289.19 | 1,240.17 | 1,359.03 | 2.33% |
| V | matched-C | encrypt | 1010 | 284.31 | 283.19 | 285.78 | 1.26% |
| V | matched-C | decrypt | 1010 | 466.89 | 462.63 | 485.32 | 1.81% |
| V | matched-ASM | keygen | 1010 | 646.23 | 604.63 | 719.29 | 3.87% |
| V | matched-ASM | encrypt | 1010 | 141.48 | 140.89 | 142.67 | 2.16% |
| V | matched-ASM | decrypt | 1010 | 197.61 | 196.10 | 202.94 | 2.30% |
| V | Vector | keygen | 1010 | 243.70 | 201.91 | 330.09 | 16.87% |
| V | Vector | encrypt | 1010 | 44.76 | 44.65 | 45.31 | 0.92% |
| V | Vector | decrypt | 1010 | 70.85 | 69.66 | 81.68 | 3.43% |

协议使用正常随机输入和生产重试，KeyGen 的进程间变化属于实际协议成本。正式结果取原定十轮的全部样本中位数，同时记录四分位数、逐轮变化和中位数区间；这些记录描述测量波动，不作为要求协议完全平稳的门槛。额外 Vector 采样按用户要求停止，完成的前缀与原始日志保留在 protocol-extra，作为诊断记录。

完整 protocol/curve/chain 的逐进程分布见 stability.json；协议中位数与 ASM/Vector 比值的顺序统计量区间见 median-intervals.json 和 speedup-intervals.json。区间保留独立同分布假设，跨偏移范围单独报告；所有慢布局与孤立样本均保留。

## 外部基线本轮重测

| SIKE 参数 | 操作 | ASM / M ticks | AVX / M ticks | ASM/AVX |
| --- | --- | --- | --- | --- |
| 434 | KeyGen | 4.44 | 1.88 | 2.36× |
| 434 | Encaps | 7.27 | 2.05 | 3.55× |
| 434 | Decaps | 7.77 | 3.27 | 2.38× |
| 434 | KEM | 19.48 | 7.19 | 2.71× |
| 503 | KeyGen | 6.66 | 2.41 | 2.77× |
| 503 | Encaps | 10.98 | 2.77 | 3.97× |
| 503 | Decaps | 11.71 | 4.25 | 2.75× |
| 503 | KEM | 29.36 | 9.42 | 3.11× |
| 610 | KeyGen | 11.13 | 6.15 | 1.81× |
| 610 | Encaps | 20.46 | 7.59 | 2.70× |
| 610 | Decaps | 20.59 | 11.61 | 1.77× |
| 610 | KEM | 52.18 | 25.34 | 2.06× |
| 751 | KeyGen | 18.69 | 7.37 | 2.54× |
| 751 | Encaps | 30.34 | 8.45 | 3.59× |
| 751 | Decaps | 32.61 | 12.75 | 2.56× |
| 751 | KEM | 81.64 | 28.57 | 2.86× |

POKÉ 与 AVXSIKE 标量域的 native/canonical、默认/ADX、Clang/GCC 完整新测表及 GMP 检查见 [asm-fields/README.md](performance-data/2026-10-11-paper-refresh/asm-fields/README.md)。

## 验证与复现

本轮通过 65 项项目正确性测试和 14 项公平采集器测试。完整协议的 150 个计时进程还逐次检查加密、编码与解密恢复，包含预热共 16,350 次往返；各独立 oracle 和范围审计见相应目录。

首轮 10 万次字段批次的完整矩阵中有 28 项未通过原定 1% 的跨轮门槛，已整套保存到 fields-pilot，标记为诊断数据。第二轮 100 万次的完整 R51 矩阵有一项跨轮波动为 1.20%，整套保存到 fields-million-pilot。正式 R51 矩阵把全部入口和偏移的批次延长到 200 万次。第二轮的全部 192 份 R52 记录均通过门槛，最大跨轮波动为 0.65%，在本轮源码和二进制未变的条件下完整保留；R52 为每批 10 万次、21 批。稳定性审计保留全部数值，未按单项快慢或某个偏移挑选结果。

protocol-extra 初始三个启动因与本轮遗留辅助进程争用 CPU 6，CPU/墙钟低于预定 0.95 门槛，均被拒收并保存。清理记录见 helper-process-cleanup.json；受影响的旧协议批次前缀完整归档到 protocol-batches/contention-pilot，正式协议批次矩阵从头重跑。

build-evidence 保存正确性结果、配置与精确编译/链接选项；campaign-plan.json 保存预定矩阵。运行顺序：prepare.py、valid-dlog.py、prepare-bench.py、外部基线构建、campaign.py、report.py、intervals.py、document.py、validate.py。原始资料的统计复算和源码/二进制末次哈希审计通过后安装本文。
