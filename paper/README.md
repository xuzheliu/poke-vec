# 论文写作依赖索引

本文件记录 `paper/main.tex` 写作时依赖的设计文档、实现入口和验证入口。重点覆盖两条主线：odd-Weil 路径里的 `cladder2x`，以及 HD `(2,2)` theta chain 的 `gluing -> generic -> splitting` 设计。

论文草稿入口是 `paper/main.tex`，参考文献在 `paper/biblio.bib`。本目录还保留 `iacrtrans` 模板文件，但它们不是 POKE 优化叙事的设计来源。

## 命名说明

- 讨论中说的 `generic.md`，在当前仓库里对应 `src/hd/opt/GENERIC_STEP.md`。
- 保留仓库已有拼写 `src/hd/opt/spiliting_step.md`；该文件名刻意沿用当前本地拼写。
- `src/hd/opt/chain.md` 是 fused chain 的总数据流文档，串起 gluing 前缀、generic strategy loop 和 splitting 尾部，并以 `theta_chain_compute1x()` 作为 packed 计算边界。
- 标量和向量结果比较时不要直接比较 RADIX-64 与 RADIX-52 limbs；测试里应先转成规范表示或标量表示再比对。

## 建议阅读顺序

| 顺序 | 文档 | 用途 |
|------|------|------|
| 1 | `paper/main.tex` | 当前论文结构和章节标签：packed theta chain、`cladder2x`、protocol EC、performance。 |
| 2 | `src/hd/opt/chain.md` | HD 主线叙事：packed 输入契约、gluing stack、generic slots、strategy walk、splitting handoff、`theta_chain_compute1x()`。 |
| 3 | `src/hd/opt/gluing_step.md` | gluing 细节：change of basis、`ProductToTheta`、codomain suffix、`ADDComponents`、`gluing_eval_2x`。 |
| 4 | `src/hd/opt/GENERIC_STEP.md` | generic theta step：`ThetaPrecomp`、`ThetaDBL`、`GenericEval`、8-torsion codomain scheduling。 |
| 5 | `src/hd/opt/spiliting_step.md` | final splitting：`GetIndexSplitting`、matrix application、`ThetaToProduct`、theta-product-to-Montgomery conversion。 |
| 6 | `src/ec/opt/cubical_ladder.md`, `src/ec/opt/cubical_vecdesign.md`, `src/ec/opt/cubical_hadamard_vecdesign.md` | `cladder2x` 的算法原则、two-ladder AVX-512 layout、persistent-Hadamard 备选设计。 |
| 7 | `src/ec/opt/dlog_weil_parallel_design.md` | odd-Weil dlog front-end 的生产路径背景：一次 dlog 调用含十个 cubical ladders。 |
| 8 | `performance.md` | 论文表格应引用或复核的 benchmark 记录。 |

## HD theta-chain 索引

| 论文主题 | 设计来源 | 实现入口 | 验证与 oracle |
|----------|----------|----------|---------------|
| Fused chain boundary | `src/hd/opt/chain.md` | `src/hd/opt/hdx/chain.c`, `src/hd/opt/include/hd_opt.h`, `theta_chain_compute1x()`, `theta_chain_writeback_ec_point_52()` | `src/hd/opt/hdx/test/generic-step-test.c`; 标量链 oracle 是 `src/hd/ref/hdx/theta_isogenies.c:theta_chain_comput_strategy()`。 |
| Gluing prefix | `src/hd/opt/gluing_step.md`; `src/hd/opt/chain.md` 的 gluing sections | `src/hd/opt/hdx/gluing_step.c`, `gluing_changeofbasis_*`, `gluing_product_to_theta_*`, `gluing_codomain_lowlat_1x8x1x1w()`, `jac_addcomponents_4x2x1w()`, `gluing_eval_components_2x()`, `gluing_eval_2x()`, `gluing_eval_special_2x()` | `src/hd/opt/hdx/test/gluing-step-test.c`; 标量 gluing oracle 在 `src/hd/ref/hdx/theta_isogenies.c`。 |
| Generic theta loop | `src/hd/opt/GENERIC_STEP.md`; `src/hd/opt/chain.md` 的 generic sections | `src/hd/opt/hdx/generic_step.c`, `theta_precomp_1x4x2x1w_3m1s()`, `theta_precomp_1x4x2x1w()`, `theta_dbl_2x()`, `theta_codomain_8torsion_1x8x1x1w()`, `theta_generic_eval_2x/4x/8x()`, `generic_eval_hp()` | `src/hd/opt/hdx/test/generic-step-test.c`; precomp 标量 oracle 是 `src/hd/ref/hdx/theta_structure.c:theta_precomputation()`。 |
| Splitting tail | `src/hd/opt/spiliting_step.md`; `src/hd/opt/chain.md` 的 splitting sections | `src/hd/opt/hdx/spiliting_step.c`, `get_index_splitting_candidates_1x()`, `get_index_splitting_1x()`, `theta_to_product_1x4x2x1w()`, `theta_product_point_to_montgomery_2x/4x/4x2x1w/8x()` | `src/hd/opt/hdx/test/generic-step-test.c`; 标量 oracle 是 `src/hd/ref/hdx/theta_isogenies.c:splitting_comput()` 和 `theta_point_to_montgomery_point()`。 |
| POKE protocol call sites | `src/hd/opt/chain.md` 记录 packed opt boundary | `src/poke/opt/pokex/poke.c` 的 lvl1 opt keygen/decrypt 路径调用 `theta_chain_prepare_compute1x_inputs_*()`, `theta_chain_compute1x()`, 和 `theta_chain_writeback_ec_point_52()`；packed boundary 的实现位于 `src/hd/opt/hdx/chain.c`。 | 声称 end-to-end protocol integration 时，需要同时看 protocol tests、HD opt tests 和 `performance.md` 中的 protocol totals。 |

## `cladder2x` 索引

| 论文主题 | 设计来源 | 实现入口 | 验证与 oracle |
|----------|----------|----------|---------------|
| Scalar cubical ladder principle | `src/ec/opt/cubical_ladder.md` | 标量参考在 `src/ec/ref/poke_ecx/biextension.c`: `biext_ladder()`, `biext_ladder_qq4_reference()`, `weil_odd()` | 测试比较最终 Weil ratio，不比较原始向量 limbs。 |
| Two-way vector ladder | `src/ec/opt/cubical_vecdesign.md` | API 在 `src/ec/opt/include/curve.h`; 实现在 `src/ec/opt/vec_ecx/curve.c`: `cubical_ladder2x_svt_2x4x1x1w()` 和 `cubical_ladder2x_m0_2x4x1x1w()` | `src/ec/opt/poke_lvl1/test/cubical-ladder2x-weil-test.c`; `src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench.c`。 |
| Persistent-Hadamard alternative | `src/ec/opt/cubical_hadamard_vecdesign.md` | 这是备选 loop invariant 的设计文档；实现追上前不要把它写成已编译 ABI。 | 只作为设计动机或未来方向引用。 |
| Direct comparison path | `src/ec/opt/AGENTS.md`; `src/ec/opt/cubical_vecdesign.md` | `src/ec/opt/vec_ecx/biextension_vec.c:cubical_ladder2x_direct_2x4x1w()` | 同样使用 `cubical-ladder2x-weil-test.c` 和 `cubical-ladder2x-bench.c`；它是 comparison-only，不是 protocol-facing design。 |
| Odd-Weil dlog front-end | `src/ec/opt/dlog_weil_parallel_design.md` | `src/ec/opt/vec_ecx/dlog_weil_parallel.c`, `cubical_ladder8x_8x1x1x1w()`, `cubical_ladder2x_m0_2x4x1x1w()`, `ec_dlog_weil_5_pairing_parallel()`, `ec_dlog_weil_35_pairing_parallel()` | `src/ec/opt/poke_lvl1/test/dlog-weil-parallel-test.c`; `src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench.c`; 标量 oracle 在 `src/ec/ref/poke_ecx/biextension.c:ec_dlog_weil_35()` 和 `ec_dlog_weil_5()`。 |
| Protocol use | `src/ec/opt/dlog_weil_parallel_design.md` | `src/poke/opt/pokex/poke.c` 在 lvl1 opt path 调用 `ec_dlog_weil_5_pairing_parallel()` 和 `ec_dlog_weil_35_pairing_parallel()`。 | 性能数字应绑定到 `performance.md` 或最新本地 benchmark 输出。 |

## 论文 section 到源码的对应关系

| 论文 section | 主要来源 |
|--------------|----------|
| Parallel `(2,2)` theta chain | `src/hd/opt/chain.md`, `src/hd/opt/gluing_step.md`, `src/hd/opt/GENERIC_STEP.md`, `src/hd/opt/spiliting_step.md`, `src/hd/opt/hdx/*.c`, `src/hd/opt/include/hd_opt.h`。 |
| Parallel cubical ladders for odd Weil pairings | `src/ec/opt/cubical_ladder.md`, `src/ec/opt/cubical_vecdesign.md`, `src/ec/opt/cubical_hadamard_vecdesign.md`, `src/ec/opt/dlog_weil_parallel_design.md`, `src/ec/opt/vec_ecx/curve.c`, `src/ec/opt/vec_ecx/dlog_weil_parallel.c`。 |
| Protocol-side elliptic-curve parallelization | `src/ec/opt/AGENTS.md`, `src/ec/opt/include/curve.h`, `src/ec/opt/vec_ecx/curve.c`, `src/poke/opt/pokex/poke.c`。 |
| Performance tables | `performance.md`, `src/hd/opt/hdx/test/generic-step-test.c`, `src/hd/opt/hdx/test/gluing-step-test.c`, `src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench.c`, `src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench.c`。 |

## 常用证据刷新命令

从仓库根目录运行，并先确保相关 target 已经构建：

```bash
ctest -V -R "cubical-ladder2x-weil.test_poke_lvl1"
ctest -V -R "dlog-weil-parallel.test_poke_lvl1"
ctest -V -R "hd-generic-step.test_poke_lvl1"
ctest -V -R "hd-gluing-step.test_poke_lvl1"
./src/ec/opt/poke_lvl1/test/cubical-ladder2x-bench_poke_lvl1 20 30
./src/ec/opt/poke_lvl1/test/dlog-weil-parallel-bench_poke_lvl1 20 30
```

把数字写进论文前，应重新运行 benchmark 或在 `performance.md` 找到精确行；不要把 scalar-oracle microbenchmark 和完整 production-path timing 混在同一结论里。
