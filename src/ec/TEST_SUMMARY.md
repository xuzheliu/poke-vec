# src/ec 测试总结（聚焦 `poke_ecx/curve.c`）

## 1) 文档目的与范围

本文档汇总 `poke_lvl1` 下与 `src/ec/ref/poke_ecx/curve.c` 相关的对比测试，回答以下问题：

- 测试功能存放在哪里（测试文件与代码点）
- 被测实现和对照实现在哪里（源码代码点）
- 测试如何设置（CMake 注册、编译选项、链接方式）
- 测试如何读取参数（`argv`）
- 测试输入如何构造（常量、随机数、固定种子）
- 当前测试结果与证据位置

---

## 2) 被测实现位置（`poke_ecx/curve.c` 代码点）

核心向量化函数位于 `src/ec/ref/poke_ecx/curve.c`：

- `xDBLADD_4x1x1x2w`：`src/ec/ref/poke_ecx/curve.c:183`
- `xMUL_4x1x1x2w`：`src/ec/ref/poke_ecx/curve.c:249`
- `xADD_8x1x1x1w`：`src/ec/ref/poke_ecx/curve.c:395`
- `xDBL_8x1x1x1w`：`src/ec/ref/poke_ecx/curve.c:410`
- `xDBLMUL_8x1x1x1w`：`src/ec/ref/poke_ecx/curve.c:466`
- `vec_biscalar_8x1w`：`src/ec/ref/poke_ecx/curve.c:695`
- `xDBLADD_2x4x1x1w`：`src/ec/ref/poke_ecx/curve.c:1019`
- `xADD_2x4x1x1w`：`src/ec/ref/poke_ecx/curve.c:1086`
- `vxadd_2x4x1x1w`：`src/ec/ref/poke_ecx/curve.c:1112`
- `ladder3pt_2x4x1x1w`：`src/ec/ref/poke_ecx/curve.c:1166`
- `vec_3isog`：`src/ec/ref/poke_ecx/curve.c:1780`

对应声明见 `src/ec/ref/include/curve.h`（例如 `vec_3isog` 在 `src/ec/ref/include/curve.h:89`）。

---

## 3) 测试目标与 CMake 设置

### 3.1 EC 侧测试注册（`src/ec/ref/poke_lvl1/test/CMakeLists.txt`）

- `vec-ec.test_poke_lvl1` 注册：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:121`
- `ladder3pt-deep.test_poke_lvl1` 注册：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:122`
- `ladder3pt-compare.test_poke_lvl1` 注册：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:123`
- `biscalar-8x.test_poke_lvl1` 注册：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:157`
- `vec3isog-protocol-diff.test_poke_lvl1` 注册：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:210`

统一启用 AVX-512 编译选项：

- `-mavx512f -mavx512ifma -mavx512vl -mavx512dq`
- 代码点：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:106`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:109`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:112`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:152`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:205`

`vec3isog-protocol-diff` 双实现并置设置（把 `ecx/curve.c` 符号改名后并行链接）：

- 对照源加入目标：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:163`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:165`
- 符号重命名宏：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:168`
- 双实现开关：`src/ec/ref/poke_lvl1/test/CMakeLists.txt:172`, `src/ec/ref/poke_lvl1/test/CMakeLists.txt:176`

### 3.2 协议侧相关测试注册（`xmul-layers`）

- `xmul-layers-test_poke_lvl1` 注册：`src/poke/ref/poke_lvl1/test/CMakeLists.txt:167`
- AVX-512 编译选项：`src/poke/ref/poke_lvl1/test/CMakeLists.txt:42`

---

## 4) 测试文件、对比功能、参数读取、输入来源

### 4.1 `vec-ec.test_poke_lvl1`

- 测试文件：`src/ec/ref/poke_lvl1/test/vec-ec-test.c`
- 主流程：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:877`
- 参数读取：`loops=atoi(argv[1])`，默认 `10`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:879`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:880`
- 对比功能与代码点：
  - `vxadd_2x4x1x1w` vs `xADD`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:649`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:670`
  - `xMUL_4x1x1x2w` vs `xMULv2`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:552`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:582`
  - `ladder3pt_2x4x1x1w` vs `ec_ladder3pt`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:714`
  - `vec_biscalar_8x1w` vs `xDBLMUL`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:791`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:825`
  - `vec_3isog` vs `ec_eval_three`：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:477`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:512`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:527`
- 输入来源：基于 `BASIS_*`/曲线常量与测试内构造点，向量/标量间做 `ec64to52`、`ec52to64` 转换后比较。
- 结果输出代码点：`src/ec/ref/poke_lvl1/test/vec-ec-test.c:915`, `src/ec/ref/poke_lvl1/test/vec-ec-test.c:931`

### 4.2 `ladder3pt-compare.test_poke_lvl1`

- 测试文件：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c`
- 主流程：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:181`
- 参数读取：默认 `DEFAULT_ITERS=200`，支持 `argv[1]`，`strtoul` + 合法性校验：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:13`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:183`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:193`
- 对比功能：`ladder3pt_2x4x1x1w` 与 `ec_ladder3pt` 同轮对比：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:139`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:148`
- 输入来源：`randombytes` 获取 seed，再经 `gen_scalar_from_seed` 构造标量，测试 `BASIS_THREE` 和 `BASIS_C`：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:210`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:216`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:219`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:223`
- 结果输出代码点：`src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:201`, `src/ec/ref/poke_lvl1/test/ladder3pt-compare-test.c:228`

### 4.3 `ladder3pt-deep.test_poke_lvl1`

- 测试文件：`src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c`
- 主流程：`src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c:3425`
- 参数读取：
  - `rounds` 默认 `DEFAULT_LAYER_ROUNDS`
  - `layer1_rounds` 默认 `DEFAULT_LAYER1_ROUNDS`
  - 读取 `argv[1]` 和 `argv[2]`
  - 代码点：`src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c:3427`, `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c:3431`, `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c:3437`
- 对比功能：分层排查 `ladder3pt_2x4x1x1w` / `xDBLADD_2x4x1x1w` 相关路径。
- 输入来源：固定/构造标量 + 预计算基点常量；Layer1~Layer4 分层验证。
- 结果输出代码点：层级汇总输出在 `src/ec/ref/poke_lvl1/test/ladder3pt-deep-test.c:3481`（后续多行）。

### 4.4 `biscalar-8x.test_poke_lvl1`

- 测试文件：`src/ec/ref/poke_lvl1/test/biscalar-8x-test.c`
- 主流程：`src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:655`
- 参数读取：`loops=atoi(argv[1])`，默认 `10`：`src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:657`, `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:658`
- 对比功能：`vec_biscalar_8x1w` vs `xDBLMUL`：`src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:622`, `src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:602`
- 输入来源：KAT 向量 + 随机轮次（`Random Tests`）混合。
- 结果输出代码点：`src/ec/ref/poke_lvl1/test/biscalar-8x-test.c:704`

### 4.5 `vec3isog-protocol-diff.test_poke_lvl1`

- 测试文件：`src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c`
- 主流程：`src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:599`
- 参数读取：flag 模式（`--fixture-only`、`--selfcheck-link`、`--selfcheck-compare`、`--negative-selftest=*`、`--verbose`）：`src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:607`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:612`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:627`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:637`, `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:642`
- 测试设置：ctest 默认传 `--fixture-only`（见 CMake 第 210 行），用于固定夹具一致性比对。
- 输入来源：内部构造 frozen fixture，并比较双实现输出。
- 结果输出代码点：`src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:684`（无参数时 RED），各自检函数输出 PASS/FAIL（如 `COMPARE_HELPERS_STATUS=PASS` 在 `src/ec/ref/poke_lvl1/test/vec3isog-protocol-diff-test.c:555`）。

### 4.6 `xmul-layers-test_poke_lvl1`

- 测试文件：`src/poke/ref/pokex/test/xmul-layers-test.c`
- 主流程：`src/poke/ref/pokex/test/xmul-layers-test.c:1134`
- 参数读取：`rounds=atoi(argv[1])`，默认 `1`；`layer1_rounds` 固定 `2000`：`src/poke/ref/pokex/test/xmul-layers-test.c:1136`, `src/poke/ref/pokex/test/xmul-layers-test.c:1140`, `src/poke/ref/pokex/test/xmul-layers-test.c:1137`
- 对比功能：
  - `xMUL_4x1x1x2w` vs `xMULv2`：`src/poke/ref/pokex/test/xmul-layers-test.c:551`, `src/poke/ref/pokex/test/xmul-layers-test.c:525`
  - `ladder3pt_2x4x1x1w` 集成路径验证：`src/poke/ref/pokex/test/xmul-layers-test.c:713`
- 输入来源：固定 `srand(20260215)` + keygen/边界分类场景：`src/poke/ref/pokex/test/xmul-layers-test.c:1146`, `src/poke/ref/pokex/test/xmul-layers-test.c:1084`
- 结果输出代码点：`src/poke/ref/pokex/test/xmul-layers-test.c:1129`, `src/poke/ref/pokex/test/xmul-layers-test.c:1163`

---

## 5) 本次实测结果（ctest）

### 5.1 复现命令

在 `build` 目录执行：

```bash
ctest -V -R "(vec-ec\.test_poke_lvl1|ladder3pt-deep\.test_poke_lvl1|ladder3pt-compare\.test_poke_lvl1|biscalar-8x\.test_poke_lvl1|vec3isog-protocol-diff\.test_poke_lvl1|xmul-layers-test_poke_lvl1)"
```

### 5.2 结果摘要

- `vec-ec.test_poke_lvl1`：**Failed**（`Final Result: SOME TESTS FAILED`）
- `ladder3pt-deep.test_poke_lvl1`：Passed
- `ladder3pt-compare.test_poke_lvl1`：Passed
- `biscalar-8x.test_poke_lvl1`：Passed（`Final Result: ALL TESTS PASSED`）
- `vec3isog-protocol-diff.test_poke_lvl1`：Passed（`VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`）
- `xmul-layers-test_poke_lvl1`：**Failed**（输出 `XMUL_BOUNDARY_INTERNAL_BUG`）

总计：`67% tests passed, 2 tests failed out of 6`。

### 5.3 结果证据位置

- 本次命令完整输出文件：`/home/luuuxuuz/.local/share/opencode/tool-output/tool_cf61f1fe6001h3TUG93pnw1mL2`
- 关键结果行（同文件内）：
  - `vec-ec.test_poke_lvl1` 失败与 `Final Result: SOME TESTS FAILED`
  - `biscalar-8x.test_poke_lvl1` 的 `Final Result: ALL TESTS PASSED`
  - `vec3isog-protocol-diff.test_poke_lvl1` 的 `VEC3ISOG_PROTOCOL_DIFF_STATUS=PASS`
  - `xmul-layers-test_poke_lvl1` 的 `XMUL_BOUNDARY_INTERNAL_BUG`

---

## 6) 结论

当前 `poke_lvl1` 下与 `curve.c` 相关测试链路已具备：

- EC 层函数级对比（`vec-ec` / `ladder3pt-*` / `biscalar-8x`）
- 双实现并置对比（`vec3isog-protocol-diff`）
- 协议侧集成分层定位（`xmul-layers`）

本轮实测显示 6 项中 4 项通过、2 项失败；失败点分别落在：

- `vec-ec.test_poke_lvl1`（其中 `vec_3isog` 路径在测试输出中出现 mismatch）
- `xmul-layers-test_poke_lvl1`（边界分类输出 `XMUL_BOUNDARY_INTERNAL_BUG`）
