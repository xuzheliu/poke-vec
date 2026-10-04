# III/V 真八路 xMUL 与生产接入

基线提交：`6943b0c`。最终改动见 `changes.patch`，新测试副本、源码/二进制哈希和编译选项见本目录及 `environment.json`。

## 实现和调用

III/V `xMUL_8x1x1x1w` 采用 lvl1 的八个独立 Montgomery ladder：物理 lane i 对应实例 i，八份标量独立生成交换掩码。循环调用真正的 `xADD_8x1x1x1w`、`xDBL_8x1x1x1w`，下层是相应后端的八路 Fp2 乘法/平方。删除原有批量求逆、51/64 转换和四次双路调用。

接口保持 `(A+2C:4C)` 射影曲线常量。输入坐标和常量为 carried `<2p`；循环加减后 `<4p`，乘法最宽为 `4p × 4p`，平方输入 `<4p`，回到 `<2p`。III 的 Fp2 通用范围、V 的 `AB<=24` 和平方范围均覆盖这些输入。`kbits` 是公开长度，最大为 `64*NWORDS_ORDER`，支持零长度和 `Q == P`。

III/V KeyGen 使用两次八路入口：

- theta 链前：六个有效结果，两个 lane 复制有效输入/标量。
- 公钥结果：PQxy 三个、PQ3 三个、PQ2.P/Q 两个，共八个有效结果。后两个标量 alpha/beta 的高位为零，使用相同公开 `THREE_FIVE_bitlen` 循环。

组件 profile 的 KeyGen scalar scope 数由 8 改为 3：两次八路加一次双路挠点检查。其他阶段的既有双路/四路接口保持各自实际批量语义。

## 验证

- `before-test.log`：旧实现因射影 xMUL 触发批量求逆而失败；混合曲线、缩放、lazy、别名及 scalar oracle 均无失配。
- `before-protocol.log`：旧生产路径没有八路调用，接入检查失败。
- `before-pq2-test.log`：第二批尚为六个有效结果时，PQ2.P/Q lane 消费检查失败。
- `ctest-final.log`：最终 Release 配置全部 66 项通过，包括三个等级 KAT、curve/HD、协议往返和差分检查。
- `profile-test.log`：III/V 两项组件 profile 通过，含实际调用数和往返检查。
- 新 `xmul8.test` 每等级检查三组输入、九种位宽、八 lane，分别执行独立输出与原地输出。包括 E0/八条不同曲线、点及曲线参数的射影缩放、加 p 的代表元、0/1/全一标量、63/64/65 位、协议宽度、最大宽度及截断。检查标量 oracle、输出 carried `<2p`，并拦截实际批量求逆调用。
- 新 `xmul8-protocol.test` 每等级执行两次完整往返，截获实际 KeyGen 的四个八路批次并核对全部 lane；还核对第二批 lane 6/7 的标量与公钥 PQ2.P/Q。
- `asm-{3,5}-*.txt`：归档新入口及 xADD/xDBL 的反汇编，入口的循环调用八路点运算，未调用窄路 xMUL 或批量求逆。
- `git diff --check` 通过。未执行 sanitizer。

## 开发测量

原生 Linux，Ryzen 7 9700X，Clang 21.1.8，Release，绑定 CPU 7；具体 flags 和平台见 environment.json。每阶段每等级五个进程，每进程 outer=21、inner=10，先由驱动校验输出，取进程中位数的中位数。完整 xMUL 入口含内部打包和输出写回；2×4 输入为预备好的仿射 A，八路输入为预备好的射影 A24/C24。下表比较这些实际接口，非统一准备边界的布局消融。

| 级别 | 旧八输出入口 ticks/结果 | 真八路 ticks/结果 | 同轮 2×4 ticks/结果 | 对旧入口耗时下降 | 对 2×4 耗时下降 |
|---|---:|---:|---:|---:|---:|
| III | 376,286.45 | 293,419.85 | 341,160.20 | 22.02% | 13.99% |
| V | 895,372.625 | 723,189.875 | 844,261.20 | 19.23% | 14.34% |

原始单位为 TSC ticks。before/after 是顺序采集，保留全部样本；V 的无关四路入口在一轮出现约 2× 偏高值，原始记录未剔除。本表八路的五轮极差约为中位数的 III 1.33%、V 1.15%。未据此宣称完整 KeyGen 加速；其第一批仍只有六个有效结果。完整协议 profile 本轮只用于接入/计数验证。

核心命令：

```sh
cmake -S . -B build-xmul8 -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt -DPOKE_OPT_LVL1_BACKEND=r51p431
cmake --build build-xmul8 -j4
ctest --test-dir build-xmul8 --output-on-failure -j4
taskset -c 7 build-xmul8/src/ec/r51p648/test/curve-bench_poke_lvl3 --case xmul 21 10
taskset -c 7 build-xmul8/src/ec/r51p863/test/curve-bench_poke_lvl5 --case xmul 21 10
```

这组数据替代旧笔记中将 III/V 八输出入口解释为真实 `(8×1×1×1)` 的结论。旧表保留为历史快照。排查结果见 `audit.md`。
