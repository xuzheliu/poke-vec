# xDBLMUL 四路扩展与六实例集成

2026-10-04，`r51p431/r51p648/r51p863`。本轮以开始时的工作区作为 before，对同一工作区的最终修改作为 after。before 由 `before-head.tar.gz` 加 `before.patch` 恢复；after 由同一 HEAD archive 加 `after.patch` 恢复。所有性能数据均重新运行，环境及指纹见 `environment.json`。

## 生产调度

| 新批次 | lane/结果 | 位宽 I / III / V |
| --- | --- | --- |
| 四路 lane 0 | three-basis P | 257 / 386 / 514 |
| 四路 lane 1 | three-basis Q | 257 / 386 / 514 |
| 四路 lane 2 | three-basis P−Q | 257 / 386 / 514 |
| 四路 lane 3 | even-basis P | 补零到 257 / 386 / 514 |
| 两路 lane 0 | even-basis Q | 128 / 192 / 256 |
| 两路 lane 1 | even-basis P−Q | 128 / 192 / 256 |

六个结果读取修改前的 basis。尾批两路具有相同的短位宽，满足两路接口的等位宽要求。曲线系数采用 `(A+2C,4C)`；packed lane 7..0 为 `X0,Z0,X1,Z1,X2,Z2,X3,Z3`，实部/虚部分置于 `vfp2_t` 的两个向量中。标量 row 长度使用 `NWORDS_ORDER=7/11/14`，点的 limb 长度使用 `FP51_LIMBS=9/13/17`。

新四路接口使用有效的非奇异 Montgomery 曲线，P/Q/P±Q 的 X/Z 均非零，标量没有超出公共 `kbits` 的位。内部状态可以为无穷远；零标量已覆盖。位宽必须为正，超过 `64*NWORDS_ORDER` 时沿用原内核的截断规则。输出与任一 packed 输入精确别名已覆盖。

## 每个式子的范围

`[Kp]` 表示每个实部和虚部作为 carried 非负整数在 `[0,Kp)`。以下乘积/平方均是 Montgomery 运算；公式中的 `+2p` 保持模 p 值。

### Hadamard 与加法

| 步骤 | 公式 | 范围 |
| --- | --- | --- |
| H(P) | X+Z，X−Z+2p | `[2p] → [4p]` |
| H(Q) 的配对乘法 | u=(XP+ZP)(XQ−ZQ)，v=(XP−ZP)(XQ+ZQ) | `[4p]×[4p] → [2p]`，AB=16 |
| H(u,v) | u+v，u−v+2p | `[2p] → [4p]` |
| 两个平方 | r=(u+v)²，s=(u−v)² | `[4p] → [2p]` |
| 差点乘法 | XR=ZD·r，ZR=XD·s | `[2p]×[2p] → [2p]`，AB=4 |

Hadamard 的差全局非负，低 limb 的负中间值用 arithmetic carry 传播。单 limb 中间量绝对值小于 `4·2^51`，在 signed 64-bit 范围内；所有全局结果 `<4p<R`，最终最高 limb 小于 `2^51`。

### 通用倍点

| 步骤 | 公式/packed 对 | 范围 |
| --- | --- | --- |
| H(P) | X+Z，X−Z+2p | `[4p]` |
| 平方 | a=(X+Z)²，b=(X−Z)² | `[2p]` |
| H(a,b) | a+b，d=a−b+2p | `[4p]` |
| 曲线乘法 | u=C24·b，v=A24plus·d | 输入 `[2p]×[2p]` / `[2p]×[4p]`，输出 `[2p]`，AB≤8 |
| H(u,v) 与重排 | u，u+v | `[2p]` / `[4p]` |
| 输出乘法 | X2=u·a，Z2=(u+v)·d | AB≤16，两个输出 `[2p]` |

### E0 倍点

对 A=0，`A24plus=2C`、`C24=4C`。通用输出为 `(4Cab : 2C(a+b)(a−b))`；去掉公共非零因子 2C 得到 `(2ab : (a+b)(a−b))`。

| 步骤 | 公式/packed 对 | 范围 |
| --- | --- | --- |
| H(P) 与平方 | a=(X+Z)²，b=(X−Z)² | `[4p] → [2p]` |
| H(a,b) | a+b，d=a−b+2p | `[4p]` |
| doubling 与重排 | 2b，a+b | `[4p]`，carried |
| 一个配对乘法 | X2=(2b)·a，Z2=(a+b)·d | AB≤16，输出 `[2p]` |

曲线系数是公共输入。入口使用既有的 `fp2_vec_is_a0_a24_pair` 验证四对系数是否均满足 `2*A24plus=C24`，每批选择一次公式；任一非 E0 曲线使整个批次走通用路径。判断支持非规范代表与曲线系数的投影缩放。

### Level V REDC 闭合

17 个 RADIX-51 limbs 给出 `R=2^867`，实际 `R/p≈27.6142555167`。`range-bounds.json` 由当前 `P51` 常量按整数重建 p。

- 乘法实部分子 `ar·br−ai·bi` 绝对值 `<ABp²≤16p²`；signed REDC 及负值修正给出实部 `<2p`。
- 乘法虚部分子 `ar·bi+ai·br<2ABp²≤32p²`。REDC 后 `<(1+32/(R/p))p<3p`，普通 `fp2_mul_8x1x1w` 的一次条件减 `2p` 给出 `[2p]`。
- `AB=16` 不能使用要求虚部保持 `[2p]` 的裸 `mullazy` 路径。`[3p]` 虚部进入下一个 `x−y+2p` 时可能产生负的全局值。
- `fp2_sqr4p` 使用 `(x+y)(x−y+4p)` 和 `2xy`，其中 x/y 均 `[4p]`，三个乘法因子均 `[8p]`。前者最大 `<36p²`，后者 `<32p²`；两路 REDC 输出均 `<3p`，条件减 `2p` 后均 `[2p]`。
- `8p<R` 保证字段内的这些因子均可用 17 个 carried limbs 表示。I/III 的普通 Fp2 M/S 契约接受 `[12p]`，包含本内核的 `[4p]` 输入。

因此初始化状态、每次 xADD/xDBL 输出及保存的差点始终 `[2p]`；shuffle、blend、swap 保持这些范围。此处范围结论来自公式及已有字段接口的整数界限；执行检查独立验证数学值、输出范围、carry 和别名。

## 跨等级审查

`routing-audit.json` 保存三个 `endomorphism_apply_basis` 的相同源码哈希及生产调用序列。三个等级的全部双标量调用序列一致：6→4+2，3→2+1，1→1x4，8→八路 biscalar。

Level III 的旧 separate-coordinate `fp8_t` xADD/xDBL 名称从 `4x2x1x1w` 调整到 I/V 的 `4x1x2x1w`，更新 HD chain/gluing 和 schedule 测试。比较测试另外编译一份 EC 源码，其 CMake rename 清单加入新符号，避免重定义。

保留的四实例 xMUL 调度差异对应既有测量选择：I 用八路入口的四个有效结果，III/V 用两次两路。Level V 的范围收缩及 `sqr4p` 选择来自较小的 R/p；它们承担实际的算术约束。

## 验证与测量

`all-tests.log`：当前 Release 全部 **62/62** CTest 通过。新覆盖包括 parity、零/一位标量、257/386/514-bit 随机标量、七类边界代表 `0,1,p−1,p,p+1,2p−2,2p−1`、全部精确输出别名、P/Q/D/曲线常量加 p 的非规范输入，以及经 3-isogeny 生成的 E0/非 E0 混合曲线。输出用 GMP 检查 `<2p` 及每 limb `<2^51`，数学值与标量 oracle 比较。

生产 wrapper 调用实际四路函数，并逐一对其四个结果运行标量 oracle；随后捕获两路尾批、验证两个结果及短位宽。每次 KeyGen 恰好捕获一次四路和一次短尾批；KAT 验证六结果的回填及完整协议。

测量平台：Linux、Ryzen 7 9700X、CPU 7、SMT/boost 关闭、Clang 21.1.8、Release。普通和插桩构建分开。基础 flags 为 `-march=native -mtune=native -fno-vectorize -fno-slp-vectorize`，Release `-O3 -DNDEBUG`，项目另加 `-funroll-loops`。全部命令、循环数、退出码和日志列于 `records.json`，共 **45 次**最终测量调用。

普通 kernel 每个等级重复五次，各 20×5 个调用，取五个调用中位数的中位数。6→4+2 与 6→2+2+2 对称排除准备/打包，包含重编码和解包/写回。fixture 为 E0，各等级采用 128/192/256 bit；此微测量与生产 3-long/3-short 批次的位宽分布不同。

before/after profile 交替运行五轮，每轮测量 20 个 KeyGen/Encrypt/Decrypt，另有一个不计入的暖机往返。KeyGen Double-scalar 含 endomorphism 的矩阵生成、规范化、packing、conversion 和其他双标量阶段；各次均有六个计时作用域。协议使用原有随机源；before/after 比较相同参数集和工作边界，实际输入随运行变化。Full 的 integer representation 含随机迭代，完整未舍入轮均值用于查看波动。

`generic/` 保存加入 E0 公式之前的测量。在该版本 III 的生产 Double-scalar 上升约 4.1%，所以最终版本使用与现有八路实现相同的 E0 优化原则。最终数字见 [results.md](results.md)，原始单位为 TSC ticks。

重现构建和检查：

```sh
cmake -S . -B build-xdbmul -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt -DPOKE_OPT_LVL1_BACKEND=r51p431 -DCMAKE_C_FLAGS='-march=native -mtune=native -fno-vectorize -fno-slp-vectorize' -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build-xdbmul -j8
ctest --test-dir build-xdbmul --output-on-failure -j3
cmake -S . -B build-xdbmul-profile -DCMAKE_C_COMPILER=clang -DCMAKE_BUILD_TYPE=Release -DPOKE_BUILD_TYPE=opt -DPOKE_OPT_LVL1_BACKEND=r51p431 -DPOKE_COMPONENT_PROFILE=ON -DPOKE_MATCHED_BASELINE=OFF -DPOKE_REF_PROFILE=OFF -DCMAKE_C_FLAGS='-march=native -mtune=native -fno-vectorize -fno-slp-vectorize'
cmake --build build-xdbmul-profile -j8 --target poke-component-profile_poke_lvl1 poke-component-profile_poke_lvl3 poke-component-profile_poke_lvl5
python3 performance-data/2026-10-04-xdbmul4-integration/measure.py
python3 performance-data/2026-10-04-xdbmul4-integration/report.py
python3 performance-data/2026-10-04-xdbmul4-integration/validate.py
```

归档二进制供 `measure.py` 重测；重新编译源码后应重新复制 before/after 的二进制并更新指纹。完整日志及构建选项已经保留。测试中的非 E0 oracle 先规范化 cached A24，符合 scalar biladder 的接口。
