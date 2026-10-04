# 向量入口与实际执行布局检查

检查对象：`src/{gf,ec,hd,poke}` 下 r51p431/r51p648/r51p863/r52p431 的非测试 C 实现；生成 `vector-calls.json`（804 个带向量/批量名称的函数定义）后人工追踪曲线、cubical、isogeny、pairing/dlog、theta 和 Fp2 入口的调用及打包。补查头文件的相关接口和宏。此为源码调用路径审计；本轮动态验证集中在变更的 III/V xMUL 和生产协议。

## 已修复

III/V `xMUL_8x1x1x1w` 原为 affine 转换 + 四次 `xMUL_2x4x1x1w`。现为八个独立 lane 的 ladder，Release 二进制确认调用八路 xADD/xDBL。

## 未再发现同类八路转发

- lvl1 的 RADIX-51 和 RADIX-52 xMUL 八路入口均直接运行八 lane ladder。
- 四个向量后端的八路 xDBLMUL / vec_biscalar 均有实际八 lane 递推。RADIX-51 的 E0 doubling 当前也已经使用八路 Fp2 算术，没有逐 lane 调用标量 xDBL。
- cubical `ladder_8x1x1x1w` 直接执行八路 cadd/cdbl；四路版本执行四路 Fp2 运算。
- `eval_3_isog_8x1x1x1w` 直接调用八路 Fp2；Fp2 乘法/平方沿相应 IFMA 内核执行，没有转换为八次标量 Fp2 运算。
- pairing/dlog 中的标量准备、batch inverse、结果组装确实存在；主 ladder 与递归 dlog 算术使用实际向量运算。不能仅因函数中出现标量准备就归类为名义向量入口。
- theta `1x8` 表示单个高层操作内部的八路并行；调用 2 点 Hadamard 或 4 点 doubling 是内部布局组织，并不宣称八个独立高层实例。
- xDBLMUL 的 `prepare` 接口含标量转换和 batch inverse，为显式准备阶段；核心的 1×4、2×4、4×2、8×1 仍执行对应向量算术。

## 仍需统一的旧命名

RADIX-51 三个等级的以下函数仍沿用 `_4x2x1x1w` 后缀：

- `xMUL_4x2x1x1w`
- `xMULv3_4x2x1x1w`
- `xDBLADD_4x2x1x1w`

它们每个坐标使用一个 fp8_t，lane 对存 Fp2 的 re/im，调用 `fp2_*_4x2x1w`，实际为四实例、每实例一个点运算流、每个 Fp2 两 lane，即当前定义的 `4×1×2×1`。同文件的 xADD/xDBL 已使用 `_4x1x2x1w` 命名。它们计算真实四实例，没有伪装成八实例串行拆批，但 benchmark/论文不能只从这些旧符号后缀推断布局。RADIX-52 中也保留相同历史命名，其既有 xADD/xDBL 命名尚未采用 RADIX-51 的新分解约定。

本次记录这些名称与布局的对应关系，没有扩大为全项目 API 重命名。III/V 当前四路 xMUL 已是实际四路运算，不再是历史论文中 V 级八路加四个 dummy 的路径；旧论文说明和旧性能快照需要按其对应源码版本解释。
