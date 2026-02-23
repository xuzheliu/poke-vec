#!/usr/bin/env python3
"""
验证 fp_p431_vec.c 中的预计算常量
"""

def limbs_to_int(limbs, radix=52):
    """将limb数组转换为整数"""
    result = 0
    for i, limb in enumerate(limbs):
        result += limb * (2 ** (radix * i))
    return result

def int_to_limbs(n, num_limbs=9, radix=52):
    """将整数转换为limb数组"""
    limbs = []
    mask = (1 << radix) - 1
    for _ in range(num_limbs):
        limbs.append(n & mask)
        n >>= radix
    return limbs

def format_limbs_c(limbs):
    """格式化为C语言数组"""
    lines = []
    for i, limb in enumerate(limbs):
        lines.append(f"    0x{limb:016x}ULL,  /* limb[{i}] */")
    return '\n'.join(lines)

# 1. 计算 p = 2^129 * 3^164 * 5^18 - 1
p = 2**129 * 3**164 * 5**18 - 1
print(f"p = 2^129 * 3^164 * 5^18 - 1")
print(f"p = {p}")
print(f"p 比特数: {p.bit_length()}")
print()

# 2. 验证 P52
P52 = [
    0x000fffffffffffff,  # p[0]
    0x000fffffffffffff,  # p[1]
    0x0005f69451ffffff,  # p[2]
    0x00099d03d346b3e6,  # p[3]
    0x00077ef3ecff1930,  # p[4]
    0x000ff93faead9147,  # p[5]
    0x000673c50d17a556,  # p[6]
    0x0000f4180690c6124, # p[7]
    0x000000000006a0b    # p[8]
]

p_from_limbs = limbs_to_int(P52, 52)
print("=" * 60)
print("验证 P52 (素数的52位radix表示)")
print("=" * 60)
print(f"从P52数组重构的p: {p_from_limbs}")
print(f"计算的p:          {p}")
print(f"P52 正确: {p_from_limbs == p}")
if p_from_limbs != p:
    print(f"差值: {p_from_limbs - p}")
    print("\n正确的P52应该是:")
    correct_p52 = int_to_limbs(p, 9, 52)
    print(format_limbs_c(correct_p52))
print()

# 3. 验证 R52 (R = 2^468 mod p，因为 52*9=468)
R = pow(2, 52 * 9, p)
R52 = [
    0x000000269fdeeb47,
    0x0000000000000000,
    0x0001599742000000,  
    0x000a1bc03f963f8d,  
    0x000a2cb73c8997f2,  
    0x000991a20c852dbb,  
    0x000a6c384f847e3a,  
    0x0003c07b53c0a88a,  
    0x0000000000000b36
]

r_from_limbs = limbs_to_int(R52, 52)
print("=" * 60)
print("验证 R52 (R = 2^468 mod p，Montgomery常量)")
print("=" * 60)
print(f"从R52数组重构的R: {r_from_limbs}")
print(f"计算的R:          {R}")
print(f"R52 正确: {r_from_limbs == R}")
if r_from_limbs != R:
    print(f"差值: {r_from_limbs - R}")
    print("\n正确的R52应该是:")
    correct_r52 = int_to_limbs(R, 9, 52)
    print(format_limbs_c(correct_r52))
print()

# 4. 验证 R2_52 (R^2 mod p)
R2 = pow(R, 2, p)
R2_52 = [
    0x0000764ba201b9153,
    0x0000d3f3063f1c72f,
    0x000080de388cb4478,
    0x0000916d2d27754b9,
    0x000075f4427ed08ff,
    0x000012f3ebd53cd48,
    0x0000a27240a49d5f5,
    0x0000a9db74508e56e,
    0x0000000000037fd
]

r2_from_limbs = limbs_to_int(R2_52, 52)
print("=" * 60)
print("验证 R2_52 (R^2 mod p)")
print("=" * 60)
print(f"从R2_52数组重构的R^2: {r2_from_limbs}")
print(f"计算的R^2:            {R2}")
print(f"R2_52 正确: {r2_from_limbs == R2}")
if r2_from_limbs != R2:
    print(f"差值: {r2_from_limbs - R2}")
    print("\n正确的R2_52应该是:")
    correct_r2_52 = int_to_limbs(R2, 9, 52)
    print(format_limbs_c(correct_r2_52))
print()

# 总结
print("=" * 60)
print("总结")
print("=" * 60)
all_correct = (p_from_limbs == p) and (r_from_limbs == R) and (r2_from_limbs == R2)
if all_correct:
    print("[OK] 所有预计算常量都正确！")
else:
    print("[ERROR] 存在错误的常量，请参考上面的详细信息")

