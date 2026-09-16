#!/usr/bin/env python3
"""Generate the scalar BMI2/ADX backend for the three POKE primes.

The merged Montgomery loop follows Longa, TCHES 2023, Algorithm 5 (B=1).
The low zero limbs of p+1 are omitted. Level I keeps its accumulator in
registers; larger fields move seven-word windows through a fixed stack frame.
No runtime parameter selection or secret-dependent branches are emitted.
"""

import argparse
from pathlib import Path


REGS = ["r8", "r9", "r10", "r11", "r12", "r13", "r14", "r15"]
SAVED = ["rbx", "rbp", "r12", "r13", "r14", "r15"]


def prologue(name, frame=0, save=False):
    s = [f"\n.p2align 4\n.globl {name}\n.type {name}, @function\n{name}:",
         "    .cfi_startproc"]
    depth = 8
    if save:
        for reg in SAVED:
            depth += 8
            s += [f"    push {reg}", f"    .cfi_def_cfa_offset {depth}",
                  f"    .cfi_offset {reg}, -{depth}"]
    if frame:
        s += [f"    sub rsp, {frame}", f"    .cfi_def_cfa_offset {depth + frame}"]
    return s


def epilogue(name, frame=0, save=False):
    s = []
    depth = 8 + (48 if save else 0)
    if frame:
        s += [f"    add rsp, {frame}", f"    .cfi_def_cfa_offset {depth}"]
    if save:
        for reg in reversed(SAVED):
            depth -= 8
            s += [f"    pop {reg}", f"    .cfi_restore {reg}",
                  f"    .cfi_def_cfa_offset {depth}"]
    return s + ["    ret", "    .cfi_endproc", f".size {name}, .-{name}"]


def mulrow(src, acc):
    """Add rdx * src to acc. CF/OF are the low/high product carry chains.

    rax/rbx are MULX temporaries, rbp is zero. MOV preserves both chains
    across window boundaries. On return CF/OF are any carries beyond acc.
    """
    s = ["    xor ebp, ebp"]
    count = len(src)
    memory = acc[0].startswith("[")
    previous = None
    for start in range(0, count, 7):
        width = min(7, count - start)
        window = REGS[:width + 1] if memory else acc[start:start + width + 1]
        if memory:
            for j, reg in enumerate(window):
                value = previous if j == 0 and previous else acc[start + j]
                if value != reg:
                    s.append(f"    mov {reg}, {value}")
        for j in range(width):
            s += [f"    mulx rbx, rax, {src[start + j]}",
                  f"    adcx {window[j]}, rax", f"    adox {window[j + 1]}, rbx"]
        if start + width == count:
            s.append(f"    adcx {window[-1]}, rbp")
        if memory:
            for j in range(width + (start + width == count)):
                s.append(f"    mov {acc[start + j]}, {window[j]}")
        previous = window[-1]
    return s


def montgomery(n, z, rows, base, label=None):
    """Emit n rounds; rows contain (multiplicand words, multiplier words).

    With p < R/8, the one/two-row kernels fit in n+1 words. Before each
    round u < 3p for canonical sum-of-products inputs. Squaring uses raw
    sums below 2p and has u < 3p too. Conversion allows one operand < R.
    Final T < pR gives u < 2p. The consumed low word becomes the new zero
    high word; rotating the location list avoids a physical array shift.
    """
    acc = REGS[:n + 1] if n == 7 else [f"[rsp+{base + 8*i}]" for i in range(n + 1)]
    s = ["    // Start a new Montgomery accumulator."]
    if label:
        # Only lvl5 Fp2 multiplication needs a loop to keep its code compact.
        # Its frame reserves one word after the accumulator for the output.
        assert n == 14
        s += [f"    mov [rsp+{base + 8*(n+1)}], rdi", "    xor edi, edi"]
    for word in acc:
        s.append(f"    mov QWORD PTR {word}, 0" if word.startswith("[") else f"    xor {word}, {word}")
    h = [f"[rip+fp_h+{8*i}]" for i in range(n - z)]
    for j in range(1 if label else n):
        if label:
            s += [f"\n    // Exactly {n} rounds; rdi is the public limb offset.", label + ":"]
        else:
            s.append(f"\n    // Round {j}: add product rows, then fold q*(p+1) and discard q.")
        for a, b in rows:
            digit = b[0][:-1] + "+rdi]" if label else b[j]
            s.append(f"    mov rdx, {digit}")
            s += mulrow(a, acc)
        s.append(f"    mov rdx, {acc[0]}")
        if label:
            for i in range(n):
                s += [f"    mov r8, {acc[i+1]}", f"    mov {acc[i]}, r8"]
        else:
            acc = acc[1:] + acc[:1]
        if n == 7:
            s.append(f"    xor {acc[-1]}, {acc[-1]}")
        else:
            s.append(f"    mov QWORD PTR {acc[-1]}, 0")
        s += mulrow(h, acc[z - 1:n])
    if label:
        s += ["    add rdi, 8", f"    cmp rdi, {8*n}", f"    jne {label}",
              f"    mov rdi, [rsp+{base + 8*(n+1)}]"]
    return s, acc[:n]


def normalize(acc, dst):
    # u < 2p. Preserve CF from the last SBB through all conditional moves.
    s = ["\n    // Canonicalize u < 2p; select the original on subtraction borrow."]
    for i, word in enumerate(acc):
        op = "sub" if i == 0 else "sbb"
        s += [f"    mov rax, {word}", f"    {op} rax, [rip+p+{8*i}]",
              f"    mov {dst[i]}, rax"]
    for i, word in enumerate(acc):
        s += [f"    mov rax, {dst[i]}", f"    cmovc rax, {word}",
              f"    mov {dst[i]}, rax"]
    return s


def simple(n):
    s = []
    frame = (8 * n + 15) // 16 * 16
    for name in ["fp_add", "fp_sub", "fp_neg"]:
        s += prologue(name, frame)
        s.append("    // Canonical inputs; the unreduced result is saved in the frame.")
        for i in range(n):
            if name == "fp_neg":
                s.append(f"    mov rax, [rip+p+{8*i}]")
                src, op = f"[rsi+{8*i}]", "sub" if i == 0 else "sbb"
            else:
                s.append(f"    mov rax, [rsi+{8*i}]")
                src = f"[rdx+{8*i}]"
                op = ("add" if i == 0 else "adc") if name == "fp_add" else ("sub" if i == 0 else "sbb")
            s += [f"    {op} rax, {src}", f"    mov [rsp+{8*i}], rax"]
        if name == "fp_sub":
            # Form both wrapped a-b and a-b+p. CF from the first pass is
            # materialized before the second addition overwrites the flags.
            s += ["    sbb rdx, rdx"]
            for i in range(n):
                op = "add" if i == 0 else "adc"
                s += [f"    mov rax, [rsp+{8*i}]", f"    {op} rax, [rip+p+{8*i}]",
                      f"    mov [rdi+{8*i}], rax"]
            s.append("    test rdx, rdx")
            for i in range(n):
                s += [f"    mov rax, [rdi+{8*i}]", f"    cmovz rax, [rsp+{8*i}]",
                      f"    mov [rdi+{8*i}], rax"]
        else:
            s += normalize([f"[rsp+{8*i}]" for i in range(n)], [f"[rdi+{8*i}]" for i in range(n)])
        s += epilogue(name, frame)

    s += prologue("fp_half", frame)
    s += ["    // (a + (a&1)*p)/2 < p, also for a in Montgomery form.",
          "    mov rdx, [rsi]", "    and edx, 1", "    neg rdx"]
    for i in range(n):
        s += [f"    mov rax, [rip+p+{8*i}]", "    and rax, rdx", f"    mov [rsp+{8*i}], rax"]
    for i in range(n):
        op = "add" if i == 0 else "adc"
        s += [f"    mov rax, [rsi+{8*i}]", f"    {op} rax, [rsp+{8*i}]", f"    mov [rdi+{8*i}], rax"]
    for i in range(n):
        s.append(f"    mov rax, [rdi+{8*i}]")
        if i + 1 < n:
            s += [f"    mov rdx, [rdi+{8*(i+1)}]", "    shrd rax, rdx, 1"]
        else:
            s.append("    shr rax, 1")
        s.append(f"    mov [rdi+{8*i}], rax")
    s += epilogue("fp_half", frame)
    return s


def prime_field(n, z):
    s = simple(n)
    frame = 0 if n == 7 else (8 * (n + 1) + 15) // 16 * 16
    s += prologue("fp_mul", frame, True)
    s += ["    // out=rdi, a=rsi, b=rcx; rdx holds each multiplier limb.", "    mov rcx, rdx"]
    code, acc = montgomery(n, z, [([f"[rsi+{8*i}]" for i in range(n)],
                                   [f"[rcx+{8*i}]" for i in range(n)])], 0)
    s += code + normalize(acc, [f"[rdi+{8*i}]" for i in range(n)])
    s += epilogue("fp_mul", frame, True)

    s += prologue("fp_sqr")
    s += ["    // The integrated multiply beat the separated symmetric-square candidate.",
          "    mov rdx, rsi", "    jmp fp_mul", "    .cfi_endproc", ".size fp_sqr, .-fp_sqr"]

    for name, constant in [("fp_tomont", "fp_r2"), ("fp_frommont", "fp_unit")]:
        s += prologue(name)
        # Scan the unrestricted input; keep the multiplicand < p so every
        # intermediate accumulator fits the same n+1-word bound as fp_mul.
        s += ["    mov rdx, rsi", f"    lea rsi, [rip+{constant}]", "    jmp fp_mul", "    .cfi_endproc", f".size {name}, .-{name}"]
    s += prologue("fp_mont_setone")
    for i in range(n):
        s += [f"    mov rax, [rip+ONE+{8*i}]", f"    mov [rdi+{8*i}], rax"]
    s += epilogue("fp_mont_setone")
    return s


def extension_field(n, z):
    s = []
    for name in ["fp2_mul", "fp2_sqr"]:
        square = name == "fp2_sqr"
        loop = n == 14 and not square
        slots = 4 if square else 2
        base = slots * n * 8
        frame = (base + (0 if n == 7 else 8*(n+1)) + (8 if loop else 0) + 15) // 16 * 16
        s += prologue(name, frame, True)
        ar = [f"[rsi+{8*i}]" for i in range(n)]
        ai = [f"[rsi+{8*(n+i)}]" for i in range(n)]
        real = [f"[rsp+{8*((slots-1)*n+i)}]" for i in range(n)]
        if square:
            s.append("    // Frame: a0+a1, a0-a1+p, 2*a0, saved real part, accumulator.")
            for kind in range(3):
                for i in range(n):
                    op = ("sub" if i == 0 else "sbb") if kind == 1 else ("add" if i == 0 else "adc")
                    rhs = ar[i] if kind == 2 else ai[i]
                    s += [f"    mov rax, {ar[i]}", f"    {op} rax, {rhs}", f"    mov [rsp+{8*(kind*n+i)}], rax"]
                if kind == 1:
                    for i in range(n):
                        op = "add" if i == 0 else "adc"
                        s += [f"    mov rax, [rsp+{8*(n+i)}]", f"    {op} rax, [rip+p+{8*i}]", f"    mov [rsp+{8*(n+i)}], rax"]
            real_rows = [([f"[rsp+{8*i}]" for i in range(n)], [f"[rsp+{8*(n+i)}]" for i in range(n)])]
            imag_rows = [(ai, [f"[rsp+{8*(2*n+i)}]" for i in range(n)])]
        else:
            s += ["    // Frame: p-b1, saved real part, accumulator. Inputs remain intact.", "    mov rcx, rdx"]
            for i in range(n):
                op = "sub" if i == 0 else "sbb"
                s += [f"    mov rax, [rip+p+{8*i}]", f"    {op} rax, [rcx+{8*(n+i)}]", f"    mov [rsp+{8*i}], rax"]
            br = [f"[rcx+{8*i}]" for i in range(n)]
            bi = [f"[rcx+{8*(n+i)}]" for i in range(n)]
            real_rows = [(ar, br), (ai, [f"[rsp+{8*i}]" for i in range(n)])]
            imag_rows = [(ar, bi), (ai, br)]
        s.append("\n    // Real component; postpone output writes to permit all input aliases.")
        code, acc = montgomery(n, z, real_rows, base, ".Lfp2_mul_re" if loop else None)
        s += code + normalize(acc, real)
        s.append("\n    // Imaginary component; both inputs have been consumed before the store.")
        code, acc = montgomery(n, z, imag_rows, base, ".Lfp2_mul_im" if loop else None)
        s += code + normalize(acc, [f"[rdi+{8*(n+i)}]" for i in range(n)])
        for i in range(n):
            s += [f"    mov rax, {real[i]}", f"    mov [rdi+{8*i}], rax"]
        s += epilogue(name, frame, True)
    return s


def generate(root, output, check):
    ok = True
    for level in [1, 3, 5]:
        variant = f"poke_lvl{level}"
        params = (root / "src/precomp/ref" / variant / "poke_parameters.txt").read_text()
        p = int(next(line.split("=", 1)[1].strip() for line in params.splitlines() if line.startswith("p =")), 0)
        n = (p.bit_length() + 63) // 64
        e = ((p+1) & -(p+1)).bit_length() - 1
        z = e // 64
        r = 1 << (64*n)
        assert z > 0 and 8*p < r
        constants = ["/* Generated by scripts/gen_fp_asm.py. */", "#include <fp.h>", ""]
        for name, value, count in [("p", p, n), ("ONE", r % p, n), ("ZERO", 0, n),
                                    ("fp_r2", r*r % p, n), ("fp_unit", 1, n),
                                    ("fp_h", (p+1) >> (64*z), n-z)]:
            constants.append(f"const uint64_t {name}[{count}] = {{")
            constants += [f"    UINT64_C(0x{(value >> (64*i)) & ((1 << 64)-1):016x}){',' if i+1<count else ''}" for i in range(count)]
            constants += ["};", ""]
        header = ["/* Generated by scripts/gen_fp_asm.py; edit the generator.",
                  f" * {variant}: n={n}, p+1=2^{64*z}*h, h has {n-z} limbs.",
                  " * SysV AMD64, BMI2+ADX. Public outputs are canonical; exact",
                  " * output/input aliasing is supported. No SIMD arithmetic.",
                  " */", ".intel_syntax noprefix", ".text", ".hidden p, ONE, fp_h, fp_r2, fp_unit"]
        files = {"constants.c": "\n".join(constants),
                 "fp.S": "\n".join(header + prime_field(n, z) + ['\n.section .note.GNU-stack,"",@progbits', ""]),
                 "fp2.S": "\n".join(header + extension_field(n, z) + ['\n.section .note.GNU-stack,"",@progbits', ""])}
        for name, content in files.items():
            path = output / variant / name
            if check:
                if not path.exists() or path.read_text() != content:
                    print(f"out of date: {path}")
                    ok = False
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)
    return ok


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=root / "src/gf/asm")
    parser.add_argument("--check", action="store_true", help="check committed output without rewriting it")
    args = parser.parse_args()
    raise SystemExit(0 if generate(root, args.output, args.check) else 1)
