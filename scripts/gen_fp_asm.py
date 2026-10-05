#!/usr/bin/env python3
"""Generate the scalar BMI2/ADX backend for the three POKE primes.

The merged Montgomery loop follows Longa, TCHES 2023, Algorithm 5 (B=1).
The low zero limbs of p+1 are omitted. Accumulator limbs stay in registers
where possible; larger fields cache a spilled limb across adjacent products.
Levels III/V use symmetric squaring with integrated Montgomery reduction.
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
    """Level-I register row: add rdx * src with separate CF/OF chains."""
    assert len(acc) == len(src) + 1 and all(not x.startswith("[") for x in acc)
    s = ["    xor ebp, ebp"]
    for i, word in enumerate(src):
        s += [f"    mulx rbx, rax, {word}",
              f"    adcx {acc[i]}, rax", f"    adox {acc[i + 1]}, rbx"]
    return s + [f"    adcx {acc[-1]}, rbp"]


class AccumulatorRows:
    """Emit rows while tracking the one dirty stack limb cached in rbp.

    Register locations are always current. A stack location may instead live
    in rbp until another spilled limb is needed. MOV preserves both CF and OF.
    Unrolled Level-III/V kernels retain this cache between rows; looped Fp2
    multiplication and direct conversion flush each row.
    Each Montgomery accumulator owns its emitter, so no state crosses kernels.
    """

    def __init__(self, n, keep_cache=False):
        self.n = n
        self.keep_cache = keep_cache
        self.cached = None

    def flush(self):
        if self.cached is None:
            return []
        s = [f"    mov {self.cached}, rbp"]
        self.cached = None
        return s

    def add(self, op, loc, value):
        if not loc.startswith("["):
            return [f"    {op} {loc}, {value}"]
        s = []
        if self.cached != loc:
            s += self.flush() + [f"    mov rbp, {loc}"]
            self.cached = loc
        return s + [f"    {op} rbp, {value}"]

    def row(self, src, acc):
        if self.n == 7:
            return mulrow(src, acc)
        s = ["    xor eax, eax"]
        for i, word in enumerate(src):
            s += [f"    mulx rbx, rax, {word}"]
            s += self.add("adcx", acc[i], "rax")
            s += self.add("adox", acc[i + 1], "rbx")
        # MOV clears the temporary without changing either carry chain.
        s += ["    mov eax, 0"] + self.add("adcx", acc[-1], "rax")
        return s if self.keep_cache else s + self.flush()

    def quotient(self, loc):
        # A consumed low limb need not be written back to its old stack slot.
        if self.cached == loc:
            self.cached = None
            return ["    mov rdx, rbp"]
        return [f"    mov rdx, {loc}"]


def firstrow(src, acc):
    """Initialize a zero accumulator directly, without a low-product chain."""
    if all(not x.startswith("[") for x in acc):
        s = ["    xor eax, eax", f"    mulx {acc[1]}, {acc[0]}, {src[0]}"]
        for i in range(1, len(src)):
            s += [f"    mulx {acc[i+1]}, rbx, {src[i]}", f"    adox {acc[i]}, rbx"]
        return s + [f"    adox {acc[-1]}, rax"]
    s = ["    xor eax, eax"]
    for i, word in enumerate(src):
        s += [f"    mulx rbx, rax, {word}"]
        if i == 0:
            s += [f"    mov {acc[i]}, rax"]
        elif acc[i].startswith("["):
            s += [f"    mov rbp, {acc[i]}", "    adox rbp, rax", f"    mov {acc[i]}, rbp"]
        else:
            s += [f"    adox {acc[i]}, rax"]
        s += [f"    mov {acc[i+1]}, rbx"]
    s += ["    mov eax, 0"]
    if acc[-1].startswith("["):
        s += [f"    mov rbp, {acc[-1]}", "    adox rbp, rax", f"    mov {acc[-1]}, rbp"]
    else:
        s += [f"    adox {acc[-1]}, rax"]
    return s


def montgomery(n, z, rows, base, label=None):
    """Emit n rounds; rows contain (multiplicand words, multiplier words).

    With p < R/8, the one/two-row kernels fit in n+1 words. Before each
    round u < 3p for canonical sum-of-products inputs. Squaring uses raw
    sums below 2p and has u < 3p too. Conversion allows one operand < R.
    Final T < pR gives u < 2p. The consumed low word becomes the new zero
    high word; rotating the location list avoids a physical array shift.
    """
    # Level III borrows the output pointer register for a ninth resident limb.
    # Its enclosing frame reserves 16 bytes for the pointer and final spill.
    extra = n == 11
    spilled = n + 1 - len(REGS) - int(extra)
    acc = [f"[rsp+{base+8*i}]" for i in range(spilled)] + REGS + (["rdi"] if extra else [])
    initial_acc = acc[:]
    emitter = AccumulatorRows(n, keep_cache=extra)
    s = []
    if extra:
        s += [f"    mov [rsp+{base + 8*(n+1)}], rdi"]
    if label:
        # Two rounds per iteration keep Level-V Fp2 multiplication compact.
        assert n == 14
        s += [f"    mov [rsp+{base + 8*(n+1)}], rdi", "    xor edi, edi"]
        for word in acc:
            s.append(f"    mov QWORD PTR {word}, 0" if word.startswith("[") else f"    xor {word}, {word}")
    h = [f"[rip+fp_h+{8*i}]" for i in range(n - z)]
    for j in range(2 if label else n):
        if label and j == 0:
            s += [label + ":"]
        for k, (a, b) in enumerate(rows):
            digit = b[j][:-1] + "+rdi]" if label else b[j]
            s.append(f"    mov rdx, {digit}")
            s += firstrow(a, acc) if not label and j == 0 and k == 0 else emitter.row(a, acc)
        s += emitter.quotient(acc[0])
        acc = acc[1:] + acc[:1]
        s.append(f"    mov QWORD PTR {acc[-1]}, 0" if acc[-1].startswith("[") else f"    xor {acc[-1]}, {acc[-1]}")
        s += emitter.row(h, acc[z - 1:n])
    s += emitter.flush()
    if label:
        # Restore the loop-entry mapping after the two logical rotations.
        # Preserve both wraparound limbs before overwriting any source slot.
        s += [f"    mov rax, {acc[-2]}", f"    mov rbx, {acc[-1]}"]
        for i, dst in enumerate(initial_acc):
            src = acc[i] if i < n - 1 else ("rax" if i == n - 1 else "rbx")
            if src.startswith("[") and dst.startswith("["):
                s += [f"    mov rbp, {src}", f"    mov {dst}, rbp"]
            else:
                s += [f"    mov {dst}, {src}"]
        acc = initial_acc
        s += ["    add rdi, 16", f"    cmp rdi, {8*n}", f"    jne {label}",
              f"    mov rdi, [rsp+{base + 8*(n+1)}]"]
    if extra:
        if "rdi" in acc[:n]:
            slot = f"[rsp+{base + 8*spilled}]"
            s += [f"    mov {slot}, rdi"]
            acc = [slot if word == "rdi" else word for word in acc]
        s += [f"    mov rdi, [rsp+{base + 8*(n+1)}]"]
    return s, acc[:n]


def normalize(acc, dst, register_tail=False):
    # u < 2p. Preserve CF from the last SBB through all conditional moves.
    if register_tail:
        assert len(acc) == 7 and all(not x.startswith("[") for x in acc)
        # Inputs are dead in Fp mul/frommont. Keep originals and trial
        # subtraction results in registers, then store each output only once.
        temps = [r for r in ["rax", "rbx", "rbp", "rcx", "rdx", "rsi"] + REGS if r not in acc][:7]
        s = []
        for i, (word, temp) in enumerate(zip(acc, temps)):
            s += [f"    mov {temp}, {word}", f"    {'sub' if i == 0 else 'sbb'} {temp}, [rip+p+{8*i}]"]
        for word, temp, target in zip(acc, temps, dst):
            s += [f"    cmovc {temp}, {word}", f"    mov {target}, {temp}"]
        return s
    s = ["\n    // Canonicalize u < 2p; select the original on subtraction borrow."]
    for i, word in enumerate(acc):
        op = "sub" if i == 0 else "sbb"
        s += [f"    mov rax, {word}", f"    {op} rax, [rip+p+{8*i}]",
              f"    mov {dst[i]}, rax"]
    for i, word in enumerate(acc):
        s += [f"    mov rax, {dst[i]}", f"    cmovc rax, {word}",
              f"    mov {dst[i]}, rax"]
    return s


def register_addsub(name, n):
    """Hold Level-I/III sums or differences in registers across correction.

    The last source load consumes rsi itself, so exact input/output aliases
    remain valid. Original values are saved in the output only after every
    input has been read. Level III needs four callee-saved registers; Level I
    is a leaf using only caller-saved registers. Level V keeps the stack path.
    """
    assert name in ("fp_add", "fp_sub") and n in (7, 11)
    saved = [] if n == 7 else ["rbx", "rbp", "r12", "r13"]
    regs = ["r8", "r9", "r10", "r11", "rax", "rcx"] + saved + ["rsi"]
    assert len(regs) == n
    s = prologue(name)
    depth = 8
    for reg in saved:
        depth += 8
        s += [f"    push {reg}", f"    .cfi_def_cfa_offset {depth}",
              f"    .cfi_offset {reg}, -{depth}"]
    s += ["    // All inputs are consumed before the first output store; exact aliases are valid."]
    for i, reg in enumerate(regs):
        op = ("add" if i == 0 else "adc") if name == "fp_add" else ("sub" if i == 0 else "sbb")
        s += [f"    mov {reg}, [rsi+{8*i}]", f"    {op} {reg}, [rdx+{8*i}]"]
    if name == "fp_sub":
        s += ["    sbb rdx, rdx"]
    s += ["    // Preserve the original in output while trial correction stays in registers."]
    for i, reg in enumerate(regs):
        s += [f"    mov [rdi+{8*i}], {reg}"]
    for i, reg in enumerate(regs):
        op = ("sub" if i == 0 else "sbb") if name == "fp_add" else ("add" if i == 0 else "adc")
        s += [f"    {op} {reg}, [rip+p+{8*i}]"]
    if name == "fp_sub":
        s += ["    test rdx, rdx"]
    for i, reg in enumerate(regs):
        s += [f"    {'cmovc' if name == 'fp_add' else 'cmovz'} {reg}, [rdi+{8*i}]",
              f"    mov [rdi+{8*i}], {reg}"]
    for reg in reversed(saved):
        depth -= 8
        s += [f"    pop {reg}", f"    .cfi_def_cfa_offset {depth}", f"    .cfi_restore {reg}"]
    return s + ["    ret", "    .cfi_endproc", f".size {name}, .-{name}"]


def simple(n):
    s = []
    frame = (8 * n + 15) // 16 * 16
    for name in ["fp_add", "fp_sub", "fp_neg"]:
        if n in (7, 11) and name in ("fp_add", "fp_sub"):
            s += register_addsub(name, n)
            continue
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


def symmetric_square(n, z):
    """Square with one product per unordered pair and integrated REDC.

    At column k<n, q_k is the low word of a^2 + Q*(p+1). Subtracting
    q_k discards that word without changing the carry to the next column.
    Since p+1 starts at limb z>=2, all q words needed by a column already
    exist. Three words hold each column sum and doubled off-diagonal terms.
    The frame stages both quotient and output words to preserve aliases.
    """
    assert n in (11, 14) and z >= 2
    frame = (16*n + 15) // 16 * 16
    s = prologue("fp_sqr", frame, True)
    s += ["    xor r8d, r8d", "    xor r9d, r9d"]
    for k in range(2*n):
        s += [f"    // Square/REDC column {k}.", "    xor r10d, r10d"]
        pairs = [(i, k-i) for i in range(n) if i < k-i < n]
        if pairs:
            i, j = pairs[0]
            s += ["    xor r13d, r13d", f"    mov rdx, [rsi+{8*i}]",
                  f"    mulx r12, r11, [rsi+{8*j}]"]
            for i, j in pairs[1:]:
                s += [f"    mov rdx, [rsi+{8*i}]", f"    mulx rbx, rax, [rsi+{8*j}]",
                      "    add r11, rax", "    adc r12, rbx", "    adc r13, 0"]
            s += ["    add r11, r11", "    adc r12, r12", "    adc r13, r13",
                  "    add r8, r11", "    adc r9, r12", "    adc r10, r13"]
        if k % 2 == 0 and k // 2 < n:
            s += [f"    mov rdx, [rsi+{8*(k//2)}]", "    mulx rbx, rax, rdx",
                  "    add r8, rax", "    adc r9, rbx", "    adc r10, 0"]
        for j in range(n):
            hi = k - z - j
            if 0 <= hi < n - z:
                s += [f"    mov rdx, [rsp+{8*j}]", f"    mulx rbx, rax, [rip+fp_h+{8*hi}]",
                      "    add r8, rax", "    adc r9, rbx", "    adc r10, 0"]
        s += [f"    mov [rsp+{8*k}], r8", "    mov r8, r9", "    mov r9, r10"]
    s += normalize([f"[rsp+{8*(n+i)}]" for i in range(n)], [f"[rdi+{8*i}]" for i in range(n)])
    return s + epilogue("fp_sqr", frame, True)


def from_montgomery(n, z):
    """Reduce the input directly, without multiplying it by the integer one.

    All input words are loaded before output stores. For any input T<R,
    T<pR and n folds give a value below 2p before the final subtraction.
    This schedule uses eight resident limbs and flushes its cache each row.
    """
    frame = 0 if n == 7 else (8*(n+1) + 15) // 16 * 16
    acc = [f"[rsp+{8*i}]" for i in range(n-7)] + REGS
    emitter = AccumulatorRows(n)
    s = prologue("fp_frommont", frame, True)
    for i, loc in enumerate(acc):
        if i == n:
            s += [f"    mov QWORD PTR {loc}, 0" if loc.startswith("[") else f"    xor {loc}, {loc}"]
        elif loc.startswith("["):
            s += [f"    mov rax, [rsi+{8*i}]", f"    mov {loc}, rax"]
        else:
            s += [f"    mov {loc}, [rsi+{8*i}]"]
    h = [f"[rip+fp_h+{8*i}]" for i in range(n-z)]
    for _ in range(n):
        s += [f"    mov rdx, {acc[0]}"]
        acc = acc[1:] + acc[:1]
        s += [f"    mov QWORD PTR {acc[-1]}, 0" if acc[-1].startswith("[") else f"    xor {acc[-1]}, {acc[-1]}"]
        s += emitter.row(h, acc[z-1:n])
    s += normalize(acc[:n], [f"[rdi+{8*i}]" for i in range(n)], register_tail=n == 7)
    return s + epilogue("fp_frommont", frame, True)


def prime_field(n, z):
    s = simple(n)
    frame = 0 if n == 7 else (8 * (n + 1) + 15) // 16 * 16
    if n == 11:
        frame += 16
    s += prologue("fp_mul", frame, True)
    s += ["    // out=rdi, a=rsi, b=rcx; rdx holds each multiplier limb.", "    mov rcx, rdx"]
    code, acc = montgomery(n, z, [([f"[rsi+{8*i}]" for i in range(n)],
                                   [f"[rcx+{8*i}]" for i in range(n)])], 0)
    s += code + normalize(acc, [f"[rdi+{8*i}]" for i in range(n)], register_tail=n == 7)
    s += epilogue("fp_mul", frame, True)

    if n == 7:
        s += prologue("fp_sqr")
        s += ["    // The integrated multiply beat the separated symmetric-square candidate.",
              "    mov rdx, rsi", "    jmp fp_mul", "    .cfi_endproc", ".size fp_sqr, .-fp_sqr"]
    else:
        s += symmetric_square(n, z)

    s += prologue("fp_tomont")
    # Scan the unrestricted input; keep the multiplicand < p so every
    # intermediate accumulator fits the same n+1-word bound as fp_mul.
    s += ["    mov rdx, rsi", "    lea rsi, [rip+fp_r2]", "    jmp fp_mul",
          "    .cfi_endproc", ".size fp_tomont, .-fp_tomont"]
    s += from_montgomery(n, z)
    s += prologue("fp_mont_setone")
    for i in range(n):
        s += [f"    mov rax, [rip+ONE+{8*i}]", f"    mov [rdi+{8*i}], rax"]
    s += epilogue("fp_mont_setone")
    return s


def extension_square(n, z):
    """Share one expanded product body between the two square components.

    Both factors are below 2p, so T < 4p^2 < pR and one final subtraction
    suffices. Stage every input before either output to preserve aliases.
    The outer frame aligns rsp to 16 bytes before each SysV call.
    """
    assert n in (11, 14)
    frame = (32*n + 15) // 16 * 16 + 8
    s = prologue("fp2_sqr", frame, True)
    s += ["    // Frame: a0+a1, a0-a1+p, 2*a0, a1. All factors are below 2p.",
          "    mov rbx, rdi"]
    for kind in range(3):
        for i in range(n):
            op = ("sub" if i == 0 else "sbb") if kind == 1 else ("add" if i == 0 else "adc")
            rhs = 8*i if kind == 2 else 8*(n+i)
            s += [f"    mov rax, [rsi+{8*i}]", f"    {op} rax, [rsi+{rhs}]",
                  f"    mov [rsp+{8*(kind*n+i)}], rax"]
        if kind == 1:
            for i in range(n):
                op = "add" if i == 0 else "adc"
                s += [f"    mov rax, [rsp+{8*(n+i)}]", f"    {op} rax, [rip+p+{8*i}]",
                      f"    mov [rsp+{8*(n+i)}], rax"]
    for i in range(n):
        s += [f"    mov rax, [rsi+{8*(n+i)}]", f"    mov [rsp+{8*(3*n+i)}], rax"]
    s += ["    // Re=(a0+a1)*(a0-a1+p)/R; Im=(2*a0)*a1/R, both canonical.",
          "    mov rsi, rsp", f"    lea rdx, [rsp+{8*n}]", "    call fp2_product",
          f"    lea rdi, [rbx+{8*n}]", f"    lea rsi, [rsp+{16*n}]",
          f"    lea rdx, [rsp+{24*n}]", "    call fp2_product"]
    s += epilogue("fp2_sqr", frame, True)

    # Private product: a,b < 2p, u < a+p < 3p between rounds, output < p.
    # Keep the public fp_mul input contract canonical; square alone uses this.
    frame = (8*(n+1) + 15) // 16 * 16 + (16 if n == 11 else 0)
    s += ["\n    // Internal Montgomery product: inputs < 2p, output < p.",
          ".hidden fp2_product"] + prologue("fp2_product", frame, True)
    s += ["    mov rcx, rdx"]
    code, acc = montgomery(n, z, [([f"[rsi+{8*i}]" for i in range(n)],
                                  [f"[rcx+{8*i}]" for i in range(n)])], 0)
    s += code + normalize(acc, [f"[rdi+{8*i}]" for i in range(n)])
    return s + epilogue("fp2_product", frame, True)


def extension_field(n, z):
    s = []
    for name in ["fp2_mul", "fp2_sqr"]:
        square = name == "fp2_sqr"
        if square and n != 7:
            s += extension_square(n, z)
            continue
        loop = n == 14 and not square
        slots = 4 if square else 2
        base = slots * n * 8
        frame = (base + (0 if n == 7 else 8*(n+1)) + (8 if loop else 0) + 15) // 16 * 16
        if n == 11:
            frame += 16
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
