/* n=7, p+1=2^128*h; h has 5 limbs.
 * Outputs in [0,p); exact aliases are supported.
 */
.intel_syntax noprefix
.text
.hidden p, ONE, fp_h, fp_r2, fp_unit

.p2align 4
.globl fp2_mul
.type fp2_mul, @function
fp2_mul:
    .cfi_startproc
    push rbx
    .cfi_def_cfa_offset 16
    .cfi_offset rbx, -16
    push rbp
    .cfi_def_cfa_offset 24
    .cfi_offset rbp, -24
    push r12
    .cfi_def_cfa_offset 32
    .cfi_offset r12, -32
    push r13
    .cfi_def_cfa_offset 40
    .cfi_offset r13, -40
    push r14
    .cfi_def_cfa_offset 48
    .cfi_offset r14, -48
    push r15
    .cfi_def_cfa_offset 56
    .cfi_offset r15, -56
    sub rsp, 112
    .cfi_def_cfa_offset 168
    // Frame: p-b1, saved real part, accumulator. Inputs remain intact.
    mov rcx, rdx
    mov rax, [rip+p+0]
    sub rax, [rcx+56]
    mov [rsp+0], rax
    mov rax, [rip+p+8]
    sbb rax, [rcx+64]
    mov [rsp+8], rax
    mov rax, [rip+p+16]
    sbb rax, [rcx+72]
    mov [rsp+16], rax
    mov rax, [rip+p+24]
    sbb rax, [rcx+80]
    mov [rsp+24], rax
    mov rax, [rip+p+32]
    sbb rax, [rcx+88]
    mov [rsp+32], rax
    mov rax, [rip+p+40]
    sbb rax, [rcx+96]
    mov [rsp+40], rax
    mov rax, [rip+p+48]
    sbb rax, [rcx+104]
    mov [rsp+48], rax

    // Real component; postpone output writes to permit all input aliases.
    mov rdx, [rcx+0]
    xor eax, eax
    mulx r9, r8, [rsi+0]
    mulx r10, rbx, [rsi+8]
    adox r9, rbx
    mulx r11, rbx, [rsi+16]
    adox r10, rbx
    mulx r12, rbx, [rsi+24]
    adox r11, rbx
    mulx r13, rbx, [rsi+32]
    adox r12, rbx
    mulx r14, rbx, [rsi+40]
    adox r13, rbx
    mulx r15, rbx, [rsi+48]
    adox r14, rbx
    adox r15, rax
    mov rdx, [rsp+0]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+64]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+72]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+80]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, r8
    xor r8, r8
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, [rcx+8]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+8]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+16]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+24]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+32]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+40]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+48]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rsp+8]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+64]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+72]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+80]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, r9
    xor r9, r9
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rcx+16]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+32]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+40]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+48]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rsp+16]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+64]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+72]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+80]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, r10
    xor r10, r10
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rcx+24]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+32]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+48]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rsp+24]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+64]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+72]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+80]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+88]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, r11
    xor r11, r11
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rcx+32]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+32]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+40]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+48]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rsp+32]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+64]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+72]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+80]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+88]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+96]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+104]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, r12
    xor r12, r12
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rcx+40]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+32]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+40]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+48]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rsp+40]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+72]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+88]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+96]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+104]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, r13
    xor r13, r13
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rcx+48]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+32]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+40]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+48]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, [rsp+48]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+64]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+72]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+80]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, r14
    xor r14, r14
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, r15
    sub rax, [rip+p+0]
    mov [rsp+56], rax
    mov rax, r8
    sbb rax, [rip+p+8]
    mov [rsp+64], rax
    mov rax, r9
    sbb rax, [rip+p+16]
    mov [rsp+72], rax
    mov rax, r10
    sbb rax, [rip+p+24]
    mov [rsp+80], rax
    mov rax, r11
    sbb rax, [rip+p+32]
    mov [rsp+88], rax
    mov rax, r12
    sbb rax, [rip+p+40]
    mov [rsp+96], rax
    mov rax, r13
    sbb rax, [rip+p+48]
    mov [rsp+104], rax
    mov rax, [rsp+56]
    cmovc rax, r15
    mov [rsp+56], rax
    mov rax, [rsp+64]
    cmovc rax, r8
    mov [rsp+64], rax
    mov rax, [rsp+72]
    cmovc rax, r9
    mov [rsp+72], rax
    mov rax, [rsp+80]
    cmovc rax, r10
    mov [rsp+80], rax
    mov rax, [rsp+88]
    cmovc rax, r11
    mov [rsp+88], rax
    mov rax, [rsp+96]
    cmovc rax, r12
    mov [rsp+96], rax
    mov rax, [rsp+104]
    cmovc rax, r13
    mov [rsp+104], rax

    // Imaginary component; both inputs have been consumed before the store.
    mov rdx, [rcx+56]
    xor eax, eax
    mulx r9, r8, [rsi+0]
    mulx r10, rbx, [rsi+8]
    adox r9, rbx
    mulx r11, rbx, [rsi+16]
    adox r10, rbx
    mulx r12, rbx, [rsi+24]
    adox r11, rbx
    mulx r13, rbx, [rsi+32]
    adox r12, rbx
    mulx r14, rbx, [rsi+40]
    adox r13, rbx
    mulx r15, rbx, [rsi+48]
    adox r14, rbx
    adox r15, rax
    mov rdx, [rcx+0]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+64]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+72]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+80]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, r8
    xor r8, r8
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, [rcx+64]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+8]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+16]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+24]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+32]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+40]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+48]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rcx+8]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+64]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+72]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+80]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, r9
    xor r9, r9
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rcx+72]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+32]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+40]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+48]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rcx+16]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+64]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+72]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+80]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, r10
    xor r10, r10
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rcx+80]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+32]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+48]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rcx+24]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+64]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+72]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+80]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+88]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, r11
    xor r11, r11
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rcx+88]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+32]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+40]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+48]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rcx+32]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+64]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+72]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+80]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+88]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+96]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+104]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, r12
    xor r12, r12
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rcx+96]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+32]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+40]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+48]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rcx+40]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+72]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+88]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+96]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+104]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, r13
    xor r13, r13
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rcx+104]
    xor ebp, ebp
    mulx rbx, rax, [rsi+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+32]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+40]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+48]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, [rcx+48]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+64]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+72]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+80]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, r14
    xor r14, r14
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, r15
    sub rax, [rip+p+0]
    mov [rdi+56], rax
    mov rax, r8
    sbb rax, [rip+p+8]
    mov [rdi+64], rax
    mov rax, r9
    sbb rax, [rip+p+16]
    mov [rdi+72], rax
    mov rax, r10
    sbb rax, [rip+p+24]
    mov [rdi+80], rax
    mov rax, r11
    sbb rax, [rip+p+32]
    mov [rdi+88], rax
    mov rax, r12
    sbb rax, [rip+p+40]
    mov [rdi+96], rax
    mov rax, r13
    sbb rax, [rip+p+48]
    mov [rdi+104], rax
    mov rax, [rdi+56]
    cmovc rax, r15
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, r8
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, r9
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, r10
    mov [rdi+80], rax
    mov rax, [rdi+88]
    cmovc rax, r11
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, r12
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, r13
    mov [rdi+104], rax
    mov rax, [rsp+56]
    mov [rdi+0], rax
    mov rax, [rsp+64]
    mov [rdi+8], rax
    mov rax, [rsp+72]
    mov [rdi+16], rax
    mov rax, [rsp+80]
    mov [rdi+24], rax
    mov rax, [rsp+88]
    mov [rdi+32], rax
    mov rax, [rsp+96]
    mov [rdi+40], rax
    mov rax, [rsp+104]
    mov [rdi+48], rax
    add rsp, 112
    .cfi_def_cfa_offset 56
    pop r15
    .cfi_restore r15
    .cfi_def_cfa_offset 48
    pop r14
    .cfi_restore r14
    .cfi_def_cfa_offset 40
    pop r13
    .cfi_restore r13
    .cfi_def_cfa_offset 32
    pop r12
    .cfi_restore r12
    .cfi_def_cfa_offset 24
    pop rbp
    .cfi_restore rbp
    .cfi_def_cfa_offset 16
    pop rbx
    .cfi_restore rbx
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp2_mul, .-fp2_mul

.p2align 4
.globl fp2_sqr
.type fp2_sqr, @function
fp2_sqr:
    .cfi_startproc
    push rbx
    .cfi_def_cfa_offset 16
    .cfi_offset rbx, -16
    push rbp
    .cfi_def_cfa_offset 24
    .cfi_offset rbp, -24
    push r12
    .cfi_def_cfa_offset 32
    .cfi_offset r12, -32
    push r13
    .cfi_def_cfa_offset 40
    .cfi_offset r13, -40
    push r14
    .cfi_def_cfa_offset 48
    .cfi_offset r14, -48
    push r15
    .cfi_def_cfa_offset 56
    .cfi_offset r15, -56
    sub rsp, 224
    .cfi_def_cfa_offset 280
    // Frame: a0+a1, a0-a1+p, 2*a0, saved real part, accumulator.
    mov rax, [rsi+0]
    add rax, [rsi+56]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    adc rax, [rsi+64]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    adc rax, [rsi+72]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    adc rax, [rsi+80]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    adc rax, [rsi+88]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    adc rax, [rsi+96]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    adc rax, [rsi+104]
    mov [rsp+48], rax
    mov rax, [rsi+0]
    sub rax, [rsi+56]
    mov [rsp+56], rax
    mov rax, [rsi+8]
    sbb rax, [rsi+64]
    mov [rsp+64], rax
    mov rax, [rsi+16]
    sbb rax, [rsi+72]
    mov [rsp+72], rax
    mov rax, [rsi+24]
    sbb rax, [rsi+80]
    mov [rsp+80], rax
    mov rax, [rsi+32]
    sbb rax, [rsi+88]
    mov [rsp+88], rax
    mov rax, [rsi+40]
    sbb rax, [rsi+96]
    mov [rsp+96], rax
    mov rax, [rsi+48]
    sbb rax, [rsi+104]
    mov [rsp+104], rax
    mov rax, [rsp+56]
    add rax, [rip+p+0]
    mov [rsp+56], rax
    mov rax, [rsp+64]
    adc rax, [rip+p+8]
    mov [rsp+64], rax
    mov rax, [rsp+72]
    adc rax, [rip+p+16]
    mov [rsp+72], rax
    mov rax, [rsp+80]
    adc rax, [rip+p+24]
    mov [rsp+80], rax
    mov rax, [rsp+88]
    adc rax, [rip+p+32]
    mov [rsp+88], rax
    mov rax, [rsp+96]
    adc rax, [rip+p+40]
    mov [rsp+96], rax
    mov rax, [rsp+104]
    adc rax, [rip+p+48]
    mov [rsp+104], rax
    mov rax, [rsi+0]
    add rax, [rsi+0]
    mov [rsp+112], rax
    mov rax, [rsi+8]
    adc rax, [rsi+8]
    mov [rsp+120], rax
    mov rax, [rsi+16]
    adc rax, [rsi+16]
    mov [rsp+128], rax
    mov rax, [rsi+24]
    adc rax, [rsi+24]
    mov [rsp+136], rax
    mov rax, [rsi+32]
    adc rax, [rsi+32]
    mov [rsp+144], rax
    mov rax, [rsi+40]
    adc rax, [rsi+40]
    mov [rsp+152], rax
    mov rax, [rsi+48]
    adc rax, [rsi+48]
    mov [rsp+160], rax

    // Real component; postpone output writes to permit all input aliases.
    mov rdx, [rsp+56]
    xor eax, eax
    mulx r9, r8, [rsp+0]
    mulx r10, rbx, [rsp+8]
    adox r9, rbx
    mulx r11, rbx, [rsp+16]
    adox r10, rbx
    mulx r12, rbx, [rsp+24]
    adox r11, rbx
    mulx r13, rbx, [rsp+32]
    adox r12, rbx
    mulx r14, rbx, [rsp+40]
    adox r13, rbx
    mulx r15, rbx, [rsp+48]
    adox r14, rbx
    adox r15, rax
    mov rdx, r8
    xor r8, r8
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, [rsp+64]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsp+8]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsp+16]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsp+24]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsp+32]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsp+40]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+48]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, r9
    xor r9, r9
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rsp+72]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsp+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsp+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsp+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsp+32]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+40]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsp+48]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, r10
    xor r10, r10
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rsp+80]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsp+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsp+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsp+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+32]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsp+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsp+48]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, r11
    xor r11, r11
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rsp+88]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsp+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsp+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsp+32]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsp+40]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsp+48]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, r12
    xor r12, r12
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rsp+96]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsp+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsp+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsp+32]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsp+40]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsp+48]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, r13
    xor r13, r13
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rsp+104]
    xor ebp, ebp
    mulx rbx, rax, [rsp+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsp+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsp+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsp+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsp+32]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsp+40]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsp+48]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, r14
    xor r14, r14
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, r15
    sub rax, [rip+p+0]
    mov [rsp+168], rax
    mov rax, r8
    sbb rax, [rip+p+8]
    mov [rsp+176], rax
    mov rax, r9
    sbb rax, [rip+p+16]
    mov [rsp+184], rax
    mov rax, r10
    sbb rax, [rip+p+24]
    mov [rsp+192], rax
    mov rax, r11
    sbb rax, [rip+p+32]
    mov [rsp+200], rax
    mov rax, r12
    sbb rax, [rip+p+40]
    mov [rsp+208], rax
    mov rax, r13
    sbb rax, [rip+p+48]
    mov [rsp+216], rax
    mov rax, [rsp+168]
    cmovc rax, r15
    mov [rsp+168], rax
    mov rax, [rsp+176]
    cmovc rax, r8
    mov [rsp+176], rax
    mov rax, [rsp+184]
    cmovc rax, r9
    mov [rsp+184], rax
    mov rax, [rsp+192]
    cmovc rax, r10
    mov [rsp+192], rax
    mov rax, [rsp+200]
    cmovc rax, r11
    mov [rsp+200], rax
    mov rax, [rsp+208]
    cmovc rax, r12
    mov [rsp+208], rax
    mov rax, [rsp+216]
    cmovc rax, r13
    mov [rsp+216], rax

    // Imaginary component; both inputs have been consumed before the store.
    mov rdx, [rsp+112]
    xor eax, eax
    mulx r9, r8, [rsi+56]
    mulx r10, rbx, [rsi+64]
    adox r9, rbx
    mulx r11, rbx, [rsi+72]
    adox r10, rbx
    mulx r12, rbx, [rsi+80]
    adox r11, rbx
    mulx r13, rbx, [rsi+88]
    adox r12, rbx
    mulx r14, rbx, [rsi+96]
    adox r13, rbx
    mulx r15, rbx, [rsi+104]
    adox r14, rbx
    adox r15, rax
    mov rdx, r8
    xor r8, r8
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r14, rax
    adox r15, rbx
    adcx r15, rbp
    mov rdx, [rsp+120]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+64]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+72]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+80]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, r9
    xor r9, r9
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r15, rax
    adox r8, rbx
    adcx r8, rbp
    mov rdx, [rsp+128]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+64]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+72]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+80]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, r10
    xor r10, r10
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    adcx r9, rbp
    mov rdx, [rsp+136]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+64]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+72]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+80]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+88]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, r11
    xor r11, r11
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    adcx r10, rbp
    mov rdx, [rsp+144]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+64]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+72]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+80]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+88]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+96]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+104]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, r12
    xor r12, r12
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r10, rax
    adox r11, rbx
    adcx r11, rbp
    mov rdx, [rsp+152]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+72]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+88]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+96]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+104]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, r13
    xor r13, r13
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r11, rax
    adox r12, rbx
    adcx r12, rbp
    mov rdx, [rsp+160]
    xor ebp, ebp
    mulx rbx, rax, [rsi+56]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+64]
    adcx r15, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+72]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+80]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp
    mov rdx, r14
    xor r14, r14
    xor ebp, ebp
    mulx rbx, rax, [rip+fp_h+0]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r12, rax
    adox r13, rbx
    adcx r13, rbp

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, r15
    sub rax, [rip+p+0]
    mov [rdi+56], rax
    mov rax, r8
    sbb rax, [rip+p+8]
    mov [rdi+64], rax
    mov rax, r9
    sbb rax, [rip+p+16]
    mov [rdi+72], rax
    mov rax, r10
    sbb rax, [rip+p+24]
    mov [rdi+80], rax
    mov rax, r11
    sbb rax, [rip+p+32]
    mov [rdi+88], rax
    mov rax, r12
    sbb rax, [rip+p+40]
    mov [rdi+96], rax
    mov rax, r13
    sbb rax, [rip+p+48]
    mov [rdi+104], rax
    mov rax, [rdi+56]
    cmovc rax, r15
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, r8
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, r9
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, r10
    mov [rdi+80], rax
    mov rax, [rdi+88]
    cmovc rax, r11
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, r12
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, r13
    mov [rdi+104], rax
    mov rax, [rsp+168]
    mov [rdi+0], rax
    mov rax, [rsp+176]
    mov [rdi+8], rax
    mov rax, [rsp+184]
    mov [rdi+16], rax
    mov rax, [rsp+192]
    mov [rdi+24], rax
    mov rax, [rsp+200]
    mov [rdi+32], rax
    mov rax, [rsp+208]
    mov [rdi+40], rax
    mov rax, [rsp+216]
    mov [rdi+48], rax
    add rsp, 224
    .cfi_def_cfa_offset 56
    pop r15
    .cfi_restore r15
    .cfi_def_cfa_offset 48
    pop r14
    .cfi_restore r14
    .cfi_def_cfa_offset 40
    pop r13
    .cfi_restore r13
    .cfi_def_cfa_offset 32
    pop r12
    .cfi_restore r12
    .cfi_def_cfa_offset 24
    pop rbp
    .cfi_restore rbp
    .cfi_def_cfa_offset 16
    pop rbx
    .cfi_restore rbx
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp2_sqr, .-fp2_sqr

.section .note.GNU-stack,"",@progbits
