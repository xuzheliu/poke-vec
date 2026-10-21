/* n=7, p+1=2^128*h; h has 5 limbs.
 * Outputs in [0,p); exact aliases are supported.
 */
.intel_syntax noprefix
.text
.hidden p, ONE, fp_h, fp_r2, fp_unit

.p2align 4
.globl fp_add
.type fp_add, @function
fp_add:
    .cfi_startproc
    // All inputs are consumed before the first output store; exact aliases are valid.
    mov r8, [rsi+0]
    add r8, [rdx+0]
    mov r9, [rsi+8]
    adc r9, [rdx+8]
    mov r10, [rsi+16]
    adc r10, [rdx+16]
    mov r11, [rsi+24]
    adc r11, [rdx+24]
    mov rax, [rsi+32]
    adc rax, [rdx+32]
    mov rcx, [rsi+40]
    adc rcx, [rdx+40]
    mov rsi, [rsi+48]
    adc rsi, [rdx+48]
    // Preserve the original in output while trial correction stays in registers.
    mov [rdi+0], r8
    mov [rdi+8], r9
    mov [rdi+16], r10
    mov [rdi+24], r11
    mov [rdi+32], rax
    mov [rdi+40], rcx
    mov [rdi+48], rsi
    sub r8, [rip+p+0]
    sbb r9, [rip+p+8]
    sbb r10, [rip+p+16]
    sbb r11, [rip+p+24]
    sbb rax, [rip+p+32]
    sbb rcx, [rip+p+40]
    sbb rsi, [rip+p+48]
    cmovc r8, [rdi+0]
    mov [rdi+0], r8
    cmovc r9, [rdi+8]
    mov [rdi+8], r9
    cmovc r10, [rdi+16]
    mov [rdi+16], r10
    cmovc r11, [rdi+24]
    mov [rdi+24], r11
    cmovc rax, [rdi+32]
    mov [rdi+32], rax
    cmovc rcx, [rdi+40]
    mov [rdi+40], rcx
    cmovc rsi, [rdi+48]
    mov [rdi+48], rsi
    ret
    .cfi_endproc
.size fp_add, .-fp_add

.p2align 4
.globl fp_sub
.type fp_sub, @function
fp_sub:
    .cfi_startproc
    // All inputs are consumed before the first output store; exact aliases are valid.
    mov r8, [rsi+0]
    sub r8, [rdx+0]
    mov r9, [rsi+8]
    sbb r9, [rdx+8]
    mov r10, [rsi+16]
    sbb r10, [rdx+16]
    mov r11, [rsi+24]
    sbb r11, [rdx+24]
    mov rax, [rsi+32]
    sbb rax, [rdx+32]
    mov rcx, [rsi+40]
    sbb rcx, [rdx+40]
    mov rsi, [rsi+48]
    sbb rsi, [rdx+48]
    sbb rdx, rdx
    // Preserve the original in output while trial correction stays in registers.
    mov [rdi+0], r8
    mov [rdi+8], r9
    mov [rdi+16], r10
    mov [rdi+24], r11
    mov [rdi+32], rax
    mov [rdi+40], rcx
    mov [rdi+48], rsi
    add r8, [rip+p+0]
    adc r9, [rip+p+8]
    adc r10, [rip+p+16]
    adc r11, [rip+p+24]
    adc rax, [rip+p+32]
    adc rcx, [rip+p+40]
    adc rsi, [rip+p+48]
    test rdx, rdx
    cmovz r8, [rdi+0]
    mov [rdi+0], r8
    cmovz r9, [rdi+8]
    mov [rdi+8], r9
    cmovz r10, [rdi+16]
    mov [rdi+16], r10
    cmovz r11, [rdi+24]
    mov [rdi+24], r11
    cmovz rax, [rdi+32]
    mov [rdi+32], rax
    cmovz rcx, [rdi+40]
    mov [rdi+40], rcx
    cmovz rsi, [rdi+48]
    mov [rdi+48], rsi
    ret
    .cfi_endproc
.size fp_sub, .-fp_sub

.p2align 4
.globl fp_neg
.type fp_neg, @function
fp_neg:
    .cfi_startproc
    sub rsp, 64
    .cfi_def_cfa_offset 72
    // Canonical inputs; the unreduced result is saved in the frame.
    mov rax, [rip+p+0]
    sub rax, [rsi+0]
    mov [rsp+0], rax
    mov rax, [rip+p+8]
    sbb rax, [rsi+8]
    mov [rsp+8], rax
    mov rax, [rip+p+16]
    sbb rax, [rsi+16]
    mov [rsp+16], rax
    mov rax, [rip+p+24]
    sbb rax, [rsi+24]
    mov [rsp+24], rax
    mov rax, [rip+p+32]
    sbb rax, [rsi+32]
    mov [rsp+32], rax
    mov rax, [rip+p+40]
    sbb rax, [rsi+40]
    mov [rsp+40], rax
    mov rax, [rip+p+48]
    sbb rax, [rsi+48]
    mov [rsp+48], rax

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+0]
    sub rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+8]
    sbb rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+16]
    sbb rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+24]
    sbb rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, [rsp+32]
    sbb rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, [rsp+40]
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+48]
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rdi+0]
    cmovc rax, [rsp+0]
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovc rax, [rsp+8]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovc rax, [rsp+16]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovc rax, [rsp+24]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovc rax, [rsp+32]
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovc rax, [rsp+40]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, [rsp+48]
    mov [rdi+48], rax
    add rsp, 64
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_neg, .-fp_neg

.p2align 4
.globl fp_half
.type fp_half, @function
fp_half:
    .cfi_startproc
    sub rsp, 64
    .cfi_def_cfa_offset 72
    // (a + (a&1)*p)/2 < p, also for a in Montgomery form.
    mov rdx, [rsi]
    and edx, 1
    neg rdx
    mov rax, [rip+p+0]
    and rax, rdx
    mov [rsp+0], rax
    mov rax, [rip+p+8]
    and rax, rdx
    mov [rsp+8], rax
    mov rax, [rip+p+16]
    and rax, rdx
    mov [rsp+16], rax
    mov rax, [rip+p+24]
    and rax, rdx
    mov [rsp+24], rax
    mov rax, [rip+p+32]
    and rax, rdx
    mov [rsp+32], rax
    mov rax, [rip+p+40]
    and rax, rdx
    mov [rsp+40], rax
    mov rax, [rip+p+48]
    and rax, rdx
    mov [rsp+48], rax
    mov rax, [rsi+0]
    add rax, [rsp+0]
    mov [rdi+0], rax
    mov rax, [rsi+8]
    adc rax, [rsp+8]
    mov [rdi+8], rax
    mov rax, [rsi+16]
    adc rax, [rsp+16]
    mov [rdi+16], rax
    mov rax, [rsi+24]
    adc rax, [rsp+24]
    mov [rdi+24], rax
    mov rax, [rsi+32]
    adc rax, [rsp+32]
    mov [rdi+32], rax
    mov rax, [rsi+40]
    adc rax, [rsp+40]
    mov [rdi+40], rax
    mov rax, [rsi+48]
    adc rax, [rsp+48]
    mov [rdi+48], rax
    mov rax, [rdi+0]
    mov rdx, [rdi+8]
    shrd rax, rdx, 1
    mov [rdi+0], rax
    mov rax, [rdi+8]
    mov rdx, [rdi+16]
    shrd rax, rdx, 1
    mov [rdi+8], rax
    mov rax, [rdi+16]
    mov rdx, [rdi+24]
    shrd rax, rdx, 1
    mov [rdi+16], rax
    mov rax, [rdi+24]
    mov rdx, [rdi+32]
    shrd rax, rdx, 1
    mov [rdi+24], rax
    mov rax, [rdi+32]
    mov rdx, [rdi+40]
    shrd rax, rdx, 1
    mov [rdi+32], rax
    mov rax, [rdi+40]
    mov rdx, [rdi+48]
    shrd rax, rdx, 1
    mov [rdi+40], rax
    mov rax, [rdi+48]
    shr rax, 1
    mov [rdi+48], rax
    add rsp, 64
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_half, .-fp_half

.p2align 4
.globl fp_mul
.type fp_mul, @function
fp_mul:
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
    // out=rdi, a=rsi, b=rcx; rdx holds each multiplier limb.
    mov rcx, rdx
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
    mov rax, r15
    sub rax, [rip+p+0]
    mov rbx, r8
    sbb rbx, [rip+p+8]
    mov rbp, r9
    sbb rbp, [rip+p+16]
    mov rcx, r10
    sbb rcx, [rip+p+24]
    mov rdx, r11
    sbb rdx, [rip+p+32]
    mov rsi, r12
    sbb rsi, [rip+p+40]
    mov r14, r13
    sbb r14, [rip+p+48]
    cmovc rax, r15
    mov [rdi+0], rax
    cmovc rbx, r8
    mov [rdi+8], rbx
    cmovc rbp, r9
    mov [rdi+16], rbp
    cmovc rcx, r10
    mov [rdi+24], rcx
    cmovc rdx, r11
    mov [rdi+32], rdx
    cmovc rsi, r12
    mov [rdi+40], rsi
    cmovc r14, r13
    mov [rdi+48], r14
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
.size fp_mul, .-fp_mul

.p2align 4
.globl fp_sqr
.type fp_sqr, @function
fp_sqr:
    .cfi_startproc
    // The integrated multiply beat the separated symmetric-square candidate.
    mov rdx, rsi
    jmp fp_mul
    .cfi_endproc
.size fp_sqr, .-fp_sqr

.p2align 4
.globl fp_tomont
.type fp_tomont, @function
fp_tomont:
    .cfi_startproc
    mov rdx, rsi
    lea rsi, [rip+fp_r2]
    jmp fp_mul
    .cfi_endproc
.size fp_tomont, .-fp_tomont

.p2align 4
.globl fp_frommont
.type fp_frommont, @function
fp_frommont:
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
    mov r8, [rsi+0]
    mov r9, [rsi+8]
    mov r10, [rsi+16]
    mov r11, [rsi+24]
    mov r12, [rsi+32]
    mov r13, [rsi+40]
    mov r14, [rsi+48]
    xor r15, r15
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
    mov rax, r15
    sub rax, [rip+p+0]
    mov rbx, r8
    sbb rbx, [rip+p+8]
    mov rbp, r9
    sbb rbp, [rip+p+16]
    mov rcx, r10
    sbb rcx, [rip+p+24]
    mov rdx, r11
    sbb rdx, [rip+p+32]
    mov rsi, r12
    sbb rsi, [rip+p+40]
    mov r14, r13
    sbb r14, [rip+p+48]
    cmovc rax, r15
    mov [rdi+0], rax
    cmovc rbx, r8
    mov [rdi+8], rbx
    cmovc rbp, r9
    mov [rdi+16], rbp
    cmovc rcx, r10
    mov [rdi+24], rcx
    cmovc rdx, r11
    mov [rdi+32], rdx
    cmovc rsi, r12
    mov [rdi+40], rsi
    cmovc r14, r13
    mov [rdi+48], r14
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
.size fp_frommont, .-fp_frommont

.p2align 4
.globl fp_mont_setone
.type fp_mont_setone, @function
fp_mont_setone:
    .cfi_startproc
    mov rax, [rip+ONE+0]
    mov [rdi+0], rax
    mov rax, [rip+ONE+8]
    mov [rdi+8], rax
    mov rax, [rip+ONE+16]
    mov [rdi+16], rax
    mov rax, [rip+ONE+24]
    mov [rdi+24], rax
    mov rax, [rip+ONE+32]
    mov [rdi+32], rax
    mov rax, [rip+ONE+40]
    mov [rdi+40], rax
    mov rax, [rip+ONE+48]
    mov [rdi+48], rax
    ret
    .cfi_endproc
.size fp_mont_setone, .-fp_mont_setone

.section .note.GNU-stack,"",@progbits
