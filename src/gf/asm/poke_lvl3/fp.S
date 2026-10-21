/* n=11, p+1=2^192*h; h has 8 limbs.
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
    mov rbx, [rsi+48]
    adc rbx, [rdx+48]
    mov rbp, [rsi+56]
    adc rbp, [rdx+56]
    mov r12, [rsi+64]
    adc r12, [rdx+64]
    mov r13, [rsi+72]
    adc r13, [rdx+72]
    mov rsi, [rsi+80]
    adc rsi, [rdx+80]
    // Preserve the original in output while trial correction stays in registers.
    mov [rdi+0], r8
    mov [rdi+8], r9
    mov [rdi+16], r10
    mov [rdi+24], r11
    mov [rdi+32], rax
    mov [rdi+40], rcx
    mov [rdi+48], rbx
    mov [rdi+56], rbp
    mov [rdi+64], r12
    mov [rdi+72], r13
    mov [rdi+80], rsi
    sub r8, [rip+p+0]
    sbb r9, [rip+p+8]
    sbb r10, [rip+p+16]
    sbb r11, [rip+p+24]
    sbb rax, [rip+p+32]
    sbb rcx, [rip+p+40]
    sbb rbx, [rip+p+48]
    sbb rbp, [rip+p+56]
    sbb r12, [rip+p+64]
    sbb r13, [rip+p+72]
    sbb rsi, [rip+p+80]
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
    cmovc rbx, [rdi+48]
    mov [rdi+48], rbx
    cmovc rbp, [rdi+56]
    mov [rdi+56], rbp
    cmovc r12, [rdi+64]
    mov [rdi+64], r12
    cmovc r13, [rdi+72]
    mov [rdi+72], r13
    cmovc rsi, [rdi+80]
    mov [rdi+80], rsi
    pop r13
    .cfi_def_cfa_offset 32
    .cfi_restore r13
    pop r12
    .cfi_def_cfa_offset 24
    .cfi_restore r12
    pop rbp
    .cfi_def_cfa_offset 16
    .cfi_restore rbp
    pop rbx
    .cfi_def_cfa_offset 8
    .cfi_restore rbx
    ret
    .cfi_endproc
.size fp_add, .-fp_add

.p2align 4
.globl fp_sub
.type fp_sub, @function
fp_sub:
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
    mov rbx, [rsi+48]
    sbb rbx, [rdx+48]
    mov rbp, [rsi+56]
    sbb rbp, [rdx+56]
    mov r12, [rsi+64]
    sbb r12, [rdx+64]
    mov r13, [rsi+72]
    sbb r13, [rdx+72]
    mov rsi, [rsi+80]
    sbb rsi, [rdx+80]
    sbb rdx, rdx
    // Preserve the original in output while trial correction stays in registers.
    mov [rdi+0], r8
    mov [rdi+8], r9
    mov [rdi+16], r10
    mov [rdi+24], r11
    mov [rdi+32], rax
    mov [rdi+40], rcx
    mov [rdi+48], rbx
    mov [rdi+56], rbp
    mov [rdi+64], r12
    mov [rdi+72], r13
    mov [rdi+80], rsi
    add r8, [rip+p+0]
    adc r9, [rip+p+8]
    adc r10, [rip+p+16]
    adc r11, [rip+p+24]
    adc rax, [rip+p+32]
    adc rcx, [rip+p+40]
    adc rbx, [rip+p+48]
    adc rbp, [rip+p+56]
    adc r12, [rip+p+64]
    adc r13, [rip+p+72]
    adc rsi, [rip+p+80]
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
    cmovz rbx, [rdi+48]
    mov [rdi+48], rbx
    cmovz rbp, [rdi+56]
    mov [rdi+56], rbp
    cmovz r12, [rdi+64]
    mov [rdi+64], r12
    cmovz r13, [rdi+72]
    mov [rdi+72], r13
    cmovz rsi, [rdi+80]
    mov [rdi+80], rsi
    pop r13
    .cfi_def_cfa_offset 32
    .cfi_restore r13
    pop r12
    .cfi_def_cfa_offset 24
    .cfi_restore r12
    pop rbp
    .cfi_def_cfa_offset 16
    .cfi_restore rbp
    pop rbx
    .cfi_def_cfa_offset 8
    .cfi_restore rbx
    ret
    .cfi_endproc
.size fp_sub, .-fp_sub

.p2align 4
.globl fp_neg
.type fp_neg, @function
fp_neg:
    .cfi_startproc
    sub rsp, 96
    .cfi_def_cfa_offset 104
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
    mov rax, [rip+p+56]
    sbb rax, [rsi+56]
    mov [rsp+56], rax
    mov rax, [rip+p+64]
    sbb rax, [rsi+64]
    mov [rsp+64], rax
    mov rax, [rip+p+72]
    sbb rax, [rsi+72]
    mov [rsp+72], rax
    mov rax, [rip+p+80]
    sbb rax, [rsi+80]
    mov [rsp+80], rax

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
    mov rax, [rsp+56]
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, [rsp+64]
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, [rsp+72]
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, [rsp+80]
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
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
    mov rax, [rdi+56]
    cmovc rax, [rsp+56]
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, [rsp+64]
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, [rsp+72]
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, [rsp+80]
    mov [rdi+80], rax
    add rsp, 96
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_neg, .-fp_neg

.p2align 4
.globl fp_half
.type fp_half, @function
fp_half:
    .cfi_startproc
    sub rsp, 96
    .cfi_def_cfa_offset 104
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
    mov rax, [rip+p+56]
    and rax, rdx
    mov [rsp+56], rax
    mov rax, [rip+p+64]
    and rax, rdx
    mov [rsp+64], rax
    mov rax, [rip+p+72]
    and rax, rdx
    mov [rsp+72], rax
    mov rax, [rip+p+80]
    and rax, rdx
    mov [rsp+80], rax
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
    mov rax, [rsi+56]
    adc rax, [rsp+56]
    mov [rdi+56], rax
    mov rax, [rsi+64]
    adc rax, [rsp+64]
    mov [rdi+64], rax
    mov rax, [rsi+72]
    adc rax, [rsp+72]
    mov [rdi+72], rax
    mov rax, [rsi+80]
    adc rax, [rsp+80]
    mov [rdi+80], rax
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
    mov rdx, [rdi+56]
    shrd rax, rdx, 1
    mov [rdi+48], rax
    mov rax, [rdi+56]
    mov rdx, [rdi+64]
    shrd rax, rdx, 1
    mov [rdi+56], rax
    mov rax, [rdi+64]
    mov rdx, [rdi+72]
    shrd rax, rdx, 1
    mov [rdi+64], rax
    mov rax, [rdi+72]
    mov rdx, [rdi+80]
    shrd rax, rdx, 1
    mov [rdi+72], rax
    mov rax, [rdi+80]
    shr rax, 1
    mov [rdi+80], rax
    add rsp, 96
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
    sub rsp, 112
    .cfi_def_cfa_offset 168
    // out=rdi, a=rsi, b=rcx; rdx holds each multiplier limb.
    mov rcx, rdx
    mov [rsp+96], rdi
    mov rdx, [rcx+0]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+0], rax
    mov [rsp+8], rbx
    mulx rbx, rax, [rsi+8]
    mov rbp, [rsp+8]
    adox rbp, rax
    mov [rsp+8], rbp
    mov [rsp+16], rbx
    mulx rbx, rax, [rsi+16]
    mov rbp, [rsp+16]
    adox rbp, rax
    mov [rsp+16], rbp
    mov r8, rbx
    mulx rbx, rax, [rsi+24]
    adox r8, rax
    mov r9, rbx
    mulx rbx, rax, [rsi+32]
    adox r9, rax
    mov r10, rbx
    mulx rbx, rax, [rsi+40]
    adox r10, rax
    mov r11, rbx
    mulx rbx, rax, [rsi+48]
    adox r11, rax
    mov r12, rbx
    mulx rbx, rax, [rsi+56]
    adox r12, rax
    mov r13, rbx
    mulx rbx, rax, [rsi+64]
    adox r13, rax
    mov r14, rbx
    mulx rbx, rax, [rsi+72]
    adox r14, rax
    mov r15, rbx
    mulx rbx, rax, [rsi+80]
    adox r15, rax
    mov rdi, rbx
    mov eax, 0
    adox rdi, rax
    mov rdx, [rsp+0]
    mov QWORD PTR [rsp+0], 0
    xor eax, eax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r15, rax
    adox rdi, rbx
    mov eax, 0
    adcx rdi, rax
    mov rdx, [rcx+8]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+8]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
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
    mulx rbx, rax, [rsi+56]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+72]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+80]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+8]
    mov QWORD PTR [rsp+8], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rdi, rax
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+16]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+0], rbp
    mov rbp, [rsp+16]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+8]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+16]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+24]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+32]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+40]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+48]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+56]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+64]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+72]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+16]
    mov QWORD PTR [rsp+16], 0
    xor eax, eax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rdi, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+24]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+8]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+16]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+24]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+32]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+40]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+48]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+56]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+64]
    adcx rdi, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, r8
    xor r8, r8
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+32]
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rsi+56]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov rdx, r9
    xor r9, r9
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov rdx, [rcx+40]
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rsi+48]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov rdx, r10
    xor r10, r10
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov rdx, [rcx+48]
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rsi+40]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+72]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+80]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov rdx, r11
    xor r11, r11
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov rdx, [rcx+56]
    xor eax, eax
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
    adox rdi, rbx
    mulx rbx, rax, [rsi+32]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+64]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+72]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+80]
    adcx r10, rax
    adox r11, rbx
    mov eax, 0
    adcx r11, rax
    mov rdx, r12
    xor r12, r12
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r10, rax
    adox r11, rbx
    mov eax, 0
    adcx r11, rax
    mov rdx, [rcx+64]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+16]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+24]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    adox r8, rbx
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
    mov eax, 0
    adcx r12, rax
    mov rdx, r13
    xor r13, r13
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov rdx, [rcx+72]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+8]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+16]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+48]
    adcx r8, rax
    adox r9, rbx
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
    mov eax, 0
    adcx r13, rax
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov rdx, [rcx+80]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+8]
    adcx rdi, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+48]
    adcx r9, rax
    adox r10, rbx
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
    mov eax, 0
    adcx r14, rax
    mov rdx, r15
    xor r15, r15
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+16], rbp
    mov rbp, [rsp+8]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r13, rax
    adox r14, rbx
    mov eax, 0
    adcx r14, rax
    mov [rsp+16], rbp
    mov [rsp+24], rdi
    mov rdi, [rsp+96]

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+24]
    sub rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+0]
    sbb rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+8]
    sbb rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+16]
    sbb rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, r8
    sbb rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, r9
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, r10
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, r11
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, r12
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, r13
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, r14
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, [rdi+0]
    cmovc rax, [rsp+24]
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovc rax, [rsp+0]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovc rax, [rsp+8]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovc rax, [rsp+16]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovc rax, r8
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovc rax, r9
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, r10
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, r11
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, r12
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, r13
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, r14
    mov [rdi+80], rax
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
.size fp_mul, .-fp_mul

.p2align 4
.globl fp_sqr
.type fp_sqr, @function
fp_sqr:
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
    sub rsp, 176
    .cfi_def_cfa_offset 232
    xor r8d, r8d
    xor r9d, r9d
    // Square/REDC column 0.
    xor r10d, r10d
    mov rdx, [rsi+0]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+0], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 1.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+8]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov [rsp+8], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 2.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+16]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+8]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+16], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 3.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+24]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+16]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+24], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 4.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+32]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+24]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+16]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+32], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 5.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+40]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+32]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+24]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+40], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 6.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+48]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+40]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+32]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+24]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+48], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 7.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+56]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+48]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+40]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+32]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+56], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 8.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+64]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+48]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+40]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+32]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+64], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 9.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+72]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+48]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+40]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+72], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 10.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+48]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+40]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+80], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 11.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+8]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+48]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+88], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 12.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+16]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+48]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+96], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 13.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+24]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+56]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+104], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 14.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+32]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+56]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+112], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 15.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+40]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+56]
    mulx rbx, rax, [rsi+64]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+120], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 16.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+48]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+56]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+64]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+128], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 17.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+56]
    mulx r12, r11, [rsi+80]
    mov rdx, [rsi+64]
    mulx rbx, rax, [rsi+72]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+136], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 18.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+64]
    mulx r12, r11, [rsi+80]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+72]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+144], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 19.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+72]
    mulx r12, r11, [rsi+80]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+152], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 20.
    xor r10d, r10d
    mov rdx, [rsi+80]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+160], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 21.
    xor r10d, r10d
    mov [rsp+168], r8
    mov r8, r9
    mov r9, r10

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+88]
    sub rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+96]
    sbb rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+104]
    sbb rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+112]
    sbb rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, [rsp+120]
    sbb rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, [rsp+128]
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+136]
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rsp+144]
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, [rsp+152]
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, [rsp+160]
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, [rsp+168]
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, [rdi+0]
    cmovc rax, [rsp+88]
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovc rax, [rsp+96]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovc rax, [rsp+104]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovc rax, [rsp+112]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovc rax, [rsp+120]
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovc rax, [rsp+128]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, [rsp+136]
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, [rsp+144]
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, [rsp+152]
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, [rsp+160]
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, [rsp+168]
    mov [rdi+80], rax
    add rsp, 176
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
    sub rsp, 96
    .cfi_def_cfa_offset 152
    mov rax, [rsi+0]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    mov [rsp+24], rax
    mov r8, [rsi+32]
    mov r9, [rsi+40]
    mov r10, [rsi+48]
    mov r11, [rsi+56]
    mov r12, [rsi+64]
    mov r13, [rsi+72]
    mov r14, [rsi+80]
    xor r15, r15
    mov rdx, [rsp+0]
    mov QWORD PTR [rsp+0], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+24]
    adcx rbp, rax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+24], rbp
    mov rdx, [rsp+8]
    mov QWORD PTR [rsp+8], 0
    xor eax, eax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rdx, [rsp+16]
    mov QWORD PTR [rsp+16], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rdx, [rsp+24]
    mov QWORD PTR [rsp+24], 0
    xor eax, eax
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
    mulx rbx, rax, [rip+fp_h+40]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rdx, r8
    xor r8, r8
    xor eax, eax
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
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rdx, r9
    xor r9, r9
    xor eax, eax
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
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov [rsp+24], rbp
    mov rdx, r10
    xor r10, r10
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov [rsp+24], rbp
    mov rdx, r11
    xor r11, r11
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov [rsp+24], rbp
    mov rdx, r12
    xor r12, r12
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx r15, rax
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r10, rax
    adox r11, rbx
    mov eax, 0
    adcx r11, rax
    mov [rsp+24], rbp
    mov rdx, r13
    xor r13, r13
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+0]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov [rsp+24], rbp
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+8]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov [rsp+24], rbp

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, r15
    sub rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+0]
    sbb rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+8]
    sbb rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+16]
    sbb rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, [rsp+24]
    sbb rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, r8
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, r9
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, r10
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, r11
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, r12
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, r13
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, [rdi+0]
    cmovc rax, r15
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovc rax, [rsp+0]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovc rax, [rsp+8]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovc rax, [rsp+16]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovc rax, [rsp+24]
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovc rax, r8
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, r9
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, r10
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, r11
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, r12
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, r13
    mov [rdi+80], rax
    add rsp, 96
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
    mov rax, [rip+ONE+56]
    mov [rdi+56], rax
    mov rax, [rip+ONE+64]
    mov [rdi+64], rax
    mov rax, [rip+ONE+72]
    mov [rdi+72], rax
    mov rax, [rip+ONE+80]
    mov [rdi+80], rax
    ret
    .cfi_endproc
.size fp_mont_setone, .-fp_mont_setone

.section .note.GNU-stack,"",@progbits
