/* n=14, p+1=2^256*h; h has 10 limbs.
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
    sub rsp, 112
    .cfi_def_cfa_offset 120
    // Canonical inputs; the unreduced result is saved in the frame.
    mov rax, [rsi+0]
    add rax, [rdx+0]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    adc rax, [rdx+8]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    adc rax, [rdx+16]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    adc rax, [rdx+24]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    adc rax, [rdx+32]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    adc rax, [rdx+40]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    adc rax, [rdx+48]
    mov [rsp+48], rax
    mov rax, [rsi+56]
    adc rax, [rdx+56]
    mov [rsp+56], rax
    mov rax, [rsi+64]
    adc rax, [rdx+64]
    mov [rsp+64], rax
    mov rax, [rsi+72]
    adc rax, [rdx+72]
    mov [rsp+72], rax
    mov rax, [rsi+80]
    adc rax, [rdx+80]
    mov [rsp+80], rax
    mov rax, [rsi+88]
    adc rax, [rdx+88]
    mov [rsp+88], rax
    mov rax, [rsi+96]
    adc rax, [rdx+96]
    mov [rsp+96], rax
    mov rax, [rsi+104]
    adc rax, [rdx+104]
    mov [rsp+104], rax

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
    mov rax, [rsp+88]
    sbb rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, [rsp+96]
    sbb rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, [rsp+104]
    sbb rax, [rip+p+104]
    mov [rdi+104], rax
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
    mov rax, [rdi+88]
    cmovc rax, [rsp+88]
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, [rsp+96]
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, [rsp+104]
    mov [rdi+104], rax
    add rsp, 112
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_add, .-fp_add

.p2align 4
.globl fp_sub
.type fp_sub, @function
fp_sub:
    .cfi_startproc
    sub rsp, 112
    .cfi_def_cfa_offset 120
    // Canonical inputs; the unreduced result is saved in the frame.
    mov rax, [rsi+0]
    sub rax, [rdx+0]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    sbb rax, [rdx+8]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    sbb rax, [rdx+16]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    sbb rax, [rdx+24]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    sbb rax, [rdx+32]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    sbb rax, [rdx+40]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    sbb rax, [rdx+48]
    mov [rsp+48], rax
    mov rax, [rsi+56]
    sbb rax, [rdx+56]
    mov [rsp+56], rax
    mov rax, [rsi+64]
    sbb rax, [rdx+64]
    mov [rsp+64], rax
    mov rax, [rsi+72]
    sbb rax, [rdx+72]
    mov [rsp+72], rax
    mov rax, [rsi+80]
    sbb rax, [rdx+80]
    mov [rsp+80], rax
    mov rax, [rsi+88]
    sbb rax, [rdx+88]
    mov [rsp+88], rax
    mov rax, [rsi+96]
    sbb rax, [rdx+96]
    mov [rsp+96], rax
    mov rax, [rsi+104]
    sbb rax, [rdx+104]
    mov [rsp+104], rax
    sbb rdx, rdx
    mov rax, [rsp+0]
    add rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+8]
    adc rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+16]
    adc rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+24]
    adc rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, [rsp+32]
    adc rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, [rsp+40]
    adc rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+48]
    adc rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rsp+56]
    adc rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, [rsp+64]
    adc rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, [rsp+72]
    adc rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, [rsp+80]
    adc rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, [rsp+88]
    adc rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, [rsp+96]
    adc rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, [rsp+104]
    adc rax, [rip+p+104]
    mov [rdi+104], rax
    test rdx, rdx
    mov rax, [rdi+0]
    cmovz rax, [rsp+0]
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovz rax, [rsp+8]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovz rax, [rsp+16]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovz rax, [rsp+24]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovz rax, [rsp+32]
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovz rax, [rsp+40]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovz rax, [rsp+48]
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovz rax, [rsp+56]
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovz rax, [rsp+64]
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovz rax, [rsp+72]
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovz rax, [rsp+80]
    mov [rdi+80], rax
    mov rax, [rdi+88]
    cmovz rax, [rsp+88]
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovz rax, [rsp+96]
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovz rax, [rsp+104]
    mov [rdi+104], rax
    add rsp, 112
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_sub, .-fp_sub

.p2align 4
.globl fp_neg
.type fp_neg, @function
fp_neg:
    .cfi_startproc
    sub rsp, 112
    .cfi_def_cfa_offset 120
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
    mov rax, [rip+p+88]
    sbb rax, [rsi+88]
    mov [rsp+88], rax
    mov rax, [rip+p+96]
    sbb rax, [rsi+96]
    mov [rsp+96], rax
    mov rax, [rip+p+104]
    sbb rax, [rsi+104]
    mov [rsp+104], rax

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
    mov rax, [rsp+88]
    sbb rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, [rsp+96]
    sbb rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, [rsp+104]
    sbb rax, [rip+p+104]
    mov [rdi+104], rax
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
    mov rax, [rdi+88]
    cmovc rax, [rsp+88]
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, [rsp+96]
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, [rsp+104]
    mov [rdi+104], rax
    add rsp, 112
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size fp_neg, .-fp_neg

.p2align 4
.globl fp_half
.type fp_half, @function
fp_half:
    .cfi_startproc
    sub rsp, 112
    .cfi_def_cfa_offset 120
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
    mov rax, [rip+p+88]
    and rax, rdx
    mov [rsp+88], rax
    mov rax, [rip+p+96]
    and rax, rdx
    mov [rsp+96], rax
    mov rax, [rip+p+104]
    and rax, rdx
    mov [rsp+104], rax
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
    mov rax, [rsi+88]
    adc rax, [rsp+88]
    mov [rdi+88], rax
    mov rax, [rsi+96]
    adc rax, [rsp+96]
    mov [rdi+96], rax
    mov rax, [rsi+104]
    adc rax, [rsp+104]
    mov [rdi+104], rax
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
    mov rdx, [rdi+88]
    shrd rax, rdx, 1
    mov [rdi+80], rax
    mov rax, [rdi+88]
    mov rdx, [rdi+96]
    shrd rax, rdx, 1
    mov [rdi+88], rax
    mov rax, [rdi+96]
    mov rdx, [rdi+104]
    shrd rax, rdx, 1
    mov [rdi+96], rax
    mov rax, [rdi+104]
    shr rax, 1
    mov [rdi+104], rax
    add rsp, 112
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
    sub rsp, 128
    .cfi_def_cfa_offset 184
    // out=rdi, a=rsi, b=rcx; rdx holds each multiplier limb.
    mov rcx, rdx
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
    mov [rsp+24], rbx
    mulx rbx, rax, [rsi+24]
    mov rbp, [rsp+24]
    adox rbp, rax
    mov [rsp+24], rbp
    mov [rsp+32], rbx
    mulx rbx, rax, [rsi+32]
    mov rbp, [rsp+32]
    adox rbp, rax
    mov [rsp+32], rbp
    mov [rsp+40], rbx
    mulx rbx, rax, [rsi+40]
    mov rbp, [rsp+40]
    adox rbp, rax
    mov [rsp+40], rbp
    mov [rsp+48], rbx
    mulx rbx, rax, [rsi+48]
    mov rbp, [rsp+48]
    adox rbp, rax
    mov [rsp+48], rbp
    mov r8, rbx
    mulx rbx, rax, [rsi+56]
    adox r8, rax
    mov r9, rbx
    mulx rbx, rax, [rsi+64]
    adox r9, rax
    mov r10, rbx
    mulx rbx, rax, [rsi+72]
    adox r10, rax
    mov r11, rbx
    mulx rbx, rax, [rsi+80]
    adox r11, rax
    mov r12, rbx
    mulx rbx, rax, [rsi+88]
    adox r12, rax
    mov r13, rbx
    mulx rbx, rax, [rsi+96]
    adox r13, rax
    mov r14, rbx
    mulx rbx, rax, [rsi+104]
    adox r14, rax
    mov r15, rbx
    mov eax, 0
    adox r15, rax
    mov rdx, [rsp+0]
    mov QWORD PTR [rsp+0], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+32]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+48], rbp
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rdx, [rsp+8]
    mov QWORD PTR [rsp+8], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+40]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rdx, [rcx+16]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+16]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rdx, [rsp+16]
    mov QWORD PTR [rsp+16], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rdx, [rcx+24]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+24]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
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
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rdx, [rsp+24]
    mov QWORD PTR [rsp+24], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rdx, [rcx+32]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+32]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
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
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rdx, [rsp+32]
    mov QWORD PTR [rsp+32], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rdx, [rcx+40]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+40]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rdx, [rsp+40]
    mov QWORD PTR [rsp+40], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rdx, [rcx+48]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+48]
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
    mov [rsp+48], rbp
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
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rdx, [rsp+48]
    mov QWORD PTR [rsp+48], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rdx, [rcx+56]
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+48], rbp
    mov rdx, r8
    xor r8, r8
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+64]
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov [rsp+48], rbp
    mov rdx, r9
    xor r9, r9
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+72]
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov [rsp+48], rbp
    mov rdx, r10
    xor r10, r10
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+80]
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+88]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov [rsp+48], rbp
    mov rdx, r11
    xor r11, r11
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+88]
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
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
    mov eax, 0
    adcx r11, rax
    mov [rsp+48], rbp
    mov rdx, r12
    xor r12, r12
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r10, rax
    adox r11, rbx
    mov eax, 0
    adcx r11, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+96]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+8]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+16]
    adcx r15, rax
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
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
    mov eax, 0
    adcx r12, rax
    mov [rsp+48], rbp
    mov rdx, r13
    xor r13, r13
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov [rsp+48], rbp
    mov rdx, [rcx+104]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+8]
    adcx r15, rax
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
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov [rsp+48], rbp
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+16]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov [rsp+48], rbp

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
    mov rax, [rsp+32]
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+40]
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rsp+48]
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, r8
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, r9
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, r10
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, r11
    sbb rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, r12
    sbb rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, r13
    sbb rax, [rip+p+104]
    mov [rdi+104], rax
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
    cmovc rax, [rsp+32]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, [rsp+40]
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, [rsp+48]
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
    add rsp, 128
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
    sub rsp, 224
    .cfi_def_cfa_offset 280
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
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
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
    mov [rsp+80], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 11.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+88]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov [rsp+88], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 12.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+96]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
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
    mov [rsp+96], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 13.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+0]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+8]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+0]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+64]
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
    mov [rsp+104], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 14.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+8]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+16]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+8]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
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
    mov [rsp+112], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 15.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+16]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+24]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+16]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+64]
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+120], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 16.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+24]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+32]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+24]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+128], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 17.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+32]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+40]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+56]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+32]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+64]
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+0]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+136], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 18.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+40]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+48]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+56]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+64]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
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
    mov rdx, [rsp+40]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+8]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+144], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 19.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+48]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+56]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+64]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+72]
    mulx rbx, rax, [rsi+80]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+48]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+64]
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+16]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+152], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 20.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+56]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+64]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+72]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+80]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+56]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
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
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+24]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+160], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 21.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+64]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+72]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    mov rdx, [rsi+80]
    mulx rbx, rax, [rsi+88]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+64]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+32]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+168], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 22.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+72]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+80]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+88]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+72]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+40]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+176], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 23.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+80]
    mulx r12, r11, [rsi+104]
    mov rdx, [rsi+88]
    mulx rbx, rax, [rsi+96]
    add r11, rax
    adc r12, rbx
    adc r13, 0
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+80]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+48]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+184], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 24.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+88]
    mulx r12, r11, [rsi+104]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsi+96]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+88]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+56]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+192], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 25.
    xor r10d, r10d
    xor r13d, r13d
    mov rdx, [rsi+96]
    mulx r12, r11, [rsi+104]
    add r11, r11
    adc r12, r12
    adc r13, r13
    add r8, r11
    adc r9, r12
    adc r10, r13
    mov rdx, [rsp+96]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+64]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+200], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 26.
    xor r10d, r10d
    mov rdx, [rsi+104]
    mulx rbx, rax, rdx
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov rdx, [rsp+104]
    mulx rbx, rax, [rip+fp_h+72]
    add r8, rax
    adc r9, rbx
    adc r10, 0
    mov [rsp+208], r8
    mov r8, r9
    mov r9, r10
    // Square/REDC column 27.
    xor r10d, r10d
    mov [rsp+216], r8
    mov r8, r9
    mov r9, r10

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+112]
    sub rax, [rip+p+0]
    mov [rdi+0], rax
    mov rax, [rsp+120]
    sbb rax, [rip+p+8]
    mov [rdi+8], rax
    mov rax, [rsp+128]
    sbb rax, [rip+p+16]
    mov [rdi+16], rax
    mov rax, [rsp+136]
    sbb rax, [rip+p+24]
    mov [rdi+24], rax
    mov rax, [rsp+144]
    sbb rax, [rip+p+32]
    mov [rdi+32], rax
    mov rax, [rsp+152]
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+160]
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rsp+168]
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, [rsp+176]
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, [rsp+184]
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, [rsp+192]
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, [rsp+200]
    sbb rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, [rsp+208]
    sbb rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, [rsp+216]
    sbb rax, [rip+p+104]
    mov [rdi+104], rax
    mov rax, [rdi+0]
    cmovc rax, [rsp+112]
    mov [rdi+0], rax
    mov rax, [rdi+8]
    cmovc rax, [rsp+120]
    mov [rdi+8], rax
    mov rax, [rdi+16]
    cmovc rax, [rsp+128]
    mov [rdi+16], rax
    mov rax, [rdi+24]
    cmovc rax, [rsp+136]
    mov [rdi+24], rax
    mov rax, [rdi+32]
    cmovc rax, [rsp+144]
    mov [rdi+32], rax
    mov rax, [rdi+40]
    cmovc rax, [rsp+152]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, [rsp+160]
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, [rsp+168]
    mov [rdi+56], rax
    mov rax, [rdi+64]
    cmovc rax, [rsp+176]
    mov [rdi+64], rax
    mov rax, [rdi+72]
    cmovc rax, [rsp+184]
    mov [rdi+72], rax
    mov rax, [rdi+80]
    cmovc rax, [rsp+192]
    mov [rdi+80], rax
    mov rax, [rdi+88]
    cmovc rax, [rsp+200]
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, [rsp+208]
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, [rsp+216]
    mov [rdi+104], rax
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
    sub rsp, 128
    .cfi_def_cfa_offset 184
    mov rax, [rsi+0]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    mov [rsp+48], rax
    mov r8, [rsi+56]
    mov r9, [rsi+64]
    mov r10, [rsi+72]
    mov r11, [rsi+80]
    mov r12, [rsi+88]
    mov r13, [rsi+96]
    mov r14, [rsi+104]
    xor r15, r15
    mov rdx, [rsp+0]
    mov QWORD PTR [rsp+0], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+32]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+48], rbp
    mov rdx, [rsp+8]
    mov QWORD PTR [rsp+8], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+40]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rdx, [rsp+16]
    mov QWORD PTR [rsp+16], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r15, rax
    mov [rsp+48], rbp
    mov rbp, [rsp+0]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+0], rbp
    mov rbp, [rsp+8]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rdx, [rsp+32]
    mov QWORD PTR [rsp+32], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+8], rbp
    mov rbp, [rsp+16]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rdx, [rsp+40]
    mov QWORD PTR [rsp+40], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rdx, [rsp+48]
    mov QWORD PTR [rsp+48], 0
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rdx, r8
    xor r8, r8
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+48], rbp
    mov rdx, r9
    xor r9, r9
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov [rsp+48], rbp
    mov rdx, r10
    xor r10, r10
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov [rsp+48], rbp
    mov rdx, r11
    xor r11, r11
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r9, rax
    adox r10, rbx
    mov eax, 0
    adcx r10, rax
    mov [rsp+48], rbp
    mov rdx, r12
    xor r12, r12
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rip+fp_h+64]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r10, rax
    adox r11, rbx
    mov eax, 0
    adcx r11, rax
    mov [rsp+48], rbp
    mov rdx, r13
    xor r13, r13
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
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov [rsp+48], rbp
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+16]
    adcx rbp, rax
    mov [rsp+16], rbp
    mov rbp, [rsp+24]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+24], rbp
    mov rbp, [rsp+32]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+32], rbp
    mov rbp, [rsp+40]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+40], rbp
    mov rbp, [rsp+48]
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
    mulx rbx, rax, [rip+fp_h+64]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rip+fp_h+72]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov [rsp+48], rbp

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
    mov rax, [rsp+32]
    sbb rax, [rip+p+40]
    mov [rdi+40], rax
    mov rax, [rsp+40]
    sbb rax, [rip+p+48]
    mov [rdi+48], rax
    mov rax, [rsp+48]
    sbb rax, [rip+p+56]
    mov [rdi+56], rax
    mov rax, r8
    sbb rax, [rip+p+64]
    mov [rdi+64], rax
    mov rax, r9
    sbb rax, [rip+p+72]
    mov [rdi+72], rax
    mov rax, r10
    sbb rax, [rip+p+80]
    mov [rdi+80], rax
    mov rax, r11
    sbb rax, [rip+p+88]
    mov [rdi+88], rax
    mov rax, r12
    sbb rax, [rip+p+96]
    mov [rdi+96], rax
    mov rax, r13
    sbb rax, [rip+p+104]
    mov [rdi+104], rax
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
    cmovc rax, [rsp+32]
    mov [rdi+40], rax
    mov rax, [rdi+48]
    cmovc rax, [rsp+40]
    mov [rdi+48], rax
    mov rax, [rdi+56]
    cmovc rax, [rsp+48]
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
    add rsp, 128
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
    mov rax, [rip+ONE+88]
    mov [rdi+88], rax
    mov rax, [rip+ONE+96]
    mov [rdi+96], rax
    mov rax, [rip+ONE+104]
    mov [rdi+104], rax
    ret
    .cfi_endproc
.size fp_mont_setone, .-fp_mont_setone

.section .note.GNU-stack,"",@progbits
