/* n=14, p+1=2^256*h; h has 10 limbs.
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
    sub rsp, 352
    .cfi_def_cfa_offset 408
    // Frame: p-b1, saved real part, accumulator. Inputs remain intact.
    mov rcx, rdx
    mov rax, [rip+p+0]
    sub rax, [rcx+112]
    mov [rsp+0], rax
    mov rax, [rip+p+8]
    sbb rax, [rcx+120]
    mov [rsp+8], rax
    mov rax, [rip+p+16]
    sbb rax, [rcx+128]
    mov [rsp+16], rax
    mov rax, [rip+p+24]
    sbb rax, [rcx+136]
    mov [rsp+24], rax
    mov rax, [rip+p+32]
    sbb rax, [rcx+144]
    mov [rsp+32], rax
    mov rax, [rip+p+40]
    sbb rax, [rcx+152]
    mov [rsp+40], rax
    mov rax, [rip+p+48]
    sbb rax, [rcx+160]
    mov [rsp+48], rax
    mov rax, [rip+p+56]
    sbb rax, [rcx+168]
    mov [rsp+56], rax
    mov rax, [rip+p+64]
    sbb rax, [rcx+176]
    mov [rsp+64], rax
    mov rax, [rip+p+72]
    sbb rax, [rcx+184]
    mov [rsp+72], rax
    mov rax, [rip+p+80]
    sbb rax, [rcx+192]
    mov [rsp+80], rax
    mov rax, [rip+p+88]
    sbb rax, [rcx+200]
    mov [rsp+88], rax
    mov rax, [rip+p+96]
    sbb rax, [rcx+208]
    mov [rsp+96], rax
    mov rax, [rip+p+104]
    sbb rax, [rcx+216]
    mov [rsp+104], rax

    // Real component; postpone output writes to permit all input aliases.
    mov [rsp+344], rdi
    xor edi, edi
    mov QWORD PTR [rsp+224], 0
    mov QWORD PTR [rsp+232], 0
    mov QWORD PTR [rsp+240], 0
    mov QWORD PTR [rsp+248], 0
    mov QWORD PTR [rsp+256], 0
    mov QWORD PTR [rsp+264], 0
    mov QWORD PTR [rsp+272], 0
    xor r8, r8
    xor r9, r9
    xor r10, r10
    xor r11, r11
    xor r12, r12
    xor r13, r13
    xor r14, r14
    xor r15, r15
.Lfp2_mul_re:
    mov rdx, [rcx+0+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+224]
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rbp, [rsp+232]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+272], rbp
    mov rdx, [rsp+0+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+112]
    mov rbp, [rsp+224]
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rbp, [rsp+232]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+168]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+176]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+184]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+192]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+200]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+208]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+216]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+272], rbp
    mov rdx, [rsp+224]
    mov QWORD PTR [rsp+224], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+256]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rdx, [rcx+8+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+232]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rdx, [rsp+8+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+112]
    mov rbp, [rsp+232]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+160]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+168]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+176]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+184]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+192]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+200]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+208]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+216]
    adcx r15, rax
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rdx, [rsp+232]
    mov QWORD PTR [rsp+232], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+264]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rax, [rsp+224]
    mov rbx, [rsp+232]
    mov rbp, [rsp+240]
    mov [rsp+224], rbp
    mov rbp, [rsp+248]
    mov [rsp+232], rbp
    mov rbp, [rsp+256]
    mov [rsp+240], rbp
    mov rbp, [rsp+264]
    mov [rsp+248], rbp
    mov rbp, [rsp+272]
    mov [rsp+256], rbp
    mov [rsp+264], r8
    mov [rsp+272], r9
    mov r8, r10
    mov r9, r11
    mov r10, r12
    mov r11, r13
    mov r12, r14
    mov r13, r15
    mov r14, rax
    mov r15, rbx
    add rdi, 16
    cmp rdi, 112
    jne .Lfp2_mul_re
    mov rdi, [rsp+344]

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+224]
    sub rax, [rip+p+0]
    mov [rsp+112], rax
    mov rax, [rsp+232]
    sbb rax, [rip+p+8]
    mov [rsp+120], rax
    mov rax, [rsp+240]
    sbb rax, [rip+p+16]
    mov [rsp+128], rax
    mov rax, [rsp+248]
    sbb rax, [rip+p+24]
    mov [rsp+136], rax
    mov rax, [rsp+256]
    sbb rax, [rip+p+32]
    mov [rsp+144], rax
    mov rax, [rsp+264]
    sbb rax, [rip+p+40]
    mov [rsp+152], rax
    mov rax, [rsp+272]
    sbb rax, [rip+p+48]
    mov [rsp+160], rax
    mov rax, r8
    sbb rax, [rip+p+56]
    mov [rsp+168], rax
    mov rax, r9
    sbb rax, [rip+p+64]
    mov [rsp+176], rax
    mov rax, r10
    sbb rax, [rip+p+72]
    mov [rsp+184], rax
    mov rax, r11
    sbb rax, [rip+p+80]
    mov [rsp+192], rax
    mov rax, r12
    sbb rax, [rip+p+88]
    mov [rsp+200], rax
    mov rax, r13
    sbb rax, [rip+p+96]
    mov [rsp+208], rax
    mov rax, r14
    sbb rax, [rip+p+104]
    mov [rsp+216], rax
    mov rax, [rsp+112]
    cmovc rax, [rsp+224]
    mov [rsp+112], rax
    mov rax, [rsp+120]
    cmovc rax, [rsp+232]
    mov [rsp+120], rax
    mov rax, [rsp+128]
    cmovc rax, [rsp+240]
    mov [rsp+128], rax
    mov rax, [rsp+136]
    cmovc rax, [rsp+248]
    mov [rsp+136], rax
    mov rax, [rsp+144]
    cmovc rax, [rsp+256]
    mov [rsp+144], rax
    mov rax, [rsp+152]
    cmovc rax, [rsp+264]
    mov [rsp+152], rax
    mov rax, [rsp+160]
    cmovc rax, [rsp+272]
    mov [rsp+160], rax
    mov rax, [rsp+168]
    cmovc rax, r8
    mov [rsp+168], rax
    mov rax, [rsp+176]
    cmovc rax, r9
    mov [rsp+176], rax
    mov rax, [rsp+184]
    cmovc rax, r10
    mov [rsp+184], rax
    mov rax, [rsp+192]
    cmovc rax, r11
    mov [rsp+192], rax
    mov rax, [rsp+200]
    cmovc rax, r12
    mov [rsp+200], rax
    mov rax, [rsp+208]
    cmovc rax, r13
    mov [rsp+208], rax
    mov rax, [rsp+216]
    cmovc rax, r14
    mov [rsp+216], rax

    // Imaginary component; both inputs have been consumed before the store.
    mov [rsp+344], rdi
    xor edi, edi
    mov QWORD PTR [rsp+224], 0
    mov QWORD PTR [rsp+232], 0
    mov QWORD PTR [rsp+240], 0
    mov QWORD PTR [rsp+248], 0
    mov QWORD PTR [rsp+256], 0
    mov QWORD PTR [rsp+264], 0
    mov QWORD PTR [rsp+272], 0
    xor r8, r8
    xor r9, r9
    xor r10, r10
    xor r11, r11
    xor r12, r12
    xor r13, r13
    xor r14, r14
    xor r15, r15
.Lfp2_mul_im:
    mov rdx, [rcx+112+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+224]
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rbp, [rsp+232]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+272], rbp
    mov rdx, [rcx+0+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+112]
    mov rbp, [rsp+224]
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rbp, [rsp+232]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+168]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+176]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+184]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+192]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+200]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+208]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+216]
    adcx r14, rax
    adox r15, rbx
    mov eax, 0
    adcx r15, rax
    mov [rsp+272], rbp
    mov rdx, [rsp+224]
    mov QWORD PTR [rsp+224], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+256]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rdx, [rcx+120+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov rbp, [rsp+232]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+8]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rdx, [rcx+8+rdi]
    xor eax, eax
    mulx rbx, rax, [rsi+112]
    mov rbp, [rsp+232]
    adcx rbp, rax
    mov [rsp+232], rbp
    mov rbp, [rsp+240]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+240], rbp
    mov rbp, [rsp+248]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+248], rbp
    mov rbp, [rsp+256]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+256], rbp
    mov rbp, [rsp+264]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+160]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+168]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+176]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+184]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+192]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+200]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+208]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+216]
    adcx r15, rax
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rdx, [rsp+232]
    mov QWORD PTR [rsp+232], 0
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov rbp, [rsp+264]
    adcx rbp, rax
    mov [rsp+264], rbp
    mov rbp, [rsp+272]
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
    mov [rsp+272], rbp
    mov rbp, [rsp+224]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov [rsp+224], rbp
    mov rax, [rsp+224]
    mov rbx, [rsp+232]
    mov rbp, [rsp+240]
    mov [rsp+224], rbp
    mov rbp, [rsp+248]
    mov [rsp+232], rbp
    mov rbp, [rsp+256]
    mov [rsp+240], rbp
    mov rbp, [rsp+264]
    mov [rsp+248], rbp
    mov rbp, [rsp+272]
    mov [rsp+256], rbp
    mov [rsp+264], r8
    mov [rsp+272], r9
    mov r8, r10
    mov r9, r11
    mov r10, r12
    mov r11, r13
    mov r12, r14
    mov r13, r15
    mov r14, rax
    mov r15, rbx
    add rdi, 16
    cmp rdi, 112
    jne .Lfp2_mul_im
    mov rdi, [rsp+344]

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+224]
    sub rax, [rip+p+0]
    mov [rdi+112], rax
    mov rax, [rsp+232]
    sbb rax, [rip+p+8]
    mov [rdi+120], rax
    mov rax, [rsp+240]
    sbb rax, [rip+p+16]
    mov [rdi+128], rax
    mov rax, [rsp+248]
    sbb rax, [rip+p+24]
    mov [rdi+136], rax
    mov rax, [rsp+256]
    sbb rax, [rip+p+32]
    mov [rdi+144], rax
    mov rax, [rsp+264]
    sbb rax, [rip+p+40]
    mov [rdi+152], rax
    mov rax, [rsp+272]
    sbb rax, [rip+p+48]
    mov [rdi+160], rax
    mov rax, r8
    sbb rax, [rip+p+56]
    mov [rdi+168], rax
    mov rax, r9
    sbb rax, [rip+p+64]
    mov [rdi+176], rax
    mov rax, r10
    sbb rax, [rip+p+72]
    mov [rdi+184], rax
    mov rax, r11
    sbb rax, [rip+p+80]
    mov [rdi+192], rax
    mov rax, r12
    sbb rax, [rip+p+88]
    mov [rdi+200], rax
    mov rax, r13
    sbb rax, [rip+p+96]
    mov [rdi+208], rax
    mov rax, r14
    sbb rax, [rip+p+104]
    mov [rdi+216], rax
    mov rax, [rdi+112]
    cmovc rax, [rsp+224]
    mov [rdi+112], rax
    mov rax, [rdi+120]
    cmovc rax, [rsp+232]
    mov [rdi+120], rax
    mov rax, [rdi+128]
    cmovc rax, [rsp+240]
    mov [rdi+128], rax
    mov rax, [rdi+136]
    cmovc rax, [rsp+248]
    mov [rdi+136], rax
    mov rax, [rdi+144]
    cmovc rax, [rsp+256]
    mov [rdi+144], rax
    mov rax, [rdi+152]
    cmovc rax, [rsp+264]
    mov [rdi+152], rax
    mov rax, [rdi+160]
    cmovc rax, [rsp+272]
    mov [rdi+160], rax
    mov rax, [rdi+168]
    cmovc rax, r8
    mov [rdi+168], rax
    mov rax, [rdi+176]
    cmovc rax, r9
    mov [rdi+176], rax
    mov rax, [rdi+184]
    cmovc rax, r10
    mov [rdi+184], rax
    mov rax, [rdi+192]
    cmovc rax, r11
    mov [rdi+192], rax
    mov rax, [rdi+200]
    cmovc rax, r12
    mov [rdi+200], rax
    mov rax, [rdi+208]
    cmovc rax, r13
    mov [rdi+208], rax
    mov rax, [rdi+216]
    cmovc rax, r14
    mov [rdi+216], rax
    mov rax, [rsp+112]
    mov [rdi+0], rax
    mov rax, [rsp+120]
    mov [rdi+8], rax
    mov rax, [rsp+128]
    mov [rdi+16], rax
    mov rax, [rsp+136]
    mov [rdi+24], rax
    mov rax, [rsp+144]
    mov [rdi+32], rax
    mov rax, [rsp+152]
    mov [rdi+40], rax
    mov rax, [rsp+160]
    mov [rdi+48], rax
    mov rax, [rsp+168]
    mov [rdi+56], rax
    mov rax, [rsp+176]
    mov [rdi+64], rax
    mov rax, [rsp+184]
    mov [rdi+72], rax
    mov rax, [rsp+192]
    mov [rdi+80], rax
    mov rax, [rsp+200]
    mov [rdi+88], rax
    mov rax, [rsp+208]
    mov [rdi+96], rax
    mov rax, [rsp+216]
    mov [rdi+104], rax
    add rsp, 352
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
    sub rsp, 456
    .cfi_def_cfa_offset 512
    // Frame: a0+a1, a0-a1+p, 2*a0, a1. All factors are below 2p.
    mov rbx, rdi
    mov rax, [rsi+0]
    add rax, [rsi+112]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    adc rax, [rsi+120]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    adc rax, [rsi+128]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    adc rax, [rsi+136]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    adc rax, [rsi+144]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    adc rax, [rsi+152]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    adc rax, [rsi+160]
    mov [rsp+48], rax
    mov rax, [rsi+56]
    adc rax, [rsi+168]
    mov [rsp+56], rax
    mov rax, [rsi+64]
    adc rax, [rsi+176]
    mov [rsp+64], rax
    mov rax, [rsi+72]
    adc rax, [rsi+184]
    mov [rsp+72], rax
    mov rax, [rsi+80]
    adc rax, [rsi+192]
    mov [rsp+80], rax
    mov rax, [rsi+88]
    adc rax, [rsi+200]
    mov [rsp+88], rax
    mov rax, [rsi+96]
    adc rax, [rsi+208]
    mov [rsp+96], rax
    mov rax, [rsi+104]
    adc rax, [rsi+216]
    mov [rsp+104], rax
    mov rax, [rsi+0]
    sub rax, [rsi+112]
    mov [rsp+112], rax
    mov rax, [rsi+8]
    sbb rax, [rsi+120]
    mov [rsp+120], rax
    mov rax, [rsi+16]
    sbb rax, [rsi+128]
    mov [rsp+128], rax
    mov rax, [rsi+24]
    sbb rax, [rsi+136]
    mov [rsp+136], rax
    mov rax, [rsi+32]
    sbb rax, [rsi+144]
    mov [rsp+144], rax
    mov rax, [rsi+40]
    sbb rax, [rsi+152]
    mov [rsp+152], rax
    mov rax, [rsi+48]
    sbb rax, [rsi+160]
    mov [rsp+160], rax
    mov rax, [rsi+56]
    sbb rax, [rsi+168]
    mov [rsp+168], rax
    mov rax, [rsi+64]
    sbb rax, [rsi+176]
    mov [rsp+176], rax
    mov rax, [rsi+72]
    sbb rax, [rsi+184]
    mov [rsp+184], rax
    mov rax, [rsi+80]
    sbb rax, [rsi+192]
    mov [rsp+192], rax
    mov rax, [rsi+88]
    sbb rax, [rsi+200]
    mov [rsp+200], rax
    mov rax, [rsi+96]
    sbb rax, [rsi+208]
    mov [rsp+208], rax
    mov rax, [rsi+104]
    sbb rax, [rsi+216]
    mov [rsp+216], rax
    mov rax, [rsp+112]
    add rax, [rip+p+0]
    mov [rsp+112], rax
    mov rax, [rsp+120]
    adc rax, [rip+p+8]
    mov [rsp+120], rax
    mov rax, [rsp+128]
    adc rax, [rip+p+16]
    mov [rsp+128], rax
    mov rax, [rsp+136]
    adc rax, [rip+p+24]
    mov [rsp+136], rax
    mov rax, [rsp+144]
    adc rax, [rip+p+32]
    mov [rsp+144], rax
    mov rax, [rsp+152]
    adc rax, [rip+p+40]
    mov [rsp+152], rax
    mov rax, [rsp+160]
    adc rax, [rip+p+48]
    mov [rsp+160], rax
    mov rax, [rsp+168]
    adc rax, [rip+p+56]
    mov [rsp+168], rax
    mov rax, [rsp+176]
    adc rax, [rip+p+64]
    mov [rsp+176], rax
    mov rax, [rsp+184]
    adc rax, [rip+p+72]
    mov [rsp+184], rax
    mov rax, [rsp+192]
    adc rax, [rip+p+80]
    mov [rsp+192], rax
    mov rax, [rsp+200]
    adc rax, [rip+p+88]
    mov [rsp+200], rax
    mov rax, [rsp+208]
    adc rax, [rip+p+96]
    mov [rsp+208], rax
    mov rax, [rsp+216]
    adc rax, [rip+p+104]
    mov [rsp+216], rax
    mov rax, [rsi+0]
    add rax, [rsi+0]
    mov [rsp+224], rax
    mov rax, [rsi+8]
    adc rax, [rsi+8]
    mov [rsp+232], rax
    mov rax, [rsi+16]
    adc rax, [rsi+16]
    mov [rsp+240], rax
    mov rax, [rsi+24]
    adc rax, [rsi+24]
    mov [rsp+248], rax
    mov rax, [rsi+32]
    adc rax, [rsi+32]
    mov [rsp+256], rax
    mov rax, [rsi+40]
    adc rax, [rsi+40]
    mov [rsp+264], rax
    mov rax, [rsi+48]
    adc rax, [rsi+48]
    mov [rsp+272], rax
    mov rax, [rsi+56]
    adc rax, [rsi+56]
    mov [rsp+280], rax
    mov rax, [rsi+64]
    adc rax, [rsi+64]
    mov [rsp+288], rax
    mov rax, [rsi+72]
    adc rax, [rsi+72]
    mov [rsp+296], rax
    mov rax, [rsi+80]
    adc rax, [rsi+80]
    mov [rsp+304], rax
    mov rax, [rsi+88]
    adc rax, [rsi+88]
    mov [rsp+312], rax
    mov rax, [rsi+96]
    adc rax, [rsi+96]
    mov [rsp+320], rax
    mov rax, [rsi+104]
    adc rax, [rsi+104]
    mov [rsp+328], rax
    mov rax, [rsi+112]
    mov [rsp+336], rax
    mov rax, [rsi+120]
    mov [rsp+344], rax
    mov rax, [rsi+128]
    mov [rsp+352], rax
    mov rax, [rsi+136]
    mov [rsp+360], rax
    mov rax, [rsi+144]
    mov [rsp+368], rax
    mov rax, [rsi+152]
    mov [rsp+376], rax
    mov rax, [rsi+160]
    mov [rsp+384], rax
    mov rax, [rsi+168]
    mov [rsp+392], rax
    mov rax, [rsi+176]
    mov [rsp+400], rax
    mov rax, [rsi+184]
    mov [rsp+408], rax
    mov rax, [rsi+192]
    mov [rsp+416], rax
    mov rax, [rsi+200]
    mov [rsp+424], rax
    mov rax, [rsi+208]
    mov [rsp+432], rax
    mov rax, [rsi+216]
    mov [rsp+440], rax
    // Re=(a0+a1)*(a0-a1+p)/R; Im=(2*a0)*a1/R, both canonical.
    mov rsi, rsp
    lea rdx, [rsp+112]
    call fp2_product
    lea rdi, [rbx+112]
    lea rsi, [rsp+224]
    lea rdx, [rsp+336]
    call fp2_product
    add rsp, 456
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

    // Internal Montgomery product: inputs < 2p, output < p.
.hidden fp2_product

.p2align 4
.globl fp2_product
.type fp2_product, @function
fp2_product:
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
.size fp2_product, .-fp2_product

.section .note.GNU-stack,"",@progbits
