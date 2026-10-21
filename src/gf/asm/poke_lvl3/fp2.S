/* n=11, p+1=2^192*h; h has 8 limbs.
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
    sub rsp, 288
    .cfi_def_cfa_offset 344
    // Frame: p-b1, saved real part, accumulator. Inputs remain intact.
    mov rcx, rdx
    mov rax, [rip+p+0]
    sub rax, [rcx+88]
    mov [rsp+0], rax
    mov rax, [rip+p+8]
    sbb rax, [rcx+96]
    mov [rsp+8], rax
    mov rax, [rip+p+16]
    sbb rax, [rcx+104]
    mov [rsp+16], rax
    mov rax, [rip+p+24]
    sbb rax, [rcx+112]
    mov [rsp+24], rax
    mov rax, [rip+p+32]
    sbb rax, [rcx+120]
    mov [rsp+32], rax
    mov rax, [rip+p+40]
    sbb rax, [rcx+128]
    mov [rsp+40], rax
    mov rax, [rip+p+48]
    sbb rax, [rcx+136]
    mov [rsp+48], rax
    mov rax, [rip+p+56]
    sbb rax, [rcx+144]
    mov [rsp+56], rax
    mov rax, [rip+p+64]
    sbb rax, [rcx+152]
    mov [rsp+64], rax
    mov rax, [rip+p+72]
    sbb rax, [rcx+160]
    mov [rsp+72], rax
    mov rax, [rip+p+80]
    sbb rax, [rcx+168]
    mov [rsp+80], rax

    // Real component; postpone output writes to permit all input aliases.
    mov [rsp+272], rdi
    mov rdx, [rcx+0]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+176], rax
    mov [rsp+184], rbx
    mulx rbx, rax, [rsi+8]
    mov rbp, [rsp+184]
    adox rbp, rax
    mov [rsp+184], rbp
    mov [rsp+192], rbx
    mulx rbx, rax, [rsi+16]
    mov rbp, [rsp+192]
    adox rbp, rax
    mov [rsp+192], rbp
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
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov rbp, [rsp+176]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+112]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+120]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+128]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+136]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+144]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+152]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+160]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+168]
    adcx r15, rax
    adox rdi, rbx
    mov eax, 0
    adcx rdi, rax
    mov rdx, [rsp+176]
    mov QWORD PTR [rsp+176], 0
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
    mov [rsp+192], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+8]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+112]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+120]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+128]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+136]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+144]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+152]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+160]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+168]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+184]
    mov QWORD PTR [rsp+184], 0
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
    mov [rsp+176], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+16]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+112]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+120]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+128]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+136]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+144]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+152]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+160]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+192]
    mov QWORD PTR [rsp+192], 0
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
    mov [rsp+184], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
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
    mov [rsp+184], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+24]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+96]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+104]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+112]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+120]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+128]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+136]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+144]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+152]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov rdx, [rsp+32]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+96]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+104]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+112]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+120]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+128]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+136]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+144]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov rdx, [rsp+40]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+112]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+120]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+128]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+136]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rsp+48]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+96]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+104]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+112]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+120]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+128]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rsp+56]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+112]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+120]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+152]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+160]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rsp+64]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+112]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+144]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+152]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+160]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+168]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov rdx, r13
    xor r13, r13
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rsp+72]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+104]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+112]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+136]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+144]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+152]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+160]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+168]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rsp+80]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+96]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+112]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+128]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+136]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+144]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+152]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+160]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+168]
    adcx r13, rax
    adox r14, rbx
    mov eax, 0
    adcx r14, rax
    mov rdx, r15
    xor r15, r15
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+192], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov [rsp+200], rdi
    mov rdi, [rsp+272]

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+200]
    sub rax, [rip+p+0]
    mov [rsp+88], rax
    mov rax, [rsp+176]
    sbb rax, [rip+p+8]
    mov [rsp+96], rax
    mov rax, [rsp+184]
    sbb rax, [rip+p+16]
    mov [rsp+104], rax
    mov rax, [rsp+192]
    sbb rax, [rip+p+24]
    mov [rsp+112], rax
    mov rax, r8
    sbb rax, [rip+p+32]
    mov [rsp+120], rax
    mov rax, r9
    sbb rax, [rip+p+40]
    mov [rsp+128], rax
    mov rax, r10
    sbb rax, [rip+p+48]
    mov [rsp+136], rax
    mov rax, r11
    sbb rax, [rip+p+56]
    mov [rsp+144], rax
    mov rax, r12
    sbb rax, [rip+p+64]
    mov [rsp+152], rax
    mov rax, r13
    sbb rax, [rip+p+72]
    mov [rsp+160], rax
    mov rax, r14
    sbb rax, [rip+p+80]
    mov [rsp+168], rax
    mov rax, [rsp+88]
    cmovc rax, [rsp+200]
    mov [rsp+88], rax
    mov rax, [rsp+96]
    cmovc rax, [rsp+176]
    mov [rsp+96], rax
    mov rax, [rsp+104]
    cmovc rax, [rsp+184]
    mov [rsp+104], rax
    mov rax, [rsp+112]
    cmovc rax, [rsp+192]
    mov [rsp+112], rax
    mov rax, [rsp+120]
    cmovc rax, r8
    mov [rsp+120], rax
    mov rax, [rsp+128]
    cmovc rax, r9
    mov [rsp+128], rax
    mov rax, [rsp+136]
    cmovc rax, r10
    mov [rsp+136], rax
    mov rax, [rsp+144]
    cmovc rax, r11
    mov [rsp+144], rax
    mov rax, [rsp+152]
    cmovc rax, r12
    mov [rsp+152], rax
    mov rax, [rsp+160]
    cmovc rax, r13
    mov [rsp+160], rax
    mov rax, [rsp+168]
    cmovc rax, r14
    mov [rsp+168], rax

    // Imaginary component; both inputs have been consumed before the store.
    mov [rsp+272], rdi
    mov rdx, [rcx+88]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+176], rax
    mov [rsp+184], rbx
    mulx rbx, rax, [rsi+8]
    mov rbp, [rsp+184]
    adox rbp, rax
    mov [rsp+184], rbp
    mov [rsp+192], rbx
    mulx rbx, rax, [rsi+16]
    mov rbp, [rsp+192]
    adox rbp, rax
    mov [rsp+192], rbp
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
    mov rdx, [rcx+0]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov rbp, [rsp+176]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+112]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+120]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+128]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+136]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+144]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+152]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+160]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+168]
    adcx r15, rax
    adox rdi, rbx
    mov eax, 0
    adcx rdi, rax
    mov rdx, [rsp+176]
    mov QWORD PTR [rsp+176], 0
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
    mov rdx, [rcx+96]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+192], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+8]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+96]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+104]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+112]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+120]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+128]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+136]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+144]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+152]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+160]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+168]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+184]
    mov QWORD PTR [rsp+184], 0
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
    mov rdx, [rcx+104]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    mov [rsp+176], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+16]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+96]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+104]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+112]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+120]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+128]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+136]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+144]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+152]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+160]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rsp+192]
    mov QWORD PTR [rsp+192], 0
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
    mov [rsp+184], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+112]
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
    mov [rsp+184], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+24]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+96]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+104]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+112]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+120]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+128]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+136]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+144]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+152]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mov eax, 0
    adcx rbp, rax
    mov rdx, [rcx+120]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+80]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov rdx, [rcx+32]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+96]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+104]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+112]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+120]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+128]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+136]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+144]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx rbp, rax
    adox r8, rbx
    mov eax, 0
    adcx r8, rax
    mov rdx, [rcx+128]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+64]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+72]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+80]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov rdx, [rcx+40]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+96]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+104]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+112]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+120]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+128]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+136]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+152]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+160]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+40]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+48]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rip+fp_h+56]
    adcx r8, rax
    adox r9, rbx
    mov eax, 0
    adcx r9, rax
    mov rdx, [rcx+136]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+56]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+48]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+96]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+104]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+112]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+120]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+128]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+32]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+144]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+48]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+56]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+96]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+104]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+112]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+120]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+144]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+152]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+160]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+168]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+24]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+152]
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
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+40]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+64]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r13, rax
    adox r14, rbx
    mulx rbx, rax, [rsi+96]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+104]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+112]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+136]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+144]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+152]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+160]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+168]
    adcx r11, rax
    adox r12, rbx
    mov eax, 0
    adcx r12, rax
    mov rdx, r13
    xor r13, r13
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+16]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+160]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+8]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+16]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+32]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+72]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r14, rax
    adox r15, rbx
    mulx rbx, rax, [rsi+96]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+104]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+112]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+128]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+136]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+144]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+152]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+160]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+168]
    adcx r12, rax
    adox r13, rbx
    mov eax, 0
    adcx r13, rax
    mov rdx, r14
    xor r14, r14
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rip+fp_h+8]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+168]
    xor eax, eax
    mulx rbx, rax, [rsi+0]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+8]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+16]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+24]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov rdx, [rcx+80]
    xor eax, eax
    mulx rbx, rax, [rsi+88]
    adcx r15, rax
    adox rdi, rbx
    mulx rbx, rax, [rsi+96]
    adcx rdi, rax
    mov [rsp+192], rbp
    mov rbp, [rsp+176]
    adox rbp, rbx
    mulx rbx, rax, [rsi+104]
    adcx rbp, rax
    mov [rsp+176], rbp
    mov rbp, [rsp+184]
    adox rbp, rbx
    mulx rbx, rax, [rsi+112]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
    adox rbp, rbx
    mulx rbx, rax, [rsi+120]
    adcx rbp, rax
    adox r8, rbx
    mulx rbx, rax, [rsi+128]
    adcx r8, rax
    adox r9, rbx
    mulx rbx, rax, [rsi+136]
    adcx r9, rax
    adox r10, rbx
    mulx rbx, rax, [rsi+144]
    adcx r10, rax
    adox r11, rbx
    mulx rbx, rax, [rsi+152]
    adcx r11, rax
    adox r12, rbx
    mulx rbx, rax, [rsi+160]
    adcx r12, rax
    adox r13, rbx
    mulx rbx, rax, [rsi+168]
    adcx r13, rax
    adox r14, rbx
    mov eax, 0
    adcx r14, rax
    mov rdx, r15
    xor r15, r15
    xor eax, eax
    mulx rbx, rax, [rip+fp_h+0]
    mov [rsp+192], rbp
    mov rbp, [rsp+184]
    adcx rbp, rax
    mov [rsp+184], rbp
    mov rbp, [rsp+192]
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
    mov [rsp+192], rbp
    mov [rsp+200], rdi
    mov rdi, [rsp+272]

    // Canonicalize u < 2p; select the original on subtraction borrow.
    mov rax, [rsp+200]
    sub rax, [rip+p+0]
    mov [rdi+88], rax
    mov rax, [rsp+176]
    sbb rax, [rip+p+8]
    mov [rdi+96], rax
    mov rax, [rsp+184]
    sbb rax, [rip+p+16]
    mov [rdi+104], rax
    mov rax, [rsp+192]
    sbb rax, [rip+p+24]
    mov [rdi+112], rax
    mov rax, r8
    sbb rax, [rip+p+32]
    mov [rdi+120], rax
    mov rax, r9
    sbb rax, [rip+p+40]
    mov [rdi+128], rax
    mov rax, r10
    sbb rax, [rip+p+48]
    mov [rdi+136], rax
    mov rax, r11
    sbb rax, [rip+p+56]
    mov [rdi+144], rax
    mov rax, r12
    sbb rax, [rip+p+64]
    mov [rdi+152], rax
    mov rax, r13
    sbb rax, [rip+p+72]
    mov [rdi+160], rax
    mov rax, r14
    sbb rax, [rip+p+80]
    mov [rdi+168], rax
    mov rax, [rdi+88]
    cmovc rax, [rsp+200]
    mov [rdi+88], rax
    mov rax, [rdi+96]
    cmovc rax, [rsp+176]
    mov [rdi+96], rax
    mov rax, [rdi+104]
    cmovc rax, [rsp+184]
    mov [rdi+104], rax
    mov rax, [rdi+112]
    cmovc rax, [rsp+192]
    mov [rdi+112], rax
    mov rax, [rdi+120]
    cmovc rax, r8
    mov [rdi+120], rax
    mov rax, [rdi+128]
    cmovc rax, r9
    mov [rdi+128], rax
    mov rax, [rdi+136]
    cmovc rax, r10
    mov [rdi+136], rax
    mov rax, [rdi+144]
    cmovc rax, r11
    mov [rdi+144], rax
    mov rax, [rdi+152]
    cmovc rax, r12
    mov [rdi+152], rax
    mov rax, [rdi+160]
    cmovc rax, r13
    mov [rdi+160], rax
    mov rax, [rdi+168]
    cmovc rax, r14
    mov [rdi+168], rax
    mov rax, [rsp+88]
    mov [rdi+0], rax
    mov rax, [rsp+96]
    mov [rdi+8], rax
    mov rax, [rsp+104]
    mov [rdi+16], rax
    mov rax, [rsp+112]
    mov [rdi+24], rax
    mov rax, [rsp+120]
    mov [rdi+32], rax
    mov rax, [rsp+128]
    mov [rdi+40], rax
    mov rax, [rsp+136]
    mov [rdi+48], rax
    mov rax, [rsp+144]
    mov [rdi+56], rax
    mov rax, [rsp+152]
    mov [rdi+64], rax
    mov rax, [rsp+160]
    mov [rdi+72], rax
    mov rax, [rsp+168]
    mov [rdi+80], rax
    add rsp, 288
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
    sub rsp, 360
    .cfi_def_cfa_offset 416
    // Frame: a0+a1, a0-a1+p, 2*a0, a1. All factors are below 2p.
    mov rbx, rdi
    mov rax, [rsi+0]
    add rax, [rsi+88]
    mov [rsp+0], rax
    mov rax, [rsi+8]
    adc rax, [rsi+96]
    mov [rsp+8], rax
    mov rax, [rsi+16]
    adc rax, [rsi+104]
    mov [rsp+16], rax
    mov rax, [rsi+24]
    adc rax, [rsi+112]
    mov [rsp+24], rax
    mov rax, [rsi+32]
    adc rax, [rsi+120]
    mov [rsp+32], rax
    mov rax, [rsi+40]
    adc rax, [rsi+128]
    mov [rsp+40], rax
    mov rax, [rsi+48]
    adc rax, [rsi+136]
    mov [rsp+48], rax
    mov rax, [rsi+56]
    adc rax, [rsi+144]
    mov [rsp+56], rax
    mov rax, [rsi+64]
    adc rax, [rsi+152]
    mov [rsp+64], rax
    mov rax, [rsi+72]
    adc rax, [rsi+160]
    mov [rsp+72], rax
    mov rax, [rsi+80]
    adc rax, [rsi+168]
    mov [rsp+80], rax
    mov rax, [rsi+0]
    sub rax, [rsi+88]
    mov [rsp+88], rax
    mov rax, [rsi+8]
    sbb rax, [rsi+96]
    mov [rsp+96], rax
    mov rax, [rsi+16]
    sbb rax, [rsi+104]
    mov [rsp+104], rax
    mov rax, [rsi+24]
    sbb rax, [rsi+112]
    mov [rsp+112], rax
    mov rax, [rsi+32]
    sbb rax, [rsi+120]
    mov [rsp+120], rax
    mov rax, [rsi+40]
    sbb rax, [rsi+128]
    mov [rsp+128], rax
    mov rax, [rsi+48]
    sbb rax, [rsi+136]
    mov [rsp+136], rax
    mov rax, [rsi+56]
    sbb rax, [rsi+144]
    mov [rsp+144], rax
    mov rax, [rsi+64]
    sbb rax, [rsi+152]
    mov [rsp+152], rax
    mov rax, [rsi+72]
    sbb rax, [rsi+160]
    mov [rsp+160], rax
    mov rax, [rsi+80]
    sbb rax, [rsi+168]
    mov [rsp+168], rax
    mov rax, [rsp+88]
    add rax, [rip+p+0]
    mov [rsp+88], rax
    mov rax, [rsp+96]
    adc rax, [rip+p+8]
    mov [rsp+96], rax
    mov rax, [rsp+104]
    adc rax, [rip+p+16]
    mov [rsp+104], rax
    mov rax, [rsp+112]
    adc rax, [rip+p+24]
    mov [rsp+112], rax
    mov rax, [rsp+120]
    adc rax, [rip+p+32]
    mov [rsp+120], rax
    mov rax, [rsp+128]
    adc rax, [rip+p+40]
    mov [rsp+128], rax
    mov rax, [rsp+136]
    adc rax, [rip+p+48]
    mov [rsp+136], rax
    mov rax, [rsp+144]
    adc rax, [rip+p+56]
    mov [rsp+144], rax
    mov rax, [rsp+152]
    adc rax, [rip+p+64]
    mov [rsp+152], rax
    mov rax, [rsp+160]
    adc rax, [rip+p+72]
    mov [rsp+160], rax
    mov rax, [rsp+168]
    adc rax, [rip+p+80]
    mov [rsp+168], rax
    mov rax, [rsi+0]
    add rax, [rsi+0]
    mov [rsp+176], rax
    mov rax, [rsi+8]
    adc rax, [rsi+8]
    mov [rsp+184], rax
    mov rax, [rsi+16]
    adc rax, [rsi+16]
    mov [rsp+192], rax
    mov rax, [rsi+24]
    adc rax, [rsi+24]
    mov [rsp+200], rax
    mov rax, [rsi+32]
    adc rax, [rsi+32]
    mov [rsp+208], rax
    mov rax, [rsi+40]
    adc rax, [rsi+40]
    mov [rsp+216], rax
    mov rax, [rsi+48]
    adc rax, [rsi+48]
    mov [rsp+224], rax
    mov rax, [rsi+56]
    adc rax, [rsi+56]
    mov [rsp+232], rax
    mov rax, [rsi+64]
    adc rax, [rsi+64]
    mov [rsp+240], rax
    mov rax, [rsi+72]
    adc rax, [rsi+72]
    mov [rsp+248], rax
    mov rax, [rsi+80]
    adc rax, [rsi+80]
    mov [rsp+256], rax
    mov rax, [rsi+88]
    mov [rsp+264], rax
    mov rax, [rsi+96]
    mov [rsp+272], rax
    mov rax, [rsi+104]
    mov [rsp+280], rax
    mov rax, [rsi+112]
    mov [rsp+288], rax
    mov rax, [rsi+120]
    mov [rsp+296], rax
    mov rax, [rsi+128]
    mov [rsp+304], rax
    mov rax, [rsi+136]
    mov [rsp+312], rax
    mov rax, [rsi+144]
    mov [rsp+320], rax
    mov rax, [rsi+152]
    mov [rsp+328], rax
    mov rax, [rsi+160]
    mov [rsp+336], rax
    mov rax, [rsi+168]
    mov [rsp+344], rax
    // Re=(a0+a1)*(a0-a1+p)/R; Im=(2*a0)*a1/R, both canonical.
    mov rsi, rsp
    lea rdx, [rsp+88]
    call fp2_product
    lea rdi, [rbx+88]
    lea rsi, [rsp+176]
    lea rdx, [rsp+264]
    call fp2_product
    add rsp, 360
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
    sub rsp, 112
    .cfi_def_cfa_offset 168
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
.size fp2_product, .-fp2_product

.section .note.GNU-stack,"",@progbits
