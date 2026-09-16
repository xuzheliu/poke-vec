.intel_syntax noprefix
.text
.globl test_abi
.type test_abi, @function
test_abi:
    push rbx
    push rbp
    push r12
    push r13
    push r14
    push r15
    sub rsp, 24
    mov [rsp], rdi
    mov rdi, rsi
    mov rsi, rdx
    mov rdx, rcx
    mov ebx, 0x11223344
    mov ebp, 0x22334455
    mov r12d, 0x33445566
    mov r13d, 0x44556677
    mov r14d, 0x55667788
    mov r15d, 0x66778899
    call QWORD PTR [rsp]
    xor eax, eax
    cmp rbx, 0x11223344
    jne .Ldone
    cmp rbp, 0x22334455
    jne .Ldone
    cmp r12, 0x33445566
    jne .Ldone
    cmp r13, 0x44556677
    jne .Ldone
    cmp r14, 0x55667788
    jne .Ldone
    cmp r15, 0x66778899
    jne .Ldone
    mov eax, 1
.Ldone:
    add rsp, 24
    pop r15
    pop r14
    pop r13
    pop r12
    pop rbp
    pop rbx
    ret
.size test_abi, .-test_abi
.section .note.GNU-stack,"",@progbits
