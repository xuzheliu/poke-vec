#ifndef POKE_HD_TEST_INTERFACE_H
#define POKE_HD_TEST_INTERFACE_H

typedef enum {
    HD_BENCH_GENERIC,
    HD_BENCH_GLUING,
    HD_BENCH_THETA_CHAIN_CORE,
    HD_BENCH_THETA_CHAIN_SAME_INPUT,
} hd_bench_case_t;

int hd_generic_correctness(void);
int hd_gluing_correctness(void);
int hd_generic_bench(hd_bench_case_t which, int reps, int chain_reps);
int hd_gluing_bench(int reps);
#ifdef HD_FAIR_LEVEL
int hd_generic_fair(int reps, int samples, int warmup);
int hd_gluing_fair(int reps, int samples, int warmup);
int hd_splitting_fair(int reps, int samples, int warmup);
int hd_basis_fair(int reps, int samples, int warmup);
#endif

#ifdef HD_HAS_LVL5_CONTRACTS
int hd_boundary_correctness(void);
int hd_reduction_contract_correctness(void);
#endif

#endif
