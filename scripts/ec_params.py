#importing sys module
import sys
# importing os module
import os
# # importing click
# import click
# importing math
import math
# importing sage
from sage.all import *

import functools

# The following benchmarks are required for computing optimal strategies.
# The costs can be specified in arbitrary units and can be obtained by
# runing src/ec/ref/lvl1/test/mont.test or left as "None" to use a
# generic estimate.
# ++++++++++
p2 =  0   # cost of xdbl
q4 = 0    # cost of xeval4

##SqiSign lvl 1 costs
# p2 = 1766
# q4 = 2452

##SqiSign lvl 3 costs
#p2 = 4071
#q4 = 5224

##SqiSign lvl 5 costs
#p2 = 7755
#q4 = 9847
# ++++++++++

def fp2str(x : int, p : int):
    nwords = (p.bit_length()-1)//64 + 1
    X = hex(x%p)[2:]
    while len(X) < 16*nwords:
        X='0'+X
    output = '{ '
    for i in range(nwords):
        output += '0x'+X[16*(nwords-1-i):16*(nwords-i)]+', '
    output = output[:-2]+' }'
    return output

def list2str(x):
    out = '{ '
    for a in x:
        out += str(a)+', '
    out = out[:-2] + ' }'
    return out

# Optimal strategy
def strategy(n, p, q):
    S = { 1: [] }
    C = { 1: 0 }
    for i in range(2, n+1):
        b, cost = min(((b, C[i-b] + C[b] + b*p + (i-b)*q) for b in range(1,i)),
                      key=lambda t: t[1])
        S[i] = [b] + S[i-b] + S[b]
        C[i] = cost
    return S[n]

# Function to read poke_parameters.txt and initial config
def config():

    # Read file parameters
    f = open('poke_parameters.txt')
    lvl_input_line = f.readline()
    p_input_line = f.readline()
    B_input_line = f.readline()
    Cfactor_input_line = f.readline()
    f.close()
    try:
        p = int(p_input_line.split('0x')[-1],16)
        B = int(B_input_line.split(' = ')[-1])
        Cfactor = int(Cfactor_input_line.split(' = ')[-1])
        lvl = int(lvl_input_line.split(' = ')[-1])
        assert(B_input_line[:4+len(str(B))] == 'B = '+str(B) and p_input_line[:4+len(hex(p))] == 'p = '+hex(p))
    except:
        print("Error reading poke_parameters.txt. Ensure file contests have the following form:\nlvl = x\np = 0x[hexstring]\nB = [decimalstring]")
        exit(-1)

    # Factorization
    factorization = factor(p+1)
    if not factorization[0][0]==2 and factorization[1][0]==3:
        print("Error: prime does not have the form p = f*2^a*3^b-1")
        exit(-1)

    exp_params = {1 : [128, 162, 18], 3 : [192, 243, 27], 5 : [256, 324, 36]}
    POWER_OF_2 = exp_params[lvl][0]
    POWER_OF_3 = exp_params[lvl][1]
    if Cfactor != 1: POWER_OF_5 = exp_params[lvl][2]
    else: POWER_OF_5 = 1
    # POWER_OF_2 = factorization[0][1]
    # POWER_OF_3 = factorization[1][1]
    # POWER_OF_5 = factorization[2][1]
    Pfactors = [factor[0] for factor in factorization[1:] if factor[0] <= B]

    # factorization = factor(p-1)
    # Mfactors = [factor[0] for factor in factorization[1:] if factor[0] <= B]
    Mfactors = []
    return lvl,p,POWER_OF_2,POWER_OF_3,POWER_OF_5,Pfactors,Mfactors


sys.setrecursionlimit(1500)

# n = length of chain
# M = Cost of Multiplication
# S = Cost of Squaring
# I = Cost of Inversion
# data = [n, M, S, I]
def optimised_strategy(n, M, S, I):
    """
    A modification of

    Algorithm 60: https://sike.org/files/SIDH-spec.pdf Shown to be appropriate
    for (l,l)-chains in https://ia.cr/2023/508

    Which allows the leftmost branch to have a different cost for the rest of
    the tree. This is partiularly useful for (2,2) isogenies, where the gluing
    doubling and images have a much higher cost than the rest of the tree.

    Thanks to Robin Jadoul for helping with the implementation of this function
    via personal communication
    """

    # Define the costs and initalise the nodes which we store during doubling
    left_cost = (8*M + 8*S, 12*M + 12*S)       # (regular_cost, left_branch_cost) Double
    right_cost = (4*M + 4*S, 84*M + 18*S)  # (regular_cost, first_right_cost) Images
    checkpoints = ({}, {})  # (inner, left edge)

    @functools.cache
    def cost(n, leftmost):
        """
        The minimal cost to get to all children of a height `n` tree.
        If `leftmost` is true, we're still on the leftmost edge of the "outermost" tree

        Updates a global "Check points" which are the points along a branch which we
        keep for later
        """
        if n <= 1:
            return 0  # no cost here

        c = float("inf")
        for i in range(1, n):  # where to branch off
            # We need `i` moves on the left branch and `n - i` on the right branch
            # to make sure the corresponding subtrees don't overlap and everything
            # is covered exactly once
            thiscost = sum([
                cost(n - i, leftmost),    # We still need to finish off our walk to the left
                i * left_cost[leftmost],  # The cost for the moves on the left branch
                cost(i, False),           # The tree on the right side, now definitely not leftmost
                right_cost[leftmost] + (n - i - 1) * right_cost[False],  # The cost of moving right, maybe one at the first right cost
            ])
            # If a new lower cost has been found, update values
            if thiscost < c:
                c = thiscost
                checkpoints[leftmost][n] = i
        return c

    def convert(n, checkpoints):
        """
        Given a list of checkpoints, convert this to a list of
        the number of doublings to compute and keep before
        pushing everything through an isogeny. This forces the
        output to match the more usual implementation, e.g.
        https://crypto.stackexchange.com/a/58377

        Warning! Everything about this function is very hacky, but does the job!
        """
        kernels = [n]
        doubles = []
        leftmost = 1

        # We always select the last point in our kernel
        while kernels != []:
            point = kernels[-1]
            if point == 1:
                # Remove this point and push everything through the isogeny
                kernels.pop()
                kernels = [k - 1 for k in kernels]
                leftmost = 0
            else:
                # checkpoints tells us to double this d times
                d = checkpoints[leftmost][point]
                # Remember that we did this
                doubles.append(d)
                kernels.append(point - d)
        return doubles

    # Compute the cost and populate the checkpoints
    c = cost(n, True)

    # Use the checkpoints to compute the list
    l = convert(n, checkpoints)

    return l

# Cost model for the lvl1 vectorized 3-isogeny strategy.  The eval cost
# counts the six protocol image points plus the current stack depth, packed
# into the high-parallelism 8x/4x layouts used by vec_3isog_strategy.
VEC3ISOG_STRATEGY_STACK_BOUND = 16
VEC3ISOG_TPL_COST = 40
VEC3ISOG_EVAL8_COST = 100
VEC3ISOG_EVAL4_COST = 60

# optimal strategy for 3^b-isogeny
def strategy3(nstep):
    eval_cost = 27420
    tpl_cost = 53200
    costs = [-1 for _ in range(nstep + 1)]
    strategy_tree = [0 for _ in range(nstep + 1)]
    costs[0] = 0
    costs[1] = 0
    costs[2] = eval_cost + tpl_cost
    strategy_tree[2] = [1, 1]
    def compute_costs(n):
        if costs[n] != -1:
            return costs[n]
        min = -1
        for i in range(1, n):
            c_cost = tpl_cost * i + compute_costs(n-i) + eval_cost * (n-i) + compute_costs(i)
            if min == -1 or min > c_cost:
                min = c_cost
                strategy_tree[n] = [i, n-i]
        costs[n] = min
        return costs[n]
    strategy_arr = []
    def get_strategy3(n):
        if n == 1: return
        strategy_arr.append(strategy_tree[n][0])
        get_strategy3(n-strategy_tree[n][0])
        get_strategy3(n-strategy_tree[n][1])
    compute_costs(nstep)
    get_strategy3(nstep)
    return strategy_arr

def strategy3_vec(nstep, stack_bound=VEC3ISOG_STRATEGY_STACK_BOUND, tpl_cost=VEC3ISOG_TPL_COST,
                  eval8_cost=VEC3ISOG_EVAL8_COST, eval4_cost=VEC3ISOG_EVAL4_COST):
    def vector_eval_cost(depth):
        total_targets = depth + 6
        batches8 = total_targets // 8
        remaining = total_targets - 8 * batches8
        tail_cost = 0
        if remaining > 4:
            tail_cost = eval8_cost
        elif remaining > 0:
            tail_cost = eval4_cost
        return batches8 * eval8_cost + tail_cost

    @functools.cache
    def compute_costs(n, depth):
        if n <= 1:
            return vector_eval_cost(depth)
        if depth >= stack_bound:
            return float("inf")

        best_cost = float("inf")
        for i in range(1, n):
            cost = i * tpl_cost + compute_costs(n - i, depth + 1) + compute_costs(i, depth)
            if cost < best_cost:
                best_cost = cost
        return best_cost

    @functools.cache
    def best_branch(n, depth):
        best_cost = float("inf")
        best_i = 0
        for i in range(1, n):
            cost = i * tpl_cost + compute_costs(n - i, depth + 1) + compute_costs(i, depth)
            if cost < best_cost:
                best_cost = cost
                best_i = i
        if best_i == 0:
            raise ValueError("No vector strategy fits the stack bound")
        return best_i

    strategy_arr = []
    def get_strategy3_vec(n, depth):
        if n == 1:
            return
        i = best_branch(n, depth)
        strategy_arr.append(i)
        get_strategy3_vec(n - i, depth + 1)
        get_strategy3_vec(i, depth)

    compute_costs(nstep, 0)
    get_strategy3_vec(nstep, 0)
    return strategy_arr

# Cost model for the lvl1 vectorized (2,2)-isogeny HD theta-chain strategy.
# These default cycle weights are calibrated from the current RADIX-52 AVX-512
# kernels and intentionally model the packed 8x/4x/2x eval batching rather than
# scalar M/S/I counts.
VEC22_XDBLADD_COST = 1.0
VEC22_THETA_DBL2X_COST = 3220.50
VEC22_GLUE_FIXED_COST = 122567.75 + 5893.47 + 3 * 6336.39
VEC22_GLUE_STACK_SLOT_COST = 7633.22 + 18694.79
VEC22_CODOMAIN_MID_COST = 3662.32
VEC22_CODOMAIN_LATE_COST = 2783.90
VEC22_CODOMAIN_LAST_COST = 2783.90
VEC22_PRECOMP_COST = 2156.66
VEC22_EVAL2_COST = 1954.47
VEC22_EVAL4_COST = 6858.68 / 2
VEC22_EVAL8_COST = 6813.40
VEC22_PROXY_GRID = (
    (3000, 1, 1500, 20000),
    (3000, 1, 2000, 30000),
    (3220, 1, 1500, 20000),
    (3220, 1, 2000, 20000),
    (3220, 1, 2000, 30000),
    (3500, 1, 1500, 20000),
    (3500, 1, 2000, 20000),
    (3500, 1, 2000, 30000),
    (3500, 1, 2500, 30000),
)

def stragey22_proxy_strategy(n, left_regular, left_left, right_regular, right_first):
    checkpoints = ({}, {})

    @functools.cache
    def cost(n, leftmost):
        if n <= 1:
            return 0

        best_cost = float("inf")
        best_i = 1
        for i in range(1, n):
            thiscost = sum([
                cost(n - i, leftmost),
                i * (left_left if leftmost else left_regular),
                cost(i, False),
                right_first if leftmost else right_regular,
                (n - i - 1) * right_regular,
            ])
            if thiscost < best_cost:
                best_cost = thiscost
                best_i = i
        checkpoints[leftmost][n] = best_i
        return best_cost

    def convert(n):
        kernels = [n]
        doubles = []
        leftmost = 1

        while kernels:
            point = kernels[-1]
            if point == 1:
                kernels.pop()
                kernels = [k - 1 for k in kernels]
                leftmost = 0
            else:
                d = checkpoints[leftmost][point]
                doubles.append(d)
                kernels.append(point - d)
        return doubles

    cost(n, True)
    return convert(n)

def stragey22_eval_hp_cost(point_count,
                           eval2_cost=VEC22_EVAL2_COST,
                           eval4_cost=VEC22_EVAL4_COST,
                           eval8_cost=VEC22_EVAL8_COST):
    batches8 = point_count // 8
    rem = point_count - 8 * batches8
    tail_cost = {
        0: 0,
        2: eval2_cost,
        4: eval4_cost,
        6: eval4_cost + eval2_cost,
    }[rem]
    return batches8 * eval8_cost + tail_cost

def stragey22_score(strategy,
                    e,
                    max_stack=256,
                    xdbladd_cost=VEC22_XDBLADD_COST,
                    theta_dbl2x_cost=VEC22_THETA_DBL2X_COST,
                    glue_fixed_cost=VEC22_GLUE_FIXED_COST,
                    glue_stack_slot_cost=VEC22_GLUE_STACK_SLOT_COST,
                    codomain_mid_cost=VEC22_CODOMAIN_MID_COST,
                    codomain_late_cost=VEC22_CODOMAIN_LATE_COST,
                    codomain_last_cost=VEC22_CODOMAIN_LAST_COST,
                    precomp_cost=VEC22_PRECOMP_COST):
    level = [0 for _ in range(max_stack)]
    idx = 0
    len_count = 0
    gluing_stack_len = 1
    xdbladd_count = 0

    while len_count != e - 1:
        if idx >= len(strategy):
            return None
        d = strategy[idx]
        if d <= 0 or len_count + d > e - 1 or gluing_stack_len >= max_stack:
            return None
        xdbladd_count += d
        len_count += d
        gluing_stack_len += 1
        level[gluing_stack_len - 1] = d
        idx += 1

    generic_stack_len = gluing_stack_len - 1
    stack = generic_stack_len
    total = glue_fixed_cost + generic_stack_len * glue_stack_slot_cost
    total += xdbladd_count * xdbladd_cost
    max_seen_stack = stack
    two_x_tail_count = 0

    for round_idx in range(e - 1):
        target = e - round_idx - 2
        len_count = sum(level[:stack])
        while len_count != target:
            if idx >= len(strategy):
                return None
            d = strategy[idx]
            if d <= 0 or len_count + d > target or stack >= max_stack:
                return None
            len_count += d
            total += d * theta_dbl2x_cost
            level[stack] = d
            stack += 1
            idx += 1
            max_seen_stack = max(max_seen_stack, stack)

        if round_idx == e - 2:
            total += codomain_last_cost
        elif round_idx < e - 3:
            total += codomain_mid_cost
        else:
            total += codomain_late_cost

        stack -= 1
        active_points = 6 + 2 * stack
        if active_points % 8 in (2, 6):
            two_x_tail_count += 1
        total += stragey22_eval_hp_cost(active_points)
        if round_idx + 1 < e - 1:
            total += precomp_cost

    return total, max_seen_stack, two_x_tail_count

def stragey22_vec(e):
    best = None
    best_strategy = None
    for params in VEC22_PROXY_GRID:
        strategy = stragey22_proxy_strategy(e, *params)
        scored = stragey22_score(strategy, e)
        if scored is None:
            continue
        candidate = scored + (tuple(strategy),)
        if best is None or candidate < best:
            best = candidate
            best_strategy = strategy
    if best_strategy is None:
        raise ValueError("No valid vectorized (2,2)-chain strategy found")
    return best_strategy

if __name__ == '__main__':
    lvl,p,POWER_OF_2,POWER_OF_3,POWER_OF_5,Pfactors,Mfactors = config()
    PMfactors = Pfactors + Mfactors

    if p2==0 and q4==0:
        p2 = 10
        q4 = 13

    sizeI = [ceil(sqrt((l-1)/4)) for l in PMfactors]
    sizeJ = [floor((l-1)/4/ceil(sqrt((l-1)/4))) for l in PMfactors]
    sizeK = [int((l-1)/2 - 2*ceil(sqrt((l-1)/4))*floor((l-1)/4/ceil(sqrt((l-1)/4)))) for l in PMfactors]

    number_strategy_4_isog = POWER_OF_2//2+10
    number_strategy_dim2_isog = POWER_OF_2//2+10

    # For Dlog_3
    THREEe = 0
    THREEpE = 1
    while THREEpE * 3 < 2**64:
        THREEpE *= 3
        THREEe += 1

    # For Dlog_5
    FIVEe = 0
    FIVEpE = 1
    while FIVEpE * 5 < 2**64:
        FIVEpE *= 5
        FIVEe += 1
    # lvls = [128, 192, 256]
    # ISOG_LEN2 = lvls[lvl] - 2
    # ISOG_LEN3 = ceil(lvls[lvl]*2 * log(2,3))
    # ISOG_LEN5 = ceil(lvls[lvl]/3 * log(2,5))

    THREEpF_bitlen = ceil(log(3**POWER_OF_3, 2))
    FIVEpF_bitlen = ceil(log(5**POWER_OF_5, 2))
    THREE_FIVE_bitlen = ceil(log(3**POWER_OF_3 * 5**POWER_OF_5, 2))

    f = open('include/ec_params.h', 'w')
    print("computing ec_params.h")
    f.write('#ifndef EC_PARAMS_H\n')
    f.write('#define EC_PARAMS_H\n')
    f.write('\n')
    f.write('#include <fp_constants.h>\n')
    f.write('\n')
    f.write(f'#define POWER_OF_2 {POWER_OF_2}\n')
    f.write(f'#define POWER_OF_3 {POWER_OF_3}\n')
    f.write(f'#define POWER_OF_5 {POWER_OF_5}\n')
    f.write(f'#define THREEe {THREEe}\n')
    f.write(f'#define FIVEe {FIVEe}\n')
    f.write(f'#define THREEpF_bitlen {THREEpF_bitlen}\n')
    f.write(f'#define FIVEpF_bitlen {FIVEpF_bitlen}\n')
    f.write(f'#define THREE_FIVE_bitlen {THREE_FIVE_bitlen}\n')
    f.write('\n')
    f.write(f'static digit_t TWOpF[NWORDS_ORDER] = {fp2str(2**POWER_OF_2, p)}; // Fp representation for the power of 2\n')
    f.write(f'static digit_t TWOpFm1[NWORDS_ORDER] = {fp2str(2**(POWER_OF_2-1), p)}; // Fp representation for half the power of 2\n')
    f.write(f'static digit_t THREEpE[NWORDS_ORDER] = {fp2str(THREEpE, p)}; // THREEpE = 3^THREEe < 2^64\n')
    f.write(f'static digit_t THREEpF[NWORDS_ORDER] = {fp2str(3**(POWER_OF_3), p)}; // Fp representation for the power of 3\n')
    f.write(f'static digit_t FIVEpE[NWORDS_ORDER] = {fp2str(FIVEpE, p)}; // FIVEpE = 5^FIVEe < 2^64\n')
    f.write(f'static digit_t FIVEpF[NWORDS_ORDER] = {fp2str(5**(POWER_OF_5), p)}; // Fp representation for the power of 5\n')
    f.write(f'static digit_t THREE_FIVE_pF[NWORDS_ORDER] = {fp2str(5**(POWER_OF_5) * 3**(POWER_OF_3), p)}; // Fp representation for 3^e*5^f\n')
    f.write(f'static digit_t THREEpFdiv2[NWORDS_ORDER] = {fp2str(3**(POWER_OF_3)//2, p)}; // Floor of half the power of 3\n')
    f.write(f'static digit_t FIVEpFdiv2[NWORDS_ORDER] = {fp2str(5**(POWER_OF_5)//2, p)}; // Floor of half the power of 5\n')
    f.write('\n')
    f.write('#define scaled 1 // unscaled (0) or scaled (1) remainder tree approach for squareroot velu\n')
    f.write('#define gap 83 // Degree above which we use squareroot velu reather than traditional\n')
    f.write('\n')
    f.write(f'#define P_LEN {len(Pfactors)} // Number of odd primes in p+1\n')
    f.write(f'#define M_LEN {len(Mfactors)} // Number of odd primes in p-1\n')
    f.write('\n')
    f.write('// Bitlength of the odd prime factors\n')
    f.write(f'static digit_t p_plus_minus_bitlength[P_LEN + M_LEN] = \n\t{list2str([int(l).bit_length() for l in Pfactors] + [int(l).bit_length() for l in Mfactors])};\n')
    f.write('\n')
    f.write('// p+1 divided by the power of 2\n')
    f.write(f'static digit_t p_cofactor_for_2f[{(((p+1)//2**POWER_OF_2).bit_length()-1)//64+1}] = {fp2str((p+1)//2**POWER_OF_2, (p+1)//2**POWER_OF_2+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_2F_BITLENGTH {((p+1)//2**POWER_OF_2).bit_length()}\n')
    f.write('\n')
    f.write('// p+1 divided by the power of 3\n')
    f.write(f'static digit_t p_cofactor_for_3g[{(((p+1)//3**POWER_OF_3).bit_length()-1)//64+1}] = {fp2str((p+1)//3**POWER_OF_3, (p+1)//3**POWER_OF_3+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_3G_BITLENGTH {((p+1)//3**POWER_OF_3).bit_length()}\n')
    f.write('\n')
    f.write('// p+1 divided by the power of 5\n')
    f.write(f'static digit_t p_cofactor_for_5h[{(((p+1)//5**POWER_OF_5).bit_length()-1)//64+1}] = {fp2str((p+1)//5**POWER_OF_5, (p+1)//5**POWER_OF_5+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_5H_BITLENGTH {((p+1)//5**POWER_OF_5).bit_length()}\n')
    f.write('\n')
    f.write('// p+1 divided by the powers of 2 and 3\n')
    f.write(f'static digit_t p_cofactor_for_6fg[{(((p+1)//3**POWER_OF_3//2**POWER_OF_2).bit_length()-1)//64+1}] = {fp2str((p+1)//3**POWER_OF_3//2**POWER_OF_2, (p+1)//3**POWER_OF_3//2**POWER_OF_2+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_6FG_BITLENGTH {((p+1)//3**POWER_OF_3//2**POWER_OF_2).bit_length()}\n')
    f.write('\n')
    f.write('// p+1 divided by the powers of 3 and 5\n')
    f.write(f'static digit_t p_cofactor_for_35gh[{(((p+1)//3**POWER_OF_3//5**POWER_OF_5).bit_length()-1)//64+1}] = {fp2str((p+1)//3**POWER_OF_3//5**POWER_OF_5, (p+1)//3**POWER_OF_3//5**POWER_OF_5+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_35GH_BITLENGTH {((p+1)//3**POWER_OF_3//5**POWER_OF_5).bit_length()}\n')
    f.write('\n')
    f.write('// p+1 divided by the powers of 2, 3 and 5\n')
    f.write(f'static digit_t p_cofactor_for_235fgh[{(((p+1)//3**POWER_OF_3//2**POWER_OF_2//5**POWER_OF_5).bit_length()-1)//64+1}] = {fp2str((p+1)//3**POWER_OF_3//2**POWER_OF_2//5**POWER_OF_5, (p+1)//3**POWER_OF_3//2**POWER_OF_2//5**POWER_OF_5+1)};\n')
    f.write(f'#define P_COFACTOR_FOR_235FGH_BITLENGTH {((p+1)//3**POWER_OF_3//2**POWER_OF_2//5**POWER_OF_5).bit_length()}\n')
    f.write('\n')
    f.write('// Strategy for 3-isogenies\n')
    f.write(f'static int STRATEGY3[{POWER_OF_3 - 1}]=')
    f.write(f'{list2str(strategy3(POWER_OF_3))};\n')
    f.write('\n')
    if POWER_OF_3 == 162:
        f.write('// Strategy for vectorized lvl1 3-isogenies\n')
        f.write('#define STRATEGY3_VEC_AVAILABLE 1\n')
        f.write(f'#define STRATEGY3_VEC_STACK_BOUND {VEC3ISOG_STRATEGY_STACK_BOUND}\n')
        f.write(f'#define STRATEGY3_VEC_TPL_COST {VEC3ISOG_TPL_COST}\n')
        f.write(f'#define STRATEGY3_VEC_EVAL8_COST {VEC3ISOG_EVAL8_COST}\n')
        f.write(f'#define STRATEGY3_VEC_EVAL4_COST {VEC3ISOG_EVAL4_COST}\n')
        f.write(f'static int STRATEGY3_VEC[{POWER_OF_3 - 1}]=')
        f.write(f'{list2str(strategy3_vec(POWER_OF_3))};\n')
        f.write('\n')
    f.write('// Strategy for 4-isogenies\n')
    f.write(f'static int STRATEGY4[{number_strategy_dim2_isog}][{POWER_OF_2//2}]='+'{\n')
    for i in range(0,number_strategy_4_isog):
        f.write(f'{list2str(strategy((POWER_OF_2-i)//2, 2*p2, q4)+[0]*((i+1)//2))},\n')
    f.write(f''+'};')
    f.write('\n')
    f.write('// Optimal sizes for I,J,K in squareroot Velu\n')
    f.write(f'static int sizeI[{len(sizeI)}] =\n\t{list2str(sizeI)};\n')
    f.write(f'static int sizeJ[{len(sizeJ)}] =\n\t{list2str(sizeJ)};\n')
    f.write(f'static int sizeK[{len(sizeK)}] =\n\t{list2str(sizeK)};\n')
    f.write('\n')
    f.write(f'#define sI_max {max(sizeI)}\n')
    f.write(f'#define sJ_max {max(sizeJ)}\n')
    f.write(f'#define sK_max {max(max(sizeK), 83)}\n')
    f.write('\n')
    # f.write(f'#define ceil_log_sI_max {ceil(log(max(sizeI),2))}\n')
    # f.write(f'#define ceil_log_sJ_max {ceil(log(max(sizeJ),2))}\n')
    f.write('\n')
    f.write('// Strategies for dim2 isogenies\n')
    f.write(f'static int strategies[{number_strategy_dim2_isog}][{POWER_OF_2-1}]='+'{\n')
    for i in range(0,number_strategy_dim2_isog):
        f.write(f'{list2str(optimised_strategy(POWER_OF_2-i,75,52,3314)+[0]*(i))},\n')
    f.write(f''+'};')
    f.write('\n')
    f.write('// Vectorized lvl1 opt strategy for dim2 (2,2)-isogenies\n')
    stragey22 = stragey22_vec(POWER_OF_2 - 2)
    f.write(f'static int stragey22[{POWER_OF_2-1}] =\n\t{list2str(stragey22+[0]*(POWER_OF_2-1-len(stragey22)))};\n')
    f.write('\n')
    f.write('#endif\n')

    f.close()
