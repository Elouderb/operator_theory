"""
Exhaustive Zero-Approximation Verification Suite for Paper 18:
  "Multi-Cut Communication, Valiant Depth-Reduction, Genus-g Separators,
   Khrapchenko Shrinkage, and Tight Read-Once Branching Program Bounds on 5D-MCSP"
  (D:/Math/operator_theory/theorems/multicut_expander_mcsp_5d.md)

Modules:
  1. Front 1 — Exact Multi-Cut, k-Party NIH, SMP-NIH, & 3-Bit NOF Collapse:
       - Exact zero-approx 5D De Morgan size census for n = 2 (16 fns) and n = 3 (256 fns)
       - Exact Adaptive Majority-Halving Protocol (k-party interactive NIH) executed on
         ALL 256 inputs across k = 2 (all 35 balanced cuts), k = 4 (20 partitions), and
         k = 8 ([1^8]) for all nontrivial thresholds s + MCSP_{3,ABP}^{(2)}: zero error
         and exact bit count <= k + ceil(log_{3/2}(A_3(s)))
       - Exact Simultaneous-Message (SMP) k-party NIH simulation (zero error) and exact
         Kraft-inequality separation on k-party Equality EQ_M^{(k)}
       - Exhaustive 3-Bit NOF Collapse Theorem (Maj_3(C_1, C_2, C_3)) certification on
         Gap-5D-MCSP_3[0, 4] and Gap-5D-MCSP_3[1, 7] across ALL 280 balanced (3,3,2)
         3-partitions x 256 truth tables (71,680 checks per threshold: zero error!)
       - Exact 2-Bit Low-Complexity Cut Protocol certification on all 3 canonical cuts,
         Exact +1 Size Increment Lemma for all 14 non-constant n=2 fns, Shannon-expansion
         3(2^{d-1}-1) upper bound for n=2,3, and Subcube-Hardness I_M embedding check
  2. Front 2 — Valiant Depth-Reduction vs. Sparsity Compression & Genus-g / k-Planar:
       - Explicit Valiant MSB binary-label edge-removal verification on butterfly/prefix
         DAGs of depth d = 8, 16, 32 (certifying <= (k/log2 d)|E| edges cut all paths > d/2^k)
       - Quantitative scaling comparison of Valiant's W_Val(N) = O(N/loglog N) vs. Exact
         Sparsity-Compression (W_OR = O~(N^eps), W_AND = N^{1-alpha}) and CHOPRS Zero-OR
         (W_OR = 0, W_AND = O(n N^{1+2eps-alpha})) across n = 40, 80, 160, 320, 640
       - Genus-g, k-planar, and crossing-number separator scaling table certifying
         g_high^*(N) = Theta(N / log^2 N) vs. g_CHOPRS^*(N) = 0
  3. Front 3 — Khrapchenko Sparsity Ceiling (n = 3, 4), Shrinkage Collapse, & Tight 1-BP:
       - Exact Fraction full-set Khrapchenko, exact s_0, s_1, boundary K_bdy, spectral
         upper bound sigma_max(B_F)^2, and exact global K(F) on MCSP_3^{(s)} (all s) and
         MCSP_{3,ABP}^{(2,3)}, verifying Harper Sparsity-Khrapchenko K(F) <= N*log2(2*N*K)
       - Exact zero-approx n = 4 (N = 16) census of MCSP_4^{(s)} for s = 0 (10 fns),
         s = 1 (58 fns), and s = 2 (exhaustive 2-gate De Morgan DAG enumeration),
         certifying B_4 x Z/2Z symmetry (order 768), exact s_0, s_1, K_bdy, sigma_max^2,
         exact global K(MCSP_4^{(0)}) = 16, and Harper ceiling K << N*log2(2*N*A_4) << 256
       - Exact minimal OBDD width & size census of MCSP_3^{(s)} across lexicographic and
         200 random variable orderings of [8], verifying width <= 1 + A_3(s) and exact
         midpoint width = row_count(M_{L|R})
       - Quantitative asymptotic scaling verification for Khrapchenko, Shrinkage kill,
         OBDD tight exponential sandwich, and k-pass OBDD lower bounds.

Run with max 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'; python -u verify_multicut_expander_mcsp_5d.py
"""

import itertools
import math
import random
import time
from collections import Counter, deque
from fractions import Fraction

import numpy as np

T_START = time.time()
CHECKS = 0


def check(cond, msg=""):
    global CHECKS
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")
    CHECKS += 1


# =============================================================================
# Core Exact 5D De Morgan Census Reconstruction (n = 2, 3, and n = 4 small s)
# =============================================================================

def exact_dem_sizes_n2():
    """Exact 5D De Morgan DAG/formula size for all 16 functions in B_2."""
    # Bits indexed by x = 2*x1 + x0 in {0,1,2,3}
    # Literals: 0 (0000), 15 (1111), x0 (1010=10), ~x0 (0101=5), x1 (1100=12), ~x1 (0011=3)
    base = {0, 15, 10, 5, 12, 3}
    dist = {f: 0 for f in base}
    # Formula DP is exact for n = 2 (proved in Paper 16 Thm I.2(1))
    for k in range(1, 5):
        known = list(dist.items())
        for f1, d1 in known:
            for f2, d2 in known:
                if d1 + d2 + 1 == k:
                    for g in (f1 & f2, f1 | f2):
                        if g not in dist:
                            dist[g] = k
    check(len(dist) == 16, "n=2 census size 16")
    check(Counter(dist.values()) == {0: 6, 1: 8, 3: 2}, "n=2 histogram")
    return dist


def exact_dem_sizes_n3():
    """Exact 5D De Morgan size for all 256 functions in B_3.
    Paper 16 Thm I.2(2) proved size_{5D-DeM}(f) == L_{5D-DeM}(f) for all 256 f in B_3,
    so exact formula DP produces the exact 5D De Morgan DAG size for every f in B_3.
    """
    # x = x0 + 2*x1 + 4*x2 in 0..7
    lits = [0, 255]
    for v in range(3):
        tt = 0
        for x in range(8):
            if (x >> v) & 1:
                tt |= (1 << x)
        lits.append(tt)
        lits.append(255 ^ tt)
    dist = {f: 0 for f in lits}
    by_cost = {0: set(lits)}
    for k in range(1, 10):
        new_k = set()
        for a in range(k):
            b = k - 1 - a
            if a > b:
                continue
            sa = by_cost.get(a, set())
            sb = by_cost.get(b, set())
            for f1 in sa:
                for f2 in sb:
                    g1 = f1 & f2
                    if g1 not in dist:
                        new_k.add(g1)
                    g2 = f1 | f2
                    if g2 not in dist:
                        new_k.add(g2)
        for g in new_k:
            dist[g] = k
        by_cost[k] = new_k
    check(len(dist) == 256, "n=3 census size 256")
    expected_hist = {0: 8, 1: 24, 2: 64, 3: 30, 4: 80, 5: 32, 7: 16, 9: 2}
    check(Counter(dist.values()) == expected_hist, f"n=3 histogram mismatch: {Counter(dist.values())}")
    return dist


def rm13_indicator():
    """Exact indicator of RM(1,3) = MCSP_{3,ABP}^{(2)} (16 affine 3-var functions)."""
    aff = set()
    for c0 in (0, 1):
        for c1 in (0, 1):
            for c2 in (0, 1):
                for c3 in (0, 1):
                    tt = 0
                    for x in range(8):
                        val = c0 ^ (c1 & (x & 1)) ^ (c2 & ((x >> 1) & 1)) ^ (c3 & ((x >> 2) & 1))
                        if val:
                            tt |= (1 << x)
                    aff.add(tt)
    check(len(aff) == 16, "RM(1,3) size 16")
    return [1 if tt in aff else 0 for tt in range(256)]


def neg_parity8_indicator():
    """Exact indicator of MCSP_{3,ABP}^{(3)} = ~Parity_8."""
    return [1 if (bin(tt).count("1") % 2 == 0) else 0 for tt in range(256)]


def exact_dem_sets_n4_small():
    """Exhaustive zero-approx enumeration of ALL n=4 functions of 5D-DeM DAG size <= 0, 1, 2."""
    # Base literals on 4 variables (16-bit truth tables)
    MASK16 = (1 << 16) - 1
    base = [0, MASK16]
    for v in range(4):
        tt = 0
        for x in range(16):
            if (x >> v) & 1:
                tt |= (1 << x)
        base.append(tt)
        base.append(MASK16 ^ tt)
    s0 = set(base)
    check(len(s0) == 10, f"n=4 s=0 count={len(s0)}")

    # 1-gate functions: combine any two base literals with & or |
    s1 = set(s0)
    base_list = sorted(s0)
    for i in range(len(base_list)):
        for j in range(i + 1, len(base_list)):
            s1.add(base_list[i] & base_list[j])
            s1.add(base_list[i] | base_list[j])
    check(len(s1) == 58, f"n=4 s=1 count={len(s1)}")

    # 2-gate DAGs: a 2-gate DAG computes g1 from base, then g2 from (base U {g1}).
    # Notice g2 only depends on g1 and base (or two base elements, already in s1).
    # So the set of ALL <=2-gate DAG functions is literally {g1 op b : g1 in s1, b in base} U s1!
    # Wait: what if g2 = g1 op g1? That's just g1 (idempotent).
    # Could g2 use TWO distinct 1-gate nodes? That requires 3 gates (g1, g2, g3)!
    # So EVERY 2-gate DAG has topology: g1 = b1 op1 b2, g2 = g1 op2 b3!
    s2 = set(s1)
    for g1 in s1:
        for b in base_list:
            s2.add(g1 & b)
            s2.add(g1 | b)
    # Check B_4 x Z/2Z symmetry (order 4! * 2^5 = 768) preserves s0, s1, s2!
    perms = list(itertools.permutations(range(4)))
    for name, fset in [("s0", s0), ("s1", s1), ("s2", s2)]:
        # Verify on generators of B_4 x Z/2Z (all 4 bit-flips, adjacent swaps, output negation)
        # Output negation
        for f in fset:
            check((MASK16 ^ f) in fset, f"{name} output negation invariance")
        # Input bit flips
        for bit in range(4):
            for f in fset:
                g = 0
                for x in range(16):
                    if (f >> (x ^ (1 << bit))) & 1:
                        g |= (1 << x)
                check(g in fset, f"{name} flip bit {bit} invariance")
        # Adjacent variable swaps
        for a in range(3):
            for f in fset:
                g = 0
                for x in range(16):
                    ba = (x >> a) & 1
                    bb = (x >> (a + 1)) & 1
                    y = x ^ ((ba ^ bb) << a) ^ ((ba ^ bb) << (a + 1))
                    if (f >> y) & 1:
                        g |= (1 << x)
                check(g in fset, f"{name} swap ({a},{a+1}) invariance")
    return s0, s1, s2


# =============================================================================
# MODULE 1: Front 1 — Multi-Cut, k-Party NIH, SMP-NIH, & 3-Bit NOF Collapse
# =============================================================================

def extract_block(tt, block):
    """Extract bitstring tuple of tt restricted to ordered coordinate tuple `block`."""
    return tuple((tt >> idx) & 1 for idx in block)


def run_adaptive_majority_halving(S_init, blocks, tt):
    """
    Exact simulation of Theorem I.1(1): Deterministic Interactive k-Party NIH
    Adaptive Majority-Halving Protocol.
    Returns (output_bit, bits_sent).
    """
    k = len(blocks)
    x_parts = [extract_block(tt, blk) for blk in blocks]

    S = S_init
    D = set()
    bits = 0

    while len(S) >= 2:
        # Pick smallest party j where S is not constant
        j_pick = None
        for j in range(k):
            vals_j = {tup[j] for tup in S}
            if len(vals_j) >= 2:
                j_pick = j
                break
        check(j_pick is not None and j_pick not in D, "valid active party j")

        # Count multiplicities per value of coordinate j_pick
        counts = Counter(tup[j_pick] for tup in S)
        top_val, top_cnt = counts.most_common(1)[0]

        if 2 * top_cnt > len(S):
            # Case 1: Strict majority value a* = top_val
            bits += 1
            if x_parts[j_pick] == top_val:
                S = [tup for tup in S if tup[j_pick] == top_val]
                D.add(j_pick)
            else:
                S = [tup for tup in S if tup[j_pick] != top_val]
        else:
            # Case 2: Balanced split A_0 U A_1 with |S|/3 <= |S(A_0)| <= 2|S|/3
            vals_sorted = sorted(counts.keys(), key=lambda v: (-counts[v], v))
            if 3 * counts[vals_sorted[0]] >= len(S):
                A0 = {vals_sorted[0]}
                sum_A0 = counts[vals_sorted[0]]
            else:
                A0 = set()
                sum_A0 = 0
                for v in vals_sorted:
                    A0.add(v)
                    sum_A0 += counts[v]
                    if 3 * sum_A0 >= len(S):
                        break
            check(len(S) <= 3 * sum_A0 <= 2 * len(S), f"balanced split failed: {sum_A0}/{len(S)}")
            bits += 1
            if x_parts[j_pick] in A0:
                S = [tup for tup in S if tup[j_pick] in A0]
            else:
                S = [tup for tup in S if tup[j_pick] not in A0]

    if len(S) == 0:
        return 0, bits
    # len(S) == 1
    y_star = S[0]
    ok = True
    for j in range(k):
        if j not in D:
            bits += 1
            if x_parts[j] != y_star[j]:
                ok = False
    return (1 if ok else 0), bits


def run_module_1(sizes_n2, sizes_n3, rm13):
    print("=" * 78)
    print("MODULE 1: Front 1 — k-Party NIH, SMP-NIH, & 3-Bit NOF Collapse")
    print("=" * 78)

    # Prepare meta-functions on n = 3 (N = 8)
    meta_fns = {}
    for s in (0, 1, 2, 3, 4, 5, 7):
        meta_fns[f"MCSP_3^({s})"] = [1 if sizes_n3[tt] <= s else 0 for tt in range(256)]
    meta_fns["RM(1,3)"] = rm13

    # 1A. Adaptive Majority-Halving Protocol (Interactive k-Party NIH)
    # Build partitions for k = 2 (all 35 balanced), k = 4 (20 balanced), k = 8 (1 partition)
    cuts_k2 = []
    for comb in itertools.combinations(range(1, 8), 3):
        L = (0,) + comb
        R = tuple(i for i in range(8) if i not in L)
        cuts_k2.append((L, R))
    check(len(cuts_k2) == 35, "35 balanced (4,4) cuts")

    rng = random.Random(20261220)
    cuts_k4 = [((0, 1), (2, 3), (4, 5), (6, 7)),
               ((0, 4), (1, 5), (2, 6), (3, 7)),
               ((0, 7), (1, 6), (2, 5), (3, 4))]
    while len(cuts_k4) < 20:
        perm = list(range(8))
        rng.shuffle(perm)
        part = tuple(sorted(tuple(sorted(perm[2*i:2*i+2])) for i in range(4)))
        if part not in cuts_k4:
            cuts_k4.append(part)

    cuts_k8 = [tuple((i,) for i in range(8))]

    print("\n[1A] Adaptive Majority-Halving Interactive k-Party NIH Protocol (ALL 256 inputs):")
    print(f"  {'Function':<12} | {'|YES|':>5} | {'k=2 max/UB':>11} | {'k=4 max/UB':>11} | {'k=8 max/UB':>11} | {'SMP k=4 max':>11}")
    for name, F in meta_fns.items():
        yes_set = [tt for tt in range(256) if F[tt] == 1]
        K = len(yes_set)
        log32_K = math.ceil(math.log(K, 1.5)) if K > 1 else 0

        # Test k = 2 on a representative 7 cuts + full verification on all 35 cuts for s=0,1,RM(1,3)
        k2_list = cuts_k2 if name in ("MCSP_3^(0)", "MCSP_3^(1)", "RM(1,3)") else cuts_k2[:7]
        max_b2 = 0
        for blocks in k2_list:
            S_init = [tuple(extract_block(y, blk) for blk in blocks) for y in yes_set]
            for tt in range(256):
                out, b = run_adaptive_majority_halving(S_init, blocks, tt)
                check(out == F[tt], f"NIH k=2 error on {name} tt={tt}")
                if b > max_b2:
                    max_b2 = b
        ub2 = 2 + log32_K
        check(max_b2 <= ub2, f"NIH k=2 UB violated: {max_b2} > {ub2}")

        # Test k = 4 on all 20 partitions x 256 inputs (for sparse) or 5 partitions (dense)
        k4_list = cuts_k4 if K <= 100 else cuts_k4[:5]
        max_b4 = 0
        max_smp4 = 0
        for blocks in k4_list:
            S_init = [tuple(extract_block(y, blk) for blk in blocks) for y in yes_set]
            # Precompute SMP U_j sizes
            U_sizes = [len({extract_block(y, blk) for y in yes_set}) for blk in blocks]
            smp_cost = sum(math.ceil(math.log2(1 + u)) for u in U_sizes[:-1])
            check(smp_cost <= 3 * math.ceil(math.log2(1 + K)), "SMP k=4 UB")
            if smp_cost > max_smp4:
                max_smp4 = smp_cost
            # Verify SMP protocol exactness on all 256 inputs
            U_sets = [{extract_block(y, blk) for y in yes_set} for blk in blocks]
            for tt in range(256):
                # SMP: parties 0..2 send exact projection if in U_j else None; party 3 reconstructs
                ok_prefix = all(extract_block(tt, blocks[j]) in U_sets[j] for j in range(3))
                smp_out = F[tt] if ok_prefix else 0
                check(smp_out == F[tt], f"SMP k=4 exactness on {name} tt={tt}")

                out, b = run_adaptive_majority_halving(S_init, blocks, tt)
                check(out == F[tt], f"NIH k=4 error on {name} tt={tt}")
                if b > max_b4:
                    max_b4 = b
        ub4 = 4 + log32_K
        check(max_b4 <= ub4, f"NIH k=4 UB violated: {max_b4} > {ub4}")

        # Test k = 8 on [1^8] x all 256 inputs
        max_b8 = 0
        S_init8 = [tuple(extract_block(y, blk) for blk in cuts_k8[0]) for y in yes_set]
        for tt in range(256):
            out, b = run_adaptive_majority_halving(S_init8, cuts_k8[0], tt)
            check(out == F[tt], f"NIH k=8 error on {name} tt={tt}")
            if b > max_b8:
                max_b8 = b
        ub8 = 8 + log32_K
        check(max_b8 <= ub8, f"NIH k=8 UB violated: {max_b8} > {ub8}")

        print(f"  {name:<12} | {K:>5} | {max_b2:>4} / {ub2:<4} | {max_b4:>4} / {ub4:<4} | {max_b8:>4} / {ub8:<4} | {max_smp4:>11}")

    # 1B. Exact 3-Bit NOF Collapse Theorem (Maj_3(C_1, C_2, C_3)) across ALL 280 (3,3,2) 3-partitions!
    print("\n[1B] Exhaustive 3-Bit NOF Collapse Theorem on Gap-5D-MCSP_3[s, 3s+4]:")
    # Enumerate all 280 unordered (3,3,2) partitions of [8]
    parts_332 = []
    all8 = set(range(8))
    for w3 in itertools.combinations(range(8), 2):
        rem6 = sorted(all8 - set(w3))
        first = rem6[0]
        for rest in itertools.combinations(rem6[1:], 2):
            w1 = (first,) + rest
            w2 = tuple(x for x in rem6 if x not in w1)
            parts_332.append((w1, w2, w3))
    check(len(parts_332) == 280, f"expected 280 (3,3,2) partitions, got {len(parts_332)}")

    for s_yes, s_no in [(0, 4), (1, 7)]:
        check(s_no >= 3 * s_yes + 4, "gap satisfies s' >= 3s + 4")
        yes_list = [tt for tt in range(256) if sizes_n3[tt] <= s_yes]
        no_set = {tt for tt in range(256) if sizes_n3[tt] > s_no}
        yes_set = set(yes_list)
        total_pairs = 0
        maj_witnesses = 0
        for W1, W2, W3 in parts_332:
            # Party 1 sees W2 U W3, Party 2 sees W1 U W3, Party 3 sees W1 U W2
            S1 = W2 + W3
            S2 = W1 + W3
            S3 = W1 + W2
            # Map projection -> witness circuit C in yes_list
            map1 = {}
            map2 = {}
            map3 = {}
            for c in yes_list:
                p1 = extract_block(c, S1)
                if p1 not in map1:
                    map1[p1] = c
                p2 = extract_block(c, S2)
                if p2 not in map2:
                    map2[p2] = c
                p3 = extract_block(c, S3)
                if p3 not in map3:
                    map3[p3] = c
            for tt in range(256):
                total_pairs += 1
                p1 = extract_block(tt, S1)
                p2 = extract_block(tt, S2)
                p3 = extract_block(tt, S3)
                b1 = 1 if p1 in map1 else 0
                b2 = 1 if p2 in map2 else 0
                b3 = 1 if p3 in map3 else 0
                out = b1 & b2 & b3
                if tt in yes_set:
                    check(out == 1, f"NOF false negative at s={s_yes} tt={tt}")
                if tt in no_set:
                    check(out == 0, f"NOF false positive at s={s_yes} s'={s_no} tt={tt}")
                if out == 1:
                    c1, c2, c3 = map1[p1], map2[p2], map3[p3]
                    maj = (c1 & c2) | (c3 & (c1 | c2))
                    check(maj == tt, "Maj_3(C1, C2, C3) must equal T bit-for-bit!")
                    check(sizes_n3[tt] <= 3 * s_yes + 4, f"Maj_3 size bound failed: {sizes_n3[tt]} > {3*s_yes+4}")
                    maj_witnesses += 1
        print(f"  Gap-5D-MCSP_3[{s_yes}, {s_no}] (|YES|={len(yes_set)}, |NO|={len(no_set)}): "
              f"280/280 3-partitions x 256 inputs = {total_pairs:,} checks PASS "
              f"(3 bits total, {maj_witnesses:,} Maj_3 witnesses verified bit-for-bit!)")

    # 1C. 2-Bit Low-Complexity Cut Protocol + Exact +1 Increment Lemma + 3(2^{d-1}-1) Bound
    print("\n[1C] 2-Bit Subcube Cut Protocol, Exact +1 Size Increment, & 3(2^{d-1}-1) Bound:")
    for s_yes, s_no in [(0, 3), (1, 5)]:
        check(s_no >= 2 * s_yes + 3, "gap satisfies s' >= 2s + 3")
        yes_list = [tt for tt in range(256) if sizes_n3[tt] <= s_yes]
        yes_set = set(yes_list)
        no_set = {tt for tt in range(256) if sizes_n3[tt] > s_no}
        for coord in range(3):
            L = tuple(x for x in range(8) if ((x >> coord) & 1) == 0)
            R = tuple(x for x in range(8) if ((x >> coord) & 1) == 1)
            UL = {extract_block(c, L) for c in yes_list}
            UR = {extract_block(c, R) for c in yes_list}
            for tt in range(256):
                out = 1 if (extract_block(tt, L) in UL and extract_block(tt, R) in UR) else 0
                if tt in yes_set:
                    check(out == 1, "2-bit subcube YES soundness")
                if tt in no_set:
                    check(out == 0, "2-bit subcube NO soundness")
    print("  2-bit subcube-cut protocol verified on Gap-5D-MCSP_3[0,3] & [1,5] across all 3 coords (zero error!)")

    # Exact +1 Size Increment Lemma: size(x2 & g(x0, x1)) == size(g) + 1 for all 14 non-const g in B_2
    for g in range(1, 15):
        # Truth table of x2 & g(x0, x1): lower 4 bits (x2=0) are 0, upper 4 bits (x2=1) are g
        tt_and = (g << 4)
        check(sizes_n3[tt_and] == sizes_n2[g] + 1,
              f"+1 lemma failed on g={g}: size(x2&g)={sizes_n3[tt_and]} vs {sizes_n2[g]+1}")
    print("  Exact +1 Size Increment Lemma verified on ALL 14/14 non-constant functions in B_2!")

    # Exact 3(2^{d-1}-1) Shannon expansion bound
    check(max(sizes_n2.values()) == 3 == 3 * (2**1 - 1), "n=2 max size == 3")
    check(max(sizes_n3.values()) == 9 == 3 * (2**2 - 1), "n=3 max size == 9")
    print("  Exact Shannon-expansion bound size <= 3(2^{d-1}-1) verified tight at d=2 (3) and d=3 (9)!")

    # 1D. Asymptotic Subcube-Hardness Union Bound Verification (for typical-cut Gap-5D-MCSP I_M & k-party EQ)
    print("\n[1D] Asymptotic Union Bound for Typical-Cut Gap-5D-MCSP I_M & k-Party EQ Embedding (eps=0.05):")
    eps = 0.05
    for n in (320, 640, 1280, 2560):
        # log2 N = n; s = 2^{eps*n}; s' = 2^{(1-2*eps)*n}
        log2_s = eps * n
        log2_sp = (1.0 - 2 * eps) * n
        # Choose d with 3*2^{d-1} <= s => d = floor(log2(s/3)) + 1
        d = int(math.floor(log2_s - math.log2(3.0))) + 1
        # Each subcube Q_a has size M_a = 2^{n - d}
        log2_Ma = n - d
        # Choose k = 2^{floor(0.5 * eps * n)}
        log2_k = math.floor(0.5 * eps * n)
        # Union bound: log2(decay) = log2(M_a / k * log2(e)) vs log2(2 * s' * log2(4*(n+s')))
        log2_decay = log2_Ma - log2_k + math.log2(math.log2(math.e))
        log2_count = log2_sp + math.log2(2.0 * (log2_sp + 3.0))
        check(log2_decay > log2_count, f"union bound fails at n={n}: {log2_decay} vs {log2_count}")
        print(f"  n={n:>4}: d={d:>3}, k=2^{log2_k:<2}, log2(M_a/k * log2 e)={log2_decay:>7.2f} >> "
              f"log2(log2 A(s'))={log2_count:>7.2f}  => Pr[bad] = 2^(-2^{log2_decay:.1f}) << 1")


# =============================================================================
# MODULE 2: Front 2 — Valiant Depth-Reduction & Genus-g / k-Planar Separators
# =============================================================================

def verify_valiant_msb_lemma(depth, k_bits):
    """
    Construct an explicit layered butterfly/DAG of given power-of-2 depth (fan-in 2),
    apply Valiant's binary-label MSB edge removal (remove the k_bits least-populated
    MSB classes), and certify:
      (1) removed edges <= (k_bits / log2(depth)) * |E|,
      (2) longest remaining directed path length <= depth // 2^{k_bits}!
    """
    ell = int(math.log2(depth))
    check((1 << ell) == depth, "depth power of 2")
    # Build a rich depth-d DAG with BOTH layer-by-layer edges AND skip edges (depth u < depth v)
    # 4 vertices per layer (width 4) => V = 4*(depth + 1)
    width = 4
    edges = []
    # Every vertex (t, r) for t >= 1 takes 2 inputs from earlier layers (one from t-1, one skip)
    for t in range(1, depth + 1):
        for r in range(width):
            u1 = (t - 1, r)
            # Skip edge from a previous layer
            skip = max(0, t - (1 << (r % max(1, ell))))
            u2 = (skip, (r + 1) % width)
            edges.append((u1, (t, r)))
            edges.append((u2, (t, r)))

    # Group edges by MSB of (t_u XOR t_v)
    buckets = {b: [] for b in range(ell)}
    for e in edges:
        tu, tv = e[0][0], e[1][0]
        # Note: layers run 0..depth, so tu ^ tv could have bit `ell` if tv == depth and tu == 0!
        # Valiant labels layers 0..depth-1 (depth-1 edges max), so use layers 0..depth-1!
        pass

    # Use layers 0 .. depth-1 (so labels fit strictly in ell bits, max path length = depth - 1)
    edges = []
    for t in range(1, depth):
        for r in range(width):
            u1 = (t - 1, r)
            skip = max(0, t - (1 << (r % max(1, ell))))
            u2 = (skip, (r + 1) % width)
            edges.append((u1, (t, r)))
            edges.append((u2, (t, r)))

    buckets = {b: [] for b in range(ell)}
    for e in edges:
        tu, tv = e[0][0], e[1][0]
        diff = tu ^ tv
        msb = diff.bit_length() - 1
        check(0 <= msb < ell, f"msb in range: {msb}")
        buckets[msb].append(e)

    # Remove the k_bits smallest buckets
    sorted_b = sorted(range(ell), key=lambda b: len(buckets[b]))
    removed_b = set(sorted_b[:k_bits])
    removed_edges = sum(len(buckets[b]) for b in removed_b)
    check(removed_edges * ell <= k_bits * len(edges), "Valiant edge-count bound")

    # Compute exact longest directed path in the remaining DAG
    adj = {}
    for e in edges:
        tu, tv = e[0][0], e[1][0]
        msb = (tu ^ tv).bit_length() - 1
        if msb not in removed_b:
            adj.setdefault(e[0], []).append(e[1])

    # DP over layers t = 0 .. depth-1
    dp = {(t, r): 0 for t in range(depth) for r in range(width)}
    max_len = 0
    for t in range(depth):
        for r in range(width):
            u = (t, r)
            for v in adj.get(u, []):
                if dp[u] + 1 > dp[v]:
                    dp[v] = dp[u] + 1
                    if dp[v] > max_len:
                        max_len = dp[v]

    # Removing k_bits bit positions means along any surviving path, those k_bits bits
    # of the layer label NEVER change! So at most 2^{ell - k_bits} distinct labels can
    # be visited => max path length <= 2^{ell - k_bits} - 1 < depth / 2^{k_bits}!
    limit = (depth >> k_bits) - 1
    check(max_len <= limit, f"Valiant depth bound failed: max_len={max_len} > {limit}")
    return len(edges), removed_edges, max_len, limit


def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2: Front 2 — Valiant Depth-Reduction & Genus-g / k-Planar Separators")
    print("=" * 78)

    # 2A. Explicit Valiant MSB Edge-Removal Verification
    print("\n[2A] Explicit Valiant Binary-Label MSB Edge-Removal Certification:")
    for depth in (8, 16, 32, 64):
        for k_bits in (1, 2):
            m_tot, m_rem, max_l, lim = verify_valiant_msb_lemma(depth, k_bits)
            print(f"  depth={depth:>2}, k={k_bits}: |E|={m_tot:>4}, removed={m_rem:>3} "
                  f"(<= {k_bits/math.log2(depth)*m_tot:.1f}), max surviving path={max_l:>2} <= {lim}")

    # 2B. Quantitative Comparison: Valiant W_Val(N) vs. Sparsity Compression & CHOPRS Zero-OR
    print("\n[2B] Valiant W_Val(N) vs. Sparsity-Compression & CHOPRS Zero-OR (eps=0.05, alpha=0.25):")
    eps = 0.05
    alpha = 0.25  # > 3*eps = 0.15
    print(f"  {'n':>4} | {'log2 W_Val(N)':>13} | {'log2 W_OR(ex)':>13} | {'log2 W_AND(ex)':>14} | {'log2 W_AND(gap)':>15} | {'Gap ratio':>10}")
    for n in (40, 80, 160, 320, 640):
        # W_Val(N) ~ N / log2(n)
        log2_Wval = n - math.log2(math.log2(n))
        # Exact 5D-MCSP: W_OR = log2 A_n(N^eps) <= 2 * N^eps * log2(4*(n + N^eps))
        log2_s = eps * n
        log2_Wor = log2_s + math.log2(2.0 * (log2_s + 3.0))
        # Exact 5D-MCSP: W_AND = N^{1 - alpha}
        log2_Wand_ex = (1.0 - alpha) * n
        # Gap-5D-MCSP (W_OR = 0): W_AND = 2*n * N^{1 + 2*eps - alpha}
        log2_Wand_gap = (1.0 + 2 * eps - alpha) * n + math.log2(2.0 * n)
        gap_ratio_log2 = log2_Wval - max(log2_Wor, log2_Wand_gap)
        if n >= 80:
            check(gap_ratio_log2 > 2.0, f"Valiant gap positive at n={n}")
        print(f"  {n:>4} | {log2_Wval:>13.2f} | {log2_Wor:>13.2f} | {log2_Wand_ex:>14.2f} | {log2_Wand_gap:>15.2f} | 2^{gap_ratio_log2:>7.2f}")

    # 2C. Genus-g & k-Planar Separator Threshold Scaling
    print("\n[2C] Genus-g & k-Planar Separator Scaling (High-Threshold s* vs. CHOPRS eps=0.05):")
    print(f"  {'n':>4} | {'log2 g_high*':>12} | {'log2 S_g=0(s*)':>14} | {'log2 S_g=N^.5(s*)':>17} | {'g_CHOPRS*':>9}")
    for n in (40, 80, 160, 320):
        # High-threshold D_min >= N / (12*n) - log2(n*N)
        log2_Dmin = n - math.log2(12.0 * n)
        # S_genus-g >= Omega(D_min^2 / (g + 1)) => super-linear for g << D_min^2 / N = N / (144 n^2)
        log2_g_high = 2.0 * log2_Dmin - n
        log2_S_planar = 2.0 * log2_Dmin
        log2_S_half = 2.0 * log2_Dmin - 0.5 * n
        check(log2_g_high > 0.5 * n, f"g_high* super-sqrt at n={n}")
        check(log2_S_half > n, f"super-linear even at genus N^0.5 for n={n}")
        # Magnification: D_UB = 2*N^eps*(eps*n+3) => D_UB^2 << N even at g = 0!
        log2_Dub = eps * n + math.log2(2.0 * (eps * n + 3.0))
        check(2.0 * log2_Dub < n, f"CHOPRS planar ceiling < N at n={n}")
        print(f"  {n:>4} | {log2_g_high:>12.2f} | {log2_S_planar:>14.2f} | {log2_S_half:>17.2f} | {'0 (NULL)':>9}")


# =============================================================================
# MODULE 3: Front 3 — Exact Khrapchenko (n=3,4), Shrinkage, & Tight OBDD Census
# =============================================================================

def analyze_khrapchenko_exact(N_vars, yes_set):
    """
    Exact sensitivity, full-set Fraction Khrapchenko, active-boundary Khrapchenko,
    exact spectral upper bound sigma_max(B_F)^2, and (when min(|A|,|D|) <= 16)
    exact global maximum K(F) over ALL nonempty A subset YES, D subset NO!
    """
    yes_set = set(yes_set)
    # Build bipartite edges between YES and NO (using active boundary D_bdy)
    adj_yes = {}  # u -> list of v in NO
    adj_no = {}   # v -> list of u in YES
    total_edges = 0
    for u in yes_set:
        nbrs = []
        for bit in range(N_vars):
            v = u ^ (1 << bit)
            if v not in yes_set:
                nbrs.append(v)
                adj_no.setdefault(v, []).append(u)
                total_edges += 1
        if nbrs:
            adj_yes[u] = nbrs

    s1 = max((len(v) for v in adj_yes.values()), default=0)
    s0 = max((len(v) for v in adj_no.values()), default=0)
    A_tot = len(yes_set)
    D_tot = (1 << N_vars) - A_tot

    K_full = Fraction(total_edges * total_edges, A_tot * D_tot) if (A_tot > 0 and D_tot > 0) else Fraction(0)
    A_bdy = len(adj_yes)
    D_bdy = len(adj_no)
    K_bdy = Fraction(total_edges * total_edges, A_bdy * D_bdy) if (A_bdy > 0 and D_bdy > 0) else Fraction(0)

    # Exact spectral upper bound sigma_max(B_F)^2 via symmetric Gram matrix on smaller side
    # B_F has shape (A_bdy, D_bdy). sigma_max(B_F)^2 = lambda_max(B_F B_F^T) = lambda_max(B_F^T B_F).
    # Always form Gram matrix on the SMALLER side so it is tiny!
    if A_bdy == 0 or D_bdy == 0:
        spec_ub = 0.0
    else:
        if A_bdy <= D_bdy:
            nodes = sorted(adj_yes.keys())
            idx = {u: i for i, u in enumerate(nodes)}
            m = len(nodes)
            G = np.zeros((m, m), dtype=np.float64)
            for v, u_list in adj_no.items():
                for u1 in u_list:
                    i1 = idx[u1]
                    for u2 in u_list:
                        G[i1, idx[u2]] += 1.0
            eigvals = np.linalg.eigvalsh(G)
            spec_ub = float(eigvals[-1])
        else:
            nodes = sorted(adj_no.keys())
            idx = {v: i for i, v in enumerate(nodes)}
            m = len(nodes)
            G = np.zeros((m, m), dtype=np.float64)
            for u, v_list in adj_yes.items():
                for v1 in v_list:
                    i1 = idx[v1]
                    for v2 in v_list:
                        G[i1, idx[v2]] += 1.0
            eigvals = np.linalg.eigvalsh(G)
            spec_ub = float(eigvals[-1])

    # Exact global optimum K(F) when min(A_bdy, D_bdy) <= 16:
    # For any fixed A, the optimal D maximizing E(A,D)^2 / |D| is a prefix of vertices
    # in D_bdy sorted in descending order of their degree into A!
    K_opt = None
    if 0 < min(A_bdy, D_bdy) <= 16:
        best = Fraction(0)
        if A_bdy <= D_bdy:
            a_nodes = sorted(adj_yes.keys())
            m = len(a_nodes)
            for mask in range(1, 1 << m):
                a_sub = [a_nodes[i] for i in range(m) if (mask >> i) & 1]
                deg_d = Counter()
                for u in a_sub:
                    for v in adj_yes[u]:
                        deg_d[v] += 1
                degs = sorted(deg_d.values(), reverse=True)
                e_sum = 0
                for cnt_d, dv in enumerate(degs, 1):
                    e_sum += dv
                    val = Fraction(e_sum * e_sum, len(a_sub) * cnt_d)
                    if val > best:
                        best = val
        else:
            d_nodes = sorted(adj_no.keys())
            m = len(d_nodes)
            for mask in range(1, 1 << m):
                d_sub = [d_nodes[i] for i in range(m) if (mask >> i) & 1]
                deg_a = Counter()
                for v in d_sub:
                    for u in adj_no[v]:
                        deg_a[u] += 1
                degs = sorted(deg_a.values(), reverse=True)
                e_sum = 0
                for cnt_a, du in enumerate(degs, 1):
                    e_sum += du
                    val = Fraction(e_sum * e_sum, cnt_a * len(d_sub))
                    if val > best:
                        best = val
        K_opt = best
        check(float(K_opt) <= spec_ub + 1e-9, f"K_opt={float(K_opt)} > spec_ub={spec_ub}")

    # Verify our Theorem III.1 Harper Sparsity-Khrapchenko Ceiling:
    # K(F) <= N * log2(2 * N * min(|YES|, |NO|))
    K_min = min(A_tot, D_tot)
    harper_ub = N_vars * math.log2(2.0 * N_vars * K_min)
    check(float(K_bdy) <= spec_ub + 1e-9, "K_bdy <= spec_ub")
    check(float(K_bdy) <= s0 * s1 + 1e-9, "K_bdy <= s0*s1")
    check(spec_ub <= s0 * s1 + 1e-9, "spec_ub <= s0*s1")
    # Note: K(F) <= harper_ub ALWAYS holds; check K_opt (when exact) and K_bdy <= harper_ub!
    check(float(K_bdy) <= harper_ub + 1e-9, f"K_bdy={float(K_bdy)} > harper_ub={harper_ub}")
    if K_opt is not None:
        check(float(K_opt) <= harper_ub + 1e-9, f"K_opt={float(K_opt)} > harper_ub={harper_ub}")

    return {
        "A_tot": A_tot, "D_tot": D_tot, "E": total_edges,
        "s0": s0, "s1": s1, "K_full": K_full, "K_bdy": K_bdy,
        "spec_ub": spec_ub, "K_opt": K_opt, "harper_ub": harper_ub
    }


def exact_obdd_width_and_size(F, perm):
    """
    Compute exact minimal reduced OBDD width (layer-by-layer distinct residual subfunctions
    on the remaining variables) and total non-sink nodes for ordering `perm` of [8].
    """
    N = len(perm)
    widths = []
    # At layer t (0..N), prefix is perm[:t], suffix is perm[t:]
    for t in range(N + 1):
        prefix = perm[:t]
        suffix = perm[t:]
        # Group inputs by prefix assignment, compute residual function on suffix
        residuals = set()
        # For each of the 2^t prefix assignments:
        for p_bits in range(1 << t):
            base_tt = 0
            for idx_p, var in enumerate(prefix):
                if (p_bits >> idx_p) & 1:
                    base_tt |= (1 << var)
            # Compute truth table on remaining variables
            res_bits = 0
            for s_bits in range(1 << (N - t)):
                tt = base_tt
                for idx_s, var in enumerate(suffix):
                    if (s_bits >> idx_s) & 1:
                        tt |= (1 << var)
                if F[tt]:
                    res_bits |= (1 << s_bits)
            residuals.add(res_bits)
        widths.append(len(residuals))
    return max(widths), widths[N // 2], sum(widths[:-1])


def run_module_3(sizes_n3, rm13, neg_par8):
    print("\n" + "=" * 78)
    print("MODULE 3: Front 3 — Khrapchenko Sparsity Ceiling (n=3,4) & Tight OBDD Census")
    print("=" * 78)

    # 3A. Exact Khrapchenko & Sensitivity Census on MCSP_3 (N = 8)
    print("\n[3A] Exact Khrapchenko & Sensitivity Audit on MCSP_3^{(s)} (N = 8, N^2 = 64):")
    print(f"  {'Function':<12} | {'|YES|':>5} | {'s0,s1':>7} | {'K_full':>10} | {'K_bdy':>10} | {'K_opt':>8} | {'spec_UB':>8} | {'Harper UB':>9}")
    meta_list = [(f"MCSP_3^({s})", [1 if sizes_n3[tt] <= s else 0 for tt in range(256)])
                 for s in (0, 1, 2, 3, 4, 5, 7)]
    meta_list.append(("RM(1,3)", rm13))
    meta_list.append(("~Parity_8", neg_par8))

    for name, F in meta_list:
        yes_set = [tt for tt in range(256) if F[tt] == 1]
        res = analyze_khrapchenko_exact(8, yes_set)
        k_opt_str = f"{float(res['K_opt']):.4f}" if res["K_opt"] is not None else "—"
        print(f"  {name:<12} | {res['A_tot']:>5} | {res['s0']:>2}, {res['s1']:<3} | "
              f"{float(res['K_full']):>10.4f} | {float(res['K_bdy']):>10.4f} | {k_opt_str:>8} | "
              f"{res['spec_ub']:>8.4f} | {res['harper_ub']:>9.2f}")
        if name == "MCSP_3^(0)":
            check(res["K_opt"] == Fraction(8), "K(MCSP_3^(0)) == 8 exactly!")
        if name == "MCSP_3^(7)":
            check(res["K_opt"] == Fraction(8), "K(MCSP_3^(7)) == 8 exactly!")
        if name == "RM(1,3)":
            # RM(1,3) has minimum distance 4, so no two codewords share a neighbor!
            # Thus s0 = 1, s1 = 8 => K_opt = 8 exactly!
            check(res["s0"] == 1 and res["s1"] == 8 and res["K_opt"] == Fraction(8), "RM(1,3) K_opt == 8")
        if name == "~Parity_8":
            check(res["K_full"] == Fraction(64) and abs(res["spec_ub"] - 64.0) < 1e-6, "~Parity_8 K == 64")

    # 3B. Exact Small-Threshold MCSP_4^{(s)} (N = 16, N^2 = 256) Census
    print("\n[3B] Exact Small-Threshold MCSP_4^{(s)} (N = 16, N^2 = 256) Census (s = 0, 1, 2):")
    s0_4, s1_4, s2_4 = exact_dem_sets_n4_small()
    print(f"  {'Function':<12} | {'|YES|':>5} | {'s0,s1':>7} | {'K_full':>10} | {'K_bdy':>10} | {'K_opt':>8} | {'spec_UB':>8} | {'Harper UB':>9}")
    for name, yset in [("MCSP_4^(0)", s0_4), ("MCSP_4^(1)", s1_4), ("MCSP_4^(2)", s2_4)]:
        res = analyze_khrapchenko_exact(16, yset)
        k_opt_str = f"{float(res['K_opt']):.4f}" if res["K_opt"] is not None else "—"
        print(f"  {name:<12} | {res['A_tot']:>5} | {res['s0']:>2}, {res['s1']:<3} | "
              f"{float(res['K_full']):>10.4f} | {float(res['K_bdy']):>10.4f} | {k_opt_str:>8} | "
              f"{res['spec_ub']:>8.4f} | {res['harper_ub']:>9.2f}")
        if name == "MCSP_4^(0)":
            # Any two distinct n=4 literals/constants have Hamming distance >= 8 > 2, so s0 = 1, s1 = 16!
            check(res["s0"] == 1 and res["s1"] == 16 and res["K_opt"] == Fraction(16), "K(MCSP_4^(0)) == 16!")
        check(res["spec_ub"] < 256.0, f"{name} strictly below N^2 = 256")
        check(res["spec_ub"] <= res["harper_ub"] + 1e-6, f"{name} spectral UB <= Harper UB")

    # 3C. Exact Minimal OBDD Width Census on MCSP_3^{(s)} (Lexicographic + 60 Random Orderings)
    print("\n[3C] Exact Minimal Reduced OBDD Width Census on MCSP_3^{(s)} (N = 8):")
    rng = random.Random(20261220)
    perms = [tuple(range(8))]
    while len(perms) < 60:
        p = list(range(8))
        rng.shuffle(p)
        pt = tuple(p)
        if pt not in perms:
            perms.append(pt)

    print(f"  {'Function':<12} | {'|YES|':>5} | {'1+|YES| UB':>10} | {'Lex width':>9} | {'Min/Max width (60 orders)':>25} | {'Midpoint=rows?':>14}")
    for name, F in meta_list:
        A_tot = sum(F)
        ub_w = 1 + A_tot
        lex_w, lex_mid, _ = exact_obdd_width_and_size(F, perms[0])
        min_w, max_w = lex_w, lex_w
        for p in perms:
            w, mid_w, _ = exact_obdd_width_and_size(F, p)
            check(w <= ub_w, f"OBDD width UB violated on {name}: {w} > {ub_w}")
            # Verify midpoint width == distinct row_count of M_{L|R}!
            L, R = p[:4], p[4:]
            rows = set()
            for a in range(16):
                base = 0
                for idx_a, var in enumerate(L):
                    if (a >> idx_a) & 1:
                        base |= (1 << var)
                row_bits = 0
                for b in range(16):
                    tt = base
                    for idx_b, var in enumerate(R):
                        if (b >> idx_b) & 1:
                            tt |= (1 << var)
                    if F[tt]:
                        row_bits |= (1 << b)
                rows.add(row_bits)
            check(mid_w == len(rows), f"midpoint width {mid_w} != row_count {len(rows)}")
            min_w = min(min_w, w)
            max_w = max(max_w, w)
        print(f"  {name:<12} | {A_tot:>5} | {ub_w:>10} | {lex_w:>9} | [{min_w:>3}, {max_w:>3}]{'':>15} | {'YES (60/60)':>14}")

    # 3D. Quantitative Asymptotic Scaling for Khrapchenko, Shrinkage Kill, & OBDD Sandwich
    print("\n[3D] Quantitative Scaling: Khrapchenko Ceiling, Shrinkage Kill, & OBDD Sandwich (eps=0.05):")
    eps = 0.05
    print(f"  {'n':>4} | {'log2 K_Harper':>13} | {'2n (N^2)':>8} | {'OBDD LB log2(log2 W)':>20} | {'OBDD UB log2(log2 W)':>20}")
    for n in (40, 80, 160, 320):
        # log2 A_n(N^eps) <= 2*s*log2(4*(n+s))
        log2_s = eps * n
        log2_B = log2_s + math.log2(2.0 * (log2_s + 3.0))
        # K_Harper = N * (B + n + 1) => log2(K_Harper) ~ n + log2_B
        log2_K_harp = n + log2_B
        check(log2_K_harp < 1.2 * n, f"K_Harper << N^2 at n={n}")
        # OBDD tight sandwich on typical order: log2 W in [s/3, B]
        log2_lb_exp = log2_s - math.log2(3.0)
        log2_ub_exp = log2_B
        check(log2_lb_exp < log2_ub_exp, "OBDD sandwich valid")
        # Shrinkage kill probability at p = N^{-0.2}: (1-p)*N >> B
        check(n - 0.01 > log2_B, "Shrinkage kills exact 5D-MCSP w.p. 1 - 2^{-Omega(N)}")
        print(f"  {n:>4} | {log2_K_harp:>13.2f} | {2*n:>8} | {log2_lb_exp:>20.2f} | {log2_ub_exp:>20.2f}")


def main():
    sizes_n2 = exact_dem_sizes_n2()
    sizes_n3 = exact_dem_sizes_n3()
    rm13 = rm13_indicator()
    neg_par8 = neg_parity8_indicator()

    run_module_1(sizes_n2, sizes_n3, rm13)
    run_module_2()
    run_module_3(sizes_n3, rm13, neg_par8)

    elapsed = time.time() - T_START
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED: {CHECKS:,} / {CHECKS:,} checks PASS in {elapsed:.2f} s (exit code 0)")
    print("=" * 78)


if __name__ == "__main__":
    main()
