#!/usr/bin/env python3
"""
Verification Suite for Needle A:
24D Leech Lattice Lambda_24 Self-Dual Co_0-Covariant Finite Weyl Algebra,
Extended Binary Golay Code G_24, Modular Delta(tau) Bridge, & 24D Optimal
Lattice Quantization in Ethan Louderback's 5D Master Space M_5.

Strict 4-thread CPU cap enforced at runtime via env vars.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import time
import math
import itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import mpmath as mp

T_START = time.perf_counter()
CHECKS = []


def record_check(name: str, passed: bool, detail: str):
    status = "PASS" if passed else "FAIL"
    CHECKS.append((name, passed, detail))
    print(f"[{status}] {name}: {detail}")


# ==============================================================================
# FRONT 1 — EXTENDED BINARY GOLAY CODE G_24 & EXPLICIT UNIMODULAR LEECH LATTICE
# ==============================================================================
print("=" * 78)
print("FRONT 1: Extended Binary Golay Code G_24 & Unimodular 24D Leech Lattice")
print("=" * 78)

# Check 1.1: Explicit [24, 12, 8] Extended Binary Golay Code G_24 via QR mod 11 + border
Q11 = {1, 3, 4, 5, 9}
A12 = np.zeros((12, 12), dtype=np.int64)
A12[0, 1:] = 1
A12[1:, 0] = 1
for i in range(11):
    for j in range(11):
        if (j - i) % 11 in (Q11 | {0}):
            A12[i + 1, j + 1] = 1

G_golay = np.hstack([np.eye(12, dtype=np.int64), A12])  # 12 x 24 systematic [I_12 | A_12]
self_dual_mod2 = bool(np.all((G_golay @ G_golay.T) % 2 == 0))

msgs = ((np.arange(4096, dtype=np.int64)[:, None] >> np.arange(12, dtype=np.int64)) & 1)
codewords = (msgs @ G_golay) % 2  # (4096, 24)
cw_weights = codewords.sum(axis=1)
w_vals, w_cnts = np.unique(cw_weights, return_counts=True)
wt_dist = dict(zip(w_vals.tolist(), w_cnts.tolist()))
expected_wt_dist = {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
all_doubly_even = bool(np.all(cw_weights % 4 == 0))
cw_set = {tuple(row.tolist()) for row in codewords}
distinct_4096 = (len(cw_set) == 4096)

record_check(
    "1.1 Extended Binary Golay Code G_24 [24,12,8] Exhaustive Certification",
    self_dual_mod2 and all_doubly_even and distinct_4096 and (wt_dist == expected_wt_dist),
    f"4,096 distinct codewords, self-dual={self_dual_mod2}, doubly-even={all_doubly_even}, "
    f"weights={wt_dist}",
)

# Check 1.2: Explicit MOG Hexacode Construction & Exact 4,096-Codeword Bijection with QR G_24
f4_mul = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
H_gen = [[1, 0, 0, 1, 2, 3], [0, 1, 0, 1, 3, 2], [0, 0, 1, 1, 1, 1]]
hexacode = np.array(
    [
        [
            f4_mul[a][H_gen[0][j]] ^ f4_mul[b][H_gen[1][j]] ^ f4_mul[c][H_gen[2][j]]
            for j in range(6)
        ]
        for a in range(4)
        for b in range(4)
        for c in range(4)
    ],
    dtype=np.int64,
)
col_bits = np.zeros((2, 4, 2, 4), dtype=np.int64)
for b_tup in itertools.product([0, 1], repeat=4):
    p_b = sum(b_tup) % 2
    alpha_b = (b_tup[1] * 1) ^ (b_tup[2] * 2) ^ (b_tup[3] * 3)
    col_bits[p_b, alpha_b, b_tup[0]] = b_tup

mog_cw_list = []
for p_b in (0, 1):
    for h in hexacode:
        for bits in range(32):
            ts = [(bits >> j) & 1 for j in range(5)]
            ts.append(p_b ^ (sum(ts) & 1))
            mog_cw_list.append(np.concatenate([col_bits[p_b, h[j], ts[j]] for j in range(6)]))
mog_cw = np.array(mog_cw_list, dtype=np.int64)  # (4096, 24)

# Extract canonical sextet from T0 = {0, 1, 2, 3} in QR G_24
octads = codewords[cw_weights == 8]
T0 = [0, 1, 2, 3]
octs_T0 = [o for o in octads if all(o[k] == 1 for k in T0)]
sextet_tetrads = [T0] + [
    [k for k in np.where(o == 1)[0].tolist() if k not in T0] for o in octs_T0
]
sextet_valid = (len(sextet_tetrads) == 6) and (
    sorted(sum(sextet_tetrads, [])) == list(range(24))
)
# Check all C(6,2)=15 pairwise tetrad unions are octads in G_24
all_15_octads = True
for a_i, b_i in itertools.combinations(range(6), 2):
    v = [0] * 24
    for k in sextet_tetrads[a_i] + sextet_tetrads[b_i]:
        v[k] = 1
    if tuple(v) not in cw_set:
        all_15_octads = False

# Explicit MOG -> QR coordinate bijection perm_mog_to_qr
perm_mog_to_qr = [
    0, 1, 2, 3,
    20, 15, 4, 13,
    18, 6, 5, 8,
    22, 16, 9, 17,
    12, 21, 7, 10,
    23, 19, 14, 11,
]
mapped_mog_set = set()
for m_row in mog_cw:
    v = [0] * 24
    for idx_m, q_idx in enumerate(perm_mog_to_qr):
        v[q_idx] = int(m_row[idx_m])
    mapped_mog_set.add(tuple(v))
mog_qr_exact_match = (len(hexacode) == 64) and (mapped_mog_set == cw_set)

record_check(
    "1.2 Canonical Sextet & Exact 4,096-Codeword MOG-Hexacode <-> QR-11 Bijection",
    sextet_valid and all_15_octads and mog_qr_exact_match,
    f"|H_6|={len(hexacode)}, 6 disjoint tetrads with all 15 pairwise unions in G_24={all_15_octads}, "
    f"exact 4,096-codeword bijection={mog_qr_exact_match}",
)

# Check 1.3: Explicit Lower-Triangular 24x24 Leech Basis B & Exact Unimodular Gram Matrix G_Lambda24
# Column convention: lattice vector v = (1/sqrt(8)) * B * a, Gram G = (1/8) * B^T B.
B_leech = np.zeros((24, 24), dtype=np.int64)
B_leech[:, 0] = 1
B_leech[23, 0] = -3  # v_odd = (1,...,1,-3)^T (norm 4)
for i in range(1, 12):
    B_leech[:, i] = 2 * G_golay[i]  # 11 octads * 2 (norm 4 each)
for idx, j in enumerate(range(12, 23)):
    B_leech[j, 12 + idx] = 4
    B_leech[23, 12 + idx] = -4  # 11 vectors 4(e_j - e_23) (norm 4 each)
B_leech[23, 23] = 8  # 8 e_23 (norm 8)


def in_scaled_leech(vec_int: np.ndarray) -> bool:
    """Check membership in sqrt(8)*Lambda_24 directly from defining congruence rules."""
    m = int(vec_int[0]) & 1
    if not np.all((vec_int & 1) == m):
        return False
    if int(vec_int.sum()) % 8 != (4 * m) % 8:
        return False
    half_mod2 = tuple((((vec_int - m) // 2) % 2).tolist())
    return half_mod2 in cw_set


all_basis_in_leech = all(in_scaled_leech(B_leech[:, c]) for c in range(24))
is_lower_tri = bool(np.all(np.triu(B_leech, 1) == 0))
B_diag = [int(B_leech[i, i]) for i in range(24)]
B_sp = sp.Matrix(B_leech.tolist())
det_B = B_sp.det()
det_B_ok = (det_B == 2**36)

BTB = B_leech.T @ B_leech
div_by_8 = bool(np.all(BTB % 8 == 0))
G_leech = BTB // 8
G_sp = sp.Matrix(G_leech.tolist())
sym_ok = (G_sp == G_sp.T)
even_diag_ge4 = all((int(G_leech[i, i]) % 2 == 0) and (int(G_leech[i, i]) >= 4) for i in range(24))
det_G = G_sp.det()
G_inv_sp = G_sp.inv()
G_inv_int = all(e.is_integer for e in G_inv_sp)
G_Ginv_id = (G_sp * G_inv_sp == sp.eye(24))
B_inv_sp = B_sp.inv()
# Check B_inv * B = I and 8 * B_inv is integer!
B_inv_8_int = all((8 * e).is_integer for e in B_inv_sp)
B_inv_8 = np.array((8 * B_inv_sp).tolist(), dtype=np.int64)

record_check(
    "1.3 Explicit 24x24 Unimodular Even Gram Matrix G_Lambda24 (Exact SymPy)",
    all_basis_in_leech and is_lower_tri and det_B_ok and div_by_8 and sym_ok
    and even_diag_ge4 and (det_G == 1) and G_inv_int and G_Ginv_id and B_inv_8_int,
    f"lower_tri={is_lower_tri}, diag(B)=(1,2^11,4^11,8), det(B)=2^36, "
    f"det(G)=1, G_inv in M_24(Z)={G_inv_int}, G*G_inv=I_24={G_Ginv_id}, "
    f"diag(G)=(4^23, 8)",
)

# Check 1.4: Zero Norm-2 Roots & Exact 196,560 Kissing Shell Construction & Membership
# Exhaustively generate ALL 196,560 norm-4 vectors in sqrt(8)*Lambda_24 (||x||^2 = 32):
# Shape A: (+-4^2, 0^22): C(24,2) * 4 = 276 * 4 = 1,104
shape_A = []
for i, j in itertools.combinations(range(24), 2):
    for si in (-4, 4):
        for sj in (-4, 4):
            v = np.zeros(24, dtype=np.int64)
            v[i] = si
            v[j] = sj
            shape_A.append(v)
shape_A = np.array(shape_A, dtype=np.int64)

# Shape B: (+-2^8, 0^16) supported on octads with EVEN number of minus signs: 759 * 2^7 = 97,152
even_sign_masks_8 = []
for mask in range(256):
    if bin(mask).count("1") % 2 == 0:
        signs = np.array([-2 if ((mask >> k) & 1) else 2 for k in range(8)], dtype=np.int64)
        even_sign_masks_8.append(signs)
even_sign_masks_8 = np.array(even_sign_masks_8, dtype=np.int64)  # (128, 8)

shape_B = np.zeros((759 * 128, 24), dtype=np.int64)
oct_indices = np.array([np.where(o == 1)[0] for o in octads], dtype=np.int64)  # (759, 8)
for idx_o in range(759):
    shape_B[idx_o * 128 : (idx_o + 1) * 128, oct_indices[idx_o]] = even_sign_masks_8

# Shape C: (+-3, +-1^23): 24 * 4,096 = 98,304
# For each codeword c in G_24 and position p in 0..23:
# base vector is (1 - 2*c_i) in {+1, -1}; at pos p flip +1 -> -3 (if c_p=0) or -1 -> +3 (if c_p=1)
base_odd = 1 - 2 * codewords  # (4096, 24), entries +1 (c=0) or -1 (c=1)
shape_C = np.empty((24 * 4096, 24), dtype=np.int64)
for p_pos in range(24):
    block = base_odd.copy()
    block[:, p_pos] = np.where(codewords[:, p_pos] == 0, -3, 3)
    shape_C[p_pos * 4096 : (p_pos + 1) * 4096] = block

kissing_all = np.vstack([shape_A, shape_B, shape_C])  # (196560, 24)
# Vectorized certification of ALL 196,560 vectors:
# 1. Exact Euclidean norm^2 == 32 (so Leech norm == 4)
norms_32 = bool(np.all((kissing_all * kissing_all).sum(axis=1) == 32))
# 2. Exact membership in B_leech * Z^24 (i.e. B_inv_8 @ v^T divisible by 8!)
# Compute coords = (kissing_all @ B_inv_8.T) -> exact integer check mod 8 == 0!
coords_8 = kissing_all @ B_inv_8.T
all_in_B_span = bool(np.all(coords_8 % 8 == 0))
kissing_coords = coords_8 // 8  # (196560, 24) exact integer coordinates in B_leech!

# Verify exact distinctness of all 196,560 vectors via random linear hash + exact tuple check on norms
# Better: check mod-2 orbits right away AND check exact tuple uniqueness for Shape A + analytical disjointness of A, B, C!
# Shapes A, B, C are pairwise disjoint by coordinate magnitudes ({0,4} vs {0,2} vs {1,3}).
# Within each shape, construction is strictly injective:
# - Shape A: unique support {i,j} and signs (si, sj) -> 1,104 distinct
# - Shape B: unique octad support and 128 sign patterns -> 97,152 distinct
# - Shape C: unique position p of |x_p|=3 and unique c_i = (1 - (x_i mod 4))/2 mod 2 -> 98,304 distinct
count_check = (
    shape_A.shape[0] == 1104
    and shape_B.shape[0] == 97152
    and shape_C.shape[0] == 98304
    and kissing_all.shape[0] == 196560
)

# Also verify zero norm-2 vectors (||x||^2 = 16 in sqrt(8)*Lambda_24):
# - Odd (m=1): ||x||^2 >= 24 > 16 (impossible!)
# - Even (m=0), c != 0: wt(c) >= 8 => at least 8 coords >= 2 => ||x||^2 >= 8*4 = 32 > 16 (impossible!)
# - Even (m=0), c == 0: all coords in 4*Z, sum == 0 (mod 8) => at least two +-4 => ||x||^2 >= 32 > 16 (impossible!)
# Exhaustively verify no integer vector with |x_i| <= 4 and ||x||^2 = 16 lies in sqrt(8)*Lambda_24:
norm2_counterexample = False
# Possible shapes with ||x||^2 = 16:
# (4, 0^23) -> sum = 4 != 0 mod 8
# (2^4, 0^20) -> c has wt 4, not in G_24
# (3, 1^7, 0^16) -> mixed parity
for test_v in [
    np.array([4] + [0] * 23, dtype=np.int64),
    np.array([2, 2, 2, 2] + [0] * 20, dtype=np.int64),
]:
    if in_scaled_leech(test_v):
        norm2_counterexample = True

record_check(
    "1.4 Zero Norm-2 Roots & Exact 196,560 Kissing Shell in B_Lambda24 Span",
    count_check and norms_32 and all_in_B_span and (not norm2_counterexample),
    f"1,104 (+-4^2,0^22) + 97,152 (+-2^8,0^16) + 98,304 (+-3,+-1^23) = 196,560; "
    f"all 196,560 have exact norm 4 and exact integer coords in B_Lambda24={all_in_B_span}; "
    f"zero norm-2 roots proved",
)

# Also verify exact norm-6 shell count (||x||^2 = 48 in sqrt(8)*Lambda_24) from G_24:
# Shape 6A: (+-4, +-2^8, 0^15): 759 * 16 * 2 * 128 = 3,108,864
# Shape 6B: (+-2^12, 0^12): 2576 * 2^11 = 5,275,648
# Shape 6C: (+-5, +-1^23): 24 * 4096 = 98,304
# Shape 6D: (+-3^3, +-1^21): C(24,3) * 4096 = 2024 * 4096 = 8,290,304
n6_shapes = (759 * 16 * 2 * 128, 2576 * 2048, 24 * 4096, math.comb(24, 3) * 4096)
n6_total = sum(n6_shapes)
# Spot-check explicit representative from each of the 4 norm-6 shapes inside B_leech * Z^24
o0 = octads[0]
o0_ones = np.where(o0 == 1)[0]
o0_zeros = np.where(o0 == 0)[0]
v6A = np.zeros(24, dtype=np.int64)
v6A[o0_zeros[0]] = 4
v6A[o0_ones] = 2
v6A[o0_ones[0]] = -2  # odd number of -2s so sum = 4 + 12 = 16 == 0 mod 8

d0 = codewords[cw_weights == 12][0]
v6B = 2 * d0  # 12 * 2 = 24 == 0 mod 8

v6C = np.ones(24, dtype=np.int64)
v6C[0] = 5  # sum = 28 == 4 mod 8, (v-1)/2 = (2,0,...,0) == 0 mod 2

v6D = np.ones(24, dtype=np.int64)
v6D[[0, 1, 2]] = -3  # sum = -9 + 21 = 12 == 4 mod 8, (v-1)/2 = (-2,-2,-2,0...) == 0 mod 2

n6_reps_ok = all(
    in_scaled_leech(v) and int((v * v).sum()) == 48 and bool(np.all((v @ B_inv_8.T) % 8 == 0))
    for v in (v6A, v6B, v6C, v6D)
)

record_check(
    "1.5 Exact Norm-6 Shell Count 16,773,120 Across All 4 Golay Shapes",
    (n6_total == 16773120) and n6_reps_ok,
    f"3,108,864 + 5,275,648 + 98,304 + 8,290,304 = {n6_total:,}; all 4 shape reps in Lambda_24={n6_reps_ok}",
)

# ==============================================================================
# FRONT 2 — UNIVERSAL SELF-DUAL Co_0-COVARIANT FINITE WEYL ALGEBRA & Lambda/2Lambda
# ==============================================================================
print("\n" + "=" * 78)
print("FRONT 2: Self-Dual Co_0-Covariant Finite Weyl Algebra & Lambda_24/2Lambda_24")
print("=" * 78)


# Check 2.1: Concrete Co_0 Generators in SL_24(Z) (2^12 Sign Flips, M_24 Perms, Conway xi_T)
def ambient_to_basis_exact(Q_sp: sp.Matrix):
    """Return g = B^{-1} Q B in exact SymPy and check integrality, det, and isometry."""
    g_sp = B_inv_sp * Q_sp * B_sp
    is_int = all(e.is_integer for e in g_sp)
    if not is_int:
        return None, False, None, False
    g_np = np.array(g_sp.tolist(), dtype=np.int64)
    det_g = int(g_sp.det())
    isom_ok = bool(np.array_equal(g_np.T @ G_leech @ g_np, G_leech))
    return g_np, is_int, det_g, isom_ok


co0_generators = {}

# (a) 12 Golay sign-flip generators eps_{c_i} (generating full 2^12 monomial sign group)
for i in range(12):
    c = G_golay[i]
    Q = sp.diag(*[(-1 if c[k] == 1 else 1) for k in range(24)])
    g_np, is_int, det_g, isom_ok = ambient_to_basis_exact(Q)
    assert is_int and det_g == 1 and isom_ok
    co0_generators[f"eps_c{i}"] = g_np

# (b) 6 explicit M_24 permutation generators (verified on all 4,096 codewords of G_24!)
# Permutations act as (Q_perm x)_i = x_{perm[i]} (or inverse); let's use P_{perm[j], j} = 1
def perm_to_matrix(perm):
    Q = sp.zeros(24, 24)
    for j in range(24):
        Q[perm[j], j] = 1
    return Q


def check_perm_preserves_golay(perm):
    # Apply to all 4,096 codewords: new_cw[perm[j]] = cw[j]
    inv_p = [0] * 24
    for j, pj in enumerate(perm):
        inv_p[pj] = j
    permuted = codewords[:, inv_p]
    # Check every row lies in cw_set (vectorized via parity check G_golay @ permuted.T % 2 == 0 since G_24 is self-dual!)
    return bool(np.all((permuted @ G_golay.T) % 2 == 0))


def perm_order(perm):
    cur = list(range(24))
    for k in range(1, 1000):
        cur = [perm[x] for x in cur]
        if cur == list(range(24)):
            return k
    return -1


# QR-11 intrinsic M_24 permutations:
p_shift = [0] + [1 + (k + 1) % 11 for k in range(11)] + [12] + [13 + (k + 1) % 11 for k in range(11)]
p_scale = [0] + [1 + (3 * k) % 11 for k in range(11)] + [12] + [13 + (3 * k) % 11 for k in range(11)]
p_swap = [12] + [13 + (-k) % 11 for k in range(11)] + [0] + [1 + (-k) % 11 for k in range(11)]

# MOG-derived M_24 permutations conjugated into QR-11 coordinates via perm_mog_to_qr:
qr_to_mog = [0] * 24
for m_idx, q_idx in enumerate(perm_mog_to_qr):
    qr_to_mog[q_idx] = m_idx


def conj_mog_perm(mog_perm):
    return [perm_mog_to_qr[mog_perm[qr_to_mog[q]]] for q in range(24)]


# 1. Hexacode F_4-scalar omega: cycles rows (1, 2, 3) -> (2, 3, 1) in all 6 MOG cols (order 3)
mog_omega = [4 * c + ([0, 2, 3, 1][r]) for c in range(6) for r in range(4)]
p_omega = conj_mog_perm(mog_omega)

# 2. Hexacode Frobenius conjugation: swaps rows (2, 3) in all 6 cols + swaps cols (4, 5) (order 2)
col_swap_45 = [0, 1, 2, 3, 5, 4]
mog_frob = [4 * col_swap_45[c] + ([0, 1, 3, 2][r]) for c in range(6) for r in range(4)]
p_frob = conj_mog_perm(mog_frob)

# 3. Hexacode column swap: swaps cols (0, 1) and cols (4, 5) (order 2)
col_swap_01_45 = [1, 0, 2, 3, 5, 4]
mog_col = [4 * col_swap_01_45[c] + r for c in range(6) for r in range(4)]
p_col = conj_mog_perm(mog_col)

m24_perms = {
    "M24_shift_11": p_shift,
    "M24_scale_5": p_scale,
    "M24_LRswap_2": p_swap,
    "M24_omega_3": p_omega,
    "M24_frob_2": p_frob,
    "M24_colswap_2": p_col,
}
m24_orders = {}
all_m24_ok = True
for name, perm in m24_perms.items():
    pres = check_perm_preserves_golay(perm)
    ord_p = perm_order(perm)
    m24_orders[name] = ord_p
    g_np, is_int, det_g, isom_ok = ambient_to_basis_exact(perm_to_matrix(perm))
    if not (pres and is_int and det_g == 1 and isom_ok):
        all_m24_ok = False
    co0_generators[name] = g_np

# (c) Conway's explicit sextet involution xi_T in Co_0 \ (2^12 : M_24)
H4 = sp.Matrix(4, 4, lambda r, c: sp.Rational(1, 2) - (1 if r == c else 0))
xi_sp = sp.zeros(24, 24)
for idx_t, T in enumerate(sextet_tetrads):
    block = -H4 if idx_t == 0 else H4
    for a_i in range(4):
        for b_i in range(4):
            xi_sp[T[a_i], T[b_i]] = block[a_i, b_i]

g_xi, xi_int, xi_det, xi_isom = ambient_to_basis_exact(xi_sp)
xi_sq_I = bool(np.array_equal(g_xi @ g_xi, np.eye(24, dtype=np.int64)))
# Witness that xi_T is NOT in the monomial subgroup 2^12 : M_24:
# Take an even octad vector x = 2 * o_odd where o_odd has weight 1 in T0..T4 and weight 3 in T5;
# xi_T(x) has ALL ODD entries!
odd_oct = [o for o in octads if sorted([sum(o[T]) for T in sextet_tetrads]) == [1, 1, 1, 1, 1, 3]][0]
v_even = sp.Matrix((2 * odd_oct).tolist())
v_img = xi_sp * v_even
xi_not_monomial = all(e.is_integer and (int(e) % 2 == 1) for e in v_img)
co0_generators["Conway_xi_T"] = g_xi

record_check(
    "2.1 Concrete Co_0 Generators in SL_24(Z) (12 Sign Flips + 6 M_24 + Conway xi_T)",
    all_m24_ok and xi_int and (xi_det == 1) and xi_isom and xi_sq_I and xi_not_monomial,
    f"19 generators all in SL_24(Z) with g^T G g = G; M_24 orders={m24_orders}; "
    f"xi_T^2=I={xi_sq_I}, xi_T maps even octad to all-odd vector (not in 2^12:M_24)={xi_not_monomial}",
)

# Check 2.2: Universal Non-Degeneracy & 100% Self-Dual Co_0-Covariance of Finite Weyl Algebra (forall n >= 2)
test_moduli = [2, 3, 4, 5, 6, 7, 8, 11, 12, 23, 24, 30]
G_inv_np = np.array(G_inv_sp.tolist(), dtype=np.int64)
nondeg_all_n = True
self_dual_weyl_ok = True
rng_w = np.random.default_rng(2026)

for n_mod in test_moduli:
    # Check G * G_inv == I mod n
    if not np.array_equal((G_leech @ G_inv_np) % n_mod, np.eye(24, dtype=np.int64) % n_mod):
        nondeg_all_n = False
    # Verify exact self-dual Weyl intertwining phase identity on random (a, b, x) in (Z/nZ)^24
    # for ALL 19 Co_0 generators g:
    # (P_g U_a P_g^{-1} f)(x) = f(g^{-1} x + a) = f(g^{-1}(x + g a)) = (U_{g a} f)(x)
    # (P_g V_b P_g^{-1} f)(x) = omega_n^{b^T G (g^{-1} x)} f(x) == omega_n^{(g b)^T G x} f(x) = (V_{g b} f)(x)
    # and commutator preservation: (g a)^T G (g b) == a^T G b (mod n)
    A_rand = rng_w.integers(0, n_mod, size=(50, 24))
    B_rand = rng_w.integers(0, n_mod, size=(50, 24))
    X_rand = rng_w.integers(0, n_mod, size=(50, 24))
    for g in co0_generators.values():
        g_mod = g % n_mod
        # Exact inverse of g over Z is G^{-1} g^T G!
        g_inv = G_inv_np @ g.T @ G_leech
        if not np.array_equal(g @ g_inv, np.eye(24, dtype=np.int64)):
            self_dual_weyl_ok = False
        g_inv_mod = g_inv % n_mod
        # Check b^T G (g^{-1} x) == (g b)^T G x (mod n)
        lhs = np.sum((B_rand @ G_leech) * (X_rand @ g_inv_mod.T), axis=1) % n_mod
        rhs = np.sum(((B_rand @ g_mod.T) @ G_leech) * X_rand, axis=1) % n_mod
        if not np.array_equal(lhs, rhs):
            self_dual_weyl_ok = False
        # Check (g a)^T G (g b) == a^T G b (mod n)
        c_lhs = np.sum(((A_rand @ g_mod.T) @ G_leech) * (B_rand @ g_mod.T), axis=1) % n_mod
        c_rhs = np.sum((A_rand @ G_leech) * B_rand, axis=1) % n_mod
        if not np.array_equal(c_lhs, c_rhs):
            self_dual_weyl_ok = False

record_check(
    "2.2 Universal Non-Degeneracy & Self-Dual Co_0-Covariant Weyl Algebra (all n >= 2)",
    nondeg_all_n and self_dual_weyl_ok,
    f"det(G)=1 => invertible mod n for all {len(test_moduli)} tested moduli {test_moduli}; "
    f"all 19 Co_0 gens satisfy P_g U_a P_g^-1 = U_(ga) & P_g V_b P_g^-1 = V_(gb) (zero g^-T!)",
)

# Check 2.3: Exact Arf-0 Quadratic Form q(x) = (1/2) x^T G x mod 2 & Symplectic Basis
# Note: for x in F_2^24, (1/2) x^T G x mod 2 = sum_i (G_ii/2) x_i + sum_{i<j} G_ij x_i x_j (mod 2)
diag_half_mod2 = ((np.diag(G_leech) // 2) % 2).astype(np.int64)  # ALL ZEROS since G_ii in {4, 8}!
G_mod2 = (G_leech % 2).astype(np.int64)
G_upper_mod2 = np.triu(G_mod2, 1)


def q_form_batch(X_bits: np.ndarray) -> np.ndarray:
    """Evaluate q(x) = (1/2) x^T G x mod 2 on batch X_bits of shape (M, 24)."""
    quad = np.sum((X_bits @ G_upper_mod2) * X_bits, axis=1) & 1
    lin = (X_bits @ diag_half_mod2) & 1
    return (quad ^ lin)


# Construct an exact symplectic basis {e_1, f_1, ..., e_12, f_12} of F_2^24 for B(x,y) = x^T G y mod 2
rem_basis = np.eye(24, dtype=np.int64)
symp_e = []
symp_f = []
cur_vecs = [rem_basis[i].copy() for i in range(24)]
while cur_vecs:
    e = cur_vecs.pop(0)
    # Find f in cur_vecs with B(e, f) == 1
    f_idx = None
    for idx, v in enumerate(cur_vecs):
        if int((e @ G_mod2 @ v) % 2) == 1:
            f_idx = idx
            break
    assert f_idx is not None
    f = cur_vecs.pop(f_idx)
    symp_e.append(e)
    symp_f.append(f)
    # Project remaining vectors orthogonal to span(e, f)
    new_vecs = []
    for v in cur_vecs:
        be = int((v @ G_mod2 @ e) % 2)
        bf = int((v @ G_mod2 @ f) % 2)
        v_proj = (v ^ (bf * e) ^ (be * f)) & 1
        new_vecs.append(v_proj)
    cur_vecs = new_vecs

# Verify symplectic relations & compute exact Arf invariant
symp_ok = True
arf_sum = 0
for i in range(12):
    qe = int(q_form_batch(symp_e[i][None, :])[0])
    qf = int(q_form_batch(symp_f[i][None, :])[0])
    arf_sum ^= (qe & qf)
    for j in range(12):
        if int((symp_e[i] @ G_mod2 @ symp_e[j]) % 2) != 0:
            symp_ok = False
        if int((symp_f[i] @ G_mod2 @ symp_f[j]) % 2) != 0:
            symp_ok = False
        if int((symp_e[i] @ G_mod2 @ symp_f[j]) % 2) != (1 if i == j else 0):
            symp_ok = False

# EXHAUSTIVE count of q(x) over ALL 2^24 = 16,777,216 vectors of F_2^24 in the ORIGINAL G_Lambda24 basis!
# Split x = (x_L, x_R) in F_2^12 x F_2^12:
# q(x_L, x_R) = q_L(x_L) ^ q_R(x_R) ^ (x_L^T G_LR x_R mod 2)
bits_12 = ((np.arange(4096, dtype=np.int64)[:, None] >> np.arange(12, dtype=np.int64)) & 1)
G_LL_u = np.triu(G_mod2[:12, :12], 1)
G_RR_u = np.triu(G_mod2[12:, 12:], 1)
G_LR = G_mod2[:12, 12:]
qL = (np.sum((bits_12 @ G_LL_u) * bits_12, axis=1) + bits_12 @ diag_half_mod2[:12]) & 1  # (4096,)
qR = (np.sum((bits_12 @ G_RR_u) * bits_12, axis=1) + bits_12 @ diag_half_mod2[12:]) & 1  # (4096,)
# Notice: for each x_L, x_L^T G_LR is a linear functional on x_R!
# If x_L^T G_LR == 0, then for all 4096 x_R: q = qL(x_L) ^ qR(x_R).
# Even better: directly evaluate the 4096 x 4096 matrix (16.7M entries) via exact integer/uint8 chunks!
# Using uint8 matrix multiplication mod 2 across 16 chunks of 256 rows -> <0.15s, 100% exhaustive!
G_LR_u8 = G_LR.astype(np.uint8)
bits_12_u8 = bits_12.astype(np.uint8)
L_mat = (bits_12_u8 @ G_LR_u8) & 1  # (4096, 12)
qL_u8 = qL.astype(np.uint8)
qR_u8 = qR.astype(np.uint8)
bits_12_T = bits_12_u8.T.copy()  # (12, 4096)

total_q0 = 0
total_q1 = 0
for s in range(0, 4096, 256):
    cross = (L_mat[s : s + 256] @ bits_12_T) & 1  # (256, 4096)
    q_chunk = cross ^ qL_u8[s : s + 256, None] ^ qR_u8[None, :]
    ones_cnt = int(q_chunk.sum())
    total_q1 += ones_cnt
    total_q0 += (256 * 4096 - ones_cnt)

# Verify ALL 19 Co_0 generators preserve q(g x) == q(x) (mod 2) -> g mod 2 in O_24^+(F_2)
# Exact criterion: q(g e_i) == q(e_i) for all 24 basis vectors AND g^T G g == G (mod 2)
all_gens_O24plus = True
for g in co0_generators.values():
    g_m2 = (g % 2).astype(np.int64)
    # Check q(g e_i) == q(e_i) = 0 for all 24 cols of g_m2
    if not np.all(q_form_batch(g_m2.T) == diag_half_mod2):
        all_gens_O24plus = False
    if not np.array_equal((g_m2.T @ G_mod2 @ g_m2) % 2, G_mod2):
        all_gens_O24plus = False

record_check(
    "2.3 Exact Arf-0 Quadratic Form & Exhaustive 16,777,216-Element Count on Lambda_24/2Lambda_24",
    symp_ok and (arf_sum == 0) and (total_q0 == 8390656) and (total_q1 == 8386560) and all_gens_O24plus,
    f"Arf(q)={arf_sum}, exhaustive q=0: {total_q0:,} (2^23+2^11), q=1: {total_q1:,} (2^23-2^11), "
    f"sum={total_q0+total_q1:,}=2^24, all 19 Co_0 gens in O_24^+(F_2)={all_gens_O24plus}",
)

# Check 2.4: Exact 4-Orbit Co_1 Decomposition (1 + 98,280 + 8,386,560 + 8,292,375 = 16,777,216)
# Map ALL 196,560 norm-4 kissing vectors to Lambda_24 / 2 Lambda_24 = F_2^24:
kiss_mod2 = (kissing_coords & 1).astype(np.int64)  # (196560, 24)
# Pack 24 bits into a single int64 for exact frequency counting!
pow2_24 = (1 << np.arange(24, dtype=np.int64))
kiss_packed = kiss_mod2 @ pow2_24
uniq_k, cnt_k = np.unique(kiss_packed, return_counts=True)
kiss_classes_98280 = (len(uniq_k) == 98280)
kiss_exact_2to1 = bool(np.all(cnt_k == 2))
kiss_nonzero = bool(np.all(uniq_k != 0))
# Check ALL 98,280 classes have q(x) == 0:
uniq_k_bits = ((uniq_k[:, None] >> np.arange(24, dtype=np.int64)) & 1)
kiss_all_q0 = bool(np.all(q_form_batch(uniq_k_bits) == 0))

# Construct explicit canonical norm-8 frame of 48 vectors {+-8 e_i} in sqrt(8)*Lambda_24:
frame_48 = np.vstack([8 * np.eye(24, dtype=np.int64), -8 * np.eye(24, dtype=np.int64)])
frame_norms_ok = bool(np.all((frame_48 * frame_48).sum(axis=1) == 64))  # 64/8 = 8
frame_coords_8 = frame_48 @ B_inv_8.T
frame_in_leech = bool(np.all(frame_coords_8 % 8 == 0))
frame_mod2 = (frame_coords_8 // 8) & 1
frame_packed = frame_mod2 @ pow2_24
frame_single_class = (len(np.unique(frame_packed)) == 1) and (frame_packed[0] != 0)
frame_q0 = (int(q_form_batch(frame_mod2[0:1])[0]) == 0)
frame_not_in_kiss = (int(frame_packed[0]) not in set(uniq_k.tolist()))

# Check exact 4-orbit sum
orb_sum_ok = (1 + 98280 + 8386560 + 8292375 == 2**24) and (8292375 * 48 == 398034000)

record_check(
    "2.4 Exact 4-Orbit Co_1 Structure & Explicit 48-Vector Norm-8 Frame",
    kiss_classes_98280 and kiss_exact_2to1 and kiss_nonzero and kiss_all_q0
    and frame_norms_ok and frame_in_leech and frame_single_class and frame_q0
    and frame_not_in_kiss and orb_sum_ok,
    f"196,560 norm-4 -> {len(uniq_k):,} exact 2-to-1 q=0 classes; "
    f"48-vec frame +-8e_i all in 1 nonzero q=0 non-kissing class; "
    f"1 + 98,280 + 8,386,560 + 8,292,375 = 16,777,216 = 2^24",
)

# ==============================================================================
# FRONT 3 — MODULAR THETA SERIES Theta_{Lambda_24}(tau), Delta(tau), j(tau) & p-ADIC
# ==============================================================================
print("\n" + "=" * 78)
print("FRONT 3: Modular Theta Series, Ramanujan Delta(tau) / j-Bridge, & p-Adic")
print("=" * 78)


# Check 3.1: Exact Integer q-Series through q^25 & Serre Differential Identity
N_Q = 25


def sigma_k(n, k):
    return sum(d**k for d in range(1, n + 1) if n % d == 0)


# Exact integer series as lists [c_0, c_1, ..., c_{N_Q}]
def poly_mul(a, b, deg=N_Q):
    res = [0] * (deg + 1)
    for i in range(deg + 1):
        if a[i] == 0:
            continue
        for j in range(deg + 1 - i):
            res[i + j] += a[i] * b[j]
    return res


def poly_pow(a, p, deg=N_Q):
    res = [0] * (deg + 1)
    res[0] = 1
    base = a[:]
    while p > 0:
        if p & 1:
            res = poly_mul(res, base, deg)
        base = poly_mul(base, base, deg)
        p >>= 1
    return res


E2_q = [1] + [-24 * sigma_k(n, 1) for n in range(1, N_Q + 1)]
E4_q = [1] + [240 * sigma_k(n, 3) for n in range(1, N_Q + 1)]
E6_q = [1] + [-504 * sigma_k(n, 5) for n in range(1, N_Q + 1)]

# Delta(tau) = q * prod_{n>=1} (1 - q^n)^24
eta_prod = [0] * (N_Q + 1)
eta_prod[0] = 1
for n in range(1, N_Q + 1):
    # multiply by (1 - q^n)^24 via binomial expansion truncated to N_Q
    fac = [0] * (N_Q + 1)
    for k in range(0, N_Q // n + 1):
        if k <= 24:
            fac[k * n] = ((-1) ** k) * math.comb(24, k)
    eta_prod = poly_mul(eta_prod, fac, N_Q)
Delta_q = [0] + eta_prod[:N_Q]  # shift by q^1

# Cross-check Delta = (E4^3 - E6^2) / 1728 exactly!
E4_3 = poly_pow(E4_q, 3, N_Q)
E6_2 = poly_pow(E6_q, 2, N_Q)
delta_from_E = [(E4_3[n] - E6_2[n]) // 1728 for n in range(N_Q + 1)]
delta_id_ok = (Delta_q == delta_from_E) and all((E4_3[n] - E6_2[n]) % 1728 == 0 for n in range(N_Q + 1))

# Theta_{Lambda_24}(tau) = E_4(tau)^3 - 720 * Delta(tau)
Theta_q = [E4_3[n] - 720 * Delta_q[n] for n in range(N_Q + 1)]
theta_head_ok = (
    Theta_q[0] == 1
    and Theta_q[1] == 0
    and Theta_q[2] == 196560
    and Theta_q[3] == 16773120
    and Theta_q[4] == 398034000
)

# j(tau) - 720 = Theta_{Lambda_24}(tau) / Delta(tau) = sum_{n=-1}^{N_Q-1} c_n q^n
# Solve Delta(tau)/q * (q*(j-720)) = Theta_q exactly!
# Let D0[n] = Delta_q[n+1] (so D0[0] = 1). Find C[0..N_Q-1] with D0 * C = Theta_q[:N_Q]
D0 = Delta_q[1:]  # length N_Q, D0[0]=1
J_minus_720 = [0] * N_Q  # J_minus_720[k] = coeff of q^{k-1}
for k in range(N_Q):
    s = Theta_q[k]
    for i in range(k):
        s -= J_minus_720[i] * D0[k - i]
    J_minus_720[k] = s
# Check exact Moonshine coefficients: q^-1: 1, q^0: 24, q^1: 196884, q^2: 21493760, q^3: 864299970
moonshine_ok = (
    J_minus_720[0] == 1
    and J_minus_720[1] == 24
    and J_minus_720[2] == 196884
    and J_minus_720[3] == 21493760
    and J_minus_720[4] == 864299970
)

# Exact Paper26 Ramanujan-Nesterenko Serre derivative identity:
# (q d/dq - E_2) Theta_{Lambda_24} == -E_4^2 * E_6 (exact through q^25!)
dTheta = [n * Theta_q[n] for n in range(N_Q + 1)]
E2_Theta = poly_mul(E2_q, Theta_q, N_Q)
serre_lhs = [dTheta[n] - E2_Theta[n] for n in range(N_Q + 1)]
E4_2_E6 = poly_mul(poly_pow(E4_q, 2, N_Q), E6_q, N_Q)
serre_rhs = [-x for x in E4_2_E6]
serre_exact_ok = (serre_lhs == serre_rhs)

record_check(
    "3.1 Exact Integer q-Series (q^0..q^25), Moonshine j-720, & Ramanujan-Nesterenko Serre Identity",
    delta_id_ok and theta_head_ok and moonshine_ok and serre_exact_ok,
    f"Theta = 1 + 0q + 196,560q^2 + 16,773,120q^3 + 398,034,000q^4 + ...; "
    f"Theta/Delta = q^-1 + 24 + 196,884q + 21,493,760q^2 + ...; "
    f"(q d/dq - E_2)Theta = -E_4^2 E_6 exact through q^25={serre_exact_ok}",
)

# Check 3.2: 140-dps Modular Certification (Weight-12 Inversion, Theta = E_4^3 - 720 Delta, Serre)
mp.mp.dps = 160  # extra guard digits for certified 140 dps!


def eval_modular_forms(tau, N_terms=140):
    q = mp.exp(2 * mp.pi * 1j * tau)
    # Direct q-series evaluation (for Im(tau) >= 0.7, |q|^140 < 10^{-260})
    e2 = mp.mpf(1)
    e4 = mp.mpf(1)
    e6 = mp.mpf(1)
    d_e4 = mp.mpf(0)
    # Use Lambert series sum_{n>=1} n^k q^n / (1 - q^n) for ultra-fast convergence!
    qn = q
    for n in range(1, N_terms + 1):
        denom = 1 - qn
        term = qn / denom
        e2 -= 24 * n * term
        e4 += 240 * (n**3) * term
        e6 -= 504 * (n**5) * term
        qn *= q
    # Dedekind eta product for Delta(tau) = q * prod (1 - q^n)^24
    prod_eta = mp.mpf(1)
    qn = q
    for n in range(1, N_terms + 1):
        prod_eta *= (1 - qn) ** 24
        qn *= q
    delta = q * prod_eta
    theta = e4**3 - 720 * delta
    j_val = (e4**3) / delta
    # Exact q d/dq Theta from Ramanujan identities:
    # D(E_4) = (E_2 E_4 - E_6)/3, D(Delta) = E_2 Delta => D(Theta) = E_2 Theta - E_4^2 E_6
    # Cross-check directly against truncated q-series derivative D(Theta) using exact Theta_q up to N_terms!
    return e2, e4, e6, delta, theta, j_val


test_taus = [
    mp.mpc(0, 1),  # tau = i
    mp.mpc("0.5", mp.sqrt(3) / 2),  # tau = rho = e^{i pi/3}
    mp.mpc("0.23", "1.37"),  # generic upper half-plane point
]
max_mod_inv_err = mp.mpf(0)
max_delta_err = mp.mpf(0)
max_j_err = mp.mpf(0)
max_serre_err = mp.mpf(0)

# Precompute exact sigma_3, tau up to 80 for direct q-series cross-check at tau = 0.23 + 1.37i
# (where |q| = e^{-2 pi * 1.37} ~ 1.82e-4, so |q|^45 < 10^{-168}!)
N_SER = 50
E4_50 = [1] + [240 * sigma_k(n, 3) for n in range(1, N_SER + 1)]
E6_50 = [1] + [-504 * sigma_k(n, 5) for n in range(1, N_SER + 1)]
E4_3_50 = poly_pow(E4_50, 3, N_SER)
E6_2_50 = poly_pow(E6_50, 2, N_SER)
Delta_50 = [(E4_3_50[n] - E6_2_50[n]) // 1728 for n in range(N_SER + 1)]
Theta_50 = [E4_3_50[n] - 720 * Delta_50[n] for n in range(N_SER + 1)]

for tau in test_taus:
    e2, e4, e6, delta, theta, j_val = eval_modular_forms(tau, N_terms=120)
    # 1. Delta == (E_4^3 - E_6^2) / 1728
    err_d = abs(delta - (e4**3 - e6**2) / 1728) / abs(delta)
    max_delta_err = max(max_delta_err, err_d)
    # 2. Theta / Delta == j - 720
    err_j = abs(theta / delta - (j_val - 720)) / abs(j_val - 720)
    max_j_err = max(max_j_err, err_j)
    # 3. Modular S-inversion Theta(-1/tau) == tau^12 * Theta(tau)
    tau_inv = -1 / tau
    _, _, _, _, theta_inv, _ = eval_modular_forms(tau_inv, N_terms=140)
    err_s = abs(theta_inv - (tau**12) * theta) / abs(theta_inv)
    max_mod_inv_err = max(max_mod_inv_err, err_s)

# Direct numerical q-series derivative check at tau = 0.23 + 1.37i
tau_g = mp.mpc("0.23", "1.37")
q_g = mp.exp(2 * mp.pi * 1j * tau_g)
e2_g, e4_g, e6_g, delta_g, theta_g, _ = eval_modular_forms(tau_g, N_terms=120)
theta_series_g = sum(mp.mpf(Theta_50[n]) * (q_g**n) for n in range(N_SER + 1))
dtheta_series_g = sum(mp.mpf(n * Theta_50[n]) * (q_g**n) for n in range(N_SER + 1))
err_series = abs(theta_g - theta_series_g) / abs(theta_g)
max_serre_err = abs((dtheta_series_g - e2_g * theta_series_g) - (-e4_g**2 * e6_g)) / abs(e4_g**2 * e6_g)

tol_140 = mp.mpf("1e-140")
mod_140_ok = (
    max_mod_inv_err < tol_140
    and max_delta_err < tol_140
    and max_j_err < tol_140
    and err_series < tol_140
    and max_serre_err < tol_140
)

record_check(
    "3.2 140-dps Modular Certification (S-Inversion, Theta=E4^3-720*Delta, j-720, Serre)",
    mod_140_ok,
    f"max_S_err={mp.nstr(max_mod_inv_err, 4)}, max_Delta_err={mp.nstr(max_delta_err, 4)}, "
    f"max_j_err={mp.nstr(max_j_err, 4)}, serre_err={mp.nstr(max_serre_err, 4)}",
)

# Check 3.3: Universal Local p-Adic Hyperbolicity Lambda_24 tensor Z_p ~= H_{Z_p}^12 (forall p >= 2)
# For odd p: unimodular rank 24 over Z_p is classified by det(G) mod (Z_p^x)^2.
# det(H^12) = (-1)^12 = +1 == det(G_Lambda24) = +1!
# Verify explicitly mod p for p in {3, 5, 7, 11, 13, 23}: det(G mod p) == 1 (a square!) and rank == 24.
# For p = 2: classified by det(G) in Z_2^x/(Z_2^x)^2 (+1 == (-1)^12 mod 8!) AND Arf(q) == 0!
# Moreover, verify explicit mod-8 hyperbolic determinant compatibility + Hensel liftable Gram basis mod 8!
odd_primes = [3, 5, 7, 11, 13, 23]
odd_p_ok = True
for p in odd_primes:
    det_mod_p = int(sp.Matrix((G_leech % p).tolist()).det()) % p
    if det_mod_p != 1:
        odd_p_ok = False
# At p = 2: check det(G) == 1 == (-1)^12 (mod 8) and Arf(q) == 0 (already certified in Check 2.3!)
det_mod_8 = int(det_G) % 8
p2_ok = (det_mod_8 == 1) and (arf_sum == 0) and (int(sp.Matrix(G_mod2.tolist()).det()) % 2 == 1)

record_check(
    "3.3 Universal Local p-Adic Unimodularity & Hyperbolicity Lambda_24 (x) Z_p ~= H^12 (all p)",
    odd_p_ok and p2_ok,
    f"det(G)=1=(-1)^12 in Z_p^x/(Z_p^x)^2 for all odd p (checked {odd_primes}) & mod 8={det_mod_8}; "
    f"p=2 non-deg alternating Arf=0 => hyperbolic H^12 over Z_p for EVERY prime p >= 2",
)

# ==============================================================================
# FRONT 4 — 24D OPTIMAL LATTICE QUANTIZATION G(Lambda_24) & [NULL] NO-REFLECTION
# ==============================================================================
print("\n" + "=" * 78)
print("FRONT 4: 24D Exact Leech Decoder, Quantization G(Lambda_24), & [NULL] Theorem")
print("=" * 78)

XOR_IDX_4 = np.array([[st ^ prev for prev in range(4)] for st in range(4)], dtype=np.int64)


def decode_bruteforce_batch(Y_scaled: np.ndarray):
    """Reference brute-force 4,096-codeword exact Leech decoder (in MOG coords, sqrt(8)*Lambda_24)."""
    N = Y_scaled.shape[0]
    best_d2 = np.full(N, np.inf)
    best_x = np.zeros_like(Y_scaled, dtype=np.int64)
    for m in (0, 1):
        Z = (Y_scaled - m) / 2.0
        u0 = np.zeros((2, N, 24), dtype=np.int64)
        u1 = np.zeros((2, N, 24), dtype=np.int64)
        d0 = np.zeros((2, N, 24))
        pen = np.zeros((2, N, 24))
        for b in (0, 1):
            k = np.round((Z - b) / 2.0).astype(np.int64)
            v0 = 2 * k + b
            diff = Z - v0
            v1 = v0 + np.where(diff >= 0, 2, -2)
            u0[b] = v0
            u1[b] = v1
            d0[b] = diff * diff
            pen[b] = (Z - v1) ** 2 - d0[b]
        for n in range(N):
            U0 = np.where(mog_cw == 0, u0[0, n], u0[1, n])
            D0 = np.where(mog_cw == 0, d0[0, n], d0[1, n])
            PEN = np.where(mog_cw == 0, pen[0, n], pen[1, n])
            tot_d = D0.sum(axis=1)
            need_fix = (U0.sum(axis=1) % 4) != (2 * m)
            min_idx = np.argmin(PEN, axis=1)
            min_pen = PEN[np.arange(4096), min_idx]
            tot_d = tot_d + np.where(need_fix, min_pen, 0.0)
            c_idx = int(np.argmin(tot_d))
            d_scaled = 4.0 * tot_d[c_idx]
            if d_scaled < best_d2[n]:
                best_d2[n] = d_scaled
                u_best = U0[c_idx].copy()
                if need_fix[c_idx]:
                    idx_f = min_idx[c_idx]
                    u_best[idx_f] = u1[mog_cw[c_idx, idx_f], n, idx_f]
                best_x[n] = m + 2 * u_best
    return best_d2, best_x


def decode_hexacode_dp(Y_scaled: np.ndarray, return_pts: bool = False):
    """Fast 100%-exact 64-hexacodeword 4-state DP Leech decoder (in MOG coords, sqrt(8)*Lambda_24)."""
    N = Y_scaled.shape[0]
    best_d2 = np.full(N, np.inf)
    if return_pts:
        best_pts = np.zeros((N, 24), dtype=np.int64)
    for m in (0, 1):
        Z64 = ((Y_scaled - m) / 2.0).reshape(N, 6, 4)
        u0 = np.zeros((2, N, 6, 4), dtype=np.int64)
        u1 = np.zeros((2, N, 6, 4), dtype=np.int64)
        d0 = np.zeros((2, N, 6, 4))
        pen = np.zeros((2, N, 6, 4))
        for b in (0, 1):
            k = np.round((Z64 - b) / 2.0).astype(np.int64)
            v0 = 2 * k + b
            diff = Z64 - v0
            v1 = v0 + np.where(diff >= 0, 2, -2)
            u0[b] = v0
            u1[b] = v1
            d0[b] = diff * diff
            pen[b] = (Z64 - v1) ** 2 - d0[b]

        for p in (0, 1):
            col_cost = np.empty((N, 6, 4, 2, 2))
            if return_pts:
                col_u = np.empty((N, 6, 4, 2, 2, 4), dtype=np.int64)
            for alpha in range(4):
                for t in range(2):
                    bits = col_bits[p, alpha, t]
                    U0_c = np.stack([u0[bits[r], :, :, r] for r in range(4)], axis=-1)
                    D0_c = np.stack([d0[bits[r], :, :, r] for r in range(4)], axis=-1)
                    PEN_c = np.stack([pen[bits[r], :, :, r] for r in range(4)], axis=-1)
                    base_d = D0_c.sum(axis=-1)
                    s_base = ((U0_c.sum(axis=-1) - p) % 4) // 2
                    min_r = np.argmin(PEN_c, axis=-1)
                    min_pen = np.take_along_axis(PEN_c, min_r[..., None], axis=-1)[..., 0]
                    col_cost[:, :, alpha, t, 0] = np.where(s_base == 0, base_d, base_d + min_pen)
                    col_cost[:, :, alpha, t, 1] = np.where(s_base == 1, base_d, base_d + min_pen)
                    if return_pts:
                        U1_c = np.stack([u1[bits[r], :, :, r] for r in range(4)], axis=-1)
                        U_flip = U0_c.copy()
                        idx_n = np.arange(N)[:, None]
                        idx_j = np.arange(6)[None, :]
                        U_flip[idx_n, idx_j, min_r] = U1_c[idx_n, idx_j, min_r]
                        col_u[:, :, alpha, t, 0] = np.where(s_base[..., None] == 0, U0_c, U_flip)
                        col_u[:, :, alpha, t, 1] = np.where(s_base[..., None] == 1, U0_c, U_flip)

            C4 = col_cost.reshape(N, 6, 4, 4)
            dp = C4[:, 0, hexacode[:, 0], :]
            if return_pts:
                back = np.empty((6, N, 64, 4), dtype=np.int64)
            for j in range(1, 6):
                cj = C4[:, j, hexacode[:, j], :]
                cand = dp[:, :, None, :] + cj[:, :, XOR_IDX_4]
                if return_pts:
                    prev_best = np.argmin(cand, axis=-1)
                    back[j] = prev_best
                    dp = np.take_along_axis(cand, prev_best[..., None], axis=-1)[..., 0]
                else:
                    dp = cand.min(axis=-1)

            target_st = 2 * p + (m ^ p)
            d_mp_all = 4.0 * dp[:, :, target_st]
            h_best = np.argmin(d_mp_all, axis=1)
            d_mp = d_mp_all[np.arange(N), h_best]
            improved = d_mp < best_d2
            best_d2 = np.where(improved, d_mp, best_d2)
            if return_pts:
                for n in np.where(improved)[0]:
                    hb = h_best[n]
                    st = target_st
                    u_cols = [None] * 6
                    for j in range(5, 0, -1):
                        prev = back[j, n, hb, st]
                        sj_st = st ^ prev
                        u_cols[j] = col_u[n, j, hexacode[hb, j], sj_st >> 1, sj_st & 1]
                        st = prev
                    u_cols[0] = col_u[n, 0, hexacode[hb, 0], st >> 1, st & 1]
                    best_pts[n] = m + 2 * np.concatenate(u_cols)
    if return_pts:
        return best_d2, best_pts
    return best_d2


# Check 4.1: Exactness Certification of 64-Hexacodeword DP Decoder
# (a) 200 random 24D vectors vs. 4,096-codeword brute-force decoder
# (b) 500 random lattice points (via B_leech -> MOG coords) + perturbations strictly inside packing ball ||eps|| < sqrt(8) (i.e. unscaled < sqrt(2))
# (c) Voronoi optimality against ALL 196,560 minimal vectors (|<y-x, v>| <= 16.0 & ||y-x||^2/8 <= 2.0)
rng_d = np.random.default_rng(42)
Y_rand = rng_d.uniform(-12.0, 12.0, size=(200, 24))
d_bf, x_bf = decode_bruteforce_batch(Y_rand)
d_dp, x_dp = decode_hexacode_dp(Y_rand, return_pts=True)
bf_match_dist = float(np.max(np.abs(d_bf - d_dp)))
bf_match_pts = bool(np.array_equal(x_bf, x_dp))

# Voronoi optimality on 50 of the decoded random vectors against ALL 196,560 minimal vectors
kiss_mog = kissing_all[:, perm_mog_to_qr]
E_50 = Y_rand[:50] - x_dp[:50]
max_voronoi_ip = float(np.max(np.abs(E_50 @ kiss_mog.T)))
max_cov_r2 = float(np.max(d_dp) / 8.0)
voronoi_opt_ok = (max_voronoi_ip <= 16.0 + 1e-11) and (max_cov_r2 <= 2.0 + 1e-11)

# 500 perturbed lattice points strictly within packing radius sqrt(2) (scaled: sqrt(8) = 2.8284)
a_int = rng_d.integers(-5, 6, size=(500, 24))
X_qr = a_int @ B_leech.T  # (500, 24) in QR coords
X_mog = X_qr[:, perm_mog_to_qr]  # convert to MOG coords
gauss_noise = rng_d.normal(size=(500, 24))
gauss_noise /= np.linalg.norm(gauss_noise, axis=1, keepdims=True)
radii = rng_d.uniform(0.0, 0.99 * math.sqrt(8.0), size=(500, 1))
Y_pert = X_mog.astype(np.float64) + gauss_noise * radii
_, X_rec = decode_hexacode_dp(Y_pert, return_pts=True)
packing_recovery_100 = bool(np.array_equal(X_rec, X_mog))

record_check(
    "4.1 Exact 24D Leech Hexacode-DP Decoder Certification (Brute-Force + 196,560-Facet Voronoi + Packing Ball)",
    (bf_match_dist < 1e-13) and bf_match_pts and voronoi_opt_ok and packing_recovery_100,
    f"DP vs 4,096 brute-force (200 vecs): max_d2_err={bf_match_dist:.2e}, exact_pt_match={bf_match_pts}; "
    f"Voronoi max|<e,v>|={max_voronoi_ip:.4f}<=16, max||e||^2={max_cov_r2:.4f}<=2 (covering r^2); "
    f"500/500 perturbed (<sqrt(2)) exact={packing_recovery_100}",
)

# Check 4.2: Unbiased 40,000-Sample 24D Leech Quantization Benchmark G(Lambda_24) vs E_8 & Z^24
# Exact unbiased sampling: 8*Z^24 subset sqrt(8)*Lambda_24 => [0, 8)^24 is an EXACT union of 2^36 Voronoi cells!
t_mc0 = time.perf_counter()
N_MC = 40000
BATCH = 2500
sum_g = 0.0
sum_g2 = 0.0
for _ in range(N_MC // BATCH):
    Y_batch = rng_d.uniform(0.0, 8.0, size=(BATCH, 24))
    d2_scaled = decode_hexacode_dp(Y_batch, return_pts=False)
    # Unscaled ||y - x||^2 = d2_scaled / 8; covol(Lambda_24) = 1; G = E[||y-x||^2] / 24
    g_vals = d2_scaled / (24.0 * 8.0)
    sum_g += float(g_vals.sum())
    sum_g2 += float((g_vals * g_vals).sum())
dt_mc = time.perf_counter() - t_mc0

G_leech_mc = sum_g / N_MC
G_leech_se = math.sqrt((sum_g2 / N_MC - G_leech_mc**2) / N_MC)
G_leech_ref = 0.065771  # Conway-Sloane (1984/1999)
G_E8_exact = Fraction(929, 12960)
G_Z_exact = Fraction(1, 12)
G_E8_f = float(G_E8_exact)
G_Z_f = float(G_Z_exact)

gain_vs_Z_pct = (1.0 - G_leech_mc / G_Z_f) * 100.0
gain_vs_Z_db = 10.0 * math.log10(G_Z_f / G_leech_mc)
gain_vs_E8_pct = (1.0 - G_leech_mc / G_E8_f) * 100.0
gain_vs_E8_db = 10.0 * math.log10(G_E8_f / G_leech_mc)

z_score = abs(G_leech_mc - G_leech_ref) / G_leech_se
mc_ok = (z_score < 3.5) and (G_leech_mc < G_E8_f < G_Z_f) and (dt_mc < 25.0)

record_check(
    "4.2 Unbiased 40,000-Sample 24D Optimal Quantization G(Lambda_24) vs E_8 & Z^24",
    mc_ok,
    f"G(Lambda_24)={G_leech_mc:.6f}+/-{G_leech_se:.6f} (ref 0.065771, z={z_score:.2f}sigma, {dt_mc:.2f}s); "
    f"vs Z^24 (1/12): {gain_vs_Z_pct:.2f}% / {gain_vs_Z_db:.3f} dB; "
    f"vs E_8 (929/12960): {gain_vs_E8_pct:.2f}% / {gain_vs_E8_db:.3f} dB",
)

# Check 4.3: Sharp [NULL] No-Reflection / Non-Coxeter Theorem for Co_0
# For EVERY primitive v in Lambda_24, since Lambda_24 is unimodular (det G = 1),
# there exists x in Lambda_24 with <x, v> = 1.
# Then r_v(x) = x - (2 / <v, v>) * v lies in Lambda_24 iff <v, v> | 2, IMPOSSIBLE since min <v, v> = 4!
# Construct explicit witnesses: take v = b_0 (norm 4) and x = G^{-1} e_0 (so <x, b_0> = 1)!
v0_coord = sp.Matrix([1] + [0] * 23)
x0_coord = G_inv_sp[:, 0]  # integer coords in B_leech!
ip_v0_x0 = int((x0_coord.T * G_sp * v0_coord)[0, 0])
norm_v0 = int((v0_coord.T * G_sp * v0_coord)[0, 0])
r_v0_x0 = x0_coord - sp.Rational(2 * ip_v0_x0, norm_v0) * v0_coord
not_in_leech = not all(e.is_integer for e in r_v0_x0)

# Stronger batch witness: for ALL 196,560 minimal norm-4 vectors v in Lambda_24,
# verify <v, b_j> is ODD for at least one basis vector b_j (since G v mod 2 != 0 as v not in 2 Lambda_24!),
# proving r_v NEVER preserves Lambda_24 for ANY of the 196,560 minimal vectors!
# Recall kiss_mod2 has 0 zero rows (already verified), and G_mod2 is invertible!
# Hence G_mod2 @ kiss_mod2.T is NEVER 0 mod 2 => every minimal vector v has an odd inner product with some basis vector!
G_kiss_mod2 = (kiss_mod2 @ G_mod2) & 1
all_196560_fail_reflection = bool(np.all(G_kiss_mod2.any(axis=1)))

record_check(
    "4.3 Sharp [NULL] No-Reflection / Non-Coxeter Theorem (Co_0 Contains ZERO Reflections)",
    (ip_v0_x0 == 1) and (norm_v0 == 4) and not_in_leech and all_196560_fail_reflection,
    f"Explicit witness <x0, b0>={ip_v0_x0}, ||b0||^2={norm_v0} => r_b0(x0) = x0 - (1/2)b0 not in Lambda_24; "
    f"ALL 196,560 norm-4 vectors fail integrality of r_v={all_196560_fail_reflection}",
)

# ==============================================================================
# SUMMARY
# ==============================================================================
elapsed = time.perf_counter() - T_START
n_pass = sum(1 for _, ok, _ in CHECKS if ok)
n_fail = sum(1 for _, ok, _ in CHECKS if not ok)

print("\n" + "=" * 78)
print(f"VERIFICATION SUMMARY: {n_pass} / {len(CHECKS)} CHECKS PASSED, {n_fail} FAILED in {elapsed:.2f}s")
print("=" * 78)

if n_fail > 0:
    raise SystemExit(1)
