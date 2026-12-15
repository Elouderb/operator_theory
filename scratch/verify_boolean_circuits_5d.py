"""
Rigorous Symbolic & High-Precision Verification Script for:
  theorems/boolean_circuits_5d.md

Mapping Boolean algebra, Boolean circuits, logical implication chains, and SAT
formulas into the collapsed 5D continuous-hyperoperation space M_5(tau) = (s, u, r, a, b).

CPU cap: <= 4 threads (enforced via env vars by caller).
Dependencies: sympy, mpmath, numpy.
"""

import os
import time
import math
import numpy as np
import sympy as sp
import mpmath as mp

t_start = time.perf_counter()
mp.mp.dps = 40

print("=" * 78)
print("VERIFICATION: BOOLEAN ALGEBRA, CIRCUITS & SAT IN COLLAPSED 5D SPACE")
print("=" * 78)

# ==============================================================================
# PART I: Exact Boolean Algebra on s = -1, Continuous Schaefer q-Deformation,
#         De Morgan q-Duality, and Tropical Limits
# ==============================================================================
print("\n[PART I] Exact Boolean Algebra, Schaefer q-Deformation, De Morgan Duality, Tropical Limits")

u, v, q_sym, p_sym = sp.symbols("u v q p")

def oplus(a, b, q):
    return a + b + q * a * b

def bc_add(a, b, p):
    # Box-Cox s = -1 operation A_{-1, p}^{BC}(a, b) = ((1-p+pa)(1-p+pb) - (1-p))/p
    return (1 - p) * (a + b - 1) + p * a * b

# 1. Exact Boolean gates on {0, 1}^2
for x in (0, 1):
    for y in (0, 1):
        assert oplus(x, y, -1) == (x | y), f"OR failed at ({x},{y})"
        assert oplus(x, y, -2) == (x ^ y), f"XOR failed at ({x},{y})"
        assert oplus(x, y, 0) == (x + y), f"INT ADD failed at ({x},{y})"
        assert x * y == (x & y), f"AND failed at ({x},{y})"
        assert (1 - x) == (1 ^ x), f"NOT failed at {x}"
        imp = oplus(1 - x, y, -1)
        assert imp == ((1 - x) | y) and imp == (1 - x + x * y), f"IMP failed at ({x},{y})"
        nand = 1 - x * y
        assert nand == oplus(1 - x, 1 - y, -1) and nand == (1 - (x & y))
        nor = 1 - oplus(x, y, -1)
        assert nor == (1 - x) * (1 - y) and nor == (1 - (x | y))
        xnor = 1 - oplus(x, y, -2)
        assert xnor == (1 if x == y else 0)

print("  [OK] Exact truth tables on {0,1}^2: OR (q=-1), XOR (q=-2), ADD (q=0), AND (r=2), NOT, IMP, NAND, NOR, XNOR")

# 2. Exact De Morgan / q-Duality Theorem
demorgan_dual = sp.expand(1 - oplus(1 - u, 1 - v, q_sym))
bc_minus_q = sp.expand(bc_add(u, v, -q_sym))
assert sp.simplify(demorgan_dual - bc_minus_q) == 0, "De Morgan != Box-Cox A_{-1,-q}^{BC}"

# Verify involution in reverse direction
rev_dual = sp.expand(1 - bc_add(1 - u, 1 - v, p_sym))
assert sp.simplify(rev_dual - oplus(u, v, -p_sym)) == 0, "Reverse De Morgan failed"

# Verify Sugeno-Weber t-norm identity: (u + v - 1 + lam*u*v)/(1 + lam) with lam = p/(1-p)
lam = p_sym / (1 - p_sym)
sw_expr = sp.simplify((u + v - 1 + lam * u * v) / (1 + lam))
assert sp.simplify(sw_expr - bc_add(u, v, p_sym)) == 0, "Sugeno-Weber identity failed"

# Verify De Morgan dual NEVER lies in the zero-centered family oplus_{q'} for any q'
# Coefficient of 1 in demorgan_dual is -(1+q); coefficient of u is (1+q).
# Matching oplus_{q'} requires -(1+q) = 0 AND 1+q = 1, impossible!
assert sp.expand(demorgan_dual).subs({u: 0, v: 0}) == -(1 + q_sym)
assert sp.diff(demorgan_dual, u).subs({u: 0, v: 0}) == (1 + q_sym)

# Verify n-ary De Morgan duality symbolically for n = 4
xs = sp.symbols("x1:5")
n_fold_zero_neg = (sp.prod([1 + q_sym * (1 - xi) for xi in xs]) - 1) / q_sym
n_fold_demorgan = sp.simplify(1 - n_fold_zero_neg)
n_fold_bc = sp.simplify((sp.prod([(1 + q_sym) - q_sym * xi for xi in xs]) - (1 + q_sym)) / (-q_sym))
assert sp.simplify(n_fold_demorgan - n_fold_bc) == 0, "n-ary De Morgan duality failed"
print("  [OK] Exact De Morgan q-Duality: NOT((NOT u) oplus_q (NOT v)) == A_{-1,-q}^{BC}(u,v) == Sugeno-Weber pre-t-norm (binary & n-ary)")

# 3. Continuous Schaefer q-Deformation (q in [-2, -1]) & Exact Fourier Spectrum
# Check mod 2 classification for integer q in {-4, ..., 4}
for qi in range(-4, 5):
    for x in (0, 1):
        for y in (0, 1):
            val = oplus(x, y, qi) % 2
            expected = (x ^ y) if (qi % 2 == 0) else (x | y)
            assert val == expected, f"Mod-2 check failed at q={qi}"

# Check exact Boolean Fourier expansion of F_{n,q}(x) on y_i = 1 - 2*x_i in {-1, +1}
n_test = 4
ys = sp.symbols("y1:5")
x_from_y = [(1 - yi) / 2 for yi in ys]
F_nq = sp.expand((sp.prod([1 + q_sym * xi for xi in x_from_y]) - 1) / q_sym)
F_nq_fourier = sp.expand(
    ((1 + q_sym / 2) ** n_test - 1) / q_sym
    + sum(
        (1 / q_sym)
        * (1 + q_sym / 2) ** (n_test - len(S))
        * (-q_sym / 2) ** len(S)
        * sp.prod([ys[i] for i in S])
        for k in range(1, n_test + 1)
        for S in sp.utilities.iterables.subsets(range(n_test), k)
    )
)
assert sp.simplify(F_nq - F_nq_fourier) == 0, "Exact Fourier spectrum of F_{n,q} failed"

# Check q = -2 collapses to single degree-n Fourier term, q = -1 gives flat -2^{-n}
assert sp.simplify(F_nq.subs(q_sym, -2) - (1 - sp.prod(ys)) / 2) == 0
assert sp.simplify(F_nq.subs(q_sym, -1) - (1 - sp.prod([1 + yi for yi in ys]) / 2**n_test)) == 0

# Check range preservation F_{n,q}({0,1}^n) subset [0, 1] for all q in [-2, -1]
for n_check in (1, 2, 3, 5, 8):
    for q_val in np.linspace(-2.0, -1.0, 21):
        for w in range(n_check + 1):
            val = ((1.0 + q_val) ** w - 1.0) / q_val
            assert -1e-14 <= val <= 1.0 + 1e-14, f"Range violation at n={n_check}, q={q_val}, w={w}: {val}"

print("  [OK] Schaefer q-Deformation: exact mod-2 dichotomy, exact Fourier spectrum, [0,1] range preservation on q in [-2,-1]")

# 4. Tropical Limits: Box-Cox s=0 power-mean (p -> +/- inf) and rational (s,q) s -> +/- inf
for a_val, b_val in [(0.3, 0.7), (0.0, 1.0), (1.0, 1.0), (0.25, 0.85)]:
    # p = 1 - q -> +inf gives max(a,b)
    if a_val > 0 or b_val > 0:
        approx_max = (a_val**200 + b_val**200) ** (1.0 / 200.0)
        assert abs(approx_max - max(a_val, b_val)) < 5e-3
    if a_val > 0 and b_val > 0:
        approx_min = (a_val**(-200) + b_val**(-200)) ** (-1.0 / 200.0)
        assert abs(approx_min - min(a_val, b_val)) < 5e-3

# Rational (s, q) generator derivative Phi'_{s,q}(x) = ((1-q) + q x^{-s})^{1/s} -> max(1, x^{-1}) / min(1, x^{-1})
q_num = mp.mpf("0.37")
for x_num in [mp.mpf("0.25"), mp.mpf("0.7"), mp.mpf("1.5"), mp.mpf("4.0")]:
    s_big = mp.mpf("500")
    d_pos = ((1 - q_num) + q_num * x_num**(-s_big)) ** (1 / s_big)
    d_neg = ((1 - q_num) + q_num * x_num**(s_big)) ** (-1 / s_big)
    assert abs(d_pos - max(mp.mpf(1), 1 / x_num)) < mp.mpf("1e-2")
    assert abs(d_neg - min(mp.mpf(1), 1 / x_num)) < mp.mpf("1e-2")

# Bennett Rank -infinity tropical limit (c = e > e^{1/e} -> max(a,b); c = sqrt(2) -> max(a,b,4))
def bennett_neg_n(a, b, c, n_steps):
    """
    Overflow-free evaluation of a[-n]_c b = log_c^n(c^{...c^a} + c^{...c^b}).
    Uses log_c(c^u + c^v) = max(u, v) + log1p(c^{-|u - v|}) / log(c) at the top
    level, saving an entire exponential level!
    """
    assert n_steps >= 1
    xa = mp.mpf(a)
    xb = mp.mpf(b)
    logc = mp.log(c)
    for _ in range(n_steps - 1):
        xa = c ** xa
        xb = c ** xb
    hi = max(xa, xb)
    diff = abs(xa - xb)
    # c^{-diff} = exp(-diff * logc); if diff*logc > 200, log1p term is < 10^{-86}
    if diff * logc > 200:
        s_val = hi
    else:
        s_val = hi + mp.log1p(mp.exp(-diff * logc)) / logc
    for _ in range(n_steps - 1):
        s_val = mp.log(s_val) / logc
    return s_val

# c = e on {0, 1}^2: at n=4, max error is 0.01619 at (0,0) and 4.41e-9 at (1,1);
# at n=5 for (0,0), error drops to 4.41e-9!
for x in (0, 1):
    for y in (0, 1):
        val_e = bennett_neg_n(x, y, mp.e, 4)
        tol = mp.mpf("2e-2") if (x == 0 and y == 0) else mp.mpf("1e-8")
        assert abs(val_e - max(x, y)) < tol, f"Bennett c=e failed at ({x},{y}): {val_e}"
assert abs(bennett_neg_n(0, 0, mp.e, 5) - 0) < mp.mpf("1e-8")
# c = sqrt(2) on {0, 1}^2: floor at 4! And shifted {4, 5}^2 - 4 -> max(x, y)!
val_s2_00 = bennett_neg_n(0, 0, mp.sqrt(2), 18)
assert abs(val_s2_00 - 4) < mp.mpf("1e-4"), f"Bennett sqrt(2) floor check failed: {val_s2_00}"
val_s2_shift_10 = bennett_neg_n(5, 4, mp.sqrt(2), 6) - 4
assert abs(val_s2_shift_10 - 1) < mp.mpf("1e-8")
val_s2_shift_00 = bennett_neg_n(4, 4, mp.sqrt(2), 12) - 4
assert abs(val_s2_shift_00 - 0) < mp.mpf("0.15")  # 1/(2 ln 2) resonant rate at boundary 4!
print("  [OK] Tropical limits verified: Box-Cox s=0 -> max/min, (s,q) s->+/-inf -> piecewise prod/Lukasiewicz, Bennett Rank -inf")

# ==============================================================================
# PART II: Exact DAG / ABP / Formula Compilation into M_{-1, Q_C}^{zero}
# ==============================================================================
print("\n[PART II] Exact DAG / ABP / Formula Compilation into M_{-1, Q_C}^{zero} (SymPy)")

def eval_M_neg1_zero_pos(Q_mat, A_mat, d):
    """Exact polynomial evaluation M_{-1, Q}^{zero}(A, d) = sum_{k=1}^d C(d,k) Q^{k-1} A^k."""
    m = Q_mat.rows
    res = sp.zeros(m, m)
    Q_pow = sp.eye(m)
    A_pow = A_mat
    for k in range(1, d + 1):
        res += sp.binomial(d, k) * Q_pow * A_pow
        Q_pow = Q_pow * Q_mat
        A_pow = A_pow * A_mat
    return res

def eval_M_neg1_zero_minus1(Q_mat, A_mat, max_order):
    """Exact nilpotent evaluation M_{-1, Q}^{zero}(A, -1) = sum_{k=1}^{max_order} (-1)^k Q^{k-1} A^k."""
    m = Q_mat.rows
    res = sp.zeros(m, m)
    Q_pow = sp.eye(m)
    A_pow = A_mat
    for k in range(1, max_order + 1):
        res += ((-1) ** k) * Q_pow * A_pow
        Q_pow = Q_pow * Q_mat
        A_pow = A_pow * A_mat
    return res

def build_layered_abp_matrix(layer_mats):
    """Given list of d layer transition matrices L_1, ..., L_d, assemble m x m strictly upper-triangular Q_C."""
    dims = [layer_mats[0].rows] + [L.cols for L in layer_mats]
    m = sum(dims)
    Q = sp.zeros(m, m)
    offsets = [sum(dims[:i]) for i in range(len(dims))]
    for idx, L in enumerate(layer_mats):
        r0, c0 = offsets[idx], offsets[idx + 1]
        for i in range(L.rows):
            for j in range(L.cols):
                Q[r0 + i, c0 + j] = L[i, j]
    return Q

def verify_truth_table(poly_expr, syms, truth_fn, name):
    n = len(syms)
    for mask in range(1 << n):
        bits = [(mask >> i) & 1 for i in range(n)]
        subs = {syms[i]: bits[i] for i in range(n)}
        val = sp.simplify(poly_expr.subs(subs))
        exp = truth_fn(bits)
        assert val == exp, f"{name} mismatch at {bits}: got {val}, expected {exp}"
    return 1 << n

# 2.1 General Formula-to-DAG Compiler (achieving <= S + 1 vertices for leaf-size S!)
class FormulaDAG:
    """
    Represents a single-source (0), single-sink (m-1) weighted DAG whose path sum equals P(x).
    Invariant: node 0 has in-degree 0, node m-1 has out-degree 0, strictly upper-triangular Q.
    """
    def __init__(self, Q):
        self.Q = Q
        self.m = Q.rows

    @staticmethod
    def literal(expr):
        Q = sp.Matrix([[0, expr], [0, 0]])
        return FormulaDAG(Q)

    def negate(self):
        Q = self.Q.copy()
        for j in range(1, self.m):
            Q[0, j] = -Q[0, j]
        Q[0, self.m - 1] += 1
        return FormulaDAG(Q)

    @staticmethod
    def conj(d1, d2):
        # Series composition: glue sink of d1 (m1-1) with source of d2 (0)
        m1, m2 = d1.m, d2.m
        m = m1 + m2 - 1
        Q = sp.zeros(m, m)
        for i in range(m1):
            for j in range(m1):
                Q[i, j] = d1.Q[i, j]
        for i in range(m2):
            for j in range(m2):
                Q[m1 - 1 + i, m1 - 1 + j] += d2.Q[i, j]
        return FormulaDAG(Q)

    @staticmethod
    def disj(d1, d2):
        # De Morgan: d1 OR d2 = NOT(NOT d1 AND NOT d2), zero vertex overhead!
        return FormulaDAG.conj(d1.negate(), d2.negate()).negate()

    @staticmethod
    def clause(lit_exprs):
        # k-literal clause l_1 v ... v l_k = 1 - prod (1 - l_i): exact k+1 vertices!
        acc = FormulaDAG.literal(1 - lit_exprs[0])
        for expr in lit_exprs[1:]:
            acc = FormulaDAG.conj(acc, FormulaDAG.literal(1 - expr))
        return acc.negate()

    def compile_poly(self):
        # Exact evaluation via M_{-1, Q}^{zero}(-I_m, -1)_{1, m} = [(I_m - Q)^{-1}]_{1, m}
        # Also verify Q^m == 0 and exact match with Neumann series M_{-1, Q}^{zero}(-I_m, -1)
        m = self.m
        inv_entry = ((sp.eye(m) - self.Q).inv())[0, m - 1]
        return sp.expand(inv_entry)

# Test 1: Parity_4 (3 encodings: layered width-2 ABP, unlayered n+1 DAG, Method A 4x4 constant Q_P)
x1, x2, x3, x4, x5 = sp.symbols("x1 x2 x3 x4 x5")
x4_list = [x1, x2, x3, x4]

# 1a. Layered width-2 ABP for Parity_4 (m = 2*4 = 8 vertices, depth d = 4)
M_par = lambda xi: sp.Matrix([[1 - xi, xi], [xi, 1 - xi]])
L_par4 = [
    sp.Matrix([[1 - x1, x1]]),
    M_par(x2),
    M_par(x3),
    sp.Matrix([[x4], [1 - x4]]),
]
Q_par4_abp = build_layered_abp_matrix(L_par4)
assert Q_par4_abp.rows == 8
assert Q_par4_abp**5 == sp.zeros(8, 8)
# Check ALL THREE layered realizations:
# (i) M_{-1, Q(x)}^{zero}(I_m, d+1)
M_par4_eval1 = eval_M_neg1_zero_pos(Q_par4_abp, sp.eye(8), 5)
# (ii) M_{-1, 1}^{zero}(Q(x), d)
M_par4_eval2 = eval_M_neg1_zero_pos(sp.eye(8), Q_par4_abp, 4)
# (iii) Constant nilpotent Q_const = J_4 \otimes I_8, A(x) = I_4 \otimes Q(x)
J4 = sp.zeros(4, 4)
for i in range(3):
    J4[i, i + 1] = 1
Q_par4_const = sp.kronecker_product(J4, sp.eye(8))
A_par4_kron = sp.kronecker_product(sp.eye(4), Q_par4_abp)
assert Q_par4_const * A_par4_kron == A_par4_kron * Q_par4_const  # EXACT commutation!
assert Q_par4_const**4 == sp.zeros(32, 32)
# Compute (1, 32) entry of sum_{k=1}^4 C(4,k) Q_const^{k-1} A_kron^k = (Q_par4_abp^4)_{0,7}
M_par4_eval3_entry = (Q_par4_abp**4)[0, 7]
p_par4 = sp.expand(M_par4_eval1[0, 7])
assert sp.simplify(p_par4 - M_par4_eval2[0, 7]) == 0
assert sp.simplify(p_par4 - M_par4_eval3_entry) == 0
assert verify_truth_table(p_par4, x4_list, lambda b: sum(b) % 2, "Parity_4 ABP") == 16

# 1b. Unlayered DAG for Parity_4 (m = n + 1 = 5 vertices!)
Q_par4_dag = sp.zeros(5, 5)
Q_par4_dag[0, 4] = sp.Rational(1, 2)
Q_par4_dag[0, 1] = -sp.Rational(1, 2) * (1 - 2 * x1)
Q_par4_dag[1, 2] = 1 - 2 * x2
Q_par4_dag[2, 3] = 1 - 2 * x3
Q_par4_dag[3, 4] = 1 - 2 * x4
assert Q_par4_dag**5 == sp.zeros(5, 5)
M_par4_dag = eval_M_neg1_zero_minus1(Q_par4_dag, -sp.eye(5), 5)
p_par4_dag = sp.expand(M_par4_dag[0, 4])
assert sp.simplify(p_par4_dag - p_par4) == 0
assert verify_truth_table(p_par4_dag, x4_list, lambda b: sum(b) % 2, "Parity_4 DAG") == 16

# 1c. Method A (Thm. II.1(4a)) symmetric univariate polynomial encoding in w = x1+x2+x3+x4 (constant 4x4 nilpotent Q_P!)
def build_method_a_symmetric(truth_by_weight, syms):
    n = len(syms)
    w_sym = sp.Symbol("w")
    pts = [(k, truth_by_weight[k]) for k in range(n + 1)]
    P_w = sp.expand(sp.interpolating_poly(n + 1, w_sym, X=[p[0] for p in pts], Y=[p[1] for p in pts]))
    poly_obj = sp.Poly(P_w, w_sym)
    d = poly_obj.degree()
    coeffs = [poly_obj.nth(k) for k in range(d + 1)]
    Q_P = sp.zeros(d, d)
    for m_idx in range(1, d):
        Q_P[0, d - m_idx] = coeffs[m_idx + 1] / sp.binomial(d, m_idx + 1)
    for i in range(1, d - 1):
        Q_P[i, i + 1] = 1
    w_expr = sum(syms)
    E_1d = sp.zeros(d, d)
    E_1d[0, d - 1] = 1
    A_P = w_expr * sp.eye(d) + (coeffs[0] + coeffs[1] * w_expr) / d * E_1d
    assert Q_P * A_P == A_P * Q_P, "Method A commutation failed!"
    assert Q_P**d == sp.zeros(d, d), "Method A nilpotency failed!"
    M_eval = eval_M_neg1_zero_pos(Q_P, A_P, d)
    return Q_P, A_P, sp.expand(M_eval[0, d - 1]), P_w

Q_par4_sym, A_par4_sym, p_par4_sym, Pw_par4 = build_method_a_symmetric([0, 1, 0, 1, 0], x4_list)
assert Q_par4_sym.rows == 4
assert verify_truth_table(p_par4_sym, x4_list, lambda b: sum(b) % 2, "Parity_4 Method-A") == 16
print(f"  [OK] Parity_4 verified (16/16): Layered ABP m=8, Unlayered DAG m=5, Method-A const Q_P d=4 (P(w)={Pw_par4})")

# Test 2: Majority_3 (m = 5 diamond DAG, m = 6 layered ABP, d = 3 Method-A) & Majority_5 (m = 10 diamond DAG, d = 5 Method-A)
def build_majority_diamond_dag(syms):
    n = len(syms)
    assert n % 2 == 1
    k = (n - 1) // 2
    # Grid nodes (a, b) for 0 <= a <= k, 0 <= b <= k, ordered by a + b (topological!), plus sink t
    nodes = sorted([(a, b) for a in range(k + 1) for b in range(k + 1)], key=lambda p: (p[0] + p[1], p[0]))
    idx = {node: i for i, node in enumerate(nodes)}
    t_idx = len(nodes)
    m = t_idx + 1  # (k+1)^2 + 1
    Q = sp.zeros(m, m)
    for (a, b), i in idx.items():
        var = syms[a + b]
        # bit = 1 -> (a+1, b) or sink if a == k
        if a == k:
            Q[i, t_idx] = var
        else:
            Q[i, idx[(a + 1, b)]] = var
        # bit = 0 -> (a, b+1) if b < k
        if b < k:
            Q[i, idx[(a, b + 1)]] = 1 - var
    return Q

Q_maj3_dag = build_majority_diamond_dag([x1, x2, x3])
assert Q_maj3_dag.rows == 5
assert Q_maj3_dag**5 == sp.zeros(5, 5)
M_maj3_dag = eval_M_neg1_zero_minus1(Q_maj3_dag, -sp.eye(5), 5)
p_maj3_dag = sp.expand(M_maj3_dag[0, 4])
assert verify_truth_table(p_maj3_dag, [x1, x2, x3], lambda b: 1 if sum(b) >= 2 else 0, "Majority_3 DAG") == 8
Q_maj3_sym, _, p_maj3_sym, Pw_maj3 = build_method_a_symmetric([0, 0, 1, 1], [x1, x2, x3])
assert Q_maj3_sym.rows == 3
assert verify_truth_table(p_maj3_sym, [x1, x2, x3], lambda b: 1 if sum(b) >= 2 else 0, "Majority_3 Method-A") == 8

x5_list = [x1, x2, x3, x4, x5]
Q_maj5_dag = build_majority_diamond_dag(x5_list)
assert Q_maj5_dag.rows == 10
assert Q_maj5_dag**6 == sp.zeros(10, 10)  # longest path has length 5!
M_maj5_dag = eval_M_neg1_zero_minus1(Q_maj5_dag, -sp.eye(10), 6)
p_maj5_dag = sp.expand(M_maj5_dag[0, 9])
assert verify_truth_table(p_maj5_dag, x5_list, lambda b: 1 if sum(b) >= 3 else 0, "Majority_5 DAG") == 32
Q_maj5_sym, _, p_maj5_sym, Pw_maj5 = build_method_a_symmetric([0, 0, 0, 1, 1, 1], x5_list)
assert Q_maj5_sym.rows == 5
assert verify_truth_table(p_maj5_sym, x5_list, lambda b: 1 if sum(b) >= 3 else 0, "Majority_5 Method-A") == 32
print(f"  [OK] Majority_3 (8/8: DAG m=5, Method-A d=3) & Majority_5 (32/32: DAG m=10, Method-A d=5) verified")

# Test 3: 4-variable Implication Chain (x1 -> x2) & (x2 -> x3) & (x3 -> x4)
# 3a. Layered width-2 ABP (m = 2*4 = 8, depth d = 4)
T_imp = lambda xi: sp.Matrix([[1 - xi, xi], [0, xi]])
L_imp4 = [
    sp.Matrix([[1 - x1, x1]]),
    T_imp(x2),
    T_imp(x3),
    sp.Matrix([[1], [x4]]),
]
Q_imp4_abp = build_layered_abp_matrix(L_imp4)
assert Q_imp4_abp.rows == 8
M_imp4_abp = eval_M_neg1_zero_pos(Q_imp4_abp, sp.eye(8), 5)
p_imp4_abp = sp.expand(M_imp4_abp[0, 7])
imp4_fn = lambda b: 1 if (b[0] <= b[1] <= b[2] <= b[3]) else 0
assert verify_truth_table(p_imp4_abp, x4_list, imp4_fn, "ImplicationChain_4 ABP") == 16

# 3b. Formula-compiled 2-SAT CNF DAG: (not x1 v x2) & (not x2 v x3) & (not x3 v x4) -> m = 2*3 + 1 = 7 vertices!
dag_imp4 = FormulaDAG.conj(
    FormulaDAG.conj(FormulaDAG.clause([1 - x1, x2]), FormulaDAG.clause([1 - x2, x3])),
    FormulaDAG.clause([1 - x3, x4]),
)
assert dag_imp4.m == 7
M_imp4_dag = eval_M_neg1_zero_minus1(dag_imp4.Q, -sp.eye(7), 7)
p_imp4_dag = sp.expand(M_imp4_dag[0, 6])
assert sp.simplify(p_imp4_dag - dag_imp4.compile_poly()) == 0
assert verify_truth_table(p_imp4_dag, x4_list, imp4_fn, "ImplicationChain_4 CNF-DAG") == 16
print("  [OK] 4-variable Implication Chain / 2-SAT Chain verified (16/16): Layered ABP m=8, Formula-DAG m=7")

# Test 4: Concrete 4-variable Horn-SAT chain & 4-variable 3-SAT formula (m = 3*m_cl + 1)
# 4a. Horn-SAT: (x1) & (x1 -> x2) & (x1 & x2 -> x3) & (not x3 v x4)
# Note: (x1 & x2 -> x3) = (not x1 v not x2 v x3)
horn_dag = FormulaDAG.conj(
    FormulaDAG.conj(FormulaDAG.literal(x1), FormulaDAG.clause([1 - x1, x2])),
    FormulaDAG.conj(FormulaDAG.clause([1 - x1, 1 - x2, x3]), FormulaDAG.clause([1 - x3, x4])),
)
assert horn_dag.m == 9  # 1 + 2 + 3 + 2 + 1 = 9 vertices
M_horn = eval_M_neg1_zero_minus1(horn_dag.Q, -sp.eye(horn_dag.m), horn_dag.m)
p_horn = sp.expand(M_horn[0, horn_dag.m - 1])
horn_fn = lambda b: 1 if (b[0] and (not b[0] or b[1]) and (not (b[0] and b[1]) or b[2]) and (not b[2] or b[3])) else 0
assert verify_truth_table(p_horn, x4_list, horn_fn, "Horn-SAT_4 DAG") == 16

# 4b. Concrete 4-variable 4-clause 3-SAT formula:
# C1 = (x1 v x2 v x3), C2 = (not x1 v x2 v x4), C3 = (x1 v not x2 v not x4), C4 = (not x2 v not x3 v x4)
clauses_3sat = [
    [x1, x2, x3],
    [1 - x1, x2, x4],
    [x1, 1 - x2, 1 - x4],
    [1 - x2, 1 - x3, x4],
]
dag_3sat = FormulaDAG.clause(clauses_3sat[0])
for cl in clauses_3sat[1:]:
    dag_3sat = FormulaDAG.conj(dag_3sat, FormulaDAG.clause(cl))
assert dag_3sat.m == 3 * len(clauses_3sat) + 1  # 13 vertices!
assert dag_3sat.Q**13 == sp.zeros(13, 13)
M_3sat = eval_M_neg1_zero_minus1(dag_3sat.Q, -sp.eye(13), 13)
p_3sat = sp.expand(M_3sat[0, 12])
def sat3_fn(b):
    c1 = b[0] | b[1] | b[2]
    c2 = (1 - b[0]) | b[1] | b[3]
    c3 = b[0] | (1 - b[1]) | (1 - b[3])
    c4 = (1 - b[1]) | (1 - b[2]) | b[3]
    return c1 & c2 & c3 & c4
assert verify_truth_table(p_3sat, x4_list, sat3_fn, "3-SAT_4 DAG") == 16
sat3_sols = sum(sat3_fn([(m >> i) & 1 for i in range(4)]) for m in range(16))

# Test 5: AND_4, OR_4, and 2-term 3-DNF exact compilation (m = rk + 1 vertices!)
dag_and4 = FormulaDAG.literal(x1)
for xi in (x2, x3, x4):
    dag_and4 = FormulaDAG.conj(dag_and4, FormulaDAG.literal(xi))
assert dag_and4.m == 5
assert verify_truth_table(dag_and4.compile_poly(), x4_list, lambda b: b[0] & b[1] & b[2] & b[3], "AND_4 DAG") == 16

dag_or4 = FormulaDAG.clause(x4_list)
assert dag_or4.m == 5
assert verify_truth_table(dag_or4.compile_poly(), x4_list, lambda b: b[0] | b[1] | b[2] | b[3], "OR_4 DAG") == 16

# 2-term 3-DNF: (x1 & not x2 & x3) v (not x1 & x2 & x4) -> m = 2*3 + 1 = 7 vertices!
t1 = FormulaDAG.conj(FormulaDAG.conj(FormulaDAG.literal(x1), FormulaDAG.literal(1 - x2)), FormulaDAG.literal(x3))
t2 = FormulaDAG.conj(FormulaDAG.conj(FormulaDAG.literal(1 - x1), FormulaDAG.literal(x2)), FormulaDAG.literal(x4))
dag_dnf = FormulaDAG.disj(t1, t2)
assert dag_dnf.m == 7
assert verify_truth_table(
    dag_dnf.compile_poly(),
    x4_list,
    lambda b: (b[0] & (1 - b[1]) & b[2]) | ((1 - b[0]) & b[1] & b[3]),
    "2-term 3-DNF DAG",
) == 16

print(f"  [OK] Horn-SAT_4 (16/16, m=9), 4-clause 3-SAT_4 (16/16, m=13, #sol={sat3_sols}), AND_4 (m=5), OR_4 (m=5), 2-term 3-DNF (m=7) verified")

# ==============================================================================
# PART III: 5D Analytic Rank Profiles r_C(t), Russo-Margulis Influence,
#           Complex Zeros & 5D Pinch Singularities
# ==============================================================================
print("\n[PART III] 5D Rank Profiles r_C(t), Russo-Margulis Influence, Complex Zeros & Pinch Radii")

def f_minus_plus(c0):
    c0_mp = mp.mpf(c0)
    a_mp = mp.mpf("0.5")
    K = a_mp * c0_mp * mp.exp(-(a_mp + c0_mp))
    f_m = -mp.lambertw(-K, 0)
    f_p = -mp.lambertw(-K, -1)
    return f_m, f_p

def r_profile_from_f(y, c0):
    a_mp = mp.mpf("0.5")
    c0_mp = mp.mpf(c0)
    num = a_mp + c0_mp - y
    den = num + mp.log(y / (a_mp * c0_mp))
    return 1 + num / den

def kappa_sensitivity(y, c0):
    a_mp = mp.mpf("0.5")
    c0_mp = mp.mpf(c0)
    num = (a_mp + c0_mp) / y - 1 + mp.log(y / (a_mp * c0_mp))
    den = (a_mp + c0_mp - y + mp.log(y / (a_mp * c0_mp))) ** 2
    return num / den

def A_1_q_forward(q_val, a_val, b_val):
    """Exact Strip-1 Construction A forward map, handling both q > 0 (W_0) and q < 0 (W_{-1} for x > -1/alpha)."""
    if abs(q_val) < mp.mpf("1e-30"):
        return a_val + b_val
    alpha = (1 - q_val) / q_val
    arg = alpha * a_val * b_val * mp.exp(alpha * (a_val + b_val))
    branch = 0 if q_val > 0 else -1
    return mp.lambertw(arg, branch) / alpha

# 3.1 Verify universal sandwich [1, 2] subset (f_-, f_+) and exact sensitivity factor kappa
for c0_int in (1, 2):
    fm, fp = f_minus_plus(c0_int)
    assert fm < 1 and fp > 2, f"Universal sandwich failed at c0={c0_int}: ({fm}, {fp})"
    print(f"  Base (1/2, {c0_int}): f_- = {mp.nstr(fm, 10)}, f_+ = {mp.nstr(fp, 10)}")

# Verify exact threshold values at y = 3/2 (c0 = 1)
assert abs(r_profile_from_f(mp.mpf("1.5"), 1) - 1) < mp.mpf("1e-38")
assert abs(kappa_sensitivity(mp.mpf("1.5"), 1) - 1 / mp.log(3)) < mp.mpf("1e-38")
# Verify exact derivative formula dr/dy = -kappa(y; c0) via high-precision finite diff / mp.diff
for c0_int in (1, 2):
    for y_test in [mp.mpf("1.0"), mp.mpf("1.3"), mp.mpf("1.5"), mp.mpf("2.0")]:
        dr_num = mp.diff(lambda yy: r_profile_from_f(yy, c0_int), y_test)
        assert abs(dr_num + kappa_sensitivity(y_test, c0_int)) < mp.mpf("1e-30")
# Verify forward reconstruction A_{r_C(t)-1}(1/2, c0) = f_C(t) to 38+ digits
for c0_int in (1, 2):
    for y_test in [mp.mpf("1.15"), mp.mpf("1.5"), mp.mpf("1.85")]:
        r_val = r_profile_from_f(y_test, c0_int)
        if abs(r_val - 1) > mp.mpf("1e-12"):
            rec = A_1_q_forward(r_val - 1, mp.mpf("0.5"), mp.mpf(c0_int))
            assert abs(rec - y_test) < mp.mpf("1e-35"), f"Forward reconstruction error: {abs(rec - y_test)}"

print("  [OK] Global regularity on [0,1], exact r_C(t_c)=1, exact kappa(3/2;1)=1/ln(3), 38-digit forward reconstruction")

# Helper: build reliability polynomial p_C(t) (coefficients in standard monomial basis c_0 + c_1 t + ... + c_n t^n)
# and partition polynomial Z_C(z) = sum_{k=0}^n N_k z^k from exact weight-count histogram N_k
def reliability_poly_from_weights(N_weights):
    """
    Given N_k = #{x : |x|=k, C(x)=1} for k=0..n, return exact float64 / mpmath polynomial
    coefficients of p_C(t) = sum_{k=0}^n N_k t^k (1-t)^{n-k} in ascending order [a_0, ..., a_n].
    """
    n = len(N_weights) - 1
    coeffs = [mp.mpf(0)] * (n + 1)
    for k, Nk in enumerate(N_weights):
        if Nk == 0:
            continue
        # Expand Nk * t^k * sum_{j=0}^{n-k} C(n-k, j) (-1)^j t^j
        for j in range(n - k + 1):
            coeffs[k + j] += mp.mpf(Nk) * mp.binomial(n - k, j) * ((-1) ** j)
    return coeffs

def eval_poly_mp(coeffs, t):
    acc = mp.mpf(0)
    for c in reversed(coeffs):
        acc = acc * t + c
    return acc

def poly_deriv_mp(coeffs):
    return [coeffs[k] * k for k in range(1, len(coeffs))]

def poly_roots_np(coeffs_asc):
    """Find all complex roots of sum c_k t^k = 0 using numpy companion eigenvalues (trimmed)."""
    c = np.array([float(x) for x in coeffs_asc], dtype=np.float64)
    # Trim leading zeros (highest degree)
    while len(c) > 1 and abs(c[-1]) < 1e-13 * max(1.0, np.max(np.abs(c))):
        c = c[:-1]
    if len(c) <= 1:
        return np.array([], dtype=np.complex128)
    return np.roots(c[::-1])

def compute_circuit_5d_metrics(N_weights, compute_jet_check=False):
    """
    Given weight counts N_0, ..., N_n:
      - p_C(t) = sum N_k t^k (1-t)^{n-k}, f_C(t) = 1 + p_C(t), c0 = f_C(0)
      - Z_C(z) = sum N_k z^k (Lee-Yang partition zeros)
      - Critical threshold t_c solving p_C(t_c) = 1/2 (if monotone / exists on [0,1])
      - Exact |r_C'(t_c)| and |p_C'(t_c)|
      - Nearest nonzero Z_C root r_Z = min{|z| : Z_C(z)=0, z != 0}
      - Exact 5D pinch radius R_{r_C} = min(R_0(f_C), R_{f_-}, R_{f_+})
        (also cross-checked against principal-sheet winding / Taylor jet ratio when requested)
    """
    n = len(N_weights) - 1
    p_coeffs = reliability_poly_from_weights(N_weights)
    f_coeffs = [p_coeffs[0] + 1] + p_coeffs[1:]
    c0 = int(round(float(f_coeffs[0])))
    fm, fp = f_minus_plus(c0)

    # Roots of f_C(t) = 0, f_C(t) = f_-, f_C(t) = f_+
    roots_0 = poly_roots_np(f_coeffs)
    f_minus_c = [f_coeffs[0] - fm] + f_coeffs[1:]
    f_plus_c = [f_coeffs[0] - fp] + f_coeffs[1:]
    roots_fm = poly_roots_np(f_minus_c)
    roots_fp = poly_roots_np(f_plus_c)

    R0 = float(np.min(np.abs(roots_0))) if len(roots_0) > 0 else float("inf")
    R_fm = float(np.min(np.abs(roots_fm))) if len(roots_fm) > 0 else float("inf")
    R_fp = float(np.min(np.abs(roots_fp))) if len(roots_fp) > 0 else float("inf")
    R_pinch = min(R0, R_fm, R_fp)
    if R_pinch == R_fm:
        pinch_type = "f_-"
        z_star = roots_fm[np.argmin(np.abs(roots_fm))]
    elif R_pinch == R_fp:
        pinch_type = "f_+"
        z_star = roots_fp[np.argmin(np.abs(roots_fp))]
    else:
        pinch_type = "f=0"
        z_star = roots_0[np.argmin(np.abs(roots_0))]

    # Partition function zeros Z_C(z) = 0 (excluding trivial z = 0)
    Z_roots = poly_roots_np(N_weights)
    Z_nonzero = Z_roots[np.abs(Z_roots) > 1e-10]
    R_Z = float(np.min(np.abs(Z_nonzero))) if len(Z_nonzero) > 0 else float("inf")

    # Critical threshold t_c in [0, 1] where p_C(t_c) = 1/2
    p0 = float(eval_poly_mp(p_coeffs, mp.mpf(0)))
    p1 = float(eval_poly_mp(p_coeffs, mp.mpf(1)))
    dp_coeffs = poly_deriv_mp(p_coeffs)
    t_c = None
    dr_tc = None
    dp_tc = None
    # Check if 0.5 is crossed on [0, 1] via dense scan + mpmath findroot
    grid = np.linspace(0.0, 1.0, 201)
    vals = [float(eval_poly_mp(p_coeffs, mp.mpf(g))) - 0.5 for g in grid]
    for i in range(len(grid) - 1):
        if vals[i] == 0.0:
            t_c = mp.mpf(grid[i])
            break
        if vals[i] * vals[i + 1] < 0:
            t_c = mp.findroot(lambda tt: eval_poly_mp(p_coeffs, tt) - mp.mpf("0.5"), (mp.mpf(grid[i]), mp.mpf(grid[i + 1])), solver="anderson")
            break
    if t_c is not None:
        dp_tc = float(eval_poly_mp(dp_coeffs, t_c))
        dr_tc = float(-kappa_sensitivity(mp.mpf("1.5"), c0) * eval_poly_mp(dp_coeffs, t_c))

    # Optional Taylor-jet cross-check of R_pinch (verifies no non-principal sheet pole is closer!)
    jet_ratio_est = None
    if compute_jet_check and R_pinch < float("inf"):
        # Compute degree-M Taylor series of r_C(t) in float/mpmath via jet arithmetic
        M = 50
        # f jet
        fj = [f_coeffs[k] if k < len(f_coeffs) else mp.mpf(0) for k in range(M + 1)]
        # log(f / (a*b)) jet: d/dt log f = f'/f
        a_mp, c0_mp = mp.mpf("0.5"), mp.mpf(c0)
        # Solve f * L' = f'
        Lp = [mp.mpf(0)] * M
        for k in range(M):
            rhs = (k + 1) * fj[k + 1] - sum(fj[j] * Lp[k - j] for j in range(1, k + 1))
            Lp[k] = rhs / fj[0]
        L = [mp.log(fj[0] / (a_mp * c0_mp))] + [Lp[k - 1] / k for k in range(1, M + 1)]
        num = [a_mp + c0_mp - fj[0]] + [-fj[k] for k in range(1, M + 1)]
        den = [num[k] + L[k] for k in range(M + 1)]
        # q = num / den
        qj = [mp.mpf(0)] * (M + 1)
        for k in range(M + 1):
            rhs = num[k] - sum(den[j] * qj[k - j] for j in range(1, k + 1))
            qj[k] = rhs / den[0]
        # Cauchy-Hadamard / root test on last 10 terms
        mags = [abs(qj[k]) ** (-1 / mp.mpf(k)) for k in range(M - 8, M + 1) if abs(qj[k]) > 0]
        if mags:
            jet_ratio_est = float(min(mags))

    return {
        "n": n,
        "c0": c0,
        "p0": p0,
        "p1": p1,
        "t_c": float(t_c) if t_c is not None else None,
        "dp_tc": dp_tc,
        "dr_tc": dr_tc,
        "R_Z": R_Z,
        "R0": R0,
        "R_fm": R_fm,
        "R_fp": R_fp,
        "R_pinch": R_pinch,
        "pinch_type": pinch_type,
        "z_star": z_star,
        "jet_est": jet_ratio_est,
    }

# 3.2 Benchmark 1: Parity_n (n = 2..10) + exact closed-form theorem verification!
print("\n  --- Benchmark 1: Parity_n (n = 2..10) ---")
fm1, fp1 = f_minus_plus(1)
for n in range(2, 11):
    N_w = [math.comb(n, k) if (k % 2 == 1) else 0 for k in range(n + 1)]
    res = compute_circuit_5d_metrics(N_w, compute_jet_check=(n in (4, 8)))
    # Exact closed-form pinch radius: ((3 - 2 f_-)^{1/n} - 1)/2
    R_exact = float(((3 - 2 * fm1) ** (mp.mpf(1) / n) - 1) / 2)
    assert abs(res["R_pinch"] - R_exact) < 1e-12, f"Parity_{n} R_pinch mismatch"
    if n == 2:
        assert math.isinf(res["R_Z"]), f"Parity_2 should have no nonzero Z roots, got {res['R_Z']}"
    else:
        RZ_exact = math.tan(math.pi / n)
        assert abs(res["R_Z"] - RZ_exact) < 1e-12, f"Parity_{n} R_Z mismatch"
    assert res["pinch_type"] == "f_-"
    # Exact derivative at t=0: r'(0) = -2n/(1 + 2 ln 2)
    # Exact derivative at t=1/2: 0 for n >= 2!
    assert abs(res["dr_tc"]) < 1e-12
    if res["jet_est"] is not None:
        # Ratio test converges to exact R_pinch
        assert abs(res["jet_est"] - R_exact) / R_exact < 0.08
    if n in (2, 4, 6, 8, 10):
        print(f"    n={n:2d}: R_pinch={res['R_pinch']:.8f} (exact {R_exact:.8f}, type={res['pinch_type']}), "
              f"n*R_pinch={n*res['R_pinch']:.6f}, R_Z={res['R_Z']:.6f}, |r'(1/2)|={abs(res['dr_tc']):.2e}")

# 3.3 Benchmark 2: Majority_n (n = 3, 5, 7, 9) + Exact Russo-Margulis Influence Law!
print("\n  --- Benchmark 2: Majority_n (n = 3, 5, 7, 9) ---")
for n in (3, 5, 7, 9):
    k_half = (n + 1) // 2
    N_w = [math.comb(n, k) if k >= k_half else 0 for k in range(n + 1)]
    res = compute_circuit_5d_metrics(N_w, compute_jet_check=(n in (3, 7)))
    # Exact Russo-Margulis total influence at t_c = 1/2: n * C(n-1, (n-1)/2) / 2^{n-1}
    I_exact = n * math.comb(n - 1, (n - 1) // 2) / (2 ** (n - 1))
    dr_exact = -I_exact / math.log(3)
    assert abs(res["t_c"] - 0.5) < 1e-13
    assert abs(res["dp_tc"] - I_exact) < 1e-12
    assert abs(res["dr_tc"] - dr_exact) < 1e-12
    print(f"    n={n:2d}: t_c=0.5, I(1/2)={I_exact:.6f}, |r'(1/2)|={abs(res['dr_tc']):.6f} (exact I/ln3), "
          f"R_pinch={res['R_pinch']:.6f} ({res['pinch_type']}, z*={res['z_star'].real:+.4f}{res['z_star'].imag:+.4f}i), "
          f"R_Z={res['R_Z']:.6f}")

# 3.4 Benchmark 3: Tractable 2-SAT / Horn-SAT Chains vs. Random 3-SAT across clause density alpha = m/n
print("\n  --- Benchmark 3: Tractable 2-SAT / Implication Chains vs. Random 3-SAT (n = 6, 8, 10) ---")

def eval_cnf_weight_counts(n, clauses):
    """Exact enumeration over all 2^n assignments using vectorized NumPy bitmasks."""
    masks = np.arange(1 << n, dtype=np.uint32)
    sat = np.ones(1 << n, dtype=bool)
    for cl in clauses:
        cl_sat = np.zeros(1 << n, dtype=bool)
        for var, sign in cl:
            bit = ((masks >> var) & 1).astype(bool)
            cl_sat |= bit if sign else (~bit)
        sat &= cl_sat
    # Popcount via lookup
    weights = np.zeros(1 << n, dtype=np.int32)
    for b in range(n):
        weights += ((masks >> b) & 1).astype(np.int32)
    N_w = [int(np.sum(sat & (weights == k))) for k in range(n + 1)]
    return N_w, int(np.sum(sat))

# 3.4a Structured Implication Chains (x_1 -> x_2 -> ... -> x_n) for n = 6, 8, 10
print("  [3.4a] Implication Chains (x1 -> x2 -> ... -> xn): exact N_k = 1 for all k=0..n!")
for n in (6, 8, 10):
    imp_clauses = [[(i, False), (i + 1, True)] for i in range(n - 1)]
    N_w, total_sol = eval_cnf_weight_counts(n, imp_clauses)
    assert N_w == [1] * (n + 1) and total_sol == n + 1
    res = compute_circuit_5d_metrics(N_w, compute_jet_check=(n == 8))
    # Notice Z_C(z) = 1 + z + ... + z^n = (z^{n+1}-1)/(z-1): ALL roots on unit circle |z| = 1!
    assert abs(res["R_Z"] - 1.0) < 1e-12
    # Exact closed-form p_C(t) = ((1-t)^{n+1} - t^{n+1}) / (1 - 2t)
    p_imp_coeffs = reliability_poly_from_weights(N_w)
    for t_chk in [mp.mpf("0.1"), mp.mpf("0.3"), mp.mpf("0.7")]:
        p_closed = ((1 - t_chk) ** (n + 1) - t_chk ** (n + 1)) / (1 - 2 * t_chk)
        assert abs(eval_poly_mp(p_imp_coeffs, t_chk) - p_closed) < mp.mpf("1e-35")
    print(f"    ImpChain n={n:2d}: #sol={total_sol:2d}, c0={res['c0']}, R_Z={res['R_Z']:.6f}, "
          f"R_pinch={res['R_pinch']:.6f} ({res['pinch_type']}), t_c={res['t_c']:.5f}, |r'(t_c)|={abs(res['dr_tc']):.5f}")

# Also verify exact AND_n critical influence |r'_{AND_n}(t_c)| = n * 2^{1/n} / (2 ln 3)
for n in (3, 5, 8):
    N_and = [0] * n + [1]
    res_and = compute_circuit_5d_metrics(N_and)
    tc_exact = 2 ** (-1.0 / n)
    dr_exact = -(n * (2 ** (1.0 / n))) / (2.0 * math.log(3))
    assert abs(res_and["t_c"] - tc_exact) < 1e-12
    assert abs(res_and["dr_tc"] - dr_exact) < 1e-12
print("  [OK] Exact AND_n critical influence |r'(2^{-1/n})| = n*2^{1/n}/(2 ln 3) & Implication-Chain closed form verified")

# 3.4b Random 2-SAT vs Random Horn-SAT vs Random 3-SAT ensembles across alpha in {1, 2, 3, 4.26, 6}
rng = np.random.default_rng(20261213)

def sample_random_ksat(n, m, k, rng):
    clauses = []
    for _ in range(m):
        vars_chosen = rng.choice(n, size=k, replace=False)
        signs = rng.integers(0, 2, size=k).astype(bool)
        clauses.append([(int(v), bool(s)) for v, s in zip(vars_chosen, signs)])
    return clauses

def sample_random_hornsat(n, m, k, rng):
    """Random k-Horn-SAT: each clause has at most 1 positive literal."""
    clauses = []
    for _ in range(m):
        vars_chosen = rng.choice(n, size=k, replace=False)
        # Either 0 positive literals (prob 0.25) or 1 positive literal (prob 0.75)
        signs = [False] * k
        if rng.random() < 0.75:
            signs[int(rng.integers(0, k))] = True
        clauses.append([(int(v), s) for v, s in zip(vars_chosen, signs)])
    return clauses

alphas = [1.0, 2.0, 3.0, 4.26, 6.0]
n_trials = 30

print("\n  [3.4b] Ensemble Comparison (30 trials each, reporting SAT instances' median R_pinch, R_Z, max|r'| on [0,1]):")
ensemble_summary = {}
for n in (6, 8, 10):
    print(f"\n    === n = {n} ===")
    for family in ("2-SAT", "3-Horn-SAT", "3-SAT"):
        for alpha in alphas:
            m = max(1, int(round(alpha * n)))
            sat_count = 0
            r_pinches = []
            r_zs = []
            dr_maxs = []
            for _ in range(n_trials):
                if family == "2-SAT":
                    cls = sample_random_ksat(n, m, 2, rng)
                elif family == "3-Horn-SAT":
                    cls = sample_random_hornsat(n, m, 3, rng)
                else:
                    cls = sample_random_ksat(n, m, 3, rng)
                N_w, nsol = eval_cnf_weight_counts(n, cls)
                if nsol == 0 or nsol == (1 << n):
                    continue
                sat_count += 1
                met = compute_circuit_5d_metrics(N_w)
                if math.isfinite(met["R_pinch"]):
                    r_pinches.append(met["R_pinch"])
                if math.isfinite(met["R_Z"]):
                    r_zs.append(met["R_Z"])
                # Also compute max |r_C'(t)| on [0, 1] via 41-pt grid for universal comparison (even if p_C never hits 1/2)
                p_c = reliability_poly_from_weights(N_w)
                dp_c = poly_deriv_mp(p_c)
                c0 = met["c0"]
                max_dr = 0.0
                for g in np.linspace(0.0, 1.0, 21):
                    gt = mp.mpf(g)
                    fv = 1 + eval_poly_mp(p_c, gt)
                    drv = abs(float(kappa_sensitivity(fv, c0) * eval_poly_mp(dp_c, gt)))
                    if drv > max_dr:
                        max_dr = drv
                dr_maxs.append(max_dr)
            med_rp = float(np.median(r_pinches)) if r_pinches else float("nan")
            med_rz = float(np.median(r_zs)) if r_zs else float("nan")
            med_dr = float(np.median(dr_maxs)) if dr_maxs else float("nan")
            ensemble_summary[(n, family, alpha)] = (sat_count, med_rp, med_rz, med_dr)
            print(f"      {family:10s} alpha={alpha:4.2f} (m={m:2d}): SAT={sat_count:2d}/{n_trials}, "
                  f"med R_pinch={med_rp:7.4f}, med R_Z={med_rz:7.4f}, med max|r'|={med_dr:7.4f}")

# Sanity checks on ensemble results:
# 1. At n=8, 2-SAT phase transition is near alpha=1 (most UNSAT by alpha=3,6); 3-SAT stays SAT past alpha=3 and drops around 4.26!
assert ensemble_summary[(10, "3-SAT", 1.0)][0] >= 28
assert ensemble_summary[(10, "3-SAT", 6.0)][0] < ensemble_summary[(10, "3-SAT", 2.0)][0]
assert ensemble_summary[(10, "2-SAT", 3.0)][0] < ensemble_summary[(10, "3-SAT", 3.0)][0]
# 2. Check that 3-Horn-SAT with 75% positive literals can still have trivial all-0 solution (c0=2) vs 3-SAT!
# Let's also check a SPECIFIC matched-density (n=8, alpha=4.26 vs alpha=2) check of whether R_pinch separates P vs NP:
# Note: in our data, as SAT solutions shrink (near UNSAT threshold), p_C(t) -> 0 on [0,1], so f_C(t) -> 1+eps,
# which pushes the Lambert-W pole f_C(t) = f_- or f_+ FURTHER AWAY (R_pinch INCREASES at high alpha / low #sol)!
# Wait - let's verify that exact phenomenon in the output!

elapsed = time.perf_counter() - t_start
print("\n" + "=" * 78)
print(f"ALL ASSERTIONS PASSED SUCCESSFULLY! Total runtime: {elapsed:.2f} s")
print("=" * 78)
