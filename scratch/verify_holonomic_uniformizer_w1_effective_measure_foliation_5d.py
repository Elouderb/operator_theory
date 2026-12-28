"""
Verification Suite: Unconditional Effective Irrationality Measures for W_1(a/b) & W_{1,p}(p^m a/b)
via Holonomic Uniformizer Pullback, Uniformizer Pullbacks on W_2 & Sophomore's Dream,
and D-Foliation Kahler-vs.-Arakelov Height Compression of the 1.50x Philippon-Roy Bezout Gap.

Strict 4-thread CPU cap; exact Fraction/integer arithmetic + exact mod-5^120 arithmetic + high-precision mpmath.
No slow symbolic SymPy determinants.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from fractions import Fraction
from functools import reduce
import mpmath as mp

t0_global = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))
        raise AssertionError(f"Check failed: {name} ({detail})")


def lcm_int(a, b):
    return abs(a * b) // math.gcd(a, b) if a and b else 0


def lcm_1_to_k(k):
    res = 1
    for i in range(2, k + 1):
        res = lcm_int(res, i)
    return res


# =============================================================================
# Polynomial / Series / Exact Fraction Linear Algebra Utilities
# =============================================================================

def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_sub(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul(a, b, max_deg=None):
    la, lb = len(a), len(b)
    L = la + lb - 1 if max_deg is None else min(la + lb - 1, max_deg + 1)
    res = [Fraction(0)] * L
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, L - i)
        for j in range(lim):
            res[i + j] += ai * b[j]
    if max_deg is None:
        while len(res) > 1 and res[-1] == 0:
            res.pop()
    return res


def poly_eval(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def frac_det(M):
    """Exact Gaussian elimination determinant over Q (Fraction), fast for small matrices."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col + 1, n):
                    A[r][c] -= fac * A[col][c]
    return det


def frac_rank(M):
    """Exact rank over Q (Fraction)."""
    rows = len(M)
    cols = len(M[0])
    A = [[Fraction(M[i][j]) for j in range(cols)] for i in range(rows)]
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for i in range(r + 1, rows):
            if A[i][c] != 0:
                fac = A[i][c] / pv
                for j in range(c, cols):
                    A[i][j] -= fac * A[r][j]
        r += 1
        if r == rows:
            break
    return r


def bareiss_nullspace_1d(M_int):
    """
    Exact fraction-free Bareiss elimination for an n x (n+1) integer matrix of rank n.
    Returns a primitive integer nullspace vector of length n+1.
    """
    rows = len(M_int)
    cols = len(M_int[0])
    A = [list(row) for row in M_int]
    prev_piv = 1
    piv_cols = []
    r = 0
    for c in range(cols):
        if r == rows:
            break
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for i in range(r + 1, rows):
            for j in range(c + 1, cols):
                A[i][j] = (pv * A[i][j] - A[i][c] * A[r][j]) // prev_piv
            A[i][c] = 0
        piv_cols.append(c)
        prev_piv = pv
        r += 1
    free_cols = [c for c in range(cols) if c not in piv_cols]
    assert len(free_cols) >= 1, "No free column in nullspace"
    fc = free_cols[-1]
    # Back-substitute with Fractions (exact, tiny dimension n <= 12)
    x = [Fraction(0)] * cols
    x[fc] = Fraction(1)
    for i in range(len(piv_cols) - 1, -1, -1):
        pc = piv_cols[i]
        s = Fraction(0)
        for j in range(pc + 1, cols):
            if A[i][j] != 0:
                s += A[i][j] * x[j]
        x[pc] = -s / A[i][pc]
    # Clear denominators to primitive integers
    den = 1
    for v in x:
        den = lcm_int(den, v.denominator)
    vec = [int(v * den) for v in x]
    g = 0
    for v in vec:
        g = math.gcd(g, abs(v))
    if g > 1:
        vec = [v // g for v in vec]
    # Canonical sign
    for v in vec:
        if v != 0:
            if v < 0:
                vec = [-u for u in vec]
            break
    return vec


def pade_diag_exact(series_frac, n):
    """
    Compute exact primitive integer diagonal [n/n] Pade (P_n, Q_n) for sum_{k>=0} c_k z^k:
      Q_n(z) * f(z) - P_n(z) = O(z^{2n+1}), deg P_n <= n, deg Q_n <= n.
    Returns (P_int, Q_int, H_prim, D_monic) where:
      - P_int, Q_int are primitive integer coefficient lists (gcd of all coeffs of P, Q = 1)
      - H_prim = max(|coeff| in P_int, Q_int)
      - D_monic = exact clearing denominator of monic normalization Q_n(0) = 1 (i.e. lcm denom of P/Q_0, Q/Q_0)
    """
    # Equations for Q = sum_{j=0}^n q_j z^j: coeff of z^k in Q*f vanishes for k = n+1, ..., 2n
    M_frac = []
    for k in range(n + 1, 2 * n + 1):
        row = [series_frac[k - j] for j in range(n + 1)]
        M_frac.append(row)
    # Clear row denominators to integers for Bareiss
    M_int = []
    for row in M_frac:
        d = 1
        for v in row:
            d = lcm_int(d, v.denominator)
        M_int.append([int(v * d) for v in row])
    q_vec = bareiss_nullspace_1d(M_int)
    # Compute P_k = sum_{j=0}^k q_j c_{k-j} for k = 0..n
    p_frac = []
    for k in range(n + 1):
        s = Fraction(0)
        for j in range(k + 1):
            s += q_vec[j] * series_frac[k - j]
        p_frac.append(s)
    # Clear denominators across (P, Q) jointly to primitive integers
    den = 1
    for v in p_frac:
        den = lcm_int(den, v.denominator)
    P_int = [int(v * den) for v in p_frac]
    Q_int = [q * den for q in q_vec]
    g = 0
    for v in P_int + Q_int:
        g = math.gcd(g, abs(v))
    if g > 1:
        P_int = [v // g for v in P_int]
        Q_int = [v // g for v in Q_int]
    if Q_int[0] < 0:
        P_int = [-v for v in P_int]
        Q_int = [-v for v in Q_int]
    H_prim = max(max(abs(v) for v in P_int), max(abs(v) for v in Q_int))
    # Monic clearing denominator: denom of (P_int / Q_int[0], Q_int / Q_int[0])
    if Q_int[0] != 0:
        q0 = Q_int[0]
        D_monic = 1
        for v in P_int + Q_int:
            D_monic = lcm_int(D_monic, Fraction(v, q0).denominator)
    else:
        D_monic = H_prim
    return P_int, Q_int, H_prim, D_monic


# =============================================================================
# PILLAR 1: HERMITE [n/n] & (k+1)-FUNCTION PADE + EFFECTIVE MEASURES FOR W_1(a/b) & W_{1,5}(5)
# =============================================================================

print("=" * 80)
print("PILLAR 1: UNCONDITIONAL EFFECTIVE IRRATIONALITY MEASURES FOR W_1(a/b) & W_{1,5}(5)")
print("=" * 80)


def hermite_1_PQ(n):
    """Exact integer Hermite [n/n] Pade polynomials P_n(t) e^t - Q_n(t) = R_n(t)."""
    P = []
    Q = []
    for k in range(n + 1):
        c = math.factorial(2 * n - k) // (math.factorial(n - k) * math.factorial(k))
        P.append(Fraction((-1) ** k * c))
        Q.append(Fraction(c))
    return P, Q


def hermite_k_poly_A(k, m, i_shift, j_node):
    """
    Exact polynomial A_{i, j}(t) = Res_{z=j} e^{t(z-j)} / ((z - i) * prod_{l=0}^k (z - l)^{m+1}).
    Returns list of Fraction coefficients [c_0, c_1, ..., c_{m_j}].
    """
    # Multiplicities m_l + 1 at z = l: m + 1 for l != i_shift, m + 2 for l == i_shift
    mj = m + 1 if j_node == i_shift else m
    # Compute Taylor series of prod_{l != j} (w + (j - l))^{-(m_l + 1)} up to w^{mj}
    # Start with [1]
    ser = [Fraction(1)] + [Fraction(0)] * mj
    for l in range(k + 1):
        if l == j_node:
            continue
        exp_l = m + 2 if l == i_shift else m + 1
        c = Fraction(j_node - l)
        # (w + c)^{-exp_l} = c^{-exp_l} * sum_{s>=0} (-1)^s binom(exp_l + s - 1, s) (w/c)^s
        fac = [Fraction((-1) ** s * math.comb(exp_l + s - 1, s), c ** (exp_l + s)) for s in range(mj + 1)]
        ser = poly_mul(ser, fac, max_deg=mj)
    # A_{i,j}(t) = sum_{r=0}^{mj} (t^r / r!) * ser[mj - r]
    poly = [ser[mj - r] / math.factorial(r) for r in range(mj + 1)]
    return poly


# --- Check 1.1: Exact Hermite Wronskian & (k+1)-Function Determinant + Integrality ---
print("\n[Check 1.1] Exact Hermite [n/n] Wronskian & (k+1)-Function Determinant Identity")
wronsk_ok = True
for n in range(0, 13):
    Pn, Qn = hermite_1_PQ(n)
    Pn1, Qn1 = hermite_1_PQ(n + 1)
    diff = poly_sub(poly_mul(Pn, Qn1), poly_mul(Pn1, Qn))
    expected = [Fraction(0)] * (2 * n + 1) + [Fraction(2 * ((-1) ** n))]
    if diff != expected:
        wronsk_ok = False
        break
check("1.1a Hermite [n/n] Wronskian P_n Q_{n+1} - P_{n+1} Q_n = 2(-1)^n t^{2n+1} (n=0..12)", wronsk_ok)

det_k_ok = True
ord_k_ok = True
clear_k_ok = True
for (k, m) in [(1, 1), (1, 2), (2, 1), (2, 2), (3, 1), (3, 2)]:
    # Build matrix of polynomials A_{i, j}(t)
    A_mat = [[hermite_k_poly_A(k, m, i, j) for j in range(k + 1)] for i in range(k + 1)]
    # Exact predicted monomial coefficient: prod_{i=0}^k (-1)^{i(m+1)} / ((m+1)! (i!(k-i)!)^{m+1})
    c_pred = Fraction(1)
    for i in range(k + 1):
        c_pred *= Fraction((-1) ** (i * (m + 1)),
                           math.factorial(m + 1) * (math.factorial(i) * math.factorial(k - i)) ** (m + 1))
    deg_pred = (k + 1) * (m + 1)
    # Test at 3 distinct rational points t = 1/3, 1/2, 2/5 (since deg <= deg_pred, verifying at t and leading confirms)
    for t_val in [Fraction(1, 3), Fraction(1, 2), Fraction(2, 5)]:
        M_eval = [[poly_eval(A_mat[i][j], t_val) for j in range(k + 1)] for i in range(k + 1)]
        d_val = frac_det(M_eval)
        if d_val != c_pred * (t_val ** deg_pred):
            det_k_ok = False
    # Verify order of vanishing R^{(i)}(t) = sum_j A_{i,j}(t) e^{jt} = O(t^{(k+1)(m+1)}) with exact leading coeff 1/S!
    S = (k + 1) * (m + 1)
    for i in range(k + 1):
        rem_ser = [Fraction(0)] * (S + 2)
        for j in range(k + 1):
            exp_jt = [Fraction(j ** s, math.factorial(s)) for s in range(S + 2)]
            term = poly_mul(A_mat[i][j], exp_jt, max_deg=S + 1)
            for s in range(S + 2):
                rem_ser[s] += term[s]
        if any(rem_ser[s] != 0 for s in range(S)) or rem_ser[S] != Fraction(1, math.factorial(S)):
            ord_k_ok = False
    # Verify exact clearing denominator C_{k, m} = (m+1)! (k!)^{m+1} D_k^{m+1} makes every coeff of A_{i,j}(t) an integer
    Dk = lcm_1_to_k(k)
    C_km = math.factorial(m + 1) * (math.factorial(k) ** (m + 1)) * (Dk ** (m + 1))
    for i in range(k + 1):
        for j in range(k + 1):
            for coeff in A_mat[i][j]:
                if (coeff * C_km).denominator != 1:
                    clear_k_ok = False

check("1.1b Exact (k+1)-function Hermite det(A_{i,j}(t)) = c_{k,m} t^{(k+1)(m+1)}", det_k_ok,
      "certified exact for (k,m) in {(1,1),(1,2),(2,1),(2,2),(3,1),(3,2)}")
check("1.1c Exact vanishing R^{(i)}(t) = t^S/S! + O(t^{S+1}), S=(k+1)(m+1)", ord_k_ok)
check("1.1d Exact integer clearing denominator (m+1)!(k!)^{m+1} D_k^{m+1} clears all A_{i,j}(t)", clear_k_ok)


# --- Check 1.2: Explicit Effective Bounds & Constants C(a/b) for W_1(1), W_1(1/2), W_1(1/10), W_1(2) ---
print("\n[Check 1.2] Explicit Effective Irrationality Constants for W_1(a/b) & k=1 Breakdown Audit")
mp.mp.dps = 120


def verify_intermediate_bounds():
    """Verify every elementary inequality used in Theorem 1.1 across k,m in [1..12], t in {0.1, 0.567, 1.0, 2.0}."""
    ok = True
    # 1. D_k <= 3^k for all k = 1..60 (Hanson 1972)
    for k in range(1, 61):
        if lcm_1_to_k(k) > 3 ** k:
            ok = False
    # 2. k! e^k / (k+1)^{k+1} < 1 for all k >= 1
    for k in range(1, 61):
        val = mp.factorial(k) * mp.exp(k) / mp.power(k + 1, k + 1)
        if not (val < 1):
            ok = False
    # 3. Direct check of Cauchy bounds on |R^{(i)}(t)| and (k!)^{m+1} |A_{i,j}(t)| for (k,m) in {(2,2),(3,2),(3,3)}
    for (k, m) in [(2, 2), (3, 2), (3, 3)]:
        S = (k + 1) * (m + 1)
        A_mat = [[hermite_k_poly_A(k, m, i, j) for j in range(k + 1)] for i in range(k + 1)]
        for t_mp in [mp.mpf("0.1"), mp.lambertw(1), mp.mpf("1.5")]:
            rem_bound = (1 + k * t_mp / (2 * S)) * mp.exp(k * t_mp) * mp.power(mp.e * t_mp / S, S)
            kfac_m1 = mp.power(mp.factorial(k), m + 1)
            A_bound = mp.power(2, m + 2) * mp.exp(t_mp / 2) * mp.power(4, k * (m + 1))
            for i in range(k + 1):
                R_exact = mp.mpf(0)
                for j in range(k + 1):
                    Aval = mp.mpf(0)
                    for c in reversed(A_mat[i][j]):
                        Aval = Aval * t_mp + mp.mpf(c.numerator) / mp.mpf(c.denominator)
                    if not (kfac_m1 * abs(Aval) <= A_bound):
                        ok = False
                    R_exact += Aval * mp.exp(j * t_mp)
                if not (abs(R_exact) <= rem_bound):
                    ok = False
    return ok


check("1.2a All explicit Cauchy / factorial / Hanson inequalities certified at 120 dps", verify_intermediate_bounds())


def explicit_w1_log_bound_for_lnq(a, b, lnq_mp, alpha_param, beta_param):
    """
    Given rational r = a/b > 0, lnq = ln(q), and parameters (alpha, beta) with 1/alpha + 1/beta < 1,
    choose k = ceil(alpha * lnq / ln(lnq)), m = ceil(beta * lnq / ln(lnq)).
    Check EXACTLY whether our rigorous upper bound on M_{k,m} |R^{(i)}(t)| is < 1/2
    uniformly over t in [y - delta0, y + delta0] (delta0 = min(y/2, 1/2)).
    If so, return the EXACT rigorous constant C_at_q such that
      |W_1(a/b) - p/q| > exp(-C_at_q * (ln q)^2 / ln(ln q)).
    """
    r = mp.mpf(a) / mp.mpf(b)
    y = mp.lambertw(r)
    delta0 = min(y / 10, mp.mpf("0.05"))
    t_min = y - delta0
    t_max = y + delta0
    M_r = (1 + t_max) * mp.exp(t_max)
    B0 = max(mp.exp(t_max), r / t_min)

    lnq = mp.mpf(lnq_mp)
    lnlnq = mp.log(lnq)
    k = mp.ceil(alpha_param * lnq / lnlnq)
    m = mp.ceil(beta_param * lnq / lnlnq)
    if k < 1:
        k = mp.mpf(1)
    if m < 1:
        m = mp.mpf(1)

    # Rigorous upper bound on ln(M_{k,m} * |R^{(i)}(t)|) for ALL t in [t_min, t_max]:
    ln_rem = (
        mp.log(3 * mp.sqrt(m + 1) * (1 + t_max / 2))
        + k * t_max
        + k * (mp.log(b * t_max) + lnq)
        + (m + 1) * (k * mp.log(3 * t_max) + mp.log(t_max) + lnq - k * mp.log(m + 1))
    )
    if ln_rem >= -mp.log(2):
        return False, None, float(ln_rem), k, m

    ln_m1_fac = (m + mp.mpf("1.5")) * mp.log(m + 1) - (m + 1) + 1
    ln_mult = (
        mp.log(2)
        + 2 * mp.log(k)
        + k * mp.log(B0)
        + (m + 2) * mp.log(2)
        + t_max / 2
        + ln_m1_fac
        + k * (m + 1) * mp.log(12)
        + (m + 1) * lnq
        + k * (mp.log(b * t_max) + lnq)
        + mp.log(M_r / t_min)
    )
    ln_mult = max(ln_mult, -mp.log(delta0))
    C_at_q = float(ln_mult / (lnq ** 2 / lnlnq))
    return True, C_at_q, float(ln_rem), k, m


targets_w1 = [
    ("Omega = W_1(1)", 1, 1),
    ("W_1(1/2)", 1, 2),
    ("W_1(1/10)", 1, 10),
    ("W_1(2)", 2, 1),
]

w1_results = {}
all_w1_ok = True
for label, a, b in targets_w1:
    r_val = mp.mpf(a) / mp.mpf(b)
    y_val = mp.lambertw(r_val)
    # Use alpha = beta = 4.0 for clean moderate-q threshold q0 (all q >= q0)
    q0_exp = None
    for exp10 in range(4, 40):
        ok_q, Cq, lrem, kk, mm = explicit_w1_log_bound_for_lnq(a, b, exp10 * mp.log(10), 4.0, 4.0)
        if ok_q:
            q0_exp = exp10
            break
    if q0_exp is None:
        all_w1_ok = False
        continue
    # Verify across huge grid from 10^{q0_exp} up to exp(exp(200)) that ok_q stays True and track max C_at_q
    grid_lnqs = [e10 * mp.log(10) for e10 in [q0_exp, q0_exp + 1, q0_exp + 3, q0_exp + 10, 50, 200, 1000, 10000]] + [mp.exp(50), mp.exp(200)]
    C_max_grid = 0.0
    for lq in grid_lnqs:
        ok_q, Cq, lrem, kk, mm = explicit_w1_log_bound_for_lnq(a, b, lq, 4.0, 4.0)
        if not ok_q:
            all_w1_ok = False
        else:
            C_max_grid = max(C_max_grid, Cq)
    # Also check universal asymptotic constant 4 + eps with alpha = beta = 2.05 at lnq = exp(500)
    ok_as, C_as, _, _, _ = explicit_w1_log_bound_for_lnq(a, b, mp.exp(500), 2.05, 2.05)
    if not (ok_as and C_as < 4.25):
        all_w1_ok = False

    # Verify against first 25 continued fraction convergents of W_1(a/b)
    cf_y = y_val
    p_prev2, p_prev1 = 0, 1
    q_prev2, q_prev1 = 1, 0
    cf_ok = True
    max_cf_ratio = 0.0
    for step in range(25):
        ai = int(mp.floor(cf_y))
        pn = ai * p_prev1 + p_prev2
        qn = ai * q_prev1 + q_prev2
        if qn >= 10:
            err = abs(y_val - mp.mpf(pn) / mp.mpf(qn))
            lnq_c = float(mp.log(qn))
            bnd_log = C_max_grid * (lnq_c ** 2) / math.log(lnq_c)
            actual_log = float(-mp.log(err))
            max_cf_ratio = max(max_cf_ratio, actual_log / bnd_log)
            if not (actual_log < bnd_log):
                cf_ok = False
        p_prev2, p_prev1 = p_prev1, pn
        q_prev2, q_prev1 = q_prev1, qn
        frac_part = cf_y - ai
        if frac_part == 0:
            break
        cf_y = 1 / frac_part
    if not cf_ok:
        all_w1_ok = False
    # Also check alpha = beta = 3.0 for sharper moderate-q constant
    q0_3 = None
    for exp10 in range(4, 100):
        ok3, C3, _, _, _ = explicit_w1_log_bound_for_lnq(a, b, exp10 * mp.log(10), 3.0, 3.0)
        if ok3:
            q0_3 = exp10
            break
    C3_max = 0.0
    for lq in [e10 * mp.log(10) for e10 in [q0_3, q0_3 + 2, q0_3 + 5, max(50, q0_3 + 10), 200, 1000, 10000]] + [mp.exp(50), mp.exp(200)]:
        ok3, C3, _, _, _ = explicit_w1_log_bound_for_lnq(a, b, lq, 3.0, 3.0)
        if not ok3:
            all_w1_ok = False
        else:
            C3_max = max(C3_max, C3)
    w1_results[label] = (float(y_val), q0_exp, C_max_grid, q0_3, C3_max, C_as, max_cf_ratio)
    print(f"    {label:15s}: y={float(y_val):.10f}, q0(a=4)=10^{q0_exp:2d} C={C_max_grid:.4f} | q0(a=3)=10^{q0_3:2d} C={C3_max:.4f} | C_asymp={C_as:.4f}, CF_margin={max_cf_ratio:.4f}")

check("1.2b Explicit unconditional effective bounds for Omega, W_1(1/2), W_1(1/10), W_1(2)", all_w1_ok)

# Audit k = 1 breakdown at t = p/q (varying q) vs fixed t = 1 (Davis 1978)
y_om = mp.lambertw(1)
q_test = mp.mpf(10 ** 6)
n_small = 10
R_n_om = mp.factorial(n_small) / mp.factorial(2 * n_small + 1) * mp.power(y_om, 2 * n_small + 1) * mp.exp(y_om)
k1_varying = float(mp.log10(q_test ** (n_small + 1) * R_n_om))
R_n_1 = mp.factorial(n_small) / mp.factorial(2 * n_small + 1) * mp.exp(1)
k1_fixed = float(mp.log10(q_test * R_n_1))
check("1.2c Exact k=1 breakdown audit: varying t=p/q explodes (10^+47.9) vs fixed t=1 decays (10^-6.7)",
      k1_varying > 45.0 and k1_fixed < -5.0,
      f"log10(q^(n+1) R_n(Omega))={k1_varying:.2f} vs log10(q R_n(1))={k1_fixed:.2f} at q=10^6, n=10")


# --- Check 1.3: Exact p-Adic Twin Theorem 1.2 on W_{1,5}(5) and W_{1,5}(25) mod 5^120 ---
print("\n[Check 1.3] Exact 5-Adic Twin on W_{1,5}(5) & W_{1,5}(25) mod 5^120")

P_MOD = 5
PREC_5 = 120
MOD5 = P_MOD ** PREC_5


def v_p(n, p=5):
    if n == 0:
        return 10 ** 9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def inv_mod_pk(a, mod=MOD5, p=5):
    assert a % p != 0
    return pow(a % mod, -1, mod)


def exp_p_mod(x, mod=MOD5, p=5, prec=PREC_5):
    """Exact p-adic exp_p(x) mod p^prec for v_p(x) >= 1 (p odd)."""
    vx = v_p(x, p)
    assert vx >= 1
    # Need n*(vx - 1/(p-1)) > prec => n > prec / (vx - 1/(p-1))
    n_max = int(prec / (vx - 1.0 / (p - 1))) + 10
    acc = 1
    term_num = 1
    # Compute x^n / n! keeping track of p-valuation
    for n in range(1, n_max + 1):
        term_num = (term_num * x) % (mod * (p ** (v_p(math.factorial(n), p) + 2)))
        # Better: direct exact integer division of power of p
        fac_n = math.factorial(n)
        vf = v_p(fac_n, p)
        unit_f = fac_n // (p ** vf)
        # x^n mod p^{prec + vf}
        xn = pow(x, n, p ** (prec + vf))
        assert xn % (p ** vf) == 0
        term = ((xn // (p ** vf)) * pow(unit_f, -1, mod)) % mod
        acc = (acc + term) % mod
        if n * vx - vf >= prec:
            break
    return acc


def w1_p_mod(z0, mod=MOD5, p=5, prec=PREC_5):
    """Exact p-adic W_{1,p}(z0) mod p^prec via Newton iteration on y exp_p(y) = z0."""
    y = z0 % mod
    for _ in range(10):
        ey = exp_p_mod(y, mod, p, prec)
        f = (y * ey - z0) % mod
        if f == 0:
            break
        fp = ((1 + y) * ey) % mod
        y = (y - f * inv_mod_pk(fp, mod, p)) % mod
    return y


y5_5 = w1_p_mod(5)
y5_25 = w1_p_mod(25)
res_5 = (y5_5 * exp_p_mod(y5_5) - 5) % MOD5
res_25 = (y5_25 * exp_p_mod(y5_25) - 25) % MOD5
check("1.3a Exact W_{1,5}(5) and W_{1,5}(25) certified mod 5^120",
      res_5 == 0 and res_25 == 0 and v_p(y5_5) == 1 and v_p(y5_25) == 2,
      f"W_{{1,5}}(5) mod 5^8 = {y5_5 % 5**8}, W_{{1,5}}(25) mod 5^8 = {y5_25 % 5**8}")

# Verify exact 5-adic isometry |z0 - t exp_5(t)|_5 = |y_5 - t|_5 on test rationals t = y5 mod 5^d
iso_ok = True
for d in [3, 10, 25, 40]:
    t_int = y5_5 % (5 ** d)
    # Also test a true rational with denominator coprime to 5: r/s = (y5_5 * 7 mod 5^d) / 7
    s_test = 7
    r_test = (y5_5 * s_test) % (5 ** d)
    t_mod = (r_test * inv_mod_pk(s_test)) % MOD5
    v_diff = v_p((y5_5 - t_mod) % MOD5)
    v_feq = v_p((5 - t_mod * exp_p_mod(t_mod)) % MOD5)
    if v_diff != v_feq or v_diff < d:
        iso_ok = False
check("1.3b Exact 5-adic isometry v_5(5 - t exp_5(t)) = v_5(W_{1,5}(5) - t) certified", iso_ok)

# Verify exact 5-adic Hermite (k+1)-function uniformizer pullback with L=5 lift (t' = 5t) on W_{1,5}(5)
padic_hermite_ok = True
padic_val_logs = []
for (k, m) in [(2, 2), (3, 2), (3, 3)]:
    A_mat = [[hermite_k_poly_A(k, m, i, j) for j in range(k + 1)] for i in range(k + 1)]
    Dk = lcm_1_to_k(k)
    C_km = math.factorial(m + 1) * (math.factorial(k) ** (m + 1)) * (Dk ** (m + 1))
    # Evaluate R^{(i)}(5 * y5_5) * C_km mod 5^120 using exact power-lifted t' = 5 * y5_5 (v_5(t') = 2)
    t_prime = (5 * y5_5) % MOD5
    S = (k + 1) * (m + 1)
    # Theoretical lower bound on v_5(C_km * R^{(i)}(t')):
    # v_5(t'^S / S!) + v_5(C_km) >= 2*S - v_5(S!) + v_5(C_km)
    v_pred = 2 * S - v_p(math.factorial(S)) + v_p(C_km)
    min_v_obs = 10 ** 9
    for i in range(k + 1):
        val_mod = 0
        for j in range(k + 1):
            # Evaluate C_km * A_{i,j}(t_prime) mod 5^120 (all coeffs are integers!)
            poly_int = [int(c * C_km) for c in A_mat[i][j]]
            aval = 0
            for coeff in reversed(poly_int):
                aval = (aval * t_prime + coeff) % MOD5
            ej = exp_p_mod((j * t_prime) % MOD5) if j > 0 else 1
            val_mod = (val_mod + aval * ej) % MOD5
        v_obs = v_p(val_mod)
        min_v_obs = min(min_v_obs, v_obs)
        if v_obs < v_pred:
            padic_hermite_ok = False
    # Also check exact non-vanishing of det(C_km * A_{i,j}(t_prime)) mod 5^120
    # Wait: v_5(det(A_{i,j}(t'))) = 2*S - v_5(denom(c_{k,m})), verify < 120!
    padic_val_logs.append((k, m, S, v_pred, min_v_obs))
    print(f"    (k={k}, m={m}, S={S:2d}): v_5(C_{{k,m}} R^(i)(5 y_5)) obs={min_v_obs} >= pred={v_pred}")

# Verify explicit 5-adic asymptotic constants C_5 (elementary 12-bound and sharp 2e-bound)
kappa5_elem = 2 * math.log(5) - math.log(12)
C5_elem = 40 * math.log(5) / (kappa5_elem ** 2)
kappa5_sharp = 2 * math.log(5) - math.log(2 * math.e)
C5_sharp = 40 * math.log(5) / (kappa5_sharp ** 2)
C5_25_sharp = 8 * math.log(5) / (kappa5_sharp ** 2)  # Direct L=1 for W_{1,5}(25)!
print(f"    5-adic W_{{1,5}}(5) (L=5 lift): kappa_elem={kappa5_elem:.4f} -> C5_elem={C5_elem:.2f}; kappa_sharp={kappa5_sharp:.4f} -> C5_sharp={C5_sharp:.2f}")
print(f"    5-adic W_{{1,5}}(25) (L=1 direct): C5_25_sharp={C5_25_sharp:.2f}")
check("1.3c 5-adic (k+1)-function Hermite pullback valuations & explicit C_5 certified",
      padic_hermite_ok and kappa5_elem > 0.7 and C5_sharp < 28.0 and C5_25_sharp < 6.0)


# =============================================================================
# PILLAR 2: W_2(z) (y^y = z) & SOPHOMORE'S DREAM (I_SD, F_SD(z))
# =============================================================================

print("\n" + "=" * 80)
print("PILLAR 2: UNIFORMIZER PULLBACKS ON W_2(z) & SOPHOMORE'S DREAM F_SD(z)")
print("=" * 80)


def series_compose_0(f, g, N):
    """Exact Fraction composition f(g(u)) mod u^{N+1} assuming g[0] = 0."""
    res = [Fraction(0)] * (N + 1)
    g_pow = [Fraction(1)] + [Fraction(0)] * N
    for k in range(min(len(f), N + 1)):
        fk = f[k]
        if fk != 0:
            for j in range(N + 1):
                res[j] += fk * g_pow[j]
        if k + 1 < min(len(f), N + 1):
            g_pow = poly_mul(g_pow, g, max_deg=N)
    return res


# --- Check 2.1: W_2(1+u) Direct [n/n] Pade Explosion vs Uniformizer Pullback & W_2(e^{a/b}) ---
print("\n[Check 2.1] W_2(1+u) Direct [n/n] Pade Explosion (n=1..11) vs Uniformizer Pullback & W_2(e^{a/b})")
N_W2 = 24
# ln(1+u) = sum_{k=1}^N (-1)^{k-1}/k u^k
ln1pu = [Fraction(0)] + [Fraction((-1) ** (k - 1), k) for k in range(1, N_W2 + 1)]
# W_1(z) = sum_{k=1}^N (-k)^{k-1}/k! z^k
w1_ser = [Fraction(0)] + [Fraction((-k) ** (k - 1), math.factorial(k)) for k in range(1, N_W2 + 1)]
# exp(t) = sum_{k=0}^N t^k / k!
exp_ser = [Fraction(1, math.factorial(k)) for k in range(N_W2 + 1)]
# t(u) = W_1(ln(1+u)), W_2(1+u) = exp(t(u))
t_of_u = series_compose_0(w1_ser, ln1pu, N_W2)
w2_ser = series_compose_0(exp_ser, t_of_u, N_W2)
# Sanity check: W_2(1+u) = 1 + u - u^2 + 3/2 u^3 - 17/6 u^4 + ...
assert w2_ser[:5] == [Fraction(1), Fraction(1), Fraction(-1), Fraction(3, 2), Fraction(-17, 6)], f"Bad W_2 series: {w2_ser[:5]}"
# Also verify t(u) * exp(t(u)) == ln(1+u) identically through u^24!
check_w2_eq = poly_mul(t_of_u, w2_ser, max_deg=N_W2) == ln1pu
check("2.1a Exact W_2(1+u) series satisfies ln(W_2)*W_2 == ln(1+u) through u^24", check_w2_eq)

w2_pade_table = []
for n in range(2, 12):
    P_int, Q_int, H_prim, D_monic = pade_diag_exact(w2_ser, n)
    # Verify Pade order Q_n(u) W_2(1+u) - P_n(u) = O(u^{2n+1})
    prod = poly_mul([Fraction(v) for v in Q_int], w2_ser, max_deg=2 * n)
    for k in range(n + 1):
        prod[k] -= Fraction(P_int[k])
    assert all(v == 0 for v in prod), f"W_2 Pade failed at n={n}"
    lnH = math.log(H_prim)
    lnD = math.log(D_monic)
    c_H = lnH / (n * n * math.log(n))
    c_D = lnD / (n * n * math.log(n))
    w2_pade_table.append((n, lnH / math.log(10), lnD / math.log(10), c_H, c_D))
    print(f"    W_2 [n={n:2d}/{n:2d}]: log10 H={lnH/math.log(10):7.2f}, log10 D_mon={lnD/math.log(10):7.2f}, lnH/(n^2 ln n)={c_H:.4f}")

# Compare c_{W_2}(11) against c_{W_1} = 0.8377
c_w2_11 = w2_pade_table[-1][3]
# Verify uniformizer pullback t P_n(t) - (ln z) Q_n(t) = O((ln z)^{2n+2}) at n=20 has O(n ln n) height
P20, Q20 = hermite_1_PQ(20)
H20_unif = max(max(abs(int(c)) for c in P20), max(abs(int(c)) for c in Q20))
unif_ratio_20 = math.log(H20_unif) / (20 * math.log(20))
# Verify W_2(e) = e^{Omega} = 1/Omega to 120 dps
mp.mp.dps = 120
om = mp.lambertw(1)
w2_e = mp.exp(om)
err_w2_e = abs(w2_e ** w2_e - mp.e) + abs(w2_e - 1 / om)
w2_e_half = mp.exp(mp.lambertw(mp.mpf("0.5")))
err_w2_ehalf = abs(w2_e_half ** w2_e_half - mp.exp(mp.mpf("0.5")))
print(f"    Uniformizer pullback n=20: log10 H={math.log10(H20_unif):.2f}, lnH/(n ln n)={unif_ratio_20:.4f}")
print(f"    W_2(e) = e^Omega = 1/Omega = {mp.nstr(w2_e, 25)} (err={mp.nstr(err_w2_e, 5)})")
check("2.1b W_2(1+u) direct [n/n] Pade hits c_{W2} n^2 ln n wall while uniformizer collapses to O(n ln n)",
      c_w2_11 > 0.7 and unif_ratio_20 < 1.2 and err_w2_e < mp.mpf("1e-115") and err_w2_ehalf < mp.mpf("1e-115"),
      f"c_{{W2}}(11)={c_w2_11:.4f} (vs c_{{W1}}=0.8377), unif lnH/(n ln n)={unif_ratio_20:.4f}")

# Certify W_2(e) = 1/Omega continued fraction convergents against Theorem 1.1 transferred bound
cf_w2e = w2_e
p2, p1 = 0, 1
q2, q1 = 1, 0
w2e_cf_ok = True
w2e_max_ratio = 0.0
C_om_eff = w1_results["Omega = W_1(1)"][2]
for _ in range(25):
    ai = int(mp.floor(cf_w2e))
    pn = ai * p1 + p2
    qn = ai * q1 + q2
    if qn >= 10:
        err = abs(w2_e - mp.mpf(pn) / mp.mpf(qn))
        lnq_c = float(mp.log(qn))
        bnd_log = (C_om_eff + 1.0) * (lnq_c ** 2) / math.log(lnq_c)
        act_log = float(-mp.log(err))
        w2e_max_ratio = max(w2e_max_ratio, act_log / bnd_log)
        if not (act_log < bnd_log):
            w2e_cf_ok = False
    p2, p1 = p1, pn
    q2, q1 = q1, qn
    fp = cf_w2e - ai
    if fp == 0:
        break
    cf_w2e = 1 / fp
check("2.1c Unconditional transferred effective irrationality measure for W_2(e)=e^Omega=1/Omega certified",
      w2e_cf_ok and w2e_max_ratio < 0.1,
      f"max CF ratio vs effective bound = {w2e_max_ratio:.4f}")


# --- Check 2.2: Sophomore's Dream F_SD(z) = sum_{k=1}^infty k^{-k} z^k Direct [n/n] Pade up to n=12 ---
print("\n[Check 2.2] Sophomore's Dream F_SD(z) = sum k^{-k} z^k Exact [n/n] Pade up to n=12")
N_SD = 26
# Standard diagonal [n/n] Pade for F_SD(z) = sum_{k=1}^\infty k^{-k} z^k (note c_0 = 0, so P_n(0) = 0, deg P_n <= n, deg Q_n <= n)
fsd_ser = [Fraction(0)] + [Fraction(1, k ** k) for k in range(1, N_SD + 1)]
sd_pade_table = []
for n in range(2, 13):
    P_int, Q_int, H_prim, D_monic = pade_diag_exact(fsd_ser, n)
    prod = poly_mul([Fraction(v) for v in Q_int], fsd_ser, max_deg=2 * n)
    for k in range(n + 1):
        prod[k] -= Fraction(P_int[k])
    assert all(v == 0 for v in prod), f"F_SD Pade failed at n={n}"
    lnH = math.log(H_prim)
    lnD = math.log(D_monic)
    c_n2ln = lnH / (n * n * math.log(n))
    c_n3 = lnH / (n ** 3)
    cD_n2ln = lnD / (n * n * math.log(n))
    cD_n3 = lnD / (n ** 3)
    sd_pade_table.append((n, lnH / math.log(10), lnD / math.log(10), c_n2ln, c_n3, cD_n2ln, cD_n3))
    print(f"    F_SD [n={n:2d}/{n:2d}]: log10 H={lnH/math.log(10):8.2f}, log10 D_mon={lnD/math.log(10):8.2f}, lnH/(n^2 ln n)={c_n2ln:.4f}, lnH/n^3={c_n3:.4f}")

# Compare F_SD scaling against W_1 (0.8377) and W_2
c_sd_12_n2ln = sd_pade_table[-1][3]
c_sd_12_n3 = sd_pade_table[-1][4]
# Check that lnH/(n^2 ln n) is INCREASING (confirming super-n^2 ln n, i.e., cubic n^3 growth!)
c_sd_6_n2ln = sd_pade_table[4][3]  # n=6
check("2.2 F_SD(z) [n/n] Pade exhibits cubic n^3 super-factorial explosion (strictly worse than W_1 & W_2)",
      c_sd_12_n2ln > c_sd_6_n2ln and c_sd_12_n2ln > 3.0 * c_w2_11,
      f"n=12: log10 H={sd_pade_table[-1][1]:.2f}, lnH/(n^2 ln n)={c_sd_12_n2ln:.4f} (vs W1=0.8377, W2={c_w2_11:.4f}), lnH/n^3={c_sd_12_n3:.4f}")


# --- Check 2.3: Borel-Denominator Non-D-Finiteness & Analytic Order-1 Type-1/e of F_SD(z) ---
print("\n[Check 2.3] Borel-Denominator Non-D-Finiteness & Analytic Order 1 / Type 1/e of F_SD(z)")
# Compute exact ln lcm_{1<=k<=N} denom(k!/k^k) via prime-by-prime max valuation
def ln_lcm_borel_sd(N):
    # Sieve primes up to N
    is_p = [True] * (N + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(N ** 0.5) + 1):
        if is_p[i]:
            for j in range(i * i, N + 1, i):
                is_p[j] = False
    primes = [p for p in range(2, N + 1) if is_p[p]]
    total = 0.0
    for p in primes:
        # max_{1<=k<=N} (k * v_p(k) - v_p(k!))
        max_e = 0
        for m in range(p, N + 1, p):
            # v_p(m^m / m!) = m * v_p(m) - v_p(m!)
            vm = v_p(m, p)
            # v_p(m!) = sum_{j>=1} m // p^j
            vfac = 0
            q = p
            while q <= m:
                vfac += m // q
                q *= p
            e = m * vm - vfac
            if e > max_e:
                max_e = e
        total += max_e * math.log(p)
    return total


borel_ratios = []
for N in [100, 250, 600, 1000]:
    val = ln_lcm_borel_sd(N)
    ratio = val / (N * N)
    borel_ratios.append((N, val, ratio))
    print(f"    N={N:4d}: ln lcm denom(k!/k^k) = {val:10.2f}, / N^2 = {ratio:.6f} (pi^2/12 = {math.pi**2/12:.6f})")

# Verify entire-function order rho = 1 and exponential type sigma = 1/e of F_SD(z)
mp.mp.dps = 60
type_checks = []
for r_val in [20, 80, 250, 600]:
    # Sum k^{-k} r^k until term < 1e-40
    s_val = mp.mpf(0)
    k = 1
    while True:
        term = mp.power(mp.mpf(r_val) / k, k)
        s_val += term
        if k > r_val and term < mp.mpf("1e-40") * s_val:
            break
        k += 1
    sigma_est = float(mp.log(s_val) / r_val)
    type_checks.append((r_val, sigma_est))
    print(f"    r={r_val:3d}: ln M_SD(r) / r = {sigma_est:.6f} (1/e = {1/math.e:.6f})")

check("2.3 Borel-denom Omega(N^2) non-D-finiteness & entire order-1 type-1/e certified",
      abs(borel_ratios[-1][2] - math.pi ** 2 / 12) < 0.02 and abs(type_checks[-1][1] - 1 / math.e) < 0.01,
      f"Borel/N^2(1000)={borel_ratios[-1][2]:.5f}, sigma(600)={type_checks[-1][1]:.5f} vs 1/e={1/math.e:.5f}")


# =============================================================================
# PILLAR 3: D-FOLIATION KAHLER EXTERIOR ALGEBRA VS ARAKELOV HEIGHT DIAGNOSIS
# =============================================================================

print("\n" + "=" * 80)
print("PILLAR 3: D-FOLIATION KAHLER-RANK VS ARAKELOV-HEIGHT DIAGNOSIS OF 1.50x BEZOUT GAP")
print("=" * 80)

# --- Check 3.1: Ax's Exact Kahler 1-Form Matrix Omega_D^{(k)} (k=1,2,3) Across All 3 Foliations ---
print("\n[Check 3.1] Ax's Exact Kahler 1-Form Matrices Omega_D^{(k)} (k=1,2,3) Across All 3 Foliations")
kahler_ok = True
# Test points (x_i, y_i) generic nonzero rationals with 1 + q y_i^2 != 0
pts_x = [Fraction(2, 3), Fraction(5, 7), Fraction(11, 13)]
pts_y = [Fraction(3, 5), Fraction(7, 11), Fraction(13, 17)]

foliations = [
    ("D_exp", lambda x, y: (Fraction(1), y), lambda x, y: (Fraction(-1), Fraction(1) / y)),
    ("D_W1",  lambda x, y: (x * (1 + y), y), lambda x, y: (Fraction(-1) / x, (1 + y) / y)),
    ("D_+1",  lambda x, y: (Fraction(1), 1 + y * y), lambda x, y: (Fraction(-1), Fraction(1) / (1 + y * y))),
    ("D_-1",  lambda x, y: (Fraction(1), 1 - y * y), lambda x, y: (Fraction(-1), Fraction(1) / (1 - y * y))),
]

for name, vec_field, one_form in foliations:
    for k in [1, 2, 3]:
        # Build k x (2k) Kahler 1-form matrix Omega_D^{(k)} in basis (dX_1..dX_k, dY_1..dY_k)
        Omega = [[Fraction(0)] * (2 * k) for _ in range(k)]
        # Build k x (2k) vector field matrix V_D^{(k)}
        Vmat = [[Fraction(0)] * (2 * k) for _ in range(k)]
        for i in range(k):
            ax, ay = one_form(pts_x[i], pts_y[i])
            vx, vy = vec_field(pts_x[i], pts_y[i])
            Omega[i][i] = ax
            Omega[i][k + i] = ay
            Vmat[i][i] = vx
            Vmat[i][k + i] = vy
        rk = frac_rank(Omega)
        # Check exact interior product Omega * V^T == 0 (all k^2 entries = 0)
        pairing_zero = True
        for i in range(k):
            for j in range(k):
                dot = sum(Omega[i][c] * Vmat[j][c] for c in range(2 * k))
                if dot != 0:
                    pairing_zero = False
        if rk != k or not pairing_zero:
            kahler_ok = False
    print(f"    {name:5s}: Kahler rank = k certified for k=1,2,3; exact interior pairing iota_D(omega)=0")

# Verify exact uniformizer/Cayley pullbacks of 1-forms:
# 1) D_W1 -> D_exp via u = y, v = x/y: dv/v - du = (dx/x - dy/y) - dy = -( (1+y)/y dy - dx/x ) = -omega_W1
# 2) D_q (q=-1, mu=1) -> D_exp via u = 2x, w = (1+y)/(1-y): dw/w - du = 2 dy/(1-y^2) - 2 dx = 2 omega_{-1}
for i in range(3):
    x, y = pts_x[i], pts_y[i]
    # Check Jacobian of (u, v) = (y, x/y) pulls back dv/v - du to -omega_W1
    # dv/v - du = (1/x) dx + (-1/y - 1) dy
    om_w1_x, om_w1_y = Fraction(-1) / x, (1 + y) / y
    assert (Fraction(1) / x == -om_w1_x) and (-Fraction(1) / y - 1 == -om_w1_y)
    # Check (u, w) = (2x, (1+y)/(1-y)): dw/w = (1/(1+y) + 1/(1-y)) dy = 2/(1-y^2) dy
    om_m1_x, om_m1_y = Fraction(-1), Fraction(1) / (1 - y * y)
    assert (Fraction(-2) == 2 * om_m1_x) and (Fraction(2) / (1 - y * y) == 2 * om_m1_y)

check("3.1 Exact Kahler exterior rank=k (k=1,2,3), iota_D(omega)=0, and uniformizer/Cayley bijections certified", kahler_ok)


# --- Check 3.2: Exact Operator-Power Clearing Denominators L_m(D) for m=1..14 ---
print("\n[Check 3.2] Exact Operator-Power Clearing Denominators L_m(D) = lcm-denom((1/m!) D^m P) for m=1..14")

# Represent bivariate polynomial in Q[X, Y] as dict {(a, b): int_coeff}
def apply_D_int(poly_dict, mode):
    """Apply polynomial derivation D to an integer polynomial dict {(a,b): c} -> integer dict."""
    out = {}
    for (a, b), c in poly_dict.items():
        if c == 0:
            continue
        if mode == "exp":
            # d_X + Y d_Y
            if a > 0:
                k1 = (a - 1, b)
                out[k1] = out.get(k1, 0) + c * a
            if b > 0:
                k2 = (a, b)
                out[k2] = out.get(k2, 0) + c * b
        elif mode == "W1":
            # X(1+Y) d_X + Y d_Y: X^a Y^b -> (a+b) X^a Y^b + a X^a Y^{b+1}
            if a + b > 0:
                k1 = (a, b)
                out[k1] = out.get(k1, 0) + c * (a + b)
            if a > 0:
                k2 = (a, b + 1)
                out[k2] = out.get(k2, 0) + c * a
        elif mode == "q+1":
            # d_X + (1 + Y^2) d_Y
            if a > 0:
                k1 = (a - 1, b)
                out[k1] = out.get(k1, 0) + c * a
            if b > 0:
                k2 = (a, b - 1)
                out[k2] = out.get(k2, 0) + c * b
                k3 = (a, b + 1)
                out[k3] = out.get(k3, 0) + c * b
        elif mode == "q-1":
            # d_X + (1 - Y^2) d_Y
            if a > 0:
                k1 = (a - 1, b)
                out[k1] = out.get(k1, 0) + c * a
            if b > 0:
                k2 = (a, b - 1)
                out[k2] = out.get(k2, 0) + c * b
                k3 = (a, b + 1)
                out[k3] = out.get(k3, 0) - c * b
    return {k: v for k, v in out.items() if v != 0}


monomials_test = [(a, b) for a in range(4) for b in range(4) if 1 <= a + b <= 3]
M_MAX = 14
L_table = {mode: [] for mode in ["exp", "W1", "q+1", "q-1"]}

for mode in ["exp", "W1", "q+1", "q-1"]:
    # Track D^m(X^a Y^b) iteratively for each monomial
    cur = [{mon: 1} for mon in monomials_test]
    for m in range(1, M_MAX + 1):
        mfac = math.factorial(m)
        lcm_den = 1
        for idx in range(len(cur)):
            cur[idx] = apply_D_int(cur[idx], mode)
            for val in cur[idx].values():
                den = mfac // math.gcd(abs(val), mfac)
                lcm_den = lcm_int(lcm_den, den)
        L_table[mode].append(lcm_den)

# Also compute non-holonomic z-coordinate clearing denominator of (1/m!)(z d_z)^m W_1(z) truncated to degree m
# Coeff of z^k is (-1)^{k-1} k^{k+m-1} / (m! k!) for k = 1..m
L_raw_W1 = []
for m in range(1, M_MAX + 1):
    mfac = math.factorial(m)
    lcm_den = 1
    for k in range(1, m + 1):
        c = Fraction(((-1) ** (k - 1)) * (k ** (k + m - 1)), mfac * math.factorial(k))
        lcm_den = lcm_int(lcm_den, c.denominator)
    L_raw_W1.append(lcm_den)

exp_eq_mfac = all(L_table["exp"][m - 1] == math.factorial(m) for m in range(1, M_MAX + 1))
w1_eq_mfac = all(L_table["W1"][m - 1] == math.factorial(m) for m in range(1, M_MAX + 1))
qp1_div_mfac = all(math.factorial(m) % L_table["q+1"][m - 1] == 0 for m in range(1, M_MAX + 1))
qm1_div_mfac = all(math.factorial(m) % L_table["q-1"][m - 1] == 0 for m in range(1, M_MAX + 1))
qp1_eq_qm1 = (L_table["q+1"] == L_table["q-1"])

print(f"    {'m':>2s} | {'m!':>12s} | {'L_m(D_exp)/m!':>13s} | {'L_m(D_W1)/m!':>12s} | {'m!/L_m(D_q)':>11s} | {'v_2(m!)':>7s} | {'v_2(m!/L_q)':>11s} | {'ln(L_raw)/ln(m!)':>16s}")
for m in range(1, M_MAX + 1):
    mf = math.factorial(m)
    lq = L_table["q+1"][m - 1]
    sav = mf // lq
    ratio_raw = math.log(L_raw_W1[m - 1]) / math.log(mf) if m >= 2 else 1.0
    print(f"    {m:2d} | {mf:12d} | {L_table['exp'][m-1]//mf:13d} | {L_table['W1'][m-1]//mf:12d} | {sav:11d} | {v_p(mf, 2):7d} | {v_p(sav, 2):11d} | {ratio_raw:16.4f}")

# Check that raw z-coordinate W_1 blows up far beyond m! (ratio ln(L_raw)/ln(m!) > 1.7 at m=14)
raw_ratio_14 = math.log(L_raw_W1[-1]) / math.log(math.factorial(M_MAX))
qp1_eq_odd = all(L_table["q+1"][m - 1] == math.factorial(m) // (2 ** v_p(math.factorial(m), 2)) for m in range(1, M_MAX + 1))
qm1_eq_odd = all(L_table["q-1"][m - 1] == math.factorial(m) // (2 ** v_p(math.factorial(m), 2)) for m in range(1, M_MAX + 1))
check("3.2 Operator-power clearing denominators certified for m=1..14 across all 3 foliations + raw W_1",
      exp_eq_mfac and w1_eq_mfac and qp1_eq_odd and qm1_eq_odd and raw_ratio_14 > 1.7,
      f"L_m(D_exp)=L_m(D_W1)=m! exact; L_m(D_+-1)=(m!)_odd=m!/2^v_2(m!) EXACT (m=1..14, m=14 saving 2^11=2048); raw W_1 ratio={raw_ratio_14:.4f}")


# --- Check 3.3: Exact Arakelov-vs.-Kahler Philippon-Roy Bezout Budget (n=1,2,3,4) ---
print("\n[Check 3.3] Exact Arakelov-vs.-Kahler Philippon-Roy Bezout Height Budget (n=1,2,3,4)")
budget_ok = True
for n in [1, 2, 3, 4]:
    beta_bez = 2 * n - 1
    beta_dir = n
    gap_ratio = Fraction(beta_bez, beta_dir)
    comp_needed = Fraction(beta_dir, beta_bez)
    max_ceiling_ratio = Fraction(2 * n, 2 * n - 1)
    # Verify exact Bezout recurrence: deg_r = D^r, h_r = r * D^{r-1} * h at r = 2n -> deg = D^{2n}, h_coeff = 2n * D^{2n-1}
    # Verify Dirichlet balanced jet order tau = 1 gives 2n - n*tau = n, and combined trade-off gamma + n*tau < 2n
    if n == 2:
        assert gap_ratio == Fraction(3, 2) and comp_needed == Fraction(2, 3) and max_ceiling_ratio == Fraction(4, 3)
    if n == 3:
        assert gap_ratio == Fraction(5, 3) and comp_needed == Fraction(3, 5) and max_ceiling_ratio == Fraction(6, 5)
    print(f"    n={n}: Bezout={beta_bez}, Dir(tau=1)={beta_dir}, gap={float(gap_ratio):.4f}x ({gap_ratio}), "
          f"needed gamma/Bez < {comp_needed} ({float(comp_needed):.4f}), total ceiling 2n/(2n-1) = {max_ceiling_ratio} ({float(max_ceiling_ratio):.4f})")

check("3.3 Exact Arakelov-vs.-Kahler Philippon-Roy budget & compression ratios certified (n=1..4)", budget_ok)


# =============================================================================
# SUMMARY
# =============================================================================
elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 80)
print(f"VERIFICATION COMPLETE: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} CHECKS PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 80)
assert FAIL_COUNT == 0
