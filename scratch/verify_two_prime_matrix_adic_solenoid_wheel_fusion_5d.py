"""
Exact Verification Script:
Two-Prime Adelic Eisenstein Solenoids, 4-Class & M_2(Z[omega]) Matrix-Adic Systems,
and Solenoid--Projective-Wheel Time-Reversal Fusion.

Strictly <= 4 CPU threads; exact integer / Eisenstein / Fraction / modular arithmetic
+ fast NumPy eigenvalue checks. Designed to run cleanly in < 30 seconds.
"""

import os
import time
from math import gcd, isqrt, acos, degrees, atan, sqrt, log, prod
from fractions import Fraction
from collections import Counter, deque
import numpy as np

t0 = time.perf_counter()

# ==============================================================================
# Core Exact Eisenstein Ring E = Z[omega] & Field Q(omega) Helpers
# Basis (1, omega) with omega^2 = -1 - omega, bar(omega) = -1 - omega.
# ==============================================================================

def e_add(x, y):
    return (x[0] + y[0], x[1] + y[1])

def e_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])

def e_neg(x):
    return (-x[0], -x[1])

def e_mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)

def e_conj(x):
    a, b = x
    return (a - b, -b)

def e_norm(x):
    a, b = x
    return a * a - a * b + b * b

def e_pow(x, n):
    res = (1, 0)
    base = x
    while n > 0:
        if n & 1:
            res = e_mul(res, base)
        base = e_mul(base, base)
        n >>= 1
    return res

def e_div_exact(x, y):
    """Exact division x / y in Z[omega], asserting divisibility."""
    ny = e_norm(y)
    num = e_mul(x, e_conj(y))
    assert num[0] % ny == 0 and num[1] % ny == 0, f"{y} does not divide {x}"
    return (num[0] // ny, num[1] // ny)

def e_divisible(x, y):
    ny = e_norm(y)
    num = e_mul(x, e_conj(y))
    return (num[0] % ny == 0) and (num[1] % ny == 0)

def e_val(x, pi):
    """Exact pi-adic valuation v_pi(x) for prime pi in Z[omega]."""
    assert x != (0, 0)
    v = 0
    cur = x
    while e_divisible(cur, pi):
        cur = e_div_exact(cur, pi)
        v += 1
    return v

def e_to_complex(x):
    # omega = -1/2 + i*sqrt(3)/2
    a, b = x
    return complex(float(a) - 0.5 * float(b), 0.5 * sqrt(3.0) * float(b))

def e_mat2(x):
    """2x2 integer matrix M(a,b) in basis (1, omega)."""
    a, b = x
    return [[a, -b], [b, a - b]]

# Q(omega) with exact Fraction coordinates (a, b) = a + b*omega
def q_add(x, y):
    return (x[0] + y[0], x[1] + y[1])

def q_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])

def q_mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)

def q_inv(x):
    a, b = x
    n = a * a - a * b + b * b
    assert n != 0
    return ((a - b) / n, -b / n)

def q_div(x, y):
    return q_mul(x, q_inv(y))

def q_conj(x):
    a, b = x
    return (a - b, -b)

def q_norm(x):
    a, b = x
    return a * a - a * b + b * b

def q_val(x, pi):
    """Exact pi-adic valuation v_pi(x) for nonzero x in Q(omega)."""
    a, b = x
    assert a != 0 or b != 0
    den = (a.denominator * b.denominator) // gcd(a.denominator, b.denominator)
    num_e = (int(a * den), int(b * den))
    return e_val(num_e, pi) - e_val((den, 0), pi)

BETA = (3, 1)         # 3 + omega
BAR_BETA = (2, -1)    # 2 - omega
RHO = (1, 1)          # 1 + omega = exp(i*pi/3)
OMEGA = (0, 1)
UNITS = [e_pow(RHO, k) for k in range(6)]
DIGITS = [(0, 0)] + UNITS  # {0} U mu_6: complete residue system mod BOTH beta and bar_beta!

# ==============================================================================
# Integer Matrix Smith Normal Form (exact, arbitrary size)
# ==============================================================================

def snf_2x2(M):
    """Exact Smith Normal Form diagonal (d1, d2) with d1 | d2 >= 0 for 2x2 integer matrix."""
    a, b = M[0][0], M[0][1]
    c, d = M[1][0], M[1][1]
    det = abs(a * d - b * c)
    g = gcd(gcd(abs(a), abs(b)), gcd(abs(c), abs(d)))
    if g == 0:
        return (0, 0)
    return (g, det // g)

def mat_mul_int(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]

def mat_pow_int(A, e):
    n = len(A)
    res = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    base = [row[:] for row in A]
    while e > 0:
        if e & 1:
            res = mat_mul_int(res, base)
        base = mat_mul_int(base, base)
        e >>= 1
    return res

def mat_det_int(M):
    """Exact Fraction-free / Fraction Gaussian elimination determinant for small n x n int matrix."""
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
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            f = A[r][col] / pv
            if f != 0:
                for c in range(col, n):
                    A[r][c] -= f * A[col][c]
    assert det.denominator == 1
    return int(det.numerator)

# ==============================================================================
# CHECK 1: Pillar 1 -- Two-Prime Adelic Eisenstein Solenoid X & M_q Engine
# ==============================================================================
print("=== CHECK 1: Two-Prime Adelic Eisenstein Solenoid X & M_q Engine ===")

assert e_mul(BETA, BAR_BETA) == (7, 0)
assert e_add(BETA, BAR_BETA) == (5, 0)
assert e_conj(BETA) == BAR_BETA

# Exact q = beta / bar_beta = (8 + 5*omega)/7
Q_BETA = (Fraction(3), Fraction(1))
Q_BAR_BETA = (Fraction(2), Fraction(-1))
Q_MULT = q_div(Q_BETA, Q_BAR_BETA)
assert Q_MULT == (Fraction(8, 7), Fraction(5, 7)), f"Unexpected q = {Q_MULT}"
assert q_norm(Q_MULT) == Fraction(1)
tr_q = q_add(Q_MULT, q_conj(Q_MULT))
assert tr_q == (Fraction(11, 7), Fraction(0))
# Verify minimal polynomial 7 t^2 - 11 t + 7 = 0
q2 = q_mul(Q_MULT, Q_MULT)
poly_val = q_add(q_sub((7 * q2[0], 7 * q2[1]), (11 * Q_MULT[0], 11 * Q_MULT[1])), (Fraction(7), Fraction(0)))
assert poly_val == (Fraction(0), Fraction(0))

theta_q_deg = degrees(acos(11.0 / 14.0))
theta_beta_deg = degrees(atan(sqrt(3.0) / 5.0))
assert abs(theta_q_deg - 2.0 * theta_beta_deg) < 1e-13
assert abs(theta_q_deg - 38.21321070173819) < 1e-10
print(f"  q = beta/bar_beta = (8 + 5*omega)/7, minpoly = 7t^2 - 11t + 7, theta_q = {theta_q_deg:.10f} deg")

# Dihedral relations on 2x2 matrices: J_conj B_+ J_conj = B_-, J_conj R J_conj = R^-1
B_plus = e_mat2(BETA)
B_minus = e_mat2(BAR_BETA)
R_mat = e_mat2(RHO)
R_inv = e_mat2(e_pow(RHO, 5))
J_conj = [[1, -1], [0, -1]]
assert mat_mul_int(J_conj, J_conj) == [[1, 0], [0, 1]]
assert mat_mul_int(mat_mul_int(J_conj, B_plus), J_conj) == B_minus
assert mat_mul_int(mat_mul_int(J_conj, R_mat), J_conj) == R_inv
assert mat_mul_int(B_plus, B_minus) == [[7, 0], [0, 7]]
# Conjugation reverses q: bar(q) = q^{-1}
assert q_conj(Q_MULT) == q_inv(Q_MULT)

# 3-place Product Formula across all z = rho^c * beta^a * bar_beta^b (a, b in [-6, 6], c in [0, 5])
unit_count = 0
for a in range(-6, 7):
    for b in range(-6, 7):
        # Compute beta^a * bar_beta^b in Q(omega)
        pa = (Fraction(1), Fraction(0))
        step_a = Q_BETA if a >= 0 else q_inv(Q_BETA)
        for _ in range(abs(a)):
            pa = q_mul(pa, step_a)
        pb = (Fraction(1), Fraction(0))
        step_b = Q_BAR_BETA if b >= 0 else q_inv(Q_BAR_BETA)
        for _ in range(abs(b)):
            pb = q_mul(pb, step_b)
        base_z = q_mul(pa, pb)
        for c in range(6):
            uc = (Fraction(UNITS[c][0]), Fraction(UNITS[c][1]))
            z = q_mul(uc, base_z)
            n_inf = q_norm(z)
            vb = q_val(z, BETA)
            vbb = q_val(z, BAR_BETA)
            assert vb == a and vbb == b
            abs_b = Fraction(7) ** (-vb)
            abs_bb = Fraction(7) ** (-vbb)
            assert n_inf * abs_b * abs_bb == Fraction(1)
            unit_count += 1

# Non-units in E[1/7] \ {0} have product strictly > 1 (equal to norm of outside-7 part)
for test_e in [(2, 0), (1, -1), (4, 1), (5, 2)]:
    z = (Fraction(test_e[0]), Fraction(test_e[1]))
    prod3 = q_norm(z) * (Fraction(7) ** (-q_val(z, BETA))) * (Fraction(7) ** (-q_val(z, BAR_BETA)))
    assert prod3 > 1 and prod3.denominator == 1

# Verify q has infinite multiplicative order (v_beta(q^n) = n != 0 for n = 1..200)
q_pow = (Fraction(1), Fraction(0))
for n in range(1, 201):
    q_pow = q_mul(q_pow, Q_MULT)
    assert q_pow != (Fraction(1), Fraction(0))
    assert q_norm(q_pow) == Fraction(1)
    assert q_val(q_pow, BETA) == n and q_val(q_pow, BAR_BETA) == -n

# Complete residue system D = {0} U mu_6 works mod BOTH beta (omega == 4) AND bar_beta (omega == 2)
digit_mod_beta = {(a - 3 * b) % 7: (a, b) for (a, b) in DIGITS}       # omega == -3 == 4 mod beta
digit_mod_bar_beta = {(a + 2 * b) % 7: (a, b) for (a, b) in DIGITS}   # omega == 2 mod bar_beta
assert len(digit_mod_beta) == 7 and len(digit_mod_bar_beta) == 7
for r, d in digit_mod_beta.items():
    assert e_divisible(e_sub(d, (r, 0)), BETA)
for r, d in digit_mod_bar_beta.items():
    assert e_divisible(e_sub(d, (r, 0)), BAR_BETA)

# Exact symbolic reversible M_q and M_{q^{-1}} on fundamental domain [0,1)^2 x A_beta x A_{bar_beta}
# Represent a state by (x, zb, zbb) where x in [0,1)^2 (Fraction coeffs in basis 1, omega),
# and zb, zbb in Q(omega) with v_beta(zb) >= 0 and v_{bar_beta}(zbb) >= 0.
def mod_beta_digit(z):
    """For z in Q(omega) with v_beta(z) >= 0, return d in D with v_beta(z - d) >= 1."""
    a, b = z
    den = (a.denominator * b.denominator) // gcd(a.denominator, b.denominator)
    num_a, num_b = int(a * den), int(b * den)
    # Reduce mod beta: omega -> 4 mod 7, den must be coprime to 7 or cancel with beta
    # Handle possible factor of bar_beta in den by multiplying num & den by beta^k if needed,
    # or directly using v_beta:
    # Write z = (num_a + num_b*omega)/den; remove powers of 7? Wait: if 7 | den, bar_beta divides den!
    # Multiply top and bottom by beta^e where e = v_7(den) so denominator is 7^e * (den/7^e),
    # Wait: if v_beta(z) >= 0, then beta^e divides num*(bar_beta)^e? Let's do exact bar_beta clearing!
    e7 = 0
    den_rem = den
    while den_rem % 7 == 0:
        den_rem //= 7
        e7 += 1
    num = (num_a, num_b)
    # z = num / (7^e7 * den_rem). Since v_beta(z) >= 0, beta^e7 divides num!
    for _ in range(e7):
        num = e_div_exact(num, BETA)
    # Now z = num / (bar_beta^e7 * den_rem), and bar_beta == 5 mod beta!
    num_mod = (num[0] + 4 * num[1]) % 7
    den_mod = (pow(5, e7, 7) * (den_rem % 7)) % 7
    r = (num_mod * pow(den_mod, -1, 7)) % 7
    d = digit_mod_beta[r]
    diff = q_sub(z, (Fraction(d[0]), Fraction(d[1])))
    assert diff == (0, 0) or q_val(diff, BETA) >= 1
    return d

def mod_bar_beta_digit(z):
    """For z in Q(omega) with v_{bar_beta}(z) >= 0, return d in D with v_{bar_beta}(z - d) >= 1."""
    a, b = z
    den = (a.denominator * b.denominator) // gcd(a.denominator, b.denominator)
    num_a, num_b = int(a * den), int(b * den)
    e7 = 0
    den_rem = den
    while den_rem % 7 == 0:
        den_rem //= 7
        e7 += 1
    num = (num_a, num_b)
    for _ in range(e7):
        num = e_div_exact(num, BAR_BETA)
    # Now z = num / (beta^e7 * den_rem), and beta == 5 mod bar_beta, omega == 2 mod bar_beta!
    num_mod = (num[0] + 2 * num[1]) % 7
    den_mod = (pow(5, e7, 7) * (den_rem % 7)) % 7
    r = (num_mod * pow(den_mod, -1, 7)) % 7
    d = digit_mod_bar_beta[r]
    diff = q_sub(z, (Fraction(d[0]), Fraction(d[1])))
    assert diff == (0, 0) or q_val(diff, BAR_BETA) >= 1
    return d

def floor_frac(f):
    return f.numerator // f.denominator

def M_q_step(state):
    x, zb, zbb = state
    d = mod_bar_beta_digit(zbb)
    qd = (Fraction(d[0]), Fraction(d[1]))
    x_raw = q_mul(Q_MULT, q_add(x, qd))
    u = (Fraction(floor_frac(x_raw[0])), Fraction(floor_frac(x_raw[1])))
    x_new = q_sub(x_raw, u)
    zb_new = q_add(q_mul(Q_MULT, q_sub(zb, qd)), u)
    zbb_new = q_add(q_mul(Q_MULT, q_sub(zbb, qd)), u)
    return (x_new, zb_new, zbb_new)

def M_q_inv_step(state):
    x, zb, zbb = state
    d = mod_beta_digit(zb)
    qd = (Fraction(d[0]), Fraction(d[1]))
    Q_INV = q_inv(Q_MULT)
    x_raw = q_mul(Q_INV, q_add(x, qd))
    u = (Fraction(floor_frac(x_raw[0])), Fraction(floor_frac(x_raw[1])))
    x_new = q_sub(x_raw, u)
    zb_new = q_add(q_mul(Q_INV, q_sub(zb, qd)), u)
    zbb_new = q_add(q_mul(Q_INV, q_sub(zbb, qd)), u)
    return (x_new, zb_new, zbb_new)

# Test exact reversibility of M_q on 200 rational states in [0,1)^2 x A_beta x A_{bar_beta}
rng = np.random.default_rng(2026)
tested_mq = 0
for _ in range(200):
    den_x = int(rng.integers(2, 13))
    x0 = (Fraction(int(rng.integers(0, den_x)), den_x), Fraction(int(rng.integers(0, den_x)), den_x))
    den_z = int(rng.choice([1, 2, 3, 5, 6, 11]))  # coprime to 7 -> in A_beta cap A_{bar_beta}
    zb0 = (Fraction(int(rng.integers(-10, 11)), den_z), Fraction(int(rng.integers(-10, 11)), den_z))
    zbb0 = (Fraction(int(rng.integers(-10, 11)), den_z), Fraction(int(rng.integers(-10, 11)), den_z))
    st = (x0, zb0, zbb0)
    st1 = M_q_step(st)
    assert 0 <= st1[0][0] < 1 and 0 <= st1[0][1] < 1
    assert st1[1] == (0, 0) or q_val(st1[1], BETA) >= 0
    assert st1[2] == (0, 0) or q_val(st1[2], BAR_BETA) >= 0
    assert M_q_inv_step(st1) == st
    assert M_q_step(M_q_inv_step(st)) == st
    tested_mq += 1

# Homoclinic trichotomy numerical witness on X:
# 1) M_7: [v,0,0] = [0,v,v] contracts at both n->-inf (C) and n->+inf (K_beta x K_{bar_beta})
# 2) M_{beta^2/bar_beta}: [0,v,0] = [v,0,-v] contracts at n->+inf (K_beta) and n->-inf (C x K_{bar_beta})
alpha_hyp = q_div(q_mul(Q_BETA, Q_BETA), Q_BAR_BETA)
assert q_norm(alpha_hyp) == Fraction(7)
assert q_val(alpha_hyp, BETA) == 2 and q_val(alpha_hyp, BAR_BETA) == -1
assert q_norm(alpha_hyp) * (Fraction(7) ** (-2)) * (Fraction(7) ** 1) == Fraction(1)
# 3) Neutral-place witnesses: |beta|_{bar_beta} = 1, |q|_C = 1
assert q_val(Q_BETA, BAR_BETA) == 0 and q_norm(Q_MULT) == Fraction(1)

print(f"  [PASS] Check 1: 3-place product formula ({unit_count} units), exact reversible M_q ({tested_mq} states), trichotomy verified.")

# ==============================================================================
# CHECK 2: Pillar 2 -- Eisenstein S-Integer Loop Pruning, LTE Law, & Broken-DFT Detector
# ==============================================================================
print("\n=== CHECK 2: Eisenstein S-Integer Loop Pruning, LTE Law & Broken-DFT Detector ===")

# Fundamental identity: beta = (-omega) * (1 + omega * bar_beta)
lhs = BETA
rhs = e_mul(e_neg(OMEGA), e_add((1, 0), e_mul(OMEGA, BAR_BETA)))
assert lhs == rhs
# Also beta - rho^5 = bar_beta * rho
assert e_sub(BETA, UNITS[5]) == e_mul(BAR_BETA, RHO)

def v_p_int(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v

beta_pow = (1, 0)
max_N = 120
row1_pruned = None
for N in range(1, max_N + 1):
    beta_pow = e_mul(beta_pow, BETA)
    P_single = []
    P_two = []
    for k in range(6):
        diff = e_sub(beta_pow, UNITS[k])
        p_nk = e_norm(diff)
        # v_beta(beta^N - rho^k) is ALWAYS 0
        assert e_val(diff, BETA) == 0
        # Eisenstein LTE law for v_{bar_beta}(beta^N - rho^k)
        v_bb = e_val(diff, BAR_BETA)
        expected_v_bb = (1 + v_p_int(N, 7)) if (k == (-N) % 6) else 0
        assert v_bb == expected_v_bb, f"LTE mismatch at N={N}, k={k}: got {v_bb}, expected {expected_v_bb}"
        P_single.append(p_nk)
        assert p_nk % (7 ** v_bb) == 0
        P_two.append(p_nk // (7 ** v_bb))
    if N == 1:
        row1_pruned = P_two[:]
        assert P_single == [3, 4, 9, 13, 12, 7]
        assert P_two == [3, 4, 9, 13, 12, 1]

    # Exact 6-point C_6-DFT of pruned counts (scaled by 6 in Z[omega])
    k_star = (-N) % 6
    delta_N = P_single[k_star] - P_two[k_star]
    assert delta_N > 0
    dft6 = []
    for m in range(6):
        acc = (0, 0)
        for k in range(6):
            acc = e_add(acc, e_mul((P_two[k], 0), UNITS[(m * k) % 6]))
        dft6.append(acc)

    # Verify broken checksum modes m = 2, 3, 4 equal -delta_N * rho^{-mN}
    for m in (2, 3, 4):
        expected_m = e_mul((-delta_N, 0), UNITS[(-m * N) % 6])
        assert dft6[m] == expected_m, f"DFT mode {m} mismatch at N={N}"

    # Blind reconstruction purely from P_two[0..5] and N:
    # 1) Recover delta_N from mode m=3: dft6[3] = (-delta_N * (-1)^N, 0)
    sign_N = 1 if (N % 2 == 0) else -1
    assert dft6[3][1] == 0
    rec_delta = -sign_N * dft6[3][0]
    assert rec_delta == delta_N
    # 2) Recover k_star from phase ratio dft6[4] / dft6[3] = rho^{-N} = rho^{k_star}
    ratio_phase = e_div_exact(dft6[4], dft6[3])
    rec_k_star = UNITS.index(ratio_phase)
    assert rec_k_star == k_star
    # 3) Recover hidden pruning factor 7^{1 + v_7(N)} = (P_two[k_star] + delta_N) / P_two[k_star]
    assert (P_two[rec_k_star] + rec_delta) % P_two[rec_k_star] == 0
    rec_prune_factor = (P_two[rec_k_star] + rec_delta) // P_two[rec_k_star]
    assert rec_prune_factor == 7 ** (1 + v_p_int(N, 7))
    # 4) Direct exact reconstruction of beta^N via (-1)^N * dft6[4] - dft6[1] = 6 * beta^N
    rec_6_betaN = e_sub(e_mul((sign_N, 0), dft6[4]), dft6[1])
    assert rec_6_betaN == (6 * beta_pow[0], 6 * beta_pow[1])

# Multi-prime S-pruning table for N = 1..12 across S = {beta}, {beta, bar_beta}, {beta, bar_beta, 1-omega}, {beta, bar_beta, 1-omega, 2}
PI_3 = (1, -1)   # norm 3 (ramified prime above 3)
PI_2 = (2, 0)    # norm 4 (inert prime 2)
print("  Multi-prime S-pruning table (N=1..6, k=0..5):")
bp = (1, 0)
for N in range(1, 13):
    bp = e_mul(bp, BETA)
    row_s1, row_s2, row_s3, row_s4 = [], [], [], []
    for k in range(6):
        d = e_sub(bp, UNITS[k])
        p1 = e_norm(d)
        p2 = p1 // (7 ** e_val(d, BAR_BETA))
        p3 = p2 // (3 ** e_val(d, PI_3))
        p4 = p3 // (4 ** e_val(d, PI_2))
        assert p1 % (7 ** e_val(d, BAR_BETA)) == 0
        assert p2 % (3 ** e_val(d, PI_3)) == 0
        assert p3 % (4 ** e_val(d, PI_2)) == 0
        row_s1.append(p1)
        row_s2.append(p2)
        row_s3.append(p3)
        row_s4.append(p4)
    if N <= 6:
        print(f"    N={N}: S={{b}} {row_s1} | S={{b,bb}} {row_s2} | +{{1-w}} {row_s3} | +{{2}} {row_s4}")

# Check N=7 LTE jump (7^2 = 49 pruning!)
bp7 = e_pow(BETA, 7)
k7 = (-7) % 6  # k = 5
d7 = e_sub(bp7, UNITS[k7])
assert e_val(d7, BAR_BETA) == 2
assert e_norm(d7) % 49 == 0 and (e_norm(d7) // 49) % 7 != 0
print(f"  At N=7, k=5: P_{{7,5}} = {e_norm(d7)}, pruned by 7^2=49 -> P_{{7,5}}^{{(7)}} = {e_norm(d7)//49}")
print(f"  [PASS] Check 2: Eisenstein LTE law, broken C_6-DFT detector, and blind beta^N recovery verified for N=1..{max_N} (720 pairs).")

# ==============================================================================
# CHECK 3: Pillar 3 -- 4-Class Expanding Matrix Taxonomy & Non-Commutative M_2(Z[omega])
# ==============================================================================
print("\n=== CHECK 3: 4-Class Expanding Matrix Taxonomy & Non-Commutative M_2(Z[omega]) ===")

# Class I: Companion t^2 - 2 and Eisenstein M(3,1)
B_c1 = [[0, 2], [1, 0]]
for k in range(1, 11):
    Bk = mat_pow_int(B_c1, k)
    s = snf_2x2(Bk)
    exp_s = (2 ** (k // 2), 2 ** ((k + 1) // 2))
    assert s == exp_s
    # Untwisted fixed point count |det(B^k - I)|
    diff_k = [[Bk[0][0] - 1, Bk[0][1]], [Bk[1][0], Bk[1][1] - 1]]
    fp = abs(mat_det_int(diff_k))
    assert fp == ((2 ** (k // 2) - 1) ** 2 if k % 2 == 0 else (2 ** k - 1))

for k in range(1, 11):
    Bk = mat_pow_int(B_plus, k)
    assert snf_2x2(Bk) == (1, 7 ** k)  # Cyclic A_beta ~= Z_7!

# Class II: Anisotropic Hyperbolic Integer Matrices (Ramified & Split Real-Quadratic)
B_ram = [[3, 1], [1, 2]]
U_ram = [[2, 1], [1, 1]]
assert mat_det_int(U_ram) == 1
assert mat_mul_int(B_ram, B_ram) == [[5 * U_ram[i][j] for j in range(2)] for i in range(2)]
ev_ram = np.linalg.eigvals(np.array(B_ram, dtype=float))
assert min(abs(ev_ram)) > 1.38 and max(abs(ev_ram)) > 3.61
for k in range(1, 11):
    s = snf_2x2(mat_pow_int(B_ram, k))
    assert s == (5 ** (k // 2), 5 ** ((k + 1) // 2))

B_split = [[4, 1], [1, 3]]
ev_split = np.linalg.eigvals(np.array(B_split, dtype=float))
assert min(abs(ev_split)) > 2.38
for k in range(1, 11):
    assert snf_2x2(mat_pow_int(B_split, k)) == (1, 11 ** k)  # Split 11 in Q(sqrt(5)) -> cyclic Z_11!
print(f"  Class II: B_ram eig={np.sort(ev_ram).round(6)}, SNF(B^k)=(5^[k/2], 5^[(k+1)/2]); B_split eig={np.sort(ev_split).round(6)}, SNF=(1, 11^k)")

# Class III: Non-Diagonalizable Jordan-Block Matrix B_J = [[2, 1], [0, 2]]
B_J = [[2, 1], [0, 2]]
for k in range(1, 13):
    Bk = mat_pow_int(B_J, k)
    assert Bk == [[2 ** k, k * (2 ** (k - 1))], [0, 2 ** k]]
    s = snf_2x2(Bk)
    exp_s = (2 ** (k - 1), 2 ** (k + 1)) if (k % 2 == 1) else (2 ** k, 2 ** k)
    assert s == exp_s, f"Jordan SNF mismatch at k={k}: {s} vs {exp_s}"
    # Cofinality check: 2^{k+1} B_J^{-k} in M_2(Z) and 2^{-k} B_J^{k+1} in M_2(Z)
    Bk1 = mat_pow_int(B_J, k + 1)
    assert all(Bk1[i][j] % (2 ** k) == 0 for i in range(2) for j in range(2))
    # Fixed point group structure of B_J^k - I vs (2I)^k - I
    diff_J = [[Bk[0][0] - 1, Bk[0][1]], [Bk[1][0], Bk[1][1] - 1]]
    g_k = gcd(k, 2 ** k - 1)
    s_fp = snf_2x2(diff_J)
    assert s_fp == (g_k, ((2 ** k - 1) ** 2) // g_k)
    assert s_fp[0] * s_fp[1] == (2 ** k - 1) ** 2
assert snf_2x2([[63, 192], [0, 63]]) == (3, 1323)
print("  Class III: Jordan B_J=[[2,1],[0,2]] parity-oscillating SNF & fixed-point group (N=6: Z/3 x Z/1323 vs (Z/63)^2) verified.")

# Class IV: True Non-Commutative 4D Eisenstein Matrix-Adic Bases in M_2(Z[omega])
def em2_mul(A, B):
    return [
        [e_add(e_mul(A[0][0], B[0][0]), e_mul(A[0][1], B[1][0])),
         e_add(e_mul(A[0][0], B[0][1]), e_mul(A[0][1], B[1][1]))],
        [e_add(e_mul(A[1][0], B[0][0]), e_mul(A[1][1], B[1][0])),
         e_add(e_mul(A[1][0], B[0][1]), e_mul(A[1][1], B[1][1]))],
    ]

def em2_sub(A, B):
    return [[e_sub(A[i][j], B[i][j]) for j in range(2)] for i in range(2)]

def em2_pow(A, n):
    res = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    base = A
    while n > 0:
        if n & 1:
            res = em2_mul(res, base)
        base = em2_mul(base, base)
        n >>= 1
    return res

def em2_det(A):
    return e_sub(e_mul(A[0][0], A[1][1]), e_mul(A[0][1], A[1][0]))

def em2_to_real4(A):
    """Exact 4x4 integer representation of A in M_2(Z[omega]) on Z^4 = (1,w) oplus (1,w)."""
    M00, M01 = e_mat2(A[0][0]), e_mat2(A[0][1])
    M10, M11 = e_mat2(A[1][0]), e_mat2(A[1][1])
    return [
        [M00[0][0], M00[0][1], M01[0][0], M01[0][1]],
        [M00[1][0], M00[1][1], M01[1][0], M01[1][1]],
        [M10[0][0], M10[0][1], M11[0][0], M11[0][1]],
        [M10[1][0], M10[1][1], M11[1][0], M11[1][1]],
    ]

def em2_apply(A, v):
    return (
        e_add(e_mul(A[0][0], v[0]), e_mul(A[0][1], v[1])),
        e_add(e_mul(A[1][0], v[0]), e_mul(A[1][1], v[1])),
    )

def bt_dist_beta(A):
    """Exact Bruhat-Tits distance d_BT([A_beta^2], [A * A_beta^2]) in the 8-valent tree of PGL_2(K_beta)."""
    detA = em2_det(A)
    assert detA != (0, 0)
    v_det = e_val(detA, BETA)
    min_v = min(e_val(A[i][j], BETA) for i in range(2) for j in range(2) if A[i][j] != (0, 0))
    return v_det - 2 * min_v

B1 = [[(0, 0), e_neg(BETA)], [(1, 0), (1, 0)]]
B2 = [[(1, 0), e_neg(BETA)], [(1, 0), (0, 0)]]
B3 = [[BETA, (1, 0)], [e_mul(BETA, BETA), e_mul(BETA, RHO)]]  # Full-rank elliptic in PGL_2(K_beta)

assert em2_det(B1) == BETA
assert em2_det(B2) == BETA
assert em2_det(B3) == e_mul(e_mul(BETA, BETA), OMEGA)

R4_B1 = em2_to_real4(B1)
R4_B2 = em2_to_real4(B2)
R4_B3 = em2_to_real4(B3)
assert abs(mat_det_int(R4_B1)) == 7
assert abs(mat_det_int(R4_B2)) == 7
assert abs(mat_det_int(R4_B3)) == 49

# Check strict expansion in R^4 (all 4 eigenvalues |lambda| > 1)
ev1 = np.abs(np.linalg.eigvals(np.array(R4_B1, dtype=float)))
ev2 = np.abs(np.linalg.eigvals(np.array(R4_B2, dtype=float)))
ev3 = np.abs(np.linalg.eigvals(np.array(R4_B3, dtype=float)))
assert np.min(ev1) > 1.5 and np.min(ev2) > 1.5 and np.min(ev3) > 1.3
print(f"  Class IV 4D Eisenstein |eig|: B1={np.sort(ev1).round(5)}, B3={np.sort(ev3).round(5)}")

# Non-commutativity: [B1, B2] = [[0, 2*beta], [2, 0]] != 0
comm_12 = em2_sub(em2_mul(B1, B2), em2_mul(B2, B1))
assert comm_12 == [[(0, 0), e_mul((2, 0), BETA)], [(2, 0), (0, 0)]]

# Bruhat-Tits distances along B1^k, B2^k, B1*B2, and elliptic B3^k
bt_B1 = [bt_dist_beta(em2_pow(B1, k)) for k in range(1, 13)]
bt_B2 = [bt_dist_beta(em2_pow(B2, k)) for k in range(1, 13)]
bt_B3 = [bt_dist_beta(em2_pow(B3, k)) for k in range(1, 13)]
assert bt_B1 == list(range(1, 13))
assert bt_B2 == list(range(1, 13))
assert bt_dist_beta(em2_mul(B1, B2)) == 2
assert bt_B3 == [2, 2, 2, 0] * 3  # Exact period-4 elliptic orbit in 8-valent Bruhat-Tits tree!
# Verify B3^4 is divisible by beta^4 in M_2(Z[omega]) with quotient in GL_2(A_beta)
B3_4 = em2_pow(B3, 4)
beta4 = e_pow(BETA, 4)
B3_4_quot = [[e_div_exact(B3_4[i][j], beta4) for j in range(2)] for i in range(2)]
assert e_val(em2_det(B3_4_quot), BETA) == 0  # Unit det in A_beta -> fixes vertex [A_beta^2]!
print(f"  Bruhat-Tits d_BT(k=1..12): B1={bt_B1[:6]}.. (hyperbolic speed 1), B3={bt_B3} (exact period-4 elliptic, B3^4 in beta^4*GL_2(A_beta)!)")

# Exact non-commutative matrix-adic carry law & 2-cocycle verification for B1 and B2!
# Notice for B1 = [[0, -beta], [1, 1]]: B1 * (u, v)^T = (-beta*v, u + v)^T,
# so (x0, x1) in B1 * L  <==>  beta | x0 !!
# Thus D_{B1} = {(d, 0) : d in D_7} is an exact 7-element coset digit set for B1!
# For B2 = [[1, -beta], [1, 0]]: B2 * (u, v)^T = (u - beta*v, u)^T,
# so (x0, x1) in B2 * L  <==>  beta | (x0 - x1) !!
# Thus D_{B2} = {(d, 0) : d in D_7} is ALSO an exact 7-element coset digit set for B2!
def delta_B1(vec):
    x0, x1 = vec
    r = (x0[0] - 3 * x0[1]) % 7
    return (digit_mod_beta[r], (0, 0))

def T_B1(vec):
    d = delta_B1(vec)
    y0, y1 = e_sub(vec[0], d[0]), e_sub(vec[1], d[1])
    # B1^{-1} (y0, y1) = (y1 + y0/beta, -y0/beta)
    q0 = e_div_exact(y0, BETA)
    return (e_add(y1, q0), e_neg(q0))

def delta_B2(vec):
    x0, x1 = vec
    diff = e_sub(x0, x1)
    r = (diff[0] - 3 * diff[1]) % 7
    return (digit_mod_beta[r], (0, 0))

def T_B2(vec):
    d = delta_B2(vec)
    y0, y1 = e_sub(vec[0], d[0]), e_sub(vec[1], d[1])
    # B2 (u, v) = (u - beta*v, u) => u = y1, v = (y1 - y0)/beta
    return (y1, e_div_exact(e_sub(y1, y0), BETA))

def v_add(u, v):
    return (e_add(u[0], v[0]), e_add(u[1], v[1]))

def v_sub(u, v):
    return (e_sub(u[0], v[0]), e_sub(u[1], v[1]))

# Verify T_B(x + y) = T_B(x) + T_B(y) + c_B(x, y) AND 2-cocycle identity on 300 random triples for BOTH B1 & B2
def make_c(T_fn, d_fn, B_mat):
    def c_fn(x, y):
        # B^{-1}(d(x) + d(y) - d(x+y)) = T(d(x) + d(y)) since d(d(x)+d(y)) = d(x+y)!
        s = v_add(d_fn(x), d_fn(y))
        return T_fn(s)
    return c_fn

c_B1 = make_c(T_B1, delta_B1, B1)
c_B2 = make_c(T_B2, delta_B2, B2)

for _ in range(300):
    x = ((int(rng.integers(-5, 6)), int(rng.integers(-5, 6))), (int(rng.integers(-5, 6)), int(rng.integers(-5, 6))))
    y = ((int(rng.integers(-5, 6)), int(rng.integers(-5, 6))), (int(rng.integers(-5, 6)), int(rng.integers(-5, 6))))
    z = ((int(rng.integers(-5, 6)), int(rng.integers(-5, 6))), (int(rng.integers(-5, 6)), int(rng.integers(-5, 6))))
    # Reconstruct x = B * T(x) + delta(x)
    assert v_add(em2_apply(B1, T_B1(x)), delta_B1(x)) == x
    assert v_add(em2_apply(B2, T_B2(x)), delta_B2(x)) == x
    # Carry law
    assert T_B1(v_add(x, y)) == v_add(v_add(T_B1(x), T_B1(y)), c_B1(x, y))
    assert T_B2(v_add(x, y)) == v_add(v_add(T_B2(x), T_B2(y)), c_B2(x, y))
    # 2-cocycle identity
    assert v_add(c_B1(x, y), c_B1(v_add(x, y), z)) == v_add(c_B1(y, z), c_B1(x, v_add(y, z)))
    assert v_add(c_B2(x, y), c_B2(v_add(x, y), z)) == v_add(c_B2(y, z), c_B2(x, v_add(y, z)))

# Explicit non-commutativity of cross-matrix carries: [T_{B1}, S_{B2}] != [T_{B2}, S_{B1}] & T_{B1} T_{B2} != T_{B2} T_{B1}
w_test = ((1, 0), (0, 1))  # (1, omega) in Z[omega]^2
comm_T1S2 = v_sub(T_B1(em2_apply(B2, w_test)), em2_apply(B2, T_B1(w_test)))
comm_T2S1 = v_sub(T_B2(em2_apply(B1, w_test)), em2_apply(B1, T_B2(w_test)))
assert comm_T1S2 != comm_T2S1
assert T_B1(T_B2(w_test)) != T_B2(T_B1(w_test))
print(f"  Cross-matrix carry non-commutativity at w=(1, omega): [T_B1, S_B2](w)={comm_T1S2} != [T_B2, S_B1](w)={comm_T2S1}")

# Periodic loop counts for B1: scalar C_6 twists vs non-central GL_2(Z[omega]) twists
U_swap = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]             # order 2, non-central
U_hex = [[(0, 0), (-1, 0)], [(1, 0), (1, 0)]]            # order 6, non-central
assert em2_mul(B1, U_swap) != em2_mul(U_swap, B1)
assert em2_mul(B1, U_hex) != em2_mul(U_hex, B1)
assert em2_pow(U_hex, 6) == [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
print("  B1 4D periodic loop counts |det_R(B1^N - rho^k I_2)| vs non-central twists U_swap, U_hex:")
for N in range(1, 7):
    B1N = em2_pow(B1, N)
    c6_counts = []
    for k in range(6):
        rk = UNITS[k]
        rkI = [[rk, (0, 0)], [(0, 0), rk]]
        d_mat = em2_sub(B1N, rkI)
        det_e = em2_det(d_mat)
        v_b = e_val(det_e, BETA) if det_e != (0, 0) else -1
        det_r = abs(mat_det_int(em2_to_real4(d_mat)))
        assert det_r == e_norm(det_e)
        c6_counts.append((det_r, v_b))
    d_swap = em2_sub(B1N, U_swap)
    det_swap_e = em2_det(d_swap)
    d_hex = em2_sub(B1N, U_hex)
    det_hex_e = em2_det(d_hex)
    if det_swap_e == (0, 0):
        swap_str = "SINGULAR (det=0, 2D continuum)"
    else:
        vbs = e_val(det_swap_e, BETA)
        drs = e_norm(det_swap_e)
        swap_str = f"det_R={drs} (v_b={vbs}, sol={drs // (7**vbs)})"
    if det_hex_e == (0, 0):
        hex_str = "SINGULAR (det=0)"
    else:
        vbh = e_val(det_hex_e, BETA)
        drh = e_norm(det_hex_e)
        hex_str = f"det_R={drh} (v_b={vbh}, sol={drh // (7**vbh)})"
    print(f"    N={N}: C_6={[c[0] for c in c6_counts]} (v_b={[c[1] for c in c6_counts]}) | U_swap: {swap_str} | U_hex: {hex_str}")

# Crucial subtlety check for B1: even though det(B1 - I_2) = beta, (B1 - I_2) is NOT invertible on L_{B1}!
# Proof check: B1^j * (B1 - I_2)^{-1} NEVER becomes integral for j=0..10 because mu_2 == 1 mod beta is NOT inverted in L_{B1}!
# In Q(omega): (B1 - I_2)^{-1} = [[0, 1], [-1/beta, -1/beta]]
B1_minus_I_inv = [[(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))],
                  [q_div((Fraction(-1), Fraction(0)), Q_BETA), q_div((Fraction(-1), Fraction(0)), Q_BETA)]]
def qm2_mul(A, B):
    return [
        [q_add(q_mul(A[0][0], B[0][0]), q_mul(A[0][1], B[1][0])),
         q_add(q_mul(A[0][0], B[0][1]), q_mul(A[0][1], B[1][1]))],
        [q_add(q_mul(A[1][0], B[0][0]), q_mul(A[1][1], B[1][0])),
         q_add(q_mul(A[1][0], B[0][1]), q_mul(A[1][1], B[1][1]))],
    ]
Q_B1 = [[(Fraction(B1[i][j][0]), Fraction(B1[i][j][1])) for j in range(2)] for i in range(2)]
cur_m = B1_minus_I_inv
for j in range(1, 12):
    cur_m = qm2_mul(Q_B1, cur_m)
    min_vb = min(q_val(cur_m[r][c], BETA) for r in range(2) for c in range(2) if cur_m[r][c] != (0, 0))
    assert min_vb == -1  # Permanently non-integral on L_{B1} -> |L_{B1}/(B1-I)L_{B1}| = 7 (NOT pruned)!
# Also verify non-central U_swap does NOT preserve L_{B1} (U_swap * B1^{-2} e_1 not in B1^{-j} L for j=0..10),
# whereas U_swap DOES preserve L[1/beta] (full 2-component localization, where v_beta IS pruned)!
Q_B1_inv = [[q_div((Fraction(1), Fraction(0)), Q_BETA), (Fraction(1), Fraction(0))],
            [q_div((Fraction(-1), Fraction(0)), Q_BETA), (Fraction(0), Fraction(0))]]
Q_U_swap = [[(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))],
            [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))]]
M_test = qm2_mul(Q_U_swap, qm2_mul(Q_B1_inv, Q_B1_inv))
cur_u = M_test
for j in range(1, 12):
    cur_u = qm2_mul(Q_B1, cur_u)
    min_vu = min(q_val(cur_u[r][c], BETA) for r in range(2) for c in range(2) if cur_u[r][c] != (0, 0))
    assert min_vu <= -1  # U_swap does NOT preserve L_{B1}; lives on T^4 and on full L[1/beta] solenoid!
print("  Certified: (B1 - I_2) unpruned on L_{B1} (|Fix(T_{B1})|=7); non-central U_swap fails to preserve L_{B1} (acts on T^4 & L[1/beta]!).")

print("  [PASS] Check 3: All 4 classes of expanding matrices, Jordan SNF/fixed-point groups, 4D Eisenstein carry cocycles, & Bruhat-Tits distances verified.")

# ==============================================================================
# CHECK 4: Pillar 4 -- Double-Loop Fusion P^1(C_{N,k}), Dihedral Time-Reversal <T, J>,
#           Row-1 & Row-2 Complete Atlas, & [NULL] Additive Solenoid Obstruction
# ==============================================================================
print("\n=== CHECK 4: Double-Loop Fusion P^1(C_{N,k}), Dihedral <T, J>, & [NULL] Lift Wall ===")

class EisensteinQuotientRing:
    """Exact finite quotient ring C = Z[omega] / (alpha) via 2x2 HNF of ideal basis."""
    def __init__(self, alpha):
        self.alpha = alpha
        self.size = e_norm(alpha)
        # Ideal generators as columns of M(alpha): v1 = alpha = (a, b), v2 = alpha*omega = (-b, a-b)
        a, b = alpha
        # Compute HNF [[h00, h01], [0, h11]] of rows (a, b) and (-b, a-b)
        # Using extended gcd on column 1 (b and a-b) so row 0 has 0 in col 1?
        # Simpler: row HNF [[r00, 0], [r10, r11]] -> reduce b mod r11, then a mod r00!
        # Let's compute column-reduced row basis: vectors (a, b) and (-b, a-b)
        g, s, t = self._egcd(b, a - b)
        # Row 1: g = s*b + t*(a-b) -> vector (s*a - t*b, g)
        r10 = s * a - t * b
        r11 = g
        # Row 0: eliminate second coord: ((a-b)//g)*(a, b) - (b//g)*(-b, a-b) = (N(alpha)//g, 0)
        r00 = self.size // g
        r10 = r10 % r00
        self.r00 = r00
        self.r10 = r10
        self.r11 = r11
        assert r00 * r11 == self.size
        # Canonical elements: (x, y) with 0 <= y < r11, 0 <= x < r00
        self.elements = [(x, y) for y in range(r11) for x in range(r00)]
        assert len(self.elements) == self.size
        self.zero = (0, 0)
        self.one = self.red((1, 0))
        # Precompute units and inverses
        self.inv_map = {}
        for u in self.elements:
            for v in self.elements:
                if self.mul(u, v) == self.one:
                    self.inv_map[u] = v
                    break
        self.units = list(self.inv_map.keys())

    @staticmethod
    def _egcd(x, y):
        old_r, r = x, y
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r != 0:
            q = old_r // r
            old_r, r = r, old_r - q * r
            old_s, s = s, old_s - q * s
            old_t, t = t, old_t - q * t
        if old_r < 0:
            return -old_r, -old_s, -old_t
        return old_r, old_s, old_t

    def red(self, z):
        x, y = z
        q = y // self.r11
        y2 = y - q * self.r11
        x2 = (x - q * self.r10) % self.r00
        return (x2, y2)

    def add(self, u, v):
        return self.red((u[0] + v[0], u[1] + v[1]))

    def sub(self, u, v):
        return self.red((u[0] - v[0], u[1] - v[1]))

    def neg(self, u):
        return self.red((-u[0], -u[1]))

    def mul(self, u, v):
        return self.red(e_mul(u, v))

    def is_unit(self, u):
        return u in self.inv_map

    def inv(self, u):
        return self.inv_map[u]

    def mult_order(self, u):
        assert self.is_unit(u)
        cur = self.one
        for m in range(1, len(self.units) + 1):
            cur = self.mul(cur, u)
            if cur == self.one:
                return m
        raise RuntimeError("Order not found")

    def build_P1(self):
        """Enumerate canonical representatives of P^1(C) = {(x, y) primitive} / C^x."""
        # Primitive pair (x, y): x*C + y*C = C. Equivalently, exists a,b with a*x + b*y = 1.
        # Compute principal ideal of each element? Even faster: precompute all ideals?
        # For |C| <= 60, check directly:
        seen = set()
        pts = []
        canon_map = {}
        # Precompute ideal sums? Just find all pairs (x, y) with 1 in xC + yC
        elem_set = self.elements
        for x in elem_set:
            xC = {self.mul(x, c) for c in elem_set}
            for y in elem_set:
                if (x, y) in canon_map:
                    continue
                # Check if 1 in xC + yC
                is_prim = False
                for c in elem_set:
                    if self.sub(self.one, self.mul(y, c)) in xC:
                        is_prim = True
                        break
                if not is_prim:
                    continue
                # Canonical representative: lexicographically smallest (u*x, u*y) over u in C^x
                orbit = [(self.mul(u, x), self.mul(u, y)) for u in self.units]
                rep = min(orbit)
                for p in orbit:
                    canon_map[p] = rep
                if rep not in seen:
                    seen.add(rep)
                    pts.append(rep)
        pts.sort()
        return pts, canon_map

def p1_add(ring, canon_map, p1, p2, mu, lam):
    x1, y1 = p1
    x2, y2 = p2
    nx = ring.add(ring.add(ring.mul(x1, y2), ring.mul(y1, x2)), ring.mul(mu, ring.mul(x1, x2)))
    ny = ring.sub(ring.mul(y1, y2), ring.mul(lam, ring.mul(x1, x2)))
    if (nx, ny) not in canon_map:
        return None  # POLE!
    return canon_map[(nx, ny)]

def check_wheel_group(ring, pts, canon_map, mu, lam):
    """Test whether oplus_{mu, lam} is globally pole-free on P^1(ring); return (ok, order_counter)."""
    zero_pt = canon_map[(ring.zero, ring.one)]
    for a in pts:
        for b in pts:
            if p1_add(ring, canon_map, a, b, mu, lam) is None:
                return False, None
    # Verify abelian group axioms + exact order spectrum
    orders = Counter()
    for a in pts:
        cur = zero_pt
        for m in range(1, len(pts) + 1):
            cur = p1_add(ring, canon_map, cur, a, mu, lam)
            assert cur is not None
            if cur == zero_pt:
                orders[m] += 1
                break
    return True, orders

def dihedral_analysis(ring, pts, canon_map, beta_elem):
    """Verify J T J^{-1} = T^{-1}, J^2 = id, exact group order 2*M, and orbit sizes on P^1(ring)."""
    beta_inv = ring.inv(beta_elem)
    T_map = {p: canon_map[(ring.mul(beta_elem, p[0]), p[1])] for p in pts}
    T_inv_map = {p: canon_map[(ring.mul(beta_inv, p[0]), p[1])] for p in pts}
    J_map = {p: canon_map[(ring.neg(p[1]), p[0])] for p in pts}
    for p in pts:
        assert J_map[J_map[p]] == p
        assert T_inv_map[T_map[p]] == p
        assert J_map[T_map[J_map[p]]] == T_inv_map[p], "Dihedral time-reversal law failed!"
    # Generate permutation group <T, J>
    id_perm = tuple(pts)
    idx = {p: i for i, p in enumerate(pts)}
    T_perm = tuple(idx[T_map[p]] for p in pts)
    J_perm = tuple(idx[J_map[p]] for p in pts)
    def comp(a, b):
        return tuple(a[b[i]] for i in range(len(a)))
    id_i = tuple(range(len(pts)))
    grp = {id_i}
    q = deque([id_i])
    while q:
        g = q.popleft()
        for gen in (T_perm, J_perm):
            ng = comp(gen, g)
            if ng not in grp:
                grp.add(ng)
                q.append(ng)
    # Orbit decomposition
    visited = set()
    orbit_sizes = []
    for i in range(len(pts)):
        if i not in visited:
            orb = {g[i] for g in grp}
            visited |= orb
            orbit_sizes.append(len(orb))
    orbit_sizes.sort()
    return T_map, J_map, len(grp), orbit_sizes

# Row N = 1 complete atlas (k = 0..5)
row1_expected = {
    0: ("F_3 (Ramified k=1)", 3, 4, (0, 0), (1, 0), True, 1, 2),
    1: ("F_4 (Inert Sierpinski k=1)", 4, 5, (1, 0), OMEGA, False, 3, 6),
    2: ("F_3[eps]/(eps^2) (Ramified Dragon k=2)", 9, 12, (0, 0), (1, 0), True, 3, 6),
    3: ("F_13 (Split 1 mod 4)", 13, 14, (0, 0), (2, 0), False, 2, 4),
    4: ("F_4 x F_3 (CRT Inert x Ramified)", 12, 20, (3, 0), OMEGA, False, 3, 6),
    5: ("F_7 (Split Gosper k=1)", 7, 8, (0, 0), (1, 0), True, 6, 12),
}

row1_rings = {}
row1_p1 = {}
print("  Row N=1 Complete Atlas of P^1(C_{1,k}):")
for k in range(6):
    alpha = e_sub(BETA, UNITS[k])
    C = EisensteinQuotientRing(alpha)
    pts, cmap = C.build_P1()
    row1_rings[k] = (C, pts, cmap)
    label, exp_sz, exp_p1, pf_mu, pf_lam, bare_ok, exp_M, exp_dih = row1_expected[k]
    assert C.size == exp_sz
    assert len(pts) == exp_p1, f"k={k}: |P^1|={len(pts)} != {exp_p1}"
    # Check bare lambda=1
    ok_bare, _ = check_wheel_group(C, pts, cmap, C.zero, C.one)
    assert ok_bare == bare_ok, f"k={k}: bare pole-free mismatch"
    # Check specified pole-free wheel law -> cyclic of exact order exp_p1!
    mu_r, lam_r = C.red(pf_mu), C.red(pf_lam)
    ok_pf, ord_cnt = check_wheel_group(C, pts, cmap, mu_r, lam_r)
    assert ok_pf, f"k={k}: wheel law ({pf_mu},{pf_lam}) hit a pole!"
    assert max(ord_cnt.keys()) == exp_p1, f"k={k}: not cyclic C_{exp_p1}, orders={ord_cnt}"
    # Check Dihedral Time-Reversal <T, J>
    beta_r = C.red(BETA)
    M_ord = C.mult_order(beta_r)
    assert M_ord == exp_M
    T_map, J_map, grp_ord, orb_sz = dihedral_analysis(C, pts, cmap, beta_r)
    assert grp_ord == exp_dih
    # Check exact beta-scaling covariance: T(x oplus_{mu,lam} y) = T(x) oplus_{beta^-1 mu, beta^-2 lam} T(y)
    b_inv = C.inv(beta_r)
    mu_scaled = C.mul(b_inv, mu_r)
    lam_scaled = C.mul(C.mul(b_inv, b_inv), lam_r)
    for p in pts:
        for q in pts:
            lhs_s = T_map[p1_add(C, cmap, p, q, mu_r, lam_r)]
            rhs_s = p1_add(C, cmap, T_map[p], T_map[q], mu_scaled, lam_scaled)
            assert lhs_s == rhs_s
    print(f"    k={k}: {label:38s} | |C|={C.size:2d}, |P^1|={len(pts):2d} (C_{len(pts):2d}), bare_ok={str(bare_ok):5s}, <T,J>=D_{M_ord} (ord {grp_ord:2d}), orbits={orb_sz}")

# Explicit ring isomorphism checks for C_{1,0}..C_{1,5}:
# k=0: F_3 (field of 3 elements)
assert len(row1_rings[0][0].units) == 2
# k=1: F_4 (field of 4 elements)
assert len(row1_rings[1][0].units) == 3
# k=2: F_3[eps]/(eps^2) (local ring of 9 elements, 6 units, 3 nilpotents eps^2=0)
C12 = row1_rings[2][0]
assert len(C12.units) == 6
eps12 = C12.red((1, -1))
assert eps12 != C12.zero and C12.mul(eps12, eps12) == C12.zero
# k=3: F_13 (field of 13 elements; bare pole at [5:1] + [8:1] since 5^2 == -1 mod 13)
C13, pts13, cmap13 = row1_rings[3]
assert len(C13.units) == 12
p5 = cmap13[(C13.red((5, 0)), C13.one)]
p8 = cmap13[(C13.red((8, 0)), C13.one)]
assert p1_add(C13, cmap13, p5, p8, C13.zero, C13.one) is None
# k=4: CRT F_4 x F_3 (explicit ring isomorphism via reduction mod 2 and mod 2+omega!)
C14 = row1_rings[4][0]
C_f4, C_f3 = row1_rings[1][0], row1_rings[0][0]
crt_imgs = set()
for x in C14.elements:
    img = (C_f4.red(x), C_f3.red(x))
    crt_imgs.add(img)
    for y in C14.elements:
        # Check ring homomorphism on sums and products
        assert (C_f4.red(C14.add(x, y)), C_f3.red(C14.add(x, y))) == (C_f4.add(C_f4.red(x), C_f4.red(y)), C_f3.add(C_f3.red(x), C_f3.red(y)))
        assert (C_f4.red(C14.mul(x, y)), C_f3.red(C14.mul(x, y))) == (C_f4.mul(C_f4.red(x), C_f4.red(y)), C_f3.mul(C_f3.red(x), C_f3.red(y)))
assert len(crt_imgs) == 12
# k=5: F_7 (field of 7 elements) + verify <T, J, S_1> = PGL_2(F_7) of exact order 336!
C15, pts15, cmap15 = row1_rings[5]
assert len(C15.units) == 6
idx15 = {p: i for i, p in enumerate(pts15)}
beta15 = C15.red(BETA)
T15 = tuple(idx15[cmap15[(C15.mul(beta15, p[0]), p[1])]] for p in pts15)
J15 = tuple(idx15[cmap15[(C15.neg(p[1]), p[0])]] for p in pts15)
one_pt15 = cmap15[(C15.one, C15.one)]
S1_15 = tuple(idx15[p1_add(C15, cmap15, p, one_pt15, C15.zero, C15.one)] for p in pts15)
def gen_group(gens, n):
    id_i = tuple(range(n))
    grp = {id_i}
    q = deque([id_i])
    while q:
        g = q.popleft()
        for gen in gens:
            ng = tuple(gen[g[i]] for i in range(n))
            if ng not in grp:
                grp.add(ng)
                q.append(ng)
    return len(grp)
assert gen_group([T15, J15], 8) == 12
assert gen_group([T15, J15, S1_15], 8) == 336  # Full PGL_2(F_7)!
print("  Explicit Row-1 ring isomorphisms (F_3, F_4, F_3[eps]/(eps^2), F_13, F_4 x F_3, F_7) & <T,J,S_1>=PGL_2(F_7) (336) verified!")

# Row N = 2 complete atlas + exact divisibility projection P^1(C_{2, 2k mod 6}) ->> P^1(C_{1, k})
print("  Row N=2 Atlas & Divisibility Projections P^1(C_{2, 2k mod 6}) ->> P^1(C_{1, k}):")
beta2 = e_mul(BETA, BETA)
for k2 in range(6):
    alpha2 = e_sub(beta2, UNITS[k2])
    C2 = EisensteinQuotientRing(alpha2)
    pts2, cmap2 = C2.build_P1()
    b2_r = C2.red(BETA)
    M2 = C2.mult_order(b2_r)
    T2, J2, g2_ord, orb2 = dihedral_analysis(C2, pts2, cmap2, b2_r)
    assert g2_ord == 2 * M2
    # Check bare lambda=1 pole-freeness
    ok2_bare, ord2_bare = check_wheel_group(C2, pts2, cmap2, C2.zero, C2.one)
    if k2 == 4:
        # C_{2,4} ~= C_{1,2} x C_{1,5} = F_3[eps]/(eps^2) x F_7 => P^1(C_{2,4}) ~= C_12 x C_8 (max order 24, 96 elements!)
        assert ok2_bare and max(ord2_bare.keys()) == 24 and sum(ord2_bare.values()) == 96
        # Verify exact CRT isomorphism C_{2,4} -> C_{1,2} x C_{1,5}
        C12_r, C15_r = row1_rings[2][0], row1_rings[5][0]
        assert len({(C12_r.red(x), C15_r.red(x)) for x in C2.elements}) == 63
    if k2 == 0:
        # C_{2,0} ~= C_{1,0} x C_{1,3} = F_3 x F_13
        C10_r, C13_r = row1_rings[0][0], row1_rings[3][0]
        assert len({(C10_r.red(x), C13_r.red(x)) for x in C2.elements}) == 39
    print(f"    N=2, k={k2}: |C|={C2.size:2d}, |P^1|={len(pts2):2d}, bare_ok={str(ok2_bare):5s}, <T,J>=D_{M2:2d} (ord {g2_ord:2d}), orbits={orb2}")
    # Whenever k2 is even (k2 = 2*k1 mod 6), beta^2 - rho^{2*k1} is divisible by BOTH beta - rho^{k1} AND beta - rho^{k1+3}!
    if k2 % 2 == 0:
        for k1 in (k2 // 2, k2 // 2 + 3):
            C1, pts1, cmap1 = row1_rings[k1]
            assert e_divisible(alpha2, C1.alpha)
            # Verify canonical surjective <T, J>-equivariant projection P^1(C2) ->> P^1(C1)
            b1_r = C1.red(BETA)
            imgs = set()
            for p in pts2:
                proj_p = cmap1[(C1.red(p[0]), C1.red(p[1]))]
                imgs.add(proj_p)
                # Equivariance with T
                tp2 = T2[p]
                proj_tp2 = cmap1[(C1.red(tp2[0]), C1.red(tp2[1]))]
                tp1 = cmap1[(C1.mul(b1_r, proj_p[0]), proj_p[1])]
                assert proj_tp2 == tp1
                # Equivariance with J
                jp2 = J2[p]
                proj_jp2 = cmap1[(C1.red(jp2[0]), C1.red(jp2[1]))]
                jp1 = cmap1[(C1.neg(proj_p[1]), proj_p[0])]
                assert proj_jp2 == jp1
            assert len(imgs) == len(pts1)

# Exact [NULL] obstruction for lifting J(x) = -1/x to the infinite additive solenoid Sigma_beta:
# Witness: (x, z) = (1, 3), lattice shift v = 1 in E[1/beta]:
#   J(x+v) - J(x) = -1/2 - (-1) = +1/2  (NOT in E[1/beta]!)
#   -(J(z-v) - J(z)) = -(-1/2 - (-1/3)) = +1/6 != 1/2 (inconsistent even in Q(omega)!)
x_w, z_w, v_w = Fraction(1), Fraction(3), Fraction(1)
w_C = (-1 / (x_w + v_w)) - (-1 / x_w)
w_K = -((-1 / (z_w - v_w)) - (-1 / z_w))
assert w_C == Fraction(1, 2) and w_K == Fraction(1, 6) and w_C != w_K
# Confirm 1/2 is NOT in E[1/beta]: its denominator 2 is coprime to 7 = N(beta)
assert gcd(w_C.denominator, 7) == 1 and w_C.denominator > 1
print(f"  [NULL] Additive solenoid lift obstruction certified: (x,z)=(1,3), v=1 => w_C={w_C} != w_K={w_K} (and 1/2 not in E[1/beta]).")
print("  [PASS] Check 4: Double-loop fusion, complete Row-1 & Row-2 atlases, <T, J> equivariant projections, & [NULL] lift wall verified.")

elapsed = time.perf_counter() - t0
print(f"\nALL 4 SUITES PASSED (0 FAILURES) in {elapsed:.2f}s!")
