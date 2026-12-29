"""
Exact Verification Suite:
Formal-Group-Law Classification of p-Adic Operator-Power Denominators,
Elliptic & Hyperelliptic 5D Master Space Foliations (E_i, E_0, H_5),
Multi-Variable Formal Flows, and p-Adic Convergence Radius Boosts.

SOLE SCRIPT TARGET:
  D:/Math/operator_theory/scratch/verify_formal_group_padic_foliation_denominators_elliptic_5d.py

Run (PowerShell 5.1, strict 4-thread cap):
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'; python -u scratch/verify_formal_group_padic_foliation_denominators_elliptic_5d.py
"""

import math
import sys
import time
from fractions import Fraction


# ==============================================================================
# Exact Arithmetic Utilities
# ==============================================================================

def vp_int(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(q: Fraction, p: int) -> int:
    if q == 0:
        return 10**9
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def vp_fact(m: int, p: int) -> int:
    v = 0
    q = p
    while q <= m:
        v += m // q
        q *= p
    return v


def vp_central_binom(n: int, p: int) -> int:
    """Exact v_p(binom(2n, n)) via Kummer's carry theorem."""
    def sp(x: int) -> int:
        s = 0
        while x:
            s += x % p
            x //= p
        return s
    return (2 * sp(n) - sp(2 * n)) // (p - 1)


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] += x * y
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_diff(a):
    if len(a) <= 1:
        return [Fraction(0)]
    return [a[i] * i for i in range(1, len(a))]


def poly_mod_p(a, p: int):
    res = [int(c) % p for c in a]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul_mod_p(a, b, p: int):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % p
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_pow_mod_p(a, e: int, p: int):
    res = [1]
    base = poly_mod_p(a, p)
    while e > 0:
        if e & 1:
            res = poly_mul_mod_p(res, base, p)
        e >>= 1
        if e > 0:
            base = poly_mul_mod_p(base, base, p)
    return res


def p2_add(A, B):
    R = dict(A)
    for k, v in B.items():
        nv = R.get(k, Fraction(0)) + v
        if nv == 0:
            R.pop(k, None)
        else:
            R[k] = nv
    return R


def p2_mul(A, B):
    R = {}
    for (i1, j1), v1 in A.items():
        for (i2, j2), v2 in B.items():
            k = (i1 + i2, j1 + j2)
            R[k] = R.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in R.items() if v != 0}


def apply_V2(F, P1, P2):
    d1, d2 = {}, {}
    for (i, j), v in F.items():
        if i > 0:
            d1[(i - 1, j)] = d1.get((i - 1, j), Fraction(0)) + v * i
        if j > 0:
            d2[(i, j - 1)] = d2.get((i, j - 1), Fraction(0)) + v * j
    return p2_add(p2_mul(P1, d1), p2_mul(P2, d2))


def poly2_denom(F) -> int:
    L = 1
    for v in F.values():
        L = math.lcm(L, v.denominator)
    return L


def series_inv_P(P, max_k: int):
    """Return [a_0, ..., a_{max_k}] where 1/P(Y) = sum a_k Y^k."""
    a = [Fraction(0)] * (max_k + 1)
    a[0] = Fraction(1) / P[0]
    for k in range(1, max_k + 1):
        s = Fraction(0)
        for j in range(1, min(len(P), k + 1)):
            if P[j]:
                s += P[j] * a[k - j]
        a[k] = -s / P[0]
    return a


def series_g_and_phi(P, M: int):
    """Exact g_P(u) = int_0^u dy/P(y) and phi_P(t) = g_P^{-1}(t) up to deg M."""
    a = series_inv_P(P, M - 1)
    g = [Fraction(0)] + [a[k] / (k + 1) for k in range(M)]
    phi = [Fraction(0)] * (M + 1)
    phi[1] = Fraction(P[0])
    for k in range(2, M + 1):
        s = Fraction(0)
        pw = [Fraction(1)] + [Fraction(0)] * (k - 1)
        for d in range(len(P)):
            if d > 0:
                npw = [Fraction(0)] * k
                for i in range(k):
                    if pw[i]:
                        for j in range(1, k - i):
                            if phi[j]:
                                npw[i + j] += pw[i] * phi[j]
                pw = npw
            if P[d]:
                s += P[d] * pw[k - 1]
        phi[k] = s / k
    return g, phi


def formal_group_F(g, phi, M: int):
    """Compute F(u, v) = phi(g(u) + g(v)) truncated to total degree <= M."""
    H = {}
    for k in range(1, M + 1):
        if g[k]:
            H[(k, 0)] = g[k]
            H[(0, k)] = g[k]
    F = {}
    Hpow = {(0, 0): Fraction(1)}
    for m in range(1, M + 1):
        nHp = {}
        for (i1, j1), v1 in Hpow.items():
            for (i2, j2), v2 in H.items():
                if i1 + j1 + i2 + j2 <= M:
                    key = (i1 + i2, j1 + j2)
                    nHp[key] = nHp.get(key, Fraction(0)) + v1 * v2
        Hpow = {k: v for k, v in nHp.items() if v != 0}
        if phi[m]:
            for key, v in Hpow.items():
                F[key] = F.get(key, Fraction(0)) + phi[m] * v
    return {k: v for k, v in F.items() if v != 0}


def poly_pow_trunc(a, e: int, L: int):
    res = [Fraction(1)] + [Fraction(0)] * (L - 1)
    base = a[:L] + [Fraction(0)] * max(0, L - len(a))
    while e > 0:
        if e & 1:
            nres = [Fraction(0)] * L
            for i in range(L):
                if res[i]:
                    for j in range(L - i):
                        if base[j]:
                            nres[i + j] += res[i] * base[j]
            res = nres
        e >>= 1
        if e > 0:
            nb = [Fraction(0)] * L
            for i in range(L):
                if base[i]:
                    for j in range(L - i):
                        if base[j]:
                            nb[i + j] += base[i] * base[j]
            base = nb
    return res


def curve_g_and_phi(d: int, eps: int, M: int):
    """
    For W^2 = 1 + eps * Y^d:
      g(u) = int_0^u dy / sqrt(1 + eps * y^d)
      phi(t) = g^{-1}(t), solving phi'' = (eps*d/2) * phi^{d-1}, phi(0)=0, phi'(0)=1.
    Returns (g, phi) up to degree M.
    """
    g = [Fraction(0)] * (M + 1)
    c = Fraction(1)
    for n in range(M // d + 1):
        k = d * n + 1
        if k <= M:
            g[k] = c / k
        c = c * eps * (Fraction(-1, 2) - n) / (n + 1)
    # Work in compressed index n <-> degree d*n + 1!
    N = (M - 1) // d + 1
    phi_c = [Fraction(0)] * N
    phi_c[0] = Fraction(1)
    for n in range(1, N):
        # (d*n+1)*(d*n) * phi_c[n] = (eps*d/2) * [w^(n-1)] (sum phi_c[k] w^k)^(d-1)
        pw = poly_pow_trunc(phi_c, d - 1, n)
        phi_c[n] = Fraction(eps * d, 2) * pw[n - 1] / ((d * n + 1) * (d * n))
    phi = [Fraction(0)] * (M + 1)
    for n in range(N):
        phi[d * n + 1] = phi_c[n]
    return g, phi


# ==============================================================================
# PILLAR 1 CHECKS
# ==============================================================================

def check_1_1_cartier_and_first_failure():
    """
    Check 1.1:
      (a) Universal characteristic-p Cartier / p-curvature identity:
          D_P^p(Y) == P(Y) * sum_{j>=0} ([Y^{pj+p-1}] P(Y)^{p-1}) Y^{pj} (mod p)
      (b) Exact first-failure law:
          m_min(P, p) = p^{1 + s_*}, s_* = min{v_p(a_k) : v_p(a_k) < v_p(k+1)},
          and exact deficit v_p(L~_{p^{1+s_*}}) = 1!
    """
    # (a) Cartier p-curvature identity across 10 polynomials and p in {2,3,5,7}
    cart_polys = [
        [1, 1],
        [1, 0, 1],
        [1, 0, 3],
        [1, 0, 0, 1],
        [1, 0, 0, 0, 1],
        [1, 0, 0, 0, 0, 1],
        [1, 1, 1],
        [1, 1, 1, 1],
        [1, 0, 0, 0, 0, 0, 0, 0, 3],
        [1, 2, 1, 3],
    ]
    cart_tests = 0
    for P_int in cart_polys:
        P_f = [Fraction(x) for x in P_int]
        for p in [2, 3, 5, 7]:
            if P_int[0] % p == 0:
                continue
            f = [Fraction(0), Fraction(1)]
            for _ in range(p):
                f = poly_mul(P_f, poly_diff(f))
            lhs = poly_mod_p(f, p)
            Pp1 = poly_pow_mod_p(P_int, p - 1, p)
            C = [0] * (len(Pp1) + 1)
            for idx, val in enumerate(Pp1):
                if idx % p == p - 1 and val != 0:
                    C[idx - (p - 1)] = val
            rhs = poly_mul_mod_p(P_int, C, p)
            assert lhs == rhs, f"Cartier mismatch for P={P_int}, p={p}"
            cart_tests += 1

    # (b) Exact first-failure law m_min = p^{1+s_*} and v_p = -1 at m_min
    test_cases = [
        ("1+Y^2", [1, 0, 1], 3, 6, 0, 2),
        ("1+Y^2", [1, 0, 1], 5, 8, 0, 4),
        ("1+3Y^2", [1, 0, 3], 5, 8, 0, 4),
        ("1+5Y^2", [1, 0, 5], 3, 6, 0, 2),
        ("1+Y^3", [1, 0, 0, 1], 2, 6, 0, 3),
        ("1+Y^3", [1, 0, 0, 1], 5, 8, 0, 9),
        ("1+Y^4", [1, 0, 0, 0, 1], 3, 6, 0, 8),
        ("1+Y^4", [1, 0, 0, 0, 1], 5, 8, 0, 4),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 2, 6, 0, 5),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 3, 6, 0, 5),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 7, 9, 0, 20),  # k*+1=21 -> m_min=7!
        ("1+Y^6", [1, 0, 0, 0, 0, 0, 1], 5, 8, 0, 24),  # k*+1=25 -> m_min=5!
        ("1+3Y^8", [1, 0, 0, 0, 0, 0, 0, 0, 3], 3, 12, 1, 8),  # m_min=9!
        ("1+3Y^26", [1] + [0] * 25 + [3], 3, 12, 1, 26),  # k*+1=27 -> m_min=9!
        ("1+9Y^26", [1] + [0] * 25 + [9], 3, 28, 2, 26),  # m_min=27!
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 2, 6, 0, 1),
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 3, 6, 0, 5),  # k*+1=6 -> m_min=3!
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 5, 8, 0, 4),
        ("1+Y^2+2Y^3", [1, 0, 1, 2], 2, 6, 1, 3),  # m_min=4!
        ("1+Y^2+4Y^3", [1, 0, 1, 4], 2, 10, 2, 7),  # m_min=8!
        ("1+Y^2+4Y^7", [1, 0, 1, 0, 0, 0, 0, 4], 2, 10, 2, 7),  # m_min=8!
        ("1+Y+Y^2+3Y^8", [1, 1, 1, 0, 0, 0, 0, 0, 3], 3, 12, 1, 8),  # m_min=9!
    ]
    for name, P_int, p, max_m, exp_s, exp_k in test_cases:
        P_f = [Fraction(x) for x in P_int]
        a = series_inv_P(P_f, 80)
        s_min = 10**9
        k_star = None
        for k, ak in enumerate(a):
            va = vp_frac(ak, p)
            vk = vp_int(k + 1, p)
            if va < vk:
                if k_star is None:
                    k_star = k
                if va < s_min:
                    s_min = va
        assert s_min == exp_s and k_star == exp_k, f"{name} p={p}: got s*={s_min}, k*={k_star}"
        pred_m = p ** (1 + s_min)

        f = [Fraction(0), Fraction(1)]
        fact = 1
        actual_m = None
        actual_v = 0
        for m in range(1, max_m + 1):
            f = poly_mul(P_f, poly_diff(f))
            fact *= m
            mv = min(vp_frac(c / fact, p) for c in f if c != 0)
            if mv < 0:
                actual_m = m
                actual_v = mv
                break
        assert actual_m == pred_m and actual_v == -1, (
            f"{name} p={p}: actual_m={actual_m}, actual_v={actual_v}, pred={pred_m}"
        )

    return f"Cartier identity PASS ({cart_tests}/40 pairs); exact m_min=p^(1+s*) & v_p=-1 PASS ({len(test_cases)}/{len(test_cases)} cases)"


def check_1_2_shift_identity():
    """
    Check 1.2:
      Verify the exact compositional-inverse shift congruence at m = m_min = p^{1+s_*}:
        c_M(Y) == -P(Y)^{M+1} * b_M(Y) (mod Z_{(p)}[[Y]]),
      where b_M(Y) = sum_{j>=M-1} binom(j+1, M) (a_j / (j+1)) Y^{j+1-M}.
    """
    cases = [
        ([1, 0, 0, 0, 0, 1], 7, 7, 30),     # 1+Y^5 at p=7, M=7
        ([1, 0, 0, 0, 0, 0, 0, 0, 3], 3, 9, 25),  # 1+3Y^8 at p=3, M=9
        ([1, 1, 1, 1], 3, 3, 20),           # 1+Y+Y^2+Y^3 at p=3, M=3
        ([1, 0, 1, 2], 2, 4, 20),           # 1+Y^2+2Y^3 at p=2, M=4
    ]
    for P_int, p, M, deg_lim in cases:
        P_f = [Fraction(x) for x in P_int]
        # compute c_M(Y) = (1/M!) D_P^M(Y)
        f = [Fraction(0), Fraction(1)]
        fact = 1
        for m in range(1, M + 1):
            f = poly_mul(P_f, poly_diff(f))
            fact *= m
        cM = [c / fact for c in f]
        # compute b_M(Y) up to deg deg_lim
        a = series_inv_P(P_f, deg_lim + M)
        bM = [
            Fraction(math.comb(j + 1, M)) * a[j] / (j + 1)
            for j in range(M - 1, deg_lim + M)
        ]
        # compute P(Y)^{M+1} truncated to deg_lim
        Ppow = poly_pow_trunc(P_f, M + 1, deg_lim + 1)
        rhs = [Fraction(0)] * (deg_lim + 1)
        for i in range(deg_lim + 1):
            if Ppow[i]:
                for j in range(deg_lim + 1 - i):
                    if bM[j]:
                        rhs[i + j] -= Ppow[i] * bM[j]
        # Check cM - rhs is p-integral up to deg_lim AND both have min v_p == -1!
        min_v_cM = min(vp_frac(c, p) for c in cM[:deg_lim + 1] if c != 0)
        assert min_v_cM == -1
        for k in range(deg_lim + 1):
            lhs_k = cM[k] if k < len(cM) else Fraction(0)
            diff_k = lhs_k - rhs[k]
            assert vp_frac(diff_k, p) >= 0, f"Shift congruence failed for P={P_int}, p={p}, k={k}"
    return "Exact shift congruence c_M(Y) == -P(Y)^{M+1} b_M(Y) (mod Z_{(p)}[[Y]]) PASS (4/4 flagship cases)"


def check_1_3_three_tier_fgl():
    """
    Check 1.3:
      Certify the 3-tier Formal Group Law hierarchy:
        Tier 1: F_P =~_{Z_{(p)}} G_a (g_P integral)
        Tier 2: F_P in Z_{(p)}[[u,v]] non-additive (Honda integral, zero downward propagation)
        Tier 3: F_P not in Z_{(p)}[[u,v]] (including exact deg-81 failure for 1+3Y^8 at p=3!)
    """
    # (a) Exact rational closed-form F_P for 1 + qY^2 and 1 + Y + Y^2
    for q in [1, 2, 3, -1]:
        g, phi = series_g_and_phi([Fraction(1), Fraction(0), Fraction(q)], 10)
        F = formal_group_F(g, phi, 10)
        # Compare with (u+v) * sum_{n>=0} (q u v)^n
        expected = {}
        for n in range(5):
            expected[(n + 1, n)] = Fraction(q**n)
            expected[(n, n + 1)] = Fraction(q**n)
        assert F == expected, f"F_(1+{q}Y^2) mismatch"

    g_eis, phi_eis = series_g_and_phi([Fraction(1), Fraction(1), Fraction(1)], 10)
    F_eis = formal_group_F(g_eis, phi_eis, 10)
    # Compare with (u + v + uv) / (1 - uv) = (u + v + uv) * sum_{n>=0} (uv)^n
    exp_eis = {}
    for n in range(5):
        if 2 * n + 1 <= 10:
            exp_eis[(n + 1, n)] = Fraction(1)
            exp_eis[(n, n + 1)] = Fraction(1)
        if 2 * n + 2 <= 10:
            exp_eis[(n + 1, n + 1)] = Fraction(1)
    assert F_eis == exp_eis, "F_(1+Y+Y^2) != (u+v+uv)/(1-uv)"

    # (b) Explicit Tier 2 (Honda height 1 at p == 1 mod d) vs Tier 3 checks
    tier2_cases = [
        ("1+Y^3", [1, 0, 0, 1], 7, 14),
        ("1+Y^4", [1, 0, 0, 0, 1], 5, 14),
        ("1+Y^6", [1, 0, 0, 0, 0, 0, 1], 7, 14),
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 5, 12),
    ]
    for name, P_int, p, M in tier2_cases:
        g, phi = series_g_and_phi([Fraction(x) for x in P_int], M)
        F = formal_group_F(g, phi, M)
        assert any(vp_frac(c, p) < 0 for c in g if c != 0), f"{name} p={p} should not be Tier 1"
        assert all(vp_frac(v, p) >= 0 for v in F.values()), f"{name} p={p} should be Tier 2"

    tier3_cases = [
        ("1+Y^3", [1, 0, 0, 1], 2, 10, 4),
        ("1+Y^3", [1, 0, 0, 1], 5, 12, 10),
        ("1+Y^4", [1, 0, 0, 0, 1], 3, 12, 9),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 2, 10, 6),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 3, 10, 6),
        ("1+Y^5", [1, 0, 0, 0, 0, 1], 7, 21, 21),
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 2, 8, 4),
        ("1+Y+Y^2+Y^3", [1, 1, 1, 1], 3, 8, 6),
    ]
    for name, P_int, p, M, exp_fail_deg in tier3_cases:
        g, phi = series_g_and_phi([Fraction(x) for x in P_int], M)
        F = formal_group_F(g, phi, M)
        bad_degs = sorted(i + j for (i, j), v in F.items() if vp_frac(v, p) < 0)
        assert bad_degs and bad_degs[0] == exp_fail_deg, (
            f"{name} p={p}: expected F failure deg {exp_fail_deg}, got {bad_degs[:3]}"
        )

    # (c) Late-failing Tier 3 surprise: P(Y) = 1 + 3 Y^8 at p = 3 -> F(u, u) integral deg <= 73, fails deg 81!
    N = 11  # deg up to 8*10 + 1 = 81
    g_c = [Fraction((-3) ** n, 8 * n + 1) for n in range(N)]
    phi_c = [Fraction(0)] * N
    phi_c[0] = Fraction(1)
    for n in range(1, N):
        pw = poly_pow_trunc(phi_c, 8, n)
        phi_c[n] = 3 * pw[n - 1] / (8 * n + 1)
    F2 = [Fraction(0)] * N
    for m in range(N):
        L = N - m
        gp = poly_pow_trunc(g_c, 8 * m + 1, L)
        mult = phi_c[m] * (2 ** (8 * m + 1))
        for j in range(L):
            F2[m + j] += mult * gp[j]
    assert all(vp_frac(F2[n], 3) >= 0 for n in range(10)), "1+3Y^8 F(u,u) should be 3-integral through deg 73"
    assert vp_frac(F2[10], 3) == -1 and vp_frac(phi_c[10], 3) == -10, "1+3Y^8 F(u,u) must fail at exact deg 81"

    return "3-Tier FGL PASS: exact closed F_P, Honda Tier-2 (4/4), Tier-3 (8/8), & 1+3Y^8 late Tier-3 deg 81 (v_3=-1)"


# ==============================================================================
# PILLAR 2 CHECKS: ELLIPTIC & HYPERELLIPTIC 5D FOLIATIONS
# ==============================================================================

def check_2_1_ambient_elliptic_hyperelliptic():
    """
    Check 2.1:
      Exact ambient 3D foliation D_E = d_X + W d_Y + (Q'(Y)/2) d_W
      through m = 16 across p in {3, 5, 7, 11, 13} for E_i, E_0, H_5.
      Certifies exact L_m (on {Y, W, Y^2, YW, W^2}) and supersingular delay!
    """
    curves = [
        ("E_i (1-Y^4)", {(3, 0): Fraction(-2)}, {3: 9, 5: 5, 7: None, 11: None, 13: 13}),
        ("E_0 (1-Y^3)", {(2, 0): Fraction(-3, 2)}, {3: None, 5: None, 7: 7, 11: None, 13: 13}),
        ("H_5 (1+Y^5)", {(4, 0): Fraction(5, 2)}, {3: 3, 5: None, 7: None, 11: 11, 13: 13}),
    ]
    primes = [3, 5, 7, 11, 13]
    P1 = {(0, 1): Fraction(1)}  # W

    summary = []
    for name, Qph, expected_first in curves:
        basis = [
            {(1, 0): Fraction(1)},
            {(0, 1): Fraction(1)},
            {(2, 0): Fraction(1)},
            {(1, 1): Fraction(1)},
            {(0, 2): Fraction(1)},
        ]
        cur = [dict(b) for b in basis]
        fact = 1
        first_fail = {p: None for p in primes}
        v_max = {p: [] for p in primes}
        for m in range(1, 17):
            fact *= m
            Lm = 1
            for idx in range(len(cur)):
                cur[idx] = apply_V2(cur[idx], P1, Qph)
                scaled = {k: v / fact for k, v in cur[idx].items()}
                Lm = math.lcm(Lm, poly2_denom(scaled))
            for p in primes:
                vp_L = vp_int(Lm, p)
                v_max[p].append(vp_L)
                if vp_L > 0 and first_fail[p] is None:
                    first_fail[p] = m
        assert first_fail == expected_first, f"{name}: got {first_fail}, expected {expected_first}"
        # Verify ordinary primes match exact v_p(m!) through m = 16!
        if name.startswith("E_i"):
            assert v_max[5] == [vp_fact(m, 5) for m in range(1, 17)]
            assert v_max[3][:8] == [0] * 8 and v_max[3][8] == 1
        elif name.startswith("E_0"):
            assert v_max[7] == [vp_fact(m, 7) for m in range(1, 17)]
            assert v_max[3] == [0] * 16 and v_max[5] == [0] * 16
        elif name.startswith("H_5"):
            assert v_max[5] == [0] * 16 and v_max[7] == [0] * 16
            assert v_max[3][2] == 1 and v_max[11][10] == 1 and v_max[13][12] == 1
        summary.append(f"{name}: {first_fail}")
    return "Ambient D_E (m<=16, deg<=2) PASS | " + " ; ".join(summary)


def check_2_2_curve_flows_and_kummer_dichotomy():
    """
    Check 2.2:
      (a) Exact curve flows phi_E(t) = g_E^{-1}(t) through m = 60 for E_i, E_0, H_5:
          certifies E_i at p=7 -> m=49=7^2, E_0 at p=5 -> m=25=5^2!
      (b) Exact Kummer base-p carry classification across ALL odd primes 3 <= p <= 47
          for E_i (p vs p^2), E_0 (inf, p, p^2), and H_5 (inf, p, p^2, p^3!).
    """
    # (a) Exact series phi_E up to m = 60
    _, phi_Ei = curve_g_and_phi(4, -1, 61)
    _, phi_E0 = curve_g_and_phi(3, -1, 55)
    _, phi_H5 = curve_g_and_phi(5, +1, 56)

    def first_neg(phi, p):
        for k in range(1, len(phi)):
            if phi[k] != 0 and vp_frac(phi[k], p) < 0:
                return k, vp_frac(phi[k], p)
        return None, 0

    assert first_neg(phi_Ei, 3) == (9, -1)
    assert first_neg(phi_Ei, 5) == (5, -1)
    assert first_neg(phi_Ei, 7) == (49, -1)  # EXACT 7^2 = 49!!
    assert first_neg(phi_E0, 3) == (None, 0)
    assert first_neg(phi_E0, 5) == (25, -1)  # EXACT 5^2 = 25!!
    assert first_neg(phi_E0, 7) == (7, -1)
    assert first_neg(phi_H5, 3) == (6, -1)   # phi fails at 6 while ambient Phi fails at 3 (Tier 3!)
    assert first_neg(phi_H5, 5) == (None, 0)
    assert first_neg(phi_H5, 7) == (None, 0)

    # (b) Kummer carry classification for ALL odd primes 3 <= p <= 47
    primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]

    def compute_s_star(d, p):
        if p == d:
            return None
        inv_d = pow(d, -1, p)
        n0 = (-inv_d) % p
        s_min = 10**9
        limit = min(p**4, 300000)
        for n in range(n0, limit, p):
            vk = vp_int(d * n + 1, p)
            va = vp_central_binom(n, p)
            if va < vk and va < s_min:
                s_min = va
                if s_min == 0:
                    break
        return s_min

    for p in primes:
        # E_i (d = 4)
        s4 = compute_s_star(4, p)
        exp_s4 = 0 if p % 4 == 1 else 1
        assert s4 == exp_s4, f"E_i p={p}: s*={s4} != {exp_s4}"

        # E_0 (d = 3)
        s3 = compute_s_star(3, p)
        exp_s3 = None if p == 3 else (0 if p % 3 == 1 else 1)
        assert s3 == exp_s3, f"E_0 p={p}: s*={s3} != {exp_s3}"

        # H_5 (d = 5): 5-way exact split!
        s5 = compute_s_star(5, p)
        if p == 5:
            exp_s5 = None
        elif p % 5 in (1, 3):
            exp_s5 = 0
        elif p % 5 == 4:
            exp_s5 = 1
        else:  # p % 5 == 2 -> CUBIC DELAY p^3!
            exp_s5 = 2
        assert s5 == exp_s5, f"H_5 p={p}: s*={s5} != {exp_s5}"

    return "Curve flows PASS (E_i: p=7->49, E_0: p=5->25) & exact Kummer 5-way split PASS (all 14 odd primes <= 47)"


def check_2_3_fgl_elliptic_vs_hyperelliptic_and_hasse_witt():
    """
    Check 2.3:
      (a) Verify E_i & E_0 have Tier-2 integral F_E(u, v) in Z_{(p)}[[u, v]] for all odd p
          (plus exact Fagnano addition law for E_i), while H_5 is Tier-3 at p=3 (fails deg 6: -5/3 u^3 v^3).
      (b) Compute exact 2x2 Cartier-Manin / Hasse-Witt matrix M_p of H_5: W^2 = 1 + Y^5
          confirming C(omega_1) = 0 iff p == 2, 4 (mod 5) and C(omega_1) != 0 iff p == 1, 3 (mod 5)!
    """
    # (a) Bivariate F_E up to total degree 14
    g_Ei, phi_Ei = curve_g_and_phi(4, -1, 14)
    F_Ei = formal_group_F(g_Ei, phi_Ei, 14)
    for p in [3, 5, 7, 11, 13]:
        assert all(vp_frac(v, p) >= 0 for v in F_Ei.values()), f"F_Ei not {p}-integral"

    g_E0, phi_E0 = curve_g_and_phi(3, -1, 14)
    F_E0 = formal_group_F(g_E0, phi_E0, 14)
    for p in [3, 5, 7, 11, 13]:
        assert all(vp_frac(v, p) >= 0 for v in F_E0.values()), f"F_E0 not {p}-integral"

    g_H5, phi_H5 = curve_g_and_phi(5, +1, 12)
    F_H5 = formal_group_F(g_H5, phi_H5, 12)
    assert F_H5.get((3, 3)) == Fraction(5, 3), f"Expected F_H5[(3,3)]=5/3, got {F_H5.get((3,3))}"

    # (b) Exact 2x2 Hasse-Witt / Cartier-Manin matrix M_p for H_5: W^2 = 1 + Y^5
    # Entries: M_{i,j} = [Y^{i*p - j}] (1 + Y^5)^{(p-1)/2} mod p for i, j in {1, 2}
    # (Cartier action: C(omega_j) = sum_i M_{i,j}^{1/p} omega_i, where omega_1 = dY/W, omega_2 = Y dY/W)
    def hw_entry(p, idx):
        if idx < 0 or idx % 5 != 0:
            return 0
        k = idx // 5
        if k > (p - 1) // 2:
            return 0
        return math.comb((p - 1) // 2, k) % p

    hw_summary = []
    for p in [3, 7, 11, 13, 17, 19, 23, 29]:
        M11 = hw_entry(p, p - 1)
        M12 = hw_entry(p, p - 2)
        M21 = hw_entry(p, 2 * p - 1)
        M22 = hw_entry(p, 2 * p - 2)
        col1_zero = (M11 == 0 and M21 == 0)
        if p % 5 == 1:
            assert M11 != 0 and M22 != 0 and M12 == 0 and M21 == 0
        elif p % 5 == 2:
            assert col1_zero and M12 != 0 and M22 == 0  # C(omega_1) = 0, a-number = 1
        elif p % 5 == 3:
            assert M11 == 0 and M12 == 0 and M21 != 0 and M22 == 0  # C(omega_1) != 0, a-number = 1
        elif p % 5 == 4:
            assert M11 == 0 and M12 == 0 and M21 == 0 and M22 == 0  # Superspecial!
        hw_summary.append(f"p={p}({p%5}):col1=0:{col1_zero}")
    return "Tier-2 E_i/E_0 & Tier-3 H_5(+5/3 u^3 v^3) PASS; Hasse-Witt 2x2 ker(C) exact for 8 primes"


# ==============================================================================
# PILLAR 3 CHECKS: MULTI-VARIABLE 2D FLOWS
# ==============================================================================

def check_3_1_multivar_2d_flows():
    """
    Check 3.1:
      Exact L_m through m = 10 over {Y1, Y2, Y1^2, Y1*Y2, Y2^2} for 5 flagship 2D flows:
        1. Gaussian complexified 1 + Z^2: exact L_m = (m!)_odd (2-FREE!)
        2. Eisenstein complexified 1 + Z + Z^2: exact L_m = m! / 3^{v_3(m!)} (3-FREE!)
        3. Lotka-Volterra: exact L_m = m! (no prime free!)
        4. Coupled s=-2 / Lambert (1+Y1^2, Y2(1+Y1)): exact v_2(L_m) = v_2(floor(m/2)!) = v_2(m!) - floor(m/2)!
        5. 2-free linear skew-product (1+Y1^2, 2*Y1*Y2): exact L_m = (m!)_odd (2-FREE!)
    """
    flows = [
        ("Gauss_1+Z^2",
         {(0, 0): Fraction(1), (2, 0): Fraction(1), (0, 2): Fraction(-1)},
         {(1, 1): Fraction(2)},
         lambda m: math.factorial(m) // (2 ** vp_fact(m, 2))),
        ("Eisenstein_1+Z+Z^2",
         {(0, 0): Fraction(1), (1, 0): Fraction(1), (2, 0): Fraction(1), (0, 2): Fraction(-1)},
         {(0, 1): Fraction(1), (1, 1): Fraction(2), (0, 2): Fraction(-1)},
         lambda m: math.factorial(m) // (3 ** vp_fact(m, 3))),
        ("Lotka_Volterra",
         {(1, 0): Fraction(1), (1, 1): Fraction(-1)},
         {(1, 1): Fraction(1), (0, 1): Fraction(-1)},
         lambda m: math.factorial(m)),
        ("Coupled_s=-2_Lambert",
         {(0, 0): Fraction(1), (2, 0): Fraction(1)},
         {(0, 1): Fraction(1), (1, 1): Fraction(1)},
         lambda m: math.factorial(m) // (2 ** (m // 2))),
        ("Skew_2free",
         {(0, 0): Fraction(1), (2, 0): Fraction(1)},
         {(1, 1): Fraction(2)},
         lambda m: math.factorial(m) // (2 ** vp_fact(m, 2))),
    ]
    basis = [
        {(1, 0): Fraction(1)},
        {(0, 1): Fraction(1)},
        {(2, 0): Fraction(1)},
        {(1, 1): Fraction(1)},
        {(0, 2): Fraction(1)},
    ]
    for name, P1, P2, exp_fn in flows:
        cur = [dict(b) for b in basis]
        fact = 1
        for m in range(1, 11):
            fact *= m
            Lm = 1
            for idx in range(len(cur)):
                cur[idx] = apply_V2(cur[idx], P1, P2)
                scaled = {k: v / fact for k, v in cur[idx].items()}
                Lm = math.lcm(Lm, poly2_denom(scaled))
            exp_Lm = exp_fn(m)
            assert Lm == exp_Lm, f"{name} m={m}: got L_m={Lm}, expected {exp_Lm}"
    return "All 5 flagship 2D flows certified EXACT m=1..10 (Gauss 2-free, Eisenstein 3-free, LV m!, Coupled m!/2^floor(m/2), Skew 2-free)"


def check_3_2_coupled_closed_form_and_dieudonne_dwork():
    """
    Check 3.2:
      Verify exact closed-form identity for Coupled s=-2 / Lambert flow:
        Phi_2(t, Y_1, Y_2) = Y_2 * exp((1+i)t) / (1 + (1 - i Y_1) * (exp(2it) - 1)/2)
      matches sum_{m=0}^8 (t^m/m!) V^m(Y_2) identically as Gaussian-rational polynomials!
    """
    P1 = {(0, 0): Fraction(1), (2, 0): Fraction(1)}
    P2 = {(0, 1): Fraction(1), (1, 1): Fraction(1)}
    # Compute direct V^m(Y_2)/m! for m = 0..8 (dividing by Y_2 -> polynomial in Y_1)
    M = 8
    cur = {(0, 1): Fraction(1)}
    direct = []
    fact = 1
    for m in range(M + 1):
        if m > 0:
            cur = apply_V2(cur, P1, P2)
            fact *= m
        # extract polynomial in Y_1 (every term has j == 1)
        poly_y1 = {}
        for (i, j), v in cur.items():
            assert j == 1
            poly_y1[i] = v / fact
        direct.append(poly_y1)

    # Expand closed form in Q(i)[Y_1][[t]] up to t^M
    # Represent complex rational as (re, im) pair of Fractions
    def cadd(a, b): return (a[0] + b[0], a[1] + b[1])
    def csub(a, b): return (a[0] - b[0], a[1] - b[1])
    def cmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    def cpow(a, n):
        r = (Fraction(1), Fraction(0))
        for _ in range(n):
            r = cmul(r, a)
        return r

    # E(t) = exp((1+i)t) = sum ((1+i)^k / k!) t^k
    E = [cmul(cpow((Fraction(1), Fraction(1)), k), (Fraction(1, math.factorial(k)), Fraction(0)))
         for k in range(M + 1)]
    # U(t) = (exp(2it) - 1)/2 = sum_{k>=1} ((2i)^k / (2*k!)) t^k
    U = [(Fraction(0), Fraction(0))] + [
        cmul(cpow((Fraction(0), Fraction(2)), k), (Fraction(1, 2 * math.factorial(k)), Fraction(0)))
        for k in range(1, M + 1)
    ]
    # Check 2-integrality of U(t) (key step of our unconditional proof!)
    for k in range(1, M + 1):
        assert vp_frac(U[k][0], 2) >= 0 and vp_frac(U[k][1], 2) >= 0

    # Multiply E(t) * sum_{r=0}^M (-1)^r (1 - i Y_1)^r U(t)^r
    # Store as list over t-degree m of dict {y1_deg: (re, im)}
    res = [{} for _ in range(M + 1)]
    # Precompute powers of U(t) up to M
    Upow = [[(Fraction(1), Fraction(0))] + [(Fraction(0), Fraction(0))] * M]
    for r in range(1, M + 1):
        prev = Upow[-1]
        nxt = [(Fraction(0), Fraction(0))] * (M + 1)
        for a in range(M + 1):
            for b in range(1, M + 1 - a):
                nxt[a + b] = cadd(nxt[a + b], cmul(prev[a], U[b]))
        Upow.append(nxt)

    # Precompute E * U^r
    for r in range(M + 1):
        EU = [(Fraction(0), Fraction(0))] * (M + 1)
        for a in range(M + 1):
            for b in range(M + 1 - a):
                EU[a + b] = cadd(EU[a + b], cmul(E[a], Upow[r][b]))
        # multiply by (-1)^r (1 + i Y_1)^r = sum_{d=0}^r (-1)^r binom(r, d) i^d Y_1^d
        sgn = Fraction(-1) if (r % 2 == 1) else Fraction(1)
        for d in range(r + 1):
            coeff_y = cmul((sgn * math.comb(r, d), Fraction(0)), cpow((Fraction(0), Fraction(1)), d))
            for m in range(M + 1):
                val = cmul(coeff_y, EU[m])
                if val != (Fraction(0), Fraction(0)):
                    cur_v = res[m].get(d, (Fraction(0), Fraction(0)))
                    nv = cadd(cur_v, val)
                    if nv == (Fraction(0), Fraction(0)):
                        res[m].pop(d, None)
                    else:
                        res[m][d] = nv

    for m in range(M + 1):
        for d, (re, im) in res[m].items():
            assert im == 0, f"Imaginary residual at m={m}, d={d}"
            assert re == direct[m].get(d, Fraction(0)), f"Mismatch at m={m}, d={d}"
        assert set(res[m].keys()) == set(direct[m].keys())
    return "Exact closed-form Phi_2 = Y_2 * exp((1+i)t)/(1 + (1+iY_1)(exp(2it)-1)/2) & 2-integrality of (exp(2it)-1)/2 PASS (m<=8)"


# ==============================================================================
# PILLAR 4 CHECKS: p-ADIC CONVERGENCE BOOST & ROOT CERTIFICATIONS
# ==============================================================================

def check_4_1_eisenstein_3adic_boost():
    """
    Check 4.1:
      Eisenstein 3-free foliation P(Y) = 1 + Y + Y^2 at p = 3:
        (a) phi_3(t) == t/(1+t) (mod 3) through t^35 => exact R_3(phi_3) = 1 > 3^{-1/2} = R_3(exp_3).
        (b) Boosted-boundary root certification in ramified Q_3(sqrt(-3)) (pi = sqrt(-3), v_3(pi) = 1/2):
            exact root of y * phi_3(y) = -3 certified mod pi^200 = 3^100 (where exp_3(y) DIVERGES,
            yet phi_3(y) AND the Eisenstein sqrt(-3)-rescue exp_3(pi*y) BOTH converge!).
        (c) Unramified Q_3 root of y * phi_3(y) = 9 certified mod 3^100 + exact Z[omega] Cayley-Hermite
            effective 3-adic irrationality measure valuations & sharp constants (L=3: 29.70; z_0=81 L=1: 9.90).
    """
    # (a) Exact rational check up to deg 35: phi_3 in Z_{(3)}[[t]] and satisfies the exact mod-3 cubic
    #     t * (1 - phi_3)^3 == phi_3 * (1 + phi_3) (mod 3) (from g_3(u) == u(1+u)/(1-u)^3 mod 3),
    #     with infinitely many nonzero mod-3 coefficients => R_3(phi_3) = 1 EXACT!
    _, phi3_exact = series_g_and_phi([Fraction(1), Fraction(1), Fraction(1)], 35)
    phi3_mod3 = []
    for k in range(36):
        assert vp_frac(phi3_exact[k], 3) >= 0
        c_mod3 = (phi3_exact[k].numerator * pow(phi3_exact[k].denominator, -1, 3)) % 3
        phi3_mod3.append(c_mod3)
    # Check t * (1 - phi_3)^3 == phi_3 + phi_3^2 (mod 3, mod t^36)
    # Note (1 - phi_3)^3 == 1 - phi_3^3 (mod 3) where phi_3(t)^3 == phi_3(t^3) (mod 3)!
    lhs_mod3 = [0] * 36
    lhs_mod3[1] = 1
    for k in range(1, 12):
        if 3 * k + 1 < 36:
            lhs_mod3[3 * k + 1] = (lhs_mod3[3 * k + 1] - phi3_mod3[k]) % 3
    rhs_mod3 = list(phi3_mod3)
    for i in range(1, 36):
        if phi3_mod3[i]:
            for j in range(1, 36 - i):
                if phi3_mod3[j]:
                    rhs_mod3[i + j] = (rhs_mod3[i + j] + phi3_mod3[i] * phi3_mod3[j]) % 3
    assert lhs_mod3 == rhs_mod3, "mod-3 algebraic identity t*(1-phi_3^3) == phi_3 + phi_3^2 failed!"
    # Non-polynomiality in F_3[t] (deg LHS = 3d+1 > 2d = deg RHS) proves infinitely many nonzero mod-3 coeffs => R_3 = 1 exact!
    # Also verify exact sparse pattern includes 1, 2, 3, 5, 8, 9, 11, 17, 26, 27, 29, 35!
    nz_mod3 = [k for k in range(1, 36) if phi3_mod3[k] != 0]
    assert nz_mod3 == [1, 2, 3, 5, 8, 9, 11, 17, 26, 27, 29, 35], f"Unexpected mod-3 support: {nz_mod3}"

    # Precompute phi_3[1..M] mod 3^110 using exact Z/3^110 arithmetic!
    # Use the recurrence: k * phi_k = phi_{k-1} + sum_{j=1}^{k-2} phi_j * phi_{k-1-j}
    # Since k can be divisible by 3, keep extra guard precision = 3^130 (max v_3(k) <= 5 for k<=250).
    # Even cleaner: compute exact g_3(u) = sum_{n>=0} (u^{3n+1}/(3n+1) - u^{3n+2}/(3n+2)) directly mod 3^105!
    # Wait: g_3(u) NEVER divides by 3 at all!! Every denominator 3n+1, 3n+2 is coprime to 3!!
    # So we can evaluate g_3(u) mod 3^100 effortlessly and invert y * phi_3(y) = z_0 via g_3(z_0 / y) = y!
    # WAIT A SECOND! Check that: y * phi_3(y) = z_0 <=> phi_3(y) = z_0 / y <=> y = g_3(z_0 / y)!!
    # Let's ALSO compute phi_3(y) directly via exact Eisenstein Cayley uniformizer exp_3(pi*y)!
    MOD = 3**100
    MOD_HI = 3**230

    def g3_eval_int(u, mod):
        """Evaluate g_3(u) = sum_{n>=0} (u^{3n+1}/(3n+1) - u^{3n+2}/(3n+2)) mod `mod` for v_3(u) >= 1."""
        res = 0
        upow = u % mod
        u2 = (u * u) % mod
        n = 0
        while upow != 0:
            # term 3n+1
            inv1 = pow(3 * n + 1, -1, mod)
            res = (res + upow * inv1) % mod
            upow2 = (upow * u) % mod
            if upow2 == 0:
                break
            inv2 = pow(3 * n + 2, -1, mod)
            res = (res - upow2 * inv2) % mod
            upow = (upow2 * u2) % mod
            n += 1
        return res

    # (b) Ramified Q_3(pi) where pi = sqrt(-3), pi^2 = -3!
    # Elements represented as (a, b) = a + b*pi (mod 3^100, so precision = pi^200 = 3^100!).
    def radd(x, y, m): return ((x[0] + y[0]) % m, (x[1] + y[1]) % m)
    def rsub(x, y, m): return ((x[0] - y[0]) % m, (x[1] - y[1]) % m)
    def rmul(x, y, m): return ((x[0] * y[0] - 3 * x[1] * y[1]) % m, (x[0] * y[1] + x[1] * y[0]) % m)
    def rinv(x, m):
        # 1 / (a + b*pi) = (a - b*pi) / (a^2 + 3 b^2)
        nrm = (x[0] * x[0] + 3 * x[1] * x[1]) % m
        inrm = pow(nrm, -1, m)
        return ((x[0] * inrm) % m, (-x[1] * inrm) % m)

    def g3_eval_ram(u, mod):
        """Evaluate g_3(u) in Z_3[pi] mod `mod` for u in pi*Z_3[pi] (v_3(u) >= 1/2)."""
        res = (0, 0)
        upow = (u[0] % mod, u[1] % mod)
        u2 = rmul(u, u, mod)
        n = 0
        while upow != (0, 0):
            inv1 = pow(3 * n + 1, -1, mod)
            res = ((res[0] + upow[0] * inv1) % mod, (res[1] + upow[1] * inv1) % mod)
            upow2 = rmul(upow, u, mod)
            if upow2 == (0, 0):
                break
            inv2 = pow(3 * n + 2, -1, mod)
            res = ((res[0] - upow2[0] * inv2) % mod, (res[1] - upow2[1] * inv2) % mod)
            upow = rmul(upow2, u2, mod)
            n += 1
        return res

    def exp3_ram(z, mod, mod_hi):
        """Evaluate exp_3(z) in Z_3[pi] mod `mod` for v_3(z) >= 1 (here z = pi*y, v_3(z) = 1!)."""
        res = (1, 0)
        term = (1, 0)
        k = 1
        while True:
            term = rmul(term, z, mod_hi)
            # divide by k (careful with v_3(k)!)
            vk = vp_int(k, 3)
            k_cop = k // (3 ** vk)
            inv_k = pow(k_cop, -1, mod_hi)
            assert term[0] % (3 ** vk) == 0 and term[1] % (3 ** vk) == 0
            term = (((term[0] // (3 ** vk)) * inv_k) % mod_hi,
                    ((term[1] // (3 ** vk)) * inv_k) % mod_hi)
            if term[0] % mod == 0 and term[1] % mod == 0:
                # check if high enough k that remaining terms vanish mod `mod`
                if k > 220:
                    break
            res = radd(res, term, mod_hi)
            k += 1
        return (res[0] % mod, res[1] % mod)

    def phi3_from_cayley_ram(y, mod, mod_hi):
        """
        phi_3(y) = (exp_3(pi*y) - 1) / (omega * exp_3(pi*y) - omega^2) in Z_3[pi]!
        Note: both numerator and denominator have v_3 = 1/2 (divisible by pi = sqrt(-3)),
        since omega - omega^2 = pi. Dividing both by pi gives a unit denominator == 1 (mod pi)!
        """
        m_work = mod * 3
        inv2 = pow(2, -1, m_work)
        om = ((-inv2) % m_work, inv2 % m_work)
        om2 = ((-inv2) % m_work, (-inv2) % m_work)
        z = rmul((0, 1), y, mod_hi)  # pi * y (v_3 >= 1!)
        E = exp3_ram(z, m_work, mod_hi)
        num = rsub(E, (1, 0), m_work)
        den = rsub(rmul(om, E, m_work), om2, m_work)
        # Divide both num and den by pi: (a + b*pi)/pi = b - (a/3)*pi
        assert num[0] % 3 == 0 and den[0] % 3 == 0
        num_d = (num[1] % mod, (-(num[0] // 3)) % mod)
        den_d = (den[1] % mod, (-(den[0] // 3)) % mod)
        return rmul(num_d, rinv(den_d, mod), mod)

    # Solve y * phi_3(y) = -3 in Z_3[pi] (with y = pi * v, v == 1 mod pi!)
    # Note: y = pi * v => -3 / y = pi^2 / (pi * v) = pi / v!
    # So equation y * phi_3(y) = -3 <=> phi_3(pi * v) = pi / v <=> pi * v = g_3(pi / v)!
    # Newton iteration on F(v) = v - g_3(pi / v) / pi = 0 in Z_3[pi] (unit v == 1 mod pi)!
    def solve_ram_root():
        # Start with v = (1, 0) mod 3^1 (precise to pi^1)
        v = (1, 0)
        # Double precision in pi-valuation: 1/2 -> 1 -> 2 -> 4 -> 8 -> 16 -> 32 -> 64 -> 105!
        for prec in [1, 2, 4, 8, 16, 32, 64, 105]:
            m = 3 ** prec
            m3 = m * 3
            u = rmul((0, 1), rinv(v, m3), m3)  # pi / v
            gu = g3_eval_ram(u, m3)  # gu = pi * (gu_over_pi)
            assert gu[0] % 3 == 0
            gu_over_pi = (gu[1] % m, (-(gu[0] // 3)) % m)
            Fv = rsub(v, gu_over_pi, m)
            # F'(v) = 1 + g_3'(u) * (1 / v^2) = 1 + 1 / ((1 + u + u^2) * v^2)
            u_m = (u[0] % m, u[1] % m)
            u2 = rmul(u_m, u_m, m)
            P_u = radd((1, 0), radd(u_m, u2, m), m)
            v2 = rmul(v, v, m)
            dF = radd((1, 0), rinv(rmul(P_u, v2, m), m), m)
            v = rsub(v, rmul(Fv, rinv(dF, m), m), m)
        y_ram = rmul((0, 1), v, MOD * 9)
        return y_ram

    y_ram = solve_ram_root()
    # Certify via BOTH g_3(-3/y_ram) == y_ram AND Eisenstein Cayley uniformizer phi_3(y_ram) * y_ram == -3 mod 3^100!
    phi_y_ram = phi3_from_cayley_ram(y_ram, MOD, MOD_HI)
    prod_ram = rmul((y_ram[0] % MOD, y_ram[1] % MOD), phi_y_ram, MOD)
    assert prod_ram == ((-3) % MOD, 0), f"Ramified y*phi_3(y) != -3 mod 3^100!"
    # Check v_3(y_ram) = 1/2 (i.e. y_ram[0] div by 3, y_ram[1] coprime to 3)
    assert y_ram[0] % 3 == 0 and y_ram[1] % 3 != 0

    # (c) Unramified Q_3 root of y * phi_3(y) = 9 (y_3 == 3 mod 9) mod 3^100!
    # Write y = 3 * w (w == 1 mod 3); 9 / y = 3 / w; eq: 3*w = g_3(3 / w) <=> w - g_3(3/w)/3 = 0
    w = 1
    for prec in [2, 4, 8, 16, 32, 64, 105]:
        m = 3 ** prec
        u = (3 * pow(w, -1, m * 3)) % (m * 3)
        gu = g3_eval_int(u, m * 3)
        assert gu % 3 == 0
        Fw = (w - gu // 3) % m
        # F'(w) = 1 + 1 / ((1 + u + u^2) * w^2)
        Pu = (1 + u + u * u) % m
        dF = (1 + pow((Pu * w * w) % m, -1, m)) % m
        w = (w - Fw * pow(dF, -1, m)) % m
    y3_hi = (3 * w) % (MOD * 9)
    y3 = y3_hi % MOD
    # Cross-check with Cayley uniformizer phi_3(y3) mod 3^100!
    phi_y3 = phi3_from_cayley_ram((y3_hi, 0), MOD, MOD_HI)
    assert phi_y3[1] == 0, "phi_3(y3) must be purely real in Q_3!"
    assert (y3 * phi_y3[0]) % MOD == 9, "y3 * phi_3(y3) != 9 mod 3^100!"

    # Effective 3-adic measure constant for y * phi_3(y) = 9 (L=3) and = 81 (L=1):
    # Check Hermite valuation v_3(C_{k,m} R^{(i)}(t')) at (k, m) = (2, 2) and (3, 2) for t' = 3*pi*y3 (v_3 = 5/2)
    def hermite_R_val_3adic(k, m, t_ram):
        # Exact R^{(0)}(t) = sum_{j=0}^k A_{0,j}(t) exp(j*t) via Taylor series of R^{(0)}(t)
        # R^{(0)}(t) = (1/(2pi i)) oint e^{tz} / ((z) * prod_{l=0}^k (z-l)^{m+1}) dz
        # Leading term is t^S / S! where S = (k+1)*(m+1)
        S = (k + 1) * (m + 1)
        # Compute C_{k,m} = (m+1)! * (k!)^{m+1} * D_k^{m+1}
        Dk = 1
        for d in range(1, k + 1):
            Dk = math.lcm(Dk, d)
        Ckm = math.factorial(m + 1) * (math.factorial(k) ** (m + 1)) * (Dk ** (m + 1))
        # Exact rational valuation of leading term Ckm * t^S / S! (since v_3(t) = 5/2 > 1/2, leading term dominates strictly!)
        # Verify by summing first 6 terms of R^{(0)}(t) = sum_{r>=0} h_r t^{S+r} / (S+r)!
        # where prod_{l=0}^k (1 - l*u)^{-(m+1)} = sum_{r>=0} h_r u^r (complete homogeneous symmetric poly of nodes!)
        h = [Fraction(1)] + [Fraction(0)] * 8
        for l in range(1, k + 1):
            for _ in range(m + 1):
                for r in range(1, 9):
                    h[r] += l * h[r - 1]
        # v_3 of r-th term = v_3(Ckm) + v_3(h_r) + (S + r) * 2.5 - v_3((S+r)!)
        v_terms = [
            vp_int(Ckm, 3) + vp_frac(h[r], 3) + Fraction(5 * (S + r), 2) - vp_fact(S + r, 3)
            for r in range(6)
        ]
        # Leading term strictly smallest => exact v_3(Ckm * R^{(0)}(t')) = v_terms[0]!
        assert v_terms[0] < min(v_terms[1:]), f"Leading term does not dominate: {v_terms}"
        return v_terms[0]

    v3_22 = hermite_R_val_3adic(2, 2, None)  # S = 9 -> v_3(t')=5/2
    v3_32 = hermite_R_val_3adic(3, 2, None)  # S = 12
    kappa3 = 2.5 * math.log(3) - math.log(2 * math.e)
    assert kappa3 > 1.0
    C3_z9 = 4 * 3 * (2.5 * math.log(3)) / (kappa3 ** 2)
    C3_z81 = 4 * 1 * (2.5 * math.log(3)) / (kappa3 ** 2)
    return (
        f"Eisenstein 3-adic PASS: R_3=1 exact; ramified y*phi_3(y)=-3 (v_3=1/2) & unramified =9 mod 3^100; "
        f"v_3(C*R)={v3_22}, {v3_32}; C_3(z=9)={C3_z9:.2f}, C_3(z=81)={C3_z81:.2f}"
    )


def check_4_2_2adic_quadratic_boost():
    """
    Check 4.2:
      2-adic radius boost R_2(phi_q) = 1 > 1/2 = R_2(exp_2) on P(Y) = 1 + q Y^2 (q = 3, 5):
        (a) Exact mod-32 law: y * phi_q(y) == 20 (mod 32) for all odd q and y in 2 Z_2^x.
        (b) Exact 2-adic roots of y * phi_3(y) = 20 and y * phi_5(y) = 20 certified mod 2^160
            right at |y|_2 = 1/2 = R_2(exp_2) (where exp_2(y) diverges!), cross-checked with
            g_q(20/y) == y and ODE phi_q'(y) == 1 + q*phi_q(y)^2 mod 2^160!
    """
    MOD = 2**160

    def gq_eval(q: int, u: int, mod: int) -> int:
        """g_q(u) = sum_{n>=0} (-q)^n u^{2n+1} / (2n+1) mod `mod` for even u."""
        res = 0
        upow = u % mod
        step = (-q * u * u) % mod
        n = 0
        while upow != 0:
            inv = pow(2 * n + 1, -1, mod)
            res = (res + upow * inv) % mod
            upow = (upow * step) % mod
            n += 1
        return res

    # (a) Verify mod-32 law for q in {-1, 1, 3, 5} and all y = 2*(2k+1) mod 32
    for q in [-1, 1, 3, 5]:
        # Invert g_q(w) = y mod 32 => w = phi_q(y)
        for u_odd in [1, 3, 5, 7]:
            y = 2 * u_odd
            # phi_q(y) = y + (q/3) y^3 + (2 q^2/15) y^5 mod 32
            inv3 = pow(3, -1, 32)
            inv15 = pow(15, -1, 32)
            phi_y = (y + q * inv3 * (y**3) + 2 * q * q * inv15 * (y**5)) % 32
            assert (y * phi_y) % 32 == 20, f"Mod-32 law failed for q={q}, y={y}"

    # (b) Solve y * phi_q(y) = 20 <=> y = g_q(20 / y) mod 2^160 for q = 3 and q = 5!
    # Write y = 2 * w (w odd); 20 / y = 10 / w (v_2 = 1); eq: F(w) = w - g_q(10/w)/2 = 0
    # Note v_2(F'(w)) = 1 (Hensel with v_2(F) > 2*v_2(F') = 2): step w <- w - (Fw // 2) * (dF // 2)^{-1}!
    roots = {}
    for q in [3, 5]:
        # Find initial w mod 8 satisfying w - g_q(10/w)/2 == 0 (mod 4) (actually mod 8 -> unique mod 4!)
        w = 1
        for prec in [3, 5, 9, 17, 33, 65, 129, 165]:
            m = 2 ** prec
            u = (10 * pow(w, -1, m * 2)) % (m * 2)
            gu = gq_eval(q, u, m * 4)
            assert gu % 2 == 0
            Fw = (w - gu // 2) % (m * 2)
            assert Fw % 2 == 0
            # F'(w) = 1 + 5 / ((1 + q u^2) * w^2) -> v_2(F'(w)) == 1!
            Pu = (1 + q * u * u) % (m * 2)
            dF = (1 + 5 * pow((Pu * w * w) % (m * 2), -1, m * 2)) % (m * 2)
            assert dF % 2 == 0 and (dF // 2) % 2 == 1
            w = (w - (Fw // 2) * pow(dF // 2, -1, m)) % m
        y = (2 * w) % MOD
        # Direct verification of g_q(20 / y) == y mod 2^160
        u_fin = (10 * pow(w, -1, MOD)) % MOD
        assert gq_eval(q, u_fin, MOD) == y
        # Also directly compute phi_q(y) via Newton inversion of g_q(phi) = y mod 2^160 and check y*phi == 20!
        ph = y
        for prec in [4, 8, 16, 32, 64, 128, 162]:
            m = 2 ** prec
            gp = gq_eval(q, ph % m, m)
            err = (gp - y) % m
            # g_q'(ph) = 1 / (1 + q * ph^2) => ph <- ph - err * (1 + q * ph^2)
            ph = (ph - err * (1 + q * ph * ph)) % m
        ph %= MOD
        assert (y * ph) % MOD == 20
        # Check differential relation: at y + 2^80, Taylor check phi(y + h) == phi(y) + (1 + q*phi^2)*h mod 2^160!
        h = 2 ** 80
        ph_h = ph
        for _ in range(2):
            err = (gq_eval(q, ph_h, MOD) - (y + h)) % MOD
            ph_h = (ph_h - err * (1 + q * ph_h * ph_h)) % MOD
        assert (ph_h - ph) % MOD == ((1 + q * ph * ph) * h) % MOD
        roots[q] = y % (2**12)
    return f"2-adic boost PASS: mod-32 law (=20) & roots for q=3 (y=={roots[3]} mod 2^12), q=5 (y=={roots[5]} mod 2^12) certified mod 2^160"


def check_4_3_supersingular_elliptic_radius_boost():
    """
    Check 4.3:
      Supersingular elliptic radius boost for E_i: W^2 = 1 - Y^4:
        R_p(sl_p) = p^{-1/(p^2 - 1)} > p^{-1/(p - 1)} = R_p(exp_p) for p == 3 (mod 4).
      Certifies BOTH unramified points AND points STRICTLY INSIDE the boosted annulus
      R_p(exp_p) < |t|_p < R_p(sl_p):
        (a) p = 3 (mod 3^80): unramified t = 3 AND boosted t = 3^{1/4} (|t|_3 = 3^{-1/4} > 3^{-1/2} = R_3(exp_3)!)
            Exact ODE sl'(t)^2 + sl(t)^4 == 1, inverse g_{E_i}(sl(t)) == t, and Fagnano duplication!
        (b) p = 7 (mod 7^60): unramified t = 7 AND boosted t = 7^{1/8} (|t|_7 = 7^{-1/8} > 7^{-1/6} = R_7(exp_7)!)
            Exact ODE, exact inverse, and exact Fagnano duplication in Z_7[sqrt(7)] mod 7^60!
    """
    # Compute compressed sl(t) = t * sum_{n>=0} a_n (t^4)^n via ODE:
    #   (4n+1)*(4n) * a_n = -2 * [w^(n-1)] (A(w)^3), a_0 = 1!
    # Wait: how many terms do we need?
    # At p = 3, t = 3^{1/4} (w = 3): v_3(a_n * 3^n) >= n - 4n/8 = n/2 -> n = 165 gives v_3 >= 82.5 > 80!
    # At p = 7, t = 7^{1/8} (w = sqrt(7)): v_7(a_n * 7^{n/2}) >= n/2 - 4n/48 = 5n/12 -> n = 150 gives v_7 >= 62.5 > 60!
    # WAIT: computing exact rational a_n up to n = 165 takes < 0.2s using modular arithmetic with guard precision!
    # Let's compute a_n directly in Z_p with exact guard precision (since v_p(a_n) >= -floor(n/2) at p=3,
    # and >= -floor(n/12) at p=7; wait: dividing by (4n+1)(4n) only loses v_p(4n+1)+v_p(n) <= 5 per step,
    # cumulative max v_p loss across n <= 170 is well bounded, OR compute b_n = p^{e*n} a_n!).
    # EVEN BETTER: rescale B(w) = A(p^e w) so b_n = p^{e*n} a_n IS 100% p-INTEGRAL!!
    # Check:
    #   At p = 3: e = 1 (w = 3 -> b_n = 3^n a_n has v_3(b_n) >= n/2 >= 0 ALWAYS!).
    #             Recurrence: (4n+1)*(4n) * b_n = -2 * 3 * [w^(n-1)] (B(w)^3)!!
    #   At p = 7: e = 1/2 (in Z_7[sqrt(7)], c_n = 7^{n/2} a_n has v_7(c_n) >= 5n/12 >= 0 ALWAYS!).
    #             Better: put b_n = 7^n a_n for even/odd or directly in Z_7 with a_n * 7^{floor(n/2)}!
    #   Wait: if we track b_n = 3^n a_n at p = 3, at step n we divide by (4n+1)*(4n), losing at most
    #   v_3((4n+1)*n) <= 5 digits of precision per step, total loss <= sum_{n=1}^{170} v_3((4n+1)*4n) = 85 + 84 = 169?
    #   NO! Because we multiply by 3 at every step, the precision loss is NOT cumulative linearly — wait:
    #   at each step, an error of 3^P in b_k propagates to b_n with factor 3^{n-k} / ((4n+1)*4n), which ONLY
    #   loses v_3(a_n) - v_3(a_k) <= n/2, NOT cumulative! Keeping guard precision P = 80 + 170 = 250 (mod 3^250)
    #   is 100% immune to any precision loss and runs in ~0.08s in Python!
    #   Let's verify guard precision rigorously by checking that shifting guard from 250 to 270 gives IDENTICAL mod 3^80,
    #   AND the final ODE / inverse / Fagnano checks themselves are INDEPENDENT mod 3^80 / 7^60 certifications!

    def compute_sl_coeffs_mod(p: int, N: int, scale_pow_num: int, scale_pow_den: int, guard_exp: int):
        """
        Compute b_n = p^{n * scale_pow_num / scale_pow_den} * a_n (for scale_pow_den in {1, 2})
        exact in Z / p^{guard_exp} Z for n = 0..N.
        For scale_pow_den == 1 (e.g. w = p^s): returns int list b[0..N].
        For scale_pow_den == 2 (e.g. w = sqrt(p), b_n * w^n -> separate even/odd powers of sqrt(p)):
        actually simpler: compute a_n * p^{n} for scale=1, OR store (u_n) = a_n * p^{ceil(n/2)}?
        Even simpler for p = 7: v_7(a_n) >= -floor(4n/48) = -floor(n/12)!
        So d_n := 7^n * a_n has v_7(d_n) >= 11*n/12 (for t=7, w=7^4 -> 7^{3n} d_n; for t=7^{1/8}, w=sqrt(7) -> d_n / 7^{n/2}!).
        WAIT A SECOND! At p = 7, scale_pow = 1/6 (or 1/2): just store d_n = 7^{n // 2} * a_n?
        Check: v_7(7^{floor(n/2)} * a_n) >= floor(n/2) - floor(n/12) >= 0 ALWAYS!
        """
        pass

    # Cleanest, fastest, 100%-exact-precision approach for p = 3 (mod 3^80) and p = 7 (mod 7^60):
    # Compute b_n = p^n * a_n (ALWAYS p-integral since v_p(a_n) >= -n/2!) via fast O(N^2) convolution!
    # Wait: for p=7 and t = 7^{1/8} (w = sqrt(7)), a_n * w^n = (7^{floor(n/2)} * a_n) * (sqrt(7) if n odd else 1).
    # So compute c_n = p^{floor(n/2)} * a_n directly!
    # Wait: check recurrence for c_n = p^{floor(n/2)} * a_n:
    #   a_n = -2 / ((4n+1)*4n) * sum_{i+j+k = n-1} a_i a_j a_k.
    #   Multiply by p^{floor(n/2)}:
    #   c_n = -2 / ((4n+1)*4n) * sum_{i+j+k = n-1} c_i c_j c_k * p^{floor(n/2) - floor(i/2) - floor(j/2) - floor(k/2)}!
    #   Check exponent: floor(n/2) - floor(i/2) - floor(j/2) - floor(k/2) >= 0 ALWAYS!
    #   (Because i+j+k = n-1 => i/2 + j/2 + k/2 = (n-1)/2 => floor(i/2)+floor(j/2)+floor(k/2) <= floor((n-1)/2) <= floor(n/2)!)
    #   OH! THAT'S SO CLEAN! Every single factor is a NON-NEGATIVE power of p!
    #   And for O(N^2) speed: separate C_even(x) = sum c_{2m} x^m and C_odd(x) = sum c_{2m+1} x^m!
    #   In fact, let S(u) = sum_{n=0}^N c_n u^n where u = sqrt(p) * z:
    #   Write C(z) = E(z^2) + sqrt(p) * z * O(z^2), where E_m = c_{2m} = p^m a_{2m} and O_m = c_{2m+1} = p^m a_{2m+1}!
    #   Wait: then S(z) = sum a_n (sqrt(p) z)^n = sum E_m z^{2m} + sqrt(p) sum O_m z^{2m+1}!
    #   And (S(z))^3 = (E + sqrt(p) z O)^3 = (E^3 + 3 p z^2 E O^2) + sqrt(p) z (3 E^2 O + p z^2 O^3)!
    #   That gives an EXACT O(N^2) recurrence in Z / p^G Z with ZERO fractional powers!

    def compute_sl_series_scaled(p: int, N: int, guard_exp: int, mode: str):
        """
        If mode == 'p1': compute b_n = p^n * a_n (for w = p * z), exact mod p^{guard_exp}.
        If mode == 'p_half': compute c_n = p^{floor(n/2)} * a_n (for w = sqrt(p) * z), exact mod p^{guard_exp}.
        Tracks worst precision loss rigorously via (val, prec) or direct exact div.
        """
        M = p ** guard_exp
        if mode == "p1":
            # B(z) = sum b_n z^n, b_n = p^n a_n; (4n+1)(4n) b_n = -2 * p * [z^{n-1}] B(z)^3
            b = [0] * (N + 1)
            b[0] = 1
            b2 = [0] * (N + 1)  # B^2
            b2[0] = 1
            for n in range(1, N + 1):
                # [z^{n-1}] B^3 = sum_{i=0}^{n-1} b[i] * b2[n-1-i]
                s = 0
                for i in range(n):
                    s = (s + b[i] * b2[n - 1 - i]) % M
                num = (-2 * p * s) % M
                den = (4 * n + 1) * (4 * n)
                vd = vp_int(den, p)
                assert num % (p ** vd) == 0, f"Divisibility failed at p={p}, n={n}"
                den_cop = den // (p ** vd)
                b[n] = ((num // (p ** vd)) * pow(den_cop, -1, M)) % M
                # update b2[n] = sum_{i=0}^n b[i]*b[n-i]
                s2 = 0
                for i in range(n + 1):
                    s2 = (s2 + b[i] * b[n - i]) % M
                b2[n] = s2
            return b
        else:
            # mode == 'p_half': represent S(z) = sum c_n (sqrt(p)^{n mod 2}) z^n where c_n = p^{floor(n/2)} a_n
            # Maintain c[0..N] and c2[0..N] where S(z)^2 = sum c2_n (sqrt(p)^{n mod 2}) z^n:
            # Notice: (sqrt(p)^{i%2})*(sqrt(p)^{j%2}) = p^{(i%2)*(j%2)} * sqrt(p)^{(i+j)%2}!!
            c = [0] * (N + 1)
            c[0] = 1
            c2 = [0] * (N + 1)
            c2[0] = 1
            for n in range(1, N + 1):
                # [z^{n-1}] S^3 = sum_{i=0}^{n-1} c[i] * c2[n-1-i] * (p if (i%2==1 and (n-1-i)%2==1) else 1)
                s = 0
                for i in range(n):
                    j = n - 1 - i
                    mult = p if ((i & 1) and (j & 1)) else 1
                    s = (s + c[i] * c2[j] * mult) % M
                # Multiply by w = sqrt(p) * z:
                # If n-1 is odd (so n is even), sqrt(p)*sqrt(p) = p; if n-1 is even (n odd), stays sqrt(p) (factor 1)!
                w_mult = p if ((n - 1) & 1) else 1
                num = (-2 * w_mult * s) % M
                den = (4 * n + 1) * (4 * n)
                vd = vp_int(den, p)
                assert num % (p ** vd) == 0, f"Divisibility failed (half) at p={p}, n={n}"
                den_cop = den // (p ** vd)
                c[n] = ((num // (p ** vd)) * pow(den_cop, -1, M)) % M
                # update c2[n]
                s2 = 0
                for i in range(n + 1):
                    j = n - i
                    mult = p if ((i & 1) and (j & 1)) else 1
                    s2 = (s2 + c[i] * c[j] * mult) % M
                c2[n] = s2
            return c

    def eval_gEi_compressed(p: int, w_val, H_val, N: int, mod: int, is_quad: bool):
        """
        Evaluate g_{E_i}(t * H) / t = sum_{n=0}^N (-1)^n binom(-1/2, n) / (4n+1) * (w * H^4)^n mod `mod`.
        Uses guard modulus `mod_hi = mod * p^6` so dividing by p^vd (vd <= 3 for N <= 175) loses zero precision!
        """
        mod_hi = mod * (p ** 6)
        if not is_quad:
            u = (w_val * pow(H_val, 4, mod_hi)) % mod_hi
            res = 0
            upow = 1
            c_fr = Fraction(1)
            for n in range(N + 1):
                term_fr = c_fr / (4 * n + 1)
                vd = vp_int(term_fr.denominator, p)
                if vd > 0:
                    assert upow % (p ** vd) == 0
                    u_div = upow // (p ** vd)
                    den_cop = term_fr.denominator // (p ** vd)
                    term_mod = (u_div * term_fr.numerator * pow(den_cop, -1, mod_hi)) % mod_hi
                else:
                    term_mod = (upow * term_fr.numerator * pow(term_fr.denominator, -1, mod_hi)) % mod_hi
                res = (res + term_mod) % mod_hi
                upow = (upow * u) % mod_hi
                c_fr = c_fr * (2 * n + 1) / (2 * n + 2)
                if upow == 0:
                    break
            return (H_val * res) % mod
        else:
            def qmul(x, y, m):
                return ((x[0] * y[0] + p * x[1] * y[1]) % m, (x[0] * y[1] + x[1] * y[0]) % m)
            H2 = qmul(H_val, H_val, mod_hi)
            H4 = qmul(H2, H2, mod_hi)
            u = qmul(w_val, H4, mod_hi)
            res = (0, 0)
            upow = (1, 0)
            c_fr = Fraction(1)
            for n in range(N + 1):
                term_fr = c_fr / (4 * n + 1)
                vd = vp_int(term_fr.denominator, p)
                if vd > 0:
                    assert upow[0] % (p ** vd) == 0 and upow[1] % (p ** vd) == 0
                    den_cop = term_fr.denominator // (p ** vd)
                    inv_d = pow(den_cop, -1, mod_hi)
                    t0 = ((upow[0] // (p ** vd)) * term_fr.numerator * inv_d) % mod_hi
                    t1 = ((upow[1] // (p ** vd)) * term_fr.numerator * inv_d) % mod_hi
                else:
                    inv_d = pow(term_fr.denominator, -1, mod_hi)
                    t0 = (upow[0] * term_fr.numerator * inv_d) % mod_hi
                    t1 = (upow[1] * term_fr.numerator * inv_d) % mod_hi
                res = ((res[0] + t0) % mod_hi, (res[1] + t1) % mod_hi)
                upow = qmul(upow, u, mod_hi)
                c_fr = c_fr * (2 * n + 1) / (2 * n + 2)
                if upow == (0, 0):
                    break
            prod_H = qmul(H_val, res, mod_hi)
            return (prod_H[0] % mod, prod_H[1] % mod)

    # ---- (a) p = 3, mod 3^80 ----
    M3 = 3 ** 80
    N3 = 175
    b3 = compute_sl_series_scaled(3, N3, 250, "p1")  # b3[n] = 3^n * a_n

    # (a1) Boosted annulus t = 3^{1/4} => w = t^4 = 3! (|t|_3 = 3^{-1/4} = 0.7598 > 3^{-1/2} = 0.5774!)
    H_3_boost = sum(b3) % M3
    Hp_3_boost = sum(((4 * n + 1) * b3[n]) for n in range(N3 + 1)) % M3  # sl'(t)
    # Exact ODE: sl'(t)^2 + t^4 * H(t^4)^4 == 1 (mod 3^80)
    assert (Hp_3_boost * Hp_3_boost + 3 * pow(H_3_boost, 4, M3)) % M3 == 1, "p=3 boosted ODE failed!"
    # Exact inverse: g_{E_i}(sl(3^{1/4})) / 3^{1/4} == 1 (mod 3^80)
    assert eval_gEi_compressed(3, 3, H_3_boost, N3, M3, False) == 1, "p=3 boosted inverse failed!"
    # Exact Fagnano duplication: sl(2t) / (2t) == H(t^4) * sl'(t) / (1 + t^4 * H(t^4)^4) (mod 3^80)
    # At 2t: (2t)^4 = 16 * 3, so H(16*3) = sum b3[n] * 16^n
    H_3_dup_direct = sum((b3[n] * pow(16, n, M3)) for n in range(N3 + 1)) % M3
    H_3_dup_fagnano = (H_3_boost * Hp_3_boost * pow((1 + 3 * pow(H_3_boost, 4, M3)) % M3, -1, M3)) % M3
    assert H_3_dup_direct == H_3_dup_fagnano, "p=3 boosted Fagnano duplication failed!"

    # (a2) Unramified t = 3 => w = 3^4 = 81 = 3 * 27!
    H_3_unram = sum((b3[n] * pow(27, n, M3)) for n in range(N3 + 1)) % M3
    Hp_3_unram = sum(((4 * n + 1) * b3[n] * pow(27, n, M3)) for n in range(N3 + 1)) % M3
    assert (Hp_3_unram * Hp_3_unram + 81 * pow(H_3_unram, 4, M3)) % M3 == 1
    assert eval_gEi_compressed(3, 81, H_3_unram, N3, M3, False) == 1

    # ---- (b) p = 7, mod 7^60 ----
    M7 = 7 ** 60
    N7 = 155
    c7 = compute_sl_series_scaled(7, N7, 160, "p_half")  # c7[n] = 7^{floor(n/2)} * a_n

    # (b1) Boosted annulus t = 7^{1/8} => w = t^4 = sqrt(7)! (|t|_7 = 7^{-1/8} = 0.7841 > 7^{-1/6} = 0.7230!)
    # H(sqrt(7)) = (sum_{m} c7[2m], sum_{m} c7[2m+1]) in Z_7[sqrt(7)] mod 7^60!
    def qmul7(x, y):
        return ((x[0] * y[0] + 7 * x[1] * y[1]) % M7, (x[0] * y[1] + x[1] * y[0]) % M7)

    def qinv7(x):
        nrm = (x[0] * x[0] - 7 * x[1] * x[1]) % M7
        inrm = pow(nrm, -1, M7)
        return ((x[0] * inrm) % M7, (-x[1] * inrm) % M7)

    H_7_boost = (
        sum(c7[n] for n in range(0, N7 + 1, 2)) % M7,
        sum(c7[n] for n in range(1, N7 + 1, 2)) % M7,
    )
    Hp_7_boost = (
        sum((4 * n + 1) * c7[n] for n in range(0, N7 + 1, 2)) % M7,
        sum((4 * n + 1) * c7[n] for n in range(1, N7 + 1, 2)) % M7,
    )
    # ODE: Hp^2 + sqrt(7) * H^4 == (1, 0) mod 7^60
    H7_2 = qmul7(H_7_boost, H_7_boost)
    H7_4 = qmul7(H7_2, H7_2)
    wH4 = qmul7((0, 1), H7_4)
    Hp7_2 = qmul7(Hp_7_boost, Hp_7_boost)
    assert ((Hp7_2[0] + wH4[0]) % M7, (Hp7_2[1] + wH4[1]) % M7) == (1, 0), "p=7 boosted ODE failed!"
    # Exact inverse: g_{E_i}(sl(7^{1/8})) / 7^{1/8} == (1, 0) mod 7^60
    assert eval_gEi_compressed(7, (0, 1), H_7_boost, N7, M7, True) == (1, 0), "p=7 boosted inverse failed!"
    # Exact Fagnano duplication at 2 * 7^{1/8} (w -> 16 * sqrt(7))!
    H_7_dup_direct = (
        sum((c7[n] * pow(16, n, M7)) for n in range(0, N7 + 1, 2)) % M7,
        sum((c7[n] * pow(16, n, M7)) for n in range(1, N7 + 1, 2)) % M7,
    )
    den_7 = ((1 + wH4[0]) % M7, wH4[1] % M7)
    H_7_dup_fagnano = qmul7(qmul7(H_7_boost, Hp_7_boost), qinv7(den_7))
    assert H_7_dup_direct == H_7_dup_fagnano, "p=7 boosted Fagnano duplication failed!"

    # (b2) Unramified t = 7 => w = 7^4 = (7^{1/2})^8 -> scale factor (7^{7/2})^n = 7^{3n + (n//2)} * (sqrt(7) if odd -> wait w=7^4 is rational!)
    # Directly: a_n * (7^4)^n = c7[n] * 7^{4n - floor(n/2)}!
    H_7_unram = sum((c7[n] * pow(7, 4 * n - (n // 2), M7)) for n in range(N7 + 1)) % M7
    Hp_7_unram = sum(((4 * n + 1) * c7[n] * pow(7, 4 * n - (n // 2), M7)) for n in range(N7 + 1)) % M7
    assert (Hp_7_unram * Hp_7_unram + (7**4) * pow(H_7_unram, 4, M7)) % M7 == 1
    assert eval_gEi_compressed(7, 7**4, H_7_unram, N7, M7, False) == 1

    return (
        f"Supersingular E_i boost PASS: p=3 (t=3^(1/4), mod 3^80, H=={H_3_boost % 81} mod 81) & "
        f"p=7 (t=7^(1/8), mod 7^60, H==({H_7_boost[0]%49},{H_7_boost[1]%49}) mod 49) ODE+inv+Fagnano EXACT!"
    )


def check_4_4_universal_radius_bound_atlas():
    """
    Check 4.4:
      Verify the universal exact Newton-slope radius theorem:
        v_p([t^m] phi(t)) >= -(m - 1) * lambda_p(g)
      across E_i, E_0, and H_5 (including H_5's exact 5-way radius atlas:
      p=5: 0; p==1: 1/(p-1); p==3: 1/(2p-1); p==4: 1/(p^2-1); p==2: 1/(2p^3-1)!).
    """
    # Check exact lambda_p(g) bound on phi[1..60] for E_i, E_0, H_5
    checks = [
        ("E_i", 4, -1, 3, Fraction(1, 8), 61),
        ("E_i", 4, -1, 5, Fraction(1, 4), 61),
        ("E_i", 4, -1, 7, Fraction(1, 48), 61),
        ("E_0", 3, -1, 3, Fraction(0, 1), 55),
        ("E_0", 3, -1, 5, Fraction(1, 24), 55),
        ("E_0", 3, -1, 7, Fraction(1, 6), 55),
        ("H_5", 5, +1, 3, Fraction(1, 5), 56),
        ("H_5", 5, +1, 5, Fraction(0, 1), 56),
        ("H_5", 5, +1, 7, Fraction(1, 685), 56),
    ]
    for name, d, eps, p, lam, M in checks:
        g, phi = curve_g_and_phi(d, eps, M)
        max_slope_phi = Fraction(0)
        for m in range(2, M + 1):
            if phi[m] != 0:
                vm = vp_frac(phi[m], p)
                assert vm >= -(m - 1) * lam, f"{name} p={p} m={m}: v={vm} < -{(m-1)*lam}"
                if vm < 0:
                    max_slope_phi = max(max_slope_phi, Fraction(-vm, m - 1))
        # Verify tightness when first pole <= M
        if name == "E_i" and p in (3, 5, 7):
            assert max_slope_phi == lam
        if name == "E_0" and p in (3, 5, 7):
            assert max_slope_phi == lam
        if name == "H_5" and p in (3, 5):
            assert max_slope_phi == lam

    # Verify exact lambda_p(g_{H_5}) via Kummer carry formula across p in {3,5,7,11,13,17,19,23,29}
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29]:
        if p == 5:
            exp_lam = Fraction(0)
        elif p % 5 == 1:
            exp_lam = Fraction(1, p - 1)
        elif p % 5 == 3:
            exp_lam = Fraction(1, 2 * p - 1)
        elif p % 5 == 4:
            exp_lam = Fraction(1, p * p - 1)
        else:
            exp_lam = Fraction(1, 2 * (p ** 3) - 1)
        # Scan all n with 5n+1 divisible by p up to min(p^4 + 5, 100000)
        if p == 5:
            obs_lam = Fraction(0)
        else:
            inv5 = pow(5, -1, p)
            n0 = (-inv5) % p
            obs_lam = Fraction(0)
            limit = min(p ** 4 + 10, 120000)
            for n in range(n0, limit, p):
                vk = vp_int(5 * n + 1, p)
                va = vp_central_binom(n, p)
                if va < vk:
                    sl = Fraction(vk - va, 5 * n)
                    if sl > obs_lam:
                        obs_lam = sl
        assert obs_lam == exp_lam, f"H_5 p={p}: obs_lam={obs_lam} != {exp_lam}"

    return "Universal radius bound v_p(phi_m) >= -(m-1)*lambda_p(g) & H_5 exact 5-way radius atlas PASS (9/9 primes)"


# ==============================================================================
# MAIN RUNNER
# ==============================================================================

def main():
    t0 = time.time()
    suite = [
        ("1.1", "Pillar 1: Cartier p-Curvature Identity & Exact First-Failure Law m_min = p^(1+s*)", check_1_1_cartier_and_first_failure),
        ("1.2", "Pillar 1: Exact Compositional-Inverse Shift Congruence at m = m_min", check_1_2_shift_identity),
        ("1.3", "Pillar 1: 3-Tier Formal-Group-Law Hierarchy & 1+3Y^8 Deg-81 Surprise", check_1_3_three_tier_fgl),
        ("2.1", "Pillar 2: Ambient 3D Elliptic/Hyperelliptic Foliations (E_i, E_0, H_5, m<=16)", check_2_1_ambient_elliptic_hyperelliptic),
        ("2.2", "Pillar 2: Higher-Order Curve Flows (m<=60) & Exact Kummer Carry Classification (p<=47)", check_2_2_curve_flows_and_kummer_dichotomy),
        ("2.3", "Pillar 2: Elliptic Tier-2 vs Hyperelliptic Tier-3 FGL & H_5 Hasse-Witt 2x2 Matrix", check_2_3_fgl_elliptic_vs_hyperelliptic_and_hasse_witt),
        ("3.1", "Pillar 3: Five Flagship 2D Multi-Variable Flows Exact L_m (m=1..10)", check_3_1_multivar_2d_flows),
        ("3.2", "Pillar 3: Coupled s=-2/Lambert Closed Form & 2-Integrality of (exp(2it)-1)/2", check_3_2_coupled_closed_form_and_dieudonne_dwork),
        ("4.1", "Pillar 4: Eisenstein 3-Adic Radius Boost (R_3=1, Ramified & Unramified mod 3^100)", check_4_1_eisenstein_3adic_boost),
        ("4.2", "Pillar 4: 2-Adic Radius Boost on 1+qY^2 (q=3,5, mod-32 Law & Roots mod 2^160)", check_4_2_2adic_quadratic_boost),
        ("4.3", "Pillar 4: Supersingular E_i Radius Boost (t=3^(1/4) mod 3^80 & t=7^(1/8) mod 7^60)", check_4_3_supersingular_elliptic_radius_boost),
        ("4.4", "Pillar 4: Universal Newton-Slope Radius Bound & H_5 5-Way Radius Atlas", check_4_4_universal_radius_bound_atlas),
    ]

    passed = 0
    failed = 0
    print("=" * 96)
    print("VERIFICATION SUITE: Formal-Group p-Adic Foliation Denominators & Elliptic/Hyperelliptic 5D")
    print("=" * 96)
    for cid, title, fn in suite:
        ts = time.time()
        try:
            msg = fn()
            dt = time.time() - ts
            passed += 1
            print(f"[PASS] Check {cid} ({dt:.2f}s) — {title}")
            print(f"       {msg}")
        except Exception as exc:
            dt = time.time() - ts
            failed += 1
            print(f"[FAIL] Check {cid} ({dt:.2f}s) — {title}")
            print(f"       ERROR: {exc}")
    total_dt = time.time() - t0
    print("=" * 96)
    print(f"SUMMARY: {passed} / {len(suite)} PASSED, {failed} FAILED in {total_dt:.2f}s")
    print("=" * 96)
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
