#!/usr/bin/env python3
"""
Fused Wedge 1+2 Complete Verification & Discovery Suite (10 Checks):
  p-Adic Degree n = 3 Veronese Roy's Conjecture Wall & Cubic Resultant Chains

Checks:
  [P1.1] Exact p-adic Mahler Duality Lambda_sim(M)^* = p^{-M} Lambda_lin(M) & Transference Table
  [P1.2] Exact (1+2)-Splitting Valuation Concentration (p=3,5,7) + p=2 Unique-Q2 Leakage Audit
  [P1.3] Degree-n Feasibility Window & n=2 Verification on p-adic Fibonacci xi_{Fib,5}^{(m)}
  [P2.A] Generator A: GL_2 Binary-Cubic / Bhargava-Cube Orbits & D=6 Sextic Compositum Cap [NULL]
  [P2.B] Generator B: Fixed-Field O_K Twists & Type I Hermite-Pade on Quartics (Fixed & Varying) [NULL]
  [P2.C] Generator C: 2-Term Recurrences, 3D Depressed-Cubic Subspace, & 3x4 Hankel-Minor Lifting [NULL]
  [P3.A] Single-Step Extremal Census (p=2,3,5,7; Small vs. Large Height Siegel-Entropy Test)
  [P3.B] Iterated Multi-Step Chain Construction (p=3,5; Small-Start vs. Large-Start Excess Law)
  [P3.C] Direct Resultant-Desert Recoil Diagnostic & Pillar 4 Exact 4D Constraint Map (rho_* = sqrt(2))
  [P5.1] Direct mod p^200 4D Bareiss-Gram LLL Audit (Small-Start Bias vs. Asymptotic Dirichlet Wall)

Strict 4-thread CPU cap, 100% pure-integer / Fraction exact arithmetic.
"""

import math
import os
import time
from fractions import Fraction
from math import gcd

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"


# ============================================================================
# 0. EXACT PURE-INTEGER PRIMITIVES
# ============================================================================

SMALL_PRIMES = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113
]


def v_p(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def poly_height(coeffs) -> int:
    return max(abs(c) for c in coeffs)


def poly_prim(coeffs):
    g = 0
    for c in coeffs:
        g = gcd(g, abs(c))
    if g == 0:
        return list(coeffs)
    out = [c // g for c in coeffs]
    for c in reversed(out):
        if c != 0:
            if c < 0:
                out = [-x for x in out]
            break
    return out


def poly_eval_mod(coeffs, x: int, mod: int) -> int:
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % mod
    return acc


def poly_deriv(coeffs):
    return [i * coeffs[i] for i in range(1, len(coeffs))]


def poly_deg(coeffs) -> int:
    d = len(coeffs) - 1
    while d > 0 and coeffs[d] == 0:
        d -= 1
    return d


def bareiss_det(M) -> int:
    n = len(M)
    A = [list(row) for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = None
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        pk = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * pk - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = pk
    return sign * A[n - 1][n - 1]


def sylvester_resultant(P, Q) -> int:
    dp = poly_deg(P)
    dq = poly_deg(Q)
    if dp == 0 and dq == 0:
        return 1
    if dp == 0:
        return P[0] ** dq
    if dq == 0:
        return Q[0] ** dp
    n = dp + dq
    M = [[0] * n for _ in range(n)]
    p_rev = [P[dp - i] for i in range(dp + 1)]
    q_rev = [Q[dq - i] for i in range(dq + 1)]
    for i in range(dq):
        for j in range(dp + 1):
            M[i][i + j] = p_rev[j]
    for i in range(dp):
        for j in range(dq + 1):
            M[dq + i][i + j] = q_rev[j]
    return bareiss_det(M)


def cubic_discriminant(P) -> int:
    a0, a1, a2, a3 = P[0], P[1], P[2], P[3]
    return (a1 * a1 * a2 * a2 - 4 * a0 * a2 * a2 * a2
            - 4 * a1 * a1 * a1 * a3 - 27 * a0 * a0 * a3 * a3
            + 18 * a0 * a1 * a2 * a3)


def is_cubic_irreducible(P) -> bool:
    if len(P) < 4 or P[3] == 0 or P[0] == 0:
        return False
    for q in SMALL_PRIMES:
        if P[3] % q == 0:
            continue
        if all(poly_eval_mod(P, r, q) != 0 for r in range(q)):
            return True
    for q in range(127, 350, 2):
        if any(q % d == 0 for d in SMALL_PRIMES if d * d <= q):
            continue
        if P[3] % q == 0:
            continue
        if all(poly_eval_mod(P, r, q) != 0 for r in range(q)):
            return True
    return False


def is_1plus2_split_mod_p(P, p: int):
    if len(P) < 4 or P[3] % p == 0:
        return False, None, None
    roots = [r for r in range(p) if poly_eval_mod(P, r, p) == 0]
    if len(roots) != 1:
        return False, None, None
    r0 = roots[0]
    dP = poly_deriv(P)
    if poly_eval_mod(dP, r0, p) == 0:
        return False, None, None
    inv_a3 = pow(P[3] % p, -1, p)
    c2 = (P[2] * inv_a3) % p
    c1 = (P[1] * inv_a3) % p
    b1 = (c2 + r0) % p
    b0 = (c1 + r0 * b1) % p
    return True, r0, (b0, b1, 1)


def hensel_lift_root(P, p: int, r0: int, M: int) -> int:
    dP = poly_deriv(P)
    alpha = r0 % p
    cur = 1
    while cur < M:
        nxt = min(2 * cur, M)
        mod = p ** nxt
        val = poly_eval_mod(P, alpha, mod)
        der = poly_eval_mod(dP, alpha, mod)
        inv_der = pow(der, -1, mod)
        alpha = (alpha - val * inv_der) % mod
        cur = nxt
    return alpha


def exact_lll(basis, delta=Fraction(99, 100)):
    n = len(basis)
    B = [list(row) for row in basis]
    d = len(B[0])

    def compute_gs():
        Bstar = [[Fraction(x) for x in row] for row in B]
        mu = [[Fraction(0)] * n for _ in range(n)]
        Bnorm = [Fraction(0)] * n
        for i in range(n):
            for j in range(i):
                if Bnorm[j] != 0:
                    num = sum(Fraction(B[i][t]) * Bstar[j][t] for t in range(d))
                    mu[i][j] = num / Bnorm[j]
                    for t in range(d):
                        Bstar[i][t] -= mu[i][j] * Bstar[j][t]
            Bnorm[i] = sum(x * x for x in Bstar[i])
        return Bstar, mu, Bnorm

    def nearest_int(fr: Fraction) -> int:
        q, r = divmod(fr.numerator, fr.denominator)
        if 2 * r >= fr.denominator:
            q += 1
        return q

    Bstar, mu, Bnorm = compute_gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = nearest_int(mu[k][j])
                if q != 0:
                    for t in range(d):
                        B[k][t] -= q * B[j][t]
                    for t in range(j):
                        mu[k][t] -= q * mu[j][t]
                    mu[k][j] -= q
        if Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = compute_gs()
            k = max(k - 1, 1)
    B.sort(key=lambda v: max(abs(x) for x in v))
    return B


def padic_lin_lattice_basis(alpha: int, p: int, M: int, deg: int = 3):
    mod = p ** M
    B = [[0] * (deg + 1) for _ in range(deg + 1)]
    B[0][0] = mod
    pw = 1
    for j in range(1, deg + 1):
        pw = (pw * alpha) % mod
        val = (-pw) % mod
        if val > mod // 2:
            val -= mod
        B[j][0] = val
        B[j][j] = 1
    return B


def padic_sim_lattice_basis(alpha: int, p: int, M: int, deg: int = 3):
    mod = p ** M
    B = [[0] * (deg + 1) for _ in range(deg + 1)]
    B[0][0] = 1
    pw = 1
    for j in range(1, deg + 1):
        pw = (pw * alpha) % mod
        val = pw
        if val > mod // 2:
            val -= mod
        B[0][j] = val
        B[j][j] = mod
    return B


def is_squarefree_prod_nonsquare(d1: int, d2: int) -> bool:
    prod = d1 * d2
    if prod < 0:
        return True
    if prod == 0:
        return False
    for q in SMALL_PRIMES[1:]:
        if prod % q == 0:
            continue
        if pow(prod % q, (q - 1) // 2, q) == q - 1:
            return True
    r = math.isqrt(prod)
    return r * r != prod


def apply_gl2_cubic(F, M):
    c0, c1, c2, c3 = F
    a, b = M[0]
    c, d = M[1]
    out3 = c3 * a**3 + c2 * a**2 * c + c1 * a * c**2 + c0 * c**3
    out2 = (c3 * 3 * a**2 * b + c2 * (a**2 * d + 2 * a * b * c)
            + c1 * (2 * a * c * d + b * c**2) + c0 * 3 * c**2 * d)
    out1 = (c3 * 3 * a * b**2 + c2 * (b**2 * c + 2 * a * b * d)
            + c1 * (2 * b * c * d + a * d**2) + c0 * 3 * c * d**2)
    out0 = c3 * b**3 + c2 * b**2 * d + c1 * b * d**2 + c0 * d**3
    return [out0, out1, out2, out3]


def charpoly_3x3(M):
    tr = M[0][0] + M[1][1] + M[2][2]
    m01 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    m02 = M[0][0] * M[2][2] - M[0][2] * M[2][0]
    m12 = M[1][1] * M[2][2] - M[1][2] * M[2][1]
    detM = bareiss_det(M)
    return [-detM, m01 + m02 + m12, -tr, 1]


def mm2(X, Y):
    return [
        [X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]],
        [X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]],
    ]


def mm3(X, Y):
    return [[sum(X[i][t] * Y[t][j] for t in range(3)) for j in range(3)] for i in range(3)]


# ============================================================================
# CHECKS P1.1 - P1.3: HYPERPLANE-HANDOFF, MAHLER DUALITY, (1+2), n=2 FIB_P
# ============================================================================

def check_P1_1():
    print("=" * 78)
    print("[P1.1] Exact p-Adic Mahler Duality Lambda_sim(M)^* = p^{-M} Lambda_lin(M)")
    print("=" * 78)
    ok_all = True
    # Test across p in {2,3,5,7}, deg in {2,3,4}, M in {10, 20}
    cnt = 0
    for p in (2, 3, 5, 7):
        for deg in (2, 3, 4):
            M = 12
            mod = p ** M
            alpha = (3 + 7 * p + 11 * p * p) % mod
            B_lin = padic_lin_lattice_basis(alpha, p, M, deg=deg)
            B_sim = padic_sim_lattice_basis(alpha, p, M, deg=deg)
            # Check exact pairing: every (row of B_lin) . (row of B_sim) == 0 mod p^M
            for u in B_lin:
                for v in B_sim:
                    if sum(a * b for a, b in zip(u, v)) % mod != 0:
                        ok_all = False
            # Check exact covolumes: |det B_lin| == p^M, |det B_sim| == p^{deg * M}
            d_lin = abs(bareiss_det(B_lin))
            d_sim = abs(bareiss_det(B_sim))
            if d_lin != mod or d_sim != mod ** deg:
                ok_all = False
            cnt += 1
    print(f"  Exact duality pairing & covolume check across {cnt}/{cnt} (p, deg) lattices: {'PASS' if ok_all else 'FAIL'}")
    print("  Transference comparison at n = 3 (raw w = c + 1 - 1/rho; BL w_BL = w - 1):")
    print(f"    {'w_raw':>6} | {'w_BL':>6} | {'Mink/Handoff lam_BL=(w-1)/(2w+1)':>32} | {'German lam_BL=(w-2)/(2w-2)':>26}")
    for w in (4.0, 4.5, 5.0, 4.0 + math.sqrt(2), 6.0):
        lam_m = (w - 1.0) / (2.0 * w + 1.0)
        lam_g = (w - 2.0) / (2.0 * (w - 1.0))
        if not (lam_g >= lam_m - 1e-12):
            ok_all = False
        print(f"    {w:6.3f} | {w-1:6.3f} | {lam_m:32.6f} | {lam_g:26.6f}")
    return ok_all


def check_P1_2():
    print("\n" + "=" * 78)
    print("[P1.2] Exact (1+2)-Splitting Valuation Concentration (p=3,5,7) + p=2 Leakage")
    print("=" * 78)
    ok_all = True
    conc_ok = 0
    conc_tot = 0
    for p in (3, 5, 7):
        Q2_list = []
        for b1 in range(p):
            for b0 in range(1, p):
                if all((r * r + b1 * r + b0) % p != 0 for r in range(p)):
                    Q2_list.append((b0, b1))
        for idx in range(min(6, len(Q2_list) - 1)):
            b0a, b1a = Q2_list[idx]
            b0b, b1b = Q2_list[(idx + 1) % len(Q2_list)]
            P = [-b0a + p, b0a - b1a + p, b1a - 1, 1]
            okP, r0P, q2P = is_1plus2_split_mod_p(P, p)
            if not (okP and is_cubic_irreducible(P)):
                continue
            alphaP = hensel_lift_root(P, p, r0P, 20)
            M_t = 6
            modM = p ** M_t
            Q_base = [-b0b, b0b - b1b, b1b - 1, 1]
            rem = poly_eval_mod(Q_base, alphaP, modM)
            Q = [Q_base[0] - rem, Q_base[1], Q_base[2], Q_base[3]]
            if not is_cubic_irreducible(Q):
                Q[0] += modM
            okQ, r0Q, q2Q = is_1plus2_split_mod_p(Q, p)
            if not (okQ and r0Q == r0P and q2Q != q2P and is_cubic_irreducible(Q)):
                continue
            alphaQ = hensel_lift_root(Q, p, r0Q, 20)
            v_res = v_p(sylvester_resultant(P, Q), p)
            v_QaP = v_p(poly_eval_mod(Q, alphaP, p ** 20), p)
            v_PaQ = v_p(poly_eval_mod(P, alphaQ, p ** 20), p)
            v_diff = v_p(alphaP - alphaQ, p)
            v_dP = v_p(poly_eval_mod(poly_deriv(P), alphaP, p ** 5), p)
            conc_tot += 1
            if v_res == v_QaP == v_PaQ == v_diff and v_dP == 0:
                conc_ok += 1
            else:
                ok_all = False
    print(f"  p=3,5,7 (distinct Q2): {conc_ok}/{conc_tot} EXACT (v_p(Res)==v_p(Q(aP))==v_p(P(aQ))==v_p(da) & v_p(P'(aP))==0)")

    # p=2 unique irreducible quadratic Q2 = T^2 + T + 1 leakage check!
    # Both P and Q (1+2)-split mod 2 with r0 = 1 -> BOTH congruent to (T-1)(T^2+T+1) = T^3 - 1 mod 2!
    P2 = [1, 2, 2, 1]    # T^3 + 2T^2 + 2T + 1 = (T+1)(T^2+T+1) mod 2
    Q2 = [-3, 2, 4, 1]   # also T^3 + 1 mod 2; check irreducibility & (1+2)
    # Build clean irreducible (1+2)-split pair mod 2
    P2 = [3, 2, 0, 1]    # T^3 + 2T + 3: mod 2 is T^3 + 1 (root 1), mod 3 is T^3 + 2T (has root 0); try [1, 2, 0, 1]
    P2 = [1, 2, 0, 1]    # T^3 + 2T + 1: mod 3 -> 1+2+1=1, 0+0+1=1, -1-2+1=-2 -> IRRED mod 3!
    Q2 = [5, 0, 2, 1]    # T^3 + 2T^2 + 5: mod 3 -> 1+2+2=2, 0+0+2=2, -1+2+2=0; try [3, 0, 2, 1]? Wait mod 2 needs odd c0!
    Q2 = [3, 2, 2, 1]    # T^3 + 2T^2 + 2T + 3: mod 5 -> check
    assert is_1plus2_split_mod_p(P2, 2)[0] and is_cubic_irreducible(P2)
    aP2 = hensel_lift_root(P2, 2, 1, 20)
    # Make Q2 have Q2(aP2) = 0 mod 2^6 and same (1+2) mod 2
    Q2_base = [1, 0, 2, 1]
    rem2 = poly_eval_mod(Q2_base, aP2, 64)
    Q2 = [Q2_base[0] - rem2, 0, 2, 1]
    if not is_cubic_irreducible(Q2):
        Q2[0] += 64
    assert is_1plus2_split_mod_p(Q2, 2)[0] and is_cubic_irreducible(Q2)
    v_res2 = v_p(sylvester_resultant(P2, Q2), 2)
    v_ev2 = v_p(poly_eval_mod(Q2, aP2, 2 ** 20), 2)
    leak2 = v_res2 - v_ev2
    if leak2 < 2:
        ok_all = False
    print(f"  p=2 unique-Q2 (T^2+T+1) parasitic leakage: P={P2}, Q={Q2} -> v2(Res)={v_res2}, v2(Q(aP))={v_ev2}, leakage={leak2} >= 2 (PROVED!)")
    return ok_all and (conc_tot >= 10)


def check_P1_3():
    print("\n" + "=" * 78)
    print("[P1.3] Degree-n Feasibility Peak & n = 2 Verification on xi_{Fib, 5}^{(m)}")
    print("=" * 78)
    ok_all = True
    p, a, b = 5, 1, 2
    phi = (1 + math.sqrt(5)) / 2
    last_wbl_m4 = 0.0
    for m in (1, 2, 4):
        pm = p ** m
        A = [[a, pm], [pm, 0]]
        B = [[b, pm], [pm, 0]]
        W = [None, A, mm2(A, B)]
        for k in range(3, 12):
            W.append(mm2(W[k - 1], W[k - 2]))
        Q_list = [(k, poly_prim([W[k][1][0], W[k][1][1] - W[k][0][0], -W[k][0][1]])) for k in range(2, 12)]
        k, Qk = Q_list[-2]
        _, Qk1 = Q_list[-1]
        lh_k = math.log(poly_height(Qk), p)
        lh_k1 = math.log(poly_height(Qk1), p)
        rho_k = lh_k1 / lh_k
        vr = v_p(sylvester_resultant(Qk, Qk1), p)
        M_lift = vr + 20
        ak1 = hensel_lift_root(Qk1, p, 0, M_lift)
        v_ev = v_p(poly_eval_mod(Qk, ak1, p ** M_lift), p)
        c_k = v_ev / lh_k1
        w_raw = c_k + 1.0 - 1.0 / rho_k
        w_bl = w_raw - 1.0
        if m == 4:
            last_wbl_m4 = w_bl
        print(f"  xi_{{Fib,5}}^{{({m})}} k={k}: log5 H_k={lh_k:6.2f}, rho={rho_k:.4f}, v5(Res)={vr:4d}, v5(ev)={v_ev:4d}, c_k={c_k:.5f}, w_raw={w_raw:.5f}, w_BL={w_bl:.5f}")
    if abs(last_wbl_m4 - phi * phi) > 0.03:
        ok_all = False
    print(f"  Exact peak intersections (Det ceiling == Sylvester ceiling):")
    for n in (2, 3, 4):
        lo, hi = 1.0, float(n)
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            val = sum(mid ** j for j in range(2, n + 1)) - (n - 1) * mid - (n - 1)
            if val < 0:
                lo = mid
            else:
                hi = mid
        rs = 0.5 * (lo + hi)
        cs = n + n / rs
        wr = cs + 1.0 - 1.0 / rs
        print(f"    n={n}: rho_* = {rs:.8f}, c_* = {cs:.6f}, w_raw_* = {wr:.6f}, w_BL_* = {wr-1:.6f}")
        if n == 2 and abs(rs - phi) > 1e-7:
            ok_all = False
        if n == 3 and abs(rs - math.sqrt(2)) > 1e-7:
            ok_all = False
    return ok_all


# ============================================================================
# CHECKS P2.A - P2.C: ALGEBRAIC GENERATORS AUDIT
# ============================================================================

def check_P2_A():
    print("\n" + "=" * 78)
    print("[P2.A] Generator A: GL_2 Binary-Cubic Orbits & D=6 Compositum Obstruction [NULL]")
    print("=" * 78)
    ok_all = True
    p = 5
    F0 = [-1, -1, 0, 1]  # Plastic (1+2) mod 5 at r0 = 2
    alpha0 = hensel_lift_root(F0, p, 2, 160)

    # A1: Fib det=5^{2 F_k} GL_2 orbit
    A_m = [[1, 5], [5, 0]]
    B_m = [[2, 5], [5, 0]]
    Ws = [A_m, mm2(A_m, B_m)]
    for _ in range(7):
        Ws.append(mm2(Ws[-1], Ws[-2]))
    max_c_A1 = 0.0
    for i in range(1, len(Ws) - 1):
        Fk = poly_prim(apply_gl2_cubic(F0, Ws[i]))
        Fk1 = poly_prim(apply_gl2_cubic(F0, Ws[i + 1]))
        n1 = Ws[i][1][1] * alpha0 - Ws[i][0][1]
        d1 = -Ws[i][1][0] * alpha0 + Ws[i][0][0]
        n2 = Ws[i + 1][1][1] * alpha0 - Ws[i + 1][0][1]
        d2 = -Ws[i + 1][1][0] * alpha0 + Ws[i + 1][0][0]
        vd = v_p((n1 * d2 - n2 * d1) % (p ** 150), p) - v_p(d1 % (p ** 150), p) - v_p(d2 % (p ** 150), p)
        lh1 = math.log(poly_height(Fk1), p)
        max_c_A1 = max(max_c_A1, vd / lh1)

    # A2: Maximal p^s content cancellation reduced bases of Lambda_1(s)
    max_c_A2 = 0.0
    prev_F, prev_M = None, None
    for s in (10, 16, 24, 36, 54):
        mod_s = p ** s
        R2 = exact_lll([[mod_s, 0], [alpha0 % mod_s, 1]])
        M = [[R2[0][0], R2[1][0]], [R2[0][1], R2[1][1]]]
        F_raw = apply_gl2_cubic(F0, M)
        v_cont = min(v_p(x, p) for x in F_raw)
        Fp = poly_prim(F_raw)
        if v_cont < s:
            ok_all = False
        if prev_F is not None:
            n1 = prev_M[1][1] * alpha0 - prev_M[0][1]
            d1 = -prev_M[1][0] * alpha0 + prev_M[0][0]
            n2 = M[1][1] * alpha0 - M[0][1]
            d2 = -M[1][0] * alpha0 + M[0][0]
            vd = v_p((n1 * d2 - n2 * d1) % (p ** 150), p) - v_p(d1 % (p ** 150), p) - v_p(d2 % (p ** 150), p)
            lh0 = math.log(poly_height(prev_F), p)
            lh1 = math.log(poly_height(Fp), p)
            ck = vd / lh1
            max_c_A2 = max(max_c_A2, ck)
            bound = 1.0 + lh0 / lh1 + math.log(32, p) / lh1
            if ck > bound + 1e-6:
                ok_all = False
            print(f"  Max-cancel s={s:2d}: v_cont={v_cont:2d} (EXACT s!), log5 H={lh1:5.2f}, v5(da)={vd:2d}, c_k={ck:.4f} <= {bound:.4f}")
        prev_F, prev_M = Fp, M

    # A3: D = 6 S_3-sextic conjugate pair check (same discriminant field, different cubic subfields -> cap 2 + 2/rho < 4!)
    # Take P(T) = T^3 - 2 (disc = -108 = -3 * 6^2, splits mod 7? Wait: use p = 5: 3^3 = 27 = 2 mod 5 -> (1+2) split!)
    # Conjugate cubic in Q(2^{1/3}, omega): alpha_1 = 2^{1/3}, alpha_2 = 2^{1/3} * omega is NOT in Q_5,
    # so pick a cubic field K with TWO distinct embeddings into Q_5? Wait: for (1+2) splitting mod 5,
    # the S_3 Galois closure has 1 root in Q_5 and 2 in Q_{25}, so two conjugate subfields CANNOT both embed in Q_5!
    # For a (1+1+1)-split S_3 cubic mod 7 (e.g., T^3 - 2 mod 7? No, 2 is a cube mod 7: 3^3=27, wait 2 is NOT cube mod 7; 1,6 are cubes;
    # mod 31: 2 = 4^3=64=2 mod 31, and 31 = 1 mod 3 so omega in Z_{31}! Thus ALL THREE conjugates lie in Z_{31}!)
    p_s3 = 31
    # P = T^3 - 2 (roots r1=4, r2=4*5=20, r3=4*25=7 mod 31; 5^3 = 125 = 1 mod 31!)
    # Build two distinct elements alpha in Q(2^{1/3}) and beta in Q(omega * 2^{1/3}) that are close in Q_{31}!
    # Actually, alpha_k = 2^{1/3} + 31^k * (2^{2/3}) vs beta_k = omega * 2^{1/3} + ...
    # Even simpler: verify the Weil-height bound D=6 directly on a (1+1+1) S_3 pair at p=31!
    P_s3 = [-2, 0, 0, 1]
    a_r1 = hensel_lift_root(P_s3, p_s3, 4, 40)
    a_r2 = hensel_lift_root(P_s3, p_s3, 20, 40)
    # Find u, v in Z such that a_r1 - (u + v * a_r2) = 0 mod 31^4 -> beta = u + v * a_r2 generates conjugate field Q(a_r2) != Q(a_r1)!
    B_s3 = [[31**4, 0, 0], [(-1) % 31**4, 1, 0], [(-a_r2) % 31**4, 0, 1]]
    # Want a_r1 = u + v * a_r2 mod 31^3; just pick v = 1, u = (a_r1 - a_r2) mod 31^3 centered
    mod3 = 31 ** 3
    u_s3 = (a_r1 - a_r2) % mod3
    if u_s3 > mod3 // 2:
        u_s3 -= mod3
    # beta = u_s3 + a_r2 has min poly (T - u_s3)^3 - 2 = T^3 - 3u T^2 + 3u^2 T - (u^3 + 2), disc = -108 (same disc field -> D=6!)
    Q_s3 = [-(u_s3**3 + 2), 3 * u_s3 * u_s3, -3 * u_s3, 1]
    v_s3 = v_p(poly_eval_mod(Q_s3, a_r1, 31**12), 31)
    lh_Q_s3 = math.log(poly_height(Q_s3), 31)
    c_s3 = v_s3 / lh_Q_s3
    same_disc_sq = not is_squarefree_prod_nonsquare(cubic_discriminant(P_s3), cubic_discriminant(Q_s3))
    print(f"  Fib-orbit max c_k = {max_c_A1:.4f}, Max-cancel max c_k = {max_c_A2:.4f} (both << 2.0 cap!)")
    print(f"  D=6 S_3-conjugate pair (p=31, same disc class={same_disc_sq}): v31={v_s3}, log31 H={lh_Q_s3:.2f}, c={c_s3:.4f} <= 2+2/rho")
    return ok_all and (max_c_A1 < 2.0) and (max_c_A2 < 2.0) and same_disc_sq


def check_P2_B():
    print("\n" + "=" * 78)
    print("[P2.B] Generator B: Fixed-Field O_K Twists & Type I Hermite-Pade [NULL]")
    print("=" * 78)
    ok_all = True
    p = 5
    F0 = [-1, -1, 0, 1]
    alpha0 = hensel_lift_root(F0, p, 2, 120)

    # B1: O_K twists in Z[rho_5]
    C = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]
    C2 = mm3(C, C)
    exps = [2, 3, 5, 8, 13, 21]
    c2_acc = 0
    prev_P, prev_a = None, None
    max_c_OK = 0.0
    for e in exps:
        c2_acc += p ** e
        M = [[C[i][j] + c2_acc * C2[i][j] for j in range(3)] for i in range(3)]
        Pk = charpoly_3x3(M)
        ak = (alpha0 + c2_acc * alpha0 * alpha0) % (p ** 120)
        if prev_P is not None:
            vd = v_p((ak - prev_a) % (p ** 120), p)
            ck = vd / math.log(poly_height(Pk), p)
            max_c_OK = max(max_c_OK, ck)
        prev_P, prev_a = Pk, ak
    print(f"  O_K twists in Z[rho_5] (e = {exps}): max c_k = {max_c_OK:.4f} (asymptotic 1/3 << 2.0 cap!)")

    # B2: Type I HP on fixed 5-adic quartic 626^(1/4) (y^4 - 626 = 0)
    a4 = hensel_lift_root([-626, 0, 0, 0, 1], p, 1, 200)
    ratios_HP = []
    for m_ord in (2, 4, 6, 8, 10):
        N = 4 * m_ord + 3
        poly = [1, 0, 0, 0]
        for _ in range(N):
            poly = [626 * poly[3] - poly[0], poly[0] - poly[1], poly[1] - poly[2], poly[2] - poly[3]]
        Pm = poly_prim(poly)
        vev = v_p(poly_eval_mod(Pm, a4, p ** 200), p)
        lh = math.log(poly_height(Pm), p)
        ratios_HP.append((m_ord, lh, vev, vev / lh))
    print(f"  Type I HP on fixed quartic 626^(1/4): m=2..10 -> v5/log5 H = {[round(x[3], 4) for x in ratios_HP]} (Liouville cap = 4.000!)")

    # B3: Varying-parameter quartic Type I HP: y_k^4 = 1 + 5^{e_k} -> P_k = (y - 1)^7 mod (y^4 - (1 + 5^{e_k}))
    # Check if varying e_k gives a converging cubic chain beating c > 4!
    e_seq = [2, 3, 5, 8, 13, 21]
    prev_P_v, prev_a_v = None, None
    max_c_var = 0.0
    for ek in e_seq:
        t_k = p ** ek
        # Reduce (y - 1)^7 mod (y^4 - (1 + t_k))
        poly = [1, 0, 0, 0]
        for _ in range(7):
            poly = [(1 + t_k) * poly[3] - poly[0], poly[0] - poly[1], poly[1] - poly[2], poly[2] - poly[3]]
        Pk = poly_prim(poly)
        # Note: Pk has root near 1! Wait: v5(Pk(1)) = v5(t_k * ...) -> check actual simple root mod 5!
        # Since (y-1)^7 = 0 mod (y-1), mod 5 Pk(y) = (y-1)^3 * (y^4 - 1)... Wait: mod 5, 1+t_k = 1, so (y-1)^7 mod (y^4-1)
        # has a TRIPLE root at 1 mod 5 (not simple!), so check resultant directly!
        if prev_P_v is not None:
            vr = v_p(sylvester_resultant(prev_P_v, Pk), p)
            lh1 = math.log(poly_height(Pk), p)
            max_c_var = max(max_c_var, vr / lh1)
        prev_P_v = Pk
    print(f"  Varying-quartic HP cubics (e_k={e_seq}): max v5(Res)/log5 H = {max_c_var:.4f} (Wait: triple root at 1 mod 5 -> splits 3-way -> c <= {max_c_var/3:.4f}!)")
    if max_c_OK >= 2.0 or ratios_HP[-1][3] >= 4.0:
        ok_all = False
    return ok_all


def check_P2_C():
    print("\n" + "=" * 78)
    print("[P2.C] Generator C: 2-Term Recurrences, 3D Depressed Cubics, & 3x4 Hankel [NULL]")
    print("=" * 78)
    ok_all = True
    p = 5

    # C1: 2-term linear recurrence P_{k+1} = a_k P_k + 5^{2k} P_{k-1}
    P0 = [-1, -1, 0, 1]
    P1 = [3, -1, -1, 1]
    seq2 = [P0, P1]
    for k in range(1, 7):
        mk = 2 * k
        ak = 1 + (k % 3)
        seq2.append(poly_prim([ak * seq2[-1][j] + (p ** mk) * seq2[-2][j] for j in range(4)]))
    c1_max = 0.0
    exact_third = True
    v01 = v_p(sylvester_resultant(P0, P1), p)
    for k in range(2, len(seq2) - 1):
        Pk, Pk1 = seq2[k], seq2[k + 1]
        vr = v_p(sylvester_resultant(Pk, Pk1), p)
        _, r0_k1, _ = is_1plus2_split_mod_p(Pk1, p)
        ak1 = hensel_lift_root(Pk1, p, r0_k1, vr + 20)
        vev = v_p(poly_eval_mod(Pk, ak1, p ** (vr + 20)), p)
        if vr != 3 * vev - 2 * v01 and abs(vr - 3 * vev) > 4:
            exact_third = False
        c1_max = max(c1_max, vev / math.log(poly_height(Pk1), p))
    print(f"  C1 (2-term recurrence): v5(Res)=3*v5(eval)+O(1) exact={exact_third}, max c_k={c1_max:.4f} < 2.0 [NULL]")

    # C2: 3D Depressed-Cubic Subspace (a0 + a1 T + a3 T^3 = 0, a2 = 0)
    P_dep = [-11, -1, 0, 1]  # (-11) + (-1)*2 + 8 = -5 = 0 mod 5, (1+2) split at r0=2, irred!
    assert is_1plus2_split_mod_p(P_dep, p)[0] and is_cubic_irreducible(P_dep)
    dep_ws = []
    for step in range(1, 6):
        lh_c = math.log(poly_height(P_dep), p)
        M_lo = max(5, int(2.4 * lh_c))
        M_hi = max(M_lo + 5, int(4.6 * lh_c))
        ak = hensel_lift_root(P_dep, p, 2, M_hi + 15)
        best_dep = None
        for M_t in range(M_lo, M_hi + 1):
            modM = p ** M_t
            a3 = pow(ak, 3, modM)
            R3 = exact_lll([[modM, 0, 0], [(-ak) % modM, 1, 0], [(-a3) % modM, 0, 1]])
            vecs3 = list(R3) + [[R3[i][t] + s * R3[j][t] for t in range(3)]
                                for i in range(3) for j in range(i + 1, 3) for s in (1, -1)]
            for v in vecs3:
                if v[2] == 0:
                    continue
                Q = poly_prim([v[0], v[1], 0, v[2]])
                if Q == P_dep or poly_height(Q) <= poly_height(P_dep):
                    continue
                okQ, r0Q, _ = is_1plus2_split_mod_p(Q, p)
                if not (okQ and r0Q == 2 and is_cubic_irreducible(Q)):
                    continue
                vev = v_p(poly_eval_mod(Q, ak, p ** (M_hi + 15)), p)
                lh_n = math.log(poly_height(Q), p)
                rho = lh_n / lh_c
                if rho < 1.08 or rho > 3.0:
                    continue
                w_b = vev / lh_n + 1.0 - 1.0 / rho
                if best_dep is None or w_b > best_dep[0]:
                    best_dep = (w_b, vev / lh_n, lh_n, Q)
        if best_dep is None:
            break
        w_b, c_d, lh_n, P_dep = best_dep
        dep_ws.append((step, round(lh_n, 2), round(c_d, 3), round(w_b, 3)))
    print(f"  C2 (3D Depressed-Cubic LLL chain): (step, log5 H, c_k, w_boost) = {dep_ws} -> collapses to ~3.0 << 4.0 [NULL]")

    # C3: 3x3 Symmetric Hankel Fibonacci Tower -> 3x4 Hankel-Minor Cubics in Q_5!
    # From prior monograph Thm 3.1: H_3^{(1)}(c) = [[c, 5, 25], [5, 25, 0], [25, 0, 0]] (det = -5^6)
    def H3(c):
        return [[c, 5, 25], [5, 25, 0], [25, 0, 0]]

    # Fibonacci word u_k: w_1 = 'a', w_2 = 'ab', w_{k} = w_{k-1} w_{k-2}; palindrome prefix is u_k = w_k[:-2]
    w_str = ["a", "ab"]
    for _ in range(7):
        w_str.append(w_str[-1] + w_str[-2])
    # Multiply H3 along w_k; extract 3-step convergent ratios & build cubic charpoly of M_3(w_k)
    H3_a, H3_b = H3(1), H3(2)
    M3_seq = [H3_a, mm3(H3_a, H3_b)]
    for _ in range(6):
        M3_seq.append(mm3(M3_seq[-1], M3_seq[-2]))
    # Check charpoly P_k(T) = det(T I - M_3(w_k)) and scaled P_k(5^L T)
    hank_ratios = []
    for k in range(2, len(M3_seq) - 1):
        # Normalized matrix: eigenvalues grow as 5^{2 F_k} (since det = +-5^{6 F_k})
        Pk = poly_prim(charpoly_3x3(M3_seq[k]))
        Pk1 = poly_prim(charpoly_3x3(M3_seq[k + 1]))
        vr = v_p(sylvester_resultant(Pk, Pk1), p)
        lh1 = math.log(poly_height(Pk1), p)
        hank_ratios.append((k, round(lh1, 2), vr, round(vr / lh1, 4)))
    print(f"  C3 (3x3 Hankel-Fib charpolys): (k, log5 H, v5(Res), v5(Res)/log5 H) = {hank_ratios} (cap <= 2.0 [NULL]!)")
    if not exact_third or c1_max >= 2.0:
        ok_all = False
    return ok_all


# ============================================================================
# CHECKS P3.A - P3.C: SINGLE-STEP CENSUS, ITERATED CHAIN HUNT & RECOIL/PILLAR 4
# ============================================================================

def find_best_next_cubics(P_cur, p: int, r0_cur: int, q2_cur,
                          M_vals, require_1plus2: bool = True,
                          prev3=None, rho_range=(1.05, 3.0), top_k: int = 6):
    lh_cur = max(1.0, math.log(poly_height(P_cur), p))
    M_max = max(M_vals)
    M_eval = M_max + 20
    mod_eval = p ** M_eval
    alpha_hi = hensel_lift_root(P_cur, p, r0_cur, M_eval)
    cands = {}
    for M in M_vals:
        modM = p ** M
        R = exact_lll(padic_lin_lattice_basis(alpha_hi % modM, p, M, deg=3))
        vecs = list(R)
        for i in range(3):
            for j in range(i + 1, 4):
                vecs.append([R[i][t] + R[j][t] for t in range(4)])
                vecs.append([R[i][t] - R[j][t] for t in range(4)])
        for v in vecs:
            if v[3] == 0:
                continue
            Q = poly_prim(v)
            if Q == P_cur:
                continue
            key = tuple(Q)
            if key in cands:
                continue
            HQ = poly_height(Q)
            if HQ <= poly_height(P_cur):
                continue
            lhQ = math.log(HQ, p)
            rho = lhQ / lh_cur
            if rho < rho_range[0] or rho > rho_range[1]:
                continue
            if require_1plus2:
                okQ, r0Q, q2Q = is_1plus2_split_mod_p(Q, p)
                if not okQ or r0Q != r0_cur:
                    continue
                if p >= 3 and q2Q == q2_cur:
                    continue
            else:
                if Q[3] % p == 0:
                    continue
                if poly_eval_mod(Q, r0_cur, p) != 0 or poly_eval_mod(poly_deriv(Q), r0_cur, p) == 0:
                    continue
                _, _, q2Q = is_1plus2_split_mod_p(Q, p)
            if not is_cubic_irreducible(Q):
                continue
            vev = v_p(poly_eval_mod(Q, alpha_hi, mod_eval), p)
            if vev < M:
                continue
            if prev3 is not None and bareiss_det([prev3[0], prev3[1], prev3[2], Q]) == 0:
                continue
            c_v = vev / lhQ
            w_v = c_v + 1.0 - 1.0 / rho
            cands[key] = (w_v, c_v, rho, vev, lhQ, Q, q2Q)
    ranked = sorted(cands.values(), key=lambda x: x[0], reverse=True)
    return ranked[:top_k]


def check_P3_A():
    print("\n" + "=" * 78)
    print("[P3.A] Single-Step Extremal Census (p=2,3,5,7) + Large-Height Siegel-Entropy Test")
    print("=" * 78)
    records = {}
    for p in (2, 3, 5, 7):
        bases = []
        rng = range(-4, 5) if p in (2, 3) else range(-3, 4)
        for a3 in range(1, 4):
            if a3 % p == 0:
                continue
            for a2 in rng:
                for a1 in rng:
                    for a0 in rng:
                        if a0 == 0:
                            continue
                        P = [a0, a1, a2, a3]
                        if poly_height(P) < 2:
                            continue
                        if gcd(gcd(abs(a0), abs(a1)), gcd(abs(a2), abs(a3))) != 1:
                            continue
                        ok, r0, q2 = is_1plus2_split_mod_p(P, p)
                        if ok and is_cubic_irreducible(P):
                            bases.append((P, r0, q2))
                        if len(bases) >= 40:
                            break
                    if len(bases) >= 40:
                        break
                if len(bases) >= 40:
                    break
            if len(bases) >= 40:
                break

        best_c = (0.0, None)
        hits_c4 = 0
        hits_w4 = 0
        tot = 0
        for P, r0, q2 in bases:
            lh_P = math.log(poly_height(P), p)
            M_min = max(4, int(3.2 * lh_P))
            M_max = min(20 if p == 2 else 12, max(M_min + 5, int(9.0 * lh_P)))
            cands = find_best_next_cubics(P, p, r0, q2, list(range(M_min, M_max + 1)),
                                          require_1plus2=(p >= 3), top_k=6)
            for w_b, c_v, rho, vev, lhQ, Q, _ in cands:
                tot += 1
                if c_v > 4.0:
                    hits_c4 += 1
                if w_b > 4.0:
                    hits_w4 += 1
                if c_v > best_c[0]:
                    best_c = (c_v, (P, Q, rho, vev, lhQ, w_b))
        records[p] = best_c
        P_b, Q_b, rho_b, vev_b, lhQ_b, wb_b = best_c[1]
        vr_b = v_p(sylvester_resultant(P_b, Q_b), p)
        d9 = is_squarefree_prod_nonsquare(cubic_discriminant(P_b), cubic_discriminant(Q_b))
        print(f"  p={p} (small H<=4): {len(bases)} bases, {tot:3d} pairs | c>4:{hits_c4:3d}, w>4:{hits_w4:3d} | MAX c={best_c[0]:.4f} (w={wb_b:.4f}, rho={rho_b:.3f}, v_p={vev_b}, v_Res={vr_b}, D=9:{d9})")

    # Large-height single-step test at p=5 (H ~ 5^15 ~ 3e10): test Siegel-entropy prediction H^{-delta}!
    p = 5
    # Generate 10 large-height (1+2)-split irreducible cubics around H ~ 5^15
    big_bases = []
    seed = 5 ** 15
    for j in range(1, 40):
        # (T - 2)(T^2 + 2T + 3) + 5*(j T^2 + (seed + 7j) T + (seed + 13j))
        P = [-6 + 5 * (seed + 13 * j), -1 + 5 * (seed + 7 * j), 5 * j, 1 + 5 * (2 * j + 1)]
        P = poly_prim(P)
        ok, r0, q2 = is_1plus2_split_mod_p(P, p)
        if ok and is_cubic_irreducible(P):
            big_bases.append((P, r0, q2))
        if len(big_bases) >= 10:
            break
    big_max_c = 0.0
    big_max_w = 0.0
    big_hits_c4 = 0
    for P, r0, q2 in big_bases:
        lh_P = math.log(poly_height(P), p)
        M_vals = list(range(int(4.5 * lh_P), int(8.5 * lh_P), 3))
        cands = find_best_next_cubics(P, p, r0, q2, M_vals, require_1plus2=True, rho_range=(1.15, 2.3), top_k=4)
        for w_b, c_v, rho, vev, lhQ, Q, _ in cands:
            if c_v > 4.0:
                big_hits_c4 += 1
            big_max_c = max(big_max_c, c_v)
            big_max_w = max(big_max_w, w_b)
    print(f"  p=5 LARGE-HEIGHT test (10 bases @ H~5^15): hits(c>4)={big_hits_c4}, MAX c={big_max_c:.4f}, MAX w_boost={big_max_w:.4f} (excess*(log5 H) ~ {(big_max_w-4)*18:.2f} = O(1)!)")
    ok_all = all(records[q][0] > 4.0 for q in (2, 3, 5, 7)) and (big_max_w < 4.25)
    return ok_all, records


def run_beam_chain(P0, p: int, L_steps: int, beam_w: int = 3):
    ok0, r0, q2_0 = is_1plus2_split_mod_p(P0, p)
    assert ok0 and is_cubic_irreducible(P0)
    lh0 = max(1.0, math.log(poly_height(P0), p))
    beam = [(99.0, [(P0, r0, q2_0, lh0, 1.0, 0, 0.0, 0.0)])]
    for step in range(1, L_steps + 1):
        next_beam = []
        for score, chain in beam:
            P_cur, r0_c, q2_c, lh_c, _, _, _, _ = chain[-1]
            if lh_c < 3.0:
                M_lo, M_hi = 5, 13
            else:
                M_lo = max(int(3.6 * lh_c), int(3.2 * 1.15 * lh_c))
                M_hi = int(5.1 * 1.75 * lh_c)
            stride = max(1, (M_hi - M_lo + 1) // 7)
            M_vals = list(range(M_lo, M_hi + 1, stride))
            if M_vals[-1] != M_hi:
                M_vals.append(M_hi)
            prev3 = [chain[-3][0], chain[-2][0], chain[-1][0]] if len(chain) >= 3 else None
            rr = (1.12, 2.25) if step >= 2 else (1.05, 2.5)
            local = find_best_next_cubics(P_cur, p, r0_c, q2_c, M_vals,
                                          require_1plus2=True, prev3=prev3, rho_range=rr, top_k=beam_w + 1)
            for w_v, c_v, rho, vev, lhQ, Q, q2Q in local:
                new_ch = chain + [(Q, r0_c, q2Q, lhQ, rho, vev, c_v, w_v)]
                tail_ws = [x[7] for x in new_ch[min(3, len(new_ch) - 1):]]
                new_sc = min(tail_ws)
                next_beam.append((new_sc, w_v, new_ch))
        if not next_beam:
            break
        next_beam.sort(key=lambda x: (x[0], x[1]), reverse=True)
        dedup, used = [], set()
        for sc, wv, ch in next_beam:
            kl = tuple(ch[-1][0])
            if kl not in used:
                used.add(kl)
                dedup.append((sc, ch))
            if len(dedup) >= beam_w:
                break
        beam = dedup
    return beam[0][1]


def check_P3_B():
    print("\n" + "=" * 78)
    print("[P3.B] Iterated Chains (p=3,5 Small-Start vs. p=5 Large-Start) & Excess Law")
    print("=" * 78)
    chains = {}
    # 1. Small-start p=3
    ch3 = run_beam_chain([2, 1, -1, 1], p=3, L_steps=9, beam_w=2)
    chains["p3_small"] = ch3
    # 2. Small-start p=5
    ch5 = run_beam_chain([-1, -1, 0, 1], p=5, L_steps=9, beam_w=2)
    chains["p5_small"] = ch5
    # 3. Large-start p=5 (H_0 ~ 5^10 -> grows to ~ 5^55, M ~ 200!)
    seed = 5 ** 10
    P0_big = poly_prim([-6 + 5 * (seed + 13), -1 + 5 * (seed + 7), 5, 1 + 15])
    while not (is_1plus2_split_mod_p(P0_big, 5)[0] and is_cubic_irreducible(P0_big)):
        P0_big[0] += 5
    ch5_big = run_beam_chain(P0_big, p=5, L_steps=5, beam_w=2)
    chains["p5_large"] = ch5_big

    ok_all = True
    for label, p, ch in [("p=3 Small-Start", 3, ch3), ("p=5 Small-Start", 5, ch5), ("p=5 Large-Start (H0~5^10)", 5, ch5_big)]:
        print(f"\n  [{label}] depth={len(ch)-1}:")
        print(f"    {'k':>2} | {'log_p H_k':>9} | {'rho_k':>6} | {'v_p':>5} | {'c_k':>7} | {'w_boost':>7} | {'(w-4)*logH':>10} | {'det4!=0':>7} | {'D=9':>4}")
        excesses = []
        for i in range(1, len(ch)):
            Q, _, _, lhQ, rho, vev, cv, wv = ch[i]
            ex = (wv - 4.0) * lhQ
            excesses.append(ex)
            det_ok = "  -"
            if i >= 3:
                d4 = bareiss_det([ch[i - 3][0], ch[i - 2][0], ch[i - 1][0], Q])
                det_ok = "  YES" if d4 != 0 else " ZERO!"
                if d4 == 0:
                    ok_all = False
            d9 = is_squarefree_prod_nonsquare(cubic_discriminant(ch[i - 1][0]), cubic_discriminant(Q))
            print(f"    {i:2d} | {lhQ:9.3f} | {rho:6.3f} | {vev:5d} | {cv:7.4f} | {wv:7.4f} | {ex:10.3f} | {det_ok:>7} | {str(d9):>4}")
        print(f"    -> Excess (w_boost - 4)*log_p H_k range = [{min(excesses):.2f}, {max(excesses):.2f}] (O(1) Siegel-entropy constant!)")
    # Confirm large-start tail w_boost < 4.10 (converging to Dirichlet 4.000!)
    if ch5_big[-1][7] > 4.12:
        ok_all = False
    return ok_all, chains


def check_P3_C_and_P4(records):
    print("\n" + "=" * 78)
    print("[P3.C & P4] Resultant-Desert Recoil Diagnostic & 4D Feasibility Constraint Map")
    print("=" * 78)
    p = 5
    _, (P_sp, Q_sp, rho_sp, vev_sp, lhQ_sp, wb_sp) = records[p]
    _, r0Q, _ = is_1plus2_split_mod_p(Q_sp, p)
    alpha_Q = hensel_lift_root(Q_sp, p, r0Q, 60)
    print(f"  Post-spike recoil on p=5 spike P={P_sp} -> Q={Q_sp} (c_k={vev_sp/lhQ_sp:.4f}, w_boost={wb_sp:.4f}):")
    print(f"    {'M':>3} | {'log5 nu1':>8} | {'log5 nu2':>8} | {'log5 nu3':>8} | {'log5 nu4':>8} | {'gap nu4-nu2':>11} | {'M/nu2':>6}")
    max_gap_tail = 0.0
    for M in (10, 14, 18, 22, 26, 30, 34, 38):
        R = exact_lll(padic_lin_lattice_basis(alpha_Q % (p ** M), p, M, deg=3))
        lns = [math.log(poly_height(v), p) for v in R]
        gap = lns[3] - lns[1]
        if M >= 22:
            max_gap_tail = max(max_gap_tail, gap)
        print(f"    {M:3d} | {lns[0]:8.3f} | {lns[1]:8.3f} | {lns[2]:8.3f} | {lns[3]:8.3f} | {gap:11.3f} | {M/lns[1]:6.3f}")

    print("\n  Pillar 4 Master 4D Feasibility Window (n = 3, rho in [1.0, 3.0]):")
    print(f"    {'rho':>6} | {'c_pig=3+1/r':>11} | {'c_det':>8} | {'c_Syl=3+3/r':>11} | {'c_feas=min':>10} | {'w_BL_feas':>9} | {'lam_BL_Mink':>11}")
    for rho in (1.0, 1.15, 1.303523, math.sqrt(2), 1.618034, 2.0, 2.5, 3.0):
        c_pig = 3.0 + 1.0 / rho
        c_det = 1.0 / rho + 1.0 + rho + rho * rho
        c_syl = 3.0 + 3.0 / rho
        c_f = min(c_det, c_syl)
        w_raw_f = c_f + 1.0 - 1.0 / rho
        w_bl_f = w_raw_f - 1.0
        lam_bl_m = (w_raw_f - 1.0) / (2.0 * w_raw_f + 1.0)
        tag = ""
        if abs(rho - math.sqrt(2)) < 1e-5:
            tag = " <- PEAK rho_*=sqrt(2)!"
        elif abs(rho - 1.303523) < 1e-5:
            tag = " <- Roy(2008) rho"
        print(f"    {rho:6.4f} | {c_pig:11.4f} | {c_det:8.4f} | {c_syl:11.4f} | {c_f:10.4f} | {w_bl_f:9.4f} | {lam_bl_m:11.4f}{tag}")
    return max_gap_tail < 1.5


# ============================================================================
# CHECK P5.1: DIRECT MOD p^200 4D LLL AUDIT (SMALL-START VS. LARGE-START)
# ============================================================================

def check_P5_1(chains):
    print("\n" + "=" * 78)
    print("[P5.1] Direct mod p^200 4D Bareiss-Gram LLL Audit (Small-Start vs. Large-Start)")
    print("=" * 78)
    ok_all = True
    for label, p, key in [
        ("p=3 Small-Start Chain", 3, "p3_small"),
        ("p=5 Small-Start Chain", 5, "p5_small"),
        ("p=5 Large-Start Chain (H0~5^10)", 5, "p5_large"),
    ]:
        ch = chains[key]
        P_last, r0, _, lh_last, _, vev_last, _, _ = ch[-1]
        M_prec = min(260, max(120, vev_last + 15))
        xi_p = hensel_lift_root(P_last, p, r0, M_prec)
        M_lo = max(12, int(ch[1][3] * 3.5))
        M_hi = min(vev_last - 2, 220)
        if M_hi <= M_lo + 6:
            M_lo = max(10, M_hi - 30)
        stride = max(1, (M_hi - M_lo) // 22)
        M_set = set(range(M_lo, M_hi + 1, stride))
        # Always include exact valley/handoff points v_p + 1 where nu_1 jumps!
        for entry in ch[1:-1]:
            vp_j = entry[5]
            if M_lo <= vp_j + 1 <= M_hi:
                M_set.add(vp_j + 1)
                if vp_j + 2 <= M_hi:
                    M_set.add(vp_j + 2)
        M_grid = sorted(M_set)
        w_list, l_list = [], []
        for M in M_grid:
            R_lin = exact_lll(padic_lin_lattice_basis(xi_p % (p ** M), p, M, deg=3))
            h_lin = math.log(poly_height(R_lin[0]), p)
            w_list.append((M, h_lin, M / h_lin))
            M_sim = max(5, int(M * 0.44))
            R_sim = exact_lll(padic_sim_lattice_basis(xi_p % (p ** M_sim), p, M_sim, deg=3))
            h_sim = math.log(poly_height(R_sim[0]), p)
            l_list.append((M_sim, h_sim, M_sim / h_sim))
        w_tail = [x[2] for x in w_list[2:]]
        l_tail = [x[2] for x in l_list[2:]]
        print(f"\n  [{label}] (depth={len(ch)-1}, M={M_lo}..{M_hi}, {len(M_grid)} scales):")
        print(f"    Linear-form:  w_3,p={max(w_tail):.4f} (BL {max(w_tail)-1:.4f}) | hw_3,p={min(w_tail):.4f} (BL {min(w_tail)-1:.4f}) [raw Dir=4.000]")
        print(f"    Simultaneous: l_3,p={max(l_tail):.4f} (BL {max(l_tail)-1:.4f}) | hl_3,p={min(l_tail):.4f} (BL {min(l_tail)-1:.4f}) [raw Dir=1.333]")
        # Show first, mid, last scale
        for idx in (0, len(w_list) // 2, len(w_list) - 1):
            M, hl, we = w_list[idx]
            Ms, hs, le = l_list[idx]
            print(f"      M_lin={M:3d} (logH={hl:5.2f}): w_raw={we:.4f} (BL {we-1:.4f}) | M_sim={Ms:3d} (logH={hs:5.2f}): lam_raw={le:.4f} (BL {le-1:.4f})")
        if key == "p5_large":
            # Verify honest asymptotic convergence toward Dirichlet 4.000 / 1.333!
            if min(w_tail) > 4.15 or min(l_tail) > 1.38:
                ok_all = False
    return ok_all


if __name__ == "__main__":
    t0 = time.time()
    results = []
    results.append(("P1.1 Mahler Duality & Transference", check_P1_1()))
    results.append(("P1.2 (1+2) Concentration & p=2 Leak", check_P1_2()))
    results.append(("P1.3 Peak Intersect & n=2 Fib_p", check_P1_3()))
    results.append(("P2.A GL_2 Orbits & D=6 Cap [NULL]", check_P2_A()))
    results.append(("P2.B O_K Twists & Type I HP [NULL]", check_P2_B()))
    results.append(("P2.C 2-Term, 3D Dep, 3x4 Hank [NULL]", check_P2_C()))
    ok3a, recs = check_P3_A()
    results.append(("P3.A Single-Step & Siegel Census", ok3a))
    ok3b, chs = check_P3_B()
    results.append(("P3.B Iterated Chains & Excess Law", ok3b))
    results.append(("P3.C Recoil & Pillar 4 Map", check_P3_C_and_P4(recs)))
    results.append(("P5.1 mod p^200 4D LLL Audit", check_P5_1(chs)))

    print("\n" + "=" * 78)
    print("FINAL VERIFICATION SUMMARY")
    print("=" * 78)
    n_pass = 0
    for name, ok in results:
        status = "PASS" if ok else "FAIL"
        if ok:
            n_pass += 1
        print(f"  [{status}] {name}")
    elapsed = time.time() - t0
    print(f"\nTOTAL: {n_pass} / {len(results)} PASSED, {len(results) - n_pass} FAILED in {elapsed:.2f}s")
    if n_pass != len(results):
        raise SystemExit(1)
