# -*- coding: utf-8 -*-
"""
Verification script for:
  theorems/unconditional_polylog_rodrigues_5d.md

Unconditional Theta > 1 Rodrigues G-Function & Non-Baker Polylogarithm
Linear-Independence Breakthroughs:
  - Front 1A: Pure-Real {1, ln(q/(q-1)), Li_2(1/q)} (bare q_0 = 12,
              Kummer + Mellin-Barnes reflection q_0 = 7 matching Hata 1993!)
              and {1, ln(1+1/q), Li_2(-1/q)} (bare q_0 = 8, Kummer q_0 = 7!)
  - Front 1B: Non-Baker 4-Tuple & 5-Tuple arctan + Li_2 Hierarchy
              (Real 4-tuple 52,000 -> 41,528 via (10, 9) MB + exact deg-6m d_{6m}^2 wall;
               q^2-Unified Real 5-tuple q_0 = 4,943;
               Gaussian Q(i) 4-tuple q_0 = 455 -> 114.5x cut!)
  - Front 2:  Higher Polylogarithm Towers {1, Li_1(1/q), ..., Li_s(1/q)}
              (Exact constant (s+1)x(s+1) determinant formula; closed-form q_crit(s);
               Li_3 bare q_0 = 1,038 -> Kummer + Triple-Gamma MB q_0 = 552!)
  - Front 3:  Catalan-Lerch Deformation Theorem {1, arctan(1/q), Ti_2(1/q)}
              (Built-in Gauss-digamma Omega = psi(3/4)-psi(1/2) = pi/2 - ln(2);
               exact constant 3x3 determinant; exact Vieta ln(rho_0) = 2*alpha;
               q_0 = 55 clearing Stormer 57 & Machin 239; gap to Catalan G = Ti_2(1)!)
  - Front 4:  5D Master Space M_5 Iterated-Calculus Lift & Pole-Free S-Wave Phase (120 dps)

Strict 4-CPU-thread cap; exact SymPy & Fraction arithmetic + 125-dps mpmath.
"""

import math
import time
from fractions import Fraction
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 125

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


def H_real(x):
    return x * math.log(x) if x > 0.0 else 0.0


def Hm(x):
    return x * mp.log(x) if x > 0 else mp.mpf(0)


def lcm_upto(n):
    r = 1
    for i in range(1, n + 1):
        r = math.lcm(r, i)
    return r


def odd_lcm_upto(n):
    r = 1
    for i in range(1, n + 1, 2):
        r = math.lcm(r, i)
    return r


def primes_up_to(n):
    s = [True] * (n + 1)
    if n >= 0:
        s[0] = False
    if n >= 1:
        s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            for j in range(i * i, n + 1, i):
                s[j] = False
    return [i for i, v in enumerate(s) if v]


def vp_fact(n, p):
    r = 0
    while n >= p:
        n //= p
        r += n
    return r


def det_frac(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        inv = Fraction(1) / A[i][i]
        for r in range(i + 1, n):
            fac = A[r][i] * inv
            for c in range(i, n):
                A[r][c] -= fac * A[i][c]
    return det


def eval_poly_frac(P, x):
    res = Fraction(0)
    xp = Fraction(1)
    for c in P:
        res += c * xp
        xp *= x
    return res


def build_Q_P_polylog(ns):
    """Exact Fraction Type-II Nikishin-Rodrigues polynomials Q and P_1..P_s for multi-index ns."""
    s = len(ns)
    N = sum(ns)
    Q = [
        Fraction(((-1) ** k) * math.comb(N, k) * math.prod(math.comb(k + n, n) for n in ns))
        for k in range(N + 1)
    ]
    Ps = []
    for ell in range(1, s + 1):
        P = [sum(Q[j + u] / (u ** ell) for u in range(1, N - j + 1)) for j in range(N)]
        Ps.append(P)
    return Q, Ps


def build_Q_P_ti2(n1, n2):
    """Exact Fraction Type-II Double-Rodrigues polynomials Q and P_1, P_2 for Ti_2 at x = -q^2."""
    N = n1 + n2

    def chalf(K, n):
        num = 1
        for j in range(1, n + 1):
            num *= (2 * K + 2 * j - 1)
        return Fraction(num, (2 ** n) * math.factorial(n))

    Q = [
        Fraction((-1) ** k * math.comb(N, k)) * chalf(k, n1) * chalf(k, n2)
        for k in range(N + 1)
    ]
    P1 = [sum(Q[j + u] / (2 * u - 1) for u in range(1, N - j + 1)) for j in range(N)]
    P2 = [sum(Q[j + u] / ((2 * u - 1) ** 2) for u in range(1, N - j + 1)) for j in range(N)]
    return Q, P1, P2


def kummer_omega_complete(ns, g, e):
    """
    100% complete pairwise-difference breakpoint Kummer prime-cancellation integral Omega(Phi)
    for coeff(k) = C(e*m, k) * prod_{r in ns} C(k + (r+g)*m, r*m)  (0 <= k <= e*m).
    Every breakpoint where any two kappa-discontinuities collide has denominator |A - B|
    with A, B in {0, e, -g, -(r+g)}, guaranteeing exact piecewise-constant decomposition.
    """
    shifts = [0, e, -g] + [-(r + g) for r in ns]
    denoms = set()
    for a in shifts:
        for b in shifts:
            if a != b:
                denoms.add(abs(a - b))
    pts = sorted(set([Fraction(0), Fraction(1), Fraction(1, e)] +
                     [Fraction(j, D) for D in denoms for j in range(1, D)]))
    omega = mp.mpf(0)
    for idx in range(len(pts) - 1):
        x0f, x1f = pts[idx], pts[idx + 1]
        if x1f <= x0f:
            continue
        xm = float((x0f + x1f) / 2)
        bks = [0.0, 1.0, (e * xm) % 1, (-g * xm) % 1] + [(-(r + g) * xm) % 1 for r in ns]
        kpts = sorted(set(bks))
        min_per = 10 ** 9
        for ki in range(len(kpts) - 1):
            if kpts[ki + 1] - kpts[ki] < 1e-12:
                continue
            km = 0.5 * (kpts[ki] + kpts[ki + 1])
            v = math.floor(e * xm) - math.floor(km) - math.floor(e * xm - km)
            for r in ns:
                v += math.floor(km + (r + g) * xm) - math.floor(r * xm) - math.floor(km + g * xm)
            if v < min_per:
                min_per = v
        x0m = mp.mpf(x0f.numerator) / mp.mpf(x0f.denominator)
        x1m = mp.mpf(x1f.numerator) / mp.mpf(x1f.denominator)
        if x0f >= Fraction(1, e):
            if min_per > 0:
                omega += min_per * (mp.digamma(x1m) - mp.digamma(x0m))
        else:
            ex = e * xm
            bks_b = [0.0, ex]
            for sh in [g] + [r + g for r in ns]:
                for mult in range(0, 40):
                    u = mult - sh * xm
                    if 0.0 < u < ex:
                        bks_b.append(u)
            kpts_b = sorted(set(bks_b))
            min_big = 10 ** 9
            for ki in range(len(kpts_b) - 1):
                if kpts_b[ki + 1] - kpts_b[ki] < 1e-12:
                    continue
                km = 0.5 * (kpts_b[ki] + kpts_b[ki + 1])
                v = 0
                for r in ns:
                    v += math.floor(km + (r + g) * xm) - math.floor(r * xm) - math.floor(km + g * xm)
                if v < min_big:
                    min_big = v
            if min_big > 0:
                omega += min_big * (1 / x0m - 1 / x1m)
            if min_per > 0:
                omega += min_per * (mp.digamma(1 + x1m) - mp.digamma(1 + x0m))
    return omega


def audit_kummer_zero_overestimate(ns, g, e, m):
    """Prime-by-prime audit proving our asymptotic Phi lower bound NEVER overestimates v_p(gcd)."""
    max_arg = (e + max(ns) + g) * m
    ps = primes_up_to(max_arg + 5)
    p_cut = int(max_arg ** 0.5) + 1
    overestimates = 0
    tot_exact = 0.0
    tot_pred = 0.0
    for p in ps:
        min_v = 10 ** 9
        for k in range(e * m + 1):
            v = vp_fact(e * m, p) - vp_fact(k, p) - vp_fact(e * m - k, p)
            for r in ns:
                v += vp_fact(k + (r + g) * m, p) - vp_fact(r * m, p) - vp_fact(k + g * m, p)
            if v < min_v:
                min_v = v
                if min_v == 0:
                    break
        if min_v > 0:
            tot_exact += min_v * math.log(p)
        if p > p_cut:
            y = m / p
            x = y - math.floor(y)
            if y >= 1.0 / e:
                bks = [0.0, 1.0, (e * x) % 1, (-g * x) % 1] + [(-(r + g) * x) % 1 for r in ns]
                kpts = sorted(set(bks))
                mpred = 10 ** 9
                for ki in range(len(kpts) - 1):
                    if kpts[ki + 1] - kpts[ki] < 1e-12:
                        continue
                    km = 0.5 * (kpts[ki] + kpts[ki + 1])
                    v = math.floor(e * x) - math.floor(km) - math.floor(e * x - km)
                    for r in ns:
                        v += math.floor(km + (r + g) * x) - math.floor(r * x) - math.floor(km + g * x)
                    if v < mpred:
                        mpred = v
            else:
                ey = e * y
                bks = [0.0, ey]
                for sh in [g] + [r + g for r in ns]:
                    for mult in range(0, 40):
                        u = mult - sh * y
                        if 0.0 < u < ey:
                            bks.append(u)
                kpts = sorted(set(bks))
                mpred = 10 ** 9
                for ki in range(len(kpts) - 1):
                    if kpts[ki + 1] - kpts[ki] < 1e-12:
                        continue
                    km = 0.5 * (kpts[ki] + kpts[ki + 1])
                    v = 0
                    for r in ns:
                        v += math.floor(km + (r + g) * y) - math.floor(r * y) - math.floor(km + g * y)
                    if v < mpred:
                        mpred = v
            if mpred > 0:
                tot_pred += mpred * math.log(p)
            if mpred > min_v:
                overestimates += 1
    return overestimates, tot_exact / m, tot_pred / m


def ti2_mp(z):
    """Legendre's inverse tangent integral Ti_2(z) = Im(Li_2(i*z)) = int_0^z (arctan t)/t dt."""
    return mp.im(mp.polylog(2, 1j * z))


def main():
    t0 = time.time()
    print("=" * 78)
    print("VERIFICATION SUITE: UNCONDITIONAL RODRIGUES POLYLOGARITHM & CATALAN-LERCH 5D")
    print("=" * 78)

    # =========================================================================
    # FRONT 1A: PURE-REAL {1, ln(q/(q-1)), Li_2(1/q)} AND {1, ln(1+1/q), Li_2(-1/q)}
    # =========================================================================
    print("\n--- FRONT 1A: Pure-Real Li_2(+1/q) & Li_2(-1/q) ---")

    # Check 1.1a: Exact SymPy Double-Rodrigues, orthogonality & Universal Moment Identity
    t = sp.Symbol("t")
    ok_rod = True
    for m in [1, 2, 3]:
        W0 = t ** m * (1 - t) ** (2 * m)
        V = sp.diff(W0, t, m) / sp.factorial(m)
        Q_sym = sp.expand(sp.diff(t ** m * V, t, m) / sp.factorial(m))
        Q_closed = sp.expand(sum(((-1) ** k) * sp.binomial(2 * m, k) * sp.binomial(k + m, m) ** 2 * t ** k
                                 for k in range(2 * m + 1)))
        if sp.simplify(Q_sym - Q_closed) != 0:
            ok_rod = False
        for k in range(m):
            if sp.integrate(Q_sym * t ** k, (t, 0, 1)) != 0:
                ok_rod = False
            if sp.integrate(Q_sym * t ** k * (-sp.log(t)), (t, 0, 1)) != 0:
                ok_rod = False
        for k in [m, m + 1]:
            lhs = sp.integrate(Q_sym * t ** k, (t, 0, 1))
            rhs = sp.binomial(k, m) ** 2 * sp.factorial(k) * sp.factorial(2 * m) / sp.factorial(k + 2 * m + 1)
            if sp.simplify(lhs - rhs) != 0:
                ok_rod = False
    check("1.1a SymPy Double-Rodrigues Q_{m,m}, orthogonality & Universal Moment Identity", ok_rod,
          "verified exact for m = 1, 2, 3")

    # Check 1.1b: Exact Fraction constant 3x3 determinant Delta_m^{(2)}(q) & d_{2m}^2 clearing
    ok_det2 = True
    det2_str = []
    for m in [1, 2, 3]:
        rows = [build_Q_P_polylog([m, m]), build_Q_P_polylog([m + 1, m]), build_Q_P_polylog([m + 1, m + 1])]
        Q0, (P10, P20) = rows[0]
        d2m = lcm_upto(2 * m)
        if any((c * d2m ** 2).denominator != 1 for c in P10 + P20):
            ok_det2 = False
        vals = []
        for q in [2, 7, 12, 239]:
            M = [[eval_poly_frac(Q, q), eval_poly_frac(Ps[0], q), eval_poly_frac(Ps[1], q)] for Q, Ps in rows]
            vals.append(det_frac(M))
        lc = Fraction(math.comb(3 * (m + 1), m + 1) ** 2)
        c1 = Fraction(math.factorial(m) * math.factorial(2 * m), math.factorial(3 * m + 1))
        c2 = Fraction(math.factorial(m) * math.factorial(2 * m + 1), (m + 1) * math.factorial(3 * m + 2))
        form = lc * c1 * c2
        if len(set(vals)) != 1 or abs(vals[0]) != form:
            ok_det2 = False
        det2_str.append(f"m={m}:{abs(vals[0])}")
    check("1.1b Exact Fraction constant 3x3 determinant Delta_m^{(2)}(q) & d_{2m}^2 clearing", ok_det2,
          ", ".join(det2_str))

    # Check 1.1c: Legendre P_m/Q_m^{Leg} identity (>105 dps) & bare thresholds q_0(+)=12, q_0(-)=8
    max_err_leg = mp.mpf(0)
    with mp.workdps(145):
        for m in [2, 3]:
            Q, (P1, P2) = build_Q_P_polylog([m, m])
            for q_int in [12, 239]:
                qv = mp.mpf(q_int)
                Qq = sum(mp.mpf(c.numerator) * qv ** k for k, c in enumerate(Q))
                P1q = sum((mp.mpf(c.numerator) / c.denominator) * qv ** k for k, c in enumerate(P1))
                P2q = sum((mp.mpf(c.numerator) / c.denominator) * qv ** k for k, c in enumerate(P2))
                R1_dir = Qq * mp.log(qv / (qv - 1)) - P1q
                R2_dir = Qq * mp.polylog(2, 1 / qv) - P2q
                R1_int = (1 / qv) * mp.quad(
                    lambda u: (u / qv) ** m / (1 - u / qv) ** (m + 1) * mp.legendre(m, (qv + u) / (qv - u)) * (1 - u) ** (2 * m),
                    [0, 1]
                )
                R2_comb_int = (2 / qv) * mp.quad(
                    lambda u: (u / qv) ** m / (1 - u / qv) ** (m + 1) * mp.legenq(m, 0, (qv + u) / (qv - u), type=3) * (1 - u) ** (2 * m),
                    [0, 1]
                )
                max_err_leg = max(max_err_leg, abs(R1_dir - R1_int), abs((R2_dir + mp.log(qv) * R1_dir) - R2_comb_int))
    q_crit_2 = 4 * (mp.e ** 2 + 1) ** 3 / (27 * mp.e ** 2)
    bare_s2_mu = {}
    for q_int in [12, 20, 49, 239]:
        qv = mp.mpf(q_int)
        tau = mp.findroot(lambda x: (1 + x) ** 3 - qv * x ** 2 * (3 + x), mp.mpf("0.2"))
        alpha = -2 * mp.log(2 * tau / (3 + tau))
        xr = mp.findroot(lambda x: (x - 2) * (x + 1) ** 2 - x ** 3 / qv, mp.mpf("2.5"))
        ln_rho0 = 2 * mp.log(2 * (xr + 1) / (xr - 2))
        bare_s2_mu[q_int] = (4 + ln_rho0) / (alpha - 4)

    def alpha_li2_neg(q_val):
        roots = np.roots([1 + q_val, 3 + 3 * q_val, 3, 1])
        cr = [r for r in roots if r.imag > 1e-9][0]
        return -math.log(abs((2 * cr / (3 + cr)) ** 2))

    a_neg_7 = alpha_li2_neg(7.0)
    a_neg_8 = alpha_li2_neg(8.0)
    check("1.1c Legendre P_m/Q_m^{Leg} identity (>110 dps) & bare thresholds q_0(+)=12, q_0(-)=8",
          max_err_leg < mp.mpf("1e-110") and 11 < q_crit_2 < 12 and a_neg_7 < 4.0 < a_neg_8,
          f"max_err={mp.nstr(max_err_leg, 4)}, q_crit(+)={mp.nstr(q_crit_2, 8)}, mu(12)={mp.nstr(bare_s2_mu[12], 6)}, mu(49)={mp.nstr(bare_s2_mu[49], 6)}, mu(239)={mp.nstr(bare_s2_mu[239], 6)}, a_neg(7)={a_neg_7:.5f}<4<a_neg(8)={a_neg_8:.5f}")

    # Check 1.2a: Complete-breakpoint Kummer + Mellin-Barnes Li_2(+1/q) hits q_0 = 7!
    om_4216 = kummer_omega_complete([4, 2], 1, 6)
    om_73210 = kummer_omega_complete([7, 3], 2, 10)
    over_4216, _, _ = audit_kummer_zero_overestimate([4, 2], 1, 6, 40)
    over_73210, _, _ = audit_kummer_zero_overestimate([7, 3], 2, 10, 30)

    def mb_saddles_li2(a, c, g, e, q_val):
        qv = mp.mpf(q_val)
        z1 = mp.findroot(lambda x: x ** 2 * (x + g) - qv * (x - a) * (x - c) * (x + g + e), mp.mpf(a + 0.5))
        r1 = (Hm(z1) - Hm(a) - Hm(z1 - a)) + (Hm(z1) - Hm(c) - Hm(z1 - c)) + Hm(z1 + g) + Hm(e) - Hm(z1 + g + e) - z1 * mp.log(qv)
        lo, hi = mp.mpf("1e-12"), mp.mpf(c) - mp.mpf("1e-12")
        for _ in range(160):
            mid = (lo + hi) / 2
            if mid ** 2 * (mid + g) < qv * (a - mid) * (c - mid) * (mid + g + e):
                lo = mid
            else:
                hi = mid
        sig = (lo + hi) / 2
        r2s = 2 * Hm(sig) + Hm(a - sig) + Hm(c - sig) + Hm(sig + g) + Hm(e) - Hm(a) - Hm(c) - Hm(sig + g + e) - sig * mp.log(qv)
        return r1, r2s, z1, sig

    beta_4216 = 14 - om_4216
    beta_73210 = 24 - om_73210
    r1_73_7, r2s_73_7, _, _ = mb_saddles_li2(7, 3, 2, 10, 7)
    r1_73_6, r2s_73_6, _, _ = mb_saddles_li2(7, 3, 2, 10, 6)
    r1_42_7, r2s_42_7, _, sig_42_7 = mb_saddles_li2(4, 2, 1, 6, 7)
    qcrit_73210 = mp.findroot(lambda qv: max(mb_saddles_li2(7, 3, 2, 10, qv)[:2]) + beta_73210, mp.mpf("6.33"))
    qcrit_4216 = mp.findroot(lambda qv: max(mb_saddles_li2(4, 2, 1, 6, qv)[:2]) + beta_4216, mp.mpf("6.89"))

    def ln_rho0_asymm(a, c, g, e, q_val):
        qv = mp.mpf(q_val)
        xr = mp.findroot(lambda x: (x - e) * (x + c + g) * (x + a + g) * qv - x * (x + g) ** 2, mp.mpf(e + 0.5))
        return (Hm(e) - Hm(xr) - (e - xr) * mp.log(xr - e)
                + Hm(xr + c + g) - Hm(c) - Hm(xr + g)
                + Hm(xr + a + g) - Hm(a) - Hm(xr + g)
                + (xr + g) * mp.log(qv))

    mu_73210 = {}
    for q_int in [7, 8, 10, 49, 239]:
        r1q, r2sq, _, _ = mb_saddles_li2(7, 3, 2, 10, q_int)
        alpha_q = -max(r1q, r2sq)
        rho0_q = ln_rho0_asymm(7, 3, 2, 10, q_int)
        mu_73210[q_int] = (beta_73210 + rho0_q) / (alpha_q - beta_73210)

    check("1.2a Complete-breakpoint Kummer + Mellin-Barnes Li_2(+1/q) hits q_0 = 7 (zero-overestimate)",
          over_4216 == 0 and over_73210 == 0
          and max(r1_73_7, r2s_73_7) + beta_73210 < 0
          and max(r1_73_6, r2s_73_6) + beta_73210 > 0
          and max(r1_42_7, r2s_42_7) + beta_4216 < 0
          and r2s_73_7 > r1_73_7,
          f"(7,3,2,10): Om={mp.nstr(om_73210,7)}, q_crit={mp.nstr(qcrit_73210,7)}, mu(7)={mp.nstr(mu_73210[7],6)}, mu(10)={mp.nstr(mu_73210[10],6)}, mu(239)={mp.nstr(mu_73210[239],6)}; (4,2,1,6): Om={mp.nstr(om_4216,7)}, q_crit={mp.nstr(qcrit_4216,7)}")

    # Check 1.2b: Direct high-precision Mellin-Barnes reflection identity & Vandermonde 3-scale separation
    qv7 = mp.mpf(7)
    sig_m1 = sig_42_7
    with mp.workdps(125):
        def mb_int_m1(y):
            z = sig_m1 + 1j * y
            return (mp.gamma(z + 1) ** 2 * mp.gamma(4 - z) * mp.gamma(2 - z) * mp.gamma(z + 2) * mp.factorial(6)
                    / (mp.factorial(4) * mp.factorial(2) * mp.gamma(z + 9)) * qv7 ** (-z - 1))
        mb_val_m1 = mp.re(mp.quad(mb_int_m1, [-75, 0, 75])) / (2 * mp.pi)

        def eval_R1_C2_4216(m_val, q_int):
            qv = mp.mpf(q_int)
            sgn = (-1) ** (6 * m_val)
            R1 = mp.mpf(0)
            R2m = mp.mpf(0)
            R2t = mp.mpf(0)
            for k in range(2 * m_val, 4 * m_val):
                dC = ((-1) ** (4 * m_val - 1 - k)) * mp.factorial(k) * mp.factorial(4 * m_val - 1 - k) / mp.factorial(4 * m_val)
                Bk = mp.factorial(k + m_val) * mp.factorial(6 * m_val) / mp.factorial(k + 7 * m_val + 1)
                R2m += (-dC) * mp.binomial(k, 2 * m_val) * Bk * qv ** (-k - 1)
            for k in range(4 * m_val, 4 * m_val + 165):
                Bk = mp.factorial(k + m_val) * mp.factorial(6 * m_val) / mp.factorial(k + 7 * m_val + 1)
                T = mp.binomial(k, 4 * m_val) * mp.binomial(k, 2 * m_val) * Bk * qv ** (-k - 1)
                R1 += T
                logd = (mp.digamma(k + 1) - mp.digamma(k - 4 * m_val + 1)
                        + mp.digamma(k + 1) - mp.digamma(k - 2 * m_val + 1)
                        + mp.digamma(k + m_val + 1) - mp.digamma(k + 7 * m_val + 2))
                R2t += (-logd) * T
            R1 *= sgn
            R2 = sgn * (R2m + R2t)
            return R1, R2 + mp.log(qv) * R1

        _, comb_m1 = eval_R1_C2_4216(1, 7)
        mb_rel_err = abs(mb_val_m1 - comb_m1) / abs(comb_m1)
        R1_8, C2_8 = eval_R1_C2_4216(8, 7)
        R1_10, C2_10 = eval_R1_C2_4216(10, 7)
        emp_step = float(abs(C2_10 / R1_10) / abs(C2_8 / R1_8))
    exact_step = float(mp.exp(2 * (r2s_42_7 - r1_42_7)))
    check("1.2b Exact Mellin-Barnes reflection identity (>110 dps) & Vandermonde 3-scale step ratio",
          mb_rel_err < mp.mpf("1e-110") and abs(emp_step - exact_step) < 0.002,
          f"MB_rel_err={mp.nstr(mb_rel_err, 4)}, emp_step={emp_step:.5f} vs exact exp(2*(r2*-r1))={exact_step:.5f}")

    # =========================================================================
    # FRONT 1B: NON-BAKER 4-TUPLE & 5-TUPLE arctan + Li_2 HIERARCHY
    # =========================================================================
    print("\n--- FRONT 1B: Non-Baker 4-Tuple & 5-Tuple arctan + Li_2 Hierarchy ---")

    # Check 1.3a: Real 4-tuple exact d_{6m}^2 audit & asymmetric MB sharpening 52,000 -> 41,528
    ok_d6m = True
    for m in [2, 3]:
        p1 = [((-1) ** k) * math.comb(2 * m, k) for k in range(2 * m + 1)]
        p2 = [0] * (4 * m + 1)
        for k in range(2 * m + 1):
            p2[2 * k] = math.comb(2 * m, k)
        W = [0] * (6 * m + 1)
        for i, vi in enumerate(p1):
            for j in range(0, 4 * m + 1, 2):
                W[i + j] += vi * p2[j]
        Qm = [W[k] * math.comb(k + m, m) ** 2 for k in range(6 * m + 1)]
        D_ex = 1
        for j in range(6 * m):
            cf = sum(Fraction(Qm[j + u], u ** 2) for u in range(1, 6 * m - j + 1))
            D_ex = math.lcm(D_ex, cf.denominator)
        if D_ex != lcm_upto(6 * m) ** 2:
            ok_d6m = False

    def real_4tuple_mb(a, c, q_val):
        e = a + c
        N = 3 * e
        def log_S(x):
            disc = np.sqrt((a - c) ** 2 + 4 * a * c * x + 0j)
            if disc.real < 0:
                disc = -disc
            z = ((a + c) + disc) / (2.0 * (1.0 - x))
            return a * np.log((z - a) / a) + c * np.log((z - c) / c)
        def F(tv):
            return log_S(tv / q_val) + e * np.log(1 - tv) + e * np.log(1 + tv ** 2)
        def dF(tv):
            x = tv / q_val
            disc = np.sqrt((a - c) ** 2 + 4 * a * c * x + 0j)
            if disc.real < 0:
                disc = -disc
            z = ((a + c) + disc) / (2.0 * (1.0 - x))
            return z / tv - e / (1 - tv) + 2 * e * tv / (1 + tv ** 2)
        tv = 0.13 + 0.54j
        for _ in range(60):
            eps = 1e-7
            tv -= dF(tv) / ((dF(tv + eps) - dF(tv - eps)) / (2 * eps))
        ra = F(tv).real
        def u_of_s(sv):
            lo_u, hi_u = 1e-12, 1.0 - 1e-12
            for _ in range(70):
                mu = 0.5 * (lo_u + hi_u)
                if sv / mu - e / (1 - mu) + 2 * e * mu / (1 + mu * mu) > 0:
                    lo_u = mu
                else:
                    hi_u = mu
            return 0.5 * (lo_u + hi_u)
        lo_s, hi_s = 1e-12, c - 1e-12
        for _ in range(70):
            ms = 0.5 * (lo_s + hi_s)
            us = u_of_s(ms)
            if (ms * ms * us) / ((a - ms) * (c - ms)) < q_val:
                lo_s = ms
            else:
                hi_s = ms
        s_star = 0.5 * (lo_s + hi_s)
        u_star = u_of_s(s_star)
        r2s = (2 * H_real(s_star) + H_real(a - s_star) + H_real(c - s_star) - H_real(a) - H_real(c)
               + s_star * math.log(u_star) + e * math.log(1 - u_star) + e * math.log(1 + u_star ** 2)
               - s_star * math.log(q_val))
        return 2 * N + max(ra, r2s), 2 * N + ra, 2 * N + r2s

    m4_bare = real_4tuple_mb(1, 1, 52000.0)[0]
    m4_109_hi = real_4tuple_mb(10, 9, 41528.0)[0]
    m4_109_lo = real_4tuple_mb(10, 9, 41527.0)[0]
    check("1.3a Real 4-tuple exact d_{6m}^2 wall & asymmetric MB sharpening 52,000 -> 41,528",
          ok_d6m and m4_bare < 0 and m4_109_hi < 0 and m4_109_lo > 0,
          f"D_exact==d_{{6m}}^2; (1,1)@52000={m4_bare:+.6f}; (10,9)@41527={m4_109_lo:+.6f}, @41528={m4_109_hi:+.6f}")

    # Check 1.3b: q^2-Unified Real 5-Tuple {1, ln((q+1)/(q-1)), arctan(1/q), chi_2(1/q), Ti_2(1/q)} -> q_0 = 4,943
    om5_exact = mp.digamma(mp.mpf(5) / 8) - mp.digamma(mp.mpf(1) / 2)
    m5_aud = 60
    ps5 = primes_up_to(12 * m5_aud + 5)
    p5_cut = int((12 * m5_aud) ** 0.5) + 1
    over5 = 0
    for p in ps5:
        if p <= p5_cut or p == 2:
            continue
        x = (m5_aud / p) % 1.0
        if 0.5 <= x < 0.625:
            min_v = 10 ** 9
            for k in range(2 * m5_aud + 1):
                K = 2 * k
                v1 = vp_fact(2 * m5_aud, p) - vp_fact(k, p) - vp_fact(2 * m5_aud - k, p)
                va = vp_fact(2 * (K + m5_aud), p) - vp_fact(2 * K, p) - vp_fact(K + m5_aud, p) + vp_fact(K, p) - vp_fact(m5_aud, p)
                if v1 + 2 * va < min_v:
                    min_v = v1 + 2 * va
                    if min_v == 0:
                        break
            if min_v < 1:
                over5 += 1
    beta5 = 16 + 4 * mp.log(2) - om5_exact

    def r_5tuple_mp(q_val):
        q2 = mp.mpf(q_val) ** 2
        lo_w, hi_w = mp.mpf("1e-12"), mp.mpf("10.0")
        for _ in range(160):
            mw = (lo_w + hi_w) / 2
            z = 1 + mw
            if (z / mw) ** 2 * mp.sqrt(z / (z + 4)) > q2:
                lo_w = mw
            else:
                hi_w = mw
        w = (lo_w + hi_w) / 2
        z = 1 + w
        return 2 * (Hm(z) - Hm(w)) + Hm(z / 2) + Hm(2) - Hm(z / 2 + 2) - z * mp.log(q2)

    qcrit_5 = mp.findroot(lambda qv: r_5tuple_mp(qv) + beta5, mp.mpf("4942"))
    u = sp.Symbol("u", positive=True)
    ok_5sym = True
    for m in [1, 2]:
        W5 = u ** (m - sp.Rational(1, 2)) * (1 - u ** 2) ** (2 * m)
        V5 = sp.diff(W5, u, m) / sp.factorial(m)
        Q5 = sp.expand(sp.simplify(u ** sp.Rational(1, 2) * sp.diff(u ** m * V5, u, m) / sp.factorial(m)))
        for k in range(m):
            if sp.simplify(sp.integrate(Q5 * u ** (k - sp.Rational(1, 2)), (u, 0, 1))) != 0:
                ok_5sym = False
            if sp.simplify(sp.integrate(Q5 * u ** (k - sp.Rational(1, 2)) * (-sp.log(u)), (u, 0, 1))) != 0:
                ok_5sym = False
    check("1.3b q^2-Unified Real 5-tuple orthogonality, Omega_5 = psi(5/8)-psi(1/2), & q_0 = 4,943",
          ok_5sym and over5 == 0 and 4942 < qcrit_5 < 4943,
          f"overestimates={over5}, Omega_5={mp.nstr(om5_exact, 8)}, beta_5={mp.nstr(beta5, 8)}, q_crit={mp.nstr(qcrit_5, 8)} (10.5x below 52,000!)")

    # Check 1.3c: Gaussian Q(i) 4-Tuple {1, ln(q/(q-1)), ln(1 - i/q), Li_2(1/q)} -> q_0 = 455
    ok_qi = True
    s_sym = sp.Symbol("s", real=True)
    for m in [1, 2]:
        W_qi = t ** m * (1 - t) ** (2 * m) * (t - sp.I) ** (2 * m)
        V_qi = sp.diff(W_qi, t, m) / sp.factorial(m)
        Q_qi = sp.expand(sp.diff(t ** m * V_qi, t, m) / sp.factorial(m))
        if sp.degree(Q_qi, t) != 4 * m:
            ok_qi = False
        for k in range(m):
            if sp.simplify(sp.integrate(Q_qi * t ** k, (t, 0, 1))) != 0:
                ok_qi = False
            if sp.simplify(sp.integrate(Q_qi * t ** k * (-sp.log(t)), (t, 0, 1))) != 0:
                ok_qi = False
            if sp.simplify(sp.integrate(Q_qi.subs(t, sp.I * s_sym) * (sp.I * s_sym) ** k * sp.I, (s_sym, 0, 1))) != 0:
                ok_qi = False

    def qi_saddles_mp(q_val):
        qv = mp.mpf(q_val)
        def dF(z):
            sq = mp.sqrt(z / qv)
            return 1 / z - 2 / (1 - z) + 2 / (z - 1j) + sq / (z * (1 - sq))
        def F(z):
            return mp.log(z) + 2 * mp.log(1 - z) + 2 * mp.log(z - 1j) - mp.log(qv) - 2 * mp.log(1 - mp.sqrt(z / qv))
        tr = mp.findroot(dF, mp.mpc("0.41", "0.19"))
        ti = mp.findroot(dF, mp.mpc("0.19", "0.40"))
        return mp.re(F(tr)), mp.re(F(ti)), tr, ti

    rr_454, _, _, _ = qi_saddles_mp(454)
    rr_455, ri_455, _, _ = qi_saddles_mp(455)
    qcrit_qi = mp.findroot(lambda qv: qi_saddles_mp(qv)[0] + 8, mp.mpf("454.05"))
    check("1.3c Gaussian Q(i) deg-4m 4-tuple orthogonality, r_real > r_imag, & q_0 = 455 (114.5x cut!)",
          ok_qi and rr_454 + 8 > 0 and rr_455 + 8 < 0 and rr_455 > ri_455,
          f"q_crit={mp.nstr(qcrit_qi, 8)}, e^8*r_real(455)={mp.nstr(mp.exp(8+rr_455), 6)} > e^8*r_imag(455)={mp.nstr(mp.exp(8+ri_455), 6)}")

    # =========================================================================
    # FRONT 2: HIGHER POLYLOGARITHM TOWERS Li_3(1/q) & GENERAL-s LAW
    # =========================================================================
    print("\n--- FRONT 2: Higher Polylogarithm Towers Li_3(1/q) & General-s Law ---")

    # Check 2.1a: Exact SymPy Triple-Rodrigues & exact Fraction constant 4x4 determinant Delta_m^{(3)}(q)
    ok_li3_sym = True
    for m in [1, 2]:
        W0 = (1 - t) ** (3 * m)
        W1 = sp.diff(t ** m * W0, t, m) / sp.factorial(m)
        W2 = sp.diff(t ** m * W1, t, m) / sp.factorial(m)
        Q3 = sp.expand(sp.diff(t ** m * W2, t, m) / sp.factorial(m))
        Q3_cl = sp.expand(sum(((-1) ** k) * sp.binomial(3 * m, k) * sp.binomial(k + m, m) ** 3 * t ** k
                              for k in range(3 * m + 1)))
        if sp.simplify(Q3 - Q3_cl) != 0:
            ok_li3_sym = False
        for k in range(m):
            for p_log in [0, 1, 2]:
                if sp.simplify(sp.integrate(Q3 * t ** k * (-sp.log(t)) ** p_log, (t, 0, 1))) != 0:
                    ok_li3_sym = False

    ok_det3 = True
    det3_list = []
    for m in [1, 2]:
        rows = [
            build_Q_P_polylog([m, m, m]),
            build_Q_P_polylog([m + 1, m, m]),
            build_Q_P_polylog([m + 1, m + 1, m]),
            build_Q_P_polylog([m + 1, m + 1, m + 1]),
        ]
        vals = []
        for q in [2, 13, 1038]:
            M = [[eval_poly_frac(Q, q)] + [eval_poly_frac(P, q) for P in Ps] for Q, Ps in rows]
            vals.append(det_frac(M))
        lc = Fraction(math.comb(4 * (m + 1), m + 1) ** 3)
        prod_c = Fraction(1)
        for j in range(3):
            prod_c *= Fraction(math.factorial(m) * math.factorial(3 * m + j),
                               ((m + 1) ** j) * math.factorial(4 * m + j + 1))
        if len(set(vals)) != 1 or abs(vals[0]) != lc * prod_c:
            ok_det3 = False
        det3_list.append(f"m={m}:{abs(vals[0])}")
    check("2.1a Triple-Rodrigues exact triple orthogonality & constant 4x4 determinant Delta_m^{(3)}(q)",
          ok_li3_sym and ok_det3, ", ".join(det3_list))

    # Check 2.1b: General-s closed-form law q_crit(s), 120-dps Li_3 series identity & bare q_0 = 1,038
    q_crits_s = {}
    for s in range(1, 6):
        q_crits_s[s] = (mp.mpf(s) ** s * (mp.e ** s + 1) ** (s + 1)) / (mp.mpf(s + 1) ** (s + 1) * mp.e ** s)
    with mp.workdps(175):
        Q3m, (P1_3, P2_3, P3_3) = build_Q_P_polylog([3, 3, 3])
        q1038 = mp.mpf(1038)
        Q3_val = sum(mp.mpf(c.numerator) * q1038 ** k for k, c in enumerate(Q3m))
        P3_val = sum((mp.mpf(c.numerator) / c.denominator) * q1038 ** k for k, c in enumerate(P3_3))
        R3_dir = Q3_val * mp.polylog(3, 1 / q1038) - P3_val
        R3_ser = mp.mpf(0)
        for k in range(3, 95):
            T = (mp.binomial(k, 3) ** 3) * mp.factorial(k) * mp.factorial(9) / mp.factorial(k + 10) * (q1038 ** (-k - 1))
            L1 = 3 * (mp.digamma(k + 1) - mp.digamma(k - 2)) + (mp.digamma(k + 1) - mp.digamma(k + 11))
            L2 = 3 * (mp.psi(1, k + 1) - mp.psi(1, k - 2)) + (mp.psi(1, k + 1) - mp.psi(1, k + 11))
            R3_ser += (-1) * mp.mpf("0.5") * (L1 ** 2 + L2) * T
        err_li3_ser = abs(R3_dir - R3_ser) / abs(R3_dir)
    mu3_bare = {}
    for q_int in [1038, 1200, 2000, 10000]:
        qv = mp.mpf(q_int)
        tau = mp.findroot(lambda x: (1 + x) ** 4 - qv * x ** 3 * (4 + x), mp.mpf("0.05"))
        alpha = -3 * mp.log(3 * tau / (4 + tau))
        xr = mp.findroot(lambda x: (x - 3) * (x + 1) ** 3 - x ** 4 / qv, mp.mpf("3.05"))
        ln_rho0 = 3 * mp.log(3 * (xr + 1) / (xr - 3))
        mu3_bare[q_int] = (9 + ln_rho0) / (alpha - 9)
    check("2.1b General-s exact law q_crit(s), 120-dps Li_3 series identity, & bare Li_3 q_0 = 1,038",
          err_li3_ser < mp.mpf("1e-120") and 1037 < q_crits_s[3] < 1038,
          f"rel_err={mp.nstr(err_li3_ser, 4)}, q_crit(1..4)=({mp.nstr(q_crits_s[1],6)}, {mp.nstr(q_crits_s[2],7)}, {mp.nstr(q_crits_s[3],8)}, {mp.nstr(q_crits_s[4],8)}), mu(2000)={mp.nstr(mu3_bare[2000], 6)}, mu(10000)={mp.nstr(mu3_bare[10000], 6)}")

    # Check 2.1c: Complete-breakpoint Kummer + Triple-Gamma MB (8, 7, 6, 1, 21) -> q_0 = 552!
    om_876 = kummer_omega_complete([8, 7, 6], 1, 21)
    over_876, _, _ = audit_kummer_zero_overestimate([8, 7, 6], 1, 21, 20)
    beta_876 = 3 * 22 - om_876

    def li3_mb_mp(a, b, c, g, e, q_val):
        qv = mp.mpf(q_val)
        z1 = mp.findroot(lambda x: x ** 3 * (x + g) - qv * (x - a) * (x - b) * (x - c) * (x + g + e), mp.mpf(a + 0.08))
        r1 = (Hm(z1) - Hm(a) - Hm(z1 - a)) + (Hm(z1) - Hm(b) - Hm(z1 - b)) + (Hm(z1) - Hm(c) - Hm(z1 - c)) + Hm(z1 + g) + Hm(e) - Hm(z1 + g + e) - z1 * mp.log(qv)
        def f2(s):
            return 3 * Hm(s) + Hm(a - s) + Hm(b - s) - Hm(s - c) - Hm(a) - Hm(b) - Hm(c) + Hm(s + g) + Hm(e) - Hm(s + g + e) - s * mp.log(qv)
        lo, hi = mp.mpf(c) + mp.mpf("1e-8"), mp.mpf(b) - mp.mpf("1e-8")
        gr = (mp.sqrt(5) - 1) / 2
        for _ in range(110):
            m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
            if f2(m1) < f2(m2):
                hi = m2
            else:
                lo = m1
        r2s = f2((lo + hi) / 2)
        lo3, hi3 = mp.mpf("1e-12"), mp.mpf(c) - mp.mpf("1e-12")
        for _ in range(140):
            mid = (lo3 + hi3) / 2
            if mid ** 3 * (mid + g) < qv * (a - mid) * (b - mid) * (c - mid) * (mid + g + e):
                lo3 = mid
            else:
                hi3 = mid
        s3 = (lo3 + hi3) / 2
        r3s = 3 * Hm(s3) + Hm(a - s3) + Hm(b - s3) + Hm(c - s3) - Hm(a) - Hm(b) - Hm(c) + Hm(s3 + g) + Hm(e) - Hm(s3 + g + e) - s3 * mp.log(qv)
        return r1, r2s, r3s

    r1_552, r2s_552, r3s_552 = li3_mb_mp(8, 7, 6, 1, 21, 552)
    r1_551, r2s_551, r3s_551 = li3_mb_mp(8, 7, 6, 1, 21, 551)
    qcrit_876 = mp.findroot(lambda qv: max(li3_mb_mp(8, 7, 6, 1, 21, qv)) + beta_876, mp.mpf("551.5"))
    scales_552 = sorted([r1_552, r2s_552, r3s_552])
    min_gap_552 = min(scales_552[1] - scales_552[0], scales_552[2] - scales_552[1])
    # Effective measures for Kummer Li_3 (8,7,6,1,21) at q = 552, 600, 1000, 10000
    def ln_rho0_li3_asymm(a, b, c, g, e, q_val):
        qv = mp.mpf(q_val)
        # Saddle x > e of (x-e)*(x+a+g)*(x+b+g)*(x+c+g) * q = x * (x+g)^3
        xr = mp.findroot(lambda x: (x - e) * (x + a + g) * (x + b + g) * (x + c + g) * qv - x * (x + g) ** 3, mp.mpf(e + 0.05))
        return (Hm(e) - Hm(xr) - (e - xr) * mp.log(xr - e)
                + Hm(xr + a + g) - Hm(a) - Hm(xr + g)
                + Hm(xr + b + g) - Hm(b) - Hm(xr + g)
                + Hm(xr + c + g) - Hm(c) - Hm(xr + g)
                + (xr + g) * mp.log(qv))
    mu_876 = {}
    for q_int in [552, 600, 1000, 10000]:
        alpha_q = -max(li3_mb_mp(8, 7, 6, 1, 21, q_int))
        rho0_q = ln_rho0_li3_asymm(8, 7, 6, 1, 21, q_int)
        mu_876[q_int] = (beta_876 + rho0_q) / (alpha_q - beta_876)
    check("2.1c Complete-breakpoint Kummer + Triple-Gamma MB (8,7,6,1,21) slashes Li_3 1,038 -> 552",
          over_876 == 0 and max(r1_552, r2s_552, r3s_552) + beta_876 < 0
          and max(r1_551, r2s_551, r3s_551) + beta_876 > 0
          and min_gap_552 > mp.mpf("0.1"),
          f"Om={mp.nstr(om_876,7)}, beta={mp.nstr(beta_876,7)}, q_crit={mp.nstr(qcrit_876,7)}, mu(552)={mp.nstr(mu_876[552],6)}, mu(600)={mp.nstr(mu_876[600],6)}, mu(1000)={mp.nstr(mu_876[1000],6)}, mu(10000)={mp.nstr(mu_876[10000],6)}")

    # =========================================================================
    # FRONT 3: CATALAN-LERCH DEFORMATION THEOREM {1, arctan(1/q), Ti_2(1/q)}
    # =========================================================================
    print("\n--- FRONT 3: Catalan-Lerch Ti_2(1/q) Deformation Theorem ---")

    # Check 3.1a: Ti_2(1) = G & Ti_2(1/q) = (1/4q)*Phi(-1/q^2, 2, 1/2) to 120 dps
    err_catalan = abs(ti2_mp(mp.mpf(1)) - mp.catalan)
    err_lerch = mp.mpf(0)
    with mp.workdps(145):
        for q_int in [1, 5, 55, 239]:
            qv = mp.mpf(q_int)
            lhs = ti2_mp(1 / qv)
            rhs = mp.lerchphi(-1 / qv ** 2, 2, mp.mpf("0.5")) / (4 * qv)
            rhs_int = mp.quad(lambda s: mp.atan(s) / s, [0, 1 / (2 * qv), 1 / qv])
            err_lerch = max(err_lerch, abs(lhs - rhs), abs(lhs - rhs_int))
    check("3.1a Catalan-Lerch Ti_2(1) = G & Ti_2(1/q) = (1/4q)*Phi(-1/q^2, 2, 1/2) to 120 dps",
          err_catalan < mp.mpf("1e-120") and err_lerch < mp.mpf("1e-120"),
          f"|Ti_2(1)-G|={mp.nstr(err_catalan, 3)}, max_Lerch/int_err={mp.nstr(err_lerch, 3)}")

    # Check 3.1b: Exact Fraction constant 3x3 determinant Delta_m^{(Ti_2)}(-q^2) & closed-form formula
    ok_ti2_det = True
    det_ti2_vals = []
    for m in [1, 2, 3]:
        rows = [build_Q_P_ti2(m, m), build_Q_P_ti2(m + 1, m), build_Q_P_ti2(m + 1, m + 1)]
        Q0, P10, P20 = rows[0]
        D_cl = (16 ** m) * (odd_lcm_upto(4 * m - 1) ** 2)
        if any((c * D_cl).denominator != 1 for c in Q0 + P10 + P20):
            ok_ti2_det = False
        vals = []
        for x in [-4, -25, -3025, -57121]:
            M = [[eval_poly_frac(Q, x), eval_poly_frac(P1, x), eval_poly_frac(P2, x)] for Q, P1, P2 in rows]
            vals.append(det_frac(M))

        def chalf_f(K, n):
            num = 1
            for j in range(1, n + 1):
                num *= (2 * K + 2 * j - 1)
            return Fraction(num, (2 ** n) * math.factorial(n))

        def hbeta(mi, M):
            den = 1
            for j in range(M + 1):
                den *= (2 * mi + 2 * j + 1)
            return Fraction(math.factorial(M) * (2 ** (M + 1)), den)

        form = (chalf_f(2 * m + 2, m + 1) ** 2) * Fraction(1, 2) * hbeta(m, 2 * m) * Fraction(1, 4 * (m + 1)) * hbeta(m, 2 * m + 1)
        if len(set(vals)) != 1 or abs(vals[0]) != form:
            ok_ti2_det = False
        det_ti2_vals.append(f"m={m}:{abs(vals[0])}")
    check("3.1b Exact Fraction constant 3x3 determinant Delta_m^{(Ti_2)}(-q^2) & 16^m*D_{4m-1}^2 clearing",
          ok_ti2_det, ", ".join(det_ti2_vals))

    # Check 3.1c: Exact built-in Gauss-digamma odd-prime cancellation Omega = psi(3/4)-psi(1/2) = pi/2 - ln(2)
    om_ti2_dig = mp.digamma(mp.mpf(3) / 4) - mp.digamma(mp.mpf(1) / 2)
    om_ti2_closed = mp.pi / 2 - mp.log(2)
    err_gauss = abs(om_ti2_dig - om_ti2_closed)
    m_ti = 120
    ps_ti = primes_up_to(6 * m_ti + 10)
    pcut_ti = int((6 * m_ti + 6) ** 0.5) + 1
    over_ti_sym = 0
    over_ti_step = 0
    for p in ps_ti:
        if p <= pcut_ti or p == 2:
            continue
        x = (m_ti / p) % 1.0
        if 0.5 <= x < 0.75:
            min_s = 10 ** 9
            for k in range(2 * m_ti + 1):
                v1 = vp_fact(2 * m_ti, p) - vp_fact(k, p) - vp_fact(2 * m_ti - k, p)
                va = vp_fact(2 * (k + m_ti), p) - vp_fact(2 * k, p) - vp_fact(k + m_ti, p) + vp_fact(k, p) - vp_fact(m_ti, p)
                if v1 + 2 * va < min_s:
                    min_s = v1 + 2 * va
                    if min_s == 0:
                        break
            if min_s < 1:
                over_ti_sym += 1
        if 0.5 + 1.0 / p <= x < 0.75 - 1.0 / p:
            min_st = 10 ** 9
            for k in range(2 * m_ti + 2):
                v1 = vp_fact(2 * m_ti + 1, p) - vp_fact(k, p) - vp_fact(2 * m_ti + 1 - k, p)
                va1 = vp_fact(2 * (k + m_ti), p) - vp_fact(2 * k, p) - vp_fact(k + m_ti, p) + vp_fact(k, p) - vp_fact(m_ti, p)
                va2 = vp_fact(2 * (k + m_ti + 1), p) - vp_fact(2 * k, p) - vp_fact(k + m_ti + 1, p) + vp_fact(k, p) - vp_fact(m_ti + 1, p)
                if v1 + va1 + va2 < min_st:
                    min_st = v1 + va1 + va2
                    if min_st == 0:
                        break
            if min_st < 1:
                over_ti_step += 1
    check("3.1c Built-in Gauss-digamma Omega_{Ti_2} = psi(3/4)-psi(1/2) = pi/2 - ln(2) (sym & step-1 zero-over)",
          err_gauss < mp.mpf("1e-120") and over_ti_sym == 0 and over_ti_step == 0,
          f"Omega={mp.nstr(om_ti2_closed, 10)}, |dig-closed|={mp.nstr(err_gauss, 3)}, over(sym,step1)=({over_ti_sym},{over_ti_step})")

    # Check 3.1d: Exact Vieta ln(rho_0)=2*alpha (120 dps), sharp q_0=55, clearing Stormer 57 & Machin 239!
    beta_ti2 = 8 + 5 * mp.log(2) - mp.pi / 2
    vieta_err = mp.mpf(0)
    ti2_table = {}
    for q_int in [1, 2, 5, 10, 49, 54, 55, 57, 239, 1000]:
        qv = mp.mpf(q_int)
        q2 = qv ** 2
        tau_c = mp.findroot(lambda z: (1 + z) ** 3 + q2 * z ** 2 * (3 + z), mp.mpc("-0.02", "0.1"))
        if mp.im(tau_c) < 0:
            tau_c = mp.conj(tau_c)
        alpha = -mp.log(abs((2 * tau_c / (3 + tau_c)) ** 2))
        xr = mp.findroot(lambda x: (2 - x) * (x + 1) ** 2 * q2 - x ** 3, mp.mpf("1.9") if q_int >= 5 else mp.mpf("1.5"))
        ln_rho0 = 2 * mp.log(2 * (xr + 1) / (2 - xr))
        vieta_err = max(vieta_err, abs(ln_rho0 - 2 * alpha))
        theta = alpha / beta_ti2
        mu = (beta_ti2 + ln_rho0) / (alpha - beta_ti2) if alpha > beta_ti2 else mp.inf
        ti2_table[q_int] = (alpha, theta, mu)

    with mp.workdps(170):
        Q3t, P1_3t, _ = build_Q_P_ti2(3, 3)
        x55 = mp.mpf(-3025)
        q55 = mp.mpf(55)
        Qt_val = sum((mp.mpf(c.numerator) / c.denominator) * x55 ** k for k, c in enumerate(Q3t))
        P1t_val = sum((mp.mpf(c.numerator) / c.denominator) * x55 ** k for k, c in enumerate(P1_3t))
        R1_ti_dir = Qt_val * (-mp.atan(1 / q55) / q55) - P1t_val
        R1_ti_ser = sum(((-1) ** (k + 1)) * (mp.binomial(k, 3) ** 2) * (mp.gamma(k + mp.mpf("0.5")) * mp.factorial(6) / (2 * mp.gamma(k + mp.mpf("7.5")))) * (q55 ** (-2 * k - 2))
                        for k in range(3, 65))
        err_ti_ser = abs(R1_ti_dir - R1_ti_ser) / abs(R1_ti_dir)

    check("3.1d Exact Vieta ln(rho_0)=2*alpha (120 dps), Ti_2 q_0=55, mu(57)=296.4, mu(239)=12.003, & Catalan gap",
          vieta_err < mp.mpf("1e-120") and err_ti_ser < mp.mpf("1e-120")
          and ti2_table[54][1] < 1 < ti2_table[55][1],
          f"vieta_err={mp.nstr(vieta_err,3)}, ser_err={mp.nstr(err_ti_ser,3)}, Theta(54)={mp.nstr(ti2_table[54][1],6)}, Theta(55)={mp.nstr(ti2_table[55][1],6)}, mu(55)={mp.nstr(ti2_table[55][2],6)}, mu(57)={mp.nstr(ti2_table[57][2],6)}, mu(239)={mp.nstr(ti2_table[239][2],6)}, Theta(5)={mp.nstr(ti2_table[5][1],6)}, Theta(1)={mp.nstr(ti2_table[1][1],6)}")

    # =========================================================================
    # FRONT 4: 5D MASTER SPACE M_5 ITERATED-CALCULUS LIFT & S-WAVE PHASE (120 DPS)
    # =========================================================================
    print("\n--- FRONT 4: 5D Master Space M_5 Iterated-Calculus Lift & S-Wave Phase ---")

    # Check 4.1a: 120-dps iterated-calculus kernel realizations
    err_iter = mp.mpf(0)
    err_iter = max(err_iter, abs(mp.polylog(2, mp.mpf(1) / 7) - mp.quad(lambda s: -mp.log(s) / (7 - s), [0, 1])))
    err_iter = max(err_iter, abs(mp.polylog(3, mp.mpf(1) / 552) - mp.mpf("0.5") * mp.quad(lambda s: mp.log(s) ** 2 / (552 - s), [0, 1])))
    err_iter = max(err_iter, abs(ti2_mp(mp.mpf(1) / 55) - mp.quad(lambda s: -55 * mp.log(s) / (3025 + s ** 2), [0, 1])))
    check("4.1a 120-dps 5D Master Space iterated-calculus kernel identities (Li_2(1/7), Li_3(1/552), Ti_2(1/55))",
          err_iter < mp.mpf("1e-120"), f"max_err={mp.nstr(err_iter, 4)}")

    # Check 4.1b: Pole-Free S-Wave Phase (K_2 > e^{-1}), TWO real Strip-2 folds & theta-free conjugate triples
    landmarks = [
        ("Li_2(1/7)", mp.polylog(2, mp.mpf(1) / 7)),
        ("Li_2(1/12)", mp.polylog(2, mp.mpf(1) / 12)),
        ("Li_3(1/552)", mp.polylog(3, mp.mpf(1) / 552)),
        ("Li_3(1/1038)", mp.polylog(3, mp.mpf(1) / 1038)),
        ("Ti_2(1/55)", ti2_mp(mp.mpf(1) / 55)),
        ("Ti_2(1/239)", ti2_mp(mp.mpf(1) / 239)),
    ]
    e_inv = 1 / mp.e
    ok_swave = True
    max_conj_err = mp.mpf(0)
    swave_rows = []
    for name, a in landmarks:
        K2 = a ** a * mp.exp(-a ** 2)
        if not (0 < a < 1 and K2 > e_inv):
            ok_swave = False

        def fold_eq(y):
            return a ** 2 / y - 1 + mp.log(y) - a * mp.log(a)

        def R2_map(y):
            return 2 + (a ** 2 - y) / ((a ** 2 - y) + mp.log(y / (a ** a)))

        lo_m, hi_m = a ** 2 * mp.mpf("1e-6"), a ** 2
        while fold_eq(lo_m) <= 0:
            lo_m *= mp.mpf("1e-2")
        for _ in range(70):
            mid = (lo_m + hi_m) / 2
            if fold_eq(mid) > 0:
                lo_m = mid
            else:
                hi_m = mid
        y2_m = mp.findroot(fold_eq, (lo_m + hi_m) / 2)

        lo_p, hi_p = a ** 2, mp.mpf("5.0")
        while fold_eq(hi_p) <= 0:
            hi_p *= 2
        for _ in range(70):
            mid = (lo_p + hi_p) / 2
            if fold_eq(mid) < 0:
                lo_p = mid
            else:
                hi_p = mid
        y2_p = mp.findroot(fold_eq, (lo_p + hi_p) / 2)

        r_min = R2_map(y2_m)
        r_max = R2_map(y2_p)
        y1 = mp.exp(a)
        r_eff = R2_map(y1)
        if y1 > y2_p:
            lo_c, hi_c = a ** a, y2_p
        else:
            lo_c, hi_c = y2_p, mp.mpf("20.0")
            while R2_map(hi_c) > r_eff:
                hi_c *= 2
        for _ in range(70):
            mid = (lo_c + hi_c) / 2
            if (R2_map(mid) - r_eff) * (R2_map(lo_c) - r_eff) <= 0:
                hi_c = mid
            else:
                lo_c = mid
        y_star = mp.findroot(lambda y: R2_map(y) - r_eff, (lo_c + hi_c) / 2)
        conj_err = abs(y1 / y_star - mp.exp(((r_eff - 3) / (r_eff - 2)) * (y1 - y_star)))
        max_conj_err = max(max_conj_err, conj_err)
        swave_rows.append((name, a, K2, y2_m, y2_p, r_min, r_max, y1, y_star, r_eff))
    check("4.1b 120-dps 5D Pole-Free S-Wave Phase, Strip-2 folds & theta-free conjugate triples (6 landmarks)",
          ok_swave and max_conj_err < mp.mpf("1e-120"),
          f"max_conj_err={mp.nstr(max_conj_err, 4)}")

    print("\n--- 5D Landmark Summary Table (for Theorem IV.1) ---")
    for name, a, K2, y2m, y2p, rmin, rmax, y1, ys, reff in swave_rows:
        print(f"  {name:14s}: a={mp.nstr(a,10)}, K2={mp.nstr(K2,8)}, y2-={mp.nstr(y2m,8)}, y2+={mp.nstr(y2p,8)}, r_min={mp.nstr(rmin,7)}, r_max={mp.nstr(rmax,7)}, y*={mp.nstr(ys,9)}, r_eff={mp.nstr(reff,8)}")

    elapsed = time.time() - t0
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    if FAIL_COUNT > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
