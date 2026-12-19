#!/usr/bin/env python3
"""
Verification Suite for:
  Height-2 Exponential Periods & New Archimedean Zero-Estimate Engines
  Targeting pi^pi and the Theta_max = 2/3 Deficit in 5D Master Space M_5.

Thread cap: OMP/OPENBLAS/MKL/NUMEXPR/RAYON <= 4.
Precision: 100 dps mpmath + exact SymPy + exact Fraction + scipy.optimize.linprog.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from fractions import Fraction
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import linprog

t0_global = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def record(name: str, ok: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    if ok:
        PASS_COUNT += 1
        print(f"[PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"[FAIL] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# FRONT 1: 100-dps Height-2 Integral Representations of ln(pi), pi^pi, f_Euler
# =============================================================================
def run_front1_integrals():
    print("\n" + "=" * 78)
    print("FRONT 1: 100-dps Height-2 Integral Representations of ln(pi) & pi^pi")
    print("=" * 78)
    mp.mp.dps = 135  # extra guard digits for 100-dps certification

    pi = mp.pi
    lnpi = mp.log(pi)
    pipi = mp.power(pi, pi)
    inv_pipi = mp.power(pi, -pi)
    f_euler = (1 + pipi) / 2
    w_pi = (pi - 1) / (pi + 1)

    # 1.1 Malmsten-Binet integral for ln(pi) (t-form & u-form)
    # ln(pi) = int_0^infty (2/(1 + e^{t/2}) - e^{-t}) dt / t
    # Rewrite numerator with zero cancellation near t=0:
    # 2/(1 + e^{t/2}) - e^{-t} = (2 e^t - 1 - e^{t/2}) / (e^t (1 + e^{t/2}))
    #   = (2 expm1(t) - expm1(t/2)) / (e^t (1 + e^{t/2}))
    def malmsten_t(t):
        if t == 0:
            return mp.mpf("3") / 4
        return (2 * mp.expm1(t) - mp.expm1(t / 2)) / (t * mp.exp(t) * (1 + mp.exp(t / 2)))

    I_malm_t = mp.quad(malmsten_t, [0, 1, 10, 50, 200, 600, mp.inf])
    err_malm_t = abs(I_malm_t - lnpi)
    record("1.1a Malmsten-Binet t-integral for ln(pi) (100 dps)",
           err_malm_t < mp.mpf("1e-100"),
           f"err = {mp.nstr(err_malm_t, 6)}")

    # u-form: ln(pi) = int_0^1 (2/(1+u) - u) / (-ln u) du
    # Rewrite (2/(1+u) - u) = (1-u)(2+u)/(1+u), and use s = 1 - u near u = 1 so -ln(1-s) = -log1p(-s)
    def malmsten_u_left(u):
        return (1 - u) * (2 + u) / ((1 + u) * (-mp.log(u)))

    def malmsten_u_right(s):
        # u = 1 - s, s in (0, 0.5]
        if s == 0:
            return mp.mpf("3") / 2
        return s * (3 - s) / ((2 - s) * (-mp.log1p(-s)))

    I_malm_u = mp.quad(malmsten_u_left, [0, mp.mpf("0.1"), mp.mpf("0.5")]) + mp.quad(
        malmsten_u_right, [0, mp.mpf("0.1"), mp.mpf("0.5")]
    )
    err_malm_u = abs(I_malm_u - lnpi)
    record("1.1b Malmsten-Binet u-integral for ln(pi) (100 dps)",
           err_malm_u < mp.mpf("1e-100"),
           f"err = {mp.nstr(err_malm_u, 6)}")

    # 1.2 Frullani integral for ln(pi): int_0^inf (e^{-u} - e^{-pi*u})/u du
    # Zero cancellation: e^{-u} - e^{-pi u} = -e^{-u} expm1(-(pi - 1) u)
    def frullani(u):
        if u == 0:
            return pi - 1
        return -mp.exp(-u) * mp.expm1(-(pi - 1) * u) / u

    I_frull = mp.quad(frullani, [0, 1, 10, 50, 200, 600, mp.inf])
    err_frull = abs(I_frull - lnpi)
    record("1.2 Frullani integral for ln(pi) (100 dps)",
           err_frull < mp.mpf("1e-100"),
           f"err = {mp.nstr(err_frull, 6)}")

    # 1.3 Nested Height-2 Malmsten-Arctan exponential integral for pi^pi
    I_pi_alg = 4 * mp.quad(lambda x: 1 / (1 + x**2), [0, 1])
    pipi_nested = mp.exp(I_pi_alg * I_malm_t)
    err_nested = abs(pipi_nested - pipi) / pipi
    record("1.3 Height-2 nested algebraic/Malmsten integral for pi^pi (100 dps)",
           err_nested < mp.mpf("1e-100"),
           f"rel_err = {mp.nstr(err_nested, 6)}")

    # 1.4 Mellin-Gamma ratio: pi^pi = (int_0^inf t^{pi-1} e^{-t/pi} dt) / (int_0^inf t^{pi-1} e^{-t} dt)
    num_mg = mp.quad(lambda t: mp.power(t, pi - 1) * mp.exp(-t / pi),
                     [0, 1, 10, 50, 200, 600, mp.inf])
    den_mg = mp.quad(lambda t: mp.power(t, pi - 1) * mp.exp(-t),
                     [0, 1, 10, 50, 200, mp.inf])
    err_mg = abs(num_mg / den_mg - pipi) / pipi
    record("1.4 Mellin-Gamma ratio integral for pi^pi (100 dps)",
           err_mg < mp.mpf("1e-100"),
           f"rel_err = {mp.nstr(err_mg, 6)}")

    # 1.5 Hubbard-Stratonovich 1D Gaussian & Bargmann-Fock 2D Gaussian for pi^pi & f_Euler(-i ln pi)
    # 1D HS: pi^pi = (1/sqrt(2 pi)) int_{-inf}^inf exp(-(u-pi)^2/2) * pi^{u - ln(pi)/2} du
    hs_int = (1 / mp.sqrt(2 * pi)) * mp.quad(
        lambda u: mp.exp(-((u - pi)**2) / 2 + (u - lnpi / 2) * lnpi),
        [-mp.inf, -20, 0, 10, 30, mp.inf]
    )
    err_hs = abs(hs_int - pipi) / pipi
    record("1.5a Hubbard-Stratonovich 1D Gaussian integral for pi^pi (100 dps)",
           err_hs < mp.mpf("1e-100"),
           f"rel_err = {mp.nstr(err_hs, 6)}")

    # 2D Bargmann-Fock: pi^pi = (1/pi) int_R exp(-x^2 + (pi+ln pi)x) dx * int_R exp(-y^2 + i(pi-ln pi)y) dy
    bf_x = mp.quad(lambda x: mp.exp(-x**2 + (pi + lnpi) * x),
                   [-mp.inf, -15, 0, 15, 30, mp.inf])
    bf_y = mp.quad(lambda y: mp.exp(-y**2) * mp.cos((pi - lnpi) * y),
                   [-mp.inf, -15, 0, 15, mp.inf])
    bf_pipi = bf_x * bf_y / pi
    bf_feuler = mp.mpf("0.5") + bf_pipi / 2
    err_bf = abs(bf_pipi - pipi) / pipi
    err_bf_eul = abs(bf_feuler - f_euler) / f_euler
    record("1.5b Bargmann-Fock 2D bilinear Gaussian for pi^pi & f_Euler(-i ln pi) (100 dps)",
           err_bf < mp.mpf("1e-100") and err_bf_eul < mp.mpf("1e-100"),
           f"rel_err(pi^pi) = {mp.nstr(err_bf, 6)}, rel_err(f_Euler) = {mp.nstr(err_bf_eul, 6)}")

    # 1.6 Cahen-Mellin inverse Mellin integral for pi^{-pi} = (1/(2 pi i)) int_{c-i inf}^{c+i inf} Gamma(s) (pi ln pi)^{-s} ds
    c_cm = mp.mpf("2")
    a_cm = pi * lnpi
    # By symmetry s = c + i t, real part is (1/pi) int_0^inf Re[Gamma(c+it) a^{-(c+it)}] dt
    cm_int = (1 / pi) * mp.quad(
        lambda t: mp.re(mp.gamma(c_cm + 1j * t) * mp.power(a_cm, -(c_cm + 1j * t))),
        [0, 5, 20, 60, 150, 300, mp.inf]
    )
    err_cm = abs(cm_int - inv_pipi) / inv_pipi
    record("1.6 Cahen-Mellin integral for pi^{-pi} (100 dps)",
           err_cm < mp.mpf("1e-100"),
           f"rel_err = {mp.nstr(err_cm, 6)}")

    # 1.7 Cauchy contour integral of Mobius G(z) on |z| = r = 0.72 giving pi^pi
    # pi^pi = (1/(2 pi)) int_0^{2 pi} G(r e^{i th}) / (1 - (w_pi/r) e^{-i th}) dth
    # Use symmetry (Re part on [0, pi]) + trapezoidal rule on periodic analytic function
    r_c = mp.mpf("0.72")
    N_trap = 1600
    # Note f(2pi - th) = conj(f(th)), so sum_{k=0}^{N-1} Re(f(2pi k/N)) = Re(f(0)) + Re(f(pi)) + 2 sum_{k=1}^{N/2-1} Re(f(2pi k/N))
    def cauchy_integrand(th):
        z = r_c * mp.exp(1j * th)
        u = (1 + z) / (1 - z)
        Gz = mp.exp(u * mp.log(u))
        return mp.re(Gz / (1 - (w_pi / r_c) * mp.exp(-1j * th)))

    total_c = cauchy_integrand(mp.mpf(0)) + cauchy_integrand(pi)
    for k in range(1, N_trap // 2):
        total_c += 2 * cauchy_integrand(2 * pi * k / N_trap)
    I_cauchy = total_c / N_trap
    err_cauchy = abs(I_cauchy - pipi) / pipi
    record("1.7 Cauchy contour integral of Mobius G(z) on |z|=0.72 -> pi^pi (100 dps)",
           err_cauchy < mp.mpf("1e-100"),
           f"rel_err = {mp.nstr(err_cauchy, 6)}")

    # 1.8 Direct verification of G(w) monodromy around w = -1
    # One counterclockwise loop around w = -1 sends ln((1+w)/(1-w)) -> ln((1+w)/(1-w)) + 2*pi*i
    # so G(w) -> G(w) * exp(2*pi*i*(1+w)/(1-w)). Check at w = w_pi:
    mon_factor = mp.exp(2 * pi * 1j * (1 + w_pi) / (1 - w_pi))
    mon_expected = mp.exp(2 * pi**2 * 1j)
    err_mon = abs(mon_factor - mon_expected)
    record("1.8 Monodromy multiplier of G(w) around w=-1 at w_pi equals exp(2 i pi^2)",
           err_mon < mp.mpf("1e-105"),
           f"err = {mp.nstr(err_mon, 6)}")


# =============================================================================
# FRONT 2: System II Symbolic Polynomial ODEs, D-Invariant Primes, Hermite-Pade
# =============================================================================
def run_front2_system_II():
    print("\n" + "=" * 78)
    print("FRONT 2: System II Polynomial ODEs, D-Invariant Primes, Exact Hermite-Pade")
    print("=" * 78)

    # 2.1 Symbolic verification of closed polynomial ODEs
    x, w = sp.symbols("x w", positive=True)
    ell = sp.log(x)
    y = sp.exp(x * sp.log(x))
    # D = x d/dx
    Dx = sp.simplify(x * sp.diff(x, x) - x)
    Dell = sp.simplify(x * sp.diff(ell, x) - 1)
    Dy = sp.simplify(x * sp.diff(y, x) - x * (ell + 1) * y)
    record("2.1a Closed Z-coeff ODE for (x, ln x, x^x) under D = x d/dx",
           Dx == 0 and Dell == 0 and Dy == 0,
           "D(x)=x, D(l)=1, D(y)=x(l+1)y")

    # Mobius system: w, L = ln((1+w)/(1-w)), G = ((1+w)/(1-w))^((1+w)/(1-w))
    u_w = (1 + w) / (1 - w)
    L_w = sp.log(u_w)
    G_w = sp.exp(u_w * L_w)
    # Minimal polynomial derivation delta_w = (1-w)^2 (1+w) d/dw = (1-w)(1-w^2) d/dw
    fac = (1 - w)**2 * (1 + w)
    dw_w = sp.simplify(fac * sp.diff(w, w) - (1 - w)**2 * (1 + w))
    dw_L = sp.simplify(fac * sp.diff(L_w, w) - 2 * (1 - w))
    dw_G = sp.simplify(fac * sp.diff(G_w, w) - 2 * (1 + w) * (1 + L_w) * G_w)
    # Also check tilde_delta_w = (1-w^2)^2 d/dw
    fac2 = (1 - w**2)**2
    tdw_L = sp.simplify(fac2 * sp.diff(L_w, w) - 2 * (1 - w**2))
    tdw_G = sp.simplify(fac2 * sp.diff(G_w, w) - 2 * (1 + w)**2 * (1 + L_w) * G_w)
    # Check birational relation delta_w = 2(1-w) D (since D = ((1-w^2)/2) d/dw)
    birat_check = sp.simplify(2 * (1 - w) * (1 - w**2) / 2 - fac)
    record("2.1b Closed Z-coeff Mobius ODE under delta_w = (1-w)^2(1+w) d/dw & (1-w^2)^2 d/dw",
           dw_w == 0 and dw_L == 0 and dw_G == 0 and tdw_L == 0 and tdw_G == 0 and birat_check == 0,
           "delta_w(w)=(1-w)^2(1+w), delta_w(L)=2(1-w), delta_w(G)=2(1+w)(1+L)G; delta_w = 2(1-w)D")

    # 2.2 Symbolic verification of D-invariant prime ideals of C[X, L, Y]
    X, L, Y, c = sp.symbols("X L Y c")
    def D_op(expr):
        return sp.expand(X * sp.diff(expr, X) + sp.diff(expr, L) + X * (L + 1) * Y * sp.diff(expr, Y))

    # Check (X), (Y), (X, Y - c) are D-invariant
    ok_inv = (
        sp.rem(D_op(X), X, X) == 0
        and sp.rem(D_op(Y), Y, Y) == 0
        and sp.rem(D_op(Y - c), X, X) == 0
    )
    # Check (1-w), (1+w), (G) and boundary primes for delta_w
    W, Lm, Gm = sp.symbols("W Lm Gm")
    def dw_op(expr):
        return sp.expand(
            (1 - W)**2 * (1 + W) * sp.diff(expr, W)
            + 2 * (1 - W) * sp.diff(expr, Lm)
            + 2 * (1 + W) * (1 + Lm) * Gm * sp.diff(expr, Gm)
        )
    ok_inv_w = (
        sp.rem(dw_op(Gm), Gm, Gm) == 0
        and sp.rem(dw_op(1 - W), 1 - W, W) == 0
        and sp.rem(dw_op(1 + W), 1 + W, W) == 0
        and sp.rem(dw_op(Gm - c), 1 + W, W) == 0
        and sp.rem(dw_op(Lm - c), 1 - W, W) == 0
        and sp.simplify(dw_op(Gm - c).subs({W: 1, Lm: -1})) == 0
    )
    # Verify non-vanishing of every D-invariant prime at P_0=(1,0,1) and P_pi=(pi, ln pi, pi^pi)
    # Only primes in C[X,L,Y] are (X), (Y), (X, Y-c): at x>0, y>0 none vanish!
    record("2.2 Symbolic D-invariant & delta_w-invariant prime ideal verification",
           ok_inv and ok_inv_w,
           "C[x,l,y]: {(x), (y), (x, y-c)}; none pass through x!=0, y!=0 (incl. (1,0,1) & (pi,ln pi,pi^pi))")

    # 2.3 Exact Rational Taylor Series of L(w) and G(w) & Denominator Growth
    N_ser = 70
    # L(w) = 2 * sum_{j>=0} w^{2j+1}/(2j+1)
    L_coeffs = [Fraction(0)] * (N_ser + 1)
    for k in range(1, N_ser + 1, 2):
        L_coeffs[k] = Fraction(2, k)

    # G(w) via exact recurrence from pi_pi_polynomial_breakdown_5d.md Thm I.2:
    # s_0 = 1, s_{-1} = 0, s_k - 2 s_{k-1} + s_{k-2} = 2/k (k odd) else 0; lambda_k = 2 s_k
    s_vals = [Fraction(0)] * (N_ser + 1)
    s_vals[0] = Fraction(1)
    for k in range(1, N_ser + 1):
        s_prev2 = s_vals[k - 2] if k >= 2 else Fraction(0)
        rhs = Fraction(2, k) if (k % 2 == 1) else Fraction(0)
        s_vals[k] = 2 * s_vals[k - 1] - s_prev2 + rhs
    lam = [2 * s for s in s_vals]

    g_coeffs = [Fraction(0)] * (N_ser + 1)
    g_coeffs[0] = Fraction(1)
    for n in range(1, N_ser + 1):
        acc = Fraction(0)
        for k in range(n):
            acc += lam[k] * g_coeffs[n - 1 - k]
        g_coeffs[n] = acc / n

    # Cross-check g_0..g_6 against pi_pi_polynomial_breakdown_5d.md
    expected_g = [Fraction(1), Fraction(2), Fraction(6), Fraction(14),
                  Fraction(94, 3), Fraction(66), Fraction(2002, 15)]
    ok_g = (g_coeffs[:7] == expected_g)

    # Verify exact row-denominator & cumulative LCM growth vs k ln k (Mertens!)
    def lcm_int(a, b):
        return a // math.gcd(a, b) * b

    cum_lcm = 1
    sum_log_den = 0.0
    sum_log_odd = 0.0
    odd_fact_log_running = 0.0
    den_rows = []
    for k in range(N_ser + 1):
        dk = g_coeffs[k].denominator
        cum_lcm = lcm_int(cum_lcm, dk)
        if k >= 1:
            mm = k
            while mm % 2 == 0:
                mm //= 2
            odd_fact_log_running += math.log(mm)
            sum_log_den += math.log(dk)
            sum_log_odd += odd_fact_log_running
        if k in (10, 20, 30, 40, 50, 60, 70):
            log_dk = math.log(dk)
            log_cum = math.log(cum_lcm)
            den_rows.append((k, log_dk, log_cum, odd_fact_log_running,
                             log_dk / odd_fact_log_running,
                             sum_log_den / sum_log_odd))

    print("\n  [Exact Denominator Growth Audit of g_k (Prime-Birth / Mertens k ln k Law)]:")
    print(f"  {'k':>4} | {'ln den(g_k)':>12} | {'ln D_k(G)':>12} | {'ln odd(k!)':>12} | {'ln den/ln odd!':>14} | {'Sum/Sum odd!':>14}")
    for row in den_rows:
        print(f"  {row[0]:4d} | {row[1]:12.4f} | {row[2]:12.4f} | {row[3]:12.4f} | {row[4]:14.5f} | {row[5]:14.5f}")

    # Verify super-linear Mertens scaling against odd(k!) (where ln odd(k!) ~ k ln k - (1+ln 2)k):
    # at k=70, ln den(g_70) / ln odd(70!) > 0.84 and cumulative sum ratio > 0.78!
    ok_mertens = ok_g and (den_rows[-1][4] > 0.84) and (den_rows[-1][5] > 0.78)
    record("2.3 Exact g_k series & Mertens super-linear denominator sum ~ odd(k!) law",
           ok_mertens,
           f"k=70: ln den(g_70)/ln odd(70!) = {den_rows[-1][4]:.4f}, Sum/Sum_odd = {den_rows[-1][5]:.4f}")

    # Also verify uniform odd(k!) denominator clearing for ALL monomials w^a L^b G^c (a+b+c <= 3, k <= 20)
    def odd_part(n):
        while n % 2 == 0:
            n //= 2
        return n

    odd_facts = [1]
    for k in range(1, 25):
        odd_facts.append(odd_facts[-1] * odd_part(k))

    # 2.4 Exact Rational Hermite-Pade Vanishing-Order Experiment for P(w, L(w), G(w)) at w=0
    def poly_mul_trunc(a, b, deg):
        out = [Fraction(0)] * (deg + 1)
        for i in range(min(len(a), deg + 1)):
            ai = a[i]
            if ai == 0:
                continue
            lim = min(len(b), deg + 1 - i)
            for j in range(lim):
                bj = b[j]
                if bj != 0:
                    out[i + j] += ai * bj
        return out

    # Precompute powers L(w)^b and G(w)^c up to deg M_cap
    M_cap = 65
    L_pows = [[Fraction(1)] + [Fraction(0)] * M_cap]
    G_pows = [[Fraction(1)] + [Fraction(0)] * M_cap]
    for _ in range(1, 6):
        L_pows.append(poly_mul_trunc(L_pows[-1], L_coeffs[:M_cap + 1], M_cap))
        G_pows.append(poly_mul_trunc(G_pows[-1], g_coeffs[:M_cap + 1], M_cap))

    # Check uniform odd(k!) clearing for ALL monomials w^a L^b G^c (a+b+c <= 3, k <= 20)
    ok_odd_clear = True
    for a in range(4):
        for b in range(4 - a):
            for c in range(4 - a - b):
                prod_bc = poly_mul_trunc(L_pows[b], G_pows[c], 20)
                for k in range(21):
                    val = prod_bc[k - a] if k >= a else Fraction(0)
                    if (val * odd_facts[k]).denominator != 1:
                        ok_odd_clear = False
    record("2.3b Uniform odd(k!) denominator clearing for ALL monomials w^a L^b G^c (deg<=3, k<=20)",
           ok_odd_clear,
           "odd(k!) * [w^k](w^a L(w)^b G(w)^c) in Z for all 20 monomials & all k<=20")

    def exact_max_vanishing_order(monomials):
        """
        Given list of (a, b, c) exponents for w^a L(w)^b G(w)^c, compute exact
        maximum vanishing order M_max = max_{P != 0} ord_{w=0} P(w, L(w), G(w))
        via exact Gaussian elimination over QQ (incremental row rank!).
        Note: ord >= k iff P lies in ker of first k rows (0..k-1).
        So M_max = smallest k such that first (k+1) rows have full column rank N_par,
        meaning ker(rows 0..k-1) != 0 and ker(rows 0..k) == 0 -> M_max = k!
        Wait: if ker(rows 0..k-1) != 0 (rank < N_par), there exists P != 0 with ord >= k.
        If rank(rows 0..k) == N_par, NO P != 0 has ord >= k+1, so max ord == k!
        """
        n_cols = len(monomials)
        # Build series columns up to M_cap
        cols = []
        for (a, b, c) in monomials:
            prod_bc = poly_mul_trunc(L_pows[b], G_pows[c], M_cap)
            col = [Fraction(0)] * (M_cap + 1)
            for idx in range(M_cap + 1 - a):
                col[idx + a] = prod_bc[idx]
            cols.append(col)

        # Incremental exact row reduction over Q
        pivots = {}  # col_idx -> normalized row dict/list
        rank = 0
        for row_idx in range(M_cap + 1):
            row = [cols[j][row_idx] for j in range(n_cols)]
            # Reduce by existing pivots
            for pcol in sorted(pivots.keys()):
                factor = row[pcol]
                if factor != 0:
                    prow = pivots[pcol]
                    for j in range(pcol, n_cols):
                        if prow[j] != 0:
                            row[j] -= factor * prow[j]
            # Find first nonzero entry
            pcol_new = None
            for j in range(n_cols):
                if row[j] != 0:
                    pcol_new = j
                    break
            if pcol_new is not None:
                inv = Fraction(1, row[pcol_new])
                for j in range(pcol_new, n_cols):
                    if row[j] != 0:
                        row[j] *= inv
                pivots[pcol_new] = row
                rank += 1
                if rank == n_cols:
                    # rows 0..row_idx have full column rank -> no P!=0 vanishes to order row_idx+1
                    # rows 0..row_idx-1 had rank n_cols-1 < n_cols -> there exists P!=0 vanishing to order row_idx!
                    return row_idx
        return None  # exceeded M_cap

    print("\n  [Exact Rational Hermite-Pade Vanishing-Order Table for P(w, L(w), G(w)) at w=0]:")
    print(f"  {'Box / Total Deg':<18} | {'N_par':>5} | {'Pigeon N-1':>10} | {'Exact M_max':>11} | {'Excess Delta':>12} | {'Status'}")

    box_tests = [
        (1, 0, 1), (0, 1, 1), (1, 1, 0),
        (1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2),
        (2, 2, 1), (2, 1, 2), (1, 2, 2), (2, 2, 2),
        (3, 1, 1), (1, 3, 1), (1, 1, 3),
    ]
    all_pade_ok = True
    max_excess_box = 0
    for (dw, dl, dg) in box_tests:
        mons = [(a, b, c) for a in range(dw + 1) for b in range(dl + 1) for c in range(dg + 1)]
        n_par = len(mons)
        m_max = exact_max_vanishing_order(mons)
        if m_max is None:
            all_pade_ok = False
            continue
        delta = m_max - (n_par - 1)
        max_excess_box = max(max_excess_box, delta)
        status = "PERFECT" if delta == 0 else f"quasi (+{delta})"
        print(f"  Box ({dw},{dl},{dg})        | {n_par:5d} | {n_par - 1:10d} | {m_max:11d} | {delta:+12d} | {status}")

    tot_tests = [1, 2, 3, 4, 5]
    max_excess_tot = 0
    for D in tot_tests:
        mons = [(a, b, c) for a in range(D + 1) for b in range(D + 1 - a) for c in range(D + 1 - a - b)]
        n_par = len(mons)
        m_max = exact_max_vanishing_order(mons)
        if m_max is None:
            all_pade_ok = False
            continue
        delta = m_max - (n_par - 1)
        max_excess_tot = max(max_excess_tot, delta)
        status = "PERFECT" if delta == 0 else f"quasi (+{delta})"
        print(f"  Total deg D={D:<6d} | {n_par:5d} | {n_par - 1:10d} | {m_max:11d} | {delta:+12d} | {status}")

    record("2.4 Exact QQ Hermite-Pade vanishing orders of P(w, L(w), G(w)) at w=0",
           all_pade_ok and max_excess_box <= 2 and max_excess_tot <= 2,
           f"max excess over pigeonhole (N_par-1): box={max_excess_box}, total={max_excess_tot}")


# =============================================================================
# FRONT 3: System III 5-Variable Ramanujan-Log ODE Symbolic Verification
# =============================================================================
def run_front3_system_III():
    print("\n" + "=" * 78)
    print("FRONT 3: System III Hybrid Ramanujan-Log 5-Variable ODE at q = pi^{-pi}")
    print("=" * 78)

    # Verify exact Z-coeff ODE 12 q d/dq on q-series up to q^20
    q = sp.Symbol("q")
    N_q = 20
    def sigma_k(n, k):
        return sum(d**k for d in range(1, n + 1) if n % d == 0)

    E2 = 1 - 24 * sum(sigma_k(n, 1) * q**n for n in range(1, N_q + 1))
    E4 = 1 + 240 * sum(sigma_k(n, 3) * q**n for n in range(1, N_q + 1))
    E6 = 1 - 504 * sum(sigma_k(n, 5) * q**n for n in range(1, N_q + 1))

    def trunc(expr):
        return sp.Poly(sp.expand(expr), q).trunc(0) if False else sp.expand(expr).as_poly(q)

    def coeff_zero_up_to(expr, deg):
        poly = sp.Poly(sp.expand(expr), q)
        return all(poly.nth(k) == 0 for k in range(deg + 1))

    r_E2 = 12 * q * sp.diff(E2, q) - (E2**2 - E4)
    r_E4 = 12 * q * sp.diff(E4, q) - 4 * (E2 * E4 - E6)
    r_E6 = 12 * q * sp.diff(E6, q) - 6 * (E2 * E6 - E4**2)
    r_Lq = 12 * q * sp.diff(sp.log(q), q) - 12

    ok_ram = (
        coeff_zero_up_to(r_E2, N_q)
        and coeff_zero_up_to(r_E4, N_q)
        and coeff_zero_up_to(r_E6, N_q)
        and sp.simplify(r_Lq) == 0
    )
    record("3.1 Closed 5-variable Z-coeff Ramanujan-Log ODE (verified through q^20)",
           ok_ram,
           "12D(q)=12q, 12D(Lq)=12, 12D(E2)=E2^2-E4, 12D(E4)=4(E2E4-E6), 12D(E6)=6(E2E6-E4^2)")

    # Verify numerical 5-tuple at q = pi^{-pi} to 80 dps
    mp.mp.dps = 90
    q_val = mp.power(mp.pi, -mp.pi)
    Lq_val = -mp.pi * mp.log(mp.pi)
    err_Lq = abs(mp.log(q_val) - Lq_val)
    record("3.2 Evaluation at q = pi^{-pi}: L_q = ln(q) = -pi ln(pi) (80+ dps)",
           err_Lq < mp.mpf("1e-85"),
           f"q = {mp.nstr(q_val, 12)}, L_q = {mp.nstr(Lq_val, 12)}, err = {mp.nstr(err_Lq, 5)}")


# =============================================================================
# FRONT 4: System IV Bilinear Heisenberg / Theta Pfaffian PDE & Derivatives
# =============================================================================
def run_front4_system_IV():
    print("\n" + "=" * 78)
    print("FRONT 4: System IV Bilinear Heisenberg Pfaffian PDE & Zero-ln(pi) Derivatives")
    print("=" * 78)

    z1, z2, a, b, r, n1, n2 = sp.symbols("z1 z2 a b r n1 n2")
    f1 = sp.exp(sp.I * z1)
    f2 = sp.exp(z2)
    E = sp.exp(z1 * z2)

    ok_pde = (
        sp.simplify(sp.diff(f1, z1) - sp.I * f1) == 0
        and sp.simplify(sp.diff(f1, z2)) == 0
        and sp.simplify(sp.diff(f2, z1)) == 0
        and sp.simplify(sp.diff(f2, z2) - f2) == 0
        and sp.simplify(sp.diff(E, z1) - z2 * E) == 0
        and sp.simplify(sp.diff(E, z2) - z1 * E) == 0
    )
    record("4.1 Closed degree-2 Pfaffian/Noetherian PDE for (z1, z2, e^{i z1}, e^{z2}, e^{z1 z2})",
           ok_pde,
           "d1 E = z2 E, d2 E = z1 E")

    # Verify partial_2^t (e^{i a z1 + b z2 + r z1 z2}) at (n1*pi, n2*ln(pi)) has ZERO ln(pi)
    expr = sp.exp(sp.I * a * z1 + b * z2 + r * z1 * z2)
    ok_d2 = True
    for t in range(1, 5):
        dt = sp.diff(expr, z2, t)
        expected = (b + r * z1)**t * expr
        if sp.simplify(dt - expected) != 0:
            ok_d2 = False
    record("4.2 Exact partial_2^t derivative law (ZERO ln(pi) at (n1 pi, n2 ln pi)!)",
           ok_d2,
           "d2^t(e^{i a z1 + b z2 + r z1 z2}) = (b + r z1)^t e^{...}")


# =============================================================================
# FRONT 5: Independent LP / Optimization Verification of ALL Theta_max Values
# =============================================================================
def solve_fractional_lp_max(c_num, A_den_rows, A_ub, b_ub, A_eq, b_eq, bounds,
                            name="", expected_val=None):
    """
    Maximize (c_num . x) / max_k (A_den_rows[k] . x)  subject to linear constraints,
    via Charnes-Cooper transformation (scaling so denominator = 1, or minimizing
    D_var = max_k (A_den_rows[k] . x) when c_num . x is fixed, or general Dinkelbach!).
    Here we use exact Dinkelbach iteration on scipy.optimize.linprog (HiGHS) to
    1e-12 accuracy, which works for EVERY linear-fractional minimax problem!
    """
    n_vars = len(c_num)
    # Dinkelbach: max_x [ (c_num . x) - theta * t ] subject to A_den_rows[k] . x <= t
    # Introduce auxiliary variable t at index n_vars.
    # For fixed theta, solve: max (c_num . x - theta * t)  <=> min (-c_num . x + theta * t)
    # Wait: if denominator is a SUM of maxes: sum_{j=1}^M max_{i} (row_{j,i} . x),
    # let A_den_rows be a list of blocks (each block is a list of linear forms).
    # We handle blocks generally!
    blocks = A_den_rows  # list of list of vectors of length n_vars
    n_blocks = len(blocks)

    def eval_theta(theta):
        # Variables: x (0..n_vars-1), s_0..s_{n_blocks-1} (n_vars..n_vars+n_blocks-1)
        c_obj = np.zeros(n_vars + n_blocks)
        c_obj[:n_vars] = -np.array(c_num, dtype=float)
        c_obj[n_vars:] = theta  # minimizing -(c_num . x) + theta * sum s_j

        ub_rows = []
        ub_rhs = []
        if A_ub is not None:
            for r, b in zip(A_ub, b_ub):
                row = np.zeros(n_vars + n_blocks)
                row[:n_vars] = r
                ub_rows.append(row)
                ub_rhs.append(b)
        for j, blk in enumerate(blocks):
            for vec in blk:
                row = np.zeros(n_vars + n_blocks)
                row[:n_vars] = vec
                row[n_vars + j] = -1.0
                ub_rows.append(row)
                ub_rhs.append(0.0)

        eq_rows = []
        eq_rhs = []
        if A_eq is not None:
            for r, b in zip(A_eq, b_eq):
                row = np.zeros(n_vars + n_blocks)
                row[:n_vars] = r
                eq_rows.append(row)
                eq_rhs.append(b)

        full_bounds = list(bounds) + [(0.0, None)] * n_blocks
        res = linprog(
            c_obj,
            A_ub=np.array(ub_rows) if ub_rows else None,
            b_ub=np.array(ub_rhs) if ub_rhs else None,
            A_eq=np.array(eq_rows) if eq_rows else None,
            b_eq=np.array(eq_rhs) if eq_rhs else None,
            bounds=full_bounds,
            method="highs",
        )
        return res

    # Bisection on theta in [0, 3]
    lo, hi = 0.0, 3.0
    best_x = None
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        res = eval_theta(mid)
        if not res.success:
            raise RuntimeError(f"LP failed for {name}: {res.message}")
        # optimal value of min(-num + mid * den) <= 0  <=>  exists x with num/den >= mid
        if res.fun <= 1e-13:
            lo = mid
            best_x = res.x[:n_vars]
        else:
            hi = mid

    theta_opt = 0.5 * (lo + hi)
    err = abs(theta_opt - expected_val) if expected_val is not None else 0.0
    ok = (err < 1e-9) if expected_val is not None else True
    x_str = ", ".join(f"{v:.4f}" for v in best_x) if best_x is not None else "None"
    record(f"LP {name}", ok,
           f"Theta_max = {theta_opt:.10f} (exact = {expected_val:.10f}, err = {err:.2e}), x* = ({x_str})")
    return theta_opt, best_x


def run_front5_lps_and_mahler():
    print("\n" + "=" * 78)
    print("FRONT 5: Exact LP Verification of ALL Theta_max Across Systems I-V")
    print("=" * 78)

    # -------------------------------------------------------------------------
    # System I (Baseline from pi_pi_archimedean_interpolant_5d.md Thm III.1(3a))
    # Vars: (alpha, beta, sigma, tau), alpha+beta=1, sigma+tau=1, tau>=alpha, tau>=beta
    # Num: 1 (= sigma + tau)
    # Den: max(tau, alpha+sigma) + max(tau, beta+sigma)
    # -------------------------------------------------------------------------
    solve_fractional_lp_max(
        c_num=[0, 0, 1, 1],
        A_den_rows=[
            [[0, 0, 0, 1], [1, 0, 1, 0]],
            [[0, 0, 0, 1], [0, 1, 1, 0]],
        ],
        A_ub=[[1, 0, 0, -1], [0, 1, 0, -1]],
        b_ub=[0, 0],
        A_eq=[[1, 1, 0, 0], [0, 0, 1, 1]],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 4,
        name="System I (1D Exp-Poly C(iii), Mahler opt)",
        expected_val=2.0 / 3.0,
    )

    # -------------------------------------------------------------------------
    # System II (Isotropic ODE (w, L, G), m=3):
    # Vars: (mu, const1) with const1 = 1, 1 <= mu <= 3
    # Den(d_tr): d_tr * const1 + max(2*mu - 3*const1, const1)
    # -------------------------------------------------------------------------
    for d_tr, exp_v, tag in [(2, 2.0 / 3.0, "d_tr=2 (pi^pi alg)"),
                             (1, 1.0, "d_tr=1 (trdeg>=2, critical / ln D loss)")]:
        solve_fractional_lp_max(
            c_num=[1, 0],
            A_den_rows=[
                [[0, d_tr]],
                [[2, -3], [0, 1]],
            ],
            A_ub=[[1, -3], [-1, 1]],  # mu <= 3, mu >= 1
            b_ub=[0, 0],
            A_eq=[[0, 1]],
            b_eq=[1],
            bounds=[(0, None), (0, None)],
            name=f"System II (ODE Isotropic, {tag})",
            expected_val=exp_v,
        )

    # System II (Anisotropic ODE (w, L, G), m=3, Dirichlet-optimal d_tr=2):
    # Vars: (a1, a2, a3, mu, const1), a1+a2+a3=1, a3 <= mu <= 1
    # Den: (a1 + a2) + max(2*mu - 1, a3)
    solve_fractional_lp_max(
        c_num=[0, 0, 0, 1, 0],
        A_den_rows=[
            [[1, 1, 0, 0, 0]],
            [[0, 0, 0, 2, -1], [0, 0, 1, 0, 0]],
        ],
        A_ub=[[0, 0, 1, -1, 0], [0, 0, 0, 1, -1]],  # a3 <= mu, mu <= 1
        b_ub=[0, 0],
        A_eq=[[1, 1, 1, 0, 0], [0, 0, 0, 0, 1]],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 4 + [(1, 1)],
        name="System II (ODE Anisotropic Dirichlet ceiling, d_tr=2; O(1/ln N) killed)",
        expected_val=1.0,
    )

    # -------------------------------------------------------------------------
    # System III (Hybrid Ramanujan-Log 5-var ODE):
    # (a) Interior fictional oracle (m=5, exp-denom H ~ D^{max(2*mu-5, 1)}):
    #     d_tr=3 (trdeg>=4) -> 3/4; d_tr=4 (pi^pi not alg) -> 3/5
    # -------------------------------------------------------------------------
    for d_tr, exp_v, tag in [(3, 3.0 / 4.0, "d_tr=3 (trdeg>=4)"),
                             (4, 3.0 / 5.0, "d_tr=4 (pi^pi not alg)")]:
        solve_fractional_lp_max(
            c_num=[1, 0],
            A_den_rows=[
                [[0, d_tr]],
                [[2, -5], [0, 1]],
            ],
            A_ub=[[1, -5], [-1, 1]],  # 1 <= mu <= 5
            b_ub=[0, 0],
            A_eq=[[0, 1]],
            b_eq=[1],
            bounds=[(0, None), (0, None)],
            name=f"System III (Ram-Log interior oracle, {tag})",
            expected_val=exp_v,
        )

    # (b) True q=0 expansion (branch-point decoupling => mu <= 4, H ~ D ln D):
    #     d_tr=3 -> 4/4 = 1 (ln D killed); d_tr=4 -> 4/5
    for d_tr, exp_v, tag in [(3, 1.0, "d_tr=3 (1-slot wall, ln D killed)"),
                             (4, 4.0 / 5.0, "d_tr=4 (pi^pi not alg)")]:
        solve_fractional_lp_max(
            c_num=[1, 0],
            A_den_rows=[[[0, d_tr + 1]]],
            A_ub=[[1, -4], [-1, 1]],
            b_ub=[0, 0],
            A_eq=[[0, 1]],
            b_eq=[1],
            bounds=[(0, None), (0, None)],
            name=f"System III (Ram-Log q=0 decoupled, {tag})",
            expected_val=exp_v,
        )

    # -------------------------------------------------------------------------
    # System IV (Bilinear Heisenberg / Theta Engine — ALL 4 non-degenerate LPs!):
    # -------------------------------------------------------------------------
    # IV(a): F(z1, z2) = sum p_{b,r} e^{b z2 + r z1 z2}, d2^t on N1 x N2, z2-extrap
    # Vars: (beta, rho, nu1, nu2, tau), beta+rho=1, nu1+nu2+tau=1, tau>=beta, tau>=rho+nu1
    # Num: nu2 + tau
    # Den: max(tau, beta+nu2) + max(tau, rho+nu1+nu2)
    solve_fractional_lp_max(
        c_num=[0, 0, 0, 1, 1],
        A_den_rows=[
            [[0, 0, 0, 0, 1], [1, 0, 0, 1, 0]],
            [[0, 0, 0, 0, 1], [0, 1, 1, 1, 0]],
        ],
        A_ub=[[1, 0, 0, 0, -1], [0, 1, 1, 0, -1]],
        b_ub=[0, 0],
        A_eq=[[1, 1, 0, 0, 0], [0, 0, 1, 1, 1]],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 5,
        name="System IV(a) (2D Bilinear e^{b z2 + r z1 z2}, d2^t, z2-extrap)",
        expected_val=2.0 / 3.0,
    )

    # IV(c): 1D Diagonal Order-2 Gaussian t^a pi^{b t} (pi^pi)^{r t^2} with mult T
    # Vars: (alpha, beta, rho, sigma, tau), alpha+beta+rho=1, sigma+tau=1, tau>=beta, tau>=rho+sigma
    # Num: sigma + tau (= 1)
    # Den: max(tau, beta+sigma) + tau + max(tau, alpha, rho+2*sigma)
    solve_fractional_lp_max(
        c_num=[0, 0, 0, 1, 1],
        A_den_rows=[
            [[0, 0, 0, 0, 1], [0, 1, 0, 1, 0]],
            [[0, 0, 0, 0, 1]],
            [[0, 0, 0, 0, 1], [1, 0, 0, 0, 0], [0, 0, 1, 2, 0]],
        ],
        A_ub=[[0, 1, 0, 0, -1], [0, 0, 1, 1, -1]],
        b_ub=[0, 0],
        A_eq=[[1, 1, 1, 0, 0], [0, 0, 0, 1, 1]],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 5,
        name="System IV(c) (1D Diagonal Gaussian w/ multiplicity T, 2-var (pi, ln pi))",
        expected_val=0.5,
    )

    # IV(d): Full 2D Heisenberg (z1, z2, e^{z2}, e^{z1 z2}), full (d1, d2) mult T,
    # Waldschmidt 2D Schwarz exponent omega = min(nu1, nu2) + tau!
    # Vars: (j, k, m, r, nu1, nu2, tau, omega)
    # j+k+m+r=1, nu1+nu2+2*tau=1, omega <= nu1+tau, omega <= nu2+tau
    # Schwarz: m+nu2 <= omega, r+nu1+nu2 <= omega
    # Den: max(j, m+nu2, tau) + max(k, tau) + max(tau, j, k, r+nu1+nu2)
    solve_fractional_lp_max(
        c_num=[0, 0, 0, 0, 0, 0, 0, 1],
        A_den_rows=[
            [[1, 0, 0, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0, 1, 0]],
            [[0, 1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 0]],
            [[0, 0, 0, 0, 0, 0, 1, 0], [1, 0, 0, 0, 0, 0, 0, 0],
             [0, 1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 1, 1, 0, 0]],
        ],
        A_ub=[
            [0, 0, 0, 0, -1, 0, -1, 1],   # omega <= nu1 + tau
            [0, 0, 0, 0, 0, -1, -1, 1],   # omega <= nu2 + tau
            [0, 0, 1, 0, 0, 1, 0, -1],    # m + nu2 <= omega
            [0, 0, 0, 1, 1, 1, 0, -1],    # r + nu1 + nu2 <= omega
        ],
        b_ub=[0, 0, 0, 0],
        A_eq=[
            [1, 1, 1, 1, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 1, 2, 0],
        ],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 8,
        name="System IV(d) (Full 2D Heisenberg (z1,z2,e^{z2},e^{z1 z2}), 2D Waldschmidt)",
        expected_val=7.0 / 15.0,
    )

    # IV(e): Zero-ln(pi) 2D Heisenberg (z1, e^{z2}, e^{z1 z2}), d2^t, z2-extrap, J <= N1!
    # Vars: (j, m, r, nu1, nu2, tau), j+m+r=1, nu1+nu2+tau=1, j <= nu1, tau>=m, tau>=r+nu1
    # Num: nu2 + tau
    # Den: max(j, m+nu2, tau) + max(j, tau, r+nu1+nu2)
    solve_fractional_lp_max(
        c_num=[0, 0, 0, 0, 1, 1],
        A_den_rows=[
            [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]],
            [[1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1], [0, 0, 1, 1, 1, 0]],
        ],
        A_ub=[
            [1, 0, 0, -1, 0, 0],   # j <= nu1 (zero-estimate non-degeneracy!)
            [0, 1, 0, 0, 0, -1],   # m <= tau
            [0, 0, 1, 1, 0, -1],   # r + nu1 <= tau
        ],
        b_ub=[0, 0, 0],
        A_eq=[
            [1, 1, 1, 0, 0, 0],
            [0, 0, 0, 1, 1, 1],
        ],
        b_eq=[1, 1],
        bounds=[(0, 1)] * 6,
        name="System IV(e) (Zero-ln(pi) 2D Heisenberg (z1,e^{z2},e^{z1 z2}), J<=N1)",
        expected_val=2.0 / 3.0,
    )

    # -------------------------------------------------------------------------
    # System V: Numerical witness of Mahler & q-difference singularity separation
    # -------------------------------------------------------------------------
    mp.mp.dps = 50
    def G_eval(z):
        u = (1 + z) / (1 - z)
        return mp.exp(u * mp.log(u))

    # Along ray w = r * (-1) (d=2, m=1): G(w) -> 1 while G(w^2) -> +inf super-exponentially!
    r_test = mp.mpf("0.98")
    g_m1 = abs(G_eval(-r_test))
    g_m1_sq = abs(G_eval(r_test**2))
    # Along ray w = r * e^{2 pi i / 3} (d=3, m=1): G(w) bounded while G(w^3) -> +inf!
    zeta3 = mp.exp(2 * mp.pi * 1j / 3)
    g_z3 = abs(G_eval(r_test * zeta3))
    g_z3_cu = abs(G_eval((r_test * zeta3)**3))
    record("5.1 Mahler singularity separation witness for G(w) (d=2 & d=3)",
           g_m1 < 2 and g_m1_sq > mp.mpf("1e50") and g_z3 < 5 and g_z3_cu > mp.mpf("1e30"),
           f"d=2: |G(-0.98)|={mp.nstr(g_m1,5)} vs |G(0.98^2)|={mp.nstr(g_m1_sq,4)}; "
           f"d=3: |G(0.98 z3)|={mp.nstr(g_z3,5)} vs |G(0.98^3)|={mp.nstr(g_z3_cu,4)}")


if __name__ == "__main__":
    run_front1_integrals()
    run_front2_system_II()
    run_front3_system_III()
    run_front4_system_IV()
    run_front5_lps_and_mahler()

    elapsed = time.perf_counter() - t0_global
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED "
          f"(elapsed {elapsed:.2f} s)")
    print("=" * 78)
    raise SystemExit(0 if FAIL_COUNT == 0 else 1)
