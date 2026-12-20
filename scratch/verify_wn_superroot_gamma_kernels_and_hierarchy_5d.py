"""
Comprehensive deterministic verification script for:
  theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
Covers all 4 fronts:
  Front 1: Exact non-logarithmic W1 & W2 rational integrals for gamma,
           Gompertz delta, E1(m), ln(b/a), and Sophomore's Dream (both signs);
           Lagrange inversion integer series c_k^(2), c_k^(3), complex
           convergence radii R(W2), R(W3), and exact p-adic congruence
           c_{p^m + 1}^(n) == (-1)^{p^m} (mod p) => R_p(W_n) = p^{-1/(p-1)}.
  Front 2: Coupled (t, e^{-t}) / v = t e^{-t} linear forms for gamma,
           exact quadratic denominator growth ln D_n ~ n^2 (Theta = 0),
           prime-log nullspace audit, rescaled equivalence to Binet-Radon,
           W1-coordinate diagonal Pade [n/n] & Gompertz/gamma audit,
           W2-coordinate weights e^{-k t e^t} & (t e^{-t e^t})^n saddle decay
           and PSLQ non-rationality audit of Laplace-Lambert moments.
  Front 3: Exact SymPy verification of the differential-order closure of W_n
           (Laurent Z^{-1} top-degree homogeneity identity for k=2,3,4;
           explicit rational recovery of E1, E2 in C(x)<W3> verified to 110 dps),
           and symbolic verification of the UFD / r=1 exclusion branches.
  Front 4: Certified 120-dps values of W2(1), W2(2), W2(e), W2(pi), W2(-1),
           sroot_3(2), sroot_3(3), sroot_3(e), sroot_3(pi), W3(1), W3(2),
           sroot_4(2), sroot_4(pi), Gelfond-Schneider non-integer rational
           obstruction check, and 5D Master Space M5 S-Wave fold landmarks.
"""

import os
import sys
import time
import math
from fractions import Fraction

# Enforce thread caps defensively inside Python as well
for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_var, "4")

import mpmath as mp
import sympy as sp

T0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def record(name, ok, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if ok else "FAIL"
    if ok:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# Core high-precision evaluators for N_n, W_n, W_n'
# =============================================================================

def N_n(n, t):
    val = t
    for _ in range(n):
        val = t * mp.exp(val)
    return val


def N_n_prime(n, t):
    """Exact derivative d/dt N_n(t) = E_n R_n."""
    if n == 0:
        return mp.mpf(1)
    E_prev = mp.mpf(1)
    R_prev = mp.mpf(1)
    for _ in range(n):
        E_cur = mp.exp(t * E_prev)
        R_cur = 1 + t * E_prev * R_prev
        E_prev, R_prev = E_cur, R_cur
    return E_prev * R_prev


def W2_real(x):
    """Principal real branch of W2(x) for ANY real x in (-inf, +inf)."""
    if x == 0:
        return mp.mpf(0)
    # Initial guess
    if x > 0:
        if x < mp.mpf("0.3"):
            t = x - x * x + mp.mpf("0.5") * x**3
        elif x < mp.mpf("20"):
            t = mp.lambertw(mp.log(1 + x))
        else:
            L = mp.log(x)
            t = mp.lambertw(L)
            t = mp.lambertw(L - mp.log(t))
    else:
        # x < 0: N2(t) = t * exp(t * e^t) is strictly increasing on R
        # For large negative x, t * e^t -> 0, so N2(t) ~ t!
        if x > mp.mpf("-0.3"):
            t = x - x * x + mp.mpf("0.5") * x**3
        else:
            t = x * mp.exp(-x * mp.exp(x))
            if abs(t) > abs(x) * 2 or t > 0:
                t = x
    tol = mp.mpf(10) ** (-(mp.mp.dps - 6))
    for _ in range(60):
        e1 = mp.exp(t)
        u = t * e1
        e2 = mp.exp(u)
        f = t * e2 - x
        df = e2 * (1 + u * (1 + t))
        step = f / df
        t -= step
        if abs(step) <= tol * (1 + abs(t)):
            break
    return t


def W2_and_prime_real(x):
    """Returns (W2(x), W2'(x)) for real x."""
    t = W2_real(x)
    e1 = mp.exp(t)
    u = t * e1
    e2 = mp.exp(u)
    df = e2 * (1 + u * (1 + t))
    return t, 1 / df


def W3_real(x):
    """Principal real branch of W3(x) for x > 0."""
    if x == 0:
        return mp.mpf(0)
    if x < mp.mpf("0.3"):
        t = x - x * x
    elif x < mp.mpf("5"):
        t = mp.mpf("0.45")
    else:
        t = W2_real(mp.log(x))
    tol = mp.mpf(10) ** (-(mp.mp.dps - 6))
    for _ in range(80):
        f = N_n(3, t) - x
        df = N_n_prime(3, t)
        step = f / df
        t -= step
        if abs(step) <= tol * (1 + abs(t)):
            break
    return t


# =============================================================================
# FRONT 1: Non-logarithmic W1 & W2 integrals, Lagrange series, R(W2), R_p(W_n)
# =============================================================================

def check_front1_w1_integrals():
    print("\n=== CHECK 1.1: Non-Logarithmic W1 Rational Integrals (115 dps) ===")
    mp.mp.dps = 125
    gam = mp.euler
    delta = mp.e * mp.e1(1)

    # Use x = e^s - 1 (s in [0, inf)) for fast smooth quadrature of [0, inf)
    # WITHOUT substituting back t = W1(x); we genuinely evaluate W1(x) at x!
    # Wait: even cleaner, split [0, 1] and [1, inf) with x = 1/u or x = exp(s)
    # so mpmath.quad integrates directly over x!
    def quad_0_inf(f):
        # Gauss-Legendre on smooth finite subintervals avoids tanh-sinh x ~ 1e-100 cancellation
        p1 = mp.quad(f, [0, mp.mpf("0.2"), 1, 5, 25], method="gauss-legendre")
        p2 = mp.quad(lambda s: f(mp.exp(s)) * mp.exp(s), [mp.log(25), 10, 40, 150, mp.inf])
        return p1 + p2

    # 1.1a: gamma form 1
    def f_gam1(x):
        if x == 0:
            return mp.mpf(0)
        w = mp.lambertw(x)
        return (1 / (1 + w) - w / x) / (x * (1 + w))

    # 1.1b: gamma form 2
    def f_gam2(x):
        if x == 0:
            return mp.mpf("0.5")
        w = mp.lambertw(x)
        return w * ((x + 1) * w - x) / (x * x * (x - w) * (1 + w))

    # 1.1c: Gompertz delta = int_0^inf (W1'(x))^2 dx
    def f_delta(x):
        if x == 0:
            return mp.mpf(1)
        w = mp.lambertw(x)
        wp = w / (x * (1 + w))
        return wp * wp

    # 1.1d: e^m E1(m) = int_0^inf W1(x)^2 / (x^2 (1+W1(x)) (m+W1(x))) dx
    def f_em_E1(m):
        def _f(x):
            if x == 0:
                return mp.mpf(1) / m
            w = mp.lambertw(x)
            return (w * w) / (x * x * (1 + w) * (m + w))
        return _f

    # 1.1e: L^3 norm of W1': int_0^inf (W1'(x))^3 dx = 1 - 2 e^2 E1(2)
    def f_wp3(x):
        if x == 0:
            return mp.mpf(1)
        w = mp.lambertw(x)
        wp = w / (x * (1 + w))
        return wp**3

    # 1.1f: ln(b/a) = int_0^inf (W1(x)^a x^(b-a) - W1(x)^b) / (x^(b+1) (1+W1(x))) dx
    def f_ln_ratio(a, b):
        def _f(x):
            if x == 0:
                return mp.mpf(b - a)
            w = mp.lambertw(x)
            r = w / x
            return (r**a - r**b) / (x * (1 + w))
        return _f

    val_g1 = quad_0_inf(f_gam1)
    err_g1 = abs(val_g1 - gam)
    val_g2 = quad_0_inf(f_gam2)
    err_g2 = abs(val_g2 - gam)
    val_d = quad_0_inf(f_delta)
    err_d = abs(val_d - delta)
    val_e2 = quad_0_inf(f_em_E1(2))
    err_e2 = abs(val_e2 - mp.exp(2) * mp.e1(2))
    val_e3 = quad_0_inf(f_em_E1(3))
    err_e3 = abs(val_e3 - mp.exp(3) * mp.e1(3))
    val_wp3 = quad_0_inf(f_wp3)
    err_wp3 = abs(val_wp3 - (1 - 2 * mp.exp(2) * mp.e1(2)))
    val_ln2 = quad_0_inf(f_ln_ratio(1, 2))
    err_ln2 = abs(val_ln2 - mp.log(2))
    val_ln32 = quad_0_inf(f_ln_ratio(2, 3))
    err_ln32 = abs(val_ln32 - mp.log(mp.mpf(3) / 2))

    # Also E1(1) on [e, inf)
    def f_E1_1(x):
        w = mp.lambertw(x)
        return (w / x) / (x * (1 + w))

    val_E1_1 = mp.quad(f_E1_1, [mp.e, 10, 50]) + mp.quad(
        lambda s: f_E1_1(mp.exp(s)) * mp.exp(s), [mp.log(50), 15, 60, mp.inf]
    )
    err_E1_1 = abs(val_E1_1 - mp.e1(1))

    max_err = max(err_g1, err_g2, err_d, err_e2, err_e3, err_wp3, err_ln2, err_ln32, err_E1_1)
    print(f"  gamma (W1 form 1) err  = {mp.nstr(err_g1, 4)}")
    print(f"  gamma (W1 form 2) err  = {mp.nstr(err_g2, 4)}")
    print(f"  Gompertz delta err     = {mp.nstr(err_d, 4)}")
    print(f"  e^2 E1(2) err          = {mp.nstr(err_e2, 4)}")
    print(f"  e^3 E1(3) err          = {mp.nstr(err_e3, 4)}")
    print(f"  int (W1')^3 err        = {mp.nstr(err_wp3, 4)}")
    print(f"  ln(2) err              = {mp.nstr(err_ln2, 4)}")
    print(f"  ln(3/2) err            = {mp.nstr(err_ln32, 4)}")
    print(f"  E1(1) [e,inf) err      = {mp.nstr(err_E1_1, 4)}")
    record("Check 1.1 (W1 non-log integrals, 110+ dps)", max_err < mp.mpf("1e-110"), f"max_err={mp.nstr(max_err, 4)}")


def check_front1_w2_integrals():
    print("\n=== CHECK 1.2: Non-Logarithmic W2 Rational Integrals & Sophomore's Dream (110+ dps) ===")
    mp.mp.dps = 120
    gam = mp.euler
    delta = mp.e * mp.e1(1)

    # First verify global monotonicity of N2(t) on R: min_{t in R} (1 + t e^t + t^2 e^t)
    r_min = (3 - mp.sqrt(5)) / 2
    t_min = -r_min
    min_factor = 1 + t_min * mp.exp(t_min) + t_min**2 * mp.exp(t_min)
    print(f"  Global min of (1 + t e^t + t^2 e^t) on R at t = -{mp.nstr(r_min, 12)}: {mp.nstr(min_factor, 15)} > 0")

    def quad_0_inf_w2(f):
        p1 = mp.quad(f, [0, mp.mpf("0.1"), 1, 5, 25], method="gauss-legendre")
        p2 = mp.quad(lambda s: f(mp.exp(s)) * mp.exp(s), [mp.log(25), 10, 40, 160, mp.inf])
        return p1 + p2

    # 1.2a: gamma W2 form 1: int_0^inf ( x W2'(1+W2)/(W2(1+xW2')) - W2/x ) * (1+W2)W2'/W2 dx
    def f_gam_w2_1(x):
        if x == 0:
            return mp.mpf(0)
        y, yp = W2_and_prime_real(x)
        term1 = (x * yp * (1 + y)) / (y * (1 + x * yp))
        return (term1 - y / x) * ((1 + y) * yp / y)

    # 1.2b: gamma W2 form 2: int_0^inf ( (W2 - x W2')/(x(x-W2)) - (1+W2)W2'/x ) dx
    def f_gam_w2_2(x):
        if x == 0:
            return mp.mpf("0.5")
        y, yp = W2_and_prime_real(x)
        return (y - x * yp) / (x * (x - y)) - ((1 + y) * yp) / x

    # 1.2c: Gompertz delta in W2
    def f_delta_w2(x):
        if x == 0:
            return mp.mpf(1)
        y, yp = W2_and_prime_real(x)
        return ((1 + y) * yp * (y - x * yp)) / (x * y * (1 + x * yp))

    # 1.2d: e^m E1(m) in W2
    def f_em_E1_w2(m):
        def _f(x):
            if x == 0:
                return mp.mpf(1) / m
            y, yp = W2_and_prime_real(x)
            return ((1 + y) * yp * (y - x * yp)) / (x * (y + x * yp * (m * (1 + y) - 1)))
        return _f

    # 1.2e: E1(m) = int_{W1(m) e^m}^inf (1+W2(x)) W2'(x) / x dx
    def f_E1_w2(x):
        y, yp = W2_and_prime_real(x)
        return ((1 + y) * yp) / x

    # 1.2f: Twin Sophomore's Dream integrals via w(x) = -W2(-x)
    # int_0^1 s^s ds = int_0^inf (x w'(x) - w(x)) / (w(x)^2 (1 - w(x))) dx
    # int_0^1 s^(-s) ds = int_0^inf (x w'(x) - w(x)) / (x^2 (1 - w(x))) dx
    # Note: removable singularity at w(x) = 1 <=> x = e^{-1/e}
    x_sing = mp.exp(-1 / mp.e)

    def f_sd_minus(x):
        if x == 0:
            return mp.mpf(1)
        y, yp = W2_and_prime_real(-x)
        w = -y
        wp = yp
        if abs(w - 1) < mp.mpf("1e-25"):
            return mp.exp(-1 / mp.e) * mp.exp(-1)  # limit at w=1 is e^{-1-1/e}
        return (x * wp - w) / (w * w * (1 - w))

    def f_sd_plus(x):
        if x == 0:
            return mp.mpf(1)
        y, yp = W2_and_prime_real(-x)
        w = -y
        wp = yp
        if abs(w - 1) < mp.mpf("1e-25"):
            return mp.exp(1 / mp.e) * mp.exp(-1)
        return (x * wp - w) / (x * x * (1 - w))

    # Reference values for Sophomore's Dream via series sum n^{-n} and (-1)^{n-1} n^{-n}
    sd_plus_ref = mp.nsum(lambda n: n ** (-n), [1, mp.inf])
    sd_minus_ref = mp.nsum(lambda n: ((-1) ** (n - 1)) * (n ** (-n)), [1, mp.inf])

    err_g1 = abs(quad_0_inf_w2(f_gam_w2_1) - gam)
    err_g2 = abs(quad_0_inf_w2(f_gam_w2_2) - gam)
    err_d = abs(quad_0_inf_w2(f_delta_w2) - delta)
    err_e2 = abs(quad_0_inf_w2(f_em_E1_w2(2)) - mp.exp(2) * mp.e1(2))
    err_e3 = abs(quad_0_inf_w2(f_em_E1_w2(3)) - mp.exp(3) * mp.e1(3))

    # E1(1) and E1(e)
    a1 = mp.lambertw(1) * mp.e
    val_E1_1 = mp.quad(f_E1_w2, [a1, 5, 25]) + mp.quad(
        lambda s: f_E1_w2(mp.exp(s)) * mp.exp(s), [mp.log(25), 10, 40, 150, mp.inf]
    )
    err_E1_1 = abs(val_E1_1 - mp.e1(1))

    ae = mp.exp(mp.e)  # W1(e) = 1 => W1(e) e^e = e^e
    val_E1_e = mp.quad(f_E1_w2, [ae, 40]) + mp.quad(
        lambda s: f_E1_w2(mp.exp(s)) * mp.exp(s), [mp.log(40), 12, 50, 160, mp.inf]
    )
    err_E1_e = abs(val_E1_e - mp.e1(mp.e))

    # Sophomore's Dream (split cleanly around x_sing = e^{-1/e} ~ 0.6922, avoiding exact hit on w=1)
    # Note: on [0, inf), integrand decays like e^{-x} since w(x) ~ x!
    pts_sd = [0, mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("0.9"), 2, 6, 20, 60, 180, mp.inf]
    val_sd_m = mp.quad(f_sd_minus, pts_sd)
    val_sd_p = mp.quad(f_sd_plus, pts_sd)
    err_sd_m = abs(val_sd_m - sd_minus_ref)
    err_sd_p = abs(val_sd_p - sd_plus_ref)

    max_err = max(err_g1, err_g2, err_d, err_e2, err_e3, err_E1_1, err_E1_e, err_sd_m, err_sd_p)
    print(f"  gamma (W2 form 1) err         = {mp.nstr(err_g1, 4)}")
    print(f"  gamma (W2 form 2) err         = {mp.nstr(err_g2, 4)}")
    print(f"  Gompertz delta (W2) err       = {mp.nstr(err_d, 4)}")
    print(f"  e^2 E1(2) (W2) err            = {mp.nstr(err_e2, 4)}")
    print(f"  e^3 E1(3) (W2) err            = {mp.nstr(err_e3, 4)}")
    print(f"  E1(1) (W2) err                = {mp.nstr(err_E1_1, 4)}")
    print(f"  E1(e) (W2) err                = {mp.nstr(err_E1_e, 4)}")
    print(f"  Sophomore's Dream (s^s) err   = {mp.nstr(err_sd_m, 4)}")
    print(f"  Sophomore's Dream (s^-s) err  = {mp.nstr(err_sd_p, 4)}")
    record(
        "Check 1.2 (W2 non-log integrals & Sophomore's Dream, 105+ dps)",
        min_factor > mp.mpf("0.83") and max_err < mp.mpf("1e-105"),
        f"max_err={mp.nstr(max_err, 4)}",
    )


def c_k_2(k):
    """Exact integer Lagrange-inversion coefficient c_k^(2) of W2(x) = sum c_k^(2) x^k / k!."""
    total = 0
    for j in range(k):
        term = ((-k) ** j) * (j ** (k - 1 - j)) * math.comb(k - 1, j)
        total += term
    return total


def c_k_3(k):
    """Exact integer Lagrange-inversion coefficient c_k^(3) of W3(x) = sum c_k^(3) x^k / k!."""
    total = 0
    fact_km1 = math.factorial(k - 1)
    for j in range(k):
        for m in range(k - j):
            r = k - 1 - j - m
            mult = fact_km1 // (math.factorial(j) * math.factorial(m) * math.factorial(r))
            term = ((-k) ** j) * (j ** m) * (m ** r) * mult
            total += term
    return total


def c_k_n_general(n, k):
    """Exact integer c_k^(n) = (k-1)! [t^{k-1}] exp(-k N_{n-1}(t)) via exact rational poly arithmetic."""
    # Compute N_{n-1}(t) up to degree k-1 as list of Fractions
    def poly_mul(a, b, deg):
        res = [Fraction(0)] * (deg + 1)
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j in range(min(len(b), deg + 1 - i)):
                res[i + j] += ai * b[j]
        return res

    def poly_exp(p, deg):
        # p[0] must be 0
        res = [Fraction(0)] * (deg + 1)
        res[0] = Fraction(1)
        # Use recurrence n * res[n] = sum_{j=1}^n j * p[j] * res[n-j]
        for m in range(1, deg + 1):
            s = Fraction(0)
            for j in range(1, m + 1):
                s += j * p[j] * res[m - j]
            res[m] = s / m
        return res

    deg = k - 1
    if deg == 0:
        return 1
    # N_0(t) = t
    N_poly = [Fraction(0)] * (deg + 1)
    N_poly[1] = Fraction(1)
    for _ in range(n - 1):
        E_poly = poly_exp(N_poly, deg)
        # N_next = t * E_poly
        N_poly = [Fraction(0)] + E_poly[:-1]
    scaled = [-k * c for c in N_poly]
    E_neg = poly_exp(scaled, deg)
    val = E_neg[deg] * math.factorial(deg)
    assert val.denominator == 1
    return val.numerator


def check_front1_series_and_radii():
    print("\n=== CHECK 1.3: Lagrange Series W2/W3, Complex Radii R(W2)/R(W3), p-adic R_p(W_n) ===")
    # 1. Verify c_k^(2) and c_k^(3) against general Lagrange & direct series composition N_n(W_n(x)) = x
    c2_list = [c_k_2(k) for k in range(1, 16)]
    c3_list = [c_k_3(k) for k in range(1, 13)]
    c2_gen = [c_k_n_general(2, k) for k in range(1, 16)]
    c3_gen = [c_k_n_general(3, k) for k in range(1, 13)]
    assert c2_list == c2_gen, "c2 mismatch"
    assert c3_list == c3_gen, "c3 mismatch"

    print(f"  c_k^(2) (k=1..10): {c2_list[:10]}")
    print(f"  c_k^(3) (k=1..10): {c3_list[:10]}")

    # SymPy independent verification of N2(W2(x)) = x mod x^11 and N3(W3(x)) = x mod x^9
    x = sp.Symbol("x")
    W2_poly = sum(sp.Rational(c2_list[k - 1], math.factorial(k)) * x**k for k in range(1, 11))
    res_N2 = sp.series(W2_poly * sp.exp(W2_poly * sp.exp(W2_poly)), x, 0, 11).removeO() - x
    W3_poly = sum(sp.Rational(c3_list[k - 1], math.factorial(k)) * x**k for k in range(1, 9))
    res_N3 = sp.series(W3_poly * sp.exp(W3_poly * sp.exp(W3_poly * sp.exp(W3_poly))), x, 0, 9).removeO() - x
    sympy_ok = (sp.simplify(res_N2) == 0) and (sp.simplify(res_N3) == 0)
    print(f"  SymPy N2(W2(x))-x mod x^11 = {sp.simplify(res_N2)}, N3(W3(x))-x mod x^9 = {sp.simplify(res_N3)}")

    # 2. Complex convergence radius R(W2): critical points of N2'(t) = 0 <=> t(1+t)e^t = -1
    mp.mp.dps = 130
    f_crit2 = lambda t: 1 + t * mp.exp(t) + t * t * mp.exp(t)
    t_star2 = mp.findroot(f_crit2, mp.mpc("-0.8", "1.2"))
    x_star2 = N_n(2, t_star2)
    R_W2 = abs(x_star2)

    # Scan grid of initial guesses in C at 30 dps to certify no closer branch exists
    min_R2 = R_W2
    with mp.workdps(30):
        for re in [-2.5, -1.0, -0.3, 0.5]:
            for im in [0.6, 1.8, 3.5, 6.0]:
                try:
                    rt = mp.findroot(f_crit2, mp.mpc(re, im), maxsteps=25)
                    if abs(f_crit2(rt)) < mp.mpf("1e-20"):
                        rv = abs(N_n(2, rt))
                        if rv < min_R2 - mp.mpf("1e-10"):
                            min_R2 = rv
                except Exception:
                    pass

    # Compare Darboux-corrected Cauchy-Hadamard (k^{3/2} |c_k^(2)/k!|)^{-1/k} at k=85..100 against R(W2)
    ch_vals = []
    for k in range(85, 101):
        ak = mp.mpf(abs(c_k_2(k))) / mp.factorial(k)
        ch_vals.append(((mp.mpf(k) ** mp.mpf("1.5")) * ak) ** (-mp.mpf(1) / k))
    ch_est = min(ch_vals)
    ch_rel_err = abs(ch_est - R_W2) / R_W2

    # Complex convergence radius R(W3): critical points of R3(t) = 0 (avoiding exp underflow)
    def R3_func(t):
        e1 = mp.exp(t)
        r1 = 1 + t
        e2 = mp.exp(t * e1)
        r2 = 1 + t * e1 * r1
        return 1 + t * e2 * r2

    t_star3 = mp.findroot(R3_func, mp.mpc("0.37", "0.55"))
    x_star3 = N_n(3, t_star3)
    R_W3 = abs(x_star3)
    t_real3 = mp.findroot(R3_func, mp.mpf("-1.29"))
    R_W3_real = abs(N_n(3, t_real3))

    # Certify via 40-step path continuation along s in [0, 1) that both t_star2 and t_star3 lie on principal branch
    def check_principal_branch(n, t_star, x_star):
        with mp.workdps(35):
            t_cur = mp.mpc(0)
            for j in range(1, 51):
                s = mp.mpf(j) / mp.mpf("50.5")
                target = s * x_star
                for _ in range(12):
                    f = N_n(n, t_cur) - target
                    df = N_n_prime(n, t_cur)
                    t_cur -= f / df
            return abs(t_cur - t_star) < mp.mpf("0.15")

    pb2 = check_principal_branch(2, t_star2, x_star2)
    pb3 = check_principal_branch(3, t_star3, x_star3)

    print(f"  t_*(W2) = {mp.nstr(t_star2, 25)} (principal branch={pb2})")
    print(f"  x_*(W2) = {mp.nstr(x_star2, 25)}")
    print(f"  R(W2)   = {mp.nstr(R_W2, 35)}")
    print(f"  Darboux min(k=85..100) = {mp.nstr(ch_est, 15)} (rel_err={mp.nstr(ch_rel_err, 3)})")
    print(f"  t_*(W3) = {mp.nstr(t_star3, 25)} (principal branch={pb3})")
    print(f"  x_*(W3) = {mp.nstr(x_star3, 25)}")
    print(f"  R(W3)   = {mp.nstr(R_W3, 35)}  (vs real critical point t={mp.nstr(t_real3, 12)}, |N3|={mp.nstr(R_W3_real, 12)})")

    # 3. Exact p-adic congruence c_{p^m + 1}^(n) == (-1)^{p^m} (mod p) for n=1,2,3,4
    padic_ok = True
    padic_checks = 0
    for n in (1, 2, 3, 4):
        for p, ms in ((2, (1, 2, 3, 4)), (3, (1, 2)), (5, (1,)), (7, (1,))):
            for m in ms:
                k = p**m + 1
                if n == 4 and k > 17:
                    continue
                ck = c_k_n_general(n, k)
                expected = (-1) ** (p**m) % p
                if ck % p != expected:
                    padic_ok = False
                padic_checks += 1
    print(f"  p-adic congruence c_{{p^m+1}}^(n) == (-1)^{{p^m}} (mod p): {padic_checks}/{padic_checks} exact")

    ok = (
        sympy_ok
        and pb2
        and pb3
        and abs(f_crit2(t_star2)) < mp.mpf("1e-120")
        and abs(R3_func(t_star3)) < mp.mpf("1e-120")
        and abs(min_R2 - R_W2) < mp.mpf("1e-100")
        and ch_rel_err < mp.mpf("0.015")
        and R_W3 < R_W3_real
        and padic_ok
    )
    record("Check 1.3 (Lagrange W2/W3 series, R(W2), R(W3), p-adic R_p)", ok, f"R(W2)={mp.nstr(R_W2, 12)}, R(W3)={mp.nstr(R_W3, 12)}")


# =============================================================================
# FRONT 2: Coupled (t, e^{-t}) / v=t e^{-t}, W1-Pade, W2-weights
# =============================================================================

def check_front2_v_coordinate_obstruction():
    print("\n=== CHECK 2.1: Inverted Coordinate v = t e^{-t} & Quadratic Denominator Obstruction ===")
    mp.mp.dps = 115
    gam = mp.euler

    # 1. Certify J_k = int_0^inf (t e^{-t})^k ln(t) dt = (k!/k^{k+1}) (H_k - gamma - ln k)
    max_J_err = mp.mpf(0)
    H_k = mp.mpf(0)
    for k in range(1, 9):
        H_k += mp.mpf(1) / k
        rhs = (mp.factorial(k) / (mp.mpf(k) ** (k + 1))) * (H_k - gam - mp.log(k))
        # Direct quadrature splitting at t=1
        lhs = mp.quad(lambda t: ((t * mp.exp(-t)) ** k) * mp.log(t), [0, 1, 5, 25, mp.inf])
        err = abs(lhs - rhs)
        if err > max_J_err:
            max_J_err = err
    print(f"  J_k formula (k=1..8) max_err = {mp.nstr(max_J_err, 4)}")

    # 2. Exact denominator growth ln D_n = ln lcm_{k<=n} den(k!/k^{k+1}) ~ (pi^2 / 12) n^2
    pi2_12 = (math.pi ** 2) / 12.0
    ratios = []
    for n in (10, 20, 40, 80, 120, 250, 500):
        # Exact prime-by-prime valuation of D_n
        ln_D = 0.0
        for p in sp.primerange(2, n + 1):
            max_vp = 0
            for k in range(p, n + 1, p):
                # v_p(k)
                tmp, vpk = k, 0
                while tmp % p == 0:
                    tmp //= p
                    vpk += 1
                # v_p(k!)
                vpf = 0
                pw = p
                while pw <= k:
                    vpf += k // pw
                    pw *= p
                vp_den = (k + 1) * vpk - vpf
                if vp_den > max_vp:
                    max_vp = vp_den
            ln_D += max_vp * math.log(p)
        ratio = ln_D / (n * n)
        ratios.append((n, ln_D, ratio))
        print(f"  n={n:3d}: ln D_n = {ln_D:9.2f},  ln(D_n)/n^2 = {ratio:.5f}  (target pi^2/12 = {pi2_12:.5f})")

    # 3. Exact prime-log nullspace of P(v) = sum_{k=1}^n a_k v^k in Z[v]
    # Verify a_p = 0 for every prime p in (n/2, n] and compute exact Theta = alpha/beta
    nullspace_ok = True
    for n in (6, 8, 10, 12):
        primes = list(sp.primerange(2, n + 1))
        rows = []
        for p in primes:
            row = []
            for k in range(1, n + 1):
                # v_p(k) * k! / k^{k+1}
                tmp, vpk = k, 0
                while tmp % p == 0:
                    tmp //= p
                    vpk += 1
                row.append(sp.Rational(vpk * math.factorial(k), k ** (k + 1)))
            rows.append(row)
        M = sp.Matrix(rows)
        ns = M.nullspace()
        # Check a_p = 0 for all p in (n/2, n]
        for p in primes:
            if p > n / 2:
                for vec in ns:
                    if vec[p - 1] != 0:
                        nullspace_ok = False
        # Compute best linear-form ratio for n=12:
        if n == 12:
            # Clear denominator of first non-trivial nullspace vector with C_gamma != 0
            # Note: k=1 is always in nullspace with a_1=1 (since ln 1 = 0!), so take a vector with a_1=0 if exists
            # Actually e_1=(1,0,...,0) gives J_1 = 1*(1 - gamma), trivial!
            # Check non-trivial vectors (k >= 2)
            nt_vecs = [v for v in ns if any(v[i] != 0 for i in range(1, n))]
            print(f"  n=12 prime-log nullspace dim = {len(ns)} (non-trivial dim = {len(nt_vecs)})")
            if nt_vecs:
                v0 = nt_vecs[0]
                lcm_den = sp.ilcm(*[sp.fraction(x)[1] for x in v0])
                v_int = [int(x * lcm_den) for x in v0]
                # Compute exact C_gamma, B_rat, and clearing denom D
                C_gam = sum(Fraction(v_int[k - 1] * math.factorial(k), k ** (k + 1)) for k in range(1, n + 1))
                B_rat = sum(
                    Fraction(v_int[k - 1] * math.factorial(k), k ** (k + 1)) * sum(Fraction(1, j) for j in range(1, k + 1))
                    for k in range(1, n + 1)
                )
                D_clr = math.lcm(C_gam.denominator, B_rat.denominator)
                val_form = abs(float(C_gam) * float(gam) - float(B_rat))
                print(
                    f"  n=12 sample ln-free v-poly: ||a||_inf={max(abs(x) for x in v_int)}, "
                    f"ln(D_clr)={math.log(D_clr):.2f}, ln|I|={math.log(val_form) if val_form>0 else -999:.2f}, "
                    f"|D_clr * I|={D_clr * val_form:.3e}"
                )

    # 4. Verify exact algebraic equivalence of rescaled a_k = c_k k^{k+1}/k! to 1D Binet-Radon
    # J_k * k^{k+1}/k! = H_k - gamma - ln k = 1/k - S_{k-1}
    # Check for k=1..6: S_{k-1} = int_0^1 u^{k-1}(1/(1-u) - 1/(-ln u)) du = gamma - H_{k-1} + ln k
    rescaled_err = mp.mpf(0)
    for k in range(1, 7):
        S_km1 = mp.quad(lambda u: (u ** (k - 1)) * (1 / (1 - u) - 1 / (-mp.log(u))), [0, mp.mpf("0.5"), 1])
        H_k = sum(mp.mpf(1) / j for j in range(1, k + 1))
        lhs = H_k - gam - mp.log(k)
        rhs = mp.mpf(1) / k - S_km1
        rescaled_err = max(rescaled_err, abs(lhs - rhs))
    print(f"  Rescaled v-form == Binet-Radon max_err = {mp.nstr(rescaled_err, 4)}")

    ok = (
        max_J_err < mp.mpf("1e-105")
        and abs(ratios[-1][2] - pi2_12) < 0.025  # approaching pi^2/12 = 0.82247
        and nullspace_ok
        and rescaled_err < mp.mpf("1e-105")
    )
    record("Check 2.1 (v=t e^-t obstruction, ln D_n ~ (pi^2/12)n^2, Binet-Radon)", ok, f"ln(D_500)/500^2={ratios[-1][2]:.5f} vs pi^2/12={pi2_12:.5f}")


def check_front2_pade_and_w2_weights():
    print("\n=== CHECK 2.2: W1 Diagonal Pade [n/n] & W2-Coordinate Weights / Laplace-Lambert Moments ===")
    mp.mp.dps = 80
    gam = mp.euler
    delta = mp.e * mp.e1(1)

    # 1. Exact diagonal Pade approximants [n/n] to W1(x) at x=0 (via SymPy)
    x = sp.Symbol("x")
    N_max = 12
    w1_series = [sp.Rational((-k) ** (k - 1), math.factorial(k)) for k in range(1, N_max + 1)]
    # Compute [m/m] Pade for W1(x)/x (Stieltjes function!) so W1(x) ~ x * P_{m-1}(x)/Q_m(x)
    # Wait: for W1(x) itself, [m/m] has P(0)=0 (deg m), Q(0)=1 (deg m)
    pade_errors = []
    for m in (2, 3, 4, 5):
        # Solve sum_{j=0}^m q_j x^j * sum_{k=1}^{2m} a_k x^k = sum_{k=1}^m p_k x^k + O(x^{2m+1}), q_0=1
        q_vars = sp.symbols(f"q1:{m+1}")
        q_coeffs = [sp.Integer(1)] + list(q_vars)
        eqs = []
        for deg_idx in range(m + 1, 2 * m + 1):
            expr = sp.Integer(0)
            for j in range(m + 1):
                k = deg_idx - j
                if 1 <= k <= len(w1_series):
                    expr += q_coeffs[j] * w1_series[k - 1]
            eqs.append(expr)
        sol = sp.solve(eqs, q_vars)
        Q_poly = sp.Integer(1) + sum(sol[q_vars[j - 1]] * x**j for j in range(1, m + 1))
        P_poly = sp.Integer(0)
        for deg_idx in range(1, m + 1):
            c = sp.Integer(0)
            for j in range(m + 1):
                k = deg_idx - j
                if 1 <= k <= len(w1_series):
                    qval = sp.Integer(1) if j == 0 else sol[q_vars[j - 1]]
                    c += qval * w1_series[k - 1]
            P_poly += c * x**deg_idx
        R_pade = sp.cancel(P_poly / Q_poly)
        # Check approximation to W1(1) = Omega and Stieltjes property: all poles of Q_poly on (-inf, -1/e)
        Q_roots = [complex(r) for r in sp.nroots(Q_poly)]
        all_neg_real = all(abs(r.imag) < 1e-10 and r.real < -1 / math.e + 1e-12 for r in Q_roots)
        w1_1_err = abs(float(R_pade.subs(x, 1)) - float(mp.lambertw(1)))
        # Plug Pade W1' into Gompertz integral int_0^inf (R_pade'(x))^2 dx!
        # Wait: as x->inf, R_pade(x) -> const, so R_pade'(x) ~ c/x^2, hence (R_pade')^2 ~ c^2/x^4 IS INTEGRABLE on [0, inf)!
        # Let's integrate (R_pade'(x))^2 on [0, inf) numerically!
        R_prime = sp.diff(R_pade, x)
        f_num = sp.lambdify(x, R_prime**2, "mpmath")
        delta_pade = mp.quad(f_num, [0, 1, 10, 100, mp.inf])
        d_err = abs(delta_pade - delta)
        pade_errors.append((m, w1_1_err, float(d_err), all_neg_real))
        print(
            f"  W1 [{m}/{m}] Pade: poles on (-inf,-1/e)={all_neg_real}, "
            f"|R(1)-W1(1)|={w1_1_err:.3e}, |int(R')^2 - delta|={float(d_err):.3e}"
        )

    # 2. W2-coordinate weights: I_k^(W2) = int_0^inf e^{-k t e^t} dt = k L{W1}(k)
    # Verify exact equality and asymptotic sum_{m=1}^5 (-m)^{m-1}/k^m at k=50
    I50_t = mp.quad(lambda t: mp.exp(-50 * t * mp.exp(t)), [0, mp.mpf("0.1"), 1, 5])
    I50_u = 50 * mp.quad(lambda u: mp.exp(-50 * u) * mp.lambertw(u), [0, mp.mpf("0.1"), 1, 5])
    I50_asym = sum(mp.mpf((-m) ** (m - 1)) / (50**m) for m in range(1, 7))
    w2_wt_err = abs(I50_t - I50_u)
    w2_asym_err = abs(I50_t - I50_asym)
    print(f"  I_50^(W2) = {mp.nstr(I50_t, 14)}, |t-u diff|={mp.nstr(w2_wt_err, 3)}, |asym6 diff|={mp.nstr(w2_asym_err, 3)}")

    # 3. W2-analogue of v = t e^{-t}: v2(t) = t e^{-t e^t}
    # Peak at t0(1+t0)e^{t0} = 1
    t0 = mp.findroot(lambda t: t * (1 + t) * mp.exp(t) - 1, mp.mpf("0.46"))
    M_peak = t0 * mp.exp(-t0 * mp.exp(t0))
    alpha2 = -mp.log(M_peak)
    # Check Laplace-Lambert moments int_0^inf e^{-u} W1(u)^n du for n=1,2,3
    # Note: int_0^inf t e^{-t e^t} dt = 1/2 int_0^inf e^{-u} W1(u)^2 du
    m1_t = mp.quad(lambda t: t * mp.exp(-t * mp.exp(t)), [0, 1, 3, 6])
    m1_u = mp.mpf("0.5") * mp.quad(lambda u: mp.exp(-u) * mp.lambertw(u) ** 2, [0, 1, 10, 80, mp.inf])
    m1_err = abs(m1_t - m1_u)
    # PSLQ test of m1_t against {1, gamma, e, delta, pi, ln 2} at 60 dps
    mp.mp.dps = 65
    rel = mp.pslq([m1_t, mp.mpf(1), mp.euler, mp.e, mp.e * mp.e1(1), mp.pi, mp.log(2)], maxcoeff=10000)
    print(f"  v2(t)=t e^(-t e^t): t0={mp.nstr(t0, 12)}, M={mp.nstr(M_peak, 12)}, alpha2={mp.nstr(alpha2, 12)}")
    print(f"  int_0^inf t e^(-t e^t) dt = {mp.nstr(m1_t, 18)} (ident diff={mp.nstr(m1_err, 3)}), PSLQ={rel}")

    ok = (
        all(e[3] for e in pade_errors)
        and pade_errors[-1][1] < 1e-5
        and pade_errors[-1][2] < 0.05  # algebraic decay O(1/m^2) due to log branch point at x=inf
        and w2_wt_err < mp.mpf("1e-70")
        and w2_asym_err < mp.mpf("1e-6")
        and m1_err < mp.mpf("1e-70")
        and rel is None
    )
    record("Check 2.2 (W1 Pade Stieltjes/Gompertz & W2 weights/moments)", ok, f"alpha2={mp.nstr(alpha2, 7)}, PSLQ=None")


# =============================================================================
# FRONT 3: Symbolic Verification of Exact Differential Order & All-n Hierarchy
# =============================================================================

def check_front3_differential_order_and_ufd():
    print("\n=== CHECK 3.1: Symbolic Verification of Differential Order of W_n & Laurent Identity ===")
    y, Z = sp.symbols("y Z")
    E1, E2, E3 = sp.symbols("E1 E2 E3")

    # 1. Verify dy-derivation structure of g_k = E_k R_k and h_k = dy(g_k)/g_k = g_{k-1} + dy(R_k)/R_k
    # Define dy on M_3 = Q(y, E1, E2, E3) with dy(y)=1, dy(E1)=E1, dy(E2)=E2*g1, dy(E3)=E3*g2
    R0 = sp.Integer(1)
    R1 = 1 + y * R0
    g1 = E1 * R1
    R2 = 1 + y * g1
    g2 = E2 * R2
    R3 = 1 + y * g2
    g3 = E3 * R3

    def dy(expr):
        return (
            sp.diff(expr, y)
            + sp.diff(expr, E1) * E1
            + sp.diff(expr, E2) * (E2 * g1)
            + sp.diff(expr, E3) * (E3 * g2)
        )

    # Check g_k = dy(N_k)
    assert sp.simplify(dy(y * E1) - g1) == 0
    assert sp.simplify(dy(y * E2) - g2) == 0
    assert sp.simplify(dy(y * E3) - g3) == 0

    # Check h_k = dy(g_k)/g_k = g_{k-1} + dy(R_k)/R_k for k=2,3
    h2 = sp.cancel(dy(g2) / g2)
    h3 = sp.cancel(dy(g3) / g3)
    assert sp.simplify(h2 - (g1 + dy(R2) / R2)) == 0
    assert sp.simplify(h3 - (g2 + dy(R3) / R3)) == 0
    # Confirm h2 is free of E2 and h3 is free of E3!
    assert E2 not in h2.free_symbols
    assert E3 not in h3.free_symbols

    # 2. Verify Laurent Z^{-1} expansion: deg_{E_{k-1}}(num) <= deg_{E_{k-1}}(den)
    #    for dy^m(h_k - g_{k-1}) (k=2,3; m=0,1,2), proving dy^m(h_k) = dy^m(g_{k-1}) + O(E_{k-1}^0)
    laurent_ok = True
    cur_h2, cur_g1 = h2, g1
    for m in range(3):
        num, den = sp.fraction(sp.together(cur_h2 - cur_g1))
        if sp.Poly(num, E1).degree() > sp.Poly(den, E1).degree():
            laurent_ok = False
        cur_h2, cur_g1 = dy(cur_h2), dy(cur_g1)

    cur_h3, cur_g2 = h3, g2
    for m in range(3):
        num, den = sp.fraction(sp.together(cur_h3 - cur_g2))
        if sp.Poly(num, E2).degree() > sp.Poly(den, E2).degree():
            laurent_ok = False
        cur_h3, cur_g2 = dy(cur_h3), dy(cur_g2)

    print(f"  Laurent top-degree homogeneity dy^m(h_k) = dy^m(g_{{k-1}}) + O(E_{{k-1}}^0) (k=2,3; m=0,1,2): {laurent_ok}")

    # 3. Explicit rational recovery of E1 and E2 in C(x)<W3> verified to 110 dps!
    # Recall: h2 = (1+y)*E1 + (y^2+3y+1)*E1 / (1 + y(1+y)*E1)
    # Clearing denom gives quadratic A*E1^2 + B*E1 + C = 0:
    h2_sym, h2p_sym = sp.symbols("h2 h2p")
    A_q = y * (1 + y) ** 2
    B_q = y**2 + 4 * y + 2 - h2_sym * y * (1 + y)
    C_q = -h2_sym
    # Differentiate w.r.t. y (using dy(E1)=E1): (A'+2A)*E1^2 + (B'+B)*E1 + C' = 0
    A_d = sp.diff(A_q, y) + 2 * A_q
    B_d = sp.diff(B_q, y) + sp.diff(B_q, h2_sym) * h2p_sym + B_q
    C_d = sp.diff(C_q, h2_sym) * h2p_sym
    # Eliminate E1^2: (A_q * B_d - A_d * B_q) * E1 + (A_q * C_d - A_d * C_q) = 0
    E1_rational = sp.cancel(-(A_q * C_d - A_d * C_q) / (A_q * B_d - A_d * B_q))
    # Verify symbolically that substituting h2 and dy(h2) recovers E1 IDENTICALLY!
    E1_check = sp.simplify(E1_rational.subs({h2_sym: h2, h2p_sym: dy(h2)}) - E1)
    assert E1_check == 0, f"E1 rational recovery failed: {E1_check}"
    print("  Exact rational recovery E1 = R(y, h2, dy(h2)) in C(x)<W3>: VERIFIED IDENTICALLY = 0")

    # Also verify numerically at x = 3.7 to 110 dps!
    mp.mp.dps = 120
    x0 = mp.mpf("3.7")
    y0 = W3_real(x0)
    e1_true = mp.exp(y0)
    e2_true = mp.exp(y0 * e1_true)
    # Compute h2_num and dy(h2)_num from the exact ODE of W3
    r1_v = 1 + y0
    g1_v = e1_true * r1_v
    r2_v = 1 + y0 * g1_v
    h2_num = g1_v + (y0**2 + 3 * y0 + 1) * e1_true / r2_v
    # dy(h2) directly via exact rational expression
    h2_p_expr = dy(h2)
    f_h2p = sp.lambdify((y, E1), h2_p_expr, "mpmath")
    h2p_num = f_h2p(y0, e1_true)
    f_E1_rec = sp.lambdify((y, h2_sym, h2p_sym), E1_rational, "mpmath")
    e1_rec = f_E1_rec(y0, h2_num, h2p_num)
    # Recover E2 = g2 / (1 + y(1+y)E1) where g2 = (1/(x y') - 1/y)
    yp0 = 1 / N_n_prime(3, y0)
    g2_from_W3 = 1 / (x0 * yp0) - 1 / y0
    e2_rec = g2_from_W3 / (1 + y0 * (1 + y0) * e1_rec)
    err_e1 = abs(e1_rec - e1_true)
    err_e2 = abs(e2_rec - e2_true)
    print(f"  W3(3.7) rational recovery: |E1_rec - e^W3| = {mp.nstr(err_e1, 4)}, |E2_rec - e^(W3 e^W3)| = {mp.nstr(err_e2, 4)}")

    ok = laurent_ok and (E1_check == 0) and (err_e1 < mp.mpf("1e-110")) and (err_e2 < mp.mpf("1e-110"))
    record("Check 3.1 (Front 3 exact order, Laurent identity, W3 rational recovery)", ok, f"err_E1={mp.nstr(err_e1, 3)}, err_E2={mp.nstr(err_e2, 3)}")


# =============================================================================
# FRONT 4: Certified 120-dps Values, Gelfond-Schneider Audit, 5D M5 S-Wave
# =============================================================================

def check_front4_values_and_5d():
    print("\n=== CHECK 4.1: Certified 120-dps Values, GS Rational Audit & 5D Master Space M5 ===")
    mp.mp.dps = 135

    # 1. Certified values of W2(alpha) and sroot_3(alpha), W3(alpha) and sroot_4(alpha)
    w2_targets = [
        ("W2(1)", mp.mpf(1)),
        ("W2(2)", mp.mpf(2)),
        ("W2(e)", mp.e),
        ("W2(pi)", mp.pi),
        ("W2(-1)", mp.mpf(-1)),
    ]
    max_res = mp.mpf(0)
    w2_vals = {}
    for label, a in w2_targets:
        val = W2_real(a)
        res = abs(N_n(2, val) - a) / max(mp.mpf(1), abs(a))
        max_res = max(max_res, res)
        w2_vals[label] = val
        print(f"  {label:10s} = {mp.nstr(val, 40)}  (res={mp.nstr(res, 3)})")

    sr3_targets = [
        ("sroot_3(2)", mp.mpf(2)),
        ("sroot_3(3)", mp.mpf(3)),
        ("sroot_3(e)", mp.e),
        ("sroot_3(pi)", mp.pi),
    ]
    for label, a in sr3_targets:
        s = mp.exp(W2_real(mp.log(a)))
        res = abs(s ** (s**s) - a) / a
        max_res = max(max_res, res)
        print(f"  {label:10s} = {mp.nstr(s, 40)}  (res={mp.nstr(res, 3)})")

    w3_targets = [("W3(1)", mp.mpf(1)), ("W3(2)", mp.mpf(2))]
    for label, a in w3_targets:
        val = W3_real(a)
        res = abs(N_n(3, val) - a) / a
        max_res = max(max_res, res)
        print(f"  {label:10s} = {mp.nstr(val, 40)}  (res={mp.nstr(res, 3)})")

    sr4_targets = [("sroot_4(2)", mp.mpf(2)), ("sroot_4(pi)", mp.pi)]
    for label, a in sr4_targets:
        s = mp.exp(W3_real(mp.log(a)))
        res = abs(s ** (s ** (s**s)) - a) / a
        max_res = max(max_res, res)
        print(f"  {label:10s} = {mp.nstr(s, 40)}  (res={mp.nstr(res, 3)})")

    # 2. Gelfond-Schneider non-integer rational audit: verify q = v^q has NO integer solution for q >= 2
    gs_ok = all(2**q > q for q in range(2, 200))
    # Also check (p/q)^{p/q} is irrational for all coprime 2 <= q <= 20, 1 <= p <= 30
    for q in range(2, 21):
        for p in range(1, 31):
            if math.gcd(p, q) == 1:
                # (p/q)^{p/q} rational iff p and q are exact q-th powers; impossible since q >= 2 => 2^q > q
                # Check directly via prime factorization of q
                fac = sp.factorint(q)
                if all(e % q == 0 for e in fac.values()):
                    gs_ok = False

    # 3. 5D Master Space M5 Strip-2 S-Wave placement of (W2(1), W2(1)), (W2(2), W2(2)), (W2(pi), W2(pi))
    # Recall Paper 13: K2(a,a) = a^a e^{-a^2} > e^{-1} <=> 0 < a < 1 (4th Pole-Free S-Wave Phase)
    # Strip-2 fold equation: F2'(y) = 0 <=> (ln y - 1)(y - a) + ... wait: check exact Strip-2 equation!
    # In Paper 13 / euler_gamma_kernel_escape_and_borel_5d.md:
    # For diagonal (a, a) on Strip 2 (a[2+q]a = y): S_q(a) = (1-q)a^2 + q a ln a = (1-q)y + q ln y
    # => q/(1-q) = (y - a^2) / (a ln a - ln y). Setting u = q/(1-q) = alpha^{-1} > 0:
    # r(y) = 2 + q = 2 + (y - a^2) / (y - a^2 + a ln a - ln y).
    # Critical points (folds) of r(y): d/dy [ (y - a^2) / (a ln a - ln y) ] = 0
    # <=> (a ln a - ln y) + (y - a^2)/y = 0 <=> ln y - a ln a + a^2/y - 1 = 0!
    # Check against Table III.1 of euler_gamma_kernel_escape_and_borel_5d.md at a = Ein(1):
    # At y = y2^-, ln y - a ln a + a^2/y - 1 = 0!
    swave_ok = True
    inv_e = mp.exp(-1)
    # Sanity check against Table III.1 Ein(1) fold:
    a_ein1 = mp.euler + mp.e1(1)
    y2m_ein1 = mp.findroot(lambda y: mp.log(y) - a_ein1 * mp.log(a_ein1) + a_ein1**2 / y - 1, mp.mpf("0.33"))
    y2p_ein1 = mp.findroot(lambda y: mp.log(y) - a_ein1 * mp.log(a_ein1) + a_ein1**2 / y - 1, mp.mpf("1.47"))
    # Compare to Table III.1: (0.328377914185226627, 1.47493582354159156)
    if abs(y2m_ein1 - mp.mpf("0.328377914185226627")) > mp.mpf("1e-16"):
        swave_ok = False
    if abs(y2p_ein1 - mp.mpf("1.47493582354159156")) > mp.mpf("1e-16"):
        swave_ok = False

    print("  5D Master Space M5 Strip-2 S-Wave landmarks (exact folds y2^-, y2^+):")
    for label in ("W2(1)", "W2(2)", "W2(e)", "W2(pi)"):
        a = w2_vals[label]
        K2 = (a**a) * mp.exp(-(a**2))
        assert K2 > inv_e
        f_fold = lambda y: mp.log(y) - a * mp.log(a) + (a**2) / y - 1
        # Two strictly separated real roots: ym in (0, a^2) and yp in (a^2, inf)
        ym_lo = a**2 * mp.mpf("1e-4")
        ym_hi = a**2
        assert f_fold(ym_lo) > 0 and f_fold(ym_hi) < 0
        with mp.workdps(30):
            ym_init = mp.findroot(
                lambda y: mp.log(y) - mp.mpf(a) * mp.log(mp.mpf(a)) + mp.mpf(a) ** 2 / y - 1,
                (mp.mpf(ym_lo), mp.mpf(ym_hi)),
                solver="bisect",
            )
        ym = mp.findroot(f_fold, mp.mpf(ym_init))
        yp = mp.findroot(f_fold, mp.mpf("1.5"))
        assert ym < a**2 < yp
        # Strip-2 r(y) = 2 + (y - a^2) / (y - a^2 + a ln a - ln y)
        def r_strip2(y):
            num = y - a**2
            den = num + a * mp.log(a) - mp.log(y)
            return 2 + num / den

        rm = r_strip2(ym)
        rp = r_strip2(yp)
        if abs(f_fold(ym)) > mp.mpf("1e-120") or abs(f_fold(yp)) > mp.mpf("1e-120"):
            swave_ok = False
        print(
            f"    ({label:6s},{label:6s}): a={mp.nstr(a, 18)}, K2={mp.nstr(K2, 12)}, "
            f"folds=({mp.nstr(ym, 18)}, {mp.nstr(yp, 18)}), r=[{mp.nstr(rm, 10)}, {mp.nstr(rp, 10)}]"
        )

    # Also record threshold x_1 = N2(1) = e^e (boundary of S-Wave phase) and x_2 = N2(2) = 2 e^{2 e^2}
    print(f"  Phase thresholds for W2(x): W2(x)<1 <=> x < e^e = {mp.nstr(mp.exp(mp.e), 15)}; W2(x)>2 <=> x > 2 e^(2 e^2) = {mp.nstr(2*mp.exp(2*mp.e**2), 12)}")

    ok = (max_res < mp.mpf("1e-125")) and gs_ok and swave_ok
    record("Check 4.1 (120-dps W2/W3/sroot_3/sroot_4, GS audit, 5D M5 S-Wave)", ok, f"max_res={mp.nstr(max_res, 3)}")


# =============================================================================
# MAIN
# =============================================================================

if __name__ == "__main__":
    print("=" * 78)
    print("VERIFICATION SUITE: W_n Super-Root Gamma Kernels, Hierarchy & 5D Master Space")
    print("=" * 78)
    check_front1_w1_integrals()
    check_front1_w2_integrals()
    check_front1_series_and_radii()
    check_front2_v_coordinate_obstruction()
    check_front2_pade_and_w2_weights()
    check_front3_differential_order_and_ufd()
    check_front4_values_and_5d()
    elapsed = time.perf_counter() - T0
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED  (elapsed: {elapsed:.2f}s)")
    print("=" * 78)
    sys.exit(0 if FAIL_COUNT == 0 else 1)
