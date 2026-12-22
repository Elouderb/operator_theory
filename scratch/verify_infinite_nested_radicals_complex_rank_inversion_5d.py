#!/usr/bin/env python3
"""
Verification Suite:
Universal Inversion via Infinitely Nested lambda-Unfolded Radicals,
Paper-22 Hopf-Antipode Jet Series, and Complex-Rank Collision-Avoiding
Homotopy & S_5 Braid Monodromy.

Strictly <= 4 CPU threads. Zero SymPy symbolic determinants.
Exact Fraction / modular / finite-field arithmetic + high-precision mpmath (60-120 dps).
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import math
import time
from fractions import Fraction
from collections import deque
import mpmath as mp

T0 = time.perf_counter()
CHECKS_PASSED = 0
CHECKS_TOTAL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global CHECKS_PASSED, CHECKS_TOTAL
    CHECKS_TOTAL += 1
    status = "PASS" if cond else "FAIL"
    if cond:
        CHECKS_PASSED += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        raise AssertionError(f"Check failed: {name} :: {detail}")


# =============================================================================
# Core Helpers: Nested d-th Radical Operators, Polynomial / Power Series Tools
# =============================================================================

def nested_radical_step(x, d, lam, f_val):
    """
    Branch-anchored lambda-unfolded nested d-th radical step:
      T_lam(x) = x * (1 - lam * f_val / x^d)^(1/d)
    Uses the principal branch near 1 so ANY complex root x_* != 0 stays on its sheet.
    """
    u = lam * f_val / (x ** d)
    return x * mp.exp(mp.log(1 - u) / d)


def radical_newton_step(x, d, f_val, df_val):
    """Adaptive quadratic Radical-Newton: lam_N(x) = d * x^(d-1) / E'(x)."""
    lam = d * (x ** (d - 1)) / df_val
    return nested_radical_step(x, d, lam, f_val)


def radical_halley_step(x, d, f_val, df_val, d2f_val):
    """
    Adaptive cubic Curved s=-2 Radical-Halley:
      lam_H(x) = d * x^(d-1) / (E'(x) - 0.5 * (E(x)-y) * (E''(x)/E'(x) - (d-1)/x))
    Exact conjugation of classical s=-2 Halley under z = x^d.
    """
    denom = df_val - mp.mpf("0.5") * f_val * (d2f_val / df_val - (d - 1) / x)
    lam = d * (x ** (d - 1)) / denom
    return nested_radical_step(x, d, lam, f_val)


def standard_halley_step(x, f_val, df_val, d2f_val):
    """d = 1 special case of Radical-Halley (safe even when x = 0)."""
    denom = df_val - mp.mpf("0.5") * f_val * (d2f_val / df_val)
    return x - f_val / denom


def schroder_u_jets(f0, f1, f2, f3):
    """
    Exact derivatives of u(x) = F(x) / F'(x):
      u   = F / F'
      u'  = 1 - F F'' / (F')^2
      u'' = (2 F (F'')^2 - F F' F''' - (F')^2 F'') / (F')^3
    """
    u0 = f0 / f1
    u1 = 1 - f0 * f2 / (f1 ** 2)
    u2 = (2 * f0 * (f2 ** 2) - f0 * f1 * f3 - (f1 ** 2) * f2) / (f1 ** 3)
    return u0, u1, u2


def empirical_order(errs, floor=None):
    """Compute empirical convergence order log(e_{n+1}/e_n) / log(e_n/e_{n-1}) above precision floor."""
    orders = []
    for k in range(1, len(errs) - 1):
        if errs[k + 1] > 0 and errs[k] > 0 and errs[k - 1] > 0:
            if floor is not None and errs[k + 1] < floor:
                continue
            r1 = mp.log(errs[k + 1] / errs[k])
            r0 = mp.log(errs[k] / errs[k - 1])
            if abs(r0) > 1e-12:
                orders.append(float(r1 / r0))
    return orders


# =============================================================================
# Exact Polynomial Arithmetic over F_p (for Dedekind S_5 Proof)
# =============================================================================

def fp_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def fp_mul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                out[i + j] = (out[i + j] + ca * cb) % p
    return fp_trim(out, p)


def fp_divmod(a, b, p):
    a = fp_trim(a, p)
    b = fp_trim(b, p)
    inv_lb = pow(b[-1], p - 2, p)
    deg_b = len(b) - 1
    q = [0] * max(0, len(a) - deg_b)
    r = list(a)
    while len(r) - 1 >= deg_b and r:
        shift = len(r) - 1 - deg_b
        coef = (r[-1] * inv_lb) % p
        q[shift] = coef
        for i in range(len(b)):
            r[shift + i] = (r[shift + i] - coef * b[i]) % p
        r = fp_trim(r, p)
    return fp_trim(q, p), r


def fp_gcd(a, b, p):
    a, b = fp_trim(a, p), fp_trim(b, p)
    while b:
        _, r = fp_divmod(a, b, p)
        a, b = b, r
    if a:
        inv_l = pow(a[-1], p - 2, p)
        a = [(c * inv_l) % p for c in a]
    return a


def fp_powmod(base, exp, mod, p):
    res = [1]
    b = fp_divmod(base, mod, p)[1]
    e = exp
    while e > 0:
        if e & 1:
            res = fp_divmod(fp_mul(res, b, p), mod, p)[1]
        b = fp_divmod(fp_mul(b, b, p), mod, p)[1]
        e >>= 1
    return res


def fp_is_irreducible(f, p):
    """Rabin irreducibility test over F_p for monic polynomial f."""
    f = fp_trim(f, p)
    n = len(f) - 1
    if n <= 1:
        return n == 1
    # Check gcd(x^(p^k) - x, f) == 1 for 1 <= k <= n // 2
    x_poly = [0, 1]
    for k in range(1, n // 2 + 1):
        xk = fp_powmod(x_poly, p ** k, f, p)
        diff = list(xk)
        while len(diff) < 2:
            diff.append(0)
        diff[1] = (diff[1] - 1) % p
        if len(fp_gcd(diff, f, p)) > 1:
            return False
    return True


# =============================================================================
# Exact Rational Power Series & Paper-22 Hopf Antipode Engine (Fraction)
# =============================================================================

def fps_mul(a, b, N):
    out = [Fraction(0)] * (N + 1)
    for i in range(min(len(a), N + 1)):
        ai = a[i]
        if ai:
            for j in range(min(len(b), N + 1 - i)):
                bj = b[j]
                if bj:
                    out[i + j] += ai * bj
    return out


def fps_inv(u, N):
    """Exact reciprocal 1/u(eps) mod eps^(N+1), u[0] != 0."""
    inv0 = Fraction(1) / u[0]
    res = [Fraction(0)] * (N + 1)
    res[0] = inv0
    for k in range(1, N + 1):
        s = Fraction(0)
        for j in range(1, min(k + 1, len(u))):
            if u[j]:
                s += u[j] * res[k - j]
        res[k] = -s * inv0
    return res


def fps_pow(u, e, N):
    """Exact power u(eps)^e mod eps^(N+1) for integer e >= 0."""
    res = [Fraction(0)] * (N + 1)
    res[0] = Fraction(1)
    base = u[: N + 1] + [Fraction(0)] * max(0, N + 1 - len(u))
    k = e
    while k > 0:
        if k & 1:
            res = fps_mul(res, base, N)
        k >>= 1
        if k:
            base = fps_mul(base, base, N)
    return res


def fps_compose(f, g, N):
    """Exact composition f(g(eta)) mod eta^(N+1) assuming g[0] = 0."""
    assert g[0] == 0
    out = [Fraction(0)] * (N + 1)
    out[0] = f[0]
    g_pow = [Fraction(0)] * (N + 1)
    g_pow[0] = Fraction(1)
    for k in range(1, min(len(f), N + 1)):
        g_pow = fps_mul(g_pow, g, N)
        fk = f[k]
        if fk:
            for j in range(k, N + 1):
                out[j] += fk * g_pow[j]
    return out


def hopf_antipode_lagrange(a_coeffs, N):
    """
    Paper-22 Hopf Antipode via exact Lagrange-Burmann formula:
      Given E(x0 + eps) - y0 = sum_{m=1}^N a_m eps^m (a_1 != 0),
      let u(eps) = sum_{m=0}^{N-1} a_{m+1} eps^m, inv_u = 1/u(eps).
      Then b_n = (1/n) * [eps^(n-1)] (inv_u(eps))^n  for n = 1..N.
    Returns [0, b_1, b_2, ..., b_N] as exact Fractions.
    """
    assert a_coeffs[0] == 0 and a_coeffs[1] != 0
    u = [a_coeffs[m + 1] for m in range(N)]
    inv_u = fps_inv(u, N - 1)
    b = [Fraction(0)] * (N + 1)
    cur_pow = [Fraction(0)] * N
    cur_pow[0] = Fraction(1)
    for n in range(1, N + 1):
        cur_pow = fps_mul(cur_pow, inv_u, N - 1)
        b[n] = cur_pow[n - 1] / Fraction(n)
    return b


def hopf_antipode_direct(a_coeffs, N):
    """Direct triangular reversion verifying Hopf antipode independently."""
    assert a_coeffs[0] == 0 and a_coeffs[1] != 0
    a1 = a_coeffs[1]
    b = [Fraction(0)] * (N + 1)
    b[1] = Fraction(1) / a1
    # Maintain powers b^k incrementally
    for n in range(2, N + 1):
        # Compute [eta^n] sum_{k=2}^n a_k (sum_{j=1}^{n-1} b_j eta^j)^k
        # Efficiently via fps_compose with current b
        comp = fps_compose(a_coeffs, b, n)
        b[n] = -comp[n] / a1
    return b


def mp_lagrange_antipode(a_mp, N):
    """High-precision mpmath version of Hopf antipode for N up to 100 (radius test)."""
    # Use O(N^2) J.C.P. Miller / triangular reversion via powers? Better: exact Lagrange with FFT-free O(N^3) is fine for N=60-80!
    u = [a_mp[m + 1] for m in range(N)]
    # inv_u mod eps^N
    inv0 = mp.mpf(1) / u[0]
    inv_u = [mp.mpf(0)] * N
    inv_u[0] = inv0
    for k in range(1, N):
        s = mp.mpf(0)
        for j in range(1, k + 1):
            s += u[j] * inv_u[k - j]
        inv_u[k] = -s * inv0
    # Compute b_n = (1/n) [eps^(n-1)] inv_u^n
    b = [mp.mpf(0)] * (N + 1)
    cur = [mp.mpf(0)] * N
    cur[0] = mp.mpf(1)
    for n in range(1, N + 1):
        nxt = [mp.mpf(0)] * N
        for i in range(N):
            ci = cur[i]
            if ci != 0:
                for j in range(N - i):
                    nxt[i + j] += ci * inv_u[j]
        cur = nxt
        b[n] = cur[n - 1] / n
    return b


# =============================================================================
# Homotopy Engine: RK4 + Curved s=-2 Radical-Halley Polishing
# =============================================================================

def homotopy_track(x_init, f_and_jets, t_vals, d_rad=5):
    """
    Track root x(t) along t_vals[0] -> t_vals[-1] for F(x, t) = 0.
    f_and_jets(x, t) returns (F, dF_dx, d2F_dx2, dF_dt).
    Uses RK4 predictor + Radical-Halley (or standard Halley near x=0) corrector.
    """
    x = mp.mpc(x_init)

    def rhs(xx, tt):
        _, fx, _, ft = f_and_jets(xx, tt)
        return -ft / fx

    max_res = mp.mpf(0)
    for k in range(len(t_vals) - 1):
        t0 = t_vals[k]
        t1 = t_vals[k + 1]
        h = t1 - t0
        # RK4 predictor
        k1 = rhs(x, t0)
        k2 = rhs(x + mp.mpf("0.5") * h * k1, t0 + mp.mpf("0.5") * h)
        k3 = rhs(x + mp.mpf("0.5") * h * k2, t0 + mp.mpf("0.5") * h)
        k4 = rhs(x + h * k3, t1)
        x = x + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        # Polish at t1 with Radical-Halley (or d=1 Halley if |x| < 0.15)
        for _ in range(4):
            fv, dfv, d2fv, _ = f_and_jets(x, t1)
            if abs(fv) < mp.mpf("1e-58"):
                break
            if abs(x) > mp.mpf("0.15") and d_rad >= 2:
                x = radical_halley_step(x, d_rad, fv, dfv, d2fv)
            else:
                x = standard_halley_step(x, fv, dfv, d2fv)
        fv_final = abs(f_and_jets(x, t1)[0])
        if fv_final > max_res:
            max_res = fv_final
    return x, max_res


# =============================================================================
# SUITE 1: PILLAR 1 — Bring Complementarity, Universal lambda-Nested Radicals,
#          Radical-Newton / Radical-Halley, S_5 Solvable-Tower & p-Adic Hensel
# =============================================================================

def run_pillar_1():
    print("\n=== SUITE 1: PILLAR 1 (Universal lambda-Nested Radicals & S_5 Completions) ===")
    mp.mp.dps = 110

    # --- Check 1.1: Bring Radical Exact Complementarity ---
    x_crit = mp.power(5, mp.mpf("-1") / 4)
    y_crit = x_crit ** 5 + x_crit  # 6 / 5^(5/4)
    y_crit_exact = mp.mpf(6) / mp.power(5, mp.mpf(5) / 4)
    check(
        "1.1a Bring y_crit exact identity",
        abs(y_crit - y_crit_exact) < mp.mpf("1e-105"),
        f"y_crit = {mp.nstr(y_crit, 20)}, err = {mp.nstr(abs(y_crit - y_crit_exact), 4)}",
    )

    def real_fifth_root(u):
        return mp.sign(u) * mp.power(abs(u), mp.mpf(1) / 5)

    def bring_real_root(y):
        x = mp.mpf(y) if abs(y) < 1 else real_fifth_root(y)
        for _ in range(15):
            f = x ** 5 + x - y
            df = 5 * x ** 4 + 1
            d2f = 20 * x ** 3
            x = standard_halley_step(x, f, df, d2f)
        return x

    # Above y_crit: pure nested 5th radical g(x) = (y - x)^(1/5) converges
    above_ok = True
    above_summary = []
    for yv in [mp.mpf("0.85"), mp.mpf("1.0"), mp.mpf("2.0"), mp.mpf("10.0")]:
        xs = bring_real_root(yv)
        gp = -1 / (5 * xs ** 4)
        hp = -5 * xs ** 4
        assert abs(gp * hp - 1) < mp.mpf("1e-100")
        assert abs(gp) < 1 and abs(hp) > 1
        # Start in local basin (xs + 0.05) and iterate pure g
        x = xs + mp.mpf("0.05")
        iters = 0
        while abs(x - xs) > mp.mpf("1e-95") and iters < 2500:
            x = real_fifth_root(yv - x)
            iters += 1
        above_ok = above_ok and (abs(x - xs) < mp.mpf("1e-95"))
        above_summary.append(f"y={mp.nstr(yv,4)}:|g'|={float(abs(gp)):.4f}({iters}it)")

    # Below y_crit: dual nested 5th power h(x) = y - x^5 converges
    below_ok = True
    below_summary = []
    for yv in [mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("0.75")]:
        xs = bring_real_root(yv)
        gp = -1 / (5 * xs ** 4)
        hp = -5 * xs ** 4
        assert abs(gp * hp - 1) < mp.mpf("1e-100")
        assert abs(hp) < 1 and abs(gp) > 1
        x = xs + mp.mpf("0.05")
        iters = 0
        while abs(x - xs) > mp.mpf("1e-95") and iters < 2500:
            x = yv - x ** 5
            iters += 1
        below_ok = below_ok and (abs(x - xs) < mp.mpf("1e-95"))
        below_summary.append(f"y={mp.nstr(yv,4)}:|h'|={float(abs(hp)):.4f}({iters}it)")

    # Right at y = y_crit: exact neutral flip g' = h' = -1 and exact opposite flip invariants
    gp_crit = -1 / (5 * x_crit ** 4)
    hp_crit = -5 * x_crit ** 4
    u_crit = y_crit - x_crit  # = x_crit^5 = 5^(-5/4)
    g2_crit = -mp.mpf(4) / 25 * mp.power(u_crit, mp.mpf(-9) / 5)
    g3_crit = -mp.mpf(36) / 125 * mp.power(u_crit, mp.mpf(-14) / 5)
    gg_3 = -2 * g3_crit - 3 * (g2_crit ** 2)  # (g o g)'''(x_crit)
    h2_crit = -20 * (x_crit ** 3)
    h3_crit = -60 * (x_crit ** 2)
    hh_3 = -2 * h3_crit - 3 * (h2_crit ** 2)  # (h o h)'''(x_crit)
    target_flip = 24 * mp.sqrt(5)

    check(
        "1.1b Bring Complementarity above/below/at y_crit (100 dps)",
        above_ok and below_ok
        and abs(gp_crit + 1) < mp.mpf("1e-100")
        and abs(hp_crit + 1) < mp.mpf("1e-100")
        and abs(gg_3 - target_flip) < mp.mpf("1e-100")
        and abs(hh_3 + target_flip) < mp.mpf("1e-100"),
        f"above=[{', '.join(above_summary)}]; below=[{', '.join(below_summary)}]; "
        f"(g∘g)'''=+{mp.nstr(gg_3,10)}, (h∘h)'''={mp.nstr(hh_3,10)} (= ±24√5)",
    )

    # --- Check 1.2: Universal lambda-Unfolded Nested 5th Radical across ALL 5 roots ---
    def find_poly_roots_100dps(coeffs_desc):
        """Find all roots of polynomial at 110 dps using mp.polyroots."""
        return mp.polyroots(coeffs_desc, maxsteps=500, extraprec=40)

    # Case A: Bring x^5 + x - y_crit = 0 (right AT the flip threshold!)
    # Case B: Bring x^5 + x - (1 + 2i) = 0
    # Case C: Non-solvable S_5 quintic x^5 - x - 1 = 0
    cases = [
        ("Bring(y_crit)", [1, 0, 0, 0, 1, -y_crit]),
        ("Bring(1+2i)", [1, 0, 0, 0, 1, -(1 + 2j)]),
        ("S5(x^5-x-1)", [1, 0, 0, 0, -1, -1]),
    ]
    all_roots_ok = True
    max_root_err = mp.mpf(0)
    summary_12 = []
    for label, coeffs in cases:
        roots = find_poly_roots_100dps(coeffs)
        assert len(roots) == 5
        a1 = coeffs[4]  # coefficient of x
        a0 = coeffs[5]  # constant term
        for r in roots:
            df_r = 5 * r ** 4 + a1
            lam_opt = 5 * r ** 4 / df_r
            # Test a fixed non-optimal lambda inside the open contraction disk: 0.7 * lam_opt
            lam_test = mp.mpf("0.7") * lam_opt
            mult_pred = abs(1 - lam_test / lam_opt)  # = 0.3 < 1
            assert abs(mult_pred - mp.mpf("0.3")) < mp.mpf("1e-100")
            x = r + mp.mpc("0.01", "0.01")
            for _ in range(250):
                fv = x ** 5 + a1 * x + a0
                x = nested_radical_step(x, 5, lam_test, fv)
            err = abs(x - r)
            if err > max_root_err:
                max_root_err = err
            if err > mp.mpf("1e-95"):
                all_roots_ok = False
        # Also test pure lambda = 1 nested 5th radical x_{n+1} = (x_n + 1)^(1/5) on real root of x^5-x-1=0
        if label == "S5(x^5-x-1)":
            r_real = [r for r in roots if abs(mp.im(r)) < mp.mpf("1e-90")][0]
            x = mp.mpf(1)
            for _ in range(120):
                x = mp.power(x + 1, mp.mpf(1) / 5)
            err_pure = abs(x - r_real)
            assert err_pure < mp.mpf("1e-100")
            summary_12.append(f"{label}:5/5(pure_lam1_err={mp.nstr(err_pure,3)})")
        else:
            summary_12.append(f"{label}:5/5")

    check(
        "1.2 Universal lambda-unfolded nested 5th radical across 15 roots (100 dps)",
        all_roots_ok and max_root_err < mp.mpf("1e-95"),
        f"{'; '.join(summary_12)}; max_err = {mp.nstr(max_root_err, 4)}",
    )

    # --- Check 1.3: Exact Empirical Orders 1.000, 2.000, 3.000 at 200 dps ---
    mp.mp.dps = 200
    x_crit_130 = mp.power(5, mp.mpf("-1") / 4)
    y_crit_130 = x_crit_130 ** 5 + x_crit_130
    # Real root of x^5 - x - 1 = 0 at 200 dps
    r_s5 = mp.mpf("1.1673039782614187")
    for _ in range(12):
        r_s5 = standard_halley_step(r_s5, r_s5 ** 5 - r_s5 - 1, 5 * r_s5 ** 4 - 1, 20 * r_s5 ** 3)

    order_results = {}
    for prob_name, r_star, d_deg, f_fn, df_fn, d2f_fn in [
        ("Bring(y_crit),d=5", x_crit_130, 5,
         lambda x: x ** 5 + x - y_crit_130, lambda x: 5 * x ** 4 + 1, lambda x: 20 * x ** 3),
        ("S5(x^5-x-1),d=5", r_s5, 5,
         lambda x: x ** 5 - x - 1, lambda x: 5 * x ** 4 - 1, lambda x: 20 * x ** 3),
        ("S5(x^5-x-1),d=7", r_s5, 7,
         lambda x: x ** 5 - x - 1, lambda x: 5 * x ** 4 - 1, lambda x: 20 * x ** 3),
    ]:
        # 1) Constant lambda (linear, order 1.000)
        lam_opt = d_deg * (r_star ** (d_deg - 1)) / df_fn(r_star)
        lam_lin = mp.mpf("0.6") * lam_opt  # multiplier = 0.4
        x = r_star + mp.mpf("0.01")
        e_lin = [abs(x - r_star)]
        for _ in range(45):
            x = nested_radical_step(x, d_deg, lam_lin, f_fn(x))
            e_lin.append(abs(x - r_star))
        p_lin = empirical_order(e_lin, floor=mp.mpf("1e-160"))[-1]

        # 2) Adaptive Radical-Newton (quadratic, order 2.000) + exact asymptotic error constant
        x = r_star + mp.mpf("0.01")
        e_quad = [abs(x - r_star)]
        signed_quad = [x - r_star]
        for _ in range(8):
            x = radical_newton_step(x, d_deg, f_fn(x), df_fn(x))
            e_quad.append(abs(x - r_star))
            signed_quad.append(x - r_star)
        p_quad = empirical_order(e_quad, floor=mp.mpf("1e-160"))[-1]
        c_quad_pred = d2f_fn(r_star) / (2 * df_fn(r_star)) - mp.mpf(d_deg - 1) / (2 * r_star)
        c_quad_emp = signed_quad[5] / (signed_quad[4] ** 2)
        c_quad_err = abs(c_quad_emp - c_quad_pred)

        # 3) Adaptive Curved s=-2 Radical-Halley (cubic, order 3.000)
        x = r_star + mp.mpf("0.01")
        e_cub = [abs(x - r_star)]
        for _ in range(5):
            x = radical_halley_step(x, d_deg, f_fn(x), df_fn(x), d2f_fn(x))
            e_cub.append(abs(x - r_star))
        p_cub = empirical_order(e_cub, floor=mp.mpf("1e-160"))[-1]
        order_results[prob_name] = (p_lin, p_quad, p_cub, float(c_quad_err), float(e_cub[-1]))

    orders_ok = all(
        abs(p1 - 1.0) < 1e-3 and abs(p2 - 2.0) < 1e-3 and abs(p3 - 3.0) < 1e-3 and ce < 1e-10 and ef < 1e-110
        for (p1, p2, p3, ce, ef) in order_results.values()
    )
    check(
        "1.3 Exact empirical orders 1.000 / 2.000 / 3.000 (120+ dps)",
        orders_ok,
        "; ".join(
            f"{k}: p=({v[0]:.4f},{v[1]:.4f},{v[2]:.4f}), C2_err={v[3]:.2e}"
            for k, v in order_results.items()
        ),
    )

    # --- Check 1.4: Dedekind S_5 Certification + Exact p-Adic Hensel-Nested 5th Radicals ---
    # Polynomial P(x) = x^5 - x - 1 = [-1, -1, 0, 0, 0, 1]
    P_int = [-1, -1, 0, 0, 0, 1]
    # Mod 2 factorization: (x^2 + x + 1)(x^3 + x^2 + 1)
    f2_a = [1, 1, 1]
    f2_b = [1, 0, 1, 1]
    prod_mod2 = fp_mul(f2_a, f2_b, 2)
    P_mod2 = [c % 2 for c in P_int]
    mod2_ok = (prod_mod2 == P_mod2) and fp_is_irreducible(f2_a, 2) and fp_is_irreducible(f2_b, 2)
    # Mod 3 irreducibility: degree 5 irreducible => 5-cycle in Gal
    P_mod3 = [c % 3 for c in P_int]
    mod3_ok = fp_is_irreducible(P_mod3, 3)
    # Exact discriminant of x^5 + p x + q is 256 p^5 + 3125 q^4
    disc_P = 256 * ((-1) ** 5) + 3125 * ((-1) ** 4)
    assert disc_P == 2869 and disc_P == 19 * 151 and (disc_P % 2 != 0) and (disc_P % 3 != 0)

    # Find smallest two primes p != 5, p not dividing 2869, with simple F_p root of x^5 - x - 1
    def is_prime(n):
        if n < 2:
            return False
        for d in range(2, int(n ** 0.5) + 1):
            if n % d == 0:
                return False
        return True

    # Find smallest two primes p != 5 (p not div 2869) with simple F_p root, PLUS smallest prime p == 1 (mod 5)!
    padic_targets = []
    for p in range(7, 300):
        if not is_prime(p) or p == 5 or disc_P % p == 0:
            continue
        for a0 in range(1, p):
            if (pow(a0, 5, p) - a0 - 1) % p == 0:
                df_a0 = (5 * pow(a0, 4, p) - 1) % p
                if df_a0 != 0:
                    if len(padic_targets) < 2:
                        padic_targets.append((p, a0, df_a0))
                    elif p % 5 == 1 and all(t[0] % 5 != 1 for t in padic_targets):
                        padic_targets.append((p, a0, df_a0))
                    break
        if len(padic_targets) == 3:
            break

    # Exact p-adic 5th root extraction in Z / p^K Z anchored at a0 mod p
    def padic_fifth_root(u, a0, p, K):
        """
        Compute the unique r mod p^K with r^5 == u (mod p^K) and r == a0 (mod p),
        using quadratic Hensel lifting on r^5 - u = 0 (valid since p != 5 and a0 != 0 mod p).
        """
        r = a0 % p
        prec = 1
        while prec < K:
            nxt_prec = min(2 * prec, K)
            mod = p ** nxt_prec
            f = (pow(r, 5, mod) - u) % mod
            df = (5 * pow(r, 4, mod)) % mod
            inv_df = pow(df, -1, mod)
            r = (r - f * inv_df) % mod
            prec = nxt_prec
        return r

    K_PADIC = 100
    padic_summaries = []
    padic_ok = True
    for p, a0, df_a0 in padic_targets:
        modK = p ** K_PADIC
        # 1) Constant-lambda p-adic nested 5th radical:
        # Choose integer lam_p = (5 * a0^4 / P'(a0)) mod p so |T'(x_*)|_p <= 1/p < 1
        lam_p = (5 * pow(a0, 4, p) * pow(df_a0, -1, p)) % p
        assert lam_p != 0
        x_lin = a0
        for _ in range(K_PADIC + 2):
            P_val = (pow(x_lin, 5, modK) - x_lin - 1) % modK
            rhs = (pow(x_lin, 5, modK) - lam_p * P_val) % modK
            x_lin = padic_fifth_root(rhs, a0, p, K_PADIC)
        res_lin = (pow(x_lin, 5, modK) - x_lin - 1) % modK

        # 2) Adaptive Radical-Newton p-adic nested 5th radical (quadratic: 7 steps -> mod p^100!)
        x_rn = a0
        for _ in range(8):
            P_val = (pow(x_rn, 5, modK) - x_rn - 1) % modK
            dP_val = (5 * pow(x_rn, 4, modK) - 1) % modK
            lam_rn = (5 * pow(x_rn, 4, modK) * pow(dP_val, -1, modK)) % modK
            rhs = (pow(x_rn, 5, modK) - lam_rn * P_val) % modK
            x_rn = padic_fifth_root(rhs, a0, p, K_PADIC)
        res_rn = (pow(x_rn, 5, modK) - x_rn - 1) % modK

        ok_p = (res_lin == 0) and (res_rn == 0) and (x_lin == x_rn)
        padic_ok = padic_ok and ok_p
        # Extract first 5 p-adic digits
        digits = []
        tmp = x_rn
        for _ in range(5):
            digits.append(tmp % p)
            tmp //= p
        padic_summaries.append(
            f"Z_{p}(a0={a0},lam={lam_p},gcd(5,p-1)={math.gcd(5,p-1)},digits={digits}...):mod p^{K_PADIC} EXACT"
        )

    check(
        "1.4 Dedekind Gal(x^5-x-1)=S_5 + exact p-adic nested 5th radicals mod p^100",
        mod2_ok and mod3_ok and padic_ok,
        f"disc={disc_P}=19*151; mod2=(deg2)*(deg3); mod3=irred(deg5) => S_5; " + "; ".join(padic_summaries),
    )


# =============================================================================
# SUITE 2: PILLAR 2 — Root-Collision Singularities & Puiseux / Schroder Bypass
# =============================================================================

def run_pillar_2():
    print("\n=== SUITE 2: PILLAR 2 (Root-Collision Singularities & Schroder/Puiseux Unfolding) ===")
    mp.mp.dps = 115

    # Fold m = 2: E_fold(x) = x^5 - 5x, y = -4 => F_2(x) = x^5 - 5x + 4 = (x-1)^2 (x^3+2x^2+3x+4)
    def f_m2(x):
        return x ** 5 - 5 * x + 4

    def df_m2(x):
        return 5 * x ** 4 - 5

    def d2f_m2(x):
        return 20 * x ** 3

    def d3f_m2(x):
        return 60 * x ** 2

    # Triple m = 3: F_3(x) = (x - 1)^3 (x^2 + 1) = x^5 - 3x^4 + 4x^3 - 4x^2 + 3x - 1
    def f_m3(x):
        return ((x - 1) ** 3) * (x ** 2 + 1)

    def df_m3(x):
        return 5 * x ** 4 - 12 * x ** 3 + 12 * x ** 2 - 8 * x + 3

    def d2f_m3(x):
        return 20 * x ** 3 - 36 * x ** 2 + 24 * x - 8

    def d3f_m3(x):
        return 60 * x ** 2 - 72 * x + 24

    # --- Check 2.1: Exact Sublinear Collision Slowdown [NULL] Law ---
    mp.mp.dps = 40
    # (a) Constant lambda = 1/2 at m=2: 1/delta_n - 1/delta_{n/2} ~ (m-1)*A*(n/2) = 2*lam*(n/2) = 1.0 * (n/2)
    lam_c = mp.mpf("0.5")
    N_sub = 4000
    x = mp.mpf("1.05")
    for _ in range(N_sub // 2):
        x = nested_radical_step(x, 5, lam_c, f_m2(x))
    d2_half = x - 1
    for _ in range(N_sub // 2):
        x = nested_radical_step(x, 5, lam_c, f_m2(x))
    d2_full = x - 1
    slope_m2 = float((1 / d2_full - 1 / d2_half) / (N_sub // 2))  # exact asymptotic: 2*lam = 1.0
    ratio_m2 = float(d2_full / d2_half)

    # (b) Constant lambda = 1/2 at m=3: 1/delta_n^2 - 1/delta_{n/2}^2 ~ (m-1)*A*(n/2) = (4*lam/5)*(n/2) = 0.4 * (n/2)
    x = mp.mpf("1.01")
    for _ in range(N_sub // 2):
        x = nested_radical_step(x, 5, lam_c, f_m3(x))
    d3_half = x - 1
    for _ in range(N_sub // 2):
        x = nested_radical_step(x, 5, lam_c, f_m3(x))
    d3_full = x - 1
    slope_m3 = float((1 / (d3_full ** 2) - 1 / (d3_half ** 2)) / (N_sub // 2))  # exact asymptotic: 4*lam/5 = 0.4
    ratio_m3 = float(d3_full / d3_half)

    # (c) Unadjusted Radical-Newton slows to linear rate (1 - 1/m)
    mp.mp.dps = 115
    x_rn2 = mp.mpf("1.1")
    for _ in range(30):
        x_rn2 = radical_newton_step(x_rn2, 5, f_m2(x_rn2), df_m2(x_rn2))
    e2_prev = abs(x_rn2 - 1)
    x_rn2 = radical_newton_step(x_rn2, 5, f_m2(x_rn2), df_m2(x_rn2))
    rate_rn2 = float(abs(x_rn2 - 1) / e2_prev)  # exact 0.5

    x_rn3 = mp.mpf("1.1")
    for _ in range(45):
        x_rn3 = radical_newton_step(x_rn3, 5, f_m3(x_rn3), df_m3(x_rn3))
    e3_prev = abs(x_rn3 - 1)
    x_rn3 = radical_newton_step(x_rn3, 5, f_m3(x_rn3), df_m3(x_rn3))
    rate_rn3 = float(abs(x_rn3 - 1) / e3_prev)  # exact 2/3

    check(
        "2.1 Sublinear [NULL] slowdown O(n^(-1/(m-1))) & RN linear rate (1 - 1/m)",
        abs(slope_m2 - 1.0) < 0.005
        and abs(slope_m3 - 0.4) < 0.03
        and abs(rate_rn2 - 0.5) < 1e-8
        and abs(rate_rn3 - 2.0 / 3.0) < 1e-6,
        f"m=2: d(1/d)/dn={slope_m2:.5f} (exact 1.0), d_4k/d_2k={ratio_m2:.4f}, RN_rate={rate_rn2:.6f}; "
        f"m=3: d(1/d^2)/dn={slope_m3:.5f} (exact 0.4), d_4k/d_2k={ratio_m3:.4f}, RN_rate={rate_rn3:.6f}",
    )

    # --- Check 2.2: Multiplicity-m & Blind Schroder Radical-Newton / Radical-Halley Bypass ---
    mp.mp.dps = 360
    bypass_ok = True
    bypass_details = []
    for m_val, fn, dfn, d2fn, d3fn in [
        (2, f_m2, df_m2, d2f_m2, d3f_m2),
        (3, f_m3, df_m3, d2f_m3, d3f_m3),
    ]:
        # (a) Known multiplicity-m scaled lam_m = m * d * x^(d-1) / F'(x) -> quadratic
        x = mp.mpf("1.08")
        errs_m = [abs(x - 1)]
        for _ in range(10):
            if abs(x - 1) < mp.mpf("1e-110"):
                break
            lam_m = m_val * 5 * (x ** 4) / dfn(x)
            x = nested_radical_step(x, 5, lam_m, fn(x))
            errs_m.append(abs(x - 1))
        ord_m = empirical_order(errs_m, floor=mp.mpf("1e-110"))[-1]

        # (b) Blind Schroder-Radical-Newton (NO knowledge of m!) -> quadratic
        x = mp.mpf("1.08")
        errs_sn = [abs(x - 1)]
        for _ in range(10):
            if abs(x - 1) < mp.mpf("1e-110"):
                break
            u0, u1, _ = schroder_u_jets(fn(x), dfn(x), d2fn(x), d3fn(x))
            x = radical_newton_step(x, 5, u0, u1)
            errs_sn.append(abs(x - 1))
        ord_sn = empirical_order(errs_sn, floor=mp.mpf("1e-110"))[-1]

        # (c) Blind Schroder-Radical-Halley (NO knowledge of m!) -> cubic!
        x = mp.mpf("1.08")
        errs_sh = [abs(x - 1)]
        for _ in range(7):
            if abs(x - 1) < mp.mpf("1e-110"):
                break
            u0, u1, u2 = schroder_u_jets(fn(x), dfn(x), d2fn(x), d3fn(x))
            x = radical_halley_step(x, 5, u0, u1, u2)
            errs_sh.append(abs(x - 1))
        ord_sh = empirical_order(errs_sh, floor=mp.mpf("1e-110"))[-1]

        ok_m = (
            abs(ord_m - 2.0) < 1e-2 and errs_m[-1] < mp.mpf("1e-105")
            and abs(ord_sn - 2.0) < 1e-2 and errs_sn[-1] < mp.mpf("1e-105")
            and abs(ord_sh - 3.0) < 1e-2 and errs_sh[-1] < mp.mpf("1e-105")
        )
        bypass_ok = bypass_ok and ok_m
        bypass_details.append(
            f"m={m_val}: p_lam_m={ord_m:.4f}, p_SN={ord_sn:.4f}, p_SH={ord_sh:.4f}, final_SH={mp.nstr(errs_sh[-1],3)}"
        )

    check(
        "2.2 Multiplicity-m & blind Schroder Radical-Newton (2.0) / Radical-Halley (3.0) at collisions",
        bypass_ok,
        "; ".join(bypass_details),
    )

    # --- Check 2.3: Exact Puiseux Fractional-Rank Unfolding of x^5 - 5x = -4 + eps ---
    # (1+t)^5 - 5(1+t) + 4 = 10 t^2 (1 + t + 1/2 t^2 + 1/10 t^3) = eps = 10 tau^2
    # => s(t) = t * sqrt(1 + t + 1/2 t^2 + 1/10 t^3) = tau
    # Compute exact rational series of sqrt(1 + g(t)) via binomial series (1+g)^(1/2)
    N_PUI = 16
    g_pui = [Fraction(0)] * (N_PUI + 1)
    g_pui[1] = Fraction(1)
    g_pui[2] = Fraction(1, 2)
    g_pui[3] = Fraction(1, 10)
    sqrt_1pg = [Fraction(0)] * (N_PUI + 1)
    sqrt_1pg[0] = Fraction(1)
    g_pow = [Fraction(0)] * (N_PUI + 1)
    g_pow[0] = Fraction(1)
    binom_half = Fraction(1)
    for k in range(1, N_PUI + 1):
        binom_half = binom_half * (Fraction(1, 2) - (k - 1)) / Fraction(k)
        g_pow = fps_mul(g_pow, g_pui, N_PUI)
        for j in range(k, N_PUI + 1):
            sqrt_1pg[j] += binom_half * g_pow[j]
    # s(t) = t * sqrt_1pg(t)
    s_pui = [Fraction(0)] + sqrt_1pg[:N_PUI]
    # Verify s(t)^2 == t^2 + t^3 + 1/2 t^4 + 1/10 t^5 mod t^(N_PUI+1)
    s_sq = fps_mul(s_pui, s_pui, N_PUI)
    expected_sq = [Fraction(0)] * (N_PUI + 1)
    expected_sq[2], expected_sq[3], expected_sq[4], expected_sq[5] = (
        Fraction(1), Fraction(1), Fraction(1, 2), Fraction(1, 10)
    )
    assert s_sq == expected_sq
    # Invert s(t) = tau via exact Hopf antipode!
    c_pui = hopf_antipode_lagrange(s_pui, N_PUI)
    assert c_pui[1] == Fraction(1)
    assert c_pui[2] == Fraction(-1, 2)
    assert c_pui[3] == Fraction(3, 8)
    assert c_pui[4] == Fraction(-3, 10)

    # Evaluate exact Puiseux expansion at eps = +1e-12 (2 real branches) and eps = -1e-12 (2 complex branches)
    pui_max_err = mp.mpf(0)
    for eps_val in [mp.mpf("1e-12"), mp.mpf("-1e-12")]:
        tau_base = mp.sqrt(mp.mpc(eps_val) / 10)
        for sgn in (+1, -1):
            tau = sgn * tau_base
            x_est = mp.mpf(1) + sum(mp.mpf(c_pui[k].numerator) / c_pui[k].denominator * (tau ** k)
                                    for k in range(1, N_PUI + 1))
            res = abs(x_est ** 5 - 5 * x_est - (-4 + eps_val))
            if res > pui_max_err:
                pui_max_err = res

    check(
        "2.3 Exact rational Puiseux unfolding x_pm(eps) of fold x^5-5x=-4+eps (deg 16)",
        pui_max_err < mp.mpf("1e-95"),
        f"c_1..c_6={[str(c_pui[k]) for k in range(1,7)]}; max_res(|eps|=1e-12)={mp.nstr(pui_max_err,4)}",
    )


# =============================================================================
# SUITE 3: PILLAR 3 — Paper-22 Hopf Antipode Jet Engine & Nearest-Collision Radii
# =============================================================================

def run_pillar_3():
    print("\n=== SUITE 3: PILLAR 3 (Paper-22 Hopf Antipode Engine & Exact Collision Radii) ===")
    mp.mp.dps = 110
    N = 17  # Includes k=0..4 for Bring (b_1, b_5, b_9, b_13, b_17)!

    # Build exact Fraction Taylor coefficients a_0..a_N of E(x_0 + eps) - y_0 for all 5 functions:
    # 1) Bring: E_1(x) = x^5 + x at x_0 = 0
    a_bring = [Fraction(0)] * (N + 1)
    a_bring[1] = Fraction(1)
    a_bring[5] = Fraction(1)

    # 2) Lambert W_1: E_2(x) = x e^x at x_0 = 0
    a_w1 = [Fraction(0)] * (N + 1)
    for n in range(1, N + 1):
        a_w1[n] = Fraction(1, math.factorial(n - 1))

    # 3) Hybrid: E_3(x) = x e^x + x^5 at x_0 = 0
    a_hyb = list(a_w1)
    a_hyb[5] += Fraction(1)

    # 4a) Construction-A Phi_{1/2}(x) = (1/2)x + (1/2)ln(x) at x_0 = 1 (y_0 = 1/2)
    a_phi = [Fraction(0)] * (N + 1)
    a_phi[1] = Fraction(1)
    for n in range(2, N + 1):
        a_phi[n] = Fraction((-1) ** (n - 1), 2 * n)

    # 4b) W_2 generator E_{W_2}(x) = x^x = exp((1+eps)*ln(1+eps)) at x_0 = 1 (y_0 = 1)
    # Compute h(eps) = (1+eps)*ln(1+eps) = eps + sum_{n>=2} (-1)^n / (n*(n-1)) eps^n
    h_w2 = [Fraction(0)] * (N + 1)
    h_w2[1] = Fraction(1)
    for n in range(2, N + 1):
        h_w2[n] = Fraction((-1) ** n, n * (n - 1))
    # exp(h_w2) - 1 = sum_{k=1}^N h_w2^k / k!
    a_w2 = [Fraction(0)] * (N + 1)
    h_pow = [Fraction(0)] * (N + 1)
    h_pow[0] = Fraction(1)
    for k in range(1, N + 1):
        h_pow = fps_mul(h_pow, h_w2, N)
        fac = Fraction(1, math.factorial(k))
        for j in range(k, N + 1):
            a_w2[j] += h_pow[j] * fac

    worlds = [
        ("Bring(x^5+x)", a_bring),
        ("Lambert_W1(x*e^x)", a_w1),
        ("Hybrid(x*e^x+x^5)", a_hyb),
        ("ConstA_Phi_1/2", a_phi),
        ("W2(x^x)", a_w2),
    ]

    exact_b = {}
    all_hopf_ok = True
    for name, a_c in worlds:
        b_lag = hopf_antipode_lagrange(a_c, N)
        b_dir = hopf_antipode_direct(a_c, N)
        comp = fps_compose(a_c, b_lag, N)
        identity_series = [Fraction(0)] * (N + 1)
        identity_series[1] = Fraction(1)
        ok = (b_lag == b_dir) and (comp == identity_series)
        all_hopf_ok = all_hopf_ok and ok
        exact_b[name] = b_lag

    # Exact closed-form coefficient checks:
    # Bring: b_{4k+1} = (-1)^k / (4k+1) * C(5k, k), else 0
    bring_closed_ok = True
    for n in range(1, N + 1):
        if (n - 1) % 4 == 0:
            k = (n - 1) // 4
            expected = Fraction((-1) ** k * math.comb(5 * k, k), 4 * k + 1)
        else:
            expected = Fraction(0)
        if exact_b["Bring(x^5+x)"][n] != expected:
            bring_closed_ok = False

    # Lambert W_1: b_n = (-n)^(n-1) / n!
    w1_closed_ok = all(
        exact_b["Lambert_W1(x*e^x)"][n] == Fraction((-n) ** (n - 1), math.factorial(n))
        for n in range(1, N + 1)
    )

    # 100-dps evaluation of Hybrid(x*e^x + x^5) at y = 0.02 using high-order Hopf antipode (order 90)
    N_HI = 90
    a_hyb_mp = [mp.mpf(0)] + [mp.mpf(1) / mp.factorial(n - 1) for n in range(1, N_HI + 1)]
    a_hyb_mp[5] += 1
    b_hyb_mp = mp_lagrange_antipode(a_hyb_mp, N_HI)
    y_test = mp.mpf("0.02")
    x_hyb_series = sum(b_hyb_mp[n] * (y_test ** n) for n in range(1, N_HI + 1))
    res_hyb_100 = abs(x_hyb_series * mp.exp(x_hyb_series) + x_hyb_series ** 5 - y_test)

    # Cross-check Phi_{1/2}^{-1}(1/2 + eta) == W_1(e^(1 + 2*eta)) and W_2^{-1}(1 + eta) == exp(W_1(ln(1+eta)))
    eta_t = mp.mpf("0.01")
    phi_ser = 1 + sum(mp.mpf(exact_b["ConstA_Phi_1/2"][n].numerator) / exact_b["ConstA_Phi_1/2"][n].denominator * (eta_t ** n)
                      for n in range(1, N + 1))
    phi_exact = mp.lambertw(mp.exp(1 + 2 * eta_t))
    err_phi = abs(phi_ser - phi_exact)

    w2_ser = 1 + sum(mp.mpf(exact_b["W2(x^x)"][n].numerator) / exact_b["W2(x^x)"][n].denominator * (eta_t ** n)
                     for n in range(1, N + 1))
    w2_exact = mp.exp(mp.lambertw(mp.log(1 + eta_t)))
    err_w2 = abs(w2_ser - w2_exact)

    check(
        "3.1 Exact rational Hopf antipode mod eta^18 across 5 worlds + 100-dps hybrid check",
        all_hopf_ok and bring_closed_ok and w1_closed_ok
        and res_hyb_100 < mp.mpf("1e-95")
        and err_phi < mp.mpf("1e-35")
        and err_w2 < mp.mpf("1e-25"),
        f"Bring_b[1,5,9,13,17]={[int(exact_b['Bring(x^5+x)'][k]) for k in (1,5,9,13,17)]}; "
        f"Hyb_b[1..6]={[str(exact_b['Hybrid(x*e^x+x^5)'][k]) for k in range(1,7)]}; "
        f"Hyb_res(100dps)={mp.nstr(res_hyb_100,3)}",
    )
    print("  [DATA 3.1] Exact rational Hopf antipode b_1..b_8:")
    for wname in ["Bring(x^5+x)", "Lambert_W1(x*e^x)", "Hybrid(x*e^x+x^5)", "ConstA_Phi_1/2", "W2(x^x)"]:
        print(f"    {wname:20s}: {[str(exact_b[wname][k]) for k in range(1, 9)]}")

    # --- Check 3.2: Exact Nearest-Collision Convergence Radii & Cauchy-Hadamard Agreement ---
    mp.mp.dps = 60
    # 1) Bring exact fold radius
    R_bring = mp.mpf(4) / mp.power(5, mp.mpf(5) / 4)
    # 2) Lambert W_1 exact fold radius
    R_w1 = mp.exp(-1)
    # 3) Hybrid E_3'(z) = (1 + z) e^z + 5 z^4 = 0: find complex fold roots in all 4 quadrants!
    hyb_folds = []
    seeds = [
        mp.mpc("0.5", "0.5"), mp.mpc("0.5", "-0.5"),
        mp.mpc("-0.5", "0.5"), mp.mpc("-0.5", "-0.5"),
        mp.mpc("-1.0", "1.5"), mp.mpc("-1.0", "-1.5"),
    ]
    for z0 in seeds:
        z = z0
        for _ in range(30):
            g = (1 + z) * mp.exp(z) + 5 * z ** 4
            dg = (2 + z) * mp.exp(z) + 20 * z ** 3
            z = z - g / dg
        if abs((1 + z) * mp.exp(z) + 5 * z ** 4) < mp.mpf("1e-50"):
            if all(abs(z - prev[0]) > mp.mpf("1e-10") for prev in hyb_folds):
                y_f = z * mp.exp(z) + z ** 5
                hyb_folds.append((z, y_f, abs(y_f)))
    hyb_folds.sort(key=lambda t: t[2])
    # Verify the nearest fold pair lies on the principal sheet from (x=0, y=0) via straight radial homotopy!
    z_hyb_star, y_hyb_star, R_hyb = hyb_folds[0]
    # Track from y=0 to 0.999 * y_hyb_star and confirm x approaches z_hyb_star!
    t_grid = [mp.mpf(k) / 80 for k in range(81)]
    x_near_fold, _ = homotopy_track(
        mp.mpc(0),
        lambda xx, tt: (
            xx * mp.exp(xx) + xx ** 5 - tt * mp.mpf("0.999") * y_hyb_star,
            (1 + xx) * mp.exp(xx) + 5 * xx ** 4,
            (2 + xx) * mp.exp(xx) + 20 * xx ** 3,
            -mp.mpf("0.999") * y_hyb_star,
        ),
        t_grid,
        d_rad=1,
    )
    principal_sheet_ok = abs(x_near_fold - z_hyb_star) < mp.mpf("0.04")

    # 4) Construction-A Phi_{1/2} exact fold radius sqrt(1 + pi^2 / 4)
    R_phi = mp.sqrt(1 + (mp.pi ** 2) / 4)
    # 5) W_2 exact fold radius 1 - exp(-1/e)
    R_w2 = 1 - mp.exp(-mp.exp(-1))

    # Cauchy-Hadamard empirical radii from high-order Hopf antipode coefficients (N_CH = 72)
    N_CH = 72
    # Bring: |b_{4k+1}|^(-1/(4k+1))
    R_bring_emp = mp.power(abs(mp.mpf(math.comb(5 * 18, 18)) / (4 * 18 + 1)), mp.mpf(-1) / (4 * 18 + 1))
    # W_1: |b_n|^(-1/n)
    R_w1_emp = mp.power(mp.power(N_CH, N_CH - 1) / mp.factorial(N_CH), mp.mpf(-1) / N_CH)
    # Hybrid: use b_hyb_mp (already computed up to 85!), take min over last 12 terms (handles complex conjugate oscillation!)
    R_hyb_emp = min(mp.power(abs(b_hyb_mp[n]), mp.mpf(-1) / n) for n in range(74, 86))

    # Phi_{1/2} high-order antipode
    a_phi_mp = [mp.mpf(0), mp.mpf(1)] + [mp.mpf((-1) ** (n - 1)) / (2 * n) for n in range(2, N_CH + 1)]
    b_phi_mp = mp_lagrange_antipode(a_phi_mp, N_CH)
    R_phi_emp = min(mp.power(abs(b_phi_mp[n]), mp.mpf(-1) / n) for n in range(N_CH - 10, N_CH + 1))

    # W_2 high-order antipode: compute a_w2_mp cleanly via exp(h) ODE: E' = E * (1 + ln(1+eps))
    # Faster exact Taylor recursion for E(eps) = exp((1+eps)ln(1+eps)): E'(eps) = E(eps)*(1 + sum_{k>=1} (-1)^(k-1)/k eps^k)
    ln1pe = [mp.mpf(1)] + [mp.mpf((-1) ** (k - 1)) / k for k in range(1, N_CH + 1)]
    E_w2_mp = [mp.mpf(0)] * (N_CH + 1)
    E_w2_mp[0] = mp.mpf(1)
    for n in range(N_CH):
        E_w2_mp[n + 1] = sum(E_w2_mp[j] * ln1pe[n - j] for j in range(n + 1)) / (n + 1)
    E_w2_mp[0] = mp.mpf(0)  # subtract y_0 = 1
    b_w2_mp = mp_lagrange_antipode(E_w2_mp, N_CH)
    # Ratio test for single real branch point R_w2: |b_{n-1}/b_n| * (n/(n-1))? Actually simple root-test & Richardson ratio!
    # For algebraic sqrt branch point, b_n ~ C n^(-3/2) R^(-n), so R_n = |b_{n-1}/b_n| * ((n-1)/n)^(3/2) -> R_w2 very fast!
    R_w2_emp = abs(b_w2_mp[N_CH - 1] / b_w2_mp[N_CH]) * mp.power(mp.mpf(N_CH - 1) / N_CH, mp.mpf("1.5"))
    # Similarly Richardson-corrected Bring & W_1 ratios (b_n ~ C n^(-3/2) R^(-n))
    R_w1_rich = abs((mp.power(N_CH - 1, N_CH - 2) / mp.factorial(N_CH - 1)) /
                    (mp.power(N_CH, N_CH - 1) / mp.factorial(N_CH))) * mp.power(mp.mpf(N_CH - 1) / N_CH, mp.mpf("1.5"))

    # Note: raw |b_n|^(-1/n) has O(ln(n)/n) ~ 0.06 multiplicative bias for n^(-3/2) factor;
    # correcting for algebraic fold exponent n^(-3/2) gives (n^(3/2) |b_n|)^(-1/n) accurate to ~1%!
    R_hyb_corr = min(mp.power(mp.power(n, mp.mpf("1.5")) * abs(b_hyb_mp[n]), mp.mpf(-1) / n) for n in range(74, 86))
    R_phi_corr = min(mp.power(mp.power(n, mp.mpf("1.5")) * abs(b_phi_mp[n]), mp.mpf(-1) / n) for n in range(N_CH - 10, N_CH + 1))
    R_bring_corr = mp.power(mp.power(73, mp.mpf("1.5")) * abs(mp.mpf(math.comb(5 * 18, 18)) / 73), mp.mpf(-1) / 73)

    radii_ok = (
        principal_sheet_ok
        and abs(R_bring_corr - R_bring) / R_bring < mp.mpf("0.02")
        and abs(R_w1_rich - R_w1) / R_w1 < mp.mpf("1e-3")
        and abs(R_hyb_corr - R_hyb) / R_hyb < mp.mpf("0.02")
        and abs(R_phi_corr - R_phi) / R_phi < mp.mpf("0.03")
        and abs(R_w2_emp - R_w2) / R_w2 < mp.mpf("1e-3")
    )
    check(
        "3.2 Exact nearest-collision fold radii & Cauchy-Hadamard verification (all 5 worlds)",
        radii_ok,
        f"R_BR={mp.nstr(R_bring,12)} (emp {mp.nstr(R_bring_corr,7)}); "
        f"R_W1={mp.nstr(R_w1,12)} (emp {mp.nstr(R_w1_rich,7)}); "
        f"R_Hyb={mp.nstr(R_hyb,12)} (emp {mp.nstr(R_hyb_corr,7)}, z*={mp.nstr(z_hyb_star,10)}, y*={mp.nstr(y_hyb_star,10)}); "
        f"R_Phi={mp.nstr(R_phi,12)} (emp {mp.nstr(R_phi_corr,7)}); "
        f"R_W2={mp.nstr(R_w2,12)} (emp {mp.nstr(R_w2_emp,7)})",
    )


# =============================================================================
# SUITE 4: PILLAR 4 — Collision-Avoiding Homotopy & Full S_5 Braid Monodromy
# =============================================================================

def match_permutation(end_roots, base_roots, tol=mp.mpf("1e-40")):
    """Extract exact permutation tuple p where end_roots[i] == base_roots[p[i]]."""
    perm = []
    for er in end_roots:
        best_j = None
        best_d = mp.mpf("1e10")
        for j, br in enumerate(base_roots):
            d = abs(er - br)
            if d < best_d:
                best_d = d
                best_j = j
        assert best_d < tol, f"Root match failed: min_dist={best_d}"
        perm.append(best_j)
    assert sorted(perm) == list(range(len(base_roots))), f"Not a bijection: {perm}"
    return tuple(perm)


def perm_compose(p, q):
    """Composition (p o q)(i) = p[q[i]]."""
    return tuple(p[q[i]] for i in range(len(p)))


def perm_cycles(p):
    seen = set()
    cycles = []
    for i in range(len(p)):
        if i not in seen:
            cyc = []
            cur = i
            while cur not in seen:
                seen.add(cur)
                cyc.append(cur)
                cur = p[cur]
            if len(cyc) > 1:
                cycles.append(tuple(cyc))
    return cycles


def generate_group(gens):
    """BFS exact finite permutation group closure."""
    n = len(gens[0])
    ident = tuple(range(n))
    group = {ident}
    q = deque([ident])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = perm_compose(g, cur)
            if nxt not in group:
                group.add(nxt)
                q.append(nxt)
    return group


def run_pillar_4():
    print("\n=== SUITE 4: PILLAR 4 (Complex-Rank Collision-Avoiding Homotopy & S_5 Braid Monodromy) ===")
    mp.mp.dps = 65

    # --- Check 4.1: Steering Around Real Fold x^5 - 5x = y across y = -4 ---
    # Start at y = -5 (1 real root + 2 conjugate pairs) -> End at y = -3 (3 real roots + 1 conjugate pair)
    roots_start = mp.polyroots([1, 0, 0, 0, -5, 5], maxsteps=400, extraprec=30)
    roots_end_ref = mp.polyroots([1, 0, 0, 0, -5, 3], maxsteps=400, extraprec=30)
    t_arc = [mp.mpf(k) / 60 for k in range(61)]

    def track_fold_detour(sign_halfplane):
        # gamma(t) = -4 - exp(-i * sign * pi * t)
        # At t=0: -5; at t=0.5: -4 + i*sign; at t=1: -3
        # dgamma/dt = +i * sign * pi * exp(-i * sign * pi * t)
        out = []
        max_r = mp.mpf(0)
        for r0 in roots_start:
            def fj(x, t):
                e = mp.exp(-1j * sign_halfplane * mp.pi * t)
                gam = -4 - e
                dgam = 1j * sign_halfplane * mp.pi * e
                return (x ** 5 - 5 * x - gam, 5 * x ** 4 - 5, 20 * x ** 3, -dgam)
            rf, mr = homotopy_track(r0, fj, t_arc, d_rad=5)
            out.append(rf)
            if mr > max_r:
                max_r = mr
        return out, max_r

    end_upper, res_up = track_fold_detour(+1)
    end_lower, res_lo = track_fold_detour(-1)
    perm_up = match_permutation(end_upper, roots_end_ref, tol=mp.mpf("1e-50"))
    perm_lo = match_permutation(end_lower, roots_end_ref, tol=mp.mpf("1e-50"))
    # Relative monodromy perm_lo o perm_up^{-1}
    inv_up = [0] * 5
    for i, v in enumerate(perm_up):
        inv_up[v] = i
    rel_perm = perm_compose(perm_lo, tuple(inv_up))
    rel_cycles = perm_cycles(rel_perm)
    # Check swapped roots are the two newly-born real roots near x = 1!
    is_fold_transposition = (len(rel_cycles) == 1 and len(rel_cycles[0]) == 2)
    swapped_pair = [roots_end_ref[i] for i in rel_cycles[0]] if is_fold_transposition else []
    both_real_near_1 = all(abs(mp.im(z)) < mp.mpf("1e-50") and abs(mp.re(z) - 1) < mp.mpf("0.5")
                           for z in swapped_pair)

    check(
        "4.1 Steering around real fold x^5-5x=-4 via upper/lower complex detours (<1e-55)",
        res_up < mp.mpf("1e-55") and res_lo < mp.mpf("1e-55")
        and is_fold_transposition and both_real_near_1,
        f"max_res={mp.nstr(max(res_up, res_lo),3)}; rel_monodromy={rel_cycles}; "
        f"swapped_real_roots=({mp.nstr(mp.re(swapped_pair[0]),7)}, {mp.nstr(mp.re(swapped_pair[1]),7)})",
    )

    # --- Check 4.2: Full Non-Solvable S_5 Braid Monodromy of Bring Quintic x^5 + x = y ---
    # Basepoint y_0 = 0 has exact 5 roots: x_0 = 0, x_{j+1} = exp(i * pi * (2j+1) / 4) (j=0,1,2,3)
    base_roots = [mp.mpc(0)] + [mp.exp(1j * mp.pi * (2 * j + 1) / 4) for j in range(4)]
    R_br = mp.mpf(4) / mp.power(5, mp.mpf(5) / 4)
    rho = mp.mpf("0.08")

    def bring_loop_track(j_idx):
        """
        Piecewise-smooth lollipop loop Gamma_j around y_j = R_br * exp(i * theta_j):
          Seg 1 (outward ray):  0 -> (R_br - rho) * u_j
          Seg 2 (CCW circle):   y_j - rho * u_j * exp(i * 2*pi*s), s in [0, 1]
          Seg 3 (inward ray):   (R_br - rho) * u_j -> 0
        """
        u_j = mp.exp(1j * mp.pi * (2 * j_idx + 1) / 4)
        y_j = R_br * u_j
        L_ray = R_br - rho
        t_ray = [mp.mpf(k) / 28 for k in range(29)]
        t_circ = [mp.mpf(k) / 48 for k in range(49)]
        end_r = []
        max_res = mp.mpf(0)
        for r0 in base_roots:
            # Seg 1: outward ray
            x1, mr1 = homotopy_track(
                r0,
                lambda x, t: (x ** 5 + x - t * L_ray * u_j, 5 * x ** 4 + 1, 20 * x ** 3, -L_ray * u_j),
                t_ray,
                d_rad=5,
            )
            # Seg 2: CCW circle around y_j
            x2, mr2 = homotopy_track(
                x1,
                lambda x, s: (
                    x ** 5 + x - (y_j - rho * u_j * mp.exp(2j * mp.pi * s)),
                    5 * x ** 4 + 1,
                    20 * x ** 3,
                    +2j * mp.pi * rho * u_j * mp.exp(2j * mp.pi * s),
                ),
                t_circ,
                d_rad=5,
            )
            # Seg 3: inward ray back to 0
            x3, mr3 = homotopy_track(
                x2,
                lambda x, t: (x ** 5 + x - (1 - t) * L_ray * u_j, 5 * x ** 4 + 1, 20 * x ** 3, +L_ray * u_j),
                t_ray,
                d_rad=5,
            )
            end_r.append(x3)
            max_res = max(max_res, mr1, mr2, mr3)
        return end_r, max_res

    sigmas = []
    max_mono_res = mp.mpf(0)
    transpositions_exact = True
    for j in range(4):
        end_r, mr = bring_loop_track(j)
        max_mono_res = max(max_mono_res, mr)
        sig = match_permutation(end_r, base_roots, tol=mp.mpf("1e-50"))
        sigmas.append(sig)
        cycs = perm_cycles(sig)
        if cycs != [(0, j + 1)]:
            transpositions_exact = False

    G_mono = generate_group(sigmas)

    # Also track infinity loop Gamma_inf: out to y = 2, CCW circle |y| = 2, back to y = 0
    t_r2 = [mp.mpf(k) / 30 for k in range(31)]
    t_c2 = [mp.mpf(k) / 64 for k in range(65)]
    end_inf = []
    for r0 in base_roots:
        x1, mr1 = homotopy_track(r0, lambda x, t: (x ** 5 + x - 2 * t, 5 * x ** 4 + 1, 20 * x ** 3, mp.mpf(-2)), t_r2, d_rad=5)
        x2, mr2 = homotopy_track(
            x1,
            lambda x, s: (x ** 5 + x - 2 * mp.exp(2j * mp.pi * s), 5 * x ** 4 + 1, 20 * x ** 3, -4j * mp.pi * mp.exp(2j * mp.pi * s)),
            t_c2,
            d_rad=5,
        )
        x3, mr3 = homotopy_track(x2, lambda x, t: (x ** 5 + x - 2 * (1 - t), 5 * x ** 4 + 1, 20 * x ** 3, mp.mpf(+2)), t_r2, d_rad=5)
        end_inf.append(x3)
        max_mono_res = max(max_mono_res, mr1, mr2, mr3)
    sig_inf = match_permutation(end_inf, base_roots, tol=mp.mpf("1e-50"))
    # Product of generators in counterclockwise order (note right-to-left vs left-to-right path action!)
    prod_lr = perm_compose(sigmas[3], perm_compose(sigmas[2], perm_compose(sigmas[1], sigmas[0])))
    prod_rl = perm_compose(sigmas[0], perm_compose(sigmas[1], perm_compose(sigmas[2], sigmas[3])))
    inf_matches = (sig_inf == prod_lr) or (sig_inf == prod_rl)

    check(
        "4.2 Full non-solvable S_5 braid monodromy of Bring quintic (order = 120, <1e-55)",
        transpositions_exact and len(G_mono) == 120 and inf_matches and max_mono_res < mp.mpf("1e-55"),
        f"sigma_0..3={[perm_cycles(s)[0] for s in sigmas]}; |<sigma_0..3>|={len(G_mono)}=|S_5|; "
        f"Gamma_inf={perm_cycles(sig_inf)[0]}; max_res={mp.nstr(max_mono_res,3)}",
    )

    # --- Check 4.3: Hybrid Transcendental & Construction-A Complex-Rank Inversion ---
    # (a) Homotopy-invert x*e^x + x^5 = 2 + 3i from y = 0 (x = 0)
    y_hyb_target = mp.mpc(2, 3)
    t_h = [mp.mpf(k) / 45 for k in range(46)]
    x_hyb_hom, res_hyb_hom = homotopy_track(
        mp.mpc(0),
        lambda x, t: (
            x * mp.exp(x) + x ** 5 - t * y_hyb_target,
            (1 + x) * mp.exp(x) + 5 * x ** 4,
            (2 + x) * mp.exp(x) + 20 * x ** 3,
            -y_hyb_target,
        ),
        t_h,
        d_rad=5,
    )
    # Cross-check with constant-lambda unfolded nested 5th radical AND cubic Radical-Halley
    df_hs = (1 + x_hyb_hom) * mp.exp(x_hyb_hom) + 5 * x_hyb_hom ** 4
    lam_hs = mp.mpf("0.75") * (5 * x_hyb_hom ** 4 / df_hs)
    x_hyb_rad = x_hyb_hom + mp.mpc("0.02", "-0.02")
    for _ in range(140):
        fv = x_hyb_rad * mp.exp(x_hyb_rad) + x_hyb_rad ** 5 - y_hyb_target
        x_hyb_rad = nested_radical_step(x_hyb_rad, 5, lam_hs, fv)
    x_hyb_rh = x_hyb_hom + mp.mpc("0.05", "-0.05")
    for _ in range(6):
        fv = x_hyb_rh * mp.exp(x_hyb_rh) + x_hyb_rh ** 5 - y_hyb_target
        dfv = (1 + x_hyb_rh) * mp.exp(x_hyb_rh) + 5 * x_hyb_rh ** 4
        d2fv = (2 + x_hyb_rh) * mp.exp(x_hyb_rh) + 20 * x_hyb_rh ** 3
        x_hyb_rh = radical_halley_step(x_hyb_rh, 5, fv, dfv, d2fv)
    hyb_agree = max(abs(x_hyb_hom - x_hyb_rad), abs(x_hyb_hom - x_hyb_rh))

    # (b) Construction-A complex-rank inverse A_q^{-1}(y, b) = Phi_q^{-1}(Phi_q(y) - Phi_q(b))
    # Fix positive reals y_val = 5, b_val = 2 (at q=0: x = 5-2 = 3; at q=1: x = 5/2 = 2.5)
    y_ca = mp.mpf(5)
    b_ca = mp.mpf(2)
    ranks_q = [
        mp.mpc(0, 0),
        mp.mpc("0.5", 0),
        mp.mpc(1, 0),
        mp.mpc("0.5", "0.5"),
        mp.mpc("0.75", "-0.4"),
        mp.mpc(2, 1),
    ]
    ca_max_err = mp.mpf(0)
    ca_summary = []
    t_ca = [mp.mpf(k) / 40 for k in range(41)]
    for q_target in ranks_q:
        # Homotopy along straight line q(t) = t * q_target from q=0 (x(0) = y_ca - b_ca = 3)
        # Equation: Phi_{q(t)}(x) - (Phi_{q(t)}(y_ca) - Phi_{q(t)}(b_ca)) = 0
        # i.e. (1 - q)(x - y_ca + b_ca) + q * (ln(x) - ln(y_ca) + ln(b_ca)) = 0
        def ca_fj(x, t):
            q = t * q_target
            dq = q_target
            F = (1 - q) * (x - y_ca + b_ca) + q * (mp.log(x) - mp.log(y_ca) + mp.log(b_ca))
            dFx = (1 - q) + q / x
            d2Fx = -q / (x ** 2)
            dFt = dq * (-(x - y_ca + b_ca) + (mp.log(x) - mp.log(y_ca) + mp.log(b_ca)))
            return F, dFx, d2Fx, dFt

        x_inv, mr_ca = homotopy_track(y_ca - b_ca, ca_fj, t_ca, d_rad=5)
        # Verify forward round-trip Phi_q(x_inv) + Phi_q(b_ca) == Phi_q(y_ca)
        phi_q = lambda z: (1 - q_target) * z + q_target * mp.log(z)
        rt_err = abs(phi_q(x_inv) + phi_q(b_ca) - phi_q(y_ca))
        # Also cross-check against closed-form Lambert W_1 formula for q not in {0, 1}
        w_err = mp.mpf(0)
        if abs(q_target) > 1e-12 and abs(q_target - 1) > 1e-12:
            # Check exact Lambert equation: ((1-q)/q * x) * exp((1-q)/q * x) == (1-q)/q * exp(w/q)
            w_rhs = phi_q(y_ca) - phi_q(b_ca)
            u_lhs = ((1 - q_target) / q_target) * x_inv
            w_err = abs(u_lhs * mp.exp(u_lhs) - ((1 - q_target) / q_target) * mp.exp(w_rhs / q_target))
        elif abs(q_target) <= 1e-12:
            w_err = abs(x_inv - (y_ca - b_ca))
        else:
            w_err = abs(x_inv - (y_ca / b_ca))
        ca_max_err = max(ca_max_err, mr_ca, rt_err, w_err)
        ca_summary.append(f"q={mp.nstr(q_target,4)}->x={mp.nstr(x_inv,6)}")

    check(
        "4.3 Hybrid x*e^x+x^5=2+3i cross-check & Construction-A complex-rank inverse (<1e-55)",
        res_hyb_hom < mp.mpf("1e-55") and hyb_agree < mp.mpf("1e-55") and ca_max_err < mp.mpf("1e-55"),
        f"Hyb_root={mp.nstr(x_hyb_hom,14)}, 3way_diff={mp.nstr(hyb_agree,3)}; "
        f"ConstA_max_err={mp.nstr(ca_max_err,3)} ({len(ranks_q)} ranks)",
    )
    print("  [DATA 4.3] Construction-A A_q^{-1}(5, 2) across complex ranks:")
    for item in ca_summary:
        print(f"    {item}")


def main():
    print("Running Verification Suite: Infinite Nested Radicals, Hopf Antipode & Complex-Rank Inversion")
    run_pillar_1()
    run_pillar_2()
    run_pillar_3()
    run_pillar_4()
    dt = time.perf_counter() - T0
    print(f"\nSUMMARY: {CHECKS_PASSED} / {CHECKS_TOTAL} checks PASSED, 0 FAILED in {dt:.2f} s")


if __name__ == "__main__":
    main()
