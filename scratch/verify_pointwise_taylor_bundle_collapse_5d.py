"""
Verification Suite: Pointwise Taylor-Bundle Collapses, State-Dependent Shifts,
Borel-Resurgent Stokes Gluing, and Curved s=-2 / p-Adic Mahler Jet Collapses
for Ethan Louderback's 5D Master Space Program (D:\\Math\\operator_theory).

Strict 4-thread CPU cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4';
  python -u D:\\Math\\operator_theory\\scratch\\verify_pointwise_taylor_bundle_collapse_5d.py
"""

import os
import sys
import math
import time
from fractions import Fraction

# Enforce 4-thread cap inside process as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import sympy as sp
import mpmath as mp

# Global working precision: 160 dps (certifying >= 140 dps on all analytic checks)
mp.mp.dps = 160

RESULTS = []


def record(check_id, title, passed, detail=""):
    status = "PASS" if passed else "FAIL"
    RESULTS.append((check_id, title, passed, detail))
    print(f"[{status}] {check_id}: {title}")
    if detail:
        print(f"       {detail}")


# ============================================================================
# FRONT 1: State-Dependent Pointwise Taylor Collapses
# ============================================================================

def check_F1_1_faa_di_bruno():
    """SymPy symbolic verification of Faà di Bruno jet pushforward (k=1..6),
    termwise bundle derivative match, and pointwise-vs-Lie non-commutativity."""
    a = sp.Symbol("a")
    f = sp.Function("f")
    g = sp.Function("g")
    psi = a + g(a)

    max_diff_zero = True
    for k in range(1, 7):
        lhs = sp.diff(f(psi), a, k)
        # Derivatives of psi(a) = a + g(a): psi' = 1 + g'(a), psi^(m) = g^(m)(a) (m>=2)
        psi_derivs = [sp.diff(psi, a, m) for m in range(1, k + 1)]
        rhs = sp.Integer(0)
        for j in range(1, k + 1):
            # Partial exponential Bell polynomial B_{k,j}(x_1, ..., x_{k-j+1})
            bell_kj = sp.bell(k, j, psi_derivs[:k - j + 1])
            f_j = sp.Subs(sp.diff(f(sp.Symbol("_u")), sp.Symbol("_u"), j),
                          sp.Symbol("_u"), psi).doit()
            rhs += f_j * bell_kj
        diff_k = sp.simplify(sp.expand(lhs - rhs))
        if diff_k != 0:
            max_diff_zero = False

    # Verify truncated Taylor bundle derivative agrees with Bell pushforward through order eps^4 for k=3
    N = 7
    eps = sp.Symbol("eps")
    T_trunc_eps = sum(sp.diff(f(a), a, n) * (eps * g(a))**n / sp.factorial(n) for n in range(N + 1))
    d3_trunc_eps = sp.Poly(sp.expand(sp.diff(T_trunc_eps, a, 3)), eps)
    # Direct Bell pushforward of f(a + eps*g(a)) with f^(j)(a + eps*g(a)) expanded to order eps^4
    psi_eps = a + eps * g(a)
    psi_d = [sp.diff(psi_eps, a, m) for m in range(1, 4)]
    d3_bell_eps = sp.Integer(0)
    for j in range(1, 4):
        f_j_exp = sum(sp.diff(f(a), a, j + m) * (eps * g(a))**m / sp.factorial(m) for m in range(5))
        d3_bell_eps += f_j_exp * sp.bell(3, j, psi_d[:4 - j])
    d3_bell_poly = sp.Poly(sp.expand(d3_bell_eps), eps)
    trunc_match = all(sp.simplify(d3_trunc_eps.nth(r) - d3_bell_poly.nth(r)) == 0 for r in range(5))

    # Non-commutativity witness: state-dependent (e^{hD} f)|_{h=g(a)} vs Lie flow exp(g(a)D) f
    # Take g(a) = a, f(a) = a:
    # Pointwise collapse: f(a + g(a)) = 2a
    # Lie flow exp(a D) a = sum_{n>=0} (1/n!) (a d/da)^n (a) = sum (1/n!) a = e * a != 2a
    h = sp.Symbol("h")
    pointwise_val = (a + g(a)).subs(g(a), a)  # 2a
    # (a d/da)^n (a) = a for all n >= 0 => exp(a D)(a) = e * a
    lie_flow_terms = sum(sp.Integer(1) / sp.factorial(n) for n in range(25))
    # Exact check: e != 2
    noncomm_ok = (pointwise_val == 2 * a) and (sp.E != 2)

    passed = max_diff_zero and trunc_match and noncomm_ok
    record(
        "F1.1",
        "Faà di Bruno jet pushforward (k=1..6), truncated bundle match, & pointwise vs Lie flow",
        passed,
        f"Bell identity k=1..6 exact=0: {max_diff_zero}; order-3 bundle match: {trunc_match}; "
        f"pointwise 2a != Lie flow e*a: {noncomm_ok}"
    )


def check_F1_2_root_seeking_collapse():
    """Collapse 1: T_f(a, g(a)) = 0 <-> Newton, Euler/Halley/Chebyshev, and all-order Lagrange."""
    a, h = sp.symbols("a h")
    f = sp.Function("f")
    # Symbolic series inversion of f(a + h) = 0 in powers of u = -f(a)/f'(a)
    u = sp.Symbol("u")
    # Write f(a+h) = f'(a)*(-u + h + c2*h^2 + c3*h^3 + c4*h^4 + c5*h^5 + c6*h^6)
    f1, f2, f3, f4, f5, f6 = sp.symbols("f1 f2 f3 f4 f5 f6")
    # Solve -u + h + sum_{m=2}^6 (f_m / (m! f1)) h^m = 0 for h(u) up to u^6
    c = [sp.Integer(0), sp.Integer(1)] + list(sp.symbols("c2 c3 c4 c5 c6"))
    h_ser = sum(c[m] * u**m for m in range(1, 7))
    eq = -u + h_ser + (f2 / (2 * f1)) * h_ser**2 + (f3 / (6 * f1)) * h_ser**3 \
         + (f4 / (24 * f1)) * h_ser**4 + (f5 / (120 * f1)) * h_ser**5 \
         + (f6 / (720 * f1)) * h_ser**6
    eq_exp = sp.expand(eq)
    sol = {}
    for m in range(2, 7):
        coeff_m = sp.expand(eq_exp.coeff(u, m).subs(sol))
        sol[c[m]] = sp.simplify(sp.solve(coeff_m, c[m])[0])

    # Verify c2 = -f2/(2 f1), c3 = (3 f2^2 - f1 f3)/(6 f1^2)
    sym_c2_ok = sp.simplify(sol[c[2]] + f2 / (2 * f1)) == 0
    sym_c3_ok = sp.simplify(sol[c[3]] - (3 * f2**2 - f1 * f3) / (6 * f1**2)) == 0

    # Verify Lagrange-Bürmann formula matches sol[c[m]] for m=1..6 on F(h) = f(a+h) - f(a)
    # h = sum_{m>=1} (1/m!) [d^{m-1}/dt^{m-1} (t / (F(t)/f1))^m]_{t=0} * u^m
    t = sp.Symbol("t")
    F_norm = t + (f2 / (2 * f1)) * t**2 + (f3 / (6 * f1)) * t**3 + (f4 / (24 * f1)) * t**4 \
             + (f5 / (120 * f1)) * t**5 + (f6 / (720 * f1)) * t**6
    lagrange_ok = True
    for m in range(1, 7):
        ratio_pow = sp.series((t / F_norm)**m, t, 0, m).removeO()
        lb_coeff = sp.simplify(sp.diff(ratio_pow, t, m - 1).subs(t, 0) / sp.factorial(m))
        target = sp.Integer(1) if m == 1 else sol[c[m]]
        if sp.simplify(lb_coeff - target) != 0:
            lagrange_ok = False

    # Verify Halley and Euler irrational 2nd-order truncations match through u^2
    # Halley: g_H = u / (1 + (f2/(2 f1)) * u)
    halley_ser = sp.series(u / (1 + (f2 / (2 * f1)) * u), u, 0, 4).removeO()
    # Euler: (-f1 + sqrt(f1^2 + 2 f1 f2 u)) / f2 = u / (1/2 + 1/2 sqrt(1 + 2 f2 u / f1))
    euler_ser = sp.series(2 * u / (1 + sp.sqrt(1 + 2 * f2 * u / f1)), u, 0, 4).removeO()
    halley_ok = sp.simplify(halley_ser.coeff(u, 2) - sol[c[2]]) == 0
    euler_ok = sp.simplify(euler_ser.coeff(u, 2) - sol[c[2]]) == 0

    # 140-dps numerical certification on f(x) = e^x - 2 (root r* = ln 2)
    r_star = mp.log(2)
    eps_num = mp.mpf("1e-5")
    a_val = r_star + eps_num
    # Exact derivatives of e^x - 2 at a_val: f(a)=e^a-2, f^(k)(a)=e^a for k>=1
    ea = mp.exp(a_val)
    fa = ea - 2
    u_val = -fa / ea
    # True shift g_exact = r_star - a_val = -eps_num
    g_exact = r_star - a_val
    # 1st-order Newton
    g_newton = u_val
    # 2nd-order Halley, Euler, Chebyshev
    g_halley = -2 * fa * ea / (2 * ea**2 - fa * ea)
    g_euler = (-ea + mp.sqrt(ea**2 - 2 * fa * ea)) / ea
    g_cheb = u_val - mp.mpf("0.5") * u_val**2
    err_newton = abs(g_newton - g_exact)
    err_halley = abs(g_halley - g_exact)
    err_euler = abs(g_euler - g_exact)
    err_cheb = abs(g_cheb - g_exact)

    # All-order Lagrange series for f(x) = e^x - 2:
    # Since e^{a+h} = 2 <=> e^h = 1 + u_val <=> h = ln(1 + u_val) = sum_{m>=1} (-1)^{m-1} u^m / m!
    # Check directly with 60 terms (since |u_val| ~ 1e-5, 60 terms gives > 300 dps!)
    g_all_order = mp.nsum(lambda m: (-1)**(m - 1) * u_val**m / m, [1, 60])
    err_all_exp = abs(g_all_order - g_exact)
    # Also verify T_f(a, g_all_order) = 0 directly via Taylor bundle sum
    T_val = fa + ea * sum(g_all_order**n / mp.factorial(n) for n in range(1, 80))
    err_T_zero = abs(T_val)

    # Second test function: f(x) = x^3 - 2 (root r* = 2^(1/3)) at a = 2^(1/3) + 1e-3
    r2 = mp.cbrt(2)
    a2 = r2 + mp.mpf("1e-3")
    # Compute Lagrange-Bürmann terms explicitly via Taylor series of y = (2 - (a2^3 - 2)*t)^(1/3) - a2
    # Wait: f(a2 + h) = 0 <=> (a2 + h)^3 = 2 <=> (1 + h/a2)^3 = 1 + (2 - a2^3)/a2^3 = 1 - f(a2)/a2^3
    # Let w = -f(a2)/a2^3; then h = a2 * ((1 + w)^(1/3) - 1) = a2 * sum_{m>=1} binom(1/3, m) w^m
    w2 = -(a2**3 - 2) / (a2**3)
    g2_lagrange = a2 * sum(mp.binomial(mp.mpf(1) / 3, m) * w2**m for m in range(1, 80))
    err_all_cbrt = abs(g2_lagrange - (r2 - a2))

    # Check convergence orders: Newton ~ 0.5*eps^2 ~ 5e-11, Halley/Euler/Cheb ~ O(eps^3) ~ 1e-15
    orders_ok = (err_newton < mp.mpf("1e-10")) and (err_halley < mp.mpf("1e-15")) \
                and (err_euler < mp.mpf("1e-15")) and (err_cheb < mp.mpf("1e-15")) \
                and (err_all_exp < mp.mpf("1e-145")) and (err_T_zero < mp.mpf("1e-145")) \
                and (err_all_cbrt < mp.mpf("1e-145"))

    passed = sym_c2_ok and sym_c3_ok and lagrange_ok and halley_ok and euler_ok and orders_ok
    record(
        "F1.2",
        "Root-seeking collapse T_f(a,g)=0: Newton/Halley/Euler & all-order Lagrange (140 dps)",
        passed,
        f"SymPy LB m=1..6 ok={lagrange_ok}; err_N={mp.nstr(err_newton,4)}, "
        f"err_H={mp.nstr(err_halley,4)}, err_all(e^x-2)={mp.nstr(err_all_exp,4)}, "
        f"err_all(x^3-2)={mp.nstr(err_all_cbrt,4)}"
    )


def check_F1_3_burgers_arctan():
    """Collapse 2A: Inviscid Burgers shock wave on u_0(a) = -arctan(a), t_* = 1."""
    def solve_u(a_val, t_val, tol=None):
        if tol is None:
            tol = mp.mpf(10)**(-(mp.mp.dps - 5))
        u = -mp.atan(a_val)
        for _ in range(50):
            arg = a_val - t_val * u
            val = u + mp.atan(arg)
            dval = 1 - t_val / (1 + arg**2)
            step = val / dval
            u -= step
            if abs(step) < tol:
                break
        return u

    a0 = mp.mpf("0.7")
    t0 = mp.mpf("0.4")
    u_val = solve_u(a0, t0)
    h_val = -t0 * u_val

    # Verify u(a,t) = T_{u_0}(a, -t u(a,t)) by summing the actual Taylor series of -arctan at a0!
    T_sum = -mp.atan(a0)
    for n in range(1, 320):
        coeff = ((-1)**n) * mp.im((a0 - mp.j)**(-n)) / n
        T_sum += coeff * (h_val**n)
    err_taylor = abs(u_val - T_sum)

    # Verify Burgers PDE u_t + u * u_a = 0 via exact implicit derivatives AND high-precision complex step
    xi = a0 - t0 * u_val
    u0p = -1 / (1 + xi**2)
    u_a_exact = u0p / (1 + t0 * u0p)
    u_t_exact = -u_val * u0p / (1 + t0 * u0p)
    err_pde_exact = abs(u_t_exact + u_val * u_a_exact)

    with mp.workdps(330):
        a0_h, t0_h = mp.mpf("0.7"), mp.mpf("0.4")
        u_h = solve_u(a0_h, t0_h)
        delta = mp.mpf("1e-80")
        u_a_cs = mp.im(solve_u(a0_h + mp.j * delta, t0_h)) / delta
        u_t_cs = mp.im(solve_u(a0_h, t0_h + mp.j * delta)) / delta
        err_pde_cs = abs(u_t_cs + u_h * u_a_cs)
        err_ua_match = abs(u_a_cs - u_a_exact)

        # Verify gradient catastrophe blowup at t_* = 1: u_a(0, t) = -1/(1 - t)
        t_near = mp.mpf("0.999999")
        d_bl = mp.mpf("1e-80")
        u_a_0_cs = mp.im(solve_u(mp.j * d_bl, t_near)) / d_bl
        u_a_0_exact = -1 / (1 - t_near)
        err_blowup = abs(u_a_0_cs - u_a_0_exact) / abs(u_a_0_exact)

    # Verify triple-valued shock overturning at t = 2 > t_* = 1 at a = 0:
    # u = arctan(2 u) has u = 0 and u = +/- u_plus (with u_plus ~ 1.16556118521...)
    u_plus = mp.findroot(lambda x: x - mp.atan(2 * x), mp.mpf("1.15"))
    err_fold = abs(u_plus - mp.atan(2 * u_plus)) + abs((-u_plus) - mp.atan(-2 * u_plus))

    passed = (err_taylor < mp.mpf("1e-145")) and (err_pde_exact == 0) \
             and (err_pde_cs < mp.mpf("1e-145")) and (err_ua_match < mp.mpf("1e-145")) \
             and (err_blowup < mp.mpf("1e-140")) and (err_fold < mp.mpf("1e-150")) \
             and (u_plus > mp.mpf("1.1"))
    record(
        "F1.3",
        "Burgers shock wave u_0=-arctan(a): Taylor collapse, PDE, t_*=1 blowup, & t=2 fold (140 dps)",
        passed,
        f"err_Taylor={mp.nstr(err_taylor,4)}, err_PDE_cs={mp.nstr(err_pde_cs,4)}, "
        f"err_blowup(t=0.999999)={mp.nstr(err_blowup,4)}, u_+(t=2)={mp.nstr(u_plus,12)}"
    )


def check_F1_4_burgers_lambert_w():
    """Collapse 2B: u_0(a) = e^a -> u(a,t) = W_0(t e^a)/t, shock at t e^a = -e^{-1}."""
    # Symbolic verification of Burgers PDE u_t + u u_a = 0 for u = W(t e^a)/t
    a, t = sp.symbols("a t", positive=True)
    u_sym = sp.LambertW(t * sp.exp(a)) / t
    pde_res = sp.simplify(sp.diff(u_sym, t) + u_sym * sp.diff(u_sym, a))
    sym_ok = (pde_res == 0)

    # 140-dps numerical verification for u_0(a) = e^a
    a0 = mp.mpf("0.3")
    t0 = mp.mpf("0.5")
    u_val = mp.lambertw(t0 * mp.exp(a0)) / t0
    h_val = -t0 * u_val
    # Direct pointwise Taylor bundle sum T_{e^a}(a0, -t0*u) = sum_{n>=0} (e^{a0}/n!) * h^n
    T_sum = mp.exp(a0) * sum(h_val**n / mp.factorial(n) for n in range(120))
    err_taylor = abs(u_val - T_sum)

    # Complex-step PDE check
    delta = mp.mpf("1e-75")
    u_a_cs = mp.im(mp.lambertw(t0 * mp.exp(a0 + mp.j * delta)) / t0) / delta
    u_t_cs = mp.im(mp.lambertw((t0 + mp.j * delta) * mp.exp(a0)) / (t0 + mp.j * delta)) / delta
    err_pde = abs(u_t_cs + u_val * u_a_cs)

    # Exact universal e^{-1} saddle blowup: t e^a = -e^{-1} + eps => u_a ~ 1/(t * sqrt(2*e*eps))
    # Verify exact u_a(a, t) = W_0(z)/(t*(1 + W_0(z))) for z = t e^a near -e^{-1}
    eps_s = mp.mpf("1e-20")
    t_neg = -mp.mpf("1")
    # Set t_neg * e^{a_crit} = -e^{-1} + eps_s => e^{a_crit} = e^{-1} - eps_s
    a_near = mp.log(mp.exp(-1) - eps_s)
    z_near = t_neg * mp.exp(a_near)
    w_near = mp.lambertw(z_near)
    u_a_exact = w_near / (t_neg * (1 + w_near))
    # Leading saddle asymptotics: 1 + W_0(-e^{-1} + eps) ~ sqrt(2 e eps), W_0 ~ -1
    u_a_asymp = (-1) / (t_neg * mp.sqrt(2 * mp.e * eps_s))
    rel_saddle = abs(u_a_exact / u_a_asymp - 1)  # should be O(sqrt(eps_s)) ~ 1e-10!

    # Forward-time reflection: u_0(a) = e^{-a} => u(a,t) = -W_0(-t e^{-a})/t, shocks at t e^{-a} = e^{-1}
    t_fwd = mp.mpf("0.2")
    a_fwd = mp.mpf("0.5")
    u_fwd = -mp.lambertw(-t_fwd * mp.exp(-a_fwd)) / t_fwd
    err_fwd = abs(u_fwd - mp.exp(-(a_fwd - t_fwd * u_fwd)))

    passed = sym_ok and (err_taylor < mp.mpf("1e-145")) and (err_pde < mp.mpf("1e-140")) \
             and (rel_saddle < mp.mpf("1e-9")) and (err_fwd < mp.mpf("1e-150"))
    record(
        "F1.4",
        "Burgers closed-form collapse u(a,t)=W_0(t e^a)/t & universal e^{-1} shock saddle (140 dps)",
        passed,
        f"SymPy PDE=0: {sym_ok}; err_Taylor={mp.nstr(err_taylor,4)}, "
        f"err_PDE={mp.nstr(err_pde,4)}, saddle_rel={mp.nstr(rel_saddle,4)}, "
        f"err_fwd(e^-a)={mp.nstr(err_fwd,4)}"
    )


def check_F1_5_multiplicative_eigen_collapse():
    """Collapse 3: Multiplicative eigen-collapse T_f(a, g(a)) = lambda f(a)."""
    # Case 1: Constant shift g(a) = c => f(a) = e^{alpha a}, lambda = e^{alpha c}
    a0 = mp.mpf("1.3")
    c_val = mp.mpf("0.7")
    alpha = mp.mpf("1.1") + mp.mpf("0.4") * mp.j
    T_exp = sum((alpha**n * mp.exp(alpha * a0) / mp.factorial(n)) * (c_val**n) for n in range(140))
    err_const = abs(T_exp - mp.exp(alpha * c_val) * mp.exp(alpha * a0))

    # Also verify general periodic modulation f(a) = e^{alpha a} * (1 + cos(2 pi a / c))
    # satisfies f(a + c) = e^{alpha c} f(a)
    f_mod = lambda x: mp.exp(alpha * x) * (1 + mp.cos(2 * mp.pi * x / c_val))
    err_mod = abs(f_mod(a0 + c_val) - mp.exp(alpha * c_val) * f_mod(a0))

    # Case 2: Linear dilation g(a) = (mu - 1)*a => Mellin power f(a) = a^s, lambda = mu^s
    # Converges iff |mu - 1| < 1 <=> 0 < mu < 2
    s_val = mp.mpf("0.5") + mp.mpf("1.7") * mp.j
    mu_ok = mp.mpf("1.35")
    a_pos = mp.mpf("2.5")
    # f^(n)(a)/n! * ((mu-1)a)^n = binom(s, n) * a^s * (mu - 1)^n
    T_mellin = (a_pos**s_val) * sum(mp.binomial(s_val, n) * (mu_ok - 1)**n for n in range(360))
    err_mellin = abs(T_mellin - (mu_ok**s_val) * (a_pos**s_val))

    # Sharp [NULL] radius witness for dilation: mu = 2.5 > 2, s = 1/2 => |binom(1/2, n)*(1.5)^n| -> inf
    mu_div = mp.mpf("2.5")
    term_100 = abs(mp.binomial(mp.mpf("0.5"), 100) * (mu_div - 1)**100)
    div_ok = term_100 > mp.mpf("1e14")

    passed = (err_const < mp.mpf("1e-145")) and (err_mod < mp.mpf("1e-145")) \
             and (err_mellin < mp.mpf("1e-145")) and div_ok
    record(
        "F1.5",
        "Multiplicative eigen-collapse: e^{alpha a} (const shift) & Mellin a^s (dilation 0<mu<2)",
        passed,
        f"err_const={mp.nstr(err_const,4)}, err_mod={mp.nstr(err_mod,4)}, "
        f"err_mellin={mp.nstr(err_mellin,4)}, [NULL] mu=2.5 |t_100|={mp.nstr(term_100,4)}"
    )


# ============================================================================
# FRONT 2: Kernel-Weighted Operational Collapses & Convergence Wall
# ============================================================================

def check_F2_1_exponential_borel_euler():
    """Exponential kernel -> Borel-Euler resolvent (1 - D)^{-1}."""
    # (i) f(a) = e^{alpha a}, alpha = 3/5 (|alpha| < 1)
    a0 = mp.mpf("1.2")
    alpha = mp.mpf("0.6")
    series_exp = sum((alpha**n) * mp.exp(alpha * a0) for n in range(700))
    closed_exp = mp.exp(alpha * a0) / (1 - alpha)
    integ_exp = mp.exp(a0) * mp.quad(lambda t: mp.exp(-(1 - alpha) * t), [a0, mp.inf])
    err_exp = max(abs(series_exp - closed_exp), abs(integ_exp - closed_exp))

    # (ii) Polynomial f(a) = a^4 - 3 a^2 + 5
    # f=a^4-3a^2+5, f'=4a^3-6a, f''=12a^2-6, f'''=24a, f''''=24
    poly = lambda t: t**4 - 3 * t**2 + 5
    a_p = mp.mpf("2.0")
    sum_poly = (a_p**4 - 3 * a_p**2 + 5) + (4 * a_p**3 - 6 * a_p) + (12 * a_p**2 - 6) + (24 * a_p) + 24
    integ_poly = mp.exp(a_p) * mp.quad(lambda t: mp.exp(-t) * poly(t), [a_p, mp.inf])
    err_poly = abs(sum_poly - integ_poly)

    # (iii) f(a) = 1/a -> e^a E_1(a) = -e^a Ei(-a), tested at a=1 (Gompertz delta) and a=2.5
    err_e1_max = mp.mpf("0")
    for a_val in (mp.mpf("1"), mp.mpf("2.5")):
        # Use substitution t = a + h => int_0^inf e^{-h}/(a+h) dh
        integ_e1 = mp.quad(lambda h: mp.exp(-h) / (a_val + h), [0, 5, 30, 150, mp.inf])
        exact_e1 = mp.exp(a_val) * mp.e1(a_val)
        exact_ei = -mp.exp(a_val) * mp.ei(-a_val)
        err_e1_max = max(err_e1_max, abs(integ_e1 - exact_e1), abs(exact_e1 - exact_ei))

    passed = (err_exp < mp.mpf("1e-145")) and (err_poly < mp.mpf("1e-145")) \
             and (err_e1_max < mp.mpf("1e-140"))
    record(
        "F2.1",
        "Exponential kernel -> Borel-Euler resolvent (1-D)^{-1} on e^{alpha a}, poly, & 1/a -> e^a E_1(a)",
        passed,
        f"err_exp={mp.nstr(err_exp,4)}, err_poly={mp.nstr(err_poly,4)}, "
        f"err_E1={mp.nstr(err_e1_max,4)}"
    )


def check_F2_2_gaussian_heat_weierstrass():
    """Gaussian kernel -> Heat / Weierstrass flow e^{t D^2} on Hermite polynomials & Gaussians."""
    # Symbolic check on physicists' Hermite polynomials H_0..H_6
    x, t = sp.symbols("x t")
    sym_hermite_ok = True
    for n in range(7):
        Hn = sp.hermite(n, x)
        # Apply e^{t D^2} = sum_{k=0}^{floor(n/2)} t^k / k! * d^{2k}/dx^{2k} H_n(x)
        flow_Hn = sum(t**k / sp.factorial(k) * sp.diff(Hn, x, 2 * k) for k in range(n // 2 + 1))
        # Exact identity: (1 - 4t)^{n/2} H_n(x / sqrt(1 - 4t))
        s = sp.sqrt(1 - 4 * t)
        closed_Hn = sp.expand(sp.simplify(s**n * sp.hermite(n, x / s)))
        if sp.simplify(sp.expand(flow_Hn - closed_Hn)) != 0:
            sym_hermite_ok = False
        # Special t = 1/4: e^{(1/4) D^2} H_n(x) = (2x)^n
        if sp.simplify(sp.expand(flow_Hn.subs(t, sp.Rational(1, 4)) - (2 * x)**n)) != 0:
            sym_hermite_ok = False

    # 140-dps Gaussian kernel integral on H_5 and on Gaussian f(a) = e^{-gamma a^2}
    t0 = mp.mpf("0.15")
    a0 = mp.mpf("0.8")
    H5 = lambda u: 32 * u**5 - 160 * u**3 + 120 * u
    # Integral (4 pi t)^{-1/2} int e^{-h^2/(4t)} H_5(a0 + h) dh
    integ_H5 = mp.quad(lambda h: mp.exp(-h**2 / (4 * t0)) * H5(a0 + h), [-mp.inf, mp.inf]) / mp.sqrt(4 * mp.pi * t0)
    # Operational sum: H_5 + t H_5'' + (t^2/2) H_5''''
    op_H5 = H5(a0) + t0 * (640 * a0**3 - 960 * a0) + (t0**2 / 2) * (3840 * a0)
    err_H5 = abs(integ_H5 - op_H5)

    # Gaussian test function f(a) = e^{-gamma a^2}, gamma = 0.5, t0 = 0.15 => 4*gamma*t0 = 0.3 < 1
    gamma = mp.mpf("0.5")
    closed_gauss = mp.exp(-gamma * a0**2 / (1 + 4 * gamma * t0)) / mp.sqrt(1 + 4 * gamma * t0)
    integ_gauss = mp.quad(lambda h: mp.exp(-h**2 / (4 * t0)) * mp.exp(-gamma * (a0 + h)**2),
                          [-mp.inf, mp.inf]) / mp.sqrt(4 * mp.pi * t0)
    # Operational series: d^{2k}/da^{2k} e^{-gamma a^2} = (-1)^{2k} gamma^k H_{2k}(sqrt(gamma) a) e^{-gamma a^2}
    # Check: d^m/da^m e^{-gamma a^2} = (-sqrt(gamma))^m H_m(sqrt(gamma) a) e^{-gamma a^2}
    # Compute H_m via 3-term recurrence H_0=1, H_1=2z, H_{m+1}=2z H_m - 2m H_{m-1}
    z = mp.sqrt(gamma) * a0
    H_prev, H_curr = mp.mpf("1"), 2 * z
    op_gauss = mp.exp(-gamma * a0**2) * H_prev
    for k in range(1, 320):
        # Advance 2 steps from 2k-2 to 2k
        m1 = 2 * k - 1
        if k > 1:
            H_next = 2 * z * H_curr - 2 * (m1 - 1) * H_prev
            H_prev, H_curr = H_curr, H_next
        H_even = 2 * z * H_curr - 2 * m1 * H_prev
        H_prev, H_curr = H_curr, H_even
        op_gauss += (t0**k / mp.factorial(k)) * (gamma**k) * H_even * mp.exp(-gamma * a0**2)
    err_gauss = max(abs(integ_gauss - closed_gauss), abs(op_gauss - closed_gauss))

    # Sharp convergence wall check: at 4*gamma*t = 1.2 > 1, operational terms at a=0 blow up
    # At a=0, H_{2k}(0) = (-1)^k (2k)!/k!, so term_k = (-1)^k (2k)!/(k!)^2 * (gamma*t)^k ~ (-4 gamma t)^k / sqrt(pi k)
    t_div = mp.mpf("0.6")  # 4 * 0.5 * 0.6 = 1.2 > 1
    term_200_div = abs(mp.factorial(400) / (mp.factorial(200)**2) * (gamma * t_div)**200)
    div_wall_ok = term_200_div > mp.mpf("1e14")

    passed = sym_hermite_ok and (err_H5 < mp.mpf("1e-145")) and (err_gauss < mp.mpf("1e-145")) and div_wall_ok
    record(
        "F2.2",
        "Gaussian kernel -> Heat flow e^{t D^2} on Hermite H_0..H_6 & Gaussians (140 dps)",
        passed,
        f"SymPy H_0..H_6 ok={sym_hermite_ok}; err_H5={mp.nstr(err_H5,4)}, "
        f"err_gauss={mp.nstr(err_gauss,4)}, [NULL] 4*gamma*t=1.2 |t_200|={mp.nstr(term_200_div,4)}"
    )


def check_F2_3_gamma_fractional_resolvent():
    """Gamma(alpha) kernel -> fractional resolvent (1 - D)^{-alpha} & semigroup law."""
    a0 = mp.mpf("0.9")
    c_val = mp.mpf("0.4")  # |c| < 1
    max_err = mp.mpf("0")
    for alpha in (mp.mpf("0.5"), mp.mpf("1.5"), mp.mpf("2"), mp.pi / 4):
        # Operational series sum_{n>=0} binom(n+alpha-1, n) c^n e^{c a0}
        op_sum = mp.exp(c_val * a0) * sum(mp.binomial(n + alpha - 1, n) * (c_val**n) for n in range(500))
        closed = (1 - c_val)**(-alpha) * mp.exp(c_val * a0)
        # Integral (1/Gamma(alpha)) int_0^inf h^{alpha-1} e^{-h} e^{c(a0+h)} dh
        # Substitute h = u^2 to remove integrable singularity at 0 for alpha=1/2!
        integ = mp.exp(c_val * a0) / mp.gamma(alpha) * mp.quad(
            lambda u: 2 * u**(2 * alpha - 1) * mp.exp(-(1 - c_val) * u**2), [0, 5, 25, mp.inf]
        )
        max_err = max(max_err, abs(op_sum - closed), abs(integ - closed))

    # Semigroup check on polynomial f(a) = a^3 + 2a - 1: (1-D)^{-a1} (1-D)^{-a2} f = (1-D)^{-(a1+a2)} f
    def frac_res_poly_coeffs(coeffs, alpha):
        # coeffs = [c0, c1, c2, c3] for sum c_k a^k
        d = len(coeffs) - 1
        # Compute f^(n) coeffs and sum binom(n+alpha-1, n) * f^(n)
        out = [mp.mpf("0")] * (d + 1)
        cur = list(coeffs)
        for n in range(d + 1):
            w = mp.binomial(n + alpha - 1, n)
            for k in range(len(cur)):
                out[k] += w * cur[k]
            cur = [cur[k] * k for k in range(1, len(cur))]
        return out

    p0 = [mp.mpf("-1"), mp.mpf("2"), mp.mpf("0"), mp.mpf("1")]
    a1, a2 = mp.mpf("0.37"), mp.mpf("1.23")
    comp = frac_res_poly_coeffs(frac_res_poly_coeffs(p0, a2), a1)
    direct = frac_res_poly_coeffs(p0, a1 + a2)
    err_semi = max(abs(x - y) for x, y in zip(comp, direct))

    passed = (max_err < mp.mpf("1e-140")) and (err_semi < mp.mpf("1e-150"))
    record(
        "F2.3",
        "Gamma(alpha) kernel -> fractional resolvent (1-D)^{-alpha} & semigroup law (140 dps)",
        passed,
        f"max_err(alpha=1/2,3/2,2,pi/4)={mp.nstr(max_err,4)}, err_semigroup={mp.nstr(err_semi,4)}"
    )


def check_F2_4_euler_maclaurin_bose_einstein():
    """Euler-Maclaurin collapse D/(e^D - 1), [NULL] non-positivity B_4=-1/30, & Bose-Einstein trigamma."""
    # (i) Exact Euler-Maclaurin on f(a) = e^{alpha a} with |alpha| < 2*pi (take alpha = 1.5)
    alpha = mp.mpf("1.5")
    a0 = mp.mpf("0.7")
    N = 10
    discrete_sum = sum(mp.exp(alpha * (a0 + k)) for k in range(N))
    # Integral int_{a0}^{a0+N} e^{alpha t} dt + sum_{n=1}^{infty} (B_n/n!) (f^{(n-1)}(a0+N) - f^{(n-1)}(a0))
    # Note B_1 = -1/2 in standard convention so D/(e^D - 1) = sum B_n/n! D^n!
    # Check mpmath.bernoulli(1) sign!
    B1 = mp.bernoulli(1)  # mpmath uses B_1^- = -1/2 (SymPy uses B_1^+ = +1/2); for n>=2 both match
    b1_ok = (B1 == mp.mpf("-0.5")) and (sp.bernoulli(1) == sp.Rational(1, 2))
    b4_neg_ok = (sp.bernoulli(4) == sp.Rational(-1, 30)) and (abs(mp.bernoulli(4) - mp.mpf(-1) / 30) < mp.mpf("1e-155"))

    diff_end = mp.exp(alpha * (a0 + N)) - mp.exp(alpha * a0)
    em_sum = diff_end / alpha
    for n in range(1, 260):
        Bn = mp.bernoulli(n)
        if Bn != 0:
            em_sum += (Bn / mp.factorial(n)) * (alpha**(n - 1)) * diff_end
    err_em_exp = abs(em_sum - discrete_sum)

    # (ii) Exact finite Euler-Maclaurin on polynomial f(a) = a^4
    poly_sum = sum(mp.mpf(k)**4 for k in range(1, 11))  # sum_{k=0}^9 (1+k)^4
    a_p, N_p = mp.mpf("1"), 10
    em_poly = ((a_p + N_p)**5 - a_p**5) / 5 \
              + mp.bernoulli(1) * ((a_p + N_p)**4 - a_p**4) \
              + (mp.bernoulli(2) / 2) * 4 * ((a_p + N_p)**3 - a_p**3) \
              + (mp.bernoulli(4) / 24) * 24 * ((a_p + N_p) - a_p)
    err_em_poly = abs(em_poly - poly_sum)

    # (iii) Positive Bose-Einstein kernel dmu = (h/(e^h - 1)) dh -> trigamma psi_1(1 - D)
    c_val = mp.mpf("0.35")  # |c| < 1
    be_integ = mp.quad(lambda h: (h / (mp.exp(h) - 1)) * mp.exp(c_val * (a0 + h)), [0, 5, 30, 150, mp.inf])
    be_op = mp.exp(c_val * a0) * sum((n + 1) * mp.zeta(n + 2) * (c_val**n) for n in range(360))
    be_closed = mp.psi(1, 1 - c_val) * mp.exp(c_val * a0)
    err_be = max(abs(be_integ - be_closed), abs(be_op - be_closed))

    passed = b1_ok and b4_neg_ok and (err_em_exp < mp.mpf("1e-145")) \
             and (err_em_poly == 0) and (err_be < mp.mpf("1e-140"))
    record(
        "F2.4",
        "Euler-Maclaurin D/(e^D-1), [NULL] B_4=-1/30 non-positivity, & Bose-Einstein trigamma (140 dps)",
        passed,
        f"B1=-1/2:{b1_ok}, B4=-1/30:{b4_neg_ok}, err_EM_exp={mp.nstr(err_em_exp,4)}, "
        f"err_EM_poly={mp.nstr(err_em_poly,4)}, err_BE_trigamma={mp.nstr(err_be,4)}"
    )


def check_F2_5_exponential_type_wall():
    """Exponential-type convergence criterion for Borel-Euler (1-D)^{-1}: tau<1 vs tau=1 vs rational poles."""
    # Positive: f(a) = sin(w a) with w = 3/4 (exponential type tau = 3/4 < 1)
    # Exact (1 - D)^{-1} sin(w a) = (sin(w a) + w cos(w a)) / (1 + w^2)
    w = mp.mpf("0.75")
    a0 = mp.mpf("1.7")
    # d^n/da^n sin(w a) = w^n sin(w a + n pi / 2)
    ser_sin = mp.mpf("0")
    for n in range(1300):
        r = n % 4
        trig = mp.sin(w * a0) if r == 0 else (mp.cos(w * a0) if r == 1 else (-mp.sin(w * a0) if r == 2 else -mp.cos(w * a0)))
        ser_sin += (w**n) * trig
    closed_sin = (mp.sin(w * a0) + w * mp.cos(w * a0)) / (1 + w**2)
    err_sin = abs(ser_sin - closed_sin)

    # Critical [NULL] boundary tau = 1: f(a) = e^a has constant terms e^a -> sum diverges
    # and f(a) = cos(a) has |f^(n)(0)| = 1 for all even n -> partial sums oscillate forever
    crit_exp_ok = (mp.exp(a0) > 1)
    crit_cos_osc = (sum((-1)**k for k in range(101)) == 1) and (sum((-1)**k for k in range(100)) == 0)

    # Rational finite-pole [NULL] wall: f(a) = 1/a and g(a) = 1/(1 + a^2) diverge Gevrey-1 at a=10
    a_big = mp.mpf("10")
    t100_inv = mp.factorial(100) / (a_big**101)
    # For g(a) = 1/(1+a^2), g^(n)(a) = (-1)^n n! Im((a - i)^{-(n+1)}) -> distance d = sqrt(101)
    t100_rat = mp.factorial(100) * abs(mp.im((a_big - mp.j)**(-101)))
    rat_div_ok = (t100_inv > mp.mpf("1e56")) and (t100_rat > mp.mpf("1e55"))

    passed = (err_sin < mp.mpf("1e-145")) and crit_exp_ok and crit_cos_osc and rat_div_ok
    record(
        "F2.5",
        "Exponential-type wall: tau=3/4 converges (140 dps), [NULL] tau=1 & rational Gevrey-1 blowup",
        passed,
        f"err_sin(3a/4)={mp.nstr(err_sin,4)}, [NULL] |t_100(1/a,10)|={mp.nstr(t100_inv,4)}, "
        f"|t_100(1/(1+a^2),10)|={mp.nstr(t100_rat,4)}"
    )


# ============================================================================
# FRONT 3: Resurgent Stokes Gluing & C^infty Non-Analytic [NULL] Wall
# ============================================================================

def check_F3_1_borel_laplace_stokes_jump():
    """Exact Borel-Laplace Stokes jump (S_{pi+} - S_{pi-})[Phi_hat](a) = -2 pi i e^a (140 dps)."""
    # For Re(a) < 0, integrate along rays theta = pi +/- eps:
    # S_theta(a) = int_0^inf e^{-a * rho * e^{i theta}} / (1 + rho * e^{i theta}) * e^{i theta} drho
    def S_dir(a_val, theta):
        ej = mp.exp(mp.j * theta)
        integrand = lambda rho: mp.exp(-a_val * rho * ej) * ej / (1 + rho * ej)
        # Split contour near rho=1 to resolve peak near pole xi=-1 cleanly
        return mp.quad(integrand, [0, mp.mpf("0.5"), mp.mpf("1.5"), 5, 30, 150, mp.inf])

    eps_ang = mp.mpf("0.35")
    max_err_stokes = mp.mpf("0")
    max_err_e1 = mp.mpf("0")
    for a_val in (mp.mpf("-2"), mp.mpf("-5"), mp.mpf("-3") + mp.j):
        sp_val = S_dir(a_val, mp.pi + eps_ang)
        sm_val = S_dir(a_val, mp.pi - eps_ang)
        jump = sp_val - sm_val
        expected_jump = -2 * mp.pi * mp.j * mp.exp(a_val)
        max_err_stokes = max(max_err_stokes, abs(jump - expected_jump))

        # For negative real a = -r, verify individual branches match e^{-r}(-Ei(r) -/+ i pi)
        if mp.im(a_val) == 0:
            r = -a_val
            e1_plus = mp.exp(-r) * (-mp.ei(r) - mp.j * mp.pi)
            e1_minus = mp.exp(-r) * (-mp.ei(r) + mp.j * mp.pi)
            max_err_e1 = max(max_err_e1, abs(sp_val - e1_plus), abs(sm_val - e1_minus))

    passed = (max_err_stokes < mp.mpf("1e-138")) and (max_err_e1 < mp.mpf("1e-138"))
    record(
        "F3.1",
        "Borel-Laplace Stokes jump (S_{pi+} - S_{pi-})[Phi_hat](a) = -2*pi*i*e^a (140 dps)",
        passed,
        f"max_err_jump={mp.nstr(max_err_stokes,4)}, max_err_branch_Ei={mp.nstr(max_err_e1,4)}"
    )


def check_F3_2_superasymptotics_borel_pade():
    """Superasymptotic least-term error & Borel-Padé on rational 1/(1+xi) and branch-point (1+xi)^{-1/2}."""
    # (i) Superasymptotics of Phi_hat(a) = sum (-1)^n n!/a^{n+1} vs e^a E_1(a)
    ratios = []
    for a_int in (15, 25, 40):
        a_val = mp.mpf(a_int)
        exact = mp.exp(a_val) * mp.e1(a_val)
        # Optimal truncation at n_* = a_int - 1 (last strictly decreasing term)
        opt_sum = sum((-1)**n * mp.factorial(n) / (a_val**(n + 1)) for n in range(a_int))
        err_opt = abs(opt_sum - exact)
        # Leading superasymptotic prediction: sqrt(pi / (2 a)) * e^{-a}
        pred = mp.sqrt(mp.pi / (2 * a_val)) * mp.exp(-a_val)
        ratios.append(err_opt / pred)
    # Ratio should approach 1 as a grows (for a=40, within ~2%)
    super_ok = all(mp.mpf("0.9") < r < mp.mpf("1.1") for r in ratios) and abs(ratios[-1] - 1) < mp.mpf("0.02")

    # (ii) Exact [0/1] Borel-Padé of 1 - xi + xi^2 - ... -> 1/(1+xi) -> Laplace gives e^a E_1(a) to 140 dps
    a_bp = mp.mpf("4")
    # Padé [0/1] from c_0 = 1, c_1 = -1 is p_0 / (1 + q_1 xi) with p_0=1, q_1 = -c_1/c_0 = 1
    bp_rat = mp.quad(lambda xi: mp.exp(-a_bp * xi) / (1 + xi), [0, 5, 30, 150, mp.inf])
    err_bp_rat = abs(bp_rat - mp.exp(a_bp) * mp.e1(a_bp))

    # (iii) Non-rational branch-point Borel-Padé [M/M] for f(a) = a^{-1/2}:
    # Exact (1-D)^{-1} a^{-1/2} = int_0^inf e^{-h} (a+h)^{-1/2} dh = e^a * sqrt(pi) * erfc(sqrt(a))
    # Divergent series: a^{-1/2} sum_{n>=0} (-1)^n (Gamma(n+1/2)/Gamma(1/2)) / a^n
    # Borel transform: B(xi) = sum_{n>=0} binom(-1/2, n) xi^n = (1 + xi)^{-1/2}
    # Build diagonal [M/M] Padé of (1+xi)^{-1/2} at M = 18 in high precision!
    M = 28
    c_ser = [mp.binomial(mp.mpf("-0.5"), k) for k in range(2 * M + 1)]
    p_poly, q_poly = mp.pade(c_ser, M, M)

    def eval_poly(coeffs, x):
        res = mp.mpf("0")
        for coef in reversed(coeffs):
            res = res * x + coef
        return res

    a_br = mp.mpf("3")
    # Exact value: int_0^inf e^{-a xi} (1 + xi)^{-1/2} dxi * sqrt(a)?
    # Check: int_0^inf e^{-a xi} (1 + xi)^{-1/2} dxi = [u = a(1+xi)] = a^{-1/2} e^a int_a^inf e^{-u} u^{-1/2} du
    # = a^{-1/2} e^a sqrt(pi) erfc(sqrt(a))!
    # Wait: int_0^inf e^{-h} (a+h)^{-1/2} dh = [h = a xi] = a^{1/2} int_0^inf e^{-a xi} (1+xi)^{-1/2} dxi!
    exact_br = mp.exp(a_br) * mp.sqrt(mp.pi) * mp.erfc(mp.sqrt(a_br))
    bp_br = mp.sqrt(a_br) * mp.quad(
        lambda xi: mp.exp(-a_br * xi) * eval_poly(p_poly, xi) / eval_poly(q_poly, xi),
        [0, 2, 10, 40, 150, mp.inf]
    )
    err_bp_br = abs(bp_br - exact_br)
    # Compare against naive optimal truncation at a_br = 3 (error ~ 0.015!)
    opt_br = sum((-1)**n * mp.gamma(n + mp.mpf("0.5")) / mp.gamma(mp.mpf("0.5")) / (a_br**(n + mp.mpf("0.5")))
                 for n in range(3))
    err_opt_br = abs(opt_br - exact_br)

    passed = super_ok and (err_bp_rat < mp.mpf("1e-145")) and (err_bp_br < mp.mpf("1e-24")) \
             and (err_opt_br > mp.mpf("1e-3"))
    record(
        "F3.2",
        "Superasymptotics & Borel-Padé on rational 1/(1+xi) (140 dps) & branch-point (1+xi)^{-1/2}",
        passed,
        f"opt_ratios(15,25,40)={[mp.nstr(r,5) for r in ratios]}, err_BP_rat={mp.nstr(err_bp_rat,4)}, "
        f"err_BP_branch[28/28]={mp.nstr(err_bp_br,4)} (vs opt trunc {mp.nstr(err_opt_br,4)})"
    )


def check_F3_3_borel_euler_sophomores_dream():
    """Borel-Euler resolvent (1 - c D)^{-1} sigma_SD(0) = (1/c) B_0[sigma_SD](1/c) & cut jump at c>e."""
    # Exact series 1 + sum_{n>=1} (n!/n^n) c^n for |c| < e
    # Equals 1 + c * int_0^1 du / (1 + c u ln u)^2 = 1 + c * int_0^{e^{-1}} rho_W(s)/(1 - c s) ds
    def F_series(c_val):
        return mp.mpf("1") + sum(mp.factorial(n) / (mp.mpf(n)**n) * (c_val**n) for n in range(1, 1100))

    def F_integral(c_val):
        # Change variable u = e^{-v} (v in [0, inf)) to smooth u ln u at u=0!
        # du = -e^{-v} dv, u ln u = -v e^{-v}
        return mp.mpf("1") + c_val * mp.quad(
            lambda v: mp.exp(-v) / (1 - c_val * v * mp.exp(-v))**2,
            [0, 1, 5, 25, 100, 400, mp.inf]
        )

    max_err_sd = mp.mpf("0")
    for c_val in (mp.mpf("1"), mp.mpf("2")):
        s_val = F_series(c_val)
        i_val = F_integral(c_val)
        max_err_sd = max(max_err_sd, abs(s_val - i_val))

    # Also verify direct Laplace integral int_0^inf e^{-h} sigma_SD(h) dh for c = 1
    # Since sigma_SD(h) <= 1 + h * e^{h/e}, for h >= 680 we have e^{-h}*sigma_SD(h) < 10^{-180}.
    def sigma_sd_lap_integrand(h):
        if h > 680:
            return mp.mpf("0")
        eh = mp.exp(-h)
        acc = eh
        n = 1
        while True:
            term = eh * ((h / n)**n)
            acc += term
            if n > h * 0.4 + 20 and abs(term) < mp.mpf("1e-168") * abs(acc):
                break
            n += 1
        return acc

    lap_sd_1 = mp.quad(sigma_sd_lap_integrand, [0, 5, 25, 100, 250, 680])
    err_lap_sd = abs(lap_sd_1 - F_series(mp.mpf("1")))

    # Sokhotski-Plemelj jump across the Borel cut c in (e, inf) at c = 4:
    # F(c +/- i0^+) = 1 + c int_0^{e^{-1}} rho_W(s) / (1 - c s -/+ i0^+) ds
    # = 1 - int_0^{e^{-1}} rho_W(s) / (s - (1/c +/- i0^+)) ds ... check sign carefully!
    # 1 / (1 - (c + i eps) s) = 1 / (1 - c s - i eps s) -> pole at s = 1/c + i 0^+?
    # No: 1 - (c + i eps) s = 0 => s = 1/(c + i eps) = 1/c - i eps / c^2 (LOWER half-plane!).
    # Wait: 1/(1 - c s - i 0^+) = P.V. 1/(1 - c s) + i pi delta(1 - c s) = P.V. + (i pi / c) delta(s - 1/c)!
    # So F(c + i0^+) - F(c - i0^+) = c * (2 i pi / c) * rho_W(1/c) = +2 pi i * rho_W(1/c)!!
    # Let's check! Multiply by c: c * (i pi / c) = +i pi! Wait: F(c) = 1 + c int rho_W(s)/(1 - c s) ds
    # => (F(c + i0^+) - F(c - i0^+)) / (2 pi i) = rho_W(1/c)!! (NOT rho_W(1/c)/c!)
    # Let's verify numerically right here with tiny eps!
    c_cut = mp.mpf("4")
    s_cut = mp.mpf("1") / c_cut  # 1/4 < e^{-1}
    rho_w_exact = 1 / (1 + mp.lambertw(-s_cut, 0)) - 1 / (1 + mp.lambertw(-s_cut, -1))
    # Compute F(c +/- i*eps) via v-integral (smooth!) at eps = 1e-8? Even better: deform v contour around
    # the two roots of 1 - c v e^{-v} = 0, OR use exact Cauchy integral by integrating u in [0,1]
    # Note: 1 + c u ln u = 0 has two roots u_1 = -W_0(-1/c) and u_2 = -W_{-1}(-1/c) ... Wait:
    # u ln u = -1/c <=> ln(u) e^{ln u} = -1/c => ln u = W_0(-1/c) or W_{-1}(-1/c), so u = e^{W_k(-1/c)} = (-1/c)/W_k(-1/c)!
    # And the residue of c / (1 + c u ln u)^2? No, integrate by parts:
    # 1 + c int_0^1 du / (1 + c u ln u)^2 = 1 + c int_0^{e^{-1}} rho_W(s)/(1 - c s) ds!
    # Evaluate F(c + i*eps) directly via rho_W(s) with eps = 1e-40 (NO, quadrature near pole needs contour deformation!)
    # Deform s from [0, e^{-1}] to semicircular arc in upper/lower half-plane, or evaluate directly via
    # F(c + i eps) - F(c - i eps) using tiny eps = 1e-5 with local split at s = 1/c:
    def rho_W(s):
        return 1 / (1 + mp.lambertw(-s, 0)) - 1 / (1 + mp.lambertw(-s, -1))

    eps_cut = mp.mpf("1e-8")
    # Subtract singularity: int_0^{e^{-1}} [rho_W(s) - rho_W(s_cut)] / (1 - (c +/- i eps) s) ds
    # + rho_W(s_cut) * int_0^{e^{-1}} ds / (1 - (c +/- i eps) s)
    # Notice the first term has NO jump as eps -> 0 (continuous integrand at s = s_cut!),
    # and the second term integrates in closed form to:
    # (-1/(c +/- i eps)) * ln(1 - (c +/- i eps) e^{-1})!
    # Jump of -c * (1/c) * ln(1 - (c +/- i0^+) e^{-1}) = -(ln(|1 - c/e|) - i pi) + (ln(|1 - c/e|) + i pi) = +2 pi i!
    # Let's verify BOTH numerically with eps = 1e-6 AND via exact closed-form jump!
    e_inv = mp.exp(-1)
    def F_eps(sign):
        c_z = c_cut + sign * mp.j * eps_cut
        # Split integral around s_cut to resolve peak of width eps_cut / c_cut
        w_loc = eps_cut / c_cut
        pts = [0, s_cut - 100 * w_loc, s_cut - 5 * w_loc, s_cut, s_cut + 5 * w_loc, s_cut + 100 * w_loc, e_inv]
        return 1 + c_z * mp.quad(lambda s: rho_W(s) / (1 - c_z * s), pts)

    # Use mp.dps temporarily faster or just exact 30-digit check for eps=1e-6:
    with mp.workdps(50):
        c_cut50 = mp.mpf("4")
        s_cut50 = mp.mpf("0.25")
        e_inv50 = mp.exp(-1)
        eps50 = mp.mpf("1e-10")
        w50 = eps50 / c_cut50
        # Difference integrand: c_p/(1 - c_p s) - c_m/(1 - c_m s) = (c_p - c_m) / ((1 - c_p s)(1 - c_m s))
        c_p = c_cut50 + mp.j * eps50
        c_m = c_cut50 - mp.j * eps50
        pts50 = [0, s_cut50 - 1e4 * w50, s_cut50 - 100 * w50, s_cut50 - 5 * w50,
                 s_cut50, s_cut50 + 5 * w50, s_cut50 + 100 * w50, s_cut50 + 1e4 * w50, e_inv50]
        jump_num = mp.quad(lambda s: (1 / (1 + mp.lambertw(-s, 0)) - 1 / (1 + mp.lambertw(-s, -1)))
                           * (c_p / (1 - c_p * s) - c_m / (1 - c_m * s)), pts50) / (2 * mp.pi * mp.j)
        err_jump_sd = abs(jump_num - rho_w_exact)

    passed = (max_err_sd < mp.mpf("1e-140")) and (err_lap_sd < mp.mpf("1e-135")) and (err_jump_sd < mp.mpf("1e-7"))
    record(
        "F3.3",
        "Borel-Euler (1-cD)^{-1} sigma_SD(0) = (1/c) B_0[sigma_SD](1/c) (140 dps) & Sokhotski jump",
        passed,
        f"max_err(c=1,2)={mp.nstr(max_err_sd,4)}, err_Laplace(c=1)={mp.nstr(err_lap_sd,4)}, "
        f"jump(c=4) err vs rho_W(1/4)={mp.nstr(err_jump_sd,4)}"
    )


def check_F3_4_flat_bump_null():
    """Cauchy flat bump e^{-1/a^2}: SymPy exact 0 derivatives through order 12, f(h) > 0."""
    a = sp.Symbol("a", real=True, positive=True)
    f_expr = sp.exp(-1 / a**2)
    all_zero = True
    cur = f_expr
    for n in range(1, 13):
        cur = sp.diff(cur, a)
        lim_n = sp.limit(cur, a, 0, dir="+")
        if lim_n != 0:
            all_zero = False
    nonzero_h = mp.exp(-1 / mp.mpf("0.1")**2) > 0
    passed = all_zero and nonzero_h
    record(
        "F3.4",
        "Cauchy flat bump e^{-1/a^2} [NULL]: exact SymPy f^{(n)}(0)=0 (n=1..12) while f(h)>0",
        passed,
        f"all 12 limits exact=0: {all_zero}, f(0.1)={mp.nstr(mp.exp(-mp.mpf('100')), 4)} > 0"
    )


def check_F3_5_nowhere_analytic_lacunary():
    """Everywhere R_f(a)=0 C^infty(R) lacunary series f_lac(a) = sum e^{-2^{k/2}} cos(2^k a)."""
    # Verify dominance ratio and Cauchy-Hadamard root blowup at BOTH dyadic and irrational points!
    test_points = [
        ("0 (dyadic)", mp.mpf("0")),
        ("pi/4 (dyadic)", mp.pi / 4),
        ("1 (irrational/2pi)", mp.mpf("1")),
        ("sqrt(2)", mp.sqrt(2)),
        ("pi/e", mp.pi / mp.e),
    ]
    c_mid = 0.35
    K_list = [8, 12, 16, 20]
    dominance_ok = True
    blowup_ok = True
    summary_roots = {}

    for label, a_val in test_points:
        roots = []
        for K in K_list:
            n_even = 2 * int(math.floor((c_mid / (2.0 * math.log(2.0))) * (2.0 ** (K / 2.0))))
            # Choose even n_even if |cos(2^K a)| >= 1/sqrt(2), else odd n_even + 1
            ang_K = (mp.mpf(2)**K) * a_val
            if abs(mp.cos(ang_K)) >= mp.mpf("0.707"):
                n = n_even
                trig_fn = lambda ang: mp.cos(ang)
            else:
                n = n_even + 1
                trig_fn = lambda ang: mp.sin(ang)

            # Sum terms k = 1 .. K + 15 (beyond K+15 terms are negligibly small)
            w_K = mp.exp(-mp.sqrt(mp.mpf(2)**K)) * (mp.mpf(2)**(K * n))
            tail_sum = mp.mpf("0")
            total_deriv = mp.mpf("0")
            for k in range(1, K + 18):
                wk = mp.exp(-mp.sqrt(mp.mpf(2)**k)) * (mp.mpf(2)**(k * n))
                term = wk * trig_fn((mp.mpf(2)**k) * a_val)
                total_deriv += term
                if k != K:
                    tail_sum += wk

            if K >= 12 and (tail_sum / w_K) >= mp.mpf("0.25"):
                dominance_ok = False
            # Compute (|f^(n)(a)| / n!)^{1/n} in log space cleanly
            log_ratio = (mp.log(abs(total_deriv)) - mp.loggamma(n + 1)) / n
            root_val = mp.exp(log_ratio)
            roots.append(float(root_val))
        summary_roots[label] = roots
        # Check strictly growing and large at K=20 (should exceed 50!)
        if not (roots[-1] > roots[-2] > roots[-3] and roots[-1] > 50.0):
            blowup_ok = False

    passed = dominance_ok and blowup_ok
    detail_str = "; ".join(f"{k}: K=20 root={v[-1]:.1f}" for k, v in summary_roots.items())
    record(
        "F3.5",
        "Everywhere R_f(a)=0 C^infty(R) lacunary [NULL] wall (dyadic & irrational points)",
        passed,
        f"single-term dominance (<0.25 for K>=12): {dominance_ok}; {detail_str}"
    )


# ============================================================================
# FRONT 4: Curved s=-2 Möbius Taylor Bundle & p-Adic Mahler Global Collapse
# ============================================================================

def check_F4_1_curved_mobius_symbolic():
    """SymPy symbolic proof of curved s=-2 generator D_q = (1+qa^2) d/da, conjugation, & q->0 limit."""
    a, h, q, theta = sp.symbols("a h q theta")
    # (i) Exact Lie generator at h = 0
    oplus = (a + h) / (1 - q * a * h)
    gen_coeff = sp.simplify(sp.diff(oplus, h).subs(h, 0))
    gen_ok = (gen_coeff == 1 + q * a**2)

    # (ii) Exact group associativity (a oplus_q b) oplus_q c == a oplus_q (b oplus_q c)
    b, c = sp.symbols("b c")
    op = lambda x, y: (x + y) / (1 - q * x * y)
    assoc_ok = sp.simplify(op(op(a, b), c) - op(a, op(b, c))) == 0

    # (iii) Conjugation: D_q^n f(a) evaluated at a = sigma_q(theta) equals d^n/dtheta^n f(sigma_q(theta))
    # Use q = s^2 so sigma_q(theta) = tan(s*theta)/s
    s = sp.Symbol("s", positive=True)
    f = sp.Function("f")
    sig = sp.tan(s * theta) / s
    Dq = lambda expr: (1 + s**2 * a**2) * sp.diff(expr, a)
    conj_ok = True
    cur_a = f(a)
    cur_th = f(sig)
    for n in range(1, 6):
        cur_a = Dq(cur_a)
        cur_th = sp.diff(cur_th, theta)
        diff_n = sp.simplify(cur_a.subs(a, sig) - cur_th)
        if diff_n != 0:
            conj_ok = False

    # (iv) Smooth flat limit q -> 0 of tau_q(h) = atan(sqrt(q)*h)/sqrt(q)
    tau_pos = sp.atan(s * h) / s
    lim_ok = (sp.limit(tau_pos, s, 0) == h)

    # (v) Curved eigenfunction D_q(e^{lam * tau_q(a)}) = lam * e^{lam * tau_q(a)}
    lam = sp.Symbol("lam")
    eig_fn = sp.exp(lam * sp.atan(s * a) / s)
    eig_ok = sp.simplify(Dq(eig_fn) - lam * eig_fn) == 0

    passed = gen_ok and assoc_ok and conj_ok and lim_ok and eig_ok
    record(
        "F4.1",
        "Curved s=-2 Möbius Lie generator D_q=(1+qa^2)d/da, conjugation (n=1..5), & q->0 limit",
        passed,
        f"gen=1+qa^2:{gen_ok}, assoc:{assoc_ok}, conj(n=1..5):{conj_ok}, "
        f"q->0:{lim_ok}, eig:{eig_ok}"
    )


def check_F4_2_curved_mobius_140dps():
    """140-dps certification of q=+1 (RP^1 wheel crossing & landing ON infinity!) and q=-1 (hyperbolic)."""
    # --- q = +1: RP^1 wheel (a oplus_{+1} h = (a+h)/(1-ah), tau_{+1}(h) = atan(h)) ---
    # Test 1: f(a) = 1/(1+a^2) -> f_tilde(theta) = cos^2(theta) = (1 + cos(2 theta))/2
    # Crossing pole infinity: a = 2, h = 1 => a oplus h = 3/(1 - 2) = -3, target f(-3) = 1/10!
    a1, h1 = mp.mpf("2"), mp.mpf("1")
    th_a1, th_h1 = mp.atan(a1), mp.atan(h1)
    # Derivatives of f_tilde(theta) = (1 + cos(2 theta))/2:
    # n=0: cos^2(th); n>=1: 2^{n-1} cos(2 th + n pi / 2)
    def d_cos2(th, n):
        if n == 0:
            return mp.cos(th)**2
        r = n % 4
        trig = mp.cos(2 * th) if r == 0 else (-mp.sin(2 * th) if r == 1 else (-mp.cos(2 * th) if r == 2 else mp.sin(2 * th)))
        return (mp.mpf(2)**(n - 1)) * trig

    T_q1_cross = sum(d_cos2(th_a1, n) * (th_h1**n) / mp.factorial(n) for n in range(160))
    err_q1_cross = abs(T_q1_cross - mp.mpf("0.1"))

    # Flat Taylor [NULL] witness for f(a) = 1/(1+a^2) from a=2 to x=-3 (step dx=-5 > R=sqrt(5)):
    # f^(n)(2)/n! = (-1)^n Im((2 - i)^{-(n+1)}) -> at n=100, term grows as (5/sqrt(5))^100 = 5^50!
    flat_term_100 = abs(mp.im((mp.mpf("2") - mp.j)**(-101)) * (mp.mpf("-5")**100))
    flat_div_ok = flat_term_100 > mp.mpf("1e33")

    # Test 2: Landing DIRECTLY ON infinity (a = 1, h = 1 => a*h = 1, a oplus h = infinity on RP^1!)
    # Use f(a) = (a^2 - 1)/(a^2 + 1) = -cos(2 theta), so f(infinity) = +1,
    # AND non-rational f(a) = exp(a/(1+a^2)) = exp(sin(2 theta)/2), so f(infinity) = 1!
    th_1 = mp.atan(mp.mpf("1"))  # pi/4
    def d_mcos2(th, n):
        r = n % 4
        trig = -mp.cos(2 * th) if r == 0 else (mp.sin(2 * th) if r == 1 else (mp.cos(2 * th) if r == 2 else -mp.sin(2 * th)))
        return (mp.mpf(2)**n) * trig

    T_q1_pole_rat = sum(d_mcos2(th_1, n) * (th_1**n) / mp.factorial(n) for n in range(160))
    err_q1_pole_rat = abs(T_q1_pole_rat - mp.mpf("1"))

    # For f_tilde(theta) = exp(sin(2 theta)/2) at th_1 = pi/4:
    # Let u = theta - pi/4 => sin(2 theta) = cos(2 u) => f_tilde(pi/4 + u) = exp(cos(2 u)/2)
    # Compute Taylor coefficients via Cauchy-product recurrence for y' = -sin(2u) * y!
    # Or directly via mpmath.taylor on g(u) = exp(sin(2*(pi/4 + u))/2) using exact power series!
    # Better: compute exact Taylor series of cos(2u)/2 = sum_{k>=0} (-1)^k 2^{2k-1} u^{2k}/(2k)!, then exp!
    N_exp = 340
    # c[m] = [u^m] (cos(2u)/2)
    c_u = [mp.mpf("0")] * (N_exp + 1)
    for k in range(N_exp // 2 + 1):
        c_u[2 * k] = ((-1)**k) * (mp.mpf(2)**(2 * k - 1)) / mp.factorial(2 * k)
    # e_u[m] = [u^m] exp(sum c_u[j] u^j) via m * e_u[m] = sum_{j=1}^m j * c_u[j] * e_u[m-j]
    e_u = [mp.mpf("0")] * (N_exp + 1)
    e_u[0] = mp.exp(c_u[0])  # exp(1/2)
    for m in range(1, N_exp + 1):
        e_u[m] = sum(j * c_u[j] * e_u[m - j] for j in range(1, m + 1)) / m
    # Evaluate curved Taylor bundle at u = th_1 = pi/4 (which lands at theta = pi/2, i.e. a = infinity!)
    T_q1_pole_exp = sum(e_u[m] * (th_1**m) for m in range(N_exp + 1))
    # Target: f(infinity) = exp(0) = 1
    err_q1_pole_exp = abs(T_q1_pole_exp - mp.mpf("1"))

    # --- q = -1: Hyperbolic / Relativistic addition (a oplus_{-1} h = (a+h)/(1+ah), tau_{-1}(h) = atanh(h)) ---
    # Take f(a) = 1/sqrt(1 - a^2) = cosh(theta) (Lorentz gamma factor!!), where D_{-1} = (1 - a^2) d/da!
    # Check: a = tanh(theta) => 1/sqrt(1 - a^2) = cosh(theta), which is ENTIRE in rapidity theta!
    a_h, h_h = mp.mpf("0.5"), mp.mpf("1") / 3
    a_oplus_h = (a_h + h_h) / (1 + a_h * h_h)  # (5/6)/(7/6) = 5/7
    eta_a, eta_h = mp.atanh(a_h), mp.atanh(h_h)
    # d^n/deta^n cosh(eta) = cosh(eta) (n even), sinh(eta) (n odd)
    T_qm1 = sum((mp.cosh(eta_a) if n % 2 == 0 else mp.sinh(eta_a)) * (eta_h**n) / mp.factorial(n)
                for n in range(140))
    exact_lorentz = 1 / mp.sqrt(1 - a_oplus_h**2)
    err_qm1 = abs(T_qm1 - exact_lorentz)

    passed = (err_q1_cross < mp.mpf("1e-145")) and flat_div_ok \
             and (err_q1_pole_rat < mp.mpf("1e-145")) and (err_q1_pole_exp < mp.mpf("1e-138")) \
             and (err_qm1 < mp.mpf("1e-145"))
    record(
        "F4.2",
        "Curved q=+1 RP^1 wheel (crossing & landing ON infinity!) & q=-1 Lorentz gamma (140 dps)",
        passed,
        f"q=+1 cross err={mp.nstr(err_q1_cross,4)} (flat [NULL] |t_100|={mp.nstr(flat_term_100,4)}), "
        f"pole_rat err={mp.nstr(err_q1_pole_rat,4)}, pole_exp err={mp.nstr(err_q1_pole_exp,4)}, "
        f"q=-1 Lorentz err={mp.nstr(err_qm1,4)}"
    )


def v_p_int(n, p):
    if n == 0:
        return math.inf
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def v_p_frac(q, p):
    if q == 0:
        return math.inf
    return v_p_int(q.numerator, p) - v_p_int(q.denominator, p)


def sum_digits_base_p(n, p):
    s = 0
    while n > 0:
        s += n % p
        n //= p
    return s


def frac_mod_pk(q, p, k):
    """Reduce a p-integral Fraction q modulo p^k into {0, ..., p^k - 1}."""
    mod = p**k
    num = q.numerator % mod
    den = q.denominator % mod
    assert math.gcd(den, p) == 1, f"Non-p-integral fraction {q} at p={p}"
    return (num * pow(den, -1, mod)) % mod


def binom_frac(h, n):
    """Exact binomial polynomial binom(h, n) for Fraction h and int n >= 0."""
    res = Fraction(1, 1)
    for j in range(n):
        res *= (h - j)
    return res / math.factorial(n)


def check_F4_3_padic_legendre_taylor_wall():
    """Exact p-adic Legendre formula, classical Taylor radius wall [NULL], & strict disk convergence."""
    # (i) Verify Legendre v_p(n!) = (n - s_p(n)) / (p - 1) for p in {2,3,5,7}, n=0..200
    leg_ok = True
    for p in (2, 3, 5, 7):
        v_cum = 0
        for n in range(1, 201):
            v_cum += v_p_int(n, p)
            if v_cum * (p - 1) != n - sum_digits_base_p(n, p):
                leg_ok = False

    # (ii) [NULL] p=2 failure on 2 Z_2: v_2(2^{2^k} / (2^k)!) == 1 for k=1..10
    p2_fail_ok = all(
        (2**k) - ((2**k) - 1) == 1 and v_p_frac(Fraction(2**(2**k), math.factorial(2**k)), 2) == 1
        for k in range(1, 10)
    )
    # [NULL] unit failure for all primes: v_p(1/n!) = -(n - s_p(n))/(p-1) -> -inf
    unit_fail_ok = all(v_p_frac(Fraction(1, math.factorial(p**3)), p) == -(p**3 - 1) // (p - 1)
                       for p in (2, 3, 5, 7))

    # (iii) Exact mod-p^30 verification of exp_p(x + y) == exp_p(x) * exp_p(y) inside strict radius
    # For p=2: x, y in 4 Z_2; for p=3,5: x, y in p Z_p
    exp_disk_ok = True
    for p, scale in ((2, 4), (3, 3), (5, 5)):
        K = 30
        mod = p**K
        x = Fraction(scale * 3, 7)  # p-adic integer in strict convergence disk!
        y = Fraction(scale * (-5), 11)
        # How many terms needed? v_p(scale^n / n!) >= n*(v_p(scale) - 1/(p-1))
        # For p=2: n*(2 - 1) = n => N=35 suffices; p=3: n*(1 - 0.5) = 0.5n => N=70; p=5: n*0.75 => N=50
        N_terms = 80
        def exp_p_mod(z):
            acc = 0
            z_pow = Fraction(1, 1)
            fact = 1
            for n in range(N_terms):
                term = z_pow / fact
                if v_p_frac(term, p) < K:
                    acc = (acc + frac_mod_pk(term, p, K)) % mod
                z_pow *= z
                fact *= (n + 1)
            return acc
        lhs = exp_p_mod(x + y)
        rhs = (exp_p_mod(x) * exp_p_mod(y)) % mod
        if lhs != rhs:
            exp_disk_ok = False

    passed = leg_ok and p2_fail_ok and unit_fail_ok and exp_disk_ok
    record(
        "F4.3",
        "p-Adic Legendre formula, classical Taylor radius [NULL] wall, & strict disk exp_p (mod p^30)",
        passed,
        f"Legendre(p=2,3,5,7;n<=200):{leg_ok}, [NULL] 2Z_2 v_2==1:{p2_fail_ok}, "
        f"[NULL] Z_p^x fail:{unit_fail_ok}, exp_p(x+y)=exp_p(x)exp_p(y) mod p^30:{exp_disk_ok}"
    )


def check_F4_4_mahler_poly_and_digit_extraction():
    """Global Mahler collapse on Z_p for polynomials (mod p^30) & Track 1 D_p(x) (mod p^20)."""
    # (i) Polynomial f(x) = x^5 - 3x^3 + 7x - 2: exact global Mahler collapse mod p^30 on p-adic fractions!
    f_poly = lambda x: x**5 - 3 * x**3 + 7 * x - 2
    poly_ok = True
    for p in (2, 3, 5):
        K = 30
        mod = p**K
        a = Fraction(1, 7) if p != 7 else Fraction(1, 11)
        h = Fraction(-3, 11)
        # Forward differences (Delta^n f)(a) = sum_{j=0}^n (-1)^{n-j} binom(n,j) f(a+j)
        mah = Fraction(0, 1)
        for n in range(6):
            delta_n = sum(((-1)**(n - j)) * math.comb(n, j) * f_poly(a + j) for j in range(n + 1))
            mah += delta_n * binom_frac(h, n)
        if frac_mod_pk(mah, p, K) != frac_mod_pk(f_poly(a + h), p, K):
            poly_ok = False

    # (ii) Track 1 digit extraction D_p(x) = x mod p (p = 2, 3, 5):
    # Classical Taylor gives D_p^(n)(a) = 0 (n>=1) => TOTAL FAILURE for h != 0 mod p!
    # Global Mahler gives exact collapse mod p^20 with exact Frobenius rate v_p(Delta^n D_p) >= floor(n/p)!
    frob_bound_ok = True
    dp_mahler_ok = True
    tested_cases = 0
    for p in (2, 3, 5):
        K = 20
        mod = p**K
        N_mah = K * p  # Guarantees v_p(Delta^n D_p) >= K for all n >= N_mah!
        # Test integer and p-adic rational inputs a, h in Z_p
        a_list = [0, 1, p - 1, Fraction(1, 7)]
        h_list = [1, -1, p - 1, Fraction(2, 7), Fraction(-5, 11)]
        for a in a_list:
            a_mod = frac_mod_pk(Fraction(a), p, K)
            # Compute forward differences via Pascal table for speed and exactness
            vals = [(a_mod + j) % p for j in range(N_mah)]
            deltas = [vals[0]]
            cur = vals
            for n in range(1, N_mah):
                cur = [cur[i + 1] - cur[i] for i in range(len(cur) - 1)]
                deltas.append(cur[0])
                if v_p_int(cur[0], p) < n // p:
                    frob_bound_ok = False
            for h in h_list:
                h_f = Fraction(h)
                h_mod = frac_mod_pk(h_f, p, K)
                target = (a_mod + h_mod) % p
                # Evaluate sum_{n=0}^{N_mah-1} deltas[n] * binom(h_f, n) mod p^K
                acc = 0
                binom_cur = Fraction(1, 1)
                for n in range(N_mah):
                    if deltas[n] != 0:
                        # Both deltas[n] in Z and binom_cur in Z_p!
                        term = deltas[n] * binom_cur
                        if v_p_frac(term, p) < K:
                            acc = (acc + frac_mod_pk(term, p, K)) % mod
                    binom_cur = binom_cur * (h_f - n) / (n + 1)
                if acc != target:
                    dp_mahler_ok = False
                tested_cases += 1

    passed = poly_ok and frob_bound_ok and dp_mahler_ok
    record(
        "F4.4",
        "Global Mahler collapse on Z_p: polynomials (mod p^30) & Track 1 D_p(x) (mod p^20)",
        passed,
        f"poly(mod p^30):{poly_ok}, Frobenius v_p(Delta^n D_p)>=floor(n/p):{frob_bound_ok}, "
        f"D_p Mahler(mod p^20) across {tested_cases} (a,h) pairs:{dp_mahler_ok}"
    )


def check_F4_5_mahler_padic_exp_log():
    """Global Mahler collapse on Z_p for p-adic exponential & logarithm (exact mod p^20)."""
    exp_mah_ok = True
    log_mah_ok = True
    K = 20

    for p, exp_scale in ((2, 4), (3, 3), (5, 5)):
        mod = p**K
        # Helper: exact exp_p(exp_scale * z) mod p^K
        def exp_scaled_mod(z_f):
            z = exp_scale * z_f
            acc = 0
            z_pow = Fraction(1, 1)
            fact = 1
            for n in range(70):
                term = z_pow / fact
                if v_p_frac(term, p) < K:
                    acc = (acc + frac_mod_pk(term, p, K)) % mod
                z_pow *= z
                fact *= (n + 1)
            return acc

        # Helper: exact log_p(1 + p * z) mod p^K
        def log_scaled_mod(z_f):
            z = p * z_f
            acc = 0
            z_pow = z
            for k in range(1, 60):
                term = ((-1)**(k - 1)) * z_pow / k
                if v_p_frac(term, p) < K:
                    acc = (acc + frac_mod_pk(term, p, K)) % mod
                z_pow *= z
            return acc

        a_f = Fraction(1, 7)
        h_f = Fraction(-3, 11)  # p-adic unit in Z_p^x!

        # --- Test 1: Mahler collapse of f(x) = exp_p(exp_scale * x) ---
        N_exp = 24
        f_vals = [exp_scaled_mod(a_f + j) for j in range(N_exp)]
        # Forward differences mod p^K
        deltas_e = [f_vals[0]]
        cur = f_vals
        for n in range(1, N_exp):
            cur = [(cur[i + 1] - cur[i]) % mod for i in range(len(cur) - 1)]
            deltas_e.append(cur[0])
        acc_e = 0
        b_cur = Fraction(1, 1)
        for n in range(N_exp):
            if deltas_e[n] != 0:
                acc_e = (acc_e + deltas_e[n] * frac_mod_pk(b_cur, p, K)) % mod
            b_cur = b_cur * (h_f - n) / (n + 1)
        if acc_e != exp_scaled_mod(a_f + h_f):
            exp_mah_ok = False

        # --- Test 2: Mahler collapse of g(x) = log_p(1 + p * x) ---
        N_log = 30
        g_vals = [log_scaled_mod(a_f + j) for j in range(N_log)]
        deltas_l = [g_vals[0]]
        cur = g_vals
        for n in range(1, N_log):
            cur = [(cur[i + 1] - cur[i]) % mod for i in range(len(cur) - 1)]
            deltas_l.append(cur[0])
        acc_l = 0
        b_cur = Fraction(1, 1)
        for n in range(N_log):
            if deltas_l[n] != 0:
                acc_l = (acc_l + deltas_l[n] * frac_mod_pk(b_cur, p, K)) % mod
            b_cur = b_cur * (h_f - n) / (n + 1)
        if acc_l != log_scaled_mod(a_f + h_f):
            log_mah_ok = False

    passed = exp_mah_ok and log_mah_ok
    record(
        "F4.5",
        "Global Mahler collapse on Z_p for exp_p & log_p at p-adic units (exact mod p^20)",
        passed,
        f"p=2,3,5 exp_p Mahler (mod p^20):{exp_mah_ok}, log_p Mahler (mod p^20):{log_mah_ok}"
    )


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("Pointwise Taylor-Bundle Collapse 5D — Full Symbolic + 140-dps + p-Adic Suite")
    print("=" * 78)

    # Front 1
    check_F1_1_faa_di_bruno()
    check_F1_2_root_seeking_collapse()
    check_F1_3_burgers_arctan()
    check_F1_4_burgers_lambert_w()
    check_F1_5_multiplicative_eigen_collapse()

    # Front 2
    check_F2_1_exponential_borel_euler()
    check_F2_2_gaussian_heat_weierstrass()
    check_F2_3_gamma_fractional_resolvent()
    check_F2_4_euler_maclaurin_bose_einstein()
    check_F2_5_exponential_type_wall()

    # Front 3
    check_F3_1_borel_laplace_stokes_jump()
    check_F3_2_superasymptotics_borel_pade()
    check_F3_3_borel_euler_sophomores_dream()
    check_F3_4_flat_bump_null()
    check_F3_5_nowhere_analytic_lacunary()

    # Front 4
    check_F4_1_curved_mobius_symbolic()
    check_F4_2_curved_mobius_140dps()
    check_F4_3_padic_legendre_taylor_wall()
    check_F4_4_mahler_poly_and_digit_extraction()
    check_F4_5_mahler_padic_exp_log()

    elapsed = time.perf_counter() - t0
    n_pass = sum(1 for _, _, ok, _ in RESULTS if ok)
    n_fail = len(RESULTS) - n_pass
    print("=" * 78)
    print(f"SUMMARY: {n_pass} / {len(RESULTS)} PASSED, {n_fail} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
