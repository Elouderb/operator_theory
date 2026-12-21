#!/usr/bin/env python3
"""
Verification suite for:
  theorems/jet_7d_schwarzian_inverse_collapse_5d.md

Covers all 4 Fronts:
  Group 1 (Front 1): Three Canonical Operand Collapses of Complex 7D M_7
                     (b = a, b = a^{-1}, b = bar(a)), Shell-Thron Endpoint
                     Duality, and exact Wirtinger/Bishop/Levi CR geometry.
  Group 2 (Front 2): C^* Hopf Reduction (M_7/C^* -> CP^1), PSL_2(C) Schwarzian
                     Jet Collapse (J^3/PSL_2(C)), exact Schwarzians across
                     s = -1, 0, +1, -2, W_1/N_1, W_2/N_2, universal +3/8
                     Fuchsian branch-point law (symbolic W_1 + 130-dps W_2),
                     and 135-dps Airy & Legendre ODE-Schwarzian unification.
  Group 3 (Front 3): Functional-Inversion Z/2Z Jet Orbifold (J^k M_7 / iota),
                     order-7 Faa di Bruno / Lagrange-Burmann iota^2 = id,
                     complete Babbage Fixed-Point Dichotomy (Branch +1 & -1,
                     exact universal integer polynomials a_3, a_5, a_7, a_9,
                     symmetric implicit bijection z + f(z) = H(z f(z))),
                     N_m <-> W_m (m=1,2,3,infty) mirror jet pairings, and exact
                     Schwarzian Anti-Symmetry Law on Fix(iota).

Run strictly under 4-thread CPU cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4';
  python -u D:\\Math\\operator_theory\\scratch\\verify_jet_7d_schwarzian_inverse_collapse_5d.py
"""

import os
import sys
import time
import sympy as sp
import mpmath as mp

# Enforce 4-thread cap inside process as defense-in-depth
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

RESULTS = []


def record(cid: str, desc: str, ok: bool, detail: str = ""):
    status = "PASS" if ok else "FAIL"
    RESULTS.append((cid, desc, ok, detail))
    print(f"[{status}] {cid}: {desc}" + (f" | {detail}" if detail else ""))
    if not ok:
        raise AssertionError(f"Check {cid} FAILED: {desc} ({detail})")


def schwarzian_sym(expr, var):
    """Exact symbolic Schwarzian derivative {expr, var}."""
    d1 = sp.diff(expr, var)
    d2 = sp.diff(d1, var)
    d3 = sp.diff(d2, var)
    return sp.simplify(d3 / d1 - sp.Rational(3, 2) * (d2 / d1) ** 2)


# ---------------------------------------------------------------------------
# Truncated formal power-series helpers (exact SymPy coefficients)
# ---------------------------------------------------------------------------
def poly_mul(p, q, N):
    res = [sp.Integer(0)] * (N + 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            if i + j > N or b == 0:
                continue
            res[i + j] += a * b
    return [sp.expand(c) for c in res]


def poly_comp(f, g, N):
    """Return f(g(z)) mod z^(N+1) assuming g[0] == 0."""
    res = [sp.Integer(0)] * (N + 1)
    gpow = [sp.Integer(1)] + [sp.Integer(0)] * N
    for k, fk in enumerate(f):
        if k > 0:
            gpow = poly_mul(gpow, g, N)
        if fk != 0:
            for i in range(N + 1):
                if gpow[i] != 0:
                    res[i] = sp.expand(res[i] + fk * gpow[i])
    return res


def poly_inv_series(a, N):
    """Exact compositional inverse b(w) of a(z) = sum_{n=1}^N a[n] z^n mod w^(N+1)."""
    # Solve a(b(w)) = w coefficient-by-coefficient using Lagrange/reversion
    a1 = a[1]
    b = [sp.Integer(0)] * (N + 1)
    b[1] = sp.simplify(1 / a1)
    for n in range(2, N + 1):
        # Compute [w^n] sum_{k=2}^n a[k] (b_cur(w))^k
        bcur = b[:n + 1]
        comp = poly_comp(a[:n + 1], bcur, n)
        # comp[n] = a1 * b[n] + lower_terms = 0 (since b[n] is currently 0)
        b[n] = sp.cancel(-comp[n] / a1)
    return b


def mp_poly_mul(p, q, N):
    res = [mp.mpc(0)] * (N + 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            if i + j > N or b == 0:
                continue
            res[i + j] += a * b
    return res


def mp_poly_div(p, q, N):
    """Power series p/q mod z^(N+1) with q[0] != 0."""
    res = [mp.mpc(0)] * (N + 1)
    q0 = q[0]
    for n in range(N + 1):
        s = p[n]
        for k in range(1, n + 1):
            s -= q[k] * res[n - k]
        res[n] = s / q0
    return res


def cauchy_derivs(fn, z0, rad=mp.mpf("0.08"), M=160):
    """Return (f(z0), f'(z0), f''(z0), f'''(z0)) via exponential-convergence Cauchy circle quadrature."""
    vals = [fn(z0 + rad * mp.exp(2j * mp.pi * k / M)) for k in range(M)]
    res = []
    for n in range(4):
        s = mp.mpc(0)
        for k in range(M):
            s += vals[k] * mp.exp(-2j * mp.pi * k * n / M)
        res.append(mp.factorial(n) * s / (M * rad**n))
    return res


# ===========================================================================
# GROUP 1 (FRONT 1): THREE CANONICAL OPERAND COLLAPSES OF COMPLEX 7D M_7
# ===========================================================================
def run_group1():
    print("\n=== GROUP 1 (FRONT 1): Three Canonical Operand Collapses of M_7 ===")
    a, w, x, y, r, th, rho = sp.symbols("a w x y r th rho", real=True, positive=True)
    ac = sp.Symbol("ac")

    # 1.1 Holomorphic Diagonal (b = a)
    f_plus = ac ** ac
    f_minus = ac ** (-ac)
    df_plus = sp.simplify(sp.diff(f_plus, ac))
    d2f_plus = sp.simplify(sp.diff(df_plus, ac))
    df_minus = sp.simplify(sp.diff(f_minus, ac))
    d2f_minus = sp.simplify(sp.diff(df_minus, ac))

    crit_pt = sp.exp(-1)
    ok_11 = (
        sp.simplify(df_plus.subs(ac, crit_pt)) == 0
        and sp.simplify(df_minus.subs(ac, crit_pt)) == 0
        and sp.simplify(f_plus.subs(ac, crit_pt) - sp.exp(-sp.exp(-1))) == 0
        and sp.simplify(f_minus.subs(ac, crit_pt) - sp.exp(sp.exp(-1))) == 0
        and sp.simplify(d2f_plus.subs(ac, crit_pt) - sp.exp(1 - sp.exp(-1))) == 0
        and sp.simplify(d2f_minus.subs(ac, crit_pt) + sp.exp(1 + sp.exp(-1))) == 0
    )
    mp.mp.dps = 145
    val_em1e = mp.exp(-mp.exp(-1))
    val_ep1e = mp.exp(mp.exp(-1))
    val_eme = mp.exp(-mp.e)
    record(
        "1.1",
        "Holomorphic Diagonal (b = a): critical point e^{-1}, min e^{-1/e}, rec max e^{1/e}",
        ok_11,
        f"e^(-1/e)={mp.nstr(val_em1e, 18)}, e^(1/e)={mp.nstr(val_ep1e, 18)}",
    )

    # 1.2 Complex-Inverse Collapse (b = a^{-1}): Joukowsky + Steiner + Schwarzians
    J = ac + 1 / ac
    dJ = sp.diff(J, ac)
    d2J = sp.diff(dJ, ac)
    SJ = sp.factor(schwarzian_sym(J, ac))
    # Exact Joukowsky Schwarzian check:
    # J' = (a^2 - 1)/a^2 => S(J) = -6 / (a^2 - 1)^2? Let's verify exact formula!
    SJ_expected = sp.factor(-6 / (ac**2 - 1) ** 2)
    # Wait: let's check both! Compute Laurent expansion of SJ around ac = 1 and ac = -1
    SJ_ser_p1 = sp.series(SJ, ac, 1, 0).removeO()
    SJ_ser_m1 = sp.series(SJ, ac, -1, 0).removeO()
    # Inverse J^{-1}(w) = (w + sqrt(w^2 - 4))/2
    wc = sp.Symbol("wc")
    Jinv = (wc + sp.sqrt(wc**2 - 4)) / 2
    SJinv = sp.factor(schwarzian_sym(Jinv, wc))
    SJinv_expected = sp.factor(6 / (wc**2 - 4) ** 2)
    SJinv_ser_p2 = sp.series(SJinv, wc, 2, 0).removeO()
    # Steiner S(a) = a^(1/a)
    S_steiner = ac ** (1 / ac)
    dS_st = sp.simplify(sp.diff(S_steiner, ac))
    d2S_st = sp.simplify(sp.diff(dS_st, ac))

    # Bernstein ellipse: J(rho*exp(i*th))
    J_ell = sp.expand(
        (rho * sp.exp(sp.I * th) + (1 / rho) * sp.exp(-sp.I * th)).rewrite(sp.cos)
    )
    J_ell_target = sp.expand((rho + 1 / rho) * sp.cos(th) + sp.I * (rho - 1 / rho) * sp.sin(th))

    ok_12 = (
        sp.simplify(J.subs(ac, 1 / ac) - J) == 0
        and sp.simplify(dJ.subs(ac, 1)) == 0
        and sp.simplify(dJ.subs(ac, -1)) == 0
        and sp.simplify(d2J.subs(ac, 1) - 2) == 0
        and sp.simplify(d2J.subs(ac, -1) + 2) == 0
        and sp.simplify(SJ - SJ_expected) == 0
        and sp.simplify(SJ_ser_p1 - (-sp.Rational(3, 2) / (ac - 1) ** 2 + sp.Rational(3, 2) / (ac - 1))) == 0
        and sp.simplify(SJinv - SJinv_expected) == 0
        and sp.simplify(SJinv_ser_p2 - (sp.Rational(3, 8) / (wc - 2) ** 2 - sp.Rational(3, 16) / (wc - 2))) == 0
        and sp.simplify(J_ell - J_ell_target) == 0
        and sp.simplify(dS_st.subs(ac, sp.E)) == 0
        and sp.simplify(S_steiner.subs(ac, sp.E) - sp.exp(sp.exp(-1))) == 0
        and sp.simplify(d2S_st.subs(ac, sp.E) + sp.exp(sp.exp(-1) - 3)) == 0
    )
    record(
        "1.2",
        "Complex-Inverse Collapse (b = a^{-1}): Joukowsky, Schwarzians (-3/2, +3/8), & Steiner",
        ok_12,
        f"{{J,a}}={SJ}, {{J^-1,w}}={SJinv}",
    )

    # 1.3 Shell-Thron Endpoint Duality unifying b = a and b = a^{-1}
    u = sp.Symbol("u")
    Lam = u * sp.exp(-u)
    # S(w^{-1}) = w^{-w} = (w^w)^{-1} for w > 0, and S(e^u) = exp(Lambda(u))
    ok_13_sym = (
        sp.simplify(sp.exp(sp.log(1 / w) * w) - sp.exp(-w * sp.log(w))) == 0
        and sp.simplify(sp.exp(u * sp.exp(-u)) - sp.exp(Lam)) == 0
        and sp.simplify(Lam.subs(u, 1) - sp.exp(-1)) == 0
        and sp.simplify(sp.exp(Lam.subs(u, 1)) - sp.exp(sp.exp(-1))) == 0
        and sp.simplify(sp.exp(Lam.subs(u, -1)) - sp.exp(-sp.E)) == 0
    )
    # 135-dps complex Shell-Thron boundary check: u = exp(0.7 i), a = e^u, c = S(a) = a^(1/a)
    u_st = mp.exp(mp.mpc(0, "0.7"))
    a_st = mp.exp(u_st)
    c_st = a_st ** (1 / a_st)
    c_st_lam = mp.exp(u_st * mp.exp(-u_st))
    # Fixed point y = e^u satisfies c_st^y = y and multiplier |y * ln(c_st)| = |u_st| = 1
    y_st = a_st
    err_st_duality = abs(c_st - c_st_lam)
    err_st_fp = abs(mp.exp(y_st * mp.log(c_st)) - y_st)
    err_st_mult = abs(abs(y_st * mp.log(c_st)) - 1)
    # Also check both real endpoints: S(e) = e^(1/e), S(e^-1) = e^(-e)
    err_ep_hi = abs((mp.e) ** (1 / mp.e) - val_ep1e)
    err_ep_lo = abs((1 / mp.e) ** (mp.e) - val_eme)
    max_err_13 = max(err_st_duality, err_st_fp, err_st_mult, err_ep_hi, err_ep_lo)
    ok_13 = ok_13_sym and (max_err_13 < mp.mpf("1e-138"))
    record(
        "1.3",
        "Shell-Thron Endpoint Duality: S(e^u)=exp(Lambda(u)), [e^-e, e^(1/e)], complex boundary",
        ok_13,
        f"max_err={mp.nstr(max_err_13, 4)}, e^(-e)={mp.nstr(val_eme, 16)}",
    )

    # 1.4 Conjugate / Hermitian Collapse (b = bar(a)): Wirtinger, Bishop gamma_B=0, Levi form
    # Work in real coordinates a = x + i y, a_bar = x - i y
    xr, yr = sp.symbols("xr yr", real=True)
    zc = xr + sp.I * yr
    zbar = xr - sp.I * yr
    # For h = exp(zbar * log(zc)):
    # Wirtinger: d_z = 1/2 (d_x - i d_y), d_zbar = 1/2 (d_x + i d_y)
    h_expr = sp.exp(zbar * sp.log(zc))
    dz_h = sp.simplify(sp.Rational(1, 2) * (sp.diff(h_expr, xr) - sp.I * sp.diff(h_expr, yr)))
    dzbar_h = sp.simplify(sp.Rational(1, 2) * (sp.diff(h_expr, xr) + sp.I * sp.diff(h_expr, yr)))
    dz_dzbar_h = sp.simplify(
        sp.Rational(1, 2) * (sp.diff(dzbar_h, xr) - sp.I * sp.diff(dzbar_h, yr))
    )

    # Check exact formulas
    ok_wirt = (
        sp.simplify(dz_h - h_expr * zbar / zc) == 0
        and sp.simplify(dzbar_h - h_expr * sp.log(zc)) == 0
        and sp.simplify(dz_dzbar_h - h_expr * (1 + zbar * sp.log(zc)) / zc) == 0
    )

    # Exact Bishop expansion at a = 1 + zeta (zeta = p + i q, zbar = 1 + p - i q)
    # Use formal symbols z1, z1b representing zeta, bar(zeta)
    z1, z1b = sp.symbols("z1 z1b")
    log_1_z1 = z1 - z1**2 / 2 + z1**3 / 3
    arg_b = sp.expand((1 + z1b) * log_1_z1)
    # Truncate total degree <= 3
    def trunc_deg(expr, v1, v2, deg):
        poly = sp.Poly(sp.expand(expr), v1, v2)
        return sum(
            coeff * (v1**i) * (v2**j)
            for (i, j), coeff in poly.terms()
            if i + j <= deg
        )

    arg_b3 = trunc_deg(arg_b, z1, z1b, 3)
    h_b3 = trunc_deg(1 + arg_b3 + arg_b3**2 / 2 + arg_b3**3 / 6, z1, z1b, 3)
    h_b2 = trunc_deg(h_b3, z1, z1b, 2)
    # Check h(1 + z1) = 1 + z1 + z1*z1b + (1/6 z1^3 + 1/2 z1^2*z1b) + O(4)
    ok_bishop = sp.expand(h_b2 - (1 + z1 + z1 * z1b)) == 0

    # Exact Levi form of Sigma_mod: rho_tilde(a, w) = ln|w| - Re(bar(a) ln a)
    # Re(bar(a) ln a) = 1/2 * (zbar*log(zc) + zc*log(zbar))
    u_mod = sp.Rational(1, 2) * (zbar * sp.log(zc) + zc * sp.log(zbar))
    # Laplacian = 4 * d_z d_zbar u_mod = d_x^2 u_mod + d_y^2 u_mod
    d_zzbar_u = sp.simplify(
        sp.Rational(1, 4) * (sp.diff(u_mod, xr, 2) + sp.diff(u_mod, yr, 2))
    )
    levi_coeff = sp.simplify(-d_zzbar_u)
    levi_expected = sp.simplify(-xr / (xr**2 + yr**2))
    ok_levi = sp.simplify(levi_coeff - levi_expected) == 0

    # 135-dps numerical sanity check of Wirtinger & Levi at a = 2 + 3i and Levi-flat wall a = 2i
    a_test = mp.mpc(2, 3)
    eps = mp.mpf("1e-35")
    # 2nd-order central finite diff in x, y at 145 dps
    def h_fn(z):
        return mp.exp(mp.conj(z) * mp.log(z))

    dh_dx = (h_fn(a_test + eps) - h_fn(a_test - eps)) / (2 * eps)
    dh_dy = (h_fn(a_test + 1j * eps) - h_fn(a_test - 1j * eps)) / (2 * eps)
    dzbar_num = mp.mpf("0.5") * (dh_dx + 1j * dh_dy)
    dzbar_exact = h_fn(a_test) * mp.log(a_test)
    err_wirt_num = abs(dzbar_num - dzbar_exact)

    # Check Levi-flat wall Re(a) = 0: u_mod(i y) = (pi/2) * y for y > 0 (harmonic in y!)
    u_flat_1 = mp.re(mp.conj(mp.mpc(0, 2)) * mp.log(mp.mpc(0, 2)))
    err_flat = abs(u_flat_1 - mp.pi)

    ok_14 = ok_wirt and ok_bishop and ok_levi and (err_wirt_num < mp.mpf("1e-60")) and (err_flat < mp.mpf("1e-140"))
    record(
        "1.4",
        "Hermitian Collapse (b = bar(a)): dbar(a^abar)=a^abar ln a, Bishop gamma_B=0, Levi=-Re(a)/|a|^2",
        ok_14,
        f"h(1+z1)=1+z1+|z1|^2 + ({sp.expand(h_b3 - h_b2)}), L_coeff={levi_coeff}, err_num={mp.nstr(err_wirt_num, 3)}",
    )


# ===========================================================================
# GROUP 2 (FRONT 2): C^* HOPF REDUCTION & PSL_2(C) SCHWARZIAN JET COLLAPSE
# ===========================================================================
def run_group2():
    print("\n=== GROUP 2 (FRONT 2): Hopf Reduction & PSL_2(C) Schwarzian Jet Geometry ===")
    mp.mp.dps = 145

    # 2.1 C^* Hopf Reduction & S^3 -> S^2 = CP^1
    x1, y1, x2, y2, th = sp.symbols("x1 y1 x2 y2 th", real=True)
    a_c = x1 + sp.I * y1
    b_c = x2 + sp.I * y2
    X_H = sp.expand(2 * sp.re(a_c * sp.conjugate(b_c)))
    Y_H = sp.expand(2 * sp.im(a_c * sp.conjugate(b_c)))
    Z_H = sp.expand((x1**2 + y1**2) - (x2**2 + y2**2))
    norm_H = sp.factor(X_H**2 + Y_H**2 + Z_H**2)
    norm_expected = (x1**2 + y1**2 + x2**2 + y2**2) ** 2

    # U(1) invariance under (a, b) -> e^{i th}(a, b)
    a_rot = sp.expand(a_c * (sp.cos(th) + sp.I * sp.sin(th)))
    b_rot = sp.expand(b_c * (sp.cos(th) + sp.I * sp.sin(th)))
    prod_rot = sp.simplify(a_rot * sp.conjugate(b_rot) - a_c * sp.conjugate(b_c))
    # Fubini-Study area integral: int_0^infty (2 pi r) / (pi (1+r^2)^2) dr = 1
    rr = sp.Symbol("rr", positive=True)
    fs_area = sp.integrate(2 * rr / (1 + rr**2) ** 2, (rr, 0, sp.oo))

    ok_21 = (
        sp.simplify(norm_H - norm_expected) == 0
        and prod_rot == 0
        and fs_area == 1
    )
    record(
        "2.1",
        "C^* Hopf Reduction (M_7/C^* -> CP^1) & S^3 -> S^2 Hopf map + Fubini-Study c_1=1",
        ok_21,
        f"|pi_H|^2={norm_H}, FS_area={fs_area}",
    )

    # 2.2 Symbolic PSL_2(C) Schwarzian Invariance, Uniqueness, Cayley Cocycle, Inversion Duality
    z = sp.Symbol("z")
    al, be, ga, de = sp.symbols("al be ga de")
    f = sp.Function("f")
    g = sp.Function("g")

    # Möbius invariance: {M(f(z)), z} == {f(z), z}
    Mf = (al * f(z) + be) / (ga * f(z) + de)
    S_Mf = schwarzian_sym(Mf, z)
    S_f = schwarzian_sym(f(z), z)
    diff_mob = sp.simplify(S_Mf - S_f)

    # Canonical 2-jet normalization: M(f(z+eps)) = eps + (1/6){f,z} eps^3 + O(eps^4)
    eps = sp.Symbol("eps")
    f0, f1, f2, f3 = sp.symbols("f0 f1 f2 f3")
    u_jet = f1 * eps + sp.Rational(1, 2) * f2 * eps**2 + sp.Rational(1, 6) * f3 * eps**3
    M_norm = u_jet / (f1 * (1 + f2 / (2 * f1**2) * u_jet))
    M_norm_ser = sp.series(M_norm, eps, 0, 4).removeO()
    S_jet = f3 / f1 - sp.Rational(3, 2) * (f2 / f1) ** 2
    diff_uniq = sp.simplify(M_norm_ser - (eps + sp.Rational(1, 6) * S_jet * eps**3))

    # Cayley cocycle: {g(f(z)), z} == {g, w}|_{w=f(z)} * (f'(z))^2 + {f, z}
    w_var = sp.Symbol("w_var")
    S_gf = schwarzian_sym(g(f(z)), z)
    S_g_at_f = schwarzian_sym(g(w_var), w_var).subs(w_var, f(z))
    diff_cayley = sp.simplify(S_gf - (S_g_at_f * sp.diff(f(z), z) ** 2 + S_f))

    # Exact Inversion Duality via 3-jet reversion:
    # Let b = inv(a) for a(z) = a1 z + a2 z^2 + a3 z^3; compute {a, 0} and {b, 0}
    a1, a2, a3 = sp.symbols("a1 a2 a3")
    a_jet = [sp.Integer(0), a1, a2, a3]
    b_jet = poly_inv_series(a_jet, 3)
    # {f, 0} = 6*a3/a1 - (3/2)*(2*a2/a1)^2 = 6*(a1*a3 - a2^2)/a1^2
    Sa0 = sp.cancel(6 * a3 / a1 - sp.Rational(3, 2) * (2 * a2 / a1) ** 2)
    Sb0 = sp.cancel(6 * b_jet[3] / b_jet[1] - sp.Rational(3, 2) * (2 * b_jet[2] / b_jet[1]) ** 2)
    diff_inv_dual = sp.simplify(Sb0 + Sa0 / a1**2)

    ok_22 = (diff_mob == 0) and (diff_uniq == 0) and (diff_cayley == 0) and (diff_inv_dual == 0)
    record(
        "2.2",
        "PSL_2(C) Schwarzian invariance, 2-jet uniqueness, Cayley cocycle, & inversion duality",
        ok_22,
        "all 4 exact SymPy identities == 0",
    )

    # 2.3 Exact Closed-Form Schwarzians across s = -1, 0, +1, -2 (SymPy + 135-dps mpmath)
    q, b_op, c_op = sp.symbols("q b_op c_op")
    # s = -1 Möbius family
    M_gen = (al * z + be) / (ga * z + de)
    A_m1_bc = (1 - q) * (z + b_op - 1) + q * z * b_op
    F_homog = (z + b_op + c_op * z * b_op) / (1 - q * z * b_op)
    Phi_0_2 = 1 - 1 / z
    # s = -1 Box-Cox Picard generator & its exponential projective chart
    Phi_m1_bc = sp.log((1 - q) + q * z) / q
    S_m1_bc = sp.factor(schwarzian_sym(Phi_m1_bc, z))
    S_m1_bc_exp = sp.factor(q**2 / (2 * ((1 - q) + q * z) ** 2))
    Phi_m1_inv = (sp.exp(q * z) - (1 - q)) / q
    S_m1_inv = sp.simplify(schwarzian_sym(Phi_m1_inv, z))

    # s = 0 Strip-3 & Box-Cox
    S_exp = schwarzian_sym(sp.exp(z), z)
    S_log = schwarzian_sym(sp.log(z), z)
    Phi_0_q = (z ** (1 - q) - 1) / (1 - q)
    S_0_q = sp.factor(schwarzian_sym(Phi_0_q, z))
    S_0_q_exp = sp.factor(q * (2 - q) / (2 * z**2))

    # s = +1 Construction A: Phi_{1,q}(x) = (1-q)x + q ln x
    Phi_1_q = (1 - q) * z + q * sp.log(z)
    S_1_q = sp.factor(schwarzian_sym(Phi_1_q, z))
    S_1_q_exp = sp.factor(q * (4 * (1 - q) * z + q) / (2 * z**2 * ((1 - q) * z + q) ** 2))
    # Inverse Schwarzian via Inversion Duality:
    S_1_q_inv = sp.factor(-S_1_q / sp.diff(Phi_1_q, z) ** 2)
    S_1_q_inv_exp = sp.factor(-q * (4 * (1 - q) * z + q) / (2 * ((1 - q) * z + q) ** 4))

    # s = -2 Conic / Relativistic: Phi_{-2,q}'(x) = ((1-q) + q x^2)^(-1/2)
    d1_m2 = ((1 - q) + q * z**2) ** (-sp.Rational(1, 2))
    d2_m2 = sp.diff(d1_m2, z)
    d3_m2 = sp.diff(d2_m2, z)
    S_m2_q = sp.factor(d3_m2 / d1_m2 - sp.Rational(3, 2) * (d2_m2 / d1_m2) ** 2)
    Kq = -q / (1 - q)
    S_m2_q_exp = sp.factor((q**2 * z**2 - 2 * q * (1 - q)) / (2 * ((1 - q) + q * z**2) ** 2))
    S_m2_q_K = sp.factor(Kq * (2 + Kq * z**2) / (2 * (1 - Kq * z**2) ** 2))
    S_m2_at_0 = sp.simplify(S_m2_q.subs(z, 0) - Kq)

    ok_23_sym = (
        schwarzian_sym(M_gen, z) == 0
        and schwarzian_sym(A_m1_bc, z) == 0
        and schwarzian_sym(F_homog, z) == 0
        and schwarzian_sym(Phi_0_2, z) == 0
        and sp.simplify(S_m1_bc - S_m1_bc_exp) == 0
        and sp.simplify(S_m1_inv + q**2 / 2) == 0
        and S_exp == -sp.Rational(1, 2)
        and sp.simplify(S_log - 1 / (2 * z**2)) == 0
        and sp.simplify(S_0_q - S_0_q_exp) == 0
        and sp.simplify(S_1_q - S_1_q_exp) == 0
        and sp.simplify(S_1_q_inv - S_1_q_inv_exp) == 0
        and sp.simplify(S_m2_q - S_m2_q_exp) == 0
        and sp.simplify(S_m2_q - S_m2_q_K) == 0
        and S_m2_at_0 == 0
    )

    # 135-dps numerical checks via exact Taylor-jet / ODE derivatives for Phi_{1,q}^{-1} and Phi_{-2,q}
    # For Phi_{1,q}^{-1}(w) = (1/alpha) W_0(alpha e^{w/q}) at q = 3/7, w = 1.2:
    q_val = mp.mpf(3) / 7
    alp = (1 - q_val) / q_val
    w_val = mp.mpf("1.2")
    x_val = mp.lambertw(alp * mp.exp(w_val / q_val)) / alp
    # Exact derivatives of x(w) from dx/dw = x / ((1-q)x + q)
    def phi1_inv_S(xv, qv):
        D = (1 - qv) * xv + qv
        dx = xv / D
        d2x = (qv / D**2) * dx
        d3x = ((qv * D - 2 * qv * (1 - qv) * xv) / D**3) * dx**2  # check via chain rule below!
        # Let's compute using exact chain rule on dx/dw = f(x) = x/D:
        f0 = xv / D
        fp = qv / D**2
        fpp = -2 * qv * (1 - qv) / D**3
        x1 = f0
        x2 = fp * f0
        x3 = fpp * f0**2 + fp**2 * f0
        return x3 / x1 - mp.mpf("1.5") * (x2 / x1) ** 2

    S1_inv_num = phi1_inv_S(x_val, q_val)
    S1_inv_closed = -q_val * (4 * (1 - q_val) * x_val + q_val) / (2 * ((1 - q_val) * x_val + q_val) ** 4)
    err_S1_inv = abs(S1_inv_num - S1_inv_closed)

    # For Phi_{-2,q}(x) = asinh(sqrt(q/(1-q)) x)/sqrt(q) at q = 2/5, x = 0.7 via Taylor series of asinh:
    q2 = mp.mpf(2) / 5
    x2_val = mp.mpf("0.7")
    kap = mp.sqrt(q2 / (1 - q2))
    d_m2 = cauchy_derivs(lambda t: mp.asinh(kap * t) / mp.sqrt(q2), x2_val, mp.mpf("0.1"), 160)
    S_m2_num = d_m2[3] / d_m2[1] - mp.mpf("1.5") * (d_m2[2] / d_m2[1]) ** 2
    K2 = -q2 / (1 - q2)
    S_m2_closed = K2 * (2 + K2 * x2_val**2) / (2 * (1 - K2 * x2_val**2) ** 2)
    err_Sm2 = abs(S_m2_num - S_m2_closed)

    d_p1inv = cauchy_derivs(
        lambda t: mp.lambertw(alp * mp.exp(t / q_val)) / alp, w_val, mp.mpf("0.08"), 160
    )
    S1_inv_cauchy = d_p1inv[3] / d_p1inv[1] - mp.mpf("1.5") * (d_p1inv[2] / d_p1inv[1]) ** 2
    err_S1_cauchy = abs(S1_inv_cauchy - S1_inv_closed)

    max_err_23 = max(err_S1_inv, err_Sm2, err_S1_cauchy)
    ok_23 = ok_23_sym and (max_err_23 < mp.mpf("1e-136"))
    record(
        "2.3",
        "Flagship 5D/7D Schwarzians (s = -1, 0, +1, -2): SymPy exact + 135-dps Cauchy",
        ok_23,
        f"max_err={mp.nstr(max_err_23, 4)}, S_m2(0)=K_q",
    )

    # 2.4 Super-Root Tower Schwarzians {N_1,t}, {W_1,x}, {N_2,t}, {W_2,x} & Universal +3/8 Law
    t = sp.Symbol("t")
    N1 = t * sp.exp(t)
    SN1 = sp.factor(schwarzian_sym(N1, t))
    SN1_exp = sp.factor(-(t**2 + 4 * t + 6) / (2 * (t + 1) ** 2))
    SW1_of_t = sp.factor(-SN1 / sp.diff(N1, t) ** 2)
    SW1_exp = sp.factor((t**2 + 4 * t + 6) / (2 * sp.exp(2 * t) * (1 + t) ** 4))

    # Symbolic Puiseux expansion of {W_1, x} around x_* = -e^{-1} (t = -1 + u)
    # Set s = sqrt(2 e (x - x_*)) so x - x_* = (1/(2e)) s^2, and solve N_1(-1 + u) + e^{-1} = s^2/(2e)
    s_var = sp.Symbol("s_var")
    # N_1(-1 + u) + e^{-1} = e^{-1} * ((-1+u)e^u + 1) = e^{-1} * (u^2/2 + u^3/3 + u^4/8 + u^5/30 + ...)
    # Invert (u^2/2 + u^3/3 + u^4/8 + u^5/30) = s^2/2 => u = s + c2 s^2 + c3 s^3 + c4 s^4 + ...
    c2, c3, c4, c5 = sp.symbols("c2 c3 c4 c5")
    c_syms = [c2, c3, c4, c5]
    u_ans = s_var + c2 * s_var**2 + c3 * s_var**3 + c4 * s_var**4 + c5 * s_var**5
    lhs_puiseux = sp.series(2 * ((-1 + u_ans) * sp.exp(u_ans) + 1) - s_var**2, s_var, 0, 7).removeO()
    sol_p = {}
    for idx, cs in enumerate(c_syms):
        deg = idx + 3
        eq = sp.expand(lhs_puiseux.coeff(s_var, deg).subs(sol_p))
        sol_p[cs] = sp.solve(eq, cs)[0]
    u_puiseux = u_ans.subs(sol_p)
    # Substitute t = -1 + u_puiseux into (x - x_*)^2 * SW1(t) = (s^4 / (4 e^2)) * SW1(-1 + u)
    prod_W1 = sp.series(
        (s_var**4 / (4 * sp.exp(2))) * SW1_of_t.subs(t, -1 + u_puiseux), s_var, 0, 4
    ).removeO()
    # Must be 3/8 + 0*s_var + O(s_var^2)!
    coeff_s0 = sp.simplify(prod_W1.coeff(s_var, 0))
    coeff_s1 = sp.simplify(prod_W1.coeff(s_var, 1))
    coeff_s2 = sp.simplify(prod_W1.coeff(s_var, 2))
    coeff_s3 = sp.simplify(prod_W1.coeff(s_var, 3))

    # General simple critical point law in SymPy: N(t) = c2/2 * u^2 + c3/6 * u^3 + c4/24 * u^4
    u_g = sp.Symbol("u_g")
    g2, g3, g4 = sp.symbols("g2 g3 g4")
    N_gen = g2 / 2 * u_g**2 + g3 / 6 * u_g**3 + g4 / 24 * u_g**4
    SN_gen = schwarzian_sym(N_gen, u_g)
    # (N(u))^2 * (-SN_gen / (N'(u))^2) expanded in u_g:
    SW_gen_prod = sp.series(N_gen**2 * (-SN_gen / sp.diff(N_gen, u_g) ** 2), u_g, 0, 3).removeO()
    gen_u0 = sp.simplify(SW_gen_prod.coeff(u_g, 0))
    gen_u1 = sp.simplify(SW_gen_prod.coeff(u_g, 1))

    # General p-fold critical point: N(t) = u^p (exact for leading pole)
    p_sym = sp.Symbol("p_sym", positive=True)
    SN_p = sp.simplify(schwarzian_sym(u_g**p_sym, u_g))
    SW_p_coeff = sp.simplify((u_g**p_sym) ** 2 * (-SN_p / (p_sym * u_g ** (p_sym - 1)) ** 2))
    SW_p_expected = sp.simplify((1 - 1 / p_sym**2) / 2)

    # Exact closed-form {N_2, t} and {W_2, x} in SymPy
    E1 = sp.exp(t)
    N2 = t * sp.exp(t * E1)
    SN2 = sp.simplify(schwarzian_sym(N2, t))
    R2_sym = 1 + t * (1 + t) * E1
    # Check that SN2 has denominator 2 * R2_sym^2!
    SN2_num = sp.expand(sp.simplify(SN2 * 2 * R2_sym**2))
    # Express SN2_num as polynomial in E1 (substitute E = sp.Symbol('E'))
    E_sym = sp.Symbol("E")
    SN2_poly_E = sp.collect(sp.expand(SN2_num.subs(E1, E_sym)), E_sym)
    # Verify exact factorization: SN2 == SN2_num / (2 * R2_sym^2)
    SW2_of_t = sp.simplify(-SN2 / sp.diff(N2, t) ** 2)
    # Verify SW2_of_t == -SN2_num / (2 * exp(2 t e^t) * R2_sym^4)
    SW2_check = sp.simplify(
        SW2_of_t - (-SN2_num / (2 * sp.exp(2 * t * E1) * R2_sym**4))
    )

    # Verify exact clean polynomial form of SN2_num(t, E)
    P2_clean = (
        -t**2 * (t + 1) ** 4 * E_sym**4
        - 4 * t * (t + 1) ** 3 * E_sym**3
        - (t**4 + 4 * t**3 + 12 * t**2 + 12 * t + 6) * E_sym**2
        + 2 * (t**2 + 6 * t + 6) * E_sym
    )
    ok_P2_clean = sp.expand(SN2_poly_E - P2_clean) == 0

    ok_24_sym = (
        sp.simplify(SN1 - SN1_exp) == 0
        and sp.simplify(SW1_of_t - SW1_exp) == 0
        and coeff_s0 == sp.Rational(3, 8)
        and coeff_s1 == 0
        and gen_u0 == sp.Rational(3, 8)
        and gen_u1 == 0
        and sp.simplify(SW_p_coeff - SW_p_expected) == 0
        and SW2_check == 0
        and ok_P2_clean
    )

    # 135-dps numerical verification of {W_2, x} at regular point x0 = 0.2 AND +3/8 law at z_{2,1}!
    def N2_mp(tv):
        return tv * mp.exp(tv * mp.exp(tv))

    def R2_mp(tv):
        return 1 + tv * (1 + tv) * mp.exp(tv)

    def W2_mp(xv, t_guess=None):
        tv = xv if t_guess is None else t_guess
        for _ in range(80):
            et = mp.exp(tv)
            e_tet = mp.exp(tv * et)
            fval = tv * e_tet - xv
            if abs(fval) < mp.mpf("1e-142"):
                break
            dfval = e_tet * (1 + tv * (1 + tv) * et)
            tv -= fval / dfval
        return tv

    # Lambdify exact SN2_num(t, E) for 145-dps evaluation
    SN2_num_poly = sp.Poly(SN2_poly_E, E_sym)
    SN2_coeffs = [sp.lambdify(t, c, "mpmath") for c in SN2_num_poly.all_coeffs()]
    deg_E = SN2_num_poly.degree()

    def SW2_closed_mp(tv):
        et = mp.exp(tv)
        r2v = 1 + tv * (1 + tv) * et
        num = mp.mpc(0)
        for idx, cfn in enumerate(SN2_coeffs):
            num += cfn(tv) * (et ** (deg_E - idx))
        return -num / (2 * mp.exp(2 * tv * et) * r2v**4)

    # Regular point check at x0 = 0.2 via independent Cauchy circle derivatives of W_2(x)
    x0_w2 = mp.mpf("0.2")
    t0_w2 = W2_mp(x0_w2)
    d_w2 = cauchy_derivs(lambda xv: W2_mp(xv, t0_w2), x0_w2, mp.mpf("0.05"), 180)
    SW2_cauchy = d_w2[3] / d_w2[1] - mp.mpf("1.5") * (d_w2[2] / d_w2[1]) ** 2
    SW2_formula = SW2_closed_mp(t0_w2)
    err_SW2_reg = abs(SW2_cauchy - SW2_formula)

    # Track D primary conjugate branch point z_{2,1}: solve R_2(t_*^{(2)}) = 0 to 145 dps
    t_star2 = mp.mpc("-0.5", "0.7")
    for _ in range(80):
        et = mp.exp(t_star2)
        fval = 1 + t_star2 * (1 + t_star2) * et
        if abs(fval) < mp.mpf("1e-142"):
            break
        dfval = (1 + 3 * t_star2 + t_star2**2) * et
        t_star2 -= fval / dfval
    z_21 = N2_mp(t_star2)
    # Verify exact +3/8 law to > 130 dps via Taylor approach t = t_star2 + delta!
    # Check both (N2(t) - z_21)^2 * SW2(t) at delta = 1e-67 (gives O(delta^2) ~ 1e-134!)
    # AND exact analytic residue from N2''(t_star2) and SN2_num(t_star2):
    # At R_2(t_*) = 0, (N_2(t) - z_{2,1})^2 * {W_2, x} -> -(SN2_num(t_*)) / (8 * e^{2 t_* e^{t_*}} * (R_2'(t_*))^2) * ...
    # Let's check directly with high-precision mpmath at mp.dps = 280 so delta = 1e-70 has 0 cancellation!
    with mp.workdps(280):
        ts = t_star2
        for _ in range(30):
            et = mp.exp(ts)
            ts -= (1 + ts * (1 + ts) * et) / ((1 + 3 * ts + ts**2) * et)
        z21_hi = ts * mp.exp(ts * mp.exp(ts))
        delta = mp.mpc("1e-68", "1e-68")
        t_near = ts + delta
        x_near = t_near * mp.exp(t_near * mp.exp(t_near))
        sw2_near = SW2_closed_mp(t_near)
        prod_near = (x_near - z21_hi) ** 2 * sw2_near
        err_w2_38 = abs(prod_near - mp.mpf(3) / 8)
        # Also verify vanishing of (x - z_{2,1})^(1/2) term via antipodal average vs difference!
        t_near_opp = ts - delta
        x_near_opp = t_near_opp * mp.exp(t_near_opp * mp.exp(t_near_opp))
        sw2_near_opp = SW2_closed_mp(t_near_opp)
        prod_opp = (x_near_opp - z21_hi) ** 2 * sw2_near_opp
        # Note x_near - z21 ~ c2/2 delta^2, so (prod_near - prod_opp)/(2*delta) tests the O(delta) = O((x-z21)^(1/2)) term!
        coeff_half_w2 = abs(prod_near - prod_opp) / (2 * abs(delta))

    ok_24 = (
        ok_24_sym
        and (err_SW2_reg < mp.mpf("1e-138"))
        and (err_w2_38 < mp.mpf("1e-133"))
        and (coeff_half_w2 < mp.mpf("1e-65"))
    )
    record(
        "2.4",
        "W_1/N_1 & W_2/N_2 Schwarzians + universal +3/8 branch-point law (SymPy W_1 + 130-dps W_2)",
        ok_24,
        f"W_1_Puiseux={prod_W1}, err_SW2_reg={mp.nstr(err_SW2_reg, 3)}, err_W2_3/8={mp.nstr(err_w2_38, 3)}, |z_21|={mp.nstr(abs(z_21), 15)}",
    )
    print(f"    [INFO] SN2_num(t, E=e^t) = {SN2_poly_E}")

    # 2.5 Exact ODE-Schwarzian Unification: Airy Bi/Ai (-2z) & Legendre tau(lambda) to 135 dps
    lam = sp.Symbol("lam")
    p_leg = (1 - 2 * lam) / (lam * (1 - lam))
    q_leg = -1 / (4 * lam * (1 - lam))
    S_leg_sym = sp.factor(2 * q_leg - sp.diff(p_leg, lam) - sp.Rational(1, 2) * p_leg**2)
    S_leg_exp = sp.factor((1 - lam + lam**2) / (2 * lam**2 * (1 - lam) ** 2))
    ok_25_sym = sp.simplify(S_leg_sym - S_leg_exp) == 0

    # 135-dps Airy Schwarzian via direct Cauchy derivatives of Bi(z)/Ai(z) (no ODE shortcut!)
    mp.mp.dps = 155
    max_err_airy = mp.mpf(0)
    for z_pt in [mp.mpf("0.7"), mp.mpf("-1.3"), mp.mpc("0.5", "0.8")]:
        d_ai = cauchy_derivs(lambda t: mp.airybi(t) / mp.airyai(t), z_pt, mp.mpf("0.08"), 180)
        S_ai_num = d_ai[3] / d_ai[1] - mp.mpf("1.5") * (d_ai[2] / d_ai[1]) ** 2
        max_err_airy = max(max_err_airy, abs(S_ai_num - (-2 * z_pt)))

    # 135-dps Legendre Schwarzian via direct Cauchy derivatives of i K(1-lam)/K(lam) (no ODE shortcut!)
    max_err_leg = mp.mpf(0)
    for l_pt in [mp.mpf("0.5"), mp.mpf(1) / 3, mp.mpc("0.4", "0.3")]:
        d_lg = cauchy_derivs(
            lambda m: 1j * mp.ellipk(1 - m) / mp.ellipk(m), l_pt, mp.mpf("0.04"), 180
        )
        S_lg_num = d_lg[3] / d_lg[1] - mp.mpf("1.5") * (d_lg[2] / d_lg[1]) ** 2
        S_lg_exact = (1 - l_pt + l_pt**2) / (2 * l_pt**2 * (1 - l_pt) ** 2)
        max_err_leg = max(max_err_leg, abs(S_lg_num - S_lg_exact))

    ok_25 = ok_25_sym and (max_err_airy < mp.mpf("1e-140")) and (max_err_leg < mp.mpf("1e-138"))
    record(
        "2.5",
        "ODE-Schwarzian Unification: 135-dps Airy {Bi/Ai,z}=-2z & Legendre {tau,lam}=(1-l+l^2)/(2 l^2(1-l)^2)",
        ok_25,
        f"err_Airy={mp.nstr(max_err_airy, 4)}, err_Leg={mp.nstr(max_err_leg, 4)}",
    )


# ===========================================================================
# GROUP 3 (FRONT 3): FUNCTIONAL-INVERSION Z/2Z JET ORBIFOLD & BABBAGE LOCUS
# ===========================================================================
def run_group3():
    print("\n=== GROUP 3 (FRONT 3): Functional-Inversion Z/2Z Jet Orbifold & Babbage Manifold ===")
    mp.mp.dps = 145

    # 3.1 Exact Order-7 Faa di Bruno / Lagrange-Burmann Jet-Inversion iota & iota^2 = id
    N = 7
    a = [sp.Integer(0)] + [sp.Symbol(f"a{i}") for i in range(1, N + 1)]
    b = poly_inv_series(a, N)
    # Check composition a(b(w)) == w mod w^8
    ab = poly_comp(a, b, N)
    ok_ab = all(sp.simplify(ab[k] - (1 if k == 1 else 0)) == 0 for k in range(1, N + 1))
    # Verify iota(iota(a)) == a identically by applying poly_inv_series to b!
    # Wait: even cleaner and faster — substitute a_i -> b_i in b_n!
    # Wait: poly_inv_series(b, N) directly computes iota(b) = iota^2(a)!
    bb = poly_inv_series(b, N)
    ok_inv2 = all(sp.simplify(bb[k] - a[k]) == 0 for k in range(1, N + 1))
    # Also verify exact Lagrange-Burmann formula b_n = (1/n) [z^(n-1)] (z/f(z))^n for n=1..7!
    z = sp.Symbol("z")
    # Write z/f(z) = (1/a1) * (1 + sum_{k=1}^6 (a_{k+1}/a1) z^k)^(-1)
    u_poly = [sp.Integer(1)] + [a[k + 1] / a[1] for k in range(1, N)]
    # Compute inv_u = 1/u_poly mod z^N
    inv_u = [sp.Integer(0)] * N
    inv_u[0] = sp.Integer(1)
    for k in range(1, N):
        inv_u[k] = sp.cancel(-sum(u_poly[j] * inv_u[k - j] for j in range(1, k + 1)))
    ok_lb = True
    pow_inv_u = [sp.Integer(1)] + [sp.Integer(0)] * (N - 1)
    for n in range(1, N + 1):
        pow_inv_u = poly_mul(pow_inv_u, inv_u, N - 1)
        b_lb = sp.cancel(pow_inv_u[n - 1] / (n * a[1] ** n))
        if sp.simplify(b_lb - b[n]) != 0:
            ok_lb = False

    ok_31 = ok_ab and ok_inv2 and ok_lb
    record(
        "3.1",
        "Order-7 Faa di Bruno / Lagrange-Burmann jet-inversion iota: a(b)=id, LB match, & iota^2=id",
        ok_31,
        f"b2={sp.factor(b[2])}, b3={sp.factor(b[3])}, b4={sp.factor(b[4])}",
    )
    for k in range(1, N + 1):
        print(f"    [INFO] b_{k} = {sp.factor(b[k])}")

    # 3.2 Complete Babbage Fixed-Point Dichotomy on J^k_reg (Branch +1 & Branch -1 through k=9)
    # Branch +1: a1 = +1 => unique isolated fixed point a_2 = ... = a_7 = 0
    a_p1 = [sp.Integer(0), sp.Integer(1)] + [sp.Symbol(f"p{i}") for i in range(2, 8)]
    sol_p1 = {}
    for n in range(2, 8):
        fcur = [c.subs(sol_p1) for c in a_p1[:n + 1]]
        ff = poly_comp(fcur, fcur, n)
        # Must be 2 * p_n == 0 => p_n = 0
        assert sp.simplify(ff[n] - 2 * a_p1[n]) == 0
        sol_p1[a_p1[n]] = sp.Integer(0)
    ok_branch_p1 = all(v == 0 for v in sol_p1.values())

    # Branch -1: a1 = -1 through k = 9
    N9 = 9
    am = [sp.Integer(0), sp.Integer(-1)] + [sp.Symbol(f"a{i}") for i in range(2, N9 + 1)]
    sol_m1 = {}
    even_vanish = True
    for n in range(2, N9 + 1):
        fcur = [c.subs(sol_m1) for c in am[:n + 1]]
        ff = poly_comp(fcur, fcur, n)
        cn = sp.expand(ff[n])
        if n % 2 == 0:
            if cn != 0:
                even_vanish = False
        else:
            sol_m1[am[n]] = sp.expand(sp.solve(cn, am[n])[0])

    # Check exact polynomials a_3, a_5, a_7, a_9
    a2, a4, a6, a8 = am[2], am[4], am[6], am[8]
    a3_exp = -a2**2
    a5_exp = 2 * a2**4 - 3 * a2 * a4
    a7_exp = -13 * a2**6 + 18 * a2**3 * a4 - 4 * a2 * a6 - 2 * a4**2
    a9_exp = 145 * a2**8 - 221 * a2**5 * a4 + 35 * a2**3 * a6 + 50 * a2**2 * a4**2 - 5 * a2 * a8 - 5 * a4 * a6
    ok_odd_polys = (
        sp.expand(sol_m1[am[3]] - a3_exp) == 0
        and sp.expand(sol_m1[am[5]] - a5_exp) == 0
        and sp.expand(sol_m1[am[7]] - a7_exp) == 0
        and sp.expand(sol_m1[am[9]] - a9_exp) == 0
    )

    # Verify exact symmetric implicit parametrization z + f(z) = sum_{m=1}^4 c_m (z f(z))^m!
    f_bab = [c.subs(sol_m1) for c in am]
    # u(z) = z * f_bab(z) mod z^10
    u_bab = [sp.Integer(0)] + f_bab[:-1]
    c_sym = [sp.Integer(0)] + [sp.Symbol(f"c{m}") for m in range(1, 5)]
    # RHS = sum_{m=1}^4 c_m u_bab^m mod z^10
    rhs = [sp.Integer(0)] * (N9 + 1)
    upow = [sp.Integer(1)] + [sp.Integer(0)] * N9
    for m in range(1, 5):
        upow = poly_mul(upow, u_bab, N9)
        for k in range(N9 + 1):
            if upow[k] != 0:
                rhs[k] = sp.expand(rhs[k] + c_sym[m] * upow[k])
    # Solve even degrees 2, 4, 6, 8 for c_1, c_2, c_3, c_4
    lhs = [sp.Integer(0), sp.Integer(0)] + f_bab[2:]
    c_sol = {}
    for m in range(1, 5):
        eq_m = sp.expand((lhs[2 * m] - rhs[2 * m]).subs(c_sol))
        c_sol[c_sym[m]] = sp.expand(sp.solve(eq_m, c_sym[m])[0])
    # Verify ALL odd degrees 3, 5, 7, 9 vanish identically!
    ok_sym_param = all(
        sp.expand((lhs[k] - rhs[k]).subs(c_sol)) == 0 for k in range(1, N9 + 1)
    )
    # Check Möbius involutive model M(z) = -z / (1 + a2 z) => a_k = (-1)^k a2^(k-1) has c_1=-a2, c_2=c_3=c_4=0!
    mob_subs = {a4: a2**3, a6: a2**5, a8: a2**7}
    ok_mob_model = (
        sp.expand(c_sol[c_sym[1]].subs(mob_subs) + a2) == 0
        and sp.expand(c_sol[c_sym[2]].subs(mob_subs)) == 0
        and sp.expand(c_sol[c_sym[3]].subs(mob_subs)) == 0
        and sp.expand(c_sol[c_sym[4]].subs(mob_subs)) == 0
    )

    ok_32 = ok_branch_p1 and even_vanish and ok_odd_polys and ok_sym_param and ok_mob_model
    record(
        "3.2",
        "Complete Babbage Dichotomy (Branch +1 isolated, Branch -1 dim floor(k/2), exact a3..a9 & z+f=H(zf))",
        ok_32,
        f"c1={c_sol[c_sym[1]]}, c2={c_sol[c_sym[2]]}, c3={c_sol[c_sym[3]]}",
    )

    # 3.3 Exact Mirror Jet Pairing N_m <-> W_m (m = 1, 2, 3, infty) through order k = 7
    def exp_poly(p, N_ord):
        """exp(p(z)) mod z^(N_ord+1) assuming p[0] == 0."""
        res = [sp.Integer(1)] + [sp.Integer(0)] * N_ord
        ppow = [sp.Integer(1)] + [sp.Integer(0)] * N_ord
        for k in range(1, N_ord + 1):
            ppow = poly_mul(ppow, p, N_ord)
            inv_fact = sp.Rational(1, sp.factorial(k))
            for i in range(N_ord + 1):
                res[i] = sp.expand(res[i] + ppow[i] * inv_fact)
        return res

    # Build N_1, N_2, N_3 as exact rational lists of length 8 (coeffs 0..7)
    N_jets = {}
    t_jet = [sp.Integer(0), sp.Integer(1)] + [sp.Integer(0)] * (N - 1)
    cur = t_jet
    for m in range(1, 4):
        cur = poly_mul(t_jet, exp_poly(cur, N), N)
        N_jets[m] = cur
    # W_infty(x) = x e^{-x}, N_infty(t) = -W_1(-t)
    W_inf_jet = poly_mul(t_jet, exp_poly([-c for c in t_jet], N), N)
    W1_jet = poly_inv_series(N_jets[1], N)
    N_inf_jet = [(-1) ** (k + 1) * W1_jet[k] for k in range(N + 1)]

    W_jets = {m: poly_inv_series(N_jets[m], N) for m in (1, 2, 3)}
    W_jets["inf"] = W_inf_jet
    N_jets["inf"] = N_inf_jet

    # Verify W_m == iota(N_m) and N_m == iota(W_m) for all m in {1, 2, 3, inf}
    # AND exact sigma-conjugacy W_inf = sigma o N_1 o sigma, N_inf = sigma o W_1 o sigma!
    ok_mirror = True
    for m in (1, 2, 3, "inf"):
        inv_Nm = poly_inv_series(N_jets[m], N)
        inv_Wm = poly_inv_series(W_jets[m], N)
        if inv_Nm != W_jets[m] or inv_Wm != N_jets[m]:
            ok_mirror = False
    # Check sigma-conjugacy: (-N_1(-z)) == W_inf(z)
    sigma_N1 = [(-1) ** (k + 1) * N_jets[1][k] for k in range(N + 1)]
    ok_sigma_conj = (sigma_N1 == W_inf_jet) and (poly_inv_series(W_inf_jet, N) == N_inf_jet)

    # Check exact formulas for N_1 and W_1 coefficients
    ok_W1_exact = all(
        W_jets[1][n] == sp.Rational((-n) ** (n - 1), sp.factorial(n)) for n in range(1, N + 1)
    )
    ok_Ninf_exact = all(
        N_jets["inf"][n] == sp.Rational(n ** (n - 1), sp.factorial(n)) for n in range(1, N + 1)
    )

    # Print exact mirror jet tables and L2 fixed-point distances
    ok_33 = ok_mirror and ok_sigma_conj and ok_W1_exact and ok_Ninf_exact
    record(
        "3.3",
        "Exact order-7 mirror jet pairings N_m <-> W_m (m=1,2,3,infty) & sigma-conjugacy",
        ok_33,
        "all 4 pairs exact rational matches",
    )
    for m in (1, 2, 3, "inf"):
        d_mir = mp.sqrt(sum(mp.mpf(str((N_jets[m][k] - W_jets[m][k]) ** 2)) for k in range(1, N + 1)))
        comp_nn = poly_comp(N_jets[m], N_jets[m], N)
        d_bab = mp.sqrt(
            sum(mp.mpf(str((comp_nn[k] - (1 if k == 1 else 0)) ** 2)) for k in range(1, N + 1))
        )
        print(f"    [INFO] m={m}: N_m[1..7] = {N_jets[m][1:]}")
        print(f"    [INFO] m={m}: W_m[1..7] = {W_jets[m][1:]}")
        print(f"    [INFO] m={m}: ||N_m - W_m||_7 = {mp.nstr(d_mir, 12)}, ||N_m o N_m - id||_7 = {mp.nstr(d_bab, 12)}")

    # 3.4 Exact Schwarzian Anti-Symmetry Law on Babbage Locus Fix_{-1}(iota)
    # Symbolic check through order z^4 on general 7-jet f_bab(z) = -z + a2 z^2 + ... + a7 z^7
    f_bab7_expr = sum(f_bab[k] * z**k for k in range(1, 8))
    S_fbab = sp.series(schwarzian_sym(f_bab7_expr, z), z, 0, 5).removeO()
    S_fbab_0 = sp.simplify(S_fbab.subs(z, 0))
    S_fbab_1 = sp.factor(sp.diff(S_fbab, z).subs(z, 0))
    S_fbab_2 = sp.factor(sp.diff(S_fbab, z, 2).subs(z, 0))
    # Anti-symmetry check: S(f(z))*(f'(z))^2 + S(z) == 0 mod z^5
    fp_expr = sp.diff(f_bab7_expr, z)
    antisym_ser = sp.series(
        S_fbab.subs(z, f_bab7_expr) * fp_expr**2 + S_fbab, z, 0, 5
    ).removeO()
    ok_antisym_sym = sp.expand(antisym_ser) == 0

    # 135-dps check on an EXPLICIT non-Möbius algebraic Babbage involution:
    # Solve z + w = c1 * z * w + c2 * z^2 * w^2 with c1 = -1/2, c2 = 1/5
    # => (c2 z^2) w^2 + (c1 z - 1) w - z = 0
    # Branch with w(0) = 0, w'(0) = -1:
    # w = ((1 - c1 z) - sqrt((1 - c1 z)^2 + 4 c2 z^3)) / (2 c2 z^2)
    #   = -2 z / ((1 - c1 z) + sqrt((1 - c1 z)^2 + 4 c2 z^3))  (smooth at z=0!)
    c1_v = mp.mpf("-0.5")
    c2_v = mp.mpf("0.2")

    def f_nonmob(zv):
        disc = mp.sqrt((1 - c1_v * zv) ** 2 + 4 * c2_v * zv**3)
        return -2 * zv / ((1 - c1_v * zv) + disc)

    z_b = mp.mpc("0.15", "0.07")
    w_b = f_nonmob(z_b)
    err_invol = abs(f_nonmob(w_b) - z_b)
    d_fz = cauchy_derivs(f_nonmob, z_b, mp.mpf("0.04"), 180)
    d_fw = cauchy_derivs(f_nonmob, w_b, mp.mpf("0.04"), 180)
    Sf_z = d_fz[3] / d_fz[1] - mp.mpf("1.5") * (d_fz[2] / d_fz[1]) ** 2
    Sf_w = d_fw[3] / d_fw[1] - mp.mpf("1.5") * (d_fw[2] / d_fw[1]) ** 2
    err_antisym_num = abs(Sf_w * d_fz[1] ** 2 + Sf_z)

    ok_34 = (
        S_fbab_0 == 0
        and sp.simplify(S_fbab_1 + 24 * (a4 - a2**3)) == 0
        and ok_antisym_sym
        and (err_invol < mp.mpf("1e-140"))
        and (err_antisym_num < mp.mpf("1e-136"))
        and (abs(Sf_z) > mp.mpf("0.1"))  # confirm genuinely non-Möbius!
    )
    record(
        "3.4",
        "Schwarzian Anti-Symmetry Law {f,f(z)}(f'(z))^2 + {f,z} = 0 on Fix_{-1}(iota) (SymPy + 135 dps)",
        ok_34,
        f"S(0)=0, S'(0)={S_fbab_1}, |S(z_b)|={mp.nstr(abs(Sf_z), 6)}, err_num={mp.nstr(err_antisym_num, 4)}",
    )
    print(f"    [INFO] General Babbage 7-jet Schwarzian: S(z) = {sp.expand(S_fbab)}")


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("Verification Suite: 7D Complex-Inverse Collapses, PSL_2(C) Schwarzian Jet")
    print("Geometry, Hopf/CR Reduction, & Functional-Inversion Z/2Z Jet Orbifold")
    print("=" * 78)

    run_group1()
    run_group2()
    run_group3()

    elapsed = time.perf_counter() - t0
    passed = sum(1 for r in RESULTS if r[2])
    failed = len(RESULTS) - passed
    print("\n" + "=" * 78)
    print(f"SUMMARY: {passed}/{len(RESULTS)} checks PASSED, {failed} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
