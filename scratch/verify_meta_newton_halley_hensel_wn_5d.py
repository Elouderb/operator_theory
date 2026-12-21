#!/usr/bin/env python3
"""
Verification Suite for:
  Meta-Newton Operators, Exact Lambert-W & erfi/erf Meta-Halley Fixed Points,
  Halley s=-2 Schwarzian Dynamics, Commutative-Algebra Jacobian Collapse vs. Quaternionic [NULL],
  and p-Adic Hensel-Newton / Bruhat-Tits / Composite-Base Chimera Dynamics
  (D:/Math/operator_theory/theorems/meta_newton_halley_hensel_wn_5d.md)

Strict 4-thread CPU cap enforced via environment variables.
Zero failures required across all checks.
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
from fractions import Fraction
import sympy as sp
import mpmath as mp

t_start = time.perf_counter()
mp.mp.dps = 165  # Working precision >= 165 dps to certify 140-150+ dps cleanly

RESULTS = []

def record(check_id: str, name: str, ok: bool, detail: str):
    status = "PASS" if ok else "FAIL"
    RESULTS.append((check_id, name, ok, detail))
    print(f"[{status}] Check {check_id}: {name} | {detail}")
    if not ok:
        raise AssertionError(f"Check {check_id} FAILED: {name} | {detail}")


# =============================================================================
# FRONT 1: Meta-Newton, Exact Lambert-W Fixed Points, Meta-Halley erfi/erf ODE,
#          and Iterated Meta-Newton Orbits + Frechet Linearization
# =============================================================================

def run_front1():
    print("\n=== FRONT 1: Meta-Newton, Meta-Halley Closed-Form ODE, & Iterated Orbits ===")
    z, c, lam, alpha = sp.symbols("z c lam alpha")

    # -------------------------------------------------------------------------
    # Check 1.1: Exact Meta-Newton Fixed-Point Theorem & 150-dps Certification
    # -------------------------------------------------------------------------
    W = sp.LambertW(c * z)
    gc = -sp.exp(W) / c
    gc_alt = -z / W
    # Verify identity -z/W = -exp(W)/c using W*exp(W) = c*z
    # SymPy differentiates LambertW(c*z) cleanly:
    gcp = sp.simplify(sp.diff(gc, z))
    N_gc = sp.simplify(z - gc / gcp)
    # Substitute c*z = W*exp(W) via dummy w to get exact algebraic 0
    w = sp.Symbol("w")
    # Using z = w*exp(w)/c:
    # gc = -exp(w)/c, dz/dw = (1+w)*exp(w)/c, dg/dw = -exp(w)/c => gc' = -1/(1+w)
    gc_w = -sp.exp(w) / c
    z_w = w * sp.exp(w) / c
    gcp_w = sp.diff(gc_w, w) / sp.diff(z_w, w)
    N_gc_w = sp.simplify(z_w - gc_w / gcp_w)
    sym_fp_res = sp.simplify(N_gc_w - gc_w)
    # Scale invariance & sign involution N[lam * g] = N[g]
    N_lam_g = sp.simplify(z_w - (lam * gc_w) / (lam * gcp_w))
    sym_inv_res = sp.simplify(N_lam_g - gc_w)
    # Also check g(z) = z is NOT a fixed point: N[z] = 0
    sym_z_res = sp.simplify(z - z / sp.diff(z, z))

    # 150-dps mpmath certification on W_0 (principal) AND W_{-1} (secondary)
    max_err_150 = mp.mpf("0")
    test_cases = [
        (mp.mpf("1"), mp.mpf("0.2"), 0),
        (mp.mpc("1.3", "-0.7"), mp.mpc("0.15", "0.25"), 0),
        (mp.mpf("1"), mp.mpf("-0.2"), -1),
        (mp.mpf("-2.5"), mp.mpf("0.1"), -1),
    ]
    for c_val, z_val, branch in test_cases:
        w_val = mp.lambertw(c_val * z_val, k=branch)
        g_val1 = -z_val / w_val
        g_val2 = -mp.exp(w_val) / c_val
        gp_val = -mp.mpf("1") / (1 + w_val)
        n_val = z_val - g_val2 / gp_val
        # Also test sign involution: -g_val2 maps in 1 step to +g_val2!
        n_neg = z_val - (-g_val2) / (-gp_val)
        err = max(abs(g_val1 - g_val2), abs(n_val - g_val2), abs(n_neg - g_val2))
        if err > max_err_150:
            max_err_150 = err

    ok_11 = (sym_fp_res == 0 and sym_inv_res == 0 and sym_z_res == 0
             and max_err_150 < mp.mpf("1e-150"))
    record("1.1", "Meta-Newton Lambert-W Fixed Points & Sign Involution", ok_11,
           f"SymPy fp_res={sym_fp_res}, inv_res={sym_inv_res}, N[z]={sym_z_res}, 150-dps max_err={mp.nstr(max_err_150, 4)}")

    # -------------------------------------------------------------------------
    # Check 1.2: Shifted Meta-Newton Eigenfunctions vs. Constant-Step / Exponential Family
    # -------------------------------------------------------------------------
    C_sym = sp.Symbol("C")
    # 1) N_shift[f] := f - f/f' = lam * f  (lam != 1) => f(z) = z/(1-lam) + C
    f_lin = z / (1 - lam) + C_sym
    res_shift_lin = sp.simplify((f_lin - f_lin / sp.diff(f_lin, z)) - lam * f_lin)
    # 2) Honest [NULL]: f_exp = C * exp(z/(1-lam)) does NOT solve f - f/f' = lam*f!
    f_exp = C_sym * sp.exp(z / (1 - lam))
    shift_exp_lhs = sp.simplify(f_exp - f_exp / sp.diff(f_exp, z))
    shift_exp_diff = sp.simplify(shift_exp_lhs - (f_exp - (1 - lam)))  # equals f - (1-lam)!
    shift_exp_fail = sp.simplify(shift_exp_lhs - lam * f_exp)  # nonzero!
    # 3) Exact operators for which f_exp = C*exp(z/(1-lam)) IS the exact eigenfunction:
    #    (a) Constant-step Meta-Newton: N[f](z) = z - (1-lam)
    res_const_step = sp.simplify((z - f_exp / sp.diff(f_exp, z)) - (z - (1 - lam)))
    #    (b) Multiplicative / homogeneous Newton: N_mult[f] := f - f^2/f' = lam * f
    res_mult_eig = sp.simplify((f_exp - f_exp**2 / sp.diff(f_exp, z)) - lam * f_exp)
    #    (c) Inverse-derivative operator (I - D^{-1})f = lam*f <=> f' = f/(1-lam)
    res_inv_deriv = sp.simplify(sp.diff(f_exp, z) - f_exp / (1 - lam))

    ok_12 = (res_shift_lin == 0 and shift_exp_diff == 0 and shift_exp_fail != 0
             and res_const_step == 0 and res_mult_eig == 0 and res_inv_deriv == 0)
    record("1.2", "Shifted vs. Constant-Step/Multiplicative Meta-Newton Eigenfunctions (+[NULL])", ok_12,
           f"lin_res={res_shift_lin}, exp_gives_f-(1-lam)={shift_exp_diff}, exp_const_step={res_const_step}, exp_mult={res_mult_eig}")

    # -------------------------------------------------------------------------
    # Check 1.3: Exact Meta-Halley Fixed-Point Theorem (Riccati -> Kummer -> erfi/erf + 145-dps)
    # -------------------------------------------------------------------------
    t, tau, kap, ktil, C_h = sp.symbols("t tau kap ktil C_h")
    # 1) Scaling reduction & Riccati/Kummer check
    u, p, s = sp.symbols("u p s")
    # Check Kummer ODE: 2*s*Y'' + (1-s)*Y' + (1/2)*Y = 0
    Y1 = sp.sqrt(s)
    Y2 = sp.exp(s / 2) - sp.sqrt(sp.pi * s / 2) * sp.erfi(sp.sqrt(s / 2))
    kummer_res1 = sp.simplify(2 * s * sp.diff(Y1, s, 2) + (1 - s) * sp.diff(Y1, s) + sp.Rational(1, 2) * Y1)
    kummer_res2 = sp.simplify(2 * s * sp.diff(Y2, s, 2) + (1 - s) * sp.diff(Y2, s) + sp.Rational(1, 2) * Y2)

    # 2) Exact general parametric closed-form solution (positive-slope branch in erfi(t))
    denom_z = sp.exp(t**2) + t * (kap - sp.sqrt(sp.pi) * sp.erfi(t))
    z_par = C_h * t / denom_z
    g_par = C_h / (kap - sp.sqrt(sp.pi) * sp.erfi(t))
    dz_dt = sp.simplify(sp.diff(z_par, t))
    dg_dt = sp.simplify(sp.diff(g_par, t))
    gp_par = sp.simplify(dg_dt / dz_dt)
    gpp_par = sp.simplify(sp.diff(gp_par, t) / dz_dt)
    H_par = sp.simplify(z_par - (g_par / gp_par) / (1 - sp.Rational(1, 2) * (g_par / gp_par) * (gpp_par / gp_par)))
    mh_erfi_res = sp.simplify(H_par - g_par)

    # 3) Exact real negative-slope branch (erf(tau), p0 = -2/ktil^2 < 0)
    #    Obtained from t = i*tau, kap = i*ktil, C_h = i*C_tilde:
    #    C_h * t = -C_tilde * tau (minus sign from i^2 = -1!)
    z_erf = -C_h * tau / (sp.exp(-tau**2) - tau * (ktil - sp.sqrt(sp.pi) * sp.erf(tau)))
    g_erf = C_h / (ktil - sp.sqrt(sp.pi) * sp.erf(tau))
    dz_dtau = sp.simplify(sp.diff(z_erf, tau))
    dg_dtau = sp.simplify(sp.diff(g_erf, tau))
    gp_erf = sp.simplify(dg_dtau / dz_dtau)
    gpp_erf = sp.simplify(sp.diff(gp_erf, tau) / dz_dtau)
    H_erf = sp.simplify(z_erf - (g_erf / gp_erf) / (1 - sp.Rational(1, 2) * (g_erf / gp_erf) * (gpp_erf / gp_erf)))
    mh_erf_res = sp.simplify(H_erf - g_erf)

    # 4) Exact closed-form first integral I(z, g, g') = sqrt(pi)*erfi(t_inv) + z*exp(t_inv^2)/(t_inv*(g-z)) = kap!
    # Check that substituting z_par, g_par, gp_par recovers kap identically!
    # Note s = z^2 * g' / g^2 = 2*t^2:
    s_check = sp.simplify(z_par**2 * gp_par / g_par**2 - 2 * t**2)
    I_eval = sp.simplify(sp.sqrt(sp.pi) * sp.erfi(t) + z_par * sp.exp(t**2) / (t * (g_par - z_par)) - kap)

    # 5) Taylor expansion verification at z=0 for g(0)=1, g'(0)=-1 (ktil=sqrt(2), C_h=sqrt(2))
    # Compare series of g_erf(tau(z)) vs direct ODE Taylor recurrence through z^6!
    g_ser = sp.Integer(1) - z
    ode_coeffs = [sp.Integer(1), sp.Integer(-1)]
    for k in range(2, 7):
        ck = sp.Symbol(f"ck{k}")
        gt = g_ser + ck * z**k
        res_k = sp.series((z - gt) * (2 * sp.diff(gt, z)**2 - gt * sp.diff(gt, z, 2)) - 2 * gt * sp.diff(gt, z),
                          z, 0, k - 1).removeO()
        sol_ck = sp.solve(sp.expand(res_k).coeff(z, k - 2), ck)[0]
        ode_coeffs.append(sol_ck)
        g_ser = g_ser + sol_ck * z**k

    # Invert z_erf(tau) at ktil=sqrt(2), C_h=sqrt(2) to O(z^7)
    z_erf_spec = z_erf.subs({ktil: sp.sqrt(2), C_h: sp.sqrt(2)})
    g_erf_spec = g_erf.subs({ktil: sp.sqrt(2), C_h: sp.sqrt(2)})
    z_tau_ser = sp.series(z_erf_spec, tau, 0, 7).removeO()
    g_tau_ser = sp.series(g_erf_spec, tau, 0, 7).removeO()
    # Substitute tau = sum b_k z^k
    tau_of_z = sp.Integer(0)
    for k in range(1, 7):
        bk = sp.Symbol(f"bk{k}")
        tt = tau_of_z + bk * z**k
        eq_k = sp.series(z_tau_ser.subs(tau, tt) - z, z, 0, k + 1).removeO()
        sol_bk = sp.solve(sp.expand(eq_k).coeff(z, k), bk)[0]
        tau_of_z = tau_of_z + sol_bk * z**k
    g_from_erf = sp.series(g_tau_ser.subs(tau, tau_of_z), z, 0, 7).removeO()
    taylor_match = sp.simplify(g_from_erf - g_ser)

    # 6) 145-dps mpmath certification on BOTH erfi (p0>0) and erf (p0<0) branches!
    def eval_mh_erfi(t_v, kap_v, C_v):
        sp_pi = mp.sqrt(mp.pi)
        erfi_v = mp.erfi(t_v)
        ex = mp.exp(t_v**2)
        D1 = kap_v - sp_pi * erfi_v
        D2 = ex + t_v * D1
        zv = C_v * t_v / D2
        gv = C_v / D1
        # Exact derivatives from SymPy formulas:
        # dz/dt = C * exp(t^2) / D2^2, dg/dt = 2*C*exp(t^2) / D1^2
        gpv = 2 * (D2 / D1)**2
        # g''(z) = 4*(2*D2*exp(t^2) + D1^2)*D2^3*exp(-t^2) / (C * D1^3)
        gppv = 4 * (2 * D2 * ex + D1**2) * (D2**3) * mp.exp(-t_v**2) / (C_v * D1**3)
        u_v = gv / gpv
        H_v = zv - u_v / (1 - mp.mpf("0.5") * u_v * (gppv / gpv))
        I_v = sp_pi * erfi_v + zv * ex / (t_v * (gv - zv))
        return abs(H_v - gv), abs(I_v - kap_v)

    def eval_mh_erf(tau_v, ktil_v, C_v):
        # Exact real arithmetic for t = i*tau, kap = i*ktil, C_h = i*C_v:
        sp_pi = mp.sqrt(mp.pi)
        erf_v = mp.erf(tau_v)
        ex = mp.exp(-tau_v**2)
        D1 = ktil_v - sp_pi * erf_v
        D2 = ex - tau_v * D1
        zv = -C_v * tau_v / D2
        gv = C_v / D1
        gpv = -2 * (D2 / D1)**2
        gppv = 4 * (2 * D2 * ex - D1**2) * (D2**3) * mp.exp(tau_v**2) / (C_v * D1**3)
        u_v = gv / gpv
        H_v = zv - u_v / (1 - mp.mpf("0.5") * u_v * (gppv / gpv))
        return abs(H_v - gv)

    e_erfi1, e_I1 = eval_mh_erfi(mp.mpf("0.35"), mp.mpf("2.5"), mp.mpf("1.7"))
    e_erfi2, e_I2 = eval_mh_erfi(mp.mpc("0.2", "0.3"), mp.mpc("1.8", "-0.4"), mp.mpc("1.2", "0.5"))
    e_erf1 = eval_mh_erf(mp.mpf("0.25"), mp.sqrt(2), mp.sqrt(2))
    e_erf2 = eval_mh_erf(mp.mpf("-0.4"), mp.mpf("3.1"), mp.mpf("2.0"))
    max_mh_err = max(e_erfi1, e_I1, e_erfi2, e_I2, e_erf1, e_erf2)

    ok_13 = (kummer_res1 == 0 and kummer_res2 == 0 and mh_erfi_res == 0 and mh_erf_res == 0
             and s_check == 0 and I_eval == 0 and taylor_match == 0 and max_mh_err < mp.mpf("1e-145"))
    record("1.3", "Meta-Halley Exact Closed-Form erfi/erf Solution, First Integral, & 145-dps Check", ok_13,
           f"Kummer=({kummer_res1},{kummer_res2}), erfi_res={mh_erfi_res}, erf_res={mh_erf_res}, I_res={I_eval}, Taylor_z^6={taylor_match}, 145-dps={mp.nstr(max_mh_err, 4)}")

    # -------------------------------------------------------------------------
    # Check 1.4: Iterated Meta-Newton Orbits & Exact Frechet Linearization DN|_{g_c}
    # -------------------------------------------------------------------------
    def meta_newton_sym(expr):
        return sp.together(sp.cancel(z - expr / sp.diff(expr, z)))

    # Monomial & exponential 1-step linear collapses
    N_mon = sp.simplify(meta_newton_sym(z**alpha) - (alpha - 1) / alpha * z)
    N_mon2 = sp.simplify(meta_newton_sym((alpha - 1) / alpha * z))  # collapses to 0 in step 2!
    N_exp = sp.simplify(meta_newton_sym(sp.exp(alpha * z)) - (z - 1 / alpha))
    N_exp2 = sp.simplify(meta_newton_sym(z - 1 / alpha) - 1 / alpha)  # collapses to constant 1/alpha!

    # Explicit all-d polynomial iterates f_1, f_2, f_3 for f_0(z) = z^d - 1 (symbolic d AND d=2, 3)!
    d_sym = sp.Symbol("d_sym")
    f0_dd = z**d_sym - 1
    f1_dd = meta_newton_sym(f0_dd)
    f2_dd = meta_newton_sym(f1_dd)
    f3_dd = meta_newton_sym(f2_dd)
    alld_f1_ok = (sp.simplify(f1_dd - ((d_sym - 1) * z**d_sym + 1) / (d_sym * z**(d_sym - 1))) == 0)
    alld_f2_ok = (sp.simplify(f2_dd - (-d_sym * z / ((d_sym - 1) * (z**d_sym - 1)))) == 0)
    alld_f3_ok = (sp.simplify(f3_dd - (d_sym * z**(d_sym + 1) / ((d_sym - 1) * z**d_sym + 1))) == 0)

    f0_d2 = z**2 - 1
    f1_d2 = meta_newton_sym(f0_d2)
    f2_d2 = meta_newton_sym(f1_d2)
    f3_d2 = meta_newton_sym(f2_d2)
    d2_f1_ok = (sp.simplify(f1_d2 - (z**2 + 1) / (2 * z)) == 0)
    pole_f2_d2 = (sp.denom(f2_d2).subs(z, 1) == 0 and sp.numer(f2_d2).subs(z, 1) != 0)
    # Zeros of f1_d2 (z = +/- i) become super-attracting fixed points of f2_d2: f2(i) = i, f2'(i) = 0!
    f2_d2_at_i = sp.simplify(f2_d2.subs(z, sp.I) - sp.I)
    f2_d2_p_at_i = sp.simplify(sp.diff(f2_d2, z).subs(z, sp.I))

    f0_d3 = z**3 - 1
    f1_d3 = meta_newton_sym(f0_d3)
    f2_d3 = meta_newton_sym(f1_d3)
    d3_f1_ok = (sp.simplify(f1_d3 - (2 * z**3 + 1) / (3 * z**2)) == 0)
    pole_f2_d3 = (sp.denom(f2_d3).subs(z, 1) == 0 and sp.numer(f2_d3).subs(z, 1) != 0)

    # Exact Frechet linearization DN|_{g_c}[H(W)] = (1 + W)*(H(W) - H'(W))
    # Verify on H_lam(w) = exp(w)*(1 + w)^(-lam) => DN|_{g_c}[H_lam] = lam * H_lam!
    H_lam = sp.exp(w) * (1 + w)**(-lam)
    dz_dw = (1 + w) * sp.exp(w) / c
    H_lam_prime_z = sp.diff(H_lam, w) / dz_dw
    DN_H_lam = sp.simplify((gc_w * H_lam_prime_z - gcp_w * H_lam) / gcp_w**2)
    frechet_eig_res = sp.simplify(DN_H_lam - lam * H_lam)

    # Verify upper-triangular matrix on V_4 = span{e^w, e^w w, ..., e^w w^4}: eigenvalues {0, -1, -2, -3, -4}
    tri_ok = True
    for k in range(5):
        hk = sp.exp(w) * w**k
        hk_pz = sp.diff(hk, w) / dz_dw
        dn_hk = sp.simplify((gc_w * hk_pz - gcp_w * hk) / gcp_w**2)
        expected = -k * sp.exp(w) * w**k - k * sp.exp(w) * w**(k - 1) if k > 0 else 0
        if sp.simplify(dn_hk - expected) != 0:
            tri_ok = False

    # 150-dps numerical check of exact Frechet amplification ratios for lam = 0.5 (stable) & lam = -2 (unstable):
    # Using exact derivative of g_pert(z) = -e^W + eps * e^W * (1 + W)^(-lam), where dW/dz = e^{-W}/(1+W):
    # g_pert'(z) = -1/(1+W) + eps * (1 + W - lam) / (1 + W)^(lam + 2)
    eps_n = mp.mpf("1e-60")
    z0 = mp.mpf("0.1")
    w0 = mp.lambertw(z0)
    gc0 = -mp.exp(w0)
    ratios = {}
    for lam_v in (mp.mpf("0.5"), mp.mpf("-2.0")):
        H0 = mp.exp(w0) * (1 + w0)**(-lam_v)
        g_val = gc0 + eps_n * H0
        gp_val = -mp.mpf(1) / (1 + w0) + eps_n * (1 + w0 - lam_v) / (1 + w0)**(lam_v + 2)
        N_pert = z0 - g_val / gp_val
        ratios[float(lam_v)] = (N_pert - gc0) / (eps_n * H0)

    ratio_err = max(abs(ratios[0.5] - mp.mpf("0.5")), abs(ratios[-2.0] - mp.mpf("-2.0")))

    ok_14 = (N_mon == 0 and N_mon2 == 0 and N_exp == 0 and N_exp2 == 0
             and alld_f1_ok and alld_f2_ok and alld_f3_ok
             and d2_f1_ok and pole_f2_d2 and f2_d2_at_i == 0 and f2_d2_p_at_i == 0
             and d3_f1_ok and pole_f2_d3 and frechet_eig_res == 0 and tri_ok
             and ratio_err < mp.mpf("1e-55"))
    record("1.4", "Iterated Meta-Newton Orbits (All-d z^d-1) & Exact Frechet Spectrum DN|_{g_c}", ok_14,
           f"all-d f1,f2,f3=OK, f2(z^2-1)={f2_d2}, f2(z^3-1)={f2_d3}, eig_res={frechet_eig_res}, tri={tri_ok}, ratio_err={mp.nstr(ratio_err, 4)}")


# =============================================================================
# FRONT 2: Halley s=-2 Mobius/Einstein Law, Schwarzian Curvature Law,
#          and Householder / Schroder -> Lagrange Inversion (W_1 & W_2)
# =============================================================================

def run_front2():
    print("\n=== FRONT 2: Halley s=-2 Schwarzian Law & Householder/Schroder -> Lagrange ===")
    z, e, u, q, a, b, c, d = sp.symbols("z e u q a b c d")

    # -------------------------------------------------------------------------
    # Check 2.1: Exact s=-2 Mobius/Einstein Law, Osculating Mobius Root, & H_f = N_{f/sqrt(f')}
    # -------------------------------------------------------------------------
    f_fn = sp.Function("f")(z)
    fp = sp.diff(f_fn, z)
    fpp = sp.diff(f_fn, z, 2)
    H_f_expr = z - (f_fn / fp) / (1 - sp.Rational(1, 2) * (f_fn / fp) * (fpp / fp))
    # 1) Equivalence H_f = N_{f / sqrt(f')}
    g_hal = f_fn / sp.sqrt(fp)
    N_ghal = z - g_hal / sp.diff(g_hal, z)
    equiv_res = sp.simplify(H_f_expr - N_ghal)

    # 2) Osculating Mobius approximant M_z(w) = f(z) + f'(z)(w-z) / (1 - (f''(z)/(2 f'(z)))*(w-z))
    w_s = sp.Symbol("w_s")
    q_hal = fpp / (2 * fp)
    M_osc = f_fn + fp * (w_s - z) / (1 - q_hal * (w_s - z))
    # Verify M_osc matches f, f', f'' at w_s = z
    m0 = sp.simplify(M_osc.subs(w_s, z) - f_fn)
    m1 = sp.simplify(sp.diff(M_osc, w_s).subs(w_s, z) - fp)
    m2 = sp.simplify(sp.diff(M_osc, w_s, 2).subs(w_s, z) - fpp)
    # Root of M_osc(w_s) = 0 IS Halley iterate H_f(z)!
    w_root = sp.simplify(sp.solve(sp.Eq(M_osc, 0), w_s)[0])
    osc_root_res = sp.simplify(w_root - H_f_expr)

    # 3) Exact 1-step recovery for ANY Mobius transformation M(z) = (a z + b)/(c z + d)
    M_mob = (a * z + b) / (c * z + d)
    Mp = sp.diff(M_mob, z)
    Mpp = sp.diff(M_mob, z, 2)
    H_mob = sp.simplify(z - (M_mob / Mp) / (1 - sp.Rational(1, 2) * (M_mob / Mp) * (Mpp / Mp)))
    mob_1step_res = sp.simplify(H_mob - (-b / a))

    # 4) Exact s=-2 Einstein addition law: Delta_Hal = u / (1 - q*u) = (u/2) oplus_Ein (u/2) wait:
    #    In relativistic s=-2 addition v1 oplus_K v2 = (v1 + v2)/(1 - K v1 v2),
    #    the Mobius translation T_q(u) = u / (1 - q u) satisfies T_{q1} o T_{q2} = T_{q1 + q2} (1-param parabolic subgroup of PSL_2!),
    #    AND at s=-2 curvature K_q = -q/(1-q), the Halley step on u1, u2 is exact projective composition!
    q1, q2 = sp.symbols("q1 q2")
    T_comp = sp.simplify((u / (1 - q2 * u)) / (1 - q1 * (u / (1 - q2 * u))) - u / (1 - (q1 + q2) * u))

    ok_21 = (equiv_res == 0 and m0 == 0 and m1 == 0 and m2 == 0 and osc_root_res == 0
             and mob_1step_res == 0 and T_comp == 0)
    record("2.1", "Halley s=-2 Mobius/Einstein Identity, Osculating Pade [1/1], & 1-Step PSL_2 Exactness", ok_21,
           f"H=N_{{f/sqrt(f')}}:{equiv_res}, osc_root:{osc_root_res}, PSL2_1step:{mob_1step_res}, T_group:{T_comp}")

    # -------------------------------------------------------------------------
    # Check 2.2: Exact Schwarzian Curvature Error Law H_f(z) - r* = -(1/6){f, r*}(z-r*)^3 + O(4)
    # -------------------------------------------------------------------------
    c1, c2, c3, c4, c5 = sp.symbols("c1 c2 c3 c4 c5")
    f_ser = c1 * e + c2 * e**2 + c3 * e**3 + c4 * e**4 + c5 * e**5
    fp_ser = sp.diff(f_ser, e)
    fpp_ser = sp.diff(f_ser, e, 2)
    fppp_ser = sp.diff(f_ser, e, 3)

    # Schwarzian {f, e} = f'''/f' - (3/2)*(f''/f')^2
    S_e = sp.series(fppp_ser / fp_ser - sp.Rational(3, 2) * (fpp_ser / fp_ser)**2, e, 0, 3).removeO()
    S0 = sp.simplify(S_e.subs(e, 0))
    S0p = sp.simplify(sp.diff(S_e, e).subs(e, 0))

    # Newton error series
    N_err = sp.series(e - f_ser / fp_ser, e, 0, 4).removeO()
    N_e2_res = sp.simplify(N_err.coeff(e, 2) - c2 / c1)  # f''/(2 f')

    # Halley error series through e^4! (Pre-truncate u and q to exact order for fast symbolic proof)
    u_ser = sp.series(f_ser / fp_ser, e, 0, 5).removeO()
    q_ser = sp.series(fpp_ser / (2 * fp_ser), e, 0, 4).removeO()
    qu = sp.expand(q_ser * u_ser)
    # 1/(1 - qu) = 1 + qu + qu^2 + qu^3 + O(e^5)
    inv_denom = 1 + qu + qu**2 + qu**3
    H_err = sp.series(e - u_ser * inv_denom, e, 0, 5).removeO()
    H_e1 = sp.simplify(H_err.coeff(e, 1))
    H_e2 = sp.simplify(H_err.coeff(e, 2))
    H_e3 = sp.simplify(H_err.coeff(e, 3))
    H_e4 = sp.simplify(H_err.coeff(e, 4))
    # Verify EXACT coefficient: H_e3 == -(1/6) * {f, r*}!
    H_e3_res = sp.simplify(H_e3 - (-sp.Rational(1, 6) * S0))
    # Verify EXACT 4th-order coefficient in terms of {f, r*}, {f, r*}', and f''/(2 f')!
    # Check H_e4 vs A * (c2/c1)*S0 + B * S0p:
    # From c4 term: S0p = 24*c4/c1 - ... -> let's verify exact formula -(1/12)*S0p + (c2/(2*c1))*S0 or solve!
    A_s, B_s = sp.symbols("A_s B_s")
    sol_4 = sp.solve(sp.Poly(sp.expand(H_e4 - (A_s * (c2 / c1) * S0 + B_s * S0p)), c2, c3, c4).coeffs(), (A_s, B_s))
    H_e4_check = sp.simplify(H_e4 - (sol_4[A_s] * (c2 / c1) * S0 + sol_4[B_s] * S0p))

    # Connection to Paper 28's s=-2 relativistic chart Phi_{-2, q}: Phi'(x) = ((1-q) + q x^2)^(-1/2), Phi(0)=0
    # {Phi_{-2,q}, 0} = K_q = -q/(1-q) => H_{Phi_{-2,q}}(z) = -(1/6)*K_q*z^3 + O(z^5)!
    q_s = sp.Symbol("q_s")
    Phi_p = ((1 - q_s) + q_s * e**2)**(-sp.Rational(1, 2))
    Phi_ser = sp.integrate(sp.series(Phi_p, e, 0, 6).removeO(), e)
    Phi_p_ser = sp.diff(Phi_ser, e)
    Phi_pp_ser = sp.diff(Phi_ser, e, 2)
    K_q = -q_s / (1 - q_s)
    u_phi = sp.series(Phi_ser / Phi_p_ser, e, 0, 6).removeO()
    q_phi = sp.series(Phi_pp_ser / (2 * Phi_p_ser), e, 0, 5).removeO()
    qu_phi = sp.expand(q_phi * u_phi)
    H_phi_ser = sp.series(e - u_phi * (1 + qu_phi + qu_phi**2 + qu_phi**3), e, 0, 6).removeO()
    H_phi_e3_res = sp.simplify(H_phi_ser.coeff(e, 3) - (-sp.Rational(1, 6) * K_q))
    H_phi_e4 = sp.simplify(H_phi_ser.coeff(e, 4))

    # 145-dps mpmath certification of H_{Phi_{-2,q}}(z) / z^3 -> -(1/6)*K_q at q = 1/3 (K_q = -1/2)
    q_num = mp.mpf(1) / mp.mpf(3)
    K_num = -q_num / (1 - q_num)  # -1/2
    # Phi_{-2,q}(x) = (1/sqrt(q))*asinh(sqrt(q/(1-q))*x) for 0 < q < 1
    def phi_s2(xv):
        return mp.asinh(mp.sqrt(q_num / (1 - q_num)) * xv) / mp.sqrt(q_num)
    def phi_s2_p(xv):
        return 1 / mp.sqrt((1 - q_num) + q_num * xv**2)
    def phi_s2_pp(xv):
        return -q_num * xv / ((1 - q_num) + q_num * xv**2)**(mp.mpf("1.5"))
    # Exact symbolic leading term -(1/6) K_q z^3 + O(z^5) -> check at z = 1e-40 (residual O(z^2) ~ 1e-80) and Richardson/exact!
    # Even better: check exact series H_{Phi_{-2,q}}(z) = -(1/6) K_q z^3 + c5_phi z^5 at z = 1e-35:
    c5_phi = sp.simplify(H_phi_ser.coeff(e, 5))
    z_small = mp.mpf("1e-25")
    fv, fpv, fppv = phi_s2(z_small), phi_s2_p(z_small), phi_s2_pp(z_small)
    uv = fv / fpv
    Hv = z_small - uv / (1 - mp.mpf("0.5") * uv * (fppv / fpv))
    c5_num = mp.mpf(str(c5_phi.subs(q_s, sp.Rational(1, 3)).evalf(165)))
    pred_Hv = (-K_num / 6) * z_small**3 + c5_num * z_small**5
    s2_halley_err = abs(Hv - pred_Hv) / abs(z_small**3)

    ok_22 = (N_e2_res == 0 and H_e1 == 0 and H_e2 == 0 and H_e3_res == 0 and H_e4_check == 0
             and H_phi_e3_res == 0 and H_phi_e4 == 0 and s2_halley_err < mp.mpf("1e-95"))
    record("2.2", "Halley Schwarzian Error Law -(1/6){f,r*}(z-r*)^3 & s=-2 Phi_{-2,q} Curvature", ok_22,
           f"H_e3=-1/6*S0:{H_e3_res}, H_e4_coeffs={sol_4}, Phi_s2_c3:{H_phi_e3_res}, c5_Phi={c5_phi}, num_err={mp.nstr(s2_halley_err, 4)}")

    # -------------------------------------------------------------------------
    # Check 2.3: Infinite-Order Schroder & Householder -> Lagrange Inversion (W_1 & W_2, 145 dps)
    # -------------------------------------------------------------------------
    # 1) Symbolic proof through k=6 that Schroder operator ((1/f') d/dz)^{k-1} (1/f')
    #    equals Lagrange-Burmann d^{k-1}/dw^{k-1} ((w-z)/(f(w)-f(z)))^k |_{w=z} identically!
    w_s = sp.Symbol("w_s")
    f_poly = c1 * w_s + c2 * w_s**2 + c3 * w_s**3 + c4 * w_s**4 + c5 * w_s**5
    fp_poly = sp.diff(f_poly, w_s)
    # At z = 0 (without loss of generality by translation, f(0) = 0 -> f_shift = f - f0):
    # Compute ((1/f') d/dw)^{k-1} (1/f') at w=0 vs d^{k-1}/dw^{k-1} (w/f)^k at w=0
    schroder_op = 1 / fp_poly
    lb_match = True
    for k in range(1, 6):
        val_op = sp.simplify(schroder_op.subs(w_s, 0))
        # Lagrange-Burmann term: d^{k-1}/dw^{k-1} (w / f_poly)^k |_{w=0}
        ratio_k = sp.series((w_s / f_poly)**k, w_s, 0, k).removeO()
        val_lb = sp.simplify(sp.factorial(k - 1) * ratio_k.coeff(w_s, k - 1))
        if sp.simplify(val_op - val_lb) != 0:
            lb_match = False
        schroder_op = sp.diff(schroder_op, w_s) / fp_poly

    # 2) Verify Householder H_2 == Newton and H_3 == Halley identically!
    inv_f = 1 / f_fn
    H2 = z + 1 * inv_f / sp.diff(inv_f, z)
    H3 = z + 2 * sp.diff(inv_f, z) / sp.diff(inv_f, z, 2)
    h2_res = sp.simplify(H2 - (z - f_fn / fp))
    h3_res = sp.simplify(H3 - H_f_expr)

    # 3) 145-dps certification on f_1(w) = w*exp(w) - c  =>  S_inf(0) = W_1(c)
    c_test = mp.mpf("0.15")  # strictly inside |c| < e^{-1} = 0.36788
    W1_exact = mp.lambertw(c_test)
    S_W1 = mp.mpf(0)
    k_w1 = 600
    for k in range(1, 601):
        term = ((-mp.mpf(k))**(k - 1) / mp.factorial(k)) * (c_test**k)
        S_W1 += term
        if abs(term) < mp.mpf("1e-160"):
            k_w1 = k
            break
    err_W1 = abs(S_W1 - W1_exact)

    # 4) 145-dps certification on f_2(w) = w*exp(w*exp(w)) - c  =>  S_inf(0) = W_2(c)
    #    Using exact Lagrange-Burmann coefficients a_k = (1/k!)*[w^{k-1}] exp(-k * w * exp(w))
    c2_test = mp.mpf("0.12")  # strictly inside R_2 = 0.449544...
    w2_exact = c2_test
    for _ in range(15):
        ew = mp.exp(w2_exact)
        ewew = mp.exp(w2_exact * ew)
        fv = w2_exact * ewew - c2_test
        fpv = ewew * (1 + w2_exact * (1 + w2_exact) * ew)
        w2_exact -= fv / fpv
    res_w2_eq = abs(w2_exact * mp.exp(w2_exact * mp.exp(w2_exact)) - c2_test)

    S_W2 = mp.mpf(0)
    fact_cache = [mp.mpf(1)]
    k_w2 = 400
    for k in range(1, 401):
        fact_cache.append(fact_cache[-1] * k)
        m = k - 1
        if m == 0:
            coeff = mp.mpf(1)
        else:
            coeff = mp.mpf(0)
            for j in range(1, m + 1):
                coeff += ((-mp.mpf(k))**j) * (mp.mpf(j)**(m - j)) / (fact_cache[j] * fact_cache[m - j])
        term = (c2_test**k / k) * coeff
        S_W2 += term
        if abs(term) < mp.mpf("1e-160") and k > 20:
            k_w2 = k
            break
    err_W2 = abs(S_W2 - w2_exact)

    # Also certify Householder H_m(0) for f_1(w) = w*e^w - c_test at m = 2, 3, ..., 10 via Taylor of 1/f_1(w)!
    # Taylor of 1/(w e^w - c) = -1/c * 1/(1 - (w e^w)/c):
    # Compute Taylor coeffs b_n of 1/f_1(w) at w=0 up to n=40; then H_m(0) = (m-1)*(b_{m-2}/b_{m-1}) / (m-1) = b_{m-2}/b_{m-1}!
    # Wait: (1/f)^{(n)}(0) = n! b_n, so (m-1) * (1/f)^{(m-2)} / (1/f)^{(m-1)} = (m-1)*(m-2)! b_{m-2} / ((m-1)! b_{m-1}) = b_{m-2}/b_{m-1}!
    #Wait: check sign! H_m(z) = z + (m-1) (1/f)^{(m-2)} / (1/f)^{(m-1)} => for f(w) = w - r, 1/f = -1/r * sum (w/r)^n => b_{m-2}/b_{m-1} = +r!
    # So H_m(0) = b_{m-2}/b_{m-1} -> r* = W_1(c_test)!
    N_hh = 60
    a_f = [-c_test] + [mp.mpf(1) / fact_cache[n - 1] for n in range(1, N_hh + 1)]
    b_inv = [mp.mpf(0)] * (N_hh + 1)
    b_inv[0] = 1 / a_f[0]
    for n in range(1, N_hh + 1):
        s_acc = mp.mpf(0)
        for j in range(1, n + 1):
            s_acc += a_f[j] * b_inv[n - j]
        b_inv[n] = -s_acc / a_f[0]
    H_60_W1 = b_inv[N_hh - 1] / b_inv[N_hh]
    err_H60 = abs(H_60_W1 - W1_exact)

    ok_23 = (lb_match and h2_res == 0 and h3_res == 0
             and err_W1 < mp.mpf("1e-150") and err_W2 < mp.mpf("1e-150")
             and res_w2_eq < mp.mpf("1e-155") and err_H60 < mp.mpf("1e-55"))
    record("2.3", "Infinite-Order Schroder/Householder -> Lagrange Inversion (W_1 & W_2, 150 dps)", ok_23,
           f"LB_match={lb_match}, H2=N:{h2_res}, H3=Hal:{h3_res}, W1_err({k_w1}t)={mp.nstr(err_W1,4)}, W2_err({k_w2}t)={mp.nstr(err_W2,4)}, H60_err={mp.nstr(err_H60,4)}")


# =============================================================================
# FRONT 3: Universal Commutative-Algebra Jacobian Collapse J_F(x) = rho(f'(x))
#          (Eisenstein, Klein Cubic K_7, Penrose Q(zeta_5), R_6/R_10)
#          + Sharp Quaternionic [NULL] Obstruction & Slice-Regular Rescue
# =============================================================================

def poly_alg_ops(min_poly_coeffs):
    """
    Generic exact algebra arithmetic for A = K[t] / (min_poly(t)),
    where min_poly(t) = t^d + c_{d-1} t^{d-1} + ... + c_0 (monic, coeffs = [c0, ..., c_{d-1}, 1]).
    Elements are tuples/lists of length d.
    """
    d = len(min_poly_coeffs) - 1
    assert min_poly_coeffs[-1] == 1

    def mul(a, b):
        prod = [sp.Integer(0)] * (2 * d - 1)
        for i in range(d):
            for j in range(d):
                prod[i + j] += a[i] * b[j]
        # Reduce mod min_poly
        for k in range(2 * d - 2, d - 1, -1):
            c_k = prod[k]
            if c_k != 0:
                for j in range(d):
                    prod[k - d + j] -= c_k * min_poly_coeffs[j]
        return [sp.expand(prod[i]) for i in range(d)]

    def add(a, b):
        return [a[i] + b[i] for i in range(d)]

    def sub(a, b):
        return [a[i] - b[i] for i in range(d)]

    def scale(s, a):
        return [s * a[i] for i in range(d)]

    def pow_a(a, n):
        res = [sp.Integer(1)] + [sp.Integer(0)] * (d - 1)
        base = list(a)
        while n > 0:
            if n & 1:
                res = mul(res, base)
            base = mul(base, base)
            n >>= 1
        return res

    def reg_matrix(a):
        # Column j is a * e_j
        cols = []
        for j in range(d):
            ej = [sp.Integer(1) if i == j else sp.Integer(0) for i in range(d)]
            cols.append(mul(a, ej))
        return sp.Matrix([[cols[j][i] for j in range(d)] for i in range(d)])

    def eval_poly(poly_coeffs, x):
        # poly_coeffs = [c0, c1, ..., cN] where each c_k is an algebra element
        res = [sp.Integer(0)] * d
        for k, ck in enumerate(poly_coeffs):
            res = add(res, mul(ck, pow_a(x, k)))
        return res

    def eval_deriv(poly_coeffs, x):
        res = [sp.Integer(0)] * d
        for k in range(1, len(poly_coeffs)):
            res = add(res, scale(sp.Integer(k), mul(poly_coeffs[k], pow_a(x, k - 1))))
        return res

    return d, add, sub, mul, pow_a, reg_matrix, eval_poly, eval_deriv


def run_front3():
    print("\n=== FRONT 3: Commutative-Algebra Jacobian Collapse & Quaternionic [NULL] ===")

    # -------------------------------------------------------------------------
    # Check 3.1: 2D Eisenstein Q(omega) (w^2 + w + 1 = 0) + 3-Basin Symmetry of z^3 - 1
    # -------------------------------------------------------------------------
    d, add, sub, mul, pow_a, rho, ev_p, ev_dp = poly_alg_ops([1, 1, 1])
    x0, x1 = sp.symbols("x0 x1")
    x_vec = [x0, x1]
    # Generic cubic with Eisenstein coefficients: f(X) = X^3 + (1 + w) X - (2 - w)
    f_eis = [[sp.Integer(-2), sp.Integer(1)], [sp.Integer(1), sp.Integer(1)],
             [sp.Integer(0), sp.Integer(0)], [sp.Integer(1), sp.Integer(0)]]
    F_eis = sp.Matrix(ev_p(f_eis, x_vec))
    J_eis = F_eis.jacobian([x0, x1])
    rho_fp_eis = rho(ev_dp(f_eis, x_vec))
    jac_diff_eis = sp.simplify(J_eis - rho_fp_eis)

    # Certify exact Z/3Z rotational equivariance N_f(w*z) = w*N_f(z) & S_3 conjugacy for z^3 - 1!
    w_elt = [sp.Integer(0), sp.Integer(1)]
    f_z3 = [[sp.Integer(-1), sp.Integer(0)], [sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0)], [sp.Integer(1), sp.Integer(0)]]
    # Scalar division in Q(omega): (a + b w)^{-1} = ((a - b) - b w) / (a^2 - a b + b^2)
    def inv_eis(a):
        N = a[0]**2 - a[0] * a[1] + a[1]**2
        return [(a[0] - a[1]) / N, -a[1] / N]
    def N_eis_z3(xv):
        fv = ev_p(f_z3, xv)
        fpv = ev_dp(f_z3, xv)
        return [sp.simplify(v) for v in sub(xv, mul(fv, inv_eis(fpv)))]
    sym_rot_z3 = [sp.simplify(a - b) for a, b in zip(N_eis_z3(mul(w_elt, x_vec)), mul(w_elt, N_eis_z3(x_vec)))]
    # 145-dps convergence check on z^3 - 1 comparing scalar Q(w) division vs 2x2 J_F^{-1} F!
    w_mp = mp.mpc("-0.5", mp.sqrt(3) / 2)
    z_a = [mp.mpf("0.7"), mp.mpf("1.3")]  # represents 0.7 + 1.3*w
    z_m = list(z_a)
    max_step_diff_eis = mp.mpf(0)
    for _ in range(12):
        # Scalar Q(w) step
        a0, a1 = z_a
        # z^3 - 1 in Q(w)
        z2 = [a0 * a0 - a1 * a1, 2 * a0 * a1 - a1 * a1]
        z3 = [z2[0] * a0 - z2[1] * a1, z2[0] * a1 + z2[1] * a0 - z2[1] * a1]
        fv = [z3[0] - 1, z3[1]]
        fpv = [3 * z2[0], 3 * z2[1]]
        Nfp = fpv[0]**2 - fpv[0] * fpv[1] + fpv[1]**2
        inv_fp = [(fpv[0] - fpv[1]) / Nfp, -fpv[1] / Nfp]
        step_a = [fv[0] * inv_fp[0] - fv[1] * inv_fp[1],
                  fv[0] * inv_fp[1] + fv[1] * inv_fp[0] - fv[1] * inv_fp[1]]
        z_a = [a0 - step_a[0], a1 - step_a[1]]

        # 2x2 Matrix Jacobian step J_F^{-1} F
        b0, b1 = z_m
        # J_F = rho(3 z^2) = [[3 z2[0], -3 z2[1]], [3 z2[1], 3 z2[0] - 3 z2[1]]]
        z2m = [b0 * b0 - b1 * b1, 2 * b0 * b1 - b1 * b1]
        z3m = [z2m[0] * b0 - z2m[1] * b1, z2m[0] * b1 + z2m[1] * b0 - z2m[1] * b1]
        Jm = mp.matrix([[3 * z2m[0], -3 * z2m[1]], [3 * z2m[1], 3 * z2m[0] - 3 * z2m[1]]])
        Fm = mp.matrix([z3m[0] - 1, z3m[1]])
        step_m = mp.lu_solve(Jm, Fm)
        z_m = [b0 - step_m[0], b1 - step_m[1]]
        max_step_diff_eis = max(max_step_diff_eis, abs(z_a[0] - z_m[0]), abs(z_a[1] - z_m[1]))

    root_eis_c = z_a[0] + z_a[1] * w_mp
    res_eis_145 = abs(root_eis_c**3 - 1)

    ok_31 = (jac_diff_eis == sp.zeros(2, 2) and sym_rot_z3 == [0, 0]
             and max_step_diff_eis < mp.mpf("1e-155") and res_eis_145 < mp.mpf("1e-155"))
    record("3.1", "2D Eisenstein Q(omega) Jacobian Collapse & 3-Basin Symmetry", ok_31,
           f"J-rho=0, Z/3Z_rot={sym_rot_z3}, step_diff={mp.nstr(max_step_diff_eis,4)}, root_res={mp.nstr(res_eis_145,4)}")

    # -------------------------------------------------------------------------
    # Check 3.2: 3D Klein Cubic K_7 = Q(eta) (eta^3 + eta^2 - 2*eta - 1 = 0)
    # -------------------------------------------------------------------------
    d3, add3, sub3, mul3, pow3, rho3, ev3, evd3 = poly_alg_ops([-1, -2, 1, 1])
    y0, y1, y2 = sp.symbols("y0 y1 y2")
    y_vec = [y0, y1, y2]
    # Generic cubic in K_7[X]: f(X) = X^3 + (-1 + eta) X - (2 + eta^2)
    f_k7 = [[sp.Integer(-2), sp.Integer(0), sp.Integer(-1)],
            [sp.Integer(-1), sp.Integer(1), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(1), sp.Integer(0), sp.Integer(0)]]
    F_k7 = sp.Matrix(ev3(f_k7, y_vec))
    J_k7 = F_k7.jacobian([y0, y1, y2])
    rho_fp_k7 = rho3(evd3(f_k7, y_vec))
    jac_diff_k7 = sp.simplify(J_k7 - rho_fp_k7)

    # Exact rational 1-step comparison at x = 1 + eta - eta^2:
    # Scalar division in K_7 via adjugate / norm vs 3x3 J_F^{-1} F!
    x_rat = [sp.Rational(1), sp.Rational(1), sp.Rational(-1)]
    F_rat = sp.Matrix(ev3(f_k7, x_rat))
    J_rat = J_k7.subs({y0: x_rat[0], y1: x_rat[1], y2: x_rat[2]})
    step_mat_k7 = J_rat.LUsolve(F_rat)
    # Scalar inverse of fp_rat in K_7 via Cayley-Hamilton / extended Euclidean polynomial gcd over Q!
    fp_rat = evd3(f_k7, x_rat)
    t_s = sp.Symbol("t_s")
    minp_k7 = sp.Poly(t_s**3 + t_s**2 - 2 * t_s - 1, t_s, domain="QQ")
    fp_poly_k7 = sp.Poly(fp_rat[0] + fp_rat[1] * t_s + fp_rat[2] * t_s**2, t_s, domain="QQ")
    inv_poly_k7 = sp.invert(fp_poly_k7, minp_k7)
    inv_k7 = [inv_poly_k7.nth(j) for j in range(3)]
    step_scalar_k7 = sp.Matrix(mul3(ev3(f_k7, x_rat), inv_k7))
    rat_diff_k7 = sp.simplify(step_mat_k7 - step_scalar_k7)

    # 145-dps convergence in K_7 via scalar multiplication/division vs 3x3 matrix solve!
    # Also verify simultaneous convergence across ALL 3 real Galois embeddings eta_k = 2*cos(2*pi*k/7) (k=1,2,3)!
    def k7_mul_mp(a, b):
        # eta^3 = 1 + 2*eta - eta^2, eta^4 = -1 - eta + 3*eta^2
        p0 = a[0] * b[0]
        p1 = a[0] * b[1] + a[1] * b[0]
        p2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
        p3 = a[1] * b[2] + a[2] * b[1]
        p4 = a[2] * b[2]
        # reduce p4*eta^4 + p3*eta^3
        return [p0 + p3 - p4, p1 + 2 * p3 - p4, p2 - p3 + 3 * p4]

    def k7_rho_mp(a):
        e0 = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]
        e1 = [mp.mpf(0), mp.mpf(1), mp.mpf(0)]
        e2 = [mp.mpf(0), mp.mpf(0), mp.mpf(1)]
        c0, c1, c2 = k7_mul_mp(a, e0), k7_mul_mp(a, e1), k7_mul_mp(a, e2)
        return mp.matrix([[c0[i], c1[i], c2[i]] for i in range(3)])

    # Scalar inverse in K_7 via exact norm/conjugate formula: a^{-1} = sigma(a)*sigma^2(a) / N(a)!
    # In K_7, the Galois automorphism sigma(eta) = eta^2 - 2 (check: (2cos(2pi/7))^2 - 2 = 2cos(4pi/7)!)
    # Check sigma(eta^2) = (eta^2 - 2)^2 = eta^4 - 4 eta^2 + 4 = (-1 - eta + 3 eta^2) - 4 eta^2 + 4 = 3 - eta - eta^2!
    def k7_sigma_mp(a):
        return [a[0] - 2 * a[1] + 3 * a[2], -a[2], a[1] - a[2]]

    def k7_inv_mp(a):
        s1 = k7_sigma_mp(a)
        s2 = k7_sigma_mp(s1)
        adj = k7_mul_mp(s1, s2)
        norm_vec = k7_mul_mp(a, adj)  # scalar in Q: norm_vec[1] == norm_vec[2] == 0!
        N_a = norm_vec[0]
        return [adj[0] / N_a, adj[1] / N_a, adj[2] / N_a], max(abs(norm_vec[1]), abs(norm_vec[2]))

    xk = [mp.mpf("2.5"), mp.mpf("0.1"), mp.mpf("-0.05")]
    xm = list(xk)
    max_diff_k7 = mp.mpf(0)
    max_norm_err_k7 = mp.mpf(0)
    for _ in range(14):
        # f(x) = x^3 + (-1 + eta) x - (2 + eta^2)
        x2 = k7_mul_mp(xk, xk)
        x3 = k7_mul_mp(x2, xk)
        lin = k7_mul_mp([mp.mpf(-1), mp.mpf(1), mp.mpf(0)], xk)
        fv = [x3[0] + lin[0] - 2, x3[1] + lin[1], x3[2] + lin[2] - 1]
        fpv = [3 * x2[0] - 1, 3 * x2[1] + 1, 3 * x2[2]]
        inv_fp, nerr = k7_inv_mp(fpv)
        max_norm_err_k7 = max(max_norm_err_k7, nerr)
        step_s = k7_mul_mp(fv, inv_fp)
        xk = [xk[i] - step_s[i] for i in range(3)]

        # 3x3 matrix Newton
        x2m = k7_mul_mp(xm, xm)
        x3m = k7_mul_mp(x2m, xm)
        linm = k7_mul_mp([mp.mpf(-1), mp.mpf(1), mp.mpf(0)], xm)
        Fm = mp.matrix([x3m[0] + linm[0] - 2, x3m[1] + linm[1], x3m[2] + linm[2] - 1])
        Jm = k7_rho_mp([3 * x2m[0] - 1, 3 * x2m[1] + 1, 3 * x2m[2]])
        step_m = mp.lu_solve(Jm, Fm)
        xm = [xm[i] - step_m[i] for i in range(3)]
        max_diff_k7 = max(max_diff_k7, max(abs(xk[i] - xm[i]) for i in range(3)))

    # Verify root in ALL 3 Galois embeddings eta_j = 2 cos(2 pi j / 7), j=1,2,3!
    gal_res_k7 = mp.mpf(0)
    for j in (1, 2, 3):
        etaj = 2 * mp.cos(2 * mp.pi * j / 7)
        rj = xk[0] + xk[1] * etaj + xk[2] * etaj**2
        gal_res_k7 = max(gal_res_k7, abs(rj**3 + (-1 + etaj) * rj - (2 + etaj**2)))

    ok_32 = (jac_diff_k7 == sp.zeros(3, 3) and rat_diff_k7 == sp.zeros(3, 1)
             and max_norm_err_k7 < mp.mpf("1e-155") and max_diff_k7 < mp.mpf("1e-155")
             and gal_res_k7 < mp.mpf("1e-155"))
    record("3.2", "3D Klein Cubic K_7 = Q(eta) Jacobian Collapse (Galois Norm Division, 150 dps)", ok_32,
           f"J-rho=0, rat_diff=0, step_diff={mp.nstr(max_diff_k7,4)}, 3-Galois_res={mp.nstr(gal_res_k7,4)}")

    # -------------------------------------------------------------------------
    # Check 3.3: 4D Penrose Cyclotomic Q(zeta_5) (z^4 + z^3 + z^2 + z + 1 = 0) + 5-Basin Symmetry
    # -------------------------------------------------------------------------
    d4, add4, sub4, mul4, pow4, rho4, ev4, evd4 = poly_alg_ops([1, 1, 1, 1, 1])
    u0, u1, u2, u3 = sp.symbols("u0 u1 u2 u3")
    u_vec = [u0, u1, u2, u3]
    # Generic polynomial f(X) = X^3 + (1 + zeta_5) X - (1 + zeta_5^2) AND z^5 - 1
    f_p5 = [[sp.Integer(-1), sp.Integer(0), sp.Integer(-1), sp.Integer(0)],
            [sp.Integer(1), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]]
    F_p5 = sp.Matrix(ev4(f_p5, u_vec))
    J_p5 = F_p5.jacobian([u0, u1, u2, u3])
    rho_fp_p5 = rho4(evd4(f_p5, u_vec))
    jac_diff_p5 = sp.simplify(J_p5 - rho_fp_p5)

    # Exact rational 1-step comparison for z^5 - 1 in Q(zeta_5)
    f_z5 = [[sp.Integer(-1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]] + \
           [[sp.Integer(0)] * 4 for _ in range(4)] + \
           [[sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]]
    x4_rat = [sp.Rational(2), sp.Rational(1), sp.Rational(-1), sp.Rational(1)]
    F4_rat = sp.Matrix(ev4(f_z5, x4_rat))
    J4_rat = rho4(evd4(f_z5, x4_rat))
    # Verify symbolic Jacobian of z^5 - 1 equals rho(5 z^4) at x4_rat (and generally via fast check)
    F_z5_sym = sp.Matrix(ev4(f_z5, u_vec))
    jac_z5_diff = sp.simplify(F_z5_sym.jacobian([u0, u1, u2, u3]) - rho4(evd4(f_z5, u_vec)))
    # Scalar inverse via cyclotomic Galois conjugates sigma_2, sigma_3, sigma_4!
    t_s = sp.Symbol("t_s")
    minp_z5 = sp.Poly(t_s**4 + t_s**3 + t_s**2 + t_s + 1, t_s, domain="QQ")
    fp4_rat = evd4(f_z5, x4_rat)
    inv_z5_poly = sp.invert(sp.Poly(sum(fp4_rat[i] * t_s**i for i in range(4)), t_s, domain="QQ"), minp_z5)
    inv_z5_rat = [inv_z5_poly.nth(i) for i in range(4)]
    step_mat_z5 = J4_rat.LUsolve(F4_rat)
    step_scal_z5 = sp.Matrix(mul4(ev4(f_z5, x4_rat), inv_z5_rat))
    rat_diff_z5 = sp.simplify(step_mat_z5 - step_scal_z5)

    # 145-dps convergence on z^5 - 1 in Q(zeta_5) using Galois norm division vs 4x4 LU solve + Z/5Z symmetry!
    def z5_mul_mp(a, b):
        p = [mp.mpf(0)] * 7
        for i in range(4):
            for j in range(4):
                p[i + j] += a[i] * b[j]
        # zeta^4 = -1 - zeta - zeta^2 - zeta^3; zeta^5 = 1; zeta^6 = zeta
        return [p[0] - p[4] + p[5],
                p[1] - p[4] + p[6],
                p[2] - p[4],
                p[3] - p[4]]

    def z5_galois_mp(a, k):
        # sigma_k(zeta) = zeta^k for k in {1,2,3,4}
        res = [mp.mpf(0)] * 4
        for i in range(4):
            r = (i * k) % 5
            if r < 4:
                res[r] += a[i]
            else:
                for j in range(4):
                    res[j] -= a[i]
        return res

    def z5_inv_mp(a):
        s2 = z5_galois_mp(a, 2)
        s3 = z5_galois_mp(a, 3)
        s4 = z5_galois_mp(a, 4)
        adj = z5_mul_mp(z5_mul_mp(s2, s3), s4)
        nv = z5_mul_mp(a, adj)
        N_a = nv[0]
        return [adj[i] / N_a for i in range(4)], max(abs(nv[1]), abs(nv[2]), abs(nv[3]))

    def z5_rho_mp(a):
        cols = []
        for j in range(4):
            ej = [mp.mpf(1) if i == j else mp.mpf(0) for i in range(4)]
            cols.append(z5_mul_mp(a, ej))
        return mp.matrix([[cols[j][i] for j in range(4)] for i in range(4)])

    xp = [mp.mpf("0.05"), mp.mpf("1.08"), mp.mpf("-0.03"), mp.mpf("0.02")]  # converges to exact Penrose root zeta_5 = (0,1,0,0)!
    xm4 = list(xp)
    max_diff_z5 = mp.mpf(0)
    for _ in range(14):
        x2 = z5_mul_mp(xp, xp)
        x4 = z5_mul_mp(x2, x2)
        x5 = z5_mul_mp(x4, xp)
        fv = [x5[0] - 1, x5[1], x5[2], x5[3]]
        fpv = [5 * x4[i] for i in range(4)]
        inv_fp, _ = z5_inv_mp(fpv)
        st_s = z5_mul_mp(fv, inv_fp)
        xp = [xp[i] - st_s[i] for i in range(4)]

        x2m = z5_mul_mp(xm4, xm4)
        x4m = z5_mul_mp(x2m, x2m)
        x5m = z5_mul_mp(x4m, xm4)
        Fm = mp.matrix([x5m[0] - 1, x5m[1], x5m[2], x5m[3]])
        Jm = z5_rho_mp([5 * x4m[i] for i in range(4)])
        st_m = mp.lu_solve(Jm, Fm)
        xm4 = [xm4[i] - st_m[i] for i in range(4)]
        max_diff_z5 = max(max_diff_z5, max(abs(xp[i] - xm4[i]) for i in range(4)))

    # Verify root in ALL 4 primitive embeddings zeta_5^k (k=1..4) AND exact Z/5Z rotational symmetry!
    z5_emb_res = mp.mpf(0)
    for k in (1, 2, 3, 4):
        zk = mp.exp(2j * mp.pi * k / 5)
        rk = sum(xp[i] * zk**i for i in range(4))
        z5_emb_res = max(z5_emb_res, abs(rk**5 - 1))

    # Z/5Z rotational equivariance on C: N_{z^5-1}(zeta_5 z) = zeta_5 N_{z^5-1}(z)
    z_c = mp.mpc("0.4", "0.9")
    zeta1 = mp.exp(2j * mp.pi / 5)
    N_c = lambda z_v: z_v - (z_v**5 - 1) / (5 * z_v**4)
    rot5_err = abs(N_c(zeta1 * z_c) - zeta1 * N_c(z_c))

    ok_33 = (jac_diff_p5 == sp.zeros(4, 4) and jac_z5_diff == sp.zeros(4, 4)
             and rat_diff_z5 == sp.zeros(4, 1) and max_diff_z5 < mp.mpf("1e-155")
             and z5_emb_res < mp.mpf("1e-155") and rot5_err < mp.mpf("1e-160"))
    record("3.3", "4D Penrose Cyclotomic Q(zeta_5) Jacobian Collapse & 5-Basin Symmetry", ok_33,
           f"J-rho=0, rat_diff=0, step_diff={mp.nstr(max_diff_z5,4)}, 4-emb_res={mp.nstr(z5_emb_res,4)}, rot5={mp.nstr(rot5_err,4)}")

    # -------------------------------------------------------------------------
    # Check 3.4: Composite Adic Rings R_6 = Z_2 x Z_3 & R_10 = Z_2 x Z_5
    # -------------------------------------------------------------------------
    # In R_6 = Z_2 x Z_3 with CRT idempotent basis (e_2, e_3), multiplication is componentwise
    # so rho(f'(x)) = diag(f'(x_2), f'(x_3)) == J_F(x_2, x_3) identically!
    # Certify scalar Newton in Z/6^{32}Z and Z/10^{32}Z matches componentwise Z_p1 x Z_p2 Newton!
    # Polynomial f(x) = x^2 - 25 (Wait: 25 = 1 mod 8, 1 mod 3 => sqrt(25) = +/-5; use non-square: f(x) = x^2 - 73!
    # Check 73: 73 = 1 mod 8 (square in Z_2!), 73 = 1 mod 3 (square in Z_3!), 73 = 3 mod 5 (not sq in Z_5).
    # For BOTH R_6 and R_10, use f(x) = x^2 - 49? No, non-trivial irrational: 1 + 120 = 121=11^2, 1 + 240 = 241!
    # 241 = 1 mod 8 (sq in Z_2), 241 = 1 mod 3 (sq in Z_3), 241 = 1 mod 5 (sq in Z_5), and 241 is prime (not sq in Q)!
    #Wait: for x^2 - 241, f'(x) = 2x is even mod 2 (v_2(f') = 1)! Even better: use f(x) = x^3 + x - 30!
    #Wait: f(x) = x^3 + x - 30: at x=0, f(0)=-30 = 0 mod 2,3,5 AND f'(0)=1 = 1 mod 2,3,5!
    # Check! f(0) = -30 = -2*3*5 (divisible by 6 and 10!), f'(0) = 1 (UNIT in BOTH R_6 and R_10!!)!
    # Let's check exact Hensel-Newton mod 6^{32} AND mod 10^{32} directly in Z/n^{32}Z vs CRT (Z/p1^{32} x Z/p2^{32})!
    def composite_newton_cert(n, p1, p2, k_pow):
        M = n**k_pow
        M1, M2 = p1**k_pow, p2**k_pow
        # Direct scalar Newton in Z/M Z for f(x) = x^3 + x - 30 starting at x0 = 0
        x_R = 0
        x_p1, x_p2 = 0, 0
        for _ in range(6):  # 2^6 = 64 >= 32
            fx = (pow(x_R, 3, M) + x_R - 30) % M
            fpx = (3 * pow(x_R, 2, M) + 1) % M
            x_R = (x_R - fx * pow(fpx, -1, M)) % M

            fx1 = (pow(x_p1, 3, M1) + x_p1 - 30) % M1
            fpx1 = (3 * pow(x_p1, 2, M1) + 1) % M1
            x_p1 = (x_p1 - fx1 * pow(fpx1, -1, M1)) % M1

            fx2 = (pow(x_p2, 3, M2) + x_p2 - 30) % M2
            fpx2 = (3 * pow(x_p2, 2, M2) + 1) % M2
            x_p2 = (x_p2 - fx2 * pow(fpx2, -1, M2)) % M2

        res_R = (pow(x_R, 3, M) + x_R - 30) % M
        crt_ok = (x_R % M1 == x_p1 and x_R % M2 == x_p2 and res_R == 0)
        return crt_ok, x_R % (n**4)

    ok_r6, r6_mod4 = composite_newton_cert(6, 2, 3, 32)
    ok_r10, r10_mod4 = composite_newton_cert(10, 2, 5, 32)
    ok_34 = ok_r6 and ok_r10
    record("3.4", "Composite Adic Rings R_6 & R_10 Diagonal Jacobian Collapse (mod 6^32 & 10^32)", ok_34,
           f"f(x)=x^3+x-30: R_6 mod 6^4={r6_mod4}, R_10 mod 10^4={r10_mod4}, CRT exact=True")

    # -------------------------------------------------------------------------
    # Check 3.5: Sharp Quaternionic [NULL] Obstruction & Slice-Regular Rescue (H)
    # -------------------------------------------------------------------------
    q0, q1, q2, q3 = sp.symbols("q0 q1 q2 q3", real=True)
    h0, h1, h2, h3 = sp.symbols("h0 h1 h2 h3", real=True)

    def qmul(a, b):
        return [
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ]

    q_sym = [q0, q1, q2, q3]
    h_sym = [h0, h1, h2, h3]
    # f(q) = q^2 - c
    F_q = sp.Matrix(qmul(q_sym, q_sym))
    J_q = F_q.jacobian(q_sym)
    # Exact Frechet Df_q(h) = q*h + h*q
    Df_qh = sp.Matrix([a + b for a, b in zip(qmul(q_sym, h_sym), qmul(h_sym, q_sym))])
    J_from_Df = Df_qh.jacobian(h_sym)
    df_eq_jac = (sp.simplify(J_q - J_from_Df) == sp.zeros(4, 4))

    # Left regular matrix rho_L(2 q)
    rhoL_2q = sp.Matrix([qmul([2*v for v in q_sym], [1 if i == j else 0 for i in range(4)]) for j in range(4)]).T
    det_J_q = sp.factor(J_q.det())
    det_rhoL_2q = sp.factor(rhoL_2q.det())
    norm2 = q0**2 + q1**2 + q2**2 + q3**2
    det_J_ok = (sp.simplify(det_J_q - 16 * q0**2 * norm2) == 0)
    det_rhoL_ok = (sp.simplify(det_rhoL_2q - 16 * norm2**2) == 0)

    # Evaluate at q = i = (0, 1, 0, 0) and h = j = (0, 0, 1, 0):
    i_sub = {q0: 0, q1: 1, q2: 0, q3: 0}
    J_at_i = J_q.subs(i_sub)
    rhoL_at_i = rhoL_2q.subs(i_sub)
    Df_i_j = [a + b for a, b in zip(qmul([0, 1, 0, 0], [0, 0, 1, 0]), qmul([0, 0, 1, 0], [0, 1, 0, 0]))]
    naive_2ij = qmul([0, 2, 0, 0], [0, 0, 1, 0])  # = (0, 0, 0, 2) = 2k!
    null_H_ok = (J_at_i.rank() == 2 and J_at_i.det() == 0
                 and rhoL_at_i.rank() == 4 and rhoL_at_i.det() == 16
                 and Df_i_j == [0, 0, 0, 0] and naive_2ij == [0, 0, 0, 2])

    # Non-slice failure for f(q) = q^2 - j at q_0 = 1 + i (invertible J_F!):
    # Exact 4D Newton step != naive scalar q - (2q)^{-1}*(q^2 - j)
    q_ns = [sp.Integer(1), sp.Integer(1), sp.Integer(0), sp.Integer(0)]
    c_j = [sp.Integer(0), sp.Integer(0), sp.Integer(1), sp.Integer(0)]
    F_ns = sp.Matrix([a - b for a, b in zip(qmul(q_ns, q_ns), c_j)])
    J_ns = J_q.subs({q0: 1, q1: 1, q2: 0, q3: 0})
    step_4d_ns = J_ns.LUsolve(F_ns)
    # Naive (2q)^{-1} * (q^2 - j): (2+2i)^{-1} = (1-i)/4
    step_naive_ns = sp.Matrix(qmul([sp.Rational(1, 4), sp.Rational(-1, 4), 0, 0], list(F_ns)))
    non_slice_diff = (step_4d_ns != step_naive_ns)

    # Slice-Regular Rescue: f(q) = q^2 + 1 and f(q) = q^3 - 2q + 5 (real coeffs!) restricted to slice C_I
    # with I = (i + 2j + 2k)/3 (I^2 = -1), certified to 150 dps!
    I_vec = [mp.mpf(0), mp.mpf(1)/3, mp.mpf(2)/3, mp.mpf(2)/3]
    def qmul_mp(a, b):
        return [
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ]
    def qinv_mp(a):
        n2 = sum(v*v for v in a)
        return [a[0]/n2, -a[1]/n2, -a[2]/n2, -a[3]/n2]
    # Test 1: f(q) = q^2 + 1 starting at q0 = 0.5 + 1.4*I (converges quadratically to I even though rank J_F(I) = 2!)
    qs = [mp.mpf("0.5")] + [mp.mpf("1.4") * v for v in I_vec[1:]]
    for _ in range(12):
        q2v = qmul_mp(qs, qs)
        fv = [q2v[0] + 1, q2v[1], q2v[2], q2v[3]]
        fpv = [2 * v for v in qs]
        st = qmul_mp(qinv_mp(fpv), fv)
        qs = [qs[k] - st[k] for k in range(4)]
    err_slice_sq = max(abs(qs[k] - I_vec[k]) for k in range(4))

    # Test 2: f(q) = q^3 - 2q + 5 on C_I starting at 0.8 + 1.5*I -> converges quadratically to non-real root in C_I!
    qc = [mp.mpf("0.8"), mp.mpf("1.5")/3, mp.mpf("3.0")/3, mp.mpf("3.0")/3]
    errs_qc = []
    for _ in range(12):
        q2v = qmul_mp(qc, qc)
        q3v = qmul_mp(q2v, qc)
        fv = [q3v[0] - 2*qc[0] + 5, q3v[1] - 2*qc[1], q3v[2] - 2*qc[2], q3v[3] - 2*qc[3]]
        fpv = [3*q2v[0] - 2, 3*q2v[1], 3*q2v[2], 3*q2v[3]]
        st = qmul_mp(qinv_mp(fpv), fv)
        qc = [qc[k] - st[k] for k in range(4)]
        errs_qc.append(mp.sqrt(sum(v*v for v in fv)))
    # Check qc remains strictly inside C_I (imag part proportional to I_vec) and root residual < 1e-155
    q2f = qmul_mp(qc, qc)
    q3f = qmul_mp(q2f, qc)
    res_slice_cub = mp.sqrt((q3f[0] - 2*qc[0] + 5)**2 + sum((q3f[k] - 2*qc[k])**2 for k in range(1, 4)))
    # Check slice preservation: qc[2] == 2*qc[1] and qc[3] == 2*qc[1]
    slice_pres = max(abs(qc[2] - 2*qc[1]), abs(qc[3] - 2*qc[1]))

    ok_35 = (df_eq_jac and det_J_ok and det_rhoL_ok and null_H_ok and non_slice_diff
             and err_slice_sq < mp.mpf("1e-155") and res_slice_cub < mp.mpf("1e-155")
             and slice_pres < mp.mpf("1e-155"))
    record("3.5", "Quaternionic [NULL] Rank-2 Obstruction & Slice-Regular Rescue (150 dps)", ok_35,
           f"rank(J(i))=2/det=0 vs rank(rho(2i))=4/det=16, non_slice_diff={non_slice_diff}, slice_sq={mp.nstr(err_slice_sq,4)}, slice_cub={mp.nstr(res_slice_cub,4)}")


# =============================================================================
# FRONT 4: p-Adic Hensel-Newton Dynamics on Z_p, Bruhat-Tits Tree T_p,
#          and Composite-Base Chimera Basins on R_6 & R_10
# =============================================================================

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

def eval_poly_mod(coeffs, x, mod):
    val = 0
    xp = 1
    for c in coeffs:
        val = (val + c * xp) % mod
        xp = (xp * x) % mod
    return val

def eval_deriv_mod(coeffs, x, mod):
    val = 0
    xp = 1
    for i in range(1, len(coeffs)):
        val = (val + i * coeffs[i] * xp) % mod
        xp = (xp * x) % mod
    return val

def eval_poly_exact(coeffs, x):
    val = Fraction(0)
    xp = Fraction(1)
    for c in coeffs:
        val += c * xp
        xp *= x
    return val

def eval_deriv_exact(coeffs, x):
    val = Fraction(0)
    xp = Fraction(1)
    for i in range(1, len(coeffs)):
        val += i * coeffs[i] * xp
        xp *= x
    return val

def eval_deriv2_exact(coeffs, x):
    val = Fraction(0)
    xp = Fraction(1)
    for i in range(2, len(coeffs)):
        val += i * (i - 1) * coeffs[i] * xp
        xp *= x
    return val

def run_front4():
    print("\n=== FRONT 4: p-Adic Hensel-Newton, Bruhat-Tits Cycles, & Composite Chimeras ===")

    # -------------------------------------------------------------------------
    # Check 4.1: Exact Quadratic Digit-Doubling Law mod p^64 (6 steps vs 64 linear steps)
    # -------------------------------------------------------------------------
    hensel_cases = [
        ("sqrt(2) in Z_7", [-2, 0, 1], 7, 3, 0),
        ("i in Z_5", [1, 0, 1], 5, 2, 0),
        ("Eisenstein omega in Z_7", [1, 1, 1], 7, 2, 0),
        ("Penrose zeta_5 in Z_11", [1, 1, 1, 1, 1], 11, 4, 0),
        ("sqrt(17) in Z_2 (v_2(f')=1)", [-17, 0, 1], 2, 1, 1),
    ]
    all_41_ok = True
    summaries_41 = []
    for label, coeffs, p, x0, delta in hensel_cases:
        # Target precision p^64 (for delta=1, start at v_2(f(1))=4 > 2*1=2, Delta_0=2 -> 6 steps reach 2^65!)
        M_ref = p**70
        # 1) Linear digit-by-digit (T_p, D_p) lifting to mod p^64
        x_lin = x0
        if delta == 0:
            fp0_inv = pow(eval_deriv_mod(coeffs, x0, p), -1, p)
            pk = p
            for step in range(1, 64):
                # Lift from p^step to p^{step+1}: digit d = - (f(x)/p^step) * f'(x0)^{-1} mod p
                f_val = eval_poly_mod(coeffs, x_lin, pk * p)
                assert f_val % pk == 0
                t_val = (f_val // pk) % p
                d_k = (-t_val * fp0_inv) % p
                x_lin += d_k * pk
                pk *= p
            lin_steps = 63  # 63 lifting steps + 1 base digit = 64 digits
        else:
            # For delta=1 (2-adic sqrt(17)): f(x + d*2^k) = f(x) + 2x*d*2^k = f(x) + d*2^{k+1} (mod 2^{k+2})
            x_lin = x0
            for k in range(3, 64):
                f_val = eval_poly_mod(coeffs, x_lin, 2**(k + 2))
                if f_val % (2**(k + 2)) != 0:
                    x_lin += 2**k
            lin_steps = 61

        # 2) Quadratic Hensel-Newton lifting in 6 steps!
        x_hn = x0
        # First get reference root mod p^70
        x_ref = x0
        for _ in range(8):
            fv = eval_poly_mod(coeffs, x_ref, M_ref)
            fpv = eval_deriv_mod(coeffs, x_ref, M_ref)
            if delta == 0:
                x_ref = (x_ref - fv * pow(fpv, -1, M_ref)) % M_ref
            else:
                g = p**delta
                assert fv % g == 0 and fpv % g == 0
                x_ref = (x_ref - (fv // g) * pow(fpv // g, -1, M_ref // g)) % (M_ref // g)

        # Now track exact valuations v_p(x_k - r) for k = 0..6
        vals = [vp_int((x_hn - x_ref) % (p**66), p)]
        for k in range(6):
            M_big = p**70
            fv = eval_poly_mod(coeffs, x_hn, M_big)
            fpv = eval_deriv_mod(coeffs, x_hn, M_big)
            if delta == 0:
                x_hn = (x_hn - fv * pow(fpv, -1, M_big)) % M_big
            else:
                g = p**delta
                x_hn = (x_hn - (fv // g) * pow(fpv // g, -1, M_big // g)) % (M_big // g)
            vals.append(vp_int((x_hn - x_ref) % (p**66), p))
            # Check exact theorem bound: v_p(x_{k+1} - r) >= 2 * v_p(x_k - r) - delta (capped by 66)
            if vals[-1] < min(66, 2 * vals[-2] - delta):
                all_41_ok = False

        # Verify mod p^64 exact match between 6-step Hensel-Newton and 64-step linear (T_p, D_p)
        M64 = p**64
        if (x_hn % M64 != x_lin % M64) or (eval_poly_mod(coeffs, x_hn, M64) != 0):
            all_41_ok = False
        summaries_41.append(f"{label}:{vals[:7]}")

    record("4.1", "Exact Quadratic Digit-Doubling Law mod p^64 (6 HN Steps vs. 64 Linear Steps)", all_41_ok,
           "; ".join(summaries_41))

    # -------------------------------------------------------------------------
    # Check 4.2: p-Adic Newton Cycles, Bruhat-Tits Tree T_p, & 3-Way Infinity Trichotomy
    # -------------------------------------------------------------------------
    # 1) Exact 3-way infinity-multiplier trichotomy: lambda_inf(N_f) = d / (d - 1)
    #    Symbolic proof for general monic degree-d polynomial via w = 1/x:
    w_inf, a2, a1, a0 = sp.symbols("w_inf a2 a1 a0")
    x_inf = 1 / w_inf
    f_d3 = x_inf**3 + a2 * x_inf**2 + a1 * x_inf + a0
    fp_d3 = 3 * x_inf**2 + 2 * a2 * x_inf + a1
    N_inf_w = sp.simplify(1 / (x_inf - f_d3 / fp_d3))
    lam_inf_d3 = sp.simplify(sp.diff(N_inf_w, w_inf).subs(w_inf, 0))  # exact 3/2!
    # Verify dynamic behavior of f(x) = x^3 + 1 at x0 = 1/p for p=3 (attracting!), p=2 (repelling!), p=5 (indifferent!)
    f_inf_test = [1, 0, 0, 1]
    def newton_q(coeffs, x):
        return x - eval_poly_exact(coeffs, x) / eval_deriv_exact(coeffs, x)
    # p=3 (3 | 3): attracting at inf -> v_3(x_k) decreases by 1 every step!
    x_i3 = Fraction(1, 3)
    v3_seq = [vp_frac(x_i3, 3)]
    for _ in range(5):
        x_i3 = newton_q(f_inf_test, x_i3)
        v3_seq.append(vp_frac(x_i3, 3))
    # p=2 (2 | 2): repelling at inf -> v_2(x_k) increases by 1 while < 0!
    x_i2 = Fraction(1, 2**5)
    v2_seq = [vp_frac(x_i2, 2)]
    for _ in range(5):
        x_i2 = newton_q(f_inf_test, x_i2)
        v2_seq.append(vp_frac(x_i2, 2))
    # p=5 (5 nmid 6): indifferent at inf -> v_5(x_k) stays CONSTANT = -2 (isometric rotation disk around inf)!
    x_i5 = Fraction(1, 25)
    v5_seq = [vp_frac(x_i5, 5)]
    for _ in range(5):
        x_i5 = newton_q(f_inf_test, x_i5)
        v5_seq.append(vp_frac(x_i5, 5))
    inf_trich_ok = (lam_inf_d3 == sp.Rational(3, 2)
                    and v3_seq == [-1, -2, -3, -4, -5, -6]
                    and v2_seq == [-5, -4, -3, -2, -1, 0]
                    and v5_seq == [-2, -2, -2, -2, -2, -2])

    # 2) Super-attracting exact 2-cycle: f(x) = x^3 - 2x + 2, {0 <-> 1}, lambda = 0
    f_sup = [2, -2, 0, 1]
    c_sup_ok = (newton_q(f_sup, Fraction(0)) == 1 and newton_q(f_sup, Fraction(1)) == 0)
    lam_sup = (eval_poly_exact(f_sup, Fraction(0)) * eval_deriv2_exact(f_sup, Fraction(0))
               / eval_deriv_exact(f_sup, Fraction(0))**2)
    c_sup_ok = c_sup_ok and (lam_sup == 0)

    # 3) Multi-regime exact 2-cycle: f(x) = x^3 - 4x^2 - 6x - 6, {-1 <-> 0}, lambda = 56/15
    f_multi = [-6, -6, -4, 1]
    n_m1 = newton_q(f_multi, Fraction(-1))
    n_0 = newton_q(f_multi, Fraction(0))
    d_m1 = eval_poly_exact(f_multi, Fraction(-1)) * eval_deriv2_exact(f_multi, Fraction(-1)) / eval_deriv_exact(f_multi, Fraction(-1))**2
    d_0 = eval_poly_exact(f_multi, Fraction(0)) * eval_deriv2_exact(f_multi, Fraction(0)) / eval_deriv_exact(f_multi, Fraction(0))**2
    lam_multi = d_m1 * d_0  # exact 56/15!
    # Certify attracting mod 2^30 (v_2=3 -> grows by +3 per 2 steps!), attracting mod 7^30 (v_7=1 -> +1 per 2 steps!),
    # and INDIFFERENT mod 11^30 (v_11=0 -> v_11(x_{2k} - (-1)) stays CONSTANT = 1!)
    def iter_mod_pk(coeffs, x0, p, k_pow, steps):
        M = p**k_pow
        x = x0 % M
        out = [x]
        for _ in range(steps):
            fv = eval_poly_mod(coeffs, x, M)
            fpv = eval_deriv_mod(coeffs, x, M)
            # handle common factor if any (for p=2 at x=0, fpv=-6 has v_2=1 and fv=-6 has v_2=1!)
            v_fp = vp_int(fpv, p)
            if v_fp > 0:
                g = p**v_fp
                assert fv % g == 0
                # Exact step requires higher working modulus; use exact lifting or higher M_work
                raise ValueError("use higher work modulus")
            x = (x - fv * pow(fpv, -1, M)) % M
            out.append(x)
        return out

    # For p=7 (fp(-1) = 3+8-6=5, fp(0)=-6: both units mod 7!)
    orb_7 = iter_mod_pk(f_multi, -1 + 7, 7, 30, 60)
    v7_orb = [vp_int((orb_7[2*k] + 1) % (7**30), 7) for k in range(15)]
    # Expected: 1, 2, 3, ..., 15 (exact +1 per 2 steps because v_7(56/15) = 1!)
    v7_att_ok = (v7_orb == list(range(1, 16)))

    # For p=11 (fp(-1)=5, fp(0)=-6: units mod 11; v_11(56/15) = 0 -> indifferent!)
    orb_11 = iter_mod_pk(f_multi, -1 + 11, 11, 30, 20)
    v11_orb = [vp_int((orb_11[2*k] + 1) % (11**30), 11) for k in range(10)]
    v11_ind_ok = all(v == 1 for v in v11_orb)

    # For p=2 (fp(0) = -6 has v_2=1, fv(0) = -6 has v_2=1; work mod 2^60 so step drops at most 1 bit per step)
    M2_work = 2**65
    x2_c = (-1 + 8) % M2_work
    v2_orb = [vp_int((x2_c + 1) % (2**35), 2)]
    for k in range(10):
        for _ in range(2):
            fv = eval_poly_mod(f_multi, x2_c, M2_work)
            fpv = eval_deriv_mod(f_multi, x2_c, M2_work)
            vfp = vp_int(fpv, 2)
            g = 2**vfp
            x2_c = (x2_c - (fv // g) * pow(fpv // g, -1, M2_work // g)) % M2_work
        v2_orb.append(vp_int((x2_c + 1) % (2**35), 2))
    # Expected: 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 33 (exact +3 per 2 steps because v_2(56/15) = 3!)
    v2_att_ok = (v2_orb == [3 * j for j in range(1, 12)])

    # 4) Exact Hensel-lifted NON-INTEGER period-4 indifferent cycle in Z_7 for f(x) = x^3 - 4x + 1!
    #    Mod 7: cycle [2 -> 1 -> 6 -> 3 -> 2] with multiplier lam = 3 mod 7 (indifferent |lam|_7 = 1, lam != 1 mod 7!)
    f_p4 = [1, -4, 0, 1]
    M7 = 7**30
    def N_mod(coeffs, x, M):
        return (x - eval_poly_mod(coeffs, x, M) * pow(eval_deriv_mod(coeffs, x, M), -1, M)) % M
    def Np_mod(coeffs, x, M):
        fv = eval_poly_mod(coeffs, x, M)
        fpv = eval_deriv_mod(coeffs, x, M)
        fppv = (6 * x) % M
        return (fv * fppv * pow((fpv * fpv) % M, -1, M)) % M
    # Hensel lift root of G(x) = N_f^{\circ 4}(x) - x = 0 from x = 2 mod 7 to mod 7^30!
    a0 = 2
    for step in range(6):  # 2^6 = 64 >= 30
        # Compute N^4(a0) and (N^4)'(a0) mod M7
        y = a0
        d_prod = 1
        for _ in range(4):
            d_prod = (d_prod * Np_mod(f_p4, y, M7)) % M7
            y = N_mod(f_p4, y, M7)
        G_val = (y - a0) % M7
        Gp_val = (d_prod - 1) % M7
        a0 = (a0 - G_val * pow(Gp_val, -1, M7)) % M7
    # Certify exact period-4 cycle mod 7^30 (distinct 4 points mod 7, returns to a0 mod 7^30, |lam|_7 = 1!)
    cyc4 = [a0]
    lam4_mod = 1
    for _ in range(4):
        lam4_mod = (lam4_mod * Np_mod(f_p4, cyc4[-1], M7)) % M7
        cyc4.append(N_mod(f_p4, cyc4[-1], M7))
    cyc4_ok = (cyc4[4] == cyc4[0]
               and [c % 7 for c in cyc4[:4]] == [2, 1, 6, 3]
               and lam4_mod % 7 == 3
               and vp_int(lam4_mod, 7) == 0)

    ok_42 = (inf_trich_ok and c_sup_ok and n_m1 == 0 and n_0 == -1 and lam_multi == Fraction(56, 15)
             and v7_att_ok and v11_ind_ok and v2_att_ok and cyc4_ok)
    record("4.2", "p-Adic Cycles (Super/Attracting/Indifferent/Period-4 mod p^30) & Infinity Trichotomy", ok_42,
           f"lam_inf=3/2, multi_lam=56/15 (v2:+3,v7:+1,v11:0), Z_7_per4=[2,1,6,3] mod 7^30 (lam=3 mod 7)")

    # -------------------------------------------------------------------------
    # Check 4.3: Composite-Base Chimera Newton Basins on R_6 & R_10 (4 Certified Chimeras!)
    # -------------------------------------------------------------------------
    # Chimera 1 (R_6 = Z_2 x Z_3): f(x) = x^3 - 2x + 2, x0 = 2
    #   - Z_3: quadratic Hensel convergence to root r_3 mod 3^32 (in 5 steps!)
    #   - Z_2: quadratic attraction to super-attracting period-2 cycle {0 <-> 1} mod 2^32!
    f_ch1 = [2, -2, 0, 1]
    M3_32 = 3**32
    x_c1_3 = 2
    v3_c1 = []
    for _ in range(6):
        x_c1_3 = N_mod(f_ch1, x_c1_3, M3_32)
        v3_c1.append(vp_int(eval_poly_mod(f_ch1, x_c1_3, M3_32), 3))
    # Exact Z_2 orbit via working mod 2^70 (handling v_2(f')=1 near x=0!)
    M2_w = 2**80
    x_c1_2 = 2
    v2_c1 = []
    for step in range(1, 13):
        fv = eval_poly_mod(f_ch1, x_c1_2, M2_w)
        fpv = eval_deriv_mod(f_ch1, x_c1_2, M2_w)
        vfp = vp_int(fpv, 2)
        g = 2**vfp
        x_c1_2 = (x_c1_2 - (fv // g) * pow(fpv // g, -1, M2_w // g)) % M2_w
        target = 1 if step % 2 == 1 else 0
        v2_c1.append(vp_int((x_c1_2 - target) % (2**32), 2))
    ch1_ok = (eval_poly_mod(f_ch1, x_c1_3, M3_32) == 0 and v3_c1[4] >= 32 and v2_c1[-1] >= 32 and v2_c1[-2] >= 32)

    # Chimera 2 (R_6 = Z_2 x Z_3): f(x) = x^3 + 3x + 4, x0 = 0
    #   - Z_2: quadratic Hensel convergence to root r_2 mod 2^32 (in 4 steps: 2->4->8->16->32!)
    #   - Q_3: step-1 pole collision x_1 = -4/3 (v_3 = -1) and monotonic escape to infinity v_3(x_k) = -k!
    f_ch2 = [4, 3, 0, 1]
    M2_32 = 2**32
    x_c2_2 = 0
    v2_c2 = [vp_int(eval_poly_mod(f_ch2, x_c2_2, M2_32), 2)]
    for _ in range(5):
        x_c2_2 = N_mod(f_ch2, x_c2_2, M2_32)
        v2_c2.append(vp_int(eval_poly_mod(f_ch2, x_c2_2, M2_32), 2))
    # Exact rational orbit in Q_3 for first 6 steps (exact integers/fractions!)
    x_c2_q = Fraction(0)
    v3_c2_esc = [vp_frac(x_c2_q, 3)]
    for _ in range(6):
        x_c2_q = newton_q(f_ch2, x_c2_q)
        v3_c2_esc.append(vp_frac(x_c2_q, 3))
    ch2_ok = (eval_poly_mod(f_ch2, x_c2_2, M2_32) == 0 and v2_c2[4] >= 32
              and v3_c2_esc[1:] == [-1, -2, -3, -4, -5, -6])

    # Chimera 3 (R_10 = Z_2 x Z_5): f(x) = x^3 + 4x^2 - 6x + 6, x0 = 4
    #   - Z_5: quadratic Hensel convergence to root r_5 mod 5^32 (in 5 steps!)
    #   - Z_2: geometric attraction (|lam|_2 = 1/8) to exact non-super-attracting 2-cycle {0 <-> 1} mod 2^32!
    f_ch3 = [6, -6, 4, 1]
    M5_32 = 5**32
    x_c3_5 = 4
    v5_c3 = [vp_int(eval_poly_mod(f_ch3, x_c3_5, M5_32), 5)]
    for _ in range(6):
        x_c3_5 = N_mod(f_ch3, x_c3_5, M5_32)
        v5_c3.append(vp_int(eval_poly_mod(f_ch3, x_c3_5, M5_32), 5))
    # Z_2 orbit from x0 = 4 (working mod 2^90)
    M2_w3 = 2**90
    x_c3_2 = 4
    v2_c3_even = [vp_int(x_c3_2 % (2**40), 2)]
    for _ in range(11):
        for _ in range(2):
            fv = eval_poly_mod(f_ch3, x_c3_2, M2_w3)
            fpv = eval_deriv_mod(f_ch3, x_c3_2, M2_w3)
            vfp = vp_int(fpv, 2)
            g = 2**vfp
            x_c3_2 = (x_c3_2 - (fv // g) * pow(fpv // g, -1, M2_w3 // g)) % M2_w3
        v2_c3_even.append(vp_int(x_c3_2 % (2**40), 2))
    # Verify exact +3 valuation jump per 2 steps reaching >= 32!
    ch3_ok = (eval_poly_mod(f_ch3, x_c3_5, M5_32) == 0 and v5_c3[5] >= 32
              and v2_c3_even[-1] >= 32 and all(v2_c3_even[j+1] - v2_c3_even[j] == 3 for j in range(1, 11)))

    # Chimera 4 (R_10 = Z_2 x Z_5): f(x) = x^3 - 3x + 6, x0 = 0
    #   - Z_2: quadratic Hensel convergence to root r_2 mod 2^32 (in 5 steps!)
    #   - Z_5: geometric attraction (v_5(lam) = 1, |lam|_5 = 1/5) to exact non-integer 5-adic 2-cycle {alpha_0 <-> alpha_1} mod 5^30!
    f_ch4 = [6, -3, 0, 1]
    x_c4_2 = 0
    for _ in range(6):
        x_c4_2 = N_mod(f_ch4, x_c4_2, M2_32)
    M5_30 = 5**30
    x_c4_5 = 0
    for _ in range(70):  # 35 double steps -> > 30 digits of 5-adic precision at rate +1 per 2 steps
        x_c4_5 = N_mod(f_ch4, x_c4_5, M5_30)
    a0_5 = x_c4_5
    a1_5 = N_mod(f_ch4, a0_5, M5_30)
    a2_5 = N_mod(f_ch4, a1_5, M5_30)
    lam_ch4 = (Np_mod(f_ch4, a0_5, M5_30) * Np_mod(f_ch4, a1_5, M5_30)) % M5_30
    ch4_ok = (eval_poly_mod(f_ch4, x_c4_2, M2_32) == 0
              and a2_5 == a0_5 and a0_5 != a1_5 and a0_5 % 5 == 0 and a1_5 % 5 == 2
              and vp_int(lam_ch4, 5) >= 1)

    ok_43 = ch1_ok and ch2_ok and ch3_ok and ch4_ok
    record("4.3", "Composite-Base Chimera Newton Basins on R_6 & R_10 (4 Certified Chimeras)", ok_43,
           f"R6_Ch1(Z3_root x Z2_2cyc)=OK, R6_Ch2(Z2_root x Q3_inf:{v3_c2_esc[1:]})=OK, R10_Ch3(Z5_root x Z2_att2cyc:+3)=OK, R10_Ch4(Z2_root x Z5_2cyc,v5(lam)={vp_int(lam_ch4,5)})=OK")


def main():
    run_front1()
    run_front2()
    run_front3()
    run_front4()

    elapsed = time.perf_counter() - t_start
    passed = sum(1 for _, _, ok, _ in RESULTS if ok)
    failed = len(RESULTS) - passed
    print(f"\n======================================================================")
    print(f"SUMMARY: {passed}/{len(RESULTS)} checks PASSED, {failed} FAILED in {elapsed:.2f}s")
    print(f"======================================================================")
    assert failed == 0


if __name__ == "__main__":
    main()
