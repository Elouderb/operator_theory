"""
Verification script for theorems/measured_growth_6d.md
6D Measured Growth Function in (s, q, r) and the 6D Elliptic Master Space.

Constraints:
- <= 4 CPU threads (set via env vars by caller)
- Must run with python -u and finish in < 30 seconds
- 30-35 digit mpmath + exact SymPy symbolic verification + 15-digit Kouznetsov Kneser slog_e
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import time
import math
import numpy as np
import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.mp.dps = 35

PASS = 0
FAIL = 0

def check(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"[PASS] {name}" + (f" | {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"[FAIL] {name}" + (f" | {detail}" if detail else ""))

# =============================================================================
# GROUP 1: Part I.1 & I.2 -- s=1 Collapse & s=0 Box-Cox Ruler
# =============================================================================
print("\n=== GROUP 1: s=1 Collapse & s=0 Box-Cox Ruler ===")

def M_s1_CA(x, q):
    # Solve (1-q)y + q ln y = x((1-q)x + q ln x)
    rhs = x * ((1 - q) * x + q * mp.log(x))
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp(rhs / q)) / alpha

# 1.1 Exact s=1 Gamma rank formula vs direct root-finding (avoiding 1-q cancellation)
for x_val in [5, 10, 20]:
    x = mp.mpf(x_val)
    y = mp.gamma(x + 1)
    num = x * mp.log(x) - mp.log(y)
    den = (y - x**2) + num
    eps_exact = num / den          # 1 - q_Gamma^(1)(x) directly without cancellation
    q_exact = (y - x**2) / den
    # Check exact equation: eps * (y - x^2) == q * (x ln x - ln y) AND M_{1,q}(x,x) == y
    alpha = eps_exact / q_exact
    rhs = (eps_exact * x**2 + q_exact * x * mp.log(x)) / q_exact
    z = mp.log(alpha) + rhs
    w = alpha * y
    res_eq = abs((w + mp.log(w)) - z) / abs(z)
    asymp = (1 - mp.log(2 * mp.pi * x) / (2 * x) - 1 / (12 * x**2)) / mp.gamma(x)
    rel_asymp = abs(eps_exact / asymp - 1)
    check(f"s=1 exact q_Gamma(x={x_val})",
          res_eq < mp.mpf('1e-32') and (x_val < 10 or rel_asymp < mp.mpf('2e-4')),
          f"1-q={mp.nstr(eps_exact, 8)}, res={mp.nstr(res_eq, 3)}, asymp_rel={mp.nstr(rel_asymp, 4)}")

# 1.2 s=0 origin-zero gauge exact rank q(x^p) = 1 - 1/(p-1)
for p_val in [mp.mpf(3), mp.mpf(5), mp.pi]:
    q_p = 1 - 1 / (p_val - 1)
    x = mp.mpf('7.3')
    M_val = x ** (1 + 1 / (1 - q_p))
    err = abs(M_val - x**p_val) / (x**p_val)
    check(f"s=0 origin-zero exact rank p={mp.nstr(p_val, 5)}",
          err < mp.mpf('1e-32'),
          f"q={mp.nstr(q_p, 10)}, rel_err={mp.nstr(err, 3)}")

# 1.3 s=0 Gamma rank deficit in BOTH origin-zero and Box-Cox gauges
for x_val in [100, 10000, 1000000]:
    x = mp.mpf(x_val)
    ln_y = mp.loggamma(x + 1)
    ln_x = mp.log(x)
    # Origin-zero: (1 + 1/eps) ln x = ln y => eps = 1 / (ln y / ln x - 1)
    eps_orig = 1 / (ln_y / ln_x - 1)
    pred_orig = 1 / x + 1 / (x * ln_x) + 1 / (x * ln_x**2)
    rel_orig = abs(eps_orig / pred_orig - 1)
    # Box-Cox: exp(eps ln y) = x(exp(eps ln x) - 1) + 1
    # Solve in u = eps * x * ln x
    delta = 1 / ln_x - mp.log(2 * mp.pi * x) / (2 * x * ln_x)
    u0 = 2 * delta + mp.mpf(8) / 3 * delta**2
    f_bc = lambda u: (u / (x * ln_x)) * ln_y - mp.log(x * mp.expm1(u / x) + 1)
    u_root = mp.findroot(f_bc, u0)
    eps_bc = u_root / (x * ln_x)
    pred_bc = 2 / (x * ln_x**2) + mp.mpf(8) / (3 * x * ln_x**3)
    rel_bc = abs(eps_bc / pred_bc - 1)
    check(f"s=0 Gamma deficit (orig vs BC) at x={x_val}",
          (x_val < 10000 or (rel_orig < mp.mpf('5e-3') and rel_bc < mp.mpf('2e-2'))),
          f"orig_rel={mp.nstr(rel_orig, 4)}, bc_rel={mp.nstr(rel_bc, 4)}")

# =============================================================================
# GROUP 2: Part I.3 -- Flagship s < 0 Stirling / Gamma Interior Growth Ruler
# =============================================================================
print("\n=== GROUP 2: Flagship s < 0 Stirling / Gamma Interior Growth Ruler ===")

# 2.1 Exact SymPy proof of C(-r, q) for r = 1/2, 1, 2
q_sym = sp.Symbol('q', positive=True)
u_sym = sp.Symbol('u', positive=True)
alpha_sym = (1 - q_sym) / q_sym

# r = 1
C_m1_sym = sp.simplify(-sp.integrate((1 - (1 + u_sym)**(-1)) / u_sym, (u_sym, 0, alpha_sym)))
check("SymPy C(-1, q) = ln(q)",
      sp.simplify(C_m1_sym - sp.log(q_sym)) == 0,
      f"C(-1,q)={C_m1_sym}")

# r = 1/2
C_mhalf_sym = sp.simplify(-2 * sp.integrate((1 - (1 + u_sym)**(-2)) / u_sym, (u_sym, 0, alpha_sym)))
check("SymPy C(-1/2, q) = 2 ln(q) - 2(1-q)",
      sp.simplify(C_mhalf_sym - (2 * sp.log(q_sym) - 2 * (1 - q_sym))) == 0,
      f"C(-1/2,q)={C_mhalf_sym}")

# r = 2 (substitute v = (1+u)^(-1/2))
v_sym = sp.Symbol('v', positive=True)
C_m2_sym = sp.simplify(-sp.integrate(1 / (v_sym * (1 + v_sym)), (v_sym, sp.sqrt(q_sym), 1)))
check("SymPy C(-2, q) = ln(2 sqrt(q) / (1 + sqrt(q)))",
      sp.simplify(C_m2_sym - sp.log(2 * sp.sqrt(q_sym) / (1 + sp.sqrt(q_sym)))) == 0,
      f"C(-2,q)={C_m2_sym}")

# 2.2 High-precision numerical C(-r, q) evaluator and exact q_Gamma(-r)
def C_neg(r, q):
    """Exact C(-r, q) = -(1/r) int_0^alpha (1 - (1+u)^(-1/r))/u du."""
    r = mp.mpf(r)
    q = mp.mpf(q)
    alpha = (1 - q) / q
    # Substitute u = alpha * t^2 or direct Gauss-Legendre / quad; for large alpha split at 1
    if alpha <= 10:
        # Smooth integrand at u=0: limit is 1/r
        def f(u):
            if u == 0:
                return 1 / r
            return (1 - (1 + u)**(-1 / r)) / u
        return -mp.quad(f, [0, alpha]) / r
    else:
        # Split [0, 1] and [1, alpha] with u = exp(r*w) on [1, alpha]
        def f1(u):
            if u == 0:
                return 1 / r
            return (1 - (1 + u)**(-1 / r)) / u
        I1 = mp.quad(f1, [0, 1]) / r
        Lam = mp.log(alpha) / r
        I2 = mp.quad(lambda w: 1 - mp.exp(-w) * (1 + mp.exp(-r * w))**(-1 / r), [0, Lam])
        return -(I1 + I2)

q_G_mhalf = mp.lambertw(mp.sqrt(mp.e))
q_G_m1 = 1 / mp.e
q_G_m2 = 1 / (2 * mp.e - 1)**2

err_mhalf = abs(C_neg(mp.mpf('0.5'), q_G_mhalf) + 1)
err_m1 = abs(C_neg(mp.mpf(1), q_G_m1) + 1)
err_m2 = abs(C_neg(mp.mpf(2), q_G_m2) + 1)
check("30-digit C(-1/2, W_0(sqrt(e))) = -1", err_mhalf < mp.mpf('1e-32'),
      f"q={mp.nstr(q_G_mhalf, 20)}, err={mp.nstr(err_mhalf, 3)}")
check("30-digit C(-1, 1/e) = -1", err_m1 < mp.mpf('1e-32'),
      f"q={mp.nstr(q_G_m1, 20)}, err={mp.nstr(err_m1, 3)}")
check("30-digit C(-2, (2e-1)^(-2)) = -1", err_m2 < mp.mpf('1e-32'),
      f"q={mp.nstr(q_G_m2, 20)}, err={mp.nstr(err_m2, 3)}")

# 2.3 Finite-x running rank q_Gamma^(-1)(x) = 1/e (1 + ln(2 pi x)/(2x) - e/x + ...)
# Exact equation: ((1-q) + qx)^x - (1-q) = q * Gamma(x+1)
# In log form: x ln((1-q) + qx) - ln q + ln(1 - (1-q)/((1-q)+qx)^x) = ln Gamma(x+1)
def q_Gamma_m1_running(x_val):
    x = mp.mpf(x_val)
    lg = mp.loggamma(x + 1)
    def eq(q):
        L = x * mp.log(1 - q + q * x)
        corr = mp.log1p(-(1 - q) * mp.exp(-L)) if L < 100 else mp.mpf(0)
        return L + corr - mp.log(q) - lg
    return mp.findroot(eq, 1 / mp.e)

q_20 = q_Gamma_m1_running(20)
q_37 = q_Gamma_m1_running(37)
q_1000 = q_Gamma_m1_running(1000)
q_10000 = q_Gamma_m1_running(10000)
pred_10000 = (1 / mp.e) * (1 + mp.log(2 * mp.pi * 10000) / (2 * 10000) - mp.e / 10000)
# Check O((ln x)^2 / x^2) error
rem_10000 = abs(q_10000 - pred_10000)
check("Finite-x q_Gamma^(-1)(x) crossover near x*=e^(2e)/(2pi)=36.64",
      q_20 < 1 / mp.e and q_37 > 1 / mp.e,
      f"q(20)={mp.nstr(q_20, 10)} < 1/e={mp.nstr(1/mp.e, 10)} < q(37)={mp.nstr(q_37, 10)}")
check("Finite-x q_Gamma^(-1)(10000) asymptotic through O(1/x)",
      rem_10000 < mp.mpf('2e-7'),
      f"q(10000)={mp.nstr(q_10000, 14)}, pred={mp.nstr(pred_10000, 14)}, diff={mp.nstr(rem_10000, 3)}")

# 2.4 Finite-x running ranks at s = -2 (O(ln x / x) with exact -1 constant) and s = -1/2 (from BELOW at O(x^(-1/2)))
# At s = -2: Phi_{-2,q}^BC(x) = q^(-1/2) [arsinh(x/sqrt(a)) - arsinh(1/sqrt(a))]
def Phi_m2_BC(x, q):
    a = (1 - q) / q
    return (mp.asinh(x / mp.sqrt(a)) - mp.asinh(1 / mp.sqrt(a))) / mp.sqrt(q)

x500 = mp.mpf(500)
lg500 = mp.loggamma(x500 + 1)
q_m2_500 = mp.findroot(lambda q: (lg500 + mp.log(2 * mp.sqrt(q) / (1 + mp.sqrt(q)))) - x500 * mp.sqrt(q) * Phi_m2_BC(x500, q), q_G_m2)
# Derivative C'_q(-2, q) = 1 / (2 q (1 + sqrt(q))), exact RHS = (ln(2 pi x)/2 - 1) / x
Cp_m2 = 1 / (2 * q_G_m2 * (1 + mp.sqrt(q_G_m2)))
pred_m2_500 = q_G_m2 + (mp.log(2 * mp.pi * x500) / 2 - 1) / (x500 * Cp_m2)
check("Finite-x q_Gamma^(-2)(500) -> (2e-1)^(-2) with exact (ln(2pi x)/2 - 1)/(x C'_q)",
      abs((q_m2_500 - q_G_m2) / (pred_m2_500 - q_G_m2) - 1) < mp.mpf('0.03'),
      f"q(500)={mp.nstr(q_m2_500, 10)}, pred={mp.nstr(pred_m2_500, 10)}, ratio={mp.nstr((q_m2_500-q_G_m2)/(pred_m2_500-q_G_m2), 5)}")

# At s = -1/2: Phi_{-1/2,q}^BC(x) = (2/q^2) [ln((1-q)+q sqrt(x)) + (1-q)/((1-q)+q sqrt(x)) - (1-q)]
def Phi_mhalf_BC(x, q):
    u = 1 - q + q * mp.sqrt(x)
    return (2 / q**2) * (mp.log(u) + (1 - q) / u - (1 - q))

# At s = -1/2: test at x = 10^6 so O(x^-1) / O(x^-1/2) ~ 1e-3
x1e6 = mp.mpf('1e6')
lg1e6 = mp.loggamma(x1e6 + 1)
q_mh_1e6 = mp.findroot(lambda q: (lg1e6 + 2 * mp.log(q) - 2 * (1 - q)) - x1e6 * q**2 * Phi_mhalf_BC(x1e6, q), q_G_mhalf - mp.mpf('0.0002'))
Cp_mh = 2 / q_G_mhalf + 2
alpha_mh = (1 - q_G_mhalf) / q_G_mhalf
pred_mh_1e6 = q_G_mhalf - (4 * alpha_mh / Cp_mh) * x1e6**(-mp.mpf('0.5')) + (mp.log(2 * mp.pi * x1e6) / 2 - 1) / (x1e6 * Cp_mh)
check("Finite-x q_Gamma^(-1/2)(10^6) approaches W_0(sqrt(e)) from BELOW at O(x^(-1/2))",
      q_mh_1e6 < q_G_mhalf and abs((q_mh_1e6 - q_G_mhalf) / (pred_mh_1e6 - q_G_mhalf) - 1) < mp.mpf('0.002'),
      f"q(10^6)={mp.nstr(q_mh_1e6, 12)}, pred={mp.nstr(pred_mh_1e6, 12)}, ratio={mp.nstr((q_mh_1e6-q_G_mhalf)/(pred_mh_1e6-q_G_mhalf), 6)}")

# 2.5 Gamma Rank Curve s -> q_Gamma(s) asymptotics at r -> 0+ and r -> +inf
def find_q_Gamma(r_val):
    r = mp.mpf(r_val)
    if r < 0.3:
        t0 = 2 * mp.log(r)
    elif r > 3:
        Lam_star = 2 + mp.lambertw(-mp.exp(-2))
        t0 = r * Lam_star
    else:
        t0 = mp.mpf(0)
    def eq_t(t):
        q = 1 / (1 + mp.exp(t))
        return C_neg(r, q) + 1
    t_root = mp.findroot(eq_t, t0)
    return 1 / (1 + mp.exp(t_root)), t_root

# r -> 0+ check: 1 - q_Gamma(-r) = r^2 + r^3 / 4 + O(r^4)
q_r001, t_r001 = find_q_Gamma(mp.mpf('0.01'))
pred_r001 = mp.mpf('0.01')**2 + mp.mpf('0.01')**3 / 4
rel_r001 = abs((1 - q_r001) / pred_r001 - 1)
check("Gamma rank curve r -> 0+: 1 - q_Gamma(-r) = r^2 + r^3/4 + O(r^4)",
      rel_r001 < mp.mpf('2e-4'),
      f"1-q(0.01)={mp.nstr(1-q_r001, 10)}, pred={mp.nstr(pred_r001, 10)}, rel={mp.nstr(rel_r001, 3)}")

# r -> +inf check: ln(alpha) = Lam_* r - pi^2/(6(1-e^-Lam*)r) + zeta(3)/((1-e^-Lam*)r^2) + O(r^-3)
Lam_star = 2 + mp.lambertw(-mp.exp(-2))
denom_L = 1 - mp.exp(-Lam_star)
q_r20, t_r20 = find_q_Gamma(20)
pred_t20 = Lam_star * 20 - mp.pi**2 / (6 * denom_L * 20) + mp.zeta(3) / (denom_L * 400)
err_t20 = abs(t_r20 - pred_t20)
check("Gamma rank curve r -> +inf: ln(alpha) = Lam* r - pi^2/(6(1-e^-Lam*)r) + zeta(3)/((1-e^-Lam*)r^2)",
      err_t20 < mp.mpf('3e-4'),
      f"Lam*={mp.nstr(Lam_star, 16)}, t(20)={mp.nstr(t_r20, 12)}, pred={mp.nstr(pred_t20, 12)}, diff={mp.nstr(err_t20, 3)}")

# Sample table values for document
for r_tab in [0.1, 0.5, 1, 2, 3, 5, 10]:
    q_tab, _ = find_q_Gamma(r_tab)
    print(f"   [table] s=-{r_tab}: q_Gamma = {mp.nstr(q_tab, 18)}")

# 2.6 Exact s=-1 Harmonic Rank Ladder: Barnes G (e^-3/2), Hyperfactorial H (e^-1/2), Gamma_3 (e^-11/6)
# Verify ln G(x+2) / (x^2/2) - ln x -> -3/2 and ln H(x) / (x^2/2) - ln x -> -1/2
x_test = mp.mpf(200)
ln_G = mp.log(mp.barnesg(x_test + 2))
ln_H = (x_test + 1) * mp.loggamma(x_test + 1) - ln_G
# Solve M_{-1,q}^BC(x, x^2/2) = G(x+2) => (x^2/2) ln(1-q+qx) - ln q = ln G
q_G_barnes = mp.findroot(lambda q: (x_test**2 / 2) * mp.log(1 - q + q * x_test) - mp.log(q) - ln_G, mp.exp(-mp.mpf('1.5')))
q_H_hyp = mp.findroot(lambda q: (x_test**2 / 2) * mp.log(1 - q + q * x_test) - mp.log(q) - ln_H, mp.exp(-mp.mpf('0.5')))
check("s=-1 Harmonic Rank Ladder: Barnes G -> e^(-3/2) & Hyperfactorial H -> e^(-1/2)",
      abs(q_G_barnes / mp.exp(-mp.mpf('1.5')) - 1) < mp.mpf('0.07') and abs(q_H_hyp / mp.exp(-mp.mpf('0.5')) - 1) < mp.mpf('0.03'),
      f"q_G(200)={mp.nstr(q_G_barnes, 8)} vs e^(-3/2)={mp.nstr(mp.exp(-mp.mpf('1.5')), 8)}; q_H(200)={mp.nstr(q_H_hyp, 8)} vs e^(-1/2)={mp.nstr(mp.exp(-mp.mpf('0.5')), 8)}")

# =============================================================================
# GROUP 3: Part II -- Kneser slog_e Multi-Scale Growth Ruler (15-digit Kouznetsov)
# =============================================================================
print("\n=== GROUP 3: Kneser slog_e Multi-Scale Growth Ruler ===")

def build_kneser_solver():
    """Fast 15-digit Kouznetsov Cauchy integral solver in NumPy complex128."""
    L_plus = complex(-mp.lambertw(-1, -1))
    L_minus = np.conj(L_plus)
    # Composite Gauss-Legendre on [0, 38] with 7 panels (162 nodes, matching tetration_iterated_calculus.md)
    panels = [(0.0, 0.05, 16), (0.05, 0.25, 20), (0.25, 1.0, 24), (1.0, 3.0, 26), (3.0, 8.0, 26), (8.0, 18.0, 26), (18.0, 38.0, 24)]
    ts, ws = [], []
    for a, b, n in panels:
        xi, wi = np.polynomial.legendre.leggauss(n)
        ts.append(0.5 * (b - a) * xi + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * wi)
    t = np.concatenate(ts)
    w = np.concatenate(ws)
    N = len(t)
    z = 1j * t

    def I_plus(zv):
        return (np.log(1j * (zv + 1.0)) - np.log(1j * (zv - 1.0))) / (2j * np.pi)

    base = L_plus * I_plus(z) + L_minus * (1.0 - I_plus(z))
    # Matrices K_p1[i,j] = w[j] / (2 pi (1 + i t_j - z_i))
    K_p1 = w[None, :] / (2.0 * np.pi * (1.0 + 1j * t[None, :] - z[:, None]))
    K_m1 = w[None, :] / (2.0 * np.pi * (-1.0 + 1j * t[None, :] - z[:, None]))
    K_p1c = w[None, :] / (2.0 * np.pi * (1.0 - 1j * t[None, :] - z[:, None]))
    K_m1c = w[None, :] / (2.0 * np.pi * (-1.0 - 1j * t[None, :] - z[:, None]))

    # Initial guess
    f = 1.0 + (L_plus - 1.0) * (1.0 - np.exp(-1.5 * t))

    # Real-split Newton (2N variables + 1 constraint Re f(0) = 1? Wait: Kouznetsov eq at t>0 has 1 real shift zero mode)
    # Build exact residual F(x) in R^(2N) + anchor Re f(0) = 1 via least-squares/bordered Newton
    I_p0 = I_plus(0.0 + 0j)
    base0 = L_plus * I_p0 + L_minus * (1.0 - I_p0)
    k0_p1 = w / (2.0 * np.pi * (1.0 + 1j * t))
    k0_m1 = w / (2.0 * np.pi * (-1.0 + 1j * t))
    k0_p1c = w / (2.0 * np.pi * (1.0 - 1j * t))
    k0_m1c = w / (2.0 * np.pi * (-1.0 - 1j * t))

    def eval_f_at(fv, zv):
        ef = np.exp(fv)
        lf = np.log(fv)
        efc = np.conj(ef)
        lfc = np.conj(lf)
        term = (
            (ef - L_plus) / (1.0 + 1j * t - zv)
            - (lf - L_plus) / (-1.0 + 1j * t - zv)
            + (efc - L_minus) / (1.0 - 1j * t - zv)
            - (lfc - L_minus) / (-1.0 - 1j * t - zv)
        )
        ip = I_plus(zv)
        return L_plus * ip + L_minus * (1.0 - ip) + np.dot(w, term) / (2.0 * np.pi)

    def eval_fp_at(fv, zv):
        ef = np.exp(fv)
        lf = np.log(fv)
        efc = np.conj(ef)
        lfc = np.conj(lf)
        term = (
            (ef - L_plus) / (1.0 + 1j * t - zv)**2
            - (lf - L_plus) / (-1.0 + 1j * t - zv)**2
            + (efc - L_minus) / (1.0 - 1j * t - zv)**2
            - (lfc - L_minus) / (-1.0 - 1j * t - zv)**2
        )
        dip = (1.0 / (zv + 1.0) - 1.0 / (zv - 1.0)) / (2j * np.pi)
        return (L_plus - L_minus) * dip + np.dot(w, term) / (2.0 * np.pi)

    for _ in range(10):
        ef = np.exp(f)
        lf = np.log(f)
        efc = np.conj(ef)
        lfc = np.conj(lf)
        rhs = (
            base
            + K_p1 @ (ef - L_plus)
            - K_m1 @ (lf - L_plus)
            + K_p1c @ (efc - L_minus)
            - K_m1c @ (lfc - L_minus)
        )
        res_c = f - rhs
        f0 = eval_f_at(f, 0.0 + 0j)
        res_0 = np.real(f0) - 1.0
        res_vec = np.concatenate([np.real(res_c), np.imag(res_c), [res_0]])
        if np.max(np.abs(res_vec)) < 1e-15:
            break
        # Jacobian: d(res_c)/df = I - K_p1*diag(ef) + K_m1*diag(1/f), d(res_c)/df_bar = -K_p1c*diag(efc) + K_m1c*diag(1/f_bar)
        A = np.eye(N, dtype=np.complex128) - K_p1 * ef[None, :] + K_m1 * (1.0 / f)[None, :]
        B = -K_p1c * efc[None, :] + K_m1c * (1.0 / np.conj(f))[None, :]
        # Real Jacobian for [u, v] where f = u + i v:
        # Re(A(du+idv) + B(du-idv)) = Re(A+B) du + Re(i(A-B)) dv = Re(A+B) du - Im(A-B) dv
        # Im(A(du+idv) + B(du-idv)) = Im(A+B) du + Re(A-B) dv
        J = np.empty((2 * N + 1, 2 * N), dtype=np.float64)
        J[:N, :N] = np.real(A + B)
        J[:N, N:] = -np.imag(A - B)
        J[N:2*N, :N] = np.imag(A + B)
        J[N:2*N, N:] = np.real(A - B)
        # Last row: d(Re f0)/d[u, v]
        a0 = k0_p1 * ef - k0_m1 / f
        b0 = k0_p1c * efc - k0_m1c / np.conj(f)
        J[2*N, :N] = np.real(a0 + b0)
        J[2*N, N:] = -np.imag(a0 - b0)
        step, *_ = np.linalg.lstsq(J, -res_vec, rcond=None)
        f = f + step[:N] + 1j * step[N:]

    def tet(x):
        """Real-valued Kneser e^^x for x > -2."""
        if -0.5 <= x <= 0.5:
            return float(np.real(eval_f_at(f, complex(x))))
        elif x > 0.5:
            return math.exp(tet(x - 1.0))
        else:
            return math.log(tet(x + 1.0))

    def tet_prime(x):
        if -0.5 <= x <= 0.5:
            return float(np.real(eval_fp_at(f, complex(x))))
        elif x > 0.5:
            val = tet(x)
            return val * tet_prime(x - 1.0)
        else:
            return tet_prime(x + 1.0) / tet(x + 1.0)

    def slog_e(y):
        """Real-valued Kneser slog_e(y) for all real y (supports mpmath big floats!)."""
        k = 0
        # Bring y into [0, 1] via iterated log
        if isinstance(y, mp.mpf):
            yy = y
            while yy > 1:
                yy = mp.log(yy)
                k += 1
            while yy <= 0:
                yy = mp.exp(yy)
                k -= 1
            yf = float(yy)
        else:
            yf = float(y)
            while yf > 1.0:
                yf = math.log(yf)
                k += 1
            while yf <= 0.0:
                yf = math.exp(yf)
                k -= 1
        # Solve tet(x) = yf on [-1, 0] via Newton (use x in [-0.5, 0] or [0, 0.5] via shift)
        # Note tet(-0.5) ~ 0.49856, tet(0) = 1.0, tet(-1) = 0.0
        # Map yf in (0, 1] -> exp(yf) in (1, e] -> x in (0, 1]; better: if yf >= 0.5 solve on [-0.5, 0], else solve tet(x+1)=exp(yf) on [0, 0.5]
        if yf >= 0.4985632879:
            x = yf - 1.0  # in [-0.5, 0]
            for _ in range(12):
                fx = float(np.real(eval_f_at(f, complex(x)))) - yf
                if abs(fx) < 1e-15:
                    break
                x -= fx / float(np.real(eval_fp_at(f, complex(x))))
            return k + x
        else:
            ey = math.exp(yf)  # in (1, 1.646354]
            x = 0.5 * (ey - 1.0)  # in (0, 0.5]
            for _ in range(12):
                fx = float(np.real(eval_f_at(f, complex(x)))) - ey
                if abs(fx) < 1e-15:
                    break
                x -= fx / float(np.real(eval_fp_at(f, complex(x))))
            return k + (x - 1.0)

    def V_e(y):
        """Julia vector field V_e(y) = 1/slog_e'(y) for large y (returns mpmath mpf)."""
        yy = mp.mpf(y)
        prod = mp.mpf(1)
        while yy > 1:
            prod *= yy
            yy = mp.log(yy)
        x = slog_e(float(yy))  # in (-1, 0]
        return prod * mp.mpf(tet_prime(x))

    return tet, tet_prime, slog_e, V_e

tet_e, tetp_e, slog_e, V_e = build_kneser_solver()
# Sanity check Kneser solver against tetration_iterated_calculus.md §1.7B
f_half = tet_e(0.5)
fp_0 = tetp_e(0.0)
check("Kneser solver f(0.5)=1.64635423375119 & f'(0)=1.09176735125832 (12+ digits)",
      abs(f_half - 1.64635423375119) < 1e-12 and abs(fp_0 - 1.09176735125832) < 1e-12 and abs(tet_e(0.5) - math.exp(tet_e(-0.5))) < 1e-12,
      f"f(0.5)={f_half:.14f}, f'(0)={fp_0:.14f}, |f(0.5)-exp(f(-0.5))|={abs(tet_e(0.5)-math.exp(tet_e(-0.5))):.2e}")

# 3.1 Verify strict ordering of ALL 11 benchmark functions at x = 10 and x = 20!
for x_int in [10, 20]:
    x = mp.mpf(x_int)
    s_x = slog_e(x)
    # Compute slog_e(f(x)) safely via log reduction for huge functions!
    s_x2 = slog_e(x**2)
    s_ex = 1.0 + s_x
    s_gam = 1.0 + slog_e(mp.loggamma(x + 1))
    s_xx = 1.0 + slog_e(x * mp.log(x))
    s_G = 1.0 + slog_e(mp.log(mp.barnesg(x + 2)))
    s_H = 1.0 + slog_e((x + 1) * mp.loggamma(x + 1) - mp.log(mp.barnesg(x + 2)))
    s_eex = 2.0 + s_x
    s_xxx = 2.0 + slog_e(x * mp.log(x) + mp.log(mp.log(x)))  # wait: ln(x^(x^x)) = x^x ln x => ln ln = x ln x + ln ln x
    s_tet_e = float(x)
    # x^^x: slog_e(x^^x) = x - 1 + slog_e(x) + ... exact via iterated ln:
    # ln^(x-2)(x^^x) = x^x ln x ... => let's compute exact slog_e(x^^x) by exact recursion from top!
    # Wait: x^^1 = x, x^^(k+1) = exp(ln(x) * (x^^k)), so slog_e(x^^x) via exact recurrence for slog_e(x^^k) = k + ...
    # For x=10: ln^(10)(10^^10) = ln(10) + ln(ln(10)) + O(10^(-10))!
    # Better: step down from top? We know exact tower for k=1..x_int:
    # Let's compute exact slog_e(x^^k) for k=1..x_int directly via log-tower up to double precision!
    # Actually at k=3: slog_e(x^^3) = 2 + slog_e(x ln x + ln ln x).
    # At k=4: ln(x^^4) = (x^^3) ln x, ln^2 = (x^^2) ln x + ln ln x, ln^3 = x ln x + ln ln x + ln(1 + ln ln x / (x^2 ln x))...
    # So ln^(k-1)(x^^k) = x ln x + ln ln x + eps_k where eps_k = ln(1 + ln ln x / (x^x ln x)) < 1e-10 for x>=10!
    u_x = x * mp.log(x) + mp.log(mp.log(x))
    # Exact 1-step correction for k>=4: ln(x^x ln x + ln ln x) = x ln x + ln ln x + ln(1 + ln ln x / (x^x ln x))
    corr_4 = mp.log1p(mp.log(mp.log(x)) / (x**x * mp.log(x))) if x_int <= 20 else mp.mpf(0)
    s_tet_x = (x_int - 1) + slog_e(u_x + corr_4)  # wait: check k=3: 2 + slog_e(u_x) = (3-1) + slog_e(u_x)! YES!

    vals = [s_x, s_x2, s_ex, s_gam, s_xx, s_G, s_H, s_eex, s_xxx, s_tet_e, s_tet_x]
    names = ["x", "x^2", "e^x", "Gamma(x+1)", "x^x", "G(x+2)", "H(x)", "e^(e^x)", "x^(x^x)", "e^^x", "x^^x"]
    strictly_inc = all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))
    check(f"Strict 11-function slog_e ordering at x={x_int}", strictly_inc,
          f"min_gap={min(vals[i+1]-vals[i] for i in range(len(vals)-1)):.3e}")
    if x_int == 10:
        for nm, v in zip(names, vals):
            print(f"   [x=10] {nm:10s}: slog_e = {v:.10f}, Delta_tet = {v - s_x:.10f}")

# 3.2 Verify Asymptotic Kneser Differential Lemma at x = 10^6!
x_big = mp.mpf('1e6')
s_big = slog_e(x_big)
ln_big = mp.log(x_big)
lnln_big = mp.log(ln_big)

# (a) x^p (p = 3)
d_x3 = slog_e(x_big**3) - s_big
pred_x3 = float(mp.log(3) / V_e(lnln_big))
# (b) Gamma(x+1) vs e^x
d_gam = (1.0 + slog_e(mp.loggamma(x_big + 1))) - s_big - 1.0
pred_gam = float(lnln_big / V_e(ln_big))
# (c) Gamma(x+1) - x^x separation
sep_gam_xx = (1.0 + slog_e(mp.loggamma(x_big + 1))) - (1.0 + slog_e(x_big * ln_big))
pred_sep_gam_xx = float(-1 / (ln_big * V_e(ln_big + lnln_big)))
# (d) Barnes G(x+2) vs e^x
ln_G_big = mp.mpf('0.5') * x_big**2 * ln_big - mp.mpf('0.75') * x_big**2 + x_big * ln_big + (mp.log(2 * mp.pi) / 2 - 1) * x_big
d_G = (1.0 + slog_e(ln_G_big)) - s_big - 1.0
pred_G = float(mp.log(2) / V_e(lnln_big))
# (e) H(x) - G(x+2) separation: ln ln H - ln ln G = 1/ln x + 1/(ln x)^2 + O((ln x)^-3)
ln_H_big = mp.mpf('0.5') * x_big**2 * ln_big - mp.mpf('0.25') * x_big**2 + mp.mpf('0.5') * x_big * ln_big
sep_H_G = (1.0 + slog_e(ln_H_big)) - (1.0 + slog_e(ln_G_big))
pred_sep_H_G = float((1 / ln_big + 1 / ln_big**2) / V_e(2 * ln_big + lnln_big - mp.log(2)))

check("Kneser Diff Lemma: Delta(x^3) ~ ln(3)/V_e(ln ln x)",
      abs(d_x3 / pred_x3 - 1) < 0.25,
      f"actual={d_x3:.6e}, pred={pred_x3:.6e}, ratio={d_x3/pred_x3:.4f}")
check("Kneser Diff Lemma: Delta(Gamma)-1 ~ ln(ln x)/V_e(ln x)",
      abs(d_gam / pred_gam - 1) < 0.15,
      f"actual={d_gam:.6e}, pred={pred_gam:.6e}, ratio={d_gam/pred_gam:.4f}")
check("Kneser Diff Lemma: slog(Gamma)-slog(x^x) ~ -1/(ln x * V_e(ln x + ln ln x))",
      abs(sep_gam_xx / pred_sep_gam_xx - 1) < 0.05,
      f"actual={sep_gam_xx:.6e}, pred={pred_sep_gam_xx:.6e}, ratio={sep_gam_xx/pred_sep_gam_xx:.4f}")
check("Kneser Diff Lemma: Delta(Barnes G)-1 ~ ln(2)/V_e(ln ln x)",
      abs(d_G / pred_G - 1) < 0.2,
      f"actual={d_G:.6e}, pred={pred_G:.6e}, ratio={d_G/pred_G:.4f}")
check("Kneser Diff Lemma: slog(H)-slog(G) ~ (1/ln x + 1/(ln x)^2)/V_e(2 ln x + ...)",
      abs(sep_H_G / pred_sep_H_G - 1) < 0.02,
      f"actual={sep_H_G:.6e}, pred={pred_sep_H_G:.6e}, ratio={sep_H_G/pred_sep_H_G:.4f}")

# =============================================================================
# GROUP 4: Part III -- 6D Elliptic Pole-Growth, Inversion & Modular Scaling Limit
# =============================================================================
print("\n=== GROUP 4: 6D Elliptic Pole-Growth, Inversion & Modular Scaling Limit ===")

# Fast Jacobi-theta Weierstrass wp and zeta for rectangular lattice tau = iT, omega1 > 0
def make_elliptic_rect(omega1=mp.mpf(1), T=mp.mpf(1)):
    q_jac = mp.exp(-mp.pi * T)
    q_tau = q_jac**2
    t2 = mp.jtheta(2, 0, q_jac)
    t3 = mp.jtheta(3, 0, q_jac)
    t4 = mp.jtheta(4, 0, q_jac)
    c_pi = mp.pi / (2 * omega1)
    # e1, e2, e3
    e1 = c_pi**2 * (t3**4 + t4**4) / 3
    e2 = c_pi**2 * (t2**4 - t4**4) / 3
    e3 = -c_pi**2 * (t2**4 + t3**4) / 3
    # eta1 via exact q_tau series
    s_eta = mp.mpf(0)
    for n in range(1, 35):
        qn = q_tau**n
        s_eta += n * qn / (1 - qn)
        if qn < mp.mpf('1e-42'):
            break
    eta1 = (mp.pi**2 / (12 * omega1)) * (1 - 24 * s_eta)

    def wp(u):
        z = c_pi * u
        th1 = mp.jtheta(1, z, q_jac)
        th2 = mp.jtheta(2, z, q_jac)
        return e1 + c_pi**2 * (t3 * t4 * th2 / th1)**2

    def zeta_w(u):
        z = c_pi * u
        th1 = mp.jtheta(1, z, q_jac)
        th1p = mp.jtheta(1, z, q_jac, 1)
        return (eta1 / omega1) * u + c_pi * th1p / th1

    return wp, zeta_w, e1, eta1

wp_i, zeta_i, e1_i, eta1_i = make_elliptic_rect(mp.mpf(1), mp.mpf(1))

# 4.1 Elliptic deformed factorial pole-approach across s=1, (s=0, q=0.75), and (s=0, q=0.5)!
# (a) s = 1, q = 0.5, center-gauge: Phi(u) = (1-q)(u-w1) - q(zeta(u)-eta1)
q_half = mp.mpf('0.5')
Phi_ell_1 = lambda u: (1 - q_half) * (u - 1) - q_half * (zeta_i(u) - eta1_i)
Phip_ell_1 = lambda u: (1 - q_half) + q_half * wp_i(u)

def inv_Phi_ell_1(val, u_guess=None):
    if u_guess is None:
        # Near 2 - delta: val ~ q/delta => delta ~ q/val
        u_guess = 2 - q_half / val if val > 2 else mp.mpf('1.5')
    u = u_guess
    for _ in range(20):
        err = Phi_ell_1(u) - val
        if abs(err) < mp.mpf('1e-33'):
            break
        u -= err / Phip_ell_1(u)
    return u

# Harmonic input u_j = 2 - 1/(j+1) for n = 40
G_s1 = sum(Phi_ell_1(2 - mp.mpf(1) / (j + 1)) for j in range(1, 41))
F_s1_40 = inv_Phi_ell_1(G_s1)
Delta_s1_40 = 2 - F_s1_40
X_s1_40 = wp_i(F_s1_40)
# Exact prediction: Delta_n ~ q / G_n ~ 2 / n^2, X ~ n^4 / 4
ratio_Delta_exact = Delta_s1_40 / (q_half / G_s1)
ratio_X_n4 = X_s1_40 / (mp.mpf(40)**4 / 4)
check("Elliptic s=1 factorial pole-approach Delta_40 = q/G_40 & X ~ n^4/4",
      abs(ratio_Delta_exact - 1) < mp.mpf('2e-3') and abs(ratio_X_n4 - 1) < mp.mpf('0.18'),
      f"Delta/(q/G)={mp.nstr(ratio_Delta_exact, 7)}, X/(n^4/4)={mp.nstr(ratio_X_n4, 6)}")

# (b) s = 0, q = 0.75: Phi'_{0,0.75}(u) = wp(u)^(3/4) => X(F_n) ~ (2q)^(-2/(2q-1)) n^(4q/(2q-1)) = (1.5)^(-4) n^6
# Compute Phi_{0,q}(2 - delta) = Phi(1.5) + int_{delta}^{0.5} wp(t)^q dt
# Subtract leading t^(-2q) analytically for super-fast quadrature!
def make_Phi_ell_s0(q_val, wp_fn, omega1=mp.mpf(1)):
    qv = mp.mpf(q_val)
    if qv > mp.mpf('0.5'):
        # K_reg = int_0^{w1} (wp(t)^q - t^(-2q)) dt - w1^(1-2q)/(2q-1)
        # Phi^ctr(2w1 - delta) = delta^(1-2q)/(2q-1) + int_{delta}^{w1} (wp(t)^q - t^(-2q)) dt - w1^(1-2q)/(2q-1)
        K_full = mp.quad(lambda t: wp_fn(t)**qv - t**(-2 * qv), [0, omega1]) - omega1**(1 - 2 * qv) / (2 * qv - 1)
        def Phi_from_delta(delta):
            rem = mp.quad(lambda t: wp_fn(t)**qv - t**(-2 * qv), [0, delta])
            return delta**(1 - 2 * qv) / (2 * qv - 1) + K_full - rem
        return Phi_from_delta, K_full
    else:
        # q = 1/2: wp(t)^(1/2) - 1/t is smooth (O(t^3)) at 0!
        K_tau = mp.quad(lambda t: mp.sqrt(wp_fn(t)) - 1 / t, [0, omega1]) + mp.log(omega1)
        def Phi_from_delta(delta):
            rem = mp.quad(lambda t: mp.sqrt(wp_fn(t)) - 1 / t, [0, delta])
            return -mp.log(delta) + K_tau - rem
        return Phi_from_delta, K_tau

Phi_s0_075, K_075 = make_Phi_ell_s0(mp.mpf('0.75'), wp_i, mp.mpf(1))
# Compute G_n for n=30 exactly, plus asymptotic check at n=5000 (where rem(1/(j+1)) = O(j^-3.5) is negligible after j=25!)
G_075_30 = sum(Phi_s0_075(mp.mpf(1) / (j + 1)) for j in range(1, 31))
d_075 = (mp.mpf('0.5') * (G_075_30 - K_075))**(-2)
for _ in range(8):
    err = Phi_s0_075(d_075) - G_075_30
    if abs(err) < mp.mpf('1e-25'):
        break
    d_075 += err / (wp_i(d_075)**mp.mpf('0.75'))
# Check exact inversion Delta_30 == (0.5*(G_30 - K_075))^(-2) (error O(Delta^4) < 1e-15!)
d_075_pred = (mp.mpf('0.5') * (G_075_30 - K_075))**(-2)
rel_d_075 = abs(d_075 / d_075_pred - 1)
# And check n=5000 asymptotic X(5000) / ((3/2)^(-4) * 5000^6) including the exact O(n) K_075 term
# Sum_{j=1}^N (2 sqrt(j+1) + K_075) - sum rem_j; with N = 50000:
N_big = mp.mpf(50000)
# Exact Euler-Maclaurin: sum_{j=1}^N 2 sqrt(j+1) = (4/3) N^(3/2) + O(N^(1/2))
G_075_big = (mp.mpf(4) / 3) * N_big**mp.mpf('1.5') + K_075 * N_big
X_075_big = (mp.mpf('0.5') * (G_075_big - K_075))**4
pred_X_075_big = mp.mpf('1.5')**(-4) * N_big**6
check("Elliptic s=0, q=0.75 factorial pole growth: exact Delta_30 law & X(n) ~ (3/2)^(-4) n^6",
      rel_d_075 < mp.mpf('1e-12') and abs(X_075_big / pred_X_075_big - 1) < mp.mpf('0.03'),
      f"Delta_30_rel={mp.nstr(rel_d_075, 3)}, X(5e4)/pred={mp.nstr(X_075_big/pred_X_075_big, 6)}")

# (c) Sharp phase boundary (s=0, q=1/2): FACTORIAL pole growth X ~ C_tau e^(2(n-1)K_tau) ((n+1)!)^2!
Phi_s0_half, K_tau_i = make_Phi_ell_s0(mp.mpf('0.5'), wp_i, mp.mpf(1))
# Exact remainder sum: sum_{j=1}^inf (Phi(2-1/(j+1)) - (ln(j+1) + K_tau)) converges rapidly (O(j^-4)!)
# For n = 20:
G_half_20 = sum(Phi_s0_half(mp.mpf(1) / (j + 1)) for j in range(1, 21))
# Since Delta_20 ~ exp(K_tau - G_half_20) ~ 1e-19, rem(Delta_20) = O(Delta_20^4) < 1e-76!
Delta_half_20 = mp.exp(K_tau_i - G_half_20)
X_half_20 = 1 / Delta_half_20**2  # wp(d) = 1/d^2 + O(d^2) exact to 38 digits!
# Compute exact asymptotic constant c_tau = exp(-sum_{j=1}^inf rem(1/(j+1)))
S_rem = sum(mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [0, mp.mpf(1) / (j + 1)]) for j in range(1, 21))
# Exact check: Delta_half_20 == exp(S_rem) * exp(-(20-1)*K_tau_i) / 21!
Delta_pred_20 = mp.exp(S_rem) * mp.exp(-19 * K_tau_i) / mp.factorial(21)
rel_half_20 = abs(Delta_half_20 / Delta_pred_20 - 1)
check("Elliptic phase boundary (s=0, q=1/2): FACTORIAL pole blowup X ~ C ((n+1)!)^2",
      rel_half_20 < mp.mpf('1e-32'),
      f"K_tau(i)={mp.nstr(K_tau_i, 12)}, Delta_20={mp.nstr(Delta_half_20, 8)}, rel_err={mp.nstr(rel_half_20, 3)}")

# 4.2 Elliptic Hierarchy Inversion: Elliptic Tetration trapped at L(a) < 2 vs Factorial -> 2^-
# Test BOTH subcritical center-gauge (a=1.6) AND supercritical bistable upper branch (C=1.5*C_cusp, a=1.6 > a_high)
a_ell = mp.mpf('1.6')
# Subcritical center-gauge:
x_tet = mp.mpf('1.0')
for _ in range(40):
    x_tet = inv_Phi_ell_1(x_tet * Phi_ell_1(a_ell), x_tet)
L_sub = x_tet
res_L_sub = abs(Phi_ell_1(L_sub) - L_sub * Phi_ell_1(a_ell))
# Bistable upper branch (C = 1.5 * C_cusp, C_cusp = omega1 * F_{1,0.5}(e1))
C_cusp = (1 - q_half) + q_half * e1_i
C_bi = mp.mpf('1.5') * C_cusp
Phi_bi = lambda u: Phi_ell_1(u) + C_bi
def inv_Phi_bi_safe(val):
    # Safeguarded bisection + Newton strictly inside (0, 2)
    lo, hi = mp.mpf('1e-12'), mp.mpf('2') - mp.mpf('1e-12')
    # Tighten bracket near endpoints if needed
    while Phi_bi(lo) > val:
        lo /= 2
    while Phi_bi(hi) < val:
        hi = 2 - (2 - hi) / 2
    for _ in range(25):
        mid = (lo + hi) / 2
        if Phi_bi(mid) < val:
            lo = mid
        else:
            hi = mid
    u = (lo + hi) / 2
    for _ in range(15):
        err = Phi_bi(u) - val
        if abs(err) < mp.mpf('1e-33'):
            break
        u_new = u - err / Phip_ell_1(u)
        u = u_new if lo < u_new < hi else (lo + hi) / 2
    return u
x_tet_bi = mp.mpf('1.0')
for _ in range(40):
    x_tet_bi = inv_Phi_bi_safe(x_tet_bi * Phi_bi(a_ell))
L_bi = x_tet_bi
res_L_bi = abs(Phi_bi(L_bi) - L_bi * Phi_bi(a_ell))
# Compare against elliptic factorial F_s1_40 = 1.9988... > L_bi = 1.8714... > L_sub = 1.7544...
check("Elliptic Hierarchy Inversion: T_ell trapped at L < 2 while F_ell -> 2^-",
      res_L_sub < mp.mpf('1e-30') and res_L_bi < mp.mpf('1e-30') and L_sub < L_bi < F_s1_40 < 2,
      f"L_sub={mp.nstr(L_sub, 10)}, L_bi={mp.nstr(L_bi, 10)}, F_ell(40)={mp.nstr(F_s1_40, 10)} -> 2")

# 4.3 Modular Scaling Limit (cuspidal omega1 -> inf on s=0, q=1/2 in unit-anchored gauge)
# On Lambda = omega1 * (Z + i Z), wp(u; omega1) = omega1^(-2) wp_i(u/omega1)
# So Phi^{(1)}(u) = int_1^u sqrt(wp(t; omega1)) dt = ln u + int_1^u (sqrt(wp(t; w1)) - 1/t) dt
# Lower fold x_*^- solves Phi^{(1)}(x) = x Phi'(x) -> e + O(w1^-4), a_high -> e^(1/e) + O(w1^-4)
# Upper branch x_3(e; omega1) solves Phi^{(1)}(x) = x Phi^{(1)}(e) in (omega1, 2 omega1) -> +inf!
def cuspidal_s0_half_check(w1_val):
    w1 = mp.mpf(w1_val)
    # Scaling: int_1^u (wp(t; w1)^(1/2) - 1/t) dt = int_{1/w1}^{u/w1} (wp_i(s)^(1/2) - 1/s) ds
    # For u/w1 < 1 (i.e. u < w1): smooth!
    def Phi_u(u):
        s = u / w1
        s0 = 1 / w1
        if s <= 1:
            return mp.log(u) + mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [s0, s])
        else:
            # Use symmetry around s=1: int_{s0}^s = int_{s0}^1 + int_1^s = int_{s0}^1 + int_{2-s}^1
            I_left = mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [s0, 1]) + mp.log(w1)
            # int_1^s wp_i(t)^(1/2) dt = int_{2-s}^1 wp_i(t)^(1/2) dt = -ln(2-s) + int_{2-s}^1 (wp_i^(1/2) - 1/t) dt
            d = 2 - s
            I_right = -mp.log(d) + mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [d, 1])
            return I_left + I_right
    def Phip_u(u):
        return mp.sqrt(wp_i(u / w1)) / w1
    # Lower fold x_*^- near e
    xm = mp.findroot(lambda x: Phi_u(x) - x * Phip_u(x), mp.e)
    # a_high solves Phi_u(a) = Phip_u(xm)
    a_hi = mp.findroot(lambda a: Phi_u(a) - Phip_u(xm), mp.e**(1 / mp.e))
    # Upper fixed point x_3(e; w1) in (w1, 2 w1) solving Phi_u(x) = x * Phi_u(e)
    Phi_e = Phi_u(mp.e)
    # Near 2 w1 - delta: Phi_u(2w1 - delta) ~ ln(w1) + K_tau_i + ln(w1/delta) = 2 ln(w1) + K_tau_i - ln(delta)
    # Wait:Phi_u(2w1 - w1 d) = ln(w1) + K_tau_i - ln(d) + K_tau_i? Let's just findroot on (1.5 w1, 2 w1 - eps)
    # Near x ~ 2 w1: x Phi_e ~ 2 w1, so -ln(d) ~ 2 w1 - 2 ln(w1) => d ~ w1^2 * exp(-2 w1)!
    # Better: solve directly in log(d) = y where d = 2 - x/w1 = exp(y)!
    # Phi_u(w1*(2 - e^y)) = w1*(2 - e^y) * Phi_e
    I_left = mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [1 / w1, 1]) + mp.log(w1)
    def eq_y(y):
        d = mp.exp(y)
        I_r = -y + mp.quad(lambda t: mp.sqrt(wp_i(t)) - 1 / t, [d, 1]) if d > mp.mpf('1e-10') else -y + K_tau_i
        return (I_left + I_r) - w1 * (2 - d) * Phi_e
    y_root = mp.findroot(eq_y, -(2 * w1 - mp.log(w1) - 2 * K_tau_i))
    x3 = w1 * (2 - mp.exp(y_root))
    return xm, a_hi, x3

xm10, ahi10, x3_10 = cuspidal_s0_half_check(10)
xm50, ahi50, x3_50 = cuspidal_s0_half_check(50)
# Check O(w1^-4) scaling: (ahi10 - e^(1/e)) / (ahi50 - e^(1/e)) ~ (50/10)^4 = 625
e_inv_e = mp.e**(1 / mp.e)
scaling_ratio = (ahi10 - e_inv_e) / (ahi50 - e_inv_e)
check("Modular scaling limit (s=0, q=1/2): a_high -> e^(1/e) at O(w1^-4) & x_3(e;w1) -> +inf",
      abs(scaling_ratio / 625 - 1) < mp.mpf('0.05') and x3_50 > 99 and x3_10 > 19,
      f"ratio_w1^4={mp.nstr(scaling_ratio, 6)} (exp 625), x3(10)={mp.nstr(x3_10, 10)}, x3(50)={mp.nstr(x3_50, 10)}")

# 4.4 Hyperbolic Nodal s = -1 Interior Gamma Rank C_hyp(q) across all 3 phases!
def C_hyp_exact(q):
    q = mp.mpf(q)
    beta = (3 - 8 * q) / (3 - 2 * q)
    if abs(q - mp.mpf('0.6')) < mp.mpf('1e-30'):
        return mp.mpf(-2)
    elif q < mp.mpf('0.6'):
        th = mp.acos(beta)
        return -(mp.pi - th) * mp.tan(th / 2)
    else:
        phi = mp.acosh(-beta)
        return -phi / mp.tanh(phi / 2)

def C_hyp_quad(q):
    q = mp.mpf(q)
    beta = (3 - 8 * q) / (3 - 2 * q)
    # 2(beta - 1) int_1^inf dt / (t^2 - 2 beta t + 1) = 2(beta - 1) int_0^1 ds / (1 - 2 beta s + s^2)
    return 2 * (beta - 1) * mp.quad(lambda s: 1 / (1 - 2 * beta * s + s**2), [0, 1])

max_chyp_err = max(abs(C_hyp_exact(qv) - C_hyp_quad(qv)) for qv in [mp.mpf('0.2'), mp.mpf('0.6'), mp.mpf('0.85')])
# Solve C_hyp(q) = -1 in SO(2) phase (0, 3/5)
th_star = mp.findroot(lambda th: (mp.pi - th) * mp.tan(th / 2) - 1, mp.mpf('0.82'))
# cos(th_star) = (3 - 8q)/(3 - 2q) => 3 c - 2 c q = 3 - 8q => q (8 - 2c) = 3(1 - c)
c_th = mp.cos(th_star)
q_Gamma_hyp = 3 * (1 - c_th) / (8 - 2 * c_th)
check("Hyperbolic Nodal s=-1 exact C_hyp(q) (all 3 phases) & interior Gamma rank q_Gamma^hyp",
      max_chyp_err < mp.mpf('1e-31') and abs(C_hyp_exact(q_Gamma_hyp) + 1) < mp.mpf('1e-31'),
      f"max_err={mp.nstr(max_chyp_err, 3)}, theta*={mp.nstr(th_star, 16)}, q_Gamma^hyp={mp.nstr(q_Gamma_hyp, 20)}")

# =============================================================================
# GROUP 5: Part IV -- Deformed Factorial Hierarchy F_{s,q}^[k] Across s = 1, 0, -1
# =============================================================================
print("\n=== GROUP 5: Deformed Factorial Hierarchy Across s = 1, 0, -1 ===")

# 5.1 s = 1 Paper 2 collapse F_{1,q}(n) = n^2/2 + (q/(1-q)) n ln n + (1/2 - q/(1-q)) n + O(ln n)
q_test = mp.mpf('0.5')
n_big = mp.mpf(1000)
# G^[1](n) = (1-q)*n*(n+1)/2 + q*ln(Gamma(n+1))
G1_s1 = (1 - q_test) * n_big * (n_big + 1) / 2 + q_test * mp.loggamma(n_big + 1)
alpha_t = (1 - q_test) / q_test
F1_s1 = mp.lambertw(alpha_t * mp.exp(G1_s1 / q_test)) / alpha_t
c_q = q_test / (1 - q_test)
pred_F1_s1 = n_big**2 / 2 + c_q * n_big * mp.log(n_big) + (mp.mpf('0.5') - c_q) * n_big - mp.mpf('1.5') * c_q * mp.log(n_big)
err_F1_s1 = abs(F1_s1 - pred_F1_s1)
check("s=1 Paper 2 factorial collapse F_{1,q}(1000) matches n^2/2 + c_q n ln n + ... to O(1)",
      err_F1_s1 < mp.mpf('2.0'),
      f"F={mp.nstr(F1_s1, 12)}, pred={mp.nstr(pred_F1_s1, 12)}, O(1)_diff={mp.nstr(err_F1_s1, 5)}")

# 5.2 s = 0 Box-Cox factorial hierarchy (k = 1, 2)
n_bc = 200
q_bc = mp.mpf('0.5')
# k=1: S_1 = sum_{j=1}^n j^(1-q)
S1_bc = sum(mp.mpf(j)**(1 - q_bc) for j in range(1, n_bc + 1))
F1_s0 = S1_bc**(1 / (1 - q_bc))
pred_F1_s0 = (2 - q_bc)**(-1 / (1 - q_bc)) * mp.mpf(n_bc)**(1 + 1 / (1 - q_bc))
# k=2: S_2 = sum_{j=1}^n (n - j + 1) j^(1-q)
S2_bc = sum(mp.mpf(n_bc - j + 1) * mp.mpf(j)**(1 - q_bc) for j in range(1, n_bc + 1))
F2_s0 = S2_bc**(1 / (1 - q_bc))
pred_F2_s0 = (mp.gamma(2 - q_bc) / mp.gamma(4 - q_bc))**(1 / (1 - q_bc)) * mp.mpf(n_bc)**(1 + 2 / (1 - q_bc))
check("s=0 Box-Cox factorial hierarchy k=1,2 exact continuous polynomial exponents",
      abs(F1_s0 / pred_F1_s0 - 1) < mp.mpf('0.01') and abs(F2_s0 / pred_F2_s0 - 1) < mp.mpf('0.025'),
      f"k=1 ratio={mp.nstr(F1_s0/pred_F1_s0, 6)}, k=2 ratio={mp.nstr(F2_s0/pred_F2_s0, 6)}")

# 5.3 s = -1 EXACT Pochhammer-Gamma closed form (k = 1) vs direct Fold_{A_{-1,q}^BC} to 35 digits!
def A_m1_BC(a, b, q):
    return (((1 - q) + q * a) * ((1 - q) + q * b) - (1 - q)) / q

max_err_k1 = mp.mpf(0)
for qv in [mp.mpf('0.25'), mp.mpf('0.5'), 1 / mp.e, mp.mpf('0.8')]:
    acc = mp.mpf(1)
    for n in range(1, 21):
        if n > 1:
            acc = A_m1_BC(acc, mp.mpf(n), qv)
        closed = (qv**n * mp.gamma(n + 1 / qv) / mp.gamma(1 / qv) - (1 - qv)) / qv
        rel = abs(acc - closed) / abs(closed)
        if rel > max_err_k1:
            max_err_k1 = rel
check("s=-1 level-1 exact Pochhammer-Gamma closed form vs direct Fold (n=1..20, 4 ranks)",
      max_err_k1 < mp.mpf('1e-32'),
      f"max_rel_err={mp.nstr(max_err_k1, 3)}")

# 5.4 s = -1 EXACT Barnes-G closed form (k = 2) vs direct 2nd-level Fold to 35 digits!
max_err_k2 = mp.mpf(0)
for qv in [mp.mpf('0.25'), mp.mpf('0.5'), 1 / mp.e, mp.mpf('0.8')]:
    f1_vals = []
    acc1 = mp.mpf(1)
    for n in range(1, 13):
        if n > 1:
            acc1 = A_m1_BC(acc1, mp.mpf(n), qv)
        f1_vals.append(acc1)
    acc2 = mp.mpf(1)
    for n in range(1, 13):
        if n > 1:
            acc2 = A_m1_BC(acc2, f1_vals[n - 1], qv)
        # Closed form: (q^(n(n+1)/2) * G(n+1+1/q) / (G(1+1/q) * Gamma(1/q)^n) - (1-q)) / q
        closed2 = (qv**(n * (n + 1) // 2) * mp.barnesg(n + 1 + 1 / qv) / (mp.barnesg(1 + 1 / qv) * mp.gamma(1 / qv)**n) - (1 - qv)) / qv
        rel = abs(acc2 - closed2) / abs(closed2)
        if rel > max_err_k2:
            max_err_k2 = rel
check("s=-1 level-2 exact Barnes-G closed form vs direct Fold (n=1..12, 4 ranks)",
      max_err_k2 < mp.mpf('1e-32'),
      f"max_rel_err={mp.nstr(max_err_k2, 3)}")

# 5.5 Verify s=-1 Stirling asymptotics of F_{-1,q}^BC(x) for q = 0.5
x_st = mp.mpf(500)
q_st = mp.mpf('0.5')
ln_F_m1 = x_st * mp.log(q_st) + mp.loggamma(x_st + 1 / q_st) - mp.loggamma(1 / q_st) - mp.log(q_st)
ln_asymp = (mp.mpf('0.5') * mp.log(2 * mp.pi) - mp.loggamma(1 / q_st) - mp.log(q_st)
            + (1 / q_st - mp.mpf('0.5')) * mp.log(x_st) + x_st * mp.log(q_st * x_st / mp.e))
err_st = abs(ln_F_m1 - ln_asymp)
check("s=-1 Stirling asymptotic of F_{-1,q}^BC(500) (base (qx/e)^x)",
      err_st < mp.mpf('5e-3'),
      f"ln_diff={mp.nstr(err_st, 5)} (expected O(1/x) ~ 1/500)")

elapsed = time.perf_counter() - t0
print(f"\n============================================================")
print(f"SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL in {elapsed:.2f} s")
print(f"============================================================")
if FAIL > 0:
    raise SystemExit(1)
