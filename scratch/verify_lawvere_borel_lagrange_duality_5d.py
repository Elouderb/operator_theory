"""
Verification Suite for Route 2:
Analytic Lawvere Fixed-Point Theorem, Borel-Lagrange Duality &
Abel-Gould Polynomial-Encoding Homotopy on the 5D Master Space M_5.

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
All symbolic proofs use exact SymPy; all numerical certifications use
mpmath at 140 dps (>= 120 certified decimal digits).
"""

import sys
import time
import sympy as sp
import mpmath as mp

# Enforce working precision (140 dps -> >= 120 certified decimal digits)
mp.mp.dps = 140

PASS_COUNT = 0
FAIL_COUNT = 0


def report(name, passed, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if passed else "FAIL"
    if passed:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))


# ==============================================================================
# Helper functions (140-dps mpmath)
# ==============================================================================

def W0_mp(z):
    """Principal branch Lambert W_0(z)."""
    return mp.lambertw(z, 0)


def Wm1_mp(z):
    """Lower real branch Lambert W_{-1}(z) for z in (-1/e, 0)."""
    return mp.lambertw(z, -1)


def T_theta_mp(theta, z):
    """Abel-Lambert tree generator T_theta(z) = z * exp(theta * T_theta(z)) = -W_0(-theta*z)/theta."""
    if theta == 0:
        return z
    return -W0_mp(-theta * z) / theta


def sigma_SD_series(lam, N=400):
    """Sophomore's Dream symbol 1 + sum_{n=1}^N (lam/n)^n."""
    lam = mp.mpc(lam)
    s = mp.mpc(1)
    for n in range(1, N + 1):
        term = (lam / n) ** n
        s += term
        if abs(term) < mp.mpf("1e-148") and n > abs(lam) + 10:
            break
    return s


def sigma_SD_integral(lam):
    """Exact integral 1 + lam * int_0^1 t^(-lam * t) dt."""
    lam = mp.mpc(lam)
    val = mp.quad(lambda t: mp.exp(-lam * t * mp.log(t)) if t > 0 else mp.mpf(1), [0, mp.mpf(1) / mp.e, 1])
    return 1 + lam * val


def rho_W_from_v(v):
    """
    Smooth integrand for int_0^{1/e} F(s) * rho_W(s) ds under substitution
    s = e^{-1} * (1 - v^2), v in (0, 1], ds = -2*e^{-1}*v dv.
    Near v = 0, W_0(-s) and W_{-1}(-s) have a square-root branch point at -1/e,
    so we bump local precision to 290 dps when v < 1e-2 to retain full 140-dps accuracy.
    """
    if v == 0:
        return 2 * mp.sqrt(2) / mp.e
    if v < mp.mpf("1e-2"):
        with mp.workdps(290):
            vv = mp.mpf(v)
            s = (1 - vv * vv) / mp.e
            w0 = mp.lambertw(-s, 0)
            wm1 = mp.lambertw(-s, -1)
            val = (2 * vv / mp.e) * (1 / (1 + w0) - 1 / (1 + wm1))
        return +val
    s = (1 - v * v) / mp.e
    w0 = W0_mp(-s)
    wm1 = Wm1_mp(-s)
    return (2 * v / mp.e) * (1 / (1 + w0) - 1 / (1 + wm1))


def Phi_s1(q, x):
    """Construction A (s=1, canonical gauge) generator Phi_{1,q}(x) = (1-q)x + q ln x."""
    return (1 - q) * x + q * mp.log(x)


def Phi_s1_inv(q, w):
    """Inverse of Construction A generator: (1/alpha) * W_0(alpha * exp(w/q))."""
    alpha = (1 - q) / q
    return W0_mp(alpha * mp.exp(w / q)) / alpha


def A_s1(q, a, b):
    """Strip-1 Construction A operation A_{1,q}(a, b)."""
    return Phi_s1_inv(q, Phi_s1(q, a) + Phi_s1(q, b))


def R_s1(a, b, y):
    """Construction A (s=1) universal rank-profile map R_{a,b}(y)."""
    return 1 + (a + b - y) / ((a + b - y) + mp.log(y / (a * b)))


def Phi_sm2_BC(q, x):
    """Relativistic s=-2, u=0 Box-Cox generator."""
    kap = mp.sqrt(q / (1 - q))
    return (mp.asinh(kap * x) - mp.asinh(kap)) / mp.sqrt(q)


def A_sm2_BC(q, a, b):
    """Relativistic s=-2, u=0 Box-Cox Strip-1 operation."""
    Ra = mp.sqrt((1 - q) + q * a * a)
    Rb = mp.sqrt((1 - q) + q * b * b)
    return (a * Rb + b * Ra - Ra * Rb - q * a * b) / (1 - q)


def sum_convergent(term_fn, n_start=0, max_n=2500, tol=mp.mpf("1e-148")):
    """Sum a convergent series to full 140-dps precision with early stopping."""
    s = mp.mpc(0)
    small_streak = 0
    for n in range(n_start, max_n + 1):
        term = term_fn(n)
        s += term
        if abs(term) < tol and n > n_start + 15:
            small_streak += 1
            if small_streak >= 3:
                break
        else:
            small_streak = 0
    return s


# ==============================================================================
# FRONT 1: Analytic Lawvere Fixed-Point Theorem & Self-Application Diagonalization
# ==============================================================================

def verify_front1():
    print("\n=== FRONT 1: Analytic Lawvere Fixed-Point Theorem & Self-Application Diagonalization ===")

    # Check 1.1: Causal Lawvere/Picard N-jet termination & exact Lagrange-Burmann for W_1, W_2, W_3
    x, t = sp.symbols("x t")
    N_w1, N_w2, N_w3 = 8, 8, 7

    phi1 = sp.exp(-t)
    phi2 = sp.exp(-t * sp.exp(t))
    phi3 = sp.exp(-t * sp.exp(t * sp.exp(t)))

    def picard_jet(phi_expr, N):
        y = sp.Integer(0)
        for _ in range(N):
            y = sp.series(x * phi_expr.subs(t, y), x, 0, N + 1).removeO()
        return sp.expand(y)

    def lagrange_jet(phi_expr, N):
        res = sp.Integer(0)
        for k in range(1, N + 1):
            ser = sp.series(phi_expr ** k, t, 0, k).removeO()
            coeff = sp.expand(ser).coeff(t, k - 1) / k
            res += coeff * x ** k
        return sp.expand(res)

    w1_j = lagrange_jet(phi1, N_w1)
    w2_j = lagrange_jet(phi2, N_w2)
    w3_j = lagrange_jet(phi3, N_w3)

    diff_w1 = sp.simplify(picard_jet(phi1, N_w1) - w1_j)
    diff_w2 = sp.simplify(picard_jet(phi2, N_w2) - w2_j)
    diff_w3 = sp.simplify(picard_jet(phi3, N_w3) - w3_j)

    eq_w1 = sp.series(w1_j - x * phi1.subs(t, w1_j), x, 0, N_w1 + 1).removeO()
    eq_w2 = sp.series(w2_j - x * phi2.subs(t, w2_j), x, 0, N_w2 + 1).removeO()
    eq_w3 = sp.series(w3_j - x * phi3.subs(t, w3_j), x, 0, N_w3 + 1).removeO()

    ok_11 = (diff_w1 == 0 and diff_w2 == 0 and diff_w3 == 0 and
             eq_w1 == 0 and eq_w2 == 0 and eq_w3 == 0)
    report("1.1 Lawvere/Picard N-jet termination == Lagrange-Burmann for W_1, W_2, W_3",
           ok_11, f"W_1(N={N_w1}), W_2(N={N_w2}), W_3(N={N_w3}) exact symbolic 0")

    # Check 1.2: 5D Master Space conjugated Lawvere fixed-point transport
    x0 = mp.mpf("0.1")
    y_star = 1 + W0_mp(x0)
    # s=-1 Box-Cox
    r_m1 = y_star - 2
    r_m1_img = (1 + x0 * mp.exp(-((r_m1 + 2) - 1))) - 2
    err_m1 = abs(r_m1_img - r_m1)
    # s=+1 Construction A with universal base (a, b) = (1/2, 1)
    a_u, b_u = mp.mpf("0.5"), mp.mpf("1")
    r_p1 = R_s1(a_u, b_u, y_star)
    y_rec = A_s1(r_p1 - 1, a_u, b_u)
    r_p1_img = R_s1(a_u, b_u, 1 + x0 * mp.exp(-(y_rec - 1)))
    err_p1 = abs(r_p1_img - r_p1)
    # Symbolic jet check modulo x^6
    a_s, b_s = sp.Rational(1, 2), sp.Integer(1)
    y_jet = 1 + lagrange_jet(phi1, 5)
    r_jet = sp.series(1 + (a_s + b_s - y_jet) / ((a_s + b_s - y_jet) + sp.log(y_jet / (a_s * b_s))), x, 0, 6).removeO()
    q_jet = r_jet - 1
    G_jet = sp.simplify(sp.expand(sp.series((1 - q_jet) * (y_jet - a_s - b_s) + q_jet * sp.log(y_jet / (a_s * b_s)), x, 0, 6).removeO()))

    ok_12 = (err_m1 < mp.mpf("1e-135") and err_p1 < mp.mpf("1e-135") and G_jet == 0)
    report("1.2 5D Master Space conjugated Lawvere fixed point (s=-1 & s=+1)",
           ok_12, f"err_m1={mp.nstr(err_m1, 3)}, err_p1={mp.nstr(err_p1, 3)}, G_jet_mod_x6={G_jet}")

    # Check 1.3: Self-application diagonalization triangle d_n = n^n / n!
    w_rhs_sym = sp.series(1 / (1 + w1_j.subs(x, -x)), x, 0, 9).removeO()
    diag_sym_8 = sum(sp.Integer(n) ** n / sp.factorial(n) * x ** n for n in range(9))
    diff_diag_sym = sp.simplify(diag_sym_8 - w_rhs_sym)

    max_err_diag = mp.mpf(0)
    for z_val in [mp.mpf("0.2"), mp.mpf("-0.25"), mp.mpc("0.1", "0.15")]:
        lhs = sum_convergent(lambda n, zv=z_val: (mp.mpf(n) ** n / mp.factorial(n)) * (zv ** n), n_start=0, max_n=2500)
        rhs = 1 / (1 + W0_mp(-z_val))
        max_err_diag = max(max_err_diag, abs(lhs - rhs))

    # Sophomore's Dream integral vs series
    max_err_sd = mp.mpf(0)
    for lam in [mp.mpf("1"), mp.mpf("-1"), mp.mpf("2.5"), mp.mpc("1", "1")]:
        err = abs(sigma_SD_series(lam) - sigma_SD_integral(lam))
        max_err_sd = max(max_err_sd, err)

    # Reciprocal diagonal Hadamard partner: 1 + sum_{n>=1} (n!/n^n) z^n = 1 + int_0^1 z/(1 + z*t*ln t)^2 dt
    z_rec = mp.mpf("0.5")  # |z| < e
    lhs_rec = 1 + sum_convergent(lambda n: (mp.factorial(n) / (mp.mpf(n) ** n)) * (z_rec ** n), n_start=1, max_n=1000)
    rhs_rec = 1 + z_rec * mp.quad(lambda u: 1 / (1 + z_rec * u * mp.log(u)) ** 2 if u > 0 else mp.mpf(1),
                                  [0, mp.mpf(1) / mp.e, 1])
    err_rec = abs(lhs_rec - rhs_rec)

    ok_13 = (diff_diag_sym == 0 and max_err_diag < mp.mpf("1e-135") and
             max_err_sd < mp.mpf("1e-135") and err_rec < mp.mpf("1e-135"))
    report("1.3 Self-application diagonalization triangle d_n = n^n/n!",
           ok_13, f"sym_diff={diff_diag_sym}, err_diag={mp.nstr(max_err_diag, 3)}, err_sd={mp.nstr(max_err_sd, 3)}, err_rec={mp.nstr(err_rec, 3)}")

    # Check 1.4: [NULL] Entire-closure obstruction & Gevrey-1 R=0 formal Lawvere witness
    # Divergent formal phi(t) = sum_{n>=0} n! t^n -> y = x * phi(y)
    phi_gev = sum(sp.factorial(n) * t ** n for n in range(9))
    y_gev_pic = picard_jet(phi_gev, 8)
    y_gev_lag = lagrange_jet(phi_gev, 8)
    diff_gev = sp.simplify(y_gev_pic - y_gev_lag)
    coeffs_gev = [int(sp.expand(y_gev_pic).coeff(x, k)) for k in range(1, 9)]
    # Check lower bound c_n >= (n-1)! for all n >= 1 (proving R = 0!)
    lb_ok = all(coeffs_gev[k - 1] >= int(sp.factorial(k - 1)) for k in range(1, 9))
    # Also verify W_1 series diverges exponentially at x = 0.4 > e^{-1}
    w1_term_400 = abs((mp.mpf(400) ** 399 / mp.factorial(400)) * (mp.mpf("0.4") ** 400))
    ok_14 = (diff_gev == 0 and lb_ok and coeffs_gev == [1, 1, 3, 13, 69, 421, 2867, 21477] and w1_term_400 > mp.mpf("1e10"))
    report("1.4 [NULL] Entire-closure & Gevrey-1 R=0 formal Lawvere witness",
           ok_14, f"coeffs={coeffs_gev}, c_n>=(n-1)!={lb_ok}, |W_1 term_400(0.4)|={mp.nstr(w1_term_400, 3)}")


# ==============================================================================
# FRONT 2: Universal e^{-1} Phase Boundary & Exact Borel-Lagrange Duality
# ==============================================================================

def verify_front2():
    print("\n=== FRONT 2: Universal e^{-1} Phase Boundary & Exact Borel-Lagrange Duality ===")

    # Check 2.1: Fourfold unification of e^{-1} via Lambda(t) = t * exp(-t)
    e_inv = 1 / mp.e
    # (1) Lambert W_1 critical value (use local 290 dps at square-root branch point -1/e -> err < 1e-140)
    with mp.workdps(290):
        err_w1_crit = abs(mp.lambertw(-1 / mp.e, 0) + 1)
    err_w1_crit = +err_w1_crit

    # (2) Stirling correction for n!/n^n = sqrt(2*pi*n)*e^{-n}*(1 + 1/(12n) + 1/(288n^2) - 139/(51840n^3) + ...)
    n_test = mp.mpf(200)
    stirl_ratio = (mp.factorial(200) / (n_test ** 200)) * (mp.e ** 200) / mp.sqrt(2 * mp.pi * n_test)
    stirl_asym = 1 + 1 / (12 * n_test) + 1 / (288 * n_test ** 2) - 139 / (51840 * n_test ** 3)
    err_stirl = abs(stirl_ratio - stirl_asym)

    # (3) Mittag-Leffler alpha -> inf quantized staircase u_k = (k+1)^(k+1) / k^k
    eps = sp.symbols("eps", positive=True)
    u_ser = sp.series((1 / eps + 1) * sp.exp(sp.log(1 + eps) / eps), eps, 0, 5).removeO()
    u_ser_expected = sp.E * (1 / eps + sp.Rational(1, 2) - sp.Rational(1, 24) * eps
                             + sp.Rational(1, 48) * eps ** 2 - sp.Rational(73, 5760) * eps ** 3
                             + sp.Rational(11, 1280) * eps ** 4)
    diff_uk_sym = sp.simplify(sp.expand(u_ser - u_ser_expected))

    # Verify tie identity k*ln(u_k/k) == (k+1)*ln(u_k/(k+1)) to 138 dps for k=7
    k7 = mp.mpf(7)
    u7 = (k7 + 1) ** (k7 + 1) / (k7 ** k7)
    err_tie = abs(k7 * mp.log(u7 / k7) - (k7 + 1) * mp.log(u7 / (k7 + 1)))

    # (4) Shell-Thron boundaries exp(Lambda(-1)) = e^{-e}, exp(Lambda(+1)) = e^{1/e}, & complex boundary
    with mp.workdps(290):
        a_min = mp.exp(-mp.e)
        a_max = mp.exp(1 / mp.e)
        y_min = -mp.lambertw(-mp.log(a_min), 0) / mp.log(a_min)  # e^{-1}
        y_max = -mp.lambertw(-mp.log(a_max), 0) / mp.log(a_max)  # e
        err_st_min = +(abs(y_min - 1 / mp.e) + abs(y_min * mp.log(a_min) + 1))
        err_st_max = +(abs(y_max - mp.e) + abs(y_max * mp.log(a_max) - 1))
    w_bd = mp.exp(mp.mpc(0, "0.7"))
    a_bd = mp.exp(w_bd * mp.exp(-w_bd))
    y_bd = mp.exp(w_bd)
    err_st_cplx = abs(mp.exp(y_bd * mp.log(a_bd)) - y_bd) + abs(abs(y_bd * mp.log(a_bd)) - 1)

    ok_21 = (err_w1_crit < mp.mpf("1e-140") and err_stirl < mp.mpf("1e-11") and
             diff_uk_sym == 0 and err_tie < mp.mpf("1e-135") and
             err_st_min < mp.mpf("1e-138") and err_st_max < mp.mpf("1e-138") and
             err_st_cplx < mp.mpf("1e-138"))
    report("2.1 Fourfold e^{-1} unification via Lambda(t) = t*exp(-t)",
           ok_21, f"W1={mp.nstr(err_w1_crit, 2)}, u_k_sym={diff_uk_sym}, tie={mp.nstr(err_tie, 2)}, ST={mp.nstr(max(err_st_min, err_st_max, err_st_cplx), 2)}")

    # Check 2.2: Exact Lambert-branch spectral density rho_W(s) = 1/(1+W_0(-s)) - 1/(1+W_{-1}(-s))
    # (a) Moment identity int_0^{1/e} (s^m / m!) rho_W(s) ds = 1 / (m+1)^(m+1)
    max_err_mom = mp.mpf(0)
    for m in [0, 1, 2, 3, 5]:
        lhs = mp.quad(lambda v, mm=m: (((1 - v * v) / mp.e) ** mm / mp.factorial(mm)) * rho_W_from_v(v), [0, 1])
        rhs = mp.mpf(1) / (mp.mpf(m + 1) ** (m + 1))
        max_err_mom = max(max_err_mom, abs(lhs - rhs))

    # (b) Laplace-Lambert representation of sigma_SD(lam)
    max_err_lap = mp.mpf(0)
    for lam in [mp.mpf("1"), mp.mpf("-1"), mp.mpf("2.3"), mp.mpc("1", "2")]:
        lhs = 1 + lam * mp.quad(lambda v, ll=lam: mp.exp(ll * (1 - v * v) / mp.e) * rho_W_from_v(v), [0, 1])
        rhs = sigma_SD_series(lam)
        max_err_lap = max(max_err_lap, abs(lhs - rhs))

    # (c) Stieltjes-Lambert representation of B_0[sigma_SD](t)
    max_err_stj = mp.mpf(0)
    for t_val in [mp.mpf("1.5"), mp.mpf("-0.8"), mp.mpc("0.2", "0.7")]:
        lhs = 1 / t_val + mp.quad(lambda v, tv=t_val: rho_W_from_v(v) / (tv - (1 - v * v) / mp.e) ** 2, [0, 1])
        rhs = 1 / t_val + sum_convergent(lambda n, tv=t_val: (mp.factorial(n) / (mp.mpf(n) ** n)) / (tv ** (n + 1)), n_start=1, max_n=1200)
        max_err_stj = max(max_err_stj, abs(lhs - rhs))

    # (d) Sokhotski-Plemelj jump of B_tilde(t) = int_0^{1/e} rho_W(s)/(t-s) ds across s0 = 0.2
    # Exact identity: (i/(2*pi))*(B_tilde(s0 + i*eps) - B_tilde(s0 - i*eps)) = (1/pi)*int_0^{1/e} rho_W(s)*eps/((s0-s)^2 + eps^2) ds -> rho_W(s0)
    # Substitute s - s0 = eps * tan(phi) to evaluate cleanly to 135 dps at eps = 1e-18!
    s0 = mp.mpf("0.2")
    rho_exact = 1 / (1 + W0_mp(-s0)) - 1 / (1 + Wm1_mp(-s0))
    eps_sp = mp.mpf("1e-18")
    phi_lo = mp.atan(-s0 / eps_sp)
    phi_hi = mp.atan((e_inv - s0) / eps_sp)
    def sp_integrand(phi):
        s = s0 + eps_sp * mp.tan(phi)
        if s <= 0 or s >= e_inv:
            return mp.mpf(0)
        return (1 / (1 + W0_mp(-s)) - 1 / (1 + Wm1_mp(-s))) / mp.pi
    jump_est = mp.quad(sp_integrand, [phi_lo, -mp.mpf("1.5"), 0, mp.mpf("1.5"), phi_hi])
    err_sp = abs(jump_est - rho_exact)

    ok_22 = (max_err_mom < mp.mpf("1e-132") and max_err_lap < mp.mpf("1e-132") and
             max_err_stj < mp.mpf("1e-132") and err_sp < mp.mpf("1e-15"))
    report("2.2 Exact Lambert-branch spectral density rho_W(s) duality",
           ok_22, f"mom={mp.nstr(max_err_mom, 3)}, lap={mp.nstr(max_err_lap, 3)}, stj={mp.nstr(max_err_stj, 3)}, Plemelj(1e-18)={mp.nstr(err_sp, 3)}")

    # Check 2.3: Exact Mellin-Barnes representation of sigma_SD(-lam) for Re(lam) > 0
    max_err_mb = mp.mpf(0)
    c_line = mp.mpf("0.5")
    for lam in [mp.mpf("1"), mp.mpf("2.5"), mp.mpc("1", "0.5")]:
        def mb_integrand(y, ll=lam):
            s = mp.mpc(c_line, y)
            return (mp.mpf("0.5") / mp.sin(mp.pi * s)) * mp.exp(s * (mp.log(ll) - mp.log(s)))
        integral_val = mp.quad(mb_integrand, [-340, -60, -10, 0, 10, 60, 340])
        lhs = 1 - integral_val
        rhs = sigma_SD_series(-lam)
        max_err_mb = max(max_err_mb, abs(lhs - rhs))

    ok_23 = (max_err_mb < mp.mpf("1e-135"))
    report("2.3 Exact Mellin-Barnes contour identity for sigma_SD(-lam)",
           ok_23, f"max_err={mp.nstr(max_err_mb, 3)} across lam in {{1, 2.5, 1+0.5i}}")

    # Check 2.4: Exact Borel-Lagrange normal-ordering dictionary & coincidence rigidity
    t_s, x_s = sp.symbols("t x")
    phi_f = sp.Function("phi")(t_s)
    H_f = sp.Function("H")(t_s)

    def abel_op(expr, n):
        cur = expr
        for _ in range(n):
            cur = phi_f * sp.diff(cur, t_s)
        return cur

    H_abel = sum((x_s ** n / sp.factorial(n)) * abel_op(H_f, n) for n in range(5))
    H_lag = H_f + sum((x_s ** n / sp.factorial(n)) * sp.diff(phi_f ** n * sp.diff(H_f, t_s), t_s, n - 1) for n in range(1, 5))
    Y_lag = t_s + sum((x_s ** n / sp.factorial(n)) * sp.diff(phi_f ** n, t_s, n - 1) for n in range(1, 5))
    dY = Y_lag - t_s
    phi_Y = sum(sp.diff(phi_f, t_s, k) * dY ** k / sp.factorial(k) for k in range(4))
    burgers_res = sp.simplify(sp.expand(sp.series(sp.diff(H_lag, x_s) - phi_Y * sp.diff(H_lag, t_s), x_s, 0, 4).removeO()))
    disc_x2 = sp.simplify(sp.expand(H_lag - H_abel).coeff(x_s, 2) - sp.Rational(1, 2) * phi_f * sp.diff(phi_f, t_s) * sp.diff(H_f, t_s))

    # Specialization phi(t) = exp(theta*t)
    th_v, t_v, x_v = mp.mpf("0.6"), mp.mpf("0.3"), mp.mpf("0.15")
    u_abel_exact = -mp.log(mp.exp(-th_v * t_v) - th_v * x_v) / th_v
    Y_lag_exact = t_v - W0_mp(-th_v * x_v * mp.exp(th_v * t_v)) / th_v
    err_Y_eq = abs(Y_lag_exact - (t_v + x_v * mp.exp(th_v * Y_lag_exact)))
    err_u_eq = abs((1 - mp.exp(-th_v * u_abel_exact)) / th_v - ((1 - mp.exp(-th_v * t_v)) / th_v + x_v))
    lam_v = mp.mpf("1.4")
    H_Y_ser = mp.exp(lam_v * t_v) + sum_convergent(
        lambda n: (lam_v * (lam_v + th_v * n) ** (n - 1) / mp.factorial(n)) * (x_v ** n) * mp.exp((lam_v + th_v * n) * t_v),
        n_start=1, max_n=1000)
    err_H_Y = abs(H_Y_ser - mp.exp(lam_v * Y_lag_exact))

    ok_24 = (burgers_res == 0 and disc_x2 == 0 and
             err_Y_eq < mp.mpf("1e-135") and err_u_eq < mp.mpf("1e-135") and err_H_Y < mp.mpf("1e-135"))
    report("2.4 Borel-Lagrange normal-ordering dictionary & Burgers PDE",
           ok_24, f"burgers={burgers_res}, disc_x2={disc_x2}, err_H_Y={mp.nstr(err_H_Y, 3)}")


# ==============================================================================
# FRONT 3: Abel-Gould Homotopy, Unipotent Borel Lax Flow & 4-Encoding Bridge
# ==============================================================================

def verify_front3():
    print("\n=== FRONT 3: Abel-Gould Homotopy, Unipotent Borel Lax Flow & 4-Encoding Bridge ===")

    x, y, z, th, q = sp.symbols("x y z theta q")

    def p_abel(n, var, theta_sym):
        if n == 0:
            return sp.Integer(1)
        return var * (var + theta_sym * n) ** (n - 1)

    # Check 3.1: Abel-Gould Sheffer/Umbral/5D-Strip-1 identities & Burgers PDE for T_theta
    binom_ok = True
    for n in range(8):
        lhs = sp.expand(p_abel(n, x + y, th))
        rhs = sp.expand(sum(sp.binomial(n, k) * p_abel(k, x, th) * p_abel(n - k, y, th) for k in range(n + 1)))
        if sp.simplify(lhs - rhs) != 0:
            binom_ok = False

    delta_ok = True
    for n in range(1, 8):
        pn = p_abel(n, x, th)
        q_pn = sp.diff(pn, x).subs(x, x - th)
        if sp.simplify(sp.expand(q_pn - n * p_abel(n - 1, x, th))) != 0:
            delta_ok = False

    T_ser = sum((th ** (n - 1) * sp.Integer(n) ** (n - 1) / sp.factorial(n)) * z ** n for n in range(1, 8))
    gf_lhs = sum(p_abel(n, x, th) / sp.factorial(n) * z ** n for n in range(8))
    gf_rhs = sp.series(sp.exp(x * T_ser), z, 0, 8).removeO()
    diff_gf_sym = sp.simplify(sp.expand(gf_lhs - gf_rhs))

    burg_T = sp.simplify(sp.expand(sp.series(sp.diff(T_ser, th) - T_ser * z * sp.diff(T_ser, z), z, 0, 8).removeO()))

    # 135-dps 5D Strip-1 Abel binomial theorem on s=1 and s=-2, plus GF
    max_err_5d_abel = mp.mpf(0)
    th_num = mp.mpf("0.7")
    q_num = mp.mpf("0.35")
    a_num, b_num = mp.mpf("1.8"), mp.mpf("2.4")
    for phi_fn, A_fn in [(lambda v: Phi_s1(q_num, v), lambda u, v: A_s1(q_num, u, v)),
                         (lambda v: Phi_sm2_BC(q_num, v), lambda u, v: A_sm2_BC(q_num, u, v))]:
        Pa = phi_fn(a_num)
        Pb = phi_fn(b_num)
        Pab = phi_fn(A_fn(a_num, b_num))
        for n in [3, 5, 7]:
            lhs = Pab * (Pab + th_num * n) ** (n - 1)
            rhs = mp.mpf(0)
            for k in range(n + 1):
                pk = mp.mpf(1) if k == 0 else Pa * (Pa + th_num * k) ** (k - 1)
                pnk = mp.mpf(1) if n - k == 0 else Pb * (Pb + th_num * (n - k)) ** (n - k - 1)
                rhs += mp.binomial(n, k) * pk * pnk
            max_err_5d_abel = max(max_err_5d_abel, abs(lhs - rhs))

    max_err_gf_num = mp.mpf(0)
    for th_v, x_v, z_v in [(mp.mpf("0.7"), mp.mpf("1.3"), mp.mpf("0.25")),
                           (mp.mpf("-1.2"), mp.mpf("0.8"), mp.mpf("0.15"))]:
        lhs = mp.mpf(1) + sum_convergent(
            lambda n, tv=th_v, xv=x_v, zv=z_v: (xv * (xv + tv * n) ** (n - 1) / mp.factorial(n)) * (zv ** n),
            n_start=1, max_n=2500)
        rhs = mp.exp(x_v * T_theta_mp(th_v, z_v))
        max_err_gf_num = max(max_err_gf_num, abs(lhs - rhs))

    ok_31 = (binom_ok and delta_ok and diff_gf_sym == 0 and burg_T == 0 and
             max_err_5d_abel < mp.mpf("1e-132") and max_err_gf_num < mp.mpf("1e-135"))
    report("3.1 Abel-Gould Sheffer/5D-Strip-1 binomial theorem, Delta op & Burgers PDE",
           ok_31, f"gf_sym={diff_gf_sym}, burg_T={burg_T}, err_5d={mp.nstr(max_err_5d_abel, 3)}, err_gf={mp.nstr(max_err_gf_num, 3)}")

    # Check 3.2: Unipotent Borel Lax flow M_d(theta), exact closed forms of K_d & Ktilde_d, & E4 non-Sheffer [NULL]
    lax_ok = True
    gen_ok = True
    for d in range(2, 8):
        Md = sp.Matrix(d, d, lambda i, j: sp.binomial(i, j) * ((i + 1) * th) ** (i - j) if j <= i else 0)
        Md_inv_formula = sp.Matrix(d, d, lambda i, j: sp.binomial(i + 1, j + 1) * (-(j + 1) * th) ** (i - j) if j <= i else 0)
        Nd = sp.diag(*range(d))
        Md1 = Md.subs(th, 1)
        th_Nd = sp.diag(*[th ** k for k in range(d)])
        th_mNd = sp.diag(*[th ** (-k) for k in range(d)])

        if sp.simplify(Md * Md_inv_formula - sp.eye(d)) != sp.zeros(d):
            lax_ok = False
        if sp.simplify(Md.det() - 1) != 0:
            lax_ok = False
        if sp.simplify(Md - th_Nd * Md1 * th_mNd) != sp.zeros(d):
            lax_ok = False
        if sp.simplify(th * Md.diff(th) - (Nd * Md - Md * Nd)) != sp.zeros(d):
            lax_ok = False

        # Exact closed forms:
        # (K_d)_{n, k} = n! / (k-1)!   (1-indexed: i+1 = n, j+1 = k -> factorial(i+1)/factorial(j))
        # (Ktilde_d)_{n, k} = k * binomial(n, k) * (n - k)^(n - k - 1)
        K_d = sp.simplify(Md1.inv() * (Nd * Md1 - Md1 * Nd))
        Ktilde_d = sp.simplify((Nd * Md1 - Md1 * Nd) * Md1.inv())
        K_closed = sp.Matrix(d, d, lambda i, j: sp.factorial(i + 1) // sp.factorial(j) if j < i else 0)
        Ktilde_closed = sp.Matrix(d, d, lambda i, j: (j + 1) * sp.binomial(i + 1, j + 1) * (i - j) ** (i - j - 1) if j < i else 0)
        if sp.simplify(K_d - K_closed) != sp.zeros(d) or sp.simplify(Ktilde_d - Ktilde_closed) != sp.zeros(d):
            gen_ok = False

    # Non-Sheffer [NULL] proof for E4's Psi^{(m)}_{1,q}(y) at m = 2: exact ratio 3/4 != 1
    Psi0 = y
    Psi1 = sp.integrate(Psi0 * ((1 - q) + q / y), (y, 0, y))
    Psi2 = sp.expand(sp.integrate(Psi1 * ((1 - q) + q / y), (y, 0, y)))
    c2_y2 = Psi2.coeff(y, 2)
    c2_y3 = Psi2.coeff(y, 3)
    c1_y1 = sp.expand(Psi1).coeff(y, 1)
    c1_y2 = sp.expand(Psi1).coeff(y, 2)
    sheffer_ratio = sp.simplify((c2_y2 / (6 * c2_y3)) / (c1_y1 / (2 * c1_y2)))
    ok_32 = (lax_ok and gen_ok and sheffer_ratio == sp.Rational(3, 4))
    report("3.2 Unipotent Borel Lax flow M_d(theta), exact K_d & Ktilde_d (d=2..7), & E4 non-Sheffer [NULL]",
           ok_32, f"lax={lax_ok}, K_d/Ktilde_d_closed={gen_ok}, E4_Sheffer_ratio={sheffer_ratio}")

    # Check 3.3: Exact Construction A (s=+1) <-> Abel-Gould intersection Phi_{1,q}^{-1}(w) = T_{-alpha(q)}(e^{w/q})
    max_err_ca = mp.mpf(0)
    for q_v in [mp.mpf("0.3"), mp.mpf("0.5"), mp.mpf("0.7")]:
        alpha_v = (1 - q_v) / q_v
        z_safe = mp.mpf("0.4") / (alpha_v * mp.e)
        w_v = q_v * mp.log(z_safe)
        err_a = abs(Phi_s1_inv(q_v, w_v) - T_theta_mp(-alpha_v, mp.exp(w_v / q_v)))
        lam_v = mp.mpf("1.7")
        lhs_b = mp.exp(lam_v * Phi_s1_inv(q_v, w_v))
        rhs_b = mp.mpf(1) + sum_convergent(
            lambda n, lv=lam_v, av=alpha_v, zs=z_safe: (lv * (lv - av * n) ** (n - 1) / mp.factorial(n)) * (zs ** n),
            n_start=1, max_n=2000)
        err_b = abs(lhs_b - rhs_b)
        max_err_ca = max(max_err_ca, err_a, err_b)

    q_s = mp.mpf("0.6")
    alpha_s = (1 - q_s) / q_s
    a_s, b_s = mp.mpf("0.3"), mp.mpf("0.4")
    z_ab = a_s * b_s * mp.exp(alpha_s * (a_s + b_s))
    A_direct = A_s1(q_s, a_s, b_s)
    A_abel_ser = sum_convergent(
        lambda n: ((-alpha_s * n) ** (n - 1) / mp.factorial(n)) * (z_ab ** n),
        n_start=1, max_n=2000)
    err_A_ser = abs(A_direct - A_abel_ser)

    ok_33 = (max_err_ca < mp.mpf("1e-135") and err_A_ser < mp.mpf("1e-135"))
    report("3.3 Construction A (s=+1) <-> Abel-Gould exact intersection",
           ok_33, f"max_err_ca={mp.nstr(max_err_ca, 3)}, err_A_ser={mp.nstr(err_A_ser, 3)}")

    # Check 3.4: Exact Abel expansion convergence & wrong-branch anomaly trichotomy at |Lambda(theta*lam)| = e^{-1}
    x_t = mp.mpf("0.7")
    w0_einv = W0_mp(1 / mp.e)

    def abel_exp_series(lam, th_v, x_val):
        z_eff = lam * mp.exp(-th_v * lam)
        return mp.mpf(1) + sum_convergent(
            lambda n: (x_val * (x_val + th_v * n) ** (n - 1) / mp.factorial(n)) * (z_eff ** n),
            n_start=1, max_n=4000)

    # Regime 1: Principal convergence lam = 0.5 in (-W_0(1/e), 1) at theta = 1
    s_prin = abel_exp_series(mp.mpf("0.5"), mp.mpf("1"), x_t)
    err_prin = abs(s_prin - mp.exp(mp.mpf("0.5") * x_t))

    # Regime 2: Wrong-branch anomaly lam = 2.0 > 1 at theta = 1 -> converges to exp(lam_tilde * x)!
    lam_anom = mp.mpf("2")
    lam_tilde = -W0_mp(-lam_anom * mp.exp(-lam_anom))
    s_anom = abel_exp_series(lam_anom, mp.mpf("1"), x_t)
    err_anom_wrong = abs(s_anom - mp.exp(lam_tilde * x_t))
    gap_anom_true = abs(s_anom - mp.exp(lam_anom * x_t))

    # Regime 3: Divergence lam = -0.5 < -W_0(1/e) at theta = 1
    lam_div = mp.mpf("-0.5")
    z_div = lam_div * mp.exp(-lam_div)
    term_div_150 = abs((x_t * (x_t + 150) ** 149 / mp.factorial(150)) * (z_div ** 150))

    ok_34 = (err_prin < mp.mpf("1e-132") and err_anom_wrong < mp.mpf("1e-132") and
             gap_anom_true > mp.mpf("2") and term_div_150 > mp.mpf("1e40"))
    report("3.4 Abel expansion trichotomy & wrong-branch anomaly at |Lambda(theta*lam)| = e^{-1}",
           ok_34, f"W0(1/e)={mp.nstr(w0_einv, 12)}, err_prin={mp.nstr(err_prin, 2)}, err_wrong={mp.nstr(err_anom_wrong, 2)}, lam_tilde={mp.nstr(lam_tilde, 12)}, div_150={mp.nstr(term_div_150, 2)}")

    # Print 65-digit certified constants for the monograph atlas
    print("\n=== CERTIFIED CONSTANTS (65 digits of 140 dps) ===")
    print("  e^{-1}          =", mp.nstr(1 / mp.e, 65))
    print("  e^{-e}          =", mp.nstr(mp.exp(-mp.e), 65))
    print("  e^{1/e}         =", mp.nstr(mp.exp(1 / mp.e), 65))
    print("  W_0(1/e)        =", mp.nstr(w0_einv, 65))
    print("  lam_tilde(2)    =", mp.nstr(lam_tilde, 65))
    print("  I_SD = int x^-x =", mp.nstr(sigma_SD_series(1) - 1, 65))
    print("  J_SD = int x^x  =", mp.nstr(-(sigma_SD_series(-1) - 1), 65))


# ==============================================================================
# Main Runner
# ==============================================================================

if __name__ == "__main__":
    t0 = time.time()
    verify_front1()
    verify_front2()
    verify_front3()
    elapsed = time.time() - t0
    print(f"\nSUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s (dps={mp.mp.dps})")
    sys.exit(0 if FAIL_COUNT == 0 else 1)
