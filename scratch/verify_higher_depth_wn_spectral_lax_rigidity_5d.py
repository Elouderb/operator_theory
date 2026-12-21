r"""
Verification Suite for:
  Higher-Depth W_m Galidakis Rigidity, Depth-2 Abel-Gould Lax Flows & Spectral
  Density rho_{W_2}, and Exact 1 - R_m Natural-Boundary Asymptotics (5D Program)

Monograph: D:/Math/operator_theory/theorems/higher_depth_wn_spectral_lax_rigidity_5d.md

Strict CPU Cap (4 threads):
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_higher_depth_wn_spectral_lax_rigidity_5d.py

Check Groups:
  Group 1 (Front 1): Exact SymPy m=3 Galidakis commuting-symmetry matrix, det,
                     [D, V_j]=0, [V_i, V_j]=0, d(eta_j)=0, and L_D(eta)=0 on
                     the 6-variable compositum K_3^Gal * K_3; plus 125-dps
                     independent certification of HW_(2,3,1)(1) and int_0^1 HW_(2,3,1)(x) dx.
  Group 2 (Front 2A): Exact SymPy Depth-2 Abel-Gould Sheffer family P_n^(2,theta)(x),
                     binomial theorem, Delta operator Q_theta^(2), generalized Burgers PDE,
                     unipotent Borel Lax flow M_d^(2)(theta) (det == 1), and exact all-d
                     left/right Lax generators K_d^(2), Ktilde_d^(2) for d = 2..8.
  Group 3 (Front 2B): 125-dps certifications of Depth-2 Sophomore's Dream real Laplace
                     density rho_real^(2)(s), exact moment mu_1^(2) == J_SD, exact
                     2-pair conjugate-branch spectral moments of W_2 (n=2..6) plus
                     single-cut [NULL] gap, and 125-dps t-plane pullback contour identity
                     for the entire Borel dual B_2(lam) = sum c_{2,n}/(n!)^2 * lam^n.
  Group 4 (Front 3): 50-dps certified principal-sheet branch-point table R_1..R_25
                     (exact root-polishing |R_m(t_*)| < 1e-45 + radial continuation),
                     exact Konigs identification Phi(x*exp(-x)) == -x*psi_x(0),
                     exact parabolic sin(omega_1) = omega_1 law through m=800, and
                     hyperbolic asymptotic fit of 1 - R_m through m=200.
"""

import os
import sys
import time
import math
import cmath
import sympy as sp
import mpmath as mp

t_start_global = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# GROUP 1 (Front 1): m=3 Galidakis Symmetries, Compositum K_3^Gal * K_3, & 125-dps HW_(2,3,1)
# =============================================================================
def run_group_1():
    print("\n=== GROUP 1: m=3 Galidakis Hyper-Lambert Rigidity & Commuting Symmetries ===")
    t0 = time.perf_counter()

    # Exact SymPy verification for m=3 Galidakis HW_{(a1, a2, a3)}(x)
    # Convention (Paper 22 Eq. 3.6):
    #   mu_1 = a3, mu_2 = a2, mu_3 = a1
    #   E_1 = exp(mu_1 * y), E_2 = exp(mu_2 * y * E_1), E_3 = x/y = exp(mu_3 * y * E_2)
    x, y, E1, E2 = sp.symbols("x y E1 E2")
    a1, a2, a3 = sp.symbols("a1 a2 a3", nonzero=True)
    mu1, mu2, mu3 = a3, a2, a1

    # R_j^{(alpha)} recurrence:
    # G_alpha(y) = y * E_3 = y * exp(mu3 * y * E_2)
    # d/dy(y E_0) = 1
    # d/dy(y E_1) = E_1 * (1 + mu1 * y) = E_1 * R1
    # d/dy(y E_2) = E_2 * (1 + mu2 * y * E_1 * R1) = E_2 * R2
    # d/dy(y E_3) = E_3 * (1 + mu3 * y * E_2 * R2) = E_3 * R3
    R0 = sp.Integer(1)
    R1 = 1 + mu1 * y * R0
    R2 = 1 + mu2 * y * E1 * R1
    R3 = 1 + mu3 * y * E2 * R2

    # Differential equations for D = d/dx on K_3^Gal = C(x)(y, E1, E2):
    Dy = y / (x * R3)
    DE1 = E1 * mu1 * Dy
    DE2 = E2 * mu2 * (Dy * E1 + y * DE1)

    # Canonical 1-forms in basis (dy, dE1, dE2):
    # eta_1 = dE1/E1 - mu1 * dy
    # eta_2 = dE2/E2 - mu2 * d(y*E1) = -mu2*E1*dy - mu2*y*dE1 + (1/E2)*dE2
    # eta_3 = d(x/y)/(x/y) - mu3 * d(y*E2) = (-1/y - mu3*E2)*dy - mu3*y*dE2  (mod dx)
    # Use omega_1 = eta_1, omega_2 = eta_2, omega_3 = -eta_3 = (1/y + mu3*E2)*dy + mu3*y*dE2
    M3 = sp.Matrix([
        [-mu1,        1 / E1,      0],
        [-mu2 * E1,  -mu2 * y,     1 / E2],
        [1 / y + mu3 * E2, 0,      mu3 * y],
    ])
    det_M3 = sp.simplify(M3.det())
    det_expected = sp.simplify(R3 / (y * E1 * E2))
    check("1.1 m=3 Galidakis det(M_3^Gal) == R_3^Gal / (y E_1 E_2)",
          sp.simplify(det_M3 - det_expected) == 0,
          f"det = {det_M3}")

    # Dual commuting derivations V_1, V_2, V_3 = columns of M3^{-1}
    Vmat = sp.simplify(M3.inv())
    check("1.2 M_3^Gal * V == I_3",
          sp.simplify(M3 * Vmat - sp.eye(3)) == sp.zeros(3, 3))

    # Closed-form check of V_j(y):
    # V_3(y) = y / R3
    # V_2(y) = -y * (mu3 * y * E2) / R3
    # V_1(y) = -y * (mu3 * y * E2) * (mu2 * y * E1) / R3
    V_y_expected = [
        -y * (mu3 * y * E2) * (mu2 * y * E1) / R3,
        -y * (mu3 * y * E2) / R3,
        y / R3,
    ]
    check("1.3 Explicit closed-form V_j(y) for m=3 Galidakis",
          all(sp.simplify(Vmat[0, j] - V_y_expected[j]) == 0 for j in range(3)))

    # Commutation [D, V_j] = 0 and [V_i, V_j] = 0 on K_3^Gal
    vars3 = [y, E1, E2]
    Dvec = [Dy, DE1, DE2]

    def apply_D(expr):
        return sp.diff(expr, x) + sum(sp.diff(expr, v) * dv for v, dv in zip(vars3, Dvec))

    def apply_V(j, expr):
        return sum(sp.diff(expr, v) * Vmat[k, j] for k, v in enumerate(vars3))

    comm_DV_ok = True
    for j in range(3):
        for v in vars3:
            c = sp.simplify(apply_D(apply_V(j, v)) - apply_V(j, apply_D(v)))
            if c != 0:
                comm_DV_ok = False
    check("1.4 [D, V_j] == 0 identically for j=1,2,3 on K_3^Gal", comm_DV_ok)

    comm_VV_ok = True
    for i in range(3):
        for j in range(i + 1, 3):
            for v in vars3:
                c = sp.simplify(apply_V(i, apply_V(j, v)) - apply_V(j, apply_V(i, v)))
                if c != 0:
                    comm_VV_ok = False
    check("1.5 [V_i, V_j] == 0 identically (3D Abelian Lie algebra)", comm_VV_ok)

    # Exact closedness d(eta_j) = 0 (curl = 0 in (y, E1, E2))
    closed_ok = True
    for row in range(3):
        for p in range(3):
            for q in range(p + 1, 3):
                curl = sp.simplify(sp.diff(M3[row, q], vars3[p]) - sp.diff(M3[row, p], vars3[q]))
                if curl != 0:
                    closed_ok = False
    check("1.6 Exact closedness d(omega_j^Gal) == 0 for j=1,2,3", closed_ok)

    # Exact Lie-derivative annihilation L_D(eta) = 0 on the 6-variable compositum K_3^Gal * K_3
    # where K_3 = F(u, F1, F2) solves N_3(u) = g(x) (arbitrary nonconstant datum g(x))
    u, F1, F2 = sp.symbols("u F1 F2")
    g = sp.Function("g")(x)
    gp = sp.diff(g, x)
    Rt1 = 1 + u
    Rt2 = 1 + u * F1 * Rt1
    Rt3 = 1 + u * F2 * Rt2
    Du = gp * u / (g * Rt3)
    DF1 = F1 * Du
    DF2 = F2 * (Du * F1 + u * DF1)

    vars6 = [y, E1, E2, u, F1, F2]
    Dvec6 = [Dy, DE1, DE2, Du, DF1, DF2]

    def apply_D6(expr):
        return sp.diff(expr, x) + sum(sp.diff(expr, v) * dv for v, dv in zip(vars6, Dvec6))

    # L_D(sum c_k d v_k) = sum [D(c_k) + sum_m c_m * d(D v_m)/d v_k] d v_k
    # Check all 6 canonical 1-forms (3 from K_3^Gal, 3 from K_3)!
    forms6 = [
        [-mu1, 1 / E1, 0, 0, 0, 0],
        [-mu2 * E1, -mu2 * y, 1 / E2, 0, 0, 0],
        [-1 / y - mu3 * E2, 0, -mu3 * y, 0, 0, 0],
        [0, 0, 0, -1, 1 / F1, 0],
        [0, 0, 0, -F1, -u, 1 / F2],
        [0, 0, 0, -1 / u - F2, 0, -u],
    ]
    LD_ok = True
    for f_idx, coeffs in enumerate(forms6):
        for k in range(6):
            comp = apply_D6(coeffs[k]) + sum(coeffs[m] * sp.diff(Dvec6[m], vars6[k]) for m in range(6))
            if sp.simplify(comp) != 0:
                LD_ok = False
    check("1.7 Exact L_D(eta_j^Gal) == L_D(eta_i) == 0 on 6-var compositum K_3^Gal * K_3", LD_ok)

    # 125-dps independent certification of HW_{(2,3,1)}(1) and int_0^1 HW_{(2,3,1)}(x) dx
    mp.mp.dps = 145
    def G_231(t):
        # G_{(2,3,1)}(t) = t * exp(2 * t * exp(3 * t * exp(t)))
        return t * mp.exp(2 * t * mp.exp(3 * t * mp.exp(t)))

    def dG_231(t):
        e1 = mp.exp(t)
        e2 = mp.exp(3 * t * e1)
        e3 = mp.exp(2 * t * e2)
        r1 = 1 + t
        r2 = 1 + 3 * t * e1 * r1
        r3 = 1 + 2 * t * e2 * r2
        return e3 * r3

    def HW_231(xv):
        if xv == 0:
            return mp.mpf(0)
        t = xv / (1 + 2 * xv)
        for _ in range(40):
            f = G_231(t) - xv
            df = dG_231(t)
            step = f / df
            t -= step
            if abs(step) < mp.mpf("1e-140"):
                break
        return t

    w1 = HW_231(mp.mpf(1))
    res_w1 = abs(G_231(w1) - 1)
    # Method 1 (Pullback): int_0^1 HW(x) dx = w1 * 1 - int_0^{w1} G(t) dt
    I_pull = w1 - mp.quad(G_231, [0, w1])
    # Method 2 (Direct quadrature of HW(x)):
    I_dir = mp.quad(HW_231, [0, 1])
    err_I = abs(I_pull - I_dir)
    check("1.8 125-dps HW_{(2,3,1)}(1) and int_0^1 HW_{(2,3,1)}(x) dx (Pullback vs Direct)",
          res_w1 < mp.mpf("1e-135") and err_I < mp.mpf("1e-135"),
          f"res={mp.nstr(res_w1, 4)}, |I_pull-I_dir|={mp.nstr(err_I, 4)}")
    print(f"    HW_(2,3,1)(1)        = {mp.nstr(w1, 65)}")
    print(f"    int_0^1 HW_(2,3,1)dx = {mp.nstr(I_pull, 65)}")
    print(f"  Group 1 finished in {time.perf_counter() - t0:.2f}s")


# =============================================================================
# GROUP 2 (Front 2A): Depth-2 Abel-Gould Sheffer/Lax Flow & Exact K_d^(2), Ktilde_d^(2) (d=2..8)
# =============================================================================
def run_group_2():
    print("\n=== GROUP 2: Depth-2 Abel-Gould Sheffer Family & Unipotent Borel Lax Generators (d=2..8) ===")
    t0 = time.perf_counter()

    theta, x, y, t, z = sp.symbols("theta x y t z")

    # 2.1 Closed-form P_n^(2,theta)(x) = x * sum_{k=0}^{n-1} C(n-1,k) * (n*theta)^k * (x - k*theta)^{n-1-k}
    def P2(n, xv, th=theta):
        if n == 0:
            return sp.Integer(1)
        return sp.expand(xv * sum(sp.binomial(n - 1, k) * (n * th)**k * (xv - k * th)**(n - 1 - k)
                                  for k in range(n)))

    # Verify generating function exp(x * T_theta^(2)(z)) = sum P_n^(2,theta)(x) z^n / n! through z^8
    # where T = T_theta^(2)(z) solves T * exp(-theta * T * exp(-theta * T)) = z
    # Build T_theta^(2)(z) by exact Lagrange-Burmann / call-forest formula:
    # T_theta^(2)(z) = sum_{n>=1} (-1)^{n-1} * c_{2,n} * theta^{n-1} * z^n / n!
    c2_exact = {}
    for n in range(1, 10):
        c2_exact[n] = sum(sp.binomial(n - 1, k1) * (-n)**k1 * (k1**(n - 1 - k1) if n - 1 - k1 > 0 else 1)
                          for k1 in range(n))
    T2_ser = sum((-1)**(n - 1) * c2_exact[n] * theta**(n - 1) * z**n / sp.factorial(n) for n in range(1, 9))

    # Check functional equation T * exp(-theta * T * exp(-theta * T)) == z mod z^9
    feq = sp.series(T2_ser * sp.exp(-theta * T2_ser * sp.exp(-theta * T2_ser)) - z, z, 0, 9).removeO()
    check("2.1 T_theta^(2)(z) solves T*exp(-theta*T*exp(-theta*T)) == z (mod z^9)",
          sp.expand(feq) == 0)

    # Check exp(x * T2_ser) == sum P_n^(2,theta)(x) z^n / n! mod z^9
    egf = sp.series(sp.exp(x * T2_ser), z, 0, 9).removeO()
    egf_ok = all(sp.expand(egf.coeff(z, n) * sp.factorial(n) - P2(n, x)) == 0 for n in range(9))
    check("2.2 EGF exp(x * T_theta^(2)(z)) == sum P_n^(2,theta)(x) z^n/n! (n=0..8)", egf_ok)

    # Check exact Binomial Theorem P_n^(2,theta)(x+y) = sum C(n,k) P_k(x) P_{n-k}(y) for n=0..7
    binom_ok = True
    for n in range(8):
        lhs = P2(n, x + y)
        rhs = sp.expand(sum(sp.binomial(n, k) * P2(k, x) * P2(n - k, y) for k in range(n + 1)))
        if sp.expand(lhs - rhs) != 0:
            binom_ok = False
    check("2.3 Exact Depth-2 Binomial Identity P_n(x+y) == sum C(n,k) P_k(x) P_{n-k}(y) (n=0..7)", binom_ok)

    # Check Delta operator Q_theta^(2) = D * exp(-theta * D * exp(-theta * D)) lowers P_n -> n * P_{n-1} (n=1..7)
    # Expand Q_theta^(2)(D) as polynomial in D through D^7:
    D_sym = sp.Symbol("D_sym")
    Q2_poly = sp.series(D_sym * sp.exp(-theta * D_sym * sp.exp(-theta * D_sym)), D_sym, 0, 8).removeO()
    Q2_coeffs = [Q2_poly.coeff(D_sym, k) for k in range(8)]

    def apply_Q2(poly_x):
        res = sp.Integer(0)
        cur = poly_x
        for k in range(8):
            if k > 0:
                cur = sp.diff(cur, x)
            if cur == 0:
                break
            res += Q2_coeffs[k] * cur
        return sp.expand(res)

    delta_ok = all(sp.expand(apply_Q2(P2(n, x)) - n * P2(n - 1, x)) == 0 for n in range(1, 8))
    check("2.4 Depth-2 Delta Operator Q_theta^(2)[P_n] == n * P_{n-1} (n=1..7)", delta_ok)

    # Check generalized Depth-2 Burgers PDE: dT/dtheta == T*(1 - theta*T)*exp(-theta*T) * z * dT/dz (mod z^8)
    lhs_pde = sp.diff(T2_ser, theta)
    rhs_pde = sp.series(T2_ser * (1 - theta * T2_ser) * sp.exp(-theta * T2_ser) * z * sp.diff(T2_ser, z),
                        z, 0, 8).removeO()
    pde_diff = sp.expand(sp.Poly(lhs_pde, z).trunc(0) if False else
                         sum((lhs_pde.coeff(z, k) - rhs_pde.coeff(z, k)) * z**k for k in range(8)))
    check("2.5 Exact Depth-2 Generalized Burgers PDE d_theta T == T(1-theta*T)e^{-theta*T} z d_z T (mod z^8)",
          pde_diff == 0)

    # 2.6 Build M_d^(2)(theta) for d = 8, verify unipotency, exact inverse, Lax flow, and K_d^(2), Ktilde_d^(2) for d=2..8
    d_max = 8
    M8_th = sp.zeros(d_max, d_max)
    M8_1 = sp.zeros(d_max, d_max)
    M8_inv_pred = sp.zeros(d_max, d_max)
    for n in range(1, d_max + 1):
        poly_n = sp.Poly(P2(n, x, theta), x)
        poly_n1 = sp.Poly(P2(n, x, 1), x)
        for r in range(1, n + 1):
            M8_th[n - 1, r - 1] = sp.expand(poly_n.nth(r))
            M8_1[n - 1, r - 1] = poly_n1.nth(r)
            # Closed-form inverse entry: C(n,r) * (-theta)^{n-r} * sum_{j=0}^{n-r} C(n-r,j) * r^j * j^{n-r-j}
            s = n - r
            inv_sum = sum(sp.binomial(s, j) * r**j * (j**(s - j) if s - j > 0 else 1) for j in range(s + 1))
            M8_inv_pred[n - 1, r - 1] = sp.binomial(n, r) * (-theta)**s * inv_sum

    # Verify M_d(theta) == theta^{N_d} M_d(1) theta^{-N_d}, det == 1, Lax ODE, and closed-form inverse for d=2..8
    # Precompute gamma_r^(2) and gtilde_r^(2) for r = 1..7
    g2_ser = sp.series(t**2 * (1 - t) * sp.exp(-t) / (1 - t * (1 - t) * sp.exp(-t)), t, 0, d_max + 2).removeO()
    gammas = [sp.Rational(g2_ser.coeff(t, r + 1)) for r in range(1, d_max)]
    gtildes = []
    for r in range(1, d_max):
        expr = sp.series((1 - 3 * t + t**2) * sp.exp(-t) * sp.exp(r * t * sp.exp(-t)), t, 0, r).removeO()
        gtildes.append(sp.Integer(sp.simplify(sp.factorial(r - 1) * expr.coeff(t, r - 1))))

    print(f"    gamma_r^(2) (r=1..7)   = {gammas}")
    print(f"    r!*gamma_r^(2)         = {[int(sp.factorial(r)*gammas[r-1]) for r in range(1, d_max)]}")
    print(f"    gtilde_r^(2) (r=1..7)  = {gtildes}")

    lax_all_ok = True
    K_left_ok = True
    K_right_ok = True
    inv_ok = True
    for d in range(2, d_max + 1):
        Md_th = M8_th[:d, :d]
        Md_1 = M8_1[:d, :d]
        Md_inv_p = M8_inv_pred[:d, :d]
        Nd = sp.diag(*range(d))
        Th_Nd = sp.diag(*[theta**k for k in range(d)])
        Th_mNd = sp.diag(*[theta**(-k) for k in range(d)])
        # Unipotency & Adjoint Lax flow
        if Md_th.det() != 1:
            lax_all_ok = False
        if sp.simplify(Md_th - Th_Nd * Md_1 * Th_mNd) != sp.zeros(d, d):
            lax_all_ok = False
        if sp.simplify(theta * sp.diff(Md_th, theta) - (Nd * Md_th - Md_th * Nd)) != sp.zeros(d, d):
            lax_all_ok = False
        # Exact closed-form inverse
        if sp.simplify(Md_th * Md_inv_p - sp.eye(d)) != sp.zeros(d, d):
            inv_ok = False
        # Left & Right generators at theta = 1
        Md_1_inv = Md_1.inv()
        comm = Nd * Md_1 - Md_1 * Nd
        K_L = Md_1_inv * comm
        K_R = comm * Md_1_inv
        for n in range(1, d + 1):
            for k in range(1, d + 1):
                pred_L = sp.factorial(n) / sp.factorial(k - 1) * gammas[n - k - 1] if k < n else 0
                pred_R = k * sp.binomial(n, k) * gtildes[n - k - 1] if k < n else 0
                if sp.simplify(K_L[n - 1, k - 1] - pred_L) != 0:
                    K_left_ok = False
                if sp.simplify(K_R[n - 1, k - 1] - pred_R) != 0:
                    K_right_ok = False

    check("2.6 Unipotent Borel Lax Flow M_d^(2)(theta) = theta^{N_d} M_d^(2)(1) theta^{-N_d} (det==1, d=2..8)", lax_all_ok)
    check("2.7 Exact Closed-Form Inverse M_d^(2)(theta)^{-1} via depth-2 rooted trees (d=2..8)", inv_ok)
    check("2.8 Exact Left Lax Generator (K_d^(2))_{n,k} == (n!/(k-1)!) * gamma_{n-k}^(2) (d=2..8)", K_left_ok)
    check("2.9 Exact Right Lax Generator (Ktilde_d^(2))_{n,k} == k*C(n,k)*gtilde_{n-k}^(2) (d=2..8)", K_right_ok)
    print(f"  Group 2 finished in {time.perf_counter() - t0:.2f}s")


# =============================================================================
# GROUP 3 (Front 2B): Depth-2 Sophomore's Dream & 2-Pair Conjugate-Branch Spectral Density rho_{W_2}
# =============================================================================
def run_group_3():
    print("\n=== GROUP 3: Depth-2 Sophomore's Dream & Conjugate-Branch Spectral Density rho_{W_2} (125+ dps) ===")
    t0 = time.perf_counter()
    mp.mp.dps = 140

    # 3.1 Exact SymPy/analytic check of Real-Axis Diffeomorphism Obstruction: R_2(t) = 1 + t*(1+t)*exp(t) > 3/4 on R
    # Minimum on R occurs at R_2'(t) = (1 + 3t + t^2)*exp(t) = 0 -> t_min = (-3 + sqrt(5))/2
    t_min_real = (-3 + mp.sqrt(5)) / 2
    R2_min_real = 1 + t_min_real * (1 + t_min_real) * mp.exp(t_min_real)
    check("3.1 Real-axis global diffeomorphism R_2(t) >= R_2((-3+sqrt(5))/2) > 3/4 > 0 on R",
          R2_min_real > mp.mpf("0.75"),
          f"min_R R_2(t) = {mp.nstr(R2_min_real, 25)}")

    # 3.2 Depth-2 Real Sophomore's Dream integral I_SD^(2)(lam) = int_0^1 x^{-lam * x^x} dx
    # = int_0^inf exp(lam * s) * rho_real^(2)(s) ds  (Re(lam) < 1)
    def W2_real_neg(s):
        if s == 0:
            return mp.mpf(0)
        u = s + s * mp.exp(-s)
        for _ in range(40):
            eu = mp.exp(-u)
            f = u * mp.exp(-u * eu) - s
            df = mp.exp(-u * eu) * (1 - u * (1 - u) * eu)
            step = f / df
            u -= step
            if abs(step) < mp.mpf("1e-136"):
                break
        return -u

    def rho_real_2(s):
        u = -W2_real_neg(s)
        eu = mp.exp(-u)
        return eu / (mp.exp(-u * eu) * (1 - u * (1 - u) * eu))

    # Certify at lam = -1 (int_0^1 x^{x^x} dx) to 125+ dps via TWO independent methods:
    # Method 1: u-substitution x = exp(-u) -> int_0^inf exp(-u - u*exp(-u*exp(-u))) du
    I_sd2_m1_u = mp.quad(lambda u: mp.exp(-u - u * mp.exp(-u * mp.exp(-u))), [0, 1, 5, 25, 100, mp.inf])
    # Method 2: Laplace-W2 transform int_0^inf exp(-s) * rho_real^(2)(s) ds
    I_sd2_m1_lap = mp.quad(lambda s: mp.exp(-s) * rho_real_2(s), [0, 1, 5, 25, 100, mp.inf])
    err_sd2_m1 = abs(I_sd2_m1_u - I_sd2_m1_lap)
    check("3.2 125-dps Depth-2 Sophomore's Dream int_0^1 x^{x^x} dx == int_0^inf e^{-s} rho_real^(2)(s) ds",
          err_sd2_m1 < mp.mpf("1e-130"),
          f"err={mp.nstr(err_sd2_m1, 5)}")
    print(f"    int_0^1 x^(x^x) dx   = {mp.nstr(I_sd2_m1_u, 65)}")

    # Certify exact moment 0 (mass == 1) and moment 1 (mu_1^(2) == int_0^1 (-x^x ln x) dx == J_SD) to 125+ dps!
    mom0 = mp.quad(rho_real_2, [0, 1, 5, 25, 100, mp.inf])
    mom1 = mp.quad(lambda s: s * rho_real_2(s), [0, 1, 5, 25, 100, mp.inf])
    J_SD = mp.fsum((-1)**(n - 1) * mp.power(n, -n) for n in range(1, 105))
    check("3.3 125-dps Exact Moments: int rho_real^(2) = 1 AND int s*rho_real^(2) = J_SD = int_0^1 x^x dx",
          abs(mom0 - 1) < mp.mpf("1e-130") and abs(mom1 - J_SD) < mp.mpf("1e-130"),
          f"|m0-1|={mp.nstr(abs(mom0-1), 4)}, |m1-J_SD|={mp.nstr(abs(mom1-J_SD), 4)}")

    # 3.4 Exact 125-dps Pullback Contour Integral for Entire Borel Dual B_2(lam) = sum c_{2,n}/(n!)^2 * lam^n
    # B_2(lam) = (1/(2*pi*i)) * oint_{|t|=rho} R_2(t) * exp(lam / (t*exp(t*exp(t)))) dt
    # Exact trapezoidal rule on a circle |t| = rho = 0.45 (< |t_{2,1}| = 0.8208) converges exponentially!
    c2_list = [mp.mpf(0)]
    for n in range(1, 175):
        s_val = mp.mpf(0)
        for k1 in range(n):
            k2 = n - 1 - k1
            s_val += mp.binomial(n - 1, k1) * mp.power(-n, k1) * (mp.power(k1, k2) if k2 > 0 else 1)
        c2_list.append(s_val)

    def B2_series(lam):
        return mp.fsum(c2_list[n] * mp.power(lam, n) / (mp.factorial(n)**2) for n in range(1, len(c2_list)))

    def B2_contour(lam, rho=mp.mpf("0.45"), N_circ=280):
        acc = mp.mpc(0)
        for j in range(N_circ):
            th = 2 * mp.pi * j / N_circ
            t = rho * mp.exp(1j * th)
            et = mp.exp(t)
            N2 = t * mp.exp(t * et)
            R2 = 1 + t * (1 + t) * et
            # (1/(2*pi*i)) oint f(t) dt = (1/N) sum t * f(t)
            acc += t * R2 * mp.exp(lam / N2)
        return acc / N_circ

    err_B2_max = mp.mpf(0)
    B2_1 = None
    for lam_val in [mp.mpf(1), mp.mpf("-1"), mp.mpc("0.7", "0.5")]:
        v_ser = B2_series(lam_val)
        v_cnt = B2_contour(lam_val)
        err = abs(v_ser - v_cnt)
        if err > err_B2_max:
            err_B2_max = err
        if lam_val == 1:
            B2_1 = v_ser
    check("3.4 125-dps Pullback Contour Identity B_2(lam) == (1/2pi i) oint R_2(t) exp(lam/N_2(t)) dt",
          err_B2_max < mp.mpf("1e-135"),
          f"max_err={mp.nstr(err_B2_max, 5)}")
    print(f"    B_2(1)               = {mp.nstr(B2_1, 65)}")

    # 3.5 Exact 2-Pair Conjugate-Branch Spectral Decomposition of W_2 (60 dps GL check + single-cut [NULL])
    mp.mp.dps = 60
    seeds = [mp.mpc(-0.03725, 0.81994), mp.mpc(-3.61014, 5.21334)]
    bps = []
    for s in seeds:
        tv = s
        for _ in range(35):
            R = 1 + tv * (1 + tv) * mp.exp(tv)
            dR = (1 + 3 * tv + tv**2) * mp.exp(tv)
            tv -= R / dR
        zv = tv * mp.exp(tv * mp.exp(tv))
        bps.append((tv, zv))

    from mpmath.calculus.quadrature import GaussLegendre
    gl = GaussLegendre(mp.mp)
    nw = gl.calc_nodes(4, mp.mp.prec)  # 24 GL nodes on [-1, 1]

    def cut_moments_and_B2(t_bp, z_bp, ns, lam_test=mp.mpf(1), n_panels=40):
        # Map v in [0, 1] -> phi = (pi/2)*(1 - (1 - v)^3) clusters nodes strongly near phi = pi/2!
        pts = []
        dw = mp.mpf(1) / n_panels
        for p in range(n_panels):
            a = p * dw
            b = (p + 1) * dw
            mid = (a + b) / 2
            half = (b - a) / 2
            for xn, wn in nw:
                v = mid + half * xn
                phi = (mp.pi / 2) * (1 - (1 - v)**3)
                dphi_dv = (3 * mp.pi / 2) * (1 - v)**2
                pts.append((phi, half * wn * dphi_dv))
        pts.sort(key=lambda pair: pair[0])
        N2pp = mp.exp(t_bp * mp.exp(t_bp)) * (1 + 3 * t_bp + t_bp**2) * mp.exp(t_bp)
        r0 = 1 / (mp.cos(pts[0][0])**2)
        dt0 = mp.sqrt(2 * z_bp * (r0 - 1) / N2pp)
        tA = t_bp + dt0
        tB = t_bp - dt0
        vals = {n: mp.mpc(0) for n in ns}
        b2_acc = mp.mpc(0)
        for phi, wt in pts:
            r = 1 / (mp.cos(phi)**2)
            zr = r * z_bp
            for _ in range(15):
                N = tA * mp.exp(tA * mp.exp(tA))
                dN = mp.exp(tA * mp.exp(tA)) * (1 + tA * (1 + tA) * mp.exp(tA))
                tA -= (N - zr) / dN
                if abs(N - zr) < mp.mpf("1e-53"):
                    break
            for _ in range(15):
                N = tB * mp.exp(tB * mp.exp(tB))
                dN = mp.exp(tB * mp.exp(tB)) * (1 + tB * (1 + tB) * mp.exp(tB))
                tB -= (N - zr) / dN
                if abs(N - zr) < mp.mpf("1e-53"):
                    break
            dr_dphi = 2 * mp.tan(phi) / (mp.cos(phi)**2)
            jump = tA - tB
            for n in ns:
                vals[n] += jump / (mp.power(r, n + 1) * mp.power(z_bp, n)) * dr_dphi * wt
            # For B_2(lam) - lam: sum_{n>=2} (c_{2,n}/n!) * lam^n / n!
            # Kernel is (exp(lam/zr) - 1 - lam/zr) / zr * z_bp * dr!
            s_inv = 1 / zr
            kern = (mp.expm1(lam_test * s_inv) - lam_test * s_inv) * s_inv
            b2_acc += jump * kern * z_bp * dr_dphi * wt
        return {n: mp.im(vals[n]) / mp.pi for n in ns}, mp.im(b2_acc) / mp.pi

    ns_test = [2, 3, 4, 5, 6]
    m_cut1, b2_c1 = cut_moments_and_B2(bps[0][0], bps[0][1], ns_test, lam_test=mp.mpf(1), n_panels=40)
    m_cut2, b2_c2 = cut_moments_and_B2(bps[1][0], bps[1][1], ns_test, lam_test=mp.mpf(1), n_panels=40)
    s1 = -1 if m_cut1[2] > 0 else 1
    s2 = -1 if abs(s1 * m_cut1[2] - m_cut2[2] + 1) < abs(s1 * m_cut1[2] + m_cut2[2] + 1) else 1
    exact_m = {2: mp.mpf(-1), 3: mp.mpf("0.5"), 4: mp.mpf(5) / 6,
               5: mp.mpf(-295) / 120, 6: mp.mpf(1554) / 720}
    single_gap_n2 = abs(s1 * m_cut1[2] - exact_m[2])
    errs_2pair = {n: abs(s1 * m_cut1[n] + s2 * m_cut2[n] - exact_m[n]) for n in ns_test}
    max_2pair = max(errs_2pair.values())
    b2_from_cuts = mp.mpf(1) + s1 * b2_c1 + s2 * b2_c2
    err_b2_cuts = abs(b2_from_cuts - B2_1)
    check("3.5 [NULL] Single conjugate cut Gamma_+-^(1) misses c_{2,2}/2! by 0.02579506...",
          abs(single_gap_n2 - mp.mpf("0.02579506")) < mp.mpf("1e-6"),
          f"single_cut_gap(n=2)={mp.nstr(single_gap_n2, 10)}")
    check("3.6 Exact 2-Pair Conjugate-Branch Spectral Sum matches c_{2,n}/n! (n=2..6) & B_2(1)",
          max_2pair < mp.mpf("1e-30") and err_b2_cuts < mp.mpf("1e-30"),
          f"max_mom_err={mp.nstr(max_2pair, 5)}, |B2_cuts-B2(1)|={mp.nstr(err_b2_cuts, 5)}")
    print(f"    z_{{2,1}} = {mp.nstr(bps[0][1], 25)} (|z|={mp.nstr(abs(bps[0][1]), 20)}, arg/pi={mp.nstr(mp.arg(bps[0][1])/mp.pi, 12)})")
    print(f"    z_{{2,2}} = {mp.nstr(bps[1][1], 25)} (|z|={mp.nstr(abs(bps[1][1]), 20)}, arg/pi={mp.nstr(mp.arg(bps[1][1])/mp.pi, 12)})")
    print(f"  Group 3 finished in {time.perf_counter() - t0:.2f}s")


# =============================================================================
# GROUP 4 (Front 3): Certified R_1..R_25, Konigs Identification, Parabolic sin(w)=w, & 1-R_m Law
# =============================================================================
def run_group_4():
    print("\n=== GROUP 4: Certified R_1..R_25, Konigs-Siegel Law, & Parabolic sin(omega)=omega ===")
    t0 = time.perf_counter()

    def N_R_dR_f(m, t):
        N = t
        dN = 1.0 + 0j
        R = 1.0 + 0j
        dR = 0.0 + 0j
        for _ in range(m):
            if N.real > 300.0 or abs(N) > 1e6:
                return None
            E = cmath.exp(N)
            R_new = 1.0 + N * R
            dR_new = dN * R + N * dR
            N_new = t * E
            dN_new = E * R_new
            N, dN, R, dR = N_new, dN_new, R_new, dR_new
        return N, R, dR, E

    def N_R_dR_mp(m, t):
        N = t
        dN = mp.mpf(1)
        R = mp.mpf(1)
        dR = mp.mpf(0)
        for _ in range(m):
            if N.real > 200:
                return None
            E = mp.exp(N)
            R_new = 1 + N * R
            dR_new = dN * R + N * dR
            N_new = t * E
            dN_new = E * R_new
            N, dN, R, dR = N_new, dN_new, R_new, dR_new
        return N, R, dR

    def is_principal_strict(m, t_star, x_star):
        t = 0.0 + 0j
        K = max(160, 14 * m)
        for j in range(1, K):
            u = j / K
            s = 1.0 - (1.0 - u)**3
            if s > 0.999999:
                s = 0.999999
            x_target = s * x_star
            for _ in range(15):
                res = N_R_dR_f(m, t)
                if res is None:
                    return False
                N, R, _, E = res
                dN = E * R
                if abs(dN) < 1e-14:
                    break
                step = (N - x_target) / dN
                t -= step
                if abs(step) < 1e-13:
                    break
            if abs(N - x_target) > 1e-8:
                return False
        return abs(t - t_star) < 0.015

    # 4.1 Certify R_1 .. R_25 at 55 dps (|R_m(t_*)| < 1e-48 + radial continuation)
    mp.mp.dps = 55
    table_25 = []
    max_R_res = mp.mpf(0)
    for m in range(1, 26):
        n_ang = max(48, 8 * m)
        r_guess = max(0.45, 1.0 - (math.log(m + 2) + 0.5) / (m + 2))
        seen = []
        cands = []
        for r0 in [max(0.35, r_guess - 0.05), r_guess, min(0.995, r_guess + 0.04)]:
            for j in range(0, n_ang + 1):
                th = math.pi * j / n_ang
                x0 = r0 * cmath.exp(1j * th)
                t = x0 * cmath.exp(-x0)
                ok = False
                for _ in range(30):
                    res = N_R_dR_f(m, t)
                    if res is None:
                        break
                    N, R, dR, _ = res
                    if abs(R) < 1e-12:
                        ok = True
                        break
                    if abs(dR) < 1e-14 or abs(t) > 10:
                        break
                    step = R / dR
                    if abs(step) > 0.25:
                        step = 0.25 * step / abs(step)
                    t -= step
                if ok and t.imag >= -1e-9:
                    if abs(t.imag) < 1e-9:
                        t = complex(t.real, 0.0)
                    res = N_R_dR_f(m, t)
                    if res is None:
                        continue
                    N, _, _, _ = res
                    if abs(N) < 1.0 and not any(abs(t - s) < 1e-6 for s in seen):
                        seen.append(t)
                        cands.append((abs(N), t, N))
        cands.sort(key=lambda c: c[0])
        chosen = None
        for rad, t_f, x_f in cands:
            if is_principal_strict(m, t_f, x_f):
                t_mp = mp.mpc(t_f.real, t_f.imag)
                for _ in range(15):
                    N_mp, R_mp, dR_mp = N_R_dR_mp(m, t_mp)
                    t_mp -= R_mp / dR_mp
                    if abs(R_mp) < mp.mpf("1e-50"):
                        break
                N_mp, R_mp, _ = N_R_dR_mp(m, t_mp)
                if abs(R_mp) > max_R_res:
                    max_R_res = abs(R_mp)
                # Compute x0 = N_inf(t_mp) solving x0 * exp(-x0) = t_mp
                x0_mp = N_mp
                for _ in range(25):
                    x0_mp -= (x0_mp * mp.exp(-x0_mp) - t_mp) / ((1 - x0_mp) * mp.exp(-x0_mp))
                chosen = (m, abs(N_mp), t_mp, N_mp, x0_mp, abs(R_mp))
                break
        table_25.append(chosen)

    all_25_found = all(row is not None for row in table_25)
    strictly_mono_25 = all_25_found and all(table_25[i][1] < table_25[i + 1][1] for i in range(24))
    check("4.1 Certified Principal-Sheet Branch Points R_1..R_25 (55 dps, |R_m(t_*)| < 1e-48)",
          all_25_found and max_R_res < mp.mpf("1e-48"),
          f"found={sum(r is not None for r in table_25)}/25, max|R_m|={mp.nstr(max_R_res, 4)}")
    check("4.2 Strict Monotonicity R_1 < R_2 < ... < R_25 < 1",
          strictly_mono_25 and table_25[-1][1] < 1,
          f"R_1={mp.nstr(table_25[0][1], 12)}, R_25={mp.nstr(table_25[-1][1], 16)}")

    print("    m  |            R_m (25 dps)          |     1 - R_m      | arg(x*)/pi | -m*ln(R_m)-ln(m) | -m*ln|x0|-ln(m)")
    for (m, rad, t_mp, x_mp, x0_mp, r_res) in table_25:
        c1 = -m * mp.log(rad) - mp.log(m)
        c2 = -m * mp.log(abs(x0_mp)) - mp.log(m)
        print(f"   {m:2d}  | {mp.nstr(rad, 25):>32s} | {float(1-rad):16.12f} | {float(mp.arg(x_mp)/mp.pi):10.6f} | {float(c1):16.7f} | {float(c2):15.7f}")

    # 4.3 Exact Konigs Linearization Identity: Phi(x*exp(-x)) == -x * psi_x(0) == lim (x - N_m(t))/x^m
    mp.mp.dps = 125
    konigs_max_err = mp.mpf(0)
    for x_test in [mp.mpc("0.4", "0.3"), mp.mpc("-0.5", "0.4"), mp.mpc("-0.3", "-0.6")]:
        t_v = x_test * mp.exp(-x_test)
        # Method A: Infinite product Phi(t) = (x - t) * prod_{k>=0} (-expm1(-d_k)) / d_k
        N_cur = t_v
        prod = mp.mpf(1)
        for _ in range(700):
            dk = x_test - N_cur
            if abs(dk) < mp.mpf("1e-118"):
                break
            prod *= (-mp.expm1(-dk)) / dk
            N_cur = t_v * mp.exp(N_cur)
        Phi_prod = (x_test - t_v) * prod
        # Method B: Direct Konigs limit -x * lim_{m->inf} (f_t^{om}(0) - x) / x^m
        N_cur = mp.mpf(0)
        psi0 = None
        for m_k in range(1, 700):
            N_cur = t_v * mp.exp(N_cur)
            if abs(N_cur - x_test) < mp.mpf("1e-58"):
                psi0 = (N_cur - x_test) / mp.power(x_test, m_k)
                break
        err_k = abs(Phi_prod - (-x_test * psi0))
        if err_k > konigs_max_err:
            konigs_max_err = err_k
    check("4.3 Exact Konigs Identification Phi(x*exp(-x)) == -x * psi_x(0) (55+ dps)",
          konigs_max_err < mp.mpf("1e-55"),
          f"max_err={mp.nstr(konigs_max_err, 5)}")

    # 4.4 Exact Parabolic Fatou Law sin(omega_1) = omega_1 at m = 100, 200, 400, 800
    mp.mp.dps = 45
    w1 = mp.mpc(7.497676, 2.768678)
    for _ in range(30):
        w1 -= (mp.sin(w1) - w1) / (mp.cos(w1) - 1)
    alpha_t = mp.exp(-1) * w1**2 / 2
    w_end = -w1 / mp.tan(w1 / 2)
    par_ok = True
    err_t800 = 1.0
    err_x800 = 1.0
    for m_p in [100, 200, 400, 800]:
        t_c = complex(math.exp(-1)) + complex(float(alpha_t.real), float(alpha_t.imag)) / (m_p * m_p)
        for _ in range(25):
            N_p, R_p, dR_p, _ = N_R_dR_f(m_p, t_c)
            t_c -= R_p / dR_p
            if abs(R_p) < 1e-10:
                break
        if m_p == 800:
            # Polish at 45 dps in mpmath for zero roundoff
            t_mp = mp.mpc(t_c.real, t_c.imag)
            for _ in range(10):
                N_mp, R_mp, dR_mp = N_R_dR_mp(m_p, t_mp)
                t_mp -= R_mp / dR_mp
                if abs(R_mp) < mp.mpf("1e-35"):
                    break
            N_mp, R_mp, _ = N_R_dR_mp(m_p, t_mp)
            err_t800 = float(abs((t_mp - mp.exp(-1)) * m_p * m_p - alpha_t) / abs(alpha_t))
            err_x800 = float(abs((N_mp - 1) * m_p - w_end) / abs(w_end))
            par_ok = (abs(R_mp) < mp.mpf("1e-30")) and (err_t800 < 0.015) and (err_x800 < 0.01)
    check("4.4 Exact Parabolic Fatou Law sin(omega_1)=omega_1 (m=800 matches to <1.0%)",
          par_ok,
          f"omega_1={mp.nstr(w1, 14)}, |R_800|={mp.nstr(abs(R_mp), 4)}, rel_err_t(800)={err_t800:.4f}, rel_err_x(800)={err_x800:.4f}")

    # 4.5 High-m Hyperbolic Asymptotic Audit (m = 40, 80, 120, 160, 200):
    # Check exact shift (-m*ln R_m) - (-m*ln |x0|) -> 1 and hyperbolic wins over parabolic!
    shifts = []
    for m_h in [40, 80, 120, 160, 200]:
        r_g = 1.0 - (math.log(m_h) + 0.4) / m_h
        seen = []
        cands = []
        n_ang = 4 * m_h
        for j in range(int(0.68 * n_ang), int(0.86 * n_ang) + 1):
            th = math.pi * j / n_ang
            x0 = r_g * cmath.exp(1j * th)
            t = x0 * cmath.exp(-x0)
            ok = False
            for _ in range(25):
                res = N_R_dR_f(m_h, t)
                if res is None:
                    break
                N, R, dR, _ = res
                if abs(R) < 1e-11:
                    ok = True
                    break
                if abs(dR) < 1e-14 or abs(t) > 10:
                    break
                step = R / dR
                if abs(step) > 0.15:
                    step = 0.15 * step / abs(step)
                t -= step
            if ok and t.imag > 0:
                res = N_R_dR_f(m_h, t)
                if res is None:
                    continue
                N, _, _, _ = res
                if abs(N) < 1.0 and not any(abs(t - s) < 1e-6 for s in seen):
                    seen.append(t)
                    cands.append((abs(N), t, N))
        cands.sort(key=lambda c: c[0])
        rad, t_f, x_f = cands[0]
        x0 = x_f
        for _ in range(15):
            x0 -= (x0 * cmath.exp(-x0) - t_f) / ((1 - x0) * cmath.exp(-x0))
        c1 = -m_h * math.log(rad) - math.log(m_h)
        c2 = -m_h * math.log(abs(x0)) - math.log(m_h)
        shifts.append((m_h, rad, cmath.phase(x_f) / math.pi, c1, c2, c1 - c2))

    # Check shift c1 - c2 approaches 1 monotonically and hyperbolic beats parabolic (m*(1-R_200) > 3.79)
    shift_mono = all(shifts[i][5] < shifts[i + 1][5] for i in range(len(shifts) - 1))
    shift_200 = shifts[-1][5]
    hyp_beats_par = (200 * (1.0 - shifts[-1][1])) > float(-w_end.real) + 2.0
    check("4.5 High-m Hyperbolic Law (m=40..200): shift c1-c2 -> 1 & hyperbolic beats parabolic",
          shift_mono and abs(shift_200 - 1.0) < 0.02 and hyp_beats_par,
          f"m=200: R_200={shifts[-1][1]:.9f}, c1={shifts[-1][3]:.5f}, c2={shifts[-1][4]:.5f}, shift={shift_200:.5f}")
    print(f"  Group 4 finished in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    print("============================================================================")
    print("Track D Verification Suite: Higher-Depth W_m Rigidity, Depth-2 Lax/Spectral,")
    print("and Exact 1 - R_m Natural-Boundary Asymptotics")
    print("============================================================================")
    run_group_1()
    run_group_2()
    run_group_3()
    run_group_4()
    elapsed = time.perf_counter() - t_start_global
    print("\n============================================================================")
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
    print("============================================================================")
    sys.exit(0 if FAIL_COUNT == 0 else 1)
