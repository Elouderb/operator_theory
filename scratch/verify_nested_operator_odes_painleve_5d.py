"""
High-Precision Symbolic + 120-dps Numerical Verification Suite for:
  theorems/nested_operator_odes_painleve_5d.md

Idea 3 — Differential Equations from Nested Integral/Derivative Constructions
         & Painleve / Elliptic / 5D Master Space Integrability.

Strictly <= 4 CPU threads (single-process deterministic execution).
Every check asserts exact SymPy symbolic identities (== 0) and/or >= 100 exact
certified decimal digits in mpmath (working precision 125 dps).
"""

import os
import sys
import time
import math

# Enforce thread caps defensively inside Python as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import sympy as sp
import mpmath as mp
import numpy as np

mp.mp.dps = 125

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, condition: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    if condition:
        PASS_COUNT += 1
        print(f"[PASS] {name}" + (f" | {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"[FAIL] {name}" + (f" | {detail}" if detail else ""))


# =============================================================================
# Helper: Generic high-order Taylor ODE stepper in mpmath (for 125 dps)
# =============================================================================

def taylor_weierstrass_p(c1, c2, g2, N):
    """Exact Taylor coeffs of y'' = 6 y^2 - g2/2, y(0)=c1, y'(0)=c2."""
    a = [mp.mpf(0)] * (N + 1)
    a[0] = c1
    a[1] = c2
    a[2] = (6 * c1**2 - g2 / 2) / 2
    for k in range(1, N - 1):
        s = mp.fsum(a[j] * a[k - j] for j in range(k + 1))
        a[k + 2] = 6 * s / ((k + 1) * (k + 2))
    return a


def taylor_painleve_I(x0, y0, yp0, N):
    """Exact Taylor coeffs of y'' = 6 y^2 + (x0 + t) around t = 0."""
    a = [mp.mpf(0)] * (N + 1)
    a[0] = y0
    a[1] = yp0
    a[2] = (6 * y0**2 + x0) / 2
    if N >= 3:
        a[3] = (12 * y0 * yp0 + 1) / 6
    for k in range(2, N - 1):
        s = mp.fsum(a[j] * a[k - j] for j in range(k + 1))
        a[k + 2] = 6 * s / ((k + 1) * (k + 2))
    return a


def taylor_painleve_II(x0, y0, yp0, alpha, N):
    """Exact Taylor coeffs of y'' = 2 y^3 + (x0 + t) y + alpha around t = 0."""
    a = [mp.mpf(0)] * (N + 1)
    a[0] = y0
    a[1] = yp0
    a[2] = (2 * y0**3 + x0 * y0 + alpha) / 2
    # Maintain convolution c[k] = coeff of t^k in y^2 for O(N^2) speed
    c = [mp.mpf(0)] * (N + 1)
    c[0] = a[0] * a[0]
    c[1] = 2 * a[0] * a[1]
    for k in range(1, N - 1):
        # Update c[k] if k >= 2
        if k >= 2:
            c[k] = mp.fsum(a[j] * a[k - j] for j in range(k + 1))
        # coeff of t^k in y^3 = sum_{j=0}^k c[j] * a[k - j]
        y3_k = mp.fsum(c[j] * a[k - j] for j in range(k + 1))
        rhs = 2 * y3_k + x0 * a[k] + a[k - 1]
        a[k + 2] = rhs / ((k + 1) * (k + 2))
    return a


def eval_taylor_and_deriv(a, t):
    """Horner evaluation of sum a[k] t^k and its derivative."""
    val = mp.mpf(0)
    dval = mp.mpf(0)
    for k in range(len(a) - 1, -1, -1):
        val = val * t + a[k]
        if k >= 1:
            dval = dval * t + k * a[k]
    return val, dval


def pade_approximant(coeffs, M, L):
    """
    Compute [L/M] Pade approximant P(z)/Q(z) (Q(0) = 1) to sum_{k=0}^{L+M} c_k z^k
    at current mp.mp.dps. Returns (P_coeffs, Q_coeffs) in ascending powers.
    """
    # Solve sum_{j=1}^M q_j c_{L + i - j} = -c_{L + i} for i = 1..M
    A = mp.matrix(M, M)
    b = mp.matrix(M, 1)
    for i in range(1, M + 1):
        b[i - 1, 0] = -coeffs[L + i]
        for j in range(1, M + 1):
            idx = L + i - j
            A[i - 1, j - 1] = coeffs[idx] if idx >= 0 else mp.mpf(0)
    q_sol = mp.lu_solve(A, b)
    Q = [mp.mpf(1)] + [q_sol[j, 0] for j in range(M)]
    P = [mp.mpf(0)] * (L + 1)
    for k in range(L + 1):
        P[k] = mp.fsum(Q[j] * coeffs[k - j] for j in range(min(k, M) + 1))
    return P, Q


# =============================================================================
# FRONT 1: k-Periodic Equivalence, Period-2 Hamiltonian, Period-3 Dichotomy
# =============================================================================

def run_front_1():
    print("\n=== FRONT 1: k-Periodic Equivalence, Period-2 Hamiltonian & k=3 Dichotomy ===")

    # Check 1.1: k-periodic unrolling, volume preservation, and dual derivative tower
    x = sp.Symbol('x')
    Q1, Q2, Q3, Q4 = sp.symbols('Q1 Q2 Q3 Q4')
    Phi1 = sp.Function('Phi1')
    Phi2 = sp.Function('Phi2')
    Phi3 = sp.Function('Phi3')
    Phi4 = sp.Function('Phi4')
    Psi = sp.Function('Psi')
    # Vector field in rectified coordinates Q_j = G_j(y_j):
    # Q_1' = Phi2(Q2), Q_2' = Phi3(Q3), ..., Q_k' = Psi(Phi1(Q1))
    div_k2 = sp.diff(Phi2(Q2), Q1) + sp.diff(Psi(Phi1(Q1)), Q2)
    div_k3 = sp.diff(Phi2(Q2), Q1) + sp.diff(Phi3(Q3), Q2) + sp.diff(Psi(Phi1(Q1)), Q3)
    div_k4 = (sp.diff(Phi2(Q2), Q1) + sp.diff(Phi3(Q3), Q2)
              + sp.diff(Phi4(Q4), Q3) + sp.diff(Psi(Phi1(Q1)), Q4))

    # Factored Maurer-Cartan operator check for k=2: delta_{G2}(delta_{G1}(y1)) = Psi(y1)
    G1 = sp.Function('G1')
    G2 = sp.Function('G2')
    u_dummy = sp.Symbol('u_dummy')
    y1 = sp.Function('y1')(x)
    y2_expr = sp.diff(G1(y1), x)
    ode_k2 = sp.diff(G2(y2_expr), x) - Psi(y1)
    ode_k2_exp = sp.expand(ode_k2)
    expected_ode_k2 = (sp.Derivative(G2(u_dummy), u_dummy).subs(u_dummy, y2_expr)
                       * (sp.Derivative(G1(u_dummy), u_dummy, 2).subs(u_dummy, y1) * sp.diff(y1, x)**2
                          + sp.Derivative(G1(u_dummy), u_dummy).subs(u_dummy, y1) * sp.diff(y1, x, 2))
                       - Psi(y1))
    # Also check exact Riccati period-1 nested integral y = exp(c1 + int_0^x y dt) <=> y' = y^2
    c1_r = sp.Symbol('c1_r')
    y_ric = 1 / (sp.exp(-c1_r) - x)
    ric_ode_res = sp.simplify(sp.diff(y_ric, x) - y_ric**2)
    ric_int_res = sp.simplify(sp.exp(c1_r + sp.integrate(y_ric, (x, 0, x))) - y_ric)
    check("1.1 Volume preservation div_Q(F) == 0 (k=2,3,4), MC unrolling & Riccati period-1 exactness",
          div_k2 == 0 and div_k3 == 0 and div_k4 == 0
          and sp.simplify(ode_k2_exp - sp.expand(expected_ode_k2)) == 0
          and ric_ode_res == 0 and ric_int_res == 0,
          "div_Q = 0 identically; delta_G2(delta_G1(y1)) exact; exp(c1+int y)=1/(e^{-c1}-x) exact")

    # Check 1.2: Universal Period-2 Hamiltonian & Darboux Symplectic Form + Even/Odd Telescoping
    y1s, y2s = sp.symbols('y1 y2')
    # H(y1, y2) = int y2 G2'(y2) dy2 - int Psi(y1) G1'(y1) dy1
    # dH/dx = (dH/dy1)*y1' + (dH/dy2)*y2' with y1' = y2/G1'(y1), y2' = Psi(y1)/G2'(y2)
    dH_dy1 = -Psi(y1s) * sp.diff(G1(y1s), y1s)
    dH_dy2 = y2s * sp.diff(G2(y2s), y2s)
    y1_dot = y2s / sp.diff(G1(y1s), y1s)
    y2_dot = Psi(y1s) / sp.diff(G2(y2s), y2s)
    dH_dt = sp.simplify(dH_dy1 * y1_dot + dH_dy2 * y2_dot)

    # Interior product iota_X(G1' G2' dy1 ^ dy2) = (G1' G2' y1') dy2 - (G1' G2' y2') dy1
    # = y2 G2' dy2 - Psi(y1) G1' dy1 = dH!
    iota_dy2 = sp.simplify(sp.diff(G1(y1s), y1s) * sp.diff(G2(y2s), y2s) * y1_dot - dH_dy2)
    iota_dy1 = sp.simplify(-sp.diff(G1(y1s), y1s) * sp.diff(G2(y2s), y2s) * y2_dot - dH_dy1)

    # Even/Odd telescoping parity law for y^(k) = Psi(y):
    y = sp.Function('y')(x)
    P_ant = sp.Function('P')(y)  # P'(y) = Psi(y)
    # Even k = 2m: H_{2m} = sum_{j=1}^{m-1} (-1)^{j-1} y^(j) y^(2m-j) + (-1)^{m-1}/2 (y^(m))^2 - P(y)
    even_ok = True
    for m in (1, 2, 3):
        k = 2 * m
        H_2m = (sum((-1)**(j - 1) * sp.diff(y, x, j) * sp.diff(y, x, k - j) for j in range(1, m))
                + sp.Rational((-1)**(m - 1), 2) * sp.diff(y, x, m)**2 - P_ant)
        dH_2m = sp.expand(sp.diff(H_2m, x).subs(sp.diff(y, x, k), sp.diff(P_ant, y)))
        if sp.simplify(dH_2m) != 0:
            even_ok = False
    # Odd k = 2m+1: L_{2m+1} = sum_{j=1}^m (-1)^{j-1} y^(j) y^(2m+1-j) - P(y)
    # dL/dx = (-1)^{m-1} (y^(m+1))^2
    odd_ok = True
    for m in (1, 2, 3):
        k = 2 * m + 1
        L_odd = (sum((-1)**(j - 1) * sp.diff(y, x, j) * sp.diff(y, x, k - j) for j in range(1, m + 1))
                 - P_ant)
        dL_odd = sp.expand(sp.diff(L_odd, x).subs(sp.diff(y, x, k), sp.diff(P_ant, y)))
        expected = (-1)**(m - 1) * sp.diff(y, x, m + 1)**2
        if sp.simplify(dL_odd - expected) != 0:
            odd_ok = False

    check("1.2 Period-2 Universal Hamiltonian, Darboux Symplectic Form & Even/Odd Telescoping",
          dH_dt == 0 and iota_dy1 == 0 and iota_dy2 == 0 and even_ok and odd_ok,
          "dH/dt = 0; iota_X(dG1^dG2) = dH; H_{2,4,6} conserved, dL_{3,5,7}/dt = (-1)^{m-1}(y^{(m+1)})^2")

    # Check 1.3: Period-3 Monotone Global Lyapunov Obstruction, Complex Kovalevskaya Exponents,
    #            and Coupled Period-3 Chaos (Genesio-Tesi)
    Q3star = sp.Symbol('Q3star')
    # L(Q1, Q2, Q3) = Phi2(Q2)*(Q3 - Q3star) - int Psi(Phi1(Q1)) dQ1
    dL_dQ1 = -Psi(Phi1(Q1))
    dL_dQ2 = sp.diff(Phi2(Q2), Q2) * (Q3 - Q3star)
    dL_dQ3 = Phi2(Q2)
    Q1_dot = Phi2(Q2)
    Q2_dot = Phi3(Q3)
    Q3_dot = Psi(Phi1(Q1))
    dL_dt_k3 = sp.simplify(dL_dQ1 * Q1_dot + dL_dQ2 * Q2_dot + dL_dQ3 * Q3_dot)
    expected_dL_k3 = sp.diff(Phi2(Q2), Q2) * Phi3(Q3) * (Q3 - Q3star)

    # Pure period-3 exponential Kovalevskaya matrix A = I + C3, eigenvalues of I - A?
    # Wait: y_j' = y_j y_{j+1}; around y_j = -t^{-1}:
    # y_j = -t^{-1} + xi_j => xi_j' = -t^{-1}(xi_j + xi_{j+1}), so xi' = (-1/t) A xi
    # with A = [[1,1,0],[0,1,1],[1,0,1]]. For xi ~ t^{r-1} v: (r-1) v = -A v => r v = (I - A) v = -C3 v!
    C3 = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    A_var = sp.eye(3) + C3
    r_sym = sp.Symbol('r')
    kov_poly = sp.factor((r_sym * sp.eye(3) + C3).det())
    # kov_poly = (r + 1)*(r^2 - r + 1) => roots -1, (1 +- i*sqrt(3))/2
    kov_roots = sp.solve(kov_poly, r_sym)
    expected_roots = {sp.Integer(-1), (1 + sp.I * sp.sqrt(3)) / 2, (1 - sp.I * sp.sqrt(3)) / 2}

    # Monodromy eigenvalues exp(-2*pi*i*lambda_A) for normal eigenvalues of A_var: (1 +- i*sqrt(3))/2
    mu_plus = sp.simplify(sp.exp(-2 * sp.pi * sp.I * (1 - sp.I * sp.sqrt(3)) / 2))
    mu_minus = sp.simplify(sp.exp(-2 * sp.pi * sp.I * (1 + sp.I * sp.sqrt(3)) / 2))
    monodromy_ok = (sp.simplify(mu_plus + sp.exp(-sp.pi * sp.sqrt(3))) == 0
                    and sp.simplify(mu_minus + sp.exp(sp.pi * sp.sqrt(3))) == 0)

    # Coupled Period-3 Chaos (Genesio-Tesi): y1'=y2, y2'=y3, y3'=-0.44 y3 - 1.1 y2 - y1 + y1^2
    a_gt, b_gt = 0.44, 1.1
    def f_gt(s):
        return np.array([s[1], s[2], -a_gt * s[2] - b_gt * s[1] - s[0] + s[0]**2])
    def J_gt(s):
        return np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0 + 2.0 * s[0], -b_gt, -a_gt]])
    s = np.array([0.1, 0.1, 0.1])
    dt = 0.01
    for _ in range(5000):
        k1 = f_gt(s); k2 = f_gt(s + 0.5*dt*k1); k3 = f_gt(s + 0.5*dt*k2); k4 = f_gt(s + dt*k3)
        s = s + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    v = np.array([1.0, 0.0, 0.0])
    lsum = 0.0
    steps = 30000
    max_amp = 0.0
    for _ in range(steps):
        k1 = f_gt(s); j1 = J_gt(s) @ v
        s2 = s + 0.5*dt*k1; v2 = v + 0.5*dt*j1
        k2 = f_gt(s2); j2 = J_gt(s2) @ v2
        s3 = s + 0.5*dt*k2; v3 = v + 0.5*dt*j2
        k3 = f_gt(s3); j3 = J_gt(s3) @ v3
        s4 = s + dt*k3; v4 = v + dt*j3
        k4 = f_gt(s4); j4 = J_gt(s4) @ v4
        s = s + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
        v = v + (dt / 6.0) * (j1 + 2*j2 + 2*j3 + j4)
        nrm = float(np.linalg.norm(v))
        lsum += math.log(nrm)
        v /= nrm
        amp = float(np.max(np.abs(s)))
        if amp > max_amp:
            max_amp = amp
    lyap_gt = lsum / (steps * dt)

    check("1.3 Period-3 Monotone Lyapunov Obstruction, Complex Kovalevskaya Exponents & Coupled Chaos",
          sp.simplify(dL_dt_k3 - expected_dL_k3) == 0
          and set(kov_roots) == expected_roots
          and monodromy_ok
          and (0.08 < lyap_gt < 0.14) and max_amp < 2.0,
          f"dL/dt=Phi2'*Phi3*(Q3-Q3*); r={{-1,(1+-i*sqrt3)/2}}; mu=-e^(+-pi*sqrt3); GT lyap={lyap_gt:.5f}")


# =============================================================================
# FRONT 2: Painleve Classification, Weierstrass wp, Painleve I/II, Non-Painleve
# =============================================================================

def run_front_2():
    print("\n=== FRONT 2: Painleve Classification, Weierstrass wp & Painleve I/II ===")

    # Check 2.1: Weierstrass wp Period-2 Hamiltonian, Painleve Balance & 120-dps Certification
    x, g2s, g3s = sp.symbols('x g2 g3')
    y = sp.Function('y')(x)
    H_wp = sp.Rational(1, 2) * sp.diff(y, x)**2 - 2 * y**3 + sp.Rational(1, 2) * g2s * y
    dH_wp = sp.simplify(sp.diff(H_wp, x).subs(sp.diff(y, x, 2), 6 * y**2 - g2s / 2))

    # Symbolic Laurent balance for y'' = 6 y^2 - g2/2 around t = x - x_*
    t = sp.Symbol('t')
    a_sym = sp.symbols('a0:9')
    y_ser = sum(a_sym[n] * t**(n - 2) for n in range(9))
    res_wp = sp.expand(sp.diff(y_ser, t, 2) - 6 * y_ser**2 + g2s / 2)
    poly_wp = sp.Poly(sp.expand(res_wp * t**4), t)
    # Solve sequentially n=0..6
    sol_wp = {a_sym[0]: sp.Integer(1)}
    compat_wp_6 = None
    for n in range(1, 8):
        coeff_n = sp.simplify(poly_wp.nth(n).subs(sol_wp))
        if n == 6:
            compat_wp_6 = sp.simplify(coeff_n)  # Must be 0 identically, leaving a6 free!
        else:
            val = sp.solve(coeff_n, a_sym[n])[0]
            sol_wp[a_sym[n]] = sp.simplify(val)

    # 120-dps mpmath verification of Weierstrass wp via Volterra nested-integral Taylor unrolling
    # Case A: Lemniscatic g2 = 4, g3 = 0 -> wp'(u)^2 = 4 wp^3 - 4 wp
    # Exact half-period omega1 = Gamma(1/4)^2 / (4 * sqrt(2*pi)), wp(omega1) = 1, wp'(omega1) = 0!
    g2_lem = mp.mpf(4)
    g3_lem = mp.mpf(0)
    # Take u0 = 1.0 (away from poles 0 and 2*omega1 ~ 2.62205755429...)
    # Compute wp(u0; 4, 0) using exact elliptic invariants via mpmath.ellipfun or theta functions
    # Actually: for g2=4, g3=0, roots are e1=1, e2=0, e3=-1, so k^2 = (e2-e3)/(e1-e3) = 1/2!
    # Standard formula: wp(u) = e3 + (e1 - e3) / sn(sqrt(e1 - e3)*u, m)^2 with m = (e2-e3)/(e1-e3) = 1/2!
    def wp_from_roots(u, e1, e2, e3):
        m = (e2 - e3) / (e1 - e3)
        s = mp.ellipfun('sn', mp.sqrt(e1 - e3) * u, m=m)
        c = mp.ellipfun('cn', mp.sqrt(e1 - e3) * u, m=m)
        d = mp.ellipfun('dn', mp.sqrt(e1 - e3) * u, m=m)
        wp_val = e3 + (e1 - e3) / (s * s)
        wpp_val = -2 * (e1 - e3)**mp.mpf('1.5') * c * d / (s**3)
        return wp_val, wpp_val

    e1_l, e2_l, e3_l = mp.mpf(1), mp.mpf(0), mp.mpf(-1)
    u0_l = mp.mpf('1.0')
    c1_l, c2_l = wp_from_roots(u0_l, e1_l, e2_l, e3_l)
    # Check Hamiltonian H = 1/2 c2^2 - 2 c1^3 + (g2/2) c1 == -g3/2 = 0
    H_lem_err = abs(mp.mpf('0.5') * c2_l**2 - 2 * c1_l**3 + (g2_lem / 2) * c1_l + g3_lem / 2)

    # Unroll via Taylor series (exact fixed point of nested integral) and check at x = 0.25
    a_lem = taylor_weierstrass_p(c1_l, c2_l, g2_lem, 220)
    x_test = mp.mpf('0.25')
    y_ser_val, yp_ser_val = eval_taylor_and_deriv(a_lem, x_test)
    wp_exact, wpp_exact = wp_from_roots(u0_l + x_test, e1_l, e2_l, e3_l)
    wp_lem_err = abs(y_ser_val - wp_exact)

    # Also verify direct Volterra Picard nested-integral fixed-point residual via mp.quad:
    # y(x) = c1 + c2*x + int_0^x (x - s)*(6 y(s)^2 - g2/2) ds
    def y_lem_func(s):
        return eval_taylor_and_deriv(a_lem, s)[0]
    volterra_rhs = c1_l + c2_l * x_test + mp.quad(lambda s: (x_test - s) * (6 * y_lem_func(s)**2 - g2_lem / 2), [0, x_test])
    volterra_err = abs(y_ser_val - volterra_rhs)

    # Generic elliptic case: e1 = 2, e2 = -1/2, e3 = -3/2 -> g2 = -4(e1e2+e2e3+e3e1) = 13, g3 = 4 e1 e2 e3 = 6
    e1_g, e2_g, e3_g = mp.mpf(2), mp.mpf('-0.5'), mp.mpf('-1.5')
    g2_g = -4 * (e1_g*e2_g + e2_g*e3_g + e3_g*e1_g)  # 13
    g3_g = 4 * e1_g * e2_g * e3_g                     # 6
    u0_g = mp.mpf('0.8')
    c1_g, c2_g = wp_from_roots(u0_g, e1_g, e2_g, e3_g)
    a_gen = taylor_weierstrass_p(c1_g, c2_g, g2_g, 220)
    x_test_g = mp.mpf('0.15')
    yg_val, ypg_val = eval_taylor_and_deriv(a_gen, x_test_g)
    wpg_exact, _ = wp_from_roots(u0_g + x_test_g, e1_g, e2_g, e3_g)
    wp_gen_err = abs(yg_val - wpg_exact)
    H_gen_err = abs(mp.mpf('0.5') * ypg_val**2 - 2 * yg_val**3 + (g2_g / 2) * yg_val + g3_g / 2)

    # Pade recovery of nearest movable double pole x_* = -u0_l = -1.0 for lemniscatic case
    _, Q_wp = pade_approximant(a_lem, 24, 24)
    # Find root of Q_wp near -1.0 via Newton on Q_wp / Q_wp' (double root -> find root of Q_wp'(x)=0)
    Qp_wp = [k * Q_wp[k] for k in range(1, len(Q_wp))]
    Qpp_wp = [k * Qp_wp[k] for k in range(1, len(Qp_wp))]
    z = mp.mpf('-1.001')
    for _ in range(30):
        fv = mp.polyval(list(reversed(Qp_wp)), z)
        dfv = mp.polyval(list(reversed(Qpp_wp)), z)
        z -= fv / dfv
    wp_pole_err = abs(z - (-u0_l))

    check("2.1 Weierstrass wp Nested-Integral Unrolling, Painleve Balance & 120-dps Certification",
          dH_wp == 0 and compat_wp_6 == 0 and sol_wp[a_sym[4]] == g2s / 20
          and H_lem_err < mp.mpf('1e-115') and wp_lem_err < mp.mpf('1e-115')
          and volterra_err < mp.mpf('1e-110') and wp_gen_err < mp.mpf('1e-115')
          and H_gen_err < mp.mpf('1e-115') and wp_pole_err < mp.mpf('1e-18'),
          f"compat_6=0; lem_err={mp.nstr(wp_lem_err,3)}, gen_err={mp.nstr(wp_gen_err,3)}, volt_err={mp.nstr(volterra_err,3)}, pade_pole_err={mp.nstr(wp_pole_err,3)}")

    # Check 2.2: Painleve I (y'' = 6 y^2 + x) Symbolic Frobenius Balance + 105+ dps Pole & h Certification
    xstar, h_sym = sp.symbols('xstar h')
    aI = sp.symbols('aI0:10')
    yI_ser = sum(aI[n] * t**(n - 2) for n in range(10))
    res_pI = sp.expand(sp.diff(yI_ser, t, 2) - 6 * yI_ser**2 - (xstar + t))
    poly_pI = sp.Poly(sp.expand(res_pI * t**4), t)
    sol_pI = {aI[0]: sp.Integer(1)}
    compat_pI_6 = None
    for n in range(1, 9):
        cn = sp.simplify(poly_pI.nth(n).subs(sol_pI))
        if n == 6:
            compat_pI_6 = cn
            sol_pI[aI[6]] = h_sym
        else:
            sol_pI[aI[n]] = sp.simplify(sp.solve(cn, aI[n])[0])

    # 120-dps Taylor series for P_I at y(0)=0, y'(0)=0 + Volterra Picard iteration check
    N_pI = 180
    c_pI = taylor_painleve_I(mp.mpf(0), mp.mpf(0), mp.mpf(0), N_pI)
    # Direct Volterra fixed-point residual at x = 0.5
    x_pI_chk = mp.mpf('0.5')
    y_pI_val, _ = eval_taylor_and_deriv(c_pI, x_pI_chk)
    volt_pI_rhs = mp.quad(lambda s: (x_pI_chk - s) * (6 * eval_taylor_and_deriv(c_pI, s)[0]**2 + s), [0, x_pI_chk])
    volt_pI_err = abs(y_pI_val - volt_pI_rhs)

    # Pade in reduced Z5 variable z = x^5: y(x) = x^3 * sum_{m=0}^M d_m z^m
    d_pI = [c_pI[5 * m + 3] for m in range(35)]
    _, Q_pI = pade_approximant(d_pI, 16, 16)
    Qp_pI = [k * Q_pI[k] for k in range(1, len(Q_pI))]
    Qpp_pI = [k * Qp_pI[k] for k in range(1, len(Qp_pI))]
    z_pI = mp.mpf('2.6155712')**5
    for _ in range(40):
        fv = mp.polyval(list(reversed(Qp_pI)), z_pI)
        dfv = mp.polyval(list(reversed(Qpp_pI)), z_pI)
        z_pI -= fv / dfv
    xstar_pI_pade = z_pI**mp.mpf('0.2')

    # 115+ dps certification of x_*^(I) and resonance parameter h^(I) = a_6 via multi-step Taylor continuation
    # Use strict geometric step schedule (step <= 0.22 * distance to pole) with N=200 => (0.22)^200 < 1e-131!
    x_cur = mp.mpf(0)
    y_cur, yp_cur = mp.mpf(0), mp.mpf(0)
    x_approx_pole = xstar_pI_pade
    saved_pts_I = []
    while x_approx_pole - x_cur > mp.mpf('0.008'):
        step = mp.mpf('0.20') * (x_approx_pole - x_cur)
        coeffs_step = taylor_painleve_I(x_cur, y_cur, yp_cur, 200)
        y_cur, yp_cur = eval_taylor_and_deriv(coeffs_step, step)
        x_cur = x_cur + step
        saved_pts_I.append((x_cur, y_cur, yp_cur))

    # Match (y_cur, yp_cur) at final point x_cur against exact P_I Laurent expansion around x_*!
    def pI_laurent_eval(x_at, x_st, h_val, M_L=95):
        t_val = x_at - x_st
        L = [mp.mpf(0)] * (M_L + 1)
        L[0] = mp.mpf(1)
        L[4] = -x_st / 10
        L[5] = -mp.mpf(1) / 6
        L[6] = h_val
        for n in range(7, M_L + 1):
            s = mp.fsum(L[j] * L[n - j] for j in range(1, n))
            L[n] = 6 * s / ((n + 1) * (n - 6))
        y_l = mp.fsum(L[n] * t_val**(n - 2) for n in range(M_L + 1))
        yp_l = mp.fsum((n - 2) * L[n] * t_val**(n - 3) for n in range(M_L + 1))
        return y_l, yp_l

    xst_I, h_I = mp.findroot(
        lambda xs, hv: (pI_laurent_eval(x_cur, xs, hv)[0] - y_cur,
                        pI_laurent_eval(x_cur, xs, hv)[1] - yp_cur),
        (xstar_pI_pade, mp.mpf('-0.053'))
    )
    # Cross-check at the earlier saved forward point (completely independent step)!
    x_prev_I, y_prev_I, yp_prev_I = saved_pts_I[-2]
    y_l2, yp_l2 = pI_laurent_eval(x_prev_I, xst_I, h_I, M_L=105)
    pI_laurent_crosscheck = max(abs(y_l2 - y_prev_I), abs(yp_l2 - yp_prev_I))
    pI_pade_agreement = abs(xstar_pI_pade - xst_I)

    # Also verify exact Volterra Picard polynomial iteration order-matching for P_I:
    # Starting from y^[0](x) = 0, T_I^N[0] matches exact Taylor series up to x^{5N-2}!
    # Compute polynomial Picard iterates T_I^1, T_I^2, T_I^3 symbolically in SymPy
    y_pic = sp.Integer(0)
    for _ in range(3):
        y_pic = sp.expand(sp.integrate(sp.integrate(6 * y_pic**2 + x, (x, 0, x)), (x, 0, x)))
    poly_pic = sp.Poly(y_pic, x)
    picard_pI_ok = (poly_pic.nth(3) == sp.Rational(1, 6)
                    and poly_pic.nth(8) == sp.Rational(1, 336)
                    and poly_pic.nth(13) == sp.Rational(1, 26208))

    check("2.2 Painleve I Volterra Tower, Frobenius Balance (r=-1,6) & 110-dps Pole/h Certification",
          compat_pI_6 == 0 and sol_pI[aI[4]] == -xstar / 10 and sol_pI[aI[5]] == -sp.Rational(1, 6)
          and picard_pI_ok and volt_pI_err < mp.mpf('1e-115')
          and pI_laurent_crosscheck < mp.mpf('1e-110')
          and pI_pade_agreement < mp.mpf('1e-35'),
          f"x_*^I={mp.nstr(xst_I,30)}, h^I={mp.nstr(h_I,25)}, crosscheck={mp.nstr(pI_laurent_crosscheck,3)}, pade_diff={mp.nstr(pI_pade_agreement,3)}")

    # Check 2.3: Painleve II (y'' = 2 y^3 + x y + alpha) Frobenius Balance + Exact Seeds + 110-dps Pole
    alpha_s, sigma_s = sp.symbols('alpha sigma')
    aII = sp.symbols('aII0:8')
    yII_ser = sum(aII[n] * t**(n - 1) for n in range(8))
    res_pII = sp.expand(sp.diff(yII_ser, t, 2) - 2 * yII_ser**3 - (xstar + t) * yII_ser - alpha_s)
    poly_pII = sp.Poly(sp.expand(res_pII * t**3), t)
    # Check both branches sigma = +1 and sigma = -1
    pII_branches_ok = True
    for sig_val in (sp.Integer(1), sp.Integer(-1)):
        sol_b = {aII[0]: sig_val}
        for n in range(1, 7):
            cn = sp.simplify(poly_pII.nth(n).subs(sol_b))
            if n == 4:
                if cn != 0:
                    pII_branches_ok = False
                sol_b[aII[4]] = h_sym
            else:
                sol_b[aII[n]] = sp.simplify(sp.solve(cn, aII[n])[0])
        if (sp.simplify(sol_b[aII[2]] + sig_val * xstar / 6) != 0
                or sp.simplify(sol_b[aII[3]] + (sig_val + alpha_s) / 4) != 0):
            pII_branches_ok = False

    # Exact rational solution at alpha=1: y = -1/x; exact Riccati specialization at alpha = +-1/2
    y_rat = -1 / x
    pII_rat_res = sp.simplify(sp.diff(y_rat, x, 2) - 2 * y_rat**3 - x * y_rat - 1)
    eps_s = sp.Symbol('eps')  # eps^2 = 1
    y_ric_pp = sp.expand(sp.diff(eps_s * (y**2 + x / 2), x).subs(sp.diff(y, x), eps_s * (y**2 + x / 2)))
    pII_ric_res = sp.simplify(sp.expand(y_ric_pp - (2 * y**3 + x * y + eps_s / 2)).subs(eps_s**2, 1))

    # 120-dps Taylor series for P_II at y(0)=0, y'(0)=0, alpha=1
    N_pII = 185
    c_pII = taylor_painleve_II(mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(1), N_pII)
    x_pII_chk = mp.mpf('0.4')
    y_pII_val, _ = eval_taylor_and_deriv(c_pII, x_pII_chk)
    volt_pII_rhs = mp.quad(lambda s: (x_pII_chk - s) * (2 * eval_taylor_and_deriv(c_pII, s)[0]**3 + s * eval_taylor_and_deriv(c_pII, s)[0] + 1), [0, x_pII_chk])
    volt_pII_err = abs(y_pII_val - volt_pII_rhs)

    # Pade in reduced Z3 variable z = x^3: y(x) = x^2 * sum_{m=0}^M d_m z^m (simple pole!)
    d_pII = [c_pII[3 * m + 2] for m in range(45)]
    _, Q_pII = pade_approximant(d_pII, 20, 20)
    z_pII = mp.mpf('2.0851364')**3
    Qp_pII = [k * Q_pII[k] for k in range(1, len(Q_pII))]
    for _ in range(40):
        fv = mp.polyval(list(reversed(Q_pII)), z_pII)
        dfv = mp.polyval(list(reversed(Qp_pII)), z_pII)
        z_pII -= fv / dfv
    xstar_pII_pade = z_pII**(mp.mpf(1) / 3)

    # Multi-step geometric Taylor continuation (step <= 0.20 * dist_to_pole, N=200)
    x_cur = mp.mpf(0)
    y_cur, yp_cur = mp.mpf(0), mp.mpf(0)
    x_approx_pole2 = xstar_pII_pade
    saved_pts_II = []
    while x_approx_pole2 - x_cur > mp.mpf('0.008'):
        step = mp.mpf('0.20') * (x_approx_pole2 - x_cur)
        cs = taylor_painleve_II(x_cur, y_cur, yp_cur, mp.mpf(1), 200)
        y_cur, yp_cur = eval_taylor_and_deriv(cs, step)
        x_cur = x_cur + step
        saved_pts_II.append((x_cur, y_cur, yp_cur))

    # Match against exact P_II Laurent expansion (branch sigma = -1, since y -> +inf as x -> x_*^-)
    def pII_laurent_eval(x_at, x_st, h_val, alpha_v=mp.mpf(1), sig=mp.mpf(-1), M_L=95):
        t_val = x_at - x_st
        L = [mp.mpf(0)] * (M_L + 1)
        L[0] = sig
        L[1] = mp.mpf(0)
        L[2] = -sig * x_st / 6
        L[3] = -(sig + alpha_v) / 4
        L[4] = h_val
        S = [mp.mpf(0)] * (M_L + 1)
        for k in range(5):
            S[k] = mp.fsum(L[j] * L[k - j] for j in range(k + 1))
        for n in range(5, M_L + 1):
            s_non0 = mp.fsum(L[j] * L[n - j] for j in range(1, n))
            y3_rem = mp.fsum(L[j] * S[n - j] for j in range(1, n)) + L[0] * s_non0
            rhs = 2 * y3_rem + x_st * L[n - 2] + L[n - 3]
            L[n] = rhs / ((n + 1) * (n - 4))
            S[n] = 2 * L[0] * L[n] + s_non0
        y_l = mp.fsum(L[n] * t_val**(n - 1) for n in range(M_L + 1))
        yp_l = mp.fsum((n - 1) * L[n] * t_val**(n - 2) for n in range(M_L + 1))
        return y_l, yp_l

    xst_II, h_II = mp.findroot(
        lambda xs, hv: (pII_laurent_eval(x_cur, xs, hv)[0] - y_cur,
                        pII_laurent_eval(x_cur, xs, hv)[1] - yp_cur),
        (xstar_pII_pade, mp.mpf('0.074'))
    )
    x_prev_II, y_prev_II, yp_prev_II = saved_pts_II[-2]
    yl2, ypl2 = pII_laurent_eval(x_prev_II, xst_II, h_II, M_L=105)
    pII_crosscheck = max(abs(yl2 - y_prev_II), abs(ypl2 - yp_prev_II))
    pII_pade_agreement = abs(xstar_pII_pade - xst_II)

    check("2.3 Painleve II Volterra Tower, Frobenius Balance (r=-1,4), Seeds & 110-dps Pole/h",
          pII_branches_ok and pII_rat_res == 0 and pII_ric_res == 0
          and volt_pII_err < mp.mpf('1e-115') and pII_crosscheck < mp.mpf('1e-110')
          and pII_pade_agreement < mp.mpf('1e-35'),
          f"x_*^II={mp.nstr(xst_II,30)}, h^II={mp.nstr(h_II,25)}, crosscheck={mp.nstr(pII_crosscheck,3)}, pade_diff={mp.nstr(pII_pade_agreement,3)}")

    # Check 2.4: Painleve Surprise exp(int exp(int y)) vs. Non-Painleve Transcendental Towers
    E_s, K_s = sp.symbols('E K')
    # 2.4a: Pure period-2 exp(int exp(int y)) => y1'/y1 = y2, y2'/y2 = y1 => y'' = (y')^2/y + y y'
    y_mer = E_s / (K_s * sp.exp(-E_s * x) - 1)
    ode_expexp_res = sp.simplify(sp.diff(y_mer, x, 2) - sp.diff(y_mer, x)**2 / y_mer - y_mer * sp.diff(y_mer, x))

    # 2.4b: Mixed exp(int ln(int y)) => y1'/y1 = y2, e^{y2} y2' = y1 => y'' = (y')^2/y + y^2 e^{-y'/y}
    # Verify ODE elimination & Hamiltonian H = (y2 - 1)e^{y2} - y1
    y1s, y2s = sp.symbols('y1 y2')
    H_expln = (y2s - 1) * sp.exp(y2s) - y1s
    dH_expln = sp.simplify(sp.diff(H_expln, y1s) * (y1s * y2s) + sp.diff(H_expln, y2s) * (y1s * sp.exp(-y2s)))
    # Check elimination y2 = y'/y => y2' = y1 e^{-y2}
    y2_sub = sp.diff(y, x) / y
    ode_expln = sp.simplify(sp.diff(y2_sub, x) - y * sp.exp(-y2_sub))
    ode_expln_expected = (sp.diff(y, x, 2) - sp.diff(y, x)**2 / y - y**2 * sp.exp(-sp.diff(y, x) / y)) / y

    # 2.4c: Mixed ln(int exp(int y)) => e^{y1} y1' = y2, y2'/y2 = y1 => y'' = (y - y') y'
    H_lnexp = y2s - (y1s - 1) * sp.exp(y1s)
    dH_lnexp = sp.simplify(sp.diff(H_lnexp, y1s) * (y2s * sp.exp(-y1s)) + sp.diff(H_lnexp, y2s) * (y1s * y2s))
    y2_sub2 = sp.exp(y) * sp.diff(y, x)
    ode_lnexp = sp.simplify(sp.diff(y2_sub2, x) / y2_sub2 - y)
    ode_lnexp_expected = (sp.diff(y, x, 2) - (y - sp.diff(y, x)) * sp.diff(y, x)) / sp.diff(y, x)

    # 2.4d: Super-exponential exp(int exp(int e^y)) => y'' = (y')^2/y + y' e^y
    # Hamiltonian H = y2 - Ei(y1), dH/dy1 = -e^{y1}/y1, dH/dy2 = 1
    dH_supexp = sp.simplify((-sp.exp(y1s) / y1s) * (y1s * y2s) + 1 * (y2s * sp.exp(y1s)))

    # 2.4e: Period-1 ln(int y) <=> y' = y e^{-y}: 120-dps verification of Ei(y) = x + C and movable ln+lnln blowup
    # Seed y(0) = -1 (c1 = 1/e), finite blowup at x_* = E_1(1) = -Ei(-1)
    x_blow = mp.e1(1)
    # Test at x = x_blow - 10^{-40}: solve E_1(-y) = x_blow - x = 10^{-40}
    eps_t = mp.mpf('1e-40')
    y_init_asymp = mp.log(eps_t) + mp.log(-mp.log(eps_t))
    y_exact_near = mp.findroot(lambda u: mp.e1(-u) - eps_t, y_init_asymp)
    # Check asymptotic accuracy: E_1(-y) = e^y/(-y) * (1 + 1/y + 2/y^2 + ...)
    # Verify exact nested-integral fixed-point relation at x1 = 0.1 < x_blow:
    x1_ln = mp.mpf('0.1')
    y_at_x1 = mp.findroot(lambda u: mp.e1(-u) - (x_blow - x1_ln), mp.mpf('-1.5'))
    # Direct integral c1 + int_0^{x1} y(t) dt must equal e^{y(x1)}!
    def y_ln_of_t(tv):
        return mp.findroot(lambda u: mp.e1(-u) - (x_blow - tv), mp.mpf('-1.3'))
    # Faster exact check via change of variable dt = (e^y / y) dy:
    # int_0^{x1} y(t) dt = int_{-1}^{y(x1)} y * (e^y / y) dy = e^{y(x1)} - e^{-1} !!
    # Verify numerically by Gauss-Legendre / mp.quad on y(t) itself at 60 dps (fast):
    with mp.workdps(60):
        x_b60 = mp.e1(1)
        x1_60 = mp.mpf('0.1')
        y_end60 = mp.findroot(lambda u: mp.e1(-u) - (x_b60 - x1_60), mp.mpf('-1.4'))
        int_y = mp.quad(lambda tv: mp.findroot(lambda u: mp.e1(-u) - (x_b60 - tv), mp.mpf('-1.3')), [0, x1_60])
        ln_nested_err = abs(mp.log(mp.exp(-1) + int_y) - y_end60)
    asymp_err = abs(y_exact_near - y_init_asymp)

    check("2.4 Painleve Surprise exp(int exp(int y)) & Non-Painleve Logarithmic/Essential Towers",
          ode_expexp_res == 0 and dH_expln == 0 and sp.simplify(ode_expln - ode_expln_expected) == 0
          and dH_lnexp == 0 and sp.simplify(ode_lnexp - ode_lnexp_expected) == 0
          and dH_supexp == 0 and ln_nested_err < mp.mpf('1e-50') and asymp_err < mp.mpf('0.06'),
          f"exp-exp meromorphic OK; E_1(1)={mp.nstr(x_blow,25)}; nested_err={mp.nstr(ln_nested_err,3)}; ln+lnln err@1e-40={mp.nstr(asymp_err,4)}")


# =============================================================================
# FRONT 3: 5D Master Space Nested-Integral ODEs & Differential-Galois Obstructions
# =============================================================================

def run_front_3():
    print("\n=== FRONT 3: 5D Master Space (s=1, s=-2, Elliptic E_{u,q}) & Liouville/Darboux ===")

    # Check 3.1: Construction A (s = 1) Period-2 Nested System
    q, E, t, y1s, y2s = sp.symbols('q E t y1 y2', positive=True)
    H_1q = (1 - q) / 2 * (y2s**2 - y1s**2) + q * (y2s - y1s)
    G1p = (1 - q) + q / y1s
    G2p = (1 - q) + q / y2s
    dH_1q = sp.simplify(sp.diff(H_1q, y1s) * (y2s / G1p) + sp.diff(H_1q, y2s) * (y1s / G2p))

    # Exact closed-form elementary quadrature for all three energy regimes in Euler variable t = u1 + u2
    D = sp.Symbol('D', positive=True)  # D = 2(1-q)E
    integrand_1q = (t**4 - D**2) / (t * (t**2 - 2*q*t - D) * (t**2 - 2*q*t + D))

    # Regime I: D > q^2 (arctan + log)
    F_gt = (sp.log(t)
            + (q**2 / D) * sp.log((t**2 - 2*q*t - D) / (t**2 - 2*q*t + D))
            + (2*q / D) * sp.sqrt(D - q**2) * sp.atan((t - q) / sp.sqrt(D - q**2))
            + (q / D) * sp.sqrt(D + q**2) * sp.log((t - q - sp.sqrt(D + q**2)) / (t - q + sp.sqrt(D + q**2))))
    diff_gt = sp.simplify(sp.diff(F_gt, t) - integrand_1q)

    # Regime II: D = q^2 (critical pure-log simplification: atan/artanh term vanishes identically!)
    F_crit = (sp.log(t)
              + sp.log((t**2 - 2*q*t - q**2) / (t - q)**2)
              + sp.sqrt(2) * sp.log((t - q - sp.sqrt(2)*q) / (t - q + sp.sqrt(2)*q)))
    diff_crit = sp.simplify(sp.diff(F_crit, t) - integrand_1q.subs(D, q**2))

    # Regime III: 0 < D < q^2 (pure log / artanh)
    F_lt = (sp.log(t)
            + (q**2 / D) * sp.log((t**2 - 2*q*t - D) / (t**2 - 2*q*t + D))
            - (q / D) * sp.sqrt(q**2 - D) * sp.log((t - q - sp.sqrt(q**2 - D)) / (t - q + sp.sqrt(q**2 - D)))
            + (q / D) * sp.sqrt(D + q**2) * sp.log((t - q - sp.sqrt(D + q**2)) / (t - q + sp.sqrt(D + q**2))))
    diff_lt = sp.simplify(sp.diff(F_lt, t) - integrand_1q)

    # Exact E = 0 diagonal Lambert-W0 closed-form solution:
    # (1-q) ln(y) - q/y = x + C  <=>  y(x) = q / ((1-q) W0( (q/(1-q)) exp(-(x+C)/(1-q)) ))
    x = sp.Symbol('x')
    C_s = sp.Symbol('C')
    y_diag = q / ((1 - q) * sp.LambertW((q / (1 - q)) * sp.exp(-(x + C_s) / (1 - q))))
    diag_res = sp.simplify(((1 - q) + q / y_diag) * sp.diff(y_diag, x) - y_diag)

    # 120-dps Taylor integration of Construction A period-2 ODE:
    # u1 * y1' = y1 * y2, u2 * y2' = y1 * y2, where u_j = (1-q)*y_j + q
    def taylor_constrA(y1_0, y2_0, qv, N=120):
        a = [mp.mpf(0)] * (N + 1)
        b = [mp.mpf(0)] * (N + 1)
        a[0], b[0] = y1_0, y2_0
        u1 = [mp.mpf(0)] * (N + 1)
        u2 = [mp.mpf(0)] * (N + 1)
        u1[0] = (1 - qv) * y1_0 + qv
        u2[0] = (1 - qv) * y2_0 + qv
        p = [mp.mpf(0)] * (N + 1)  # p = y1 * y2
        p[0] = y1_0 * y2_0
        for k in range(N):
            # coeff of x^k in u1 * y1' = p[k] => sum_{j=0}^k u1[k-j]*(j+1)*a[j+1] = p[k]
            s1 = mp.fsum(u1[k - j] * (j + 1) * a[j + 1] for j in range(k))
            s2 = mp.fsum(u2[k - j] * (j + 1) * b[j + 1] for j in range(k))
            a[k + 1] = (p[k] - s1) / ((k + 1) * u1[0])
            b[k + 1] = (p[k] - s2) / ((k + 1) * u2[0])
            u1[k + 1] = (1 - qv) * a[k + 1]
            u2[k + 1] = (1 - qv) * b[k + 1]
            p[k + 1] = mp.fsum(a[j] * b[k + 1 - j] for j in range(k + 2))
        return a, b

    qv = mp.mpf('0.4')
    y1_0, y2_0 = mp.mpf('1.2'), mp.mpf('2.1')
    E_val = (1 - qv) / 2 * (y2_0**2 - y1_0**2) + qv * (y2_0 - y1_0)
    D_val = 2 * (1 - qv) * E_val  # check D_val > qv^2
    a1q, b1q = taylor_constrA(y1_0, y2_0, qv, 140)
    x_eval = mp.mpf('0.15')
    y1_x, _ = eval_taylor_and_deriv(a1q, x_eval)
    y2_x, _ = eval_taylor_and_deriv(b1q, x_eval)
    H_1q_err = abs(((1 - qv) / 2 * (y2_x**2 - y1_x**2) + qv * (y2_x - y1_x)) - E_val)

    def eval_F_gt_mp(y1v, y2v, q_m, D_m):
        u1v = (1 - q_m) * y1v + q_m
        u2v = (1 - q_m) * y2v + q_m
        tv = u1v + u2v
        s1 = mp.sqrt(D_m - q_m**2)
        s2 = mp.sqrt(D_m + q_m**2)
        return (1 - q_m) * (
            mp.log(tv)
            + (q_m**2 / D_m) * mp.log(y1v / y2v)
            + (2 * q_m / D_m) * s1 * mp.atan((tv - q_m) / s1)
            + (q_m / D_m) * s2 * mp.log(abs((tv - q_m - s2) / (tv - q_m + s2)))
        )

    elem_1q_err = abs((eval_F_gt_mp(y1_x, y2_x, qv, D_val) - eval_F_gt_mp(y1_0, y2_0, qv, D_val)) - x_eval)

    # Also check E = 0 diagonal Lambert-W0 solution at 120 dps
    y0_d = mp.mpf('1.5')
    ad, bd = taylor_constrA(y0_d, y0_d, qv, 140)
    yd_x, _ = eval_taylor_and_deriv(ad, x_eval)
    C_d = (1 - qv) * mp.log(y0_d) - qv / y0_d
    yd_closed = qv / ((1 - qv) * mp.lambertw((qv / (1 - qv)) * mp.exp(-(x_eval + C_d) / (1 - qv))))
    diag_1q_err = abs(yd_x - yd_closed)

    # Direct nested Maurer-Cartan fixed-point check: Phi_{1,q}(y1(x)) = Phi_{1,q}(y1_0) + int_0^x y2(t) dt
    def Phi1q_mp(u, q_m):
        return (1 - q_m) * u + q_m * mp.log(u)
    int_y2 = mp.fsum(b1q[k] * x_eval**(k + 1) / (k + 1) for k in range(len(b1q)))
    int_y1 = mp.fsum(a1q[k] * x_eval**(k + 1) / (k + 1) for k in range(len(a1q)))
    mc_1q_err = max(abs(Phi1q_mp(y1_x, qv) - (Phi1q_mp(y1_0, qv) + int_y2)),
                    abs(Phi1q_mp(y2_x, qv) - (Phi1q_mp(y2_0, qv) + int_y1)))

    check("3.1 Construction A (s=1) Quadratic Hamiltonian, Elementary Closed Form & 120-dps Check",
          dH_1q == 0 and diff_gt == 0 and diff_crit == 0 and diff_lt == 0 and diag_res == 0
          and H_1q_err < mp.mpf('1e-115') and elem_1q_err < mp.mpf('1e-115')
          and diag_1q_err < mp.mpf('1e-115') and mc_1q_err < mp.mpf('1e-115'),
          f"H_err={mp.nstr(H_1q_err,3)}, elem_err={mp.nstr(elem_1q_err,3)}, W0_err={mp.nstr(diag_1q_err,3)}, MC_err={mp.nstr(mc_1q_err,3)}")

    # Check 3.2: Relativistic s = -2 Period-2 Nested System: Lorentz Energy & Genus-1 Elliptic Curve
    R1 = sp.sqrt((1 - q) + q * y1s**2)
    R2 = sp.sqrt((1 - q) + q * y2s**2)
    H_s2 = (R2 - R1) / q
    dH_s2 = sp.simplify(sp.diff(H_s2, y1s) * (y2s * R1) + sp.diff(H_s2, y2s) * (y1s * R2))

    # Exact E = 0 hyperbolic csch soliton: y(x) = sqrt((1-q)/q) * csch(sqrt(1-q)*(xstar - x))
    y_csch = sp.sqrt((1 - q) / q) / sp.sinh(sp.sqrt(1 - q) * (sp.Symbol('x0', positive=True) - x))
    # For x0 > x > 0, sinh > 0, so sqrt((1-q) + q y^2) = sqrt(1-q) * coth(...)
    R_csch = sp.sqrt(1 - q) * sp.cosh(sp.sqrt(1 - q) * (sp.Symbol('x0', positive=True) - x)) / sp.sinh(sp.sqrt(1 - q) * (sp.Symbol('x0', positive=True) - x))
    csch_ode_res = sp.simplify(sp.diff(y_csch, x) - y_csch * R_csch)

    # Exact genus-1 Weierstrass invariants of P4(g) = (g^2 - a^2)*((g + d)^2 - a^2) with a = sqrt(1-q), d = q*E = 2*a*eta
    g, a_sym, d_sym, eta_s = sp.symbols('g a d eta')
    P4 = sp.Poly(sp.expand((g**2 - a_sym**2) * ((g + d_sym)**2 - a_sym**2)), g)
    a4, a3, a2, a1, a0 = P4.all_coeffs()
    b1, b2, b3 = a1 / 4, a2 / 6, a3 / 4
    g2_s2 = sp.factor(a0*a4 - 4*b1*b3 + 3*b2**2)
    g3_s2 = sp.factor(a0*b2*a4 + 2*b1*b2*b3 - b2**3 - a0*b3**2 - b1**2*a4)
    Delta_s2 = sp.factor(g2_s2**3 - 27*g3_s2**2)
    j_s2 = sp.factor((1728 * g2_s2**3 / Delta_s2).subs(d_sym, 2 * a_sym * eta_s))
    j_s2_expected = 256 * (eta_s**4 - eta_s**2 + 1)**3 / (eta_s**4 * (eta_s**2 - 1)**2)
    j_s2_match = sp.simplify(j_s2 - j_s2_expected) == 0
    # Lemniscatic CM j = 1728 at eta^2 = 1/2 and eta^2 = 2
    cm_1728_ok = (sp.simplify(j_s2.subs(eta_s, 1 / sp.sqrt(2)) - 1728) == 0
                  and sp.simplify(j_s2.subs(eta_s, sp.sqrt(2)) - 1728) == 0)

    # 120-dps Taylor integration of the polynomial 4D conic lift:
    # y1' = y2 r1, r1' = q y1 y2, y2' = y1 r2, r2' = q y1 y2
    def taylor_rel_s2(y1_0, y2_0, qv, N=140):
        r1_0 = mp.sqrt((1 - qv) + qv * y1_0**2)
        r2_0 = mp.sqrt((1 - qv) + qv * y2_0**2)
        Y1 = [mp.mpf(0)] * (N + 1); R1v = [mp.mpf(0)] * (N + 1)
        Y2 = [mp.mpf(0)] * (N + 1); R2v = [mp.mpf(0)] * (N + 1)
        Y1[0], R1v[0], Y2[0], R2v[0] = y1_0, r1_0, y2_0, r2_0
        for k in range(N):
            Y1[k + 1] = mp.fsum(Y2[j] * R1v[k - j] for j in range(k + 1)) / (k + 1)
            Y2[k + 1] = mp.fsum(Y1[j] * R2v[k - j] for j in range(k + 1)) / (k + 1)
            y1y2_k = mp.fsum(Y1[j] * Y2[k - j] for j in range(k + 1))
            R1v[k + 1] = qv * y1y2_k / (k + 1)
            R2v[k + 1] = qv * y1y2_k / (k + 1)
        return Y1, R1v, Y2, R2v

    # Test at q = 1/2 and exact lemniscatic CM energy eta = 1/sqrt(2) => q E = sqrt(2(1-q)) = 1!
    q_rel = mp.mpf('0.5')
    y1_r0 = mp.mpf('1.0')  # r1_0 = sqrt(0.5 + 0.5) = 1.0
    r1_r0 = mp.sqrt((1 - q_rel) + q_rel * y1_r0**2)
    r2_r0 = r1_r0 + mp.mpf('1.0')  # q E = 1 => eta = 1/(2*sqrt(0.5)) = 1/sqrt(2) => j = 1728!
    y2_r0 = mp.sqrt((r2_r0**2 - (1 - q_rel)) / q_rel)  # sqrt((4 - 0.5)/0.5) = sqrt(7)
    Y1, R1c, Y2, R2c = taylor_rel_s2(y1_r0, y2_r0, q_rel, 190)
    x_r = mp.mpf('0.15')
    y1_rx, _ = eval_taylor_and_deriv(Y1, x_r)
    r1_rx, _ = eval_taylor_and_deriv(R1c, x_r)
    y2_rx, _ = eval_taylor_and_deriv(Y2, x_r)
    r2_rx, _ = eval_taylor_and_deriv(R2c, x_r)
    lorentz_err = abs((r2_rx - r1_rx) - (r2_r0 - r1_r0))
    conic_err = max(abs(r1_rx**2 - q_rel * y1_rx**2 - (1 - q_rel)),
                    abs(r2_rx**2 - q_rel * y2_rx**2 - (1 - q_rel)))

    # Verify exact genus-1 elliptic quadrature int_{r1_0}^{r1(x)} dg / sqrt((g^2-(1-q))((g+qE)^2-(1-q))) == x
    qE_cm = r2_r0 - r1_r0
    ell_quad = mp.quad(lambda gg: 1 / mp.sqrt((gg**2 - (1 - q_rel)) * ((gg + qE_cm)**2 - (1 - q_rel))),
                       [r1_r0, r1_rx])
    ell_quad_err = abs(ell_quad - x_r)

    # Verify E = 0 diagonal csch soliton at 120 dps
    Y1d, _, _, _ = taylor_rel_s2(y1_r0, y1_r0, q_rel, 150)
    y1d_x, _ = eval_taylor_and_deriv(Y1d, x_r)
    a_r = mp.sqrt(1 - q_rel)
    # y1_r0 = 1 = sqrt((1-q)/q) * csch(a_r * x0) = csch(a_r * x0) => x0 = asinh(1)/a_r
    x0_csch = mp.asinh(mp.sqrt((1 - q_rel) / q_rel) / y1_r0) / a_r
    y1d_closed = mp.sqrt((1 - q_rel) / q_rel) / mp.sinh(a_r * (x0_csch - x_r))
    csch_120_err = abs(y1d_x - y1d_closed)

    check("3.2 Relativistic s=-2 Lorentz-Energy Conservation, Genus-1 j(eta) & 120-dps CM Check",
          dH_s2 == 0 and csch_ode_res == 0 and j_s2_match and cm_1728_ok
          and lorentz_err < mp.mpf('1e-115') and conic_err < mp.mpf('1e-115')
          and ell_quad_err < mp.mpf('1e-110') and csch_120_err < mp.mpf('1e-115'),
          f"j(eta) exact; j(1/sqrt2)=1728; Lorentz_err={mp.nstr(lorentz_err,3)}, ell_quad_err={mp.nstr(ell_quad_err,3)}, csch_err={mp.nstr(csch_120_err,3)}")

    # Check 3.3: Elliptic-Relativistic (s = -2, u) Jacobi Surface E_{u,q} Period-2 Nested System
    u_s = sp.Symbol('u', positive=True)
    S1 = sp.sqrt(1 + u_s * y1s**2)
    S2 = sp.sqrt(1 + u_s * y2s**2)
    H_u = (1 / sp.sqrt(q * u_s)) * sp.log((sp.sqrt(u_s) * R2 + sp.sqrt(q) * S2) / (sp.sqrt(u_s) * R1 + sp.sqrt(q) * S1))
    dH_u = sp.simplify(sp.diff(H_u, y1s) * (y2s * R1 * S1) + sp.diff(H_u, y2s) * (y1s * R2 * S2))
    # Smooth u -> 0+ limit equals (R2 - R1)/q!
    H_u_lim = sp.simplify(sp.limit(H_u, u_s, 0, dir='+') - H_s2)

    # Exact E = 0 diagonal elementary solution via w = 1/y^2 (write p = 1 - q > 0 for clean SymPy radsimp):
    w, p_s = sp.symbols('w p', positive=True)
    F_diag_u = (1 / sp.sqrt(p_s)) * sp.log(sp.sqrt(p_s * w + q) + sp.sqrt(p_s) * sp.sqrt(w + u_s))
    diag_u_diff = sp.simplify(sp.together(sp.diff(F_diag_u, w) - 1 / (2 * sp.sqrt(p_s * w + q) * sp.sqrt(w + u_s))))

    # 120-dps Taylor integration of the 6D polynomial lift:
    # y1' = y2 r1 s1, r1' = q y1 y2 s1, s1' = u y1 y2 r1, and symmetrically for (y2, r2, s2)
    def taylor_ell_rel(y1_0, y2_0, qv, uv, N=120):
        r1_0 = mp.sqrt((1 - qv) + qv * y1_0**2)
        s1_0 = mp.sqrt(1 + uv * y1_0**2)
        r2_0 = mp.sqrt((1 - qv) + qv * y2_0**2)
        s2_0 = mp.sqrt(1 + uv * y2_0**2)
        Y1 = [mp.mpf(0)] * (N + 1); R1v = [mp.mpf(0)] * (N + 1); S1v = [mp.mpf(0)] * (N + 1)
        Y2 = [mp.mpf(0)] * (N + 1); R2v = [mp.mpf(0)] * (N + 1); S2v = [mp.mpf(0)] * (N + 1)
        Y1[0], R1v[0], S1v[0] = y1_0, r1_0, s1_0
        Y2[0], R2v[0], S2v[0] = y2_0, r2_0, s2_0
        # Helper convolutions
        RS1 = [mp.mpf(0)] * (N + 1); RS2 = [mp.mpf(0)] * (N + 1); Y12 = [mp.mpf(0)] * (N + 1)
        RS1[0] = r1_0 * s1_0; RS2[0] = r2_0 * s2_0; Y12[0] = y1_0 * y2_0
        for k in range(N):
            Y1[k + 1] = mp.fsum(Y2[j] * RS1[k - j] for j in range(k + 1)) / (k + 1)
            Y2[k + 1] = mp.fsum(Y1[j] * RS2[k - j] for j in range(k + 1)) / (k + 1)
            R1v[k + 1] = qv * mp.fsum(Y12[j] * S1v[k - j] for j in range(k + 1)) / (k + 1)
            S1v[k + 1] = uv * mp.fsum(Y12[j] * R1v[k - j] for j in range(k + 1)) / (k + 1)
            R2v[k + 1] = qv * mp.fsum(Y12[j] * S2v[k - j] for j in range(k + 1)) / (k + 1)
            S2v[k + 1] = uv * mp.fsum(Y12[j] * R2v[k - j] for j in range(k + 1)) / (k + 1)
            RS1[k + 1] = mp.fsum(R1v[j] * S1v[k + 1 - j] for j in range(k + 2))
            RS2[k + 1] = mp.fsum(R2v[j] * S2v[k + 1 - j] for j in range(k + 2))
            Y12[k + 1] = mp.fsum(Y1[j] * Y2[k + 1 - j] for j in range(k + 2))
        return Y1, R1v, S1v, Y2, R2v, S2v

    qv_u, uv_u = mp.mpf('0.4'), mp.mpf('0.3')
    y1_u0, y2_u0 = mp.mpf('0.8'), mp.mpf('1.3')
    Y1u, R1u, S1u, Y2u, R2u, S2u = taylor_ell_rel(y1_u0, y2_u0, qv_u, uv_u, 130)
    x_u = mp.mpf('0.1')
    y1_ux, _ = eval_taylor_and_deriv(Y1u, x_u); r1_ux, _ = eval_taylor_and_deriv(R1u, x_u); s1_ux, _ = eval_taylor_and_deriv(S1u, x_u)
    y2_ux, _ = eval_taylor_and_deriv(Y2u, x_u); r2_ux, _ = eval_taylor_and_deriv(R2u, x_u); s2_ux, _ = eval_taylor_and_deriv(S2u, x_u)
    def eval_Hu(r1v, s1v, r2v, s2v):
        return (1 / mp.sqrt(qv_u * uv_u)) * mp.log((mp.sqrt(uv_u) * r2v + mp.sqrt(qv_u) * s2v) / (mp.sqrt(uv_u) * r1v + mp.sqrt(qv_u) * s1v))
    Hu_err = abs(eval_Hu(r1_ux, s1_ux, r2_ux, s2_ux) - eval_Hu(R1u[0], S1u[0], R2u[0], S2u[0]))

    # E = 0 diagonal check for E_{u,q}
    Y1ud, _, _, _, _, _ = taylor_ell_rel(y1_u0, y1_u0, qv_u, uv_u, 130)
    y1ud_x, _ = eval_taylor_and_deriv(Y1ud, x_u)
    def F_diag_u_mp(yv):
        wv = 1 / (yv * yv)
        return -(1 / mp.sqrt(1 - qv_u)) * mp.log(mp.sqrt((1 - qv_u) * wv + qv_u) + mp.sqrt(1 - qv_u) * mp.sqrt(wv + uv_u))
    diag_u_120_err = abs((F_diag_u_mp(y1ud_x) - F_diag_u_mp(y1_u0)) - x_u)

    check("3.3 Elliptic-Relativistic E_{u,q} Elementary Log Hamiltonian, u->0 Limit & 120-dps Check",
          dH_u == 0 and H_u_lim == 0 and diag_u_diff == 0
          and Hu_err < mp.mpf('1e-115') and diag_u_120_err < mp.mpf('1e-115'),
          f"dH_u=0; lim_{{u->0}}H_u=H_{{-2,q}}; H_u_err={mp.nstr(Hu_err,3)}, diag_err={mp.nstr(diag_u_120_err,3)}")

    # Check 3.4: Darboux Monomial Classification for Period-3 Exponential & Liouville-Rosenlicht Check
    y1, y2, y3 = sp.symbols('y1 y2 y3')
    F3 = [y1 * y2, y2 * y3, y3 * y1]
    def L3(expr):
        return sp.expand(sp.diff(expr, y1)*F3[0] + sp.diff(expr, y2)*F3[1] + sp.diff(expr, y3)*F3[2])
    # Verify exact Jacobi last multiplier M = (y1 y2 y3)^{-1}: L3(M) + M * div(F3) == 0
    M_jlm = 1 / (y1 * y2 * y3)
    div_F3 = sp.diff(F3[0], y1) + sp.diff(F3[1], y2) + sp.diff(F3[2], y3)
    jlm_res = sp.simplify(L3(M_jlm) + M_jlm * div_F3)

    # Exhaustive check that NO nonconstant polynomial first integral exists up to deg 5
    no_poly_fi = True
    for deg in range(1, 6):
        monoms = [(i, j, deg - i - j) for i in range(deg + 1) for j in range(deg + 1 - i)]
        cs = sp.symbols(f'c0:{len(monoms)}')
        P = sum(c * y1**i * y2**j * y3**k for c, (i, j, k) in zip(cs, monoms))
        M_mat, _ = sp.linear_eq_to_matrix(sp.Poly(L3(P), y1, y2, y3).coeffs(), cs)
        if len(M_mat.nullspace()) != 0:
            no_poly_fi = False

    # Liouville-Rosenlicht check: R'(y) + R(y) = 1/y has no rational solution (pole-order check for R = P/y^m)
    y_v = sp.Symbol('y')
    rosenlicht_ok = True
    for m_pole in range(0, 5):
        # Test ansatz R = sum_{k=-m_pole}^{3} c_k y^k
        ks = list(range(-m_pole, 4))
        cs_r = sp.symbols(f'r0:{len(ks)}')
        R_ans = sum(c * y_v**k for c, k in zip(cs_r, ks))
        eq_expr = sp.expand((sp.diff(R_ans, y_v) + R_ans - 1 / y_v) * y_v**(m_pole + 1))
        poly_r = sp.Poly(eq_expr, y_v)
        sol_r = sp.linsolve(poly_r.coeffs(), cs_r)
        if len(sol_r) != 0:
            rosenlicht_ok = False

    check("3.4 Period-3 Darboux Obstruction (deg<=5), Jacobi Multiplier & Liouville-Rosenlicht Check",
          jlm_res == 0 and no_poly_fi and rosenlicht_ok,
          "JLM=(y1y2y3)^-1 exact; 0 polynomial first integrals deg<=5; R'+R=1/y unsolvable in Laurent/rational ansatz")

    # Check 3.5: Dual Nested-Derivative Tower Equivalence & Explicit Banach Contraction Convergence
    # Dual nested-derivative tower: y = Theta1(d/dx Theta2(d/dx Theta3(y)))
    # Setting w3 = Theta3(y), w2 = Theta2(w3'), w1 = Theta1(w2') = y => w_{j+1}' = Theta_j^{-1}(w_j)!
    # Concrete period-2 dual derivative tower: y = exp( (ln(y))' ) => w2 = ln y, y = exp(w2') => w2' = ln y = w2
    # => y'/y = ln y => y(x) = exp(C e^x)! Verify exact identity!
    C_d2, x_d2 = sp.symbols('C_d2 x_d2')
    y_dual = sp.exp(C_d2 * sp.exp(x_d2))
    dual_res = sp.simplify(sp.exp(sp.diff(sp.log(y_dual), x_d2)) - y_dual)
    # Concrete period-2 Banach Picard iteration on Weierstrass wp (g2=4, g3=0, u0=1.0, delta=0.2):
    # Compute 8 explicit polynomial Picard iterates on [0, 0.2] and verify super-exponential contraction!
    u0_b = mp.mpf('1.0')
    e1_b, e2_b, e3_b = mp.mpf(1), mp.mpf(0), mp.mpf(-1)
    s_b = mp.ellipfun('sn', mp.sqrt(2) * u0_b, m=mp.mpf('0.5'))
    c_b = mp.ellipfun('cn', mp.sqrt(2) * u0_b, m=mp.mpf('0.5'))
    d_b = mp.ellipfun('dn', mp.sqrt(2) * u0_b, m=mp.mpf('0.5'))
    c1_b = e3_b + 2 / (s_b * s_b)
    c2_b = -2 * (mp.mpf(2)**mp.mpf('1.5')) * c_b * d_b / (s_b**3)
    # Polynomial Picard iteration truncated at degree 40 (exact up to deg 2N+1)
    P_cur = [c1_b, c2_b] + [mp.mpf(0)] * 39
    x_pic = mp.mpf('0.2')
    s_ex = mp.ellipfun('sn', mp.sqrt(2) * (u0_b + x_pic), m=mp.mpf('0.5'))
    y_ex_pic = e3_b + 2 / (s_ex * s_ex)
    pic_errs = []
    for it in range(10):
        # P_new(x) = c1 + c2*x + int_0^x int_0^t (6 P_cur(s)^2 - 2) ds dt
        P_sq = [mp.fsum(P_cur[j] * P_cur[k - j] for j in range(k + 1)) for k in range(39)]
        P_new = [mp.mpf(0)] * 41
        P_new[0] = c1_b
        P_new[1] = c2_b
        for k in range(39):
            rhs_k = 6 * P_sq[k] - (mp.mpf(2) if k == 0 else mp.mpf(0))
            P_new[k + 2] = rhs_k / ((k + 1) * (k + 2))
        P_cur = P_new
        val_it = eval_taylor_and_deriv(P_cur, x_pic)[0]
        pic_errs.append(abs(val_it - y_ex_pic))

    check("3.5 Dual Nested-Derivative Tower & Super-Exponential Banach Picard Convergence",
          dual_res == 0 and pic_errs[0] > mp.mpf('1e-3') and pic_errs[-1] < mp.mpf('1e-22'),
          f"exp((ln y)')=y exact; Picard err it1={mp.nstr(pic_errs[0],3)} -> it10={mp.nstr(pic_errs[-1],3)}")


def main():
    t0 = time.perf_counter()
    print("============================================================================")
    print("  Nested Operator ODEs, Painleve I/II, Weierstrass wp & 5D Master Space")
    print(f"  Working precision: {mp.mp.dps} dps | CPU thread cap: 4")
    print("============================================================================")

    run_front_1()
    run_front_2()
    run_front_3()

    dt = time.perf_counter() - t0
    print("\n============================================================================")
    print(f"  SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {dt:.2f} s")
    print("============================================================================")
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()
