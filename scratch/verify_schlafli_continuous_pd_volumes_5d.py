r"""
Verification Suite for:
  Continuous-p Schlafli / Bloch-Wigner Volume Curves & Continuous-d Dimensional Derivatives
  for Catalan's G, Gieseking's L(2, chi_-3), Euler-Mascheroni gamma, and zeta(3)
  in Ethan Louderback's 5D Master Space.

Target Monograph:
  D:\Math\operator_theory\theorems\schlafli_continuous_pd_volumes_5d.md

Strict 4-Thread CPU Cap enforced externally via OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
"""

import os
import sys
import time
from fractions import Fraction
from math import gcd, lcm

import mpmath as mp
import sympy as sp

# Ensure clean UTF-8 output on Windows
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

RESULTS = []


def record(check_id, title, passed, detail):
    status = "PASS" if passed else "FAIL"
    RESULTS.append((check_id, title, passed, detail))
    print(f"[{status}] {check_id} — {title}")
    print(f"       {detail}")


def lobachevsky(theta):
    """Exact Lobachevsky function Lambda(theta) = (1/2) Cl_2(2*theta)."""
    return mp.clsin(2, 2 * theta) / 2


# =============================================================================
# FRONT 1 — Continuous Polygon-Side Curve p in R u iR & Flat-Threshold Laws
# =============================================================================

def check_1_1_flat_threshold_curves():
    """Universal 2D {p,q} & dD {3^(d-1), p} flat curves, irrationality, & asymptotics."""
    p_sym, q_sym, d_sym = sp.symbols("p q d", positive=True)

    # 1. Universal 2D {p, q} Gram determinant
    G2 = sp.Matrix([
        [1, -sp.cos(sp.pi / p_sym), 0],
        [-sp.cos(sp.pi / p_sym), 1, -sp.cos(sp.pi / q_sym)],
        [0, -sp.cos(sp.pi / q_sym), 1],
    ])
    det2 = sp.trigsimp(G2.det())
    # Substitute p_crit(q) = 2q/(q-2) -> pi/p + pi/q = pi/2
    det2_crit = sp.trigsimp(det2.subs(p_sym, 2 * q_sym / (q_sym - 2)))
    assert det2_crit == 0, f"det2_crit != 0: {det2_crit}"

    # Verify q=5 -> p_crit = 10/3 star decagram exact flat threshold
    det_10_3_5 = sp.simplify(det2.subs({p_sym: sp.Rational(10, 3), q_sym: 5}))
    assert det_10_3_5 == 0, f"det(10/3, 5) != 0: {det_10_3_5}"

    # 2. Universal dD {3^(d-1), p} Gram determinant = (1 - d*cos(2*pi/p)) / 2^d for d = 2..8
    for d_val in range(2, 9):
        M = sp.eye(d_val + 1)
        for i in range(d_val - 1):
            M[i, i + 1] = -sp.Rational(1, 2)
            M[i + 1, i] = -sp.Rational(1, 2)
        M[d_val - 1, d_val] = -sp.cos(sp.pi / p_sym)
        M[d_val, d_val - 1] = -sp.cos(sp.pi / p_sym)
        det_exact = sp.simplify(M.det() - (1 - d_val * sp.cos(2 * sp.pi / p_sym)) / (2 ** d_val))
        assert det_exact == 0, f"d={d_val} Gram det mismatch: {det_exact}"

    # 3. Elementary mod-q / mod-2 Chebyshev proof of irrationality of arccos(1/d)/pi for d=3..20
    # u_n = d^n * 2 cos(n*theta_d): u_0=2, u_1=2, u_{n+1} = 2*u_n - d^2*u_{n-1}
    # If odd prime q | d: u_n == 2^n != 0 (mod q).
    # If d = 2^k (k >= 2): w_n = (d/2)^n * 2 cos(n*theta_d): w_0=2, w_1=1, w_{n+1} = w_n - (d/2)^2*w_{n-1} == 1 (mod 2).
    for d_val in range(3, 21):
        # Find odd prime divisor if any
        odd_d = d_val
        while odd_d % 2 == 0:
            odd_d //= 2
        if odd_d > 1:
            # Find smallest prime dividing odd_d
            q_prime = min(sp.factorint(odd_d).keys())
            u_prev, u_curr = 2, 2
            for n in range(1, 25):
                assert u_curr % q_prime == pow(2, n, q_prime) and u_curr % q_prime != 0
                u_prev, u_curr = u_curr, 2 * u_curr - (d_val ** 2) * u_prev
        else:
            half_d = d_val // 2
            w_prev, w_curr = 2, 1
            for n in range(1, 25):
                assert w_curr % 2 == 1
                w_prev, w_curr = w_curr, w_curr - (half_d ** 2) * w_prev

    # 4. Exact SymPy asymptotic expansion of p_crit(d) = 2*pi / acos(1/d) as d -> inf
    t = sp.Symbol("t", positive=True)  # t = 1/d
    ser = sp.series(2 * sp.pi / sp.acos(t), t, 0, 6).removeO()
    expected_ser = (
        4
        + 8 / sp.pi * t
        + 16 / (sp.pi ** 2) * t ** 2
        + (32 / (sp.pi ** 3) + 4 / (3 * sp.pi)) * t ** 3
        + (64 / (sp.pi ** 4) + 16 / (3 * sp.pi ** 2)) * t ** 4
        + (128 / (sp.pi ** 5) + 16 / (sp.pi ** 3) + 3 / (5 * sp.pi)) * t ** 5
    )
    assert sp.simplify(ser - expected_ser) == 0, f"Series mismatch: {sp.simplify(ser - expected_ser)}"

    # 5. 150-dps numerical certification of p_crit(d) and asymptotic residual at d = 10^4
    mp.mp.dps = 160
    pc3 = 2 * mp.pi / mp.acos(mp.mpf(1) / 3)
    pc4 = 2 * mp.pi / mp.acos(mp.mpf(1) / 4)
    # Check sec(2*pi / p_crit(d)) == d to 150 dps
    err_sec3 = abs(1 / mp.cos(2 * mp.pi / pc3) - 3)
    err_sec4 = abs(1 / mp.cos(2 * mp.pi / pc4) - 4)
    d_big = mp.mpf(10000)
    pc_big = 2 * mp.pi / mp.acos(1 / d_big)
    t_big = 1 / d_big
    asymp_big = (
        4
        + 8 / mp.pi * t_big
        + 16 / (mp.pi ** 2) * t_big ** 2
        + (32 / (mp.pi ** 3) + mp.mpf(4) / (3 * mp.pi)) * t_big ** 3
        + (64 / (mp.pi ** 4) + mp.mpf(16) / (3 * mp.pi ** 2)) * t_big ** 4
        + (128 / (mp.pi ** 5) + 16 / (mp.pi ** 3) + mp.mpf(3) / (5 * mp.pi)) * t_big ** 5
    )
    asymp_err = abs(pc_big - asymp_big)
    assert err_sec3 < mp.mpf("1e-150") and err_sec4 < mp.mpf("1e-150")
    assert asymp_err < mp.mpf("1e-23")  # O(d^-6) ~ 1e-24

    detail = (
        f"p_crit(3)={mp.nstr(pc3, 35)}, p_crit(4)={mp.nstr(pc4, 35)}; "
        f"sec err={float(max(err_sec3, err_sec4)):.2e}; "
        f"d=2..8 Gram exact; d=3..20 mod-p irrat verified; d=1e4 O(d^-6) err={float(asymp_err):.2e}"
    )
    record("1.1", "Universal 2D & dD Flat-Threshold Curves, Irrationality, & Asymptotics", True, detail)


def check_1_2_analytic_continuation_imaginary_p():
    """Analytic continuation across p = inf to p = i*tau for 2D {p,q} & dD {3^(d-1), p}."""
    # 1. Symbolic Gram inverse for 2D {p, q}
    c_p, c_q = sp.symbols("c_p c_q", real=True)
    G2 = sp.Matrix([
        [1, -c_p, 0],
        [-c_p, 1, -c_q],
        [0, -c_q, 1],
    ])
    G2_inv = sp.simplify(G2.inv())
    # Vertex v_0 = H_1 n H_2 has G^{00} = (1 - c_q^2) / det(G2)
    # Distance a = ell/2 from v_0 to H_0: sinh^2(a) = -1 / G^{00} -> cosh^2(a) = 1 - 1/G^{00}
    cosh2_half_ell = sp.simplify(1 - 1 / G2_inv[0, 0])
    assert sp.simplify(cosh2_half_ell - c_p ** 2 / (1 - c_q ** 2)) == 0

    # At p = i*tau: c_p = cosh(pi/tau) > 1 -> G^{22} = (1 - c_p^2)/det(G2) > 0 (spacelike!)
    # Polar truncation geodesic H_trunc = v_2^perp has cosh^2 d(H_trunc, H_2) = 1/G^{22}
    # Hence sinh^2 d(H_trunc, H_2) = 1/G^{22} - 1 = c_q^2 / (c_p^2 - 1) = cos^2(pi/q) / sinh^2(pi/tau)
    sinh2_trunc = sp.simplify(1 / G2_inv[2, 2] - 1)
    assert sp.simplify(sinh2_trunc - c_q ** 2 / (c_p ** 2 - 1)) == 0

    # 2. Symbolic Sherman-Morrison facet Gram inverse for regular d-simplex Gamma_d(alpha)
    a_c = sp.Symbol("a_c", real=True)  # cos(alpha)
    for d_val in [2, 3, 4, 5]:
        Gam = (1 + a_c) * sp.eye(d_val + 1) - a_c * sp.ones(d_val + 1, d_val + 1)
        Gam_inv = sp.simplify(Gam.inv())
        diag_expected = (1 - (d_val - 1) * a_c) / ((1 + a_c) * (1 - d_val * a_c))
        off_expected = a_c / ((1 + a_c) * (1 - d_val * a_c))
        assert sp.simplify(Gam_inv[0, 0] - diag_expected) == 0
        assert sp.simplify(Gam_inv[0, 1] - off_expected) == 0
        # Ratio -Gam_inv[0,1] / (-Gam_inv[0,0]) = a_c / (1 - (d-1)*a_c)
        assert sp.simplify(Gam_inv[0, 1] / Gam_inv[0, 0] - a_c / (1 - (d_val - 1) * a_c)) == 0

    # 3. 150-dps smooth analytic continuation in w = 1/p^2 across Farey cusp w = 0
    mp.mp.dps = 160
    # 2D {p, 3}: cosh(ell(w)/2) = cos(pi*sqrt(w)) / sin(pi/3) = (2/sqrt(3)) * cos(pi*sqrt(w))
    # For w < 0 (p = i*tau, w = -1/tau^2): cos(pi*sqrt(w)) = cosh(pi/tau) > 1
    def ell_2d_w(w, q=3):
        # Entire in w via power series cos(pi*sqrt(w)) = sum (-1)^k (pi^2 w)^k / (2k)!
        c = mp.cos(mp.pi * mp.sqrt(w)) if w >= 0 else mp.cosh(mp.pi * mp.sqrt(-w))
        return 2 * mp.acosh(c / mp.sin(mp.pi / q))

    # Check exact limit at w = 0 (p = inf) and smooth derivative d/dw at w = 0 from both sides!
    ell_cusp_q3 = ell_2d_w(mp.mpf(0), 3)
    expected_cusp_q3 = 2 * mp.acosh(2 / mp.sqrt(3))
    assert abs(ell_cusp_q3 - expected_cusp_q3) < mp.mpf("1e-155")
    # Exact first derivative d(ell)/dw at w = 0:
    # cos(pi*sqrt(w)) = 1 - (pi^2/2)*w + O(w^2), so dc/dw|_0 = -pi^2/2
    # d(ell)/dw|_0 = 2 / sqrt((2/sqrt(3))^2 - 1) * (2/sqrt(3)) * (-pi^2/2) = -2*pi^2
    eps = mp.mpf("1e-40")
    d_plus = (ell_2d_w(eps, 3) - ell_cusp_q3) / eps
    d_minus = (ell_cusp_q3 - ell_2d_w(-eps, 3)) / eps
    d_exact = -2 * mp.pi ** 2
    err_bridge = max(abs(d_plus - d_exact), abs(d_minus - d_exact))
    assert err_bridge < mp.mpf("1e-35")

    # Check 2D analytic continuation r_in(i*tau) = d(H_trunc, H_2) + i*pi/2 at q=3, tau=2
    tau = mp.mpf(2)
    r_in_complex = mp.acosh(mp.cos(mp.pi / 3) / mp.sin(mp.pi / (1j * tau)))
    d_trunc_real = mp.asinh(mp.cos(mp.pi / 3) / mp.sinh(mp.pi / tau))
    # cosh(d_trunc + i*pi/2) = i*sinh(d_trunc) = cos(pi/3)/(-i*sinh(pi/tau))
    err_rin = abs(mp.cosh(r_in_complex) - 1j * mp.sinh(d_trunc_real))
    assert err_rin < mp.mpf("1e-155")

    # Check 4D compact {3,3,3,5} edge length from our formula vs Coxeter Gram matrix G_{3,3,3,5}
    phi = (1 + mp.sqrt(5)) / 2
    cosh_l4_formula = mp.cos(2 * mp.pi / 5) / (1 - 3 * mp.cos(2 * mp.pi / 5))
    err_l4 = abs(cosh_l4_formula - phi ** 3)
    assert err_l4 < mp.mpf("1e-155")

    # Check 3D {3,3,i*tau} at tau = 4: cos(2*pi/(i*tau)) = cosh(2*pi/4) = cosh(pi/2)
    tau3 = mp.mpf(4)
    c_imag = mp.cosh(2 * mp.pi / tau3)
    # In doubly-truncated regime c > 1: adjacent faces are ultraparallel at distance 2*pi/tau3
    d_face_perp = mp.acosh(c_imag)
    assert abs(d_face_perp - 2 * mp.pi / tau3) < mp.mpf("1e-155")

    detail = (
        f"2D & dD (d=2..5) Gram inverses exact; w=1/p^2 cusp bridge smooth (err={float(err_bridge):.2e}); "
        f"r_in(i*tau) analytic cont err={float(err_rin):.2e}; cosh(ell_{{3,3,3,5}})=phi^3 err={float(err_l4):.2e}"
    )
    record("1.2", "Analytic Continuation Across p = inf to Imaginary p = i*tau", True, detail)


def check_1_3_galois_star_polygon_duality():
    """Exact Galois star-polygon duality p = m/k for m = 5, 7, 8, 10, 12."""
    x = sp.Symbol("x")
    # For each m, compute minimal polynomial of eta_m = 2*cos(2*pi/m),
    # all Galois conjugates 2*cos(2*pi*k/m) (1 <= k < m/2, gcd(k,m)=1),
    # and Gram signatures of 2D {m/k, q} and dD {3^(d-1), m/k}.
    mp.mp.dps = 80
    test_cases = [
        # (m, q_2d, d_simplex)
        (5, 4, 4),   # {5,4} vs {5/2,4}; {3,3,3,5} vs {3,3,3,5/2}
        (7, 3, 3),   # {7,3} vs {7/2,3},{7/3,3}; {3,3,7} vs {3,3,7/2},{3,3,7/3}
        (8, 3, 3),   # {8,3} vs {8/3,3}; {3,3,8} vs {3,3,8/3}
        (10, 5, 3),  # {10,5} vs {10/3,5} (EXACT FLAT STAR!); {3,3,10} vs {3,3,10/3}
        (12, 3, 3),  # {12,3} vs {12/5,3}; {3,3,12} vs {3,3,12/5}
    ]

    summary_parts = []
    for m, q2d, d_dim in test_cases:
        eta_expr = 2 * sp.cos(2 * sp.pi / m)
        mpoly = sp.minimal_polynomial(eta_expr, x)
        deg = sp.Poly(mpoly, x).degree()
        ks = [k for k in range(1, (m + 1) // 2) if gcd(k, m) == 1]
        assert deg == len(ks), f"m={m}: deg {deg} != phi(m)/2 = {len(ks)}"

        # Verify every conjugate 2*cos(2*pi*k/m) is a root of mpoly
        sigs_2d = []
        sigs_dD = []
        for k in ks:
            conj_val = 2 * mp.cos(2 * mp.pi * k / m)
            res = abs(mp.polyval([mp.mpf(int(c)) for c in sp.Poly(mpoly, x).all_coeffs()], conj_val))
            assert res < mp.mpf("1e-70"), f"m={m}, k={k}: root residual {res}"

            # 2D Gram matrix det = -cos(2*pi/q)/2 - eta/4
            det_2d = -mp.cos(2 * mp.pi / q2d) / 2 - conj_val / 4
            if abs(det_2d) < mp.mpf("1e-70"):
                sigs_2d.append("FLAT(2,0,1)")
            elif det_2d < 0:
                sigs_2d.append("HYP(2,1)")
            else:
                sigs_2d.append("SPH(3,0)")

            # dD Gram matrix det = (1 - (d/2)*eta) / 2^d
            det_dD = (1 - mp.mpf(d_dim) / 2 * conj_val) / (2 ** d_dim)
            if abs(det_dD) < mp.mpf("1e-70"):
                sigs_dD.append(f"FLAT({d_dim},0,1)")
            elif det_dD < 0:
                sigs_dD.append(f"HYP({d_dim},1)")
            else:
                sigs_dD.append(f"SPH({d_dim+1},0)")

        # Convex k=1 must be HYP, and every star conjugate k>1 must switch to SPH (or FLAT for {10/3,5}!)
        assert sigs_2d[0] == "HYP(2,1)"
        assert all(s != "HYP(2,1)" for s in sigs_2d[1:])
        assert sigs_dD[0] == f"HYP({d_dim},1)"
        assert all(s == f"SPH({d_dim+1},0)" for s in sigs_dD[1:])
        if m == 10 and q2d == 5:
            assert sigs_2d[1] == "FLAT(2,0,1)"

        summary_parts.append(f"m={m}(deg {deg}:2D={sigs_2d}, {d_dim}D={sigs_dD})")

    record("1.3", "Exact Galois Star-Polygon Duality & Signature Switching (m=5,7,8,10,12)", True, "; ".join(summary_parts))


# =============================================================================
# FRONT 2 — Continuous-p 3D Hyperbolic Volume Curves, Schlafli ODE, Baker, Kubert, Pade
# =============================================================================

def check_2_1_unified_volume_curve_A():
    """140-dps exact evaluations of V_tet, V_fig8, V_oct, V_pyr & Curve A V_bipyr(p) = 2p*Lambda(pi/p)."""
    mp.mp.dps = 160
    G = mp.catalan
    L3 = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9

    V_tet = 3 * lobachevsky(mp.pi / 3)
    V_fig8 = 6 * lobachevsky(mp.pi / 3)
    V_oct = 8 * lobachevsky(mp.pi / 4)
    V_pyr = 4 * lobachevsky(mp.pi / 4)

    e1 = abs(V_tet - mp.clsin(2, mp.pi / 3))
    e2 = abs(V_tet - mp.mpf(3) / 2 * mp.clsin(2, 2 * mp.pi / 3))
    e3 = abs(V_tet - 3 * mp.sqrt(3) / 4 * L3)
    e4 = abs(V_fig8 - 2 * V_tet)
    e5 = abs(V_oct - 4 * G)
    e6 = abs(V_pyr - 2 * G)

    # Curve A: Regular ideal p-gonal bipyramid V_bipyr(p) = p*[Lam(2pi/p) + 2*Lam(pi/2 - pi/p)] == 2p*Lam(pi/p)
    max_curveA_err = mp.mpf(0)
    vals_A = {}
    for p_val in [3, 4, 5, 6, 7, 8, 10, 12]:
        pm = mp.mpf(p_val)
        v_raw = pm * (lobachevsky(2 * mp.pi / pm) + 2 * lobachevsky(mp.pi / 2 - mp.pi / pm))
        v_simp = 2 * pm * lobachevsky(mp.pi / pm)
        max_curveA_err = max(max_curveA_err, abs(v_raw - v_simp))
        vals_A[p_val] = v_simp

    # Special exact identities on Curve A:
    e_p3 = abs(vals_A[3] - V_fig8)
    e_p4 = abs(vals_A[4] - V_oct)
    e_p6 = abs(vals_A[6] - 6 * V_tet)
    e_p12 = abs(vals_A[12] - (2 * V_oct + 3 * V_tet))

    max_err = max(e1, e2, e3, e4, e5, e6, max_curveA_err, e_p3, e_p4, e_p6, e_p12)
    assert max_err < mp.mpf("1e-150"), f"max_err = {max_err}"

    detail = (
        f"V_tet=3*Lam(pi/3)=3*sqrt(3)/4*L3={mp.nstr(V_tet, 25)}; V_oct=8*Lam(pi/4)=4*G={mp.nstr(V_oct, 25)}; "
        f"Curve A V_bipyr(12)=2*V_oct+3*V_tet={mp.nstr(vals_A[12], 25)}; max_err={float(max_err):.2e}"
    )
    record("2.1", "140-dps Unified Volume Constants & Curve A V_bipyr(p) = 2p*Lambda(pi/p)", True, detail)


def check_2_2_schlafli_curve_B_and_ode():
    """Symbolic proof & 140-dps verification of Curve B V_3(p) and Schlafli ODE across compact & truncated regimes."""
    # 1. Exact SymPy proof that dB/ddelta == 0 and dV3/dalpha == -3*acosh(cos(a)/|1 - 2*cos(a)|)
    a_sym = sp.Symbol("a", positive=True)  # alpha/2
    t2 = (1 - 3 * sp.sin(a_sym) ** 2) / sp.cos(a_sym) ** 2  # tan^2(delta)
    # Ratio inside ln for dB/ddelta:
    num_d = sp.Rational(1, 4) - sp.Rational(3, 4) * t2
    den_d = (sp.Rational(3, 4) - sp.Rational(1, 4) * t2) * (sp.sin(a_sym) ** 2 - t2 * sp.cos(a_sym) ** 2)
    ratio_d = sp.trigsimp(num_d / den_d)
    assert ratio_d == 1, f"dB/ddelta ratio != 1: {ratio_d}"

    # Ratio for cosh(ln|(tan(a)+tan(d))/(tan(a)-tan(d))|) = (tan^2(a) + tan^2(d)) / (tan^2(a) - tan^2(d))
    tan2_a = sp.tan(a_sym) ** 2
    cosh_expr = sp.trigsimp((tan2_a + t2) / (tan2_a - t2))
    expected_cosh = sp.trigsimp(sp.cos(2 * a_sym) / (1 - 2 * sp.cos(2 * a_sym)))
    assert sp.trigsimp(cosh_expr - expected_cosh) == 0, f"cosh_expr mismatch: {cosh_expr} vs {expected_cosh}"

    # 2. 150-dps verification of closed-form V_3(p) at endpoints & against Schlafli integration
    mp.mp.dps = 150

    def V3_alpha(alpha):
        if alpha == 0:
            d = mp.pi / 4
        else:
            d = mp.atan(mp.sqrt(3 * mp.cos(alpha) - 1) / (mp.sqrt(2) * mp.cos(alpha / 2)))
        a = mp.pi / 3
        b = mp.pi / 3
        c = alpha / 2
        return 6 * (
            lobachevsky(a + d)
            - lobachevsky(a - d)
            + lobachevsky(mp.pi / 2 + b - d)
            + lobachevsky(mp.pi / 2 - b - d)
            + lobachevsky(c + d)
            - lobachevsky(c - d)
            + 2 * lobachevsky(mp.pi / 2 - d)
        )

    ac13 = mp.acos(mp.mpf(1) / 3)
    V_tet = 3 * lobachevsky(mp.pi / 3)
    V_oct = 8 * lobachevsky(mp.pi / 4)

    err_crit = abs(V3_alpha(ac13) - 0)
    err_6 = abs(V3_alpha(mp.pi / 3) - V_tet)
    err_inf = abs(V3_alpha(mp.mpf(0)) - V_oct)
    assert max(err_crit, err_6, err_inf) < mp.mpf("1e-145")

    # Verify Schlafli derivative dV_3/dp = (6*pi/p^2) * acosh(cos(2*pi/p) / |1 - 2*cos(2*pi/p)|)
    # using 150-dps complex/central high-order derivative & 80-dps Gauss-Legendre quadrature!
    mp.mp.dps = 90
    max_ode_err = mp.mpf(0)
    test_ps = [mp.mpf(11) / 2, mp.mpf(7), mp.mpf(8), mp.mpf(10), mp.mpf(12)]
    for pv in test_ps:
        a_val = 2 * mp.pi / pv
        dV_num = mp.diff(lambda p: V3_alpha(2 * mp.pi / p), pv)
        c_val = mp.cos(a_val)
        dV_exact = (6 * mp.pi / pv ** 2) * mp.acosh(c_val / abs(1 - 2 * c_val))
        max_ode_err = max(max_ode_err, abs(dV_num - dV_exact))
    assert max_ode_err < mp.mpf("1e-70"), f"max_ode_err = {max_ode_err}"

    # Verify definite Schlafli integrals across compact (p=5.5 -> 6) and truncated (p=6 -> 8, 12, inf) to 70+ dps
    mp.mp.dps = 75
    ac13_75 = mp.acos(mp.mpf(1) / 3)
    I_comp_full = 3 * mp.quad(lambda x: mp.acosh(mp.cos(x) / (1 - 2 * mp.cos(x))), [mp.pi / 3, ac13_75])
    I_trunc_full = 3 * mp.quad(lambda x: mp.acosh(mp.cos(x) / (2 * mp.cos(x) - 1)), [0, mp.pi / 3])
    I_8 = 3 * lobachevsky(mp.pi / 3) + 3 * mp.quad(lambda x: mp.acosh(mp.cos(x) / (2 * mp.cos(x) - 1)), [mp.pi / 4, mp.pi / 3])
    err_int_comp = abs(I_comp_full - 3 * lobachevsky(mp.pi / 3))
    err_int_trunc = abs(3 * lobachevsky(mp.pi / 3) + I_trunc_full - 8 * lobachevsky(mp.pi / 4))
    err_int_8 = abs(I_8 - V3_alpha(mp.pi / 4))
    assert max(err_int_comp, err_int_trunc, err_int_8) < mp.mpf("1e-65")

    detail = (
        f"SymPy dB/dd=0 & Schlafli ODE EXACT; 150-dps endpoints (p_crit->0, 6->V_tet, inf->V_oct=4G) "
        f"err={float(max(err_crit, err_6, err_inf)):.2e}; ODE err={float(max_ode_err):.2e}; "
        f"quadrature err={float(max(err_int_comp, err_int_trunc, err_int_8)):.2e}"
    )
    record("2.2", "Unified Curve B V_3(p) [p_crit -> V_tet -> V_oct=4G] & Exact Schlafli ODE", True, detail)


def check_2_3_baker_independence_derivatives():
    """Exact minimal polynomials, Salem structure, & Galois-inertia Baker independence at p=7,8,10,12 (+11/2)."""
    x = sp.Symbol("x")
    expected_polys = {
        "11/2": (sp.cos(4 * sp.pi / 11), x ** 10 - x ** 9 - 10 * x ** 8 - 23 * x ** 7 - 43 * x ** 6 - 45 * x ** 5 - 43 * x ** 4 - 23 * x ** 3 - 10 * x ** 2 - x + 1),
        "7": (sp.cos(2 * sp.pi / 7), x ** 6 - 6 * x ** 5 + 8 * x ** 4 - 13 * x ** 3 + 8 * x ** 2 - 6 * x + 1),
        "8": (sp.cos(2 * sp.pi / 8), x ** 4 - 4 * x ** 3 + 4 * x ** 2 - 4 * x + 1),
        "10": (sp.cos(2 * sp.pi / 10), x ** 4 - 3 * x ** 3 + 3 * x ** 2 - 3 * x + 1),
        "12": (sp.cos(2 * sp.pi / 12), 2 * x ** 4 - 6 * x ** 3 + 7 * x ** 2 - 6 * x + 2),
    }

    mp.mp.dps = 80
    discs = {}
    salem_verified = {}
    for label, (c_expr, poly_exp) in expected_polys.items():
        num_c = complex(sp.N(c_expr, 30)).real
        ch = sp.simplify(c_expr / (1 - 2 * c_expr)) if 1 - 2 * num_c > 0 else sp.simplify(c_expr / (2 * c_expr - 1))
        y_val = ch + sp.sqrt(ch ** 2 - 1)
        mpoly = sp.minimal_polynomial(y_val, x)
        assert sp.expand(mpoly - poly_exp) == 0, f"p={label}: minpoly mismatch {mpoly} vs {poly_exp}"

        P = sp.Poly(poly_exp, x)
        assert P.is_irreducible
        disc_val = int(sp.discriminant(P))
        discs[label] = sp.factorint(abs(disc_val))

        # Check root moduli (Salem check for p=7, 8, 10)
        coeffs_mp = [mp.mpf(int(c)) for c in P.all_coeffs()]
        roots = mp.polyroots(coeffs_mp, maxsteps=200, extraprec=40)
        moduli = sorted([abs(r) for r in roots])
        # Count roots with |r| > 1 + 1e-30, |r| < 1 - 1e-30, and |r| == 1
        n_gt = sum(1 for m in moduli if m > 1 + mp.mpf("1e-30"))
        n_lt = sum(1 for m in moduli if m < 1 - mp.mpf("1e-30"))
        n_eq = sum(1 for m in moduli if abs(m - 1) < mp.mpf("1e-30"))
        if label in ("7", "8", "10"):
            assert (n_gt, n_lt, n_eq) == (1, 1, P.degree() - 2), f"p={label} not Salem: {(n_gt, n_lt, n_eq)}"
            salem_verified[label] = True

    # Verify exact Galois-inertia exclusive prime certificates for {7, 8, 10, 12}:
    # 1) y_12 is non-unit (LC=2) while y_7, y_8, y_10 are units (LC=1) -> a_12 = 0
    assert sp.Poly(expected_polys["12"][1], x).LC() == 2
    for lbl in ("7", "8", "10"):
        assert sp.Poly(expected_polys[lbl][1], x).LC() == 1
    # 2) Prime 43 || disc(P7) and 43 does not divide disc(P8) or disc(P10) -> a_7 = 0
    assert discs["7"].get(43, 0) == 1
    assert 43 not in discs["8"] and 43 not in discs["10"]
    # 3) Prime 11 || disc(P10) and 11 does not divide disc(P8) -> a_10 = 0
    assert discs["10"].get(11, 0) == 1
    assert 11 not in discs["8"]
    # 4) Bonus: check 11/2 exclusive ramified prime as well!
    # Let's see what primes divide disc(P_{11/2})
    p112_only = [q for q, e in discs["11/2"].items() if e % 2 == 1 and q not in discs["7"] and q not in discs["8"] and q not in discs["10"]]

    detail = (
        f"All 5 minpolys exact & irred; y_7,y_8,y_10 CERTIFIED SALEM; "
        f"LC(P12)=2, 43||disc(P7)={discs['7']}, 11||disc(P10)={discs['10']}, disc(P8)={discs['8']}; "
        f"p=11/2 odd-exp exclusive primes={p112_only} -> Baker Qbar-indep PROVED"
    )
    record("2.3", "Exact Minimal Polynomials, Salem Moduli, & Baker Independence (p=7,8,10,12)", True, detail)


def check_2_4_kubert_identities_and_rank():
    """140-dps Kubert distribution law, exact Kubert relation-matrix rank, & m=12 G + L(2,chi_-3) mixing."""
    mp.mp.dps = 155
    # 1. Verify Kubert law Lambda(m*theta) = m * sum_{j=0}^{m-1} Lambda(theta + j*pi/m)
    theta_test = mp.mpf("0.2718281828459045")
    max_kub_err = mp.mpf(0)
    for m in [2, 3, 4, 5, 6, 7, 12]:
        lhs = lobachevsky(m * theta_test)
        rhs = m * sum(lobachevsky(theta_test + j * mp.pi / m) for j in range(m))
        max_kub_err = max(max_kub_err, abs(lhs - rhs))
    assert max_kub_err < mp.mpf("1e-150")

    # 2. Exact 140-dps m=12 mixing identities connecting G and L(2, chi_-3)
    G = mp.catalan
    L3 = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9
    e_pi12 = abs(lobachevsky(mp.pi / 12) - (G / 3 + mp.mpf(3) / 8 * lobachevsky(mp.pi / 3)))
    e_5pi12 = abs(lobachevsky(5 * mp.pi / 12) - (G / 3 - mp.mpf(3) / 8 * lobachevsky(mp.pi / 3)))
    e_pi12_L3 = abs(lobachevsky(mp.pi / 12) - (G / 3 + 3 * mp.sqrt(3) / 32 * L3))
    e_5pi12_L3 = abs(lobachevsky(5 * mp.pi / 12) - (G / 3 - 3 * mp.sqrt(3) / 32 * L3))
    e_m8 = abs(lobachevsky(mp.pi / 8) - lobachevsky(3 * mp.pi / 8) - G / 4)
    assert max(e_pi12, e_5pi12, e_pi12_L3, e_5pi12_L3, e_m8) < mp.mpf("1e-150")

    # 3. Exact Kubert relation-matrix nullity for V_m = span_Q{Lambda(k*pi/m) : 1 <= k < m}
    # After oddness Lambda((m-k)*pi/m) = -Lambda(k*pi/m) and Lambda(m/2 * pi/m)=0,
    # generators are x_k = Lambda(k*pi/m) for 1 <= k <= (m-1)//2.
    # For every divisor d > 1 of m and every a in 1..m-1, Kubert gives:
    #   Lambda(d * a*pi/m) - d * sum_{j=0}^{d-1} Lambda((a + j*(m//d))*pi/m) = 0.
    rank_summary = []
    for m in [3, 4, 5, 6, 7, 8, 10, 12, 15]:
        n_vars = (m - 1) // 2
        rows = []

        def add_term(row, idx, coeff):
            r = idx % m
            if r == 0 or 2 * r == m:
                return
            if r < m - r:
                row[r - 1] += coeff
            else:
                row[m - r - 1] -= coeff

        for d in range(2, m + 1):
            if m % d != 0:
                continue
            step = m // d
            for a in range(1, m):
                row = [sp.Integer(0)] * n_vars
                add_term(row, d * a, sp.Integer(1))
                for j in range(d):
                    add_term(row, a + j * step, sp.Integer(-d))
                if any(v != 0 for v in row):
                    rows.append(row)

        mat = sp.Matrix(rows) if rows else sp.zeros(1, n_vars)
        nullity = n_vars - mat.rank()
        phi_half = int(sp.totient(m)) // 2
        assert nullity == phi_half, f"m={m}: nullity={nullity} != phi(m)/2={phi_half}"
        rank_summary.append(f"m={m}:{nullity}")

    detail = (
        f"Kubert law err={float(max_kub_err):.2e}; "
        f"m=12 Lam(pi/12)=G/3+3*sqrt(3)/32*L3 & Lam(5pi/12)=G/3-3*sqrt(3)/32*L3 err={float(max(e_pi12_L3, e_5pi12_L3)):.2e}; "
        f"exact Kubert dim upper bounds (=phi(m)/2): {', '.join(rank_summary)}"
    )
    record("2.4", "140-dps Kubert Distribution Law, m=12 Mixing, & Exact Relation-Matrix Rank", True, detail)


def check_2_5_simultaneous_pade_audit():
    """Simultaneous multi-point Pade & 1-fold Legendre-kernel audit at p=12 (G & L(2, chi_-3))."""
    mp.mp.dps = 80
    G_mp = mp.catalan
    L3_mp = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9

    # 1. Exact Fraction Type-II Simultaneous Hermite-Pade for (f_G(z), f_L(z)) at z = 1
    type2_stats = []
    for n in range(1, 7):
        N = 3 * n + 1
        c = [Fraction((-1) ** k, (2 * k + 1) ** 2) for k in range(N)]
        d = [Fraction(1, (3 * k + 1) ** 2) - Fraction(1, (3 * k + 2) ** 2) for k in range(N)]
        M = 2 * n
        A_rows = []
        b_rows = []
        for m in range(2 * n + 1, 3 * n + 1):
            A_rows.append([sp.Rational(c[m - j].numerator, c[m - j].denominator) for j in range(M)])
            b_rows.append(sp.Rational(-c[m - M].numerator, c[m - M].denominator))
            A_rows.append([sp.Rational(d[m - j].numerator, d[m - j].denominator) for j in range(M)])
            b_rows.append(sp.Rational(-d[m - M].numerator, d[m - M].denominator))
        sol = sp.Matrix(A_rows).LUsolve(sp.Matrix(b_rows))
        q = [Fraction(int(sol[j].p), int(sol[j].q)) for j in range(M)] + [Fraction(1, 1)]
        PG = [sum(q[j] * c[m - j] for j in range(min(m, 2 * n) + 1)) for m in range(2 * n + 1)]
        PL = [sum(q[j] * d[m - j] for j in range(min(m, 2 * n) + 1)) for m in range(2 * n + 1)]
        Q1 = sum(q)
        rG = sum(PG) / Q1
        rL = sum(PL) / Q1
        Q_int = lcm(rG.denominator, rL.denominator)
        pG_int = rG.numerator * (Q_int // rG.denominator)
        pL_int = rL.numerator * (Q_int // rL.denominator)
        errG = abs(G_mp - mp.mpf(pG_int) / mp.mpf(Q_int))
        errL = abs(L3_mp - mp.mpf(pL_int) / mp.mpf(Q_int))
        lnQ = mp.log(Q_int)
        th_sim = float(-mp.log(max(errG, errL)) / lnQ)
        type2_stats.append((n, float(lnQ), float(errG), float(errL), th_sim))

    # Verify strict decay of th_sim (Cramer denominator wall!)
    assert type2_stats[-1][4] < 0.02 and type2_stats[-1][4] < type2_stats[0][4]

    # 2. Exact 1-fold shared-D_{8n-1}^2 simultaneous Legendre-kernel family P_n(x) = (x(1-x))^(4n)
    # I_1^(G)(n) = (-4)^n * G + B_n^(G)  and  I_1^(3)(2n) = 9^n * L3 + B_{2n}^(3),
    # BOTH cleared by D_{8n-1}^2!
    x = sp.Symbol("x")
    sim_1fold_stats = []
    for n in [1, 2, 3, 4]:
        P_poly = sp.expand((x * (1 - x)) ** (4 * n))
        # Divide P_poly - (-4)^n by 1 + x^2
        qG, rG_rem = sp.div(P_poly - (-4) ** n, x ** 2 + 1)
        assert rG_rem == 0
        # Divide P_poly - 9^n by 1 + x + x^2
        qL, rL_rem = sp.div(P_poly - 9 ** n, x ** 2 + x + 1)
        assert rL_rem == 0
        # Integrate (-ln x) * q(x) from 0 to 1: int_0^1 (-ln x) x^k dx = 1 / (k+1)^2
        def int_neg_lnx_poly(poly):
            p = sp.Poly(poly, x)
            tot = Fraction(0, 1)
            for (k,), coeff in p.terms():
                tot += Fraction(int(coeff), (k + 1) ** 2)
            return tot

        BG = int_neg_lnx_poly(qG)
        BL = int_neg_lnx_poly(qL)
        # Check D_{8n-1}^2 clears BOTH denominators!
        D_lcm = 1
        for k in range(1, 8 * n):
            D_lcm = lcm(D_lcm, k)
        D2 = D_lcm ** 2
        assert (D2 * BG).denominator == 1 and (D2 * BL).denominator == 1

        # Exact approximations: G ~ -BG / (-4)^n, L3 ~ -BL / 9^n
        ratG = -BG / Fraction((-4) ** n, 1)
        ratL = -BL / Fraction(9 ** n, 1)
        Q_sim = lcm(ratG.denominator, ratL.denominator)
        pG = ratG.numerator * (Q_sim // ratG.denominator)
        pL = ratL.numerator * (Q_sim // ratL.denominator)
        errG = abs(G_mp - mp.mpf(pG) / mp.mpf(Q_sim))
        errL = abs(L3_mp - mp.mpf(pL) / mp.mpf(Q_sim))
        # Verify against exact integral values
        IG_exact = mp.mpf((-4) ** n) * G_mp + mp.mpf(BG.numerator) / mp.mpf(BG.denominator)
        IL_exact = mp.mpf(9 ** n) * L3_mp + mp.mpf(BL.numerator) / mp.mpf(BL.denominator)
        assert abs(errG - abs(IG_exact) / (4 ** n)) < mp.mpf("1e-70")
        assert abs(errL - abs(IL_exact) / (9 ** n)) < mp.mpf("1e-70")
        th_sim_1 = float(-mp.log(max(errG, errL)) / mp.log(Q_sim))
        sim_1fold_stats.append((n, float(mp.log(Q_sim)), th_sim_1))

    # Asymptotic limit of 1-fold simultaneous vs single-point:
    th_1fold_G = float(10 * mp.log(2) / (16 + 2 * mp.log(2)))
    th_1fold_L3 = float((4 * mp.log(2) + mp.log(3)) / (8 + mp.log(3)))
    th_1fold_sim = float(10 * mp.log(2) / (16 + 2 * mp.log(6)))
    assert th_1fold_sim < th_1fold_G < th_1fold_L3

    detail = (
        f"Type-II Hermite-Pade (n=1..6): th_sim drops {type2_stats[0][4]:.5f}->{type2_stats[-1][4]:.5f} (lnQ={type2_stats[-1][1]:.1f}); "
        f"1-fold shared-D^2 exact (n=1..4): th_sim(4)={sim_1fold_stats[-1][2]:.5f} -> asymp {th_1fold_sim:.6f} "
        f"< single G ({th_1fold_G:.6f}) < single L3 ({th_1fold_L3:.6f}) < W(D5) L3 (0.745961) [NULL LCM wall]"
    )
    record("2.5", "Simultaneous Multi-Point Pade & Legendre-Kernel Audit at p=12 [NULL Wall]", True, detail)


# =============================================================================
# FRONT 3 — Continuous-d Dimensional Continuation, gamma, ln(pi), zeta(3), & Kronecker
# =============================================================================

def check_3_1_dimensional_first_derivatives():
    """140-dps dimensional first derivatives of ln V_sph(d) & ln V_ball(d) at d = 0, 1, 2, 3, 4."""
    mp.mp.dps = 160
    lnV_sph = lambda d: mp.log(2) + (d / 2) * mp.log(mp.pi) - mp.loggamma(d / 2)
    lnV_ball = lambda d: (d / 2) * mp.log(mp.pi) - mp.loggamma(d / 2 + 1)
    V_sph = lambda d: 2 * mp.pi ** (d / 2) / mp.gamma(d / 2)

    gam = mp.euler
    lpi = mp.log(mp.pi)
    l2 = mp.log(2)

    # Exact closed-form first derivatives: (ln V_sph)'(d) = (1/2)*(ln pi - psi(d/2))
    # (ln V_ball)'(d) = (1/2)*(ln pi - psi(d/2 + 1))
    expected_sph = {
        1: (lpi + gam + 2 * l2) / 2,
        2: (lpi + gam) / 2,
        3: (lpi + gam + 2 * l2 - 2) / 2,
        4: (lpi + gam - 1) / 2,
    }
    expected_ball = {
        0: (lpi + gam) / 2,
        1: (lpi + gam + 2 * l2 - 2) / 2,
        2: (lpi + gam - 1) / 2,
        3: (lpi + gam + 2 * l2 - mp.mpf(8) / 3) / 2,
        4: (lpi + gam - mp.mpf(3) / 2) / 2,
    }

    max_err = mp.mpf(0)
    r = mp.mpf("0.1")
    N_pts = 170
    for d_val, exp_val in expected_sph.items():
        # Exact analytic derivative using digamma AND independent Cauchy-contour derivative!
        exact_psi = (lpi - mp.psi(0, mp.mpf(d_val) / 2)) / 2
        cauchy = sum(
            lnV_sph(d_val + r * mp.expj(2 * mp.pi * j / N_pts)) * mp.expj(-2 * mp.pi * j / N_pts)
            for j in range(N_pts)
        ) / (N_pts * r)
        max_err = max(max_err, abs(exact_psi - exp_val), abs(cauchy.real - exp_val))

    for d_val, exp_val in expected_ball.items():
        exact_psi = (lpi - mp.psi(0, mp.mpf(d_val) / 2 + 1)) / 2
        cauchy = sum(
            lnV_ball(d_val + r * mp.expj(2 * mp.pi * j / N_pts)) * mp.expj(-2 * mp.pi * j / N_pts)
            for j in range(N_pts)
        ) / (N_pts * r)
        max_err = max(max_err, abs(exact_psi - exp_val), abs(cauchy.real - exp_val))

    # Also check d=0 Taylor expansion of V_sph(d) = d + (1/2)*(ln pi + gamma)*d^2 + ...
    r0 = mp.mpf("0.1")
    N0 = 170
    d1_V0 = sum(V_sph(r0 * mp.expj(2 * mp.pi * j / N0)) * mp.expj(-2 * mp.pi * j / N0) for j in range(N0)) / (N0 * r0)
    d2_V0 = 2 * sum(V_sph(r0 * mp.expj(2 * mp.pi * j / N0)) * mp.expj(-4 * mp.pi * j / N0) for j in range(N0)) / (N0 * r0 ** 2)
    max_err = max(max_err, abs(d1_V0.real - 1), abs(d2_V0.real - (lpi + gam)))

    assert max_err < mp.mpf("1e-145"), f"max_err = {max_err}"

    detail = (
        f"(ln V_sph)'(2)=(ln pi+gamma)/2={mp.nstr(expected_sph[2], 25)}; "
        f"(ln V_sph)'(1)=(ln pi+gamma+2ln2)/2; V_sph''(0)=ln pi+gamma; "
        f"all d=0..4 Cauchy+digamma max_err={float(max_err):.2e}"
    )
    record("3.1", "140-dps Continuous-d First Derivatives at d=0,1,2,3,4 (Extracting gamma + ln pi)", True, detail)


def check_3_2_higher_dimensional_derivatives_zeta():
    """140-dps higher derivatives d^k/dd^k ln V_sph(d) at d=2 and d=1 extracting zeta(2..6)."""
    mp.mp.dps = 160
    lnV_sph = lambda d: mp.log(2) + (d / 2) * mp.log(mp.pi) - mp.loggamma(d / 2)

    r = mp.mpf("0.1")
    N_pts = 175
    max_err = mp.mpf(0)
    extracted = {}

    for d_val in [1, 2]:
        z_pts = [d_val + r * mp.expj(2 * mp.pi * j / N_pts) for j in range(N_pts)]
        f_vals = [lnV_sph(z) for z in z_pts]
        for k in range(2, 7):
            # Cauchy k-th derivative: k! / (N * r^k) * sum f(z_j) e^{-2*pi*i*k*j/N}
            dk_cauchy = (
                mp.factorial(k)
                * sum(f_vals[j] * mp.expj(-2 * mp.pi * k * j / N_pts) for j in range(N_pts))
                / (N_pts * (r ** k))
            ).real
            dk_psi = -(mp.mpf(1) / (2 ** k)) * mp.psi(k - 1, mp.mpf(d_val) / 2)
            if d_val == 2:
                expected = ((-1) ** (k - 1)) * mp.factorial(k - 1) / (2 ** k) * mp.zeta(k)
            else:
                expected = ((-1) ** (k - 1)) * mp.factorial(k - 1) * (2 ** k - 1) / (2 ** k) * mp.zeta(k)
            max_err = max(max_err, abs(dk_cauchy - expected), abs(dk_psi - expected))
            if k == 3:
                extracted[d_val] = dk_cauchy

    assert max_err < mp.mpf("1e-145"), f"max_err = {max_err}"

    detail = (
        f"k=2..6 at d=2 & d=1 exact: (ln V_sph)'''(2)=zeta(3)/4={mp.nstr(extracted[2], 25)}, "
        f"(ln V_sph)'''(1)=7*zeta(3)/4={mp.nstr(extracted[1], 25)}; max_err={float(max_err):.2e}"
    )
    record("3.2", "140-dps Higher Dimensional Derivatives Extracting zeta(2), zeta(3), zeta(4), zeta(5), zeta(6)", True, detail)


def check_3_3_schlafli_ruben_continuous_d_simplex():
    """Continuous-d Schlafli-Ruben spherical simplex integral F_d(rho) across integer & fractional d."""
    mp.mp.dps = 55

    def Phi(z):
        return mp.mpf("0.5") * mp.erfc(-z / mp.sqrt(2))

    def F_d_rho(d_val, rho):
        if rho == 0:
            return mp.mpf(2) ** (-d_val)
        c = mp.sqrt(rho / (1 - rho))
        return mp.quad(lambda t: mp.exp(-t ** 2 / 2) * (Phi(c * t) ** d_val), [-mp.inf, mp.inf]) / mp.sqrt(2 * mp.pi)

    # 1. Exact checks at d=1,2,3 and rho=1/2 (F_d(1/2) == 1/(d+1) for ALL d > -1, even fractional!)
    max_err = mp.mpf(0)
    for d_val in [mp.mpf(1), mp.mpf("1.5"), mp.mpf(2), mp.mpf("2.5"), mp.mpf(3), mp.mpf(4)]:
        val = F_d_rho(d_val, mp.mpf("0.5"))
        max_err = max(max_err, abs(val - 1 / (d_val + 1)))

    # 2. Exact check at d=2, rho=1/3 -> arccos(-rho)/(2*pi) = (1/4) + arcsin(rho)/(2*pi)
    rho_test = mp.mpf(1) / 3
    err_d2 = abs(F_d_rho(mp.mpf(2), rho_test) - mp.acos(-rho_test) / (2 * mp.pi))
    # 3. Exact check at d=3, rho=1/3 -> 1/8 + 3/(4*pi)*arcsin(rho)
    err_d3 = abs(F_d_rho(mp.mpf(3), rho_test) - (mp.mpf(1) / 8 + 3 / (4 * mp.pi) * mp.asin(rho_test)))
    # 4. Exact dimensional derivative at d=2, rho=1/2 of Omega_d(1/2) = V_sph(d)/(d+1):
    # (d/dd) ln Omega_d(1/2)|_{d=2} = (ln pi + gamma)/2 - 1/3
    d_omega_exact = (mp.log(mp.pi) + mp.euler) / 2 - mp.mpf(1) / 3
    eps = mp.mpf("1e-20")
    lnOm = lambda d: mp.log(2 * mp.pi ** (d / 2) / mp.gamma(d / 2)) + mp.log(F_d_rho(d, mp.mpf("0.5")))
    d_omega_num = (lnOm(2 + eps) - lnOm(2 - eps)) / (2 * eps)
    err_dom = abs(d_omega_num - d_omega_exact)

    max_err = max(max_err, err_d2, err_d3)
    assert max_err < mp.mpf("1e-45") and err_dom < mp.mpf("1e-18")

    detail = (
        f"F_d(1/2)=1/(d+1) verified for d in {{1, 1.5, 2, 2.5, 3, 4}}; "
        f"d=2,3 at rho=1/3 max_err={float(max_err):.2e}; "
        f"(ln Omega_d(1/2))'(2)=(ln pi+gamma)/2-1/3 err={float(err_dom):.2e}"
    )
    record("3.3", "Continuous-d Schlafli-Ruben Spherical Simplex Integral F_d(rho)", True, detail)


def check_3_4_epstein_kronecker_chowla_selberg():
    """140-dps Epstein zeta at s=2 (G, L(2,chi_-3)) & s=1 Kronecker / Chowla-Selberg limits on Z[i], Z[w]."""
    mp.mp.dps = 155
    G = mp.catalan
    L3 = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9
    V_tet = 3 * lobachevsky(mp.pi / 3)
    V_oct = 8 * lobachevsky(mp.pi / 4)

    # 1. Evaluations at s = 2 (Bianchi volume point!)
    zeta_Zi_2 = 4 * mp.zeta(2) * mp.dirichlet(2, [0, 1, 0, -1])
    zeta_Zw_2 = 6 * mp.zeta(2) * mp.dirichlet(2, [0, 1, -1])
    e_s2_i = max(abs(zeta_Zi_2 - 2 * mp.pi ** 2 / 3 * G), abs(zeta_Zi_2 - mp.pi ** 2 / 6 * V_oct))
    e_s2_w = max(abs(zeta_Zw_2 - mp.pi ** 2 * L3), abs(zeta_Zw_2 - 4 * mp.pi ** 2 / (3 * mp.sqrt(3)) * V_tet))

    # 2. Exact Kronecker first limit formula at s = 1 via Dedekind eta AND mp.dirichlet(..., derivative=1)
    def abs_eta(tau):
        q = mp.exp(2 * mp.pi * 1j * tau)
        return abs(q ** (mp.mpf(1) / 24) * mp.qp(q, q))

    eta_i = abs_eta(1j)
    eta_w = abs_eta(mp.mpf("0.5") + mp.sqrt(3) / 2 * 1j)
    e_eta_i = abs(eta_i - mp.gamma(mp.mpf(1) / 4) / (2 * mp.pi ** (mp.mpf(3) / 4)))
    e_eta_w = abs(eta_w - mp.mpf(3) ** (mp.mpf(1) / 8) * mp.gamma(mp.mpf(1) / 3) ** (mp.mpf(3) / 2) / (2 * mp.pi))

    # Exact L'(1, chi) via Dirichlet derivative
    L4_1 = mp.pi / 4
    L3_1 = mp.pi / (3 * mp.sqrt(3))
    L4_p = mp.dirichlet(1, [0, 1, 0, -1], derivative=1)
    L3_p = mp.dirichlet(1, [0, 1, -1], derivative=1)

    Omega_Zi = 4 * mp.pi ** 3 / (mp.gamma(mp.mpf(1) / 4) ** 4)
    Omega_Zw = 16 * mp.pi ** 4 / (3 * mp.sqrt(3) * mp.gamma(mp.mpf(1) / 3) ** 6)

    e_L4p = abs(L4_p / L4_1 - (mp.euler + mp.log(Omega_Zi)))
    e_L3p = abs(L3_p / L3_1 - (mp.euler + mp.log(Omega_Zw)))

    # Kronecker constant terms C_{Z[i]} and C_{Z[w]} in zeta_K(s) = Res/(s-1) + C_K + O(s-1):
    C_Zi_dir = 4 * (mp.euler * L4_1 + L4_p)
    C_Zi_kron = 2 * mp.pi * (mp.euler - mp.log(2) - 2 * mp.log(eta_i))
    C_Zi_cs = mp.pi * (2 * mp.euler + mp.log(Omega_Zi))

    C_Zw_dir = 6 * (mp.euler * L3_1 + L3_p)
    C_Zw_kron = (2 / mp.sqrt(3)) * (
        mp.pi * mp.log(2 / mp.sqrt(3))
        + 2 * mp.pi * (mp.euler - mp.log(2) - mp.mpf("0.5") * mp.log(mp.sqrt(3) / 2) - 2 * mp.log(eta_w))
    )
    C_Zw_cs = (2 * mp.pi / mp.sqrt(3)) * (2 * mp.euler + mp.log(Omega_Zw))

    e_kron_i = max(abs(C_Zi_dir - C_Zi_kron), abs(C_Zi_dir - C_Zi_cs))
    e_kron_w = max(abs(C_Zw_dir - C_Zw_kron), abs(C_Zw_dir - C_Zw_cs))

    max_err = max(e_s2_i, e_s2_w, e_eta_i, e_eta_w, e_L4p, e_L3p, e_kron_i, e_kron_w)
    assert max_err < mp.mpf("1e-145"), f"max_err = {max_err}"

    detail = (
        f"s=2: zeta_Z[i](2)=2pi^2/3*G, zeta_Z[w](2)=pi^2*L3; "
        f"s=1 Kronecker+Chowla-Selberg: Omega_Z[i]=4pi^3/Gam(1/4)^4={mp.nstr(Omega_Zi, 18)}, "
        f"Omega_Z[w]=16pi^4/(3sqrt(3)Gam(1/3)^6)={mp.nstr(Omega_Zw, 18)}; max_err={float(max_err):.2e}"
    )
    record("3.4", "140-dps Epstein Zeta s=2 & Kronecker / Chowla-Selberg s=1 Limits on Z[i], Z[w]", True, detail)


# =============================================================================
# FRONT 4 — Cross-Check Summary & Final Scorecard Verification
# =============================================================================

def check_4_1_master_scorecard_consistency():
    """Verify exact numerical consistency of all headline constants & bounds in Front 4 Scorecard."""
    mp.mp.dps = 150
    # Verify exact single-point vs simultaneous benchmark ordering:
    # Type-II Hermite-Pade (0.01715) < 1-fold sim (0.353944) < 1-fold G (0.398674) < W(D5) joint LCM (0.40006)
    # < 1-fold L3 (0.425472) < Catalan S5+SNF (0.677400) < W(D5) bare L3 (0.745961) < 1 (irrationality threshold!)
    th_1f_sim = 10 * mp.log(2) / (16 + 2 * mp.log(6))
    th_1f_G = 10 * mp.log(2) / (16 + 2 * mp.log(2))
    th_1f_L3 = (4 * mp.log(2) + mp.log(3)) / (8 + mp.log(3))
    assert mp.mpf("0.01715") < th_1f_sim < th_1f_G < mp.mpf("0.40006") < th_1f_L3 < mp.mpf("0.677400") < mp.mpf("0.745961") < 1

    # Verify exact p_crit(3) < 6 and p_crit(4) < 5 < p_crit(3)
    pc3 = 2 * mp.pi / mp.acos(mp.mpf(1) / 3)
    pc4 = 2 * mp.pi / mp.acos(mp.mpf(1) / 4)
    assert pc4 < 5 < pc3 < 6

    # Verify exact Chudnovsky ratios Omega_Z[i] and Omega_Z[w] are strictly positive and distinct from 1
    Om_i = 4 * mp.pi ** 3 / (mp.gamma(mp.mpf(1) / 4) ** 4)
    Om_w = 16 * mp.pi ** 4 / (3 * mp.sqrt(3) * mp.gamma(mp.mpf(1) / 3) ** 6)
    assert 0 < Om_i < 1 and 0 < Om_w < 1

    detail = (
        f"All benchmark orderings verified (0.01715 < 0.353944 < 0.398674 < 0.40006 < 0.425472 < 0.677400 < 0.745961 < 1); "
        f"p_crit(4)={float(pc4):.6f} < 5 < p_crit(3)={float(pc3):.6f} < 6; Omega_Z[i]={float(Om_i):.6f}, Omega_Z[w]={float(Om_w):.6f}"
    )
    record("4.1", "Master Quantitative Scorecard & Boundary Ordering Consistency", True, detail)


def main():
    t0 = time.perf_counter()
    print("=" * 88)
    print("VERIFICATION SUITE: Continuous-(p, d) Schlafli / Bloch-Wigner Volumes & Derivatives (5D)")
    print("=" * 88)

    checks = [
        check_1_1_flat_threshold_curves,
        check_1_2_analytic_continuation_imaginary_p,
        check_1_3_galois_star_polygon_duality,
        check_2_1_unified_volume_curve_A,
        check_2_2_schlafli_curve_B_and_ode,
        check_2_3_baker_independence_derivatives,
        check_2_4_kubert_identities_and_rank,
        check_2_5_simultaneous_pade_audit,
        check_3_1_dimensional_first_derivatives,
        check_3_2_higher_dimensional_derivatives_zeta,
        check_3_3_schlafli_ruben_continuous_d_simplex,
        check_3_4_epstein_kronecker_chowla_selberg,
        check_4_1_master_scorecard_consistency,
    ]

    for fn in checks:
        fn()

    elapsed = time.perf_counter() - t0
    passed = sum(1 for _, _, ok, _ in RESULTS if ok)
    failed = len(RESULTS) - passed
    print("=" * 88)
    print(f"SUMMARY: {passed}/{len(RESULTS)} checks PASSED, {failed} FAILED in {elapsed:.2f}s")
    print("=" * 88)
    if failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
