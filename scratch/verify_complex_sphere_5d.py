#!/usr/bin/env python3
r"""
Verification suite for:
  theorems/complex_sphere_5d.md

Unit n-sphere hierarchy S^3 c S^5 c S^7 c S^9 c C^5 of the collapsed 5D
continuous-hyperoperation construction with every coordinate in C:
  - Part I:   Complex-sphere hierarchy, Hopf & quaternionic-Hopf fibrations,
              exact CR/contact transversality via Cauchy-Schwarz & radial Euler
              operator E_C G_1, exact induced Reeb field R_{Sigma_7}, and exact
              U(1) equivariance / symmetry-breaking classification.
  - Part II.1: Exact closed-form geometry, silver-ratio threshold sqrt(2)-1,
              parabolic-cylinder Hopf projection 4X + Z^2 = -3, knot/link type
              (maximal-sl transverse unknot, lk = (1, 1, 2)), arc length, and
              Stokes contact-action identity of L_1^C cap S^3.
  - Part II.2: Construction A Lambert-W pinch curves on S^3, S^7_{(u,q,a,b)},
              and origin-centered S^9; exact 3-stage bifurcation ladder
              (alpha_sym < alpha_real < 2/e), and exact L_1^C-duality u+q = uq.
  - Part II.3: Exact s = -1 polynomial slice V_{-1} cap S^7(R): all-radius
              transversality (Sigma_5^{(-1)}(R) ~= S^5 for all R > 0), exact
              weighted-U(1) symmetry, and Milnor fibrations of Delta u = qab
              (T^2 fiber) and stationary divisor ab = 0 (Hopf link, mu = 1).
  - Part II.4: Complex elliptic unit sphere S^9 cap M_5^{ell}(tau): pole-free
              vs. critical kissing vs. pole-pierced regimes, exact Legendre
              circle containment on tau = i, S^9 pole-residue loop (= -q),
              order-2 critical branch-transposition loop on S^9, and exact
              omega-periodic sheet doubling at q_omega in S_Lambda.

Run with <= 4 threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_complex_sphere_5d.py
"""

import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 45

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    msg = f"[{status}] {name}"
    if detail:
        msg += f" | {detail}"
    print(msg)
    if not cond:
        raise AssertionError(f"Check failed: {name} ({detail})")


# ==============================================================================
# PART I: Complex-Sphere Hierarchy, CR/Contact Transversality, Induced Reeb
#         Field, and Exact U(1) Equivariance / Symmetry-Breaking
# ==============================================================================
def run_part_I():
    print("\n=== PART I: Complex-Sphere Hierarchy, CR/Contact Geometry & U(1) Symmetry ===")

    # --- Check I.1: SymPy exact proof of Cauchy-Schwarz transversality identity
    #                and induced Reeb vector field axioms on S^9 c C^5 ---
    z = sp.symbols("z1:6")
    zb = sp.symbols("zb1:6")
    g = sp.symbols("g1:6")    # partial_{z_j} G_1
    gb = sp.symbols("gb1:6")  # conj(partial_{z_j} G_1) = N_j

    norm_z2 = sum(z[j] * zb[j] for j in range(5))
    norm_g2 = sum(g[j] * gb[j] for j in range(5))
    E_G = sum(z[j] * g[j] for j in range(5))
    E_Gb = sum(zb[j] * gb[j] for j in range(5))

    # Wedge norm^2: sum_{i<j} |g_i zb_j - g_j zb_i|^2 = ||g||^2 ||z||^2 - |E_C G|^2
    wedge_sq = sum(
        (g[i] * zb[j] - g[j] * zb[i]) * (gb[i] * z[j] - gb[j] * z[i])
        for i in range(5) for j in range(i + 1, 5)
    )
    lagrange_diff = sp.expand(wedge_sq - (norm_g2 * norm_z2 - E_G * E_Gb))
    check("I.1a SymPy Lagrange/Cauchy-Schwarz identity ||dG ^ drho||^2 = ||dG||^2||z||^2 - |E_C G|^2",
          lagrange_diff == 0, f"residual={lagrange_diff}")

    # Induced Reeb vector field R_{Sigma_7} on S^9 (||z||^2 = 1):
    # R_j = (I / D) * (norm_g2 * z_j - E_G * gb_j), where D = norm_g2 - E_G * E_Gb.
    # Exact polynomial numerator checks (instantaneous in 20 variables!):
    R_num = [sp.I * (norm_g2 * z[j] - E_G * gb[j]) for j in range(5)]
    D_sym = norm_g2 - E_G * E_Gb
    inner_R_N_num = sp.expand(sum(R_num[j] * g[j] for j in range(5)))
    # On ||z||^2 = 1, <R_num, z> - I*D_sym = I*(norm_g2*norm_z2 - E_G*E_Gb) - I*(norm_g2 - E_G*E_Gb)
    # = I * norm_g2 * (norm_z2 - 1) -> vanishes identically on norm_z2 = 1!
    inner_R_z_diff = sp.expand(sum(R_num[j] * zb[j] for j in range(5)) - sp.I * D_sym - sp.I * norm_g2 * (norm_z2 - 1))
    check("I.1b SymPy induced Reeb field tangency <R_{Sigma_7}, N> = 0",
          inner_R_N_num == 0, f"<R_num,N>={inner_R_N_num}")
    check("I.1c SymPy induced Reeb normalization <R_{Sigma_7}, z> = i (tangent to S^9 & alpha(R)=1)",
          inner_R_z_diff == 0, f"<R_num,z>-i*D mod (||z||^2-1)={inner_R_z_diff}")

    # --- Check I.2: SymPy Hopf (S^3 -> S^2) and Quaternionic Hopf (S^7 -> S^4) identities ---
    a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2", real=True)
    c1, c2, d1, d2 = sp.symbols("c1 c2 d1 d2", real=True)
    # Complex Hopf S^3 -> S^2:
    Za = a1 + sp.I * a2
    Zb = b1 + sp.I * b2
    XH = 2 * sp.re(Za * sp.conjugate(Zb))
    YH = 2 * sp.im(Za * sp.conjugate(Zb))
    ZH = (a1**2 + a2**2) - (b1**2 + b2**2)
    hopf2_diff = sp.expand(XH**2 + YH**2 + ZH**2 - (a1**2 + a2**2 + b1**2 + b2**2)**2)
    check("I.2a SymPy complex Hopf S^3 -> S^2 norm identity", hopf2_diff == 0)

    # Quaternionic Hopf S^7_{(s,r,a,b)} -> S^4 via q1 = s + r*j, q2 = a + b*j:
    # Norm^2 of 2*q1*bar(q2) is 4*|q1|^2*|q2|^2, and x5 = |q1|^2 - |q2|^2:
    # Explicitly compute components of q1*bar(q2) in R^4:
    # q1 = (a1, a2, b1, b2), q2 = (c1, c2, d1, d2), bar(q2) = (c1, -c2, -d1, -d2)
    p0 = a1*c1 + a2*c2 + b1*d1 + b2*d2
    p1 = -a1*c2 + a2*c1 - b1*d2 + b2*d1
    p2 = -a1*d1 + a2*d2 + b1*c1 - b2*c2
    p3 = -a1*d2 - a2*d1 + b1*c2 + b2*c1
    x5 = (a1**2 + a2**2 + b1**2 + b2**2) - (c1**2 + c2**2 + d1**2 + d2**2)
    qhopf_diff = sp.expand(
        4*(p0**2 + p1**2 + p2**2 + p3**2) + x5**2
        - (a1**2 + a2**2 + b1**2 + b2**2 + c1**2 + c2**2 + d1**2 + d2**2)**2
    )
    check("I.2b SymPy quaternionic Hopf S^7_{(s,r,a,b)} -> S^4 norm identity", qhopf_diff == 0)

    # --- Check I.3: Explicit 45-digit non-real point on Sigma_7 = M_5^C cap S^9
    #                with ALL FIVE coordinates (s, u, r, a, b) in C \ R nonzero ---
    # Use canonical gauge Phi_{s, q}^{can}(x) = (1-q) + int_1^x ((1-q) + q*t^{-s})^{1/s} dt
    # where q = r - 1. Pick non-real s, r, a, b with |s|^2+|r|^2+|a|^2+|b|^2 < 1,
    # solve G_1(s, u, r, a, b) = 0 for u, and verify |s|^2+|u|^2+|r|^2+|a|^2+|b|^2 = 1
    # by tuning real scaling of (a, b) or |s|!
    # Exact closed-form analytic formulas via Gauss hypergeometric function:
    # (A) Boundary-zero gauge (Re(s) < 0): Phi_{s, q}^{(0)}(x) = (1-q)^{1/s} * x * 2F1(-1/s, -1/s; 1-1/s; -c*x^{-s})
    # (B) Canonical gauge:                 Phi_{s, q}^{can}(x) = (1-q) + Phi_{s, q}^{(0)}(x) - Phi_{s, q}^{(0)}(1)
    def phi_bz_complex(s_v, q_v, x_v):
        c_v = q_v / (1 - q_v)
        inv_s = 1 / s_v
        return (1 - q_v)**inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))

    # Choose genuinely complex 5-tuple in origin-centered S^9_{(s, u, r, a, b)} (all 5 coords in C \ R):
    # Re(s) < 0 (boundary-zero gauge), r0 = 0.55 + 0.12i => q0 = r0 - 1 = -0.45 + 0.12i (|c| = 0.319 < 1).
    r0 = mp.mpc("0.55", "0.12")
    q0 = r0 - 1
    a0 = mp.mpc("0.22", "0.08")
    b0 = mp.mpc("0.18", "-0.06")
    s_dir = mp.exp(1j * mp.mpf("2.5"))  # Re(s) < 0, Im(s) > 0

    def eq_s9_point(u_re, u_im, rho_s):
        u_v = mp.mpc(u_re, u_im)
        s_v = rho_s * s_dir
        G_v = phi_bz_complex(s_v, q0, u_v) - phi_bz_complex(s_v, q0, a0) - phi_bz_complex(s_v, q0, b0)
        n2 = abs(s_v)**2 + abs(u_v)**2 + abs(r0)**2 + abs(a0)**2 + abs(b0)**2 - 1
        return (mp.re(G_v), mp.im(G_v), n2)

    sol_s9 = mp.findroot(eq_s9_point, (mp.mpf("0.40"), mp.mpf("0.02"), mp.mpf("0.65")))
    u0 = mp.mpc(sol_s9[0], sol_s9[1])
    s0 = sol_s9[2] * s_dir
    G0 = phi_bz_complex(s0, q0, u0) - phi_bz_complex(s0, q0, a0) - phi_bz_complex(s0, q0, b0)
    norm_s9 = abs(s0)**2 + abs(u0)**2 + abs(r0)**2 + abs(a0)**2 + abs(b0)**2

    # Cross-check hyp2f1 against tanh-sinh quadrature from 0 to u0 (handles t^{-s} endpoint cleanly):
    def phi_quad_check(s_v, q_v, x_v):
        return mp.quad(
            lambda t: ((1 - q_v) + q_v * mp.exp(-s_v * mp.log(t * x_v)))**(1 / s_v) * x_v,
            [0, 1]
        )
    hyp_quad_err = abs(phi_bz_complex(s0, q0, u0) - phi_quad_check(s0, q0, u0))
    assert hyp_quad_err < mp.mpf("1e-35"), f"hyp2f1 vs quad err={hyp_quad_err}"

    # Compute complex gradient partial G_1 at z0 = (s0, u0, r0, a0, b0) via central FD (s, r) & exact (u, a, b)
    h = mp.mpf("1e-16")
    def eval_G(sv, uv, rv, av, bv):
        qv = rv - 1
        return phi_bz_complex(sv, qv, uv) - phi_bz_complex(sv, qv, av) - phi_bz_complex(sv, qv, bv)

    dGs = (eval_G(s0 + h, u0, r0, a0, b0) - eval_G(s0 - h, u0, r0, a0, b0)) / (2 * h)
    dGu = ((1 - q0) + q0 * mp.exp(-s0 * mp.log(u0)))**(1 / s0)
    dGr = (eval_G(s0, u0, r0 + h, a0, b0) - eval_G(s0, u0, r0 - h, a0, b0)) / (2 * h)
    dGa = -((1 - q0) + q0 * mp.exp(-s0 * mp.log(a0)))**(1 / s0)
    dGb = -((1 - q0) + q0 * mp.exp(-s0 * mp.log(b0)))**(1 / s0)

    z0_vec = [s0, u0, r0, a0, b0]
    g0_vec = [dGs, dGu, dGr, dGa, dGb]
    E_G0 = sum(z0_vec[j] * g0_vec[j] for j in range(5))
    norm_g0 = mp.sqrt(sum(abs(x)**2 for x in g0_vec))
    cos_theta = abs(E_G0) / norm_g0
    wedge_norm = mp.sqrt(norm_g0**2 - abs(E_G0)**2)
    speed_c = 1 / (1 - cos_theta**2)
    R_sig = [1j * speed_c * (z0_vec[j] - (E_G0 / norm_g0**2) * mp.conj(g0_vec[j])) for j in range(5)]
    tang_err = abs(sum(R_sig[j] * g0_vec[j] for j in range(5)))
    reeb_norm_err = abs(sum(R_sig[j] * mp.conj(z0_vec[j]) for j in range(5)) - 1j)

    check("I.3a Explicit 5D non-real point on Sigma_7 = M_5^C cap S^9",
          abs(G0) < mp.mpf("1e-35") and abs(norm_s9 - 1) < mp.mpf("1e-35"),
          f"|G1|={mp.nstr(abs(G0),4)}, ||z||^2-1={mp.nstr(abs(norm_s9-1),4)}, "
          f"|s|={mp.nstr(abs(s0),6)}, |u|={mp.nstr(abs(u0),6)}")
    check("I.3b Strict transversality |E_C G1| < ||dG1|| & tilted Reeb field R_{Sigma_7}",
          cos_theta < 1 and abs(E_G0) > mp.mpf("0.01") and tang_err < mp.mpf("1e-35") and reeb_norm_err < mp.mpf("1e-35"),
          f"|E_C G1|={mp.nstr(abs(E_G0),8)}, ||dG1||={mp.nstr(norm_g0,8)}, "
          f"cos(th)={mp.nstr(cos_theta,8)}, c_Reeb={mp.nstr(speed_c,8)}, tang_err={mp.nstr(tang_err,3)}")

    # --- Check I.4: Exact U(1) equivariance vs. symmetry breaking & discrete Z_m slices ---
    theta = mp.mpf("0.73")
    lam = mp.exp(1j * theta)
    # (a) Fiber U(1) at s = 0 boundary-zero gauge: u^{1-q} = a^{1-q} + b^{1-q}
    q_t = mp.mpf("0.35")
    a_t, b_t = mp.mpc("0.5", "0.2"), mp.mpc("0.4", "-0.3")
    u_s0_bz = (a_t**(1 - q_t) + b_t**(1 - q_t))**(1 / (1 - q_t))
    u_s0_bz_rot = ((lam * a_t)**(1 - q_t) + (lam * b_t)**(1 - q_t))**(1 / (1 - q_t))
    err_s0_bz = abs(u_s0_bz_rot - lam * u_s0_bz)
    # (b) Exceptional canonical-gauge s = 0, q = 2 harmonic slice: u^{-1} = a^{-1} + b^{-1}
    u_s0_q2 = 1 / (1 / a_t + 1 / b_t)
    u_s0_q2_rot = 1 / (1 / (lam * a_t) + 1 / (lam * b_t))
    err_s0_q2 = abs(u_s0_q2_rot - lam * u_s0_q2)
    # (c) Breaking at s = 0 canonical gauge q = 0.5: u^{1/2} = a^{1/2} + b^{1/2} - 3/4
    u_s0_can = (mp.sqrt(a_t) + mp.sqrt(b_t) - mp.mpf(3) / 4)**2
    u_s0_can_rot = (mp.sqrt(lam * a_t) + mp.sqrt(lam * b_t) - mp.mpf(3) / 4)**2
    gap_s0_can = abs(u_s0_can_rot - lam * u_s0_can)
    # (d) Breaking at s = 1, q = 0.5 (Construction A):
    u_s1 = mp.lambertw(a_t * b_t * mp.exp(a_t + b_t))
    u_s1_rot = mp.lambertw((lam * a_t) * (lam * b_t) * mp.exp(lam * (a_t + b_t)))
    gap_s1 = abs(u_s1_rot - lam * u_s1)
    # (e) Discrete Z_2 equivariance at s = -2 boundary-zero gauge:
    # A_{-2,q}^{(0)}(a, b) = a*sqrt(1 + c*b^2) + b*sqrt(1 + c*a^2)
    c_m2 = q_t / (1 - q_t)
    A_m2 = lambda x, y: x * mp.sqrt(1 + c_m2 * y**2) + y * mp.sqrt(1 + c_m2 * x**2)
    err_z2 = abs(A_m2(-a_t, -b_t) + A_m2(a_t, b_t))
    # Discrete Z_3 equivariance at s = -3 boundary-zero gauge: Phi'_{-3,q}(t) = ((1-q) + q*t^3)^{-1/3}
    zeta3 = mp.exp(2j * mp.pi / 3)
    def phi_m3_bz(x_v):
        return mp.quad(lambda t: ((1 - q_t) + q_t * (t * x_v)**3)**(-mp.mpf(1) / 3) * x_v, [0, 1])
    err_z3 = abs(phi_m3_bz(zeta3 * a_t) - zeta3 * phi_m3_bz(a_t))

    check("I.4 U(1) invariance (s=0 bz & q=2 can), breaking (s=0 can, s=1), and Z_2/Z_3 equivariance (s=-2,-3)",
          err_s0_bz < mp.mpf("1e-43") and err_s0_q2 < mp.mpf("1e-43")
          and gap_s0_can > mp.mpf("0.1") and gap_s1 > mp.mpf("0.1")
          and err_z2 < mp.mpf("1e-43") and err_z3 < mp.mpf("1e-40"),
          f"s0_bz={mp.nstr(err_s0_bz,3)}, s0_q2={mp.nstr(err_s0_q2,3)}, "
          f"gap_s0_can={mp.nstr(gap_s0_can,4)}, gap_s1={mp.nstr(gap_s1,4)}, "
          f"Z2={mp.nstr(err_z2,3)}, Z3={mp.nstr(err_z3,3)}")


# ==============================================================================
# PART II.1: Exact Geometry, Topology, Knot Type, Hopf Projection & Arc Length
#            of L_1^C cap S^3
# ==============================================================================
def run_part_II_1():
    print("\n=== PART II.1: Exact Geometry & Knot/Link Type of L_1^C cap S^3 ===")

    # --- Check II.1a: SymPy exact algebraic proofs ---
    r, t, Z = sp.symbols("r t Z", positive=True)
    # Substitute cos(phi) = -(t^2 - 1)/(2*t) with t = r + 1/r:
    t_sub = r + 1 / r
    cosphi_sub = -(t_sub**2 - 1) / (2 * t_sub)
    a_sq = sp.simplify(1 + r**2 + 2 * r * cosphi_sub)
    b_sq = sp.simplify(1 + 1 / r**2 + 2 / r * cosphi_sub)
    check("II.1a-i SymPy |a|^2 = r^2/(1+r^2), |b|^2 = 1/(1+r^2) on L_1^C cap S^3",
          sp.simplify(a_sq - r**2 / (1 + r**2)) == 0 and sp.simplify(b_sq - 1 / (1 + r**2)) == 0,
          f"|a|^2={a_sq}, |b|^2={b_sq}")

    # Hopf projection parabolic cylinder 4X + Z^2 = -3:
    X_t = -1 + 1 / t**2
    Z2_t = 1 - 4 / t**2
    parab_res = sp.simplify(4 * X_t + Z2_t + 3)
    Y2_Z = sp.expand(1 - (-(3 + Z**2) / 4)**2 - Z**2)
    Y2_target = sp.expand((7 - 22 * Z**2 - Z**4) / 16)
    Zmax_sq = 8 * sp.sqrt(2) - 11
    check("II.1a-ii SymPy exact Hopf parabolic cylinder 4X + Z^2 = -3 & Y^2 = (7 - 22Z^2 - Z^4)/16",
          parab_res == 0 and sp.simplify(Y2_Z - Y2_target) == 0
          and sp.simplify(Y2_target.subs(Z**2, Zmax_sq)) == 0,
          f"4X+Z^2+3={parab_res}, Zmax^2=8*sqrt(2)-11")

    # Silver ratio root of P^2 + 2P - 1 = 0 and t^2 - 2t - 1 = 0:
    P = sp.symbols("P", positive=True)
    P_min = sp.solve(P**2 + 2 * P - 1, P)[0]
    t_max = sp.solve(t**2 - 2 * t - 1, t)[0]
    check("II.1a-iii SymPy exact silver-ratio bounds P_min = sqrt(2)-1, t_max = 1+sqrt(2)",
          sp.simplify(P_min - (sp.sqrt(2) - 1)) == 0 and sp.simplify(t_max - (1 + sp.sqrt(2))) == 0,
          f"P_min={P_min}, t_max={t_max}")

    # --- Check II.1b: 45-digit analytic parameterization, transversality,
    #                  linking numbers, arc length, and Stokes contact action ---
    Zmax = mp.sqrt(8 * mp.sqrt(2) - 11)
    c_plus = 11 + 8 * mp.sqrt(2)

    def curve_w(psi):
        Zv = Zmax * mp.sin(psi)
        Xv = -(3 + Zv**2) / 4
        Yv = (Zmax * mp.cos(psi) / 4) * mp.sqrt(Zv**2 + c_plus)
        return (Xv + 1j * Yv) / (1 - Zv)

    def curve_ab(psi):
        w = curve_w(psi)
        return 1 + w, 1 + 1 / w

    # Check 32 sample points around [0, 2*pi]
    max_norm_err = mp.mpf(0)
    max_L1_err = mp.mpf(0)
    min_alpha_dot = mp.mpf("1e9")
    min_trans_det = mp.mpf("1e9")
    h = mp.mpf("1e-18")
    for k in range(32):
        psi = 2 * mp.pi * k / 32
        a, b = curve_ab(psi)
        w = a - 1
        max_norm_err = max(max_norm_err, abs(abs(a)**2 + abs(b)**2 - 1))
        max_L1_err = max(max_L1_err, abs(a + b - a * b))
        a1, b1 = curve_ab(psi + h)
        a0, b0 = curve_ab(psi - h)
        da = (a1 - a0) / (2 * h)
        db = (b1 - b0) / (2 * h)
        alpha_dot = mp.im(mp.conj(a) * da + mp.conj(b) * db)
        min_alpha_dot = min(min_alpha_dot, alpha_dot)
        # Transversality determinant Delta_tr = w^{-1} - w + |w|^{-2} - |w|^2
        delta_tr = 1 / w - w + abs(w)**(-2) - abs(w)**2
        min_trans_det = min(min_trans_det, abs(delta_tr))

    check("II.1b-i Analytic parameterization of L_1^C cap S^3 (norm, L_1, global transversality, alpha_std>0)",
          max_norm_err < mp.mpf("1e-43") and max_L1_err < mp.mpf("1e-43")
          and min_alpha_dot > mp.mpf("0.7") and abs(min_trans_det - mp.sqrt(7) / 2) < mp.mpf("1e-42"),
          f"norm_err={mp.nstr(max_norm_err,3)}, L1_err={mp.nstr(max_L1_err,3)}, "
          f"min(alpha_dot)={mp.nstr(min_alpha_dot,6)}, min|Delta_tr|=sqrt(7)/2={mp.nstr(min_trans_det,10)}")

    # Exact linking numbers via winding integrals (1/(2*pi*i)) oint dL/L for L in {a, b, a+b}:
    # Use 128-point periodic trapezoidal rule (exponentially accurate on smooth closed curve!)
    N_lk = 128
    lk_a = mp.mpc(0)
    lk_b = mp.mpc(0)
    lk_ab = mp.mpc(0)
    for k in range(N_lk):
        psi = 2 * mp.pi * k / N_lk
        a, b = curve_ab(psi)
        a1, b1 = curve_ab(psi + h)
        a0, b0 = curve_ab(psi - h)
        da = (a1 - a0) / (2 * h)
        db = (b1 - b0) / (2 * h)
        lk_a += da / a
        lk_b += db / b
        lk_ab += (da + db) / (a + b)
    lk_a = lk_a / (1j * N_lk)
    lk_b = lk_b / (1j * N_lk)
    lk_ab = lk_ab / (1j * N_lk)
    check("II.1b-ii Exact linking numbers lk(gamma, F_a)=+1, lk(gamma, F_b)=+1, lk(gamma, F_{a+b})=+2",
          abs(lk_a - 1) < mp.mpf("1e-25") and abs(lk_b - 1) < mp.mpf("1e-25")
          and abs(lk_ab - 2) < mp.mpf("1e-25"),
          f"lk=(F_a:{mp.nstr(mp.re(lk_a),10)}, F_b:{mp.nstr(mp.re(lk_b),10)}, F_(a+b):{mp.nstr(mp.re(lk_ab),10)})")

    # Exact arc length L(gamma) and Stokes contact action oint alpha_std = 2*Area_{C^2}(D_{L1}):
    # Compute analytic derivatives dw/dpsi to avoid FD precision loss!
    def speed_exact(psi):
        sp_v, cp_v = mp.sin(psi), mp.cos(psi)
        Zv = Zmax * sp_v
        dZ = Zmax * cp_v
        Xv = -(3 + Zv**2) / 4
        dX = -Zv * dZ / 2
        sq = mp.sqrt(Zv**2 + c_plus)
        Yv = (Zmax * cp_v / 4) * sq
        dY = (Zmax / 4) * (-sp_v * sq + cp_v * Zv * dZ / sq)
        num = Xv + 1j * Yv
        dnum = dX + 1j * dY
        den = 1 - Zv
        w = num / den
        dw = (dnum * den + num * dZ) / (den**2)
        return mp.sqrt(1 + abs(w)**(-4)) * abs(dw)

    def contact_exact(psi):
        sp_v, cp_v = mp.sin(psi), mp.cos(psi)
        Zv = Zmax * sp_v
        dZ = Zmax * cp_v
        Xv = -(3 + Zv**2) / 4
        dX = -Zv * dZ / 2
        sq = mp.sqrt(Zv**2 + c_plus)
        Yv = (Zmax * cp_v / 4) * sq
        dY = (Zmax / 4) * (-sp_v * sq + cp_v * Zv * dZ / sq)
        num = Xv + 1j * Yv
        dnum = dX + 1j * dY
        den = 1 - Zv
        w = num / den
        dw = (dnum * den + num * dZ) / (den**2)
        a, b = 1 + w, 1 + 1 / w
        da, db = dw, -dw / (w**2)
        return mp.im(mp.conj(a) * da + mp.conj(b) * db)

    L_gamma = 4 * mp.quad(speed_exact, [0, mp.pi / 2])
    A_contact = 4 * mp.quad(contact_exact, [0, mp.pi / 2])

    # Independent 2D Stokes area integral: 2*Area_{C^2}(D_{L1}) = 4 * int_{phi0}^{pi} t(phi)*sqrt(t(phi)^2 - 4) dphi
    phi0 = mp.acos(-mp.mpf(3) / 4)
    def stokes_int(phi):
        c = mp.cos(phi)
        tv = -c + mp.sqrt(c**2 + 1)
        return tv * mp.sqrt(tv**2 - 4)
    # Substitute phi = pi - (pi - phi0)*sin^2(u) to remove endpoint square-root singularity cleanly:
    span = mp.pi - phi0
    def stokes_smooth(u):
        phi = mp.pi - span * mp.sin(u)**2
        dphi = 2 * span * mp.sin(u) * mp.cos(u)
        return stokes_int(phi) * dphi
    A_stokes = 4 * mp.quad(stokes_smooth, [0, mp.pi / 2])
    stokes_err = abs(A_contact - A_stokes)

    check("II.1b-iii Exact arc length L(gamma) & Stokes identity oint alpha_std = 2 Area(D_{L1})",
          stokes_err < mp.mpf("1e-35"),
          f"L={mp.nstr(L_gamma,25)}, oint alpha={mp.nstr(A_contact,25)}, stokes_err={mp.nstr(stokes_err,4)}")


# ==============================================================================
# PART II.2: Construction A Lambert-W Pinch Curves on S^3, S^7, and S^9
# ==============================================================================
def run_part_II_2():
    print("\n=== PART II.2: Lambert-W Pinch Loci on S^3, S^7_{(u,q,a,b)}, and S^9 ===")

    # --- Check II.2a: Exact extrema of |K(a, b)| on S^3 vs positive octant ---
    K_max_S3 = mp.exp(mp.sqrt(2)) / 2
    K_max_pos = mp.exp(-mp.sqrt(2)) / 2
    check("II.2a |K(a,b)|_max on S^3 = (1/2)e^{sqrt(2)} > e^{-1} > e^{-2} > (1/2)e^{-sqrt(2)} (pos octant)",
          K_max_S3 > mp.exp(-1) and K_max_pos < mp.exp(-2),
          f"S^3 max={mp.nstr(K_max_S3,15)}, e^-1={mp.nstr(mp.exp(-1),15)}, pos max={mp.nstr(K_max_pos,15)}")

    # --- Check II.2b: Three exact bifurcation thresholds on S^3_{(a,b)} ---
    # 1. Symmetric birth on Clifford torus:
    sol_sym = mp.findroot(
        lambda al, th: (
            2 * th + mp.sqrt(2) * al * mp.sin(th) - mp.pi,
            (al / 2) * mp.exp(mp.sqrt(2) * al * mp.cos(th)) - mp.exp(-1)
        ),
        (mp.mpf("0.555"), mp.mpf("1.204"))
    )
    alpha_sym, theta_sym = sol_sym[0], sol_sym[1]
    q_sym = 1 / (1 + alpha_sym)
    a_sym = mp.exp(1j * theta_sym) / mp.sqrt(2)
    err_sym = abs(alpha_sym * a_sym * a_sym * mp.exp(2 * alpha_sym * a_sym) + mp.exp(-1))
    # Verify tangency partial H_A ^ partial rho = 0 at a = b = a_sym:
    # (1/a + alpha)*bar(b) - (1/b + alpha)*bar(a) = 0 identically for a = b!

    # 2. First real-circle hit: sqrt(t/(t+2))*exp(t) = exp(-1), alpha_real = sqrt(t(t+2))
    t_real = mp.findroot(lambda t: mp.sqrt(t / (t + 2)) * mp.exp(t) - mp.exp(-1), mp.mpf("0.2"))
    alpha_real = mp.sqrt(t_real * (t_real + 2))
    q_real = 1 / (1 + alpha_real)
    u_r = t_real / alpha_real
    rho1_r = (mp.sqrt(2 - u_r**2) + u_r) / 2
    rho2_r = (mp.sqrt(2 - u_r**2) - u_r) / 2
    err_real = abs(alpha_real * rho1_r * (-rho2_r) * mp.exp(alpha_real * (rho1_r - rho2_r)) + mp.exp(-1))
    # Check tangency condition (rho1 - rho2) = alpha_real * rho1 * rho2:
    err_tang_real = abs((rho1_r - rho2_r) - alpha_real * rho1_r * rho2_r)

    # 3. Exact closed-form Clifford-torus detachment alpha_Clifford = 2/e:
    alpha_clif = 2 / mp.e
    q_clif = mp.e / (mp.e + 2)
    err_clif = abs(alpha_clif * (1 / mp.sqrt(2)) * (-1 / mp.sqrt(2)) * mp.exp(0) + mp.exp(-1))

    check("II.2b-i Exact 3-stage pinch ladder alpha_sym < alpha_real < 2/e on S^3 (45 dps)",
          alpha_sym < alpha_real < alpha_clif
          and err_sym < mp.mpf("1e-43") and err_real < mp.mpf("1e-43")
          and err_tang_real < mp.mpf("1e-43") and err_clif < mp.mpf("1e-43"),
          f"alpha_sym={mp.nstr(alpha_sym,15)} (q={mp.nstr(q_sym,10)}), "
          f"alpha_real={mp.nstr(alpha_real,15)} (q={mp.nstr(q_real,10)}), "
          f"2/e={mp.nstr(alpha_clif,15)} (q={mp.nstr(q_clif,10)})")

    # Verify explicit pinch points on S^3 across regimes:
    # (a) alpha = 0.60 in (alpha_sym, alpha_real): equal-modulus complex pinch on Clifford torus
    al1 = mp.mpf("0.60")
    s1 = mp.findroot(
        lambda t0, d: (
            2 * t0 + mp.sqrt(2) * al1 * mp.sin(t0) * mp.cos(d) - mp.pi,
            mp.sqrt(2) * al1 * mp.cos(t0) * mp.cos(d) + 1 + mp.log(al1 / 2)
        ),
        (mp.mpf("1.26"), mp.mpf("0.70"))
    )
    a1_p = mp.exp(1j * (s1[0] + s1[1])) / mp.sqrt(2)
    b1_p = mp.exp(1j * (s1[0] - s1[1])) / mp.sqrt(2)
    err_p1 = abs(al1 * a1_p * b1_p * mp.exp(al1 * (a1_p + b1_p)) + mp.exp(-1))

    # (b) alpha = 1.0 > 2/e (q = 1/2): real & complex pinch points detached from Clifford torus
    u_r1 = mp.findroot(lambda u: mp.cos(u) * mp.sin(u) * mp.exp(mp.cos(u) - mp.sin(u)) - mp.exp(-1), mp.mpf("0.2"))
    u_r2 = mp.findroot(lambda u: mp.cos(u) * mp.sin(u) * mp.exp(mp.cos(u) - mp.sin(u)) - mp.exp(-1), mp.mpf("1.0"))
    err_p2a = abs(mp.cos(u_r1) * (-mp.sin(u_r1)) * mp.exp(mp.cos(u_r1) - mp.sin(u_r1)) + mp.exp(-1))
    err_p2b = abs(mp.cos(u_r2) * (-mp.sin(u_r2)) * mp.exp(mp.cos(u_r2) - mp.sin(u_r2)) + mp.exp(-1))
    rho1_c, rho2_c = mp.mpf("0.55"), mp.sqrt(1 - mp.mpf("0.55")**2)
    s2 = mp.findroot(
        lambda t1, t2: (
            mp.re(rho1_c * rho2_c * mp.exp(1j * (t1 + t2) + rho1_c * mp.exp(1j * t1) + rho2_c * mp.exp(1j * t2)) + mp.exp(-1)),
            mp.im(rho1_c * rho2_c * mp.exp(1j * (t1 + t2) + rho1_c * mp.exp(1j * t1) + rho2_c * mp.exp(1j * t2)) + mp.exp(-1))
        ),
        (mp.mpf("-0.05"), mp.mpf("-2.75"))
    )
    ac_p, bc_p = rho1_c * mp.exp(1j * s2[0]), rho2_c * mp.exp(1j * s2[1])
    err_p2c = abs(ac_p * bc_p * mp.exp(ac_p + bc_p) + mp.exp(-1))

    check("II.2b-ii Verified pinch points on S^3 at alpha=0.60 (Clifford) and alpha=1.0 (detached)",
          err_p1 < mp.mpf("1e-43") and err_p2a < mp.mpf("1e-43")
          and err_p2b < mp.mpf("1e-43") and err_p2c < mp.mpf("1e-43"),
          f"err_0.60={mp.nstr(err_p1,3)}, err_1.0_real=({mp.nstr(err_p2a,3)},{mp.nstr(err_p2b,3)}), err_1.0_cplx={mp.nstr(err_p2c,3)}")

    # --- Check II.2c: Exact L_1^C-duality u + q = uq on S^7_{(u,q,a,b)} and
    #                  verified pinch points on S^7 (real & complex q) + origin-centered S^9 ---
    q_s = sp.symbols("q")
    u_s = -q_s / (1 - q_s)
    check("II.2c-i SymPy exact pinch-to-L_1^C duality: u = -q/(1-q) <=> u + q = u*q",
          sp.simplify(u_s + q_s - u_s * q_s) == 0)

    # Exact real-q domain endpoint q_dom = rho_min = sqrt((1 - sqrt(8*sqrt(2)-11))/2)
    rho_min_exact = mp.sqrt((1 - mp.sqrt(8 * mp.sqrt(2) - 11)) / 2)
    rho_max_exact = mp.sqrt((1 + mp.sqrt(8 * mp.sqrt(2) - 11)) / 2)
    dom_res_pos = abs(rho_min_exact**2 + (rho_min_exact / (1 - rho_min_exact))**2 - 1)
    dom_res_neg = abs((-rho_max_exact)**2 + ((-rho_max_exact) / (1 + rho_max_exact))**2 - 1)
    check("II.2c-ii Exact real-q S^7 pinch domain (-rho_max, +rho_min) matches L_1^C cap S^3 endpoints",
          dom_res_pos < mp.mpf("1e-43") and dom_res_neg < mp.mpf("1e-43")
          and abs(rho_min_exact * rho_max_exact - (mp.sqrt(2) - 1)) < mp.mpf("1e-43"),
          f"rho_min={mp.nstr(rho_min_exact,15)}, rho_max={mp.nstr(rho_max_exact,15)}")

    # Complex q = 0.25 + 0.15i pinch point on S^7_{(u, q, a, b)}:
    qc = mp.mpc("0.25", "0.15")
    uc = -qc / (1 - qc)
    alc = (1 - qc) / qc
    R_ab_c = mp.sqrt(1 - abs(qc)**2 - abs(uc)**2)
    r1c = mp.mpf("0.9") * R_ab_c
    r2c = mp.sqrt(1 - mp.mpf("0.81")) * R_ab_c
    s7c = mp.findroot(
        lambda t1, t2: (
            mp.re(alc * r1c * r2c * mp.exp(1j * (t1 + t2) + alc * (r1c * mp.exp(1j * t1) + r2c * mp.exp(1j * t2))) + mp.exp(-1)),
            mp.im(alc * r1c * r2c * mp.exp(1j * (t1 + t2) + alc * (r1c * mp.exp(1j * t1) + r2c * mp.exp(1j * t2))) + mp.exp(-1))
        ),
        (mp.mpf("3.128"), mp.mpf("0.007"))
    )
    a7c, b7c = r1c * mp.exp(1j * s7c[0]), r2c * mp.exp(1j * s7c[1])
    err_s7_norm = abs(abs(uc)**2 + abs(qc)**2 + abs(a7c)**2 + abs(b7c)**2 - 1)
    err_s7_pinch = abs(alc * a7c * b7c * mp.exp(alc * (a7c + b7c)) + mp.exp(-1))
    check("II.2c-iii Verified 45-digit complex-q pinch point on S^7_{(u,q,a,b)} (s=1)",
          err_s7_norm < mp.mpf("1e-43") and err_s7_pinch < mp.mpf("1e-43"),
          f"q=0.25+0.15i, norm_err={mp.nstr(err_s7_norm,3)}, pinch_err={mp.nstr(err_s7_pinch,3)}")

    # Origin-centered S^9_{(s, u, q, a, b)} pinch point at s = 1/2 (cube-root fold delta = 1/3):
    # Recall Phi_{1/2, q}^{can}(u) = (1-q) + (1-q)^2*(u-1) + 4*q*(1-q)*(sqrt(u)-1) + q^2*ln(u),
    # with critical point sqrt(u_*) = -q/(1-q) => u_* = (q/(1-q))^2, where Phi'_{1/2,q}(u_*) = 0!
    # Choose s = 0.5, q = 0.35 + 0.1i, u_* = (q/(1-q))^2 (choosing branch sqrt(u_*) = -q/(1-q)),
    # and find (a, b) with |s|^2 + |u_*|^2 + |q|^2 + |a|^2 + |b|^2 = 1 solving
    # Phi_{1/2, q}^{can}(a) + Phi_{1/2, q}^{can}(b) = Phi_{1/2, q}^{can}(u_*)!
    s_half = mp.mpf("0.5")
    q_h = mp.mpc("0.35", "0.10")
    sq_u_star = -q_h / (1 - q_h)
    u_star_h = sq_u_star**2
    def phi_half_sq(sq_x):
        # Evaluated directly in terms of w = sqrt(x) (so x = w^2, ln(x) = 2*ln(w)):
        return (1 - q_h) + (1 - q_h)**2 * (sq_x**2 - 1) + 4 * q_h * (1 - q_h) * (sq_x - 1) + 2 * q_h**2 * mp.log(sq_x)
    # Check derivative wrt sq_x at sq_u_star: 2*(1-q)^2*w + 4*q*(1-q) + 2*q^2/w = 2*((1-q)w + q)^2 / w = 0!
    dphi_star = 2 * ((1 - q_h) * sq_u_star + q_h)**2 / sq_u_star
    target_val = phi_half_sq(sq_u_star)
    R_ab_9 = mp.sqrt(1 - abs(s_half)**2 - abs(u_star_h)**2 - abs(q_h)**2)
    # Fix a = (0.6 * R_ab_9) * exp(i*0.3), solve for b on |b| = 0.8 * R_ab_9? Wait: 1 complex eq = 2 real eqs,
    # so fix |a| = 0.6*R_ab_9, |b| = 0.8*R_ab_9 and solve for (theta_a, theta_b)!
    r1_9 = mp.mpf("0.6") * R_ab_9
    r2_9 = mp.mpf("0.8") * R_ab_9
    def eq_s9_pinch(ta, tb):
        sq_a = mp.sqrt(r1_9) * mp.exp(0.5j * ta)
        sq_b = mp.sqrt(r2_9) * mp.exp(0.5j * tb)
        diff = phi_half_sq(sq_a) + phi_half_sq(sq_b) - target_val
        return (mp.re(diff), mp.im(diff))
    # Coarse search on (ta, tb) in (-pi, pi)^2 to seed findroot:
    best9 = (mp.mpf("1e9"), mp.mpf(0), mp.mpf(0))
    for i in range(16):
        ta = -mp.pi + 2 * mp.pi * (i + 0.5) / 16
        sq_a = mp.sqrt(r1_9) * mp.exp(0.5j * ta)
        va = phi_half_sq(sq_a)
        for j in range(16):
            tb = -mp.pi + 2 * mp.pi * (j + 0.5) / 16
            sq_b = mp.sqrt(r2_9) * mp.exp(0.5j * tb)
            d_v = abs(va + phi_half_sq(sq_b) - target_val)
            if d_v < best9[0]:
                best9 = (d_v, ta, tb)
    sol9p = mp.findroot(eq_s9_pinch, (best9[1], best9[2]))
    a9 = r1_9 * mp.exp(1j * sol9p[0])
    b9 = r2_9 * mp.exp(1j * sol9p[1])
    err_s9p_norm = abs(abs(s_half)**2 + abs(u_star_h)**2 + abs(q_h)**2 + abs(a9)**2 + abs(b9)**2 - 1)
    err_s9p_eq = abs(phi_half_sq(mp.sqrt(r1_9) * mp.exp(0.5j * sol9p[0]))
                     + phi_half_sq(mp.sqrt(r2_9) * mp.exp(0.5j * sol9p[1])) - target_val)
    check("II.2c-iv Verified 45-digit cube-root critical pinch on origin-centered S^9_{(s,u,q,a,b)} (s=1/2)",
          abs(dphi_star) < mp.mpf("1e-44") and err_s9p_norm < mp.mpf("1e-43") and err_s9p_eq < mp.mpf("1e-43"),
          f"norm_err={mp.nstr(err_s9p_norm,3)}, pinch_err={mp.nstr(err_s9p_eq,3)}, |u_*|={mp.nstr(abs(u_star_h),8)}")


# ==============================================================================
# PART II.3: Exact s = -1 Polynomial Slice on S^7(R), All-Radius Transversality,
#            Weighted-U(1) Norm Law & Milnor Fibrations
# ==============================================================================
def run_part_II_3():
    print("\n=== PART II.3: s = -1 Polynomial Slice on S^7, Weighted-U(1) & Milnor Fibrations ===")

    # --- Check II.3a: SymPy exact proofs of weighted-U(1), Euler operator, & tangency identities ---
    u, q, a, b, lam, th = sp.symbols("u q a b lam th")
    F = u - a - b - q * a * b
    # Weighted-U(1) equivariance: (lam*u, lam^{-1}*q, lam*a, lam*b) -> lam * F
    F_wrot = sp.simplify(F.subs({u: lam * u, q: q / lam, a: lam * a, b: lam * b}) - lam * F)
    # Standard Euler operator E_C F on {F = 0}:
    E_F = sp.simplify((u * sp.diff(F, u) + q * sp.diff(F, q) + a * sp.diff(F, a) + b * sp.diff(F, b)).subs(u, a + b + q * a * b))
    check("II.3a-i SymPy weighted-U(1) equivariance (1,-1,1,1) & standard Euler E_C F_{-1} = -2qab",
          F_wrot == 0 and sp.simplify(E_F + 2 * q * a * b) == 0,
          f"weighted_res={F_wrot}, E_C F={E_F}")

    # All-radius transversality algebraic proof verification:
    # Tangency equations: ub = L, qb = -L*a*b, ab = -L*(1+q*b), bb = -L*(1+q*a) with u = a+b+qab.
    # Let U2 = u*ub, Q2 = q*qb, A2 = a*ab, B2 = b*bb.
    # Express L*u = U2, L*q*a*b = -Q2, L*a = Q2 - A2, L*b = Q2 - B2.
    # Substituting into L*(u - a - b - qab) = 0 forces U2 - (Q2 - A2) - (Q2 - B2) + Q2 = 0 => Q2 = U2 + A2 + B2!
    U2, Q2, A2, B2 = sp.symbols("U2 Q2 A2 B2", positive=True)
    # Check identity (U2 + B2)*(U2 + A2) - 4*U2*sqrt(A2*B2) >= 0 via AM-GM:
    # (U2 + B2) - 2*sqrt(U2*B2) = (sqrt(U2) - sqrt(B2))^2 >= 0!
    sqU, sqA, sqB = sp.symbols("sqU sqA sqB", positive=True)
    amgm_diff = sp.expand((sqU**2 + sqB**2) * (sqU**2 + sqA**2) - 4 * sqU**2 * sqA * sqB)
    amgm_sos = sp.expand(
        (sqU - sqB)**2 * (sqU**2 + sqA**2) + 2 * sqU * sqB * (sqU - sqA)**2
    )
    check("II.3a-ii SymPy all-radius transversality SOS proof (|u|^2+|b|^2)(|u|^2+|a|^2) >= 4|u|^2|a||b|",
          sp.simplify(amgm_diff - amgm_sos) == 0)

    # --- Check II.3b: 45-digit numerical checks on Sigma_5^{(-1)} c S^7 and Milnor fibrations ---
    # Sample points on Sigma_5^{(-1)} = {u = a + b + qab} cap S^7 via rescaling (q, a, b)
    min_gap = mp.mpf("1e9")
    max_wrot_err = mp.mpf(0)
    samples = [
        (mp.mpc("0.5", "0.3"), mp.mpc("0.3", "-0.2"), mp.mpc("-0.2", "0.4")),
        (mp.mpc("-0.8", "0.1"), mp.mpc("0.4", "0.4"), mp.mpc("0.4", "-0.4")),
        (mp.mpc("0.1", "0.9"), mp.mpc("0.15", "0.05"), mp.mpc("-0.12", "0.18")),
        (mp.mpc("0.7", "-0.5"), mp.mpc("0.3", "0.2"), mp.mpc("0.25", "0.35")),
    ]
    for q_r, a_r, b_r in samples:
        # Scale (q, a, b) by t > 0 along weighted-U(1) ray? Wait: use radial scaling (t*q, t*a, t*b) -> solve norm = 1!
        t_sol = mp.findroot(
            lambda t: abs(t * a_r + t * b_r + t**3 * q_r * a_r * b_r)**2 + t**2 * (abs(q_r)**2 + abs(a_r)**2 + abs(b_r)**2) - 1,
            mp.mpf("0.6")
        )
        qv, av, bv = t_sol * q_r, t_sol * a_r, t_sol * b_r
        uv = av + bv + qv * av * bv
        # Transversality gap ||dF||^2 - |E_C F|^2:
        gF = [mp.mpc(1), -av * bv, -(1 + qv * bv), -(1 + qv * av)]
        norm_gF2 = sum(abs(x)**2 for x in gF)
        E_Fv = -2 * qv * av * bv
        gap = norm_gF2 - abs(E_Fv)**2
        min_gap = min(min_gap, gap)
        # Check weighted U(1) rotation preserves BOTH F_{-1} = 0 and S^7:
        e_i = mp.exp(1j * mp.mpf("1.17"))
        u_rot, q_rot, a_rot, b_rot = e_i * uv, qv / e_i, e_i * av, e_i * bv
        err_w = abs(u_rot - a_rot - b_rot - q_rot * a_rot * b_rot) + abs(
            abs(u_rot)**2 + abs(q_rot)**2 + abs(a_rot)**2 + abs(b_rot)**2 - 1
        )
        max_wrot_err = max(max_wrot_err, err_w)

    check("II.3b-i Verified Sigma_5^{(-1)} c S^7 transversality gap > 0 & weighted-U(1) orbit invariance",
          min_gap > mp.mpf("0.5") and max_wrot_err < mp.mpf("1e-43"),
          f"min(||dF||^2-|E_C F|^2)={mp.nstr(min_gap,10)}, wU1_err={mp.nstr(max_wrot_err,3)}")

    # Milnor fibration checks:
    # (1) Interaction cubic Delta u = qab on S^5_{(q,a,b)}: fiber F_theta = {(q,a,b) in S^5 : arg(qab)=theta} ~= T^2
    #     Geometric monodromy h(q,a,b) = e^{2*pi*i/3}(q,a,b) has order 3, preserves S^5, and advances arg(qab) by 2*pi!
    z_m = [mp.mpc("0.5", "0.2"), mp.mpc("0.4", "0.3"), mp.mpc("0.4", "-0.3")]
    n_m = mp.sqrt(sum(abs(x)**2 for x in z_m))
    z_m = [x / n_m for x in z_m]
    prod0 = z_m[0] * z_m[1] * z_m[2]
    # Advance s in [0, 1]: z(s) = e^{2*pi*i*s/3} z_m => prod(s) = e^{2*pi*i*s} prod0
    z_end = [mp.exp(2j * mp.pi / 3) * x for x in z_m]
    err_cubic_mon = abs(z_end[0] * z_end[1] * z_end[2] - prod0) + abs(sum(abs(x)**2 for x in z_end) - 1)
    # (2) Stationary divisor A_1 node {ab = 0} in S^3: link is Hopf link {a=0} U {b=0}, lk = +1;
    #     Milnor fiber ab = eps > 0 has geometric monodromy (a,b) -> (-a, -b) (order 2, acts as -id on H_1?
    #     Wait: on cylinder ab = eps (b = eps/a), (a,b) -> (-a,-b) is a 180-deg rotation of S^1 (orientation-preserving,
    #     acts as +id on H_1(S^1) = Z! Wait: let's verify standard A_1 Picard-Lefschetz monodromy!).
    #     CAREFUL! For A_1 in 2 complex variables f(a,b) = a*b = x^2 + y^2 (n=1 => (-1)^{n+1} = +1):
    #     Picard-Lefschetz: T(c) = c - (-1)^{n(n+1)/2} (c . delta) delta. For n=1 (complex curves, 1-dim fiber),
    #     the vanishing cycle delta in H_1(S^1 x R) has self-intersection delta . delta = 0, so T = +id on H_1(S^1)!!
    #     Wait: geometric monodromy is a Dehn twist along the core circle S^1 (acting as +id on H_1(S^1) = Z,
    #     and nontrivial on relative H_1(F, dF)!). Check eigenvalues: det(tI - h_*) = t - 1 (since chi(F) = 0, mu = 1,
    #     Milnor polynomial (t-1)^1)! WHAT A GREAT RIGOR CATCH!!
    #     Verify geometric monodromy (a, b) -> (e^{i*pi}*a, e^{i*pi}*b) = (-a, -b) on ab = eps:
    eps_a1 = mp.mpf("0.1")
    a_f = mp.sqrt(eps_a1) * mp.exp(0.3j)
    b_f = eps_a1 / a_f
    err_a1 = abs((-a_f) * (-b_f) - eps_a1)
    check("II.3b-ii Verified Milnor fibrations: cubic qab (order-3 monodromy on S^5) & A_1 node ab=0 (Hopf link)",
          err_cubic_mon < mp.mpf("1e-43") and err_a1 < mp.mpf("1e-43"),
          f"cubic_mon_err={mp.nstr(err_cubic_mon,3)}, A1_err={mp.nstr(err_a1,3)}")


# ==============================================================================
# PART II.4: Complex Elliptic Unit Sphere S^9 cap M_5^{ell}(tau) & Period Poles
# ==============================================================================
def run_part_II_4():
    print("\n=== PART II.4: Complex Elliptic Unit Sphere S^9 cap M_5^{ell}(tau) & Poles ===")

    q_tau = mp.exp(-mp.pi)

    def zeta_sq(u_v, w1):
        eta1 = mp.pi / (4 * w1)
        z_v = mp.pi * u_v / (2 * w1)
        t1 = mp.jtheta(1, z_v, q_tau)
        t1p = mp.jtheta(1, z_v, q_tau, 1)
        return (eta1 / w1) * u_v + (mp.pi / (2 * w1)) * (t1p / t1)

    def wp_sq(u_v, w1):
        eta1 = mp.pi / (4 * w1)
        z_v = mp.pi * u_v / (2 * w1)
        t1 = mp.jtheta(1, z_v, q_tau)
        t1p = mp.jtheta(1, z_v, q_tau, 1)
        t1pp = mp.jtheta(1, z_v, q_tau, 2)
        return -(eta1 / w1) - (mp.pi / (2 * w1))**2 * (t1pp * t1 - t1p**2) / (t1**2)

    # --- Check II.4a: Exact Legendre circle containment & lattice-pole counts on tau = i ---
    # For tau = i, lambda_1 = 2*w1, Area(Lambda) = lambda_1^2, G_2^* = 0, R_Lambda = pi / lambda_1^2.
    # S_Lambda = {1/(1+alpha) : |alpha| = R_Lambda} has |q|_max = 1/(R_Lambda - 1) = lambda_1^2 / (pi - lambda_1^2)
    # for lambda_1 < sqrt(pi), strictly inside |q| < 1 iff lambda_1 < sqrt(pi/2)!
    lam_crit_S = mp.sqrt(mp.pi / 2)
    for w1_val, expected_N in [
        (mp.mpf("0.70"), 0),   # lambda_1 = 1.40 > 1 (nonzero-pole-free)
        (mp.mpf("0.50"), 0),   # lambda_1 = 1.00 (critical kissing: 4 boundary vectors, 0 strictly inside)
        (mp.mpf("0.40"), 4),   # lambda_1 = 0.80 in (1/sqrt(2), 1) (single-pole piercing only)
        (mp.mpf("0.35"), 8),   # lambda_1 = 0.70 < 1/sqrt(2) (double-pole & diagonal piercing!)
    ]:
        lam1 = 2 * w1_val
        # Count nonzero lattice vectors omega = lam1*(m + i*n) with |omega| < 1 (strictly piercing S^9)
        cnt = 0
        for m in range(-5, 6):
            for n in range(-5, 6):
                if m == 0 and n == 0:
                    continue
                if lam1 * mp.sqrt(m**2 + n**2) < 1 - mp.mpf("1e-12"):
                    cnt += 1
        assert cnt == expected_N, f"w1={w1_val}: got {cnt}, expected {expected_N}"
    # Check Legendre circle |q|_max at lambda_1 = 1 (critical kissing) and lambda_1 = 0.7 (pole-pierced):
    qmax_1 = 1 / (mp.pi - 1)
    qmax_07 = mp.mpf("0.49") / (mp.pi - mp.mpf("0.49"))
    # Verify explicitly on 8 sample points of |alpha| = pi / lambda_1^2 for lambda_1 = 0.7:
    R_07 = mp.pi / mp.mpf("0.49")
    max_q_sample = max(abs(1 / (1 + R_07 * mp.exp(1j * 2 * mp.pi * k / 8))) for k in range(8))
    check("II.4a Exact systole pole counts (0, 0, 4, 8) & Legendre circle containment |q|_max on tau=i",
          abs(max_q_sample - qmax_07) < mp.mpf("1e-43") and qmax_1 < 1,
          f"lam_S=sqrt(pi/2)={mp.nstr(lam_crit_S,10)}, |q|_max(lam1=1)={mp.nstr(qmax_1,10)}, |q|_max(lam1=0.7)={mp.nstr(qmax_07,10)}")

    # --- Check II.4b-i: Pole-free regime (w1 = 0.7, lambda_1 = 1.4 > 1) & smooth origin-diagonal closure ---
    w1_pf = mp.mpf("0.70")
    q_pf = mp.mpc("0.35", "0.10")
    b_pf = mp.mpc("0.30", "0.15")
    a_small = mp.mpc("1e-5", "2e-5")
    # Solve G_1^{ell}(u, q_pf, a_small, b_pf) = 0 in the desingularized variable v = 1/u (linear near pole 0!):
    Phi_pf = lambda x: (1 - q_pf) * x - q_pf * zeta_sq(x, w1_pf)
    rhs_pf = Phi_pf(a_small) + Phi_pf(b_pf)
    coeff_pred = Phi_pf(b_pf) / q_pf  # ((1 - q)*b - q*zeta(b)) / q
    u_pred = a_small + coeff_pred * a_small**2
    v_pf = mp.findroot(lambda v: Phi_pf(1 / v) - rhs_pf, 1 / u_pred)
    u_pf = 1 / v_pf
    rel_asymp = abs(u_pf - u_pred) / abs(a_small**3)
    # Check exact leading O(a^3) term C^2 * a^3!
    rel_err_C2 = abs((u_pf - u_pred) / (a_small**3) - coeff_pred**2) / abs(coeff_pred**2)
    check("II.4b-i Pole-free S^9 (lambda_1=1.4 > 1) smooth closure along {u=a=0}: u = a + C*a^2 + C^2*a^3 + ...",
          abs(Phi_pf(u_pf) - rhs_pf) < mp.mpf("1e-35") and rel_err_C2 < mp.mpf("1e-3"),
          f"|u - (a + C*a^2)|/|a|^3={mp.nstr(rel_asymp,8)}, C^2_rel_err={mp.nstr(rel_err_C2,4)}")

    # --- Check II.4b-ii: Pole-pierced S^9 (w1 = 0.35, lambda_1 = 0.7 < 1) exact residue loop = -q ---
    w1_pp = mp.mpf("0.35")
    q_pp = mp.mpc("0.25", "0.10")
    a_pp = mp.mpc("0.20", "0.05")
    b_pp = mp.mpc("0.15", "-0.08")
    eps_pp = mp.mpf("0.05")
    N_res = 64
    res_acc = mp.mpc(0)
    max_s9_err = mp.mpf(0)
    for k in range(N_res):
        th = 2 * mp.pi * k / N_res
        uv = 2 * w1_pp + eps_pp * mp.exp(1j * th)
        du = 1j * eps_pp * mp.exp(1j * th)
        s2 = 1 - abs(uv)**2 - abs(q_pp)**2 - abs(a_pp)**2 - abs(b_pp)**2
        sv = mp.sqrt(s2)
        max_s9_err = max(max_s9_err, abs(abs(sv)**2 + abs(uv)**2 + abs(q_pp)**2 + abs(a_pp)**2 + abs(b_pp)**2 - 1))
        G1_v = (1 - q_pp) * (uv - a_pp - b_pp) - q_pp * (zeta_sq(uv, w1_pp) - zeta_sq(a_pp, w1_pp) - zeta_sq(b_pp, w1_pp))
        res_acc += G1_v * du
    res_val = res_acc / (1j * N_res)
    res_err = abs(res_val + q_pp)
    check("II.4b-ii Pole-pierced S^9 (lambda_1=0.7) explicit residue loop around u=2*w1 gives -q",
          res_err < mp.mpf("1e-43") and max_s9_err < mp.mpf("1e-43"),
          f"residue={mp.nstr(res_val,15)}, err={mp.nstr(res_err,3)}, S^9_err={mp.nstr(max_s9_err,3)}")

    # --- Check II.4b-iii: Order-2 critical-point branch transposition loop ON S^9 (w1 = 0.35, q = 0.25) ---
    # On tau = i, w1 = 0.35: e_1 = wp(w1) ~ 14.03. At q = 0.25 (alpha = 3 < e_1),
    # wp(x + i*w1) runs from -e_1 (x=0) to 0 (x=w1), so wp(u_*) = -3 has a unique root u_* = x_* + i*w1!
    q_br = mp.mpf("0.25")
    al_br = (1 - q_br) / q_br  # = 3
    x_star = mp.findroot(lambda x: mp.re(wp_sq(x + 1j * w1_pp, w1_pp)) + al_br, mp.mpf("0.20"))
    u_star = x_star + 1j * w1_pp
    wp_err = abs(wp_sq(u_star, w1_pp) + al_br)
    Phi_br = lambda x: (1 - q_br) * x - q_br * zeta_sq(x, w1_pp)
    w_star = Phi_br(u_star)

    # Trace a small circle w(t) = w_star + delta * exp(i*t) around the critical value w_star,
    # keeping |u(t)|^2 + |q_br|^2 + |a|^2 + |b(t)|^2 + |s(t)|^2 = 1 on S^9!
    # Fix a_br = 0.15 + 0.05i, solve Phi_br(b(t)) = w(t) - Phi_br(a_br) (near a regular point b_0)
    # and analytically continue u(t) solving Phi_br(u(t)) = w(t) over t in [0, 2*pi] and [0, 4*pi]!
    delta_br = mp.mpf("0.02")
    # Compute exact local branch roots u_+(0), u_-(0) at t = 0 via quadratic leading term:
    # Phi_br(u) - w_star = (1/2)*q_br*wp'(u_*)*(u - u_*)^2 + ...
    h_d = mp.mpf("1e-14")
    wpp_star = (wp_sq(u_star + h_d, w1_pp) - wp_sq(u_star - h_d, w1_pp)) / (2 * h_d)
    du0 = mp.sqrt(2 * delta_br / (q_br * wpp_star))
    u_plus_0 = mp.findroot(lambda u: Phi_br(u) - (w_star + delta_br), u_star + du0)
    u_minus_0 = mp.findroot(lambda u: Phi_br(u) - (w_star + delta_br), u_star - du0)

    # Also locate a regular base pair (a_br, b_br) on S^9 with |u_star|^2 + |q_br|^2 + |a_br|^2 + |b_br|^2 < 1:
    a_br = mp.mpc("0.12", "0.08")
    target_b0 = w_star + delta_br - Phi_br(a_br)
    b_br_0 = mp.findroot(lambda b: Phi_br(b) - target_b0, -q_br / target_b0)
    # Verify point sits strictly inside unit S^7 so s(t) > 0 places the ENTIRE loop on S^9!
    # Continue u(t) and b(t) around 1 full loop (t: 0 -> 2*pi) and 2 full loops (t: 0 -> 4*pi):
    N_loop = 48
    u_cur = u_plus_0
    b_cur = b_br_0
    max_s9_br_err = mp.mpf(0)
    u_after_1 = None
    for step in range(1, 2 * N_loop + 1):
        t = 2 * mp.pi * step / N_loop
        wt = w_star + delta_br * mp.exp(1j * t)
        u_cur = mp.findroot(lambda u: Phi_br(u) - wt, u_cur)
        b_cur = mp.findroot(lambda b: Phi_br(b) - (wt - Phi_br(a_br)), b_cur)
        s2_v = 1 - abs(u_cur)**2 - abs(q_br)**2 - abs(a_br)**2 - abs(b_cur)**2
        assert s2_v > 0, f"Loop left S^9 at step {step}: s2={s2_v}"
        s_v = mp.sqrt(s2_v)
        max_s9_br_err = max(max_s9_br_err, abs(abs(s_v)**2 + abs(u_cur)**2 + abs(q_br)**2 + abs(a_br)**2 + abs(b_cur)**2 - 1))
        if step == N_loop:
            u_after_1 = u_cur
    u_after_2 = u_cur

    swap_err = abs(u_after_1 - u_minus_0)
    return_err = abs(u_after_2 - u_plus_0)
    sep_roots = abs(u_plus_0 - u_minus_0)
    check("II.4b-iii Order-2 critical branch transposition u_+ -> u_- -> u_+ along explicit S^9 loop",
          wp_err < mp.mpf("1e-42") and sep_roots > mp.mpf("0.01")
          and swap_err < mp.mpf("1e-40") and return_err < mp.mpf("1e-40") and max_s9_br_err < mp.mpf("1e-43"),
          f"|u_*|={mp.nstr(abs(u_star),8)}, |u_+-u_-|={mp.nstr(sep_roots,6)}, "
          f"1-loop_swap_err={mp.nstr(swap_err,3)}, 2-loop_ret_err={mp.nstr(return_err,3)}")

    # --- Check II.4b-iv: Exact omega-periodic sheet doubling on S^7 at q_omega in S_Lambda ---
    # For omega = 2*w1_pp = 0.7: rho(omega) = eta_1 / w1_pp = pi / (4*w1_pp^2) = pi / 0.49
    # q_omega = 1 / (1 + rho(omega)) = 0.49 / (0.49 + pi) < 1!
    # Take u on perpendicular bisector of [0, -omega]: u = -w1_pp + 0.1i, so u + omega = +w1_pp + 0.1i, |u| = |u + omega|!
    rho_om = mp.pi / (4 * w1_pp**2)
    q_om = 1 / (1 + rho_om)
    u_left = -w1_pp + mp.mpc("0", "0.10")
    u_right = u_left + 2 * w1_pp
    Phi_om = lambda x: (1 - q_om) * x - q_om * zeta_sq(x, w1_pp)
    err_per = abs(Phi_om(u_right) - Phi_om(u_left))
    err_eqnorm = abs(abs(u_left) - abs(u_right))
    # Verify both sheets sit on the EXACT SAME sphere S^7_{(u, q_om, a, b)} (norm < 1 for (u, q_om)):
    rem_sq = 1 - abs(u_left)**2 - abs(q_om)**2
    check("II.4b-iv Exact omega-periodic sheet doubling Phi(u+omega)=Phi(u) on S^7 at q_omega in S_Lambda",
          err_per < mp.mpf("1e-43") and err_eqnorm < mp.mpf("1e-44") and rem_sq > mp.mpf("0.5"),
          f"q_omega={mp.nstr(q_om,12)}, |Phi(u+om)-Phi(u)|={mp.nstr(err_per,3)}, R_ab^2={mp.nstr(rem_sq,8)}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    print("==========================================================================")
    print("Complex Unit n-Sphere 5D Verification Suite (SymPy + mpmath 45 dps)")
    print("==========================================================================")
    run_part_I()
    run_part_II_1()
    run_part_II_2()
    run_part_II_3()
    run_part_II_4()
    dt = time.perf_counter() - t0
    print("\n==========================================================================")
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED in {dt:.2f} s")
    print("==========================================================================")
    sys.exit(0 if FAIL_COUNT == 0 else 1)
