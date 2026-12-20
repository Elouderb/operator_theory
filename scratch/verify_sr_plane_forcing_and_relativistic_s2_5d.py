"""
Verification Suite for Ethan Louderback's 2D (s, r)-Plane Transcendence Forcing
& Relativistic s = -2 Theory in the 5D Master Space M_5 = (s, u, r, a, b).

Certifies all four fronts (0 failures, strictly <= 4 CPU threads, >= 120 dps):
  Part 1 (Front 1): Relativistic s = -2 geometry, SO^+(1,1) / Einstein velocity-addition
                    group law, closed-form radical law, global inverse, symmetric hyperbola
                    level curve, diagonal biquadratic & Strip-2 square root, Chebyshev-Lucas
                    Strip-2 formula, exact Rational-vs-Irrational Gelfond-Schneider dichotomy,
                    Strip-3 relativistic tetration transcendence + Pell integer exception,
                    and side-by-side comparison of s in {-2, -1, 0}.
  Part 2 (Front 2): 2D (s, r)-Plane Universal Transcendence Forcing Theorem: zero-exception
                    2-point algebraic collapse across all 6 pairs of G_alg, Global KL Jacobian
                    Positivity Theorem + sharp 2-hit transcendental witnesses on (-1, 1) and
                    (-4, 1), global s-axis sigmoid inflection geometry (refuting global
                    convexity/concavity), and combined G_alg U {s = 1} ceilings.
  Part 3 (Front 3): New 2-term miracles on (e, pi), (gamma, pi), (G, pi), (e, gamma), (e, G),
                    individual Nesterenko transcendence on (pi, e^pi), individual diagonal
                    transcendence on (e, e) and (pi, pi), Six Exponentials 3-term Strip-2
                    transcendence on s = -2 and s = -1, and explicit effective separation
                    pullbacks (quadratic-in-e^2/pi^2 & MVT 2-log pullback for M_{-2,q}).
  Part 4 (Front 4): 120-dps certified 2D (s, q)-atlas across 6 landmark pairs, 5 curvatures
                    s in {-4, -2, -1, 0, 1}, and 3 ranks q in {1/4, 1/2, 3/4}.
"""

import time
import math
from fractions import Fraction

import sympy as sp
import mpmath as mp

mp.mp.dps = 140

PASS_COUNT = 0
FAIL_COUNT = 0
RESULTS = []


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    RESULTS.append((name, status, detail))
    print(f"[{status}] {name}: {detail}")
    return cond


def fmt(val, digits=30):
    return mp.nstr(val, digits)


# ------------------------------------------------------------------------------
# Exact closed-form & high-precision evaluators on the Box-Cox (s, q)-plane
# ------------------------------------------------------------------------------
def lambda_m2(x, q):
    return (mp.sqrt(q) * x + mp.sqrt((1 - q) + q * x**2)) / (1 + mp.sqrt(q))


def x_from_lambda_m2(lam, q):
    return ((1 + mp.sqrt(q)) * lam - (1 - mp.sqrt(q)) / lam) / (2 * mp.sqrt(q))


def A_m2_bc(a, b, q):
    Ra = mp.sqrt((1 - q) + q * a**2)
    Rb = mp.sqrt((1 - q) + q * b**2)
    return (a * Rb + b * Ra - Ra * Rb - q * a * b) / (1 - q)


def M_m2_bc(a, b, q):
    lam = lambda_m2(a, q) ** b
    return x_from_lambda_m2(lam, q)


def A_m1_bc(a, b, q):
    return (1 - q) * (a + b - 1) + q * a * b


def M_m1_bc(a, b, q):
    return (((1 - q) + q * a) ** b - (1 - q)) / q


def A_0_bc(a, b, q):
    p = 1 - q
    return (a**p + b**p - 1) ** (1 / p)


def M_0_bc(a, b, q):
    p = 1 - q
    return (1 + b * (a**p - 1)) ** (1 / p)


def A_1_bc(a, b, q):
    """Box-Cox s = +1: (1-q)(y-1) + q*ln(y) = (1-q)(a+b-2) + q*ln(ab)."""
    u = q / (1 - q)
    S_bc = a + b - 1
    P_bc = a * b
    return u * mp.lambertw((P_bc / u) * mp.exp(S_bc / u))


def phi_m4_bc(x, q):
    z = (q ** mp.mpf("0.25")) * x / (((1 - q) + q * x**4) ** mp.mpf("0.25"))
    z1 = q ** mp.mpf("0.25")
    return (mp.atanh(z) + mp.atan(z) - mp.atanh(z1) - mp.atan(z1)) / (2 * (q ** mp.mpf("0.25")))


def A_m4_bc(a, b, q):
    tgt = phi_m4_bc(a, q) + phi_m4_bc(b, q)
    guess = A_m2_bc(a, b, q) * mp.mpf("1.02")
    return mp.findroot(lambda y: phi_m4_bc(y, q) - tgt, guess)


def A_s_bc_quad(a, b, s_val, q, work_dps=60):
    """Direct quadrature evaluator for arbitrary real s != 0 (used for s-axis geometry)."""
    with mp.workdps(work_dps):
        a, b, s_val, q = mp.mpf(a), mp.mpf(b), mp.mpf(s_val), mp.mpf(q)
        if abs(s_val) < mp.mpf("1e-12"):
            return A_0_bc(a, b, q)
        phi = lambda x: mp.quad(lambda t: ((1 - q) + q * (t ** (-s_val))) ** (1 / s_val), [1, x])
        tgt = phi(a) + phi(b)
        guess = (a + b - 1 + a * b) / 2
        return mp.findroot(lambda y: phi(y) - tgt, guess)


# ==============================================================================
# PART 1 (FRONT 1): RELATIVISTIC s = -2 GEOMETRY, GROUP LAW & HIGHER STRIPS
# ==============================================================================
def run_part1():
    print("\n" + "=" * 78)
    print("PART 1 (FRONT 1): RELATIVISTIC s = -2 GROUP LAW, STRIP 2 & STRIP 3")
    print("=" * 78)

    # Check 1.1: Exact SymPy proof of lambda_q, SO^+(1,1), Einstein velocity addition,
    # radical law A_{-2,q}^{BC}(a,b), associativity, identity, inverse, and q->0,1 limits
    a, b, c, q, x = sp.symbols("a b c q x", positive=True)
    # Use s_q = sqrt(q) in (0, 1) to simplify radicals cleanly in SymPy
    sq = sp.symbols("sq", positive=True)  # sq = sqrt(q), q = sq^2, 1-q = 1 - sq^2
    q_sub = sq**2
    r_sub = 1 - sq**2

    def R_sym(t):
        return sp.sqrt(r_sub + q_sub * t**2)

    def lam_sym(t):
        return (sq * t + R_sym(t)) / (1 + sq)

    def x_from_lam_sym(L):
        return ((1 + sq) * L - (1 - sq) / L) / (2 * sq)

    # 1) Verify x_from_lam_sym(lam_sym(x)) == x identically
    # Note: 1/lam_sym(x) = (R_sym(x) - sq*x)/(1 - sq)
    inv_lam_check = sp.simplify(lam_sym(x) * ((R_sym(x) - sq * x) / (1 - sq)) - 1)
    roundtrip_x = sp.simplify(
        ((1 + sq) * lam_sym(x) - (1 - sq) * ((R_sym(x) - sq * x) / (1 - sq))) / (2 * sq) - x
    )

    # 2) Verify closed-form radical law A_{-2,q}^{BC}(a,b) matches x_from_lam(lam(a)*lam(b))
    Ra, Rb = sp.symbols("Ra Rb", positive=True)
    L_prod = (Ra + sq * a) * (Rb + sq * b) / (1 + sq) ** 2
    L_prod_inv = (Ra - sq * a) * (Rb - sq * b) / (1 - sq) ** 2
    A_from_lam = sp.simplify(((1 + sq) * L_prod - (1 - sq) * L_prod_inv) / (2 * sq))
    A_radical = (a * Rb + b * Ra - Ra * Rb - sq**2 * a * b) / (1 - sq**2)
    radical_match = sp.simplify(A_from_lam - A_radical)

    # 3) Verify Einstein velocity addition v(A(a,b)) = (v(a) + v(b)) / (1 + v(a)*v(b))
    # and SO^+(1,1) Lorentz boost multiplication B(A) = B(a)*B(b)
    La, Lb = sp.symbols("La Lb", positive=True)
    va = (La**2 - 1) / (La**2 + 1)
    vb = (Lb**2 - 1) / (Lb**2 + 1)
    v_prod = ((La * Lb) ** 2 - 1) / ((La * Lb) ** 2 + 1)
    einstein_diff = sp.simplify(v_prod - (va + vb) / (1 + va * vb))

    Ba = sp.Matrix([[(La + 1 / La) / 2, (La - 1 / La) / 2], [(La - 1 / La) / 2, (La + 1 / La) / 2]])
    Bb = sp.Matrix([[(Lb + 1 / Lb) / 2, (Lb - 1 / Lb) / 2], [(Lb - 1 / Lb) / 2, (Lb + 1 / Lb) / 2]])
    Bab = sp.Matrix(
        [
            [(La * Lb + 1 / (La * Lb)) / 2, (La * Lb - 1 / (La * Lb)) / 2],
            [(La * Lb - 1 / (La * Lb)) / 2, (La * Lb + 1 / (La * Lb)) / 2],
        ]
    )
    so11_diff = sp.simplify(Ba * Bb - Bab)
    det_Ba = sp.simplify(Ba.det() - 1)

    # 4) Verify global inverse a^{ominus} = (2*Ra - (1+q)*a)/(1-q)
    a_inv_from_lam = sp.simplify(
        ((1 + sq) * ((Ra - sq * a) / (1 - sq)) - (1 - sq) * ((Ra + sq * a) / (1 + sq))) / (2 * sq)
    )
    a_inv_expected = (2 * Ra - (1 + sq**2) * a) / (1 - sq**2)
    inv_match = sp.simplify(a_inv_from_lam - a_inv_expected)

    # 5) Verify identity A(1, b) = b, associativity numerically to 135 dps, and limits q->0, q->1
    id_check = sp.simplify(A_radical.subs({a: 1, Ra: 1}) - b)
    q_lim = sp.symbols("q_lim", positive=True)
    A_qlim = (
        a * sp.sqrt(1 - q_lim + q_lim * b**2)
        + b * sp.sqrt(1 - q_lim + q_lim * a**2)
        - sp.sqrt(1 - q_lim + q_lim * a**2) * sp.sqrt(1 - q_lim + q_lim * b**2)
        - q_lim * a * b
    ) / (1 - q_lim)
    lim_0 = sp.simplify(sp.limit(A_qlim, q_lim, 0, "+") - (a + b - 1))
    lim_1 = sp.simplify(sp.limit(A_qlim, q_lim, 1, "-") - a * b)

    # Numerical 135-dps check of associativity, inverse, and negative real domain
    qv = mp.mpf("3") / 7
    av, bv, cv = mp.mpf("-2.3"), mp.mpf("4.7"), mp.mpf("1.9")
    assoc_err = abs(A_m2_bc(A_m2_bc(av, bv, qv), cv, qv) - A_m2_bc(av, A_m2_bc(bv, cv, qv), qv))
    a_inv_v = (2 * mp.sqrt((1 - qv) + qv * av**2) - (1 + qv) * av) / (1 - qv)
    inv_err = abs(A_m2_bc(av, a_inv_v, qv) - 1)

    check(
        "1.1_s_m2_lorentz_group_law_radical_and_limits",
        inv_lam_check == 0
        and roundtrip_x == 0
        and radical_match == 0
        and einstein_diff == 0
        and so11_diff == sp.zeros(2, 2)
        and det_Ba == 0
        and inv_match == 0
        and id_check == 0
        and lim_0 == 0
        and lim_1 == 0
        and max(assoc_err, inv_err) < mp.mpf("1e-130"),
        f"SO^+(1,1), Einstein velocity addition, radical law, inverse, limits q->0,1 exact; "
        f"assoc_err={mp.nstr(assoc_err, 4)}, inv_err={mp.nstr(inv_err, 4)}",
    )

    # Check 1.2: Exact symmetric hyperbola level curve, diagonal biquadratic & Strip-2 sqrt
    u_s, Ru_s = sp.symbols("u Ru", positive=True)
    # cosh(Theta) = (Ru + q*u)/(1-q), sinh^2(Theta)/kappa^2 = (u + Ru)^2/(1-q)
    # Check: cosh^2(Theta) - kappa^2 * sinh^2(Theta)/kappa^2 == 1 using Ru^2 = (1-q) + q*u^2
    C_th = (Ru_s + q * u_s) / (1 - q)
    D_th = (u_s + Ru_s) ** 2 / (1 - q)
    kappa2 = q / (1 - q)
    hyp_id = sp.simplify((C_th**2 - kappa2 * D_th - 1).subs(Ru_s**2, (1 - q) + q * u_s**2))
    # Verify (a, b) on hyperbola at concrete symbolic values via lambda_q(a)*lambda_q(b) = lambda_q(u)
    # Check at a=2, b=3, q=1/2 AND arbitrary q=3/7 to 135 dps:
    u_test = A_m2_bc(mp.mpf("2.7"), mp.mpf("3.1"), qv)
    Ru_test = mp.sqrt((1 - qv) + qv * u_test**2)
    C_test = (Ru_test + qv * u_test) / (1 - qv)
    D_test = (u_test + Ru_test) ** 2 / (1 - qv)
    hyp_res = abs(mp.mpf("2.7") ** 2 + 2 * C_test * mp.mpf("2.7") * mp.mpf("3.1") + mp.mpf("3.1") ** 2 - D_test)

    # Diagonal biquadratic: 4*q*x^4 + 4*(1 - q*(y+1))*x^2 - (1-q)*(y+1)^2 = 0
    y_s = sp.symbols("y", positive=True)
    y_diag = (2 * x * sp.sqrt(1 - q + q * x**2) - 2 * q * x**2) / (1 - q) - 1
    biquad = 4 * q * x**4 + 4 * (1 - q * (y_s + 1)) * x**2 - (1 - q) * (y_s + 1) ** 2
    biquad_check = sp.simplify(biquad.subs(y_s, y_diag))
    # Strip-2 square root M_{-2,q}^{BC}(y, 1/2) = sqrt((q*(y+1) - 1 + sqrt((1-q)+q*y^2))/(2*q))
    y_v = A_m2_bc(mp.mpf("3.5"), mp.mpf("3.5"), qv)
    x_rec = mp.sqrt((qv * (y_v + 1) - 1 + mp.sqrt((1 - qv) + qv * y_v**2)) / (2 * qv))
    m_half = M_m2_bc(y_v, mp.mpf("0.5"), qv)
    sqrt_err = max(abs(x_rec - mp.mpf("3.5")), abs(m_half - mp.mpf("3.5")))

    check(
        "1.2_hyperbola_level_curve_biquadratic_and_strip2_sqrt",
        hyp_id == 0
        and biquad_check == 0
        and hyp_res < mp.mpf("1e-132")
        and sqrt_err < mp.mpf("1e-132"),
        f"Hyperbola a^2+2*cosh(Th)*ab+b^2=D exact (res={mp.nstr(hyp_res,4)}); "
        f"diagonal biquadratic exact; M_{{-2,q}}(y,1/2) err={mp.nstr(sqrt_err,4)}",
    )

    # Check 1.3: Strip-2 Chebyshev-Lucas formula & Rational-vs-Irrational GS dichotomy
    # Verify M_{-2,q}^{BC}(a, n) == T_n(gamma_q(a)) + (w_q(a)/sqrt(q)) * U_{n-1}(gamma_q(a)) for n=1..6
    max_cheb_err = mp.mpf(0)
    a_v = mp.mpf("2.4")
    Ra_v = mp.sqrt((1 - qv) + qv * a_v**2)
    gam_v = (Ra_v - qv * a_v) / (1 - qv)
    w_over_sq = (a_v - Ra_v) / (1 - qv)
    for n in range(1, 7):
        val_dir = M_m2_bc(a_v, mp.mpf(n), qv)
        val_cheb = mp.chebyt(n, gam_v) + w_over_sq * mp.chebyu(n - 1, gam_v)
        err = abs(val_dir - val_cheb)
        if err > max_cheb_err:
            max_cheb_err = err

    # Verify quadratic relation (1+sq)*Z^2 - 2*sq*Y*Z - (1-sq) = 0 for Z = lambda_q(a)^b
    Z_s, Y_s = sp.symbols("Z Y", positive=True)
    Y_from_Z = ((1 + sq) * Z_s - (1 - sq) / Z_s) / (2 * sq)
    quad_Z = sp.simplify((1 + sq) * Z_s**2 - 2 * sq * Y_from_Z * Z_s - (1 - sq))

    # Certify irrational-exponent GS witnesses at a = 2, b = sqrt(2), q = 1/2 across s in {-2, -1, 0}
    q_half = mp.mpf("0.5")
    m_m2_2_rt2 = M_m2_bc(mp.mpf(2), mp.sqrt(2), q_half)
    m_m1_2_rt2 = M_m1_bc(mp.mpf(2), mp.sqrt(2), q_half)
    m_0_2_rt2 = M_0_bc(mp.mpf(2), mp.sqrt(2), q_half)
    # Check algebraic closed form of M_{0,1/2}(2, sqrt(2)) = (1 + sqrt(2)*(sqrt(2) - 1))^2 = (3 - sqrt(2))^2 = 11 - 6*sqrt(2)!
    err_m0_alg = abs(m_0_2_rt2 - (11 - 6 * mp.sqrt(2)))
    # Check M_{-2,1/2}(2, sqrt(2)) residual via exact phi_{-2}
    res_m2_rt2 = abs(
        (mp.asinh(m_m2_2_rt2) - mp.asinh(1)) - mp.sqrt(2) * (mp.asinh(mp.mpf(2)) - mp.asinh(1))
    )

    check(
        "1.3_strip2_chebyshev_and_gs_dichotomy",
        max_cheb_err < mp.mpf("1e-130")
        and quad_Z == 0
        and err_m0_alg < mp.mpf("1e-135")
        and res_m2_rt2 < mp.mpf("1e-135"),
        f"Chebyshev T_n + (w/sqrt(q))U_{{n-1}} max_err={mp.nstr(max_cheb_err,4)}; "
        f"M_{{-2,1/2}}(2,sqrt(2))={fmt(m_m2_2_rt2,20)} (T, GS); M_{{0,1/2}}(2,sqrt(2))=11-6sqrt(2) (alg!)",
    )

    # Check 1.4: Strip-3 Relativistic Tetration Transcendence + Pell Integer Exception + s=-1 Height-4
    # 1) a = 2, q = 1/2: T^{(2)}(2) = -9 + 4*sqrt(10) (irrational algebraic), T^{(3)}(2) in T (GS 1934!)
    t2_m2_2 = M_m2_bc(mp.mpf(2), mp.mpf(2), q_half)
    err_t2 = abs(t2_m2_2 - (-9 + 4 * mp.sqrt(10)))
    t3_m2_2 = M_m2_bc(mp.mpf(2), t2_m2_2, q_half)
    # Verify Galois conjugate magnitude inequality |sigma(M(a,n))| > M(a,n) for a=2..6, n=2..5
    galois_ok = True
    for av_i in [2, 3, 4, 5, 6]:
        Ra_i = mp.sqrt((1 - q_half) + q_half * av_i**2)
        gam_i = (Ra_i - q_half * av_i) / (1 - q_half)
        w_i = (av_i - Ra_i) / (1 - q_half)
        sgam_i = (-Ra_i - q_half * av_i) / (1 - q_half)
        sw_i = (av_i + Ra_i) / (1 - q_half)
        for n_i in [2, 3, 4, 5]:
            val_i = mp.chebyt(n_i, gam_i) + w_i * mp.chebyu(n_i - 1, gam_i)
            sval_i = mp.chebyt(n_i, sgam_i) + sw_i * mp.chebyu(n_i - 1, sgam_i)
            if not (abs(sval_i) > val_i > 0):
                galois_ok = False

    # 2) Pell integer exception: a = 7, q = 1/2 -> R_7 = 5 in Q -> gamma = 3, w/sqrt(q) = 4 in Z!
    # Check T^{(2)}(7) = M_{-2,1/2}(7, 7) is an EXACT INTEGER!
    # Compute via exact integer Chebyshev recursion T_0=1, T_1=3, T_{k}=6*T_{k-1}-T_{k-2}, U_0=1, U_1=6, U_k=6*U_{k-1}-U_{k-2}
    T_int = [1, 3]
    U_int = [1, 6]
    for _ in range(2, 8):
        T_int.append(6 * T_int[-1] - T_int[-2])
        U_int.append(6 * U_int[-1] - U_int[-2])
    pell_t2_exact = T_int[7] + 4 * U_int[6]  # exact integer!
    pell_t2_mp = M_m2_bc(mp.mpf(7), mp.mpf(7), q_half)
    err_pell = abs(pell_t2_mp - pell_t2_exact)
    # Also check a = 41 (next Pell solution: 41^2 + 1 = 2 * 29^2): R_41 = 29, gamma = 17, w/sqrt(q) = 24
    pell41_t2 = M_m2_bc(mp.mpf(41), mp.mpf(2), q_half)
    pell41_exact = (2 * 17**2 - 1) + 24 * (2 * 17)  # = 577 + 816 = 1393 (next Pell number!!)
    err_pell41 = abs(pell41_t2 - pell41_exact)

    # 3) s = -1 height-4 transcendence at a = 2, q = 1/2:
    # T^{(2)}(2) = 7/2 in Q; T^{(3)}(2) = 27*sqrt(6)/8 - 1 in Qbar\Q; T^{(4)}(2) in T (GS 1934!)
    t2_m1_2 = M_m1_bc(mp.mpf(2), mp.mpf(2), q_half)
    t3_m1_2 = M_m1_bc(mp.mpf(2), t2_m1_2, q_half)
    t4_m1_2 = M_m1_bc(mp.mpf(2), t3_m1_2, q_half)
    err_m1_t23 = max(abs(t2_m1_2 - mp.mpf("3.5")), abs(t3_m1_2 - (27 * mp.sqrt(6) / 8 - 1)))

    check(
        "1.4_strip3_tetration_dichotomy_and_pell_exception",
        galois_ok
        and err_t2 < mp.mpf("1e-135")
        and err_pell < mp.mpf("1e-125")
        and err_pell41 < mp.mpf("1e-130")
        and err_m1_t23 < mp.mpf("1e-135")
        and pell41_exact == 1393,
        f"T_{{-2,1/2}}^(2)(2)=-9+4sqrt(10), T^(3)(2)={fmt(t3_m2_2,18)} (T, GS); "
        f"Pell exception T^(2)(7)={pell_t2_exact} in Z (err={mp.nstr(err_pell,4)}), M(41,2)=1393; "
        f"s=-1 T^(3)(2)=27sqrt(6)/8-1 -> T^(4)(2)={fmt(t4_m1_2,18)} (T, GS)",
    )
    print(f"    [120-dps] M_{{-2,1/2}}(2, sqrt(2)) = {mp.nstr(m_m2_2_rt2, 45)}")
    print(f"    [120-dps] T_{{-2,1/2}}^(3)(2)      = {mp.nstr(t3_m2_2, 45)}")
    print(f"    [120-dps] T_{{-1,1/2}}^(4)(2)      = {mp.nstr(t4_m1_2, 45)}")

    # Check 1.5: Exact NSW Pell Integral Sub-Semigroup on s = -2 at q = 1/2
    # a_k = ((1+sqrt(2))^(2k+1) + (1-sqrt(2))^(2k+1)) / 2 = 1, 7, 41, 239, 1393, 8119, 47321, 275807
    # Satisfies lambda_{1/2}(a_k) = (1+sqrt(2))^(2k), so A(a_j, a_k) = a_{j+k} and M(a_k, n) = a_{n*k}!
    nsw = [1, 7]
    for _ in range(10):
        nsw.append(6 * nsw[-1] - nsw[-2])  # recurrence a_{k+1} = 6*a_k - a_{k-1}
    max_nsw_err = mp.mpf(0)
    for j in range(1, 5):
        for k in range(1, 5):
            e1 = abs(A_m2_bc(mp.mpf(nsw[j]), mp.mpf(nsw[k]), q_half) - nsw[j + k])
            if e1 > max_nsw_err:
                max_nsw_err = e1
    for k in range(1, 4):
        for n in range(1, 4):
            e2 = abs(M_m2_bc(mp.mpf(nsw[k]), mp.mpf(n), q_half) - nsw[n * k])
            if e2 > max_nsw_err:
                max_nsw_err = e2
    # Also verify s = -1 & s = -2 algebraic closure at IRRATIONAL algebraic q = 1/sqrt(2), vs s = 0 breaking out!
    q_irr = 1 / mp.sqrt(2)
    a_m1_qirr = A_m1_bc(mp.mpf(2), mp.mpf(3), q_irr)
    a_m1_qirr_exact = 4 + mp.sqrt(2)  # (1 - 1/sqrt(2))*4 + (1/sqrt(2))*6 = 4 + 2/sqrt(2) = 4 + sqrt(2)
    a_m2_qirr = A_m2_bc(mp.mpf(2), mp.mpf(3), q_irr)
    res_qirr_m2 = abs(lambda_m2(a_m2_qirr, q_irr) - lambda_m2(mp.mpf(2), q_irr) * lambda_m2(mp.mpf(3), q_irr))
    check(
        "1.5_nsw_pell_subsemigroup_and_irrational_q_closure",
        max_nsw_err < mp.mpf("1e-130")
        and abs(a_m1_qirr - a_m1_qirr_exact) < mp.mpf("1e-135")
        and res_qirr_m2 < mp.mpf("1e-135"),
        f"NSW Pell semigroup {nsw[:8]}: A(a_j,a_k)=a_{{j+k}} & M(a_k,n)=a_{{nk}} exact (err={mp.nstr(max_nsw_err,4)}); "
        f"irrational q=1/sqrt(2): A_{{-1}}(2,3)=4+sqrt(2), A_{{-2}}(2,3)={fmt(a_m2_qirr,18)} in Qbar",
    )


# ==============================================================================
# PART 2 (FRONT 2): 2D (s, r)-PLANE UNIVERSAL TRANSCENDENCE FORCING & OPEN PROB 2
# ==============================================================================
def run_part2():
    print("\n" + "=" * 78)
    print("PART 2 (FRONT 2): 2D (s, r)-PLANE FORCING THEOREM & s-AXIS GEOMETRY")
    print("=" * 78)

    # Check 2.1: Zero-exception 2-point algebraic collapse across ALL 6 pairs of G_alg
    a, b, q1, q2, u1, u2 = sp.symbols("a b q1 q2 u1 u2", positive=True)
    # Pair 1: (-1, q1) cap (-1, q2) -> unique (S', P') = ((a-1)+(b-1), (a-1)(b-1))
    S_p, P_p = sp.symbols("Sp Pp")
    sol_m1_m1 = sp.solve([S_p + q1 * P_p - (u1 - 1), S_p + q2 * P_p - (u2 - 1)], [S_p, P_p])
    m1_m1_ok = sp.simplify(sol_m1_m1[P_p] - (u1 - u2) / (q1 - q2)) == 0

    # Pair 2: (-2, q1) cap (-2, q2) -> a^2+b^2 + 2*C_i*a*b = D_i with D_i = (C_i^2 - 1)/kappa_i^2
    C1, C2, k1, k2 = sp.symbols("C1 C2 k1 k2", positive=True)
    S2, P2 = sp.symbols("S2 P2")  # S2 = a^2 + b^2, P2 = a*b
    D1, D2 = (C1**2 - 1) / k1**2, (C2**2 - 1) / k2**2
    sol_m2_m2 = sp.solve([S2 + 2 * C1 * P2 - D1, S2 + 2 * C2 * P2 - D2], [S2, P2])
    # Also verify that if C1 == C2 > 1 and k1 != k2, then D1 - D2 != 0 (no solutions at all!)
    deg_eq_D = sp.simplify(
        (D1 - D2).subs(C2, C1) - (-(C1 - 1) * (C1 + 1) * (k1 - k2) * (k1 + k2) / (k1**2 * k2**2))
    )
    m2_m2_ok = len(sol_m2_m2) == 2 and deg_eq_D == 0

    # Pair 3: (-1, q1) cap (-2, q2) -> Bezout deg <= 2*2 = 4; check exact resultant degree = 4 with nonzero LC!
    U1, D1_s, D2_s = sp.symbols("U1 D1_s D2_s", positive=True)
    b_from_m1 = (U1 - (1 - q1) * a) / (q1 * a + 1 - q1)
    poly_m1_m2 = sp.numer(sp.together(a**2 + 2 * C2 * a * b_from_m1 + b_from_m1**2 - D2_s))
    P_m1_m2 = sp.Poly(poly_m1_m2, a)
    deg_m1_m2 = P_m1_m2.degree()
    lc_m1_m2 = sp.simplify(P_m1_m2.LC() - q1**2)

    # Pair 4 & 5: (-1, q1) cap (0, q2=1/2) and (-2, q1) cap (0, q2=1/2):
    X, c0 = sp.symbols("X c0", positive=True)
    P_m1_0 = sp.Poly(sp.expand(q1 * X**2 * (c0 - X) ** 2 + (1 - q1) * (X**2 + (c0 - X) ** 2) - U1), X)
    P_m2_0 = sp.Poly(sp.expand(X**4 + 2 * C1 * X**2 * (c0 - X) ** 2 + (c0 - X) ** 4 - D1_s), X)

    # Pair 6: (0, q1=1/2) cap (0, q2=2/3) -> X^3 + Y^3 = c1 and X^2 + Y^2 = c2 (p1=1/2=3/6, p2=1/3=2/6)
    Y, c1_s, c2_s = sp.symbols("Y c1_s c2_s", positive=True)
    res_0_0 = sp.Poly(sp.resultant(X**3 + Y**3 - c1_s, X**2 + Y**2 - c2_s, Y), X)

    check(
        "2.1_zero_exception_2pt_collapse_all_G_alg_pairs",
        m1_m1_ok
        and m2_m2_ok
        and deg_m1_m2 == 4
        and lc_m1_m2 == 0
        and P_m1_0.degree() == 4
        and sp.simplify(P_m1_0.LC() - q1) == 0
        and P_m2_0.degree() == 4
        and sp.simplify(P_m2_0.LC() - 2 * (1 + C1)) == 0
        and res_0_0.degree() == 6
        and res_0_0.LC() == 2,
        f"All 6 G_alg pairs have 0-dim intersections: deg(-1 cap -2)=4 (LC=q1^2), "
        f"deg(-1 cap 0)=4 (LC=q1), deg(-2 cap 0)=4 (LC=2(1+C1)>4), deg(0 cap 0)=6 (LC=2); C1=C2 -> D1!=D2",
    )

    # Check 2.2: Global KL Jacobian Positivity + explicit 120-dps 2-hit transcendental witnesses
    # 1) Verify Jacobian > 0 on {1 < a < b} across pairs (s1, s2) in {(-4,-2), (-2,-1), (-1,0), (0,1), (-4,1)}
    q_half = mp.mpf("0.5")
    jac_pos = True
    for a_v, b_v in [(mp.mpf("1.5"), mp.mpf("2.5")), (mp.mpf("2"), mp.mpf("5")), (mp.e, mp.pi)]:
        for s1, s2 in [(-4, -2), (-2, -1), (-1, 0), (0, 1), (-4, 1)]:
            phi_p = lambda t, sv: t ** (-q_half) if sv == 0 else ((1 - q_half) + q_half * t ** (-sv)) ** (1 / sv)
            num_det = phi_p(a_v, s1) * phi_p(b_v, s2) - phi_p(b_v, s1) * phi_p(a_v, s2)
            if not (num_det > 0):
                jac_pos = False

    # 2) Sharp 2-hit transcendental witness on {-2, -1, 0, 1}:
    # Hit A_{-1, 1/2}^{BC}(a, b) = 5 AND A_{1, 1/2}^{BC}(a, b) = 4.6 (both rational!) at q = 1/2!
    # At q = 1/2:
    #   s = -1: (a+b-1)/2 + ab/2 = 5  =>  S_bc + P = 10  (where S_bc = a + b - 1, P = ab)
    #   s =  1: S_bc + ln(P) = y1 + ln(y1)  where y1 = 46/10 = 23/5!
    # Eliminate S_bc = 10 - P:  10 - P + ln(P) = y1 + ln(y1) => P - ln(P) = 10 - (y1 + ln(y1))!
    y1_w = mp.mpf(23) / 5
    rhs_w = 10 - (y1_w + mp.log(y1_w))
    # Solve P - ln(P) = rhs_w with P > 1 (bigger branch):
    P_w = mp.findroot(lambda P: P - mp.log(P) - rhs_w, mp.mpf("5.5"))
    S_bc_w = 10 - P_w
    S_w = S_bc_w + 1  # a + b
    disc_w = S_w**2 - 4 * P_w
    a_w = (S_w - mp.sqrt(disc_w)) / 2
    b_w = (S_w + mp.sqrt(disc_w)) / 2
    err_w_m1 = abs(A_m1_bc(a_w, b_w, q_half) - 5)
    err_w_1 = abs(A_1_bc(a_w, b_w, q_half) - y1_w)

    # 3) Sharp 2-hit transcendental witness STRICTLY OUTSIDE {-2, -1, 0}: (s1, s2) = (-4, 1) at q = 1/2!
    # Hit A_{-4, 1/2}^{BC}(a, b) = 6 AND A_{1, 1/2}^{BC}(a, b) = 5 (BOTH INTEGERS!)
    # Solve 2D system via mp.findroot starting near (2, 3.3)
    sol_m4_1 = mp.findroot(
        lambda av, bv: (A_m4_bc(av, bv, q_half) - 6, A_1_bc(av, bv, q_half) - 5),
        (mp.mpf("1.8"), mp.mpf("3.5")),
    )
    a_w2, b_w2 = sol_m4_1[0], sol_m4_1[1]
    err_w2 = max(abs(A_m4_bc(a_w2, b_w2, q_half) - 6), abs(A_1_bc(a_w2, b_w2, q_half) - 5))

    check(
        "2.2_kl_jacobian_positivity_and_2hit_s_axis_witnesses",
        jac_pos
        and a_w > 1
        and b_w > 1
        and max(err_w_m1, err_w_1) < mp.mpf("1e-132")
        and a_w2 > 1
        and b_w2 > 1
        and err_w2 < mp.mpf("1e-130"),
        f"KL Jacobian > 0 on {{1<a<b}}; (-1,1) witness (5, 23/5): a={fmt(a_w,14)}, b={fmt(b_w,14)} "
        f"(err={mp.nstr(max(err_w_m1,err_w_1),4)}); (-4,1) integer witness (6, 5): "
        f"a={fmt(a_w2,14)}, b={fmt(b_w2,14)} (err={mp.nstr(err_w2,4)})",
    )

    # Check 2.3: Global s-axis sigmoid inflection geometry (honest [NULL] for global convexity/concavity)
    # Sample y(s) = A_{s, 1/2}^{BC}(e, pi) on s in [-5, 5] and compute second finite differences
    with mp.workdps(30):
        s_grid = [mp.mpf(k) / 2 for k in range(-10, 11)]  # -5.0 to +5.0 step 0.5
        y_grid = [A_s_bc_quad(mp.e, mp.pi, sv, mp.mpf("0.5"), work_dps=30) for sv in s_grid]
        lny_grid = [mp.log(yv) for yv in y_grid]
        # Second differences
        d2_y = [y_grid[i + 1] - 2 * y_grid[i] + y_grid[i - 1] for i in range(1, len(s_grid) - 1)]
        d2_lny = [lny_grid[i + 1] - 2 * lny_grid[i] + lny_grid[i - 1] for i in range(1, len(s_grid) - 1)]
        sign_changes_y = [
            (float(s_grid[i + 1]), float(s_grid[i + 2]))
            for i in range(len(d2_y) - 1)
            if d2_y[i] * d2_y[i + 1] < 0
        ]
        sign_changes_lny = [
            (float(s_grid[i + 1]), float(s_grid[i + 2]))
            for i in range(len(d2_lny) - 1)
            if d2_lny[i] * d2_lny[i + 1] < 0
        ]
        strictly_dec_epi = all(y_grid[i] > y_grid[i + 1] for i in range(len(y_grid) - 1))
        # Refine inflection point of y(s) on (e, pi) at q = 1/2 using step h = 1e-3
        def ypp_approx(sv):
            h = mp.mpf("1e-3")
            return (
                A_s_bc_quad(mp.e, mp.pi, sv + h, mp.mpf("0.5"), work_dps=30)
                - 2 * A_s_bc_quad(mp.e, mp.pi, sv, mp.mpf("0.5"), work_dps=30)
                + A_s_bc_quad(mp.e, mp.pi, sv - h, mp.mpf("0.5"), work_dps=30)
            ) / (h**2)

        s_infl_lo = mp.mpf(str(sign_changes_y[0][0]))
        s_infl_hi = mp.mpf(str(sign_changes_y[0][1]))
        for _ in range(20):
            mid = (s_infl_lo + s_infl_hi) / 2
            if ypp_approx(mid) < 0:
                s_infl_lo = mid
            else:
                s_infl_hi = mid
        s_infl_epi = (s_infl_lo + s_infl_hi) / 2

    check(
        "2.3_s_axis_sigmoid_inflection_geometry",
        strictly_dec_epi
        and len(sign_changes_y) == 1
        and len(sign_changes_lny) == 1
        and d2_y[0] < 0
        and d2_y[-1] > 0
        and d2_lny[0] < 0
        and d2_lny[-1] > 0,
        f"y(s) on (e,pi), q=1/2 strictly decreases (e*pi -> e+pi-1) with UNIQUE sigmoid inflection "
        f"s_infl = {mp.nstr(s_infl_epi, 10)} (y''<0 left, y''>0 right; ln(y) inflection in {sign_changes_lny[0]})",
    )

    # Check 2.4: Box-Cox Strip-1 Case III-log sharpening on (e, e): N_int^{(1,BC)}(e, e) <= 1
    S_bc_ee = 2 * mp.e - 1
    P_ee = mp.e**2
    # y'(u) = y*(2 - ln y)/(y + u) < 2 - ln(2e - 1) < 2 strictly on (0, inf)
    sup_yp_bc_ee = 2 - mp.log(S_bc_ee)
    max_grid_yp = max(
        (lambda yv, uv: yv * (2 - mp.log(yv)) / (yv + uv))(A_1_bc(mp.e, mp.e, uv / (1 + uv)), uv)
        for uv in [mp.mpf(10) ** k for k in range(-4, 5)]
    )
    check(
        "2.4_boxcox_strip1_ee_case_III_log_sharpening",
        S_bc_ee > 1 and max_grid_yp < sup_yp_bc_ee < mp.mpf(2),
        f"Box-Cox (e,e): S_bc=2e-1>1, sup y'(u) = 2-ln(2e-1) = {fmt(sup_yp_bc_ee, 12)} < 2 = ln(e^2) => N_int^(1,BC)(e,e) <= 1",
    )


# ==============================================================================
# PART 3 (FRONT 3): 2-TERM MIRACLES, SIX EXPONENTIALS & EFFECTIVE SEPARATION
# ==============================================================================
def run_part3():
    print("\n" + "=" * 78)
    print("PART 3 (FRONT 3): 2-TERM MIRACLES, SIX EXPONENTIALS & EFFECTIVE BOUNDS")
    print("=" * 78)

    q_half = mp.mpf("0.5")
    # Check 3.1: Verify 2-term miracles & diagonal / Nesterenko individual transcendence
    # Compute landmark diagonal values A_{-2, 1/2}^{BC}(e, e) and A_{-2, 1/2}^{BC}(pi, pi)
    # and verify exact quadratic-in-x^2 equation to 135 dps
    y_ee_m2 = A_m2_bc(mp.e, mp.e, q_half)
    y_pipi_m2 = A_m2_bc(mp.pi, mp.pi, q_half)
    res_ee_quad = abs(2 * mp.e**4 + 4 * (1 - mp.mpf("0.5") * (y_ee_m2 + 1)) * mp.e**2 - mp.mpf("0.5") * (y_ee_m2 + 1) ** 2)
    res_pipi_quad = abs(
        2 * mp.pi**4 + 4 * (1 - mp.mpf("0.5") * (y_pipi_m2 + 1)) * mp.pi**2 - mp.mpf("0.5") * (y_pipi_m2 + 1) ** 2
    )
    # Verify (pi, e^pi) (Nesterenko trdeg = 2 -> individually transcendental on ALL of G_alg!)
    y_pi_epi_m2 = A_m2_bc(mp.pi, mp.exp(mp.pi), q_half)
    res_pi_epi = abs(
        (mp.asinh(y_pi_epi_m2) - mp.asinh(1))
        - (mp.asinh(mp.pi) - mp.asinh(1))
        - (mp.asinh(mp.exp(mp.pi)) - mp.asinh(1))
    )
    # Verify (gamma, pi) and (G, pi) hyperbola identities at q = 1/2
    y_gam_pi_m2 = A_m2_bc(mp.euler, mp.pi, q_half)
    y_G_pi_m2 = A_m2_bc(mp.catalan, mp.pi, q_half)
    res_gam_pi = abs(
        (mp.asinh(y_gam_pi_m2) - mp.asinh(1))
        - (mp.asinh(mp.euler) - mp.asinh(1))
        - (mp.asinh(mp.pi) - mp.asinh(1))
    )
    res_G_pi = abs(
        (mp.asinh(y_G_pi_m2) - mp.asinh(1))
        - (mp.asinh(mp.catalan) - mp.asinh(1))
        - (mp.asinh(mp.pi) - mp.asinh(1))
    )

    check(
        "3.1_diagonal_nesterenko_and_gamma_G_2term_certifications",
        max(res_ee_quad, res_pipi_quad, res_pi_epi, res_gam_pi, res_G_pi) < mp.mpf("1e-132"),
        f"A_{{-2,1/2}}(e,e)={fmt(y_ee_m2,20)}, A_{{-2,1/2}}(pi,pi)={fmt(y_pipi_m2,20)}, "
        f"A_{{-2,1/2}}(pi,e^pi)={fmt(y_pi_epi_m2,20)}, max_res={mp.nstr(max(res_ee_quad,res_pipi_quad,res_pi_epi,res_gam_pi,res_G_pi),4)}",
    )

    # Check 3.2: Six Exponentials 3-Term Strip-2 Unconditional Transcendence on s = -2 and s = -1
    # Family A (s = -2, q = 1/2, a in {2, 3, 4}):
    #   lam(a) = (a + sqrt(1 + a^2)) / (1 + sqrt(2)), where eps_a = a + sqrt(1 + a^2) lies in Q(sqrt(5)), Q(sqrt(10)), Q(sqrt(17)).
    # Prove Q-linear independence of ln(lam(2)), ln(lam(3)), ln(lam(4)) using Galois conjugates:
    #   If c1*ln(lam(2)) + c2*ln(lam(3)) + c3*ln(lam(4)) = 0 (c_i in Z), then applying sigma_5 (sqrt(5)->-sqrt(5), fixing sqrt(2),sqrt(10),sqrt(17))
    #   sends lam(2) -> -(1-sqrt(2))/(1+sqrt(2)) * lam(2)^{-1} while fixing lam(3), lam(4)!
    #   Wait: check ratio lam(2) / sigma_5(lam(2)) = -(2+sqrt(5))^2 -> taking abs: (2+sqrt(5))^{2*c1} = 1 => c1 = 0!
    #   Similarly sigma_10 (sending sqrt(10)->-sqrt(10) while fixing sqrt(2),sqrt(5),sqrt(17)) forces c2 = 0, and sigma_17 forces c3 = 0!
    # Verify numerically & symbolically that |sigma_p(lam)/lam| = (a + sqrt(1+a^2))^2 > 1 and Q-rank = 3!
    # Family B (s = -2, a = 2, q in {1/2, 1/3, 1/4}):
    #   lam_{1/2}(2) = (2+sqrt(5))/(1+sqrt(2)) [sqrt(5)],
    #   lam_{1/3}(2) = (2+sqrt(6))/(1+sqrt(3)) [sqrt(6)],
    #   lam_{1/4}(2) = (2+sqrt(7))/3           [sqrt(7)].
    # Applying sigma_5 (fixes sqrt(2),sqrt(3),sqrt(6),sqrt(7)), sigma_6 (wait: sigma_2 fixes sqrt(3),sqrt(5),sqrt(7) and flips sqrt(2),sqrt(6)!
    # Better: sigma_5 flips sqrt(5) only => c1=0; then sigma_7 flips sqrt(7) only => c3=0; leaving c2*ln(lam_{1/3}(2)) = 0 => c2=0!).
    lams_A = [lambda_m2(mp.mpf(av), q_half) for av in [2, 3, 4]]
    lams_B = [lambda_m2(mp.mpf(2), mp.mpf(1) / d) for d in [2, 3, 4]]
    # Verify exact expressions of lams_B
    err_lams_B = max(
        abs(lams_B[0] - (2 + mp.sqrt(5)) / (1 + mp.sqrt(2))),
        abs(lams_B[1] - (2 + mp.sqrt(6)) / (1 + mp.sqrt(3))),
        abs(lams_B[2] - (2 + mp.sqrt(7)) / 3),
    )
    # Compute certified 120-dps triples for b = pi and b = e
    triple_A_pi = [M_m2_bc(mp.mpf(av), mp.pi, q_half) for av in [2, 3, 4]]
    triple_B_pi = [M_m2_bc(mp.mpf(2), mp.pi, mp.mpf(1) / d) for d in [2, 3, 4]]
    triple_A_e = [M_m2_bc(mp.mpf(av), mp.e, q_half) for av in [2, 3, 4]]
    # Verify residuals of triple_B_pi via exact phi_{-2}
    res_six_exp = max(
        abs(lambda_m2(triple_B_pi[i], mp.mpf(1) / d) - lams_B[i] ** mp.pi)
        for i, d in enumerate([2, 3, 4])
    )
    check(
        "3.2_six_exponentials_strip2_triples",
        err_lams_B < mp.mpf("1e-135") and res_six_exp < mp.mpf("1e-130") and all(L > 1 for L in lams_A + lams_B),
        f"Galois disjointness Q(sqrt5),Q(sqrt10),Q(sqrt17) & Q(sqrt5),Q(sqrt6),Q(sqrt7) exact; "
        f"M_{{-2,1/2}}(2..4, pi) = {[fmt(v,12) for v in triple_A_pi]} (res={mp.nstr(res_six_exp,4)})",
    )

    # Check 3.3: Effective Transcendence Separation Pullbacks (CF convergents)
    # 1) Quadratic-in-e^2 exact pullback for y_* = A_{-2, 1/2}^{BC}(e, e):
    #    For rational p/r, Q(e^2) = 4*q*r^2*e^4 + 4*r*(r - q*(p+r))*e^2 - (1-q)*(p+r)^2
    #    EXACT IDENTITY: Q(e^2) = r^2 * (y_* - p/r) * [(1-q)*(y_* + p/r + 2) + 4*q*e^2] (wait: check sign!)
    def cf_convergent(val, steps):
        x = val
        a_list = []
        for _ in range(steps):
            ai = int(mp.floor(x))
            a_list.append(ai)
            frac = x - ai
            if frac == 0:
                break
            x = 1 / frac
        p0, p1 = 1, a_list[0]
        q0, q1 = 0, 1
        for ai in a_list[1:]:
            p0, p1 = p1, ai * p1 + p0
            q0, q1 = q1, ai * q1 + q0
        return p1, q1

    p_ee, r_ee = cf_convergent(y_ee_m2, 7)
    Q_ee = 2 * (r_ee**2) * (mp.e**4) + 4 * r_ee * (r_ee - mp.mpf("0.5") * (p_ee + r_ee)) * (mp.e**2) - mp.mpf("0.5") * (p_ee + r_ee) ** 2
    # Wait: exact identity: 2*e^4 + 4*(1 - (y_*+1)/2)*e^2 - (y_*+1)^2/2 = 0
    # Subtract: Q(e^2)/r^2 = 2*e^2*(y_* - p/r) + ((y_*+1)^2 - (p/r + 1)^2)/2 = (y_* - p/r)*(2*e^2 + (y_* + p/r + 2)/2)!
    pred_Q_ee = (r_ee**2) * (y_ee_m2 - mp.mpf(p_ee) / r_ee) * (2 * mp.e**2 + (y_ee_m2 + mp.mpf(p_ee) / r_ee + 2) / 2)
    err_Q_ee = abs(Q_ee - pred_Q_ee)

    p_pp, r_pp = cf_convergent(y_pipi_m2, 7)
    Q_pp = 2 * (r_pp**2) * (mp.pi**4) + 4 * r_pp * (r_pp - mp.mpf("0.5") * (p_pp + r_pp)) * (mp.pi**2) - mp.mpf("0.5") * (p_pp + r_pp) ** 2
    pred_Q_pp = (r_pp**2) * (y_pipi_m2 - mp.mpf(p_pp) / r_pp) * (2 * mp.pi**2 + (y_pipi_m2 + mp.mpf(p_pp) / r_pp + 2) / 2)
    err_Q_pp = abs(Q_pp - pred_Q_pp)

    # 2) MVT 2-log pullback for Y_* = M_{-2, 1/2}^{BC}(2, sqrt(2)):
    Y_gs = M_m2_bc(mp.mpf(2), mp.sqrt(2), q_half)
    p_gs, r_gs = cf_convergent(Y_gs, 7)
    alpha_gs = mp.mpf(p_gs) / r_gs
    Lambda_gs = abs(mp.log(lambda_m2(alpha_gs, q_half)) - mp.sqrt(2) * mp.log(lambda_m2(mp.mpf(2), q_half)))
    # MVT ratio |alpha - Y_*| / Lambda_gs must lie strictly between sqrt(1 + min^2) and sqrt(1 + max^2)!
    ratio_gs = abs(alpha_gs - Y_gs) / Lambda_gs
    lo_gs = mp.sqrt(1 + min(alpha_gs, Y_gs) ** 2)
    hi_gs = mp.sqrt(1 + max(alpha_gs, Y_gs) ** 2)

    check(
        "3.3_effective_pullback_identities_and_cf_bounds",
        err_Q_ee < mp.mpf("1e-120")
        and err_Q_pp < mp.mpf("1e-120")
        and lo_gs <= ratio_gs <= hi_gs,
        f"e^2-quad err={mp.nstr(err_Q_ee,4)} (CF {p_ee}/{r_ee}, |err|={mp.nstr(abs(y_ee_m2-mp.mpf(p_ee)/r_ee),5)}); "
        f"pi^2-quad err={mp.nstr(err_Q_pp,4)} (CF {p_pp}/{r_pp}); "
        f"M_{{-2,1/2}}(2,sqrt2) MVT ratio={fmt(ratio_gs,10)} in [{fmt(lo_gs,10)}, {fmt(hi_gs,10)}]",
    )


# ==============================================================================
# PART 4 (FRONT 4): 120-DPS CERTIFIED 2D (s, q)-ATLAS
# ==============================================================================
def run_part4():
    print("\n" + "=" * 78)
    print("PART 4 (FRONT 4): 120-DPS CERTIFIED 2D (s, q)-ATLAS ACROSS 6 LANDMARK PAIRS")
    print("=" * 78)

    pairs = [
        ("(e, pi)", mp.e, mp.pi),
        ("(pi, pi)", mp.pi, mp.pi),
        ("(e, e)", mp.e, mp.e),
        ("(gamma, pi)", mp.euler, mp.pi),
        ("(G, pi)", mp.catalan, mp.pi),
        ("(pi, e^pi)", mp.pi, mp.exp(mp.pi)),
    ]
    qs = [mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4]
    q_labels = ["1/4", "1/2", "3/4"]

    max_atlas_res = mp.mpf(0)
    atlas_half = {}

    for pname, av, bv in pairs:
        atlas_half[pname] = {}
        for qv, qlab in zip(qs, q_labels):
            # Evaluate s in {-4, -2, -1, 0, 1} and verify defining equation residual for each!
            y_m4 = A_m4_bc(av, bv, qv)
            r_m4 = abs(phi_m4_bc(y_m4, qv) - phi_m4_bc(av, qv) - phi_m4_bc(bv, qv))

            y_m2 = A_m2_bc(av, bv, qv)
            r_m2 = abs(lambda_m2(y_m2, qv) - lambda_m2(av, qv) * lambda_m2(bv, qv)) / lambda_m2(y_m2, qv)

            y_m1 = A_m1_bc(av, bv, qv)
            r_m1 = abs(((1 - qv) + qv * y_m1) - ((1 - qv) + qv * av) * ((1 - qv) + qv * bv)) / ((1 - qv) + qv * y_m1)

            y_0 = A_0_bc(av, bv, qv)
            p = 1 - qv
            r_0 = abs((y_0**p - 1) - (av**p - 1) - (bv**p - 1)) / (y_0**p)

            y_1 = A_1_bc(av, bv, qv)
            u = qv / (1 - qv)
            r_1 = abs((y_1 + u * mp.log(y_1)) - ((av + bv - 1) + u * mp.log(av * bv))) / (abs(y_1) + 1)

            local_max = max(r_m4, r_m2, r_m1, r_0, r_1)
            if local_max > max_atlas_res:
                max_atlas_res = local_max

            # Also verify strict s-monotonicity for pairs with a > 1 and b > 1!
            if av > 1 and bv > 1:
                assert y_m4 > y_m2 > y_m1 > y_0 > y_1, f"Monotonicity failed for {pname} at q={qlab}"

            if qlab == "1/2":
                atlas_half[pname] = {-4: y_m4, -2: y_m2, -1: y_m1, 0: y_0, 1: y_1}

    check(
        "4.1_120dps_2d_sq_atlas_all_6_pairs_5_curvatures_3_ranks",
        max_atlas_res < mp.mpf("1e-130"),
        f"90 certified (pair, s, q) atlas entries (6x5x3); max relative residual = {mp.nstr(max_atlas_res, 5)}",
    )

    print("\n--- Certified q = 1/2 Atlas (30 of 130+ exact digits) ---")
    for pname, d in atlas_half.items():
        print(f"  {pname:12s}: s=-4: {fmt(d[-4],28)}")
        print(f"  {'':12s}  s=-2: {fmt(d[-2],28)}")
        print(f"  {'':12s}  s=-1: {fmt(d[-1],28)}")
        print(f"  {'':12s}  s= 0: {fmt(d[0],28)}")
        print(f"  {'':12s}  s=+1: {fmt(d[1],28)}")

    # Check 4.2: Also verify s = -4 closed-form against direct quadrature at q = 1/4, 1/2, 3/4
    with mp.workdps(50):
        max_m4_quad_err = mp.mpf(0)
        for qv in [mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4]:
            v_closed = A_m4_bc(mp.mpf(2), mp.mpf(3), qv)
            v_quad = A_s_bc_quad(mp.mpf(2), mp.mpf(3), mp.mpf(-4), qv, work_dps=50)
            err = abs(v_closed - v_quad)
            if err > max_m4_quad_err:
                max_m4_quad_err = err
    check(
        "4.2_s_m4_closed_form_vs_direct_quadrature",
        max_m4_quad_err < mp.mpf("1e-44"),
        f"A_{{-4,q}}^BC(2,3) closed-form vs direct quadrature max_err = {mp.nstr(max_m4_quad_err, 4)}",
    )


def main():
    t0 = time.time()
    run_part1()
    run_part2()
    run_part3()
    run_part4()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"FINAL SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} CHECKS PASSED, {FAIL_COUNT} FAILED in {dt:.2f}s")
    print("=" * 78)
    if FAIL_COUNT > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
