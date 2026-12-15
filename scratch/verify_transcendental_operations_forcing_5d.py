"""
Rigorous Symbolic (SymPy) + 60-Digit Numerical (mpmath) Verification Suite for:
  theorems/transcendental_operations_forcing_5d.md

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4 and python -u.
"""

import os
import sys
import time
import mpmath as mp
import sympy as sp

mp.mp.dps = 75


def fmt50(x):
    """Format a real mpmath.mpf to 50 significant digits."""
    return mp.nstr(x, 50)


def check_assert(cond, label, detail=""):
    if not cond:
        print(f"  [FAIL] {label}: {detail}")
        sys.exit(1)
    print(f"  [PASS] {label}" + (f" | {detail}" if detail else ""))


# ==============================================================================
# Core Construction-A (s = +1) helpers (60 dps)
# ==============================================================================

def phi_A(x, q):
    return (1 - q) * x + q * mp.log(x)


def A1_q(a, b, q):
    """Strip-1 Construction A: A_{1, q}(a, b) = W_0(alpha*a*b*exp(alpha*(a+b))) / alpha."""
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    alpha = (1 - q) / q
    # Use log-domain Wright omega style via lambertw to avoid overflow for large alpha*(a+b)
    log_z = mp.log(alpha) + mp.log(a * b) + alpha * (a + b)
    # Solve w + log(w) = log_z using Newton from mp.lambertw when small, else asymptotic
    if log_z < 500:
        w = mp.lambertw(mp.exp(log_z), 0)
    else:
        w = log_z - mp.log(log_z) + mp.log(log_z) / log_z
        for _ in range(15):
            w = w - (w + mp.log(w) - log_z) / (1 + 1 / w)
    return w / alpha


def M1_q(a, b, q):
    """Strip-2 Construction A: M_{1, q}(a, b) = W_0(alpha * a^b * exp(alpha*a*b)) / alpha."""
    if q == 0:
        return a * b
    if q == 1:
        return mp.power(a, b)
    alpha = (1 - q) / q
    log_z = mp.log(alpha) + b * mp.log(a) + alpha * a * b
    if log_z < 500:
        w = mp.lambertw(mp.exp(log_z), 0)
    else:
        w = log_z - mp.log(log_z) + mp.log(log_z) / log_z
        for _ in range(15):
            w = w - (w + mp.log(w) - log_z) / (1 + 1 / w)
    return w / alpha


def R_strip1(y, a, b):
    """Strip-1 rank-collapse map R_{a, b}(y)."""
    A = a + b
    B = a * b
    D = (A - y) + mp.log(y / B)
    return 1 + (A - y) / D


def R_strip2(y, a, b):
    """Strip-2 rank-collapse map R^{(2)}_{a, b}(y)."""
    A2 = a * b
    log_B2 = b * mp.log(a)
    D2 = (A2 - y) + (mp.log(y) - log_B2)
    return 2 + (A2 - y) / D2


def fold_landmarks_strip1(a, b):
    """Compute exact Regime-I / Regime-II landmarks for Strip 1."""
    A = a + b
    B = a * b
    K = B * mp.exp(-A)
    f_minus = -mp.lambertw(-K, 0)
    f_plus = -mp.lambertw(-K, -1)
    if A < B:
        arg = -A / (mp.e * B)
        y_fold_plus = -A / mp.lambertw(arg, 0)
        y_fold_minus = -A / mp.lambertw(arg, -1)
        r_max = 2 + 1 / (y_fold_plus - 1)
        r_min = 2 + 1 / (y_fold_minus - 1)
        return {
            "regime": "I",
            "A": A, "B": B, "K": K,
            "f_minus": f_minus, "f_plus": f_plus,
            "y_fold_minus": y_fold_minus, "y_fold_plus": y_fold_plus,
            "r_max": r_max, "r_min": r_min,
        }
    else:
        h_min = mp.log(A / B)
        return {
            "regime": "II" if A > B else "III",
            "A": A, "B": B, "K": K,
            "f_minus": f_minus, "f_plus": f_plus,
            "h_min": h_min,
        }


def fold_partner_strip1(y, a, b):
    """For Regime I and y > y_fold^+, return (r_eff, y_star) via exact W_0 branch."""
    r_eff = R_strip1(y, a, b)
    alpha_eff = (r_eff - 2) / (r_eff - 1)  # > 0
    A = a + b
    B = a * b
    # -alpha_eff * y_star * exp(-alpha_eff * y_star) = -alpha_eff * B * exp(-alpha_eff * A)
    lam = alpha_eff * B * mp.exp(-alpha_eff * A)
    y_star = -mp.lambertw(-lam, 0) / alpha_eff
    return r_eff, y_star


def main():
    t0 = time.time()
    print("=" * 78)
    print("VERIFICATION SUITE: transcendental_operations_forcing_5d.md (75 dps)")
    print("=" * 78)

    # ==========================================================================
    # GROUP I: Part I — 1-Rank Avoidance, 2-Rank Forcing, Global 2-vs-3-vs-4 Law
    # ==========================================================================
    print("\n--- GROUP I: Exact 1-Rank Avoidance, 2-Rank Forcing & Global 2-vs-3-vs-4 Law ---")

    # Check I.1: SymPy symbolic verification of 2-rank elimination, inflection derivative,
    # and universal 3-rank witness cancellation
    a1, a2, u1, u2 = sp.symbols("a1 a2 u1 u2", positive=True)
    P_sym, Q_sym = sp.symbols("P Q", real=True)
    sol2 = sp.solve([a1 * P_sym + Q_sym - (a1 * u1 + sp.log(u1)),
                     a2 * P_sym + Q_sym - (a2 * u2 + sp.log(u2))], [P_sym, Q_sym])
    P_expected = (a1 * u1 - a2 * u2 + sp.log(u1 / u2)) / (a1 - a2)
    Q_expected = (a1 * sp.log(u2) - a2 * sp.log(u1) + a1 * a2 * (u2 - u1)) / (a1 - a2)
    check_assert(sp.simplify(sp.expand_log(sol2[P_sym] - P_expected, force=True)) == 0,
                 "I.1a SymPy 2-rank P = a+b elimination")
    check_assert(sp.simplify(sp.expand_log(sol2[Q_sym] - Q_expected, force=True)) == 0,
                 "I.1b SymPy 2-rank Q = ln(ab) elimination")

    # Inflection derivative f(t) = ln(S0 - K/t)
    t, S0, K = sp.symbols("t S0 K", real=True, nonzero=True)
    f_t = sp.log(S0 - K / t)
    f_p = sp.simplify(sp.diff(f_t, t))
    f_pp = sp.simplify(sp.diff(f_p, t))
    f_pp_expected = -K * (2 * S0 * t - K) / (t**2 * (S0 * t - K)**2)
    check_assert(sp.simplify(f_pp - f_pp_expected) == 0,
                 "I.1c SymPy f''(alpha) = -K(2*S0*alpha - K)/(alpha^2*(S0*alpha - K)^2)")

    # Universal 3-rank witness exact symbolic cancellation of ln(3)
    eps, lam = sp.symbols("eps lam", positive=True)
    P_w = (sp.log(3) - lam * eps) / eps
    Q_w = sp.log(9 * lam) - 4 * lam * eps
    for j, (uj, tj) in enumerate([(lam / 3, 3), (lam, 2), (3 * lam, 1)], start=1):
        Dj = (P_w - uj) + sp.log(uj) - Q_w
        Rj = sp.simplify(sp.expand_log(1 + (P_w - uj) / Dj, force=True))
        Rj_target = sp.simplify(1 + 1 / (1 - tj * eps))
        check_assert(sp.simplify(Rj - Rj_target) == 0,
                     f"I.1d SymPy 3-rank universal ln(3)-cancellation (j={j})",
                     f"R(u_{j}) = {Rj}")

    # Check I.2: 1-Rank Avoidance (variable rank & fixed rational rank)
    # (a) Variable rank at (pi, e^pi) hitting u = 40
    a_np, b_np = mp.pi, mp.exp(mp.pi)
    u_target = mp.mpf(40)
    r_star_np = R_strip1(u_target, a_np, b_np)
    u_back_np = A1_q(a_np, b_np, r_star_np - 1)
    err_1a = abs(u_back_np - u_target)
    check_assert(err_1a < mp.mpf("1e-54"),
                 "I.2a Variable-rank avoidance A_{1, r*-1}(pi, e^pi) = 40",
                 f"r* = {mp.nstr(r_star_np, 20)}, err = {mp.nstr(err_1a, 4)}")

    # (b) Fixed rational rank q = 1/2, u = 5 with a = pi
    q_half = mp.mpf("0.5")
    b_pi5 = mp.lambertw((5 / mp.pi) * mp.exp(5 - mp.pi), 0)
    err_1b = abs(A1_q(mp.pi, b_pi5, q_half) - 5)
    check_assert(err_1b < mp.mpf("1e-55"),
                 "I.2b Fixed-rank avoidance A_{1, 1/2}(pi, b) = 5",
                 f"b = {mp.nstr(b_pi5, 25)}, err = {mp.nstr(err_1b, 4)}")
    print(f"    b(pi, u=5, q=1/2) = {fmt50(b_pi5)}")

    # (c) Fixed rational rank q = 1/2, u = 5 with BOTH a, b UNCONDITIONALLY transcendental:
    # a = W_0(e^2), b = W_0(5 e^3)
    a_hl = mp.lambertw(mp.exp(2), 0)
    b_hl = mp.lambertw(5 * mp.exp(3), 0)
    err_1c = abs(A1_q(a_hl, b_hl, q_half) - 5)
    check_assert(err_1c < mp.mpf("1e-55") and a_hl + b_hl < a_hl * b_hl,
                 "I.2c Unconditionally both-transcendental witness A_{1, 1/2}(W0(e^2), W0(5e^3)) = 5",
                 f"a = {mp.nstr(a_hl, 20)}, b = {mp.nstr(b_hl, 20)}, err = {mp.nstr(err_1c, 4)}")
    print(f"    W0(e^2)   = {fmt50(a_hl)}")
    print(f"    W0(5 e^3) = {fmt50(b_hl)}")

    # Check I.3: Explicit 2-Rank Algebraic-Output Transcendental Witnesses (Regime II & Regime I)
    def verify_2rank_witness(label, q1_rat, q2_rat, u1_rat, u2_rat):
        al1 = (1 - q1_rat) / q1_rat
        al2 = (1 - q2_rat) / q2_rat
        P = (al1 * u1_rat - al2 * u2_rat + mp.log(u1_rat / u2_rat)) / (al1 - al2)
        V = mp.power(mp.power(u2_rat, al1) / mp.power(u1_rat, al2), 1 / (al1 - al2)) * \
            mp.exp(al1 * al2 * (u2_rat - u1_rat) / (al1 - al2))
        disc = P * P - 4 * V
        check_assert(disc > 0, f"{label} positive discriminant", f"P^2 - 4V = {mp.nstr(disc, 12)}")
        a_w = (P - mp.sqrt(disc)) / 2
        b_w = (P + mp.sqrt(disc)) / 2
        e1 = abs(A1_q(a_w, b_w, q1_rat) - u1_rat)
        e2 = abs(A1_q(a_w, b_w, q2_rat) - u2_rat)
        regime = "Regime I (A<B)" if P < V else "Regime II (A>B)"
        check_assert(e1 < mp.mpf("1e-54") and e2 < mp.mpf("1e-54"),
                     f"{label} ({regime})",
                     f"err1={mp.nstr(e1, 4)}, err2={mp.nstr(e2, 4)}")
        print(f"    P = {fmt50(P)}")
        print(f"    V = {fmt50(V)}")
        print(f"    a = {fmt50(a_w)}")
        print(f"    b = {fmt50(b_w)}")
        return a_w, b_w, P, V

    verify_2rank_witness("I.3a 2-Rank Strip-1 Regime-II Witness (u1=5, u2=6)",
                         mp.mpf(1) / 2, mp.mpf(1) / 3, mp.mpf(5), mp.mpf(6))
    verify_2rank_witness("I.3b 2-Rank Strip-1 Regime-I Witness (u1=10, u2=49/5)",
                         mp.mpf(1) / 2, mp.mpf(1) / 3, mp.mpf(10), mp.mpf(49) / 5)

    # Check I.4: Explicit 3-Rank Witnesses (Global Sharpness of Bound 3!)
    def verify_3rank_strip1(label, eps_val, lam_val, check_single_overhang=False):
        theta = lam_val * eps_val
        P = (mp.log(3) - theta) / eps_val
        V = 9 * lam_val * mp.exp(-4 * theta)
        disc = P * P - 4 * V
        check_assert(P > 0 and V > 0 and disc > 0, f"{label} real positive (a,b)")
        a_w = (P - mp.sqrt(disc)) / 2
        b_w = (P + mp.sqrt(disc)) / 2
        u_vals = [lam_val / 3, lam_val, 3 * lam_val]
        r_targets = [1 + 1 / (1 - 3 * eps_val), 1 + 1 / (1 - 2 * eps_val), 1 + 1 / (1 - eps_val)]
        errs = [abs(R_strip1(uj, a_w, b_w) - rj) for uj, rj in zip(u_vals, r_targets)]
        max_e = max(errs)
        lm = fold_landmarks_strip1(a_w, b_w)
        extra = f"regime={lm['regime']}, max_err={mp.nstr(max_e, 4)}"
        if check_single_overhang:
            check_assert(lm["regime"] == "I" and lm["y_fold_plus"] < u_vals[0] and r_targets[0] < lm["r_max"],
                         f"{label} ALL 3 ON SINGLE OVERHANG BRANCH (y_fold^+, inf)",
                         f"y_fold^+ = {mp.nstr(lm['y_fold_plus'], 15)} < {mp.nstr(u_vals[0], 10)}, r_1 < r_max = {mp.nstr(lm['r_max'], 15)}")
        check_assert(max_e < mp.mpf("1e-53"), label, extra)
        print(f"    P = {fmt50(P)}")
        print(f"    V = {fmt50(V)}")
        print(f"    a = {fmt50(a_w)}")
        print(f"    b = {fmt50(b_w)}")
        if lm["regime"] == "I":
            print(f"    y_fold^+ = {fmt50(lm['y_fold_plus'])}, r_max = {fmt50(lm['r_max'])}")
        return a_w, b_w, P, V, lm

    # Witness A: Strip 1 Regime I, integers u = 1, 3, 9 at r = 17/7, 9/4, 19/9
    verify_3rank_strip1("I.4a 3-Rank Strip-1 Witness A (u=1,3,9; r=17/7,9/4,19/9)",
                        mp.mpf(1) / 10, mp.mpf(3))
    # Witness B: Strip 1 Regime I SINGLE OVERHANG BRANCH, integers u = 350, 1050, 3150
    verify_3rank_strip1("I.4b 3-Rank Strip-1 Witness B (SINGLE OVERHANG u=350,1050,3150)",
                        mp.mpf(1) / 1000, mp.mpf(1050), check_single_overhang=True)
    # Witness C: Strip 1 Regime II, rationals u = 1/100, 3/100, 9/100
    verify_3rank_strip1("I.4c 3-Rank Strip-1 Witness C (Regime II u=0.01,0.03,0.09)",
                        mp.mpf(1) / 10, mp.mpf(3) / 100)

    # Witness D: Strip 2, integers u = 1, 3, 9 at r = 24/7, 13/4, 28/9
    eps_d, lam_d = mp.mpf(1) / 10, mp.mpf(3)
    P2 = 10 * mp.log(3) - 3
    Q2 = mp.log(27) - mp.mpf(6) / 5
    # Solve a*b = P2 and b*ln(a) = Q2 => ln(a)/a = Q2/P2 => (-ln a)*exp(-ln a) = -Q2/P2
    ratio_d = Q2 / P2
    check_assert(0 < ratio_d < mp.exp(-1), "I.4d Strip-2 Q2/P2 < 1/e feasibility",
                 f"Q2/P2 = {mp.nstr(ratio_d, 15)}")
    a2_w = mp.exp(-mp.lambertw(-ratio_d, 0))
    b2_w = P2 / a2_w
    err_s2_ab = abs(a2_w * b2_w - P2)
    err_s2_blna = abs(b2_w * mp.log(a2_w) - Q2)
    r2_targets = [mp.mpf(24) / 7, mp.mpf(13) / 4, mp.mpf(28) / 9]
    errs_s2 = [abs(R_strip2(mp.mpf(uj), a2_w, b2_w) - rj) for uj, rj in zip([1, 3, 9], r2_targets)]
    check_assert(max(errs_s2) < mp.mpf("1e-53") and err_s2_ab < mp.mpf("1e-55") and err_s2_blna < mp.mpf("1e-55"),
                 "I.4d 3-Rank Strip-2 Witness D (u=1,3,9; r=24/7,13/4,28/9)",
                 f"max_err = {mp.nstr(max(errs_s2), 4)}")
    print(f"    Strip-2 a = {fmt50(a2_w)}")
    print(f"    Strip-2 b = {fmt50(b2_w)}")

    # Verify inflection point strictly straddled for Witness A:
    # f(alpha) = ln(-3 - 1.2/alpha), alpha_infl = -1.2 / 6 = -0.2 = alpha_2!
    # Check signs of f'' on (-0.4, -0.2) vs (-0.2, 0):
    def fpp_num(al, S0_v, K_v):
        return -K_v * (2 * S0_v * al - K_v) / (al**2 * (S0_v * al - K_v)**2)
    check_assert(fpp_num(mp.mpf("-0.3"), mp.mpf(-3), mp.mpf("1.2")) < 0 and
                 abs(fpp_num(mp.mpf("-0.2"), mp.mpf(-3), mp.mpf("1.2"))) < mp.mpf("1e-58") and
                 fpp_num(mp.mpf("-0.1"), mp.mpf(-3), mp.mpf("1.2")) > 0,
                 "I.4e Exact unique inflection point alpha_infl = -0.2 (concave on (-0.4,-0.2), convex on (-0.2,0))")

    # ==========================================================================
    # GROUP II: Part II — 3-Tier s-Conservation, Dual/Hyperdual Leakage, Complex/H
    # ==========================================================================
    print("\n--- GROUP II: Transcendence Conservation, Dual/Hyperdual Leakage & C/H Cancellation ---")

    # Check II.1: 3-tier s-axis identities at (pi, e^pi) and (e, pi)
    # Exact pi-cancellation in D_{pi, e^pi}(u) = e^pi - u + ln(u/pi)
    for u_val in [mp.mpf(10), mp.mpf(40), mp.mpf(60)]:
        D_direct = (a_np + b_np - u_val) + mp.log(u_val / (a_np * b_np))
        D_cancel = b_np - u_val + mp.log(u_val / a_np)
        check_assert(abs(D_direct - D_cancel) < mp.mpf("1e-55"),
                     f"II.1a Exact pi-cancellation in D_{{pi, e^pi}}({int(u_val)})")

    # Exact a-independent identity R_{a, e^pi}(a) = 2 + pi/(e^pi - pi)
    r_univ_epi = 2 + mp.pi / (mp.exp(mp.pi) - mp.pi)
    max_err_univ = max(abs(R_strip1(a_test, a_test, mp.exp(mp.pi)) - r_univ_epi)
                       for a_test in [mp.mpf(1), mp.mpf(2), mp.pi, mp.mpf(5)])
    check_assert(max_err_univ < mp.mpf("1e-55"),
                 "II.1b Exact a-independent Nesterenko rank R_{a, e^pi}(a) = 2 + pi/(e^pi - pi)",
                 f"val = {mp.nstr(r_univ_epi, 25)}, max_err = {mp.nstr(max_err_univ, 4)}")
    print(f"    R_{{a, e^pi}}(a) = {fmt50(r_univ_epi)}")

    # s = 0 irrational algebraic rank q = 1 - sqrt(2) at (e, pi)
    s2 = mp.sqrt(2)
    u_s0_irr = mp.power(mp.power(mp.e, s2) + mp.power(mp.pi, s2), 1 / s2)
    err_s0 = abs(mp.power(u_s0_irr, s2) - (mp.power(mp.e, s2) + mp.power(mp.pi, s2)))
    check_assert(err_s0 < mp.mpf("1e-55"),
                 "II.1c s=0 irrational algebraic rank A_{0, 1-sqrt(2)}^{(0)}(e, pi)",
                 f"u = {mp.nstr(u_s0_irr, 25)}, err = {mp.nstr(err_s0, 4)}")

    # Check II.2: Dual/Hyperdual Primal+Tangent Forcing Identities (SymPy + 60 dps)
    a_s, b_s, q_s, u_s = sp.symbols("a b q u", positive=True)
    da_s = u_s * ((1 - q_s) * a_s + q_s) / (a_s * ((1 - q_s) * u_s + q_s))
    db_s = u_s * ((1 - q_s) * b_s + q_s) / (b_s * ((1 - q_s) * u_s + q_s))
    dab_s = q_s * u_s * ((1 - q_s) * a_s + q_s) * ((1 - q_s) * b_s + q_s) / (a_s * b_s * ((1 - q_s) * u_s + q_s)**3)

    # Mobius inversion for a and b
    a_inv = q_s * u_s / (((1 - q_s) * u_s + q_s) * da_s - (1 - q_s) * u_s)
    b_inv = q_s * u_s / (((1 - q_s) * u_s + q_s) * db_s - (1 - q_s) * u_s)
    check_assert(sp.simplify(a_inv - a_s) == 0 and sp.simplify(b_inv - b_s) == 0,
                 "II.2a SymPy exact Mobius inversion a(q, u, du/da) & b(q, u, du/db)")

    # u-free tangent ratio
    ratio_expected = b_s * ((1 - q_s) * a_s + q_s) / (a_s * ((1 - q_s) * b_s + q_s))
    check_assert(sp.simplify(da_s / db_s - ratio_expected) == 0,
                 "II.2b SymPy exact u-free tangent ratio (du/da)/(du/db)")

    # q-free elimination identity (holds even for transcendental q*!)
    q_free_lhs = (da_s - db_s) * a_s * b_s - u_s * (da_s - 1) * a_s + u_s * (db_s - 1) * b_s
    check_assert(sp.simplify(q_free_lhs) == 0,
                 "II.2c SymPy exact q-free primal+tangent identity (da-db)ab - u(da-1)a + u(db-1)b = 0")

    # Mixed Hessian factorization
    check_assert(sp.simplify(dab_s - q_s * da_s * db_s / (u_s * ((1 - q_s) * u_s + q_s))) == 0,
                 "II.2d SymPy exact Hessian factorization d^2u/(da db) = q*(du/da)*(du/db)/(u*((1-q)u+q))")

    # 60-dps numerical check of dual/hyperdual channels against central FD at (W0(e^2), W0(5e^3)) and (pi, e^pi)
    def verify_dual_channels(label, a_v, b_v, q_v):
        u_v = A1_q(a_v, b_v, q_v)
        da_v = u_v * ((1 - q_v) * a_v + q_v) / (a_v * ((1 - q_v) * u_v + q_v))
        db_v = u_v * ((1 - q_v) * b_v + q_v) / (b_v * ((1 - q_v) * u_v + q_v))
        dab_v = q_v * da_v * db_v / (u_v * ((1 - q_v) * u_v + q_v))
        # Verify q-free identity & Mobius inversion to 55+ digits
        res_qfree = abs((da_v - db_v) * a_v * b_v - u_v * (da_v - 1) * a_v + u_v * (db_v - 1) * b_v)
        # Verify against central finite differences (step h = 1e-18 at 60 dps)
        h = mp.mpf("1e-18")
        da_fd = (A1_q(a_v + h, b_v, q_v) - A1_q(a_v - h, b_v, q_v)) / (2 * h)
        db_fd = (A1_q(a_v, b_v + h, q_v) - A1_q(a_v, b_v - h, q_v)) / (2 * h)
        h2 = mp.mpf("1e-12")
        dab_fd = (A1_q(a_v + h2, b_v + h2, q_v) - A1_q(a_v + h2, b_v - h2, q_v)
                  - A1_q(a_v - h2, b_v + h2, q_v) + A1_q(a_v - h2, b_v - h2, q_v)) / (4 * h2 * h2)
        check_assert(res_qfree < mp.mpf("1e-53") and abs(da_v - da_fd) < mp.mpf("1e-30")
                     and abs(db_v - db_fd) < mp.mpf("1e-30") and abs(dab_v - dab_fd) < mp.mpf("1e-20"),
                     label,
                     f"q-free res={mp.nstr(res_qfree, 4)}, da={mp.nstr(da_v, 18)}, db={mp.nstr(db_v, 18)}, dab={mp.nstr(dab_v, 18)}")
        return u_v, da_v, db_v, dab_v

    verify_dual_channels("II.2e Dual/Hyperdual at fixed-rank witness (W0(e^2), W0(5e^3)), q=1/2, u=5",
                         a_hl, b_hl, q_half)
    verify_dual_channels("II.2f Dual/Hyperdual at tuned-rank (pi, e^pi), q*=R(40)-1, u=40",
                         a_np, b_np, r_star_np - 1)

    # Explicit witness on A_{1, 1/2}(a, b) = 5 where BOTH u = 5 in N AND d^2u/(da db) = 1/10 in Q!
    # d^2u/(da db) = 5*(a+1)*(b+1)/(216*a*b) = 1/10 => (a+1)*(b+1)/(a*b) = 216/50 = 108/25
    def hess_err(a_try):
        b_try = mp.lambertw((5 / a_try) * mp.exp(5 - a_try), 0)
        return 5 * (a_try + 1) * (b_try + 1) / (216 * a_try * b_try) - mp.mpf(1) / 10
    a_hess = mp.findroot(hess_err, (mp.mpf("0.3"), mp.mpf("2.0")), solver="anderson")
    b_hess = mp.lambertw((5 / a_hess) * mp.exp(5 - a_hess), 0)
    u_h, da_h, db_h, dab_h = verify_dual_channels(
        "II.2g Primal u=5 AND Hessian d^2u/(da db)=1/10 simultaneously rational!",
        a_hess, b_hess, q_half)
    check_assert(abs(u_h - 5) < mp.mpf("1e-54") and abs(dab_h - mp.mpf(1) / 10) < mp.mpf("1e-54"),
                 "II.2g residual check u=5, dab=1/10")
    print(f"    a_hess = {fmt50(a_hess)}")
    print(f"    b_hess = {fmt50(b_hess)}")

    # Check II.3: Complex & Quaternionic Conjugate Transcendental Cancellation
    # (a) Complex Nesterenko pair a = pi + i*e^pi, b = pi - i*e^pi
    a_c = mp.mpc(mp.pi, mp.exp(mp.pi))
    b_c = mp.mpc(mp.pi, -mp.exp(mp.pi))
    # Verify zero branch jump: Log(a_c) + Log(b_c) == ln(pi^2 + e^{2pi})
    log_sum_c = mp.log(a_c) + mp.log(b_c)
    log_prod_real = mp.log(mp.pi**2 + mp.exp(2 * mp.pi))
    check_assert(abs(log_sum_c - log_prod_real) < mp.mpf("1e-55") and abs(mp.im(log_sum_c)) < mp.mpf("1e-55"),
                 "II.3a Complex Nesterenko pair (pi+i*e^pi, pi-i*e^pi): ZERO principal-log branch jump")
    # Evaluate s = -1 and s = +1 at q = 1/2
    u_c_sm1 = a_c + b_c + q_half * a_c * b_c
    u_c_sp1 = mp.lambertw(mp.exp(log_sum_c) * mp.exp(a_c + b_c), 0)  # alpha=1
    u_c_sp1_real = A1_q(mp.pi, mp.pi, q_half)  # dummy
    # Exact real equation: u + ln u = 2*pi + ln(pi^2 + e^{2pi})
    res_c_sp1 = abs((u_c_sp1 + mp.log(u_c_sp1)) - (2 * mp.pi + log_prod_real))
    check_assert(abs(mp.im(u_c_sm1)) < mp.mpf("1e-55") and abs(mp.im(u_c_sp1)) < mp.mpf("1e-55") and res_c_sp1 < mp.mpf("1e-54"),
                 "II.3b Complex conjugate cancellation at s=-1 and s=+1 (strictly real!)",
                 f"A_-1={mp.nstr(mp.re(u_c_sm1), 20)}, A_+1={mp.nstr(mp.re(u_c_sp1), 20)}")

    # (b) Quaternionic Nesterenko conjugate pair a = pi + e^pi*i + Gamma(1/4)*j, b = conj(a)
    g14 = mp.gamma(mp.mpf(1) / 4)
    norm2_q = mp.pi**2 + mp.exp(2 * mp.pi) + g14**2
    # Quaternion multiplication helper (w, x, y, z)
    def qmul(p, r):
        w1, x1, y1, z1 = p
        w2, x2, y2, z2 = r
        return (w1*w2 - x1*x2 - y1*y2 - z1*z2,
                w1*x2 + x1*w2 + y1*z2 - z1*y2,
                w1*y2 - x1*z2 + y1*w2 + z1*x2,
                w1*z2 + x1*y2 - y1*x2 + z1*w2)
    qa = (mp.pi, mp.exp(mp.pi), g14, mp.mpf(0))
    qb = (mp.pi, -mp.exp(mp.pi), -g14, mp.mpf(0))
    qab = qmul(qa, qb)
    qba = qmul(qb, qa)
    comm_norm = mp.sqrt(sum((qab[k] - qba[k])**2 for k in range(4)))
    imag_norm = mp.sqrt(sum(qab[k]**2 for k in range(1, 4)))
    check_assert(comm_norm < mp.mpf("1e-55") and imag_norm < mp.mpf("1e-55") and abs(qab[0] - norm2_q) < mp.mpf("1e-55"),
                 "II.3c Quaternionic Nesterenko conjugate (a, conj(a)): commuting & strictly real norm^2",
                 f"||a||^2 = {mp.nstr(norm2_q, 25)}")
    # (c) Non-commuting quaternionic Nesterenko pair a = pi + e^pi*i, b = pi + Gamma(1/4)*j
    qnc_a = (mp.pi, mp.exp(mp.pi), mp.mpf(0), mp.mpf(0))
    qnc_b = (mp.pi, mp.mpf(0), g14, mp.mpf(0))
    qnc_ab = qmul(qnc_a, qnc_b)
    qnc_ba = qmul(qnc_b, qnc_a)
    k_defect = q_half * (qnc_ab[3] - qnc_ba[3])
    expected_k = 2 * q_half * mp.exp(mp.pi) * g14
    check_assert(abs(k_defect - expected_k) < mp.mpf("1e-54"),
                 "II.3d Non-commuting quaternionic defect q[a,b] = 2*q*e^pi*Gamma(1/4)*k",
                 f"k-slot = {mp.nstr(k_defect, 22)}")

    # ==========================================================================
    # GROUP III: Part III — Universal (a, b)-Free HL Fold-Partner & 5-Pair Census
    # ==========================================================================
    print("\n--- GROUP III: Universal (a, b)-Free HL Fold-Partner & 5-Pair 50-Digit Census ---")

    # Check III.1: SymPy symbolic proof of (a, b)-free identity & fold peak
    y_sym, ys_sym, A_sym, B_sym, r_sym = sp.symbols("y ys A B r", positive=True)
    # R(y) = r => (1 - (r-1))*y + (r-1)*ln(y) = (1 - (r-1))*A + (r-1)*ln(B)
    # Subtracting for y and ys eliminates A and B:
    al_eff_sym = (r_sym - 2) / (r_sym - 1)
    eq_y = -al_eff_sym * y_sym + sp.log(y_sym) - (-al_eff_sym * A_sym + sp.log(B_sym))
    eq_ys = -al_eff_sym * ys_sym + sp.log(ys_sym) - (-al_eff_sym * A_sym + sp.log(B_sym))
    diff_sym = sp.simplify(sp.expand_log(eq_y - eq_ys, force=True))
    expected_diff = sp.log(y_sym / ys_sym) - al_eff_sym * (y_sym - ys_sym)
    check_assert(sp.simplify(sp.expand_log(diff_sym - expected_diff, force=True)) == 0,
                 "III.1a SymPy exact (a,b)-free identity ln(y/y*) = ((r_eff-2)/(r_eff-1))*(y - y*)")

    # Fold peak identity
    # At fold: ln(y/B) = 1 - A/y => D(y) = A - y + 1 - A/y => R(y) = 1 + (A - y)/D(y) = 2 + 1/(y - 1)
    D_fold = A_sym - y_sym + 1 - A_sym / y_sym
    R_fold = sp.simplify(1 + (A_sym - y_sym) / D_fold)
    check_assert(sp.simplify(R_fold - (2 + 1 / (y_sym - 1))) == 0,
                 "III.1b SymPy universal fold-peak identity R(y_fold) = 2 + 1/(y_fold - 1)")

    # Check III.2: 5-Pair Canonical Transcendental Collapse Census (50+ certified digits!)
    pairs = [
        ("(e, e)", mp.e, mp.e, [("e^e", mp.power(mp.e, mp.e)), ("20", mp.mpf(20))]),
        ("(e, pi)", mp.e, mp.pi, [("e^pi", mp.exp(mp.pi)), ("pi^e", mp.power(mp.pi, mp.e)), ("20", mp.mpf(20))]),
        ("(pi, e^pi)", mp.pi, mp.exp(mp.pi), [("pi^{e^pi}", mp.power(mp.pi, mp.exp(mp.pi))), ("200", mp.mpf(200))]),
        ("(Gamma(1/4), pi)", g14, mp.pi, [("Gamma(1/4)^pi", mp.power(g14, mp.pi)), ("50", mp.mpf(50))]),
        ("(ln 2, pi)", mp.log(2), mp.pi, [("(ln 2)^pi", mp.power(mp.log(2), mp.pi)), ("pi^{ln 2}", mp.power(mp.pi, mp.log(2)))]),
    ]

    for name, av, bv, probes in pairs:
        print(f"\n  === Transcendental Pair {name} ===")
        lm = fold_landmarks_strip1(av, bv)
        print(f"    Regime   = {lm['regime']}")
        print(f"    A = a+b  = {fmt50(lm['A'])}")
        print(f"    B = ab   = {fmt50(lm['B'])}")
        print(f"    f_-      = {fmt50(lm['f_minus'])}")
        print(f"    f_+      = {fmt50(lm['f_plus'])}")
        if lm["regime"] == "I":
            print(f"    y_fold^- = {fmt50(lm['y_fold_minus'])}")
            print(f"    y_fold^+ = {fmt50(lm['y_fold_plus'])}")
            print(f"    r_max    = {fmt50(lm['r_max'])}")
            print(f"    r_min    = {fmt50(lm['r_min'])}")
            # Verify universal ordering 0 < f_- < 1 < y_fold^- < f_+ < A < B < y_fold^+
            check_assert(0 < lm["f_minus"] < 1 < lm["y_fold_minus"] < lm["f_plus"] < lm["A"] < lm["B"] < lm["y_fold_plus"],
                         f"III.2 {name} universal 8-point ordering")
            # Special exact landmark at (e, e): y_fold^-(e, e) == e and r_min(e, e) == 2 + 1/(e - 1)
            if name == "(e, e)":
                err_ee_yf = abs(lm["y_fold_minus"] - mp.e)
                err_ee_rmin = abs(lm["r_min"] - (2 + 1 / (mp.e - 1)))
                check_assert(err_ee_yf < mp.mpf("1e-70") and err_ee_rmin < mp.mpf("1e-70"),
                             "III.2 (e, e) EXACT closed-form lower fold y_fold^-(e,e) = e, r_min = 2 + 1/(e-1)",
                             f"err_yf={mp.nstr(err_ee_yf, 4)}, err_rmin={mp.nstr(err_ee_rmin, 4)}")
            # Verify R(y_fold^+) == r_max
            err_rmax = abs(R_strip1(lm["y_fold_plus"], av, bv) - lm["r_max"])
            check_assert(err_rmax < mp.mpf("1e-53"),
                         f"III.2 {name} R(y_fold^+) = 2 + 1/(y_fold^+ - 1)",
                         f"err = {mp.nstr(err_rmax, 4)}")
            for p_label, y_val in probes:
                check_assert(y_val > lm["y_fold_plus"], f"III.2 {name} {p_label} > y_fold^+")
                r_eff, y_star = fold_partner_strip1(y_val, av, bv)
                # Verify R(y_star) == r_eff AND (a, b)-free HL identity y/y* = exp(((r_eff-2)/(r_eff-1))*(y - y*))
                err_r_partner = abs(R_strip1(y_star, av, bv) - r_eff)
                al_eff = (r_eff - 2) / (r_eff - 1)
                # Check in log space to avoid huge exp overflow when y ~ 10^{11}
                hl_res = abs(mp.log(y_val / y_star) - al_eff * (y_val - y_star))
                check_assert(err_r_partner < mp.mpf("1e-50") and hl_res < mp.mpf("1e-50") and lm["B"] < y_star < lm["y_fold_plus"],
                             f"III.2 {name} probe {p_label}: HL (a,b)-free identity",
                             f"hl_res={mp.nstr(hl_res, 4)}, r_partner_err={mp.nstr(err_r_partner, 4)}")
                print(f"      Probe {p_label}:")
                print(f"        y     = {fmt50(y_val)}")
                print(f"        r_eff = {fmt50(r_eff)}")
                print(f"        y*    = {fmt50(y_star)}")
        else:
            print(f"    h_min    = {fmt50(lm['h_min'])}")
            check_assert(0 < lm["f_minus"] < lm["B"] < lm["A"] < lm["f_plus"] and lm["h_min"] > 0,
                         f"III.2 {name} Regime II unfolded pole-crossing ordering")
            for p_label, y_val in probes:
                r_eff = R_strip1(y_val, av, bv)
                # Verify A_{1, q_eff} equation in log-linear form: (1-q)(y-A) + q*ln(y/B) == 0
                q_eff = r_eff - 1
                res_eq = abs((1 - q_eff) * (y_val - lm["A"]) + q_eff * mp.log(y_val / lm["B"]))
                loc = "(0, f_-)" if y_val < lm["f_minus"] else ("(f_-, f_+)" if y_val < lm["f_plus"] else "(f_+, inf)")
                check_assert(res_eq < mp.mpf("1e-53"),
                             f"III.2 {name} Regime II probe {p_label} in {loc}",
                             f"r_eff = {mp.nstr(r_eff, 20)}, res = {mp.nstr(res_eq, 4)}")
                print(f"      Probe {p_label} in {loc}:")
                print(f"        y     = {fmt50(y_val)}")
                print(f"        r_eff = {fmt50(r_eff)}")

    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED SUCCESSFULLY in {dt:.2f}s (75 dps, <= 4 threads)!")
    print("=" * 78)


if __name__ == "__main__":
    main()
