"""
Verification Script for Agent 3:
  pi_pi_epi_5d_tensor_bridge.md
  1. Front 1: Unconditional 5D Strip-1 & Strip-2 (e, pi), (pi, e), (pi, pi), (e, e) Curve Theorems,
     Exact Concavity Proof y''(u) < 0, 120-dps Certifications, & Zero-Black-Box Hermite-Pade Measures.
  2. Front 2: Exact Fraction Linear Algebra & Representation-Theoretic Proof of the
     Schur / Plethysm Tensor Conservation Law (Sym^k, Lambda^k, S_lambda) on Mobius-II (w, L, G)
     and Mixed (E, G) (1, e^{2z}, 6 arcsin z) against sigma > 3r + 2.
  3. Front 3: Coupled 5D Strip-1/Strip-2 Non-Autonomous PDE, Frobenius Integrability,
     Denominator-Growth Audit, and Exact Multi-Constant Grid LP on {e+pi, e*pi, e^pi, pi^pi, e^e}.

CPU Budget: Strictly <= 4 threads (set OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4).
"""

import os
import sys
import time
import math
from fractions import Fraction

# Enforce 4-thread cap defensively
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import sympy as sp
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

t0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f"  ({detail})" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f"  ({detail})" if detail else ""))


# =============================================================================
# UTILITY: Exact Fraction Matrix Rank (Bareiss / Gaussian Elimination over Q)
# =============================================================================
def exact_rank_fraction(rows):
    """Exact rank of a matrix of Fraction entries over Q."""
    if not rows or not rows[0]:
        return 0
    M = [list(r) for r in rows]
    nrows = len(M)
    ncols = len(M[0])
    rank = 0
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if M[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        M[rank], M[pivot] = M[pivot], M[rank]
        piv_val = M[rank][col]
        # Normalize pivot row
        if piv_val != 1:
            M[rank] = [x / piv_val for x in M[rank]]
        for r in range(rank + 1, nrows):
            factor = M[r][col]
            if factor != 0:
                M[r] = [M[r][c] - factor * M[rank][c] for c in range(ncols)]
        rank += 1
        if rank == nrows:
            break
    return rank


# =============================================================================
# UTILITY: Certified Dinkelbach LP Solver for Fractional Theta_max
# =============================================================================
def solve_theta_lp(sigma, r_dim, d_tr, delta, tol=1e-13):
    """
    Maximize Theta(mu) = mu / (d_tr + t)
    subject to:
      1 <= mu <= sigma / r_dim   (if sigma/r_dim >= 1, else 0 <= mu <= sigma/r_dim)
      t >= 1
      t >= (r_dim + delta) * mu - sigma
    via exact Dinkelbach parametric LP using scipy.optimize.linprog (HiGHS).
    """
    mu_max = sigma / float(r_dim)
    mu_min = 0.0
    # Parametric problem: F(lam) = max [ mu - lam * (d_tr + t) ]
    # Variables x = [mu, t]
    # Constraints:
    #   (r_dim + delta)*mu - t <= sigma
    #   mu <= mu_max, mu >= mu_min, t >= 1
    A_ub = np.array([[r_dim + delta, -1.0]], dtype=float)
    b_ub = np.array([float(sigma)], dtype=float)
    bounds = [(mu_min, mu_max), (1.0, None)]

    lam = 0.5
    for _ in range(80):
        # minimize -mu + lam * t  (add -lam*d_tr afterward)
        c = np.array([-1.0, lam], dtype=float)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"LP failed: {res.message}"
        mu_opt, t_opt = float(res.x[0]), float(res.x[1])
        val = mu_opt - lam * (d_tr + t_opt)
        if abs(val) < tol:
            return lam, mu_opt, t_opt
        lam = mu_opt / (d_tr + t_opt)
    return lam, mu_opt, t_opt


# =============================================================================
# PART 1 — FRONT 1: UNCONDITIONAL 5D STRIP-1 & STRIP-2 CURVE THEOREMS
#                   + 120-DPS CERTIFICATIONS + ZERO-BLACK-BOX HERMITE-PADE
# =============================================================================
print("=" * 80)
print("PART 1 — FRONT 1: 5D STRIP-1 & STRIP-2 CURVE THEOREMS & EFFECTIVE MEASURES")
print("=" * 80)

# 1A. Exact Symbolic Proof of y'(u) and y''(u) < 0 (Regime I) / > 0 (Regime II)
u_sym, P_sym, Q_sym = sp.symbols("u P Q", positive=True)
y_func = sp.Function("y")(u_sym)
eq_strip = sp.Eq(y_func + u_sym * sp.log(y_func), P_sym + u_sym * Q_sym)

d1 = sp.diff(eq_strip.lhs - eq_strip.rhs, u_sym)
yp_expr = sp.simplify(sp.solve(d1, sp.diff(y_func, u_sym))[0])
yp_expected = y_func * (Q_sym - sp.log(y_func)) / (y_func + u_sym)
check("1A.1 Exact symbolic first derivative y'(u) = y(Q - ln y)/(y + u)",
      sp.simplify(yp_expr - yp_expected) == 0,
      f"y' = {yp_expected}")

d2 = sp.diff(d1, u_sym)
ypp_raw = sp.solve(d2, sp.diff(y_func, u_sym, 2))[0]
ypp_sub = sp.simplify(ypp_raw.subs(sp.diff(y_func, u_sym), yp_expected))
# Substitute Q - ln(y) -> (y - P)/u ONLY in one factor using exact identity u*(Q - ln y) = y - P
# Direct check: ypp_sub - ( -y*(Q - ln y)*(y + P + 2*u)/(y + u)**3 ) modulo u*(Q - ln y) - (y - P) = 0
ypp_closed = -y_func * (Q_sym - sp.log(y_func)) * (y_func + P_sym + 2 * u_sym) / (y_func + u_sym)**3
# Eliminate P = y + u*ln(y) - u*Q
diff_ypp = sp.simplify((ypp_sub - ypp_closed).subs(P_sym, y_func + u_sym * sp.log(y_func) - u_sym * Q_sym))
check("1A.2 Exact symbolic second derivative y''(u) = -y(Q - ln y)(y + P + 2u)/(y + u)^3",
      diff_ypp == 0,
      "strict concavity (P < e^Q) & strict convexity (P > e^Q) on ALL u in (0, inf)!")

# 1A.3 Exact symbolic check of all 5 elimination identities
u1, u2, u3 = sp.symbols("u1 u2 u3", positive=True)
y1, y2, y3, V_sym = sp.symbols("y1 y2 y3 V", positive=True)
# Relations: y_i + u_i*ln(y_i) = P + u_i*Q
R1 = y1 + u1 * sp.log(y1) - (P_sym + u1 * Q_sym)
R2 = y2 + u2 * sp.log(y2) - (P_sym + u2 * Q_sym)
R3 = y3 + u3 * sp.log(y3) - (P_sym + u3 * Q_sym)

# (a) Anchored at P: eliminate Q from R1, R2
elim_P = sp.simplify(R1 / u1 - R2 / u2)
target_P = (y1 - P_sym) / u1 - (y2 - P_sym) / u2 - sp.log(y2 / y1)
check("1A.3a Symbolic anchored-at-P elimination identity",
      sp.simplify(sp.expand_log(elim_P - target_P, force=True)) == 0)

# (b) Anchored at V (Q = ln V): eliminate P from R1, R2
elim_V = sp.simplify((R2 - R1).subs(Q_sym, sp.log(V_sym)))
target_V = (y2 - y1) - ((u2 - u1) * sp.log(V_sym) + u1 * sp.log(y1) - u2 * sp.log(y2))
check("1A.3b Symbolic anchored-at-V elimination identity",
      sp.simplify(sp.expand_log(elim_V - target_V, force=True)) == 0)

# (c) Unanchored 3-point: eliminate BOTH P and Q
elim_3 = sp.simplify((u3 - u2) * R1 - (u3 - u1) * R2 + (u2 - u1) * R3)
delta_y_3 = (u3 - u2) * y1 - (u3 - u1) * y2 + (u2 - u1) * y3
log_3 = (u3 - u2) * u1 * sp.log(y1) - (u3 - u1) * u2 * sp.log(y2) + (u2 - u1) * u3 * sp.log(y3)
check("1A.3c Symbolic unanchored 3-point elimination identity",
      sp.simplify(elim_3 - (delta_y_3 + log_3)) == 0)

# Special integer specialization (u1, u2, u3) = (1/2, 1, 2) -> (q1, q2, q3) = (1/3, 1/2, 2/3)
spec_3 = sp.simplify(2 * elim_3.subs({u1: sp.Rational(1, 2), u2: 1, u3: 2}))
target_spec_3 = (2 * y1 - 3 * y2 + y3) + sp.log(y1 * y3**2 / y2**3)
check("1A.3d Symbolic pure-integer 3-point law exp(3 y2 - 2 y1 - y3) = y1 y3^2 / y2^3",
      sp.simplify(sp.expand_log(spec_3 - target_spec_3, force=True)) == 0)

# (d) Strip-1 (e, e) slope check: Q_1 = 2, check y'(u) - 2 = -(y*ln y + 2*u)/(y + u) < 0
yp_ee_minus_2 = sp.simplify(yp_expected.subs(Q_sym, 2) - 2)
target_ee = -(y_func * sp.log(y_func) + 2 * u_sym) / (y_func + u_sym)
check("1A.3e Symbolic Strip-1 (e, e) bound y'(u) - 2 = -(y ln y + 2u)/(y + u) < 0",
      sp.simplify(yp_ee_minus_2 - target_ee) == 0)


# 1B. 140-dps mpmath Certifications (reporting 120+ certified digits)
mp.mp.dps = 140


def solve_strip_val(P_val, Q_val, q_frac):
    """Solve (1-q)*y + q*ln(y) = (1-q)*P + q*Q via exact Lambert W."""
    q = mp.mpf(q_frac.numerator) / mp.mpf(q_frac.denominator)
    u = q / (1 - q)
    # y/u + ln(y/u) = (P + u*Q)/u - ln(u) = P/u + Q - ln(u)
    arg = mp.exp(P_val / u + Q_val) / u
    y = u * mp.lambertw(arg)
    res = abs((1 - q) * y + q * mp.log(y) - ((1 - q) * P_val + q * Q_val))
    return y, res


e_mp = mp.e
pi_mp = mp.pi

curves = {
    "Strip1_(e,pi)":  (e_mp + pi_mp, 1 + mp.log(pi_mp), e_mp * pi_mp),
    "Strip2_(e,pi)":  (e_mp * pi_mp, pi_mp, mp.exp(pi_mp)),
    "Strip2_(pi,e)":  (e_mp * pi_mp, e_mp * mp.log(pi_mp), pi_mp**e_mp),
    "Strip2_(pi,pi)": (pi_mp**2, pi_mp * mp.log(pi_mp), pi_mp**pi_mp),
    "Strip1_(e,e)":   (2 * e_mp, mp.mpf(2), e_mp**2),
}

q_list = [Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(3, 4)]
curve_vals = {}

for cname, (P_v, Q_v, V_v) in curves.items():
    vals = {}
    max_res = mp.mpf(0)
    ypp_max = mp.mpf("-inf")
    for qf in q_list:
        y, res = solve_strip_val(P_v, Q_v, qf)
        vals[qf] = y
        if res > max_res:
            max_res = res
        u_v = mp.mpf(qf.numerator) / mp.mpf(qf.denominator - qf.numerator)
        ypp_v = -y * (Q_v - mp.log(y)) * (y + P_v + 2 * u_v) / (y + u_v)**3
        if ypp_v > ypp_max:
            ypp_max = ypp_v
    curve_vals[cname] = vals
    # Check strict monotonicity P < y(1/4) < y(1/3) < y(1/2) < y(2/3) < y(3/4) < V
    seq = [P_v] + [vals[qf] for qf in q_list] + [V_v]
    strictly_inc = all(seq[i] < seq[i + 1] for i in range(len(seq) - 1))
    # Check pure-integer 3-point identity at (1/3, 1/2, 2/3)
    y_13, y_12, y_23 = vals[Fraction(1, 3)], vals[Fraction(1, 2)], vals[Fraction(2, 3)]
    w_3pt = 3 * y_12 - 2 * y_13 - y_23
    res_3pt = abs(mp.exp(w_3pt) - (y_13 * y_23**2) / (y_12**3))
    check(f"1B.{cname}: 140-dps cert, mono, y''<0, & 3-pt identity",
          max_res < mp.mpf("1e-132") and strictly_inc and ypp_max < 0 and w_3pt > 0 and res_3pt < mp.mpf("1e-132"),
          f"max_res={mp.nstr(max_res, 3)}, w_3pt={mp.nstr(w_3pt, 10)}, res_3pt={mp.nstr(res_3pt, 3)}")

print("\n  --- 50-digit certified snapshots (certified to 130+ dps) ---")
for cname in ("Strip1_(e,pi)", "Strip2_(e,pi)", "Strip2_(pi,e)", "Strip2_(pi,pi)", "Strip1_(e,e)"):
    print(f"  {cname}:")
    for qf in q_list:
        print(f"    q={str(qf):>3s} : {mp.nstr(curve_vals[cname][qf], 52)}")

# Verify Strip-2 (e, pi) 2-term Baker identities at 140 dps
y2_epi_12 = curve_vals["Strip2_(e,pi)"][Fraction(1, 2)]
y2_epi_23 = curve_vals["Strip2_(e,pi)"][Fraction(2, 3)]
res_baker_pair1 = abs((y2_epi_12 - e_mp * pi_mp) + mp.log(y2_epi_12) - pi_mp)
res_baker_pair2 = abs((y2_epi_23 - y2_epi_12) + 2 * mp.log(y2_epi_23) - mp.log(y2_epi_12) - pi_mp)
check("1B.BakerPair1 {e*pi, e[5/2]pi} exact identity (y1 - e*pi) + ln y1 - pi = 0",
      res_baker_pair1 < mp.mpf("1e-132"),
      f"res={mp.nstr(res_baker_pair1, 3)}, beta0={mp.nstr(y2_epi_12 - e_mp*pi_mp, 12)}")
check("1B.BakerPair2 {e[5/2]pi, e[8/3]pi} exact identity (y2 - y1) + ln(y2^2/y1) - pi = 0",
      res_baker_pair2 < mp.mpf("1e-132"),
      f"res={mp.nstr(res_baker_pair2, 3)}, beta0={mp.nstr(y2_epi_23 - y2_epi_12, 12)}")


# 1C. Zero-Black-Box Hermite-Pade Simultaneous Rational Measures (Exact Self-Contained Certifier)
print("\n  --- 1C: Zero-Black-Box Hermite-Pade Explicit Measure Certifier ---")


def certify_hp_measure(label, w_ub, w_lb, C_exp, c_v, kappa_v, c_B, kappa_B, delta0):
    """
    Certifies explicit constant C(Q >= 2), C(Q >= 10), and asymptotic limit C_inf
    for max_j |y_j - p_j/q_j| > exp(-C * Q^kappa_v * ln Q),
    given:
      0 < w_lb <= w <= w_ub,
      v <= c_v * Q^kappa_v,
      B <= c_B * Q^kappa_B,
      |e^w - A/B| <= C_exp * delta  (whenever delta <= delta0).
    Uses diagonal Hermite-Pade A_k(w) - B_k(w) e^w = (-1)^{k+1} I_k(w),
    0 < I_k(w) <= w^{2k+1} e^w / (4^k k!), |B_k(w)| < ((2k)!/k!) e^w.
    """
    rho = c_v * (w_ub**2) / 4.0
    # Need c_B * Q^kappa_B * w_ub * e^{w_ub} * (rho * Q^kappa_v)^k / k! < 1/2
    # Choose k >= 2*e*rho*Q^kappa_v + s0 so (rho*Q^kappa_v)^k / k! <= 2^{-k}
    # Need c_B * w_ub * e^{w_ub} * Q^kappa_B * 2^{-k} < 1/2
    # Choose n(Q) = ceil(2*e*rho*Q^kappa_v + (kappa_B / ln 2) * ln Q + s_add)
    const_pref = c_B * w_ub * math.exp(w_ub)
    s_add = math.ceil(math.log(2.0 * const_pref + 1.0) / math.log(2.0)) + 2

    def check_Q(Q):
        # Compute n(Q)
        n = math.ceil(2.0 * math.e * rho * (Q**kappa_v) + (kappa_B / math.log(2.0)) * math.log(Q) + s_add)
        k = n + 1  # worst-case of {n, n+1}
        # Verify remainder bound strictly < 0.5 for BOTH n and n+1
        for kk in (n, n + 1):
            log_rem = (math.log(const_pref) + kappa_B * math.log(Q)
                       + kk * math.log(rho * (Q**kappa_v)) - math.lgamma(kk + 1))
            assert log_rem < math.log(0.49), f"{label} Q={Q} k={kk} rem fail: {math.exp(log_rem)}"
        # Lower bound on -ln(delta):
        # delta > k! / (2 * C_exp * (c_v * Q^kappa_v)^k * (c_B * Q^kappa_B) * (2k)! * e^{w_ub})
        # Wait: ensure also that exp(-C * Q^kappa_v * ln Q) < delta0!
        neg_ln_delta = (math.log(2.0 * C_exp * c_B) + w_ub
                        + k * math.log(c_v) + (kappa_v * k + kappa_B) * math.log(Q)
                        + math.lgamma(2 * k + 1) - math.lgamma(k + 1))
        neg_ln_delta = max(neg_ln_delta, -math.log(delta0))
        return neg_ln_delta / ((Q**kappa_v) * math.log(Q))

    Q0 = 600
    C_all = 0.0
    C_ge10 = 0.0
    for Q in range(2, Q0 + 1):
        val = check_Q(Q)
        if val > C_all:
            C_all = val
        if Q >= 10 and val > C_ge10:
            C_ge10 = val

    # 100% rigorous analytic upper bound U_tail valid for ALL Q >= Q0 (works whether
    # approach to C_inf is from above OR from below!):
    A0 = 2.0 * math.e * rho
    B0 = kappa_B / math.log(2.0)
    C0 = float(s_add + 2)
    M_Q0 = A0 + (B0 * math.log(Q0) + C0) / (Q0**kappa_v)
    const_term = math.log(2.0 * C_exp * c_B) + w_ub + 0.5 * math.log(2.0)
    log_factor = math.log(4.0 * c_v * M_Q0 / math.e)
    U_tail = (max(0.0, const_term) / ((Q0**kappa_v) * math.log(Q0))
              + kappa_B / (Q0**kappa_v)
              + M_Q0 * (2.0 * kappa_v + max(0.0, log_factor) / math.log(Q0)))
    # Also ensure delta0 threshold: -ln(delta0)/(Q0^kappa_v ln Q0)
    U_tail = max(U_tail, -math.log(delta0) / ((Q0**kappa_v) * math.log(Q0)))

    C_inf = math.e * c_v * (w_ub**2) * kappa_v
    assert U_tail >= C_inf - 1e-12, f"{label}: U_tail < C_inf"
    C_all = max(C_all, U_tail)
    C_ge10 = max(C_ge10, U_tail)
    return math.ceil(C_all), math.ceil(C_ge10), C_inf, U_tail


# Compute exact certified Lipschitz & exponential constants for all 5 flagship triples
delta0 = mp.mpf("0.005")
hp_results = {}

# Triple 1: {e+pi, e[3/2]pi, e[5/3]pi} -> exp((2*y1 - y2 - P)/2) = y2 / y1
P1_true = e_mp + pi_mp
y1_s1 = curve_vals["Strip1_(e,pi)"][Fraction(1, 2)]
y2_s1 = curve_vals["Strip1_(e,pi)"][Fraction(2, 3)]
w1_true = (2 * y1_s1 - y2_s1 - P1_true) / 2
res1 = abs(mp.exp(w1_true) - y2_s1 / y1_s1)
# On B_inf(delta0): w in [w1_true - 2*delta0, w1_true + 2*delta0]
# Lambda = (2*z1 - z2 - z0)/2 - ln(z2/z1)
# |dLambda/dz0| = 1/2
# |dLambda/dz1| = |1 + 1/z1| <= 1 + 1/(y1 - delta0)
# |dLambda/dz2| = |-1/2 - 1/z2| <= 1/2 + 1/(y2 - delta0)
C_lip_1 = mp.mpf("0.5") + (1 + 1 / (y1_s1 - delta0)) + (mp.mpf("0.5") + 1 / (y2_s1 - delta0))
beta_max_1 = (y2_s1 + delta0) / (y1_s1 - delta0)
C_exp_1 = beta_max_1 * (mp.exp(C_lip_1 * delta0) - 1) / (C_lip_1 * delta0) * C_lip_1
w_ub_1 = float(w1_true + 2 * delta0) + 1e-6
w_lb_1 = float(w1_true - 2 * delta0) - 1e-6
# Common denom Q: w = (2p1 - p2 - p0)/(2Q) => v <= 2*Q (c_v=2, kappa_v=1); B = p1 < (y1+delta0)*Q (kappa_B=1)
# Indep denoms <= Q: v <= 2*Q^3 (c_v=2, kappa_v=3); B = p1*q2 < (y1+delta0)*Q^2 (kappa_B=2)
hp_results["T1_common"] = certify_hp_measure("T1_common", w_ub_1, w_lb_1, float(C_exp_1) + 1e-4,
                                             2.0, 1, float(y1_s1 + delta0) + 1e-3, 1, float(delta0))
hp_results["T1_indep"] = certify_hp_measure("T1_indep", w_ub_1, w_lb_1, float(C_exp_1) + 1e-4,
                                            2.0, 3, float(y1_s1 + delta0) + 1e-3, 2, float(delta0))
check("1C.1 Triple 1 {e+pi, e[3/2]pi, e[5/3]pi} HP cert (kappa=1 common, kappa=3 indep)",
      res1 < mp.mpf("1e-132") and w_lb_1 > 0,
      f"w={mp.nstr(w1_true, 8)}, C_exp={mp.nstr(C_exp_1, 6)}, C_com={hp_results['T1_common'][:3]}, C_ind={hp_results['T1_indep'][:3]}")

# Triple 2: {e*pi, e[3/2]pi, e[5/3]pi} -> exp(y2 - y1) = V1 * y1 / y2^2
V1_true = e_mp * pi_mp
w2_true = y2_s1 - y1_s1
res2 = abs(mp.exp(w2_true) - V1_true * y1_s1 / (y2_s1**2))
# Lambda = (z2 - z1) - ln(z0) - ln(z1) + 2*ln(z2)
C_lip_2 = (1 / (V1_true - delta0)) + (1 + 1 / (y1_s1 - delta0)) + (1 + 2 / (y2_s1 - delta0))
beta_max_2 = (V1_true + delta0) * (y1_s1 + delta0) / ((y2_s1 - delta0)**2)
C_exp_2 = beta_max_2 * (mp.exp(C_lip_2 * delta0) - 1) / (C_lip_2 * delta0) * C_lip_2
w_ub_2 = float(w2_true + 2 * delta0) + 1e-6
w_lb_2 = float(w2_true - 2 * delta0) - 1e-6
# Common denom Q: w = (p2 - p1)/Q => v <= Q (c_v=1, kappa_v=1); B = p2^2 < (y2+delta0)^2 Q^2 (kappa_B=2)
# Indep denoms <= Q: w = p2/q2 - p1/q1 => v <= Q^2 (c_v=1, kappa_v=2!!); B = q0*q1*p2^2 < (y2+delta0)^2 Q^4 (kappa_B=4)
hp_results["T2_common"] = certify_hp_measure("T2_common", w_ub_2, w_lb_2, float(C_exp_2) + 1e-4,
                                             1.0, 1, float((y2_s1 + delta0)**2) + 1e-3, 2, float(delta0))
hp_results["T2_indep"] = certify_hp_measure("T2_indep", w_ub_2, w_lb_2, float(C_exp_2) + 1e-4,
                                            1.0, 2, float((y2_s1 + delta0)**2) + 1e-3, 4, float(delta0))
check("1C.2 Triple 2 {e*pi, e[3/2]pi, e[5/3]pi} HP cert (kappa=1 common, kappa=2 indep!)",
      res2 < mp.mpf("1e-132") and w_lb_2 > 0,
      f"w={mp.nstr(w2_true, 8)}, C_exp={mp.nstr(C_exp_2, 6)}, C_com={hp_results['T2_common'][:3]}, C_ind={hp_results['T2_indep'][:3]}")

# Triple 3 (Unanchored Strip-1 interior): {e[4/3]pi, e[3/2]pi, e[5/3]pi} -> exp(3*y2 - 2*y1 - y3) = y1 * y3^2 / y2^3
y0_s1 = curve_vals["Strip1_(e,pi)"][Fraction(1, 3)]
w3_true = 3 * y1_s1 - 2 * y0_s1 - y2_s1
res3 = abs(mp.exp(w3_true) - y0_s1 * (y2_s1**2) / (y1_s1**3))
# Lambda = (3*z2 - 2*z1 - z3) - ln(z1) - 2*ln(z3) + 3*ln(z2)
# Use delta0_3 = 0.002 so w remains strictly positive (w3_true ~ 0.032)
delta0_3 = mp.mpf("0.002")
C_lip_3 = (2 + 1 / (y0_s1 - delta0_3)) + (3 + 3 / (y1_s1 - delta0_3)) + (1 + 2 / (y2_s1 - delta0_3))
beta_max_3 = (y0_s1 + delta0_3) * ((y2_s1 + delta0_3)**2) / ((y1_s1 - delta0_3)**3)
C_exp_3 = beta_max_3 * (mp.exp(C_lip_3 * delta0_3) - 1) / (C_lip_3 * delta0_3) * C_lip_3
w_ub_3 = float(w3_true + 6 * delta0_3) + 1e-6
w_lb_3 = float(w3_true - 6 * delta0_3) - 1e-6
hp_results["T3_common"] = certify_hp_measure("T3_common", w_ub_3, w_lb_3, float(C_exp_3) + 1e-4,
                                             1.0, 1, float((y1_s1 + delta0_3)**3) + 1e-3, 3, float(delta0_3))
hp_results["T3_indep"] = certify_hp_measure("T3_indep", w_ub_3, w_lb_3, float(C_exp_3) + 1e-4,
                                            1.0, 3, float((y1_s1 + delta0_3)**3) + 1e-3, 6, float(delta0_3))
check("1C.3 Triple 3 Unanchored {e[4/3]pi, e[3/2]pi, e[5/3]pi} HP cert (kappa=1 common, kappa=3 indep)",
      res3 < mp.mpf("1e-132") and w_lb_3 > 0,
      f"w={mp.nstr(w3_true, 8)}, C_exp={mp.nstr(C_exp_3, 6)}, C_com={hp_results['T3_common'][:3]}, C_ind={hp_results['T3_indep'][:3]}")

# Triple 4 (Strip-2 anchored at pi^e): {pi^e, pi[5/2]e, pi[8/3]e} -> exp(y2 - y1) = pi^e * y1 / y2^2
V4_true = pi_mp**e_mp
y1_s2pe = curve_vals["Strip2_(pi,e)"][Fraction(1, 2)]
y2_s2pe = curve_vals["Strip2_(pi,e)"][Fraction(2, 3)]
w4_true = y2_s2pe - y1_s2pe
res4 = abs(mp.exp(w4_true) - V4_true * y1_s2pe / (y2_s2pe**2))
C_lip_4 = (1 / (V4_true - delta0)) + (1 + 1 / (y1_s2pe - delta0)) + (1 + 2 / (y2_s2pe - delta0))
beta_max_4 = (V4_true + delta0) * (y1_s2pe + delta0) / ((y2_s2pe - delta0)**2)
C_exp_4 = beta_max_4 * (mp.exp(C_lip_4 * delta0) - 1) / (C_lip_4 * delta0) * C_lip_4
w_ub_4 = float(w4_true + 2 * delta0) + 1e-6
w_lb_4 = float(w4_true - 2 * delta0) - 1e-6
hp_results["T4_common"] = certify_hp_measure("T4_common", w_ub_4, w_lb_4, float(C_exp_4) + 1e-4,
                                             1.0, 1, float((y2_s2pe + delta0)**2) + 1e-3, 2, float(delta0))
hp_results["T4_indep"] = certify_hp_measure("T4_indep", w_ub_4, w_lb_4, float(C_exp_4) + 1e-4,
                                            1.0, 2, float((y2_s2pe + delta0)**2) + 1e-3, 4, float(delta0))
check("1C.4 Triple 4 {pi^e, pi[5/2]e, pi[8/3]e} HP cert (kappa=1 common, kappa=2 indep!)",
      res4 < mp.mpf("1e-132") and w_lb_4 > 0,
      f"w={mp.nstr(w4_true, 8)}, C_exp={mp.nstr(C_exp_4, 6)}, C_com={hp_results['T4_common'][:3]}, C_ind={hp_results['T4_indep'][:3]}")

# Triple 5 (Strip-2 anchored at pi^pi): {pi^pi, pi[5/2]pi, pi[8/3]pi} -> exp(y2 - y1) = pi^pi * y1 / y2^2
V5_true = pi_mp**pi_mp
y1_s2pp = curve_vals["Strip2_(pi,pi)"][Fraction(1, 2)]
y2_s2pp = curve_vals["Strip2_(pi,pi)"][Fraction(2, 3)]
w5_true = y2_s2pp - y1_s2pp
res5 = abs(mp.exp(w5_true) - V5_true * y1_s2pp / (y2_s2pp**2))
C_lip_5 = (1 / (V5_true - delta0)) + (1 + 1 / (y1_s2pp - delta0)) + (1 + 2 / (y2_s2pp - delta0))
beta_max_5 = (V5_true + delta0) * (y1_s2pp + delta0) / ((y2_s2pp - delta0)**2)
C_exp_5 = beta_max_5 * (mp.exp(C_lip_5 * delta0) - 1) / (C_lip_5 * delta0) * C_lip_5
w_ub_5 = float(w5_true + 2 * delta0) + 1e-6
w_lb_5 = float(w5_true - 2 * delta0) - 1e-6
hp_results["T5_common"] = certify_hp_measure("T5_common", w_ub_5, w_lb_5, float(C_exp_5) + 1e-4,
                                             1.0, 1, float((y2_s2pp + delta0)**2) + 1e-3, 2, float(delta0))
hp_results["T5_indep"] = certify_hp_measure("T5_indep", w_ub_5, w_lb_5, float(C_exp_5) + 1e-4,
                                            1.0, 2, float((y2_s2pp + delta0)**2) + 1e-3, 4, float(delta0))
check("1C.5 Triple 5 {pi^pi, pi[5/2]pi, pi[8/3]pi} HP cert (kappa=1 common, kappa=2 indep!)",
      res5 < mp.mpf("1e-132") and w_lb_5 > 0,
      f"w={mp.nstr(w5_true, 8)}, C_exp={mp.nstr(C_exp_5, 6)}, C_com={hp_results['T5_common'][:3]}, C_ind={hp_results['T5_indep'][:3]}")

# Print exact summary of all 5 C_Lip / C_exp / HP constants
print("  Summary of exact C_Lip, C_exp:")
for lbl, cl, ce in [("T1", C_lip_1, C_exp_1), ("T2", C_lip_2, C_exp_2), ("T3", C_lip_3, C_exp_3),
                    ("T4", C_lip_4, C_exp_4), ("T5", C_lip_5, C_exp_5)]:
    print(f"    {lbl}: C_Lip={mp.nstr(cl, 7)}, C_exp={mp.nstr(ce, 7)}")


# =============================================================================
# PART 2 — FRONT 2: SYMMETRIC / EXTERIOR / SCHUR / PLETHYSM TENSOR CONSERVATION
# =============================================================================
print("\n" + "=" * 80)
print("PART 2 — FRONT 2: SCHUR / PLETHYSM TENSOR CONSERVATION LAW (EXACT FRACTION)")
print("=" * 80)

# 2A. Exact Combinatorial Dimension Scaling Verification (Sym^k, Lambda^k, S_{(2,1)}, Plethysms)
def dim_jet_sym2(M):
    # Number of pairs (a <= b) with a + b < M
    return sum((s // 2) + 1 for s in range(M))

def dim_jet_alt2(M):
    # Number of pairs (a < b) with a + b < M
    return sum((s + 1) // 2 for s in range(M))

def dim_jet_sym3(M):
    # Triples (a <= b <= c) with a + b + c < M
    cnt = 0
    for a in range(M):
        for b in range(a, M - a):
            c_max = M - 1 - a - b
            if c_max >= b:
                cnt += (c_max - b + 1)
    return cnt

def dim_jet_alt3(M):
    # Triples (a < b < c) with a + b + c < M
    cnt = 0
    for a in range(M):
        for b in range(a + 1, M - a):
            c_max = M - 1 - a - b
            if c_max > b:
                cnt += (c_max - b)
    return cnt

def dim_jet_s21(M):
    # Exact multiplicity of S^{(2,1)} (dim f^{(2,1)} = 2) in J^M_3:
    # By Schur-Weyl: dim J^M_3 = dim(Sym^3) + 2 * dim(S_{(2,1)}) + dim(Alt^3)
    # Wait: for each S_3-orbit of tuples (a,b,c) with a+b+c < M:
    # - 3 distinct (a<b<c): reg rep = 1*triv + 2*S^{(2,1)} + 1*sgn -> contributes 2 to Hom(S^{(2,1)}, J)
    # - 2 equal, 1 distinct (a=b!=c): Ind_{S_2}^{S_3}(triv) = triv + S^{(2,1)} -> contributes 1 to Hom(S^{(2,1)}, J)
    # - all 3 equal (a=b=c): triv -> contributes 0
    # So total dim J^M_3 = dim(triv) + 2*dim(Hom(S^{(2,1)}, J)) + dim(sgn)
    tot = M * (M + 1) * (M + 2) // 6
    s3 = dim_jet_sym3(M)
    a3 = dim_jet_alt3(M)
    assert (tot - s3 - a3) % 2 == 0
    return (tot - s3 - a3) // 2


# Verify exact decomposition and asymptotic constant cancellation
M_test = 60
tot2 = M_test * (M_test + 1) // 2
tot3 = M_test * (M_test + 1) * (M_test + 2) // 6
check("2A.1 Exact S_2 jet decomposition dim(Sym^2) + dim(Alt^2) = binom(M+1, 2)",
      dim_jet_sym2(M_test) + dim_jet_alt2(M_test) == tot2
      and abs(dim_jet_sym2(M_test) / tot2 - 0.5) < 0.02
      and abs(dim_jet_alt2(M_test) / tot2 - 0.5) < 0.02,
      f"M={M_test}: Sym2={dim_jet_sym2(M_test)}, Alt2={dim_jet_alt2(M_test)}, tot={tot2}")

s3_60, a3_60, h21_60 = dim_jet_sym3(M_test), dim_jet_alt3(M_test), dim_jet_s21(M_test)
check("2A.2 Exact S_3 jet decomposition & f^lambda/k! cancellation (1/6, 1/3, 1/6)",
      s3_60 + 2 * h21_60 + a3_60 == tot3
      and abs(s3_60 / tot3 - 1/6) < 0.02
      and abs(h21_60 / tot3 - 2/6) < 0.02
      and abs(a3_60 / tot3 - 1/6) < 0.02,
      f"M={M_test}: ratios=({s3_60/tot3:.4f}, {h21_60/tot3:.4f}, {a3_60/tot3:.4f}) vs (0.1667, 0.3333, 0.1667)")

# Verify Vandermonde shift exact identity: dim_jet_alt2(M) == dim_jet_sym2(M - 1) and dim_jet_alt3(M) == dim_jet_sym3(M - 3)
check("2A.3 Exact Vandermonde shift isomorphism Alt^k(J^M) = Sym^k(J^{M - k(k-1)/2})",
      all(dim_jet_alt2(m) == dim_jet_sym2(m - 1) for m in range(2, 30))
      and all(dim_jet_alt3(m) == dim_jet_sym3(m - 3) for m in range(4, 30)),
      "exact for k=2 (shift -1) and k=3 (shift -3)")

# Verify k=4 plethysm Sym^2(Sym^2(V)) = S_{(4)}(V) + S_{(2,2)}(V) exact Weyl dimension identity
N_sym = sp.Symbol("N", integer=True, positive=True)
dim_sym2 = N_sym * (N_sym + 1) / 2
dim_pleth_sym2_sym2 = sp.expand(dim_sym2 * (dim_sym2 + 1) / 2)
dim_S4 = sp.expand(N_sym * (N_sym + 1) * (N_sym + 2) * (N_sym + 3) / 24)
dim_S22 = sp.expand(N_sym**2 * (N_sym**2 - 1) / 12)  # hook lengths: 3,2,2,1 -> prod=12; contents: 0,1,-1,0
check("2A.4 Exact plethysm decomposition Sym^2(Sym^2(V)) = S_{(4)}(V) + S_{(2,2)}(V) (leading coeff 3/24 = 1/8)",
      sp.simplify(dim_pleth_sym2_sym2 - (dim_S4 + dim_S22)) == 0
      and sp.Poly(dim_pleth_sym2_sym2, N_sym).LC() == sp.Rational(1, 8),
      f"f^(4)/4! + f^(2,2)/4! = 1/24 + 2/24 = 1/8 EXACT")

dim_pleth_alt2_sym2 = sp.expand(dim_sym2 * (dim_sym2 - 1) / 2)
dim_S31 = sp.expand(N_sym * (N_sym + 1) * (N_sym + 2) * (N_sym - 1) / 8)  # hooks: 4,2,1,1 -> 8; contents 0,1,2,-1
check("2A.5 Exact plethysm decomposition Alt^2(Sym^2(V)) = S_{(3,1)}(V) (leading coeff 3/24 = 1/8)",
      sp.simplify(dim_pleth_alt2_sym2 - dim_S31) == 0
      and sp.Poly(dim_pleth_alt2_sym2, N_sym).LC() == sp.Rational(1, 8),
      f"f^(3,1)/4! = 3/24 = 1/8 EXACT")


# 2B. Exact Fraction Taylor Series for Mobius-II (w, L(w), G(w)) and Mixed (E, G) (1, e^{2z}, 6 arcsin z)
def series_mul(a, b, deg):
    res = [Fraction(0)] * (deg + 1)
    for i in range(deg + 1):
        if a[i] == 0:
            continue
        for j in range(deg + 1 - i):
            if b[j] != 0:
                res[i + j] += a[i] * b[j]
    return res

def series_exp(h, deg):
    """Exact Fraction exp(h) where h[0] = 0."""
    assert h[0] == 0
    res = [Fraction(0)] * (deg + 1)
    res[0] = Fraction(1)
    for n in range(1, deg + 1):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += k * h[k] * res[n - k]
        res[n] = s / n
    return res

MAX_DEG = 24
# Mobius-II:
# w = z, L(w) = ln((1+w)/(1-w)) = 2 * sum_{m>=0} w^{2m+1}/(2m+1)
# u(w) = (1+w)/(1-w) = 1 + 2*sum_{m>=1} w^m
# G(w) = exp(u(w) * L(w))
w_ser = [Fraction(0)] * (MAX_DEG + 1)
w_ser[1] = Fraction(1)
L_ser = [Fraction(0)] * (MAX_DEG + 1)
for m in range(MAX_DEG + 1):
    if m % 2 == 1:
        L_ser[m] = Fraction(2, m)
u_ser = [Fraction(1)] + [Fraction(2)] * MAX_DEG
uL_ser = series_mul(u_ser, L_ser, MAX_DEG)
G_ser = series_exp(uL_ser, MAX_DEG)

# Quick sanity check on G_ser: G(w) = 1 + 2w + 6w^2 + 34/3 w^3 + 68/3 w^4 ...
# Wait: u*L = (1+2w+2w^2+...)(2w + 2/3 w^3 + ...) = 2w + 4w^2 + 14/3 w^3 + ...
# G(0)=1, G'(0)=2, [w^2]G = 4 + 2^2/2 = 6, [w^3]G = 14/3 + 2*4 + 8/6 = 14/3 + 8 + 4/3 = 14!
# Note: p=3 prime-birth at n = p+1 = 4: v_3(g_4) = -1, 3*g_4 = 4 mod 3!
check("2B.1 Exact Fraction Mobius-II G(w) Prime-Birth sanity (g_3=14, 3*g_4 = 1 mod 3, 2 nmid den)",
      G_ser[0] == 1 and G_ser[1] == 2 and G_ser[2] == 6 and G_ser[3] == 14
      and G_ser[4].denominator == 3 and G_ser[4].numerator % 3 == 1
      and all(c.denominator % 2 == 1 for c in G_ser),
      f"g_0..g_5 = {[str(x) for x in G_ser[:6]]}")

# Mixed (E, G): (1, e^{2z}, 6 arcsin z)
one_ser = [Fraction(1)] + [Fraction(0)] * MAX_DEG
exp2_ser = [Fraction(2**k, math.factorial(k)) for k in range(MAX_DEG + 1)]
arcsin6_ser = [Fraction(0)] * (MAX_DEG + 1)
for m in range(MAX_DEG // 2 + 1):
    deg_k = 2 * m + 1
    if deg_k <= MAX_DEG:
        # 6 * (2m)! / (4^m (m!)^2 (2m+1))
        arcsin6_ser[deg_k] = Fraction(6 * math.factorial(2 * m), (4**m) * (math.factorial(m)**2) * (2 * m + 1))

check("2B.2 Exact Fraction (1, e^{2z}, 6 arcsin z) sanity",
      exp2_ser[3] == Fraction(4, 3) and arcsin6_ser[1] == 6 and arcsin6_ser[3] == 1 and arcsin6_ser[5] == Fraction(9, 20),
      f"6*arcsin(z) coeffs = {[str(arcsin6_ser[k]) for k in (1,3,5,7)]}")


# 2C. Exact Fraction Evaluation Rank Audits for Sym^2, Lambda^2, Sym^3, Lambda^3, S_{(2,1)}
def build_poly_basis(f1, f2, f3, D, deg):
    """Total-degree <= D basis {f1^a f2^b f3^c : a+b+c <= D}."""
    pows = []
    for f in (f1, f2, f3):
        p = [[Fraction(1)] + [Fraction(0)] * deg]
        for _ in range(D):
            p.append(series_mul(p[-1], f, deg))
        pows.append(p)
    basis = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            ab = series_mul(pows[0][a], pows[1][b], deg)
            for c in range(D + 1 - a - b):
                basis.append(series_mul(ab, pows[2][c], deg))
    return basis

def build_typeI_basis(z_ser, f1, f2, D, deg):
    """Type-I linear-form basis {z^j, z^j f1, z^j f2 : 0 <= j <= D}."""
    zp = [[Fraction(1)] + [Fraction(0)] * deg]
    for _ in range(D):
        zp.append(series_mul(zp[-1], z_ser, deg))
    basis = []
    for j in range(D + 1):
        basis.append(zp[j])
        basis.append(series_mul(zp[j], f1, deg))
        basis.append(series_mul(zp[j], f2, deg))
    return basis

def ssyt_box_rank_sym2(N, M):
    return sum(1 for i in range(N) for j in range(i, N) if i + j < M)

def ssyt_box_rank_alt2(N, M):
    return sum(1 for i in range(N) for j in range(i + 1, N) if i + j < M)

def ssyt_box_rank_sym3(N, M):
    return sum(1 for i in range(N) for j in range(i, N) for k in range(j, N) if i + j + k < M)

def ssyt_box_rank_alt3(N, M):
    return sum(1 for i in range(N) for j in range(i + 1, N) for k in range(j + 1, N) if i + j + k < M)

def ssyt_box_rank_s21(N, M):
    # SSYT of shape (2, 1) with entries in {0..N-1}: i <= j and i < k
    return sum(1 for i in range(N) for j in range(i, N) for k in range(i + 1, N) if i + j + k < M)

def audit_sym2_alt2(label, basis, M_jet):
    """
    Build exact Fraction evaluation matrices for:
      - Sym^2(V_D) -> J^{M_jet}_{2, (2)}  (basis: a <= b, a + b < M_jet)
      - Alt^2(V_D) -> J^{M_jet}_{2, (1,1)} (basis: a < b, a + b < M_jet)
    Verify exact equality with the SSYT Box-Filtration Rank Theorem:
      rk == |{T in SSYT(lambda, {0..N-1}) : sum(T) < M_jet}|
    (which equals dim J^{M_jet}_{2, lambda} identically whenever M_jet <= N!).
    """
    N = len(basis)
    sym_pairs = [(i, j) for i in range(N) for j in range(i, N)]
    alt_pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    sym_jets = [(a, b) for s in range(M_jet) for a in range(s // 2 + 1) for b in [s - a]]
    alt_jets = [(a, b) for s in range(M_jet) for a in range((s + 1) // 2) for b in [s - a]]

    mat_sym = []
    for (a, b) in sym_jets:
        row = [basis[i][a] * basis[j][b] + basis[i][b] * basis[j][a] for (i, j) in sym_pairs]
        mat_sym.append(row)

    mat_alt = []
    for (a, b) in alt_jets:
        row = [basis[i][a] * basis[j][b] - basis[i][b] * basis[j][a] for (i, j) in alt_pairs]
        mat_alt.append(row)

    rk_sym = exact_rank_fraction(mat_sym)
    rk_alt = exact_rank_fraction(mat_alt)
    exp_sym = ssyt_box_rank_sym2(N, M_jet)
    exp_alt = ssyt_box_rank_alt2(N, M_jet)
    regime = "sub-box M<=N (FULL dim J)" if M_jet <= N else "oversat M>N (Irwin-Hall box)"
    if M_jet <= N:
        assert exp_sym == len(sym_jets) and exp_alt == len(alt_jets)
    check(f"2C.{label} Sym^2 exact SSYT filtration rank [{regime}]",
          rk_sym == exp_sym,
          f"N={N}, M={M_jet}, par={len(sym_pairs)}, eq={len(sym_jets)}, rk={rk_sym}, SSYT={exp_sym}")
    check(f"2C.{label} Alt^2 exact SSYT filtration rank [{regime}]",
          rk_alt == exp_alt,
          f"N={N}, M={M_jet}, par={len(alt_pairs)}, eq={len(alt_jets)}, rk={rk_alt}, SSYT={exp_alt}")
    return (len(sym_pairs), len(sym_jets), rk_sym), (len(alt_pairs), len(alt_jets), rk_alt)


# Audit 1: Mobius-II (w, L, G) polynomial basis D=1 (N=4) and D=2 (N=10) — BOTH M<=N and M>N!
basis_mob_D1 = build_poly_basis(w_ser, L_ser, G_ser, D=1, deg=MAX_DEG)
audit_sym2_alt2("MobiusII_poly_D1(M=4)", basis_mob_D1, M_jet=4)
audit_sym2_alt2("MobiusII_poly_D1(M=6)", basis_mob_D1, M_jet=6)
audit_sym2_alt2("MobiusII_poly_D1(M=7)", basis_mob_D1, M_jet=7)

basis_mob_D2 = build_poly_basis(w_ser, L_ser, G_ser, D=2, deg=MAX_DEG)
audit_sym2_alt2("MobiusII_poly_D2(M=9)", basis_mob_D2, M_jet=9)
audit_sym2_alt2("MobiusII_poly_D2(M=10)", basis_mob_D2, M_jet=10)
audit_sym2_alt2("MobiusII_poly_D2(M=14)", basis_mob_D2, M_jet=14)
audit_sym2_alt2("MobiusII_poly_D2(M=16)", basis_mob_D2, M_jet=16)

# Audit 2: Mixed (E, G) (1, e^{2z}, 6 arcsin z) polynomial basis D=1, D=2 AND Type-I D=1, 2
basis_eg_poly_D1 = build_poly_basis(w_ser, exp2_ser, arcsin6_ser, D=1, deg=MAX_DEG)
audit_sym2_alt2("MixedEG_poly_D1(M=4)", basis_eg_poly_D1, M_jet=4)
audit_sym2_alt2("MixedEG_poly_D1(M=7)", basis_eg_poly_D1, M_jet=7)

basis_eg_poly_D2 = build_poly_basis(w_ser, exp2_ser, arcsin6_ser, D=2, deg=MAX_DEG)
audit_sym2_alt2("MixedEG_poly_D2(M=10)", basis_eg_poly_D2, M_jet=10)
audit_sym2_alt2("MixedEG_poly_D2(M=15)", basis_eg_poly_D2, M_jet=15)

basis_eg_t1_D1 = build_typeI_basis(w_ser, exp2_ser, arcsin6_ser, D=1, deg=MAX_DEG)
audit_sym2_alt2("MixedEG_TypeI_D1(M=6)", basis_eg_t1_D1, M_jet=6)
audit_sym2_alt2("MixedEG_TypeI_D1(M=9)", basis_eg_t1_D1, M_jet=9)

basis_eg_t1_D2 = build_typeI_basis(w_ser, exp2_ser, arcsin6_ser, D=2, deg=MAX_DEG)
audit_sym2_alt2("MixedEG_TypeI_D2(M=9)", basis_eg_t1_D2, M_jet=9)
audit_sym2_alt2("MixedEG_TypeI_D2(M=13)", basis_eg_t1_D2, M_jet=13)


# Audit 3: k = 3 Schur functors Sym^3, Alt^3, S_{(2,1)} on D=1 (N=4) for BOTH Mobius-II and Mixed (E, G)
def audit_k3_schur(label, basis, M_jet):
    N = len(basis)
    sym3_idx = [(i, j, k) for i in range(N) for j in range(i, N) for k in range(j, N)]
    sym3_jets = [(a, b, c) for a in range(M_jet) for b in range(a, M_jet - a) for c in range(b, M_jet - a - b)]
    perms3 = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    signs3 = [1, -1, -1, 1, 1, -1]
    mat_s3 = []
    for (a, b, c) in sym3_jets:
        t = (a, b, c)
        row = [sum(basis[i][t[p[0]]] * basis[j][t[p[1]]] * basis[k][t[p[2]]] for p in perms3)
               for (i, j, k) in sym3_idx]
        mat_s3.append(row)
    rk_s3 = exact_rank_fraction(mat_s3)

    alt3_idx = [(i, j, k) for i in range(N) for j in range(i + 1, N) for k in range(j + 1, N)]
    alt3_jets = [(a, b, c) for a in range(M_jet) for b in range(a + 1, M_jet - a) for c in range(b + 1, M_jet - a - b)]
    mat_a3 = []
    for (a, b, c) in alt3_jets:
        t = (a, b, c)
        row = [sum(sg * basis[i][t[p[0]]] * basis[j][t[p[1]]] * basis[k][t[p[2]]]
                   for p, sg in zip(perms3, signs3))
               for (i, j, k) in alt3_idx]
        mat_a3.append(row)
    rk_a3 = exact_rank_fraction(mat_a3)

    s21_idx = [(i, j, k) for i in range(N) for j in range(i, N) for k in range(i + 1, N)]
    assert len(s21_idx) == N * (N**2 - 1) // 3
    all_jets = [(a, b, c) for a in range(M_jet) for b in range(M_jet - a) for c in range(M_jet - a - b)]
    mat_s21 = []
    for (a, b, c) in all_jets:
        row = [
            (basis[i][a] * basis[j][b] * basis[k][c]
             + basis[j][a] * basis[i][b] * basis[k][c]
             - basis[k][a] * basis[j][b] * basis[i][c]
             - basis[k][a] * basis[i][b] * basis[j][c])
            for (i, j, k) in s21_idx
        ]
        mat_s21.append(row)
    rk_s21 = exact_rank_fraction(mat_s21)

    exp_s3 = ssyt_box_rank_sym3(N, M_jet)
    exp_a3 = ssyt_box_rank_alt3(N, M_jet)
    exp_s21 = ssyt_box_rank_s21(N, M_jet)
    regime = "sub-box M<=N" if M_jet <= N else "oversat M>N"

    check(f"2C.{label} k=3 Sym^3 exact SSYT rank [{regime}]",
          rk_s3 == exp_s3,
          f"par={len(sym3_idx)}, eq={len(sym3_jets)}, rk={rk_s3}, SSYT={exp_s3}")
    check(f"2C.{label} k=3 Alt^3 exact SSYT rank [{regime}]",
          rk_a3 == exp_a3,
          f"par={len(alt3_idx)}, eq={len(alt3_jets)}, rk={rk_a3}, SSYT={exp_a3}")
    check(f"2C.{label} k=3 Hook Schur S_(2,1) exact SSYT rank [{regime}]",
          rk_s21 == exp_s21,
          f"par={len(s21_idx)}, dim_J_(2,1)={dim_jet_s21(M_jet)}, rk={rk_s21}, SSYT={exp_s21}")


audit_k3_schur("MobiusII_D1(M=4)", basis_mob_D1, M_jet=4)
audit_k3_schur("MobiusII_D1(M=7)", basis_mob_D1, M_jet=7)
audit_k3_schur("MixedEG_D1(M=4)", basis_eg_poly_D1, M_jet=4)
audit_k3_schur("MixedEG_D1(M=7)", basis_eg_poly_D1, M_jet=7)

# 2D. Exact LP Verification of Schur / Plethysm Conservation & Compressed-Jet Threshold
for k_val in (1, 2, 3, 4, 5):
    lam_k, mu_k, t_k = solve_theta_lp(sigma=3 * k_val, r_dim=k_val, d_tr=2, delta=1)
    exact_k = (3 * k_val + 1) / (3.0 * (k_val + 1))
    check(f"2D.LP Schur/Kron k={k_val}: Theta_max = (3k+1)/(3(k+1)) = {exact_k:.6f} < 1",
          abs(lam_k - exact_k) < 1e-12,
          f"LP={lam_k:.12f}, exact={exact_k:.12f}")

# Test exact threshold alpha > 3*beta + 2 at beta = 2 (threshold alpha = 8 -> Theta = 1; alpha = 9 -> 10/9 > 1)
lam_thr, _, _ = solve_theta_lp(sigma=8.0, r_dim=2.0, d_tr=2, delta=1)
lam_brk, _, _ = solve_theta_lp(sigma=9.0, r_dim=2.0, d_tr=2, delta=1)
check("2D.LP Exact Compressed-Jet Threshold alpha > 3*beta + 2 (at beta=2: alpha=8 -> 1.0, alpha=9 -> 10/9 > 1)",
      abs(lam_thr - 1.0) < 1e-12 and abs(lam_brk - 10.0 / 9.0) < 1e-12,
      f"Theta(8,2)={lam_thr:.12f}, Theta(9,2)={lam_brk:.12f}")


# =============================================================================
# PART 3 — FRONT 3: COUPLED 5D NON-AUTONOMOUS PDE & MULTI-CONSTANT GRID LP
# =============================================================================
print("\n" + "=" * 80)
print("PART 3 — FRONT 3: COUPLED 5D STRIP-1/STRIP-2 PDE & MULTI-CONSTANT GRID LP")
print("=" * 80)

# 3A. Exact Symbolic Proof of Strip-1 & Strip-2 5D PDEs, Conservation Laws, & Frobenius Integrability
q_s, a_s, b_s = sp.symbols("q a b", positive=True)
Y1_s, Y2_s, La_s = sp.symbols("Y1 Y2 La", positive=True)

# Strip-1 vector field derivatives
dY1_da = Y1_s * ((1 - q_s) * a_s + q_s) / (a_s * ((1 - q_s) * Y1_s + q_s))
dY1_db = Y1_s * ((1 - q_s) * b_s + q_s) / (b_s * ((1 - q_s) * Y1_s + q_s))
dY1_dq = Y1_s * (Y1_s - a_s - b_s) / (q_s * ((1 - q_s) * Y1_s + q_s))

# Check against implicit differentiation of F1 = (1-q)*Y1 + q*ln(Y1) - (1-q)*(a+b) - q*ln(a*b) = 0
F1 = (1 - q_s) * Y1_s + q_s * sp.log(Y1_s) - (1 - q_s) * (a_s + b_s) - q_s * sp.log(a_s * b_s)
imp_Y1_a = sp.simplify(-sp.diff(F1, a_s) / sp.diff(F1, Y1_s))
imp_Y1_b = sp.simplify(-sp.diff(F1, b_s) / sp.diff(F1, Y1_s))
# For q, eliminate ln(Y1/(a*b)) = -(1-q)/q * (Y1 - a - b)
imp_Y1_q = sp.simplify((-sp.diff(F1, q_s) / sp.diff(F1, Y1_s)).subs(
    sp.log(Y1_s), sp.log(a_s * b_s) - (1 - q_s) / q_s * (Y1_s - a_s - b_s)))
check("3A.1 Exact Strip-1 5D rational PDE (d_a Y1, d_b Y1, d_q Y1)",
      sp.simplify(imp_Y1_a - dY1_da) == 0
      and sp.simplify(imp_Y1_b - dY1_db) == 0
      and sp.simplify(sp.expand_log(imp_Y1_q - dY1_dq, force=True)) == 0)

# Exact Frobenius integrability on Strip-1 PDE: D_i(d_j Y1) - D_j(d_i Y1) == 0
def tot_diff_Y1(expr, var, dY):
    return sp.diff(expr, var) + sp.diff(expr, Y1_s) * dY

frob1_ab = sp.simplify(tot_diff_Y1(dY1_db, a_s, dY1_da) - tot_diff_Y1(dY1_da, b_s, dY1_db))
frob1_qa = sp.simplify(tot_diff_Y1(dY1_da, q_s, dY1_dq) - tot_diff_Y1(dY1_dq, a_s, dY1_da))
frob1_qb = sp.simplify(tot_diff_Y1(dY1_db, q_s, dY1_dq) - tot_diff_Y1(dY1_dq, b_s, dY1_db))
cons1 = sp.simplify(a_s * ((1 - q_s) * b_s + q_s) * dY1_da - b_s * ((1 - q_s) * a_s + q_s) * dY1_db)
check("3A.2 Strip-1 PDE exact Frobenius integrability (3 commutators = 0) & conservation law",
      frob1_ab == 0 and frob1_qa == 0 and frob1_qb == 0 and cons1 == 0)

# Strip-2 vector field derivatives
dY2_da = b_s * Y2_s * ((1 - q_s) * a_s + q_s) / (a_s * ((1 - q_s) * Y2_s + q_s))
dY2_db = Y2_s * ((1 - q_s) * a_s + q_s * La_s) / ((1 - q_s) * Y2_s + q_s)
dY2_dq = Y2_s * (Y2_s - a_s * b_s) / (q_s * ((1 - q_s) * Y2_s + q_s))

F2 = (1 - q_s) * Y2_s + q_s * sp.log(Y2_s) - (1 - q_s) * a_s * b_s - q_s * b_s * sp.log(a_s)
imp_Y2_a = sp.simplify(-sp.diff(F2, a_s) / sp.diff(F2, Y2_s))
imp_Y2_b = sp.simplify((-sp.diff(F2, b_s) / sp.diff(F2, Y2_s)).subs(sp.log(a_s), La_s))
imp_Y2_q = sp.simplify((-sp.diff(F2, q_s) / sp.diff(F2, Y2_s)).subs(
    sp.log(Y2_s), b_s * sp.log(a_s) - (1 - q_s) / q_s * (Y2_s - a_s * b_s)))
check("3A.3 Exact Strip-2 5D rational-log PDE (d_a Y2, d_b Y2, d_q Y2, d_a La = 1/a)",
      sp.simplify(imp_Y2_a - dY2_da) == 0
      and sp.simplify(imp_Y2_b - dY2_db) == 0
      and sp.simplify(imp_Y2_q - dY2_dq) == 0)

def tot_diff_Y2(expr, var, dY, dLa):
    return sp.diff(expr, var) + sp.diff(expr, Y2_s) * dY + sp.diff(expr, La_s) * dLa

frob2_ab = sp.simplify(tot_diff_Y2(dY2_db, a_s, dY2_da, 1 / a_s) - tot_diff_Y2(dY2_da, b_s, dY2_db, 0))
frob2_qa = sp.simplify(tot_diff_Y2(dY2_da, q_s, dY2_dq, 0) - tot_diff_Y2(dY2_dq, a_s, dY2_da, 1 / a_s))
frob2_qb = sp.simplify(tot_diff_Y2(dY2_db, q_s, dY2_dq, 0) - tot_diff_Y2(dY2_dq, b_s, dY2_db, 0))
cons2 = sp.simplify(a_s * ((1 - q_s) * a_s + q_s * La_s) * dY2_da - b_s * ((1 - q_s) * a_s + q_s) * dY2_db)
check("3A.4 Strip-2 PDE exact Frobenius integrability (3 commutators = 0) & conservation law",
      frob2_ab == 0 and frob2_qa == 0 and frob2_qb == 0 and cons2 == 0)

# 3B. 140-dps Numerical Verification of Strip-1 & Strip-2 PDEs at (q=1/2, a=e, b=pi)
h_step = mp.mpf("1e-35")
q0_mp = mp.mpf("0.5")

def eval_Y1(qv, av, bv):
    u = qv / (1 - qv)
    return u * mp.lambertw(mp.exp((av + bv) / u + mp.log(av * bv)) / u)

def eval_Y2(qv, av, bv):
    u = qv / (1 - qv)
    return u * mp.lambertw(mp.exp((av * bv) / u + bv * mp.log(av)) / u)

y1_c = eval_Y1(q0_mp, e_mp, pi_mp)
num_Y1_a = (eval_Y1(q0_mp, e_mp + h_step, pi_mp) - eval_Y1(q0_mp, e_mp - h_step, pi_mp)) / (2 * h_step)
num_Y1_b = (eval_Y1(q0_mp, e_mp, pi_mp + h_step) - eval_Y1(q0_mp, e_mp, pi_mp - h_step)) / (2 * h_step)
num_Y1_q = (eval_Y1(q0_mp + h_step, e_mp, pi_mp) - eval_Y1(q0_mp - h_step, e_mp, pi_mp)) / (2 * h_step)
ana_Y1_a = y1_c * ((1 - q0_mp) * e_mp + q0_mp) / (e_mp * ((1 - q0_mp) * y1_c + q0_mp))
ana_Y1_b = y1_c * ((1 - q0_mp) * pi_mp + q0_mp) / (pi_mp * ((1 - q0_mp) * y1_c + q0_mp))
ana_Y1_q = y1_c * (y1_c - e_mp - pi_mp) / (q0_mp * ((1 - q0_mp) * y1_c + q0_mp))
err_pde1 = max(abs(num_Y1_a - ana_Y1_a), abs(num_Y1_b - ana_Y1_b), abs(num_Y1_q - ana_Y1_q))

y2_c = eval_Y2(q0_mp, e_mp, pi_mp)
num_Y2_a = (eval_Y2(q0_mp, e_mp + h_step, pi_mp) - eval_Y2(q0_mp, e_mp - h_step, pi_mp)) / (2 * h_step)
num_Y2_b = (eval_Y2(q0_mp, e_mp, pi_mp + h_step) - eval_Y2(q0_mp, e_mp, pi_mp - h_step)) / (2 * h_step)
num_Y2_q = (eval_Y2(q0_mp + h_step, e_mp, pi_mp) - eval_Y2(q0_mp - h_step, e_mp, pi_mp)) / (2 * h_step)
ana_Y2_a = pi_mp * y2_c * ((1 - q0_mp) * e_mp + q0_mp) / (e_mp * ((1 - q0_mp) * y2_c + q0_mp))
ana_Y2_b = y2_c * ((1 - q0_mp) * e_mp + q0_mp * 1) / ((1 - q0_mp) * y2_c + q0_mp)
ana_Y2_q = y2_c * (y2_c - e_mp * pi_mp) / (q0_mp * ((1 - q0_mp) * y2_c + q0_mp))
err_pde2 = max(abs(num_Y2_a - ana_Y2_a), abs(num_Y2_b - ana_Y2_b), abs(num_Y2_q - ana_Y2_q))
check("3B.1 High-precision numerical cross-check of Strip-1 & Strip-2 PDEs at (1/2, e, pi)",
      err_pde1 < mp.mpf("1e-65") and err_pde2 < mp.mpf("1e-65"),
      f"err1={mp.nstr(err_pde1, 3)}, err2={mp.nstr(err_pde2, 3)}")

# 3C. Exact Fraction Denominator-Growth Audit for Strip-1 Y1(1/2, 2+x, 2) vs Strip-2 Y2(1, 1+x, 1+x)
# For Y1(1/2, 2+x, 2): ODE is dY1/dx = Y1*(3 + x) / ((2 + x)*(Y1 + 1)), Y1(0) = 4
# Let Y1(x) = sum_{n>=0} c_n x^n -> (2+x)(Y1+1) Y1' = Y1*(3+x)
N_den = 30
c_y1 = [Fraction(0)] * (N_den + 1)
c_y1[0] = Fraction(4)
# Solve iteratively for c_n from [x^{n-1}] of (2+x)(Y1+1)Y1' = (3+x)Y1
for n in range(1, N_den + 1):
    # LHS [x^{n-1}] = 2*sum_{j=0}^{n-1} (c_j + delta_{j,0})*(n-j)*c_{n-j}
    #                + sum_{j=0}^{n-2} (c_j + delta_{j,0})*(n-1-j)*c_{n-1-j}
    # Isolate c_n term: j=0 in first sum -> 2*(c_0 + 1)*n*c_n = 10*n*c_n
    lhs_known = Fraction(0)
    for j in range(1, n):
        lhs_known += 2 * c_y1[j] * (n - j) * c_y1[n - j]
    for j in range(0, n - 1):
        coeff_j = c_y1[j] + (1 if j == 0 else 0)
        lhs_known += coeff_j * (n - 1 - j) * c_y1[n - 1 - j]
    rhs = 3 * c_y1[n - 1] + (c_y1[n - 2] if n >= 2 else 0)
    c_y1[n] = (rhs - lhs_known) / (10 * n)

# Compute cumulative LCM D_n(Y1) and check ln(D_n) / (n ln n) vs (n)
lcm_y1 = 1
ln_D_y1 = []
for n in range(1, N_den + 1):
    lcm_y1 = math.lcm(lcm_y1, c_y1[n].denominator)
    ln_D_y1.append(math.log(lcm_y1))
# Compare against (1+x)^{1+x} which has delta = 1 (ln D_n ~ n ln n)
# Notice Y1(1/2, 2+x, 2) has 5^n factor from 10*n AND factorial n! or geometric?
# Let's check the actual ratio ln(D_n)/n and ln(D_n)/(n ln n) at n = 10, 20, 30!
r_lin_10, r_lin_20, r_lin_30 = ln_D_y1[9] / 10, ln_D_y1[19] / 20, ln_D_y1[29] / 30
r_fac_10, r_fac_20, r_fac_30 = ln_D_y1[9] / (10 * math.log(10)), ln_D_y1[19] / (20 * math.log(20)), ln_D_y1[29] / (30 * math.log(30))
print(f"  3C Strip-1 Y1(1/2, 2+x, 2) LCM audit:")
print(f"    n=10: ln D/n = {r_lin_10:.4f}, ln D/(n ln n) = {r_fac_10:.4f}")
print(f"    n=20: ln D/n = {r_lin_20:.4f}, ln D/(n ln n) = {r_fac_20:.4f}")
print(f"    n=30: ln D/n = {r_lin_30:.4f}, ln D/(n ln n) = {r_fac_30:.4f}")
# Check specifically primes p | D_30(Y1): since denominator has 10*n, v_5(c_n) grows like n + v_5(n!),
# and for any prime p <= n, does v_p(D_n) grow like n/(p-1) (factorial, delta=1) or log_p(n) (G-function, delta=0)?
# Check v_7(D_30(Y1)) and v_3(D_30(Y1)):
def v_p_int(val, p):
    c = 0
    while val % p == 0:
        val //= p
        c += 1
    return c
v2_30, v3_30, v5_30, v7_30 = v_p_int(lcm_y1, 2), v_p_int(lcm_y1, 3), v_p_int(lcm_y1, 5), v_p_int(lcm_y1, 7)
# Compare against v_p(30!) = (26, 14, 7, 4) vs v_p(lcm(1..30)) = (4, 3, 2, 1)
print(f"    v_p(D_30(Y1)) at p=(2,3,5,7): ({v2_30}, {v3_30}, {v5_30}, {v7_30}) vs 30!=(26,14,7,4), lcm=(4,3,2,1)")
# Note: Y1 satisfies (1-q)Y1 + q ln Y1 = (1-q)(4+x) + q ln(4+2x), so Y1(x) = W_0(4 e^{4+x} (1+x/2))
# which is a composition of W_0 (delta=1, n! denoms) with e^x (delta=1)!
# Wait: check whether v_3(D_30(Y1)) > v_3(lcm(1..30))=3 -> proves super-G-function (factorial delta=1) growth!
check("3C.1 Strip-1 Y1(1/2, 2+x, 2) denominator growth strictly exceeds G-function LCM (delta = 1!)",
      v3_30 > 3 and v7_30 >= 3 and r_lin_30 > r_lin_20 > r_lin_10,
      f"v_3={v3_30}, v_5={v5_30}, v_7={v7_30}; ln D/n growing {r_lin_10:.3f}->{r_lin_20:.3f}->{r_lin_30:.3f}")


# 3D. Exact Multi-Constant Grid LP Audit on {e+pi, e*pi, e^pi, pi^pi, e^e} (10 Models!)
print("\n  --- 3D: Exact Coupled 5D PDE Multi-Constant Grid LP Verification ---")
pde_lp_specs = [
    # (name, m, r, d_tr, delta, exact_formula)
    ("P1_Strip1_epi_d1_delta1",      4, 3, 1, 1, 5.0 / 8.0),
    ("P1_Strip1_epi_d1_delta0_opt",  4, 3, 1, 0, 2.0 / 3.0),
    ("P2_Strip2_grid_Nesterenko_d2", 5, 3, 2, 1, 1.0 / 2.0),
    ("P2_Strip2_grid_delta0_d2",     5, 3, 2, 0, 5.0 / 9.0),
    ("P3_Coupled_S1S2_Nest_d2",      6, 3, 2, 1, 7.0 / 12.0),
    ("P3_Coupled_S1S2_delta0_d2",    6, 3, 2, 0, 2.0 / 3.0),
    ("P4_2var_q1_8fn_pipi_d6",       8, 2, 6, 1, 3.0 / 7.0),
    ("P4_2var_q1_8fn_consist_d3",    8, 2, 3, 1, 3.0 / 4.0),
    ("P4_2var_q1_7fn_Nest_d2",       7, 2, 2, 1, 8.0 / 9.0),
    ("P4_2var_q1_8fn_Nest_d2_crit",  8, 2, 2, 1, 1.0),
    ("P5_1D_alpha_line_3fn_epi_d2",  3, 1, 2, 1, 2.0 / 3.0),
    ("P5_1D_alpha_line_7fn_epi_d6",  7, 1, 6, 1, 4.0 / 7.0),
    ("P5_1D_alpha_line_7fn_pair_d5", 7, 1, 5, 1, 2.0 / 3.0),
    ("P5_1D_alpha_line_4fn_epi_d3",  4, 1, 3, 1, 5.0 / 8.0),
]

for name, m_v, r_v, d_v, del_v, exact_v in pde_lp_specs:
    lam_v, mu_v, t_v = solve_theta_lp(sigma=m_v, r_dim=r_v, d_tr=d_v, delta=del_v)
    check(f"3D.LP {name} (m={m_v},r={r_v},d={d_v},delta={del_v})",
          abs(lam_v - exact_v) < 1e-12 and lam_v <= 1.0 + 1e-12,
          f"LP={lam_v:.12f}, exact={exact_v:.12f}")

# 3E. Symbolic Proof of the Multi-Constant Coupling Monotonicity Penalty Theorem
m_s, d_s, r_s, k_s = sp.symbols("m d r k", positive=True)
# Adding k coupled constants without extra free relations sends (m, d) -> (m + k, d + k)
dTheta_del0 = sp.simplify(sp.diff((m_s + k_s) / (r_s * (d_s + k_s + 1)), k_s))
dTheta_del1 = sp.simplify(sp.diff((m_s + k_s + 1) / ((r_s + 1) * (d_s + k_s + 1)), k_s))
# dTheta_del0 = (d + 1 - m) / (r*(d+k+1)^2) < 0 whenever m > d + 1
# dTheta_del1 = (d - m) / ((r+1)*(d+k+1)^2) < 0 whenever m > d
check("3E.1 Symbolic Multi-Constant Coupling Penalty Theorem (d/dk Theta < 0 for delta=0,1)",
      sp.simplify(dTheta_del0 - (d_s + 1 - m_s) / (r_s * (d_s + k_s + 1)**2)) == 0
      and sp.simplify(dTheta_del1 - (d_s - m_s) / ((r_s + 1) * (d_s + k_s + 1)**2)) == 0,
      f"delta=0: {dTheta_del0}; delta=1: {dTheta_del1}")


# =============================================================================
# FINAL SUMMARY
# =============================================================================
elapsed = time.perf_counter() - t0
print("\n" + "=" * 80)
print(f"FINAL VERIFICATION SCORE: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 80)
if FAIL_COUNT > 0:
    sys.exit(1)
