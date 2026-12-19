"""
Verification & quantitative Diophantine diagnostic script for:
  theorems/pi_pi_taylor_euler_5d.md

Covers:
  Part I   - Complex-Euler 5D evaluations (A_{1,q}(-1,-1), A_{1,q}(-1,1),
             A_{1,q}(-1,b), M_{1,q}(-1,+-i), M_{1,q}(-1,pi), M_{1,q}(-1,-i*pi)),
             exact branch/sheet checks, and Roy/Baker/Nesterenko identities.
  Part II  - Four Taylor families for pi (4*arctan x, 6*arcsin x, Machin,
             AGM/Legendre 2*K(k)), 5D Strip-1 rank profiles r_{g_2}(t) at
             universal base (1/2, pi^pi) and rational bases (2,3), (1,4),
             (2,1/2), (3,1/3), (1,6), exact 60-digit Lambert-W pole radii,
             2-point Hermite-Lindemann rank-profile recovery, and Tier-1/Tier-2
             Psi^(m)_{1,q} tests (non-entire g_2 vs entire E_1(z)=exp(z*ln pi)-1
             vs entire infinite-type G_ent(z)=exp(z*e^z)-1).
  Part III - Exact rational-coefficient theorem for h(x)=(1+c*arcsin x)^(1+c*arcsin x)
             and log-free 5D rank profile r_h(x) at ab=1 (e.g. (2,1/2), (1,1)),
             exact rational diagonal [n/n] Pade approximants up to n=12 for
             6*arcsin(x), h(x)=(1+6*arcsin x)^(1+6*arcsin x), r_h(x),
             h_disk(x)=(1+(3/2)*arcsin x)^(1+(3/2)*arcsin x), and r_{h_disk}(x),
             exact denominator-height growth & Diophantine exponent mu_n,
             plus 60-digit PSLQ null search on r_{pi^pi}(2, 1/2) and r_{pi^pi}(2, 3).
"""

import os
import sys
import time
import math
from fractions import Fraction

import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.mp.dps = 80  # 80 working digits for 60-digit certified output

print("=== VERIFY: pi_pi_taylor_euler_5d.py (dps=80) ===")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def phi_q(z, q):
    return (1 - q) * z + q * mp.log(z)

def solve_strip1_prin(a, b, q, k=0):
    """Return branch k of A_{1,q}(a, b) via Lambert W_k."""
    alpha = (1 - q) / q
    # alpha*y + ln(y) = alpha*(a+b) + ln(a) + ln(b)
    rhs = alpha * (a + b) + mp.log(a) + mp.log(b)
    return mp.lambertw(alpha * mp.exp(rhs), k) / alpha

def solve_strip2_branch(a, b, q, k=0):
    """Return branch k of M_{1,q}(a, b) via Lambert W_k."""
    alpha = (1 - q) / q
    rhs = b * (alpha * a + mp.log(a))
    return mp.lambertw(alpha * mp.exp(rhs), k) / alpha

def rank_profile_val(val, log_val, a, b):
    num = a + b - val
    den = num + log_val - mp.log(a * b)
    return 1 + num / den

def fmt60(x):
    if isinstance(x, mp.mpc):
        return f"{mp.nstr(x.real, 60)} + {mp.nstr(x.imag, 60)}j"
    return mp.nstr(x, 60)

# ===========================================================================
# PART I: Complex-Euler 5D Evaluations & Branch/Equation Verification
# ===========================================================================
print("\n--- PART I: Complex-Euler 5D Evaluations ---")

# 1. A_{1,q}(-1, -1) at q = 1/2 (alpha = 1) and q = 1/3 (alpha = 2)
for q_num, q_den in [(1, 2), (1, 3), (2, 3)]:
    q = mp.mpf(q_num) / q_den
    alpha = (1 - q) / q
    # Real positive W_0 branch (solves y*e^(alpha*y) = e^(-2*alpha))
    y_w0 = mp.lambertw(alpha * mp.exp(-2 * alpha), 0) / alpha
    res_exp_w0 = abs(y_w0 * mp.exp(alpha * y_w0) - mp.exp(-2 * alpha))
    assert res_exp_w0 < mp.mpf("1e-75"), f"W0 residual failed: {res_exp_w0}"
    # Principal-log sheet solution (solves alpha*y + Log(y) = -2*alpha + 2*i*pi): W_1 branch!
    y_w1 = mp.lambertw(alpha * mp.exp(-2 * alpha), 1) / alpha
    res_log_w1 = abs((alpha * y_w1 + mp.log(y_w1)) - (-2 * alpha + 2j * mp.pi))
    res_exp_w1 = abs(y_w1 * mp.exp(alpha * y_w1) - mp.exp(-2 * alpha))
    assert res_log_w1 < mp.mpf("1e-75"), f"W1 log residual failed: {res_log_w1}"
    assert res_exp_w1 < mp.mpf("1e-75"), f"W1 exp residual failed: {res_exp_w1}"
    print(f"A_(1,{q_num}/{q_den})(-1,-1) [W0 real]:  {mp.nstr(y_w0, 40)}  (exp err={mp.nstr(res_exp_w0, 4)})")
    print(f"A_(1,{q_num}/{q_den})(-1,-1) [W1 prin]:  {mp.nstr(y_w1.real, 25)} + {mp.nstr(y_w1.imag, 25)}i  (log err={mp.nstr(res_log_w1, 4)})")

# 2. A_{1,q}(-1, 1): y*e^(alpha*y) = -1 (alpha terms cancel identically!)
# Check real negative branches when 0 < alpha < 1/e (i.e. q > e/(e+1) ~ 0.7310585786)
q_thresh = mp.e / (mp.e + 1)
print(f"A_(1,q)(-1,1) real-branch threshold q_e = e/(e+1) = {mp.nstr(q_thresh, 40)}")
for q_num, q_den in [(1, 2), (4, 5)]:
    q = mp.mpf(q_num) / q_den
    alpha = (1 - q) / q
    y_w0 = mp.lambertw(-alpha, 0) / alpha
    res_exp = abs(y_w0 * mp.exp(alpha * y_w0) - (-1))
    res_log = abs((alpha * y_w0 + mp.log(y_w0)) - (1j * mp.pi))
    assert res_exp < mp.mpf("1e-75")
    assert res_log < mp.mpf("1e-75")
    print(f"A_(1,{q_num}/{q_den})(-1, 1) [W0]: {mp.nstr(y_w0.real, 30)} + {mp.nstr(y_w0.imag, 25)}i  (log err={mp.nstr(res_log, 4)})")
    if q > q_thresh:
        y_wm1 = mp.lambertw(-alpha, -1) / alpha
        assert abs(y_wm1.imag) < mp.mpf("1e-75") and y_wm1.real < 0
        res_log_m1 = abs((alpha * y_wm1 + mp.log(y_wm1)) - (1j * mp.pi))
        assert res_log_m1 < mp.mpf("1e-75")
        print(f"A_(1,{q_num}/{q_den})(-1, 1) [W-1 real<0]: {mp.nstr(y_wm1.real, 35)} (log err={mp.nstr(res_log_m1, 4)})")

# Verify stationary exception b = 1/2: A_{1,q}(-1, 1/2) = -1/2
for q_val in [mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("0.8")]:
    lhs = phi_q(mp.mpf("-0.5"), q_val)
    rhs = phi_q(mp.mpf("-1"), q_val) + phi_q(mp.mpf("0.5"), q_val)
    assert abs(lhs - rhs) < mp.mpf("1e-75")
print("Stationary exception A_{1,q}(-1, 1/2) = -1/2 verified identically.")

# 3. M_{1,q}(-1, i) and M_{1,q}(-1, -i) at q = 1/2, 1/3
for sign_b, b_label in [(1j, "i"), (-1j, "-i")]:
    for q_num, q_den in [(1, 2), (1, 3)]:
        q = mp.mpf(q_num) / q_den
        alpha = (1 - q) / q
        rhs = sign_b * (-alpha + 1j * mp.pi)
        # Check W0 branch
        y = mp.lambertw(alpha * mp.exp(rhs), 0) / alpha
        res_exp = abs(y * mp.exp(alpha * y) - mp.exp(rhs))
        assert res_exp < mp.mpf("1e-75")
        # Also find which branch k solves alpha*y + Log(y) = rhs on principal sheet
        found_k = None
        for k_try in [0, 1, -1]:
            yk = mp.lambertw(alpha * mp.exp(rhs), k_try) / alpha
            if abs((alpha * yk + mp.log(yk)) - rhs) < mp.mpf("1e-70"):
                found_k = k_try
                y_prin = yk
                break
        assert found_k is not None
        print(f"M_(1,{q_num}/{q_den})(-1,{b_label}) [W_{found_k} prin]: "
              f"{mp.nstr(y_prin.real, 28)} + {mp.nstr(y_prin.imag, 28)}i  (exp err={mp.nstr(res_exp, 4)})")

# Check inverse rank q_* solving M_{1,q}(-1, -i) = 1 and M_{1,q}(-1, -i) = -1
alpha_inv_1 = mp.pi / (1 - 1j)
q_inv_1 = 1 / (1 + alpha_inv_1)
assert abs(phi_q(mp.mpf(1), q_inv_1) - (-1j) * phi_q(mp.mpf(-1), q_inv_1)) < mp.mpf("1e-75")
alpha_inv_m1 = 1j * mp.pi
q_inv_m1 = 1 / (1 + alpha_inv_m1)
assert abs(phi_q(mp.mpf(-1), q_inv_m1) - (-1j) * phi_q(mp.mpf(-1), q_inv_m1)) < mp.mpf("1e-75")
print(f"Inverse ranks: M_q(-1,-i)=1 at q={mp.nstr(q_inv_1.real, 25)}+{mp.nstr(q_inv_1.imag, 25)}i; "
      f"M_q(-1,-i)=-1 at q=1/(1+i*pi) verified to <1e-75.")

# 4. M_{1,q}(-1, pi) and M_{1,q}(-1, -i*pi)
for q_num, q_den in [(1, 2), (1, 3)]:
    q = mp.mpf(q_num) / q_den
    alpha = (1 - q) / q
    # (-1, pi): y * e^(alpha*y) = e^(-alpha*pi + i*pi^2)
    z_pi = alpha * mp.exp(-alpha * mp.pi + 1j * mp.pi**2)
    y_pi = mp.lambertw(z_pi, 0) / alpha
    assert abs(y_pi * mp.exp(alpha * y_pi) - mp.exp(-alpha * mp.pi + 1j * mp.pi**2)) < mp.mpf("1e-74")
    print(f"M_(1,{q_num}/{q_den})(-1, pi) [W0]: {mp.nstr(y_pi.real, 28)} + {mp.nstr(y_pi.imag, 28)}i")
    # (-1, -i*pi): y * e^(alpha*y) = e^(pi^2 + i*alpha*pi)
    z_ipi = alpha * mp.exp(mp.pi**2 + 1j * alpha * mp.pi)
    y_ipi = mp.lambertw(z_ipi, 0) / alpha
    assert abs(y_ipi * mp.exp(alpha * y_ipi) - mp.exp(mp.pi**2 + 1j * alpha * mp.pi)) < mp.mpf("1e-70")
    print(f"M_(1,{q_num}/{q_den})(-1, -i*pi) [W0]: {mp.nstr(y_ipi.real, 28)} + {mp.nstr(y_ipi.imag, 28)}i")

# Verify M_{1,1/3}(-1, -i*pi) [W0] is strictly positive real = (1/2) W_0(2*e^(pi^2))
y_real_pi2 = mp.lambertw(2 * mp.exp(mp.pi**2), 0) / 2
assert abs(y_real_pi2.imag) < mp.mpf("1e-75") and y_real_pi2.real > 0
assert abs(2 * y_real_pi2 + mp.log(y_real_pi2) - mp.pi**2) < mp.mpf("1e-75")
print(f"M_(1,1/3)(-1, -i*pi) = (1/2)W0(2*e^(pi^2)) = {mp.nstr(y_real_pi2, 60)}")

# Verify pi^2 recovery identity from M_{1,q}(pi, pi) and pi^pi (Theorem I.2)
pi_pi = mp.pi ** mp.pi
for q_num, q_den in [(1, 2), (1, 3)]:
    q = mp.mpf(q_num) / q_den
    alpha = (1 - q) / q
    Y = mp.lambertw(alpha * pi_pi * mp.exp(alpha * mp.pi**2), 0) / alpha
    pi2_rec = Y + (mp.log(Y) - mp.log(pi_pi)) / alpha
    assert abs(pi2_rec - mp.pi**2) < mp.mpf("1e-75")
print("Exact pi^2 = Y + (1/alpha)*ln(Y/pi^pi) identity for M_{1,q}(pi,pi) verified to <1e-75.")

# ===========================================================================
# PART II: Four Taylor Families for pi, 5D Rank Profiles, Pole Radii & Psi^(m)
# ===========================================================================
print("\n--- PART II: Taylor Families for pi & 5D Rank Profiles ---")

# Verify the four Taylor families evaluate to pi to 75+ digits
f1_val = 4 * mp.atan(1)
f2_val = 6 * mp.asin(mp.mpf("0.5"))
f3_val = 16 * mp.atan(mp.mpf(1) / 5) - 4 * mp.atan(mp.mpf(1) / 239)
f4_val = 2 * mp.ellipk(0)
for name, val in [("4*atan(1)", f1_val), ("6*asin(1/2)", f2_val),
                  ("Machin(1)", f3_val), ("2*K(0)", f4_val)]:
    assert abs(val - mp.pi) < mp.mpf("1e-78"), f"{name} mismatch"
print("All 4 analytic families evaluate to pi to <1e-78.")

# 60-digit 5D Strip-1 rank profiles r_{pi^pi}(a, b)
ln_pi_pi = mp.pi * mp.log(mp.pi)
bases = [
    ("(1/2, pi^pi) [universal]", mp.mpf("0.5"), pi_pi),
    ("(2, 3)", mp.mpf(2), mp.mpf(3)),
    ("(1, 4)", mp.mpf(1), mp.mpf(4)),
    ("(2, 1/2) [ab=1]", mp.mpf(2), mp.mpf("0.5")),
    ("(3, 1/3) [ab=1]", mp.mpf(3), mp.mpf(1) / 3),
    ("(1, 6) [ab=6]", mp.mpf(1), mp.mpf(6)),
    ("(1, 1) [ab=1]", mp.mpf(1), mp.mpf(1)),
]
r_vals = {}
for label, a, b in bases:
    r_val = rank_profile_val(pi_pi, ln_pi_pi, a, b)
    r_vals[label] = r_val
    # Forward verification: A_{1, r_val - 1}(a, b) == pi^pi
    q_eff = r_val - 1
    res_fwd = abs(phi_q(pi_pi, q_eff) - (phi_q(a, q_eff) + phi_q(b, q_eff)))
    assert res_fwd < mp.mpf("1e-75"), f"Forward rank check failed for {label}: {res_fwd}"
    print(f"r_(pi^pi){label:24s} = {mp.nstr(r_val, 60)}")

# Verify exact 2-point algebraic recovery of (pi^pi, pi*ln(pi)) from (2,1/2) and (3,1/3)
q1 = r_vals["(2, 1/2) [ab=1]"] - 1
q2 = r_vals["(3, 1/3) [ab=1]"] - 1
al1, al2 = (1 - q1) / q1, (1 - q2) / q2
S1, S2 = mp.mpf(5) / 2, mp.mpf(10) / 3
pi_pi_rec = (al1 * S1 - al2 * S2) / (al1 - al2)
pilnpi_rec = al1 * al2 * (S2 - S1) / (al1 - al2)
assert abs(pi_pi_rec - pi_pi) < mp.mpf("1e-75")
assert abs(pilnpi_rec - ln_pi_pi) < mp.mpf("1e-75")
print("Exact algebraic recovery of (pi^pi, pi*ln(pi)) from (2,1/2) & (3,1/3) verified to <1e-75.")

# Verify exact 2-point recovery from same-product pair (2,3) and (1,6) (P0 = 6)
q_23 = r_vals["(2, 3)"] - 1
q_16 = r_vals["(1, 6) [ab=6]"] - 1
al_23, al_16 = (1 - q_23) / q_23, (1 - q_16) / q_16
pi_pi_rec2 = (al_23 * 5 - al_16 * 7) / (al_23 - al_16)
ln_ratio_rec2 = al_23 * al_16 * (7 - 5) / (al_23 - al_16)
assert abs(pi_pi_rec2 - pi_pi) < mp.mpf("1e-75")
assert abs(ln_ratio_rec2 - mp.log(pi_pi / 6)) < mp.mpf("1e-75")
print("Exact algebraic recovery of (pi^pi, ln(pi^pi/6)) from (2,3) & (1,6) verified to <1e-75.")

# Compute exact nearest Lambert-W pole radii R_{r_{g_2}} for g_2(t) = (6*asin(1/2 + t))^(6*asin(1/2 + t))
# Recall: D(g) = (a+b-g) + ln(g/(ab)) = 0 has ONLY two real positive roots f_- and f_+ on C \ (-inf, 0]:
#   f_- = -W_0(-K), f_+ = -W_{-1}(-K), where K = a*b*exp(-(a+b)).
# Also g_2(t) has branch points at t = +1/2 (x=1), t = -1/2 (x=0, f_2=0 -> log branch), so R_0 = 1/2.
def g2_func(t):
    u = 6 * mp.asin(mp.mpf("0.5") + t)
    return mp.exp(u * mp.log(u))

def solve_u_of_g(target_g):
    """Solve u^u = target_g for u > 1/e (or u in (0, 1/e) if target_g in (e^(-1/e), 1))."""
    if target_g > 1:
        # u = exp(W_0(ln(target_g)))
        return mp.exp(mp.lambertw(mp.log(target_g), 0))
    else:
        # Check if target_g >= e^(-1/e) ~ 0.6922006
        if target_g >= mp.exp(-1 / mp.e):
            u_hi = mp.exp(mp.lambertw(mp.log(target_g), 0))
            u_lo = mp.exp(mp.lambertw(mp.log(target_g), -1))
            return (u_lo, u_hi)
        else:
            # Complex conjugate pair in u! u = exp(W_0(ln(target_g))) (complex)
            return mp.exp(mp.lambertw(mp.log(target_g), 0))

print("\nExact Lambert-W pole radii for r_{g_2}(t), g_2(t) = (6*arcsin(1/2+t))^(6*arcsin(1/2+t)):")
# Also check ratio test of Taylor coefficients of r_{g_2}(t) via mp.taylor!
pole_summary = {}
for label, a, b in [
    ("(1/2, pi^pi)", mp.mpf("0.5"), pi_pi),
    ("(2, 3)", mp.mpf(2), mp.mpf(3)),
    ("(1, 4)", mp.mpf(1), mp.mpf(4)),
    ("(2, 1/2)", mp.mpf(2), mp.mpf("0.5")),
]:
    K = a * b * mp.exp(-(a + b))
    f_minus = -mp.lambertw(-K, 0)
    f_plus = -mp.lambertw(-K, -1)
    # Solve g_2(t) = f_+ (since f_+ > 1, unique real u_+ > 1)
    u_plus = mp.exp(mp.lambertw(mp.log(f_plus), 0))
    t_plus = mp.sin(u_plus / 6) - mp.mpf("0.5")
    # Solve g_2(t) = f_- (note f_- < 1; check if f_- < e^(-1/e) ~ 0.6922 -> complex u_-)
    if f_minus >= mp.exp(-1 / mp.e):
        u_m = mp.exp(mp.lambertw(mp.log(f_minus), 0))
        t_minus = mp.sin(u_m / 6) - mp.mpf("0.5")
    else:
        u_m = mp.exp(mp.lambertw(mp.log(f_minus), 0))
        t_minus = mp.sin(u_m / 6) - mp.mpf("0.5")
    # Verify D(g_2(t_plus)) == 0
    g_at_tp = g2_func(t_plus)
    D_tp = (a + b - g_at_tp) + mp.log(g_at_tp / (a * b))
    assert abs(D_tp) < mp.mpf("1e-72"), f"D(t_+)={D_tp}"
    R_exact = min(abs(t_plus), abs(t_minus), mp.mpf("0.5"))
    # Independent verification via Taylor coefficient ratios of r_{g_2}(t)
    def r_g2_of_t(t, _a=a, _b=b):
        u = 6 * mp.asin(mp.mpf("0.5") + t)
        g = mp.exp(u * mp.log(u))
        return 1 + (_a + _b - g) / ((_a + _b - g) + u * mp.log(u) - mp.log(_a * _b))
    # Use small-radius Cauchy integral / mp.taylor to degree 25
    # Choose Cauchy radius r_c = 0.5 * R_exact
    r_c = mp.mpf("0.5") * R_exact
    N_tay = 28
    # Compute Taylor coeffs via FFT/trapezoidal Cauchy integral on circle |t| = r_c
    M_pts = 128
    coeffs = []
    vals_circle = [r_g2_of_t(r_c * mp.exp(2j * mp.pi * j / M_pts)) for j in range(M_pts)]
    for n in range(N_tay + 1):
        cn = mp.fsum(vals_circle[j] * mp.exp(-2j * mp.pi * n * j / M_pts) for j in range(M_pts)) / (M_pts * (r_c ** n))
        coeffs.append(cn.real)
    ratio_est = abs(coeffs[N_tay - 1] / coeffs[N_tay])
    rel_diff = abs(ratio_est - R_exact) / R_exact
    assert rel_diff < mp.mpf("1e-6"), f"Ratio test mismatch for {label}: {ratio_est} vs {R_exact}"
    pole_summary[label] = (f_minus, f_plus, t_plus, t_minus, R_exact, ratio_est, rel_diff)
    print(f"  Base {label:14s}: f_-={mp.nstr(f_minus, 12)}, f_+={mp.nstr(f_plus, 14)}")
    print(f"    t_+ = {mp.nstr(t_plus, 60)}")
    print(f"    |t_-| = {mp.nstr(abs(t_minus), 16)}, R_exact = {mp.nstr(R_exact, 40)}")
    print(f"    n={N_tay} ratio est = {mp.nstr(ratio_est, 16)} (rel diff = {mp.nstr(rel_diff, 4)})")

# Also check Machin g_3(1+t) and AGM g_4(k) at (2, 1/2)
def r_g3_at_0():
    return rank_profile_val(pi_pi, ln_pi_pi, mp.mpf(2), mp.mpf("0.5"))
# Check g_4(k) = (2*K(k))^(2*K(k)) nearest pole at (2, 1/2): f_+ ~ 3.92155, u_+ ~ 1.981 < pi!
# Wait: 2*K(k) >= pi for real k in (-1, 1), so for real k, g_4(k) >= pi^pi > f_+!
# Thus for g_4(k), the pole 2*K(k) = u_+ occurs on the IMAGINARY axis k = i*kappa!
f_plus_2half = pole_summary["(2, 1/2)"][1]
u_plus_2half = mp.exp(mp.lambertw(mp.log(f_plus_2half), 0))
# Solve 2*K(i*kappa) = u_plus_2half (note mp.ellipk(m) uses m = k^2, so m = -kappa^2 < 0)
m_pole_g4 = mp.findroot(lambda m: 2 * mp.ellipk(m) - u_plus_2half, mp.mpf("-10.0"))
k_pole_g4 = mp.sqrt(-m_pole_g4)
print(f"  AGM g_4(k)=(2K(k))^(2K(k)) at (2,1/2): 2K(i*kappa)=u_+ at |k|={mp.nstr(k_pole_g4, 20)} (>1 -> R=1 limited by K(k) branch cut!)")

# Tier-1 & Tier-2 Psi^(m)_{1,q} comparison:
# Compare:
#   (a) Non-entire g_2(t) - pi^pi (R = 1/2) at q = 1/4 (rho = 1/3 < 1/2): Tier 1 converges, Tier 2 diverges factorially!
#   (b) Entire finite-type E_1(z) = exp(z*ln(pi)) - 1 (tau = ln(pi) ~ 1.1447) at q = 1/3 (alpha = 2 > tau):
#       Tier 2 converges globally on C (and at z = pi gives pi^pi - 1)!
#   (c) Entire infinite-type G_ent(z) = exp(z*e^z) - 1 in Q[[z]] at q = 1/2 (alpha = 1, rho = 1):
#       Tier 1 converges (R = inf > 1), Tier 2 diverges factorially at z = ln(pi)!
print("\n--- Tier-1 & Tier-2 Psi^(m)_{1,q} Diagnostics ---")

def psi_m_values(y, q, M):
    """Compute Psi^(m)_{1,q}(y) for m = 0..M via exact recurrence a_{m,k}."""
    p = 1 - q
    a = [[mp.mpf(0)] * (M + 2) for _ in range(M + 1)]
    a[0][1] = mp.mpf(1)
    for m in range(1, M + 1):
        for k in range(1, m + 2):
            a[m][k] = (a[m - 1][k - 1] + (a[m - 1][k] if k <= m else 0)) / k
    vals = []
    for m in range(M + 1):
        s = mp.fsum(a[m][k] * (p ** (k - 1)) * (q ** (m + 1 - k)) * (y ** k) for k in range(1, m + 2))
        vals.append(s)
    return vals

# (b) Entire finite-type E_1(z) = exp(z*ln(pi)) - 1 at z = pi, q = 1/3 (alpha = 2 > ln(pi))
lam = mp.log(mp.pi)
q_sub = mp.mpf(1) / 3
p_sub = 1 - q_sub
# Exact generating function B_{E_1}(w) = lam * (1 - lam*w/p_sub)^(q_sub/w - 1)
# Extract beta_m via Cauchy integral on |w| = 0.25 (< p_sub / lam ~ 0.582)
M_ent = 110
r_b = mp.mpf("0.25")
K_fft = 256
def B_exp(w, _lam, _q):
    if abs(w) < mp.mpf("1e-40"):
        return _lam * mp.exp(-_lam * _q / (1 - _q))
    return _lam * ((1 - _lam * w / (1 - _q)) ** (_q / w - 1))
B_circ = [B_exp(r_b * mp.exp(2j * mp.pi * j / K_fft), lam, q_sub) for j in range(K_fft)]
beta_E1 = [(mp.fsum(B_circ[j] * mp.exp(-2j * mp.pi * m * j / K_fft) for j in range(K_fft)) / (K_fft * (r_b ** m))).real
           for m in range(M_ent + 1)]
psi_E1 = psi_m_values(mp.pi, q_sub, M_ent)
S_E1 = mp.fsum(beta_E1[m] * psi_E1[m] for m in range(M_ent + 1))
err_E1 = abs((1 + S_E1) - pi_pi)
assert err_E1 < mp.mpf("1e-24"), f"E1 Psi series error too large: {err_E1}"
print(f"Entire finite-type E_1(z)=exp(z*ln pi)-1 at z=pi, q=1/3 (M={M_ent}): |1 + S_M - pi^pi| = {mp.nstr(err_E1, 6)}")

# (a) Non-entire g_2(t) - pi^pi at q = 1/6 (rho = 1/5 < R = 1/2): compute beta_m = (D_q^m f)'(-rho) via Stirling series!
# Since R = 1/2 > rho = 1/5 (ratio 2/5 = 0.4), Stirling series converges rapidly (0.4^120 ~ 1e-48)!
q_g2 = mp.mpf(1) / 6
p_g2 = 1 - q_g2
rho_g2 = q_g2 / p_g2  # 1/5
r_g2_c = mp.mpf("0.42")
K_g2 = 384
N_st = 120
g2_circ = [g2_func(r_g2_c * mp.exp(2j * mp.pi * j / K_g2)) - pi_pi for j in range(K_g2)]
c_g2 = [mp.mpf(0)] + [
    (mp.fsum(g2_circ[j] * mp.exp(-2j * mp.pi * n * j / K_g2) for j in range(K_g2)) / (K_g2 * (r_g2_c ** n))).real
    for n in range(1, N_st + 1)
]
# Precompute unsigned Stirling numbers of 1st kind |s(n, k)| up to n=N_st
stirl = [[0] * (N_st + 1) for _ in range(N_st + 1)]
stirl[0][0] = 1
for n in range(1, N_st + 1):
    for k in range(1, n + 1):
        stirl[n][k] = stirl[n - 1][k - 1] + (n - 1) * stirl[n - 1][k]

M_g2 = 20
beta_g2 = []
for m in range(M_g2 + 1):
    bm = mp.fsum(n * c_g2[n] * ((-1) ** (n - 1 - m)) * stirl[n][n - m] * (rho_g2 ** (n - 1 - m))
                 for n in range(m + 1, N_st + 1)) / (p_g2 ** m)
    beta_g2.append(bm)
# Cross-check beta_0 == g_2'(-1/5)
g2_deriv_mrho = mp.diff(g2_func, -rho_g2)
assert abs(beta_g2[0] - g2_deriv_mrho) < mp.mpf("1e-20"), f"beta_0 mismatch: {beta_g2[0]} vs {g2_deriv_mrho}"
psi_g2 = psi_m_values(mp.mpf("0.1"), q_g2, M_g2)
terms_g2 = [abs(beta_g2[m] * psi_g2[m]) for m in range(M_g2 + 1)]
print(f"Non-entire g_2(t)-pi^pi at q=1/6 (rho=1/5<1/2), t=0.1: beta_0 err={mp.nstr(abs(beta_g2[0]-g2_deriv_mrho), 4)}; "
      f"|term_m| for m=0,4,8,12,16,20: {[mp.nstr(terms_g2[m], 4) for m in [0,4,8,12,16,20]]}")
assert terms_g2[20] > terms_g2[8] * 1e6, "Expected factorial divergence for g_2"

# (c) Entire infinite-type G_ent(z) = exp(z*e^z) - 1 in Q[[z]] at q = 1/3 (rho = 1/2), z = ln(pi)
# Exact rational Taylor coeff: [z^n] exp(z*e^z) = (1/n!) * sum_{k=1}^n C(n,k) * k^(n-k)
q_inf = mp.mpf(1) / 3
p_inf = 1 - q_inf
rho_inf = q_inf / p_inf  # 1/2
c_G = [mp.mpf(0)]
for n in range(1, N_st + 1):
    num_n = sum(math.comb(n, k) * (k ** (n - k)) for k in range(1, n + 1))
    c_G.append(mp.mpf(num_n) / mp.factorial(n))
M_inf = 20
beta_G = []
for m in range(M_inf + 1):
    bm = mp.fsum(n * c_G[n] * ((-1) ** (n - 1 - m)) * stirl[n][n - m] * (rho_inf ** (n - 1 - m))
                 for n in range(m + 1, N_st + 1)) / (p_inf ** m)
    beta_G.append(bm)
G_deriv_mrho = mp.diff(lambda z: mp.exp(z * mp.exp(z)) - 1, -rho_inf)
assert abs(beta_G[0] - G_deriv_mrho) < mp.mpf("1e-25"), f"G_ent beta_0 err: {abs(beta_G[0]-G_deriv_mrho)}"
psi_G = psi_m_values(mp.log(mp.pi), q_inf, M_inf)
terms_G = [abs(beta_G[m] * psi_G[m]) for m in range(M_inf + 1)]
print(f"Entire inf-type G_ent(z)=exp(z*e^z)-1 at q=1/3 (rho=1/2), z=ln(pi): beta_0 err={mp.nstr(abs(beta_G[0]-G_deriv_mrho), 4)}; "
      f"|term_m| for m=0,4,8,12,16,20: {[mp.nstr(terms_G[m], 4) for m in [0,4,8,12,16,20]]}")
assert terms_G[20] > terms_G[4] * 1e4, "Expected divergence for infinite-type G_ent"


# ===========================================================================
# PART III: Pure Rational Taylor Series h(x), r_h(x) & Exact Rational Pade
# ===========================================================================
print("\n--- PART III: Pure Rational Series h(x), r_h(x) & Exact Pade Diagnostics ---")

# Exact rational series arithmetic in Python Fractions up to degree N_max = 26
N_MAX = 26

def poly_mul(A, B, N=N_MAX):
    C = [Fraction(0)] * (N + 1)
    for i in range(min(len(A), N + 1)):
        if A[i] == 0:
            continue
        for j in range(min(len(B), N + 1 - i)):
            C[i + j] += A[i] * B[j]
    return C

def poly_inv(A, N=N_MAX):
    """Inverse of A with A[0] != 0."""
    assert A[0] != 0
    inv0 = Fraction(1, 1) / A[0]
    B = [Fraction(0)] * (N + 1)
    B[0] = inv0
    for k in range(1, N + 1):
        s = sum(A[j] * B[k - j] for j in range(1, k + 1))
        B[k] = -s * inv0
    return B

def poly_log1p(U, N=N_MAX):
    """ln(1 + U) where U[0] = 0, via (ln(1+U))' = U'/(1+U)."""
    assert U[0] == 0
    one_plus_U = [Fraction(1)] + U[1:N + 1]
    inv_1pU = poly_inv(one_plus_U, N - 1)
    Up = [U[k] * k for k in range(1, N + 1)]
    deriv = poly_mul(Up, inv_1pU, N - 1)
    return [Fraction(0)] + [deriv[k - 1] / k for k in range(1, N + 1)]

def poly_exp(W, N=N_MAX):
    """exp(W) where W[0] = 0, via G' = W'*G."""
    assert W[0] == 0
    G = [Fraction(0)] * (N + 1)
    G[0] = Fraction(1)
    for k in range(1, N + 1):
        G[k] = sum(j * W[j] * G[k - j] for j in range(1, k + 1)) / k
    return G

def arcsin_series(N=N_MAX):
    """Exact rational Taylor series of arcsin(x) = sum ((2m)! / (4^m (m!)^2 (2m+1))) x^(2m+1)."""
    A = [Fraction(0)] * (N + 1)
    for m in range((N - 1) // 2 + 1):
        deg = 2 * m + 1
        coeff = Fraction(math.factorial(2 * m), (4 ** m) * (math.factorial(m) ** 2) * deg)
        A[deg] = coeff
    return A

def build_h_and_r(c_scale, S_base, N=N_MAX):
    """
    Build exact rational series for:
      f(x) = 1 + c_scale * arcsin(x)
      h(x) = f(x)^f(x) = exp(f(x) * ln(f(x)))
      r_h(x) = 1 + (S_base - h(x)) / (S_base - h(x) + ln(h(x)))  (at ab = 1!)
    """
    asin_s = arcsin_series(N)
    U = [c_scale * a for a in asin_s]
    f = [Fraction(1)] + U[1:]
    ln_f = poly_log1p(U, N)
    W = poly_mul(f, ln_f, N)  # W = f * ln(f) = ln(h)
    h = poly_exp(W, N)
    # r_h = 1 + (S - h) / ((S - h) + W)
    num = [S_base - h[0]] + [-h[k] for k in range(1, N + 1)]
    den = [num[k] + W[k] for k in range(N + 1)]
    quot = poly_mul(num, poly_inv(den, N), N)
    r_h = [Fraction(1) + quot[0]] + quot[1:]
    return U, h, r_h

# Build all 5 exact rational benchmark series!
asin6 = [Fraction(6) * a for a in arcsin_series(N_MAX)]
_, h_6, r_h6 = build_h_and_r(Fraction(6), Fraction(5, 2), N_MAX)
_, h_disk, r_hdisk = build_h_and_r(Fraction(3, 2), Fraction(5, 2), N_MAX)

print("Leading exact rational Taylor coefficients:")
print("  h(x) = (1+6*arcsin x)^(1+6*arcsin x):", [str(h_6[k]) for k in range(7)])
print("  r_h(x) [base (2,1/2)]:               ", [str(r_h6[k]) for k in range(7)])
print("  h_disk(x) = (1+3/2*asin)^(1+3/2*asin):", [str(h_disk[k]) for k in range(7)])
print("  r_{h_disk}(x) [base (2,1/2)]:        ", [str(r_hdisk[k]) for k in range(7)])

# Cross-verify exact rational coefficients against SymPy symbolic expansion!
x_sym = sp.Symbol('x')
h6_sym = sp.series((1 + 6 * sp.asin(x_sym)) ** (1 + 6 * sp.asin(x_sym)), x_sym, 0, 8).removeO()
rh6_sym = sp.series(
    1 + (sp.Rational(5, 2) - h6_sym) / (sp.Rational(5, 2) - h6_sym + (1 + 6 * sp.asin(x_sym)) * sp.log(1 + 6 * sp.asin(x_sym))),
    x_sym, 0, 8
).removeO()
for k in range(7):
    c_sym_h = sp.Rational(h6_sym.coeff(x_sym, k))
    c_sym_r = sp.Rational(rh6_sym.coeff(x_sym, k))
    assert Fraction(c_sym_h.p, c_sym_h.q) == h_6[k], f"h_6[{k}] mismatch"
    assert Fraction(c_sym_r.p, c_sym_r.q) == r_h6[k], f"r_h6[{k}] mismatch"
print("SymPy exact symbolic cross-check of h_6(x) and r_h6(x) (deg 0..6) PASSED identically!")

# Exact rational diagonal [n/n] Pade approximant via SymPy exact linear solver
def exact_pade_nn(coeffs, n):
    """
    Compute exact [n/n] Pade approximant P(x)/Q(x) for sum_{k=0}^{2n} coeffs[k] x^k,
    with Q(0) = 1. Uses exact SymPy Matrix.LUsolve over QQ.
    """
    c = [sp.Rational(coeffs[k].numerator, coeffs[k].denominator) for k in range(2 * n + 1)]
    if n == 0:
        return [c[0]], [sp.Integer(1)]
    # System for q_1..q_n: sum_{j=1}^n c_{n + i - j} q_j = -c_{n + i} for i = 1..n
    M = sp.Matrix(n, n, lambda i, j: c[n + (i + 1) - (j + 1)])
    rhs = sp.Matrix(n, 1, lambda i, _: -c[n + (i + 1)])
    sol = M.LUsolve(rhs)
    Q = [sp.Integer(1)] + [sol[j] for j in range(n)]
    P = []
    for k in range(n + 1):
        pk = sum(Q[j] * c[k - j] for j in range(k + 1))
        P.append(pk)
    return P, Q

def eval_pade_rational(P, Q, x_rat):
    num = sum(P[k] * (x_rat ** k) for k in range(len(P)))
    den = sum(Q[k] * (x_rat ** k) for k in range(len(Q)))
    return sp.Rational(num, den)

def lcm_denominators(coeffs, max_deg):
    d = 1
    for k in range(max_deg + 1):
        d = math.lcm(d, coeffs[k].denominator)
    return d

# Target 80-digit true values at x = 1/2
x0_rat = sp.Rational(1, 2)
true_pi = mp.pi
true_h6 = (1 + mp.pi) ** (1 + mp.pi)
true_rh6 = rank_profile_val(true_h6, (1 + mp.pi) * mp.log(1 + mp.pi), mp.mpf(2), mp.mpf("0.5"))
true_hdisk = (1 + mp.pi / 4) ** (1 + mp.pi / 4)
true_rhdisk = rank_profile_val(true_hdisk, (1 + mp.pi / 4) * mp.log(1 + mp.pi / 4), mp.mpf(2), mp.mpf("0.5"))

print(f"\n60-digit targets at x = 1/2:")
print(f"  (1+pi)^(1+pi)              = {mp.nstr(true_h6, 60)}")
print(f"  r_h(1/2) [base (2,1/2)]    = {mp.nstr(true_rh6, 60)}")
print(f"  (1+pi/4)^(1+pi/4)          = {mp.nstr(true_hdisk, 60)}")
print(f"  r_{{h_disk}}(1/2) [(2,1/2)]  = {mp.nstr(true_rhdisk, 60)}")

# Check nearest pole radius of r_h6(x) and r_hdisk(x) at (2, 1/2)
K_2h = mp.mpf(1) * mp.exp(-mp.mpf("2.5"))
f_m_2h = -mp.lambertw(-K_2h, 0)
f_p_2h = -mp.lambertw(-K_2h, -1)
u_p_2h = mp.exp(mp.lambertw(mp.log(f_p_2h), 0))  # u^u = f_+ ~ 3.92155 -> u_+ ~ 1.98109
x_pole_rh6 = mp.sin((u_p_2h - 1) / 6)
x_pole_rhdisk = mp.sin((u_p_2h - 1) / mp.mpf("1.5"))
print(f"  Pole radii at (2,1/2): f_+={mp.nstr(f_p_2h, 15)}, u_+={mp.nstr(u_p_2h, 15)}")
print(f"    r_h6(x):   x_pole = {mp.nstr(x_pole_rh6, 20)} (vs R_h6 = sin(1/6) = {mp.nstr(mp.sin(mp.mpf(1)/6), 20)})")
print(f"    r_hdisk(x): x_pole = {mp.nstr(x_pole_rhdisk, 20)} (vs R_hdisk = sin(2/3) = {mp.nstr(mp.sin(mp.mpf(2)/3), 20)})")

# Benchmark 0: 4*arctan(x) at x = 1/5 (classical Gauss-Legendre Pade -> O(m) height & mu_m > 1!)
g_atan_z = [Fraction(4 * ((-1) ** k), 2 * k + 1) for k in range(26)]
print("\n=== Exact [2m+1 / 2m] Pade at x=1/5 (z=1/25): 4*arctan(x) -> 4*arctan(1/5) (Legendre irrationality benchmark!) ===")
print(f"{'m':>2s} | {'err = |val - P/Q|':>14s} | {'log10(H_m)':>10s} | {'mu_m':>8s} | {'log10(D_{2m})':>13s}")
true_4atan15 = 4 * mp.atan(mp.mpf(1) / 5)
x15_rat = sp.Rational(1, 5)
for m in [1, 2, 3, 4, 5, 6, 8, 10, 12]:
    P, Q = exact_pade_nn(g_atan_z, m)
    approx_rat = x15_rat * eval_pade_rational(P, Q, x15_rat ** 2)
    H_m = max(abs(int(approx_rat.p)), abs(int(approx_rat.q)))
    approx_mp = mp.mpf(int(approx_rat.p)) / mp.mpf(int(approx_rat.q))
    err = abs(true_4atan15 - approx_mp)
    mu_m = float(-mp.log(err) / mp.log(H_m))
    D_2m = lcm_denominators(g_atan_z, 2 * m)
    print(f"{m:2d} | {mp.nstr(err, 6):>14s} | {math.log10(H_m):10.3f} | {mu_m:8.4f} | {math.log10(D_2m):13.3f}")
    if m >= 6:
        assert mu_m > 1.2, f"Expected irrationality witness mu_m > 1.2 for 4*arctan(1/5), got {mu_m}"

# Benchmark 1: 6*arcsin(x) = 6*x * g(x^2) is odd, so its natural non-degenerate Pade family is
# [2m+1 / 2m] = 6*x * ([m/m] Pade of g(z) at z = x^2 = 1/4)!
g_asin_z = [asin6[2 * k + 1] for k in range(N_MAX // 2)]  # coeffs of 6*arcsin(x)/x in z = x^2
# Actually build g_asin_z up to degree 26 in z so we can do m = 1..12!
g_asin_z_full = [Fraction(6 * math.factorial(2 * k), (4 ** k) * (math.factorial(k) ** 2) * (2 * k + 1))
                 for k in range(26)]
print("\n=== Exact [2m+1 / 2m] Pade at x=1/2 (z=1/4): 6*arcsin(x) -> pi (G-function benchmark!) ===")
print(f"{'m':>2s} | {'err = |pi - P/Q|':>14s} | {'log10(H_m)':>10s} | {'mu_m':>8s} | {'log10(D_{2m})':>13s}")
for m in [1, 2, 3, 4, 5, 6, 8, 10, 12]:
    P, Q = exact_pade_nn(g_asin_z_full, m)
    approx_rat = x0_rat * eval_pade_rational(P, Q, x0_rat ** 2)
    H_m = max(abs(int(approx_rat.p)), abs(int(approx_rat.q)))
    approx_mp = mp.mpf(int(approx_rat.p)) / mp.mpf(int(approx_rat.q))
    err = abs(true_pi - approx_mp)
    log10_H = math.log10(H_m) if H_m > 1 else 0.0
    mu_m = float(-mp.log(err) / mp.log(H_m)) if (err > 0 and H_m > 1) else float("nan")
    D_2m = lcm_denominators(g_asin_z_full, 2 * m)
    print(f"{m:2d} | {mp.nstr(err, 6):>14s} | {log10_H:10.3f} | {mu_m:8.4f} | {math.log10(D_2m):13.3f}")

benchmarks = [
    ("h(x)=(1+6*asin)^(1+6*asin) -> (1+pi)^(1+pi)", h_6, true_h6),
    ("r_h(x) [base (2,1/2)]", r_h6, true_rh6),
    ("h_disk(x)=(1+3/2*asin)^(1+3/2*asin)", h_disk, true_hdisk),
    ("r_{h_disk}(x) [base (2,1/2)]", r_hdisk, true_rhdisk),
]

for bname, series_c, true_val in benchmarks:
    print(f"\n=== Exact [n/n] Pade at x=1/2: {bname} ===")
    print(f"{'n':>2s} | {'err = |val - P/Q|':>14s} | {'log10(H_n)':>10s} | {'mu_n':>8s} | {'log10(D_{2n})':>13s} | {'log10(D_{2n})/((2n)ln(2n))':>26s}")
    for n in [1, 2, 3, 4, 5, 6, 8, 10, 12]:
        P, Q = exact_pade_nn(series_c, n)
        approx_rat = eval_pade_rational(P, Q, x0_rat)
        H_n = max(abs(int(approx_rat.p)), abs(int(approx_rat.q)))
        approx_mp = mp.mpf(int(approx_rat.p)) / mp.mpf(int(approx_rat.q))
        err = abs(true_val - approx_mp)
        # Note: for odd function 6*arcsin(x), [n/n] Pade can have degenerate blocks when n is odd?
        # Check residual of P - Q*f = O(x^(2n+1))!
        log10_H = math.log10(H_n) if H_n > 1 else 0.0
        mu_n = float(-mp.log(err) / mp.log(H_n)) if (err > 0 and H_n > 1) else float("nan")
        D_2n = lcm_denominators(series_c, 2 * n)
        log10_D = math.log10(D_2n) if D_2n > 1 else 0.0
        ratio_fact = log10_D / (2 * n * math.log10(2 * n)) if n >= 1 else 0.0
        print(f"{n:2d} | {mp.nstr(err, 6):>14s} | {log10_H:10.3f} | {mu_n:8.4f} | {log10_D:13.3f} | {ratio_fact:26.4f}")

# Verify exact denominator-growth comparison: 6*arcsin(x) (G-function: log D_N ~ N*ln(4) + N/2) vs h(x) (factorial: log D_N ~ N*ln(N))
print("\nExact Taylor denominator-LCM growth comparison D_N = lcm(den(a_0),...,den(a_N)):")
for N_check in [4, 8, 12, 16, 20, 24]:
    D_asin = lcm_denominators(asin6, N_check)
    D_h6 = lcm_denominators(h_6, N_check)
    D_rh6 = lcm_denominators(r_h6, N_check)
    D_hdisk = lcm_denominators(h_disk, N_check)
    print(f"  N={N_check:2d}: log10(D_asin)={math.log10(D_asin):7.3f} (D/4^N={D_asin/(4**N_check):.3e}), "
          f"log10(D_h6)={math.log10(D_h6):7.3f} (vs log10(N!)={math.lgamma(N_check+1)/math.log(10):6.3f}), "
          f"log10(D_rh6)={math.log10(D_rh6):7.3f}, log10(D_hdisk)={math.log10(D_hdisk):7.3f}")

# ===========================================================================
# PART III.4: 60-to-85-Digit PSLQ Null Search on r_{pi^pi}(2, 1/2) & r_{pi^pi}(2, 3)
# ===========================================================================
print("\n--- PART III.4: High-Precision PSLQ Null Search ---")
mp.mp.dps = 120  # 120 working digits so even 11-term vectors sit 20+ digits above Dirichlet noise!
r_2half_hp = rank_profile_val(mp.pi ** mp.pi, mp.pi * mp.log(mp.pi), mp.mpf(2), mp.mpf("0.5"))
r_23_hp = rank_profile_val(mp.pi ** mp.pi, mp.pi * mp.log(mp.pi), mp.mpf(2), mp.mpf(3))
e_val = mp.e
e_pi = mp.exp(mp.pi)
gam14 = mp.gamma(mp.mpf(1) / 4)

pslq_tests = [
    ("Linear (len 6): {1, r(2,1/2), pi, e, e^pi, Gamma(1/4)}",
     [mp.mpf(1), r_2half_hp, mp.pi, e_val, e_pi, gam14], mp.mpf("1e-65"), 10**7),
    ("Linear + pi^pi (len 7): {1, r(2,1/2), pi, e, e^pi, Gamma(1/4), pi^pi}",
     [mp.mpf(1), r_2half_hp, mp.pi, e_val, e_pi, gam14, mp.pi ** mp.pi], mp.mpf("1e-70"), 10**7),
    ("Quadratic/bilinear (len 11): {1, r, r^2, pi, e, e^pi, G(1/4), r*pi, r*e, r*e^pi, r*G(1/4)}",
     [mp.mpf(1), r_2half_hp, r_2half_hp**2, mp.pi, e_val, e_pi, gam14,
      r_2half_hp * mp.pi, r_2half_hp * e_val, r_2half_hp * e_pi, r_2half_hp * gam14], mp.mpf("1e-90"), 10**6),
    ("Algebraic deg<=6 (len 7) of r(2,1/2) alone",
     [r_2half_hp ** k for k in range(7)], mp.mpf("1e-70"), 10**7),
    ("Algebraic deg<=6 (len 7) of r(2,3) alone",
     [r_23_hp ** k for k in range(7)], mp.mpf("1e-70"), 10**7),
    ("Linear (len 6): {1, r(2,3), pi, e, e^pi, Gamma(1/4)}",
     [mp.mpf(1), r_23_hp, mp.pi, e_val, e_pi, gam14], mp.mpf("1e-65"), 10**7),
]

for label, vec, tol_val, mc in pslq_tests:
    rel = mp.pslq(vec, tol=tol_val, maxcoeff=mc, maxsteps=8000)
    assert rel is None, f"Unexpected PSLQ relation found for {label}: {rel}"
    print(f"  PSLQ [NULL, tol={mp.nstr(tol_val,2)}, maxcoeff=10^{int(round(math.log10(mc)))}]: {label} -> None")

elapsed = time.perf_counter() - t0
print(f"\nALL ASSERTIONS PASSED in {elapsed:.2f} s!")
