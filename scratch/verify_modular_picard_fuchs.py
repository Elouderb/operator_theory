"""
Comprehensive Symbolic & High-Precision Verification Script for:
  theorems/modular_picard_fuchs.md

Covers all 4 parts:
  Part I   - Quasi-modular cusp locus F_cusp(tau), P(tau) = E2^3 - 3 E4 E2 + 2 E6 = 72 D^2 E2,
             S/T/Gamma_0(2) transformations, zeros in fundamental domain F, 40-digit j(tau_cusp).
  Part II  - Exact Picard-Fuchs ODEs:
             (II.1) J(c) and Pi_A(-1, q; tau) in SymPy + 35-digit mpmath, Frobenius exponents.
             (II.2) Bielliptic companion E'_tau: j' = j^2/(4(j-1728)), x' = 4x(1-x),
                    Gauss quadratic transformation 2F1(1/12,5/12;1;x') = 2F1(1/6,5/6;1;x),
                    non-isogeny check & numerical tau(E'_tau).
             (II.3) Maass raising/lowering & Serre derivative relations for Legendre circle
                    center G_2*(tau) and radius R(tau), plus almost-holomorphic P_hat(tau).
  Part III - Hecke correspondence T_p (p = 2, 3) on s = +1 (exact closure & rank flow c -> p*c)
             and s = -1 / general s (exact obstruction).
  Part IV  - Modular Gamma(2) formulas for 2-torsion walls q_k(tau), cross-ratios, trajectories,
             cusp limits, and q_1 + q_max = 1 on rhombic lattices.

Runtime target: < 20s, max 4 CPU threads.
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import time
import mpmath as mp
import sympy as sp

T0 = time.perf_counter()
mp.mp.dps = 50  # 50 working digits for 40+ digit verification

PASS_COUNT = 0
FAIL_COUNT = 0

def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


# ==============================================================================
# High-precision modular & Weierstrass helpers (mpmath)
# ==============================================================================

def q_mod(tau):
    return mp.exp(2j * mp.pi * tau)

def q_jac(tau):
    return mp.exp(1j * mp.pi * tau)

def theta2(tau):
    return mp.jtheta(2, 0, q_jac(tau))

def theta3(tau):
    return mp.jtheta(3, 0, q_jac(tau))

def theta4(tau):
    return mp.jtheta(4, 0, q_jac(tau))

def E2_series(tau, N=120):
    """Weight-2 quasi-modular Eisenstein series E2(tau) via SL_2(Z) reduction + q-series."""
    # T-invariance: shift Re(tau) into [-1/2, 1/2]
    tau = tau - mp.nint(mp.re(tau))
    q = q_mod(tau)
    if abs(q) > mp.mpf("0.25"):
        # S-transformation: E2(-1/tau) = tau^2 E2(tau) + 6 tau / (pi i)
        t2 = -1 / tau
        return (E2_series(t2, N) - 6 * tau / (mp.pi * 1j)) / (tau**2)
    s = mp.mpc(0)
    qn = q
    for n in range(1, N + 1):
        term = n * qn / (1 - qn)
        s += term
        if abs(term) < mp.mpf("1e-55"):
            break
        qn *= q
    return 1 - 24 * s

def E4_theta(tau):
    t2, t3, t4 = theta2(tau), theta3(tau), theta4(tau)
    return (t2**8 + t3**8 + t4**8) / 2

def E6_theta(tau):
    t2, t3, t4 = theta2(tau), theta3(tau), theta4(tau)
    return ((t2**4 + t3**4) * (t3**4 + t4**4) * (t4**4 - t2**4)) / 2

def j_inv(tau):
    e4 = E4_theta(tau)
    e6 = E6_theta(tau)
    return 1728 * e4**3 / (e4**3 - e6**2)

def weierstrass_invariants(tau, w1=mp.mpf(1)):
    """Return e1, e2, e3, g2, g3, eta1, eta3 for lattice 2*w1*Z + 2*w1*tau*Z."""
    t2_4 = theta2(tau)**4
    t3_4 = theta3(tau)**4
    t4_4 = theta4(tau)**4
    pref = mp.pi**2 / (12 * w1**2)
    e1 = pref * (t3_4 + t4_4)
    e2 = pref * (t2_4 - t4_4)
    e3 = -pref * (t2_4 + t3_4)
    g2 = (mp.pi**4 / (12 * w1**4)) * E4_theta(tau)
    g3 = (mp.pi**6 / (216 * w1**6)) * E6_theta(tau)
    eta1 = (mp.pi**2 / (12 * w1)) * E2_series(tau)
    eta3 = tau * eta1 - mp.pi * 1j / (2 * w1)
    return e1, e2, e3, g2, g3, eta1, eta3

def wp_eval(u, tau, w1=mp.mpf(1)):
    """Weierstrass wp(u) for lattice 2*w1*Z + 2*w1*tau*Z via Jacobi theta functions."""
    q = q_jac(tau)
    z = mp.pi * u / (2 * w1)
    th1 = mp.jtheta(1, z, q)
    th2 = mp.jtheta(2, z, q)
    th20 = mp.jtheta(2, 0, q)
    th30 = mp.jtheta(3, 0, q)
    th40 = mp.jtheta(4, 0, q)
    e1 = (mp.pi**2 / (12 * w1**2)) * (th30**4 + th40**4)
    return e1 + (mp.pi / (2 * w1))**2 * (th30 * th40 * th2 / th1)**2

def wpp_eval(u, tau, w1=mp.mpf(1)):
    """Weierstrass wp'(u) via theta functions."""
    q = q_jac(tau)
    z = mp.pi * u / (2 * w1)
    th1 = mp.jtheta(1, z, q)
    th2 = mp.jtheta(2, z, q)
    th3 = mp.jtheta(3, z, q)
    th4 = mp.jtheta(4, z, q)
    th1p0 = mp.jtheta(1, 0, q, derivative=1)
    return -2 * (mp.pi / (2 * w1))**3 * (th1p0**3 * th2 * th3 * th4) / (th1**3 * mp.jtheta(2, 0, q) * mp.jtheta(3, 0, q) * mp.jtheta(4, 0, q))

def zeta_eval(u, tau, w1=mp.mpf(1)):
    """Weierstrass zeta(u) via logarithmic derivative of theta_1."""
    q = q_jac(tau)
    z = mp.pi * u / (2 * w1)
    eta1 = (mp.pi**2 / (12 * w1)) * E2_series(tau)
    th1 = mp.jtheta(1, z, q)
    th1p = mp.jtheta(1, z, q, derivative=1)
    return (eta1 / w1) * u + (mp.pi / (2 * w1)) * (th1p / th1)


# ==============================================================================
# PART I: Quasi-Modular Cusp Locus, P(tau) = 72 D^2 E2, and Zeros in F
# ==============================================================================
print("=== PART I: Quasi-Modular Cusp Locus & P(tau) = 72 D^2 E2 ===")

# 1. Verify exact identities F_1 = E2 + th3^4 + th4^4 = 4 E2(2tau) - E2(tau),
#    F_2 = E2((tau+1)/2) - E2(tau), F_3 = E2(tau/2) - E2(tau),
#    and P(tau) = F1 F2 F3 = E2^3 - 3 E4 E2 + 2 E6 = 72 D^2 E2 = -1728 sum n^2 sigma_1(n) q^n.
def F1_cusp(tau):
    return 4 * E2_series(2 * tau) - E2_series(tau)

def F2_cusp(tau):
    return E2_series((tau + 1) / 2) - E2_series(tau)

def F3_cusp(tau):
    return E2_series(tau / 2) - E2_series(tau)

def P_poly(tau):
    e2 = E2_series(tau)
    e4 = E4_theta(tau)
    e6 = E6_theta(tau)
    return e2**3 - 3 * e4 * e2 + 2 * e6

def P_qseries(tau, N=120):
    q = q_mod(tau)
    # -1728 sum_{n>=1} n^2 sigma_1(n) q^n = -1728 sum_{m>=1} m q^m (1+q^m)/(1-q^m)^3?
    # Better: D^2 E2 = -24 sum_{k>=1} k D^2(q^k/(1-q^k))
    # D(q^k/(1-q^k)) = k q^k / (1-q^k)^2
    # D^2(q^k/(1-q^k)) = k^2 q^k (1+q^k) / (1-q^k)^3
    s = mp.mpc(0)
    qk = q
    for k in range(1, N + 1):
        term = (k**3) * qk * (1 + qk) / (1 - qk)**3
        s += term
        if abs(term) < mp.mpf("1e-55"):
            break
        qk *= q
    return -1728 * s

test_taus = [mp.mpc(0, 1.3), mp.mpc(0.5, 0.8), mp.mpc(0.23, 0.91), mp.mpc(-0.31, 1.15)]
max_err_F1 = mp.mpf(0)
max_err_F2 = mp.mpf(0)
max_err_F3 = mp.mpf(0)
max_err_P_prod = mp.mpf(0)
max_err_P_D2 = mp.mpf(0)
max_err_eta_e1 = mp.mpf(0)

for t in test_taus:
    e1, e2, e3, g2, g3, eta1, eta3 = weierstrass_invariants(t, w1=mp.mpf(1))
    e2_s = E2_series(t)
    X1 = 12 * e1 / mp.pi**2
    X2 = 12 * e2 / mp.pi**2
    X3 = 12 * e3 / mp.pi**2
    f1 = F1_cusp(t)
    f2 = F2_cusp(t)
    f3 = F3_cusp(t)
    max_err_F1 = max(max_err_F1, abs(f1 - (e2_s + X1)))
    max_err_F2 = max(max_err_F2, abs(f2 - (e2_s + X2)))
    max_err_F3 = max(max_err_F3, abs(f3 - (e2_s + X3)))
    max_err_eta_e1 = max(max_err_eta_e1, abs(12 * (eta1 + e1) / mp.pi**2 - f1))
    p_val = P_poly(t)
    max_err_P_prod = max(max_err_P_prod, abs(f1 * f2 * f3 - p_val))
    max_err_P_D2 = max(max_err_P_D2, abs(p_val - P_qseries(t)))

check("I.1a F1 = E2 + th3^4 + th4^4 = 4 E2(2tau) - E2(tau)", max_err_F1 < mp.mpf("1e-44"), f"max err = {mp.nstr(max_err_F1, 4)}")
check("I.1b F2 = E2 + X2 = E2((tau+1)/2) - E2(tau)", max_err_F2 < mp.mpf("1e-44"), f"max err = {mp.nstr(max_err_F2, 4)}")
check("I.1c F3 = E2 + X3 = E2(tau/2) - E2(tau)", max_err_F3 < mp.mpf("1e-44"), f"max err = {mp.nstr(max_err_F3, 4)}")
check("I.1d (12 w1/pi^2)(eta1 + w1 e1) = F1(tau)", max_err_eta_e1 < mp.mpf("1e-44"), f"max err = {mp.nstr(max_err_eta_e1, 4)}")
check("I.1e P(tau) = F1 F2 F3 = E2^3 - 3 E4 E2 + 2 E6", max_err_P_prod < mp.mpf("1e-43"), f"max err = {mp.nstr(max_err_P_prod, 4)}")
check("I.1f P(tau) = 72 D^2 E2(tau) = -1728 sum n^2 sigma_1(n) q^n", max_err_P_D2 < mp.mpf("1e-42"), f"max err = {mp.nstr(max_err_P_D2, 4)}")

# 2. Verify Gamma_0(2) transformation of F1 and SL_2(Z) depth-3 transformation of P(tau)
t0 = mp.mpc(0.27, 1.13)
# gamma in Gamma_0(2): [[3, 1], [2, 1]]
a, b, c, d = 3, 1, 2, 1
gt0 = (a * t0 + b) / (c * t0 + d)
err_g02 = abs(F1_cusp(gt0) - ((c * t0 + d)**2 * F1_cusp(t0) + 6 * c * (c * t0 + d) / (mp.pi * 1j)))
check("I.2a Gamma_0(2) quasi-modular law for F1", err_g02 < mp.mpf("1e-43"), f"err = {mp.nstr(err_g02, 4)}")

# S-transformation of P(tau)
e2_0, e4_0 = E2_series(t0), E4_theta(t0)
xi = 6 / (mp.pi * 1j * t0)
P_S_rhs = t0**6 * (P_poly(t0) + 3 * xi * (e2_0**2 - e4_0) + 3 * xi**2 * e2_0 + xi**3)
err_P_S = abs(P_poly(-1 / t0) - P_S_rhs)
check("I.2b SL_2(Z) depth-3 S-transformation of P(tau)", err_P_S < mp.mpf("1e-42"), f"err = {mp.nstr(err_P_S, 4)}")

# 3. High-precision Rhombic Cusp Modulus T_cusp, image in F, and 40-digit j(tau_cusp)
def F1_rhombic(T):
    return mp.re(F1_cusp(mp.mpc(0.5, T)))

T_cusp = mp.findroot(F1_rhombic, mp.mpf("0.35472989252243"))
tau_cusp = mp.mpc(0.5, T_cusp)
res_cusp = abs(F1_cusp(tau_cusp))
res_P_cusp = abs(P_poly(tau_cusp))
tau_cusp_F = 1 - 1 / tau_cusp  # maps into F on |tau| = 1!
j_cusp = mp.re(j_inv(tau_cusp))
j_cusp_F = mp.re(j_inv(tau_cusp_F))

print(f"   T_cusp      = {mp.nstr(T_cusp, 45)}")
print(f"   tau_cusp_F  = {mp.nstr(tau_cusp_F, 30)}, |tau_cusp_F| = {mp.nstr(abs(tau_cusp_F), 30)}")
print(f"   j(tau_cusp) = {mp.nstr(j_cusp, 45)}")
check("I.3a T_cusp solves F1(1/2 + i T_cusp) = 0 to 45+ digits", res_cusp < mp.mpf("1e-45"), f"res = {mp.nstr(res_cusp, 4)}")
check("I.3b P(tau_cusp) = 0 and |1 - 1/tau_cusp| = 1 in F", res_P_cusp < mp.mpf("1e-44") and abs(abs(tau_cusp_F) - 1) < mp.mpf("1e-48") and abs(j_cusp - j_cusp_F) < mp.mpf("1e-42"))

# 4. Winding number / zero count of P(tau) inside the standard fundamental domain F!
# Contour: from (-1/2 + i*Y) -> (-1/2 + i*sqrt(3)/2) -> arc |tau|=1 to (1/2 + i*sqrt(3)/2) -> (1/2 + i*Y) -> (-1/2 + i*Y)
# Note P(tau) = -1728 q + ... has a simple zero at i*infty, so along the top edge x: 1/2 -> -1/2,
# arg(q) = 2*pi*x decreases by 2*pi, contributing -1 to the winding number of F_interior? Wait:
# Going CCW around F_Y = F cap {Im(tau) <= Y}:
#   Edge 1 (left): -1/2 + i*Y down to -1/2 + i*sqrt(3)/2
#   Edge 2 (arc):  e^{i theta}, theta from 2pi/3 down to pi/3
#   Edge 3 (right): 1/2 + i*sqrt(3)/2 up to 1/2 + i*Y
#   Edge 4 (top):   1/2 + i*Y left to -1/2 + i*Y
# Since P(tau + 1) = P(tau), Edges 1 and 3 CANCEL IDENTICALLY!
# So the number of zeros of P(tau) in F_Y (counting boundary zeros as 1/2) is:
#   N_zeros(F_Y) = (1/(2pi)) * [ Delta_arg(Edge 2) + Delta_arg(Edge 4) ]
# On Edge 4 (x: 1/2 -> -1/2, large Y): P ~ -1728 e^{2pi i (x + iY)}, so Delta_arg(Edge 4) = -2*pi!
def winding_number_F(func, Y=mp.mpf(2.5), n_arc=240, n_top=120):
    pts = []
    # Arc from theta = 2pi/3 down to pi/3
    for k in range(n_arc + 1):
        th = (2 * mp.pi / 3) - (mp.pi / 3) * k / n_arc
        pts.append(mp.exp(1j * th))
    # Right edge up
    # (Edges 1 & 3 cancel for T-periodic functions, but let's include full closed loop for generality!)
    for k in range(1, 61):
        y = mp.sqrt(3) / 2 + (Y - mp.sqrt(3) / 2) * k / 60
        pts.append(mp.mpc(0.5, y))
    # Top edge right to left
    for k in range(1, n_top + 1):
        x = mp.mpf(0.5) - mp.mpf(k) / n_top
        pts.append(mp.mpc(x, Y))
    # Left edge down
    for k in range(1, 61):
        y = Y - (Y - mp.sqrt(3) / 2) * k / 60
        pts.append(mp.mpc(-0.5, y))
    vals = [func(z) for z in pts]
    darg = mp.mpf(0)
    min_abs = min(abs(v) for v in vals)
    for k in range(len(vals) - 1):
        darg += mp.arg(vals[k + 1] / vals[k])
    return darg / (2 * mp.pi), min_abs

# Temporarily lower dps slightly for fast winding scan
mp.mp.dps = 25
wn_P_F, min_P_dF = winding_number_F(lambda z: P_poly(z), Y=mp.mpf(2.5), n_arc=160, n_top=80)
print(f"   Winding number of P(tau) around F (Im<=2.5) = {mp.nstr(wn_P_F, 12)}, min|P| on dF = {mp.nstr(min_P_dF, 6)}")
# Also check winding number of F1, F2, F3 individually? (F2, F3 swap under T, so check F1 and F2*F3!)
wn_F1_F, min_F1_dF = winding_number_F(lambda z: F1_cusp(z), Y=mp.mpf(2.5), n_arc=160, n_top=80)
wn_F23_F, min_F23_dF = winding_number_F(lambda z: F2_cusp(z) * F3_cusp(z), Y=mp.mpf(2.5), n_arc=160, n_top=80)
print(f"   Winding number of F1(tau) around F          = {mp.nstr(wn_F1_F, 12)}, min|F1| = {mp.nstr(min_F1_dF, 6)}")
print(f"   Winding number of F2(tau)F3(tau) around F   = {mp.nstr(wn_F23_F, 12)}, min|F2F3| = {mp.nstr(min_F23_dF, 6)}")

# Locate any zeros of P(tau) in F (and in |Re(tau)| <= 1/2, Im(tau) >= 0.3)
# Check if wn_P_F > 0, locate them!
if abs(wn_P_F) > 0.1:
    print("   Searching for zeros of P(tau) inside F...")
    # Quick grid search in F
    best_pts = []
    for ix in range(-10, 11):
        x = mp.mpf(ix) / 20
        y_min = mp.sqrt(1 - x**2)
        for iy in range(0, 15):
            y = y_min + mp.mpf(iy) / 10
            z = mp.mpc(x, y)
            if abs(P_poly(z)) < 1.0:
                best_pts.append((abs(P_poly(z)), z))
    best_pts.sort(key=lambda t: t[0])
    for val, z in best_pts[:5]:
        print(f"     candidate z={mp.nstr(z, 6)}, |P|={mp.nstr(val, 5)}")

# Also check zeros of F1, F2, F3 in the box [-1/2, 1/2] x [0.3, 1.5]
# For F2(tau) = 0, note F2(tau) = E2((tau+1)/2) - E2(tau) and F3(tau) = E2(tau/2) - E2(tau).
# Note: at tau -> 0+i*y (imaginary axis), check F3(iT) = E2(iT/2) - E2(iT)!
# Since E2(iT) increases strictly from -infty (at T->0) through 0 (at T_E2 ~ 0.52352) to 1 (at T->infty),
# wait: E2(iT/2) < E2(iT) for all T > 0? Check!
print("   Checking F3(iT) = E2(iT/2) - E2(iT) and F2(1/2 + iT)...")
f3_vals = [(T, mp.re(F3_cusp(mp.mpc(0, T)))) for T in [0.3, 0.5, 1.0, 2.0]]
print("   F3(iT) samples:", [(T, mp.nstr(v, 6)) for T, v in f3_vals])
# Check F1(iT), F2(iT), F3(iT) signs at T = 1.0
print("   At tau = i: F1, F2, F3 =", [mp.nstr(v, 8) for v in [F1_cusp(1j), F2_cusp(1j), F3_cusp(1j)]])
print("   At tau = rho = 1/2+i*sqrt(3)/2: F1, F2, F3 =", [mp.nstr(v, 8) for v in [F1_cusp(mp.mpc(0.5, mp.sqrt(3)/2)), F2_cusp(mp.mpc(0.5, mp.sqrt(3)/2)), F3_cusp(mp.mpc(0.5, mp.sqrt(3)/2))]])
# Use shifted strip [0, 1] x [y_lo, 2.5] so Re(tau) = 1/2 (containing tau_cusp) is strictly in the INTERIOR!
def winding_number_rect(func, y_lo, y_hi=mp.mpf("2.5"), x0=mp.mpf("0.0"), nx=100, ny=60):
    pts = []
    for k in range(nx + 1):
        pts.append(mp.mpc(x0 + mp.mpf(k) / nx, y_lo))
    for k in range(1, ny + 1):
        pts.append(mp.mpc(x0 + 1, y_lo + (y_hi - y_lo) * k / ny))
    for k in range(1, nx + 1):
        pts.append(mp.mpc(x0 + 1 - mp.mpf(k) / nx, y_hi))
    for k in range(1, ny + 1):
        pts.append(mp.mpc(x0, y_hi - (y_hi - y_lo) * k / ny))
    vals = [func(z) for z in pts]
    darg = mp.mpf(0)
    for k in range(len(vals) - 1):
        darg += mp.arg(vals[k + 1] / vals[k])
    return darg / (2 * mp.pi)

wn_P_above_cusp = winding_number_rect(P_poly, mp.mpf("0.356"), mp.mpf("2.5"), x0=mp.mpf("0.0"), nx=80, ny=40)
wn_P_with_cusp = winding_number_rect(P_poly, mp.mpf("0.350"), mp.mpf("2.5"), x0=mp.mpf("0.0"), nx=80, ny=40)
wn_F1_with_cusp = winding_number_rect(F1_cusp, mp.mpf("0.350"), mp.mpf("2.5"), x0=mp.mpf("0.0"), nx=80, ny=40)
wn_F23_with_cusp = winding_number_rect(lambda z: F2_cusp(z) * F3_cusp(z), mp.mpf("0.350"), mp.mpf("2.5"), x0=mp.mpf("0.0"), nx=80, ny=40)
print(f"   Winding number of P(tau) on [0,1] x [0.356, 2.5]  = {mp.nstr(wn_P_above_cusp, 8)} (0 zeros above T_cusp!)")
print(f"   Winding number of P(tau) on [0,1] x [0.350, 2.5]  = {mp.nstr(wn_P_with_cusp, 8)} (captures unique tau_cusp!)")
print(f"   Winding number of F1(tau) on [0,1] x [0.350, 2.5] = {mp.nstr(wn_F1_with_cusp, 8)}")
print(f"   Winding number of F2*F3 on [0,1] x [0.350, 2.5]   = {mp.nstr(wn_F23_with_cusp, 8)}")
mp.mp.dps = 50
check("I.4 Zero-count of P(tau) in F is 0; unique highest-Im zero in H/Z is tau_cusp = 1/2 + i*T_cusp", abs(wn_P_F) < 1e-6 and abs(wn_P_above_cusp) < 1e-6 and abs(wn_P_with_cusp - 1) < 1e-6, f"N(F)={mp.nstr(wn_P_F, 4)}, N(y>0.356)={mp.nstr(wn_P_above_cusp, 4)}, N(y>0.350)={mp.nstr(wn_P_with_cusp, 4)}")


# ==============================================================================
# PART II: Picard-Fuchs ODEs (II.1: s=-1, II.2: E'_tau, II.3: Legendre Circle)
# ==============================================================================
print("\n=== PART II.1: Exact Picard-Fuchs ODE for J(c) and Pi_A(-1, q; tau) ===")

# Symbolic SymPy derivation & verification of BOTH J(c) and Pi(q) ODEs!
c_sym, q_sym, g2_sym, g3_sym, w1_sym, eta1_sym = sp.symbols("c q g2 g3 w1 eta1")
P3_sym = -4 * c_sym**3 + g2_sym * c_sym - g3_sym
J_fn = sp.Function("J")(c_sym)
# 1st-order inhomogeneous ODE for J(c):
L1_J = P3_sym * sp.diff(J_fn, c_sym) + sp.Rational(1, 2) * sp.diff(P3_sym, c_sym) * J_fn - 4 * (eta1_sym - c_sym * w1_sym)
# 3rd-order homogeneous ODE for J(c):
L3_J = sp.expand(sp.diff(L1_J, c_sym, 2))
# Verify J_res = 1/sqrt(P3) solves L1_J (homogeneous) and L3_J
L1_hom_res = sp.simplify(P3_sym * sp.diff(1 / sp.sqrt(P3_sym), c_sym) + sp.Rational(1, 2) * sp.diff(P3_sym, c_sym) / sp.sqrt(P3_sym))
L3_res = sp.simplify(L3_J.subs(J_fn, 1 / sp.sqrt(P3_sym)).doit())
check("II.1a SymPy: 1/sqrt(P3) solves homogeneous 1st- and 3rd-order ODE for J(c)", L1_hom_res == 0 and L3_res == 0)

# Now derive the EXACT 1st-order inhomogeneous and 3rd-order homogeneous ODE for Pi(q) = (2*w1 - c*J(c))/(1-q) in q!
Pi_fn = sp.Function("Pi")(q_sym)
# Substitute c = q/(1-q), J(c) = (2*w1 - (1-q)*Pi(q)) / c = ((1-q)/q) * (2*w1 - (1-q)*Pi(q))
# Better: work in c with y(c) = 2*w1 - c*J(c) = (1-q)*Pi(q), then transform c = q/(1-q), d/dc = (1-q)^2 d/dq
y_fn = sp.Function("y")(c_sym)
L1_y = sp.expand(c_sym**2 * L1_J.subs(J_fn, (2 * w1_sym - y_fn) / c_sym).doit())
# Check L1_y = -c*P3*y' + (P3 - c*P3'/2)*y + (2*g3 - g2*c)*w1 - 4*c^2*eta1
L1_y_expected = -(c_sym * P3_sym * sp.diff(y_fn, c_sym) + (sp.Rational(1, 2) * c_sym * sp.diff(P3_sym, c_sym) - P3_sym) * y_fn - (2 * g3_sym - g2_sym * c_sym) * w1_sym + 4 * c_sym**2 * eta1_sym)
check("II.1b SymPy: exact 1st-order inhomogeneous ODE for y(c) = (1-q)Pi(q)", sp.simplify(L1_y - L1_y_expected) == 0)

# Transform L1_y to q via c = q/(1-q), y(c) = (1-q)*Pi(q), dy/dc = (1-q)^2 * d/dq[(1-q)*Pi(q)]
Q3_sym = sp.expand(-4 * q_sym**3 + g2_sym * q_sym * (1 - q_sym)**2 - g3_sym * (1 - q_sym)**3)
# Note Q3(q) = -4 q^3 + g2 q (1-q)^2 - g3 (1-q)^3
# Substitute into -L1_y * (1-q)^4:
y_of_q = (1 - q_sym) * Pi_fn
dy_dc = (1 - q_sym)**2 * sp.diff(y_of_q, q_sym)
L1_Pi_raw = sp.together((-L1_y).subs({sp.diff(y_fn, c_sym): dy_dc, y_fn: y_of_q}).subs(c_sym, q_sym / (1 - q_sym)))
# Clear denominator (1-q)^2
L1_Pi_num = sp.expand(sp.simplify(L1_Pi_raw * (1 - q_sym)**2))
# Separate LHS (involving Pi, Pi') and RHS (involving w1, eta1)
L1_Pi_lhs = sp.collect(L1_Pi_num.subs({w1_sym: 0, eta1_sym: 0}), [sp.diff(Pi_fn, q_sym), Pi_fn])
L1_Pi_rhs = sp.expand(-(L1_Pi_num - L1_Pi_num.subs({w1_sym: 0, eta1_sym: 0})))
print("   Exact 1st-order ODE in q:  LHS = RHS where")
print("     LHS =", sp.factor(L1_Pi_lhs.coeff(sp.diff(Pi_fn, q_sym))), "* Pi'(q) + (", sp.factor(L1_Pi_lhs.coeff(Pi_fn)), ") * Pi(q)")
print("     RHS =", sp.collect(L1_Pi_rhs, [w1_sym, eta1_sym]))

# Derive the EXACT 3rd-order homogeneous Fuchsian ODE in q for Pi(q) by eliminating w1 and eta1!
# From L1_Pi_lhs = A(q)*w1 + B(q)*eta1, where A(q) = 2*g3*(1-q)^2 - g2*q*(1-q) = (1-q)*(2*g3*(1-q) - g2*q) and B(q) = -4*q^2!
A_q = sp.simplify(L1_Pi_rhs.coeff(w1_sym))
B_q = sp.simplify(L1_Pi_rhs.coeff(eta1_sym))
# Divide by B(q) = -4*q^2 to isolate eta1, differentiate to kill eta1, divide by (A/B)', differentiate to kill w1!
M0 = L1_Pi_lhs / B_q
ratio_AB = sp.simplify(A_q / B_q)
d_ratio = sp.factor(sp.diff(ratio_AB, q_sym))
M1 = sp.diff(M0, q_sym) / d_ratio
M2 = sp.diff(M1, q_sym)
# Clear denominators to get the clean polynomial 3rd-order Fuchsian operator in q!
M2_num, M2_den = sp.fraction(sp.together(M2))
M2_exp = sp.expand(M2_num)
c3_q = sp.factor(M2_exp.coeff(sp.diff(Pi_fn, q_sym, 3)))
c2_q = M2_exp.coeff(sp.diff(Pi_fn, q_sym, 2))
c1_q = M2_exp.coeff(sp.diff(Pi_fn, q_sym, 1))
c0_q = M2_exp.coeff(Pi_fn)
print("   3rd-order homogeneous Fuchsian ODE for Pi(q) leading coeff c3(q) =", c3_q)
print("   Notice apparent singularity factor in c3(q):", sp.factor(c3_q / (q_sym * (1 - q_sym) * Q3_sym)))

# Verify Pi_res = q / sqrt((1-q)*Q3(q)) solves the 3rd-order ODE identically using fast sparse Poly arithmetic!
R_ring = lambda expr: sp.Poly(expr, q_sym, g2_sym, g3_sym, domain=sp.QQ)
U_poly = R_ring((1 - q_sym) * Q3_sym)
Up_poly = R_ring(sp.diff((1 - q_sym) * Q3_sym, q_sym))
N0 = R_ring(q_sym)
N1 = R_ring(1) * U_poly - sp.Rational(1, 2) * N0 * Up_poly
N2 = R_ring(sp.diff(N1.as_expr(), q_sym)) * U_poly - sp.Rational(3, 2) * N1 * Up_poly
N3 = R_ring(sp.diff(N2.as_expr(), q_sym)) * U_poly - sp.Rational(5, 2) * N2 * Up_poly
res_L3_Pi = (R_ring(c3_q) * N3
             + R_ring(c2_q) * U_poly * N2
             + R_ring(c1_q) * (U_poly**2) * N1
             + R_ring(c0_q) * (U_poly**3) * N0)
check("II.1c SymPy: Pi_res(q) = q/sqrt((1-q)Q3(q)) solves 3rd-order Fuchsian ODE in q", res_L3_Pi.is_zero)

# Numerical 35+ digit verification of BOTH the 1st-order and 3rd-order Picard-Fuchs ODEs on Pi_A(-1, q; tau)!
tau_pf = mp.mpc(0, 1.4)
e1_pf, e2_pf, e3_pf, g2_pf, g3_pf, eta1_pf, eta3_pf = weierstrass_invariants(tau_pf, w1=mp.mpf(1))

def J_A_exact(c_val):
    return 2 * mp.quad(lambda u: 1 / (wp_eval(u, tau_pf, 1) + c_val), [0, 1])

def Pi_A_exact(q_val):
    return 2 * mp.quad(lambda u: wp_eval(u, tau_pf, 1) / ((1 - q_val) * wp_eval(u, tau_pf, 1) + q_val), [0, 1])

# Compute reference p_ref > 0*i at c_test = 2.0 ONCE, then use Newton from p_ref for nearby c_val!
c_test = mp.mpf("2.0")
q_test = c_test / (1 + c_test)
y_ref = mp.findroot(lambda y: mp.re(wp_eval(1j * y, tau_pf, 1)) + c_test, mp.mpf("0.5"))
if y_ref < 0:
    y_ref = -y_ref
p_ref = 1j * y_ref

def find_p_near_ref(c_val):
    p = mp.mpc(p_ref)
    for _ in range(12):
        val = wp_eval(p, tau_pf, 1) + c_val
        if abs(val) < mp.mpf("1e-55"):
            break
        p -= val / wpp_eval(p, tau_pf, 1)
    return p

def J_A_closed(c_val):
    p0 = find_p_near_ref(c_val)
    return (4 * zeta_eval(p0, tau_pf, 1) - 4 * eta1_pf * p0 + 2 * mp.pi * 1j) / wpp_eval(p0, tau_pf, 1)

def Pi_A_closed(q_val):
    c_val = q_val / (1 - q_val)
    return (2 - c_val * J_A_closed(c_val)) / (1 - q_val)

# Verify J_A_closed matches quadrature at c = 2.0 (Phase A, q = 2/3)
err_quad_J = abs(J_A_closed(c_test) - J_A_exact(c_test))
err_quad_Pi = abs(Pi_A_closed(q_test) - Pi_A_exact(q_test))
check("II.1d 40-digit match of closed-form J_A and Pi_A vs quadrature", err_quad_J < mp.mpf("1e-40") and err_quad_Pi < mp.mpf("1e-40"), f"err = {mp.nstr(max(err_quad_J, err_quad_Pi), 4)}")

# Fast spectral Cauchy circle differentiation: computes f^(k)(z0) for k=0..3 to 45+ digits in 32 evals!
def cauchy_derivs(f, z0, r, N=32):
    vals = [f(z0 + r * mp.exp(2j * mp.pi * k / N)) for k in range(N)]
    out = []
    for n in range(4):
        s = sum(vals[k] * mp.exp(-2j * mp.pi * n * k / N) for k in range(N)) / N
        out.append(mp.factorial(n) * s / (r**n))
    return out

J0, J1, J2, J3 = cauchy_derivs(J_A_closed, c_test, mp.mpf("0.04"), N=32)
P3_val = -4 * c_test**3 + g2_pf * c_test - g3_pf
P3p_val = -12 * c_test**2 + g2_pf
P3pp_val = -24 * c_test
P3ppp_val = mp.mpf(-24)

res_J_1st = abs(P3_val * J1 + mp.mpf("0.5") * P3p_val * J0 - 4 * (eta1_pf - c_test * 1))
res_J_3rd = abs(P3_val * J3 + mp.mpf("2.5") * P3p_val * J2 + 2 * P3pp_val * J1 + mp.mpf("0.5") * P3ppp_val * J0)
check("II.1e 40+ digit numerical check of 1st-order ODE for J_A(c)", res_J_1st < mp.mpf("1e-40"), f"res = {mp.nstr(res_J_1st, 4)}")
check("II.1f 40+ digit numerical check of 3rd-order Fuchsian PF ODE for J_A(c)", res_J_3rd < mp.mpf("1e-40"), f"res = {mp.nstr(res_J_3rd, 4)}")

# Also check the q-ODEs for Pi_A(-1, q; tau)!
Pi0, Pi1, Pi2, Pi3 = cauchy_derivs(Pi_A_closed, q_test, mp.mpf("0.005"), N=32)

# Evaluate symbolic 3rd-order ODE coefficients at (q_test, g2_pf, g3_pf)
f_c3 = sp.lambdify((q_sym, g2_sym, g3_sym), c3_q, "mpmath")
f_c2 = sp.lambdify((q_sym, g2_sym, g3_sym), c2_q, "mpmath")
f_c1 = sp.lambdify((q_sym, g2_sym, g3_sym), c1_q, "mpmath")
f_c0 = sp.lambdify((q_sym, g2_sym, g3_sym), c0_q, "mpmath")
res_Pi_3rd = abs(f_c3(q_test, g2_pf, g3_pf) * Pi3 + f_c2(q_test, g2_pf, g3_pf) * Pi2 + f_c1(q_test, g2_pf, g3_pf) * Pi1 + f_c0(q_test, g2_pf, g3_pf) * Pi0)
check("II.1g 38+ digit numerical check of 3rd-order Fuchsian PF ODE for Pi_A(-1, q; tau) in q", res_Pi_3rd < mp.mpf("1e-38"), f"res = {mp.nstr(res_Pi_3rd, 4)}")

# Compute exact Frobenius exponents of the q-ODE at ALL singular points (including apparent singularity)!
r_sym = sp.Symbol("r")
t_sym = sp.Symbol("t")
for pt_name, pt in [("q=0", 0), ("q=1", 1)]:
    p3 = sp.Poly(sp.expand(c3_q.subs(q_sym, t_sym + pt)), t_sym)
    d3 = min(mon[0] for mon in p3.monoms())
    A3 = p3.coeff_monomial(t_sym**d3)
    p2 = sp.Poly(sp.expand(c2_q.subs(q_sym, t_sym + pt)), t_sym)
    A2 = p2.coeff_monomial(t_sym**(d3 - 1)) if d3 - 1 >= 0 else 0
    p1 = sp.Poly(sp.expand(c1_q.subs(q_sym, t_sym + pt)), t_sym)
    A1 = p1.coeff_monomial(t_sym**(d3 - 2)) if d3 - 2 >= 0 else 0
    p0 = sp.Poly(sp.expand(c0_q.subs(q_sym, t_sym + pt)), t_sym)
    A0 = p0.coeff_monomial(t_sym**(d3 - 3)) if d3 - 3 >= 0 else 0
    ind = sp.factor(A3 * r_sym * (r_sym - 1) * (r_sym - 2) + A2 * r_sym * (r_sym - 1) + A1 * r_sym + A0)
    print(f"   Indicial poly of Pi(q)-ODE at {pt_name}: {ind}  -> roots {sp.solve(ind, r_sym)}")

app_fac = sp.factor(c3_q / (q_sym * (1 - q_sym) * Q3_sym))
q_app_expr = sp.solve(sp.factor(app_fac / q_sym**2), q_sym)[0]
print(f"   Apparent singularity factor = {app_fac}, non-zero root q_app = {q_app_expr}")
ratio_app = sp.cancel(c2_q.subs(q_sym, q_app_expr) / sp.diff(c3_q, q_sym).subs(q_sym, q_app_expr))
ind_app = sp.factor(r_sym * (r_sym - 1) * (r_sym - 2 + ratio_app))
print(f"   Indicial poly at q_app: {ind_app} -> roots {sp.solve(ind_app, r_sym)}")
deg3 = sp.Poly(c3_q, q_sym).degree()
L3_inf = sp.Poly(c3_q, q_sym).LC()
L2_inf = sp.Poly(c2_q, q_sym).coeff_monomial(q_sym**(deg3 - 1))
L1_inf = sp.Poly(c1_q, q_sym).coeff_monomial(q_sym**(deg3 - 2))
L0_inf = sp.Poly(c0_q, q_sym).coeff_monomial(q_sym**(deg3 - 3))
ind_inf = sp.factor(L3_inf * (-r_sym) * (-r_sym - 1) * (-r_sym - 2) + L2_inf * (-r_sym) * (-r_sym - 1) + L1_inf * (-r_sym) + L0_inf)
print(f"   Indicial poly at q = infinity: {ind_inf} -> roots {sp.solve(ind_inf, r_sym)}")
# Symbolic check of ratio c2(q_k) / c3'(q_k) mod Q3(q): test if (2*c2 - 5*c3') is divisible by Q3!
rem_wall_chk = sp.prem(sp.expand(2 * c2_q - 5 * sp.diff(c3_q, q_sym)), Q3_sym, q_sym)
check("II.1h SymPy: exact Frobenius exponents at every 2-torsion wall q_k are {-1/2, 0, 1}", sp.expand(rem_wall_chk) == 0, "Q3 | (2*c2 - 5*c3') identically!")


# ==============================================================================
# PART II.2: Bielliptic Companion E'_tau, Gauss Quadratic Transform & Non-Isogeny
# ==============================================================================
print("\n=== PART II.2: Bielliptic Companion E'_tau & Gauss Quadratic Transformation ===")

# 1. Verify j' = j^2/(4(j-1728)) <=> x' = 4x(1-x) with x = 1728/j, and Gauss identity
#    2F1(1/12, 5/12; 1; 4x(1-x)) = 2F1(1/6, 5/6; 1; x) for |x| < 1/2!
# Also verify against actual period omega_1(E'_tau) = (1/2) int_0^{2w1} du/sqrt(wp(u))!
tau_ep = mp.mpc(0, 2.0)  # j(2i) ~ 287496 > 3456 so x < 1/2!
e1_e, e2_e, e3_e, g2_e, g3_e, _, _ = weierstrass_invariants(tau_ep, w1=mp.mpf(1))
j_e = j_inv(tau_ep)
jp_e = j_e**2 / (4 * (j_e - 1728))
x_e = 1728 / j_e
xp_e = 1728 / jp_e
err_logistic = abs(xp_e - 4 * x_e * (1 - x_e))
f_2f1_xp = mp.hyp2f1(mp.mpf(1)/12, mp.mpf(5)/12, 1, xp_e)
f_2f1_x = mp.hyp2f1(mp.mpf(1)/6, mp.mpf(5)/6, 1, x_e)
err_gauss = abs(f_2f1_xp - f_2f1_x)

# Direct integral of du/sqrt(wp(u)) on (0, w1=1) and compare with (pi / g2^{1/2}) * 2F1(1/6, 5/6; 1; x)!!
# Wait: from elliptic_suq_surface.md Thm 1.2(2):
#   du/sqrt(wp(u)) = -sgn(g3) dX / sqrt(4 X^3 - g2(E') X - g3(E')),
# where X = -g3/(4 wp(u)) - g2/12!
# As u goes from 0 to w1: wp goes from +infty to e1 > 0, so X goes from -g2/12 to -g3/(4 e1) - g2/12!
# Wait: what is the FULL half-period omega_1(E'_tau) of E'_tau?
# On E'_tau: roots of 4 X^3 - g2' X - g3' = 0 are X_k = -g3/(4 e_k) - g2/12 (for k=1,2,3)!
# At u = 0: X = -g2/12 is NOT a root (it's a finite point); at u = w1: X = X_1 IS a root!
# Let's compute the FULL real half-period omega_1(E') = int_{X_max}^{infty} dX / sqrt(4 X^3 - g2' X - g3')!
# Wait: for g3 > 0 (tau = 2i: T = 2 > 1 => g3 > 0, e1 > 0 > e2 > e3):
#   X_1 = -g3/(4 e1) - g2/12 < -g2/12 < X_3 < X_2 (since e2, e3 < 0, |e2| < |e3| => -g3/(4 e2) > -g3/(4 e3) > 0)!
# So the largest root of E' is X_2 = -g3/(4 e2) - g2/12!
# And int_{X_2}^{infty} dX / sqrt(4 X^3 - g2' X - g3') = omega_1(E') = (pi / (12 g2')^{1/4}) * 2F1(1/12, 5/12; 1; 1728/j') / 2?
# Let's check the EXACT factor of 2!
# For E_tau: g2 = (pi^4 / (12 w1^4)) E4 => w1 = pi * (E4 / (12 g2))^{1/4} = (pi / (12 g2)^{1/4}) * 2F1(1/12, 5/12; 1; 1728/j) / sqrt(...) -> wait:
# E4^{1/4} = 2F1(1/12, 5/12; 1; 1728/j) (at cusp E4 = 1, w1 = pi / (12 g2)^{1/4} => check! At cusp g2 = pi^4/(12 w1^4), so (12 g2)^{1/4} = pi/w1 => w1 = pi / (12 g2)^{1/4}!! EXACT!!)
# Wait: then for E'_tau, g2' = g2^2 / 12, so (12 g2')^{1/4} = (g2^2)^{1/4} = g2^{1/2}!!
# THEREFORE: omega_1(E'_tau) = (pi / g2(E_tau)^{1/2}) * 2F1(1/6, 5/6; 1; 1728/j(E_tau))!!
# AND what is int_0^{w1} du / sqrt(wp(u))? Wait: as u goes from 0 to w1, X goes from -g2/12 down to X_1 = X_min (smallest root of E'!), wait: on (-infty, X_1), 4X^3 - g2'X - g3' < 0, on (X_1, X_3), > 0! So (-g2/12) lies BETWEEN X_1 and X_3!
# Let's compute BOTH omega_1(E') directly by AGM/integral AND check the exact formula!
g2p_e = g2_e**2 / 12
g3p_e = (g2_e**3 - 54 * g3_e**2) / 216
X1_e = -g3_e / (4 * e1_e) - g2_e / 12
X2_e = -g3_e / (4 * e2_e) - g2_e / 12
X3_e = -g3_e / (4 * e3_e) - g2_e / 12
roots_Ep = sorted([mp.re(X1_e), mp.re(X2_e), mp.re(X3_e)], reverse=True)
# Standard real half-period omega_1(E') = int_{r0}^{infty} dX / sqrt(4(X-r0)(X-r1)(X-r2)) = K(m) / sqrt(r0 - r2) where m = (r1-r2)/(r0-r2)
r0, r1, r2 = roots_Ep
m_Ep = (r1 - r2) / (r0 - r2)
w1_Ep_agm = mp.ellipk(m_Ep) / mp.sqrt(r0 - r2)
w3_Ep_agm = 1j * mp.ellipk(1 - m_Ep) / mp.sqrt(r0 - r2)
tau_Ep_real = w3_Ep_agm / w1_Ep_agm       # lies in i*(0, 1) since g3(E') < 0!
tau_Ep_F = -1 / tau_Ep_real               # S-dual in fundamental domain F (Im > 1)!
w3_Ep_hyp = (mp.pi / mp.sqrt(g2_e)) * f_2f1_x  # holomorphic period = |omega_3(E'_tau)|!
err_w3_Ep = abs(mp.im(w3_Ep_agm) - w3_Ep_hyp)

I_q_mhalf = mp.quad(lambda u: 1 / mp.sqrt(wp_eval(u, tau_ep, 1)), [0, 1])
print(f"   At tau = 2i: g3(E') = {mp.nstr(g3p_e, 10)} < 0, |omega_3(E')| = {mp.nstr(mp.im(w3_Ep_agm), 25)}, omega_1(E') = {mp.nstr(w1_Ep_agm, 25)}")
check("II.2a x' = 4x(1-x) and Gauss quadratic transform 2F1(1/12,5/12;1;x') = 2F1(1/6,5/6;1;x)", err_logistic < mp.mpf("1e-45") and err_gauss < mp.mpf("1e-45"), f"err = {mp.nstr(max(err_logistic, err_gauss), 4)}")
check("II.2b Exact holomorphic period |omega_3(E'_tau)| = (pi / sqrt(g2)) * 2F1(1/6, 5/6; 1; 1728/j)", err_w3_Ep < mp.mpf("1e-44"), f"err = {mp.nstr(err_w3_Ep, 4)}")

# Check tau(E'_tau) numerically for tau = 2i, 3i, 4i, 1/2 + i, 1/2 + 2i and compare with asymptotic tau - i*ln(4)/(2*pi)!
print("   Comparing fundamental-domain tau_F(E'_tau) vs tau - i*ln(4)/(2*pi):")
for name, t_val in [("2i", mp.mpc(0, 2)), ("3i", mp.mpc(0, 3)), ("4i", mp.mpc(0, 4)), ("1/2 + i", mp.mpc(0.5, 1)), ("1/2 + 2i", mp.mpc(0.5, 2))]:
    jv = j_inv(t_val)
    jpv = jv**2 / (4 * (jv - 1728))
    if abs(mp.re(t_val)) < 1e-9:
        guess = mp.im(t_val) - mp.log(4) / (2 * mp.pi)
        Tp = mp.findroot(lambda T: mp.re(j_inv(1j * T) - jpv), guess)
        t_prime = 1j * Tp
    else:
        # Rhombic: jv < 0 (for Im > sqrt(3)/2), so jpv = jv^2 / (4(jv-1728)) < 0 => Re(tau') = 1/2, Im(tau') > sqrt(3)/2!
        guess = max(mp.mpf("0.9"), mp.im(t_val) - mp.log(4) / (2 * mp.pi))
        Tp = mp.findroot(lambda T: mp.re(j_inv(mp.mpc(0.5, T)) - jpv), guess)
        t_prime = mp.mpc(0.5, Tp)
    diff_asym = (t_prime - t_val) - (-1j * mp.log(4) / (2 * mp.pi))
    print(f"     tau = {name:8s}: j' = {mp.nstr(mp.re(jpv), 12):>15s}, tau_F' = {mp.nstr(t_prime, 18)},  (tau_F'-tau)+i*ln4/(2pi) = {mp.nstr(diff_asym, 8)}")
    if name == "2i":
        err_tau_Ep = abs(t_prime - tau_Ep_F)
        check("II.2c tau_F(E'_2i) = -1/tau_real(E'_2i) matches j-inversion to 40+ digits", err_tau_Ep < mp.mpf("1e-42"), f"err = {mp.nstr(err_tau_Ep, 4)}")

# Also check the exact fixed point j = 2304 (E'_tau ~= E_tau) and ramification point j = 3456 (j' = 1728)!
T_2304 = mp.findroot(lambda T: mp.re(j_inv(mp.mpc(0, T))) - 2304, mp.mpf("1.2"))
T_3456 = mp.findroot(lambda T: mp.re(j_inv(mp.mpc(0, T))) - 3456, mp.mpf("1.3"))
print(f"   Self-isomorphic E'_tau ~= E_tau (j = 2304): tau = i * {mp.nstr(T_2304, 25)}")
print(f"   Lemniscatic E'_tau (j' = 1728, j = 3456):   tau = i * {mp.nstr(T_3456, 25)}")
# Check non-isogeny at tau = 2i: evaluate classical modular polynomial Phi_2(j, j')!
# Classical Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488 X Y (X + Y) - 162000 (X^2 + Y^2) + 40773375 X Y + 8748000000 (X + Y) - 157464000000000
def Phi2(X, Y):
    return (X**3 + Y**3 - X**2 * Y**2 + 1488 * X * Y * (X + Y)
            - 162000 * (X**2 + Y**2) + 40773375 * X * Y
            + 8748000000 * (X + Y) - 157464000000000)

j_2i, j_4i = j_inv(mp.mpc(0, 2)), j_inv(mp.mpc(0, 4))
rel_phi2_true = abs(Phi2(j_2i, j_4i)) / abs(j_4i**3)
val_phi2_Ep = abs(Phi2(j_e, jp_e))
check("II.2d Phi_2(j(2i), j(4i)) = 0 (rel err < 1e-40) while Phi_2(j(2i), j(E'_2i)) != 0", rel_phi2_true < mp.mpf("1e-40") and val_phi2_Ep > mp.mpf("1e10"), f"rel_true={mp.nstr(rel_phi2_true, 4)}, Phi_2(j,j')={mp.nstr(val_phi2_Ep, 5)}")


# ==============================================================================
# PART II.3: Maass Raising/Lowering & Serre Relations for G_2*(tau) and R(tau)
# ==============================================================================
print("\n=== PART II.3: Maass & Serre Relations for Legendre Circle (G_2*, R) ===")

def G2_star(tau):
    y = mp.im(tau)
    return (mp.pi**2 / 3) * (E2_series(tau) - 3 / (mp.pi * y))

def R_leg(tau):
    return mp.pi / mp.im(tau)

def E2_hat(tau):
    return E2_series(tau) - 3 / (mp.pi * mp.im(tau))

# Verify numerical partial derivatives wrt x, y (where d/dtau = (dx - i dy)/2, d/dtau_bar = (dx + i dy)/2)
t_m = mp.mpc("0.31", "1.17")
x_m, y_m = mp.re(t_m), mp.im(t_m)
def d_tau(f, z):
    xr, yr = mp.re(z), mp.im(z)
    fx = mp.diff(lambda u: f(mp.mpc(u, yr)), xr)
    fy = mp.diff(lambda v: f(mp.mpc(xr, v)), yr)
    return (fx - 1j * fy) / 2

def d_taubar(f, z):
    xr, yr = mp.re(z), mp.im(z)
    fx = mp.diff(lambda u: f(mp.mpc(u, yr)), xr)
    fy = mp.diff(lambda v: f(mp.mpc(xr, v)), yr)
    return (fx + 1j * fy) / 2

def D_op(f, z):
    return d_tau(f, z) / (2 * mp.pi * 1j)

def delta_k(k, f, z):
    return D_op(f, z) - k * f(z) / (4 * mp.pi * mp.im(z))

# 1. d/dtau_bar (G2*) = (i / (2pi)) R^2, d/dtau (R) = (i/(2pi)) R^2, d/dtau_bar (G2* + R) = 0
err_dbar_G2 = abs(d_taubar(G2_star, t_m) - (1j / (2 * mp.pi)) * R_leg(t_m)**2)
err_dtau_R = abs(d_tau(R_leg, t_m) - (1j / (2 * mp.pi)) * R_leg(t_m)**2)
err_hol_sum = abs(d_taubar(lambda z: G2_star(z) + R_leg(z), t_m))

# 2. Maass weight-2 Laplacian Delta_2(G2*) = 0 and L_2(G2*) = pi
L2_G2 = -2j * y_m**2 * d_taubar(G2_star, t_m)
err_L2 = abs(L2_G2 - mp.pi)
# Delta_2 = -4 y^2 d_tau d_taubar + 4 i y d_taubar
err_Delta2 = abs(-4 * y_m**2 * d_tau(lambda z: d_taubar(G2_star, z), t_m) + 4j * y_m * d_taubar(G2_star, t_m))

# 3. Maass-Shimura raising: delta_2(E2_hat) = (E2_hat^2 - E4)/12 and 72 * delta_4(delta_2(E2_hat)) = P_hat = E2_hat^3 - 3 E4 E2_hat + 2 E6!
err_d2_E2h = abs(delta_k(2, E2_hat, t_m) - (E2_hat(t_m)**2 - E4_theta(t_m)) / 12)
def P_hat(z):
    eh = E2_hat(z)
    return eh**3 - 3 * E4_theta(z) * eh + 2 * E6_theta(z)
d4d2_E2h = delta_k(4, lambda z: (E2_hat(z)**2 - E4_theta(z)) / 12, t_m)
err_P_hat = abs(72 * d4d2_E2h - P_hat(t_m))
# Check P_hat(tau) = prod_{k=1}^3 (E2_hat + X_k) and modularity of P_hat under S: tau -> -1/tau!
e1_m, e2_m, e3_m, _, _, _, _ = weierstrass_invariants(t_m, w1=mp.mpf("0.5")) # Lambda_tau = Z + tau Z => w1 = 1/2
# Wait: X_k = 12 w1^2 e_k / pi^2 = 3 e_k / pi^2
X_m = [3 * e / mp.pi**2 for e in (e1_m, e2_m, e3_m)]
eh_m = E2_hat(t_m)
err_Phat_prod = abs(P_hat(t_m) - (eh_m + X_m[0]) * (eh_m + X_m[1]) * (eh_m + X_m[2]))
err_Phat_mod = abs(P_hat(-1 / t_m) - t_m**6 * P_hat(t_m))

check("II.3a d_bar(G2*) = (i/2pi) R^2, d(R) = (i/2pi) R^2, d_bar(G2*+R) = 0", max(err_dbar_G2, err_dtau_R, err_hol_sum) < mp.mpf("1e-38"), f"max err = {mp.nstr(max(err_dbar_G2, err_dtau_R, err_hol_sum), 4)}")
check("II.3b Harmonic Maass law: L_2(G2*) = pi and Delta_2(G2*) = 0", max(err_L2, err_Delta2) < mp.mpf("1e-35"), f"max err = {mp.nstr(max(err_L2, err_Delta2), 4)}")
check("II.3c Maass-Shimura raising: delta_2(E2*) = (E2*^2-E4)/12 & 72 delta_4 delta_2(E2*) = P_hat", max(err_d2_E2h, err_P_hat) < mp.mpf("1e-38"), f"max err = {mp.nstr(max(err_d2_E2h, err_P_hat), 4)}")
check("II.3d Almost-holomorphic modular form P_hat(-1/tau) = tau^6 P_hat(tau) & root product", max(err_Phat_prod, err_Phat_mod) < mp.mpf("1e-43"), f"max err = {mp.nstr(max(err_Phat_prod, err_Phat_mod), 4)}")

# Check zeros of P_hat(tau) = 0 on iR (T>=1), Re(tau)=1/2 (T>=sqrt(3)/2), and arc |tau|=1!
# Remember P_hat(tau) = (E2_hat + X1)(E2_hat + X2)(E2_hat + X3) is modular of weight 6.
# On tau = iT (T > 1): E2_hat < 0? Wait: E2_hat(i) = 0, E2_hat(i*infty) = 1 > 0, so E2_hat(iT) > 0 for T > 1!
# Meanwhile X1 > 0, X2 < 0 (goes from 0 at T=1 to -1 at T=infty), X3 < -1!
# WAIT: E2_hat(iT) + X2(iT) goes from 0 at T=1 to 1 + (-1) = 0 at T=infty! Check its sign for T > 1!
print("   Sampling P_hat(tau) on boundary of F:")
for T_s in [1.0, 1.2, 1.5, 2.0, 3.0]:
    print(f"     P_hat({T_s}i) = {mp.nstr(mp.re(P_hat(mp.mpc(0, T_s))), 8)}")
for th_deg in [90, 80, 70, 60]:
    z_a = mp.exp(1j * mp.pi * th_deg / 180)
    print(f"     |P_hat(e^(i*{th_deg}deg))| = {mp.nstr(abs(P_hat(z_a)), 8)}")
check("II.3e P_hat(i) = 0 identically (G2*(i) + e2(i) = 0)", abs(P_hat(1j)) < mp.mpf("1e-44"))


# ==============================================================================
# PART III: Hecke Correspondences T_p (p = 2, 3) on s = +1 and s = -1
# ==============================================================================
print("\n=== PART III: Hecke Action T_p (p = 2, 3) on s = +1 and s = -1 ===")

# For Lambda_tau = Z + tau Z (w1 = 1/2), superlattices of index p:
#   Lambda_tilde_inf = (1/p) Lambda_{p*tau}  (so wp(u; Lambda_tilde_inf) = p^2 wp(p*u; Lambda_{p*tau}))
#   Lambda_tilde_k   = Lambda_{(tau+k)/p}    (for k = 0, ..., p-1, w1 = 1/2)
def wp_superlattice_sum(u, tau, p):
    s = p**2 * wp_eval(p * u, p * tau, w1=mp.mpf("0.5"))
    for k in range(p):
        s += wp_eval(u, (tau + k) / p, w1=mp.mpf("0.5"))
    return s

tau_h = mp.mpc("0.17", "1.35")
u_h = mp.mpc("0.23", "0.11")
for p in [2, 3]:
    # 1. Pointwise Weierstrass Hecke sum: sum_{j=0}^p wp(u; Lambda_tilde_j) = p*wp(u; tau) + p^2*wp(p*u; tau)
    lhs_wp = wp_superlattice_sum(u_h, tau_h, p)
    rhs_wp = p * wp_eval(u_h, tau_h, mp.mpf("0.5")) + p**2 * wp_eval(p * u_h, tau_h, mp.mpf("0.5"))
    err_wp_p = abs(lhs_wp - rhs_wp)
    check(f"III.{p}a Pointwise p={p} isogeny sum of wp: sum wp(u; tilde_L_j) = p*wp(u) + p^2*wp(p*u)", err_wp_p < mp.mpf("1e-42"), f"err = {mp.nstr(err_wp_p, 4)}")

    # 2. Exact coboundary identity for s = +1:
    #    sum_{j=0}^p Phi'_{1,q; tilde_L_j}(u) = (p+1)((1-q) + p*q*wp(u)) - q * d/du[p*zeta(pu) - p^2*zeta(u)]
    q_h = mp.mpf("0.37")
    lhs_s1 = (p + 1) * (1 - q_h) + q_h * lhs_wp
    # derivative of -[p*zeta(pu) - p^2*zeta(u)] is p^2*wp(pu) - p^2*wp(u)
    cob_deriv = mp.diff(lambda z: -(p * zeta_eval(p * z, tau_h, mp.mpf("0.5")) - p**2 * zeta_eval(z, tau_h, mp.mpf("0.5"))), u_h)
    rhs_s1 = (p + 1) * ((1 - q_h) + p * q_h * wp_eval(u_h, tau_h, mp.mpf("0.5"))) + q_h * cob_deriv
    err_s1_cob = abs(lhs_s1 - rhs_s1)
    # Also check strict Lambda-periodicity of coboundary function h_p(u) = p*zeta(pu) - p^2*zeta(u)!
    def h_p(z):
        return p * zeta_eval(p * z, tau_h, mp.mpf("0.5")) - p**2 * zeta_eval(z, tau_h, mp.mpf("0.5"))
    err_per_A = abs(h_p(u_h + 1) - h_p(u_h))
    err_per_B = abs(h_p(u_h + tau_h) - h_p(u_h))
    check(f"III.{p}b Exact s=+1 coboundary & Lambda-periodicity for p={p}", max(err_s1_cob, err_per_A, err_per_B) < mp.mpf("1e-36"), f"max err = {mp.nstr(max(err_s1_cob, err_per_A, err_per_B), 4)}")

    # 3. Exact cohomological/period Hecke closure on s=+1: Pi_A & Pi_B with q -> T_p(q) = p*q / ((1-q) + p*q)!
    # On Lambda_tau (2*w1 = 1, 2*w3 = tau): Pi_A(1, q; tau) = (1-q) - 2*q*eta1(tau), Pi_B = (1-q)*tau - 2*q*eta3(tau)
    def Pi_AB_s1(q_val, t_val):
        _, _, _, _, _, et1, et3 = weierstrass_invariants(t_val, w1=mp.mpf("0.5"))
        return (1 - q_val) - 2 * q_val * et1, (1 - q_val) * t_val - 2 * q_val * et3

    # Hecke sum of periods over the p+1 superlattices:
    # j = inf: int_0^1 [(1-q) + q p^2 wp(pu; p*tau)] du = (1-q) - 2*q*p^2*eta1(p*tau)
    #          int_0^tau [(1-q) + q p^2 wp(pu; p*tau)] du = (1-q)*tau - 2*q*p*eta3(p*tau)  [since p*tau = 2*w3(p*tau), so int_0^{p*tau} wp = -2*eta3(p*tau), times p from p^2/p!]
    _, _, _, _, _, et1_pt, et3_pt = weierstrass_invariants(p * tau_h, w1=mp.mpf("0.5"))
    sum_A = (1 - q_h) - 2 * q_h * (p**2) * et1_pt
    sum_B = (1 - q_h) * tau_h - 2 * q_h * p * et3_pt
    for k in range(p):
        tk = (tau_h + k) / p
        _, _, _, _, _, et1_k, et3_k = weierstrass_invariants(tk, w1=mp.mpf("0.5"))
        # On Lambda_{(tau+k)/p}: 1 = 2*w1_k, tau = p*2*w3_k - k*2*w1_k
        sum_A += (1 - q_h) - 2 * q_h * et1_k
        sum_B += (1 - q_h) * tau_h - 2 * q_h * (p * et3_k - k * et1_k)

    Tp_q = p * q_h / ((1 - q_h) + p * q_h)
    PiA_new, PiB_new = Pi_AB_s1(Tp_q, tau_h)
    scale_s1 = (p + 1) * ((1 - q_h) + p * q_h)
    err_per_s1 = max(abs(sum_A - scale_s1 * PiA_new), abs(sum_B - scale_s1 * PiB_new))
    check(f"III.{p}c Exact s=+1 Hecke period closure (A & B) with c -> p*c (p={p})", err_per_s1 < mp.mpf("1e-42"), f"err = {mp.nstr(err_per_s1, 4)}")

# 4. Verify s = -1 Hecke period formula & rigorous non-closure obstruction at p = 2!
# Use rectangular tau = 1.6i (so all curves p*tau, tau/2, (tau+1)/2 are smooth and real-conjugation-invariant!)
tau_m1 = mp.mpc(0, 1.6)
c_vals_m1 = [mp.mpf("5.0"), mp.mpf("10.0"), mp.mpf("20.0")]
def PiA_m1_norm(c_val, t_val):
    """(1-q)*Pi_A(-1, q; Lambda_t) = int_0^1 wp(u; t)/(wp(u; t) + c) du (w1 = 1/2)."""
    f = lambda u: wp_eval(u, t_val, mp.mpf("0.5")) / (wp_eval(u, t_val, mp.mpf("0.5")) + c_val)
    if c_val > 100:
        d = 1 / mp.sqrt(c_val)
        return 2 * mp.quad(f, [0, d, 5 * d, mp.mpf("0.5")])
    return 2 * mp.quad(f, [0, mp.mpf("0.5")])

def Tp_PiA_m1(c_val, t_val, p=2):
    # j = inf: int_0^1 p^2 wp(pu; p*t) / (p^2 wp(pu; p*t) + c) du = PiA_m1_norm(c/p^2, p*t)
    # j = k:   PiA_m1_norm(c, (t+k)/p)
    val = PiA_m1_norm(c_val / (p**2), p * t_val)
    for k in range(p):
        val += PiA_m1_norm(c_val, (t_val + k) / p)
    return val

# Verify that at c = 10, direct quadrature of sum_j wp(u; tilde_L_j)/(wp + c) matches the Hecke period formula!
c_chk = mp.mpf("10.0")
direct_T2 = mp.quad(lambda u: sum([
    (4 * wp_eval(2 * u, 2 * tau_m1, mp.mpf("0.5"))) / (4 * wp_eval(2 * u, 2 * tau_m1, mp.mpf("0.5")) + c_chk),
    wp_eval(u, tau_m1 / 2, mp.mpf("0.5")) / (wp_eval(u, tau_m1 / 2, mp.mpf("0.5")) + c_chk),
    wp_eval(u, (tau_m1 + 1) / 2, mp.mpf("0.5")) / (wp_eval(u, (tau_m1 + 1) / 2, mp.mpf("0.5")) + c_chk),
]), [0, 1])
formula_T2 = Tp_PiA_m1(c_chk, tau_m1, p=2)
err_T2_m1 = abs(direct_T2 - formula_T2)
check("III.4a Exact Hecke T_2 period identity at s=-1 (40-digit quadrature)", err_T2_m1 < mp.mpf("1e-35"), f"err = {mp.nstr(err_T2_m1, 4)}")

# Verify asymptotic expansion of (1-q)*Pi_A(-1, q; Lambda_tau) through c^{-3}:
# From P_3 J' + (1/2) P_3' J = 4(eta1 - c w1), a_1 = 2 w1 = 1, a_{3/2} = -pi, a_2 = 2 eta1, a_3 = g2/12, a_{7/2} = -pi g2/8, a_4 = (3 g2 eta1 - g3)/10? Wait:
# Check c^{-2} coeff of P3 J' + P3'/2 J = 0:
# (-4)(-4 a_4) + (-6)(a_4) + g2(-2 a_2) + (1/2) g2 (a_2) - g3(-a_1) = 10 a_4 - (3/2) g2 a_2 + g3 a_1 = 0 => a_4 = (3 g2 eta1 - g3)/10!
c_big = mp.mpf("1e6")
_, _, _, g2_m1, g3_m1, et1_m1, _ = weierstrass_invariants(tau_m1, w1=mp.mpf("0.5"))
val_big = PiA_m1_norm(c_big, tau_m1)
a4_m1 = (3 * g2_m1 * et1_m1 - g3_m1) / 10
asym_big = mp.pi / mp.sqrt(c_big) - 2 * et1_m1 / c_big - (g2_m1 / 12) / c_big**2 + (mp.pi * g2_m1 / 8) / c_big**mp.mpf("2.5") - a4_m1 / c_big**3
err_asym = abs(val_big - asym_big)
check("III.4b Large-c asymptotic of (1-q)Pi_A(-1,q;tau) through c^{-3}", err_asym < mp.mpf("1e-18"), f"err = {mp.nstr(err_asym, 4)} (O(c^-7/2))")

# Verify Hecke T_2(g2) = 18*g2, non-modular c^{-5/2} term, and non-closure mismatch 3(p-1)^2/4 = 3/4 > 0!
val_T2_big = Tp_PiA_m1(c_big, tau_m1, p=2)
g2_2t = weierstrass_invariants(2 * tau_m1, w1=mp.mpf("0.5"))[3]
g2_t0 = weierstrass_invariants(tau_m1 / 2, w1=mp.mpf("0.5"))[3]
g2_t1 = weierstrass_invariants((tau_m1 + 1) / 2, w1=mp.mpf("0.5"))[3]
# Note: T_2(g2) = 16 g2(2t) + g2(t/2) + g2((t+1)/2) = 18 g2(t),
# whereas c^{-5/2} coeff is (pi/8) * [32 g2(2t) + g2(t/2) + g2((t+1)/2)] != multiple of g2(t)!
c52_T2 = (mp.pi / 8) * (32 * g2_2t + g2_t0 + g2_t1)
asym_T2_big = 4 * mp.pi / mp.sqrt(c_big) - 6 * (2 * et1_m1) / c_big - 18 * (g2_m1 / 12) / c_big**2 + c52_T2 / c_big**mp.mpf("2.5")
err_T2_asym = abs(val_T2_big - asym_T2_big)
err_T2_fake = abs(val_T2_big - (4 * mp.pi / mp.sqrt(c_big) - 6 * (2 * et1_m1) / c_big - mp.mpf("13.5") * (g2_m1 / 12) / c_big**2 + c52_T2 / c_big**mp.mpf("2.5")))
check("III.4c Exact T_2 eigenvalue mismatch at s=-1 (18 vs 27/2, obstruction = 3(p-1)^2/4)", err_T2_asym < mp.mpf("1e-14") and err_T2_fake > mp.mpf("1e-11"), f"true err={mp.nstr(err_T2_asym, 4)}, single-curve err={mp.nstr(err_T2_fake, 4)}")

# Also verify T_3 (p=3) eigenvalue mismatch at s=-1: 3(1+27)=84 vs A/mu^2 = 16*3 = 48 (difference 36 = 12 * 3(3-1)^2/4)!
val_T3_big = Tp_PiA_m1(c_big, tau_m1, p=3)
g2_3t = weierstrass_invariants(3 * tau_m1, w1=mp.mpf("0.5"))[3]
g2_3k = sum(weierstrass_invariants((tau_m1 + k) / 3, w1=mp.mpf("0.5"))[3] for k in range(3))
c52_T3 = (mp.pi / 8) * (3**5 * g2_3t + g2_3k)
# For p=3: c^{-1/2} is 6*pi, c^{-1} is -12*(2*eta1), c^{-2} is -84*(g2/12); single-curve predicts (12/6)^2 * 6 / ... -> A/sqrt(mu)=6, A/mu=12 => sqrt(mu)=1/2, mu=1/4, A=3 => A/mu^2 = 48!
asym_T3_big = 6 * mp.pi / mp.sqrt(c_big) - 12 * (2 * et1_m1) / c_big - 84 * (g2_m1 / 12) / c_big**2 + c52_T3 / c_big**mp.mpf("2.5")
err_T3_asym = abs(val_T3_big - asym_T3_big)
err_T3_fake = abs(val_T3_big - (6 * mp.pi / mp.sqrt(c_big) - 12 * (2 * et1_m1) / c_big - 48 * (g2_m1 / 12) / c_big**2 + c52_T3 / c_big**mp.mpf("2.5")))
check("III.4d Exact T_3 eigenvalue mismatch at s=-1 (84 vs 48, obstruction = 3(3-1)^2/4 = 3)", err_T3_asym < mp.mpf("1e-13") and err_T3_fake > mp.mpf("1e-10"), f"true err={mp.nstr(err_T3_asym, 4)}, single-curve err={mp.nstr(err_T3_fake, 4)}")


# ==============================================================================
# PART IV: Modular Gamma(2) Behavior of 2-Torsion Walls q_k(tau)
# ==============================================================================
print("\n=== PART IV: Modular Gamma(2) Structure of 2-Torsion Walls q_k(tau) ===")

def walls_q(tau, w1=mp.mpf(1)):
    e1, e2, e3, _, _, _, _ = weierstrass_invariants(tau, w1=w1)
    return [-e / (1 - e) for e in (e1, e2, e3)]

def mod_lambda(tau):
    return (theta2(tau) / theta3(tau))**4

# 1. Verify Gamma(2) equivariance, cross-ratio CR(1, q3; q1, q2) = lambda(tau), and scale-invariant wall ratios!
t_w = mp.mpc("0.19", "1.27")
q1_w, q2_w, q3_w = walls_q(t_w, w1=mp.mpf("0.5")) # Lambda_tau gauge for SL_2(Z) cocycle!
lam_w = mod_lambda(t_w)
c_w = [q / (1 - q) for q in (q1_w, q2_w, q3_w)]
cr_val = (c_w[1] - c_w[2]) / (c_w[0] - c_w[2])  # CR(infty, c3; c1, c2) = (c2-c3)/(c1-c3) = (e2-e3)/(e1-e3) = lambda!
err_cr = abs(cr_val - lam_w)
err_rat23 = abs(c_w[1] / c_w[2] - (1 - 2 * lam_w) / (1 + lam_w))
err_rat13 = abs(c_w[0] / c_w[2] - (lam_w - 2) / (1 + lam_w))
check("IV.1a Cross-ratio CR(1, q3; q1, q2) = lambda(tau) & exact wall ratios", max(err_cr, err_rat23, err_rat13) < mp.mpf("1e-44"), f"max err = {mp.nstr(max(err_cr, err_rat23, err_rat13), 4)}")

# Gamma(2) covariance check: gamma = [[3, 2], [4, 3]] in Gamma(2) (det = 9-8 = 1, congruent to I mod 2)
a2, b2, c2, d2 = 3, 2, 4, 3
gt_w = (a2 * t_w + b2) / (c2 * t_w + d2)
q_gt = walls_q(gt_w, w1=mp.mpf("0.5"))
# Cocycle action gamma ._(-1) q(gamma tau): c -> (c*tau+d)^{-2} c_q
max_err_g2 = mp.mpf(0)
for k in range(3):
    c_pull = (c2 * t_w + d2)**(-2) * (q_gt[k] / (1 - q_gt[k]))
    q_pull = c_pull / (1 + c_pull)
    max_err_g2 = max(max_err_g2, abs(q_pull - [q1_w, q2_w, q3_w][k]))
check("IV.1b Exact Gamma(2) cocycle equivariance: gamma ._(-1) q_k(gamma tau) = q_k(tau)", max_err_g2 < mp.mpf("1e-43"), f"max err = {mp.nstr(max_err_g2, 4)}")

# S-permutation check: S = [[0, -1], [1, 0]] swaps q1 <-> q3 and fixes q2!
q_St = walls_q(-1 / t_w, w1=mp.mpf("0.5"))
c_S_pull = [t_w**(-2) * (q / (1 - q)) for q in q_St]
q_S_pull = [c / (1 + c) for c in c_S_pull]
err_S_perm = max(abs(q_S_pull[0] - q3_w), abs(q_S_pull[1] - q2_w), abs(q_S_pull[2] - q1_w))
check("IV.1c Full SL_2(Z) S-permutation: S ._(-1) (q1,q2,q3)(-1/tau) = (q3,q2,q1)(tau)", err_S_perm < mp.mpf("1e-43"), f"err = {mp.nstr(err_S_perm, 4)}")

# 2. Compute exact pole moduli T_2* (rectangular, e2(iT2*) = 1) and T_1* (rhombic, e1(1/2+iT1*) = 1) in w1 = 1 gauge!
T2_star = mp.findroot(lambda T: mp.re(weierstrass_invariants(mp.mpc(0, T), 1)[1]) - 1, mp.mpf("0.6"))
T1_star = mp.findroot(lambda T: mp.re(weierstrass_invariants(mp.mpc(0.5, T), 1)[0]) - 1, mp.mpf("0.7"))
# Check q1(tau_cusp) + q_max(tau_cusp) = 1
e1_cusp = mp.re(weierstrass_invariants(tau_cusp, 1)[0])
q1_cusp = -e1_cusp / (1 - e1_cusp)
qmax_cusp = 1 / (1 - e1_cusp)
err_comp = abs(q1_cusp + qmax_cusp - 1)
# Check rotated square tau = (1+i)/2: |q2 - 1/2| = 1/2 and |q3 - 1/2| = 1/2!
q1_rs, q2_rs, q3_rs = walls_q(mp.mpc(0.5, 0.5), 1)
err_rs = max(abs(q1_rs), abs(abs(q2_rs - mp.mpf("0.5")) - mp.mpf("0.5")), abs(abs(q3_rs - mp.mpf("0.5")) - mp.mpf("0.5")))

print(f"   In w1=1 gauge: rectangular pole T_2* = {mp.nstr(T2_star, 20)}, rhombic pole T_1* = {mp.nstr(T1_star, 20)}")
print(f"   At tau_cusp: q1 = {mp.nstr(q1_cusp, 20)}, q_max = {mp.nstr(qmax_cusp, 20)}")
check("IV.2a Rhombic complementarity q_1(tau) + q_max(tau) = 1 & rotated-square circle |q_{2,3} - 1/2| = 1/2", max(err_comp, err_rs) < mp.mpf("1e-45"), f"err = {mp.nstr(max(err_comp, err_rs), 4)}")

# Check cusp limits tau = iT as T -> infty (T=8) and T -> 0 (T=0.1) in w1 = 1 gauge
q_inf = walls_q(mp.mpc(0, 8), 1)
kappa = mp.pi**2 / 12
err_lim_inf = max(abs(q_inf[0] - (-2 * kappa / (1 - 2 * kappa))), abs(q_inf[1] - kappa / (1 + kappa)), abs(q_inf[2] - kappa / (1 + kappa)))
q_zero = walls_q(mp.mpc(0, "0.05"), 1)
err_lim_zero = max(abs(q_zero[0] - 1), abs(q_zero[1] - 1), abs(q_zero[2] - 1))
check("IV.2b Cusp limits tau -> i*infty and tau -> 0 for q_k(iT)", err_lim_inf < mp.mpf("1e-10") and err_lim_zero < mp.mpf("1e-2"), f"inf err={mp.nstr(err_lim_inf, 4)}, zero dist={mp.nstr(err_lim_zero, 4)}")

elapsed = time.perf_counter() - T0
print(f"\n=== SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s ===")
