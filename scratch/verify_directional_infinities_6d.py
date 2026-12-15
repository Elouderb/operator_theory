"""
Verification script for:
  theorems/directional_infinities_6d.md
  (6D Boundary Compactification & Directional Complex Infinities)

Hard constraints:
  - <= 4 CPU threads (enforced via env vars + single-threaded Python)
  - Fast batched run (< 30 seconds)
  - High-precision mpmath (35 dps)
"""

import os
import sys
import time

for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[_k] = "4"

import mpmath as mp

mp.mp.dps = 35

t0 = time.perf_counter()
checks = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    checks.append((name, cond, detail))
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))


# =============================================================================
# Core helpers: Construction A & Wright omega
# =============================================================================
def phi_q(z, q):
    return (1 - q) * z + q * mp.log(z)


def wright_omega(t):
    """Wright omega(t) solving omega + log(omega) = t (principal log)."""
    k = int(mp.floor((mp.im(t) + mp.pi) / (2 * mp.pi)))
    return mp.lambertw(mp.exp(t), k)


def phi_q_inv_cont(w, q):
    alpha = (1 - q) / q
    t = w / q + mp.log(alpha)
    return wright_omega(t) / alpha


def phi_q_inv_W0(w, q):
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp(w / q), 0) / alpha


def A_q_cont(z1, z2, q):
    return phi_q_inv_cont(phi_q(z1, q) + phi_q(z2, q), q)


def A_q_W0(z1, z2, q):
    return phi_q_inv_W0(phi_q(z1, q) + phi_q(z2, q), q)


def M_q_cont(z, b, q):
    return phi_q_inv_cont(b * phi_q(z, q), q)


def M_q_W0(z, b, q):
    return phi_q_inv_W0(b * phi_q(z, q), q)


# =============================================================================
# Core helpers: Weierstrass wp, zeta on real lattice (2*w1, 2*w3) via Jacobi theta
# =============================================================================
class EllipticLattice:
    def __init__(self, w1, tau):
        self.w1 = mp.mpf(w1)
        self.tau = mp.mpc(tau)
        self.q_jac = mp.exp(mp.j * mp.pi * self.tau)
        self.q_tau = self.q_jac ** 2
        t2 = mp.jtheta(2, 0, self.q_jac)
        t3 = mp.jtheta(3, 0, self.q_jac)
        t4 = mp.jtheta(4, 0, self.q_jac)
        c = mp.pi / (2 * self.w1)
        self.e1 = mp.re((c ** 2) / 3 * (t3 ** 4 + t4 ** 4))
        self.e2 = mp.re((c ** 2) / 3 * (t2 ** 4 - t4 ** 4))
        self.e3 = mp.re(-(c ** 2) / 3 * (t2 ** 4 + t3 ** 4))
        self.g2 = -4 * (self.e1 * self.e2 + self.e2 * self.e3 + self.e3 * self.e1)
        self.g3 = 4 * self.e1 * self.e2 * self.e3
        t1p = mp.jtheta(1, 0, self.q_jac, derivative=1)
        t1ppp = mp.jtheta(1, 0, self.q_jac, derivative=3)
        self.eta1 = mp.re(-(mp.pi ** 2) / (12 * self.w1) * (t1ppp / t1p))

    def zeta(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q_jac)
        t1p = mp.jtheta(1, v, self.q_jac, derivative=1)
        return mp.re((self.eta1 / self.w1) * u + (mp.pi / (2 * self.w1)) * (t1p / t1))

    def wp(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q_jac)
        t1p = mp.jtheta(1, v, self.q_jac, derivative=1)
        t1pp = mp.jtheta(1, v, self.q_jac, derivative=2)
        c = mp.pi / (2 * self.w1)
        return mp.re(-self.eta1 / self.w1 - (c ** 2) * (t1pp * t1 - t1p ** 2) / (t1 ** 2))

    def wp_prime(self, u):
        w = self.wp(u)
        val = mp.sqrt(mp.re(4 * w ** 3 - self.g2 * w - self.g3))
        return -val if u < self.w1 else val


def F_sq(w, s, q):
    if s == 0:
        return w ** q
    return ((1 - q) + q * (w ** s)) ** (mp.mpf(1) / s)


print("=== GROUP 1: Part I.1 — Cardinal Rays of Construction A ===")
q = mp.mpf("0.35")
alpha = (1 - q) / q
c_q = q / (1 - q)

# 1A: Real +infty + i*b
b1 = mp.mpf("2.3")
c_val = mp.mpc("1.7", "0.6")
L_c = phi_q(c_val, q) / (1 - q)
R = mp.mpf("1e5")
z1 = R + mp.j * b1
exact_val = A_q_cont(z1, c_val, q)
asym_val = z1 + L_c - c_q * L_c / z1 + c_q * L_c * (2 * c_q + L_c) / (2 * z1 ** 2)
err_plus = abs(exact_val - asym_val)
check("I.1a +infty+ib exact Laurent expansion through O(R^-2)", err_plus < mp.mpf("1e-13"), f"err={mp.nstr(err_plus, 4)}")

# 1B: Real -infty + i*b: W0 exponential duality & exact sheet-switching threshold
R_neg = mp.mpf("35")
b_pos = mp.mpf("1.2")
c_real = mp.mpf("2.5")
val_W0 = A_q_W0(-R_neg + mp.j * b_pos, c_real, q)
asym_W0 = (-R_neg + mp.j * b_pos) * c_real * mp.exp(alpha * (-R_neg + mp.j * b_pos + c_real))
rel_err_W0 = abs(val_W0 - asym_W0) / abs(asym_W0)
check("I.1b -infty+ib principal W0 exponential duality to 0", rel_err_W0 < mp.mpf("1e-24"), f"rel_err={mp.nstr(rel_err_W0, 4)}")

b_0plus = mp.pi / alpha
val_0plus = A_q_W0(-R_neg + mp.j * b_0plus, c_real, q)
check(
    "I.1c -infty+i*pi/alpha approaches 0+ on W0 (Re>0, |Im/Re| ~ b/R)",
    mp.re(val_0plus) > 0 and abs(mp.im(val_0plus) / mp.re(val_0plus) + b_0plus / R_neg) < mp.mpf("1e-3"),
    f"val={mp.nstr(val_0plus, 5)}",
)

c_lhp = mp.mpc("1.5", "-0.8")
im_phi_c = mp.im(phi_q(c_lhp, q))
b_star = -im_phi_c / (1 - q)
R_sw = mp.mpf("40")
val_above = A_q_cont(-R_sw + mp.j * (b_star + mp.mpf("0.1")), c_lhp, q)
val_exact = A_q_cont(-R_sw + mp.j * b_star, c_lhp, q)
val_below = A_q_cont(-R_sw + mp.j * (b_star - mp.mpf("0.1")), c_lhp, q)
check(
    "I.1d -infty+ib sheet-switching threshold S(b,c)=0 (above->-infty, exact & below->0)",
    mp.re(val_above) < -30 and abs(val_exact) < mp.mpf("1e-20") and abs(val_below) < mp.mpf("1e-20"),
    f"above={mp.nstr(val_above, 4)}, exact={mp.nstr(val_exact, 4)}, below={mp.nstr(val_below, 4)}",
)

# 1C: Purely imaginary a + iR: sheet spiraling & continuous vs W0 staircase
a_im = mp.mpf("1.3")
Delta_R = 2 * mp.pi * q / (1 - q)
R_im = mp.mpf("1e5")
z_im = a_im + mp.j * R_im
val_im_cont = A_q_cont(z_im, c_real, q)
L_cr = phi_q(c_real, q) / (1 - q)
asym_im_cont = z_im + L_cr - c_q * L_cr / z_im + c_q * L_cr * (2 * c_q + L_cr) / (2 * z_im ** 2)
err_im_cont = abs(val_im_cont - asym_im_cont)
check("I.1e a+iR continuous inverse tracks iR+a+L_c to O(R^-3)", err_im_cont < mp.mpf("1e-13"), f"err={mp.nstr(err_im_cont, 4)}")

t1 = (phi_q(a_im + mp.j * R_im, q) + phi_q(c_real, q)) / q + mp.log(alpha)
t2 = (phi_q(a_im + mp.j * (R_im + Delta_R), q) + phi_q(c_real, q)) / q + mp.log(alpha)
k1 = int(mp.floor((mp.im(t1) + mp.pi) / (2 * mp.pi)))
k2 = int(mp.floor((mp.im(t2) + mp.pi) / (2 * mp.pi)))
check("I.1f a+iR exact Lambert-W sheet jump +1 per period Delta_R = 2*pi*q/(1-q)", k2 - k1 == 1, f"k1={k1}, k2={k2}")

R_jump = (mp.pi / 2 + 100 * 2 * mp.pi) / alpha
eps = mp.mpf("1e-8")
R_cross = mp.findroot(lambda r: mp.im(phi_q(a_im + mp.j * r, q) + phi_q(c_real, q)) - 201 * mp.pi * q, R_jump)
jump_diff = A_q_W0(a_im + mp.j * (R_cross + eps), c_real, q) - A_q_W0(a_im + mp.j * (R_cross - eps), c_real, q)
L_w0 = mp.log(R_im) + alpha * (a_im + c_real) + mp.log(alpha * c_real)
pred_W0_re = c_q * (L_w0 - mp.log(L_w0) + mp.log(L_w0) / L_w0)
val_W0_re = mp.re(A_q_W0(a_im + mp.j * R_im, c_real, q))
check(
    "I.1g a+iR principal W0 staircase real growth ~ c_q*(ln R - ln ln R + O(1)) & imaginary jump ~ -2*pi*i*c_q",
    abs(val_W0_re - pred_W0_re) < mp.mpf("5e-2") and mp.im(jump_diff) < -mp.mpf("0.9") * 2 * mp.pi * c_q,
    f"W0_re={mp.nstr(val_W0_re,6)} vs pred={mp.nstr(pred_W0_re,6)}, jump_im={mp.nstr(mp.im(jump_diff),4)} vs {mp.nstr(-2*mp.pi*c_q,4)}",
)


print("\n=== GROUP 2: Part I.2 — Conjugate-Infinity Law & Generalized (s,q) Scale Hierarchy ===")
# 2A: Balanced A_q(a + i*b*R, c - i*b*R) at R = 1e10 (plenty of headroom below 35 dps!)
a_c, c_c, b_c = mp.mpf("1.7"), mp.mpf("3.1"), mp.mpf("1.4")
R_big = mp.mpf("1e10")
val_conj = A_q_cont(a_c + mp.j * b_c * R_big, c_c - mp.j * b_c * R_big, q)
L_eff = mp.log(b_c * R_big)
K_conj = alpha * (a_c + c_c) + mp.log(alpha)
# Exact expansion of omega(2L + K) through O(1/L) + verify next O((ln L)^2 / L^2) remainder scale!
asym_conj_re = (
    2 * c_q * L_eff
    - c_q * mp.log(2 * c_q * L_eff)
    + (a_c + c_c)
    + c_q * (mp.log(2 * c_q * L_eff) - alpha * (a_c + c_c)) / (2 * L_eff)
)
# Also compute next term (ln(2L)^2 - 2*(1+K)*ln(2L) + K^2 + 2K) / (8 L^2) * c_q:
L2 = 2 * L_eff
next_term = c_q * (mp.log(L2) ** 2 - 2 * (1 + K_conj) * mp.log(L2) + K_conj ** 2 + 2 * K_conj) / (2 * L2 ** 2)
asym_conj_im = c_q * (c_c - a_c) / (b_c * R_big) * (1 - 1 / (2 * L_eff))
err_conj_re_1 = abs(mp.re(val_conj) - asym_conj_re)
err_conj_re_2 = abs(mp.re(val_conj) - (asym_conj_re + next_term))
rel_err_conj_im = abs(mp.im(val_conj) - asym_conj_im) / abs(asym_conj_im)
check(
    "I.2a Balanced conjugate A_q(a+ibR, c-ibR) exact through O(1/ln R) & O(1/(ln R)^2)",
    err_conj_re_1 < mp.mpf("6e-3") and err_conj_re_2 < mp.mpf("6e-4") and rel_err_conj_im < mp.mpf("5e-3"),
    f"err1={mp.nstr(err_conj_re_1, 4)}, err2={mp.nstr(err_conj_re_2, 4)}, rel_err_im={mp.nstr(rel_err_conj_im, 4)}",
)

# 2B: Unbalanced A_q^{cont}(a + i*b1*R, c - i*b2*R), b1 != b2
b1_u, b2_u = mp.mpf("2.5"), mp.mpf("1.1")
R_u = mp.mpf("1e6")
val_unbal = A_q_cont(a_c + mp.j * b1_u * R_u, c_c - mp.j * b2_u * R_u, q)
db = b1_u - b2_u
asym_unbal = (
    mp.j * db * R_u
    + c_q * mp.log(R_u)
    + (a_c + c_c)
    + c_q * mp.log(b1_u * b2_u / abs(db))
    - mp.j * (mp.pi * c_q / 2) * mp.sign(db)
)
err_unbal = abs(val_unbal - asym_unbal)
check("I.2b Unbalanced conjugate A_q(a+ib1R, c-ib2R) exact O(R)+O(ln R)+O(1)", err_unbal < mp.mpf("1e-4"), f"err={mp.nstr(err_unbal, 4)}")

# 2C: Generalized (s, q) scale hierarchy across ALL 5 regions using exact closed forms!
q_s = mp.mpf("0.4")
alpha_s = (1 - q_s) / q_s
c_qs = q_s / (1 - q_s)
a_s, c_s = mp.mpf("1.5"), mp.mpf("2.2")

# Region 1 (s = 2 > 1): Exact closed form Phi_{2,q}^{BC}(z) = sqrt((1-q)z^2+q) - sqrt(q)*asinh(sqrt(q)/(sqrt(1-q)*z)) - [1 - sqrt(q)*asinh(sqrt(c_q))]
def phi_s2_BC(z, q):
    s1q = mp.sqrt(1 - q)
    sq = mp.sqrt(q)
    f = lambda u: mp.sqrt((1 - q) * u ** 2 + q) - sq * mp.asinh(sq / (s1q * u))
    return f(z) - f(1)


c1_s2 = mp.sqrt(1 - q_s)
kappa_s2 = mp.sqrt(q_s) * mp.asinh(mp.sqrt(c_qs)) - 1
target_s2_lim = c1_s2 * (a_s + c_s) + 2 * kappa_s2
A_s2_lim = mp.findroot(lambda x: phi_s2_BC(x, q_s) - target_s2_lim, mp.mpf("3.0"))
R_s2t = mp.mpf("1e4")
w_s2 = phi_s2_BC(a_s + mp.j * R_s2t, q_s) + phi_s2_BC(c_s - mp.j * R_s2t, q_s)
A_s2_num = mp.findroot(lambda x: phi_s2_BC(x, q_s) - w_s2, A_s2_lim)
err_s2 = abs(A_s2_num - A_s2_lim)
# Note at s = 2, cos((s-1)*pi/2) = cos(pi/2) = 0, so the R^{-1} term cancels in Re(w), leaving O(R^{-2})!!
check(
    "I.2c Region 1 (s=2 > 1): A_{2,q}(a+iR, c-iR) -> exact finite constant O(1) (Re error O(R^-2)!)",
    err_s2 < mp.mpf("1e-7"),
    f"A_lim={mp.nstr(A_s2_lim, 10)}, A(R=1e4)={mp.nstr(A_s2_num, 10)}, diff={mp.nstr(err_s2, 4)}",
)

# Region 3 (s = 0.5 in (0, 1)): Exact closed form
def phi_half_BC(z, q):
    return (1 - q) ** 2 * (z - 1) + 4 * q * (1 - q) * (mp.sqrt(z) - 1) + (q ** 2) * mp.log(z)


s_mid = mp.mpf("0.5")
R_m1, R_m2 = mp.mpf("1e10"), mp.mpf("1e14")
w_m1 = phi_half_BC(a_s + mp.j * R_m1, q_s) + phi_half_BC(c_s - mp.j * R_m1, q_s)
w_m2 = phi_half_BC(a_s + mp.j * R_m2, q_s) + phi_half_BC(c_s - mp.j * R_m2, q_s)
coeff_half = 2 * q_s * mp.sin(mp.pi * s_mid / 2) / ((1 - q_s) * s_mid * (1 - s_mid))
A_m1 = mp.findroot(lambda x: phi_half_BC(x, q_s) - w_m1, coeff_half * R_m1 ** (1 - s_mid))
A_m2 = mp.findroot(lambda x: phi_half_BC(x, q_s) - w_m2, coeff_half * R_m2 ** (1 - s_mid))
pred_m2 = coeff_half * (R_m2 ** (1 - s_mid))
rel_m2 = abs(A_m2 - pred_m2) / abs(pred_m2)
slope_half = mp.log(mp.re(A_m2) / mp.re(A_m1)) / mp.log(R_m2 / R_m1)
check(
    "I.2d Region 3 (s=0.5): sublinear power law C*R^{0.5} verified",
    rel_m2 < mp.mpf("5e-4") and abs(slope_half - mp.mpf("0.5")) < mp.mpf("5e-4"),
    f"slope={mp.nstr(slope_half, 6)}, A/pred={mp.nstr(mp.re(A_m2/pred_m2), 7)}",
)

# Region 4 (s = 0 Box-Cox): exact linear K^{1/(1-q)}*R - (K^{q/(1-q)}/(1-q))*R^q + O(1)
R_0 = mp.mpf("1e8")
A_0_val = ((a_s + mp.j * R_0) ** (1 - q_s) + (c_s - mp.j * R_0) ** (1 - q_s) - 1) ** (1 / (1 - q_s))
K_0 = 2 * mp.sin(mp.pi * q_s / 2)
pred_0_full = (K_0 ** (1 / (1 - q_s))) * R_0 - (K_0 ** (q_s / (1 - q_s)) / (1 - q_s)) * (R_0 ** q_s)
rel_0 = abs(A_0_val - pred_0_full) / abs(pred_0_full)
check("I.2e Region 4 (s=0 Box-Cox): exact linear K^{1/(1-q)}*R + subleading O(R^q)", rel_0 < mp.mpf("1e-7"), f"rel_err={mp.nstr(rel_0, 4)}")

# Region 5 (s < 0): UNIVERSAL QUADRATIC R^2! Check s = -0.5, s = -1, s = -2!
def phi_mhalf_BC(z, q):
    u = mp.sqrt(z)
    f = lambda v: (2 / (q ** 2)) * (mp.log((1 - q) + q * v) + (1 - q) / ((1 - q) + q * v))
    return f(u) - f(1)


C_mhalf_th = mp.exp(-2 * mp.quad(lambda u: (1 - (1 + u) ** (-2)) / u, [0, alpha_s]))
C_mhalf_exact = (q_s ** 2) * mp.exp(-2 * (1 - q_s))
R_mh = mp.mpf("1e10")
w_mh = phi_mhalf_BC(a_s + mp.j * R_mh, q_s) + phi_mhalf_BC(c_s - mp.j * R_mh, q_s)
A_mh = mp.findroot(lambda x: phi_mhalf_BC(x, q_s) - w_mh, C_mhalf_exact * R_mh ** 2)
rel_mh = abs(A_mh / (C_mhalf_exact * R_mh ** 2) - 1)
check(
    "I.2f Region 5 (s=-0.5): quadratic R^2 with exact amplitude q^2*e^{-2(1-q)} (jump 1->2 at s=0-!)",
    rel_mh < mp.mpf("1e-4") and abs(C_mhalf_th - C_mhalf_exact) < mp.mpf("1e-25"),
    f"A/(C*R^2)={mp.nstr(mp.re(A_mh/(C_mhalf_exact*R_mh**2)), 8)}, C_exact={mp.nstr(C_mhalf_exact, 7)}",
)

A_m1 = (a_s + c_s) + q_s * ((a_s + mp.j * R_mh) * (c_s - mp.j * R_mh) - (a_s + c_s) + 1)
rel_m1 = abs(A_m1 / (q_s * R_mh ** 2) - 1)
check("I.2g Region 5 (s=-1): exact quadratic q*R^2", rel_m1 < mp.mpf("1e-9"), f"rel_err={mp.nstr(rel_m1, 4)}")

# Exact closed form at s = -2: Phi_{-2,q}^{BC}(z) = (asinh(sqrt(c_q)*z) - asinh(sqrt(c_q))) / sqrt(q)
def phi_m2_BC(z, q):
    sc = mp.sqrt(q / (1 - q))
    return (mp.asinh(sc * z) - mp.asinh(sc)) / mp.sqrt(q)


C_m2_exact = 2 * mp.sqrt(q_s) / (1 + mp.sqrt(q_s))
C_m2_quad = mp.exp(-mp.mpf("0.5") * mp.quad(lambda u: (1 - (1 + u) ** (-mp.mpf("0.5"))) / u, [0, alpha_s]))
w_m2t = phi_m2_BC(a_s + mp.j * R_mh, q_s) + phi_m2_BC(c_s - mp.j * R_mh, q_s)
A_m2t = mp.sinh(mp.sqrt(q_s) * w_m2t + mp.asinh(mp.sqrt(c_qs))) / mp.sqrt(c_qs)
rel_m2t = abs(A_m2t / (C_m2_exact * R_mh ** 2) - 1)
check(
    "I.2h Region 5 (s=-2): exact quadratic R^2 with closed-form amplitude 2*sqrt(q)/(1+sqrt(q))",
    rel_m2t < mp.mpf("1e-9") and abs(C_m2_exact - C_m2_quad) < mp.mpf("1e-25"),
    f"C_m2={mp.nstr(C_m2_exact, 9)}, rel_err={mp.nstr(rel_m2t, 4)}",
)


print("\n=== GROUP 3: Part I.3 — Strip 2 with Complex Infinities ===")
R_s2 = mp.mpf("1e5")
for b_s2 in [mp.mpf("2"), mp.mpf("-1"), mp.mpf("-2")]:
    val_ms = M_q_cont(a_im + mp.j * R_s2, b_s2, q)
    asym_ms = (
        mp.j * b_s2 * R_s2
        + c_q * (b_s2 - 1) * mp.log(R_s2)
        + a_im * b_s2
        - c_q * mp.log(abs(b_s2))
        + mp.j * (mp.pi * c_q / 2) * (b_s2 - mp.sign(b_s2))
    )
    err_ms = abs(val_ms - asym_ms)
    check(f"I.3a M_q^cont(a+iR, b={int(b_s2)}) exact asymptotic", err_ms < mp.mpf("5e-4"), f"err={mp.nstr(err_ms, 4)}")

val_ms_W0 = M_q_W0(a_im + mp.j * R_s2, mp.mpf("-2"), q)
asym_ms_W0 = (a_im + mp.j * R_s2) ** (-2) * mp.exp(-2 * alpha * (a_im + mp.j * R_s2))
rel_ms_W0 = abs(val_ms_W0 - asym_ms_W0) / abs(asym_ms_W0)
check("I.3b M_q^{(0)}(a+iR, -2) decays algebraically as R^-2", rel_ms_W0 < mp.mpf("1e-9"), f"rel_err={mp.nstr(rel_ms_W0, 4)}")

a_exp = mp.mpf("2.5")
Phi_a = phi_q(a_exp, q)
Delta_R_exp = 2 * mp.pi * q / abs(Phi_a)
R_0e = mp.mpf("7.3")
per_err = abs(M_q_W0(a_exp, mp.j * (R_0e + Delta_R_exp), q) - M_q_W0(a_exp, mp.j * R_0e, q))
check("I.3c M_q^{(0)}(a, iR) exact periodicity Delta_R = 2*pi*q/|Phi_q(a)|", per_err < mp.mpf("1e-30"), f"err={mp.nstr(per_err, 4)}")

q_star = mp.e / (mp.e + 1)
Phi_a_star = phi_q(a_exp, q_star)
R_cusp = mp.pi * q_star / Phi_a_star
val_cusp = M_q_W0(a_exp, mp.j * R_cusp, q_star)
check("I.3d Critical rank q*=e/(e+1) hits Lambert branch point M_q = -e (sqrt cusp)", abs(val_cusp + mp.e) < mp.mpf("1e-16"), f"val={mp.nstr(val_cusp, 8)}")

R_e_big = mp.mpf("1e5")
val_e_cont = M_q_cont(a_exp, mp.j * R_e_big, q)
asym_e_cont = (
    mp.j * (Phi_a / (1 - q)) * R_e_big
    - c_q * mp.log(abs(Phi_a) * R_e_big / (1 - q))
    - mp.j * (mp.pi * c_q / 2) * mp.sign(Phi_a)
)
err_e_cont = abs(val_e_cont - asym_e_cont)
check("I.3e M_q^cont(a, iR) exact linear-imag + log-real drift", err_e_cont < mp.mpf("5e-4"), f"err={mp.nstr(err_e_cont, 4)}")


print("\n=== GROUP 4: Part II.1 — Tropical Elliptic Collapse s -> +/-infty ===")
lat_I = EllipticLattice(1, mp.j)
check("II.1a Regime I check (tau=i, w1=1 => e1 > 1)", lat_I.e1 > 1, f"e1={mp.nstr(lat_I.e1, 8)}")

q_t = mp.mpf("0.4")
u_test = mp.mpf("0.6")
s_hi = mp.mpf("400")
phi_I_hi = mp.quad(lambda t: F_sq(lat_I.wp(t), s_hi, q_t), [lat_I.w1, u_test])
phi_I_trop_pos = -(lat_I.zeta(u_test) - lat_I.eta1)
err_I_pos_raw = phi_I_hi - phi_I_trop_pos
pred_I_pos_1s = (mp.log(q_t) / s_hi) * phi_I_trop_pos
check(
    "II.1b Regime I s->+infty: exact 1/s convergence to -(zeta(u)-eta1)",
    abs(err_I_pos_raw / pred_I_pos_1s - 1) < mp.mpf("5e-3"),
    f"ratio={mp.nstr(err_I_pos_raw/pred_I_pos_1s, 6)}",
)

L_I_lo = mp.quad(lambda t: F_sq(lat_I.wp(t), -s_hi, q_t), [0, lat_I.w1])
err_I_lo_raw = 2 * L_I_lo - 2 * lat_I.w1
pred_I_lo_1r = -2 * lat_I.w1 * mp.log(1 - q_t) / s_hi
check(
    "II.1c Regime I s->-infty: exact 1/|s| convergence of 2L to 2*w1",
    abs(err_I_lo_raw / pred_I_lo_1r - 1) < mp.mpf("5e-3"),
    f"ratio={mp.nstr(err_I_lo_raw/pred_I_lo_1r, 6)}",
)

lat_II = EllipticLattice(2, mp.j)
u1 = mp.findroot(lambda u: lat_II.wp(u) - 1, mp.mpf("1.0"))
wp_p_u1 = lat_II.wp_prime(u1)
check(
    "II.1d Regime II (tau=i, w1=2): 0 < e1 < 1 and wp(u1)=1",
    0 < lat_II.e1 < 1 and abs(lat_II.wp(u1) - 1) < mp.mpf("1e-30"),
    f"e1={mp.nstr(lat_II.e1, 7)}, u1={mp.nstr(u1, 10)}, wp'(u1)={mp.nstr(wp_p_u1, 8)}",
)

twoL_minf_exact = 2 * u1 + 2 * (lat_II.zeta(u1) - lat_II.eta1)
twoL_minf_quad = 2 * mp.quad(lambda t: min(mp.mpf(1), lat_II.wp(t)), [0, u1, lat_II.w1])
check(
    "II.1e Regime II exact circumference 2L_{-infty} = 2*u1 + 2*(zeta(u1)-eta1)",
    abs(twoL_minf_exact - twoL_minf_quad) < mp.mpf("1e-30"),
    f"2L_minf={mp.nstr(twoL_minf_exact, 12)}, err={mp.nstr(abs(twoL_minf_exact-twoL_minf_quad), 4)}",
)

C1_II = 2 * (-u1 * mp.log(1 - q_t) - (lat_II.zeta(u1) - lat_II.eta1) * mp.log(q_t))
twoL_r400 = 2 * mp.quad(lambda t: F_sq(lat_II.wp(t), -mp.mpf("400"), q_t), [0, u1, lat_II.w1])
ratio_II_1r = (twoL_r400 - twoL_minf_exact) / (C1_II / 400)
check(
    "II.1f Regime II 2L_{-r} exact O(1/r) asymptotic coefficient",
    abs(ratio_II_1r - 1) < mp.mpf("2e-2"),
    f"ratio={mp.nstr(ratio_II_1r, 6)}",
)

u_out = mp.mpf("0.5")
u_in = mp.mpf("1.5")
phi_II_p_out_exact = (u1 - lat_II.w1) - (lat_II.zeta(u_out) - lat_II.zeta(u1))
phi_II_p_in_exact = u_in - lat_II.w1
phi_II_p_out_s = mp.quad(lambda t: F_sq(lat_II.wp(t), mp.mpf("400"), q_t), [lat_II.w1, u1, u_out])
phi_II_p_in_s = mp.quad(lambda t: F_sq(lat_II.wp(t), mp.mpf("400"), q_t), [lat_II.w1, u_in])
pred_in_1s = (u_in - lat_II.w1) * mp.log(1 - q_t) / 400
pred_out_1s = ((u1 - lat_II.w1) * mp.log(1 - q_t) - (lat_II.zeta(u_out) - lat_II.zeta(u1)) * mp.log(q_t)) / 400
check(
    "II.1g Regime II s->+infty exact piecewise C1 generator & 1/s law (inner & outer zones)",
    abs((phi_II_p_in_s - phi_II_p_in_exact) / pred_in_1s - 1) < mp.mpf("2e-2")
    and abs((phi_II_p_out_s - phi_II_p_out_exact) / pred_out_1s - 1) < mp.mpf("2e-2"),
    f"in_ratio={mp.nstr((phi_II_p_in_s-phi_II_p_in_exact)/pred_in_1s, 5)}, out_ratio={mp.nstr((phi_II_p_out_s-phi_II_p_out_exact)/pred_out_1s, 5)}",
)

s_cr = mp.mpf("500")
xi_test = mp.mpf("0.7")
u_cr = u1 + xi_test / s_cr
w_cr = lat_II.wp(u_cr)
wp_p_cr = lat_II.wp_prime(u_cr)
phi_pp_exact = q_t * (w_cr ** (s_cr - 1)) * (((1 - q_t) + q_t * (w_cr ** s_cr)) ** (1 / s_cr - 1)) * wp_p_cr
fermi_pred = (q_t * mp.exp(wp_p_u1 * xi_test) / ((1 - q_t) + q_t * mp.exp(wp_p_u1 * xi_test))) * wp_p_u1
check(
    "II.1h Corner boundary layer u1+xi/s: Phi'' -> exact Fermi-Dirac step",
    abs(phi_pp_exact - fermi_pred) / abs(fermi_pred) < mp.mpf("5e-3"),
    f"exact={mp.nstr(phi_pp_exact, 7)}, fermi={mp.nstr(fermi_pred, 7)}",
)

c_qt = q_t / (1 - q_t)
s_dilog = mp.mpf("200")
corner_num = mp.quad(
    lambda t: F_sq(lat_II.wp(t), s_dilog, q_t) - (q_t ** (1 / s_dilog)) * lat_II.wp(t),
    [u1 - mp.mpf("0.2"), u1],
) + mp.quad(
    lambda t: F_sq(lat_II.wp(t), s_dilog, q_t) - ((1 - q_t) ** (1 / s_dilog)),
    [u1, u1 + mp.mpf("0.2")],
)
corner_pred = (mp.pi ** 2 / 6 + mp.mpf("0.5") * (mp.log(c_qt) ** 2)) / (abs(wp_p_u1) * (s_dilog ** 2))
check(
    "II.1i Exact dilogarithm O(1/s^2) corner bump area = (pi^2/6 + 0.5*(ln c_q)^2)/(|wp'(u1)|*s^2)",
    abs(corner_num / corner_pred - 1) < mp.mpf("1e-2"),
    f"ratio={mp.nstr(corner_num/corner_pred, 6)}",
)

lat_nod = EllipticLattice(2, mp.mpf("6") * mp.j)
u1_nod = mp.findroot(lambda u: lat_nod.wp(u) - 1, mp.mpf("1.0"))
twoL_nod = 2 * u1_nod + 2 * (lat_nod.zeta(u1_nod) - lat_nod.eta1)
w1_n = mp.mpf("2")
th1_n = mp.asin(1 / mp.sqrt(4 * (w1_n ** 2) / (mp.pi ** 2) + mp.mpf(1) / 3))
u1_trig = 2 * w1_n * th1_n / mp.pi
twoL_trig = 2 * u1_trig + (mp.pi / w1_n) * mp.cot(th1_n) - (mp.pi ** 2 / (6 * w1_n ** 2)) * (w1_n - u1_trig)
check(
    "II.1j Corner commutativity: lim_{tau->i*infty} 2L_{-infty}(tau) matches exact trigonometric formula",
    abs(twoL_nod - twoL_trig) < mp.mpf("1e-14"),
    f"diff={mp.nstr(abs(twoL_nod - twoL_trig), 4)}",
)


print("\n=== GROUP 5: Part II.2 — Antipodal Rank Boundary q -> +/-infty ===")
def A_inf_plus(a, b):
    return -mp.lambertw(-a * b * mp.exp(-(a + b)), -1)


def A_inf_minus(a, b):
    return -mp.lambertw(-a * b * mp.exp(-(a + b)), 0)


check(
    "II.2a Rational antipodal s=1: A_infty^+(2,2) = 4 and A_infty^+(3, 3/2) = 9/2 identically on L1",
    abs(A_inf_plus(mp.mpf(2), mp.mpf(2)) - 4) < mp.mpf("1e-32")
    and abs(A_inf_plus(mp.mpf(3), mp.mpf("1.5")) - mp.mpf("4.5")) < mp.mpf("1e-32"),
    f"2[inf]2={mp.nstr(A_inf_plus(2,2),10)}, 3[inf](3/2)={mp.nstr(A_inf_plus(3,1.5),10)}",
)


def A_q_upper_largeq(a, b, q_big):
    al = (1 - q_big) / q_big
    return mp.lambertw(al * a * b * mp.exp(al * (a + b)), -1) / al


a_ap, b_ap = mp.mpf("2.3"), mp.mpf("3.7")
val_qpos = A_q_upper_largeq(a_ap, b_ap, mp.mpf("1e10"))
val_qneg = A_q_upper_largeq(a_ap, b_ap, mp.mpf("-1e10"))
val_qinf = A_inf_plus(a_ap, b_ap)
check(
    "II.2b Projective gluing q->+infty and q->-infty converge to identical A_infty^+",
    abs(val_qpos - val_qinf) < mp.mpf("1e-8") and abs(val_qneg - val_qinf) < mp.mpf("1e-8"),
    f"d(+inf)={mp.nstr(abs(val_qpos-val_qinf),4)}, d(-inf)={mp.nstr(abs(val_qneg-val_qinf),4)}",
)

twoL_m1_inf = 2 * mp.quad(lambda t: lat_I.wp(t) / (lat_I.wp(t) - 1), [0, lat_I.w1])
q_big_m1 = mp.mpf("1e8")
twoL_m1_qbig = 2 * mp.quad(lambda t: abs(q_big_m1 * lat_I.wp(t) / ((1 - q_big_m1) * lat_I.wp(t) + q_big_m1)), [0, lat_I.w1])
check(
    "II.2c Elliptic s=-1 Regime I antipodal q->+/-infty stays smooth compact S1-phase",
    abs(twoL_m1_qbig - twoL_m1_inf) < mp.mpf("1e-6"),
    f"2L_m1_inf={mp.nstr(twoL_m1_inf, 10)}, diff={mp.nstr(abs(twoL_m1_qbig-twoL_m1_inf), 4)}",
)


print("\n=== GROUP 6: Part II.3 — Elliptic r -> +infty Boundedness vs. Classical Explosion ===")
# Fast Newton inverter for s = 1 elliptic Phi_C
def phi_C(lat, u, q_val, C_val):
    return (1 - q_val) * (u - lat.w1) - q_val * (lat.zeta(u) - lat.eta1) + C_val


def dphi_C(lat, u, q_val):
    return (1 - q_val) + q_val * lat.wp(u)


def inv_phi_C(lat, y, q_val, C_val):
    # Safe damped Newton on (0, 2*w1)
    lo, hi = mp.mpf("1e-10"), 2 * lat.w1 - mp.mpf("1e-10")
    x = lat.w1
    for _ in range(30):
        f = phi_C(lat, x, q_val, C_val) - y
        if abs(f) < mp.mpf("1e-28"):
            return x
        if f < 0:
            lo = x
        else:
            hi = x
        df = dphi_C(lat, x, q_val)
        x_new = x - f / df
        if x_new <= lo or x_new >= hi:
            x = (lo + hi) / 2
        else:
            x = x_new
    return x


def cheb_build(func, a_dom, b_dom, N=28):
    """Build exact Chebyshev polynomial representation on [a_dom, b_dom] for fast smooth evaluation."""
    xs = [mp.mpf("0.5") * (a_dom + b_dom) + mp.mpf("0.5") * (b_dom - a_dom) * mp.cos(mp.pi * (k + mp.mpf("0.5")) / N) for k in range(N)]
    fs = [func(x) for x in xs]
    coeffs = []
    for j in range(N):
        s = mp.mpf(0)
        for k in range(N):
            s += fs[k] * mp.cos(mp.pi * j * (k + mp.mpf("0.5")) / N)
        coeffs.append((mp.mpf(2) / N) * s)
    coeffs[0] /= 2

    def eval_fn(x):
        t = (2 * x - (a_dom + b_dom)) / (b_dom - a_dom)
        # Clenshaw
        b1 = mp.mpf(0)
        b2 = mp.mpf(0)
        for c in reversed(coeffs[1:]):
            b0 = 2 * t * b1 - b2 + c
            b2 = b1
            b1 = b0
        return t * b1 - b2 + coeffs[0]

    def eval_df(x):
        # Derivative of Chebyshev series
        N_c = len(coeffs)
        d = [mp.mpf(0)] * N_c
        if N_c >= 2:
            d[N_c - 2] = 2 * (N_c - 1) * coeffs[N_c - 1]
        for j in range(N_c - 3, -1, -1):
            d[j] = d[j + 2] + 2 * (j + 1) * coeffs[j + 1]
        d[0] /= 2
        t = (2 * x - (a_dom + b_dom)) / (b_dom - a_dom)
        b1 = mp.mpf(0)
        b2 = mp.mpf(0)
        for c in reversed(d[1:]):
            b0 = 2 * t * b1 - b2 + c
            b2 = b1
            b1 = b0
        return (t * b1 - b2 + d[0]) * (2 / (b_dom - a_dom))

    return eval_fn, eval_df


def build_next_rung(f, df, p_star, x0=mp.mpf("1")):
    """
    Construct the next real-height Koenigs rung L_{n+1}(y) on [0, infty) via exact
    Chebyshev fit of F on [0, 1] + exact integer-shift iteration f^{floor(y)}.
    Zero global overshoot across integer elbows!
    """
    lam = df(p_star)

    def psi_raw(x):
        y = x
        n = 0
        while abs(y - p_star) > mp.mpf("1e-14") and n < 120:
            y = f(y)
            n += 1
        return (y - p_star) / (lam ** n)

    fx0 = f(x0)
    psi_c, dpsi_c = cheb_build(psi_raw, x0, fx0, N=26)
    psi_x0 = psi_c(x0)

    def F_unit(frac):
        if frac == 0:
            return x0
        if frac == 1:
            return fx0
        tgt = (lam ** frac) * psi_x0
        x = x0 + frac * (fx0 - x0)
        lo, hi = x0, fx0
        for _ in range(20):
            val = psi_c(x) - tgt
            if abs(val) < mp.mpf("1e-24"):
                return x
            if val < 0:
                lo = x
            else:
                hi = x
            x_new = x - val / dpsi_c(x)
            x = x_new if (lo < x_new < hi) else (lo + hi) / 2
        return x

    F_u, dF_u = cheb_build(F_unit, mp.mpf(0), mp.mpf(1), N=26)

    def F_all(y):
        m = int(mp.floor(y))
        cur = F_u(y - m)
        for _ in range(m):
            cur = f(cur)
        return cur

    def dF_all(y):
        m = int(mp.floor(y))
        cur = F_u(y - m)
        deriv = dF_u(y - m)
        for _ in range(m):
            deriv *= df(cur)
            cur = f(cur)
        return deriv

    abel_err = abs(F_all(mp.mpf("1.37")) - f(F_all(mp.mpf("0.37"))))
    return F_all, dF_all, lam, abel_err


def find_fp(f, df, lo, hi):
    x = (lo + hi) / 2
    for _ in range(45):
        val = f(x) - x
        if abs(val) < mp.mpf("1e-22"):
            return x
        if val > 0:
            lo = x
        else:
            hi = x
        x_new = x - val / (df(x) - 1)
        x = x_new if (lo < x_new < hi) else (lo + hi) / 2
    return x


# Case A: Bistable upper branch (tau=i, w1=1, I=(0,2), s=1, q=0.5, C=1.5*C_cusp, a=1.6 > a_high)
q_ell = mp.mpf("0.5")
C_cusp_I = lat_I.w1 * F_sq(lat_I.e1, 1, q_ell)
C_bist = mp.mpf("1.5") * C_cusp_I
a_A = mp.mpf("1.6")
phi_a_A = phi_C(lat_I, a_A, q_ell, C_bist)
L0_A_raw = lambda x: inv_phi_C(lat_I, x * phi_a_A, q_ell, C_bist)
dL0_A_raw = lambda x: phi_a_A / dphi_C(lat_I, L0_A_raw(x), q_ell)
p0_A = find_fp(L0_A_raw, dL0_A_raw, a_A, mp.mpf("1.999"))
U_A = L0_A_raw(mp.mpf("2"))
L0_A, dL0_A = cheb_build(L0_A_raw, mp.mpf("1"), mp.mpf("2"), N=28)

L1_A, dL1_A, lam0_A, err1_A = build_next_rung(L0_A, dL0_A, p0_A)
p1_A = find_fp(L1_A, dL1_A, a_A, p0_A - mp.mpf("1e-10"))
L2_A, dL2_A, lam1_A, err2_A = build_next_rung(L1_A, dL1_A, p1_A)
p2_A = find_fp(L2_A, dL2_A, a_A, p1_A - mp.mpf("1e-10"))
L3_A, dL3_A, lam2_A, err3_A = build_next_rung(L2_A, dL2_A, p2_A)
p3_A = find_fp(L3_A, dL3_A, a_A, p2_A - mp.mpf("1e-10"))
max_err_A = max(err1_A, err2_A, err3_A)

check(
    "II.3a Elliptic bistable upper-branch (w1=1, a=1.6): p0>p1>p2>p3>a & L_n(2) decreases strictly",
    a_A < p3_A < p2_A < p1_A < p0_A < U_A < 2
    and L3_A(mp.mpf("2")) < L2_A(mp.mpf("2")) < L1_A(mp.mpf("2")) < L0_A_raw(mp.mpf("2"))
    and max_err_A < mp.mpf("1e-20"),
    f"p=[{mp.nstr(p0_A,7)},{mp.nstr(p1_A,7)},{mp.nstr(p2_A,7)},{mp.nstr(p3_A,7)}], L_n(2)=[{mp.nstr(L0_A_raw(2),7)},{mp.nstr(L1_A(2),7)},{mp.nstr(L2_A(2),7)},{mp.nstr(L3_A(2),7)}], err={mp.nstr(max_err_A,3)}",
)

# Case B (SHOWSTOPPER): w1=2 (I=(0,4)), C=0 (center-gauge), a = 2.5 > 2 (ABOVE classical explosion threshold!)
a_B = mp.mpf("2.5")
phi_a_B = phi_C(lat_II, a_B, q_ell, mp.mpf("0"))
L0_B_raw = lambda x: inv_phi_C(lat_II, x * phi_a_B, q_ell, mp.mpf("0"))
dL0_B_raw = lambda x: phi_a_B / dphi_C(lat_II, L0_B_raw(x), q_ell)
p0_B = find_fp(L0_B_raw, dL0_B_raw, a_B, mp.mpf("3.999"))
U_B = L0_B_raw(mp.mpf("4"))
L0_B, dL0_B = cheb_build(L0_B_raw, mp.mpf("1"), mp.mpf("4"), N=32)

L1_B, dL1_B, lam0_B, err1_B = build_next_rung(L0_B, dL0_B, p0_B)
p1_B = find_fp(L1_B, dL1_B, a_B, p0_B - mp.mpf("1e-10"))
L2_B, dL2_B, lam1_B, err2_B = build_next_rung(L1_B, dL1_B, p1_B)
p2_B = find_fp(L2_B, dL2_B, a_B, p1_B - mp.mpf("1e-10"))
L3_B, dL3_B, lam2_B, err3_B = build_next_rung(L2_B, dL2_B, p2_B)
p3_B = find_fp(L3_B, dL3_B, a_B, p2_B - mp.mpf("1e-10"))
L4_B, dL4_B, lam3_B, err4_B = build_next_rung(L3_B, dL3_B, p3_B)
p4_B = find_fp(L4_B, dL4_B, a_B, p3_B - mp.mpf("1e-10"))
max_err_B = max(err1_B, err2_B, err3_B, err4_B)

Ls_2 = [L0_B_raw(mp.mpf("2")), L1_B(mp.mpf("2")), L2_B(mp.mpf("2")), L3_B(mp.mpf("2")), L4_B(mp.mpf("2"))]
ps_B = [p0_B, p1_B, p2_B, p3_B, p4_B]
check(
    "II.3b Elliptic a=2.5 > 2 (w1=2, I=(0,4)): L_n(2) INCREASES yet SQUEEZED below decreasing ceilings p^(n) < 4!",
    (Ls_2[0] < Ls_2[1] < Ls_2[2] < Ls_2[3] < Ls_2[4] < ps_B[4] < ps_B[3] < ps_B[2] < ps_B[1] < ps_B[0] < U_B < 4)
    and max_err_B < mp.mpf("1e-20"),
    f"L_n(2)={[mp.nstr(v,7) for v in Ls_2]} < p^(n)={[mp.nstr(v,7) for v in reversed(ps_B)]}, gap={mp.nstr(ps_B[4]-Ls_2[4],4)}, err={mp.nstr(max_err_B,3)}",
)

check(
    "II.3c Crossing between L1 and L0 for a > 2: L1(2) > L0(2) yet L1(p1) = p1 < L0(p1)",
    L1_B(mp.mpf("2")) > L0_B_raw(mp.mpf("2")) and L1_B(p1_B) < L0_B_raw(p1_B),
    f"L1(2)-L0(2)={mp.nstr(L1_B(2)-L0_B_raw(2),5)}, L1(p1)-L0(p1)={mp.nstr(L1_B(p1_B)-L0_B_raw(p1_B),5)}",
)

elapsed = time.perf_counter() - t0
passed = sum(1 for _, ok, _ in checks if ok)
print(f"\n=== SUMMARY: {passed}/{len(checks)} checks passed in {elapsed:.2f}s ===")
if passed != len(checks):
    sys.exit(1)
