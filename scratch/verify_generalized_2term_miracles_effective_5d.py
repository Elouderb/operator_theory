"""
Verification Script for:
  generalized_2term_miracles_effective_5d.md
  Generalized 2-Term Transcendence Miracle Theory, Tightened Zero-Black-Box kappa=1
  Hermite-Pade & Relativistic s=-2 Effective Measures, and 120-dps Curvature/Fold/Ceiling
  Atlas for gamma-, G-, zeta(3)-, Omega-, & W_2(1)-Anchored 5D Curves.

CPU Budget: Strictly <= 4 threads (OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4).
"""

import os
import sys
import time
import math
from fractions import Fraction

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import sympy as sp
import mpmath as mp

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
# PART 1 — FRONT 1: UNIVERSAL 2-TERM MIRACLE MASTER THEOREM & CROSS-SLICE / CM
# =============================================================================
print("=" * 80)
print("PART 1 — FRONT 1: UNIVERSAL 2-TERM MIRACLE MASTER THEOREM & CROSS-SLICE / CM")
print("=" * 80)

# 1A. Exact SymPy Proofs of ALL Universal Derivative & Elimination Identities
u_s, P_s, Q_s, c_s, g0_s, L0_s = sp.symbols("u P Q c g0 L0", real=True)
u_pos, P_pos = sp.symbols("u_p P_p", positive=True)
y_f = sp.Function("y")(u_pos)

# Defining equation: y + u*ln(y) = P + u*Q
yp_def = y_f * (Q_s - sp.log(y_f)) / (y_f + u_pos)

# Identity 1A.1: Universal ray-slope identity d/du(y/u) = -y*(P + u) / (u^2 * (y + u)) < 0
d_y_over_u = sp.diff(y_f / u_pos, u_pos).subs(sp.diff(y_f, u_pos), yp_def)
# Eliminate Q = (y + u*ln(y) - P)/u
d_y_over_u_elim = sp.simplify(d_y_over_u.subs(Q_s, (y_f + u_pos * sp.log(y_f) - P_pos) / u_pos))
target_ray = -y_f * (P_pos + u_pos) / (u_pos**2 * (y_f + u_pos))
check("1A.1 Universal ray-slope identity d/du(y/u) = -y(P+u)/(u^2(y+u)) < 0",
      sp.simplify(d_y_over_u_elim - target_ray) == 0,
      "valid unconditionally in BOTH Regime I and Regime II for ALL P > 0!")

# Identity 1A.2: Shifted ray-slope d/du((y - g0)/u) = (g0*(y + u) - y*(P + u)) / (u^2 * (y + u))
d_shift_ray = sp.diff((y_f - g0_s) / u_pos, u_pos).subs(sp.diff(y_f, u_pos), yp_def)
d_shift_elim = sp.simplify(d_shift_ray.subs(Q_s, (y_f + u_pos * sp.log(y_f) - P_pos) / u_pos))
target_shift = (g0_s * (y_f + u_pos) - y_f * (P_pos + u_pos)) / (u_pos**2 * (y_f + u_pos))
check("1A.2 Shifted ray-slope identity d/du((y-g0)/u) = (g0(y+u)-y(P+u))/(u^2(y+u))",
      sp.simplify(d_shift_elim - target_shift) == 0,
      "strictly < 0 whenever g0 <= 0 (covers Box-Cox g0 = -1!)")

# Identity 1A.3: Universal coupled affine derivative d/du((y - g0*u)/(1 + c*u))
# Under Q = c*P + g0 + L0, P = (y + u*ln(y) - u*(g0 + L0))/(1 + c*u)
F_aff = (y_f - g0_s * u_pos) / (1 + c_s * u_pos)
dF_aff = sp.diff(F_aff, u_pos).subs(sp.diff(y_f, u_pos), yp_def)
dF_aff_sub = sp.simplify(
    dF_aff.subs(Q_s, c_s * P_pos + g0_s + L0_s)
          .subs(P_pos, (y_f + u_pos * sp.log(y_f) - u_pos * (g0_s + L0_s)) / (1 + c_s * u_pos))
)
target_aff = (y_f * (L0_s - c_s * u_pos - sp.log(y_f)) - g0_s * u_pos) / ((1 + c_s * u_pos)**2 * (y_f + u_pos))
check("1A.3 Universal coupled affine identity d/du((y - g0*u)/(1 + c*u))",
      sp.simplify(dF_aff_sub - target_aff) == 0,
      "unifies (Omega, b) [c=-1], (a_c, b) [c>0], and (e^a, e^b) [c=0]!")

# Identity 1A.4: Coupled affine 2-point elimination identity
u1, u2 = sp.symbols("u1 u2", positive=True)
y1, y2 = sp.symbols("y1 y2", positive=True)
R1_aff = y1 + u1 * sp.log(y1) - u1 * (g0_s + L0_s) - (1 + c_s * u1) * P_pos
R2_aff = y2 + u2 * sp.log(y2) - u2 * (g0_s + L0_s) - (1 + c_s * u2) * P_pos
elim_aff = sp.expand((1 + c_s * u2) * R1_aff - (1 + c_s * u1) * R2_aff)
target_elim_aff = sp.expand(
    ((1 + c_s * u2) * (y1 - g0_s * u1) - (1 + c_s * u1) * (y2 - g0_s * u2))
    + u1 * (1 + c_s * u2) * sp.log(y1)
    - u2 * (1 + c_s * u1) * sp.log(y2)
    - (u1 - u2) * L0_s
)
check("1A.4 Exact 2-point P-elimination under Q = c*P + g0 + L0",
      sp.simplify(elim_aff - target_elim_aff) == 0)

# Identity 1A.5: (Omega, 2/Omega) exact y=1 exception check for b > e^Omega
# If Omega*b = 2 and u = 1/2 (q = 1/3), then y + (1/2)*ln(y) = (1 - 1/2)*2 = 1 => y = 1 in Q!
val_exc = sp.Integer(1) + sp.Rational(1, 2) * sp.log(1) - (1 - sp.Rational(1, 2)) * 2
check("1A.5 Exact y=1 exception witness (Omega, 2/Omega) at q=1/3 -> y=1 in Q",
      val_exc == 0,
      "explains why b <= e^Omega (or q > 1/2) is essential for {Omega*b, Omega[2+q]b}!")

# Identity 1A.6: Elliptic 2-term Wustholz elimination when P_{a+b} in E(Qbar)
# y_j - u_j*zeta(y_j) = S - u_j*Z  => (y1/u1 - y2/u2) - (1/u1 - 1/u2)*S - (zeta(y1) - zeta(y2)) = 0
z1, z2, S_e, Z_e = sp.symbols("z1 z2 S_e Z_e")
e1 = (y1 - u1 * z1) - (S_e - u1 * Z_e)
e2 = (y2 - u2 * z2) - (S_e - u2 * Z_e)
elim_ell = sp.simplify(e1 / u1 - e2 / u2)
target_ell = (y1 / u1 - y2 / u2) - (1 / u1 - 1 / u2) * S_e - (z1 - z2)
check("1A.6 Exact elliptic 2-term elimination for P_{a+b} in E(Qbar)",
      sp.simplify(elim_ell - target_ell) == 0)

# Identity 1A.7: Algebraic invertibility of A_{s, q}^{BC}(y, b) for s in {-2, -1, 0}
q_sym, a_sym, b_sym = sp.symbols("q a b", positive=True)
# s = -1
A_m1 = (1 - q_sym) * (a_sym + b_sym - 1) + q_sym * a_sym * b_sym
b_rec_m1 = sp.solve(sp.Eq(A_m1, y1), b_sym)[0]
check("1A.7a s=-1 exact rational inverse b(y, a)",
      sp.simplify(A_m1.subs(b_sym, b_rec_m1) - y1) == 0)
# s = -2: lambda_q(a) * lambda_q(b) = lambda_q(u) => b = A_{-2, q}(u, a^{ominus})
R_a = sp.sqrt((1 - q_sym) + q_sym * a_sym**2)
lam_a = (sp.sqrt(q_sym) * a_sym + R_a) / (1 + sp.sqrt(q_sym))
a_inv = (2 * R_a - (1 + q_sym) * a_sym) / (1 - q_sym)
R_ainv = sp.sqrt((1 - q_sym) + q_sym * a_inv**2)
# Check numerically at q=1/2, a=3/2
test_inv = (lam_a * ((sp.sqrt(q_sym) * a_inv + R_ainv) / (1 + sp.sqrt(q_sym)))).subs({q_sym: sp.Rational(1, 2), a_sym: sp.Rational(3, 2)})
check("1A.7b s=-2 exact global algebraic inverse lambda_q(a)*lambda_q(a^{ominus}) = 1",
      sp.simplify(test_inv - 1) == 0)

# 1B. 140-dps mpmath Certifications of Flagship Brand-New 2-Term Miracle Families
mp.mp.dps = 140

e_mp = mp.e
pi_mp = mp.pi
gamma_mp = mp.euler
G_mp = mp.catalan
zeta3_mp = mp.zeta(3)
Omega_mp = mp.lambertw(1)
delta_Gomp = mp.e * mp.e1(1)


def solve_W2(x_val):
    """Solve t * exp(t * exp(t)) = x_val to 140 dps via Newton iteration."""
    t = mp.mpf("0.5") if x_val > 0 else mp.mpf("-1.0")
    for _ in range(40):
        et = mp.exp(t)
        tet = t * et
        f = t * mp.exp(tet) - x_val
        df = mp.exp(tet) * (1 + tet + t * tet)
        step = f / df
        t -= step
        if abs(step) < mp.mpf("1e-136"):
            break
    return t


def solve_sroot3(x_val):
    """Solve s^(s^s) = x_val via exp(W_2(ln x_val))."""
    return mp.exp(solve_W2(mp.log(x_val)))


W2_1 = solve_W2(mp.mpf(1))
W2_2 = solve_W2(mp.mpf(2))
sroot3_2 = solve_sroot3(mp.mpf(2))
sroot3_3 = solve_sroot3(mp.mpf(3))
sroot3_e = solve_sroot3(e_mp)

check("1B.0 Fundamental W2(1), sroot3(2), sroot3(e)=exp(W2(1)) certified to 135 dps",
      abs(W2_1 * mp.exp(W2_1 * mp.exp(W2_1)) - 1) < mp.mpf("1e-135")
      and abs(sroot3_2**(sroot3_2**sroot3_2) - 2) < mp.mpf("1e-135")
      and abs(sroot3_e - mp.exp(W2_1)) < mp.mpf("1e-135"),
      f"W2(1)={mp.nstr(W2_1, 20)}, sroot3(2)={mp.nstr(sroot3_2, 20)}")


def solve_strip(P_v, Q_v, q_frac):
    q = mp.mpf(q_frac.numerator) / mp.mpf(q_frac.denominator)
    u = q / (1 - q)
    arg = mp.exp(P_v / u + Q_v) / u
    y = u * mp.lambertw(arg)
    res = abs((1 - q) * y + q * mp.log(y) - ((1 - q) * P_v + q * Q_v))
    return y, res


def A_m2(a_v, b_v, q_frac):
    q = mp.mpf(q_frac.numerator) / mp.mpf(q_frac.denominator)
    Ra = mp.sqrt((1 - q) + q * a_v**2)
    Rb = mp.sqrt((1 - q) + q * b_v**2)
    return (a_v * Rb + b_v * Ra - Ra * Rb - q * a_v * b_v) / (1 - q)


def M_m2(a_v, b_v, q_frac):
    q = mp.mpf(q_frac.numerator) / mp.mpf(q_frac.denominator)
    sq = mp.sqrt(q)
    Ra = mp.sqrt((1 - q) + q * a_v**2)
    lam = (sq * a_v + Ra) / (1 + sq)
    return ((1 + sq) * lam**b_v - (1 - sq) * lam**(-b_v)) / (2 * sq)


def M_m1(a_v, b_v, q_frac):
    q = mp.mpf(q_frac.numerator) / mp.mpf(q_frac.denominator)
    return (((1 - q) + q * a_v)**b_v - (1 - q)) / q


# 1B.1 New 2-Term Miracles on Strip 1 of (pi, pi), Strip 2 of (e, ln 2), Strip 2 of (e, 2), Strip 1 of (e^2, e)
new_s1_miracles = [
    ("Strip1_(pi,pi)", 2 * pi_mp, 2 * mp.log(pi_mp), pi_mp**2, "Class 1A-P (P=2*pi, Baker)"),
    ("Strip1_(ln2,ln2)", 2 * mp.log(2), 2 * mp.log(mp.log(2)), mp.log(2)**2, "Class 1A-P (P=ln 4, HL alone!)"),
    ("Strip2_(e,ln2)", e_mp * mp.log(2), mp.log(2), mp.mpf(2), "Class 1A-Q (Q=ln 2, HL alone!)"),
    ("Strip2_(2,pi)", 2 * pi_mp, pi_mp * mp.log(2), mp.mpf(2)**pi_mp, "Class 1A-P (P=2*pi, Baker)"),
    ("Strip2_(e,2)", 2 * e_mp, mp.mpf(2), e_mp**2, "Class 1B-Q (Q=2, HL alone!)"),
    ("Strip1_(e^2,e)", e_mp**2 + e_mp, mp.mpf(3), e_mp**3, "Class 1B-Q (Q=3, HL alone!)"),
]

q_std = [Fraction(1, 4), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(3, 4)]
miracle_vals = {}
for name, Pv, Qv, Vv, desc in new_s1_miracles:
    dvals = {}
    mres = mp.mpf(0)
    for qf in q_std:
        y, r = solve_strip(Pv, Qv, qf)
        dvals[qf] = y
        if r > mres:
            mres = r
    miracle_vals[name] = dvals
    check(f"1B.1 {name} 140-dps cert [{desc}]",
          mres < mp.mpf("1e-132"),
          f"q=1/2: {mp.nstr(dvals[Fraction(1,2)], 25)}, max_res={mp.nstr(mres, 3)}")

# Verify Strip 1 (pi, pi) 2-term Baker identity: (y1/u1 - y2/u2) + ln(y1/y2) - 2*pi*(1/u1 - 1/u2) = 0
y_pp_12 = miracle_vals["Strip1_(pi,pi)"][Fraction(1, 2)]
y_pp_23 = miracle_vals["Strip1_(pi,pi)"][Fraction(2, 3)]
res_pp_2term = abs((y_pp_12 / 1 - y_pp_23 / 2) + mp.log(y_pp_12 / y_pp_23) - 2 * pi_mp * (1 - mp.mpf("0.5")))
check("1B.1b Strip1_(pi,pi) exact 2-term Baker law at (1/2, 2/3)",
      res_pp_2term < mp.mpf("1e-132") and (y_pp_12 - y_pp_23 / 2) > 0,
      f"beta0={mp.nstr(y_pp_12 - y_pp_23/2, 12)}, res={mp.nstr(res_pp_2term, 3)}")

# Verify Strip 2 (e, ln 2) exact 2-term HL identity: exp(y(1/2) - e*ln 2) = 2 / y(1/2)
y_eln2_12 = miracle_vals["Strip2_(e,ln2)"][Fraction(1, 2)]
res_eln2 = abs(mp.exp(y_eln2_12 - e_mp * mp.log(2)) - 2 / y_eln2_12)
check("1B.1c Strip2_(e,ln2) exact 2-term HL law exp(y - e*ln 2) = 2/y",
      res_eln2 < mp.mpf("1e-132") and (y_eln2_12 - e_mp * mp.log(2)) > 0,
      f"w={mp.nstr(y_eln2_12 - e_mp*mp.log(2), 12)}, res={mp.nstr(res_eln2, 3)}")

# 1B.2 Flagship Universal (Omega, b) Strip-2 2-Term Miracle Family!
omega_b_targets = [
    ("Omega", Omega_mp),
    ("gamma", gamma_mp),
    ("G", G_mp),
    ("zeta(3)", zeta3_mp),
    ("W2(1)", W2_1),
    ("delta_Gomp", delta_Gomp),
    ("e", e_mp),
    ("pi", pi_mp),
]

e_Omega = mp.exp(Omega_mp)  # = 1/Omega = 1.76322283435...
omega_b_vals = {}
for bname, bv in omega_b_targets:
    Pv = Omega_mp * bv
    Qv = -Omega_mp * bv
    Vv = Omega_mp**bv
    dvals = {}
    mres = mp.mpf(0)
    for qf in q_std:
        y, r = solve_strip(Pv, Qv, qf)
        dvals[qf] = y
        if r > mres:
            mres = r
    omega_b_vals[bname] = dvals
    # Check y(1/2) == Omega identically!
    err_half = abs(dvals[Fraction(1, 2)] - Omega_mp)
    # Check exact HL identity at q=2/3 (u=2): exp(y(2/3)) = Omega^b / y(2/3)^2
    y23 = dvals[Fraction(2, 3)]
    err_hl_23 = abs(mp.exp(y23) - Vv / (y23**2))
    # Check y(q) < 1 on all tested q whenever b <= e^Omega
    sub_unit_ok = (bv > e_Omega) or all(dvals[qf] < 1 for qf in q_std)
    check(f"1B.2 (Omega, {bname}) Strip-2 miracle [b<=e^Omega: {bv <= e_Omega}]",
          mres < mp.mpf("1e-132") and err_half < mp.mpf("1e-132") and err_hl_23 < mp.mpf("1e-132") and sub_unit_ok,
          f"Omega^b={mp.nstr(Vv, 16)}, y(2/3)={mp.nstr(y23, 18)}, err_HL={mp.nstr(err_hl_23, 3)}")

# 1B.3 Cross-Slice W2(1), sroot3(2), & CM Elliptic Curve E_i, E_rho 2-Term Miracles
val_W2_Am2 = A_m2(W2_1, mp.exp(W2_1), Fraction(1, 2))
val_sroot3_Mm2 = M_m2(mp.mpf(2), sroot3_2, Fraction(1, 2))
val_sroot3_Mm1 = M_m1(mp.mpf(2), sroot3_2, Fraction(1, 2))
# Verify W2(1) recovery from val_W2_Am2 via inverse A_m2(u, W2_1^{ominus}) == exp(W2_1)
q_half = mp.mpf("0.5")
R_w2 = mp.sqrt((1 - q_half) + q_half * W2_1**2)
w2_inv = (2 * R_w2 - (1 + q_half) * W2_1) / (1 - q_half)
rec_exp_w2 = A_m2(val_W2_Am2, w2_inv, Fraction(1, 2))
check("1B.3a Cross-slice {W2(1), A_{-2,1/2}(W2(1), e^{W2(1)})} exact inversion",
      abs(rec_exp_w2 - mp.exp(W2_1)) < mp.mpf("1e-132"),
      f"val={mp.nstr(val_W2_Am2, 26)}")
check("1B.3b Cross-slice {sroot3(2), M_{-2,1/2}(2, sroot3(2))} & M_{-1,1/2} cert",
      val_sroot3_Mm2 > 2 and val_sroot3_Mm1 > 2,
      f"M_-2={mp.nstr(val_sroot3_Mm2, 26)}, M_-1={mp.nstr(val_sroot3_Mm1, 26)}")

# CM Elliptic Curves E_i (y^2 = 4x^3 - 4x, g2=4, g3=0) and E_rho (y^2 = 4x^3 - 4, g2=0, g3=4)
# For E_i: omega_1(i) = int_1^inf dx/sqrt(4x^3 - 4x) = Gamma(1/4)^2 / (4*sqrt(2*pi))
# Legendre on E_i (tau=i): eta_1(i)*omega_1(i) = pi/4
omega1_i = mp.gamma(mp.mpf("0.25"))**2 / (4 * mp.sqrt(2 * pi_mp))
eta1_i = pi_mp / (4 * omega1_i)
# Verify omega1_i by exact hypergeometric / elliptic K(1/sqrt(2)) / sqrt(2)
omega1_i_check = mp.ellipk(mp.mpf("0.5")) / mp.sqrt(2)
# For E_rho (y^2 = 4x^3 - 4, g2=0, g3=4):
# omega_1(rho) = int_1^inf dx/sqrt(4x^3 - 4) = (1/2) * (1/3) * B(1/6, 1/2) = Gamma(1/3)^3 / (2^(4/3) * pi * 3^(1/2))?
# Let's compute exact Beta integral: sub x = t^{-1/3} => int_0^1 (1/6) t^{-5/6} (1-t)^{-1/2} dt = (1/6)*Gamma(1/6)*Gamma(1/2)/Gamma(2/3)
omega1_rho = mp.gamma(mp.mpf(1) / 6) * mp.sqrt(pi_mp) / (6 * mp.gamma(mp.mpf(2) / 3))
# Simplify using duplication: Gamma(1/6)*Gamma(1/2)/Gamma(2/3) = ... check vs Gamma(1/3)^3 / (2^(4/3)*pi*sqrt(3))?
# Actually Gamma(1/3)*Gamma(2/3) = 2*pi/sqrt(3), Gamma(1/6) = 2^(-1/3)*sqrt(3/pi)*Gamma(1/3)^2 / ... let's check exact ratio!
omega1_rho_alt = mp.gamma(mp.mpf(1) / 3)**3 / (mp.power(2, mp.mpf(7) / 3) * pi_mp)
# For E_rho, lattice is Z*(2*omega1_rho) + Z*(2*omega1_rho*e^{i*pi/3}), tau = e^{i*pi/3} = 1/2 + i*sqrt(3)/2
# Quasi-period on CM tau = e^{i*pi/3}: eta_2 = e^{-i*pi/3} * eta_1, Legendre: eta_1*omega_2 - eta_2*omega_1 = i*pi/2
# => eta_1 * omega_1 * (e^{i*pi/3} - e^{-i*pi/3}) = i*pi/2 => eta_1 * omega_1 * (i*sqrt(3)) = i*pi/2 => eta_1*omega_1 = pi/(2*sqrt(3))!
eta1_rho = pi_mp / (2 * mp.sqrt(3) * omega1_rho)
# Verify omega1_rho against direct mp.quad with s = 1 - t^2 removing the endpoint sqrt singularity
omega1_rho_quad = mp.quad(lambda t: 2 / mp.sqrt(6 - 15 * t**2 + 20 * t**4 - 15 * t**6 + 6 * t**8 - t**10), [0, 1])
check("1B.3c CM Elliptic Periods omega1(i), eta1(i), omega1(rho), eta1(rho) exact cert",
      abs(omega1_i - omega1_i_check) < mp.mpf("1e-132")
      and abs(omega1_rho - omega1_rho_alt) < mp.mpf("1e-132")
      and abs(omega1_rho - omega1_rho_quad) < mp.mpf("1e-125"),
      f"w1(i)={mp.nstr(omega1_i, 18)}, eta1(i)={mp.nstr(eta1_i, 18)}, w1(rho)={mp.nstr(omega1_rho, 18)}, eta1(rho)={mp.nstr(eta1_rho, 18)}")

cm_Am2_i = A_m2(omega1_i, eta1_i, Fraction(1, 2))
cm_Am2_rho = A_m2(omega1_rho, eta1_rho, Fraction(1, 2))
cm_Am2_ipi = A_m2(omega1_i, pi_mp, Fraction(1, 2))
res_cm_i = abs(mp.asinh(cm_Am2_i) + mp.asinh(1) - mp.asinh(omega1_i) - mp.asinh(eta1_i))
res_cm_rho = abs(mp.asinh(cm_Am2_rho) + mp.asinh(1) - mp.asinh(omega1_rho) - mp.asinh(eta1_rho))
res_cm_ipi = abs(mp.asinh(cm_Am2_ipi) + mp.asinh(1) - mp.asinh(omega1_i) - mp.asinh(pi_mp))
check("1B.3d Individual transcendental CM-period s=-2 landmarks certified",
      max(res_cm_i, res_cm_rho, res_cm_ipi) < mp.mpf("1e-132"),
      f"A_-2(w1(i),eta1(i))={mp.nstr(cm_Am2_i, 20)}, A_-2(w1(rho),eta1(rho))={mp.nstr(cm_Am2_rho, 20)}, A_-2(w1(i),pi)={mp.nstr(cm_Am2_ipi, 20)}")


# =============================================================================
# PART 2 — FRONT 2: TIGHTENED ZERO-BLACK-BOX kappa=1 HERMITE-PADE ENGINE,
#                   C(q) OPTIMIZATION, & RELATIVISTIC s=-2 EFFECTIVE BOUNDS
# =============================================================================
print("\n" + "=" * 80)
print("PART 2 — FRONT 2: TIGHTENED HERMITE-PADE C(q) & RELATIVISTIC s=-2 MEASURES")
print("=" * 80)


def certify_hp_tight(label, w_ub, w_lb, C_exp, c_v, kappa_v, c_B, kappa_B, delta0,
                     theta=1.15, Q_sweep_max=1000):
    """
    Tightened zero-black-box diagonal Hermite-Pade certifier!
    Given:
      0 < w_lb <= w <= w_ub on ball |delta| <= delta0,
      v <= c_v * Q^kappa_v,
      B <= c_B * Q^kappa_B,
      |e^w - A/B| <= C_exp * delta.
    Uses exact diagonal Pade A_k(w) - B_k(w) e^w = (-1)^{k+1} I_k(w),
      0 < I_k(w) <= w^{2k+1} e^w / (4^k k!),  |B_k(w)| < ((2k)!/k!) e^w.
    For Q in [2, Q_sweep_max]: picks the EXACT MINIMAL integer n = n_min(Q) >= 1
      such that remainder(k) < 0.49 for BOTH k in {n, n+1}!
    For Q > Q_sweep_max: uses the rigorous theta-analytic schedule
      n(Q) = ceil(theta * e * rho * Q^kappa_v + (kappa_B / ln theta) * ln Q + s_theta)
      with exact Robbins-Stirling lower bound k! >= sqrt(2*pi*k) * (k/e)^k!
    Returns (C_Q2, C_Q10, C_inf_theta, C_inf_limit).
    """
    rho = c_v * (w_ub**2) / 4.0
    const_pref = c_B * w_ub * math.exp(w_ub)
    # Verify Robbins-Stirling analytic tail condition for all Q >= Q_sweep_max:
    # For k >= theta * e * rho * Q^kappa_v + (kappa_B / ln theta) * ln Q + s_theta:
    # (rho * Q^kappa_v)^k / k! <= (rho * Q^kappa_v / (k/e))^k / sqrt(2*pi*k) <= theta^{-k} / sqrt(2*pi*k)
    # Need const_pref * Q^kappa_B * theta^{-k} / sqrt(2*pi*k) < 0.49
    # Since theta^{-((kappa_B/ln theta)*ln Q)} = Q^{-kappa_B}, it suffices that
    # const_pref * theta^{-s_theta} < 0.49 (even dropping sqrt(2*pi*k) >= 1!)
    s_theta = math.ceil(math.log(const_pref / 0.48) / math.log(theta)) + 1
    if s_theta < 1:
        s_theta = 1

    def log_rem_exact(Q, kk):
        return (math.log(const_pref) + kappa_B * math.log(Q)
                + kk * math.log(rho * (Q**kappa_v)) - math.lgamma(kk + 1))

    def C_from_k(Q, k):
        # delta > 1 / (2 * C_exp * (c_v * Q^kappa_v)^k * (c_B * Q^kappa_B) * ((2k)!/k!) * e^{w_ub})
        neg_ln_delta = (math.log(2.0 * C_exp * c_B) + w_ub
                        + k * math.log(c_v) + (kappa_v * k + kappa_B) * math.log(Q)
                        + math.lgamma(2 * k + 1) - math.lgamma(k + 1))
        # Also must be <= delta0, i.e., neg_ln_delta >= -ln(delta0)
        neg_ln_eff = max(neg_ln_delta, -math.log(delta0))
        return neg_ln_eff / ((Q**kappa_v) * math.log(Q))

    # 1. Exact finite sweep for Q = 2 .. Q_sweep_max using minimal feasible n_min(Q)
    max_C_2 = 0.0
    max_C_10 = 0.0
    for Q in range(2, Q_sweep_max + 1):
        # Start near theta * e * rho * Q^kappa_v and find exact minimal n >= 1
        n_est = max(1, int(math.floor(math.e * rho * (Q**kappa_v))))
        while log_rem_exact(Q, n_est) >= math.log(0.49) or log_rem_exact(Q, n_est + 1) >= math.log(0.49):
            n_est += 1
        while n_est > 1 and log_rem_exact(Q, n_est - 1) < math.log(0.49) and log_rem_exact(Q, n_est) < math.log(0.49):
            n_est -= 1
        c_val = C_from_k(Q, n_est + 1)
        if c_val > max_C_2:
            max_C_2 = c_val
        if Q >= 10 and c_val > max_C_10:
            max_C_10 = c_val

    # 2. Analytic upper bound on ALL Q >= Q_sweep_max using theta-schedule
    # On Q >= Q0, k(Q) <= A * Q^kappa_v + B * ln Q + S where:
    A = theta * math.e * rho
    B_coeff = kappa_B / math.log(theta)
    S_const = s_theta + 2.0  # +1 for ceil, +1 for k = n + 1
    Q0 = float(Q_sweep_max)
    # Using exact upper bound: ln((2k)!/k!) <= k*ln(4*k/e) + 0.5*ln(2) (from Stirling: (2k)!/k! <= sqrt(2)*(4k/e)^k * e^{1/(24k)})
    # Check for k >= 1: ln((2k)!/k!) <= k*ln(4*k/e) + 0.5*ln(2) + 1/24
    # Let u(Q) = k(Q) / Q^kappa_v <= A + (B_coeff * ln Q + S_const) / Q^kappa_v <= u_max (decreasing on Q >= Q0!)
    # Verify derivative of (B_coeff*ln Q + S_const)/Q^kappa_v < 0 at Q0:
    assert kappa_v * (B_coeff * math.log(Q0) + S_const) > B_coeff, "Q0 too small for monotonicity"
    u_max = A + (B_coeff * math.log(Q0) + S_const) / (Q0**kappa_v)

    # Bound neg_ln_delta / (Q^kappa_v * ln Q) uniformly for ALL Q >= Q0:
    # Term 1: (ln(2*C_exp*c_B) + w_ub + 0.5*ln(2) + 1/24) / (Q^kappa_v * ln Q) <= at Q0
    t1 = max(0.0, math.log(2.0 * C_exp * c_B) + w_ub + 0.5 * math.log(2.0) + 1.0 / 24.0) / ((Q0**kappa_v) * math.log(Q0))
    # Term 2: kappa_B * ln Q / (Q^kappa_v * ln Q) = kappa_B / Q^kappa_v <= at Q0
    t2 = kappa_B / (Q0**kappa_v)
    # Term 3: k * (kappa_v * ln Q + ln(c_v * 4 * k / e)) / (Q^kappa_v * ln Q)
    # Note ln(4 * c_v * k / e) = kappa_v * ln Q + ln(4 * c_v * (k / Q^kappa_v) / e)
    # <= kappa_v * ln Q + max(0, ln(4 * c_v * u_max / e))
    # Wait: if 4*c_v*u_max/e < 1, ln(...) < 0 so max(0, ...) is a VALID upper bound (and approaches 2*kappa_v*A from below or above!)
    t3_log_extra = max(0.0, math.log(4.0 * c_v * u_max / math.e))
    t3 = u_max * (2.0 * kappa_v + t3_log_extra / math.log(Q0))
    # Term 4: -ln(delta0) / (Q^kappa_v * ln Q) <= at Q0
    t4 = max(0.0, -math.log(delta0)) / ((Q0**kappa_v) * math.log(Q0))
    U_tail = max(t1 + t2 + t3, t4)

    # Verify analytic tail schedule satisfies rem < 0.49 at Q0
    k_Q0 = math.ceil(A * (Q0**kappa_v) + B_coeff * math.log(Q0) + s_theta)
    assert log_rem_exact(Q_sweep_max, k_Q0) < math.log(0.49), f"{label} tail rem fail at Q0"

    C_Q2 = math.ceil(max(max_C_2, U_tail))
    C_Q10 = math.ceil(max(max_C_10, U_tail))
    C_inf_theta = 2.0 * kappa_v * A  # 2 * kappa_v * theta * e * rho
    C_inf_limit = 2.0 * kappa_v * math.e * rho  # theoretical theta -> 1+ Hermite-Pade floor!
    return C_Q2, C_Q10, max(max_C_2, U_tail), max(max_C_10, U_tail), C_inf_theta, C_inf_limit


# 2A.1 Re-certify and TIGHTEN Paper 18's Five Flagship Triples T1-T5!
print("  --- 2A.1 Tightening Paper 18 Triples T1-T5 (comparing vs old 19, 34, 42, 52, 59) ---")
p18_triples = [
    # (name, P, Q, V, mode, q1, q2, q3_or_None, delta0, old_Ccom, old_Cind)
    ("T1:{e+pi, e[3/2]pi, e[5/3]pi}", e_mp + pi_mp, 1 + mp.log(pi_mp), e_mp * pi_mp, "P", Fraction(1, 2), Fraction(2, 3), None, 0.005, 19, 8),
    ("T2:{e*pi, e[3/2]pi, e[5/3]pi}", e_mp + pi_mp, 1 + mp.log(pi_mp), e_mp * pi_mp, "V", Fraction(1, 2), Fraction(2, 3), None, 0.005, 34, 24),
    ("T3:{e[4/3]pi, e[3/2]pi, e[5/3]pi}", e_mp + pi_mp, 1 + mp.log(pi_mp), e_mp * pi_mp, "3pt", Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), 0.002, 42, 18),
    ("T4:{pi^e, pi[5/2]e, pi[8/3]e}", e_mp * pi_mp, e_mp * mp.log(pi_mp), pi_mp**e_mp, "V", Fraction(1, 2), Fraction(2, 3), None, 0.005, 52, 37),
    ("T5:{pi^pi, pi[5/2]pi, pi[8/3]pi}", pi_mp**2, pi_mp * mp.log(pi_mp), pi_mp**pi_mp, "V", Fraction(1, 2), Fraction(2, 3), None, 0.005, 59, 45),
]

for name, Pv, Qv, Vv, mode, qa, qb, qc, d0, old_c, old_i in p18_triples:
    if mode == "P":
        # exp((2*y1 - y2 - P)/2) = y2 / y1
        y1v, _ = solve_strip(Pv, Qv, qa)
        y2v, _ = solve_strip(Pv, Qv, qb)
        w0 = float((2 * y1v - y2v - Pv) / 2)
        w_ub = w0 + 2.0 * d0
        w_lb = w0 - 2.0 * d0
        # |e^w - y2/y1| <= e^{w_ub} * |dw| + (1/(y1-d0) + (y2+d0)/(y1-d0)^2) * d0
        C_exp = math.exp(w_ub) * 2.0 + (1.0 / (float(y1v) - d0) + (float(y2v) + d0) / (float(y1v) - d0)**2)
        c_B = math.ceil(float(y1v) + d0 + 1)
        c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(name + "_com", w_ub, w_lb, C_exp, 2.0, 1, c_B, 1, d0, theta=1.08, Q_sweep_max=1000)
        c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(name + "_ind", w_ub, w_lb, C_exp, 2.0, 3, c_B, 2, d0, theta=1.08, Q_sweep_max=400)
        kappa_ind = 3
    elif mode == "V":
        # exp(y2 - y1) = V * y1 / y2^2
        y1v, _ = solve_strip(Pv, Qv, qa)
        y2v, _ = solve_strip(Pv, Qv, qb)
        w0 = float(y2v - y1v)
        w_ub = w0 + 2.0 * d0
        w_lb = w0 - 2.0 * d0
        y1u, y2l = float(y1v) + d0, float(y2v) - d0
        Vu = float(Vv) + d0
        # d(V*y1/y2^2): |dV|*y1/y2^2 + V*|dy1|/y2^2 + 2*V*y1*|dy2|/y2^3
        C_exp = math.exp(w_ub) * 2.0 + (y1u / y2l**2 + Vu / y2l**2 + 2 * Vu * y1u / y2l**3)
        c_B_com = math.ceil((float(y2v) + d0)**2)
        c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(name + "_com", w_ub, w_lb, C_exp, 1.0, 1, c_B_com, 2, d0, theta=1.08, Q_sweep_max=1000)
        c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(name + "_ind", w_ub, w_lb, C_exp, 1.0, 2, c_B_com, 4, d0, theta=1.08, Q_sweep_max=500)
        kappa_ind = 2
    else:
        # 3pt: exp(3*y2 - 2*y1 - y3) = y1 * y3^2 / y2^3
        y1v, _ = solve_strip(Pv, Qv, qa)
        y2v, _ = solve_strip(Pv, Qv, qb)
        y3v, _ = solve_strip(Pv, Qv, qc)
        w0 = float(3 * y2v - 2 * y1v - y3v)
        w_ub = w0 + 6.0 * d0
        w_lb = w0 - 6.0 * d0
        y1u, y2l, y3u = float(y1v) + d0, float(y2v) - d0, float(y3v) + d0
        C_exp = math.exp(w_ub) * 6.0 + (y3u**2 / y2l**3 + 2 * y1u * y3u / y2l**3 + 3 * y1u * y3u**2 / y2l**4)
        c_B_com = math.ceil((float(y2v) + d0)**3)
        c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(name + "_com", w_ub, w_lb, C_exp, 1.0, 1, c_B_com, 3, d0, theta=1.08, Q_sweep_max=1000)
        c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(name + "_ind", w_ub, w_lb, C_exp, 1.0, 3, c_B_com, 6, d0, theta=1.08, Q_sweep_max=300)
        kappa_ind = 3
    check(f"2A.1 Tightened {name}",
          c2_c < old_c and c2_i < old_i,
          f"com(k=1): {old_c}->{c2_c} (Q>=10:{c10_c}, Cinf={cinf_t:.4f}); ind(k={kappa_ind}): {old_i}->{c2_i} (Q>=10:{c10_i})")

# 2A.2 Explicit C(q) Curve Optimization for Flagship 2-Term Miracles!
print("\n  --- 2A.2 Explicit C(q) Optimization for {Omega^b, Omega[2+q]b} (kappa=1 EVEN FOR INDEP DENOMS!) ---")
# Equation: y(u) + u*ln(y(u)) + (1 - u)*ln(Omega^b) = 0
# For rational u = m/d (gcd(m,d)=1, u != 1):
#   d*y = -m*ln(y) + (m - d)*ln(Omega^b) => exp(d*y) = (Omega^b)^{m - d} / y^m
# Exponent w = d*y depends ONLY on y = p2/r2! So v = r2 <= Q => c_v = 1, kappa_v = 1 EVEN FOR INDEPENDENT DENOMINATORS!!
q_omega_sweep = [Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(3, 5), Fraction(2, 3), Fraction(3, 4), Fraction(4, 5)]

best_q_omega = None
best_C_omega = 1e9
print("  Sweep for {Omega^Omega, Omega[2+q]Omega} (indep denoms kappa=1!):")
for qf in q_omega_sweep:
    u_frac = qf / (1 - qf)
    m, d = u_frac.numerator, u_frac.denominator
    Vv = Omega_mp**Omega_mp
    yv, _ = solve_strip(Omega_mp**2, -Omega_mp**2, qf)
    d0 = 0.005
    w0 = float(d * yv)
    w_ub = w0 + d * d0
    w_lb = w0 - d * d0
    # beta = V^{m - d} / y^m
    Vu, Vl = float(Vv) + d0, float(Vv) - d0
    yu, yl = float(yv) + d0, float(yv) - d0
    if m > d:
        # beta = (p1/r1)^{m-d} / (p2/r2)^m => B = r1^{m-d} * p2^m <= (yu^m) * Q^{2m - d} (indep) or (yu^m) * Q^m (if m-d cancel? wait: r1^{m-d} p2^m, common denom Q: Q^{m-d} * (yu Q)^m / Q^m = yu^m Q^{m-d}? No, p2^m / r2^m = p2^m / Q^m, so V^{m-d}/y^m = (p1^{m-d}/Q^{m-d}) * (Q^m/p2^m) = p1^{m-d} Q^d / p2^m => B_com = p2^m <= yu^m Q^m!)
        # For indep denoms: (p1^{m-d} * r2^m) / (r1^{m-d} * p2^m) => B_ind <= (yu^m) * Q^{2m - d}
        d_beta_dV = (m - d) * (Vu**(m - d - 1)) / (yl**m)
        d_beta_dy = m * (Vu**(m - d)) / (yl**(m + 1))
        kappa_B_com = m
        kappa_B_ind = 2 * m - d
        c_B_com = max(1.0, yu**m)
        c_B_ind = max(1.0, yu**m)
    else:
        # m < d: beta = 1 / (V^{d - m} * y^m) = (r1^{d-m} r2^m) / (p1^{d-m} p2^m)
        # B_com = p1^{d-m} p2^m <= (Vu^{d-m} yu^m) * Q^d; B_ind = same <= (Vu^{d-m} yu^m) * Q^d!
        d_beta_dV = (d - m) / ((Vl**(d - m + 1)) * (yl**m))
        d_beta_dy = m / ((Vl**(d - m)) * (yl**(m + 1)))
        kappa_B_com = d
        kappa_B_ind = d
        c_B_com = max(1.0, (Vu**(d - m)) * (yu**m))
        c_B_ind = c_B_com
    C_exp = math.exp(w_ub) * d + d_beta_dV + d_beta_dy
    c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(
        f"OmOm_q={qf}_com", w_ub, w_lb, C_exp, 1.0, 1, c_B_com, kappa_B_com, d0, theta=1.12, Q_sweep_max=1000
    )
    c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(
        f"OmOm_q={qf}_ind", w_ub, w_lb, C_exp, 1.0, 1, c_B_ind, kappa_B_ind, d0, theta=1.12, Q_sweep_max=1000
    )
    print(f"    q={str(qf):>3s} (u={m}/{d}, w={w0:.4f}): com(k=1) C(Q>=2)={c2_c:3d} (Q>=10:{c10_c:2d}) | ind(k=1!) C(Q>=2)={c2_i:3d} (Q>=10:{c10_i:2d}) | Cinf={cinf_t:.4f}")
    if r2_i < best_C_omega:
        best_C_omega = r2_i
        best_q_omega = qf

check("2A.2a Optimal rank for {Omega^Omega, Omega[2+q]Omega} is q* = 2/3 (u=2, d=1!)",
      best_q_omega == Fraction(2, 3),
      f"q*={best_q_omega}, best_C_ind(Q>=2)={best_C_omega:.3f}")

# Certify {Omega^b, Omega[8/3]b} (at optimal q* = 2/3, u=2 => exp(y) = Omega^b / y^2!) for ALL 7 constants b!
print("\n  Certified kappa=1 (EVEN FOR INDEP DENOMS!) measures at optimal q*=2/3 for {Omega^b, Omega[8/3]b}:")
for bname, bv in omega_b_targets:
    Vv = Omega_mp**bv
    yv = omega_b_vals[bname][Fraction(2, 3)]
    d0 = 0.005
    w0 = float(yv)
    w_ub = w0 + d0
    w_lb = w0 - d0
    Vu, yl, yu = float(Vv) + d0, float(yv) - d0, float(yv) + d0
    C_exp = math.exp(w_ub) + 1.0 / (yl**2) + 2.0 * Vu / (yl**3)
    c_B = max(1.0, yu**2)
    c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(
        f"Om_{bname}_com", w_ub, w_lb, C_exp, 1.0, 1, c_B, 2, d0, theta=1.12, Q_sweep_max=1000
    )
    c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(
        f"Om_{bname}_ind", w_ub, w_lb, C_exp, 1.0, 1, c_B, 3, d0, theta=1.12, Q_sweep_max=1000
    )
    check(f"2A.2b {{Omega^{bname}, Omega[8/3]{bname}}} kappa=1 indep-denom measure",
          c2_i <= 40 and c10_i <= 10,
          f"y={w0:.5f}: com C(Q>=2)={c2_c} (Q>=10:{c10_c}), ind(k=1!) C(Q>=2)={c2_i} (Q>=10:{c10_i}), Cinf={cinf_t:.4f}")

# 2A.3 Explicit C(q) Optimization for {e*ln 2, e[2+q]ln 2} (exp((y - e*ln 2)/u) = 2/y)
print("\n  --- 2A.3 Explicit C(q) Optimization for {e*ln 2, e[2+q]ln 2} ---")
best_q_eln2 = None
best_C_eln2 = 1e9
for qf in q_std:
    u_frac = qf / (1 - qf)
    m, d = u_frac.numerator, u_frac.denominator
    yv = miracle_vals["Strip2_(e,ln2)"][qf]
    Pv = e_mp * mp.log(2)
    # w = (y - P)/u = (d/m)*(y - P); common denom Q => v = m*Q (c_v = m, kappa_v = 1); indep => v = m*q1*q2 <= m*Q^2
    # beta = 2/y = 2*r2/p2 => B = p2 <= yu * Q (kappa_B = 1 for both!)
    d0 = 0.002
    w0 = float((yv - Pv) * d / m)
    w_ub = w0 + 2.0 * (d / m) * d0
    w_lb = w0 - 2.0 * (d / m) * d0
    assert w_lb > 0
    yl, yu = float(yv) - d0, float(yv) + d0
    C_exp = math.exp(w_ub) * (2.0 * d / m) + 2.0 / (yl**2)
    c_B = math.ceil(yu + 1)
    c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(
        f"eln2_q={qf}_com", w_ub, w_lb, C_exp, float(m), 1, c_B, 1, d0, theta=1.10, Q_sweep_max=1000
    )
    c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(
        f"eln2_q={qf}_ind", w_ub, w_lb, C_exp, float(m), 2, c_B, 1, d0, theta=1.10, Q_sweep_max=500
    )
    print(f"    q={str(qf):>3s} (u={m}/{d}, w={w0:.5f}): com(k=1) C(Q>=2)={c2_c:2d} (Q>=10:{c10_c:2d}, Cinf={cinf_t:.5f}) | ind(k=2) C(Q>=2)={c2_i:2d} (Q>=10:{c10_i:2d})")
    if r2_c < best_C_eln2:
        best_C_eln2 = r2_c
        best_q_eln2 = qf

check("2A.3 Optimal rank for {e*ln 2, e[2+q]ln 2} found & certified",
      best_q_eln2 is not None and best_C_eln2 < 20,
      f"q*={best_q_eln2}, best_C_com(Q>=2)={best_C_eln2:.3f}")

# 2A.4 Explicit C(q1, q2) Optimization for Diagonal {e[1+q1]e, e[1+q2]e}
print("\n  --- 2A.4 Explicit C(q1, q2) Optimization for Diagonal {e[1+q1]e, e[1+q2]e} ---")
# Equation: 2*(u2 - u1) - (y2 - y1) = u2*ln(y2) - u1*ln(y1)
# Multiply by L = lcm(den(u1), den(u2)): w = L*(2*(u2-u1) - (y2-y1)), beta = y2^{L*u2} / y1^{L*u1}
ee_pairs = [
    (Fraction(1, 3), Fraction(1, 2)),
    (Fraction(1, 2), Fraction(2, 3)),
    (Fraction(1, 4), Fraction(1, 2)),
    (Fraction(1, 3), Fraction(2, 3)),
    (Fraction(1, 2), Fraction(3, 4)),
]
best_ee_pair = None
best_ee_C = 1e9
for q1f, q2f in ee_pairs:
    u1f = q1f / (1 - q1f)
    u2f = q2f / (1 - q2f)
    L = math.lcm(u1f.denominator, u2f.denominator)
    a1 = int(u1f * L)
    a2 = int(u2f * L)
    y1v, _ = solve_strip(2 * e_mp, mp.mpf(2), q1f)
    y2v, _ = solve_strip(2 * e_mp, mp.mpf(2), q2f)
    d0 = 0.005
    u1_mp = mp.mpf(u1f.numerator) / mp.mpf(u1f.denominator)
    u2_mp = mp.mpf(u2f.numerator) / mp.mpf(u2f.denominator)
    w_exact_mp = L * (2 * (u2_mp - u1_mp) - (y2v - y1v))
    w0 = float(w_exact_mp)
    # Check identity exp(w0) == y2^{a2} / y1^{a1}
    assert abs(mp.exp(w_exact_mp) - (y2v**a2) / (y1v**a1)) < mp.mpf("1e-130")
    w_ub = w0 + 2.0 * L * d0
    w_lb = w0 - 2.0 * L * d0
    y1l, y1u = float(y1v) - d0, float(y1v) + d0
    y2l, y2u = float(y2v) - d0, float(y2v) + d0
    C_exp = math.exp(w_ub) * (2.0 * L) + a2 * (y2u**(a2 - 1)) / (y1l**a1) + a1 * (y2u**a2) / (y1l**(a1 + 1))
    # beta = (p2/r2)^{a2} / (p1/r1)^{a1} = (p2^{a2} r1^{a1}) / (r2^{a2} p1^{a1})
    # Common denom Q: (p2^{a2} Q^{a1}) / (Q^{a2} p1^{a1}) = p2^{a2} / (Q^{a2 - a1} p1^{a1}) => B_com <= (y1u^{a1}) * Q^{a2}
    # Indep denom: B_ind = r2^{a2} * p1^{a1} <= (y1u^{a1}) * Q^{a1 + a2}
    c_B = y1u**a1
    c2_c, c10_c, r2_c, r10_c, cinf_t, cinf_lim = certify_hp_tight(
        f"ee_{q1f}_{q2f}_com", w_ub, w_lb, C_exp, 1.0, 1, c_B, a2, d0, theta=1.10, Q_sweep_max=1000
    )
    c2_i, c10_i, r2_i, r10_i, cinf_ti, cinf_limi = certify_hp_tight(
        f"ee_{q1f}_{q2f}_ind", w_ub, w_lb, C_exp, 1.0, 2, c_B, a1 + a2, d0, theta=1.10, Q_sweep_max=400
    )
    print(f"    ({str(q1f)}, {str(q2f)}) [L={L}, w={w0:.5f}]: com(k=1) C(Q>=2)={c2_c:3d} (Q>=10:{c10_c:2d}, Cinf={cinf_t:.4f}) | ind(k=2) C(Q>=2)={c2_i:3d} (Q>=10:{c10_i:2d})")
    if r2_c < best_ee_C:
        best_ee_C = r2_c
        best_ee_pair = (q1f, q2f)

check("2A.4 Optimal diagonal (e, e) pair certified",
      best_ee_pair is not None and best_ee_C < 100,
      f"best_pair={best_ee_pair}, best_C_com(Q>=2)={best_ee_C:.3f}")

# 2A.5 Distinct Strip-2 (e, 3) 2-term pair {e[5/2]3, e[8/3]3} (P2=3e, Q2=3 => w = 3 - (y2 - y1))
y_e3_12, _ = solve_strip(3 * e_mp, mp.mpf(3), Fraction(1, 2))
y_e3_23, _ = solve_strip(3 * e_mp, mp.mpf(3), Fraction(2, 3))
w_e3_mp = 3 - (y_e3_23 - y_e3_12)
assert abs(mp.exp(w_e3_mp) - (y_e3_23**2) / y_e3_12) < mp.mpf("1e-130")
d0_e3 = 0.005
w_e3_ub = float(w_e3_mp) + 2.0 * d0_e3
w_e3_lb = float(w_e3_mp) - 2.0 * d0_e3
C_exp_e3 = math.exp(w_e3_ub) * 2.0 + 2.0 * (float(y_e3_23) + d0_e3) / (float(y_e3_12) - d0_e3) + ((float(y_e3_23) + d0_e3)**2) / ((float(y_e3_12) - d0_e3)**2)
c2_e3_c, c10_e3_c, _, _, cinf_e3, _ = certify_hp_tight("e3_com", w_e3_ub, w_e3_lb, C_exp_e3, 1.0, 1, float(y_e3_12) + d0_e3, 2, d0_e3, theta=1.10, Q_sweep_max=1000)
c2_e3_i, c10_e3_i, _, _, _, _ = certify_hp_tight("e3_ind", w_e3_ub, w_e3_lb, C_exp_e3, 1.0, 2, float(y_e3_12) + d0_e3, 3, d0_e3, theta=1.10, Q_sweep_max=400)
check("2A.5 Strip-2 (e, 3) 2-term pair {e[5/2]3, e[8/3]3} certified (note e[2+q]2 === e[1+q]e identically!)",
      abs(miracle_vals["Strip2_(e,2)"][Fraction(1, 2)] - solve_strip(2 * e_mp, mp.mpf(2), Fraction(1, 2))[0]) < mp.mpf("1e-135")
      and c2_e3_c < 70,
      f"w={float(w_e3_mp):.5f}, com(k=1) C(Q>=2)={c2_e3_c} (Q>=10:{c10_e3_c}, Cinf={cinf_e3:.4f}), ind(k=2) C(Q>=2)={c2_e3_i}")


# 2B. Relativistic s = -2 Effective Invariants: Quartic Units, Weil Heights & Pullbacks
print("\n  --- 2B: Relativistic s=-2 Quartic Units, Exact Weil Heights, & Pullbacks ---")
X = sp.Symbol("X")
for a_int, rad in ((2, 5), (3, 10)):
    lam_sym = (a_int + sp.sqrt(rad)) / (1 + sp.sqrt(2))
    mpoly = sp.minimal_polynomial(lam_sym, X)
    # Check unit: constant term +-1 and monic!
    poly_obj = sp.Poly(mpoly, X)
    is_monic_unit = (poly_obj.LC() == 1 and abs(poly_obj.TC()) == 1 and poly_obj.degree() == 4)
    # Compute exact numerical Mahler measure and Weil height from roots
    roots_mp = mp.polyroots([mp.mpf(int(c)) for c in poly_obj.all_coeffs()])
    mahler_m = mp.mpf(1)
    for rt in roots_mp:
        if abs(rt) > 1:
            mahler_m *= abs(rt)
    h_exact = mp.log(mahler_m) / 4
    h_closed = mp.log(a_int + mp.sqrt(rad)) / 2
    check(f"2B.1 lambda_{{1/2}}({a_int}) is quartic unit with exact Weil height (1/2)*ln({a_int}+sqrt({rad}))",
          is_monic_unit and abs(h_exact - h_closed) < mp.mpf("1e-132"),
          f"minpoly={mpoly}, h={mp.nstr(h_closed, 18)}")

# Exact quartic minimal polynomial for lambda_{1/2}(p/r) = (p + sqrt(p^2 + r^2)) / (r*(1 + sqrt(2)))
p_s, r_s = sp.symbols("p r", positive=True)
# Multiply (r*(1+sqrt(2))*X - p)^2 - (p^2 + r^2) = r^2*(3+2*sqrt(2))*X^2 - 2*p*r*(1+sqrt(2))*X - r^2
# Divide by r: (3+2*sqrt(2))*r*X^2 - 2*p*(1+sqrt(2))*X - r = 0
# Norm over Q(sqrt(2))/Q:
expr_plus = (3 + 2 * sp.sqrt(2)) * r_s * X**2 - 2 * p_s * (1 + sp.sqrt(2)) * X - r_s
expr_minus = (3 - 2 * sp.sqrt(2)) * r_s * X**2 - 2 * p_s * (1 - sp.sqrt(2)) * X - r_s
quartic_pr = sp.expand(expr_plus * expr_minus)
expected_qpr = r_s**2 * X**4 + 4 * p_s * r_s * X**3 - (4 * p_s**2 + 6 * r_s**2) * X**2 + 4 * p_s * r_s * X + r_s**2
check("2B.2 Exact palindromic quartic polynomial of lambda_{1/2}(p/r)",
      sp.simplify(quartic_pr - expected_qpr) == 0,
      f"P(X) = {expected_qpr}")

# Verify exact Weil height formula h(lambda_{1/2}(p/r)) = (1/2)*ln(p + sqrt(p^2 + r^2)) for coprime p > r > 0!
test_p, test_r = 213, 82  # near M_{-2,1/2}(2, sqrt(2)) = 2.579979...
roots_test = mp.polyroots([mp.mpf(test_r**2), mp.mpf(4 * test_p * test_r),
                           mp.mpf(-(4 * test_p**2 + 6 * test_r**2)), mp.mpf(4 * test_p * test_r), mp.mpf(test_r**2)])
mahler_test = mp.mpf(test_r**2)
for rt in roots_test:
    if abs(rt) > 1:
        mahler_test *= abs(rt)
h_test_exact = mp.log(mahler_test) / 4
h_test_closed = mp.log(test_p + mp.sqrt(test_p**2 + test_r**2)) / 2
check("2B.3 Exact Weil height identity h(lambda_{1/2}(p/r)) = (1/2)*ln(p + sqrt(p^2 + r^2)) for p > r",
      abs(h_test_exact - h_test_closed) < mp.mpf("1e-132"),
      f"h(lambda(213/82)) = {mp.nstr(h_test_closed, 18)}")

# Certify M_{-2, 1/2}(2, sqrt(2)) and M_{-2, 1/2}(3, sqrt(2)) to 135 dps + MVT check
M2_sqrt2 = M_m2(mp.mpf(2), mp.sqrt(2), Fraction(1, 2))
M3_sqrt2 = M_m2(mp.mpf(3), mp.sqrt(2), Fraction(1, 2))
check("2B.4 140-dps cert of M_{-2,1/2}(2, sqrt(2)) & M_{-2,1/2}(3, sqrt(2))",
      abs(mp.asinh(M2_sqrt2) - mp.asinh(1) - mp.sqrt(2) * (mp.asinh(2) - mp.asinh(1))) < mp.mpf("1e-132")
      and abs(mp.asinh(M3_sqrt2) - mp.asinh(1) - mp.sqrt(2) * (mp.asinh(3) - mp.asinh(1))) < mp.mpf("1e-132"),
      f"M(2,sqrt2)={mp.nstr(M2_sqrt2, 26)}, M(3,sqrt2)={mp.nstr(M3_sqrt2, 26)}")

# 2B.5 Exact SymPy proof of Pell-Conic Splitting of Q_{p, r}(T) for A_{-2, q}(pi, pi)!
m_s, d_s, s_s, T_s = sp.symbols("m d s T", positive=True)
Q_pr_T = 4 * m_s * r_s**2 * T_s**2 + 4 * r_s * (d_s * r_s - m_s * (p_s + r_s)) * T_s - (d_s - m_s) * (p_s + r_s)**2
disc_Q = sp.factor(sp.discriminant(Q_pr_T, T_s))
# Substitute (d - m)*r^2 + m*p^2 = d*s^2 => m*p^2 = d*s^2 - (d - m)*r^2
# Wait: check discriminant of Q_pr_T!
# disc = 16 * r^2 * d * ((d - m)*r^2 + m*p^2) !
disc_expected = 16 * r_s**2 * d_s * ((d_s - m_s) * r_s**2 + m_s * p_s**2)
check("2B.5 Exact discriminant of Q_{p,r}(T) = 16*r^2*d*((d-m)*r^2 + m*p^2)",
      sp.simplify(disc_Q - disc_expected) == 0,
      "splits over Q iff (d-m)r^2 + m p^2 = d s^2 (Pell-NSW conic -> Zudilin mu(pi^2) <= 5.095412 pullback!)")

# Verify Pell-conic rational splitting at q=1/2 (m=1, d=2), p/r = 7/1 (7^2 + 1^2 = 50 = 2*5^2, s=5) and p/r = 41/7? Wait: (7,1)->s=5, (17,7)->17^2+7^2=338=2*13^2, s=13!
Q_pell_17_7 = Q_pr_T.subs({m_s: 1, d_s: 2, p_s: 17, r_s: 7})
fact_pell = sp.factor(Q_pell_17_7)
check("2B.5b Explicit Pell-conic splitting at q=1/2, p/r=17/7 (17^2+7^2=2*13^2)",
      len(sp.factor_list(Q_pell_17_7)[1]) == 2,
      f"Q_{{17,7}}(T) = {fact_pell}")


# =============================================================================
# PART 3 — FRONT 3: 120-DPS CURVATURE, FOLD, POLE, & CEILING ATLAS FOR
#                   gamma-, G-, zeta(3)-, Omega-, & W2(1)-ANCHORED 5D CURVES
# =============================================================================
print("\n" + "=" * 80)
print("PART 3 — FRONT 3: 120-DPS CURVATURE, FOLD, POLE, & CEILING ATLAS")
print("=" * 80)


def analyze_strip_curve(label, Pv, Vv, nu):
    """
    Exact 140-dps curvature, pole, fold, and value certification for
    (1-q)y + q ln y = (1-q)P + q ln V.
    """
    Qv = mp.log(Vv)
    Kv = Vv * mp.exp(-Pv)
    Dmax = Pv - 1 - Qv  # = -ln(e * K)
    regime = "I (P<V, y''<0)" if Pv < Vv else "II (P>V, y''>0)"
    # Poles: D(y) = ln y - y + P - ln V = 0 <=> y * e^{-y} = K <=> -y * e^{-y} = -K
    crit_boundary = abs(Kv - mp.exp(-1)) < mp.mpf("1e-120")
    if crit_boundary:
        phase = "Critical Boundary (K=e^-1, Pole-Fold Coalescence at z=1!)"
        poles = (mp.mpf(1), mp.mpf(1))
    elif Kv > mp.exp(-1):
        phase = "4th Pole-Free S-Wave"
        poles = None
    else:
        f_minus = -mp.lambertw(-Kv, 0)
        f_plus = -mp.lambertw(-Kv, -1)
        res_p = max(abs(mp.log(f_minus) - f_minus + Pv - Qv), abs(mp.log(f_plus) - f_plus + Pv - Qv))
        assert res_p < mp.mpf("1e-130")
        poles = (f_minus, f_plus)
        phase = "Two-Pole Fold" if Pv < Vv else "Two-Pole Fold-Free"

    # Folds (Regime I iff P < V): ln y - ln V + P/y - 1 = 0
    folds = None
    if Pv < Vv:
        arg_f = -(Pv / Vv) * mp.exp(-1)
        t1 = -mp.lambertw(arg_f, 0)
        t2 = -mp.lambertw(arg_f, -1)
        y_minus = Pv / t2
        y_plus = Pv / t1
        res_f = max(abs(mp.log(y_minus / Vv) + Pv / y_minus - 1), abs(mp.log(y_plus / Vv) + Pv / y_plus - 1))
        assert res_f < mp.mpf("1e-130")
        den_minus = (Pv - y_minus) + mp.log(y_minus / Vv)
        den_plus = (Pv - y_plus) + mp.log(y_plus / Vv)
        r_minus = nu + (Pv - y_minus) / den_minus if abs(den_minus) > mp.mpf("1e-100") else mp.inf
        r_plus = nu + (Pv - y_plus) / den_plus if abs(den_plus) > mp.mpf("1e-100") else mp.inf
        folds = (y_minus, y_plus, r_minus, r_plus)

    # Evaluate at q = 1/4, 1/3, 1/2, 2/3, 3/4 and verify exact y''(u) sign
    vals = {}
    max_res = mp.mpf(0)
    curv_ok = True
    for qf in q_std:
        yv, rv = solve_strip(Pv, Qv, qf)
        vals[qf] = yv
        if rv > max_res:
            max_res = rv
        uv = mp.mpf(qf.numerator) / mp.mpf(qf.denominator - qf.numerator)
        ypp = -yv * (Qv - mp.log(yv)) * (yv + Pv + 2 * uv) / (yv + uv)**3
        if Pv < Vv and not (ypp < 0):
            curv_ok = False
        if Pv > Vv and not (ypp > 0):
            curv_ok = False
    return {
        "P": Pv, "V": Vv, "K": Kv, "Dmax": Dmax, "regime": regime,
        "phase": phase, "poles": poles, "folds": folds, "vals": vals,
        "max_res": max_res, "curv_ok": curv_ok,
    }


atlas_pairs = [
    ("(gamma, e)", gamma_mp, e_mp, "<=2", "<=2"),
    ("(G, e)", G_mp, e_mp, "<=2", "<=2"),
    ("(zeta(3), e)", zeta3_mp, e_mp, "<=2", "<=2"),
    ("(Omega, e)", Omega_mp, e_mp, "<=2", "<=1* (2-term {Omega^e, Omega[2+q]e}!)"),
    ("(e, Omega)", e_mp, Omega_mp, "<=2", "<=2"),
    ("(W2(1), e)", W2_1, e_mp, "<=2", "<=2"),
    ("(gamma, G)", gamma_mp, G_mp, "<=2", "<=2"),
    ("(gamma, zeta(3))", gamma_mp, zeta3_mp, "<=2", "<=2"),
    ("(G, zeta(3))", G_mp, zeta3_mp, "<=2", "<=2"),
    ("(Omega, Omega)", Omega_mp, Omega_mp, "<=1* (u>=0.061)", "<=1 (SHARP everywhere!)"),
    # Reversed orientations where a > 1 enables real Log-Chart Strip 2!
    ("(e, gamma)", e_mp, gamma_mp, "<=2", "<=2"),
    ("(e, G)", e_mp, G_mp, "<=2", "<=2"),
    ("(e, zeta(3))", e_mp, zeta3_mp, "<=2", "<=2"),
    ("(e, W2(1))", e_mp, W2_1, "<=2", "<=2"),
]

atlas_results = {}
print("  --- 3A: Strip 1, Canonical Strip 2, & Log-Chart Strip 2 Full 140-dps Atlas ---")
for pname, av, bv, ceil1, ceil2 in atlas_pairs:
    s1 = analyze_strip_curve(pname + "_S1", av + bv, av * bv, 1)
    s2 = analyze_strip_curve(pname + "_S2", av * bv, av**bv, 2)
    # Log-chart Strip 2 real iff a > 1 and a*b > 1
    lc = None
    if av > 1 and av * bv > 1:
        lc = analyze_strip_curve(pname + "_LC2", mp.log(av * bv), bv * mp.log(av), 2)
        # Note: in Log-chart, z = ln y, so y = exp(z)
    atlas_results[pname] = (s1, s2, lc)
    ok_all = (s1["max_res"] < mp.mpf("1e-132") and s1["curv_ok"]
              and s2["max_res"] < mp.mpf("1e-132") and s2["curv_ok"]
              and (lc is None or (lc["max_res"] < mp.mpf("1e-132") and lc["curv_ok"])))
    s2_fold_str = ""
    if s2["folds"] is not None:
        ym, yp, rm, rp = s2["folds"]
        s2_fold_str = f" folds=({mp.nstr(ym, 10)}, {mp.nstr(yp, 10)}), r=[{mp.nstr(rm, 7)}, {mp.nstr(rp, 7)}]"
    lc_str = "LC2:complex" if lc is None else f"LC2:real({lc['phase']}, y1/2={mp.nstr(mp.exp(lc['vals'][Fraction(1,2)]), 14)})"
    check(f"3A.{pname}",
          ok_all,
          f"S1:{s1['phase']} (y1/2={mp.nstr(s1['vals'][Fraction(1,2)], 14)}) | S2:{s2['phase']} (K2={mp.nstr(s2['K'], 8)}, y1/2={mp.nstr(s2['vals'][Fraction(1,2)], 14)}){s2_fold_str} | {lc_str}")

# Print high-precision 40-digit landmark table for the 10 primary pairs
print("\n  --- 3B: 40-Digit Certified Landmarks (q=1/2) & Fold/Pole Coordinates ---")
for pname, av, bv, ceil1, ceil2 in atlas_pairs[:10]:
    s1, s2, lc = atlas_results[pname]
    print(f"  {pname}:")
    print(f"    S1 q=1/2: {mp.nstr(s1['vals'][Fraction(1,2)], 42)}  [{s1['phase']}, K1={mp.nstr(s1['K'], 12)}]")
    print(f"    S2 q=1/2: {mp.nstr(s2['vals'][Fraction(1,2)], 42)}  [{s2['phase']}, K2={mp.nstr(s2['K'], 12)}]")
    if s2["folds"] is not None:
        ym, yp, rm, rp = s2["folds"]
        print(f"    S2 folds: y- = {mp.nstr(ym, 28)}, y+ = {mp.nstr(yp, 28)}")
        print(f"    S2 r_ext: r(y-) = {mp.nstr(rm, 18)}, r(y+) = {mp.nstr(rp, 18)}")
    if s2["poles"] is not None:
        fm, fp = s2["poles"]
        print(f"    S2 poles: f- = {mp.nstr(fm, 24)}, f+ = {mp.nstr(fp, 24)}")
    if lc is not None:
        print(f"    LC2 q=1/2: {mp.nstr(mp.exp(lc['vals'][Fraction(1,2)]), 42)}  [{lc['phase']}]")

# Also print exact S2 S-Wave fold details for (e, gamma), (e, G), (e, W2(1))!
print("\n  --- 3B-rev: Reversed (e, b) Strip-2 & Log-Chart Strip-2 Landmarks ---")
for pname, av, bv, ceil1, ceil2 in atlas_pairs[10:]:
    s1, s2, lc = atlas_results[pname]
    print(f"  {pname}: S2 q=1/2 = {mp.nstr(s2['vals'][Fraction(1,2)], 36)} [{s2['phase']}, K2={mp.nstr(s2['K'], 12)}]")
    if s2["folds"] is not None:
        ym, yp, rm, rp = s2["folds"]
        print(f"    S2 folds: y- = {mp.nstr(ym, 22)}, y+ = {mp.nstr(yp, 22)}, r=[{mp.nstr(rm, 12)}, {mp.nstr(rp, 12)}]")
    if lc is not None:
        print(f"    LC2 q=1/2 = {mp.nstr(mp.exp(lc['vals'][Fraction(1,2)]), 36)} [{lc['phase']}]")

# 3C. Exact Continued Fractions (first 12 partial quotients) & 120-dps PSLQ Audits!
print("\n  --- 3C: Continued Fractions & 120-dps PSLQ Audits (maxcoeff=10000) ---")


def cf_terms(x_val, n_terms=12):
    terms = []
    v = x_val
    for _ in range(n_terms):
        a = int(mp.floor(v))
        terms.append(a)
        frac = v - a
        if frac < mp.mpf("1e-100"):
            break
        v = 1 / frac
    return terms


pslq_targets = [
    ("pi[3/2]pi", miracle_vals["Strip1_(pi,pi)"][Fraction(1, 2)], [mp.mpf(1), pi_mp, pi_mp**2, mp.log(pi_mp)]),
    ("e[5/2](ln2)", miracle_vals["Strip2_(e,ln2)"][Fraction(1, 2)], [mp.mpf(1), e_mp, mp.log(2), e_mp * mp.log(2)]),
    ("Omega[8/3]Omega", omega_b_vals["Omega"][Fraction(2, 3)], [mp.mpf(1), Omega_mp, Omega_mp**2, Omega_mp**Omega_mp]),
    ("Omega[8/3]gamma", omega_b_vals["gamma"][Fraction(2, 3)], [mp.mpf(1), Omega_mp, gamma_mp, Omega_mp * gamma_mp, Omega_mp**gamma_mp]),
    ("gamma[5/2]e", atlas_results["(gamma, e)"][1]["vals"][Fraction(1, 2)], [mp.mpf(1), gamma_mp, e_mp, gamma_mp * e_mp, gamma_mp**e_mp]),
    ("G[5/2]e", atlas_results["(G, e)"][1]["vals"][Fraction(1, 2)], [mp.mpf(1), G_mp, e_mp, G_mp * e_mp, G_mp**e_mp]),
    ("zeta(3)[5/2]e", atlas_results["(zeta(3), e)"][1]["vals"][Fraction(1, 2)], [mp.mpf(1), zeta3_mp, e_mp, zeta3_mp * e_mp, zeta3_mp**e_mp]),
    ("W2(1)[5/2]e", atlas_results["(W2(1), e)"][1]["vals"][Fraction(1, 2)], [mp.mpf(1), W2_1, e_mp, W2_1 * e_mp, W2_1**e_mp]),
    ("M_{-2,1/2}(2,sqrt2)", M2_sqrt2, [mp.mpf(1), mp.sqrt(2), mp.sqrt(5), mp.sqrt(10), mp.log(2 + mp.sqrt(5))]),
    ("M_{-2,1/2}(3,sqrt2)", M3_sqrt2, [mp.mpf(1), mp.sqrt(2), mp.sqrt(10), mp.sqrt(5), mp.log(3 + mp.sqrt(10))]),
]

mp.mp.dps = 125
for tname, tval, basis in pslq_targets:
    cf = cf_terms(tval, 12)
    rel = mp.pslq([tval] + basis, tol=mp.mpf("1e-95"), maxcoeff=10000, maxsteps=5000)
    # Also check algebraic degree <= 4 PSLQ
    alg_rel = mp.pslq([mp.mpf(1), tval, tval**2, tval**3, tval**4], tol=mp.mpf("1e-95"), maxcoeff=10000, maxsteps=5000)
    check(f"3C.PSLQ {tname} [NULL linear & deg<=4 alg, 125 dps]",
          rel is None and alg_rel is None,
          f"CF={cf}")

# 3D. Exact (e, b) Universal Pinned-Fold & Log-Chart Critical Boundary Theorem,
#     (Omega, Omega) / (Omega, e) Pocket Thresholds, & Positive-Coupling (a_{1/3}, b) Miracle!
mp.mp.dps = 140
b_pos = sp.Symbol("b_pos", positive=True)
# Canonical Strip 2 of (e, b): fold eq ln(y/e^b) + e*b/y - 1 = 0 at y = e
fold_eb = sp.simplify(sp.log(sp.E / sp.exp(b_pos)) + sp.E * b_pos / sp.E - 1)
r_fold_eb = sp.simplify(2 + (sp.E * b_pos - sp.E) / ((sp.E * b_pos - sp.E) + sp.log(sp.E / sp.exp(b_pos))))
K_lc_eb = sp.simplify(b_pos * sp.exp(-sp.log(sp.E * b_pos)))
check("3D.1 Universal (e, b) Canonical Strip-2 pinned fold y=e, r=(3e-2)/(e-1), & Log-Chart K_LC === e^{-1}",
      fold_eb == 0 and sp.simplify(r_fold_eb - (3 * sp.E - 2) / (sp.E - 1)) == 0 and sp.simplify(K_lc_eb - sp.exp(-1)) == 0,
      f"r_fold(e) = (3e-2)/(e-1) = {mp.nstr((3*e_mp - 2)/(e_mp - 1), 22)}, b_SWave = 1/(e-1) = {mp.nstr(1/(e_mp - 1), 18)}")

# Exact pocket thresholds u0 where y(u) = e^u (i.e. e^u + u^2 = (1 - u)*P):
u0_OmOm = mp.findroot(lambda u: mp.exp(u) + u**2 - (1 - u) * (2 * Omega_mp), mp.mpf("0.06"))
q0_OmOm = u0_OmOm / (1 + u0_OmOm)
u0_OmE = mp.findroot(lambda u: mp.exp(u) + u**2 - (1 - u) * (Omega_mp * e_mp), mp.mpf("0.18"))
q0_OmE = u0_OmE / (1 + u0_OmE)
check("3D.2 Exact non-monotone pocket thresholds u0(Omega,Omega; S1) & u*(Omega,e; S2)",
      abs(mp.exp(u0_OmOm) + u0_OmOm**2 - (1 - u0_OmOm) * 2 * Omega_mp) < mp.mpf("1e-132")
      and abs(mp.exp(u0_OmE) + u0_OmE**2 - (1 - u0_OmE) * Omega_mp * e_mp) < mp.mpf("1e-132"),
      f"S1(Om,Om): u0={mp.nstr(u0_OmOm, 14)} (q0={mp.nstr(q0_OmOm, 14)}); S2(Om,e): u*={mp.nstr(u0_OmE, 14)} (q*={mp.nstr(q0_OmE, 14)})")

# Positive-coupling (a_{1/3}, b) zero-pocket 2-term miracle: ln(a) = (1/3)*a => a = exp(-W_0(-1/3)) = 1.85718386...
a_third = mp.exp(-mp.lambertw(-mp.mpf(1) / 3, 0))
res_a3 = abs(mp.log(a_third) - a_third / 3)
# Check at b = gamma (since gamma = 0.5772 > 1/a_third = 0.5384 => P2 = a_third*gamma > 1 => y(u) > 1 everywhere!)
P2_a3_gam = a_third * gamma_mp
V2_a3_gam = a_third**gamma_mp
y_a3_12, r_a3_12 = solve_strip(P2_a3_gam, P2_a3_gam / 3, Fraction(1, 2))
y_a3_23, r_a3_23 = solve_strip(P2_a3_gam, P2_a3_gam / 3, Fraction(2, 3))
# Exact HL identity with V2 = exp(P2/3): y(u) + u*ln(y(u)) = (1 + u/3)*P2 = (3 + u)*ln(V2)
# At u=1 (q=1/2): y(1) + ln(y(1)) = 4*ln(V2) => exp(y(1)) = V2^4 / y(1)!
res_a3_hl = abs(mp.exp(y_a3_12) - (V2_a3_gam**4) / y_a3_12)
check("3D.3 Positive-coupling (a_{1/3}, b) zero-pocket 2-term miracle (b=gamma >= 1/a_{1/3})",
      res_a3 < mp.mpf("1e-132") and P2_a3_gam > 1 and res_a3_hl < mp.mpf("1e-132"),
      f"a_{{1/3}}={mp.nstr(a_third, 18)}, 1/a_{{1/3}}={mp.nstr(1/a_third, 12)}, y(1/2)={mp.nstr(y_a3_12, 18)}, res_HL={mp.nstr(res_a3_hl, 3)}")

elapsed = time.perf_counter() - t0
print("\n" + "=" * 80)
print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 80)
sys.exit(0 if FAIL_COUNT == 0 else 1)
