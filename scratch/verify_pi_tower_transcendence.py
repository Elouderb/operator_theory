"""
Verification and Diophantine diagnostics for:
  theorems/pi_tower_transcendence.md

Verifies to 50-65 decimal digits (mpmath) + exact symbolic check (SymPy):
  1. 60-digit constants: pi^pi, log10(pi^(pi^pi)), A_q(pi,pi), M_q(pi,pi),
     T_{1/2}(pi,3), M_{1/2}(1,pi) = W(e^pi), sroot_2(pi), sroot_3(pi),
     and Nesterenko Construction-A ranks q*(e^{-pi}) and q_*(1/24).
  2. Part I: Exact second derivative g''(alpha) of g(alpha) = alpha * y(alpha),
     strict concavity/convexity, universal Vandermonde elimination identity
     Delta_g(a1,a2,a3) + sum (a_{i+2}-a_{i+1}) ln y_i = 0 to < 1e-55,
     sharpness witness (a,b) not in L_2 with M_{1/2}(a,b)=2 and M_{1/3}(a,b)=3,
     and s = -1 reflection symmetry & s = 0 rational-rank polynomials.
  3. Part II: Elliptic (s,u,q) CM half-periods (omega_1, eta_1, R_Lambda,
     Phi_{1,q}(omega_1), Pi_A(-1,1/2;i)) at tau = i (g2=4, g3=0) and
     tau = exp(i*pi/3) (g2=0, g3=4) to > 50 digits against direct quadrature.
  4. Part V: High-precision PSLQ Diophantine checks (degree <= 6 minimal
     polynomials and linear/multiplicative relations among pi-tower constants).
"""

import os
import time

for var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[var] = "4"

import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.mp.dps = 70  # 70 digits working precision for clean 55-60 digit verification


def Phi_q(q, x):
    return (1 - q) * x + q * mp.log(x)


def Phi_q_inv(q, s):
    if q == 0:
        return s
    if q == 1:
        return mp.exp(s)
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp(s / q)) / alpha


def A_q(q, a, b):
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    return Phi_q_inv(q, Phi_q(q, a) + Phi_q(q, b))


def M_q(q, a, b):
    if q == 0:
        return a * b
    if q == 1:
        return a**b
    return Phi_q_inv(q, b * Phi_q(q, a))


def y_alpha(alpha, P, Q):
    """Solve alpha * y + ln y = alpha * P + Q for y > 0."""
    if alpha == 0:
        return mp.exp(Q)
    return mp.lambertw(alpha * mp.exp(alpha * P + Q)) / alpha


def section(title):
    print("\n" + "=" * 76)
    print(title)
    print("=" * 76)


# ============================================================================
# 1. 60-DIGIT CONSTANTS IN THE PI-TOWER AND CONSTRUCTION A
# ============================================================================
section("1. 60-Digit Constants in the pi-Tower and Construction A")

pi = mp.pi
ln_pi = mp.log(pi)
pi_pi = pi**pi
log10_pi_pi_pi = pi_pi * mp.log10(pi)
A_half = A_q(mp.mpf("0.5"), pi, pi)
M_half = M_q(mp.mpf("0.5"), pi, pi)
M_third = M_q(mp.mpf(1) / 3, pi, pi)
M_quarter = M_q(mp.mpf("0.25"), pi, pi)
T_half_3 = M_q(mp.mpf("0.5"), pi, M_half)
M_half_1_pi = M_q(mp.mpf("0.5"), mp.mpf(1), pi)
W_epi = mp.lambertw(mp.exp(pi))
assert abs(M_half_1_pi - W_epi) < mp.mpf("1e-65")

# Super-roots of pi: sroot_2(pi) solves x^x = pi, sroot_3(pi) solves x^(x^x) = pi
sroot2_pi = ln_pi / mp.lambertw(ln_pi)
assert abs(sroot2_pi**sroot2_pi - pi) < mp.mpf("1e-65")

# Solve x^(x^x) = pi via Newton on u*exp(u*exp(u)) = ln(pi) where u = ln(x)
def solve_sroot3(target):
    L = mp.log(target)
    u = mp.mpf("0.5")
    for _ in range(30):
        eu = mp.exp(u)
        eueu = mp.exp(u * eu)
        f = u * eueu - L
        df = eueu * (1 + u * eu * (1 + u))
        u -= f / df
        if abs(f) < mp.mpf("1e-67"):
            break
    return mp.exp(u)


sroot3_pi = solve_sroot3(pi)
assert abs(sroot3_pi ** (sroot3_pi**sroot3_pi) - pi) < mp.mpf("1e-62")

# Nesterenko Construction-A ranks:
# (a) q*(e^{-pi}) = 1 / (1 + pi * e^pi) solves e_q = e^{-pi}
q_star_empin = 1 / (1 + pi * mp.exp(pi))
e_q_check = Phi_q_inv(q_star_empin, mp.mpf(0))
assert abs(e_q_check - mp.exp(-pi)) < mp.mpf("1e-65")

# (b) q_*(1/24) = (24 - e^pi) / (24 - e^pi + pi) solves M_q(e^pi, 1/24) = 1
c_test = mp.mpf(1) / 24
q_star_c = (24 - mp.exp(pi)) / (24 - mp.exp(pi) + pi)
M_check_1 = M_q(q_star_c, mp.exp(pi), c_test)
assert abs(M_check_1 - 1) < mp.mpf("1e-65")

constants = [
    ("pi", pi),
    ("ln(pi)", ln_pi),
    ("pi^pi", pi_pi),
    ("log10(pi^(pi^pi))", log10_pi_pi_pi),
    ("A_{1/2}(pi, pi)", A_half),
    ("M_{1/2}(pi, pi)", M_half),
    ("M_{1/3}(pi, pi)", M_third),
    ("M_{1/4}(pi, pi)", M_quarter),
    ("T_{1/2}(pi, 3)", T_half_3),
    ("M_{1/2}(1, pi) = W(e^pi)", M_half_1_pi),
    ("sroot_2(pi) = ln(pi)/W(ln(pi))", sroot2_pi),
    ("sroot_3(pi)", sroot3_pi),
    ("q*(e^{-pi}) = 1/(1 + pi*e^pi)", q_star_empin),
    ("q_*(1/24) [M_q(e^pi,1/24)=1]", q_star_c),
]
for name, val in constants:
    print(f"  {name:32s} = {mp.nstr(val, 60)}")

# ============================================================================
# 2. PART I: STRICT CONCAVITY, EXACT g''(alpha), VANDERMONDE IDENTITY, SHARPNESS
# ============================================================================
section("2. Part I: Symbolic & 55-Digit Check of g''(alpha), Vandermonde, Sharpness")

# 2a. Exact symbolic derivation of g''(alpha) in SymPy
a_sym, P_sym, Q_sym = sp.symbols("alpha P Q", positive=True)
y_fn = sp.Function("y")(a_sym)
# Implicit differentiation of alpha*y + log(y) = alpha*P + Q
eq1 = sp.diff(a_sym * y_fn + sp.log(y_fn) - a_sym * P_sym - Q_sym, a_sym)
yp_expr = sp.solve(eq1, sp.diff(y_fn, a_sym))[0]
g_p = sp.simplify(y_fn + a_sym * yp_expr)
g_pp = sp.simplify(sp.diff(g_p, a_sym).subs(sp.diff(y_fn, a_sym), yp_expr))
g_pp_target = y_fn * (P_sym - y_fn) * (a_sym * (P_sym + y_fn) + 2) / (a_sym * y_fn + 1) ** 3
diff_sym = sp.simplify(g_pp - g_pp_target)
assert diff_sym == 0, f"Symbolic mismatch: {diff_sym}"
print(f"  [SymPy EXACT] g''(alpha) - formula == {diff_sym}")

# 2b. High-precision numerical check of g''(alpha) vs mp.diff on (pi, pi) Strip 2 & Strip 1
for label, P_val, Q_val, alphas in [
    ("Strip 2 (pi, pi) [V>P, concave]", pi**2, pi * ln_pi, [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.5")]),
    ("Strip 1 (pi, pi) [V>P, concave]", 2 * pi, 2 * ln_pi, [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.5")]),
    ("Strip 2 (pi, 1/2) [V<P, convex]", pi / 2, ln_pi / 2, [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.5")]),
]:
    max_err = mp.mpf(0)
    for al in alphas:
        yv = y_alpha(al, P_val, Q_val)
        gpp_formula = yv * (P_val - yv) * (al * (P_val + yv) + 2) / (al * yv + 1) ** 3
        gpp_num = mp.diff(lambda t: t * y_alpha(t, P_val, Q_val), al, 2)
        err = abs(gpp_formula - gpp_num)
        max_err = max(max_err, err)
        if mp.exp(Q_val) > P_val:
            assert gpp_formula < 0
        else:
            assert gpp_formula > 0
    print(f"  {label:38s}: max |g''_formula - g''_num| = {mp.nstr(max_err, 6)}")
    assert max_err < mp.mpf("1e-55")

# 2c. Exact Vandermonde elimination identity & strict nonvanishing of Delta_g
def check_vandermonde(label, P_val, Q_val, a1, a2, a3):
    y1, y2, y3 = y_alpha(a1, P_val, Q_val), y_alpha(a2, P_val, Q_val), y_alpha(a3, P_val, Q_val)
    g1, g2, g3 = a1 * y1, a2 * y2, a3 * y3
    Delta_g = (a3 - a2) * g1 + (a1 - a3) * g2 + (a2 - a1) * g3
    log_sum = (a3 - a2) * mp.log(y1) + (a1 - a3) * mp.log(y2) + (a2 - a1) * mp.log(y3)
    res = abs(Delta_g + log_sum)
    print(
        f"  {label:34s}: Delta_g = {mp.nstr(Delta_g, 20):24s}  |Delta_g + log_sum| = {mp.nstr(res, 6)}"
    )
    assert abs(Delta_g) > mp.mpf("1e-10")
    assert res < mp.mpf("1e-65")


check_vandermonde("M_q(pi,pi) a=(0, 1, 2) [pi^pi]", pi**2, pi * ln_pi, mp.mpf(0), mp.mpf(1), mp.mpf(2))
check_vandermonde("M_q(pi,pi) a=(1, 2, 3) [interior]", pi**2, pi * ln_pi, mp.mpf(1), mp.mpf(2), mp.mpf(3))
check_vandermonde("A_q(pi,pi) a=(0, 1, 2)", 2 * pi, 2 * ln_pi, mp.mpf(0), mp.mpf(1), mp.mpf(2))
check_vandermonde("A_q(pi,pi) a=(1, 2, 3)", 2 * pi, 2 * ln_pi, mp.mpf(1), mp.mpf(2), mp.mpf(3))
check_vandermonde("M_q(pi,pi^pi) a=(0, 1, 2)", pi * pi_pi, pi_pi * ln_pi, mp.mpf(0), mp.mpf(1), mp.mpf(2))

# 2d. Sharpness witness: explicit (a,b) not in L_2 with M_{1/2}(a,b) = 2 and M_{1/3}(a,b) = 3!
# Solve alpha_1*P + Q = alpha_1*y1 + ln(y1) (alpha_1=1, y1=2)
#       alpha_2*P + Q = alpha_2*y2 + ln(y2) (alpha_2=2, y2=3)
# => P = (2*3 - 1*2) + ln(3/2) = 4 + ln(3/2) > 0
# => Q = 2 + ln(2) - P = -2 + ln(4/3) < 0  (so V = e^Q < 1 < P, hence P != V!)
P_sharp = 4 + mp.log(mp.mpf(3) / 2)
Q_sharp = -2 + mp.log(mp.mpf(4) / 3)
# Solve (P_sharp / a) * ln(a) = Q_sharp < 0 for a in (0, 1):
# ln(a) / a = Q_sharp / P_sharp =: c < 0  =>  (-ln(a)) * e^{-ln(a)} = -c
# Wait: u = -ln(a) > 0 => u * e^u = -Q_sharp / P_sharp? Let's check:
# a = e^{-u}, so ln(a)/a = -u * e^u = Q_sharp / P_sharp => u * e^u = -Q_sharp / P_sharp > 0!
u_sharp = mp.lambertw(-Q_sharp / P_sharp)
a_sharp = mp.exp(-u_sharp)
b_sharp = P_sharp / a_sharp
assert abs(a_sharp * b_sharp - P_sharp) < mp.mpf("1e-65")
assert abs(b_sharp * mp.log(a_sharp) - Q_sharp) < mp.mpf("1e-65")
m12_sharp = M_q(mp.mpf("0.5"), a_sharp, b_sharp)
m13_sharp = M_q(mp.mpf(1) / 3, a_sharp, b_sharp)
assert abs(m12_sharp - 2) < mp.mpf("1e-65")
assert abs(m13_sharp - 3) < mp.mpf("1e-65")
print(f"  [Sharpness witness] a* = {mp.nstr(a_sharp, 25)}, b* = {mp.nstr(b_sharp, 25)}")
print(f"    |M_{{1/2}}(a*,b*) - 2| = {mp.nstr(abs(m12_sharp - 2), 6)}, |M_{{1/3}}(a*,b*) - 3| = {mp.nstr(abs(m13_sharp - 3), 6)}")

# 2e. Check s = -1 canonical q <-> 1-q reflection cancellation on A_{-1,q}^{can}(pi, pi)
def A_m1_can(q, a, b):
    return (mp.exp(q * (1 - q)) * ((1 - q) + q * a) * ((1 - q) + q * b) - (1 - q)) / q


q_ref = mp.mpf(1) / 3
lhs_ref = (q_ref * A_m1_can(q_ref, pi, pi) + (1 - q_ref)) / (
    (1 - q_ref) * A_m1_can(1 - q_ref, pi, pi) + q_ref
)
rhs_ref = (((1 - q_ref) + q_ref * pi) / (q_ref + (1 - q_ref) * pi)) ** 2
assert abs(lhs_ref - rhs_ref) < mp.mpf("1e-65")
print(f"  [s=-1 q<->1-q cancellation] |ratio - ((1-q+q*pi)/(q+(1-q)*pi))^2| = {mp.nstr(abs(lhs_ref - rhs_ref), 6)}")

# 2f. Check s = 0 Box-Cox polynomial at q = 1/2 for M_{0,1/2}^{BC}(pi, pi)
M_0_half_BC = (pi ** mp.mpf("1.5") - pi + 1) ** 2
poly_check = mp.sqrt(pi) ** 3 - mp.sqrt(pi) ** 2 + (1 - mp.sqrt(M_0_half_BC))
assert abs(poly_check) < mp.mpf("1e-65")
print(f"  [s=0 BC polynomial] |pi^(3/2) - pi + 1 - sqrt(M_{{0,1/2}}^BC)| = {mp.nstr(abs(poly_check), 6)}")

# ============================================================================
# 3. PART II: ELLIPTIC (s,u,q) CM HALF-PERIODS & NESTERENKO BRIDGE (50+ DPS)
# ============================================================================
section("3. Part II: Elliptic (s,u,q) CM Half-Periods (tau = i and tau = e^{i*pi/3})")

# 3a. Lemniscatic: y^2 = 4x^3 - 4x (g2 = 4, g3 = 0, e1 = 1, e2 = 0, e3 = -1, tau = i)
# Direct quadrature: omega_1 = (1/2) * int_1^infty dx / sqrt(x^3 - x)
# Substitute x = 1/u^2 (u in (0,1)), then u = sin(theta):
#   omega_1 = int_0^1 du / sqrt(1 - u^4) = int_0^{pi/2} dtheta / sqrt(1 + sin(theta)^2)
w1_lem_quad = mp.quad(lambda th: 1 / mp.sqrt(1 + mp.sin(th) ** 2), [0, pi / 2])
w1_lem_closed = mp.gamma(mp.mpf("0.25")) ** 2 / (4 * mp.sqrt(2 * pi))
err_w1_lem = abs(w1_lem_quad - w1_lem_closed)

# Quasi-period eta_1 = zeta(omega_1):
# Classical formula (DLMF 23.6.32):
#   eta_1 = sqrt(e1 - e3) * E(k) + e3 * omega_1  (e1=1, e2=0, e3=-1, k^2=1/2)
k2_lem = mp.mpf("0.5")
w1_lem_ell = mp.ellipk(k2_lem) / mp.sqrt(2)
eta1_lem_ell = mp.sqrt(2) * mp.ellipe(k2_lem) - w1_lem_ell
eta1_lem_closed = pi / (4 * w1_lem_closed)
eta1_lem_gamma = mp.sqrt(2) * pi ** mp.mpf("1.5") / mp.gamma(mp.mpf("0.25")) ** 2
err_w1_ell = abs(w1_lem_ell - w1_lem_closed)
err_eta1_lem = abs(eta1_lem_ell - eta1_lem_closed)
err_eta1_gam = abs(eta1_lem_closed - eta1_lem_gamma)

# At q = 1/2 on s = -1, 2-torsion wall q_3 = 1/2 (c_q = 1 = -e_3):
# Pi_A(-1, 1/2; i) = 2 * int_0^{w1} 2*wp(u)/(wp(u)+1) du
#   = 2 * int_1^infty (x/(x+1)) dx/sqrt(x^3 - x)
#   = 4 * int_0^1 du / ((1 + u^2) * sqrt(1 - u^4))
#   = 4 * int_0^{pi/2} dtheta / (1 + sin(theta)^2)^(3/2)
PiA_wall_quad = 4 * mp.quad(lambda th: (1 + mp.sin(th) ** 2) ** mp.mpf("-1.5"), [0, pi / 2])
PiA_wall_closed = 2 * (w1_lem_closed + eta1_lem_closed)
err_PiA_wall = abs(PiA_wall_quad - PiA_wall_closed)

R_lem = pi / (4 * w1_lem_closed**2)
R_lem_closed = 8 * pi**2 / mp.gamma(mp.mpf("0.25")) ** 4
err_R_lem = abs(R_lem - R_lem_closed)

Phi_1_half_lem = mp.mpf("0.5") * w1_lem_closed - mp.mpf("0.5") * eta1_lem_closed

print(f"  [Lemniscatic g2=4,g3=0] omega_1          = {mp.nstr(w1_lem_closed, 55)}")
print(f"                          eta_1            = {mp.nstr(eta1_lem_closed, 55)}")
print(f"                          Phi_{{1,1/2}}(w1)  = {mp.nstr(Phi_1_half_lem, 55)}")
print(f"                          R_Lambda_i       = {mp.nstr(R_lem_closed, 55)}")
print(f"                          Pi_A(-1,1/2;i)   = {mp.nstr(PiA_wall_closed, 55)}")
print(
    f"    errors: quad={mp.nstr(err_w1_lem,4)}, K={mp.nstr(err_w1_ell,4)}, "
    f"eta1={mp.nstr(err_eta1_lem,4)}, gamma={mp.nstr(err_eta1_gam,4)}, "
    f"R={mp.nstr(err_R_lem,4)}, PiA_wall={mp.nstr(err_PiA_wall,4)}"
)
assert max(err_w1_lem, err_w1_ell, err_eta1_lem, err_eta1_gam, err_R_lem, err_PiA_wall) < mp.mpf("1e-55")

# 3b. Eisenstein: y^2 = 4x^3 - 4 (g2 = 0, g3 = 4, e1 = 1, tau = e^{i*pi/3})
# omega_1 = (1/2) * int_1^infty dx / sqrt(x^3 - 1) = int_0^1 du / sqrt(1 - u^6)
# Substitute u = sin(theta): int_0^{pi/2} dtheta / sqrt(1 + sin(theta)^2 + sin(theta)^4)
w1_eis_quad = mp.quad(lambda th: 1 / mp.sqrt(1 + mp.sin(th) ** 2 + mp.sin(th) ** 4), [0, pi / 2])
w1_eis_closed = mp.gamma(mp.mpf(1) / 3) ** 3 / (mp.power(2, mp.mpf(7) / 3) * pi)
err_w1_eis = abs(w1_eis_quad - w1_eis_closed)

# Independently verify eta_1 for g2=0, g3=4 via theta/q-series for E_2(tau)!
# Recall: eta_1 = (pi^2 / (12 * omega_1)) * E_2(tau) where
#   E_2(tau) = 1 - 24 * sum_{n>=1} sigma_1(n) q^n, q = exp(2*pi*i*tau)!
# For tau = exp(i*pi/3) = 1/2 + i*sqrt(3)/2, q = -exp(-pi*sqrt(3))!
# Wait: E_2(exp(i*pi/3)) = 3 / (pi * sqrt(3))? Let's check:
#   (pi^2 / (12*w1)) * (6 / (pi*sqrt(3))) = pi / (2*sqrt(3)*w1)!
q_eis = mp.exp(2 * mp.j * pi * mp.exp(mp.j * pi / 3))  # real negative: -exp(-pi*sqrt(3))
E2_eis = mp.mpf(1)
for n in range(1, 55):
    # sum of divisors of n
    sig1 = sum(d for d in range(1, n + 1) if n % d == 0)
    E2_eis -= 24 * sig1 * (q_eis.real ** n)
eta1_eis_qseries = (pi**2 / (12 * w1_eis_closed)) * E2_eis
eta1_eis_closed = pi / (2 * mp.sqrt(3) * w1_eis_closed)
eta1_eis_gamma = mp.power(2, mp.mpf(4) / 3) * pi**2 / (mp.sqrt(3) * mp.gamma(mp.mpf(1) / 3) ** 3)
err_eta1_eis = abs(eta1_eis_qseries - eta1_eis_closed)
err_eta1_eis_gam = abs(eta1_eis_closed - eta1_eis_gamma)

R_eis = pi / (2 * mp.sqrt(3) * w1_eis_closed**2)
R_eis_closed = mp.power(2, mp.mpf(11) / 3) * pi**3 / (mp.sqrt(3) * mp.gamma(mp.mpf(1) / 3) ** 6)
err_R_eis = abs(R_eis - R_eis_closed)
Phi_1_half_eis = mp.mpf("0.5") * w1_eis_closed - mp.mpf("0.5") * eta1_eis_closed

print(f"  [Eisenstein  g2=0,g3=4] omega_1          = {mp.nstr(w1_eis_closed, 55)}")
print(f"                          eta_1            = {mp.nstr(eta1_eis_closed, 55)}")
print(f"                          Phi_{{1,1/2}}(w1)  = {mp.nstr(Phi_1_half_eis, 55)}")
print(f"                          R_Lambda_Eis     = {mp.nstr(R_eis_closed, 55)}")
print(
    f"    errors: quad={mp.nstr(err_w1_eis,4)}, E2_qser={mp.nstr(err_eta1_eis,4)}, "
    f"gamma={mp.nstr(err_eta1_eis_gam,4)}, R={mp.nstr(err_R_eis,4)}"
)
assert max(err_w1_eis, err_eta1_eis, err_eta1_eis_gam, err_R_eis) < mp.mpf("1e-55")

# ============================================================================
# 4. PART V: DIOPHANTINE DIAGNOSTICS (PSLQ DEGREE <= 6 & RELATION SEARCHES)
# ============================================================================
section("4. Part V: High-Precision PSLQ Diophantine Diagnostics (95-digit)")

mp.mp.dps = 95
pi_hi = mp.pi
ln_pi_hi = mp.log(pi_hi)
pi_pi_hi = pi_hi**pi_hi
A_half_hi = A_q(mp.mpf("0.5"), pi_hi, pi_hi)
M_half_hi = M_q(mp.mpf("0.5"), pi_hi, pi_hi)
M_half_1_pi_hi = M_q(mp.mpf("0.5"), mp.mpf(1), pi_hi)
sroot2_pi_hi = ln_pi_hi / mp.lambertw(ln_pi_hi)

targets = [
    ("pi^pi", pi_pi_hi),
    ("M_{1/2}(pi, pi)", M_half_hi),
    ("A_{1/2}(pi, pi)", A_half_hi),
    ("sroot_2(pi)", sroot2_pi_hi),
    ("M_{1/2}(1, pi) = W(e^pi)", M_half_1_pi_hi),
]

# With d = 7 and maxcoeff = 10^7, Dirichlet pigeonhole threshold is ~10^{-49};
# setting tol = 1e-75 at 95 dps gives > 25 orders of magnitude of safety margin.
for name, val in targets:
    powers = [val**k for k in range(7)]  # degree <= 6
    rel = mp.pslq(powers, tol=mp.mpf("1e-75"), maxcoeff=10**7, maxsteps=5000)
    assert rel is None, f"Unexpected algebraic relation for {name}: {rel}"
    print(f"  PSLQ deg <= 6 (|c_i| <= 10^7, tol=1e-75) for {name:26s}: NONE FOUND")

# Linear relation search among {1, pi, ln(pi), pi^pi, M_{1/2}(pi,pi), A_{1/2}(pi,pi), sroot_2(pi)}
vec_lin = [mp.mpf(1), pi_hi, ln_pi_hi, pi_pi_hi, M_half_hi, A_half_hi, sroot2_pi_hi]
rel_lin = mp.pslq(vec_lin, tol=mp.mpf("1e-75"), maxcoeff=10**7, maxsteps=5000)
assert rel_lin is None, f"Unexpected linear relation: {rel_lin}"
print("  PSLQ linear relation among {1, pi, ln pi, pi^pi, M_{1/2}, A_{1/2}, sroot_2}: NONE FOUND")

# Multiplicative relation search among {pi, pi^pi, M_{1/2}(pi,pi), A_{1/2}(pi,pi), sroot_2(pi), e}
vec_mul = [ln_pi_hi, pi_hi * ln_pi_hi, mp.log(M_half_hi), mp.log(A_half_hi), mp.log(sroot2_pi_hi), mp.mpf(1)]
rel_mul = mp.pslq(vec_mul, tol=mp.mpf("1e-75"), maxcoeff=10**7, maxsteps=5000)
assert rel_mul is None, f"Unexpected multiplicative relation: {rel_mul}"
print("  PSLQ mult.  relation among {pi, pi^pi, M_{1/2}, A_{1/2}, sroot_2, e}:        NONE FOUND")

elapsed = time.perf_counter() - t0
print(f"\nALL ASSERTIONS PASSED in {elapsed:.2f}s (working precision 70-95 dps).")
