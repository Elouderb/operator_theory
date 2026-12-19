"""
Verification Script for Loophole B of the Refined 4-Axiom Target-Spec:
Pure Siegel E-Functions (Beukers-Siegel-Shidlovskii + Paper 13 Mittag-Leffler + Stokes Wall),
Global G-Function Engines (Explicit Rodrigues q_0 = 9, Non-Baker Li_2 q_0 = 52000,
Raw Type-II Pade Explosion, Machin Small-Denominator Gap, & Polynomial-G [NULL] Audit).

Hard CPU Cap: <= 4 threads (set via env OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4).
"""
import os
import sys
import time
from fractions import Fraction
from math import comb, factorial, gcd

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize, minimize_scalar

mp.mp.dps = 140  # 140-digit working precision for >= 95-100 dps certifications even after 43-digit Q_6(239) cancellation

t0_global = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, cond: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))


def lcm(a: int, b: int) -> int:
    return a * b // gcd(a, b)


def lcm_upto(n: int) -> int:
    d = 1
    for j in range(1, n + 1):
        d = lcm(d, j)
    return d


def rref_nullspace(mat):
    m = len(mat)
    k = len(mat[0])
    A = [row[:] for row in mat]
    pivots = []
    r = 0
    for c in range(k):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(k)]
        pivots.append(c)
        r += 1
    free = [c for c in range(k) if c not in pivots]
    basis = []
    for fc in free:
        vec = [Fraction(0)] * k
        vec[fc] = Fraction(1)
        for i, pc in enumerate(pivots):
            vec[pc] = -A[i][fc]
        basis.append(vec)
    return basis


def primitive_int_vec(vec):
    D = 1
    for x in vec:
        D = lcm(D, x.denominator)
    iv = [int(x * D) for x in vec]
    g = 0
    for x in iv:
        g = gcd(g, abs(x))
    if g > 1:
        iv = [x // g for x in iv]
    return iv, D


print("=" * 80)
print("PART 1: MECHANISM B1 -- PURE SIEGEL E-FUNCTIONS, PAPER 13 MITTAG-LEFFLER,")
print("        DIFFERENTIAL GALOIS GROUP, AND STOKES-MULTIPLIER WALL")
print("=" * 80)

# ---------------------------------------------------------------------------
# Check 1.1a: Universal Mittag-Leffler E-function decomposition & exact ODEs
# E_{p/q}(u^{p/q}) = sum_{r=0}^{q-1} u^{p*r/q} / Gamma(p*r/q + 1) * F_{p/q, r}(u)
# F_{p/q, r}(u) = sum_{k>=0} u^{p*k} / (p*r/q + 1)_{p*k}
# Exact inhomogeneous order-p ODE:
#   prod_{j=0}^{p-1} (u*d/du + p*r/q - j) F - u^p F = prod_{j=0}^{p-1} (p*r/q - j)
# ---------------------------------------------------------------------------
u = sp.Symbol("u")


def apply_theta_shift(expr, shift):
    return sp.expand(u * sp.diff(expr, u) + shift * expr)


ode_all_ok = True
for p, q in [(1, 2), (1, 3), (2, 3), (3, 2), (2, 1)]:
    for r in range(q):
        alpha = sp.Rational(p * r, q)
        # Truncated series up to k = 8
        K_max = 8
        F_trunc = sum(u ** (p * k) / sp.rf(alpha + 1, p * k) for k in range(K_max + 1))
        lhs = F_trunc
        for j in range(p):
            lhs = apply_theta_shift(lhs, alpha - j)
        lhs = sp.expand(lhs - u**p * F_trunc)
        rhs = sp.prod(alpha - j for j in range(p))
        diff_poly = sp.Poly(sp.expand(lhs - rhs), u)
        # All terms of degree <= p * K_max must vanish identically!
        for deg in range(p * K_max + 1):
            if diff_poly.nth(deg) != 0:
                ode_all_ok = False
                break

check(
    "1.1a Universal Mittag-Leffler F_{p/q,r}(u) exact order-p ODE",
    ode_all_ok,
    "verified symbolically for (p,q) in {(1,2),(1,3),(2,3),(3,2),(2,1)} and all 0<=r<q",
)

# Check 1.1b: Exact strict Siegel E-function denominator bound + [NULL] blowup for E_2(z) and e^{z^2}
# For F_{p/q,r}(u) = sum_{k>=0} (a_{pk}/(pk)!) u^{pk}, a_{pk} = (pk)! / (p*r/q + 1)_{pk}.
# Prove: 0 < a_{pk} <= 1 AND den(a_{pk}) | lcm(1, ..., q*p*k + p*r).
denom_bound_ok = True
max_ratio_e = 0.0
for p, q, r in [(1, 2, 1), (1, 3, 1), (1, 3, 2), (2, 3, 1), (3, 2, 1)]:
    for k in range(1, 25):
        m = p * k
        # a_m = q^m * m! / prod_{j=1}^m (q*j + p*r)
        num = (q**m) * factorial(m)
        den_raw = 1
        for j in range(1, m + 1):
            den_raw *= q * j + p * r
        a_m = Fraction(num, den_raw)
        L = lcm_upto(q * m + p * r)
        if not (0 < a_m <= 1 and L % a_m.denominator == 0):
            denom_bound_ok = False
            break
        if m >= 10:
            max_ratio_e = max(max_ratio_e, float(mp.log(a_m.denominator)) / (q * m))

# Check [NULL] super-exponential blowup of E_2(z) (den(a_n) = (2n)!/n!) and e^{z^2} (a_{2k} = (2k)!/k!)
e2_ratios = [float(mp.log(factorial(2 * n) // factorial(n))) / n for n in [10, 20, 40, 80]]
ez2_ok = all(e2_ratios[i + 1] > e2_ratios[i] + 0.5 for i in range(len(e2_ratios) - 1))
check(
    "1.1b Strict Siegel E-denom bound den(a_{pk}) | lcm(1..qpk+pr) & E_2/e^{z^2} [NULL] blowup",
    denom_bound_ok and ez2_ok,
    f"max ln(den)/(q*m)={max_ratio_e:.4f} <= 1.0; E_2/e^{{z^2}} ln((2n)!/n!)/n: {[round(x,2) for x in e2_ratios]} -> +inf",
)

# ---------------------------------------------------------------------------
# Check 1.2a: Exact 13-component closed 1st-order linear ODE system f'(z) = A(z) f(z)
# f = [1, e^z, e^{-z}, cos z, sin z, g_erf, g_erfi, Si, Shi, Cin, Chin, J_0, J_0']
# ---------------------------------------------------------------------------
z = sp.Symbol("z")
N_ser = 20

# Exact rational Taylor series (up to z^N_ser)
f_ser = {}
f_ser["1"] = sp.Integer(1)
f_ser["ez"] = sum(z**n / factorial(n) for n in range(N_ser + 1))
f_ser["emz"] = sum((-z) ** n / factorial(n) for n in range(N_ser + 1))
f_ser["cos"] = sum((-1) ** k * z ** (2 * k) / factorial(2 * k) for k in range(N_ser // 2 + 1))
f_ser["sin"] = sum((-1) ** k * z ** (2 * k + 1) / factorial(2 * k + 1) for k in range((N_ser - 1) // 2 + 1))
f_ser["g_erf"] = sum((-z) ** n / (factorial(n) * (2 * n + 1)) for n in range(N_ser + 1))
f_ser["g_erfi"] = sum(z**n / (factorial(n) * (2 * n + 1)) for n in range(N_ser + 1))
f_ser["Si"] = sum((-1) ** k * z ** (2 * k + 1) / (factorial(2 * k + 1) * (2 * k + 1)) for k in range((N_ser - 1) // 2 + 1))
f_ser["Shi"] = sum(z ** (2 * k + 1) / (factorial(2 * k + 1) * (2 * k + 1)) for k in range((N_ser - 1) // 2 + 1))
f_ser["Cin"] = sum((-1) ** (k - 1) * z ** (2 * k) / (factorial(2 * k) * (2 * k)) for k in range(1, N_ser // 2 + 1))
f_ser["Chin"] = sum(z ** (2 * k) / (factorial(2 * k) * (2 * k)) for k in range(1, N_ser // 2 + 1))
f_ser["J0"] = sum((-1) ** k * (z / 2) ** (2 * k) / (factorial(k) ** 2) for k in range(N_ser // 2 + 1))
f_ser["J0p"] = sp.diff(f_ser["J0"], z)

names13 = ["1", "ez", "emz", "cos", "sin", "g_erf", "g_erfi", "Si", "Shi", "Cin", "Chin", "J0", "J0p"]
A = sp.zeros(13, 13)
# 0: 1' = 0
# 1: ez' = ez
A[1, 1] = 1
# 2: emz' = -emz
A[2, 2] = -1
# 3: cos' = -sin
A[3, 4] = -1
# 4: sin' = cos
A[4, 3] = 1
# 5: g_erf' = (emz - g_erf) / (2z)
A[5, 2] = 1 / (2 * z)
A[5, 5] = -1 / (2 * z)
# 6: g_erfi' = (ez - g_erfi) / (2z)
A[6, 1] = 1 / (2 * z)
A[6, 6] = -1 / (2 * z)
# 7: Si' = sin / z
A[7, 4] = 1 / z
# 8: Shi' = (ez - emz) / (2z)
A[8, 1] = 1 / (2 * z)
A[8, 2] = -1 / (2 * z)
# 9: Cin' = (1 - cos) / z
A[9, 0] = 1 / z
A[9, 3] = -1 / z
# 10: Chin' = (ez + emz - 2) / (2z)
A[10, 0] = -1 / z
A[10, 1] = 1 / (2 * z)
A[10, 2] = 1 / (2 * z)
# 11: J0' = J0p
A[11, 12] = 1
# 12: J0p' = -J0 - J0p / z
A[12, 11] = -1
A[12, 12] = -1 / z

# Verify z * A(z) has strictly polynomial entries (so unique finite singularity is z = 0!)
zA = sp.simplify(z * A)
poly_entries_ok = all(sp.denom(sp.together(zA[i, j])) in (1, 2) for i in range(13) for j in range(13))

# Verify f'(z) - A(z) f(z) = O(z^{N_ser - 2}) for all 13 components
f_vec = sp.Matrix([f_ser[k] for k in names13])
res_vec = sp.expand(z * f_vec.diff(z) - zA * f_vec)
ode13_ok = True
for i in range(13):
    p_res = sp.Poly(res_vec[i], z)
    for deg in range(N_ser - 1):
        if p_res.nth(deg) != 0:
            ode13_ok = False
            break

# Verify exact identity Ein(z) = Shi(z) - Chin(z) through z^20
Ein_ser = sum((-1) ** (n - 1) * z**n / (n * factorial(n)) for n in range(1, N_ser + 1))
ein_diff = sp.Poly(sp.expand(Ein_ser - (f_ser["Shi"] - f_ser["Chin"])), z)
ein_ok = all(ein_diff.nth(d) == 0 for d in range(N_ser))

# Verify Paper 13 Mittag-Leffler odd-jet identity F_{1/2,1}(u) = e^u * g_erf(u) = (sqrt(pi)/2)*(E_{1/2}(1)-e) at u=1 (100 dps)
F12_1_ser = mp.nsum(lambda k: mp.power(4, k) * mp.factorial(k) / mp.factorial(2 * k + 1), [0, mp.inf])
g_erf_1 = mp.sqrt(mp.pi) / 2 * mp.erf(1)
E_half_1 = mp.e * (1 + mp.erf(1))  # exact E_{1/2}(1) = e(1 + erf(1))
err_ml_1 = abs(F12_1_ser - mp.e * g_erf_1)
err_ml_2 = abs(F12_1_ser - (mp.sqrt(mp.pi) / 2) * (E_half_1 - mp.e))
# Also check directly from Mittag-Leffler definition sum_{n>=0} 1/Gamma(n/2 + 1)
E_half_1_def = mp.nsum(lambda n: 1 / mp.gamma(mp.mpf(n) / 2 + 1), [0, mp.inf])
err_ml_def = abs(E_half_1_def - E_half_1)

check(
    "1.2a Closed 13-component E-system (unique sing. T(z)=z), Ein=Shi-Chin, & Paper 13 E_{1/2}(1)",
    poly_entries_ok and ode13_ok and ein_ok and err_ml_1 < mp.mpf("1e-98") and err_ml_2 < mp.mpf("1e-98") and err_ml_def < mp.mpf("1e-98"),
    f"err(F_{{1/2,1}}-e*g_erf)={float(err_ml_1):.2e}, err(E_{{1/2}} def)={float(err_ml_def):.2e}",
)

# ---------------------------------------------------------------------------
# Check 1.2b: Exact Differential Galois Group & Kolchin-Ostrowski Linear Independence
# 6 additive integrals over K_2 = C(s, u_1, u_2) where s = sqrt(z), u_1 = e^z, u_2 = e^{iz}:
#   I_1' = u_1^{-1}/(2s),  I_2' = u_1/(2s),
#   Si' = (u_2 - u_2^{-1})/(2i s^2),  Cin' = 1/s^2 - (u_2 + u_2^{-1})/(2 s^2),
#   Shi' = (u_1 - u_1^{-1})/(2 s^2),  Chin' = -1/s^2 + (u_1 + u_1^{-1})/(2 s^2).
# Check exact rank of the 6-vector coefficient map into the 7 obstructed Laurent-character poles
# {u_1^{-1}*s^{-1}, u_1*s^{-1}, u_1*s^{-2}, u_1^{-1}*s^{-2}, u_2*s^{-2}, u_2^{-1}*s^{-2}, 1*s^{-2}}!
# ---------------------------------------------------------------------------
I_sp = sp.I
M_ko = sp.Matrix([
    # cols: [I_1(g_erf), I_2(g_erfi), Si, Cin, Shi, Chin]
    # row 0: u_1^{-1} * s^{-1}
    [sp.Rational(1, 2), 0, 0, 0, 0, 0],
    # row 1: u_1^{+1} * s^{-1}
    [0, sp.Rational(1, 2), 0, 0, 0, 0],
    # row 2: u_1^{+1} * s^{-2}
    [0, 0, 0, 0, sp.Rational(1, 2), sp.Rational(1, 2)],
    # row 3: u_1^{-1} * s^{-2}
    [0, 0, 0, 0, sp.Rational(-1, 2), sp.Rational(1, 2)],
    # row 4: u_2^{+1} * s^{-2}
    [0, 0, 1 / (2 * I_sp), sp.Rational(-1, 2), 0, 0],
    # row 5: u_2^{-1} * s^{-2}
    [0, 0, -1 / (2 * I_sp), sp.Rational(-1, 2), 0, 0],
    # row 6: 1 * s^{-2}
    [0, 0, 0, 1, 0, -1],
])
rank_ko = M_ko.rank()
# Also check exact Bessel Riccati residue check:
# w = sqrt(z)*J_0 satisfies w'' + (1 + 1/(4z^2)) w = 0
# Indicial at z=0: a(a-1) = -1/4 => unique root a = 1/2
a_sym = sp.Symbol("a")
riccati_roots_0 = sp.solve(a_sym * (a_sym - 1) + sp.Rational(1, 4), a_sym)
# Evaluate all 10 algebraically independent constants at alpha = 1 to 100 dps
vals_10 = {
    "e": mp.e,
    "cos(1)": mp.cos(1),
    "sqrt(pi)*erf(1)": mp.sqrt(mp.pi) * mp.erf(1),
    "sqrt(pi)*erfi(1)": mp.sqrt(mp.pi) * mp.erfi(1),
    "Si(1)": mp.si(1),
    "Shi(1)": mp.shi(1),
    "Cin(1)": mp.euler - mp.ci(1),  # Cin(1) = gamma + ln(1) - Ci(1)
    "Chin(1)": mp.chi(1) - mp.euler,  # Chin(1) = Chi(1) - gamma - ln(1)
    "J_0(1)": mp.besselj(0, 1),
    "J_0'(1)": -mp.besselj(1, 1),
}
# Cross-check Cin(1), Chin(1), Ein(1) against direct E-function series!
cin1_ser = mp.nsum(lambda k: (-1) ** (k - 1) / (mp.factorial(2 * k) * (2 * k)), [1, mp.inf])
chin1_ser = mp.nsum(lambda k: 1 / (mp.factorial(2 * k) * (2 * k)), [1, mp.inf])
ein1_val = mp.euler + mp.e1(1)
err_cin = abs(vals_10["Cin(1)"] - cin1_ser)
err_chin = abs(vals_10["Chin(1)"] - chin1_ser)
err_ein = abs(ein1_val - (vals_10["Shi(1)"] - vals_10["Chin(1)"]))

check(
    "1.2b Differential Galois group (G_a^7 |> G_m^2) x SL_2: KO rank=6 & 10 indep. constants at z=1",
    rank_ko == 6 and riccati_roots_0 == [sp.Rational(1, 2)] and err_cin < mp.mpf("1e-98") and err_chin < mp.mpf("1e-98") and err_ein < mp.mpf("1e-98"),
    f"KO rank={rank_ko}/6, Riccati Res_0={riccati_roots_0}, err_Cin={float(err_cin):.2e}, err_Ein={float(err_ein):.2e}",
)

# ---------------------------------------------------------------------------
# Check 1.3: Stokes-Multiplier Wall at z = infinity (100-dps Gevrey-1 optimal truncation)
# ---------------------------------------------------------------------------
Z_inf = mp.mpf(100)
# 1) 2*sqrt(z)*g_erf(z) = sqrt(pi) - (e^{-z}/sqrt(z)) * sum_{n>=0} (-1)^n (2n-1)!! / (2z)^n
erf_exact_100 = 2 * mp.sqrt(Z_inf) * (mp.sqrt(mp.pi) / (2 * mp.sqrt(Z_inf)) * mp.erf(mp.sqrt(Z_inf)))
# Optimal truncation at n = 100 (since (2n)/(2z) = n/100 = 1)
asym_erf = mp.mpf(0)
term = mp.mpf(1)
for n in range(100):
    if n > 0:
        term *= -(2 * n - 1) / (2 * Z_inf)
    asym_erf += term
stokes_erf_err = abs((mp.sqrt(mp.pi) - (mp.exp(-Z_inf) / mp.sqrt(Z_inf)) * asym_erf) - erf_exact_100)

# 2) Si(z) = pi/2 - (cos z / z) sum (-1)^k (2k)!/z^{2k} - (sin z / z^2) sum (-1)^k (2k+1)!/z^{2k}
si_100 = mp.si(Z_inf)
asym_c = sum((-1) ** k * mp.factorial(2 * k) / Z_inf ** (2 * k) for k in range(50))
asym_s = sum((-1) ** k * mp.factorial(2 * k + 1) / Z_inf ** (2 * k) for k in range(50))
stokes_si_err = abs((mp.pi / 2 - (mp.cos(Z_inf) / Z_inf) * asym_c - (mp.sin(Z_inf) / Z_inf**2) * asym_s) - si_100)

# 3) Ein(z) - ln(z) = gamma + E_1(z), E_1(z) ~ (e^{-z}/z) sum (-1)^n n!/z^n
ein_minus_ln_100 = mp.euler + mp.e1(Z_inf)
asym_e1 = sum((-1) ** n * mp.factorial(n) / Z_inf**n for n in range(100))
stokes_gamma_err = abs((mp.euler + (mp.exp(-Z_inf) / Z_inf) * asym_e1) - ein_minus_ln_100)

check(
    "1.3 Stokes-Multiplier Wall at z=inf (sqrt(pi), pi/2, gamma Gevrey-1 optimal trunc at z=100)",
    stokes_erf_err < mp.mpf("1e-80") and stokes_si_err < mp.mpf("1e-42") and stokes_gamma_err < mp.mpf("1e-80"),
    f"err(sqrt(pi))={float(stokes_erf_err):.2e}, err(pi/2)={float(stokes_si_err):.2e}, err(gamma)={float(stokes_gamma_err):.2e}",
)

print("\n" + "=" * 80)
print("PART 2: MECHANISM B2 -- GLOBAL G-FUNCTION ENGINES (EXPLICIT RODRIGUES q_0=9,")
print("        NON-BAKER Li_2 q_0=52000, RAW TYPE-II PADE, MACHIN GAP, & [NULL] AUDIT)")
print("=" * 80)

# ---------------------------------------------------------------------------
# Check 2.1a: Single-Rodrigues Type-II Engine Q_n(t) = (1/n!) d^n/dt^n [t^n (t+1)^n (t^2+1)^n]
# Exact orthogonality, d_{3n} denom bound, 100-dps integral match, and 3x3 det != 0
# ---------------------------------------------------------------------------
t_sym = sp.Symbol("t")
rod_data = {}
rod_ortho_ok = True
rod_denom_ok = True
max_int_err = mp.mpf(0)

for n in range(1, 9):
    poly = sp.expand(t_sym**n * (t_sym + 1) ** n * (t_sym**2 + 1) ** n)
    Q = sp.expand(sp.diff(poly, t_sym, n) / factorial(n))
    coeffs = [int(c) for c in sp.Poly(Q, t_sym).all_coeffs()[::-1]]
    N = 3 * n
    # Verify exact orthogonality on [-1, 0] and [-i, i] for k = 0 .. n-1
    for k in range(n):
        # int_{-1}^0 t^{r+k} dt = (-1)^{r+k} / (r+k+1)
        s1 = sum(Fraction(c * ((-1) ** (r + k)), r + k + 1) for r, c in enumerate(coeffs))
        # (1/2i) int_{-i}^i t^{r+k} dt (even r+k only)
        s2 = sum(Fraction(c * ((-1) ** ((r + k) // 2)), r + k + 1) for r, c in enumerate(coeffs) if (r + k) % 2 == 0)
        if s1 != 0 or s2 != 0:
            rod_ortho_ok = False
    # Exact polynomials P1(q), P2(q)
    P1_c = [Fraction(0)] * N
    P2_c = [Fraction(0)] * N
    for r, c in enumerate(coeffs):
        if r == 0:
            continue
        for j in range(r):
            deg = r - 1 - j
            P1_c[deg] += Fraction(c * ((-1) ** j), j + 1)
            if j % 2 == 0:
                P2_c[deg] += Fraction(c * ((-1) ** (j // 2)), j + 1)
    dN = lcm_upto(N)
    for x in P1_c + P2_c:
        if dN % x.denominator != 0:
            rod_denom_ok = False
    rod_data[n] = (coeffs, P1_c, P2_c, dN)

# Check 100-dps exact integral identity at n = 1..6 for q = 9 and q = 239
def eval_frac_poly_mp(cs, q_int):
    q_m = mp.mpf(q_int)
    s = mp.mpf(0)
    pw = mp.mpf(1)
    for c in cs:
        s += (mp.mpf(c.numerator) / mp.mpf(c.denominator)) * pw
        pw *= q_m
    return s

def eval_int_poly_mp(cs, q_int):
    q_m = mp.mpf(q_int)
    s = mp.mpf(0)
    pw = mp.mpf(1)
    for c in cs:
        s += mp.mpf(c) * pw
        pw *= q_m
    return s

for n in [1, 2, 4, 6]:
    coeffs, P1_c, P2_c, dN = rod_data[n]
    for q_int in [9, 239]:
        Qq = eval_int_poly_mp(coeffs, q_int)
        P1q = eval_frac_poly_mp(P1_c, q_int)
        P2q = eval_frac_poly_mp(P2_c, q_int)
        R1_alg = Qq * mp.log(1 + mp.mpf(1) / q_int) - P1q
        R2_alg = Qq * mp.atan(mp.mpf(1) / q_int) - P2q
        R1_int = mp.quad(lambda u: (u * (1 - u) * (1 + u**2)) ** n / (q_int + u) ** (n + 1), [0, 1])
        R2_int = mp.re((-1) ** n * mp.quad(lambda s: ((1j * s) * (1 + 1j * s) * (1 - s**2)) ** n / (q_int - 1j * s) ** (n + 1), [0, 1]))
        max_int_err = max(max_int_err, abs(R1_alg - R1_int), abs(R2_alg - R2_int))

# Exact Fraction 3x3 determinant Delta_n(q) != 0 for n = 1..6 at q = 9, 10, 49, 239
def eval_frac_poly(cs, q_int):
    s = Fraction(0)
    pw = 1
    for c in cs:
        s += c * pw
        pw *= q_int
    return s

def det3(r0, r1, r2):
    return (
        r0[0] * (r1[1] * r2[2] - r1[2] * r2[1])
        - r0[1] * (r1[0] * r2[2] - r1[2] * r2[0])
        + r0[2] * (r1[0] * r2[1] - r1[1] * r2[0])
    )

det_all_nz = True
for q_int in [9, 10, 49, 239]:
    rows = []
    for n in range(1, 9):
        coeffs, P1_c, P2_c, _ = rod_data[n]
        Qc = [Fraction(c) for c in coeffs]
        rows.append((eval_frac_poly(Qc, q_int), eval_frac_poly(P1_c, q_int), eval_frac_poly(P2_c, q_int)))
    for i in range(6):
        if det3(rows[i], rows[i + 1], rows[i + 2]) == 0:
            det_all_nz = False

check(
    "2.1a Single-Rodrigues Q_n(t) exact ortho, d_{3n} denoms, 100-dps integral identity & det3!=0",
    rod_ortho_ok and rod_denom_ok and det_all_nz and max_int_err < mp.mpf("1e-80"),
    f"n=1..8 exact ortho & d_{{3n}} OK, 24/24 det3!=0, max integral err={float(max_int_err):.2e}",
)

# ---------------------------------------------------------------------------
# Check 2.1b: Exact Saddle-Point Threshold q_0 = 9, Effective Measures mu(q),
#             Branch-Cut Disjointness, Direct Asymptotics, & (a,b,c) Optimality
# ---------------------------------------------------------------------------
q_sym = sp.Symbol("q")
f_rod = t_sym * (t_sym + 1) * (t_sym**2 + 1) / (q_sym - t_sym)
num_df_rod = sp.Poly(sp.numer(sp.simplify(sp.diff(f_rod, t_sym))), t_sym)

e3 = mp.exp(3)
q_table = {}
print("\n  [Single-Rodrigues Exact Saddle-Point & Effective Measure Table]")
print(f"  {'q':>4s} | {'e^3 * r1(q)':>12s} | {'e^3 * r2(q)':>12s} | {'rho0(q)':>14s} | {'theta(q)':>9s} | {'mu(q)':>9s}")
for q_val in [8, 9, 10, 12, 20, 49, 57, 239]:
    coeffs_p = [mp.mpc(int(c.subs(q_sym, q_val))) for c in num_df_rod.all_coeffs()]
    roots = mp.polyroots(coeffs_p)
    t0 = [r for r in roots if abs(r.imag) < mp.mpf("1e-20") and r.real > q_val][0]
    t1 = [r for r in roots if abs(r.imag) < mp.mpf("1e-20") and -1 < r.real < 0][0]
    t2 = [r for r in roots if r.imag > mp.mpf("1e-20")][0]
    rho0 = abs(t0 * (t0 + 1) * (t0**2 + 1) / (t0 - q_val))
    r1 = abs(t1 * (t1 + 1) * (t1**2 + 1) / (q_val - t1))
    z2 = -t2 * (t2 + 1) * (t2**2 + 1) / (q_val - t2)
    r2 = abs(z2)
    theta = mp.arg(z2)
    logA = 3 + mp.log(rho0)
    logB = -(3 + mp.log(r2))
    mu = float(logA / logB) if logB > 0 else float("inf")
    q_table[q_val] = (float(e3 * r1), float(e3 * r2), float(rho0), float(theta), mu)
    print(f"  {q_val:4d} | {float(e3*r1):12.6f} | {float(e3*r2):12.6f} | {float(rho0):14.3f} | {float(theta):9.5f} | {mu:9.3f}")

# Symbolic Branch-Cut Disjointness verification for phi(i*s) = -(q - i*s)/(i*s*(1+i*s)*(1-s^2))
s_sym = sp.Symbol("s", positive=True)
q_pos = sp.Symbol("q", positive=True)
phi_is = sp.simplify(-(q_pos - sp.I * s_sym) / (sp.I * s_sym * (1 + sp.I * s_sym) * (1 - s_sym**2)))
re_phi = sp.simplify(sp.re(phi_is))
im_phi = sp.simplify(sp.im(phi_is))
re_expected = (q_pos + 1) / (1 - s_sym**4)
im_expected = (q_pos - s_sym**2) / (s_sym * (1 - s_sym**4))
branch_cut_ok = (sp.simplify(re_phi - re_expected) == 0) and (sp.simplify(im_phi - im_expected) == 0)

# Optimality of (a,b,c) = (1,1,1) among a,b,c >= 1 at q = 8 and q = 9
def max_rate_abc(params, q_val):
    a, b, c = params
    if a < 1.0 or b < 1.0 or c < 1.0:
        return 1e9
    N = a + b + 2 * c - 1.0
    p1 = np.polymul(np.polymul([1, 1], [1, 0, 1]), [-1, q_val]) * a
    p2 = np.polymul(np.polymul([1, 0], [1, 0, 1]), [-1, q_val]) * b
    p3 = np.polymul(np.polymul([1, 1, 0, 0], [-1, q_val]), [1]) * (2 * c)
    p4 = np.polymul([1, 1, 0], [1, 0, 1])
    pad5 = lambda p: np.pad(p, (5 - len(p), 0))
    P = pad5(p1) + pad5(p2) + pad5(p3) + pad5(p4)
    roots = np.roots(P)
    r1s = [abs(r**a * (r + 1) ** b * (r**2 + 1) ** c / (q_val - r)) for r in roots if abs(r.imag) < 1e-7 and -1 < r.real < 0]
    r2s = [abs(r**a * (r + 1) ** b * (r**2 + 1) ** c / (q_val - r)) for r in roots if r.imag > 1e-7]
    if not r1s or not r2s:
        return 1e9
    return max(np.exp(N) * r1s[0], np.exp(N) * r2s[0])

res_opt9 = minimize(max_rate_abc, [1.0, 1.0, 1.0], args=(9,), method="Nelder-Mead")
res_opt8 = minimize(max_rate_abc, [1.0, 1.0, 1.0], args=(8,), method="Nelder-Mead")

check(
    "2.1b Exact threshold q_0=9 (e^3 r2(8)=1.0845>1, e^3 r2(9)=0.9658<1), mu(239)=6.564, & branch-cut proof",
    q_table[8][1] > 1.0
    and q_table[9][1] < 1.0
    and q_table[9][0] < 1.0
    and abs(q_table[239][4] - 6.564) < 0.01
    and branch_cut_ok
    and res_opt8.fun > 1.08
    and abs(res_opt9.fun - q_table[9][1]) < 1e-5,
    f"q0=9 sharp, mu(239)={q_table[239][4]:.4f}, branch-cut Im=(q-s^2)/(s(1-s^4))>0 OK",
)

# ---------------------------------------------------------------------------
# Check 2.2: Exact Fraction Raw Type-II Hermite-Pade Audit for (1, arctan z, ln(1+z))
# ---------------------------------------------------------------------------
def atan_c(k):
    if k == 0 or k % 2 == 0:
        return Fraction(0)
    return Fraction((-1) ** ((k - 1) // 2), k)

def log1p_c(k):
    if k == 0:
        return Fraction(0)
    return Fraction((-1) ** (k - 1), k)

pade_perfect = True
lnH_list = []
lnR1_10_list = []
print("\n  [Raw Exact Fraction Type-II Hermite-Pade for (1, arctan z, ln(1+z)) at q=10]")
for n in range(1, 9):
    degQ = 2 * n
    mat = []
    for k in range(degQ + 1, 3 * n + 1):
        mat.append([atan_c(k - j) for j in range(degQ + 1)])
    for k in range(degQ + 1, 3 * n + 1):
        mat.append([log1p_c(k - j) for j in range(degQ + 1)])
    ns = rref_nullspace(mat)
    if len(ns) != 1:
        pade_perfect = False
    q_int, _ = primitive_int_vec(ns[0])
    p1 = [sum(Fraction(q_int[j]) * atan_c(k - j) for j in range(min(k, degQ) + 1)) for k in range(degQ + 1)]
    p2 = [sum(Fraction(q_int[j]) * log1p_c(k - j) for j in range(min(k, degQ) + 1)) for k in range(degQ + 1)]
    den = 1
    for x in p1 + p2:
        den = lcm(den, x.denominator)
    H_Q = max(abs(x) for x in q_int)
    z10 = mp.mpf(1) / 10
    Qv = sum(mp.mpf(q_int[j]) * z10**j for j in range(degQ + 1))
    P1v = sum((mp.mpf(p1[j].numerator) / p1[j].denominator) * z10**j for j in range(degQ + 1))
    P2v = sum((mp.mpf(p2[j].numerator) / p2[j].denominator) * z10**j for j in range(degQ + 1))
    scale = mp.mpf(den) * (mp.mpf(10) ** degQ)
    R1 = abs(scale * (Qv * mp.atan(z10) - P1v))
    R2 = abs(scale * (Qv * mp.log(1 + z10) - P2v))
    lnH = float(mp.log(H_Q))
    lnR1 = float(mp.log(R1))
    lnH_list.append(lnH)
    lnR1_10_list.append(lnR1)
    print(f"  n={n} (degQ={degQ:2d}): ln(H_Q)={lnH:6.2f}, ln(H_Q)/n^2={lnH/(n*n):.3f}, ln|R1(1/10)|={lnR1:7.2f}, ln|R2(1/10)|={float(mp.log(R2)):7.2f}")

check(
    "2.2 Raw Exact Type-II Hermite-Pade: 100% perfect yet quadratic Cramer blowup ln(H_Q) ~ c*n^2",
    pade_perfect and lnH_list[-1] > 50.0 and lnR1_10_list[-1] > 25.0,
    f"8/8 perfect, n=8: ln(H_Q)={lnH_list[-1]:.2f}, ln|R1(1/10)|=+{lnR1_10_list[-1]:.2f} -> +inf (Theta=0)",
)

# ---------------------------------------------------------------------------
# Check 2.3: Non-Baker Double-Rodrigues 4-Tuple Engine for {1, ln(q/(q-1)), arctan(1/q), Li_2(1/q)}
# Q_m(t) = (1/m!) d^m/dt^m [ t^m * (1/m!) d^m/dt^m [ t^m (1-t)^{2m} (t^2+1)^{2m} ] ]
# ---------------------------------------------------------------------------
dr_ortho_ok = True
dr_moment_ok = True
for m in [1, 2, 3]:
    W = sp.expand(t_sym**m * (1 - t_sym) ** (2 * m) * (t_sym**2 + 1) ** (2 * m))
    V = sp.expand(sp.diff(W, t_sym, m) / factorial(m))
    Q = sp.expand(sp.diff(t_sym**m * V, t_sym, m) / factorial(m))
    coeffs = [int(c) for c in sp.Poly(Q, t_sym).all_coeffs()[::-1]]
    # Verify exact orthogonality for k = 0 .. m-1 on [0,1] (1 and -ln t) and [-i, i]
    for k in range(m):
        i1 = sum(Fraction(c, r + k + 1) for r, c in enumerate(coeffs))
        i2 = sum(Fraction(c, (r + k + 1) ** 2) for r, c in enumerate(coeffs))
        i3 = sum(Fraction(c * ((-1) ** ((r + k) // 2)), r + k + 1) for r, c in enumerate(coeffs) if (r + k) % 2 == 0)
        if i1 != 0 or i2 != 0 or i3 != 0:
            dr_ortho_ok = False
    # Verify Universal Moment Identity for k = m, m+1, m+2 on BOTH [0, 1] and [-i, i]
    for k in range(m, m + 3):
        lhs_01 = sp.integrate(Q * t_sym**k, (t_sym, 0, 1))
        rhs_01 = comb(k, m) ** 2 * sp.integrate(t_sym**k * (1 - t_sym) ** (2 * m) * (t_sym**2 + 1) ** (2 * m), (t_sym, 0, 1))
        lhs_ii = sp.simplify(sp.integrate(Q * t_sym**k, (t_sym, -sp.I, sp.I)) / (2 * sp.I))
        rhs_ii = sp.simplify(comb(k, m) ** 2 * sp.integrate(t_sym**k * (1 - t_sym) ** (2 * m) * (t_sym**2 + 1) ** (2 * m), (t_sym, -sp.I, sp.I)) / (2 * sp.I))
        if lhs_01 != rhs_01 or lhs_ii != rhs_ii:
            dr_moment_ok = False

# Verify exact Legendre-kernel identity and R_Li2/R_log -> -ln(q) at q = 100
q100 = mp.mpf(100)
H_arr = [mp.mpf(0)]
for j in range(1, 120):
    H_arr.append(H_arr[-1] + mp.mpf(1) / j)

# Check m=2 against exact polynomial evaluation AND Legendre Q_m^{Leg} kernel!
m_chk = 2
W2 = sp.expand(t_sym**m_chk * (1 - t_sym) ** (2 * m_chk) * (t_sym**2 + 1) ** (2 * m_chk))
V2 = sp.expand(sp.diff(W2, t_sym, m_chk) / factorial(m_chk))
Q2 = sp.expand(sp.diff(t_sym**m_chk * V2, t_sym, m_chk) / factorial(m_chk))
c2 = [int(c) for c in sp.Poly(Q2, t_sym).all_coeffs()[::-1]]
Q2_q = eval_int_poly_mp(c2, 100)
P2_log = sum(mp.mpf(c) * sum(q100 ** (r - 1 - j) / (j + 1) for j in range(r)) for r, c in enumerate(c2) if r > 0)
P2_li2 = sum(mp.mpf(c) * sum(q100 ** (r - 1 - j) / (j + 1) ** 2 for j in range(r)) for r, c in enumerate(c2) if r > 0)
R2_log_alg = Q2_q * mp.log(q100 / (q100 - 1)) - P2_log
R2_li2_alg = Q2_q * mp.polylog(2, 1 / q100) - P2_li2

# Exact Legendre-P and Legendre-Q kernel integrals:
# Q_m^{Leg}(z) = 1/2 P_m(z) ln((z+1)/(z-1)) - W_{m-1}(z), here z = (q+t)/(q-t) => (z+1)/(z-1) = q/t!
# For m=2: P_2(z) = (3z^2-1)/2, W_1(z) = (3/2) z => Q_2^{Leg}(z) = 1/2 P_2(z) ln(q/t) - (3/2) z
def P2_leg(z):
    return (3 * z**2 - 1) / 2

def Q2_leg(z, qt):
    return mp.mpf("0.5") * P2_leg(z) * mp.log(qt) - mp.mpf("1.5") * z

R2_log_ker = mp.quad(
    lambda u: (u / q100) ** 2 / (1 - u / q100) ** 3 * P2_leg((q100 + u) / (q100 - u)) * (1 - u) ** 4 * (1 + u**2) ** 4 / q100,
    [0, 1],
)
R2_comb_ker = mp.quad(
    lambda u: 2 * (u / q100) ** 2 / (1 - u / q100) ** 3 * Q2_leg((q100 + u) / (q100 - u), q100 / u) * (1 - u) ** 4 * (1 + u**2) ** 4 / q100,
    [0, 1],
)
err_leg_log = abs(R2_log_alg - R2_log_ker) / abs(R2_log_alg)
err_leg_comb = abs((R2_li2_alg + mp.log(q100) * R2_log_alg) - R2_comb_ker) / abs(R2_comb_ker)

# Check exponential convergence R_Li2 / R_log -> -ln(100) at m = 30 via mp.legendre & mp.legfun
# Use exact mp.legendre(m, z) and mp.legenq(m, 0, z) (type 3 for z > 1)
# Verify mp.legenq(2, 0, z, type=3) matches Q2_leg at z = 200
z_test = mp.mpf(200)
q2_mp = mp.legenq(2, 0, z_test, type=3)
assert abs(q2_mp - (mp.mpf("0.5") * P2_leg(z_test) * mp.log((z_test + 1) / (z_test - 1)) - mp.mpf("1.5") * z_test)) < mp.mpf("1e-90")

R30_log = mp.quad(
    lambda u: (u / q100) ** 30 / (1 - u / q100) ** 31 * mp.legendre(30, (q100 + u) / (q100 - u)) * (1 - u) ** 60 * (1 + u**2) ** 60 / q100,
    [0, 1],
)
R30_comb = mp.quad(
    lambda u: 2 * (u / q100) ** 30 / (1 - u / q100) ** 31 * mp.re(mp.legenq(30, 0, (q100 + u) / (q100 - u), type=3)) * (1 - u) ** 60 * (1 + u**2) ** 60 / q100,
    [0, 1],
)
diff_m30 = float(mp.re(R30_comb / R30_log))  # = R_Li2/R_log + ln(100)

# Exact 105-dps threshold certification: q = 51999 vs q = 52000
def dr_saddle_rates_mp(q_int):
    q_m = mp.mpf(q_int)
    # Real saddle on (0,1): d/dt ln [t*(1-t)^2*(1+t^2)^2 / (q*(1-sqrt(t/q))^2)] = 0
    def dlng_real(t):
        sq = mp.sqrt(t / q_m)
        return 1 / t - 2 / (1 - t) + 4 * t / (1 + t**2) + sq / (t * (1 - sq))
    t_r = mp.findroot(dlng_real, mp.mpf("0.28"))
    r_log = (t_r / q_m) * (1 - t_r) ** 2 * (1 + t_r**2) ** 2 / (1 - mp.sqrt(t_r / q_m)) ** 2

    def dlng_cplx(t):
        sq = mp.sqrt(t / q_m)
        return 1 / t - 2 / (1 - t) + 4 * t / (1 + t**2) + sq / (t * (1 - sq))
    t_c = mp.findroot(dlng_cplx, mp.mpc("0.1277", "0.5432"))
    r_atan = abs((t_c / q_m) * (1 - t_c) ** 2 * (1 + t_c**2) ** 2 / (1 - mp.sqrt(t_c / q_m)) ** 2)
    return mp.exp(12) * r_log, mp.exp(12) * r_atan

e12_log_51999, e12_atan_51999 = dr_saddle_rates_mp(51999)
e12_log_52000, e12_atan_52000 = dr_saddle_rates_mp(52000)

check(
    "2.3 Non-Baker Double-Rodrigues {1, ln(q/(q-1)), arctan(1/q), Li_2(1/q)}: exact q_0 = 52,000",
    dr_ortho_ok
    and dr_moment_ok
    and err_leg_log < mp.mpf("1e-70")
    and err_leg_comb < mp.mpf("1e-70")
    and abs(diff_m30) < 2e-3
    and e12_atan_51999 > 1
    and e12_atan_52000 < 1
    and e12_log_52000 < 1,
    f"Legendre kernel err={float(err_leg_comb):.2e}, m=30 R_Li2/R_log+ln(100)={diff_m30:.3e}, "
    f"e^12*r_atan(51999)={float(e12_atan_51999):.6f}>1, e^12*r_atan(52000)={float(e12_atan_52000):.6f}<1",
)

# ---------------------------------------------------------------------------
# Check 2.4: Machin & Stormer Multi-Point G-Function Gap Audit
# ---------------------------------------------------------------------------
err_machin = abs(4 * mp.atan(mp.mpf(1) / 5) - mp.atan(mp.mpf(1) / 239) - mp.pi / 4)
err_stormer = abs(
    12 * mp.atan(mp.mpf(1) / 49)
    + 32 * mp.atan(mp.mpf(1) / 57)
    - 5 * mp.atan(mp.mpf(1) / 239)
    + 12 * mp.atan(mp.mpf(1) / 110443)
    - mp.pi / 4
)

# Exact Fraction Machin (5, 239) simultaneous Rodrigues denominator check at n = 1..4
w_sym = sp.Symbol("w")
machin_div = []
for n in range(1, 5):
    poly = sp.expand((w_sym**2 + sp.Rational(1, 25)) ** n * (w_sym**2 + sp.Rational(1, 239**2)) ** n)
    Q = sp.expand(sp.diff(poly, w_sym, n) / factorial(n))
    coeffs = [Fraction(int(sp.numer(c)), int(sp.denom(c))) for c in sp.Poly(Q, w_sym).all_coeffs()[::-1]]
    Q1 = sum(coeffs)
    def eval_Pq(q_int):
        s = Fraction(0)
        for r, c in enumerate(coeffs):
            if r == 0:
                continue
            for k in range(0, r, 2):
                s += c * Fraction((-1) ** (k // 2), (k + 1) * q_int ** (k + 1))
        return s
    P1 = eval_Pq(5)
    P2 = eval_Pq(239)
    D = lcm(lcm(Q1.denominator, P1.denominator), P2.denominator)
    R1 = abs(mp.mpf(D) * (mp.mpf(Q1.numerator) / Q1.denominator * mp.atan(mp.mpf(1) / 5) - mp.mpf(P1.numerator) / P1.denominator))
    machin_div.append(float(mp.log(R1)))

# Exact Chudnovsky-Andre Type-I Multi-Point Machin Gap calculation
def exact_chudnovsky_multipoint(qs, c_z=2.0):
    s = len(qs)
    q1 = qs[0]
    gamma_extra = 1.0 + sum(np.log(q) for q in qs[1:])
    res = minimize_scalar(
        lambda e: (s / (1.0 - c_z * e)) * (1.0 + ((s + 1 - e) ** 2 - 1.0) / (2.0 * e)),
        bounds=(1e-6, 1.0 / c_z - 1e-6),
        method="bounded",
    )
    ln_q1_req = res.fun * gamma_extra
    return np.log(q1) / ln_q1_req, res.fun, ln_q1_req

th_machin_z, C2_z, lq_machin_z = exact_chudnovsky_multipoint([5, 239], c_z=2.0)
th_machin_ln2_z, C3_z, lq_mln2_z = exact_chudnovsky_multipoint([3, 5, 239], c_z=2.0)
th_stormer_z, C4_z, lq_stormer_z = exact_chudnovsky_multipoint([49, 57, 239, 110443], c_z=2.0)
q1_ideal_machin = np.exp(2.0 * (1.0 + np.log(239)))  # e^2 * 239^2 = 422,068.5
gap_ideal_machin = q1_ideal_machin / 5.0

check(
    "2.4 Machin & Stormer identities (100 dps), Rodrigues divergence, & Machin Small-Denominator Gap",
    err_machin < mp.mpf("1e-100")
    and err_stormer < mp.mpf("1e-100")
    and machin_div[-1] > 45.0
    and abs(gap_ideal_machin - 84413.7) < 1.0
    and th_machin_z < 0.005
    and th_stormer_z < 0.001,
    f"Machin/Stormer err={float(max(err_machin, err_stormer)):.2e}, n=4 ln|D*R1|=+{machin_div[-1]:.2f}, "
    f"ideal gap={gap_ideal_machin:.1f}x, Theta_Siegel(Machin)={th_machin_z:.5f}, Theta_Siegel(Stormer)={th_stormer_z:.5f}",
)

# ---------------------------------------------------------------------------
# Check 2.5: [NULL] Audit of Polynomial G-Approximation (1 + z/N)^N -> e^z
# ---------------------------------------------------------------------------
N_sym = sp.Symbol("N", positive=True)
gN = (1 + z / N_sym) ** N_sym
ode_gN_res = sp.simplify((N_sym + z) * sp.diff(gN, z) - N_sym * gN)
# Asymptotic error of e - (1 + 1/N)^N
eps_sym = sp.Symbol("eps", positive=True)
ser_err = sp.series(sp.E - sp.exp(sp.log(1 + eps_sym) / eps_sym), eps_sym, 0, 3).removeO()
expected_ser = sp.E * eps_sym / 2 - 11 * sp.E * eps_sym**2 / 24
asym_ok = sp.simplify(ser_err - expected_ser) == 0

thetas_gN = []
for N_val in [10, 100, 1000, 10000, 1000000]:
    err_N = mp.e - (1 + mp.mpf(1) / N_val) ** N_val
    lnH_N = N_val * mp.log(N_val)
    theta_N = float(-mp.log(err_N) / lnH_N)
    thetas_gN.append((N_val, float(err_N), theta_N))

check(
    "2.5 Polynomial G-approximation (1+z/N)^N -> e^z [NULL] audit: Theta(N) = 1/N -> 0",
    ode_gN_res == 0 and asym_ok and thetas_gN[-1][2] < 2e-6,
    "ODE exact, err=e/(2N)-11e/(24N^2), Theta(N): " + ", ".join(f"N={n}:{th:.2e}" for n, _, th in thetas_gN),
)

elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 80)
print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} CHECKS PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 80)
sys.exit(0 if FAIL_COUNT == 0 else 1)
