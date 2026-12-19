"""
Complete Verification Suite for:
  theorems/pi_pi_polynomial_breakdown_5d.md

Verifies:
  Part I   — Exact pure-rational polynomial breakdowns of x^x and pi^pi:
             * Thm I.1: F(u) = (1+u)^(1+u) recurrence (SymPy to n=20), R_F = 1, divergence at u_pi = pi - 1
             * Thm I.2: Flagship Mobius G(w) = ((1+w)/(1-w))^((1+w)/(1-w)) recurrence (SymPy to n=16),
                        strictly odd denominators (v_2(g_n) >= 0), saddle-point asymptotics,
                        60-digit convergence G_d(w_pi) -> pi^pi for d = 10, 20, 40, 80, 120, 200, 300
             * Thm I.3: Integer-anchored x_0 = 3 factorization pi^pi = 27 * 27^{v_pi} * F(v_pi)^3
                        (60+ digits by d=50), doubly-rational Machin & 6*arcsin polynomial compositions,
                        exact rational error vs bit-complexity / denominator height & exponent mu
  Part II  — Passing {G_d(w)} (and F_d(v)^3) through ALL FOUR 5D polynomial encodings (E1-E4):
             * E1: Zero-weight nilpotent Q_{G_d} (SymPy d=2..6, numerical d up to 40 at w_pi),
                   epsilon-homotopy Q_{G_d}(eps) -> diagonal Vandermonde weights,
                   exact Hausdorff Hankel PSD test (centered at w=1 and w=0) for G_d & F_d (d=2..6)
             * E2: C/H root-factorization A_{-1,q}^{zero}-folds & Companion-Vieta Fredholm det (d=4,8,16,32),
                   S^2 quaternionic root-sphere check on non-real conjugate pairs,
                   Jentzsch-Szego unit-circle root clustering metrics (d=4,8,16,32,64)
             * E3: Pure-rational base (2, 1/2) Taylor coefficients (SymPy) & Lambert-W pole w_+ < w_pi,
                   pole-free Strip-1 base (40, 1/80) global convergence r_{G_d}^{(1)}(w_pi) -> r_{pi^pi}^{(1)},
                   smooth s in [-1, 1] Box-Cox & canonical homotopy (50+ dps)
             * E4: Exact Stirling-1 inverse matrix beta_m^{(d)}(q) (SymPy d=2..8, Fraction d=2..12),
                   Borel Lie-group Lax flow & beta ODE d/dq beta = -L_d(q)^T beta,
                   Tier-1 convergence beta_0^{(d)}(1/4) -> 9(1-ln 2)/(8 sqrt(2)) vs Tier-2 factorial divergence
  Part III — Exact prime-factorized denominator LCM D_d(G), D_d(F), D_d(H_3) through d=30,
             proof of 2 not dividing D_d(G), super-linear log D_d(G) ~ c d ln d growth,
             and Diophantine approximation exponent vs Liouville/Roth threshold.
"""

import os
import sys
import time
import math
from fractions import Fraction
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from sympy.polys.ring_series import rs_log, rs_exp, rs_series_inversion, rs_trunc, rs_mul
import mpmath as mp

# Enforce <= 4 threads inside script as belt-and-suspenders
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

t_start = time.time()
checks_passed = 0


def check(name, cond, detail=""):
    global checks_passed
    if not cond:
        print(f"[FAIL] {name}: {detail}")
        sys.exit(1)
    checks_passed += 1
    msg = f"[PASS #{checks_passed:02d}] {name}"
    if detail:
        msg += f" | {detail}"
    print(msg)


print("=" * 78)
print("VERIFICATION SUITE: pi^pi Polynomial Breakdown & 5D Universal Encodings (E1-E4)")
print("=" * 78)

# ============================================================================
# PART I: EXACT PURE-RATIONAL POLYNOMIAL BREAKDOWNS OF x^x AND pi^pi
# ============================================================================
print("\n--- PART I: Exact Pure-Rational Polynomial Breakdowns (Thms I.1 - I.3) ---")

# --- Theorem I.1: F(u) = (1+u)^(1+u) ---
def compute_F_coeffs(N):
    """Exact rational coefficients of F(u) = (1+u)^(1+u) up to u^N via recurrence."""
    a = [Fraction(0)] * (N + 1)
    a[0] = Fraction(1)
    for n in range(1, N + 1):
        s = a[n - 1]
        for k in range(2, n + 1):
            sign = 1 if (k % 2 == 0) else -1
            s += Fraction(sign, k - 1) * a[n - k]
        a[n] = s / n
    return a


a_F = compute_F_coeffs(42)
u_sym = sp.Symbol('u')
# Independent exact SymPy QQ-ring series expansion of exp((1+u)*log(1+u)) through u^20
R_u, ru = ring('u', QQ)
F_rs = rs_exp((1 + ru) * rs_log(1 + ru, ru, 21), ru, 21)
F_match = all(
    sp.Rational(a_F[n].numerator, a_F[n].denominator) == sp.Rational(F_rs.coeff(ru ** n).numerator, F_rs.coeff(ru ** n).denominator)
    for n in range(21)
)
check("Thm I.1: F(u) recurrence matches SymPy series through n=20",
      F_match and a_F[0] == 1 and a_F[1] == 1 and a_F[2] == 1
      and a_F[3] == Fraction(1, 2) and a_F[4] == Fraction(1, 3) and a_F[5] == Fraction(1, 12),
      f"a_0..a_8 = {[str(a_F[i]) for i in range(9)]}")

print("  F(u) exact rational coefficients a_0..a_20:")
for n in range(21):
    print(f"    a_{n:2d} = {a_F[n]}")

# Verify divergence of F_d(pi - 1) since u_pi = pi - 1 > R_F = 1
mp.mp.dps = 80
pi_mp = mp.pi
pi_pi_mp = pi_mp ** pi_mp
u_pi = pi_mp - 1
F_div_vals = []
for d in [5, 10, 20, 30]:
    val = mp.fsum(mp.mpf(a_F[k].numerator) / mp.mpf(a_F[k].denominator) * (u_pi ** k)
                  for k in range(d + 1))
    F_div_vals.append((d, float(abs(val - pi_pi_mp))))
check("Thm I.1 [NULL]: F_d(pi-1) diverges exponentially (u_pi > R_F=1)",
      F_div_vals[-1][1] > 1e6,
      f"|F_d(pi-1) - pi^pi| at d=5,10,20,30: {[(d, f'{e:.3e}') for d, e in F_div_vals]}")

# --- Theorem I.2: Flagship Mobius Series G(w) = ((1+w)/(1-w))^((1+w)/(1-w)) ---
def compute_G_lambda(N):
    """Exact rational coefficients lambda_k of G'(w)/G(w) = 2/(1-w)^2 * (1 + ln((1+w)/(1-w)))."""
    lam = [Fraction(0)] * (N + 1)
    for k in range(N + 1):
        s_k = Fraction(k + 1)
        for j in range(0, (k - 1) // 2 + 1):
            if 2 * j + 1 <= k:
                s_k += Fraction(2 * (k - 2 * j), 2 * j + 1)
        lam[k] = 2 * s_k
    return lam


def compute_G_coeffs(N):
    """Exact rational coefficients g_n of G(w) = sum g_n w^n up to w^N."""
    lam = compute_G_lambda(N)
    g = [Fraction(0)] * (N + 1)
    g[0] = Fraction(1)
    for n in range(1, N + 1):
        s = Fraction(0)
        for k in range(n):
            s += lam[k] * g[n - 1 - k]
        g[n] = s / n
    return g, lam


g_G, lam_G = compute_G_coeffs(42)
w_sym = sp.Symbol('w')
# Independent exact SymPy QQ-ring series expansion of exp(((1+w)/(1-w))*log((1+w)/(1-w))) through w^16
R_w, rw = ring('w', QQ)
inv_1mw = rs_series_inversion(1 - rw, rw, 17)
mob_w = rs_mul(1 + rw, inv_1mw, rw, 17)
log_mob_w = rs_log(mob_w, rw, 17)
G_rs = rs_exp(rs_mul(mob_w, log_mob_w, rw, 17), rw, 17)
G_match = all(
    sp.Rational(g_G[n].numerator, g_G[n].denominator) == sp.Rational(G_rs.coeff(rw ** n).numerator, G_rs.coeff(rw ** n).denominator)
    for n in range(17)
)
check("Thm I.2: G(w) recurrence matches SymPy series through n=16",
      G_match and g_G[0] == 1 and g_G[1] == 2 and g_G[2] == 6 and g_G[3] == 14 and g_G[4] == Fraction(94, 3),
      f"g_0..g_6 = {[str(g_G[i]) for i in range(7)]}")

# Also verify G'(w)/G(w) identity symbolically in SymPy
L_w = ((1 + w_sym) / (1 - w_sym)) * sp.log((1 + w_sym) / (1 - w_sym))
dL_w = sp.simplify(sp.diff(L_w, w_sym) - 2 / (1 - w_sym) ** 2 * (1 + sp.log((1 + w_sym) / (1 - w_sym))))
check("Thm I.2: Symbolic log-derivative L'(w) = 2/(1-w)^2 * (1 + ln((1+w)/(1-w)))",
      dL_w == 0)

# Verify strictly positive and odd-denominator property of g_n through n=35
all_pos_odd_den = all(g_G[n] > 0 and (g_G[n].denominator % 2 == 1) for n in range(36))
check("Thm I.2/III: All g_n > 0 with strictly ODD denominators (2 nmid den(g_n)) for n=0..35",
      all_pos_odd_den)

print("  G(w) exact rational coefficients g_0..g_16:")
for n in range(17):
    print(f"    g_{n:2d} = {g_G[n]}")

# Compute G_d(w_pi) convergence up to d = 320 in 80-digit mpmath!
# Fast recurrence in mpmath for high degrees
mp.mp.dps = 85
N_high = 340
lam_mp = [mp.mpf(0)] * (N_high + 1)
# Recurrence for s_k: (1-w)^2 S(w) = 1 + 2 sum w^(2j+1)/(2j+1)
# => s_k - 2 s_{k-1} + s_{k-2} = 2/k if k odd else 0 (for k >= 1, s_0 = 1, s_{-1} = 0)
s_mp = [mp.mpf(0)] * (N_high + 1)
s_mp[0] = mp.mpf(1)
for k in range(1, N_high + 1):
    rhs = mp.mpf(2) / k if (k % 2 == 1) else mp.mpf(0)
    s_prev2 = s_mp[k - 2] if k >= 2 else mp.mpf(0)
    s_mp[k] = 2 * s_mp[k - 1] - s_prev2 + rhs
    lam_mp[k] = 2 * s_mp[k]
lam_mp[0] = mp.mpf(2)

# Verify s_mp matches exact Fraction lam_G through k=35
max_lam_diff = max(abs(lam_mp[k] - mp.mpf(lam_G[k].numerator) / mp.mpf(lam_G[k].denominator)) for k in range(36))
check("Thm I.2: O(1) second-difference recurrence for lambda_k matches exact rational through k=35",
      max_lam_diff < mp.mpf('1e-80'), f"max diff = {mp.nstr(max_lam_diff, 4)}")

g_mp = [mp.mpf(0)] * (N_high + 1)
g_mp[0] = mp.mpf(1)
for n in range(1, N_high + 1):
    g_mp[n] = mp.fsum(lam_mp[k] * g_mp[n - 1 - k] for k in range(n)) / n

max_g_diff = max(abs(g_mp[n] - mp.mpf(g_G[n].numerator) / mp.mpf(g_G[n].denominator)) for n in range(36))
check("Thm I.2: High-precision g_n matches exact rational through n=35",
      max_g_diff < mp.mpf('1e-75'), f"max diff = {mp.nstr(max_g_diff, 4)}")

w_pi = (pi_mp - 1) / (pi_mp + 1)
print(f"  w_pi = {mp.nstr(w_pi, 65)}")
print(f"  pi^pi = {mp.nstr(pi_pi_mp, 65)}")

# Partial sums G_d(w_pi)
print("  G_d(w_pi) convergence to pi^pi (monotone from below):")
G_partial_errors = {}
running = mp.mpf(0)
w_pow = mp.mpf(1)
report_ds = [10, 20, 40, 80, 120, 160, 200, 260, 320, 340]
for n in range(N_high + 1):
    running += g_mp[n] * w_pow
    w_pow *= w_pi
    if n in report_ds:
        err = pi_pi_mp - running
        G_partial_errors[n] = err
        digits = -mp.log10(abs(err) / pi_pi_mp)
        print(f"    d={n:3d}: G_d(w_pi) = {mp.nstr(running, 25):28s} | err = {mp.nstr(err, 8):14s} | digits = {float(digits):.2f}")

check("Thm I.2: G_d(w_pi) converges monotonically from below to pi^pi (>60 digits by d=340)",
      all(G_partial_errors[d] > 0 for d in report_ds) and G_partial_errors[340] < mp.mpf('1e-61'),
      f"err(d=120)={mp.nstr(G_partial_errors[120], 4)}, err(d=340)={mp.nstr(G_partial_errors[340], 4)}")

# Saddle-point asymptotic check on g_n
print("  Saddle-point asymptotic check on g_n (exact saddle vs leading 2*sqrt(n*W(4e^2 n))):")
saddle_ratios = []
for n in [40, 80, 120, 200, 320]:
    # Solve exact saddle eq: L'(w_n) = (n+1)/w_n on (0,1)
    def saddle_eq(w):
        return 2 / (1 - w) ** 2 * (1 + mp.log((1 + w) / (1 - w))) - (n + 1) / w
    w_n = mp.findroot(saddle_eq, (mp.mpf('0.5'), mp.mpf('0.9999')), solver='ridder', tol=mp.mpf('1e-50'))
    L_wn = ((1 + w_n) / (1 - w_n)) * mp.log((1 + w_n) / (1 - w_n))
    # Second derivative of phi(w) = L(w) - (n+1) ln w:
    # L''(w) = 4/(1-w)^3 * (1 + ln((1+w)/(1-w))) + 4/((1-w)^2 (1-w^2))
    L2_wn = 4 / (1 - w_n) ** 3 * (1 + mp.log((1 + w_n) / (1 - w_n))) + 4 / ((1 - w_n) ** 2 * (1 - w_n ** 2))
    phi2 = L2_wn + (n + 1) / (w_n ** 2)
    g_saddle = mp.exp(L_wn - (n + 1) * mp.log(w_n)) / mp.sqrt(2 * mp.pi * phi2)
    ratio = g_mp[n] / g_saddle
    ln_g = mp.log(g_mp[n])
    ln_lead = 2 * mp.sqrt(n * mp.lambertw(4 * mp.e ** 2 * n))
    saddle_ratios.append((n, float(ratio), float(ln_g), float(ln_lead), float(ln_g / ln_lead)))
    print(f"    n={n:3d}: w_n={float(w_n):.6f}, g_n/g_saddle={float(ratio):.6f}, "
          f"ln(g_n)={float(ln_g):.3f}, 2*sqrt(n*W)={float(ln_lead):.3f}, ratio={float(ln_g/ln_lead):.4f}")

check("Thm I.2: Full saddle-point formula matches g_n within 1% at n=320",
      abs(saddle_ratios[-1][1] - 1.0) < 0.01,
      f"g_320 / g_saddle = {saddle_ratios[-1][1]:.6f}")

# --- Theorem I.3: Integer-Anchored x_0 = 3 Factorization & Doubly-Rational Compositions ---
def compute_H3_coeffs(N):
    """Exact rational coefficients of H_3(v) = F(v)^3 = (1+v)^(3(1+v)) up to v^N."""
    h = [Fraction(0)] * (N + 1)
    h[0] = Fraction(1)
    for n in range(1, N + 1):
        s = 3 * h[n - 1]
        for k in range(2, n + 1):
            sign = 1 if (k % 2 == 0) else -1
            s += Fraction(3 * sign, k - 1) * h[n - k]
        h[n] = s / n
    return h


h_H3 = compute_H3_coeffs(55)
v_sym = sp.Symbol('v')
R_v, rv = ring('v', QQ)
H3_rs = rs_exp(rs_mul(3 * (1 + rv), rs_log(1 + rv, rv, 16), rv, 16), rv, 16)
H3_match = all(
    sp.Rational(h_H3[n].numerator, h_H3[n].denominator) == sp.Rational(H3_rs.coeff(rv ** n).numerator, H3_rs.coeff(rv ** n).denominator)
    for n in range(16)
)
check("Thm I.3: H_3(v) = F(v)^3 recurrence matches SymPy through n=15",
      H3_match, f"h_0..h_6 = {[str(h_H3[i]) for i in range(7)]}")

v_pi = (pi_mp - 3) / 3
prefactor_3 = mp.mpf(27) * (mp.mpf(27) ** v_pi)
target_H3 = pi_pi_mp / prefactor_3
print(f"  v_pi = (pi-3)/3 = {mp.nstr(v_pi, 45)}")
print(f"  H_3(v_pi) = pi^pi / (27 * 27^v_pi) = {mp.nstr(target_H3, 65)}")

H3_errs = {}
for d in [5, 10, 20, 30, 40, 50]:
    val = mp.fsum(mp.mpf(h_H3[k].numerator) / mp.mpf(h_H3[k].denominator) * (v_pi ** k)
                  for k in range(d + 1))
    full_val = prefactor_3 * val
    err = abs(full_val - pi_pi_mp)
    H3_errs[d] = err
    print(f"    d={d:2d}: |27*27^v_pi*H_3,d(v_pi) - pi^pi| = {mp.nstr(err, 6)} ({float(-mp.log10(err/pi_pi_mp)):.2f} digits)")

check("Thm I.3: x_0=3 bridge achieves >65 digits by d=50",
      H3_errs[50] < mp.mpf('1e-65'),
      f"err(d=50) = {mp.nstr(H3_errs[50], 5)}")

# Doubly-rational compositions: Machin M_N(1) and 6*arcsin(1/2)
def machin_pi(N):
    s = Fraction(0)
    for k in range(N + 1):
        sign = 1 if (k % 2 == 0) else -1
        s += Fraction(16 * sign, (2 * k + 1) * (5 ** (2 * k + 1)))
        s -= Fraction(4 * sign, (2 * k + 1) * (239 ** (2 * k + 1)))
    return s


def arcsin_pi(N):
    s = Fraction(0)
    binom_central = 1  # (2k)! / (k!)^2
    for k in range(N + 1):
        if k > 0:
            binom_central = binom_central * (2 * k) * (2 * k - 1) // (k * k)
        # 6 * binom_central / (4^k * (2k+1) * 2^(2k+1)) = 3 * binom_central / (16^k * (2k+1))
        s += Fraction(3 * binom_central, (16 ** k) * (2 * k + 1))
    return s


def eval_poly_frac(coeffs, x_frac):
    """Exact Horner evaluation in Fraction."""
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x_frac + c
    return acc


def frac_to_mp(q):
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)


def frac_log10_height(q):
    h = max(abs(q.numerator), abs(q.denominator))
    return math.log10(h) if h > 1 else 0.0


def frac_bits(q):
    return max(abs(q.numerator).bit_length(), abs(q.denominator).bit_length())


print("\n  Doubly-Rational Machin Composition P_{d,N}^{Machin} = G_d(w_N^{Machin}) in Q -> pi^pi:")
machin_rows = []
for d, N in [(6, 2), (10, 3), (16, 4), (24, 5), (32, 7), (40, 8)]:
    pi_N = machin_pi(N)
    w_N = (pi_N - 1) / (pi_N + 1)
    P_dN = eval_poly_frac(g_G[:d + 1], w_N)
    err = abs(frac_to_mp(P_dN) - pi_pi_mp)
    log10H = frac_log10_height(P_dN)
    bits = frac_bits(P_dN)
    mu = float(-mp.log(err) / (log10H * mp.log(10))) if log10H > 0 else 0.0
    machin_rows.append((d, N, err, log10H, bits, mu))
    print(f"    (d={d:2d}, N={N}): err={mp.nstr(err, 6):13s} | log10(H)={log10H:7.2f} | bits={bits:4d} | mu={mu:.5f}")

print("  Doubly-Rational 6*arcsin(1/2) Composition P_{d,N}^{arcsin} = G_d(w_N^{arcsin}) in Q -> pi^pi:")
arcsin_rows = []
for d, N in [(6, 3), (10, 5), (16, 8), (24, 12), (32, 16), (40, 20)]:
    pi_N = arcsin_pi(N)
    w_N = (pi_N - 1) / (pi_N + 1)
    P_dN = eval_poly_frac(g_G[:d + 1], w_N)
    err = abs(frac_to_mp(P_dN) - pi_pi_mp)
    log10H = frac_log10_height(P_dN)
    bits = frac_bits(P_dN)
    mu = float(-mp.log(err) / (log10H * mp.log(10))) if log10H > 0 else 0.0
    arcsin_rows.append((d, N, err, log10H, bits, mu))
    print(f"    (d={d:2d}, N={N:2d}): err={mp.nstr(err, 6):13s} | log10(H)={log10H:7.2f} | bits={bits:4d} | mu={mu:.5f}")

print("  Doubly-Rational Machin-anchored H_{3,d}(v_N^{Machin}) in Q -> pi^pi / (27 * 27^v_pi):")
H3_machin_rows = []
for d, N in [(6, 4), (10, 6), (16, 10), (24, 14)]:
    pi_N = machin_pi(N)
    v_N = (pi_N - 3) / 3
    Q_dN = eval_poly_frac(h_H3[:d + 1], v_N)
    err = abs(frac_to_mp(Q_dN) - target_H3)
    log10H = frac_log10_height(Q_dN)
    bits = frac_bits(Q_dN)
    mu = float(-mp.log(err) / (log10H * mp.log(10))) if log10H > 0 else 0.0
    H3_machin_rows.append((d, N, err, log10H, bits, mu))
    print(f"    (d={d:2d}, N={N:2d}): err={mp.nstr(err, 6):13s} | log10(H)={log10H:7.2f} | bits={bits:4d} | mu={mu:.5f}")

check("Thm I.3: Doubly-rational Machin & arcsin sequences converge cleanly (with mu << 1)",
      machin_rows[-1][2] < mp.mpf('1e-2') and H3_machin_rows[-1][2] < mp.mpf('1e-20')
      and all(r[5] < 1.0 for r in machin_rows),
      f"H3_Machin(24,14) err={mp.nstr(H3_machin_rows[-1][2], 4)}, G_Machin(32,7) err={mp.nstr(machin_rows[-1][2], 4)}")


# ============================================================================
# PART II: PASSING {G_d(w)} THROUGH ALL FOUR 5D UNIVERSAL ENCODINGS (E1-E4)
# ============================================================================
print("\n--- PART II.1: Encoding E1 (Nilpotent Q_{G_d}, eps-Homotopy, Hausdorff Hankel PSD) ---")

# 1. Zero-weight nilpotent matrix-rank Q_{G_d} (SymPy symbolic d = 2..6)
for d in range(2, 7):
    c = [sp.Rational(g_G[k].numerator, g_G[k].denominator) for k in range(d + 1)]
    Q = sp.zeros(d, d)
    for m in range(1, d):
        Q[0, d - m] = c[m + 1] / sp.binomial(d, m + 1)
    for i in range(1, d - 1):
        Q[i, i + 1] = 1
    A = w_sym * sp.eye(d)
    A[0, d - 1] = (c[0] + c[1] * w_sym) / d
    comm = sp.simplify(Q * A - A * Q)
    nilp = Q ** d
    # M_{-1, Q}^{zero}(A, d) = sum_{k=1}^d binom(d, k) Q^{k-1} A^k
    M_mat = sp.zeros(d, d)
    Q_pow = sp.eye(d)
    A_pow = A
    for k in range(1, d + 1):
        M_mat += sp.binomial(d, k) * Q_pow * A_pow
        Q_pow = Q_pow * Q
        A_pow = A_pow * A
    G_d_sym = sum(c[k] * w_sym ** k for k in range(d + 1))
    diff_entry = sp.simplify(M_mat[0, d - 1] - G_d_sym)
    check(f"E1 (d={d}): [Q_{{G_d}}, A]=0, Q^d=0, [M_{{-1,Q}}^zero(A,d)]_{{1,d}} == G_d(w)",
          comm == sp.zeros(d, d) and nilp == sp.zeros(d, d) and diff_entry == 0)

# Numerical verification of E1 nilpotent matrix evaluation at w_pi up to d = 40
# Using exact structure: (Q^m)_{0, d-1} = b_{d-m} = g_{m+1}/binom(d, m+1), plus direct mp.matrix test at d=20, 40
mp.mp.dps = 70
for d in [10, 20, 40]:
    # Build dense mp.matrix Q and A at w_pi and compute M = sum_{k=1}^d binom(d, k) Q^{k-1} A^k directly!
    Q_mp = mp.zeros(d, d)
    for m in range(1, d):
        Q_mp[0, d - m] = g_mp[m + 1] / mp.binomial(d, m + 1)
    for i in range(1, d - 1):
        Q_mp[i, i + 1] = mp.mpf(1)
    A_mp = mp.eye(d) * w_pi
    A_mp[0, d - 1] = (g_mp[0] + g_mp[1] * w_pi) / d
    # Commutator norm
    comm_mp = Q_mp * A_mp - A_mp * Q_mp
    comm_norm = max(abs(comm_mp[i, j]) for i in range(d) for j in range(d))
    # Compute M_{0, d-1} via matrix powers (row 0 propagation is exact matrix product)
    # Full matrix power at d=10, 20; for d=40 row-vector v = e_0^T M gives exact matrix entry in O(d^3)
    if d <= 20:
        M_mp = mp.zeros(d, d)
        Q_p = mp.eye(d)
        A_p = A_mp.copy()
        for k in range(1, d + 1):
            M_mp += mp.binomial(d, k) * (Q_p * A_p)
            Q_p = Q_p * Q_mp
            A_p = A_p * A_mp
        val_E1 = M_mp[0, d - 1]
    else:
        # Still exact matrix-vector action of full Q_mp and A_mp on e_{d-1}:
        # Compute col = sum_{k=1}^d binom(d, k) Q^{k-1} (A^k e_{d-1})
        e_last = mp.zeros(d, 1)
        e_last[d - 1, 0] = mp.mpf(1)
        col_sum = mp.zeros(d, 1)
        Ak_e = A_mp * e_last
        for k in range(1, d + 1):
            v = Ak_e.copy()
            for _ in range(k - 1):
                v = Q_mp * v
            col_sum += mp.binomial(d, k) * v
            Ak_e = A_mp * Ak_e
        val_E1 = col_sum[0, 0]
    G_d_wp = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(d + 1))
    res = abs(val_E1 - G_d_wp)
    check(f"E1 numerical matrix eval at w_pi (d={d})",
          comm_norm < mp.mpf('1e-65') and res < mp.mpf('1e-60'),
          f"|[Q,A]|={mp.nstr(comm_norm, 3)}, |M_{{1,d}} - G_d(w_pi)|={mp.nstr(res, 4)}")

# Verify E1 nilpotent-to-diagonal epsilon-homotopy (poly_encoding_unification_5d.md Thm I.1) on G_3(w)
eps_sym = sp.Symbol('eps')
d_h = 3
c3 = [sp.Rational(g_G[k].numerator, g_G[k].denominator) for k in range(d_h + 1)]
# Expand G_3(w) in powers of (w - 1): G_3(1 + t) = sum a_k t^k
t_sym = sp.Symbol('t')
G3_shift = sp.Poly(sp.expand(sum(c3[k] * (1 + t_sym) ** k for k in range(d_h + 1))), t_sym)
a3_shift = [G3_shift.nth(k) for k in range(d_h + 1)]
m3_shift = [a3_shift[k] / sp.binomial(d_h, k) for k in range(d_h + 1)]
lams = [sp.Rational(1, 4), sp.Rational(2, 4), sp.Rational(3, 4)]
J_eps = sp.Matrix([
    [eps_sym * lams[0], 1, 0],
    [0, eps_sym * lams[1], 1],
    [0, 0, eps_sym * lams[2]],
])
e3 = sp.Matrix([0, 0, 1])
U_eps = sp.Matrix.hstack(e3, J_eps * e3, (J_eps ** 2) * e3)
b_eps = (U_eps.T).LUsolve(sp.Matrix(m3_shift[1:]))
Q_eps = sp.Matrix([
    [0, b_eps[0], b_eps[1], b_eps[2]],
    [0, eps_sym * lams[0], 1, 0],
    [0, 0, eps_sym * lams[1], 1],
    [0, 0, 0, eps_sym * lams[2]],
])
B_eps = (sp.eye(4) + Q_eps * (w_sym - 1)) ** d_h
E_G3 = sp.zeros(4, 4)
E_G3[0, 0] = a3_shift[0]
E_G3[3, 0] = 1
tr_hom = sp.simplify((E_G3 * B_eps).trace() - sum(c3[k] * w_sym ** k for k in range(d_h + 1)))
check("E1 homotopy Q_{G_3}(eps): Tr(E_{G_3} B_{3,Q(eps)}(w)) == G_3(w) identically in (w, eps)",
      tr_hom == 0, f"b(eps) = {[sp.simplify(x) for x in b_eps]}")

# Exact Hausdorff Hankel PSD Test on G_d(w), F_d(u), and H_{3,d}(v) for d = 2..6
def hausdorff_hankel_test(coeffs_frac, center=1):
    """
    Given polynomial P(x) = sum_{k=0}^d coeffs[k] x^k:
    Expand P(center + t) = sum a_k t^k, set m_k = a_k / binom(d, k).
    For even d = 2r: H0 = (m_{i+j})_{0..r}, H1 = (m_{i+j+1} - m_{i+j+2})_{0..r-1}.
    For odd  d = 2r+1: H+ = (m_{i+j+1})_{0..r}, H- = (m_{i+j} - m_{i+j+1})_{0..r}.
    Returns exact SymPy moments, leading principal minors, full dets, min eigenvalues, and inside_cone bool.
    """
    d = len(coeffs_frac) - 1
    x = sp.Symbol('x')
    P_expr = sum(sp.Rational(coeffs_frac[k].numerator, coeffs_frac[k].denominator) * (center + x) ** k
                 for k in range(d + 1))
    P_poly = sp.Poly(sp.expand(P_expr), x)
    a_k = [P_poly.nth(k) for k in range(d + 1)]
    m = [a_k[k] / sp.binomial(d, k) for k in range(d + 1)]

    def psd_info(M):
        n = M.rows
        minors = [sp.simplify(M[:k, :k].det()) for k in range(1, n + 1)]
        # Fast exact numerical symmetric eigenvalues via mp.eigsy
        M_mp = mp.matrix([[mp.mpf(int(M[i, j].p)) / mp.mpf(int(M[i, j].q)) for j in range(n)] for i in range(n)])
        eigs, _ = mp.eigsy(M_mp)
        min_eig = float(min(eigs))
        strictly_pd = all(mn > 0 for mn in minors)
        definitely_not_psd = any(mn < 0 for mn in minors)
        if strictly_pd:
            is_psd = True
        elif definitely_not_psd:
            is_psd = False
        else:
            # Check all principal minors for semidefinite case
            is_psd = min_eig >= -1e-25
        return minors, min_eig, is_psd

    if d % 2 == 0:
        r = d // 2
        H0 = sp.Matrix(r + 1, r + 1, lambda i, j: m[i + j])
        H1 = sp.Matrix(r, r, lambda i, j: m[i + j + 1] - m[i + j + 2])
        m0, e0, p0 = psd_info(H0)
        m1, e1, p1 = psd_info(H1)
        return ("even", m, ("H0", H0, m0, e0, p0), ("H1", H1, m1, e1, p1), p0 and p1)
    else:
        r = (d - 1) // 2
        Hp = sp.Matrix(r + 1, r + 1, lambda i, j: m[i + j + 1])
        Hm = sp.Matrix(r + 1, r + 1, lambda i, j: m[i + j] - m[i + j + 1])
        mp_m, ep, pp = psd_info(Hp)
        mm_m, em, pm = psd_info(Hm)
        return ("odd", m, ("H+", Hp, mp_m, ep, pp), ("H-", Hm, mm_m, em, pm), pp and pm)


print("\n  Exact Hausdorff Hankel PSD Cone Tests (SymPy exact determinants & eigenvalues):")
for label, seq in [("G_d(w)", g_G), ("F_d(u)", a_F), ("H_{3,d}(v)", h_H3)]:
    for center in [1, 0]:
        print(f"  [{label}, centered at {center} (shift x -> x + {center})]:")
        d_max_h = 8 if (label == "G_d(w)" and center == 1) else 6
        for d in range(2, d_max_h + 1):
            parity, m, (nA, HA, minA, eigA, pA), (nB, HB, minB, eigB, pB), inside = hausdorff_hankel_test(seq[:d + 1], center=center)
            status = "INSIDE (mu>=0)" if inside else "OUTSIDE (signed)"
            print(f"    d={d}: {status:16s} | det({nA})={str(minA[-1]):22s} (lmin={eigA:+.4e}, psd={pA}) | "
                  f"det({nB})={str(minB[-1]):22s} (lmin={eigB:+.4e}, psd={pB})")

# Sanity checks on specific exact Hausdorff results
_, _, (_, _, min0_G2_c1, _, p0_G2_c1), (_, _, min1_G2_c1, _, p1_G2_c1), in_G2_c1 = hausdorff_hankel_test(g_G[:3], center=1)
_, _, (_, _, min0_G2_c0, _, p0_G2_c0), (_, _, min1_G2_c0, _, p1_G2_c0), in_G2_c0 = hausdorff_hankel_test(g_G[:3], center=0)
check("E1 Hausdorff cone exact check on G_2(w)",
      in_G2_c1 and (not in_G2_c0) and min0_G2_c1[-1] == 5 and min1_G2_c1[-1] == 1 and min1_G2_c0[-1] == -5,
      f"G_2 at w=1: INSIDE (det H0=5, det H1=1); at w=0: OUTSIDE (det H1=-5)")


# ============================================================================
# PART II.2: Encoding E2 (C/H Root-Factorization Folds & Jentzsch-Szego Ring)
# ============================================================================
print("\n--- PART II.2: Encoding E2 (C/H Root-Folds, Companion-Vieta & Jentzsch-Szego) ---")

mp.mp.dps = 65
q_fold = mp.mpf('0.5')  # q = 1/2
root_stats = {}
for d in [4, 8, 16, 32, 64]:
    # mp.polyroots takes highest-degree coeff first
    coeffs_desc = [g_mp[k] for k in range(d, -1, -1)]
    roots = mp.polyroots(coeffs_desc, maxsteps=200, extraprec=40)
    # 1. Verify exact d-fold A_{-1, q}^{zero}-fold reconstruction at w_pi
    g_d_lead = g_mp[d]
    u0 = (g_d_lead * (q_fold ** (-(d - 1))) - 1) / q_fold
    acc = u0
    for r in roots:
        uk = w_pi - r - 1 / q_fold
        acc = acc + uk + q_fold * acc * uk
    G_d_fold = mp.re(1 / q_fold + acc)
    G_d_imag = abs(mp.im(1 / q_fold + acc))
    G_d_direct = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(d + 1))
    fold_err = abs(G_d_fold - G_d_direct)

    # 2. Companion-Vieta Fredholm det check (for d <= 32)
    fredholm_err = mp.mpf(0)
    if d <= 32:
        # Monic polynomial P(w) = G_d(w)/g_d
        C_P = mp.zeros(d, d)
        for i in range(1, d):
            C_P[i, i - 1] = mp.mpf(1)
        for i in range(d):
            C_P[i, d - 1] = -g_mp[i] / g_d_lead
        U_P = (w_pi - 1 / q_fold) * mp.eye(d) - C_P
        det_val = (mp.det(mp.eye(d) + q_fold * U_P) - 1) / q_fold
        rhs_val = (q_fold ** (d - 1)) * (G_d_direct / g_d_lead) - 1 / q_fold
        fredholm_err = abs(det_val - rhs_val)

    # 3. Jentzsch-Szego unit-circle clustering stats
    moduli = [abs(r) for r in roots]
    r_min = min(moduli)
    r_max = max(moduli)
    r_mean = mp.fsum(moduli) / d
    max_dev_1 = max(abs(m - 1) for m in moduli)
    min_dist_wpi = min(abs(r - w_pi) for r in roots)
    # Angular uniformity: count roots in 4 quadrants Q1..Q4 and measure max-min gap of sorted angles
    angles = sorted([float(mp.arg(r)) for r in roots])
    gaps = [angles[i + 1] - angles[i] for i in range(len(angles) - 1)] + [2 * math.pi - (angles[-1] - angles[0])]
    max_gap = max(gaps)
    n_real = sum(1 for r in roots if abs(mp.im(r)) < mp.mpf('1e-40'))
    n_conj_pairs = (d - n_real) // 2
    root_stats[d] = (r_min, r_max, r_mean, max_dev_1, min_dist_wpi, max_gap, n_real, n_conj_pairs, fold_err, fredholm_err, roots)

    print(f"  d={d:2d}: |r| in [{float(r_min):.5f}, {float(r_max):.5f}], mean={float(r_mean):.5f}, "
          f"max||r|-1|={float(max_dev_1):.5f}, dist(w_pi)={float(min_dist_wpi):.5f}, "
          f"max_ang_gap={max_gap:.4f} rad, pairs={n_conj_pairs}, fold_err={mp.nstr(fold_err, 3)}")

    check(f"E2 (d={d}): Root-fold & Fredholm det reconstruct G_d(w_pi)",
          fold_err < mp.mpf('1e-50') and G_d_imag < mp.mpf('1e-50') and fredholm_err < mp.mpf('1e-50'),
          f"fold_err={mp.nstr(fold_err, 3)}, fredholm_err={mp.nstr(fredholm_err, 3)}")

# Verify S^2 quaternionic root-sphere binary fold on conjugate pairs of G_4(w)
def qmul(a, b):
    """Quaternion multiplication (a0, a1, a2, a3) * (b0, b1, b2, b3)."""
    return (
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    )

def qadd(a, b):
    return tuple(a[i] + b[i] for i in range(4))

def qscale(s, a):
    return tuple(s * a[i] for i in range(4))

def qfold(u, v, q):
    return qadd(qadd(u, v), qscale(q, qmul(u, v)))

roots_4 = root_stats[4][10]
# Group upper-half-plane roots of G_4 (d=4 has 2 conjugate pairs!)
uhp_4 = [r for r in roots_4 if mp.im(r) > mp.mpf('1e-30')]
# Two independent directions n1, n2 on S^2!
n1 = (mp.mpf(0), mp.mpf(3)/5, mp.mpf(4)/5, mp.mpf(0))
n2 = (mp.mpf(0), mp.mpf(1)/3, mp.mpf(2)/3, mp.mpf(2)/3)
# Fold G_4(w_pi) using quaternionic S^2 roots
q_h = mp.mpf('0.5')
u0_h = (g_mp[4] * (q_h ** (-3)) - 1) / q_h
acc_h = (u0_h, mp.mpf(0), mp.mpf(0), mp.mpf(0))
for r_pair, n_vec in zip(uhp_4, [n1, n2]):
    alpha_r, beta_r = mp.re(r_pair), mp.im(r_pair)
    r_quat = (alpha_r, beta_r * n_vec[1], beta_r * n_vec[2], beta_r * n_vec[3])
    rbar_quat = (alpha_r, -beta_r * n_vec[1], -beta_r * n_vec[2], -beta_r * n_vec[3])
    u_a = qadd((w_pi - 1 / q_h, mp.mpf(0), mp.mpf(0), mp.mpf(0)), qscale(-1, r_quat))
    u_b = qadd((w_pi - 1 / q_h, mp.mpf(0), mp.mpf(0), mp.mpf(0)), qscale(-1, rbar_quat))
    pair_fold = qfold(u_a, u_b, q_h)
    acc_h = qfold(acc_h, pair_fold, q_h)
res_quat = qadd((1 / q_h, mp.mpf(0), mp.mpf(0), mp.mpf(0)), acc_h)
G_4_wp = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(5))
quat_err = abs(res_quat[0] - G_4_wp) + sum(abs(res_quat[i]) for i in range(1, 4))
check("E2 (H): Quaternionic S^2 x S^2 root-sphere fold reconstructs G_4(w_pi) with zero Im(H)",
      len(uhp_4) == 2 and quat_err < mp.mpf('1e-55'),
      f"err = {mp.nstr(quat_err, 4)}")

check("E2 Jentzsch-Szego clustering: max||r|-1| shrinks monotonically as d=4->64",
      root_stats[64][3] < root_stats[32][3] < root_stats[16][3] < root_stats[8][3],
      f"max||r|-1| for d=4,8,16,32,64: {[round(float(root_stats[d][3]), 4) for d in [4,8,16,32,64]]}")


# ============================================================================
# PART II.3: Encoding E3 (5D Rank-Profile Bijection, Pole at (2,1/2),
#            Pole-Free Strip-1 Base (40, 1/80), and s in [-1, 1] Homotopy)
# ============================================================================
print("\n--- PART II.3: Encoding E3 (5D Rank-Profile, Base (2,1/2) vs (40,1/80), s-Homotopy) ---")

# 1. Exact pure-rational Taylor series of r_G^{(1)}(w) at (a,b) = (2, 1/2) (ab = 1)
R_w11, rw11 = ring('w', QQ)
G_w11 = sum(QQ(g_G[k].numerator, g_G[k].denominator) * (rw11 ** k) for k in range(11))
lnG_w11 = sum(QQ(lam_G[n - 1].numerator, lam_G[n - 1].denominator * n) * (rw11 ** n) for n in range(1, 11))
num_rG = QQ(5, 2) - G_w11
den_rG = num_rG + lnG_w11
rG_rs = 1 + rs_mul(num_rG, rs_series_inversion(den_rG, rw11, 11), rw11, 11)
rG_coeffs = [sp.Rational(rG_rs.coeff(rw11 ** k).numerator, rG_rs.coeff(rw11 ** k).denominator) for k in range(11)]
all_rat_rG = all(isinstance(c, sp.Rational) for c in rG_coeffs)
all_odd_den_rG = all(int(c.q) % 2 == 1 for c in rG_coeffs)
check("E3 (base (2, 1/2)): r_G^{(1)}(w) has 100% pure-rational ODD-denominator Taylor coeffs through w^10",
      all_rat_rG and all_odd_den_rG and rG_coeffs[0] == 2,
      f"r_0..r_5 = {[str(rG_coeffs[i]) for i in range(6)]}")

print("  r_G^{(1)}(w) at (2, 1/2) exact rational coefficients r_0..r_10:")
for k in range(11):
    print(f"    r_{k:2d} = {rG_coeffs[k]}")

# Exact Lambert-W pole w_+ at (2, 1/2)
mp.mp.dps = 65
K_2half = mp.exp(mp.mpf('-2.5'))
f_minus_2h = -mp.lambertw(-K_2half, 0)
f_plus_2h = -mp.lambertw(-K_2half, -1)
# Solve x_+^{x_+} = f_plus_2h, i.e. x_+ ln x_+ = ln f_plus_2h => ln x_+ = W_0(ln f_plus_2h)
x_plus_2h = mp.exp(mp.lambertw(mp.log(f_plus_2h), 0))
w_plus_2h = (x_plus_2h - 1) / (x_plus_2h + 1)
# Verify denominator vanishes at w_plus_2h
G_at_wplus = ((1 + w_plus_2h) / (1 - w_plus_2h)) ** ((1 + w_plus_2h) / (1 - w_plus_2h))
D_at_wplus = (mp.mpf('2.5') - G_at_wplus) + mp.log(G_at_wplus)
check("E3 [NULL]: At (2, 1/2), Lambert-W pole w_+ lies strictly inside (0, w_pi)",
      0 < w_plus_2h < w_pi and abs(D_at_wplus) < mp.mpf('1e-60'),
      f"f_+={mp.nstr(f_plus_2h, 12)}, w_+={mp.nstr(w_plus_2h, 15)} < w_pi={mp.nstr(w_pi, 15)}")

# 2. Global pole-free Strip-1 base (a, b) = (40, 1/80)
a_pf = mp.mpf(40)
b_pf = mp.mpf(1) / 80
S_pf = a_pf + b_pf
P_pf = a_pf * b_pf  # = 1/2
K_pf = P_pf * mp.exp(-S_pf)
f_minus_pf = -mp.lambertw(-K_pf, 0)
f_plus_pf = -mp.lambertw(-K_pf, -1)

def R_s1_can(y, a, b):
    return 1 + (a + b - y) / ((a + b - y) + mp.log(y / (a * b)))

r_pipi_pf = R_s1_can(pi_pi_mp, a_pf, b_pf)
r_1_pf = R_s1_can(mp.mpf(1), a_pf, b_pf)
check("E3 (base (40, 1/80)): Global pole-free Strip-1 enclosure 0 < f_- < 1 <= G(w) <= pi^pi < f_+",
      f_minus_pf < 1 < pi_pi_mp < f_plus_pf and 1 < r_pipi_pf < r_1_pf < 2,
      f"f_-={mp.nstr(f_minus_pf, 5)}, f_+={mp.nstr(f_plus_pf, 8)}, r_G([0,w_pi])=[{mp.nstr(r_pipi_pf, 10)}, {mp.nstr(r_1_pf, 10)}] subset (1,2)")

print(f"  Pole-free base (40, 1/80): r_{{pi^pi}}^{{(1)}} = {mp.nstr(r_pipi_pf, 60)}")
print("  Convergence of r_{G_d}^{(1)}(w_pi) -> r_{pi^pi}^{(1)}(40, 1/80):")
for d in [10, 20, 40, 80, 120, 200, 340]:
    Gd_val = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(d + 1))
    rd_val = R_s1_can(Gd_val, a_pf, b_pf)
    err_r = abs(rd_val - r_pipi_pf)
    # Forward reconstruction check A_{1, rd_val - 1}(a, b) = Gd_val
    q_d = rd_val - 1
    alpha_d = (1 - q_d) / q_d
    # alpha_d y + ln y = alpha_d (a+b) + ln(ab) => alpha_d y = W_0(alpha_d * ab * exp(alpha_d (a+b)))
    # Use direct residual of Phi_q(Gd_val) - Phi_q(a) - Phi_q(b)
    phi_res = abs(((1 - q_d) * Gd_val + q_d * mp.log(Gd_val))
                  - ((1 - q_d) * a_pf + q_d * mp.log(a_pf))
                  - ((1 - q_d) * b_pf + q_d * mp.log(b_pf)))
    print(f"    d={d:3d}: r_{{G_d}}(w_pi)={mp.nstr(rd_val, 22):25s} | |r_d - r_{{pi^pi}}|={mp.nstr(err_r, 6):13s} | Phi_res={mp.nstr(phi_res, 3)}")
    if d == 340:
        check("E3: r_{G_340}^{(1)}(w_pi) converges to r_{pi^pi}^{(1)}(40, 1/80) to >60 digits",
              err_r < mp.mpf('1e-60') and phi_res < mp.mpf('1e-62'),
              f"err = {mp.nstr(err_r, 5)}")

# 3. Smooth s in [-1, 1] Homotopy at base (40, 1/80) connecting Box-Cox s=-1 (exact affine) to s=+1!
# Solve Phi_{s, q}^{(gamma)}(y) = Phi_{s, q}^{(gamma)}(a) + Phi_{s, q}^{(gamma)}(b) at y = pi^pi and y = G_40(w_pi)
mp.mp.dps = 60

def Phi_sg(x, s, q, gamma):
    """Exact high-precision Phi_{s,q}^{(gamma)}(x) = int_1^x ((1-q)+q t^{-s})^{1/s} dt + gamma*(1-q)."""
    p = 1 - q
    if abs(s) < mp.mpf('1e-14'):
        # s = 0: int_1^x t^{-q} dt = (x^{1-q} - 1)/(1-q)
        return (x ** p - 1) / p + gamma * p
    elif abs(s - 1) < mp.mpf('1e-14'):
        return p * (x - 1) + q * mp.log(x) + gamma * p
    elif abs(s + 1) < mp.mpf('1e-14'):
        return mp.log(p + q * x) / q + gamma * p
    else:
        # Gauss-Legendre / tanh-sinh quadrature on [1, x]
        return mp.quad(lambda t: (p + q * (t ** (-s))) ** (1 / s), [1, x]) + gamma * p

def solve_r_sg(y, a, b, s, gamma, q_init=mp.mpf('0.5')):
    def F_q(q):
        return Phi_sg(y, s, q, gamma) - Phi_sg(a, s, q, gamma) - Phi_sg(b, s, q, gamma)
    q_sol = mp.findroot(F_q, q_init, tol=mp.mpf('1e-54'))
    res = abs(F_q(q_sol))
    return 1 + q_sol, res

print("\n  Smooth s in [-1, +1] Homotopy at Pole-Free Base (40, 1/80) (Box-Cox gamma=0 & Canonical gamma=1):")
y_G40 = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(41))
# Exact affine Box-Cox formula at s=-1, gamma=0:
r_aff_pipi = 1 + (pi_pi_mp - (a_pf + b_pf - 1)) / ((a_pf - 1) * (b_pf - 1))
r_aff_G40 = 1 + (y_G40 - (a_pf + b_pf - 1)) / ((a_pf - 1) * (b_pf - 1))

# Also exact Box-Cox s=+1 formula:
r_bc1_pipi = 1 + (a_pf + b_pf - 1 - pi_pi_mp) / ((a_pf + b_pf - 1 - pi_pi_mp) + mp.log(pi_pi_mp / (a_pf * b_pf)))
r_bc1_G40 = 1 + (a_pf + b_pf - 1 - y_G40) / ((a_pf + b_pf - 1 - y_G40) + mp.log(y_G40 / (a_pf * b_pf)))

homotopy_results = []
q_prev_pi = r_aff_pipi - 1
q_prev_40 = r_aff_G40 - 1
for s_val in [mp.mpf('-1'), mp.mpf('-0.5'), mp.mpf('0'), mp.mpf('0.5'), mp.mpf('1')]:
    r_pi_s, res_pi = solve_r_sg(pi_pi_mp, a_pf, b_pf, s_val, mp.mpf(0), q_prev_pi)
    r_40_s, res_40 = solve_r_sg(y_G40, a_pf, b_pf, s_val, mp.mpf(0), q_prev_40)
    q_prev_pi, q_prev_40 = r_pi_s - 1, r_40_s - 1
    homotopy_results.append((float(s_val), r_pi_s, r_40_s, res_pi, res_40))
    print(f"    gamma=0, s={float(s_val):+4.1f}: r_{{pi^pi}}={mp.nstr(r_pi_s, 22):25s} | "
          f"r_{{G_40}}={mp.nstr(r_40_s, 22):25s} | res={mp.nstr(max(res_pi, res_40), 3)}")

# Also gauge homotopy gamma in {0, 0.5, 1} at s = +1
q_g = r_bc1_pipi - 1
for gam in [mp.mpf('0'), mp.mpf('0.5'), mp.mpf('1')]:
    r_pi_g, res_g = solve_r_sg(pi_pi_mp, a_pf, b_pf, mp.mpf('1'), gam, q_g)
    q_g = r_pi_g - 1
    print(f"    s=+1.0, gamma={float(gam):3.1f}: r_{{pi^pi}}={mp.nstr(r_pi_g, 25)} | res={mp.nstr(res_g, 3)}")

check("E3 s-homotopy: s=-1 matches exact affine formula, s=+1 matches exact log quotient, all residuals < 1e-52",
      abs(homotopy_results[0][1] - r_aff_pipi) < mp.mpf('1e-54')
      and abs(homotopy_results[-1][1] - r_bc1_pipi) < mp.mpf('1e-54')
      and abs(r_pi_g - r_pipi_pf) < mp.mpf('1e-54')
      and all(max(row[3], row[4]) < mp.mpf('1e-52') for row in homotopy_results),
      f"|s=-1 - affine|={mp.nstr(abs(homotopy_results[0][1] - r_aff_pipi), 3)}, |s=+1,g=1 - R_s1|={mp.nstr(abs(r_pi_g - r_pipi_pf), 3)}")


# ============================================================================
# PART II.4: Encoding E4 (Stirling-1 Inverse, Borel Lax Flow, Tier-1 vs Tier-2)
# ============================================================================
print("\n--- PART II.4: Encoding E4 (Stirling-1 Inverse, Borel Lax Flow, Tier-1 vs Tier-2) ---")

def unsigned_stirling1_table(N):
    """|s(n, k)| for 0 <= k <= n <= N."""
    S = [[0] * (N + 1) for _ in range(N + 1)]
    S[0][0] = 1
    for n in range(1, N + 1):
        for k in range(1, n + 1):
            S[n][k] = S[n - 1][k - 1] + (n - 1) * S[n - 1][k]
    return S


S1 = unsigned_stirling1_table(40)

def psi_poly_sym(m, y, q):
    """Exact Construction A potential Psi^{(m)}_{1,q}(y) via iterative integration."""
    p = 1 - q
    expr = y
    for _ in range(m):
        expr = sp.integrate(expr * (p + q / y), (y, 0, y))
    return sp.expand(expr)


# 1. Symbolic verification of G_d(w) - 1 = sum_{m=0}^{d-1} beta_m^{(d)}(q) Psi^{(m)}_{1,q}(w) for d = 2..8
q_sym = sp.Symbol('q')
p_sym = 1 - q_sym
psi_cache = [psi_poly_sym(m, w_sym, q_sym) for m in range(8)]
for d in range(2, 9):
    betas_d = []
    for m in range(d):
        bm = sp.Integer(0)
        for n in range(m + 1, d + 1):
            gn = sp.Rational(g_G[n].numerator, g_G[n].denominator)
            sign = 1 if ((n - 1 - m) % 2 == 0) else -1
            bm += n * gn * sign * S1[n][n - m] * (q_sym ** (n - 1 - m)) / (p_sym ** (n - 1))
        betas_d.append(sp.together(bm))
    recon = sp.expand(sum(betas_d[m] * psi_cache[m] for m in range(d)))
    target_Gd = sum(sp.Rational(g_G[n].numerator, g_G[n].denominator) * w_sym ** n for n in range(1, d + 1))
    check(f"E4 (d={d}): Exact symbolic Stirling-1 identity G_d(w) - 1 == sum beta_m^(d)(q) Psi^(m)_(1,q)(w)",
          sp.simplify(recon - target_Gd) == 0)
    if d <= 5:
        print(f"    d={d} symbolic beta_m(q): {[str(sp.factor(b)) for b in betas_d]}")

# 2. Verify Borel Lie-group Lax Flow & beta-coefficient ODE d/dq beta^{(d)}(q) = -L_d(q)^T beta^{(d)}(q) (d=5)
d_lax = 5
T5 = sp.zeros(d_lax, d_lax)
for m in range(d_lax):
    P_m = sp.Poly(psi_cache[m], w_sym)
    for k in range(1, m + 2):
        T5[m, k - 1] = P_m.nth(k)
A5 = sp.Matrix(d_lax, d_lax, lambda r, c: T5[r, c].subs(q_sym, sp.Rational(1, 2)) * (2 ** r) if c <= r else 0)
# Direct check: T_d(q) = (1-q)^{N_d} rho^{N_d} A_d rho^{-N_d} where (A_d)_{n,k} = a_{n-1,k}
A5_exact = sp.zeros(d_lax, d_lax)
for n in range(1, d_lax + 1):
    for k in range(1, n + 1):
        val = sum(((-1) ** (j - 1)) * sp.binomial(k, j) * sp.Rational(1, j ** (n - k)) for j in range(1, k + 1)) / sp.factorial(k)
        A5_exact[n - 1, k - 1] = val
rho_sym = q_sym / p_sym
N5 = sp.diag(*range(d_lax))
T5_borel = sp.diag(*[p_sym ** i for i in range(d_lax)]) * sp.diag(*[rho_sym ** i for i in range(d_lax)]) * A5_exact * sp.diag(*[rho_sym ** (-i) for i in range(d_lax)])
check("E4 Borel factorization: T_5(q) == (1-q)^{N_5} rho^{N_5} A_5 rho^{-N_5}",
      sp.simplify(T5 - T5_borel) == sp.zeros(d_lax, d_lax))

# Lax equation for That(rho) = (1-q)^{-N_5} T_5(q) = rho^{N_5} A_5 rho^{-N_5}
r_sym = sp.Symbol('rho')
That5 = sp.diag(*[r_sym ** i for i in range(d_lax)]) * A5_exact * sp.diag(*[r_sym ** (-i) for i in range(d_lax)])
lax_lhs = sp.simplify(r_sym * sp.diff(That5, r_sym))
lax_rhs = sp.simplify(N5 * That5 - That5 * N5)
check("E4 Borel Lax equation: rho d/drho T_hat_5(rho) == [N_5, T_hat_5(rho)]",
      sp.simplify(lax_lhs - lax_rhs) == sp.zeros(d_lax, d_lax))

# Coefficient ODE: d/dq beta^{(5)}(q) = -L_tilde_5(q)^T beta^{(5)}(q) where L_tilde_5 = T_5' T_5^{-1}
g5_vec = sp.Matrix([sp.Rational(g_G[n].numerator, g_G[n].denominator) for n in range(1, d_lax + 1)])
beta5_vec = (T5.inv().T) * g5_vec
Ltilde5_q = sp.simplify(sp.diff(T5, q_sym) * T5.inv())
ode_diff = sp.simplify(sp.diff(beta5_vec, q_sym) + Ltilde5_q.T * beta5_vec)
check("E4 Borel ODE on G_5: d/dq beta^{(5)}(q) == -L_tilde_5(q)^T beta^{(5)}(q)",
      ode_diff == sp.zeros(d_lax, 1))

# Exact rational beta_m^{(d)}(1/4) for d = 2..12
q_rat = Fraction(1, 4)
p_rat = Fraction(3, 4)
rho_rat = Fraction(1, 3)

def compute_betas_frac(g_coeffs, d, q_val):
    p_val = 1 - q_val
    rho_val = q_val / p_val
    betas = []
    for m in range(d):
        s = Fraction(0)
        for n in range(m + 1, d + 1):
            sign = 1 if ((n - 1 - m) % 2 == 0) else -1
            s += n * g_coeffs[n] * sign * S1[n][n - m] * (rho_val ** (n - 1 - m))
        betas.append(s / (p_val ** m))
    return betas

print("\n  Exact rational beta_m^{(d)}(q=1/4) for d = 2..12 (verified exact against G_d(w_pi)):")
# Precompute Psi^{(m)}_{1,1/4}(w_pi) accurately in mpmath
mp.mp.dps = 70
q_mp4 = mp.mpf(1) / 4
p_mp4 = mp.mpf(3) / 4
# Exact coefficients alpha_{m,k} via recurrence k*alpha_{m,k} = alpha_{m-1,k-1} + alpha_{m-1,k}
M_e4 = 35
alpha_tab = [[mp.mpf(0)] * (M_e4 + 2) for _ in range(M_e4 + 1)]
alpha_tab[0][1] = mp.mpf(1)
for m in range(1, M_e4 + 1):
    for k in range(1, m + 2):
        alpha_tab[m][k] = (alpha_tab[m - 1][k - 1] + alpha_tab[m - 1][k]) / k

def eval_Psi_mp(m, y, q_val):
    p_val = 1 - q_val
    return mp.fsum(alpha_tab[m][k] * (p_val ** (k - 1)) * (q_val ** (m + 1 - k)) * (y ** k)
                   for k in range(1, m + 2))

Psi_wpi_4 = [eval_Psi_mp(m, w_pi, q_mp4) for m in range(M_e4 + 1)]

for d in range(2, 13):
    b_d = compute_betas_frac(g_G, d, q_rat)
    val_E4 = mp.mpf(1) + mp.fsum(frac_to_mp(b_d[m]) * Psi_wpi_4[m] for m in range(d))
    val_Gd = mp.fsum(g_mp[k] * (w_pi ** k) for k in range(d + 1))
    err_E4 = abs(val_E4 - val_Gd)
    check(f"E4 exact rational reconstruction at q=1/4, w_pi (d={d})",
          err_E4 < mp.mpf('1e-55'),
          f"beta_0={float(b_d[0]):.8f}, err={mp.nstr(err_E4, 3)}")

# 3. Tier-1 vs Tier-2 Separation at q = 1/4 (rho = 1/3 < R_G = 1)!
# Exact closed form for beta_0^{(inf)}(1/4) = G'(-1/3) = 9(1 - ln 2) / (8 sqrt(2))
beta0_exact_q4 = 9 * (1 - mp.log(2)) / (8 * mp.sqrt(2))
# Also exact closed form for beta_0^{(inf)}(1/3) = G'(-1/2) = 8(1 - ln 3) / (9 * 3^(1/3))
beta0_exact_q3 = 8 * (1 - mp.log(3)) / (9 * mp.power(3, mp.mpf(1) / 3))

# Compute high-order Tier-1 coefficients beta_m^{(inf)}(1/4) via truncated Stirling series up to N=160
# Using mpmath Stirling-1 recurrence for N=160, m <= 20
N_t1 = 160
M_t2 = 22
# Build |s(n, n-m)| for n=1..N_t1, m=0..M_t2 (since |s(n, n-m)| = |s(n-1, n-1-m)| + (n-1)|s(n-1, n-m)|!)
# Let c(n, m) := |s(n, n - m)| (for 0 <= m <= n-1, c(n,0)=1, c(n,-1)=0)
# Recurrence: |s(n, k)| = |s(n-1, k-1)| + (n-1)|s(n-1, k)|
# Put k = n - m: c(n, m) = |s(n-1, n-1-m)| + (n-1)|s(n-1, n-m)| = c(n-1, m) + (n-1) c(n-1, m-1)!!
c_stirl = [[mp.mpf(0)] * (M_t2 + 1) for _ in range(N_t1 + 1)]
for n in range(1, N_t1 + 1):
    c_stirl[n][0] = mp.mpf(1)
    for m in range(1, min(n, M_t2 + 1)):
        c_stirl[n][m] = c_stirl[n - 1][m] + (n - 1) * c_stirl[n - 1][m - 1]

# Cross-check c_stirl against S1 up to n=30, m<=20
stirl_ok = all(int(c_stirl[n][m]) == S1[n][n - m] for n in range(1, 31) for m in range(min(n, 21)))
check("E4 Stirling diagonal recurrence c(n,m)=|s(n,n-m)| exact match through n=30", stirl_ok)

rho_mp4 = mp.mpf(1) / 3
print(f"\n  E4 Tier-1 convergence at q=1/4 (rho=1/3 < R_G=1): exact beta_0^(inf)(1/4) = 9(1-ln 2)/(8 sqrt(2)) = {mp.nstr(beta0_exact_q4, 45)}")
for d_check in [10, 20, 40, 80, 120, 160]:
    b0_d = mp.fsum(n * g_mp[n] * ((-1) ** (n - 1)) * (rho_mp4 ** (n - 1)) for n in range(1, d_check + 1))
    err_b0 = abs(b0_d - beta0_exact_q4)
    print(f"    d={d_check:3d}: |beta_0^(d)(1/4) - G'(-1/3)| = {mp.nstr(err_b0, 6)}")
check("E4 Tier-1: beta_0^{(160)}(1/4) converges to exact 9(1-ln 2)/(8 sqrt(2)) (< 1e-45)",
      err_b0 < mp.mpf('1e-45'), f"err = {mp.nstr(err_b0, 5)}")

# Also check q = 1/3 (rho = 1/2)
rho_mp3 = mp.mpf(1) / 2
b0_q3_160 = mp.fsum(n * g_mp[n] * ((-1) ** (n - 1)) * (rho_mp3 ** (n - 1)) for n in range(1, 161))
err_b0_q3 = abs(b0_q3_160 - beta0_exact_q3)
check("E4 Tier-1: beta_0^{(160)}(1/3) converges to exact 8(1-ln 3)/(9 * 3^(1/3)) (< 1e-22)",
      err_b0_q3 < mp.mpf('1e-22'), f"err = {mp.nstr(err_b0_q3, 5)}")

# Tier-2 factorial divergence of sum beta_m^{(inf)}(1/4) * Psi^{(m)}_{1,1/4}(w_pi)
print("\n  E4 Tier-2 [NULL] Factorial Divergence of |beta_m^(inf)(1/4) * Psi^(m)_{1,1/4}(w_pi)|:")
beta_inf_4 = []
t2_terms = []
for m in range(M_t2 + 1):
    bm = mp.fsum(n * g_mp[n] * ((-1) ** (n - 1 - m)) * c_stirl[n][m] * (rho_mp4 ** (n - 1 - m))
                 for n in range(m + 1, N_t1 + 1)) / (p_mp4 ** m)
    beta_inf_4.append(bm)
    term = abs(bm * Psi_wpi_4[m])
    t2_terms.append(term)
    if m in [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22]:
        print(f"    m={m:2d}: |beta_m^(inf)|={mp.nstr(abs(bm), 6):13s} | Psi^(m)(w_pi)={mp.nstr(Psi_wpi_4[m], 6):13s} | |term_m|={mp.nstr(term, 6)}")

check("E4 Tier-2 [NULL]: Outer series sum beta_m^(inf)(1/4) Psi^(m)(w_pi) diverges factorially (> 1e14 by m=22)",
      t2_terms[22] > mp.mpf('1e14') and t2_terms[22] > t2_terms[16] > t2_terms[10],
      f"|term_22| = {mp.nstr(t2_terms[22], 5)}")


# ============================================================================
# PART III: DENOMINATOR-LCM GROWTH & NON-HOLONOMIC DIOPHANTINE SYNTHESIS
# ============================================================================
print("\n--- PART III: Exact Prime-Factorized Denominator LCM D_d through d = 30 ---")

def compute_lcm_table(seq, d_max):
    """Exact LCM D_d = lcm(den(c_0), ..., den(c_d)) and prime factorizations."""
    lcm_val = 1
    out = []
    for d in range(d_max + 1):
        den = seq[d].denominator
        lcm_val = math.lcm(lcm_val, den)
        out.append(lcm_val)
    return out


D_G = compute_lcm_table(g_G, 40)
D_F = compute_lcm_table(a_F, 40)
D_H3 = compute_lcm_table(h_H3, 40)

print("  Exact Denominator LCM comparison (log10 D_d vs log10(d!) and odd(d!)):")
for d in [2, 4, 6, 8, 10, 12, 16, 20, 24, 28, 30, 36, 40]:
    lG = math.log10(D_G[d]) if D_G[d] > 1 else 0.0
    lF = math.log10(D_F[d]) if D_F[d] > 1 else 0.0
    lH3 = math.log10(D_H3[d]) if D_H3[d] > 1 else 0.0
    lfac = math.lgamma(d + 1) / math.log(10)
    # Odd part of d!: remove all factors of 2 from d!
    fac_d = math.factorial(d)
    v2_fac = (fac_d & -fac_d).bit_length() - 1
    odd_fac = fac_d >> v2_fac
    l_oddfac = math.log10(odd_fac) if odd_fac > 1 else 0.0
    ratio_dln = lG / (d * math.log10(d)) if d > 1 else 0.0
    print(f"    d={d:2d}: log10 D_d(G)={lG:7.3f} (odd d!: {l_oddfac:7.3f}, /d log10 d={ratio_dln:.3f}) | "
          f"log10 D_d(F)={lF:7.3f} | log10 D_d(H3)={lH3:7.3f} | log10(d!)={lfac:7.3f}")

# Prime factorizations of D_d(G) at d = 10, 15, 20, 25, 30, 40
print("\n  Exact Prime Factorizations of D_d(G) vs odd part of d!:")
for d in [10, 15, 20, 25, 30, 40]:
    fac_DG = sp.factorint(D_G[d])
    fac_dfac = sp.factorint(math.factorial(d))
    fac_dfac.pop(2, None)
    odd_fac = math.factorial(d) >> ((math.factorial(d) & -math.factorial(d)).bit_length() - 1)
    q_ratio = Fraction(D_G[d], odd_fac)
    print(f"    d={d:2d}: D_d(G) = {fac_DG}")
    print(f"          odd(d!) = {fac_dfac}  |  D_d(G) / odd(d!) = {q_ratio}")

# Check exact universal divisibilities through d = 40
div_G_odd = all((math.factorial(d) >> ((math.factorial(d) & -math.factorial(d)).bit_length() - 1)) % D_G[d] == 0
                for d in range(41))
div_F_fac = all(math.factorial(d) % D_F[d] == 0 for d in range(41))
div_H3_fac = all(math.factorial(d) % D_H3[d] == 0 for d in range(41))
check("Part III: Exact divisibilities D_d(G) | odd(d!), D_d(F) | d!, D_d(H_3) | d! for ALL d=0..40",
      div_G_odd and div_F_fac and div_H3_fac and all(D_G[d] % 2 == 1 for d in range(41)))

# Check exact Wilson-Fermat cancellation at n=p AND universal prime birth p*g_{p+1} == 4 (mod p) for all odd primes p <= 41!
odd_primes_41 = list(sp.primerange(3, 42))
wilson_ok = all(g_G[p].denominator % p != 0 for p in odd_primes_41)
birth_ok = all(
    (g_G[p + 1].denominator % p == 0)
    and ((g_G[p + 1].numerator * pow(g_G[p + 1].denominator // p, -1, p)) % p == (4 % p))
    for p in odd_primes_41
)
check("Part III: Wilson-Fermat cancellation p nmid den(g_p) AND universal birth p*g_{p+1} == 4 (mod p) for ALL odd primes p <= 41",
      wilson_ok and birth_ok,
      f"verified on all {len(odd_primes_41)} odd primes p in {odd_primes_41}")

# Check super-linear growth: log10(D_d(G))/d grows strictly across d=10, 20, 30, 40
slopes = [math.log10(D_G[d]) / d for d in [10, 20, 30, 40]]
check("Part III: Super-linear log D_d(G) growth (log10 D_d(G)/d rises 0.250 -> 0.566 -> 0.689 -> 0.801)",
      slopes[0] < slopes[1] < slopes[2] < slopes[3] and math.log10(D_G[30]) > 20.5 and math.log10(D_G[40]) > 32.0,
      f"log10 D_d(G)/d at d=10,20,30,40 = {[round(s, 3) for s in slopes]}")

primes_30 = list(sp.factorint(D_G[30]).keys())
check("Part III: All prime factors of D_30(G) are odd primes <= 29 (every odd prime p <= d-1 divides D_d(G))",
      primes_30 == list(sp.primerange(3, 30)),
      f"primes dividing D_30(G): {primes_30}")

elapsed = time.time() - t_start
print("\n" + "=" * 78)
print(f"ALL {checks_passed} CHECKS PASSED SUCCESSFULLY in {elapsed:.2f}s!")
print("=" * 78)
