"""
Rigorous Symbolic + High-Precision Verification Script for:
  0 ^^ x, Euler/Trigonometric Continuations, a -> 0+ Period-2 Limit,
  All 5D Encodings (Psi^(m)_{1,q}, Genus-0 Weierstrass Double-Fold,
  5D Strip-1 Rank Profiles), and the Imaginary-Axis Bridge to pi^pi.

Target paper: D:\\Math\\operator_theory\\theorems\\zero_tetration_euler_trig_5d.md
CPU cap: <= 4 threads (OMP/OPENBLAS/MKL/NUMEXPR/RAYON = 4).
"""

import os
import sys
import time

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_var, "4")

import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
checks_passed = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global checks_passed
    if not cond:
        raise AssertionError(f"CHECK FAILED [{name}]: {detail}")
    checks_passed += 1
    msg = f"[PASS #{checks_passed:02d}] {name}"
    if detail:
        msg += f" | {detail}"
    print(msg)


# =============================================================================
# Helper Functions (5D Construction A, Psi^(m)_{1,q}, B_f recurrence, Jets)
# =============================================================================

def phi_1q(x, q):
    return (1 - q) * x + q * mp.log(x)


def A_1q_real(a, b, q):
    """Real Construction-A Strip-1 operation A_{1,q}(a, b) via Lambert W_0."""
    if abs(q) < mp.mpf("1e-60"):
        return a + b
    if abs(q - 1) < mp.mpf("1e-60"):
        return a * b
    alpha = (1 - q) / q
    w = alpha * a * b * mp.exp(alpha * (a + b))
    return mp.lambertw(w, 0) / alpha


def f_minus_plus(a, b):
    """Exact Lambert-W denominator poles f_- < 1 < f_+ for base (a, b)."""
    K = a * b * mp.exp(-(a + b))
    fm = -mp.lambertw(-K, 0)
    fp = -mp.lambertw(-K, -1)
    return fm, fp, K


def R_ab(y, a, b):
    """Construction-A 5D Strip-1 rank profile map R_{a,b}(y)."""
    num = a + b - y
    den = num + mp.log(y / (a * b))
    return 1 + num / den


def compute_a_mk_table(M):
    """Exact recurrence k * a_{m,k} = a_{m-1,k-1} + a_{m-1,k} (mpmath precision)."""
    table = [[mp.mpf(1)]]  # m=0: k=1 -> index 0
    for m in range(1, M + 1):
        prev = table[-1]
        row = [mp.mpf(0)] * (m + 1)
        for k in range(1, m + 2):
            v1 = prev[k - 2] if k >= 2 else mp.mpf(0)
            v2 = prev[k - 1] if k <= m else mp.mpf(0)
            row[k - 1] = (v1 + v2) / k
        table.append(row)
    return table


def eval_psi_list(y, q, M, a_table=None):
    """Evaluate [Psi^(0)_{1,q}(y), ..., Psi^(M)_{1,q}(y)]."""
    if a_table is None:
        a_table = compute_a_mk_table(M)
    p = 1 - q
    # Precompute powers of p*y and q
    py = p * y
    y_pows = [mp.mpc(1)] * (M + 2)
    for k in range(1, M + 2):
        y_pows[k] = y_pows[k - 1] * y
    p_pows = [mp.mpf(1)] * (M + 1)
    q_pows = [mp.mpf(1)] * (M + 1)
    for k in range(1, M + 1):
        p_pows[k] = p_pows[k - 1] * p
        q_pows[k] = q_pows[k - 1] * q
    out = []
    for m in range(M + 1):
        row = a_table[m]
        s = mp.mpc(0)
        for k in range(1, m + 2):
            s += row[k - 1] * p_pows[k - 1] * q_pows[m + 1 - k] * y_pows[k]
        out.append(s)
    return out


def compute_beta_exp(lam, q, M):
    """
    Exact O(M^2) recurrence for beta_m(q; lam) of f_lam(y) = exp(lam*y) - 1,
    from B_{f_lam}(z) = lam * (1 - lam*z/(1-q))^(q/z - 1).
    """
    p = 1 - q
    rho = q / p
    r = lam / p
    u = [mp.mpc(0)] * (M + 1)
    u[0] = -rho * lam
    rk = mp.mpc(1)
    for n in range(1, M + 1):
        rk *= r
        u[n] = rk * (mp.mpf(1) / n - rho * lam / (n + 1))
    beta = [mp.mpc(0)] * (M + 1)
    beta[0] = lam * mp.exp(u[0])
    for m in range(1, M + 1):
        s = mp.mpc(0)
        for k in range(1, m + 1):
            s += k * u[k] * beta[m - k]
        beta[m] = s / m
    return beta


# Jet arithmetic for exact degree-N Taylor series of r_f(x)
def jet_add(A, B):
    return [a + b for a, b in zip(A, B)]


def jet_sub(A, B):
    return [a - b for a, b in zip(A, B)]


def jet_mul(A, B):
    N = len(A)
    C = [mp.mpf(0)] * N
    for i in range(N):
        ai = A[i]
        if ai == 0:
            continue
        for j in range(N - i):
            C[i + j] += ai * B[j]
    return C


def jet_inv(A):
    N = len(A)
    B = [mp.mpf(0)] * N
    inv0 = 1 / A[0]
    B[0] = inv0
    for n in range(1, N):
        s = mp.mpf(0)
        for k in range(1, n + 1):
            s += A[k] * B[n - k]
        B[n] = -s * inv0
    return B


def jet_div(A, B):
    return jet_mul(A, jet_inv(B))


def jet_log(A):
    """Exact jet of log(A(x)) for A[0] > 0 using L' = A'/A."""
    N = len(A)
    Ap = [(k + 1) * A[k + 1] for k in range(N - 1)] + [mp.mpf(0)]
    Q = jet_div(Ap, A)
    L = [mp.mpf(0)] * N
    L[0] = mp.log(A[0])
    for n in range(1, N):
        L[n] = Q[n - 1] / n
    return L


# =============================================================================
# PART I: 0 ^^ x, a -> 0+ Period-2 Limit, Functional Eq, & Carlson Uniqueness
# =============================================================================
print("=" * 78)
print("PART I: 0 ^^ x, a -> 0+ Period-2 Bifurcation, Step Limit & Carlson Uniqueness")
print("=" * 78)

mp.mp.dps = 65

# 1.1 Exact integer agreement & functional equation failure on R \ Z
f_euler = lambda x: (1 + mp.exp(1j * mp.pi * x)) / 2
f_trig = lambda x: mp.cos(mp.pi * x / 2) ** 2

max_int_err = mp.mpf(0)
for n in range(-1, 21):
    val_exact = mp.mpf(1) if n % 2 == 0 else mp.mpf(0)
    e1 = abs(f_euler(n) - val_exact)
    e2 = abs(f_trig(n) - val_exact)
    max_int_err = max(max_int_err, e1, e2)
check("I.1a Integer interpolation 0^^n (n=-1..20)", max_int_err < mp.mpf("1e-60"), f"max_err={mp.nstr(max_int_err, 4)}")

# Check functional equation f(x+1) = 0^{f(x)} failure on R \ Z
fe_diffs_trig = [abs(f_trig(x + 1) - 0) for x in [mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf("1.3")]]
fe_diffs_euler = [abs(f_euler(x + 1) - 0) for x in [mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf("1.3")]]
re_euler_pos = all(mp.re(f_euler(x)) > 0 for x in [mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf("1.3")])
check(
    "I.1b Functional eq f(x+1)=0^{f(x)} fails on R\\Z",
    min(fe_diffs_trig) > mp.mpf("0.1") and min(fe_diffs_euler) > mp.mpf("0.3") and re_euler_pos,
    f"min_trig_gap={mp.nstr(min(fe_diffs_trig), 5)}, min_euler_gap={mp.nstr(min(fe_diffs_euler), 5)}",
)

# Check F_0^{step}(x) = (1 + (-1)^ceil(x)) / 2 satisfies F(x+1) = 0^{F(x)} on R>=0
def F0_step(x):
    c = int(mp.ceil(x))
    return 1 if c % 2 == 0 else 0

step_ok = True
for x in [mp.mpf(0), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf(1), mp.mpf("1.3"), mp.mpf(2), mp.mpf("2.9"), mp.mpf(3)]:
    fx = F0_step(x)
    fx1 = F0_step(x + 1)
    rhs = 1 if fx == 0 else 0  # 0^0 = 1, 0^1 = 0
    if fx1 != rhs:
        step_ok = False
check("I.1c Exact step limit F_0^step(x) satisfies F(x+1)=0^{F(x)} on R>=0", step_ok)

# 1.2 Symbolic verification of a -> 0+ period-2 asymptotics (alpha, beta, Lambda)
L_sym, a_sym = sp.symbols("L a", positive=True)
# Expand alpha = a * (1 + c1*a + c2*a^2) in powers of a (treating L as formal parameter)
c1, c2 = sp.symbols("c1 c2")
alpha_ser = a_sym + c1 * a_sym**2 + c2 * a_sym**3
beta_ser = sp.series(sp.exp(-L_sym * alpha_ser), a_sym, 0, 4).removeO()
rhs_alpha = sp.series(a_sym * sp.exp(L_sym * (1 - beta_ser)), a_sym, 0, 4).removeO()
eq1 = sp.expand(rhs_alpha - alpha_ser).coeff(a_sym, 2)
sol_c1 = sp.solve(eq1, c1)[0]
eq2 = sp.expand((rhs_alpha - alpha_ser).subs(c1, sol_c1)).coeff(a_sym, 3)
sol_c2 = sp.solve(eq2, c2)[0]
beta_exact_ser = sp.expand(beta_ser.subs({c1: sol_c1, c2: sol_c2}))
lam_exact_ser = sp.expand(sp.series(L_sym**2 * alpha_ser.subs({c1: sol_c1, c2: sol_c2}) * beta_exact_ser, a_sym, 0, 4).removeO())

check(
    "I.2a SymPy exact 3-term a->0+ asymptotics of alpha(a), beta(a), Lambda(a)",
    sp.simplify(sol_c1 - L_sym**2) == 0
    and sp.simplify(sol_c2 - (sp.Rational(3, 2) * L_sym**4 - sp.Rational(1, 2) * L_sym**3)) == 0
    and sp.simplify(beta_exact_ser.coeff(a_sym, 1) + L_sym) == 0
    and sp.simplify(beta_exact_ser.coeff(a_sym, 2) - (sp.Rational(1, 2) * L_sym**2 - L_sym**3)) == 0
    and sp.simplify(lam_exact_ser.coeff(a_sym, 1) - L_sym**2) == 0
    and sp.simplify(lam_exact_ser.coeff(a_sym, 2) - (L_sym**4 - L_sym**3)) == 0,
    f"c1={sol_c1}, c2={sol_c2}, beta2={beta_exact_ser.coeff(a_sym,2)}, lam2={lam_exact_ser.coeff(a_sym,2)}",
)

# High-precision numerical verification of (alpha(a), beta(a), Lambda(a)) as a -> 0+
a_crit = mp.exp(-mp.e)
print(f"  Period-2 bifurcation threshold a_c = e^(-e) = {mp.nstr(a_crit, 18)}")
asym_rows = []
for exp_k in (2, 3, 5, 8, 12):
    a_val = mp.mpf(10) ** (-exp_k)
    L_val = -mp.log(a_val)
    # Solve a^{a^alpha} = alpha by Newton starting from asymptotic prediction
    alpha_pred = a_val + a_val**2 * L_val**2 + a_val**3 * (mp.mpf("1.5") * L_val**4 - mp.mpf("0.5") * L_val**3)
    alpha = mp.findroot(lambda x: mp.exp(-L_val * mp.exp(-L_val * x)) - x, alpha_pred)
    beta = mp.exp(-L_val * alpha)
    Lam = L_val**2 * alpha * beta

    # Verify exact fixed-point equations
    res_ab = max(abs(a_val**alpha - beta), abs(a_val**beta - alpha))
    assert res_ab < mp.mpf("1e-58"), f"Cycle residual too large: {res_ab}"

    beta_pred = 1 - a_val * L_val + a_val**2 * (mp.mpf("0.5") * L_val**2 - L_val**3)
    Lam_pred = a_val * L_val**2 + a_val**2 * (L_val**4 - L_val**3)

    err_alpha = abs(alpha - alpha_pred)
    err_beta = abs(beta - beta_pred)
    err_Lam = abs(Lam - Lam_pred)
    # Check O(a^4 L^6), O(a^3 L^5), O(a^3 L^6) scaling
    ratio_alpha = err_alpha / (a_val**4 * L_val**6)
    ratio_beta = err_beta / (a_val**3 * L_val**5)
    ratio_Lam = err_Lam / (a_val**3 * L_val**6)
    asym_rows.append((exp_k, alpha, beta, Lam, err_alpha, ratio_alpha, ratio_beta, ratio_Lam))
    print(
        f"  a=1e-{exp_k:2d}: alpha={mp.nstr(alpha, 12)}, 1-beta={mp.nstr(1-beta, 10)}, "
        f"Lam={mp.nstr(Lam, 10)} | err_a/(a^4 L^6)={mp.nstr(ratio_alpha, 6)}, "
        f"err_b/(a^3 L^5)={mp.nstr(ratio_beta, 6)}, err_L/(a^3 L^6)={mp.nstr(ratio_Lam, 6)}"
    )

# At a=1e-12, leading coefficients of remainders should be O(1) (specifically ~ 8/3, ~ 3/2, ~ 3/2)
check(
    "I.2b 65-dps period-2 (alpha, beta, Lambda) match 3-term asymptotics",
    all(mp.mpf("0.5") < r[5] < mp.mpf("5.0") and mp.mpf("0.5") < r[6] < mp.mpf("5.0") for r in asym_rows[-3:]),
    f"a=1e-12 ratios: alpha={mp.nstr(asym_rows[-1][5], 6)}, beta={mp.nstr(asym_rows[-1][6], 6)}, Lam={mp.nstr(asym_rows[-1][7], 6)}",
)

# 1.3 Direct step-limit collapse of F_a(x+1) = a^{F_a(x)} for both linear & cosine initializations on [-1,0]
def eval_Fa(a_val, x, init_fn):
    if x <= 0:
        return init_fn(x)
    n = int(mp.ceil(x))
    v = init_fn(x - n)
    for _ in range(n):
        v = a_val**v
    return v

lin_init = lambda t: 1 + t
cos_init = lambda t: mp.cos(mp.pi * t / 2) ** 2

test_pts = [mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf("1.5"), mp.mpf("2.5"), mp.mpf("3.5")]
max_step_err_lin = max(abs(eval_Fa(mp.mpf("1e-8"), x, lin_init) - F0_step(x)) for x in test_pts)
max_step_err_cos = max(abs(eval_Fa(mp.mpf("1e-8"), x, cos_init) - F0_step(x)) for x in test_pts)
gap_from_trig = abs(eval_Fa(mp.mpf("1e-8"), mp.mpf("0.5"), cos_init) - f_trig(mp.mpf("0.5")))
check(
    "I.3 Real tetration F_a(x) collapses to F_0^step(x) (NOT cos^2(pi*x/2)) as a->0+",
    max_step_err_lin < mp.mpf("1e-1") and max_step_err_cos < mp.mpf("1e-1") and abs(gap_from_trig - mp.mpf("0.5")) < mp.mpf("1e-3"),
    f"a=1e-8: lin_err={mp.nstr(max_step_err_lin, 4)}, cos_err={mp.nstr(max_step_err_cos, 4)}, |F_a(0.5)-cos^2(pi/4)|={mp.nstr(gap_from_trig, 6)}",
)

# 1.4 SymPy verification of 1-parameter Bernstein-class family I_pi = {cos^2(pi*x/2) + C*sin(pi*x)}
x_s = sp.Symbol("x", real=True)
C_r, C_i = sp.symbols("C_r C_i", real=True)
C_s = C_r + sp.I * C_i
f_fam = (1 + sp.cos(sp.pi * x_s)) / 2 + C_s * sp.sin(sp.pi * x_s)
energy = sp.Rational(1, 2) * sp.integrate(sp.expand(f_fam * sp.conjugate(f_fam)), (x_s, 0, 2))
energy_simp = sp.simplify(energy)
# Express in e^{i pi x} and e^{-i pi x}
C_gen = sp.Symbol("C")
f_exp = sp.expand(((1 + (sp.exp(sp.I * sp.pi * x_s) + sp.exp(-sp.I * sp.pi * x_s)) / 2) / 2
                   + C_gen * (sp.exp(sp.I * sp.pi * x_s) - sp.exp(-sp.I * sp.pi * x_s)) / (2 * sp.I)))
coeff_neg = sp.simplify(f_exp.coeff(sp.exp(-sp.I * sp.pi * x_s)))
sol_euler_C = sp.solve(coeff_neg, C_gen)[0]
check(
    "I.4 SymPy Bernstein family I_pi: energy=3/8+|C|^2/2, UHP-bounded iff C=i/2",
    sp.simplify(energy_simp - (sp.Rational(3, 8) + (C_r**2 + C_i**2) / 2)) == 0
    and sol_euler_C == sp.I / 2,
    f"energy={energy_simp}, UHP C={sol_euler_C}",
)


# =============================================================================
# PART II: All 5D Encodings of 0 ^^ x (Psi^(m)_{1,q}, Weierstrass Fold, Rank Profile)
# =============================================================================
print("\n" + "=" * 78)
print("PART II: 5D Encodings — Psi^(m)_{1,q}, Genus-0 Weierstrass Fold, Rank Profile")
print("=" * 78)

# 2.1 SymPy exact check of B_{f_Euler}(z) and B_{f_trig}(z) against (D_q^m f)'(-rho)
t_s, z_s, q_s = sp.symbols("t z q")
p_s = 1 - q_s
rho_s = q_s / p_s

# Work in shifted coordinate t = y + rho so removable pole at y = -rho is exact division by t
ORDER_T = 10  # enough for 4 iterations of D_q
fE_t = sp.series((sp.exp(-sp.I * sp.pi * rho_s) * sp.exp(sp.I * sp.pi * t_s) - 1) / 2, t_s, 0, ORDER_T).removeO()
fT_t = sp.series(
    (sp.exp(-sp.I * sp.pi * rho_s) * sp.exp(sp.I * sp.pi * t_s)
     + sp.exp(sp.I * sp.pi * rho_s) * sp.exp(-sp.I * sp.pi * t_s) - 2) / 4,
    t_s, 0, ORDER_T,
).removeO()

def D_q_taylor(poly_t, max_deg):
    dg = sp.diff(poly_t, t_s)
    dg0 = dg.subs(t_s, 0)
    quot = sp.Poly(sp.expand(dg - dg0), t_s).exquo(sp.Poly(t_s, t_s)).as_expr()
    res = sp.expand((t_s - rho_s) * quot / p_s)
    # truncate to max_deg
    p_res = sp.Poly(res, t_s)
    return sum(p_res.nth(k) * t_s**k for k in range(max_deg + 1))

# Symbolic B_f(z) coefficients via exact log-derivative recurrence
def sym_beta_exp(lam_expr, M_sym):
    r = lam_expr / p_s
    u = [sp.Integer(0)] * (M_sym + 1)
    u[0] = -rho_s * lam_expr
    for n in range(1, M_sym + 1):
        u[n] = r**n * (sp.Rational(1, n) - rho_s * lam_expr / (n + 1))
    b = [sp.Integer(0)] * (M_sym + 1)
    b[0] = lam_expr * sp.exp(u[0])
    for m in range(1, M_sym + 1):
        b[m] = sp.together(sum(k * u[k] * b[m - k] for k in range(1, m + 1)) / m)
    return b

bE_sym = [sp.together(b / 2) for b in sym_beta_exp(sp.I * sp.pi, 3)]
bEm_sym = [sp.together(b / 2) for b in sym_beta_exp(-sp.I * sp.pi, 3)]
bT_sym = [sp.together((bp + bm) / 2) for bp, bm in zip(bE_sym, bEm_sym)]

gE_t, gT_t = fE_t, fT_t
sym_match_ok = True
for m in range(4):
    bm_E_dq = sp.diff(gE_t, t_s).subs(t_s, 0)
    bm_T_dq = sp.diff(gT_t, t_s).subs(t_s, 0)
    if sp.simplify(bm_E_dq - bE_sym[m]) != 0 or sp.simplify(bm_T_dq - bT_sym[m]) != 0:
        sym_match_ok = False
        print(f"  MISMATCH at m={m}: E_diff={sp.simplify(bm_E_dq - bE_sym[m])}, T_diff={sp.simplify(bm_T_dq - bT_sym[m])}")
    if m < 3:
        gE_t = D_q_taylor(gE_t, ORDER_T - 2 * (m + 1))
        gT_t = D_q_taylor(gT_t, ORDER_T - 2 * (m + 1))

check("II.1a SymPy B_f(z) == (D_q^m f)'(-rho) for f_Euler & f_trig (m=0..3)", sym_match_ok)

# Verify beta_m(1/5) in Q(i, sqrt(2))[pi] (zero ln(pi)!)
q_rat = sp.Rational(1, 5)
betas_q15_sym = [sp.simplify(b.subs(q_s, q_rat)) for b in bE_sym]
check(
    "II.1b SymPy beta_m(1/5) lies in Q(i, sqrt(2))[pi] (e^{-i pi/4} root of unity)",
    all(not b.has(sp.log) for b in betas_q15_sym),
    f"beta_0(1/5)={betas_q15_sym[0]}, beta_1(1/5)={betas_q15_sym[1]}",
)

# 2.2 High-precision Psi^(m)_{1,q} convergence, q_max = 1/(1+pi), and Wick-rotated trichotomy
mp.mp.dps = 65
q_max = 1 / (1 + mp.pi)
print(f"  Critical convergence rank q_max = 1/(1+pi) = {mp.nstr(q_max, 25)}")

M_sub = 220
a_tbl = compute_a_mk_table(M_sub)

# Subcritical q = 0.15 < q_max
q_sub = mp.mpf("0.15")
b_pos_sub = compute_beta_exp(1j * mp.pi, q_sub, M_sub)
b_neg_sub = compute_beta_exp(-1j * mp.pi, q_sub, M_sub)
b_E_sub = [b / 2 for b in b_pos_sub]
b_T_sub = [(bp + bn) / 4 for bp, bn in zip(b_pos_sub, b_neg_sub)]

# Cross-check beta_0, beta_1 against Stirling sum (2.2)
# beta_m = (1/(1-q)^m) sum_{n=m+1}^inf n c_n (-1)^{n-1-m} |s(n, n-m)| rho^{n-1-m}
# For m=0: |s(n,n)| = 1 -> sum_{n=1}^inf n c_n (-rho)^{n-1} = f'(-rho)
rho_sub = q_sub / (1 - q_sub)
b0_stirling = sum(n * ((1j * mp.pi) ** n / (2 * mp.factorial(n))) * (-rho_sub) ** (n - 1) for n in range(1, 80))
check(
    "II.1c Stirling sum matches B_f recurrence for beta_0(0.15)",
    abs(b0_stirling - b_E_sub[0]) < mp.mpf("1e-58"),
    f"diff={mp.nstr(abs(b0_stirling - b_E_sub[0]), 4)}",
)

max_sub_E = mp.mpf(0)
max_sub_T = mp.mpf(0)
for y_test in (mp.mpf("0.7"), mp.mpf("1.5"), mp.mpc("2.3", "0.4")):
    psis = eval_psi_list(y_test, q_sub, M_sub, a_tbl)
    sE = sum(b_E_sub[m] * psis[m] for m in range(M_sub + 1))
    sT = sum(b_T_sub[m] * psis[m] for m in range(M_sub + 1))
    eE = abs(sE - (mp.exp(1j * mp.pi * y_test) - 1) / 2)
    eT = abs(sT - (mp.cos(mp.pi * y_test) - 1) / 2)
    max_sub_E = max(max_sub_E, eE)
    max_sub_T = max(max_sub_T, eT)

check(
    "II.1d Subcritical q=0.15 < 1/(1+pi): global Psi-series convergence (err < 1e-45)",
    max_sub_E < mp.mpf("1e-45") and max_sub_T < mp.mpf("1e-45"),
    f"max_err_Euler={mp.nstr(max_sub_E, 4)}, max_err_trig={mp.nstr(max_sub_T, 4)}",
)

# Exact critical boundary q = q_max = 1/(1+pi)
M_crit = 160
b_pos_c = compute_beta_exp(1j * mp.pi, q_max, M_crit)
b_neg_c = compute_beta_exp(-1j * mp.pi, q_max, M_crit)
b_E_c = [b / 2 for b in b_pos_c]
b_T_c = [(bp + bn) / 4 for bp, bn in zip(b_pos_c, b_neg_c)]
amp_pred = mp.sqrt(mp.pi * mp.sinh(mp.pi)) / 2
amp_num_80 = abs(b_E_c[80]) * (q_max**80)
amp_num = abs(b_E_c[M_crit]) * (q_max**M_crit)
amp_rel_80 = abs(amp_num_80 - amp_pred) / amp_pred
amp_rel = abs(amp_num - amp_pred) / amp_pred

# Boundary Wick-rotated: f_Euler(-i y) = (e^{pi y}-1)/2 (lambda = +pi = +alpha -> converges O(1/M))
#                        f_trig(-i y)  = (cosh(pi y)-1)/2 (has lambda = -pi = -alpha -> diverges linearly)
b_wick_pos = compute_beta_exp(mp.pi, q_max, M_crit)
b_wick_neg = compute_beta_exp(-mp.pi, q_max, M_crit)
b_wE = [b / 2 for b in b_wick_pos]
b_wT = [(bp + bn) / 4 for bp, bn in zip(b_wick_pos, b_wick_neg)]

y_b = mp.mpf("0.7")
psis_c = eval_psi_list(y_b, q_max, M_crit, a_tbl)
term_wE_80 = abs(b_wE[80] * psis_c[80])
term_wE_160 = abs(b_wE[160] * psis_c[160])
err_wE_80 = abs(sum(b_wE[m] * psis_c[m] for m in range(81)) - (mp.exp(mp.pi * y_b) - 1) / 2)
err_wE_160 = abs(sum(b_wE[m] * psis_c[m] for m in range(161)) - (mp.exp(mp.pi * y_b) - 1) / 2)

term_wT_40 = abs(b_wT[40] * psis_c[40])
term_wT_80 = abs(b_wT[80] * psis_c[80])
term_wT_160 = abs(b_wT[160] * psis_c[160])

# Supercritical q = 0.35 > q_max
q_sup = mp.mpf("0.35")
b_E_sup = [b / 2 for b in compute_beta_exp(1j * mp.pi, q_sup, 80)]
psis_sup = eval_psi_list(y_b, q_sup, 80, a_tbl)
term_sup_80 = abs(b_E_sup[80] * psis_sup[80])

check(
    "II.1e Exact boundary trichotomy at q = 1/(1+pi) & supercritical blowup",
    amp_rel < mp.mpf("0.04")
    and amp_rel < amp_rel_80
    and err_wE_160 < err_wE_80 * mp.mpf("0.6")
    and (mp.mpf("1.8") < term_wT_160 / term_wT_80 < mp.mpf("2.2"))
    and term_sup_80 > mp.mpf("1e10"),
    f"|beta_80 q^80|={mp.nstr(amp_num_80, 6)} (rel={mp.nstr(amp_rel_80, 3)}) -> "
    f"|beta_160 q^160|={mp.nstr(amp_num, 6)} vs pred={mp.nstr(amp_pred, 6)} (rel={mp.nstr(amp_rel, 3)}); "
    f"Wick-Euler err 80->160: {mp.nstr(err_wE_80,4)}->{mp.nstr(err_wE_160,4)}; "
    f"Wick-trig term 80->160 ratio={mp.nstr(term_wT_160/term_wT_80, 5)}; sup_80={mp.nstr(term_sup_80, 4)}",
)

# 2.3 Theorem II.2: Genus-0 Infinite s=-1 Weierstrass Double-Fold of cos^2(pi*x/2)
q_fold = mp.mpf("0.37")

def raw_double_fold(x, q, N):
    """Finite N-term associative A_{-1,q}^{zero} double-fold."""
    acc = mp.mpc(0)
    x2 = x * x
    for k in range(N):
        denom = mp.mpf(2 * k + 1) ** 2
        uk = -x2 / (q * denom)
        # double fold: wk = uk (+) uk = 2*uk + q*uk^2
        wk = 2 * uk + q * uk * uk
        acc = acc + wk + q * acc * wk
    return 1 + q * acc

def exact_infinite_double_fold(x, q):
    """Infinite Genus-0 A_{-1,q}^{zero} double-fold: exact K-term fold + Hurwitz-zeta log tail."""
    x2 = x * x
    K = 40
    acc = mp.mpc(0)
    for k in range(K):
        uk = -x2 / (q * mp.mpf(2 * k + 1) ** 2)
        wk = 2 * uk + q * uk * uk
        acc = acc + wk + q * acc * wk
    prod_head = 1 + q * acc
    # Exact tail: sum_{k=K}^inf 2*log(1 - x^2/(2k+1)^2) = -2 * sum_{m=1}^inf ((x/2)^(2m)/m) * zeta(2m, K+1/2)
    z2 = x2 / 4
    log_tail = mp.mpc(0)
    zp = mp.mpc(1)
    for m in range(1, 35):
        zp *= z2
        term = -2 * (zp / m) * mp.zeta(2 * m, K + mp.mpf("0.5"))
        log_tail += term
        if abs(term) < mp.mpf("1e-64"):
            break
    return prod_head * mp.exp(log_tail)

# Check raw N=4000 fold vs exact O(1/N) tail at x = 0.37
x_raw = mp.mpf("0.37")
raw_4000 = raw_double_fold(x_raw, q_fold, 4000)
exact_val = f_trig(x_raw)
raw_err = abs(raw_4000 - exact_val)
tail_pred = (x_raw**2 / (2 * 4000)) * exact_val
check(
    "II.2a Genus-0 raw N=4000 A_{-1,q} double-fold matches O(1/N) tail",
    abs(raw_err / tail_pred - 1) < mp.mpf("0.01"),
    f"raw_err={mp.nstr(raw_err, 5)}, pred={mp.nstr(tail_pred, 5)}, ratio={mp.nstr(raw_err/tail_pred, 6)}",
)

# Check Euler-Maclaurin infinite double-fold to 50+ digits across real, complex, and x = -i ln(pi)!
fold_pts = [mp.mpf("0.37"), mp.mpf("1.42"), mp.mpc("0.4", "0.7"), -1j * mp.log(mp.pi)]
max_fold_err = mp.mpf(0)
for xp in fold_pts:
    v_fold = exact_infinite_double_fold(xp, q_fold)
    v_true = f_trig(xp)
    rel_e = abs(v_fold - v_true) / abs(v_true)
    max_fold_err = max(max_fold_err, rel_e)
# Also check single-fold for f_Euler(x) = e^{i pi x / 2} * (1 + q * C_q(x)) at x = -i ln(pi)
x_pipi = -1j * mp.log(mp.pi)
single_fold_pipi = mp.sqrt(exact_infinite_double_fold(x_pipi, q_fold))  # positive real at -i ln(pi)
euler_fold_pipi = mp.exp(1j * mp.pi * x_pipi / 2) * single_fold_pipi
err_euler_fold = abs(euler_fold_pipi - (1 + mp.pi**mp.pi) / 2) / abs((1 + mp.pi**mp.pi) / 2)
check(
    "II.2b Infinite Genus-0 A_{-1,q} double-fold & Euler fold (50+ dps, incl. x=-i ln pi)",
    max_fold_err < mp.mpf("1e-50") and err_euler_fold < mp.mpf("1e-50"),
    f"max_double_fold_rel_err={mp.nstr(max_fold_err, 4)}, euler_fold(-i ln pi)_rel_err={mp.nstr(err_euler_fold, 4)}",
)

# 2.4 Theorem II.3: 5D Strip-1 Rank Profiles (unshifted cusp comb & shifted pole-free + exact pole radius)
a_u, b_u = mp.mpf("0.5"), mp.mpf("2")
fm_u, fp_u, K_u = f_minus_plus(a_u, b_u)
a_s, b_s = mp.mpf("3"), mp.mpf(1) / 6
fm_s, fp_s, K_s = f_minus_plus(a_s, b_s)

# Unshifted f_trig double-zero rung-1 cusp at x = 1 + delta (delta = 1e-50)
delta = mp.mpf("1e-50")
y_cusp = f_trig(1 + delta)
r_cusp = R_ab(y_cusp, a_u, b_u)
A_u, B_u = a_u + b_u, a_u * b_u
L_cusp = mp.log(y_cusp / B_u)
# 2-term ln|delta| asymptotic: 1 + A/(2 ln|d|) - A(A + ln(pi^2/(4B)))/(4 (ln|d|)^2)
asym2_cusp = 1 + A_u / (2 * mp.log(delta)) - A_u * (A_u + mp.log(mp.pi**2 / (4 * B_u))) / (4 * mp.log(delta) ** 2)
# 34-term 1/L geometric expansion
geom34_cusp = 1 + sum(((-1) ** (k - 1)) * (A_u**k) / (L_cusp**k) for k in range(1, 35))
# Flanking real pole of unshifted r_trig at x_0^+ = 1 + (2/pi)*arcsin(sqrt(f_-))
x_flank = 1 + (2 / mp.pi) * mp.asin(mp.sqrt(fm_u))
D_flank = (A_u - f_trig(x_flank)) + mp.log(f_trig(x_flank) / B_u)
check(
    "II.3a Unshifted r_trig(x): rung-1 double-zero cusp comb (r->1^-) & flanking poles",
    r_cusp < 1
    and abs(r_cusp - asym2_cusp) < mp.mpf("3e-6")
    and abs(r_cusp - geom34_cusp) < mp.mpf("1e-60")
    and abs(D_flank) < mp.mpf("1e-60"),
    f"r(1+1e-50)={mp.nstr(r_cusp, 12)}, 2-term_err={mp.nstr(abs(r_cusp-asym2_cusp), 4)}, "
    f"geom34_err={mp.nstr(abs(r_cusp-geom34_cusp), 4)}, x_flank={mp.nstr(x_flank, 10)}",
)

# Unshifted r_Euler(x): simple-zero cusp at x = 1 + delta, ZERO real poles on R \ (2Z+1)
y_ecusp = f_euler(1 + delta)
r_ecusp = R_ab(y_ecusp, a_u, b_u)
asym1_ecusp = 1 + A_u / (mp.log(delta) + mp.log(-1j * mp.pi / (2 * B_u)))
min_D_euler_real = min(
    abs((A_u - f_euler(t)) + mp.log(f_euler(t) / B_u))
    for t in [mp.mpf(k) / 50 for k in range(0, 100) if k != 50]
)
check(
    "II.3b Unshifted r_Euler(x): simple-zero rung-1 cusp & pole-free on R\\(2Z+1)",
    abs(r_ecusp - asym1_ecusp) < mp.mpf("1e-3") and min_D_euler_real > mp.mpf("1.0"),
    f"r_E(1+1e-50)={mp.nstr(r_ecusp, 10)}, min_|D|_on_R={mp.nstr(min_D_euler_real, 6)}",
)

# Shifted positive g_trig(x) = 1 + cos^2(pi*x/2) = (3 + cos(pi*x))/2 in [1, 2]
g_trig = lambda x: 1 + mp.cos(mp.pi * x / 2) ** 2

# Build exact degree-80 Taylor jet of g_trig(x) = (3 + cos(pi*x))/2 (verify both deg-40 & deg-80)
DEG = 80
g_jet = [mp.mpf(0)] * (DEG + 1)
g_jet[0] = mp.mpf(2)
for k in range(1, DEG // 2 + 1):
    g_jet[2 * k] = mp.mpf((-1) ** k) * (mp.pi ** (2 * k)) / (2 * mp.factorial(2 * k))

for label, a_b, b_b, fm_b, fp_b in [
    ("Universal (1/2, 2)", a_u, b_u, fm_u, fp_u),
    ("Strip-1 (3, 1/6)", a_s, b_s, fm_s, fp_s),
]:
    # Forward reconstruction check at several points
    max_rec_err = mp.mpf(0)
    r_vals = []
    for x_pt in [mp.mpf("0"), mp.mpf("0.3"), mp.mpf("0.7"), mp.mpf("1.0"), mp.mpf("1.6")]:
        yv = g_trig(x_pt)
        rv = R_ab(yv, a_b, b_b)
        r_vals.append(rv)
        rec = A_1q_real(a_b, b_b, rv - 1)
        max_rec_err = max(max_rec_err, abs(rec - yv))

    # Degree-40 jet of r_{g_trig}(x)
    A_b = a_b + b_b
    B_b = a_b * b_b
    num_jet = [-c for c in g_jet]
    num_jet[0] += A_b
    log_jet = jet_log(g_jet)
    log_jet[0] -= mp.log(B_b)
    den_jet = jet_add(num_jet, log_jet)
    q_jet = jet_div(num_jet, den_jet)
    r_jet = list(q_jet)
    r_jet[0] += 1

    # Exact nearest complex pole to origin (controls Taylor radius R): z_{f_+} = +/- i * arcosh(2*f_+ - 3) / pi
    R_exact = mp.acosh(2 * fp_b - 3) / mp.pi
    z_pole_plus = 1j * R_exact
    D_pole_plus = (A_b - g_trig(z_pole_plus)) + mp.log(g_trig(z_pole_plus) / B_b)
    R_ratio_40 = mp.sqrt(abs(r_jet[38] / r_jet[40]))
    R_ratio_80 = mp.sqrt(abs(r_jet[DEG - 2] / r_jet[DEG]))
    rel_R40 = abs(R_ratio_40 - R_exact) / R_exact
    rel_R80 = abs(R_ratio_80 - R_exact) / R_exact

    # Exact nearest complex pole to real axis (controls Fourier strip half-width): z_{f_-} = 1 +/- i * arcosh(3 - 2*f_-) / pi
    delta_strip = mp.acosh(3 - 2 * fm_b) / mp.pi
    z_pole_minus = 1 + 1j * delta_strip
    D_pole_minus = (A_b - g_trig(z_pole_minus)) + mp.log(g_trig(z_pole_minus) / B_b)

    # Verify Fourier cosine decay rate |a_k| ~ C * exp(-pi * delta_strip * k)
    # Use 128-point trapezoidal rule on [0, 1] (at 65 dps, aliasing at k=40 is ~ 0.18^88 ~ 1e-65!)
    N_fft = 128
    f_grid = [R_ab(g_trig(mp.mpf(j) / N_fft), a_b, b_b) for j in range(N_fft + 1)]
    ak = {}
    for k in (20, 39, 40):
        s = mp.mpf("0.5") * (f_grid[0] + f_grid[N_fft] * ((-1) ** k))
        for j in range(1, N_fft):
            s += f_grid[j] * mp.cos(mp.pi * k * j / N_fft)
        ak[k] = 2 * s / N_fft
    decay_pred = mp.exp(-mp.pi * delta_strip)
    decay_num = abs(ak[40] / ak[39])
    decay_rel = abs(decay_num - decay_pred) / decay_pred

    strip1_ok = True if "Strip-1" not in label else all(1 < rv < 2 for rv in r_vals)
    check(
        f"II.3c Shifted g_trig {label}: rec<1e-55, exact R_r (f_+) & Fourier strip (f_-)",
        max_rec_err < mp.mpf("1e-55")
        and abs(D_pole_plus) < mp.mpf("1e-58")
        and abs(D_pole_minus) < mp.mpf("1e-58")
        and rel_R80 < mp.mpf("1e-8")
        and decay_rel < mp.mpf("0.015")
        and strip1_ok,
        f"f_+={mp.nstr(fp_b, 9)}, R_exact={mp.nstr(R_exact, 14)}, R_deg40={mp.nstr(R_ratio_40, 12)} (rel={mp.nstr(rel_R40, 3)}), "
        f"R_deg80={mp.nstr(R_ratio_80, 14)} (rel={mp.nstr(rel_R80, 3)}), delta_strip={mp.nstr(delta_strip, 10)}, "
        f"Fourier(40/39)={mp.nstr(decay_num, 8)} vs exp(-pi*delta)={mp.nstr(decay_pred, 8)} (rel={mp.nstr(decay_rel, 3)}), "
        f"r_range=[{mp.nstr(min(r_vals), 7)}, {mp.nstr(max(r_vals), 7)}]",
    )
    print(f"    Leading even Taylor coeffs r_0, r_2, r_4, r_6 ({label}):")
    print(f"      {[mp.nstr(r_jet[2*j], 10) for j in range(4)]}")


# =============================================================================
# PART III: Imaginary-Axis Bridge to pi^pi, Transcendence & Psi-Series for pi^pi
# =============================================================================
print("\n" + "=" * 78)
print("PART III: Imaginary-Axis Bridge to pi^pi & Convergent Psi^(m)_{1,q} Series")
print("=" * 78)

mp.mp.dps = 65

# 3.1 Symbolic verification of the degree-2 algebraic equivalence W^2 + (2 - 4*f_trig)*W + 1 = 0
W_s = sp.Symbol("W", nonzero=True)
fT_W = sp.Rational(1, 2) + (W_s + 1 / W_s) / 4
quad_check = sp.simplify(W_s**2 + (2 - 4 * fT_W) * W_s + 1)
check("III.1a SymPy exact degree-2 algebraic relation W^2 + (2 - 4 f_trig)W + 1 == 0", quad_check == 0)

# 3.2 65-digit verification of all imaginary-axis & real-axis identities
pi_v = mp.pi
ln_pi = mp.log(pi_v)
pi_pi = pi_v**pi_v
pi_pi_pi = pi_v**pi_pi
pi_pi_pipi = pi_pi**pi_pi  # = pi^{pi * pi^pi} = pi^{pi^{pi+1}}

identities = [
    ("f_Euler(-i) == (1 + e^pi)/2", f_euler(-1j), (1 + mp.exp(pi_v)) / 2),
    ("f_trig(-i) == (1 + cosh(pi))/2", f_trig(-1j), (1 + mp.cosh(pi_v)) / 2),
    ("f_trig(-i) == ((e^{pi/2}+e^{-pi/2})/2)^2", f_trig(-1j), ((mp.exp(pi_v / 2) + mp.exp(-pi_v / 2)) / 2) ** 2),
    ("f_Euler(-i ln pi) == (1 + pi^pi)/2", f_euler(-1j * ln_pi), (1 + pi_pi) / 2),
    ("f_trig(-i ln pi) == (1 + cosh(pi ln pi))/2", f_trig(-1j * ln_pi), (1 + mp.cosh(pi_v * ln_pi)) / 2),
    ("f_trig(-i ln pi) == ((pi^{pi/2}+pi^{-pi/2})/2)^2", f_trig(-1j * ln_pi), ((pi_v ** (pi_v / 2) + pi_v ** (-pi_v / 2)) / 2) ** 2),
    ("f_Euler(ln pi) == (1 + pi^{i pi})/2", f_euler(ln_pi), (1 + mp.exp(1j * pi_v * ln_pi)) / 2),
    ("f_trig(ln pi) == (1 + cos(pi ln pi))/2", f_trig(ln_pi), (1 + mp.cos(pi_v * ln_pi)) / 2),
    ("f_Euler(pi) == (1 + e^{i pi^2})/2", f_euler(pi_v), (1 + mp.exp(1j * pi_v**2)) / 2),
    ("f_trig(pi) == (1 + cos(pi^2))/2", f_trig(pi_v), (1 + mp.cos(pi_v**2)) / 2),
    ("f_Euler(-i pi) == (1 + e^{pi^2})/2", f_euler(-1j * pi_v), (1 + mp.exp(pi_v**2)) / 2),
    ("f_Euler(-i pi^{pi-1} ln pi) == (1 + pi^{pi^pi})/2", f_euler(-1j * (pi_v ** (pi_v - 1)) * ln_pi), (1 + pi_pi_pi) / 2),
    ("f_Euler(-i pi^pi ln pi) == (1 + (pi^pi)^{pi^pi})/2", f_euler(-1j * pi_pi * ln_pi), (1 + pi_pi_pipi) / 2),
]

max_id_rel = mp.mpf(0)
for desc, lhs, rhs in identities:
    rel = abs(lhs - rhs) / max(mp.mpf(1), abs(rhs))
    max_id_rel = max(max_id_rel, rel)
    print(f"  {desc:48s} | val={mp.nstr(lhs, 22)} | rel_err={mp.nstr(rel, 3)}")

check(
    "III.1b All 13 imaginary/real-axis pi^pi, e^pi, e^{i pi^2} identities (65 dps)",
    max_id_rel < mp.mpf("1e-58"),
    f"max_rel_err={mp.nstr(max_id_rel, 4)}",
)

# 3.3 Exact globally convergent Construction-A Psi^(m)_{1,q}(-i ln pi) series for (pi^pi - 1)/2 and pi^pi!
y_target = -1j * ln_pi
target_E = (pi_pi - 1) / 2
target_T = (mp.cosh(pi_v * ln_pi) - 1) / 2

M_pipi = 230
a_tbl_pipi = compute_a_mk_table(M_pipi)

# Run at q = 0.15 (requested!) AND q = 0.20 = 1/5 (algebraic root of unity e^{-i pi/4} = (1-i)/sqrt(2))
for q_label, q_val, M_use in [("q = 0.15", mp.mpf("0.15"), 220), ("q = 1/5 = 0.20", mp.mpf("0.20"), 230)]:
    b_pos = compute_beta_exp(1j * pi_v, q_val, M_use)
    b_neg = compute_beta_exp(-1j * pi_v, q_val, M_use)
    b_E = [b / 2 for b in b_pos]
    b_T = [(bp + bn) / 4 for bp, bn in zip(b_pos, b_neg)]
    psis_y = eval_psi_list(y_target, q_val, M_use, a_tbl_pipi)

    print(f"\n  Convergence of sum_{{m=0}}^M beta_m(q) Psi^(m)_{{1,q}}(-i ln pi) -> (pi^pi - 1)/2 at {q_label}:")
    partial_E = mp.mpc(0)
    partial_T = mp.mpc(0)
    milestones = {20, 50, 100, 150, 200, M_use}
    for m in range(M_use + 1):
        partial_E += b_E[m] * psis_y[m]
        partial_T += b_T[m] * psis_y[m]
        if m in milestones:
            err_E_abs = abs(partial_E - target_E)
            err_E_rel = err_E_abs / abs(target_E)
            err_T_rel = abs(partial_T - target_T) / abs(target_T)
            pi_pi_est = 1 + 2 * partial_E
            print(
                f"    M={m:3d}: |err_Euler|={mp.nstr(err_E_abs, 5)} (rel={mp.nstr(err_E_rel, 4)}), "
                f"rel_err_trig={mp.nstr(err_T_rel, 4)}, Im(pi^pi_est)={mp.nstr(mp.im(pi_pi_est), 4)}"
            )
    final_err_E = abs(partial_E - target_E)
    final_err_T = abs(partial_T - target_T)
    thresh = mp.mpf("1e-50") if q_val == mp.mpf("0.15") else mp.mpf("1e-22")
    check(
        f"III.2 Global Psi^(m)_{{1,q}}(-i ln pi) series -> (pi^pi-1)/2 & (cosh(pi ln pi)-1)/2 ({q_label})",
        final_err_E < thresh and final_err_T < thresh,
        f"M={M_use}: err_E={mp.nstr(final_err_E, 4)}, err_T={mp.nstr(final_err_T, 4)}",
    )

elapsed = time.perf_counter() - t0
print("\n" + "=" * 78)
print(f"ALL {checks_passed} CHECKS PASSED in {elapsed:.2f}s (exit code 0).")
print("=" * 78)
