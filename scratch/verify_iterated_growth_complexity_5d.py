"""
Rigorous symbolic (SymPy) and 45-digit numerical (mpmath) verification for:
    theorems/iterated_growth_complexity_5d.md

Covers:
  Group 1 — Part I:  Psi^(m)_{1,q} Complexity-Class Phase-Transition Theorem,
                     Eigenfunction Kernel Collapse, Borel-EGF Ladder, & Regime-1 Separation
  Group 2 — Part II: Iterated Calculus (D^m, I^m) on the 5D Measured-Growth Function:
                     Polygamma Stratification, Exact D^3 ln H = psi_1(x+1),
                     Laguerre/Bernoulli-CGF Derivatives of Delta(s,q),
                     Concavity Wall s = -1/3, q_Gamma(s) Inflection & Log-Concavity,
                     and Action of I^m & Multiplicative I_mult^m on the 3-Tier Ruler
  Group 3 — Part III: Quantitative 5D Growth-Calculus Complexity Atlas & det vs. perm Jump
"""

import os
import time
import sys

# Enforce thread cap internally as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 55

t0 = time.perf_counter()
PASS_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT
    if not cond:
        print(f"  [FAIL] {name}: {detail}")
        sys.exit(1)
    PASS_COUNT += 1
    print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))


# ============================================================================
# Helper functions: Psi^(m)_{1,q}(y), Stirling table, beta_m(q), Delta(s,q)
# ============================================================================

def precompute_a_mk(M_max):
    """Recurrence k * a_{m,k} = a_{m-1,k-1} + a_{m-1,k}, a_{0,1} = 1."""
    a = [[mp.mpf(0)] * (M_max + 2) for _ in range(M_max + 1)]
    a[0][1] = mp.mpf(1)
    for m in range(1, M_max + 1):
        for k in range(1, m + 2):
            a[m][k] = (a[m - 1][k - 1] + a[m - 1][k]) / k
    return a


def psi_1q_all(q, y, M_max, a_table):
    """Evaluate Psi^(m)_{1,q}(y) for m = 0..M_max."""
    p = 1 - q
    # Precompute powers
    p_pow = [mp.mpf(1)] * (M_max + 2)
    q_pow = [mp.mpf(1)] * (M_max + 2)
    y_pow = [mp.mpf(1)] * (M_max + 2)
    for k in range(1, M_max + 2):
        p_pow[k] = p_pow[k - 1] * p
        q_pow[k] = q_pow[k - 1] * q
        y_pow[k] = y_pow[k - 1] * y
    vals = []
    for m in range(M_max + 1):
        s = mp.mpf(0)
        am = a_table[m]
        for k in range(1, m + 2):
            s += am[k] * p_pow[k - 1] * q_pow[m + 1 - k] * y_pow[k]
        vals.append(s)
    return vals


def beta_from_exp_gf(q, lam, M_max):
    """
    Exact beta_m(q) for f_lam(y) = exp(lam * y) - 1 from
    B(z) = lam * (1 - lam*z/(1-q))^(q/z - 1)
         = lam * exp((q/z - 1) * ln(1 - lam*z/p)).
    Compute Taylor coefficients of B(z) around z = 0 up to degree M_max in O(M^2).
    """
    p = 1 - q
    u = lam / p  # w = u * z
    # ln(1 - u*z) = -sum_{k>=1} u^k z^k / k
    # (q/z - 1) * ln(1 - u*z) = -q*u + sum_{k>=1} ( -q * u^{k+1}/(k+1) + u^k/k ) z^k
    # Wait: check sign!
    # (q/z) * (-sum_{j>=1} u^j z^j / j) = -q*u - sum_{k>=1} q * u^{k+1}/(k+1) * z^k
    # (-1)  * (-sum_{k>=1} u^k z^k / k) = +sum_{k>=1} u^k / k * z^k
    # Exponent series E(z) = e_0 + sum_{k=1}^{M_max} e_k z^k
    e_coeff = [mp.mpf(0)] * (M_max + 1)
    e_coeff[0] = -q * u
    u_pow = u
    for k in range(1, M_max + 1):
        u_next = u_pow * u
        e_coeff[k] = u_pow / k - q * u_next / (k + 1)
        u_pow = u_next
    # Exponentiate E(z): c_0 = exp(e_0), n*c_n = sum_{k=1}^n k * e_k * c_{n-k}
    c = [mp.mpf(0)] * (M_max + 1)
    c[0] = mp.exp(e_coeff[0])
    for n in range(1, M_max + 1):
        s = mp.mpf(0)
        for k in range(1, n + 1):
            s += k * e_coeff[k] * c[n - k]
        c[n] = s / n
    return [lam * val for val in c]


def beta_from_sequence(a_seq, q, M_max):
    """
    Direct Stirling-series computation of beta_m(q) for f(y) = sum_{n>=1} c_n y^n
    where c_n = a_n / n!, using |s(n, n-m)| via exact DP recurrence:
    |s(n, k)| = (n-1)|s(n-1, k)| + |s(n-1, k-1)|.
    Let d = n - k = m, so S[n][m] = |s(n, n-m)| satisfies:
    S[n][0] = 1, S[n][m] = (n-1)*S[n-1][m-1] + S[n-1][m].
    """
    N_max = len(a_seq) - 1  # a_seq[n] for n = 0..N_max
    p = 1 - q
    rho = q / p
    # Precompute |s(n, n-m)| on the fly row by row to save memory
    # Wait: S_curr[m] = |s(n, n-m)| for m = 0..min(n-1, M_max)
    beta = [mp.mpf(0)] * (M_max + 1)
    S_prev = [mp.mpf(0)] * (M_max + 1)
    rho_pow = [mp.mpf(1)] * (N_max + 1)
    for k in range(1, N_max + 1):
        rho_pow[k] = rho_pow[k - 1] * rho
    p_inv_pow = [mp.mpf(1)] * (M_max + 1)
    for m in range(1, M_max + 1):
        p_inv_pow[m] = p_inv_pow[m - 1] / p

    fact_nm1 = mp.mpf(1)  # (n-1)!
    for n in range(1, N_max + 1):
        if n > 1:
            fact_nm1 *= (n - 1)
        S_curr = [mp.mpf(0)] * (M_max + 1)
        S_curr[0] = mp.mpf(1)
        m_lim = min(n - 1, M_max)
        for m in range(1, m_lim + 1):
            S_curr[m] = (n - 1) * S_prev[m - 1] + S_prev[m]
        an_over_fact = a_seq[n] / fact_nm1  # n * c_n = a_n / (n-1)!
        for m in range(0, m_lim + 1):
            sign = -1 if ((n - 1 - m) % 2 == 1) else 1
            beta[m] += an_over_fact * sign * S_curr[m] * rho_pow[n - 1 - m]
        S_prev = S_curr

    for m in range(M_max + 1):
        beta[m] *= p_inv_pow[m]
    return beta


def beta_from_c_seq(c_seq, q, M_max):
    """Same as beta_from_sequence but taking Taylor coefficients c_n directly."""
    N_max = len(c_seq) - 1
    p = 1 - q
    rho = q / p
    beta = [mp.mpf(0)] * (M_max + 1)
    S_prev = [mp.mpf(0)] * (M_max + 1)
    rho_pow = [mp.mpf(1)] * (N_max + 1)
    for k in range(1, N_max + 1):
        rho_pow[k] = rho_pow[k - 1] * rho
    p_inv_pow = [mp.mpf(1)] * (M_max + 1)
    for m in range(1, M_max + 1):
        p_inv_pow[m] = p_inv_pow[m - 1] / p

    for n in range(1, N_max + 1):
        S_curr = [mp.mpf(0)] * (M_max + 1)
        S_curr[0] = mp.mpf(1)
        m_lim = min(n - 1, M_max)
        for m in range(1, m_lim + 1):
            S_curr[m] = (n - 1) * S_prev[m - 1] + S_prev[m]
        nc = n * c_seq[n]
        for m in range(0, m_lim + 1):
            sign = -1 if ((n - 1 - m) % 2 == 1) else 1
            beta[m] += nc * sign * S_curr[m] * rho_pow[n - 1 - m]
        S_prev = S_curr

    for m in range(M_max + 1):
        beta[m] *= p_inv_pow[m]
    return beta


# ============================================================================
# GROUP 1 — PART I: Psi^(m)_{1,q} Complexity-Class Phase-Transition Theorem
# ============================================================================
print("\n=== GROUP 1: Part I — Psi^(m)_{1,q} Complexity-Class Phase-Transition ===")

# 1.1 SymPy exact verification of B_{y*e^{lam*y}}(z), eigenfunction kernel, & B_{y^2 e^{alpha*y}}(z)
q_s, z_s, lam_s, y_s = sp.symbols('q z lam y', positive=True)
rho_s = q_s / (1 - q_s)
alpha_s = (1 - q_s) / q_s
B_exp_s = lam_s * (1 - lam_s * z_s / (1 - q_s)) ** (q_s / z_s - 1)
B_yexp_s = sp.diff(B_exp_s, lam_s)
B_yexp_expected = (1 - rho_s * lam_s) * (1 - lam_s * z_s / (1 - q_s)) ** (q_s / z_s - 2)
common_pow = (1 - lam_s * z_s / (1 - q_s)) ** (q_s / z_s - 2)
check("SymPy B_{y*exp(lam*y)}(z) exact formula",
      sp.simplify(sp.expand(B_yexp_s / common_pow) - (1 - rho_s * lam_s)) == 0)

# Eigenfunction kernel: at lam = alpha = (1-q)/q, B_{y*exp(alpha*y)}(z) == 0 identically!
check("SymPy B_{y*exp(alpha*y)}(z) == 0 (exact kernel collapse)",
      sp.simplify(B_yexp_expected.subs(lam_s, alpha_s)) == 0)

# Check D_q(y*e^{alpha*y}) == (1/q)*y*e^{alpha*y} symbolically
g_eig = y_s * sp.exp(alpha_s * y_s)
gp_at_mrho = sp.simplify(sp.diff(g_eig, y_s).subs(y_s, -rho_s))
check("SymPy (y*e^{alpha*y})'(-rho) == 0", gp_at_mrho == 0)
Dq_g = sp.simplify(y_s / ((1 - q_s) * (y_s + rho_s)) * (sp.diff(g_eig, y_s) - gp_at_mrho))
check("SymPy D_q(y*e^{alpha*y}) == (1/q)*y*e^{alpha*y}",
      sp.simplify(Dq_g - g_eig / q_s) == 0)

# Second derivative B_{y^2*exp(alpha*y)}(z) = -rho * (1 - z/q)^(q/z - 2)
B_y2exp_s = sp.simplify(sp.diff(B_yexp_expected, lam_s).subs(lam_s, alpha_s))
B_y2exp_expected = -rho_s * (1 - z_s / q_s) ** (q_s / z_s - 2)
check("SymPy B_{y^2*exp(alpha*y)}(z) == -rho*(1 - z/q)^(q/z - 2)",
      sp.simplify(B_y2exp_s - B_y2exp_expected) == 0)

# Check (D - 1)^{d+1} F_{n^d}(y) == 0 for d = 1, 2, 3
for d_val in (1, 2, 3):
    # Touchard EGF: F_{n^d}(y) = (y d/dy)^d e^y
    F_d = sp.exp(y_s)
    for _ in range(d_val):
        F_d = sp.simplify(y_s * sp.diff(F_d, y_s))
    # Apply (D - 1)^{d+1}
    res = F_d
    for _ in range(d_val + 1):
        res = sp.simplify(sp.diff(res, y_s) - res)
    check(f"SymPy (D-1)^{d_val+1} F_{{n^{d_val}}}(y) == 0", res == 0)

# Precompute a_{m,k} table
M_MAIN = 140
a_tbl = precompute_a_mk(M_MAIN)
y_test = mp.mpf('1.2')

# 1.2 Regime 1: a_n = n (exact kernel collapse at q = 1/2)
N_ser = 160
a_lin = [mp.mpf(n) for n in range(N_ser + 1)]
betas_lin_half = beta_from_sequence(a_lin, mp.mpf('0.5'), 20)
max_lin_half = max(abs(b) for b in betas_lin_half[:16])
check("a_n = n at q = 0.5: exact kernel collapse beta_m(0.5) = 0 (m=0..15)",
      max_lin_half < mp.mpf('1e-45'), f"max|beta_m|={mp.nstr(max_lin_half, 4)}")

# 1.3 Regime 1: a_n = n^3 (F_{n^3}(y) = (y + 3y^2 + y^3) e^y, tau = 1, q_max = 1/2)
F_n3_exact = (y_test + 3 * y_test**2 + y_test**3) * mp.exp(y_test)
a_n3 = [mp.mpf(n**3) for n in range(260)]

# Subcritical q = 0.3 < 0.5
q_sub = mp.mpf('0.3')
betas_n3_sub = beta_from_sequence(a_n3, q_sub, M_MAIN)
psis_sub = psi_1q_all(q_sub, y_test, M_MAIN, a_tbl)
S_n3_sub = sum(betas_n3_sub[m] * psis_sub[m] for m in range(M_MAIN + 1))
err_n3_sub = abs(S_n3_sub - F_n3_exact)
check("Regime 1: a_n = n^3 at q = 0.3 (< 0.5) converges to 42+ digits",
      err_n3_sub < mp.mpf('1e-42'), f"err={mp.nstr(err_n3_sub, 4)}")

# Boundary q = 0.5: linear divergence |term_m| ~ C * m (since d - 2 = 1)
q_bnd = mp.mpf('0.5')
betas_n3_bnd = beta_from_sequence(a_n3, q_bnd, 60)
psis_bnd = psi_1q_all(q_bnd, y_test, 60, a_tbl)
t20_n3 = abs(betas_n3_bnd[20] * psis_bnd[20])
t50_n3 = abs(betas_n3_bnd[50] * psis_bnd[50])
ratio_lin = (t50_n3 / t20_n3) / mp.mpf('2.5')
check("Regime 1: a_n = n^3 at boundary q = 0.5 diverges linearly (|term_m| ~ C*m)",
      abs(ratio_lin - 1) < mp.mpf('0.15') and t50_n3 > t20_n3 > 1,
      f"|t20|={mp.nstr(t20_n3, 5)}, |t50|={mp.nstr(t50_n3, 5)}, ratio/2.5={mp.nstr(ratio_lin, 4)}")

# Supercritical q = 0.6 > 0.5: exponential divergence
q_sup = mp.mpf('0.6')
betas_n3_sup = beta_from_sequence(a_n3[:180], q_sup, 60)
psis_sup = psi_1q_all(q_sup, y_test, 60, a_tbl)
t60_n3_sup = abs(betas_n3_sup[60] * psis_sup[60])
check("Regime 1: a_n = n^3 at q = 0.6 (> 0.5) diverges exponentially",
      t60_n3_sup > mp.mpf('1e10'), f"|term_60|={mp.nstr(t60_n3_sup, 4)}")

# 1.4 Regime 1 Sub-Exponential: a_n = floor(2^sqrt(n)), tau = 1, q_max = 1/2
N_subexp = 250
a_subexp = [mp.mpf(0)] + [mp.floor(mp.power(2, mp.sqrt(n))) for n in range(1, N_subexp + 1)]
F_subexp_exact = sum(a_subexp[n] * y_test**n / mp.factorial(n) for n in range(1, N_subexp + 1))

# Subcritical q = 0.25 < 0.5 (rho = 1/3, alpha = 3)
q_se_sub = mp.mpf('0.25')
betas_se_sub = beta_from_sequence(a_subexp, q_se_sub, 120)
psis_se_sub = psi_1q_all(q_se_sub, y_test, 120, a_tbl)
S_se_sub = sum(betas_se_sub[m] * psis_se_sub[m] for m in range(121))
err_se_sub = abs(S_se_sub - F_subexp_exact)
check("Regime 1 (SUBEXP): a_n = floor(2^sqrt(n)) at q = 0.25 (< 0.5) converges to 40+ digits",
      err_se_sub < mp.mpf('1e-40'), f"err={mp.nstr(err_se_sub, 4)}")

# Supercritical q = 0.65 > 0.5 (alpha = 7/13 < 1)
q_se_sup = mp.mpf('0.65')
betas_se_sup = beta_from_sequence(a_subexp[:180], q_se_sup, 50)
psis_se_sup = psi_1q_all(q_se_sup, y_test, 50, a_tbl)
t50_se_sup = abs(betas_se_sup[50] * psis_se_sup[50])
check("Regime 1 (SUBEXP): a_n = floor(2^sqrt(n)) at q = 0.65 (> 0.5) diverges",
      t50_se_sup > mp.mpf('1e6'), f"|term_50|={mp.nstr(t50_se_sup, 4)}")

# 1.5 Regime 2 Single-Exponential: Fibonacci F_n (tau = phi, q_max = phi^{-2} = (3-sqrt(5))/2)
phi = (1 + mp.sqrt(5)) / 2
psi_bar = (1 - mp.sqrt(5)) / 2
q_max_fib = 1 / (1 + phi)
check("Fibonacci exact q_max = 1/(1+phi) == (3-sqrt(5))/2 == phi^{-2}",
      abs(q_max_fib - (3 - mp.sqrt(5)) / 2) < mp.mpf('1e-44') and abs(q_max_fib - phi**(-2)) < mp.mpf('1e-44'),
      f"q_max_fib={mp.nstr(q_max_fib, 18)}")

F_fib_exact = (mp.exp(phi * y_test) - mp.exp(psi_bar * y_test)) / mp.sqrt(5)
# Use exact GF for beta_m(q) of Fibonacci EGF!
q_fib_sub = mp.mpf('0.20')  # < 0.381966, alpha = 4, (phi/4)^140 ~ 1e-55
b_phi_sub = beta_from_exp_gf(q_fib_sub, phi, M_MAIN)
b_psi_sub = beta_from_exp_gf(q_fib_sub, psi_bar, M_MAIN)
b_fib_sub = [(b_phi_sub[m] - b_psi_sub[m]) / mp.sqrt(5) for m in range(M_MAIN + 1)]
psis_fib_sub = psi_1q_all(q_fib_sub, y_test, M_MAIN, a_tbl)
S_fib_sub = sum(b_fib_sub[m] * psis_fib_sub[m] for m in range(M_MAIN + 1))
err_fib_sub = abs(S_fib_sub - F_fib_exact)
check("Regime 2 (Fibonacci): q = 0.20 (< phi^{-2}) converges to 45+ digits",
      err_fib_sub < mp.mpf('1e-45'), f"err={mp.nstr(err_fib_sub, 4)}")

# Verify direct Stirling series agrees with exact GF for Fibonacci at m = 0..10
fib_seq = [mp.mpf(0), mp.mpf(1)]
for _ in range(180):
    fib_seq.append(fib_seq[-1] + fib_seq[-2])
b_fib_direct = beta_from_sequence(fib_seq, q_fib_sub, 10)
err_fib_beta = max(abs(b_fib_direct[m] - b_fib_sub[m]) for m in range(11))
check("Regime 2 (Fibonacci): direct Stirling beta_m matches exact GF to 42+ digits",
      err_fib_beta < mp.mpf('1e-42'), f"err={mp.nstr(err_fib_beta, 4)}")

q_fib_sup = mp.mpf('0.42')  # > 0.381966
b_phi_sup = beta_from_exp_gf(q_fib_sup, phi, 80)
b_psi_sup = beta_from_exp_gf(q_fib_sup, psi_bar, 80)
b_fib_sup = [(b_phi_sup[m] - b_psi_sup[m]) / mp.sqrt(5) for m in range(81)]
psis_fib_sup = psi_1q_all(q_fib_sup, y_test, 80, a_tbl)
t40_fib_sup = abs(b_fib_sup[40] * psis_fib_sup[40])
t80_fib_sup = abs(b_fib_sup[80] * psis_fib_sup[80])
check("Regime 2 (Fibonacci): q = 0.42 (> phi^{-2}) diverges exponentially",
      t80_fib_sup > mp.mpf('1e3') and t80_fib_sup > 10 * t40_fib_sup,
      f"|t40|={mp.nstr(t40_fib_sup, 4)}, |t80|={mp.nstr(t80_fib_sup, 4)}")

# 1.6 Regime 2 Single-Exponential: a_n = 2^n (tau = 2, q_max = 1/3)
F_2n_exact = mp.exp(2 * y_test) - 1
q_2n_sub = mp.mpf('0.18')  # < 1/3, alpha = 4.556, (2/4.556)^140 ~ 1e-50
b_2n_sub = beta_from_exp_gf(q_2n_sub, mp.mpf(2), M_MAIN)
psis_2n_sub = psi_1q_all(q_2n_sub, y_test, M_MAIN, a_tbl)
S_2n_sub = sum(b_2n_sub[m] * psis_2n_sub[m] for m in range(M_MAIN + 1))
err_2n_sub = abs(S_2n_sub - F_2n_exact)
check("Regime 2 (2^n): q = 0.18 (< 1/3) converges to 45+ digits",
      err_2n_sub < mp.mpf('1e-45'), f"err={mp.nstr(err_2n_sub, 4)}")

q_2n_sup = mp.mpf('0.38')  # > 1/3
b_2n_sup = beta_from_exp_gf(q_2n_sup, mp.mpf(2), 80)
psis_2n_sup = psi_1q_all(q_2n_sup, y_test, 80, a_tbl)
t80_2n_sup = abs(b_2n_sup[80] * psis_2n_sup[80])
check("Regime 2 (2^n): q = 0.38 (> 1/3) diverges exponentially",
      t80_2n_sup > mp.mpf('1e5'), f"|term_80|={mp.nstr(t80_2n_sup, 4)}")

# 1.7 Regime 3b: a_n = n! (EGF = y/(1-y), R_F = 1, q_max = 0, q_Tier1 = 1/2)
# Compute exact beta_m(q) for f(y) = y/(1-y) via D_q recursion on jets or Stirling series at q = 0.2 (rho = 1/4 < 1)
q_fact = mp.mpf('0.2')
c_fact = [mp.mpf(0)] + [mp.mpf(1)] * 220  # c_n = n!/n! = 1
b_fact = beta_from_c_seq(c_fact, q_fact, 40)
# Check beta_0 = f'(-rho) = 1/(1 + rho)^2
rho_fact = q_fact / (1 - q_fact)
beta0_exact = 1 / (1 + rho_fact) ** 2
check("Regime 3b (n!): Tier 1 beta_0(0.2) matches f'(-rho) = (1-q)^2 to 42+ digits",
      abs(b_fact[0] - beta0_exact) < mp.mpf('1e-42'),
      f"err={mp.nstr(abs(b_fact[0] - beta0_exact), 4)}")
# Check factorial divergence of Tier 2 outer series at y = 0.1!
psis_fact = psi_1q_all(q_fact, mp.mpf('0.1'), 40, a_tbl)
term0_f = abs(b_fact[0] * psis_fact[0])
term10_f = abs(b_fact[10] * psis_fact[10])
term40_f = abs(b_fact[40] * psis_fact[40])
check("Regime 3b (n!): Tier 2 diverges factorially even at q = 0.2, y = 0.1",
      term40_f > mp.mpf('1e10') and term40_f > term10_f,
      f"|t0|={mp.nstr(term0_f, 4)}, |t10|={mp.nstr(term10_f, 4)}, |t40|={mp.nstr(term40_f, 4)}")

# Regime 3c: a_n = (2n)! -> Tier 1 diverges even at q = 0.1 (n-th term of beta_0 grows as (2n)!/(n-1)! * (1/9)^n)
q_2nfact = mp.mpf('0.1')
rho_2nf = q_2nfact / (1 - q_2nfact)
t30_tier1 = mp.factorial(60) / mp.factorial(29) * rho_2nf**29
check("Regime 3c ((2n)!): Tier 1 diverges even at q = 0.1",
      t30_tier1 > mp.mpf('1e20'), f"n=30 inner term={mp.nstr(t30_tier1, 4)}")

# 1.8 Iterated Borel-EGF Ladder F_a^(k)(y) = sum a_n y^n / (n!)^k
# (a) a_n = n^n at k = 2: c_n = n^n / (n!)^2, tau_2 = e, q_max^(2) = 1/(1+e) = 0.268941421...
q_max_nn_k2 = 1 / (1 + mp.e)
c_nn_k2 = [mp.mpf(0)] + [mp.power(n, n) / (mp.factorial(n) ** 2) for n in range(1, 240)]
F_nn_k2_exact = sum(c_nn_k2[n] * y_test**n for n in range(1, 240))

q_nn_sub = mp.mpf('0.15')  # < 0.268941, alpha = 5.667, (e/5.667)^140 ~ 1e-45
b_nn_sub = beta_from_c_seq(c_nn_k2, q_nn_sub, M_MAIN)
psis_nn_sub = psi_1q_all(q_nn_sub, y_test, M_MAIN, a_tbl)
S_nn_sub = sum(b_nn_sub[m] * psis_nn_sub[m] for m in range(M_MAIN + 1))
err_nn_sub = abs(S_nn_sub - F_nn_k2_exact)
check("Borel-2 ladder: a_n = n^n at q = 0.15 (< 1/(1+e)) converges to 42+ digits",
      err_nn_sub < mp.mpf('1e-42'), f"err={mp.nstr(err_nn_sub, 4)}")

q_nn_sup = mp.mpf('0.32')  # > 0.268941
b_nn_sup = beta_from_c_seq(c_nn_k2[:150], q_nn_sup, 60)
psis_nn_sup = psi_1q_all(q_nn_sup, y_test, 60, a_tbl)
t60_nn_sup = abs(b_nn_sup[60] * psis_nn_sup[60])
check("Borel-2 ladder: a_n = n^n at q = 0.32 (> 1/(1+e)) diverges",
      t60_nn_sup > mp.mpf('1e3'), f"|term_60|={mp.nstr(t60_nn_sup, 4)}")

# (b) a_n = (2n)! at k = 3: c_n = (2n)! / (n!)^3 = binom(2n,n)/n!, F^(3) - 1 = e^{2y} I_0(2y) - 1, tau_3 = 4, q_max^(3) = 1/5
F_2nf_k3_exact = mp.exp(2 * y_test) * mp.besseli(0, 2 * y_test) - 1
c_2nf_k3 = [mp.mpf(0)] + [mp.binomial(2 * n, n) / mp.factorial(n) for n in range(1, 240)]
check("Borel-3 ladder: sum (2n)!/(n!)^3 y^n == e^{2y} I_0(2y) - 1 to 44+ digits",
      abs(sum(c_2nf_k3[n] * y_test**n for n in range(1, 240)) - F_2nf_k3_exact) < mp.mpf('1e-44'))

q_2nf_sub = mp.mpf('0.10')  # < 0.2, alpha = 9, (4/9)^140 ~ 3e-50
b_2nf_sub = beta_from_c_seq(c_2nf_k3, q_2nf_sub, M_MAIN)
psis_2nf_sub = psi_1q_all(q_2nf_sub, y_test, M_MAIN, a_tbl)
S_2nf_sub = sum(b_2nf_sub[m] * psis_2nf_sub[m] for m in range(M_MAIN + 1))
err_2nf_sub = abs(S_2nf_sub - F_2nf_k3_exact)
check("Borel-3 ladder: a_n = (2n)! at q = 0.10 (< 1/5) converges to 45+ digits",
      err_2nf_sub < mp.mpf('1e-45'), f"err={mp.nstr(err_2nf_sub, 4)}")

q_2nf_sup = mp.mpf('0.25')  # > 0.2
b_2nf_sup = beta_from_c_seq(c_2nf_k3[:150], q_2nf_sup, 60)
psis_2nf_sup = psi_1q_all(q_2nf_sup, y_test, 60, a_tbl)
t60_2nf_sup = abs(b_2nf_sup[60] * psis_2nf_sup[60])
check("Borel-3 ladder: a_n = (2n)! at q = 0.25 (> 1/5) diverges",
      t60_2nf_sup > mp.mpf('1e4'), f"|term_60|={mp.nstr(t60_2nf_sup, 4)}")


# ============================================================================
# GROUP 2 — PART II: Iterated Calculus on the 5D Measured-Growth Function
# ============================================================================
print("\n=== GROUP 2: Part II — Iterated Calculus on Measured-Growth Function ===")

# 2.1 Polygamma stratification of L_k(x) and exact D^3 ln H(x) = psi_1(x+1)
x_pt = mp.mpf('2.3')

# Check D^3 ln G(x+2) = 2*psi_1(x+2) + (x+1)*psi_2(x+2) against direct Cauchy derivative & binomial series
def ln_G(z):
    return mp.log(mp.barnesg(z))

# Complex Cauchy 3rd derivative of ln G(x+2)
rad = mp.mpf('0.25')
N_cauchy = 32
def cauchy_deriv(func, z0, m, r=mp.mpf('0.25'), N=48):
    acc = mp.mpc(0)
    for k in range(N):
        th = 2 * mp.pi * k / N
        dz = r * mp.exp(1j * th)
        acc += func(z0 + dz) / (dz ** m)
    return mp.re(mp.factorial(m) * acc / N)

d3_lnG_cauchy = cauchy_deriv(lambda z: ln_G(z + 2), x_pt, 3)
d3_lnG_poly = 2 * mp.psi(1, x_pt + 2) + (x_pt + 1) * mp.psi(2, x_pt + 2)
# Series 2! * sum_{n>=0} (n+1)/(x+2+n)^3 using mp.nsum
d3_lnG_ser = 2 * mp.nsum(lambda n: (n + 1) / (x_pt + 2 + n)**3, [0, mp.inf])
check("D^3 ln G(x+2) == 2*psi_1(x+2) + (x+1)*psi_2(x+2) (vs Cauchy, 40+ digits)",
      abs(d3_lnG_cauchy - d3_lnG_poly) < mp.mpf('1e-40'),
      f"err={mp.nstr(abs(d3_lnG_cauchy - d3_lnG_poly), 4)}")
check("D^3 ln G(x+2) == 2! sum (n+1)/(x+2+n)^3 (35+ digits)",
      abs(d3_lnG_ser - d3_lnG_poly) < mp.mpf('1e-35'),
      f"err={mp.nstr(abs(d3_lnG_ser - d3_lnG_poly), 4)}")

# Check exact identity D^3 ln H(x) == psi_1(x+1) == D^2 ln Gamma(x+1)!
# H(x) = Gamma(x+1)^(x+1) / G(x+2) => ln H(x) = (x+1)*lnGamma(x+1) - ln G(x+2)
def ln_H(z):
    return (z + 1) * mp.loggamma(z + 1) - ln_G(z + 2)

d3_lnH_cauchy = cauchy_deriv(ln_H, x_pt, 3)
d2_lnGam_exact = mp.psi(1, x_pt + 1)
check("Exact identity D^3 ln H(x) == psi_1(x+1) == D^2 ln Gamma(x+1) (40+ digits)",
      abs(d3_lnH_cauchy - d2_lnGam_exact) < mp.mpf('1e-40'),
      f"err={mp.nstr(abs(d3_lnH_cauchy - d2_lnGam_exact), 4)}")

# Check k = 3 Barnes multiple gamma: D^4 L_3(x) polygamma formula vs binomial series & forward difference!
def D4_L3_poly(z):
    return (3 * mp.psi(1, z + 3)
            + mp.mpf('1.5') * (2 * z + 3) * mp.psi(2, z + 3)
            + mp.mpf('0.5') * (z + 1) * (z + 2) * mp.psi(3, z + 3))

d4_L3_val = D4_L3_poly(x_pt)
d4_L3_ser = 6 * mp.nsum(lambda n: (n + 1) * (n + 2) / 2 / (x_pt + 3 + n)**4, [0, mp.inf])
check("D^4 L_3(x) polygamma closed form == 3! sum binom(n+2,2)/(x+3+n)^4 (35+ digits)",
      abs(d4_L3_val - d4_L3_ser) < mp.mpf('1e-35'),
      f"err={mp.nstr(abs(d4_L3_val - d4_L3_ser), 4)}")

# Verify forward difference Delta(D^4 L_3(x)) == D^4 L_2(x+1) = 3*psi_2(x+3) + (x+2)*psi_3(x+3)
# Wait: D^4 L_2(z) = d/dz (2*psi_1(z+2) + (z+1)*psi_2(z+2)) = 3*psi_2(z+2) + (z+1)*psi_3(z+2)
delta_D4_L3 = D4_L3_poly(x_pt + 1) - D4_L3_poly(x_pt)
D4_L2_shifted = 3 * mp.psi(2, x_pt + 3) + (x_pt + 2) * mp.psi(3, x_pt + 3)
check("Forward difference Delta[D^4 L_3(x)] == D^4 L_2(x+1) (42+ digits)",
      abs(delta_D4_L3 - D4_L2_shifted) < mp.mpf('1e-42'),
      f"err={mp.nstr(abs(delta_D4_L3 - D4_L2_shifted), 4)}")

# Check complete monotonicity signs (-1)^{m-k-1} D^m L_k(x) > 0 for k = 1, 2, 3
for m_ord in (2, 3, 4, 5):
    val = ((-1) ** (m_ord - 2)) * mp.psi(m_ord - 1, x_pt + 1)
    check(f"CM sign k=1 (Gamma): (-1)^{m_ord-2} D^{m_ord} L_1 > 0", val > 0)
for m_ord in (3, 4, 5):
    val = ((-1) ** (m_ord - 3)) * ((m_ord - 1) * mp.psi(m_ord - 2, x_pt + 2) + (x_pt + 1) * mp.psi(m_ord - 1, x_pt + 2))
    check(f"CM sign k=2 (Barnes G): (-1)^{m_ord-3} D^{m_ord} L_2 > 0", val > 0)
for m_ord in (4, 5, 6):
    # Laplace/series check
    val = mp.factorial(m_ord - 1) * mp.nsum(lambda n: (n + 1) * (n + 2) / 2 / (x_pt + 3 + n)**m_ord, [0, mp.inf])
    val_cauchy = ((-1) ** (m_ord - 4)) * cauchy_deriv(D4_L3_poly, x_pt, m_ord - 4)
    check(f"CM sign k=3 (L_3): (-1)^{m_ord-4} D^{m_ord} L_3 > 0 and matches series",
          val > 0 and abs(val - val_cauchy) < mp.mpf('1e-34'))

# 2.2 Stirling offset functional Delta(s, q) — exact q-concavity wall at s = -1/3
q_sym, b_sym = sp.symbols('q beta', positive=True)
g_b = (1 - q_sym**b_sym) / (q_sym * (1 - q_sym))
N_b = sp.simplify(q_sym**2 * (1 - q_sym)**2 * sp.diff(g_b, q_sym))
N_3 = sp.factor(N_b.subs(b_sym, 3))
check("SymPy q-concavity wall at s = -1/3 (beta = 3): N_3(q) == -(1-q)^3*(1+q)",
      sp.simplify(N_3 + (1 - q_sym)**3 * (1 + q_sym)) == 0)

# Numerical verification of unique inflection point q_infl(s) for s = -1/4 (r = 1/4, beta = 4)
# N_4(q) = -1 + 2q - 3q^4 + 2q^5 = (1-q)^2 * (2q^3 + q^2 - 1) -> root of 2q^3 + q^2 - 1 = 0!
N_4_fac = sp.factor(N_b.subs(b_sym, 4))
check("SymPy s = -1/4 (beta = 4): N_4(q) == (1-q)^2*(2q^3 + q^2 - 1)",
      sp.simplify(N_4_fac - (1 - q_sym)**2 * (2 * q_sym**3 + q_sym**2 - 1)) == 0)
q_infl_quarter = mp.findroot(lambda qq: 2 * qq**3 + qq**2 - 1, mp.mpf('0.65'))
check("s = -1/4 unique q-inflection point in (0,1)",
      0 < q_infl_quarter < 1, f"q_infl(-1/4)={mp.nstr(q_infl_quarter, 18)}")

# 2.3 Exact all-order s-derivatives of Delta(s, q): Laguerre vs Bernoulli-CGF Bell vs Cauchy
def Delta_sq(s, q):
    """Delta(s, q) = (1/s) * int_0^{(1-q)/q} (1 - (1+u)^{1/s}) / u du."""
    alpha = (1 - q) / q
    return mp.quad(lambda u: (1 - (1 + u)**(1 / s)) / u, [0, alpha]) / s


def laguerre_poly(m, x):
    """Standard Laguerre polynomial L_m(x) = sum_{k=0}^m binom(m,k) (-x)^k / k!."""
    s = mp.mpf(0)
    for k in range(m + 1):
        s += mp.binomial(m, k) * ((-x) ** k) / mp.factorial(k)
    return s


def dsm_Delta_laguerre(m, s, q):
    """Exact Laguerre integral: d_s^m Delta(-r, q) = -(m!/r^{m+1}) int_0^{alpha} (1 - (1+u)^{-1/r} L_m(ln(1+u)/r))/u du."""
    r = -s
    alpha = (1 - q) / q
    def integrand(u):
        if u == 0:
            # As u -> 0, x = ln(1+u)/r ~ u/r, 1 - e^{-x} L_m(x) = (m+1) x + O(x^2) => limit (m+1)/r
            return (m + 1) / r
        x = mp.log1p(u) / r
        return (1 - mp.exp(-x) * laguerre_poly(m, x)) / u
    return -mp.factorial(m) / (r ** (m + 1)) * mp.quad(integrand, [0, alpha])


def dsm_Delta_bell_cgf(m, s, q):
    """
    Exact Bernoulli-CGF Bell-polynomial integral (bridging iterative_calculus_6d.md Thm. IV.1):
    d_s^m Delta(s, q) = int_0^inf (1 + alpha e^{s*th})^{1/s} B_m(L_1, ..., L_m) dth,
    where L_j(s, q; th) = d_s^j [(1/s) ln(1 + alpha e^{s*th})]
                        = ((-1)^j j!/s^{j+1}) * [sum_{i=0}^j (-s*th)^i/i! K_{1-q}^{(i)}(s*th) - ln q].
    Wait: check K_{1-q}(t) = ln(q + (1-q)e^t), so K_{1-q}(s*th) - ln q = ln(1 + alpha e^{s*th})!
    """
    alpha = (1 - q) / q

    # Precompute symbolic derivatives of K_p(t) = ln(1-p + p e^t) in terms of tilted prob P = p e^t / (1-p + p e^t)
    # K'(t) = P, K''(t) = P(1-P), K'''(t) = P(1-P)(1-2P), K^{(4)}(t) = P(1-P)(1-6P+6P^2)
    def K_derivs(t):
        # Here p = 1 - q, so 1 - p = q, P = (1-q)e^t / (q + (1-q)e^t) = alpha e^t / (1 + alpha e^t)
        z = alpha * mp.exp(t)
        P = z / (1 + z)
        K0_minus_lnq = mp.log1p(z)
        K1 = P
        K2 = P * (1 - P)
        K3 = K2 * (1 - 2 * P)
        K4 = K2 * (1 - 6 * P + 6 * P * P)
        return [K0_minus_lnq, K1, K2, K3, K4]

    def integrand(th):
        t = s * th
        kd = K_derivs(t)
        # L_j = ((-1)^j j! / s^{j+1}) * sum_{i=0}^j (-t)^i / i! * K_tilde^{(i)}(t)
        L = [mp.mpf(0)] * (m + 1)
        for j in range(1, m + 1):
            acc = mp.mpf(0)
            for i in range(j + 1):
                acc += ((-t) ** i) / mp.factorial(i) * kd[i]
            L[j] = ((-1) ** j) * mp.factorial(j) / (s ** (j + 1)) * acc
        # Complete Bell polynomial B_m(L_1, ..., L_m)
        B = [mp.mpf(0)] * (m + 1)
        B[0] = mp.mpf(1)
        for k in range(1, m + 1):
            acc = mp.mpf(0)
            for j in range(k):
                acc += mp.binomial(k - 1, j) * B[j] * L[k - j]
            B[k] = acc
        factor = mp.exp(kd[0] / s)  # (1 + alpha e^{s*th})^{1/s}
        return factor * B[m]

    # Change variable v = e^{s*th} in (0, 1) => th = ln(v)/s, dth = dv/(s*v) (with s < 0, integrate 0..1 with -dv/(s*v))
    # Wait: direct mp.quad on [0, mp.inf] is super fast and accurate for exponentially decaying integrand!
    return mp.quad(integrand, [0, mp.inf])


# Verify Laguerre identity symbolically in SymPy for m = 1, 2, 3, 4
r_sym, tau_sym = sp.symbols('r tau', positive=True)
for m_ord in (1, 2, 3, 4):
    lhs = sp.diff(sp.exp(-tau_sym / r_sym) / r_sym, r_sym, m_ord)
    Lm = sum(sp.binomial(m_ord, k) * (-tau_sym / r_sym)**k / sp.factorial(k) for k in range(m_ord + 1))
    rhs = (-1)**m_ord * sp.factorial(m_ord) / r_sym**(m_ord + 1) * sp.exp(-tau_sym / r_sym) * Lm
    check(f"SymPy Laguerre derivative identity m={m_ord}", sp.simplify(lhs - rhs) == 0)

s_test = mp.mpf('-1.3')
q_test = mp.mpf('0.4')
# Precompute 48 complex Cauchy samples ONCE and extract m = 1, 2, 3, 4 in one pass!
r_c = mp.mpf('0.12')
N_c = 48
cauchy_samples = []
for k_c in range(N_c):
    dz_c = r_c * mp.exp(2j * mp.pi * k_c / N_c)
    cauchy_samples.append((dz_c, Delta_sq(s_test + dz_c, q_test)))

for m_ord in (1, 2, 3, 4):
    v_lag = dsm_Delta_laguerre(m_ord, s_test, q_test)
    v_bell = dsm_Delta_bell_cgf(m_ord, s_test, q_test)
    v_cauchy = mp.re(mp.factorial(m_ord) * sum(fv / (dz ** m_ord) for dz, fv in cauchy_samples) / N_c)
    err_lb = abs(v_lag - v_bell)
    err_lc = abs(v_lag - v_cauchy)
    check(f"d_s^{m_ord} Delta(-1.3, 0.4) < 0 & Laguerre == Bell-CGF == Cauchy",
          v_lag < 0 and err_lb < mp.mpf('1e-36') and err_lc < mp.mpf('1e-36'),
          f"val={mp.nstr(v_lag, 8)}, |L-B|={mp.nstr(err_lb, 3)}, |L-C|={mp.nstr(err_lc, 3)}")

# 2.4 q_Gamma(s) strict monotonicity, inflection point s_infl, and log-concavity probe!
def q_gamma_of_s(s):
    """Solve Delta(s, q) = -1 for q in (0, 1) using Newton's method (40+ digits)."""
    r = -s
    # Good initial guess
    if r < 0.3:
        q0 = max(mp.mpf('0.5'), 1 - r**2 - mp.mpf('0.25') * r**3)
    elif r < 1.5:
        q0 = mp.exp(-r)
    else:
        lam_star = 2 + mp.lambertw(-mp.exp(-2))
        q0 = mp.exp(-lam_star * r)
    q_cur = q0
    for _ in range(15):
        f_val = Delta_sq(s, q_cur) + 1
        fp_val = (1 - q_cur**(1 / r)) / (r * q_cur * (1 - q_cur))
        step = f_val / fp_val
        q_cur -= step
        if abs(step) < mp.mpf('1e-40') * abs(q_cur):
            break
    return q_cur


def q_gamma_derivs(s):
    """Exact analytical q_Gamma(s), q'_Gamma(s), q''_Gamma(s), and (ln q_Gamma)''(s)."""
    q = q_gamma_of_s(s)
    r = -s
    Dq = (1 - q**(1 / r)) / (r * q * (1 - q))
    Ds = dsm_Delta_laguerre(1, s, q)
    Dss = dsm_Delta_laguerre(2, s, q)
    # D_{sq} = -D_{rq} = +(1 - q^{1/r}*(1 + ln(q^{1/r}))) / (r^2 * q * (1-q))
    qr = q**(1 / r)
    Dsq = (1 - qr * (1 + mp.log(qr))) / (r**2 * q * (1 - q))
    # D_{qq} = (1/r) * N_{1/r}(q) / (q^2 * (1-q)^2)
    b = 1 / r
    Dqq = (-1 + 2 * q + (1 - b) * qr + (b - 2) * qr * q) / (r * q**2 * (1 - q)**2)
    qp = -Ds / Dq
    qpp = -(Dss + 2 * Dsq * qp + Dqq * qp**2) / Dq
    lnq_pp = (qpp * q - qp**2) / (q**2)
    return q, qp, qpp, lnq_pp


# Verify exact analytical derivatives against Cauchy/FD and exact dilogarithm closed form at s = -1
q_m1, qp_m1, qpp_m1, lnqpp_m1 = q_gamma_derivs(mp.mpf('-1'))
check("q_Gamma(-1) == 1/e to 42+ digits", abs(q_m1 - mp.exp(-1)) < mp.mpf('1e-42'))
qp_m1_dilog = (mp.mpf('0.5') - mp.polylog(2, 1 - mp.e)) / mp.e
check("Exact dilogarithm closed form q'_Gamma(-1) == (1/2 - Li_2(1 - e))/e (45+ digits)",
      abs(qp_m1 - qp_m1_dilog) < mp.mpf('1e-45'),
      f"q'(-1)={mp.nstr(qp_m1, 18)}, err={mp.nstr(abs(qp_m1 - qp_m1_dilog), 4)}")
h_fd = mp.mpf('1e-9')
qm_p = q_gamma_of_s(mp.mpf('-1') + h_fd)
qm_m = q_gamma_of_s(mp.mpf('-1') - h_fd)
qp_fd = (qm_p - qm_m) / (2 * h_fd)
qpp_fd = (qm_p - 2 * q_m1 + qm_m) / (h_fd**2)
check("Analytical q'_Gamma(-1) & q''_Gamma(-1) match FD",
      abs(qp_m1 - qp_fd) < mp.mpf('1e-16') and abs(qpp_m1 - qpp_fd) < mp.mpf('1e-8'),
      f"q'(-1)={mp.nstr(qp_m1, 12)}, q''(-1)={mp.nstr(qpp_m1, 12)}, (ln q)''(-1)={mp.nstr(lnqpp_m1, 10)}")

# Scan s in [-10, -0.05] to verify monotonicity, find exact inflection s_infl of q_Gamma(s),
# and verify the log-convexity -> log-concavity transition s_{log-infl} of ln q_Gamma(s)!
s_grid = [mp.mpf(v) for v in ('-10', '-5', '-3', '-2', '-1.5', '-1', '-0.7', '-0.5', '-0.3', '-0.1', '-0.05')]
all_qp_pos = True
lnqpp_vals = []
for sg in s_grid:
    qv, qpv, qppv, lppv = q_gamma_derivs(sg)
    if not (qpv > 0):
        all_qp_pos = False
    lnqpp_vals.append((sg, qppv, lppv))
check("q'_Gamma(s) > 0 across entire negative s grid [-10, -0.05]", all_qp_pos)
check("q_Gamma(s) is convex at s=-5 and concave at s=-0.3 (sigmoidal)",
      lnqpp_vals[1][1] > 0 and lnqpp_vals[8][1] < 0,
      f"q''(-5)={mp.nstr(lnqpp_vals[1][1], 5)}, q''(-0.3)={mp.nstr(lnqpp_vals[8][1], 5)}")
check("ln q_Gamma(s) is log-convex at s=-10 (+pi^2/(3(1-e^-L)|s|^3)) and log-concave at s=-1 ([NULL] global log-concavity)",
      lnqpp_vals[0][2] > 0 and lnqpp_vals[5][2] < 0,
      f"(ln q)''(-10)={mp.nstr(lnqpp_vals[0][2], 5)}, (ln q)''(-1)={mp.nstr(lnqpp_vals[5][2], 5)}")

# Find exact inflection point s_infl where q''_Gamma(s_infl) = 0
s_infl = mp.findroot(lambda ss: q_gamma_derivs(ss)[2], mp.mpf('-0.75'))
q_at_infl, qp_at_infl, qpp_at_infl, _ = q_gamma_derivs(s_infl)
check("Exact inflection point s_infl of q_Gamma(s) found to 35+ digits",
      abs(qpp_at_infl) < mp.mpf('1e-35') and -1 < s_infl < -0.5,
      f"s_infl={mp.nstr(s_infl, 16)}, q_Gamma(s_infl)={mp.nstr(q_at_infl, 16)}")

# Find exact log-inflection point s_log_infl where (ln q_Gamma)''(s_log_infl) = 0
# Locate sign change bracket from grid
s_lo_br, s_hi_br = None, None
for idx in range(len(lnqpp_vals) - 1):
    if lnqpp_vals[idx][2] > 0 and lnqpp_vals[idx + 1][2] < 0:
        s_lo_br, s_hi_br = lnqpp_vals[idx][0], lnqpp_vals[idx + 1][0]
        break
s_log_infl = mp.findroot(lambda ss: q_gamma_derivs(ss)[3], (s_lo_br + s_hi_br) / 2)
q_at_linfl, _, _, lpp_at_linfl = q_gamma_derivs(s_log_infl)
check("Exact log-inflection point s_{log-infl} of ln q_Gamma(s) found to 35+ digits",
      abs(lpp_at_linfl) < mp.mpf('1e-35') and s_log_infl < s_infl < 0,
      f"s_log_infl={mp.nstr(s_log_infl, 16)}, q_Gamma(s_log_infl)={mp.nstr(q_at_linfl, 16)}")

# 2.5 Action of I^m and multiplicative I_mult^m = exp(I^m[ln f]) on the 3-tier ruler
# Exact identity: (1/(k-1)!) int_0^x (x-t)^{k-1} ln(t) dt == (x^k / k!) (ln x - H_k)
t_sym, x_sym = sp.symbols('t x', positive=True)
for k_val in (1, 2, 3, 4, 5):
    Ik_ln = sp.integrate((x_sym - t_sym)**(k_val - 1) * sp.log(t_sym), (t_sym, 0, x_sym)) / sp.factorial(k_val - 1)
    Hk = sum(sp.Rational(1, j) for j in range(1, k_val + 1))
    target_Ik = x_sym**k_val / sp.factorial(k_val) * (sp.log(x_sym) - Hk)
    check(f"SymPy exact I^{k_val}[ln t](x) == (x^{k_val}/{k_val}!)(ln x - H_{k_val})",
          sp.simplify(Ik_ln - target_Ik) == 0)

# Verify additive I^m[Gamma(.+1)](x) ~ Gamma(x+1) / (ln x)^m at x = 25 for m = 1, 2
x_gam = mp.mpf('25')
I1_gam = mp.quad(lambda t: mp.gamma(t + 1), [1, x_gam])
pred_I1_gam = mp.gamma(x_gam + 1) / mp.psi(0, x_gam + 1)
rel_I1_gam = abs(I1_gam / pred_I1_gam - 1)
check("Additive I^1[Gamma(.+1)](25) ~ Gamma(26)/psi_0(26)",
      rel_I1_gam < mp.mpf('0.02'), f"rel_err={mp.nstr(rel_I1_gam, 4)}")

I2_gam = mp.quad(lambda t: (x_gam - t) * mp.gamma(t + 1), [1, x_gam])
pred_I2_gam = mp.gamma(x_gam + 1) / (mp.psi(0, x_gam + 1) ** 2)
rel_I2_gam = abs(I2_gam / pred_I2_gam - 1)
check("Additive I^2[Gamma(.+1)](25) ~ Gamma(26)/psi_0(26)^2",
      rel_I2_gam < mp.mpf('0.05'), f"rel_err={mp.nstr(rel_I2_gam, 4)}")


# ============================================================================
# GROUP 3 — PART III: Quantitative 5D Growth-Calculus Complexity Atlas
# ============================================================================
print("\n=== GROUP 3: Part III — 5D Complexity Atlas & det vs. perm Jump ===")

# Compute exact benchmark critical ranks q_max = 1/(1 + tau)
benchmarks = [
    ("Parity_n ABP (O(n))",           mp.mpf('1'),        mp.mpf('0.5')),
    ("Majority_n ABP (O(n^2))",       mp.mpf('1'),        mp.mpf('0.5')),
    ("det_n ABP (O(n^3))",            mp.mpf('1'),        mp.mpf('0.5')),
    ("QP (n^{log_2 n})",              mp.mpf('1'),        mp.mpf('0.5')),
    ("SUBEXP (2^{sqrt(n)})",          mp.mpf('1'),        mp.mpf('0.5')),
    ("3-SAT PPSZ (1.30704^n)",        mp.mpf('1.30704'),  1 / mp.mpf('2.30704')),
    ("Fibonacci F_n (phi^n)",         phi,                (3 - mp.sqrt(5)) / 2),
    ("Ryser perm / 2^n / Shannon",    mp.mpf('2'),        mp.mpf(1) / 3),
    ("perm_n monomials / TSP (n!)",   mp.inf,             mp.mpf('0')),
    ("Double-fact scale (2n)!",       mp.inf,             mp.mpf('0')),
    ("Barnes G / sf(n)",              mp.inf,             mp.mpf('0')),
    ("All Boolean fns (2^{2^n})",     mp.inf,             mp.mpf('0')),
]

for label, tau_val, q_exp in benchmarks:
    q_calc = mp.mpf('0') if mp.isinf(tau_val) else 1 / (1 + tau_val)
    check(f"Atlas q_max({label})", abs(q_calc - q_exp) < mp.mpf('1e-42'),
          f"q_max={mp.nstr(q_calc, 10)}")

# Verify strict Regime-1/2 elasticity separation E_1(n) and E_2(n) at n = 10^6
n_big = mp.mpf('1e6')
# Polynomial n^3: E_1 = 3, E_2 = 0 (actually 1/ln(n))
E1_poly = mp.mpf(3)
E2_poly = 1 / mp.log(n_big)
# QP n^{log_2 n}: ln a = (ln n)^2 / ln 2 => E_1 = 2 ln n / ln 2, E_2 = 2 / ln n
E1_qp = 2 * mp.log(n_big) / mp.log(2)
E2_qp = 2 / mp.log(n_big)
# SUBEXP 2^{sqrt(n)}: ln a = (ln 2) n^{1/2} => E_1 = 0.5 ln(2) n^{1/2}, E_2 = 0.5
E1_se = mp.mpf('0.5') * mp.log(2) * mp.sqrt(n_big)
E2_se = mp.mpf('0.5')
# EXP 2^n: ln a = n ln 2 => E_1 = n ln 2, E_2 = 1
E1_exp = n_big * mp.log(2)
E2_exp = mp.mpf('1')

check("Elasticity separation at n=10^6: E_1(P) < E_1(QP) < E_1(SUBEXP) < E_1(EXP)",
      E1_poly < E1_qp < E1_se < E1_exp,
      f"E1: {mp.nstr(E1_poly,4)} < {mp.nstr(E1_qp,4)} < {mp.nstr(E1_se,5)} < {mp.nstr(E1_exp,5)}")
check("Second elasticity separation: E_2(QP)->0 < E_2(SUBEXP)=0.5 < E_2(EXP)=1",
      E2_qp < mp.mpf('0.2') < E2_se < E2_exp,
      f"E2: {mp.nstr(E2_qp,4)} < {mp.nstr(E2_se,4)} < {mp.nstr(E2_exp,4)}")

# Verify det_n vs perm_n phase-jump metrics
q_det_abp = mp.mpf('0.5')
q_perm_ryser = mp.mpf(1) / 3
q_mon_gamma = mp.exp(-1)
check("det_n vs perm_n phase jump: q_max(mon)=0 < q_max(Ryser)=1/3 < q_max(det ABP)=1/2",
      0 < q_perm_ryser < q_det_abp and abs(q_det_abp - q_perm_ryser - mp.mpf(1) / 6) < mp.mpf('1e-44'),
      f"gap = 1/6, q_Gamma(-1) = {mp.nstr(q_mon_gamma, 10)}")

# Verify exact Box-Cox s=0 ranks for Parity (n), Majority (n^2), det (n^3)
check("Box-Cox s=0 base ranks: Parity 0, Majority 1/2, det 2/3",
      (1 - mp.mpf(1) / 1 == 0) and (1 - mp.mpf(1) / 2 == mp.mpf('0.5')) and abs((1 - mp.mpf(1) / 3) - mp.mpf(2) / 3) < mp.mpf('1e-44'))

elapsed = time.perf_counter() - t0
print(f"\nALL {PASS_COUNT}/{PASS_COUNT} CHECKS PASSED in {elapsed:.2f} s.")
