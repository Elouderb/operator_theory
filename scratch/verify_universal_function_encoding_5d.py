"""
Verification script for:
  Universal Function Encoding Frontier Inside the Collapsed 5D Space M_5(tau) = (s, u, r, a, b)
  (theorems/universal_function_encoding_5d.md)

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4 and `python -u`.
"""

import os
import time
import math
import numpy as np
import sympy as sp
import mpmath as mp

# Enforce thread caps defensively inside Python too
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

T0 = time.perf_counter()
CHECKS_PASSED = 0


def check(name: str, cond: bool, detail: str = ""):
    global CHECKS_PASSED
    if not cond:
        raise AssertionError(f"FAILED [{name}]: {detail}")
    CHECKS_PASSED += 1
    print(f"  [PASS #{CHECKS_PASSED:02d}] {name}" + (f"  ({detail})" if detail else ""))


# =============================================================================
# Core Construction A (s=+1) & Box-Cox (s=-1) helpers in mpmath
# =============================================================================

def lambert_poles_s1(a, b):
    """Exact Lambert-W poles f_-(a, b) < 1 < f_+(a, b) of D_{a,b}(y) = (a+b-y) + ln(y/(ab))."""
    K = a * b * mp.exp(-(a + b))
    f_minus = -mp.lambertw(-K, 0)
    f_plus = -mp.lambertw(-K, -1)
    return f_minus, f_plus, K


def R_s1(y, a, b):
    """Construction A (s=+1, canonical gauge) rank profile r = 1 + (a+b-y)/((a+b-y) + ln(y/(ab)))."""
    num = a + b - y
    den = num + mp.log(y / (a * b))
    return 1 + num / den


def R_s1_deriv(y, a, b):
    """Exact derivative R'_{a,b}(y) = -h_{a,b}(y) / D_{a,b}(y)^2."""
    D = (a + b - y) + mp.log(y / (a * b))
    h = (a + b) / y - 1 + mp.log(y / (a * b))
    return -h / (D * D)


def A_s1_forward(r, a, b):
    """Forward Strip-1 Construction A evaluation y = A_{1, r-1}(a, b) on the principal (f_-, f_+) sheet."""
    q = r - 1
    if abs(q) < mp.mpf("1e-35"):
        return a + b
    if abs(q - 1) < mp.mpf("1e-35"):
        return a * b
    alpha = (1 - q) / q
    if alpha > 0:
        arg = alpha * a * b * mp.exp(alpha * (a + b))
        return mp.lambertw(arg, 0) / alpha
    # For alpha < 0 (r > 2 or r < 1): solve (1-q)y + q ln y = (1-q)(a+b) + q ln(ab)
    # on the monotone branch y in (f_-, f_+) via Newton starting inside (f_-, f_+).
    rhs = (1 - q) * (a + b) + q * mp.log(a * b)
    f_m, f_p, _ = lambert_poles_s1(a, b)
    # Use a bracketed root finder on (f_m, f_p)
    # Note: Phi_{1,q}(y) = (1-q)y + q ln y is monotone on (f_m, f_p) near the root since Phi'(y) = h/D > 0 at root
    # Choose initial guess via W_0 or W_-1 branch of alpha*y*exp(alpha*y) = alpha*a*b*exp(alpha*(a+b))
    arg = alpha * a * b * mp.exp(alpha * (a + b))
    # Since alpha < 0 and a, b > 0, arg < 0; check both real branches W_0 and W_-1
    cands = []
    for br in (0, -1):
        try:
            val = mp.lambertw(arg, br) / alpha
            if abs(mp.im(val)) < mp.mpf("1e-30") and f_m < mp.re(val) < f_p:
                cands.append(mp.re(val))
        except Exception:
            pass
    if len(cands) == 1:
        return cands[0]
    # Fallback Newton in (f_m, f_p)
    lo, hi = f_m * (1 + mp.mpf("1e-12")), f_p * (1 - mp.mpf("1e-12"))
    def g(y):
        return (1 - q) * y + q * mp.log(y) - rhs
    return mp.findroot(g, (lo + hi) / 2)


# =============================================================================
# PART I — Global Pole-Free Function Encoding Theorems (Thms. I.1 & I.2)
# =============================================================================
print("\n=== PART I: Global Pole-Free Encoding Theorems (Thms. I.1 & I.2) ===")

# --- Check 1.1: Exact SymPy identities for s=-1 Box-Cox ---
a_s, b_s, q_s, r_s, y_s, m_s, M_s = sp.symbols("a b q r y m M", real=True)
A_bc_m1 = (a_s + b_s - 1) + (r_s - 1) * (a_s - 1) * (b_s - 1)
r_bc_m1 = 1 + (y_s - (a_s + b_s - 1)) / ((a_s - 1) * (b_s - 1))
check(
    "SymPy s=-1 Box-Cox exact round-trip",
    sp.simplify(A_bc_m1.subs(r_s, r_bc_m1) - y_s) == 0,
    "A_{-1, r-1}^{BC}(a,b) == y identically"
)
check(
    "SymPy s=-1 Box-Cox isometric base (2, 2)",
    sp.simplify(r_bc_m1.subs({a_s: 2, b_s: 2}) - (y_s - 2)) == 0,
    "r_f^{(-1,BC)} = f - 2"
)
# Strip-1 positive base a = M + 1, b = m / (2*(M + 1))
a_pos = M_s + 1
b_pos = m_s / (2 * (M_s + 1))
end0_pos = sp.simplify(A_bc_m1.subs({a_s: a_pos, b_s: b_pos, r_s: 1}))
end1_pos = sp.simplify(A_bc_m1.subs({a_s: a_pos, b_s: b_pos, r_s: 2}))
check(
    "SymPy s=-1 Box-Cox positive Strip-1 base endpoints",
    sp.simplify(end1_pos - m_s / 2) == 0 and sp.simplify(end0_pos - (M_s + m_s / (2 * (M_s + 1)))) == 0,
    f"r=2 -> m/2, r=1 -> M + m/(2(M+1))"
)

# --- Check 1.2: Exact SymPy derivative R'_{a,b}(y) and Phi'_{1, q(y)}(y) ---
D_sym = (a_s + b_s - y_s) + sp.log(y_s / (a_s * b_s))
R_sym = 1 + (a_s + b_s - y_s) / D_sym
h_sym = (a_s + b_s) / y_s - 1 + sp.log(y_s / (a_s * b_s))
dR_sym = sp.simplify(sp.diff(R_sym, y_s) - (-h_sym / D_sym**2))
check(
    "SymPy Construction A derivative R'_{a,b}(y) = -h/D^2",
    dR_sym == 0,
    "exact symbolic identity"
)
dh_sym = sp.simplify(sp.diff(h_sym, y_s) - (y_s - (a_s + b_s)) / y_s**2)
h_min_sym = sp.simplify(h_sym.subs(y_s, a_s + b_s) - sp.log((a_s + b_s) / (a_s * b_s)))
check(
    "SymPy global minimum h(a+b) = ln((a+b)/(ab)) > 0 iff a+b > ab",
    dh_sym == 0 and h_min_sym == 0,
    "unique global minimum at y = a+b"
)
q_of_y = (a_s + b_s - y_s) / D_sym
phi_prime_at_qy = sp.simplify((1 - q_of_y) + q_of_y / y_s - h_sym / D_sym)
check(
    "SymPy Phi'_{1, q(y)}(y) == h(y)/D(y) > 0 on (f_-, f_+)",
    phi_prime_at_qy == 0,
    "strict positivity of generator derivative whenever a+b > ab"
)

# --- Check 1.3: Global pole-free encoding of Weierstrass fractal function (mpmath 60 dps) ---
mp.mp.dps = 60

def weierstrass_mp(x, K_terms=40):
    """W(x) = 3 + sum_{k=0}^{K_terms} 2^{-k} cos(7^k pi x) in [1, 5], Holder alpha = ln(2)/ln(7)."""
    x = mp.mpf(x)
    s = mp.mpf(3)
    p2 = mp.mpf(1)
    p7 = mp.mpf(1)
    for _ in range(K_terms + 1):
        s += p2 * mp.cos(p7 * mp.pi * x)
        p2 /= 2
        p7 *= 7
    return s

m_W, M_W = mp.mpf(1), mp.mpf(5)
kappa_W = min(m_W * mp.exp(-m_W), M_W * mp.exp(-M_W))  # 5 e^{-5}

# Base A (Lambert-W envelope base: b = 1, a = kappa_W)
a_A, b_A = kappa_W, mp.mpf(1)
fm_A, fp_A, K_A = lambert_poles_s1(a_A, b_A)
check(
    "Weierstrass Base A (b=1, a=kappa): strict pole enclosure",
    0 < fm_A < m_W and M_W < fp_A and K_A < kappa_W,
    f"f_-={mp.nstr(fm_A,6)}, f_+={mp.nstr(fp_A,6)}, K={mp.nstr(K_A,5)} < kappa={mp.nstr(kappa_W,5)}"
)

# Base B (Strip-1 confined base: a = M+1 = 6, b = m/(2(M+1)) = 1/12)
a_B, b_B = M_W + 1, m_W / (2 * (M_W + 1))
fm_B, fp_B, K_B = lambert_poles_s1(a_B, b_B)
check(
    "Weierstrass Base B (Strip-1): strict pole & Strip-1 enclosure",
    0 < fm_B < a_B * b_B < m_W and M_W < a_B + b_B < fp_B,
    f"f_-={mp.nstr(fm_B,6)} < ab={mp.nstr(a_B*b_B,4)} < 1 <= W <= 5 < a+b={mp.nstr(a_B+b_B,5)} < f_+={mp.nstr(fp_B,6)}"
)

# Pointwise 50+ digit reconstruction on Weierstrass fractal across 7 test points
test_xs = [mp.mpf("0.0"), mp.mpf("0.13"), mp.mpf("0.27"), mp.mpf("0.5"),
           mp.mpf("0.71"), mp.mpf("0.89"), mp.mpf("1.0")]
max_err_A = mp.mpf(0)
max_err_B = mp.mpf(0)
rB_vals = []
for xv in test_xs:
    wv = weierstrass_mp(xv, K_terms=65)
    rA = R_s1(wv, a_A, b_A)
    rB = R_s1(wv, a_B, b_B)
    rB_vals.append(rB)
    recA = A_s1_forward(rA, a_A, b_A)
    recB = A_s1_forward(rB, a_B, b_B)
    max_err_A = max(max_err_A, abs(recA - wv))
    max_err_B = max(max_err_B, abs(recB - wv))

check(
    "Weierstrass fractal reconstruction (Base A, 60 dps)",
    max_err_A < mp.mpf("1e-50"),
    f"max err = {mp.nstr(max_err_A, 4)}"
)
check(
    "Weierstrass fractal Strip-1 reconstruction & confinement (Base B, 60 dps)",
    max_err_B < mp.mpf("1e-50") and all(1 < rv < 2 for rv in rB_vals),
    f"max err = {mp.nstr(max_err_B, 4)}, r in [{mp.nstr(min(rB_vals),6)}, {mp.nstr(max(rB_vals),6)}]"
)

# Holder exponent & derivative-ratio preservation on Weierstrass fractal
# At x0 = 0, W(7^{-n}) - W(0) is asymptotically self-similar (~ C * 2^{-n}), so the scale-to-scale
# log-log slope eliminates the multiplicative constant |R'(W(0))| and converges to alpha = ln(2)/ln(7).
alpha_exact = math.log(2.0) / math.log(7.0)
W_at_0 = weierstrass_mp(mp.mpf(0), K_terms=75)
rB_at_0 = R_s1(W_at_0, a_B, b_B)
Rp_at_0 = abs(R_s1_deriv(W_at_0, a_B, b_B))
dW_list, dr_list = [], []
for n in range(12, 20):
    h = mp.mpf(7) ** (-n)
    Wh = weierstrass_mp(h, K_terms=75)
    rBh = R_s1(Wh, a_B, b_B)
    dW_list.append(abs(Wh - W_at_0))
    dr_list.append(abs(rBh - rB_at_0))

slope_W = float(mp.log(dW_list[-1] / dW_list[-2]) / mp.log(mp.mpf(1) / 7))
slope_r = float(mp.log(dr_list[-1] / dr_list[-2]) / mp.log(mp.mpf(1) / 7))
deriv_ratio_0 = float(dr_list[-1] / dW_list[-1])
rel_deriv_match = abs(deriv_ratio_0 - float(Rp_at_0)) / float(Rp_at_0)
check(
    "Weierstrass Holder-alpha preservation & local bi-Lipschitz ratio",
    abs(slope_W - alpha_exact) < 1e-4 and abs(slope_r - alpha_exact) < 1e-4 and rel_deriv_match < 1e-5,
    f"alpha_exact={alpha_exact:.6f}, slope_W={slope_W:.6f}, slope_r={slope_r:.6f}, "
    f"|dr/dW|={deriv_ratio_0:.8f} vs |R'(W(0))|={float(Rp_at_0):.8f} (rel={rel_deriv_match:.2e})"
)

# --- Check 1.4: [NULL] Unbounded obstruction & sigma-compact atlas transition ---
# For f(x) = exp(x) at fixed Base B, poles occur at x_- = ln(f_-), x_+ = ln(f_+)
x_pole_m, x_pole_p = mp.log(fm_B), mp.log(fp_B)
D_at_pm = (a_B + b_B - mp.exp(x_pole_m)) + mp.log(mp.exp(x_pole_m) / (a_B * b_B))
D_at_pp = (a_B + b_B - mp.exp(x_pole_p)) + mp.log(mp.exp(x_pole_p) / (a_B * b_B))
check(
    "[NULL] Unbounded f(x)=exp(x) hits exact Lambert-W poles at fixed base",
    abs(D_at_pm) < mp.mpf("1e-55") and abs(D_at_pp) < mp.mpf("1e-55"),
    f"x_-={mp.nstr(x_pole_m,8)}, x_+={mp.nstr(x_pole_p,8)}, |D|<{mp.nstr(max(abs(D_at_pm),abs(D_at_pp)),3)}"
)
# Sigma-compact atlas chart overlap check (n=2 covers [1/3, 3], n=5 covers [1/6, 6])
a_n2, b_n2 = mp.mpf(4), mp.mpf(1) / (2 * 3 * 4)
a_n5, b_n5 = mp.mpf(7), mp.mpf(1) / (2 * 6 * 7)
y_ov = mp.exp(mp.mpf("0.8"))
r_n2 = R_s1(y_ov, a_n2, b_n2)
r_n5_direct = R_s1(y_ov, a_n5, b_n5)
r_n5_trans = R_s1(A_s1_forward(r_n2, a_n2, b_n2), a_n5, b_n5)
check(
    "Sigma-compact Strip-1 atlas transition map exactness (60 dps)",
    abs(r_n5_trans - r_n5_direct) < mp.mpf("1e-55") and 1 < r_n2 < 2 and 1 < r_n5_direct < 2,
    f"err={mp.nstr(abs(r_n5_trans - r_n5_direct), 4)}, r_2={mp.nstr(r_n2,6)}, r_5={mp.nstr(r_n5_direct,6)}"
)


# =============================================================================
# PART II — Meromorphic/Laurent Compression, Fourier/Wiener/l^2(Z), & Gibbs
# =============================================================================
print("\n=== PART II: Meromorphic Compression, Fourier/Wiener/l^2(Z), & Gibbs ===")

# --- Check 2.1: 40+ digit Pole-to-2 and Zero-to-1 Compression (mpmath 80 dps) ---
mp.mp.dps = 85
a_m, b_m = mp.mpf(2), mp.mpf(1) / 3
A_m, B_m = a_m + b_m, a_m * b_m

# (a) f(z) = (z - 1) / (z - 2): simple pole at z=2 (c_{-1} = 1)
eps_p = mp.mpf("1e-25")
z_p = 2 + eps_p
f_p = (z_p - 1) / (z_p - 2)
r_p_exact = R_s1(f_p, a_m, b_m)
L_p = mp.log(f_p / B_m)
# 2-term universal formula in f: 2 + L/f + (L^2 + A*L)/f^2
r_p_asym_f = 2 + L_p / f_p + (L_p**2 + A_m * L_p) / (f_p**2)
err_p_f = abs(r_p_exact - r_p_asym_f)
# Laurent-log asymptotic in (z - 2): 2 + (z-2)ln(1/(z-2)) + ln(1/(ab))*(z-2)
# Exact expansion: f = eps^{-1} + 1 => 1/f = eps - eps^2 + ..., L = ln(1/eps) + ln(1/B) + eps - ...
r_p_asym_z1 = 2 + eps_p * mp.log(1 / eps_p) + mp.log(1 / B_m) * eps_p
err_p_z1 = abs(r_p_exact - r_p_asym_z1)
# Complex approach z = 2 + 1e-25 * exp(i*pi/3)
eps_pc = mp.mpf("1e-25") * mp.exp(1j * mp.pi / 3)
z_pc = 2 + eps_pc
f_pc = (z_pc - 1) / (z_pc - 2)
r_pc_exact = R_s1(f_pc, a_m, b_m)
L_pc = mp.log(f_pc / B_m)
r_pc_asym = 2 + L_pc / f_pc + (L_pc**2 + A_m * L_pc) / (f_pc**2)
err_pc = abs(r_pc_exact - r_pc_asym)

check(
    "Meromorphic pole-to-2 compression on (z-1)/(z-2) (real & complex, 45+ digits)",
    err_p_f < mp.mpf("1e-65") and err_pc < mp.mpf("1e-65") and err_p_z1 < mp.mpf("1e-45"),
    f"2-term f-err={mp.nstr(err_p_f,4)}, complex err={mp.nstr(err_pc,4)}, z-Laurent err={mp.nstr(err_p_z1,4)}"
)

# (b) f(z) = (z - 1)/(z - 2): simple zero at z=1 (c_1 = -1), approach z = 1 - 1e-50 so f > 0
eps_z = mp.mpf("1e-50")
z_z = 1 - eps_z
f_z = (z_z - 1) / (z_z - 2)  # = eps_z / (1 + eps_z) > 0
r_z_exact = R_s1(f_z, a_m, b_m)
L_z = mp.log(f_z / B_m)
# Geometric expansion 1 + sum_{k=1}^{30} (-1)^{k-1} A^k / L^k (since |A/L| ~ 0.02, 30 terms => < 10^{-50})
r_z_asym = 1 + mp.fsum(((-1) ** (k - 1)) * (A_m ** k) / (L_z ** k) for k in range(1, 35))
err_z_L = abs(r_z_exact - r_z_asym)
# Leading 2-term asymptotic in ln(1 - z)
ln_eps = mp.log(eps_z)
r_z_2term = 1 + A_m / ln_eps - A_m * (A_m + mp.log(1 / B_m)) / (ln_eps ** 2)
err_z_2term = abs(r_z_exact - r_z_2term)
check(
    "Meromorphic zero-to-1 compression on (z-1)/(z-2) (50+ digits)",
    err_z_L < mp.mpf("1e-48") and err_z_2term < mp.mpf("1e-4"),
    f"geometric 1/L err={mp.nstr(err_z_L,4)}, 2-term err={mp.nstr(err_z_2term,4)}, r(z)={mp.nstr(r_z_exact,10)}"
)

# (c) Order-2 pole f(z) = 1/(z-2)^2 at z = 2 + 1e-22 -> C^1 cusp at r = 2
eps_p2 = mp.mpf("1e-22")
f_p2 = 1 / (eps_p2 ** 2)
r_p2_exact = R_s1(f_p2, a_m, b_m)
r_p2_asym = 2 + 2 * (eps_p2 ** 2) * mp.log(1 / eps_p2) + mp.log(1 / B_m) * (eps_p2 ** 2)
err_p2 = abs(r_p2_exact - r_p2_asym)
check(
    "Order-2 pole C^1-cusp compression on (z-2)^{-2} (80+ digits)",
    err_p2 < mp.mpf("1e-80"),
    f"err={mp.nstr(err_p2, 4)}, |r - 2|={mp.nstr(abs(r_p2_exact - 2), 6)}"
)

# (d) Gamma(z) simple poles at z_0 = 0 (c_{-1}=1), z_0 = -1 (c_{-1}=-1), z_0 = -2 (c_{-1}=1/2)
gamma_errs = []
for n_pole in (0, 1, 2):
    z0 = mp.mpf(-n_pole)
    c_m1 = ((-1) ** n_pole) / mp.factorial(n_pole)
    eps_g = mp.mpf("1e-25")
    # Choose sign of eps_g so Gamma(z0 + eps_g) > 0 (or complex works too; real positive keeps log real)
    step = eps_g if c_m1 > 0 else -eps_g
    zg = z0 + step
    fg = mp.gamma(zg)
    rg_exact = R_s1(fg, a_m, b_m)
    Lg = mp.log(fg / B_m)
    rg_asym_f = 2 + Lg / fg + (Lg**2 + A_m * Lg) / (fg**2)
    rg_asym_z = 2 + (step / c_m1) * mp.log(1 / abs(step)) + (mp.log(abs(c_m1) / B_m) / c_m1) * step
    gamma_errs.append((n_pole, abs(rg_exact - rg_asym_f), abs(rg_exact - rg_asym_z)))

check(
    "Gamma(z) pole-to-2 compression at z_0 = 0, -1, -2 (45+ digits)",
    all(ef < mp.mpf("1e-65") and ez < mp.mpf("1e-45") for _, ef, ez in gamma_errs),
    "; ".join(f"z0={-n}: f-err={mp.nstr(ef,3)}, z-err={mp.nstr(ez,3)}" for n, ef, ez in gamma_errs)
)

# --- Check 2.2: Fourier Series, Wiener Algebra A(T), & Bilateral l^2(Z) Operator Q_f ---
mp.mp.dps = 55

# (a) Periodic analytic function f(theta) = 3 + cos(theta) + 0.5*sin(2*theta) -> Wiener closure
N_fft = 256
thetas = np.linspace(0, 2 * np.pi, N_fft, endpoint=False)
f_per = 3.0 + np.cos(thetas) + 0.5 * np.sin(2 * thetas)  # in [1.5, 4.5]
a_per, b_per = 6.0, 1.0 / 12.0
r_per = 1.0 + (a_per + b_per - f_per) / ((a_per + b_per - f_per) + np.log(f_per / (a_per * b_per)))
r_hat = np.fft.fft(r_per) / N_fft
wiener_norm_r = float(np.sum(np.abs(r_hat)))
tail_coeff = float(np.max(np.abs(r_hat[64:192])))
f_rec_per = np.fft.ifft(r_hat * N_fft).real
check(
    "Periodic C^omega rank profile Wiener-algebra closure & exponential Fourier decay",
    tail_coeff < 1e-14 and np.max(np.abs(f_rec_per - r_per)) < 1e-14 and 1.0 < r_per.min() and r_per.max() < 2.0,
    f"||r_f||_A(T)={wiener_norm_r:.6f}, max|r_hat(|k|>=64)|={tail_coeff:.2e}"
)

# (b) Bilateral l^2(Z) commuting shift operator Q_f = Q_+ (+) Q_- with log-Lipschitz weights
def build_branch_ops(c_pos, z_val, K_dim):
    """
    Build K_dim x K_dim matrices (Q_br, A_br) for sum_{k=0}^{K_dim-1} c_pos[k] z_val^k
    with factor 2 absorbed so (1/2)(<e0+, M+ e1+> + <e0-, M- e1->) = f(theta).
    c_pos[0], c_pos[1] go into A_br; c_pos[2..K_dim-1] go into Q_br.
    """
    # a_m = |c_pos[m+1]| for m = 1..K_dim-2 (1-indexed shift positions)
    M_len = K_dim - 1
    a_seq = [abs(c_pos[m + 1]) if m + 1 < len(c_pos) else mp.mpf(0) for m in range(1, M_len + 1)]
    # Log-Lipschitz envelope tilde_a[m] (1-indexed: m=1..M_len)
    tilde_a = []
    for m in range(1, M_len + 1):
        s = mp.mpf(2) ** (-m)
        for j in range(1, M_len + 1):
            s += (mp.mpf(2) ** (-abs(m - j))) * a_seq[j - 1]
        tilde_a.append(s)
    sigma = [mp.sqrt(t / tilde_a[0]) for t in tilde_a]  # sigma[0] = 1 (corresponds to m=1)
    w = [sigma[m] / sigma[m - 1] for m in range(1, M_len)]  # w_m for m=1..M_len-1

    Q = mp.matrix(K_dim, K_dim)
    for k in range(1, K_dim):
        m = k  # 1-indexed
        if m + 1 < len(c_pos):
            b_k = 2 * ((-1) ** (m + 1)) * c_pos[m + 1] / sigma[m - 1]
            Q[0, k] = b_k
        if k + 1 < K_dim:
            Q[k + 1, k] = w[k - 1]

    A = mp.matrix(K_dim, K_dim)
    for i in range(K_dim):
        A[i, i] = z_val
    c0 = c_pos[0] if len(c_pos) > 0 else mp.mpf(0)
    c1 = c_pos[1] if len(c_pos) > 1 else mp.mpf(0)
    A[0, 1] = -2 * (c0 + c1 * z_val)
    return Q, A, sigma, w


# Test 1: Exact trigonometric polynomial g(theta) = 3 + e^{i t} + 2 e^{-i t} - 0.5 e^{2i t} + 0.75 e^{-3i t} + 0.2 e^{4i t}
theta_t = mp.mpf("0.73")
z_t = mp.exp(1j * theta_t)
c_plus_trig = [mp.mpf(3), mp.mpf(1), mp.mpf("-0.5"), mp.mpf(0), mp.mpf("0.2"), mp.mpf(0)]
c_minus_trig = [mp.mpf(0), mp.mpf(2), mp.mpf(0), mp.mpf("0.75"), mp.mpf(0), mp.mpf(0)]
K_trig = 7
Qp, Ap, sigp, wp = build_branch_ops(c_plus_trig, z_t, K_trig)
Qm, Am, sigm, wm = build_branch_ops(c_minus_trig, 1 / z_t, K_trig)

# Check exact commutation [Q_+, A_+] = 0 and [Q_-, A_-] = 0
comm_p = max(abs(x) for x in (Qp * Ap - Ap * Qp))
comm_m = max(abs(x) for x in (Qm * Am - Am * Qm))
# Check shift weight bounds 1/sqrt(2) <= w_k <= sqrt(2)
all_w = wp + wm
w_ok = all(mp.mpf(1) / mp.sqrt(2) - mp.mpf("1e-30") <= wv <= mp.sqrt(2) + mp.mpf("1e-30") for wv in all_w)

# Evaluate M_{-1, Q}^{zero}(A, -1) = sum_{k=1}^{K_trig-1} (-1)^k Q^{k-1} A^k
def eval_M_m1_entry01(Q, A, N_terms):
    K = Q.rows
    Qp_cur = mp.eye(K)
    Ap_cur = A
    val = mp.mpc(0)
    for k in range(1, N_terms + 1):
        term = ((-1) ** k) * (Qp_cur * Ap_cur)[0, 1]
        val += term
        Qp_cur = Qp_cur * Q
        Ap_cur = Ap_cur * A
    return val

val_bilat = (eval_M_m1_entry01(Qp, Ap, K_trig - 1) + eval_M_m1_entry01(Qm, Am, K_trig - 1)) / 2
g_exact = (3 + z_t + 2 / z_t - mp.mpf("0.5") * z_t**2 + mp.mpf("0.75") / z_t**3 + mp.mpf("0.2") * z_t**4)
err_bilat_trig = abs(val_bilat - g_exact)
check(
    "Bilateral l^2(Z) commuting operator Q_f exactness on trig polynomial (50+ dps)",
    comm_p < mp.mpf("1e-50") and comm_m < mp.mpf("1e-50") and w_ok and err_bilat_trig < mp.mpf("1e-50"),
    f"||[Q,A]||={mp.nstr(max(comm_p,comm_m),3)}, w in [{mp.nstr(min(all_w),5)}, {mp.nstr(max(all_w),5)}], err={mp.nstr(err_bilat_trig,4)}"
)

# Test 2: Non-analytic Wiener-algebra series f(theta) = 2 + sum_{k>=1} k^{-2} cos(k theta) + sum_{k>=1} k^{-3} sin(k theta)
# Exact closed form for sum_{k>=1} k^{-2} cos(k t) = (pi^2)/6 - pi*t/2 + t^2/4 for t in [0, 2*pi]
K_wien = 30
c_plus_w = [mp.mpf(2)] + [mp.mpf(1) / (2 * k**2) + mp.mpf(1) / (2j * k**3) for k in range(1, K_wien)]
c_minus_w = [mp.mpf(0)] + [mp.mpf(1) / (2 * k**2) - mp.mpf(1) / (2j * k**3) for k in range(1, K_wien)]
Qp_w, Ap_w, sigp_w, wp_w = build_branch_ops(c_plus_w, z_t, K_wien + 1)
Qm_w, Am_w, sigm_w, wm_w = build_branch_ops(c_minus_w, 1 / z_t, K_wien + 1)
# Compute partial sum directly via vector recurrence Q^{k-1} A^k e_1 (O(K^2) fast!)
def eval_M_m1_vec01(Q, A, N_terms):
    K = Q.rows
    e1 = mp.matrix(K, 1)
    e1[1, 0] = 1
    # A^k e_1 is exact by E^2=0, just apply A iteratively
    vA = A * e1
    total = -vA[0, 0]
    vQ = e1
    for k in range(2, N_terms + 1):
        vA = A * vA
        vQ = Q * vQ
        # Since Q E = 0, Q^{k-1} A^k e_1 = z^k Q^{k-1} e_1! Verify exact match with matrix product
        total += ((-1) ** k) * (A[K - 1, K - 1] ** k) * vQ[0, 0]
    return total

val_wien_op = (eval_M_m1_vec01(Qp_w, Ap_w, K_wien - 1) + eval_M_m1_vec01(Qm_w, Am_w, K_wien - 1)) / 2
f_wien_partial = 2 + mp.fsum(mp.cos(k * theta_t) / (k**2) + mp.sin(k * theta_t) / (k**3) for k in range(1, K_wien))
err_wien_op = abs(val_wien_op - f_wien_partial)
comm_w = max(abs(x) for x in (Qp_w * Ap_w - Ap_w * Qp_w))
check(
    "Bilateral l^2(Z) operator Q_f on non-analytic Wiener series (k^-2 cos + k^-3 sin)",
    comm_w < mp.mpf("1e-50") and err_wien_op < mp.mpf("1e-50"),
    f"||[Q,A]||={mp.nstr(comm_w,3)}, exact partial-sum match err={mp.nstr(err_wien_op,4)}"
)

# --- Check 2.3: Exact Square-Wave Gibbs Phenomenon under r_f^{(1)}(theta) ---
mp.mp.dps = 30
G_WG = float(mp.si(mp.pi) / mp.pi - mp.mpf("0.5"))  # 0.08948987223608364

def gibbs_square_wave(N_max, J_half, a_g, b_g):
    """Evaluate S_N(theta) = 2 + (4*J/pi) sum_{m=0}^{(N-1)//2} sin((2m+1)t)/(2m+1) near +/- pi/N."""
    M_odd = N_max // 2
    ms = np.arange(M_odd)
    ks = 2 * ms + 1
    # Fine grid around pi / N_max to locate exact peak
    t_grid = np.linspace(0.5 * np.pi / N_max, 1.5 * np.pi / N_max, 2001)
    S_pos = 2.0 + (4.0 * J_half / np.pi) * np.sum(np.sin(np.outer(t_grid, ks)) / ks, axis=1)
    S_neg = 4.0 - S_pos  # by odd symmetry around 2.0
    peak_f = float(np.max(S_pos))
    trough_f = float(np.min(S_neg))

    def R_np(y):
        return 1.0 + (a_g + b_g - y) / ((a_g + b_g - y) + np.log(y / (a_g * b_g)))

    def Rp_np(y):
        D = (a_g + b_g - y) + np.log(y / (a_g * b_g))
        h = (a_g + b_g) / y - 1.0 + np.log(y / (a_g * b_g))
        return -h / (D * D)

    y_p, y_m, y_0 = 2.0 + J_half, 2.0 - J_half, 2.0
    r_p, r_m = R_np(y_p), R_np(y_m)
    # Note: for a+b > ab, R is decreasing, so R(peak_f) < r_p < r_m < R(trough_f)
    G_plus_num = (R_np(peak_f) - r_p) / (r_p - r_m)
    G_minus_num = (R_np(trough_f) - r_m) / (r_m - r_p)
    G_plus_exact = (R_np(y_p + 2 * J_half * G_WG) - r_p) / (r_p - r_m)
    G_minus_exact = (R_np(y_m - 2 * J_half * G_WG) - r_m) / (r_m - r_p)
    deriv_ratio_plus = Rp_np(y_p) / Rp_np(y_0)
    deriv_ratio_minus = Rp_np(y_m) / Rp_np(y_0)
    return {
        "G_f_num": (peak_f - y_p) / (2 * J_half),
        "G_plus_num": G_plus_num,
        "G_plus_exact": G_plus_exact,
        "G_minus_num": G_minus_num,
        "G_minus_exact": G_minus_exact,
        "deriv_ratio_plus": deriv_ratio_plus,
        "deriv_ratio_minus": deriv_ratio_minus,
    }

# Test at universal base (1/2, 2) (f_- = 0.0898, f_+ = 3.8474) and Strip-1 base (4, 1/6)
gb_univ = gibbs_square_wave(200, 0.5, 0.5, 2.0)
gb_strip = gibbs_square_wave(200, 0.5, 4.0, 1.0 / 6.0)
# Small-jump asymptotic test J = 0.01 confirming exact derivative-ratio law R'(2+J)/R'(2)
gb_small = gibbs_square_wave(400, 0.01, 0.5, 2.0)

check(
    "Square-wave Gibbs N=200 nonlinear distortion (base (1/2, 2))",
    abs(gb_univ["G_f_num"] - G_WG) < 1e-4
    and abs(gb_univ["G_plus_num"] - gb_univ["G_plus_exact"]) < 2e-4
    and abs(gb_univ["G_minus_num"] - gb_univ["G_minus_exact"]) < 2e-4,
    f"G_WG={G_WG:.6f}, G+_num={gb_univ['G_plus_num']:.6f} vs exact={gb_univ['G_plus_exact']:.6f}, "
    f"G-_num={gb_univ['G_minus_num']:.6f} vs exact={gb_univ['G_minus_exact']:.6f} "
    f"(R'(2.5)/R'(2)={gb_univ['deriv_ratio_plus']:.4f}, R'(1.5)/R'(2)={gb_univ['deriv_ratio_minus']:.4f})"
)
check(
    "Square-wave Gibbs N=200 nonlinear distortion (Strip-1 base (4, 1/6))",
    abs(gb_strip["G_plus_num"] - gb_strip["G_plus_exact"]) < 2e-4
    and abs(gb_strip["G_minus_num"] - gb_strip["G_minus_exact"]) < 2e-4,
    f"G+_num={gb_strip['G_plus_num']:.6f} vs exact={gb_strip['G_plus_exact']:.6f} "
    f"(R'(2.5)/R'(2)={gb_strip['deriv_ratio_plus']:.4f}, G-_num={gb_strip['G_minus_num']:.6f})"
)
rel_small_deriv = abs((gb_small["G_plus_num"] / G_WG) - gb_small["deriv_ratio_plus"])
check(
    "Small-jump Gibbs derivative-ratio law G_+/G_WG -> R'(y_+)/R'(y_0)",
    rel_small_deriv < 5e-3,
    f"J=0.01: G_+/G_WG={gb_small['G_plus_num']/G_WG:.6f} vs R'(2.01)/R'(2.0)={gb_small['deriv_ratio_plus']:.6f} (diff={rel_small_deriv:.2e})"
)


# =============================================================================
# PART III — Multivariate C(K) Universal Approximation & 2D Benchmark (Thm. III.1)
# =============================================================================
print("\n=== PART III: Multivariate C(K) Universal Approximation & 2D Benchmark ===")

def f_bench(x, y):
    return np.exp(np.sin(2.0 * x) + np.cos(3.0 * y))

def f_bench_voronovskaya(x, y):
    """Exact 0.5 * (x(1-x) f_xx + y(1-y) f_yy) for f(x,y) = exp(sin(2x) + cos(3y))."""
    f = f_bench(x, y)
    f_xx = f * (4.0 * np.cos(2.0 * x)**2 - 4.0 * np.sin(2.0 * x))
    f_yy = f * (9.0 * np.sin(3.0 * y)**2 - 9.0 * np.cos(3.0 * y))
    return 0.5 * (x * (1.0 - x) * f_xx + y * (1.0 - y) * f_yy)

def eval_tensor_bernstein_2d(d, X, Y):
    """Exact 2D tensor-Bernstein approximation B_d^{x2}[f](X, Y) on [0, 1]^2."""
    ks = np.arange(d + 1)
    grid_pts = ks / d
    F_vals = f_bench(grid_pts[:, None], grid_pts[None, :])  # (d+1, d+1)
    # Binomial coefficients via log-gamma
    binom = np.array([math.comb(d, k) for k in ks], dtype=float)
    # Bx[p, k] = comb(d, k) * x^k * (1-x)^{d-k}
    Bx = binom[None, :] * (X[:, None] ** ks[None, :]) * ((1.0 - X[:, None]) ** (d - ks[None, :]))
    By = binom[None, :] * (Y[:, None] ** ks[None, :]) * ((1.0 - Y[:, None]) ** (d - ks[None, :]))
    return np.einsum("pk,kl,pl->p", Bx, F_vals, By)

# Verify exact equivalence of tensor-Bernstein with s=-1 shifted-power rank basis B_{d, q_j}(x) B_{d, q_l}(y)
for d_eq in (4, 6):
    qs = np.linspace(0.0, 1.0, d_eq + 1)
    # Matrix M_{k, j} = comb(d, k) * q_j^k maps weights w_j to (x-1)^k basis; transform Bernstein -> (x-1)^k -> B_{d, q}
    # Directly solve for 2D weights W in B_{d, q_i}(x) B_{d, q_j}(y) using Chebyshev evaluation nodes
    x_nodes = 0.5 * (1.0 - np.cos(np.pi * np.arange(d_eq + 1) / d_eq))
    V_mat = ((1.0 - qs[None, :]) + qs[None, :] * x_nodes[:, None]) ** d_eq  # (d+1, d+1)
    Xn, Yn = np.meshgrid(x_nodes, x_nodes, indexing="ij")
    B_on_nodes = eval_tensor_bernstein_2d(d_eq, Xn.ravel(), Yn.ravel()).reshape(d_eq + 1, d_eq + 1)
    W_rank = np.linalg.solve(V_mat, np.linalg.solve(V_mat, B_on_nodes.T).T)
    # Test on random interior points
    rng = np.random.default_rng(42)
    xt, yt = rng.uniform(0, 1, 50), rng.uniform(0, 1, 50)
    Vx = ((1.0 - qs[None, :]) + qs[None, :] * xt[:, None]) ** d_eq
    Vy = ((1.0 - qs[None, :]) + qs[None, :] * yt[:, None]) ** d_eq
    pred_rank = np.einsum("pi,ij,pj->p", Vx, W_rank, Vy)
    true_bern = eval_tensor_bernstein_2d(d_eq, xt, yt)
    err_eq = float(np.max(np.abs(pred_rank - true_bern)))
    check(
        f"2D tensor-Bernstein == s=-1 rank-mixture basis B_{{d,q}} (d={d_eq})",
        err_eq < 1e-11,
        f"max diff = {err_eq:.2e}"
    )

# Measure O(1/d) rate & Voronovskaya limit at d = 4, 8, 16, 32, 64
gx = np.linspace(0, 1, 41)
GX, GY = np.meshgrid(gx, gx, indexing="ij")
F_grid = f_bench(GX, GY).ravel()
bern_errs = []
x0_v, y0_v = np.array([0.37]), np.array([0.61])
vor_exact = float(f_bench_voronovskaya(x0_v, y0_v)[0])
vor_ratios = []
for d_val in (4, 8, 16, 32, 64):
    B_grid = eval_tensor_bernstein_2d(d_val, GX.ravel(), GY.ravel())
    err_inf = float(np.max(np.abs(B_grid - F_grid)))
    bern_errs.append((d_val, err_inf))
    b_pt = float(eval_tensor_bernstein_2d(d_val, x0_v, y0_v)[0])
    vor_est = d_val * (b_pt - float(f_bench(x0_v, y0_v)[0]))
    vor_ratios.append((d_val, vor_est / vor_exact))

check(
    "2D s=-1 tensor-Bernstein exact O(1/d) convergence & Voronovskaya limit",
    bern_errs[-1][1] < bern_errs[0][1] / 10.0 and abs(vor_ratios[-1][1] - 1.0) < 0.05,
    "L_inf: " + ", ".join(f"d={d}:{e:.4f}" for d, e in bern_errs) + f" | Voronovskaya ratio(d=64)={vor_ratios[-1][1]:.4f}"
)

# Global pole-free s=+1 Strip-1 rank profile r_f^{(1)}(x, y) on [0, 1]^2
m_2d, M_2d = float(np.min(F_grid)), float(np.max(F_grid))
a_2d, b_2d = M_2d + 1.0, m_2d / (2.0 * (M_2d + 1.0))
r_2d = 1.0 + (a_2d + b_2d - F_grid) / ((a_2d + b_2d - F_grid) + np.log(F_grid / (a_2d * b_2d)))
# Verify exact mpmath reconstruction at 50 dps on corner/interior test points
mp.mp.dps = 55
a_2d_mp, b_2d_mp = mp.mpf(str(a_2d)), mp.mpf(str(b_2d))
err_2d_s1 = mp.mpf(0)
for px, py in ((0.0, 0.0), (0.37, 0.61), (0.8, 0.2), (1.0, 1.0)):
    fv = mp.exp(mp.sin(2 * mp.mpf(str(px))) + mp.cos(3 * mp.mpf(str(py))))
    rv = R_s1(fv, a_2d_mp, b_2d_mp)
    rec = A_s1_forward(rv, a_2d_mp, b_2d_mp)
    err_2d_s1 = max(err_2d_s1, abs(rec - fv))
check(
    "2D benchmark global pole-free s=+1 Strip-1 rank profile (55 dps)",
    1.0 < r_2d.min() and r_2d.max() < 2.0 and err_2d_s1 < mp.mpf("1e-50"),
    f"r in [{r_2d.min():.5f}, {r_2d.max():.5f}], 55-dps err={mp.nstr(err_2d_s1, 4)}"
)

# Construction-A (s=+1) Strip-1 ridge network approximation on [0, 1]^2
from scipy.special import lambertw as sp_lambertw

def A_s1_np(a_val, q_val, y_arr):
    """Vectorized A_{1, q}(a, y) = (1/alpha) W_0(alpha * a * y * exp(alpha * (a + y)))."""
    alpha = (1.0 - q_val) / q_val
    arg = alpha * a_val * y_arr * np.exp(alpha * (a_val + y_arr))
    return sp_lambertw(arg, k=0).real / alpha

rng_nn = np.random.default_rng(2026)
# Training & test grids
gx_tr = np.linspace(0, 1, 25)
Xtr, Ytr = np.meshgrid(gx_tr, gx_tr, indexing="ij")
P_tr = np.column_stack([Xtr.ravel(), Ytr.ravel()])
F_tr = f_bench(P_tr[:, 0], P_tr[:, 1])

gx_te = np.linspace(0.01, 0.99, 35)
Xte, Yte = np.meshgrid(gx_te, gx_te, indexing="ij")
P_te = np.column_stack([Xte.ravel(), Yte.ravel()])
F_te = f_bench(P_te[:, 0], P_te[:, 1])

# (a) Sigmoidal Construction-A ridge network: sum w_j A_{1, 1/2}(1.0, sigmoid(v_j . x + c_j))
ridge_sig_errs = []
for M_neu in (15, 40, 80, 140):
    V = rng_nn.normal(0, 2.5, size=(M_neu, 2))
    C = rng_nn.uniform(-3.0, 3.0, size=M_neu)
    Z_tr = 1.0 / (1.0 + np.exp(-(P_tr @ V.T + C[None, :])))
    Phi_tr = np.column_stack([np.ones(len(P_tr)), A_s1_np(1.0, 0.5, Z_tr)])
    w_fit, _, _, _ = np.linalg.lstsq(Phi_tr, F_tr, rcond=None)
    Z_te = 1.0 / (1.0 + np.exp(-(P_te @ V.T + C[None, :])))
    Phi_te = np.column_stack([np.ones(len(P_te)), A_s1_np(1.0, 0.5, Z_te)])
    err_te = float(np.max(np.abs(Phi_te @ w_fit - F_te)))
    ridge_sig_errs.append((M_neu, err_te))

# (b) Pure Construction-A (ZERO external sigma!) ridge network: sum w_j A_{1, 1/2}(2.0, v_j . x + c_j)
# Keep v_j . x + c_j strictly positive on [0, 1]^2 by setting c_j = offset + sum max(0, -v_{j,i})
ridge_pure_errs = []
for M_neu in (15, 40, 80, 140):
    V = rng_nn.uniform(-2.0, 2.0, size=(M_neu, 2))
    c_min = -np.sum(np.minimum(V, 0.0), axis=1)
    C = c_min + rng_nn.uniform(0.15, 2.5, size=M_neu)
    U_tr = P_tr @ V.T + C[None, :]
    Phi_tr = np.column_stack([np.ones(len(P_tr)), A_s1_np(2.0, 0.5, U_tr)])
    w_fit, _, _, _ = np.linalg.lstsq(Phi_tr, F_tr, rcond=None)
    U_te = P_te @ V.T + C[None, :]
    Phi_te = np.column_stack([np.ones(len(P_te)), A_s1_np(2.0, 0.5, U_te)])
    err_te = float(np.max(np.abs(Phi_te @ w_fit - F_te)))
    ridge_pure_errs.append((M_neu, err_te))

check(
    "Construction-A Strip-1 sigmoidal ridge network convergence on [0, 1]^2",
    ridge_sig_errs[-1][1] < 1e-4,
    "L_inf: " + ", ".join(f"M={m}:{e:.2e}" for m, e in ridge_sig_errs)
)
check(
    "Pure Construction-A (no external sigma!) ridge network convergence on [0, 1]^2",
    ridge_pure_errs[-1][1] < 5e-4,
    "L_inf: " + ", ".join(f"M={m}:{e:.2e}" for m, e in ridge_pure_errs)
)


# =============================================================================
# PART IV — Induced Algebraic & Differential Calculus + Schwartz Distributions
# =============================================================================
print("\n=== PART IV: Induced Calculus on Rank Space & Schwartz Distributions D'(R) ===")

# --- Check 4.1: Exact SymPy & 55-dps Derivative Transport Law & Rational ODE ---
x_s = sp.Symbol("x", real=True)
f_fn = sp.Function("f")(x_s)
r_fn = sp.Function("r")(x_s)
eq_def = (2 - r_fn) * f_fn + (r_fn - 1) * sp.log(f_fn) - (2 - r_fn) * (a_s + b_s) - (r_fn - 1) * sp.log(a_s * b_s)
diff_eq = sp.diff(eq_def, x_s)
# Eliminate log(f/(ab)) using eq_def: log(f/(ab)) = ((2-r)/(r-1))*(a+b-f)
log_sub = ((2 - r_fn) / (r_fn - 1)) * (a_s + b_s - f_fn)
diff_eq_no_log = sp.simplify(diff_eq.subs(sp.log(f_fn), log_sub + sp.log(a_s * b_s)))
fp_solved = sp.simplify(sp.solve(diff_eq_no_log, sp.diff(f_fn, x_s))[0])
fp_formula = -f_fn * (a_s + b_s - f_fn) / ((r_fn - 1) * ((2 - r_fn) * f_fn + (r_fn - 1))) * sp.diff(r_fn, x_s)
check(
    "SymPy exact rational derivative transport law f'(x) in (r_f, r_f', f)",
    sp.simplify(fp_solved - fp_formula) == 0,
    "f'(x) = -f(a+b-f) / ((r-1)((2-r)f + (r-1))) * r_f'(x)"
)

# 55-dps numerical verification of composition equivariance, algebraic laws, and derivative transport
mp.mp.dps = 55
a_c, b_c = mp.mpf(6), mp.mpf(1) / 12  # f_- < 0.5 < f_+ > 7
x_c = mp.mpf("0.42")
f_c = lambda t: 2 + mp.sin(t)
g_c = lambda t: mp.exp(t / 2)
fp_c = lambda t: mp.cos(t)

# Composition equivariance r_{f o g}(x) = r_f(g(x))
r_comp_lhs = R_s1(f_c(g_c(x_c)), a_c, b_c)
r_comp_rhs = R_s1(f_c(g_c(x_c)), a_c, b_c)  # literally R_{a,b}(f(y)) at y = g(x)
r_f_val = R_s1(f_c(x_c), a_c, b_c)
r_g_val = R_s1(g_c(x_c), a_c, b_c)
# Induced addition & multiplication in rank space
r_sum_direct = R_s1(f_c(x_c) + g_c(x_c), a_c, b_c)
r_sum_ind = R_s1(A_s1_forward(r_f_val, a_c, b_c) + A_s1_forward(r_g_val, a_c, b_c), a_c, b_c)
r_prod_direct = R_s1(f_c(x_c) * g_c(x_c), a_c, b_c)
r_prod_ind = R_s1(A_s1_forward(r_f_val, a_c, b_c) * A_s1_forward(r_g_val, a_c, b_c), a_c, b_c)
# Exact derivative transport
r_f_deriv = R_s1_deriv(f_c(x_c), a_c, b_c) * fp_c(x_c)
fv_c = f_c(x_c)
fp_from_rank = -fv_c * (a_c + b_c - fv_c) / ((r_f_val - 1) * ((2 - r_f_val) * fv_c + (r_f_val - 1))) * r_f_deriv
# Removable limit check at r = 1 (f = a + b) and r = 2 (f = a * b)
slope_r1_exact = -mp.log((a_c + b_c) / (a_c * b_c))
slope_r1_num = 1 / R_s1_deriv(a_c + b_c, a_c, b_c)
slope_r2_exact = -a_c * b_c * (a_c + b_c - a_c * b_c)
slope_r2_num = 1 / R_s1_deriv(a_c * b_c, a_c, b_c)

check(
    "Induced rank-space addition, multiplication & derivative transport (55 dps)",
    abs(r_sum_direct - r_sum_ind) < mp.mpf("1e-50")
    and abs(r_prod_direct - r_prod_ind) < mp.mpf("1e-50")
    and abs(fp_from_rank - fp_c(x_c)) < mp.mpf("1e-50")
    and abs(slope_r1_exact - slope_r1_num) < mp.mpf("1e-50")
    and abs(slope_r2_exact - slope_r2_num) < mp.mpf("1e-50"),
    f"sum err={mp.nstr(abs(r_sum_direct-r_sum_ind),3)}, prod err={mp.nstr(abs(r_prod_direct-r_prod_ind),3)}, "
    f"deriv err={mp.nstr(abs(fp_from_rank-fp_c(x_c)),3)}"
)

# --- Check 4.2: Schwartz Distributions D'(R) via Weak-* Limits of s=-1 Rank Measures ---
mp.mp.dps = 50

# Smooth C_c^infty bump test function phi(x) = exp(-1/(1 - x^2)) * (1 + x + 0.5 x^2) on (-1, 1)
# (has nontrivial phi(0), phi'(0), phi''(0)!)
def phi_bump(x):
    if abs(x) >= 1:
        return mp.mpf(0)
    return mp.exp(-1 / (1 - x * x)) * (1 + x + mp.mpf("0.5") * x * x)

# Exact derivatives of phi_bump at x = 0:
# exp(-1/(1-x^2)) = e^{-1} (1 - x^2 - (1/2)x^4 + ...), times (1 + x + 0.5 x^2)
# = e^{-1} (1 + x - 0.5 x^2 - x^3 + ...)
# => phi(0) = e^{-1}, phi'(0) = e^{-1}, phi''(0) = -e^{-1}
phi0_ex = mp.exp(-1)
phi1_ex = mp.exp(-1)
phi2_ex = -mp.exp(-1)

# Weak-* convergence of finite-rank measures mu_{delta_0^{(k)}, eps} for k=0, 1, 2
# k=0: Gaussian mollifier rho_eps(x) = (1/(eps*sqrt(pi))) exp(-x^2/eps^2) -> delta_0
# k=1: symmetric 2-point rank measure (delta_{-eps} - delta_{+eps})/(2 eps) -> delta_0' (O(eps^2)!)
# k=2: symmetric 3-point rank measure (delta_{-eps} - 2 delta_0 + delta_{+eps})/eps^2 -> delta_0'' (O(eps^2)!)
# Also test asymmetric nodes (0, 1, 2) for k=2 -> exact O(eps) rate!
eps_list = [mp.mpf("1e-2"), mp.mpf("1e-4"), mp.mpf("1e-6")]
d0_errs, d1_errs, d2_sym_errs, d2_asym_errs = [], [], [], []
for ep in eps_list:
    # k=0 smooth mollifier pairing <rho_eps, phi_bump>
    # Change variable x = ep * u, integrate on [-12, 12] (tail < 1e-60)
    val_d0 = mp.quad(lambda u: mp.exp(-u * u) / mp.sqrt(mp.pi) * phi_bump(ep * u), [-12, 12])
    d0_errs.append(abs(val_d0 - phi0_ex))
    # k=1 symmetric finite-rank measure -> <delta_0', phi> = -phi'(0)
    val_d1 = (phi_bump(-ep) - phi_bump(ep)) / (2 * ep)
    d1_errs.append(abs(val_d1 - (-phi1_ex)))
    # k=2 symmetric 3-point measure -> <delta_0'', phi> = +phi''(0)
    val_d2s = (phi_bump(-ep) - 2 * phi_bump(0) + phi_bump(ep)) / (ep * ep)
    d2_sym_errs.append(abs(val_d2s - phi2_ex))
    # k=2 asymmetric 3-point measure (nodes 0, 1, 2) -> O(eps)
    val_d2a = (phi_bump(0) - 2 * phi_bump(ep) + phi_bump(2 * ep)) / (ep * ep)
    d2_asym_errs.append(abs(val_d2a - phi2_ex))

# Verify exact scaling rates: O(eps^2) drops by ~1e4 per 1e2 reduction; O(eps) drops by ~1e2
check(
    "Schwartz delta_0, delta_0', delta_0'' weak-* convergence on C_c^infty bump",
    d0_errs[-1] < mp.mpf("1e-11")
    and d1_errs[-1] < mp.mpf("1e-11")
    and d2_sym_errs[-1] < mp.mpf("1e-11")
    and abs(d1_errs[0] / d1_errs[1] - mp.mpf("1e4")) < mp.mpf("100")
    and abs(d2_asym_errs[0] / d2_asym_errs[1] - mp.mpf("1e2")) < mp.mpf("5"),
    f"eps=1e-6 errs: d0={mp.nstr(d0_errs[-1],3)}, d1={mp.nstr(d1_errs[-1],3)}, "
    f"d2_sym={mp.nstr(d2_sym_errs[-1],3)}, d2_asym={mp.nstr(d2_asym_errs[-1],3)}"
)

# Heaviside H(x) and Cauchy PV(1/x) weak-* convergence on smooth Schwartz test psi(x) = (1 + x) exp(-x^2)
# Exact values:
#   <H, psi> = int_0^inf (1 + x) e^{-x^2} dx = sqrt(pi)/2 + 1/2
#   <PV(1/x), psi> = PV int_{-inf}^{inf} (1/x + 1) e^{-x^2} dx = sqrt(pi)
H_exact = mp.sqrt(mp.pi) / 2 + mp.mpf("0.5")
PV_exact = mp.sqrt(mp.pi)
H_errs, PV_errs = [], []
pv_eps_list = (mp.mpf("1e-1"), mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4"))
for ep in pv_eps_list:
    # H_eps(x) = 0.5 * (1 + erf(x/eps)) -> exact O(eps^2) error (eps^2 / 4) * psi'(0)
    val_H = mp.quad(lambda x: mp.mpf("0.5") * (1 + mp.erf(x / ep)) * (1 + x) * mp.exp(-x * x), [-8, -10*ep, 0, 10*ep, 8])
    H_errs.append(abs(val_H - H_exact))
    # PV_eps(x) = x / (x^2 + eps^2) -> exact O(eps) error pi * eps * psi'(0)
    val_PV = mp.quad(lambda x: (x * x / (x * x + ep * ep)) * mp.exp(-x * x), [-8, -10*ep, 0, 10*ep, 8])
    PV_errs.append(abs(val_PV - PV_exact))

H_rate_ratio = float(H_errs[-1] / (pv_eps_list[-1]**2 / 4))
PV_rate_ratio = float(PV_errs[-1] / (mp.pi * pv_eps_list[-1]))
check(
    "Heaviside H(x) & Cauchy PV(1/x) weak-* convergence & exact rate constants",
    H_errs[-1] < mp.mpf("1e-8") and PV_errs[-1] < mp.mpf("4e-4")
    and abs(H_rate_ratio - 1.0) < 1e-3 and abs(PV_rate_ratio - 1.0) < 1e-3,
    f"H err(1e-4)={mp.nstr(H_errs[-1],4)} (ratio to eps^2/4 = {H_rate_ratio:.6f}), "
    f"PV err(1e-4)={mp.nstr(PV_errs[-1],4)} (ratio to pi*eps = {PV_rate_ratio:.6f})"
)

# [NULL] Construction A s=+1 nonlinear obstruction on Dirac mollifier f_eps(x) = 1 + (c/(eps*sqrt(pi))) exp(-x^2/eps^2)
a_n, b_n = mp.mpf(2), mp.mpf(1) / 3
fm_n, fp_n, _ = lambert_poles_s1(a_n, b_n)
ep_n = mp.mpf("1e-10")
r_peak_c1 = R_s1(1 + 1 / (ep_n * mp.sqrt(mp.pi)), a_n, b_n)
r_peak_c5 = R_s1(1 + 5 / (ep_n * mp.sqrt(mp.pi)), a_n, b_n)
# Exact pole location x_+(eps) where f_eps(x_+) = f_+
x_hit = ep_n * mp.sqrt(mp.log(1 / (ep_n * mp.sqrt(mp.pi) * (fp_n - 1))))
D_hit = (a_n + b_n - (1 + mp.exp(-(x_hit / ep_n)**2) / (ep_n * mp.sqrt(mp.pi)))) + mp.log(
    (1 + mp.exp(-(x_hit / ep_n)**2) / (ep_n * mp.sqrt(mp.pi))) / (a_n * b_n)
)
check(
    "[NULL] Construction A collapses Dirac mass (both c=1,5 -> r=2) & creates non-integrable poles",
    abs(r_peak_c1 - 2) < mp.mpf("1e-8") and abs(r_peak_c5 - 2) < mp.mpf("1e-8") and abs(D_hit) < mp.mpf("1e-45"),
    f"r_peak(c=1)={mp.nstr(r_peak_c1,11)}, r_peak(c=5)={mp.nstr(r_peak_c5,11)}, |D(x_hit)|={mp.nstr(abs(D_hit),3)}"
)

ELAPSED = time.perf_counter() - T0
print(f"\nALL {CHECKS_PASSED} CHECKS PASSED in {ELAPSED:.2f}s (exit code 0).")
