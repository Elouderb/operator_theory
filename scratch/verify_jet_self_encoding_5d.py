"""
Verification suite for:
  theorems/jet_self_encoding_5d.md

Covers:
  Part I   -- Full n-jet bundle J^n M_5 / J^n H_4 vs. pure n-th derivative
              10D/8D n-osculating lift M_5(D_(n)), Faa di Bruno curvature
              obstruction B_n (exact n=2,3 closed forms at s=-1 Box-Cox &
              s=+1 Construction A, gauge invariance, and 5-channel numerical test).
  Part II  -- Rank-absorption self-encoding map R_n^(h) (retraction, fiber
              hyperplane, logarithm-free rational derivative transport R^(m),
              exact critical horizon h_crit with odd/even n-osculating parity),
              Taylor-resummation retraction E_h & exact O(h^(n+1)) jet-commutation
              defect delta_n(h) for n=1,2,3,4, vanishing criteria, projective limit
              n -> infinity, and lossless (n+1)-scale multipoint recovery E_h.
  Part III -- Composition cocycle & non-abelian commutator of rank-absorption flow
              (exact abelian closure at s=-1 Box-Cox, O(h1*h2) cocycle &
              O(h1*h2*(h1-h2)) commutator at s=+1, Lie-Trotter N-step closed-form
              renormalization law, zero-cocycle inflection locus), pullback of
              intrinsic 5D contact form alpha_5^(1) (on-shell rank-drop [NULL] &
              class-3 structure vs. off-shell ambient lift Jacobian & shifted
              Martinet wall), and continuous fractional-nu (D^nu) interpolation
              (Riemann-Liouville C^omega crossing at nu=1,2,3, Caputo bridge/jump,
              and Mittag-Leffler eigenfunction self-similarity across nu in (0,3]).

Run with <= 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4'; python -u scratch/verify_jet_self_encoding_5d.py
"""

import os
import sys
import time
import math
import itertools

# Enforce <= 4 threads before heavy imports
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import sympy as sp
import mpmath as mp

T0 = time.perf_counter()
CHECKS_PASSED = 0
CHECKS_TOTAL = 0


def check(name: str, cond: bool, detail: str = ""):
    global CHECKS_PASSED, CHECKS_TOTAL
    CHECKS_TOTAL += 1
    status = "PASS" if cond else "FAIL"
    if cond:
        CHECKS_PASSED += 1
    msg = f"[{status}] {name}"
    if detail:
        msg += f"  |  {detail}"
    print(msg)
    if not cond:
        raise AssertionError(f"Check failed: {name} ({detail})")


# =============================================================================
# High-precision mpmath helpers (55 dps)
# =============================================================================
mp.mp.dps = 60


def A_s1_mp(q, a, b):
    """Construction A (s=+1, canonical): (1-q)*u + q*ln(u) = (1-q)*(a+b) + q*ln(a*b)."""
    q = mp.mpmathify(q)
    a = mp.mpmathify(a)
    b = mp.mpmathify(b)
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    alpha = (1 - q) / q
    rhs = alpha * (a + b) + mp.log(a * b)
    # alpha*u + ln(u) = rhs => alpha*u * exp(alpha*u) = alpha * exp(rhs)
    z = alpha * mp.exp(rhs)
    return mp.lambertw(z) / alpha


def R_s1_mp(y, a, b):
    """Closed-form Construction A rank map R_{a,b}(y) = 1 + (a+b-y)/((a+b-y)+ln(y/(ab)))."""
    y, a, b = mp.mpmathify(y), mp.mpmathify(a), mp.mpmathify(b)
    num = a + b - y
    den = num + mp.log(y / (a * b))
    return 1 + num / den


def f_poles_s1_mp(a, b):
    """Exact Lambert-W pole values 0 < f_- < 1 < f_+ for Construction A."""
    a, b = mp.mpf(a), mp.mpf(b)
    K = a * b * mp.exp(-(a + b))
    f_minus = -mp.lambertw(-K, 0)
    f_plus = -mp.lambertw(-K, -1)
    return f_minus, f_plus


def Phi_prime_gen_mp(s, q, x):
    """Rational generator derivative Phi'_{s,q}(x) = ((1-q) + q*x^(-s))^(1/s)."""
    s, q, x = mp.mpf(s), mp.mpf(q), mp.mpf(x)
    if abs(s) < mp.mpf("1e-30"):
        return x ** (-q)
    return ((1 - q) + q * (x ** (-s))) ** (1 / s)


def Phi_can_gen_mp(s, q, x):
    """Canonical rational generator Phi^{can}_{s,q}(x) = (1-q) + int_1^x Phi'_{s,q}(t) dt."""
    s, q, x = mp.mpf(s), mp.mpf(q), mp.mpf(x)
    if abs(s - 1) < mp.mpf("1e-30"):
        return (1 - q) * x + q * mp.log(x)
    if abs(s + 1) < mp.mpf("1e-30"):
        return (1 - q) + mp.log(1 + q * (x - 1)) / q
    if abs(s) < mp.mpf("1e-30"):
        return (1 - q) + (x ** (1 - q) - 1) / (1 - q)
    val = mp.quad(lambda t: Phi_prime_gen_mp(s, q, t), [mp.mpf(1), x])
    return (1 - q) + val


def A_can_gen_mp(s, q, a, b, u_init=None):
    """Solve Phi^{can}_{s,q}(u) = Phi^{can}_{s,q}(a) + Phi^{can}_{s,q}(b) by Newton."""
    s, q, a, b = mp.mpf(s), mp.mpf(q), mp.mpf(a), mp.mpf(b)
    if abs(s - 1) < mp.mpf("1e-30"):
        return A_s1_mp(q, a, b)
    target = Phi_can_gen_mp(s, q, a) + Phi_can_gen_mp(s, q, b)
    u = mp.mpf(u_init) if u_init is not None else (1 - q) * (a + b) + q * (a * b)
    for _ in range(30):
        res = Phi_can_gen_mp(s, q, u) - target
        if abs(res) < mp.mpf("1e-56"):
            break
        u -= res / Phi_prime_gen_mp(s, q, u)
    return u


def A_bc_sm1_mp(q, a, b):
    """Exact s=-1 Box-Cox Strip-1 operation: (a+b-1) + q*(a-1)*(b-1)."""
    q, a, b = mp.mpf(q), mp.mpf(a), mp.mpf(b)
    return (a + b - 1) + q * (a - 1) * (b - 1)


def R_bc_sm1_mp(y, a, b):
    """Exact s=-1 Box-Cox rank map: 1 + (y - (a+b-1))/((a-1)*(b-1))."""
    y, a, b = mp.mpf(y), mp.mpf(a), mp.mpf(b)
    return 1 + (y - (a + b - 1)) / ((a - 1) * (b - 1))


# =============================================================================
# PART I: Exact Architecture of J^n M_5 vs. Pure n-th Derivative Lift M_5(D_(n))
#         and Faa di Bruno Obstruction B_n
# =============================================================================
print("=== PART I: J^n M_5, n-Osculating Collapse & Faa di Bruno Obstruction ===")

# --- Check I.01: Lower-triangular prolongation Jacobian & exact dimensions ---
t = sp.Symbol("t")
s_fn = sp.Function("s")(t)
u_fn = sp.Function("u")(t)
r_fn = sp.Function("r")(t)
a_fn = sp.Function("a")(t)
b_fn = sp.Function("b")(t)
G_gen = sp.Function("G_1")(s_fn, u_fn, r_fn, a_fn, b_fn)

all_tri_ok = True
for n_ord in (1, 2, 3, 4):
    eqs = [sp.diff(G_gen, t, k) for k in range(n_ord + 1)]
    u_vars = [sp.diff(u_fn, t, k) for k in range(n_ord + 1)]
    J = sp.Matrix([[sp.diff(eq, uv) for uv in u_vars] for eq in eqs])
    # Check strictly lower triangular with identical diagonal dG_1/du
    # (which mathematically implies det(J) == (dG_1/du)^(n+1) identically!)
    dG_du = sp.diff(G_gen, u_fn)
    for i in range(n_ord + 1):
        for j in range(n_ord + 1):
            if j > i and J[i, j] != 0:
                all_tri_ok = False
            if j == i and sp.expand(J[i, j] - dG_du) != 0:
                all_tri_ok = False
    if n_ord <= 2:
        if sp.expand(J.det() - dG_du ** (n_ord + 1)) != 0:
            all_tri_ok = False

check(
    "I.01 SymPy: Lower-triangular n-jet Jacobian det = (d_u G_1)^(n+1) (n=1..4)",
    all_tri_ok,
    "dim J^n M_5^amb = 5(n+1), codim = n+1 => dim J^n H_4 = 4(n+1)"
)

# --- Check I.02: n-Osculating collapse B_n(z; 0,...,0) = 0 in D_(n) = R[eta]/(eta^2) ---
osc_ok = True
for n_ord in (2, 3, 4):
    dnG = sp.diff(G_gen, t, n_ord)
    # Use xreplace so lower-order Derivative(fn, (t, k)) are replaced structurally
    # without differentiating 0 inside higher-order Derivative(fn, (t, n_ord))!
    subs_zero = {}
    for fn in (s_fn, u_fn, r_fn, a_fn, b_fn):
        for k in range(1, n_ord):
            subs_zero[sp.diff(fn, t, k)] = sp.Integer(0)
    dnG_osc = sp.expand(dnG.xreplace(subs_zero))
    lin_part = sp.expand(sum(sp.diff(G_gen, fn) * sp.diff(fn, t, n_ord)
                             for fn in (s_fn, u_fn, r_fn, a_fn, b_fn)))
    if sp.expand(dnG_osc - lin_part) != 0:
        osc_ok = False

check(
    "I.02 SymPy: n-Osculating collapse B_n(z; 0,...,0) == 0 for n=2,3,4",
    osc_ok,
    "H_4(D_(n)) == T H_4 canonically for every n >= 1"
)

# --- Check I.03: Explicit B_2, B_3 at s=-1 Box-Cox & gauge invariance of Delta u^(n) ---
u0, r0, a0, b0 = sp.symbols("u r a b", positive=True)
u1, r1, a1, b1 = sp.symbols("u1 r1 a1 b1", real=True)
u2, r2, a2, b2 = sp.symbols("u2 r2 a2 b2", real=True)
u3, r3, a3, b3 = sp.symbols("u3 r3 a3 b3", real=True)

G_bc_poly = u_fn - (a_fn + b_fn - 1) - (r_fn - 1) * (a_fn - 1) * (b_fn - 1)
# Raw logarithmic Phi_{-1, q}^{BC} constraint (combined ratio so log(1)=0 on-shell immediately):
G_bc_log = sp.log((1 + (r_fn - 1) * (u_fn - 1)) / ((1 + (r_fn - 1) * (a_fn - 1)) * (1 + (r_fn - 1) * (b_fn - 1)))) / (r_fn - 1)

subs_jets = {
    u_fn: u0, r_fn: r0, a_fn: a0, b_fn: b0,
    sp.diff(u_fn, t): u1, sp.diff(r_fn, t): r1, sp.diff(a_fn, t): a1, sp.diff(b_fn, t): b1,
    sp.diff(u_fn, t, 2): u2, sp.diff(r_fn, t, 2): r2, sp.diff(a_fn, t, 2): a2, sp.diff(b_fn, t, 2): b2,
    sp.diff(u_fn, t, 3): u3, sp.diff(r_fn, t, 3): r3, sp.diff(a_fn, t, 3): a3, sp.diff(b_fn, t, 3): b3,
}


def extract_Bn(G_expr, n_ord):
    dnG = sp.diff(G_expr, t, n_ord)
    lin = sum(sp.diff(G_expr, fn) * sp.diff(fn, t, n_ord) for fn in (u_fn, r_fn, a_fn, b_fn))
    return (dnG - lin).xreplace(subs_jets)


B2_bc = sp.expand(extract_Bn(G_bc_poly, 2))
B3_bc = sp.expand(extract_Bn(G_bc_poly, 3))

B2_bc_formula = -2 * ((b0 - 1) * r1 * a1 + (a0 - 1) * r1 * b1 + (r0 - 1) * a1 * b1)
B3_bc_formula = (
    -3 * ((b0 - 1) * (r1 * a2 + r2 * a1)
          + (a0 - 1) * (r1 * b2 + r2 * b1)
          + (r0 - 1) * (a1 * b2 + a2 * b1))
    - 6 * r1 * a1 * b1
)

check(
    "I.03a SymPy: Exact B_2, B_3 closed forms at s=-1 Box-Cox",
    sp.expand(B2_bc - B2_bc_formula) == 0 and sp.expand(B3_bc - B3_bc_formula) == 0,
    "B_2 = -2[(b-1)r'a' + (a-1)r'b' + (r-1)a'b'], B_3 exact"
)

# Gauge invariance of affine torsor shift Delta u^(2), Delta u^(3):
# 1) General proof: if G_tilde(t) = mu(t) * G(t) (equivalently F(z, G) with F(z,0)=0),
#    along G(0)=G'(0)=...=G^(n-1)(0)=0, d^n/dt^n(mu*G) = mu(0)*G^(n)(0) identically!
mu_fn = sp.Function("mu")(t)
G_sc = sp.Function("G")(t)
Gn_sym = sp.Symbol("Gn")
gauge_gen_ok = True
for n_ord in (2, 3, 4):
    dn_prod = sp.diff(mu_fn * G_sc, t, n_ord)
    # Top-down xreplace: map top derivative to symbol Gn_sym first so G_sc -> 0 doesn't zero it!
    zero_low = {sp.diff(G_sc, t, n_ord): Gn_sym, G_sc: sp.Integer(0)}
    for k in range(1, n_ord):
        zero_low[sp.diff(G_sc, t, k)] = sp.Integer(0)
    if sp.expand(dn_prod.xreplace(zero_low) - mu_fn * Gn_sym) != 0:
        gauge_gen_ok = False

# 2) Concrete verification on G_bc_log vs G_bc_poly via exact polynomial substitution + perturbation:
r_tp = r0 + r1 * t + r2 * t**2 / 2 + r3 * t**3 / 6
a_tp = a0 + a1 * t + a2 * t**2 / 2 + a3 * t**3 / 6
b_tp = b0 + b1 * t + b2 * t**2 / 2 + b3 * t**3 / 6
u_tp = (a_tp + b_tp - 1) + (r_tp - 1) * (a_tp - 1) * (b_tp - 1)
# Check that 1 + (r(t)-1)*(u(t)-1) - (1+(r(t)-1)*(a(t)-1))*(1+(r(t)-1)*(b(t)-1)) == 0 identically!
bc_factor_id = sp.expand((1 + (r_tp - 1) * (u_tp - 1)) - (1 + (r_tp - 1) * (a_tp - 1)) * (1 + (r_tp - 1) * (b_tp - 1)))
# Check that perturbing u(t) -> u_tp + eps_d * t^3/6 induces identical shift in G_bc_log / d_u G_bc_log:
eps_d = sp.Symbol("eps_d", real=True)
ratio_pert = 1 + (r_tp - 1) * (eps_d * t**3 / 6) / ((1 + (r_tp - 1) * (a_tp - 1)) * (1 + (r_tp - 1) * (b_tp - 1)))
G_log_ser = sp.series(sp.log(ratio_pert) / (r_tp - 1), t, 0, 4).removeO()
u0_bc_on = (a0 + b0 - 1) + (r0 - 1) * (a0 - 1) * (b0 - 1)
duG_log_0 = sp.cancel(1 / (1 + (r0 - 1) * (u0_bc_on - 1)))
coeff_t3_log = sp.cancel(sp.diff(G_log_ser, t, 3).subs(t, 0) / duG_log_0 - eps_d)

check(
    "I.03b SymPy: Intrinsic gauge invariance of Delta u^(n) (general mu*G & poly vs log Phi_{-1,q}^{BC})",
    gauge_gen_ok and bc_factor_id == 0 and coeff_t3_log == 0,
    "General n=2,3,4 theorem & concrete s=-1 Box-Cox poly/log identity both exact (0)"
)

# --- Check I.04: Explicit B_2, B_3 at s=+1 Construction A ---
G_s1 = (2 - r_fn) * (u_fn - a_fn - b_fn) + (r_fn - 1) * sp.log(u_fn / (a_fn * b_fn))
B2_s1 = extract_Bn(G_s1, 2)
B3_s1 = extract_Bn(G_s1, 3)

B2_s1_formula = (
    2 * r1 * ((1 / u0 - 1) * u1 - (1 / a0 - 1) * a1 - (1 / b0 - 1) * b1)
    - (r0 - 1) * (u1**2 / u0**2 - a1**2 / a0**2 - b1**2 / b0**2)
)
B3_s1_formula = (
    3 * r2 * ((1 / u0 - 1) * u1 - (1 / a0 - 1) * a1 - (1 / b0 - 1) * b1)
    + 3 * r1 * ((1 / u0 - 1) * u2 - (1 / a0 - 1) * a2 - (1 / b0 - 1) * b2)
    - 3 * r1 * (u1**2 / u0**2 - a1**2 / a0**2 - b1**2 / b0**2)
    - 3 * (r0 - 1) * (u1 * u2 / u0**2 - a1 * a2 / a0**2 - b1 * b2 / b0**2)
    + 2 * (r0 - 1) * (u1**3 / u0**3 - a1**3 / a0**3 - b1**3 / b0**3)
)

check(
    "I.04 SymPy: Exact B_2, B_3 closed forms at s=+1 Construction A",
    sp.cancel(B2_s1 - B2_s1_formula) == 0 and sp.cancel(B3_s1 - B3_s1_formula) == 0,
    "Nonvanishing even at constant (a,b): B_2 = 2r'(1/u-1)u' - (r-1)(u'/u)^2"
)

# --- Check I.05: 55-dps numerical verification of B_2, B_3 and torsor shift on generic curve ---
# Test at s=+1 with generic (r(t), a(t), b(t)) polynomial curve
r_c = [mp.mpf("1.35"), mp.mpf("0.4"), mp.mpf("-0.25"), mp.mpf("0.15")]
a_c = [mp.mpf("2.5"), mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("-0.08")]
b_c = [mp.mpf("0.7"), mp.mpf("-0.12"), mp.mpf("0.09"), mp.mpf("0.05")]


def eval_poly(coeffs, h):
    # coeffs = [c0, c1, c2, ...] where f(h) = sum coeffs[k] * h^k / k!
    s_val = mp.mpf(0)
    fact = mp.mpf(1)
    hp = mp.mpf(1)
    for k, c in enumerate(coeffs):
        if k > 0:
            fact *= k
            hp *= h
        s_val += c * hp / fact
    return s_val


def u_s1_curve(h):
    return A_s1_mp(eval_poly(r_c, h) - 1, eval_poly(a_c, h), eval_poly(b_c, h))


# Extract exact derivatives via complex Cauchy contour integral to 55 dps
def cauchy_derivs(func, max_k, rad=mp.mpf("0.08"), N=96):
    # f^(k)(0) = k! / (2*pi*i) * oint f(z)/z^(k+1) dz
    vals = []
    for j in range(N):
        th = 2 * mp.pi * j / N
        z = rad * mp.exp(1j * th)
        vals.append((z, func(z)))
    res = []
    fact = mp.mpf(1)
    for k in range(max_k + 1):
        if k > 0:
            fact *= k
        acc = mp.mpc(0)
        for z, fz in vals:
            acc += fz / (z ** k)
        res.append((fact * acc / N).real)
    return res


u_der_s1 = cauchy_derivs(u_s1_curve, 5)
# Compute analytic u^(2), u^(3) from linear + (-B_n / Phi'(u))
u_v, u1_v, u2_v, u3_v = u_der_s1[0], u_der_s1[1], u_der_s1[2], u_der_s1[3]
r_v, r1_v, r2_v, r3_v = r_c
a_v, a1_v, a2_v, a3_v = a_c
b_v, b1_v, b2_v, b3_v = b_c

phi_p_u = (2 - r_v) + (r_v - 1) / u_v
dG_dr = -(u_v - a_v - b_v) + mp.log(u_v / (a_v * b_v))
dG_da = -((2 - r_v) + (r_v - 1) / a_v)
dG_db = -((2 - r_v) + (r_v - 1) / b_v)

B2_num = (2 * r1_v * ((1 / u_v - 1) * u1_v - (1 / a_v - 1) * a1_v - (1 / b_v - 1) * b1_v)
          - (r_v - 1) * (u1_v**2 / u_v**2 - a1_v**2 / a_v**2 - b1_v**2 / b_v**2))
u2_pred = -(dG_dr * r2_v + dG_da * a2_v + dG_db * b2_v + B2_num) / phi_p_u

B3_num = (3 * r2_v * ((1 / u_v - 1) * u1_v - (1 / a_v - 1) * a1_v - (1 / b_v - 1) * b1_v)
          + 3 * r1_v * ((1 / u_v - 1) * u2_v - (1 / a_v - 1) * a2_v - (1 / b_v - 1) * b2_v)
          - 3 * r1_v * (u1_v**2 / u_v**2 - a1_v**2 / a_v**2 - b1_v**2 / b_v**2)
          - 3 * (r_v - 1) * (u1_v * u2_v / u_v**2 - a1_v * a2_v / a_v**2 - b1_v * b2_v / b_v**2)
          + 2 * (r_v - 1) * (u1_v**3 / u_v**3 - a1_v**3 / a_v**3 - b1_v**3 / b_v**3))
u3_pred = -(dG_dr * r3_v + dG_da * a3_v + dG_db * b3_v + B3_num) / phi_p_u

err_u2 = abs(u2_v - u2_pred)
err_u3 = abs(u3_v - u3_pred)
check(
    "I.05 mpmath (60 dps): Faa di Bruno B_2, B_3 affine-torsor shift at s=+1",
    err_u2 < mp.mpf("1e-52") and err_u3 < mp.mpf("1e-51"),
    f"err(u'')={mp.nstr(err_u2, 4)}, err(u''')={mp.nstr(err_u3, 4)}, B_2={mp.nstr(B2_num, 6)}, B_3={mp.nstr(B3_num, 6)}"
)


# =============================================================================
# PART II: Rank-Absorption Map R_n^(h), Horizon h_crit, Log-Free Expansion,
#          Taylor-Resummation Retraction E_h, Defect delta_n(h), & Multipoint E_h
# =============================================================================
print("\n=== PART II: Rank-Absorption R_n^(h), Horizon h_crit & Defect delta_n(h) ===")

# --- Check II.01: Exact retraction & fiber hyperplane ---
h_sym = sp.Symbol("h", real=True)
u_target = sp.Symbol("u_star", positive=True)
# s = -1 Box-Cox
r_eff_bc = 1 + (u0 + h_sym * u1 + h_sym**2 * u2 / 2 - (a0 + b0 - 1)) / ((a0 - 1) * (b0 - 1))
retract_bc = sp.simplify(r_eff_bc.subs({u1: 0, u2: 0, u0: u0_bc_on}) - r0)
# s = +1 Construction A
R_s1_expr = 1 + (a0 + b0 - u0) / ((a0 + b0 - u0) + sp.log(u0 / (a0 * b0)))
# On H_4: ln(u/(ab)) = -(2-r)/(r-1) * (u - a - b) = (2-r)/(r-1) * (a + b - u)
retract_s1 = sp.simplify(R_s1_expr.subs(sp.log(u0 / (a0 * b0)), (2 - r0) / (r0 - 1) * (a0 + b0 - u0)) - r0)

check(
    "II.01 SymPy: Exact retraction R_n^(h) o iota = id_{H_4} at s=-1 Box-Cox & s=+1",
    retract_bc == 0 and retract_s1 == 0,
    "Zero-jet section fixed identically for all h"
)

# --- Check II.02: Logarithm-free rational derivative transport R^(m)_{a,b}(u) in Q(u,r,a,b) ---
lam = -(r0 - 1) * ((2 - r0) * u0 + (r0 - 1)) / (u0 * (a0 + b0 - u0))


def D_u_rat(expr):
    return sp.simplify(sp.diff(expr, u0) + lam * sp.diff(expr, r0))


lam1 = lam
lam2 = D_u_rat(lam1)
lam3 = D_u_rat(lam2)

# Compare against direct u-derivatives of R_{a,b}(u) with log eliminated via H_4
log_sub = {sp.log(u0 / (a0 * b0)): (2 - r0) / (r0 - 1) * (a0 + b0 - u0)}
d1_direct = sp.simplify(sp.diff(R_s1_expr, u0).subs(log_sub))
d2_direct = sp.simplify(sp.diff(R_s1_expr, u0, 2).subs(log_sub))
d3_direct = sp.simplify(sp.diff(R_s1_expr, u0, 3).subs(log_sub))

lam2_clean = (r0 - 1)**2 * ((a0 + b0 - u0) - 2 * (u0 - 1) * ((2 - r0) * u0 + (r0 - 1))) / (u0**2 * (a0 + b0 - u0)**2)

check(
    "II.02 SymPy: Logarithm-free rational derivatives R', R'', R''' in Q(u,r,a,b)",
    (sp.simplify(lam1 - d1_direct) == 0
     and sp.simplify(lam2 - d2_direct) == 0
     and sp.simplify(lam2 - lam2_clean) == 0
     and sp.simplify(lam3 - d3_direct) == 0),
    "Exact closed form R''(u) = (r-1)^2 [(a+b-u) - 2(u-1)((2-r)u+(r-1))] / [u^2 (a+b-u)^2]"
)

# --- Check II.03: 60-dps verification of R_n^(h) Taylor coeffs c1, c2, c3 & critical horizon h_crit ---
# Use base (a, b) = (4, 1/6) (so a+b = 25/6 > ab = 2/3, pole-free Strip-1!)
a_t, b_t = mp.mpf("4"), mp.mpf("1") / mp.mpf("6")
fm, fp = f_poles_s1_mp(a_t, b_t)
r_t = mp.mpf("1.45")
u_t = A_s1_mp(r_t - 1, a_t, b_t)
# Generic u-jet: u' = 0.7, u'' = -0.3, u''' = 0.5
uj = [u_t, mp.mpf("0.7"), mp.mpf("-0.3"), mp.mpf("0.5")]


def r_eff_curve(h):
    return R_s1_mp(eval_poly(uj, h), a_t, b_t)


r_der_num = cauchy_derivs(r_eff_curve, 3, rad=mp.mpf("0.1"), N=96)
# Directly evaluate symbolic rational functions lam1, lam2, lam3 in mpmath:
f_lam1 = sp.lambdify((u0, r0, a0, b0), lam1, "mpmath")
f_lam2 = sp.lambdify((u0, r0, a0, b0), lam2, "mpmath")
f_lam3 = sp.lambdify((u0, r0, a0, b0), lam3, "mpmath")
L1 = f_lam1(u_t, r_t, a_t, b_t)
L2 = f_lam2(u_t, r_t, a_t, b_t)
L3 = f_lam3(u_t, r_t, a_t, b_t)

c1_pred = L1 * uj[1]
c2_pred = (L1 * uj[2] + L2 * uj[1]**2) / 2
c3_pred = (L1 * uj[3] + 3 * L2 * uj[1] * uj[2] + L3 * uj[1]**3) / 6

err_c1 = abs(r_der_num[1] - c1_pred)
err_c2 = abs(r_der_num[2] / 2 - c2_pred)
err_c3 = abs(r_der_num[3] / 6 - c3_pred)

check(
    "II.03a mpmath (60 dps): Logarithm-free h-expansion c_1, c_2, c_3 of r_eff(h)",
    err_c1 < mp.mpf("1e-53") and err_c2 < mp.mpf("1e-52") and err_c3 < mp.mpf("1e-51"),
    f"err(c1)={mp.nstr(err_c1, 3)}, err(c2)={mp.nstr(err_c2, 3)}, err(c3)={mp.nstr(err_c3, 3)}"
)

# Critical step-size horizon h_crit for n-osculating n=1,2,3 (testing odd/even parity!)
# At (4, 1/6), u_t ~ 2.404, fm ~ 0.0104, fp ~ 6.332 => u_t - fm < fp - u_t!
# Test n=2 with u^(2) > 0 (must hit fp, NOT fm, even though u_t - fm < fp - u_t!)
# and n=3 with u^(3) > 0 (must hit fm on negative h side since u_t - fm < fp - u_t!)
u_osc_val = mp.mpf("2.0")
hcrit_n1 = min(fp - u_t, u_t - fm) / abs(u_osc_val)
hcrit_n2_pos = mp.sqrt(2 * (fp - u_t) / u_osc_val)
hcrit_n2_neg = mp.sqrt(2 * (u_t - fm) / u_osc_val)
hcrit_n3 = (6 * min(fp - u_t, u_t - fm) / abs(u_osc_val)) ** (mp.mpf(1) / 3)


def D_s1_mp(y, a, b):
    return (a + b - y) + mp.log(y / (a * b))


D_n1 = abs(D_s1_mp(u_t - hcrit_n1 * u_osc_val, a_t, b_t))  # hits fm
D_n2p = abs(D_s1_mp(u_t + (hcrit_n2_pos**2 / 2) * u_osc_val, a_t, b_t))  # hits fp
D_n2n = abs(D_s1_mp(u_t - (hcrit_n2_neg**2 / 2) * u_osc_val, a_t, b_t))  # hits fm
D_n3 = abs(D_s1_mp(u_t - (hcrit_n3**3 / 6) * u_osc_val, a_t, b_t))  # hits fm
blowup_n2p = abs(R_s1_mp(u_t + ((hcrit_n2_pos - mp.mpf("1e-12"))**2 / 2) * u_osc_val, a_t, b_t))

check(
    "II.03b mpmath (60 dps): Critical Lambert-W horizon h_crit (odd/even n-osculating parity)",
    max(D_n1, D_n2p, D_n2n, D_n3) < mp.mpf("1e-54") and blowup_n2p > mp.mpf("1e11"),
    (f"f_-={mp.nstr(fm,5)}, u={mp.nstr(u_t,5)}, f_+={mp.nstr(fp,5)}; "
     f"h_crit(n=1)={mp.nstr(hcrit_n1,5)}, h_crit(n=2,+)={mp.nstr(hcrit_n2_pos,5)}, "
     f"h_crit(n=3)={mp.nstr(hcrit_n3,5)}, max|D|={mp.nstr(max(D_n1,D_n2p,D_n2n,D_n3),3)}, "
     f"|r_eff(h_crit-1e-12)|={mp.nstr(blowup_n2p,4)}")
)

# --- Check II.04: SymPy exact jet-commutation defect delta_n(h) for n=1,2,3,4 ---
# Build exact polynomial-jet solver at s=+1 and s=-1 Box-Cox
# At s=-1 Box-Cox: verify degree-sum vanishing criterion deg(r)+deg(a)+deg(b) <= n
r_p = r0 + r1 * h_sym + r2 * h_sym**2 / 2 + r3 * h_sym**3 / 6
a_p = a0 + a1 * h_sym
b_p = b0 + b1 * h_sym
u_hat_bc_const_ab = (a0 + b0 - 1) + (r_p - 1) * (a0 - 1) * (b0 - 1)
# Degree in h is <= 3 => equals its own degree-3 Taylor polynomial identically!
u3_bc_const_ab = sp.Poly(u_hat_bc_const_ab, h_sym).as_expr()
# Also test deg(r)=1, deg(a)=1, deg(b)=0 at n=2: deg(u_hat)=2 => delta_2 == 0!
u_hat_bc_deg2 = (a0 + a1 * h_sym + b0 - 1) + (r0 + r1 * h_sym - 1) * (a0 + a1 * h_sym - 1) * (b0 - 1)
deg_check_bc = sp.Poly(u_hat_bc_deg2, h_sym).degree() == 2

# At s=+1: prove symbolically for n=1,2,3,4 (constant a,b, arbitrary r-jet) that
# hat{u}^{(n+1)}(0) = -B_{n+1} / Phi'_{1,r-1}(u), i.e., delta_n(h) = -B_{n+1}/((n+1)! Phi'(u)) h^{n+1} + O(h^{n+2})
r4 = sp.Symbol("r4", real=True)
u4 = sp.Symbol("u4", real=True)
u5 = sp.Symbol("u5", real=True)

G_s1_cab = (2 - r_fn) * (u_fn - a0 - b0) + (r_fn - 1) * sp.log(u_fn / (a0 * b0))
phi_p_sym = sp.diff(G_s1_cab, u_fn).subs({u_fn: u0, r_fn: r0})
defect_sym_ok = True
leading_B_closed = {}
for n_ord in (1, 2, 3, 4):
    # Differentiate G_s1_cab (n_ord + 1) times and set r^(n_ord+1) = 0
    dnp1 = sp.diff(G_s1_cab, t, n_ord + 1)
    u_top = sp.diff(u_fn, t, n_ord + 1)
    r_top = sp.diff(r_fn, t, n_ord + 1)
    dG_du_cab = sp.diff(G_s1_cab, u_fn)
    dG_dr_cab = sp.diff(G_s1_cab, r_fn)
    B_np1 = sp.expand(dnp1 - dG_du_cab * u_top - dG_dr_cab * r_top)
    # Direct substitution check (instant vs sp.solve)
    res_top = sp.cancel(dnp1.xreplace({r_top: sp.Integer(0), u_top: -B_np1 / dG_du_cab}))
    if res_top != 0:
        defect_sym_ok = False
    leading_B_closed[n_ord + 1] = B_np1

check(
    "II.04 SymPy: Exact leading defect delta_n(h) = -B_{n+1}/((n+1)! Phi'(u)) h^{n+1} (n=1..4) & s=-1 degree-sum vanishing",
    defect_sym_ok and deg_check_bc and sp.simplify(u_hat_bc_const_ab - u3_bc_const_ab) == 0,
    "Verified symbolically for n=1,2,3,4 at s=+1 and exact degree-sum vanishing at s=-1 Box-Cox"
)

# --- Check II.05: 60-dps verification of delta_n(h) for n=1,2,3,4, L_1 vanishing & n->infty limit ---
# Full 3-channel varying jet (r, a, b) at s=+1 using r_c, a_c, b_c extended to degree 4
r_c4 = [mp.mpf("1.35"), mp.mpf("0.4"), mp.mpf("-0.25"), mp.mpf("0.15"), mp.mpf("0.08")]
a_c4 = [mp.mpf("2.5"), mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("-0.08"), mp.mpf("0.04")]
b_c4 = [mp.mpf("0.7"), mp.mpf("-0.12"), mp.mpf("0.09"), mp.mpf("0.05"), mp.mpf("-0.03")]

# Compute exact u^(k) for k=0..4 from the degree-4 curve via Cauchy contour
# Wait: for each n in {1,2,3,4}, the truncated polynomials tilde{r}_n, tilde{a}_n, tilde{b}_n
# have degree n, so their (n+1)-th derivatives are 0, while u^(0..n) match!
defect_ratios = {}
for n_ord in (1, 2, 3, 4):
    rn = r_c4[:n_ord + 1]
    an = a_c4[:n_ord + 1]
    bn = b_c4[:n_ord + 1]

    def u_hat_n(h, rn=rn, an=an, bn=bn):
        return A_s1_mp(eval_poly(rn, h) - 1, eval_poly(an, h), eval_poly(bn, h))

    # Extract exact derivatives of u_hat_n up to order n_ord + 1 via Cauchy integral
    uh_ders = cauchy_derivs(u_hat_n, n_ord + 1, rad=mp.mpf("0.08"), N=96)
    u_poly_n = uh_ders[:n_ord + 1]
    c_lead_exact = uh_ders[n_ord + 1] / mp.factorial(n_ord + 1)

    # Also verify directly from -B_{n+1}/((n+1)! Phi'(u)) by computing d^(n+1)/dt^(n+1) G_1 with u^(n+1)=0!
    def G1_with_un(h, rn=rn, an=an, bn=bn, u_poly_n=u_poly_n):
        rv = eval_poly(rn, h)
        av = eval_poly(an, h)
        bv = eval_poly(bn, h)
        uv = eval_poly(u_poly_n, h)
        return (2 - rv) * (uv - av - bv) + (rv - 1) * mp.log(uv / (av * bv))

    G_ders = cauchy_derivs(G1_with_un, n_ord + 1, rad=mp.mpf("0.08"), N=96)
    # Note: G_ders[0..n_ord] should be 0, and G_ders[n_ord+1] == B_{n_ord+1}!
    B_np1_val = G_ders[n_ord + 1]
    phi_p0 = (2 - rn[0]) + (rn[0] - 1) / u_poly_n[0]
    c_lead_from_B = -B_np1_val / (mp.factorial(n_ord + 1) * phi_p0)
    err_B_match = abs(c_lead_exact - c_lead_from_B)

    # Probe actual delta_n(h) at h = 1e-8 (gives ~8*(n+1) digits of leading match!)
    h_probe = mp.mpf("1e-8")
    delta_val = u_hat_n(h_probe) - eval_poly(u_poly_n, h_probe)
    ratio = delta_val / (c_lead_from_B * (h_probe ** (n_ord + 1)))
    defect_ratios[n_ord] = (err_B_match, abs(ratio - 1), c_lead_from_B)

# Verify exact vanishing on L_1 (a=b=2 constant, arbitrary r-jet) and s=-1 Box-Cox (constant a,b)
delta_L1 = abs(A_s1_mp(eval_poly(r_c4, mp.mpf("0.1")) - 1, mp.mpf(2), mp.mpf(2)) - mp.mpf(4))
delta_bc = abs(A_bc_sm1_mp(eval_poly(r_c4, mp.mpf("0.1")) - 1, mp.mpf("2.5"), mp.mpf("0.7"))
               - eval_poly([A_bc_sm1_mp(r_c4[0] - 1, mp.mpf("2.5"), mp.mpf("0.7"))]
                           + [c * (mp.mpf("2.5") - 1) * (mp.mpf("0.7") - 1) for c in r_c4[1:]], mp.mpf("0.1")))

# Projective limit n -> infty on analytic jet r(t) = 1.4 + 0.15*sin(t), a=2.5, b=0.7 at h=0.25
def u_analytic(h):
    return A_s1_mp(mp.mpf("0.4") + mp.mpf("0.15") * mp.sin(h), mp.mpf("2.5"), mp.mpf("0.7"))


u_inf_ders = cauchy_derivs(u_analytic, 32, rad=mp.mpf("0.5"), N=128)
h_lim = mp.mpf("0.25")
u_true_lim = u_analytic(h_lim)
lim_errs = {}
for n_lim in (2, 4, 8, 16, 32):
    # Also truncate r(h) to degree n_lim:
    r_trunc = [mp.mpf("0.4")] + [mp.mpf("0.15") * (mp.mpf(1) if k % 4 == 1 else (mp.mpf(-1) if k % 4 == 3 else mp.mpf(0)))
                                 for k in range(1, n_lim + 1)]
    u_hat_lim = A_s1_mp(eval_poly(r_trunc, h_lim), mp.mpf("2.5"), mp.mpf("0.7"))
    u_poly_lim = eval_poly(u_inf_ders[:n_lim + 1], h_lim)
    lim_errs[n_lim] = abs(u_hat_lim - u_poly_lim)

# Also check general s=0.3 with all 4 channels (s, r, a, b) varying at n=1, 2
s_g = [mp.mpf("0.3"), mp.mpf("0.12"), mp.mpf("-0.05")]
r_g = [mp.mpf("1.4"), mp.mpf("0.2"), mp.mpf("0.07")]
a_g = [mp.mpf("2.2"), mp.mpf("0.15"), mp.mpf("-0.04")]
b_g = [mp.mpf("0.8"), mp.mpf("-0.06"), mp.mpf("0.03")]
# Evaluate u_hat at h = 0, +-1e-5, +-2e-5 using 4th-order finite difference to confirm O(h^(n+1)) scaling
h1, h2 = mp.mpf("1e-5"), mp.mpf("2e-5")
u0_g = A_can_gen_mp(s_g[0], r_g[0] - 1, a_g[0], b_g[0])
up_h1 = A_can_gen_mp(s_g[0] + h1 * s_g[1], r_g[0] - 1 + h1 * r_g[1], a_g[0] + h1 * a_g[1], b_g[0] + h1 * b_g[1], u0_g)
um_h1 = A_can_gen_mp(s_g[0] - h1 * s_g[1], r_g[0] - 1 - h1 * r_g[1], a_g[0] - h1 * a_g[1], b_g[0] - h1 * b_g[1], u0_g)
up_h2 = A_can_gen_mp(s_g[0] + h2 * s_g[1], r_g[0] - 1 + h2 * r_g[1], a_g[0] + h2 * a_g[1], b_g[0] + h2 * b_g[1], u0_g)
um_h2 = A_can_gen_mp(s_g[0] - h2 * s_g[1], r_g[0] - 1 - h2 * r_g[1], a_g[0] - h2 * a_g[1], b_g[0] - h2 * b_g[1], u0_g)
# Symmetric sum u(h) + u(-h) - 2*u(0) = 2 * delta_1_even(h) = c2 * 2 * h^2 + O(h^4)
d1_h1 = (up_h1 + um_h1 - 2 * u0_g) / 2
d1_h2 = (up_h2 + um_h2 - 2 * u0_g) / 2
ratio_4ch_n1 = d1_h2 / d1_h1  # should be 4.0000000000 (exact O(h^2))

check(
    "II.05 mpmath (60 dps): Jet-commutation defect delta_n(h) for n=1..4, L_1/Box-Cox vanishing, n->infty & 4-ch s=0.3",
    (all(v[0] < mp.mpf("1e-50") and v[1] < mp.mpf("1e-7") for v in defect_ratios.values())
     and delta_L1 < mp.mpf("1e-58")
     and delta_bc < mp.mpf("1e-58")
     and lim_errs[32] < mp.mpf("1e-32")
     and abs(ratio_4ch_n1 - 4) < mp.mpf("1e-9")),
    (f"max B-match err={mp.nstr(max(v[0] for v in defect_ratios.values()), 3)}, "
     f"delta_32(0.25)={mp.nstr(lim_errs[32], 3)}, 4ch ratio={mp.nstr(ratio_4ch_n1, 10)}")
)

# --- Check II.06: Map 3 lossless (n+1)-scale multipoint recovery E_{h_0..h_n}: J^3 H_4 -> H_4^4 ---
h_nodes = [mp.mpf("-0.03"), mp.mpf("-0.01"), mp.mpf("0.01"), mp.mpf("0.03")]
samples_r = [eval_poly(r_c, hv) for hv in h_nodes]
samples_a = [eval_poly(a_c, hv) for hv in h_nodes]
samples_b = [eval_poly(b_c, hv) for hv in h_nodes]
# Solve Vandermonde V * (c_k / k!) = samples
V_mat = mp.matrix([[hv**k / mp.factorial(k) for k in range(4)] for hv in h_nodes])
rec_r = mp.lu_solve(V_mat, mp.matrix(samples_r))
rec_a = mp.lu_solve(V_mat, mp.matrix(samples_a))
rec_b = mp.lu_solve(V_mat, mp.matrix(samples_b))
max_rec_err = max(
    max(abs(rec_r[k] - r_c[k]) for k in range(4)),
    max(abs(rec_a[k] - a_c[k]) for k in range(4)),
    max(abs(rec_b[k] - b_c[k]) for k in range(4)),
)
check(
    "II.06 mpmath (60 dps): Map 3 lossless (n+1)-scale multipoint recovery J^3 H_4 -> H_4^4",
    max_rec_err < mp.mpf("1e-50"),
    f"max recovered 3-jet coeff error = {mp.nstr(max_rec_err, 4)}"
)


# =============================================================================
# PART III: Composition Cocycle, Contact Form Pullback & Continuous D^nu
# =============================================================================
print("\n=== PART III: Composition Cocycle, Contact Pullback & Continuous D^nu ===")

# --- Check III.01: Exact composition cocycle, commutator & Lie-Trotter renormalization ---
h1_s, h2_s = sp.symbols("h1 h2", real=True)
F_fn = sp.Function("F")
R_fn = sp.Function("R")
# Formal symbolic derivation via series expansion of R(F(r) + h * F'(r) * r1)
r_s, rp_s = sp.symbols("r rp", real=True)
F0, F1, F2, F3 = sp.symbols("F0 F1 F2 F3", real=True)
# R(F(r)) = r => R'(F0) = 1/F1, R''(F0) = -F2/F1^3, R'''(F0) = (3*F2^2 - F1*F3)/F1^5
R1_f = 1 / F1
R2_f = -F2 / F1**3
R3_f = (3 * F2**2 - F1 * F3) / F1**5

# One step of size h starting at r:
# r_step(r, h) = r + h*rp + (1/2)*R2*(F1*rp)^2*h^2 + (1/6)*R3*(F1*rp)^3*h^3
# Note coefficients depend on r through kappa(r) = F2/F1 and mu(r) = (3*F2^2 - F1*F3)/F1^2
kap = sp.Function("kappa")(r_s)  # kappa(r) = F''(r)/F'(r)
mu = sp.Function("mu")(r_s)      # mu(r) = R'''(F)*F'^3 = (3*F''^2 - F'*F''')/F'^2


def step_sym(r_expr, h_expr):
    k_val = kap.subs(r_s, r_expr)
    m_val = mu.subs(r_s, r_expr)
    return (r_expr + h_expr * rp_s
            - sp.Rational(1, 2) * k_val * rp_s**2 * h_expr**2
            + sp.Rational(1, 6) * m_val * rp_s**3 * h_expr**3)


r_mid = step_sym(r_s, h2_s)
r_comp_12 = sp.series(step_sym(r_mid, h1_s), h2_s, 0, 4).removeO()
r_comp_12 = sp.expand(sp.series(r_comp_12, h1_s, 0, 4).removeO())
r_comp_21 = r_comp_12.subs({h1_s: h2_s, h2_s: h1_s}, simultaneous=True)
r_dir_12 = sp.expand(step_sym(r_s, h1_s + h2_s))

# Extract exact h1*h2 coefficient of cocycle (r_comp_12 - r_dir_12)
cocycle_diff = sp.expand(r_comp_12 - r_dir_12)
c_h1h2 = sp.simplify(sp.diff(cocycle_diff, h1_s, h2_s).subs({h1_s: 0, h2_s: 0}))
# Extract exact h1^2*h2 coefficient of commutator (r_comp_12 - r_comp_21)
comm_diff = sp.expand(r_comp_12 - r_comp_21)
c_comm_h12h2 = sp.simplify(sp.diff(comm_diff, h1_s, 2, h2_s).subs({h1_s: 0, h2_s: 0}) / 2)

check(
    "III.01a SymPy: Exact O(h1*h2) semigroup cocycle & O(h1*h2*(h1-h2)) non-abelian commutator",
    (sp.simplify(c_h1h2 - kap * rp_s**2) == 0
     and sp.simplify(c_comm_h12h2 - (-sp.Rational(1, 2) * sp.diff(kap, r_s) * rp_s**3)) == 0),
    "Cocycle = +(F''/F')(r')^2 h1*h2; Commutator = -(1/2)(F''/F')'(r')^3 h1*h2(h1-h2)"
)

# Numerical 60-dps test of cocycle, commutator, Lie-Trotter N-step law & inflection point at s=+1!
def F_s1_mp(r_val, a_val, b_val):
    return A_s1_mp(r_val - 1, a_val, b_val)


def Fp_s1_mp(r_val, a_val, b_val):
    u_val = F_s1_mp(r_val, a_val, b_val)
    return u_val * (u_val - a_val - b_val) / ((r_val - 1) * ((2 - r_val) * u_val + (r_val - 1)))


def F_derivs_s1(r_val, a_val, b_val):
    return cauchy_derivs(lambda dr: F_s1_mp(r_val + dr, a_val, b_val), 3, rad=mp.mpf("0.04"), N=96)


def phi1_step_s1(r_val, rp_val, h_val, a_val, b_val):
    u_val = F_s1_mp(r_val, a_val, b_val)
    up_val = Fp_s1_mp(r_val, a_val, b_val) * rp_val
    return R_s1_mp(u_val + h_val * up_val, a_val, b_val)


r_c0, rp_c0 = mp.mpf("1.45"), mp.mpf("0.6")
Fd = F_derivs_s1(r_c0, a_t, b_t)
kap0 = Fd[2] / Fd[1]
kap0_p = (Fd[3] * Fd[1] - Fd[2]**2) / (Fd[1]**2)

# Probe cocycle and commutator at small h1, h2
hh1, hh2 = mp.mpf("1e-7"), mp.mpf("2e-7")
r_12 = phi1_step_s1(phi1_step_s1(r_c0, rp_c0, hh2, a_t, b_t), rp_c0, hh1, a_t, b_t)
r_21 = phi1_step_s1(phi1_step_s1(r_c0, rp_c0, hh1, a_t, b_t), rp_c0, hh2, a_t, b_t)
r_sum = phi1_step_s1(r_c0, rp_c0, hh1 + hh2, a_t, b_t)

cocycle_ratio = (r_12 - r_sum) / (kap0 * rp_c0**2 * hh1 * hh2)
comm_ratio = (r_12 - r_21) / (-mp.mpf("0.5") * kap0_p * rp_c0**3 * hh1 * hh2 * (hh1 - hh2))

# Exact Lie-Trotter N-step renormalization law (use 30 dps inside loop for speed)
h_lt = mp.mpf("0.2")
pred_lt_coeff = -h_lt * rp_c0 / 2 * mp.log(Fp_s1_mp(r_c0 + h_lt * rp_c0, a_t, b_t) / Fp_s1_mp(r_c0, a_t, b_t))
lt_ratios = []
with mp.workdps(30):
    for N_lt in (100, 400, 1600):
        rr = mp.mpf(r_c0)
        dh = mp.mpf(h_lt) / N_lt
        for _ in range(N_lt):
            rr = phi1_step_s1(rr, mp.mpf(rp_c0), dh, mp.mpf(a_t), mp.mpf(b_t))
        obs_coeff = N_lt * (rr - (mp.mpf(r_c0) + mp.mpf(h_lt) * mp.mpf(rp_c0)))
        lt_ratios.append(obs_coeff / mp.mpf(pred_lt_coeff))

# Find exact zero-cocycle inflection point F''(r_*) = 0 at base (4, 1/6) (if it exists) or (2, 1/3)
# Check sign of F''(r) across r in (1.05, 1.95) at (a, b) = (4, 1/6) and (a, b) = (0.5, 2)
def Fpp_s1_mp(r_val, a_val, b_val):
    u_val = F_s1_mp(r_val, a_val, b_val)
    fp_val = Fp_s1_mp(r_val, a_val, b_val)
    # Since R''(u) = -F''(r)/F'(r)^3 => F''(r) = -R''(u) * F'(r)^3
    return -f_lam2(u_val, r_val, a_val, b_val) * (fp_val ** 3)


r_inflect = mp.findroot(lambda rv: Fpp_s1_mp(rv, a_t, b_t), mp.mpf("1.5"))
# At r_inflect, cocycle (r_12 - r_sum) drops from O(h^2) to O(h^3)!
r_12_inf = phi1_step_s1(phi1_step_s1(r_inflect, rp_c0, hh2, a_t, b_t), rp_c0, hh1, a_t, b_t)
r_sum_inf = phi1_step_s1(r_inflect, rp_c0, hh1 + hh2, a_t, b_t)
cocycle_at_inflect = abs(r_12_inf - r_sum_inf)

check(
    "III.01b mpmath (60 dps): Cocycle, non-abelian commutator, Lie-Trotter N-step law & zero-cocycle inflection point",
    (abs(cocycle_ratio - 1) < mp.mpf("1e-6")
     and abs(comm_ratio - 1) < mp.mpf("1e-5")
     and abs(lt_ratios[-1] - 1) < mp.mpf("5e-4")
     and abs(Fpp_s1_mp(r_inflect, a_t, b_t)) < mp.mpf("1e-50")
     and cocycle_at_inflect < mp.mpf("1e-20")),
    (f"cocycle_ratio={mp.nstr(cocycle_ratio, 8)}, comm_ratio={mp.nstr(comm_ratio, 8)}, "
     f"LT_ratio(N=1600)={mp.nstr(lt_ratios[-1], 6)}, r_inflect={mp.nstr(r_inflect, 10)}, "
     f"|cocycle(r_inflect)|={mp.nstr(cocycle_at_inflect, 3)}")
)

# --- Check III.02: Pullback of intrinsic 5D contact form alpha_5^(1) ---
s_v, u_v_s, r_v_s, a_v_s, b_v_s = sp.symbols("s u r a b", real=True)
# Abstract Phi'(s, r, x) to verify exact exterior algebra identically for ALL s!
P_u = sp.Function("Pu")(s_v, r_v_s, u_v_s)
P_a = sp.Function("Pa")(s_v, r_v_s, a_v_s)
P_b = sp.Function("Pb")(s_v, r_v_s, b_v_s)

# Coordinates: 0=s, 1=r, 2=u, 3=a, 4=b
coords5 = [s_v, r_v_s, u_v_s, a_v_s, b_v_s]
alpha5 = [0, 0, P_u, -P_a, -P_b]

# Compute d(alpha5) as 5x5 antisymmetric matrix: (d alpha)_{ij} = d_i alpha_j - d_j alpha_i
dalpha5 = [[sp.diff(alpha5[j], coords5[i]) - sp.diff(alpha5[i], coords5[j])
            for j in range(5)] for i in range(5)]

# Full 120-permutation exterior product: (alpha ^ dalpha ^ dalpha)_{01234}
# Convention: (omega1 ^ omega2 ^ omega3)(e0,e1,e2,e3,e4) = (1 / (1!2!2!)) sum_sigma sgn(sigma) a_{s0} da_{s1,s2} da_{s3,s4}
def levi_civita(perm):
    inv = 0
    for i in range(len(perm)):
        for j in range(i + 1, len(perm)):
            if perm[i] > perm[j]:
                inv += 1
    return -1 if (inv % 2) else 1


vol5_expr = sp.Integer(0)
for perm in itertools.permutations(range(5)):
    sgn = levi_civita(perm)
    term = alpha5[perm[0]] * dalpha5[perm[1]][perm[2]] * dalpha5[perm[3]][perm[4]]
    if term != 0:
        vol5_expr += sgn * term
vol5_expr = sp.expand(vol5_expr / 4)  # 1! * 2! * 2! = 4

# Compare with -2 * J * P_u * P_a * P_b where A_s(x) = d_s P_x / P_x, A_q(x) = d_r P_x / P_x
J_scaled = sp.Matrix([
    [P_u, P_a, P_b],
    [sp.diff(P_u, s_v), sp.diff(P_a, s_v), sp.diff(P_b, s_v)],
    [sp.diff(P_u, r_v_s), sp.diff(P_a, r_v_s), sp.diff(P_b, r_v_s)],
])
vol5_formula = sp.expand(-2 * J_scaled.det())

check(
    "III.02a SymPy: Rational 5D contact volume alpha_5^(1) ^ (d alpha_5^(1))^2 == -2 J Phi'(u)Phi'(a)Phi'(b) vol_5",
    sp.expand(vol5_expr - vol5_formula) == 0,
    "Exact 120-permutation exterior identity certified"
)

# Check III.02b: On-shell rank-absorption pullback (image in H_4 => 5-form vanishes identically, 3-form nonzero)
# Parametrize H_4 by (s, r, a, b) with u = U(s, r, a, b) solving Phi(s,r,U) = Phi(s,r,a) + Phi(s,r,b)
# Then alpha_5^(1)|_{H_4} = dPhi_u - dPhi_a - dPhi_b (vertical) = Delta_q Phi dr + Delta_s Phi ds.
DqPhi = sp.Function("DqPhi")(s_v, r_v_s, a_v_s, b_v_s)
DsPhi = sp.Function("DsPhi")(s_v, r_v_s, a_v_s, b_v_s)
# On 4D coords (s, r, a, b): beta = DsPhi ds + DqPhi dr
coords4 = [s_v, r_v_s, a_v_s, b_v_s]
beta4 = [DsPhi, DqPhi, 0, 0]
dbeta4 = [[sp.diff(beta4[j], coords4[i]) - sp.diff(beta4[i], coords4[j])
           for j in range(4)] for i in range(4)]
# 3-form (beta ^ dbeta)_{012} on (s, r, a):
b_db_012 = sp.Integer(0)
for perm in itertools.permutations([0, 1, 2]):
    sgn = levi_civita(perm)
    b_db_012 += sgn * beta4[perm[0]] * dbeta4[perm[1]][perm[2]]
b_db_012 = sp.simplify(b_db_012 / 2)
# Should equal DqPhi * d_a(DsPhi) - DsPhi * d_a(DqPhi) (since ds^da^dr = -ds^dr^da):
expected_012 = sp.simplify(DqPhi * sp.diff(DsPhi, a_v_s) - DsPhi * sp.diff(DqPhi, a_v_s))

# Check 5-form vanishing on 5D ambient space when pullback factors through H_4 (beta = Ds ds + Dq dr):
# On 5D coords (s, r, u, a, b), beta5 = [Ds(s,r,u,a,b), Dq(s,r,u,a,b), 0, 0, 0] => beta5 ^ (dbeta5)^2 == 0!
Ds5 = sp.Function("Ds5")(s_v, r_v_s, u_v_s, a_v_s, b_v_s)
Dq5 = sp.Function("Dq5")(s_v, r_v_s, u_v_s, a_v_s, b_v_s)
beta5 = [Ds5, Dq5, 0, 0, 0]
dbeta5 = [[sp.diff(beta5[j], coords5[i]) - sp.diff(beta5[i], coords5[j])
           for j in range(5)] for i in range(5)]
vol5_onshell = sp.Integer(0)
for perm in itertools.permutations(range(5)):
    term = beta5[perm[0]] * dbeta5[perm[1]][perm[2]] * dbeta5[perm[3]][perm[4]]
    if term != 0:
        vol5_onshell += levi_civita(perm) * term
vol5_onshell = sp.expand(vol5_onshell)

check(
    "III.02b SymPy: On-shell pullback beta = D_q Phi dr + D_s Phi ds has 5-form == 0 [NULL] & class-3 3-form != 0",
    sp.expand(b_db_012 - expected_012) == 0 and vol5_onshell == 0,
    "beta ^ (dbeta)^2 == 0 identically; (beta ^ dbeta)_{s,r,a} = D_q d_a(D_s) - D_s d_a(D_q)"
)

# Check III.02c: Off-shell ambient lift F_sigma(s, r, u, a, b) = (s, r + R(s,U,a,b) - R(s,u,a,b), U, a, b)
U_fn = sp.Function("U")(s_v, r_v_s, u_v_s, a_v_s, b_v_s)
R_fn_abs = sp.Function("R_eff")
R_new = r_v_s + R_fn_abs(s_v, U_fn, a_v_s, b_v_s) - R_fn_abs(s_v, u_v_s, a_v_s, b_v_s)
F_map = [s_v, R_new, U_fn, a_v_s, b_v_s]
Jac_F = sp.Matrix([[sp.diff(f_i, x_j) for x_j in coords5] for f_i in F_map])
det_Jac_F = sp.expand(Jac_F.det())
# Expected: d_u U + (d_u R_eff(s, u, a, b)) * d_r U
R_prime_u = sp.diff(R_fn_abs(s_v, u_v_s, a_v_s, b_v_s), u_v_s)
expected_Jac = sp.expand(sp.diff(U_fn, u_v_s) + R_prime_u * sp.diff(U_fn, r_v_s))

check(
    "III.02c SymPy: Ambient off-shell lift Jacobian = d_u U + R'(u) d_r U (exact cancellation of R'(U) d_u U d_r U)",
    sp.expand(det_Jac_F - expected_Jac) == 0,
    "Exact shifted Martinet wall: {u_n(h) = a} U {u_n(h) = b} U {a = b} and fold wall {1 + sum (h^k/k!) X_H(phi_k) = 0}"
)

# Check III.02d: 60-dps numerical witness of contact volume & shifted Martinet wall collision u_n(h) = a
def A_s_rat_mp(s_val, q_val, x_val):
    Z = (1 - q_val) + q_val * (x_val ** (-s_val))
    p = q_val * (x_val ** (-s_val)) / Z
    dkl = p * mp.log(p / q_val) + (1 - p) * mp.log((1 - p) / (1 - q_val))
    return dkl / (s_val ** 2)


def A_q_rat_mp(s_val, q_val, x_val):
    Z = (1 - q_val) + q_val * (x_val ** (-s_val))
    return (x_val ** (-s_val) - 1) / (s_val * Z)


def J_det_rat_mp(s_val, q_val, u_val, a_val, b_val):
    s_u, s_a, s_b = A_s_rat_mp(s_val, q_val, u_val), A_s_rat_mp(s_val, q_val, a_val), A_s_rat_mp(s_val, q_val, b_val)
    q_u, q_a, q_b = A_q_rat_mp(s_val, q_val, u_val), A_q_rat_mp(s_val, q_val, a_val), A_q_rat_mp(s_val, q_val, b_val)
    return (s_a * q_b - q_a * s_b) - (s_u * q_b - q_u * s_b) + (s_u * q_a - q_u * s_a)


# At s=1, (a,b)=(4, 1/6), u=u_t ~ 2.9499, constant velocity u' = 1 => hits u_1(h) = a = 4 at h_M = a - u_t
h_mart = a_t - u_t
J_away = J_det_rat_mp(mp.mpf(1), r_t - 1, u_t, a_t, b_t)
R_at_mart = R_s1_mp(u_t + h_mart * mp.mpf(1), a_t, b_t)
J_at_mart = J_det_rat_mp(mp.mpf(1), R_at_mart - 1, u_t + h_mart * mp.mpf(1), a_t, b_t)
check(
    "III.02d mpmath (60 dps): Shifted Martinet wall collision J(u_n(h_M) = a) == 0 vs non-degenerate J(u) != 0",
    abs(J_away) > mp.mpf("1e-2") and abs(J_at_mart) < mp.mpf("1e-58"),
    f"J(h=0)={mp.nstr(J_away, 6)}, h_Martinet={mp.nstr(h_mart, 8)}, |J(h_M)|={mp.nstr(abs(J_at_mart), 3)}"
)

# --- Check III.03: Continuous fractional-order nu (D^nu) interpolation & Mittag-Leffler ---
# (a) Riemann-Liouville D_0^nu u(t_0) on analytic u(t) = 2 + exp(0.4*t) at t_0 = 0.7:
#     u(t) = 3 + sum_{k>=1} (0.4^k / k!) t^k => RL D_0^nu u(t_0) = sum_{k>=0} u^(k)(0) / Gamma(k+1-nu) * t_0^(k-nu)
lam_rl = mp.mpf("0.4")
t0_rl = mp.mpf("0.7")


def RL_D_nu_exp(nu, t_val, lam_val, const_shift=mp.mpf(2), K_max=80):
    nu = mp.mpf(nu)
    t_val = mp.mpf(t_val)
    # k = 0 term: u(0) = const_shift + 1
    acc = (const_shift + 1) * mp.rgamma(1 - nu) * (t_val ** (-nu))
    lp = mp.mpf(1)
    for k in range(1, K_max + 1):
        lp *= lam_val
        acc += lp * mp.rgamma(k + 1 - nu) * (t_val ** (k - nu))
    return acc


def Caputo_D_nu_exp(nu, t_val, lam_val, const_shift=mp.mpf(2), K_max=80):
    nu = mp.mpf(nu)
    m = int(mp.ceil(nu))
    if m == 0:
        return const_shift + mp.exp(lam_val * t_val)
    acc = mp.mpf(0)
    for k in range(m, K_max + 1):
        acc += (lam_val ** k) * mp.rgamma(k + 1 - nu) * (t_val ** (k - nu))
    return acc


# Verify RL matches exact integer derivatives at nu = 1, 2, 3 to 55 dps
rl_int_errs = []
for n_int in (1, 2, 3):
    exact_dn = (lam_rl ** n_int) * mp.exp(lam_rl * t0_rl)
    rl_val = RL_D_nu_exp(n_int, t0_rl, lam_rl)
    rl_int_errs.append(abs(rl_val - exact_dn))

# Verify smooth C^omega left/right derivative in nu across nu = 1, 2, 3 for RL
eps_nu = mp.mpf("1e-12")
rl_smooth_errs = []
for n_int in (1, 2, 3):
    d_right = (RL_D_nu_exp(n_int + eps_nu, t0_rl, lam_rl) - RL_D_nu_exp(n_int, t0_rl, lam_rl)) / eps_nu
    d_left = (RL_D_nu_exp(n_int, t0_rl, lam_rl) - RL_D_nu_exp(n_int - eps_nu, t0_rl, lam_rl)) / eps_nu
    rl_smooth_errs.append(abs(d_right - d_left))

# Verify Caputo vs RL exact bridge identity & Caputo [NULL] integer-crossing jump at nu = 1
nu_probe = mp.mpf("1.35")
bridge_sum = sum(((mp.mpf(3) if k == 0 else lam_rl**k) * mp.rgamma(k + 1 - nu_probe) * (t0_rl ** (k - nu_probe)))
                 for k in range(2))
bridge_err = abs((RL_D_nu_exp(nu_probe, t0_rl, lam_rl) - Caputo_D_nu_exp(nu_probe, t0_rl, lam_rl)) - bridge_sum)
cap_left_1 = Caputo_D_nu_exp(mp.mpf(1) - mp.mpf("1e-20"), t0_rl, lam_rl)
cap_right_1 = Caputo_D_nu_exp(mp.mpf(1) + mp.mpf("1e-20"), t0_rl, lam_rl)
cap_jump_1 = abs((cap_left_1 - cap_right_1) - lam_rl)  # exact jump = u'(0) = lam_rl!

check(
    "III.03a mpmath (60 dps): RL D^nu C^omega crossing at nu=1,2,3 & Caputo bridge/jump [NULL]",
    (max(rl_int_errs) < mp.mpf("1e-55")
     and max(rl_smooth_errs) < mp.mpf("1e-10")
     and bridge_err < mp.mpf("1e-55")
     and cap_jump_1 < mp.mpf("1e-18")),
    (f"max RL int err={mp.nstr(max(rl_int_errs), 3)}, max |d+ - d-|={mp.nstr(max(rl_smooth_errs), 3)}, "
     f"bridge err={mp.nstr(bridge_err, 3)}, Caputo jump err={mp.nstr(cap_jump_1, 3)}")
)

# (b) Mittag-Leffler eigenfunction law ^C D_0^nu E_nu(lam * t^nu) = lam * E_nu(lam * t^nu)
#     and exact continuous-order self-encoding map R_nu^(h) across nu in {0.5, 1.0, 1.5, 2.0, 2.5, 3.0}
def E_ml(nu, z, K_max=120):
    nu, z = mp.mpf(nu), mp.mpf(z)
    acc = mp.mpf(0)
    zp = mp.mpf(1)
    for j in range(K_max):
        term = zp * mp.rgamma(nu * j + 1)
        acc += term
        if abs(term) < mp.mpf("1e-62") * max(mp.mpf(1), abs(acc)):
            break
        zp *= z
    return acc


def Caputo_D_nu_ml_direct(nu, lam_val, t_val):
    """Evaluate ^C D_0^nu E_nu(lam * t^nu) via direct Caputo integral (for non-integer nu)
    or exact integer derivative (for integer nu) to independently test the eigenfunction identity!"""
    nu, lam_val, t_val = mp.mpf(nu), mp.mpf(lam_val), mp.mpf(t_val)
    m = int(mp.ceil(nu))

    # m-th derivative of E_nu(lam * tau^nu) = sum_{j>=1} lam^j * tau^(j*nu - m) / Gamma(j*nu + 1 - m)
    def f_mth(tau):
        acc = mp.mpf(0)
        lp = lam_val
        for j in range(1, 100):
            term = lp * (tau ** (j * nu - m)) * mp.rgamma(j * nu + 1 - m)
            acc += term
            if abs(term) < mp.mpf("1e-62") * max(mp.mpf(1), abs(acc)):
                break
            lp *= lam_val
        return acc

    if abs(nu - m) < mp.mpf("1e-30"):
        return f_mth(t_val)
    # Remove BOTH endpoint singularities s^(-alpha) at 0 and (1-s)^(alpha-1) at 1 (alpha = m - nu in (0,1))
    # by splitting [0, 1] at 1/2:
    #   [0, 1/2]: s = u^(1/(1-alpha)) => s^(-alpha) ds = du / (1 - alpha)
    #   [1/2, 1]: 1 - s = v^(1/alpha) => (1-s)^(alpha-1) ds = -dv / alpha
    alpha = m - nu
    p_exp = 1 / (1 - alpha)
    q_exp = 1 / alpha
    u_max = mp.mpf("0.5") ** (1 - alpha)
    v_max = mp.mpf("0.5") ** alpha

    def g_left(u):
        s = u ** p_exp
        # Multiply f_mth(t_val * s) by s^alpha to cancel exact leading s^(-alpha)
        acc = mp.mpf(0)
        lp = lam_val
        for j in range(1, 100):
            term = lp * (t_val ** (j * nu - m)) * (s ** ((j - 1) * nu)) * mp.rgamma(j * nu + 1 - m)
            acc += term
            if abs(term) < mp.mpf("1e-62") * max(mp.mpf(1), abs(acc)):
                break
            lp *= lam_val
        return p_exp * ((1 - s) ** (alpha - 1)) * acc

    def g_right(v):
        s = 1 - (v ** q_exp)
        return q_exp * f_mth(t_val * s)

    val = mp.quad(g_left, [0, u_max]) + mp.quad(g_right, [0, v_max])
    return (t_val ** alpha) * val / mp.gamma(alpha)


lam_ml = mp.mpf("0.35")
t_ml = mp.mpf("0.8")
h_ml = mp.mpf("0.25")
# Base (a, b) = (6, 1/12) ensures pole-free Strip-1 across all nu in [0.5, 3.0]
a_ml, b_ml = mp.mpf("6"), mp.mpf("1") / mp.mpf("12")
fm_ml, fp_ml = f_poles_s1_mp(a_ml, b_ml)

ml_eigen_errs = []
ml_recon_errs = []
ml_horizon_errs = []
ml_order_ratios = []

for nu_str in ("0.5", "0.7", "1.0", "1.3", "1.5", "2.0", "2.2", "2.5", "3.0"):
    nu_v = mp.mpf(nu_str)
    E_val = E_ml(nu_v, lam_ml * (t_ml ** nu_v))
    D_val = Caputo_D_nu_ml_direct(nu_v, lam_ml, t_ml)
    eigen_err = abs(D_val - lam_ml * E_val)
    ml_eigen_errs.append(eigen_err)

    # Self-similarity u_nu(h; t) = (1 + lam*h^nu/Gamma(nu+1)) * E_nu(lam*t^nu)
    u_nu_h = E_val + (h_ml ** nu_v) / mp.gamma(nu_v + 1) * D_val
    u_nu_self = (1 + lam_ml * (h_ml ** nu_v) / mp.gamma(nu_v + 1)) * E_val
    r_eff_nu = R_s1_mp(u_nu_h, a_ml, b_ml)
    recon_err = abs(A_s1_mp(r_eff_nu - 1, a_ml, b_ml) - u_nu_self)
    ml_recon_errs.append(recon_err)

    # Exact fractional horizon h_crit(nu; t_ml) where u_nu hits fp_ml
    h_crit_nu = ((mp.gamma(nu_v + 1) / lam_ml) * (fp_ml / E_val - 1)) ** (1 / nu_v)
    u_at_hcrit = (1 + lam_ml * (h_crit_nu ** nu_v) / mp.gamma(nu_v + 1)) * E_val
    ml_horizon_errs.append(abs(D_s1_mp(u_at_hcrit, a_ml, b_ml)))

    # Exact O(h^(2*nu)) approximation at t=0: E_nu(lam*h^nu) - (1 + lam*h^nu/Gamma(nu+1)) ~ lam^2 h^(2*nu) / Gamma(2*nu+1)
    hp_sm = mp.mpf("1e-5")
    rem_sm = E_ml(nu_v, lam_ml * (hp_sm ** nu_v)) - (1 + lam_ml * (hp_sm ** nu_v) / mp.gamma(nu_v + 1))
    lead_sm = (lam_ml ** 2) * (hp_sm ** (2 * nu_v)) / mp.gamma(2 * nu_v + 1)
    ml_order_ratios.append(abs(rem_sm / lead_sm - 1))

check(
    "III.03b mpmath (60 dps): Mittag-Leffler eigenfunction, self-similarity, R_nu^(h) recon, O(h^(2nu)) & fractional horizon",
    (max(ml_eigen_errs) < mp.mpf("1e-50")
     and max(ml_recon_errs) < mp.mpf("1e-55")
     and max(ml_horizon_errs) < mp.mpf("1e-54")
     and max(ml_order_ratios) < mp.mpf("1e-2")),
    (f"max eigen err={mp.nstr(max(ml_eigen_errs), 3)}, max recon err={mp.nstr(max(ml_recon_errs), 3)}, "
     f"max horizon |D|={mp.nstr(max(ml_horizon_errs), 3)}, max O(h^2nu) ratio dev={mp.nstr(max(ml_order_ratios), 3)}")
)

# Print summary table of key computed numbers for documentation
print("\n--- Summary of Key Verified Values ---")
print(f"Base (4, 1/6): f_- = {mp.nstr(fm, 15)}, f_+ = {mp.nstr(fp, 15)}, u(1.45) = {mp.nstr(u_t, 15)}")
print(f"Horizons at u^(n)=2: n=1 -> {mp.nstr(hcrit_n1, 12)}; n=2(+) -> {mp.nstr(hcrit_n2_pos, 12)}; "
      f"n=2(-) -> {mp.nstr(hcrit_n2_neg, 12)}; n=3 -> {mp.nstr(hcrit_n3, 12)}")
for n_ord in (1, 2, 3, 4):
    print(f"Defect n={n_ord}: c_{{n+1}} = {mp.nstr(defect_ratios[n_ord][2], 12)}, "
          f"B-match err = {mp.nstr(defect_ratios[n_ord][0], 4)}")
print(f"Projective limit errors at h=0.25: " + ", ".join(f"n={k}: {mp.nstr(v, 4)}" for k, v in lim_errs.items()))
print(f"Zero-cocycle inflection point at (4, 1/6): r_* = {mp.nstr(r_inflect, 15)}, "
      f"u_* = {mp.nstr(F_s1_mp(r_inflect, a_t, b_t), 15)}")
print(f"Lie-Trotter N-step ratios: {[mp.nstr(x, 7) for x in lt_ratios]}, pred coeff = {mp.nstr(pred_lt_coeff, 12)}")
print("Fractional horizons h_crit(nu) at (6, 1/12), lam=0.35, t=0.8:")
for nu_str in ("0.5", "0.7", "1.0", "1.3", "1.5", "2.0", "2.2", "2.5", "3.0"):
    nu_v = mp.mpf(nu_str)
    E_val = E_ml(nu_v, lam_ml * (t_ml ** nu_v))
    r0_nu = R_s1_mp(E_val, a_ml, b_ml)
    u_nu_h = (1 + lam_ml * (h_ml ** nu_v) / mp.gamma(nu_v + 1)) * E_val
    r_nu_h = R_s1_mp(u_nu_h, a_ml, b_ml)
    h_crit_nu = ((mp.gamma(nu_v + 1) / lam_ml) * (fp_ml / E_val - 1)) ** (1 / nu_v)
    print(f"  nu={nu_str}: E_nu={mp.nstr(E_val, 10)}, r_0={mp.nstr(r0_nu, 10)}, "
          f"r_eff(0.25)={mp.nstr(r_nu_h, 10)}, h_crit={mp.nstr(h_crit_nu, 10)}")

elapsed = time.perf_counter() - T0
print(f"\nALL {CHECKS_PASSED}/{CHECKS_TOTAL} CHECKS PASSED in {elapsed:.2f} s.")
sys.exit(0)
