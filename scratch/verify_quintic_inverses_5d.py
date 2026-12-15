"""
Verification script for theorems/quintic_inverses_5d.md:
5D Quintic Inverses, Hermite Elliptic Modular / T_5-Hecke Solution via 2-Torsion Walls,
Galois/Monodromy Groups, 120 Icosians 2I, Klein's Icosahedral j(tau) = 1728 Z(R(tau)),
and the Iterated Antiderivative Polynomial Tower I^m[BR](z).

Run with strict 4-CPU-thread cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u scratch/verify_quintic_inverses_5d.py
"""

import os
import time
from collections import Counter
from itertools import permutations, product

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

t_start = time.perf_counter()
mp.mp.dps = 55

passed = 0
failed = 0


def check(name, cond, detail=""):
    global passed, failed
    if cond:
        passed += 1
        print(f"  [PASS] {name}" + (f"  ({detail})" if detail else ""))
    else:
        failed += 1
        print(f"  [FAIL] {name}" + (f"  ({detail})" if detail else ""))


# =============================================================================
# Core high-precision modular helpers (55 dps)
# =============================================================================

def phi_mod(tau):
    """
    Jacobi-Hermite level-5 modular function u(tau) = k(tau)^(1/4) = (theta_2/theta_3)^(1/2)
      = sqrt(2) * exp(i*pi*tau/8) * prod_{n>=1} (1 + q_jac^(2n)) / (1 + q_jac^(2n-1)),
    where q_jac = exp(i*pi*tau). Unambiguous branch across the upper half-plane H.
    """
    q = mp.exp(mp.pi * 1j * tau)
    res = mp.sqrt(2) * mp.exp(mp.pi * 1j * tau / 8)
    for n in range(1, 350):
        qm = q ** (2 * n - 1)
        if abs(qm) < mp.mpf("1e-60"):
            break
        res *= (1 + q ** (2 * n)) / (1 + qm)
    return res


def jtheta_invariants(tau):
    """Return (theta2, theta3, theta4, lam, E4, E6, j, X1, X2, X3) on Lambda_tau = Z + tau Z."""
    q = mp.exp(mp.pi * 1j * tau)
    t2 = mp.jtheta(2, 0, q)
    t3 = mp.jtheta(3, 0, q)
    t4 = mp.jtheta(4, 0, q)
    t2_4, t3_4, t4_4 = t2 ** 4, t3 ** 4, t4 ** 4
    lam = t2_4 / t3_4
    E4 = (t2_4 ** 2 + t3_4 ** 2 + t4_4 ** 2) / 2
    E6 = (t2_4 + t3_4) * (t3_4 + t4_4) * (t4_4 - t2_4) / 2
    j_val = 1728 * E4 ** 3 / (E4 ** 3 - E6 ** 2)
    X1 = t3_4 + t4_4
    X2 = t2_4 - t4_4
    X3 = -(t2_4 + t3_4)
    return t2, t3, t4, lam, E4, E6, j_val, X1, X2, X3


def hermite_solve_minus(t):
    """
    Exact Hermite (1858) elliptic modular / T_5-Hecke solver for ALL FIVE roots of:
        y^5 - y - t = 0    (t in C, t != 0, t^4 != 256/3125).
    Returns dict with k, lam, tau, u, v_orbit, Phis, roots, max_residual.
    """
    t = mp.mpc(t)
    A = mp.power(5, mp.mpf("2.5")) / 4 * t ** 2
    disc = mp.sqrt(A ** 2 - 16)
    # Solve s^2 + A*s + 4 = 0 for s = k - 1/k, then k^2 - s*k - 1 = 0 with |k| < 1
    best_k = None
    for s in ((-A - disc) / 2, (-A + disc) / 2):
        for sgn in (1, -1):
            kc = (s + sgn * mp.sqrt(s ** 2 + 4)) / 2
            if abs((1 + kc ** 2) ** 2 / (kc * (1 - kc ** 2)) - A) < mp.mpf("1e-40"):
                if abs(kc) < 1:
                    best_k = kc
                    break
        if best_k is not None:
            break
    k = best_k
    lam = k ** 2
    # Period ratio tau = i * K'(k) / K(k) on M_{1,1}
    tau = 1j * mp.ellipk(1 - lam) / mp.ellipk(lam)
    u = phi_mod(tau)
    # Six T_5-Hecke orbit values parametrized by P^1(F_5) = {inf, 0, 1, 2, 3, 4}
    v_inf = phi_mod(5 * tau)
    v = [-phi_mod((tau + 16 * r) / 5) for r in range(5)]
    # Five Hermite resolvent pairings (the 5 synthemes of P^1(F_5))
    Phis = [
        (v_inf - v[m]) * (v[(m + 1) % 5] - v[(m + 4) % 5]) * (v[(m + 2) % 5] - v[(m + 3) % 5])
        for m in range(5)
    ]
    alpha = 2 * mp.power(5, mp.mpf("0.75")) * u * mp.sqrt(1 - u ** 8)
    t_u = (2 / mp.power(5, mp.mpf("1.25"))) * (1 + u ** 8) / (u ** 2 * mp.sqrt(1 - u ** 8))
    ratio = t / t_u  # exact sign +-1 (since t_u^2 = t^2)
    roots = [-ratio * P / alpha for P in Phis]
    max_res = max(abs(r ** 5 - r - t) for r in roots)
    return {
        "k": k, "lam": lam, "tau": tau, "u": u,
        "v_inf": v_inf, "v": v, "Phis": Phis,
        "ratio": ratio, "roots": roots, "max_res": max_res,
    }


def hermite_solve_plus(t):
    """
    Exact Hermite modular solver for ALL FIVE roots of y^5 + y - t = 0
    (Bring radical BR(t) = real root when t in R) via y = exp(i*pi/4) * y_tilde.
    """
    t = mp.mpc(t)
    z8 = mp.exp(1j * mp.pi / 4)
    t_tilde = -mp.conj(z8) * t
    out = hermite_solve_minus(t_tilde)
    roots = [z8 * r for r in out["roots"]]
    max_res = max(abs(r ** 5 + r - t) for r in roots)
    out["roots"] = roots
    out["max_res"] = max_res
    return out


def br_real(z):
    """Unique real root of y^5 + y = z for real z, via Newton from initial guess."""
    z = mp.mpf(z)
    if z == 0:
        return mp.mpf(0)
    y = z if abs(z) < mp.mpf("0.5") else mp.sign(z) * abs(z) ** mp.mpf("0.2")
    for _ in range(30):
        f = y ** 5 + y - z
        if abs(f) < mp.mpf("1e-53"):
            break
        y -= f / (5 * y ** 4 + 1)
    return y


def rogers_ramanujan(tau):
    """Rogers-Ramanujan continued fraction R(tau) = q_tau^(1/5) prod_{n>=1} (1 - q_tau^n)^(n/5)."""
    q = mp.exp(2 * mp.pi * 1j * tau)
    res = mp.exp(2 * mp.pi * 1j * tau / 5)
    for n in range(1, 250):
        qn = q ** n
        if abs(qn) < mp.mpf("1e-60"):
            break
        r = n % 5
        if r in (1, 4):
            res *= (1 - qn)
        elif r in (2, 3):
            res /= (1 - qn)
    return res


# =============================================================================
# PART I — Bring-Jerrard Generator Inverse, 4F3, 5D Encodings & Tschirnhaus
# =============================================================================
print("=" * 78)
print("PART I: Bring-Jerrard Generator Inverse, 4F3, 5D Encodings & Tschirnhaus")
print("=" * 78)

# I.1 Exact scaling law (Phi^(5)_q)^(-1)(t) = ((1-q)/q)^(1/4) BR(q^(1/4)/(1-q)^(5/4) * t)
for q_str, t_str in [("0.2", "1.0"), ("0.5", "3.0"), ("0.8", "-2.5")]:
    qv = mp.mpf(q_str)
    tv = mp.mpf(t_str)
    z_arg = (qv ** mp.mpf("0.25")) / ((1 - qv) ** mp.mpf("1.25")) * tv
    x_inv = ((1 - qv) / qv) ** mp.mpf("0.25") * br_real(z_arg)
    res = abs((1 - qv) * x_inv + qv * x_inv ** 5 - tv)
    check(f"Phi^(5)_q inverse at q={q_str}, t={t_str}", res < mp.mpf("1e-50"), f"res={mp.nstr(res, 3)}")

# I.2 Lagrange-inversion / 4F3 series inside |z| < 4 / 5^(5/4)
R_conv = 4 / mp.power(5, mp.mpf("1.25"))
check("Convergence radius 4/5^(5/4) = (256/3125)^(1/4)",
      abs(R_conv ** 4 - mp.mpf(256) / 3125) < mp.mpf("1e-52"),
      f"R={mp.nstr(R_conv, 18)}")

for z_test in [mp.mpf("0.2"), mp.mpf("-0.35"), mp.mpc("0.25", "0.15")]:
    # Direct series
    y_ser = mp.mpc(0)
    for k in range(120):
        term = ((-1) ** k) * mp.binomial(5 * k, k) / (4 * k + 1) * (z_test ** (4 * k + 1))
        y_ser += term
        if abs(term) < mp.mpf("1e-56"):
            break
    # 4F3 hypergeometric
    y_hyp = z_test * mp.hyper(
        [mp.mpf(1) / 5, mp.mpf(2) / 5, mp.mpf(3) / 5, mp.mpf(4) / 5],
        [mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(5) / 4],
        -mp.mpf(3125) / 256 * z_test ** 4,
    )
    err_hyp = abs(y_ser - y_hyp)
    err_eq = abs(y_hyp ** 5 + y_hyp - z_test)
    check(f"BR 4F3 = series & y^5+y=z at z={mp.nstr(z_test, 5)}",
          err_hyp < mp.mpf("1e-50") and err_eq < mp.mpf("1e-50"),
          f"diff={mp.nstr(err_hyp, 3)}, eq_res={mp.nstr(err_eq, 3)}")

# Exact 4 finite branch points z_k^4 = -256/3125
bp_err = max(
    abs((4 / mp.power(5, mp.mpf("1.25")) * mp.exp(1j * mp.pi * (2 * k + 1) / 4)) ** 4 + mp.mpf(256) / 3125)
    for k in range(4)
)
check("4 finite branch points satisfy z_k^4 = -256/3125", bp_err < mp.mpf("1e-52"), f"err={mp.nstr(bp_err, 3)}")

# I.3 Symbolic 5x5 nilpotent matrix-rank encoding (polynomial_encoding_6d.md Thm. II.1(4a))
x_sym = sp.Symbol("x")
for label, coeffs in [("x^5 - x - 1", [-1, -1, 0, 0, 0, 1]), ("x^5 + x - 3", [-3, 1, 0, 0, 0, 1])]:
    c0, c1, c2, c3, c4, c5 = coeffs
    d = 5
    # b_{d-m} = c_{m+1} / binomial(d, m+1) for m = 1..4 -> b_4=c2/10, b_3=c3/10, b_2=c4/5, b_1=c5/1
    b = {d - m: sp.Rational(coeffs[m + 1], sp.binomial(d, m + 1)) for m in range(1, d)}
    Q_P = sp.zeros(d, d)
    for col in range(1, d):
        Q_P[0, col] = b[col]
    for row in range(1, d - 1):
        Q_P[row, row + 1] = 1
    A_P = x_sym * sp.eye(d) + sp.Rational(1, d) * (c0 + c1 * x_sym) * sp.Matrix(
        d, d, lambda i, j: 1 if (i == 0 and j == d - 1) else 0
    )
    comm = sp.simplify(Q_P * A_P - A_P * Q_P)
    M_val = sum((sp.binomial(d, k) * (Q_P ** (k - 1)) * (A_P ** k) for k in range(1, d + 1)), sp.zeros(d, d))
    poly_expected = sum(coeffs[k] * x_sym ** k for k in range(d + 1))
    check(
        f"5D nilpotent matrix-rank encoding of {label}",
        comm == sp.zeros(d, d) and sp.simplify(M_val[0, d - 1] - poly_expected) == 0,
        "[Q_P, A_P]=0 and M[1,5]=P_5(x)",
    )

# I.4 Exact 5D rank-level-set intersection: r_{P5}(x) = r_t
# Choose (a, b) = (2, 10) -> a+b = 12, ab = 20. Shifted quintic P_tilde(x) = x^5 - x + 15.
# Target t = 16 <-> x^5 - x - 1 = 0!
a_r, b_r = mp.mpf(2), mp.mpf(10)
t_target = mp.mpf(16)
q_t = (a_r + b_r - t_target) / ((a_r + b_r - t_target) + mp.log(t_target / (a_r * b_r)))
r_t = 1 + q_t
# Check A_{q_t}(a, b) == t_target using Construction A Phi_q(y) = (1-q)y + q*ln(y)
phi_lhs = (1 - q_t) * t_target + q_t * mp.log(t_target)
phi_rhs = (1 - q_t) * (a_r + b_r) + q_t * mp.log(a_r * b_r)
# Real root of x^5 - x - 1 = 0 from Hermite solver:
sol_m1 = hermite_solve_minus(1)
x_star = mp.re([r for r in sol_m1["roots"] if abs(mp.im(r)) < mp.mpf("1e-40")][0])
P_tilde_x = x_star ** 5 - x_star + 15
r_P_x = 1 + (a_r + b_r - P_tilde_x) / ((a_r + b_r - P_tilde_x) + mp.log(P_tilde_x / (a_r * b_r)))
check(
    "5D rank-level-set intersection r_{P5}(x*) = r_t and A_{r_t-1}(2,10)=16",
    abs(phi_lhs - phi_rhs) < mp.mpf("1e-52") and abs(r_P_x - r_t) < mp.mpf("1e-50"),
    f"r_t={mp.nstr(r_t, 12)}, |r_P(x*)-r_t|={mp.nstr(abs(r_P_x - r_t), 3)}",
)

# I.5 Explicit Tschirnhaus reduction of a general quintic to Bring-Jerrard form!
# Concrete non-Bring quintic: P(x) = x^5 + 5*x^4 + 10*x^3 + 10*x^2 + 3*x + 2
# Wait: pick a genuinely general quintic with all terms nonzero:
# P(x) = x^5 + x^4 - 2*x^3 + x^2 - x + 1
# Step 1: depress x^4 via x1 = x + 1/5 -> x1^5 + c3 x1^3 + c2 x1^2 + c1 x1 + c0 = 0
P_gen_sym = x_sym ** 5 + x_sym ** 4 - 2 * x_sym ** 3 + x_sym ** 2 - x_sym + 1
x1_sym = sp.Symbol("x1")
P_dep = sp.Poly(sp.expand(P_gen_sym.subs(x_sym, x1_sym - sp.Rational(1, 5))), x1_sym)
# Verify x1^4 coefficient is 0
c3, c2, c1, c0 = [P_dep.nth(k) for k in (3, 2, 1, 0)]
check("Tschirnhaus step 1 (linear depression kills x^4)", P_dep.nth(4) == 0,
      f"c3={c3}, c2={c2}")

# Step 2: Principal quintic w = x1^2 + alpha*x1 + beta kills w^4 and w^3 using ONE quadratic!
# Power sums of roots of x1^5 + c3 x1^3 + c2 x1^2 + c1 x1 + c0 = 0:
p1 = sp.Integer(0)
p2 = -2 * c3
p3 = -3 * c2
p4 = 2 * c3 ** 2 - 4 * c1
# S1(w) = p2 + alpha*p1 + 5*beta = 0 => beta = -p2/5 = 2*c3/5
beta_val = -p2 / 5
alpha_sym = sp.Symbol("alpha")
# S2(w) = sum (x1^2 + alpha*x1 + beta)^2 = p4 + 2*alpha*p3 + (alpha^2 + 2*beta)*p2 + 2*alpha*beta*p1 + 5*beta^2
S2_eq = sp.expand(p4 + 2 * alpha_sym * p3 + (alpha_sym ** 2 + 2 * beta_val) * p2 + 5 * beta_val ** 2)
alpha_sols = sp.solve(S2_eq, alpha_sym)
alpha_mp = mp.mpc(sp.N(alpha_sols[0], 60))
beta_mp = mp.mpf(sp.N(beta_val, 60))
# Compute the 5 roots of P_dep to 55 dps, map via w_j = x1_j^2 + alpha*x1_j + beta
roots_x1 = mp.polyroots([mp.mpf(sp.N(P_dep.nth(k), 60)) for k in range(5, -1, -1)], maxsteps=200, extraprec=30)
roots_w = [r ** 2 + alpha_mp * r + beta_mp for r in roots_x1]
w_e1 = sum(roots_w)
w_e2 = sum(roots_w[i] * roots_w[j] for i in range(5) for j in range(i + 1, 5))
# Principal quintic w^5 + d2*w^2 + d1*w + d0 = 0:
d2 = -sum(roots_w[i] * roots_w[j] * roots_w[k] for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5))
d1 = sum(
    roots_w[i] * roots_w[j] * roots_w[k] * roots_w[l]
    for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5) for l in range(k + 1, 5)
)
d0 = -(roots_w[0] * roots_w[1] * roots_w[2] * roots_w[3] * roots_w[4])
check("Tschirnhaus step 2 (quadratic kills w^4 and w^3 -> principal quintic)",
      abs(w_e1) < mp.mpf("1e-48") and abs(w_e2) < mp.mpf("1e-48"),
      f"|e1|={mp.nstr(abs(w_e1), 3)}, |e2|={mp.nstr(abs(w_e2), 3)}")

# Step 3: Bring-Jerrard quartic Tschirnhaus z = w^4 + g3*w^3 + g2*w^2 + g1*w + g0
# Using power sums of principal quintic w^5 + d2*w^2 + d1*w + d0 = 0:
# q1 = 0, q2 = 0, q3 = -3*d2, q4 = -4*d1, q5 = -5*d0, q6 = 3*d2^2, q7 = 7*d2*d1, q8 = 8*d2*d0 + 4*d1^2
def power_sum_principal(roots, k):
    return sum(r ** k for r in roots)

qs = [power_sum_principal(roots_w, k) for k in range(13)]
# Normalize g3 = 1? Better: set z = w^4 + g3*w^3 + g2*w^2 + g1*w + g0 with g3 = 0? No, keep g3 free, fix g2 = 1 or solve:
# S1 = qs[4] + g3*qs[3] + 5*g0 = 0  =>  g0 = -(qs[4] + g3*qs[3]) / 5.
# Notice S2(g1, g2, g3) is quadratic in (g1, g2, g3)!
# Coefficient of g1^2 in S2 is qs[2] = 0!! (Because q2 = 0 for a principal quintic!)
# WAIT A SECOND! Because q2 = 0, S2 is LINEAR in g1!!
# Let's check: z_j = (w_j^4 + g3*w_j^3 + g2*w_j^2 + g0) + g1*w_j.
# S2 = sum(A_j + g1*w_j)^2 = sum(A_j^2) + 2*g1*sum(A_j*w_j) + g1^2*qs[2] = sum(A_j^2) + 2*g1*sum(A_j*w_j)!!
# Setting g2 = 0 (or any fixed g2) makes S2 = 0 solve LINEARLY for g1 in terms of g3! Wait: if g2 = 0,
# A_j = w_j^4 + g3*w_j^3 + g0, and sum(A_j*w_j) = qs[5] + g3*qs[4] (nonzero generically!),
# so g1 = -sum(A_j^2) / (2*(qs[5] + g3*qs[4])) is a RATIONAL function of g3!
# Wait: sum(A_j^2) has degree 2 in g3, so g1 is (quadratic)/(linear), and S3 = 0 would be degree 6 unless
# we choose (g2, g3) on a line where sum(A_j*w_j) divides sum(A_j^2)!
# Specifically, choose the ratio so the coefficient of g1 vanishes AND the quadratic in (g2, g3) vanishes!
# That is Bring's exact trick: set sum(A_j * w_j) = 0 (linear -> determines g2 in terms of g3!),
# AND set sum(A_j^2) = 0 (quadratic in g3 -> ONE square root!), which makes S2 = 0 IDENTICALLY for ALL g1!
# Then S3(g1) = 0 is a PURE CUBIC in g1!!
# Verify Bring's exact trick numerically to 50 digits!
# A_j = w_j^4 + g3*w_j^3 + g2*w_j^2 + g0, g0 = -(qs[4] + g3*qs[3])/5.
# Condition 1 (linear): sum(A_j * w_j) = qs[5] + g3*qs[4] + g2*qs[3] = 0 => g2 = -(qs[5] + g3*qs[4])/qs[3]
# Condition 2 (quadratic in g3): sum(A_j^2) = 0!
def A_vec(g3_val):
    g0_val = -(qs[4] + g3_val * qs[3]) / 5
    g2_val = -(qs[5] + g3_val * qs[4]) / qs[3]
    return [r ** 4 + g3_val * r ** 3 + g2_val * r ** 2 + g0_val for r in roots_w]

# Interpolate quadratic Q(g3) = sum(A_j(g3)^2) at g3 = 0, 1, -1
Q0 = sum(a ** 2 for a in A_vec(0))
Q1 = sum(a ** 2 for a in A_vec(1))
Qm1 = sum(a ** 2 for a in A_vec(-1))
qa = (Q1 + Qm1) / 2 - Q0
qb = (Q1 - Qm1) / 2
qc = Q0
g3_val = (-qb + mp.sqrt(qb ** 2 - 4 * qa * qc)) / (2 * qa)
A_fixed = A_vec(g3_val)
# Condition 3 (pure cubic in g1): sum((A_j + g1*w_j)^3) = 0!
c3_cub = sum(r ** 3 for r in roots_w)
c2_cub = 3 * sum(A_fixed[i] * roots_w[i] ** 2 for i in range(5))
c1_cub = 3 * sum(A_fixed[i] ** 2 * roots_w[i] for i in range(5))
c0_cub = sum(A_fixed[i] ** 3 for i in range(5))
g1_roots = mp.polyroots([c3_cub, c2_cub, c1_cub, c0_cub], maxsteps=200, extraprec=30)
g1_val = g1_roots[0]
roots_z = [A_fixed[i] + g1_val * roots_w[i] for i in range(5)]
z_e1 = sum(roots_z)
z_e2 = sum(roots_z[i] * roots_z[j] for i in range(5) for j in range(i + 1, 5))
z_e3 = sum(roots_z[i] * roots_z[j] * roots_z[k] for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5))
z_e4 = sum(
    roots_z[i] * roots_z[j] * roots_z[k] * roots_z[l]
    for i in range(5) for j in range(i + 1, 5) for k in range(j + 1, 5) for l in range(k + 1, 5)
)
z_e5 = roots_z[0] * roots_z[1] * roots_z[2] * roots_z[3] * roots_z[4]
# Scale z = kappa * y where kappa^4 = z_e4 -> y^5 + y - t_BJ = 0 with t_BJ = z_e5 / kappa^5
kappa_bj = z_e4 ** mp.mpf("0.25")
t_bj = z_e5 / (kappa_bj ** 5)
roots_y_bj = [z / kappa_bj for z in roots_z]
bj_res = max(abs(y ** 5 + y - t_bj) for y in roots_y_bj)
check(
    "Tschirnhaus step 3 (Bring quartic: 1 quad + 1 cubic -> y^5 + y = t_BJ)",
    max(abs(z_e1), abs(z_e2), abs(z_e3), bj_res) < mp.mpf("1e-44"),
    f"max(|e1,e2,e3|)={mp.nstr(max(abs(z_e1), abs(z_e2), abs(z_e3)), 3)}, bj_res={mp.nstr(bj_res, 3)}",
)


# =============================================================================
# PART II — Flagship: 5D Elliptic Modular / T_5-Hecke Solution via 2-Torsion Walls
# =============================================================================
print("\n" + "=" * 78)
print("PART II: Hermite Elliptic Modular / T_5-Hecke Quintic Solution (55 dps)")
print("=" * 78)

# II.1 Link 2-torsion walls q_k(tau) -> CR(1, q_3; q_1, q_2) = lambda(tau) = u(tau)^8
for label, sol in [("y^5 - y - 1", sol_m1), ("y^5 + y - 3", hermite_solve_plus(3))]:
    tau = sol["tau"]
    _, _, _, lam_th, _, _, _, X1, X2, X3 = jtheta_invariants(tau)
    kappa = mp.pi ** 2 / 3  # normalized modular gauge Lambda_tau = Z + tau Z
    e1, e2, e3 = kappa * X1, kappa * X2, kappa * X3
    q1, q2, q3 = -e1 / (1 - e1), -e2 / (1 - e2), -e3 / (1 - e3)
    # Cross-ratio CR(1, q3; q1, q2) = ((1 - q1)/(1 - q2)) / ((q3 - q1)/(q3 - q2))?
    # Recall c_{q_k} = q_k/(1-q_k) = -e_k, CR(1, q3; q1, q2) = (c_{q2}-c_{q3})/(c_{q1}-c_{q3})
    # Explicitly: ((q2 - q3)/(1 - q2)) / ((q1 - q3)/(1 - q1))
    cr_walls = ((q2 - q3) * (1 - q1)) / ((q1 - q3) * (1 - q2))
    err_cr = abs(cr_walls - sol["lam"])
    err_u8 = abs(sol["u"] ** 8 - sol["lam"])
    check(
        f"2-torsion wall CR(1,q3;q1,q2) = lambda(tau) = u(tau)^8 for {label}",
        err_cr < mp.mpf("1e-50") and err_u8 < mp.mpf("1e-50"),
        f"CR_err={mp.nstr(err_cr, 3)}, u8_err={mp.nstr(err_u8, 3)}, tau={mp.nstr(tau, 8)}",
    )

# II.2 Jacobi degree-5 modular equation on all 6 T_5-Hecke orbit points
u1 = sol_m1["u"]
all_v1 = [sol_m1["v_inf"]] + sol_m1["v"]
jacobi_max_err = max(
    abs(vv ** 6 - u1 ** 6 + 5 * u1 ** 2 * vv ** 2 * (vv ** 2 - u1 ** 2) + 4 * u1 * vv * (1 - u1 ** 4 * vv ** 4))
    for vv in all_v1
)
check("Jacobi degree-5 modular eq on all 6 T_5-Hecke orbit points (y^5-y-1)",
      jacobi_max_err < mp.mpf("1e-50"), f"max_err={mp.nstr(jacobi_max_err, 3)}")

# II.3 Hermite Bring-Jerrard resolvent on all 5 Phis
hermite_res_err = max(
    abs(P ** 5 - 16 * 125 * u1 ** 4 * (1 - u1 ** 8) ** 2 * P
        + 64 * mp.power(5, mp.mpf("2.5")) * u1 ** 3 * (1 - u1 ** 8) ** 2 * (1 + u1 ** 8))
    for P in sol_m1["Phis"]
)
check("Hermite degree-5 resolvent on all 5 Phis", hermite_res_err < mp.mpf("1e-46"),
      f"max_err={mp.nstr(hermite_res_err, 3)}")

# II.4 Solve ALL FIVE roots to >= 45 digits across 5 concrete quintics (real + complex roots, inside & outside disk!)
test_cases = [
    ("y^5 - y - 1 = 0 [irred S_5, t=1 > R_conv]", "minus", mp.mpf("1")),
    ("y^5 + y - 3 = 0 [irred S_5, BR(3), 5.6x outside disk]", "plus", mp.mpf("3")),
    ("y^5 + y - 2 = 0 [reducible sanity check: exact root y=1]", "plus", mp.mpf("2")),
    ("y^5 - y - 0.2 = 0 [3 real + 2 complex, inside disk]", "minus", mp.mpf("0.2")),
    ("y^5 + y - pi = 0 [transcendental t=pi -> BR(pi)]", "plus", mp.pi),
]

for label, kind, t_val in test_cases:
    sol = hermite_solve_minus(t_val) if kind == "minus" else hermite_solve_plus(t_val)
    # Also verify all 5 roots are pairwise distinct!
    min_sep = min(abs(sol["roots"][i] - sol["roots"][j]) for i in range(5) for j in range(i + 1, 5))
    check(
        f"Hermite 5-root solve: {label}",
        sol["max_res"] < mp.mpf("1e-45") and min_sep > mp.mpf("0.1"),
        f"max_res={mp.nstr(sol['max_res'], 3)}, min_sep={mp.nstr(min_sep, 4)}, Im(tau)={mp.nstr(mp.im(sol['tau']), 6)}",
    )

# Cross-check y^5 + y - 2 = 0 has root y = 1 to 50+ digits, and y^5 - y - 0.2 matches 4F3 on the small real root!
sol_p2 = hermite_solve_plus(2)
err_root1 = min(abs(r - 1) for r in sol_p2["roots"])
check("y^5 + y - 2 = 0 recovers exact rational root y = 1", err_root1 < mp.mpf("1e-52"),
      f"err={mp.nstr(err_root1, 3)}")

sol_m02 = hermite_solve_minus(mp.mpf("0.2"))
# Small real root of y^5 - y - 0.2 = 0 satisfies y = -0.2 + y^5 = -0.200322589...
# Note y^5 - y = 0.2 -> (-y) - (-y)^5 = 0.2, i.e. w = -y solves w - w^5 = 0.2 -> w = 0.2 * 4F3(..., +3125/256 * 0.2^4)!
y_small_hyp = -mp.mpf("0.2") * mp.hyper(
    [mp.mpf(1) / 5, mp.mpf(2) / 5, mp.mpf(3) / 5, mp.mpf(4) / 5],
    [mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(5) / 4],
    mp.mpf(3125) / 256 * mp.mpf("0.2") ** 4,
)
err_hyp_match = min(abs(r - y_small_hyp) for r in sol_m02["roots"])
check("Hermite matches 4F3 on small real root of y^5 - y - 0.2 = 0", err_hyp_match < mp.mpf("1e-52"),
      f"err={mp.nstr(err_hyp_match, 3)}")

# Print 40-digit values of key roots for theorem document
sol_p3 = hermite_solve_plus(3)
sol_ppi = hermite_solve_plus(mp.pi)
br3_real = mp.re([r for r in sol_p3["roots"] if abs(mp.im(r)) < mp.mpf("1e-40")][0])
brpi_real = mp.re([r for r in sol_ppi["roots"] if abs(mp.im(r)) < mp.mpf("1e-40")][0])
print(f"    [INFO] Real root of y^5 - y - 1 = 0 : {mp.nstr(x_star, 40)}")
print(f"    [INFO] BR(3) (y^5 + y - 3 = 0)      : {mp.nstr(br3_real, 40)}")
print(f"    [INFO] BR(pi) (y^5 + y - pi = 0)    : {mp.nstr(brpi_real, 40)}")


# =============================================================================
# PART III — Galois Groups, Monodromy Ladder, PSL_2(F_5), 2I Icosians, Klein J
# =============================================================================
print("\n" + "=" * 78)
print("PART III: Galois Theory, PSL_2(F_5) ~= A_5, 120 Icosians 2I & Klein J(tau)")
print("=" * 78)

y_sym = sp.Symbol("y")

# III.1 Exact Galois groups + independent Dedekind mod-p Frobenius cycle certificates!
def mod_p_cycle_type(poly_expr, p):
    facs = sp.Poly(poly_expr, y_sym, domain=sp.GF(p)).factor_list()[1]
    degs = sorted([f.degree() for f, mult in facs for _ in range(mult)])
    return tuple(degs)

for name, expr, p_5cyc, p_23cyc in [
    ("y^5 - y - 1", y_sym ** 5 - y_sym - 1, 3, 2),
    ("y^5 + y - 3", y_sym ** 5 + y_sym - 3, 7, 2),
]:
    poly = sp.Poly(expr, y_sym)
    G, is_alt = poly.galois_group()
    disc_val = int(sp.discriminant(poly))
    ct_5 = mod_p_cycle_type(expr, p_5cyc)
    ct_23 = mod_p_cycle_type(expr, p_23cyc)
    # Also find least unramified prime with cycle type (1, 1, 1, 2) = pure transposition!
    p_trans = None
    for p_cand in sp.primerange(2, 500):
        if disc_val % p_cand != 0 and mod_p_cycle_type(expr, p_cand) == (1, 1, 1, 2):
            p_trans = p_cand
            break
    check(
        f"Gal({name}) = S_5 (SymPy + Dedekind Frobenius)",
        poly.is_irreducible and G.order() == 120 and (not is_alt)
        and ct_5 == (5,) and ct_23 == (2, 3) and p_trans is not None,
        f"disc={disc_val}, |G|={G.order()}, p={p_5cyc}:{ct_5}, p={p_23cyc}:{ct_23}, p={p_trans}:(1,1,1,2)",
    )

# Reducible cautionary examples
fac_p1 = sp.factor(y_sym ** 5 + y_sym - 1)
fac_p2 = sp.factor(y_sym ** 5 + y_sym - 2)
check("y^5 + y - 1 factors as (y^2-y+1)(y^3+y^2-1)",
      sp.expand(fac_p1 - (y_sym ** 2 - y_sym + 1) * (y_sym ** 3 + y_sym ** 2 - 1)) == 0, str(fac_p1))
check("y^5 + y - 2 factors as (y-1)(y^4+y^3+y^2+y+2)",
      sp.expand(fac_p2 - (y_sym - 1) * (y_sym ** 4 + y_sym ** 3 + y_sym ** 2 + y_sym + 2)) == 0, str(fac_p2))

# III.2 Degree-deformation ladder x^n + x - t at n = 2, 3, 4, 5 (using t = 3, irreducible S_n for all n=2..5!)
expected_orders = {2: 2, 3: 6, 4: 24, 5: 120}
for n_deg, ord_exp in expected_orders.items():
    poly_n = sp.Poly(y_sym ** n_deg + y_sym - 3, y_sym)
    Gn, _ = poly_n.galois_group()
    check(
        f"5D degree-deformation ladder x^{n_deg} + x - 3 has Gal = S_{n_deg}",
        poly_n.is_irreducible and Gn.order() == ord_exp,
        f"|G|={Gn.order()}, solvable={Gn.is_solvable}",
    )

# III.3 Explicit PGL_2(F_5) ~= S_5 and PSL_2(F_5) ~= A_5 acting on P^1(F_5) (6 pts) and 5 synthemes!
P1_F5 = [0, 1, 2, 3, 4, None]  # None represents infinity


def mobius_F5(mat, pt):
    a, b, c, d = mat
    if pt is None:
        return None if c == 0 else (a * pow(c, -1, 5)) % 5
    num = (a * pt + b) % 5
    den = (c * pt + d) % 5
    return None if den == 0 else (num * pow(den, -1, 5)) % 5


def canonical_mat_PGL2_F5(a, b, c, d):
    for x in (a, b, c, d):
        if x != 0:
            inv = pow(x, -1, 5)
            return ((a * inv) % 5, (b * inv) % 5, (c * inv) % 5, (d * inv) % 5)
    return None


pgl2_mats = set()
psl2_mats = set()
qr5 = {1, 4}  # nonzero squares in F_5
for a, b, c, d in product(range(5), repeat=4):
    det = (a * d - b * c) % 5
    if det != 0:
        cm = canonical_mat_PGL2_F5(a, b, c, d)
        pgl2_mats.add(cm)
        if det in qr5:
            psl2_mats.add(cm)

# Build the 5 Hermite synthemes (partitions of P^1(F_5) into 3 pairs):
# Hermite pairing m: {inf, m}, {m+1, m+4}, {m+2, m+3} (mod 5)!
synthemes = [
    frozenset([
        frozenset([None, m]),
        frozenset([(m + 1) % 5, (m + 4) % 5]),
        frozenset([(m + 2) % 5, (m + 3) % 5]),
    ])
    for m in range(5)
]


def act_on_syntheme(mat, syn):
    return frozenset(frozenset(mobius_F5(mat, pt) for pt in pair) for pair in syn)


pgl2_perms = set()
psl2_perms = set()
for mat in pgl2_mats:
    perm = tuple(synthemes.index(act_on_syntheme(mat, s)) for s in synthemes)
    pgl2_perms.add(perm)
    if mat in psl2_mats:
        psl2_perms.add(perm)


def is_even_perm(p):
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2 == 0


check(
    "PGL_2(F_5) ~= S_5 (120) and PSL_2(F_5) ~= A_5 (60) via exact action on 5 Hermite synthemes",
    len(pgl2_mats) == 120 and len(psl2_mats) == 60
    and len(pgl2_perms) == 120 and len(psl2_perms) == 60
    and all(is_even_perm(p) for p in psl2_perms),
    f"|PGL_2|={len(pgl2_perms)}, |PSL_2|={len(psl2_perms)}, all PSL_2 even=True",
)

# III.4 Exact construction of all 120 icosians 2I subset S^3 subset H over Z[phi]
# Represent each coordinate as (a, b) meaning (a + b*sqrt(5)) / 4 (exact integer tuples!)
# Note: 1 = (4,0), 1/2 = (2,0), phi/2 = (1 + sqrt(5))/4 = (1, 1), (phi-1)/2 = (-1 + sqrt(5))/4 = (-1, 1)!
even_p4 = [p for p in permutations(range(4)) if is_even_perm(p)]
ico_set = set()
# 8 axis units (+-1, +-i, +-j, +-k)
for idx in range(4):
    for s in (-1, 1):
        v = [(0, 0)] * 4
        v[idx] = (4 * s, 0)
        ico_set.add(tuple(v))
# 16 Hurwitz half-integer units
for signs in product((-1, 1), repeat=4):
    ico_set.add(tuple((2 * s, 0) for s in signs))
hurwitz_2T = set(ico_set)  # 8 + 16 = 24 Hurwitz units 2T!
# 96 golden units: even permutations of (0, +-1/2, +-phi/2, +-(phi-1)/2)
for p in even_p4:
    for s1, s2, s3 in product((-1, 1), repeat=3):
        vals = [(0, 0), (2 * s1, 0), (s2, s2), (-s3, s3)]
        ico_set.add(tuple(vals[p[i]] for i in range(4)))


def qmul_ico(u, v):
    def mul(x, y):
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    a1, b1, c1, d1 = u
    a2, b2, c2, d2 = v
    r0 = sub(sub(sub(mul(a1, a2), mul(b1, b2)), mul(c1, c2)), mul(d1, d2))
    r1 = sub(add(add(mul(a1, b2), mul(b1, a2)), mul(c1, d2)), mul(d1, c2))
    r2 = add(add(sub(mul(a1, c2), mul(b1, d2)), mul(c1, a2)), mul(d1, b2))
    r3 = add(sub(add(mul(a1, d2), mul(b1, c2)), mul(c1, b2)), mul(d1, a2))
    # Every component must be divisible by 4!
    assert all(r[0] % 4 == 0 and r[1] % 4 == 0 for r in (r0, r1, r2, r3))
    return tuple((r[0] // 4, r[1] // 4) for r in (r0, r1, r2, r3))


def qconj_ico(u):
    return (u[0], (-u[1][0], -u[1][1]), (-u[2][0], -u[2][1]), (-u[3][0], -u[3][1]))


one_q = ((4, 0), (0, 0), (0, 0), (0, 0))
neg_one_q = ((-4, 0), (0, 0), (0, 0), (0, 0))

all_norm1 = all(qmul_ico(u, qconj_ico(u)) == one_q for u in ico_set)
all_closed = all(qmul_ico(u, v) in ico_set for u in ico_set for v in ico_set)
check(
    "120 icosians 2I subset S^3: exact norm 1 and all 14,400 products closed",
    len(ico_set) == 120 and len(hurwitz_2T) == 24 and all_norm1 and all_closed,
    f"|2I|={len(ico_set)}, |2T|={len(hurwitz_2T)}, 14400/14400 closed",
)

orders_2I = Counter()
orders_proj = Counter()
for u in ico_set:
    cur, k = u, 1
    while cur != one_q:
        cur = qmul_ico(cur, u)
        k += 1
    orders_2I[k] += 1
    cur, kp = u, 1
    while cur != one_q and cur != neg_one_q:
        cur = qmul_ico(cur, u)
        kp += 1
    orders_proj[kp] += 1

hist_2I = dict(sorted(orders_2I.items()))
hist_A5 = {k: v // 2 for k, v in sorted(orders_proj.items())}
check(
    "Exact order histograms of 2I and 2I/{+-1} ~= A_5",
    hist_2I == {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24}
    and hist_A5 == {1: 1, 2: 15, 3: 20, 5: 24},
    f"2I:{hist_2I}, A5:{hist_A5}",
)

# Verify conjugation on the 5 distinct copies of Hurwitz 2T in 2I gives 2I/{+-1} ~= A_5!
conj_2T = sorted({
    frozenset(qmul_ico(qmul_ico(g, h), qconj_ico(g)) for h in hurwitz_2T)
    for g in ico_set
}, key=lambda s: sorted(s))
perm_image = set()
kernel_2I = set()
for g in ico_set:
    perm = tuple(
        conj_2T.index(frozenset(qmul_ico(qmul_ico(g, h), qconj_ico(g)) for h in sub))
        for sub in conj_2T
    )
    perm_image.add(perm)
    if perm == (0, 1, 2, 3, 4):
        kernel_2I.add(g)

# Also count Sylow-5 subgroups (cyclic of order 5 in 2I, or order 10 generated by order-10 elements)
sylow5_subgroups = set()
for g in ico_set:
    if qmul_ico(g, g) != one_q:
        # generate cyclic subgroup
        sub = set()
        cur = one_q
        for _ in range(5):
            sub.add(cur)
            cur = qmul_ico(cur, g)
        if cur == one_q and len(sub) == 5:
            sylow5_subgroups.add(frozenset(sub))

check(
    "2I conjugation on 5 Hurwitz 2T copies -> exact isomorphism 2I/{+-1} ~= A_5; 6 Sylow-5 subgroups",
    len(conj_2T) == 5 and len(perm_image) == 60
    and all(is_even_perm(p) for p in perm_image)
    and kernel_2I == {one_q, neg_one_q}
    and len(sylow5_subgroups) == 6,
    f"5 copies of 2T, |im|={len(perm_image)}, ker={{+-1}}, #Syl_5={len(sylow5_subgroups)}",
)

# III.5 Klein's icosahedral identity J(tau) = j(tau)/1728 = Z(R(tau)) to >= 50 digits!
for tau_label, tau_k in [("generic 0.27+1.43i", mp.mpc("0.27", "1.43")), ("quintic y^5-y-1 tau", sol_m1["tau"])]:
    w = rogers_ramanujan(tau_k)
    f_w = w * (w ** 10 + 11 * w ** 5 - 1)
    H_w = -(w ** 20 - 228 * w ** 15 + 494 * w ** 10 + 228 * w ** 5 + 1)
    T_w = w ** 30 + 522 * w ** 25 - 10005 * w ** 20 - 10005 * w ** 10 - 522 * w ** 5 + 1
    syz_err = abs(T_w ** 2 + H_w ** 3 - 1728 * f_w ** 5) / max(1, abs(H_w ** 3))
    Z_w = H_w ** 3 / (1728 * f_w ** 5)
    _, _, _, _, _, _, j_k, _, _, _ = jtheta_invariants(tau_k)
    rel_err_J = abs(j_k / 1728 - Z_w) / abs(j_k / 1728)
    # Also verify continued fraction directly
    cf = mp.mpf(1)
    q_t_k = mp.exp(2 * mp.pi * 1j * tau_k)
    for n in range(150, 0, -1):
        cf = 1 + (q_t_k ** n) / cf
    R_cf = mp.exp(2 * mp.pi * 1j * tau_k / 5) / cf
    cf_err = abs(w - R_cf)
    check(
        f"Klein icosahedral J(tau) = Z(R(tau)) & syzygy at {tau_label}",
        syz_err < mp.mpf("1e-50") and rel_err_J < mp.mpf("1e-50") and cf_err < mp.mpf("1e-50"),
        f"syz={mp.nstr(syz_err, 3)}, rel_J={mp.nstr(rel_err_J, 3)}, cf={mp.nstr(cf_err, 3)}",
    )


# =============================================================================
# PART IV — Iterated Antiderivative Polynomial Tower I^m[BR](z)
# =============================================================================
print("\n" + "=" * 78)
print("PART IV: Iterated Antiderivative Polynomial Tower I^m[BR](z)")
print("=" * 78)

z_sym = sp.Symbol("z")
P_tower = [y_sym]  # P_0(y) = y
for m in range(1, 6):
    P_prev = P_tower[-1]
    P_m = sp.expand(sp.integrate(P_prev * (5 * y_sym ** 4 + 1), (y_sym, 0, y_sym)))
    P_tower.append(P_m)

# Verify exact two-term recurrence (m + 1 + 4j)*c_{m,j} = c_{m-1,j} + 5*c_{m-1,j-1} & boundaries
c_table = {(0, 0): sp.Rational(1)}
rec_ok = True
diff_ok = True
for m in range(1, 6):
    # Differentiation check d/dz P_m(BR(z)) = P_m'(y)/(5y^4+1) == P_{m-1}(y)
    if sp.simplify(sp.diff(P_tower[m], y_sym) / (5 * y_sym ** 4 + 1) - P_tower[m - 1]) != 0:
        diff_ok = False
    for j in range(m + 1):
        c_val = (c_table.get((m - 1, j), sp.Rational(0)) + 5 * c_table.get((m - 1, j - 1), sp.Rational(0))) / (
            m + 1 + 4 * j
        )
        c_table[(m, j)] = c_val
    P_from_c = sum(c_table[(m, j)] * y_sym ** (m + 1 + 4 * j) for j in range(m + 1))
    if sp.expand(P_from_c - P_tower[m]) != 0:
        rec_ok = False
    # Boundary closed forms
    if c_table[(m, 0)] != sp.Rational(1, sp.factorial(m + 1)):
        rec_ok = False
    prod_5r1 = sp.Integer(1)
    for r in range(1, m + 1):
        prod_5r1 *= (5 * r + 1)
    if c_table[(m, m)] != sp.Rational(5 ** m, prod_5r1):
        rec_ok = False

check("Exact polynomial tower P_m(y), recurrence & boundaries for m = 1..5", rec_ok and diff_ok,
      "all symbolic identities == 0")

# Exact reduction mod y^5 + y - z into Q[z][BR(z)] (deg <= 4 in y)
for m in range(1, 4):
    rem_m = sp.rem(sp.Poly(P_tower[m], y_sym, domain=sp.QQ[z_sym]),
                   sp.Poly(y_sym ** 5 + y_sym - z_sym, y_sym, domain=sp.QQ[z_sym]))
    print(f"    [INFO] I^{m}[BR](z) = {P_tower[m]}")
    print(f"           mod(y^5+y-z) = {sp.collect(sp.expand(rem_m.as_expr()), y_sym)}")

# Check m=1 identity I^1[BR](z) = (5/6)*z*y - (1/3)*y^2 explicitly
rem1 = sp.rem(sp.Poly(P_tower[1], y_sym, domain=sp.QQ[z_sym]),
              sp.Poly(y_sym ** 5 + y_sym - z_sym, y_sym, domain=sp.QQ[z_sym])).as_expr()
check("I^1[BR](z) = (5/6)*z*BR(z) - (1/3)*BR(z)^2",
      sp.simplify(rem1 - (sp.Rational(5, 6) * z_sym * y_sym - sp.Rational(1, 3) * y_sym ** 2)) == 0)

# Numerical 45-digit quadrature check inside (z0=0.4) AND outside (z0=3.0) the 4F3 disk!
P1_fn = lambda yy: mp.mpf(5) / 6 * yy ** 6 + mp.mpf(1) / 2 * yy ** 2
P2_fn = lambda yy: mp.mpf(25) / 66 * yy ** 11 + mp.mpf(10) / 21 * yy ** 7 + mp.mpf(1) / 6 * yy ** 3

for z0_str in ["0.4", "3.0"]:
    z0 = mp.mpf(z0_str)
    y0 = br_real(z0)
    int1_quad = mp.quad(br_real, [0, z0])
    int1_poly = P1_fn(y0)
    int2_quad = mp.quad(lambda t: P1_fn(br_real(t)), [0, z0])
    int2_poly = P2_fn(y0)
    err1 = abs(int1_quad - int1_poly)
    err2 = abs(int2_quad - int2_poly)
    check(
        f"Numerical quadrature of I^1[BR] and I^2[BR] at z0={z0_str}",
        err1 < mp.mpf("1e-45") and err2 < mp.mpf("1e-45"),
        f"err1={mp.nstr(err1, 3)}, err2={mp.nstr(err2, 3)}",
    )

# =============================================================================
# Summary
# =============================================================================
elapsed = time.perf_counter() - t_start
print("\n" + "=" * 78)
print(f"SUMMARY: {passed} PASSED, {failed} FAILED in {elapsed:.2f} s")
print("=" * 78)
assert failed == 0, f"{failed} checks failed!"
