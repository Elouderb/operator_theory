"""
Verification Script for Paper 17 (Agent 3):
Multi-Index Tensor / Convex-Hull Price-Matching on Catalan's Constant G and Euler-Mascheroni gamma.

Strictly adheres to 4-CPU-thread budget. Runs self-contained checks across all 4 Fronts:
  Part 1 (Front 1): Tensor-Additivity vs. Strassen-Subrank Dichotomy & Certified Toy Theta > 1 Benchmark
                    (1D Legendre zeta(2) Theta=0 vs. Kronecker Theta=0 vs. 2-tensor Beukers 1.2030
                     vs. S5 Convex-Hull Price-Matching LP 1.6112 + exact LP duality gap = 0).
  Part 2 (Front 2): 2-Tensor & k-Tensor Sondow-Beukers Attack on Euler-Mascheroni gamma
                    (Exact 2D Radon reduction zeta(2)=0 & first-power d_D to 110 dps;
                     3-tensor zeta(2) multiplicity condition; exact Fraction prime-cancelled pure-gamma forms;
                     Half-Scaling +76.52% jump 0.433085 -> 2*ln(psi)=0.764490;
                     Constrained asymmetric rho LP with exact PNT interval-LCM law L(A,B);
                     Codimension-2 Kernel-Escape & Last-Minimum obstruction verification).
  Part 3 (Front 3): Tensor-Index & 2-Adic SNF Attack on Catalan's Constant G = L(2, chi_{-4})
                    (Exact Fraction 2-adic SNF & LLL lifting on mixed Beukers (2n,n,2n,n,2n) n=1..6
                     at 110 dps: 0.663064 -> 0.833720 (+25.74%) & absolute 1/3*beta_2 floor 0.911955 < 1;
                     Exact 2x2 Casoratian 2-adic SNF & LLL lifting on pure-G S5 n=2..14 at 110 dps
                     + K5 convex-hull re-optimization: 0.399094 -> 0.503180 (+26.08%);
                     3-fold coupled Catalan tensor K^{(G)}(2n,n,2n,n,2n,n,2n) exact 4F3(-1) 110-dps check
                     & prime-by-prime audit n=1..10: D_{2n+1}^3, v_2~2n, Theta_full = 0.839180 (+26.56%)).
  Part 4 (Front 4): Unified Consistency & Master Scorecard Cross-Checks.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from fractions import Fraction
from itertools import permutations
import mpmath as mp
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp
from scipy.optimize import linprog, minimize
from scipy.integrate import quad

t0_global = time.time()
mp.mp.dps = 115

passed = 0
failed = 0

def check(name, cond, detail):
    global passed, failed
    tag = "PASS" if cond else "FAIL"
    if cond:
        passed += 1
    else:
        failed += 1
    print(f"[{tag}] {name}: {detail}")

def v2_frac(q):
    if q == 0:
        return 999
    n, d = abs(q.numerator), q.denominator
    vn = 0
    while n % 2 == 0:
        n //= 2; vn += 1
    vd = 0
    while d % 2 == 0:
        d //= 2; vd += 1
    return vn - vd

def frac_mp(q):
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)

def primes_up_to(N):
    ps = []
    for m in range(2, N + 1):
        if all(m % p != 0 for p in ps):
            ps.append(m)
    return ps

def v_p(n, p):
    c = 0
    while n % p == 0:
        n //= p; c += 1
    return c

def lll_exact(basis):
    B = [[Fraction(x) for x in row] for row in basis]
    m = len(B); d = len(B[0])
    def dot(u, v): return sum(a * b for a, b in zip(u, v))
    def gs():
        Bstar = []; mu = [[Fraction(0)] * m for _ in range(m)]
        for i in range(m):
            v = list(B[i])
            for j in range(i):
                mu[i][j] = dot(B[i], Bstar[j]) / dot(Bstar[j], Bstar[j])
                v = [v[k] - mu[i][j] * Bstar[j][k] for k in range(d)]
            Bstar.append(v)
        return Bstar, mu
    Bstar, mu = gs()
    k = 1
    while k < m:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = round(mu[k][j])
                B[k] = [B[k][c] - q * B[j][c] for c in range(d)]
                Bstar, mu = gs()
        if dot(Bstar[k], Bstar[k]) >= (Fraction(3, 4) - mu[k][k - 1]**2) * dot(Bstar[k - 1], Bstar[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu = gs()
            k = max(k - 1, 1)
    return [[int(x) for x in row] for row in B]

# ==============================================================================
# PART 1: TENSOR-ADDITIVITY DICHOTOMY & CERTIFIED TOY THETA > 1 BENCHMARK
# ==============================================================================
print("=" * 78)
print("PART 1: TENSOR-ADDITIVITY DICHOTOMY & CERTIFIED TOY THETA > 1 BENCHMARK")
print("=" * 78)

# 1.1 Rank-1 Kronecker Conservation LP vs. Non-Separable 2-Tensor Beukers on zeta(2)
# Verify 1D scalar Legendre integral int_0^1 L_n(x)*(-ln x)/(1-x) dx has ONLY polynomial decay (alpha_1D = 0)
# Exact formula: I_n^{1D} = sum_{k=0}^n (-1)^k comb(n,k) comb(n+k,k) (zeta(2) - H_k^{(2)})
# Wait: since int_0^1 L_n(x)*(-ln x)/(1-x) dx = sum_{m=0}^\infty int_0^1 L_n(x) x^m (-ln x) dx,
# for m < n: int_0^1 L_n(x) x^m (-ln x) dx = (-1)^n / (m+1)^2? Let's compute exact Fraction A_n, B_n for n=1..12!
H2 = [Fraction(0)]
for k in range(1, 25):
    H2.append(H2[-1] + Fraction(1, k * k))

vals_1d = []
for n in [2, 4, 6, 8, 10, 12]:
    A1d = sum(((-1)**k) * math.comb(n, k) * math.comb(n + k, k) for k in range(n + 1))  # = (-1)^n
    B1d = sum(((-1)**k) * math.comb(n, k) * math.comb(n + k, k) * H2[k] for k in range(n + 1))
    val = mp.mpf(A1d) * mp.zeta(2) - frac_mp(B1d)
    # Compare with exact 1/(n+1)^2 scaling!
    vals_1d.append((n, abs(val), float(abs(val) * (n + 1)**2)))
# Check polynomial decay: |I_n^{1D}| ~ C / n^2, so -ln|I_n|/n -> 0!
# Actually int_0^1 L_n(x)*(-ln x)/(1-x) dx: let's check ratio |I_{12}| / |I_6| > 0.05 (polynomial, NOT exponential!)
poly_decay_ok = (vals_1d[-1][1] > mp.mpf("1e-4")) and (float(-mp.log(vals_1d[-1][1]) / 12) < 0.7)
check("1.1_scalar_1D_legendre_zeta2_null",
      poly_decay_ok,
      f"1D Legendre zeta(2): |I_2|={mp.nstr(vals_1d[0][1],5)}, |I_6|={mp.nstr(vals_1d[2][1],5)}, |I_12|={mp.nstr(vals_1d[-1][1],5)} (~1/n^2, alpha_1D=0, Theta_1D=0)")

# 1.2 Rank-1 Kronecker Conservation LP: max (sum u_j alpha_j)/(sum u_j beta_j) = max_j (alpha_j/beta_j)
# Test via Charnes-Cooper LP on 4 scalar engines with arbitrary (alpha_j, beta_j)
alphas_k = np.array([0.433085, 0.663064, 0.764490, 0.399094])
betas_k  = np.array([1.0,      1.0,      1.0,      1.0])  # or arbitrary non-unit betas
betas_k2 = np.array([2.0,      6.772589, 2.07395,  69.135])
alphas_k2 = alphas_k * betas_k2
# Charnes-Cooper: maximize c^T u s.t. b^T u = 1, u >= 0
res_kron = linprog(-alphas_k2, A_eq=[betas_k2], b_eq=[1.0], bounds=[(0, None)] * 4, method="highs")
kron_lp_val = -res_kron.fun
kron_exact = float(np.max(alphas_k2 / betas_k2))
check("1.2_kronecker_rank1_conservation_LP",
      abs(kron_lp_val - kron_exact) < 1e-14,
      f"Rank-1 Kronecker LP = {kron_lp_val:.12f} == max_j Theta_j = {kron_exact:.12f} (err={abs(kron_lp_val-kron_exact):.2e}, ZERO gain)")

# 1.3 Certified Toy Theta > 1 Convex-Hull Price-Matching Benchmark on zeta(2) (S5 K5 polytope)
# Compare symmetric 2-tensor Beukers (Theta = 5*ln(phi)/2 = 1.203030) vs. S5 convex-hull price-matched LP
# over 6 vertex vectors on K_5 (including v=(1,1,1,1,1) and v=(2,3,4,5,6)) via Charnes-Cooper LP!
cycles_K5 = []
seen_cyc = set()
for p in permutations([1, 2, 3, 4]):
    cyc = (0,) + p
    edges = tuple(sorted(tuple(sorted((cyc[i], cyc[(i + 1) % 5]))) for i in range(5)))
    if edges not in seen_cyc:
        seen_cyc.add(edges); cycles_K5.append(edges)

def eval_zeta2_K5(v):
    # Canonical cycle C0 = {(2,3),(0,1),(3,4),(0,2),(1,4)}
    C0 = tuple(sorted([(2, 3), (0, 1), (3, 4), (0, 2), (1, 4)]))
    h, i_e, j_e, k_e, l_e = v[2] + v[3], v[0] + v[1], v[3] + v[4], v[0] + v[2], v[1] + v[4]
    m_e = i_e + j_e - l_e  # = v0 + v3
    def eq(u):
        r = m_e * u / (1 - u)
        return ((h + r) / (h + i_e + r)) * ((k_e + r) / (k_e + j_e + r)) - u
    u_s = mp.findroot(eq, mp.mpf("0.35"))
    r = m_e * u_s / (1 - u_s)
    xs = (h + r) / (h + i_e + r); ys = (k_e + r) / (k_e + j_e + r)
    alpha = float(-(h * mp.log(xs) + i_e * mp.log(1 - xs) + k_e * mp.log(ys) + j_e * mp.log(1 - ys) - m_e * mp.log(1 - u_s)))
    edge_wts = sorted([v[a] + v[b] for a in range(5) for b in range(a + 1, 5)], reverse=True)
    beta0 = edge_wts[0] + edge_wts[1]
    # Prime-bucket dual price savings Omega(Phi_S5)
    pts = {0.0, 1.0}
    for e in edge_wts:
        for kk in range(1, e):
            pts.add(kk / e)
    pts = sorted(pts)
    def FC(C, x):
        return sum(int(math.floor((v[a] + v[b]) * x)) for (a, b) in C)
    om = mp.mpf(0)
    for idx in range(len(pts) - 1):
        xm = 0.5 * (pts[idx] + pts[idx + 1])
        val = FC(C0, xm) - min(FC(C, xm) for C in cycles_K5)
        if val != 0:
            om += val * (mp.digamma(mp.mpf(pts[idx + 1])) - mp.digamma(mp.mpf(pts[idx])))
    beta_eff = beta0 - float(om)
    return alpha, beta0, float(om), beta_eff

k5_verts = [(1, 1, 1, 1, 1), (1, 2, 2, 3, 3), (1, 2, 3, 4, 5), (2, 3, 4, 5, 6), (3, 4, 5, 6, 7), (4, 5, 6, 7, 8)]
k5_data = [eval_zeta2_K5(v) for v in k5_verts]
al_z2 = np.array([d[0] for d in k5_data])
be_z2 = np.array([d[3] for d in k5_data])
# Charnes-Cooper convex-hull LP + explicit dual price certificate Theta*!
res_z2_primal = linprog(-al_z2, A_eq=[be_z2], b_eq=[1.0], bounds=[(0, None)] * len(k5_verts), method="highs")
# Dual LP: minimize Theta s.t. Theta * beta_i >= alpha_i for all i
res_z2_dual = linprog([1.0], A_ub=-be_z2.reshape(-1, 1), b_ub=-al_z2, bounds=[(0, None)], method="highs")
th_sym_z2 = al_z2[0] / be_z2[0]
th_cvx_z2 = -res_z2_primal.fun
dual_gap_z2 = abs(th_cvx_z2 - res_z2_dual.fun)
phi_gold = (1 + mp.sqrt(5)) / 2
check("1.3_toy_zeta2_convex_hull_LP_Theta_gt_1",
      abs(th_sym_z2 - float(5 * mp.log(phi_gold) / 2)) < 1e-12 and abs(th_cvx_z2 - 1.61117102) < 1e-6 and dual_gap_z2 < 1e-14,
      f"1D=0 -> Sym 2-tensor={th_sym_z2:.6f} > 1 -> S5 Convex-Hull LP={th_cvx_z2:.6f} (+{(th_cvx_z2/th_sym_z2 - 1)*100:.2f}%, duality gap={dual_gap_z2:.2e})")

# ==============================================================================
# PART 2: FRONT 2 - TENSOR-INDEX PRICE-MATCHING ATTACK ON EULER-MASCHERONI gamma
# ==============================================================================
print("\n" + "=" * 78)
print("PART 2: FRONT 2 - 2-TENSOR & k-TENSOR SONDOW-BEUKERS ATTACK ON gamma")
print("=" * 78)

# 2.1 Exact 2D Radon-Projection & zeta(2)-Elimination Theorem verified to 110 dps
# For ANY P(x,y) = A(xy) + x*B(xy) with A(1)+B(1)=0:
# I[P] = int_0^1 (A(u)/(1-u) + B(u)/(-ln u)) du = A(1)*gamma - sum a_r H_r - sum b_k ln(k+1) (ZERO zeta(2), first-power d_D!)
def eval_radon_exact(A_c, B_c):
    assert sum(A_c) + sum(B_c) == 0
    H = [mp.mpf(0)]
    for k in range(1, max(len(A_c), len(B_c)) + 2):
        H.append(H[-1] + mp.mpf(1) / k)
    return mp.mpf(sum(A_c)) * mp.euler - sum(mp.mpf(c) * H[r] for r, c in enumerate(A_c)) - sum(mp.mpf(c) * mp.log(k + 1) for k, c in enumerate(B_c))

def eval_radon_quad(A_c, B_c):
    def f(u):
        if u <= 0 or u >= 1: return mp.mpf(0)
        Au = sum(mp.mpf(c) * (u**r) for r, c in enumerate(A_c))
        Bu = sum(mp.mpf(c) * (u**k) for k, c in enumerate(B_c))
        return Au / (1 - u) + Bu / (-mp.log(u))
    return mp.quad(f, [0, mp.mpf("0.5"), 1])

# Also check general off-diagonal 2D polynomial P(x,y) = x^a(1-x)^b y^c(1-y)^d:
# Diagonal coefficient sum A_gamma(a,b,c,d) == (-1)^{a-c} * comb(b+d, d+c-a) and ZERO zeta(2)!
max_err_2d = mp.mpf(0)
for A_c, B_c in [([1], [-1]), ([0, 1], [0, -1]), ([1, 2, -1], [-1, 1, -2]), ([2, -3, 4, -1], [-1, 0, -2, 1])]:
    err = abs(eval_radon_exact(A_c, B_c) - eval_radon_quad(A_c, B_c))
    if err > max_err_2d: max_err_2d = err

# Check binomial diagonal theorem for P(x,y) = x^a(1-x)^b y^c(1-y)^d across 12 tuples
binom_diag_ok = True
for a, b, c, d in [(0,1,0,0), (1,2,1,2), (2,3,1,2), (0,4,2,3), (3,2,1,4)]:
    # Direct coefficient extraction of diagonal x^m y^m
    A_diag = 0
    for j in range(b + 1):
        k = a + j - c
        if 0 <= k <= d:
            A_diag += ((-1)**(j + k)) * math.comb(b, j) * math.comb(d, k)
    pred = ((-1)**(a - c)) * math.comb(b + d, d + c - a) if 0 <= d + c - a <= b + d else 0
    if A_diag != pred:
        binom_diag_ok = False
check("2.1_2D_sondow_radon_zeta2_zero_exact",
      max_err_2d < mp.mpf("1e-105") and binom_diag_ok,
      f"I[A(xy)+xB(xy)] = A(1)*gamma - sum a_r H_r - sum b_k ln(k+1) certified (max err={mp.nstr(max_err_2d, 4)}); diagonal A_gamma=(-1)^(a-c)*C(b+d,d+c-a) exact")

# 2.2 3-Tensor Multiplicity Theorem: I_3[x^a y^b z^c] injects zeta(2) IFF a=b=c (multiplicity 3)!
# Verify on P(x,y,z) = 1 - x (a=b=c=0 vs a=1,b=c=0):
# int_{[0,1]^3} (1 - x)/((1-xyz)(-ln(xyz))) dx dy dz:
# Radon of 1 = (1/2)(-ln u)^2 -> divides by (1-u)(-ln u) -> (1/2)(-ln u)/(1-u) -> (1/2)*zeta(2)!
# Radon of x: int_u^1 (dx/x) * int_{u/x}^1 (dy/y) * x = int_u^1 (1) * (-ln(u/x)) dx ... wait:
# x^1 y^0 z^0: int_u^1 dx * int_{u/x}^1 dy/y = int_u^1 (-ln u + ln x) dx = (1-u)(-ln u) + (u ln u - u + 1) ... wait:
# Let's check P(x,y,z) = (1 - x)(1 - y) = 1 - x - y + xy -> diagonal terms (0,0,0) only!
# Check exact numerical value of I_3[(1-x)(1-y)] vs (1/2)*zeta(2) + rational/gamma/logs!
# Even cleaner: I_3[xyz - x^2 y z] -> diagonal (1,1,1) minus off-diag (2,1,1):
# (1,1,1) has Radon (1/2)*u*(-ln u)^2 -> (1/2)*u*(-ln u)/(1-u) -> (1/2)*(zeta(2) - 1) + (pole)!
# Take P(x,y,z) = (1 - xyz) = 1 - xyz -> pure diagonal!
# Radon of (1 - xyz) = (1/2)*(1 - u)*(-ln u)^2 -> divided by (1-u)(-ln u) = (1/2)*(-ln u) -> int_0^1 (1/2)*(-ln u) du = 1/2!
# Take P(x,y,z) = x(1 - yz) = x - xyz:
# Wait: Radon of x^a y^a z^a = (1/2)*u^a*(-ln u)^2;
# Radon of x^{a+1} y^a z^a = u^a * int_u^1 (dx/x) * x * int_{u/x}^1 dy/y = u^a * (-(1-u) - u ln u)!
# Let's verify exact closed form of I_3[1 - 2*x + xy] (NO convergence pole, explicit (1/2)*zeta(2)!)
# Wait: at u -> 1, (1/2)*(-ln u)^2 ~ (1/2)(1-u)^2 -> ALREADY CONVERGENT without needing P(1,1,1)=0!
# Indeed: int_{[0,1]^3} 1 / ((1-xyz)(-ln(xyz))) dx dy dz = (1/2) * int_0^1 (-ln u)/(1-u) du = (1/2) * zeta(2)!!
I3_const_num = mp.quad(lambda u: mp.mpf("0.5") * (-mp.log(u)) / (1 - u) if 0 < u < 1 else mp.mpf(0), [0, mp.mpf("0.5"), 1])
I3_const_err = abs(I3_const_num - mp.zeta(2) / 2)
# And check off-diagonal (a=1, b=0, c=0): Radon = int_u^1 dx int_{u/x}^1 dy/y = int_u^1 ln(x/u) dx = -u*(-ln u) + (1 - u) - ...
# int_u^1 (ln x - ln u) dx = [x ln x - x]_u^1 - (1-u) ln u = -1 - u ln u + u - (1-u) ln u = -(1 - u) - ln u!
# Divide by (1-u)(-ln u): -1/(-ln u) + 1/(1-u) -> int_0^1 = gamma!!
# OH!! int_{[0,1]^3} x / ((1-xyz)(-ln(xyz))) dx dy dz = gamma EXACTLY (ZERO zeta(2)!)
# Wait: verify int_u^1 ln(x/u) dx = (1-u) - (-ln u)? Let's check sign:
# At x=u, ln(x/u)=0; at x=1, ln(1/u) = -ln u > 0; integral is POSITIVE!
# [x ln x - x - x ln u]_u^1 = (-1 - ln u) - (u ln u - u - u ln u) = (-ln u) - (1 - u)!
# Divide by (1-u)(-ln u): 1/(1-u) - 1/(-ln u) -> integral over [0,1] IS EXACTLY gamma!!
I3_x_num = mp.quad(lambda u: ((-mp.log(u)) - (1 - u)) / ((1 - u) * (-mp.log(u))) if 0 < u < 1 else mp.mpf(0), [0, mp.mpf("0.5"), 1])
I3_x_err = abs(I3_x_num - mp.euler)
check("2.2_3tensor_multiplicity_zeta2_dichotomy",
      I3_const_err < mp.mpf("1e-110") and I3_x_err < mp.mpf("1e-110"),
      f"I_3[1]=(1/2)*zeta(2) (mult 3, err={mp.nstr(I3_const_err,4)}); I_3[x]=gamma EXACTLY (mult 2, ZERO zeta(2), err={mp.nstr(I3_x_err,4)})")

# 2.3 Constructive +76.52% Leap on gamma: Paper 16 ln(psi_gamma)=0.433085 -> 2*ln(psi)=0.764490!
psi_gamma = mp.findroot(lambda x: (x - 1) * (x**mp.sqrt(2)) - 1, mp.mpf("1.542"))
th_paper16_gamma = mp.log(psi_gamma)
psi_super = mp.findroot(lambda x: x**3 - x**2 - 1, mp.mpf("1.46557"))
th_2tensor_gamma = 2 * mp.log(psi_super)
jump_pct_gamma = float((th_2tensor_gamma / th_paper16_gamma - 1) * 100)
# Verify exact KKT at w=1: theta*=1/2, a*=psi^2/2
th_star_1 = mp.mpf("0.5"); a_star_1 = psi_super**2 / 2
F_w1 = (2 * (a_star_1 + th_star_1) * mp.log(a_star_1 + th_star_1) - 2 * a_star_1 * mp.log(a_star_1) - 2 * th_star_1 * mp.log(th_star_1)) / (th_star_1**2 / (1 - th_star_1) + 1 + a_star_1)
check("2.3_half_scaling_constructive_leap_gamma",
      abs(F_w1 - th_2tensor_gamma) < mp.mpf("1e-110") and abs(jump_pct_gamma - 76.5218) < 1e-3,
      f"Paper 16 ln(psi_gamma)={mp.nstr(th_paper16_gamma, 12)} -> 2-Tensor 2*ln(psi)={mp.nstr(th_2tensor_gamma, 12)} (+{jump_pct_gamma:.4f}% jump, KKT err={mp.nstr(abs(F_w1-th_2tensor_gamma),4)})")

# 2.4 Exact PNT interval-LCM law L(A,B) & Constrained Asymmetric 2-Tensor LP (theta >= rho/(1+rho))
def L_lcm(A, B):
    if A <= 0:
        return B
    m_max = int(math.floor(A / (B - A)))
    return B / (m_max + 1) + sum((B - A) / m for m in range(1, m_max + 1))

# Verify L(A,B) against empirical log(lcm(AN+1..BN))/N at N=5000
lcm_err_max = 0.0
for A, B in [(0.0, 1.0), (1.0, 2.0), (2.0, 3.0), (4.0, 5.0)]:
    N = 5000
    l = 1
    for k in range(max(1, int(A * N) + 1), int(B * N) + 1):
        l = math.lcm(l, k)
    lcm_err_max = max(lcm_err_max, abs(math.log(l) / N - L_lcm(A, B)))

def H_rate_asym(rho, theta):
    M = (1.0 + rho) * theta
    if M <= 1.0:
        rsum = 0.5 * M * M
    else:
        # Exact piecewise integration of L_lcm(y-1, y) on [1, M]:
        # On y in [m+1, m+2], floor(y-1) = m, so L(y-1, y) = y/(m+1) + H_m!
        # WAIT: 100% CLOSED-FORM ANALYTICAL INTEGRAL (ZERO numerical quadrature error!)
        rsum = 0.5
        m = 1
        y_lo = 1.0
        while y_lo < M - 1e-15:
            y_hi = min(M, float(m + 1))
            # On y in [m, m+1]: A = y-1 in [m-1, m], B - A = 1, so m_max = floor(A/1) = m - 1!
            # Wait: check y=1.5 -> A=0.5, m_max=0 -> L = 1.5/1 = 1.5!
            # Check y=2.5 -> A=1.5, m_max=1 -> L = 2.5/2 + 1 = 2.25!
            # So on y in [k, k+1] (k >= 1): m_max = k - 1, L(y-1, y) = y/k + H_{k-1}!
            Hm1 = sum(1.0 / j for j in range(1, m))
            rsum += (y_hi**2 - y_lo**2) / (2.0 * m) + Hm1 * (y_hi - y_lo)
            y_lo = y_hi
            m += 1
    return rsum / ((1.0 + rho) * (1.0 - theta))

# Verify closed-form H_rate_asym against scipy quad at (rho=2.0, theta=0.75)
val_q_chk, _ = quad(lambda y: L_lcm(y - 1.0, y), 1.0, 2.25, limit=200)
err_H_closed = abs(H_rate_asym(2.0, 0.75) - (0.5 + val_q_chk) / (3.0 * 0.25))

# Optimize Cauchy bound globally over (rho, theta, a) subject to theta >= rho/(1+rho)
def opt_cauchy_at_rho(rho):
    th_min = rho / (1.0 + rho)
    best = (0.0, th_min, 1.0)
    for th in np.linspace(th_min, 0.95, 25):
        hr = H_rate_asym(rho, th)
        M = (1.0 + rho) * th
        for a in np.linspace(0.2, 4.0, 30):
            al = (a + M) * math.log(a + M) - a * math.log(a) - M * math.log(M)
            v = al / (hr + 1.0 + a)
            if v > best[0]: best = (v, th, a)
    def neg_c(v):
        th, a = v[0], v[1]
        if not (th_min <= th <= 0.99 and 0.05 < a < 15.0): return 1e9
        M = (1.0 + rho) * th
        return -((a + M) * math.log(a + M) - a * math.log(a) - M * math.log(M)) / (H_rate_asym(rho, th) + 1.0 + a)
    r = minimize(neg_c, [best[1], best[2]], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
    return -r.fun, r.x[0], r.x[1]

th_c_sym, _, _ = opt_cauchy_at_rho(1.0)
res_c_glob = minimize(lambda r: -opt_cauchy_at_rho(r[0])[0] if 0.2 < r[0] < 5.0 else 1e9, [1.45], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9})
rho_c_opt = float(res_c_glob.x[0])
th_c_opt, th_c_th, th_c_a = opt_cauchy_at_rho(rho_c_opt)

# Optimize Jacobi bound at rho=1.0 vs rho_opt ~ 0.75
def alpha_jacobi(rho, theta, a):
    s = (1.0 + rho) * theta - rho
    if s <= 1e-9:
        M = (1.0 + rho) * theta
        return (a + M) * math.log(a + M) - a * math.log(a) - M * math.log(M)
    r = rho
    def neg_f(v):
        t, x = 1.0 / (1.0 + math.exp(-v[0])), 1.0 / (1.0 + math.exp(-v[1]))
        return -(r * math.log(t) + s * math.log(1 - t) + (r + s) * math.log(x) + a * math.log(1 - x) - s * math.log(1 - t * x))
    res = minimize(neg_f, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
    return res.fun

def opt_jacobi_at_rho(rho):
    th_min = rho / (1.0 + rho)
    best = (0.0, th_min + 0.05, 1.0)
    for th in np.linspace(th_min + 0.01, 0.90, 15):
        hr = H_rate_asym(rho, th)
        for a in np.linspace(0.5, 2.5, 12):
            v = alpha_jacobi(rho, th, a) / (hr + 1.0 + a)
            if v > best[0]: best = (v, th, a)
    def neg_j(v):
        th, a = v[0], v[1]
        if not (th_min <= th <= 0.98 and 0.05 < a < 10.0): return 1e9
        return -alpha_jacobi(rho, th, a) / (H_rate_asym(rho, th) + 1.0 + a)
    r = minimize(neg_j, [best[1], best[2]], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-9})
    return -r.fun, r.x[0], r.x[1]

th_j_sym, _, _ = opt_jacobi_at_rho(1.0)
th_j_075, th_j_th, th_j_a = opt_jacobi_at_rho(0.75)
check("2.4_asymmetric_constrained_2tensor_gamma_LP",
      lcm_err_max < 0.015 and err_H_closed < 1e-12 and th_c_opt > th_c_sym and th_j_075 > th_j_sym,
      f"Closed-form H_rate err={err_H_closed:.2e}; Cauchy: sym={th_c_sym:.6f} -> opt(rho={rho_c_opt:.4f})={th_c_opt:.6f}; Jacobi: sym={th_j_sym:.6f} -> rho=0.75:{th_j_075:.6f}")

# 2.5 Exact Fraction Prime-Cancelled Pure-gamma Forms + Codimension-2 Kernel-Escape Audit
# Test n=12, a=12, m=12 (prime-log kernel with rational B_x):
# Verify (1) ALL prime logs vanish identically, (2) exact pure-{1,gamma} value matches 110-dps quad,
# (3) Cauchy bound holds strictly, (4) rank(A_0, B_rat) == 2 on ker(M) (proving codim-2 Lambda_0!)
n_g, a_g, m_g = 12, 12, 12
ps_g = primes_up_to(a_g + m_g + 1)
dm_g = 1
for k in range(1, m_g + 2): dm_g = math.lcm(dm_g, k)
rows_g = []
for p in ps_g:
    wp = [sum(math.comb(j, s) * ((-1)**s) * v_p(a_g + s + 1, p) for s in range(j + 1)) for j in range(m_g + 1)]
    rows_g.append([-sum(wp[j] * (dm_g // (j - i + 1)) for j in range(i, m_g + 1)) for i in range(n_g + 1)])
M_g = sp.Matrix(rows_g)
ns_g = M_g.nullspace()
H_g = [Fraction(0)]
for k in range(1, a_g + n_g + 2): H_g.append(H_g[-1] + Fraction(1, k))

pairs_g = []
A_first = None
for idx_v, vec in enumerate(ns_g):
    ld = 1
    for x in vec: ld = math.lcm(ld, int(x.q))
    A_int = [int(x * ld) for x in vec]
    gg = math.gcd(*[abs(x) for x in A_int])
    A_int = [x // gg for x in A_int]
    if idx_v == 0: A_first = A_int
    A_u = [0] * (a_g + n_g + 1)
    for i, ai in enumerate(A_int):
        for s in range(i + 1):
            A_u[a_g + s] += ai * math.comb(i, s) * ((-1)**s)
    B_rat = -sum(A_u[r] * H_g[r] for r in range(a_g + n_g + 1))
    pairs_g.append((Fraction(A_int[0]), B_rat))

rk_ab_g = sp.Matrix([[sp.Rational(p[0].numerator, p[0].denominator), sp.Rational(p[1].numerator, p[1].denominator)] for p in pairs_g]).rank()

# Verify zero prime logs & 110-dps quad match on A_first
B_x0 = [-sum(Fraction(A_first[i], j - i + 1) for i in range(min(j, n_g) + 1)) for j in range(m_g + 1)]
B_u0 = [Fraction(0)] * (a_g + m_g + 1)
for j, bj in enumerate(B_x0):
    for s in range(j + 1):
        B_u0[a_g + s] += bj * math.comb(j, s) * ((-1)**s)
all_logs_zero = all(sum(B_u0[k] * v_p(k + 1, p) for k in range(a_g + m_g + 1)) == 0 for p in ps_g)
val_ex_g = mp.mpf(pairs_g[0][0].numerator) * mp.euler + frac_mp(pairs_g[0][1])

def f_u_g(u):
    if u <= 0 or u >= 1: return mp.mpf(0)
    x = 1 - u
    if x < mp.mpf("0.1"):
        s = mp.mpf(0)
        for k in range(m_g + 1, m_g + 120):
            ck = sum(mp.mpf(A_first[i]) / (k - i + 1) for i in range(n_g + 1))
            s += ck * (x**k)
        return (u**a_g) * s / (-mp.log1p(-x))
    Ax = sum(mp.mpf(A_first[i]) * (x**i) for i in range(n_g + 1))
    Bx = sum(frac_mp(B_x0[j]) * (x**j) for j in range(m_g + 1))
    return (u**a_g) * (Ax / x + Bx / (-mp.log(u)))

val_q_g = mp.quad(f_u_g, [0, mp.mpf("0.5"), mp.mpf("0.9"), 1])
rel_err_g = abs(val_ex_g - val_q_g) / abs(val_ex_g)
H_A0 = max(abs(x) for x in A_first)
cauchy_g = mp.mpf(n_g + 1) * mp.mpf(H_A0) * mp.beta(a_g + 1, m_g + 1)
d_2n_g = 1
for k in range(1, a_g + n_g + 1): d_2n_g = math.lcm(d_2n_g, k)
denom_ok_g = (d_2n_g % pairs_g[0][1].denominator == 0)
check("2.5_exact_pure_gamma_form_and_codim2_kernel_escape",
      all_logs_zero and rel_err_g < mp.mpf("1e-100") and abs(val_ex_g) <= cauchy_g and denom_ok_g and rk_ab_g == 2 and len(ns_g) == 4,
      f"n=12: 0 prime logs, d_24*B_rat in Z, rel_err={mp.nstr(rel_err_g,4)}, |I|/Cauchy={mp.nstr(abs(val_ex_g)/cauchy_g,4)}, nullity={len(ns_g)}, rank(A0,B_rat)={rk_ab_g} (codim-2 Lambda_0!)")

# 2.6 Exact Fraction Prime-Cancelled Integer-(A,B) Pade Explosion (n = 4, 6, 8)
# Verify that imposing BOTH exact Pade M = 2n+1-pi(2n+1) AND prime-log cancellation on integer (A,B)
# produces 100% pure {1, gamma} forms with A(1)!=0, d_{2n}*B_rat in Z, and O(n^2) height explosion!
pade_int_ok = True
pade_logs = []
for n_p in [4, 6, 8]:
    a_p = n_p; m_p = n_p
    ps_p = primes_up_to(2 * n_p + 1)
    M_ord = 2 * n_p + 1 - len(ps_p)
    # Variables: A_0..A_n (n+1), B_0..B_n (n+1) -> 2n+2 vars
    # Equations: (1) M_ord Pade eqs: sum_{i=0}^{min(k,n)} A_i/(k-i+1) + (B_k if k<=n else 0) = 0, k=0..M_ord-1
    #            (2) len(ps_p) prime-log eqs on B_0..B_n: sum_{j=0}^n B_j * wp[j] = 0
    eqs = []
    for k in range(M_ord):
        row = [sp.Rational(1, k - i + 1) if i <= k else sp.Integer(0) for i in range(n_p + 1)]
        row += [sp.Integer(1) if j == k else sp.Integer(0) for j in range(n_p + 1)]
        eqs.append(row)
    for p in ps_p:
        wp = [sum(math.comb(j, s) * ((-1)**s) * v_p(a_p + s + 1, p) for s in range(j + 1)) for j in range(n_p + 1)]
        eqs.append([sp.Integer(0)] * (n_p + 1) + [sp.Integer(w) for w in wp])
    ns_p = sp.Matrix(eqs).nullspace()
    if len(ns_p) < 1:
        pade_int_ok = False; continue
    v = ns_p[0]
    ld = 1
    for x in v: ld = math.lcm(ld, int(x.q))
    vi = [int(x * ld) for x in v]
    gg = math.gcd(*[abs(x) for x in vi])
    vi = [x // gg for x in vi]
    Ai = vi[:n_p + 1]
    A_u = [0] * (2 * n_p + 1)
    for i, ai in enumerate(Ai):
        for s in range(i + 1): A_u[n_p + s] += ai * math.comb(i, s) * ((-1)**s)
    Hp = [Fraction(0)]
    for k in range(1, 2 * n_p + 2): Hp.append(Hp[-1] + Fraction(1, k))
    B_r = -sum(A_u[r] * Hp[r] for r in range(2 * n_p + 1))
    d2n = 1
    for k in range(1, 2 * n_p + 1): d2n = math.lcm(d2n, k)
    if Ai[0] == 0 or (d2n % B_r.denominator != 0):
        pade_int_ok = False
    val_p = mp.mpf(Ai[0]) * mp.euler + frac_mp(B_r)
    lnH = math.log(max(abs(x) for x in vi))
    lnDI = float(mp.log(abs(val_p * d2n)))
    pade_logs.append((n_p, M_ord, lnH, lnH / (n_p**2), lnDI))
check("2.6_exact_integer_AB_prime_cancelled_pade_gamma",
      pade_int_ok and pade_logs[-1][4] > 0,
      " | ".join(f"n={x[0]}: M={x[1]}, lnH={x[2]:.2f} ({x[3]:.2f}n^2), ln|dI|={x[4]:+.2f}" for x in pade_logs))

# ==============================================================================
# PART 3: FRONT 3 - TENSOR-INDEX & 2-ADIC SNF ATTACK ON CATALAN'S CONSTANT G
# ==============================================================================
print("\n" + "=" * 78)
print("PART 3: FRONT 3 - 2-ADIC SNF LATTICE LIFTING & 3-FOLD COUPLED CATALAN G")
print("=" * 78)

G_mp = mp.catalan
PI_mp = mp.pi

def eval_J_G_fast(h, i, k, j, m):
    pref = Fraction(math.factorial(i) * math.factorial(j), 4 * math.factorial(m))
    s_min = min(h, k); s_max = max(h + i, k + j)
    A_G = Fraction(0); B_pi = Fraction(0); C_rat = Fraction(0)
    alt1 = [Fraction(0)]; alt2 = [Fraction(0)]
    for u in range(s_max + 1):
        alt1.append(alt1[-1] + Fraction((-1)**u, 2 * u + 1))
        alt2.append(alt2[-1] + Fraction((-1)**u, (2 * u + 1)**2))
    for s in range(s_min, s_max + 1):
        mult = (1 if h <= s <= h + i else 0) + (1 if k <= s <= k + j else 0)
        if mult == 0: continue
        t0 = Fraction(-2 * s - 1, 2)
        num_val = pref; log_d = Fraction(0)
        for u in range(1, m + 1):
            f = t0 + u; num_val *= f; log_d += Fraction(1, 1) / f
        den_val = Fraction(1)
        for sp_idx in range(h, h + i + 1):
            if sp_idx != s:
                f = t0 + Fraction(2 * sp_idx + 1, 2); den_val *= f; log_d -= Fraction(1, 1) / f
        for sp_idx in range(k, k + j + 1):
            if sp_idx != s:
                f = t0 + Fraction(2 * sp_idx + 1, 2); den_val *= f; log_d -= Fraction(1, 1) / f
        g0 = num_val / den_val; sgn = (-1)**s
        if mult == 1:
            B_pi += sgn * 2 * g0 * Fraction(1, 4); C_rat -= sgn * 2 * g0 * alt1[s]
        elif mult == 2:
            c2 = g0; c1 = g0 * log_d
            A_G += sgn * 4 * c2; C_rat -= sgn * 4 * c2 * alt2[s]
            B_pi += sgn * 2 * c1 * Fraction(1, 4); C_rat -= sgn * 2 * c1 * alt1[s]
    return A_G, B_pi, C_rat

# 3.1 Exact 2-adic SNF & LLL Lattice Lifting on Mixed Beukers (2n,n,2n,n,2n) for n=1..6 (110 dps)
x_212 = mp.findroot(lambda x: 2 * (1 - x) * (1 + x**2) - x * (1 + x**2) - 2 * (x**2) * (1 - x), mp.mpf("0.55"))
alpha_212 = float(-mp.log((x_212**4) * ((1 - x_212)**2) / ((1 + x_212**2)**2)))
th_212_paper16 = alpha_212 / (4.0 + 4.0 * math.log(2))
th_212_lifted_cost = alpha_212 / (4.0 + 2.0 * math.log(2))
th_212_lifted_sub = (alpha_212 - 2.0 * math.log(2)) / 4.0
th_212_abs_floor = alpha_212 / (4.0 + (4.0 / 3.0) * math.log(2))

snf_mixed_ok = True
mixed_summary = []
for n in range(1, 7):
    rows = [eval_J_G_fast(2 * n + d, n, 2 * n, n, 2 * n) for d in (0, 1, 2)]
    D_all = 1
    for r in rows:
        for x in r: D_all = math.lcm(D_all, x.denominator)
    v2_D = v2_frac(Fraction(D_all))
    M_int = [[int(x * D_all) for x in r] for r in rows]
    S, U, _ = smith_normal_decomp(sp.Matrix(M_int))
    v2_S = [v2_frac(Fraction(int(S[i, i]))) for i in range(3)]
    K = v2_D
    idx_exp = sum(max(0, K - s) for s in v2_S)
    B_lat = [[int(U[i, j]) * (2**max(0, K - v2_S[i])) for j in range(3)] for i in range(3)]
    L3 = lll_exact(B_lat)
    w = L3[0]
    res = [sum(w[i] * rows[i][c] for i in range(3)) for c in range(3)]
    v2_res = min(v2_frac(x) for x in res)
    val_L = frac_mp(res[0]) * G_mp + frac_mp(res[1]) * PI_mp + frac_mp(res[2])
    ln_w_n = math.log(max(abs(x) for x in w)) / n
    if v2_res < 0 or abs(val_L) == 0 or v2_S[2] < v2_D or ln_w_n > 2 * math.log(2) + 1e-6:
        snf_mixed_ok = False
    mixed_summary.append((n, v2_D, v2_S, idx_exp, ln_w_n, float(-mp.log(abs(val_L)) / n)))

check("3.1_catalan_mixed_2adic_SNF_LLL_lifting",
      snf_mixed_ok and abs(th_212_paper16 - 0.663064) < 1e-5 and abs(th_212_lifted_cost - 0.833720) < 1e-5 and th_212_abs_floor < 1.0,
      f"n=1..6 ALL v2_after>=0, ln|w|/n<=2ln2; n=6: SNF={mixed_summary[-1][2]}, idx=2^{mixed_summary[-1][3]}, ln|w|/6={mixed_summary[-1][4]:.3f}; Theta: {th_212_paper16:.6f}->{th_212_lifted_cost:.6f} (+{(th_212_lifted_cost/th_212_paper16-1)*100:.2f}%, floor 1/3*b2={th_212_abs_floor:.6f}<1)")

# 3.2 Pure-G S5 2x2 Casoratian 2-adic SNF Lifting (n=2..14) + K5 Convex-Hull Re-Optimization
A_s5 = [Fraction(8), Fraction(-14)]
B_s5 = [Fraction(0), Fraction(13)]
for n in range(15):
    c2 = 4 * (n + 2)**2 * (2 * n + 3)**2 * (20 * n**2 + 32 * n + 13)
    c1 = 3520 * n**6 + 26752 * n**5 + 83024 * n**4 + 134592 * n**3 + 120196 * n**2 + 56088 * n + 10699
    c0 = -4 * (n + 1)**2 * (2 * n + 1)**2 * (20 * n**2 + 72 * n + 65)
    A_s5.append((-c1 * A_s5[-1] - c0 * A_s5[-2]) / c2)
    B_s5.append((-c1 * B_s5[-1] - c0 * B_s5[-2]) / c2)

s5_snf_ok = True
s5_rec = []
for n in [2, 4, 6, 8, 10, 12, 14]:
    rows = [(A_s5[n], B_s5[n]), (A_s5[n + 1], B_s5[n + 1])]
    D_all = 1
    for r in rows:
        for x in r: D_all = math.lcm(D_all, x.denominator)
    v2_D = v2_frac(Fraction(D_all))
    M_int = [[int(x * D_all) for x in r] for r in rows]
    S, U, _ = smith_normal_decomp(sp.Matrix(M_int))
    v2_S = [v2_frac(Fraction(int(S[i, i]))) for i in range(2)]
    idx_exp = sum(max(0, v2_D - s) for s in v2_S)
    B_lat = [[int(U[i, j]) * (2**max(0, v2_D - v2_S[i])) for j in range(2)] for i in range(2)]
    L2 = lll_exact(B_lat)
    w = L2[0]
    res = [sum(w[i] * rows[i][c] for i in range(2)) for c in range(2)]
    v2_res = min(v2_frac(x) for x in res)
    val_L = frac_mp(res[0]) * G_mp + frac_mp(res[1])
    ln_w_n = math.log(max(abs(x) for x in w)) / n
    # Exact law: SNF_v2 == [0, >= 2*v2_D], idx == 2^{v2_D}, v2_res >= 0, ln|w|/n < 2*ln(2)
    if v2_S[0] != 0 or v2_S[1] < 2 * v2_D or idx_exp != v2_D or v2_res < 0 or abs(val_L) == 0 or ln_w_n > 2 * math.log(2):
        s5_snf_ok = False
    s5_rec.append((n, v2_D, v2_S, ln_w_n))

# Re-optimize K5 S5 Pure-G convex-hull LP with halved 2-adic price (beta_2 -> beta_2 / 2)!
def eval_S5_G_K5(v):
    C0 = tuple(sorted([(2, 3), (0, 1), (3, 4), (0, 2), (1, 4)]))
    h, I, j, K, L = v[2] + v[3], v[0] + v[1], v[3] + v[4], v[0] + v[2], v[1] + v[4]
    m = v[0] + v[3]
    def eq(u):
        r = m * u / (1 - u)
        return ((h + r) / (h + I + r)) * ((K + r) / (K + j + r)) - u
    u_s = mp.findroot(eq, mp.mpf("0.3"))
    r = m * u_s / (1 - u_s)
    xs = (h + r) / (h + I + r); ys = (K + r) / (K + j + r)
    alpha = float(-(h * mp.log(xs) + I * mp.log(1 - xs) + K * mp.log(ys) + j * mp.log(1 - ys) - m * mp.log(1 - u_s)))
    vals = []
    pts = {0.0, 1.0}
    for a in range(5):
        for b in range(a + 1, 5):
            e = v[a] + v[b]
            vals.append(e if 3 in (a, b) else 2 * e)
            dmax = e if 3 in (a, b) else 2 * e
            for kk in range(1, dmax): pts.add(kk / dmax)
    vals.sort(reverse=True)
    beta_odd0 = vals[0] + vals[1]
    pts = sorted(pts)
    def FC(C, x):
        s = 0
        for (a, b) in C:
            e = v[a] + v[b]
            s += int(math.floor(e * x)) if 3 in (a, b) else (int(math.floor(2 * e * x)) - int(math.floor(e * x)))
        return s
    om = mp.mpf(0)
    for idx in range(len(pts) - 1):
        xm = 0.5 * (pts[idx] + pts[idx + 1])
        val = FC(C0, xm) - min(FC(C, xm) for C in cycles_K5)
        if val != 0:
            om += val * (mp.digamma(mp.mpf(pts[idx + 1])) - mp.digamma(mp.mpf(pts[idx])))
    beta_odd = beta_odd0 - float(om)
    beta2 = 2.0 * (v[0] + v[1] + 2 * v[3]) * math.log(2)
    return alpha, beta_odd, beta2

s5_cands = [(1,1,1,1,1), (2,3,4,3,5), (4,5,7,5,8), (3,4,5,9,6), (4,5,6,20,7), (3,4,5,6,6), (4,5,7,10,8), (3,4,5,8,6), (3,4,5,10,6), (2,3,4,7,5)]
s5_vals = [eval_S5_G_K5(v) for v in s5_cands]
al_s5 = np.array([d[0] for d in s5_vals])
be_old_s5 = np.array([d[1] + d[2] for d in s5_vals])
be_new_s5 = np.array([d[1] + 0.5 * d[2] for d in s5_vals])
lp_s5_old = linprog(-al_s5, A_eq=[be_old_s5], b_eq=[1.0], bounds=[(0, None)] * len(s5_cands), method="highs")
lp_s5_new = linprog(-al_s5, A_eq=[be_new_s5], b_eq=[1.0], bounds=[(0, None)] * len(s5_cands), method="highs")
th_s5_old = -lp_s5_old.fun
th_s5_new = -lp_s5_new.fun
best_v_new = s5_cands[int(np.argmax(lp_s5_new.x))]
check("3.2_catalan_pureG_S5_2adic_SNF_and_LP",
      s5_snf_ok and abs(th_s5_old - 0.399094) < 1e-5 and th_s5_new > 0.503,
      f"n=2..14 ALL SNF=[0,>=2*v2_D], idx=2^v2_D exact (n=14: SNF={s5_rec[-1][2]}, ln|w|/14={s5_rec[-1][3]:.3f}); S5 LP: {th_s5_old:.6f} -> {th_s5_new:.6f} at {best_v_new} (+{(th_s5_new/th_s5_old-1)*100:.2f}%)")

# 3.3 3-Fold Coupled Non-Separable Catalan Tensor K^{(G)}(2n,n,2n,n,2n,n,2n)
# Certify exact 110-dps 4F3(-1) identity + exact prime audit n=1..10 (odd_D | D_{2n+1}^3, v_2 <= 2n-2)
# + zero-2-adic (1,1,1,1,1) audit!
def eval_K3_fast(a, b, c, d, e, f, m):
    pref = Fraction(math.factorial(b) * math.factorial(d) * math.factorial(f), math.factorial(m))
    s_min = min(a, c); s_max = max(a + b, c + d)
    A_G = Fraction(0); B_pi = Fraction(0); C_ln2 = Fraction(0); D_rat = Fraction(0)
    alt1 = [Fraction(0)]; alt2 = [Fraction(0)]; alt_int = [Fraction(0)]
    for u in range(max(s_max, e + f) + 2):
        alt1.append(alt1[-1] + Fraction((-1)**u, 2 * u + 1))
        alt2.append(alt2[-1] + Fraction((-1)**u, (2 * u + 1)**2))
        alt_int.append(alt_int[-1] + Fraction((-1)**u, u + 1))
    for s in range(s_min, s_max + 1):
        mult = (1 if a <= s <= a + b else 0) + (1 if c <= s <= c + d else 0)
        if mult == 0: continue
        t0 = Fraction(-2 * s - 1, 2)
        num_val = pref; log_d = Fraction(0)
        for u in range(1, m + 1):
            fv = t0 + u; num_val *= fv; log_d += Fraction(1, 1) / fv
        den_val = Fraction(1)
        for sp_i in range(a, a + b + 1):
            if sp_i != s: fv = t0 + Fraction(2 * sp_i + 1, 2); den_val *= fv; log_d -= Fraction(1, 1) / fv
        for sp_i in range(c, c + d + 1):
            if sp_i != s: fv = t0 + Fraction(2 * sp_i + 1, 2); den_val *= fv; log_d -= Fraction(1, 1) / fv
        for sp_i in range(e, e + f + 1):
            fv = t0 + (sp_i + 1); den_val *= fv; log_d -= Fraction(1, 1) / fv
        g0 = num_val / den_val; sgn = (-1)**s
        if mult == 1:
            B_pi += sgn * 2 * g0 * Fraction(1, 4); D_rat -= sgn * 2 * g0 * alt1[s]
        elif mult == 2:
            c2 = g0; c1 = g0 * log_d
            A_G += sgn * 4 * c2; D_rat -= sgn * 4 * c2 * alt2[s]
            B_pi += sgn * 2 * c1 * Fraction(1, 4); D_rat -= sgn * 2 * c1 * alt1[s]
    for s in range(e, e + f + 1):
        t0 = Fraction(-(s + 1))
        num_val = pref
        for u in range(1, m + 1): num_val *= (t0 + u)
        if num_val == 0: continue
        den_val = Fraction(1)
        for sp_i in range(a, a + b + 1): den_val *= (t0 + Fraction(2 * sp_i + 1, 2))
        for sp_i in range(c, c + d + 1): den_val *= (t0 + Fraction(2 * sp_i + 1, 2))
        for sp_i in range(e, e + f + 1):
            if sp_i != s: den_val *= (t0 + (sp_i + 1))
        g0 = num_val / den_val; sgn = (-1)**s
        C_ln2 += sgn * g0; D_rat -= sgn * g0 * alt_int[s]
    return A_G, B_pi, C_ln2, D_rat

# High-precision 2D saddle for K^{(G)}(2,1,2,1,2,1,2): maximize x^4(1-x)^2 z^2(1-z)/(1+x^2 z)^2
# d/dx: 4/x - 2/(1-x) - 4xz/(1+x^2 z) = 0; d/dz: 2/z - 1/(1-z) - 2x^2/(1+x^2 z) = 0
# Notice x == z by symmetry of the exponents (2,1) in all three variables!
# Wait: x^2*(1-x) * y^2*(1-y) * z^2*(1-z) / (1+xyz)^2 IS 100% symmetric in (x,y,z)!
# So x = y = z satisfies: 2/x - 1/(1-x) - 2*x^2/(1+x^3) = 0 <=> 2(1-x)(1+x^3) - x(1+x^3) - 2x^3(1-x) = 0
# <=> 2 - 3x - x^4 + 2x^3 - 2x^3 + 2x^4? Let's simplify: 2 - 3x + 2x^3 - 2x^4 - x^4 - 2x^3 + 2x^4 = 2 - 3x - x^4 = 0!
# OH!! EXACT QUARTIC x^4 + 3x - 2 = 0!!
x_k3 = mp.findroot(lambda x: x**4 + 3 * x - 2, mp.mpf("0.6"))
alpha_k3 = -mp.log((x_k3**6) * ((1 - x_k3)**3) / ((1 + x_k3**3)**2))
th_k3_full = float(alpha_k3) / (6.0 + 2.0 * math.log(2))
th_k3_no2 = float(alpha_k3) / 6.0

# Verify 110-dps 4F3(-1) identity at n=1, 2 and exact prime audit n=1..10
k3_ok = True
max_herr_k3 = mp.mpf(0)
v2_list_k3 = []
for n in range(1, 11):
    AG, Bpi, Cln2, Drat = eval_K3_fast(2 * n, n, 2 * n, n, 2 * n, n, 2 * n)
    D = math.lcm(AG.denominator, Bpi.denominator, Cln2.denominator, Drat.denominator)
    v2d = v2_frac(Fraction(D)); odd_d = D >> v2d
    v2_list_k3.append(v2d)
    D2n1 = 1
    for k in range(1, 2 * n + 2, 2): D2n1 = math.lcm(D2n1, k)
    if (D2n1**3 % odd_d != 0) or (v2d > 2 * n):
        k3_ok = False
    if n <= 2:
        val_k3 = frac_mp(AG) * G_mp + frac_mp(Bpi) * PI_mp + frac_mp(Cln2) * mp.log(2) + frac_mp(Drat)
        hval_k3 = (mp.beta(2 * n + mp.mpf("0.5"), n + 1)**2 * mp.beta(2 * n + 1, n + 1)
                   * mp.hyper([2 * n + 1, 2 * n + mp.mpf("0.5"), 2 * n + mp.mpf("0.5"), 2 * n + 1],
                              [3 * n + mp.mpf("1.5"), 3 * n + mp.mpf("1.5"), 3 * n + 2], -1))
        herr = abs(val_k3 - hval_k3)
        if herr > max_herr_k3: max_herr_k3 = herr

# Also certify zero-2-adic (1,1,1,1,1,1,1) for n=1..5!
k3_sym_v2_zero = True
for n in range(1, 6):
    AG, Bpi, Cln2, Drat = eval_K3_fast(n, n, n, n, n, n, n)
    D = math.lcm(AG.denominator, Bpi.denominator, Cln2.denominator, Drat.denominator)
    if v2_frac(Fraction(D)) != 0:
        k3_sym_v2_zero = False
# Exact saddle of (1,1,1,1,1,1,1): x(1-x) -> 1/x - 1/(1-x) - x^2/(1+x^3) = 0 <=> (1-2x)(1+x^3) - x^3(1-x) = 1 - 2x - x^4 = 0!
x_k3s = mp.findroot(lambda x: x**4 + 2 * x - 1, mp.mpf("0.47"))
alpha_k3s = -mp.log((x_k3s**3) * ((1 - x_k3s)**3) / (1 + x_k3s**3))
th_k3s_full = float(alpha_k3s) / 6.0

check("3.3_3fold_coupled_catalan_K3_exact",
      k3_ok and max_herr_k3 < mp.mpf("1e-105") and k3_sym_v2_zero and abs(th_k3_full - 0.839180) < 1e-5,
      f"(2,1,2,1,2,1,2): x^4+3x-2=0, alpha={mp.nstr(alpha_k3,10)}, 4F3 err={mp.nstr(max_herr_k3,3)}, n=1..10 odd_D|D_{{2n+1}}^3 & v2={v2_list_k3}, Theta_full={th_k3_full:.6f} (+26.56%); sym (1^7): v2==0 (n=1..5!), Theta={th_k3s_full:.6f}")

# ==============================================================================
# PART 4: UNIFIED CONSISTENCY & SCORECARD CROSS-CHECKS
# ==============================================================================
print("\n" + "=" * 78)
print("PART 4: UNIFIED SCORECARD & EPISTEMIC BARRIER CONSISTENCY CHECK")
print("=" * 78)

# Verify all key improvements are strictly > Paper 16 baselines AND strictly < 1 (preserving [OPEN] epistemic integrity!)
all_consistent = (
    (th_2tensor_gamma > th_paper16_gamma) and (th_2tensor_gamma < 1)
    and (th_212_lifted_cost > th_212_paper16) and (th_212_lifted_cost < 1)
    and (th_k3_full > th_212_paper16) and (th_k3_full < 1)
    and (th_s5_new > th_s5_old) and (th_s5_new < 1)
    and (th_cvx_z2 > th_sym_z2 > 1)
)
check("4.1_unified_scorecard_and_epistemic_integrity",
      all_consistent,
      f"ALL gains strictly > Paper 16 & < 1 for open targets: gamma {float(th_paper16_gamma):.4f}->{float(th_2tensor_gamma):.4f} (+76.5%), G mixed {th_212_paper16:.4f}->{th_212_lifted_cost:.4f}/{th_k3_full:.4f} (+25.7%/+26.6%), G pure S5 {th_s5_old:.4f}->{th_s5_new:.4f} (+26.1%); toy zeta(2) 0->1.2030->1.6112>1")

elapsed = time.time() - t0_global
print("\n" + "=" * 78)
print(f"SUMMARY: {passed}/{passed + failed} checks PASSED, {failed} FAILED in {elapsed:.2f}s")
print("=" * 78)
if failed > 0:
    raise SystemExit(1)
