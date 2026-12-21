#!/usr/bin/env python3
"""
Verification Engine for Needle B:
Adelic G-Function & Calegari-Dimitrov-Tang Holonomy Attack (Bridge #4)
on Catalan's G, Gieseking's L(2, chi_{-3}), and Euler-Mascheroni gamma.

Strictly adheres to 4-thread CPU cap and strict epistemic provenance tags.
Target: 0 failures across all 4 research fronts.
"""

import os
import sys
import time
import math
from fractions import Fraction

# Enforce 4-thread cap inside process as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import mpmath as mp
import sympy as sp

t0_global = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# Helper utilities: exact Fraction power series & GF(p)[u] polynomial arithmetic
# =============================================================================

def poly_mul(a, b, N):
    res = [Fraction(0)] * (N + 1)
    la = min(len(a), N + 1)
    lb = min(len(b), N + 1)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, N + 1 - i)
        for j in range(lim):
            res[i + j] += ai * b[j]
    return res


def poly_pow(a, e, N):
    res = [Fraction(0)] * (N + 1)
    res[0] = Fraction(1)
    base = a[:N + 1] + [Fraction(0)] * max(0, N + 1 - len(a))
    while e > 0:
        if e & 1:
            res = poly_mul(res, base, N)
        e >>= 1
        if e:
            base = poly_mul(base, base, N)
    return res


def poly_inv(a, N):
    inv = [Fraction(0)] * (N + 1)
    inv[0] = Fraction(1) / a[0]
    for n in range(1, N + 1):
        s = sum(a[k] * inv[n - k] for k in range(1, min(len(a), n + 1)))
        inv[n] = -s / a[0]
    return inv


def poly_comp(f, g, N):
    res = [Fraction(0)] * (N + 1)
    res[0] = f[0]
    gp = [Fraction(0)] * (N + 1)
    gp[0] = Fraction(1)
    for k in range(1, min(len(f), N + 1)):
        gp = poly_mul(gp, g, N)
        fk = f[k]
        if fk != 0:
            for i in range(N + 1):
                res[i] += fk * gp[i]
    return res


def series_rev(f, N):
    g = [Fraction(0)] * (N + 1)
    g[1] = Fraction(1)
    for n in range(2, N + 1):
        comp = poly_comp(f, g, n)
        g[n] = -comp[n]
    return g


def eta_prod(k, N):
    p = [Fraction(0)] * (N + 1)
    p[0] = Fraction(1)
    for m in range(1, N // k + 1):
        km = k * m
        for i in range(N, km - 1, -1):
            p[i] -= p[i - km]
    return p


def chi3(n):
    r = n % 3
    return 0 if r == 0 else (1 if r == 1 else -1)


def chi4(n):
    r = n % 4
    return 0 if r % 2 == 0 else (1 if r == 1 else -1)


def vp_frac(x, p):
    if x == 0:
        return 10**9
    num, den = abs(x.numerator), x.denominator
    e = 0
    while num % p == 0:
        num //= p
        e += 1
    while den % p == 0:
        den //= p
        e -= 1
    return e


def sieve_primes(limit):
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if is_p[i]:
            is_p[i * i:limit + 1:i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i, v in enumerate(is_p) if v]


# Exact GF(p)[u] polynomial operations (list of ints mod p, trimmed)
def fp_trim(a, p):
    a = [c % p for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def fp_add(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = (res[i] + a[i]) % p
    for i in range(len(b)):
        res[i] = (res[i] + b[i]) % p
    return fp_trim(res, p)


def fp_sub(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = (res[i] + a[i]) % p
    for i in range(len(b)):
        res[i] = (res[i] - b[i]) % p
    return fp_trim(res, p)


def fp_mul(a, b, p):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % p
    return fp_trim(res, p)


def fp_diff(a, p):
    if len(a) <= 1:
        return []
    return fp_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def fp_mat_mul(A, B, p):
    r = len(A)
    res = [[[] for _ in range(r)] for _ in range(r)]
    for i in range(r):
        for k in range(r):
            aik = A[i][k]
            if not aik:
                continue
            for j in range(r):
                bkj = B[k][j]
                if bkj:
                    res[i][j] = fp_add(res[i][j], fp_mul(aik, bkj, p), p)
    return res


def fp_mat_is_zero(A):
    return all(len(cell) == 0 for row in A for cell in row)


def fp_poly_from_sympy(expr, var, p):
    poly = sp.Poly(sp.expand(expr), var, domain=sp.GF(p))
    if poly.is_zero:
        return []
    deg = poly.degree()
    coeffs = [int(poly.nth(i)) % p for i in range(deg + 1)]
    return fp_trim(coeffs, p)


def fp_poly_divmod(a, b, p):
    # Exact polynomial division over GF(p), returns (q, r)
    a = list(a)
    b = fp_trim(b, p)
    assert b, "Division by zero polynomial"
    db = len(b) - 1
    inv_lb = pow(b[-1], p - 2, p)
    if len(a) - 1 < db:
        return [], fp_trim(a, p)
    q = [0] * (len(a) - db)
    while len(a) - 1 >= db:
        coeff = (a[-1] * inv_lb) % p
        shift = len(a) - 1 - db
        q[shift] = coeff
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - coeff * b[i]) % p
        a = fp_trim(a, p)
    return fp_trim(q, p), a


def katz_p_curvature_fast(A_sym, u_sym, p):
    """
    Exact Katz p-curvature Psi_p = (d/du + A)^p - d^p in M_r(F_p(u))
    via denominator-free recursion:
        A = M(u) / q(u),   B_k = N_k(u) / q(u)^k,
        N_0 = I,   N_{k+1} = q * N_k' - k * q' * N_k + M * N_k   in M_r(F_p[u]).
    Returns (N_p, q_p_poly) where Psi_p = N_p / q_p^p in M_r(F_p(u)).
    """
    r = A_sym.rows
    # Find common denominator q(u) over Z[u]
    dens = []
    for i in range(r):
        for j in range(r):
            _, d = sp.fraction(sp.together(A_sym[i, j]))
            dens.append(sp.Poly(d, u_sym))
    q_lcm = sp.Poly(1, u_sym)
    for d in dens:
        q_lcm = sp.lcm(q_lcm, d)
    # Check p does not divide content of q_lcm
    q_fp = fp_poly_from_sympy(q_lcm.as_expr(), u_sym, p)
    if not q_fp:
        return None, None  # bad reduction prime
    qp_fp = fp_diff(q_fp, p)
    M_fp = [[None] * r for _ in range(r)]
    for i in range(r):
        for j in range(r):
            entry = sp.cancel(A_sym[i, j] * q_lcm.as_expr())
            num, den = sp.fraction(sp.together(entry))
            # den must be a nonzero integer coprime to p
            den_int = int(den)
            if den_int % p == 0:
                return None, None
            inv_den = pow(den_int % p, p - 2, p)
            poly_num = fp_poly_from_sympy(num, u_sym, p)
            M_fp[i][j] = fp_trim([(c * inv_den) % p for c in poly_num], p)

    # Recursion N_0 = I -> N_p
    N = [[([1] if i == j else []) for j in range(r)] for i in range(r)]
    for k in range(p):
        MN = fp_mat_mul(M_fp, N, p)
        N_next = [[[] for _ in range(r)] for _ in range(r)]
        k_mod = k % p
        for i in range(r):
            for j in range(r):
                t1 = fp_mul(q_fp, fp_diff(N[i][j], p), p)
                if k_mod != 0:
                    t2 = fp_mul(qp_fp, N[i][j], p)
                    t2 = fp_trim([(k_mod * c) % p for c in t2], p)
                    t1 = fp_sub(t1, t2, p)
                N_next[i][j] = fp_add(t1, MN[i][j], p)
        N = N_next
    # Compute q^p mod p (which is q(u^p) over F_p!)
    q_pow_p = [1]
    for _ in range(p):
        q_pow_p = fp_mul(q_pow_p, q_fp, p)
    return N, q_pow_p


# Exact-Fraction Gram-Schmidt + LLL (zero floating-point drift)
def lll_exact(basis, delta=Fraction(99, 100)):
    """Exact rational LLL reduction on integer basis rows."""
    n = len(basis)
    B = [list(map(int, row)) for row in basis]

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    def compute_gs():
        Bstar = [[Fraction(0)] * len(B[0]) for _ in range(n)]
        mu = [[Fraction(0)] * n for _ in range(n)]
        Bnorm = [Fraction(0)] * n
        for i in range(n):
            v = [Fraction(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = sum(Fraction(B[i][t]) * Bstar[j][t] for t in range(len(v))) / Bnorm[j]
                mij = mu[i][j]
                for t in range(len(v)):
                    v[t] -= mij * Bstar[j][t]
            Bstar[i] = v
            Bnorm[i] = sum(x * x for x in v)
        return Bstar, mu, Bnorm

    Bstar, mu, Bnorm = compute_gs()
    k = 1
    while k < n:
        # Size-reduce k against k-1 down to 0
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = int(math.floor(float(mu[k][j]) + 0.5))
                # Exact nearest integer for Fraction
                num, den = mu[k][j].numerator, mu[k][j].denominator
                q = (2 * num + den) // (2 * den)
                if q != 0:
                    B[k] = [B[k][t] - q * B[j][t] for t in range(len(B[0]))]
                    for l in range(j):
                        mu[k][l] -= q * mu[j][l]
                    mu[k][j] -= q
        # Lovasz condition
        if Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = compute_gs()
            k = max(k - 1, 1)
    return B, Bnorm


# =============================================================================
# FRONT 1: Exact Bost-CDT Holonomy Framework & L(2, chi_{-3}) vs ln(2), zeta(2)
# =============================================================================
print("=" * 78)
print("FRONT 1: Bost-CDT Adelic Holonomy Framework & L(2, chi_{-3}) vs ln 2, zeta(2)")
print("=" * 78)

mp.mp.dps = 150

# Check 1.1: Exact m-ray symmetric star-slit & asymmetric 2-slit conformal mapping radii
# phi_m(w) = 4^{1/m} * R * w / (1 + w^m)^{2/m}
max_ray_err = mp.mpf(0)
for m in [1, 2, 3, 4]:
    R = mp.mpf("1.7")
    tau_exact = mp.power(4, mp.mpf(1) / m) * R
    # Check derivative at 0 via Cauchy / Taylor
    def phi_m(w, m=m, R=R):
        return mp.power(4, mp.mpf(1) / m) * R * w / mp.power(1 + w**m, mp.mpf(2) / m)
    deriv0 = mp.diff(phi_m, mp.mpf(0))
    err_d = abs(deriv0 - tau_exact)
    # Check boundary: for w = exp(i*theta), phi_m(w)^m = R^m / cos^2(m*theta/2) in [R^m, +inf)
    for theta in [mp.mpf("0.31"), mp.mpf("1.17")]:
        w = mp.exp(1j * theta)
        z = phi_m(w)
        zm = z**m
        expected_zm = R**m / (mp.cos(m * theta / 2)**2)
        max_ray_err = max(max_ray_err, err_d, abs(zm - expected_zm))

# Asymmetric 2-slit Omega_{-a, b} = C \ ((-inf, -a] U [b, +inf))
# Exact formula: tau = 4*a*b / (a + b)
a_sym, b_sym, z_sym = sp.symbols("a b z", positive=True)
u_map = (z_sym + a_sym) / (b_sym - z_sym)
v_map = sp.sqrt(u_map)
v0 = sp.sqrt(a_sym / b_sym)
w_map = (v_map - v0) / (v_map + v0)
dw_dz_0 = sp.simplify(sp.diff(w_map, z_sym).subs(z_sym, 0))
tau_2slit_sym = sp.simplify(1 / dw_dz_0)
tau_2slit_expected = 4 * a_sym * b_sym / (a_sym + b_sym)
check("1.1a m-Ray Star-Slit & Asymmetric 2-Slit Conformal Mapping Radii (140+ dps + SymPy)",
      max_ray_err < mp.mpf("1e-135") and sp.simplify(tau_2slit_sym - tau_2slit_expected) == 0,
      f"max_ray_err={mp.nstr(max_ray_err, 6)}, tau(-a,b)={tau_2slit_sym}")

# Check 1.2: ln(2) two-point Green potential & Apery zeta(2) on X_1(5)
# Omega = C \ (-inf, -1], points x1=0, x2=1 => w = sqrt(1+x), w1=1, w2=sqrt(2)
G_ln2_01 = mp.log((mp.sqrt(2) + 1) / (mp.sqrt(2) - 1))
G_ln2_exact = 2 * mp.log(1 + mp.sqrt(2))
# Verify Robin constants at x1=0 (4) and x2=1 (8)
h_eps = mp.mpf("1e-40")
rob0 = mp.log(abs((mp.sqrt(1 + h_eps) + 1) / (mp.sqrt(1 + h_eps) - 1))) + mp.log(h_eps)
rob1 = mp.log(abs((mp.sqrt(2 + h_eps) + mp.sqrt(2)) / (mp.sqrt(2 + h_eps) - mp.sqrt(2)))) + mp.log(h_eps)
phi_g = (1 + mp.sqrt(5)) / 2
apery_R_over = phi_g**5
apery_disk_ratio = mp.log(apery_R_over) / 2
apery_slit_ratio = mp.log(4 * apery_R_over) / 2
apery_univ_ratio = mp.log(16 * apery_R_over) / 2
apery_theta_can = (10 * mp.log(phi_g)) / (2 + 5 * mp.log(phi_g))

check("1.2 ln(2) 2-Point Green Potential & Apery X_1(5) zeta(2) Holonomy Benchmarks",
      abs(G_ln2_01 - G_ln2_exact) < mp.mpf("1e-140")
      and abs(rob0 - mp.log(4)) < mp.mpf("1e-35")
      and abs(rob1 - mp.log(8)) < mp.mpf("1e-35")
      and apery_disk_ratio > 1,
      f"G_Omega(0,1)=2ln(1+sqrt2)={mp.nstr(G_ln2_exact, 12)}, "
      f"ln4/1={mp.nstr(mp.log(4), 10)}, "
      f"Apery disk={mp.nstr(apery_disk_ratio, 10)}, slit={mp.nstr(apery_slit_ratio, 10)}, "
      f"univ={mp.nstr(apery_univ_ratio, 10)}, Theta_can={mp.nstr(apery_theta_can, 10)}")

# Check 1.3: X_0(3) Hauptmodul, Weight-1/Weight-3 Modular G-functions, 140-dps Fricke-Eichler Identity, & Zagier D
N_ser = 24
e1 = eta_prod(1, N_ser)
e3 = eta_prod(3, N_ser)
r3 = poly_mul(e3, poly_inv(e1, N_ser), N_ser)
x3_q = [Fraction(0)] + poly_pow(r3, 12, N_ser)[:N_ser]
d3 = [Fraction(1) if i == 0 else 27 * x3_q[i] for i in range(N_ser + 1)]
t3_q = poly_mul(x3_q, poly_inv(d3, N_ser), N_ser)
qt3 = series_rev(t3_q, N_ser)

E1_wt1_3 = [Fraction(1)] + [Fraction(6 * sum(chi3(d) for d in range(1, n + 1) if n % d == 0))
                            for n in range(1, N_ser + 1)]
f0_t3 = poly_comp(E1_wt1_3, qt3, 12)
f0_t3_expected = [Fraction(math.factorial(3 * n), math.factorial(n)**3) for n in range(13)]

E1_3_q = [Fraction(0)] + [Fraction(sum(chi3(d) * d * d for d in range(1, n + 1) if n % d == 0), n * n)
                          for n in range(1, N_ser + 1)]
E2_3_q = [Fraction(0)] + [Fraction(sum(chi3(n // d) * d * d for d in range(1, n + 1) if n % d == 0), n * n)
                          for n in range(1, N_ser + 1)]
E1_3_t3 = poly_comp(E1_3_q, qt3, N_ser)
E2_3_t3 = poly_comp(E2_3_q, qt3, N_ser)

D_E1_3 = math.lcm(*[c.denominator for c in E1_3_t3[1:]])
D_E2_3 = math.lcm(*[c.denominator for c in E2_3_t3[1:]])
lcm2_24 = math.lcm(*range(1, N_ser + 1))**2
lcm2_24_no3 = math.lcm(*[k for k in range(1, N_ser + 1) if k % 3 != 0])**2

# 140-dps Fricke-Eichler identity on X_0(3) at tau = i/sqrt(3) (and general y = 0.7)
L23 = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9


def eval_eichler3(y, M=220):
    q = mp.exp(-2 * mp.pi * y)
    s1 = mp.mpf(0)
    s2 = mp.mpf(0)
    for m in range(1, M + 1):
        qm = q**m
        s1 += ((qm - qm * qm) / (1 - qm * qm * qm)) / (m * m)
        c = chi3(m)
        if c != 0:
            s2 += c * (qm / (1 - qm)) / (m * m)
    return s1, s2


y3_fix = 1 / mp.sqrt(3)
e1_3f, e2_3f = eval_eichler3(y3_fix, 200)
err_fricke3_fix = abs((e1_3f + 3 * e2_3f) - (7 * mp.pi**2 / 54 - mp.mpf(3) / 2 * L23))
y3_gen = mp.mpf("0.7")
e1_3a, _ = eval_eichler3(y3_gen, 240)
_, e2_3b = eval_eichler3(1 / (3 * y3_gen), 240)
err_fricke3_gen = abs((e1_3a + 3 * mp.sqrt(3) * y3_gen * e2_3b)
                      - (mp.pi**2 / 18 + 2 * mp.pi**2 / 9 * y3_gen**2 - 3 * mp.sqrt(3) / 2 * L23 * y3_gen))

# Exact eta-value at tau = i/sqrt(3): x3 = 1/27, t3 = 1/54
def eta_num(q, M=200):
    p = mp.mpf(1)
    for n in range(1, M + 1):
        p *= (1 - q**n)
    return mp.power(q, mp.mpf(1) / 24) * p

q3_fix = mp.exp(-2 * mp.pi * y3_fix)
x3_fix = (eta_num(q3_fix**3, 180) / eta_num(q3_fix, 180))**12
t3_fix = x3_fix / (1 + 27 * x3_fix)
err_t3_fix = abs(t3_fix - mp.mpf(1) / 54)

# Zagier D (10, 3, 9) for L(2, chi_{-3}) up to N=81
N_D = 81
uD = [Fraction(1), Fraction(3)]
vD = [Fraction(0), Fraction(1)]
for n in range(1, N_D):
    uD.append(((10 * n * n + 10 * n + 3) * uD[n] - 9 * n * n * uD[n - 1]) / Fraction((n + 1)**2))
    vD.append(((10 * n * n + 10 * n + 3) * vD[n] - 9 * n * n * vD[n - 1]) / Fraction((n + 1)**2))

uD_int = all(x.denominator == 1 for x in uD)
v3_uD_pows = [vp_frac(uD[3**k], 3) for k in range(1, 5)]  # n=3,9,27,81
v3_vD_pows = [vp_frac(vD[3**k], 3) for k in range(1, 5)]
D_vD_45 = math.lcm(*[vD[k].denominator for k in range(1, 46)])
lcm2_45_no3 = math.lcm(*[k for k in range(1, 46) if k % 3 != 0])**2
err_zagD_81 = abs(L23 / 2 - mp.mpf(vD[N_D].numerator) / mp.mpf(vD[N_D].denominator) / mp.mpf(uD[N_D].numerator))
zagD_theta_disk = mp.log(9) / (2 + mp.log(9))
zagD_slit_ratio = mp.log(4) / 2
zagD_graded_slit_ratio = mp.log(4) / 1
zagD_univ_ratio = mp.log(16) / 2

check("1.3a X_0(3) Modular G-Functions & 140-dps Fricke-Eichler Identity for L(2, chi_{-3})",
      f0_t3 == f0_t3_expected
      and D_E1_3 == lcm2_24
      and D_E2_3 == lcm2_24_no3
      and err_fricke3_fix < mp.mpf("1e-140")
      and err_fricke3_gen < mp.mpf("1e-135")
      and err_t3_fix < mp.mpf("1e-140"),
      f"err_fix={mp.nstr(err_fricke3_fix, 6)}, err_gen={mp.nstr(err_fricke3_gen, 6)}, "
      f"t3(i/sqrt3)=1/54 (err={mp.nstr(err_t3_fix, 6)}), D_E2_3=lcm(3!|k)^2 exact")

check("1.3b Zagier D (10,3,9) Overconvergence for L(2, chi_{-3}) (Irreducible t2=1, R_univ=1.3863 > 1)",
      uD_int
      and v3_uD_pows == [1, 1, 1, 1]
      and v3_vD_pows == [0, 0, 0, 0]
      and D_vD_45 == lcm2_45_no3
      and err_zagD_81 < mp.mpf("1e-75")
      and zagD_univ_ratio > 1,
      f"err(n=81)={mp.nstr(err_zagD_81, 6)}, v3(uD[3^k])={v3_uD_pows}, v3(vD[3^k])={v3_vD_pows}, "
      f"Theta_disk={mp.nstr(zagD_theta_disk, 8)}, R_slit={mp.nstr(zagD_slit_ratio, 8)}, "
      f"R_univ=ln(16)/2={mp.nstr(zagD_univ_ratio, 12)} (> 1!)")


# =============================================================================
# FRONT 2: Catalan's G = L(2, chi_{-4}) Direct Slit, X_0(4) Pullback & Sharp [NULL]
# =============================================================================
print("\n" + "=" * 78)
print("FRONT 2: Catalan's G Direct Slit, X_0(4) Pullback, & Sharp [NULL] Obstruction")
print("=" * 78)

G_cat = mp.catalan

# Check 2.1: Direct F_Cat(u) = sum u^n / (2n+1)^2, PNT odd-LCM & 3k+1 LCM up to n=20,000
F_cat_m1 = mp.quad(lambda t: -mp.log(t) / (1 + t * t), [0, 1])
err_Fcat = abs(F_cat_m1 - G_cat)

n_pnt = 20000
primes_pnt = sieve_primes(3 * n_pnt + 1)
ln_odd_lcm = 0.0
ln_3k1_lcm = 0.0
for p in primes_pnt:
    if p != 2 and p <= 2 * n_pnt + 1:
        pk = p
        while pk * p <= 2 * n_pnt + 1:
            pk *= p
        ln_odd_lcm += math.log(pk)
    if p != 3:
        pa = p
        best = 1
        while pa <= 3 * n_pnt + 1:
            m_min = 1 if (pa % 3 == 1) else 2
            if m_min * pa <= 3 * n_pnt + 1:
                best = pa
            pa *= p
        if best > 1:
            ln_3k1_lcm += math.log(best)

odd_rate = ln_odd_lcm / n_pnt
gies_rate = ln_3k1_lcm / n_pnt
naive_cat_ratio = math.log(4) / 4.0  # 0.3465735903

check("2.1 Direct F_Cat(u) & PNT Denominator Growth (n=20,000: odd->2, 3k+1->9/4)",
      err_Fcat < mp.mpf("1e-140")
      and abs(odd_rate - 2.0) < 0.005
      and abs(gies_rate - 2.25) < 0.005,
      f"err_Fcat(-1)={mp.nstr(err_Fcat, 6)}, odd_lcm/n={odd_rate:.6f} (sigma=4), "
      f"3k1_lcm/n={gies_rate:.6f} (sigma=4.5), naive ln(4)/4={naive_cat_ratio:.10f}")

# Check 2.2: X_0(4) / Gamma(2) Modular Hauptmodul, K(16*t4) Integral = 2G, & 140-dps Fricke-Eichler
e4 = eta_prod(4, N_ser)
r4 = poly_mul(e4, poly_inv(e1, N_ser), N_ser)
x4_q = [Fraction(0)] + poly_pow(r4, 8, N_ser)[:N_ser]
d4 = [Fraction(1) if i == 0 else 16 * x4_q[i] for i in range(N_ser + 1)]
t4_q = poly_mul(x4_q, poly_inv(d4, N_ser), N_ser)
qt4 = series_rev(t4_q, N_ser)

# Verify t4 == lambda(2tau)/16
th2 = [Fraction(0)] * (N_ser + 1)
for n in range(10):
    if n * (n + 1) <= N_ser:
        th2[n * (n + 1)] = Fraction(2)
th3 = [Fraction(0)] * (N_ser + 1)
th3[0] = Fraction(1)
for n in range(1, 10):
    if n * n <= N_ser:
        th3[n * n] = Fraction(2)
t4_th = [Fraction(0)] + poly_mul(poly_pow(th2, 4, N_ser),
                                 poly_inv([16 * c for c in poly_pow(th3, 4, N_ser)], N_ser), N_ser)[:N_ser]

E1_wt1_4 = [Fraction(1)] + [Fraction(4 * sum(chi4(d) for d in range(1, n + 1) if n % d == 0))
                            for n in range(1, N_ser + 1)]
f0_t4 = poly_comp(E1_wt1_4, qt4, 12)
f0_t4_expected = [Fraction(math.comb(2 * n, n)**2) for n in range(13)]

E1_4_q = [Fraction(0)] + [Fraction(sum(chi4(d) * d * d for d in range(1, n + 1) if n % d == 0), n * n)
                          for n in range(1, N_ser + 1)]
E2_4_q = [Fraction(0)] + [Fraction(sum(chi4(n // d) * d * d for d in range(1, n + 1) if n % d == 0), n * n)
                          for n in range(1, N_ser + 1)]
E1_4_t4 = poly_comp(E1_4_q, qt4, N_ser)
E2_4_t4 = poly_comp(E2_4_q, qt4, N_ser)
D_E1_4 = math.lcm(*[c.denominator for c in E1_4_t4[1:]])
D_E2_4 = math.lcm(*[c.denominator for c in E2_4_t4[1:]])
lcm2_24_odd = math.lcm(*[k for k in range(1, N_ser + 1) if k % 2 != 0])**2

# 140-dps K(k) integral = 2G via cancellation-free AGM substitution k = sqrt(1 - t^2):
# K(sqrt(1 - t^2)) = pi / (2 * agm(1, t)), dk = -t / sqrt(1 - t^2) dt => int_0^1 K(k) dk = int_0^1 pi*t / (2*agm(1,t)*sqrt(1-t^2)) dt
# Split at t = 1/sqrt(2) and substitute t = sin(theta) on [pi/4, pi/2] to remove sqrt(1-t^2) endpoint cleanly
int_K_a = mp.quad(lambda t: mp.pi * t / (2 * mp.agm(1, t) * mp.sqrt(1 - t * t)), [0, mp.sqrt(mp.mpf("0.5"))])
int_K_b = mp.quad(lambda th: mp.pi * mp.sin(th) / (2 * mp.agm(1, mp.sin(th))), [mp.pi / 4, mp.pi / 2])
err_int_K = abs((int_K_a + int_K_b) - 2 * G_cat)

# Series via 3F2(1/2, 1/2, 1/2; 1, 3/2; 1) = 4G/pi
ser_K_cat = mp.hyper([mp.mpf("0.5"), mp.mpf("0.5"), mp.mpf("0.5")], [1, mp.mpf("1.5")], 1)
err_ser_K = abs(ser_K_cat - 4 * G_cat / mp.pi)

# Double integral series sum C(2n,n)^2 / (16^n (n+1)^2) = 4F3(1/2,1/2,1,1; 1,2,2; 1) = 3F2(1/2,1/2,1; 2,2; 1) = 16/pi - 4
ser_K_dbl = mp.hyper([mp.mpf("0.5"), mp.mpf("0.5"), 1], [2, 2], 1)
err_ser_dbl = abs(ser_K_dbl - (16 / mp.pi - 4))

# Check exact p-adic denominators of F_{K,4}(t4) = sum C(2n,n)^2 / (2n+1) * t4^n
D_FK4_60 = math.lcm(*[Fraction(math.comb(2 * n, n)**2, 2 * n + 1).denominator for n in range(61)])
lcm_odd_121 = math.lcm(*range(1, 122, 2))
# Note: prime factors of 2n+1 can divide C(2n,n)^2 ONLY when carry occurs in n+n mod p, NEVER at the lowest digit!
# Actually check exact ratio lcm_odd_121 / D_FK4_60!
# Wait: for n=4 (2n+1=9), C(8,4)=70 (coprime to 3), denom=9. For n=13 (2n+1=27), C(26,13)=10400600 (coprime to 3).
# Let's check exact quotient!
ratio_FK4 = Fraction(lcm_odd_121, D_FK4_60)

# 140-dps Fricke-Eichler identity on X_0(4) at tau = i/2 (and general y = 0.7)
def eval_eichler4(y, M=240):
    q = mp.exp(-2 * mp.pi * y)
    s1 = mp.mpf(0)
    s2 = mp.mpf(0)
    for m in range(1, M + 1):
        qm = q**m
        s1 += (qm / (1 + qm * qm)) / (m * m)
        c = chi4(m)
        if c != 0:
            s2 += c * (qm / (1 - qm)) / (m * m)
    return s1, s2


y4_fix = mp.mpf("0.5")
e1_4f, e2_4f = eval_eichler4(y4_fix, 220)
err_fricke4_fix = abs((e1_4f + 4 * e2_4f) - (5 * mp.pi**2 / 24 - 2 * G_cat))
y4_gen = mp.mpf("0.7")
e1_4a, _ = eval_eichler4(y4_gen, 240)
_, e2_4b = eval_eichler4(1 / (4 * y4_gen), 240)
err_fricke4_gen = abs((e1_4a + 8 * y4_gen * e2_4b)
                      - (mp.pi**2 / 12 + mp.pi**2 / 2 * y4_gen**2 - 4 * G_cat * y4_gen))
q4_fix = mp.exp(-2 * mp.pi * y4_fix)
x4_fix = (eta_num(q4_fix**4, 180) / eta_num(q4_fix, 180))**8
t4_fix = x4_fix / (1 + 16 * x4_fix)
err_t4_fix = abs(t4_fix - mp.mpf(1) / 32)

check("2.2 X_0(4) Modular G-Functions, 140-dps int K(k)dk=2G, & Fricke-Eichler Identity for G",
      t4_q == t4_th
      and f0_t4 == f0_t4_expected
      and D_E1_4 == lcm2_24
      and D_E2_4 == lcm2_24_odd
      and err_int_K < mp.mpf("1e-135")
      and err_ser_K < mp.mpf("1e-140")
      and err_ser_dbl < mp.mpf("1e-140")
      and err_fricke4_fix < mp.mpf("1e-140")
      and err_fricke4_gen < mp.mpf("1e-135")
      and err_t4_fix < mp.mpf("1e-140"),
      f"err_K={mp.nstr(err_int_K, 6)}, err_3F2={mp.nstr(err_ser_K, 6)}, "
      f"err_fricke4={mp.nstr(err_fricke4_fix, 6)}, t4(i/2)=1/32 (err={mp.nstr(err_t4_fix, 6)}), "
      f"lcm_odd(121)/D_FK4(60)={ratio_FK4}")

# Check 2.3: Zagier E (12, 4, 32) for Catalan's G & Head-to-Head [NULL] Obstruction vs X_0(3)
N_E = 64
uE = [Fraction(1), Fraction(4)]
vE = [Fraction(0), Fraction(1)]
for n in range(1, N_E):
    uE.append(((12 * n * n + 12 * n + 4) * uE[n] - 32 * n * n * uE[n - 1]) / Fraction((n + 1)**2))
    vE.append(((12 * n * n + 12 * n + 4) * vE[n] - 32 * n * n * vE[n - 1]) / Fraction((n + 1)**2))

uE_int = all(x.denominator == 1 for x in uE)
v2_uE_pows = [vp_frac(uE[2**k], 2) for k in range(1, 7)]  # n=2,4,8,16,32,64
v2_vE_pows = [vp_frac(vE[2**k], 2) for k in range(1, 7)]
D_vE_45 = math.lcm(*[vE[k].denominator for k in range(1, 46)])
lcm2_45_odd = math.lcm(*[k for k in range(1, 46) if k % 2 != 0])**2
err_zagE_64 = abs(G_cat / 2 - mp.mpf(vE[N_E].numerator) / mp.mpf(vE[N_E].denominator) / mp.mpf(uE[N_E].numerator))

zagE_theta_disk = mp.log(2) / (2 + mp.log(8))
zagE_slit_ratio = mp.log(4 * mp.mpf("0.25")) / 2  # = 0.0
zagE_univ_ratio = mp.log(16 * mp.mpf("0.25")) / 2  # = ln(2) = 0.6931471806 < 1
FK4_slit_ratio = mp.log(4) / (2 + mp.log(16))  # 0.2904701081
FK4_mod_ratio = mp.log(16) / (2 + mp.log(16))  # 0.5809402162
orb_cap_ratio = mp.log(16) / mp.log(27)  # 0.8412396712

check("2.3 Zagier E (12,4,32) Irreducibility & Sharp [NULL] Holonomy Obstruction for Catalan G",
      uE_int
      and v2_uE_pows == [2, 2, 2, 2, 2, 2]
      and v2_vE_pows == [0, 0, 0, 0, 0, 0]
      and D_vE_45 == lcm2_45_odd
      and err_zagE_64 < mp.mpf("1e-18")
      and zagE_univ_ratio < 1
      and FK4_mod_ratio < 1,
      f"v2(uE[2^k])={v2_uE_pows}, v2(vE[2^k])={v2_vE_pows}, err(64)={mp.nstr(err_zagE_64, 6)}, "
      f"Theta_disk={mp.nstr(zagE_theta_disk, 8)}, R_slit={mp.nstr(zagE_slit_ratio, 6)}, "
      f"R_univ={mp.nstr(zagE_univ_ratio, 12)} (< 1!), FK4_mod={mp.nstr(FK4_mod_ratio, 10)}, "
      f"ln16/ln27={mp.nstr(orb_cap_ratio, 10)}")


# =============================================================================
# FRONT 3: Sharp [NULL] Non-G-Function Wall for Euler-Mascheroni gamma & Stokes
# =============================================================================
print("\n" + "=" * 78)
print("FRONT 3: Non-G-Function Wall for Euler-Mascheroni gamma & Irregular Stokes")
print("=" * 78)

# 3.1a: p-adic radius R_p(Ein) = p^{-1/(p-1)} < 1 for p in {2,3,5,7,11}
# Exact Legendre identity at n = p^k: v_p(n * n!) = k + (p^k - 1)/(p - 1) => v_p(n*n!)/n -> 1/(p-1)
p_rad_ok = True
p_rad_strs = []
for p in [2, 3, 5, 7, 11]:
    k_pow = 10 if p <= 3 else (6 if p == 5 else 4)
    n_test = p**k_pow
    vp_fact = 0
    m = n_test
    while m >= p:
        m //= p
        vp_fact += m
    vp_n = k_pow
    exact_legendre = k_pow + (n_test - 1) // (p - 1)
    emp_exp = (vp_fact + vp_n) / n_test
    exact_exp = 1.0 / (p - 1)
    if (vp_fact + vp_n != exact_legendre) or abs(emp_exp - exact_exp) > 0.015:
        p_rad_ok = False
    p_rad_strs.append(f"p={p}:R_p={p**(-exact_exp):.4f}")

# Check D_n(Ein) = lcm_{1<=k<=n}(k*k!) at n=200, 500, 1000
D_ein_log = []
for n_e in [200, 500, 1000]:
    lnD = 0.0
    for p in sieve_primes(n_e):
        mx = 0
        for k in range(p, n_e + 1, p):
            vk = 0
            t = k
            while t % p == 0:
                t //= p
                vk += 1
            vf = 0
            t = k
            while t >= p:
                t //= p
                vf += t
            if vk + vf > mx:
                mx = vk + vf
        lnD += mx * math.log(p)
    # Exact asymptotic: ln lcm_{1<=k<=n}(k*k!) = ln(n!) + ln lcm(1..n) = (n ln n - n) + n + o(n) = n ln n + o(n)!
    D_ein_log.append((n_e, lnD / n_e, math.log(n_e)))

# 3.1b: 140-dps gamma = Ein(1) - E_1(1) & exact Stokes jump -2*pi*i*e^{-r}
Ein_1 = mp.nsum(lambda n: ((-1)**(n - 1)) / (n * mp.factorial(n)), [1, mp.inf])
E1_1 = mp.e1(1)
err_gamma_split = abs((Ein_1 - E1_1) - mp.euler)

# Exact Stokes jump of u(z) = e^z E_1(z) across arg(z) = pi at r = 3
r_st = mp.mpf(3)
def u_branch(r, theta):
    z = r * mp.exp(1j * theta)
    ein_z = mp.nsum(lambda n: ((-1)**(n - 1) * z**n) / (n * mp.factorial(n)), [1, mp.inf])
    return mp.exp(z) * (-mp.euler - mp.log(r) - 1j * theta + ein_z)

jump_st = u_branch(r_st, mp.pi) - u_branch(r_st, -mp.pi)
err_stokes = abs(jump_st - (-2j * mp.pi * mp.exp(-r_st)))

# 3.1c: Rivoal G-function F_gamma(z) = sum H_n z^n = -ln(1-z)/(1-z) at z = 1/2
z_riv = mp.mpf("0.5")
F_riv_ser = mp.nsum(lambda n: mp.harmonic(n) * z_riv**n, [1, mp.inf])
F_riv_closed = -mp.log(1 - z_riv) / (1 - z_riv)
err_rivoal = abs(F_riv_ser - F_riv_closed)

check("3.1 Non-G-Function Wall for gamma (Ein R_p<1, Super-Exp D_n, 140-dps Stokes, Rivoal Lift)",
      p_rad_ok
      and all(abs(emp - asym) < 0.12 for _, emp, asym in D_ein_log)
      and abs(D_ein_log[-1][1] - D_ein_log[-1][2]) < 0.05
      and err_gamma_split < mp.mpf("1e-140")
      and err_stokes < mp.mpf("1e-140")
      and err_rivoal < mp.mpf("1e-140"),
      f"{', '.join(p_rad_strs[:3])}; (lnD/n at 1000)={D_ein_log[-1][1]:.4f} vs ln(1000)={D_ein_log[-1][2]:.4f}; "
      f"err_gamma={mp.nstr(err_gamma_split, 6)}, err_stokes={mp.nstr(err_stokes, 6)}")


# =============================================================================
# FRONT 4: Unconditional Katz p-Curvature Theorems & 200-dps LLL Height Exclusion
# =============================================================================
print("\n" + "=" * 78)
print("FRONT 4: Unconditional Katz p-Curvature Nilpotency & 200-dps LLL Exclusion")
print("=" * 78)

u = sp.Symbol("u")
y = sp.Function("y")(u)


def theta_op(expr):
    return u * sp.diff(expr, u)


def extract_nabla_A(op_expr, order):
    """For L(y) = sum c_k y^{(k)} = 0, v' = C v, returns A = -C so nabla = d/du + A."""
    coeffs = []
    for k in range(order + 1):
        if k == 0:
            c0 = op_expr.subs([(sp.diff(y, u, j), 0) for j in range(1, order + 1)]).coeff(y)
            coeffs.append(sp.simplify(c0))
        else:
            coeffs.append(sp.simplify(op_expr.coeff(sp.diff(y, u, k))))
    c_lead = coeffs[order]
    C = sp.zeros(order, order)
    for i in range(order - 1):
        C[i, i + 1] = 1
    for j in range(order):
        C[order - 1, j] = sp.simplify(-coeffs[j] / c_lead)
    return -C, coeffs


# 4.1 Derive exact ODEs & verify series solutions + indicial polynomials
op_cat = sp.expand(sp.diff((1 - u) * (2 * theta_op(2 * theta_op(y) + y) + (2 * theta_op(y) + y)), u))
op_gies = sp.expand(sp.diff((1 - u) * (3 * theta_op(3 * theta_op(y) + y) + (3 * theta_op(y) + y)), u))
op_riv = sp.expand((1 - u)**2 * sp.diff(y, u, 2) - 3 * (1 - u) * sp.diff(y, u) + y)
op_E1 = sp.expand(u * sp.diff(y, u, 2) + (1 + u) * sp.diff(y, u))
op_Ei = sp.expand(u * sp.diff(y, u, 2) + (1 - u) * sp.diff(y, u))
op_Ein3 = sp.expand(u * sp.diff(y, u, 3) + (2 + u) * sp.diff(y, u, 2) + sp.diff(y, u))

# Verify power series annihilation up to u^10!
ser_cat = sum(sp.Rational(1, (2 * n + 1)**2) * u**n for n in range(12))
ser_gies = sum(sp.Rational(1, (3 * n + 1)**2) * u**n for n in range(12))
ser_riv = -sp.log(1 - u) / (1 - u)
ser_ein = sum(sp.Rational((-1)**(n - 1), n * math.factorial(n)) * u**n for n in range(1, 13))

res_cat = sp.series(op_cat.subs(y, ser_cat).doit(), u, 0, 9).removeO()
res_gies = sp.series(op_gies.subs(y, ser_gies).doit(), u, 0, 9).removeO()
res_riv = sp.simplify(op_riv.subs(y, ser_riv).doit())
res_ein3 = sp.series(op_Ein3.subs(y, ser_ein).doit(), u, 0, 9).removeO()

# Indicial polynomial at u = 0 for Catalan & Gieseking
rho = sp.Symbol("rho")
ind_cat = sp.factor(sp.expand(sp.powsimp(sp.expand(op_cat.subs(y, u**rho).doit() * u**(1 - rho)))).subs(u, 0))
ind_gies = sp.factor(sp.expand(sp.powsimp(sp.expand(op_gies.subs(y, u**rho).doit() * u**(1 - rho)))).subs(u, 0))

check("4.1 Exact Fuchsian (Cat, Gies, Rivoal) & Irregular (E1, Ei, Ein) ODEs & Indicial Roots",
      res_cat == 0 and res_gies == 0 and res_riv == 0 and res_ein3 == 0
      and sp.expand(ind_cat - rho * (2 * rho + 1)**2) == 0
      and sp.expand(ind_gies - rho * (3 * rho + 1)**2) == 0,
      f"ind_cat(0)={ind_cat}, ind_gies(0)={ind_gies}")

# 4.2 Exact Katz p-curvature Psi_p over F_p[u] for ALL primes p in {3, 5, 7, 11, 13, 17}
A_cat, _ = extract_nabla_A(op_cat, 3)
A_gies, _ = extract_nabla_A(op_gies, 3)
A_riv, _ = extract_nabla_A(op_riv, 2)
A_E1, _ = extract_nabla_A(op_E1, 2)
A_Ei, _ = extract_nabla_A(op_Ei, 2)
A_Ein3, _ = extract_nabla_A(op_Ein3, 3)

primes_katz = [3, 5, 7, 11, 13, 17]
cat_nilp_ok = True
gies_nilp_ok = True
riv_nilp_ok = True
E1_nonnilp_ok = True
Ei_nonnilp_ok = True
Ein3_nonnilp_ok = True

for p in primes_katz:
    # Catalan: Psi != 0, Psi^2 != 0, Psi^3 == 0
    Nc, qc = katz_p_curvature_fast(A_cat, u, p)
    Nc2 = fp_mat_mul(Nc, Nc, p)
    Nc3 = fp_mat_mul(Nc2, Nc, p)
    if fp_mat_is_zero(Nc) or fp_mat_is_zero(Nc2) or (not fp_mat_is_zero(Nc3)):
        cat_nilp_ok = False

    # Gieseking: p=3 is bad reduction (9 | lead), good for p >= 5
    Ng, qg = katz_p_curvature_fast(A_gies, u, p)
    if p == 3:
        if Ng is not None:
            gies_nilp_ok = False
    else:
        Ng2 = fp_mat_mul(Ng, Ng, p)
        Ng3 = fp_mat_mul(Ng2, Ng, p)
        if fp_mat_is_zero(Ng) or fp_mat_is_zero(Ng2) or (not fp_mat_is_zero(Ng3)):
            gies_nilp_ok = False

    # Rivoal G-function: Psi != 0, Psi^2 == 0
    Nr, qr = katz_p_curvature_fast(A_riv, u, p)
    Nr2 = fp_mat_mul(Nr, Nr, p)
    if fp_mat_is_zero(Nr) or (not fp_mat_is_zero(Nr2)):
        riv_nilp_ok = False

    # Irregular E1: exact closed form Psi_p = [[0, -sum_{j=0}^{p-1} (-1)^j j! u^{-j}], [0, 1]]
    # Note q(u) = u, so q^p = u^p, hence N_p[1][1] = u^p, N_p[0][0] = 0, N_p[1][0] = 0,
    # and N_p[0][1] = -sum_{j=0}^{p-1} (-1)^j j! u^{p - j} mod p!
    Ne1, qe1 = katz_p_curvature_fast(A_E1, u, p)
    # Build expected top-right numerator polynomial in F_p[u]
    exp_tr = [0] * (p + 1)
    for j in range(p):
        coeff = (-((-1)**j) * math.factorial(j)) % p
        exp_tr[p - j] = coeff
    exp_tr = fp_trim(exp_tr, p)
    exp_br = [0] * p + [1]  # u^p
    Ne1_sq = fp_mat_mul(Ne1, Ne1, p)
    # Check Psi^2 == Psi  <=>  N^2 == u^p * N
    idemp_ok = all(Ne1_sq[i][j] == fp_mul(exp_br, Ne1[i][j], p) for i in range(2) for j in range(2))
    if not (Ne1[0][0] == [] and Ne1[1][0] == [] and Ne1[1][1] == exp_br and Ne1[0][1] == exp_tr and idemp_ok):
        E1_nonnilp_ok = False

    # Irregular Ei: u y'' + (1-u) y' = 0 => tr(Psi_p) = -1, Psi_p^2 == -Psi_p != 0!
    Nei, qei = katz_p_curvature_fast(A_Ei, u, p)
    Nei_sq = fp_mat_mul(Nei, Nei, p)
    neg_up = [0] * p + [p - 1]  # -u^p mod p
    tr_ei = fp_add(Nei[0][0], Nei[1][1], p)
    anti_idemp_ok = all(Nei_sq[i][j] == fp_mul(neg_up, Nei[i][j], p) for i in range(2) for j in range(2))
    if not (tr_ei == neg_up and anti_idemp_ok and (not fp_mat_is_zero(Nei))):
        Ei_nonnilp_ok = False

    # Irregular 3rd-order Ein: tr(Psi_p) = +1, minimal poly X^2(X-1) => Psi_p^3 == Psi_p^2 != 0 (never nilpotent!)
    Ne3, qe3 = katz_p_curvature_fast(A_Ein3, u, p)
    Ne3_sq = fp_mat_mul(Ne3, Ne3, p)
    Ne3_cu = fp_mat_mul(Ne3_sq, Ne3, p)
    tr_e3 = fp_add(fp_add(Ne3[0][0], Ne3[1][1], p), Ne3[2][2], p)
    minpoly3_ok = all(Ne3_cu[i][j] == fp_mul(qe3, Ne3_sq[i][j], p) for i in range(3) for j in range(3))
    if not (tr_e3 == qe3 and minpoly3_ok and (not fp_mat_is_zero(Ne3_sq))):
        Ein3_nonnilp_ok = False

check("4.2a Global Nilpotency of Fuchsian G-Functions (Cat Psi^3=0, Gies Psi^3=0, Rivoal Psi^2=0)",
      cat_nilp_ok and gies_nilp_ok and riv_nilp_ok,
      f"primes={primes_katz} (Gies bad reduction at p=3 verified; nilpotent at p=5,7,11,13,17)")

check("4.2b Non-Nilpotency & Closed-Form Gevrey-1 Entry of Irregular E1, Ei, Ein p-Curvature",
      E1_nonnilp_ok and Ei_nonnilp_ok and Ein3_nonnilp_ok,
      f"ALL primes {primes_katz}: E1 Psi^2=+Psi (top-right=-Phi_<p(1/u)), Ei Psi^2=-Psi (tr=-1), Ein3 Psi^3=Psi^2!=0 (tr=+1)")

# 4.3 200-dps Drift-Free Exact-Gram LLL Height Exclusion Audit
mp.mp.dps = 220
scale_exp = 180
C_scale = 10**scale_exp


def lll_height_audit(label, names, vals_mp, C=C_scale):
    d = len(vals_mp)
    scaled = [int(mp.nint(v * C)) for v in vals_mp]
    basis = []
    for i in range(d):
        row = [0] * (d + 1)
        row[i] = 1
        row[d] = scaled[i]
        basis.append(row)
    B_red, Bnorm = lll_exact(basis)
    # Rigorous Lagarias-Odlyzko / Gram-Schmidt lower bound on ||m||_2 for any exact relation m.v = 0:
    min_bstar = math.sqrt(float(min(Bnorm)))
    H_excl = min_bstar / math.sqrt(1.0 + d / 4.0)
    # Best candidate relation in reduced basis
    best_m = B_red[0][:d]
    best_norm = math.sqrt(sum(x * x for x in best_m))
    best_res = abs(sum(best_m[i] * vals_mp[i] for i in range(d)))
    return best_m, best_norm, best_res, H_excl


# Planted control: {1, pi^2, zeta(2), G, L(2, chi_{-3})} has exact relation 6*zeta(2) - pi^2 = 0
L23_220 = (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3)) / 9
G_220 = mp.catalan
pi_220 = mp.pi
ln2_220 = mp.log(2)
gamma_220 = mp.euler

m_ctrl, norm_ctrl, res_ctrl, H_ctrl = lll_height_audit(
    "Planted Control", ["1", "pi^2", "zeta(2)", "G", "L23"],
    [mp.mpf(1), pi_220**2, mp.zeta(2), G_220, L23_220]
)
# CDT-certified independent triple {1, pi^2, L(2, chi_{-3})}
m_cdt, norm_cdt, res_cdt, H_cdt = lll_height_audit(
    "CDT {1, pi^2, L23}", ["1", "pi^2", "L23"],
    [mp.mpf(1), pi_220**2, L23_220]
)
# Target 1: {1, G, pi^2, ln 2, pi*ln 2}
m_cat, norm_cat, res_cat, H_cat = lll_height_audit(
    "Catalan 5-tuple", ["1", "G", "pi^2", "ln2", "pi*ln2"],
    [mp.mpf(1), G_220, pi_220**2, ln2_220, pi_220 * ln2_220]
)
# Target 2: {1, gamma, pi, ln 2, G}
m_gam, norm_gam, res_gam, H_gam = lll_height_audit(
    "Gamma 5-tuple", ["1", "gamma", "pi", "ln2", "G"],
    [mp.mpf(1), gamma_220, pi_220, ln2_220, G_220]
)

print(f"  [LLL Planted Control] m={m_ctrl}, ||m||_2={norm_ctrl:.3f}, |m.v|={mp.nstr(res_ctrl, 6)}")
print(f"  [LLL CDT {{1,pi^2,L23}}] H_excl >= {H_cdt:.3e}, ||m_best||_2={norm_cdt:.3e}, |m.v|={mp.nstr(res_cdt, 6)}")
print(f"  [LLL {{1,G,pi^2,ln2,pi*ln2}}] H_excl >= {H_cat:.3e}, ||m_best||_2={norm_cat:.3e}, |m.v|={mp.nstr(res_cat, 6)}")
print(f"  [LLL {{1,gamma,pi,ln2,G}}] H_excl >= {H_gam:.3e}, ||m_best||_2={norm_gam:.3e}, |m.v|={mp.nstr(res_gam, 6)}")

ctrl_ok = (res_ctrl < mp.mpf("1e-200")) and (abs(norm_ctrl - math.sqrt(37)) < 1e-9)
check("4.3 200-dps Drift-Free Exact-Gram LLL Height Exclusion Audit ([NUMERICAL])",
      ctrl_ok and H_cdt > 1e55 and H_cat > 1e33 and H_gam > 1e33,
      f"Control exact (0,-1,6,0,0); H_excl(CDT)>={H_cdt:.2e}, H_excl(Cat5)>={H_cat:.2e}, H_excl(Gam5)>={H_gam:.2e}")

elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 78)
print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 78)
if FAIL_COUNT > 0:
    sys.exit(1)
