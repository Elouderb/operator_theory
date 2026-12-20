"""
verify_catalan_g_kfold_even_beta_snf_symmetries_5d.py
=====================================================
Verification suite for:
  theorems/catalan_g_kfold_even_beta_snf_symmetries_5d.md

Pushing the k-Fold All-Half-Integer Coupled Dirichlet-Beta Tensor Family
K_{k,half}^{(G)}(a, b, 2a+b) and its Parity-Flipped Very-Well-Poised Dual
Ktilde_{k,half}^{(G)}(a, b) to Their True Mathematical Limit:
  - Front 1: Exact Super-Catalan Odd-Prime Cancellation Phi_SC(a, b; x),
             Universal Scale-Invariant Function omega_SC(rho),
             Asymmetric Pure-G Reflection Loci (Types A & B), and
             Well-Poised / Whipple S_5 Group Collapse.
  - Front 2: Pure-G {1, G} Record (0.608771 raw) + Normalization-Inflation
             Illusion Theorem & True Invariant Theta_can Audit + Modified
             3-Fold Kernel [NULL] Boundaries.
  - Front 3: Unconditional 2-Adic Euler-Mahler Co-Rank-1 SNF Theorem
             (beta_2^{SNF} = ((d-1)/d)*beta_2), Unconditional Zero-SNF
             k = 14 Crossing (1.001322 > 1), and k = 13 6-Even-Beta Crossing
             (1.006570 > 1, sub 1.008409 > 1) Certified on Actual 7x7 LLL Forms.
  - Front 4: Complete k = 3..15 Landscape Scorecard & Structural Wall Audit.

CPU Budget: Strictly <= 4 CPU threads.
"""

import os
import sys
import time
import math
from fractions import Fraction

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp, hermite_normal_form
import mpmath as mp

mp.mp.dps = 120

t0_start = time.time()
CHECKS = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    CHECKS.append((name, cond, detail))
    print(f"[{status}] {name}: {detail}")
    return cond


# ==============================================================================
# HELPER FUNCTIONS (EXACT ARITHMETIC, 2-ADIC SNF/HNF/LLL, SADDLE & DIGAMMA)
# ==============================================================================

def v2_int(n):
    if n == 0:
        return 999999
    n = abs(n)
    return (n & -n).bit_length() - 1


def v2_frac(q):
    if q == 0:
        return 999999
    return v2_int(q.numerator) - v2_int(q.denominator)


def vp_int(n, p):
    if n == 0:
        return 999999
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def is_prime(p):
    if p < 2:
        return False
    if p == 2:
        return True
    if p % 2 == 0:
        return False
    d = 3
    while d * d <= p:
        if p % d == 0:
            return False
        d += 2
    return True


def frac_mp(q):
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)


def beta_mp(m):
    if m == 1:
        return mp.pi / 4
    if m == 2:
        return mp.catalan
    return mp.power(4, -m) * (mp.hurwitz(m, mp.mpf(1) / 4) - mp.hurwitz(m, mp.mpf(3) / 4))


def lll_exact(basis):
    """Exact Fraction-arithmetic LLL lattice reduction (delta = 3/4)."""
    B = [[Fraction(x) for x in row] for row in basis]
    n = len(B)

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gs(Bmat):
        Bo = []
        mu = [[Fraction(0)] * n for _ in range(n)]
        norm = []
        for i in range(n):
            v = list(Bmat[i])
            for j in range(i):
                mu[i][j] = dot(Bmat[i], Bo[j]) / norm[j]
                v = [v[k] - mu[i][j] * Bo[j][k] for k in range(len(v))]
            Bo.append(v)
            norm.append(dot(v, v))
        return Bo, mu, norm

    Bo, mu, norm = gs(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = round(float(mu[k][j]))
                B[k] = [B[k][t] - q * B[j][t] for t in range(len(B[k]))]
                Bo, mu, norm = gs(B)
        if norm[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * norm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bo, mu, norm = gs(B)
            k = max(k - 1, 1)
    return [[int(x) for x in row] for row in B]


def lattice_2adic_kernel(M_int, K):
    """Exact basis of Lambda_K = {w in Z^d : w * M_int == 0 (mod 2^K)} via SNF + HNF."""
    d = len(M_int)
    mod = 1 << K
    M_mod = sp.Matrix([[x % mod for x in row] for row in M_int])
    S, U, _ = smith_normal_decomp(M_mod)
    v2_S = [min(K, v2_int(int(S[i, i]))) for i in range(d)]
    idx_exp = sum(max(0, K - s) for s in v2_S)
    cols = []
    for i in range(d):
        mult = 1 << max(0, K - v2_S[i])
        cols.append([(int(U[i, j]) * mult) % mod for j in range(d)])
    for i in range(d):
        cols.append([mod if i == j else 0 for j in range(d)])
    H = hermite_normal_form(sp.Matrix(cols).T)
    B = [[int(H[r, c]) for r in range(d)] for c in range(d)]
    return B, v2_S, idx_exp


def eval_Kk_half_sym(k, a, b, c):
    """Exact Fraction evaluator for symmetric K_{k,half}(a, b, c)."""
    pref = Fraction(math.factorial(b) ** k, (2 ** k) * math.factorial(c))
    B = [Fraction(0)] * (k + 1)
    D_rat = Fraction(0)
    alt = [[Fraction(0)] for _ in range(k + 1)]
    for u in range(a + b + 1):
        sgn_u = (-1) ** u
        denom = 2 * u + 1
        pow_d = 1
        for m in range(1, k + 1):
            pow_d *= denom
            alt[m].append(alt[m][-1] + Fraction(sgn_u, pow_d))
    for s in range(a, a + b + 1):
        t0 = Fraction(-2 * s - 1, 2)
        g0 = pref
        ps = [Fraction(0)] * k
        for u in range(1, c + 1):
            fv = t0 + u
            g0 *= fv
            inv = Fraction(1) / fv
            pw = inv
            for r in range(1, k):
                ps[r] += pw
                pw *= inv
        for sp_i in range(a, a + b + 1):
            if sp_i != s:
                fv = Fraction(sp_i - s)
                g0 /= (fv ** k)
                inv = Fraction(1) / fv
                pw = inv
                for r in range(1, k):
                    ps[r] -= k * pw
                    pw *= inv
        e = [Fraction(0)] * k
        e[0] = Fraction(1)
        for j in range(1, k):
            e[j] = sum(((-1) ** (r - 1)) * ps[r] * e[j - r] for r in range(1, j + 1)) / j
        sgn = (-1) ** s
        for m in range(1, k + 1):
            cm = g0 * e[k - m]
            coeff = sgn * (2 ** m) * cm
            B[m] += coeff
            D_rat -= coeff * alt[m][s]
    return B[1:], D_rat


def eval_Kk_half_asym(k, a_list, b_list, c):
    """Exact Fraction evaluator for general asymmetric K_{k,half}(a_1..a_k, b_1..b_k; c)."""
    pref = Fraction(1, (2 ** k) * math.factorial(c))
    for b in b_list:
        pref *= math.factorial(b)
    s_min = min(a_list)
    s_max = max(a + b for a, b in zip(a_list, b_list))
    B = [Fraction(0)] * (k + 1)
    D_rat = Fraction(0)
    alt = [[Fraction(0)] for _ in range(k + 1)]
    for u in range(s_max + 1):
        sgn_u = (-1) ** u
        denom = 2 * u + 1
        pow_d = 1
        for m in range(1, k + 1):
            pow_d *= denom
            alt[m].append(alt[m][-1] + Fraction(sgn_u, pow_d))
    for s in range(s_min, s_max + 1):
        mult = sum(1 for a, b in zip(a_list, b_list) if a <= s <= a + b)
        if mult == 0:
            continue
        t0 = Fraction(-2 * s - 1, 2)
        g0 = pref
        ps = [Fraction(0)] * mult
        for u in range(1, c + 1):
            fv = t0 + u
            g0 *= fv
            inv = Fraction(1) / fv
            pw = inv
            for r in range(1, mult):
                ps[r] += pw
                pw *= inv
        for a, b in zip(a_list, b_list):
            for sp_i in range(a, a + b + 1):
                if sp_i != s:
                    fv = Fraction(sp_i - s)
                    g0 /= fv
                    inv = Fraction(1) / fv
                    pw = inv
                    for r in range(1, mult):
                        ps[r] -= pw
                        pw *= inv
        e = [Fraction(0)] * mult
        e[0] = Fraction(1)
        for j in range(1, mult):
            e[j] = sum(((-1) ** (r - 1)) * ps[r] * e[j - r] for r in range(1, j + 1)) / j
        sgn = (-1) ** s
        for m in range(1, mult + 1):
            cm = g0 * e[mult - m]
            coeff = sgn * (2 ** m) * cm
            B[m] += coeff
            D_rat -= coeff * alt[m][s]
    return B[1:], D_rat


def eval_Ktilde(k, a, b):
    """Parity-flipped very-well-poised integral with (1-P)/(1+P)^{2a+b+2}."""
    c0 = 2 * a + b
    B1, D1 = eval_Kk_half_sym(k, a, b, c0 + 1)
    B0, D0 = eval_Kk_half_sym(k, a, b, c0)
    return [2 * B1[m] - B0[m] for m in range(k)], 2 * D1 - D0


def S_min_SC(a, b, x):
    """Exact Super-Catalan periodic cancellation indicator on x = {n/p} in (0, 1)."""
    c = 2 * a + b
    return 1 if (((a * x + 0.5) % 1.0) + ((b * x) % 1.0) < ((c * x) % 1.0) - 1e-12) else 0


def exact_omega_SC(a, b):
    """Exact 120-dps digamma computation of Omega_SC(a, b) and normalized omega_SC(a/b)."""
    c = 2 * a + b
    pts = {Fraction(0), Fraction(1), Fraction(1, b)}
    for m in range(1, 2 * a + 1):
        pts.add(Fraction(m, 2 * a))
    for m in range(1, b + 1):
        pts.add(Fraction(m, b))
    for m in range(1, c + 1):
        pts.add(Fraction(m, c))
    spts = sorted(p for p in pts if 0 <= p <= 1)
    ivs = []
    om = mp.mpf(0)
    for i in range(len(spts) - 1):
        u, v = spts[i], spts[i + 1]
        mid = float((u + v) / 2)
        if S_min_SC(a, b, mid) == 1:
            if ivs and ivs[-1][1] == u:
                ivs[-1] = (ivs[-1][0], v)
            else:
                ivs.append((u, v))
            uf = mp.mpf(u.numerator) / u.denominator
            vf = mp.mpf(v.numerator) / v.denominator
            om += mp.digamma(1 + vf) - mp.digamma(1 + uf)
            if v > Fraction(1, b):
                u0 = max(Fraction(1, b), u)
                u0f = mp.mpf(u0.numerator) / u0.denominator
                om += mp.mpf(1) / u0f - mp.mpf(1) / vf
    return om / b, om, ivs


def int_floor_lcm_rho(rho):
    c = 2.0 * rho + 1.0
    m = int(math.floor(c + 1e-12))
    return c * sum(1.0 / j for j in range(1, m + 1)) - m


def saddle_Kk_asym(a_list, b_list, c):
    lo = 0.0
    hi = min([float(c)] + [float(a) for a in a_list])
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        lhs = mid / (c - mid)
        rhs = 1.0
        for a, b in zip(a_list, b_list):
            rhs *= (a - mid) / (a + b - mid)
        if lhs < rhs:
            lo = mid
        else:
            hi = mid
    u = 0.5 * (lo + hi)
    xs = [(a - u) / (a + b - u) for a, b in zip(a_list, b_list)]
    P = 1.0
    for x in xs:
        P *= x
    return -(sum(a * math.log(x) + b * math.log(1 - x) for a, b, x in zip(a_list, b_list, xs)) - c * math.log(1 + P))


def saddle_rho(k, rho):
    return saddle_Kk_asym([rho] * k, [1.0] * k, 2.0 * rho + 1.0)


def beta_2adic_mahler(m, J=60, bits=48):
    """Direct 2-adic Euler-Mahler series for 16 * beta_2(m) mod 2^bits."""
    M = 1 << (bits + J + 10)
    cur = [pow((2 * u + 1) ** m, -1, M) for u in range(J + 1)]
    acc = 0
    for j in range(J + 1):
        c0 = cur[0]
        if j + 1 <= 4:
            term = (c0 << (4 - (j + 1))) % M
        else:
            shift = j + 1 - 4
            assert c0 % (1 << shift) == 0
            term = (c0 >> shift) % M
        acc = (acc + term) % M if j % 2 == 0 else (acc - term) % M
        cur = [(cur[u + 1] - cur[u]) % M for u in range(len(cur) - 1)]
    return acc % (1 << bits)


def K_hyp(k, a, b, c):
    return ((mp.mpf(1) / (2 ** k)) * (mp.beta(a + mp.mpf("0.5"), b + 1) ** k)
            * mp.hyper([c + 1] + [a + mp.mpf("0.5")] * k, [a + b + mp.mpf("1.5")] * k, -1))


betas_mp = [beta_mp(m) for m in range(1, 16)]

# ==============================================================================
# PART 1: FRONT 1 - SUPER-CATALAN ODD-PRIME CANCELLATION & SYMMETRY STRUCTURE
# ==============================================================================
print("=" * 78)
print("PART 1: FRONT 1 - SUPER-CATALAN ODD-PRIME CANCELLATION & GROUP SYMMETRIES")
print("=" * 78)

# Check 1.1: Super-Catalan Leading Residue Identity & Prime-by-Prime Audit (0 Violations)
sc_viols = 0
sc_checked = 0
sc_hits = 0
audit_cases = [
    (3, 1, 1, 35, False), (3, 2, 1, 27, False), (3, 2, 3, 11, False),
    (3, 3, 4, 8, True),
    (5, 1, 1, 25, False), (5, 2, 3, 11, False),
    (7, 1, 1, 19, False), (7, 2, 3, 9, False),
    (9, 1, 1, 15, False), (11, 1, 1, 13, False),
]
for k, a, b, n, use_tilde in audit_cases:
    c = 2 * a + b
    if use_tilde:
        Bs, Dr = eval_Ktilde(k, a * n, b * n)
    else:
        Bs, Dr = eval_Kk_half_sym(k, a * n, b * n, c * n)
    D = Dr.denominator
    for x in Bs:
        D = math.lcm(D, x.denominator)
    lim = max(k, int(math.isqrt(2 * (a + b) * n)) + 1)
    for p in range(lim + 1, b * n + 1):
        if not is_prime(p):
            continue
        sc_checked += 1
        x = (n / p) % 1.0
        smin = S_min_SC(a, b, x)
        if smin == 1:
            sc_hits += 1
        if vp_int(D, p) > k - smin:
            sc_viols += 1

# Also check Super-Catalan integrality binom(2s,s)*binom(2(cn-s),cn-s)/binom(cn,s) in Z
sc_int_ok = all(
    (math.comb(2 * s, s) * math.comb(2 * (c - s), c - s)) % math.comb(c, s) == 0
    for c in range(3, 25) for s in range(1, c)
)

check("1.1_super_catalan_valuation_and_prime_audit",
      sc_int_ok and sc_viols == 0 and sc_hits >= 10,
      f"Super-Catalan integrality 100%; {sc_checked} primes audited across k=3..11 ({sc_hits} S_min=1 hits), {sc_viols} violations!")

# Check 1.2: Exact 120-dps Closed Forms & Scale Invariance of omega_SC(rho)
w11, om11, iv11 = exact_omega_SC(1, 1)
w12, om12, iv12 = exact_omega_SC(1, 2)
w34, om34, iv34 = exact_omega_SC(3, 4)
w32, om32, iv32 = exact_omega_SC(3, 2)
w53, om53, iv53 = exact_omega_SC(5, 3)
w21, om21, iv21 = exact_omega_SC(2, 1)
w52, om52, iv52 = exact_omega_SC(5, 2)

cl11 = mp.pi / (2 * mp.sqrt(3)) - mp.mpf(3) / 2 * mp.log(3) + 2 * mp.log(2) - mp.mpf(1) / 2
cl12 = mp.pi / 4 - mp.log(2) / 2
err_cl11 = abs(w11 - cl11)
err_cl12 = abs(w12 - cl12)
scale_err = max(abs(exact_omega_SC(m, m)[0] - w11) for m in [2, 3, 5, 13])
peaks_ok = (w12 > w32 > w52 > w21 > w11)

check("1.2_exact_closed_forms_and_scale_invariance_omega_SC",
      err_cl11 < mp.mpf("1e-115") and err_cl12 < mp.mpf("1e-115") and scale_err < mp.mpf("1e-115") and peaks_ok,
      f"scale_err={mp.nstr(scale_err,2)}; w(1/2)=pi/4-ln2/2={mp.nstr(w12,8)} (err={mp.nstr(err_cl12,2)}), w(1)={mp.nstr(w11,8)} (err={mp.nstr(err_cl11,2)}), w(3/4)={mp.nstr(w34,8)}, w(3/2)={mp.nstr(w32,8)}")

# Check 1.3: Asymmetric 3-Fold Pure-G Reflection Types (A & B) & Schur Symmetric Optimality
asym_pure_ok = True
asym_c7_scores = {}
for name, al, bl, c in [
    ("Sym(2,3,7)", [2, 2, 2], [3, 3, 3], 7),
    ("TypeA(1,3;2,1;2,1;5)", [1, 2, 2], [3, 1, 1], 5),
    ("TypeA(2,3;2,3;3,1;7)", [2, 2, 3], [3, 3, 1], 7),
    ("TypeA(1,5;2,3;3,1;7)", [1, 2, 3], [5, 3, 1], 7),
    ("TypeB(2,1;1,2;2,2;5)", [2, 1, 2], [1, 2, 2], 5),
    ("TypeB(2,3;2,2;3,2;7)", [2, 2, 3], [3, 2, 2], 7),
    ("TypeB(2,3;1,3;3,3;7)", [2, 1, 3], [3, 3, 3], 7),
]:
    n = 5 if c == 7 else 3
    Bs, Dr = eval_Kk_half_asym(3, [a * n for a in al], [b * n for b in bl], c * n)
    if Bs[0] != 0 or Bs[2] != 0 or Bs[1] == 0:
        asym_pure_ok = False
    if c == 7:
        D = math.lcm(Bs[1].denominator, Dr.denominator)
        odd = D >> v2_int(D)
        sat = saddle_Kk_asym(al, bl, c)
        asym_c7_scores[name] = (sat, math.log(odd) / n)

sym_beats_all_c7 = all(
    asym_c7_scores["Sym(2,3,7)"][0] > v[0] and asym_c7_scores["Sym(2,3,7)"][1] < v[1]
    for k_, v in asym_c7_scores.items() if k_ != "Sym(2,3,7)"
)

check("1.3_asymmetric_pureG_reflection_types_and_schur_optimality",
      asym_pure_ok and sym_beats_all_c7,
      f"All Type A & Type B 100% pure {{1,G}}; Sym(2,3,7) al={asym_c7_scores['Sym(2,3,7)'][0]:.4f} strictly dominates all c=7 asymmetric tuples!")

# Check 1.4: Well-Poised {k+1}F_k(-1), VWP Parity-Flip {k+2}F_{k+1}(-1), & Whipple S_5 Collapse
max_vwp_err = mp.mpf(0)
max_whip_err = mp.mpf(0)
for (a, b) in [(1, 2), (2, 2), (3, 4)]:
    c = 2 * a + b
    A = mp.mpf(c + 1)
    B_p = a + mp.mpf("0.5")
    E_p = (1 + A) / 2
    ktilde_v = 2 * K_hyp(3, a, b, c + 1) - K_hyp(3, a, b, c)
    f54_v = (mp.beta(B_p, b + 1) ** 3 / 8) * mp.hyper([A, 1 + A / 2, B_p, B_p, B_p], [A / 2, 1 + A - B_p, 1 + A - B_p, 1 + A - B_p], -1)
    # Exact 2-fold S_5 dual I^{(G)}(a+b/2, b/2-1/2, b, a-1/2, b/2-1/2)
    h = a + b // 2
    I_p = b // 2
    j = b
    K_p = a
    I_2fold = (mp.gamma(h + 1) * mp.gamma(I_p + mp.mpf("0.5")) * mp.gamma(K_p + mp.mpf("0.5")) * mp.gamma(j + 1)
               / (mp.gamma(h + I_p + mp.mpf("1.5")) * mp.gamma(K_p + j + mp.mpf("1.5")))
               * mp.hyper([b + 1, h + 1, K_p + mp.mpf("0.5")], [h + I_p + mp.mpf("1.5"), K_p + j + mp.mpf("1.5")], 1))
    C_ab = Fraction((math.factorial(2 * a) ** 2) * (math.factorial(b // 2) ** 2) * (4 ** b),
                    8 * (math.factorial(a) ** 2) * (4 ** (2 * a)) * math.factorial(2 * a + b + 1))
    max_vwp_err = max(max_vwp_err, abs(ktilde_v - f54_v))
    max_whip_err = max(max_whip_err, abs(ktilde_v - frac_mp(C_ab) * I_2fold))

check("1.4_hypergeometric_well_poised_and_whipple_S5_collapse",
      max_vwp_err < mp.mpf("1e-110") and max_whip_err < mp.mpf("1e-110"),
      f"Ktilde_3 == VWP 5F4(-1) (max_err={mp.nstr(max_vwp_err,3)}) == C_{{a,b}} * I_{{S_5}}^(G) (max_err={mp.nstr(max_whip_err,3)})!")

# ==============================================================================
# PART 2: FRONT 2 - PURE-G RECORD, NORMALIZATION-INFLATION ILLUSION, & NULLS
# ==============================================================================
print("\n" + "=" * 78)
print("PART 2: FRONT 2 - PURE-G RECORD, NORMALIZATION-INVARIANT AUDIT, & NULLS")
print("=" * 78)

# Check 2.1: Ktilde_3(3n, 4n) Pure-G Record (0.474967 bare / 0.608771 SNF) & 2x2 SNF
kt34_ok = True
max_kt34_err = mp.mpf(0)
for n in range(1, 7):
    Bs0, Dr0 = eval_Ktilde(3, 3 * n, 4 * n)
    Bs1, Dr1 = eval_Ktilde(3, 3 * n + 1, 4 * n)
    if Bs0[0] != 0 or Bs0[2] != 0 or Bs0[1] == 0 or Bs1[0] != 0 or Bs1[2] != 0:
        kt34_ok = False
    if n <= 3:
        val_ev = frac_mp(Bs0[1]) * mp.catalan + frac_mp(Dr0)
        hv = 2 * K_hyp(3, 3 * n, 4 * n, 10 * n + 1) - K_hyp(3, 3 * n, 4 * n, 10 * n)
        max_kt34_err = max(max_kt34_err, abs(val_ev - hv))
    D0 = math.lcm(Bs0[1].denominator, Dr0.denominator)
    if math.gcd(abs(int(Bs0[1] * D0)), abs(int(Dr0 * D0))) != 1:
        kt34_ok = False
    rows = [(Bs0[1], Dr0), (Bs1[1], Dr1)]
    D_all = 1
    for r in rows:
        for x in r:
            D_all = math.lcm(D_all, x.denominator)
    K = v2_int(D_all)
    M_int = [[int(x * D_all) for x in r] for r in rows]
    det_nz = (sp.Matrix(M_int).det() != 0)
    _, v2_S, idx_exp = lattice_2adic_kernel(M_int, K)
    if (not det_nz) or v2_S != [0, K] or idx_exp != K:
        kt34_ok = False

# Big-prime sharpness check at n = 8 (p in (32, 81]: 0 viols, 0 drops!)
Bs8, Dr8 = eval_Ktilde(3, 24, 32)
D8 = math.lcm(Bs8[1].denominator, Dr8.denominator)
big_sharp_ok = all(vp_int(D8, p) == (81 // p) for p in range(33, 82) if is_prime(p))

al_34 = saddle_rho(3, 0.75)
b_odd_34 = 3.0 + int_floor_lcm_rho(0.75) - float(w34)
b2_34 = 2.0 * 2.5 * math.log(2)
th_34_bare = al_34 / (b_odd_34 + b2_34)
th_34_snf = al_34 / (b_odd_34 + 0.5 * b2_34)
th_34_sub = (al_34 - 0.5 * b2_34) / b_odd_34

check("2.1_parity_flipped_Ktilde3_34_pureG_record_and_2x2_SNF",
      kt34_ok and big_sharp_ok and max_kt34_err < mp.mpf("1e-115") and abs(th_34_bare - 0.474967) < 1e-5 and abs(th_34_snf - 0.608771) < 1e-5,
      f"n=1..6 ALL pure {{1,G}}, prim gcd=1, SNF=[0,K], 120dps err={mp.nstr(max_kt34_err,2)}, n=8 big-prime sharp; raw bare={th_34_bare:.6f}, SNF={th_34_snf:.6f} (sub={th_34_sub:.6f})")

# Check 2.2: Normalization-Inflation Illusion Theorem & True Invariant Theta_can Audit
def k3_palindromic_al_gA(a, b):
    c = 2 * a + b
    roots = mp.polyroots([a, -(a + b), 0, -(a + b), a])
    vals = [float(mp.re(3 * (a * mp.log(abs(rt)) + b * mp.log(abs(1 - rt))) - c * mp.log(abs(1 + rt ** 3)))) for rt in roots]
    return -min(vals), max(vals)


def s5_al_gA(v):
    v0, v1, v2, v3, v4 = v
    h = v2 + v3
    I = v0 + v1
    j = v3 + v4
    K = v0 + v2
    L = v1 + v4
    m = v0 + v3
    A_q = L
    B_q = I * K + h * j + I * j - m * (h + K)
    C_q = -m * h * K
    sdisc = math.sqrt(B_q * B_q - 4 * A_q * C_q)
    t1 = (-B_q + sdisc) / (2 * A_q)
    t2 = (-B_q - sdisc) / (2 * A_q)
    res = []
    for t in (t1, t2):
        x = (h + t) / (h + I + t)
        y = (K + t) / (K + j + t)
        res.append(h * math.log(abs(x)) + I * math.log(abs(1 - x)) + K * math.log(abs(y)) + j * math.log(abs(1 - y)) - m * math.log(abs(1 - x * y)))
    return -res[0], res[1]


al_k34_full, gA_k34_full = k3_palindromic_al_gA(3, 4)
al_s5_dual, gA_s5_dual = s5_al_gA((1, 1, 1, 3, 2))
whip_inv_err = abs((al_k34_full + gA_k34_full) - (al_s5_dual + gA_s5_dual))

al_k11, gA_k11 = k3_palindromic_al_gA(1, 1)
th_can_k11_snf = (gA_k11 + al_k11) / (gA_k11 + (5.5 - float(w11)) + 3 * math.log(2))
th_can_k34_snf = (gA_k34_full + al_k34_full) / (gA_k34_full + 4 * b_odd_34 + 10 * math.log(2))

# Paper 16 / Tensor-Price S_5 + SNF optimum v = (3, 4, 5, 9, 6)
al_s5_opt, gA_s5_opt = s5_al_gA((3, 4, 5, 9, 6))
beta_s5_opt_snf = 30.431725 + 25.0 * math.log(2)
th_can_s5_opt_snf = (gA_s5_opt + al_s5_opt) / (gA_s5_opt + beta_s5_opt_snf)

check("2.2_normalization_invariance_illusion_and_Theta_can_audit",
      gA_k11 < 0 and gA_k34_full < 0 and whip_inv_err < 1e-12 and th_can_s5_opt_snf > th_can_k34_snf > th_can_k11_snf,
      f"Whipple inv err={whip_inv_err:.2e}; gA(Ktilde_34)={gA_k34_full:.4f}<0; TRUE INV Theta_can: S5+SNF(3,4,5,9,6)={th_can_s5_opt_snf:.5f} > Ktilde3(3,4)+SNF={th_can_k34_snf:.5f} > K3(1,1,3)+SNF={th_can_k11_snf:.5f}")

# Check 2.3: Modified 3-Fold Kernel [NULL] Obstructions & Unbroken Integer-Zero Conservation
hv_minus = (mp.mpf(1) / 8) * (mp.beta(mp.mpf("1.5"), 2) ** 3) * mp.hyper([4, mp.mpf("1.5"), mp.mpf("1.5"), mp.mpf("1.5")], [mp.mpf("3.5")] * 3, 1)
minus_exact_err = abs(hv_minus - (26 - 21 * mp.zeta(3)) / 192)
# Verify (1+xy) factor breaks pure-G by injecting pi and pi^3:
Bs_xy, _ = eval_Kk_half_asym(3, [2, 2, 1], [1, 1, 1], 3)
xy_breaks_pureG = (Bs_xy[0] != 0 and Bs_xy[2] != 0)
# Verify truncated-zero d0=1 destroys p=bn phase transition at k=5, n=7 (exploding odd den):
Bs_k5_d0, Dr_k5_d0 = eval_Kk_half_sym(5, 7, 7, 21)
D_d0 = math.lcm(Dr_k5_d0.denominator, *(x.denominator for x in Bs_k5_d0))
odd_d0 = D_d0 >> v2_int(D_d0)
# Compare against d0=1 truncated (r+8)_7 / ((r+7.5)_8)^5
pref_t = Fraction(math.factorial(7) ** 5, 32 * math.factorial(7))
B_t = [Fraction(0)] * 6
D_t = Fraction(0)
alt_t = [[Fraction(0)] for _ in range(6)]
for u in range(15):
    for m in range(1, 6):
        alt_t[m].append(alt_t[m][-1] + Fraction((-1) ** u, (2 * u + 1) ** m))
for s in range(7, 15):
    t0 = Fraction(-2 * s - 1, 2)
    g0 = pref_t
    ps = [Fraction(0)] * 5
    for u in range(8, 15):
        fv = t0 + u
        g0 *= fv
        inv = Fraction(1) / fv
        pw = inv
        for r in range(1, 5):
            ps[r] += pw
            pw *= inv
    for sp_i in range(7, 15):
        if sp_i != s:
            fv = Fraction(sp_i - s)
            g0 /= (fv ** 5)
            inv = Fraction(1) / fv
            pw = inv
            for r in range(1, 5):
                ps[r] -= 5 * pw
                pw *= inv
    e = [Fraction(0)] * 5
    e[0] = Fraction(1)
    for j in range(1, 5):
        e[j] = sum(((-1) ** (r - 1)) * ps[r] * e[j - r] for r in range(1, j + 1)) / j
    for m in range(1, 6):
        coeff = ((-1) ** s) * (2 ** m) * g0 * e[5 - m]
        B_t[m] += coeff
        D_t -= coeff * alt_t[m][s]
D_tr = math.lcm(D_t.denominator, *(x.denominator for x in B_t[1:]))
odd_tr = D_tr >> v2_int(D_tr)
trunc_explodes = (math.log(odd_tr) / math.log(odd_d0) > 2.5)

check("2.3_modified_3fold_kernels_and_unbroken_zero_nulls",
      minus_exact_err < mp.mpf("1e-115") and xy_breaks_pureG and trunc_explodes,
      f"(1-xyz)^-4 == (26-21*zeta(3))/192 (err={mp.nstr(minus_exact_err,2)}, ZERO G); (1+xy) injects pi,pi^3; d0=1 explodes ln(odd) by {math.log(odd_tr)/math.log(odd_d0):.2f}x!")

# ==============================================================================
# PART 3: FRONT 3 - UNCONDITIONAL 2-ADIC EULER-MAHLER CO-RANK-1 SNF & CROSSINGS
# ==============================================================================
print("\n" + "=" * 78)
print("PART 3: FRONT 3 - 2-ADIC EULER-MAHLER SNF THEOREM & k=14, k=13 CROSSINGS")
print("=" * 78)

# Check 3.1: Unconditional 2-Adic Euler-Mahler Co-Rank-1 SNF Theorem
# Verify direct Euler-Mahler beta_2(2), beta_2(4) match K_{3,half} and K_{5,half} bit-for-bit to 48 bits!
b2_mah = beta_2adic_mahler(2, J=60, bits=48)
b4_mah = beta_2adic_mahler(4, J=60, bits=48)

Bs_k3_11, Dr_k3_11 = eval_Kk_half_sym(3, 11, 11, 33)
q_k3 = -Dr_k3_11 / Bs_k3_11[1]
q_k3_16 = q_k3 * 16
b2_k3 = (q_k3_16.numerator * pow(q_k3_16.denominator, -1, 1 << 48)) % (1 << 48)

r0_k5 = eval_Kk_half_sym(5, 9, 9, 27)
r1_k5 = eval_Kk_half_sym(5, 10, 9, 29)
A5 = sp.Matrix([[sp.Rational(r0_k5[0][1].numerator, r0_k5[0][1].denominator), sp.Rational(r0_k5[0][3].numerator, r0_k5[0][3].denominator)],
                [sp.Rational(r1_k5[0][1].numerator, r1_k5[0][1].denominator), sp.Rational(r1_k5[0][3].numerator, r1_k5[0][3].denominator)]])
rhs5 = sp.Matrix([-sp.Rational(r0_k5[1].numerator, r0_k5[1].denominator), -sp.Rational(r1_k5[1].numerator, r1_k5[1].denominator)])
sol5 = A5.LUsolve(rhs5)
q2_5 = Fraction(int(sol5[0].p), int(sol5[0].q))
q4_5 = Fraction(int(sol5[1].p), int(sol5[1].q))
b2_k5 = ((q2_5 * 16).numerator * pow((q2_5 * 16).denominator, -1, 1 << 48)) % (1 << 48)
b4_k5 = ((q4_5 * 16).numerator * pow((q4_5 * 16).denominator, -1, 1 << 48)) % (1 << 48)
bits_k3_k5 = v2_frac(q2_5 - q_k3)

# Verify exact co-rank-1 SNF (v2_S[-1] == K, idx <= (d-1)*K) across k = 5, 7, 9!
corank1_ok = True
snf_summary = []
for k, n_val in [(5, 9), (7, 9), (9, 7)]:
    d = k // 2 + 1
    rows = []
    for j in range(d):
        Bs, Dr = eval_Kk_half_sym(k, n_val + j, n_val, 3 * n_val + 2 * j)
        rows.append([Bs[m - 1] for m in range(2, k + 1, 2)] + [Dr])
    D_all = 1
    for r in rows:
        for x in r:
            D_all = math.lcm(D_all, x.denominator)
    K = v2_int(D_all)
    M_int = [[int(x * D_all) for x in r] for r in rows]
    det_nz = (sp.Matrix(M_int).det() != 0)
    _, v2_S, idx_exp = lattice_2adic_kernel(M_int, K)
    if (not det_nz) or v2_S[-1] != K or idx_exp > (d - 1) * K:
        corank1_ok = False
    snf_summary.append(f"k={k}:v2_S={v2_S}")

check("3.1_unconditional_2adic_euler_mahler_and_corank1_SNF",
      b2_mah == b2_k3 == b2_k5 and b4_mah == b4_k5 and bits_k3_k5 >= 80 and corank1_ok,
      f"48-bit EXACT match Euler-Mahler == K3 == K5 (16*b2={hex(b2_mah)}, 16*b4={hex(b4_mah)}, k3-k5 agree to {bits_k3_k5} bits); " + "; ".join(snf_summary))

# Check 3.2: Unconditional Zero-SNF Crossing at k = 14 (7 Even Betas, Positive Integral!)
al_14 = saddle_rho(14, 1.5)
b_odd_14 = 14.0 + int_floor_lcm_rho(1.5) - float(w32)
b2_14 = 8.0 * math.log(2)
th_14_bare = al_14 / (b_odd_14 + b2_14)

k14_ok = True
k14_vals = []
for n in [1, 2, 3]:
    Bs, Dr = eval_Kk_half_sym(14, 3 * n, 2 * n, 8 * n)
    if any(Bs[m - 1] != 0 for m in range(1, 15, 2)):
        k14_ok = False
    D = math.lcm(Dr.denominator, *(x.denominator for x in Bs))
    val_L = sum(frac_mp(Bs[m - 1]) * betas_mp[m - 1] for m in range(2, 15, 2)) + frac_mp(Dr)
    if n == 1:
        hv14 = K_hyp(14, 3, 2, 8)
        err14 = abs(val_L - hv14)
        if err14 > mp.mpf("1e-115"):
            k14_ok = False
    k14_vals.append(float(abs(D * val_L)))
    if val_L <= 0:
        k14_ok = False

check("3.2_k14_zero_SNF_unconditional_crossing",
      k14_ok and th_14_bare > 1.0013 and k14_vals[-1] < 1e-20,
      f"K_{{14,half}}(3n,2n,8n) > 0: ALL 7 odd betas==0, 120dps err={mp.nstr(err14,2)}, BARE Theta={th_14_bare:.6f}>1 (ZERO SNF!); |D*L|={k14_vals[0]:.2e} -> {k14_vals[1]:.2e} -> {k14_vals[2]:.2e}")

# Check 3.3: k = 13 6-Even-Beta Crossing (Theta_cost = 1.006570 > 1, sub = 1.008409 > 1) & Exact 7x7 SNF+LLL
al_13 = saddle_rho(13, 1.5)
b_odd_13 = 13.0 + int_floor_lcm_rho(1.5) - float(w32)
b2_13_snf = (6.0 / 7.0) * 8.0 * math.log(2)
th_13_cost = al_13 / (b_odd_13 + b2_13_snf)
th_13_sub = (al_13 - b2_13_snf) / b_odd_13

# Also odd-b K_{13,half}(5n, 3n, 13n) without parity flip
al_13_53 = saddle_rho(13, 5.0 / 3.0)
b_odd_13_53 = 13.0 + int_floor_lcm_rho(5.0 / 3.0) - float(w53)
b2_13_53_snf = (6.0 / 7.0) * (26.0 / 3.0) * math.log(2)
th_13_53_cost = al_13_53 / (b_odd_13_53 + b2_13_53_snf)
th_13_53_sub = (al_13_53 - b2_13_53_snf) / b_odd_13_53

k13_ok = True
k13_forms = []
max_k13_err = mp.mpf(0)
for n in [1, 2, 3, 4]:
    d = 7
    rows = []
    for j in range(d):
        Bs, Dr = eval_Ktilde(13, 3 * n + j, 2 * n)
        if any(Bs[m - 1] != 0 for m in range(1, 14, 2)):
            k13_ok = False
        if j == 0 and n <= 2:
            val_ev = sum(frac_mp(Bs[m - 1]) * betas_mp[m - 1] for m in range(2, 14, 2)) + frac_mp(Dr)
            hv = 2 * K_hyp(13, 3 * n, 2 * n, 8 * n + 1) - K_hyp(13, 3 * n, 2 * n, 8 * n)
            max_k13_err = max(max_k13_err, abs(val_ev - hv))
        rows.append([Bs[m - 1] for m in range(2, 14, 2)] + [Dr])
    D_all = 1
    for r in rows:
        for x in r:
            D_all = math.lcm(D_all, x.denominator)
    K = v2_int(D_all)
    M_int = [[int(x * D_all) for x in r] for r in rows]
    det_nz = (sp.Matrix(M_int).det() != 0)
    B_lat, v2_S, idx_exp = lattice_2adic_kernel(M_int, K)
    L7 = lll_exact(B_lat)
    w = L7[0]
    res = [sum(w[i] * rows[i][col] for i in range(d)) for col in range(d)]
    D_res = 1
    for x in res:
        D_res = math.lcm(D_res, x.denominator)
    v2_res = v2_int(D_res)
    val_L = sum(frac_mp(res[r]) * betas_mp[2 * r + 1] for r in range(6)) + frac_mp(res[6])
    val_int = float(abs(D_res * val_L))
    if (not det_nz) or v2_S[-1] != K or idx_exp > 6 * K or v2_res != 0 or val_int == 0.0:
        k13_ok = False
    k13_forms.append(val_int)

strict_decay_13 = all(k13_forms[i + 1] < k13_forms[i] for i in range(len(k13_forms) - 1))

check("3.3_k13_6tuple_crossing_and_exact_7x7_SNF_LLL",
      k13_ok and strict_decay_13 and max_k13_err < mp.mpf("1e-115") and th_13_cost > 1.0065 and th_13_sub > 1.0084 and th_13_53_cost > 1.0035,
      f"Ktilde_13(3n,2n): cost={th_13_cost:.6f}>1, sub={th_13_sub:.6f}>1 (odd-b (5,3,13): {th_13_53_cost:.6f}>1); 120dps err={mp.nstr(max_k13_err,2)}; n=1..4 ALL det!=0, v2_res==0, |D*L|={k13_forms[0]:.2e}->{k13_forms[1]:.2e}->{k13_forms[2]:.2e}->{k13_forms[3]:.2e}")

# ==============================================================================
# PART 4: FRONT 4 - COMPLETE k = 3..15 LANDSCAPE SCORECARD & STRUCTURAL WALL
# ==============================================================================
print("\n" + "=" * 78)
print("PART 4: FRONT 4 - COMPLETE k = 3..15 LANDSCAPE SCORECARD & WALL AUDIT")
print("=" * 78)

# Compute exact landscape for k = 3, 5, 7, 9, 11, 12, 13, 14, 15 at canonical representatives
reps = [
    (3, 3, 4), (5, 9, 10), (7, 5, 4), (9, 11, 8),
    (11, 3, 2), (12, 3, 2), (13, 3, 2), (14, 3, 2), (15, 3, 2),
]
sc_table = {}
for k, a, b in reps:
    d = k // 2 + 1
    rho = a / b
    al = saddle_rho(k, rho)
    w_sc = float(exact_omega_SC(a, b)[0])
    b_odd0 = k + int_floor_lcm_rho(rho)
    b_odd = b_odd0 - w_sc
    b2 = 2.0 * (2 * rho + 1) * math.log(2)
    b2_snf = b2 * (d - 1.0) / d
    sc_table[k] = (al / (b_odd0 + b2), al / (b_odd + b2), al / (b_odd + b2_snf), (al - b2_snf) / b_odd, al / b_odd)
    print(f"  k={k:2d} ({d-1} betas) ({a:2d},{b:2d}): bare0={sc_table[k][0]:.5f} | bare+SC={sc_table[k][1]:.5f} | SNF+SC={sc_table[k][2]:.5f} | sub={sc_table[k][3]:.5f} | no2+SC={sc_table[k][4]:.5f}")

wall_ok = (
    sc_table[3][2] < 1.0
    and sc_table[5][2] < 1.0
    and sc_table[7][2] < 1.0 and sc_table[7][4] > 1.0  # no2 > 1 at k=7, full SNF < 1!
    and sc_table[9][2] < 1.0
    and sc_table[11][2] < 1.0  # 5 even betas remains [OPEN]
    and sc_table[12][2] < 1.0
    and sc_table[13][2] > 1.0 and sc_table[13][3] > 1.0  # 6 even betas CROSSES!
    and sc_table[14][1] > 1.0  # 7 even betas crosses BARE (zero SNF)!
    and sc_table[15][0] > 1.0  # 7 even betas crosses BARE even without SC!
)

check("4.1_complete_kfold_scorecard_and_structural_barriers",
      wall_ok,
      f"k=3..11 strictly <1 (k=11 5-beta wall={sc_table[11][2]:.5f}); k=13 6-beta SNF={sc_table[13][2]:.5f}>1; k=14 bare+SC={sc_table[14][1]:.5f}>1; k=15 bare0={sc_table[15][0]:.5f}>1")

elapsed = time.time() - t0_start
passed = sum(1 for _, c, _ in CHECKS if c)
failed = len(CHECKS) - passed
print("\n" + "=" * 78)
print(f"SUMMARY: {passed}/{len(CHECKS)} CHECKS PASSED, {failed} FAILED in {elapsed:.2f}s")
print("=" * 78)
sys.exit(0 if failed == 0 else 1)
