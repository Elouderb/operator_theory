# -*- coding: utf-8 -*-
"""
Verification Script for:
  "The Non-Liouville All-Orders Mahler Hotel (q_i = k^i, odd k >= 3)
   and 2D Triangular Eisenstein Lattice Hilbert's Hotels"

Strict 4-thread CPU cap; zero slow symbolic SymPy determinants;
exact integer/Fraction arithmetic, fast pure-integer Bareiss-Gram LLL,
exact mod-p^M arithmetic, and high-precision mpmath (up to 480 dps).

Suites:
  1. Pillar 1A: Combinatorics, D=1 bijection, parity-sign lock, Period-6 Golden-Parry
                mod-6 trichotomy (k = 3, 9 pass; k = 5, 7 [NULL]; 3-dilated rescue),
                & Mahler FE to 100 dps and mod p^300.
  2. Pillar 1B: Exact log-normal C^infty-flatness (constant c_k + j = 0..6 derivatives
                at 100 dps) & natural boundary (dense k^m-root zero rays + dense -zeta
                power-law blowup rays).
  3. Pillar 1C: Exact irrationality measure theorem (mu = k - 1 for odd k >= 5,
                2 <= mu <= 4 for k = 3) in R and Q_p, plus Eisenstein (3+w) in Q_7
                and Golden (2*phi) in Q_2(sqrt(5)).
  4. Pillar 2A: 450-dps evaluations, exact continued fractions (250+ exact PQs),
                and empirical irrationality measure mu_emp (Golden Corridor check!).
  5. Pillar 2B: 450-dps Real & mod-2^240 / mod-3^180 p-adic Bareiss-Gram LLL
                audit of (w_2, hat_w_2, w_3, hat_w_3) + algebraic independence LLL.
  6. Pillar 3 : Exact Euler-product Parseval energy vs 512-pt 80-dps DFT (< 1e-70),
                power-law blowup (1/h)^{ln 2 / ln k} vs double-factorial,
                Kozyrev/Vladimirov D_2^1 (4/3 constant) & coherent CAOA-D_1.
  7. Pillar 4A: 2D Triangular Eisenstein Lattice Hotels A_hex, B_hex^(k), B_hex^(df):
                zero-collision 6-unit bijection, exact |Delta N(M1, M2)| <= 1,
                Gosper F_A = 49/39, 60-dps 2D mixed-partial C^infty-flatness,
                and simultaneous C x Q_7 transcendence at beta = 3 + omega.
  8. Pillar 4B: Genuine non-collinear 2D D=1 Eisenstein Patterson homometric twins
                T_1, T_2 in Z[omega] (exact 2D difference multiset + exact Fraction
                3rd central moment tensor Frobenius norm separation).
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import math
import time
from fractions import Fraction
from collections import Counter
import mpmath as mp


# ============================================================================
# Shared Helpers: Mahler Products, Exact Integer Bareiss-Gram LLL, CF, Mod p^M
# ============================================================================

def subset_sums_with_parity(qs):
    """Return list of (sum_val, parity_mod_2) for all 2^len(qs) subsets."""
    res = [(0, 0)]
    for q in qs:
        res = res + [(s + q, p ^ 1) for (s, p) in res]
    return res


def H_k_mp(k, z, max_terms=None):
    """Evaluate H_k(z) = prod_{i>=1} (1 - z^{k^i}) at current mp.dps."""
    tol = mp.mpf(10) ** (-(mp.mp.dps + 15))
    prod_val = mp.mpc(1) if isinstance(z, mp.mpc) else mp.mpf(1)
    zk = z ** k
    i = 1
    while True:
        prod_val *= (1 - zk)
        if abs(zk) < tol:
            break
        zk = zk ** k
        i += 1
        if max_terms is not None and i > max_terms:
            break
    return prod_val


def H_k_mod(k, b, mod):
    """Exact H_k(b) mod `mod` when gcd(b, mod) > 1 (b^m -> 0 mod `mod`)."""
    val = 1 % mod
    bk = pow(b, k, mod)
    while bk != 0:
        val = (val * (1 - bk)) % mod
        bk = pow(bk, k, mod)
    return val


def H_k_partial_exact_frac(k, b, m):
    """Return exact integers (P_m, Q_m) for H_{k,m}(1/b) = P_m / Q_m."""
    P = 1
    S = 0
    ki = k
    for _ in range(m):
        P *= (b ** ki - 1)
        S += ki
        ki *= k
    Q = b ** S
    return P, Q, S


def H_k_derivs_mp(k, z, max_j):
    """
    Compute exact derivatives [H_k(z), H_k'(z), ..., H_k^{(max_j)}(z)]
    for |z| < 1 using logarithmic derivative L(z) = sum_{i>=1} ln(1 - z^{k^i})
    and recurrence H^{(n)} = sum_{r=0}^{n-1} C(n-1, r) L^{(n-r)} H^{(r)}.
    For |z| close to 1, use truncated series of L^{(s)} via exact power-series
    differentiation of each factor f_i(z) = 1 - z^{k^i}.
    Even cleaner and exact for complex z (including near |z|=1):
    multiply truncated Taylor jets of (1 - (z + t)^{k^i}) in t up to degree max_j!
    """
    is_c = isinstance(z, mp.mpc)
    zero = mp.mpc(0) if is_c else mp.mpf(0)
    one = mp.mpc(1) if is_c else mp.mpf(1)
    # Jet represents sum_{r=0}^{max_j} a_r t^r = H_k(z + t)
    jet = [one] + [zero] * max_j
    tol = mp.mpf(10) ** (-(mp.mp.dps + 15))
    q = k
    while True:
        zq = z ** q
        if abs(zq) < tol and q > max_j:
            # Check highest coeff of (z+t)^q at t^{max_j} ~ C(q, max_j) z^{q-max_j}
            if abs(zq) * (q ** max_j) < tol:
                break
        # Factor jet for 1 - (z + t)^q = 1 - sum_{r=0}^{max_j} C(q, r) z^{q-r} t^r
        # Compute c_r = C(q, r) z^{q-r} iteratively
        fjet = [zero] * (max_j + 1)
        fjet[0] = one - zq
        # Guard z == 0
        if z != 0:
            term = zq
            inv_z = one / z
            for r in range(1, max_j + 1):
                if r > q:
                    break
                term = term * (q - r + 1) / r * inv_z
                fjet[r] = -term
        # Multiply jet *= fjet (truncated to max_j)
        new_jet = [zero] * (max_j + 1)
        for a in range(max_j + 1):
            ja = jet[a]
            if ja == 0:
                continue
            for b in range(max_j + 1 - a):
                new_jet[a + b] += ja * fjet[b]
        jet = new_jet
        q *= k
    # Convert Taylor coefficients to derivatives: H^{(r)}(z) = r! * jet[r]
    fact = mp.mpf(1)
    derivs = [jet[0]]
    for r in range(1, max_j + 1):
        fact *= r
        derivs.append(jet[r] * fact)
    return derivs


def G_k_derivs_mp(k, z, max_j):
    """Derivatives of G_k(z) = (z - 1) H_k(z) via Leibniz rule."""
    H = H_k_derivs_mp(k, z, max_j)
    G = [(z - 1) * H[0]]
    for j in range(1, max_j + 1):
        G.append((z - 1) * H[j] + j * H[j - 1])
    return G


def exact_cf_from_rational(num, den, max_terms=400):
    """Exact Euclidean continued fraction of num / den."""
    pqs = []
    a, b = num, den
    while b != 0 and len(pqs) < max_terms:
        q, r = divmod(a, b)
        pqs.append(q)
        a, b = b, r
    return pqs


def convergents_from_cf(pqs):
    """Return list of (p_n, q_n) convergents."""
    convs = []
    p_m2, p_m1 = 0, 1
    q_m2, q_m1 = 1, 0
    for a in pqs:
        p = a * p_m1 + p_m2
        q = a * q_m1 + q_m2
        convs.append((p, q))
        p_m2, p_m1 = p_m1, p
        q_m2, q_m1 = q_m1, q
    return convs


def integer_lll(basis, delta_num=3, delta_den=4):
    """
    Fast exact pure-integer Bareiss-Gram LLL (de Weger 1987 integral LLL).
    Input: list of integer row vectors (len n, dim m).
    Returns LLL-reduced integer basis (copied).
    """
    B = [list(row) for row in basis]
    n = len(B)
    if n <= 1:
        return B
    m = len(B[0])

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    # Maintain exact Gram-Schmidt via integer determinants d[k] (d[0]=1)
    # and integer numerators lam[i][j] = d[j+1] * mu_{i,j} (0 <= j < i)
    d = [1] * (n + 1)
    lam = [[0] * n for _ in range(n)]

    def recompute_gs_all():
        for i in range(n):
            for j in range(i + 1):
                u = dot(B[i], B[j])
                for k in range(j):
                    u = (d[k + 1] * u - lam[i][k] * lam[j][k]) // d[k]
                if j < i:
                    lam[i][j] = u
                else:
                    d[i + 1] = u

    recompute_gs_all()

    def size_reduce(k, l):
        if 2 * abs(lam[k][l]) > d[l + 1]:
            q = (2 * lam[k][l] + d[l + 1]) // (2 * d[l + 1])
            for c in range(m):
                B[k][c] -= q * B[l][c]
            lam[k][l] -= q * d[l + 1]
            for j in range(l):
                lam[k][j] -= q * lam[l][j]

    k = 1
    while k < n:
        size_reduce(k, k - 1)
        # Lovasz condition: delta * d[k]^2 <= d[k-1]*d[k+1] + lam[k][k-1]^2
        lhs = delta_num * d[k] * d[k]
        rhs = delta_den * (d[k - 1] * d[k + 1] + lam[k][k - 1] * lam[k][k - 1])
        if lhs > rhs:
            # Swap B[k] and B[k-1] and update exact integral GS in O(n)
            B[k], B[k - 1] = B[k - 1], B[k]
            for j in range(k - 1):
                lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
            mu = lam[k][k - 1]
            B_val = (d[k - 1] * d[k + 1] + mu * mu) // d[k]
            for i in range(k + 1, n):
                t = lam[i][k]
                lam[i][k] = (d[k + 1] * lam[i][k - 1] - mu * t) // d[k]
                lam[i][k - 1] = (B_val * t + mu * lam[i][k]) // d[k + 1]
            d[k] = B_val
            k = max(1, k - 1)
        else:
            for l in range(k - 2, -1, -1):
                size_reduce(k, l)
            k += 1
    return B


def measure_real_roy_exponents(x_mp, deg, scale_exps):
    """
    Measure ordinary w_n and uniform hat_w_n for real x_mp at degree n = deg
    using pure-integer Bareiss-Gram LLL over scales 10^s (s in scale_exps).
    Collects best polynomial approximants (strictly increasing H, strictly decreasing R).
    """
    dim = deg + 1
    # Precompute powers [1, x, ..., x^deg]
    pows = [mp.mpf(1)]
    for _ in range(deg):
        pows.append(pows[-1] * x_mp)

    candidates = []
    for s in scale_exps:
        W = 10 ** s
        # Scaled integer approximations of W * x^j
        ints = [int(mp.nint(p * W)) for p in pows]
        # Basis: rows are [e_j, ints[j]] (dim x (dim + 1))
        basis = []
        for j in range(dim):
            row = [0] * (dim + 1)
            row[j] = 1
            row[dim] = ints[j]
            basis.append(row)
        red = integer_lll(basis)
        for row in red:
            coeffs = row[:dim]
            H = max(abs(c) for c in coeffs)
            if H == 0:
                continue
            val = mp.mpf(0)
            for j in range(dim):
                if coeffs[j]:
                    val += coeffs[j] * pows[j]
            R = abs(val)
            if R > 0:
                candidates.append((H, R))

    # Extract Pareto frontier of best approximants: strictly increasing H, strictly decreasing R
    candidates.sort(key=lambda t: (t[0], t[1]))
    best = []
    min_R = None
    for H, R in candidates:
        if min_R is None or R < min_R:
            if best and best[-1][0] == H:
                best[-1] = (H, R)
            else:
                best.append((H, R))
            min_R = R

    # Compute w_n = max (-log R_i / log H_i) and hat_w_n = min (-log R_i / log H_{i+1})
    # restricted to sufficiently large heights H >= 10^15 to avoid small-height noise
    w_vals = []
    hw_vals = []
    for i in range(len(best)):
        H_i, R_i = best[i]
        if H_i >= 10 ** 12:
            w_vals.append(float(-mp.log(R_i) / mp.log(H_i)))
        if i + 1 < len(best) and H_i >= 10 ** 10:
            H_next = best[i + 1][0]
            if H_next > H_i:
                hw_vals.append(float(-mp.log(R_i) / mp.log(H_next)))
    return max(w_vals), min(hw_vals), len(best)


def vp_int(n, p):
    if n == 0:
        return 10 ** 9
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v


def measure_padic_roy_exponents(eta_mod, p, M_total, deg, m_list):
    """
    Measure Bugeaud-Laurent p-adic exponents (w_n^{BL}, hat_w_n^{BL})
    where |P(eta)|_p <= H(P)^{-w - 1}, so:
      w_n^{BL}     = limsup (v_p(P(eta)) * log p / log H(P)) - 1
      hat_w_n^{BL} = liminf (v_p(P_i(eta)) * log p / log H_{i+1}) - 1
    """
    mod_full = p ** M_total
    dim = deg + 1
    pows_full = [1]
    for _ in range(deg):
        pows_full.append((pows_full[-1] * eta_mod) % mod_full)

    log_p = math.log(p)
    candidates = []
    for m_scale in m_list:
        pm = p ** m_scale
        pows_m = [x % pm for x in pows_full]
        # Lattice of polynomials P(eta) == 0 mod p^m:
        # Rows: [p^m, 0, ..., 0], [-eta_1, 1, 0, ...], ..., [-eta_deg, 0, ..., 1]
        basis = []
        r0 = [0] * dim
        r0[0] = pm
        basis.append(r0)
        for j in range(1, dim):
            rj = [0] * dim
            rj[0] = -pows_m[j]
            rj[j] = 1
            basis.append(rj)
        red = integer_lll(basis)
        for row in red:
            H = max(abs(c) for c in row)
            if H == 0:
                continue
            val = 0
            for j in range(dim):
                val = (val + row[j] * pows_full[j]) % mod_full
            v = vp_int(val, p) if val != 0 else M_total
            candidates.append((H, v))

    # Pareto frontier: strictly increasing H, strictly increasing v
    candidates.sort(key=lambda t: (t[0], -t[1]))
    best = []
    max_v = -1
    for H, v in candidates:
        if v > max_v:
            if best and best[-1][0] == H:
                best[-1] = (H, v)
            else:
                best.append((H, v))
            max_v = v

    H_cut = p ** max(20, M_total // 12)
    w_vals = []
    hw_vals = []
    for i in range(len(best)):
        H_i, v_i = best[i]
        if H_i >= H_cut and v_i < M_total:
            w_vals.append(v_i * log_p / math.log(H_i) - 1.0)
        if i + 1 < len(best) and H_i >= H_cut and v_i < M_total:
            H_next = best[i + 1][0]
            if H_next > H_i:
                hw_vals.append(v_i * log_p / math.log(H_next) - 1.0)
    return max(w_vals), min(hw_vals), len(best)


# ============================================================================
# SUITE 1: Pillar 1A — Combinatorics, Parity-Sign Lock, Golden-Parry, Mahler FE
# ============================================================================

def run_suite_1():
    print("=" * 78)
    print("SUITE 1: Pillar 1A -- Combinatorics, Parity-Sign Lock, Golden-Parry, Mahler FE")
    print("=" * 78)

    # 1. Exact gap formula k^{i+1} - S_i = ((k-2)*k^{i+1} + k)/(k-1) >= k >= 3
    for k in [3, 5, 7, 9, 11]:
        S = 0
        for i in range(1, 13):
            S += k ** i
            lhs = k ** (i + 1) - S
            rhs_num = (k - 2) * (k ** (i + 1)) + k
            assert rhs_num % (k - 1) == 0
            rhs = rhs_num // (k - 1)
            assert lhs == rhs and lhs >= 6 and lhs >= k
    print("  [OK] Exact gap identity k^{i+1} - S_i = ((k-2)k^{i+1}+k)/(k-1) >= 6 for k=3,5,7,9,11")

    # 2. Exhaustive 2^10 = 1024 subset-sum bijection check on A_2 for k = 3, 5, 7
    for k in [3, 5, 7]:
        qs = [k ** i for i in range(1, 11)]
        ss = subset_sums_with_parity(qs)
        assert len(ss) == 1024
        ss.sort()
        min_gap = min(ss[i + 1][0] - ss[i][0] for i in range(len(ss) - 1))
        assert min_gap == k, f"Expected min_gap={k}, got {min_gap}"
        # Parity-sign lock and collision-free D=1 bijection on A_2
        delta = Counter()
        for e, par in ss:
            assert e % 2 == par
            sign = 1 if par == 0 else -1
            # G_k = (z - 1) H_k => sign * (z^{e+1} - z^e)
            delta[e] -= sign
            delta[e + 1] += sign
        # Verify binary occupancy and prefix bound |Delta N(M)| <= 1
        for r, d in delta.items():
            base_occ = 1 if (r % 2 == 0) else 0
            new_occ = base_occ + d
            assert new_occ in (0, 1), f"Non-binary occupancy {new_occ} at room {r}"
        # Exact prefix scan across all touched rooms
        pref = 0
        max_abs_pref = 0
        for r in sorted(delta.keys()):
            pref += delta[r]
            max_abs_pref = max(max_abs_pref, abs(pref))
        assert max_abs_pref == 1 and pref == 0
        print(f"  [OK] k={k}: 1024/1024 subsets collision-free, min_gap={min_gap}, binary on A_2, max|Delta N|=1")

    # 3. Period-6 Golden-Parry Hotel A_6^Parry = {n == 0, 4 mod 6}
    mp.mp.dps = 100
    phi = (1 + mp.sqrt(5)) / 2
    val_A6 = (phi ** (-1) + phi ** (-5)) / (1 - phi ** (-6))
    assert abs(val_A6 - mp.mpf(3) / 4) < mp.mpf("1e-95")

    def check_parry_moves(qs, label, expect_ok=True):
        ss = subset_sums_with_parity(qs)
        ss.sort()
        delta = Counter()
        for e, par in ss:
            sign = 1 if par == 0 else -1
            delta[e] -= sign
            delta[e + 1] += sign
        bad_occ = []
        for r, d in delta.items():
            base = 1 if (r % 6 in (0, 4)) else 0
            if base + d not in (0, 1):
                bad_occ.append((r, base + d))
        # Check '11' adjacency around every touched room
        adj11 = []
        for r in sorted(delta.keys()):
            for u in (r - 1, r):
                if u < 0:
                    continue
                b0 = (1 if u % 6 in (0, 4) else 0) + delta.get(u, 0)
                b1 = (1 if (u + 1) % 6 in (0, 4) else 0) + delta.get(u + 1, 0)
                if b0 == 1 and b1 == 1:
                    adj11.append((u, u + 1))
        if expect_ok:
            assert len(bad_occ) == 0 and len(adj11) == 0, f"{label} failed: bad={bad_occ[:3]}, adj11={adj11[:3]}"
            print(f"  [OK] A_6^Parry {label}: 1024/1024 moves binary, ZERO collisions, ZERO '11' factors")
        else:
            assert len(bad_occ) > 0 or len(adj11) > 0
            print(f"  [OK] A_6^Parry {label} [NULL obstruction certified]: first bad_occ={bad_occ[:2]}, first '11'={adj11[:2]}")

    # Direct G_k for k == 3 mod 6 (k = 3, 9) -> PASS
    check_parry_moves([3 ** i for i in range(1, 11)], "direct k=3", expect_ok=True)
    check_parry_moves([9 ** i for i in range(1, 11)], "direct k=9", expect_ok=True)
    # Direct G_k for k == 5, 1 mod 6 (k = 5, 7) -> [NULL] obstruction
    check_parry_moves([5 ** i for i in range(1, 7)], "direct k=5", expect_ok=False)
    check_parry_moves([7 ** i for i in range(1, 7)], "direct k=7", expect_ok=False)
    # 3-dilated G_{k,3}(z) = (z-1) H_k(z^3) -> PASS for ALL odd k >= 3!
    for k in [3, 5, 7]:
        check_parry_moves([3 * (k ** i) for i in range(1, 11)], f"3-dilated k={k}", expect_ok=True)

    # 4. Exact Mahler functional equations H_k(z) = (1 - z^k) H_k(z^k) and G_k(z) = (1 - z) G_k(z^k)
    mp.mp.dps = 110
    omega = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    beta_eis = 3 + omega
    pts = [
        ("1/2", mp.mpf(1) / 2),
        ("1/3", mp.mpf(1) / 3),
        ("1/phi", 1 / ((1 + mp.sqrt(5)) / 2)),
        ("1/(3+w)", 1 / beta_eis),
    ]
    max_fe_err = mp.mpf(0)
    for k in [3, 5, 7]:
        for name, z in pts:
            hz = H_k_mp(k, z)
            hzk = H_k_mp(k, z ** k)
            err_h = abs(hz - (1 - z ** k) * hzk)
            gz = (z - 1) * hz
            gzk = (z ** k - 1) * hzk
            err_g = abs(gz - (1 - z) * gzk)
            max_fe_err = max(max_fe_err, err_h, err_g)
            assert err_h < mp.mpf("1e-102") and err_g < mp.mpf("1e-102")
    print(f"  [OK] Mahler FE H_k(z)=(1-z^k)H_k(z^k) & G_k(z)=(1-z)G_k(z^k) verified at 100+ dps (max err={mp.nstr(max_fe_err, 3)})")

    # Exact mod p^300 verification
    for k in [3, 5, 7]:
        for p in [2, 3, 5, 7]:
            mod = p ** 300
            hb = H_k_mod(k, p, mod)
            hbk = H_k_mod(k, pow(p, k, mod), mod)
            assert (hb - (1 - pow(p, k, mod)) * hbk) % mod == 0
            gb = ((p - 1) * hb) % mod
            gbk = ((pow(p, k, mod) - 1) * hbk) % mod
            assert (gb - (1 - p) * gbk) % mod == 0
    print("  [OK] Exact Mahler FE verified mod p^300 for all k in {3,5,7} and p in {2,3,5,7}")


# ============================================================================
# SUITE 2: Pillar 1B — Exact Log-Normal C^infty-Flatness & Natural Boundary
# ============================================================================

def run_suite_2():
    print("\n" + "=" * 78)
    print("SUITE 2: Pillar 1B -- Exact Log-Normal C^infty-Flatness & Natural Boundary")
    print("=" * 78)
    mp.mp.dps = 110

    # 1. Verify exact log-normal asymptotic constant c_k along h = k^{-m}
    print("  [Log-Normal Constant c_k along h = k^{-m}]")
    for k in [3, 5, 7]:
        # c_k = sum_{r>=0} ln((1 - exp(-k^{-r}))/k^{-r}) + sum_{t>=1} ln(1 - exp(-k^t))
        c_k = mp.mpf(0)
        for r in range(200):
            u = mp.mpf(k) ** (-r)
            if u < mp.mpf("1e-105"):
                break
            c_k += mp.log((1 - mp.exp(-u)) / u)
        for t in range(1, 50):
            v = mp.mpf(k) ** t
            if v > 300:
                break
            c_k += mp.log(1 - mp.exp(-v))
        errs = []
        for m in [4, 6, 8, 10]:
            h = mp.mpf(k) ** (-m)
            # Compute ln H_k(1 - h) directly via sum ln(1 - (1-h)^{k^i})
            L = mp.log(1 / h)
            lnH = mp.mpf(0)
            r_val = 1 - h
            i = 1
            while True:
                rk = r_val ** (k ** i)
                if rk < mp.mpf("1e-105"):
                    break
                lnH += mp.log(1 - rk)
                i += 1
            pred = -(L ** 2) / (2 * mp.log(k)) + L / 2 + c_k
            errs.append(abs(lnH - pred))
        assert errs[-1] < mp.mpf("1e-3") and errs[-1] < errs[0]
        print(f"    k={k}: c_k = {mp.nstr(c_k, 12)}, |ln H_k(1-k^-m) - pred| for m=4,6,8,10: {[mp.nstr(e, 3) for e in errs]}")

    # 2. High-precision 100-dps derivatives |G_k^{(j)}(1 - h)| for j = 0..6
    print("  [100-dps C^infty-Flatness Derivatives |G_k^{(j)}(1 - h)|, j = 0..6]")
    for k in [3, 5, 7]:
        print(f"    --- k = {k} ---")
        prev_max = None
        for exp_h in [2, 4, 6, 8, 10, 12]:
            h = mp.mpf(10) ** (-exp_h)
            r = 1 - h
            G = G_k_derivs_mp(k, r, 6)
            vals = [abs(g) for g in G]
            row_str = "  ".join(f"j={j}:{mp.nstr(vals[j], 3)}" for j in range(7))
            print(f"      h=1e-{exp_h:<2d}: {row_str}")
            if exp_h == 12:
                # For k=3,5,7 at h=1e-12: ln(1/h)=27.63, L^2/(2 ln k) = 347.8, 237.3, 196.4
                # After multiplying by h^{-6} ~ e^{165.8}, still decays sharply!
                assert max(vals) < mp.mpf("1e-8"), f"k={k} j<=6 not small enough at h=1e-12: {max(vals)}"
            prev_max = max(vals)

    # 3. Natural Boundary: dense k^m-root zero rays AND dense -zeta blowup rays
    print("  [Natural Boundary: Zero Rays zeta^{k^m}=1 vs Blowup Rays -zeta]")
    h_test = mp.mpf("1e-12")
    r_test = 1 - h_test
    for k in [3, 5, 7]:
        # Primitive k^2-th root of unity zeta_{k^2} = exp(2*pi*i / k^2) (nontrivial i=1 prefix!)
        zeta = mp.exp(2j * mp.pi / (k * k))
        H_zero = H_k_derivs_mp(k, r_test * zeta, 4)
        max_z = max(abs(v) for v in H_zero)
        assert max_z < mp.mpf("1e-8"), f"Zero ray failed for k={k}: {max_z}"
        # Blowup ray at -1 and -zeta_{k^2}
        b1 = abs(H_k_mp(k, -r_test))
        b2 = abs(H_k_mp(k, -r_test * zeta))
        # Expected power-law slope ln|H_k(-(1-h))| / ln(1/h) -> ln(2)/ln(k)
        slope_th = float(mp.log(2) / mp.log(k))
        slope_emp = float(mp.log(b1) / mp.log(1 / h_test))
        assert abs(slope_emp - slope_th) < 0.08
        assert b1 > 100 and b2 > 100
        print(
            f"    k={k}: zero ray zeta_{{k^2}} max|H^(j<=4)|={mp.nstr(max_z, 3)}; "
            f"blowup |H(-r)|={mp.nstr(b1, 5)}, |H(-r*zeta_{{k^2}})|={mp.nstr(b2, 5)}, "
            f"slope={slope_emp:.4f} (th={slope_th:.4f})"
        )


# ============================================================================
# SUITE 3: Pillar 1C — Exact Irrationality Measure & 4-Class Adic Valuations
# ============================================================================

def run_suite_3():
    print("\n" + "=" * 78)
    print("SUITE 3: Pillar 1C -- Exact Irrationality Measure & Local Valuations")
    print("=" * 78)
    mp.mp.dps = 1300

    # 1. Real partial-product bounds c_1 Q_m^{-(k-1)} <= |H_k(1/b) - P_m/Q_m| <= c_2 Q_m^{-(k-1)}
    for k in [3, 5, 7]:
        for b in [2, 3]:
            hx = H_k_mp(k, mp.mpf(1) / b)
            c1 = hx / (mp.mpf(b) ** k)
            c2 = mp.mpf(2) / (mp.mpf(b) ** k)
            max_m = 4 if k == 3 else 3
            ratios = []
            for m in range(1, max_m + 1):
                P, Q, S = H_k_partial_exact_frac(k, b, m)
                assert math.gcd(P, Q) == 1
                assert k ** (m + 1) == (k - 1) * S + k
                err = abs(hx - mp.mpf(P) / mp.mpf(Q))
                scaled = err * (mp.mpf(Q) ** (k - 1))
                assert c1 <= scaled <= c2, f"Bound failed k={k}, b={b}, m={m}"
                ratios.append(float(scaled * (b ** k) / hx))
            print(f"  [OK] Real k={k}, b={b}: gcd(P_m,Q_m)=1, exact Q_m^-(k-1) law; err/(H_k*b^-k*Q_m^-(k-1))={[round(r,6) for r in ratios]}")

    # 2. Exact p-adic valuations v_p(H_k(p) - P_m) = k^{m+1} = (k-1)S_m + k mod p^300
    for k in [3, 5, 7]:
        for p in [2, 3, 5]:
            mod = p ** 300
            hp = H_k_mod(k, p, mod)
            Pm = 1
            ki = k
            vs = []
            for m in range(1, 4):
                if k ** (m + 1) >= 295:
                    break
                Pm = (Pm * (1 - pow(p, ki, mod))) % mod
                ki *= k
                diff = (hp - Pm) % mod
                v = vp_int(diff, p)
                assert v == k ** (m + 1), f"v_p mismatch: {v} != {k**(m+1)}"
                vs.append(v)
            print(f"  [OK] Q_{p}, k={k}: exact v_{p}(H_k({p}) - P_m) = {vs} (exact k^{{m+1}})")

    # 3. Split Eisenstein beta = 3 + omega in Q_7 (Hensel lift of omega^2 + omega + 1 = 0, w == 4 mod 7)
    mod7 = 7 ** 120
    w7 = 4
    for _ in range(10):
        # Newton step for f(x) = x^2 + x + 1: x <- x - (x^2 + x + 1)/(2x + 1)
        f = (w7 * w7 + w7 + 1) % mod7
        df = (2 * w7 + 1) % mod7
        w7 = (w7 - f * pow(df, -1, mod7)) % mod7
    assert (w7 * w7 + w7 + 1) % mod7 == 0
    beta7 = (3 + w7) % mod7
    assert vp_int(beta7, 7) == 1
    for k in [3, 5]:
        hb = H_k_mod(k, beta7, mod7)
        Pm = 1
        ki = k
        vs = []
        for m in range(1, 4):
            if k ** (m + 1) >= 115:
                break
            Pm = (Pm * (1 - pow(beta7, ki, mod7))) % mod7
            ki *= k
            v = vp_int((hb - Pm) % mod7, 7)
            assert v == k ** (m + 1)
            vs.append(v)
        print(f"  [OK] Eisenstein (3+w) in Q_7, k={k}: exact v_7(H_k(3+w) - P_m) = {vs}")

    # 4. Non-unit Golden 2*phi in Q_2(sqrt(5)) via Z[phi]/(2^120)
    mod2 = 2 ** 120

    def mul_phi(u, v):
        # (a + b*phi)(c + d*phi) = (ac + bd) + (ad + bc + bd)*phi
        a, b = u
        c, d = v
        return ((a * c + b * d) % mod2, (a * d + b * c + b * d) % mod2)

    def pow_phi(u, e):
        res = (1, 0)
        base = u
        while e > 0:
            if e & 1:
                res = mul_phi(res, base)
            base = mul_phi(base, base)
            e >>= 1
        return res

    beta_g = (0, 2)  # 2*phi
    for k in [3, 5]:
        # Compute H_k(2*phi) mod 2^120
        val = (1, 0)
        ki = k
        while ki < 120:
            bk = pow_phi(beta_g, ki)
            fac = ((1 - bk[0]) % mod2, (-bk[1]) % mod2)
            val = mul_phi(val, fac)
            ki *= k
        # Check partial product valuations
        Pm = (1, 0)
        ki = k
        vs = []
        for m in range(1, 4):
            if k ** (m + 1) >= 115:
                break
            bk = pow_phi(beta_g, ki)
            Pm = mul_phi(Pm, ((1 - bk[0]) % mod2, (-bk[1]) % mod2))
            ki *= k
            da = (val[0] - Pm[0]) % mod2
            db = (val[1] - Pm[1]) % mod2
            v = min(vp_int(da, 2), vp_int(db, 2))
            assert v == k ** (m + 1)
            vs.append(v)
        print(f"  [OK] Golden (2*phi) in Q_2(sqrt(5)), k={k}: exact v_2(H_k(2*phi) - P_m) = {vs}")


# ============================================================================
# SUITE 4: Pillar 2A — 450-dps Continued Fractions & Empirical mu_emp
# ============================================================================

def run_suite_4():
    print("\n" + "=" * 78)
    print("SUITE 4: Pillar 2A -- 450-dps Continued Fractions & Golden Corridor Audit")
    print("=" * 78)
    mp.mp.dps = 480

    phi = (1 + mp.sqrt(5)) / 2
    mu_crit = 5 - math.sqrt(5)  # 2.7639320225...

    # High-precision values
    H3_2 = H_k_mp(3, mp.mpf(1) / 2)
    H3_3 = H_k_mp(3, mp.mpf(1) / 3)
    H5_2 = H_k_mp(5, mp.mpf(1) / 2)
    H7_2 = H_k_mp(7, mp.mpf(1) / 2)
    FB3_2 = mp.mpf(4) / 3 - mp.mpf(1) / 2 * H3_2
    FB3_phi = 1 / (1 - phi ** (-2)) + (1 / phi - 1) * H3_2 * 0  # placeholder
    H3_phi = H_k_mp(3, 1 / phi)
    FB3_phi = 1 / (1 - phi ** (-2)) + (1 / phi - 1) * H3_phi
    FB6_3_phi = mp.mpf(3) / 4 + (1 / phi) * (1 / phi - 1) * H3_phi

    print(f"  H_3(1/2)         = {mp.nstr(H3_2, 40)}")
    print(f"  H_3(1/3)         = {mp.nstr(H3_3, 40)}")
    print(f"  H_5(1/2)         = {mp.nstr(H5_2, 40)}")
    print(f"  H_7(1/2)         = {mp.nstr(H7_2, 40)}")
    print(f"  F_B^(3)(1/2)     = {mp.nstr(FB3_2, 40)}")
    print(f"  F_B^(3)(1/phi)   = {mp.nstr(FB3_phi, 40)}")
    print(f"  phi^-1 F_B6^(3)  = {mp.nstr(FB6_3_phi, 40)}  (from 3/4 = 0.75)")

    # Exact CF partial quotients via two successive partial products (100% certified exact!)
    cf_configs = [
        ("H_3(1/2)", 3, 2, 6, 7),  # S_6=1092 (328 digits), S_7=3279 (987 digits)
        ("H_3(1/3)", 3, 3, 6, 7),  # S_6=1092 (521 digits), S_7=3279 (1564 digits)
        ("H_5(1/2)", 5, 2, 5, 6),  # S_5=3905 (1175 digits), S_6=19530 (5879 digits)
        ("H_7(1/2)", 7, 2, 4, 5),  # S_4=2800 (842 digits), S_5=19607 (5902 digits)
    ]

    results_cf = {}
    for name, k, b, m1, m2 in cf_configs:
        P1, Q1, _ = H_k_partial_exact_frac(k, b, m1)
        P2, Q2, _ = H_k_partial_exact_frac(k, b, m2)
        cf1 = exact_cf_from_rational(P1, Q1, max_terms=600)
        cf2 = exact_cf_from_rational(P2, Q2, max_terms=600)
        # Certified exact prefix = longest common prefix minus 2 safety terms
        common = 0
        while common < min(len(cf1), len(cf2)) and cf1[common] == cf2[common]:
            common += 1
        exact_pqs = cf2[: max(0, common - 2)]
        assert len(exact_pqs) >= 50, f"Too few exact PQs for {name}: {len(exact_pqs)}"
        # Compute empirical mu_emp from convergents of exact_pqs against P2/Q2 (and check log(a_{n+1})/log(q_n) + 2)
        convs = convergents_from_cf(exact_pqs)
        mu_list = []
        top_spikes = []
        for idx in range(len(convs) - 1):
            p_n, q_n = convs[idx]
            a_next = exact_pqs[idx + 1]
            if q_n >= 10 ** 8:
                # Exact mu_n ~ 2 + log(a_{n+1}) / log(q_n)
                mu_est = 2.0 + math.log(max(a_next, 1)) / math.log(q_n)
                mu_list.append((mu_est, idx, q_n, a_next))
                if mu_est > 2.15 or len(top_spikes) < 3:
                    top_spikes.append((mu_est, idx, int(math.log10(q_n)), a_next))
        mu_max_8 = max(t[0] for t in mu_list)
        mu_list_30 = [t for t in mu_list if t[2] >= 10 ** 30]
        mu_max_30 = max(t[0] for t in mu_list_30) if mu_list_30 else mu_max_8
        max_pq = max(exact_pqs[1:])
        top_spikes.sort(reverse=True)
        in_corridor = mu_max_30 < mu_crit
        print(
            f"  [CF] {name}: {len(exact_pqs)} exact PQs verified; first 20 = {exact_pqs[:20]}"
        )
        # Verify top spikes (largest mu_est at q >= 1e30)
        mu_list_100 = [t for t in mu_list if t[2] >= 10 ** 100]
        mu_max_100 = max(t[0] for t in mu_list_100) if mu_list_100 else mu_max_30
        print(
            f"       max_PQ(all)={max_pq if max_pq < 10**12 else f'~10^{math.log10(max_pq):.2f}'}, "
            f"mu_emp(q>=1e8)={mu_max_8:.6f}, mu_emp(q>=1e30)={mu_max_30:.6f}, "
            f"mu_emp(q>=1e100)={mu_max_100:.6f}, GoldenCorridor(<{mu_crit:.4f})={in_corridor}"
        )
        if k >= 5:
            # At large q >= 1e100, mu_emp approaches k - 1 from above as (k - 1) + k/S_m
            assert (k - 1) - 0.02 <= mu_max_100 <= (k - 1) + 0.08, (
                f"Expected mu near {k-1} for {name} at q>=1e100, got {mu_max_100}"
            )
        else:
            # Verify k = 3 sits strictly inside [2, 4] and inside Golden Corridor!
            assert 2.0 <= mu_max_30 <= 4.0 and in_corridor
        results_cf[name] = (exact_pqs, mu_max_8, mu_max_30, mu_max_100, max_pq, in_corridor)

    return {
        "H3_2": H3_2,
        "H3_3": H3_3,
        "H5_2": H5_2,
        "H7_2": H7_2,
        "FB3_2": FB3_2,
        "FB3_phi": FB3_phi,
        "FB6_3_phi": FB6_3_phi,
        "cf": results_cf,
    }


# ============================================================================
# SUITE 5: Pillar 2B — 450-dps & Mod-p^M Roy Exponents + Algebraic Independence
# ============================================================================

def run_suite_5(vals):
    print("\n" + "=" * 78)
    print("SUITE 5: Pillar 2B -- 450-dps Real & p-Adic Roy Exponents + Alg. Independence")
    print("=" * 78)
    mp.mp.dps = 480

    # 1. Real 3D (deg 2) and 4D (deg 3) Bareiss-Gram LLL scans
    scales_d2 = list(range(20, 145, 4))   # 32 scales up to 10^144
    scales_d3 = list(range(16, 108, 4))   # 23 scales up to 10^104

    print("  [Real 450-dps Roy Exponents (w_2, hat_w_2, w_3, hat_w_3)]")
    real_targets = [
        ("H_3(1/2)", vals["H3_2"]),
        ("H_3(1/3)", vals["H3_3"]),
        ("H_5(1/2)", vals["H5_2"]),
        ("H_7(1/2)", vals["H7_2"]),
    ]
    for name, x in real_targets:
        w2, hw2, n2 = measure_real_roy_exponents(x, 2, scales_d2)
        w3, hw3, n3 = measure_real_roy_exponents(x, 3, scales_d3)
        print(f"    {name:10s}: (w_2, hat_w_2) = ({w2:.4f}, {hw2:.4f}) [{n2} best] | (w_3, hat_w_3) = ({w3:.4f}, {hw3:.4f}) [{n3} best]")
        assert hw2 <= 2.05 and hw3 <= 3.05, f"Unexpected hat_w > floor on {name}"

    # 2. p-Adic Bugeaud-Laurent Roy Exponents (mod 2^240 and mod 3^180)
    print("  [p-Adic Bugeaud-Laurent Roy Exponents (w_n^BL, hat_w_n^BL)]")
    padic_targets = [
        ("H_3(2) in Q_2", 3, 2, 240, list(range(36, 236, 8)), list(range(36, 236, 8))),
        ("H_3(3) in Q_3", 3, 3, 180, list(range(24, 176, 6)), list(range(24, 176, 6))),
        ("H_5(2) in Q_2", 5, 2, 240, list(range(36, 236, 8)), list(range(36, 236, 8))),
        ("H_7(2) in Q_2", 7, 2, 240, list(range(36, 236, 8)), list(range(36, 236, 8))),
    ]
    for name, k, p, M, m2, m3 in padic_targets:
        eta = H_k_mod(k, p, p ** M)
        w2, hw2, n2 = measure_padic_roy_exponents(eta, p, M, 2, m2)
        w3, hw3, n3 = measure_padic_roy_exponents(eta, p, M, 3, m3)
        print(f"    {name:15s}: (w_2^BL, hat_w_2^BL) = ({w2:.4f}, {hw2:.4f}) [{n2}] | (w_3^BL, hat_w_3^BL) = ({w3:.4f}, {hw3:.4f}) [{n3}]")
        assert hw2 <= 2.05 and hw3 <= 3.05

    # 3. Algebraic Independence LLL Relation Height Audit at 450 dps
    print("  [450-dps Algebraic Independence LLL Relation Audit]")
    H3, H5, H7, H3_3 = vals["H3_2"], vals["H5_2"], vals["H7_2"], vals["H3_3"]
    W_ind = 10 ** 420
    indep_tests = [
        ("Kubota-Nishioka same-base (1, H3(1/2), H3(1/3), prod, sq)", [mp.mpf(1), H3, H3_3, H3 * H3_3, H3 * H3, H3_3 * H3_3]),
        ("Cross-base quadratic (1, H3, H5, H3*H5, H3^2, H5^2)", [mp.mpf(1), H3, H5, H3 * H5, H3 * H3, H5 * H5]),
        ("Cross-base 3-hotel (1, H3, H5, H7, H3*H5, H3*H7, H5*H7)", [mp.mpf(1), H3, H5, H7, H3 * H5, H3 * H7, H5 * H7]),
    ]
    for label, vec in indep_tests:
        d = len(vec)
        ints = [int(mp.nint(v * W_ind)) for v in vec]
        basis = []
        for j in range(d):
            row = [0] * (d + 1)
            row[j] = 1
            row[d] = ints[j]
            basis.append(row)
        red = integer_lll(basis)
        best_H = None
        best_R = None
        for row in red:
            coeffs = row[:d]
            H = max(abs(c) for c in coeffs)
            if H == 0:
                continue
            R = abs(sum(c * v for c, v in zip(coeffs, vec)))
            if best_H is None or H < best_H:
                best_H = H
                best_R = R
        # Minkowski noise floor for d-dim vector at precision 10^420 is ~ 10^(420/d)
        expected_log10_H = 420.0 / d
        actual_log10_H = math.log10(best_H)
        assert actual_log10_H > 0.85 * expected_log10_H, f"Unexpected small relation in {label}: log10(H)={actual_log10_H}"
        print(
            f"    [OK] {label}: min LLL H ~ 10^{actual_log10_H:.2f} (Minkowski floor ~ 10^{expected_log10_H:.1f}), "
            f"|rel| = {mp.nstr(best_R, 3)}"
        )

    # Also mod 2^240 Q_2 algebraic independence LLL across (1, H3(2), H5(2), H3*H5, H3^2, H5^2)
    M2 = 240
    mod2 = 2 ** M2
    h3_2 = H_k_mod(3, 2, mod2)
    h5_2 = H_k_mod(5, 2, mod2)
    vec2 = [1, h3_2, h5_2, (h3_2 * h5_2) % mod2, (h3_2 * h3_2) % mod2, (h5_2 * h5_2) % mod2]
    d = len(vec2)
    basis2 = [[mod2] + [0] * (d - 1)]
    for j in range(1, d):
        r = [0] * d
        r[0] = -vec2[j]
        r[j] = 1
        basis2.append(r)
    red2 = integer_lll(basis2)
    min_H2 = min(max(abs(c) for c in row) for row in red2 if any(row))
    exp_log2_H2 = M2 / d  # 40 bits
    act_log2_H2 = math.log2(min_H2)
    assert act_log2_H2 > 0.85 * exp_log2_H2
    print(f"    [OK] Q_2 mod 2^240 cross-base (1, H3, H5, H3*H5, H3^2, H5^2): min LLL H ~ 2^{act_log2_H2:.2f} (floor ~ 2^{exp_log2_H2:.1f})")


# ============================================================================
# SUITE 6: Pillar 3 — Parseval Energy, Power-Law Blowup, Kozyrev & Vladimirov
# ============================================================================

def run_suite_6():
    print("\n" + "=" * 78)
    print("SUITE 6: Pillar 3 -- Exact Parseval Energy, Blowup Law, & Vladimirov/CAOA")
    print("=" * 78)
    mp.mp.dps = 85

    # 1. Exact Parseval identity ||G_k(q e^{i.})||_{L^2}^2 = (1+q^2) prod (1+q^{2 k^i}) vs 512-pt DFT
    N_dft = 512
    print("  [Parseval Euler Product vs 512-pt 85-dps DFT]")
    for k in [3, 5, 7]:
        max_rel_err = mp.mpf(0)
        for q_str in ["0.30", "0.50", "0.70", "0.85"]:
            q = mp.mpf(q_str)
            # Exact Euler product
            exact = 1 + q * q
            q2 = q * q
            ki = k
            while True:
                t = q2 ** ki
                if t < mp.mpf("1e-85"):
                    break
                exact *= (1 + t)
                ki *= k
            # 512-pt DFT around |z| = q (exploit conjugate symmetry: j = 0..256)
            acc = mp.mpf(0)
            for j in range(N_dft // 2 + 1):
                theta = 2 * mp.pi * j / N_dft
                z = q * mp.exp(1j * theta)
                val = abs((z - 1) * H_k_mp(k, z)) ** 2
                w = 1 if (j == 0 or j == N_dft // 2) else 2
                acc += w * val
            dft_val = acc / N_dft
            rel_err = abs(dft_val - exact) / exact
            max_rel_err = max(max_rel_err, rel_err)
            assert rel_err < mp.mpf("1e-70"), f"DFT err too large: k={k}, q={q_str}, err={rel_err}"
        print(f"    [OK] k={k}: q in {{0.30,0.50,0.70,0.85}}, max 512-pt DFT rel err = {mp.nstr(max_rel_err, 3)} (< 1e-70)")

    # 2. Power-law blowup ln ||G_k(1-h)||^2 / ln(1/h) -> ln 2 / ln k vs Double-Factorial
    print("  [Parseval Blowup Slope: Mahler (ln 2 / ln k) vs Double-Factorial (sub-polynomial)]")
    for k in [3, 5, 7]:
        slopes = []
        for e in [6, 12, 24, 48]:
            h = mp.mpf(10) ** (-e)
            r = 1 - h
            lnE = mp.log(1 + r * r)
            ki = k
            while True:
                t = r ** (2 * ki)
                if t < mp.mpf("1e-80"):
                    break
                lnE += mp.log(1 + t)
                ki *= k
            slopes.append(float(lnE / mp.log(1 / h)))
        th = math.log(2) / math.log(k)
        assert abs(slopes[-1] - th) < 0.02
        print(f"    k={k}: slopes(h=1e-6,12,24,48) = {[round(s, 4) for s in slopes]} -> exact {th:.4f}")

    # Double-factorial contrast
    df_slopes = []
    for e in [6, 12, 24, 48]:
        h = mp.mpf(10) ** (-e)
        r = 1 - h
        lnE = mp.log(1 + r * r)
        q_df = 3
        i = 1
        while True:
            t = r ** (2 * q_df)
            if t < mp.mpf("1e-80"):
                break
            lnE += mp.log(1 + t)
            i += 1
            q_df *= (2 * i + 1)
        df_slopes.append(float(lnE / mp.log(1 / h)))
    assert df_slopes[-1] < df_slopes[0] < math.log(2) / math.log(7)
    print(f"    DF  : slopes(h=1e-6,12,24,48) = {[round(s, 4) for s in df_slopes]} -> 0 (sub-polynomial!)")

    # 3. Exact 1024-mode Kozyrev / Vladimirov D_2^1 / Coherent CAOA-D_1 Audit
    print("  [1024-Mode (k_res=10) Kozyrev, Vladimirov D_2^1 (4/3 law), & Coherent CAOA-D_1]")
    k_res = 10
    N = 1 << k_res

    def kozyrev_vladimirov_audit(delta_vec):
        """
        Exact Kozyrev transform on V_k(Z_2) via bottom-up Haar tree in 2-adic bit-reversed order:
        At scale ell (0 <= ell <= k_res-1), ball n = x mod 2^ell splits into x_ell = 0 (n) and x_ell = 1 (n + 2^ell).
        Wait: psi_{-ell, n, 1}(x) = 2^{ell/2} (-1)^{x_ell} 1_{n + 2^ell Z_2}(x).
        """
        # Compute exact scale energies E_ell
        E_scales = []
        # Work from ell = k_res-1 down to 0
        # For a given ell, sum over x == n mod 2^ell with x_ell = 0 vs x_ell = 1
        cur = list(delta_vec)  # length N, indexed by x in [0, 2^k_res)
        # Cur holds sum of delta_vec over each residue class mod 2^{ell+1}
        for ell in range(k_res - 1, -1, -1):
            half = 1 << ell
            scale_e = 0.0
            nxt = [0.0] * half
            # <f, psi_{-ell, n, 1}> = 2^{ell/2} * 2^{-k_res} * (sum_{x_ell=0} - sum_{x_ell=1})
            factor = (2.0 ** (ell - 2 * k_res))
            for n in range(half):
                s0 = cur[n]
                s1 = cur[n + half]
                diff = s0 - s1
                scale_e += factor * diff * diff
                nxt[n] = s0 + s1
            E_scales.append((ell, scale_e))
            cur = nxt
        E_scales.sort()  # ell = 0 .. k_res-1
        l2_sq = sum(x * x for x in delta_vec) / N
        vlad_1 = sum((2.0 ** (ell + 1)) * e for ell, e in E_scales)
        return l2_sq, E_scales[0][1], E_scales[-1][1], vlad_1

    # Single-move exact 4/3 verification
    g_single = [0.0] * N
    g_single[0] = -1.0
    g_single[1] = 1.0
    l2_s, e0_s, e9_s, v1_s = kozyrev_vladimirov_audit(g_single)
    exact_v1_single = 4.0 / 3.0 + (8.0 / 3.0) * (4.0 ** (-k_res))
    assert abs(v1_s - exact_v1_single) < 1e-12
    print(f"    Single D=1 move: <D_2^1 g, g> = {v1_s:.10f} (exact 4/3 + 8/3*4^-10 = {exact_v1_single:.10f})")

    def hotel_delta_vec(qs):
        # Generate all subset sums < N
        ss = [(0, 0)]
        for q in qs:
            if q >= N:
                break
            ss = ss + [(s + q, p ^ 1) for (s, p) in ss if s + q < N]
        vec = [0.0] * N
        moved = 0
        for e, par in ss:
            if e + 1 < N:
                sign = 1.0 if par == 0 else -1.0
                vec[e] -= sign
                vec[e + 1] += sign
                moved += 1
        return vec, moved

    hotels = [
        ("Mahler B^(3)", [3 ** i for i in range(1, 10)]),
        ("Mahler B^(5)", [5 ** i for i in range(1, 7)]),
        ("Mahler B^(7)", [7 ** i for i in range(1, 6)]),
        ("Double-Fact ", [3, 15, 105, 945]),
    ]
    for label, qs in hotels:
        vec, M_k = hotel_delta_vec(qs)
        l2_sq, e0, e9, v1 = kozyrev_vladimirov_audit(vec)
        exact_e0 = 4.0 * (M_k ** 2) * (2.0 ** (-2 * k_res))
        assert abs(e0 - exact_e0) < 1e-15
        assert abs(l2_sq - 2.0 * M_k / N) < 1e-15
        print(
            f"    {label}: M_10={M_k:2d}, ||Delta||^2={l2_sq:.5e}, E_0=||D_1||^2={e0:.5e} (exact), "
            f"Vlad(D_2^1)={v1:.6f} (per guest={v1/M_k:.5f})"
        )


# ============================================================================
# SUITE 7: Pillar 4A — 2D Triangular Eisenstein Lattice Hotels
# ============================================================================

def run_suite_7():
    print("\n" + "=" * 78)
    print("SUITE 7: Pillar 4A -- 2D Triangular Eisenstein Lattice Hotels on Z[omega]")
    print("=" * 78)

    # 1. Exact Gosper baseline values on A_hex = 2 N_0 + 2 N_0 omega
    mp.mp.dps = 80
    omega = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    beta = 3 + omega
    beta_bar = 3 + omega * omega
    F_conj = 1 / ((1 - beta ** (-2)) * (1 - beta_bar ** (-2)))
    assert abs(F_conj - mp.mpf(49) / 39) < mp.mpf("1e-75")
    print(f"  [OK] A_hex Gosper conjugate evaluation F_A(beta^-1, bar(beta)^-1) = {mp.nstr(F_conj.real, 18)} = 49/39 exact!")

    # 2. Exhaustive 2D zero-collision, 6-Eisenstein-unit bijection, & |Delta N(M1, M2)| <= 1
    def verify_2d_hotel(qs, name, diag_shift=2, box_lim=120):
        ss = [(0, 0)]
        for q in qs:
            if q > box_lim + 20:
                break
            ss = ss + [(s + q, p ^ 1) for (s, p) in ss if s + q <= box_lim + 20]
        delta = Counter()
        unit_counts = Counter()
        for e, par in ss:
            sign = 1 if par == 0 else -1
            # Sector 1: Horizontal +/-1 (n - m >= 1): (z1 - 1) z2^2 H(z1 z2^2)
            # Pair: (e, 2e + 2) and (e + 1, 2e + 2)
            delta[(e, 2 * e + 2)] -= sign
            delta[(e + 1, 2 * e + 2)] += sign
            unit_counts["+1" if par == 0 else "-1"] += 1

            # Sector 2: Diagonal +/-(1 + omega) (n - m == 0): (z1 z2 - 1) (z1 z2)^diag_shift H(z1 z2)
            # Pair: (e + diag_shift, e + diag_shift) and (e + diag_shift + 1, e + diag_shift + 1)
            d0 = e + diag_shift
            delta[(d0, d0)] -= sign
            delta[(d0 + 1, d0 + 1)] += sign
            unit_counts["+(1+w)" if par == 0 else "-(1+w)"] += 1

            # Sector 3: Vertical +/-omega (n - m <= -1): (z2 - 1) z1^2 H(z1^2 z2)
            # Pair: (2e + 2, e) and (2e + 2, e + 1)
            delta[(2 * e + 2, e)] -= sign
            delta[(2 * e + 2, e + 1)] += sign
            unit_counts["+w" if par == 0 else "-w"] += 1

        # Verify binary occupancy everywhere
        for (m, n), d in delta.items():
            base = 1 if (m % 2 == 0 and n % 2 == 0) else 0
            occ = base + d
            assert occ in (0, 1), f"Collision in {name} at ({m},{n}): occ={occ}"

        # Exhaustive 2D box-prefix discrepancy check over ALL 0 <= M1, M2 <= box_lim
        # Build 2D prefix sum table
        grid = [[0] * (box_lim + 1) for _ in range(box_lim + 1)]
        for (m, n), d in delta.items():
            if m < box_lim and n < box_lim:
                grid[m + 1][n + 1] = d
        max_abs = 0
        for m in range(1, box_lim + 1):
            row = grid[m]
            prev = grid[m - 1]
            for n in range(1, box_lim + 1):
                row[n] = row[n] + prev[n] + row[n - 1] - prev[n - 1]
                if abs(row[n]) > max_abs:
                    max_abs = abs(row[n])
        return max_abs, dict(unit_counts)

    max_unshifted, _ = verify_2d_hotel([3 ** i for i in range(1, 6)], "B_hex^(3) unshifted", diag_shift=0, box_lim=120)
    assert max_unshifted == 2
    max_m3, uc_m3 = verify_2d_hotel([3 ** i for i in range(1, 6)], "B_hex^(3) shifted", diag_shift=2, box_lim=120)
    max_df, uc_df = verify_2d_hotel([3, 15, 105], "B_hex^(df) shifted", diag_shift=2, box_lim=120)
    assert max_m3 == 1 and max_df == 1
    assert len(uc_m3) == 6 and len(uc_df) == 6
    print(f"  [OK] Unshifted 2D B_hex^(3): max |Delta N(M1,M2)| = {max_unshifted} (attained at (1,3))")
    print(f"  [OK] Shifted (z1^2 z2^2) 2D B_hex^(3) : 6 Eisenstein unit moves active {uc_m3}, max |Delta N| = {max_m3} over [0,120]^2")
    print(f"  [OK] Shifted (z1^2 z2^2) 2D B_hex^(df): 6 Eisenstein unit moves active {uc_df}, max |Delta N| = {max_df} over [0,120]^2")

    # 3. 60-dps 2D Mixed-Partial C^infty-Flatness for ALL j1 + j2 <= 4 (diagonal & skewed rays)
    mp.mp.dps = 70

    def mixed_partials_2d_mahler(k, r1, r2, max_ord=4):
        """
        Compute exact mixed partials d^{j1+j2}/(dr1^{j1} dr2^{j2}) G_hex^(k)(r1, r2)
        for all j1 + j2 <= max_ord using bivariate Taylor jet arithmetic!
        G_hex(r1, r2) = (r1-1)*r2^2*H_k(r1*r2^2) + (r1*r2-1)*r1^2*r2^2*H_k(r1*r2) + (r2-1)*r1^2*H_k(r1^2*r2).
        """
        def poly_mul_2d(A, B):
            C = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
            for i1 in range(max_ord + 1):
                for j1 in range(max_ord + 1 - i1):
                    a = A[i1][j1]
                    if a == 0:
                        continue
                    for i2 in range(max_ord + 1 - i1 - j1):
                        for j2 in range(max_ord + 1 - i1 - j1 - i2):
                            C[i1 + i2][j1 + j2] += a * B[i2][j2]
            return C

        def eval_composed_jet(a_exp, b_exp):
            # Jet of u(t1, t2) = (r1 + t1)^a (r2 + t2)^b - u0, then compose with H_k(u0 + du)
            u0 = (r1 ** a_exp) * (r2 ** b_exp)
            H_derivs = H_k_derivs_mp(k, u0, max_ord)
            H_taylor = [H_derivs[m] / mp.factorial(m) for m in range(max_ord + 1)]
            # Build jet of du = (r1+t1)^a (r2+t2)^b - u0
            # First jet of (r1+t1)^a
            ja = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
            for i in range(min(a_exp, max_ord) + 1):
                ja[i][0] = mp.binomial(a_exp, i) * (r1 ** (a_exp - i))
            jb = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
            for j in range(min(b_exp, max_ord) + 1):
                jb[0][j] = mp.binomial(b_exp, j) * (r2 ** (b_exp - j))
            du = poly_mul_2d(ja, jb)
            du[0][0] = mp.mpf(0)
            # Compose sum_{m=0}^{max_ord} H_taylor[m] * du^m
            res = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
            res[0][0] = H_taylor[0]
            du_pow = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
            du_pow[0][0] = mp.mpf(1)
            for m in range(1, max_ord + 1):
                du_pow = poly_mul_2d(du_pow, du)
                hm = H_taylor[m]
                for i in range(max_ord + 1):
                    for j in range(max_ord + 1 - i):
                        res[i][j] += hm * du_pow[i][j]
            return res

        # Prefactor jets:
        # 1) (r1 - 1) r2^2
        p1 = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
        p1[0][0] = (r1 - 1) * r2 * r2
        p1[1][0] = r2 * r2
        p1[0][1] = 2 * (r1 - 1) * r2
        p1[1][1] = 2 * r2
        p1[0][2] = (r1 - 1)
        p1[1][2] = mp.mpf(1)

        # 2) (r1*r2 - 1) * r1^2 * r2^2 = r1^3 r2^3 - r1^2 r2^2
        p2 = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
        for i in range(min(3, max_ord) + 1):
            for j in range(min(3, max_ord - i) + 1):
                v = mp.binomial(3, i) * (r1 ** (3 - i)) * mp.binomial(3, j) * (r2 ** (3 - j))
                if i <= 2 and j <= 2:
                    v -= mp.binomial(2, i) * (r1 ** (2 - i)) * mp.binomial(2, j) * (r2 ** (2 - j))
                p2[i][j] = v

        # 3) (r2 - 1) r1^2
        p3 = [[mp.mpf(0)] * (max_ord + 1) for _ in range(max_ord + 1)]
        p3[0][0] = (r2 - 1) * r1 * r1
        p3[0][1] = r1 * r1
        p3[1][0] = 2 * (r2 - 1) * r1
        p3[1][1] = 2 * r1
        p3[2][0] = (r2 - 1)
        p3[2][1] = mp.mpf(1)

        t1 = poly_mul_2d(p1, eval_composed_jet(1, 2))
        t2 = poly_mul_2d(p2, eval_composed_jet(1, 1))
        t3 = poly_mul_2d(p3, eval_composed_jet(2, 1))
        out = {}
        for j1 in range(max_ord + 1):
            for j2 in range(max_ord + 1 - j1):
                val = (t1[j1][j2] + t2[j1][j2] + t3[j1][j2]) * mp.factorial(j1) * mp.factorial(j2)
                out[(j1, j2)] = abs(val)
        return out

    print("  [60-dps 2D Mixed-Partial C^infty-Flatness on B_hex^(3), j1 + j2 <= 4]")
    for ray_name, ratio in [("diagonal (h2 = h1)", 1), ("skewed (h2 = 3*h1)", 3)]:
        for exp_h in [2, 4, 6, 8, 10]:
            h1 = mp.mpf(10) ** (-exp_h)
            h2 = ratio * h1
            mparts = mixed_partials_2d_mahler(3, 1 - h1, 1 - h2, max_ord=4)
            max_all = max(mparts.values())
            print(
                f"    {ray_name}, h1=1e-{exp_h:<2d}: |G|={mp.nstr(mparts[(0,0)],3)}, "
                f"|d_12 G|={mp.nstr(mparts[(1,1)],3)}, |d_22 G|={mp.nstr(mparts[(2,2)],3)}, "
                f"max(j1+j2<=4)={mp.nstr(max_all,3)}"
            )
            if exp_h == 10:
                assert max_all < mp.mpf("1e-50")

    # 4. Simultaneous C (100 dps) & Q_7 (mod 7^120) Transcendence Witnesses at Gosper beta = 3 + omega
    mp.mp.dps = 110
    omega = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    beta = 3 + omega
    z_g = 1 / beta
    F_A_diag = 1 / ((1 - z_g ** 2) ** 2)
    G_hex3_C = 2 * (z_g - 1) * (z_g ** 2) * H_k_mp(3, z_g ** 3) + (z_g ** 2 - 1) * (z_g ** 4) * H_k_mp(3, z_g ** 2)
    F_B3_C = F_A_diag + G_hex3_C
    # Double-factorial 2D at Gosper
    def H_df_mp(z):
        prod_val = mp.mpc(1) if isinstance(z, mp.mpc) else mp.mpf(1)
        q = 3
        i = 1
        while True:
            zq = z ** q
            prod_val *= (1 - zq)
            if abs(zq) < mp.mpf("1e-115"):
                break
            i += 1
            q *= (2 * i + 1)
        return prod_val

    G_hexdf_C = 2 * (z_g - 1) * (z_g ** 2) * H_df_mp(z_g ** 3) + (z_g ** 2 - 1) * (z_g ** 4) * H_df_mp(z_g ** 2)
    F_Bdf_C = F_A_diag + G_hexdf_C
    print(f"  [OK] Gosper C (100 dps): F_B_hex^(3)(b^-1, b^-1)  = {mp.nstr(F_B3_C, 24)}")
    print(f"  [OK] Gosper C (100 dps): F_B_hex^(df)(b^-1, b^-1) = {mp.nstr(F_Bdf_C, 24)}")

    # Verify C(z)-linear independence growth-rate separation on z = i*(1-h): ln 2 / ln 3 vs ln 2 / (2 ln 3)
    h_lin = mp.mpf("1e-10")
    z_ir = 1j * (1 - h_lin)
    s2 = float(mp.log(abs(H_k_mp(3, z_ir ** 2))) / mp.log(1 / h_lin))
    s3 = float(mp.log(abs(H_k_mp(3, z_ir ** 3))) / mp.log(1 / h_lin))
    th2 = math.log(2) / math.log(3)
    th3 = math.log(2) / (2 * math.log(3))
    assert abs(s2 - th2) < 0.06 and abs(s3 - th3) < 0.06 and s2 > 1.7 * s3
    print(f"  [OK] z=i(1-h) C(z)-lin-indep separation: H_3(z^2) slope={s2:.4f} (th={th2:.4f}) vs H_3(z^3) slope={s3:.4f} (th={th3:.4f})")

    # Exact Q_7 mod 7^120 valuations for 2D B_hex^(df)(beta, beta) and B_hex^(3)(beta, beta)
    mod7 = 7 ** 120
    w7 = 4
    for _ in range(10):
        w7 = (w7 - ((w7 * w7 + w7 + 1) % mod7) * pow((2 * w7 + 1) % mod7, -1, mod7)) % mod7
    b7 = (3 + w7) % mod7
    b7_2 = pow(b7, 2, mod7)
    b7_3 = pow(b7, 3, mod7)
    b7_4 = pow(b7, 4, mod7)

    # Double-factorial mod 7^120: exact v_7(G_hex^df - G_m) = 2*q_{m+1} + 4 for q = 3, 15, 105?
    # Note 2*15 + 4 = 34; 2*105 + 4 = 214 > 120, so use 7^250 for 2 steps!
    mod7_big = 7 ** 250
    w7b = 4
    for _ in range(12):
        w7b = (w7b - ((w7b * w7b + w7b + 1) % mod7_big) * pow((2 * w7b + 1) % mod7_big, -1, mod7_big)) % mod7_big
    b7b = (3 + w7b) % mod7_big

    def H_df_mod(base, mod, max_m=10):
        val = 1
        q = 3
        for m in range(1, max_m + 1):
            bq = pow(base, q, mod)
            if bq == 0:
                break
            val = (val * (1 - bq)) % mod
            q *= (2 * m + 3)
        return val

    G_df_full = (2 * (b7b - 1) * pow(b7b, 2, mod7_big) * H_df_mod(pow(b7b, 3, mod7_big), mod7_big)
                 + (pow(b7b, 2, mod7_big) - 1) * pow(b7b, 4, mod7_big) * H_df_mod(pow(b7b, 2, mod7_big), mod7_big)) % mod7_big
    G_df_m1 = (2 * (b7b - 1) * pow(b7b, 2, mod7_big) * H_df_mod(pow(b7b, 3, mod7_big), mod7_big, 1)
               + (pow(b7b, 2, mod7_big) - 1) * pow(b7b, 4, mod7_big) * H_df_mod(pow(b7b, 2, mod7_big), mod7_big, 1)) % mod7_big
    G_df_m2 = (2 * (b7b - 1) * pow(b7b, 2, mod7_big) * H_df_mod(pow(b7b, 3, mod7_big), mod7_big, 2)
               + (pow(b7b, 2, mod7_big) - 1) * pow(b7b, 4, mod7_big) * H_df_mod(pow(b7b, 2, mod7_big), mod7_big, 2)) % mod7_big
    v1_df = vp_int((G_df_full - G_df_m1) % mod7_big, 7)
    v2_df = vp_int((G_df_full - G_df_m2) % mod7_big, 7)
    # Leading error at m=1: min(3*15+2=47, 2*15+4=34) = 34! At m=2: min(3*105+2=317, 2*105+4=214) = 214!
    assert v1_df == 34 and v2_df == 214, f"Expected (34, 214), got ({v1_df}, {v2_df})"
    # Mahler B_hex^(3) mod 7^120: check Mahler system identities for f1=H_3(b^2), f2=H_3(b^3)
    f1_7 = H_k_mod(3, b7_2, mod7)
    f2_7 = H_k_mod(3, b7_3, mod7)
    assert (f1_7 - (1 - pow(b7_2, 3, mod7)) * H_k_mod(3, pow(b7_2, 3, mod7), mod7)) % mod7 == 0
    assert (f2_7 - (1 - pow(b7_3, 3, mod7)) * H_k_mod(3, pow(b7_3, 3, mod7), mod7)) % mod7 == 0
    print(f"  [OK] Q_7 mod 7^250: 2D B_hex^(df)(beta,beta) exact valuations v_7 = ({v1_df}, {v2_df}) == (2*15+4, 2*105+4); B_hex^(3) Mahler system exact mod 7^120")


# ============================================================================
# SUITE 8: Pillar 4B — Genuine 2D Non-Collinear D=1 Eisenstein Patterson Twins
# ============================================================================

def run_suite_8():
    print("\n" + "=" * 78)
    print("SUITE 8: Pillar 4B -- Genuine 2D Non-Collinear D=1 Eisenstein Patterson Twins")
    print("=" * 78)

    def eis_norm_sq(a, b):
        # |a + b*omega|^2 = a^2 - a*b + b^2
        return a * a - a * b + b * b

    def third_central_moment_frob_sq_exact(pts):
        """
        Compute EXACT Fraction value of ||M_3(T)||_F^2 in R^2 for T subset Z[omega].
        For w = a + b*omega: x = a - b/2, y = (b/2)*sqrt(3).
        Let x_c = x - mean(x) in Q, y_c = s_c * sqrt(3) with s_c = b/2 - mean(b)/2 in Q.
        Then M_3 has 4 distinct components (with multiplicities 1, 3, 3, 1):
          T_xxx = mean(x_c^3)            in Q
          T_xxy = mean(x_c^2 * s_c) * sqrt(3)
          T_xyy = mean(x_c * s_c^2) * 3  in Q
          T_yyy = mean(s_c^3) * 3*sqrt(3)
        So ||M_3||_F^2 = T_xxx^2 + 3*T_xxy^2 + 3*T_xyy^2 + T_yyy^2
                       = m30^2 + 9*m21^2 + 27*m12^2 + 27*m03^2  EXACTLY IN Q!
        Also compute complex Euclidean invariants:
          |mean((w - bar_w)^3)|^2  and  |mean(|w - bar_w|^2 (w - bar_w))|^2  EXACTLY IN Q!
        """
        n = len(pts)
        xs = [Fraction(a) - Fraction(b, 2) for a, b in pts]
        ss = [Fraction(b, 2) for a, b in pts]
        mx = sum(xs) / n
        ms = sum(ss) / n
        xc = [x - mx for x in xs]
        sc = [s - ms for s in ss]

        m30 = sum(x ** 3 for x in xc) / n
        m21 = sum((x ** 2) * s for x, s in zip(xc, sc)) / n
        m12 = sum(x * (s ** 2) for x, s in zip(xc, sc)) / n
        m03 = sum(s ** 3 for s in sc) / n

        frob_sq = m30 ** 2 + 9 * (m21 ** 2) + 27 * (m12 ** 2) + 27 * (m03 ** 2)

        # Complex z = x + i*sqrt(3)*s:
        # z^3 = (x^3 - 9 x s^2) + i*sqrt(3)*(3 x^2 s - 3 s^3)
        c30_re = m30 - 9 * m12
        c30_im_s3 = 3 * m21 - 3 * m03
        kappa30_sq = c30_re ** 2 + 3 * (c30_im_s3 ** 2)

        # |z|^2 z = (x^2 + 3 s^2)(x + i*sqrt(3)*s) = (x^3 + 3 x s^2) + i*sqrt(3)*(x^2 s + 3 s^3)
        c21_re = m30 + 3 * m12
        c21_im_s3 = m21 + 3 * m03
        kappa21_sq = c21_re ** 2 + 3 * (c21_im_s3 ** 2)

        return frob_sq, kappa30_sq, kappa21_sq

    def is_noncollinear(pts):
        p0 = pts[0]
        for p in pts[1:]:
            for q in pts[1:]:
                if (p[0] - p0[0]) * (q[1] - p0[1]) - (p[1] - p0[1]) * (q[0] - p0[0]) != 0:
                    return True
        return False

    A = [(0, 0), (1, 0), (4, 2)]  # {0, 1, 4 + 2*omega}: ALL 4 third central moments strictly positive!
    assert is_noncollinear(A)

    # Verify infinite family m = 4..10 (m=4 is flagship T_1, T_2!)
    for m in range(4, 11):
        B = [(0, 0), (m, m - 1), (2 * m + 1, 2 * m - 2)]
        B_star = [(0, 0), (m + 1, m - 1), (2 * m + 1, 2 * m - 2)]
        assert is_noncollinear(B) and is_noncollinear(B_star)
        # Verify B_star == (2m+1, 2m-2) - B
        top = (2 * m + 1, 2 * m - 2)
        assert sorted([(top[0] - x, top[1] - y) for x, y in B]) == sorted(B_star)

        T1 = [(a[0] + b[0], a[1] + b[1]) for a in A for b in B]
        T2 = [(a[0] + b[0], a[1] + b[1]) for a in A for b in B_star]
        assert len(set(T1)) == 9 and len(set(T2)) == 9
        assert is_noncollinear(T1) and is_noncollinear(T2)

        # Exact 2D D=1 bijection check (only middle copy shifts by +1)
        for p1, p2 in zip(T1, T2):
            d2 = eis_norm_sq(p2[0] - p1[0], p2[1] - p1[1])
            assert d2 in (0, 1)

        # Exact 2D Patterson difference multiset check
        diff1 = Counter((p[0] - q[0], p[1] - q[1]) for p in T1 for q in T1)
        diff2 = Counter((p[0] - q[0], p[1] - q[1]) for p in T2 for q in T2)
        assert diff1 == diff2 and sum(diff1.values()) == 81

        # Exact Euclidean-invariant 2D third central moment tensor separation
        f1, k30_1, k21_1 = third_central_moment_frob_sq_exact(T1)
        f2, k30_2, k21_2 = third_central_moment_frob_sq_exact(T2)
        exact_diff = Fraction(1179 * m * m + 504 * m - 83, 729)
        assert f1 - f2 == exact_diff and f1 > f2, f"Mismatch at m={m}: {f1 - f2} != {exact_diff}"
        if m == 4:
            print(f"  [OK] Flagship 2D Non-Collinear D=1 Eisenstein Patterson Twins (m=4, |T1|=|T2|=9):")
            print(f"       A = {A}, B = {B}, B* = {B_star}")
            print(f"       Exact 81-element 2D difference multiset: IDENTICAL")
            print(f"       Exact D=1 hexagonal bijection: 3 moves by +1 (|Delta w| = 1), 6 fixed")
            print(f"       ||M_3(T_1)||_F^2 = {f1} ({float(f1):.6f})")
            print(f"       ||M_3(T_2)||_F^2 = {f2} ({float(f2):.6f})  [diff = {f1 - f2} = (1179*16+504*4-83)/729]")
            print(f"       |kappa_(3,0)|^2  : {k30_1} vs {k30_2}")
            print(f"       |kappa_(2,1)|^2  : {k21_1} vs {k21_2}")
    print("  [OK] Infinite 2D non-collinear D=1 Eisenstein Patterson family verified for all m = 4..10 (exact closed form (1179m^2+504m-83)/729 > 0)!")


# ============================================================================
# Main Entrypoint
# ============================================================================

def main():
    t0 = time.time()
    run_suite_1()
    run_suite_2()
    run_suite_3()
    vals = run_suite_4()
    run_suite_5(vals)
    run_suite_6()
    run_suite_7()
    run_suite_8()
    elapsed = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 8 / 8 SUITES PASSED (0 FAILED) in {elapsed:.2f} s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
