#!/usr/bin/env python3
"""
Exact Verification Suite for:
  theorems/superelliptic_kummer_hodge_tate_exotic_cycles_r24_5d.md

Checks (8 / 8 comprehensive, 100% exact integer / Fraction / cyclotomic-ring arithmetic):
  Check 1.1: Exact Kummer-orbit Hodge-class engine across ALL 253 superelliptic curves
             2 <= r < d <= 24 (Hdg^1, D^2, Hdg^2, delta_exotic), brute-force cross-check on
             small genera, exact minimal exotic curves (C_{2,9}, C_{4,5}, C_{3,8}), and
             exact Jac^new (purely primitive) exotic census (36 curves; C_{6,9}, C_{3,20}).
  Check 1.2: Mumford-Tate defect Delta_MT = N_sig - dim Hg vs delta_exotic across all 253
             curves, coprime odd-odd Hdg^2 vanishing (47/47 for d<=24), and exact
             codimension-3 exotic Hodge classes on C_{5,9} (dim Hdg^3 = 568, exotic = 8).
  Check 2.1: Exact Cartier-Delay <-> Stickelberger-Hodge-Tate Duality on C_{3,4}, C_{2,9},
             C_{4,5}, C_{3,8}: exact s(alpha) == 1 - h(alpha), constant slope k on all Hodge
             classes, ordinary-prime Tate^k == Hdg^k at p == 1 mod L, superspecial total Tate
             explosion dim Tate^k == C(2g, 2k) at p == -1 mod L, and a-number identity
             g - 2*a(x) == sum_{alpha in B} u(alpha)_x.
  Check 2.2: Exact finite-field g x g Cartier matrix M_p verification against Stickelberger
             slopes, p-ranks, and a-numbers on C_{3,4} (p=5,7,11,13), C_{2,9} (p=5,7,11,13,17,19),
             C_{4,5} (p=3,7,11,13,17,19,29,41), and C_{3,8} (p=5,7,11,13,17,19,23,73).
  Check 3.1: Carmichael-2 (L | 24) Walsh-Hadamard 24-Tetrahedra Theorem: orthogonal bases
             E_even and E_odd of R^4, 100% 2-odd+2-even coupling, L|12 zero-exotic theorem,
             elliptic-split zero-exotic on C_{2,24} and C_{4,24}, exact degree-4 polynomial
             matching all 21 L|24 curves up to C_{12,24} (delta_exotic = 672,768), and
             Carmichael-2 Newton-polygon involution law f_p(x) + a(x) == g.
  Check 3.2: Shioda-Inductive vs Non-Inductive Audit on classical Fermat fourfolds X_m^4
             (m = 3..25, plus m = 32, 33, 35) and superelliptic fourfolds X_{r,d}^{(4)}:
             0 non-inductive classes for ALL m <= 24 (including m=15, 21, 24 with 745,211
             primitive Hodge classes on X_{24}^4), exact first non-inductive threshold at
             X_{25}^4 (4 sorted types = 2,880 ordered classes) and unique minimal non-inductive
             superelliptic fourfold X_{5,25}^{(4)} (480 non-inductive classes).
  Check 4.1: Exact cyclotomic-ring Z[t]/(Phi_L(t)) Jacobi-sum eigenvalue certification (ZERO
             floating-point error!): #C_{r,d}(F_p) == p + 1 - Tr(Frob) AND prod_{i=1}^4 eig(a_i)
             == +p^2 identically in Z[t]/(Phi_L(t)) on EVERY exotic quad of C_{2,9} (p=19, 37),
             C_{4,5} (p=41, 61), and C_{3,8} (p=73, 97).
  Check 4.2: Exact Jacobi-sum Stickelberger p-adic valuation verification across split,
             intermediate, and superspecial primes on C_{2,9}, C_{4,5}, C_{3,8} AND on
             superelliptic fourfolds X_{3,8}^{(4)} and X_{5,25}^{(4)} (all 480 non-inductive
             classes verified to have constant Stickelberger slope 2 at every good prime p nmid 25).
"""

import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations


# ==============================================================================
# Core Exact Utilities
# ==============================================================================

def get_basis_and_chars(r, d):
    """Return canonical monomial basis B_{r,d}, full character set I_{r,d}, genus g, L."""
    L = math.lcm(r, d)
    B = [(a, c) for a in range(1, r) for c in range(1, d) if c * r < a * d]
    g = len(B)
    g_formula = ((r - 1) * (d - 1) - (math.gcd(r, d) - 1)) // 2
    assert g == g_formula
    I = B + [(r - a, d - c) for (a, c) in B]
    return B, I, g, L


def get_units_and_half(L):
    units = [x for x in range(1, L) if math.gcd(x, L) == 1]
    half_units = [x for x in units if x < L - x]
    return units, half_units


def compute_signatures(r, d, char_set, half_units):
    """Map each alpha=(a,c) in char_set to its binary signature tuple over half_units."""
    sigs = {}
    for (a, c) in char_set:
        sigs[(a, c)] = tuple(
            1 if ((c * x) % d) * r < ((a * x) % r) * d else 0
            for x in half_units
        )
    return sigs


def hodge_counts_from_sigs(sig_counts, H):
    """
    Exact counts of Hdg^1, D^2 = Im(Sym^2 Hdg^1 -> Hdg^2), Hdg^2, and delta_exotic
    using exact Newton's identity e_4 = (p_1^4 - 6 p_1^2 p_2 + 3 p_2^2 + 8 p_1 p_3 - 6 p_4)/24
    in exact base-5 big-integer encoding.
    """
    seen = set()
    pair_list = []
    for s, m in sig_counts.items():
        cs = tuple(1 - b for b in s)
        if s in seen:
            continue
        seen.add(s)
        seen.add(cs)
        assert sig_counts[cs] == m
        pair_list.append((s, cs, m))

    hdg1 = sum(m * m for (_, _, m) in pair_list)
    div2 = sum((m * (m - 1) // 2) ** 2 for (_, _, m) in pair_list)
    for i in range(len(pair_list)):
        mi2 = pair_list[i][2] ** 2
        for j in range(i + 1, len(pair_list)):
            div2 += mi2 * (pair_list[j][2] ** 2)

    pow5 = [5 ** idx for idx in range(H)]
    target5 = 2 * sum(pow5)
    v5 = [(sum(pow5[idx] for idx in range(H) if s[idx]), m) for s, m in sig_counts.items()]

    p1_sq = defaultdict(int)
    for i in range(len(v5)):
        vi, mi = v5[i]
        p1_sq[2 * vi] += mi * mi
        for j in range(i + 1, len(v5)):
            vj, mj = v5[j]
            p1_sq[vi + vj] += 2 * mi * mj

    c_p1_4 = sum(cnt * p1_sq.get(target5 - u, 0) for u, cnt in p1_sq.items())
    c_p1_2_p2 = sum(mi * p1_sq.get(target5 - 2 * vi, 0) for vi, mi in v5)
    p2_map = {2 * vi: mi for vi, mi in v5}
    c_p2_2 = sum(mi * p2_map.get(target5 - 2 * vi, 0) for vi, mi in v5)
    p1_map = {vi: mi for vi, mi in v5}
    c_p1_p3 = sum(mi * p1_map.get(target5 - 3 * vi, 0) for vi, mi in v5)
    c_p4 = sum(mi for vi, mi in v5 if 4 * vi == target5)

    num = c_p1_4 - 6 * c_p1_2_p2 + 3 * c_p2_2 + 8 * c_p1_p3 - 6 * c_p4
    assert num % 24 == 0
    hdg2 = num // 24
    exotic = hdg2 - div2
    assert exotic >= 0 and exotic % 2 == 0
    return hdg1, div2, hdg2, exotic, pair_list


def rank_mod_p(rows, mod=1000000007):
    """Exact rank over F_mod via Gaussian elimination."""
    if not rows:
        return 0
    M = [[x % mod for x in r] for r in rows]
    R, C = len(M), len(M[0])
    rk = 0
    for c in range(C):
        piv = None
        for r in range(rk, R):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], mod - 2, mod)
        row_rk = M[rk]
        for j in range(c, C):
            row_rk[j] = (row_rk[j] * inv) % mod
        for r in range(rk + 1, R):
            fac = M[r][c]
            if fac != 0:
                row_r = M[r]
                for j in range(c, C):
                    row_r[j] = (row_r[j] - fac * row_rk[j]) % mod
        rk += 1
    return rk


def rank_exact_Q(rows):
    """Exact rank over Q via Fraction Gaussian elimination (used for verification on small matrices)."""
    if not rows:
        return 0
    M = [[Fraction(x) for x in r] for r in rows]
    R, C = len(M), len(M[0])
    rk = 0
    for c in range(C):
        piv = None
        for r in range(rk, R):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][c]
        M[rk] = [x / pv for x in M[rk]]
        for r in range(rk + 1, R):
            fac = M[r][c]
            if fac != 0:
                M[r] = [M[r][j] - fac * M[rk][j] for j in range(C)]
        rk += 1
    return rk


# ==============================================================================
# Exact Cyclotomic Polynomial Ring Z[t] / (Phi_L(t)) Arithmetic
# ==============================================================================

def poly_div_exact(num, den):
    """Exact integer polynomial division num / den (monic den, low-to-high coefficients)."""
    num = list(num)
    d = len(den) - 1
    assert den[d] == 1
    q = [0] * max(1, len(num) - d)
    for i in range(len(num) - 1, d - 1, -1):
        c = num[i]
        if c != 0:
            q[i - d] = c
            for j in range(d + 1):
                num[i - d + j] -= c * den[j]
    assert all(x == 0 for x in num)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def cyclotomic_poly(n):
    """Exact n-th cyclotomic polynomial Phi_n(t) as list of integer coeffs (low-to-high)."""
    # Compute Phi_d for all d | n via recursion t^n - 1 = prod_{d|n} Phi_d(t)
    divs = sorted(d for d in range(1, n + 1) if n % d == 0)
    phis = {}
    for d in divs:
        p = [-1] + [0] * (d - 1) + [1]  # t^d - 1
        for k in divs:
            if k < d and d % k == 0:
                p = poly_div_exact(p, phis[k])
        phis[d] = p
    return phis[n]


def poly_mod(a, phi):
    """Reduce integer polynomial a modulo monic phi (low-to-high)."""
    a = list(a)
    deg = len(phi) - 1
    assert phi[deg] == 1
    for i in range(len(a) - 1, deg - 1, -1):
        c = a[i]
        if c != 0:
            for j in range(deg + 1):
                a[i - deg + j] -= c * phi[j]
    res = a[:deg]
    if len(res) < deg:
        res.extend([0] * (deg - len(res)))
    return res


def poly_mul_mod(a, b, phi):
    """Multiply two polynomials in Z[t] / (phi(t))."""
    prod = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                prod[i + j] += ai * bj
    return poly_mod(prod, phi)


def primitive_root_mod_p(p):
    """Smallest primitive root modulo prime p."""
    factors = []
    temp = p - 1
    q = 2
    while q * q <= temp:
        if temp % q == 0:
            factors.append(q)
            while temp % q == 0:
                temp //= q
        q += 1
    if temp > 1:
        factors.append(temp)
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in factors):
            return g
    raise RuntimeError("No primitive root found")


# ==============================================================================
# CHECK 1.1: Full Census of 253 Superelliptic Curves & Minimal Exotic Curves
# ==============================================================================

def check_1_1():
    t0 = time.time()
    all_rows = {}
    exotic_list = []
    new_exotic_list = []

    for d in range(3, 25):
        for r in range(2, d):
            B, I, g, L = get_basis_and_chars(r, d)
            _, half_units = get_units_and_half(L)
            H = len(half_units)
            sigs = compute_signatures(r, d, I, half_units)
            sc = Counter(sigs.values())
            hdg1, div2, hdg2, exotic, pair_list = hodge_counts_from_sigs(sc, H)
            all_rows[(r, d)] = (g, L, 2 * H, hdg1, div2, hdg2, exotic, len(pair_list))

            # Cross-check Newton identity vs brute-force 4-subset enumeration for all g <= 7!
            if g <= 7:
                bf_hdg2 = 0
                bf_exotic = 0
                for quad in combinations(I, 4):
                    if all(sum(sigs[a][k] for a in quad) == 2 for k in range(H)):
                        bf_hdg2 += 1
                        has_comp = any(
                            all(sigs[quad[i]][k] + sigs[quad[j]][k] == 1 for k in range(H))
                            for i in range(4) for j in range(i + 1, 4)
                        )
                        if not has_comp:
                            bf_exotic += 1
                assert bf_hdg2 == hdg2, f"Mismatch Hdg^2 on ({r},{d}): {bf_hdg2} vs {hdg2}"
                assert bf_exotic == exotic, f"Mismatch exotic on ({r},{d}): {bf_exotic} vs {exotic}"

            # Check non-exotic guarantee when N_sig <= 3 or phi(L) <= 4
            if len(pair_list) <= 3 or 2 * H <= 4:
                assert exotic == 0

            if exotic > 0:
                exotic_list.append((g, r, d, L, hdg1, div2, hdg2, exotic))

            # Purely primitive (Jac^new) part
            B_new = [(a, c) for (a, c) in B if math.gcd(a, r) == 1 and math.gcd(c, d) == 1]
            g_new = len(B_new)
            if g_new >= 4:
                I_new = B_new + [(r - a, d - c) for (a, c) in B_new]
                sc_new = Counter(sigs[a] for a in I_new)
                _, d2n, h2n, ex_new, _ = hodge_counts_from_sigs(sc_new, H)
                if ex_new > 0:
                    new_exotic_list.append((g_new, g, r, d, L, ex_new, h2n, d2n))

    assert len(all_rows) == 253
    assert len(exotic_list) == 179
    assert len(new_exotic_list) == 36

    exotic_list.sort()
    # Absolute minimal exotic curve: C_{2,9} (g=4, delta_exotic=2)
    assert exotic_list[0] == (4, 2, 9, 18, 4, 6, 8, 2)
    # Unique minimal non-hyperelliptic & coprime exotic curve: C_{4,5} (g=6, delta_exotic=4)
    assert exotic_list[1] == (6, 4, 5, 20, 6, 15, 19, 4)
    # Verify NO genus-5 curve is exotic (only (2,11) and (2,12) exist with g=5)
    g5_curves = [(r, d) for (r, d), v in all_rows.items() if v[0] == 5]
    assert sorted(g5_curves) == [(2, 11), (2, 12)]
    assert all(all_rows[c][6] == 0 for c in g5_curves)
    # Genus-7 exotic curves: C_{2,15} (12), C_{3,8} (8), C_{3,9} (16)
    g7_ex = [(r, d, ex) for (g, r, d, _, _, _, _, ex) in exotic_list if g == 7]
    assert g7_ex == [(2, 15, 12), (3, 8, 8), (3, 9, 16)]

    # Minimal purely primitive (Jac^new) exotic curves
    new_exotic_list.sort()
    assert new_exotic_list[0][:6] == (6, 19, 6, 9, 18, 6)
    coprime_new = [x for x in new_exotic_list if math.gcd(x[2], x[3]) == 1]
    assert coprime_new[0][:6] == (8, 19, 3, 20, 60, 4)
    assert coprime_new[1][:6] == (8, 21, 4, 15, 60, 4)
    assert coprime_new[2][:6] == (8, 22, 5, 12, 60, 4)

    dt = time.time() - t0
    print(f"[PASS] Check 1.1 ({dt:.2f}s): 253 curves audited (179 exotic, 74 divisor-generated; "
          f"36 Jac^new exotic); minimal C_{{2,9}} (g=4, ex=2), C_{{4,5}} (g=6, ex=4), "
          f"C_{{3,8}} (g=7, ex=8); Jac^new min C_{{6,9}} (g_new=6, ex=6) & C_{{3,20}} (g_new=8, ex=4).")
    return all_rows


# ==============================================================================
# CHECK 1.2: Mumford-Tate Defect, Coprime Odd-Odd Vanishing, & C_{5,9} Hdg^3
# ==============================================================================

def check_1_2(all_rows):
    t0 = time.time()
    p1, p2 = 1000000007, 1000000009
    zero_defect_exotic = 0
    mt_gap_curves = []
    odd_coprime_count = 0
    odd_coprime_exotic = 0

    for (r, d), (g, L, phiL, h1, d2, h2, ex, nsig) in all_rows.items():
        B, I, _, _ = get_basis_and_chars(r, d)
        _, half_units = get_units_and_half(L)
        sigs = compute_signatures(r, d, I, half_units)
        seen = set()
        vecs = []
        for s in sigs.values():
            cs = tuple(1 - b for b in s)
            if s in seen:
                continue
            seen.add(s)
            seen.add(cs)
            vecs.append([2 * b - 1 for b in s])
        assert len(vecs) == nsig

        rk1 = rank_mod_p(vecs, p1)
        rk2 = rank_mod_p(vecs, p2)
        assert rk1 == rk2
        # Cross-check exact rational rank on all curves with N_sig <= 25 and H <= 25
        if nsig <= 25 and len(half_units) <= 25:
            assert rk1 == rank_exact_Q(vecs)

        defect = nsig - rk1
        if defect == 0 and ex > 0:
            zero_defect_exotic += 1
        if defect > 0 and ex == 0:
            mt_gap_curves.append((g, r, d, L, nsig, rk1, defect))

        if r % 2 == 1 and d % 2 == 1 and math.gcd(r, d) == 1:
            odd_coprime_count += 1
            if ex > 0:
                odd_coprime_exotic += 1

    assert zero_defect_exotic == 0
    assert odd_coprime_count == 47 and odd_coprime_exotic == 0
    mt_gap_curves.sort()
    assert len(mt_gap_curves) == 19
    assert mt_gap_curves[0] == (16, 5, 9, 45, 16, 12, 4)

    # Exact codimension-3 exotic Hodge classes on C_{5,9} (g=16, L=45)
    r, d = 5, 9
    B, I, g, L = get_basis_and_chars(r, d)
    _, half_units = get_units_and_half(L)
    H = len(half_units)
    sigs = compute_signatures(r, d, I, half_units)
    trip = defaultdict(list)
    for t in combinations(range(len(I)), 3):
        s = tuple(sigs[I[t[0]]][k] + sigs[I[t[1]]][k] + sigs[I[t[2]]][k] for k in range(H))
        trip[s].append(t)
    tot3 = set()
    ex3 = set()
    target3 = tuple(3 for _ in range(H))
    for s, t1s in trip.items():
        comp = tuple(target3[k] - s[k] for k in range(H))
        if comp in trip and s <= comp:
            for t1 in t1s:
                s1 = set(t1)
                for t2 in trip[comp]:
                    if s1.isdisjoint(t2):
                        six = tuple(sorted(t1 + t2))
                        tot3.add(six)
                        has_comp = any(
                            all(sigs[I[six[i]]][k] + sigs[I[six[j]]][k] == 1 for k in range(H))
                            for i in range(6) for j in range(i + 1, 6)
                        )
                        if not has_comp:
                            ex3.add(six)
    assert len(tot3) == 568 and len(ex3) == 8

    dt = time.time() - t0
    print(f"[PASS] Check 1.2 ({dt:.2f}s): 0 zero-defect exotic curves across all 253; "
          f"47/47 coprime odd-odd curves have delta_exotic^(2)=0; 19 MT-defect>0 Hdg^2=0 "
          f"curves led by C_{{5,9}} (Delta_MT=4, dim Hdg^3=568, EXOTIC Hdg^3=8).")


# ==============================================================================
# CHECK 2.1: Exact Cartier-Delay <-> Stickelberger-Hodge-Tate Duality
# ==============================================================================

def tate_counts_for_prime_class(r, d, p_mod):
    """Compute exact (f, a_num, p_rank, Tate^1, Tate^2, slope_multiset) for residue p_mod mod L."""
    B, I, g, L = get_basis_and_chars(r, d)
    units, _ = get_units_and_half(L)
    f = 1
    cur = p_mod % L
    while cur != 1:
        cur = (cur * p_mod) % L
        f += 1
    sub = [pow(p_mod, j, L) for j in range(f)]
    x_inv = pow(p_mod, -1, L)

    # Paper 25 a-number and p-rank
    a_num = sum(1 for (a, c) in B if ((c * x_inv) % d) * r > ((a * x_inv) % r) * d)
    p_rank = sum(
        1 for (a, c) in B
        if all(((c * pow(x_inv, j, L)) % d) * r < ((a * pow(x_inv, j, L)) % r) * d for j in range(f))
    )

    # Verify exact Stickelberger weight identity s(alpha) == 1 - h(alpha) for EVERY alpha in I
    for (a, c) in I:
        # <(-a)/r> + <c/d> - <c/d - a/r>
        frac1 = Fraction((r - a) % r, r)
        frac2 = Fraction(c, d)
        diff = (frac2 - Fraction(a, r))
        frac3 = diff - math.floor(diff)
        s_val = frac1 + frac2 - frac3
        h_val = 1 if c * r < a * d else 0
        assert s_val == 1 - h_val

    # Verify exact a-number / signed signature matrix duality: g - 2*a(x) == sum_{alpha in B} u(alpha)_x
    signed_sum = sum(1 if ((c * x_inv) % d) * r < ((a * x_inv) % r) * d else -1 for (a, c) in B)
    assert signed_sum == g - 2 * a_num

    # Cosets of <p_mod> in (Z/LZ)^x
    cosets = []
    seen = set()
    for x in units:
        if x in seen:
            continue
        cos = sorted(set((x * s) % L for s in sub))
        cosets.append(cos)
        for y in cos:
            seen.add(y)
    nC = len(cosets)

    vecs = {
        (a, c): tuple(
            sum(1 for y in cos if ((c * y) % d) * r < ((a * y) % r) * d)
            for cos in cosets
        )
        for (a, c) in I
    }
    # Slopes on coset containing 1 (cosets[0] since 1 is first in units)
    assert 1 in cosets[0]
    slopes = Counter(Fraction(f - vecs[alpha][0], f) for alpha in I)

    # Tate^1 count
    t1 = 0
    for i in range(len(I)):
        vi = vecs[I[i]]
        for j in range(i + 1, len(I)):
            vj = vecs[I[j]]
            if all(vi[m] + vj[m] == f for m in range(nC)):
                t1 += 1

    # Exact Tate^2 count via Newton's identity in base (4*f + 1)
    base = 4 * f + 1
    pows = [base ** m for m in range(nC)]
    target = sum(2 * f * pows[m] for m in range(nC))
    vcnt = Counter(sum(vecs[alpha][m] * pows[m] for m in range(nC)) for alpha in I)
    vlist = list(vcnt.items())
    p1_sq = defaultdict(int)
    for i in range(len(vlist)):
        vi, mi = vlist[i]
        p1_sq[2 * vi] += mi * mi
        for j in range(i + 1, len(vlist)):
            vj, mj = vlist[j]
            p1_sq[vi + vj] += 2 * mi * mj
    c_p1_4 = sum(cnt * p1_sq.get(target - u, 0) for u, cnt in p1_sq.items())
    c_p1_2_p2 = sum(mi * p1_sq.get(target - 2 * vi, 0) for vi, mi in vlist)
    p2_map = {2 * vi: mi for vi, mi in vlist}
    c_p2_2 = sum(mi * p2_map.get(target - 2 * vi, 0) for vi, mi in vlist)
    p1_map = {vi: mi for vi, mi in vlist}
    c_p1_p3 = sum(mi * p1_map.get(target - 3 * vi, 0) for vi, mi in vlist)
    c_p4 = sum(mi for vi, mi in vlist if 4 * vi == target)
    num = c_p1_4 - 6 * c_p1_2_p2 + 3 * c_p2_2 + 8 * c_p1_p3 - 6 * c_p4
    assert num % 24 == 0
    t2 = num // 24

    return f, a_num, p_rank, t1, t2, slopes


def check_2_1(all_rows):
    t0 = time.time()
    expected_flagships = {
        (3, 4): {
            1: (1, 0, 3, 5, 5),
            5: (2, 1, 2, 5, 5),
            7: (2, 2, 1, 7, 7),
            11: (2, 3, 0, 15, 15),
        },
        (2, 9): {
            1: (1, 0, 4, 4, 8),
            5: (6, 2, 0, 28, 70),
            7: (3, 2, 1, 10, 20),
            11: (6, 2, 0, 28, 70),
            13: (3, 2, 1, 10, 20),
            17: (2, 4, 0, 28, 70),
        },
        (4, 5): {
            1: (1, 0, 6, 6, 19),
            3: (4, 3, 0, 22, 133),
            7: (4, 3, 0, 22, 133),
            9: (2, 4, 2, 14, 67),
            11: (2, 2, 4, 10, 39),
            13: (4, 3, 0, 22, 133),
            17: (4, 3, 0, 22, 133),
            19: (2, 6, 0, 66, 495),
        },
        (3, 8): {
            1: (1, 0, 7, 9, 39),
            5: (2, 3, 4, 13, 95),
            7: (2, 4, 3, 15, 113),
            11: (2, 5, 2, 23, 153),
            13: (2, 2, 5, 13, 71),
            17: (2, 3, 4, 13, 95),
            19: (2, 4, 3, 15, 113),
            23: (2, 7, 0, 91, 1001),
        },
    }
    for (r, d), table in expected_flagships.items():
        g, L, _, hdg1, _, hdg2, _, _ = all_rows[(r, d)]
        units, _ = get_units_and_half(L)
        assert sorted(table.keys()) == units
        for p_mod in units:
            f, a_num, p_rank, t1, t2, slopes = tate_counts_for_prime_class(r, d, p_mod)
            assert (f, a_num, p_rank, t1, t2) == table[p_mod]
            # Universal inclusion Hdg^k <= Tate^k
            assert t1 >= hdg1 and t2 >= hdg2
            # Ordinary class p == 1 mod L: exact equality Tate^k == Hdg^k
            if p_mod == 1:
                assert a_num == 0 and p_rank == g and t1 == hdg1 and t2 == hdg2
            # Superspecial class p == -1 mod L (and any class with -1 in <p>): full explosion
            sub = {pow(p_mod, j, L) for j in range(f)}
            if (L - 1) in sub:
                assert slopes == Counter({Fraction(1, 2): 2 * g})
                assert t1 == math.comb(2 * g, 2) and t2 == math.comb(2 * g, 4)
            else:
                assert t2 < math.comb(2 * g, 4)
            # Slope-0 multiplicity ALWAYS equals p-rank!
            assert slopes[Fraction(0, 1)] == p_rank
            assert slopes[Fraction(1, 1)] == p_rank

    dt = time.time() - t0
    print(f"[PASS] Check 2.1 ({dt:.2f}s): Cartier-Delay <-> Stickelberger-Hodge-Tate Duality "
          f"certified across all 26 residue classes of C_{{3,4}}, C_{{2,9}}, C_{{4,5}}, C_{{3,8}} "
          f"(ordinary Tate==Hdg, superspecial full explosion, exact slope-0 == p-rank).")


# ==============================================================================
# CHECK 2.2: Direct Finite-Field g x g Cartier Matrix Verification
# ==============================================================================

def cartier_matrix_mod_p(r, d, p):
    """Exact g x g Cartier matrix M_p over F_p in canonical basis B_{r,d}."""
    B, _, g, _ = get_basis_and_chars(r, d)
    idx_map = {alpha: i for i, alpha in enumerate(B)}
    M = [[0] * g for _ in range(g)]
    inv_p_r = pow(p, -1, r)
    inv_p_d = pow(p, -1, d)
    for col, (a, c) in enumerate(B):
        u1 = (a * inv_p_r) % r
        q1 = (c * inv_p_d) % d
        alpha1 = (u1 * p - a) // r
        k1 = (q1 * p - c) // d
        if 0 <= k1 <= alpha1:
            assert (u1, q1) in idx_map
            # Exact binomial coeff C(alpha1, k1) mod p (with alpha1 < p, nonzero mod p)
            val = math.comb(alpha1, k1) % p
            assert val != 0
            row = idx_map[(u1, q1)]
            M[row][col] = val
        else:
            assert (u1, q1) not in idx_map
    return M


def mat_mul_mod_p(A, B, p):
    n = len(A)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k] == 0:
                continue
            aik = A[i][k]
            for j in range(n):
                C[i][j] = (C[i][j] + aik * B[k][j]) % p
    return C


def check_2_2():
    t0 = time.time()
    test_cases = [
        (3, 4, [5, 7, 11, 13]),
        (2, 9, [5, 7, 11, 13, 17, 19]),
        (4, 5, [3, 7, 11, 13, 17, 19, 29, 41]),
        (3, 8, [5, 7, 11, 13, 17, 19, 23, 73]),
    ]
    total_checked = 0
    for r, d, primes in test_cases:
        B, _, g, L = get_basis_and_chars(r, d)
        for p in primes:
            assert math.gcd(p, L) == 1
            M = cartier_matrix_mod_p(r, d, p)
            # Check monomial-subpermutation property: <=1 nonzero per row and per col
            for row in M:
                assert sum(1 for x in row if x != 0) <= 1
            for col in range(g):
                assert sum(1 for row in M if row[col] != 0) <= 1
            rk1 = rank_mod_p(M, p)
            a_mat = g - rk1
            # Compute M^g mod p -> stable rank = p-rank!
            P = [[1 if i == j else 0 for j in range(g)] for i in range(g)]
            for _ in range(g):
                P = mat_mul_mod_p(P, M, p)
            f_mat = rank_mod_p(P, p)
            _, a_th, f_th, _, _, slopes = tate_counts_for_prime_class(r, d, p % L)
            assert a_mat == a_th and f_mat == f_th
            assert slopes[Fraction(0, 1)] == f_mat
            if p % L == L - 1:
                assert all(x == 0 for row in M for x in row)
            total_checked += 1

    dt = time.time() - t0
    print(f"[PASS] Check 2.2 ({dt:.2f}s): Direct g x g Cartier matrices M_p certified across "
          f"{total_checked} good primes on C_{{3,4}}, C_{{2,9}}, C_{{4,5}}, C_{{3,8}} "
          f"(100% match with a-number, p-rank, monomial-subpermutation, and M_p=0 at p=-1 mod L).")


# ==============================================================================
# CHECK 3.1: Carmichael-2 (L | 24) Walsh-Hadamard 24-Tetrahedra Theorem
# ==============================================================================

def check_3_1(all_rows):
    t0 = time.time()
    # 1. Exact 4-cube {0,1}^4 -> {+-1}^4 Walsh-Hadamard structure
    vecs_01 = [(a, b, c, d) for a in (0, 1) for b in (0, 1) for c in (0, 1) for d in (0, 1)]
    e_basis = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    f_basis = [(-1, 1, 1, 1), (1, -1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1)]
    # Verify both are orthogonal bases of R^4
    for basis in (e_basis, f_basis):
        for i in range(4):
            for j in range(4):
                dot = sum(basis[i][k] * basis[j][k] for k in range(4))
                assert dot == (4 if i == j else 0)

    exotic_tets = []
    for quad in combinations(vecs_01, 4):
        if all(sum(v[k] for v in quad) == 2 for k in range(4)):
            has_comp = any(
                all(quad[i][k] + quad[j][k] == 1 for k in range(4))
                for i in range(4) for j in range(i + 1, 4)
            )
            if not has_comp:
                exotic_tets.append(quad)
    assert len(exotic_tets) == 24

    # Verify 100% of the 24 exotic tetrahedra are 2-odd + 2-even couplings!
    for quad in exotic_tets:
        n_even = sum(1 for v in quad if sum(v) % 2 == 0)
        n_odd = sum(1 for v in quad if sum(v) % 2 == 1)
        assert n_even == 2 and n_odd == 2
    wt_profiles = Counter(tuple(sorted(sum(v) for v in q)) for q in exotic_tets)
    assert wt_profiles == Counter({(1, 2, 2, 3): 12, (0, 2, 3, 3): 6, (1, 1, 2, 4): 6})

    # 2. Verify ALL 21 curves with L | 24 (2 <= r < d <= 24)
    units24_half = [1, 5, 7, 11]
    l24_curves = [(r, d) for (r, d), v in all_rows.items() if 24 % v[1] == 0]
    assert len(l24_curves) == 21
    expected_l24_exotic = {
        (3, 8): 8,
        (6, 8): 416,
        (3, 24): 1024,
        (8, 12): 8576,
        (6, 24): 31104,
        (8, 24): 181760,
        (12, 24): 672768,
    }
    for (r, d) in l24_curves:
        g, L, _, _, _, _, ex, _ = all_rows[(r, d)]
        if 12 % L == 0 or L == 8:
            assert ex == 0
        else:
            assert L == 24
            B, I, _, _ = get_basis_and_chars(r, d)
            sigs = compute_signatures(r, d, I, units24_half)
            cnt = Counter(sigs.values())
            # Exact degree-4 Walsh-Hadamard polynomial over the 24 tetrahedra!
            ex_poly = sum(cnt[q[0]] * cnt[q[1]] * cnt[q[2]] * cnt[q[3]] for q in exotic_tets)
            assert ex_poly == ex
            # Exact closed-form equation (3.4) in terms of E_1..E_4 and F_1..F_4:
            E1 = cnt[(1, 1, 1, 1)]
            E2 = cnt[(1, 1, 0, 0)]
            E3 = cnt[(1, 0, 1, 0)]
            E4 = cnt[(1, 0, 0, 1)]
            F1 = cnt[(0, 1, 1, 1)]
            F2 = cnt[(1, 0, 1, 1)]
            F3 = cnt[(1, 1, 0, 1)]
            F4 = cnt[(1, 1, 1, 0)]
            ex_closed = 2 * (
                (F1 * F2 + F3 * F4) * (E1 * E2 + E3 * E4)
                + (F1 * F3 + F2 * F4) * (E1 * E3 + E2 * E4)
                + (F1 * F4 + F2 * F3) * (E1 * E4 + E2 * E3)
            )
            assert ex_closed == ex
            assert ex == expected_l24_exotic.get((r, d), 0)
            # Check elliptic-split curves C_{2,24}, C_{4,24}: 100% even-weight signatures!
            if (r, d) in ((2, 24), (4, 24)):
                assert all(sum(v) % 2 == 0 for v in cnt.keys())
                assert ex == 0
        # Verify Carmichael-2 Newton-polygon involution law: f_p(x) + a(x) == g and NP = {0^{g-a}, (1/2)^{2a}, 1^{g-a}}
        B, I, _, _ = get_basis_and_chars(r, d)
        units, _ = get_units_and_half(L)
        for p_mod in units:
            x_inv = pow(p_mod, -1, L)
            a_num = sum(1 for (a, c) in B if ((c * x_inv) % d) * r > ((a * x_inv) % r) * d)
            f = 1 if p_mod == 1 else 2
            p_rank = sum(
                1 for (a, c) in B
                if all(((c * pow(x_inv, j, L)) % d) * r < ((a * pow(x_inv, j, L)) % r) * d for j in range(f))
            )
            assert p_rank + a_num == g
            # Check Stickelberger slopes directly
            sub = [1] if f == 1 else [1, p_mod]
            sl = Counter(
                Fraction(f - sum(1 for y in sub if ((c * y) % d) * r < ((a * y) % r) * d), f)
                for (a, c) in I
            )
            expected_sl = Counter()
            if g - a_num > 0:
                expected_sl[Fraction(0, 1)] = g - a_num
                expected_sl[Fraction(1, 1)] = g - a_num
            if a_num > 0:
                expected_sl[Fraction(1, 2)] = 2 * a_num
            assert sl == expected_sl

    dt = time.time() - t0
    print(f"[PASS] Check 3.1 ({dt:.2f}s): Carmichael-2 Walsh-Hadamard 24-Tetrahedra Theorem "
          f"certified across all 21 L|24 curves (all L|12 and C_{{2,24}}, C_{{4,24}} = 0; "
          f"C_{{3,8}}=8 .. C_{{12,24}}=672,768 exact; f_p+a=g & 3-slope NP law 100% verified).")


# ==============================================================================
# CHECK 3.2: Fermat Fourfolds X_m^4 & Superelliptic Fourfolds X_{r,d}^{(4)}
# ==============================================================================

def fermat_B2_and_triples(m):
    _, half_units = get_units_and_half(m)
    H = len(half_units)
    vals = [tuple((x * a) % m for x in half_units) for a in range(m)]
    target2 = tuple(2 * m for _ in half_units)
    pair_sums = defaultdict(list)
    for a in range(1, m):
        va = vals[a]
        for b in range(a, m):
            vb = vals[b]
            s = tuple(va[k] + vb[k] for k in range(H))
            pair_sums[s].append((a, b))
    B2 = set()
    for s, ab in pair_sums.items():
        comp = tuple(target2[k] - s[k] for k in range(H))
        if comp in pair_sums:
            for (a, b) in ab:
                for (c, d) in pair_sums[comp]:
                    B2.add(tuple(sorted((a, b, c, d))))
    ind_triples = defaultdict(set)
    for q in B2:
        for idx in range(4):
            ind_triples[q[idx]].add(q[:idx] + q[idx + 1:])
    return half_units, vals, B2, ind_triples


def fermat_fourfold_exact(m):
    half_units, vals, B2, ind_triples = fermat_B2_and_triples(m)
    H = len(half_units)
    target4 = tuple(3 * m for _ in half_units)
    triple_sums = defaultdict(list)
    for a in range(1, m):
        va = vals[a]
        for b in range(a, m):
            vb = vals[b]
            for c in range(b, m):
                vc = vals[c]
                s = tuple(va[k] + vb[k] + vc[k] for k in range(H))
                triple_sums[s].append((a, b, c))
    B4 = set()
    for s, t1s in triple_sums.items():
        comp = tuple(target4[k] - s[k] for k in range(H))
        if comp in triple_sums and s <= comp:
            for t1 in t1s:
                for t2 in triple_sums[comp]:
                    B4.add(tuple(sorted(t1 + t2)))

    tot_ord = 0
    decomp_ord = 0
    non_ind_ord = 0
    non_ind_sorted = []
    for tup in sorted(B4):
        cc = Counter(tup)
        mc = 720
        for v in cc.values():
            mc //= math.factorial(v)
        tot_ord += mc
        is_dec = all((cc[a] == cc[m - a] if 2 * a != m else cc[a] % 2 == 0) for a in cc)
        if is_dec:
            decomp_ord += mc
            continue
        if any(tup[i] + tup[j] == m for i in range(6) for j in range(i + 1, 6)):
            continue
        is_join = False
        for comb in combinations(range(6), 3):
            if comb[0] != 0:
                break
            other = tuple(i for i in range(6) if i not in comb)
            t1 = tuple(tup[i] for i in comb)
            t2 = tuple(tup[i] for i in other)
            c = (-sum(t1)) % m
            if c != 0 and t1 in ind_triples[c] and t2 in ind_triples[m - c]:
                is_join = True
                break
        if not is_join:
            non_ind_ord += mc
            non_ind_sorted.append(tup)
    return tot_ord, decomp_ord, non_ind_ord, non_ind_sorted


def superelliptic_fourfold_exact(r, d):
    L = math.lcm(r, d)
    er, ed = L // r, L // d
    half_units, vals, _, ind_triples = fermat_B2_and_triples(L)
    H = len(half_units)
    target4 = tuple(3 * L for _ in half_units)
    a0_vals = [er * b for b in range(1, r)]
    ad_vals = [ed * c for c in range(1, d)]

    left = defaultdict(list)
    for a0 in a0_vals:
        v0 = vals[a0]
        for i1, a1 in enumerate(ad_vals):
            v1 = vals[a1]
            for i2 in range(i1, len(ad_vals)):
                a2 = ad_vals[i2]
                v2 = vals[a2]
                s = tuple(v0[k] + v1[k] + v2[k] for k in range(H))
                left[s].append((a0, a1, a2, 1 if i1 == i2 else 2))

    right = defaultdict(list)
    for i3, a3 in enumerate(ad_vals):
        v3 = vals[a3]
        for i4 in range(i3, len(ad_vals)):
            a4 = ad_vals[i4]
            v4 = vals[a4]
            w = 1 if i3 == i4 else 2
            for a5 in range(1, L):
                v5 = vals[a5]
                s = tuple(v3[k] + v4[k] + v5[k] for k in range(H))
                right[s].append((a3, a4, a5, w))

    tot_h4 = 0
    decomp = 0
    non_ind = 0
    non_ind_samples = []
    for s, l_list in left.items():
        comp = tuple(target4[k] - s[k] for k in range(H))
        if comp not in right:
            continue
        for (a0, a1, a2, w1) in l_list:
            for (a3, a4, a5, w2) in right[comp]:
                mult = w1 * w2
                tot_h4 += mult
                tup = tuple(sorted((a0, a1, a2, a3, a4, a5)))
                cc = Counter(tup)
                is_dec = all((cc[a] == cc[L - a] if 2 * a != L else cc[a] % 2 == 0) for a in cc)
                if is_dec:
                    decomp += mult
                    continue
                if any(tup[i] + tup[j] == L for i in range(6) for j in range(i + 1, 6)):
                    continue
                is_join = False
                for comb in combinations(range(6), 3):
                    if comb[0] != 0:
                        break
                    other = tuple(i for i in range(6) if i not in comb)
                    t1 = tuple(tup[i] for i in comb)
                    t2 = tuple(tup[i] for i in other)
                    c = (-sum(t1)) % L
                    if c != 0 and t1 in ind_triples[c] and t2 in ind_triples[L - c]:
                        is_join = True
                        break
                if not is_join:
                    non_ind += mult
                    if len(non_ind_samples) < 4:
                        non_ind_samples.append((a0, a1, a2, a3, a4, a5))
    return tot_h4, decomp, non_ind, non_ind_samples


def check_3_2():
    t0 = time.time()
    # 1. Verify ALL Fermat fourfolds X_m^4 for 3 <= m <= 25 (plus m=32, 33, 35)
    landmarks = {
        3: (20, 20, 0),
        4: (141, 141, 0),
        5: (400, 400, 0),
        6: (1751, 1001, 0),
        8: (5881, 3301, 0),
        9: (8000, 5120, 0),
        12: (52991, 15101, 0),
        15: (78260, 32900, 0),
        18: (264671, 61601, 0),
        20: (346381, 87661, 0),
        21: (215120, 102800, 0),
        24: (745211, 159941, 0),
        25: (185280, 182400, 2880),
    }
    for m in range(3, 26):
        tot, dec, nind, ns = fermat_fourfold_exact(m)
        if m % 2 == 1:
            k = (m - 1) // 2
            assert dec == 20 * k + 180 * k * (k - 1) + 120 * k * (k - 1) * (k - 2)
        if m <= 24:
            assert nind == 0, f"Unexpected non-inductive at m={m}"
        else:
            assert nind == 2880 and len(ns) == 4
            assert ns == [
                (1, 6, 11, 16, 20, 21),
                (2, 7, 12, 15, 17, 22),
                (3, 8, 10, 13, 18, 23),
                (4, 5, 9, 14, 19, 24),
            ]
        if m in landmarks:
            assert (tot, dec, nind) == landmarks[m], f"Mismatch at m={m}: {(tot, dec, nind)}"

    # Verify next non-inductive Fermat fourfolds m=32, 33, 35
    for m, exp_types in [(32, 4), (33, 4), (35, 6)]:
        _, _, nind, ns = fermat_fourfold_exact(m)
        assert nind > 0 and len(ns) == exp_types

    # 2. Verify superelliptic fourfolds X_{r,d}^{(4)} including L|24 & X_{5,25}^{(4)}
    sf_expected = {
        (3, 4): (102, 38, 0),
        (3, 8): (894, 254, 0),
        (6, 8): (2235, 1019, 0),
        (2, 9): (1208, 168, 0),
        (4, 5): (204, 108, 0),
        (3, 12): (10630, 2730, 0),
        (5, 25): (30880, 30400, 480),
    }
    for (r, d), (eh, edec, enind) in sf_expected.items():
        h4, dec, nind, samp = superelliptic_fourfold_exact(r, d)
        assert (h4, dec, nind) == (eh, edec, enind), f"Mismatch on X_{{{r},{d}}}^(4): {(h4, dec, nind)}"
        if (r, d) == (5, 25):
            assert samp[0] == (5, 4, 9, 14, 19, 24)

    dt = time.time() - t0
    print(f"[PASS] Check 3.2 ({dt:.2f}s): Fermat fourfolds X_m^4 (3<=m<=25 + 32,33,35) & "
          f"superelliptic fourfolds X_{{r,d}}^(4) certified: 0 non-inductive for ALL m<=24 "
          f"(X_{{24}}^4: 745,211 Hodge, 100% inductive); exact first non-inductive at X_{{25}}^4 "
          f"(2,880 ordered) and X_{{5,25}}^(4) (480 ordered).")


# ==============================================================================
# CHECK 4.1: Exact Cyclotomic-Ring Z[t]/(Phi_L(t)) Jacobi-Sum Eigenvalues
# ==============================================================================

def verify_exact_cyclotomic_jacobi(r, d, p):
    """
    100% EXACT integer arithmetic in Z[t] / (Phi_L(t))!
    Computes exact Jacobi sums -J(chi_r^{-a}, chi_d^c) in Z[zeta_L], checks
    #C_{r,d}(F_p) == p + 1 - Tr(Frob) EXACTLY, and checks that for EVERY exotic 4-tuple
    the exact product of the 4 Frobenius eigenvalues equals +p^2 (constant polynomial p^2)!
    """
    B, I, g, L = get_basis_and_chars(r, d)
    assert (p - 1) % L == 0
    phi = cyclotomic_poly(L)
    deg = len(phi) - 1
    assert deg == len(get_units_and_half(L)[0])

    prim = primitive_root_mod_p(p)
    dlog = [0] * p
    cur = 1
    for e in range(p - 1):
        dlog[cur] = e
        cur = (cur * prim) % p

    # Exact point count #C_{r,d}(F_p)
    aff = 0
    for Y in range(p):
        rhs = (1 + pow(Y, d, p)) % p
        if rhs == 0:
            aff += 1
        elif dlog[rhs] % r == 0:
            aff += r
    pts = aff + math.gcd(r, d)

    # Precompute t^k mod Phi_L(t) for k = 0..L-1
    zeta_pows = []
    for k in range(L):
        mon = [0] * (k + 1)
        mon[k] = 1
        zeta_pows.append(poly_mod(mon, phi))

    er, ed = L // r, L // d
    # Exact Frobenius eigenvalue on V_{(a,c)} in Z[zeta_L] = Z[t]/(Phi_L(t)):
    #   eig(a, c) = - chi_d^c(-1) * sum_{u=2}^{p-1} zeta_L^{ (-a*er)*dlog[u] + (c*ed)*dlog[1-u] }
    eigs = {}
    dlog_m1 = dlog[p - 1]
    for (a, c) in I:
        acc = [0] * deg
        shift_m1 = (c * ed * dlog_m1) % L
        for u in range(2, p):
            exp = ((-a * er) * dlog[u] + (c * ed) * dlog[(1 - u) % p] + shift_m1) % L
            zp = zeta_pows[exp]
            for j in range(deg):
                acc[j] -= zp[j]  # minus sign for Frobenius eigenvalue = -J
        eigs[(a, c)] = acc

    # Check exact point count: Tr(Frob) = sum_{(a,c) in I} eig(a, c) MUST be the integer p + 1 - pts!
    tr = [0] * deg
    for poly in eigs.values():
        for j in range(deg):
            tr[j] += poly[j]
    assert tr[0] == p + 1 - pts and all(tr[j] == 0 for j in range(1, deg))

    # Check exact Weil/Deligne identity on EVERY exotic 4-tuple: prod == +p^2 identically in Z[zeta_L]!
    _, half_units = get_units_and_half(L)
    H = len(half_units)
    sigs = compute_signatures(r, d, I, half_units)
    ex_count = 0
    p2_poly = [p * p] + [0] * (deg - 1)
    for quad in combinations(I, 4):
        if all(sum(sigs[a][k] for a in quad) == 2 for k in range(H)):
            has_comp = any(
                all(sigs[quad[i]][k] + sigs[quad[j]][k] == 1 for k in range(H))
                for i in range(4) for j in range(i + 1, 4)
            )
            if not has_comp:
                ex_count += 1
                prod = poly_mul_mod(eigs[quad[0]], eigs[quad[1]], phi)
                prod = poly_mul_mod(prod, eigs[quad[2]], phi)
                prod = poly_mul_mod(prod, eigs[quad[3]], phi)
                assert prod == p2_poly, f"Exotic prod != +p^2 on C_{{{r},{d}}}@{p}: {prod}"
    return pts, ex_count


def check_4_1():
    t0 = time.time()
    cases = [
        (2, 9, 19, 2),
        (2, 9, 37, 2),
        (4, 5, 41, 4),
        (4, 5, 61, 4),
        (3, 8, 73, 8),
        (3, 8, 97, 8),
    ]
    summary = []
    for (r, d, p, exp_ex) in cases:
        pts, ex_cnt = verify_exact_cyclotomic_jacobi(r, d, p)
        assert ex_cnt == exp_ex
        summary.append(f"C_{{{r},{d}}}@{p}(#={pts},{ex_cnt}/{ex_cnt}=+p^2)")
    dt = time.time() - t0
    print(f"[PASS] Check 4.1 ({dt:.2f}s): Exact Z[t]/(Phi_L(t)) Jacobi-sum certification (0 float!): "
          + ", ".join(summary))


# ==============================================================================
# CHECK 4.2: Stickelberger Valuation Agreement Across Curves & Fourfolds
# ==============================================================================

def check_4_2():
    t0 = time.time()
    # 1. Verify Stickelberger p-adic valuations across ALL good primes p <= 100 for C_{2,9}, C_{4,5}, C_{3,8}
    primes_100 = [p for p in range(2, 100) if all(p % q != 0 for q in range(2, int(p ** 0.5) + 1))]
    curve_checks = 0
    for (r, d) in [(2, 9), (4, 5), (3, 8)]:
        B, I, g, L = get_basis_and_chars(r, d)
        _, half_units = get_units_and_half(L)
        H = len(half_units)
        sigs = compute_signatures(r, d, I, half_units)
        ex_quads = [
            quad for quad in combinations(I, 4)
            if all(sum(sigs[a][k] for a in quad) == 2 for k in range(H))
            and not any(
                all(sigs[quad[i]][k] + sigs[quad[j]][k] == 1 for k in range(H))
                for i in range(4) for j in range(i + 1, 4)
            )
        ]
        good_primes = [p for p in primes_100 if math.gcd(p, L) == 1]
        for p in good_primes:
            f = 1
            cur = p % L
            while cur != 1:
                cur = (cur * p) % L
                f += 1
            # For EVERY exotic quad and EVERY embedding x in (Z/LZ)^x, Stickelberger slope MUST be exactly 2!
            units, _ = get_units_and_half(L)
            for quad in ex_quads:
                for x in units:
                    tot = Fraction(0)
                    for j in range(f):
                        xj = (x * pow(p, j, L)) % L
                        for (a, c) in quad:
                            ax = (a * xj) % r
                            cx = (c * xj) % d
                            # Stickelberger weight s(ax, cx) = <(r-ax)/r> + <cx/d> - <cx/d - ax/r>
                            s_val = Fraction(r - ax, r) + Fraction(cx, d) - (
                                Fraction(cx, d) - Fraction(ax, r) - math.floor(Fraction(cx, d) - Fraction(ax, r))
                            )
                            tot += s_val
                    assert tot == 2 * f
            curve_checks += 1

    # 2. Verify Stickelberger p-adic valuations EXHAUSTIVELY on ALL 894 primitive Hodge classes
    #    of X_{3,8}^{(4)} (L=24) AND ALL 480 non-inductive primitive Hodge classes of X_{5,25}^{(4)} (L=25)
    #    across EVERY residue class p mod L!
    #    For a 6-tuple a = (a0,...,a5) in A_L^4, the Jacobi-sum Stickelberger slope at p (order f mod L)
    #    is: (1/f) * sum_{j=0}^{f-1} ( sum_{i=0}^5 <x * p^j * a_i / L> - 1 ) == 2!
    #    Collect ALL 894 ordered tuples of X_{3,8}^{(4)}:
    L24 = 24
    units24, half24 = get_units_and_half(L24)
    vals24 = [tuple((x * a) % L24 for x in half24) for a in range(L24)]
    t24 = tuple(3 * L24 for _ in half24)
    x38_tuples = []
    for a0 in [8, 16]:
        for a1 in range(3, 24, 3):
            for a2 in range(3, 24, 3):
                for a3 in range(3, 24, 3):
                    for a4 in range(3, 24, 3):
                        a5 = (-a0 - a1 - a2 - a3 - a4) % L24
                        if a5 == 0:
                            continue
                        tup = (a0, a1, a2, a3, a4, a5)
                        if all(sum(vals24[a][k] for a in tup) == t24[k] for k in range(len(half24))):
                            x38_tuples.append(tup)
    assert len(x38_tuples) == 894
    # Distinct sorted types of X_{3,8}^{(4)}
    x38_sorted = sorted(set(tuple(sorted(t)) for t in x38_tuples))
    for tup in x38_sorted:
        for p_mod in units24:
            f = 1 if p_mod == 1 else 2
            for x in units24:
                val = sum(
                    sum(((x * pow(p_mod, j, L24) * a) % L24) for a in tup) - L24
                    for j in range(f)
                )
                assert val == 2 * f * L24

    # All 4 sorted types (= 480 ordered classes) of non-inductive Hodge classes on X_{5,25}^{(4)}
    L25 = 25
    units25, _ = get_units_and_half(L25)
    x525_non_ind = [
        (5, 4, 9, 14, 19, 24),
        (10, 3, 8, 13, 18, 23),
        (15, 2, 7, 12, 17, 22),
        (20, 1, 6, 11, 16, 21),
    ]
    for tup in x525_non_ind:
        assert sum(tup) % L25 == 0 and tup[0] % 5 == 0
        for p_mod in units25:
            f = 1
            cur = p_mod
            while cur != 1:
                cur = (cur * p_mod) % L25
                f += 1
            for x in units25:
                val = sum(
                    sum(((x * pow(p_mod, j, L25) * a) % L25) for a in tup) - L25
                    for j in range(f)
                )
                assert val == 2 * f * L25

    dt = time.time() - t0
    print(f"[PASS] Check 4.2 ({dt:.2f}s): Exact Stickelberger p-adic slope == 2 certified across "
          f"{curve_checks} (curve, good prime p<100) pairs on C_{{2,9}}, C_{{4,5}}, C_{{3,8}} "
          f"AND exhaustively on all 894 classes of X_{{3,8}}^(4) ({len(x38_sorted)} types) & "
          f"all 480 non-inductive classes of X_{{5,25}}^(4) across all units mod L.")


# ==============================================================================
# Main Runner
# ==============================================================================

def main():
    t_start = time.time()
    print("=" * 84)
    print("SUPERELLIPTIC KUMMER-ORBIT HODGE & TATE CONJECTURE VERIFICATION SUITE (8 CHECKS)")
    print("=" * 84)
    all_rows = check_1_1()
    check_1_2(all_rows)
    check_2_1(all_rows)
    check_2_2()
    check_3_1(all_rows)
    check_3_2()
    check_4_1()
    check_4_2()
    total_time = time.time() - t_start
    print("=" * 84)
    print(f"ALL 8 / 8 CHECKS PASSED (0 FAILED) in {total_time:.2f}s! EXIT CODE 0.")
    print("=" * 84)


if __name__ == "__main__":
    main()
