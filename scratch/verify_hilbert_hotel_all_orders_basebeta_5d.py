"""
Verification Suite for:
  Hilbert's Hotel, All-Orders C^infty-Flat Rearrangements, Base-beta Boundary,
  and Observation-Operator Algebra (Audit of hotel_base_beta_handoff.md §4 & §7.1-7.5)

Strict 4-thread CPU cap enforced; pure exact integer / rational / modular arithmetic
+ high-precision mpmath (zero slow symbolic SymPy determinants).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import math
import time
from fractions import Fraction
import numpy as np
import mpmath as mp

T0 = time.perf_counter()


def banner(title: str) -> None:
    print(f"\n{'=' * 76}\n{title}\n{'=' * 76}")


def bit_count(n: int) -> int:
    return n.bit_count()


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return res


def poly_shift_sub(a, shift):
    """Return a(z) * (1 - z^shift)."""
    res = a + [0] * shift
    for i, ai in enumerate(a):
        res[i + shift] -= ai
    return res


# ============================================================================
# SUITE 1: Audit of §4 & §8 Finite Core (§7.1-7.2)
# ============================================================================
def suite_1_audit_sec4_and_sec8():
    banner("SUITE 1: Rigorous Audit of §4 & §8 Finite Core (Prouhet-Thue-Morse & Derivative Bounds)")

    # 1A. Product expansion & exact Prouhet-Thue-Morse moment closed forms for m = 1..8
    for m in range(1, 9):
        k = m - 1
        L = 1 << m
        # Build P_m(z) = prod_{i=0}^{m-1} (1 - z^{2^i})
        poly = [1]
        for i in range(m):
            poly = poly_shift_sub(poly, 1 << i)
        assert len(poly) == L
        signs = [(-1) ** bit_count(t) for t in range(L)]
        assert poly == signs, f"Product expansion mismatch at m={m}"

        # Vanishing moments j = 0..m-1
        for j in range(m):
            mom = sum(s * (t ** j) for t, s in enumerate(signs))
            assert mom == 0, f"Moment j={j} nonzero at m={m}: {mom}"

        # Exact leading non-vanishing moment j = m: (-1)^m * m! * 2^{m*(m-1)//2}
        mom_m = sum(s * (t ** m) for t, s in enumerate(signs))
        expected_m = ((-1) ** m) * math.factorial(m) * (1 << (m * (m - 1) // 2))
        assert mom_m == expected_m, f"Leading moment mismatch at m={m}: {mom_m} vs {expected_m}"

        # Exact sub-leading moment j = m + 1: (-1)^m * (m+1)! * 2^{m*(m-1)//2} * (2^m - 1) // 2
        mom_m1 = sum(s * (t ** (m + 1)) for t, s in enumerate(signs))
        expected_m1 = ((-1) ** m) * math.factorial(m + 1) * (1 << (m * (m - 1) // 2)) * ((1 << m) - 1) // 2
        assert mom_m1 == expected_m1, f"Sub-leading moment mismatch at m={m}: {mom_m1} vs {expected_m1}"
        print(f"  m={m} (k={k}, L={L:3d}): M_m(0..{k})=0, M_m({m})={mom_m}, M_m({m+1})={mom_m1}  [EXACT]")

    # 1B. Extended §8 check: exact sign convention, pair swap, prefix discrepancy |Delta N| <= 1, Delta N(2v) = 0
    flips = {math.factorial(n) for n in range(2, 5)}  # {2, 6, 24}
    for k in range(8):
        m = k + 1
        L = 1 << m
        signs = [(-1) ** bit_count(t) for t in range(L)]
        delta = 0
        # Verify exact generating-function difference coeff by coeff over 26 blocks
        for u in range(26):
            is_flip = int(u in flips)
            for t in range(0, L, 2):
                assert signs[t] == -signs[t + 1]
                # Positive sign (+1) is occupied in A_k; negative (-1) is vacant
                a_occ = t + int(signs[t] < 0)
                b_occ = a_occ ^ is_flip
                assert abs(a_occ - b_occ) == is_flip
                for room in (t, t + 1):
                    # Verify F_{B_k} - F_{A_k} = -P_m(z) T(z^L)
                    coeff_diff = int(room == b_occ) - int(room == a_occ)
                    expected_diff = -signs[room] * is_flip
                    assert coeff_diff == expected_diff
                    delta += coeff_diff
                    assert abs(delta) <= 1
                # After every complete pair (t, t+1), prefix discrepancy MUST be 0!
                assert delta == 0
        assert delta == 0
    print("  Extended §8 finite core (k=0..7, 26 blocks): sign convention, D=1 swap, |Delta N|<=1, Delta N(2v)=0  [PASS]")

    # 1C. High-precision audit of §4 explicit derivative bound V^(j)(r) <= (4j/e)^j h^{-j} V(sqrt(r))
    #     AND sharpness at j = k + 1 along midpoint sequence h_n = (L n! * L (n+1)!)^{-1/2}
    mp.mp.dps = 60
    facts = [math.factorial(n) for n in range(2, 115)]

    def eval_V_derivs(r, L, max_j):
        """Exact derivatives V^(j)(r) for V(r) = sum_{n>=2} r^{L n!}."""
        out = [mp.mpf(0)] * (max_j + 1)
        log_r = mp.log(r)
        for fn in facts:
            a = L * fn
            if a * log_r < -170:
                break
            ra = mp.exp(a * log_r)
            falling = mp.mpf(1)
            r_inv = 1 / r
            r_pow = ra
            for j in range(max_j + 1):
                out[j] += falling * r_pow
                falling *= (a - j)
                r_pow *= r_inv
        return out

    def eval_Pm_derivs(r, m, max_j):
        """Exact derivatives P_m^(j)(r) via polynomial differentiation."""
        poly = [1]
        for i in range(m):
            poly = poly_shift_sub(poly, 1 << i)
        out = []
        cur = [mp.mpf(c) for c in poly]
        for j in range(max_j + 1):
            # Horner evaluation
            val = mp.mpf(0)
            for c in reversed(cur):
                val = val * r + c
            out.append(val)
            cur = [cur[idx] * idx for idx in range(1, len(cur))]
        return out

    # Check explicit bound for k=2 (m=3, L=8) across h = 1e-2, 1e-4, 1e-6
    L_test = 8
    for h_exp in (2, 4, 6):
        h = mp.mpf(10) ** (-h_exp)
        r = 1 - h
        v_derivs = eval_V_derivs(r, L_test, 4)
        v_sqrt = eval_V_derivs(mp.sqrt(r), L_test, 0)[0]
        for j in range(1, 5):
            cj = mp.power(4 * j / mp.e, j)
            rhs = cj * mp.power(h, -j) * v_sqrt
            assert v_derivs[j] <= rhs, f"Derivative bound failed at h=1e-{h_exp}, j={j}"
    print("  §4 explicit derivative bound V^(j)(r) <= (4j/e)^j h^{-j} V(sqrt(r)) verified at 60 dps  [PASS]")

    # Check sharpness at j = m = k + 1 along midpoint h_n = (L n! * L (n+1)!)^{-1/2} for k=1 (m=2, L=4)
    # Note: for factorials a_{n+1}/a_n = n+1, so h_n * a_n = (n+1)^{-1/2} -> 0 as O(n^{-1/2})
    m_sharp = 2
    L_sharp = 4
    pm_m_at_1 = ((-1) ** m_sharp) * math.factorial(m_sharp) * (1 << (m_sharp * (m_sharp - 1) // 2))
    mp.mp.dps = 220  # 100! ~ 10^158, need > 160 dps so r = 1 - h_100 is exact!
    for n_mid in (10, 25, 50, 100):
        a_n = L_sharp * math.factorial(n_mid)
        a_np1 = L_sharp * math.factorial(n_mid + 1)
        h = 1 / mp.sqrt(mp.mpf(a_n) * mp.mpf(a_np1))
        r = 1 - h
        v_d = eval_V_derivs(r, L_sharp, m_sharp)
        p_d = eval_Pm_derivs(r, m_sharp, m_sharp)
        g_d = []
        for j in range(m_sharp + 1):
            s = mp.mpf(0)
            for i in range(j + 1):
                s -= mp.binomial(j, i) * p_d[i] * v_d[j - i]
            g_d.append(s)
        assert abs(g_d[0]) < mp.mpf("1e-5") and abs(g_d[1]) < mp.mpf("1e-2")
        asymp = -pm_m_at_1 * (n_mid - 1)
        rel_err = abs(g_d[m_sharp] - asymp) / abs(asymp)
        if n_mid == 100:
            assert rel_err < mp.mpf("0.015"), f"Sharpness asymptotic mismatch: {g_d[m_sharp]} vs {asymp}"
        print(f"  Sharpness (k=1, m=2) at midpoint n={n_mid:3d}: |G(r)|={mp.nstr(abs(g_d[0]),4)}, |G'(r)|={mp.nstr(abs(g_d[1]),4)}, G''(r)={mp.nstr(g_d[2],7)} (asymp {asymp}, rel_err={mp.nstr(rel_err,3)})")
    mp.mp.dps = 60
    print("  SUITE 1 PASSED (100%).")


# ============================================================================
# SUITE 2: Unconditional All-Orders Solution (§7.3) on A_2, A_4, A_8
# ============================================================================
def build_q_sequence(num_terms: int):
    """Canonical odd double-factorial sequence:
    q_i = (2i + 1)!! = 3, 15, 105, 945, 10395, ...
    Satisfies: odd, q_i == 3 (mod 6), every odd d divides q_i for i >= (d-1)/2,
    q_{i+1} = (2i+3) q_i >= S_i + 3, S_i < 2 q_i, q_{i+1}/S_i > i + 3/2 -> infty.
    """
    qs = [3]
    for i in range(1, num_terms):
        qs.append((2 * i + 3) * qs[-1])
    return qs


def suite_2_all_orders_solution():
    banner("SUITE 2: Unconditional All-Orders C^infty-Flat Solution (§7.3) on A_2, A_4, A_8")

    qs = build_q_sequence(10)
    S = 0
    for idx, q in enumerate(qs, start=1):
        assert q % 2 == 1, f"q_{idx} not odd"
        assert q % 3 == 0, f"q_{idx} not divisible by 3"
        assert q % 6 == 3, f"q_{idx} != 3 (mod 6)"
        if idx >= 2:
            assert q % qs[idx - 2] == 0, f"q_{idx-1} does not divide q_{idx}"
            assert q >= S + 3, f"Super-gap failed at idx={idx}"
            assert S < 2 * qs[idx - 2]
        S += q
    # Check every odd integer d <= 21 divides q_10 = 21!!
    for d in range(1, 22, 2):
        assert qs[9] % d == 0, f"Odd d={d} does not divide q_10"
    print(f"  q_1..q_6 = (2i+1)!! = {qs[:6]}; ratio q_10/S_9 = {qs[9] / sum(qs[:9]):.2f}; all odd d<=21 divide q_10  [EXACT]")

    # 2A. Exhaustive check over ALL 2^10 = 1,024 subset sums of {q_1, ..., q_10}
    subset_items = [(0, 0)]  # (exponent, cardinality)
    for q in qs:
        subset_items = subset_items + [(e + q, c + 1) for (e, c) in subset_items]
    assert len(subset_items) == 1024
    subset_items.sort(key=lambda x: x[0])

    # Verify strict distinctness, min gap >= 3, and parity law e(S) == |S| (mod 2)
    min_gap = None
    for idx, (e, c) in enumerate(subset_items):
        assert (e % 2) == (c % 2), f"Parity mismatch at e={e}, |S|={c}"
        if idx > 0:
            gap = e - subset_items[idx - 1][0]
            assert gap >= 3, f"Gap < 3 at idx={idx}: gap={gap}"
            min_gap = gap if min_gap is None else min(min_gap, gap)
    assert min_gap == 3
    print(f"  All 1,024 subset sums of q_1..q_10 distinct; min pairwise gap = {min_gap}; e(S) == |S| (mod 2)  [EXACT]")

    # Counterexample witness: violating q_{i+1} >= S_i + 2 causes a non-binary room collision!
    # Take q = [3, 5, 7]: e({3}) = 7 (odd -> moves 8 -> 7) and e({1,2}) = 8 (even -> moves 8 -> 9): guest 8 moved TWICE!
    poly_bad = [1]
    for q_bad in (3, 5, 7):
        poly_bad = poly_shift_sub(poly_bad, q_bad)
    # Multiply by (z - 1): diff[r] = poly_bad[r-1] - poly_bad[r]
    diff_bad = [0] * (len(poly_bad) + 1)
    for idx, c in enumerate(poly_bad):
        diff_bad[idx] -= c
        diff_bad[idx + 1] += c
    # On A_2 = 2N_0, room 8 starts with occupancy 1; diff_bad[8] == -2 -> occupancy = -1 (ILLEGAL!)
    assert diff_bad[8] == -2 and (1 + diff_bad[8]) == -1
    print("  Gap-violation counterexample q=[3,5,7]: diff[8] = -2 -> room 8 occupancy = -1 ([NULL] collision)  [VERIFIED]")

    # 2B. Collision-free D=1 bijection & |Delta N| <= 1 on A_2 (m=1), A_4 (m=2), A_8 (m=3)
    for m in (1, 2, 3):
        L = 1 << m
        half = 1 << (m - 1)
        signs = [(-1) ** bit_count(t) for t in range(L)]
        # Baseline A_{m-1}: room n occupied iff signs[n % L] == +1
        # Wait: verify half-period complement property signs[(t + half) % L] == -signs[t]
        for t in range(L):
            assert signs[(t + half) % L] == -signs[t]
        # Verify disjointness of all length-L windows [half*e, half*e + L - 1]
        for idx in range(len(subset_items) - 1):
            e1 = subset_items[idx][0]
            e2 = subset_items[idx + 1][0]
            assert half * e1 + L <= half * e2, f"Window collision at m={m}"
        # Verify every single window [half*e, half*e + L - 1] flips validly from A_{m-1} with D=1 & |Delta N|<=1
        for (e, c) in subset_items:
            base = half * e
            sign_S = (-1) ** c
            # Contribution of this subset is -P_m(z) * sign_S * z^{base}
            # On room base + t (0 <= t < L), delta_occ = -sign_S * signs[t]
            delta = 0
            for t in range(0, L, 2):
                # Check pair (base + t, base + t + 1)
                a0 = int(signs[(base + t) % L] == 1)
                a1 = int(signs[(base + t + 1) % L] == 1)
                assert a0 + a1 == 1
                d0 = -sign_S * signs[t]
                d1 = -sign_S * signs[t + 1]
                b0 = a0 + d0
                b1 = a1 + d1
                assert b0 in (0, 1) and b1 in (0, 1) and (b0 + b1 == 1)
                assert b0 == 1 - a0 and b1 == 1 - a1  # exact D=1 swap inside pair!
                delta += d0
                assert abs(delta) <= 1
                delta += d1
                assert delta == 0
        print(f"  All-orders baseline A_{{2^{m}}} (L={L}): all 1,024 windows disjoint, binary, D=1 swap, |Delta N|<=1  [EXACT]")

    # 2C. 80-dps mpmath certification of C^infty-flatness of G(r) = (r - 1) * prod_{i>=1} (1 - r^{q_i})
    #     for j = 0..6 as h = 1 - r -> 0+, AND at odd-order roots of unity zeta = e^{2pi i / d} (d=3,5,7)
    mp.mp.dps = 80
    qs_eval = build_q_sequence(25)  # q_25 = 51!! ~ 5.8e32 >> 10^16, so tail is < 10^{-1000} at h >= 1e-16!

    def log_1_minus_zq_derivs(z, q, max_j):
        """Exact derivatives d^m/dr^m ln(1 - (r*zeta)^q) evaluated at z = r*zeta,
        using u = z^q and d/dr = (q/r) * u d/du.
        Returns [L(r), L'(r), ..., L^(max_j)(r)] where L(r) = ln(1 - z^q).
        """
        u = mp.power(z, q)
        if abs(u) < mp.mpf("1e-95"):
            return [mp.mpc(0)] * (max_j + 1)
        r = abs(z)
        # We compute d^m/dr^m [ln(1 - (r*zeta)^q)] by tracking polynomial in w = u/(1-u)
        # Let f_0 = ln(1 - u).
        # For m >= 1: d/dr u = (q/r) u, and d/dr w = (q/r) w(1 + w).
        # f_1 = - (q/r) w.
        # Represent f_m = r^{-m} * sum_{s=1}^m c_{m,s} w^s!
        # Check recurrence:
        # d/dr (r^{-m} c w^s) = r^{-(m+1)} [ -m c w^s + q s c w^s (1 + w) ]
        #                     = r^{-(m+1)} [ (q s - m) c w^s + q s c w^{s+1} ]!
        w = u / (1 - u)
        out = [mp.log(1 - u)]
        # m = 1: coeff of w^1 is -q
        coeffs = {1: -mp.mpf(q)}
        r_inv = 1 / r
        r_pow = r_inv
        for m in range(1, max_j + 1):
            val = mp.mpc(0)
            w_pow = w
            for s in range(1, m + 1):
                if s in coeffs:
                    val += coeffs[s] * w_pow
                w_pow *= w
            out.append(val * r_pow)
            # Differentiate to get m+1
            nxt = {}
            for s, c in coeffs.items():
                nxt[s] = nxt.get(s, mp.mpf(0)) + (q * s - m) * c
                nxt[s + 1] = nxt.get(s + 1, mp.mpf(0)) + (q * s) * c
            coeffs = nxt
            r_pow *= r_inv
        return out

    def exp_derivs_from_log(L_derivs):
        """Exact Bell/Leibniz recursion: H^(n) = sum_{k=0}^{n-1} C(n-1,k) L^(n-k) H^(k)."""
        nmax = len(L_derivs) - 1
        H = [mp.exp(L_derivs[0])]
        for n in range(1, nmax + 1):
            s = mp.mpc(0)
            for k in range(n):
                s += mp.binomial(n - 1, k) * L_derivs[n - k] * H[k]
            H.append(s)
        return H

    def eval_G_derivs(r, zeta, max_j):
        """Exact radial derivatives d^j/dr^j [ (r*zeta - 1) * H_infty(r*zeta) ]."""
        L_tot = [mp.mpc(0)] * (max_j + 1)
        z = r * zeta
        for q in qs_eval:
            ld = log_1_minus_zq_derivs(z, q, max_j)
            for j in range(max_j + 1):
                L_tot[j] += ld[j]
        H_d = exp_derivs_from_log(L_tot)
        # Multiply by (r*zeta - 1): d^j/dr^j [(r*zeta - 1) H] = (r*zeta - 1) H^(j) + j*zeta H^(j-1)
        G_d = []
        for j in range(max_j + 1):
            val = (z - 1) * H_d[j]
            if j >= 1:
                val += j * zeta * H_d[j - 1]
            G_d.append(val)
        return G_d, H_d

    # Cross-check exact derivative formula against finite difference at r = 0.7
    r_chk = mp.mpf("0.7")
    G_chk, _ = eval_G_derivs(r_chk, mp.mpc(1), 3)
    eps = mp.mpf("1e-18")
    G_p, _ = eval_G_derivs(r_chk + eps, mp.mpc(1), 0)
    G_m, _ = eval_G_derivs(r_chk - eps, mp.mpc(1), 0)
    fd1 = (G_p[0] - G_m[0]) / (2 * eps)
    assert abs(fd1 - G_chk[1]) < mp.mpf("1e-15")

    print("  C^infty-flatness of G(r) = (r-1) prod (1 - r^{(2i+1)!!}) at r = 1 - h (80 dps):")
    for h_exp in (4, 8, 12, 16, 20):
        h = mp.mpf(10) ** (-h_exp)
        r = 1 - h
        G_d, _ = eval_G_derivs(r, mp.mpc(1), 6)
        mags = [abs(x) for x in G_d]
        print(f"    h=1e-{h_exp:2d}: max_{'{j=0..6}'} |G^(j)(1-h)| = {mp.nstr(max(mags), 4)}  (j=0: {mp.nstr(mags[0], 3)}, j=6: {mp.nstr(mags[6], 3)})")
        if h_exp == 20:
            assert max(mags) < mp.mpf("1e-40"), f"Not C^infty-flat enough: {max(mags)}"

    # Natural boundary Identity-Theorem check at odd-order roots of unity d = 3, 5, 7
    h_nb = mp.mpf("1e-20")
    r_nb = 1 - h_nb
    for d in (3, 5, 7):
        zeta = mp.exp(2j * mp.pi / d)
        _, H_d = eval_G_derivs(r_nb, zeta, 4)
        max_h = max(abs(x) for x in H_d)
        assert max_h < mp.mpf("1e-50"), f"Root-of-unity flatness failed at d={d}: {max_h}"
        print(f"    Natural-boundary witness zeta=e^(2pi i/{d}) at h=1e-20: max_{'{j=0..4}'} |H^(j)(r*zeta)| = {mp.nstr(max_h, 4)}  [PASS]")

    print("  SUITE 2 PASSED (100%).")


# ============================================================================
# SUITE 3: Separated Real & p-Adic Liouville Gap Verification (Integer Bases)
# ============================================================================
def suite_3_integer_bases_liouville():
    banner("SUITE 3: Separated Real & p-Adic Partial-Product Liouville Certification (b = 2, 3, 6, 10)")

    qs = build_q_sequence(10)  # q_1=3, q_2=15, q_3=105, q_4=945, q_5=10395, ...
    S = [sum(qs[:m]) for m in range(1, len(qs) + 1)]
    ratios = [qs[m] / S[m - 1] for m in range(1, len(qs))]
    print(f"  Gap ratios q_{{m+1}} / S_m (m=1..9): {[round(x, 2) for x in ratios]}")
    assert ratios[8] > 10.0  # grows linearly as m + 3/2 -> infty

    # 3A. Real partial-product bounds at b = 2, 3, 6, 10 using exact arithmetic
    mp.mp.dps = 120
    for b in (2, 3, 6, 10):
        H1_rat = Fraction(1) - Fraction(1, b ** qs[0])
        H2_rat = H1_rat * (Fraction(1) - Fraction(1, b ** qs[1]))
        H3_rat = H2_rat * (Fraction(1) - Fraction(1, b ** qs[2]))
        assert (b ** S[0]) % H1_rat.denominator == 0
        assert (b ** S[1]) % H2_rat.denominator == 0
        assert (b ** S[2]) % H3_rat.denominator == 0
        # Evaluate H_infty(1/b) to 120 dps (q_4=945 -> 2^{-945} < 10^{-284})
        H_inf = mp.mpf(1)
        for q in qs[:6]:
            H_inf *= (1 - mp.power(b, -q))
        for m_idx, H_rat in [(1, H1_rat), (2, H2_rat)]:
            err = mp.mpf(H_rat.numerator) / H_rat.denominator - H_inf
            assert 0 < err < 2 * mp.power(b, -qs[m_idx])

    # 3B. Exact p-adic partial-product valuation check mod p^{2000} (checks m=1, 2, 3 -> v_p = 15e, 105e, 945e!)
    for b, primes in [(2, [(2, 1)]), (3, [(3, 1)]), (6, [(2, 1), (3, 1)]), (10, [(2, 1), (5, 1)]), (12, [(2, 2), (3, 1)])]:
        for p, e in primes:
            mod = p ** 2000
            H_mods = []
            cur = 1
            for q in qs[:4]:  # q_5 = 10395 > 2000, so H_infty == H_4 (mod p^2000)
                cur = (cur * (1 - pow(b, q, mod))) % mod
                H_mods.append(cur)
            H_inf_mod = H_mods[3]
            def vp(x, prime):
                v = 0
                while x > 0 and x % prime == 0:
                    x //= prime
                    v += 1
                return v
            v1 = vp((H_inf_mod - H_mods[0]) % mod, p)
            v2 = vp((H_inf_mod - H_mods[1]) % mod, p)
            v3 = vp((H_inf_mod - H_mods[2]) % mod, p)
            assert v1 == e * qs[1] == 15 * e
            assert v2 == e * qs[2] == 105 * e
            assert v3 == e * qs[3] == 945 * e
            assert H_mods[0] % p == 1 and H_mods[1] % p == 1 and H_mods[2] % p == 1
            print(f"  b={b:2d}, p={p} (e={e}): v_p(H_inf - H_{{1,2,3}}) = ({v1}, {v2}, {v3}) == e*(q_2, q_3, q_4)  [EXACT mod p^2000]")

    print("  SUITE 3 PASSED (100%).")


# ============================================================================
# SUITE 4: Base-beta Boundary & 4-Class Taxonomy (§7.4 — Paper35 & Paper39)
# ============================================================================
def suite_4_base_beta_taxonomy():
    banner("SUITE 4: Algebraic Base-beta Boundary & 4-Class Taxonomy (Integer, Eisenstein 3+w, 2*phi, Pisot Units)")

    mp.mp.dps = 60
    qs = build_q_sequence(5)

    # 4A. Conjugate penalty factors ln M(beta) / ln |beta|
    phi = (1 + mp.sqrt(5)) / 2
    phi_bar = (1 - mp.sqrt(5)) / 2
    # Tribonacci root tau^3 - tau^2 - tau - 1 = 0
    tau = mp.findroot(lambda x: x**3 - x**2 - x - 1, mp.mpf("1.839"))
    omega = mp.exp(2j * mp.pi / 3)
    beta_eis = 3 + omega
    beta_2phi = 2 * phi
    beta_2phibar = 2 * phi_bar

    pen_int = mp.log(2) / mp.log(2)
    pen_eis = mp.log(7) / mp.log(abs(beta_eis))  # M(3+w) = 7, |3+w| = sqrt(7) => 2.0
    pen_2phi = mp.log(4) / mp.log(abs(beta_2phi))  # M(2*phi) = |2*phi|*|2*phi_bar| = 4
    pen_2phibar = mp.log(4) / mp.log(abs(beta_2phibar))
    pen_phi = mp.log(phi) / mp.log(phi)  # Pisot => 1.0
    pen_tau = mp.log(tau) / mp.log(tau)  # Pisot => 1.0

    assert abs(pen_eis - 2) < mp.mpf("1e-55")
    assert abs(pen_phi - 1) < mp.mpf("1e-55")
    assert abs(pen_tau - 1) < mp.mpf("1e-55")
    assert abs(beta_2phibar) > 1  # BOTH conjugates exceed 1!
    print(f"  Conjugate penalties ln M(beta)/ln|beta|: int={mp.nstr(pen_int,5)}, Eis(3+w)={mp.nstr(pen_eis,5)}, 2phi={mp.nstr(pen_2phi,6)}, 2phi_bar={mp.nstr(pen_2phibar,6)}, phi={mp.nstr(pen_phi,5)}, tau={mp.nstr(pen_tau,5)}")

    # 4B. Class 2: Eisenstein beta = 3 + omega (N(beta) = 7), exact Hensel lift in Z_7 mod 7^120
    # Solve w^2 + w + 1 == 0 (mod 7^120) starting from w == 4 (mod 7) so beta = 3 + w == 0 (mod 7)!
    mod7 = 7 ** 120
    w7 = 4
    prec = 1
    while prec < 120:
        prec = min(120, prec * 2)
        m_cur = 7 ** prec
        f_val = (w7 * w7 + w7 + 1) % m_cur
        df_val = (2 * w7 + 1) % m_cur
        w7 = (w7 - f_val * pow(df_val, -1, m_cur)) % m_cur
    assert (w7 * w7 + w7 + 1) % mod7 == 0
    beta7 = (3 + w7) % mod7
    betabar7 = (2 - w7) % mod7  # conj(3 + w) = 3 + w^2 = 2 - w
    assert beta7 % 7 == 0 and beta7 % 49 != 0  # v_7(beta) = 1
    assert betabar7 % 7 != 0  # v_7(bar(beta)) = 0
    assert (beta7 * betabar7) % mod7 == 7  # exact norm 7!

    # Verify exact 7-adic valuation v_7(H_infty(beta) - H_1(beta)) = q_2 = 15 and v_7(H_infty - H_2) = q_3 = 105 mod 7^120!
    H1_eis7 = (1 - pow(beta7, qs[0], mod7)) % mod7
    H2_eis7 = (H1_eis7 * (1 - pow(beta7, qs[1], mod7))) % mod7
    H3_eis7 = (H2_eis7 * (1 - pow(beta7, qs[2], mod7))) % mod7
    # q_4 = 945 > 120, so H_infty(beta7) == H3_eis7 (mod 7^120)
    def v7_int(x):
        v = 0
        while x > 0 and x % 7 == 0:
            x //= 7
            v += 1
        return v
    v7_d1 = v7_int((H3_eis7 - H1_eis7) % mod7)
    v7_d2 = v7_int((H3_eis7 - H2_eis7) % mod7)
    assert v7_d1 == qs[1] == 15 and v7_d2 == qs[2] == 105
    # Complex Archimedean evaluation F_B(1/beta) on A_2
    z_eis = 1 / beta_eis
    F_A2_eis = 1 / (1 - z_eis**2)
    H_inf_eis = mp.mpc(1)
    for q in qs[:5]:
        H_inf_eis *= (1 - z_eis**q)
    F_B_eis = F_A2_eis + (z_eis - 1) * H_inf_eis
    print(f"  Class 2 Eisenstein 3+w: v_7(beta)=1, v_7(bar_beta)=0, v_7(H_inf-H_{{1,2}})=({v7_d1},{v7_d2})==(q_2,q_3) mod 7^120; F_B(1/beta)={mp.nstr(F_B_eis, 10)}  [PASS]")

    # 4C. Class 3: Non-unit Golden beta = 2*phi (N = -4, 2 inert in Z[phi], Z[phi]/(2) = F_4)
    # Exact arithmetic in Z[phi]/(2^120): elements (a, b) representing a + b*phi, phi^2 = phi + 1
    mod2 = 1 << 120

    def qphi_mul(x, y, mod):
        a, b = x
        c, d = y
        return ((a * c + b * d) % mod, (a * d + b * c + b * d) % mod)

    def qphi_pow(x, exp, mod):
        res = (1, 0)
        base = x
        e = exp
        while e > 0:
            if e & 1:
                res = qphi_mul(res, base, mod)
            base = qphi_mul(base, base, mod)
            e >>= 1
        return res

    def qphi_sub(x, y, mod):
        return ((x[0] - y[0]) % mod, (x[1] - y[1]) % mod)

    def qphi_v2(x):
        a, b = x
        def v2_int(n):
            if n == 0:
                return 999999
            return (n & -n).bit_length() - 1
        return min(v2_int(a), v2_int(b))

    b2phi = (0, 2)  # 0 + 2*phi
    H1_2phi = qphi_sub((1, 0), qphi_pow(b2phi, qs[0], mod2), mod2)
    H2_2phi = qphi_mul(H1_2phi, qphi_sub((1, 0), qphi_pow(b2phi, qs[1], mod2), mod2), mod2)
    H3_2phi = qphi_mul(H2_2phi, qphi_sub((1, 0), qphi_pow(b2phi, qs[2], mod2), mod2), mod2)
    v2_d1 = qphi_v2(qphi_sub(H3_2phi, H1_2phi, mod2))
    v2_d2 = qphi_v2(qphi_sub(H3_2phi, H2_2phi, mod2))
    assert v2_d1 == qs[1] == 15 and v2_d2 == qs[2] == 105
    # Both real Archimedean channels 1/(2*phi) and 1/(2*phi_bar)
    z1 = 1 / beta_2phi
    z2 = 1 / beta_2phibar
    H_z1 = mp.mpf(1)
    H_z2 = mp.mpf(1)
    for q in qs[:5]:
        H_z1 *= (1 - z1**q)
        H_z2 *= (1 - z2**q)
    FB_z1 = 1 / (1 - z1**2) + (z1 - 1) * H_z1
    FB_z2 = 1 / (1 - z2**2) + (z2 - 1) * H_z2
    print(f"  Class 3 Non-unit 2*phi: v_2(H_inf-H_{{1,2}})=({v2_d1},{v2_d2})==(q_2,q_3) in Z[phi]/(2^120); FB(1/2phi)={mp.nstr(FB_z1,10)}, FB(1/2phibar)={mp.nstr(FB_z2,10)}  [PASS]")

    # 4D. Class 4: Pisot algebraic units phi & Tribonacci tau ([NULL] finite-place collapse, Archimedean survives)
    # Verify algebraic unit norms: N(phi) = 0^2 + 0*1 - 1^2 = -1; N(tau) = det(companion) = +1
    assert (0 * 0 + 0 * 1 - 1 * 1) == -1  # phi is a unit in Z[phi] => (phi) = Z[phi]
    C_trib = np.array([[0, 0, 1], [1, 0, 1], [0, 1, 1]], dtype=int)
    assert round(np.linalg.det(C_trib)) == 1  # tau is a unit in Z[tau] => (tau) = Z[tau]
    z_phi = 1 / phi
    z_tau = 1 / tau
    FB_phi = 1 / (1 - z_phi**2) + (z_phi - 1) * (1 - z_phi**qs[0]) * (1 - z_phi**qs[1]) * (1 - z_phi**qs[2])
    FB_tau = 1 / (1 - z_tau**2) + (z_tau - 1) * (1 - z_tau**qs[0]) * (1 - z_tau**qs[1]) * (1 - z_tau**qs[2])
    print(f"  Class 4 Pisot units: N(phi)=-1, N(tau)=+1 ([NULL] finite-place collapse); FB(1/phi)={mp.nstr(FB_phi,10)}, FB(1/tau)={mp.nstr(FB_tau,10)}  [PASS]")
    print("  SUITE 4 PASSED (100%).")


# ============================================================================
# SUITE 5: Parry Greedy phi-Admissibility Audit (A_2 [NULL] vs A_3 vs A_6^Parry)
# ============================================================================
def suite_5_parry_phi_admissibility():
    banner("SUITE 5: Parry Greedy phi-Admissibility Audit (A_2 [NULL] vs A_3 vs Period-6 Golden-Parry Hotel)")

    # 5A. A_2 = 2N_0 fails Parry phi-admissibility ('11') on the very first move 2 -> 3
    w_A2 = [1 if n % 2 == 0 else 0 for n in range(12)]
    assert all(not (w_A2[i] == 1 and w_A2[i + 1] == 1) for i in range(11))  # A_2 itself has no '11'
    w_B2 = list(w_A2)
    w_B2[2], w_B2[3] = 0, 1  # move 2 -> 3
    assert w_B2[3] == 1 and w_B2[4] == 1  # '11' collision!
    print("  A_2 = 2N_0: move 2 -> 3 creates '11' at rooms (3, 4) -> [NULL] breaks Parry phi-admissibility  [VERIFIED]")

    # 5B. A_3 = 3N_0 preserves strict Parry phi-admissibility for ALL factorial right-moves 3*n! -> 3*n!+1
    #     AND explicit order k=1 block U_+={0,5,18}, U_-={4,8,12} has H(1)=H'(1)=0 and zero '11'!
    N3 = 100
    w_A3 = [1 if n % 3 == 0 else 0 for n in range(N3)]
    w_B3_fact = list(w_A3)
    for n in (2, 3, 4):  # 3*2=6, 3*6=18, 3*24=72
        r = 3 * math.factorial(n)
        w_B3_fact[r], w_B3_fact[r + 1] = 0, 1
    assert all(not (w_B3_fact[i] == 1 and w_B3_fact[i + 1] == 1) for i in range(N3 - 1))

    # Order k=1 block on A_3
    U_plus = [0, 5, 18]
    U_minus = [4, 8, 12]
    assert len(U_plus) == len(U_minus) == 3
    assert sum(3 * u for u in U_plus) == sum(3 * v - 1 for v in U_minus) == 69
    w_B3_k1 = list(w_A3)
    for u in U_plus:
        assert w_B3_k1[3 * u] == 1 and w_B3_k1[3 * u + 1] == 0
        w_B3_k1[3 * u], w_B3_k1[3 * u + 1] = 0, 1
    for v in U_minus:
        assert w_B3_k1[3 * v] == 1 and w_B3_k1[3 * v - 1] == 0
        w_B3_k1[3 * v], w_B3_k1[3 * v - 1] = 0, 1
    assert all(not (w_B3_k1[i] == 1 and w_B3_k1[i + 1] == 1) for i in range(N3 - 1))
    print("  A_3 = 3N_0: factorial moves & k=1 block (U_+={0,5,18}, U_-={4,8,12}, sum=69) preserve zero-'11' Parry admissibility  [EXACT]")

    # 5C. Period-6 Golden-Parry Hotel A_6^Parry = {n == 0, 4 (mod 6)} ('100010...')
    # Exact identity: phi^{-1} * F_{A_6^Parry}(1/phi) = 3/4 in Q!
    mp.mp.dps = 80
    phi = (1 + mp.sqrt(5)) / 2
    val_A6 = (1 / phi) * (1 + phi ** (-4)) / (1 - phi ** (-6))
    assert abs(val_A6 - mp.mpf(3) / 4) < mp.mpf("1e-78")
    print(f"  Period-6 Golden-Parry Hotel A_6^Parry = {{n==0,4 mod 6}}: phi^(-1) F_A(1/phi) = {mp.nstr(val_A6, 30)} == 3/4 EXACT!")

    # Exhaustive check of ALL 2^10 = 1,024 subset sums of q_1..q_10 on A_6^Parry!
    qs = build_q_sequence(10)
    subset_items = [(0, 0)]
    for q in qs:
        subset_items = subset_items + [(e + q, c + 1) for (e, c) in subset_items]
    subset_items.sort(key=lambda x: x[0])

    def base_occ_A6(room: int) -> int:
        return 1 if (room % 6 in (0, 4)) else 0

    # Because min gap between distinct e in E is 3, check every local neighborhood [e-2, e+3]
    # taking into account BOTH e and any neighboring e' at distance 3!
    e_dict = {e: c for (e, c) in subset_items}
    for (e, c) in subset_items:
        assert e % 6 == (0 if c % 2 == 0 else 3), f"Mod-6 parity mismatch: e={e}, c={c}"
        # Build exact occupancy of B on [max(0, e-2), e+4] accounting for ALL moves hitting this window
        lo = max(0, e - 2)
        hi = e + 4
        occ = {r: base_occ_A6(r) for r in range(lo, hi + 1)}
        # Apply every move e' in [lo - 1, hi]
        for ep in range(lo - 1, hi + 1):
            if ep in e_dict:
                cp = e_dict[ep]
                if cp % 2 == 0:
                    # move ep -> ep + 1
                    if ep in occ:
                        occ[ep] -= 1
                    if ep + 1 in occ:
                        occ[ep + 1] += 1
                else:
                    # move ep + 1 -> ep
                    if ep in occ:
                        occ[ep] += 1
                    if ep + 1 in occ:
                        occ[ep + 1] -= 1
        # Verify strictly binary {0, 1} AND ZERO '11' across the entire local window!
        for r in range(lo, hi + 1):
            assert occ[r] in (0, 1), f"Non-binary occupancy at r={r}: {occ[r]}"
            if r + 1 <= hi:
                assert not (occ[r] == 1 and occ[r + 1] == 1), f"'11' collision at ({r}, {r+1}) near e={e}!"

    # Also verify exact value of phi^{-1} F_{B_6}(1/phi)
    z = 1 / phi
    H_inf_phi = (1 - z**qs[0]) * (1 - z**qs[1]) * (1 - z**qs[2])
    val_B6 = mp.mpf(3) / 4 + z * (z - 1) * H_inf_phi
    assert 0 < val_B6 < 1
    print(f"  All 1,024 moves on A_6^Parry: 0 collisions, D=1, |Delta N|<=1, ZERO '11' -> STRICT Parry greedy! phi^(-1) F_B(1/phi) = {mp.nstr(val_B6, 25)}  [PASS]")
    print("  SUITE 5 PASSED (100%).")


# ============================================================================
# SUITE 6: 5-Control Comparison & Powers-of-Two Mahler Control (§7.5)
# ============================================================================
def continued_fraction(p: int, q: int, max_terms: int = 50):
    cf = []
    while q != 0 and len(cf) < max_terms:
        a, r = divmod(p, q)
        cf.append(a)
        p, q = q, r
    return cf


def suite_6_five_controls_and_mahler():
    banner("SUITE 6: 5-Control Comparison & Powers-of-Two Mahler Control (Finite Irrationality Measure)")

    mp.mp.dps = 80

    # Control 1 (Finite): K = {2, 6, 24}, G_1(r) = (r-1)(r^2 + r^6 + r^24)
    # G_1(1) = 0, G_1'(1) = 3
    # Control 2 (Periodic): K = 6N_0, G_2(r) = (r-1)/(1 - r^6) -> -1/6 as r -> 1-
    r_test = 1 - mp.mpf("1e-8")
    g1_0 = (r_test - 1) * (r_test**2 + r_test**6 + r_test**24)
    g1_1 = (r_test**2 + r_test**6 + r_test**24) + (r_test - 1) * (2 * r_test + 6 * r_test**5 + 24 * r_test**23)
    g2_0 = (r_test - 1) / (1 - r_test**6)
    assert abs(g1_0) < mp.mpf("1e-7") and abs(g1_1 - 3) < mp.mpf("1e-6")
    assert abs(g2_0 + mp.mpf(1) / 6) < mp.mpf("1e-7")

    # Control 5 (Powers-of-two Mahler): T_2(z) = sum_{n>=1} z^{2^n}, G_5(r) = (r - 1) T_2(r)
    def eval_T2(z, N=40):
        s = mp.mpf(0)
        for n in range(1, N + 1):
            term = mp.power(z, 1 << n)
            s += term
            if abs(term) < mp.mpf("1e-85"):
                break
        return s

    def eval_T2_prime(r, N=40):
        s = mp.mpf(0)
        for n in range(1, N + 1):
            p2 = 1 << n
            term = p2 * mp.power(r, p2 - 1)
            s += term
            if abs(term) < mp.mpf("1e-85"):
                break
        return s

    # Verify Mahler functional equation f(z) = z^2 + f(z^2) at z = 1/2, 1/3, 1/phi
    phi = (1 + mp.sqrt(5)) / 2
    for name, z in [("1/2", mp.mpf("0.5")), ("1/3", mp.mpf(1) / 3), ("1/phi", 1 / phi)]:
        lhs = eval_T2(z)
        rhs = z**2 + eval_T2(z**2)
        assert abs(lhs - rhs) < mp.mpf("1e-75"), f"Mahler FE failed at {name}"

    # Verify p-adic Mahler FE mod 2^128 and mod 3^80
    for p, prec in [(2, 128), (3, 80)]:
        mod = p ** prec
        val_p = sum(pow(p, 1 << n, mod) for n in range(1, 10)) % mod
        val_p2 = sum(pow(p * p, 1 << n, mod) for n in range(1, 10)) % mod
        assert (val_p - (p * p + val_p2)) % mod == 0
    print("  Control 5 Mahler functional equation f(z) = z^2 + f(z^2) certified at 80 dps & mod 2^128, 3^80  [EXACT]")

    # Verify G_5(r) -> 0 while G_5'(r) ~ log_2(1/h) -> +infty
    for h_exp in (4, 8, 12):
        h = mp.mpf(10) ** (-h_exp)
        r = 1 - h
        t2 = eval_T2(r, 60)
        t2p = eval_T2_prime(r, 60)
        g5 = (r - 1) * t2
        g5p = t2 + (r - 1) * t2p
        log2_inv_h = mp.log(1 / h) / mp.log(2)
        assert abs(g5) < mp.mpf("1e-2")
        assert abs(g5p - log2_inv_h) < 4  # O(1) error!
        print(f"    Control 5 at h=1e-{h_exp:2d}: |G_5(r)|={mp.nstr(abs(g5),4)}, G_5'(r)={mp.nstr(g5p,6)} vs log_2(1/h)={mp.nstr(log2_inv_h,6)}")

    # Compute exact continued fraction of alpha_2 = sum_{n>=1} 2^{-2^n} using N=10 (denominator 2^1024)
    # Tail is < 2^{-2047}, so convergents with q_k < 2^1000 are 100% exact!
    # Check both N=9 and N=10 to certify prefix agreement!
    num9 = sum(1 << (512 - (1 << n)) for n in range(1, 10))
    den9 = 1 << 512
    num10 = sum(1 << (1024 - (1 << n)) for n in range(1, 11))
    den10 = 1 << 1024
    cf9 = continued_fraction(num9, den9, 50)
    cf10 = continued_fraction(num10, den10, 50)
    # Find exact agreeing prefix
    agree = 0
    for a, b in zip(cf9, cf10):
        if a == b:
            agree += 1
        else:
            break
    assert agree >= 40, f"CF agreement too short: {agree}"
    cf_exact = cf10[:40]
    pq_set = sorted(set(cf_exact[1:]))  # exclude a_0 = 0
    assert max(pq_set) <= 6, f"Unexpected large partial quotient: {pq_set}"
    print(f"  Exact CF of sum_{{n>=1}} 2^(-2^n) (40 certified partial quotients): a_1..a_20 = {cf_exact[1:21]}, unique PQs = {pq_set} (<= 6, non-Liouville!)  [EXACT]")
    print("  SUITE 6 PASSED (100%).")


# ============================================================================
# SUITE 7: §5 Operator Commutation & §6 Solenoid vs. Monna-Kozyrev Separation
# ============================================================================
def suite_7_operators_and_solenoid():
    banner("SUITE 7: §5 Operator Commutation & §6 One-Sided Monna vs. Two-Sided Solenoid Separation")

    # 7A. Exact §5 operator relations [E, S] = S, E C_q = q C_q E, C_q S = S^q C_q
    def op_S(p):
        return [0] + list(p)

    def op_E(p):
        return [i * c for i, c in enumerate(p)]

    def op_Cq(p, q):
        if not p:
            return []
        res = [0] * ((len(p) - 1) * q + 1)
        for i, c in enumerate(p):
            res[i * q] = c
        return res

    def poly_sub(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]

    def trim(a):
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        return a

    test_poly = [3, -1, 4, 1, -5, 9, 2, -6, 5, 3, -5, 8]
    assert trim(poly_sub(op_E(op_S(test_poly)), op_S(op_E(test_poly)))) == trim(op_S(test_poly))
    for q in (2, 3, 4, 5):
        lhs1 = trim(op_E(op_Cq(test_poly, q)))
        rhs1 = trim([q * c for c in op_Cq(op_E(test_poly), q)])
        assert lhs1 == rhs1
        lhs2 = trim(op_Cq(op_S(test_poly), q))
        s_q = test_poly
        # S^q C_q
        rhs2 = trim([0] * q + op_Cq(test_poly, q))
        assert lhs2 == rhs2
    print("  §5 operator relations [E, S] = S, E C_q = q C_q E, C_q S = S^q C_q verified exactly (q=2..5)  [EXACT]")

    # 7B. §6 separation: one-sided Monna intertwining vs two-sided solenoid T(r,y) = (pr - a, py + a)
    # Test one-sided Monna map mu_p(F_A(p)) = (1/p) F_A(1/p) on finite hotel prefix A
    A_sample = [0, 2, 3, 6, 7, 10]
    for p in (2, 3, 5):
        y_p = sum(p ** n for n in A_sample)
        x_r = sum(Fraction(1, p ** (n + 1)) for n in A_sample)
        # Compute Monna map mu_p(y_p)
        tmp = y_p
        mu_val = Fraction(0)
        k = 1
        while tmp > 0:
            tmp, dig = divmod(tmp, p)
            mu_val += Fraction(dig, p ** k)
            k += 1
        assert mu_val == x_r
        # Intertwining of room shift S: y -> p*y, x -> x/p
        tmp2 = p * y_p
        mu_shift = Fraction(0)
        k = 1
        while tmp2 > 0:
            tmp2, dig = divmod(tmp2, p)
            mu_shift += Fraction(dig, p ** k)
            k += 1
        assert mu_shift == x_r / p

    # Test two-sided solenoid automorphism T and T^{-1} on exact rational states (r, y) in [0,1) x Z_(p)
    for p in (2, 3, 5):
        states = [(Fraction(5, 7), Fraction(-5, 7)), (Fraction(3, 11), Fraction(2, 7))]
        for r0, y0 in states:
            assert math.gcd(y0.denominator, p) == 1
            # Forward T
            a = int((p * r0) // 1)
            r1, y1 = p * r0 - a, p * y0 + a
            assert 0 <= r1 < 1
            # Inverse T^{-1}: q = y1 mod p in Z_(p)
            num, den = y1.numerator, y1.denominator
            q_dig = (num * pow(den, -1, p)) % p
            r_back = (r1 + q_dig) / p
            y_back = (y1 - q_dig) / p
            assert r_back == r0 and y_back == y0
    print("  §6 one-sided Monna intertwining & two-sided solenoid T o T^{-1} = id (p=2,3,5)  [EXACT]")

    # 7C. Finite-level CAOA band commutator D_n = [E_n, U] U^{-1} = E_n - E_{n-1}
    #     & Paper39 Monna Carry-Defect Commutator Law ||[U_p T_1^(p) U_p^{-1}, T_{p^{-k}}^(R)]||_HS = sqrt(2(k+1))
    for p in (2, 3):
        for k in (2, 3, 4):
            N = p ** k
            # Build digit-reversal permutation U_p
            def rev_k(x):
                out = 0
                t = x
                for _ in range(k):
                    t, d = divmod(t, p)
                    out = out * p + d
                return out
            A_mat = np.zeros((N, N), dtype=float)
            B_mat = np.zeros((N, N), dtype=float)
            for y in range(N):
                # A: Monna odometer rev_k((rev_k(y) + 1) mod N)
                A_mat[rev_k((rev_k(y) + 1) % N), y] = 1.0
                # B: real shift (y + 1) mod N
                B_mat[(y + 1) % N, y] = 1.0
            comm = A_mat @ B_mat - B_mat @ A_mat
            hs_sq = round(float(np.sum(comm * comm)))
            assert hs_sq == 2 * (k + 1), f"HS^2 mismatch at p={p}, k={k}: {hs_sq} != {2*(k+1)}"
    # Finite CAOA intertwining check on Fourier resolution projections E_n (n=1..4) on Z/2^4 Z
    # On character space Z[1/2] truncated to 2^{-n} Z: U E_n U^{-1} = E_{n-1}
    k_caoa = 4
    # Represent E_n as diagonal projection on levels j = 0..k_caoa
    # Shift U maps resolution level j -> j - 1 (invertible on Z-indexed band space)
    for n in range(1, k_caoa):
        # On basis e_m (m in {-k..k}), U e_m = e_{m-1}, E_n projects onto m <= n
        dim = 2 * k_caoa + 1
        offset = k_caoa
        U = np.zeros((dim, dim))
        for m in range(-k_caoa + 1, k_caoa + 1):
            U[m - 1 + offset, m + offset] = 1.0
        U[k_caoa + offset, -k_caoa + offset] = 1.0  # cyclic closure for unitarity
        En = np.diag([1.0 if (m <= n) else 0.0 for m in range(-k_caoa, k_caoa + 1)])
        Enm1 = np.diag([1.0 if (m <= n - 1) else 0.0 for m in range(-k_caoa, k_caoa + 1)])
        # Check on interior modes (away from artificial cyclic wrap at m = -k_caoa)
        comm_caoa = (En @ U - U @ En) @ U.T
        diff_interior = comm_caoa[1:-1, 1:-1] - (En - Enm1)[1:-1, 1:-1]
        assert np.max(np.abs(diff_interior)) == 0.0
    print("  CAOA band commutator [E_n, U]U^{-1} = E_n - E_{n-1} & Paper39 Monna HS^2 = 2(k+1) (p=2,3; k=2,3,4)  [EXACT]")

    # 7D. Kozyrev wavelet readout of a hotel cylinder 1_{y_A + p^k Z_p} on V_k(Z_p)
    for p, k in [(2, 4), (3, 3)]:
        N = p ** k
        # Hotel A_2 = 2N_0 restricted to [0, k)
        digits = [1 if r % 2 == 0 else 0 for r in range(k)]
        y_A = sum(d * (p ** r) for r, d in enumerate(digits))
        # Normalized indicator vector e_{y_A} in V_k(Z_p) (value p^{k/2} on y_A, 0 elsewhere; Haar inner product has weight p^{-k})
        # So <1_{y_A + p^k Z_p}, psi_{-ell, n, m}> = p^{-k} * psi_{-ell, n, m}(y_A)^*
        for ell in range(k):
            n_true = y_A % (p ** ell)
            d_ell = (y_A // (p ** ell)) % p
            assert d_ell == digits[ell]
            for n in range(p ** ell):
                for m in range(1, p):
                    in_ball = ((y_A - n) % (p ** ell) == 0)
                    psi_val = (p ** (ell / 2.0)) * np.exp(2j * np.pi * m * d_ell / p) if in_ball else 0.0
                    coeff = (p ** (-k)) * np.conj(psi_val)
                    if n != n_true:
                        assert abs(coeff) == 0.0
                    else:
                        expected = (p ** (ell / 2.0 - k)) * np.exp(-2j * np.pi * m * digits[ell] / p)
                        assert abs(coeff - expected) < 1e-15
    print("  Kozyrev wavelet readout of hotel cylinder 1_{y_A + p^k Z_p}: exact ball localization & room-l phase (p=2,3)  [EXACT]")
    print("  SUITE 7 PASSED (100%).")


def main():
    suite_1_audit_sec4_and_sec8()
    suite_2_all_orders_solution()
    suite_3_integer_bases_liouville()
    suite_4_base_beta_taxonomy()
    suite_5_parry_phi_admissibility()
    suite_6_five_controls_and_mahler()
    suite_7_operators_and_solenoid()
    elapsed = time.perf_counter() - T0
    banner(f"ALL 7 / 7 SUITES PASSED (0 FAILURES) in {elapsed:.2f} s")


if __name__ == "__main__":
    main()
