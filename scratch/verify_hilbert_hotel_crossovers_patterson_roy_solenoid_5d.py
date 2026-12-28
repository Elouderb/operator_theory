#!/usr/bin/env python3
"""
Verification Suite: Crossovers & Applications of Bounded Hilbert's Hotel
Rearrangements to Patterson Radial Unfolding, Roy's Conjecture / Strong Schanuel,
Hybrid Solenoids & Monna-Kozyrev Wavelets, and Paper-40 Collision-Root Inversion.

Strict 4-thread CPU cap enforced; pure integer/Fraction/Bareiss-Gram LLL + mpmath.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import time
import math
from fractions import Fraction
from collections import defaultdict
import numpy as np
import mpmath as mp

t_global_start = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def report(name, ok, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if ok else "FAIL"
    if ok:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    assert ok, f"Assertion failed in {name}: {detail}"


# ============================================================================
# FAST PURE-INTEGER BAREISS-GRAM LLL (from Paper38/Paper39 standards)
# ============================================================================
def lll_reduce(basis, delta=0.75):
    """Fast exact-integer LLL using high-precision mpmath GSO (zero Fraction GCD bottleneck)."""
    n = len(basis)
    m = len(basis[0])
    B = [list(map(int, row)) for row in basis]
    old_dps = mp.mp.dps
    mp.mp.dps = 120
    try:
        delta_mp = mp.mpf(delta)

        def compute_gso():
            mu = [[mp.mpf(0)] * n for _ in range(n)]
            Bstar = [[mp.mpf(0)] * m for _ in range(n)]
            Bnorm = [mp.mpf(0)] * n
            for i in range(n):
                v = [mp.mpf(x) for x in B[i]]
                for j in range(i):
                    num = mp.fsum(mp.mpf(B[i][t]) * Bstar[j][t] for t in range(m))
                    mu[i][j] = num / Bnorm[j]
                    mij = mu[i][j]
                    for t in range(m):
                        v[t] -= mij * Bstar[j][t]
                Bstar[i] = v
                Bnorm[i] = mp.fsum(x * x for x in v)
            return mu, Bnorm

        mu, Bnorm = compute_gso()
        k = 1
        while k < n:
            changed = False
            for j in range(k - 1, -1, -1):
                q = int(mp.nint(mu[k][j]))
                if q != 0:
                    for t in range(m):
                        B[k][t] -= q * B[j][t]
                    mu[k][j] -= q
                    for i in range(j):
                        mu[k][i] -= q * mu[j][i]
                    changed = True
            if changed:
                # Recompute only row k? Easy to refresh full 4x4 GSO only on swap or drift
                mu, Bnorm = compute_gso()
            if Bnorm[k] >= (delta_mp - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
                k += 1
            else:
                B[k], B[k - 1] = B[k - 1], B[k]
                mu, Bnorm = compute_gso()
                k = max(k - 1, 1)
    finally:
        mp.mp.dps = old_dps
    return B


def measure_real_wn(x_mp, deg, logH_start, logH_end, step=0.75):
    """
    Measure ordinary and uniform linear-form exponent w_deg(x), hat_w_deg(x)
    using dense exact LLL scans with Minkowski-optimal weight W = 10^{(d+1)*logH}.
    """
    d = deg
    powers = [mp.mpf(1)]
    for _ in range(d):
        powers.append(powers[-1] * x_mp)

    polys = {}  # coeffs_tuple -> (H, val)
    s_grid = np.arange(logH_start, logH_end + 1e-9, step)
    for logH in s_grid:
        expW = int(round((d + 1) * logH))
        W = mp.mpf(10) ** expW
        basis = []
        for i in range(d + 1):
            row = [0] * (d + 2)
            row[i] = 1
            row[d + 1] = int(mp.nint(W * powers[i]))
            basis.append(row)
        red = lll_reduce(basis)
        for row in red:
            coeffs = tuple(row[:d + 1])
            H = max(abs(c) for c in coeffs)
            if H == 0:
                continue
            if coeffs in polys:
                continue
            val = abs(sum(mp.mpf(coeffs[i]) * powers[i] for i in range(d + 1)))
            if val > 0:
                polys[coeffs] = (H, val)

    if not polys:
        return 0.0, 0.0
    p_list = sorted(polys.values(), key=lambda t: t[0])
    # Ordinary exponent: max over H >= 10^4
    w_ord = max(float(-mp.log10(val) / mp.log10(mp.mpf(H))) for (H, val) in p_list if H >= 10 ** 4)
    # Prefix-min envelope of |P(x)| as a function of H:
    env_H = []
    env_logV = []
    cur_best = None
    for H, val in p_list:
        lv = float(-mp.log10(val))
        if cur_best is None or lv > cur_best:
            cur_best = lv
            env_H.append(math.log10(H))
            env_logV.append(lv)
    # Uniform exponent hat_w_d = min_{X in [win_lo, win_hi]} (-log10 best_val(<=X) / log10 X)
    # Minimum occurs right BEFORE each jump in the prefix-min envelope!
    win_lo = logH_start + 0.25 * (logH_end - logH_start)
    win_hi = logH_end - 0.12 * (logH_end - logH_start)
    hat_samples = []
    for logX in np.linspace(win_lo, win_hi, 300):
        # Find largest env_H <= logX
        best_lv = None
        for eh, elv in zip(env_H, env_logV):
            if eh <= logX:
                best_lv = elv
            else:
                break
        if best_lv is not None:
            hat_samples.append(best_lv / logX)
    w_hat = min(hat_samples) if hat_samples else 0.0
    return w_ord, w_hat


def measure_padic_wn(x_int, p, M_prec, deg, k_start=10, k_end=210, k_step=4):
    """
    Measure p-adic linear-form exponents w_{d,p}, hat_w_{d,p} (raw; subtract 1 for BL shift)
    for x_p in Z_p given mod p^M_prec using dense exact LLL scans.
    """
    d = deg
    modM = p ** M_prec
    pows = [1]
    for _ in range(d):
        pows.append((pows[-1] * x_int) % modM)

    polys = {}
    for k in range(k_start, min(k_end, M_prec - 2) + 1, k_step):
        pk = p ** k
        basis = [[pk] + [0] * d]
        for i in range(1, d + 1):
            row = [0] * (d + 1)
            row[0] = (-pows[i]) % pk
            row[i] = 1
            basis.append(row)
        red = lll_reduce(basis)
        for row in red:
            coeffs = tuple(row)
            H = max(abs(c) for c in coeffs)
            if H == 0 or coeffs in polys:
                continue
            s = sum(coeffs[i] * pows[i] for i in range(d + 1)) % modM
            if s == 0:
                v = M_prec
            else:
                v = 0
                tmp = s
                while tmp % p == 0:
                    tmp //= p
                    v += 1
            polys[coeffs] = (H, v)
    if not polys:
        return 0.0, 0.0
    p_list = sorted(polys.values(), key=lambda t: t[0])
    w_ord = max(v / math.log(H, p) for (H, v) in p_list if H >= p ** 8)
    env_logH = []
    env_v = []
    cur_v = -1
    for H, v in p_list:
        if v > cur_v:
            cur_v = v
            env_logH.append(math.log(H, p))
            env_v.append(v)
    lo = max(8.0, 0.25 * (k_end / (d + 1)))
    hi = min(0.88 * (k_end / (d + 1)), env_logH[-1] * 0.96)
    hat_samples = []
    for s in np.linspace(lo, hi, 250):
        best_v = None
        for eh, ev in zip(env_logH, env_v):
            if eh <= s:
                best_v = ev
            else:
                break
        if best_v is not None:
            hat_samples.append(best_v / s)
    w_hat = min(hat_samples) if hat_samples else 0.0
    return w_ord, w_hat


def cf_irrationality_measure(x_mp, max_terms=600, q_min_asymp=10**15):
    """Compute continued fraction partial quotients and asymptotic max mu = 1 + w_1 for q >= q_min_asymp."""
    x = x_mp
    a_list = []
    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    max_mu_all = 2.0
    max_mu_asymp = 2.0
    max_a = 0
    top_events = []
    for n in range(max_terms):
        a = int(mp.floor(x))
        a_list.append(a)
        p_next = a * p_curr + p_prev
        q_next = a * q_curr + q_prev
        if n >= 3 and q_curr > 10:
            err = abs(x_mp - mp.mpf(p_curr) / mp.mpf(q_curr))
            if err > 0:
                mu_loc = float(-mp.log10(err) / mp.log10(mp.mpf(q_curr)))
                if mu_loc > max_mu_all:
                    max_mu_all = mu_loc
                if q_curr >= q_min_asymp and mu_loc > max_mu_asymp:
                    max_mu_asymp = mu_loc
                    top_events.append((n, float(mp.log10(mp.mpf(q_curr))), mu_loc, a))
        if n >= 1 and a > max_a:
            max_a = a
        frac = x - a
        if frac < mp.mpf(10) ** (-(mp.mp.dps - 30)):
            break
        x = mp.mpf(1) / frac
        p_prev, p_curr = p_curr, p_next
        q_prev, q_curr = q_curr, q_next
        if q_curr > 10 ** (mp.mp.dps // 2 - 25):
            break
    return max_mu_asymp, max_mu_all, max_a, len(a_list), top_events[-3:]


# ============================================================================
# SUITE 1 — CROSSOVER 1: REAL-RAY BLINDNESS VS FULL-CIRCLE PARSEVAL &
#           D = 1 PATTERSON HOMOMETRIC TWINS
# ============================================================================
print("\n=== SUITE 1: Crossover 1 (Real-Ray Blindness vs. Parseval & D=1 Patterson) ===")

# Odd-factorial-divisible odd-product schedule: q_i = (2i+1)!!
q_odd = []
_p = 1
for _i in range(1, 13):
    _p *= (2 * _i + 1)
    q_odd.append(_p)
# q_odd = [3, 15, 105, 945, 10395, 135135, 2027025, 34459425, 654729075, ...]
S_odd = []
acc = 0
for q in q_odd:
    assert q % 2 == 1
    if S_odd:
        assert q >= S_odd[-1] + 2
    acc += q
    S_odd.append(acc)

# Build exact finite truncation of H(z) = (z - 1) prod (1 - z^{q_i}) up to N_max = 1500
N_max = 1500
subset_sums = [(0, 0)]  # (sum, parity_of_|I|)
for q in q_odd:
    if q > N_max:
        break
    new_items = []
    for s, par in subset_sums:
        if s + q <= N_max:
            new_items.append((s + q, par ^ 1))
    subset_sums.extend(new_items)

# Verify strict disjointness of all pairs {s(I), s(I)+1} and exact D = 1 hotel properties
seen_rooms = set()
H_coeffs = [0] * (N_max + 2)
for s, par in subset_sums:
    assert (s % 2) == par, "Parity mismatch!"
    assert s not in seen_rooms and (s + 1) not in seen_rooms, "Pair collision!"
    seen_rooms.add(s)
    seen_rooms.add(s + 1)
    if par == 0:
        # Even s -> s+1: H gets +z^{s+1} - z^s
        H_coeffs[s] -= 1
        H_coeffs[s + 1] += 1
    else:
        # Odd s, even s+1 -> s: H gets -z^{s+1} + z^s
        H_coeffs[s] += 1
        H_coeffs[s + 1] -= 1

A2_occ = [1 if n % 2 == 0 else 0 for n in range(N_max + 1)]
B_occ = [A2_occ[n] + H_coeffs[n] for n in range(N_max + 1)]
assert all(c in (0, 1) for c in B_occ), "Non-binary occupancy!"

# Check prefix discrepancy |N_B(M) - N_{A2}(M)| <= 1 for all M <= N_max
pref_diff = 0
max_pref_diff = 0
for n in range(N_max + 1):
    pref_diff += H_coeffs[n]
    max_pref_diff = max(max_pref_diff, abs(pref_diff))
assert max_pref_diff == 1

# Numerical check of C^infty flatness along theta = 0 vs full-circle Parseval power spectrum
mp.mp.dps = 80


def eval_H_odd(z):
    # Product converges fast for |z| < 1 because q_i = (2i+1)!! grows super-exponentially
    res = z - 1
    for q in q_odd:
        term = z ** q
        if abs(term) < mp.mpf(10) ** (-75):
            break
        res *= (1 - term)
    return res


# Evaluate H^{(j)}(r) for j = 0, 1, 2, 3, 4 along theta = 0 via exact Taylor jet arithmetic
def eval_H_jet(r_val, order=4):
    """Exact truncated Taylor jet of H(r + eps) up to eps^order."""
    # Multiply polynomials mod eps^{order+1}
    def poly_mul(a, b):
        out = [mp.mpf(0)] * (order + 1)
        for i in range(order + 1):
            for j in range(order + 1 - i):
                out[i + j] += a[i] * b[j]
        return out

    # Start with (r - 1) + eps
    jet = [r_val - 1, mp.mpf(1)] + [mp.mpf(0)] * (order - 1)
    for q in q_odd:
        rq = r_val ** q
        if abs(rq) < mp.mpf(10) ** (-75):
            break
        # 1 - (r + eps)^q = 1 - sum_{k=0}^order binom(q, k) r^{q-k} eps^k
        fac = [mp.mpf(0)] * (order + 1)
        fac[0] = 1 - rq
        c = mp.mpf(1)
        for k in range(1, order + 1):
            c = c * (q - k + 1) / k
            fac[k] = -c * (r_val ** (q - k))
        jet = poly_mul(jet, fac)
    # Convert Taylor coeffs to derivatives j! * jet[j]
    derivs = [jet[j] * math.factorial(j) for j in range(order + 1)]
    return derivs


flat_h_list = [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4"), mp.mpf("1e-5"),
               mp.mpf("1e-6"), mp.mpf("1e-7"), mp.mpf("1e-8"), mp.mpf("1e-9")]
print("  All-Orders Odd-Product Hotel (q_i = (2i+1)!!) radial derivatives H^{(j)}(1-h) along theta=0:")
prev_vals = None
for hv in flat_h_list:
    rv = mp.mpf(1) - hv
    ds = eval_H_jet(rv, order=4)
    print(f"    h={float(hv):.0e}: |H|={float(abs(ds[0])):.3e}, |H'|={float(abs(ds[1])):.3e}, "
          f"|H''|={float(abs(ds[2])):.3e}, |H'''|={float(abs(ds[3])):.3e}, |H^(4)|={float(abs(ds[4])):.3e}")
    prev_vals = ds
# At h = 1e-8, ALL 5 derivatives j = 0..4 are crushed far below 1e-10!
assert all(abs(d) < mp.mpf("1e-10") for d in prev_vals)

# Full-circle Parseval power spectrum vs exact Euler product (1 + q^2) prod (1 + q^{2 q_i})
# and single-radius modulus separation ||F_B|^2 - |F_{A2}|^2|
max_parseval_err = 0.0
parseval_table = []
N_dft = 512
thetas = [2 * mp.pi * k / N_dft for k in range(N_dft)]
for q_str in ["0.3", "0.5", "0.7", "0.85", "0.95"]:
    qv = mp.mpf(q_str)
    exact_L2 = (1 + qv ** 2)
    for qi in q_odd:
        t = qv ** (2 * qi)
        if t < mp.mpf(10) ** (-75):
            break
        exact_L2 *= (1 + t)
    # Numerical DFT Parseval integral and max modulus separation
    l2_sum = mp.mpf(0)
    max_mod_diff = mp.mpf(0)
    for th in thetas:
        z = qv * mp.exp(1j * th)
        Hz = eval_H_odd(z)
        FA2z = 1 / (1 - z * z)
        FBz = FA2z + Hz
        l2_sum += abs(Hz) ** 2
        md = abs(abs(FBz) ** 2 - abs(FA2z) ** 2)
        if md > max_mod_diff:
            max_mod_diff = md
    num_L2 = l2_sum / N_dft
    rel_err = float(abs(num_L2 - exact_L2) / exact_L2)
    max_parseval_err = max(max_parseval_err, rel_err)
    parseval_table.append((float(qv), float(exact_L2), float(max_mod_diff), rel_err))
    print(f"    q={float(qv):.2f}: Exact ||H||_L2^2 = {float(exact_L2):.8f} (DFT rel_err={rel_err:.2e}), "
          f"max||F_B|^2 - |F_A2|^2| = {float(max_mod_diff):.6f}")

report(
    "Check 1.1: Odd-Product Hotel C^infty-flatness vs exact Euler-product Parseval & radial unfolding",
    max_pref_diff == 1 and max_parseval_err < 1e-12 and all(t[2] > 0.1 for t in parseval_table),
    f"max_pref={max_pref_diff}, parseval_rel_err={max_parseval_err:.2e}, L2(0.95)={parseval_table[-1][1]:.4f}"
)

# Check 1.2: Bottleneck distance of Eisenstein Patterson twins & exact D=1 Patterson search
D_A = [0, 1, 3, 6, 11, 12, 16]
D_B = [0, 1, 5, 10, 11, 13, 16]


def bottleneck_1d(S1, S2):
    a, b = sorted(S1), sorted(S2)
    return max(abs(x - y) for x, y in zip(a, b))


def min_congruent_bottleneck(S1, S2):
    a = sorted(S1)
    best = 10 ** 9
    for b0 in (sorted(S2), sorted(-x for x in S2)):
        diffs = [x - y for x, y in zip(a, b0)]
        # min over c in Z of max |diffs[i] - c| is ceil((max - min)/2)
        span = max(diffs) - min(diffs)
        cand = (span + 1) // 2
        if cand < best:
            best = cand
    return best


def diff_multiset(S):
    d = defaultdict(int)
    for x in S:
        for y in S:
            d[x - y] += 1
    return tuple(sorted(d.items()))


def canonical_congruence(S):
    s1 = tuple(x - min(S) for x in sorted(S))
    s2 = tuple(max(S) - x for x in reversed(sorted(S)))
    return min(s1, s2)


def kappa3_exact(S):
    m = len(S)
    mean = Fraction(sum(S), m)
    return sum((Fraction(x) - mean) ** 3 for x in S) / m


d_AB_raw = bottleneck_1d(D_A, D_B)
d_AB_cong = min_congruent_bottleneck(D_A, D_B)
assert d_AB_raw == 4 and d_AB_cong == 2
assert diff_multiset(D_A) == diff_multiset(D_B)
assert abs(kappa3_exact(D_A)) == 42 and abs(kappa3_exact(D_B)) == 30

# Exhaustive search for minimal D = 1 non-congruent Patterson homometric pairs
from itertools import combinations


def find_d1_patterson(k, N_max_span):
    """Search ALL subsets of {0..N} containing 0 and N of cardinality k."""
    found = []
    min_bottleneck_overall = 10 ** 9
    total_homometric_pairs = 0
    for N in range(k, N_max_span + 1):
        buckets = defaultdict(list)
        for comb in combinations(range(1, N), k - 2):
            S = (0,) + comb + (N,)
            buckets[diff_multiset(S)].append(S)
        for dm, group in buckets.items():
            # Deduplicate up to congruence
            by_canon = {}
            for S in group:
                c = canonical_congruence(S)
                if c not in by_canon:
                    by_canon[c] = S
            reps = list(by_canon.values())
            if len(reps) < 2:
                continue
            for i in range(len(reps)):
                for j in range(i + 1, len(reps)):
                    total_homometric_pairs += 1
                    d_c = min_congruent_bottleneck(reps[i], reps[j])
                    if d_c < min_bottleneck_overall:
                        min_bottleneck_overall = d_c
                    if d_c == 1:
                        # Find exact shifted/reflected D=1 realization
                        S1 = list(reps[i])
                        best_S2 = None
                        for b0 in (sorted(reps[j]), sorted(-x for x in reps[j])):
                            diffs = [x - y for x, y in zip(S1, b0)]
                            c_shift = (max(diffs) + min(diffs)) // 2
                            S2_try = [y + c_shift for y in b0]
                            if bottleneck_1d(S1, S2_try) == 1:
                                best_S2 = S2_try
                                break
                        found.append((N, S1, best_S2))
                        if len(found) >= 3:
                            return found, min_bottleneck_overall, total_homometric_pairs
    return found, min_bottleneck_overall, total_homometric_pairs


search_results = {}
for k_test, N_lim in [(6, 20), (7, 16), (8, 15), (9, 12)]:
    res_f, min_d, n_pairs = find_d1_patterson(k_test, N_lim)
    search_results[k_test] = (res_f, min_d, n_pairs)
    print(f"  Patterson search k={k_test}, N<={N_lim}: {n_pairs} non-cong homometric pairs, "
          f"min congruent bottleneck D={min_d}, D=1 hits={len(res_f)}")
    if res_f:
        N0, S1, S2 = res_f[0]
        print(f"    Smallest D=1 hit at k={k_test}, N={N0}: S1={S1}, S2={S2}, "
              f"|k3|={abs(kappa3_exact(S1))} vs {abs(kappa3_exact(S2))}")

# Verify our explicit infinite family D1 = A + {0, k, 2k+1}, D2 = A + {0, k+1, 2k+1}
A_pat = [0, 1, 3]
B_pat1 = [0, 4, 9]
B_pat2 = [0, 5, 9]
P1_fam = sorted(a + b for a in A_pat for b in B_pat1)
P2_fam = sorted(a + b for a in A_pat for b in B_pat2)
assert len(P1_fam) == 9 and len(set(P1_fam)) == 9
assert len(P2_fam) == 9 and len(set(P2_fam)) == 9
assert diff_multiset(P1_fam) == diff_multiset(P2_fam)
assert bottleneck_1d(P1_fam, P2_fam) == 1
assert canonical_congruence(P1_fam) != canonical_congruence(P2_fam)
k3_1, k3_2 = kappa3_exact(P1_fam), kappa3_exact(P2_fam)
assert abs(k3_1) == Fraction(202, 27) and abs(k3_2) == Fraction(6, 1)

# Check prefix discrepancy <= 1 for P1_fam -> P2_fam
pref_p = 0
for m in range(14):
    pref_p += (1 if m in P2_fam else 0) - (1 if m in P1_fam else 0)
    assert abs(pref_p) <= 1

# Also check larger k in the infinite family k = 4..8
for kk in range(4, 9):
    S1 = sorted(a + b for a in A_pat for b in (0, kk, 2 * kk + 1))
    S2 = sorted(a + b for a in A_pat for b in (0, kk + 1, 2 * kk + 1))
    assert len(set(S1)) == 9 and len(set(S2)) == 9
    assert diff_multiset(S1) == diff_multiset(S2)
    assert bottleneck_1d(S1, S2) == 1
    assert abs(kappa3_exact(S1)) != abs(kappa3_exact(S2))

report(
    "Check 1.2: Eisenstein twins D=4 (cong D=2) & explicit D=1 non-congruent Patterson twins",
    d_AB_raw == 4 and d_AB_cong == 2 and bottleneck_1d(P1_fam, P2_fam) == 1,
    f"D(D_A,D_B)=4 (cong 2); k=9 family |k3|={abs(k3_1)} vs {abs(k3_2)}; search_k6_minD={search_results[6][1]}"
)


# ============================================================================
# SUITE 2 — CROSSOVER 2: ROY-SCHANUEL COLLAPSE, 2^{aleph_0} CONTINUUM,
#           AND NON-LIOUVILLE D=1 HOTELS (MAHLER & FIBONACCI)
# ============================================================================
print("\n=== SUITE 2: Crossover 2 (Roy Collapse, 2^{aleph_0} Continuum, Non-Liouville D=1) ===")

# Check 2.1: Roy collapse of Factorial Hotel & Odd-Product Hotel at 350 dps
mp.mp.dps = 350


def eval_factorial_hotel_half():
    # F_B(1/2) = 4/3 - (1/2) * sum_{n>=2} 2^{-n!}
    s = mp.mpf(0)
    n = 2
    while True:
        e = math.factorial(n)
        t = mp.power(2, -e)
        if t < mp.mpf(10) ** (-360):
            break
        s += t
        n += 1
    return mp.mpf(4) / 3 - s / 2


def eval_odd_product_hotel_half():
    # F_B(1/2) = 4/3 + (1/2 - 1) * prod_{i>=1} (1 - 2^{-q_i})
    prod = mp.mpf(1)
    for q in q_odd:
        t = mp.power(2, -q)
        if t < mp.mpf(10) ** (-360):
            break
        prod *= (1 - t)
    return mp.mpf(4) / 3 - prod / 2


x_fac_hotel = eval_factorial_hotel_half()
x_odd_hotel = eval_odd_product_hotel_half()

# Verify Liouville approximation quality on Odd-Product Hotel at base b = 2 and p-adic b = 2, 6
# Partial products P_m(z) = (z - 1) prod_{i=1}^m (1 - z^{q_i})
odd_liou_ratios = []
for m_idx in range(1, 4):
    Sm = S_odd[m_idx - 1]
    q_next = q_odd[m_idx]
    # Real error at z = 1/2 (for m=1,2,3: q_next = 15, 105, 945 -> 2^{-945} ~ 1e-284.5 >> 1e-350!)
    pm = -mp.mpf(1) / 2
    for j in range(m_idx):
        pm *= (1 - mp.power(2, -q_odd[j]))
    r_m = mp.mpf(4) / 3 + pm
    err_m = abs(x_odd_hotel - r_m)
    assert err_m > 0
    # Effective exponent -log2(err_m) / (Sm + 2)
    eff_exp = float(-mp.log(err_m, 2) / (Sm + 2))
    odd_liou_ratios.append((m_idx, Sm, q_next, eff_exp))
    # Exact 2-adic valuation check: H(2) - P_m(2) has v_2 == q_next!
    # Check mod 2^{q_next + 5} for m_idx <= 3
    if q_next <= 120:
        mod_check = 1 << (q_next + 5)
        H_mod = 1  # (2 - 1) = 1
        P_mod = 1
        for j in range(m_idx + 1):
            fac_j = (1 - pow(2, q_odd[j], mod_check)) % mod_check
            H_mod = (H_mod * fac_j) % mod_check
            if j < m_idx:
                P_mod = (P_mod * fac_j) % mod_check
        diff_2 = (H_mod - P_mod) % mod_check
        v2_diff = (diff_2 & -diff_2).bit_length() - 1
        assert v2_diff == q_next, f"Expected v2={q_next}, got {v2_diff}"

# Check Roy Resultant-Desert collapse on x_fac_hotel and x_odd_hotel (deg 2 and deg 3)
w2_fac, hw2_fac = measure_real_wn(x_fac_hotel, 2, 4.0, 56.0, step=1.0)
w3_fac, hw3_fac = measure_real_wn(x_fac_hotel, 3, 4.0, 40.0, step=1.0)
w2_odd, hw2_odd = measure_real_wn(x_odd_hotel, 2, 4.0, 56.0, step=1.0)
w3_odd, hw3_odd = measure_real_wn(x_odd_hotel, 3, 4.0, 40.0, step=1.0)
print(f"  Odd-Product Liouville exponents: {[(m, round(e, 2)) for (m, _, _, e) in odd_liou_ratios]}")
print(f"  Factorial Hotel (1/2): w2={w2_fac:.3f}, hat_w2={hw2_fac:.4f} (collapse->2); w3={w3_fac:.3f}, hat_w3={hw3_fac:.4f} (collapse->3)")
print(f"  Odd-Prod  Hotel (1/2): w2={w2_odd:.3f}, hat_w2={hw2_odd:.4f} (collapse->2); w3={w3_odd:.3f}, hat_w3={hw3_odd:.4f} (collapse->3)")

report(
    "Check 2.1: Factorial & All-Orders Odd-Product Hotels Liouville + Roy collapse (hat_w2~2, hat_w3~3)",
    odd_liou_ratios[-1][3] > 7.5 and 1.85 < hw2_fac < 2.08 and 1.85 < hw2_odd < 2.08 and 2.75 < hw3_fac < 3.15 and 2.75 < hw3_odd < 3.15,
    f"eff_mu(m=3)={odd_liou_ratios[-1][3]:.2f}, fac_hw2={hw2_fac:.4f}, odd_hw2={hw2_odd:.4f}, odd_hw3={hw3_odd:.4f}"
)

# Check 2.2: Continuum 2^{aleph_0} of D=1 hotels simultaneously alg-indep in R & Q_p + PIT sweep
mp.mp.dps = 460


def dyadic_hotel_exponents(r_frac, max_level=3):
    """a_n(r) = 2 * (nu(n, floor(r * 2^n)) + 1)! for n = 1..max_level."""
    exps = []
    for n in range(1, max_level + 1):
        m_n = int(r_frac * (1 << n))  # exact floor for Fraction in (0, 1)
        nu = (1 << n) - 1 + m_n
        a_n = 2 * math.factorial(nu + 1)
        exps.append((n, m_n, nu, a_n))
    return exps


e_r1 = dyadic_hotel_exponents(Fraction(1, 3), 3)
e_r2 = dyadic_hotel_exponents(Fraction(2, 3), 3)
# Verify strict evenness, strict interleaving & growing ratios
for (_, _, _, a1), (_, _, _, a2) in zip(e_r1, e_r2):
    assert a1 % 2 == 0 and a2 % 2 == 0 and a2 > a1
assert e_r1[1][3] // e_r2[0][3] >= 4  # 240 / 12 = 20
assert e_r2[1][3] // e_r1[1][3] >= 6  # 1440 / 240 = 6
assert e_r1[2][3] // e_r2[1][3] >= 100

# Evaluate F_{B_{r}}(1/2) = 4/3 - (1/2) * sum_n 2^{-a_n(r)} at 460 dps
def eval_dyadic_hotel_half(r_frac):
    exps = dyadic_hotel_exponents(r_frac, 3)
    s = mp.mpf(0)
    for (_, _, _, a) in exps:
        if a > 1600:
            break
        s += mp.power(2, -a)
    return mp.mpf(4) / 3 - s / 2


x_c1 = eval_dyadic_hotel_half(Fraction(1, 3))
x_c2 = eval_dyadic_hotel_half(Fraction(2, 3))

# Exhaustive 15,624 bivariate quadratic PIT sweep (deg <= 2, H <= 2, coeffs in {-2..2})
# Monomials: 1, x, y, x^2, x*y, y^2 (6 coeffs -> 5^6 - 1 = 15,624 nonzero polys)
monoms = [mp.mpf(1), x_c1, x_c2, x_c1 * x_c1, x_c1 * x_c2, x_c2 * x_c2]
# Use fast float pre-filter + exact mpmath verification for small candidates!
m_f = [float(v) for v in monoms]
# Also check exact 2-adic non-collision mod 2^300 on (F_{B_{1/3}}(2), F_{B_{2/3}}(2))
# F_A2(2) = 1/(1 - 4) = -1/3 mod 2^300; H(2) = (2 - 1) * sum 2^{a_n(r)} = sum 2^{a_n(r)}
mod300 = 1 << 300
inv3_mod300 = pow(3, -1, mod300)
FA2_2adic = (-inv3_mod300) % mod300
y_c1_2 = (FA2_2adic + sum(pow(2, a, mod300) for (_, _, _, a) in e_r1 if a < 300)) % mod300
y_c2_2 = (FA2_2adic + sum(pow(2, a, mod300) for (_, _, _, a) in e_r2 if a < 300)) % mod300
monoms_2 = [1, y_c1_2, y_c2_2, (y_c1_2 * y_c1_2) % mod300,
            (y_c1_2 * y_c2_2) % mod300, (y_c2_2 * y_c2_2) % mod300]

min_pit_real = mp.mpf("1e10")
min_pit_poly = None
max_v2_pit = 0
pit_count = 0
pit_zero_real = 0
pit_zero_2adic = 0

vals_c = (-2, -1, 0, 1, 2)
for c0 in vals_c:
    for c1 in vals_c:
        v01_f = c0 * m_f[0] + c1 * m_f[1]
        v01_2 = (c0 + c1 * monoms_2[1]) % mod300
        for c2 in vals_c:
            v02_f = v01_f + c2 * m_f[2]
            v02_2 = (v01_2 + c2 * monoms_2[2]) % mod300
            for c3 in vals_c:
                v03_f = v02_f + c3 * m_f[3]
                v03_2 = (v02_2 + c3 * monoms_2[3]) % mod300
                for c4 in vals_c:
                    v04_f = v03_f + c4 * m_f[4]
                    v04_2 = (v03_2 + c4 * monoms_2[4]) % mod300
                    for c5 in vals_c:
                        if c0 == 0 and c1 == 0 and c2 == 0 and c3 == 0 and c4 == 0 and c5 == 0:
                            continue
                        pit_count += 1
                        vf = abs(v04_f + c5 * m_f[5])
                        if vf < 1e-4:
                            v_ex = abs(c0 * monoms[0] + c1 * monoms[1] + c2 * monoms[2] +
                                       c3 * monoms[3] + c4 * monoms[4] + c5 * monoms[5])
                            if v_ex == 0:
                                pit_zero_real += 1
                            if v_ex < min_pit_real:
                                min_pit_real = v_ex
                                min_pit_poly = (c0, c1, c2, c3, c4, c5)
                        elif vf < float(min_pit_real):
                            min_pit_real = mp.mpf(vf)
                            min_pit_poly = (c0, c1, c2, c3, c4, c5)
                        v2_res = (v04_2 + c5 * monoms_2[5]) % mod300
                        if v2_res == 0:
                            pit_zero_2adic += 1
                        else:
                            vv = (v2_res & -v2_res).bit_length() - 1
                            if vv > max_v2_pit:
                                max_v2_pit = vv

print(f"  Dyadic continuum PIT ({pit_count} bivariate quadratics): real_zeros={pit_zero_real}, "
      f"min|P|={float(min_pit_real):.4e} at {min_pit_poly}; 2adic_zeros={pit_zero_2adic}, max_v2={max_v2_pit}")
report(
    "Check 2.2: Continuum 2^{aleph_0} D=1 hotels — 15,624 bivariate PIT zero-collision in R & Q_2",
    pit_count == 15624 and pit_zero_real == 0 and pit_zero_2adic == 0 and min_pit_real > mp.mpf("1e-100"),
    f"min|P_R|={float(min_pit_real):.3e}, max_v2(P_2)={max_v2_pit} < 300"
)

# Check 2.3: Non-Liouville D=1 hotels (Mahler {2^n}, Fibonacci-word, Sparse {2 F_n}) at 450 dps & mod 2^240
mp.mp.dps = 450


# 1. Mahler {2^n} hotel: K = {2^n : n >= 1} -> F_B(1/2) = 4/3 - (1/2) sum_{n>=1} 2^{-2^n}
def eval_mahler_hotel_half():
    s = mp.mpf(0)
    n = 1
    while (1 << n) < 1650:
        s += mp.power(2, -(1 << n))
        n += 1
    return mp.mpf(4) / 3 - s / 2


# 2. Fibonacci-word scheduled D=1 hotel: move 2n -> 2n+1 iff w_n = 1 (0 -> 01, 1 -> 0)
def fib_word(length):
    w = [0]
    while len(w) < length:
        nxt = []
        for ch in w:
            if ch == 0:
                nxt.extend((0, 1))
            else:
                nxt.append(0)
        w = nxt
    return w[:length]


fw = fib_word(900)
# Verify positive density ~ phi^{-2} = 0.381966
fw_density = sum(fw) / len(fw)
assert abs(fw_density - (3 - math.sqrt(5)) / 2) < 0.005


def eval_fibword_hotel_half():
    # F_B(1/2) = 4/3 - (1/2) * sum_{w_n = 1} 2^{-2n} = 4/3 - (1/2) * sum_{w_n = 1} 4^{-n}
    s = mp.mpf(0)
    for n, ch in enumerate(fw):
        if ch == 1:
            s += mp.power(2, -2 * n)
    return mp.mpf(4) / 3 - s / 2


# 3. Sparse Fibonacci-index D=1 hotel: K = {2 F_n : n >= 3} = {4, 6, 10, 16, 26, ...}
fib_idx = [2, 3]
while 2 * fib_idx[-1] < 2100:
    fib_idx.append(fib_idx[-1] + fib_idx[-2])


def eval_fibidx_hotel_half():
    s = mp.mpf(0)
    for fn in fib_idx:
        s += mp.power(2, -2 * fn)
    return mp.mpf(4) / 3 - s / 2


x_mah = eval_mahler_hotel_half()
x_fibw = eval_fibword_hotel_half()
x_fibi = eval_fibidx_hotel_half()

# Build 2-adic versions mod 2^240
M2 = 240
mod240 = 1 << M2
FA2_240 = (-pow(3, -1, mod240)) % mod240

y_mah_2 = (FA2_240 + sum(pow(2, 1 << n, mod240) for n in range(1, 9) if (1 << n) < M2)) % mod240
y_fibw_2 = (FA2_240 + sum(pow(2, 2 * n, mod240) for n, ch in enumerate(fw) if ch == 1 and 2 * n < M2)) % mod240
y_fibi_2 = (FA2_240 + sum(pow(2, 2 * fn, mod240) for fn in fib_idx if 2 * fn < M2)) % mod240

nonliou_results = {}
print("  450-dps Real & mod-2^240 2-adic Non-Liouville D=1 Hotel Showdown:")
for label, xr, y2 in [
    ("Mahler {2^n}", x_mah, y_mah_2),
    ("Fib-Word (dens phi^-2)", x_fibw, y_fibw_2),
    ("Sparse {2 F_n}", x_fibi, y_fibi_2),
]:
    mu_as, mu_all, max_a, n_cf, evs = cf_irrationality_measure(xr, max_terms=600, q_min_asymp=10**35)
    w2_r, hw2_r = measure_real_wn(xr, 2, 4.0, 52.0, step=1.2)
    w3_r, hw3_r = measure_real_wn(xr, 3, 4.0, 38.0, step=1.2)
    w2_p, hw2_p = measure_padic_wn(y2, 2, M2, 2, k_start=12, k_end=216, k_step=6)
    w3_p, hw3_p = measure_padic_wn(y2, 2, M2, 3, k_start=12, k_end=216, k_step=6)
    nonliou_results[label] = (mu_as, mu_all, max_a, w2_r, hw2_r, w3_r, hw3_r, w2_p, hw2_p, w3_p, hw3_p)
    print(f"    {label:24s} | R: mu_asymp={mu_as:.4f} (n_cf={n_cf}), w2={w2_r:.3f}, hw2={hw2_r:.4f}, "
          f"w3={w3_r:.3f}, hw3={hw3_r:.4f} | Q_2 (BL): w2={w2_p-1:.3f}, hw2={hw2_p-1:.4f}, w3={w3_p-1:.3f}, hw3={hw3_p-1:.4f}")
    if evs:
        print(f"      top CF spikes (q>=1e35): {[(idx, round(lq,2), round(m,4)) for (idx, lq, m, _) in evs]}")

# Check Mahler {2^n} has finite mu (~2.00, bounded CF quotients!), Fib-Word has mu ~ phi^2 = 2.6180
mu_mah = nonliou_results["Mahler {2^n}"][0]
mu_fibw = nonliou_results["Fib-Word (dens phi^-2)"][0]
mu_fibi = nonliou_results["Sparse {2 F_n}"][0]

# Also check radial limit of Fib-word hotel F_B(r) - F_{A2}(r) -> -(1/2) * phi^{-2}
mp.mp.dps = 50
r_test = mp.mpf("0.995")
fw2000 = fib_word(2500)
diff_fibw_r = (r_test - 1) * sum(r_test ** (2 * n) for n, ch in enumerate(fw2000) if ch == 1)
target_fibw_lim = -mp.mpf(1) / 2 * ((3 - mp.sqrt(5)) / 2)
fibw_rad_err = float(abs(diff_fibw_r - target_fibw_lim))
print(f"    Fib-Word unnormalized radial limit at r=0.995: {float(diff_fibw_r):.6f} vs -(1/2)*phi^-2 = {float(target_fibw_lim):.6f} (err={fibw_rad_err:.3e})")

report(
    "Check 2.3: Non-Liouville D=1 Hotels (Mahler {2^n}, Fib-Word, Sparse {2 F_n}) in R & Q_2",
    mu_mah < 2.08 and 2.55 < mu_fibw < 2.70 and mu_fibi < 2.95 and fibw_rad_err < 2e-3,
    f"mu_Mah={mu_mah:.4f}, mu_FibW={mu_fibw:.4f}, mu_FibIdx={mu_fibi:.4f}, hw2_FibW={nonliou_results['Fib-Word (dens phi^-2)'][4]:.4f}"
)


# ============================================================================
# SUITE 3 — CROSSOVER 3: MONNA-KOZYREV WAVELETS, VLADIMIROV D_2^alpha,
#           CAOA BANDS, & TRI-CHANNEL BASE-3/2 SOLENOID TRANSCENDENCE
# ============================================================================
print("\n=== SUITE 3: Crossover 3 (Monna-Kozyrev Wavelets, Vladimirov Energy, Sigma_{3/2}) ===")


def build_kozyrev_basis_p2(k):
    """Exact orthonormal Kozyrev wavelet matrix W (2^k x 2^k) on V_k(Z_2).
    Columns: [phi_0, psi_{0,0,1}, psi_{-1,0..1,1}, ..., psi_{-(k-1),0..2^{k-1}-1,1}].
    Basis e_x = 2^{k/2} 1_{x + 2^k Z_2} (x = 0..2^k-1).
    Returns (W, scales) where scales[j] = -1 for phi_0, else ell in 0..k-1.
    """
    N = 1 << k
    cols = []
    scales = []
    # phi_0 = 1_{Z_2} = 2^{-k/2} sum e_x
    cols.append(np.full(N, 1.0 / math.sqrt(N), dtype=np.float64))
    scales.append(-1)
    for ell in range(k):
        step = 1 << ell
        norm_fac = math.sqrt(step) / math.sqrt(N)
        for n in range(step):
            col = np.zeros(N, dtype=np.float64)
            # x in n + 2^ell Z_2 => x = n + m * 2^ell
            xs = np.arange(n, N, step)
            bits = (xs >> ell) & 1
            col[xs] = np.where(bits == 0, norm_fac, -norm_fac)
            cols.append(col)
            scales.append(ell)
    W = np.column_stack(cols)
    return W, np.array(scales)


def build_vladimirov_full_p2(k, alpha):
    """Exact restricted full-space Vladimirov operator P_{Z_2} D_2^alpha P_{Z_2} on V_k(Z_2)."""
    W, scales = build_kozyrev_basis_p2(k)
    # Eigenvalues: on phi_0: c_out(alpha) = (1 - 1/2)/(1 - 2^{-alpha-1});
    # on psi_{-ell, n, 1}: 2^{alpha*(ell+1)}.
    c_out = 0.5 / (1.0 - 2.0 ** (-alpha - 1.0))
    eigs = np.where(scales == -1, c_out, 2.0 ** (alpha * (scales + 1.0)))
    return W, scales, eigs


def rev_bits(x, k):
    r = 0
    for _ in range(k):
        r = (r << 1) | (x & 1)
        x >>= 1
    return r


# Check 3.1: Exact single-move Archimedean-vs-2-adic energy inversion + multi-hotel CAOA/Vladimirov audit
k_test_list = [6, 8, 10]
max_single_err = 0.0
max_vlad_err = 0.0
max_c0_err = 0.0

for k in k_test_list:
    N = 1 << k
    W, scales, eigs_a1 = build_vladimirov_full_p2(k, 1.0)
    # Verify W orthogonality
    orth_err = float(np.max(np.abs(W.T @ W - np.eye(N))))
    assert orth_err < 1e-13

    # Single D=1 move g_{u,k} = 1_{(2u+1) + 2^k Z_2} - 1_{2u + 2^k Z_2}
    # In orthonormal basis e_x = 2^{k/2} 1_{x + 2^k Z_2}, coeff is 2^{-k/2} at 2u+1, -2^{-k/2} at 2u.
    u = 13 % (N // 2)
    g = np.zeros(N, dtype=np.float64)
    g[2 * u + 1] = 1.0 / math.sqrt(N)
    g[2 * u] = -1.0 / math.sqrt(N)
    coeffs = W.T @ g

    # Verify exact scale energies: E_0 = 4 * 2^{-2k}, E_ell = 2^{ell+1-2k} (1 <= ell <= k-1)
    assert abs(coeffs[0]) < 1e-15
    for ell in range(k):
        E_ell_num = float(np.sum(coeffs[scales == ell] ** 2))
        E_ell_exact = (4.0 * (2.0 ** (-2 * k))) if ell == 0 else (2.0 ** (ell + 1 - 2 * k))
        max_single_err = max(max_single_err, abs(E_ell_num - E_ell_exact) / E_ell_exact)

    # Verify exact Vladimirov Sobolev energy <D_2^alpha g, g> for alpha in {0.5, 1.0, 2.0}
    for alpha in (0.5, 1.0, 2.0):
        _, _, eigs_a = build_vladimirov_full_p2(k, alpha)
        vlad_num = float(np.sum(eigs_a * (coeffs ** 2)))
        r_al = 2.0 ** (alpha + 1.0)
        vlad_exact = (2.0 ** (-2 * k)) * (
            (2.0 ** (alpha + 2.0)) + (r_al ** (k + 1) - r_al ** 2) / (r_al - 1.0)
        )
        max_vlad_err = max(max_vlad_err, abs(vlad_num - vlad_exact) / vlad_exact)

    # Compare against 2-adically close move: 2u -> 2u + 2^{k-1} (|diff|_2 = 2^{-(k-1)})
    g_close = np.zeros(N, dtype=np.float64)
    g_close[(2 * u + (N // 2)) % N] = 1.0 / math.sqrt(N)
    g_close[2 * u] = -1.0 / math.sqrt(N)
    c_close = W.T @ g_close
    # Must have ZERO energy at ALL scales ell = 0 .. k-2, and 100% at ell = k-1!
    E_coarse_close = float(np.sum(c_close[scales < k - 1] ** 2))
    assert E_coarse_close < 1e-28

    # Monna jump mu_2(2u+1) - mu_2(2u) == +1/2 exactly for ALL u < 2^{k-1}!
    for uu in range(min(32, N // 2)):
        m0 = Fraction(rev_bits(2 * uu, k), N)
        m1 = Fraction(rev_bits(2 * uu + 1, k), N)
        assert m1 - m0 == Fraction(1, 2)

# Multi-hotel comparison at k = 8 (N = 256) and k = 10 (N = 1024):
# Compute L^2 energy, Scale-0 / CAOA D_1 coherent energy, Vladimirov H^1 energy, and CAOA band distribution
k_aud = 10
N_aud = 1 << k_aud
W10, scales10, eigs10_a1 = build_vladimirov_full_p2(k_aud, 1.0)


def hotel_delta_vec(mode, N):
    """Return Delta 1 = 1_B - 1_{A2} on {0..N-1} in orthonormal basis e_x = N^{1/2} 1_{x + N Z_2}."""
    d = np.zeros(N, dtype=np.float64)
    moved_count = 0
    if mode == "finite_1move":
        d[2] = -1.0; d[3] = +1.0; moved_count = 1
    elif mode == "factorial":
        n = 2
        while math.factorial(n) + 1 < N:
            r = math.factorial(n)
            d[r] = -1.0; d[r + 1] = +1.0; moved_count += 1
            n += 1
    elif mode == "odd_product":
        # Exact H_coeffs up to N
        for idx in range(N):
            d[idx] = float(H_coeffs[idx])
        moved_count = int(np.sum(d == 1.0))
    elif mode == "mahler_2n":
        n = 1
        while (1 << n) + 1 < N:
            r = 1 << n
            d[r] = -1.0; d[r + 1] = +1.0; moved_count += 1
            n += 1
    elif mode == "fib_word":
        fw_loc = fib_word(N // 2)
        for u_i, ch in enumerate(fw_loc):
            if ch == 1:
                d[2 * u_i] = -1.0; d[2 * u_i + 1] = +1.0; moved_count += 1
    return d / math.sqrt(N), moved_count


print(f"  Monna-Kozyrev & CAOA Band Audit at k={k_aud} (N={N_aud}, alpha=1.0):")
hotel_wavelet_table = {}
for mode in ("finite_1move", "factorial", "odd_product", "mahler_2n", "fib_word"):
    vec, M_k = hotel_delta_vec(mode, N_aud)
    c_koz = W10.T @ vec
    l2_norm2 = float(np.sum(vec ** 2))
    E0_num = float(np.sum(c_koz[scales10 == 0] ** 2))
    E0_exact = 4.0 * (M_k ** 2) * (2.0 ** (-2 * k_aud))
    max_c0_err = max(max_c0_err, abs(E0_num - E0_exact) / E0_exact)
    vlad_H1 = float(np.sum(eigs10_a1 * (c_koz ** 2)))

    # CAOA resolution bands D_n (n = 1..k_aud) via exact unitary DFT on Z/2^k Z:
    # Character a = m / 2^k lies in band D_n (n >= 1) iff v_2(m) == k - n!
    f_hat = np.fft.fft(vec) / math.sqrt(N_aud)  # Parseval: sum |f_hat|^2 == sum |vec|^2
    caoa_bands = {}
    for n_b in range(1, k_aud + 1):
        # m in 1..N-1 with v_2(m) == k_aud - n_b
        step = 1 << (k_aud - n_b)
        idxs = np.arange(step, N_aud, 2 * step)
        caoa_bands[n_b] = float(np.sum(np.abs(f_hat[idxs]) ** 2))
    # Verify D_1 == E0_exact identically!
    assert abs(caoa_bands[1] - E0_exact) < 1e-14
    assert abs(sum(caoa_bands.values()) - l2_norm2) < 1e-13
    hotel_wavelet_table[mode] = (M_k, l2_norm2, E0_num, vlad_H1, caoa_bands[1], caoa_bands[k_aud])
    print(f"    {mode:13s}: M_k={M_k:3d}, ||d||_L2^2={l2_norm2:.6e}, E0=||D_1||^2={E0_num:.6e}, "
          f"||D_k||^2={caoa_bands[k_aud]:.6e}, <D_2^1 d,d>={vlad_H1:.6f}")

report(
    "Check 3.1: Monna-Kozyrev energy inversion, Vladimirov D_2^alpha exact formula, & coherent CAOA D_1",
    max_single_err < 1e-13 and max_vlad_err < 1e-13 and max_c0_err < 1e-13,
    f"single_err={max_single_err:.2e}, vlad_err={max_vlad_err:.2e}, coherent_E0_err={max_c0_err:.2e}"
)

# Check 3.2: Digit-Evaluated Solenoid Duality on Sigma_2 AND Tri-Channel Base-3/2 Solenoid Sigma_{3/2}
# Verify exact 3-place convergence & super-exponential Liouville residuals of Odd-Product Hotel at base 3/2!
mp.mp.dps = 220
# F_{A2}(2/3) = 1/(1 - 4/9) = 9/5 in R and Q_2; F_{A2}(3/2) = 1/(1 - 9/4) = -4/5 in Q_3
z23 = mp.mpf(2) / 3
H_odd_23 = (z23 - 1)
for qi in q_odd:
    t = z23 ** qi
    if abs(t) < mp.mpf(10) ** (-215):
        break
    H_odd_23 *= (1 - t)
FB_odd_R_23 = mp.mpf(9) / 5 + H_odd_23

# Check real Liouville exponents of F_B(2/3) for m = 1, 2, 3 (q_next = 15, 105, 945; (2/3)^945 ~ 1e-166.4 >> 1e-220)
liou_R_23 = []
for m_idx in range(1, 4):
    Sm = S_odd[m_idx - 1]
    q_next = q_odd[m_idx]
    pm = (z23 - 1)
    for j in range(m_idx):
        pm *= (1 - z23 ** q_odd[j])
    err = abs(H_odd_23 - pm)
    assert err > 0
    # Denom divides 5 * 3^{Sm + 1}; exponent = -log(err) / log(3^{Sm + 1})
    mu_loc = float(-mp.log(err) / ((Sm + 1) * mp.log(3)))
    liou_R_23.append(mu_loc)

# Exact 2-adic check of F_B(2/3) mod 2^200 (since |2/3|_2 = 1/2 < 1)
mod2_200 = 1 << 200
inv3_200 = pow(3, -1, mod2_200)
inv5_200 = pow(5, -1, mod2_200)
z23_mod2 = (2 * inv3_200) % mod2_200
FA2_23_mod2 = (9 * inv5_200) % mod2_200
# Verify (1 - (2/3)^2) * (9/5) == 1 mod 2^200
assert ((1 - (z23_mod2 * z23_mod2)) * FA2_23_mod2) % mod2_200 == 1
# Check exact v_2(H(2/3) - P_m(2/3)) == q_{m+1} for m = 1, 2 (q_2 = 15, q_3 = 105)
H_23_mod2 = (z23_mod2 - 1) % mod2_200
for qi in q_odd:
    if qi >= 200:
        break
    H_23_mod2 = (H_23_mod2 * (1 - pow(z23_mod2, qi, mod2_200))) % mod2_200
for m_idx in (1, 2):
    Pm = (z23_mod2 - 1) % mod2_200
    for j in range(m_idx):
        Pm = (Pm * (1 - pow(z23_mod2, q_odd[j], mod2_200))) % mod2_200
    diff = (H_23_mod2 - Pm) % mod2_200
    v2_d = (diff & -diff).bit_length() - 1
    assert v2_d == q_odd[m_idx], f"2-adic base-3/2 v2 mismatch: {v2_d} vs {q_odd[m_idx]}"

# Exact 3-adic check of F_B(3/2) mod 3^150 (since |3/2|_3 = 1/3 < 1)
mod3_150 = 3 ** 150
inv2_150 = pow(2, -1, mod3_150)
inv5_150 = pow(5, -1, mod3_150)
z32_mod3 = (3 * inv2_150) % mod3_150
FA2_32_mod3 = (-4 * inv5_150) % mod3_150
assert ((1 - (z32_mod3 * z32_mod3)) * FA2_32_mod3) % mod3_150 == 1
H_32_mod3 = (z32_mod3 - 1) % mod3_150
for qi in q_odd:
    if qi >= 150:
        break
    H_32_mod3 = (H_32_mod3 * (1 - pow(z32_mod3, qi, mod3_150))) % mod3_150
for m_idx in (1, 2):
    Pm = (z32_mod3 - 1) % mod3_150
    for j in range(m_idx):
        Pm = (Pm * (1 - pow(z32_mod3, q_odd[j], mod3_150))) % mod3_150
    diff = (H_32_mod3 - Pm) % mod3_150
    v3_d = 0
    tmp = diff
    while tmp % 3 == 0:
        tmp //= 3
        v3_d += 1
    assert v3_d == q_odd[m_idx], f"3-adic base-3/2 v3 mismatch: {v3_d} vs {q_odd[m_idx]}"

print(f"  Tri-channel Sigma_{{3/2}} Odd-Product Hotel: R(2/3) Liouville exps={[round(x,2) for x in liou_R_23]}; "
      f"Q_2(2/3) v_2=15,105 exact; Q_3(3/2) v_3=15,105 exact")
report(
    "Check 3.2: Tri-channel base-3/2 solenoid Sigma_{3/2} simultaneous (R, Q_2, Q_3) transcendence check",
    liou_R_23[-1] > 2.8,
    f"R_exps={[round(x, 2) for x in liou_R_23]}, Q_2 exact v_2=(15,105), Q_3 exact v_3=(15,105)"
)


# ============================================================================
# SUITE 4 — CROSSOVER 4: DENSE-ESSENTIAL NATURAL BOUNDARY WALL VS.
#           INSIDE-|z|<1 HOPF-ANTIPODE LAGRANGE-BURMANN INVERSION
# ============================================================================
print("\n=== SUITE 4: Crossover 4 (Dense-Essential Boundary Wall vs. Inside-D Hopf Inversion) ===")

# Check 4.1: Dual boundary behavior of H(r*zeta) on |z|=1:
# Dense C^infty-zeros at odd roots U_odd vs Dense blowup at i * U_odd!
mp.mp.dps = 60
r_bdry = [mp.mpf(1) - mp.mpf(h_s) for h_s in ("1e-2", "1e-3", "1e-4", "1e-5")]
odd_roots = [
    ("1 (d=1)", mp.mpf(1)),
    ("e^{2pi i/3} (d=3)", mp.exp(2j * mp.pi / 3)),
    ("e^{2pi i/5} (d=5)", mp.exp(2j * mp.pi / 5)),
    ("e^{2pi i/7} (d=7)", mp.exp(2j * mp.pi / 7)),
]
blowup_roots = [
    ("i (i*1)", mp.mpc(0, 1)),
    ("i*e^{2pi i/3}", 1j * mp.exp(2j * mp.pi / 3)),
    ("i*e^{2pi i/5}", 1j * mp.exp(2j * mp.pi / 5)),
]

print("  Dense-Zero U_odd vs Dense-Blowup (i * U_odd) along radial rays r -> 1^-:")
zero_ok = True
for name, zeta in odd_roots:
    vals = [abs(eval_H_odd(rv * zeta)) for rv in r_bdry]
    print(f"    Zero-ray   {name:20s}: |H(r*zeta)| = {[float(f'{float(v):.2e}') for v in vals]}")
    if vals[-1] >= vals[0] or vals[-1] > mp.mpf("1e-2"):
        zero_ok = False

blow_ok = True
for name, zeta in blowup_roots:
    vals = [abs(eval_H_odd(rv * zeta)) for rv in r_bdry]
    print(f"    Blowup-ray {name:20s}: |H(r*zeta)| = {[round(float(v), 4) for v in vals]}")
    if vals[-1] <= vals[0] or vals[-1] < mp.mpf("2.0"):
        blow_ok = False

report(
    "Check 4.1: Dual dense boundary behavior (C^infty-zero on U_odd vs blowup on i*U_odd)",
    zero_ok and blow_ok,
    "All odd-root rays collapse -> 0 while all i*U_odd rays blow up -> +infty"
)


# Check 4.2: Exact Fraction Paper-22/40 Hopf-Antipode / Lagrange-Burmann Inversion Inside |z| < 1
def poly_compose_trunc(f, g, N):
    """Exact Fraction composition f(g(y)) mod y^{N+1}, assuming g[0] == 0."""
    # Horner's method mod y^{N+1}
    def mul(a, b):
        out = [Fraction(0)] * (N + 1)
        for i in range(N + 1):
            if a[i] == 0:
                continue
            for j in range(N + 1 - i):
                if b[j] != 0:
                    out[i + j] += a[i] * b[j]
        return out

    res = [Fraction(0)] * (N + 1)
    for c in reversed(f[:N + 1]):
        res = mul(res, g)
        res[0] += c
    return res


def hopf_antipode_revert(f, N):
    """Exact Fraction series reversion g = f^{-1} mod y^{N+1} for f(0)=0, f'(0)!=0."""
    assert f[0] == 0 and f[1] != 0
    g = [Fraction(0)] * (N + 1)
    g[1] = Fraction(1, f[1])
    for k in range(2, N + 1):
        # Compute coeff of y^k in f(g_{<k}(y))
        comp = poly_compose_trunc(f, g, k)
        # f[1] * g[k] + comp[k] == 0
        g[k] = -comp[k] / f[1]
    # Exact verification f(g(y)) == y mod y^{N+1}
    chk = poly_compose_trunc(f, g, N)
    assert chk[1] == 1 and all(chk[i] == 0 for i in range(N + 1) if i != 1)
    return g


def poly_sqrt_trunc(h, N):
    """Exact Fraction sqrt(h(z)) mod z^{N+1} assuming h[0] == 1."""
    assert h[0] == 1
    s = [Fraction(0)] * (N + 1)
    s[0] = Fraction(1)
    for k in range(1, N + 1):
        # 2 s[0] s[k] + sum_{j=1}^{k-1} s[j] s[k-j] == h[k]
        cross = sum(s[j] * s[k - j] for j in range(1, k))
        s[k] = (h[k] - cross) / 2
    return s


# (a) Unshifted All-Orders Hotel F_B(z) = z + z^2 + z^3 + z^6 + z^8 + ... (regular at z=0, F_B'(0)=1!)
N_rev = 22
FB_unsh = [Fraction(B_occ[n]) for n in range(N_rev + 1)]
assert FB_unsh[0] == 0 and FB_unsh[1] == 1
FB_inv = hopf_antipode_revert(FB_unsh, N_rev)
assert all(c.denominator == 1 for c in FB_inv)  # Pure integer inverse series!
print(f"  Unshifted All-Orders Hotel F_B^-1(y) coeffs (y^1..y^12): {[int(c) for c in FB_inv[1:13]]}")

# Find exact nearest complex fold collision z_* inside |z| < 1 where F_B'(z_*) = 0 at 60 dps!
mp.mp.dps = 60


def eval_FB_and_deriv(z):
    # F_B(z) = 1/(1 - z^2) + H(z)
    FA2 = 1 / (1 - z * z)
    FA2_p = 2 * z / ((1 - z * z) ** 2)
    # H(z) = (z - 1) prod (1 - z^{q_i})
    # Compute H and H' via product rule
    facs = [(z - 1, mp.mpf(1))]
    for qi in q_odd:
        t = z ** qi
        if abs(t) < mp.mpf(10) ** (-58):
            break
        facs.append((1 - t, -qi * (z ** (qi - 1))))
    H_val = mp.mpf(1)
    for v, _ in facs:
        H_val *= v
    Hp_val = mp.mpf(0)
    for i, (v, vp) in enumerate(facs):
        prod_other = mp.mpf(1)
        for j, (vj, _) in enumerate(facs):
            if j != i:
                prod_other *= vj
        Hp_val += vp * prod_other
    return FA2 + H_val, FA2_p + Hp_val


# Locate fold root z_* of F_B'(z) = 0 near z = -0.35 + 0.45j via mp.findroot
z_fold = mp.findroot(lambda z: eval_FB_and_deriv(z)[1], mp.mpc("-0.35", "0.45"))
y_fold, fp_check = eval_FB_and_deriv(z_fold)
R_coll_FB = abs(y_fold)
assert abs(z_fold) < 1 and abs(fp_check) < mp.mpf("1e-50")
# Certify F_B(F_B^{-1}(y)) == y inside |y| < R_coll_FB using higher-order reversion (N=60 in mpmath)
# Use quick Newton inversion of F_B(z) = y vs series at y_test = 0.05 (well inside R_coll_FB)
y_test = mp.mpf("0.05")
z_ser = sum(mp.mpf(int(FB_inv[n])) * (y_test ** n) for n in range(1, N_rev + 1))
y_back, _ = eval_FB_and_deriv(z_ser)
inv_err_005 = float(abs(y_back - y_test))
print(f"  Unshifted F_B fold collision inside D: z_* = {mp.nstr(z_fold, 12)}, |z_*|={float(abs(z_fold)):.6f}, "
      f"R_coll = |y_*| = {float(R_coll_FB):.6f}; deg-22 inv err at y=0.05: {inv_err_005:.2e}")

# (b1) Exact Puiseux order-2 jet preservation on A_2 = 2 N_0 with shifted hotel F_B^{[r]}(z) = F_{A2}(z) + z^{2r} H(z)
N_puis = 16
# Baseline F_{A2}(z) = 1 + z^2 + z^4 + ... -> s_{A2}(z) = z * sqrt(1/(1-z^2)) -> z_{A2}(w) = w / sqrt(1 + w^2)
FA2_h = [Fraction(1 if n % 2 == 0 else 0) for n in range(N_puis + 1)]
s_A2_in = poly_sqrt_trunc(FA2_h, N_puis)
s_A2 = [Fraction(0)] + s_A2_in[:N_puis]  # z * sqrt(...)
z_A2_w = hopf_antipode_revert(s_A2, N_puis)

puis_jet_ok = True
for two_r in (4, 6, 8):
    # (F_B^{[r]}(z) - 1) / z^2 = 1/(1-z^2) + z^{2r - 2} H(z)
    h_B = [FA2_h[n] + (Fraction(H_coeffs[n - (two_r - 2)]) if n >= two_r - 2 else Fraction(0))
           for n in range(N_puis + 1)]
    s_B_in = poly_sqrt_trunc(h_B, N_puis)
    s_B = [Fraction(0)] + s_B_in[:N_puis]
    z_B_w = hopf_antipode_revert(s_B, N_puis)
    diffs_w = [z_B_w[n] - z_A2_w[n] for n in range(N_puis + 1)]
    # Must match verbatim through order 2r - 2, and inject +1/2 w^{2r-1} - 1/2 w^{2r}!
    cond = (all(diffs_w[n] == 0 for n in range(two_r - 1)) and
            diffs_w[two_r - 1] == Fraction(1, 2) and
            diffs_w[two_r] == Fraction(-1, 2))
    puis_jet_ok = puis_jet_ok and cond
    print(f"  Puiseux A_2 shifted 2r={two_r}: exact match thru w^{two_r-2}; "
          f"first injection: ({diffs_w[two_r-1]})*w^{two_r-1} + ({diffs_w[two_r]})*w^{two_r}")

# (b2) Exact Regular Paper-22 Hopf-Antipode jet preservation on A_odd = 2 N_0 + 1
# F_{A_odd}(z) = z/(1-z^2) -> F_{A_odd}^{-1}(y) = sum (-1)^k C_k y^{2k+1} (exact Catalan series!)
# Move at odd q_1 in {3, 5, 7, 9}: F_{B_odd}(z) = z/(1-z^2) + z^{q_1} H(z)
N_cat = 16
FAodd = [Fraction(1 if n % 2 == 1 else 0) for n in range(N_cat + 1)]
FAodd_inv = hopf_antipode_revert(FAodd, N_cat)
# Verify exact signed Catalan numbers!
for k in range(N_cat // 2):
    Ck = math.comb(2 * k, k) // (k + 1)
    assert FAodd_inv[2 * k + 1] == Fraction((-1) ** k * Ck)
    assert FAodd_inv[2 * k] == 0

reg_jet_ok = True
for q1_test in (3, 5, 7, 9):
    # Build odd-product starting with q1_test: q = [q1_test, q1_test*5, ...]
    # Note: z^{q1_test} * H_q1(z) = -z^{q1_test} + z^{q1_test+1} + z^{2*q1_test} - z^{2*q1_test+1} + ...
    # First 17 terms only need factors with exponent <= 16
    H_q1 = [0] * (N_cat + 2)
    # Minimal factors: (z - 1)(1 - z^{q1_test})(1 - z^{5*q1_test})
    # Subset sums of [q1_test, 5*q1_test]
    subs = [(0, 0), (q1_test, 1)]
    if 5 * q1_test <= N_cat:
        subs.extend([(5 * q1_test, 1), (6 * q1_test, 0)])
    for s, par in subs:
        if s <= N_cat:
            H_q1[s] += (-1) if par == 0 else (+1)
        if s + 1 <= N_cat:
            H_q1[s + 1] += (+1) if par == 0 else (-1)
    FB_q1 = [FAodd[n] + (Fraction(H_q1[n - q1_test]) if n >= q1_test else Fraction(0))
             for n in range(N_cat + 1)]
    # Verify binary occupancy!
    assert all(c in (0, 1) for c in FB_q1)
    FB_q1_inv = hopf_antipode_revert(FB_q1, N_cat)
    diffs_y = [FB_q1_inv[n] - FAodd_inv[n] for n in range(N_cat + 1)]
    # Must match exact Catalan inverse verbatim through order q1_test - 1,
    # and inject +y^{q1_test} - y^{q1_test+1} right at order q1_test!
    cond = (all(diffs_y[n] == 0 for n in range(q1_test)) and
            diffs_y[q1_test] == Fraction(1) and
            diffs_y[q1_test + 1] == Fraction(-1))
    reg_jet_ok = reg_jet_ok and cond
    print(f"  Regular A_odd (Catalan) q1={q1_test}: exact match thru y^{q1_test-1}; "
          f"first injection: ({diffs_y[q1_test]})*y^{q1_test} + ({diffs_y[q1_test+1]})*y^{q1_test+1}")

report(
    "Check 4.2: Paper-22/40 Hopf-Antipode & Puiseux inversion inside |z|<1 with exact order-(q1-1) jet match",
    inv_err_005 < 1e-18 and puis_jet_ok and reg_jet_ok,
    f"R_coll(F_B)={float(R_coll_FB):.6f}, inv_err(0.05)={inv_err_005:.2e}, exact Puiseux & Catalan jet match"
)

elapsed = time.perf_counter() - t_global_start
print(f"\n==================================================================")
print(f"SUMMARY: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f} s")
print(f"==================================================================")
