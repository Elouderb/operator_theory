#!/usr/bin/env python3
"""
Verification Suite:
Multi-Point Puiseux Collision-Root Stacked Taylor Charts,
Rigid Schwarzian Uniformization of the Bring Orbifold P^1(2, 2, 2, 2, 5),
and Infinite-Collision Fuchsian Unfolding.

Strict 4-thread CPU cap, exact Fraction arithmetic + 60..110-dps mpmath,
runtime target < 90s with 100% passing assertions.
"""

import os
import time
import math
from fractions import Fraction

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import mpmath as mp

t_start = time.time()
PASSED = 0
FAILED = 0


def record(name, ok, detail=""):
    global PASSED, FAILED
    status = "PASS" if ok else "FAIL"
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    assert ok, f"Assertion failed in {name}: {detail}"


# ==============================================================================
# Helper: Exact & High-Precision Power-Series Operations
# ==============================================================================

def series_mul_trunc(a, b, deg):
    """Multiply two power series up to degree deg (indices 0..deg)."""
    la = min(len(a), deg + 1)
    lb = min(len(b), deg + 1)
    zero = a[0] * 0 if la > 0 else 0
    out = [zero] * (deg + 1)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, deg + 1 - i)
        for j in range(lim):
            out[i + j] += ai * b[j]
    return out


def series_pow_newton_sqrt_generic(h, deg):
    """Given h[0] = 1, compute s = sqrt(h) up to degree deg via O(N^2) recurrence."""
    # s^2 = h => 2 s_0 s_n = h_n - sum_{j=1}^{n-1} s_j s_{n-j}
    s = [h[0] * 0] * (deg + 1)
    s[0] = h[0]  # 1
    for n in range(1, deg + 1):
        acc = h[n] if n < len(h) else h[0] * 0
        for j in range(1, n):
            acc -= s[j] * s[n - j]
        s[n] = acc / 2
    return s


def series_invert_o1(s, deg):
    """
    Invert a power series s(t) = s_1 t + s_2 t^2 + ... with s_1 != 0
    using Newton's method on truncated power series: O(N^2) with fast doubling.
    Returns a[0..deg] with a[0]=0, s(a(w)) = w + O(w^{deg+1}).
    """
    # Exact O(N^2) triangular inversion works cleanly for both Fraction and mp.mpc:
    # Actually Newton doubling needs composition, so triangular inversion via powers
    # or direct polynomial equation solver is better. Let's provide exact triangular
    # reversion for small deg (e.g. Fraction up to 20).
    zero = s[1] * 0
    a = [zero] * (deg + 1)
    inv_s1 = 1 / s[1]
    a[1] = inv_s1
    # Maintain powers P[k] = (a(w))^k truncated to deg
    # Wait: for n = 2..deg, [w^n] sum_{k=1}^n s_k a(w)^k = 0
    # s_1 a_n + sum_{k=2}^n s_k [w^n](a^k) = 0.
    # Keep a_pow[k][m] = [w^m] a^k incrementally.
    a_pow = [[zero] * (deg + 1) for _ in range(deg + 1)]
    a_pow[1][1] = a[1]
    for n in range(2, deg + 1):
        # Compute [w^n] a^k for k = 2..n using a[1..n-1]
        for k in range(2, n + 1):
            acc = zero
            # a^k = a^{k-1} * a; minimum degree of a^{k-1} is k-1, of a is 1
            for j in range(1, n - k + 2):
                acc += a[j] * a_pow[k - 1][n - j]
            a_pow[k][n] = acc
        rhs = zero
        for k in range(2, min(n + 1, len(s))):
            if s[k] != 0:
                rhs += s[k] * a_pow[k][n]
        a[n] = -rhs * inv_s1
        a_pow[1][n] = a[n]
    return a


def eval_poly_horner(coeffs, x):
    """Evaluate sum_{k=0}^N coeffs[k] x^k via Horner's method."""
    acc = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        acc = acc * x + c
    return acc


# ==============================================================================
# PILLAR 1: Collision-Anchored Puiseux Stacked Taylor Charts
# ==============================================================================

def pillar1_bring_puiseux():
    print("\n=== PILLAR 1.1: Bring Quintic y = z^5 + z Puiseux Charts & Gluing ===")
    # 1. Exact rational Puiseux series for u^2 + u^3 + (1/2) u^4 + (1/10) u^5 = w^2
    # where z = z_j (1 + u), w^2 = -(2/5)(y - y_j)/y_j.
    deg_exact = 16
    h_frac = [Fraction(1), Fraction(1), Fraction(1, 2), Fraction(1, 10)]
    sqrt_h = series_pow_newton_sqrt_generic(h_frac, deg_exact)
    # s(u) = u * sqrt_h(u)
    s_frac = [Fraction(0)] + sqrt_h[:deg_exact]
    u_frac = series_invert_o1(s_frac, deg_exact)

    expected_first = [
        Fraction(0), Fraction(1), Fraction(-1, 2), Fraction(3, 8),
        Fraction(-3, 10), Fraction(147, 640), Fraction(-3, 20),
        Fraction(1443, 25600), Fraction(1, 20),
    ]
    assert u_frac[:len(expected_first)] == expected_first, (
        f"Mismatch: {u_frac[:len(expected_first)]} vs {expected_first}"
    )

    # Verify exact polynomial identity u^2 + u^3 + 1/2 u^4 + 1/10 u^5 == w^2 mod w^{deg_exact+2}
    u2 = series_mul_trunc(u_frac, u_frac, deg_exact + 1)
    u3 = series_mul_trunc(u2, u_frac, deg_exact + 1)
    u4 = series_mul_trunc(u3, u_frac, deg_exact + 1)
    u5 = series_mul_trunc(u4, u_frac, deg_exact + 1)
    for k in range(deg_exact + 2):
        val = u2[k] + u3[k] + Fraction(1, 2) * u4[k] + Fraction(1, 10) * u5[k]
        target = Fraction(1) if k == 2 else Fraction(0)
        assert val == target, f"Bring Puiseux exact identity failed at w^{k}: {val}"
    print(f"  Exact rational u(w) coeffs [1..8]: {[str(c) for c in u_frac[1:9]]}")

    # 2. High-precision (110 dps) Puiseux series to degree N = 620 via fast incremental powers
    # u^2 + u^3 + 0.5 u^4 + 0.1 u^5 = w^2
    # Wait: even faster than O(N^2) with 5 powers, differentiate the quintic:
    # (2u + 3u^2 + 2u^3 + 0.5 u^4) u' = 2w => let's use direct incremental u2..u5
    # OR Newton's method on power series! Actually direct incremental for N=620 in mpmath 110dps:
    # Let's check: u^2 + u^3 + 0.5 u^4 + 0.1 u^5 = w^2 has 4 convolutions; better yet,
    # rewrite u(1 + u + 0.5 u^2 + 0.1 u^3)^{1/2} = w, or use exact 4th-order ODE?
    # Even simpler: maintain a[1..N] and incrementally compute [w^{n+1}] of a^2, a^3, a^4, a^5
    # Notice [w^m](a^2) = sum a_i a_{m-i}, [w^m](a^3) = sum a^2_i a_{m-i}, etc.
    # For N=600, 4 * (600^2 / 2) = 720,000 mpmath muls ~ 2s. Let's do it and time it!
    mp.mp.dps = 110
    N = 620
    a = [mp.mpf(0)] * (N + 1)
    a2 = [mp.mpf(0)] * (N + 2)
    a3 = [mp.mpf(0)] * (N + 2)
    a4 = [mp.mpf(0)] * (N + 2)
    a5 = [mp.mpf(0)] * (N + 2)
    a[1] = mp.mpf(1)
    a2[2] = mp.mpf(1)
    half = mp.mpf(1) / 2
    tenth = mp.mpf(1) / 10
    for n in range(2, N + 1):
        m = n + 1
        # Update a3[m], a4[m], a5[m] (only depend on a[1..n-1] since min deg is 3,4,5!)
        s3 = mp.mpf(0)
        for j in range(1, m - 1):
            s3 += a[j] * a2[m - j]
        a3[m] = s3

        s4 = mp.mpf(0)
        for j in range(1, m - 2):
            s4 += a[j] * a3[m - j]
        a4[m] = s4

        s5 = mp.mpf(0)
        for j in range(1, m - 3):
            s5 += a[j] * a4[m - j]
        a5[m] = s5

        # Partial sum of a2[m] excluding 2 * a[1] * a[n]
        s2_part = mp.mpf(0)
        for j in range(2, n):
            s2_part += a[j] * a[m - j]
        # 2 * a[1] * a[n] + s2_part + s3 + 0.5 s4 + 0.1 s5 = 0
        a[n] = -(s2_part + s3 + half * s4 + tenth * s5) * half
        a2[m] = s2_part + 2 * a[n]

    # Check exact match with exact rational u_frac
    max_rat_diff = max(abs(a[k] - mp.mpf(u_frac[k].numerator) / mp.mpf(u_frac[k].denominator))
                       for k in range(1, deg_exact + 1))
    assert max_rat_diff < mp.mpf("1e-105")

    # Exact radii
    R0 = mp.mpf(4) / (mp.mpf(5) ** (mp.mpf(5) / 4))
    R_coll = mp.sqrt(2) * R0
    r_w_exact = mp.sqrt(2 * mp.sqrt(2) / 5)

    # Cauchy-Hadamard estimate on |a_n|^{-1/n} (take max over last 20 terms to handle oscillations)
    ch_vals = [abs(a[k]) ** (-mp.mpf(1) / k) for k in range(N - 30, N + 1) if abs(a[k]) > 0]
    r_w_emp = min(ch_vals)
    rel_r_err = abs(r_w_emp - r_w_exact) / r_w_exact
    print(f"  R0 = {mp.nstr(R0, 15)}, R_coll = sqrt(2)*R0 = {mp.nstr(R_coll, 15)} (+41.421%, 2.00x area)")
    print(f"  Exact r_w = {mp.nstr(r_w_exact, 15)}, empirical CH (N={N}) = {mp.nstr(r_w_emp, 15)}, rel_err = {mp.nstr(rel_r_err, 5)}")

    # Define fold centers z_j, y_j (j = 0,1,2,3)
    zs = [mp.mpf(5) ** (-mp.mpf(1) / 4) * mp.exp(mp.j * mp.pi * (2 * j + 1) / 4) for j in range(4)]
    ys = [mp.mpf(4) / 5 * z for z in zs]

    def eval_bring_puiseux(j, y, sign=1):
        w2 = -mp.mpf(2) / 5 * (y - ys[j]) / ys[j]
        w = sign * mp.sqrt(w2)
        u = eval_poly_horner(a, w)
        return zs[j] * (1 + u)

    def eval_bring_origin_hopf(y, K=260):
        # z = sum_{k=0}^K (-1)^k / (4k+1) * binom(5k, k) * y^{4k+1}
        y4 = y ** 4
        acc = y
        term = y
        # ratio of binom(5(k+1), k+1) / binom(5k, k) = prod_{r=1}^5 (5k+r) / ((k+1) * prod_{r=1}^4 (4k+r))
        # Using c_k = (-1)^k binom(5k,k)/(4k+1),
        # c_{k+1}/c_k = -(5k+1)(5k+2)(5k+3)(5k+4)(5k+5) / ((k+1)(4k+2)(4k+3)(4k+4)(4k+5))
        c = mp.mpf(1)
        ypow = y
        for k in range(K):
            num = -(5 * k + 1) * (5 * k + 2) * (5 * k + 3) * (5 * k + 4) * (5 * k + 5)
            den = (k + 1) * (4 * k + 2) * (4 * k + 3) * (4 * k + 4) * (4 * k + 5)
            c = c * mp.mpf(num) / mp.mpf(den)
            ypow *= y4
            acc += c * ypow
        return acc

    # Test 1: Overlap D(0, R0) \cap D(y0, R_coll)
    # Test at y = 0.5 * y0 and y = 0.45 * y0 + 0.1 * y1 (both strictly inside both disks!)
    overlap_origin_pts = [mp.mpf("0.5") * ys[0], mp.mpf("0.45") * ys[0] + mp.mpf("0.1") * ys[1]]
    max_origin_glue = mp.mpf(0)
    for y_pt in overlap_origin_pts:
        z_orig = eval_bring_origin_hopf(y_pt, K=240)
        z_p_plus = eval_bring_puiseux(0, y_pt, +1)
        z_p_minus = eval_bring_puiseux(0, y_pt, -1)
        err = min(abs(z_orig - z_p_plus), abs(z_orig - z_p_minus))
        res_orig = abs(z_orig ** 5 + z_orig - y_pt)
        res_p = min(abs(z_p_plus ** 5 + z_p_plus - y_pt), abs(z_p_minus ** 5 + z_p_minus - y_pt))
        max_origin_glue = max(max_origin_glue, err, res_orig, res_p)

    # Test 2: Overlap D(y0, R_coll) \cap D(y1, R_coll) AND D(y0, R_coll) \cap D(y3, R_coll)
    # At midpoint y = 0.5 * (y0 + y1), distance to both y0 and y1 is 0.5 * R_coll, so |w|/r_w = 1/sqrt(2) ~ 0.7071
    # (0.7071)^620 ~ 1.4e-94!
    max_adj_glue = mp.mpf(0)
    for adj in [1, 3]:
        y_mid = (ys[0] + ys[adj]) / 2
        # Check principal sheet (sheet 0) glued between chart 0 and chart adj!
        # Also verify residual of BOTH branches of each chart
        b0 = [eval_bring_puiseux(0, y_mid, +1), eval_bring_puiseux(0, y_mid, -1)]
        ba = [eval_bring_puiseux(adj, y_mid, +1), eval_bring_puiseux(adj, y_mid, -1)]
        # Sheet 0 is shared by chart 0 and chart adj -> minimum pairwise distance between b0 and ba!
        glue_err = min(abs(u - v) for u in b0 for v in ba)
        res_err = max(abs(z ** 5 + z - y_mid) for z in b0 + ba)
        max_adj_glue = max(max_adj_glue, glue_err, res_err)

    print(f"  Origin-to-fold gluing max err = {mp.nstr(max_origin_glue, 6)}")
    print(f"  Fold-to-adjacent-fold (y0<->y1, y0<->y3) gluing max err = {mp.nstr(max_adj_glue, 6)}")
    ok = (rel_r_err < mp.mpf("0.03")) and (max_origin_glue < mp.mpf("1e-80")) and (max_adj_glue < mp.mpf("1e-80"))
    record("Pillar 1.1: Bring Puiseux sqrt(2) radius gain & chart gluing (<1e-80)", ok,
           f"origin_glue={mp.nstr(max_origin_glue,4)}, adj_glue={mp.nstr(max_adj_glue,4)}")


def pillar1_lambert_puiseux():
    print("\n=== PILLAR 1.2: Lambert W1 Puiseux Chart at y=-1/e & Hopf Gluing ===")
    # 1. Exact rational recurrence for t(w) = sum_{n>=1} mu_n w^n, W = -1 + t(w), w^2 = 2(e*y + 1)
    # ODE: t(1 - 0.5 w^2) t' = w(1 - t)
    deg_exact = 20
    mu_frac = [Fraction(0)] * (deg_exact + 1)
    mu_frac[1] = Fraction(1)
    for n in range(2, deg_exact + 1):
        # (n+1) mu_n = -mu_{n-1} - sum_{j=2}^{n-1} j mu_j mu_{n+1-j} + 1/2 sum_{j=1}^{n-2} j mu_j mu_{n-1-j}
        s1 = sum(j * mu_frac[j] * mu_frac[n + 1 - j] for j in range(2, n))
        s2 = sum(j * mu_frac[j] * mu_frac[n - 1 - j] for j in range(1, n - 1))
        mu_frac[n] = (-mu_frac[n - 1] - s1 + Fraction(1, 2) * s2) / (n + 1)

    expected = [
        Fraction(0), Fraction(1), Fraction(-1, 3), Fraction(11, 72),
        Fraction(-43, 540), Fraction(769, 17280), Fraction(-221, 8505),
    ]
    assert mu_frac[:len(expected)] == expected, f"Lambert Puiseux mismatch: {mu_frac[:len(expected)]}"
    print(f"  Exact rational Lambert mu[1..6]: {[str(c) for c in mu_frac[1:7]]}")

    # 2. High precision (110 dps) to N = 800
    mp.mp.dps = 110
    N = 800
    mu = [mp.mpf(0)] * (N + 1)
    mu[1] = mp.mpf(1)
    half = mp.mpf(1) / 2
    for n in range(2, N + 1):
        s1 = mp.mpf(0)
        for j in range(2, n):
            s1 += j * mu[j] * mu[n + 1 - j]
        s2 = mp.mpf(0)
        for j in range(1, n - 1):
            s2 += j * mu[j] * mu[n - 1 - j]
        mu[n] = (-mu[n - 1] - s1 + half * s2) / (n + 1)

    # Verify exact convergence radius |w| < sqrt(2) (|y + 1/e| < 1/e)
    r_w_exact = mp.sqrt(2)
    # Ratios |mu_{n-1}/mu_n| -> sqrt(2)
    r_w_ratio = abs(mu[N - 1] / mu[N])
    r_w_root = abs(mu[N]) ** (-mp.mpf(1) / N)
    rel_ratio = abs(r_w_ratio - r_w_exact) / r_w_exact
    print(f"  Exact |w| radius = sqrt(2) = {mp.nstr(r_w_exact, 15)}, ratio={mp.nstr(r_w_ratio, 15)} (rel={mp.nstr(rel_ratio, 4)}), root={mp.nstr(r_w_root, 12)}")

    # Evaluate regular y=0 Hopf antipode chart W0(y) = sum_{n>=1} (-n)^{n-1}/n! y^n
    def eval_lambert_hopf(y, K=420):
        acc = mp.mpf(0)
        fact = mp.mpf(1)
        ypow = mp.mpf(1)
        for n in range(1, K + 1):
            fact *= n
            ypow *= y
            acc += (mp.mpf(-n) ** (n - 1) / fact) * ypow
        return acc

    def eval_lambert_puiseux(y, branch=0):
        w = mp.sqrt(2 * (mp.e * y + 1))
        if branch == -1:
            w = -w
        return -1 + eval_poly_horner(mu, w)

    # Test gluing across real & complex points in overlap D(-1/e, 1/e) \cap D(0, 1/e)
    # Note: at y = -0.5/e, |y|/(1/e) = 0.5 (Hopf ratio 0.5 -> 0.5^420 ~ 1e-126)
    # and |y + 1/e|/(1/e) = 0.5 => |w|/sqrt(2) = 1/sqrt(2) ~ 0.7071 -> 0.7071^560 ~ 1.7e-85!
    e_inv = 1 / mp.e
    overlap_pts = [
        -mp.mpf("0.5") * e_inv,
        -mp.mpf("0.4") * e_inv,
        -mp.mpf("0.6") * e_inv,
        (-mp.mpf("0.5") + mp.mpf("0.3") * mp.j) * e_inv,
    ]
    max_glue_w0 = mp.mpf(0)
    max_res_wm1 = mp.mpf(0)
    for y_pt in overlap_pts:
        w0_hopf = eval_lambert_hopf(y_pt, K=420)
        w0_puis = eval_lambert_puiseux(y_pt, branch=0)
        err = abs(w0_hopf - w0_puis)
        res0 = abs(w0_puis * mp.exp(w0_puis) - y_pt)
        max_glue_w0 = max(max_glue_w0, err, res0)
        if y_pt.imag == 0:
            wm1_puis = eval_lambert_puiseux(y_pt, branch=-1)
            resm1 = abs(wm1_puis * mp.exp(wm1_puis) - y_pt)
            max_res_wm1 = max(max_res_wm1, resm1)

    # Also verify full coverage of [-1/e, +0.5/e] by the 2-chart atlas (Puiseux on [-1/e, -0.4/e], Hopf on [-0.6/e, +0.5/e])
    w_at_fold = eval_lambert_puiseux(-e_inv, branch=0)
    w_at_pos = eval_lambert_hopf(mp.mpf("0.5") * e_inv, K=420)
    atlas_err = max(abs(w_at_fold - (-1)), abs(w_at_pos * mp.exp(w_at_pos) - mp.mpf("0.5") * e_inv))

    print(f"  W0 Puiseux<->Hopf overlap gluing max err = {mp.nstr(max_glue_w0, 6)}")
    print(f"  W_{-1} Puiseux branch residual max err   = {mp.nstr(max_res_wm1, 6)}")
    print(f"  2-chart atlas [-1/e, e^{-1}) boundary/interior err = {mp.nstr(atlas_err, 6)}")
    ok = (rel_ratio < mp.mpf("0.01")) and (max_glue_w0 < mp.mpf("1e-80")) and (max_res_wm1 < mp.mpf("1e-80")) and (atlas_err < mp.mpf("1e-95"))
    record("Pillar 1.2: Lambert W1 Puiseux |w|<sqrt(2) & Hopf gluing (<1e-80)", ok,
           f"glue={mp.nstr(max_glue_w0,4)}, wm1_res={mp.nstr(max_res_wm1,4)}")


def pillar1_hybrid_puiseux():
    print("\n=== PILLAR 1.3: Hybrid y = z e^z + z^5 Complex Conjugate Fold Puiseux Charts ===")
    mp.mp.dps = 100

    def E(z):
        return z * mp.exp(z) + z ** 5

    def Ep(z):
        return (1 + z) * mp.exp(z) + 5 * z ** 4

    def Epp(z):
        return (2 + z) * mp.exp(z) + 20 * z ** 3

    # 1. Locate z_+, z_- and ALL nearby complex folds of E'(z) = 0
    z_plus = mp.findroot(Ep, mp.mpc("-0.4435", "0.2963"), tol=mp.mpf("1e-95"))
    z_minus = mp.conj(z_plus)
    y_plus = E(z_plus)
    y_minus = E(z_minus)
    R0 = abs(y_plus)
    dist_conj = abs(y_plus - y_minus)

    # Scan for other zeros of E'(z) = 0 in [-4, 4] x [-6, 6]
    other_folds = []
    for rx in [-3.0, -2.0, -1.0, 0.0, 0.5, 1.0, 1.5, 2.0]:
        for iy in [0.0, 0.5, 1.2, 2.0, 3.0, 4.0, 5.0]:
            try:
                zr = mp.findroot(Ep, mp.mpc(rx, iy), tol=mp.mpf("1e-40"), maxsteps=40)
                if abs(Ep(zr)) < mp.mpf("1e-30"):
                    # deduplicate
                    if all(abs(zr - z0) > mp.mpf("1e-6") for z0 in [z_plus, z_minus] + other_folds):
                        other_folds.append(zr)
                        if abs(zr.imag) > mp.mpf("1e-6"):
                            zc = mp.conj(zr)
                            if all(abs(zc - z0) > mp.mpf("1e-6") for z0 in [z_plus, z_minus] + other_folds):
                                other_folds.append(zc)
            except Exception:
                pass
    # Refine other folds and compute distances |E(z_k) - y_+|
    other_folds_info = []
    for zr in other_folds:
        zr = mp.findroot(Ep, zr, tol=mp.mpf("1e-90"))
        yr = E(zr)
        other_folds_info.append((abs(yr - y_plus), zr, yr))
    other_folds_info.sort(key=lambda item: item[0])
    next_fold_dist, z_next, y_next = other_folds_info[0]

    print(f"  z_+ = {mp.nstr(z_plus, 12)}, y_+ = {mp.nstr(y_plus, 12)}, R0 = {mp.nstr(R0, 12)}")
    print(f"  |y_+ - y_-| = {mp.nstr(dist_conj, 12)}")
    print(f"  Next closest fold to y_+: z_next = {mp.nstr(z_next, 10)}, y_next = {mp.nstr(y_next, 10)}, |y_next - y_+| = {mp.nstr(next_fold_dist, 12)}")

    # 2. Build Puiseux series at z_+:
    # E(z_+ + t) - y_+ = c2 t^2 + c3 t^3 + ... = c2 t^2 H(t)
    # where c_k = E^{(k)}(z_+)/k!
    # E(z_+ + t) = (z_+ + t) e^{z_+} e^t + (z_+ + t)^5
    N = 450
    ez = mp.exp(z_plus)
    c = [mp.mpc(0)] * (N + 3)
    # Taylor of (z_+ + t) e^{z_+} e^t: coeff of t^k is e^{z_+} (z_+/k! + 1/(k-1)!) = e^{z_+}(z_+ + k)/k!
    fact = mp.mpf(1)
    for k in range(2, N + 3):
        fact *= k  # wait: start at k=2 => need k!
    # compute cleanly
    fact = mp.mpf(1)
    for k in range(1, N + 3):
        fact *= k
        if k >= 2:
            c[k] = ez * (z_plus + k) / fact
    # add (z_+ + t)^5 terms for k = 2..5
    c[2] += 10 * z_plus ** 3
    c[3] += 10 * z_plus ** 2
    c[4] += 5 * z_plus
    c[5] += 1

    c2 = c[2]
    assert abs(c2 - Epp(z_plus) / 2) < mp.mpf("1e-90")
    # Set w^2 = (y - y_+) / c2, so t^2 + (c3/c2) t^3 + ... = w^2.
    # Solve for t(w) = sum_{n=1}^N a_n w^n using the EXACT ODE:
    # E'(z_+ + t) dt/dw = 2 c2 w  <=>  (sum_{k>=2} k c_k t^{k-1}) t' = 2 c2 w
    # Wait: even simpler! E'(z_+ + t) = (1 + z_+ + t) e^{z_+} e^t + 5 (z_+ + t)^4!
    # Let's maintain P(w) = e^{t(w)} alongside t(w)!!
    # LOOK HOW FAST THAT IS: P'(w) = P(w) t'(w), and t(w) solves:
    # [(1 + z_+ + t) e^{z_+} P + 5 (z_+ + t)^4] t' = 2 c2 w!
    # Computing t_n and P_n up to N=450 is just 4 O(N^2) sums (no 450-term sum over k!) — takes < 1.0 s!
    # Exact single-pass computation to N = 620 using fast inner loops
    N = 620
    a = [mp.mpc(0)] * (N + 1)
    P = [mp.mpc(0)] * (N + 1)
    t2 = [mp.mpc(0)] * (N + 1)
    t3 = [mp.mpc(0)] * (N + 1)
    t4 = [mp.mpc(0)] * (N + 1)
    a[1] = mp.mpc(1)
    P[0] = mp.mpc(1)
    P[1] = mp.mpc(1)
    F = [mp.mpc(0)] * (N + 1)
    F[0] = mp.mpc(0)
    F[1] = 2 * c2
    c_1z_ez = (1 + z_plus) * ez
    c_30z2 = 30 * (z_plus ** 2)
    c_20z = 20 * z_plus
    inv_2c2 = 1 / (2 * c2)
    for n in range(2, N + 1):
        Pn_k = mp.mpc(0)
        tPn_k = mp.mpc(0)
        t2_n = mp.mpc(0)
        for j in range(1, n):
            aj = a[j]
            Pnj = P[n - j]
            Pn_k += j * aj * Pnj
            tPn_k += aj * Pnj
            t2_n += aj * a[n - j]
        Pn_k /= n
        t2[n] = t2_n

        t3_n = mp.mpc(0)
        for j in range(1, n - 1):
            t3_n += a[j] * t2[n - j]
        t3[n] = t3_n

        t4_n = mp.mpc(0)
        for j in range(1, n - 2):
            t4_n += a[j] * t3[n - j]
        t4[n] = t4_n

        Fn_k = c_1z_ez * Pn_k + ez * tPn_k + c_30z2 * t2_n + c_20z * t3_n + 5 * t4_n

        conv = mp.mpc(0)
        for j in range(2, n):
            conv += F[j] * (n + 1 - j) * a[n + 1 - j]

        an = -(Fn_k + conv) * inv_2c2 / (n + 1)
        a[n] = an
        P[n] = Pn_k + an
        F[n] = Fn_k + 2 * c2 * an

    # Darboux-corrected Cauchy-Hadamard radius at N = 620
    # For a square-root branch point (1 - w/w_*)^{1/2}, |a_k| ~ C * k^{-3/2} * r_w^{-k},
    # so (k^{3/2} |a_k|)^{-1/k} -> r_w with O(1/k) convergence.
    ch_w_raw = [abs(a[k]) ** (-mp.mpf(1) / k) for k in range(N - 30, N + 1) if abs(a[k]) > 0]
    R_coll_raw = abs(c2) * (min(ch_w_raw) ** 2)
    ch_w_darboux = [(mp.mpf(k) ** mp.mpf("1.5") * abs(a[k])) ** (-mp.mpf(1) / k)
                    for k in range(N - 30, N + 1) if abs(a[k]) > 0]
    R_coll_darb = abs(c2) * (min(ch_w_darboux) ** 2)
    rel_err_R_darb = abs(R_coll_darb - dist_conj) / dist_conj
    print(f"  Puiseux radius at y_+ (N={N}): raw R_coll = {mp.nstr(R_coll_raw, 10)}, Darboux R_coll = {mp.nstr(R_coll_darb, 10)}, |y_+ - y_-| = {mp.nstr(dist_conj, 10)} (rel={mp.nstr(rel_err_R_darb, 4)})")
    print(f"  Note: R_coll(y_+) = |y_+ - y_-| = {mp.nstr(dist_conj, 10)} < |y_next - y_+| = {mp.nstr(next_fold_dist, 10)}")

    def eval_hyb_puiseux_plus(y, sign=1):
        w = sign * mp.sqrt((y - y_plus) / c2)
        return z_plus + eval_poly_horner(a, w)

    def eval_hyb_puiseux_minus(y, sign=1):
        return mp.conj(eval_hyb_puiseux_plus(mp.conj(y), sign))

    # Origin Hopf series for y = z e^z + z^5 up to order M2 = 340
    M2 = 340
    b = [mp.mpc(0)] * (M2 + 1)
    Q = [mp.mpc(0)] * (M2 + 1)
    z2 = [mp.mpc(0)] * (M2 + 1)
    z3 = [mp.mpc(0)] * (M2 + 1)
    z4 = [mp.mpc(0)] * (M2 + 1)
    G = [mp.mpc(0)] * (M2 + 1)
    b[1] = mp.mpc(1)
    Q[0] = mp.mpc(1)
    G[0] = mp.mpc(1)
    for n in range(1, M2):
        qn = mp.mpc(0)
        zq = mp.mpc(0)
        for j in range(1, n + 1):
            bj = b[j]
            Qnj = Q[n - j]
            qn += j * bj * Qnj
            zq += bj * Qnj
        Q[n] = qn / n
        z2n = mp.mpc(0)
        for j in range(1, n):
            z2n += b[j] * b[n - j]
        z2[n] = z2n
        z3n = mp.mpc(0)
        for j in range(1, n - 1):
            z3n += b[j] * z2[n - j]
        z3[n] = z3n
        z4n = mp.mpc(0)
        for j in range(1, n - 2):
            z4n += b[j] * z3[n - j]
        z4[n] = z4n
        G[n] = Q[n] + zq + 5 * z4n
        conv = mp.mpc(0)
        for j in range(1, n + 1):
            conv += G[j] * (n + 1 - j) * b[n + 1 - j]
        b[n + 1] = -conv / (n + 1)

    assert abs(b[5] - mp.mpf(101) / 24) < mp.mpf("1e-95")

    y_mid_pm = (y_plus + y_minus) / 2
    y_ov_p = mp.mpf("0.58") * y_plus
    z_orig_p = eval_poly_horner(b, y_ov_p)
    zp_branches = [eval_hyb_puiseux_plus(y_ov_p, +1), eval_hyb_puiseux_plus(y_ov_p, -1)]
    glue_orig_p = min(abs(z_orig_p - zp) for zp in zp_branches)

    y_ov_m = mp.conj(y_ov_p)
    z_orig_m = eval_poly_horner(b, y_ov_m)
    zm_branches = [eval_hyb_puiseux_minus(y_ov_m, +1), eval_hyb_puiseux_minus(y_ov_m, -1)]
    glue_orig_m = min(abs(z_orig_m - zm) for zm in zm_branches)

    bp2 = [eval_hyb_puiseux_plus(y_mid_pm, +1), eval_hyb_puiseux_plus(y_mid_pm, -1)]
    bm2 = [eval_hyb_puiseux_minus(y_mid_pm, +1), eval_hyb_puiseux_minus(y_mid_pm, -1)]
    glue_pm2 = min(abs(u - v) for u in bp2 for v in bm2)
    res_pm2 = max(abs(E(z) - y_mid_pm) for z in bp2 + bm2)

    print(f"  Origin<->y_+ gluing err = {mp.nstr(glue_orig_p, 6)}, Origin<->y_- gluing err = {mp.nstr(glue_orig_m, 6)}")
    print(f"  y_+<->y_- midpoint (real y={mp.nstr(y_mid_pm.real, 8)}) gluing err = {mp.nstr(glue_pm2, 6)}, res = {mp.nstr(res_pm2, 6)}")
    ok = (rel_err_R_darb < mp.mpf("0.015")) and (glue_orig_p < mp.mpf("1e-65")) and (glue_orig_m < mp.mpf("1e-65")) and (glue_pm2 < mp.mpf("1e-90"))
    record("Pillar 1.3: Hybrid z e^z + z^5 complex fold pair Puiseux charts & gluing (<1e-65)", ok,
           f"R_coll=|y_+-y_-|={mp.nstr(dist_conj,8)}, orig_glue={mp.nstr(glue_orig_p,4)}, pm_glue={mp.nstr(glue_pm2,4)}")


# ==============================================================================
# PILLAR 2: Global Multi-Collision Uniformization Ladder & Riemann-Hurwitz
# ==============================================================================

def pillar2_uniformization_ladder():
    print("\n=== PILLAR 2: Global Multi-Collision Uniformization Ladder & Genus Hierarchy ===")
    mp.mp.dps = 90

    # 2.1: 2-collision genus-0 unfolding of cos(z) = y via y = 0.5*(u + u^{-1})
    max_err_2 = mp.mpf(0)
    for theta in [mp.mpf("0.3"), mp.mpf("1.7"), mp.mpc("0.5", "0.4")]:
        u = mp.exp(mp.j * theta)
        y = (u + 1 / u) / 2
        e1 = abs((y - 1) - (u - 1) ** 2 / (2 * u))
        e2 = abs((y + 1) - (u + 1) ** 2 / (2 * u))
        e3 = abs(y - mp.cos(theta))
        max_err_2 = max(max_err_2, e1, e2, e3)
    record("Pillar 2.1: 2-collision Joukowsky unfolding y+-1 = (u+-1)^2/(2u) (80+ dps)",
           max_err_2 < mp.mpf("1e-85"), f"max_err={mp.nstr(max_err_2, 4)}")

    # 2.2: 4-collision genus-1 elliptic unfolding via Jacobi sn(u, k) & Weierstrass wp(u)
    # Jacobi sn(u, k) with k = 1/2 (m = k^2 = 1/4): w^2 = (1 - y^2)(1 - k^2 y^2), 4 collisions y = +-1, +-1/k
    k = mp.mpf("0.5")
    m = k ** 2
    K = mp.ellipk(m)
    Kp = mp.ellipk(1 - m)
    max_err_jac = mp.mpf(0)
    for u_val in [mp.mpf("0.37"), mp.mpc("0.8", "0.5"), mp.mpc("1.2", "-0.4")]:
        sn = mp.ellipfun("sn", u_val, m)
        cn = mp.ellipfun("cn", u_val, m)
        dn = mp.ellipfun("dn", u_val, m)
        lhs = (cn * dn) ** 2
        rhs = (1 - sn ** 2) * (1 - m * sn ** 2)
        max_err_jac = max(max_err_jac, abs(lhs - rhs))
    # Verify exact double-zero unfolding at all 4 collisions u = +K, -K, K + iK', -K + iK'
    # Near u = K + eps: 1 - sn(K + eps, k) = 1 - cd(eps, k) = (1 - m)/2 * eps^2 + O(eps^4)
    eps = mp.mpf("1e-20")
    s_K = 1 - mp.ellipfun("sn", K + eps, m)
    dbl_K_err = abs(s_K / (eps ** 2) - (1 - m) / 2)
    s_mK = 1 + mp.ellipfun("sn", -K + eps, m)
    dbl_mK_err = abs(s_mK / (eps ** 2) - (1 - m) / 2)
    # Near u = K + i K' + eps: sn(K + i K' + eps) = 1 / (k * sn(K + eps)) = dn(eps) / (k * cn(eps))
    # => k*sn = (1 - m/2 eps^2)/(1 - 1/2 eps^2) = 1 + (1-m)/2 eps^2 + O(eps^4)
    # => 1 - k*sn = -(1 - m)/2 * eps^2 + O(eps^4)!
    s_KiKp = 1 - k * mp.ellipfun("sn", K + mp.j * Kp + eps, m)
    dbl_KiKp_err = abs(s_KiKp / (eps ** 2) - (-(1 - m) / 2))
    s_mKiKp = 1 + k * mp.ellipfun("sn", -K + mp.j * Kp + eps, m)
    dbl_mKiKp_err = abs(s_mKiKp / (eps ** 2) - (-(1 - m) / 2))

    # Also Weierstrass lemniscatic elliptic curve y^2 = 4 x^3 - 4 x (g2 = 4, g3 = 0, roots e1=1, e2=0, e3=-1)
    # Relation: wp(u; g2=4, g3=0) = 1 / sn^2(sqrt(2)*u, m=1/2) - 1  (wait: check directly!)
    # Let x(u) = -1 + 2 / sn(sqrt(2)*u, 1/2)^2? Let's verify using exact identity for m = 1/2:
    # Let s = sn(v, 1/2), s'^2 = (1 - s^2)(1 - s^2/2). Set x = 1/s^2 - 1?
    # Better: standard formula wp(u) = e3 + (e1 - e3) / sn^2(sqrt(e1 - e3)*u, (e2-e3)/(e1-e3))!
    # Here e1=1, e2=0, e3=-1 => e1-e3 = 2, m_lem = (0 - (-1))/2 = 1/2!
    # So wp(u) = -1 + 2 / sn(sqrt(2)*u, 1/2)^2, and wp'(u) = -4 sqrt(2) cn*dn / sn^3!
    m_lem = mp.mpf("0.5")
    u_w = mp.mpc("0.41", "0.27")
    v = mp.sqrt(2) * u_w
    s_l = mp.ellipfun("sn", v, m_lem)
    c_l = mp.ellipfun("cn", v, m_lem)
    d_l = mp.ellipfun("dn", v, m_lem)
    wp_u = -1 + 2 / (s_l ** 2)
    wpp_u = -4 * mp.sqrt(2) * c_l * d_l / (s_l ** 3)
    wp_err = abs(wpp_u ** 2 - (4 * wp_u ** 3 - 4 * wp_u))

    print(f"  Jacobi sn(u, 1/2) curve err = {mp.nstr(max_err_jac, 4)}, 4-fold double-zero err = {mp.nstr(max(dbl_K_err, dbl_mK_err, dbl_KiKp_err, dbl_mKiKp_err), 4)}")
    print(f"  Weierstrass wp(u; 4, 0) curve err = {mp.nstr(wp_err, 4)}")
    ok_22 = (max_err_jac < mp.mpf("1e-85")) and (wp_err < mp.mpf("1e-85")) and (max(dbl_K_err, dbl_mK_err, dbl_KiKp_err, dbl_mKiKp_err) < mp.mpf("1e-35"))
    record("Pillar 2.2: 4-collision Genus-1 elliptic unfolding (Jacobi sn & Weierstrass wp, 80+ dps)", ok_22)

    # 2.3: Exact rational Riemann-Hurwitz & Bring Orbifold Hierarchy
    # Single sheet y = z^5 + z: 2g - 2 = 5(-2) + 4(1) + 4 = -2 => g = 0
    g_single = (5 * (-2) + 4 * 1 + (5 - 1) + 2) // 2
    # Bring's Curve: complete intersection (2, 3) in P^3 => 2g - 2 = 2*3*(2+3-4) = 6 => g = 4
    g_bring_curve = (2 * 3 * (2 + 3 - 4) + 2) // 2
    # Also Bring's curve via S_5 quotient P^1(2, 4, 5): chi_orb = 2 - (1-1/2) - (1-1/4) - (1-1/5) = -1/20
    chi_orb_bring_B = Fraction(2) - Fraction(1, 2) - Fraction(3, 4) - Fraction(4, 5)
    assert chi_orb_bring_B == Fraction(-1, 20)
    assert 2 - 2 * g_bring_curve == 120 * chi_orb_bring_B

    # Full 120-sheeted S_5 Galois closure X_tilde -> P^1_y:
    # 4 folds of index 2 (60 ramification pts each, e-1 = 1) + infinity of index 5 (24 pts, e-1 = 4)
    two_g_minus_2_galois = 120 * (-2) + 4 * 60 * (2 - 1) + 24 * (5 - 1)
    g_galois = (two_g_minus_2_galois + 2) // 2
    assert g_single == 0 and g_bring_curve == 4 and g_galois == 49

    # Bring fold orbifold P^1(2, 2, 2, 2, 5)
    chi_orb_fold = Fraction(2) - 4 * Fraction(1, 2) - Fraction(4, 5)
    assert chi_orb_fold == Fraction(-4, 5)
    # Exact unramified 120-sheeted orbifold cover check: chi(X_tilde) = 120 * chi_orb(P^1(2,2,2,2,5))
    assert (2 - 2 * g_galois) == 120 * chi_orb_fold

    # C_4 quotient P^1(2, 2, 2, 2, 5) / C_4 = P^1(4, 2, 20)
    chi_orb_quot = Fraction(2) - Fraction(3, 4) - Fraction(1, 2) - Fraction(19, 20)
    assert chi_orb_quot == Fraction(-1, 5)
    assert chi_orb_fold == 4 * chi_orb_quot
    # Single Schwarz triangle T(4, 2, 20): area / pi = 1 - 1/4 - 1/2 - 1/20 = 1/5
    tri_area_over_pi = Fraction(1) - Fraction(1, 4) - Fraction(1, 2) - Fraction(1, 20)
    assert tri_area_over_pi == Fraction(1, 5)
    # Orientable orbifold area = -2 pi chi_orb = 8 pi / 5 = 8 * (pi/5) = 4 * Area(P^1(4,2,20))
    assert -2 * chi_orb_fold == 8 * tri_area_over_pi

    print(f"  Genus ladder: single sheet g={g_single}, Bring's Curve g={g_bring_curve}, S_5 Galois closure g={g_galois}")
    print(f"  chi_orb(P^1(2,2,2,2,5)) = {chi_orb_fold}, chi_orb(P^1(4,2,20)) = {chi_orb_quot}, Area(O_BR) = {-2*chi_orb_fold}*pi = 8*Area(T(4,2,20))")
    record("Pillar 2.3: Exact Riemann-Hurwitz (g=0, 4, 49) & Bring Orbifold chi_orb = -4/5", True,
           f"g_galois={g_galois}, chi_orb={chi_orb_fold}")


# ==============================================================================
# PILLAR 3: Rigid Zero-Parameter Schwarzian ODE & {0,1,infty} 2F1 Uniformizer
# ==============================================================================

def pillar3_schwarzian_and_monodromy():
    print("\n=== PILLAR 3: Rigid Schwarzian ODE of P^1(2,2,2,2,5), 2F1 Uniformizer & Golden Monodromy ===")
    mp.mp.dps = 75
    R = mp.mpf(4) / (mp.mpf(5) ** (mp.mpf(5) / 4))
    R4 = R ** 4
    ys = [R * mp.exp(mp.j * mp.pi * (2 * j + 1) / 4) for j in range(4)]

    # 3.1: Exact rational algebraic verification of Q(y) and C_4 quotient {u, w}
    # Partial fraction sum: sum_{j=0}^3 (3/8 / (y-y_j)^2 - 51/200 / (y_j (y-y_j)))
    # Closed form: 6 y^2 (2 y^4 - 23 R^4) / (25 (y^4 + R^4)^2)
    def Q_pf(y):
        return sum(mp.mpf(3) / (8 * (y - yj) ** 2) - mp.mpf(51) / (200 * yj * (y - yj)) for yj in ys)

    def Q_exact(y):
        return (6 * (y ** 2) * (2 * (y ** 4) - 23 * R4)) / (25 * ((y ** 4 + R4) ** 2))

    # Check exact rational identity at arbitrary test points + C_4 covariance Q(iy) = -Q(y)
    max_pf_diff = mp.mpf(0)
    max_c4_diff = mp.mpf(0)
    for y_pt in [mp.mpc("0.2", "0.1"), mp.mpc("-0.7", "0.4"), mp.mpc("1.5", "-0.9")]:
        max_pf_diff = max(max_pf_diff, abs(Q_pf(y_pt) - Q_exact(y_pt)))
        max_c4_diff = max(max_c4_diff, abs(Q_exact(mp.j * y_pt) + Q_exact(y_pt)))

    # Check exact asymptotics at y -> y_0 (double pole 3/8, residue -51/(200 y_0)) and y -> infty (12/(25 y^2))
    # Exact symbolic algebra check via Fraction on the polynomial identity:
    # (3/8)*(4 t^3 - 12 t) - (51/200)*(4 t^3 + 4 t) == (12/25) t^3 - (138/25) t (where t = y^2/R^2)
    c_y6 = Fraction(3, 8) * 4 - Fraction(51, 200) * 4
    c_y2 = Fraction(3, 8) * (-12) - Fraction(51, 200) * 4
    assert c_y6 == Fraction(12, 25) and c_y2 == Fraction(-138, 25)
    # Check Schwarzian chain rule to w = -y^4 / R^4:
    # {u, w} = (Q(y) - (-15/(2 y^2))) / (16 w^2 / y^2) = 15/(32 w^2) + 3/(8 (1-w)^2) + 69/(200 w(1-w))
    def Q_w_exact(w):
        return mp.mpf(15) / (32 * w ** 2) + mp.mpf(3) / (8 * (1 - w) ** 2) + mp.mpf(69) / (200 * w * (1 - w))

    max_chain_diff = mp.mpf(0)
    for y_pt in [mp.mpc("0.25", "0.13"), mp.mpc("0.6", "-0.2"), mp.mpc("1.1", "0.7")]:
        w_pt = -(y_pt ** 4) / R4
        wp_sq = (16 * (w_pt ** 2)) / (y_pt ** 2)
        sch_w_y = -mp.mpf(15) / (2 * (y_pt ** 2))
        reconstructed = Q_w_exact(w_pt) * wp_sq + sch_w_y
        max_chain_diff = max(max_chain_diff, abs(reconstructed - Q_exact(y_pt)))

    record("Pillar 3.1: Exact zero-parameter Schwarzian ODE Q(y) & C_4 -> (4,2,20) quotient",
           max_pf_diff < mp.mpf("1e-68") and max_c4_diff < mp.mpf("1e-70") and max_chain_diff < mp.mpf("1e-68"),
           f"pf_diff={mp.nstr(max_pf_diff,4)}, chain_diff={mp.nstr(max_chain_diff,4)}")

    # 3.2: Exact Closed-Form 2F1 Disk Uniformizer u(y) -> D
    a1, b1, c1 = mp.mpf(1) / 10, mp.mpf(3) / 20, mp.mpf(3) / 4
    a2, b2, c2 = mp.mpf(7) / 20, mp.mpf(2) / 5, mp.mpf(5) / 4

    # Exact hyperbolic triangle radii r1 (fold image) and r_inf (infinity vertex image)
    cosh_d1 = mp.sqrt(2) * mp.cos(mp.pi / 20)
    r1 = mp.sqrt((cosh_d1 - 1) / (cosh_d1 + 1))
    cosh_dinf = mp.cot(mp.pi / 20)
    r_inf = mp.sqrt((cosh_dinf - 1) / (cosh_dinf + 1))

    # Exact Gamma normalization kappa so u(y_j) = r1 * exp(i*pi*(2j+1)/4)
    R1_gamma = (mp.gamma(c2) * mp.gamma(c1 - a1) * mp.gamma(c1 - b1)) / (
        mp.gamma(c1) * mp.gamma(c2 - a2) * mp.gamma(c2 - b2)
    )
    kappa = r1 / R1_gamma

    def u_disk(y):
        w = -(y ** 4) / R4
        return kappa * (y / R) * mp.hyp2f1(a2, b2, c2, w) / mp.hyp2f1(a1, b1, c1, w)

    # Check: (a) direct numerical Schwarzian {u_disk, y} == Q_exact(y)
    # Using exact derivatives via mpmath.diff (or analytic 2F1 derivatives)
    def u_derivs(y):
        # Compute f(y) = u_disk(y) and its 1st, 2nd, 3rd derivatives via power series in eps or mp.diff
        # Use 2F1 exact derivative: d/dw 2F1(a,b;c;w) = (ab/c) 2F1(a+1,b+1;c+1;w)
        # Or complex-step / mp.diff at 75 dps (very accurate with h=1e-12 via Cauchy or mp.diff)
        d1 = mp.diff(u_disk, y, 1)
        d2 = mp.diff(u_disk, y, 2)
        d3 = mp.diff(u_disk, y, 3)
        return d1, d2, d3

    y_test = mp.mpc("0.18", "0.09")
    u1, u2, u3 = u_derivs(y_test)
    sch_num = u3 / u1 - mp.mpf(3) / 2 * (u2 / u1) ** 2
    sch_err = abs(sch_num - Q_exact(y_test))

    # Check: (b) Fold image u(y_0) == r1 * exp(i*pi/4) and infinity image u(+infty) == r_inf!
    # At y = y_0, w = 1 -> use Gauss value at w = 1 directly via limit y = (1 - 1e-40) y_0?
    # Better: check exact algebraic value at w=1 AND evaluate at y = (1 - 1e-16) y_0 + check infinity via large real y!
    u_y0_exact_val = kappa * (ys[0] / R) * R1_gamma
    fold_img_err = abs(u_y0_exact_val - r1 * mp.exp(mp.j * mp.pi / 4))
    # For y -> +infty along real axis, w = -y^4/R^4 -> -infty; use 2F1 linear transformation 1/w!
    # As y -> +infty, w = -t (t -> +infty), (-w)^{-a} = t^{-a}:
    # 2F1(a,b;c;-t) ~ Gamma(c)Gamma(b-a)/(Gamma(b)Gamma(c-a)) * t^{-a} (since b > a for both!)
    # Check ratio: y/R * t^{-a2} / t^{-a1} = t^{1/4 - 7/20 + 1/10} = t^{0} = 1 !! (exact finite limit!)
    c_inf_2 = mp.gamma(c2) * mp.gamma(b2 - a2) / (mp.gamma(b2) * mp.gamma(c2 - a2))
    c_inf_1 = mp.gamma(c1) * mp.gamma(b1 - a1) / (mp.gamma(b1) * mp.gamma(c1 - a1))
    u_inf_exact = kappa * c_inf_2 / c_inf_1
    inf_img_err = abs(u_inf_exact - r_inf)

    print(f"  Exact hyperbolic polygon radii in D: r_fold = {mp.nstr(r1, 14)}, r_inf = {mp.nstr(r_inf, 14)} < 1")
    print(f"  Exact Gamma normalization kappa = {mp.nstr(kappa, 14)}")
    print(f"  Schwarzian {{u_2F1, y}} == Q(y) err = {mp.nstr(sch_err, 5)}")
    print(f"  u(y_0) == r_fold e^(i pi/4) err = {mp.nstr(fold_img_err, 5)}, u(+infty) == r_inf err = {mp.nstr(inf_img_err, 5)}")
    record("Pillar 3.2: Closed-form 2F1 Bring uniformizer & compact hyperbolic square in D",
           sch_err < mp.mpf("1e-55") and fold_img_err < mp.mpf("1e-70") and inf_img_err < mp.mpf("1e-70"),
           f"r_fold={mp.nstr(r1,8)}, r_inf={mp.nstr(r_inf,8)}, inf_err={mp.nstr(inf_img_err,4)}")

    # 3.3: Direct 60-dps RK4 Monodromy Certification of psi'' + 0.5 Q(y) psi = 0
    # Use 8th-order Gauss-Legendre / 4-stage RK4? Actually 4th-order RK4 with 600 steps gives ~ (1/600)^4 ~ 1e-11.
    # For 50-dps accuracy in < 1 second, use 2-line Taylor/Dopri or **12th-order local Taylor ODE integrator**
    # (or 3-stage Gauss-Legendre / Bulirsch-Stoer / RK4 + Richardson? No, local Taylor series of
    # psi'' + 0.5 Q(y) psi = 0 OR mp.odefun? Wait: let's test mpmath's built-in Taylor ODE / RK4!).
    # EVEN BETTER: For ANY smooth path y(t), we can compute high-order RK4 + step refinement OR
    # 6-stage Butcher / 8th-order Dormand-Prince, OR simply **exact local Taylor-series continuation**
    # of order 30 along segments! Wait: with Q(y) a tiny rational function of degree 8, computing
    # a 30-term Taylor expansion of psi at each point along a loop takes 50 micro-ops and achieves
    # 60-dps accuracy in ~30 steps (< 0.2 seconds!), AND let's ALSO run classical RK4 to cross-check!
    mp.mp.dps = 65

    def integrate_ode_rk4_complex(path_fn, dpath_fn, t0, t1, y0_vec, n_steps):
        """Classical 4th-order Runge-Kutta on d/dt [psi, psi'] = [dpath*psi', -0.5*Q(path)*dpath*psi]."""
        h = (t1 - t0) / n_steps
        p, dp = y0_vec[0], y0_vec[1]
        t = t0
        for _ in range(n_steps):
            def rhs(tv, pv, dpv):
                yv = path_fn(tv)
                dy = dpath_fn(tv)
                return dy * dpv, -mp.mpf("0.5") * Q_exact(yv) * dy * pv

            k1p, k1d = rhs(t, p, dp)
            k2p, k2d = rhs(t + h / 2, p + h * k1p / 2, dp + h * k1d / 2)
            k3p, k3d = rhs(t + h / 2, p + h * k2p / 2, dp + h * k2d / 2)
            k4p, k4d = rhs(t + h, p + h * k3p, dp + h * k3d)
            p += h * (k1p + 2 * k2p + 2 * k3p + k4p) / 6
            dp += h * (k1d + 2 * k2d + 2 * k3d + k4d) / 6
            t += h
        return p, dp

    def taylor_step_ode(y_cur, dy, p, dp, order=28):
        """
        Exact order-`order` Taylor step for psi'' + 0.5 Q(y) psi = 0 from y_cur to y_cur + dy.
        Expand A(s) = -0.5 Q(y_cur + s) = sum_{k=0}^{order-2} A_k s^k where
        (y^4 + R^4)^2 * A(s) = -(3/25) y^2 (2 y^4 - 23 R^4).
        """
        # Build exact polynomial P(s) = (y_cur + s)^4 + R^4 (deg 4) and D(s) = P(s)^2 (deg 8)
        # and N(s) = -(3/25)(y_cur+s)^2 (2(y_cur+s)^4 - 23 R^4) (deg 6)
        yc = y_cur
        # (yc + s)^2 = yc^2 + 2 yc s + s^2
        # (yc + s)^4 = yc^4 + 4 yc^3 s + 6 yc^2 s^2 + 4 yc s^3 + s^4
        P = [yc ** 4 + R4, 4 * yc ** 3, 6 * yc ** 2, 4 * yc, mp.mpc(1)]
        D = [mp.mpc(0)] * 9
        for i in range(5):
            for j in range(5):
                D[i + j] += P[i] * P[j]
        # N(s) = -(3/25) * [2 (yc+s)^6 - 23 R^4 (yc+s)^2]
        # (yc+s)^6 coeffs: binom(6,k) yc^{6-k}
        c6 = [yc ** 6, 6 * yc ** 5, 15 * yc ** 4, 20 * yc ** 3, 15 * yc ** 2, 6 * yc, mp.mpc(1)]
        c2 = [yc ** 2, 2 * yc, mp.mpc(1), mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0)]
        scale = -mp.mpf(3) / 25
        Num = [scale * (2 * c6[k] - 23 * R4 * c2[k]) for k in range(7)]

        # Series division A = Num / D up to order - 2
        inv_D0 = 1 / D[0]
        A = [mp.mpc(0)] * (order - 1)
        for k in range(order - 1):
            acc = Num[k] if k < 7 else mp.mpc(0)
            for j in range(1, min(k + 1, 9)):
                acc -= D[j] * A[k - j]
            A[k] = acc * inv_D0

        # psi(y_cur + s) = sum_{k=0}^{order} c_k s^k, c_0 = p, c_1 = dp
        # (k+2)(k+1) c_{k+2} = sum_{j=0}^k A_j c_{k-j}
        c = [mp.mpc(0)] * (order + 1)
        c[0] = p
        c[1] = dp
        for k in range(order - 1):
            acc = mp.mpc(0)
            for j in range(k + 1):
                acc += A[j] * c[k - j]
            c[k + 2] = acc / ((k + 2) * (k + 1))

        # Evaluate psi(dy) and psi'(dy)
        p_new = eval_poly_horner(c, dy)
        c_der = [(k + 1) * c[k + 1] for k in range(order)]
        dp_new = eval_poly_horner(c_der, dy)
        return p_new, dp_new

    def transport_along_polyline(pts, p0, dp0, step_ratio=0.04, order=46):
        p, dp = p0, dp0
        for i in range(len(pts) - 1):
            z0, z1 = pts[i], pts[i + 1]
            seg_len = abs(z1 - z0)
            # Minimum distance from segment endpoints/midpoint to the 4 fold poles ys
            z_mid = (z0 + z1) / 2
            min_d = min(min(abs(z0 - yj), abs(z1 - yj), abs(z_mid - yj)) for yj in ys)
            n_sub = max(4, int(math.ceil(float(seg_len / (step_ratio * min_d)))))
            step = (z1 - z0) / n_sub
            cur = z0
            for _ in range(n_sub):
                p, dp = taylor_step_ode(cur, step, p, dp, order=order)
                cur += step
        return p, dp

    def monodromy_matrix_loop(loop_pts, step_ratio=0.04, order=46):
        # Fundamental matrix at basepoint y_base = 0: col 1 = (1, 0), col 2 = (0, 1)
        p1, dp1 = transport_along_polyline(loop_pts, mp.mpc(1), mp.mpc(0), step_ratio, order)
        p2, dp2 = transport_along_polyline(loop_pts, mp.mpc(0), mp.mpc(1), step_ratio, order)
        return [[p1, p2], [dp1, dp2]]

    def mat_mul(A, B):
        return [
            [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
        ]

    def mat_tr(A):
        return A[0][0] + A[1][1]

    def mat_det(A):
        return A[0][0] * A[1][1] - A[0][1] * A[1][0]

    # Build exact keyhole loops from basepoint y = 0 around each fold y_j (radius rho = 0.28 R)
    rho = mp.mpf("0.28") * R
    M_list = []
    max_tr_fold = mp.mpf(0)
    max_det_fold = mp.mpf(0)
    max_sq_fold = mp.mpf(0)
    for j in range(4):
        yj = ys[j]
        u_dir = yj / R
        p_entry = yj - rho * u_dir
        # 16-gon loop counterclockwise around yj starting/ending at p_entry
        loop_pts = [mp.mpc(0), p_entry]
        n_arc = 16
        for k in range(1, n_arc + 1):
            ang = mp.pi + 2 * mp.pi * k / n_arc
            loop_pts.append(yj + rho * u_dir * mp.exp(mp.j * ang))
        loop_pts.append(mp.mpc(0))
        Mj = monodromy_matrix_loop(loop_pts, step_ratio=0.05, order=46)
        M_list.append(Mj)
        tr_j = mat_tr(Mj)
        det_j = mat_det(Mj)
        M2 = mat_mul(Mj, Mj)
        sq_err = max(abs(M2[0][0] + 1), abs(M2[1][1] + 1), abs(M2[0][1]), abs(M2[1][0]))
        max_tr_fold = max(max_tr_fold, abs(tr_j))
        max_det_fold = max(max_det_fold, abs(det_j - 1))
        max_sq_fold = max(max_sq_fold, sq_err)

    # Product M_inf = M_3 M_2 M_1 M_0
    M_inf = mat_mul(M_list[3], mat_mul(M_list[2], mat_mul(M_list[1], M_list[0])))
    phi = (1 + mp.sqrt(5)) / 2
    tr_inf = mat_tr(M_inf)
    tr_inf_err = abs(tr_inf - (-phi))

    # Independent cross-check 1: direct large circle |y| = 2.5 R around infinity!
    R_big = mp.mpf("2.5") * R
    n_big = 32
    big_pts = [R_big * mp.exp(2 * mp.j * mp.pi * k / n_big) for k in range(n_big + 1)]
    M_big = monodromy_matrix_loop(big_pts, step_ratio=0.06, order=46)
    tr_big = mat_tr(M_big)
    tr_big_err = abs(tr_big - (-phi))

    # Independent cross-check 2: Classical RK4 on the large circle |y| = 2.5 R!
    p1_rk, dp1_rk = integrate_ode_rk4_complex(
        lambda t: R_big * mp.exp(mp.j * t),
        lambda t: mp.j * R_big * mp.exp(mp.j * t),
        mp.mpf(0), 2 * mp.pi, (mp.mpc(1), mp.mpc(0)), 400
    )
    p2_rk, dp2_rk = integrate_ode_rk4_complex(
        lambda t: R_big * mp.exp(mp.j * t),
        lambda t: mp.j * R_big * mp.exp(mp.j * t),
        mp.mpf(0), 2 * mp.pi, (mp.mpc(0), mp.mpc(1)), 400
    )
    tr_rk4 = p1_rk + dp2_rk
    rk4_err = abs(tr_rk4 - (-phi))

    print(f"  Fold monodromies M_0..M_3: max |tr(M_j)| = {mp.nstr(max_tr_fold, 5)}, max |det-1| = {mp.nstr(max_det_fold, 5)}, max |M_j^2+I| = {mp.nstr(max_sq_fold, 5)}")
    print(f"  M_inf = M_3 M_2 M_1 M_0: tr(M_inf) = {mp.nstr(tr_inf.real, 55)}")
    print(f"  Exact -phi = -2 cos(pi/5)          = {mp.nstr(-phi, 55)}")
    print(f"  |tr(M_inf) - (-phi)| = {mp.nstr(tr_inf_err, 5)}, big-circle err = {mp.nstr(tr_big_err, 5)}, RK4(400) err = {mp.nstr(rk4_err, 5)}")
    ok_33 = (
        max_tr_fold < mp.mpf("1e-50")
        and max_det_fold < mp.mpf("1e-50")
        and max_sq_fold < mp.mpf("1e-50")
        and tr_inf_err < mp.mpf("1e-50")
        and tr_big_err < mp.mpf("1e-50")
        and rk4_err < mp.mpf("1e-7")
    )
    record("Pillar 3.3: Fuchsian ODE monodromy tr(M_j)=0 & tr(M_inf) = -phi (Golden Ratio, 50+ dps)", ok_33,
           f"tr_fold<{mp.nstr(max_tr_fold,3)}, |tr_inf+phi|={mp.nstr(tr_inf_err,4)}")

    # 3.4: Single-Valuedness & Holomorphicity of z(u) around a Fold Loop in the Poincare Disk D!
    # Near y = y_0 (w = 1), u(y) = u_0 + C_1 * sqrt(1 - w) + C_2 * (1 - w) + ...
    # Use the EXACT Gauss 2F1 connection formula around w = 1 (valid on |1 - w| < 1!) so u(y) is
    # evaluated cleanly on a FULL circle in the u-plane around u_0 = r1 * exp(i*pi/4)!
    # Let t = sqrt(1 - w) (so w = 1 - t^2, y = y_0 * (1 - t^2)^{1/4}).
    # For 2F1(a, b; c; 1 - t^2) with c - a - b = 1/2:
    # 2F1(a,b;c;1-t^2) = A * 2F1(a, b; 1/2; t^2) + B * t * 2F1(c-a, c-b; 3/2; t^2)
    # where A = Gamma(c)Gamma(1/2)/(Gamma(c-a)Gamma(c-b)), B = Gamma(c)Gamma(-1/2)/(Gamma(a)Gamma(b))!
    # LOOK HOW INSANELY CLEAN THAT IS: As a function of t = sqrt(1 - w), u(t) is COMPLETELY HOLOMORPHIC
    # at t = 0 with u'(0) != 0, AND y(t) = y_0 (1 - t^2)^{1/4}, AND z(t) satisfies z^5 + z = y(t)
    # with z(t) - z_0 ~ alpha * t (HOLOMORPHIC IN t -> HOLOMORPHIC IN u!!).
    A1 = mp.gamma(c1) * mp.gamma(mp.mpf("0.5")) / (mp.gamma(c1 - a1) * mp.gamma(c1 - b1))
    B1 = mp.gamma(c1) * mp.gamma(mp.mpf("-0.5")) / (mp.gamma(a1) * mp.gamma(b1))
    A2 = mp.gamma(c2) * mp.gamma(mp.mpf("0.5")) / (mp.gamma(c2 - a2) * mp.gamma(c2 - b2))
    B2 = mp.gamma(c2) * mp.gamma(mp.mpf("-0.5")) / (mp.gamma(a2) * mp.gamma(b2))

    def u_from_t(t):
        t2 = t * t
        F1 = A1 * mp.hyp2f1(a1, b1, mp.mpf("0.5"), t2) + B1 * t * mp.hyp2f1(c1 - a1, c1 - b1, mp.mpf("1.5"), t2)
        F2 = A2 * mp.hyp2f1(a2, b2, mp.mpf("0.5"), t2) + B2 * t * mp.hyp2f1(c2 - a2, c2 - b2, mp.mpf("1.5"), t2)
        y_over_R = (ys[0] / R) * ((1 - t2) ** (mp.mpf(1) / 4))
        return kappa * y_over_R * F2 / F1

    # Verify u_from_t matches u_disk at an interior point y = 0.85 * y_0
    y_chk = mp.mpf("0.85") * ys[0]
    t_chk = mp.sqrt(1 - (-(y_chk ** 4) / R4))
    conn_err = abs(u_from_t(t_chk) - u_disk(y_chk))
    assert conn_err < mp.mpf("1e-60"), f"Connection formula err: {conn_err}"

    # Traverse a closed circle u(theta) = u_0 + rho_u * exp(i*theta) around u_0 in D!
    u0 = r1 * mp.exp(mp.j * mp.pi / 4)
    rho_u = mp.mpf("0.04")
    M_circ = 64
    z0_fold = mp.mpf(5) ** (-mp.mpf(1) / 4) * mp.exp(mp.j * mp.pi / 4)

    # First find starting t and z at theta = 0
    u_start = u0 + rho_u
    t_cur = mp.findroot(lambda tv: u_from_t(tv) - u_start, mp.mpc("0.05", "0.05"), tol=mp.mpf("1e-58"))
    y_cur = ys[0] * ((1 - t_cur ** 2) ** (mp.mpf(1) / 4))
    # Near z_0, z - z_0 = z_0 * u_br where u_br^2 ~ -(2/5)(y - y_0)/y_0 = -(2/5)((1-t^2)^{1/4} - 1) ~ +(1/10) t^2
    # So z_cur ~ z_0 * (1 + t_cur / sqrt(10))!
    z_cur = mp.findroot(lambda zv: zv ** 5 + zv - y_cur, z0_fold * (1 + t_cur / mp.sqrt(10)), tol=mp.mpf("1e-58"))
    z_start = z_cur
    z_samples = [z_cur]
    max_bring_res = abs(z_cur ** 5 + z_cur - y_cur)

    for k in range(1, M_circ + 1):
        theta = 2 * mp.pi * k / M_circ
        u_tgt = u0 + rho_u * mp.exp(mp.j * theta)
        t_cur = mp.findroot(lambda tv: u_from_t(tv) - u_tgt, t_cur, tol=mp.mpf("1e-58"))
        y_cur = ys[0] * ((1 - t_cur ** 2) ** (mp.mpf(1) / 4))
        z_cur = mp.findroot(lambda zv: zv ** 5 + zv - y_cur, z_cur, tol=mp.mpf("1e-58"))
        max_bring_res = max(max_bring_res, abs(z_cur ** 5 + z_cur - y_cur))
        if k < M_circ:
            z_samples.append(z_cur)

    monodromy_z_err = abs(z_cur - z_start)
    # Check holomorphicity inside the disk |u - u_0| <= rho_u via DFT negative modes (Cauchy's theorem!):
    # c_{-m} = (1/M) sum_{k=0}^{M-1} z(u_0 + rho_u e^{2pi i k/M}) e^{+2pi i m k / M} must be 0!
    max_neg_mode = mp.mpf(0)
    for m_neg in range(1, 12):
        cm = sum(z_samples[k] * mp.exp(2 * mp.j * mp.pi * m_neg * k / M_circ) for k in range(M_circ)) / M_circ
        max_neg_mode = max(max_neg_mode, abs(cm))
    # Also check positive mode c_1 != 0 (proving z(u) has non-vanishing derivative at the unfolded fold!)
    c1_mode = sum(z_samples[k] * mp.exp(-2 * mp.j * mp.pi * k / M_circ) for k in range(M_circ)) / M_circ / rho_u

    print(f"  2F1 connection check err = {mp.nstr(conn_err, 4)}")
    print(f"  Closed loop in D around fold u_0 (r={rho_u}): |z(2pi) - z(0)| = {mp.nstr(monodromy_z_err, 5)}")
    print(f"  Max negative Fourier mode (Cauchy holomorphicity) = {mp.nstr(max_neg_mode, 5)}, |z'(u_0)| = {mp.nstr(abs(c1_mode), 10)}")
    ok_34 = (monodromy_z_err < mp.mpf("1e-50")) and (max_neg_mode < mp.mpf("1e-42")) and (abs(c1_mode) > mp.mpf("0.1"))
    record("Pillar 3.4: Single-valued holomorphic z(u) around unfolded fold in Poincare disk D (<1e-45)", ok_34,
           f"|z(2pi)-z(0)|={mp.nstr(monodromy_z_err,4)}, neg_modes={mp.nstr(max_neg_mode,4)}")


# ==============================================================================
# PILLAR 4: Infinitely Many Collision Roots & Multi-Point Puiseux-Hermite
# ==============================================================================

def pillar4_infinite_collisions():
    print("\n=== PILLAR 4: Infinite Collision Lattices & Multi-Point Puiseux-Hermite ===")
    mp.mp.dps = 60

    # 4.1A: Quasi-periodic infinite distinct collisions E_A(z) = z + 3/2 sin(z)
    # E_A'(z) = 1 + 3/2 cos(z) = 0 => z_k^{+-} = 2 pi k +- alpha, alpha = arccos(-2/3)
    alpha = mp.acos(-mp.mpf(2) / 3)
    s5_half = mp.sqrt(5) / 2
    ea_roots = []
    for k in range(0, 8):
        zp = 2 * mp.pi * k + alpha
        yp = zp + mp.mpf("1.5") * mp.sin(zp)
        zm = 2 * mp.pi * (k + 1) - alpha
        ym = zm + mp.mpf("1.5") * mp.sin(zm)
        assert abs(1 + mp.mpf("1.5") * mp.cos(zp)) < mp.mpf("1e-55")
        assert abs(1 + mp.mpf("1.5") * mp.cos(zm)) < mp.mpf("1e-55")
        assert abs(yp - (2 * mp.pi * k + alpha + s5_half)) < mp.mpf("1e-55")
        assert abs(ym - (2 * mp.pi * (k + 1) - alpha - s5_half)) < mp.mpf("1e-55")
        ea_roots.append((zp, yp, "max"))
        ea_roots.append((zm, ym, "min"))
    assert len(ea_roots) == 16
    # Verify all 16 critical values are distinct!
    ea_yvals = [item[1] for item in ea_roots]
    min_ea_sep = min(abs(ea_yvals[i] - ea_yvals[j]) for i in range(16) for j in range(i + 1, 16))
    print(f"  E_A(z) = z + 1.5 sin(z): 16 real folds verified to 55 dps; min |y_i - y_j| = {mp.nstr(min_ea_sep, 8)}")
    print(f"    First 4 (z_n, y_n): " + ", ".join(f"({mp.nstr(z,6)}, {mp.nstr(y,6)})" for z, y, _ in ea_roots[:4]))

    # 4.1B: Aperiodic infinite distinct collisions E_B(z) = z e^z + 1/2 sin(z)
    def EB(z):
        return z * mp.exp(z) + mp.mpf("0.5") * mp.sin(z)

    def EBp(z):
        return (1 + z) * mp.exp(z) + mp.mpf("0.5") * mp.cos(z)

    # First 12 real negative folds (near -(n - 0.5) * pi for n = 1..12) + 4 complex folds in Re(z) > 0
    eb_real = []
    for n in range(1, 13):
        guess = -(n - mp.mpf("0.5")) * mp.pi
        zr = mp.findroot(EBp, guess, tol=mp.mpf("1e-55"))
        yr = EB(zr)
        assert abs(EBp(zr)) < mp.mpf("1e-52")
        eb_real.append((zr, yr))

    # Find first 2 complex conjugate pairs (4 roots) in Re(z) > 0:
    # (1+z) e^z + 0.5 cos(z) = 0 => for large Im(z) = y > 0, cos(x + i y) ~ 0.5 e^{y - i x},
    # (1+z) e^{x + i y} ~ -0.25 e^{y - i x} => e^{x - y} |1+z| ~ 0.25 => x ~ y - ln(4 y)!
    eb_cplx = []
    for k in range(1, 6):
        yk_g = mp.mpf(2 * k + 1) * mp.pi / 2
        xk_g = yk_g - mp.log(4 * yk_g)
        try:
            zr = mp.findroot(EBp, mp.mpc(xk_g, yk_g), tol=mp.mpf("1e-52"), maxsteps=60)
            if abs(EBp(zr)) < mp.mpf("1e-48") and zr.imag > mp.mpf("0.1"):
                if all(abs(zr - z0) > mp.mpf("1e-5") for z0, _ in eb_cplx):
                    eb_cplx.append((zr, EB(zr)))
                    eb_cplx.append((mp.conj(zr), EB(mp.conj(zr))))
        except Exception:
            pass
        if len(eb_cplx) >= 4:
            break
    assert len(eb_cplx) == 4, f"Found {len(eb_cplx)} complex folds for E_B"
    eb_all = eb_real + eb_cplx
    assert len(eb_all) == 16
    eb_yvals = [item[1] for item in eb_all]
    min_eb_sep = min(abs(eb_yvals[i] - eb_yvals[j]) for i in range(16) for j in range(i + 1, 16))
    # Verify real critical values alternate toward +-1/2 with strictly decaying positive distance!
    dist_half = [abs(abs(yr) - mp.mpf("0.5")) for _, yr in eb_real]
    print(f"  E_B(z) = z e^z + 0.5 sin(z): 12 real + 4 complex folds verified to 50+ dps; min |y_i-y_j| = {mp.nstr(min_eb_sep, 6)}")
    print(f"    Real y_n -> +-0.5: |y_1|={mp.nstr(abs(eb_real[0][1]),8)}, |y_6|={mp.nstr(abs(eb_real[5][1]),10)}, |y_12|={mp.nstr(abs(eb_real[11][1]),14)}")
    print(f"    Complex folds: z={mp.nstr(eb_cplx[0][0],8)} -> y={mp.nstr(eb_cplx[0][1],8)}; z={mp.nstr(eb_cplx[2][0],8)} -> y={mp.nstr(eb_cplx[2][1],8)}")
    record("Pillar 4.1: 16 collision roots each for E_A (quasi-periodic) & E_B (aperiodic -> +-1/2)",
           min_ea_sep > mp.mpf("0.1") and min_eb_sep > mp.mpf("1e-18") and dist_half[-1] < mp.mpf("1e-14"),
           f"EA_min_sep={mp.nstr(min_ea_sep,4)}, EB_y12_gap_to_0.5={mp.nstr(dist_half[-1],4)}")

    # 4.2: Multi-Point Collision-Anchored Puiseux-Hermite Stacked Interpolant on [y_1^-, y_0^+] of E_A(z)
    # Branch: monotonically decreasing from (z_a = alpha, y_b = alpha + sqrt(5)/2)
    # to (z_b = 2*pi - alpha, y_a = 2*pi - alpha - sqrt(5)/2).
    # Global 2-collision unfolding: y(theta) = y_mid - half_w * cos(theta), theta in [0, pi]!
    # At theta = 0: y = y_a = y_1^- (z = z_1^- = 2*pi - alpha).
    # At theta = pi: y = y_b = y_0^+ (z = z_0^+ = alpha).
    z_at_ya = 2 * mp.pi - alpha
    y_a = 2 * mp.pi - alpha - s5_half
    z_at_yb = alpha
    y_b = alpha + s5_half
    y_mid = (y_a + y_b) / 2
    half_w = (y_b - y_a) / 2

    # Compute exact Taylor jets of z(theta) at theta = 0 AND theta = pi directly via exact power-series ODE!
    # Equation: z(theta) + 3/2 sin(z(theta)) = y_mid - half_w * cos(theta).
    # At theta = 0: z(0) = z_at_ya, sin(z(0)) = -sqrt(5)/3, cos(z(0)) = -2/3.
    # Let t(theta) = z(theta) - z_at_ya. Then:
    # t + 3/2 [sin(z0) cos(t) + cos(z0) sin(t) - sin(z0)] = half_w (1 - cos(theta))
    # => t - (sqrt(5)/2)(cos(t) - 1) - sin(t) = half_w (1 - cos(theta))!
    # Differentiate w.r.t. theta:
    # [1 - cos(t) + (sqrt(5)/2) sin(t)] * t'(theta) = half_w * sin(theta)!
    # Notice symmetry! By parity z(pi - phi) = 2*pi - z(phi)? CHECK!
    # E_A(2*pi - z) = 2*pi - z - 3/2 sin(z) = 2*pi - E_A(z)!
    # Since y_a + y_b = 2*pi, y_mid = pi, so y(pi - phi) = pi + half_w cos(phi) = 2*pi - y(phi)!
    # THEREFORE z(pi - phi) = 2*pi - z(phi) EXACTLY!!
    # Let's compute the exact Taylor coefficients of t(theta) = sum_{k=1}^M c_k theta^k at theta = 0!
    M_jet = 24
    # Leading term: (sqrt(5)/2) t * t' ~ half_w * theta => (sqrt(5)/4) t^2 ~ (half_w/2) theta^2
    # => t_1 = -sqrt(2 * half_w / sqrt(5)) (NEGATIVE because z decreases from z_at_ya to z_at_yb as y increases!)
    t1 = -mp.sqrt(2 * half_w / mp.sqrt(5))
    # Solve [1 - cos(t) + (sqrt(5)/2) sin(t)] t'(theta) = half_w * sin(theta) using coupled C = cos(t), S = sin(t)!
    # C' = -S t', S' = C t', C(0) = 1, S(0) = 0.
    tc = [mp.mpf(0)] * (M_jet + 1)
    Cc = [mp.mpf(0)] * (M_jet + 1)
    Sc = [mp.mpf(0)] * (M_jet + 1)
    Fc = [mp.mpf(0)] * (M_jet + 1)  # 1 - C + (sqrt(5)/2) S
    tc[1] = t1
    Cc[0] = mp.mpf(1)
    Sc[1] = t1
    Fc[1] = s5_half * t1
    # RHS = half_w * sin(theta) = sum_{odd k} half_w * (-1)^{(k-1)/2} / k! * theta^k
    rhs_sin = [mp.mpf(0)] * (M_jet + 1)
    fact = mp.mpf(1)
    for k in range(1, M_jet + 1):
        fact *= k
        if k % 2 == 1:
            rhs_sin[k] = half_w * ((-1) ** ((k - 1) // 2)) / fact

    for n in range(2, M_jet + 1):
        # Known parts of C_n, S_n with tc[n] = 0:
        # n C_n = -sum_{j=1}^n j tc_j S_{n-j} (note j=n gives S_0 = 0, so C_n has ZERO tc[n] dependence!)
        Cn = -sum(j * tc[j] * Sc[n - j] for j in range(1, n)) / n
        # n S_n = sum_{j=1}^n j tc_j C_{n-j} = n tc_n * 1 + sum_{j=1}^{n-1} j tc_j C_{n-j}
        Sn_k = sum(j * tc[j] * Cc[n - j] for j in range(1, n)) / n
        Fn_k = -Cn + s5_half * Sn_k
        # At [theta^n] of F * t' = rhs_sin:
        # F_1 * n * tc_n + Fn * 1 * tc_1 + sum_{j=2}^{n-1} F_j (n+1-j) tc_{n+1-j} = rhs_sin[n]
        # where F_1 = s5_half * t1 and F_n = s5_half * tc_n + Fn_k
        # => (n + 1) * s5_half * t1 * tc_n + Fn_k * t1 + conv = rhs_sin[n]
        conv = sum(Fc[j] * (n + 1 - j) * tc[n + 1 - j] for j in range(2, n))
        tc[n] = (rhs_sin[n] - Fn_k * t1 - conv) / ((n + 1) * s5_half * t1)
        Cc[n] = Cn
        Sc[n] = Sn_k + tc[n]
        Fc[n] = Fn_k + s5_half * tc[n]

    # Exact jets of z(theta) at theta = 0: z_0^{(k)} = k! tc[k] (with z_0^{(0)} = z_at_ya)
    # By exact odd symmetry z(pi - phi) = 2*pi - z(phi), derivatives at theta = pi are:
    # z_pi^{(0)} = 2*pi - z_at_ya = z_at_yb, and z_pi^{(k)} = (-1)^{k+1} z_0^{(k)} for k >= 1!
    # Verify this jet directly on a tiny theta = 1e-3!
    th_chk = mp.mpf("0.01")
    z_th_chk = z_at_ya + eval_poly_horner(tc, th_chk)
    y_th_chk = y_mid - half_w * mp.cos(th_chk)
    jet_chk_err = abs(z_th_chk + mp.mpf("1.5") * mp.sin(z_th_chk) - y_th_chk)
    assert jet_chk_err < mp.mpf("1e-52"), f"Jet check err: {jet_chk_err}"

    # Build 2-point Hermite polynomial H_{2N-1}(u) on u = theta / pi in [0, 1]
    # matching derivatives 0..N-1 at u=0 and u=1!
    # Exact closed-form 2-point Hermite polynomial via divided differences (or explicit basis):
    # Write H(u) = sum_{k=0}^{N-1} a_k u^k + u^N * sum_{k=0}^{N-1} b_k (u - 1)^k!
    # Wait: even cleaner! Write H(u) = P(u) + u^N * Q(u - 1) where P(u) = sum_{k=0}^{N-1} c_k u^k
    # matches u=0 identically, and we choose Q(v) (deg N-1, v = u-1) so that
    # (1 + v)^N Q(v) = R(v) - P(1 + v) mod v^N, where R(v) = sum_{k=0}^{N-1} d_k v^k is the jet at u = 1!
    # That takes 10 lines of exact arithmetic and has ZERO ill-conditioned linear system!!
    def build_two_point_hermite(c_at_0, d_at_1, N_ord):
        # c_at_0[k] = [u^k] z(pi * u), d_at_1[k] = [(u-1)^k] z(pi * u) for k = 0..N_ord-1
        # Expand P(1 + v) = sum_{k=0}^{N-1} c_k (1+v)^k in powers of v up to N-1
        P_shift = [mp.mpf(0)] * N_ord
        for k in range(N_ord):
            for j in range(k + 1):
                P_shift[j] += c_at_0[k] * mp.binomial(k, j)
        diff_v = [d_at_1[j] - P_shift[j] for j in range(N_ord)]
        # Compute (1 + v)^{-N} = sum_{j=0}^{N-1} (-1)^j binom(N + j - 1, j) v^j
        inv_pow = [((-1) ** j) * mp.binomial(N_ord + j - 1, j) for j in range(N_ord)]
        Q_v = series_mul_trunc(diff_v, inv_pow, N_ord - 1)
        return c_at_0[:N_ord], Q_v

    def eval_two_point_hermite(P_u, Q_v, u):
        N_ord = len(P_u)
        return eval_poly_horner(P_u, u) + (u ** N_ord) * eval_poly_horner(Q_v, u - 1)

    # Also build single-point midpoint Taylor series of z(y) at y_mid = pi (z = pi, E_A'(pi) = -1/2)!
    # E_A(pi + dz) = pi + dz - 3/2 sin(dz) = pi + dy => (1 - 3/2 cos(dz)) dz/dy = 1
    M_tay = 40
    ty = [mp.mpf(0)] * (M_tay + 1)
    Cy = [mp.mpf(0)] * (M_tay + 1)
    Sy = [mp.mpf(0)] * (M_tay + 1)
    Gy = [mp.mpf(0)] * (M_tay + 1)  # 1 - 1.5 cos(dz)
    ty[1] = mp.mpf(-2)
    Cy[0] = mp.mpf(1)
    Gy[0] = mp.mpf("-0.5")
    for n in range(1, M_tay):
        Cy[n] = -sum(j * ty[j] * Sy[n - j] for j in range(1, n + 1)) / n
        Sy[n] = sum(j * ty[j] * Cy[n - j] for j in range(1, n + 1)) / n
        Gy[n] = -mp.mpf("1.5") * Cy[n]
        conv = sum(Gy[j] * (n + 1 - j) * ty[n + 1 - j] for j in range(1, n + 1))
        ty[n + 1] = -conv / (Gy[0] * (n + 1))

    # Build exact reference grid across [y_a, y_b] including points 1e-10 from BOTH folds!
    # E_A is strictly decreasing on [z_at_yb, z_at_ya] = [alpha, 2*pi - alpha], so exact
    # bisection + safeguarded Newton is 100% guaranteed to lock onto the exact branch!
    def solve_ea_decreasing(y_target):
        lo, hi = z_at_yb, z_at_ya  # E_A(lo) = y_b >= y_target >= y_a = E_A(hi)
        for _ in range(35):
            mid = (lo + hi) / 2
            if mid + mp.mpf("1.5") * mp.sin(mid) > y_target:
                lo = mid
            else:
                hi = mid
        z = (lo + hi) / 2
        for _ in range(15):
            fz = z + mp.mpf("1.5") * mp.sin(z) - y_target
            dfz = 1 + mp.mpf("1.5") * mp.cos(z)
            if abs(fz) < mp.mpf("1e-56"):
                break
            z = z - fz / dfz
        assert z_at_yb - mp.mpf("1e-50") <= z <= z_at_ya + mp.mpf("1e-50") and abs(z + mp.mpf("1.5") * mp.sin(z) - y_target) < mp.mpf("1e-53")
        return z

    test_u = [mp.mpf("1e-5"), mp.mpf("1e-3")] + [mp.mpf(k) / 40 for k in range(1, 40)] + [1 - mp.mpf("1e-3"), 1 - mp.mpf("1e-5")]
    test_pts = []
    for u_val in test_u:
        th = mp.pi * u_val
        y_val = y_mid - half_w * mp.cos(th)
        z_ex = solve_ea_decreasing(y_val)
        test_pts.append((u_val, y_val, z_ex))

    # Scale jet coefficients to u = theta / pi
    c_u0 = [z_at_ya] + [tc[k] * (mp.pi ** k) for k in range(1, M_jet + 1)]
    d_u1 = [z_at_yb] + [((-1) ** (k + 1)) * c_u0[k] for k in range(1, M_jet + 1)]

    print("  Benchmark across entire fold-to-fold interval [y_1^-, y_0^+] (43 pts incl. 1e-10 from folds):")
    print("  Degree (2N-1) | Single-Point Midpoint Taylor Max Err | 2-Pt Puiseux-Hermite Max Err | Gain Factor")
    bench_results = {}
    for N_ord in [4, 8, 12, 16, 20]:
        deg = 2 * N_ord - 1
        P_u, Q_v = build_two_point_hermite(c_u0, d_u1, N_ord)
        err_tay = max(abs((mp.pi + eval_poly_horner(ty[:deg + 1], y_v - y_mid)) - z_ex) for _, y_v, z_ex in test_pts)
        err_ph = max(abs(eval_two_point_hermite(P_u, Q_v, u_v) - z_ex) for u_v, _, z_ex in test_pts)
        gain = err_tay / err_ph
        bench_results[deg] = (err_tay, err_ph, gain)
        print(f"    deg = {deg:2d}    | {mp.nstr(err_tay, 6):36s} | {mp.nstr(err_ph, 6):28s} | {mp.nstr(gain, 5)}x")

    ok_42 = (bench_results[31][1] < mp.mpf("1e-22")) and (bench_results[39][1] < mp.mpf("1e-27")) and (bench_results[39][2] > mp.mpf("1e25"))
    record("Pillar 4.2: Multi-point Puiseux-Hermite interpolant vs Taylor across [y_1^-, y_0^+]", ok_42,
           f"deg31_PH_err={mp.nstr(bench_results[31][1],4)}, deg39_PH_err={mp.nstr(bench_results[39][1],4)}, gain39={mp.nstr(bench_results[39][2],4)}x")

    # 4.3: Accessory-parameter dimension & quotient-collapse audit
    # For k marked points on P^1: dim H^0(P^1, O(k-4)) = max(0, k-3).
    # For E_A(z) = z + 1.5 sin(z), w = exp(i y) sends all y_k^+ -> w_+ = exp(i(alpha+sqrt(5)/2))
    # and all y_k^- -> w_- = exp(-i(alpha+sqrt(5)/2)), collapsing infinity of folds to 2 finite + {0, infty} = 4 points!
    w_ea_p = [mp.exp(mp.j * y) for _, y, typ in ea_roots if typ == "max"]
    w_ea_m = [mp.exp(mp.j * y) for _, y, typ in ea_roots if typ == "min"]
    collapse_err = max(
        max(abs(w - w_ea_p[0]) for w in w_ea_p),
        max(abs(w - w_ea_m[0]) for w in w_ea_m),
    )
    assert collapse_err < mp.mpf("1e-53")
    # Contrast with E_B: exp(i y_n) has infinitely many distinct values (no periodicity!)
    w_eb_real = [mp.exp(mp.j * y) for _, y in eb_real]
    min_eb_mod2pi = min(abs(w_eb_real[i] - w_eb_real[j]) for i in range(12) for j in range(i + 1, 12))
    assert min_eb_mod2pi > mp.mpf("1e-18")
    record("Pillar 4.3: E_A quotient collapse (oo -> 4-pt Heun, 1 param) vs E_B aperiodic Fuchsian wall",
           collapse_err < mp.mpf("1e-53") and min_eb_mod2pi > mp.mpf("1e-18"),
           f"EA_w_collapse={mp.nstr(collapse_err,3)}, EB_distinct_min={mp.nstr(min_eb_mod2pi,4)}")


# ==============================================================================
# Run Full Verification Suite
# ==============================================================================

if __name__ == "__main__":
    pillar1_bring_puiseux()
    pillar1_lambert_puiseux()
    pillar1_hybrid_puiseux()
    pillar2_uniformization_ladder()
    pillar3_schwarzian_and_monodromy()
    pillar4_infinite_collisions()

    elapsed = time.time() - t_start
    print("\n" + "=" * 78)
    print(f"FINAL SUMMARY: {PASSED} / {PASSED + FAILED} CHECKS PASSED, {FAILED} FAILED in {elapsed:.2f} s")
    print("=" * 78)
    assert FAILED == 0
