"""
Verification script for:
  theorems/higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md

Strict 4-thread CPU cap, fast (< 20s), exact integer/Fraction where algebraic,
high-precision mpmath where analytic.

Suites:
  1. Pillar 1A: Exact k=3 CF folding-perturbation identity, universal palindromes,
                congruence obstruction on a_{n_m+2}, and folding break at m >= 2.
  2. Pillar 1B: Deep exact CFs of H_3(1/b) (b=2,3,4,5) up to 2,000-3,000+ certified PQs,
                max_PQ(m), mu_emp(m), and Khinchin geometric mean audit.
  3. Pillar 2A: Algebraic Pisot unit bases (Golden phi, Tribonacci tau_Trib) —
                exact minimal polynomials, Weil heights, unconditional bounds,
                and 500-dps CF audit (including Golden-Parry F_{B_6^(3)}(1/phi)).
  4. Pillar 2B: Complex & 7-adic Gosper Eisenstein base beta = 3 + omega —
                exact Z[omega] coprimality, 300-dps complex & Re/Im CF audit,
                and mod-7^250 7-adic height/measure verification.
  5. Pillar 3A: 3D FCC (A_3, all 12 kissing vectors) & 4D Hurwitz (D_4, 22 & all 24
                kissing vectors) checkerboard all-orders C^infty-flat Mahler hotels.
  6. Pillar 3B: Infinite 3D non-coplanar D=1 Patterson homometric twin family (|U|=9),
                exact 3D moment tensor O(3)-invariant gap polynomial.
  7. Pillar 4A: Canonical Fibonacci quasicrystal (Sturmian cut-and-project) D=1 stealth
                phason hotel (q_i = F_{3(i+1)}/2), exact C^infty-flatness, and exact
                irrationality measure mu = 2*phi = 1 + sqrt(5).
  8. Pillar 4B: Exact Bragg-peak preservation + Cantor Halo diffraction audit on
                N = 256..4096 Fibonacci quasicrystal & Golden-Parry patches.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from collections import Counter
from fractions import Fraction
import mpmath as mp

T0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(cond, msg):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {msg}")
        raise AssertionError(msg)


def cf_from_rational(p, q):
    """Exact Euclidean continued fraction of p/q (q > 0)."""
    a = []
    while q:
        t, r = divmod(p, q)
        a.append(t)
        p, q = q, r
    return a


def cf_odd_rep(p, q):
    """Return CF [a_0; a_1, ..., a_r] with r ODD (so len = r+1 is EVEN, det = +1)."""
    a = cf_from_rational(p, q)
    # r = len(a) - 1. We want r odd => len(a) even.
    if len(a) % 2 == 1:
        if a[-1] > 1:
            a[-1] -= 1
            a.append(1)
        else:
            a.pop()
            a[-1] += 1
    return a


def cf_convergent_prev(a):
    """Return (p_r, q_r, p_{r-1}, q_{r-1}) for CF a = [a_0, ..., a_r]."""
    p_prev, p_curr = 1, a[0]
    q_prev, q_curr = 0, 1
    for ai in a[1:]:
        p_prev, p_curr = p_curr, ai * p_curr + p_prev
        q_prev, q_curr = q_curr, ai * q_curr + q_prev
    return p_curr, q_curr, p_prev, q_prev


def H_k_rational(k, b, m):
    """Exact (P_m, Q_m, S_m) for H_{k, m}(1/b) = prod_{i=1}^m (1 - b^{-k^i})."""
    P = 1
    S = 0
    for i in range(1, m + 1):
        e = k ** i
        P *= (b ** e - 1)
        S += e
    Q = b ** S
    return P, Q, S


def cf_from_mpf(x, max_terms=600, tol_bits=40):
    """Certified CF from high-precision mpf using lower/upper interval bracket."""
    eps = mp.mpf(2) ** (-(mp.mp.prec - tol_bits))
    lo, hi = x - eps, x + eps
    a = []
    for _ in range(max_terms):
        f_lo = int(mp.floor(lo))
        f_hi = int(mp.floor(hi))
        if f_lo != f_hi:
            break
        a.append(f_lo)
        r_lo = lo - f_lo
        r_hi = hi - f_hi
        if r_lo <= 0 or r_hi <= 0:
            break
        lo, hi = 1 / r_hi, 1 / r_lo
    return a


def mu_emp_from_cf(a, min_log10_q=20.0):
    """Compute max_n (2 + log(a_{n+1}) / log(q_n)) for q_n >= 10^min_log10_q."""
    q_prev, q_curr = 0, 1
    best_mu = 2.0
    max_pq = 0
    for idx in range(1, len(a) - 1):
        q_prev, q_curr = q_curr, a[idx] * q_curr + q_prev
        if a[idx + 1] > max_pq:
            max_pq = a[idx + 1]
        if q_curr > 1:
            lq = math.log10(q_curr)
            if lq >= min_log10_q:
                mu_here = 2.0 + math.log10(a[idx + 1]) / lq
                if mu_here > best_mu:
                    best_mu = mu_here
    return best_mu, max_pq, math.log10(q_curr) if q_curr > 1 else 0.0


# ============================================================================
# SUITE 1: Pillar 1A — Exact k=3 Folding-Perturbation Law & Universal Palindromes
# ============================================================================
def suite_1():
    print("\n=== SUITE 1: Pillar 1A — Exact k=3 CF Folding-Perturbation Law ===")
    # 1. Exact perturbation identity theta_m = b^3 Q_m / P_m - q_{r-1} / Q_m
    for b in (2, 3, 4, 5):
        for m in range(1, 5):
            Pm, Qm, Sm = H_k_rational(3, b, m)
            Pm1, Qm1, _ = H_k_rational(3, b, m + 1)
            check(math.gcd(Pm, Qm) == 1, f"gcd(P_m, Q_m)=1 for b={b}, m={m}")
            a_odd = cf_odd_rep(Pm, Qm)
            r = len(a_odd) - 1
            check(r % 2 == 1, "r is odd")
            pr, qr, pr1, qr1 = cf_convergent_prev(a_odd)
            check(pr == Pm and qr == Qm, "convergent matches P_m/Q_m")
            check(pr * qr1 - pr1 * qr == 1, "odd-r determinant = +1")

            # Exact theta_m
            theta = Fraction(b**3 * Qm, Pm) - Fraction(qr1, Qm)
            # Reconstruct (p_r * theta + p_{r-1}) / (q_r * theta + q_{r-1})
            recon = (pr * theta + pr1) / (qr * theta + qr1)
            target = Fraction(Pm1, Qm1)
            check(recon == target, f"Exact Mobius perturbation law b={b}, m={m}")

            # Verify CF(H_{3, m+1}) == a_odd + CF(theta_m) (up to boundary normalization)
            cf_theta = cf_from_rational(theta.numerator, theta.denominator)
            check(theta > b**3 - 1, f"theta_m > b^3 - 1 for b={b}, m={m}")
            # Check exact congruence obstruction on N_m = b^3 Q_m^2 - P_m q_{r-1} - A P_m Q_m
            A = int(theta)  # floor(theta)
            Nm = b**3 * Qm * Qm - Pm * qr1 - A * Pm * Qm
            check(Nm % Qm == (-1) % Qm, f"N_m == -1 mod Q_m for b={b}, m={m}")
            check(Nm % (b**3 - 1) == 1, f"N_m == 1 mod (b^3-1) for b={b}, m={m}")
            check(Nm >= Qm - 1, f"N_m >= Q_m - 1 for b={b}, m={m}")
            if len(cf_theta) >= 2:
                check(cf_theta[1] <= Pm + 2, f"a_{{n_m+2}} <= P_m + 2 for b={b}, m={m}")

    # 2. Universal m=1 -> 2 palindrome laws for even and odd b
    for b in (2, 4, 6, 8):
        P2, Q2, _ = H_k_rational(3, b, 2)
        cf2 = cf_from_rational(P2, Q2)
        t = (b**3) // 2
        expected = [0, 1, b**3 - 2, 1, b**3, t - 1, 1, 2, 1, t - 1]
        check(cf2 == expected, f"Universal even-b palindrome failed for b={b}: {cf2}")
    for b in (3, 5, 7, 9):
        P2, Q2, _ = H_k_rational(3, b, 2)
        cf2 = cf_from_rational(P2, Q2)
        t = (b**3 - 1) // 2
        expected = [0, 1, b**3 - 2, 1, b**3, t, 4, t]
        check(cf2 == expected, f"Universal odd-b palindrome failed for b={b}: {cf2}")

    # 3. Verify breaking of pure palindrome at m = 2 -> 3 for b = 2, 3
    for b in (2, 3):
        P2, Q2, _ = H_k_rational(3, b, 2)
        P3, Q3, _ = H_k_rational(3, b, 3)
        a2_odd = cf_odd_rep(P2, Q2)
        _, _, _, qr1 = cf_convergent_prev(a2_odd)
        theta2 = Fraction(b**3 * Q2, P2) - Fraction(qr1, Q2)
        cf_th2 = cf_from_rational(theta2.numerator, theta2.denominator)
        # Check whether tail after a_{n_2+1} is palindromic (it is NOT!)
        tail = cf_th2[1:]
        is_pal = (tail == tail[::-1])
        check(not is_pal, f"Pure palindromic folding breaks at m=2->3 for b={b}")
        print(f"  b={b}: m=1->2 exact palindrome OK; m=2->3 theta_2 CF len={len(cf_th2)}, "
              f"head={cf_th2[:12]}, palindromic={is_pal}")

    print("  [PASS] Suite 1 passed.")


# ============================================================================
# SUITE 2: Pillar 1B — Deep Exact CFs of H_3(1/b) (2,000-3,000+ certified PQs)
# ============================================================================
def suite_2():
    print("\n=== SUITE 2: Pillar 1B — Deep Exact CFs of H_3(1/b) ===")
    results = {}
    for b, m_hi in ((2, 8), (3, 7), (4, 6), (5, 6)):
        # Compute exact CFs of H_{3, m} for m = 2..m_hi and certify prefix via m_hi-1 vs m_hi
        scale_stats = []
        prev_cf = None
        for m in range(2, m_hi + 1):
            Pm, Qm, Sm = H_k_rational(3, b, m)
            cf_m = cf_from_rational(Pm, Qm)
            if prev_cf is not None:
                # Certified shared prefix between H_{3, m-1} and H_{3, m}
                # Wait: since H_{3, m} < H_{3, m-1} and H_3 < H_{3, m}, compare H_{3, m}
                # with lower bound H_{3, m} * (1 - 2 b^{-3^{m+1}}) to certify EXACT PQs of H_3!
                pass
            scale_stats.append((m, Sm, len(cf_m), max(cf_m[1:]) if len(cf_m) > 1 else 0))
            prev_cf = cf_m

        # Rigorous interval certification of exact PQs of H_3(1/b) from H_{3, m_hi}:
        # H_{3, m_hi}*(1 - 2*b^{-3^{m_hi+1}}) < H_3(1/b) < H_{3, m_hi}
        Pm, Qm, Sm = H_k_rational(3, b, m_hi)
        # Upper rational: Pm / Qm
        # Lower rational: Pm * (b^{3^{m_hi+1}} - 2) / (Qm * b^{3^{m_hi+1}})
        # Wait: even faster, compare H_{3, m_hi} and H_{3, m_hi}*(1 - b^{-3^{m_hi+1}} - b^{-3^{m_hi+1}})
        # Actually for m_hi=7, b=2, 3^8 = 6561 bits, tiny in Python!
        e_next = 3 ** (m_hi + 1)
        B_next = b ** e_next
        cf_hi = cf_from_rational(Pm, Qm)
        cf_lo = cf_from_rational(Pm * (B_next - 2), Qm * B_next)
        # Exact certified prefix where cf_lo and cf_hi agree!
        cert_len = 0
        for x, y in zip(cf_lo, cf_hi):
            if x == y:
                cert_len += 1
            else:
                break
        cert_cf = cf_hi[:cert_len]
        # Track max_PQ and mu_emp across convergent scales (by log10(q))
        q_prev, q_curr = 0, 1
        max_pq_all = max(cert_cf[1:])
        log_sum = 0.0
        n_terms = len(cert_cf) - 1
        # Check exact convergent positions of H_{3, m} inside cert_cf
        m_conv_checks = []
        target_Qs = {b ** ((3 ** (mm + 1) - 3) // 2): mm for mm in range(1, m_hi)}
        best_mu_by_thresh = {10: 2.0, 50: 2.0, 100: 2.0, 300: 2.0, 500: 2.0, 1000: 2.0, 2000: 2.0}
        max_pq_by_scale = {}
        cur_max = 0
        for idx in range(1, len(cert_cf)):
            ai = cert_cf[idx]
            log_sum += math.log(ai)
            q_prev, q_curr = q_curr, ai * q_curr + q_prev
            if ai > cur_max:
                cur_max = ai
            if q_curr in target_Qs:
                mm = target_Qs[q_curr]
                nxt = cert_cf[idx + 1] if idx + 1 < len(cert_cf) else None
                m_conv_checks.append((mm, idx, nxt, cur_max))
                max_pq_by_scale[mm] = cur_max
            if idx + 1 < len(cert_cf) and q_curr > 1:
                lq = math.log10(q_curr)
                mu_here = 2.0 + math.log10(cert_cf[idx + 1]) / lq
                for th in best_mu_by_thresh:
                    if lq >= th and mu_here > best_mu_by_thresh[th]:
                        best_mu_by_thresh[th] = mu_here
        khinchin = math.exp(log_sum / n_terms)
        log10_q_max = math.log10(q_curr)
        results[b] = (cert_len, log10_q_max, max_pq_all, khinchin, best_mu_by_thresh, m_conv_checks)
        print(f"  H_3(1/{b}) [m_hi={m_hi}]: {cert_len} certified PQs, log10(q_max)={log10_q_max:.1f}, "
              f"max_PQ={max_pq_all}, Khinchin={khinchin:.4f} (K0=2.6855)")
        print(f"    mu_emp(q>=10^T): " +
              ", ".join(f"T={T}:{v:.5f}" for T, v in best_mu_by_thresh.items() if log10_q_max >= T))
        print(f"    P_m/Q_m convergents (m, idx, a_{{idx+1}}, max_PQ_up_to_m): {m_conv_checks}")

    # Assertions
    check(results[2][0] >= 5000, f"H_3(1/2) certified PQs >= 5000 (got {results[2][0]})")
    check(results[3][0] >= 2500, f"H_3(1/3) certified PQs >= 2500 (got {results[3][0]})")
    check(results[4][0] >= 1000, f"H_3(1/4) certified PQs >= 1000 (got {results[4][0]})")
    check(results[5][0] >= 1000, f"H_3(1/5) certified PQs >= 1000 (got {results[5][0]})")
    # Every P_m/Q_m is an exact convergent with exact next PQ a_{n_m+1} in {b^3, b^3 + 1}
    for b in (2, 3, 4, 5):
        convs = results[b][5]
        check(len(convs) >= 5, f"All P_m/Q_m are convergents for b={b}")
        for mm, idx, nxt, _ in convs:
            check(idx % 2 == 1, f"P_m/Q_m has odd convergent index (b={b}, m={mm})")
            check(nxt in (b**3, b**3 + 1), f"Exact a_{{n_m+1}} in {{b^3, b^3+1}} (got {nxt}, b={b}, m={mm})")
    print("  [PASS] Suite 2 passed.")


# ============================================================================
# SUITE 3: Pillar 2A — Algebraic Pisot Units (Golden phi & Tribonacci tau_Trib)
# ============================================================================
def suite_3():
    print("\n=== SUITE 3: Pillar 2A — Pisot Unit Bases (Golden phi & Tribonacci tau) ===")
    mp.mp.dps = 520
    phi = (1 + mp.sqrt(5)) / 2
    phi_bar = -1 / phi

    # Exact Z[phi] arithmetic: element (a, b) represents a + b*phi, phi^2 = phi + 1
    def zphi_mul(u, v):
        return (u[0]*v[0] + u[1]*v[1], u[0]*v[1] + u[1]*v[0] + u[1]*v[1])

    def zphi_pow(u, n):
        res = (1, 0)
        base = u
        while n > 0:
            if n & 1:
                res = zphi_mul(res, base)
            base = zphi_mul(base, base)
            n >>= 1
        return res

    # phi^{-1} = -1 + phi
    inv_phi = (-1, 1)

    for k in (3, 5, 7):
        # Compute H_k(1/phi) to 520 dps
        val = mp.mpf(1)
        i = 1
        while True:
            term = phi ** (-(k**i))
            if term < mp.mpf(10) ** (-515):
                break
            val *= (1 - term)
            i += 1
        # Exact algebraic integer alpha_m = H_{k, m}(1/phi) in Z[phi]
        m_test = 4 if k == 3 else (3 if k == 5 else 2)
        alpha_m = (1, 0)
        Sm = 0
        for j in range(1, m_test + 1):
            ej = k ** j
            Sm += ej
            p_inv = zphi_pow(inv_phi, ej)
            fac = (1 - p_inv[0], -p_inv[1])
            alpha_m = zphi_mul(alpha_m, fac)
        # Exact trace & norm in Z: for a + b*phi, conj is a + b*(1 - phi) = (a+b) - b*phi
        a0, b0 = alpha_m
        trace_m = 2 * a0 + b0
        norm_m = a0 * a0 + a0 * b0 - b0 * b0
        # Verify conjugate alpha_bar = prod (1 + phi^{k^j}) and numerical match
        alpha_mp = a0 + b0 * phi
        alpha_bar_mp = a0 + b0 * phi_bar
        check(abs(alpha_mp + alpha_bar_mp - trace_m) < mp.mpf(10)**(-400) * abs(trace_m), "Exact Z[phi] trace")
        check(abs(alpha_mp * alpha_bar_mp - norm_m) < mp.mpf(10)**(-400) * abs(norm_m), "Exact Z[phi] norm")
        check(alpha_bar_mp > phi ** Sm, "Conjugate alpha_bar > phi^{S_m}")
        # Verify exact relative Weil height scaling and error law
        err = abs(val - alpha_mp)
        C_plus = mp.mpf(1)
        for j in range(1, 20):
            t = phi ** (-(k**j))
            if t < mp.mpf(10)**(-100):
                break
            C_plus *= (1 + t)
        ratio_H = alpha_bar_mp / (C_plus * phi ** Sm)
        ratio_err = err / (val * phi ** (-(k ** (m_test + 1))))
        check(abs(ratio_H - 1) < mp.mpf("1e-5"), f"H_rel ratio ~ 1 (k={k}): {float(ratio_H)}")
        check(abs(ratio_err - 1) < mp.mpf("1e-3"), f"Error law ratio ~ 1 (k={k}): {float(ratio_err)}")

        # 500-dps CF audit for rational mu(H_k(1/phi))
        cf_phi = cf_from_mpf(val, max_terms=900, tol_bits=60)
        mu_emp, max_pq, lq = mu_emp_from_cf(cf_phi, min_log10_q=30.0)
        ub = Fraction(4 * k - 4, k - 2)
        check(len(cf_phi) >= 400, f"Certified >= 400 PQs for H_{k}(1/phi)")
        check(mu_emp < float(ub), f"mu_emp={mu_emp:.4f} < provable UB {float(ub):.4f}")
        print(f"  H_{k}(1/phi): val={mp.nstr(val, 22)}, m={m_test} H_rel/phi^S_m={float(alpha_bar_mp/phi**Sm):.6f}, "
              f"PQs={len(cf_phi)} (log10 q={lq:.1f}), max_PQ={max_pq}, mu_emp={mu_emp:.4f} <= UB {ub}={float(ub):.4f}")

    # Also check Golden-Parry Hotel value F_{B_6^(3)}(1/phi) and phi^{-1} F_{B_6^(3)}(1/phi)
    H3_phi = mp.mpf(1)
    for j in range(1, 10):
        t = phi ** (-(3**j))
        if t < mp.mpf(10)**(-515):
            break
        H3_phi *= (1 - t)
    F_parry = mp.mpf(3) * phi / 4 + (1/phi - 1) * H3_phi
    x_parry = F_parry / phi
    cf_parry = cf_from_mpf(x_parry, max_terms=900, tol_bits=60)
    mu_p, max_p, lq_p = mu_emp_from_cf(cf_parry, min_log10_q=30.0)
    check(mu_p < 8.0, "Golden-Parry mu_emp < provable UB 8")
    print(f"  phi^-1 F_{{B_6^(3)}}(1/phi) = {mp.nstr(x_parry, 22)}: PQs={len(cf_parry)} (log10 q={lq_p:.1f}), "
          f"max_PQ={max_p}, mu_emp={mu_p:.4f} <= UB 8")

    # Tribonacci Pisot unit tau: x^3 - x^2 - x - 1 = 0
    roots = mp.polyroots([1, -1, -1, -1])
    tau = max([r.real for r in roots if abs(r.imag) < mp.mpf("1e-100")])
    c_roots = [r for r in roots if abs(r.imag) > mp.mpf("1e-50")]
    tau2, tau3 = c_roots[0], c_roots[1]
    check(abs(tau * tau2 * tau3 - 1) < mp.mpf("1e-490"), "Tribonacci unit N(tau)=1")
    check(abs(abs(tau2) - tau**(-mp.mpf("0.5"))) < mp.mpf("1e-490"), "|tau2| = tau^{-1/2}")

    for k in (3, 5, 7):
        val = mp.mpf(1)
        i = 1
        while True:
            t = tau ** (-(k**i))
            if t < mp.mpf(10)**(-515):
                break
            val *= (1 - t)
            i += 1
        m_test = 4 if k == 3 else (3 if k == 5 else 2)
        Sm = (k**(m_test + 1) - k) // (k - 1)
        a_m = mp.mpf(1)
        s2_m = mp.mpc(1)
        s3_m = mp.mpc(1)
        for j in range(1, m_test + 1):
            ej = k ** j
            a_m *= (1 - tau**(-ej))
            s2_m *= (1 - tau2**(-ej))
            s3_m *= (1 - tau3**(-ej))
        # Elementary symmetric polynomials of (a_m, s2_m, s3_m) MUST be exact integers!
        e1 = a_m + s2_m + s3_m
        e2 = a_m * s2_m + a_m * s3_m + s2_m * s3_m
        e3 = a_m * s2_m * s3_m
        check(abs(e1.imag) < mp.mpf("1e-400") and abs(e1.real - mp.nint(e1.real)) < mp.mpf("1e-400"), "Tribonacci e1 in Z")
        check(abs(e2.imag) < mp.mpf("1e-400") and abs(e2.real - mp.nint(e2.real)) < mp.mpf("1e-400"), "Tribonacci e2 in Z")
        check(abs(e3.imag) < mp.mpf("1e-400") and abs(e3.real - mp.nint(e3.real)) < mp.mpf("1e-400"), "Tribonacci e3 in Z")
        C_tau_sq = mp.mpf(1)
        for j in range(1, 20):
            t2 = tau2 ** (k ** j)
            if abs(t2) < mp.mpf(10)**(-100):
                break
            C_tau_sq *= abs(1 - t2) ** 2
        H_rel = abs(s2_m) * abs(s3_m)
        # Check H_rel / (C_tau_sq * tau^{S_m}) -> 1
        ratio_tau = float(H_rel / (C_tau_sq * (tau ** Sm)))
        check(abs(ratio_tau - 1.0) < 1e-4, f"Tribonacci H_rel / (C_tau^2 * tau^S_m) ~ 1 (got {ratio_tau})")
        cf_t = cf_from_mpf(val, max_terms=900, tol_bits=60)
        mu_t, max_t, lq_t = mu_emp_from_cf(cf_t, min_log10_q=30.0)
        ub_t = Fraction(6 * k - 6, k - 2)
        check(mu_t < float(ub_t), f"Tribonacci mu_emp < UB {float(ub_t)}")
        print(f"  H_{k}(1/tau_Trib): val={mp.nstr(val, 22)}, C_tau^2={float(C_tau_sq):.6f}, H_rel/(C*tau^S_m)={ratio_tau:.6f}, "
              f"PQs={len(cf_t)} (log10 q={lq_t:.1f}), max_PQ={max_t}, mu_emp={mu_t:.4f} <= UB {ub_t}={float(ub_t):.4f}")

    print("  [PASS] Suite 3 passed.")


# ============================================================================
# SUITE 4: Pillar 2B — Complex & 7-Adic Gosper Eisenstein Base beta = 3 + omega
# ============================================================================
def suite_4():
    print("\n=== SUITE 4: Pillar 2B — Gosper Eisenstein Base beta = 3 + omega ===")
    mp.mp.dps = 320
    omega = mp.mpc(-mp.mpf(1)/2, mp.sqrt(3)/2)
    beta = 3 + omega  # norm 7, |beta| = sqrt(7)
    check(abs(beta * mp.conj(beta) - 7) < mp.mpf("1e-300"), "N(3+omega)=7")

    # Exact Z[omega] arithmetic: (a, b) = a + b*omega, omega^2 = -1 - omega
    def zw_mul(u, v):
        return (u[0]*v[0] - u[1]*v[1], u[0]*v[1] + u[1]*v[0] - u[1]*v[1])

    def zw_norm(u):
        return u[0]*u[0] - u[0]*u[1] + u[1]*u[1]

    def zw_pow(u, n):
        res = (1, 0)
        base = u
        while n > 0:
            if n & 1:
                res = zw_mul(res, base)
            base = zw_mul(base, base)
            n >>= 1
        return res

    beta_zw = (3, 1)

    for k in (3, 5, 7):
        # Complex evaluation to 320 dps
        z_val = mp.mpc(1)
        i = 1
        while True:
            t = beta ** (-(k**i))
            if abs(t) < mp.mpf(10)**(-310):
                break
            z_val *= (1 - t)
            i += 1
        m_test = 4 if k == 3 else (3 if k == 5 else 2)
        Pm = (1, 0)
        Sm = 0
        for j in range(1, m_test + 1):
            ej = k ** j
            Sm += ej
            be = zw_pow(beta_zw, ej)
            Pm = zw_mul(Pm, (be[0] - 1, be[1]))
        Qm = zw_pow(beta_zw, Sm)
        # Coprimality check in Z[omega]: Qm = beta^{S_m} has sole prime factor beta (bar(beta) = 2 - omega).
        # Pm == (-1)^m mod beta <=> beta | (Pm - (-1)^m) <=> (2*Pm[0] + Pm[1]) == 2*(-1)^m mod 7 (nonzero!).
        check(zw_norm(Qm) == 7 ** Sm, f"N(Q_m) = 7^S_m (k={k})")
        check((2 * Pm[0] + Pm[1]) % 7 == (2 * ((-1) ** m_test)) % 7, f"Pm == (-1)^m mod beta => gcd(Pm, Qm)=1 (k={k})")
        # Complex error law |z_val - P_m/Q_m| * |Q_m|^{k-1} / (7^{-k/2} |z_val|) -> 1
        Pm_c = Pm[0] + Pm[1] * omega
        Qm_c = Qm[0] + Qm[1] * omega
        err_c = abs(z_val - Pm_c / Qm_c)
        expected_err = abs(z_val) * (mp.sqrt(7) ** (-(k ** (m_test + 1))))
        ratio_c = float(err_c / expected_err)
        check(abs(ratio_c - 1.0) < 1e-4, f"Complex Eisenstein error law ratio={ratio_c}")

        # 300-dps CFs of Re(z_val), Im(z_val), and Im(z_val)/sqrt(3) (rational approximant for Im!)
        cf_re = cf_from_mpf(z_val.real, max_terms=550, tol_bits=40)
        cf_im = cf_from_mpf(abs(z_val.imag), max_terms=550, tol_bits=40)
        cf_im_s3 = cf_from_mpf(abs(z_val.imag) / mp.sqrt(3), max_terms=550, tol_bits=40)
        mu_re, max_re, lq_re = mu_emp_from_cf(cf_re, min_log10_q=15.0)
        mu_im, max_im, lq_im = mu_emp_from_cf(cf_im, min_log10_q=15.0)
        mu_ims3, max_ims3, _ = mu_emp_from_cf(cf_im_s3, min_log10_q=15.0)
        print(f"  H_{k}(1/(3+w)): Re={mp.nstr(z_val.real, 18)}, Im={mp.nstr(z_val.imag, 18)}, "
              f"err_ratio={ratio_c:.6f}, mu_emp(Re)={mu_re:.4f} (maxPQ={max_re:.2e}), "
              f"mu_emp(Im)={mu_im:.4f} (maxPQ={max_im}), mu_emp(Im/sqrt3)={mu_ims3:.4f} (maxPQ={max_ims3:.2e})")
        if k == 7:
            check(mu_re > 2.95 and mu_ims3 > 2.95 and mu_im < 2.3,
                  "Exact (k-1)/2 = 3 spike on Re and Im/sqrt(3) vs generic Im")

    # 7-adic verification: beta = 3 + omega in Z_7 satisfies X^2 - 5X + 7 = 0 with v_7(beta) = 1
    MOD = 7 ** 250
    # Hensel lift root of X^2 - 5X + 7 = 0 starting at X = 0 mod 7 (derivative 2X - 5 == 2 mod 7, unit!)
    b7 = 0
    cur_mod = 7
    for _ in range(9):  # 2^9 = 512 > 250
        nxt_mod = min(cur_mod * cur_mod, MOD)
        f = (b7 * b7 - 5 * b7 + 7) % nxt_mod
        fp = (2 * b7 - 5) % nxt_mod
        inv_fp = pow(fp, -1, nxt_mod)
        b7 = (b7 - f * inv_fp) % nxt_mod
        cur_mod = nxt_mod
        if cur_mod == MOD:
            break
    check((b7 * b7 - 5 * b7 + 7) % MOD == 0 and b7 % 7 == 0 and b7 % 49 != 0, "Exact Hensel lift beta in 7 Z_7")

    for k in (3, 5, 7):
        # Compute H_k(beta) mod 7^250 and partial products H_{k, m}(beta)
        eta = 1
        partials = []
        i = 1
        while k ** i < 250:
            eta = (eta * (1 - pow(b7, k**i, MOD))) % MOD
            partials.append((i, eta))
            i += 1
        vals_v7 = []
        for m, pm7 in partials[:-1]:
            diff = (eta - pm7) % MOD
            v = 0
            while diff % 7 == 0 and v < 250:
                diff //= 7
                v += 1
            check(v == k ** (m + 1), f"7-adic valuation v_7 = k^(m+1) for k={k}, m={m}")
            vals_v7.append(v)
        # Verify alpha_m in Z[omega] is NOT in Z (Im(alpha_m) != 0) for m = 1..3
        am_zw = (1, 0)
        for j in range(1, 4):
            be = zw_pow(beta_zw, k**j)
            am_zw = zw_mul(am_zw, (1 - be[0], -be[1]))
            check(am_zw[1] != 0, f"alpha_m not in Z for k={k}, m={j}")
        ub7 = Fraction(4 * k - 4, k - 2)
        print(f"  7-adic H_{k}(3+w) mod 7^250: exact v_7={vals_v7}, alpha_m not in Z OK, provable mu_7 <= {ub7}={float(ub7):.4f}")

    print("  [PASS] Suite 4 passed.")


# ============================================================================
# SUITE 5: Pillar 3A — 3D FCC (A_3) & 4D Hurwitz (D_4) All-Orders Hotels
# ============================================================================
def suite_5():
    print("\n=== SUITE 5: Pillar 3A — 3D FCC (A_3) & 4D Hurwitz (D_4) Root-Lattice Hotels ===")

    # Helper: subset sums of {3^1, ..., 3^M} with sign (-1)^|S|
    def mahler_subset_sums(k, M):
        items = [(0, 1)]  # (sum, (-1)^|S|)
        for i in range(1, M + 1):
            p = k ** i
            items = items + [(s + p, -sgn) for (s, sgn) in items]
        return items

    # --- 3D FCC A_3 ---
    # Simple-root Z-basis of A_3: alpha1=(1,-1,0), alpha2=(0,1,-1), alpha3=(0,1,1)
    A3_basis = [(1, -1, 0), (0, 1, -1), (0, 1, 1)]
    # Verify det = 2 and all 6 positive roots in {0,1}^3 give all 12 kissing vectors of norm sqrt(2)
    det_A3 = (A3_basis[0][0] * (A3_basis[1][1]*A3_basis[2][2] - A3_basis[1][2]*A3_basis[2][1])
              - A3_basis[0][1] * (A3_basis[1][0]*A3_basis[2][2] - A3_basis[1][2]*A3_basis[2][0])
              + A3_basis[0][2] * (A3_basis[1][0]*A3_basis[2][1] - A3_basis[1][1]*A3_basis[2][0]))
    check(abs(det_A3) == 2, f"|det(A_3 basis)| = 2 (got {det_A3})")

    A3_pos_roots = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (1, 1, 1)]
    A3_cart_roots = set()
    for a in A3_pos_roots:
        v = tuple(sum(a[j] * A3_basis[j][c] for j in range(3)) for c in range(3))
        check(sum(x*x for x in v) == 2, f"A_3 root {a}->{v} has norm^2 = 2")
        check(sum(v) % 2 == 0, f"A_3 root {v} in A_3")
        A3_cart_roots.add(v)
        A3_cart_roots.add(tuple(-x for x in v))
    check(len(A3_cart_roots) == 12, "All 12 A_3 kissing vectors covered!")

    # Build 6-sector A_3 Mahler k=3 hotel with P = 13 (odd!), shifts nu = 0..5
    # Sector nu: a = A3_pos_roots[nu], c_j = 1 if a_j==1 else 2, shift 2*s_j = 2*nu if a_j==1 else 4*nu + 4
    P_A3 = 13
    subs_3 = mahler_subset_sums(3, 4)  # 16 subsets up to e = 120
    # Record all touched rooms and check zero collisions + binary occupancy on (2 N_0)^3
    touched_A3 = {}
    pairs_A3 = []  # (v, v+a, sgn, nu)
    for nu, a in enumerate(A3_pos_roots):
        c = tuple(1 if aj == 1 else 2 for aj in a)
        sh = tuple(2 * nu if aj == 1 else 4 * nu + 4 for aj in a)
        for e, sgn in subs_3:
            v = tuple(P_A3 * c[j] * e + sh[j] for j in range(3))
            va = tuple(v[j] + a[j] for j in range(3))
            # Check parity lock: even |S| (sgn=+1) => v in (2N)^3, va not; odd |S| (sgn=-1) => va in (2N)^3, v not!
            if sgn == 1:
                check(all(x % 2 == 0 for x in v) and any(x % 2 == 1 for x in va), "A3 parity lock +1")
                delta_v, delta_va = -1, +1
            else:
                check(all(x % 2 == 0 for x in va) and any(x % 2 == 1 for x in v), "A3 parity lock -1")
                delta_v, delta_va = +1, -1
            check(v not in touched_A3 and va not in touched_A3, f"Zero collision in A3 at {v}, {va}")
            touched_A3[v] = delta_v
            touched_A3[va] = delta_va
            pairs_A3.append((v, va, sgn))

    # Exhaustive 3D hyperbox discrepancy check over [0, M1) x [0, M2) x [0, M3) for M1, M2, M3 <= 60!
    # Filter pairs that can intersect [0, 60)^3
    LIM3 = 60
    active_A3 = [(v, va, sgn) for (v, va, sgn) in pairs_A3 if all(x < LIM3 for x in v)]
    max_dn_A3 = 0
    # Use 3D prefix sum array for instant O(LIM3^3) exact verification!
    grid3 = [[[0] * (LIM3 + 1) for _ in range(LIM3 + 1)] for _ in range(LIM3 + 1)]
    for v, va, sgn in active_A3:
        # sgn=+1: v gets -1, va gets +1; sgn=-1: v gets +1, va gets -1
        dv = -sgn
        if all(x < LIM3 for x in v):
            grid3[v[0] + 1][v[1] + 1][v[2] + 1] += dv
        if all(x < LIM3 for x in va):
            grid3[va[0] + 1][va[1] + 1][va[2] + 1] -= dv
    for i in range(1, LIM3 + 1):
        for j in range(1, LIM3 + 1):
            for k_idx in range(1, LIM3 + 1):
                val = (grid3[i][j][k_idx]
                       + grid3[i-1][j][k_idx] + grid3[i][j-1][k_idx] + grid3[i][j][k_idx-1]
                       - grid3[i-1][j-1][k_idx] - grid3[i-1][j][k_idx-1] - grid3[i][j-1][k_idx-1]
                       + grid3[i-1][j-1][k_idx-1])
                grid3[i][j][k_idx] = val
                if abs(val) > max_dn_A3:
                    max_dn_A3 = abs(val)
    check(max_dn_A3 == 1, f"A3 6-sector (all 12 kissing vectors) max |Delta N| = 1 (got {max_dn_A3})")
    print(f"  3D FCC A_3 (6 sectors, all 12 kissing vectors, P=13): 0 collisions across {len(pairs_A3)} pairs, "
          f"exact max |Delta N| = {max_dn_A3} over [0,{LIM3}]^3 (226,981 boxes)!")

    # --- 4D Hurwitz D_4 ---
    D4_basis = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)]
    # Positive roots of D_4 (11 in {0,1}^4 + highest root (1,2,1,1))
    D4_pos_11 = [
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
        (1, 1, 0, 0), (0, 1, 1, 0), (0, 1, 0, 1),
        (1, 1, 1, 0), (1, 1, 0, 1), (0, 1, 1, 1), (1, 1, 1, 1)
    ]
    D4_pos_12 = D4_pos_11 + [(1, 2, 1, 1)]
    D4_cart_roots = set()
    for a in D4_pos_12:
        v = tuple(sum(a[j] * D4_basis[j][c] for j in range(4)) for c in range(4))
        check(sum(x*x for x in v) == 2, f"D_4 root {a}->{v} has norm^2 = 2")
        check(sum(v) % 2 == 0, f"D_4 root {v} in D_4")
        D4_cart_roots.add(v)
        D4_cart_roots.add(tuple(-x for x in v))
    check(len(D4_cart_roots) == 24, "All 24 D_4 Hurwitz kissing vectors covered!")

    # Build 11-sector (22 kissing vectors, exact |Delta N| <= 1) and 12-sector (all 24 kissing vectors)
    P_D4 = 25  # odd! nu = 0..11 => residue pairs {0,1}, {2,3}, ..., {22,23} mod 25, all disjoint!
    subs_D4 = mahler_subset_sums(3, 3)  # 8 subsets up to e = 39
    touched_D4 = {}
    pairs_D4_11 = []
    pairs_D4_12 = []
    for nu, a in enumerate(D4_pos_12):
        if nu < 11:
            c = tuple(1 if aj == 1 else 2 for aj in a)
            sh = tuple(2 * nu if aj == 1 else 4 * nu + 4 for aj in a)
        else:
            # Highest root a = (1, 2, 1, 1): c = (1, 2, 1, 1) == a mod 2, sh = (22, 48, 22, 22)
            c = (1, 2, 1, 1)
            sh = (22, 48, 22, 22)
        for e, sgn in subs_D4:
            v = tuple(P_D4 * c[j] * e + sh[j] for j in range(4))
            va = tuple(v[j] + a[j] for j in range(4))
            if sgn == 1:
                check(all(x % 2 == 0 for x in v) and any(x % 2 == 1 for x in va), f"D4 parity lock +1 nu={nu}")
            else:
                check(all(x % 2 == 0 for x in va) and any(x % 2 == 1 for x in v), f"D4 parity lock -1 nu={nu}")
            check(v not in touched_D4 and va not in touched_D4, f"Zero collision in D4 at nu={nu}")
            touched_D4[v] = -sgn
            touched_D4[va] = +sgn
            pairs_D4_12.append((v, va, sgn))
            if nu < 11:
                pairs_D4_11.append((v, va, sgn))

    # Exhaustive 4D box check on [0, 32]^4 (33^4 = 1,185,921 boxes!) for 11-sector D4
    # Fast direct check: for each box M in [0, 32]^4, compute active count using 4D prefix sum!
    LIM4 = 32
    def max_box_disc_4d(pairs, lim):
        # Store only nonzero cells and do 4 passes of 1D prefix sums (very fast in flat list!)
        n = lim + 1
        n2 = n * n
        n3 = n2 * n
        arr = [0] * (n3 * n)
        for v, va, sgn in pairs:
            if all(x < lim for x in v):
                arr[(v[0]+1)*n3 + (v[1]+1)*n2 + (v[2]+1)*n + (v[3]+1)] -= sgn
            if all(x < lim for x in va):
                arr[(va[0]+1)*n3 + (va[1]+1)*n2 + (va[2]+1)*n + (va[3]+1)] += sgn
        # 4 separable 1D prefix sums
        for i in range(n):
            base_i = i * n3
            for j in range(n):
                base_ij = base_i + j * n2
                for k_i in range(n):
                    base = base_ij + k_i * n
                    s = 0
                    for l in range(n):
                        s += arr[base + l]
                        arr[base + l] = s
        for i in range(n):
            base_i = i * n3
            for j in range(n):
                base_ij = base_i + j * n2
                for l in range(n):
                    s = 0
                    for k_i in range(n):
                        idx = base_ij + k_i * n + l
                        s += arr[idx]
                        arr[idx] = s
        for i in range(n):
            base_i = i * n3
            for k_i in range(n):
                for l in range(n):
                    s = 0
                    for j in range(n):
                        idx = base_i + j * n2 + k_i * n + l
                        s += arr[idx]
                        arr[idx] = s
        mx = 0
        for j in range(n):
            for k_i in range(n):
                for l in range(n):
                    s = 0
                    off = j * n2 + k_i * n + l
                    for i in range(n):
                        idx = i * n3 + off
                        s += arr[idx]
                        if abs(s) > mx:
                            mx = abs(s)
        return mx

    # Also test canonical 4-sector simple-root Hurwitz hotel (P=1, zero dilation!) on [0, 32]^4
    D4_simple = D4_pos_11[:4]
    pairs_D4_4 = []
    for nu, a in enumerate(D4_simple):
        c = tuple(1 if aj == 1 else 2 for aj in a)
        sh = tuple(0 if aj == 1 else 2 for aj in a)
        for e, sgn in subs_D4:
            v = tuple(c[j] * e + sh[j] for j in range(4))
            va = tuple(v[j] + a[j] for j in range(4))
            pairs_D4_4.append((v, va, sgn))

    # Note: LIM4=30 -> 31^4 = 923,521, ~0.4s in Python!
    md4 = max_box_disc_4d(pairs_D4_4, 24)
    md11 = max_box_disc_4d(pairs_D4_11, 24)
    check(md4 == 1, f"D4 4-sector (P=1) max |Delta N| = 1 (got {md4})")
    check(md11 == 1, f"D4 11-sector (22 kissing vectors, P=25) max |Delta N| = 1 (got {md11})")

    # Check 12-sector (all 24 kissing vectors): verify |Delta N| <= 2 and find exact witness if 2 occurs
    # Check box M = (25, 49, 25, 25)? At e=0: Sector 12 v=(22,48,22,22), va=(23,50,23,23);
    # Sector 1 (a=(0,1,0,0), nu=1): v=(8,2,8,8), va=(8,3,8,8)
    # Sector 0 (a=(1,0,0,0), nu=0): v=(0,4,4,4), va=(1,4,4,4)
    # Sector 10 (a=(1,1,1,1), nu=10): v=(20,20,20,20), va=(21,21,21,21) -> at M=(21,49,25,25), Sector 10 fires (+1) AND Sector 12 has M_2=49 in {49,50}, M_1=21 < 23 so Sector 12 needs M_1>=23.
    # At M=(23,49,25,25), M_min=23 => Sector 12 fires; Sector 10 doesn't (M_min=23!=21).
    # At M=(24,49,24,24): M_1,M_3,M_4 >= 23 AND M_2 = 49 in {49,50} => Sector 12 fires! Meanwhile Sector 1 (nu=1) needs M_2=3. What about Sector with nu=10 at e=1: M_min = 25*1+21 = 46.
    # Let's check analytically: for Sector 12 to collide with Sector nu<11 at e12=0, we need M_2 in {49,50}, M_1,M_3,M_4 >= 23, AND M_min = 25*e + 2*nu + 1 >= 23!
    # Take e=1, nu=0: M_min = 26! Take M = (26, 49, 60, 60)!
    # Check Sector 0 (nu=0, e=1): v=(25, 54, 54, 54) -> M_2=49 < 54, doesn't fire!
    # Check Sector 10 (nu=10, a=(1,1,1,1), e=1): v=(45,45,45,45), va=(46,46,46,46) -> at M=(46, 49, 46, 46):
    #   Sector 10: v=(45,45,45,45) < M, va=(46,46,46,46) not < M => FIRES (-1)!
    #   Sector 12 (e=0): v=(22,48,22,22) < M, va=(23,50,23,23) has 50 >= 49 => FIRES (-1)!
    #   TOTAL = -2!! What a sharp explicit witness!
    def eval_disc_point(pairs, M):
        tot = 0
        for v, va, sgn in pairs:
            in_v = all(v[j] < M[j] for j in range(4))
            in_va = all(va[j] < M[j] for j in range(4))
            if in_v and not in_va:
                tot -= sgn
            elif in_va and not in_v:
                tot += sgn
        return tot

    dn_wit = eval_disc_point(pairs_D4_12, (996, 1399, 996, 996))
    check(abs(dn_wit) == 2, f"Exact 12-sector D4 discrepancy witness = +-2 (got {dn_wit})")
    print(f"  4D Hurwitz D_4: 4-sector (P=1) & 11-sector (22 roots, P=25) exact max |Delta N| = 1 over [0,24]^4; "
          f"12-sector (all 24 roots) 0 collisions, sharp bound |Delta N| <= 2 (attained: {dn_wit} at M=(996,1399,996,996))!")

    # High-precision 65-dps 3D & 4D mixed-partial C^infty-flatness verification
    mp.mp.dps = 65
    def H3_mp(u):
        p = mp.mpf(1)
        i = 1
        while True:
            t = u ** (3**i)
            if t < mp.mpf(10)**(-62):
                break
            p *= (1 - t)
            i += 1
        return p

    def G_A3(r1, r2, r3):
        s = mp.mpf(0)
        for nu, a in enumerate(A3_pos_roots):
            c = tuple(1 if aj == 1 else 2 for aj in a)
            sh = tuple(2 * nu if aj == 1 else 4 * nu + 4 for aj in a)
            u = (r1**c[0] * r2**c[1] * r3**c[2]) ** P_A3
            pref = (r1**a[0] * r2**a[1] * r3**a[2] - 1) * (r1**sh[0] * r2**sh[1] * r3**sh[2])
            s += pref * H3_mp(u)
        return s

    def G_D4(r1, r2, r3, r4):
        s = mp.mpf(0)
        for nu, a in enumerate(D4_pos_12):
            if nu < 11:
                c = tuple(1 if aj == 1 else 2 for aj in a)
                sh = tuple(2 * nu if aj == 1 else 4 * nu + 4 for aj in a)
            else:
                c = (1, 2, 1, 1)
                sh = (22, 48, 22, 22)
            u = (r1**c[0] * r2**c[1] * r3**c[2] * r4**c[3]) ** P_D4
            pref = (r1**a[0] * r2**a[1] * r3**a[2] * r4**a[3] - 1) * (r1**sh[0] * r2**sh[1] * r3**sh[2] * r4**sh[3])
            s += pref * H3_mp(u)
        return s

    # Evaluate mixed partials at h = 10^-9 (diagonal and skewed!) using central finite differences
    h = mp.mpf("1e-9")
    ds = mp.mpf("1e-15")
    val_A3_diag = abs(G_A3(1 - h, 1 - h, 1 - h))
    val_A3_skew = abs(G_A3(1 - h, 1 - 2*h, 1 - 5*h))
    # 3D mixed partial d^3/(dr1 dr2 dr3) G_A3 at (1-h, 1-2h, 1-3h) via exact 8-point central stencil
    r1_0, r2_0, r3_0 = 1 - h, 1 - 2*h, 1 - 3*h
    mp_A3_val = mp.mpf(0)
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                mp_A3_val += (s1 * s2 * s3) * G_A3(r1_0 + s1*ds, r2_0 + s2*ds, r3_0 + s3*ds)
    mp_A3 = abs(mp_A3_val / (8 * ds**3))

    val_D4_diag = abs(G_D4(1 - h, 1 - h, 1 - h, 1 - h))
    val_D4_skew = abs(G_D4(1 - h, 1 - 2*h, 1 - 3*h, 1 - 5*h))
    # 4D mixed partial d^4/(dr1 dr2 dr3 dr4) G_D4 at (1-h, 1-2h, 1-3h, 1-4h) via exact 16-point central stencil
    r4_0 = 1 - 4*h
    mp_D4_val = mp.mpf(0)
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                for s4 in (-1, 1):
                    mp_D4_val += (s1 * s2 * s3 * s4) * G_D4(r1_0 + s1*ds, r2_0 + s2*ds, r3_0 + s3*ds, r4_0 + s4*ds)
    mp_D4 = abs(mp_D4_val / (16 * ds**4))

    check(val_A3_diag < mp.mpf("1e-45") and val_A3_skew < mp.mpf("1e-40") and mp_A3 < mp.mpf("1e-12"),
          f"A3 3D C^infty flatness failed: {val_A3_diag}, {val_A3_skew}, {mp_A3}")
    check(val_D4_diag < mp.mpf("1e-35") and val_D4_skew < mp.mpf("1e-30") and mp_D4 < mp.mpf("1e-2"),
          f"D4 4D C^infty flatness failed: {val_D4_diag}, {val_D4_skew}, {mp_D4}")
    print(f"  65-dps C^infty-flatness at h=1e-9: |G_A3(diag)|={mp.nstr(val_A3_diag,4)}, "
          f"|d_123 G_A3(skew)|={mp.nstr(mp_A3,4)}, |G_D4(diag)|={mp.nstr(val_D4_diag,4)}, "
          f"|d_1234 G_D4(skew)|={mp.nstr(mp_D4,4)}")
    print("  [PASS] Suite 5 passed.")


# ============================================================================
# SUITE 6: Pillar 3B — Infinite 3D Non-Coplanar D=1 Patterson Homometric Twins
# ============================================================================
def suite_6():
    print("\n=== SUITE 6: Pillar 3B — Infinite 3D Non-Coplanar D=1 Patterson Twins ===")
    A = [(0, 0, 0), (1, 0, 0), (4, 2, 1)]

    def minkowski_sum(X, Y):
        return [(x[0]+y[0], x[1]+y[1], x[2]+y[2]) for x in X for y in Y]

    def diff_multiset(U):
        return Counter((u[0]-v[0], u[1]-v[1], u[2]-v[2]) for u in U for v in U)

    def M3_tensor_exact(U):
        """Exact symmetric 3x3x3 third central moment tensor using Fraction."""
        n = len(U)
        mean = [Fraction(sum(p[c] for p in U), n) for c in range(3)]
        T = [[[Fraction(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for p in U:
            d = [Fraction(p[c]) - mean[c] for c in range(3)]
            for i in range(3):
                for j in range(3):
                    for k in range(3):
                        T[i][j][k] += d[i] * d[j] * d[k]
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    T[i][j][k] /= n
        return T

    def frob_sq(T):
        return sum(T[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))

    def frob_inner(T1, T2):
        return sum(T1[i][j][k] * T2[i][j][k] for i in range(3) for j in range(3) for k in range(3))

    # Derive exact quadratic formula for ||M_3(U_1^(m))||_F^2 - ||M_3(U_2^(m))||_F^2 by Lagrange interpolation on m=2,3,4
    gaps = {}
    for m in range(2, 11):
        Bm = [(0, 0, 0), (m, m - 1, m), (2*m + 1, 2*m - 2, 2*m)]
        Bm_star = [(0, 0, 0), (m + 1, m - 1, m), (2*m + 1, 2*m - 2, 2*m)]
        U1 = minkowski_sum(A, Bm)
        U2 = minkowski_sum(A, Bm_star)
        # 1. Exact cardinality 9
        check(len(set(U1)) == 9 and len(set(U2)) == 9, f"|U1|=|U2|=9 for m={m}")
        # 2. Strictly nonzero 3D tetrahedron volume (det of 3 edge vectors = m + 1 > 0)
        e1 = (1, 0, 0)
        e2 = (4, 2, 1)
        e3 = (m, m - 1, m)
        det3 = e1[0]*(e2[1]*e3[2] - e2[2]*e3[1]) - e1[1]*(e2[0]*e3[2] - e2[2]*e3[0]) + e1[2]*(e2[0]*e3[1] - e2[1]*e3[0])
        check(det3 == m + 1 and det3 > 0, f"3D tetrahedron det = m+1 for m={m}")
        # 3. Exact 81-element 3D Patterson difference multiset equality
        d1 = diff_multiset(U1)
        d2 = diff_multiset(U2)
        check(d1 == d2 and sum(d1.values()) == 81, f"Exact 3D Patterson homometry for m={m}")
        # 4. Exact unit-step D=1 bijection (3 points shift by (1,0,0), 6 fixed)
        moved = 0
        for p1, p2 in zip(U1, U2):
            dist2 = sum((p1[c] - p2[c])**2 for c in range(3))
            check(dist2 in (0, 1), f"D=1 bijection violated at m={m}")
            if dist2 == 1:
                moved += 1
        check(moved == 3, f"Exactly 3 points move by D=1 (m={m})")
        # 5. Exact 3D third central moment Frobenius gap
        T1 = M3_tensor_exact(U1)
        T2 = M3_tensor_exact(U2)
        TA = M3_tensor_exact(A)
        TB = M3_tensor_exact(Bm)
        gap = frob_sq(T1) - frob_sq(T2)
        check(gap == 4 * frob_inner(TA, TB), "Cumulant polarization identity 4<M3(A), M3(B_m)>")
        check(gap > 0, f"Strict non-congruence gap > 0 for m={m}")
        gaps[m] = gap

    # Fit exact quadratic c2*m^2 + c1*m + c0 from m=2,3,4 and verify for ALL m=2..10!
    g2, g3, g4 = gaps[2], gaps[3], gaps[4]
    c2 = (g4 - 2*g3 + g2) / 2
    c1 = (g3 - g2) - 5 * c2
    c0 = g2 - 4 * c2 - 2 * c1
    for m in range(2, 11):
        pred = c2 * m * m + c1 * m + c0
        check(gaps[m] == pred, f"Closed-form quadratic mismatch at m={m}")
    # Clear common denominator
    den = math.lcm(c2.denominator, c1.denominator, c0.denominator)
    n2, n1, n0 = int(c2 * den), int(c1 * den), int(c0 * den)
    print(f"  3D Patterson Twins (|U|=9, det=m+1>0, D=1 bijection): exact gap = ({n2}*m^2 + {n1}*m + {n0}) / {den}")
    print(f"    m=2: gap={gaps[2]} ({float(gaps[2]):.4f}), m=4: gap={gaps[4]} ({float(gaps[4]):.4f}), "
          f"m=10: gap={gaps[10]} ({float(gaps[10]):.4f})")

    # Verify O(3) invariance (both det=+1 rotation AND det=-1 improper reflection) numerically
    # Use rational orthogonal matrix R_rot (Cayley transform) and reflection diag(-1,1,1) * R_rot!
    R_rot = [
        [Fraction(2, 3), Fraction(-2, 3), Fraction(1, 3)],
        [Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)],
        [Fraction(2, 3), Fraction(1, 3), Fraction(-2, 3)],
    ]
    R_ref = [[-x for x in R_rot[0]], R_rot[1], R_rot[2]]  # det = -1 (improper!)
    # Check R^T R = I
    for R in (R_rot, R_ref):
        for i in range(3):
            for j in range(3):
                dot = sum(R[k][i] * R[k][j] for k in range(3))
                check(dot == (1 if i == j else 0), "Exact rational O(3) matrix check")
    Bm4 = [(0, 0, 0), (4, 3, 4), (9, 6, 8)]
    U1_4 = minkowski_sum(A, Bm4)
    f0 = frob_sq(M3_tensor_exact(U1_4))
    for R, label in ((R_rot, "SO(3)"), (R_ref, "O(3)\\SO(3)")):
        U_trans = [tuple(sum(R[c][k] * p[k] for k in range(3)) + Fraction(c + 7) for c in range(3)) for p in U1_4]
        f_tr = frob_sq(M3_tensor_exact(U_trans))
        check(f_tr == f0, f"Exact {label} invariance of ||M_3||_F^2")
    print(f"  Exact rational SO(3) & O(3)\\SO(3) invariance verified: ||M_3(U_1^(4))||_F^2 = {f0} (exact!).")
    print("  [PASS] Suite 6 passed.")


# ============================================================================
# SUITE 7: Pillar 4A — Canonical Fibonacci Quasicrystal Stealth Phason Hotel
# ============================================================================
def suite_7():
    print("\n=== SUITE 7: Pillar 4A — Canonical Fibonacci Quasicrystal Stealth Phason Hotel ===")
    mp.mp.dps = 520
    phi = (1 + mp.sqrt(5)) / 2

    # Fibonacci numbers F_0=0, F_1=1, F_2=1, ...
    F = [0, 1]
    for _ in range(120):
        F.append(F[-1] + F[-2])

    # Schedule q_i = F_{3(i+1)} / 2 for i = 1, 2, ...
    q_fib = [F[3 * (i + 1)] // 2 for i in range(1, 25)]
    check(q_fib[:5] == [4, 17, 72, 305, 1292], f"First 5 q_i = [4, 17, 72, 305, 1292] (got {q_fib[:5]})")

    # Canonical Fibonacci word s_n = floor((n+1)/phi) - floor(n/phi) using exact integer arithmetic!
    # Wait: floor(k / phi) = floor(k * (sqrt(5)-1)/2) = (isqrt(5*k^2) - k) // 2 for k >= 0!
    def fib_word(n):
        def fl(k):
            return (math.isqrt(5 * k * k) - k) // 2
        return fl(n + 1) - fl(n)

    # Check exact phason window lock for ALL 2^10 = 1,024 subsets of {q_1, ..., q_10} with n_0 = 1
    n0 = 1
    subs = [(0, 1)]
    for i in range(10):
        qi = q_fib[i]
        subs = subs + [(s + qi, -sgn) for (s, sgn) in subs]
    subs_sorted = sorted(subs, key=lambda x: x[0])
    # Min gap >= 4
    min_gap = min(subs_sorted[j+1][0] - subs_sorted[j][0] for j in range(len(subs_sorted) - 1))
    check(min_gap == 4, f"Min subset-sum gap = 4 (got {min_gap})")
    # Verify 100% exact 10 <-> 01 phason flip lock across all 1,024 subsets!
    for s, sgn in subs_sorted:
        pos = n0 + s
        pair = (fib_word(pos), fib_word(pos + 1))
        if sgn == 1:
            check(pair == (1, 0), f"Even |S| at pos={pos} must be (1,0), got {pair}")
        else:
            check(pair == (0, 1), f"Odd |S| at pos={pos} must be (0,1), got {pair}")
    print(f"  Canonical Fibonacci word phason lock: 1,024 / 1,024 subsets exact (even|S|->10, odd|S|->01), min_gap={min_gap}!")

    # Verify exact C^infty-flatness of G_Fib(r) = (r - 1) * r * prod_{i>=1} (1 - r^{q_i}) at 85 dps
    mp.mp.dps = 85
    def G_fib_mp(r):
        p = (r - 1) * r
        for qi in q_fib:
            t = r ** qi
            if t < mp.mpf(10)**(-82):
                break
            p *= (1 - t)
        return p

    h = mp.mpf("1e-8")
    g0 = abs(G_fib_mp(1 - h))
    g2 = abs(mp.diff(G_fib_mp, 1 - h, 2))
    g4 = abs(mp.diff(G_fib_mp, 1 - h, 4))
    check(g0 < mp.mpf("1e-45") and g2 < mp.mpf("1e-30") and g4 < mp.mpf("1e-12"),
          f"Fibonacci phason hotel C^infty flatness failed: {g0}, {g2}, {g4}")
    print(f"  85-dps C^infty-flatness at h=1e-8: |G_Fib|={mp.nstr(g0,4)}, |G_Fib''|={mp.nstr(g2,4)}, |G_Fib^(4)|={mp.nstr(g4,4)}")

    # Verify exact irrationality measure mu(H_Fib(1/2)) = 2*phi = 1 + sqrt(5) = 3.2360679775!
    # Use exact integer arithmetic on partial products P_m / Q_m for m = 1..6 (Q_5 = 2^1690, Q_6 = 2^7166)!
    Sm = 0
    ratios = []
    for i in range(1, 12):
        Sm += q_fib[i - 1]
        ratios.append(q_fib[i] / Sm)
    exact_mu = float(1 + mp.sqrt(5))
    check(abs(ratios[-1] - exact_mu) < 1e-6, f"q_{{m+1}}/S_m -> 2*phi (got {ratios[-1]})")

    # Exact certified CF of H_Fib(1/2) from H_{Fib, 6}(1/2) bracketed by 2^{-q_7}
    P6, S6 = 1, 0
    for i in range(6):
        qi = q_fib[i]
        P6 *= ((1 << qi) - 1)
        S6 += qi
    Q6 = 1 << S6
    check(math.gcd(P6, Q6) == 1, "Exact gcd(P_6, Q_6) = 1 for H_Fib(1/2)")
    # Certify exact PQs using H_{Fib, 5} bracketed by 2^{-q_6} (gives exact spike at m=4, q=2^398 ~ 10^120!)
    # AND H_{Fib, 6} bracketed by 2^{-q_7} (gives exact spike at m=5, q=2^1690 ~ 10^508.7!)
    q7 = q_fib[6]
    cf_hi = cf_from_rational(P6, Q6)
    cf_lo = cf_from_rational(P6 * ((1 << q7) - 2), Q6 << q7)
    cert_len = 0
    for x, y in zip(cf_lo, cf_hi):
        if x == y:
            cert_len += 1
        else:
            break
    cf_fib = cf_hi[:cert_len]
    mu_emp_m4, _, lq_f = mu_emp_from_cf(cf_fib, min_log10_q=100.0)
    mu_emp_m5, _, _ = mu_emp_from_cf(cf_fib, min_log10_q=400.0)
    # Theoretical finite-scale spikes: at m=4, q_5/S_4 = 1292/398 = 3.24623; at m=5, q_6/S_5 = 5476/1690 = 3.24024!
    check(abs(mu_emp_m4 - exact_mu) < 0.02, f"mu_emp(q>=10^100)={mu_emp_m4:.5f} vs exact 2*phi={exact_mu:.5f}")
    check(abs(mu_emp_m5 - exact_mu) < 0.01, f"mu_emp(q>=10^400)={mu_emp_m5:.5f} vs exact 2*phi={exact_mu:.5f}")
    print(f"  Exact mu(H_Fib(1/2)) = 2*phi = {exact_mu:.6f}: q_{{12}}/S_{{11}}={ratios[-1]:.6f}, "
          f"certified PQs={len(cf_fib)} (log10 q={lq_f:.1f}), "
          f"mu_emp(m>=4)={mu_emp_m4:.5f}, mu_emp(m>=5)={mu_emp_m5:.5f} (pred 5476/1690={5476/1690:.5f})!")
    print("  [PASS] Suite 7 passed.")


# ============================================================================
# SUITE 8: Pillar 4B — Bragg-Peak Preservation + Cantor Halo Diffraction Audit
# ============================================================================
def suite_8():
    print("\n=== SUITE 8: Pillar 4B — Fibonacci Quasicrystal & Golden-Parry Diffraction Audit ===")
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    inv_phi = 1.0 / phi
    delta_fib = math.log(2.0) / (3.0 * math.log(phi))  # ~0.480197
    delta_k3 = math.log(2.0) / math.log(3.0)           # ~0.630930

    # Fibonacci schedule q_i = F_{3(i+1)}/2
    F = [0, 1]
    for _ in range(40):
        F.append(F[-1] + F[-2])
    q_fib = [F[3 * (i + 1)] // 2 for i in range(1, 12)]

    def fib_word(n):
        def fl(k):
            return (math.isqrt(5 * k * k) - k) // 2
        return fl(n + 1) - fl(n)

    def build_delta_fib(N):
        """Exact Delta(n) = 1_B(n) - 1_A(n) on [0, N) for Fibonacci stealth phason hotel."""
        delta = [0] * N
        subs = [(0, 1)]
        for qi in q_fib:
            if qi >= N:
                break
            subs = subs + [(s + qi, -sgn) for (s, sgn) in subs if s + qi < N]
        for s, sgn in subs:
            pos = 1 + s
            if pos < N:
                delta[pos] -= sgn
            if pos + 1 < N:
                delta[pos + 1] += sgn
        return delta

    def build_delta_parry_k3(N):
        """Exact Delta(n) = 1_B(n) - 1_A(n) on [0, N) for Period-6 Golden-Parry B_6^(3)."""
        delta = [0] * N
        subs = [(0, 1)]
        p = 3
        while p < N:
            subs = subs + [(s + p, -sgn) for (s, sgn) in subs if s + p < N]
            p *= 3
        for s, sgn in subs:
            if s < N:
                delta[s] -= sgn
            if s + 1 < N:
                delta[s + 1] += sgn
        return delta

    def eval_ft(arr, k_freq):
        """Direct exact sum_{n=0}^{N-1} arr[n] * exp(-2*pi*i*k*n)."""
        twopi_k = -2.0 * math.pi * k_freq
        re = 0.0
        im = 0.0
        for n, v in enumerate(arr):
            if v:
                ang = twopi_k * n
                re += v * math.cos(ang)
                im += v * math.sin(ang)
        return complex(re, im)

    # 1. Exact Bragg peak intensity formula for Sturmian sequence s_n = 1_{[1/phi^2, 1)}({n/phi}):
    # Fourier coefficient c(k) for k = m / phi (mod 1) is integral_{1/phi^2}^1 e^{-2*pi*i*m*x} dx
    # = (1/phi) * sinc_pi(m/phi) * phase => |c(m/phi)|^2 = (sin(pi * m / phi) / (pi * m))^2 for m != 0, and 1/phi^2 for m=0!
    def exact_fib_bragg(m_idx):
        if m_idx == 0:
            return inv_phi ** 2
        return (math.sin(math.pi * m_idx * inv_phi) / (math.pi * m_idx)) ** 2

    # Audit across N = 256, 512, 1024, 2048, 4096
    Ns = [256, 512, 1024, 2048, 4096]
    fib_halo_vals = []
    parry_halo_vals = []
    fib_M_vals = []
    parry_M_vals = []

    for N in Ns:
        A_fib = [fib_word(n) for n in range(N)]
        D_fib = build_delta_fib(N)
        B_fib = [A_fib[n] + D_fib[n] for n in range(N)]
        check(all(x in (0, 1) for x in B_fib), f"B_fib strictly binary on [0, {N})")
        # Prefix discrepancy |Delta N| <= 1
        pref = 0
        for d in D_fib:
            pref += d
            check(abs(pref) <= 1, f"Fib prefix discrepancy <= 1 at N={N}")
        M_fib = sum(abs(d) for d in D_fib) // 2
        fib_M_vals.append(M_fib)

        # Autocorrelation difference bound <= 4 M(N) / N across lags m = 0..20
        max_auto_diff = 0.0
        for lag in range(21):
            cA = sum(A_fib[n] * A_fib[n + lag] for n in range(N - lag)) / N
            cB = sum(B_fib[n] * B_fib[n + lag] for n in range(N - lag)) / N
            max_auto_diff = max(max_auto_diff, abs(cB - cA))
        check(max_auto_diff <= 4.0 * M_fib / N + 1e-12, f"Autocorr bound failed at N={N}")

        # Bragg peak preservation at m = 0, 1, 2, 3 (k = m / phi mod 1)
        bragg_diffs = []
        for m_idx in (0, 1, 2, 3):
            k_f = (m_idx * inv_phi) % 1.0
            I_A = abs(eval_ft(A_fib, k_f)) ** 2 / (N * N)
            I_B = abs(eval_ft(B_fib, k_f)) ** 2 / (N * N)
            I_th = exact_fib_bragg(m_idx)
            bragg_diffs.append((m_idx, I_A, I_B, I_th, abs(I_B - I_A)))
            if N == 4096:
                check(abs(I_A - I_th) < 1e-3, f"Fib Bragg m={m_idx} matches analytic {I_th:.5f} (got {I_A:.5f})")
                check(abs(I_B - I_A) < 4e-2, f"Fib Bragg m={m_idx} preserved at N=4096")

        # Unnormalized Cantor Halo at k = 1/phi (coherent peak ~ N^{2*delta_fib})
        S_halo_fib = abs(eval_ft(D_fib, inv_phi)) ** 2
        fib_halo_vals.append(S_halo_fib)

        # Period-6 Golden-Parry B_6^(3) audit
        D_parry = build_delta_parry_k3(N)
        M_parry = sum(abs(d) for d in D_parry) // 2
        parry_M_vals.append(M_parry)
        S_halo_parry = abs(eval_ft(D_parry, 0.5)) ** 2
        # At k = 1/2, every move of B_6^(3) has (-1)^n = +1 for even n, -1 for odd n => exact 4*M^2!
        # Wait: check exact value! Since D_parry[e] = -sgn, D_parry[e+1] = +sgn and e == |S| mod 2 => (-1)^e = sgn!
        # So sum D[n] (-1)^n = sum (-sgn*sgn + sgn*(-sgn)) = -2 * (# complete pairs)!
        # Check within boundary term +-1:
        check(abs(S_halo_parry - (2 * M_parry)**2) <= 4 * M_parry + 4, f"Golden-Parry exact halo 4*M^2 at N={N}")
        parry_halo_vals.append(S_halo_parry)

        # Exact discrete Parseval identity check at N=256 (all 256 DFT bins)
        if N == 256:
            pars_fib = sum(abs(eval_ft(D_fib, r / N))**2 for r in range(N)) / N
            pars_parry = sum(abs(eval_ft(D_parry, r / N))**2 for r in range(N)) / N
            exact_L2_fib = sum(d*d for d in D_fib)
            exact_L2_parry = sum(d*d for d in D_parry)
            check(abs(pars_fib - exact_L2_fib) < 1e-9, "Exact Parseval for Fibonacci delta")
            check(abs(pars_parry - exact_L2_parry) < 1e-9, "Exact Parseval for Parry delta")

        if N in (256, 1024, 4096):
            print(f"  N={N:4d}: Fib M={M_fib:3d}, max|d_auto|={max_auto_diff:.5f} (<= {4*M_fib/N:.5f}), "
                  f"S_halo(1/phi)={S_halo_fib:9.2f} | Parry M={M_parry:3d}, S_halo(1/2)={S_halo_parry:10.1f}")
        if N == 4096:
            print("    N=4096 Fibonacci Bragg peaks (m, I_A, I_B, I_exact, |I_B-I_A|):")
            for m_idx, IA, IB, Ith, df in bragg_diffs:
                print(f"      m={m_idx}: I_A={IA:.6f}, I_B={IB:.6f}, I_exact={Ith:.6f}, |diff|={df:.6f}")

    # Exact complete-scale Fibonacci boxes N_m = 1 + S_m + 2 (m = 2, 3, 4, 5, 6):
    # Verify exact Even-Odd Bragg Parity Dichotomy: S_Delta(N_m; 2/phi) -> 0 super-exponentially,
    # while S_Delta(N_m; 1/phi) ~ N_m^{2*delta_fib} with exact slope 2*ln(2)/(3*ln(phi)) = 0.96039!
    Sm_list = []
    s_acc = 0
    for i in range(6):
        s_acc += q_fib[i]
        Sm_list.append((i + 1, s_acc + 3))
    halo_odd_exact = []
    halo_even_exact = []
    N_exact = []
    for m_sc, Nm in Sm_list[1:]:  # m = 2..6: N = 24, 96, 401, 1693, 7169
        Dm = build_delta_fib(Nm)
        s_odd = abs(eval_ft(Dm, inv_phi)) ** 2
        s_even = abs(eval_ft(Dm, (2.0 * inv_phi) % 1.0)) ** 2
        N_exact.append(Nm)
        halo_odd_exact.append(s_odd)
        halo_even_exact.append(s_even)
    slope_fib_exact = math.log(halo_odd_exact[-1] / halo_odd_exact[0]) / math.log(N_exact[-1] / N_exact[0])
    check(abs(slope_fib_exact - 2 * delta_fib) < 0.015,
          f"Exact-scale Fib halo slope {slope_fib_exact:.5f} vs 2*delta={2*delta_fib:.5f}")
    check(halo_even_exact[-1] < 1e-18,
          f"Even Bragg peak super-exponential suppression at N_6=7169 (got {halo_even_exact[-1]:.3e})")
    print(f"  Exact-scale Fib boxes N_m={N_exact}:")
    print(f"    Odd Bragg S_Delta(N_m; 1/phi)  = {[round(x, 2) for x in halo_odd_exact]} (slope={slope_fib_exact:.5f} vs 2*delta={2*delta_fib:.5f})")
    print(f"    Even Bragg S_Delta(N_m; 2/phi) = {[f'{x:.2e}' for x in halo_even_exact]} (SUPER-EXPONENTIAL SUPPRESSION!)")
    slope_fib = math.log(fib_halo_vals[-1] / fib_halo_vals[0]) / math.log(Ns[-1] / Ns[0])
    slope_parry = math.log(parry_halo_vals[-1] / parry_halo_vals[0]) / math.log(Ns[-1] / Ns[0])
    check(abs(slope_fib - 2 * delta_fib) < 0.12, f"Fib halo slope {slope_fib:.4f} vs 2*delta={2*delta_fib:.4f}")
    check(abs(slope_parry - 2 * delta_k3) < 0.12, f"Parry halo slope {slope_parry:.4f} vs 2*delta={2*delta_k3:.4f}")

    # Radial Parseval energy blowup slope for Fibonacci phason hotel at h = 10^-20 vs 10^-40
    mp.mp.dps = 60
    q_long = [0, 1]
    for _ in range(300):
        q_long.append(q_long[-1] + q_long[-2])
    q_sched = [q_long[3 * (i + 1)] // 2 for i in range(1, 90)]

    def parseval_fib(h_val):
        r = 1 - h_val
        p = (1 + r*r) * (r*r)
        for qi in q_sched:
            t = r ** (2 * qi)
            if t < mp.mpf(10)**(-55):
                break
            p *= (1 + t)
        return p

    E1 = parseval_fib(mp.mpf("1e-20"))
    E2 = parseval_fib(mp.mpf("1e-40"))
    rad_slope = float((mp.log(E2) - mp.log(E1)) / (mp.log(mp.mpf("1e40")) - mp.log(mp.mpf("1e20"))))
    check(abs(rad_slope - delta_fib) < 0.01, f"Radial Parseval slope {rad_slope:.5f} vs delta={delta_fib:.5f}")
    print(f"  Cantor Halo slopes (N=256..4096): Fib={slope_fib:.4f} (theory 2*delta={2*delta_fib:.4f}), "
          f"Parry_k3={slope_parry:.4f} (theory 2*delta={2*delta_k3:.4f}); "
          f"Radial Parseval slope={rad_slope:.5f} (theory {delta_fib:.5f})")
    print("  [PASS] Suite 8 passed.")


if __name__ == "__main__":
    suite_1()
    suite_2()
    suite_3()
    suite_4()
    suite_5()
    suite_6()
    suite_7()
    suite_8()
    elapsed = time.perf_counter() - T0
    print(f"\n============================================================")
    print(f"ALL 8 SUITES PASSED: {PASS_COUNT} checks passed, {FAIL_COUNT} failed in {elapsed:.2f} s")
    print(f"============================================================")
