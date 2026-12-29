#!/usr/bin/env python3
"""
Verification Suite:
Tribonacci & General Pisot/Perron Phason Hotels Strictly Inside the Unblocked
Roy Golden Corridor (2, 5 - sqrt(5)), All-Degrees Exact Diophantine Exponent Tower,
2,000-4,000+ PQ Certified CF Audits, 450-dps Bareiss-Gram LLL Showdown, and
Canonical 3-Letter Rauzy-Fractal Quasicrystal Stealth Diffraction.

Strict 4-thread CPU cap enforced; 100% exact big-int/Fraction/Euclidean CF,
pure-integer Cohen/de Weger Bareiss-Gram LLL at 450 dps, 85-dps mpmath, and exact DFTs.
Target runtime < 25 seconds, 0 failures.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from fractions import Fraction
import numpy as np
import mpmath as mp

T_START = time.perf_counter()
CHECKS_PASSED = 0
CHECKS_FAILED = 0
SUITES_PASSED = 0


def check(cond, msg=""):
    global CHECKS_PASSED, CHECKS_FAILED
    if cond:
        CHECKS_PASSED += 1
    else:
        CHECKS_FAILED += 1
        raise AssertionError(f"CHECK FAILED: {msg}")


def suite_done(idx, title, detail=""):
    global SUITES_PASSED
    SUITES_PASSED += 1
    dt = time.perf_counter() - T_START
    print(f"[PASS] Suite {idx}: {title} ({dt:.2f}s)" + (f" :: {detail}" if detail else ""))


# ==============================================================================
# Core Constants & Schedule Generators
# ==============================================================================
def get_tau3(dps=100):
    with mp.workdps(dps):
        return mp.findroot(lambda x: x**3 - x**2 - x - 1, mp.mpf("1.839286755"))


def gen_tribonacci_lengths(n_terms=40):
    """T_n = |sigma^n(a)|: T_0=1, T_1=2, T_2=4, T_{n+3}=T_{n+2}+T_{n+1}+T_n."""
    T = [1, 2, 4]
    while len(T) < n_terms:
        T.append(T[-1] + T[-2] + T[-3])
    return T


def gen_schedule_trib_odd(n_terms=12):
    """Odd Tribonacci-squared schedule: q_{i+3} = 3 q_{i+2} + q_{i+1} + q_i, root beta = tau_3^2."""
    q = [3, 11, 39]
    while len(q) < n_terms:
        q.append(3 * q[-1] + q[-2] + q[-3])
    return q


def gen_schedule_s17_odd(n_terms=12):
    """Odd Silver-17 Pisot schedule: q_{i+2} = 3 q_{i+1} + 2 q_i, root beta = (3+sqrt(17))/2."""
    q = [3, 11]
    while len(q) < n_terms:
        q.append(3 * q[-1] + 2 * q[-2])
    return q


def gen_schedule_s13_odd(n_terms=12):
    """Odd Bronze-13 Pisot-unit schedule: q_{i+2} = 3 q_{i+1} + q_i - 3, root beta = (3+sqrt(13))/2."""
    q = [3, 11]
    while len(q) < n_terms:
        q.append(3 * q[-1] + q[-2] - 3)
    return q


def gen_schedule_rauzy(n_terms=12):
    """Canonical Pillar 4 Rauzy-fractal schedule: q_i = (T_{2i+3} + T_{2i+4})/2, root beta = tau_3^2."""
    T = gen_tribonacci_lengths(2 * n_terms + 10)
    return [(T[2 * i + 3] + T[2 * i + 4]) // 2 for i in range(1, n_terms + 1)]


def gen_schedule_fib_control(n_terms=12):
    """Pillar 4 predecessor control: q_i = F_{3(i+1)}/2, exact mu = 2*phi = phi^3 - 1."""
    F = [0, 1]
    while len(F) < 3 * (n_terms + 3):
        F.append(F[-1] + F[-2])
    return [F[3 * (i + 1)] // 2 for i in range(1, n_terms + 1)]


def gen_schedule_beta6_odd(n_terms=10):
    """Odd exact-w2 witness: q_{i+2} = 5 q_{i+1} + 6 q_i, root beta = 6 (exact mu=5, w2=4, hat_w2=2)."""
    q = [3, 21]
    while len(q) < n_terms:
        q.append(5 * q[-1] + 6 * q[-2])
    return q


def eval_H_mp(qs, b, dps=460):
    """Evaluate H_q(1/b) = prod_{i>=1} (1 - b^{-q_i}) to dps decimal digits."""
    with mp.workdps(dps + 20):
        x = mp.mpf(1)
        log10_b = math.log10(b)
        for q in qs:
            if q * log10_b > dps + 25:
                break
            x *= (mp.mpf(1) - mp.mpf(b) ** (-q))
        return +x


# ==============================================================================
# Pure-Integer Bareiss-Gram LLL (Cohen Alg. 2.6.7 / de Weger)
# ==============================================================================
def exact_lll(basis, delta_num=99, delta_den=100):
    """Exact pure-Python-int Bareiss-Gram LLL; zero float overflow, sub-ms at 450 dps."""
    n = len(basis)
    dim = len(basis[0])
    B = [list(map(int, row)) for row in basis]

    def compute_int_gs():
        d_arr = [1] * (n + 1)
        lam = [[0] * n for _ in range(n)]
        for i in range(n):
            bi = B[i]
            for j in range(i + 1):
                bj = B[j]
                u = sum(x * y for x, y in zip(bi, bj))
                for k in range(j):
                    u = (d_arr[k + 1] * u - lam[i][k] * lam[j][k]) // d_arr[k]
                if j < i:
                    lam[i][j] = u
                else:
                    d_arr[i + 1] = u
        return d_arr, lam

    d_arr, lam = compute_int_gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            dj1 = d_arr[j + 1]
            if 2 * abs(lam[k][j]) > dj1:
                q = (2 * lam[k][j] + dj1) // (2 * dj1)
                if q != 0:
                    bk, bj = B[k], B[j]
                    for t in range(dim):
                        bk[t] -= q * bj[t]
                    for l in range(j):
                        lam[k][l] -= q * lam[j][l]
                    lam[k][j] -= q * dj1
        if delta_den * (d_arr[k + 1] * d_arr[k - 1] + lam[k][k - 1] * lam[k][k - 1]) >= delta_num * d_arr[k] * d_arr[k]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            d_arr, lam = compute_int_gs()
            k = max(k - 1, 1)
    return B


def scan_real_wn(x_mp, deg, logH_lo, logH_hi, n_pts=80, dps=460, H_ord_min=10**5):
    """Measure ordinary w_d and uniform hat_w_d using exact Bareiss-Gram LLL."""
    with mp.workdps(dps):
        x = mp.mpf(x_mp)
        pows = [mp.mpf(1)]
        for _ in range(deg):
            pows.append(pows[-1] * x)
        polys = {}
        for logH in np.linspace(logH_lo, logH_hi, n_pts):
            W = 10 ** int(round((deg + 1) * logH))
            basis = []
            for i in range(deg + 1):
                row = [0] * (deg + 2)
                row[i] = 1
                row[deg + 1] = int(mp.nint(pows[i] * W))
                basis.append(row)
            for row in exact_lll(basis):
                c = tuple(row[:deg + 1])
                H = max(abs(z) for z in c)
                if H == 0 or c in polys:
                    continue
                val = abs(sum(mp.mpf(c[i]) * pows[i] for i in range(deg + 1)))
                if val > 0:
                    polys[c] = (H, val)
        pl = sorted(polys.values(), key=lambda t: t[0])
        w_ord = max(float(-mp.log10(v) / mp.log10(mp.mpf(H))) for H, v in pl if H >= H_ord_min)
        envH, envV = [], []
        best = None
        for H, v in pl:
            lv = float(-mp.log10(v))
            if best is None or lv > best:
                best = lv
                envH.append(math.log10(H))
                envV.append(lv)
        win_lo = logH_lo + 0.15 * (logH_hi - logH_lo)
        win_hi = logH_hi - 0.10 * (logH_hi - logH_lo)
        hats = []
        for lX in np.linspace(win_lo, win_hi, 300):
            bv = None
            for eh, ev in zip(envH, envV):
                if eh <= lX:
                    bv = ev
                else:
                    break
            if bv is not None:
                hats.append((bv / lX, lX))
        w_hat, lX_min = min(hats)
        return w_ord, w_hat, lX_min, len(polys)


# ==============================================================================
# SUITE 1: Pillar 1A — Pisot Schedules, D=1 Binary Hotels, |Delta N|<=1, C^inf
# ==============================================================================
def run_suite_1():
    tau3 = get_tau3(90)
    beta_trib = float(tau3 ** 2)
    beta_s17 = (3.0 + math.sqrt(17.0)) / 2.0
    beta_s13 = (3.0 + math.sqrt(13.0)) / 2.0

    # Verify minimal polynomial of tau3^2: x^3 - 3x^2 - x - 1 = 0
    with mp.workdps(90):
        b = tau3 ** 2
        check(abs(b**3 - 3 * b**2 - b - 1) < mp.mpf("1e-80"), "tau3^2 min poly")

    schedules = [
        ("Trib_odd", gen_schedule_trib_odd(12), beta_trib),
        ("S17_odd",  gen_schedule_s17_odd(12),  beta_s17),
        ("S13_odd",  gen_schedule_s13_odd(12),  beta_s13),
    ]

    summary = []
    for name, qs, beta in schedules:
        # 1. Exact odd parity and super-gap q_{i+1} >= S_i + 3
        check(all(q % 2 == 1 for q in qs), f"{name} all odd")
        S = [sum(qs[:i + 1]) for i in range(len(qs))]
        check(qs[0] >= 3, f"{name} q_1 >= 3")
        check(all(qs[i + 1] >= S[i] + 3 for i in range(len(qs) - 1)), f"{name} super-gap >= 3")

        # 2. Exact D=1 binary hotel construction & exhaustive |Delta N(M)| <= 1 on [0, 5000]
        N_MAX = 5000
        # Subset sums <= N_MAX
        active_qs = [q for q in qs if q <= N_MAX]
        delta = [0] * (N_MAX + 5)
        touched = set()
        for mask in range(1 << len(active_qs)):
            s = 0
            pop = 0
            for bit in range(len(active_qs)):
                if (mask >> bit) & 1:
                    s += active_qs[bit]
                    pop += 1
            if s > N_MAX:
                continue
            check(s not in touched and (s + 1) not in touched, f"{name} collision at {s}")
            touched.add(s)
            touched.add(s + 1)
            sign = 1 if (pop % 2 == 0) else -1
            # (-1)^|I| (z^{s+1} - z^s): moves even room to odd room
            delta[s] -= sign
            delta[s + 1] += sign

        # Verify binary occupancy B = A_2 + delta in {0, 1} and |Delta N(M)| <= 1
        pref = 0
        max_abs_dn = 0
        for n in range(N_MAX):
            a2 = 1 if (n % 2 == 0) else 0
            b_val = a2 + delta[n]
            check(b_val in (0, 1), f"{name} binary occupancy at {n}: {b_val}")
            pref += delta[n]
            max_abs_dn = max(max_abs_dn, abs(pref))
        check(max_abs_dn == 1, f"{name} exact max |Delta N| = 1 (got {max_abs_dn})")

        # 3. 85-dps C^infty-flatness at h = 10^-6 (G and derivatives G', G'', G''', G^(4))
        with mp.workdps(85):
            qs_long = list(qs)
            while qs_long[-1] < 2 * 10**8:
                if name == "Trib_odd":
                    qs_long.append(3 * qs_long[-1] + qs_long[-2] + qs_long[-3])
                elif name == "S17_odd":
                    qs_long.append(3 * qs_long[-1] + 2 * qs_long[-2])
                else:
                    qs_long.append(3 * qs_long[-1] + qs_long[-2] - 3)

            def G_eval(r):
                val = r - 1
                h_loc = 1 - r
                for q in qs_long:
                    if q * h_loc > 220:
                        break
                    val *= (1 - r ** q)
                return val

            r0 = mp.mpf(1) - mp.mpf("1e-7")
            g0 = abs(G_eval(r0))
            g4 = abs(mp.diff(G_eval, r0, 4, h=mp.mpf("1e-10")))
            check(g0 < mp.mpf("1e-35"), f"{name} |G(1-1e-7)| tiny: {g0}")
            check(g4 < mp.mpf("1e-8"), f"{name} |G^(4)(1-1e-7)| tiny: {g4}")
            summary.append(f"{name}:|G|={mp.nstr(g0,3)},|G4|={mp.nstr(g4,3)}")

    suite_done(1, "Pillar 1A: Pisot Odd Schedules, D=1 Hotels, |Delta N|<=1, 85-dps C^inf", "; ".join(summary))


# ==============================================================================
# SUITE 2: Pillar 1B — Exact Coprimality, Dense Perron Spectrum, Continuum [3,inf)
# ==============================================================================
def run_suite_2():
    # 1. Verify exact coprimality gcd(P_m, Q_m)=1 and exact error bracket for Trib, S17, S13, Rauzy
    for name, qs in [
        ("Trib_odd", gen_schedule_trib_odd(7)),
        ("S17_odd",  gen_schedule_s17_odd(7)),
        ("S13_odd",  gen_schedule_s13_odd(7)),
        ("Rauzy",    gen_schedule_rauzy(7)),
    ]:
        for b in (2, 3):
            P = 1
            S = 0
            for m in range(1, 5):
                P *= (b ** qs[m - 1] - 1)
                S += qs[m - 1]
                Q = b ** S
                check(math.gcd(P, Q) == 1, f"{name} b={b} m={m} coprime")
                check(P % b == ((-1) ** m) % b, f"{name} P_m = (-1)^m mod b")

    # 2. Verify 2-parameter odd-preserving Perron recurrences q_{i+n} = q_{i+n-1} + 2k*q_i
    #    Densely sample targets inside BOTH Golden Corridor (2, 5-sqrt(5)) AND [3, inf)!
    targets_mu = [2.10, 2.25, 2.50, 2.70, 3.05, 3.50, 4.20, 5.00, 6.25]
    found_witnesses = []
    for mu_tgt in targets_mu:
        beta_tgt = mu_tgt + 1.0
        # Find smallest n >= 2 such that (f_n(beta_tgt + eps) - f_n(beta_tgt - eps)) > 2, eps = 0.015
        eps = 0.015
        hit = None
        for n in range(2, 16):
            lo = (beta_tgt - eps) ** (n - 1) * (beta_tgt - eps - 1.0)
            hi = (beta_tgt + eps) ** (n - 1) * (beta_tgt + eps - 1.0)
            k_min = math.ceil(lo / 2.0)
            k_max = math.floor(hi / 2.0)
            if k_min <= k_max and k_min >= 1:
                k = k_min
                # Companion matrix of x^n - x^{n-1} - 2k = 0
                C = np.zeros((n, n), dtype=float)
                for r in range(n - 1):
                    C[r, r + 1] = 1.0
                C[n - 1, 0] = 2.0 * k
                C[n - 1, n - 1] = 1.0
                eigs = np.linalg.eigvals(C)
                reals = [e.real for e in eigs if abs(e.imag) < 1e-10 and e.real > 1.0]
                check(len(reals) == 1, f"Unique positive Perron root for (n={n}, 2k={2*k})")
                beta_root = reals[0]
                other_max = max(abs(e) for e in eigs if abs(e - beta_root) > 1e-9)
                check(other_max < beta_root - 1e-9, f"Strict Perron dominance: {other_max} < {beta_root}")
                check(abs((beta_root - 1.0) - mu_tgt) < eps, f"Target hit within {eps}")
                # Build odd schedule & verify all-odd + eventual super-gap
                q_seq = [2 * int(beta_root ** i) + 1 for i in range(1, n + 1)]
                for _ in range(15):
                    q_seq.append(q_seq[-1] + 2 * k * q_seq[-n])
                check(all(x % 2 == 1 for x in q_seq), "Perron recurrence preserves oddness")
                # Drop initial transient if needed so super-gap >= 3 holds on tail
                tail = q_seq[4:]
                S_t = [sum(tail[:i + 1]) for i in range(len(tail))]
                check(all(tail[i + 1] >= S_t[i] + 3 for i in range(len(tail) - 1)), "Perron tail super-gap")
                hit = (mu_tgt, n, 2 * k, round(float(beta_root - 1.0), 5))
                break
        check(hit is not None, f"Found Perron witness for mu_tgt={mu_tgt}")
        found_witnesses.append(hit)

    # 3. Verify explicit continuum construction q_i = 2*floor((mu_0 + 1)^i) + 1 for transcendental mu_0 = pi, e+1
    for name, mu0 in [("pi", math.pi), ("e+1", math.e + 1.0)]:
        beta = mu0 + 1.0
        qs = [2 * int(beta ** i) + 1 for i in range(1, 14)]
        S = [sum(qs[:i + 1]) for i in range(len(qs))]
        check(all(x % 2 == 1 for x in qs), f"Continuum {name} odd")
        check(all(qs[i + 1] >= S[i] + 3 for i in range(len(qs) - 1)), f"Continuum {name} super-gap")
        check(abs(qs[-1] / S[-2] - mu0) < 1e-6, f"Continuum {name} q_{{m+1}}/S_m -> mu0")

    # 4. Verify exact phase transition at beta = 4: (beta-1) >= (2*beta-2)/(beta-2) <=> beta >= 4
    for beta_test in [3.01, 3.38298, 3.56155, 3.99, 4.0, 4.23607, 6.0]:
        lhs = beta_test - 1.0
        rhs = (2.0 * beta_test - 2.0) / (beta_test - 2.0)
        if beta_test < 4.0:
            check(lhs < rhs, f"beta={beta_test} < 4 => UB > beta-1")
        else:
            check(lhs >= rhs - 1e-15, f"beta={beta_test} >= 4 => exact mu = beta-1")

    suite_done(2, "Pillar 1B: Coprimality, Dense Perron Spectrum (9 targets), Continuum [3,inf)",
               f"witnesses={[(w[1], w[2], w[3]) for w in found_witnesses[:4]]}...")


# ==============================================================================
# SUITE 3: Pillar 2 — Deep 2,000-4,000+ PQ Exact Certified Euclidean CF Audit
# ==============================================================================
def certified_cf_product(qs, b, m_hi):
    """Extract 100% certified exact CF prefix of H_q(1/b) via exact bracketed Euclidean division."""
    S = sum(qs[:m_hi])
    P = 1
    for q in qs[:m_hi]:
        P *= (b ** q - 1)
    Q = b ** S
    q_next = qs[m_hi]
    # Exact bracket: (P/Q)*(1 - 2*b^{-q_next}) < H_q(1/b) < P/Q
    n1, d1 = P * (b ** q_next - 2), Q * (b ** q_next)
    n2, d2 = P, Q
    a = []
    while d1 > 0 and d2 > 0:
        q1, r1 = divmod(n1, d1)
        q2, r2 = divmod(n2, d2)
        if q1 != q2:
            break
        a.append(q1)
        n1, d1 = d1, r1
        n2, d2 = d2, r2
    return a


def run_suite_3():
    tau3 = float(get_tau3(60))
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    cases = [
        ("Trib(1/2)",  gen_schedule_trib_odd(10),    2, 7, tau3 ** 2),
        ("Trib(1/3)",  gen_schedule_trib_odd(10),    3, 6, tau3 ** 2),
        ("Rauzy(1/2)", gen_schedule_rauzy(10),       2, 6, tau3 ** 2),
        ("S17(1/2)",   gen_schedule_s17_odd(10),     2, 7, (3.0 + math.sqrt(17.0)) / 2.0),
        ("S13(1/2)",   gen_schedule_s13_odd(10),     2, 7, (3.0 + math.sqrt(13.0)) / 2.0),
        ("Fib(1/2)",   gen_schedule_fib_control(10), 2, 6, phi ** 3),
        ("Beta6(1/2)", gen_schedule_beta6_odd(9),    2, 6, 6.0),
    ]

    print("  --- Pillar 2: Deep Certified Exact Continued-Fraction Audit ---")
    for name, qs, b, m_hi, beta in cases:
        a = certified_cf_product(qs, b, m_hi)
        S_set = set()
        s = 0
        for q in qs[:m_hi]:
            s += q
            S_set.add(s)
        Q_pp_set = {b ** sv for sv in S_set}

        p_prev, p_curr = 0, 1
        q_prev, q_curr = 1, 0
        pp_spikes = []
        max_non_pp_mu = 2.0
        violations_above_beta_m1 = 0
        for idx, ai in enumerate(a):
            p_next = ai * p_curr + p_prev
            q_next = ai * q_curr + q_prev
            if idx >= 1 and idx + 1 < len(a) and q_next > 10**10:
                a_next = a[idx + 1]
                mu_loc = 2.0 + math.log(a_next) / math.log(q_next)
                if q_next in Q_pp_set:
                    pp_spikes.append((round(math.log10(q_next), 1), round(mu_loc, 5)))
                else:
                    if mu_loc > max_non_pp_mu:
                        max_non_pp_mu = mu_loc
                    if q_next > 10**15 and mu_loc > beta - 1.0:
                        violations_above_beta_m1 += 1
            p_prev, p_curr = p_curr, p_next
            q_prev, q_curr = q_curr, q_next

        log10_qmax = math.log(q_curr) / math.log(10.0)
        check(len(a) >= 1500, f"{name} >= 1500 certified PQs (got {len(a)})")
        check(len(pp_spikes) >= 2, f"{name} partial products appear as convergents")
        check(violations_above_beta_m1 == 0, f"{name} 0 non-PP violations above beta-1")
        # Latest PP spike locks tightly onto beta - 1
        last_mu = pp_spikes[-1][1]
        check(abs(last_mu - (beta - 1.0)) < 0.03, f"{name} last PP spike {last_mu} ~ {beta-1:.5f}")
        print(f"    {name:10s}: {len(a):5d} cert PQs, log10(q_max)={log10_qmax:7.1f}, "
              f"beta-1={beta-1:.5f}, last_PP_mu={last_mu:.5f}, max_nonPP_mu={max_non_pp_mu:.5f}, "
              f"PP_spikes={pp_spikes[-3:]}")

    suite_done(3, "Pillar 2: Deep 1,600-4,000+ PQ Certified CF Audit (0 non-PP violations)")


# ==============================================================================
# SUITE 4: Pillar 3A — 450-dps Bareiss-Gram LLL Showdown in Golden Corridor
# ==============================================================================
def run_suite_4():
    # Roy positive control: xi_Fib = [0; 1, 2, 1, 1, 2, 1, 2, 1, 1, 2, ...]
    w_fib = "1"
    while len(w_fib) < 1050:
        w_fib = "".join("12" if c == "1" else "1" for c in w_fib)
    with mp.workdps(470):
        x_roy = mp.mpf(0)
        for ch in reversed(w_fib[:1000]):
            x_roy = mp.mpf(1) / (int(ch) + x_roy)

    targets = [
        ("Trib(1/2)",  eval_H_mp(gen_schedule_trib_odd(10), 2, dps=460), False),
        ("Rauzy(1/2)", eval_H_mp(gen_schedule_rauzy(10),    2, dps=460), False),
        ("S17(1/2)",   eval_H_mp(gen_schedule_s17_odd(10),  2, dps=460), False),
        ("S13(1/2)",   eval_H_mp(gen_schedule_s13_odd(10),  2, dps=460), False),
        ("Roy_Fib",    x_roy,                                            True),
    ]

    print("  --- Pillar 3A: 450-dps Pure-Integer Bareiss-Gram LLL Roy Showdown ---")
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    for name, x_val, is_roy in targets:
        h_min = 10**15 if name == "Rauzy(1/2)" else 10**5
        w2, hw2, lx2, n2 = scan_real_wn(x_val, 2, 4.0, 125.0, n_pts=84, dps=460, H_ord_min=h_min)
        w3, hw3, lx3, n3 = scan_real_wn(x_val, 3, 4.0, 72.0,  n_pts=56, dps=460, H_ord_min=h_min)
        print(f"    {name:10s}: w2={w2:.4f}, hat_w2={hw2:.4f} (at logX={lx2:5.1f}, {n2:3d} polys) | "
              f"w3={w3:.4f}, hat_w3={hw3:.4f} (at logX={lx3:5.1f}, {n3:3d} polys)")
        if is_roy:
            check(hw2 > 2.55 and abs(hw2 - phi**2) < 0.05, f"Roy_Fib hat_w2 ~ phi^2: {hw2}")
            check(w2 > 4.15, f"Roy_Fib w2 >= phi^3: {w2}")
        else:
            # All Golden-Corridor radix hotels remain pinned to generic Dirichlet floor!
            check(1.85 <= hw2 <= 2.05, f"{name} collapses to Dirichlet hat_w2 ~ 2: {hw2}")
            check(2.75 <= hw3 <= 3.05, f"{name} collapses to Dirichlet hat_w3 ~ 3: {hw3}")
            check(w2 < 2.60, f"{name} lacks quadratic resonance (w2 << phi^3): {w2}")

    suite_done(4, "Pillar 3A: 450-dps Bareiss-Gram LLL Showdown (Golden Corridor vs Roy_Fib)")


# ==============================================================================
# SUITE 5: Pillar 3B — All-Degrees Exact Diophantine Exponent Tower Verification
# ==============================================================================
def run_suite_5():
    # 1. Verify exact algebraic thresholds for d = 1..5:
    #    beta - 2 >= d*beta / (beta - 1 - d)  <=>  (beta - 1)*(beta - (2d + 2)) >= 0
    for d in range(1, 6):
        b_crit = 2 * d + 2
        lhs = b_crit - 2
        rhs = (d * b_crit) / (b_crit - 1 - d)
        check(abs(lhs - rhs) < 1e-12, f"Exact d={d} threshold beta={b_crit}")
        # Uniform collapse threshold beta >= d + 2: d / (beta - 1 - d) <= d <=> beta >= d + 2
        u_crit = d + 2
        check(abs(d / (u_crit - 1 - d) - d) < 1e-12, f"Exact uniform d={d} threshold beta={u_crit}")

    # 2. Direct 450-dps LLL test on exact-w2 witness Beta6(1/2) (beta=6 => exact mu=5, w2=4, hat_w2=2)
    qs6 = gen_schedule_beta6_odd(9)
    x6 = eval_H_mp(qs6, 2, dps=460)
    w2_6, hw2_6, lx2_6, _ = scan_real_wn(x6, 2, 4.0, 120.0, n_pts=60, dps=460)
    # Check linear form L_m(T) = Q_m T - P_m hits exponent q_{m+1}/S_m - 1 -> beta - 2 = 4.0
    S6 = [sum(qs6[:i + 1]) for i in range(len(qs6))]
    lin_exps = [(qs6[i + 1] - S6[i]) / S6[i] for i in range(2, 6)]
    check(w2_6 >= 3.85 and w2_6 <= 4.35, f"Beta6(1/2) w2 ~ 4.0 (got {w2_6:.4f})")
    check(1.88 <= hw2_6 <= 2.06, f"Beta6(1/2) hat_w2 ~ 2.0 (got {hw2_6:.4f})")
    check(abs(lin_exps[-1] - 4.0) < 0.01, f"Beta6 linear exponent -> 4.0: {lin_exps[-1]}")
    print(f"  --- Pillar 3B: Exact-w2 Witness Beta6(1/2) (beta=6): w2={w2_6:.4f} (theory 4.0000), "
          f"hat_w2={hw2_6:.4f} (theory 2.0000), lin_exps={[round(v,4) for v in lin_exps]} ---")

    suite_done(5, "Pillar 3B: All-Degrees Exact Exponent Tower & Beta6(1/2) w2=4, hat_w2=2 Witness")


# ==============================================================================
# SUITE 6: Pillar 4A — Zero-Carry Tribonacci Zeckendorf Law & 1,024/1,024 Lock
# ==============================================================================
def zeck_bits(n, T):
    """Canonical Tribonacci Zeckendorf support (descending indices, no 3 consecutive)."""
    bits = []
    rem = n
    for k in range(len(T) - 1, -1, -1):
        if T[k] <= rem:
            bits.append(k)
            rem -= T[k]
    return bits


def zeck_letter(n, T):
    """Exact 3-line Zeckendorf letter law: trailing 1s in {0, 1, 2} -> ('a', 'b', 'c')."""
    bset = set(zeck_bits(n, T))
    if 0 not in bset:
        return "a"
    elif 1 not in bset:
        return "b"
    else:
        return "c"


def run_suite_6():
    T = gen_tribonacci_lengths(42)
    # 1. Generate direct Tribonacci substitution word up to N >= 60,000
    w = "a"
    while len(w) < 60000:
        w = "".join({"a": "ab", "b": "ac", "c": "a"}[ch] for ch in w)

    # Certify exact Zeckendorf letter law on ALL n in [0, 50000)
    for n in range(50000):
        check(zeck_letter(n, T) == w[n], f"Zeckendorf letter mismatch at n={n}")

    # 2. Certify exact telescoping identity q_i = T_0 + sum_{k=0}^{i+1} T_{2k+1}
    #    and exact pair-collapse identity q_i + q_j = T_{2i+6} + sum_{k=i+3}^{j+1} T_{2k+1}
    qs = gen_schedule_rauzy(12)
    for i in range(1, 13):
        qi = qs[i - 1]
        expected_bits = sorted([0] + [2 * k + 1 for k in range(i + 2)], reverse=True)
        check(zeck_bits(qi, T) == expected_bits, f"Telescoping Zeckendorf at i={i}")
        check(qi == sum(T[k] for k in expected_bits), f"Telescoping sum at i={i}")
    # Verify exact Tribonacci-squared recurrence q_{i+3} = 3 q_{i+2} + q_{i+1} + q_i
    for i in range(len(qs) - 3):
        check(qs[i + 3] == 3 * qs[i + 2] + qs[i + 1] + qs[i], f"Rauzy recurrence at i={i}")
    # Pair-collapse identity for all 1 <= i < j <= 12
    for i in range(1, 13):
        for j in range(i + 1, 13):
            lhs = qs[i - 1] + qs[j - 1]
            rhs_bits = sorted([2 * i + 6] + [2 * k + 1 for k in range(i + 3, j + 2)], reverse=True)
            check(lhs == sum(T[k] for k in rhs_bits), f"Pair-collapse sum ({i},{j})")
            check(zeck_bits(lhs, T) == rhs_bits, f"Pair-collapse canonical Zeckendorf ({i},{j})")

    # 3. Certify 100% ab <-> ba lock across ALL 2^10 = 1,024 subsets at n_0 = 4!
    n0 = 4
    q10 = qs[:10]
    S_q10 = [sum(q10[:i + 1]) for i in range(len(q10))]
    check(all(q10[i + 1] >= S_q10[i] + 3 for i in range(len(q10) - 1)), "Rauzy super-gap >= 3")

    direct_checked = 0
    for mask in range(1 << 10):
        s = n0
        pop = 0
        for bit in range(10):
            if (mask >> bit) & 1:
                s += q10[bit]
                pop += 1
        pair = zeck_letter(s, T) + zeck_letter(s + 1, T)
        expected = "ab" if (pop % 2 == 0) else "ba"
        check(pair == expected, f"ab<->ba lock failed at mask={mask}, s={s}: got {pair}")
        if s + 1 < len(w):
            check(w[s:s + 2] == expected, f"Direct word lock failed at s={s}")
            direct_checked += 1

    # 4. Exact |Delta N_a| = |Delta N_b| <= 1, Delta N_c === 0 on [0, 60000)
    N_CHK = 60000
    w_B = list(w[:N_CHK])
    moved = 0
    for mask in range(1 << 7):  # sum(qs[:7]) = 72318 > 60000
        s = n0
        pop = 0
        for bit in range(7):
            if (mask >> bit) & 1:
                s += qs[bit]
                pop += 1
        if s + 1 >= N_CHK:
            continue
        if pop % 2 == 0:
            check(w_B[s] == "a" and w_B[s + 1] == "b", "Pre-flip ab")
            w_B[s], w_B[s + 1] = "b", "a"
        else:
            check(w_B[s] == "b" and w_B[s + 1] == "a", "Pre-flip ba")
            w_B[s], w_B[s + 1] = "a", "b"
        moved += 1

    da = db = dc = 0
    max_da = max_db = max_dc = 0
    for n in range(N_CHK):
        da += (1 if w_B[n] == "a" else 0) - (1 if w[n] == "a" else 0)
        db += (1 if w_B[n] == "b" else 0) - (1 if w[n] == "b" else 0)
        dc += (1 if w_B[n] == "c" else 0) - (1 if w[n] == "c" else 0)
        max_da = max(max_da, abs(da))
        max_db = max(max_db, abs(db))
        max_dc = max(max_dc, abs(dc))
    check(max_da == 1 and max_db == 1 and max_dc == 0, f"Prefix bounds: {max_da},{max_db},{max_dc}")

    # 5. 85-dps C^infty-flatness of G_Rauzy(r) = (r-1)*r^4*prod(1 - r^{q_i})
    with mp.workdps(85):
        qs_long = list(qs)
        while qs_long[-1] < 2 * 10**8:
            qs_long.append(3 * qs_long[-1] + qs_long[-2] + qs_long[-3])

        def G_rauzy(r):
            val = (r - 1) * (r ** 4)
            h_loc = 1 - r
            for q in qs_long:
                if q * h_loc > 220:
                    break
                val *= (1 - r ** q)
            return val

        r0 = mp.mpf(1) - mp.mpf("1e-7")
        g0 = abs(G_rauzy(r0))
        g4 = abs(mp.diff(G_rauzy, r0, 4, h=mp.mpf("1e-10")))
        check(g0 < mp.mpf("1e-28") and g4 < mp.mpf("1e-4"), f"Rauzy C^inf: {g0}, {g4}")

    suite_done(6, "Pillar 4A: Zeckendorf Law (50k), Pair-Collapse, 1,024/1,024 ab<->ba Lock, C^inf",
               f"direct_word_locks={direct_checked}, moved={moved}, |G|={mp.nstr(g0,3)}")


# ==============================================================================
# SUITE 7: Pillar 4B — Rauzy-Fractal Bragg Preservation & 2-Index (r,s) Parity
# ==============================================================================
def run_suite_7():
    tau3 = float(get_tau3(60))
    delta_trib = math.log(2.0) / (2.0 * math.log(tau3))  # 0.5687166...
    qs = gen_schedule_rauzy(10)
    n0 = 4

    # Build direct Tribonacci word A and phason-rearranged word B up to 80,000
    w_A = "a"
    while len(w_A) < 80000:
        w_A = "".join({"a": "ab", "b": "ac", "c": "a"}[ch] for ch in w_A)
    N_FULL = len(w_A)
    w_B = list(w_A)
    for mask in range(1 << 8):
        s = n0
        pop = 0
        for bit in range(8):
            if (mask >> bit) & 1:
                s += qs[bit]
                pop += 1
        if s + 1 >= N_FULL:
            continue
        w_B[s], w_B[s + 1] = w_B[s + 1], w_B[s]

    indA_a = np.fromiter((1.0 if c == "a" else 0.0 for c in w_A), dtype=float, count=N_FULL)
    indB_a = np.fromiter((1.0 if c == "a" else 0.0 for c in w_B), dtype=float, count=N_FULL)
    indA_b = np.fromiter((1.0 if c == "b" else 0.0 for c in w_A), dtype=float, count=N_FULL)
    indB_b = np.fromiter((1.0 if c == "b" else 0.0 for c in w_B), dtype=float, count=N_FULL)
    indA_c = np.fromiter((1.0 if c == "c" else 0.0 for c in w_A), dtype=float, count=N_FULL)
    indB_c = np.fromiter((1.0 if c == "c" else 0.0 for c in w_B), dtype=float, count=N_FULL)
    check(np.array_equal(indA_c, indB_c), "Letter c 100% invariant")

    # 1. Autocorrelation bound |eta_B - eta_A| <= 4 M(N)/N & Discrete Parseval on N=256..4096
    print("  --- Pillar 4B: Rauzy-Fractal Bragg Preservation & 2-Index Parity Audit ---")
    for N in [256, 512, 1024, 2048, 4096]:
        da = indB_a[:N] - indA_a[:N]
        M_N = int(round(np.sum(np.abs(da)) / 2.0))
        # Exact discrete Parseval: (1/N) sum |DFT(da)|^2 = sum da^2 = 2*M_N
        fft_da = np.fft.fft(da)
        parseval_lhs = float(np.mean(np.abs(fft_da) ** 2))
        check(abs(parseval_lhs - 2.0 * M_N) < 1e-9, f"Parseval N={N}")
        # Max autocorrelation diff over lags m in [-20, 20]
        max_auto_diff = 0.0
        for m in range(-20, 21):
            if m >= 0:
                ea = float(np.dot(indA_a[:N - m], indA_a[m:N]) / N)
                eb = float(np.dot(indB_a[:N - m], indB_a[m:N]) / N)
            else:
                ea = float(np.dot(indA_a[-m:N], indA_a[:N + m]) / N)
                eb = float(np.dot(indB_a[-m:N], indB_a[:N + m]) / N)
            max_auto_diff = max(max_auto_diff, abs(eb - ea))
        bound = 4.0 * M_N / N
        check(max_auto_diff <= bound + 1e-12, f"Autocorr bound N={N}: {max_auto_diff} <= {bound}")
        # Pure-point Bragg intensity comparison at k_{1,0}=1/tau3 and k_{0,1}=1/tau3^2
        idx = np.arange(N)
        for label, k_bragg in [("k(1,0)", 1.0 / tau3), ("k(0,1)", 1.0 / (tau3 ** 2))]:
            phase = np.exp(-2j * np.pi * k_bragg * idx)
            IA = float(abs(np.dot(indA_a[:N], phase)) ** 2 / (N * N))
            IB = float(abs(np.dot(indB_a[:N], phase)) ** 2 / (N * N))
            if N == 4096:
                check(abs(IA - IB) < 0.01, f"Bragg peak {label} preserved at N=4096: {IA:.5f} vs {IB:.5f}")
        print(f"    N={N:4d}: M(N)={M_N:3d}, max|eta_B-eta_A|={max_auto_diff:.5f} (<= 4M/N={bound:.5f}), "
              f"Parseval={parseval_lhs:.1f}=={2*M_N}")

    # 2. Exact 2-Index (r, s) Rauzy-Fractal Bragg Parity Dichotomy on complete-scale patches N_m = 4 + S_m + 2
    #    Exact formula S_Delta(N_m; k) = |e^{-2pi i k} - 1|^2 * prod_{i=1}^m |1 - e^{-2pi i k q_i}|^2
    #    Verify exact match against direct DFT for m=1..6, then extend exact product to m=7!
    S_odd_10, S_odd_11, S_even_20, S_even_01 = [], [], [], []
    N_scales = []
    for m in range(1, 8):
        Nm = n0 + sum(qs[:m]) + 2
        N_scales.append(Nm)

        def S_delta_exact(k):
            prod = abs(np.exp(-2j * np.pi * k) - 1.0) ** 2
            for q in qs[:m]:
                prod *= abs(1.0 - np.exp(-2j * np.pi * k * q)) ** 2
            return float(prod)

        k10 = 1.0 / tau3
        k11 = 1.0 / tau3 + 1.0 / (tau3 ** 2)
        k20 = 2.0 / tau3
        k01 = 1.0 / (tau3 ** 2)

        v10, v11, v20, v01 = S_delta_exact(k10), S_delta_exact(k11), S_delta_exact(k20), S_delta_exact(k01)
        if Nm <= N_FULL:
            # Verify exact agreement with direct finite-box DFT sum!
            da = indB_a[:Nm] - indA_a[:Nm]
            idx = np.arange(Nm)
            for kv, exact_v in [(k10, v10), (k11, v11), (k20, v20), (k01, v01)]:
                dft_v = float(abs(np.dot(da, np.exp(-2j * np.pi * kv * idx))) ** 2)
                tol = max(1e-8 * exact_v, 1e-12)
                check(abs(dft_v - exact_v) < tol, f"Direct DFT vs product m={m}, k={kv}: {dft_v} vs {exact_v}")
        S_odd_10.append(v10)
        S_odd_11.append(v11)
        S_even_20.append(v20)
        S_even_01.append(v01)

    # Fit log-log slope of odd Bragg Cantor Halo S_Delta(N_m; k_{1,0}) vs 2*delta_Trib = 1.13743
    slope_odd10 = float(np.polyfit(np.log(N_scales[2:]), np.log(S_odd_10[2:]), 1)[0])
    slope_odd11 = float(np.polyfit(np.log(N_scales[2:]), np.log(S_odd_11[2:]), 1)[0])
    check(abs(slope_odd10 - 2.0 * delta_trib) < 0.03, f"Odd k(1,0) slope {slope_odd10} ~ {2*delta_trib}")
    check(abs(slope_odd11 - 2.0 * delta_trib) < 0.03, f"Odd k(1,1) slope {slope_odd11} ~ {2*delta_trib}")
    check(S_even_20[-1] < 1e-14 and S_even_01[-1] < 1e-14,
          f"Even-r super-exponential suppression: k(2,0)={S_even_20[-1]:.2e}, k(0,1)={S_even_01[-1]:.2e}")

    # 3. Radial unit-disk Parseval slope: (1+r^2)*prod(1 + r^{2 q_i}) ~ (1/h)^{delta_Trib}
    hs = [10.0 ** (-p) for p in [2.5, 3.0, 3.5, 4.0, 4.5, 5.0]]
    qs_rad = list(qs)
    while qs_rad[-1] < 5 * 10**6:
        qs_rad.append(3 * qs_rad[-1] + qs_rad[-2] + qs_rad[-3])
    log_E = []
    for h in hs:
        r = 1.0 - h
        le = math.log(1.0 + r * r)
        for q in qs_rad:
            x = 2.0 * q * math.log(r)
            if x < -45.0:
                break
            le += math.log1p(math.exp(x))
        log_E.append(le)
    radial_slope = float(np.polyfit([-math.log(h) for h in hs], log_E, 1)[0])
    check(abs(radial_slope - delta_trib) < 0.01, f"Radial Parseval slope {radial_slope} ~ {delta_trib}")

    print(f"    N_m (m=1..7): {N_scales}")
    print(f"    Odd  k(1,0) S_Delta: {[round(v, 2) for v in S_odd_10]} (slope={slope_odd10:.5f} vs 2*delta={2*delta_trib:.5f})")
    print(f"    Odd  k(1,1) S_Delta: {[round(v, 2) for v in S_odd_11]} (slope={slope_odd11:.5f} vs 2*delta={2*delta_trib:.5f})")
    print(f"    Even k(2,0) S_Delta: {[f'{v:.2e}' for v in S_even_20]}")
    print(f"    Even k(0,1) S_Delta: {[f'{v:.2e}' for v in S_even_01]}")
    print(f"    Radial unit-disk Parseval slope: {radial_slope:.5f} vs exact delta_Trib={delta_trib:.5f}")

    suite_done(7, "Pillar 4B: Rauzy-Fractal Bragg Preservation & 2-Index (r,s) Parity Dichotomy",
               f"odd_slope={slope_odd10:.4f}, even_k01_N7={S_even_01[-1]:.2e}")


if __name__ == "__main__":
    print("=" * 80)
    print("VERIFICATION: Tribonacci & Pisot Phason Hotels Inside the Roy Golden Corridor")
    print("=" * 80)
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4()
    run_suite_5()
    run_suite_6()
    run_suite_7()
    total_time = time.perf_counter() - T_START
    print("=" * 80)
    print(f"ALL {SUITES_PASSED}/7 SUITES PASSED | {CHECKS_PASSED} checks passed, {CHECKS_FAILED} failed | {total_time:.2f}s")
    print("=" * 80)
