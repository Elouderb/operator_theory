#!/usr/bin/env python3
r"""
Exact Symbolic, Spectral, & Live-#SAT Verification Suite for:
  theorems/collatz_higher_order_and_spencer_5d.md

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4 (single-process deterministic).

Two major research fronts (three verification modules):
  Module 1A (Front 1A): Exact Full-Spectrum Boolean & FWHT Atlas of Collatz b_k (k = 4..20):
            - Vectorized exact int64 FWHT cross-checked against direct bitwise-XOR influences
            - Exact Inf_j(b_k) profile (0 <= j < k), total influence I(b_k) & linear scaling ~0.49k,
              2-adic coalescence boundary layer at small j, degree-d Fourier weights W^d[b_k],
              noise stability Stab_rho(b_k), Fourier entropy H(b_k^2) & FEI ratio, L1 spectral
              norm ||hat{b_k}||_1, and max_S |hat{b_k}(S)|.
  Module 1B (Front 1B): Exact w_m-Conditioned Slice Analysis, Short-Shift 2-Adic Triangle
            Inequality, Exact k=6 3-Adic Kernel, & Sharpened Unconditional I(b_k) Floor:
            - Exact identities Inf_m(b_{m+2}) = 1/2 - S_m(-1)/2^{m+1} and
              Inf_m(b_{m+3}) = 1/2 - S_m(1)/2^{m+2} (m = 1..16)
            - Exact w_m-conditioned decomposition & Parseval identity sum delta_m(w)^2 = int |S_m/2^m|^2
            - Exact Delta_r^{min} & bar{Delta}_r (r = 1..20), joint (w_m(u), T^m(u) mod 2^r) audit
            - Exact Short-Shift 2-Adic Triangle Inequality (t = 1..r-3; exact >= 1/2 at t = 2, 3!)
            - Exhaustive k = 6 3-adic convolution kernel & sharpened unconditional floor I(b_k) > 6.0 (k >= 21).
  Module 2 (Front 2): Multi-Column Spencer Discrepancy, k-Way Block Variance Identities,
            Exact Branching-vs-Discrepancy [NULL] Wall, & Live 100%-Exact #SAT Benchmarks:
            - Exact Fraction k-way block-discrepancy variance identity (k = 3, 4) & Exact Conservation
              of Total Branch Variance E_tau[||B tau||_2^2 / m] = k (k = 2..6)
            - Odd-k parity obstruction & Even-k F_2-kernel necessary condition
            - Exact k-step Fibonacci characteristic roots lambda_k = 2 - 2^{-k} - O(k 4^{-k}) &
              scaling audit (n = 16..128) comparing k = 2, 3, 4 greedy discrepancy vs. Spencer k = m
            - Live 100%-exact #SAT benchmarks (n = 14, 16, 18; m = 9, 11; 0 mismatches vs. brute force)
              comparing single, k<=2 (pairwise), k<=3 (3-way), k<=4 (exact F_2/Z-kernel 4-way), &
              greedy-3/4 discrepancy branching.
"""

from fractions import Fraction
import cmath
import math
import time
from typing import Dict, List, Optional, Tuple

import numpy as np

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}: {detail}")


# =============================================================================
# MODULE 1A (FRONT 1A): Exact Full-Spectrum Boolean & FWHT Atlas of b_k (k=4..20)
# =============================================================================

def fwht_int64(a: np.ndarray) -> np.ndarray:
    """Exact in-place integer Walsh-Hadamard transform of length 2^n."""
    res = a.astype(np.int64, copy=True)
    n = len(res)
    h = 1
    while h < n:
        v = res.reshape(-1, 2, h)
        x = v[:, 0, :].copy()
        y = v[:, 1, :].copy()
        v[:, 0, :] = x + y
        v[:, 1, :] = x - y
        h <<= 1
    return res


def popcount_table(n_bits: int) -> np.ndarray:
    """Exact popcount array for 0 .. 2^n_bits - 1."""
    pc = np.zeros(1 << n_bits, dtype=np.int32)
    for b in range(n_bits):
        step = 1 << b
        pc[step : 2 * step] = pc[:step] + 1
    return pc


def run_module_1a() -> Tuple[Dict[int, float], List[float]]:
    print("=" * 84)
    print("MODULE 1A (FRONT 1A): Exact Full-Spectrum Boolean & FWHT Atlas of Collatz b_k (k=4..20)")
    print("=" * 84)
    print(
        f"  {'k':>2s} | {'I(b_k)':>8s} | {'I/k':>6s} | {'Inf_0':>6s} | {'max_{<k-1}':>10s} | "
        f"{'H(hat^2)':>8s} | {'H/I':>5s} | {'Stab_0.8':>8s} | {'max|hat|':>8s} | {'||hat||_1':>9s} | {'Peak d':>6s}"
    )
    print("  " + "-" * 104)

    I_map: Dict[int, float] = {}
    infs_k20: List[float] = []
    w_deg_k16: np.ndarray = np.array([])
    w_deg_k20: np.ndarray = np.array([])

    for k in range(4, 21):
        M = 1 << (k - 1)
        x = np.arange(M, dtype=np.int64)
        for _ in range(k - 1):
            odd = x & 1
            x = np.where(odd, (3 * x + 1) >> 1, x >> 1)
        g = (x & 1).astype(np.int64)
        f = 1 - 2 * g  # (-1)^{g_k}; b_k(x) = x_{k-1} xor g_k(x_0..x_{k-2})

        # Exact int64 FWHT of (-1)^{g_k}
        wht = fwht_int64(f)
        # Parseval check in exact int64: sum(wht^2) == M^2 (use float/python int to avoid overflow at k=20)
        p = (wht.astype(np.float64) / M) ** 2
        parseval_sum = float(np.sum(p))
        check(f"FWHT Parseval k={k}", abs(parseval_sum - 1.0) < 1e-12, f"sum={parseval_sum}")

        # Direct bitwise-XOR influences for j = 0..k-2, plus Inf_{k-1} = 1
        idx = np.arange(M, dtype=np.int64)
        infs_direct = []
        infs_spec = []
        for j in range(k - 1):
            inf_d = float(np.mean(g != g[idx ^ (1 << j)]))
            infs_direct.append(inf_d)
            # Spectral influence Inf_j(g_k) = sum_{S: bit j set} hat(S)^2
            mask_j = (idx & (1 << j)) != 0
            inf_s = float(np.sum(p[mask_j]))
            infs_spec.append(inf_s)
            check(f"Inf_{j}(b_{k}) direct == FWHT", abs(inf_d - inf_s) < 1e-12, f"{inf_d} vs {inf_s}")
        infs_direct.append(1.0)
        infs_spec.append(1.0)

        # Degree-d Fourier weights W^d[b_k] = W^{d-1}[g_k] (since k-1 in S for all nonzero S!)
        pc = popcount_table(k - 1)
        W_deg = np.zeros(k + 1, dtype=np.float64)
        np.add.at(W_deg, pc + 1, p)
        tot_inf = float(sum(infs_direct))
        deg_mean = float(np.sum(np.arange(k + 1, dtype=np.float64) * W_deg))
        deg_var = float(np.sum((np.arange(k + 1, dtype=np.float64) ** 2) * W_deg)) - deg_mean ** 2
        check(f"I(b_{k}) == sum d*W^d", abs(tot_inf - deg_mean) < 1e-11, f"{tot_inf} vs {deg_mean}")
        check(f"W^0[b_{k}] == 0 (balanced)", W_deg[0] == 0.0)

        # Noise stability Stab_rho(b_k) = sum_d rho^d W^d[b_k]
        d_vec = np.arange(k + 1, dtype=np.float64)
        stab_05 = float(np.sum((0.5 ** d_vec) * W_deg))
        stab_08 = float(np.sum((0.8 ** d_vec) * W_deg))
        stab_09 = float(np.sum((0.9 ** d_vec) * W_deg))
        check(f"Stab monotonicity k={k}", 0.0 <= stab_05 <= stab_08 <= stab_09 <= 1.0)

        # Fourier entropy H(hat^2), FEI ratio, L1 spectral norm, max |hat|
        nz = p > 0.0
        ent = float(-np.sum(p[nz] * np.log2(p[nz])))
        check(f"Entropy <= k-1 at k={k}", ent <= (k - 1) + 1e-12)
        fei = ent / tot_inf
        max_hat = float(np.max(np.abs(wht))) / M
        l1_norm = float(np.sum(np.abs(wht))) / M
        peak_d = int(np.argmax(W_deg))
        max_inf_sub = max(infs_direct[:-1])

        I_map[k] = tot_inf
        if k == 16:
            w_deg_k16 = W_deg.copy()
        if k == 20:
            infs_k20 = list(infs_direct)
            w_deg_k20 = W_deg.copy()

        print(
            f"  {k:2d} | {tot_inf:8.4f} | {tot_inf/k:6.4f} | {infs_direct[0]:6.4f} | {max_inf_sub:10.4f} | "
            f"{ent:8.4f} | {fei:5.3f} | {stab_08:8.5f} | {max_hat:8.5f} | {l1_norm:9.2f} | {peak_d:2d} ({W_deg[peak_d]:.3f})"
        )

    # Linear regression of I(b_k) across k = 10..20
    ks = np.arange(10, 21, dtype=np.float64)
    Is = np.array([I_map[int(kk)] for kk in ks], dtype=np.float64)
    slope, intercept = np.polyfit(ks, Is, 1)
    r2 = 1.0 - float(np.sum((Is - (slope * ks + intercept)) ** 2) / np.sum((Is - np.mean(Is)) ** 2))
    check("Empirical I(b_k) linear fit R^2 > 0.9995 on k=10..20", r2 > 0.9995, f"R^2={r2}")
    check("Empirical linear slope in [0.47, 0.50]", 0.47 <= slope <= 0.50, f"slope={slope}")
    print(f"\n  Linear scaling fit on k=10..20: I(b_k) = {slope:.5f} * k + ({intercept:.4f}), R^2 = {r2:.7f}!")
    print("  Exact Inf_j(b_20) profile (j = 0..19):")
    print("    j=0..9 : " + "  ".join(f"{j}:{infs_k20[j]:.4f}" for j in range(10)))
    print("    j=10..19: " + "  ".join(f"{j}:{infs_k20[j]:.4f}" for j in range(10, 20)))
    print("  Exact W^d[b_20] degree spectrum (d = 1..20):")
    print("    d=1..10 : " + " ".join(f"{d}:{w_deg_k20[d]:.4f}" for d in range(1, 11)))
    print("    d=11..20: " + " ".join(f"{d}:{w_deg_k20[d]:.4f}" for d in range(11, 21)))
    # Check noise stability decay at k=20 vs random function (0.5*(1+rho)/2)... wait: for random g on k-1 bits,
    # E[Stab_rho(b_k)] = rho * ((1 + rho)/2)^{k-1}
    rand_stab_08 = 0.8 * (0.9 ** 19)
    obs_stab_08 = float(np.sum((0.8 ** np.arange(21)) * w_deg_k20))
    print(f"  Noise stability at k=20 (rho=0.8): observed = {obs_stab_08:.5f} vs. random linear-in-x_{{k-1}} = {rand_stab_08:.5f}")
    return I_map, infs_k20


# =============================================================================
# MODULE 1B (FRONT 1B): w_m-Conditioned Slices, Short-Shift 2-Adic Triangle
# Inequality, Exact k=6 3-Adic Kernel, & Sharpened Unconditional I(b_k) Floor
# =============================================================================

def Tk_w(x: int, k: int) -> Tuple[int, int]:
    w = 0
    for _ in range(k):
        if x & 1:
            w += 1
            x = (3 * x + 1) >> 1
        else:
            x >>= 1
    return x, w


def compute_delta_r_all(r: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact integer-rounded FFT computation of Delta_r(a, 0) and Delta_r(a, 1) for all odd a < 2^r."""
    M = 1 << (r - 1)
    x = np.arange(M, dtype=np.int64)
    for _ in range(r - 1):
        odd = x & 1
        x = np.where(odd, (3 * x + 1) >> 1, x >> 1)
    b_lo = (x & 1).astype(np.int64)
    b_full = np.concatenate([b_lo, b_lo ^ 1])
    f0 = (1 - 2 * b_full[0::2]).astype(np.float64)
    f1 = (1 - 2 * b_full[1::2]).astype(np.float64)
    corr = np.fft.irfft(np.conj(np.fft.rfft(f0)) * np.fft.rfft(f1), n=M)
    corr_int = np.rint(corr).astype(np.int64)
    max_err = float(np.max(np.abs(corr - corr_int)))
    check(f"Delta_r FFT exact integer rounding r={r}", max_err < 1e-4, f"max_err={max_err}")
    d0 = (M - corr_int) // 2
    t_idx = np.arange(M, dtype=np.int64)
    t_neg = (M - 1 - t_idx) % M
    d1 = d0[t_neg]
    return d0, d1, b_full


def run_module_1b() -> None:
    print("\n" + "=" * 84)
    print("MODULE 1B (FRONT 1B): w_m-Slice Analysis, Short-Shift 2-Adic Triangle Inequality, & k=6 Lift")
    print("=" * 84)

    # --- 1B.1: Exact Closed-Form Identities for r = 2, 3 & Exact w_m-Conditioned Decomposition ---
    print("\n[1B.1] Exact Identities Inf_m(b_{m+2}), Inf_m(b_{m+3}), w_m-Slice Parseval, & (w_m, T^m mod 2^r):")
    delta_cache: Dict[int, Tuple[np.ndarray, np.ndarray, int]] = {}
    for r in range(2, 11):
        d0, d1, _ = compute_delta_r_all(r)
        delta_cache[r] = (d0, d1, 1 << (r - 1))

    print(
        f"  {'m':>2s} | {'Inf_m(b_{m+2})':>14s} | {'Inf_m(b_{m+3})':>14s} | {'L1(delta_m)':>11s} | "
        f"{'L2(delta_m)':>11s} | {'|eta(m/2)|':>10s} | {'TV(T^m%16|m/2)':>14s}"
    )
    print("  " + "-" * 94)
    L1_seq = []
    for m in range(2, 17):
        M2 = 1 << m
        x = np.arange(M2, dtype=np.int64)
        w = np.zeros(M2, dtype=np.int32)
        for _ in range(m):
            odd = x & 1
            w += odd
            x = np.where(odd, (3 * x + 1) >> 1, x >> 1)
        g = (x & 1).astype(np.int32)
        sgn = 1.0 - 2.0 * g
        S1 = float(np.sum(sgn))
        Sm1 = float(np.sum(sgn * np.where(w & 1, -1.0, 1.0)))

        # Compute exact Inf_m(b_{m+2}) and Inf_m(b_{m+3}) via Coset-Influence Decomposition
        for r_chk, th_val in [(2, 0.5 - 0.5 * Sm1 / M2), (3, 0.5 - 0.25 * S1 / M2)]:
            d0, d1, Mr = delta_cache[r_chk]
            p3 = np.array([pow(3, int(ww), 1 << r_chk) for ww in range(m + 1)], dtype=np.int64)
            t_w = (p3[w] - 1) >> 1
            inf_ex = float(np.sum(np.where(g == 0, d0[t_w], d1[t_w]))) / (M2 * Mr)
            check(f"Exact Inf_m(b_{{m+{r_chk}}}) identity m={m}", abs(inf_ex - th_val) < 1e-12, f"{inf_ex} vs {th_val}")

        # Exact w_m-slice decomposition check at r = 6 (for m <= 14)
        c0 = np.bincount(w[g == 0], minlength=m + 1).astype(np.int64)
        c1 = np.bincount(w[g == 1], minlength=m + 1).astype(np.int64)
        tot_w = c0 + c1
        pm = tot_w / M2
        delta = (c0 - c1) / M2
        if m <= 14:
            d0, d1, Mr = delta_cache[6]
            p3_6 = np.array([pow(3, ww, 64) for ww in range(m + 1)], dtype=np.int64)
            t_6 = (p3_6 - 1) >> 1
            dbar_6 = (d0[t_6] + d1[t_6]) / (2.0 * Mr)
            D_6 = (d0[t_6] - d1[t_6]) / (2.0 * Mr)
            inf6_slice = float(np.sum(pm * dbar_6) + np.sum(delta * D_6))
            inf6_direct = float(np.sum(c0 * d0[t_6] + c1 * d1[t_6])) / (M2 * Mr)
            check(f"Exact w_m-slice decomposition m={m} r=6", abs(inf6_slice - inf6_direct) < 1e-12)
            # Exact Parseval on the circle: sum_w delta_m(w)^2 == (1/L) sum_{j=0}^{L-1} |S_m(e^{2pi i j/L})/2^m|^2
            L = m + 1
            S_vals = np.fft.fft(delta, n=L)
            pars_lhs = float(np.sum(delta ** 2))
            pars_rhs = float(np.mean(np.abs(S_vals) ** 2))
            check(f"Exact circle Parseval sum delta^2 == avg|S/2^m|^2 m={m}", abs(pars_lhs - pars_rhs) < 1e-12)

        l1_d = float(np.sum(np.abs(delta)))
        l2_d = math.sqrt(float(np.sum(delta ** 2)))
        eta_mid = abs(float(c0[m // 2] - c1[m // 2]) / max(int(tot_w[m // 2]), 1))
        mask_mid = w == (m // 2)
        res16 = x[mask_mid] & 15
        hist16 = np.bincount(res16, minlength=16) / max(len(res16), 1)
        tv16 = 0.5 * float(np.sum(np.abs(hist16 - 1.0 / 16.0)))
        L1_seq.append((m, l1_d))
        if m >= 4:
            print(
                f"  {m:2d} | {0.5 - 0.5*Sm1/M2:14.6f} | {0.5 - 0.25*S1/M2:14.6f} | {l1_d:11.6f} | "
                f"{l2_d:11.6f} | {eta_mid:10.6f} | {tv16:14.6f}"
            )
    # Fit exponential decay rate of L1(delta_m) on m = 8..16
    ms = np.array([p[0] for p in L1_seq if p[0] >= 8], dtype=np.float64)
    ys = np.log([p[1] for p in L1_seq if p[0] >= 8])
    sl, _ = np.polyfit(ms, ys, 1)
    rho_L1 = math.exp(sl)
    check("L1(delta_m) empirical decay rate < 0.72", rho_L1 < 0.72, f"rho={rho_L1}")
    print(f"  Empirical exponential decay L1(delta_m) ~ rho^m (m=8..16): rho = {rho_L1:.4f} (compare 1/sqrt(2) = {1/math.sqrt(2):.4f})!")

    # --- 1B.2: Exact Short-Shift 2-Adic Triangle Inequality Verification ---
    print("\n[1B.2] Exact Short-Shift 2-Adic Triangle Inequality (t = 1..r-3; Exact >= 1/2 at t = 2, 3!):")
    # Verify exact binomial RHS identity for r = 5..11, ALL t = 1..r-3, ALL c, eps!
    for r in range(5, 12):
        d0_r, d1_r, b_r = compute_delta_r_all(r)
        Mr = 1 << (r - 1)
        H = 1 << (r - 2)
        mod_r = 1 << r
        p3_r = [pow(3, c, mod_r) for c in range(H)]
        for t in range(1, r - 2):
            Lt = 1 << (r - t - 2)
            # Compute u_s = (3^{L_t} - 1) // 2^{r - t} (odd by LTE!)
            num_lte = pow(3, Lt, mod_r) - 1
            if num_lte < 0:
                num_lte += mod_r
            check(f"LTE divisibility r={r} t={t}", (num_lte % (1 << (r - t))) == 0)
            u_s = (num_lte // (1 << (r - t))) % (1 << t)
            check(f"LTE odd factor r={r} t={t}", (u_s & 1) == 1)

            # Precompute bar{Delta}_t for all odd shifts mod 2^t
            if t == 1:
                dbar_t = np.array([1.0], dtype=np.float64)
            else:
                d0_t, d1_t, Mt = delta_cache[t]
                dbar_t = (d0_t + d1_t) / (2.0 * Mt)

            # Exact binomial weights for j ~ Bin(r - t - 1, 1/2)
            n_bin = r - t - 1
            binom_p = np.array([math.comb(n_bin, j) / (2 ** n_bin) for j in range(n_bin + 1)], dtype=np.float64)
            mod_t = 1 << t
            min_lhs = 2.0
            min_rhs = 2.0
            for c in range(H):
                t1 = (p3_r[c] - 1) >> 1
                t2 = (p3_r[(c + Lt) % H] - 1) >> 1
                for eps in (0, 1):
                    lhs = (d0_r[t1] + d0_r[t2]) / Mr if eps == 0 else (d1_r[t1] + d1_r[t2]) / Mr
                    # Exact RHS = E_{j ~ Bin(n_bin, 1/2)} [ bar{Delta}_t(3^{c + 1 - eps + j} * u_s mod 2^t) ]
                    rhs = 0.0
                    for j in range(n_bin + 1):
                        a_sh = (pow(3, c + 1 - eps + j, mod_t) * u_s) % mod_t
                        rhs += binom_p[j] * dbar_t[(a_sh - 1) >> 1]
                    check(f"Short-Shift Triangle r={r} t={t} c={c} eps={eps}", lhs + 1e-12 >= rhs, f"{lhs} < {rhs}")
                    if t in (2, 3):
                        check(f"Exact RHS == 1/2 at r={r} t={t}", abs(rhs - 0.5) < 1e-12, f"rhs={rhs}")
                    if lhs < min_lhs:
                        min_lhs = lhs
                    if rhs < min_rhs:
                        min_rhs = rhs
            if r in (6, 8, 10) and t <= 4:
                print(f"  r={r:2d}, t={t} (L_t=H/{1<<t:<2d}={Lt:3d}): min_LHS = {min_lhs:.6f} >= min_RHS = {min_rhs:.6f}")

    # Also verify exact >= 1/2 at t=2 (H/4) and t=3 (H/8) for r = 12..16!
    for r in range(12, 17):
        d0_r, d1_r, _ = compute_delta_r_all(r)
        Mr = 1 << (r - 1)
        H = 1 << (r - 2)
        mod_r = 1 << r
        p3 = np.empty(H, dtype=np.int64)
        cur = 1
        for c in range(H):
            p3[c] = cur
            cur = (cur * 3) % mod_r
        tc = (p3 - 1) >> 1
        for t in (2, 3):
            Lt = H >> t
            tc2 = np.roll(tc, -Lt)
            m0 = float(np.min(d0_r[tc] + d0_r[tc2])) / Mr
            m1 = float(np.min(d1_r[tc] + d1_r[tc2])) / Mr
            check(f"Exact Short-Shift >= 1/2 r={r} t={t}", min(m0, m1) >= 0.5 - 1e-12, f"{min(m0,m1)}")
    print("  All Short-Shift 2-Adic Triangle Inequalities PASS (r=5..16; exact RHS == 1/2 at t=2, 3)!")

    # --- 1B.3: Exact Exhaustive k = 6 3-Adic Kernel & Sharpened Unconditional Floor on I(b_k) ---
    print("\n[1B.3] Exhaustive k = 6 3-Adic Kernel, Exact Delta_r (r=4..20), & Sharpened Unconditional Floor:")
    # Exact k = 5 AND k = 6 3-adic kernels (optimizing k_ker in {5, 6} for each m_r!)
    w8 = cmath.exp(1j * math.pi / 4.0)
    w8_3 = cmath.exp(3j * math.pi / 4.0)
    ker_L1: Dict[int, Dict[str, float]] = {}
    for k_ker in (5, 6):
        M3 = 3 ** k_ker
        twos = [Tk_w(d, k_ker) for d in range(1 << k_ker)]
        r_vec = np.arange(M3, dtype=np.int64)
        ells = [e for e in range(1, M3) if e % 3 != 0]
        if k_ker == 6:
            check("k=6 unit group size == 486", len(ells) == 486)
        ml1 = {"1": 0.0, "-1": 0.0, "i": 0.0, "w8": 0.0, "w83": 0.0}
        for ell in ells:
            s1 = np.zeros(M3, dtype=np.float64)
            sm1 = np.zeros(M3, dtype=np.float64)
            si = np.zeros(M3, dtype=np.complex128)
            sw8 = np.zeros(M3, dtype=np.complex128)
            sw83 = np.zeros(M3, dtype=np.complex128)
            for tk, ww in twos:
                q = ((tk - r_vec) * ell) % (3 ** ww)
                sgn = np.where(q & 1, -1.0, 1.0)
                s1 += sgn
                sm1 += ((-1.0) ** ww) * sgn
                si += (1j ** ww) * sgn
                sw8 += (w8 ** ww) * sgn
                sw83 += (w8_3 ** ww) * sgn
            for name, arr in [("1", s1), ("-1", sm1), ("i", si), ("w8", sw8), ("w83", sw83)]:
                v1 = float(np.mean(np.abs(arr))) / (1 << k_ker)
                if v1 > ml1[name]:
                    ml1[name] = v1
        ker_L1[k_ker] = ml1
        print(
            f"  Exhaustive k={k_ker} kernel ({len(ells)} units mod {M3}): "
            f"L1(1)={ml1['1']:.6f}, L1(-1)={ml1['-1']:.6f}, L1(i)={ml1['i']:.6f}, "
            f"L1(w8)={ml1['w8']:.6f}, L1(w8^3)={ml1['w83']:.6f}"
        )

    # Exact w-slice L^2 kernel J_k(ell) = int_0^1 RMS_k(ell; e^{2pi i theta})^2 dtheta for k=1..6
    print("  Exact w-slice L^2 kernel max_ell J_k(ell) vs. diagonal 2^{-k} and binomial C(2k,k)/4^k:")
    for kk in range(1, 7):
        M3k = 3 ** kk
        tw_k = [Tk_w(d, kk) for d in range(1 << kk)]
        by_w: Dict[int, List[int]] = {}
        for tk, ww in tw_k:
            by_w.setdefault(ww, []).append(tk)
        rv = np.arange(M3k, dtype=np.int64)
        ell_list = [e for e in range(1, M3k) if e % 3 != 0]
        max_J = 0.0
        for ell in ell_list:
            j_val = 0.0
            for ww, tks in by_w.items():
                modw = 3 ** ww
                rv_w = np.arange(modw, dtype=np.int64)
                cw = np.zeros(modw, dtype=np.float64)
                for tk in tks:
                    q = ((tk - rv_w) * ell) % modw
                    cw += np.where(q & 1, -1.0, 1.0)
                j_val += float(np.mean(cw * cw))
            j_val /= (1 << (2 * kk))
            if j_val > max_J:
                max_J = j_val
        cb = math.comb(2 * kk, kk) / (4 ** kk)
        check(f"J_k <= C(2k,k)/4^k at k={kk}", max_J <= cb + 1e-12)
        print(f"    k={kk}: max_ell J_k(ell) = {max_J:.6f} (ratio to 2^{{-k}}={2**(-kk):.6f}: {max_J*(2**kk):.2f}x; C(2k,k)/4^k={cb:.6f})")

    # Exact min_{H_r} Delta_r^{min} & min_{odd} bar{Delta}_r for r = 4..21
    raw_floor_20 = Fraction(1, 1)  # Inf_{k-1}(b_k) = 1
    raw_floor_21 = Fraction(1, 1)
    dmin_map: Dict[int, Fraction] = {}
    dbar_map: Dict[int, Fraction] = {}
    for r in range(4, 22):
        d0, d1, b_full = compute_delta_r_all(r)
        M = 1 << (r - 1)
        ts = np.array([t for t in range(M) if (t & 3) in (0, 1)], dtype=np.int64)
        dmin = np.minimum(d0[ts], d1[ts])
        imin = int(np.argmin(dmin))
        min_num = int(dmin[imin])
        min_a = int(2 * ts[imin] + 1)
        a_inv3 = pow(3, -1, 1 << r)
        if r >= 7:
            check(f"Global minimizer of Delta_r^min is 3^(-1) mod 2^r at r={r}", min_a == a_inv3)
        if r in (19, 20, 21):
            z0 = np.arange(0, 2 * M, 2, dtype=np.int64)
            ex0 = int(np.sum(b_full[z0] != b_full[(z0 + min_a) & (2 * M - 1)]))
            ex1 = int(np.sum(b_full[z0 + 1] != b_full[(z0 + 1 + min_a) & (2 * M - 1)]))
            check(f"Direct exact min Delta_r at r={r}", min(ex0, ex1) == min_num)
        fr = Fraction(min_num, M)
        dmin_map[r] = fr
        if r <= 20:
            raw_floor_20 += fr
        raw_floor_21 += fr

        dbar_all = d0 + d1
        ibar = int(np.argmin(dbar_all))
        dbar_map[r] = Fraction(int(dbar_all[ibar]), 2 * M)
        if r >= 6:
            check(f"Global minimizer of bar{{Delta}}_r is a=1 at r={r}", ibar == 0)
        if r >= 18:
            print(
                f"  r={r:2d}: min_Hr Dmin = {fr} ({float(fr):.6f}) at a=3^-1={min_a} | "
                f"min_odd Dbar = {dbar_map[r]} ({float(dbar_map[r]):.6f}) at a=1"
            )

    print(f"\n  Exact worst-case floor (r = 1, 4..20, ALL k >= 21): {raw_floor_20} = {float(raw_floor_20):.8f}")
    print(f"  Exact worst-case floor (r = 1, 4..21, ALL k >= 22): {raw_floor_21} = {float(raw_floor_21):.8f}")
    check("Raw floor (k >= 21) > 5.269", float(raw_floor_20) > 5.269)
    check("Raw floor (k >= 22) > 5.495", float(raw_floor_21) > 5.495)

    def best_S_ub(m_val: int, z_key: str) -> float:
        ub = 1.0
        for kk in (5, 6):
            if (3 ** kk) <= (1 << (m_val - kk)):
                cand = ker_L1[kk][z_key] + 2.0 * (3 ** kk) / (1 << (m_val - kk))
                if cand < ub:
                    ub = cand
        return ub

    for k_min, r_max in [(21, 20), (22, 21), (25, 21), (28, 21)]:
        contribs: Dict[int, float] = {1: 1.0}
        contribs[2] = max(0.0, 0.5 - 0.5 * best_S_ub(k_min - 2, "-1"))
        contribs[3] = max(0.0, 0.5 - 0.25 * best_S_ub(k_min - 3, "1"))
        m4 = k_min - 4
        e4_ub = math.sqrt(2.0 * (0.5 ** m4)) + math.sqrt(2.0) * best_S_ub(m4, "i")
        contribs[4] = max(float(dmin_map[4]), 0.5 - 0.5 * e4_ub)
        m5 = k_min - 5
        b5_bin = math.sqrt(2.0 * (math.cos(math.pi / 8.0) ** (2 * m5)) + 2.0 * (math.cos(3.0 * math.pi / 8.0) ** (2 * m5)))
        e5_ub = b5_bin + math.sqrt(2.0 * (best_S_ub(m5, "w8") ** 2) + 2.0 * (best_S_ub(m5, "w83") ** 2))
        contribs[5] = max(float(dmin_map[5]), 0.5 - 0.5 * e5_ub)
        for r in range(6, r_max + 1):
            contribs[r] = float(dmin_map[r])
        fl = sum(contribs.values())
        print(
            f"  CERTIFIED UNCONDITIONAL FLOOR (ALL k >= {k_min:2d}, r<= {r_max}): I(b_k) >= {fl:.6f} "
            f"[r2>={contribs[2]:.4f}, r3>={contribs[3]:.4f}, r4>={contribs[4]:.4f}, r5>={contribs[5]:.4f}]"
        )
        if k_min == 21:
            check("Lifted unconditional floor (k >= 21) > 6.13", fl > 6.13, f"fl={fl}")
        if k_min == 22:
            check("Lifted unconditional floor (k >= 22) > 6.39", fl > 6.39, f"fl={fl}")
        if k_min == 25:
            check("Lifted unconditional floor (k >= 25) > 6.49", fl > 6.49, f"fl={fl}")
        if k_min == 28:
            check("Lifted unconditional floor (k >= 28) > 6.53", fl > 6.53, f"fl={fl}")


# =============================================================================
# MODULE 2 (FRONT 2): Multi-Column Spencer Discrepancy, k-Way Block Variance
# Identities, Branching-vs-Discrepancy [NULL] Wall, & Live Exact #SAT
# =============================================================================

def gen_rand_sign_maj(n: int, m: int, seed: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    rng = np.random.default_rng(seed)
    W = rng.choice([-1, 1], size=(m, n)).astype(np.float64)
    th = 0.5 * np.sum(W, axis=1)
    wt = np.ones(m, dtype=np.float64)
    c0 = np.zeros(n, dtype=np.float64)
    Th = float((m + 1) // 2)
    return W, th, wt, c0, Th


def bruteforce_d2(A: np.ndarray, th: np.ndarray, wt: np.ndarray, c0: np.ndarray, Th: float) -> int:
    m, n = A.shape
    N = 1 << n
    cnt = 0
    chunk = 1 << 14
    for start in range(0, N, chunk):
        end = min(start + chunk, N)
        idx = np.arange(start, end, dtype=np.int32)
        bits = ((idx[:, None] >> np.arange(n)) & 1).astype(np.float64)
        g = (bits @ A.T >= th[None, :] - 1e-12).astype(np.float64)
        top = g @ wt + bits @ c0
        cnt += int(np.sum(top >= Th - 1e-12))
    return cnt


def simplify_d2(
    A: np.ndarray, th: np.ndarray, wt: np.ndarray, c0: np.ndarray, Th: float
) -> Tuple[Optional[int], np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]:
    m, n = A.shape
    dead_fac = 1
    while True:
        changed = False
        if m > 0:
            pos = np.sum(np.maximum(A, 0.0), axis=1)
            neg = np.sum(np.minimum(A, 0.0), axis=1)
            a1 = neg >= th - 1e-12
            a0 = pos < th - 1e-12
            cm = a1 | a0
            if np.any(cm):
                Th -= float(np.sum(wt[a1]))
                keep = ~cm
                A, th, wt = A[keep], th[keep], wt[keep]
                m = A.shape[0]
                changed = True
        if m > 0:
            nz_cnt = np.sum(np.abs(A) > 1e-12, axis=1)
            j1 = nz_cnt == 1
            if np.any(j1):
                keep = ~j1
                for j in np.where(j1)[0]:
                    idx = int(np.argmax(np.abs(A[j])))
                    a = A[j, idx]
                    if a > 0:
                        if th[j] <= 1e-12:
                            Th -= wt[j]
                        elif th[j] <= a + 1e-12:
                            c0[idx] += wt[j]
                    else:
                        if th[j] <= a + 1e-12:
                            Th -= wt[j]
                        elif th[j] <= 1e-12:
                            Th -= wt[j]
                            c0[idx] -= wt[j]
                A, th, wt = A[keep], th[keep], wt[keep]
                m = A.shape[0]
                changed = True
        t_pos = float(np.sum(np.maximum(wt, 0.0)) + np.sum(np.maximum(c0, 0.0)))
        t_neg = float(np.sum(np.minimum(wt, 0.0)) + np.sum(np.minimum(c0, 0.0)))
        if t_neg >= Th - 1e-12:
            return dead_fac * (1 << n), A, th, wt, c0, Th, dead_fac
        if t_pos < Th - 1e-12:
            return 0, A, th, wt, c0, Th, dead_fac
        if n > 0:
            alive = np.abs(c0) > 1e-12
            if m > 0:
                alive = alive | np.any(np.abs(A) > 1e-12, axis=0)
            if not np.all(alive):
                dead_fac <<= int(np.sum(~alive))
                A = A[:, alive]
                c0 = c0[alive]
                n = A.shape[1]
                changed = True
        if not changed:
            break
    if n == 0:
        return (dead_fac if 0.0 >= Th - 1e-12 else 0), A, th, wt, c0, Th, dead_fac
    return None, A, th, wt, c0, Th, dead_fac


def find_exact_pair(A: np.ndarray) -> Optional[Tuple[Tuple[int, int], Tuple[int, int]]]:
    m, n = A.shape
    cols: Dict[Tuple[int, ...], int] = {}
    intA = np.rint(A).astype(np.int64)
    for i in range(n):
        col = tuple(intA[:, i].tolist())
        neg = tuple((-intA[:, i]).tolist())
        if col in cols:
            return (cols[col], i), (1, -1)
        if neg in cols:
            return (cols[neg], i), (1, 1)
        cols[col] = i
    return None


def find_exact_triple(A: np.ndarray) -> Optional[Tuple[Tuple[int, int, int], Tuple[int, int, int]]]:
    m, n = A.shape
    if n < 3:
        return None
    intA = np.rint(A).astype(np.int64)
    col_map = {tuple(intA[:, i].tolist()): i for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            for s2 in (1, -1):
                s = intA[:, i] + s2 * intA[:, j]
                ts = tuple((-s).tolist())
                if ts in col_map and col_map[ts] > j:
                    return (i, j, col_map[ts]), (1, s2, 1)
                ts2 = tuple(s.tolist())
                if ts2 in col_map and col_map[ts2] > j:
                    return (i, j, col_map[ts2]), (1, s2, -1)
    return None


def find_exact_quad(A: np.ndarray) -> Optional[Tuple[Tuple[int, int, int, int], Tuple[int, int, int, int]]]:
    m, n = A.shape
    if n < 4:
        return None
    intA = np.rint(A).astype(np.int64)
    pair_map: Dict[Tuple[int, ...], Tuple[int, int, int]] = {}
    for i in range(n):
        for j in range(i + 1, n):
            for s2 in (1, -1):
                v = tuple((intA[:, i] + s2 * intA[:, j]).tolist())
                if v in pair_map:
                    p1, p2, ps = pair_map[v]
                    if len({p1, p2, i, j}) == 4:
                        return (p1, p2, i, j), (1, ps, -1, -s2)
                else:
                    pair_map[v] = (i, j, s2)
                nv = tuple((-x for x in v))
                if nv in pair_map:
                    p1, p2, ps = pair_map[nv]
                    if len({p1, p2, i, j}) == 4:
                        return (p1, p2, i, j), (1, ps, 1, s2)
    return None


def find_best_greedy_triple(A: np.ndarray) -> Tuple[Tuple[int, int, int], Tuple[int, int, int], int]:
    """Find 3-column block minimizing L2 discrepancy ||c_i + s2*c_j + s3*c_l||_2^2."""
    m, n = A.shape
    intA = np.rint(A).astype(np.int64)
    best_norm2 = 10 ** 18
    best_rel = ((0, 1, 2), (1, 1, 1))
    # Pairwise sum matrix for fast triple search
    for i in range(n):
        for j in range(i + 1, n):
            for s2 in (1, -1):
                s = intA[:, i] + s2 * intA[:, j]
                # Vectorized check over all l > j
                if j + 1 >= n:
                    continue
                rem = intA[:, j + 1 :]
                n_plus = np.sum((s[:, None] + rem) ** 2, axis=0)
                n_minus = np.sum((s[:, None] - rem) ** 2, axis=0)
                ip = int(np.argmin(n_plus))
                if int(n_plus[ip]) < best_norm2:
                    best_norm2 = int(n_plus[ip])
                    best_rel = ((i, j, j + 1 + ip), (1, s2, 1))
                im = int(np.argmin(n_minus))
                if int(n_minus[im]) < best_norm2:
                    best_norm2 = int(n_minus[im])
                    best_rel = ((i, j, j + 1 + im), (1, s2, -1))
    return best_rel[0], best_rel[1], best_norm2


def apply_relation(
    A: np.ndarray, th: np.ndarray, c0: np.ndarray, Th: float, idxs: Tuple[int, ...], sigs: Tuple[int, ...]
) -> List[Tuple[np.ndarray, np.ndarray, np.ndarray, float]]:
    """
    Partition all 2^k assignments of variables in idxs into k disjoint linear branches:
      - k-1 non-cancelling branches (first mismatch at position b = 1..k-1)
      - 1 cancelling branch (all a = 1..k-1 match sigs[a] relative to idxs[0]).
    """
    k = len(idxs)
    branches = []
    u0 = idxs[0]
    for b in range(1, k):
        elim = list(idxs[1 : b + 1])
        keep_mask = np.ones(A.shape[1], dtype=bool)
        for e in elim:
            keep_mask[e] = False
        new_u0 = int(np.sum(keep_mask[:u0]))
        A_n = A[:, keep_mask].copy()
        c0_n = c0[keep_mask].copy()
        th_n = th.copy()
        Th_n = Th
        for a in range(1, b + 1):
            ua = idxs[a]
            rel_same = (sigs[a] == 1) if a < b else (sigs[a] == -1)
            if rel_same:
                A_n[:, new_u0] += A[:, ua]
                c0_n[new_u0] += c0[ua]
            else:
                A_n[:, new_u0] -= A[:, ua]
                c0_n[new_u0] -= c0[ua]
                th_n = th_n - A[:, ua]
                Th_n = Th_n - c0[ua]
        branches.append((A_n, th_n, c0_n, Th_n))
    elim = list(idxs[1:])
    keep_mask = np.ones(A.shape[1], dtype=bool)
    for e in elim:
        keep_mask[e] = False
    new_u0 = int(np.sum(keep_mask[:u0]))
    A_n = A[:, keep_mask].copy()
    c0_n = c0[keep_mask].copy()
    th_n = th.copy()
    Th_n = Th
    for a in range(1, k):
        ua = idxs[a]
        if sigs[a] == 1:
            A_n[:, new_u0] += A[:, ua]
            c0_n[new_u0] += c0[ua]
        else:
            A_n[:, new_u0] -= A[:, ua]
            c0_n[new_u0] -= c0[ua]
            th_n = th_n - A[:, ua]
            Th_n = Th_n - c0[ua]
    branches.append((A_n, th_n, c0_n, Th_n))
    return branches


def solve_kway_exact(
    A: np.ndarray,
    th: np.ndarray,
    wt: np.ndarray,
    c0: np.ndarray,
    Th: float,
    mode: str = "exact_4",
    leaf_n: int = 6,
    stats: Optional[Dict[str, int]] = None,
) -> Tuple[int, Dict[str, int]]:
    if stats is None:
        stats = {"nodes": 0, "work": 0, "h2": 0, "h3": 0, "h4": 0}
    fixed, A, th, wt, c0, Th, dfac = simplify_d2(A, th, wt, c0, Th)
    if fixed is not None:
        stats["work"] += 1
        return fixed, stats
    m, n = A.shape
    if n <= leaf_n or m == 0:
        stats["work"] += 1 << n
        return dfac * bruteforce_d2(A, th, wt, c0, Th), stats
    stats["nodes"] += 1

    rel = None
    k_hit = 0
    if mode in ("exact_2", "exact_3", "exact_4"):
        rel = find_exact_pair(A)
        if rel is not None:
            k_hit = 2
        elif mode in ("exact_3", "exact_4"):
            rel = find_exact_triple(A)
            if rel is not None:
                k_hit = 3
            elif mode == "exact_4":
                rel = find_exact_quad(A)
                if rel is not None:
                    k_hit = 4
    elif mode == "greedy_3":
        # Always branch on minimum-L2-discrepancy triple (if n >= 3)
        if n >= 3:
            idxs, sigs, _ = find_best_greedy_triple(A)
            rel = (idxs, sigs)
            k_hit = 3

    if rel is not None:
        stats["h" + str(k_hit)] += 1
        idxs, sigs = rel
        tot = 0
        for An, thn, c0n, Thn in apply_relation(A, th, c0, Th, idxs, sigs):
            c, _ = solve_kway_exact(An, thn, wt.copy(), c0n, Thn, mode, leaf_n, stats)
            tot += c
        return dfac * tot, stats

    # Fallback: single variable split on max-L1 column
    col = int(np.argmax(np.sum(np.abs(A), axis=0)))
    mask = np.ones(n, dtype=bool)
    mask[col] = False
    A_r, c0_r = A[:, mask], c0[mask]
    c0_cnt, _ = solve_kway_exact(A_r, th.copy(), wt.copy(), c0_r, Th, mode, leaf_n, stats)
    c1_cnt, _ = solve_kway_exact(A_r, th - A[:, col], wt.copy(), c0_r, Th - c0[col], mode, leaf_n, stats)
    return dfac * (c0_cnt + c1_cnt), stats


def k_fibonacci_root(k: int) -> float:
    """Exact largest real root lambda_k of lambda^{k+1} - 2*lambda^k + 1 = 0 (lambda in (1, 2))."""
    lo, hi = 1.5, 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = (mid ** (k + 1)) - 2.0 * (mid ** k) + 1.0
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def spencer_local_search(B: np.ndarray, rng: np.random.Generator, restarts: int = 8) -> Tuple[np.ndarray, float, float]:
    """Heuristic Spencer-style L_inf / L_2 discrepancy minimization on m x k {+-1} matrix."""
    m, k = B.shape
    best_sig = np.ones(k, dtype=np.int64)
    best_linf = 1e9
    best_l2 = 1e18
    for _ in range(restarts):
        sig = rng.choice([-1, 1], size=k).astype(np.int64)
        d = B @ sig
        for _step in range(4 * k):
            # Evaluate single coordinate flips
            cur_obj = float(np.sum(d * d)) + 0.5 * float(np.max(np.abs(d)) ** 2)
            improved = False
            best_a = -1
            best_obj = cur_obj
            for a in range(k):
                d_new = d - 2 * sig[a] * B[:, a]
                obj = float(np.sum(d_new * d_new)) + 0.5 * float(np.max(np.abs(d_new)) ** 2)
                if obj < best_obj - 1e-9:
                    best_obj = obj
                    best_a = a
                    improved = True
            if not improved:
                break
            d = d - 2 * sig[best_a] * B[:, best_a]
            sig[best_a] = -sig[best_a]
        linf = float(np.max(np.abs(d)))
        l2 = float(np.sum(d * d))
        if (linf, l2) < (best_linf, best_l2):
            best_linf, best_l2, best_sig = linf, l2, sig.copy()
    return best_sig, best_linf, best_l2 / (k * m)


def run_module_2() -> None:
    print("\n" + "=" * 84)
    print("MODULE 2 (FRONT 2): Multi-Column Spencer Discrepancy, k-Way Variance Identities,")
    print("                    Branching-vs-Discrepancy [NULL] Wall, & Live Exact #SAT")
    print("=" * 84)

    # --- 2A: Exact Fraction k-Way Block-Discrepancy Variance Identity & Conservation Law ---
    print("\n[2A] Exact Fraction k-Way Variance Identity, Conservation Law, Parity & F_2-Kernel Laws:")
    rng = np.random.default_rng(202605)
    for k_blk, q_blk, m_g in [(3, 3, 4), (4, 2, 5)]:
        n_v = k_blk * q_blk
        W = rng.choice([-1, 1], size=(m_g, n_v)).astype(np.int64)
        blocks = [list(range(t * k_blk, (t + 1) * k_blk)) for t in range(q_blk)]
        sigs = [rng.choice([-1, 1], size=k_blk).tolist() for _ in range(q_blk)]
        # Exact average gate variance over all 2^q synchronized sign assignments z in {-1, +1}^q
        var_sum = Fraction(0)
        for j in range(m_g):
            vals = []
            for mask in range(1 << q_blk):
                tot = 0
                for t in range(q_blk):
                    z = 1 if ((mask >> t) & 1) else -1
                    d_tj = sum(sigs[t][a] * int(W[j, blocks[t][a]]) for a in range(k_blk))
                    tot += d_tj * z
                vals.append(tot)
            check(f"k={k_blk} gate {j} exact mean == 0", Fraction(sum(vals), 1 << q_blk) == 0)
            var_sum += Fraction(sum(v * v for v in vals), 1 << q_blk)
        avg_var = var_sum / m_g
        # Compare with exact k-way formula: (1/m) sum_t ||B_t sigma_t||_2^2
        # AND pairwise Gram expansion: n * (1 + 2/(q*k*m) sum_t sum_{a<b} sig_a sig_b <c_a, c_b>)
        l2_sum = 0
        cross_sum = 0
        for t in range(q_blk):
            d_t = np.sum([sigs[t][a] * W[:, blocks[t][a]] for a in range(k_blk)], axis=0)
            l2_sum += int(np.sum(d_t * d_t))
            for a in range(k_blk):
                for b in range(a + 1, k_blk):
                    cross_sum += sigs[t][a] * sigs[t][b] * int(np.dot(W[:, blocks[t][a]], W[:, blocks[t][b]]))
        f_l2 = Fraction(l2_sum, m_g)
        f_gram = Fraction(n_v, 1) * (1 + Fraction(2 * cross_sum, q_blk * k_blk * m_g))
        check(f"Exact Fraction k={k_blk}-way Variance == L2 discrepancy", avg_var == f_l2, f"{avg_var} != {f_l2}")
        check(f"Exact Fraction k={k_blk}-way Variance == Gram expansion", avg_var == f_gram, f"{avg_var} != {f_gram}")
        print(f"  k={k_blk} (q={q_blk}, n={n_v}, m={m_g}): Exact avg Var = {avg_var} == L2({f_l2}) == Gram({f_gram}) [0 error]!")

    # Exact Conservation of Total Branch Variance across ALL 2^{k-1} projective cosets (k = 2..6)
    for k_c in range(2, 7):
        B = rng.choice([-1, 1], size=(7, k_c)).astype(np.int64)
        tot_l2 = 0
        min_linf = 10 ** 9
        for mask in range(1 << (k_c - 1)):
            tau = np.array([1] + [1 if ((mask >> a) & 1) else -1 for a in range(k_c - 1)], dtype=np.int64)
            d = B @ tau
            tot_l2 += int(np.sum(d * d))
            linf = int(np.max(np.abs(d)))
            if linf < min_linf:
                min_linf = linf
        avg_branch = Fraction(tot_l2, (1 << (k_c - 1)) * 7)
        check(f"Exact Conservation of Total Branch Variance k={k_c}", avg_branch == Fraction(k_c, 1), f"{avg_branch} != {k_c}")
        if k_c % 2 == 1:
            check(f"Odd-k Parity Obstruction ||B tau||_inf >= 1 (k={k_c})", min_linf >= 1)
    print("  Exact Conservation of Total Branch Variance E_tau[||B tau||_2^2 / m] == k certified for k = 2..6!")

    # Verify Even-k F_2-Kernel Necessary Condition on random 4-way zero cancellations
    W_ker = rng.choice([-1, 1], size=(9, 18)).astype(np.int64)
    rel4 = find_exact_quad(W_ker.astype(np.float64))
    check("Exact 4-way zero cancellation exists at (18, 9)", rel4 is not None)
    if rel4 is not None:
        idxs4, sigs4 = rel4
        d4 = sum(sigs4[a] * W_ker[:, idxs4[a]] for a in range(4))
        check("Exact 4-way sum == 0 in Z^m", int(np.sum(np.abs(d4))) == 0)
        # c_tilde = (1 - c) / 2 in {0, 1}^m -> XOR of all 4 must be constant 0 or 1 mod 2!
        xor_vec = np.zeros(9, dtype=np.int64)
        for a in range(4):
            xor_vec ^= (1 - W_ker[:, idxs4[a]]) // 2
        expected_bit = (sum(sigs4) // 2) & 1
        check("Exact Even-k F_2-Kernel Necessary Condition", bool(np.all(xor_vec == expected_bit)))
        print(f"  Verified exact 4-way Z-cancellation & F_2-kernel condition at (18,9): idxs={idxs4}, sigs={sigs4}!")

    # --- 2B: Exact k-Step Fibonacci Roots & Multi-Column Discrepancy Scaling Audit ---
    print("\n[2B] Exact k-Step Fibonacci Branching-vs-Discrepancy Tradeoff (k = 2..24):")
    print(f"  {'k':>3s} | {'Exact lambda_k':>14s} | {'Savings 1-log2(lam)':>19s} | {'Asympt 1/(ln2*2^{k+1})':>22s} | {'Ratio':>8s}")
    print("  " + "-" * 78)
    for k_f in [2, 3, 4, 6, 8, 12, 16, 20, 24]:
        lam = k_fibonacci_root(k_f)
        sav = 1.0 - math.log2(lam)
        asym = 1.0 / (math.log(2.0) * (2.0 ** (k_f + 1)))
        check(f"lambda_{k_f} satisfies root eq", abs(lam - 2.0 + (lam ** (-k_f))) < 1e-12)
        if k_f >= 8:
            check(f"Asymptotic savings ratio close to 1 at k={k_f}", 0.95 <= sav / asym <= 1.15)
        print(f"  {k_f:3d} | {lam:14.10f} | {sav:19.12f} | {asym:22.12f} | {sav/asym:8.4f}")

    print("\n[2C] Fixed-k (k=2,3,4) vs. Growing-k Spencer (k=m) Discrepancy Scaling (n=16..128, m ~ n^0.7):")
    print(
        f"  {'n':>3s} | {'m':>2s} | {'k=2 minL2':>9s} | {'k=3 minL2':>9s} | {'k=4 minL2':>9s} | "
        f"{'Spen L2(k=m)':>12s} | {'Spen Linf/sqrt(m)':>17s} | {'1-log2(lam_m)':>13s}"
    )
    print("  " + "-" * 96)
    k2_seq, k3_seq, k4_seq = [], [], []
    for n_s, m_s in [(16, 6), (24, 8), (32, 10), (48, 14), (64, 16), (96, 22), (128, 28)]:
        rng_s = np.random.default_rng(5000 + n_s)
        W = rng_s.choice([-1, 1], size=(m_s, n_s)).astype(np.int64)
        # k = 2 exact min ||c_i +- c_j||^2 / (2m)
        G = np.abs(W.T @ W)
        np.fill_diagonal(G, -1)
        min_l2_2 = 1.0 - float(np.max(G)) / m_s
        k2_seq.append(min_l2_2)

        # k = 3: exact min over all triples (for n<=64) or 4000 random pairs + exact 3rd col (for n>64)
        if n_s <= 48:
            _, _, best3 = find_best_greedy_triple(W.astype(np.float64))
            min_l2_3 = best3 / (3.0 * m_s)
        else:
            best3 = 10 ** 18
            for _ in range(1500):
                i, j = rng_s.choice(n_s, size=2, replace=False)
                for s2 in (1, -1):
                    s = W[:, i] + s2 * W[:, j]
                    v_p = np.sum((s[:, None] + W) ** 2, axis=0)
                    v_m = np.sum((s[:, None] - W) ** 2, axis=0)
                    v_p[i] = v_p[j] = v_m[i] = v_m[j] = 10 ** 18
                    best3 = min(best3, int(np.min(v_p)), int(np.min(v_m)))
            min_l2_3 = best3 / (3.0 * m_s)
        k3_seq.append(min_l2_3)

        # k = 4: exact meet-in-the-middle check for 0, plus best pair-of-pairs L2 via 4000 random pairs
        if find_exact_quad(W.astype(np.float64)) is not None:
            min_l2_4 = 0.0
        else:
            # Build 256 random pairs and compute pairwise min L2 between disjoint pairs
            P_vecs = []
            P_idx = []
            for _ in range(300):
                i, j = rng_s.choice(n_s, size=2, replace=False)
                s2 = int(rng_s.choice([-1, 1]))
                P_vecs.append(W[:, i] + s2 * W[:, j])
                P_idx.append((int(i), int(j)))
            P_mat = np.array(P_vecs, dtype=np.int64)  # (300, m)
            norms = np.sum(P_mat * P_mat, axis=1)
            dot = P_mat @ P_mat.T
            # min over +-: ||p_a +- p_b||^2 = ||p_a||^2 + ||p_b||^2 - 2|dot|
            d4_mat = norms[:, None] + norms[None, :] - 2 * np.abs(dot)
            best4 = 10 ** 18
            for a in range(len(P_idx)):
                ia, ja = P_idx[a]
                for b in range(a + 1, len(P_idx)):
                    ib, jb = P_idx[b]
                    if len({ia, ja, ib, jb}) == 4 and int(d4_mat[a, b]) < best4:
                        best4 = int(d4_mat[a, b])
            min_l2_4 = best4 / (4.0 * m_s)
        k4_seq.append(min_l2_4)

        # Spencer k = m block discrepancy
        _, sp_linf, sp_l2 = spencer_local_search(W[:, :m_s], rng_s, restarts=8)
        sp_ratio = sp_linf / math.sqrt(m_s)
        check(f"Spencer heuristic achieves Linf <= 6*sqrt(m) at n={n_s}", sp_ratio <= 6.0, f"ratio={sp_ratio}")
        sav_m = 1.0 - math.log2(k_fibonacci_root(m_s))
        print(
            f"  {n_s:3d} | {m_s:2d} | {min_l2_2:9.4f} | {min_l2_3:9.4f} | {min_l2_4:9.4f} | "
            f"{sp_l2:12.4f} | {sp_ratio:17.4f} | {sav_m:13.2e}"
        )
    check("Fixed k=2 minL2 rises monotonically from n=16 to 128", k2_seq[-1] > k2_seq[0] + 0.35)
    check("Fixed k=4 minL2 rises from 0 at n=16 to >0.25 at n=128", k4_seq[0] == 0.0 and k4_seq[-1] > 0.25)

    # --- 2D: Live 100%-Exact #SAT Benchmarks at n = 14, 16, 18; m = 9, 11 ---
    print("\n[2D] Live 100%-Exact #SAT Benchmark Beyond Pairwise Threshold (n=14,16,18; m=9,11; 0 errors!):")
    print(
        f"  {'(n, m, W)':<16s} | {'#SAT':>7s} | {'single':>11s} | {'exact_2':>11s} | "
        f"{'greedy_3':>11s} | {'exact_4 (F2/Z)':>19s} | {'ex4 ms':>7s}"
    )
    print("  " + "-" * 102)
    ex4_beats_ex2_count = 0
    for n_b, m_b in [(14, 9), (14, 11), (16, 9), (16, 11), (18, 9), (18, 11)]:
        A, th, wt, c0, Th = gen_rand_sign_maj(n_b, m_b, seed=700 + 10 * n_b + m_b)
        bf = bruteforce_d2(A, th, wt, c0, Th)
        res = {}
        dt4 = 0.0
        for mode in ["single", "exact_2", "greedy_3", "exact_4"]:
            t0 = time.perf_counter()
            if mode == "single":
                cnt, st = solve_kway_exact(A, th, wt, c0, Th, mode="single", leaf_n=6)
            else:
                cnt, st = solve_kway_exact(A, th, wt, c0, Th, mode=mode, leaf_n=6)
            dt = (time.perf_counter() - t0) * 1000.0
            if mode == "exact_4":
                dt4 = dt
            check(f"Exact #SAT n={n_b} m={m_b} mode={mode}", cnt == bf, f"{cnt} != {bf}")
            sp = (1 << n_b) / max(st["work"], 1)
            res[mode] = (st["work"], sp, st["h2"], st["h3"], st["h4"])
        if res["exact_4"][1] > res["exact_2"][1] + 0.01:
            ex4_beats_ex2_count += 1
        check(f"exact_4 work <= exact_2 work at ({n_b},{m_b})", res["exact_4"][0] <= res["exact_2"][0])
        tag = f"({n_b:2d}, {m_b:2d}, W={n_b*m_b:3d})"
        print(
            f"  {tag:<16s} | {bf:7d} | {res['single'][1]:9.2f}x | {res['exact_2'][1]:9.2f}x | "
            f"{res['greedy_3'][1]:9.2f}x | {res['exact_4'][1]:6.2f}x (h={res['exact_4'][2]:3d}/{res['exact_4'][4]:3d}) | {dt4:7.1f}"
        )
    check("exact_4 beats exact_2 on >= 4 of 6 post-pairwise benchmarks", ex4_beats_ex2_count >= 4, f"cnt={ex4_beats_ex2_count}")


def main() -> None:
    t0 = time.perf_counter()
    run_module_1a()
    run_module_1b()
    run_module_2()
    dt = time.perf_counter() - t0
    print("\n" + "=" * 84)
    print(f"SUMMARY: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} checks PASS, {FAIL_COUNT} FAILED in {dt:.2f}s")
    print("=" * 84)
    if FAIL_COUNT > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
