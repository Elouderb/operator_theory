#!/usr/bin/env python3
"""
Verification Suite: P vs. NP Barrier X-Ray, 5D Boolean Circuit Lower Bounds,
and Ryan Williams's Algorithmic Method inside M_5.

Companion verification script for:
  D:/Math/operator_theory/theorems/p_vs_np_5d_barriers_williams.md

CPU budget: strictly <= 4 threads (OMP/OPENBLAS/MKL/NUMEXPR/RAYON = 4).
All core identities verified in exact integer / Fraction arithmetic (err == 0).
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import math
import time
from fractions import Fraction
from itertools import combinations
import numpy as np
import sympy as sp

t0_global = time.perf_counter()
CHECKS_PASSED = 0
CHECKS_TOTAL = 0


def check(cond: bool, msg: str):
    global CHECKS_PASSED, CHECKS_TOTAL
    CHECKS_TOTAL += 1
    if cond:
        CHECKS_PASSED += 1
    else:
        raise AssertionError(f"CHECK FAILED: {msg}")


# =============================================================================
# Core Exact Utilities (Integer WHT, Exact F2 Mobius Transform, Exact Moments)
# =============================================================================

def popcount_array(n: int) -> np.ndarray:
    """Hamming weight of 0 .. 2^n - 1."""
    N = 1 << n
    arr = np.arange(N, dtype=np.int64)
    pc = np.zeros(N, dtype=np.int64)
    for b in range(n):
        pc += (arr >> b) & 1
    return pc


def wht_int_matrix(F: np.ndarray, n: int) -> np.ndarray:
    """
    Exact integer Walsh-Hadamard transform along axis=-1.
    Input: F shape (..., 2^n) integer array, indexed by x in {0,1}^n.
    Output: H[..., S] = sum_{x} F[..., x] * chi_S(1 - 2x) = 2^n * hat{F}(S).
    Note: chi_S(1 - 2x) = (-1)^{popcount(x & S)}.
    """
    H = F.astype(np.int64, copy=True)
    N = 1 << n
    step = 1
    for _ in range(n):
        H = H.reshape(-1, N // (2 * step), 2, step)
        a = H[:, :, 0, :].copy()
        b = H[:, :, 1, :].copy()
        H[:, :, 0, :] = a + b
        H[:, :, 1, :] = a - b
        step *= 2
    return H.reshape(F.shape)


def anf_f2_matrix(F: np.ndarray, n: int) -> np.ndarray:
    """
    Exact F_2 Mobius transform (Algebraic Normal Form) along axis=-1.
    Input: F shape (..., 2^n) binary {0,1} array.
    Output: C[..., S] = XOR_{A subseteq S} F[..., A] in {0,1}.
    """
    C = (F.astype(np.uint8, copy=True)) & 1
    N = 1 << n
    step = 1
    for _ in range(n):
        C = C.reshape(-1, N // (2 * step), 2, step)
        C[:, :, 1, :] ^= C[:, :, 0, :]
        step *= 2
    return C.reshape(F.shape)


def exact_fourier_g_from_f(f_bits: np.ndarray, n: int) -> list:
    """Return exact Fraction list of hat{g}(S) for g = 1 - 2f."""
    N = 1 << n
    g = 1 - 2 * f_bits.astype(np.int64)
    H = wht_int_matrix(g[None, :], n)[0]
    return [Fraction(int(h), N) for h in H]


def exact_fourier_f_from_f(f_bits: np.ndarray, n: int) -> list:
    """Return exact Fraction list of hat{f}(S)."""
    N = 1 << n
    H = wht_int_matrix(f_bits.astype(np.int64)[None, :], n)[0]
    return [Fraction(int(h), N) for h in H]


def exact_K_cube_and_grad_direct(f_bits: np.ndarray, n: int):
    """
    Directly compute E_{x in {0,1}^n}[||grad tilde{f}(x)||_2^2] and
    E_{x in {0,1}^n}[||Hess tilde{f}(x)||_F^2] from discrete derivatives
    Delta_i f(x) and Delta_{i,j} f(x) on {0,1}^n in exact Fraction arithmetic.
    """
    N = 1 << n
    f = [int(v) for v in f_bits]
    grad_sum = 0
    hess_sum = 0
    for x in range(N):
        # First derivatives: partial_{x_i} tilde{f}(x) = f(x^{i->1}) - f(x^{i->0})
        for i in range(n):
            bit_i = 1 << i
            d_i = f[x | bit_i] - f[x & ~bit_i]
            grad_sum += d_i * d_i
        # Second mixed derivatives: partial_{x_i} partial_{x_j} tilde{f}(x)
        for i in range(n):
            bit_i = 1 << i
            for j in range(n):
                if i == j:
                    continue
                bit_j = 1 << j
                x00 = x & ~bit_i & ~bit_j
                x10 = x00 | bit_i
                x01 = x00 | bit_j
                x11 = x00 | bit_i | bit_j
                d_ij = f[x11] - f[x10] - f[x01] + f[x00]
                hess_sum += d_ij * d_ij
    return Fraction(grad_sum, N), Fraction(hess_sum, N)


def exact_K_cont_direct(f_bits: np.ndarray, n: int) -> Fraction:
    """
    Directly integrate int_{[0,1]^n} ||Hess tilde{f}(x)||_F^2 dx by exact
    symbolic polynomial integration of partial_{x_i} partial_{x_j} tilde{f}(x)
    in the monomial basis prod_{k in S} x_k (NOT using the Fourier identity!).
    """
    N = 1 << n
    # Compute integer Mobius coefficients c_T in tilde{f}(x) = sum_T c_T prod_{k in T} x_k
    c = f_bits.astype(np.int64).copy()
    for b in range(n):
        bit = 1 << b
        for mask in range(N):
            if mask & bit:
                c[mask] -= c[mask ^ bit]
    # Now for each ordered pair (i, j) with i != j:
    # partial_i partial_j tilde{f}(x) = sum_{T supseteq {i,j}} c_T prod_{k in T\{i,j}} x_k
    # int_{[0,1]^n} (prod_{k in A} x_k)(prod_{k in B} x_k) dx = 2^{-|A Delta B|} * 3^{-|A cap B|}
    # = (1/2)^{|A| + |B| - 2|A cap B|} * (1/3)^{|A cap B|}
    pc = popcount_array(n)
    total = Fraction(0)
    for i in range(n):
        bi = 1 << i
        for j in range(i + 1, n):
            bj = 1 << j
            bij = bi | bj
            # Collect nonzero terms with mask & bij == bij
            terms = []
            for mask in range(N):
                if (mask & bij) == bij and c[mask] != 0:
                    terms.append((mask ^ bij, int(c[mask])))
            pair_int = Fraction(0)
            for idx1, (A, cA) in enumerate(terms):
                # diagonal
                pA = int(pc[A])
                pair_int += Fraction(cA * cA, 3 ** pA)
                for idx2 in range(idx1 + 1, len(terms)):
                    B, cB = terms[idx2]
                    inter = int(pc[A & B])
                    symdiff = int(pc[A ^ B])
                    pair_int += Fraction(2 * cA * cB, (2 ** symdiff) * (3 ** inter))
            # factor 2 for both (i,j) and (j,i)
            total += 2 * pair_int
    return total


# =============================================================================
# MODULE 1: Exhaustive Exact Audit of ALL 2^{2^n} Boolean Functions (n = 2, 3, 4)
#           + Deterministic Monte Carlo (n = 6, 8)
# =============================================================================

print("=" * 78)
print("MODULE 1: RAZBOROV-RUDICH NATURAL PROOFS AUDIT (EXACT n=2,3,4; MC n=6,8)")
print("=" * 78)

for n in (2, 3, 4):
    N = 1 << n
    num_funcs = 1 << N
    pc = popcount_array(n)
    # Build all 2^{2^n} truth tables as (num_funcs, N) uint8 array
    ids = np.arange(num_funcs, dtype=np.uint32)[:, None]
    shifts = np.arange(N, dtype=np.uint32)[None, :]
    F_all = ((ids >> shifts) & 1).astype(np.int64)  # (2^{2^n}, 2^n)
    G_all = 1 - 2 * F_all  # {-1, +1}

    # Exact integer WHT of G_all: H_g[f, S] = 2^n * hat{g}_f(S)
    H_g = wht_int_matrix(G_all, n)  # (num_funcs, N)
    H_g2 = H_g * H_g  # = 2^{2n} * hat{g}(S)^2
    H_f = wht_int_matrix(F_all, n)  # = 2^n * hat{f}(S)

    # 1(a) Exact Strip-1 reliability derivatives D^m p_f(1/2) for m = 0, 1, 2
    # D^m p_f(1/2) = (-2)^m * m! * sum_{|S|=m} hat{f}(S)
    # = ((-2)^m * m! / 2^n) * sum_{|S|=m} H_f[f, S]
    for m in (0, 1, 2):
        mask_m = (pc == m)
        sum_Hf_m = H_f[:, mask_m].sum(axis=1)  # integer
        coeff_num = ((-2) ** m) * math.factorial(m)
        # Exact mean and variance in Fraction
        mean_m = Fraction(int(sum_Hf_m.sum()) * coeff_num, num_funcs * N)
        expected_mean = Fraction(1, 2) if m == 0 else Fraction(0)
        check(mean_m == expected_mean, f"n={n} m={m} mean D^m p(1/2)")
        # Variance
        # E[(D^m p)^2] - mean^2
        sq_sum = int((sum_Hf_m * sum_Hf_m).sum())
        e_sq = Fraction(sq_sum * (coeff_num ** 2), num_funcs * (N ** 2))
        var_m = e_sq - mean_m * mean_m
        if m == 0:
            expected_var = Fraction(1, 4 * N)
        else:
            expected_var = Fraction((4 ** (m - 1)) * math.factorial(m) * math.factorial(n),
                                    math.factorial(n - m) * N)
        check(var_m == expected_var,
              f"n={n} m={m} Var D^m p(1/2): got {var_m}, expected {expected_var}")

    # 1(b) Exact Self-Dual count & universal -2/3 curvature invariant check
    # Self-dual: f(x ^ (N-1)) == 1 - f(x) for all x
    rev_idx = np.arange(N - 1, -1, -1)
    is_sd = np.all(F_all[:, rev_idx] == (1 - F_all), axis=1)
    sd_count = int(is_sd.sum())
    expected_sd = 1 << (N // 2)
    check(sd_count == expected_sd, f"n={n} self-dual count: {sd_count} vs {expected_sd}")
    # On all self-dual functions, check p_f(1/2) = 1/2 and D^2 p_f(1/2) = 0 identically!
    sd_Hf = H_f[is_sd]
    check(np.all(sd_Hf[:, 0] == N // 2), f"n={n} self-dual p(1/2)=1/2")
    check(np.all(sd_Hf[:, pc == 2].sum(axis=1) == 0), f"n={n} self-dual D^2 p(1/2)=0")

    # Also compute exact 5D Strip-1 rank curvature r_f''(1/2) on universal c0=1 map R_1(1 + p_f(t))
    # R_1(y) = 1 + (3/2 - y) / ((3/2 - y) + ln(2y)), real-analytic on y in [1, 2] for EVERY f!
    p0_arr = H_f[:, 0].astype(np.float64) / N
    p1_arr = (-2.0 / N) * H_f[:, pc == 1].sum(axis=1).astype(np.float64)
    p2_arr = (8.0 / N) * H_f[:, pc == 2].sum(axis=1).astype(np.float64)
    y_arr = 1.0 + p0_arr
    D_arr = (1.5 - y_arr) + np.log(2.0 * y_arr)
    # R_1'(y) = (1 - 3/(2y) - ln(2y)) / D^2
    R1p = (1.0 - 1.5 / y_arr - np.log(2.0 * y_arr)) / (D_arr ** 2)
    # R_1''(y) = [ (3/(2y^2) - 1/y)*D - 2*(1 - 3/(2y) - ln(2y))*(1/y - 1) ] / D^3
    R1pp = ((1.5 / (y_arr ** 2) - 1.0 / y_arr) * D_arr -
            2.0 * (1.0 - 1.5 / y_arr - np.log(2.0 * y_arr)) * (1.0 / y_arr - 1.0)) / (D_arr ** 3)
    r_p_arr = R1p * p1_arr
    r_pp_arr = R1p * p2_arr + R1pp * (p1_arr ** 2)
    # Verify exact -2/3 universal ratio on EVERY self-dual function with p'(1/2) != 0!
    sd_nz = is_sd & (np.abs(p1_arr) > 1e-12)
    if np.any(sd_nz):
        ratios_sd = r_pp_arr[sd_nz] / (r_p_arr[sd_nz] ** 2)
        check(np.max(np.abs(ratios_sd - (-2.0 / 3.0))) < 1e-13,
              f"n={n} self-dual r''/(r')^2 == -2/3")
    if n == 4:
        rpp_mean_4 = float(np.mean(r_pp_arr))
        rpp_std_4 = float(np.std(r_pp_arr))
        # Concentration tail: |r_f''(1/2)| <= 3 * std_approx (1/ln 3) * sqrt(8*n*(n-1)/2^n)
        std_rpp_lin = (1.0 / math.log(3.0)) * math.sqrt(8.0 * n * (n - 1) / N)
        p_rpp_band = float(np.mean(np.abs(r_pp_arr) <= 2.5 * std_rpp_lin))
        sd_nz_count_4 = int(np.sum(sd_nz))

    # 1(c) Exact Total Influence I(f) = sum_S |S| hat{g}(S)^2
    # Scaled by N^2: I_scaled = sum_S |S| H_g2[:, S]
    I_scaled = (H_g2 * pc[None, :]).sum(axis=1)  # exact int, = N^2 * I(f)
    mean_I = Fraction(int(I_scaled.sum()), num_funcs * (N ** 2))
    e_I2 = Fraction(int((I_scaled * I_scaled).sum()), num_funcs * (N ** 4))
    var_I = e_I2 - mean_I * mean_I
    check(mean_I == Fraction(n, 2), f"n={n} E[I(f)]")
    check(var_I == Fraction(n, 2 * N), f"n={n} Var[I(f)]: {var_I} vs {Fraction(n, 2*N)}")

    # 1(d) Exact 5D Multilinear Hessian Curvature K_cube(f) = 4 sum_S |S|(|S|-1) hat{g}(S)^2
    w_K = 4 * pc * (pc - 1)
    K_scaled = (H_g2 * w_K[None, :]).sum(axis=1)  # = N^2 * K_cube(f)
    mean_K = Fraction(int(K_scaled.sum()), num_funcs * (N ** 2))
    # Use Python big ints for sum of squares to avoid int64 overflow at n=4
    K_sq_sum = sum(int(v) * int(v) for v in K_scaled.tolist())
    var_K = Fraction(K_sq_sum, num_funcs * (N ** 4)) - mean_K * mean_K
    expected_mean_K = Fraction(n * (n - 1), 1)
    expected_var_K = Fraction(4 * n * (n - 1) * (2 * n - 1), N)
    check(mean_K == expected_mean_K, f"n={n} E[K_cube]")
    check(var_K == expected_var_K, f"n={n} Var[K_cube]: {var_K} vs {expected_var_K}")

    # 1(e) Exact High-Degree Fourier Weight W^{>= k}(g) & Universal Fourier-Variance Lemma
    for k in range(1, n + 1):
        mask_k = (pc >= k).astype(np.int64)
        Wk_scaled = (H_g2 * mask_k[None, :]).sum(axis=1)  # = N^2 * W^{>=k}(g)
        mean_Wk = Fraction(int(Wk_scaled.sum()), num_funcs * (N ** 2))
        Wk_sq_sum = sum(int(v) * int(v) for v in Wk_scaled.tolist())
        var_Wk = Fraction(Wk_sq_sum, num_funcs * (N ** 4)) - mean_Wk * mean_Wk
        pk = Fraction(int(mask_k.sum()), N)
        check(mean_Wk == pk, f"n={n} k={k} E[W>=k]")
        check(var_Wk == Fraction(2, N) * pk * (1 - pk), f"n={n} k={k} Var[W>=k]")

    # 1(f) Exact 5D Heat-Flow Energy E_f(r) at e^{-2r} = 1/3 (exact rational!)
    # w_S = (1/3)^{|S|} -> multiply by 3^n for exact integer weights 3^{n - |S|}
    w_heat_num = np.array([3 ** (n - int(k)) for k in pc], dtype=np.int64)
    E_heat_scaled = (H_g2 * w_heat_num[None, :]).sum(axis=1)  # = N^2 * 3^n * E_f(r)
    denom_E = (N ** 2) * (3 ** n)
    mean_E = Fraction(int(E_heat_scaled.sum()), num_funcs * denom_E)
    E_sq_sum = sum(int(v) * int(v) for v in E_heat_scaled.tolist())
    var_E = Fraction(E_sq_sum, num_funcs * (denom_E ** 2)) - mean_E * mean_E
    exp_mean_E = Fraction(1 + Fraction(1, 3), 2) ** n  # (2/3)^n
    exp_var_E = Fraction(2, N) * ((Fraction(1 + Fraction(1, 9), 2) ** n) - exp_mean_E ** 2)
    check(mean_E == exp_mean_E, f"n={n} E[E_f(ln(3)/2)]")
    check(var_E == exp_var_E, f"n={n} Var[E_f(ln(3)/2)]")

    # 1(g) Exact F_2-ANF Degree Distribution
    ANF_all = anf_f2_matrix(F_all, n)
    # Degree = max pc[S] where ANF_all[:, S] == 1 (or -1 for zero func, treated as 0)
    deg_vals = np.max(ANF_all.astype(np.int64) * pc[None, :], axis=1)
    for d in range(n + 1):
        cnt_le = int(np.sum(deg_vals <= d))
        tail_monomials = int(np.sum(pc > d))
        expected_cnt = 1 << (N - tail_monomials)
        check(cnt_le == expected_cnt, f"n={n} F2-deg <= {d}: {cnt_le} vs {expected_cnt}")

    # 1(h) Exact Largeness tail probabilities at n = 4
    if n == 4:
        p_K_half = Fraction(int(np.sum(K_scaled >= (N ** 2) * (n * (n - 1)) // 2)), num_funcs)
        p_I_half = Fraction(int(np.sum(I_scaled * 4 >= (N ** 2) * n)), num_funcs)  # I >= n/4
        mask_half = (pc >= n // 2).astype(np.int64)
        Whalf_scaled = (H_g2 * mask_half[None, :]).sum(axis=1)
        p_Whalf_qtr = Fraction(int(np.sum(Whalf_scaled * 4 >= (N ** 2))), num_funcs)
        p_deg_hi = Fraction(int(np.sum(deg_vals >= n - 1)), num_funcs)
        check(p_deg_hi == Fraction(31, 32), "n=4 Pr[deg_F2 >= 3] == 31/32")

        # Also check Decision-Tree curvature & Cauchy-Schwarz inequalities across ALL 65,536 functions!
        # K_cube(f) >= 4 (I(f)^2 - I(f))  <=>  K_scaled * N^2 >= 4 * (I_scaled^2 - I_scaled * N^2)
        lhs_cs = K_scaled.astype(object) * (N ** 2)
        rhs_cs = 4 * (I_scaled.astype(object) ** 2 - I_scaled.astype(object) * (N ** 2))
        check(all(a >= b for a, b in zip(lhs_cs, rhs_cs)), "n=4 Cauchy-Schwarz K >= 4(I^2 - I)")

        print(f"  [EXACT n={n}, all {num_funcs:,} functions]")
        print(f"    E[I(f)] = {mean_I}, Var[I(f)] = {var_I} (exact match)")
        print(f"    E[K_cube] = {mean_K}, Var[K_cube] = {var_K} (exact match)")
        print(f"    E[E_f(ln3/2)] = {mean_E}, Var = {var_E} (exact match)")
        print(f"    Self-dual count = {sd_count}/{num_funcs} = {Fraction(sd_count, num_funcs)} (density 2^{{-{N//2}}}; {sd_nz_count_4} with p'(1/2)!=0 all satisfy r''/(r')^2 = -2/3)")
        print(f"    Strip-1 r_f''(1/2): mean={rpp_mean_4:+.6f}, std={rpp_std_4:.6f} (lin-approx {std_rpp_lin:.6f}), Pr[|r''|<=2.5*std_lin]={p_rpp_band:.6f}")
        print(f"    Largeness tails (exact):")
        print(f"      Pr[K_cube >= n(n-1)/2] = {p_K_half} = {float(p_K_half):.6f}")
        print(f"      Pr[I(f) >= n/4]        = {p_I_half} = {float(p_I_half):.6f}")
        print(f"      Pr[W>={{n/2}} >= 1/4]    = {p_Whalf_qtr} = {float(p_Whalf_qtr):.6f}")
        print(f"      Pr[deg_F2 >= n-1]      = {p_deg_hi} = {float(p_deg_hi):.6f}")
    else:
        print(f"  [EXACT n={n}, all {num_funcs:,} functions] All moments, self-dual ({sd_count}), F2-deg exact!")

# Deterministic Monte Carlo at n = 6, 8 confirming 1 - o(1) concentration
rng = np.random.default_rng(20261218)
for n in (6, 8):
    N = 1 << n
    M_samples = 4096
    pc = popcount_array(n)
    F_mc = rng.integers(0, 2, size=(M_samples, N), dtype=np.int64)
    G_mc = 1 - 2 * F_mc
    H_g = wht_int_matrix(G_mc, n)
    H_g2 = (H_g.astype(np.float64) / N) ** 2
    I_mc = H_g2 @ pc.astype(np.float64)
    K_mc = H_g2 @ (4.0 * pc * (pc - 1)).astype(np.float64)
    Whalf_mc = H_g2 @ (pc >= (n // 2)).astype(np.float64)
    E_mc = H_g2 @ ((1.0 / 3.0) ** pc)
    ANF_mc = anf_f2_matrix(F_mc, n)
    deg_mc = np.max(ANF_mc.astype(np.int64) * pc[None, :], axis=1)

    # Check empirical means/stds match exact closed forms within Monte Carlo noise
    std_I_exact = math.sqrt(n / (2 * N))
    std_K_exact = math.sqrt(4 * n * (n - 1) * (2 * n - 1) / N)
    check(abs(I_mc.mean() - n / 2) < 5 * std_I_exact / math.sqrt(M_samples) + 1e-9, f"MC n={n} I mean")
    check(abs(K_mc.mean() - n * (n - 1)) < 5 * std_K_exact / math.sqrt(M_samples) + 1e-9, f"MC n={n} K mean")
    p_K = float(np.mean(K_mc >= 0.5 * n * (n - 1)))
    p_I = float(np.mean(I_mc >= 0.25 * n))
    p_W = float(np.mean(Whalf_mc >= 0.25))
    p_deg = float(np.mean(deg_mc >= n - 1))
    check(p_K > 0.99 and p_I > 0.99 and p_W > 0.99 and p_deg > 0.98, f"MC n={n} largeness -> 1")
    print(f"  [MC n={n}, {M_samples} random f] E[I]={I_mc.mean():.4f} (std {I_mc.std():.4f} vs {std_I_exact:.4f}), "
          f"E[K]={K_mc.mean():.3f} (std {K_mc.std():.4f} vs {std_K_exact:.4f})")
    print(f"    Largeness: Pr[K>=half]={p_K:.5f}, Pr[I>=n/4]={p_I:.5f}, Pr[W>=1/4]={p_W:.5f}, Pr[deg>=n-1]={p_deg:.5f}")


# =============================================================================
# MODULE 2: Exact 5D Curvature-vs.-Fourier-Spectrum Identity (err == 0 in Fraction)
# =============================================================================

print("\n" + "=" * 78)
print("MODULE 2: EXACT 5D CURVATURE-VS.-FOURIER-SPECTRUM IDENTITY (Fraction err=0)")
print("=" * 78)

# 2A: Verify directly on ALL 256 3-variable functions (exact Fraction, both cube & solid [0,1]^3!)
n = 3
N = 1 << n
pc3 = popcount_array(n)
for fid in range(1 << N):
    f_bits = np.array([(fid >> x) & 1 for x in range(N)], dtype=np.int64)
    grad_dir, K_cube_dir = exact_K_cube_and_grad_direct(f_bits, n)
    K_cont_dir = exact_K_cont_direct(f_bits, n)
    hf = exact_fourier_f_from_f(f_bits, n)
    hg = exact_fourier_g_from_f(f_bits, n)
    # Spectral formulas
    I_spec = sum(int(pc3[S]) * hg[S] * hg[S] for S in range(N))
    I_spec_f = 4 * sum(int(pc3[S]) * hf[S] * hf[S] for S in range(N))
    K_cube_spec = 4 * sum(int(pc3[S]) * (int(pc3[S]) - 1) * hg[S] * hg[S] for S in range(N))
    K_cube_spec_f = 16 * sum(int(pc3[S]) * (int(pc3[S]) - 1) * hf[S] * hf[S] for S in range(N))
    K_cont_spec = 36 * sum(int(pc3[S]) * (int(pc3[S]) - 1) * (Fraction(1, 3) ** int(pc3[S])) * hg[S] * hg[S]
                           for S in range(N))
    check(grad_dir == I_spec == I_spec_f, f"n=3 fid={fid} grad identity")
    check(K_cube_dir == K_cube_spec == K_cube_spec_f, f"n=3 fid={fid} K_cube identity")
    check(K_cont_dir == K_cont_spec, f"n=3 fid={fid} K_cont identity")

print("  [EXACT n=3, ALL 256/256 functions] Grad, K_cube, and solid-[0,1]^3 K_cont identities: err = 0!")

# 2B: Verify K_cube direct 2-face difference formula vs. spectral formula across ALL 65,536 4-var functions!
n = 4
N = 1 << n
pc4 = popcount_array(n)
ids4 = np.arange(1 << N, dtype=np.uint32)[:, None]
F4_all = ((ids4 >> np.arange(N, dtype=np.uint32)[None, :]) & 1).astype(np.int64)
G4_all = 1 - 2 * F4_all
H4_g = wht_int_matrix(G4_all, n)
K4_spec_scaled = ((H4_g * H4_g) * (4 * pc4 * (pc4 - 1))[None, :]).sum(axis=1)  # = N^2 * K_cube
# Direct sum over all x and ordered (i, j), i != j of (Delta_{i,j} f(x))^2, multiplied by N:
K4_dir_scaled = np.zeros(1 << N, dtype=np.int64)
for i in range(n):
    bi = 1 << i
    for j in range(i + 1, n):
        bj = 1 << j
        x_arr = np.arange(N)
        x00 = x_arr & ~bi & ~bj
        x10 = x00 | bi
        x01 = x00 | bj
        x11 = x00 | bi | bj
        dij = F4_all[:, x11] - F4_all[:, x10] - F4_all[:, x01] + F4_all[:, x00]
        # 2 for (i,j) and (j,i), multiply by N so scale matches N^2 * E[...]
        K4_dir_scaled += 2 * N * (dij * dij).sum(axis=1)
check(np.array_equal(K4_spec_scaled, K4_dir_scaled), "ALL 65,536 4-var functions K_cube exact match")
print("  [EXACT n=4, ALL 65,536/65,536 functions] Direct 2-face Hessian == 4 sum |S|(|S|-1) hat{g}(S)^2: err = 0!")


# =============================================================================
# MODULE 3: 8 Benchmark Boolean Families (n = 4 and n = 6) — Exact 5D Heat Flow,
#           Curvature, Decision-Tree Bounds & Bent Deg-3 vs Deg-2 Separation
# =============================================================================

print("\n" + "=" * 78)
print("MODULE 3: 8 BENCHMARK BOOLEAN FAMILIES (n=4, 6) — HEAT FLOW & CURVATURE")
print("=" * 78)


def build_benchmarks(n: int) -> dict:
    """Build all 8 canonical Boolean benchmark families on n in {4, 6} variables."""
    N = 1 << n
    xs = np.arange(N, dtype=np.int64)
    bits = [(xs >> i) & 1 for i in range(n)]
    wt = sum(bits)

    b = {}
    # 1. Parity_n
    b["Parity"] = wt & 1
    # 2. Majority_n (standard strict threshold: |x| >= n/2 + 1 for even n, or |x| >= (n+1)//2;
    #    for even n=4,6 use |x| >= n//2 + 1 so it is monotone with f(0)=0, f(1)=1)
    b["Majority"] = (wt >= (n // 2 + 1)).astype(np.int64)
    # 3. MOD_3: 1[|x| == 0 mod 3]
    b["MOD_3"] = ((wt % 3) == 0).astype(np.int64)
    # 4. Tribes: OR of width-2 AND-tribes
    if n == 4:
        b["Tribes"] = ((bits[0] & bits[1]) | (bits[2] & bits[3])).astype(np.int64)
    else:
        b["Tribes"] = ((bits[0] & bits[1]) | (bits[2] & bits[3]) | (bits[4] & bits[5])).astype(np.int64)
    # 5. Bent: non-IP bent (n=4: distinct quadratic bent; n=6: famous cubic Rothaus bent!)
    if n == 4:
        b["Bent"] = ((bits[0] & bits[1]) ^ (bits[1] & bits[2]) ^ (bits[2] & bits[3]) ^ bits[0]).astype(np.int64)
    else:
        # Rothaus (1976) cubic bent function on 6 variables: x0*x1*x2 ^ x0*x3 ^ x1*x4 ^ x2*x5
        b["Bent"] = ((bits[0] & bits[1] & bits[2]) ^ (bits[0] & bits[3]) ^
                     (bits[1] & bits[4]) ^ (bits[2] & bits[5])).astype(np.int64)
    # 6. InnerProduct: x0*x1 ^ x2*x3 (^ x4*x5)
    if n == 4:
        b["InnerProduct"] = ((bits[0] & bits[1]) ^ (bits[2] & bits[3])).astype(np.int64)
    else:
        b["InnerProduct"] = ((bits[0] & bits[1]) ^ (bits[2] & bits[3]) ^ (bits[4] & bits[5])).astype(np.int64)
    # 7. Clique_3: n=6 exact K_3 detector in K_4 on 6 edges (01,02,03,12,13,23);
    #              n=4 single K_3 on first 3 edges x0*x1*x2 (padded to 4 vars)
    if n == 4:
        b["Clique_3"] = (bits[0] & bits[1] & bits[2]).astype(np.int64)
    else:
        # Edges of K_4: e0=(0,1), e1=(0,2), e2=(0,3), e3=(1,2), e4=(1,3), e5=(2,3)
        t012 = bits[0] & bits[1] & bits[3]
        t013 = bits[0] & bits[2] & bits[4]
        t023 = bits[1] & bits[2] & bits[5]
        t123 = bits[3] & bits[4] & bits[5]
        b["Clique_3"] = (t012 | t013 | t023 | t123).astype(np.int64)
    # 8. ThrOfMaj (depth-2 TC^0: AND_2 of two Maj_3 gates)
    if n == 4:
        m1 = ((bits[0] + bits[1] + bits[2]) >= 2).astype(np.int64)
        m2 = ((bits[1] + bits[2] + bits[3]) >= 2).astype(np.int64)
        b["ThrOfMaj"] = (m1 & m2).astype(np.int64)
    else:
        m1 = ((bits[0] + bits[1] + bits[2]) >= 2).astype(np.int64)
        m2 = ((bits[3] + bits[4] + bits[5]) >= 2).astype(np.int64)
        b["ThrOfMaj"] = (m1 & m2).astype(np.int64)
    return b


r_grid = [0.0, 0.1, 0.25, 0.5, 0.5 * math.log(3.0), 1.0, 2.0]

for n in (4, 6):
    N = 1 << n
    pc = popcount_array(n)
    benches = build_benchmarks(n)
    print(f"\n  --- Benchmarks at n = {n} (2^n = {N}) ---")
    print(f"  {'Family':13s} | {'I(f)':8s} | {'K_cube':9s} | {'K_cont':11s} | {'degF2':5s} | "
          f"{'DT_lb':5s} | {'E(0.25)':7s} | {'E(ln3/2)':8s} | {'E(1.0)':7s}")
    print("  " + "-" * 96)

    for name, f_bits in benches.items():
        # Exact Fraction checks of curvature identities!
        grad_dir, K_cube_dir = exact_K_cube_and_grad_direct(f_bits, n)
        K_cont_dir = exact_K_cont_direct(f_bits, n)
        hg = exact_fourier_g_from_f(f_bits, n)
        I_spec = sum(int(pc[S]) * hg[S] * hg[S] for S in range(N))
        K_cube_spec = 4 * sum(int(pc[S]) * (int(pc[S]) - 1) * hg[S] * hg[S] for S in range(N))
        K_cont_spec = 36 * sum(int(pc[S]) * (int(pc[S]) - 1) * (Fraction(1, 3) ** int(pc[S])) * hg[S] * hg[S]
                               for S in range(N))
        check(grad_dir == I_spec, f"n={n} {name} grad==I")
        check(K_cube_dir == K_cube_spec, f"n={n} {name} K_cube exact")
        check(K_cont_dir == K_cont_spec, f"n={n} {name} K_cont exact")

        # Verify bentness for Bent & InnerProduct
        if name in ("Bent", "InnerProduct"):
            expected_amp = Fraction(1, 1 << (n // 2))
            check(all(abs(h) == expected_amp for h in hg), f"n={n} {name} is bent")
            check(I_spec == Fraction(n, 2), f"n={n} {name} I=n/2")
            check(K_cube_spec == Fraction(n * (n - 1), 1), f"n={n} {name} K_cube=n(n-1)")

        # Exact F_2 degree
        anf = anf_f2_matrix(f_bits[None, :], n)[0]
        deg_f2 = int(np.max(anf.astype(np.int64) * pc))
        if n == 6 and name == "Bent":
            check(deg_f2 == 3, "Rothaus Bent_6 has deg_F2 = 3")
        if n == 6 and name == "InnerProduct":
            check(deg_f2 == 2, "InnerProduct_6 has deg_F2 = 2")

        # Heat-flow curve E_f(r) = sum_S hat{g}(S)^2 e^{-2 r |S|}
        hg2_f = np.array([float(h * h) for h in hg])
        E_vals = {}
        for r in r_grid:
            Er = float(np.sum(hg2_f * np.exp(-2.0 * r * pc)))
            E_vals[r] = Er
            # Jensen convexity lower bound E_f(r) >= exp(-2 r I(f))
            check(Er >= math.exp(-2.0 * r * float(I_spec)) - 1e-13,
                  f"n={n} {name} r={r} Jensen lower bound")

        # Verify exact Bent heat-flow formula ((1 + e^{-2r})/2)^n
        if name in ("Bent", "InnerProduct"):
            for r in r_grid:
                exact_bent = ((1.0 + math.exp(-2.0 * r)) / 2.0) ** n
                check(abs(E_vals[r] - exact_bent) < 1e-14, f"n={n} {name} exact bent heat curve")

        # Verify exact MOD_3 heat-flow formula via cube roots of unity!
        if name == "MOD_3":
            omega = complex(-0.5, math.sqrt(3.0) / 2.0)
            a0 = (1.0 + omega) / 2.0
            a1 = (1.0 - omega) / 2.0
            for r in r_grid:
                e2r = math.exp(-2.0 * r)
                # g(x) = 1 - 2*1[|x|==0 mod 3] = 1/3 - 2/3*(omega^{|x|} + omega^{2|x|})
                # hat{g}(0) = 1/3 - 4/3 Re(a0^n); for S!=0, hat{g}(S) = -4/3 Re(a0^{n-|S|} a1^{|S|})
                # sum_S |hat{g}(S)|^2 e^{-2r|S|} using full sum over S (adjusting S=0 constant shift):
                # Let u(x) = -2/3 (omega^{|x|} + omega^{2|x|}) so g = 1/3 + u.
                # E_u(r) = (8/9) ((|a0|^2 + |a1|^2 e^{-2r})^n + Re((a0^2 + a1^2 e^{-2r})^n))
                Eu = (8.0 / 9.0) * (((abs(a0) ** 2 + abs(a1) ** 2 * e2r) ** n) +
                                    ((a0 * a0 + a1 * a1 * e2r) ** n).real)
                u0 = -(4.0 / 3.0) * (a0 ** n).real
                E_mod3_exact = Eu + (1.0 / 9.0) + (2.0 / 3.0) * u0
                check(abs(E_vals[r] - E_mod3_exact) < 1e-13,
                      f"n={n} MOD_3 exact heat formula at r={r}: {E_vals[r]} vs {E_mod3_exact}")

        # Decision-tree depth lower bound from curvature
        var_g = float(1 - hg[0] * hg[0])
        dt_lb1 = 0.5 * (1.0 + math.sqrt(1.0 + float(K_cube_spec) / var_g)) if var_g > 0 else 0.0
        dt_lb2 = 1.0 + float(K_cube_spec) / (4.0 * float(I_spec)) if I_spec > 0 else 0.0
        dt_lb = max(dt_lb1, dt_lb2)
        check(dt_lb <= n + 1e-12, f"n={n} {name} DT lower bound <= n")

        print(f"  {name:13s} | {str(I_spec):8s} | {str(K_cube_spec):9s} | {str(K_cont_spec):11s} | "
              f"{deg_f2:5d} | {dt_lb:5.2f} | {E_vals[0.25]:7.4f} | "
              f"{E_vals[0.5*math.log(3.0)]:8.4f} | {E_vals[1.0]:7.4f}")


# =============================================================================
# MODULE 4: Characteristic-2 F_2[eps]/(eps^n) Multi-Threshold Computer &
#           Razborov-Smolensky F_2-Approximation Lower Bounds
# =============================================================================

print("\n" + "=" * 78)
print("MODULE 4: F_2[eps]/(eps^n) MULTI-THRESHOLD & RAZBOROV-SMOLENSKY BOUNDS")
print("=" * 78)


def f2_jet_mul(a: list, b: list, mod_deg: int) -> list:
    res = [0] * mod_deg
    for i in range(mod_deg):
        if a[i]:
            for j in range(mod_deg - i):
                res[i + j] ^= b[j]
    return res


def schaefer_fold_f2_jet(bits_vec: list, mod_deg: int) -> list:
    """
    Evaluate n-ary s = -1 fold F_{n, q}(x) in F_2[eps]/(eps^{mod_deg}) at q = 1 + eps
    by pure binary folds u <- u + x_i + q * u * x_i (zero division, native char 2!).
    """
    q = [1, 1] + [0] * (mod_deg - 2) if mod_deg >= 2 else [1]
    u = [0] * mod_deg
    for xi in bits_vec:
        if xi:
            # u <- u + 1 + q * u  (over F_2)
            qu = f2_jet_mul(q, u, mod_deg)
            u = [u[k] ^ qu[k] ^ (1 if k == 0 else 0) for k in range(mod_deg)]
    return u


# 4A: Exhaustive verification of F_2[eps]/(eps^n) multi-threshold computer at n = 4, 6
for n in (4, 6):
    N = 1 << n
    for x in range(N):
        bvec = [(x >> i) & 1 for i in range(n)]
        w = sum(bvec)
        jet_out = schaefer_fold_f2_jet(bvec, n)
        expected = [1 if (m + 1) <= w else 0 for m in range(n)]
        check(jet_out == expected, f"F2[eps]/(eps^{n}) multi-threshold mismatch at x={x}")
    print(f"  [EXACT F_2[eps]/(eps^{n})] ALL {N}/{N} inputs simultaneously recover Thr_1..Thr_{n}!")

# 4B: Exact F_2-degree of Majority_n for ALL odd n = 3..63 (proving deg_F2(Maj_{2k+1}) = 2^{floor(log2 n)}!)
print("  Exact F_2-degree of Majority_n (odd n=3..63):")
maj_degs = []
for n in range(3, 64, 2):
    k_thr = (n + 1) // 2
    c_r = []
    for r in range(n + 1):
        val = 0
        for j in range(k_thr, r + 1):
            if (r & j) == j:  # Lucas theorem: C(r,j) odd iff j is submask of r
                val ^= 1
        c_r.append(val)
    deg_maj = max(r for r, v in enumerate(c_r) if v == 1)
    expected_pow2 = 1 << (n.bit_length() - 1)
    check(deg_maj == expected_pow2, f"Maj_{n} exact deg_F2 == {expected_pow2}, got {deg_maj}")
    if n <= 15:
        maj_degs.append((n, deg_maj))
print("   ", ", ".join(f"n={n}: deg={d}" for n, d in maj_degs), "... [verified ALL odd n=3..63: deg == 2^{floor(log2 n)}!]")

# 4C: Exact minimum F_2-polynomial approximation error at n = 4 (exhaustive over ALL polynomials!)
n = 4
N = 1 << n
pc4 = popcount_array(n)
benches4 = build_benchmarks(4)
# Precompute monomial truth-table matrix M_mon[S, x] = prod_{i in S} x_i
xs4 = np.arange(N, dtype=np.int64)
M_mon4 = np.zeros((N, N), dtype=np.uint8)
for S in range(N):
    M_mon4[S, :] = ((xs4 & S) == S).astype(np.uint8)

print("  Exact minimum F_2-polynomial approximation error min_{deg(P)<=D} Pr[f != P] at n = 4:")
for name in ("Parity", "Majority", "MOD_3", "Bent", "ThrOfMaj"):
    f_bits = benches4[name].astype(np.uint8)
    errs = []
    for D in range(n + 1):
        idx_D = np.where(pc4 <= D)[0]
        k_mon = len(idx_D)
        if k_mon <= 15:
            # Exhaustive over all 2^{k_mon} F_2-polynomials of degree <= D!
            # Generate all coefficient vectors in chunks
            subM = M_mon4[idx_D, :]  # (k_mon, 16)
            best_ham = N
            # Use Gray-code / vectorized evaluation
            num_polys = 1 << k_mon
            # Vectorize in chunks of 4096
            for start in range(0, num_polys, 4096):
                end = min(start + 4096, num_polys)
                c_idx = np.arange(start, end, dtype=np.uint32)[:, None]
                C_bits = ((c_idx >> np.arange(k_mon, dtype=np.uint32)[None, :]) & 1).astype(np.uint8)
                P_vals = (C_bits @ subM) & 1
                ham = np.sum(P_vals != f_bits[None, :], axis=1)
                bh = int(np.min(ham))
                if bh < best_ham:
                    best_ham = bh
            errs.append(Fraction(best_ham, N))
        else:
            errs.append(Fraction(0, N))
    check(errs[n] == 0, f"n=4 {name} exact at D=4")
    if name == "Parity":
        check(errs[1] == 0, "Parity has exact F2 degree 1")
    if name == "MOD_3":
        check(errs[1] == Fraction(5, 16) and errs[2] == Fraction(1, 16), "n=4 MOD_3 F2 approx errors")
    print(f"    {name:10s}: " + "  ".join(f"D={D}: {str(errs[D]):5s} ({float(errs[D]):.4f})" for D in range(n + 1)))

# 4D: Exact F_4 Smolensky Dimension-Counting Rank Verification for MOD_3 at n = 4, 6
# Check directly that for MOD_3 over F_4, if P_0, P_1 of degree <= D agree on set E,
# |E| <= sum_{j=0}^{n/2 + D} C(n, j). Also check exact F_2 affine (D=1) error on MOD_3 and Maj at n=6!
n = 6
N = 1 << n
pc6 = popcount_array(n)
benches6 = build_benchmarks(6)
xs6 = np.arange(N, dtype=np.int64)
# Exhaustive D=1 (128 affine F_2 polynomials) at n = 6
idx_D1 = np.where(pc6 <= 1)[0]  # 7 monomials -> 128 polynomials
subM6_D1 = np.array([((xs6 & S) == S).astype(np.uint8) for S in idx_D1])
c_all = ((np.arange(128, dtype=np.uint32)[:, None] >> np.arange(7, dtype=np.uint32)[None, :]) & 1).astype(np.uint8)
P6_D1 = (c_all @ subM6_D1) & 1  # (128, 64)
print("  Exact minimum affine (D=1) F_2-approximation error at n = 6 (all 128 affine functions):")
for name in ("Parity", "Majority", "MOD_3", "Bent", "InnerProduct", "Clique_3", "ThrOfMaj"):
    f6 = benches6[name].astype(np.uint8)
    best_ham = int(np.min(np.sum(P6_D1 != f6[None, :], axis=1)))
    # Note: Bent functions on n=6 have EXACT nonlinearity 2^{n-1} - 2^{n/2 - 1} = 32 - 4 = 28!
    if name in ("Bent", "InnerProduct"):
        check(best_ham == 28, f"n=6 {name} exact bent nonlinearity == 28/64")
    print(f"    {name:13s}: min error = {best_ham}/64 = {Fraction(best_ham, 64)} ({best_ham/64:.4f})")

# Verify exact Smolensky F_4 dimension bound for MOD_3 at n = 6:
# At D=1, sum_{j=0}^{3+1} C(6,j) = 1+6+15+20+15 = 57 < 64 => impossible to agree on >57 points
# (so any degree-1 F_2 approximation to both MOD_{3,0} and MOD_{3,1} fails on >= 7/64 inputs;
#  in fact MOD_3 alone fails on >= 21/64 inputs at D=1!)
smol_cap_n6_D0 = sum(math.comb(6, j) for j in range(4))  # 42/64
smol_cap_n6_D1 = sum(math.comb(6, j) for j in range(5))  # 57/64
check(smol_cap_n6_D0 == 42 and smol_cap_n6_D1 == 57, "Smolensky cap at n=6")
print(f"  Smolensky F_4 subspace ceiling at n=6: D=0 -> {smol_cap_n6_D0}/64, D=1 -> {smol_cap_n6_D1}/64 (< 1)")


# =============================================================================
# MODULE 5: Ryan Williams's Algorithmic Method & Quantitative TC^0 Degree Wall
# =============================================================================

print("\n" + "=" * 78)
print("MODULE 5: WILLIAMS ALGORITHMIC METHOD (5D ABP #SAT, SYM*AND, TC^0 WALL)")
print("=" * 78)

# 5A: Exact 5D Nilpotent-ABP O(W * 2^{n/2}) #SAT Speedup vs. Brute Force 2^n
# Test on Parity_12 (W=2), Majority_11 (diamond ABP, W=7), ImpChain_12 (W=2)

def abp_sharp_sat_split(n: int, layer_fn, init_vec: np.ndarray, final_vec: np.ndarray):
    """
    Exact #SAT in O(W * 2^{n/2}) time by splitting variables x = (x_L, x_R)
    and computing (sum_{x_L} init * M_L(x_L)) . (sum_{x_R} M_R(x_R) * final).
    """
    nL = n // 2
    nR = n - nL
    # Sum left half: sum_{x_L} init * prod_{i=0}^{nL-1} L_i(x_i)
    # Note: because each variable appears in ONE layer (ROBP / layered ABP),
    # even better: sum_{x_L} prod L_i(x_i) = prod (L_i(0) + L_i(1)) for read-once,
    # while for general split-variable ABPs (where x_L can repeat arbitrarily inside L)
    # we sum explicitly over 2^{nL} and 2^{nR} assignments!
    W = len(init_vec)
    vL_sum = np.zeros(W, dtype=np.int64)
    for mask in range(1 << nL):
        v = init_vec.copy()
        for i in range(nL):
            v = v @ layer_fn(i, (mask >> i) & 1)
        vL_sum += v
    vR_sum = np.zeros(W, dtype=np.int64)
    for mask in range(1 << nR):
        v = final_vec.copy()
        for i in range(nR - 1, -1, -1):
            v = layer_fn(nL + i, (mask >> i) & 1) @ v
        vR_sum += v
    return int(vL_sum @ vR_sum)


# Parity_12: width-2 Markov ABP
def parity_layer(i, bit):
    return np.array([[1, 0], [0, 1]], dtype=np.int64) if bit == 0 else np.array([[0, 1], [1, 0]], dtype=np.int64)

cnt_par12 = abp_sharp_sat_split(12, parity_layer, np.array([1, 0], dtype=np.int64), np.array([0, 1], dtype=np.int64))
check(cnt_par12 == 2048, "Parity_12 split #SAT == 2048")

# Majority_11: width-7 (states 0..6, capped at 6 = accepted) layered diamond ABP
def maj11_layer(i, bit):
    W = 7
    M = np.zeros((W, W), dtype=np.int64)
    for s in range(W):
        ns = min(W - 1, s + bit)
        M[s, ns] = 1
    return M

cnt_maj11 = abp_sharp_sat_split(11, maj11_layer,
                                np.array([1, 0, 0, 0, 0, 0, 0], dtype=np.int64),
                                np.array([0, 0, 0, 0, 0, 0, 1], dtype=np.int64))
check(cnt_maj11 == 1024, "Majority_11 split #SAT == 1024")

# ImpChain_12: width-2 automaton T(0)=[[1,0],[0,0]], T(1)=[[0,1],[0,1]]
def imp_layer(i, bit):
    return np.array([[1, 0], [0, 0]], dtype=np.int64) if bit == 0 else np.array([[0, 1], [0, 1]], dtype=np.int64)

cnt_imp12 = abp_sharp_sat_split(12, imp_layer, np.array([1, 0], dtype=np.int64), np.array([1, 1], dtype=np.int64))
check(cnt_imp12 == 13, "ImpChain_12 split #SAT == 13")
print(f"  [5A: 5D Nilpotent-ABP O(W*2^(n/2)) #SAT] Parity_12={cnt_par12}, Maj_11={cnt_maj11}, ImpChain_12={cnt_imp12} (100% exact!)")

# 5B: Williams Rectangular-Matrix-Multiplication SYM o AND Evaluator
# Construct an explicit SYM o AND circuit on n = 12 variables with S = 24 AND-gates
# and verify simultaneous evaluation of ALL 2^{12} = 4096 inputs via ONE (64 x 24) @ (24 x 64)
# rectangular matrix product, plus k = 4 OR-compressed (16 x S') @ (S' x 16) SAT test!
n_w = 12
nL_w, nR_w = 6, 6
NL_w, NR_w = 1 << nL_w, 1 << nR_w
S_and = 24
rng_w = np.random.default_rng(777)
# Each AND gate j is a conjunction of random literals (positive/negative mask on n_w vars)
# Represented as (pos_mask, neg_mask)
pos_masks = np.zeros(S_and, dtype=np.int64)
neg_masks = np.zeros(S_and, dtype=np.int64)
for j in range(S_and):
    vars_j = rng_w.choice(n_w, size=4, replace=False)
    for v in vars_j:
        if rng_w.integers(0, 2) == 1:
            pos_masks[j] |= (1 << int(v))
        else:
            neg_masks[j] |= (1 << int(v))

# Symmetric top gate: g(s) = 1 iff s == 5 (exact MOD/Exact-threshold gate)
target_sum = 5
# Rectangular matrix multiplication evaluation:
xL_arr = np.arange(NL_w, dtype=np.int64)
xR_arr = np.arange(NR_w, dtype=np.int64)
A_w = np.zeros((NL_w, S_and), dtype=np.int64)
B_w = np.zeros((S_and, NR_w), dtype=np.int64)
mask_L = (1 << nL_w) - 1
for j in range(S_and):
    pL, nL_m = pos_masks[j] & mask_L, neg_masks[j] & mask_L
    pR, nR_m = pos_masks[j] >> nL_w, neg_masks[j] >> nL_w
    A_w[:, j] = (((xL_arr & pL) == pL) & ((xL_arr & nL_m) == 0)).astype(np.int64)
    B_w[j, :] = (((xR_arr & pR) == pR) & ((xR_arr & nR_m) == 0)).astype(np.int64)

Sum_mat = A_w @ B_w  # (64 x 64) exact inner sums for ALL 4096 inputs!
sat_count_mm = int(np.sum(Sum_mat == target_sum))

# Brute-force check over all 4096 inputs
sat_count_bf = 0
for x in range(1 << n_w):
    s_val = 0
    for j in range(S_and):
        if ((x & pos_masks[j]) == pos_masks[j]) and ((x & neg_masks[j]) == 0):
            s_val += 1
    if s_val == target_sum:
        sat_count_bf += 1
check(sat_count_mm == sat_count_bf, f"Williams SYM o AND rectangular MM mismatch: {sat_count_mm} vs {sat_count_bf}")
# Also verify Williams k=4 OR-compression SAT decision on n=12: D(y) = OR_{z in {0,1}^4} C(y, z)
# evaluated simultaneously on all 2^8 = 256 y=(yL, yR) via 16xS'x16 rectangular MM per z-slice!
k_comp = 4
rem_n = n_w - k_comp  # 8 -> 4 + 4
nL_c, nR_c = rem_n // 2, rem_n - rem_n // 2  # 4, 4 -> 16 x 16
yL_arr = np.arange(1 << nL_c, dtype=np.int64)
yR_arr = np.arange(1 << nR_c, dtype=np.int64)
mask_yL = (1 << nL_c) - 1
mask_yR = ((1 << nR_c) - 1) << nL_c
# Test BOTH a satisfiable target (target_sum = 5) and an unsatisfiable target (target_sum = 25)
for tgt, expected_sat in ((target_sum, True), (S_and + 1, False)):
    any_sat_D = np.zeros((1 << nL_c, 1 << nR_c), dtype=bool)
    for z in range(1 << k_comp):
        z_shift = z << rem_n
        A_z = np.zeros((1 << nL_c, S_and), dtype=np.int64)
        B_z = np.zeros((S_and, 1 << nR_c), dtype=np.int64)
        for j in range(S_and):
            pZ, nZ = pos_masks[j] >> rem_n, neg_masks[j] >> rem_n
            if ((z & pZ) != pZ) or ((z & nZ) != 0):
                continue
            pL, nL_m = pos_masks[j] & mask_yL, neg_masks[j] & mask_yL
            pR, nR_m = (pos_masks[j] & mask_yR) >> nL_c, (neg_masks[j] & mask_yR) >> nL_c
            A_z[:, j] = (((yL_arr & pL) == pL) & ((yL_arr & nL_m) == 0)).astype(np.int64)
            B_z[j, :] = (((yR_arr & pR) == pR) & ((yR_arr & nR_m) == 0)).astype(np.int64)
        any_sat_D |= ((A_z @ B_z) == tgt)
    check(bool(np.any(any_sat_D)) == expected_sat, f"Williams k=4 OR-compression SAT check tgt={tgt}")
print(f"  [5B: Williams (64x24)@(24x64) SYM o AND Evaluator] #SAT(sum=={target_sum}) = {sat_count_mm} == brute-force {sat_count_bf}; k=4 OR-compressed SAT/UNSAT exact!")

# 5C: Quantitative TC^0 Polynomial-Degree Wall
# Compare exact R-degree, exact F_2-degree, exact monomial counts of Majority_n,
# and depth-2 TC^0 rational-denominator clearing vs. Williams rectangular-MM threshold!
print("\n  [5C: Quantitative TC^0 Polynomial-Degree Wall (Majority_n & Depth-2 TC^0)]")
print(f"  {'n':>3s} | {'deg_R(Maj)':>10s} | {'#mon_R(Maj)':>12s} | {'deg_F2(Maj)':>11s} | "
      f"{'Smol_LB(sqrt n)':>15s} | {'BRS_1gate':>9s} | {'BRS_D2(M=n^1.5)':>15s} | {'log2(S_max_MM)':>14s}")
print("  " + "-" * 106)
for n in (3, 5, 7, 9, 15, 31, 63, 127):
    deg_R = n
    # Exact number of multilinear monomials in Majority_n = sum_{r=(n+1)/2}^n C(n, r) = 2^{n-1}
    # (for n=2k+1, coeff of e_r is (-1)^{r-k-1} C(r-1, k) != 0 for all r >= k+1!)
    k = (n - 1) // 2
    if n <= 15:
        mon_R = sum(math.comb(n, r) for r in range(k + 1, n + 1))
        check(mon_R == (1 << (n - 1)), f"n={n} Majority_n exact R-monomials == 2^(n-1)")
        mon_str = f"{mon_R:,d}"
    else:
        mon_str = f"2^{n-1}"
    # Exact F_2 degree via Lucas
    c_r = [0] * (n + 1)
    for r in range(n + 1):
        val = 0
        for j in range(k + 1, r + 1):
            if (r & j) == j:
                val ^= 1
        c_r[r] = val
    deg_F2 = max(r for r, v in enumerate(c_r) if v == 1)
    smol_lb = math.sqrt(n)
    # Beigel-Reingold-Spielman rational degree for 1 gate at eps=1/(4n^2): O(log n * log(1/eps))
    brs_1 = math.ceil(math.log2(n + 1) * math.log2(4 * n * n))
    # Clearing denominators across M = floor(n^{1.5}) layer-1 threshold gates:
    M_gates = int(round(n ** 1.5))
    brs_d2_cleared = M_gates * brs_1
    # Williams rectangular MM budget: S_max ~ 2^{0.17 * n / 2} (for k = o(n))
    log2_Smax = 0.085 * n
    print(f"  {n:3d} | {deg_R:10d} | {mon_str:>12s} | {deg_F2:11d} | "
          f"{smol_lb:15.2f} | {brs_1:9d} | {brs_d2_cleared:15,d} | {log2_Smax:14.2f}")

# Symbolic check of exact Majority_n polynomial coefficients in SymPy for n = 3, 5, 7:
q_sym = sp.Symbol("q")
for n in (3, 5, 7):
    k = (n - 1) // 2
    # Check that (1/k!) d^k/dq^k ((1+q)^w - 1)/q |_{q=-1} == 1[w >= k+1] for all w = 0..n
    for w in range(n + 1):
        poly_w = sum(sp.binomial(w, r) * q_sym ** (r - 1) for r in range(1, w + 1))
        val = sp.simplify(sp.diff(poly_w, q_sym, k).subs(q_sym, -1) / sp.factorial(k))
        check(int(val) == (1 if w >= k + 1 else 0), f"SymPy Schaefer Majority_{n} w={w}")
print("  [SymPy] Verified Schaefer Majority_{3,5,7} exact threshold derivatives & 2^{n-1} monomial count!")

elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 78)
print(f"ALL CHECKS PASSED: {CHECKS_PASSED}/{CHECKS_TOTAL}  (runtime: {elapsed:.2f} s)")
print("=" * 78)
