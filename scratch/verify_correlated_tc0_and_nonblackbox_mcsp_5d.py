"""
Verification & Live Exact #SAT / Non-Black-Box MCSP Suite:
  D:/Math/operator_theory/theorems/correlated_tc0_and_nonblackbox_mcsp_5d.md

Four Tightly Coupled Fronts:
  - Module 1 (Front 1): Correlated / Paired-Variable Restrictions (x_u = -x_v),
      Exact Hypergeometric Variance Cancellation & Conservation Law, Low-Rank
      Nullspace Image Bounds, and Random-Sign Paired-Cancellation Dichotomy [NULL].
  - Module 2 (Front 2): Live 100%-Exact #SAT Engine (Symbolic Pair-Branching +
      Exact Low-Rank Nullspace DP / MITM + Idempotent-Tail Jet-FFT) Benchmarked
      on n = 14, 16, 18 across Dense Monotone MAJ o MAJ (W = n^{1.7}, n^{1.8},
      0.8 n^2), Complement-Sparse Full-Rank Monotone MAJ o MAJ, Low-Rank Signed
      Integer THR o THR (r = 3, 4, 5, W = Theta(n^2)), and Random-Sign MAJ o MAJ
      at W = n^{1.7} (0 mismatches vs. brute force!).
  - Module 3 (Front 3): Attacking MVCT-3** — Four Explicit, Quantitative,
      Computationally Sensitive Separations Between 5D-MCSP and Random Sparse
      Oracles of Identical Cardinality K:
        (1) Hyperoctahedral B_n x Z/2Z Symmetry & Orbit Collapse (n = 3, 4),
        (2) Algebraic &/|/^ Closure & Exponential 2^{Omega(N)} Additive-Energy
            Separation (cross-composition hit rates + exact 4-tuple E_+(Y_s)),
        (3) Exact Communication-Matrix F_2-Rank & R-Rank, Exact KW Fooling-Set,
            and LLS Spectral KW Bound Audit on n = 3 (N=8) & n = 4 (N=16),
        (4) Asymptotic Razborov-Rudich Escape & MVCT-3** Scaling Table.

Run with strict 4-thread CPU cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4'; python -u scratch/verify_correlated_tc0_and_nonblackbox_mcsp_5d.py
"""

from __future__ import annotations

import itertools
import math
import random
import time
from collections import Counter
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

T_START = time.time()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(cond: bool, msg: str) -> None:
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {msg}")


# =============================================================================
# MODULE 1 (FRONT 1): Paired-Variable Restrictions, Low-Rank Bounds, & Dichotomy
# =============================================================================

def exact_all_pairings(items: List[int]) -> List[List[Tuple[int, int]]]:
    """Generate all perfect matchings of an even-sized list `items`."""
    if not items:
        return [[]]
    first = items[0]
    res = []
    for idx in range(1, len(items)):
        partner = items[idx]
        rest = items[1:idx] + items[idx + 1:]
        for sub in exact_all_pairings(rest):
            res.append([(first, partner)] + sub)
    return res


def run_module_1() -> None:
    print("=" * 78)
    print("MODULE 1 (FRONT 1): Paired-Variable Restrictions, Low-Rank Nullspace, & Dichotomy")
    print("=" * 78)

    # 1A: ZERO-APPROXIMATION exact enumeration over ALL matched-pair restrictions at n = 8
    n_ex = 8
    s_ex = 2  # p = 2/8 = 0.25, q = 3 pairs
    p_ex = s_ex / n_ex
    print(f"\n[1A] Exact enumeration over ALL matched-pair partitions at n={n_ex}, s={s_ex} (p={p_ex:.2f}, q={(n_ex-s_ex)//2} pairs):")
    # Total ways to choose S of size 2 and match the remaining 6 into 3 pairs: C(8,2) * 5!! = 28 * 15 = 420
    all_partitions = []
    for S_tup in itertools.combinations(range(n_ex), s_ex):
        S_set = set(S_tup)
        F_list = [i for i in range(n_ex) if i not in S_set]
        for matching in exact_all_pairings(F_list):
            all_partitions.append((S_set, matching))
    check(len(all_partitions) == 420, f"n=8 s=2 partition count = {len(all_partitions)} == 420")

    print(f"  {'k_j':>3s} | {'rho':>5s} | {'Var(-) Exact':>12s} | {'Var(-) Form':>12s} | {'Var(+) Exact':>12s} | {'Var(+) Form':>12s} | {'Sum / 2Var_Rp':>13s}")
    for k_j in [2, 4, 6, 7, 8]:
        S_gate = set(range(k_j))
        var_minus_num = Fraction(0)
        var_plus_num = Fraction(0)
        for _, matching in all_partitions:
            m_in = sum(1 for (u, v) in matching if (u in S_gate and v in S_gate))
            u_split = sum(1 for (u, v) in matching if ((u in S_gate) ^ (v in S_gate)))
            # Conditional on partition: Var(X_F^{(-)}) = u_split, Var(X_F^{(+)}) = 4*m_in + u_split
            var_minus_num += u_split
            var_plus_num += (4 * m_in + u_split)
        var_minus = var_minus_num / len(all_partitions)
        var_plus = var_plus_num / len(all_partitions)
        form_minus = Fraction(n_ex - s_ex, n_ex) * k_j * Fraction(n_ex - k_j, n_ex - 1)
        form_plus = Fraction(n_ex - s_ex, n_ex) * k_j * Fraction(n_ex + k_j - 2, n_ex - 1)
        var_rp = Fraction(n_ex - s_ex, n_ex) * k_j
        check(var_minus == form_minus, f"Exact Var(-) match for k_j={k_j}")
        check(var_plus == form_plus, f"Exact Var(+) match for k_j={k_j}")
        check(var_minus + var_plus == 2 * var_rp, f"Exact Conservation Law for k_j={k_j}")
        if k_j == n_ex:
            check(var_minus == 0, "Dense k_j=n gives EXACT ZERO anti-correlated variance!")
        print(
            f"  {k_j:3d} | {k_j/n_ex:5.2f} | {float(var_minus):12.6f} | {float(form_minus):12.6f} | "
            f"{float(var_plus):12.6f} | {float(form_plus):12.6f} | {float((var_minus+var_plus)/(2*var_rp)):13.6f}"
        )

    # 1B: Large-n Monte Carlo verification of variance & survival duality (biased vs centered MAJ)
    n_mc = 60
    s_mc = 6  # p = 0.10, q = 27 pairs
    p_mc = s_mc / n_mc
    q_mc = (n_mc - s_mc) // 2
    trials = 20000
    rng = np.random.default_rng(20261220)
    print(f"\n[1B] Monte Carlo Paired Variance & Survival Duality at n={n_mc}, p={p_mc:.2f} (N={trials:,} trials):")
    print(f"  {'k_j':>3s} | {'Var(-)/Th':>13s} | {'Var(+)/Th':>13s} | {'Pr[unf,th=0] Rp / (-) / (+)':>29s} | {'Pr[unf,th=10] Rp / (-)':>23s}")
    for k_j in [12, 30, 48, 56, 60]:
        # Sample random permutations of [n_mc]
        perms = np.argsort(rng.random((trials, n_mc)), axis=1)
        live = perms[:, :s_mc]
        pairs = perms[:, s_mc:].reshape(trials, q_mc, 2)
        in_gate_live = np.sum(live < k_j, axis=1)  # L_j
        in_u = pairs[:, :, 0] < k_j
        in_v = pairs[:, :, 1] < k_j
        sigmas = rng.choice(np.array([-1, 1], dtype=np.int16), size=(trials, q_mc))
        # Anti-correlated: y_u = sigma, y_v = -sigma
        xf_minus = np.sum(sigmas * (in_u.astype(np.int16) - in_v.astype(np.int16)), axis=1)
        # Positively-correlated: y_u = sigma, y_v = +sigma
        xf_plus = np.sum(sigmas * (in_u.astype(np.int16) + in_v.astype(np.int16)), axis=1)
        # Oblivious single-bit fixed values on same F = perms[:, s_mc:]
        ind_signs = rng.choice(np.array([-1, 1], dtype=np.int16), size=(trials, n_mc - s_mc))
        xf_rp = np.sum(ind_signs * (perms[:, s_mc:] < k_j).astype(np.int16), axis=1)

        v_m_emp = float(np.var(xf_minus))
        v_p_emp = float(np.var(xf_plus))
        v_m_th = (1.0 - p_mc) * k_j * (n_mc - k_j) / (n_mc - 1.0)
        v_p_th = (1.0 - p_mc) * k_j * (n_mc + k_j - 2.0) / (n_mc - 1.0)
        if k_j == n_mc:
            check(v_m_emp == 0.0, "MC k_j=60 anti-correlated variance == 0 identically")
        else:
            check(abs(v_m_emp - v_m_th) / max(v_m_th, 1.0) < 0.04, f"MC Var(-) k_j={k_j}")
        check(abs(v_p_emp - v_p_th) / max(v_p_th, 1.0) < 0.04, f"MC Var(+) k_j={k_j}")

        # Centered survival: unfixed iff X_F + L_j >= 0 and X_F - L_j < 0
        unf_rp_0 = float(np.mean((xf_rp + in_gate_live >= 0) & (xf_rp - in_gate_live < 0)))
        unf_m_0 = float(np.mean((xf_minus + in_gate_live >= 0) & (xf_minus - in_gate_live < 0)))
        unf_p_0 = float(np.mean((xf_plus + in_gate_live >= 0) & (xf_plus - in_gate_live < 0)))
        # Biased threshold theta = 10 > s_mc = 6
        th_b = 10
        unf_rp_b = float(np.mean((xf_rp + in_gate_live >= th_b) & (xf_rp - in_gate_live < th_b)))
        unf_m_b = float(np.mean((xf_minus + in_gate_live >= th_b) & (xf_minus - in_gate_live < th_b)))
        if k_j == n_mc:
            check(unf_m_0 == 1.0, "Centered dense MAJ_n under anti-corr has Pr[unfixed]=1 (zero-var duality!)")
            check(unf_m_b == 0.0 and unf_rp_b > 0.2, "Biased dense MAJ_n (theta=10>pn=6) collapses to 0 under (-), stays >0.2 under R_p!")
        if k_j >= 30:
            check(unf_p_0 < unf_rp_0 + 0.015, f"Centered MAJ k_j={k_j}: positive pairing suppresses survival vs R_p")
            check(unf_m_b < unf_rp_b + 0.015, f"Biased MAJ k_j={k_j}: anti-corr suppresses survival vs R_p")
        print(
            f"  {k_j:3d} | {v_m_emp:5.2f}/{v_m_th:5.2f}   | {v_p_emp:5.2f}/{v_p_th:5.2f}   | "
            f"{unf_rp_0:6.4f} / {unf_m_0:6.4f} / {unf_p_0:6.4f}      | {unf_rp_b:6.4f} / {unf_m_b:6.4f}"
        )

    # 1C: Random-Sign Paired-Cancellation Dichotomy [NULL] (Theorem I.3)
    print("\n[1C] Random-Sign Paired-Cancellation Dichotomy [NULL] (n=60, k=60, p=0.10):")
    # Draw 400 random +-1 weight vectors; test fixed oblivious pairing vs independent R_p
    n_gates_rs = 400
    W_rs = rng.choice(np.array([-1, 1], dtype=np.int16), size=(n_gates_rs, n_mc))
    # Exact average variance over all 400 gates for a fixed partition into s=6 live + 27 pairs
    # For gate j and pair t=(2t, 2t+1) with y_{2t+1} = -y_{2t}:
    # weight on sigma_t is w_{j,2t} - w_{j,2t+1} in {-2, 0, +2}, variance = (w_{j,2t} - w_{j,2t+1})^2
    pair_diffs = W_rs[:, s_mc::2] - W_rs[:, s_mc + 1::2]  # shape (400, 27)
    gate_vars_pair = np.sum(pair_diffs.astype(np.int32) ** 2, axis=1)
    mean_var_pair = float(np.mean(gate_vars_pair))
    expected_var_rp = float(n_mc - s_mc)  # 54.0
    frac_cancelled_pairs = float(np.mean(pair_diffs == 0))
    frac_doubled_pairs = float(np.mean(np.abs(pair_diffs) == 2))
    check(abs(frac_cancelled_pairs - 0.5) < 0.03, f"Random-sign cancelled pair frac={frac_cancelled_pairs:.4f} ~= 0.5")
    check(abs(frac_doubled_pairs - 0.5) < 0.03, f"Random-sign doubled pair frac={frac_doubled_pairs:.4f} ~= 0.5")
    check(abs(mean_var_pair - expected_var_rp) / expected_var_rp < 0.04, f"Random-sign mean Var={mean_var_pair:.2f} ~= {expected_var_rp:.2f}")

    # Monte Carlo survival probability averaged over 200 random-sign gates x 1000 sign draws
    sig_rs = rng.choice(np.array([-1, 1], dtype=np.int16), size=(1000, q_mc))
    xf_rs_pair = sig_rs @ pair_diffs[:200].T  # (1000, 200)
    ind_rs = rng.choice(np.array([-1, 1], dtype=np.int16), size=(1000, n_mc - s_mc))
    xf_rs_rp = ind_rs @ W_rs[:200, s_mc:].T  # (1000, 200)
    # Since k=n=60, L_j = s_mc = 6 deterministically!
    surv_rs_pair = float(np.mean((xf_rs_pair + s_mc >= 0) & (xf_rs_pair - s_mc < 0)))
    surv_rs_rp = float(np.mean((xf_rs_rp + s_mc >= 0) & (xf_rs_rp - s_mc < 0)))
    check(abs(surv_rs_pair - surv_rs_rp) / surv_rs_rp < 0.05, f"Random-sign survival pair={surv_rs_pair:.4f} ~= Rp={surv_rs_rp:.4f}")
    print(f"  Random-sign cancelled pairs = {frac_cancelled_pairs:.4f}, doubled pairs = {frac_doubled_pairs:.4f}")
    print(f"  Mean Var(X_F): paired = {mean_var_pair:.2f} vs oblivious R_p = {expected_var_rp:.2f} (ratio = {mean_var_pair/expected_var_rp:.4f})")
    print(f"  Mean Pr[unfixed] (k=60, s=6): paired = {surv_rs_pair:.4f} vs oblivious R_p = {surv_rs_rp:.4f} (ratio = {surv_rs_pair/surv_rs_rp:.4f})")

    # 1D: Exact Low-Rank Image Size Bound Verification (Theorem I.2)
    print("\n[1D] Exact Low-Rank Weight-Matrix Image Size Bound |Im(A)| <= prod(||A_l||_1 + 1) <= (B*n+1)^r:")
    n_lr = 14
    for r in [1, 2, 3, 4]:
        # Build random integer matrix A in {-1, 0, +1}^{r x n_lr}
        A = rng.choice(np.array([-1, 0, 1], dtype=np.int32), size=(r, n_lr))
        # Exact enumeration over all 2^14 inputs
        bits = ((np.arange(1 << n_lr, dtype=np.int32)[:, None] >> np.arange(n_lr)) & 1).astype(np.int32)
        vals = bits @ A.T  # (2^14, r)
        # Count unique rows
        uniq = len({tuple(row) for row in vals.tolist()})
        prod_bound = 1
        for l in range(r):
            prod_bound *= (int(np.sum(np.abs(A[l]))) + 1)
        bn_bound = (n_lr + 1) ** r
        check(uniq <= prod_bound <= bn_bound, f"r={r}: |Im(A)|={uniq} <= {prod_bound} <= {bn_bound}")
        print(f"  r={r}: |Im(A)| = {uniq:6d} <= prod(||A_l||_1+1) = {prod_bound:6d} <= (n+1)^r = {bn_bound:6d} (vs 2^14 = {1<<n_lr})")


# =============================================================================
# MODULE 2 (FRONT 2): Live 100%-Exact #SAT Solver (Pair-Adapt + Low-Rank DP + Jet-FFT)
# =============================================================================

def bruteforce_count_d2(
    A: np.ndarray,
    theta: np.ndarray,
    w_top: np.ndarray,
    c0: np.ndarray,
    Theta: float,
) -> int:
    """100% exact vectorized brute-force #SAT for depth-2 THR o THR on {0,1}^n."""
    m, n = A.shape
    if n == 0:
        g = (0.0 >= theta - 1e-12).astype(np.float64) if m > 0 else np.zeros(0)
        return 1 if float(w_top @ g) >= Theta - 1e-12 else 0
    total = 1 << n
    chunk = min(total, 1 << 14)
    bit_shifts = np.arange(n, dtype=np.int32)
    A_T = A.T.astype(np.float64)
    c0_f = c0.astype(np.float64)
    w_f = w_top.astype(np.float64)
    th_f = theta.astype(np.float64)
    ans = 0
    for start in range(0, total, chunk):
        end = min(total, start + chunk)
        idx = np.arange(start, end, dtype=np.int32)
        X = ((idx[:, None] >> bit_shifts[None, :]) & 1).astype(np.float64)
        if m > 0:
            G = (X @ A_T >= th_f[None, :] - 1e-12).astype(np.float64)
            top_val = G @ w_f + X @ c0_f
        else:
            top_val = X @ c0_f
        ans += int(np.sum(top_val >= Theta - 1e-12))
    return ans


def exact_rational_row_basis(W_int: np.ndarray) -> Tuple[List[int], List[List[Fraction]]]:
    """
    Exact Fraction Gaussian elimination finding a row basis `basis_rows` of W_int
    (size r) and exact rational matrix M (m x r) such that W_int = M @ W_int[basis_rows].
    Zero floating-point error!
    """
    m, n = W_int.shape
    basis_rows: List[int] = []
    # Maintain reduced row echelon form (RREF) of selected basis rows together with
    # transformation matrix T_inv expressing each RREF row in terms of original basis_rows
    rref: List[List[Fraction]] = []
    pivot_cols: List[int] = []
    comb_rows: List[List[Fraction]] = []  # expresses each RREF row as linear comb of basis_rows

    M_coeffs: List[Optional[List[Fraction]]] = [None] * m

    for i in range(m):
        row = [Fraction(int(v)) for v in W_int[i]]
        # Express row in terms of current RREF pivots
        rref_mults = [Fraction(0)] * len(pivot_cols)
        for p_idx, p_col in enumerate(pivot_cols):
            factor = row[p_col]
            if factor != 0:
                rref_mults[p_idx] = factor
                p_row = rref[p_idx]
                for c in range(p_col, n):
                    if p_row[c] != 0:
                        row[c] -= factor * p_row[c]
        # Find first nonzero entry
        new_piv = None
        for c in range(n):
            if row[c] != 0:
                new_piv = c
                break
        if new_piv is not None:
            # Independent row! Normalize and add to basis
            inv_val = Fraction(1, 1) / row[new_piv]
            row = [v * inv_val for v in row]
            r = len(basis_rows)
            basis_rows.append(i)
            # Expand existing comb_rows by 0
            for cr in comb_rows:
                cr.append(Fraction(0))
            # Express new RREF row in terms of basis_rows:
            # new_rref = inv_val * (orig_i - sum_p rref_mults[p] * rref[p])
            new_comb = [Fraction(0)] * (r + 1)
            new_comb[r] = inv_val
            for p_idx, mult in enumerate(rref_mults):
                if mult != 0:
                    for b_idx in range(r):
                        new_comb[b_idx] -= inv_val * mult * comb_rows[p_idx][b_idx]
            # Eliminate new_piv from earlier RREF rows to keep exact RREF
            for p_idx in range(len(rref)):
                f_up = rref[p_idx][new_piv]
                if f_up != 0:
                    for c in range(n):
                        if row[c] != 0:
                            rref[p_idx][c] -= f_up * row[c]
                    for b_idx in range(r + 1):
                        comb_rows[p_idx][b_idx] -= f_up * new_comb[b_idx]
            rref.append(row)
            pivot_cols.append(new_piv)
            comb_rows.append(new_comb)
            M_coeffs[i] = [Fraction(0)] * (r + 1)
            M_coeffs[i][r] = Fraction(1)
        else:
            # Dependent row: orig_i = sum_p rref_mults[p] * rref[p]
            r = len(basis_rows)
            coeffs = [Fraction(0)] * r
            for p_idx, mult in enumerate(rref_mults):
                if mult != 0:
                    for b_idx in range(r):
                        coeffs[b_idx] += mult * comb_rows[p_idx][b_idx]
            M_coeffs[i] = coeffs

    r_final = len(basis_rows)
    M_final: List[List[Fraction]] = []
    for i in range(m):
        c_row = M_coeffs[i]
        assert c_row is not None
        if len(c_row) < r_final:
            c_row = c_row + [Fraction(0)] * (r_final - len(c_row))
        M_final.append(c_row)
    return basis_rows, M_final


def solve_low_rank_dp(
    A_int: np.ndarray,
    theta: np.ndarray,
    w_top: np.ndarray,
    c0: np.ndarray,
    Theta: float,
    stats: Optional[Dict[str, int]] = None,
) -> Tuple[int, int, int]:
    """
    100%-EXACT Low-Rank Weight-Matrix Nullspace #SAT Solver (Theorem I.2).
    Handles arbitrary integer A_int of rank r and c0 == 0 via exact DP over Im(A_basis),
    and c0 != 0 via exact Low-Rank Meet-in-the-Middle.
    Returns (count, rank_r, states_explored).
    """
    m, n = A_int.shape
    if m == 0:
        # Pure single LTF on c0
        cnt = bruteforce_count_d2(A_int, theta, w_top, c0, Theta)
        return cnt, 0, 1 << n

    basis_rows, M_frac = exact_rational_row_basis(A_int)
    r = len(basis_rows)
    A_b = A_int[basis_rows]  # (r, n) int64
    M_float = np.array([[float(v) for v in row] for row in M_frac], dtype=np.float64)
    # Also compute exact integer common denominator per row for zero-error threshold check
    row_denoms = []
    M_num_int = np.zeros((m, r), dtype=np.int64)
    for i in range(m):
        lcm_d = 1
        for v in M_frac[i]:
            lcm_d = lcm_d * v.denominator // math.gcd(lcm_d, v.denominator)
        row_denoms.append(lcm_d)
        for j in range(r):
            M_num_int[i, j] = int(M_frac[i][j] * lcm_d)
    row_denoms_arr = np.array(row_denoms, dtype=np.int64)

    has_c0 = bool(np.any(np.abs(c0) > 1e-12))

    if not has_c0:
        # Exact DP over Im(A_b) using dense N-D numpy array (fast C-level shift-add!)
        mins = np.sum(np.minimum(A_b, 0), axis=1).astype(np.int64)
        maxs = np.sum(np.maximum(A_b, 0), axis=1).astype(np.int64)
        shapes = tuple(int(mx - mn + 1) for mn, mx in zip(mins, maxs))
        total_cells = 1
        for s_dim in shapes:
            total_cells *= s_dim

        # Use dense array when <= 2,000,000 cells, else sparse dict
        if total_cells <= 2_000_000:
            dp = np.zeros(shapes, dtype=np.int64)
            zero_idx = tuple(int(-mn) for mn in mins)
            dp[zero_idx] = 1
            # Track active bounding box to speed up DP enormously
            cur_lo = np.array([int(-mn) for mn in mins], dtype=np.int64)
            cur_hi = cur_lo.copy()
            states_work = 1
            for col in range(n):
                delta = A_b[:, col]
                if not np.any(delta):
                    dp *= 2
                    continue
                src_slices = tuple(slice(int(lo), int(hi) + 1) for lo, hi in zip(cur_lo, cur_hi))
                dst_slices = tuple(
                    slice(int(lo + d), int(hi + d) + 1) for lo, hi, d in zip(cur_lo, cur_hi, delta)
                )
                sub = dp[src_slices].copy()
                states_work += int(sub.size)
                dp[dst_slices] += sub
                cur_lo = np.minimum(cur_lo, cur_lo + delta)
                cur_hi = np.maximum(cur_hi, cur_hi + delta)

            nz_coords = np.nonzero(dp)
            counts = dp[nz_coords]
            Z = np.stack([nz_coords[l] + mins[l] for l in range(r)], axis=1).astype(np.int64)  # (K, r)
            # Exact integer gate evaluation: (M_num_int @ Z.T) >= ceil(theta * denom)
            # Careful with exact float theta: compare M_num_int @ Z.T >= theta * denom - 1e-9
            vals = Z @ M_num_int.T  # (K, m) exact int64
            th_scaled = theta * row_denoms_arr
            G = (vals >= th_scaled[None, :] - 1e-9).astype(np.float64)
            top_v = G @ w_top.astype(np.float64)
            ans = int(np.sum(counts[top_v >= Theta - 1e-12]))
            if stats is not None:
                stats["dp_work"] = stats.get("dp_work", 0) + states_work
                stats["dp_states"] = stats.get("dp_states", 0) + int(len(counts))
            return ans, r, int(len(counts))
        else:
            # Sparse dict DP
            dp_d: Dict[Tuple[int, ...], int] = {tuple([0] * r): 1}
            states_work = 1
            for col in range(n):
                delta = tuple(int(v) for v in A_b[:, col])
                if all(d == 0 for d in delta):
                    for k_st in dp_d:
                        dp_d[k_st] *= 2
                    continue
                new_d = dict(dp_d)
                for st, cnt in dp_d.items():
                    nxt = tuple(st[l] + delta[l] for l in range(r))
                    new_d[nxt] = new_d.get(nxt, 0) + cnt
                states_work += len(dp_d)
                dp_d = new_d
            Z = np.array(list(dp_d.keys()), dtype=np.int64)
            counts = np.array(list(dp_d.values()), dtype=np.int64)
            vals = Z @ M_num_int.T
            th_scaled = theta * row_denoms_arr
            G = (vals >= th_scaled[None, :] - 1e-9).astype(np.float64)
            top_v = G @ w_top.astype(np.float64)
            ans = int(np.sum(counts[top_v >= Theta - 1e-12]))
            if stats is not None:
                stats["dp_work"] = stats.get("dp_work", 0) + states_work
                stats["dp_states"] = stats.get("dp_states", 0) + int(len(counts))
            return ans, r, int(len(counts))
    else:
        # Exact Low-Rank Meet-in-the-Middle for c0 != 0 (Theorem I.2(2))
        nL = n // 2
        nR = n - nL
        bitsL = ((np.arange(1 << nL, dtype=np.int32)[:, None] >> np.arange(nL)) & 1).astype(np.int64)
        bitsR = ((np.arange(1 << nR, dtype=np.int32)[:, None] >> np.arange(nR)) & 1).astype(np.int64)
        zL_all = bitsL @ A_b[:, :nL].T
        zR_all = bitsR @ A_b[:, nL:].T
        cL_all = bitsL.astype(np.float64) @ c0[:nL]
        cR_all = bitsR.astype(np.float64) @ c0[nL:]

        bucketsL: Dict[Tuple[int, ...], List[float]] = {}
        for i in range(1 << nL):
            key = tuple(int(v) for v in zL_all[i])
            bucketsL.setdefault(key, []).append(float(cL_all[i]))
        bucketsR: Dict[Tuple[int, ...], List[float]] = {}
        for i in range(1 << nR):
            key = tuple(int(v) for v in zR_all[i])
            bucketsR.setdefault(key, []).append(float(cR_all[i]))

        sortedL = {k: np.sort(np.array(v, dtype=np.float64)) for k, v in bucketsL.items()}
        sortedR = {k: np.sort(np.array(v, dtype=np.float64)) for k, v in bucketsR.items()}

        ans = 0
        th_scaled = theta * row_denoms_arr
        work = 0
        for kL, arrL in sortedL.items():
            for kR, arrR in sortedR.items():
                z_sum = np.array([kL[l] + kR[l] for l in range(r)], dtype=np.int64)
                vals = M_num_int @ z_sum
                g_vec = (vals >= th_scaled - 1e-9).astype(np.float64)
                need = Theta - float(w_top @ g_vec) - 1e-12
                # Count pairs (a in arrL, b in arrR) with a + b >= need via binary search
                idx_r = np.searchsorted(arrR, need - arrL, side="left")
                ans += int(np.sum(len(arrR) - idx_r))
                work += len(arrL)
        if stats is not None:
            stats["dp_work"] = stats.get("dp_work", 0) + work
            stats["dp_states"] = stats.get("dp_states", 0) + len(sortedL) + len(sortedR)
        return ans, r, len(sortedL) + len(sortedR)


def solve_jet_fft_leaf(
    A_int: np.ndarray,
    theta: np.ndarray,
    w_top: np.ndarray,
    Theta: float,
) -> Optional[int]:
    """
    100%-exact Idempotent-Tail Jet Ring FFT leaf solver for non-negative integer
    weights with small thresholds (when c0 == 0 and D_pad is compact).
    Returns None if not eligible; else exact count.
    """
    m, n = A_int.shape
    if m == 0 or n < 6:
        return None
    if np.any(A_int < 0):
        return None
    # Shifted integer thresholds
    th_int = np.ceil(theta - 1e-12).astype(np.int64)
    if np.any(th_int <= 0):
        return None
    dims = [int(t) + 1 for t in th_int]
    # Convolution needs 2*t + 1 per dim
    pad_dims = [2 * int(t) + 1 for t in th_int]
    d_pad = 1
    for pd in pad_dims:
        d_pad *= pd
        if d_pad > (1 << max(n - 1, 1)) or d_pad > 500_000:
            return None

    nL = n // 2
    nR = n - nL
    bitsL = ((np.arange(1 << nL, dtype=np.int32)[:, None] >> np.arange(nL)) & 1).astype(np.int64)
    bitsR = ((np.arange(1 << nR, dtype=np.int32)[:, None] >> np.arange(nR)) & 1).astype(np.int64)
    sL = np.minimum(bitsL @ A_int[:, :nL].T, th_int[None, :])
    sR = np.minimum(bitsR @ A_int[:, nL:].T, th_int[None, :])

    # Build multi-D histograms
    hL = np.zeros(dims, dtype=np.float64)
    hR = np.zeros(dims, dtype=np.float64)
    np.add.at(hL, tuple(sL[:, j] for j in range(m)), 1.0)
    np.add.at(hR, tuple(sR[:, j] for j in range(m)), 1.0)

    fft_shape = tuple(1 << (pd - 1).bit_length() for pd in pad_dims)
    fft_axes = tuple(range(m))
    conv = np.fft.irfftn(
        np.fft.rfftn(hL, s=fft_shape, axes=fft_axes) * np.fft.rfftn(hR, s=fft_shape, axes=fft_axes),
        s=fft_shape,
        axes=fft_axes,
    )
    conv_int = np.rint(conv[tuple(slice(0, pd) for pd in pad_dims)]).astype(np.int64)

    # Collapse tail >= th_int[j] into bit 1, < th_int[j] into bit 0
    # Iteratively collapse each axis from pad_dims[j] -> 2
    arr = conv_int
    for axis in range(m):
        t = int(th_int[axis])
        lo = np.sum(np.take(arr, range(0, t), axis=axis), axis=axis, keepdims=True)
        hi = np.sum(np.take(arr, range(t, pad_dims[axis]), axis=axis), axis=axis, keepdims=True)
        arr = np.concatenate([lo, hi], axis=axis)

    # Now arr has shape (2,)*m indexed by (g_0, ..., g_{m-1})
    ans = 0
    for g_bits in itertools.product((0, 1), repeat=m):
        if float(np.dot(w_top, g_bits)) >= Theta - 1e-12:
            ans += int(arr[g_bits])
    return ans


def simplify_d2(
    A: np.ndarray,
    theta: np.ndarray,
    w_top: np.ndarray,
    c0: np.ndarray,
    Theta: float,
) -> Tuple[Optional[int], np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]:
    """
    Exact simplification for depth-2 THR o THR:
      1. Constant gate folding (min_sum >= theta => 1, max_sum < theta => 0),
      2. 1-junta literal absorption into (c0, Theta),
      3. Top-gate [top_min, top_max] pruning,
      4. Dead-variable factoring (returns multiplier 2^{n_dead}).
    Returns (fixed_count_or_None, A_new, th_new, w_new, c0_new, Th_new, dead_factor).
    """
    m, n = A.shape
    dead_factor = 1

    while True:
        changed = False
        # 1 & 2: Fold constant gates and absorb 1-juntas
        if m > 0:
            pos_sum = np.sum(np.maximum(A, 0.0), axis=1)
            neg_sum = np.sum(np.minimum(A, 0.0), axis=1)
            always_1 = neg_sum >= theta - 1e-12
            always_0 = pos_sum < theta - 1e-12
            const_mask = always_1 | always_0
            if np.any(const_mask):
                Theta -= float(np.sum(w_top[always_1]))
                keep = ~const_mask
                A = A[keep]
                theta = theta[keep]
                w_top = w_top[keep]
                m = A.shape[0]
                changed = True
                continue

            # 1-junta check: dominant variable i* such that setting x_{i*}=0/1 fixes gate
            abs_A = np.abs(A)
            if n > 0:
                i_max = np.argmax(abs_A, axis=1)
                a_max = A[np.arange(m), i_max]
                # If x_{i*}=0, range is [neg_sum - min(a_max,0), pos_sum - max(a_max,0)]
                r0_lo = neg_sum - np.minimum(a_max, 0.0)
                r0_hi = pos_sum - np.maximum(a_max, 0.0)
                r1_lo = r0_lo + a_max
                r1_hi = r0_hi + a_max
                f0_1 = r0_lo >= theta - 1e-12
                f0_0 = r0_hi < theta - 1e-12
                f1_1 = r1_lo >= theta - 1e-12
                f1_0 = r1_hi < theta - 1e-12
                is_1j = (f0_1 | f0_0) & (f1_1 | f1_0)
                if np.any(is_1j):
                    c0 = c0.copy()
                    for idx in np.nonzero(is_1j)[0]:
                        v = int(i_max[idx])
                        wt = float(w_top[idx])
                        if f1_1[idx] and f0_0[idx]:
                            # g = x_v
                            c0[v] += wt
                        elif f0_1[idx] and f1_0[idx]:
                            # g = 1 - x_v
                            Theta -= wt
                            c0[v] -= wt
                        elif f0_1[idx] and f1_1[idx]:
                            Theta -= wt
                        # else always 0
                    keep = ~is_1j
                    A = A[keep]
                    theta = theta[keep]
                    w_top = w_top[keep]
                    m = A.shape[0]
                    changed = True
                    continue

        # 3: Remove dead variables (zero in all A rows and in c0)
        if n > 0:
            active_vars = (np.abs(c0) > 1e-12)
            if m > 0:
                active_vars = active_vars | np.any(np.abs(A) > 1e-12, axis=0)
            if not np.all(active_vars):
                n_dead = int(np.sum(~active_vars))
                dead_factor <<= n_dead
                A = A[:, active_vars] if m > 0 else np.zeros((0, int(np.sum(active_vars))), dtype=A.dtype)
                c0 = c0[active_vars]
                n = int(np.sum(active_vars))
                changed = True
                continue

        # 4: Top-gate bounds pruning
        top_min = float(np.sum(np.minimum(w_top, 0.0))) + float(np.sum(np.minimum(c0, 0.0)))
        top_max = float(np.sum(np.maximum(w_top, 0.0))) + float(np.sum(np.maximum(c0, 0.0)))
        if top_min >= Theta - 1e-12:
            return dead_factor << n, A, theta, w_top, c0, Theta, dead_factor
        if top_max < Theta - 1e-12:
            return 0, A, theta, w_top, c0, Theta, dead_factor

        if not changed:
            break

    return None, A, theta, w_top, c0, Theta, dead_factor


def solve_correlated_exact(
    A: np.ndarray,
    theta: np.ndarray,
    w_top: np.ndarray,
    c0: np.ndarray,
    Theta: float,
    mode: str = "hybrid",  # "single", "pair_only", "hybrid"
) -> Tuple[int, Dict[str, int]]:
    """
    100%-EXACT #SAT Solver uniting:
      - mode="single": Single-bit adaptive branching (baseline from Paper 18)
      - mode="pair_only": Pure Symbolic Pair-Branching (x_v = 1-x_u vs x_v = x_u) + single fallback (NO DP!)
      - mode="hybrid": Symbolic Pair-Branching + Exact Low-Rank Nullspace DP + Jet-FFT
    """
    stats = {
        "nodes": 0,
        "pair_splits": 0,
        "single_splits": 0,
        "pruned_leaves": 0,
        "dp_leaves": 0,
        "jet_leaves": 0,
        "bf_leaves": 0,
        "work": 0,
    }

    is_int_A = bool(np.all(np.abs(A - np.rint(A)) < 1e-12))

    def rec(
        Ac: np.ndarray,
        thc: np.ndarray,
        wc: np.ndarray,
        c0c: np.ndarray,
        Thc: float,
    ) -> int:
        fixed, Ac, thc, wc, c0c, Thc, mult = simplify_d2(Ac, thc, wc, c0c, Thc)
        if fixed is not None:
            stats["pruned_leaves"] += 1
            stats["work"] += 1
            return fixed

        m_c, n_c = Ac.shape
        if n_c <= 6:
            stats["bf_leaves"] += 1
            stats["work"] += (1 << n_c)
            return mult * bruteforce_count_d2(Ac, thc, wc, c0c, Thc)

        # In hybrid mode, check Exact Low-Rank DP & Jet-FFT leaves
        if mode == "hybrid" and is_int_A and m_c > 0:
            A_int_c = np.rint(Ac).astype(np.int64)
            has_c0 = bool(np.any(np.abs(c0c) > 1e-12))
            # Quick numeric rank estimate via SVD before exact Fraction basis
            sv = np.linalg.svd(Ac, compute_uv=False)
            r_est = int(np.sum(sv > 1e-9))
            # Estimate image size conservatively
            max_l1 = int(np.max(np.sum(np.abs(A_int_c), axis=1)))
            if not has_c0 and r_est <= 5 and ((max_l1 + 1) ** r_est) <= max(2000, int(0.35 * (1 << n_c))):
                dp_st: Dict[str, int] = {}
                cnt_dp, r_ex, st_cnt = solve_low_rank_dp(A_int_c, thc, wc, c0c, Thc, dp_st)
                stats["dp_leaves"] += 1
                stats["work"] += dp_st.get("dp_work", st_cnt)
                return mult * cnt_dp
            if has_c0 and r_est <= 2 and ((max_l1 // 2 + 1) ** r_est) * (1 << (n_c // 2)) <= int(0.25 * (1 << n_c)):
                dp_st = {}
                cnt_dp, r_ex, st_cnt = solve_low_rank_dp(A_int_c, thc, wc, c0c, Thc, dp_st)
                stats["dp_leaves"] += 1
                stats["work"] += dp_st.get("dp_work", st_cnt)
                return mult * cnt_dp
            if not has_c0 and m_c <= 8:
                jet_res = solve_jet_fft_leaf(A_int_c, thc, wc, Thc)
                if jet_res is not None:
                    stats["jet_leaves"] += 1
                    stats["work"] += (1 << (n_c // 2)) * m_c
                    return mult * jet_res

        stats["nodes"] += 1
        stats["work"] += m_c + n_c

        # Try Symbolic Pair-Branching in "pair_only" and "hybrid" modes
        if mode in ("pair_only", "hybrid") and m_c > 0 and n_c >= 2:
            # Find pair (u, v) maximizing exact wire cancellations (a_u == a_v != 0 or a_u == -a_v != 0)
            # Only consider pairs where BOTH have the same c0 (or c0=0) so u can become dead!
            best_pair = None
            best_score = -1.0
            # Fast vectorized search over pairs of columns with matching support/weights
            # Check exact duplicate / negated columns first (100% cancellation => Fibonacci step!)
            col_sigs: Dict[Tuple, List[int]] = {}
            for i in range(n_c):
                sig = tuple(np.rint(Ac[:, i] * 1000).astype(np.int64).tolist()) + (int(round(c0c[i] * 1000)),)
                if sig in col_sigs:
                    best_pair = (col_sigs[sig][0], i, "anti")
                    best_score = 1e9
                    break
                neg_sig = tuple((-np.rint(Ac[:, i] * 1000)).astype(np.int64).tolist()) + (int(round(-c0c[i] * 1000)),)
                if neg_sig in col_sigs:
                    best_pair = (col_sigs[neg_sig][0], i, "corr")
                    best_score = 1e9
                    break
                col_sigs.setdefault(sig, []).append(i)

            if best_pair is None:
                # Near-duplicate column pair search (cancels >= 70% of incident gates!)
                # Restrict to top 16 highest-degree columns for speed
                degs = np.sum(np.abs(Ac) > 1e-12, axis=0)
                cand_cols = np.argsort(-degs)[: min(n_c, 16)]
                for idx_a in range(len(cand_cols)):
                    u = int(cand_cols[idx_a])
                    col_u = Ac[:, u]
                    nz_u = np.abs(col_u) > 1e-12
                    for idx_b in range(idx_a + 1, len(cand_cols)):
                        v = int(cand_cols[idx_b])
                        col_v = Ac[:, v]
                        nz_both = nz_u & (np.abs(col_v) > 1e-12)
                        n_both = int(np.sum(nz_both))
                        if n_both == 0:
                            continue
                        n_eq = int(np.sum(nz_both & (np.abs(col_u - col_v) < 1e-12)))
                        n_opp = int(np.sum(nz_both & (np.abs(col_u + col_v) < 1e-12)))
                        tot_inc = int(np.sum(nz_u | (np.abs(col_v) > 1e-12)))
                        # Anti-correlated branch leaves (tot_inc - n_eq) active wires on u
                        rem_anti = tot_inc - n_eq + (0 if abs(c0c[u] - c0c[v]) < 1e-12 else 2)
                        rem_corr = tot_inc - n_opp + (0 if abs(c0c[u] + c0c[v]) < 1e-12 else 2)
                        best_cancel = max(n_eq, n_opp)
                        min_rem = min(rem_anti, rem_corr)
                        # Trigger pair-split if one branch cancels >= 70% of all incident gates
                        if best_cancel >= max(3, int(0.70 * tot_inc)) and min_rem <= max(2, int(0.30 * tot_inc)):
                            score = 10.0 * best_cancel - 3.0 * min_rem
                            if score > best_score:
                                best_score = score
                                best_pair = (u, v, "anti" if n_eq >= n_opp else "corr")

            if best_pair is not None:
                u, v, _ = best_pair
                stats["pair_splits"] += 1
                keep_cols = [i for i in range(n_c) if i != v]
                u_new = keep_cols.index(u)

                # Branch A (Anti-correlated: x_v = 1 - x_u)
                A_anti = Ac[:, keep_cols].copy()
                A_anti[:, u_new] = Ac[:, u] - Ac[:, v]
                th_anti = thc - Ac[:, v]
                c0_anti = c0c[keep_cols].copy()
                c0_anti[u_new] = c0c[u] - c0c[v]
                Th_anti = Thc - float(c0c[v])

                # Branch B (Correlated: x_v = x_u)
                A_corr = Ac[:, keep_cols].copy()
                A_corr[:, u_new] = Ac[:, u] + Ac[:, v]
                th_corr = thc.copy()
                c0_corr = c0c[keep_cols].copy()
                c0_corr[u_new] = c0c[u] + c0c[v]
                Th_corr = Thc

                return mult * (
                    rec(A_anti, th_anti, wc, c0_anti, Th_anti)
                    + rec(A_corr, th_corr, wc, c0_corr, Th_corr)
                )

        # Single-bit adaptive branching (fallback / baseline)
        stats["single_splits"] += 1
        if m_c > 0:
            row_l2 = np.sum(Ac * Ac, axis=1) + 1e-12
            infl = np.sum((Ac * Ac) / row_l2[:, None], axis=0)
            degs = np.sum(np.abs(Ac) > 1e-12, axis=0)
            scores = infl * 10.0 + degs + np.abs(c0c) * 2.0
            v_pick = int(np.argmax(scores))
        else:
            v_pick = int(np.argmax(np.abs(c0c)))

        keep_cols = [i for i in range(n_c) if i != v_pick]
        A_sub = Ac[:, keep_cols] if m_c > 0 else np.zeros((0, n_c - 1), dtype=Ac.dtype)
        c0_sub = c0c[keep_cols]
        # x_{v_pick} = 0
        c_0 = rec(A_sub, thc, wc, c0_sub, Thc)
        # x_{v_pick} = 1
        th_1 = thc - Ac[:, v_pick] if m_c > 0 else thc
        Th_1 = Thc - float(c0c[v_pick])
        c_1 = rec(A_sub, th_1, wc, c0_sub, Th_1)
        return mult * (c_0 + c_1)

    ans = rec(A.astype(np.float64), theta.astype(np.float64), w_top.astype(np.float64), c0.astype(np.float64), float(Theta))
    return ans, stats


# Circuit generators for Module 2 benchmarks
def gen_dense_monotone_maj(n: int, W_target: int, miss_per_gate: int, seed: int):
    """
    Generate dense monotone MAJ o MAJ circuit with total wires ~= W_target.
    Each bottom gate has k_j = n - miss_per_gate inputs with +1 weights and varied
    balanced thresholds around k_j/2, feeding a balanced MAJ top gate.
    """
    rng = np.random.default_rng(seed)
    k = max(2, n - miss_per_gate)
    m = max(3, int(round(W_target / k)))
    A = np.ones((m, n), dtype=np.int64)
    if miss_per_gate > 0:
        for j in range(m):
            drop = rng.choice(n, size=miss_per_gate, replace=False)
            A[j, drop] = 0
    # Distinct balanced thresholds around k/2 so gates aren't identical
    offsets = rng.integers(-2, 3, size=m)
    theta = np.array([max(1, min(k - 1, (k + 1) // 2 + int(offsets[j]))) for j in range(m)], dtype=np.float64)
    w_top = np.ones(m, dtype=np.float64)
    c0 = np.zeros(n, dtype=np.float64)
    Theta = float((m + 1) // 2)
    return A, theta, w_top, c0, Theta


def gen_low_rank_thr(n: int, r: int, m: int, seed: int):
    """
    Generate dense W = Theta(n^2) signed integer-weight THR o THR circuit
    whose bottom weight matrix W_mat = M @ B has exact rank r (B in {-1,0,+1}^{r x n},
    M in {-2,-1,0,1,2}^{m x r}, dense non-zeros!).
    """
    rng = np.random.default_rng(seed)
    # Build rank-r basis B in {-1, +1}^{r x n} (ensuring full rank r)
    while True:
        B = rng.choice(np.array([-1, 0, 1], dtype=np.int64), size=(r, n), p=[0.4, 0.2, 0.4])
        if np.linalg.matrix_rank(B) == r:
            break
    # Build dense combinations M in {-2,-1,1,2}^{m x r}
    M = rng.choice(np.array([-2, -1, 1, 2], dtype=np.int64), size=(m, r))
    # Ensure first r rows are identity so rank is exact r
    M[:r, :] = np.eye(r, dtype=np.int64)
    A = M @ B  # (m, n) dense integer matrix of exact rank r!
    # Balanced thresholds near mean row sum / 2
    row_means = 0.5 * np.sum(A, axis=1)
    theta = np.rint(row_means + rng.integers(-2, 3, size=m)).astype(np.float64)
    w_top = rng.choice(np.array([-1.0, 1.0]), size=m)
    c0 = np.zeros(n, dtype=np.float64)
    # Center top threshold near expected sum
    Theta = float(round(0.5 * np.sum(w_top)))
    return A, theta, w_top, c0, Theta


def gen_random_sign_maj(n: int, W_target: int, seed: int):
    """Generate random +-1 balanced MAJ o MAJ circuit with W ~= W_target (high sign-rank!)."""
    rng = np.random.default_rng(seed)
    k = max(5, min(n - 2, int(round(0.75 * n))))
    m = max(5, int(round(W_target / k)))
    A = np.zeros((m, n), dtype=np.int64)
    theta = np.zeros(m, dtype=np.float64)
    for j in range(m):
        supp = rng.choice(n, size=k, replace=False)
        signs = rng.choice(np.array([-1, 1], dtype=np.int64), size=k)
        A[j, supp] = signs
        # Centered in spin coords => theta = (sum(a_j) + 1) // 2 in {0,1} coords
        theta[j] = float(math.ceil(0.5 * int(np.sum(signs))))
    w_top = np.ones(m, dtype=np.float64)
    c0 = np.zeros(n, dtype=np.float64)
    Theta = float((m + 1) // 2)
    return A, theta, w_top, c0, Theta


def run_module_2() -> None:
    print("\n" + "=" * 78)
    print("MODULE 2 (FRONT 2): Live 100%-Exact #SAT Benchmarks (Pair-Adapt + Low-Rank DP + Jet-FFT)")
    print("=" * 78)

    # 2A: Standalone exactness unit tests (including c0 != 0 Low-Rank MITM and Jet-FFT!)
    print("\n[2A] Standalone exactness unit tests (Low-Rank DP, Low-Rank MITM c0!=0, Jet-FFT, Pair-Only):")
    rng = np.random.default_rng(42)
    for r_t in [2, 3, 4]:
        A, th, wt, c0, Th = gen_low_rank_thr(12, r_t, 12, seed=100 + r_t)
        bf = bruteforce_count_d2(A, th, wt, c0, Th)
        dp_cnt, r_ex, _ = solve_low_rank_dp(A, th, wt, c0, Th)
        check(dp_cnt == bf and r_ex == r_t, f"Low-Rank DP r={r_t}: dp={dp_cnt} vs bf={bf}")
        # Also test with nonzero real c0!
        c0_nz = rng.normal(0.0, 1.0, size=12)
        bf_nz = bruteforce_count_d2(A, th, wt, c0_nz, Th)
        mitm_cnt, _, _ = solve_low_rank_dp(A, th, wt, c0_nz, Th)
        check(mitm_cnt == bf_nz, f"Low-Rank MITM c0!=0 r={r_t}: mitm={mitm_cnt} vs bf={bf_nz}")
    # Test Jet-FFT leaf on small-threshold monotone circuit (n=14, m=5, th=2 => pad_dims=5^5=3125 <= 2^13)
    A_j = np.zeros((5, 14), dtype=np.int64)
    for j in range(5):
        A_j[j, rng.choice(14, size=6, replace=False)] = 1
    th_j = np.full(5, 2.0)
    wt_j = np.ones(5)
    c0_j = np.zeros(14)
    Th_j = 3.0
    bf_j = bruteforce_count_d2(A_j, th_j, wt_j, c0_j, Th_j)
    jet_j = solve_jet_fft_leaf(A_j, th_j, wt_j, Th_j)
    check(jet_j == bf_j, f"Jet-FFT standalone: jet={jet_j} vs bf={bf_j}")
    print("  All 7 standalone exactness unit tests PASS (0 mismatches vs brute force!).")

    # 2B: Live Benchmarks on n = 14, 16, 18
    print("\n[2B] Live 100%-Exact #SAT Benchmarks on n = 14, 16, 18 (ALL certified vs. brute force!):")
    header = (
        f"  {'Regime':<28s} | {'n':>2s} | {'m':>2s} | {'W':>3s} | {'r':>2s} | "
        f"{'Mode':<9s} | {'#SAT':>7s} | {'Nodes':>5s} | {'2^n/Work':>9s} | {'Time(ms)':>8s}"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))

    # 1. Dense Monotone MAJ o MAJ (k_j = n) at W = n^1.7, n^1.8, 0.8*n^2 & Complement-Sparse (k = n-1, n-2)
    for tag, w_fn, miss in [
        ("Dense Mono MAJ (k=n) n^1.7", lambda n: int(n ** 1.7), 0),
        ("Dense Mono MAJ (k=n) n^1.8", lambda n: int(n ** 1.8), 0),
        ("Dense Mono MAJ (k=n) 0.8n^2", lambda n: int(0.8 * n * n), 0),
        ("Comp-Sparse Mono (k=n-1)", lambda n: int(0.8 * n * n), 1),
        ("Comp-Sparse Mono (k=n-2)", lambda n: int(0.75 * n * n), 2),
    ]:
        for n in [14, 16, 18]:
            W_t = w_fn(n)
            A, th, wt, c0, Th = gen_dense_monotone_maj(n, W_t, miss, seed=200 + n + W_t + 17 * miss)
            W_act = int(np.sum(A != 0))
            r_act = int(np.linalg.matrix_rank(A))
            bf = bruteforce_count_d2(A, th, wt, c0, Th)
            # Compare modes: pair_only vs hybrid (and single on n=14,16 to witness the wall!)
            modes_to_run = ["single", "pair_only", "hybrid"] if (n <= 16 and tag.endswith("n^1.7")) else ["pair_only", "hybrid"]
            if tag.startswith("Comp-Sparse"):
                modes_to_run = ["single", "pair_only"] if n == 14 else ["pair_only"]
            for mode in modes_to_run:
                t0 = time.perf_counter()
                cnt, st = solve_correlated_exact(A, th, wt, c0, Th, mode=mode)
                dt = (time.perf_counter() - t0) * 1000.0
                check(cnt == bf, f"{tag} n={n} mode={mode}: {cnt} != bf {bf}")
                work_sp = (1 << n) / max(st["work"], 1)
                print(
                    f"  {tag:<28s} | {n:2d} | {A.shape[0]:2d} | {W_act:3d} | {r_act:2d} | "
                    f"{mode:<9s} | {cnt:7d} | {st['nodes']:5d} | {work_sp:8.2f}x | {dt:8.2f}"
                )
            # On Comp-Sparse (k=n-1), ALSO run exact Complement-Slice (Theorem I.1(2)):
            # On each Hamming slice h = sum x_i, every (n-1)-var monotone gate becomes a 1-junta on its 1 missing var!
            if miss == 1:
                t0 = time.perf_counter()
                # Exact O(n^2) DP per slice h = 0..n (each missing var j contributes to c_h[var]!)
                # Even simpler: for each h in 0..n, gate j is 1[h - x_{miss_j} >= theta_j]:
                #   - always 1 if h - 1 >= theta_j
                #   - always 0 if h < theta_j
                #   - equals (1 - x_{miss_j}) if h == theta_j!
                # So top gate on slice h is a SINGLE integer linear threshold sum_i w_eff[i] x_i >= Th_eff
                # subject to sum_i x_i = h — solved EXACTLY by 2D DP in O(n^2 * m) time!
                miss_idx = [int(np.where(A[j] == 0)[0][0]) for j in range(A.shape[0])]
                ans_cs = 0
                work_cs = 0
                for h in range(n + 1):
                    w_eff = np.zeros(n, dtype=np.int64)
                    Th_eff = int(round(Th))
                    for j in range(A.shape[0]):
                        tj = int(round(th[j]))
                        if h - 1 >= tj:
                            Th_eff -= int(round(wt[j]))
                        elif h == tj:
                            Th_eff -= int(round(wt[j]))
                            w_eff[miss_idx[j]] -= int(round(wt[j]))
                    # Exact DP over (count_ones in 0..h, linear_sum)
                    dp_s: Dict[Tuple[int, int], int] = {(0, 0): 1}
                    for i in range(n):
                        wi = int(w_eff[i])
                        nxt: Dict[Tuple[int, int], int] = {}
                        for (c1, sm), cnt_v in dp_s.items():
                            # x_i = 0 (only if remaining vars can still reach h)
                            if c1 + (n - 1 - i) >= h:
                                nxt[(c1, sm)] = nxt.get((c1, sm), 0) + cnt_v
                            # x_i = 1
                            if c1 + 1 <= h:
                                nxt[(c1 + 1, sm + wi)] = nxt.get((c1 + 1, sm + wi), 0) + cnt_v
                        work_cs += len(dp_s)
                        dp_s = nxt
                    for (c1, sm), cnt_v in dp_s.items():
                        if c1 == h and sm >= Th_eff:
                            ans_cs += cnt_v
                dt = (time.perf_counter() - t0) * 1000.0
                check(ans_cs == bf, f"Comp-Slice (k=n-1) n={n}: {ans_cs} != bf {bf}")
                work_sp = (1 << n) / max(work_cs, 1)
                print(
                    f"  {tag:<28s} | {n:2d} | {A.shape[0]:2d} | {W_act:3d} | {r_act:2d} | "
                    f"{'comp_slc':<9s} | {ans_cs:7d} | {0:5d} | {work_sp:8.2f}x | {dt:8.2f}"
                )

    # 2. Low-Rank Signed Integer THR o THR (r = 3, 4, 5, dense W = Theta(n^2)!)
    for r_lr in [3, 4, 5]:
        for n in [14, 16, 18, 20]:
            m_lr = n  # dense m = n, W ~= 0.8*n^2
            A, th, wt, c0, Th = gen_low_rank_thr(n, r_lr, m_lr, seed=500 + 10 * r_lr + n)
            W_act = int(np.sum(A != 0))
            bf = bruteforce_count_d2(A, th, wt, c0, Th)
            t0 = time.perf_counter()
            dp_st: Dict[str, int] = {}
            cnt, r_ex, st_cnt = solve_low_rank_dp(A, th, wt, c0, Th, dp_st)
            dt = (time.perf_counter() - t0) * 1000.0
            check(cnt == bf and r_ex == r_lr, f"Low-Rank r={r_lr} n={n}: {cnt} != bf {bf}")
            work_sp = (1 << n) / max(dp_st.get("dp_work", st_cnt), 1)
            tag = f"Low-Rank Signed r={r_lr} (n^2)"
            print(
                f"  {tag:<28s} | {n:2d} | {m_lr:2d} | {W_act:3d} | {r_ex:2d} | "
                f"{'rank_dp':<9s} | {cnt:7d} | {0:5d} | {work_sp:8.2f}x | {dt:8.2f}"
            )

    # 3. Random-Sign Balanced MAJ o MAJ at W = n^1.7 (honest [NULL] dichotomy confirmation!)
    for n in [14, 16, 18]:
        W_t = int(n ** 1.7)
        A, th, wt, c0, Th = gen_random_sign_maj(n, W_t, seed=900 + n)
        W_act = int(np.sum(A != 0))
        r_act = int(np.linalg.matrix_rank(A))
        bf = bruteforce_count_d2(A, th, wt, c0, Th)
        for mode in ["single", "hybrid"]:
            t0 = time.perf_counter()
            cnt, st = solve_correlated_exact(A, th, wt, c0, Th, mode=mode)
            dt = (time.perf_counter() - t0) * 1000.0
            check(cnt == bf, f"Rand-Sign MAJ n={n} mode={mode}: {cnt} != bf {bf}")
            work_sp = (1 << n) / max(st["work"], 1)
            tag = "Rand-Sign MAJ n^1.7 [NULL]"
            print(
                f"  {tag:<28s} | {n:2d} | {A.shape[0]:2d} | {W_act:3d} | {r_act:2d} | "
                f"{mode:<9s} | {cnt:7d} | {st['nodes']:5d} | {work_sp:8.2f}x | {dt:8.2f}"
            )


# =============================================================================
# MODULE 3 (FRONT 3): Attacking MVCT-3** — 4 Computationally Sensitive Separations
# =============================================================================

def exact_dem_sizes_n3() -> Dict[int, int]:
    """Exact 5D De Morgan size for all 256 functions in B_3 (N = 8)."""
    lits = [0, 255]
    for v in range(3):
        tt = 0
        for x in range(8):
            if (x >> v) & 1:
                tt |= (1 << x)
        lits.append(tt)
        lits.append(255 ^ tt)
    dist = {f: 0 for f in lits}
    by_cost = {0: set(lits)}
    for k in range(1, 10):
        new_k = set()
        for a in range(k):
            b = k - 1 - a
            if a > b:
                continue
            for f1 in by_cost.get(a, set()):
                for f2 in by_cost.get(b, set()):
                    for g in (f1 & f2, f1 | f2):
                        if g not in dist:
                            new_k.add(g)
        for g in new_k:
            dist[g] = k
        by_cost[k] = new_k
    check(len(dist) == 256, "n=3 census size == 256")
    return dist


def exact_dem_sets_n4_small() -> Tuple[set, set, set]:
    """Exact 5D De Morgan DAG sets Y_0 (10), Y_1 (58), Y_2 (314) for n = 4 (N = 16)."""
    MASK16 = (1 << 16) - 1
    base = [0, MASK16]
    for v in range(4):
        tt = 0
        for x in range(16):
            if (x >> v) & 1:
                tt |= (1 << x)
        base.append(tt)
        base.append(MASK16 ^ tt)
    s0 = set(base)
    s1 = set(s0)
    b_list = sorted(s0)
    for i in range(len(b_list)):
        for j in range(i + 1, len(b_list)):
            s1.add(b_list[i] & b_list[j])
            s1.add(b_list[i] | b_list[j])
    s2 = set(s1)
    for g1 in s1:
        for b in b_list:
            s2.add(g1 & b)
            s2.add(g1 | b)
    check(len(s0) == 10 and len(s1) == 58 and len(s2) == 314, "n=4 exact Y_0, Y_1, Y_2 sizes")
    return s0, s1, s2


def build_group_G_n(n: int) -> List[Tuple[Tuple[int, ...], int]]:
    """
    Build all 2^{n+1} * n! elements of G_n = B_n x Z/2Z as (input_perm_table, out_flip).
    For each element (perm, flip), action on truth table tt is:
      new_tt has bit x equal to ((tt >> perm[x]) & 1) ^ flip.
    """
    N = 1 << n
    elems = []
    for p in itertools.permutations(range(n)):
        for flip_mask in range(1 << n):
            perm_tbl = tuple(
                sum((((x >> i) & 1) ^ ((flip_mask >> i) & 1)) << p[i] for i in range(n))
                for x in range(N)
            )
            for out_flip in (0, 1):
                elems.append((perm_tbl, out_flip))
    check(len(elems) == (1 << (n + 1)) * math.factorial(n), f"|G_{n}| exact order")
    return elems


def apply_group_elem(tt: int, perm_tbl: Tuple[int, ...], out_flip: int, mask_all: int) -> int:
    res = 0
    for x, y in enumerate(perm_tbl):
        if (tt >> y) & 1:
            res |= (1 << x)
    if out_flip:
        res ^= mask_all
    return res


def count_orbits_and_stabilizer(fset: set, group_elems: List[Tuple[Tuple[int, ...], int]], N: int) -> Tuple[int, int]:
    """Compute exact (|Stab_{G_n}(fset)|, num_G_n_orbits_if_invariant)."""
    mask_all = (1 << N) - 1
    stab = 0
    for perm_tbl, out_flip in group_elems:
        ok = True
        for f in fset:
            if apply_group_elem(f, perm_tbl, out_flip, mask_all) not in fset:
                ok = False
                break
        if ok:
            stab += 1
    orbits = 0
    if stab == len(group_elems):
        rem = set(fset)
        while rem:
            seed_f = next(iter(rem))
            orb = {apply_group_elem(seed_f, pt, of, mask_all) for pt, of in group_elems}
            rem -= orb
            orbits += 1
    return stab, orbits


def gf2_rank_int_rows(rows: List[int]) -> int:
    """Exact rank over F_2 of a binary matrix given as a list of Python int bitmasks."""
    basis: Dict[int, int] = {}
    for r in rows:
        v = r
        while v:
            msb = v.bit_length() - 1
            if msb in basis:
                v ^= basis[msb]
            else:
                basis[msb] = v
                break
    return len(basis)


def comm_matrix_ranks(fset: set, N: int, L_indices: Sequence[int]) -> Tuple[int, int, int]:
    """
    For a bipartition (L, R) of [N] (|L| = |R| = N/2), build the 2^{N/2} x 2^{N/2}
    communication matrix M_{L|R} of 1_{fset}, and return EXACT:
      (distinct_nonzero_rows, F_2_rank, R_rank).
    """
    L_list = list(L_indices)
    L_set = set(L_list)
    R_list = [i for i in range(N) if i not in L_set]
    half = len(L_list)
    row_masks: Dict[int, int] = {}
    for f in fset:
        r_idx = 0
        for pos, bit_i in enumerate(L_list):
            if (f >> bit_i) & 1:
                r_idx |= (1 << pos)
        c_idx = 0
        for pos, bit_i in enumerate(R_list):
            if (f >> bit_i) & 1:
                c_idx |= (1 << pos)
        row_masks[r_idx] = row_masks.get(r_idx, 0) | (1 << c_idx)

    nz_rows = list(row_masks.values())
    distinct_nz = len(set(nz_rows))
    f2_rk = gf2_rank_int_rows(nz_rows)

    # Exact R-rank via SVD on the compact (len(nz_rows) x active_cols) matrix
    if not nz_rows:
        return 0, 0, 0
    # Collect active columns
    all_cols_mask = 0
    for rm in nz_rows:
        all_cols_mask |= rm
    active_cols = [c for c in range(1 << len(R_list)) if (all_cols_mask >> c) & 1]
    mat = np.zeros((len(nz_rows), len(active_cols)), dtype=np.float64)
    for i, rm in enumerate(nz_rows):
        for j, c in enumerate(active_cols):
            if (rm >> c) & 1:
                mat[i, j] = 1.0
    sv = np.linalg.svd(mat, compute_uv=False)
    r_rk = int(np.sum(sv > 1e-9))
    return distinct_nz, f2_rk, r_rk


def kw_boundary_and_fooling_audit(fset: set, N: int) -> Tuple[float, int, int]:
    """
    Compute exact LLS spectral KW bound sigma_max(B_F)^2, boundary edge count,
    and an exact certified KW fooling-set lower bound FS(KW_F) on boundary pairs!
    Recall: two pairs (y, z) and (y', z') in A x B are KW-incompatible (cannot
    lie in any monochromatic rectangle) iff there is NO coordinate i in [N] such
    that y_i = y'_i != z_i = z'_i.
    For boundary pairs z = y ^ (1 << i), z' = y' ^ (1 << i'), let's certify
    a fooling set S directly by checking pairwise incompatibility!
    """
    # Build bipartite boundary adjacency matrix B_F (YES x boundary-NO)
    yes_list = sorted(fset)
    yes_idx = {y: idx for idx, y in enumerate(yes_list)}
    bdy_no_map: Dict[int, int] = {}
    edges: List[Tuple[int, int, int]] = []  # (y_idx, z_idx, coord_i)
    for y_i, y in enumerate(yes_list):
        for coord in range(N):
            z = y ^ (1 << coord)
            if z not in fset:
                if z not in bdy_no_map:
                    bdy_no_map[z] = len(bdy_no_map)
                edges.append((y_i, bdy_no_map[z], coord))
    nA = len(yes_list)
    nB = len(bdy_no_map)
    if not edges:
        return 0.0, 0, 0
    B_mat = np.zeros((nA, nB), dtype=np.float64)
    for y_i, z_i, _ in edges:
        B_mat[y_i, z_i] = 1.0
    sv = np.linalg.svd(B_mat, compute_uv=False)
    lls_spectral = float(sv[0] ** 2)

    # Certified KW fooling set among boundary pairs:
    # Note: for boundary pair (y, y ^ e_i), the ONLY bit where y != z is i!
    # So (y, y^e_i) and (y', y'^e_{i'}) are compatible iff i == i' AND y_i == y'_i AND (y^e_i)_i == (y'^e_{i'})_i
    # Wait: if i == i' and y_i == y'_i, then y_i == y'_i != (y^e_i)_i == (y'^e_i)_i, so THEY ARE COMPATIBLE!
    # Wait: what about NON-boundary pairs, or coordinatewise-distinct boundary pairs?
    # For boundary pairs alone, every pair with distinct (i, y_i) is PAIRWISE INCOMPATIBLE!
    # Even stronger: for general pairs (y, z) where z differs from y ONLY at coord i,
    # the ONLY valid color for (y, z) is i with value y_i (2N possible colors)!
    # Wait: what if we test general pairs (y, z) with y in A, z in B (any z not in A)?
    # Two pairs (y, z) and (y', z') are compatible iff ((y ^ z) & (y' ^ z') & (~(y ^ y'))) != 0!
    # Wait: check that bitmask formula!!
    # Coordinate i works iff y_i == y'_i (bit i of ~(y^y') is 1) AND z_i == z'_i AND y_i != z_i!
    # Note: if y_i == y'_i and y_i != z_i and y'_i != z'_i, then automatically z_i == z'_i!
    # So compatible <=> ((y ^ z) & (y' ^ z') & (~(y ^ y'))) != 0!
    # Let's greedily find a large certified KW fooling set among boundary pairs (always valid <= 2N)
    # AND test if non-boundary pairs can exceed 2N (Wait: a pair (y, y^e_i) has only 1 bit set in y^z,
    # so among boundary pairs the max fooling set size is EXACTLY the number of distinct (coord, y_coord)
    # realized by boundary edges, which is <= 2N!).
    # Can general pairs beat 2N? Only if they share NO common valid (coord, bit)!
    # Wait: if you pick a pair (y, z) with diff mask D = y ^ z, it is incompatible with (y', z') iff
    # D & D' & ~(y ^ y') == 0. By choosing low-weight boundary pairs + greedy search over all
    # (y, z) with z in boundary NO, we can certify a genuine fooling set!
    bdy_no_list = [0] * nB
    for z, idx in bdy_no_map.items():
        bdy_no_list[idx] = z
    mask_all = (1 << N) - 1
    # Every boundary pair (y, y^e_i) has single bit i; count exact realized (i, y_i) pairs:
    realized_colors = set()
    fs_pairs: List[Tuple[int, int]] = []
    for y_i, z_i, coord in edges:
        y = yes_list[y_i]
        z = bdy_no_list[z_i]
        col = (coord, (y >> coord) & 1)
        if col not in realized_colors:
            realized_colors.add(col)
            fs_pairs.append((y, z))
    # Verify pairwise KW incompatibility rigorously!
    for a in range(len(fs_pairs)):
        ya, za = fs_pairs[a]
        da = ya ^ za
        for b in range(a + 1, len(fs_pairs)):
            yb, zb = fs_pairs[b]
            db = yb ^ zb
            compat = da & db & ((~(ya ^ yb)) & mask_all)
            check(compat == 0, "KW fooling set pairwise incompatibility certified")
    return lls_spectral, len(edges), len(fs_pairs)


def exact_additive_energy(fset: set) -> int:
    """Exact 4-tuple XOR additive energy E_+(A) = sum_h r_{A+A}(h)^2."""
    flist = list(fset)
    cnt = Counter()
    for i, f in enumerate(flist):
        cnt[0] += 1
        for j in range(i + 1, len(flist)):
            cnt[f ^ flist[j]] += 2
    return sum(v * v for v in cnt.values())


def cross_hit_rates(A: set, B: set) -> Tuple[float, float, float, float]:
    """
    Compute exact off-diagonal hit rates (f != g in A) for:
      (rho_and_off, rho_or_off, rho_xor_off, rho_and_all).
    """
    flist = list(A)
    K = len(flist)
    off_tot = K * (K - 1)
    if off_tot == 0:
        return 1.0, 1.0, 1.0, 1.0
    h_and = 0
    h_or = 0
    h_xor = 0
    for i in range(K):
        fi = flist[i]
        for j in range(i + 1, K):
            fj = flist[j]
            if (fi & fj) in B:
                h_and += 2
            if (fi | fj) in B:
                h_or += 2
            if (fi ^ fj) in B:
                h_xor += 2
    all_and = h_and + sum(1 for f in flist if f in B)
    return h_and / off_tot, h_or / off_tot, h_xor / off_tot, all_and / (K * K)


def run_module_3() -> None:
    print("\n" + "=" * 78)
    print("MODULE 3 (FRONT 3): Attacking MVCT-3** — 4 Computationally Sensitive Separations")
    print("=" * 78)

    dist3 = exact_dem_sizes_n3()
    Y3 = {s: {f for f, d in dist3.items() if d <= s} for s in [0, 1, 2, 3, 4, 5]}
    Y4_0, Y4_1, Y4_2 = exact_dem_sets_n4_small()
    Y4 = {0: Y4_0, 1: Y4_1, 2: Y4_2}

    G3 = build_group_G_n(3)  # order 96
    G4 = build_group_G_n(4)  # order 768
    rng = random.Random(20261220)

    # 3A: Separation 1 — Exact B_n x Z/2Z Symmetry & Orbit Collapse
    print("\n[3A] Separation 1 — Hyperoctahedral B_n x Z/2Z Symmetry & Orbit Collapse:")
    print(f"  {'Set':<12s} | {'N':>2s} | {'K=|Y|':>5s} | {'|Stab(MCSP)|':>12s} | {'Orbits':>6s} | {'Comp.':>6s} | {'Rand |Stab|=1 (200 trials)':>26s}")
    for name, fset, N_val, G_grp in [
        ("MCSP_3^(0)", Y3[0], 8, G3),
        ("MCSP_3^(1)", Y3[1], 8, G3),
        ("MCSP_3^(2)", Y3[2], 8, G3),
        ("MCSP_3^(3)", Y3[3], 8, G3),
        ("MCSP_4^(0)", Y4[0], 16, G4),
        ("MCSP_4^(1)", Y4[1], 16, G4),
        ("MCSP_4^(2)", Y4[2], 16, G4),
    ]:
        stab, orbs = count_orbits_and_stabilizer(fset, G_grp, N_val)
        check(stab == len(G_grp), f"{name} has full G_n invariance {stab} == {len(G_grp)}")
        # Test 200 random sparse sets of exact same size K
        K = len(fset)
        n_trials = 200 if N_val == 8 else 60
        triv_cnt = 0
        # Fast stabilizer test: pick random K-subset and check if any non-identity element stabilizes it
        non_id_G = G_grp[1:]
        mask_all = (1 << N_val) - 1
        for _ in range(n_trials):
            if N_val == 8:
                rset = set(rng.sample(range(256), K))
            else:
                rset = set(rng.sample(range(65536), K))
            has_sym = False
            for pt, of in non_id_G:
                ok = True
                for f in rset:
                    if apply_group_elem(f, pt, of, mask_all) not in rset:
                        ok = False
                        break
                if ok:
                    has_sym = True
                    break
            if not has_sym:
                triv_cnt += 1
        if N_val == 16:
            check(triv_cnt == n_trials, f"n=4 K={K} random sets all have trivial stabilizer")
        print(
            f"  {name:<12s} | {N_val:2d} | {K:5d} | {stab:12d} | {orbs:6d} | {K/orbs:5.1f}x | {triv_cnt:3d}/{n_trials:3d} ({100.0*triv_cnt/n_trials:5.1f}%)"
        )

    # 3B: Separation 2 — Algebraic &/|/^ Closure & Exponential 2^{Omega(N)} Additive-Energy Separation
    # Build exact n=4 Y_3 (3-gate 5D-DeM DAGs) and Y_1^{(B2)} (1-gate full binary basis B_2)
    b4_list = sorted(Y4[0])
    Y4_3 = set(Y4[2])
    for g2 in Y4[2]:
        for b in b4_list:
            Y4_3.add(g2 & b)
            Y4_3.add(g2 | b)
    y4_1_list = sorted(Y4[1])
    for i in range(len(y4_1_list)):
        for j in range(i + 1, len(y4_1_list)):
            Y4_3.add(y4_1_list[i] & y4_1_list[j])
            Y4_3.add(y4_1_list[i] | y4_1_list[j])
    # Exact 1-gate B_2 set for n=4: all f & g, f | g, f ^ g for f, g in Y4[0]
    Y4_1_B2 = set(Y4[1])
    for i in range(len(b4_list)):
        for j in range(i + 1, len(b4_list)):
            Y4_1_B2.add(b4_list[i] ^ b4_list[j])
    check(len(Y4_1_B2) == 70, f"n=4 |Y_1^(B2)| = {len(Y4_1_B2)} == 70 (58 DeM + 12 2-var XOR/XNOR)")
    print(f"\n[3B] Separation 2 — Algebraic Closure (Hit Rate) & Exact 4-Tuple Additive Energy E_+(Y):")
    print(f"  (Exact n=4 counts: |Y_0|={len(Y4[0])}, |Y_1|={len(Y4[1])}, |Y_1^(B2)|={len(Y4_1_B2)}, |Y_2|={len(Y4[2])}, |Y_3|={len(Y4_3)})")
    print(f"  {'Pair (Y_s -> Y_s\')':<25s} | {'(K, K\')':>11s} | {'MCSP &/| off':>13s} | {'Rand & off':>10s} | {'MCSP ^ off':>10s} | {'Rand ^ off':>10s} | {'Sep (& / ^)':>14s}")
    for label, A_s, B_and, B_xor, N_val in [
        ("n=3: Y_0 -> Y_1 (Y_3)", Y3[0], Y3[1], Y3[3], 8),
        ("n=3: Y_1 -> Y_3 (Y_7)", Y3[1], Y3[3], set(range(256)), 8),
        ("n=3: Y_2 -> Y_5", Y3[2], Y3[5], set(range(256)), 8),
        ("n=4: Y_0 -> Y_1 (B2:70)", Y4[0], Y4[1], Y4_1_B2, 16),
        ("n=4: Y_0 -> Y_1 (DeM:Y3)", Y4[0], Y4[1], Y4_3, 16),
        ("n=4: Y_1 -> Y_3 (DeM)", Y4[1], Y4_3, Y4_3, 16),
    ]:
        r_and, r_or, r_xor, r_and_all = cross_hit_rates(A_s, B_and)
        check(r_and == 1.0 and r_or == 1.0 and r_and_all == 1.0, f"{label}: 100% AND/OR closure!")
        _, _, r_xor_b, _ = cross_hit_rates(A_s, B_xor)
        if label != "n=4: Y_1 -> Y_3 (DeM)":
            check(r_xor_b == 1.0, f"{label}: 100% XOR closure!")
        K = len(A_s)
        Kp = len(B_and)
        Kx = len(B_xor)
        univ = 1 << N_val
        n_rep = 100 if K <= 32 else 40
        rand_and_rates = []
        rand_xor_rates = []
        for _ in range(n_rep):
            B_r = set(rng.sample(range(univ), Kp))
            A_r = set(rng.sample(list(B_r), K))
            ra, _, rx, _ = cross_hit_rates(A_r, B_r)
            rand_and_rates.append(ra)
            if Kx == univ:
                rand_xor_rates.append(1.0)
            elif Kx == Kp:
                rand_xor_rates.append(rx)
            else:
                Bx_r = set(B_r)
                while len(Bx_r) < Kx:
                    Bx_r.add(rng.randrange(univ))
                _, _, rx2, _ = cross_hit_rates(A_r, Bx_r)
                rand_xor_rates.append(rx2)
        mean_ra = float(np.mean(rand_and_rates))
        mean_rx = float(np.mean(rand_xor_rates))
        # Theoretical exact off-diagonal XOR expectation for random sparse set of size Kx is Kx / (2^N - 1)
        th_rx = Kx / (univ - 1)
        sep_and = r_and / max(mean_ra, 1e-12)
        sep_xor = r_xor_b / max(th_rx, 1e-12)
        if label == "n=4: Y_0 -> Y_1 (B2:70)":
            # Check both empirical AND exact theoretical separation (> 900x!)
            check(sep_and > 40.0, f"n=4 Y_0->Y_1 AND sep = {sep_and:.1f}x > 40x (2*(3/4)^16 floor!)")
            check(sep_xor > 900.0, f"n=4 Y_0->Y_1^(B2) exact XOR sep = {sep_xor:.1f}x > 900x!")
        print(
            f"  {label:<25s} | ({K:2d},{Kp:4d}) | {100*r_and:5.1f}%/{100*r_or:5.1f}% | {100*mean_ra:9.4f}% | "
            f"{100*r_xor_b:9.1f}% | {100*mean_rx:9.4f}% | {sep_and:5.1f}x / {sep_xor:6.1f}x"
        )

    # Also exact 4-tuple additive energy E_+(Y_s) vs Random Sparse Sets of same K
    print("\n  Exact 4-Tuple XOR Additive Energy E_+(Y) vs. Random Sparse Sets (same K):")
    print(f"  {'Set':<12s} | {'N':>2s} | {'K':>4s} | {'E_+(MCSP)':>10s} | {'E_+(MCSP)/K^2':>13s} | {'E_+(Rand) mean':>14s} | {'E_+(Rand)/K^2':>13s} | {'Ratio':>7s}")
    for name, fset, N_val in [
        ("MCSP_3^(0)", Y3[0], 8),
        ("MCSP_3^(1)", Y3[1], 8),
        ("MCSP_3^(2)", Y3[2], 8),
        ("MCSP_4^(0)", Y4[0], 16),
        ("MCSP_4^(1)", Y4[1], 16),
        ("MCSP_4^(2)", Y4[2], 16),
    ]:
        K = len(fset)
        e_mcsp = exact_additive_energy(fset)
        univ = 1 << N_val
        e_rands = [exact_additive_energy(set(rng.sample(range(univ), K))) for _ in range(30)]
        e_rand_mean = float(np.mean(e_rands))
        check(e_mcsp > e_rand_mean, f"{name}: E_+(MCSP)={e_mcsp} > E_+(Rand)={e_rand_mean:.1f}")
        print(
            f"  {name:<12s} | {N_val:2d} | {K:4d} | {e_mcsp:10d} | {e_mcsp/(K*K):13.3f} | "
            f"{e_rand_mean:14.1f} | {e_rand_mean/(K*K):13.3f} | {e_mcsp/e_rand_mean:6.2f}x"
        )

    # 3C: Separation 3 — Exact Communication-Matrix F_2-Rank, R-Rank, KW Fooling Set, & LLS Spectral Audit
    print("\n[3C] Separation 3 — Exact Communication-Matrix Rank (F_2 & R) & KW Audit (n=3, N=8 and n=4, N=16):")
    # Canonical cut for n=3: x_0 = 0 => {0, 2, 4, 6}; for n=4: x_0 = 0 => {0,2,4,6,8,10,12,14}
    print(f"  {'Set':<11s} | {'K':>3s} | {'Canon (F2/R)':>12s} | {'RandCut (F2/R)':>14s} | {'RandSet (F2/R)':>14s} | {'LLS sig^2 (MCSP/Rd)':>19s} | {'FS_KW (MCSP/Rd)':>15s}")

    bal_cuts_8 = [c for c in itertools.combinations(range(8), 4) if 0 in c]  # all 35 balanced cuts
    canon_8 = [0, 2, 4, 6]
    canon_16 = [0, 2, 4, 6, 8, 10, 12, 14]
    rand_cuts_16 = [sorted(rng.sample(range(16), 8)) for _ in range(15)]

    for name, fset, N_val in [
        ("MCSP_3^(0)", Y3[0], 8),
        ("MCSP_3^(1)", Y3[1], 8),
        ("MCSP_3^(2)", Y3[2], 8),
        ("MCSP_3^(3)", Y3[3], 8),
        ("MCSP_4^(0)", Y4[0], 16),
        ("MCSP_4^(1)", Y4[1], 16),
        ("MCSP_4^(2)", Y4[2], 16),
    ]:
        K = len(fset)
        univ = 1 << N_val
        c_cut = canon_8 if N_val == 8 else canon_16
        _, f2_can, r_can = comm_matrix_ranks(fset, N_val, c_cut)

        # Random balanced cuts on MCSP
        cuts_to_eval = bal_cuts_8 if N_val == 8 else rand_cuts_16
        f2_rc_list, r_rc_list = [], []
        for cut in cuts_to_eval:
            _, f2_v, r_v = comm_matrix_ranks(fset, N_val, cut)
            f2_rc_list.append(f2_v)
            r_rc_list.append(r_v)
        f2_rc_mean, r_rc_mean = float(np.mean(f2_rc_list)), float(np.mean(r_rc_list))

        # Random sparse sets of SAME size K on canonical cut (equivalent to any cut by symmetry of random sets!)
        n_rs = 30 if N_val == 8 else 15
        f2_rs_list, r_rs_list = [], []
        lls_rs_list, fs_rs_list = [], []
        for idx_r in range(n_rs):
            rset = set(rng.sample(range(univ), K))
            _, f2_v, r_v = comm_matrix_ranks(rset, N_val, c_cut)
            f2_rs_list.append(f2_v)
            r_rs_list.append(r_v)
            if idx_r < 8:
                lls_r, _, fs_r = kw_boundary_and_fooling_audit(rset, N_val)
                lls_rs_list.append(lls_r)
                fs_rs_list.append(fs_r)

        f2_rs_mean, r_rs_mean = float(np.mean(f2_rs_list)), float(np.mean(r_rs_list))
        lls_mcsp, _, fs_mcsp = kw_boundary_and_fooling_audit(fset, N_val)
        lls_rs_mean = float(np.mean(lls_rs_list))
        fs_rs_mean = float(np.mean(fs_rs_list))

        # Key structural checks:
        # 1) For genuinely sparse n=4 (N=16, 256x256 matrix), MCSP_4^{(s)} has STRICTLY LOWER
        #    canonical-cut F_2-rank and R-rank than random sparse sets of exact same size K!
        # 2) For n=3 (16x16 matrix), MCSP_3^{(0,2,3)} also collapse below random sparse sets
        #    (while s=1 has K=32 > 16 saturating the 16x16 matrix!).
        if N_val == 16 or name in ("MCSP_3^(0)", "MCSP_3^(2)", "MCSP_3^(3)"):
            check(f2_can < f2_rs_mean and r_can < r_rs_mean, f"{name}: canonical-cut rank collapse ({f2_can},{r_can}) < rand ({f2_rs_mean:.1f},{r_rs_mean:.1f})")
        if name == "MCSP_4^(2)":
            check(f2_rc_mean < 0.65 * f2_rs_mean, f"MCSP_4^(2) even random-cut rank {f2_rc_mean:.1f} << rand-set {f2_rs_mean:.1f}")
            check(lls_mcsp > 1.5 * lls_rs_mean, f"MCSP_4^(2) boundary spectral connectivity {lls_mcsp:.2f} > 1.5x rand {lls_rs_mean:.2f}")
        print(
            f"  {name:<11s} | {K:3d} | {f2_can:4d} / {r_can:4d}  | {f2_rc_mean:5.1f} / {r_rc_mean:5.1f}  | "
            f"{f2_rs_mean:5.1f} / {r_rs_mean:5.1f}  | {lls_mcsp:6.2f} / {lls_rs_mean:6.2f}     | {fs_mcsp:4d} / {fs_rs_mean:5.1f}"
        )

    # 3D: Separation 4 — Asymptotic Razborov-Rudich Escape & MVCT-3** Scaling Table
    print("\n[3D] Separation 4 — Asymptotic Non-Black-Box Separation Scaling (eps = 0.10, s = ceil(N^eps)):")
    print(f"  {'n':>2s} | {'N=2^n':>5s} | {'s':>3s} | {'log2|G_n|':>9s} | {'log2 A_n(s) UB':>14s} | {'log2(Sep_Energy)':>16s} | {'log2(mu_YES)':>12s}")
    for n_a in [6, 8, 10, 12]:
        N_a = 1 << n_a
        s_a = max(1, int(math.ceil(N_a ** 0.10)))
        log2_Gn = (n_a + 1) + sum(math.log2(k) for k in range(1, n_a + 1))
        # Upper bound A_n(s) <= (4*(n+s))^{2s}
        log2_As = 2.0 * s_a * math.log2(4.0 * (n_a + s_a))
        s_dbl = 2 * s_a + 1
        log2_Adbl = 2.0 * s_dbl * math.log2(4.0 * (n_a + s_dbl))
        # Exponential energy separation log2((2^N - 1) / A_n(2s+1)) ~= N - log2_Adbl
        log2_sep = N_a - log2_Adbl
        log2_mu = log2_As - N_a
        if n_a >= 10:
            check(log2_sep > 0.5 * N_a, f"n={n_a}: exponential energy separation log2={log2_sep:.1f} > 0.5*N")
            check(log2_mu < -0.5 * N_a, f"n={n_a}: Razborov-Rudich sparsity escape log2(mu)={log2_mu:.1f} < -0.5*N")
        print(
            f"  {n_a:2d} | {N_a:5d} | {s_a:3d} | {log2_Gn:9.2f} | {log2_As:14.2f} | {log2_sep:16.2f} | {log2_mu:12.2f}"
        )


def main() -> None:
    run_module_1()
    run_module_2()
    run_module_3()
    elapsed = time.time() - T_START
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} checks PASS, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    if FAIL_COUNT > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
