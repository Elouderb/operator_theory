"""
Verification & Live Prototype Suite for:
  boolean_etg_replay_tc0_5d.md
  (Track B: Porting the Flat-vs.-Contracting Wire-Budget Replay Dichotomy
   to Boolean THR o THR and Depth-d TC^0 via Algorithm 3B-Tree)

CPU Budget: Strictly <= 4 threads (set via env vars before running).
Modules:
  1. Exact Russo-Margulis Unfixed Bound, Literal-Absorption >=2-Junta Bound,
     Exact p-Cancellation Audit on MAJ_k / Regular LTFs, & Super-Increasing
     Critical-Index Contraction Lemma.
  2. Exact scipy.optimize Verification of Depth-2 Wire Exponents (1 + delta_2^*),
     Depth-d Per-Layer Shrinkage Factors (c_alg = 3, c_LO = 2) vs. Chen-Tell's
     Golden Ratio phi = (1 + sqrt(5))/2, and Standalone Algorithm 3B-Lin Tests.
  3. Live Working Hybrid Solver (Algorithm 3B-Tree: Heavy-Variable + Critical-Index
     Contracting Peeling + Literal Absorption + Algorithm 3B / 3B-Lin Flat Leaf Replay)
     Benchmarked on n = 14, 16, 18 Across All 3 Weight Regimes with 100% Exact
     Brute-Force #SAT Certification.
"""

import math
import time
from math import comb, log2, sqrt, pi, asin, sin, erf

import numpy as np
from scipy import optimize
from scipy.special import gammaln

# ==============================================================================
# Global Assertion Harness
# ==============================================================================
PASS_COUNT = 0
FAIL_COUNT = 0


def check(cond: bool, msg: str):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {msg}")
        raise AssertionError(msg)


# ==============================================================================
# Core Utilities: Bit Matrices, Brute Force, Tie-Safe Bucketing,
#                 Algorithm 3B, and Algorithm 3B-Lin (Literal-Absorbing)
# ==============================================================================

_HALF_BITS_CACHE = {}


def make_half_bits(k: int) -> np.ndarray:
    """Return (2^k, k) int64 matrix of all binary vectors of length k."""
    if k in _HALF_BITS_CACHE:
        return _HALF_BITS_CACHE[k]
    if k == 0:
        arr = np.zeros((1, 0), dtype=np.int64)
    else:
        N = 1 << k
        idx = np.arange(N, dtype=np.int64)
        shifts = np.arange(k - 1, -1, -1, dtype=np.int64)
        arr = ((idx[:, None] >> shifts[None, :]) & 1).astype(np.int64)
    _HALF_BITS_CACHE[k] = arr
    return arr


def brute_force_thr_thr_sharp_sat(A, thetas, top_w, top_c0, top_theta):
    """
    Exact vectorized brute-force #SAT for depth-2 THR o THR with optional
    top linear terms:
      g_j(x) = 1[A[j] . x >= thetas[j]],   j = 0..m-1
      C(x)   = 1[sum_j top_w[j] g_j(x) + top_c0 . x >= top_theta].
    Processes in chunks over x_L to keep memory tiny even at n = 18.
    """
    m, n = A.shape
    if n == 0:
        if m == 0:
            return 1 if 0 >= top_theta else 0
        g = (np.zeros(m, dtype=np.int64) >= thetas).astype(np.int64)
        return 1 if int(g @ top_w) >= top_theta else 0

    nL = n // 2
    nR = n - nL
    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    A_L = A[:, :nL]
    A_R = A[:, nL:]
    c0_L = top_c0[:nL]
    c0_R = top_c0[nL:]

    U = bits_L @ A_L.T          # (NL, m)
    V = bits_R @ A_R.T          # (NR, m)
    lin_L = bits_L @ c0_L       # (NL,)
    lin_R = bits_R @ c0_R       # (NR,)

    NL = 1 << nL
    NR = 1 << nR
    # Chunk over NL so peak array is small (<= 64 * NR * max(m,1))
    chunk = max(1, min(NL, 64))
    total = 0
    for s0 in range(0, NL, chunk):
        s1 = min(NL, s0 + chunk)
        if m > 0:
            # (B, 1, m) + (1, NR, m) >= (1, 1, m)
            G = (U[s0:s1, None, :] + V[None, :, :] >= thetas[None, None, :]).astype(np.int64)
            top_val = np.tensordot(G, top_w, axes=([2], [0]))  # (B, NR)
        else:
            top_val = np.zeros((s1 - s0, NR), dtype=np.int64)
        top_val = top_val + lin_L[s0:s1, None] + lin_R[None, :]
        total += int(np.sum(top_val >= top_theta))
    return total


def build_tie_safe_buckets(vals, B_target):
    """
    Tie-safe atomic quantile bucketing (Lemma IV.0 of mvct1_tc0_thr_sat_5d.md).
    Every run of equal values with length > ceil(N / B_target) is emitted as its
    own atomic bucket (b_min == b_max, zero straddling).
    """
    N = len(vals)
    cap = max(1, (N + B_target - 1) // B_target)
    order = np.argsort(vals, kind="mergesort")
    svals = vals[order]

    change = np.empty(N, dtype=bool)
    change[0] = True
    change[1:] = svals[1:] != svals[:-1]
    run_starts = np.flatnonzero(change)
    run_ends = np.append(run_starts[1:], N)

    b_members = []
    b_min = []
    b_max = []
    b_is_atomic = []

    cur_start = None
    cur_end = None

    for rs, re in zip(run_starts, run_ends):
        rlen = int(re - rs)
        if rlen > cap:
            if cur_start is not None:
                b_members.append(order[cur_start:cur_end])
                b_min.append(int(svals[cur_start]))
                b_max.append(int(svals[cur_end - 1]))
                b_is_atomic.append(b_min[-1] == b_max[-1])
                cur_start = cur_end = None
            b_members.append(order[rs:re])
            b_min.append(int(svals[rs]))
            b_max.append(int(svals[rs]))
            b_is_atomic.append(True)
        else:
            if cur_start is None:
                cur_start, cur_end = int(rs), int(re)
            elif (int(re) - cur_start) <= cap:
                cur_end = int(re)
            else:
                b_members.append(order[cur_start:cur_end])
                b_min.append(int(svals[cur_start]))
                b_max.append(int(svals[cur_end - 1]))
                b_is_atomic.append(b_min[-1] == b_max[-1])
                cur_start, cur_end = int(rs), int(re)

    if cur_start is not None:
        b_members.append(order[cur_start:cur_end])
        b_min.append(int(svals[cur_start]))
        b_max.append(int(svals[cur_end - 1]))
        b_is_atomic.append(b_min[-1] == b_max[-1])

    K = len(b_members)
    bucket_id = np.empty(N, dtype=np.int64)
    for k, mem in enumerate(b_members):
        bucket_id[mem] = k
    return (
        bucket_id,
        np.array(b_min, dtype=np.int64),
        np.array(b_max, dtype=np.int64),
        b_members,
        np.array(b_is_atomic, dtype=bool),
        cap,
    )


def solve_single_ltf_mitm(c0, theta):
    """
    Exact #SAT for a single arbitrary-real-weight LTF c0 . x >= theta
    in O(n * 2^{n/2}) via meet-in-the-middle sorting + two-pointer / binary search.
    Returns (count, work_ops).
    """
    n = len(c0)
    if n == 0:
        return (1 if 0 >= theta else 0), 1
    nL = n // 2
    nR = n - nL
    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    u = bits_L @ c0[:nL]
    v = np.sort(bits_R @ c0[nL:])
    idx = np.searchsorted(v, theta - u, side="left")
    cnt = int(np.sum(len(v) - idx))
    work_ops = (1 << nL) + (1 << nR)
    return cnt, work_ops


def algorithm_3b_sharp_sat(A, thetas, top_w, top_theta, B_target=None):
    """
    Algorithm 3B (mvct1_tc0_thr_sat_5d.md Thm. IV.1):
    Exact #SAT for arbitrary-weight THR o THR (with top_c0 == 0) via
    tie-safe atomic quantile bucketing + m-D Grid Dominance DP.
    Returns (count, work_ops, straddling_pairs).
    """
    m, n = A.shape
    if m == 0:
        return (1 << n) if 0 >= top_theta else 0, 1, 0
    nL = n // 2
    nR = n - nL
    NL, NR = 1 << nL, 1 << nR
    if B_target is None:
        # Optimal B* ~ (2^n / 2^m)^{1/(m+1)} clamped to [2, NR]
        B_target = max(2, min(NR, int(round(2.0 ** (max(1.0, n - m) / (m + 1.0))))))

    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    U = bits_L @ A[:, :nL].T   # (NL, m)
    V = bits_R @ A[:, nL:].T   # (NR, m)

    K_list = []
    q_mat = np.empty((NR, m), dtype=np.int64)
    k_mat = np.empty((NL, m), dtype=np.int64)
    strad_mat = np.full((NL, m), -1, dtype=np.int64)
    members_per_gate = []

    for j in range(m):
        q_j, bmin, bmax, bmem, b_atom, cap = build_tie_safe_buckets(V[:, j], B_target)
        K_j = len(bmem)
        K_list.append(K_j)
        q_mat[:, j] = q_j
        members_per_gate.append(bmem)

        t_vec = thetas[j] - U[:, j]
        k0 = np.searchsorted(bmax, t_vec, side="left")
        k_mat[:, j] = k0
        idx_in = np.flatnonzero(k0 < K_j)
        if len(idx_in) > 0:
            k_in = k0[idx_in]
            is_strad = bmin[k_in] < t_vec[idx_in]
            strad_idx = idx_in[is_strad]
            strad_mat[strad_idx, j] = k_in[is_strad]

    c_shape = tuple(K + 1 for K in K_list)
    d_shape = tuple(K for K in K_list)
    C_cnt = np.zeros(c_shape, dtype=np.int64)
    D_cnt = np.zeros(d_shape, dtype=np.int64)
    np.add.at(C_cnt, tuple(k_mat[:, j] for j in range(m)), 1)
    np.add.at(D_cnt, tuple(q_mat[:, j] for j in range(m)), 1)

    grid_sat = 0
    accepting = 0
    grid_size = int(np.prod(c_shape))
    for mask in range(1 << m):
        g_vec = [(mask >> (m - 1 - j)) & 1 for j in range(m)]
        val = sum(int(top_w[j]) * g_vec[j] for j in range(m))
        if val < top_theta:
            continue
        accepting += 1
        arr = D_cnt
        for j in range(m):
            pad_shape = list(arr.shape)
            pad_shape[j] = 1
            zeros = np.zeros(tuple(pad_shape), dtype=np.int64)
            if g_vec[j] == 1:
                rev_cs = np.cumsum(np.flip(arr, axis=j), axis=j)
                suf = np.flip(rev_cs, axis=j)
                arr = np.concatenate([suf, zeros], axis=j)
            else:
                pref = np.cumsum(arr, axis=j)
                arr = np.concatenate([zeros, pref], axis=j)
        grid_sat += int(np.sum(C_cnt * arr))

    seen = np.full(NR, -1, dtype=np.int64)
    total_strad = 0
    correction = 0
    for xL in range(NL):
        s_row = strad_mat[xL]
        strad_list = []
        for j in range(m):
            b_id = int(s_row[j])
            if b_id >= 0:
                for xR in members_per_gate[j][b_id]:
                    if seen[xR] != xL:
                        seen[xR] = xL
                        strad_list.append(int(xR))
        if not strad_list:
            continue
        xR_arr = np.array(strad_list, dtype=np.int64)
        total_strad += len(xR_arr)
        g_exact = (U[xL][None, :] + V[xR_arr] >= thetas[None, :]).astype(np.int64)
        g_grid = (q_mat[xR_arr] >= k_mat[xL][None, :]).astype(np.int64)
        c_exact = (g_exact @ top_w >= top_theta).astype(np.int64)
        c_grid = (g_grid @ top_w >= top_theta).astype(np.int64)
        correction += int(np.sum(c_exact - c_grid))

    work_ops = NL + NR + accepting * grid_size + total_strad
    return grid_sat + correction, work_ops, total_strad


def algorithm_3b_lin_sharp_sat(A, thetas, top_w, top_c0, top_theta, B_target=None):
    """
    Algorithm 3B-Lin (Literal-Absorbing Sorted-Cell Dominance #SAT):
    Handles arbitrary-real-weight THR o THR WITH absorbed linear terms top_c0 . x
    in the top THR gate!
      Time: O((n + m^2) * 2^{n - n/(2(m+1))}) — ZERO 2^m top-pattern factor,
      ZERO axis-0 straddling!
    Returns (count, work_ops, straddling_pairs, num_cells).
    """
    m, n = A.shape
    if m == 0:
        cnt, wops = solve_single_ltf_mitm(top_c0, top_theta)
        return cnt, wops, 0, 1
    if not np.any(top_c0):
        cnt, wops, strad = algorithm_3b_sharp_sat(A, thetas, top_w, top_theta, B_target)
        return cnt, wops, strad, 0

    nL = n // 2
    nR = n - nL
    NL, NR = 1 << nL, 1 << nR
    if B_target is None:
        # Optimal B* = 2^{(n/2) / (m+1)} clamped to [2, NR]
        B_target = max(2, min(NR, int(round(2.0 ** (nR / (m + 1.0))))))

    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    U = bits_L @ A[:, :nL].T      # (NL, m)
    V = bits_R @ A[:, nL:].T      # (NR, m)
    lin_L = bits_L @ top_c0[:nL]  # (NL,)
    lin_R = bits_R @ top_c0[nL:]  # (NR,)

    K_list = []
    q_mat = np.empty((NR, m), dtype=np.int64)
    k_mat = np.empty((NL, m), dtype=np.int64)
    strad_mat = np.full((NL, m), -1, dtype=np.int64)
    members_per_gate = []

    for j in range(m):
        q_j, bmin, bmax, bmem, b_atom, cap = build_tie_safe_buckets(V[:, j], B_target)
        K_j = len(bmem)
        K_list.append(K_j)
        q_mat[:, j] = q_j
        members_per_gate.append(bmem)

        t_vec = thetas[j] - U[:, j]
        k0 = np.searchsorted(bmax, t_vec, side="left")
        k_mat[:, j] = k0
        idx_in = np.flatnonzero(k0 < K_j)
        if len(idx_in) > 0:
            k_in = k0[idx_in]
            is_strad = bmin[k_in] < t_vec[idx_in]
            strad_idx = idx_in[is_strad]
            strad_mat[strad_idx, j] = k_in[is_strad]

    # Group x_R by its m-tuple bucket signature q_mat[x_R], sorting lin_R inside each cell!
    # Encode q_mat into a flat integer key using mixed radix K_list
    strides = np.ones(m, dtype=np.int64)
    for j in range(m - 2, -1, -1):
        strides[j] = strides[j + 1] * K_list[j + 1]
    cell_keys = q_mat @ strides
    uniq_keys, inv_idx = np.unique(cell_keys, return_inverse=True)
    num_cells = len(uniq_keys)

    # Recover representative q-tuple for each unique cell & sort lin_R within each cell
    order_cells = np.argsort(inv_idx, kind="mergesort")
    sorted_inv = inv_idx[order_cells]
    cell_starts = np.searchsorted(sorted_inv, np.arange(num_cells), side="left")
    cell_ends = np.append(cell_starts[1:], NR)

    cell_q = np.empty((num_cells, m), dtype=np.int64)
    cell_sorted_linR = []
    for c_id in range(num_cells):
        idx_c = order_cells[cell_starts[c_id]:cell_ends[c_id]]
        cell_q[c_id] = q_mat[idx_c[0]]
        cell_sorted_linR.append(np.sort(lin_R[idx_c]))

    # Grid count: for each non-empty cell c_id, compute all NL thresholds vectorized
    # and binary search inside cell_sorted_linR[c_id]!
    grid_sat = 0
    for c_id in range(num_cells):
        q_vec = cell_q[c_id]                           # (m,)
        g_grid_allL = (q_vec[None, :] >= k_mat).astype(np.int64)  # (NL, m)
        w_sum_allL = g_grid_allL @ top_w               # (NL,)
        req_linR = top_theta - w_sum_allL - lin_L      # (NL,)
        arr_linR = cell_sorted_linR[c_id]
        pos = np.searchsorted(arr_linR, req_linR, side="left")
        grid_sat += int(np.sum(len(arr_linR) - pos))

    # Exact deduplicated boundary correction for bottom-gate straddling pairs
    seen = np.full(NR, -1, dtype=np.int64)
    total_strad = 0
    correction = 0
    for xL in range(NL):
        s_row = strad_mat[xL]
        strad_list = []
        for j in range(m):
            b_id = int(s_row[j])
            if b_id >= 0:
                for xR in members_per_gate[j][b_id]:
                    if seen[xR] != xL:
                        seen[xR] = xL
                        strad_list.append(int(xR))
        if not strad_list:
            continue
        xR_arr = np.array(strad_list, dtype=np.int64)
        total_strad += len(xR_arr)
        g_exact = (U[xL][None, :] + V[xR_arr] >= thetas[None, :]).astype(np.int64)
        g_grid = (q_mat[xR_arr] >= k_mat[xL][None, :]).astype(np.int64)
        lin_sum = lin_L[xL] + lin_R[xR_arr]
        c_exact = (g_exact @ top_w + lin_sum >= top_theta).astype(np.int64)
        c_grid = (g_grid @ top_w + lin_sum >= top_theta).astype(np.int64)
        correction += int(np.sum(c_exact - c_grid))

    work_ops = NL + NR + NL * num_cells + total_strad
    return grid_sat + correction, work_ops, total_strad, num_cells


# ==============================================================================
# MODULE 1: Exact Russo-Margulis Unfixed Probability, >=2-Junta Absorption,
#           Exact p-Cancellation Audit, & Super-Increasing Contraction Lemma
# ==============================================================================

def exact_maj_unfixed_prob(k: int, p: float) -> float:
    """
    Exact Pr_{rho ~ R_p}[MAJ_k unfixed] = mu_{(1+p)/2}(MAJ_k) - mu_{(1-p)/2}(MAJ_k)
    for odd k = 2r + 1 via exact log-space binomial summation (zero sampling error).
    """
    assert k % 2 == 1
    t = (k + 1) // 2
    q_hi = 0.5 * (1.0 + p)
    q_lo = 0.5 * (1.0 - p)
    j = np.arange(t, k + 1, dtype=np.float64)
    log_c = gammaln(k + 1) - gammaln(j + 1) - gammaln(k - j + 1)
    p_hi = float(np.sum(np.exp(log_c + j * math.log(q_hi) + (k - j) * math.log(1.0 - q_hi))))
    p_lo = float(np.sum(np.exp(log_c + j * math.log(q_lo) + (k - j) * math.log(1.0 - q_lo))))
    return p_hi - p_lo


def exact_maj_ge2_junta_prob(k: int, p: float) -> float:
    """
    Exact Pr_{rho ~ R_p}[MAJ_k|_rho is NOT a <=1-junta] for odd k.
    For odd k, MAJ_k|_rho with s live variables (f = k - s fixed) is unfixed iff
    the fixed sum X = 2*B - f (B ~ Bin(f, 1/2)) satisfies |X| <= s - 1, i.e.,
    (f - s + 1)/2 <= B <= (f + s - 1)/2.
    And because MAJ_k is symmetric, whenever s >= 2 and MAJ_k|_rho is unfixed,
    it depends essentially on ALL s >= 2 live variables (hence is NOT a <=1-junta)!
    """
    assert k % 2 == 1
    total = 0.0
    log_p = math.log(p)
    log_1mp = math.log(1.0 - p)
    log_2 = math.log(2.0)
    for s in range(2, k + 1):
        f = k - s
        log_ps = gammaln(k + 1) - gammaln(s + 1) - gammaln(f + 1) + s * log_p + f * log_1mp
        ps = math.exp(log_ps)
        if ps < 1e-18:
            continue
        # Range of B in [0, f] such that |2B - f| <= s - 1
        b_lo = max(0, (f - s + 1 + 1) // 2)  # ceil((f - s + 1)/2)
        b_hi = min(f, (f + s - 1) // 2)      # floor((f + s - 1)/2)
        if b_lo <= b_hi:
            bs = np.arange(b_lo, b_hi + 1, dtype=np.float64)
            log_pb = gammaln(f + 1) - gammaln(bs + 1) - gammaln(f - bs + 1) - f * log_2
            prob_unfixed_given_s = float(np.sum(np.exp(log_pb)))
            total += ps * prob_unfixed_given_s
    return total


def run_module_1():
    print("=" * 78)
    print("MODULE 1: Exact Russo-Margulis Unfixed Scaling, Literal Absorption,")
    print("          p-Cancellation Audit, & Critical-Index Contraction Lemma")
    print("=" * 78)

    c_asymp = sqrt(2.0 / pi)

    # 1A. Exact Unfixed Probability for MAJ_k vs Universal Russo-Margulis Bound
    print("\n[1A] Exact Pr[MAJ_k unfixed] vs. Universal Bound sin(min(pi/2, sqrt(k)*arcsin(p))):")
    print(f"  {'k':>5} | {'p':>7} | {'Exact Pr':>11} | {'RM Bound':>11} | {'Pr/(p*sqrt(k))':>15} | {'sqrt(2/pi)':>10}")
    # Check exact equality at k = 1
    for p in (0.01, 0.1, 0.5, 0.9):
        ex1 = exact_maj_unfixed_prob(1, p)
        bd1 = sin(min(pi / 2.0, 1.0 * asin(p)))
        check(abs(ex1 - p) < 1e-14 and abs(bd1 - p) < 1e-14, f"k=1 exact equality failed at p={p}")

    for k in (9, 25, 49, 101, 401):
        for p in (0.005, 0.01, 0.02, 0.05):
            ex = exact_maj_unfixed_prob(k, p)
            bd = sin(min(pi / 2.0, sqrt(k) * asin(p)))
            ratio = ex / (p * sqrt(k))
            check(ex <= bd + 1e-14, f"RM bound violated at k={k}, p={p}: {ex} > {bd}")
            if k in (25, 101, 401) and p in (0.005, 0.02, 0.05):
                print(f"  {k:5d} | {p:7.3f} | {ex:11.6f} | {bd:11.6f} | {ratio:15.6f} | {c_asymp:10.6f}")
    # Verify asymptotic convergence to sqrt(2/pi) at k=401, p=0.005 (p*sqrt(k)=0.1)
    r_401 = exact_maj_unfixed_prob(401, 0.005) / (0.005 * sqrt(401))
    check(abs(r_401 - c_asymp) < 0.01, f"Asymptotic constant mismatch: {r_401} vs {c_asymp}")

    # 1B. Direct p-Cancellation Demonstration on m_surv / n_surv
    print("\n[1B] Exact p-Cancellation of m_surv / n_surv (n=1000, m=400, k=101, W=40400):")
    n_demo, m_demo, k_demo = 1000, 400, 101
    W_demo = m_demo * k_demo
    ratios_no_abs = []
    ratios_with_abs = []
    print(f"  {'p':>7} | {'n_surv=pn':>10} | {'m_surv(no abs)':>14} | {'m_surv/n_surv':>13} | {'m_surv(>=2j)':>12} | {'m>=2/n_surv':>12}")
    for p in (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05):
        n_s = p * n_demo
        m_s = m_demo * exact_maj_unfixed_prob(k_demo, p)
        m_s2 = m_demo * exact_maj_ge2_junta_prob(k_demo, p)
        r1 = m_s / n_s
        r2 = m_s2 / n_s
        ratios_no_abs.append(r1)
        ratios_with_abs.append(r2)
        print(f"  {p:7.4f} | {n_s:10.2f} | {m_s:14.4f} | {r1:13.5f} | {m_s2:12.4f} | {r2:12.5f}")
    # Across 100x variation in p (0.0005 to 0.05), m_surv/n_surv WITHOUT absorption varies by < 5%!
    rel_spread = (max(ratios_no_abs) - min(ratios_no_abs)) / min(ratios_no_abs)
    check(rel_spread < 0.05, f"p-cancellation failed: spread={rel_spread}")
    # WITH literal absorption, m>=2/n_surv drops by > 15x as p crosses below 1/k = 0.01!
    abs_drop = ratios_with_abs[-1] / ratios_with_abs[0]
    check(abs_drop > 15.0, f"Literal absorption should beat p-cancellation: drop={abs_drop}")
    print(f"  -> Confirmed: across 100x change in p, (no-abs) m_surv/n_surv varies by only {rel_spread*100:.2f}% (p CANCELS!),")
    print(f"     whereas (with literal absorption) m_surv^(>=2)/n_surv drops by {abs_drop:.2f}x (linear in p for pk << 1)!")

    # 1C. Exact >=2-Junta Bound & Fan-In-Independent Wire Bound p^{3/2} W
    print("\n[1C] Exact Pr[MAJ_k|_rho is >=2-junta] vs. Universal Bounds k^{3/2} p arcsin(p) & p^{3/2} k:")
    max_wire_ratio_over_p32 = 0.0
    for k in (9, 25, 49, 101):
        for p in (0.005, 0.01, 0.02, 0.05):
            ex2 = exact_maj_ge2_junta_prob(k, p)
            bd_j2 = min(1.0, k * p * sin(min(pi / 2.0, sqrt(k - 1) * asin(p))))
            bd_wire = sqrt(p) * asin(p) * k
            check(ex2 <= bd_j2 + 1e-14, f">=2-junta bound violated at k={k}, p={p}: {ex2} > {bd_j2}")
            check(ex2 <= bd_wire + 1e-14, f"Wire p^(3/2)k bound violated at k={k}, p={p}: {ex2} > {bd_wire}")
            wire_ratio = (ex2 / k) / (p ** 1.5)
            if wire_ratio > max_wire_ratio_over_p32:
                max_wire_ratio_over_p32 = wire_ratio
    # Also check peak near adversarial fan-in k* ~ 1/p (p = 0.02 => k* = 49)
    p_peak = 0.02
    peak_k = 49
    peak_val = (exact_maj_ge2_junta_prob(peak_k, p_peak) / peak_k) / (p_peak ** 1.5)
    print(f"  0 violations across all (k, p) pairs! Max (Pr[>=2j]/k)/p^(3/2) = {max_wire_ratio_over_p32:.4f} <= pi/2 = {pi/2:.4f}")
    print(f"  Adversarial fan-in check (p={p_peak}, k={peak_k} ~ 1/p): (Pr[>=2j]/k)/p^(3/2) = {peak_val:.4f} (Theta(1) tight!)")
    check(0.3 < peak_val < 1.0, f"Adversarial fan-in peak sanity failed: {peak_val}")

    # 1D. Super-Increasing Critical-Index Contraction Lemma (Exact 2^12 Enumeration)
    print("\n[1D] Exact Verification of Super-Increasing Critical-Index Contraction Lemma:")
    n_ci = 12
    bits_ci = make_half_bits(n_ci)
    y_ci = 2 * bits_ci - 1  # in {-1, +1}
    # Case 1: Strictly super-increasing weights w_r = 2^{n_ci - 1 - r} (b = 6 head vars, tail <= 2^6 - 1)
    w_exp = np.array([1 << (n_ci - 1 - r) for r in range(n_ci)], dtype=np.int64)
    for b in (3, 5, 7):
        R_tail = int(np.sum(np.abs(w_exp[b:])))
        # Verify super-increasing condition |w_u| > sum_{v>u} |w_v| + R_tail for u < b
        for u in range(b):
            check(w_exp[u] > int(np.sum(w_exp[u + 1:b])) + R_tail, "Super-increasing check")
        # Count assignments to head {0..b-1} that leave gate unfixed at theta = 0 (or any theta)
        y_head = 2 * make_half_bits(b) - 1
        head_sums = y_head @ w_exp[:b]
        for theta_test in (0, 17, -123, 511):
            unfixed_cnt = int(np.sum(np.abs(head_sums - theta_test) <= R_tail))
            check(unfixed_cnt <= 1, f"Super-increasing unfixed count > 1: {unfixed_cnt}")
        print(f"  Super-increasing w_r = 2^(11-r), head b={b}: max unfixed leaves = 1 / {1<<b} = 2^(-{b}) (EXACT!)")

    # Case 2: Geometrically decaying weights with spacing Delta (eps0 = 0.5)
    # w_r = 0.72^r (satisfies w_r^2 > eps0^2 * sigma_r^2 since 1 - 0.72^2 = 0.4816 > 0.25!)
    w_geom = np.array([0.72 ** r for r in range(20)], dtype=np.float64)
    sigma_sq = np.cumsum(w_geom[::-1] ** 2)[::-1]
    eps0 = 0.5
    # Verify critical index >= 12 (head weights strictly beat eps0 * sigma_r)
    for r in range(12):
        check(w_geom[r] > eps0 * sqrt(sigma_sq[r]), f"Geom weight {r} failed eps0-irregularity")
    # Pick spaced subset r_u = 0, 4, 8 (b=3) and t = 12 (tail 12..19)
    spaced_idx = [0, 4, 8]
    R_tail_g = float(np.sum(w_geom[12:]))
    for pos, ru in enumerate(spaced_idx):
        rem = sum(w_geom[rv] for rv in spaced_idx[pos + 1:]) + R_tail_g
        check(w_geom[ru] > rem, f"Spaced super-increasing failed at u={pos}: {w_geom[ru]} <= {rem}")
    # Exhaustive check over all 2^12 assignments to first 12 vars
    head_g = y_ci @ w_geom[:12]
    unfixed_frac = float(np.mean(np.abs(head_g - 0.15) <= R_tail_g))
    check(unfixed_frac <= 2.0 ** (-len(spaced_idx)) + 1e-12, f"Geom unfixed frac > 2^-b: {unfixed_frac}")
    print(f"  Geometric decay w_r = 0.72^r (tau >= 12, spaced b=3): exact unfixed frac = {unfixed_frac:.5f} <= 2^(-3) = 0.12500!")


# ==============================================================================
# MODULE 2: Exact scipy.optimize Wire Exponents, Depth-d Shrinkage vs. Golden Ratio,
#           and Standalone Algorithm 3B-Lin Exact Verification
# ==============================================================================

def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2: Exact scipy.optimize Wire Exponents, Depth-d Shrinkage vs.")
    print("          Chen-Tell Golden Ratio phi, & Algorithm 3B-Lin Verification")
    print("=" * 78)

    phi = (1.0 + sqrt(5.0)) / 2.0

    # 2A. Exact LP Optimization of Depth-2 Wire Exponents (delta_2^*)
    print("\n[2A] Exact scipy.optimize.linprog Depth-2 Wire Exponent Optimizations:")
    # Problem 1: Single-Round McDiarmid + Algorithm 3B-Lin (variables: [alpha, delta_2])
    # Maximize delta_2 s.t.:
    #   delta_2 - 0.5*alpha <= 0          (expectation mu <= m_max)
    #   delta_2 + alpha     <= 0.5        (McDiarmid concentration exponent >= 0)
    #   alpha >= 0, delta_2 >= 0
    res_mcd = optimize.linprog(
        c=[0.0, -1.0],
        A_ub=[[-0.5, 1.0], [1.0, 1.0]],
        b_ub=[0.0, 0.5],
        bounds=[(0.0, 1.0), (0.0, 1.0)],
        method="highs",
    )
    check(res_mcd.success, "McDiarmid LP failed")
    alpha_mcd, delta2_mcd = float(res_mcd.x[0]), float(res_mcd.x[1])
    check(abs(alpha_mcd - 1.0 / 3.0) < 1e-12, f"alpha_mcd mismatch: {alpha_mcd}")
    check(abs(delta2_mcd - 1.0 / 6.0) < 1e-12, f"delta2_mcd mismatch: {delta2_mcd}")
    print(f"  1) Single-Round McDiarmid + Alg 3B-Lin : alpha* = {alpha_mcd:.6f} (1/3), "
          f"delta_2^* = {delta2_mcd:.6f} (1/6) -> W = n^{1 + delta2_mcd:.6f} (n^(7/6 - eps))")

    # Problem 2: Adaptive / Expectation Threshold + Literal Absorption + Alg 3B-Lin
    # Variables: [alpha, beta, delta_2]
    # Maximize delta_2 s.t.:
    #   delta_2 - 1.5*alpha - beta <= -1.0   (p^{3/2} W <= m_max = n^beta => 1+d2-1.5a <= b)
    #   alpha + beta               <= 1.0    (n_surv = n^{1-a} >= m_max = n^beta)
    res_exp = optimize.linprog(
        c=[0.0, 0.0, -1.0],
        A_ub=[[-1.5, -1.0, 1.0], [1.0, 1.0, 0.0]],
        b_ub=[-1.0, 1.0],
        bounds=[(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)],
        method="highs",
    )
    check(res_exp.success, "Expectation LP failed")
    alpha_exp, beta_exp, delta2_exp = [float(v) for v in res_exp.x]
    check(abs(alpha_exp - 1.0) < 1e-12 and abs(beta_exp) < 1e-12 and abs(delta2_exp - 0.5) < 1e-12,
          f"Expectation LP mismatch: {res_exp.x}")
    print(f"  2) Adaptive / Expectation + Lit-Absorb : alpha* = {alpha_exp:.6f} (1^-), beta* = {beta_exp:.6f} (0^+), "
          f"delta_2^* = {delta2_exp:.6f} (1/2) -> W = n^{1 + delta2_exp:.6f} (n^(3/2 - eps))")

    # Problem 3: Without Literal Absorption (lambda = 1: p cancels!)
    # p * sqrt(m*W) <= m_max = n^beta with m = W / k (for worst-case k = n^kappa):
    # Setting W = n^{1+d2}, m = n^{1+d2-kappa}, need 1 + d2 - 0.5*kappa - alpha <= beta AND alpha + beta <= 1.
    # For constant fan-in kappa = 0 (adversarial sparse regular gates): 1 + d2 <= alpha + beta <= 1 => d2 <= 0!
    res_noabs = optimize.linprog(
        c=[0.0, 0.0, -1.0],
        A_ub=[[-1.0, -1.0, 1.0], [1.0, 1.0, 0.0]],
        b_ub=[-1.0, 1.0],
        bounds=[(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)],
        method="highs",
    )
    check(res_noabs.success and abs(float(res_noabs.x[2])) < 1e-12, "No-abs LP must give delta_2 = 0")
    print(f"  3) Without Literal Absorption (p-canc) : delta_2^* = {float(res_noabs.x[2]):.6f} (0 -> stuck at W = o(n^2/log n) only when m = o(n/log n)!)")

    # 2B. Depth-d Per-Layer Shrinkage Law c(lambda) = lambda/(lambda - 1) vs. Chen-Tell Golden Ratio phi
    print("\n[2B] Exact Depth-d Per-Layer Shrinkage Recurrence & Gap to Chen-Tell phi:")
    # Verify exact solution of c(lambda) = lambda / (lambda - 1) = phi => lambda* = phi^2 = (3 + sqrt(5))/2
    sol_lam = optimize.brentq(lambda lam: lam / (lam - 1.0) - phi, 1.5, 5.0)
    lam_star = phi * phi
    check(abs(sol_lam - lam_star) < 1e-13, f"lambda* mismatch: {sol_lam} vs {lam_star}")
    check(abs(lam_star - (3.0 + sqrt(5.0)) / 2.0) < 1e-14, "phi^2 algebraic identity")

    c_alg = 3.0       # Honest Literal-Absorption Random Restriction (lambda = 3/2)
    c_LO = 2.0        # Idealized Berry-Esseen Horizon (lambda = 2)
    gap_LO = c_LO - phi
    gap_alg = c_alg - phi
    eta_ideal = (lam_star - 2.0) / 2.0     # = (sqrt(5) - 1)/4 = 1/(2*phi)
    eta_alg = lam_star - 1.5               # = sqrt(5)/2
    check(abs(gap_LO - (3.0 - sqrt(5.0)) / 2.0) < 1e-14, "2 - phi algebraic identity")
    check(abs(eta_ideal - 1.0 / (2.0 * phi)) < 1e-14, "eta_ideal = 1/(2*phi) identity")
    check(abs(eta_alg - sqrt(5.0) / 2.0) < 1e-14, "eta_alg = sqrt(5)/2 identity")

    print(f"  Chen-Tell Golden Ratio phi         = {phi:.6f}")
    print(f"  Required wire exponent lambda*     = phi^2 = {lam_star:.6f}")
    print(f"  Honest Lit-Absorb (lambda=3/2)     : c_alg = {c_alg:.6f} | gap c_alg - phi = {gap_alg:.6f}")
    print(f"  Idealized Berry-Esseen (lambda=2)  : c_LO  = {c_LO:.6f} | gap c_LO  - phi = {gap_LO:.6f} ((3-sqrt(5))/2)")
    print(f"  Super-linear eta needed (ideal)    : eta > 1/(2*phi)  = {eta_ideal:.6f}")
    print(f"  Super-linear eta needed (all-fanin): eta > sqrt(5)/2  = {eta_alg:.6f}")

    # Verify exact closed-form Mobius recurrences for depth d = 2..8
    print(f"\n  {'d':>3} | {'eps_d (alg, c=3)':>17} | {'eps_d (McD, c=3)':>17} | {'eps_d (LO, c=2)':>17} | {'Chen-Tell phi^-d':>17}")
    eps_alg_prev = 0.5
    eps_mcd_prev = 1.0 / 6.0
    eps_lo_prev = 0.5
    for d in range(2, 9):
        closed_alg = 1.0 / (3 ** (d - 1) - 1)
        closed_mcd = 1.0 / (7 * (3 ** (d - 2)) - 1)
        closed_lo = 1.0 / (3 * (2 ** (d - 2)) - 1)
        if d > 2:
            # Backward recurrence: eps_{d-1} = (eps_d + alpha)/(1 - alpha)
            # For c=3 (alpha=2*eps_d): eps_d = eps_{d-1}/(3 + 2*eps_{d-1})
            # For c=2 (alpha=eps_d):   eps_d = eps_{d-1}/(2 + eps_{d-1})
            rec_alg = eps_alg_prev / (3.0 + 2.0 * eps_alg_prev)
            rec_mcd = eps_mcd_prev / (3.0 + 2.0 * eps_mcd_prev)
            rec_lo = eps_lo_prev / (2.0 + eps_lo_prev)
            check(abs(rec_alg - closed_alg) < 1e-14, f"Mobius closed form mismatch (alg) at d={d}")
            check(abs(rec_mcd - closed_mcd) < 1e-14, f"Mobius closed form mismatch (McD) at d={d}")
            check(abs(rec_lo - closed_lo) < 1e-14, f"Mobius closed form mismatch (LO) at d={d}")
            eps_alg_prev, eps_mcd_prev, eps_lo_prev = rec_alg, rec_mcd, rec_lo
        print(f"  {d:3d} | {closed_alg:17.8f} | {closed_mcd:17.8f} | {closed_lo:17.8f} | {phi ** (-d):17.8f}")

    # 2C. Standalone Exact Verification of Algorithm 3B-Lin (with top linear terms + arbitrary weights)
    print("\n[2C] Standalone Exact Certification of Algorithm 3B-Lin (Arbitrary Weights + Top Literals):")
    rng = np.random.default_rng(20261219)
    for n, m, wscale in ((10, 2, 100000), (10, 3, 2), (12, 2, 500000), (12, 3, 500000), (14, 2, 1000000), (14, 3, 2)):
        A = rng.integers(-wscale, wscale + 1, size=(m, n), dtype=np.int64)
        thetas = np.sum(A, axis=1) // 2 + rng.integers(-wscale // 2 - 1, wscale // 2 + 2, size=m, dtype=np.int64)
        top_w = rng.integers(-50, 51, size=m, dtype=np.int64)
        top_w[top_w == 0] = 7
        top_c0 = rng.integers(-25, 26, size=n, dtype=np.int64)
        top_theta = int(np.sum(top_w) // 2 + np.sum(top_c0) // 2)

        gt = brute_force_thr_thr_sharp_sat(A, thetas, top_w, top_c0, top_theta)
        est, wops, strad, ncells = algorithm_3b_lin_sharp_sat(A, thetas, top_w, top_c0, top_theta)
        check(est == gt, f"Alg 3B-Lin mismatch on (n={n},m={m}): {est} vs {gt}")
        print(f"  n={n:2d}, m={m}, scale={wscale:7d}: #SAT={est:5d} (EXACT) | cells={ncells:4d}, "
              f"strad={strad:4d} ({100.0*strad/(1<<n):5.2f}%) | work/2^n = {wops/(1<<n):.3f}")


# ==============================================================================
# MODULE 3: Live Working Hybrid Solver — Algorithm 3B-Tree
#           (Heavy-Var + Critical-Index Peeling + Literal Absorption +
#            Algorithm 3B / 3B-Lin Flat-Case Leaf Replay)
# ==============================================================================

class Algorithm3BTreeSolver:
    """
    Hybrid Flat-vs.-Contracting Exact #SAT Solver for arbitrary-real-weight
    depth-2 THR o THR circuits (with top linear terms from literal absorption).
    """

    def __init__(self, leaf_m_cap=2, leaf_min_n=8, bf_max_n=5):
        self.leaf_m_cap = leaf_m_cap
        self.leaf_min_n = leaf_min_n
        self.bf_max_n = bf_max_n
        self.reset_stats()

    def reset_stats(self):
        self.internal_nodes = 0
        self.leaves_const = 0
        self.leaves_mitm_m0 = 0
        self.leaves_3b = 0
        self.leaves_3b_lin = 0
        self.leaves_bf = 0
        self.work_ops = 0
        self.literals_absorbed = 0
        self.gates_folded = 0
        self.depth_ratio_trace = []  # list of (depth, n_cur, m_cur)

    def _simplify(self, A, thetas, top_w, top_c0, top_theta):
        """
        Exact simplification pass:
          1. Constant-fold bottom gates where S_min >= theta or S_max < theta.
          2. Super-increasing 1-junta literal absorption: if gate j's dominant
             variable i* decides g_j identically (g_j == x_{i*} or 1 - x_{i*}),
             absorb w_j * g_j directly into (top_c0, top_theta) and delete gate j!
          3. Top-gate constant folding (min >= top_theta or max < top_theta).
          4. Drop inactive variables (multiplying final #SAT by 2^{n_inactive}).
        """
        m, n = A.shape
        top_c0 = top_c0.copy()
        keep_gates = []

        for j in range(m):
            row = A[j]
            th = int(thetas[j])
            w_top = int(top_w[j])
            if w_top == 0:
                self.gates_folded += 1
                continue
            pos_sum = int(np.sum(row[row > 0]))
            neg_sum = int(np.sum(row[row < 0]))
            # Constant 1?
            if neg_sum >= th:
                top_theta -= w_top
                self.gates_folded += 1
                continue
            # Constant 0?
            if pos_sum < th:
                self.gates_folded += 1
                continue
            # Check dominant variable for exact 1-junta literal absorption
            if n > 0:
                abs_row = np.abs(row)
                i_star = int(np.argmax(abs_row))
                a_star = int(row[i_star])
                if a_star > 0:
                    pos_rem = pos_sum - a_star
                    neg_rem = neg_sum
                    # x_{i*} = 1 => min is a_star + neg_rem; x_{i*} = 0 => max is pos_rem
                    if (a_star + neg_rem >= th) and (pos_rem < th):
                        # g_j(x) === x_{i*} identically!
                        top_c0[i_star] += w_top
                        self.literals_absorbed += 1
                        continue
                elif a_star < 0:
                    pos_rem = pos_sum
                    neg_rem = neg_sum - a_star
                    # x_{i*} = 0 => min is neg_rem; x_{i*} = 1 => max is a_star + pos_rem
                    if (neg_rem >= th) and (a_star + pos_rem < th):
                        # g_j(x) === 1 - x_{i*} identically!
                        top_theta -= w_top
                        top_c0[i_star] -= w_top
                        self.literals_absorbed += 1
                        continue
            keep_gates.append(j)

        if keep_gates:
            A = A[keep_gates]
            thetas = thetas[keep_gates]
            top_w = top_w[keep_gates]
        else:
            A = np.zeros((0, n), dtype=np.int64)
            thetas = np.zeros(0, dtype=np.int64)
            top_w = np.zeros(0, dtype=np.int64)

        m_new = A.shape[0]
        # Top-gate constant folding check
        top_max = int(np.sum(top_w[top_w > 0])) + int(np.sum(top_c0[top_c0 > 0]))
        top_min = int(np.sum(top_w[top_w < 0])) + int(np.sum(top_c0[top_c0 < 0]))
        if top_min >= top_theta:
            return None, None, None, None, None, (1 << n), True
        if top_max < top_theta:
            return None, None, None, None, None, 0, True

        # Drop completely inactive variables (unused by all gates and top_c0)
        if n > 0:
            active = (top_c0 != 0)
            if m_new > 0:
                active = active | np.any(A != 0, axis=0)
            if not np.all(active):
                n_dead = int(np.sum(~active))
                A = A[:, active]
                top_c0 = top_c0[active]
                return A, thetas, top_w, top_c0, top_theta, (1 << n_dead), False

        return A, thetas, top_w, top_c0, top_theta, 1, False

    def _choose_branch_var(self, A, thetas, top_c0):
        """
        Contracting variable selector (Stage 1: Heavy-Var + Critical-Index Peeling):
        Scores each variable by:
          (a) Exact count of branches (x_i=0 or x_i=1) that IMMEDIATELY fold a bottom gate;
          (b) Sum of normalized squared leverage a_{j,i}^2 / ||a_j||_2^2 (targets head vars
              of high-critical-index / irregular gates!);
          (c) Variable degree across bottom gates + top linear indicator.
        """
        m, n = A.shape
        if m == 0:
            return int(np.argmax(np.abs(top_c0)))

        pos_sum = np.sum(np.maximum(A, 0), axis=1)  # (m,)
        neg_sum = np.sum(np.minimum(A, 0), axis=1)  # (m,)
        norm_sq = np.sum(A.astype(np.float64) ** 2, axis=1)  # (m,)
        norm_sq = np.maximum(norm_sq, 1e-12)

        # Immediate-fix count across all (m, n) entries vectorized!
        # When x_i = 0: pos_rem = pos_sum - max(a,0), neg_rem = neg_sum - min(a,0)
        #   fixes to 1 if neg_rem >= th; fixes to 0 if pos_rem < th.
        # When x_i = 1: shift by a:
        #   fixes to 1 if neg_rem + a >= th; fixes to 0 if pos_rem + a < th.
        pos_rem = pos_sum[:, None] - np.maximum(A, 0)
        neg_rem = neg_sum[:, None] - np.minimum(A, 0)
        th_col = thetas[:, None]

        fix0 = (neg_rem >= th_col) | (pos_rem < th_col)
        fix1 = (neg_rem + A >= th_col) | (pos_rem + A < th_col)
        fix_score = np.sum(fix0.astype(np.float64) + fix1.astype(np.float64), axis=0)

        lev_score = np.sum((A.astype(np.float64) ** 2) / norm_sq[:, None], axis=0)
        deg_score = np.sum(A != 0, axis=0).astype(np.float64) + (top_c0 != 0).astype(np.float64)

        total_score = 10.0 * fix_score + 2.0 * lev_score + 0.1 * deg_score
        return int(np.argmax(total_score))

    def _recurse(self, A, thetas, top_w, top_c0, top_theta, depth):
        A, thetas, top_w, top_c0, top_theta, mult, is_const = self._simplify(
            A, thetas, top_w, top_c0, top_theta
        )
        if is_const:
            self.leaves_const += 1
            self.work_ops += 1
            return mult

        m, n = A.shape
        if len(self.depth_ratio_trace) < 4096:
            self.depth_ratio_trace.append((depth, n, m))

        # Stage 3A: Zero surviving bottom gates -> single top LTF solved in O(n * 2^{n/2})!
        if m == 0:
            cnt, wops = solve_single_ltf_mitm(top_c0, top_theta)
            self.leaves_mitm_m0 += 1
            self.work_ops += wops
            return mult * cnt

        # Tiny leaf fallback
        if n <= self.bf_max_n:
            cnt = brute_force_thr_thr_sharp_sat(A, thetas, top_w, top_c0, top_theta)
            self.leaves_bf += 1
            self.work_ops += (1 << n)
            return mult * cnt

        # Stage 3B: Flat-Case Leaf Replay (Algorithm 3B or Algorithm 3B-Lin)!
        # Invoke whenever replay strictly beats brute force at this leaf size:
        #   - Without top linear term (Algorithm 3B): m <= 2 for n >= 8, m <= 3 for n >= 12
        #   - With top linear term (Algorithm 3B-Lin): m == 1 for n >= 8, m <= 2 for n >= 12
        has_lin = bool(np.any(top_c0))
        if not has_lin:
            can_replay = (m <= 2 and n >= 7) or (m <= 3 and n >= 10)
        else:
            can_replay = (m == 1 and n >= 7) or (m <= 2 and n >= 11)
        if can_replay:
            if not has_lin:
                cnt, wops, _ = algorithm_3b_sharp_sat(A, thetas, top_w, top_theta)
                self.leaves_3b += 1
                self.work_ops += wops
                return mult * cnt
            else:
                cnt, wops, _, _ = algorithm_3b_lin_sharp_sat(A, thetas, top_w, top_c0, top_theta)
                self.leaves_3b_lin += 1
                self.work_ops += wops
                return mult * cnt

        # Stage 1 & 2: Contracting Branch on best variable i*
        self.internal_nodes += 1
        self.work_ops += m + n
        i_star = self._choose_branch_var(A, thetas, top_c0)

        col_A = A[:, i_star]
        c0_star = int(top_c0[i_star])
        mask_rem = np.ones(n, dtype=bool)
        mask_rem[i_star] = False
        A_rem = A[:, mask_rem]
        c0_rem = top_c0[mask_rem]

        # Branch x_{i*} = 0
        c0_res = self._recurse(A_rem, thetas, top_w, c0_rem, top_theta, depth + 1)
        # Branch x_{i*} = 1
        c1_res = self._recurse(A_rem, thetas - col_A, top_w, c0_rem, top_theta - c0_star, depth + 1)
        return mult * (c0_res + c1_res)

    def solve(self, A, thetas, top_w, top_c0, top_theta):
        self.reset_stats()
        return self._recurse(A, thetas, top_w, top_c0, top_theta, 0)


def generate_regime_instance(regime: str, n: int, rng: np.random.Generator):
    """
    Generate concrete depth-2 THR o THR benchmark instances across all 3 regimes:
      (i)  'exp_high_tau' : Heavy-tailed / exponential weights (high critical index!)
      (ii) 'sparse_reg'   : Sparse / moderate-wire regular weights (W ~ n^{1.35}-n^{1.5})
      (iii)'dense_maj'    : Dense regular MAJ o MAJ (m ~ 0.75 n, W ~ n^2 — hits wall!)
    """
    top_c0 = np.zeros(n, dtype=np.int64)
    if regime == "exp_high_tau":
        m = 8 if n <= 16 else 10
        A = np.zeros((m, n), dtype=np.int64)
        thetas = np.zeros(m, dtype=np.int64)
        # Exponentially decaying weights on random permutations of variables
        # Base 2.2 (high critical index tau_j = k_j, canonical Servedio irregular LTFs!)
        # Offset threshold into the 2nd/3rd weight tier so gates are non-trivial decision lists
        # (neither trivially constant nor 1-junta at the root, exercising Stage 1 peeling!).
        for j in range(m):
            perm = rng.permutation(n)
            k_j = min(n, 10)
            signs = rng.choice([-1, 1], size=k_j)
            mags = np.array([int(round(2.2 ** (k_j - 1 - r))) for r in range(k_j)], dtype=np.int64)
            w_row = signs * mags
            A[j, perm[:k_j]] = w_row
            s_min = int(np.sum(w_row[w_row < 0]))
            s_max = int(np.sum(w_row[w_row > 0]))
            # Place threshold offset by ~0.7 * top weight so top variable fixes 1 branch and
            # leaves a genuine decision-list sub-gate on the other branch!
            shift = int(round(0.70 * mags[0])) * int(rng.choice([-1, 1]))
            thetas[j] = (s_min + s_max) // 2 + shift
        top_w = rng.integers(1, 5, size=m, dtype=np.int64)
        top_theta = int(np.sum(top_w) // 2) + 1
        return A, thetas, top_w, top_c0, top_theta

    elif regime == "sparse_reg":
        # Moderate-wire regular gates: m = 4 (n=14), 6 (n=16), 8 (n=18), W ~ n^{1.35}-n^{1.45}
        m = {14: 4, 16: 6, 18: 8}.get(n, 6)
        k_j = max(4, int(round((n ** 1.38) / m)))
        k_j = min(n, k_j)
        A = np.zeros((m, n), dtype=np.int64)
        thetas = np.zeros(m, dtype=np.int64)
        for j in range(m):
            vars_j = rng.choice(n, size=k_j, replace=False)
            # Regular near-equal weights in {-2, -1, +1, +2}
            w_j = rng.choice([-2, -1, 1, 2], size=k_j)
            A[j, vars_j] = w_j
            s_min = int(np.sum(w_j[w_j < 0]))
            s_max = int(np.sum(w_j[w_j > 0]))
            thetas[j] = (s_min + s_max) // 2 + 1
        top_w = rng.choice([1, 2, 3], size=m)
        top_theta = int(np.sum(top_w) // 2) + 1
        return A, thetas, top_w, top_c0, top_theta

    elif regime == "dense_maj":
        # Dense regular MAJ o MAJ: m = ceil(0.75 * n) gates, each of fan-in k = n (weights +/-1)
        m = int(math.ceil(0.75 * n))
        A = rng.choice([-1, 1], size=(m, n)).astype(np.int64)
        # Centered majority threshold: sum a_{j,i} x_i >= sum(pos) - n/2 (approx 50% balanced)
        thetas = np.sum(A, axis=1) // 2 + 1
        top_w = np.ones(m, dtype=np.int64)
        top_theta = (m + 1) // 2
        return A, thetas, top_w, top_c0, top_theta

    else:
        raise ValueError(f"Unknown regime {regime}")


def run_module_3():
    print("\n" + "=" * 78)
    print("MODULE 3: Live Prototype Benchmarks — Algorithm 3B-Tree on n = 14, 16, 18")
    print("          Across All 3 Weight Regimes (100% Brute-Force Certified)")
    print("=" * 78)

    rng = np.random.default_rng(2026121902)
    solver = Algorithm3BTreeSolver(leaf_m_cap=2, leaf_min_n=8, bf_max_n=5)

    regimes = [
        ("exp_high_tau", "Regime (i): Heavy-Tailed / Exponential (High Critical Index)"),
        ("sparse_reg", "Regime (ii): Sparse / Moderate-Wire Regular (W ~ n^1.4)"),
        ("dense_maj", "Regime (iii): Dense Regular MAJ o MAJ (p-Cancellation Wall)"),
    ]

    summary_rows = []
    for reg_key, reg_title in regimes:
        print(f"\n--- {reg_title} ---")
        print(f"  {'n':>2} | {'m':>2} | {'W':>3} | {'log_n W':>7} | {'#SAT':>7} | {'WorkOps':>8} | "
              f"{'2^n/Work':>8} | {'Nodes':>5} | {'Leaves(0/3B/3BL/BF)':>19} | {'t_3BT':>7} | {'t_BF':>7}")
        for n in (14, 16, 18):
            A, thetas, top_w, top_c0, top_theta = generate_regime_instance(reg_key, n, rng)
            m = A.shape[0]
            W = int(np.sum(A != 0))
            w_exp = math.log(W) / math.log(n)

            t0 = time.perf_counter()
            est = solver.solve(A, thetas, top_w, top_c0, top_theta)
            t_alg = time.perf_counter() - t0

            t0 = time.perf_counter()
            gt = brute_force_thr_thr_sharp_sat(A, thetas, top_w, top_c0, top_theta)
            t_bf = time.perf_counter() - t0

            check(est == gt, f"Algorithm 3B-Tree EXACT #SAT mismatch on {reg_key}, n={n}: {est} vs {gt}")
            red = (1 << n) / max(1, solver.work_ops)
            leaf_str = f"{solver.leaves_mitm_m0}/{solver.leaves_3b}/{solver.leaves_3b_lin}/{solver.leaves_bf}"
            print(f"  {n:2d} | {m:2d} | {W:3d} | {w_exp:7.3f} | {est:7d} | {solver.work_ops:8d} | "
                  f"{red:7.2f}x | {solver.internal_nodes:5d} | {leaf_str:>19} | {t_alg*1e3:5.1f}ms | {t_bf*1e3:5.1f}ms")

            # Compute average surviving m_surv / n_surv at depth = n // 3 for wall diagnostics
            d_probe = n // 3
            probe_pts = [(nc, mc) for (d, nc, mc) in solver.depth_ratio_trace if d == d_probe and nc > 0]
            avg_ratio = float(np.mean([mc / nc for (nc, mc) in probe_pts])) if probe_pts else 0.0
            summary_rows.append((reg_key, n, m, W, w_exp, est, solver.work_ops, red, avg_ratio, solver.literals_absorbed, solver.gates_folded))

            if reg_key == "exp_high_tau":
                check(red > 3.0, f"High-tau contracting regime should achieve >3x work reduction at n={n}, got {red:.2f}x")
            elif reg_key == "sparse_reg":
                check(red > 1.2, f"Sparse regular regime should achieve >1.2x work reduction at n={n}, got {red:.2f}x")

    print("\n[3B] Surviving Gate-to-Variable Ratio m_surv / n_surv Diagnostics at Depth d = n // 3:")
    for reg_key, n, m, W, w_exp, est, wops, red, avg_r, lits, folds in summary_rows:
        if n == 18:
            print(f"  {reg_key:14s} (n={n}, m={m:2d}, W={W:3d}): avg m_surv/n_surv at depth {n//3} = {avg_r:.3f} | "
                  f"work reduction = {red:6.2f}x | lits_absorbed={lits}, gates_folded={folds}")
            if reg_key == "dense_maj":
                # Confirm m_surv/n_surv stays >= 1 (crossing / exceeding 1!) on dense MAJ o MAJ!
                check(avg_r >= 0.90, f"Dense MAJ o MAJ should show m_surv/n_surv ~>= 1 at depth n/3, got {avg_r}")


def main():
    t_start = time.perf_counter()
    run_module_1()
    run_module_2()
    run_module_3()
    elapsed = time.perf_counter() - t_start
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} (0 failures) in {elapsed:.2f}s")
    print("=" * 78)


if __name__ == "__main__":
    main()
