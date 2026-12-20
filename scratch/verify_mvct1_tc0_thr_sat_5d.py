"""
Verification & Prototype Suite for MVCT-1 (NEXP not in TC^0):
Testing Three Concrete 5D Non-Polynomial Bypass Strategies for Depth-2 THR o THR SAT/#SAT
against the O(M log M) Denominator-Clearing Wall.

Companion theorem file: D:/Math/operator_theory/theorems/mvct1_tc0_thr_sat_5d.md

CPU budget: <= 4 threads (enforced via env vars by caller).
"""

import os
import sys
import time
import math
from math import comb, log2, sin, pi, sqrt
import numpy as np

# Enforce <= 4 threads defensively inside Python as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")


CHECKS_PASSED = 0
CHECKS_TOTAL = 0


def check(cond, msg):
    global CHECKS_PASSED, CHECKS_TOTAL
    CHECKS_TOTAL += 1
    if not cond:
        print(f"  [FAIL] {msg}")
        raise AssertionError(msg)
    CHECKS_PASSED += 1


def binary_entropy(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p)


# ==============================================================================
# Helper: Construct arbitrary-weight depth-2 THR o THR matrices & brute-force #SAT
# ==============================================================================

def make_half_bits(k):
    """Return (2^k, k) int64 matrix of all binary vectors in {0,1}^k."""
    N = 1 << k
    idx = np.arange(N, dtype=np.int64)
    bits = ((idx[:, None] >> np.arange(k - 1, -1, -1, dtype=np.int64)) & 1).astype(np.int64)
    return bits


def build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R):
    """
    a_mat: (m, nL) int64, b_mat: (m, nR) int64, thetas: (m,) int64
    top_w: (m,) int64, top_theta: int64
    Returns M_bot (NL, NR) float64, M_top (NL, NR) int64.
    """
    U = bits_L @ a_mat.T   # (NL, m)
    V = bits_R @ b_mat.T   # (NR, m)
    NL, NR = U.shape[0], V.shape[0]
    m = a_mat.shape[0]
    M_bot = np.zeros((NL, NR), dtype=np.int64)
    for j in range(m):
        G_j = (U[:, j:j+1] + V[:, j:j+1].T >= thetas[j]).astype(np.int64)
        M_bot += top_w[j] * G_j
    M_top = (M_bot >= top_theta).astype(np.int64)
    return M_bot, M_top


def svd_metrics(M, eps_list=(0.1, 0.05, 0.01)):
    """Compute exact rank, Frobenius eps-ranks, stable rank, and top singular values."""
    s = np.linalg.svd(M.astype(np.float64), compute_uv=False)
    total_e = float(np.sum(s * s))
    exact_rank = int(np.sum(s > 1e-10 * (s[0] if len(s) and s[0] > 0 else 1.0)))
    stable_rank = (total_e / (s[0] * s[0])) if (len(s) and s[0] > 0) else 0.0
    frob_ranks = {}
    if total_e == 0.0:
        for eps in eps_list:
            frob_ranks[eps] = 0
    else:
        cum = np.cumsum(s * s)
        for eps in eps_list:
            # smallest r such that sum_{k>r} s_k^2 <= eps^2 * total_e
            target = (1.0 - eps * eps) * total_e
            r = int(np.searchsorted(cum, target - 1e-12) + 1)
            frob_ranks[eps] = min(r, len(s))
    return exact_rank, frob_ranks, stable_rank, s


# ==============================================================================
# MODULE 1: STRATEGY 1 — Spectral Low-Rank Matrix Splitting & Top-Threshold Wall
# ==============================================================================

def run_module_1():
    print("\n" + "=" * 78)
    print("MODULE 1: STRATEGY 1 — SVD eps-Rank of SUM o THR vs THR o THR")
    print("=" * 78)

    # 1A. Exact analytical singular values of N x N triangular step matrix U_N
    print("\n[1A] Exact Singular Values & Constant Frobenius eps-Rank of U_N (GT_N):")
    print(f"  {'N':>5} | {'max |s_k - exact|':>18} | {'r_F(0.1)':>8} | {'r_F(0.05)':>9} | {'r_F(0.01)':>9} | {'trace/(N ln N)':>14}")
    for N in (32, 64, 128, 256):
        U_N = np.tril(np.ones((N, N), dtype=np.float64))
        exact_r, fr, st, s_num = svd_metrics(U_N, (0.1, 0.05, 0.01))
        ks = np.arange(1, N + 1, dtype=np.float64)
        s_th = 1.0 / (2.0 * np.sin((2.0 * ks - 1.0) * pi / (2.0 * (2.0 * N + 1.0))))
        max_err = float(np.max(np.abs(s_num - s_th)))
        tr_ratio = float(np.sum(s_num)) / (N * math.log(N))
        print(f"  {N:5d} | {max_err:18.3e} | {fr[0.1]:8d} | {fr[0.05]:9d} | {fr[0.01]:9d} | {tr_ratio:14.6f}")
        check(max_err < 1e-11, f"U_{N} exact SVD mismatch: {max_err}")
        check(exact_r == N, f"U_{N} exact rank should be {N}")
        # Check unconditional theoretical bound r_F(eps) <= ceil(1/(2*eps^2))
        check(fr[0.1] <= 25, f"U_{N} r_F(0.1)={fr[0.1]} should stay O(1)")
        check(fr[0.05] <= 85, f"U_{N} r_F(0.05)={fr[0.05]} should stay O(1)")
        # Theoretical asymptotic trace norm: (1/pi) * N ln N + O(N), 1/pi = 0.318310
        check(abs(tr_ratio - 1.0 / pi) < 0.25, f"trace norm ratio check for N={N}")

    # 1B. Concrete 2^6 x 2^6 (n=12) and 2^7 x 2^7 (n=14) THR o THR matrices across m=1,2,4,8,16,32
    print("\n[1B] Random Arbitrary-Weight SUM o THR (M_bot) vs THR o THR (M_top) Rank Explosion:")
    rng = np.random.default_rng(20261219)
    for n in (10, 12, 14):
        half = n // 2
        N = 1 << half
        bits_L = make_half_bits(half)
        bits_R = make_half_bits(half)
        print(f"\n  --- n = {n} ({N} x {N} evaluation matrices) ---")
        print(f"  {'m':>3} | {'r_F0.1(bot)':>11} | {'r_F0.1(top)':>11} | {'r_F0.05(bot)':>12} | {'r_F0.05(top)':>12} | {'rk_ex(bot)':>10} | {'rk_ex(top)':>10} | {'ratio 0.1':>9}")
        prev_top_r = 0
        for m in (1, 2, 4, 8, 16, 32):
            a_mat = rng.integers(-50, 51, size=(m, half), dtype=np.int64)
            b_mat = rng.integers(-50, 51, size=(m, half), dtype=np.int64)
            # Choose balanced thresholds near median of a.xL + b.xR
            U = bits_L @ a_mat.T
            V = bits_R @ b_mat.T
            thetas = np.array([int(np.median(U[:, j]) + np.median(V[:, j])) for j in range(m)], dtype=np.int64)
            top_w = rng.integers(-10, 11, size=m, dtype=np.int64)
            top_w[top_w == 0] = 1
            # Build M_bot first to pick a balanced non-trivial top_theta
            M_bot_tmp, _ = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, 0, bits_L, bits_R)
            top_theta = int(np.median(M_bot_tmp))
            if np.all(M_bot_tmp >= top_theta):
                top_theta += 1
            M_bot, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R)
            rb_ex, rb_f, _, _ = svd_metrics(M_bot, (0.1, 0.05))
            rt_ex, rt_f, _, _ = svd_metrics(M_top, (0.1, 0.05))
            ratio = rt_f[0.1] / max(rb_f[0.1], 1)
            print(f"  {m:3d} | {rb_f[0.1]:11d} | {rt_f[0.1]:11d} | {rb_f[0.05]:12d} | {rt_f[0.05]:12d} | {rb_ex:10d} | {rt_ex:10d} | {ratio:8.2f}x")
            if m == 1:
                check(rb_f[0.1] <= 20 and rt_f[0.1] <= 20, "Single gate has tiny Frobenius rank")
            if m >= 8:
                # Top threshold causes dramatic rank inflation over M_bot
                check(rt_f[0.1] >= rb_f[0.1], f"Top rank should inflate vs bottom at n={n}, m={m}")

    # 1C. Exact Verification of BOTH Proved Top-Threshold Rank Explosion Walls
    print("\n[1C] Exact Proved Wall 1 — EQ_{n/2} (m = 2 bottom THR gates => I_N!):")
    for n in (10, 12, 14):
        half = n // 2
        N = 1 << half
        bits_L = make_half_bits(half)
        bits_R = make_half_bits(half)
        pows = (1 << np.arange(half - 1, -1, -1, dtype=np.int64))
        a_mat = np.vstack([pows, -pows])
        b_mat = np.vstack([-pows, pows])
        thetas = np.array([0, 0], dtype=np.int64)
        top_w = np.array([1, 1], dtype=np.int64)
        M_bot, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, 2, bits_L, bits_R)
        check(np.array_equal(M_bot, np.ones((N, N), dtype=np.int64) + np.eye(N, dtype=np.int64)),
              f"EQ M_bot must equal J_N + I_N for n={n}")
        check(np.array_equal(M_top, np.eye(N, dtype=np.int64)),
              f"EQ M_top must equal I_N for n={n}")
        _, rb_f, _, _ = svd_metrics(M_bot, (0.2, 0.1))
        _, rt_f, _, _ = svd_metrics(M_top, (0.2, 0.1))
        # Relative error of rank-1 J_N approximation to M_bot is sqrt(N / (N^2 + 3N))
        rel_err_r1 = sqrt(N / (N * N + 3.0 * N))
        print(f"  n={n:2d} (N={N:3d}): m=2 | rel_err(rk1->M_bot)={rel_err_r1:.4f} | "
              f"r_F0.2(M_bot)={rb_f[0.2]} vs r_F0.2(M_top)={rt_f[0.2]} | "
              f"r_F0.1(M_bot)={rb_f[0.1]} vs r_F0.1(M_top)={rt_f[0.1]}")
        if rel_err_r1 <= 0.2:
            check(rb_f[0.2] == 1, f"M_bot rank-1 approx at n={n}")
        if n >= 14:
            check(rb_f[0.1] == 1, f"M_bot rank-1 approx at eps=0.1 for n=14")
        check(rt_f[0.1] == math.ceil(0.99 * N), f"I_N Frobenius 0.1-rank exact for n={n}")

    print("\n[1D] Exact Proved Wall 2 — DISJ_m (exact rank m -> exact rank 2^m, Frob rank ~ 2^{0.5500 m}):")
    phi = (1.0 + sqrt(5.0)) / 2.0
    p_star = (3.0 - sqrt(5.0)) / 6.0
    H_pstar = binary_entropy(p_star)
    print(f"  Theoretical Frobenius exponent H(p*) = H({p_star:.5f}) = {H_pstar:.5f}")
    for m in (2, 3, 4, 5, 6, 7):
        N = 1 << m
        bits = make_half_bits(m)
        a_mat = np.eye(m, dtype=np.int64)
        b_mat = np.eye(m, dtype=np.int64)
        thetas = np.full(m, 2, dtype=np.int64)
        top_w = np.full(m, -1, dtype=np.int64)
        M_bot, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, 0, bits, bits)
        rb_ex, rb_f, _, _ = svd_metrics(M_bot, (0.1,))
        rt_ex, rt_f, _, s_top = svd_metrics(M_top, (0.1,))
        # Verify exact Kronecker singular values phi^{m - 2j} with mult C(m, j)
        s_expected = []
        for j in range(m + 1):
            s_expected.extend([phi ** (m - 2 * j)] * comb(m, j))
        s_expected = np.sort(np.array(s_expected))[::-1]
        sv_err = float(np.max(np.abs(s_top - s_expected)))
        check(rb_ex == m, f"DISJ_{m} M_bot exact rank must be {m}, got {rb_ex}")
        check(rt_ex == N, f"DISJ_{m} M_top exact rank must be {N}, got {rt_ex}")
        check(sv_err < 1e-11, f"DISJ_{m} Kronecker SVD mismatch: {sv_err}")
        eff_exp = log2(rt_f[0.1]) / m
        print(f"  m={m} (N={N:3d}): rk(M_bot)={rb_ex} -> rk(M_top)={rt_ex:3d} | "
              f"r_F0.1(M_top)={rt_f[0.1]:3d} (2^{eff_exp:.3f}m) | sv_err={sv_err:.2e}")
    # Exact analytical Kronecker-SVD asymptotic convergence to H(p*) = 0.55005 for large m
    # Note the exact identity: p*(1 - p*) = 1/9 => sqrt(p*(1 - p*)) = 1/3!
    check(abs(p_star * (1.0 - p_star) - 1.0 / 9.0) < 1e-15, "p*(1-p*) must equal 1/9 exactly")
    for m_big in (20, 100, 1000):
        # Use log-space binomial probabilities to support m_big = 1000 cleanly without overflow
        log_p = math.log(p_star)
        log_q = math.log(1.0 - p_star)
        log_fac = [0.0] * (m_big + 1)
        for i in range(1, m_big + 1):
            log_fac[i] = log_fac[i - 1] + math.log(i)
        rates = {}
        for eps in (0.1, 1.0 / sqrt(2.0)):
            target = 1.0 - eps * eps
            cum_prob = 0.0
            log_rk = -1e30
            for j in range(m_big + 1):
                log_mult = log_fac[m_big] - log_fac[j] - log_fac[m_big - j]
                prob_j = math.exp(log_mult + j * log_p + (m_big - j) * log_q)
                if cum_prob + prob_j >= target:
                    frac = max(1e-15, (target - cum_prob) / max(prob_j, 1e-300))
                    log_add = log_mult + math.log(min(1.0, frac))
                    # log-sum-exp
                    mx = max(log_rk, log_add)
                    log_rk = mx + math.log(math.exp(log_rk - mx) + math.exp(log_add - mx))
                    break
                cum_prob += prob_j
                mx = max(log_rk, log_mult)
                log_rk = mx + math.log(math.exp(log_rk - mx) + math.exp(log_mult - mx))
            rates[eps] = (log_rk / math.log(2.0)) / m_big
        print(f"  m={m_big:4d} (analytic Kronecker SVD): r_F0.1 = 2^({rates[0.1]:.5f} m) | "
              f"r_F(1/sqrt2) = 2^({rates[1.0/sqrt(2.0)]:.5f} m) -> H(p*)={H_pstar:.5f}")
        if m_big == 1000:
            check(abs(rates[1.0 / sqrt(2.0)] - H_pstar) < 0.01, "Median DISJ rate must hit H(p*)")
            check(rates[0.1] > H_pstar and rates[0.1] < H_pstar + 0.08, "eps=0.1 DISJ CLT rate check")

    # 1E. Positive Strategy-1 Low-Rank Exact #SAT Speedup via Lagrange Hadamard-Power Factorization
    print("\n[1E] Positive Strategy 1 — Exact Low-Rank Hadamard-Power #SAT Speedup:")
    for n, m in ((10, 3), (12, 4)):
        half = n // 2
        bits_L = make_half_bits(half)
        bits_R = make_half_bits(half)
        # Rank-1 bottom gates: g_j(x_L, x_R) = x_{L, j} * x_{R, j}, top gate: sum g_j >= theta
        U = bits_L[:, :m].astype(np.float64)   # (N, m)
        V = bits_R[:, :m].astype(np.float64)   # (N, m)
        for theta in (1, 2, m):
            # Exact Lagrange polynomial P(y) = sum_{k=0}^m c_k y^k matching 1[y >= theta] on {0..m}
            ys = np.arange(m + 1, dtype=np.float64)
            vals = (ys >= theta).astype(np.float64)
            Vdm = np.vander(ys, increasing=True)
            coeffs = np.linalg.solve(Vdm, vals)
            # Compute sum_{x_L, x_R} (U V^T)^k using degree-k symmetric tensor lift of dimension C(m+k-1, k)
            # Even cleaner: exact multinomial expansion of (sum_{j=1}^m u_j v_j)^k
            total_hat = 0.0
            total_rank = 0
            # Generate all compositions of k into m nonneg parts
            def compositions(k, m_parts):
                if m_parts == 1:
                    yield (k,)
                    return
                for c in range(k + 1):
                    for rest in compositions(k - c, m_parts - 1):
                        yield (c,) + rest
            for k in range(m + 1):
                c_k = coeffs[k]
                if abs(c_k) < 1e-13:
                    continue
                k_fact = math.factorial(k)
                for alpha in compositions(k, m):
                    total_rank += 1
                    mult = k_fact
                    for a in alpha:
                        mult //= math.factorial(a)
                    # Product of column powers (for binary U, V, u^a = u if a>0 else 1)
                    u_col = np.ones(U.shape[0], dtype=np.float64)
                    v_col = np.ones(V.shape[0], dtype=np.float64)
                    for j, a in enumerate(alpha):
                        if a > 0:
                            u_col *= U[:, j]
                            v_col *= V[:, j]
                    total_hat += c_k * mult * float(np.sum(u_col)) * float(np.sum(v_col))
            # Ground truth via brute force matrix
            M_bot_exact = U @ V.T
            exact_cnt = int(np.sum(M_bot_exact >= theta - 0.5))
            est_cnt = int(round(total_hat))
            check(est_cnt == exact_cnt, f"Lagrange low-rank #SAT mismatch: {est_cnt} vs {exact_cnt}")
            check(total_rank <= comb(2 * m, m), f"Rank bound C(2m,m) exceeded")
        print(f"  n={n}, m={m}: Lagrange Hadamard-Power #SAT exact match for theta in (1,2,{m}) | "
              f"rank_bound C(2m,m)={comb(2*m, m)} << N={1<<half} (time O(C(2m,m)*2^(n/2)))")


# ==============================================================================
# MODULE 2: STRATEGY 2 — Paper 13 F_2[eps]/(eps^k) & Idempotent-Jet FFT #SAT
# ==============================================================================

def idempotent_jet_fft_sharp_sat(a_mat, b_mat, thetas, top_w, top_theta, nL, nR):
    """
    Exact #SAT for arbitrary non-negative integer-weight depth-2 THR o THR
    via Paper 13's idempotent-tail jet ring:
        R_tilde = bigotimes_{j=1}^m Z[eps_j] / (eps_j^{theta_j + 1} - eps_j^{theta_j}).
    For negative weights, we first shift variables x_i -> 1 - x_i so all c_{j,i} >= 0!
    """
    m = a_mat.shape[0]
    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    U = bits_L @ a_mat.T   # (NL, m)
    V = bits_R @ b_mat.T   # (NR, m)

    # Handle negative entries cleanly by shifting each gate's left/right min to 0
    u_min = np.min(U, axis=0)
    v_min = np.min(V, axis=0)
    U_s = U - u_min[None, :]
    V_s = V - v_min[None, :]
    th_s = thetas - u_min - v_min

    # Handle trivially satisfied (th_s <= 0) or unsatisfiable gates
    dims = []
    for j in range(m):
        if th_s[j] <= 0:
            dims.append(1)
        else:
            dims.append(int(th_s[j]) + 1)

    shape = tuple(dims)
    # Clip coordinates at th_s[j] (representing idempotent eps_j^{th_s[j]})
    U_clip = np.zeros_like(U_s)
    V_clip = np.zeros_like(V_s)
    for j in range(m):
        if th_s[j] <= 0:
            U_clip[:, j] = 0
            V_clip[:, j] = 0
        else:
            U_clip[:, j] = np.minimum(U_s[:, j], th_s[j])
            V_clip[:, j] = np.minimum(V_s[:, j], th_s[j])

    A_L = np.zeros(shape, dtype=np.float64)
    A_R = np.zeros(shape, dtype=np.float64)
    np.add.at(A_L, tuple(U_clip[:, j] for j in range(m)), 1.0)
    np.add.at(A_R, tuple(V_clip[:, j] for j in range(m)), 1.0)

    # Exact linear convolution via m-D FFT, then fold exponents >= th_s[j] onto th_s[j]
    fft_shape = tuple(2 * d - 1 for d in dims)
    fft_axes = tuple(range(m))
    conv = np.fft.irfftn(
        np.fft.rfftn(A_L, s=fft_shape, axes=fft_axes) * np.fft.rfftn(A_R, s=fft_shape, axes=fft_axes),
        s=fft_shape,
        axes=fft_axes,
    )
    conv_int = np.rint(conv).astype(np.int64)

    # Fold every axis j: sum indices >= dims[j]-1 into index dims[j]-1 (saturated bit = 1)
    # Even simpler: directly compute for each grid coordinate in conv_int whether e_j >= dims[j]-1 (if th_s[j]>0)
    # Wait: fold into shape (2, 2, ..., 2) of Boolean gate outputs!
    grid = conv_int
    for j in range(m):
        if th_s[j] <= 0:
            # Always satisfied (gate output = 1)
            # Collapse axis j to size 2: [0, sum]
            s_all = np.sum(grid, axis=j, keepdims=True)
            zeros = np.zeros_like(s_all)
            grid = np.concatenate([zeros, s_all], axis=j)
        else:
            t = int(th_s[j])
            # Index < t => gate = 0; index >= t => gate = 1
            sl0 = [slice(None)] * m
            sl1 = [slice(None)] * m
            sl0[j] = slice(0, t)
            sl1[j] = slice(t, None)
            s0 = np.sum(grid[tuple(sl0)], axis=j, keepdims=True)
            s1 = np.sum(grid[tuple(sl1)], axis=j, keepdims=True)
            grid = np.concatenate([s0, s1], axis=j)

    # Now grid has shape (2, 2, ..., 2): grid[g_1, ..., g_m] = exact count of inputs with gate vector g!
    ans = 0
    for mask in range(1 << m):
        g_vec = tuple((mask >> (m - 1 - j)) & 1 for j in range(m))
        val = sum(int(top_w[j]) * g_vec[j] for j in range(m))
        if val >= top_theta:
            ans += int(grid[g_vec])
    ring_dim = int(np.prod(dims))
    fft_dim = int(np.prod(fft_shape))
    return ans, ring_dim, fft_dim


def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2: STRATEGY 2 — Paper 13 F_2[eps]/(eps^k) & Idempotent-Jet FFT #SAT")
    print("=" * 78)

    # 2A. Exact F_2[eps]/(eps^{theta+1}) weighted threshold verification on all 2^10 inputs
    print("\n[2A] Exact Characteristic-2 Weighted Threshold Identity in F_2[eps]/(eps^{theta}):")
    n_test = 10
    bits = make_half_bits(n_test)
    weights = np.array([1, 2, 1, 3, 2, 1, 2, 1, 3, 1], dtype=np.int64)
    theta = 7
    # In F_2[eps]/(eps^theta), prod_i (1 + (1 + eps^{c_i}) x_i) == 0 iff sum c_i x_i >= theta
    # Represent polynomial in F_2[eps]/(eps^theta) as bitmask of length theta
    mask_trunc = (1 << theta) - 1
    mismatches = 0
    for idx in range(1 << n_test):
        poly = 1  # polynomial "1"
        x = bits[idx]
        for i in range(n_test):
            if x[i] == 1:
                # multiply poly by eps^{weights[i]} mod eps^theta
                poly = (poly << int(weights[i])) & mask_trunc
        gt_val = 1 if int(np.dot(weights, x)) >= theta else 0
        jet_val = 1 if poly == 0 else 0
        if gt_val != jet_val:
            mismatches += 1
    check(mismatches == 0, f"Char-2 weighted jet mismatch count: {mismatches}")
    print(f"  n={n_test}, weights={weights.tolist()}, theta={theta}: "
          f"1024/1024 inputs EXACT match (0 mismatches)!")

    # 2B. Exact Idempotent-Jet FFT #SAT vs Brute Force on n=10, 12, 14
    print("\n[2B] Exact Idempotent-Jet Ring FFT #SAT Verification vs Brute Force:")
    rng = np.random.default_rng(13022026)
    test_cases = [
        (10, 2, 3),   # n=10, m=2, weights in [0, 3]
        (10, 3, 2),   # n=10, m=3, weights in [0, 2]
        (12, 3, 2),   # n=12, m=3, weights in [0, 2]
        (12, 4, 1),   # n=12, m=4, unweighted MAJ/THR (weights in {0, 1})
        (14, 3, 2),   # n=14, m=3, weights in [0, 2]
        (14, 4, 1),   # n=14, m=4, unweighted MAJ/THR
    ]
    for n, m, wmax in test_cases:
        nL = n // 2
        nR = n - nL
        bits_L = make_half_bits(nL)
        bits_R = make_half_bits(nR)
        a_mat = rng.integers(0, wmax + 1, size=(m, nL), dtype=np.int64)
        b_mat = rng.integers(0, wmax + 1, size=(m, nR), dtype=np.int64)
        # Ensure non-zero thresholds
        max_sum = np.sum(a_mat, axis=1) + np.sum(b_mat, axis=1)
        thetas = np.maximum(1, max_sum // 2)
        top_w = rng.integers(-5, 6, size=m, dtype=np.int64)
        top_w[top_w == 0] = 1
        top_theta = int(np.sum(np.maximum(top_w, 0)) // 2)

        t0 = time.perf_counter()
        _, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R)
        bf_cnt = int(np.sum(M_top))
        t_bf = time.perf_counter() - t0

        t0 = time.perf_counter()
        jet_cnt, rdim, fdim = idempotent_jet_fft_sharp_sat(a_mat, b_mat, thetas, top_w, top_theta, nL, nR)
        t_jet = time.perf_counter() - t0

        check(jet_cnt == bf_cnt, f"Jet FFT #SAT mismatch on (n={n},m={m}): {jet_cnt} vs {bf_cnt}")
        print(f"  n={n:2d}, m={m}, wmax={wmax}: #SAT={jet_cnt:5d} (EXACT) | "
              f"dim(R)={rdim:6d}, FFT={fdim:7d} vs 2^n={1<<n:5d} | t_jet={t_jet*1e3:6.2f}ms")

    # 2C. Exact Monomial-Dimension Crossover Table
    print("\n[2C] Exact Idempotent-Jet Crossover m_max(n) beating 2^n:")
    print(f"  {'n':>5} | {'theta=1 (CNF)':>14} | {'theta=4':>10} | {'unweighted MAJ (theta=n/2)':>28}")
    for n in (16, 32, 64, 128, 256, 1024):
        m_cnf = int(n / log2(3))
        m_th4 = int(n / log2(9))
        m_maj = int(n / log2(n + 1))
        print(f"  {n:5d} | {m_cnf:14d} | {m_th4:10d} | {m_maj:28d}")
        check(m_maj <= n, "m_maj sanity")


# ==============================================================================
# MODULE 3: STRATEGY 3 — Dual-Space Bucket-Cell Splitting + m-D Grid Dominance DP
#                        + Matousek Rectangular-MM Prototype
# ==============================================================================

def build_tie_safe_buckets(vals, B_target):
    """
    Partition 1D array `vals` (length N) into tie-safe atomic buckets!
    Every distinct value with frequency > ceil(N / B_target) becomes its OWN atomic
    heavy block (which NEVER straddles any threshold t, because all elements in it
    have identical value!). Remaining elements are grouped into contiguous buckets
    of size <= ceil(N / B_target) split ONLY between distinct values.

    Returns:
      bucket_id: (N,) int64 in {0, ..., K-1}
      b_min: (K,) int64 minimum value in bucket k
      b_max: (K,) int64 maximum value in bucket k
      b_members: list of K 1D int64 arrays of original indices in bucket k
      b_is_atomic: (K,) bool True iff b_min[k] == b_max[k] (zero straddling!)
    """
    N = len(vals)
    cap = max(1, (N + B_target - 1) // B_target)
    order = np.argsort(vals, kind="mergesort")
    svals = vals[order]

    # Identify runs of equal values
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
            # Flush pending multi-value bucket first
            if cur_start is not None:
                b_members.append(order[cur_start:cur_end])
                b_min.append(int(svals[cur_start]))
                b_max.append(int(svals[cur_end - 1]))
                b_is_atomic.append(b_min[-1] == b_max[-1])
                cur_start = cur_end = None
            # Emit heavy tie-block as its own atomic bucket (never straddles!)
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


def dual_bucket_dominance_dp_sharp_sat(a_mat, b_mat, thetas, top_w, top_theta, nL, nR, B_target):
    """
    Algorithm 3B: Exact Dual-Space Bucket-Cell Splitting + m-D Grid Dominance DP
    for ARBITRARY-WEIGHT depth-2 THR o THR #SAT (zero approximation error!).

    Key invariant (tie-safe!):
    For each gate j and each x_L, define threshold t = thetas[j] - u_j(x_L).
    Because bucket intervals [b_min[k], b_max[k]] are strictly disjoint and ordered:
      - If t <= b_min[0]: all buckets satisfy v >= t => cut = -1 (no straddling!).
      - If t > b_max[K-1]: no bucket satisfies v >= t => cut = K (no straddling!).
      - Otherwise find first bucket k0 with b_max[k0] >= t:
          * If t <= b_min[k0] (including whenever bucket k0 is atomic!):
            every bucket k >= k0 has v >= t (g=1), every k < k0 has v < t (g=0) => NO straddling!
            Represent via half-integer cut between k0-1 and k0!
          * If b_min[k0] < t <= b_max[k0]:
            ONLY bucket k0 straddles (and since it's non-atomic, |I_{j,k0}| <= ceil(N_R/B))!
            All k > k0 have g=1, all k < k0 have g=0.

    To unify both cases cleanly on the 2K+1 grid or K+1 grid:
    Index x_L by (lo_j, hi_j):
      - All buckets q < lo_j have g_j = 0.
      - All buckets q >= hi_j have g_j = 1.
      - If hi_j == lo_j: NO straddling bucket!
      - If hi_j == lo_j + 1: ONLY bucket lo_j straddles!
    Better yet: for EVERY interior computation, use a single integer cutoff k_j(x_L) in {0, ..., K}:
      - Non-straddling at k0: set k_j = k0, straddle = -1. Then q >= k_j => g=1, q < k_j => g=0!
      - Straddling at k0: set k_j = k0, straddle = k0. Then q > k_j => g=1, q < k_j => g=0, q == k0 straddles!
    To make the m-D grid DP handle BOTH with a single uniform rule q >= c_j vs q < c_j,
    we count ALL pairs (x_L, x_R) using the rule (q_j >= k_j => g_j = 1, q_j < k_j => g_j = 0)
    in the m-D Grid DP, and THEN for every straddling pair (x_L, x_R) (where q_j(x_R) == straddle_j(x_L)
    for at least one j), we compute BOTH the exact C(x_L, x_R) and the grid-assumed C_grid(x_L, x_R)
    and add the exact correction (C - C_grid)!!
    WAIT A SECOND! Look how clean that correction formula is:
      #SAT = #SAT_grid + sum_{(x_L, x_R) in S_bdry} (C(x_L, x_R) - C_grid(x_L, x_R))!
    Zero special cases in the DP, 100% exact even with arbitrary ties!
    """
    m = a_mat.shape[0]
    bits_L = make_half_bits(nL)
    bits_R = make_half_bits(nR)
    NL, NR = 1 << nL, 1 << nR
    U = bits_L @ a_mat.T   # (NL, m)
    V = bits_R @ b_mat.T   # (NR, m)

    K_list = []
    q_mat = np.empty((NR, m), dtype=np.int64)
    k_mat = np.empty((NL, m), dtype=np.int64)
    strad_mat = np.full((NL, m), -1, dtype=np.int64)
    members_per_gate = []
    caps = []

    for j in range(m):
        q_j, bmin, bmax, bmem, b_atom, cap = build_tie_safe_buckets(V[:, j], B_target)
        K_j = len(bmem)
        K_list.append(K_j)
        q_mat[:, j] = q_j
        members_per_gate.append(bmem)
        caps.append(cap)

        t_vec = thetas[j] - U[:, j]  # (NL,)
        # First bucket k0 with bmax[k0] >= t_vec
        k0 = np.searchsorted(bmax, t_vec, side="left")  # in [0, K_j]
        k_mat[:, j] = k0
        # Straddles iff 0 <= k0 < K_j and bmin[k0] < t_vec <= bmax[k0]
        in_range = k0 < K_j
        idx_in = np.flatnonzero(in_range)
        if len(idx_in) > 0:
            k_in = k0[idx_in]
            is_strad = bmin[k_in] < t_vec[idx_in]
            strad_idx = idx_in[is_strad]
            strad_mat[strad_idx, j] = k_in[is_strad]
            # Sanity: straddling bucket must NEVER be atomic and must have size <= cap
            for b_id in np.unique(k_in[is_strad]):
                assert not b_atom[b_id] and len(bmem[b_id]) <= cap

    # Build grid counts C_grid (shape (K_1+1, ..., K_m+1)) and D_grid (shape (K_1, ..., K_m))
    c_shape = tuple(K + 1 for K in K_list)
    d_shape = tuple(K for K in K_list)
    C_cnt = np.zeros(c_shape, dtype=np.int64)
    D_cnt = np.zeros(d_shape, dtype=np.int64)
    np.add.at(C_cnt, tuple(k_mat[:, j] for j in range(m)), 1)
    np.add.at(D_cnt, tuple(q_mat[:, j] for j in range(m)), 1)

    # Exact m-D Grid Dominance DP over all accepting patterns z in {0, 1}^m
    # For fixed z, for each axis j:
    #   z_j == 1 => need q_j >= k_j => suffix sum over q_j in [k_j, K_j - 1] (0 at k_j = K_j)
    #   z_j == 0 => need q_j <  k_j => prefix sum over q_j in [0, k_j - 1]   (0 at k_j = 0)
    grid_sat = 0
    accepting_patterns = 0
    for mask in range(1 << m):
        g_vec = [(mask >> (m - 1 - j)) & 1 for j in range(m)]
        val = sum(int(top_w[j]) * g_vec[j] for j in range(m))
        if val < top_theta:
            continue
        accepting_patterns += 1
        arr = D_cnt
        for j in range(m):
            K_j = K_list[j]
            pad_shape = list(arr.shape)
            pad_shape[j] = 1
            zeros = np.zeros(tuple(pad_shape), dtype=np.int64)
            if g_vec[j] == 1:
                # Suffix sum: index k gets sum_{q >= k} arr[q], and index K_j gets 0
                rev_cs = np.cumsum(np.flip(arr, axis=j), axis=j)
                suf = np.flip(rev_cs, axis=j)
                arr = np.concatenate([suf, zeros], axis=j)
            else:
                # Prefix sum: index 0 gets 0, index k gets sum_{q < k} arr[q]
                pref = np.cumsum(arr, axis=j)
                arr = np.concatenate([zeros, pref], axis=j)
        grid_sat += int(np.sum(C_cnt * arr))

    # Exact Boundary / Straddling Correction (deduplicated per x_L via timestamp array!)
    seen = np.full(NR, -1, dtype=np.int64)
    total_straddling_pairs = 0
    correction = 0
    for xL in range(NL):
        s_row = strad_mat[xL]
        # Collect unique straddling x_R for this xL
        strad_list = []
        for j in range(m):
            b_id = int(s_row[j])
            if b_id >= 0:
                mem = members_per_gate[j][b_id]
                for xR in mem:
                    if seen[xR] != xL:
                        seen[xR] = xL
                        strad_list.append(int(xR))
        if not strad_list:
            continue
        xR_arr = np.array(strad_list, dtype=np.int64)
        total_straddling_pairs += len(xR_arr)

        # Compute exact C(xL, xR) and grid-assumed C_grid(xL, xR) vectorized over xR_arr
        u_row = U[xL]            # (m,)
        k_row = k_mat[xL]        # (m,)
        v_sub = V[xR_arr]        # (L, m)
        q_sub = q_mat[xR_arr]    # (L, m)
        g_exact = (u_row[None, :] + v_sub >= thetas[None, :]).astype(np.int64)
        g_grid = (q_sub >= k_row[None, :]).astype(np.int64)
        c_exact = (g_exact @ top_w >= top_theta).astype(np.int64)
        c_grid = (g_grid @ top_w >= top_theta).astype(np.int64)
        correction += int(np.sum(c_exact - c_grid))

    return grid_sat + correction, total_straddling_pairs, K_list, accepting_patterns


def matousek_mm_thr_thr(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R, B_target):
    """
    Algorithm 3C: Matousek Bucket-Splitting + Rectangular Matrix Multiplication
    to compute EVERY entry of the NL x NR matrix M_bot and M_top!
    """
    NL, NR = bits_L.shape[0], bits_R.shape[0]
    m = a_mat.shape[0]
    U = bits_L @ a_mat.T
    V = bits_R @ b_mat.T

    # Build P (NL x sum K_j) and Q (sum K_j x NR)
    P_blocks = []
    Q_blocks = []
    strad_events = []  # (j, xL, b_members)
    total_strad_triples = 0

    for j in range(m):
        q_j, bmin, bmax, bmem, b_atom, cap = build_tie_safe_buckets(V[:, j], B_target)
        K_j = len(bmem)
        t_vec = thetas[j] - U[:, j]
        k0 = np.searchsorted(bmax, t_vec, side="left")  # in [0, K_j]

        # P_j[xL, r] = top_w[j] * 1[r > k0[xL]] if straddling at k0, else 1[r >= k0[xL]]
        P_j = np.zeros((NL, K_j), dtype=np.float64)
        Q_j = np.zeros((K_j, NR), dtype=np.float64)
        Q_j[q_j, np.arange(NR)] = 1.0

        for xL in range(NL):
            k = int(k0[xL])
            if k < K_j and bmin[k] < t_vec[xL]:
                # Straddling at k: strictly greater buckets r > k get top_w[j]
                if k + 1 < K_j:
                    P_j[xL, k + 1:] = float(top_w[j])
                strad_events.append((j, xL, bmem[k]))
                total_strad_triples += len(bmem[k])
            else:
                if k < K_j:
                    P_j[xL, k:] = float(top_w[j])
        P_blocks.append(P_j)
        Q_blocks.append(Q_j)

    P = np.hstack(P_blocks)
    Q = np.vstack(Q_blocks)
    # Rectangular MM: (NL x K_tot) * (K_tot x NR)
    M_bot = np.rint(P @ Q).astype(np.int64)

    # Exact straddling fixups
    for j, xL, mem in strad_events:
        hits = (U[xL, j] + V[mem, j] >= thetas[j])
        if np.any(hits):
            M_bot[xL, mem[hits]] += top_w[j]

    M_top = (M_bot >= top_theta).astype(np.int64)
    return M_bot, M_top, P.shape[1], total_strad_triples


def run_module_3():
    print("\n" + "=" * 78)
    print("MODULE 3: STRATEGY 3 — Dual Bucket-Cell Dominance DP & Matousek MM Prototype")
    print("=" * 78)

    rng = np.random.default_rng(31415926)

    # 3A. Exactness audit on arbitrary-weight AND adversarial heavy-tie THR o THR instances
    print("\n[3A] Exact #SAT Verification of Algorithm 3B (Dual Bucket Dominance DP) vs Brute Force:")
    configs = [
        ("Generic large-wt", 10, 2, 100000, 8),
        ("Generic large-wt", 10, 3, 100000, 6),
        ("Heavy-tie {-1,0,1}", 10, 3, 1, 6),
        ("Generic large-wt", 12, 2, 500000, 12),
        ("Generic large-wt", 12, 3, 500000, 8),
        ("Generic large-wt", 12, 4, 500000, 5),
        ("Heavy-tie {-1,0,1}", 12, 4, 1, 6),
        ("Generic large-wt", 14, 2, 1000000, 20),
        ("Generic large-wt", 14, 3, 1000000, 10),
        ("Generic large-wt", 14, 4, 1000000, 6),
        ("Heavy-tie {-1,0,1}", 14, 3, 1, 10),
    ]
    for label, n, m, wscale, B in configs:
        nL = n // 2
        nR = n - nL
        bits_L = make_half_bits(nL)
        bits_R = make_half_bits(nR)
        a_mat = rng.integers(-wscale, wscale + 1, size=(m, nL), dtype=np.int64)
        b_mat = rng.integers(-wscale, wscale + 1, size=(m, nR), dtype=np.int64)
        U = bits_L @ a_mat.T
        V = bits_R @ b_mat.T
        thetas = np.array([int(np.median(U[:, j]) + np.median(V[:, j])) for j in range(m)], dtype=np.int64)
        top_w = rng.integers(-10, 11, size=m, dtype=np.int64)
        top_w[top_w == 0] = 1
        top_theta = int(np.sum(top_w) // 2)

        t0 = time.perf_counter()
        _, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R)
        bf_cnt = int(np.sum(M_top))
        t_bf = time.perf_counter() - t0

        t0 = time.perf_counter()
        dp_cnt, n_strad, K_list, n_acc = dual_bucket_dominance_dp_sharp_sat(
            a_mat, b_mat, thetas, top_w, top_theta, nL, nR, B
        )
        t_dp = time.perf_counter() - t0

        strad_frac = n_strad / float(1 << n)
        bound_frac = m / float(B) + (m / float(1 << nR))
        check(dp_cnt == bf_cnt, f"Alg 3B mismatch on {label} n={n},m={m}: {dp_cnt} vs {bf_cnt}")
        check(strad_frac <= bound_frac + 1e-9,
              f"Straddling fraction {strad_frac:.4f} exceeded theoretical m/B={bound_frac:.4f}")
        print(f"  {label:18s} n={n:2d}, m={m}, B={B:2d}: #SAT={dp_cnt:6d} (EXACT) | "
              f"strad={100*strad_frac:5.2f}% <= {100*m/B:5.1f}% | K={K_list} | "
              f"t_3B={t_dp*1e3:6.2f}ms")

    # 3B. Larger n=16 benchmark (Algorithm 3B vs vectorized brute force)
    print("\n[3B] n = 16 Exact #SAT Prototype Benchmark (2^16 = 65,536 inputs):")
    for m, B in ((2, 32), (3, 12), (4, 6)):
        n = 16
        nL, nR = 8, 8
        bits_L = make_half_bits(nL)
        bits_R = make_half_bits(nR)
        a_mat = rng.integers(-1000000, 1000001, size=(m, nL), dtype=np.int64)
        b_mat = rng.integers(-1000000, 1000001, size=(m, nR), dtype=np.int64)
        U = bits_L @ a_mat.T
        V = bits_R @ b_mat.T
        thetas = np.array([int(np.median(U[:, j]) + np.median(V[:, j])) for j in range(m)], dtype=np.int64)
        top_w = rng.integers(-10, 11, size=m, dtype=np.int64)
        top_w[top_w == 0] = 1
        top_theta = int(np.sum(top_w) // 2)

        _, M_top = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R)
        bf_cnt = int(np.sum(M_top))

        t0 = time.perf_counter()
        dp_cnt, n_strad, K_list, _ = dual_bucket_dominance_dp_sharp_sat(
            a_mat, b_mat, thetas, top_w, top_theta, nL, nR, B
        )
        t_dp = time.perf_counter() - t0
        check(dp_cnt == bf_cnt, f"n=16 Alg 3B mismatch: {dp_cnt} vs {bf_cnt}")
        # Work ratio: (grid ops + straddling pairs) vs 2^n
        grid_cells = int(np.prod([k + 1 for k in K_list]))
        print(f"  n=16, m={m}, B={B:2d}: #SAT={dp_cnt:6d} (EXACT) | strad={n_strad:5d}/{1<<n} ({100*n_strad/(1<<n):5.2f}%) | "
              f"grid={grid_cells:6d} | t_3B={t_dp*1e3:6.2f}ms")

    # 3C. Algorithm 3C (Matousek Bucket + Rectangular MM) exact matrix reconstruction at n=12, 14
    print("\n[3C] Exact Full-Matrix Reconstruction via Algorithm 3C (Matousek Rectangular MM):")
    for n, m, B in ((12, 4, 8), (12, 8, 8), (14, 4, 16), (14, 8, 12)):
        half = n // 2
        bits_L = make_half_bits(half)
        bits_R = make_half_bits(half)
        a_mat = rng.integers(-10000, 10001, size=(m, half), dtype=np.int64)
        b_mat = rng.integers(-10000, 10001, size=(m, half), dtype=np.int64)
        U = bits_L @ a_mat.T
        V = bits_R @ b_mat.T
        thetas = np.array([int(np.median(U[:, j]) + np.median(V[:, j])) for j in range(m)], dtype=np.int64)
        top_w = rng.integers(-10, 11, size=m, dtype=np.int64)
        top_w[top_w == 0] = 1
        top_theta = int(np.sum(top_w) // 2)

        M_bot_ex, M_top_ex = build_thr_thr_matrices(a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R)
        M_bot_mm, M_top_mm, K_inner, strad_triples = matousek_mm_thr_thr(
            a_mat, b_mat, thetas, top_w, top_theta, bits_L, bits_R, B
        )
        check(np.array_equal(M_bot_mm, M_bot_ex), f"Matousek MM M_bot mismatch at n={n},m={m}")
        check(np.array_equal(M_top_mm, M_top_ex), f"Matousek MM M_top mismatch at n={n},m={m}")
        N = 1 << half
        print(f"  n={n:2d} (N={N:3d}), m={m}, B={B:2d}: inner_dim K={K_inner:3d}, "
              f"strad_triples={strad_triples:6d} <= m*N^2/B={m*N*N//B:6d} | 100% EXACT M_bot & M_top!")


# ==============================================================================
# MODULE 4: Exact Numerical Optimization of Rectangular-MM Exponents & Cell Entropy Wall
# ==============================================================================

def rect_mm_exponent(rho, omega, alpha_mm):
    """Upper bound on omega(1, rho, 1) via convexity from (alpha_mm, 2) and (1, omega)."""
    if rho <= alpha_mm:
        return 2.0
    elif rho <= 1.0:
        lam = (omega - 2.0) / (1.0 - alpha_mm)
        return 2.0 + lam * (rho - alpha_mm)
    else:
        # Block-decomposing N x N^rho into N^{rho-1} square N x N products
        return omega + (rho - 1.0)


def optimize_matousek_exponent(mu, omega, alpha_mm):
    """
    Minimize max(omega(1, rho, 1), 2 + 2*mu - rho) over rho >= mu (since m*B >= m => rho >= mu).
    Wait: B >= 1 requires m*B >= m, i.e., rho >= mu.
    """
    best_exp = 2.0 + mu  # naive O(m N^2)
    best_rho = mu
    # Fine grid + exact crossover solve
    lam = (omega - 2.0) / (1.0 - alpha_mm) if alpha_mm < 1.0 else 0.0
    candidates = [mu, alpha_mm, 1.0, 2.0 * mu]
    if alpha_mm < 1.0:
        rho_mid = (2.0 * mu + lam * alpha_mm) / (1.0 + lam)
        candidates.append(rho_mid)
    rho_hi = (2.0 + 2.0 * mu - omega + 1.0) / 2.0
    candidates.append(rho_hi)
    for rho in candidates:
        if rho < mu:
            continue
        e = max(rect_mm_exponent(rho, omega, alpha_mm), 2.0 + 2.0 * mu - rho)
        if e < best_exp:
            best_exp = e
            best_rho = rho
    return best_exp, best_rho


def run_module_4():
    print("\n" + "=" * 78)
    print("MODULE 4: Exact Rectangular-MM Optimization & Hyperplane Cell Entropy Wall")
    print("=" * 78)

    # 4A. Matousek Dominance MM exponent table under WXXZ-2024 vs idealized omega=2
    omega_cur = 2.371552
    alpha_cur = 0.321334
    omega_id = 2.0
    alpha_id = 1.0

    print("\n[4A] Matousek Dominance MM Exponent for Evaluating N x N Matrix of m = N^mu Gates:")
    print(f"     Current: WXXZ-2024 (omega={omega_cur}, alpha={alpha_cur}) vs Idealized (omega=2, alpha=1)")
    print(f"  {'mu':>6} | {'Naive 2+mu':>10} | {'Cur rho*':>8} | {'Cur exp':>9} | {'Id rho*':>8} | {'Id exp':>9} | {'Cur savings':>11}")
    for mu in (0.05, 0.10, 0.160667, 0.25, 0.35, 0.50, 0.70, 0.90):
        e_cur, r_cur = optimize_matousek_exponent(mu, omega_cur, alpha_cur)
        e_id, r_id = optimize_matousek_exponent(mu, omega_id, alpha_id)
        print(f"  {mu:6.4f} | {2.0+mu:10.5f} | {r_cur:8.4f} | {e_cur:9.5f} | {r_id:8.4f} | {e_id:9.5f} | {2.0+mu-e_cur:11.5f}")
        check(e_cur <= 2.0 + mu + 1e-12, "Cur exponent must not exceed naive")
        check(e_id <= e_cur + 1e-12, "Idealized exponent must be <= current")
    # Verify exact free-gate threshold mu_free = alpha_mm / 2
    e_free, _ = optimize_matousek_exponent(alpha_cur / 2.0, omega_cur, alpha_cur)
    check(abs(e_free - 2.0) < 1e-9, f"At mu=alpha/2, exponent must be 2.0, got {e_free}")
    e_free_id, _ = optimize_matousek_exponent(0.5, omega_id, alpha_id)
    check(abs(e_free_id - 2.0) < 1e-9, f"Under omega=2 at mu=0.5, exponent must be 2.0, got {e_free_id}")

    # 4B. Exact Hyperplane Cell Entropy Wall Phi(cn, n/2) vs 2^n
    print("\n[4B] Exact Hyperplane Cell Arrangement Entropy Wall Phi(cn, n/2) at n = 200:")
    n_asym = 200
    d_asym = n_asym // 2
    print(f"  {'c = m/n':>8} | {'exact log2(Phi)/n':>18} | {'theory lim':>12} | {'|err|':>10} | {'vs 2^(n/2) & 2^n':>20}")
    for c in (0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00):
        m = int(round(c * n_asym))
        phi_val = sum(comb(m, j) for j in range(min(m, d_asym) + 1))
        emp_rate = log2(phi_val) / n_asym
        th_rate = c if c <= 1.0 else c * binary_entropy(1.0 / (2.0 * c))
        err = abs(emp_rate - th_rate)
        regime = "< 2^(n/2)" if th_rate < 0.5 else ("= 2^(n/2) SATURATED" if abs(th_rate - 0.5) < 1e-9 else ("in (2^(n/2), 2^n)" if th_rate < 1.0 else ">= 2^n WALL!"))
        print(f"  {c:8.2f} | {emp_rate:18.6f} | {th_rate:12.6f} | {err:10.6f} | {regime:>20}")
        check(err < 0.03, f"Hyperplane entropy asymptotic mismatch at c={c}: {err}")
        if c >= 1.0:
            check(th_rate >= 1.0 - 1e-12, f"Wall c*H(1/(2c)) >= 1 failed at c={c}")

    # 4C. Exact Zaslavsky parallel-hyperplane count Phi_||(m, B-1; d) verification on small grid
    print("\n[4C] Exact Parallel-Hyperplane Zaslavsky Bound Phi_||(m, B-1; d) = sum C(m,j)(B-1)^j:")
    for m, B, d in ((3, 3, 2), (4, 3, 2), (4, 4, 3), (5, 2, 3)):
        z_bound = sum(comb(m, j) * ((B - 1) ** j) for j in range(min(m, d) + 1))
        grid_max = B ** m
        check(z_bound <= grid_max, "Zaslavsky bound must be <= B^m")
        # At d >= m, Zaslavsky sum equals (1 + (B-1))^m = B^m identically!
        if d >= m:
            check(z_bound == grid_max, "At d >= m, Zaslavsky equals B^m")
        print(f"  m={m}, B={B}, d={d}: Phi_|| = {z_bound:5d} <= B^m = {grid_max:5d}")

    # 4D. Exact Algorithm 3B savings table across m
    print("\n[4D] Algorithm 3B Exact #SAT Exponent (1 - 1/(m+1)) for Arbitrary-Weight THR o THR:")
    for m in (1, 2, 3, 4, 5, 10, 20):
        exp_3b = 1.0 - 1.0 / (m + 1)
        exp_3a = 1.0 - 1.0 / (2 * m + 1)
        print(f"  m={m:2d} gates: Alg 3A-Direct = 2^({exp_3a:.4f} n) | Alg 3B-DP = 2^({exp_3b:.4f} n) | "
              f"savings = n/{m+1}")
        check(exp_3b < exp_3a, "Alg 3B strictly dominates Alg 3A")


def main():
    t_start = time.perf_counter()
    print("=" * 78)
    print("MVCT-1 (NEXP not in TC^0) — 5D Non-Polynomial Bypass Verification Suite")
    print("=" * 78)
    run_module_1()
    run_module_2()
    run_module_3()
    run_module_4()
    elapsed = time.perf_counter() - t_start
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED: {CHECKS_PASSED}/{CHECKS_TOTAL} in {elapsed:.2f}s (exit code 0)")
    print("=" * 78)


if __name__ == "__main__":
    main()
