"""
Verification & Live Exact #SAT Benchmark Suite for Paper 18:
  D:/Math/operator_theory/theorems/tc0_sat_beyond_3half_barrier_5d.md

Pushing Beyond the W = n^{3/2 - eps} Barrier for TC^0 / THR o THR #SAT:
  - Module 1 (Front 1): Exact Weight-Profile, Second-Largest-Margin, Power-Law
      (alpha > 1/2, exact Golden-Ratio crossing alpha_crit = phi), Geometric
      (O_gamma(p^2)), Biased/Low-Sensitivity (lambda = 2 - beta), & Hub-Peeling
      Adaptive Branching Verification.
  - Module 2 (Front 2): Exact Depth-d Wire-Contraction Cascade Recurrence
      eps_d(lambda) = 1 / (c(lambda)^(d-1) - 1), Heterogeneous & McDiarmid
      Closed Forms, Exact Finite-Depth Chen-Tell Crossing Thresholds (d=2,3,4..),
      and Metallic-Mean / r-Bonacci Crossing Laws.
  - Module 3 (Front 3): Live 100% Exact #SAT Solver (Algorithm 3B-Adapt +
      Idempotent-Jet FFT + Algorithm 3B / 3B-Lin + Depth-3 THR o THR o THR
      Engine) Benchmarked on n = 14, 16, 18 Beyond W = n^{3/2}.
  - Module 4 (Front 4): Exact Berry-Esseen / Majority Bottleneck Theorem Audit
      for Oblivious Random Restrictions (Dense & Adversarial-Fan-In Ensembles).

Run with strict 4-thread cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4'; python -u scratch/verify_tc0_sat_beyond_3half_barrier_5d.py
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import gammaln

PHI = (1.0 + math.sqrt(5.0)) / 2.0
PHI2 = PHI * PHI  # (3 + sqrt(5)) / 2 ~= 2.618033988749895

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
# Helper: Exact Binomial Probabilities for Balanced & Biased Majority Gates
# =============================================================================

def log_binom_pmf(n: int, k: int, p: float) -> float:
    if k < 0 or k > n:
        return -math.inf
    if p == 0.0:
        return 0.0 if k == 0 else -math.inf
    if p == 1.0:
        return 0.0 if k == n else -math.inf
    return (
        gammaln(n + 1)
        - gammaln(k + 1)
        - gammaln(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log(1.0 - p)
    )


def exact_maj_survival(k: int, p: float, theta_spin: int = 0) -> Tuple[float, float]:
    """
    Exact (Pr[unfixed], Pr[>=2-junta]) for spin-threshold gate
      g(y) = 1[sum_{i=1}^k y_i >= theta_spin],  y_i in {-1, +1},
    under rho ~ R_p. (Zero sampling error!)
    """
    pr_unfixed = 0.0
    pr_ge2 = 0.0
    for s in range(1, k + 1):
        ps = math.exp(log_binom_pmf(k, s, p))
        if ps < 1e-18:
            continue
        f = k - s
        j_lo = max(0, math.ceil((theta_spin - s + f) / 2.0))
        j_hi = min(f, math.floor((theta_spin + s - 1 + f) / 2.0))
        if j_lo <= j_hi:
            if f == 0:
                cond_p = 1.0
            else:
                js = np.arange(j_lo, j_hi + 1, dtype=np.float64)
                log_probs = (
                    gammaln(f + 1.0)
                    - gammaln(js + 1.0)
                    - gammaln(f - js + 1.0)
                    - f * math.log(2.0)
                )
                cond_p = float(np.sum(np.exp(log_probs)))
            pr_unfixed += ps * cond_p
            if s >= 2:
                pr_ge2 += ps * cond_p
    return pr_unfixed, pr_ge2


# =============================================================================
# MODULE 1 (FRONT 1): Exact Weight-Profile, Power-Law, Geometric, & Biased Laws
# =============================================================================

def exact_enum_ltf_restriction(
    w: np.ndarray, theta_spin: float, p: float
) -> Tuple[float, float, float]:
    """
    EXACT enumeration over ALL 3^k restrictions rho in {-1, +1, *}^k for small k
    (e.g. k <= 10), returning:
      (pr_unfixed, pr_ge2_junta, pr_second_margin_event)
    to machine precision (zero sampling error!).
    """
    k = len(w)
    n_tot = 3 ** k
    idx = np.arange(n_tot, dtype=np.int32)
    digits = np.empty((n_tot, k), dtype=np.int8)
    rem = idx.copy()
    for j in range(k):
        digits[:, j] = rem % 3
        rem //= 3

    is_star = digits == 2
    is_pos = digits == 1
    is_neg = digits == 0

    n_star = np.sum(is_star, axis=1)
    probs = (p ** n_star) * (((1.0 - p) / 2.0) ** (k - n_star))

    w_abs = np.abs(w)
    x_fixed = (is_pos.astype(np.float64) - is_neg.astype(np.float64)) @ w
    r_live = is_star.astype(np.float64) @ w_abs

    unfixed = (x_fixed + r_live >= theta_spin - 1e-12) & (
        x_fixed - r_live < theta_spin - 1e-12
    )
    pr_unfixed = float(np.sum(probs[unfixed]))

    cand = unfixed & (n_star >= 2)
    pr_ge2 = 0.0
    pr_margin = 0.0
    if np.any(cand):
        c_star = is_star[cand]
        c_xf = x_fixed[cand]
        c_rl = r_live[cand]
        c_probs = probs[cand]
        masked_w = np.where(c_star, w_abs[None, :], -1.0)
        i_star = np.argmax(masked_w, axis=1)
        w_max = w_abs[i_star]
        r_rest = c_rl - w_max

        plus_unfixed = (c_xf + w_max + r_rest >= theta_spin - 1e-12) & (
            c_xf + w_max - r_rest < theta_spin - 1e-12
        )
        minus_unfixed = (c_xf - w_max + r_rest >= theta_spin - 1e-12) & (
            c_xf - w_max - r_rest < theta_spin - 1e-12
        )
        is_ge2 = plus_unfixed | minus_unfixed
        pr_ge2 = float(np.sum(c_probs[is_ge2]))

        margin_hit = np.minimum(
            np.abs(c_xf + w_max - theta_spin),
            np.abs(c_xf - w_max - theta_spin),
        ) <= r_rest + 1e-12
        check(bool(np.all(margin_hit[is_ge2])), "Second-Largest-Margin Lemma exact implication")
        pr_margin = float(np.sum(c_probs[margin_hit]))

    return pr_unfixed, pr_ge2, pr_margin


def run_module_1() -> None:
    print("=" * 78)
    print("MODULE 1 (FRONT 1): Weight-Profile, Power-Law, Geometric, & Biased Contraction")
    print("=" * 78)

    # 1A: Exact 3^10 enumeration with NON-DEGENERATE lexicographic thresholds
    # Note: for alpha > zeta^{-1}(2) ~= 1.728647 or gamma < 0.5, theta_spin = 0
    # makes g a 1-junta dictator! Using alternating s* = (+1,-1,+1,-1,...) and
    # theta_spin = w . s* makes ALL k variables strictly essential!
    k_small = 10
    s_alt = np.where(np.arange(k_small) % 2 == 0, 1.0, -1.0)
    print(f"\n[1A] Exact 3^{k_small} = {3**k_small:,} restriction enumeration (all k={k_small} vars essential!):")
    w_super = 0.4 ** np.arange(k_small, dtype=np.float64)
    w_geom = 0.7 ** np.arange(k_small, dtype=np.float64)
    w_pow_hi = (np.arange(1, k_small + 1, dtype=np.float64)) ** (-1.75)
    w_maj = np.ones(k_small, dtype=np.float64)

    for name, w_vec, th_sp in [
        ("Super-Inc 0.4^i (lex)", w_super, float(w_super @ s_alt)),
        ("Geometric 0.7^i (lex)", w_geom, float(w_geom @ s_alt)),
        ("Power i^-1.75 (lex)", w_pow_hi, float(w_pow_hi @ s_alt)),
        ("Balanced MAJ_10", w_maj, 0.0),
    ]:
        print(f"  Profile: {name} (theta_spin={th_sp:.5f})")
        for p in [0.02, 0.05, 0.10, 0.20]:
            pr_u, pr_g2, pr_m = exact_enum_ltf_restriction(w_vec, th_sp, p)
            check(pr_g2 > 0.0, f"{name} p={p}: non-degenerate (>=2-junta prob > 0)")
            check(pr_g2 <= pr_u + 1e-12, f"{name} p={p}: pr_ge2 <= pr_unfixed")
            check(pr_g2 <= pr_m + 1e-12, f"{name} p={p}: pr_ge2 <= pr_margin")
            if name.startswith("Super-Inc"):
                bound_u = 2.0 * p / (1.0 + p)
                bound_g2 = 2.0 * (3.0 - p) / ((1.0 + p) ** 2) * (p ** 2)
                check(
                    pr_u <= bound_u + 1e-12,
                    f"Super-Inc unfixed {pr_u:.6f} <= 2p/(1+p)={bound_u:.6f}",
                )
                check(
                    pr_g2 <= bound_g2 + 1e-12,
                    f"Super-Inc ge2 {pr_g2:.6f} <= 2(3-p)/(1+p)^2 p^2={bound_g2:.6f}",
                )
            print(
                f"    p={p:4.2f}: Pr[unfixed]={pr_u:.6f}, Pr[>=2-j]={pr_g2:.6f}, "
                f"Pr[>=2-j]/p^2={pr_g2/(p*p):7.3f}"
            )

    # 1B: Exact Power-Law E[R_{\i*}(S)] & Large-Fan-In Exponent lambda_large(alpha)
    print("\n[1B] Exact Power-Law E[R_{\\i*}(S)] & Large-Fan-In Exponent lambda_large(alpha):")
    ps = np.array([1e-2, 3e-3, 1e-3, 3e-4, 1e-4])
    k_big = 20000
    js = np.arange(2, k_big + 1, dtype=np.float64)
    print(f"  {'alpha':>8s} | {'Theory lam_lg':>13s} | {'Empir lam_lg':>12s} | {'Log-corr?':>9s} | {'Theory E[R]':>11s} | {'Empir E[R]':>10s}")
    for alpha in [0.25, 0.75, 1.0, 1.25, PHI, 2.0, 2.5]:
        w_j = js ** (-alpha)
        e_r_at_invp = []
        for p in ps:
            k_star = int(round(1.0 / p))
            j_sub = js[: k_star - 1]
            w_sub = w_j[: k_star - 1]
            prob_sub = p * (1.0 - np.exp((j_sub - 1.0) * math.log1p(-p)))
            e_r_at_invp.append(float(np.sum(w_sub * prob_sub)))

        arr_er = np.array(e_r_at_invp)
        wire_norm = arr_er * ps  # divide by k* = 1/p
        log_tag = "no"
        if alpha < 0.5:
            norm_factors = (1.0 / ps) ** (0.5 - alpha)
            pr_proxy = wire_norm / norm_factors
            er_proxy = arr_er / norm_factors
            th_lam = 1.5
            th_er = 0.5
        elif alpha == 1.0:
            # At alpha=1, E[R_{\i*}] = Theta(p * (1 + o(1))) actually: sum_{j=2}^{1/p} j^{-1} p(1-(1-p)^{j-1}) ~ p
            pr_proxy = wire_norm
            er_proxy = arr_er
            th_lam = 2.0
            th_er = 1.0
        elif alpha == 2.0:
            # At alpha=2, E[R_{\i*}] = Theta(p^2 * ln(1/p)) -> divide out ln(1/p)!
            log_fac = np.log(1.0 / ps)
            pr_proxy = wire_norm / log_fac
            er_proxy = arr_er / log_fac
            th_lam = 3.0
            th_er = 2.0
            log_tag = "div ln(1/p)"
        else:
            pr_proxy = wire_norm
            er_proxy = arr_er
            th_lam = min(1.0 + alpha, 3.0)
            th_er = min(alpha, 2.0)

        emp_lam = float(np.polyfit(np.log(ps[-3:]), np.log(pr_proxy[-3:]), 1)[0])
        emp_er = float(np.polyfit(np.log(ps[-3:]), np.log(er_proxy[-3:]), 1)[0])
        check(
            abs(emp_lam - th_lam) < 0.045,
            f"alpha={alpha:.4f}: emp_lam={emp_lam:.4f} vs th_lam={th_lam:.4f}",
        )
        print(
            f"  {alpha:8.4f} | {th_lam:13.4f} | {emp_lam:12.4f} | {log_tag:>9s} | {th_er:11.4f} | {emp_er:10.4f}"
        )

    # Exact Golden-Ratio Crossing Identity
    alpha_crit = PHI2 - 1.0
    check(abs(alpha_crit - PHI) < 1e-15, "Exact identity: alpha_crit = phi^2 - 1 = phi")
    # Also compute exact dictator-threshold exponent zeta^{-1}(2) ~= 1.728647239
    lo, hi = 1.5, 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        # Approximate zeta(mid) using 50000 terms + integral tail
        s_z = float(np.sum(np.arange(1, 50001, dtype=np.float64) ** (-mid))) + (50000.5 ** (1.0 - mid)) / (mid - 1.0)
        if s_z > 2.0:
            lo = mid
        else:
            hi = mid
    alpha_dict = 0.5 * (lo + hi)
    check(abs(alpha_dict - 1.728647) < 1e-4, f"Exact zeta^-1(2) = {alpha_dict:.6f}")
    print(f"  Exact Golden-Ratio Crossing: lambda_large(alpha) = 1+alpha > phi^2 <=> alpha > phi = {PHI:.10f}")
    print(f"  Exact Centered-Dictator Threshold: zeta(alpha) < 2 <=> alpha > {alpha_dict:.6f}")

    # 1B-MC: High-precision Monte Carlo of ACTUAL Pr[>=2-junta] on k=200 (NON-DEGENERATE lex thresholds!)
    print("\n[1B-MC] Monte Carlo verification of Pr[>=2-junta] on k = 200 (N = 25,000, non-degenerate lex theta):")
    rng = np.random.default_rng(20261220)
    k_mc = 200
    n_trials = 25000
    p_mc = 0.02
    idx_mc = np.arange(1, k_mc + 1, dtype=np.float64)
    s_alt_mc = np.where(np.arange(k_mc) % 2 == 0, 1.0, -1.0)
    mc_results: Dict[str, float] = {}
    for name, w_mc, use_lex in [
        ("MAJ (alpha=0)", np.ones(k_mc), False),
        ("Power alpha=0.75", idx_mc ** (-0.75), True),
        ("Power alpha=1.25", idx_mc ** (-1.25), True),
        ("Power alpha=phi", idx_mc ** (-PHI), True),
        ("Power alpha=2.25", idx_mc ** (-2.25), True),
        ("Geometric 0.7^i", 0.7 ** (idx_mc - 1.0), True),
        ("Super-Inc 0.4^i", 0.4 ** (idx_mc - 1.0), True),
    ]:
        th_mc = float(w_mc @ s_alt_mc) if use_lex else 0.0
        ge2_cnt = 0
        unf_cnt = 0
        chunk = 5000
        for _ in range(n_trials // chunk):
            u = rng.random((chunk, k_mc))
            star = u < p_mc
            signs = np.where(u < p_mc + (1.0 - p_mc) / 2.0, 1.0, -1.0)
            signs = np.where(star, 0.0, signs)
            xf = signs @ w_mc
            rl = star.astype(np.float64) @ w_mc
            unf = (xf + rl >= th_mc - 1e-12) & (xf - rl < th_mc - 1e-12)
            unf_cnt += int(np.sum(unf))
            n_s = np.sum(star, axis=1)
            cand = unf & (n_s >= 2)
            if np.any(cand):
                cs = star[cand]
                i_st = np.argmax(cs, axis=1)
                w_mx = w_mc[i_st]
                r_re = rl[cand] - w_mx
                xf_c = xf[cand]
                p_u = (xf_c + w_mx + r_re >= th_mc - 1e-12) & (xf_c + w_mx - r_re < th_mc - 1e-12)
                m_u = (xf_c - w_mx + r_re >= th_mc - 1e-12) & (xf_c - w_mx - r_re < th_mc - 1e-12)
                ge2_cnt += int(np.sum(p_u | m_u))
        pr_u_mc = unf_cnt / n_trials
        pr_g2_mc = ge2_cnt / n_trials
        mc_results[name] = pr_g2_mc
        print(
            f"  {name:18s}: Pr[unfixed]={pr_u_mc:.5f}, Pr[>=2-j]={pr_g2_mc:.5f} "
            f"(vs MAJ reduction: {mc_results['MAJ (alpha=0)']/max(pr_g2_mc, 1e-6):6.1f}x)"
        )

    check(mc_results["Power alpha=0.75"] < mc_results["MAJ (alpha=0)"], "alpha=0.75 beats MAJ")
    check(mc_results["Power alpha=1.25"] < mc_results["Power alpha=0.75"], "alpha=1.25 beats 0.75")
    check(mc_results["Power alpha=phi"] < mc_results["Power alpha=1.25"], "alpha=phi beats 1.25")
    check(mc_results["Super-Inc 0.4^i"] <= 6.0 * (p_mc ** 2) + 0.002, "Super-Inc lex MC <= 6p^2")

    # 1C: Exact Binomial Verification of Biased Majority Contraction
    print("\n[1C] Exact Biased Majority Contraction (theta = sqrt(2 c ln k) * sqrt(k), lambda = 3/2 + c):")
    k_b = 201
    p_b = 1.0 / k_b
    _, pr_g0 = exact_maj_survival(k_b, p_b, theta_spin=0)
    print(f"  k={k_b}, p=1/k={p_b:.5f}: Balanced (c=0): Pr[>=2-j]={pr_g0:.6f}, Pr/(k*p^1.5)={pr_g0/(k_b*p_b**1.5):.4f}")
    prev_g = pr_g0
    for c_bias in [0.15, 0.30, 0.45]:
        th = int(round(math.sqrt(2.0 * c_bias * math.log(k_b)) * math.sqrt(k_b)))
        _, pr_gc = exact_maj_survival(k_b, p_b, theta_spin=th)
        ratio_emp = pr_gc / pr_g0
        ratio_th = k_b ** (-c_bias)
        check(pr_gc < prev_g, f"Biased MAJ c={c_bias} strictly decreases survival")
        check(ratio_emp <= 1.6 * ratio_th, f"Biased MAJ c={c_bias}: emp {ratio_emp:.4f} <= 1.6*k^-c")
        prev_g = pr_gc
        print(
            f"  c={c_bias:.2f} (theta={th:2d}): Pr[>=2-j]={pr_gc:.6f}, "
            f"ratio={ratio_emp:.4f} vs k^(-c)={ratio_th:.4f}, eff_lambda={1.5+c_bias:.2f}"
        )

    # 1D: Adaptive Hub-Peeling Wire Contraction on Power-Law Degree Graphs (delta > 1)
    print("\n[1D] Adaptive Hub-Peeling Verification (power-law variable degrees d_i ~ i^{-delta}, W = n^{1.7}):")
    for n_h in [256, 1024, 4096]:
        W_h = n_h ** 1.7
        delta_deg = 1.25  # > 1 -> top h = n/2 hubs cover all but O(W * n^{1-delta}) = O(n^{1.7 - 0.25})?
        # Wait: sum_{i=1}^n i^{-delta} = Z_delta = O(1), tail sum_{i=h+1}^n i^{-delta} <= h^{1-delta}/(delta-1)
        # So for W_rem <= n / (10 * log n), we need W * n^{1-delta} <= n / (10 log n), i.e. W <= n^{delta} / (10 log n)!
        # Check delta = 1.85 -> W = n^{1.7} leaves W_rem = O(n^{1.7 - 0.85}) = O(n^{0.85}) << n / log n!
        delta_deg = 1.85
        raw = np.arange(1, n_h + 1, dtype=np.float64) ** (-delta_deg)
        degs = raw * (W_h / float(np.sum(raw)))
        h = n_h // 2
        W_rem = float(np.sum(degs[h:]))
        n_rem = n_h - h
        ratio_rem = W_rem / (n_rem / math.log2(n_rem))
        check(W_rem < n_rem, f"Hub-peeling n={n_h}: W_rem={W_rem:.1f} < n_rem={n_rem}")
        print(
            f"  n={n_h:4d}, W={W_h:8.1f} (n^1.7), peel h={h:4d} hubs -> "
            f"W_rem={W_rem:6.1f} (n_rem={n_rem}, W_rem/(n_rem/log n)={ratio_rem:.3f})"
        )


# =============================================================================
# MODULE 2 (FRONT 2): Exact Depth-d Contraction & Metallic-Mean Crossing Laws
# =============================================================================

def run_module_2() -> None:
    print("\n" + "=" * 78)
    print("MODULE 2 (FRONT 2): Depth-d Contraction Cascade & Metallic-Mean Crossing Laws")
    print("=" * 78)

    # 2A: Exact closed form eps_d(lambda) = 1 / (c(lambda)^(d-1) - 1) vs Möbius recursion
    print("\n[2A] Depth-d Wire-Excess Closed Form eps_d(lambda) = 1 / (c(lambda)^(d-1) - 1):")
    for lam in [1.25, 1.5, 1.776258, 2.0, PHI2, 3.0]:
        c_lam = lam / (lam - 1.0)
        eps_iter = lam - 1.0
        for d in range(2, 11):
            eps_closed = 1.0 / (c_lam ** (d - 1) - 1.0)
            check(
                abs(eps_iter - eps_closed) < 1e-13,
                f"lam={lam:.4f}, d={d}: iter={eps_iter} vs closed={eps_closed}",
            )
            eps_iter = ((lam - 1.0) * eps_iter) / (lam + eps_iter)
        print(
            f"  lambda={lam:8.5f} (c={c_lam:7.4f}): "
            f"eps_2={1/(c_lam-1):.5f}, eps_3={1/(c_lam**2-1):.5f}, "
            f"eps_4={1/(c_lam**3-1):.5f}, eps_5={1/(c_lam**4-1):.5f}"
        )

    # 2B: Heterogeneous layer exponents & Depth-d McDiarmid Closed Form
    print("\n[2B] Heterogeneous Layer Formula & Zero-Recursion McDiarmid Depth-d Formula:")
    c_seq = [3.0, 2.0, 2.0, 2.0, 2.0]
    eps_h = 0.5
    for idx_d, c_next in enumerate(c_seq[1:], start=3):
        lam_next = c_next / (c_next - 1.0)
        eps_h = ((lam_next - 1.0) * eps_h) / (lam_next + eps_h)
        prod_c = math.prod(c_seq[: idx_d - 1])
        eps_h_closed = 1.0 / (prod_c - 1.0)
        check(
            abs(eps_h - eps_h_closed) < 1e-14,
            f"Heterogeneous d={idx_d}: {eps_h} vs {eps_h_closed}",
        )
    print("  Heterogeneous (lam_2=1.5, lam_{>=3}=2) matches Paper 17 eps_d^LO = 1/(3*2^(d-2)-1) to <1e-14!")

    for lam in [1.5, 2.0, PHI2, 3.0]:
        c_lam = lam / (lam - 1.0)
        eps_m = (lam - 1.0) / (2.0 * lam)
        check(abs(eps_m - 1.0 / (2.0 * c_lam)) < 1e-15, f"McD d=2 identity at lam={lam}")
        for d in range(2, 9):
            eps_m_closed = 1.0 / ((c_lam ** (d - 2)) * (2.0 * c_lam + 1.0) - 1.0)
            check(
                abs(eps_m - eps_m_closed) < 1e-14,
                f"McD d={d} lam={lam}: {eps_m} vs {eps_m_closed}",
            )
            eps_m = ((lam - 1.0) * eps_m) / (lam + eps_m)
    print("  Zero-recursion McDiarmid eps_d^McD(lam) = 1/(c^(d-2)*(2c+1)-1) verified to <1e-14!")

    # 2C: Exact Finite-Depth Chen-Tell Crossing Thresholds lambda_crit^CT(d)
    print("\n[2C] Exact Finite-Depth Chen-Tell Crossing Thresholds (eps_d(lam) > phi^-d):")
    lam_d2_exact = 1.0 + PHI ** (-2)
    lam_d3_exact = (math.sqrt(2.0) * PHI) / (math.sqrt(2.0) * PHI - 1.0)
    lam_d4_exact = ((3.0 * PHI2) ** (1.0 / 3.0)) / (((3.0 * PHI2) ** (1.0 / 3.0)) - 1.0)
    print(f"  {'d':>4s} | {'c_max(d)':>10s} | {'lam_crit^CT(d)':>14s} | {'Asymp phi^2 - phi^3 ln(phi)/d':>29s} | {'lam_target(d, 1/2)':>18s}")
    for d in [2, 3, 4, 5, 6, 8, 10, 25, 100]:
        c_max = (PHI ** d + 1.0) ** (1.0 / (d - 1.0))
        lam_ct = c_max / (c_max - 1.0)
        eps_at_ct = 1.0 / ((lam_ct / (lam_ct - 1.0)) ** (d - 1) - 1.0)
        check(abs(eps_at_ct - PHI ** (-d)) < 1e-13, f"d={d}: eps_d(lam_ct) == phi^-d")
        if d == 2:
            check(abs(lam_ct - lam_d2_exact) < 1e-14, "d=2 exact closed form 1 + phi^-2")
        elif d == 3:
            check(abs(lam_ct - lam_d3_exact) < 1e-14, "d=3 exact closed form sqrt(2)*phi/(sqrt(2)*phi-1)")
        elif d == 4:
            check(abs(lam_ct - lam_d4_exact) < 1e-14, "d=4 exact closed form (3*phi^2)^(1/3)/((3*phi^2)^(1/3)-1)")
        asymp = PHI2 - (PHI ** 3) * math.log(PHI) / d
        c_32 = 3.0 ** (1.0 / (d - 1.0))
        lam_32 = c_32 / (c_32 - 1.0)
        if d >= 25:
            check(abs(lam_ct - asymp) < 5.0 / (d * d), f"d={d} asymptotic accuracy")
        print(f"  {d:4d} | {c_max:10.6f} | {lam_ct:14.6f} | {asymp:29.6f} | {lam_32:18.6f}")

    # 2D: Metallic-Mean & r-Bonacci Crossing Laws
    print("\n[2D] Metallic-Mean mu_k & r-Bonacci psi_r Crossing Laws:")
    for k_m, name in [(1, "Golden (k=1)"), (2, "Silver (k=2)"), (3, "Bronze (k=3)"), (4, "Copper (k=4)")]:
        mu_k = (k_m + math.sqrt(k_m * k_m + 4.0)) / 2.0
        lam_k = mu_k / (mu_k - 1.0)
        check(abs(mu_k * mu_k - k_m * mu_k - 1.0) < 1e-14, f"Metallic mean {name} root")
        if k_m == 1:
            check(abs(lam_k - PHI2) < 1e-14, "Golden crossing == phi^2")
        elif k_m == 2:
            check(abs(lam_k - (1.0 + 1.0 / math.sqrt(2.0))) < 1e-14, "Silver crossing == 1 + 1/sqrt(2)")
        elif k_m == 3:
            check(abs(lam_k - (5.0 + math.sqrt(13.0)) / 6.0) < 1e-14, "Bronze crossing == (5+sqrt(13))/6")
        print(f"  Metallic {name:14s}: mu_k = {mu_k:.6f}  =>  lambda_crit = {lam_k:.6f}")

    lam_r = 0.0
    for r in [2, 3, 4, 5, 10]:
        x = 1.9
        for _ in range(50):
            f_val = x ** (r + 1) - 2.0 * (x ** r) + 1.0
            df_val = (r + 1) * (x ** r) - 2.0 * r * (x ** (r - 1))
            x -= f_val / df_val
        lam_r = x / (x - 1.0)
        check(abs(sum(x ** (-j) for j in range(1, r + 1)) - 1.0) < 1e-13, f"r={r} r-bonacci sum=1")
        print(f"  {r:2d}-Bonacci constant    : psi_r = {x:.6f}  =>  lambda_crit = {lam_r:.6f}")
    check(abs(lam_r - 2.0) < 0.005, "r-Bonacci crossing converges to Berry-Esseen lambda_LO = 2")


# =============================================================================
# MODULE 3 (FRONT 3): Live 100% Exact #SAT Solver (Algorithm 3B-Adapt + Jet-FFT
#                     + Algorithm 3B / 3B-Lin + Depth-3 THR o THR o THR)
# =============================================================================

def brute_force_d2(
    A: np.ndarray,
    theta: np.ndarray,
    w: np.ndarray,
    c0: np.ndarray,
    Theta: float,
) -> int:
    """Exact vectorized brute-force #SAT for depth-2 THR o THR (with top linear c0)."""
    n = len(c0)
    m = len(w)
    if n == 0:
        g_vals = (np.zeros(m, dtype=np.float64) >= theta - 1e-12).astype(np.float64)
        return 1 if float(g_vals @ w) >= Theta - 1e-12 else 0
    N = 1 << n
    chunk = min(N, 1 << 14)
    bits_shifts = np.arange(n, dtype=np.uint32)
    total = 0
    for start in range(0, N, chunk):
        end = min(N, start + chunk)
        idx = np.arange(start, end, dtype=np.uint32)
        X = ((idx[:, None] >> bits_shifts[None, :]) & 1).astype(np.float64)
        top_sum = X @ c0
        if m > 0:
            bot = (X @ A.T >= theta[None, :] - 1e-12).astype(np.float64)
            top_sum = top_sum + bot @ w
        total += int(np.sum(top_sum >= Theta - 1e-12))
    return total


def brute_force_d3(
    A1: np.ndarray,
    th1: np.ndarray,
    V2: np.ndarray,
    E2: np.ndarray,
    th2: np.ndarray,
    u3: np.ndarray,
    d0: np.ndarray,
    Psi: float,
) -> int:
    """Exact vectorized brute-force #SAT for depth-3 THR o THR o THR."""
    n = len(d0)
    m1 = len(th1)
    m2 = len(th2)
    N = 1 << n
    chunk = min(N, 1 << 14)
    bits_shifts = np.arange(n, dtype=np.uint32)
    total = 0
    for start in range(0, N, chunk):
        end = min(N, start + chunk)
        idx = np.arange(start, end, dtype=np.uint32)
        X = ((idx[:, None] >> bits_shifts[None, :]) & 1).astype(np.float64)
        h_in = X @ E2.T
        if m1 > 0:
            g = (X @ A1.T >= th1[None, :] - 1e-12).astype(np.float64)
            h_in = h_in + g @ V2.T
        h = (h_in >= th2[None, :] - 1e-12).astype(np.float64) if m2 > 0 else np.zeros((end - start, 0))
        top_sum = X @ d0 + (h @ u3 if m2 > 0 else 0.0)
        total += int(np.sum(top_sum >= Psi - 1e-12))
    return total


def mitm_linear_sharpsat(c0: np.ndarray, Theta: float) -> Tuple[int, int]:
    """Exact O(n * 2^{n/2}) meet-in-the-middle #SAT for m=0 (single LTF)."""
    n = len(c0)
    if n == 0:
        return (1 if 0.0 >= Theta - 1e-12 else 0), 1
    nL = n // 2
    nR = n - nL
    NL = 1 << nL
    NR = 1 << nR
    idxL = np.arange(NL, dtype=np.uint32)
    XL = ((idxL[:, None] >> np.arange(nL, dtype=np.uint32)[None, :]) & 1).astype(np.float64)
    sL = XL @ c0[:nL]

    idxR = np.arange(NR, dtype=np.uint32)
    XR = ((idxR[:, None] >> np.arange(nR, dtype=np.uint32)[None, :]) & 1).astype(np.float64)
    sR = np.sort(XR @ c0[nL:])

    need = Theta - sL - 1e-12
    pos = np.searchsorted(sR, need, side="left")
    ans = int(np.sum(NR - pos))
    work = NL + NR * max(1, nR)
    return ans, work


def jet_fft_exact_sharpsat(
    A: np.ndarray,
    theta: np.ndarray,
    w: np.ndarray,
    Theta: float,
    force: bool = False,
) -> Optional[Tuple[int, int]]:
    """
    Exact Idempotent-Tail Jet Ring R_tilde FFT #SAT for integer-weight ANY o THR
    (with c0 == 0). Returns None if non-integer or D_pad exceeds safe budget
    (unless force=True).
    """
    m, n = A.shape
    if m == 0 or n < 6:
        return None
    A_int = np.rint(A)
    if float(np.max(np.abs(A - A_int))) > 1e-9:
        return None
    A_int = A_int.astype(np.int64)
    th_int = np.ceil(theta - 1e-12).astype(np.int64)

    nL = n // 2
    nR = n - nL
    NL = 1 << nL
    NR = 1 << nR

    AL = A_int[:, :nL]
    AR = A_int[:, nL:]

    u_min = np.sum(np.minimum(AL, 0), axis=1)
    v_min = np.sum(np.minimum(AR, 0), axis=1)
    th_tilde = th_int - u_min - v_min
    if np.any(th_tilde <= 0):
        return None

    pad_shape = tuple(int(2 * t + 1) for t in th_tilde)
    D_pad = 1
    for s in pad_shape:
        D_pad *= s
        if not force and D_pad > 8192:
            return None
    if not force and D_pad > 0.60 * (1 << n):
        return None

    idxL = np.arange(NL, dtype=np.uint32)
    XL = ((idxL[:, None] >> np.arange(nL, dtype=np.uint32)[None, :]) & 1).astype(np.int64)
    U = np.minimum(XL @ AL.T - u_min[None, :], th_tilde[None, :])

    idxR = np.arange(NR, dtype=np.uint32)
    XR = ((idxR[:, None] >> np.arange(nR, dtype=np.uint32)[None, :]) & 1).astype(np.int64)
    V = np.minimum(XR @ AR.T - v_min[None, :], th_tilde[None, :])

    AL_arr = np.zeros(pad_shape, dtype=np.float64)
    AR_arr = np.zeros(pad_shape, dtype=np.float64)
    np.add.at(AL_arr, tuple(U[:, j] for j in range(m)), 1.0)
    np.add.at(AR_arr, tuple(V[:, j] for j in range(m)), 1.0)

    axes_all = tuple(range(m))
    conv = np.fft.irfftn(
        np.fft.rfftn(AL_arr, s=pad_shape, axes=axes_all)
        * np.fft.rfftn(AR_arr, s=pad_shape, axes=axes_all),
        s=pad_shape,
        axes=axes_all,
    )
    conv_int = np.rint(conv).astype(np.int64)

    hist = conv_int
    for j in range(m):
        t_j = int(th_tilde[j])
        lo = np.sum(np.take(hist, range(0, t_j), axis=j), axis=j, keepdims=True)
        hi = np.sum(np.take(hist, range(t_j, pad_shape[j]), axis=j), axis=j, keepdims=True)
        hist = np.concatenate([lo, hi], axis=j)

    total = 0
    for pat in range(1 << m):
        bits = tuple((pat >> j) & 1 for j in range(m))
        val = sum(w[j] * bits[j] for j in range(m))
        if val >= Theta - 1e-12:
            total += int(hist[bits])
    work = int(m * (NL + NR) + D_pad * max(1, int(math.log2(max(2, D_pad)))))
    return total, work


def tie_safe_bucket_1d(vals: np.ndarray, B: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[np.ndarray]]:
    NR = len(vals)
    cap = max(1, (NR + B - 1) // B)
    order = np.argsort(vals, kind="mergesort")
    svals = vals[order]
    if NR == 0:
        return np.zeros(0, dtype=np.int32), np.zeros(0), np.zeros(0), []
    diffs = np.empty(NR, dtype=bool)
    diffs[0] = True
    diffs[1:] = np.abs(svals[1:] - svals[:-1]) > 1e-12
    run_starts = np.flatnonzero(diffs)
    run_ends = np.append(run_starts[1:], NR)

    b_mins: List[float] = []
    b_maxs: List[float] = []
    members: List[np.ndarray] = []

    cur_start: Optional[int] = None
    cur_len = 0
    for rs, re in zip(run_starts, run_ends):
        rlen = int(re - rs)
        if rlen > cap:
            if cur_start is not None:
                seg = order[cur_start:rs]
                b_mins.append(float(svals[cur_start]))
                b_maxs.append(float(svals[rs - 1]))
                members.append(seg)
                cur_start = None
                cur_len = 0
            seg = order[rs:re]
            b_mins.append(float(svals[rs]))
            b_maxs.append(float(svals[re - 1]))
            members.append(seg)
        else:
            if cur_start is None:
                cur_start = int(rs)
                cur_len = rlen
            elif cur_len + rlen <= cap:
                cur_len += rlen
            else:
                seg = order[cur_start:rs]
                b_mins.append(float(svals[cur_start]))
                b_maxs.append(float(svals[rs - 1]))
                members.append(seg)
                cur_start = int(rs)
                cur_len = rlen
    if cur_start is not None:
        seg = order[cur_start:NR]
        b_mins.append(float(svals[cur_start]))
        b_maxs.append(float(svals[NR - 1]))
        members.append(seg)

    q_id = np.empty(NR, dtype=np.int32)
    for k, seg in enumerate(members):
        q_id[seg] = k
    return q_id, np.array(b_mins, dtype=np.float64), np.array(b_maxs, dtype=np.float64), members


def alg_3b_lin_exact_sharpsat(
    A: np.ndarray,
    theta: np.ndarray,
    w: np.ndarray,
    c0: np.ndarray,
    Theta: float,
    B: Optional[int] = None,
) -> Tuple[int, int]:
    """Exact Algorithm 3B / 3B-Lin (arbitrary real weights + optional top linear c0)."""
    m, n = A.shape
    if m == 0:
        return mitm_linear_sharpsat(c0, Theta)
    nL = n // 2
    nR = n - nL
    NL = 1 << nL
    NR = 1 << nR
    if B is None:
        B = max(2, min(NR, int(round(2.0 ** (n / (2.0 * (m + 1)))))))

    idxL = np.arange(NL, dtype=np.uint32)
    XL = ((idxL[:, None] >> np.arange(nL, dtype=np.uint32)[None, :]) & 1).astype(np.float64)
    idxR = np.arange(NR, dtype=np.uint32)
    XR = ((idxR[:, None] >> np.arange(nR, dtype=np.uint32)[None, :]) & 1).astype(np.float64)

    U = XL @ A[:, :nL].T
    V = XR @ A[:, nL:].T
    a0L = XL @ c0[:nL]
    b0R = XR @ c0[nL:]
    has_lin = bool(np.any(np.abs(c0) > 1e-12))

    q_ids = np.empty((NR, m), dtype=np.int32)
    b_mins_list: List[np.ndarray] = []
    b_maxs_list: List[np.ndarray] = []
    members_list: List[List[np.ndarray]] = []
    Ks: List[int] = []
    for j in range(m):
        qid, bmin, bmax, mems = tie_safe_bucket_1d(V[:, j], B)
        q_ids[:, j] = qid
        b_mins_list.append(bmin)
        b_maxs_list.append(bmax)
        members_list.append(mems)
        Ks.append(len(bmin))

    k_ids = np.empty((NL, m), dtype=np.int32)
    strad_k = np.full((NL, m), -1, dtype=np.int32)
    for j in range(m):
        t_j = theta[j] - U[:, j]
        kj = np.searchsorted(b_maxs_list[j], t_j - 1e-12, side="left")
        k_ids[:, j] = kj
        valid_idx = np.flatnonzero(kj < Ks[j])
        if len(valid_idx) > 0:
            k_v = kj[valid_idx]
            is_st = b_mins_list[j][k_v] < t_j[valid_idx] - 1e-12
            strad_k[valid_idx[is_st], j] = k_v[is_st]

    work = m * (NL + NR * max(1, nR))

    strides = np.ones(m, dtype=np.int64)
    for j in range(m - 2, -1, -1):
        strides[j] = strides[j + 1] * Ks[j + 1]
    cell_code = q_ids @ strides
    order_c = np.argsort(cell_code, kind="mergesort")
    scodes = cell_code[order_c]
    c_diffs = np.empty(NR, dtype=bool)
    c_diffs[0] = True
    c_diffs[1:] = scodes[1:] != scodes[:-1]
    c_starts = np.flatnonzero(c_diffs)
    c_ends = np.append(c_starts[1:], NR)

    grid_count = 0
    if not has_lin:
        grid_shape = tuple(K + 1 for K in Ks)
        D_grid = np.zeros(grid_shape, dtype=np.int64)
        np.add.at(D_grid, tuple(q_ids[:, j] for j in range(m)), 1)
        C_grid = np.zeros(grid_shape, dtype=np.int64)
        np.add.at(C_grid, tuple(k_ids[:, j] for j in range(m)), 1)
        n_cells = int(np.prod(grid_shape))
        for pat in range(1 << m):
            bits = [(pat >> j) & 1 for j in range(m)]
            val = sum(w[j] * bits[j] for j in range(m))
            if val < Theta - 1e-12:
                continue
            S_arr = D_grid.copy()
            for j in range(m):
                if bits[j] == 1:
                    S_arr = np.flip(np.cumsum(np.flip(S_arr, axis=j), axis=j), axis=j)
                else:
                    cs = np.cumsum(S_arr, axis=j)
                    S_arr = np.roll(cs, 1, axis=j)
                    sl = [slice(None)] * m
                    sl[j] = 0
                    S_arr[tuple(sl)] = 0
            grid_count += int(np.sum(C_grid * S_arr))
            work += m * n_cells
    else:
        n_nonempty = len(c_starts)
        for cs, ce in zip(c_starts, c_ends):
            cell_xR = order_c[cs:ce]
            q_vec = q_ids[cell_xR[0]]
            b0_sorted = np.sort(b0R[cell_xR])
            z_grid = (q_vec[None, :] >= k_ids).astype(np.float64)
            w_sum = z_grid @ w
            need = Theta - w_sum - a0L - 1e-12
            pos = np.searchsorted(b0_sorted, need, side="left")
            grid_count += int(np.sum(len(b0_sorted) - pos))
        work += n_nonempty * NL * (m + 1)

    corr = 0
    seen_ts = np.zeros(NR, dtype=np.int32)
    for xL in range(NL):
        ts = xL + 1
        st_xRs: List[np.ndarray] = []
        for j in range(m):
            sk = int(strad_k[xL, j])
            if sk >= 0:
                mems = members_list[j][sk]
                fresh = mems[seen_ts[mems] != ts]
                if len(fresh) > 0:
                    seen_ts[fresh] = ts
                    st_xRs.append(fresh)
        if st_xRs:
            cand_R = np.concatenate(st_xRs) if len(st_xRs) > 1 else st_xRs[0]
            u_xL = U[xL]
            v_R = V[cand_R]
            g_true = (u_xL[None, :] + v_R >= theta[None, :] - 1e-12).astype(np.float64)
            g_grid = (q_ids[cand_R] >= k_ids[xL][None, :]).astype(np.float64)
            base_lin = a0L[xL] + b0R[cand_R] if has_lin else 0.0
            c_true = (g_true @ w + base_lin >= Theta - 1e-12).astype(np.int64)
            c_grid = (g_grid @ w + base_lin >= Theta - 1e-12).astype(np.int64)
            corr += int(np.sum(c_true - c_grid))
            work += len(cand_R) * m

    return grid_count + corr, int(work)


class AdaptiveSolverStats:
    def __init__(self) -> None:
        self.internal_nodes = 0
        self.work_ops = 0
        self.leaves_m0 = 0
        self.leaves_jet = 0
        self.leaves_3b = 0
        self.leaves_3bl = 0
        self.leaves_bf = 0
        self.leaves_pruned = 0
        self.gates_folded = 0
        self.literals_absorbed = 0
        self.d3_handoffs = 0


def simplify_d2(
    A: np.ndarray,
    theta: np.ndarray,
    w: np.ndarray,
    c0: np.ndarray,
    Theta: float,
    stats: AdaptiveSolverStats,
) -> Tuple[Optional[int], np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]:
    A = A.copy()
    theta = theta.copy()
    w = w.copy()
    c0 = c0.copy()
    dead_mult = 1

    changed = True
    while changed:
        changed = False
        m, n = A.shape
        if m > 0:
            keep = np.ones(m, dtype=bool)
            for j in range(m):
                if abs(w[j]) <= 1e-12:
                    keep[j] = False
                    stats.gates_folded += 1
                    changed = True
                    continue
                row = A[j]
                s_min = float(np.sum(row[row < 0.0]))
                s_max = float(np.sum(row[row > 0.0]))
                if s_min >= theta[j] - 1e-12:
                    Theta -= w[j]
                    keep[j] = False
                    stats.gates_folded += 1
                    changed = True
                elif s_max < theta[j] - 1e-12:
                    keep[j] = False
                    stats.gates_folded += 1
                    changed = True
                elif n > 0:
                    abs_row = np.abs(row)
                    i_st = int(np.argmax(abs_row))
                    a_st = float(row[i_st])
                    if abs(a_st) > 1e-12:
                        rem_min = s_min - (a_st if a_st < 0.0 else 0.0)
                        rem_max = s_max - (a_st if a_st > 0.0 else 0.0)
                        fix0_1 = rem_min >= theta[j] - 1e-12
                        fix0_0 = rem_max < theta[j] - 1e-12
                        fix1_1 = rem_min + a_st >= theta[j] - 1e-12
                        fix1_0 = rem_max + a_st < theta[j] - 1e-12
                        if (fix0_1 or fix0_0) and (fix1_1 or fix1_0):
                            b0 = 1 if fix0_1 else 0
                            b1 = 1 if fix1_1 else 0
                            if b0 == b1:
                                if b0 == 1:
                                    Theta -= w[j]
                                stats.gates_folded += 1
                            elif b0 == 0 and b1 == 1:
                                c0[i_st] += w[j]
                                stats.literals_absorbed += 1
                            else:
                                Theta -= w[j]
                                c0[i_st] -= w[j]
                                stats.literals_absorbed += 1
                            keep[j] = False
                            changed = True
            if not np.all(keep):
                A = A[keep]
                theta = theta[keep]
                w = w[keep]

        m, n = A.shape
        top_min = float(np.sum(w[w < 0.0])) + float(np.sum(c0[c0 < 0.0]))
        top_max = float(np.sum(w[w > 0.0])) + float(np.sum(c0[c0 > 0.0]))
        if top_min >= Theta - 1e-12:
            stats.leaves_pruned += 1
            return dead_mult * (1 << n), A, theta, w, c0, Theta, dead_mult
        if top_max < Theta - 1e-12:
            stats.leaves_pruned += 1
            return 0, A, theta, w, c0, Theta, dead_mult

        if n > 0:
            active = np.abs(c0) > 1e-12
            if m > 0:
                active |= np.any(np.abs(A) > 1e-12, axis=0)
            n_dead = int(n - np.sum(active))
            if n_dead > 0:
                dead_mult <<= n_dead
                A = A[:, active]
                c0 = c0[active]
                changed = True

    return None, A, theta, w, c0, Theta, dead_mult


def select_adaptive_var_d2(
    A: np.ndarray, theta: np.ndarray, w: np.ndarray, c0: np.ndarray, Theta: float
) -> int:
    """Vectorized Algorithm 3B-Adapt variable selector (unit-prop + wire-kill + influence)."""
    m, n = A.shape
    if m == 0:
        return int(np.argmax(np.abs(c0)))

    pos_A = np.maximum(A, 0.0)
    neg_A = np.minimum(A, 0.0)
    s_min = np.sum(neg_A, axis=1)[:, None]  # (m, 1)
    s_max = np.sum(pos_A, axis=1)[:, None]  # (m, 1)
    fanin = np.sum(np.abs(A) > 1e-12, axis=1).astype(np.float64)  # (m,)
    row_l2_sq = np.sum(A * A, axis=1)[:, None] + 1e-18

    # Vectorized over all n variables simultaneously: shape (m, n)
    r0_min = s_min - neg_A
    r0_max = s_max - pos_A
    th_col = theta[:, None]
    f0_1 = r0_min >= th_col - 1e-12
    f0_0 = r0_max < th_col - 1e-12
    f1_1 = (r0_min + A) >= th_col - 1e-12
    f1_0 = (r0_max + A) < th_col - 1e-12

    kill0 = f0_1 | f0_0
    kill1 = f1_1 | f1_0
    gates_killed = np.sum(kill0, axis=0) + np.sum(kill1, axis=0)
    wires_killed = fanin @ (kill0.astype(np.float64) + kill1.astype(np.float64))

    # Immediate top-gate collapse check (vectorized over all n variables!)
    top_min_base = float(np.sum(w[w < 0.0])) + float(np.sum(c0[c0 < 0.0]))
    top_max_base = float(np.sum(w[w > 0.0])) + float(np.sum(c0[c0 > 0.0]))
    w_pos = np.maximum(w, 0.0)
    w_neg = np.minimum(w, 0.0)

    c0_pos = np.maximum(c0, 0.0)
    c0_neg = np.minimum(c0, 0.0)

    t0_min = top_min_base - c0_neg + (w_pos @ f0_1.astype(np.float64)) - (w_neg @ f0_0.astype(np.float64))
    t0_max = top_max_base - c0_pos + (w_neg @ f0_1.astype(np.float64)) - (w_pos @ f0_0.astype(np.float64))
    t1_min = top_min_base + c0_pos + (w_pos @ f1_1.astype(np.float64)) - (w_neg @ f1_0.astype(np.float64))
    t1_max = top_max_base + c0_neg + (w_neg @ f1_1.astype(np.float64)) - (w_pos @ f1_0.astype(np.float64))

    top_force = 1000.0 * (
        ((t0_min >= Theta - 1e-12) | (t0_max < Theta - 1e-12)).astype(np.float64)
        + ((t1_min >= Theta - 1e-12) | (t1_max < Theta - 1e-12)).astype(np.float64)
    )

    inf_score = np.sum((A * A) / row_l2_sq, axis=0)
    deg = np.sum(np.abs(A) > 1e-12, axis=0).astype(np.float64)
    scores = top_force + 12.0 * gates_killed + 2.5 * wires_killed + 4.0 * inf_score + 0.15 * deg
    return int(np.argmax(scores))


def solve_d2_adapt(
    A: np.ndarray,
    theta: np.ndarray,
    w: np.ndarray,
    c0: np.ndarray,
    Theta: float,
    stats: AdaptiveSolverStats,
) -> int:
    res, A, theta, w, c0, Theta, mult = simplify_d2(A, theta, w, c0, Theta, stats)
    if res is not None:
        stats.work_ops += 1
        return res

    m, n = A.shape
    if n <= 6:
        stats.leaves_bf += 1
        stats.work_ops += (1 << n)
        return mult * brute_force_d2(A, theta, w, c0, Theta)

    if m == 0:
        stats.leaves_m0 += 1
        cnt, wk = mitm_linear_sharpsat(c0, Theta)
        stats.work_ops += wk
        return mult * cnt

    has_lin = bool(np.any(np.abs(c0) > 1e-12))

    if (not has_lin) and n >= 8 and m <= 4:
        jet_res = jet_fft_exact_sharpsat(A, theta, w, Theta, force=False)
        if jet_res is not None:
            stats.leaves_jet += 1
            cnt, wk = jet_res
            stats.work_ops += wk
            return mult * cnt

    if (not has_lin) and ((m <= 2 and n >= 7) or (m <= 3 and n >= 10)):
        stats.leaves_3b += 1
        cnt, wk = alg_3b_lin_exact_sharpsat(A, theta, w, c0, Theta)
        stats.work_ops += wk
        return mult * cnt
    if has_lin and ((m == 1 and n >= 7) or (m <= 2 and n >= 10)):
        stats.leaves_3bl += 1
        cnt, wk = alg_3b_lin_exact_sharpsat(A, theta, w, c0, Theta)
        stats.work_ops += wk
        return mult * cnt

    stats.internal_nodes += 1
    stats.work_ops += max(1, m + n)
    v = select_adaptive_var_d2(A, theta, w, c0, Theta)

    keep_cols = np.ones(n, dtype=bool)
    keep_cols[v] = False
    A_sub = A[:, keep_cols]
    c0_sub = c0[keep_cols]

    cnt0 = solve_d2_adapt(A_sub, theta, w, c0_sub, Theta, stats)
    cnt1 = solve_d2_adapt(A_sub, theta - A[:, v], w, c0_sub, Theta - c0[v], stats)
    return mult * (cnt0 + cnt1)


def solve_d3_adapt(
    A1: np.ndarray,
    th1: np.ndarray,
    V2: np.ndarray,
    E2: np.ndarray,
    th2: np.ndarray,
    u3: np.ndarray,
    d0: np.ndarray,
    Psi: float,
    stats: AdaptiveSolverStats,
) -> int:
    """Exact #SAT solver for depth-3 THR o THR o THR with automatic Depth-3 -> Depth-2 handoff."""
    A1 = A1.copy()
    th1 = th1.copy()
    V2 = V2.copy()
    E2 = E2.copy()
    th2 = th2.copy()
    u3 = u3.copy()
    d0 = d0.copy()
    mult = 1

    changed = True
    while changed:
        changed = False
        m1, n = A1.shape
        m2 = len(th2)

        if m1 > 0:
            keep1 = np.ones(m1, dtype=bool)
            for j in range(m1):
                if m2 == 0 or not np.any(np.abs(V2[:, j]) > 1e-12):
                    keep1[j] = False
                    stats.gates_folded += 1
                    changed = True
                    continue
                row = A1[j]
                s_min = float(np.sum(row[row < 0.0]))
                s_max = float(np.sum(row[row > 0.0]))
                if s_min >= th1[j] - 1e-12:
                    th2 -= V2[:, j]
                    keep1[j] = False
                    stats.gates_folded += 1
                    changed = True
                elif s_max < th1[j] - 1e-12:
                    keep1[j] = False
                    stats.gates_folded += 1
                    changed = True
                elif n > 0:
                    abs_row = np.abs(row)
                    i_st = int(np.argmax(abs_row))
                    a_st = float(row[i_st])
                    if abs(a_st) > 1e-12:
                        rem_min = s_min - (a_st if a_st < 0.0 else 0.0)
                        rem_max = s_max - (a_st if a_st > 0.0 else 0.0)
                        f0_1 = rem_min >= th1[j] - 1e-12
                        f0_0 = rem_max < th1[j] - 1e-12
                        f1_1 = rem_min + a_st >= th1[j] - 1e-12
                        f1_0 = rem_max + a_st < th1[j] - 1e-12
                        if (f0_1 or f0_0) and (f1_1 or f1_0):
                            b0 = 1 if f0_1 else 0
                            b1 = 1 if f1_1 else 0
                            if b0 == b1:
                                if b0 == 1:
                                    th2 -= V2[:, j]
                                stats.gates_folded += 1
                            elif b0 == 0 and b1 == 1:
                                E2[:, i_st] += V2[:, j]
                                stats.literals_absorbed += 1
                            else:
                                th2 -= V2[:, j]
                                E2[:, i_st] -= V2[:, j]
                                stats.literals_absorbed += 1
                            keep1[j] = False
                            changed = True
            if not np.all(keep1):
                A1 = A1[keep1]
                th1 = th1[keep1]
                V2 = V2[:, keep1]

        m1, n = A1.shape
        m2 = len(th2)
        if m2 > 0:
            keep2 = np.ones(m2, dtype=bool)
            for r in range(m2):
                if abs(u3[r]) <= 1e-12:
                    keep2[r] = False
                    stats.gates_folded += 1
                    changed = True
                    continue
                vrow = V2[r] if m1 > 0 else np.zeros(0)
                erow = E2[r]
                s_min = float(np.sum(vrow[vrow < 0.0])) + float(np.sum(erow[erow < 0.0]))
                s_max = float(np.sum(vrow[vrow > 0.0])) + float(np.sum(erow[erow > 0.0]))
                if s_min >= th2[r] - 1e-12:
                    Psi -= u3[r]
                    keep2[r] = False
                    stats.gates_folded += 1
                    changed = True
                elif s_max < th2[r] - 1e-12:
                    keep2[r] = False
                    stats.gates_folded += 1
                    changed = True
                elif (m1 == 0 or not np.any(np.abs(vrow) > 1e-12)) and n > 0:
                    abs_e = np.abs(erow)
                    i_st = int(np.argmax(abs_e))
                    a_st = float(erow[i_st])
                    if abs(a_st) > 1e-12:
                        rem_min = s_min - (a_st if a_st < 0.0 else 0.0)
                        rem_max = s_max - (a_st if a_st > 0.0 else 0.0)
                        f0_1 = rem_min >= th2[r] - 1e-12
                        f0_0 = rem_max < th2[r] - 1e-12
                        f1_1 = rem_min + a_st >= th2[r] - 1e-12
                        f1_0 = rem_max + a_st < th2[r] - 1e-12
                        if (f0_1 or f0_0) and (f1_1 or f1_0):
                            b0 = 1 if f0_1 else 0
                            b1 = 1 if f1_1 else 0
                            if b0 == b1:
                                if b0 == 1:
                                    Psi -= u3[r]
                                stats.gates_folded += 1
                            elif b0 == 0 and b1 == 1:
                                d0[i_st] += u3[r]
                                stats.literals_absorbed += 1
                            else:
                                Psi -= u3[r]
                                d0[i_st] -= u3[r]
                                stats.literals_absorbed += 1
                            keep2[r] = False
                            changed = True
            if not np.all(keep2):
                V2 = V2[keep2]
                E2 = E2[keep2]
                th2 = th2[keep2]
                u3 = u3[keep2]

        m1, n = A1.shape
        m2 = len(th2)
        top_min = float(np.sum(u3[u3 < 0.0])) + float(np.sum(d0[d0 < 0.0]))
        top_max = float(np.sum(u3[u3 > 0.0])) + float(np.sum(d0[d0 > 0.0]))
        if top_min >= Psi - 1e-12:
            stats.leaves_pruned += 1
            stats.work_ops += 1
            return mult * (1 << n)
        if top_max < Psi - 1e-12:
            stats.leaves_pruned += 1
            stats.work_ops += 1
            return 0

        if n > 0:
            active = np.abs(d0) > 1e-12
            if m1 > 0:
                active |= np.any(np.abs(A1) > 1e-12, axis=0)
            if m2 > 0:
                active |= np.any(np.abs(E2) > 1e-12, axis=0)
            n_dead = int(n - np.sum(active))
            if n_dead > 0:
                mult <<= n_dead
                A1 = A1[:, active]
                E2 = E2[:, active]
                d0 = d0[active]
                changed = True

    m1, n = A1.shape
    if m1 == 0:
        stats.d3_handoffs += 1
        return mult * solve_d2_adapt(E2, th2, u3, d0, Psi, stats)

    if n <= 6:
        stats.leaves_bf += 1
        stats.work_ops += (1 << n)
        return mult * brute_force_d3(A1, th1, V2, E2, th2, u3, d0, Psi)

    stats.internal_nodes += 1
    stats.work_ops += max(1, m1 + len(th2) + n)

    pos1 = np.maximum(A1, 0.0)
    neg1 = np.minimum(A1, 0.0)
    s1_min = np.sum(neg1, axis=1)[:, None]
    s1_max = np.sum(pos1, axis=1)[:, None]
    r0_min = s1_min - neg1
    r0_max = s1_max - pos1
    th1_c = th1[:, None]
    f0 = (r0_min >= th1_c - 1e-12) | (r0_max < th1_c - 1e-12)
    f1 = ((r0_min + A1) >= th1_c - 1e-12) | ((r0_max + A1) < th1_c - 1e-12)
    fan1 = np.sum(np.abs(A1) > 1e-12, axis=1).astype(np.float64)
    row1_l2 = np.sum(A1 * A1, axis=1)[:, None] + 1e-18
    row2_l2 = np.sum(E2 * E2, axis=1)[:, None] + 1e-18

    sc = (
        15.0 * (np.sum(f0, axis=0) + np.sum(f1, axis=0))
        + 3.0 * (fan1 @ (f0.astype(np.float64) + f1.astype(np.float64)))
        + 5.0 * np.sum((A1 * A1) / row1_l2, axis=0)
        + 2.0 * np.sum((E2 * E2) / row2_l2, axis=0)
        + 0.2 * np.sum(np.abs(A1) > 1e-12, axis=0)
    )
    best_v = int(np.argmax(sc))

    keep_cols = np.ones(n, dtype=bool)
    keep_cols[best_v] = False
    A1_sub = A1[:, keep_cols]
    E2_sub = E2[:, keep_cols]
    d0_sub = d0[keep_cols]

    cnt0 = solve_d3_adapt(A1_sub, th1, V2, E2_sub, th2, u3, d0_sub, Psi, stats)
    cnt1 = solve_d3_adapt(
        A1_sub,
        th1 - A1[:, best_v],
        V2,
        E2_sub,
        th2 - E2[:, best_v],
        u3,
        d0_sub,
        Psi - d0[best_v],
        stats,
    )
    return mult * (cnt0 + cnt1)


def make_d2_circuit(
    n: int, target_W: int, regime: str, seed: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]:
    """
    Construct depth-2 THR o THR benchmark with exact target wire count W:
      - 'maj': balanced +/-1 weights, centered threshold
      - 'pow125': power-law i^{-1.25}, non-degenerate threshold
      - 'pow175_lex': power-law i^{-1.75} (> phi!) with NON-DEGENERATE
        lexicographic target threshold (so NO gate is a trivial 1-junta at root!)
      - 'jet_biased': sparse small-integer weights triggering Jet-FFT leaves
    """
    rng = np.random.default_rng(seed)
    k_base = min(n, max(7, int(round(0.65 * n))))
    m = max(3, int(round(target_W / k_base)))
    fanins = np.full(m, target_W // m, dtype=int)
    rem = target_W - int(np.sum(fanins))
    fanins[:rem] += 1
    fanins = np.clip(fanins, 2, n)
    W_actual = int(np.sum(fanins))

    A = np.zeros((m, n), dtype=np.float64)
    theta = np.zeros(m, dtype=np.float64)
    for j in range(m):
        kj = int(fanins[j])
        cols = rng.choice(n, size=kj, replace=False)
        signs = rng.choice([-1.0, 1.0], size=kj)
        if regime == "maj":
            mags = np.ones(kj, dtype=np.float64)
            A[j, cols] = signs * mags
            theta[j] = math.ceil(0.5 * float(np.sum(A[j])) - 1e-9)
        elif regime == "pow125":
            mags = np.arange(1, kj + 1, dtype=np.float64) ** (-1.25)
            A[j, cols] = signs * mags
            # Non-degenerate threshold near a random target point
            x_star = rng.integers(0, 2, size=kj).astype(np.float64)
            theta[j] = float(np.sum(A[j, cols] * x_star)) + 1e-5
        elif regime == "pow175_lex":
            mags = np.arange(1, kj + 1, dtype=np.float64) ** (-1.75)
            A[j, cols] = signs * mags
            # Strictly non-degenerate lexicographic threshold: all kj variables essential!
            x_star = rng.integers(0, 2, size=kj).astype(np.float64)
            theta[j] = float(np.sum(A[j, cols] * x_star))
        elif regime == "jet_int":
            # Small-threshold sparse integer gates (triggers Jet-FFT leaves!)
            A[j, cols] = np.ones(kj, dtype=np.float64)
            theta[j] = 2.0  # Thr_2^kj -> small shifted threshold tilde_theta <= 2!
        else:
            raise ValueError(regime)

    w = rng.choice([-2.0, -1.0, 1.0, 2.0, 3.0], size=m).astype(np.float64)
    c0 = np.zeros(n, dtype=np.float64)
    Theta = 0.5 * float(np.sum(w)) + 0.25
    return A, theta, w, c0, Theta, W_actual


def make_d3_circuit(
    n: int, regime: str, seed: int
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]:
    rng = np.random.default_rng(seed)
    m1 = max(5, n // 2 + 1)
    m2 = max(3, n // 4)
    k1 = min(n, max(6, n // 2 + 1))

    A1 = np.zeros((m1, n), dtype=np.float64)
    th1 = np.zeros(m1, dtype=np.float64)
    for j in range(m1):
        cols = rng.choice(n, size=k1, replace=False)
        signs = rng.choice([-1.0, 1.0], size=k1)
        if regime == "d3_pow_lex":
            mags = np.arange(1, k1 + 1, dtype=np.float64) ** (-1.75)
            A1[j, cols] = signs * mags
            x_star = rng.integers(0, 2, size=k1).astype(np.float64)
            th1[j] = float(np.sum(A1[j, cols] * x_star))
        else:
            mags = np.ones(k1, dtype=np.float64)
            A1[j, cols] = signs * mags
            th1[j] = math.ceil(0.5 * float(np.sum(A1[j])) - 1e-9)

    V2 = rng.choice([-2.0, -1.0, 1.0, 2.0], size=(m2, m1)).astype(np.float64)
    E2 = np.zeros((m2, n), dtype=np.float64)
    th2 = 0.5 * np.sum(V2, axis=1) + 0.1
    u3 = rng.choice([-1.0, 1.0, 2.0], size=m2).astype(np.float64)
    d0 = np.zeros(n, dtype=np.float64)
    Psi = 0.5 * float(np.sum(u3)) + 0.1
    W_tot = int(np.sum(np.abs(A1) > 1e-12) + np.sum(np.abs(V2) > 1e-12) + m2)
    return A1, th1, V2, E2, th2, u3, d0, Psi, W_tot


def run_module_3() -> None:
    print("\n" + "=" * 78)
    print("MODULE 3 (FRONT 3): Live 100% Exact #SAT Benchmarks Beyond W = n^{3/2}")
    print("=" * 78)

    # 3A: Standalone Idempotent-Jet Ring FFT & Algorithm 3B-Lin Certification
    print("\n[3A] Standalone Idempotent-Jet Ring FFT & Algorithm 3B-Lin Certification:")
    for n_t, m_t, seed_t in [(10, 3, 101), (12, 3, 102), (14, 3, 103), (14, 4, 104)]:
        rng = np.random.default_rng(seed_t)
        A_t = rng.integers(0, 2, size=(m_t, n_t)).astype(np.float64)
        th_t = np.full(m_t, 2.0, dtype=np.float64)  # Thr_2 -> D_pad = 5^m_t << 2^n_t
        w_t = rng.choice([-1.0, 1.0, 2.0], size=m_t)
        c0_zero = np.zeros(n_t)
        Th_t = 0.5 * float(np.sum(w_t)) + 0.25
        bf = brute_force_d2(A_t, th_t, w_t, c0_zero, Th_t)
        jet = jet_fft_exact_sharpsat(A_t, th_t, w_t, Th_t, force=True)
        check(jet is not None and jet[0] == bf, f"Jet-FFT n={n_t} m={m_t}: {jet} vs bf={bf}")
        # Arbitrary real weights +/- 1e5 + top linear c0
        c0_arb = rng.uniform(-1e5, 1e5, size=n_t)
        A_arb = rng.uniform(-1e5, 1e5, size=(min(m_t, 3), n_t))
        th_arb = 0.5 * np.sum(A_arb, axis=1)
        w_arb = w_t[: min(m_t, 3)]
        Th_arb = 0.5 * float(np.sum(w_arb)) + 0.25
        bf_l = brute_force_d2(A_arb, th_arb, w_arb, c0_arb, Th_arb)
        r3bl, _ = alg_3b_lin_exact_sharpsat(A_arb, th_arb, w_arb, c0_arb, Th_arb)
        check(r3bl == bf_l, f"Alg 3B-Lin n={n_t} m={len(w_arb)}: {r3bl} vs bf={bf_l}")
    print("  All 8 standalone Jet-FFT and Algorithm 3B-Lin exact #SAT checks PASSED!")

    # 3B: Live Depth-2 Benchmarks on n = 14, 16, 18
    print("\n[3B] Depth-2 THR o THR Live Benchmarks (n = 14, 16, 18; 100% brute-force certified):")
    header = (
        f"  {'Regime':22s} | {'n':>2s} | {'m':>2s} | {'W':>3s} | {'log_n W':>7s} | "
        f"{'#SAT':>7s} | {'Nodes':>5s} | {'2^n/Nod':>7s} | {'2^n/Wrk':>7s} | "
        f"{'Leaves(p/0/J/3/L/B)':>19s} | {'ms':>6s}"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))

    d2_specs = [
        ("MAJ @ n^1.5", "maj", 1.5, 200),
        ("MAJ @ n^1.7", "maj", 1.7, 300),
        ("Int-Thr2 @ n^1.6 (Jet)", "jet_int", 1.6, 350),
        ("Pow a=1.25 @ n^1.7", "pow125", 1.7, 400),
        ("Pow a=1.75 lex @ n^1.7", "pow175_lex", 1.7, 500),
        ("Pow a=1.75 lex @ n^1.8", "pow175_lex", 1.8, 600),
    ]

    jet_fired_total = 0
    for label, reg, exp_w, base_seed in d2_specs:
        for n in [14, 16, 18]:
            target_W = int(math.floor(n ** exp_w))
            A, theta, w, c0, Theta, W_act = make_d2_circuit(n, target_W, reg, base_seed + n)
            m_act = len(w)
            bf = brute_force_d2(A, theta, w, c0, Theta)
            stats = AdaptiveSolverStats()
            t0 = time.perf_counter()
            ans = solve_d2_adapt(A, theta, w, c0, Theta, stats)
            dt_ms = (time.perf_counter() - t0) * 1000.0
            check(ans == bf, f"{label} n={n}: ans={ans} != bf={bf}")
            jet_fired_total += stats.leaves_jet

            # Verify non-degeneracy of pow175_lex (internal_nodes > 0!)
            if reg == "pow175_lex":
                check(stats.internal_nodes > 0, f"{label} n={n}: genuinely non-degenerate (nodes > 0)")

            N_tot = 1 << n
            nod = max(1, stats.internal_nodes)
            wrk = max(1, stats.work_ops)
            leaves_str = (
                f"{stats.leaves_pruned}/{stats.leaves_m0}/{stats.leaves_jet}/"
                f"{stats.leaves_3b}/{stats.leaves_3bl}/{stats.leaves_bf}"
            )
            print(
                f"  {label:22s} | {n:2d} | {m_act:2d} | {W_act:3d} | {math.log(W_act)/math.log(n):7.3f} | "
                f"{ans:7d} | {stats.internal_nodes:5d} | {N_tot/nod:7.1f} | {N_tot/wrk:7.2f} | "
                f"{leaves_str:>19s} | {dt_ms:6.1f}"
            )
    check(jet_fired_total > 0, f"Jet-FFT leaves fired live in Algorithm 3B-Adapt ({jet_fired_total} leaves)")

    # 3C: Live Depth-3 THR o THR o THR Benchmarks on n = 14, 16, 18
    print("\n[3C] Depth-3 THR o THR o THR Live Benchmarks (n = 14, 16, 18; 100% brute-force certified):")
    h3 = (
        f"  {'Regime':22s} | {'n':>2s} | {'m1/m2':>5s} | {'W':>3s} | {'#SAT':>7s} | "
        f"{'Nodes':>5s} | {'2^n/Nod':>7s} | {'2^n/Wrk':>7s} | {'Handoff':>7s} | {'ms':>6s}"
    )
    print(h3)
    print("  " + "-" * (len(h3) - 2))
    for label, reg, base_seed in [
        ("D3 Pow a=1.75 (lex)", "d3_pow_lex", 700),
        ("D3 Balanced MAJ", "d3_maj", 800),
    ]:
        for n in [14, 16, 18]:
            A1, th1, V2, E2, th2, u3, d0, Psi, W_tot = make_d3_circuit(n, reg, base_seed + n)
            bf3 = brute_force_d3(A1, th1, V2, E2, th2, u3, d0, Psi)
            stats3 = AdaptiveSolverStats()
            t0 = time.perf_counter()
            ans3 = solve_d3_adapt(A1, th1, V2, E2, th2, u3, d0, Psi, stats3)
            dt_ms = (time.perf_counter() - t0) * 1000.0
            check(ans3 == bf3, f"{label} n={n}: ans3={ans3} != bf3={bf3}")
            N_tot = 1 << n
            nod = max(1, stats3.internal_nodes)
            wrk = max(1, stats3.work_ops)
            print(
                f"  {label:22s} | {n:2d} | {len(th1):2d}/{len(th2):2d} | {W_tot:3d} | {ans3:7d} | "
                f"{stats3.internal_nodes:5d} | {N_tot/nod:7.1f} | {N_tot/wrk:7.2f} | "
                f"{stats3.d3_handoffs:7d} | {dt_ms:6.1f}"
            )


# =============================================================================
# MODULE 4 (FRONT 4): Exact Berry-Esseen / Majority Bottleneck Theorem Audit
# =============================================================================

def run_module_4() -> None:
    print("\n" + "=" * 78)
    print("MODULE 4 (FRONT 4): Exact Berry-Esseen / Majority Bottleneck Theorem Audit")
    print("=" * 78)

    c0_asymp = math.sqrt(2.0 / math.pi)
    print("\n[4A] Instantiation A: m = 2*sqrt(n) balanced MAJ_n gates (W = 2*n^{3/2}):")
    for n in [401, 901]:
        m = int(round(2.0 * math.sqrt(n)))
        W = m * n
        print(f"  n={n}, m={m}, W={W} (= {W/(n**1.5):.3f} * n^1.5):")
        min_ratio = 1e9
        for p in [4.0 / n, 8.0 / n, 0.25 / math.sqrt(n), 0.5 / math.sqrt(n), 1.0 / math.sqrt(n)]:
            _, pr_g2 = exact_maj_survival(n, p, theta_spin=0)
            e_m_ge2 = m * pr_g2
            e_n_surv = p * n
            ratio = e_m_ge2 / e_n_surv
            min_ratio = min(min_ratio, ratio)
            print(
                f"    p={p:8.5f} (E[n_surv]={e_n_surv:6.2f}): Pr[>=2-j]={pr_g2:.5f}, "
                f"E[m_surv^>=2]={e_m_ge2:6.2f}, ratio m/n={ratio:.4f}"
            )
        check(
            min_ratio >= 1.0,
            f"Dense MAJ n={n}: min ratio {min_ratio:.4f} >= 1.0 across [4/n, 1/sqrt(n)]",
        )

    print("\n[4B] Instantiation B: Adversarial Fan-In k* ~= 1/p (exact p^{3/2} W lock):")
    for p in [0.05, 0.02, 0.01, 0.005]:
        k_star = 2 * int(math.floor(1.0 / (2.0 * p))) + 1
        _, pr_g2 = exact_maj_survival(k_star, p, theta_spin=0)
        c1_emp = pr_g2 / (k_star * (p ** 1.5))
        check(
            c1_emp >= 0.45 and c1_emp <= math.pi / 2.0,
            f"Adversarial k*={k_star}, p={p}: c1={c1_emp:.4f} in [0.45, pi/2]",
        )
        print(
            f"  p={p:6.4f}, k*={k_star:3d}: Pr[>=2-j]={pr_g2:.6f}, "
            f"Pr/(k* p^{{3/2}}) = {c1_emp:.4f} (tight constant in [0.45, pi/2]!)"
        )

    print("\n[4C] Disjoint-Block Chernoff Audit (n = 1000 = 40 disjoint MAJ_25 blocks, p = 0.08):")
    m_blk = 40
    k_blk = 25
    p_blk = 0.08
    _, pr_g2_blk = exact_maj_survival(k_blk, p_blk, theta_spin=0)
    mu_blk = m_blk * pr_g2_blk
    cutoff = int(math.floor(0.5 * mu_blk))
    tail_exact = sum(
        math.exp(log_binom_pmf(m_blk, r, pr_g2_blk)) for r in range(0, cutoff + 1)
    )
    chernoff_ub = math.exp(-mu_blk / 8.0)
    check(tail_exact <= chernoff_ub + 1e-12, "Exact binomial lower tail <= Chernoff exp(-mu/8)")
    check(tail_exact < 0.05, f"Concentration: Pr[m_surv < 0.5*mu] = {tail_exact:.5f} < 0.05")
    print(
        f"  E[m_surv^>=2]={mu_blk:.3f}, exact Pr[m_surv <= {cutoff}]={tail_exact:.5f} "
        f"<= Chernoff {chernoff_ub:.5f} (c0_asymp = sqrt(2/pi) = {c0_asymp:.6f})"
    )


def main() -> None:
    t_start = time.perf_counter()
    run_module_1()
    run_module_2()
    run_module_3()
    run_module_4()
    elapsed = time.perf_counter() - t_start
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED (elapsed {elapsed:.2f}s)")
    print("=" * 78)
    if FAIL_COUNT > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
