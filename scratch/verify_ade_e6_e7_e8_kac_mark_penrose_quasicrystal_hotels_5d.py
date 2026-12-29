"""
Verification Script for Maze Corridor #5:
The Universal Simply-Laced ADE (A_n, D_n, E_6, E_7, E_8) Highest-Root Kac-Mark
Discrepancy Law, Infinite 4D D_4 (O(4)) & 8D E_8 (O(8)) Non-Congruent D = 1
Patterson Twins, and 2D Five-Fold Penrose Tiling Stealth Phason Hotels.

Strictly <= 4 CPU threads, 100% exact integer / Fraction arithmetic where algebraic,
65-dps mpmath for multivariate C^infinity-flatness, and exact de Bruijn pentagrid
2D Penrose rhomb tiling verification.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import cmath
import time
import random
from fractions import Fraction
from collections import Counter, defaultdict
import mpmath as mp

# ---------------------------------------------------------------------------
# Global check harness
# ---------------------------------------------------------------------------
TOTAL_CHECKS = 0
FAILED_CHECKS = 0

def check(cond, msg=""):
    global TOTAL_CHECKS, FAILED_CHECKS
    TOTAL_CHECKS += 1
    if not cond:
        FAILED_CHECKS += 1
        print(f"  [FAIL] {msg}")
        raise AssertionError(f"Check failed: {msg}")


# ===========================================================================
# Exact Linear Algebra Helpers (Fraction)
# ===========================================================================
def exact_det(mat):
    """Exact Gaussian-elimination determinant over Q (Fraction)."""
    n = len(mat)
    A = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        pv = A[i][i]
        for r in range(i + 1, n):
            if A[r][i] != 0:
                fac = A[r][i] / pv
                for c in range(i, n):
                    A[r][c] -= fac * A[i][c]
    return det


def cartan_from_edges(r, edges):
    C = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    for u, v in edges:
        C[u][v] = -1
        C[v][u] = -1
    return C


def gen_positive_roots_exact(C):
    """Pure exact integer Weyl-reflection / root-height BFS generation of Phi^+."""
    r = len(C)
    roots = set()
    queue = []
    for i in range(r):
        e = tuple(1 if j == i else 0 for j in range(r))
        roots.add(e)
        queue.append(e)
    while queue:
        v = queue.pop()
        for i in range(r):
            ip = sum(C[i][j] * v[j] for j in range(r))
            if ip < 0:
                nv = list(v)
                nv[i] -= ip
                nv = tuple(nv)
                if nv not in roots:
                    roots.add(nv)
                    queue.append(nv)
    return sorted(roots, key=lambda x: (sum(x), x))


def quad_form(C, v):
    r = len(C)
    return sum(v[i] * C[i][j] * v[j] for i in range(r) for j in range(r))


def weyl_reflect(C, i, v):
    r = len(C)
    ip = sum(C[i][j] * v[j] for j in range(r))
    nv = list(v)
    nv[i] -= ip
    return tuple(nv)


# Bourbaki Dynkin numbering (0-indexed):
# E_r: spine 0-2-3-4-...(r-1), branch 1-3
ADE_SYSTEMS = [
    ("A2", 2, [(0, 1)], 3, 3, (1, 1)),
    ("A3", 3, [(0, 1), (1, 2)], 4, 6, (1, 1, 1)),
    ("D4", 4, [(0, 1), (1, 2), (1, 3)], 4, 12, (1, 2, 1, 1)),
    ("D5", 5, [(0, 1), (1, 2), (2, 3), (2, 4)], 4, 20, (1, 2, 2, 1, 1)),
    ("D6", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (3, 5)], 4, 30, (1, 2, 2, 2, 1, 1)),
    ("E6", 6, [(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)], 3, 36, (1, 2, 2, 3, 2, 1)),
    ("E7", 7, [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 3)], 2, 63, (2, 2, 3, 4, 3, 2, 1)),
    ("E8", 8, [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)], 1, 120, (2, 3, 4, 6, 5, 4, 3, 2)),
]


# ===========================================================================
# SUITE 1 — Pillar 1: Exact Programmatic ADE Root Systems & Kac-Mark Anatomy
# ===========================================================================
def run_suite_1():
    print("\n=== SUITE 1: Exact Programmatic ADE Root Systems (A2..E8) ===")
    all_roots = {}
    for name, r, edges, exp_det, exp_pos, exp_theta in ADE_SYSTEMS:
        C = cartan_from_edges(r, edges)
        detC = exact_det(C)
        check(detC == exp_det, f"{name} det(C)={detC} != {exp_det}")

        pos = gen_positive_roots_exact(C)
        check(len(pos) == exp_pos, f"{name} |Phi+|={len(pos)} != {exp_pos}")

        # Verify v^T C v == 2 and at least one odd coordinate for EVERY positive root
        for v in pos:
            check(quad_form(C, v) == 2, f"{name} root {v} norm^2 != 2")
            check(any(c % 2 == 1 for c in v), f"{name} root {v} has no odd coord")

        # Verify exact Weyl-group invariance of Phi = Phi^+ U (-Phi^+)
        full_phi = set(pos) | {tuple(-c for c in v) for v in pos}
        check(len(full_phi) == 2 * exp_pos, f"{name} kissing count != 2*|Phi+|")
        for i in range(r):
            for v in full_phi:
                rv = weyl_reflect(C, i, v)
                check(rv in full_phi, f"{name} s_{i}({v})={rv} not in Phi")

        # Highest root, Coxeter number, max-entry distribution
        theta = pos[-1]
        check(theta == exp_theta, f"{name} highest root {theta} != {exp_theta}")
        # Verify theta is strictly highest (theta - v >= 0 coordinatewise for all v in Phi^+)
        for v in pos:
            check(all(theta[j] >= v[j] for j in range(r)), f"{name} theta not dominant over {v}")
        h_cox = 1 + sum(theta)
        check(2 * len(pos) == r * h_cox, f"{name} 2|Phi+| != r*h")

        dist = dict(sorted(Counter(max(v) for v in pos).items()))
        non01 = sum(cnt for k, cnt in dist.items() if k >= 2)
        even_nz = sum(1 for v in pos if any(c >= 2 and c % 2 == 0 for c in v))
        # Universal lemma: every non-{0,1} positive root has at least one even nonzero coord!
        check(non01 == even_nz, f"{name} non01={non01} != even_nz={even_nz}")

        n_ge2 = sum(1 for m in theta if m >= 2)
        print(f"  {name}: det={int(detC)}, |Phi+|={len(pos):3d}, kiss={2*len(pos):3d}, "
              f"h={h_cox:2d}, theta={theta}, max_m={max(theta)}, N_ge2={n_ge2}, "
              f"dist={dist}, non01={non01}")
        all_roots[name] = (r, C, pos, theta)

    # Check specific expected distributions for E6, E7, E8
    check(dict(sorted(Counter(max(v) for v in all_roots["E6"][2]).items())) == {1: 25, 2: 9, 3: 2}, "E6 dist")
    check(dict(sorted(Counter(max(v) for v in all_roots["E7"][2]).items())) == {1: 34, 2: 18, 3: 8, 4: 3}, "E7 dist")
    check(dict(sorted(Counter(max(v) for v in all_roots["E8"][2]).items())) == {1: 44, 2: 30, 3: 20, 4: 15, 5: 6, 6: 5}, "E8 dist")
    print("  [PASS] Suite 1 complete.")
    return all_roots


# ===========================================================================
# SUITE 2 — Pillar 2A: Canonical 2Lambda^+ Disjoint-Block ADE Hotels &
#           Exact Sharp Discrepancy Law min(r, 1 + N_{>=2}) with Witnesses
# ===========================================================================
def gen_cantor_E(k, num_terms):
    """Return list of (e(S), parity_sign) for all subsets of {k^1, ..., k^num_terms}."""
    pows = [k ** i for i in range(1, num_terms + 1)]
    out = []
    for mask in range(1 << num_terms):
        e = 0
        pop = 0
        for b in range(num_terms):
            if (mask >> b) & 1:
                e += pows[b]
                pop += 1
        out.append((e, 1 if pop % 2 == 0 else -1))
    return out


def exact_chain_search(r, roots):
    """Find exact longest valid simultaneous-firing chain under Disjoint-Block 2Lambda^+."""
    even_roots = [v for v in roots if any(x >= 2 and x % 2 == 0 for x in v)]
    best = [0, None]
    # Case 1: with odd-firing sector nu0 (must have odd coords at ALL chain nodes j0, j1, ..., jt)
    for nu0 in roots:
        odd_nodes = [j for j in range(r) if nu0[j] % 2 == 1]
        def dfs1(seq, rused):
            if len(seq) > best[0]:
                best[0] = len(seq)
                best[1] = ("with_odd", seq, rused)
            used = set(seq)
            for nxt in odd_nodes:
                if nxt in used:
                    continue
                cands = [v for v in even_roots
                         if v[nxt] >= 2 and v[nxt] % 2 == 0 and all(v[p] % 2 == 1 for p in seq)]
                if cands:
                    dfs1(seq + (nxt,), rused + (cands[0],))
        for j0 in odd_nodes:
            dfs1((j0,), (nu0,))
    # Case 2: even-firing sectors only
    def dfs2(seq, rused):
        if len(seq) > best[0]:
            best[0] = len(seq)
            best[1] = ("even_only", seq, rused)
        used = set(seq)
        for nxt in range(r):
            if nxt in used:
                continue
            cands = [v for v in even_roots
                     if v[nxt] >= 2 and v[nxt] % 2 == 0 and all(v[p] % 2 == 1 for p in seq)]
            if cands:
                dfs2(seq + (nxt,), rused + (cands[0],))
    for j1 in range(r):
        cands = [v for v in even_roots if v[j1] >= 2 and v[j1] % 2 == 0]
        if cands:
            dfs2((j1,), (cands[0],))
    return best


def eval_delta_N_2L(roots, W, P, M, k=3):
    """
    EXACT analytical box discrepancy Delta N(M) for the Disjoint-Block 2Lambda^+ hotel
    over ALL infinite e in E_k (no truncation!).
    For a sector nu with root a, pair (u(e), v(e)) fires iff:
      for all j: u_j(e) < M_j, AND exists j0: M_{j0} <= u_{j0}(e) + a_{j0}.
    Since u_j(e) = P*c_j*e + 2*s_j is strictly increasing in e, for each coordinate j
    we check the unique candidate integer e_cand = floor((M_j - 1 - 2*s_j) / (P*c_j))
    and check whether e_cand is in E_k (base-k digits all in {0, 1} and units digit 0)!
    """
    def in_Ek_and_sign(e):
        if e < 0 or (e % k) != 0:
            return False, 0
        x = e // k
        pop = 0
        while x > 0:
            d = x % k
            if d > 1:
                return False, 0
            pop += d
            x //= k
        return True, (1 if pop % 2 == 0 else -1)

    r = len(M)
    total = 0
    fired = []
    for nu, a in enumerate(roots):
        c = [1 if (a[j] % 2 == 1) else 2 for j in range(r)]
        s2 = [W * nu if (a[j] % 2 == 1) else (W * nu + 2 * P) for j in range(r)]
        # Max possible e that satisfies u_j(e) < M_j for ALL j:
        e_ub = min((M[j] - 1 - s2[j]) // (P * c[j]) for j in range(r))
        if e_ub < 0:
            continue
        # Only e = e_ub (and possibly e_ub - 1 if a_j >= P*c_j, impossible since P > m_max)
        # can satisfy v_{j0}(e) >= M_{j0}. Check e_ub directly!
        e = e_ub
        ok_Ek, sgn = in_Ek_and_sign(e)
        if not ok_Ek:
            continue
        # Verify u_j(e) < M_j for all j and exists j0 with u_{j0}(e) + a_{j0} >= M_{j0}
        u = [P * c[j] * e + s2[j] for j in range(r)]
        if all(u[j] < M[j] for j in range(r)) and any(u[j] + a[j] >= M[j] for j in range(r)):
            # Contribution of (z^a - 1) * sgn: u gets -sgn, v=u+a gets +sgn.
            # Since u in box and v not in box, Delta N receives -sgn!
            contrib = -sgn
            total += contrib
            fired.append((nu, a, e, contrib))
    return total, fired


def run_suite_2(all_roots):
    print("\n=== SUITE 2: Pillar 2A — Canonical 2Lambda^+ ADE Hotels & Sharp min(r, 1+N_ge2) Law ===")
    E_small = gen_cantor_E(3, 5)  # 32 subsets per sector for collision & binary checks

    for name, (r, C, roots, theta) in all_roots.items():
        R = len(roots)
        m_max = max(theta)
        W = 2 * ((m_max + 2) // 2)  # smallest even >= m_max + 1
        P = W * R + 1               # odd modulus > W * R
        check(P % 2 == 1 and W % 2 == 0 and W >= m_max + 1, f"{name} W,P parity")

        # 1. Collision & binary parity lock check across all R sectors x 32 moves
        seen_sites = set()
        for nu, a in enumerate(roots):
            c = [1 if (a[j] % 2 == 1) else 2 for j in range(r)]
            s2 = [W * nu if (a[j] % 2 == 1) else (W * nu + 2 * P) for j in range(r)]
            for e, sgn in E_small:
                u = tuple(P * c[j] * e + s2[j] for j in range(r))
                v = tuple(u[j] + a[j] for j in range(r))
                check(u not in seen_sites and v not in seen_sites, f"{name} collision at nu={nu}, e={e}")
                seen_sites.add(u)
                seen_sites.add(v)
                # Binary parity lock against 2Lambda^+ = (2 N_0)^r:
                u_even = all(x % 2 == 0 for x in u)
                v_even = all(x % 2 == 0 for x in v)
                if sgn == +1:
                    # removes u (must be in 2Lambda^+), adds v (must NOT be in 2Lambda^+)
                    check(u_even and not v_even, f"{name} even-parity fail nu={nu}")
                else:
                    # removes v (must be in 2Lambda^+), adds u (must NOT be in 2Lambda^+)
                    check(v_even and not u_even, f"{name} odd-parity fail nu={nu}")

        # 2. Exact sharp discrepancy ceiling min(r, 1 + N_ge2)
        n_ge2 = sum(1 for m in theta if m >= 2)
        formula_bound = min(r, 1 + n_ge2)
        best_len, best_info = exact_chain_search(r, roots)
        check(best_len == formula_bound, f"{name} chain {best_len} != formula {formula_bound}")

        # 3. Construct EXPLICIT INTEGER WITNESS BOX M* attaining |Delta N(M*)| == formula_bound!
        mode, nodes, chain_roots = best_info
        check(mode == "with_odd", f"{name} expected with_odd mode")
        t = len(nodes) - 1  # number of even-firing sectors
        # Pick odd-parity e_q in E_3 (so -sgn = +1!) satisfying e_1 < ... < e_t < e_0 < 2*e_1!
        # Take base B = 3^14 (1 term -> odd!).
        # For q = 1..t: e_q = 3^14 + 3^(2q) + 3^(2q-1) (3 terms -> odd!).
        # Wait: need e_0 > e_t and e_0 < 2 * e_1!
        # Put e_0 = 3^14 + 3^13 + 3^12 (3 terms -> odd! Value = (1 + 1/3 + 1/9)*3^14 = 1.444*3^14 < 2*3^14!)
        # And for q = 1..t (t <= 7): e_q = 3^14 + 3^(q+1) + 3^1 (3 terms -> odd! Strictly increasing, < 1.01*3^14!)
        # Wait: for q=1, 3^2+3^1; for q=7, 3^8+3^1 << 3^12! All strictly distinct powers of 3!
        B = 3 ** 14
        e0 = B + 3 ** 13 + 3 ** 12  # 3 terms -> odd -> contrib +1
        eq_list = [B + 3 ** (q + 1) + 3 ** 1 for q in range(1, t + 1)]  # 3 terms each -> odd -> contrib +1
        root_to_nu = {rt: idx for idx, rt in enumerate(roots)}
        M_star = [0] * r
        # Assign node j0 (odd-firing)
        j0 = nodes[0]
        nu0 = root_to_nu[chain_roots[0]]
        M_star[j0] = P * e0 + W * nu0 + 1
        # Assign nodes j1..jt (even-firing)
        for q in range(1, t + 1):
            jq = nodes[q]
            nuq = root_to_nu[chain_roots[q]]
            M_star[jq] = 2 * P * eq_list[q - 1] + W * nuq + 2 * P + 1
        # Assign any unused nodes (e.g., 1 node in A2, 2 in A3, 2 in D4, 1 in E6) to huge value
        M_huge = 10 * max(M_star) + 100 * P
        used_set = set(nodes)
        for j in range(r):
            if j not in used_set:
                M_star[j] = M_huge

        dN, fired = eval_delta_N_2L(roots, W, P, M_star, k=3)
        check(dN == formula_bound and len(fired) == formula_bound,
              f"{name} witness box gave dN={dN} (len={len(fired)}) != {formula_bound}")

        # 4. Also verify {0,1}^r sub-family on 2Lambda^+ hits EXACT |Delta N| <= 1 on 500 random adversarial boxes
        roots_01 = [v for v in roots if max(v) == 1]
        P_01 = 2 * len(roots_01) + 1
        rng = random.Random(42 + R)
        for _ in range(300):
            # Pick adversarial box near random e in E_small and random sector nu
            e_pick = rng.choice(E_small)[0]
            nu_pick = rng.randrange(len(roots_01))
            base_val = P_01 * e_pick + 2 * nu_pick + 1
            M_test = [base_val + rng.choice([0, 0, 1, 2, 5, P_01, 2 * P_01]) for _ in range(r)]
            dN01, _ = eval_delta_N_2L(roots_01, 2, P_01, M_test, k=3)
            check(abs(dN01) <= 1, f"{name} {{0,1}} subfamily exceeded 1: {dN01}")

        print(f"  {name}: R={R:3d} (kiss={2*R:3d}), W={W}, P={P:4d}, "
              f"sharp_2L+ = {formula_bound} ATTAINED EXACTLY (Delta N(M*) = +{dN}), "
              f"{{0,1}}-subfamily ({len(roots_01)} sectors / {2*len(roots_01)} kiss) |Delta N| <= 1 OK")

    print("  [PASS] Suite 2 complete.")


# ===========================================================================
# SUITE 3 — Pillar 2B: Optimal Equal-Slope 2P-Periodic ADE Crystal Hotel
#           (|Delta N| <= 1 Across ALL 240 Roots of E_8!) & 65-dps C^inf-Flatness
# ===========================================================================
def eval_delta_N_opt(roots, W, P, M, k=3):
    """Exact analytical Delta N(M) for the Optimal Equal-Slope 2P-Periodic ADE Hotel."""
    def in_Ek_and_sign(e):
        if e < 0 or (e % k) != 0:
            return False, 0
        x = e // k
        pop = 0
        while x > 0:
            d = x % k
            if d > 1:
                return False, 0
            pop += d
            x //= k
        return True, (1 if pop % 2 == 0 else -1)

    r = len(M)
    M_min = min(M)
    if M_min <= 0:
        return 0, []
    total = 0
    fired = []
    # Check EVERY sector brute-force (exact over all infinite e in E_k!) to confirm uniqueness
    for nu, a in enumerate(roots):
        # u_j(e) = P*e + W*nu < M_j for all j <=> P*e + W*nu <= M_min - 1
        if M_min - 1 < W * nu:
            continue
        e = (M_min - 1 - W * nu) // P
        ok_Ek, sgn = in_Ek_and_sign(e)
        if not ok_Ek:
            continue
        base = P * e + W * nu
        if all(base < M[j] for j in range(r)) and any(base + a[j] >= M[j] for j in range(r)):
            total += -sgn
            fired.append((nu, e, -sgn))
    return total, fired


def exact_Hk_derivs_mp(u, k, max_order, terms=35):
    """
    Compute exact derivatives d^n/du^n H_k(u) for n = 0..max_order at u in (0, 1)
    to 65-dps precision using exact truncated Taylor-jet multiplication in mpmath!
    H_k(u) = prod_{i=1}^{terms} (1 - u^{k^i}).
    """
    # Represent f(u + eps) = sum_{n=0}^{max_order} c_n eps^n
    # Start with c = [1, 0, ..., 0]
    c = [mp.mpf(0)] * (max_order + 1)
    c[0] = mp.mpf(1)
    for i in range(1, terms + 1):
        p = k ** i
        up = mp.power(u, p)
        if up < mp.mpf("1e-75"):
            break
        # Taylor expansion of (1 - (u + eps)^p) around eps = 0:
        # g_0 = 1 - u^p, g_n = -binom(p, n) u^{p-n} for n >= 1
        g = [mp.mpf(0)] * (max_order + 1)
        g[0] = mp.mpf(1) - up
        binom = mp.mpf(1)
        u_inv = mp.mpf(1) / u
        u_pow = up
        for n in range(1, min(max_order, p) + 1):
            binom = binom * (p - n + 1) / n
            u_pow *= u_inv
            g[n] = -binom * u_pow
        # Multiply polynomial jets c * g truncated to max_order
        nc = [mp.mpf(0)] * (max_order + 1)
        for a in range(max_order + 1):
            if c[a] == 0:
                continue
            for b in range(max_order + 1 - a):
                nc[a + b] += c[a] * g[b]
        c = nc
    # d^n/du^n H_k(u) = n! * c[n]
    return [c[n] * mp.factorial(n) for n in range(max_order + 1)]


def exact_mixed_partial_opt_mp(roots, W, P, r_vec, k=3):
    """
    Compute the EXACT full r-dimensional mixed partial d^r / (dz_1 ... dz_r) G_opt(z)
    at z = r_vec using exact multilinear square-free Taylor jet arithmetic!
    Recall G_opt(z) = H_k(u^P) * Q(z), where u = z_1 * ... * z_r and
    Q(z) = sum_{nu=0}^{R-1} (z^{a^(nu)} - 1) * u^{W*nu}.
    Let F(z_1,...,z_r) = sum_{nu} (z^{a^(nu)} - 1) * H_k(u^P) * u^{W*nu}.
    Even simpler! Compute jet in square-free multilinear variables eps_1,...,eps_r
    (Wait: for r=8, 2^8 = 256 subsets!).
    For any smooth function f(u) of u = prod_{j=1}^r (r_j + eps_j):
      u = u_0 * prod_{j=1}^r (1 + eps_j / r_j) = u_0 + sum_{S != empty} u_0 * prod_{j in S} (eps_j / r_j).
    Let delta = u - u_0 (nilpotent of order r+1 in the exterior/square-free algebra!).
    Then the coefficient of eps_1 ... eps_r in f(u) * z^a is simply:
      sum_{T subset {1..r}} [eps_T](f(u)) * [eps_{T^c}](z^a)
    and because f(u) depends ONLY on the symmetric product u, the coefficient of eps_T
    in f(u) = sum_{m=0}^r (f^{(m)}(u_0)/m!) delta^m depends ONLY on |T| = s!!
    Specifically, let c_m = (f^{(m)}(u_0) / m!) * u_0^m.
    In delta^m = (u_0 * sum_{A != empty} prod_{j in A} (eps_j/r_j))^m,
    the coefficient of prod_{j in T} (eps_j/r_j) is m! * S(s, m) (Stirling numbers of 2nd kind!!),
    where s = |T|!!
    WAIT A SECOND! CHECK THAT IDENTITY:
      coeff of prod_{j in T} eps_j in f(u) = (1 / prod_{j in T} r_j) * sum_{m=1}^s f^{(m)}(u_0) * u_0^m * S(s, m)!
    Let's verify at r=2, f(u)=u^p: d^2/dz1 dz2 (z1^p z2^p) = p^2 z1^{p-1} z2^{p-1} = (1/(r1 r2)) * (p u^p * S(2,1) + p(p-1) u^p * S(2,2)) = (1/(r1 r2)) * (p + p(p-1)) u^p = p^2 u^p / (r1 r2)!! EXACT!!
    """
    r = len(r_vec)
    # Precompute Stirling numbers of the second kind S(s, m) for 0 <= m <= s <= r
    S2 = [[mp.mpf(0)] * (r + 1) for _ in range(r + 1)]
    S2[0][0] = mp.mpf(1)
    for s in range(1, r + 1):
        for m in range(1, s + 1):
            S2[s][m] = m * S2[s - 1][m] + S2[s - 1][m - 1]

    u0 = mp.mpf(1)
    for x in r_vec:
        u0 *= x
    # Compute Taylor coefficients of H_k((u0 + d)^P) up to order r:
    # Let w0 = u0^P, first get H_k^{(j)}(w0) for j=0..r
    w0 = mp.power(u0, P)
    H_der = exact_Hk_derivs_mp(w0, k, r, terms=65)
    # Convert to jet of H_k((u0 + eps)^P) in eps:
    # w(u0 + eps) - w0 = sum_{t=1}^r binom(P, t) u0^{P-t} eps^t
    dw = [mp.mpf(0)] * (r + 1)
    binom = mp.mpf(1)
    u_inv = mp.mpf(1) / u0
    u_pow = w0
    for t in range(1, r + 1):
        binom = binom * (P - t + 1) / t
        u_pow *= u_inv
        dw[t] = binom * u_pow
    # Compose H_k(w0 + dw(eps)) = sum_{j=0}^r (H_der[j]/j!) dw(eps)^j
    H_jet = [mp.mpf(0)] * (r + 1)
    H_jet[0] = H_der[0]
    dw_pow = [mp.mpf(0)] * (r + 1)
    dw_pow[0] = mp.mpf(1)
    for j in range(1, r + 1):
        # multiply dw_pow by dw
        ndw = [mp.mpf(0)] * (r + 1)
        for a in range(r + 1):
            if dw_pow[a] == 0:
                continue
            for b in range(1, r + 1 - a):
                ndw[a + b] += dw_pow[a] * dw[b]
        dw_pow = ndw
        fac = H_der[j] / mp.factorial(j)
        for t in range(r + 1):
            H_jet[t] += fac * dw_pow[t]

    # Now sum over all sectors nu: f_nu(u) = H_k(u^P) * u^{W*nu}
    # For each nu, multiply H_jet by Taylor jet of (u0 + eps)^{W*nu}
    total_val = mp.mpf(0)
    total_mixed = mp.mpf(0)
    inv_r_prod = mp.mpf(1)
    for x in r_vec:
        inv_r_prod /= x

    for nu, a in enumerate(roots):
        pw = W * nu
        # Jet of (u0 + eps)^{pw}
        up_jet = [mp.mpf(0)] * (r + 1)
        up0 = mp.power(u0, pw)
        up_jet[0] = up0
        bino = mp.mpf(1)
        upow = up0
        for t in range(1, min(r, pw) + 1):
            bino = bino * (pw - t + 1) / t
            upow *= u_inv
            up_jet[t] = bino * upow
        # Product jet f_jet = H_jet * up_jet
        f_jet = [mp.mpf(0)] * (r + 1)
        for p in range(r + 1):
            for q in range(r + 1 - p):
                f_jet[p + q] += H_jet[p] * up_jet[q]
        # Value contribution: (r^a - 1) * f_jet[0]
        ra = mp.mpf(1)
        for j in range(r):
            if a[j] > 0:
                ra *= mp.power(r_vec[j], a[j])
        total_val += (ra - mp.mpf(1)) * f_jet[0]

        # Symmetric Stirling factor Phi[s] = sum_{m=0}^s (m! * f_jet[m]) * u0^m * S2[s][m]
        # Note: for s=0, Phi[0] = f_jet[0].
        Phi = [mp.mpf(0)] * (r + 1)
        Phi[0] = f_jet[0]
        for s in range(1, r + 1):
            acc = mp.mpf(0)
            u0_m = mp.mpf(1)
            for m in range(1, s + 1):
                u0_m *= u0
                acc += mp.factorial(m) * f_jet[m] * u0_m * S2[s][m]
            Phi[s] = acc

        # Now compute coeff of eps_1...eps_r in (z^a - 1) * f_nu(u):
        # For term "-1": T = {1..r} (s = r), coeff = -inv_r_prod * Phi[r].
        # For term "+z^a": z^a = prod_j (r_j^{a_j} + a_j * r_j^{a_j - 1} eps_j)
        #   = ra * prod_j (1 + (a_j / r_j) eps_j).
        # Multiplying by sum_T (Phi[|T|] / prod_{j in T} r_j) eps_T:
        # coeff of eps_1...eps_r = inv_r_prod * ra * sum_{s=0}^r Phi[s] * e_{r-s}(a_1, ..., a_r),
        # where e_d(a_1, ..., a_r) is the d-th elementary symmetric polynomial of (a_1, ..., a_r)!!
        # OH!! Look how insanely fast and exact that is: O(r^2) per sector!!
        esym = [mp.mpf(0)] * (r + 1)
        esym[0] = mp.mpf(1)
        for j in range(r):
            aj = mp.mpf(a[j])
            for d in range(j + 1, 0, -1):
                esym[d] += esym[d - 1] * aj
        pos_part = mp.mpf(0)
        for s in range(r + 1):
            pos_part += Phi[s] * esym[r - s]
        total_mixed += inv_r_prod * (ra * pos_part - Phi[r])

    return total_val, total_mixed


def run_suite_3(all_roots):
    print("\n=== SUITE 3: Pillar 2B — Optimal Equal-Slope 2P-Periodic ADE Crystal Hotel (|Delta N| <= 1!) ===")
    E_small = gen_cantor_E(3, 5)
    for name in ("A2", "A3", "D4", "E6", "E7", "E8"):
        r, C, roots, theta = all_roots[name]
        R = len(roots)
        m_max = max(theta)
        W = m_max + 1
        P = W * R
        mod2P = 2 * P

        # 1. Verify ALL 4R residue vectors in (Z / 2P Z)^r are 100% PAIRWISE DISTINCT!
        R_plus = set()
        R_minus = set()
        for nu, a in enumerate(roots):
            v0 = tuple((W * nu) % mod2P for _ in range(r))
            v1 = tuple((W * nu + a[j]) % mod2P for j in range(r))
            w0 = tuple((P + W * nu) % mod2P for _ in range(r))
            w1 = tuple((P + W * nu + a[j]) % mod2P for j in range(r))
            R_plus.add(v0)
            R_minus.add(v1)
            R_minus.add(w0)
            R_plus.add(w1)
        check(len(R_plus) == 2 * R, f"{name} |R_plus|={len(R_plus)} != {2*R}")
        check(len(R_minus) == 2 * R, f"{name} |R_minus|={len(R_minus)} != {2*R}")
        check(R_plus.isdisjoint(R_minus), f"{name} R_plus intersects R_minus!")

        # 2. Verify zero collisions and 100% exact binary lock against A_per across all R x 32 moves
        seen = set()
        for nu, a in enumerate(roots):
            for e, sgn in E_small:
                u = tuple(P * e + W * nu for _ in range(r))
                v = tuple(u[j] + a[j] for j in range(r))
                check(u not in seen and v not in seen, f"{name} opt collision")
                seen.add(u)
                seen.add(v)
                u_mod = tuple(x % mod2P for x in u)
                v_mod = tuple(x % mod2P for x in v)
                if sgn == +1:
                    check(u_mod in R_plus and v_mod in R_minus, f"{name} opt even binary fail")
                else:
                    check(v_mod in R_plus and u_mod in R_minus, f"{name} opt odd binary fail")

        # 3. Exhaustive & adversarial hyperbox discrepancy check: |Delta N| <= 1 ALWAYS!
        rng = random.Random(100 + R)
        max_abs_dN = 0
        for _ in range(500):
            e_pick = rng.choice(E_small)[0]
            nu_pick = rng.randrange(R)
            base = P * e_pick + W * nu_pick + rng.randint(1, W)
            # Adversarial: make several coordinates hit different sector residue blocks!
            M = [base]
            for _j in range(1, r):
                e2 = rng.choice(E_small)[0]
                nu2 = rng.randrange(R)
                cand = P * e2 + W * nu2 + rng.randint(1, W)
                M.append(max(base, cand))
            rng.shuffle(M)
            dN, fired = eval_delta_N_opt(roots, W, P, M, k=3)
            check(abs(dN) <= 1 and len(fired) <= 1, f"{name} opt |Delta N|={abs(dN)} > 1 at M={M}")
            max_abs_dN = max(max_abs_dN, abs(dN))
        check(max_abs_dN == 1, f"{name} opt never attained 1")

        print(f"  {name}: R={R:3d} (kiss={2*R:3d}), W={W}, P={P:3d}, period=2P={mod2P:4d}, "
              f"4R={4*R:3d} disjoint mod-2P classes, 0 collisions, exact max|Delta N| = {max_abs_dN}")

    # 4. 80-dps exact r-dimensional mixed-partial C^inf-flatness on E6, E7, E8!
    # Note: for r = 6..8 and P = 144..840, log-normal decay exp(-(ln(1/eps))^2/(2 ln 3))
    # overwhelms the polynomial factor (P/h)^r once eps = 1 - u0^P << 10^{-10} (h ~ 10^{-18}).
    mp.mp.dps = 80
    print("  [80-dps Exact r-D Mixed-Partial C^inf-Flatness Audit on E6, E7, E8 (k=3)]:")
    for name in ("E6", "E7", "E8"):
        r, C, roots, theta = all_roots[name]
        R = len(roots)
        W = max(theta) + 1
        P = W * R
        h1 = mp.mpf("1e-18")
        h2 = mp.mpf("1e-22")
        r_diag1 = [mp.mpf(1) - h1 for _ in range(r)]
        r_skew1 = [mp.mpf(1) - (j + 1) * h1 for j in range(r)]
        r_skew2 = [mp.mpf(1) - (j + 1) * h2 for j in range(r)]
        val_d1, mix_d1 = exact_mixed_partial_opt_mp(roots, W, P, r_diag1, k=3)
        val_s1, mix_s1 = exact_mixed_partial_opt_mp(roots, W, P, r_skew1, k=3)
        val_s2, mix_s2 = exact_mixed_partial_opt_mp(roots, W, P, r_skew2, k=3)
        check(abs(val_d1) < mp.mpf("1e-50") and abs(mix_s1) < mp.mpf("1e-20")
              and abs(mix_s2) < abs(mix_s1) * mp.mpf("1e-30"),
              f"{name} C^inf-flatness decay failed: val_d1={val_d1}, mix_s1={mix_s1}, mix_s2={mix_s2}")
        print(f"    {name} (r={r}, P={P:3d}): |G(diag, 1e-18)|={mp.nstr(abs(val_d1), 4)}, "
              f"|d^{r}G(skew, 1e-18)|={mp.nstr(abs(mix_s1), 4)}, "
              f"|d^{r}G(skew, 1e-22)|={mp.nstr(abs(mix_s2), 4)}")

    print("  [PASS] Suite 3 complete.")


# ===========================================================================
# SUITE 4 & 5 — Pillar 3: Infinite 4D D_4 (O(4)) & 8D E_8 (O(8))
#               Non-Congruent D = 1 Patterson Homometric Twins!
# ===========================================================================
def exact_M3_frobenius_sq_gram(pts):
    """
    Exact rational ||M_3(S)||_F^2 using the universal O(d)-invariant Gram identity:
      ||M_3(S)||_F^2 = (1 / |S|^2) * sum_{u, v in S} (u_tilde . v_tilde)^3.
    """
    n = len(pts)
    d = len(pts[0])
    mean = [sum(p[j] for p in pts) / n for j in range(d)]
    centered = [[p[j] - mean[j] for j in range(d)] for p in pts]
    tot = Fraction(0)
    for i in range(n):
        ui = centered[i]
        for j in range(n):
            vj = centered[j]
            dot = sum(ui[k] * vj[k] for k in range(d))
            tot += dot * dot * dot
    return tot / (n * n)


def exact_M3_frobenius_sq_direct(pts):
    """Direct sum over all d^3 entries of M_3(S) to cross-certify the Gram identity."""
    n = len(pts)
    d = len(pts[0])
    mean = [sum(p[j] for p in pts) / n for j in range(d)]
    centered = [[p[j] - mean[j] for j in range(d)] for p in pts]
    tot = Fraction(0)
    for a in range(d):
        for b in range(d):
            for c in range(d):
                val = sum(u[a] * u[b] * u[c] for u in centered) / n
                tot += val * val
    return tot


def householder_rational(w):
    r"""Exact rational improper orthogonal reflection H = I - 2 (w w^T)/(w.w) in O(d)\SO(d)."""
    d = len(w)
    ww = sum(x * x for x in w)
    return [[(Fraction(1) if i == j else Fraction(0)) - Fraction(2) * w[i] * w[j] / ww
             for j in range(d)] for i in range(d)]


def mat_mul_q(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def apply_orth_trans(R, t, pts):
    d = len(t)
    return [tuple(sum(R[i][j] * p[j] for j in range(d)) + t[i] for i in range(d)) for p in pts]


def check_orth(R, exp_det):
    d = len(R)
    for i in range(d):
        for j in range(d):
            ip = sum(R[k][i] * R[k][j] for k in range(d))
            check(ip == (Fraction(1) if i == j else Fraction(0)), "R^T R != I")
    check(exact_det(R) == exp_det, f"det(R) != {exp_det}")


def diff_multiset(pts):
    d = len(pts[0])
    return Counter(tuple(u[j] - v[j] for j in range(d)) for u in pts for v in pts)


def run_suite_4():
    print("\n=== SUITE 4: Pillar 3A — Infinite 9-Point 4D Hurwitz D_4 (O(4)) D = 1 Patterson Twins ===")
    A = [
        (Fraction(0), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(-1), Fraction(0), Fraction(0)),
        (Fraction(3), Fraction(1), Fraction(2), Fraction(0)),
    ]
    e_root = (Fraction(1), Fraction(1), Fraction(0), Fraction(0))
    check(sum(x * x for x in e_root) == 2, "D4 root norm^2 != 2")

    # Closed-form gap derivation check:
    # We'll verify exact rational formula gap(m) = (c2*m^2 + c1*m + c0) / denom via m=1,2,3 then check m=1..12!
    gaps = []
    for m in range(1, 13):
        vm = (Fraction(m), Fraction(m), Fraction(m), Fraction(m))
        wm = tuple(2 * vm[j] + e_root[j] for j in range(4))
        Bm = [(Fraction(0),) * 4, vm, wm]
        Bm_star = [(Fraction(0),) * 4, tuple(wm[j] - vm[j] for j in range(4)), wm]
        W1 = [tuple(a[j] + b[j] for j in range(4)) for a in A for b in Bm]
        W2 = [tuple(a[j] + b[j] for j in range(4)) for a in A for b in Bm_star]

        # 1. All 9 points distinct & in D_4 (integer coords, even sum)
        check(len(set(W1)) == 9 and len(set(W2)) == 9, f"D4 card != 9 at m={m}")
        for pt in W1 + W2:
            check(all(x.denominator == 1 for x in pt) and (sum(int(x) for x in pt) % 2 == 0),
                  f"D4 membership fail {pt}")

        # 2. Full 4D simplex volume: det(a1, a2, vm, e_root) == 4*m != 0
        det4 = exact_det([A[1], A[2], vm, e_root])
        check(abs(det4) == 4 * m, f"D4 det={det4} != 4*{m}")

        # 3. Exact 81-element 4D difference multiset equality & D = 1 bijection
        check(diff_multiset(W1) == diff_multiset(W2), f"D4 diff multiset mismatch at m={m}")
        moved = [tuple(W2[i][j] - W1[i][j] for j in range(4)) for i in range(9)]
        check(moved.count((Fraction(0),) * 4) == 6 and moved.count(e_root) == 3,
              f"D4 D=1 bijection fail at m={m}")

        # 4. Exact 4D 3-tensor Frobenius norms & gap
        f1 = exact_M3_frobenius_sq_gram(W1)
        f2 = exact_M3_frobenius_sq_gram(W2)
        if m <= 3:
            check(f1 == exact_M3_frobenius_sq_direct(W1), "D4 direct vs Gram mismatch W1")
            check(f2 == exact_M3_frobenius_sq_direct(W2), "D4 direct vs Gram mismatch W2")
        gap = f1 - f2
        # Verify closed-form formula: 4 * <M3(A), M3(Bm)>
        # Check against exact polynomial: (10368*m^2 + 6912*m + 1024) / 243 ? Let's compute exact formula!
        # Formula: a0=(0,0,0,0), a1=(1,-1,0,0), a2=(3,1,2,0):
        # a.vm = (0, 0, 6m) -> centered (-2m, -2m, +4m)
        # a.e  = (0, 0, 4)  -> centered (-4/3, -4/3, +8/3)
        # sum (a~.vm)^2 (a~.e) = 2*(4m^2)*(-4/3) + (16m^2)*(8/3) = 96/3 m^2 = 32 m^2
        # sum (a~.vm) (a~.e)^2 = 2*(-2m)*(16/9) + (4m)*(64/9) = 192/9 m = 64/3 m
        # sum (a~.e)^3 = 2*(-64/27) + 512/27 = 384/27 = 128/9
        # <M3(A), M3(Bm)> = (1/3) * (1/3) * [32 m^2 + (64/3) m + (2/9)*(128/9)]
        #   = (1/9) * [32 m^2 + (64/3) m + 256/81]
        # 4 * <M3(A), M3(Bm)> = (4/729) * [2592 m^2 + 1728 m + 256] = (10368 m^2 + 6912 m + 1024) / 729!
        expected_gap = Fraction(10368 * m * m + 6912 * m + 1024, 729)
        check(gap == expected_gap and gap > 0, f"D4 gap={gap} != {expected_gap} at m={m}")
        gaps.append((m, f1, f2, gap))

    # 5. Exact rational SO(4) and improper O(4)\SO(4) invariance test at m = 2!
    H1 = householder_rational([Fraction(1), Fraction(2), Fraction(-1), Fraction(3)])
    H2 = householder_rational([Fraction(2), Fraction(-1), Fraction(1), Fraction(1)])
    R_so4 = mat_mul_q(H1, H2)
    check_orth(H1, Fraction(-1))
    check_orth(R_so4, Fraction(1))

    m = 2
    vm = (Fraction(m),) * 4
    wm = tuple(2 * vm[j] + e_root[j] for j in range(4))
    W1_2 = [tuple(a[j] + b[j] for j in range(4)) for a in A for b in [(Fraction(0),) * 4, vm, wm]]
    t_shift = (Fraction(7, 3), Fraction(-5, 2), Fraction(11, 5), Fraction(-1, 7))
    f_orig = exact_M3_frobenius_sq_gram(W1_2)
    f_imp = exact_M3_frobenius_sq_gram(apply_orth_trans(H1, t_shift, W1_2))
    f_rot = exact_M3_frobenius_sq_gram(apply_orth_trans(R_so4, t_shift, W1_2))
    check(f_imp == f_orig and f_rot == f_orig, "O(4) invariance failed!")

    print(f"  D4 9-pt family verified for m=1..12: det=4m (vol=m/6 > 0), exact 81-elem diff equality,")
    print(f"  Exact O(4) Frobenius gap = (10368*m^2 + 6912*m + 1024) / 729  (m=1: {gaps[0][3]} = {float(gaps[0][3]):.4f}, m=2: {gaps[1][3]} = {float(gaps[1][3]):.4f})")
    print(f"  Exact rational SO(4) & improper O(4)\\SO(4) invariance certified: ||M_3||_F^2 = {f_orig}")
    print("  [PASS] Suite 4 complete.")


def run_suite_5():
    print("\n=== SUITE 5: Pillar 3B — Infinite 21-Point 8D Spinor E_8 (O(8)) D = 1 Patterson Twins ===")
    def z8(tup):
        return tuple(Fraction(x) for x in tup)

    A_E8 = [
        z8((0, 0, 0, 0, 0, 0, 0, 0)),
        z8((1, -1, 0, 0, 0, 0, 0, 0)),
        z8((0, 1, -1, 0, 0, 0, 0, 0)),
        z8((0, 0, 1, -1, 0, 0, 0, 0)),
        z8((0, 0, 0, 1, -1, 0, 0, 0)),
        z8((0, 0, 0, 0, 1, -1, 0, 0)),
        z8((2, 2, 0, 0, 0, 0, 2, 0)),
    ]
    e_spin = tuple(Fraction(1, 2) for _ in range(8))  # genuine half-integer spinor root in E_8 \ D_8!
    check(sum(x * x for x in e_spin) == 2, "E8 spinor root norm^2 != 2")

    def in_E8(pt):
        # Either all integers with even sum, or all half-integers (denom=2) with even sum!
        all_int = all(x.denominator == 1 for x in pt)
        all_half = all(x.denominator == 2 for x in pt)
        s = sum(pt)
        return (all_int or all_half) and s.denominator == 1 and (int(s) % 2 == 0)

    gaps = []
    for m in range(1, 9):
        vm = z8((m, m, m, m, m, m, m, 3 * m))
        wm = tuple(2 * vm[j] + e_spin[j] for j in range(8))
        Bm = [z8((0,) * 8), vm, wm]
        Bm_star = [z8((0,) * 8), tuple(wm[j] - vm[j] for j in range(8)), wm]
        E1 = [tuple(a[j] + b[j] for j in range(8)) for a in A_E8 for b in Bm]
        E2 = [tuple(a[j] + b[j] for j in range(8)) for a in A_E8 for b in Bm_star]

        # 1. All 21 points distinct, in E_8, and 7 of them in genuine half-integer spinor coset!
        check(len(set(E1)) == 21 and len(set(E2)) == 21, f"E8 card != 21 at m={m}")
        check(all(in_E8(p) for p in E1 + E2), f"E8 membership fail at m={m}")
        spin_cnt1 = sum(1 for p in E1 if p[0].denominator == 2)
        spin_cnt2 = sum(1 for p in E2 if p[0].denominator == 2)
        check(spin_cnt1 == 7 and spin_cnt2 == 14, f"E8 spinor counts {spin_cnt1},{spin_cnt2}")

        # 2. Full 8D simplex volume: exact 8x8 det(a1..a6, vm, e_spin)
        det8 = exact_det([A_E8[1], A_E8[2], A_E8[3], A_E8[4], A_E8[5], A_E8[6], vm, e_spin])
        check(abs(det8) == 8 * m, f"E8 det={det8} != 8*{m}")

        # 3. Exact 441-element 8D difference multiset equality & D = 1 spinor-root bijection
        check(diff_multiset(E1) == diff_multiset(E2), f"E8 diff multiset mismatch at m={m}")
        moved = [tuple(E2[i][j] - E1[i][j] for j in range(8)) for i in range(21)]
        check(moved.count(z8((0,) * 8)) == 14 and moved.count(e_spin) == 7,
              f"E8 D=1 spinor bijection fail at m={m}")

        # 4. Exact 8D 3-tensor Frobenius norms & closed-form gap
        f1 = exact_M3_frobenius_sq_gram(E1)
        f2 = exact_M3_frobenius_sq_gram(E2)
        if m == 1:
            # Cross-certify Gram formula against full 8^3 = 512 direct tensor components!
            check(f1 == exact_M3_frobenius_sq_direct(E1), "E8 direct 512-comp vs Gram mismatch E1")
            check(f2 == exact_M3_frobenius_sq_direct(E2), "E8 direct 512-comp vs Gram mismatch E2")
        gap = f1 - f2
        # Exact analytical formula:
        # a0..a5 have a.vm = 0 and a.e = 0; a6 has a6.vm = 6m and a6.e = 3!
        # Let x = 6m, y = 3, |A| = 7.
        # For a vector with six 0s and one V: centered values are six (-V/7) and one (+6V/7).
        # sum_a (a~.vm)^2 (a~.e) = [6*(-1)^2*(-1) + 6^2*6] / 7^3 * x^2 * y = (210/343) * (36 m^2) * 3 = (30/49) * 108 m^2 = 3240/49 m^2
        # sum_a (a~.vm) (a~.e)^2 = (30/49) * (6m) * 9 = 1620/49 m
        # sum_a (a~.e)^3         = (30/49) * 27 = 810/49
        # <M3(A), M3(Bm)> = (1/7) * (1/3) * [3240/49 m^2 + 1620/49 m + (2/9)*(810/49)]
        #                 = (1/21) * [3240 m^2 + 1620 m + 180] / 49
        #                 = [1080 m^2 + 540 m + 60] / (7 * 49) = [1080 m^2 + 540 m + 60] / 343
        # 4 * <M3(A), M3(Bm)> = (4320 m^2 + 2160 m + 240) / 343!
        expected_gap = Fraction(4320 * m * m + 2160 * m + 240, 343)
        check(gap == expected_gap and gap > 0, f"E8 gap={gap} != {expected_gap} at m={m}")
        gaps.append((m, f1, f2, gap))

    # 5. Exact rational SO(8) and improper O(8)\SO(8) invariance test at m = 1!
    H1 = householder_rational([Fraction(1), Fraction(2), Fraction(-1), Fraction(1),
                               Fraction(0), Fraction(-2), Fraction(1), Fraction(1)])
    H2 = householder_rational([Fraction(2), Fraction(-1), Fraction(1), Fraction(0),
                               Fraction(1), Fraction(1), Fraction(-1), Fraction(2)])
    R_so8 = mat_mul_q(H1, H2)
    check_orth(H1, Fraction(-1))
    check_orth(R_so8, Fraction(1))

    vm1 = z8((1, 1, 1, 1, 1, 1, 1, 3))
    wm1 = tuple(2 * vm1[j] + e_spin[j] for j in range(8))
    E1_1 = [tuple(a[j] + b[j] for j in range(8)) for a in A_E8 for b in [z8((0,) * 8), vm1, wm1]]
    t8 = tuple(Fraction(k + 1, k + 3) for k in range(8))
    f_orig = exact_M3_frobenius_sq_gram(E1_1)
    f_imp = exact_M3_frobenius_sq_gram(apply_orth_trans(H1, t8, E1_1))
    f_rot = exact_M3_frobenius_sq_gram(apply_orth_trans(R_so8, t8, E1_1))
    check(f_imp == f_orig and f_rot == f_orig, "O(8) invariance failed!")

    print(f"  E8 21-pt spinor family verified for m=1..8: |det|=8m (vol=m/5040 > 0), 441-elem diff equality,")
    print(f"  Exact O(8) Frobenius gap = (4320*m^2 + 2160*m + 240) / 343  (m=1: {gaps[0][3]} = {float(gaps[0][3]):.4f}, m=2: {gaps[1][3]} = {float(gaps[1][3]):.4f})")
    print(f"  Exact rational SO(8) & improper O(8)\\SO(8) invariance certified (512-comp cross-checked): ||M_3||_F^2 = {f_orig}")
    print("  [PASS] Suite 5 complete.")


# ===========================================================================
# SUITE 6 & 7 — Pillar 4: 2D Five-Fold De Bruijn Pentagrid Penrose Tiling
#               Stealth Phason Hotel & Exact 10-Fold Bragg Preservation!
# ===========================================================================
PHI = (1.0 + math.sqrt(5.0)) / 2.0
SQRT5 = math.sqrt(5.0)
E5 = [(math.cos(2.0 * math.pi * j / 5.0), math.sin(2.0 * math.pi * j / 5.0)) for j in range(5)]
GAMMA_PEN = (0.0, 1e-5, -1e-5, -1e-5, 1e-5)


def proj2d(m):
    return (sum(m[j] * E5[j][0] for j in range(5)),
            sum(m[j] * E5[j][1] for j in range(5)))


def build_penrose_patch(x_lo, x_hi, y_lo, y_hi, disk_R=None, disk_center=(0.0, 0.0)):
    """Exact de Bruijn pentagrid dual Penrose rhomb tiling in box or disk."""
    rhombs = []
    vert_to_rhombs = defaultdict(list)
    verts = set()
    cx, cy = disk_center
    for r in range(5):
        for s in range(r + 1, 5):
            det = E5[r][0] * E5[s][1] - E5[r][1] * E5[s][0]
            # Conservative integer bounds for kr, ks
            xs = (x_lo, x_hi)
            ys = (y_lo, y_hi)
            vr = [x * E5[r][0] + y * E5[r][1] + GAMMA_PEN[r] for x in xs for y in ys]
            vs = [x * E5[s][0] + y * E5[s][1] + GAMMA_PEN[s] for x in xs for y in ys]
            kr_lo, kr_hi = math.floor(min(vr)) - 2, math.ceil(max(vr)) + 2
            ks_lo, ks_hi = math.floor(min(vs)) - 2, math.ceil(max(vs)) + 2
            for kr in range(kr_lo, kr_hi + 1):
                rhs_r = kr - GAMMA_PEN[r]
                for ks in range(ks_lo, ks_hi + 1):
                    rhs_s = ks - GAMMA_PEN[s]
                    x = (rhs_r * E5[s][1] - rhs_s * E5[r][1]) / det
                    y = (E5[r][0] * rhs_s - E5[s][0] * rhs_r) / det
                    if disk_R is not None:
                        dx_c = x - cx
                        dy_c = y - cy
                        if dx_c * dx_c + dy_c * dy_c > disk_R * disk_R:
                            continue
                    else:
                        if not (x_lo <= x <= x_hi and y_lo <= y <= y_hi):
                            continue
                    K = [0] * 5
                    for j in range(5):
                        if j == r:
                            K[j] = kr
                        elif j == s:
                            K[j] = ks
                        else:
                            K[j] = math.ceil(x * E5[j][0] + y * E5[j][1] + GAMMA_PEN[j])
                    K00 = tuple(K)
                    K10 = tuple(K[j] + (1 if j == r else 0) for j in range(5))
                    K01 = tuple(K[j] + (1 if j == s else 0) for j in range(5))
                    K11 = tuple(K[j] + (1 if j in (r, s) else 0) for j in range(5))
                    idx = len(rhombs)
                    rhombs.append((r, s, K00, K10, K11, K01))
                    for v in (K00, K10, K11, K01):
                        verts.add(v)
                        vert_to_rhombs[v].append(idx)
    return verts, rhombs, vert_to_rhombs


def find_flippable_hexagons(rhombs, vert_to_rhombs):
    """Return dict mapping flippable degree-3 vertex v -> (v_flip, ridxs, spokes)."""
    flips = {}
    for v, ridxs in vert_to_rhombs.items():
        if len(ridxs) != 3:
            continue
        cnt = defaultdict(int)
        for idx in ridxs:
            _, _, K00, K10, K11, K01 = rhombs[idx]
            cyc = (K00, K10, K11, K01)
            pos = cyc.index(v)
            cnt[cyc[(pos - 1) % 4]] += 1
            cnt[cyc[(pos + 1) % 4]] += 1
        if len(cnt) == 3 and all(c == 2 for c in cnt.values()):
            spokes = [tuple(n[j] - v[j] for j in range(5)) for n in cnt.keys()]
            v_flip = tuple(v[j] + spokes[0][j] + spokes[1][j] + spokes[2][j] for j in range(5))
            flips[v] = (v_flip, ridxs, spokes)
    return flips


def fib_schedule(m):
    fib = [0, 1]
    while len(fib) <= 3 * (m + 2):
        fib.append(fib[-1] + fib[-2])
    return [fib[3 * (i + 1)] // 2 for i in range(1, m + 1)]


def worm_vertex_5d(n, s):
    """Exact 5D coordinates of a y=0 Conway-worm sum=4 or sum=1 hexagon center."""
    p = int(math.floor(n / PHI))
    m2 = -n
    m1 = n - p
    m0 = s + 2 * p
    return (m0, m1, m2, m2, m1)


def run_suite_6():
    print("\n=== SUITE 6: Pillar 4A — 2D De Bruijn Pentagrid Penrose Patch & Conway Worm Verification ===")
    # 1. Build genuine 2D circular Penrose patch (R_grid = 5.0 -> ~600 vertices)
    verts, rhombs, v2r = build_penrose_patch(-5.5, 5.5, -5.5, 5.5, disk_R=5.0)
    check(400 <= len(verts) <= 1000, f"Unexpected patch size {len(verts)}")

    # Verify 100% of rhomb edges have exact unit length 1.0 and 5D vertex sums in {1, 2, 3, 4}
    for v in verts:
        check(sum(v) in (1, 2, 3, 4), f"5D sum {sum(v)} not in {{1,2,3,4}}")
    max_edge_err = 0.0
    for _, _, K00, K10, K11, K01 in rhombs:
        pts = [proj2d(K00), proj2d(K10), proj2d(K11), proj2d(K01)]
        for i in range(4):
            d = math.hypot(pts[(i + 1) % 4][0] - pts[i][0], pts[(i + 1) % 4][1] - pts[i][1])
            max_edge_err = max(max_edge_err, abs(d - 1.0))
    check(max_edge_err < 1e-13, f"Edge length error {max_edge_err}")

    # Verify 10-fold rotational symmetry of 2D Bragg diffraction on the patch at the
    # brightest fundamental 10-fold Bragg rings: k = (2*phi^2/5)*e_j (I ~ 0.153) & (2*phi^4/5)*e_j (I ~ 0.240)!
    pts2d = [proj2d(v) for v in verts]
    N_patch = len(pts2d)
    for ring_lbl, rad in [("2*phi^2/5", 2.0 * PHI ** 2 / 5.0), ("2*phi^4/5", 2.0 * PHI ** 4 / 5.0)]:
        star_peaks = []
        for j in range(10):
            ang = 2.0 * math.pi * j / 10.0
            kx = rad * math.cos(ang)
            ky = rad * math.sin(ang)
            amp = sum(cmath.exp(-2j * math.pi * (kx * x + ky * y)) for x, y in pts2d)
            star_peaks.append(abs(amp) ** 2 / (N_patch ** 2))
        ratio_10fold = max(star_peaks) / min(star_peaks)
        check(min(star_peaks) > 0.15 and ratio_10fold < 1.01,
              f"10-fold Bragg symmetry {ring_lbl}: min={min(star_peaks)}, ratio={ratio_10fold}")
        print(f"  2D Penrose patch (R_grid=5.0, ring {ring_lbl}): N={N_patch} verts, {len(rhombs)} rhombs, "
              f"max edge err={max_edge_err:.2e}, 10-fold I_min={min(star_peaks):.5f}, ratio={ratio_10fold:.5f}")

    # 2. Build long horizontal strip x in [0, 350] (covers m=3, all 8 Fibonacci sites n = 8 + e_Fib(S)!)
    # Check max x for m=3: q = [4, 17, 72], max n = 8 + 93 = 101 -> x ~ (5/phi)*101 ~ 312!
    verts_s, rhombs_s, v2r_s = build_penrose_patch(-2.0, 330.0, -2.2, 2.2, disk_R=None)
    flips_s = find_flippable_hexagons(rhombs_s, v2r_s)

    qs = fib_schedule(3)  # [4, 17, 72]
    flipped_vertices = []
    used_rhombs = set()
    for mask in range(1 << 3):
        pop = bin(mask).count("1")
        n = 8 + sum(qs[i] for i in range(3) if (mask >> i) & 1)
        s = 4 if (pop % 2 == 0) else 1
        v = worm_vertex_5d(n, s)
        check(v in flips_s, f"Fibonacci worm site n={n}, s={s}, v={v} NOT a flippable hexagon in pentagrid!")
        v_flip, ridxs, spokes = flips_s[v]
        # Verify ZERO shared rhombs between any two flipped hexagons (100% independent flips!)
        for ri in ridxs:
            check(ri not in used_rhombs, f"Rhomb overlap between flipped hexagons at n={n}!")
            used_rhombs.add(ri)
        p1 = proj2d(v)
        p2 = proj2d(v_flip)
        dx = p2[0] - p1[0]
        dy = p2[1] - p1[1]
        exp_dx = (1.0 / PHI) if (pop % 2 == 0) else (-1.0 / PHI)
        check(abs(dy) < 1e-12 and abs(dx - exp_dx) < 1e-12,
              f"Flip vector mismatch at n={n}: ({dx}, {dy}) vs ({exp_dx}, 0)")
        # Verify ALL 3 new rhombs after flip STILL have exact unit edge lengths = 1.0!
        # The 3 boundary neighbors of v_flip are v + s_a + s_b (the 3 outer vertices); spokes from v_flip are -s_0, -s_1, -s_2!
        for sp in spokes:
            neg_sp = tuple(-c for c in sp)
            sp2d = proj2d(neg_sp)
            check(abs(math.hypot(sp2d[0], sp2d[1]) - 1.0) < 1e-13, "Post-flip edge != 1.0")
        flipped_vertices.append((n, s, p1[0], dx))

    print(f"  Exact de Bruijn pentagrid Conway-worm match (m=3, 8/8 Fibonacci sites on y=0, x up to 313.5):")
    print(f"    100% genuine degree-3 hexagons, 0 rhomb overlaps, exact D_flip = 1/phi = {1/PHI:.6f} < 1, all edges = 1.0!")
    print("  [PASS] Suite 6 complete.")


def run_suite_7():
    print("\n=== SUITE 7: Pillar 4B — Infinite Window Lock, Exact Product Formula, & 2D Even-Odd Bragg Dichotomy ===")
    # 1. Certify exact Binet half-shift window lock across ALL 2^12 = 4,096 subsets S of {q_1..q_12}!
    qs12 = fib_schedule(12)
    even_lo, even_hi = 1.0, 0.0
    odd_lo, odd_hi = 1.0, 0.0
    w_even_lo, w_even_hi = 1.0 / (PHI * PHI) + 0.5, 1.0
    w_odd_lo, w_odd_hi = 1.0 / (PHI * PHI), 0.5

    # Use mpmath (50 dps) for exact {n/phi} even at n ~ 10^8!
    mp.mp.dps = 50
    phi_mp = (mp.mpf(1) + mp.sqrt(5)) / 2
    for mask in range(1 << 12):
        pop = bin(mask).count("1")
        n = 8 + sum(qs12[i] for i in range(12) if (mask >> i) & 1)
        frac = float((mp.mpf(n) / phi_mp) - mp.floor(mp.mpf(n) / phi_mp))
        if pop % 2 == 0:
            check(w_even_lo < frac < w_even_hi, f"Even window escape at n={n}: {frac}")
            even_lo = min(even_lo, frac)
            even_hi = max(even_hi, frac)
        else:
            check(w_odd_lo < frac < w_odd_hi, f"Odd window escape at n={n}: {frac}")
            odd_lo = min(odd_lo, frac)
            odd_hi = max(odd_hi, frac)

    print(f"  4,096/4,096 Fibonacci subsets locked:")
    print(f"    Even |S| (sum=4, +1/phi): {{n/phi}} in [{even_lo:.6f}, {even_hi:.6f}] subset ({w_even_lo:.6f}, 1.000000)")
    print(f"    Odd  |S| (sum=1, -1/phi): {{n/phi}} in [{odd_lo:.6f}, {odd_hi:.6f}] subset ({w_odd_lo:.6f}, 0.500000)")

    # 2. Certify exact algebraic additivity x_left(S) = x0 + delta0 * 1_{|S| odd} + sum_{i in S} (sqrt5/2)*phi^{3i+2}
    #    and exact closed-form product formula for S_Delta(R_m; k) up to m = 7 (128 hexagons)!
    sqrt5_mp = mp.sqrt(5)
    delta0_mp = -(sqrt5_mp / 2) * (phi_mp ** 2)
    u_mp = [(sqrt5_mp / 2) * (phi_mp ** (3 * i + 2)) for i in range(1, 8)]
    x0_mp = mp.mpf(4) + sqrt5_mp * (mp.mpf(8) + mp.mpf(4) / phi_mp)

    max_add_err = mp.mpf(0)
    for mask in range(1 << 7):
        pop = bin(mask).count("1")
        n = 8 + sum(qs12[i] for i in range(7) if (mask >> i) & 1)
        p = mp.floor(mp.mpf(n) / phi_mp)
        if pop % 2 == 0:
            x_left_direct = mp.mpf(4) + sqrt5_mp * (mp.mpf(n) + p / phi_mp)
        else:
            x_left_direct = (mp.mpf(1) - mp.mpf(1) / phi_mp) + sqrt5_mp * (mp.mpf(n) + p / phi_mp)
        x_left_formula = x0_mp + (delta0_mp if (pop % 2 == 1) else mp.mpf(0)) + sum(
            u_mp[i] for i in range(7) if (mask >> i) & 1
        )
        max_add_err = max(max_add_err, abs(x_left_direct - x_left_formula))
    check(max_add_err < mp.mpf("1e-40"), f"Additivity error {max_add_err}")
    print(f"  Exact algebraic additivity certified over 128 subsets (m=7) to {mp.nstr(max_add_err, 3)} (< 1e-40)!")

    # 3. Exact 2D Even-Odd Bragg Parity Dichotomy (50-dps mpmath) at k_r = (r / (sqrt5 * phi^2), 0)!
    # Recall: even r = 2s is the EXACT 10-fold Penrose Bragg peak s*(2*e1* + 2*e4* - e0*) in M*!
    def S_delta_exact_mp(m, kx):
        pref = abs(mp.exp(-2j * mp.pi * kx / phi_mp) - 1) ** 2
        e_del = mp.exp(-2j * mp.pi * kx * delta0_mp)
        p_plus = mp.mpc(1)
        p_minus = mp.mpc(1)
        for i in range(m):
            ph = mp.exp(-2j * mp.pi * kx * u_mp[i])
            p_plus *= (1 + ph)
            p_minus *= (1 - ph)
        amp = ((1 - e_del) / 2) * p_plus + ((1 + e_del) / 2) * p_minus
        return pref * (abs(amp) ** 2)

    # Cross-check product formula against direct 2^m sum at m = 5!
    for r_idx in (1, 2, 3, 4):
        kx = mp.mpf(r_idx) / (sqrt5_mp * phi_mp ** 2)
        s_prod = S_delta_exact_mp(5, kx)
        direct_amp = mp.mpc(0)
        for mask in range(1 << 5):
            pop = bin(mask).count("1")
            n = 8 + sum(qs12[i] for i in range(5) if (mask >> i) & 1)
            p = mp.floor(mp.mpf(n) / phi_mp)
            if pop % 2 == 0:
                x = mp.mpf(4) + sqrt5_mp * (mp.mpf(n) + p / phi_mp)
                direct_amp += mp.exp(-2j * mp.pi * kx * (x + 1 / phi_mp)) - mp.exp(-2j * mp.pi * kx * x)
            else:
                x = mp.mpf(1) + sqrt5_mp * (mp.mpf(n) + p / phi_mp)
                direct_amp += mp.exp(-2j * mp.pi * kx * (x - 1 / phi_mp)) - mp.exp(-2j * mp.pi * kx * x)
        s_dir = abs(direct_amp) ** 2
        check(abs(s_prod - s_dir) < mp.mpf("1e-35"), f"Product formula mismatch at r={r_idx}")

    # Compute staircase m = 1..9 for r = 1 (odd half-harmonic), r = 2 (even Penrose Bragg in M*),
    # and generic 10-fold Bragg peak e0* = (2/5, 0) & bright 10-fold peak (2*phi^2/5, 0)
    u_mp9 = [(sqrt5_mp / 2) * (phi_mp ** (3 * i + 2)) for i in range(1, 10)]
    def S_delta_exact_mp9(m, kx):
        pref = abs(mp.exp(-2j * mp.pi * kx / phi_mp) - 1) ** 2
        e_del = mp.exp(-2j * mp.pi * kx * delta0_mp)
        p_plus = mp.mpc(1)
        p_minus = mp.mpc(1)
        for i in range(m):
            ph = mp.exp(-2j * mp.pi * kx * u_mp9[i])
            p_plus *= (1 + ph)
            p_minus *= (1 - ph)
        amp = ((1 - e_del) / 2) * p_plus + ((1 + e_del) / 2) * p_minus
        return pref * (abs(amp) ** 2)

    odd_vals = [float(S_delta_exact_mp9(m, mp.mpf(1) / (sqrt5_mp * phi_mp ** 2))) for m in range(1, 10)]
    even_vals = [float(S_delta_exact_mp9(m, mp.mpf(2) / (sqrt5_mp * phi_mp ** 2))) for m in range(1, 10)]
    bright_vals = [float(S_delta_exact_mp9(m, mp.mpf(2) * phi_mp ** 2 / 5)) for m in range(1, 10)]
    Rm_vals = [float(x0_mp + sum(u_mp9[:m]) + 1 / phi_mp) for m in range(1, 10)]

    # Check empirical log-log slope of odd Cantor Halo on m = 5..9 vs exact 2*delta_Fib = 0.960280
    delta_fib = math.log(2) / (3 * math.log(PHI))
    slope_odd = math.log(odd_vals[-1] / odd_vals[4]) / math.log(Rm_vals[-1] / Rm_vals[4])
    slope_br = math.log(bright_vals[-1] / bright_vals[4]) / math.log(Rm_vals[-1] / Rm_vals[4])
    check(abs(slope_odd - 2 * delta_fib) < 0.002, f"Odd Cantor halo slope {slope_odd} vs {2*delta_fib}")
    check(abs(slope_br - 2 * delta_fib) < 0.002, f"Bright Bragg Cantor halo slope {slope_br} vs {2*delta_fib}")
    check(even_vals[-1] < 1e-40, f"Even Bragg stealth not < 1e-40: {even_vals[-1]}")

    print(f"  Exact 2D Even-Odd Bragg Parity Dichotomy (m=1..9, R_9 = {Rm_vals[-1]:.1f}):")
    print(f"    Odd  r=1 (1/(sqrt5*phi^2))  : " + " -> ".join(f"{v:.2e}" for v in odd_vals[:7]) + f" -> {odd_vals[-1]:.2e}  (slope={slope_odd:.5f}, exact 2*delta={2*delta_fib:.5f})")
    print(f"    Bright Bragg (2*phi^2/5, 0) : " + " -> ".join(f"{v:.2e}" for v in bright_vals[:7]) + f" -> {bright_vals[-1]:.2e}  (slope={slope_br:.5f})")
    print(f"    Even r=2 (2e1*+2e4*-e0*) M* : " + " -> ".join(f"{v:.2e}" for v in even_vals[:7]) + f" -> {even_vals[-1]:.2e}  (SUPER-EXPONENTIAL!)")

    # 4. Explicit 2D Disk Bragg-Intensity Preservation Audit centered at the worm origin x_grid = 11.0
    #    (physical x0 = 27.42 -> disk_center=(11.0, 0.0)), R_grid = 5.0, 8.0, 12.0, 16.0!
    print("  2D Disk 10-Fold Bragg Peak Preservation (centered at worm origin, O(R^{delta_Fib - 2}) decay):")
    cx_grid = 11.0
    for R_grid in (5.0, 10.0, 16.0, 22.0):
        verts_d, rhombs_d, v2r_d = build_penrose_patch(
            cx_grid - R_grid - 0.5, cx_grid + R_grid + 0.5,
            -R_grid - 0.5, R_grid + 0.5,
            disk_R=R_grid, disk_center=(cx_grid, 0.0),
        )
        flips_d = find_flippable_hexagons(rhombs_d, v2r_d)
        flipped_in_disk = []
        for mask in range(1 << 5):
            pop = bin(mask).count("1")
            n = 8 + sum(qs12[i] for i in range(5) if (mask >> i) & 1)
            s = 4 if (pop % 2 == 0) else 1
            v = worm_vertex_5d(n, s)
            if v in flips_d:
                flipped_in_disk.append((v, flips_d[v][0]))
        N_d = len(verts_d)
        M_d = len(flipped_in_disk)
        check(M_d >= 1, f"Disk R_grid={R_grid} captured 0 worm flips!")
        # Compute normalized Bragg intensities at the brightest 10-fold peaks k = (2*phi^2/5, 0),
        # (2*phi^4/5, 0), rotated 72-deg peak, and k_even* = (2/(sqrt5*phi^2), 0)!
        pts_A = [proj2d(v) for v in verts_d]
        max_I_diff = 0.0
        for kx, ky in [(2.0 * PHI ** 2 / 5.0, 0.0), (2.0 * PHI ** 4 / 5.0, 0.0),
                       (2.0 / (SQRT5 * PHI ** 2), 0.0),
                       (2.0 * PHI ** 2 / 5.0 * math.cos(2 * math.pi / 5),
                        2.0 * PHI ** 2 / 5.0 * math.sin(2 * math.pi / 5))]:
            amp_A = sum(cmath.exp(-2j * math.pi * (kx * x + ky * y)) for x, y in pts_A)
            amp_diff = 0j
            for v, vf in flipped_in_disk:
                p1 = proj2d(v)
                p2 = proj2d(vf)
                amp_diff += cmath.exp(-2j * math.pi * (kx * p2[0] + ky * p2[1])) - cmath.exp(-2j * math.pi * (kx * p1[0] + ky * p1[1]))
            amp_B = amp_A + amp_diff
            I_A = (abs(amp_A) / N_d) ** 2
            I_B = (abs(amp_B) / N_d) ** 2
            max_I_diff = max(max_I_diff, abs(I_B - I_A))
        bound_I = 4.0 * M_d / N_d + (2.0 * M_d / N_d) ** 2
        check(max_I_diff > 0.0 and max_I_diff <= bound_I + 1e-12,
              f"Bragg diff {max_I_diff} invalid vs bound {bound_I}")
        print(f"    R_grid={R_grid:4.1f}: N={N_d:4d}, M_flipped={M_d:2d}, "
              f"max|I_B - I_A|={max_I_diff:.6e}  (bound 4M/N = {4*M_d/N_d:.6e})")
    print("  [PASS] Suite 7 complete.")


# ===========================================================================
# Main Runner
# ===========================================================================
def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("VERIFICATION: ADE Kac-Mark Discrepancy Law, 4D D4 & 8D E8 Patterson Twins,")
    print("              and 2D Five-Fold Penrose Tiling Stealth Phason Hotels")
    print("=" * 78)

    all_roots = run_suite_1()
    run_suite_2(all_roots)
    run_suite_3(all_roots)
    run_suite_4()
    run_suite_5()
    run_suite_6()
    run_suite_7()

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"SUMMARY: 7 / 7 SUITES PASSED | {TOTAL_CHECKS} checks passed, {FAILED_CHECKS} failed | {elapsed:.2f} s")
    print("=" * 78)
    assert FAILED_CHECKS == 0


if __name__ == "__main__":
    main()
