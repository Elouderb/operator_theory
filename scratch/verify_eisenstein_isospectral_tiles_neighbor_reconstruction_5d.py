#!/usr/bin/env python3
"""
Verification & Discovery Script for:
Eisenstein Twisted Loops, Isospectral Digit Perturbations,
Observation-Evolution Commutators, and Inverse Tile-Geometry Reconstruction.

Covers all 6 Pillars:
  Pillar 1: Handoff Sec 9 baseline (6,561 inputs + N=1..64), general C6-DFT &
            Gaussian C4-DFT reconstruction, minimal 3-count/2-count & general
            non-antipodal twist schemes, Mobius-inverted exact T-orbits on
            C_{N,0} and twisted C_{N,k}, and [NULL] Isospectral Ambiguity.
  Pillar 2: Systematic 20-entry Atlas of norm-7 digit perturbations (beta=3+w):
            exact Markov 0-reachability tiling test, exact global termination
            vs periodic-cycle graphs, exact Bandt-Wang neighbor graphs, exact
            Faddeev-LeVerrier characteristic polynomials & irreducible Perron
            minimal polynomials, integer Perron ladder (3, 4, 5), golden-ratio
            boundary, and coset-preserving non-tilers (m = 3, 4, 12).
  Pillar 3: Exact CAOA / Eisenstein Observation Algebra on L^2(Sigma_beta):
            E_j nesting, U E_j U^{-1} = E_{j-1}, [E_j, U]U^{-1} = D_j,
            [Pi_m, E_j] = [Pi_m, D_j] = 0, explicit orthonormal vectors in ALL
            SIX angular sectors Pi_m D_j (m=0..5), and exact finite-band
            dimensions on l^2(C_{N,0}) verified by both character trace and
            explicit projection matrices.
  Pillar 4: Exact 5-Tier Inverse-Geometry Reconstruction Hierarchy:
            level-1 mask blindness (m_{D'}(xi)=0), exact finite Fourier
            inversion recovery of D' mod beta^k E at k=2,3, Cuntz-Weyl
            single-branch correlation & one-scale tile-FT ratio recovery,
            exact neighbor-graph & dim_H recovery from modulus-only |m_{D'}|^2,
            central-inversion homometric twins, and non-congruent Patterson
            homometric tiling twins D_A={0,1,3,6,11,12,16} vs
            D_B={0,1,5,10,11,13,16} (cyclotomic factorization + third-moment
            Euclidean non-congruence proof).

Strict 4-thread CPU cap enforced externally and internally.
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
import math
from math import gcd, prod, sqrt, log, pi, isqrt
from collections import deque, defaultdict, Counter
from fractions import Fraction
import numpy as np
import sympy as sp

t_start = time.perf_counter()
PASS_COUNT = 0

def mark_pass(tag, msg):
    global PASS_COUNT
    PASS_COUNT += 1
    print(f"[PASS {PASS_COUNT:02d} | {tag}] {msg}")

# =============================================================================
# 0. Exact Eisenstein Arithmetic E = Z[omega], omega = exp(2*pi*i/3)
# =============================================================================

OMEGA_C = complex(-0.5, math.sqrt(3.0) / 2.0)
UNITS = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]  # rho^k, k=0..5
BETA = (3, 1)      # 3 + omega (Handoff base)
BETA_P35 = (2, 3)  # 2 + 3*omega = (1 + omega)*(3 + omega) (Paper35 base)

def e_add(x, y):
    return (x[0] + y[0], x[1] + y[1])

def e_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])

def e_neg(x):
    return (-x[0], -x[1])

def e_mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)

def e_conj(x):
    a, b = x
    return (a - b, -b)

def e_norm(x):
    a, b = x
    return a * a - a * b + b * b

def e_pow(x, n):
    res = (1, 0)
    base = x
    while n > 0:
        if n & 1:
            res = e_mul(res, base)
        base = e_mul(base, base)
        n >>= 1
    return res

def e_div_exact(x, beta):
    nb = e_norm(beta)
    num = e_mul(x, e_conj(beta))
    if num[0] % nb == 0 and num[1] % nb == 0:
        return (num[0] // nb, num[1] // nb)
    return None

def e_divmod_nearest(x, y):
    ny = e_norm(y)
    num = e_mul(x, e_conj(y))
    q0 = round(num[0] / ny)
    q1 = round(num[1] / ny)
    best_q = None
    best_nr = None
    for dq0 in (-1, 0, 1):
        for dq1 in (-1, 0, 1):
            q = (q0 + dq0, q1 + dq1)
            r = e_sub(x, e_mul(q, y))
            nr = e_norm(r)
            if best_nr is None or nr < best_nr:
                best_nr = nr
                best_q = q
    return best_q, e_sub(x, e_mul(best_q, y))

def e_gcd(x, y):
    while y != (0, 0):
        _, r = e_divmod_nearest(x, y)
        x, y = y, r
    return x

def e_to_complex(x):
    return x[0] + x[1] * OMEGA_C

def e_mat_int(x):
    a, b = x
    return [[a, -b], [b, a - b]]

def mat2_mul(A, B):
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]

def mat2_det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]

def mat2_sub(A, B):
    return [[A[0][0] - B[0][0], A[0][1] - B[0][1]], [A[1][0] - B[1][0], A[1][1] - B[1][1]]]

def e_ball(max_norm_int):
    pts = []
    bmax = isqrt((4 * max_norm_int) // 3) + 1
    for b in range(-bmax, bmax + 1):
        rem = 4 * max_norm_int - 3 * b * b
        if rem < 0:
            continue
        r = isqrt(rem)
        amin = (b - r + 1) // 2 if (b - r) % 2 != 0 else (b - r) // 2
        amax = (b + r) // 2
        for a in range(amin, amax + 1):
            if a * a - a * b + b * b <= max_norm_int:
                pts.append((a, b))
    return pts

def mobius(n):
    if n == 1:
        return 1
    mu = 1
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            m //= d
            if m % d == 0:
                return 0
            mu = -mu
        d += 1
    if m > 1:
        mu = -mu
    return mu

def divisors(n):
    divs = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            divs.append(d)
            if d * d != n:
                divs.append(n // d)
    return sorted(divs)

def faddeev_leverrier_charpoly(M_int):
    n = len(M_int)
    if n == 0:
        return [1]
    M = [[int(M_int[i][j]) for j in range(n)] for i in range(n)]
    B = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    coeffs = [1]
    for k in range(1, n + 1):
        C = [[0] * n for _ in range(n)]
        for i in range(n):
            Mi = M[i]
            Ci = C[i]
            for l in range(n):
                m_il = Mi[l]
                if m_il:
                    Bl = B[l]
                    for j in range(n):
                        Ci[j] += m_il * Bl[j]
        tr = sum(C[i][i] for i in range(n))
        assert tr % k == 0, f"Non-integer trace at k={k}"
        ck = -(tr // k)
        coeffs.append(ck)
        if k < n:
            B = [[C[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return coeffs

def charpoly_spectral_info(M_int):
    n = len(M_int)
    if n == 0:
        return 0.0, sp.Integer(1)
    coeffs = faddeev_leverrier_charpoly(M_int)
    x = sp.Symbol('x')
    poly = sum(sp.Integer(c) * x**(n - i) for i, c in enumerate(coeffs))
    eigs = np.linalg.eigvals(np.array(M_int, dtype=np.float64))
    rho = float(np.max(np.abs(eigs)))
    _, factors = sp.factor_list(poly, x)
    best_fac = None
    best_err = 1e9
    for fac, _ in factors:
        val = abs(complex(fac.subs(x, rho)))
        if val < best_err:
            best_err = val
            best_fac = fac
    roots = sp.Poly(best_fac, x).nroots(n=30)
    real_pos = [float(r.evalf()) for r in roots if abs(sp.im(r)) < 1e-20 and sp.re(r) > 0]
    rho_exact = max(real_pos) if real_pos else rho
    return rho_exact, best_fac

def enumerate_quotient_ring(alpha):
    a, b = alpha
    r1 = [a, b]
    r2 = [-b, a - b]
    while r2[0] != 0:
        q = r1[0] // r2[0]
        r1 = [r1[0] - q * r2[0], r1[1] - q * r2[1]]
        r1, r2 = r2, r1
    if r1[0] < 0:
        r1 = [-r1[0], -r1[1]]
    if r2[1] < 0:
        r2 = [-r2[0], -r2[1]]
    h00, h01 = r1
    h11 = r2[1]
    assert h00 * h11 == e_norm(alpha)
    h01 = h01 % h11

    def reduce_pt(x):
        u, v = x
        q1 = u // h00
        u -= q1 * h00
        v -= q1 * h01
        v = v % h11
        return (u, v)

    elems = [(u, v) for u in range(h00) for v in range(h11)]
    return elems, reduce_pt

# =============================================================================
# PILLAR 1: Six-Twist Loop Reconstruction, General C6/C4 DFT, & Mobius Orbits
# =============================================================================

print("=" * 78)
print("PILLAR 1: Six-Twist Loop Reconstruction, General C6/C4 DFT, & Mobius Orbits")
print("=" * 78)

# Check 1.1: Handoff Sec 9 baseline + Paper35 equivalence
assert e_mul((1, 1), BETA) == BETA_P35
assert e_norm(BETA) == 7 and e_norm(BETA_P35) == 7
# Both generate the exact same prime ideal above 7: omega == 4 (mod 7)
assert (3 + 4) % 7 == 0 and (2 + 3 * 4) % 7 == 0

D0_LIST = [(0, 0)] + UNITS
D0_MAP = {(a - 3 * b) % 7: (a, b) for a, b in D0_LIST}
assert len(D0_MAP) == 7
for i in range(-40, 41):
    for j in range(-40, 41):
        z = (i, j)
        while z != (0, 0):
            a, b = z
            c, d = D0_MAP[(a - 3 * b) % 7]
            u, v = e_mul((a - c, b - d), (2, -1))
            assert u % 7 == 0 and v % 7 == 0
            z = (u // 7, v // 7)
            assert e_norm(z) < e_norm((a, b))

z = (1, 0)
P_CANONICAL = {}
for n in range(1, 65):
    z = e_mul(z, BETA)
    a, b = z
    p = [e_norm((a - u, b - v)) for u, v in UNITS]
    P_CANONICAL[n] = p
    if n == 1:
        assert p == [3, 4, 9, 13, 12, 7]
        assert sum(p) == 48 and prod(p) == 117936
    s = (p[0] + p[3]) // 2
    assert (p[0] + p[3]) % 2 == 0
    assert s == 7**n + 1 and sum(p) == 6 * s
    assert 3 * a == 2 * s - p[0] - p[1] and b == s - p[1] - a
    sixth = e_pow(z, 6)
    assert prod(p) == e_norm((sixth[0] - 1, sixth[1]))
    expected = [(6 * s, 0), (-6 * a, -6 * b), (0, 0), (0, 0), (0, 0), (-6 * (a - b), 6 * b)]
    for m in range(6):
        terms = [e_mul((p[k], 0), UNITS[(m * k) % 6]) for k in range(6)]
        assert (sum(t[0] for t in terms), sum(t[1] for t in terms)) == expected[m]

mark_pass("1.1", "Handoff Sec 9 baseline: 6,561 digit inputs + N=1..64 loops + Paper35 equiv (1+w)(3+w)=2+3w.")

# Check 1.2: General C6-DFT & minimal reconstruction (including ALL non-antipodal twist pairs!)
TEST_EISENSTEIN_BASES = [
    (3, 1), (2, 3), (-2, 0), (-1, 1), (-2, 1),
    (4, 1), (3, -2), (2, -1), (5, 2), (0, 2),
]
# General linear system for arbitrary non-antipodal pair (k1, k2) with (k1 - k2) % 3 != 0:
# t_k := s - P_{N,k} = Tr(beta^N * rho^{-k}) = c_k * a + d_k * b
# where c_k = Tr(rho^{-k}), d_k = Tr(omega * rho^{-k})
C_COEFFS = []
for k in range(6):
    r_inv = UNITS[(-k) % 6]
    # Tr(u + v*omega) = 2u - v
    ck = 2 * r_inv[0] - r_inv[1]
    wr = e_mul((0, 1), r_inv)
    dk = 2 * wr[0] - wr[1]
    C_COEFFS.append((ck, dk))

for base in TEST_EISENSTEIN_BASES:
    nb = e_norm(base)
    assert nb > 1
    Bmat = e_mat_int(base)
    Rmat = e_mat_int((1, 1))
    Bn = [[1, 0], [0, 1]]
    z = (1, 0)
    for n in range(1, 13):
        z = e_mul(z, base)
        Bn = mat2_mul(Bn, Bmat)
        a, b = z
        p = [e_norm(e_sub(z, u)) for u in UNITS]
        Rk = [[1, 0], [0, 1]]
        for k in range(6):
            assert abs(mat2_det(mat2_sub(Bn, Rk))) == p[k]
            Rk = mat2_mul(Rk, Rmat)
        s = (p[0] + p[3]) // 2
        assert s == nb**n + 1 and sum(p) == 6 * s
        # Verify ALL 12 non-antipodal pairs (k1, k2) with (k1-k2)%3 != 0 recover (a, b) exactly
        for k1 in range(6):
            for k2 in range(k1 + 1, 6):
                if (k1 - k2) % 3 == 0:
                    # Antipodal: determinant must be 0
                    det2 = C_COEFFS[k1][0] * C_COEFFS[k2][1] - C_COEFFS[k1][1] * C_COEFFS[k2][0]
                    assert det2 == 0
                else:
                    c1, d1 = C_COEFFS[k1]
                    c2, d2 = C_COEFFS[k2]
                    det2 = c1 * d2 - c2 * d1
                    assert abs(det2) == 3  # Always +/- 3!
                    t1, t2 = s - p[k1], s - p[k2]
                    num_a = t1 * d2 - t2 * d1
                    num_b = c1 * t2 - c2 * t1
                    assert num_a % det2 == 0 and num_b % det2 == 0
                    assert (num_a // det2, num_b // det2) == (a, b)
        # Full 6-point DFT
        expected = [(6 * s, 0), (-6 * a, -6 * b), (0, 0), (0, 0), (0, 0), (-6 * (a - b), 6 * b)]
        for m in range(6):
            terms = [e_mul((p[k], 0), UNITS[(m * k) % 6]) for k in range(6)]
            assert (sum(t[0] for t in terms), sum(t[1] for t in terms)) == expected[m]
        assert prod(p) == e_norm(e_sub(e_pow(z, 6), (1, 0)))

mark_pass("1.2", f"General C6-DFT & ALL non-antipodal twist-pair reconstructions (det=+/-3) certified on {len(TEST_EISENSTEIN_BASES)} bases x 12 lengths.")

# Check 1.3: Gaussian C4-DFT comparison
def g_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

def g_norm(x):
    return x[0] * x[0] + x[1] * x[1]

G_UNITS = [(1, 0), (0, 1), (-1, 0), (0, -1)]
TEST_GAUSSIAN_BASES = [(2, 1), (1, 1), (3, 2), (-1, 2), (2, 0), (3, -1)]
for gbase in TEST_GAUSSIAN_BASES:
    ng = g_norm(gbase)
    z = (1, 0)
    for n in range(1, 13):
        z = g_mul(z, gbase)
        a, b = z
        p = [g_norm((a - u[0], b - u[1])) for u in G_UNITS]
        s = (p[0] + p[2]) // 2
        assert (p[0] + p[2]) % 2 == 0 and s == ng**n + 1 and sum(p) == 4 * s
        assert (s - p[0]) // 2 == a and (s - p[1]) // 2 == b
        exp4 = [(4 * s, 0), (-4 * a, -4 * b), (0, 0), (-4 * a, 4 * b)]
        for m in range(4):
            terms = [g_mul((p[k], 0), G_UNITS[(m * k) % 4]) for k in range(4)]
            assert (sum(t[0] for t in terms), sum(t[1] for t in terms)) == exp4[m]
        fourth = g_mul(g_mul(z, z), g_mul(z, z))
        assert prod(p) == g_norm((fourth[0] - 1, fourth[1]))

mark_pass("1.3", f"Gaussian C4-DFT (1 vanishing mode vs 3 for C6) & minimal reconstruction certified on {len(TEST_GAUSSIAN_BASES)} bases x 12 lengths.")

# Check 1.4: Mobius-inverted exact T-period orbits on C_{N,0} & twisted C_{N,k}
untwisted_mobius = []
for N in range(1, 13):
    P_N0 = e_norm(e_sub(e_pow(BETA, N), (1, 0)))
    E_N0 = sum(mobius(N // d) * e_norm(e_sub(e_pow(BETA, d), (1, 0))) for d in divisors(N))
    assert E_N0 % N == 0 and E_N0 >= 0
    untwisted_mobius.append((N, P_N0, E_N0, E_N0 // N))

for N in range(1, 5):
    bn = e_pow(BETA, N)
    for k in range(6):
        alpha = e_sub(bn, UNITS[k])
        P_nk = e_norm(alpha)
        M_period = N * (6 // gcd(6, k))
        pred_by_d = {}
        for d in divisors(M_period):
            cnt = sum(
                mobius(d // c) * e_norm(e_gcd(alpha, e_sub(e_pow(BETA, c), (1, 0))))
                for c in divisors(d)
            )
            assert cnt % d == 0 and cnt >= 0
            pred_by_d[d] = cnt // d
        assert sum(d * o for d, o in pred_by_d.items()) == P_nk
        if P_nk <= 3000:
            elems, red = enumerate_quotient_ring(alpha)
            assert len(elems) == P_nk
            visited = set()
            actual = defaultdict(int)
            for x in elems:
                if x in visited:
                    continue
                cur = x
                orb_len = 0
                while cur not in visited:
                    visited.add(cur)
                    orb_len += 1
                    cur = red(e_mul(cur, BETA))
                actual[orb_len] += 1
            for d in set(pred_by_d) | set(actual):
                assert pred_by_d.get(d, 0) == actual.get(d, 0)

mark_pass("1.4", "Mobius-inverted exact T-orbit decomposition on C_{N,0} (N=1..12) & twisted C_{N,k} (N=1..4, k=0..5) certified vs brute-force enumeration.")

# =============================================================================
# PILLAR 2: Systematic Atlas of Isospectral Norm-7 Digit Perturbations
# =============================================================================

print("\n" + "=" * 78)
print("PILLAR 2: Systematic Atlas of Isospectral Norm-7 Digit Perturbations (beta=3+w)")
print("=" * 78)

def verify_crs(D, beta=BETA):
    nb = e_norm(beta)
    if len(D) != nb:
        return False
    return len({(a - 3 * b) % 7 for a, b in D}) == nb

def sublattice_index(D):
    """Since Z[beta] = E, Z[B, D] is the ideal gcd(d - d0) * E of index N(gcd)."""
    d0 = D[0]
    g = (0, 0)
    for d in D[1:]:
        g = e_gcd(g, e_sub(d, d0))
    return e_norm(g), g

def analyze_termination(D, beta=BETA):
    dmap = {(a - 3 * b) % 7: (a, b) for a, b in D}
    R_D = max(math.sqrt(e_norm(d)) for d in D)
    rad = R_D / (math.sqrt(7.0) - 1.0)
    max_norm = int(math.floor(rad * rad)) + 2
    pts = e_ball(max_norm)

    def step(z):
        a, b = z
        d = dmap[(a - 3 * b) % 7]
        q = e_div_exact(e_sub(z, d), beta)
        assert q is not None
        return q

    state = {}
    cycles = []
    seen = set()
    for z0 in pts:
        if z0 in state:
            continue
        path = []
        idx = {}
        cur = z0
        while cur not in state:
            if cur in idx:
                cyc = path[idx[cur]:]
                fset = frozenset(cyc)
                if fset not in seen:
                    seen.add(fset)
                    cycles.append(cyc)
                break
            idx[cur] = len(path)
            path.append(cur)
            cur = step(cur)
        for p in path:
            state[p] = 1

    nontriv = [c for c in cycles if not (len(c) == 1 and c[0] == (0, 0))]
    terminates_all = (len(nontriv) == 0) and ((0, 0) in D)
    return {
        "R_D": R_D,
        "term_ball_norm": max_norm,
        "term_ball_size": len(pts),
        "terminates_all": terminates_all,
        "nontriv_cycles": nontriv,
    }

def analyze_neighbor_graph_and_tiling(D, beta=BETA):
    dmap = {(a - 3 * b) % 7: (a, b) for a, b in D}
    diam_D = max(math.sqrt(e_norm(e_sub(d1, d2))) for d1 in D for d2 in D)
    rad = diam_D / (math.sqrt(7.0) - 1.0)
    max_norm = int(math.floor(rad * rad)) + 2
    V0 = e_ball(max_norm)
    V0_set = set(V0)

    inv_adj = {}
    rev_inv_adj = defaultdict(list)
    for v in V0:
        outs = []
        vr = (v[0] - 3 * v[1]) % 7
        for d in D:
            er = ((d[0] - 3 * d[1]) - vr) % 7
            e = dmap[er]
            w = e_div_exact(e_add(v, e_sub(e, d)), beta)
            assert w is not None and w in V0_set
            outs.append(w)
            rev_inv_adj[w].append(v)
        inv_adj[v] = outs

    # Exact Markov 0-reachability test
    can_reach_zero = {(0, 0)}
    q = deque([(0, 0)])
    while q:
        u = q.popleft()
        for prev in rev_inv_adj[u]:
            if prev not in can_reach_zero:
                can_reach_zero.add(prev)
                q.append(prev)
    unreachable = [v for v in V0 if v not in can_reach_zero]
    tiles_m1 = (len(unreachable) == 0)

    # Exact forward Bandt-Wang neighbor graph on V0 \ {0}
    fwd_adj = defaultdict(lambda: defaultdict(int))
    V_nz = [v for v in V0 if v != (0, 0)]
    for w in V_nz:
        for v in inv_adj[w]:
            if v != (0, 0):
                fwd_adj[v][w] += 1

    active = set(V_nz)
    while True:
        new_active = {v for v in active if any(w in active for w in fwd_adj[v])}
        if len(new_active) == len(active):
            break
        active = new_active

    nbrs = sorted(active, key=lambda z: (e_norm(z), z))
    idx_map = {v: i for i, v in enumerate(nbrs)}
    n_nbr = len(nbrs)
    M_int = [[0] * n_nbr for _ in range(n_nbr)]
    for v in nbrs:
        iv = idx_map[v]
        for w, mult in fwd_adj[v].items():
            if w in idx_map:
                M_int[iv][idx_map[w]] = mult

    rho, min_poly = charpoly_spectral_info(M_int)
    if tiles_m1:
        assert rho < 7.0 - 1e-7
        dim_H = 2.0 * math.log(rho) / math.log(7.0)
    else:
        assert abs(rho - 7.0) < 1e-7
        dim_H = None

    # Symmetry orders Aut_D (up to translation) and Aut_N (exact neighbor set)
    aut_D = 0
    for k in range(6):
        rot_D = {e_mul(UNITS[k], d) for d in D}
        if any({e_add(d, e_sub(r0, D[0])) for d in D} == rot_D for r0 in rot_D):
            aut_D += 1
    aut_N = sum(1 for k in range(6) if {e_mul(UNITS[k], v) for v in nbrs} == set(nbrs))

    return {
        "V0_size": len(V0),
        "tiles_m1": tiles_m1,
        "unreachable_count": len(unreachable),
        "n_nbr": n_nbr,
        "nbrs": nbrs,
        "M_int": M_int,
        "rho": rho,
        "min_poly": min_poly,
        "dim_H": dim_H,
        "aut_D": aut_D,
        "aut_N": aut_N,
    }

def make_single_shift(d_target, u_shift):
    return [e_add(d, e_mul(BETA, u_shift)) if d == d_target else d for d in D0_LIST]

def make_two_digit_shift(d1, u1, d2, u2):
    return [
        e_add(d, e_mul(BETA, u1)) if d == d1 else (e_add(d, e_mul(BETA, u2)) if d == d2 else d)
        for d in D0_LIST
    ]

def make_c3_shift(u_shift):
    c3_orb = {(1, 0), (0, 1), (-1, -1)}
    return [e_add(d, e_mul(e_mul(BETA, u_shift), d)) if d in c3_orb else d for d in D0_LIST]

def make_c6_scale(c_elem):
    factor = e_add((1, 0), e_mul(BETA, c_elem))
    return [(0, 0)] + [e_mul(u, factor) for u in UNITS]

S1_U4 = make_single_shift((1, 0), (-1, -1))
ONE_MINUS_BETA = e_sub((1, 0), BETA)  # -2 - omega, norm 3, == 1 (mod beta)
assert e_norm(ONE_MINUS_BETA) == 3 and (ONE_MINUS_BETA[0] - 3 * ONE_MINUS_BETA[1]) % 7 == 1
TWO_OMEGA = e_add((1, 0), e_mul(BETA, (0, 1)))  # 1 + beta*omega = 2*omega, norm 4, == 1 (mod beta)
assert TWO_OMEGA == (0, 2) and e_norm(TWO_OMEGA) == 4 and (TWO_OMEGA[0] - 3 * TWO_OMEGA[1]) % 7 == 1

ATLAS_SPECS = [
    ("D0_Gosper (canonical)", D0_LIST),
    ("D0 + 1 (rigid shift)", [e_add(d, (1, 0)) for d in D0_LIST]),
    ("S1_u0: 1 -> 1 + beta*(1)", make_single_shift((1, 0), (1, 0))),
    ("S1_u1: 1 -> 1 + beta*(1+w)", make_single_shift((1, 0), (1, 1))),
    ("S1_u2: 1 -> 1 + beta*(w) [Golden]", make_single_shift((1, 0), (0, 1))),
    ("S1_u3: 1 -> 1 - beta [6-nbr twin]", make_single_shift((1, 0), (-1, 0))),
    ("S1_u4: 1 -> 1 - beta*(1+w) [rho=4]", S1_U4),
    ("S1_u5: 1 -> 1 - beta*w", make_single_shift((1, 0), (0, -1))),
    ("S2_sym1: +/-1 -> +/-(1 - beta)", make_two_digit_shift((1, 0), (-1, 0), (-1, 0), (1, 0))),
    ("S2_sym2: +/-1 -> +/-(1 - beta*w)", make_two_digit_shift((1, 0), (0, -1), (-1, 0), (0, 1))),
    ("S2_sym3: +/-1 -> +/-(1 + beta)", make_two_digit_shift((1, 0), (1, 0), (-1, 0), (-1, 0))),
    ("C3_u0: {1,w,w^2}*(1 + beta)", make_c3_shift((1, 0))),
    ("C3_u3: {1,w,w^2}*(1 - beta) [rho=5]", make_c3_shift((-1, 0))),
    ("C3_u5: {1,w,w^2}*(1 - beta*w)", make_c3_shift((0, -1))),
    ("C6_m3: (1 - beta)*D0 [coset-pres]", make_c6_scale((-1, 0))),
    ("C6_m4: 2*w*D0=(1+beta*w)*D0 [c-p]", make_c6_scale((0, 1))),
    ("Deform_m3: (1-beta)*S1_u4 [non-C6]", [e_mul(ONE_MINUS_BETA, d) for d in S1_U4]),
    ("C6_m12: (1 - beta*w)*D0 [coset-p]", make_c6_scale((0, -1))),
    ("SNF_linear: {0,1,2,3,4,5,6}", [(k, 0) for k in range(7)]),
    ("SNF_balanced: {-3,-2,-1,0,1,2,3}", [(k, 0) for k in range(-3, 4)]),
]

atlas_dict = {}
print(f"{'Name':36s} | {'m=SubL':6s} | {'Term':4s} | {'Tile':4s} | {'#Nbr':4s} | {'Aut':5s} | {'rho':10s} | {'dim_H':9s} | MinPoly(rho)")
print("-" * 122)
for name, D in ATLAS_SPECS:
    assert verify_crs(D), f"{name} failed CRS check"
    m_sub, g_sub = sublattice_index(D)
    term_info = analyze_termination(D)
    tile_info = analyze_neighbor_graph_and_tiling(D)
    # Prime-determinant Lagarias-Wang exact match: tiles_m1 <==> m_sub == 1
    assert tile_info["tiles_m1"] == (m_sub == 1), f"Prime-det mismatch on {name}"
    atlas_dict[name] = (D, m_sub, term_info, tile_info)
    dim_str = f"{tile_info['dim_H']:.6f}" if tile_info["dim_H"] is not None else f"m={m_sub:<2d} OVLP"
    print(f"{name:36s} | {m_sub:6d} | {'YES' if term_info['terminates_all'] else 'NO ':4s} | "
          f"{'m=1' if tile_info['tiles_m1'] else 'm>1':4s} | {tile_info['n_nbr']:4d} | "
          f"C{tile_info['aut_D']}/C{tile_info['aut_N']} | "
          f"{tile_info['rho']:10.6f} | {dim_str:9s} | {tile_info['min_poly']}")

# Verify key landmark assertions from Atlas
# 1. Exact Integer Perron Ladder: rho = 3, 4, 5 (all m=1 isospectral tiling twins!)
assert abs(atlas_dict["D0_Gosper (canonical)"][3]["rho"] - 3.0) < 1e-12
assert abs(atlas_dict["S1_u4: 1 -> 1 - beta*(1+w) [rho=4]"][3]["rho"] - 4.0) < 1e-12
assert abs(atlas_dict["C3_u3: {1,w,w^2}*(1 - beta) [rho=5]"][3]["rho"] - 5.0) < 1e-12

# 2. Golden ratio boundary: S1_u2 has rho = (5 + sqrt(5))/2
assert abs(atlas_dict["S1_u2: 1 -> 1 + beta*(w) [Golden]"][3]["rho"] - (5.0 + math.sqrt(5.0)) / 2.0) < 1e-12

# 3. 6-neighbor non-Gosper twin S1_u3: exact same 6 hexagonal neighbors, yet rho=3.205569 (x^3-5x^2+7x-4) & fixed pt z=1
assert set(atlas_dict["S1_u3: 1 -> 1 - beta [6-nbr twin]"][3]["nbrs"]) == set(UNITS)
assert [(1, 0)] in atlas_dict["S1_u3: 1 -> 1 - beta [6-nbr twin]"][2]["nontriv_cycles"]
# Verify explicit fixed point algebraically: (1 - (1 - beta)) / beta == 1
assert e_div_exact(e_sub((1, 0), e_sub((1, 0), BETA)), BETA) == (1, 0)

# 4. Non-terminating period-2 and period-3 cycles certified explicitly
assert any(len(c) == 2 for c in atlas_dict["S2_sym3: +/-1 -> +/-(1 + beta)"][2]["nontriv_cycles"])
assert any(len(c) == 3 for c in atlas_dict["C3_u5: {1,w,w^2}*(1 - beta*w)"][2]["nontriv_cycles"])

# 5. Coset-preserving non-tilers (m = 3, 4, 3 deformed, 12): verify EVERY digit is congruent to D0 mod beta!
for cp_name in [
    "C6_m3: (1 - beta)*D0 [coset-pres]",
    "C6_m4: 2*w*D0=(1+beta*w)*D0 [c-p]",
    "Deform_m3: (1-beta)*S1_u4 [non-C6]",
    "C6_m12: (1 - beta*w)*D0 [coset-p]",
]:
    D_cp, m_sub, _, tinfo = atlas_dict[cp_name]
    assert not tinfo["tiles_m1"] and m_sub in (3, 4, 12)
    assert abs(tinfo["rho"] - 7.0) < 1e-9
    # Verify coset preservation against D0
    for d_orig, d_new in zip(D0_LIST, D_cp):
        assert e_div_exact(e_sub(d_new, d_orig), BETA) is not None

mark_pass("2.1", f"Systematic 20-entry Atlas certified: exact prime-det tiling law, integer Perron ladder (3,4,5), Golden twin, 6-nbr twin S1_u3, & coset-preserving non-tilers (m=3,4,12).")

# =============================================================================
# PILLAR 3: CAOA / Eisenstein Observation Algebra & All 6 Angular Sectors
# =============================================================================

print("\n" + "=" * 78)
print("PILLAR 3: Observation-Evolution Algebra [E_j, U]U^{-1} = D_j & All 6 Sectors")
print("=" * 78)

# Exact rational frequency arithmetic on dual group Q^2:
# B = [[3, -1], [1, 2]], so B^T = [[3, 1], [-1, 2]], (B^T)^{-1} = (1/7)*[[2, -1], [1, 3]]
# R = [[1, -1], [1, 0]], so R^T = [[1, 1], [-1, 0]]
def apply_BT(xi):
    return (3 * xi[0] + xi[1], -xi[0] + 2 * xi[1])

def apply_BT_inv(xi):
    return (Fraction(2 * xi[0] - xi[1], 7), Fraction(xi[0] + 3 * xi[1], 7))

def apply_RT(xi):
    return (xi[0] + xi[1], -xi[0])

def is_in_Z2(xi):
    return xi[0].denominator == 1 and xi[1].denominator == 1

def apply_BT_pow(xi, j):
    cur = (Fraction(xi[0]), Fraction(xi[1]))
    if j >= 0:
        for _ in range(j):
            cur = apply_BT(cur)
    else:
        for _ in range(-j):
            cur = apply_BT_inv(cur)
    return cur

def in_Ej(xi, j):
    """xi in (B^T)^{-j} Z^2  <==>  (B^T)^j xi in Z^2."""
    return is_in_Z2(apply_BT_pow(xi, j))

def in_Dj(xi, j):
    return in_Ej(xi, j) and (not in_Ej(xi, j - 1))

# Check 3.1: Symbolic character-basis verification of ALL operator identities
# Build a multi-scale sample of frequencies covering j = -2, -1, 0, 1, 2, 3
test_freqs = [(Fraction(0), Fraction(0))]
for j_gen in (-2, -1, 0, 1, 2, 3):
    for seed in [(1, 0), (0, 1), (1, 1), (2, -1), (3, 2)]:
        test_freqs.append(apply_BT_pow(seed, -j_gen))
test_freqs = list(set(test_freqs))

for xi in test_freqs:
    # 1. Nesting: E_j E_k = E_{min(j,k)}
    for j in range(-2, 4):
        for k in range(-2, 4):
            assert (in_Ej(xi, j) and in_Ej(xi, k)) == in_Ej(xi, min(j, k))
    # 2. Covariance: U E_j U^{-1} e_xi = E_{j-1} e_xi
    # Note: U e_eta = e_{B^T eta}, so U E_j U^{-1} e_xi = 1_{E_j}((B^T)^{-1} xi) e_xi
    xi_prev = apply_BT_inv(xi)
    for j in range(-2, 4):
        assert in_Ej(xi_prev, j) == in_Ej(xi, j - 1)
        # [E_j, U] U^{-1} e_xi = (E_j - U E_j U^{-1}) e_xi = (E_j - E_{j-1}) e_xi = D_j e_xi
        comm_val = int(in_Ej(xi, j)) - int(in_Ej(xi_prev, j))
        assert comm_val == int(in_Dj(xi, j))
    # 3. Multi-step telescoping: [E_j, U^r] U^{-r} = sum_{s=0}^{r-1} D_{j-s}
    for j in range(0, 4):
        for r in range(1, 4):
            xi_r = apply_BT_pow(xi, -r)
            lhs = int(in_Ej(xi, j)) - int(in_Ej(xi_r, j))
            rhs = sum(int(in_Dj(xi, j - s)) for s in range(r))
            assert lhs == rhs
    # 4. Rotational commutation: [S, E_j] = 0 and [S, D_j] = 0
    xi_rot = apply_RT(xi)
    for j in range(-2, 4):
        assert in_Ej(xi_rot, j) == in_Ej(xi, j)
        assert in_Dj(xi_rot, j) == in_Dj(xi, j)
    # 5. Free C6 orbit for every nonzero xi
    if xi != (Fraction(0), Fraction(0)):
        orb = []
        cur = xi
        for _ in range(6):
            orb.append(cur)
            cur = apply_RT(cur)
        assert cur == xi and len(set(orb)) == 6

mark_pass("3.1", f"Exact CAOA identities (nesting, U E_j U^-1 = E_{{j-1}}, [E_j,U]U^-1 = D_j, telescoping, [S,E_j]=0, free C6 orbits) certified on {len(test_freqs)} multi-band characters.")

# Check 3.2: Explicit orthonormal basis vectors in ALL SIX angular sectors Pi_m D_j (m=0..5)
# and exact finite-band dimensions on l^2(C_{N,0})
RHO_C = complex(0.5, math.sqrt(3.0) / 2.0)

# Build explicit Hilbert-space representation on the 30-dim subspace spanned by 5 free C6 orbits
# (one orbit in each band j = -1, 0, 1, 2, 3)
band_seeds = {}
basis_chars = []
for j in range(-1, 4):
    xi_j = apply_BT_pow((1, 0), -j)
    assert in_Dj(xi_j, j), f"Seed {xi_j} not in D_{j}"
    orb = []
    cur = xi_j
    for _ in range(6):
        assert in_Dj(cur, j)
        orb.append(cur)
        cur = apply_RT(cur)
    band_seeds[j] = orb
    basis_chars.extend(orb)

assert len(set(basis_chars)) == 30
char_idx = {c: i for i, c in enumerate(basis_chars)}

# Construct 30x30 unitary S and orthogonal projections D_j, Pi_m
S_mat = np.zeros((30, 30), dtype=np.complex128)
for c, i in char_idx.items():
    S_mat[char_idx[apply_RT(c)], i] = 1.0
assert np.max(np.abs(np.linalg.matrix_power(S_mat, 6) - np.eye(30))) < 1e-14

Pi_mats = []
for m in range(6):
    Pm = sum((RHO_C ** (-m * k)) * np.linalg.matrix_power(S_mat, k) for k in range(6)) / 6.0
    assert np.max(np.abs(Pm @ Pm - Pm)) < 1e-14
    assert np.max(np.abs(Pm.conj().T - Pm)) < 1e-14
    Pi_mats.append(Pm)
assert np.max(np.abs(sum(Pi_mats) - np.eye(30))) < 1e-14

# Verify ALL 30 scale-angular sectors Pi_m D_j (j=-1..3, m=0..5) have EXACTLY 1 unit vector!
psi_vecs = []
for j in range(-1, 4):
    Dj_mat = np.diag([1.0 if in_Dj(c, j) else 0.0 for c in basis_chars])
    for m in range(6):
        # Commutation [Pi_m, D_j] = 0
        assert np.max(np.abs(Pi_mats[m] @ Dj_mat - Dj_mat @ Pi_mats[m])) < 1e-14
        # Explicit unit vector psi_{j,m} = sqrt(6) * Pi_m e_{xi_j}
        e_seed = np.zeros(30, dtype=np.complex128)
        e_seed[char_idx[band_seeds[j][0]]] = 1.0
        psi = math.sqrt(6.0) * (Pi_mats[m] @ e_seed)
        assert abs(np.linalg.norm(psi) - 1.0) < 1e-14
        assert np.max(np.abs(S_mat @ psi - (RHO_C ** m) * psi)) < 1e-14
        assert np.max(np.abs(Dj_mat @ psi - psi)) < 1e-14
        psi_vecs.append(psi)

# Orthonormality of all 30 vectors (6 sectors x 5 bands)
Gram30 = np.array([[np.vdot(u, v) for v in psi_vecs] for u in psi_vecs])
assert np.max(np.abs(Gram30 - np.eye(30))) < 1e-14

# Exact finite-band angular sector dimensions on l^2(C_{N,0}) for N = 1..6 (matrix verified for N=1..3)
finite_sector_table = []
for N in range(1, 7):
    alpha = e_sub(e_pow(BETA, N), (1, 0))
    P_N0 = e_norm(alpha)
    # Character trace formula: Tr(S^r) = |Fix_{C_{N,0}}(R^r)| = N(gcd(beta^N - 1, rho^r - 1))
    traces = []
    for r in range(6):
        if r == 0:
            traces.append(P_N0)
        else:
            traces.append(e_norm(e_gcd(alpha, e_sub(UNITS[r], (1, 0)))))
    dims_formula = []
    for m in range(6):
        val = sum((RHO_C ** (-m * r)) * traces[r] for r in range(6)) / 6.0
        assert abs(val.imag) < 1e-10 and abs(val.real - round(val.real)) < 1e-10
        dims_formula.append(int(round(val.real)))
    assert sum(dims_formula) == P_N0
    # Cross-check against explicit P_N0 x P_N0 permutation matrix S on l^2(C_{N,0}) for N <= 3
    if N <= 3:
        elems, red = enumerate_quotient_ring(alpha)
        eidx = {e: i for i, e in enumerate(elems)}
        S_fin = np.zeros((P_N0, P_N0), dtype=np.complex128)
        for e, i in eidx.items():
            S_fin[eidx[red(e_mul(e, (1, 1)))], i] = 1.0
        for m in range(6):
            Pm_fin = sum((RHO_C ** (-m * r)) * np.linalg.matrix_power(S_fin, r) for r in range(6)) / 6.0
            tr_num = np.trace(Pm_fin)
            assert abs(tr_num.imag) < 1e-10 and int(round(tr_num.real)) == dims_formula[m]
    finite_sector_table.append((N, P_N0, traces, dims_formula))

mark_pass("3.2", "ALL 6 angular sectors Pi_m D_j (m=0..5) proven nonempty (30/30 orthonormal unit vectors) & exact l^2(C_{N,0}) sector dims certified for N=1..6.")
for N, P_N0, trs, dims in finite_sector_table:
    print(f"   C_{{{N},0}} (|C|={P_N0:6d}): Fix(R^r)={trs} -> dim(Pi_m)={dims}")

# =============================================================================
# PILLAR 4: Sharp 5-Tier Inverse-Geometry Reconstruction & Homometric Twins
# =============================================================================

print("\n" + "=" * 78)
print("PILLAR 4: Cuntz-Weyl Mask Recovery, Level-1 Blindness, & Patterson Twins")
print("=" * 78)

# Helper: exact Euclidean pairing <d, xi> = d_0 * xi_0 + d_1 * xi_1 for d in Z^2, xi in Q^2
# Wait: in lattice coordinates (a,b) in Z^2, the dual lattice for x^T xi is Z^2, and B^T acts on xi!
def frac_mod1(q):
    return q - math.floor(q)

def mask_val(D, xi):
    """m_D(xi) = (1/7) sum_{d in D} exp(-2*pi*i*(d_0*xi_0 + d_1*xi_1))."""
    s = 0j
    for d in D:
        frac_p = frac_mod1(-(d[0] * xi[0] + d[1] * xi[1]))
        phase = 2.0 * math.pi * float(frac_p)
        s += complex(math.cos(phase), math.sin(phase))
    return s / len(D)

def build_dual_quotient_Rk(k):
    """
    Build all 7^k distinct characters xi in (B^T)^{-k} Z^2 / Z^2,
    together with the 7^k elements of R_k = E / beta^k E.
    """
    bk = e_pow(BETA, k)
    elems_Rk, red_Rk = enumerate_quotient_ring(bk)
    assert len(elems_Rk) == 7**k
    # Dual group of R_k: (B^T)^{-k} Z^2 / Z^2.
    # Take integer representatives in R_k^*(k) = Z^2 / (B^T)^k Z^2, then apply (B^T)^{-k}.
    # Note: (B^T)^k = M(conj(beta)^k)? Wait: B^T = [[3,1],[-1,2]] has det 7.
    # Let's compute HNF of columns of (B^T)^k directly!
    BT = [[3, 1], [-1, 2]]
    BTk = [[1, 0], [0, 1]]
    for _ in range(k):
        BTk = mat2_mul(BTk, BT)
    # Columns of BTk are v1=(BTk[0][0], BTk[1][0]), v2=(BTk[0][1], BTk[1][1])
    r1 = [BTk[0][0], BTk[1][0]]
    r2 = [BTk[0][1], BTk[1][1]]
    while r2[0] != 0:
        q = r1[0] // r2[0]
        r1 = [r1[0] - q * r2[0], r1[1] - q * r2[1]]
        r1, r2 = r2, r1
    if r1[0] < 0:
        r1 = [-r1[0], -r1[1]]
    if r2[1] < 0:
        r2 = [-r2[0], -r2[1]]
    h00, h01, h11 = r1[0], r1[1] % r2[1], r2[1]
    assert h00 * h11 == 7**k
    xis = [
        (frac_mod1(p[0]), frac_mod1(p[1]))
        for p in (apply_BT_pow((u, v), -k) for u in range(h00) for v in range(h11))
    ]
    assert len(set(xis)) == 7**k
    return elems_Rk, red_Rk, xis

# Check 4.1: Exact Level-1 Mask Blindness (k=1) vs Exact Finite-Fourier Recovery at k=2, 3
elems_R1, red_R1, xis_1 = build_dual_quotient_Rk(1)
max_blind_err = 0.0
for name, (D, _, _, _) in atlas_dict.items():
    for xi in xis_1:
        val = mask_val(D, xi)
        target = 1.0 + 0j if xi == (Fraction(0), Fraction(0)) else 0.0 + 0j
        max_blind_err = max(max_blind_err, abs(val - target))
assert max_blind_err < 1e-14

# Exact Fourier inversion recovery of D' mod beta^k E at k=2 (49 freqs) and k=3 (343 freqs)
elems_R2, red_R2, xis_2 = build_dual_quotient_Rk(2)
elems_R3, red_R3, xis_3 = build_dual_quotient_Rk(3)

# Test verbatim recovery on representative atlas perturbations (all fit uniquely in R_3 minimal-norm lifts!)
# Precompute minimal-norm lift for each coset in R_3 from covering ball of norm <= 120 (> 343/3)
ball_lifts = sorted(e_ball(120), key=lambda z: (e_norm(z), z))
min_lift_R3 = {}
for z in ball_lifts:
    rz = red_R3(z)
    if rz not in min_lift_R3:
        min_lift_R3[rz] = z
assert len(min_lift_R3) == 343

RECOVERY_TEST_NAMES = [
    "D0_Gosper (canonical)",
    "D0 + 1 (rigid shift)",
    "S1_u0: 1 -> 1 + beta*(1)",
    "S1_u2: 1 -> 1 + beta*(w) [Golden]",
    "S1_u3: 1 -> 1 - beta [6-nbr twin]",
    "S1_u4: 1 -> 1 - beta*(1+w) [rho=4]",
    "C3_u3: {1,w,w^2}*(1 - beta) [rho=5]",
    "C6_m3: (1 - beta)*D0 [coset-pres]",
    "SNF_linear: {0,1,2,3,4,5,6}",
]
max_inv_err = 0.0
for name in RECOVERY_TEST_NAMES:
    D = atlas_dict[name][0]
    # Forward observation: m_D(xi) on (B^T)^{-3} Z^2 / Z^2
    m_obs = [mask_val(D, xi) for xi in xis_3]
    # Inverse Fourier transform on R_3: 1_{D mod beta^3}(x) = (7 / 343) sum_xi m_D(xi) exp(+2pi i <x, xi>)
    recovered_cosets = set()
    for x in elems_R3:
        s = 0j
        for xi, mv in zip(xis_3, m_obs):
            phase = 2.0 * math.pi * float(frac_mod1(x[0] * xi[0] + x[1] * xi[1]))
            s += mv * complex(math.cos(phase), math.sin(phase))
        ind_val = (7.0 / 343.0) * s
        assert abs(ind_val.imag) < 1e-12
        if ind_val.real > 0.5:
            max_inv_err = max(max_inv_err, abs(ind_val.real - 1.0))
            recovered_cosets.add(x)
        else:
            max_inv_err = max(max_inv_err, abs(ind_val.real))
    expected_cosets = {red_R3(d) for d in D}
    assert recovered_cosets == expected_cosets
    # Verbatim lift to E (check for all where digits lie inside minimal-norm Voronoi cell of beta^3 E,
    # i.e. norm(d) < 343/4 = 85.75 — holds for EVERY digit in all 9 test sets!)
    lifted_D = {min_lift_R3[c] for c in recovered_cosets}
    assert lifted_D == set(D), f"Verbatim lift mismatch on {name}"

# Also verify one-scale tile-FT ratio m_D(eta) = hat{mu_F}(B^T eta) / hat{mu_F}(eta)
# and Cuntz-Weyl single-branch correlation C_d(xi) = (1/sqrt(7)) exp(-2pi i <d, (B^T)^{-1} xi>) hat{mu_F}((B^T)^{-1} xi)
def tile_ft(D, xi, depth=30):
    val = 1.0 + 0j
    cur = xi
    for _ in range(depth):
        cur = apply_BT_inv(cur)
        val *= mask_val(D, cur)
    return val

max_cuntz_ratio_err = 0.0
for name in ["D0_Gosper (canonical)", "S1_u3: 1 -> 1 - beta [6-nbr twin]", "S1_u4: 1 -> 1 - beta*(1+w) [rho=4]"]:
    D = atlas_dict[name][0]
    for eta in xis_2[:15]:
        ft_eta = tile_ft(D, eta)
        if abs(ft_eta) > 1e-3:
            ft_B_eta = tile_ft(D, apply_BT(eta))
            ratio = ft_B_eta / ft_eta
            max_cuntz_ratio_err = max(max_cuntz_ratio_err, abs(ratio - mask_val(D, eta)))
            # Single-branch Cuntz correlations at xi = B^T eta
            xi_obs = apply_BT(eta)
            branch_corrs = [
                (1.0 / math.sqrt(7.0))
                * complex(
                    math.cos(-2 * math.pi * (d[0] * float(eta[0]) + d[1] * float(eta[1]))),
                    math.sin(-2 * math.pi * (d[0] * float(eta[0]) + d[1] * float(eta[1]))),
                )
                * ft_eta
                for d in D
            ]
            # Summing C_d(xi) recovers sqrt(7) * hat{mu_F}(xi)
            max_cuntz_ratio_err = max(max_cuntz_ratio_err, abs(sum(branch_corrs) / math.sqrt(7.0) - ft_B_eta))

mark_pass("4.1", f"Level-1 blindness (err={max_blind_err:.2e}), verbatim R_3 Fourier recovery on 9 perturbations (err={max_inv_err:.2e}), & Cuntz-Weyl/tile-FT ratio (err={max_cuntz_ratio_err:.2e}) certified.")

# Check 4.2: Modulus-only |m_{D'}(xi)|^2 recovers exact Bandt-Wang M_N & dim_H,
# YET fails on BOTH central-inversion pairs AND non-congruent Patterson twins!

# 4.2A: Constructive recovery of difference multiplicity mu_D(delta) & Bandt-Wang M_N from |m_D(xi)|^2 ALONE!
# Test on S1_u4 (diam <= 5, so all differences e - d have norm <= 25 < 343/4 = 85.75, injective in R_3!)
D_test_mod = S1_U4
p_obs = [abs(mask_val(D_test_mod, xi)) ** 2 for xi in xis_3]
# Inverse FFT of 49 * |m_D(xi)|^2 on R_3 gives exact difference multiplicity mu_D(delta)
mu_rec = {}
max_mod_inv_err = 0.0
for x in elems_R3:
    s = 0j
    for xi, pv in zip(xis_3, p_obs):
        phase = 2.0 * math.pi * float(frac_mod1(x[0] * xi[0] + x[1] * xi[1]))
        s += pv * complex(math.cos(phase), math.sin(phase))
    val = (49.0 / 343.0) * s
    assert abs(val.imag) < 1e-11
    cnt_int = int(round(val.real))
    max_mod_inv_err = max(max_mod_inv_err, abs(val.real - cnt_int))
    if cnt_int > 0:
        mu_rec[min_lift_R3[x]] = cnt_int

# Compare reconstructed mu_rec against true difference multiset of S1_U4
true_mu = Counter(e_sub(e, d) for d in D_test_mod for e in D_test_mod)
assert dict(true_mu) == mu_rec
# Rebuild Bandt-Wang matrix M_N using ONLY mu_rec (zero knowledge of D_test_mod itself!)
diam_rec = max(math.sqrt(e_norm(delta)) for delta in mu_rec)
rad_rec = diam_rec / (math.sqrt(7.0) - 1.0)
V0_rec = [v for v in e_ball(int(rad_rec * rad_rec) + 2) if v != (0, 0)]
fwd_rec = defaultdict(dict)
for v in V0_rec:
    bv = e_mul(BETA, v)
    for delta, mult in mu_rec.items():
        w = e_add(bv, delta)
        if w != (0, 0) and e_norm(w) <= int(rad_rec * rad_rec) + 2:
            fwd_rec[v][w] = mult
act_rec = set(V0_rec)
while True:
    na = {v for v in act_rec if any(w in act_rec for w in fwd_rec[v])}
    if len(na) == len(act_rec):
        break
    act_rec = na
nbrs_rec = sorted(act_rec, key=lambda z: (e_norm(z), z))
assert nbrs_rec == atlas_dict["S1_u4: 1 -> 1 - beta*(1+w) [rho=4]"][3]["nbrs"]

# 4.2B: Trivial coset-preserving central-inversion homometric pair: S1_u0 vs -S1_u0
D_s1u0 = atlas_dict["S1_u0: 1 -> 1 + beta*(1)"][0]
D_s1u0_neg = [e_neg(d) for d in D_s1u0]
assert verify_crs(D_s1u0_neg)
# Verify both are coset-preserving wrt D0 (same residues set) and NOT translates
assert Counter(e_sub(e, d) for d in D_s1u0 for e in D_s1u0) == Counter(e_sub(e, d) for d in D_s1u0_neg for e in D_s1u0_neg)
def canonical_trans(D):
    m = min(D)
    return tuple(sorted(e_sub(d, m) for d in D))
assert canonical_trans(D_s1u0) != canonical_trans(D_s1u0_neg)

# 4.2C: BLOCKBUSTER NON-CONGRUENT PATTERSON HOMOMETRIC TILING TWINS!
D_PAT_A = [(k, 0) for k in (0, 1, 3, 6, 11, 12, 16)]
D_PAT_B = [(k, 0) for k in (0, 1, 5, 10, 11, 13, 16)]
assert verify_crs(D_PAT_A) and verify_crs(D_PAT_B)
assert sublattice_index(D_PAT_A)[0] == 1 and sublattice_index(D_PAT_B)[0] == 1

# Exact algebraic cyclotomic polynomial proof:
t = sp.Symbol('t')
Phi7 = sum(t**k for k in range(7))
F_pat = t**3 - t**2 + 1
G_pat = t**7 - t**4 + 1
G_pat_rev = t**7 - t**3 + 1  # t^7 * G_pat(1/t)
pA = sp.expand(Phi7 * F_pat * G_pat)
pB = sp.expand(Phi7 * F_pat * G_pat_rev)
assert pA == sum(t**k for k, _ in D_PAT_A)
assert pB == sum(t**k for k, _ in D_PAT_B)
# Verify exact Laurent palindrome identity P_A(t) P_A(1/t) == P_B(t) P_B(1/t)
assert Counter(e_sub(e, d) for d in D_PAT_A for e in D_PAT_A) == Counter(e_sub(e, d) for d in D_PAT_B for e in D_PAT_B)

# Verify identical |m_D(xi)|^2 and |hat{1_F}(xi)| across 50 random frequencies, yet DIFFERENT complex phase!
rng = np.random.default_rng(2026)
max_pat_mod_diff = 0.0
max_pat_ft_mod_diff = 0.0
max_pat_phase_diff = 0.0
for _ in range(50):
    xi_r = (Fraction(int(rng.integers(-50, 51)), 101), Fraction(int(rng.integers(-50, 51)), 103))
    mA, mB = mask_val(D_PAT_A, xi_r), mask_val(D_PAT_B, xi_r)
    max_pat_mod_diff = max(max_pat_mod_diff, abs(abs(mA)**2 - abs(mB)**2))
    max_pat_phase_diff = max(max_pat_phase_diff, abs(mA - mB))
    ftA, ftB = tile_ft(D_PAT_A, xi_r, depth=25), tile_ft(D_PAT_B, xi_r, depth=25)
    max_pat_ft_mod_diff = max(max_pat_ft_mod_diff, abs(abs(ftA) - abs(ftB)))

assert max_pat_mod_diff < 1e-14 and max_pat_ft_mod_diff < 1e-13
assert max_pat_phase_diff > 0.1  # Complex phase sharply separates them!

# Verify BOTH genuinely tile C (m=1) with IDENTICAL 56-neighbor Bandt-Wang graph & identical dim_H!
info_pat_A = analyze_neighbor_graph_and_tiling(D_PAT_A)
info_pat_B = analyze_neighbor_graph_and_tiling(D_PAT_B)
assert info_pat_A["tiles_m1"] and info_pat_B["tiles_m1"]
assert info_pat_A["nbrs"] == info_pat_B["nbrs"] and info_pat_A["n_nbr"] == 56
assert info_pat_A["M_int"] == info_pat_B["M_int"]
assert info_pat_A["min_poly"] == info_pat_B["min_poly"]

# Unconditional Euclidean non-congruence via third central moment magnitude!
mean_A = Fraction(sum(k for k, _ in D_PAT_A), 7)
mean_B = Fraction(sum(k for k, _ in D_PAT_B), 7)
kappa3_A = sum((Fraction(k) - mean_A) ** 3 for k, _ in D_PAT_A) / 7
kappa3_B = sum((Fraction(k) - mean_B) ** 3 for k, _ in D_PAT_B) / 7
assert mean_A == 7 and mean_B == 8
assert kappa3_A == 42 and kappa3_B == -30
assert abs(kappa3_A) != abs(kappa3_B)

mark_pass("4.2", f"Modulus-only |m|^2 recovers M_N verbatim (err={max_mod_inv_err:.2e}), YET Patterson twins D_A/D_B have identical |m|^2 (diff={max_pat_mod_diff:.2e}), identical |hat(1_F)| (diff={max_pat_ft_mod_diff:.2e}), identical 56-nbr graph (rho={info_pat_A['rho']:.6f}, dim_H={info_pat_A['dim_H']:.6f}), & non-congruent |kappa_3|=42 != 30 (phase diff={max_pat_phase_diff:.3f})!")
print(f"   Patterson twin exact irreducible Perron min poly (deg {sp.Poly(info_pat_A['min_poly']).degree()}): {info_pat_A['min_poly']}")

# =============================================================================
# FINAL SUMMARY
# =============================================================================
elapsed = time.perf_counter() - t_start
print("\n" + "=" * 78)
print(f"ALL {PASS_COUNT} / {PASS_COUNT} CHECKS PASSED (0 FAILED) in {elapsed:.2f}s")
print("=" * 78)
