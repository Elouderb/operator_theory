"""
Verification Script for Ethan Louderback's Quadruple-Fusion Number System:
p-adic (A_beta) + base-beta + matched Eisenstein fractal tile T_beta +
infinity = -infinity projective wheel P^1(A_beta) across all scales beta^k.

Strict 4-thread CPU cap enforced via environment variables.
Zero failures required across all four research fronts.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
import random
from collections import Counter, deque
from fractions import Fraction

import numpy as np
import sympy as sp
import mpmath as mp

t_start_global = time.perf_counter()

# ============================================================================
# Eisenstein integer arithmetic helpers: z = (a, b) represents a + b*omega
# where omega^2 + omega + 1 = 0, norm(a, b) = a^2 - a*b + b^2
# ============================================================================

def e_add(z1, z2):
    return (z1[0] + z2[0], z1[1] + z2[1])

def e_sub(z1, z2):
    return (z1[0] - z2[0], z1[1] - z2[1])

def e_neg(z):
    return (-z[0], -z[1])

def e_mul(z1, z2):
    a, b = z1
    c, d = z2
    return (a * c - b * d, a * d + b * c - b * d)

def e_conj(z):
    return (z[0] - z[1], -z[1])

def e_norm(z):
    return z[0] * z[0] - z[0] * z[1] + z[1] * z[1]

def e_pow(z, n):
    res = (1, 0)
    base = z
    while n > 0:
        if n & 1:
            res = e_mul(res, base)
        base = e_mul(base, base)
        n >>= 1
    return res

def e_sum(seq):
    acc = (0, 0)
    for z in seq:
        acc = e_add(acc, z)
    return acc

def e_div_exact(z, w):
    nw = e_norm(w)
    num = e_mul(z, e_conj(w))
    assert num[0] % nw == 0 and num[1] % nw == 0, f"Non-exact division {z}/{w}"
    return (num[0] // nw, num[1] // nw)

def e_to_complex(z):
    return complex(z[0] - 0.5 * z[1], 0.5 * math.sqrt(3.0) * z[1])

def e_to_mp(z):
    w = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    return mp.mpf(z[0]) + mp.mpf(z[1]) * w

def hensel_omega_mod_7k(k, root_mod7=4):
    """Exact Hensel-Newton lift of root of x^2 + x + 1 = 0 in Z/7^k Z."""
    r = root_mod7 % 7
    prec = 1
    while prec < k:
        new_prec = min(2 * prec, k)
        mod = 7 ** new_prec
        f = (r * r + r + 1) % mod
        df = (2 * r + 1) % mod
        inv_df = pow(df, -1, mod)
        r = (r - f * inv_df) % mod
        prec = new_prec
    mod = 7 ** k
    assert (r * r + r + 1) % mod == 0
    return r

# ============================================================================
# Exact Finite Quotient Ring R_k = Z[omega] / (beta^k) via 2x2 HNF
# ============================================================================

class EisensteinQuotient:
    """
    Exact finite quotient ring R_k = Z[omega] / (beta^k) for a prime beta in Z[omega].
    Uses exact Hermite Normal Form of the ideal lattice (beta^k) to give
    unique canonical representatives (a, b) with 0 <= a < d, 0 <= b < m.
    """
    def __init__(self, beta, k):
        self.beta = beta
        self.k = k
        self.bk = e_pow(beta, k)
        v1 = self.bk
        v2 = e_mul((0, 1), self.bk)
        a1, b1 = v1
        a2, b2 = v2
        g, u, v = self._egcd(b1, b2)
        m = abs(g)
        sign = 1 if g > 0 else -1
        s = sign * (u * a1 + v * a2)
        d = abs((-b2 // g) * a1 + (b1 // g) * a2)
        assert d * m == e_norm(self.bk), f"HNF det mismatch: {d*m} != {e_norm(self.bk)}"
        s %= d
        self.d = d
        self.m = m
        self.s = s
        self.size = d * m

    @staticmethod
    def _egcd(a, b):
        old_r, r = a, b
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r != 0:
            q = old_r // r
            old_r, r = r, old_r - q * r
            old_s, s = s, old_s - q * s
            old_t, t = t, old_t - q * t
        return old_r, old_s, old_t

    def red(self, z):
        a, b = z
        q_b, b_new = divmod(b, self.m)
        a_new = (a - q_b * self.s) % self.d
        return (a_new, b_new)

    def add(self, x, y):
        return self.red((x[0] + y[0], x[1] + y[1]))

    def sub(self, x, y):
        return self.red((x[0] - y[0], x[1] - y[1]))

    def neg(self, x):
        return self.red((-x[0], -x[1]))

    def mul(self, x, y):
        return self.red(e_mul(x, y))

    def is_unit(self, x):
        x = self.red(x)
        return math.gcd(e_norm(x), e_norm(self.beta)) == 1

    def inv(self, x):
        x = self.red(x)
        nx = e_norm(x)
        inv_nx = pow(nx, -1, self.size)
        cx = e_conj(x)
        res = self.red((cx[0] * inv_nx, cx[1] * inv_nx))
        assert self.mul(x, res) == (1, 0)
        return res

    def elements(self):
        return [(a, b) for b in range(self.m) for a in range(self.d)]

    def maximal_ideal_elements(self):
        return [x for x in self.elements() if not self.is_unit(x)]


class ProjectiveLineRing:
    """
    Exact projective line P^1(R_k) with homogeneous addition:
      [u1:v1] +_{mu, lam} [u2:v2] = [u1*v2 + v1*u2 + mu*u1*u2 : v1*v2 - lam*u1*u2]
    """
    def __init__(self, ring: EisensteinQuotient, mu=(0, 0), lam=(1, 0)):
        self.R = ring
        self.mu = ring.red(mu)
        self.lam = ring.red(lam)
        self.zero = ((0, 0), (1, 0))
        self.inf = ((1, 0), (0, 0))

    def canon(self, u, v):
        u = self.R.red(u)
        v = self.R.red(v)
        if self.R.is_unit(v):
            iv = self.R.inv(v)
            return (self.R.mul(u, iv), (1, 0))
        elif self.R.is_unit(u):
            iu = self.R.inv(u)
            return ((1, 0), self.R.mul(v, iu))
        else:
            return None

    def elements(self):
        pts = [(a, (1, 0)) for a in self.R.elements()]
        pts += [((1, 0), b) for b in self.R.maximal_ideal_elements()]
        return pts

    def det_norm(self, pt):
        u, v = pt
        t1 = self.R.mul(v, v)
        t2 = self.R.mul(self.mu, self.R.mul(u, v))
        t3 = self.R.mul(self.lam, self.R.mul(u, u))
        return self.R.add(self.R.add(t1, t2), t3)

    def add(self, p1, p2):
        u1, v1 = p1
        u2, v2 = p2
        u1u2 = self.R.mul(u1, u2)
        u_new = self.R.add(
            self.R.add(self.R.mul(u1, v2), self.R.mul(v1, u2)),
            self.R.mul(self.mu, u1u2)
        )
        v_new = self.R.sub(self.R.mul(v1, v2), self.R.mul(self.lam, u1u2))
        return self.canon(u_new, v_new)

    def scale_mul(self, c, p):
        return self.canon(self.R.mul(c, p[0]), p[1])

    def neg(self, p):
        u, v = p
        return self.canon(self.R.neg(u), self.R.add(v, self.R.mul(self.mu, u)))

    def order_of(self, p, max_ord=None):
        cur = self.zero
        n = 0
        limit = max_ord if max_ord is not None else 2000
        while n <= limit:
            cur = self.add(cur, p)
            n += 1
            if cur is None:
                return None
            if cur == self.zero:
                return n
        raise RuntimeError("Order exceeded limit")

    def order_spectrum(self):
        pts = self.elements()
        spec = Counter()
        for p in pts:
            spec[self.order_of(p, max_ord=len(pts) + 2)] += 1
        return dict(sorted(spec.items()))


def abelian_invariant_factors_from_spectrum(order_spec):
    """Uniquely determines invariant factors of a finite abelian group from its exact order spectrum."""
    N = sum(order_spec.values())
    temp = N
    primes = []
    d = 2
    while d * d <= temp:
        if temp % d == 0:
            primes.append(d)
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        primes.append(temp)

    p_parts = {}
    for p in primes:
        j = 1
        prev_log = 0
        counts_ge = []
        while True:
            cnt = sum(c for o, c in order_spec.items() if (p ** j) % o == 0)
            e_j = round(math.log(cnt, p))
            assert p ** e_j == cnt, f"Not a p-power count {cnt} for p={p}"
            diff = e_j - prev_log
            if diff == 0:
                break
            counts_ge.append(diff)
            prev_log = e_j
            j += 1
        max_rank = counts_ge[0] if counts_ge else 0
        part = []
        for r in range(max_rank):
            a_r = sum(1 for c in counts_ge if c > r)
            part.append(p ** a_r)
        p_parts[p] = part

    max_len = max((len(v) for v in p_parts.values()), default=0)
    inv_factors = []
    for i in range(max_len):
        fac = 1
        for p, part in p_parts.items():
            if i < len(part):
                fac *= part[i]
        inv_factors.append(fac)
    prod_check = 1
    for f in inv_factors:
        prod_check *= f
    assert prod_check == N
    return inv_factors


def check_group_axioms_exhaustive(P1: ProjectiveLineRing, sample_triples=None):
    pts = P1.elements()
    N = len(pts)
    pt_set = set(pts)
    for p in pts:
        assert P1.R.is_unit(P1.det_norm(p)), f"Pole detected at {p}"
    for p in pts:
        assert P1.add(p, P1.zero) == p
        assert P1.add(P1.zero, p) == p
        np_ = P1.neg(p)
        assert P1.add(p, np_) == P1.zero
    if N <= 400:
        for i, p1 in enumerate(pts):
            for j in range(i, N):
                p2 = pts[j]
                s1 = P1.add(p1, p2)
                s2 = P1.add(p2, p1)
                assert s1 is not None and s1 in pt_set and s1 == s2
    if sample_triples is None:
        for a in pts:
            for b in pts:
                ab = P1.add(a, b)
                for c in pts:
                    assert P1.add(ab, c) == P1.add(a, P1.add(b, c))
    else:
        rng = random.Random(20261221)
        for _ in range(sample_triples):
            a = rng.choice(pts)
            b = rng.choice(pts)
            c = rng.choice(pts)
            assert P1.add(P1.add(a, b), c) == P1.add(a, P1.add(b, c))
    return N


checks_passed = 0
checks_total = 0

def record_check(name, ok, detail=""):
    global checks_passed, checks_total
    checks_total += 1
    status = "PASS" if ok else "FAIL"
    if ok:
        checks_passed += 1
    print(f"[{status}] {name}: {detail}")
    if not ok:
        raise AssertionError(f"Check failed: {name} -- {detail}")


# ============================================================================
# FRONT 1: Exact All-Scale Projective Tower Across All 4 Matched-Tile Regimes
# ============================================================================

print("=" * 78)
print("FRONT 1: EXACT ALL-SCALE PROJECTIVE TOWER ACROSS ALL 4 MATCHED-TILE REGIMES")
print("=" * 78)

# --- Check 1.1: Split Gosper (beta = 2 + 3*omega, N = 7, A_beta = Z_7) ---
beta_gosp = (2, 3)
assert e_norm(beta_gosp) == 7

gosp_results = {}
for k in (1, 2, 3):
    Rk = EisensteinQuotient(beta_gosp, k)
    P1 = ProjectiveLineRing(Rk, mu=(0, 0), lam=(1, 0))
    N_exp = 8 * (7 ** (k - 1))
    N_got = check_group_axioms_exhaustive(
        P1, sample_triples=None if k <= 2 else 50000
    )
    assert N_got == N_exp
    spec = P1.order_spectrum()
    inv_fac = abelian_invariant_factors_from_spectrum(spec)
    assert inv_fac == [N_exp], f"Expected cyclic C_{N_exp}, got {inv_fac}"

    # Verify exact Hilbert-90 isomorphism Psi_1: P^1(R_k) -> (Z/7^k Z)[i]^{(1)}
    mod = 7 ** k
    w7_k = hensel_omega_mod_7k(k, root_mod7=4)
    # Check beta = 2 + 3*w7_k is divisible by 7 (exact uniformizer of Z_7!)
    assert (2 + 3 * w7_k) % 7 == 0 and pow(2 + 3 * w7_k, k, mod) == 0

    def psi_ring(z):
        return (z[0] + z[1] * w7_k) % mod

    def hilbert90(pt):
        u = psi_ring(pt[0])
        v = psi_ring(pt[1])
        den = (v * v + u * u) % mod
        assert math.gcd(den, 7) == 1
        iden = pow(den, -1, mod)
        re = ((v * v - u * u) * iden) % mod
        im = ((2 * u * v) * iden) % mod
        assert (re * re + im * im) % mod == 1
        return (re, im)

    def gi_mul(z1, z2):
        return ((z1[0] * z2[0] - z1[1] * z2[1]) % mod,
                (z1[0] * z2[1] + z1[1] * z2[0]) % mod)

    pts = P1.elements()
    imgs = [hilbert90(p) for p in pts]
    assert len(set(imgs)) == N_exp, "Hilbert-90 not injective!"
    assert hilbert90(P1.zero) == (1, 0)
    assert hilbert90(P1.inf) == (mod - 1, 0)
    img_map = dict(zip(pts, imgs))
    for p1 in pts:
        h1 = img_map[p1]
        for p2 in pts:
            assert img_map[P1.add(p1, p2)] == gi_mul(h1, img_map[p2])

    # Check universal generator g = [2 : 1]
    gen_pt = P1.canon((2, 0), (1, 0))
    gen_ord = P1.order_of(gen_pt, max_ord=N_exp + 2)
    assert gen_ord == N_exp, f"Expected [2:1] to generate C_{N_exp}, got ord={gen_ord}"
    gosp_results[k] = (N_exp, inv_fac, gen_ord)

# Hensel-verify mod beta^40 (via Z/7^40 Z) pole-freeness, Hilbert-90, and universal generator g=[2:1]
mod40 = 7 ** 40
w7_40 = hensel_omega_mod_7k(40, root_mod7=4)
assert (2 + 3 * w7_40) % 7 == 0 and (2 + 3 * w7_40) % 49 != 0
rng40 = random.Random(7040)
def h40(uu, vv):
    den = (vv * vv + uu * uu) % mod40
    id_ = pow(den, -1, mod40)
    return (((vv * vv - uu * uu) * id_) % mod40, ((2 * uu * vv) * id_) % mod40)

def gi40_mul(z1, z2):
    return ((z1[0] * z2[0] - z1[1] * z2[1]) % mod40,
            (z1[0] * z2[1] + z1[1] * z2[0]) % mod40)

def gi40_pow(z, n):
    res = (1, 0)
    base = z
    while n > 0:
        if n & 1:
            res = gi40_mul(res, base)
        base = gi40_mul(base, base)
        n >>= 1
    return res

# Prove [2:1] is a UNIVERSAL topological generator for ALL k >= 1:
# Psi_1([2:1]) has order 8 mod 7, and Psi_1([2:1])^8 = 1 + 7*c*i with c != 0 mod 7!
h_gen = h40(2, 1)
h_gen8 = gi40_pow(h_gen, 8)
assert h_gen8[0] % 7 == 1 and h_gen8[1] % 7 == 0
assert h_gen8[1] % 49 != 0, "Expected [2:1]^8 to have exact 7-adic valuation 1!"

for _ in range(500):
    u = rng40.randrange(mod40)
    v = rng40.randrange(mod40)
    if u % 7 == 0 and v % 7 == 0:
        v = (v + 1) % mod40
    assert (v * v + u * u) % 7 != 0
    s = rng40.randrange(mod40)
    t = rng40.randrange(mod40)
    if s % 7 == 0 and t % 7 == 0:
        t = (t + 1) % mod40
    u3 = (u * t + v * s) % mod40
    v3 = (v * t - u * s) % mod40
    assert h40(u3, v3) == gi40_mul(h40(u, v), h40(s, t))

record_check(
    "Check 1.1 (Split Gosper Tower & Hilbert-90)",
    True,
    f"k=1..3 exact C_8, C_56, C_392; universal topological generator g=[2:1] (v_7(Im(Psi(g)^8))=1); Hilbert-90 exhaustive on 64+3136+153664 pairs + 500 pairs mod beta^40"
)


# --- Check 1.2: Split Dragon Tower, Exact Algebraic Isomorphism, & [NULL] Topological Conjugacy ---
beta_sdrag = (-2, 1)
assert e_norm(beta_sdrag) == 7
assert e_conj(beta_gosp) == e_mul((0, 1), beta_sdrag)

for k in (1, 2, 3):
    Rk_g = EisensteinQuotient(beta_gosp, k)
    Rk_d = EisensteinQuotient(beta_sdrag, k)
    P1_g = ProjectiveLineRing(Rk_g, mu=(0, 0), lam=(1, 0))
    P1_d = ProjectiveLineRing(Rk_d, mu=(0, 0), lam=(1, 0))
    N_exp = 8 * (7 ** (k - 1))
    assert check_group_axioms_exhaustive(P1_d, sample_triples=None if k == 1 else 20000) == N_exp
    inv_d = abelian_invariant_factors_from_spectrum(P1_d.order_spectrum())
    assert inv_d == [N_exp]
    pts_g = P1_g.elements()
    iso = {p: P1_d.canon(e_conj(p[0]), e_conj(p[1])) for p in pts_g}
    assert len(set(iso.values())) == N_exp
    if k <= 2:
        for p1 in pts_g:
            for p2 in pts_g:
                assert iso[P1_g.add(p1, p2)] == P1_d.add(iso[p1], iso[p2])
    else:
        rng = random.Random(1234)
        for _ in range(5000):
            p1, p2 = rng.choice(pts_g), rng.choice(pts_g)
            assert iso[P1_g.add(p1, p2)] == P1_d.add(iso[p1], iso[p2])

def bandt_wang_exact(beta, digits):
    abs_b = abs(e_to_complex(beta))
    max_diff = max(abs(e_to_complex(e_sub(d1, d2))) for d1 in digits for d2 in digits)
    B = max_diff / (abs_b - 1.0) + 1e-9
    rad = int(math.ceil(2.0 * B / math.sqrt(3.0))) + 2
    V = set()
    for a in range(-rad, rad + 1):
        for b in range(-rad, rad + 1):
            if (a, b) != (0, 0) and abs(e_to_complex((a, b))) <= B:
                V.add((a, b))
    diff_counts = Counter()
    for d1 in digits:
        for d2 in digits:
            diff_counts[e_sub(d2, d1)] += 1
    while True:
        adj = {}
        for v in V:
            bv = e_mul(beta, v)
            outs = {}
            for dd, mult in diff_counts.items():
                v2 = e_add(bv, dd)
                if v2 in V:
                    outs[v2] = outs.get(v2, 0) + mult
            if outs:
                adj[v] = outs
        new_V = set(adj.keys())
        if len(new_V) == len(V):
            break
        V = new_V
    nodes = sorted(V)
    idx = {v: i for i, v in enumerate(nodes)}
    M = sp.zeros(len(nodes), len(nodes))
    for v, outs in adj.items():
        for v2, mult in outs.items():
            M[idx[v], idx[v2]] = mult
    cp = sp.factor(M.charpoly(sp.Symbol('x')).as_expr())
    M_np = np.array(M.tolist(), dtype=float)
    rho = max(abs(np.linalg.eigvals(M_np)))
    dim_H = math.log(rho) / math.log(abs_b)
    return nodes, M, cp, rho, dim_H

D_gosp = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
D_sdrag = [(i, 0) for i in range(7)]

N_gosp, M_gosp, cp_gosp, rho_gosp, dim_gosp = bandt_wang_exact(beta_gosp, D_gosp)
N_sdrag, M_sdrag, cp_sdrag, rho_sdrag, dim_sdrag = bandt_wang_exact(beta_sdrag, D_sdrag)
assert len(N_gosp) == 6 and abs(rho_gosp - 3.0) < 1e-12
assert len(N_sdrag) == 10 and abs(dim_gosp - 2 * math.log(3) / math.log(7)) < 1e-12
x_sym = sp.Symbol('x')
assert sp.rem(cp_sdrag, x_sym**3 - 4*x_sym**2 - 2*x_sym - 7) == 0

# Explicit [NULL] Discontinuity Witness for the Algebraically Induced Borel Map Theta
gosp_edges = {}
for v in N_gosp:
    gosp_edges[v] = []
    for d in D_gosp:
        for e in D_gosp:
            v2 = e_add(e_mul(beta_gosp, v), e_sub(d, e))
            if v2 in N_gosp:
                gosp_edges[v].append((d, e, v2))

# Find shortest purely periodic cycle v_1 -> v_2 -> ... -> v_1 starting at v_1 = d0 - e0
collision_witness = None
for d0 in D_gosp:
    for e0 in D_gosp:
        if d0 == e0:
            continue
        v1 = e_sub(d0, e0)
        if v1 not in N_gosp:
            continue
        # BFS for shortest non-empty path from v1 back to v1
        q_cyc = deque([(v1, [])])
        visited_cyc = set()
        while q_cyc:
            cur_v, path = q_cyc.popleft()
            if len(path) >= 6:
                continue
            for d_step, e_step, nxt_v in gosp_edges[cur_v]:
                new_path = path + [(d_step, e_step)]
                if nxt_v == v1:
                    collision_witness = ((d0, e0), new_path)
                    break
                if nxt_v not in visited_cyc:
                    visited_cyc.add(nxt_v)
                    q_cyc.append((nxt_v, new_path))
            if collision_witness:
                break
        if collision_witness:
            break
    if collision_witness:
        break

assert collision_witness is not None
(d0, e0), cyc = collision_witness
L_cyc = len(cyc)
# Verify exact algebraic identity in Z[omega]:
# (d0 - e0)*(beta^L - 1) + sum_{r=0}^{L-1} (d_{r+1} - e_{r+1}) * beta^{L - 1 - r} == 0
bL_m1 = e_sub(e_pow(beta_gosp, L_cyc), (1, 0))
lhs_alg = e_add(
    e_mul(e_sub(d0, e0), bL_m1),
    e_sum(e_mul(e_sub(cyc[r][0], cyc[r][1]), e_pow(beta_gosp, L_cyc - 1 - r)) for r in range(L_cyc))
)
assert lhs_alg == (0, 0), f"Exact Z[omega] Gosper collision identity failed: {lhs_alg}"

w_sym = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
def e_sym(z):
    return z[0] + z[1] * w_sym

bg_s = e_sym(beta_gosp)
pi_x = e_sym(d0) / bg_s + sum(e_sym(cyc[r][0]) * bg_s**(L_cyc - 1 - r) for r in range(L_cyc)) / (bg_s * (bg_s**L_cyc - 1))
pi_y = e_sym(e0) / bg_s + sum(e_sym(cyc[r][1]) * bg_s**(L_cyc - 1 - r) for r in range(L_cyc)) / (bg_s * (bg_s**L_cyc - 1))
assert sp.simplify(sp.together(pi_x - pi_y)) == 0

sx_cyc = e_sum(e_mul(cyc[r][0], e_pow(beta_gosp, r)) for r in range(L_cyc))
sy_cyc = e_sum(e_mul(cyc[r][1], e_pow(beta_gosp, r)) for r in range(L_cyc))
x_num = e_sub(e_mul(d0, bL_m1), e_mul(beta_gosp, sx_cyc))
y_num = e_sub(e_mul(e0, bL_m1), e_mul(beta_gosp, sy_cyc))
assert x_num != y_num

def expand_sdrag_rational(num_e, den_e, n_digits=60):
    def mod_beta_sd(z):
        return (z[0] + 2 * z[1]) % 7
    assert mod_beta_sd(den_e) != 0, f"Denominator divisible by beta_sdrag: {den_e}"
    inv_den7 = pow(mod_beta_sd(den_e), -1, 7)
    cur = num_e
    digits = []
    for _ in range(n_digits):
        d = (mod_beta_sd(cur) * inv_den7) % 7
        digits.append(d)
        cur = e_div_exact(e_sub(cur, e_mul((d, 0), den_e)), beta_sdrag)
    return digits

ix_digits = expand_sdrag_rational(e_conj(x_num), e_conj(bL_m1), 60)
iy_digits = expand_sdrag_rational(e_conj(y_num), e_conj(bL_m1), 60)
bd_c = e_to_complex(beta_sdrag)
pi_drag_ix = sum(d * (bd_c ** (-(j + 1))) for j, d in enumerate(ix_digits))
pi_drag_iy = sum(d * (bd_c ** (-(j + 1))) for j, d in enumerate(iy_digits))
sep_drag = abs(pi_drag_ix - pi_drag_iy)
assert sep_drag > 0.1

record_check(
    "Check 1.2 (Split Dragon Iso & [NULL] Topological Conjugacy)",
    True,
    f"P^1(A_sdrag) ~= P^1(A_gosp) (C_8, C_56, C_392 via z->conj(z)); BW nbrs 6 vs 10; dim_H {dim_gosp:.6f} vs {dim_sdrag:.6f}; [NULL] Theta tear sep={sep_drag:.6f} on exact Gosper collision (d0={d0},e0={e0},cyc={cyc})"
)


# --- Check 1.3: Ramified Dragon Tower (beta = -1 + omega, N = 3, A_beta = Z_3[sqrt(-3)]) ---
beta_rdrag = (-1, 1)
assert e_norm(beta_rdrag) == 3
assert e_mul(beta_rdrag, beta_rdrag) == (0, -3)

rdrag_summary = []
for k in (1, 2, 3, 4, 5):
    Rk = EisensteinQuotient(beta_rdrag, k)
    P1 = ProjectiveLineRing(Rk, mu=(0, 0), lam=(1, 0))
    N_exp = 4 * (3 ** (k - 1))
    N_got = check_group_axioms_exhaustive(
        P1, sample_triples=None if k <= 2 else 30000
    )
    assert N_got == N_exp
    spec = P1.order_spectrum()
    inv_fac = abelian_invariant_factors_from_spectrum(spec)
    f1 = 4 * (3 ** (k // 2))
    f2 = 3 ** ((k - 1) // 2)
    expected_inv = [f1] if f2 == 1 else [f1, f2]
    assert inv_fac == expected_inv, f"k={k}: expected {expected_inv}, got {inv_fac}"
    rdrag_summary.append((k, N_exp, inv_fac, spec))

R40_rd = EisensteinQuotient(beta_rdrag, 40)
rng_rd = random.Random(3040)
for _ in range(500):
    u = (rng_rd.randrange(R40_rd.d), rng_rd.randrange(R40_rd.m))
    v = (rng_rd.randrange(R40_rd.d), rng_rd.randrange(R40_rd.m))
    if not R40_rd.is_unit(u) and not R40_rd.is_unit(v):
        v = R40_rd.add(v, (1, 0))
    det = R40_rd.add(R40_rd.mul(v, v), R40_rd.mul(u, u))
    assert R40_rd.is_unit(det)

record_check(
    "Check 1.3 (Ramified Dragon Tower k=1..5 + mod pi^40)",
    True,
    "exact groups: " + ", ".join(f"k={k}:{'x'.join(f'C_{f}' for f in inv)} ({n})" for k, n, inv, _ in rdrag_summary)
)


# --- Check 1.4: Inert Sierpinski Tower (beta = -2, N = 4, A_beta = Z_2[omega]) ---
beta_sierp = (-2, 0)
assert e_norm(beta_sierp) == 4

R1_s = EisensteinQuotient(beta_sierp, 1)
P1_bare_s = ProjectiveLineRing(R1_s, mu=(0, 0), lam=(1, 0))
p11 = P1_bare_s.canon((1, 0), (1, 0))
assert not R1_s.is_unit(P1_bare_s.det_norm(p11))
assert P1_bare_s.add(p11, p11) is None

sierp_summary = []
for k in (1, 2, 3, 4):
    Rk = EisensteinQuotient(beta_sierp, k)
    P1 = ProjectiveLineRing(Rk, mu=(1, 0), lam=(0, 1))
    N_exp = 5 * (4 ** (k - 1))
    N_got = check_group_axioms_exhaustive(
        P1, sample_triples=None if k <= 2 else 30000
    )
    assert N_got == N_exp
    spec = P1.order_spectrum()
    inv_fac = abelian_invariant_factors_from_spectrum(spec)
    if k >= 2:
        t2 = P1.canon((-2, 0), (1, 0))
        assert t2 != P1.zero and P1.add(t2, t2) == P1.zero
    sierp_summary.append((k, N_exp, inv_fac, spec))

assert sierp_summary[0][2] == [5]
assert sierp_summary[1][2] == [10, 2]
assert sierp_summary[2][2] == [20, 2, 2]
assert sierp_summary[3][2] == [40, 4, 2]

R40_s = EisensteinQuotient(beta_sierp, 40)
rng_s = random.Random(2040)
for _ in range(500):
    u = (rng_s.randrange(R40_s.d), rng_s.randrange(R40_s.m))
    v = (rng_s.randrange(R40_s.d), rng_s.randrange(R40_s.m))
    if not R40_s.is_unit(u) and not R40_s.is_unit(v):
        v = R40_s.add(v, (1, 0))
    det = R40_s.add(R40_s.add(R40_s.mul(v, v), R40_s.mul(u, v)),
                    R40_s.mul((0, 1), R40_s.mul(u, u)))
    assert R40_s.is_unit(det)

record_check(
    "Check 1.4 (Inert Sierpinski Artin-Schreier Tower k=1..4 + [NULL] bare lam=1)",
    True,
    "bare lam=1 [NULL] pole at [1:1]; AS(1,w) exact groups: " +
    ", ".join(f"k={k}:{'x'.join(f'C_{f}' for f in inv)} ({n})" for k, n, inv, _ in sierp_summary)
)


# ============================================================================
# FRONT 2: Glued Fractal Projective Sphere, Measure-Preserving Involution J,
#          3-Axis Pole-Rotation Miracle, & Nonlinear Projective Carry Complexity
# ============================================================================

print("\n" + "=" * 78)
print("FRONT 2: GLUED FRACTAL SPHERE, INVOLUTION J, 3-AXIS CYCLING, & CARRY COMPLEXITY")
print("=" * 78)

# --- Check 2.1: Glued 7+1=8 Equal-Mass Sub-Tiles & Measure-Preserving Involution J ---
R1_g = EisensteinQuotient(beta_gosp, 1)
P1_1g = ProjectiveLineRing(R1_g, mu=(0, 0), lam=(1, 0))
digit_names = {
    (0, 0): "0", (1, 0): "+1", (-1, 0): "-1",
    (0, 1): "+w", (0, -1): "-w", (-1, -1): "+w^2", (1, 1): "-w^2"
}
tile_label = {P1_1g.inf: "inf"}
for d in D_gosp:
    tile_label[P1_1g.canon(d, (1, 0))] = digit_names[d]
assert len(tile_label) == 8

J_perm = {}
for p, lbl in tile_label.items():
    jp_alg = P1_1g.canon(R1_g.neg(p[1]), p[0])
    jp_add = P1_1g.add(p, P1_1g.inf)
    assert jp_alg == jp_add
    J_perm[lbl] = tile_label[jp_alg]

expected_J_perm = {
    "0": "inf", "inf": "0",
    "+1": "-1", "-1": "+1",
    "+w": "-w^2", "-w^2": "+w",
    "-w": "+w^2", "+w^2": "-w",
}
assert J_perm == expected_J_perm

for k in (2, 3):
    Rk = EisensteinQuotient(beta_gosp, k)
    P1k = ProjectiveLineRing(Rk, mu=(0, 0), lam=(1, 0))
    pts = P1k.elements()
    ball_counts = Counter()
    J_map = {}
    for p in pts:
        p_red1 = P1_1g.canon(p[0], p[1])
        ball_counts[tile_label[p_red1]] += 1
        jp = P1k.add(p, P1k.inf)
        assert jp == P1k.canon(Rk.neg(p[1]), p[0])
        J_map[p] = jp
    assert all(c == 7 ** (k - 1) for c in ball_counts.values()) and len(ball_counts) == 8
    for p in pts:
        assert J_map[J_map[p]] == p
    assert len(set(J_map.values())) == len(pts)

    mod = 7 ** k
    w7_k = hensel_omega_mod_7k(k, root_mod7=4)
    def v7(n):
        n %= mod
        if n == 0:
            return k
        c = 0
        while n % 7 == 0:
            n //= 7
            c += 1
        return c
    unit_pts = [p for p in pts if p[1] == (1, 0) and Rk.is_unit(p[0])]
    rng_u = random.Random(2100 + k)
    for _ in range(2000):
        p1, p2 = rng_u.choice(unit_pts), rng_u.choice(unit_pts)
        x1 = (p1[0][0] + p1[0][1] * w7_k) % mod
        x2 = (p2[0][0] + p2[0][1] * w7_k) % mod
        jx1 = (J_map[p1][0][0] + J_map[p1][0][1] * w7_k) % mod
        jx2 = (J_map[p2][0][0] + J_map[p2][0][1] * w7_k) % mod
        assert v7(jx1 - jx2) == v7(x1 - x2)

record_check(
    "Check 2.1 (Glued 7+1=8 Gosper Sphere & Measure-Preserving Involution J)",
    True,
    "exact 4-transposition J: 0<->inf, +1<->-1, +w<->-w^2, -w<->+w^2; equal mass 1/8 & ultrametric isometry verified on k=1,2,3 (8,56,392)"
)


# --- Check 2.2: Exact 3-Axis Pole-Rotation Theorem & Simultaneous 3-Axis Miracle ---
u1s, v1s, u2s, v2s, lams = sp.symbols("u1 v1 u2 v2 lam")
ws = sp.exp(2 * sp.pi * sp.I / 3)
lhs_u = sp.simplify(ws * (u1s * v2s + v1s * u2s))
lhs_v = sp.simplify(v1s * v2s - lams * u1s * u2s)
rhs_u = sp.simplify((ws * u1s) * v2s + v1s * (ws * u2s))
rhs_v = sp.simplify(v1s * v2s - (ws * lams) * (ws * u1s) * (ws * u2s))
assert sp.simplify(lhs_u - rhs_u) == 0 and sp.simplify(lhs_v - rhs_v) == 0

axes = [(1, 0), (0, 1), (-1, -1)]  # 1, omega, omega^2
axes_mod7 = sorted(((a[0] + 4 * a[1]) % 7) for a in axes)
qr_mod7 = sorted(set((x * x) % 7 for x in range(1, 7)))
assert axes_mod7 == [1, 2, 4] == qr_mod7
for neg_a in [(-1, 0), (0, -1), (1, 1)]:
    P1_bad = ProjectiveLineRing(R1_g, mu=(0, 0), lam=neg_a)
    poles = [p for p in P1_bad.elements() if not R1_g.is_unit(P1_bad.det_norm(p))]
    assert len(poles) == 2

for k in (1, 2, 3):
    Rk = EisensteinQuotient(beta_gosp, k)
    wheels = [ProjectiveLineRing(Rk, mu=(0, 0), lam=a) for a in axes]
    N_exp = 8 * (7 ** (k - 1))
    pts = wheels[0].elements()
    for W in wheels:
        for p in pts:
            assert Rk.is_unit(W.det_norm(p))
        inv_w = abelian_invariant_factors_from_spectrum(W.order_spectrum())
        assert inv_w == [N_exp]
    rng_ax = random.Random(2200 + k)
    pairs = [(p1, p2) for p1 in pts for p2 in pts] if k <= 2 else [
        (rng_ax.choice(pts), rng_ax.choice(pts)) for _ in range(10000)
    ]
    for i in range(3):
        Wi = wheels[i]
        Wnext = wheels[(i + 1) % 3]
        for p1, p2 in pairs:
            lhs = Wi.scale_mul((0, 1), Wi.add(p1, p2))
            rhs = Wnext.add(Wnext.scale_mul((0, 1), p1), Wnext.scale_mul((0, 1), p2))
            assert lhs == rhs
    p1 = wheels[0].canon((1, 0), (1, 0))
    lhs_null = wheels[0].scale_mul((0, 1), wheels[0].add(p1, p1))
    rhs_null = wheels[0].add(wheels[0].scale_mul((0, 1), p1), wheels[0].scale_mul((0, 1), p1))
    assert lhs_null == wheels[0].inf and rhs_null != wheels[0].inf

for a in axes:
    a40 = (a[0] + a[1] * w7_40) % mod40
    for _ in range(200):
        u = rng40.randrange(mod40)
        v = rng40.randrange(mod40)
        if u % 7 == 0 and v % 7 == 0:
            v = (v + 1) % mod40
        assert (v * v + a40 * u * u) % 7 != 0

record_check(
    "Check 2.2 (3-Axis Pole-Rotation Theorem & Simultaneous Gosper 3-Axis Miracle)",
    True,
    "ALL 3 axes lam in {1,w,w^2} = {1,4,2} = QR(F_7) pole-free across k=1..3 & mod beta^40; exact cycling w*(x +_lam y) = (w*x) +_{w*lam} (w*y); [NULL] ring distributivity certified"
)


# --- Check 2.3: Nonlinear Projective Carry-Defect Law (160 dps) & Myhill-Nerode Complexity ---
gosp_digit_by_mod7 = {(d[0] + 4 * d[1]) % 7: d for d in D_gosp}
assert len(gosp_digit_by_mod7) == 7

def gosp_digit_of(z):
    return gosp_digit_by_mod7[(z[0] + 4 * z[1]) % 7]

def gosp_split_step(z):
    d = gosp_digit_of(z)
    q = e_div_exact(e_sub(z, d), beta_gosp)
    return d, q

def gosp_add_streams(dx, dy):
    s_digs, carries = [], []
    c = (0, 0)
    for a, b in zip(dx, dy):
        d, c = gosp_split_step(e_add(e_add(a, b), c))
        s_digs.append(d)
        carries.append(c)
    return s_digs, carries

def gosp_mul_streams(dx, dy):
    n = len(dx)
    p_digs, m_carries = [], []
    m = (0, 0)
    for k in range(n):
        conv = m
        for i in range(k + 1):
            conv = e_add(conv, e_mul(dx[i], dy[k - i]))
        d, m = gosp_split_step(conv)
        p_digs.append(d)
        m_carries.append(m)
    return p_digs, m_carries

# 1. Certify exact nonlinear projective carry-defect law to 160 dps!
mp.mp.dps = 175
N_digs = 420  # 7^{-420/2} ~ 10^{-177}
w7_big = hensel_omega_mod_7k(N_digs + 5, root_mod7=4)
mod_big = 7 ** (N_digs + 5)
beta7_big = (2 + 3 * w7_big) % mod_big
assert beta7_big % 7 == 0 and beta7_big % 49 != 0
u_beta7 = beta7_big // 7  # unit in Z_7
inv_u_beta7 = pow(u_beta7, -1, 7 ** (N_digs + 4))

def gosp_digits_to_z7(digs, mod_val, w7_val, b7_val):
    acc = 0
    bpow = 1
    for d in digs:
        d7 = (d[0] + d[1] * w7_val) % mod_val
        acc = (acc + d7 * bpow) % mod_val
        bpow = (bpow * b7_val) % mod_val
    return acc

def z7_to_gosp_digits(val_int, n_digits, w7_val, inv_u_val):
    digs = []
    cur = val_int
    for k in range(n_digits):
        d = gosp_digit_by_mod7[cur % 7]
        digs.append(d)
        d7 = d[0] + d[1] * w7_val
        diff = cur - d7
        assert diff % 7 == 0
        # Divide by beta_7 = 7 * u_beta7 modulo 7^{n_digits - k + 1}
        rem_mod = 7 ** (n_digits - k + 1)
        cur = ((diff // 7) * (inv_u_val % rem_mod)) % rem_mod
    return digs

def eval_Phi_mp(digs, q_mp):
    acc = mp.mpc(0)
    qpow = mp.mpc(1)
    for d in digs:
        acc += e_to_mp(d) * qpow
        qpow *= q_mp
    return acc

rng_c = random.Random(2300)
beta_mp = e_to_mp(beta_gosp)
q_mp = mp.mpf(1) / beta_mp

max_lin_err = mp.mpf(0)
max_proj_err = mp.mpf(0)
for trial in range(5):
    # Pick random x, y in A_beta with 1 - x*y unit mod beta (e.g. x_0 = 0 or x_0*y_0 != 1 mod 7)
    dx = [rng_c.choice(D_gosp) for _ in range(N_digs)]
    dy = [rng_c.choice(D_gosp) for _ in range(N_digs)]
    # Ensure 1 - x*y is a unit mod 7 AND 1 - Phi(x)*Phi(y) is well away from 0
    if ((dx[0][0] + 4 * dx[0][1]) * (dy[0][0] + 4 * dy[0][1])) % 7 == 1:
        dx[0] = (0, 0)
    x7 = gosp_digits_to_z7(dx, 7 ** (N_digs + 2), w7_big, beta7_big)
    y7 = gosp_digits_to_z7(dy, 7 ** (N_digs + 2), w7_big, beta7_big)
    mod_n = 7 ** (N_digs + 2)
    z7 = ((x7 + y7) * pow((1 - x7 * y7) % mod_n, -1, mod_n)) % mod_n
    dz = z7_to_gosp_digits(z7, N_digs, w7_big, inv_u_beta7)

    # Exact streams for (x+y), (x*y), (x*y)*z, and (x+y) + (x*y)*z == z!
    s_xy, c_xy = gosp_add_streams(dx, dy)
    p_xy, m_xy = gosp_mul_streams(dx, dy)
    p_xyz, m_xyz = gosp_mul_streams(p_xy, dz)
    s_tot, c_tot = gosp_add_streams(s_xy, p_xyz)
    assert s_tot == dz, "Exact projective stream identity z == (x+y) + (x*y)*z failed!"

    X = eval_Phi_mp(dx, q_mp)
    Y = eval_Phi_mp(dy, q_mp)
    Z = eval_Phi_mp(dz, q_mp)
    S_xy = eval_Phi_mp(s_xy, q_mp)
    C_xy = eval_Phi_mp(c_xy, q_mp)
    C_tot = eval_Phi_mp(c_tot, q_mp)
    M_xy = eval_Phi_mp(m_xy, q_mp)
    M_xyz = eval_Phi_mp(m_xyz, q_mp)

    # Linear carry-defect check
    lin_err = abs(S_xy - (X + Y - (beta_mp - q_mp) * C_xy))
    if lin_err > max_lin_err:
        max_lin_err = lin_err

    # Nonlinear projective carry-defect check:
    # Z = (X + Y)/(1 - X*Y) - ((beta - q)/(1 - X*Y)) * P_beta(x, y; q)
    # where P_beta = C_xy + C_tot + Z * M_xy + M_xyz
    P_beta = C_xy + C_tot + Z * M_xy + M_xyz
    rhs_proj = (X + Y) / (1 - X * Y) - ((beta_mp - q_mp) / (1 - X * Y)) * P_beta
    proj_err = abs(Z - rhs_proj)
    if proj_err > max_proj_err:
        max_proj_err = proj_err

assert max_lin_err < mp.mpf("1e-150") and max_proj_err < mp.mpf("1e-150")

# 2. Exact Transducer / Myhill-Nerode State Count Comparison:
#    (a) Linear Gosper adder (x, y) -> x + y: exact BFS of reachable carry states
carry_states = {(0, 0)}
q_bfs = deque([(0, 0)])
while q_bfs:
    c = q_bfs.popleft()
    for a in D_gosp:
        for b in D_gosp:
            _, c_next = gosp_split_step(e_add(e_add(a, b), c))
            if c_next not in carry_states:
                carry_states.add(c_next)
                q_bfs.append(c_next)
assert carry_states == set(D_gosp) and len(carry_states) == 7

# Also unary Gosper +1 adder x -> x + 1 reachable carries
unary_carries = {(1, 0), (0, 0)}  # initial carry = +1 represents adding 1 at k=0!
q_u = deque([(1, 0), (0, 0)])
while q_u:
    c = q_u.popleft()
    for a in D_gosp:
        _, c_next = gosp_split_step(e_add(a, c))
        if c_next not in unary_carries:
            unary_carries.add(c_next)
            q_u.append(c_next)
n_unary_states = len(unary_carries)

#    (b) Exact Myhill-Nerode state separation for J(x) = -1/x and S_1(x) = (x+1)/(1-x)
#        across prefix lengths k = 1, 2, 3, 4 in BOTH base-7 and Gosper digits!
#        For each length-k prefix x_u in the 6*7^{k-1} unit/pole-free prefixes,
#        compute the exact continuation signature at w in {0, 1, 2} mod 7^{2k+2}
#        (which determines the tail output digits from position k onward!).
mn_counts_J_base7 = []
mn_counts_S1_base7 = []
mn_counts_J_gosp = []
mn_counts_S1_gosp = []

for k in (1, 2, 3, 4):
    N_pref = 6 * (7 ** (k - 1))
    mod_k = 7 ** k
    # Lookahead depth: 2k + 1 digits total (gives k+1 tail digits after prefix of length k!)
    L_tot = 2 * k + 1
    mod_L = 7 ** L_tot
    w7_L = hensel_omega_mod_7k(L_tot, root_mod7=4)
    b7_L = (2 + 3 * w7_L) % mod_L
    b7_k_modL = pow(b7_L, k, mod_L)

    # Base-7 prefixes x_u in {0..7^k - 1}:
    # For J(x) = -1/x: valid unit prefixes have x_u % 7 != 0
    sigs_J_b7 = set()
    # For S_1(x) = (x+1)/(1-x): valid pole-free prefixes have x_u % 7 != 1
    sigs_S1_b7 = set()
    for x_u in range(mod_k):
        if x_u % 7 != 0:
            # Tail of J(x_u + 7^k * w) for w in (0, 1, 2) = floor( ((-1/x) mod 7^L) / 7^k )
            sig = tuple(((-pow(x_u + mod_k * w, -1, mod_L)) % mod_L) // mod_k for w in (0, 1, 2))
            sigs_J_b7.add(sig)
        if x_u % 7 != 1:
            sig = tuple((((x_u + mod_k * w + 1) * pow(1 - (x_u + mod_k * w), -1, mod_L)) % mod_L) // mod_k for w in (0, 1, 2))
            sigs_S1_b7.add(sig)
    assert len(sigs_J_b7) == N_pref, f"Base-7 J k={k}: {len(sigs_J_b7)} != {N_pref}"
    assert len(sigs_S1_b7) == N_pref, f"Base-7 S1 k={k}: {len(sigs_S1_b7)} != {N_pref}"
    mn_counts_J_base7.append(len(sigs_J_b7))
    mn_counts_S1_base7.append(len(sigs_S1_b7))

    # Gosper prefixes: each unique x_u = sum_{j=0}^{k-1} d_j beta^j mod 7^L!
    # Wait: the Gosper prefix sum x_u (as an exact integer mod 7^L, representing the finite
    # Gosper polynomial sum_{j=0}^{k-1} d_j beta^j) differs from base-7 prefixes, so test ALL
    # 6*7^{k-1} Gosper prefixes explicitly for k = 1, 2, 3 (and 2058 for k = 4)!
    # Build all length-k Gosper prefix sums mod 7^L iteratively
    gosp_prefs = [0]
    bpow = 1
    d7_list = [(d[0] + d[1] * w7_L) % mod_L for d in D_gosp]
    for j in range(k):
        new_prefs = []
        for p_val in gosp_prefs:
            for d7 in d7_list:
                new_prefs.append((p_val + d7 * bpow) % mod_L)
        gosp_prefs = new_prefs
        bpow = (bpow * b7_L) % mod_L
    assert len(gosp_prefs) == 7 ** k

    # Tail map T_beta^k(y) mod 7^{L-k} is uniquely determined by (y - y_pref_k) / beta^k mod 7^{k+1},
    # where y_pref_k is the UNIQUE Gosper prefix sum of length k congruent to y mod 7^k!
    # Map y mod 7^k -> y_pref_k (mod 7^L)
    pref_by_modk = {val % mod_k: val for val in gosp_prefs}
    assert len(pref_by_modk) == 7 ** k
    inv_u_k = pow(b7_k_modL // mod_k, -1, 7 ** (L_tot - k))

    def tail_beta_k(y_modL):
        yp = pref_by_modk[y_modL % mod_k]
        diff = (y_modL - yp) % mod_L
        assert diff % mod_k == 0
        return ((diff // mod_k) * inv_u_k) % (7 ** (L_tot - k))

    sigs_J_g = set()
    sigs_S1_g = set()
    for x_u in gosp_prefs:
        if x_u % 7 != 0:
            sig = tuple(tail_beta_k((-pow((x_u + b7_k_modL * w) % mod_L, -1, mod_L)) % mod_L) for w in (0, 1, 2))
            sigs_J_g.add(sig)
        if x_u % 7 != 1:
            sig = tuple(tail_beta_k((((x_u + b7_k_modL * w + 1) * pow(1 - (x_u + b7_k_modL * w), -1, mod_L)) % mod_L)) for w in (0, 1, 2))
            sigs_S1_g.add(sig)
    assert len(sigs_J_g) == N_pref, f"Gosper J k={k}: {len(sigs_J_g)} != {N_pref}"
    assert len(sigs_S1_g) == N_pref, f"Gosper S1 k={k}: {len(sigs_S1_g)} != {N_pref}"
    mn_counts_J_gosp.append(len(sigs_J_g))
    mn_counts_S1_gosp.append(len(sigs_S1_g))

record_check(
    "Check 2.3 (Nonlinear Projective Carry Defect 160 dps & Myhill-Nerode Complexity)",
    True,
    f"max_lin_err={float(max_lin_err):.2e}, max_proj_err={float(max_proj_err):.2e}; linear Gosper adder=7 states (unary +1={n_unary_states} states) vs J & S1 exact MN states={mn_counts_J_gosp} (6*7^(k-1) exponential!)"
)


# ============================================================================
# FRONT 3: Projective-Wheel Gosper DFT (8, 56, 392), Exact J-Parity Splitting,
#          & Non-Abelian Projective Weyl-PGL_2 Symmetry
# ============================================================================

print("\n" + "=" * 78)
print("FRONT 3: PROJECTIVE-WHEEL GOSPER DFT, J-PARITY SPLITTING, & NON-ABELIAN PGL_2")
print("=" * 78)

# --- Check 3.1: Projective-Wheel Gosper DFT (8, 56, 392) & Exact J-Parity Splitting ---
dft_errs = {}
for k in (1, 2, 3):
    Rk = EisensteinQuotient(beta_gosp, k)
    P1k = ProjectiveLineRing(Rk, mu=(0, 0), lam=(1, 0))
    N_k = 8 * (7 ** (k - 1))
    g_k = P1k.canon((2, 0), (1, 0))  # Universal coherent generator [2 : 1]

    # Build ordered list of elements via g_k^{\oplus j}
    ordered = []
    cur = P1k.zero
    for j in range(N_k):
        ordered.append(cur)
        cur = P1k.add(cur, g_k)
    assert cur == P1k.zero and len(set(ordered)) == N_k
    ind = {pt: j for j, pt in enumerate(ordered)}
    assert ind[P1k.inf] == N_k // 2  # Unique order-2 element!

    # Construct unitary Projective-Wheel Gosper DFT matrix F_k (exact mod N_k phase reduction)
    j_arr = np.arange(N_k, dtype=np.int64)
    phase_mat = (np.outer(j_arr, j_arr) % N_k) / float(N_k)
    F_k = np.exp(-2j * np.pi * phase_mat) / math.sqrt(N_k)
    unit_err = float(np.max(np.abs(F_k @ F_k.conj().T - np.eye(N_k))))
    assert unit_err < 1e-13, f"k={k}: unit_err={unit_err}"

    # Check exact diagonalization of projective circular shift U_s^{(1)} f(x) = f(x +_1 s)
    rng_s = random.Random(3100 + k)
    test_shifts = [g_k, P1k.canon((1, 0), (1, 0)), P1k.inf] + [rng_s.choice(ordered) for _ in range(5)]
    max_shift_err = 0.0
    for s in test_shifts:
        U_s = np.zeros((N_k, N_k), dtype=complex)
        for a, pt in enumerate(ordered):
            U_s[a, ind[P1k.add(pt, s)]] = 1.0
        D_s = F_k @ U_s @ F_k.conj().T
        expected_diag = np.exp(2j * np.pi * ((j_arr * ind[s]) % N_k) / float(N_k))
        err = float(np.max(np.abs(D_s - np.diag(expected_diag))))
        max_shift_err = max(max_shift_err, err)
    assert max_shift_err < 1e-13, f"k={k}: max_shift_err={max_shift_err}"

    # Check exact J-Parity Spectral Splitting: F_k J F_k^* == diag((-1)^m)
    J_mat = np.zeros((N_k, N_k), dtype=complex)
    for a, pt in enumerate(ordered):
        jp = P1k.canon(Rk.neg(pt[1]), pt[0])  # J(x) = -1/x
        J_mat[a, ind[jp]] = 1.0
    D_J = F_k @ J_mat @ F_k.conj().T
    parity_diag = np.array([1.0 if m % 2 == 0 else -1.0 for m in range(N_k)])
    J_err = float(np.max(np.abs(D_J - np.diag(parity_diag))))
    assert J_err < 1e-13

    # Verify exact orthogonal decomposition into even/odd J-eigenspaces of dims N_k/2 each
    P_even = 0.5 * (np.eye(N_k) + J_mat)
    P_odd = 0.5 * (np.eye(N_k) - J_mat)
    assert round(float(np.trace(P_even).real)) == N_k // 2
    assert round(float(np.trace(P_odd).real)) == N_k // 2
    assert float(np.max(np.abs(P_even @ P_odd))) < 1e-15

    # Verify exact 3-axis operator covariance: R_w U_s^{(lam)} R_w^{-1} = U_{w*s}^{(w*lam)}
    # where (R_w f)(x) = f(w^{-1} x)
    R_w = np.zeros((N_k, N_k), dtype=complex)
    w_inv = (-1, -1)  # omega^2
    for a, pt in enumerate(ordered):
        R_w[a, ind[P1k.scale_mul(w_inv, pt)]] = 1.0
    P1k_w = ProjectiveLineRing(Rk, mu=(0, 0), lam=(0, 1))
    s_test = g_k
    U_s_1 = np.zeros((N_k, N_k), dtype=complex)
    ws_test = P1k.scale_mul((0, 1), s_test)
    U_ws_w = np.zeros((N_k, N_k), dtype=complex)
    for a, pt in enumerate(ordered):
        U_s_1[a, ind[P1k.add(pt, s_test)]] = 1.0
        U_ws_w[a, ind[P1k_w.add(pt, ws_test)]] = 1.0
    cov_err = float(np.max(np.abs(R_w @ U_s_1 @ R_w.conj().T - U_ws_w)))
    assert cov_err < 1e-15

    dft_errs[k] = (N_k, unit_err, max_shift_err, J_err, cov_err)

record_check(
    "Check 3.1 (Projective-Wheel Gosper DFT k=1..3 & Exact J-Parity Splitting)",
    True,
    "; ".join(
        f"k={k}(N={v[0]}): unit={v[1]:.2e}, shift={v[2]:.2e}, J={v[3]:.2e}, cov={v[4]:.1e}"
        for k, v in dft_errs.items()
    )
)


# --- Check 3.2: Exact Non-Abelian Projective Weyl-PGL_2 Symmetry (Klein Quartic 168 & PGL_2(F_7) 336) ---
def pgl2_canon(M, p=7):
    """Canonical representative of M in PGL_2(F_p) by normalizing first nonzero entry to 1."""
    a, b, c, d = M[0] % p, M[1] % p, M[2] % p, M[3] % p
    det = (a * d - b * c) % p
    assert det != 0
    for x in (a, b, c, d):
        if x != 0:
            inv = pow(x, -1, p)
            return ((a * inv) % p, (b * inv) % p, (c * inv) % p, (d * inv) % p)
    raise ValueError("Zero matrix")

def pgl2_mul(M1, M2, p=7):
    a1, b1, c1, d1 = M1
    a2, b2, c2, d2 = M2
    return pgl2_canon((
        a1 * a2 + b1 * c2, a1 * b2 + b1 * d2,
        c1 * a2 + d1 * c2, c1 * b2 + d1 * d2
    ), p)

def pgl2_order(M, p=7):
    id_m = (1, 0, 0, 1)
    cur = id_m
    for n in range(1, 50):
        cur = pgl2_mul(cur, M, p)
        if cur == id_m:
            return n
    raise RuntimeError("Order > 50")

def generate_pgl2_subgroup(gens, p=7):
    id_m = (1, 0, 0, 1)
    G = {id_m}
    q = deque([id_m])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = pgl2_mul(cur, g, p)
            if nxt not in G:
                G.add(nxt)
                q.append(nxt)
    return G

# Projective matrices on P^1(F_7) (column vector [u; v]):
# Translation x -> x +_1 s: [u; v] -> [u + s*v; -s*u + v] = [[1, s], [-s, 1]]
# Scaling x -> c*x: [u; v] -> [c*u; v] = [[c, 0], [0, 1]]
# Involution J(x) = -1/x: [u; v] -> [-v; u] = [[0, -1], [1, 0]] == [[0, 1], [-1, 0]]
M_T1 = pgl2_canon((1, 1, -1, 1))      # x -> x +_1 1, det = 2 = 3^2 (QR!), order 4
M_Ug = pgl2_canon((1, 2, -2, 1))      # x -> x +_1 2, det = 5 (NQR!), order 8
M_Rw = pgl2_canon((4, 0, 0, 1))       # x -> omega*x (omega=4 mod 7), det = 4 = 2^2 (QR!), order 3
M_R6 = pgl2_canon((3, 0, 0, 1))       # x -> (-omega)*x (-omega=3 mod 7), det = 3 (NQR!), order 6
M_J  = pgl2_canon((0, 1, -1, 0))      # x -> -1/x, det = 1 (QR!), order 2

assert pgl2_order(M_T1) == 4
assert pgl2_order(M_Ug) == 8
assert pgl2_order(M_Rw) == 3
assert pgl2_order(M_R6) == 6
assert pgl2_order(M_J) == 2
assert pgl2_mul(M_T1, M_T1) == M_J
assert pgl2_mul(M_Ug, M_Ug) != M_J and pgl2_mul(pgl2_mul(M_Ug, M_Ug), pgl2_mul(M_Ug, M_Ug)) == M_J
# Parabolic element T1 * Rw has exact order 7!
assert pgl2_order(pgl2_mul(M_T1, M_Rw)) == 7
# Non-commutation: Rw * Ug != Ug * Rw, and Rw * T1 != T1 * Rw
assert pgl2_mul(M_Rw, M_Ug) != pgl2_mul(M_Ug, M_Rw)
assert pgl2_mul(M_Rw, M_T1) != pgl2_mul(M_T1, M_Rw)
# Commutation: J commutes with ALL projective translations (since J = U_inf^{(1)} in C_8!)
assert pgl2_mul(M_J, M_Ug) == pgl2_mul(M_Ug, M_J)
assert pgl2_mul(M_J, M_T1) == pgl2_mul(M_T1, M_J)
# Dihedral relation between J and R6: J R6 J = R6^{-1} (D_6 of order 12!)
assert pgl2_mul(pgl2_mul(M_J, M_R6), M_J) == pgl2_canon((pow(3, -1, 7), 0, 0, 1))
G_D6 = generate_pgl2_subgroup([M_R6, M_J])
assert len(G_D6) == 12

# 1. Klein Quartic simple group PSL_2(F_7) of exact order 168 = <T1, Rw> = <T1, Rw, J>!
G_PSL2 = generate_pgl2_subgroup([M_T1, M_Rw, M_J])
assert len(G_PSL2) == 168
psl2_hist = dict(sorted(Counter(pgl2_order(g) for g in G_PSL2).items()))
assert psl2_hist == {1: 1, 2: 21, 3: 56, 4: 42, 7: 48}

# 2. Full PGL_2(F_7) of exact order 336 = <Ug, Rw, J> = <T1, R6, J> = <Ug, R6, J>!
G_PGL2_a = generate_pgl2_subgroup([M_Ug, M_Rw, M_J])
G_PGL2_b = generate_pgl2_subgroup([M_T1, M_R6, M_J])
assert len(G_PGL2_a) == 336 and G_PGL2_a == G_PGL2_b
pgl2_hist = dict(sorted(Counter(pgl2_order(g) for g in G_PGL2_a).items()))
assert pgl2_hist == {1: 1, 2: 49, 3: 56, 4: 42, 6: 56, 7: 48, 8: 84}

# 3. Verify exact faithful permutation action of PGL_2(F_7) on P^1(F_7) (8 points, 336 distinct permutations!)
P1_F7 = [(u, 1) for u in range(7)] + [(1, 0)]
def act_pgl2(M, pt, p=7):
    a, b, c, d = M
    u, v = pt
    u2, v2 = (a * u + b * v) % p, (c * u + d * v) % p
    if v2 != 0:
        return ((u2 * pow(v2, -1, p)) % p, 1)
    return (1, 0)

perms = set()
for M in G_PGL2_a:
    perm = tuple(act_pgl2(M, pt) for pt in P1_F7)
    perms.add(perm)
assert len(perms) == 336

# 4. Also verify lifting of the non-abelian commutator & parabolic order at k = 2 (mod 49):
# In PGL_2(Z/49Z), check exact order of lifted T1*Rw (mod 49):
def pgl2_mul_mod(M1, M2, mod):
    a1, b1, c1, d1 = M1
    a2, b2, c2, d2 = M2
    return ((a1*a2 + b1*c2) % mod, (a1*b2 + b1*d2) % mod,
            (c1*a2 + d1*c2) % mod, (c1*b2 + d1*d2) % mod)

def pgl2_is_scalar(M, mod):
    return M[1] % mod == 0 and M[2] % mod == 0 and (M[0] - M[3]) % mod == 0

w7_2 = hensel_omega_mod_7k(2, root_mod7=4)  # 18 mod 49
M_T1_49 = (1, 1, 48, 1)
M_Rw_49 = (w7_2, 0, 0, 1)
M_prod_49 = pgl2_mul_mod(M_T1_49, M_Rw_49, 49)
cur49 = (1, 0, 0, 1)
ord_prod_49 = None
for n in range(1, 200):
    cur49 = pgl2_mul_mod(cur49, M_prod_49, 49)
    if pgl2_is_scalar(cur49, 49):
        ord_prod_49 = n
        break
assert ord_prod_49 is not None and ord_prod_49 % 7 == 0

record_check(
    "Check 3.2 (Non-Abelian Projective Weyl-PGL_2 Symmetry)",
    True,
    f"<T1,Rw>=PSL_2(F_7) order 168 (hist={psl2_hist}, ord(T1*Rw)=7); <Ug,Rw,J>=<T1,R6,J>=PGL_2(F_7) order 336 (hist={pgl2_hist}, faithful on 8 pts); <R6,J>=D_6 (12); mod-49 lift ord(T1*Rw)={ord_prod_49}"
)

# ============================================================================
# FINAL SUMMARY
# ============================================================================
elapsed = time.perf_counter() - t_start_global
print("\n" + "=" * 78)
print(f"ALL CHECKS COMPLETE: {checks_passed} / {checks_total} PASSED, {checks_total - checks_passed} FAILED ({elapsed:.2f}s)")
print("=" * 78)
assert checks_passed == checks_total
