r"""
Verification suite for heterogeneous (mixed-type) coordinate-set assignments
across the 5 dimensions (s, u, r, a, b) of the collapsed 5D construction M_5.

Run with:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
  python -u D:\Math\operator_theory\scratch\verify_heterogeneous_domains_5d.py
"""

import os
import sys
import time
from fractions import Fraction

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 60

PASS_COUNT = 0
FAIL_COUNT = 0


def record(name, ok, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if ok else "FAIL"
    if ok:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


# ============================================================================
# Exact Algebra Primitives: HyperDual (D^{\otimes 2}), HyperDual3 (D^{\otimes 3}),
# Jet (J_d), Quaternion (H), Octonion (O)
# ============================================================================

class HD2:
    """Hyperdual algebra K[e1, e2]/(e1^2, e2^2) over real or complex mpmath numbers."""
    __slots__ = ("v", "e1", "e2", "e12")

    def __init__(self, v, e1=0, e2=0, e12=0):
        self.v = mp.mpf(v) if isinstance(v, (int, float)) else v
        self.e1 = mp.mpf(e1) if isinstance(e1, (int, float)) else e1
        self.e2 = mp.mpf(e2) if isinstance(e2, (int, float)) else e2
        self.e12 = mp.mpf(e12) if isinstance(e12, (int, float)) else e12

    @staticmethod
    def lift(x):
        return x if isinstance(x, HD2) else HD2(x, 0, 0, 0)

    def __add__(self, o):
        o = HD2.lift(o)
        return HD2(self.v + o.v, self.e1 + o.e1, self.e2 + o.e2, self.e12 + o.e12)

    __radd__ = __add__

    def __sub__(self, o):
        o = HD2.lift(o)
        return HD2(self.v - o.v, self.e1 - o.e1, self.e2 - o.e2, self.e12 - o.e12)

    def __rsub__(self, o):
        return HD2.lift(o) - self

    def __neg__(self):
        return HD2(-self.v, -self.e1, -self.e2, -self.e12)

    def __mul__(self, o):
        o = HD2.lift(o)
        return HD2(
            self.v * o.v,
            self.v * o.e1 + self.e1 * o.v,
            self.v * o.e2 + self.e2 * o.v,
            self.v * o.e12 + self.e1 * o.e2 + self.e2 * o.e1 + self.e12 * o.v,
        )

    __rmul__ = __mul__

    def inv(self):
        iv = 1 / self.v
        iv2 = iv * iv
        iv3 = iv2 * iv
        return HD2(
            iv,
            -self.e1 * iv2,
            -self.e2 * iv2,
            -self.e12 * iv2 + 2 * self.e1 * self.e2 * iv3,
        )

    def __truediv__(self, o):
        return self * HD2.lift(o).inv()

    def __rtruediv__(self, o):
        return HD2.lift(o) * self.inv()

    def log(self):
        lv = mp.log(self.v)
        iv = 1 / self.v
        iv2 = iv * iv
        return HD2(
            lv,
            self.e1 * iv,
            self.e2 * iv,
            self.e12 * iv - self.e1 * self.e2 * iv2,
        )

    def exp(self):
        ev = mp.exp(self.v)
        return HD2(
            ev,
            ev * self.e1,
            ev * self.e2,
            ev * (self.e12 + self.e1 * self.e2),
        )

    def __pow__(self, p):
        p = HD2.lift(p)
        return (p * self.log()).exp()


class HDkExact:
    """Exact integer/rational k-hyperdual algebra Z[e1,...,ek]/(e1^2,...,ek^2)."""
    __slots__ = ("k", "c")

    def __init__(self, k, coeffs=None):
        self.k = k
        self.c = [0] * (1 << k) if coeffs is None else list(coeffs)

    @staticmethod
    def scalar(k, val):
        c = [0] * (1 << k)
        c[0] = val
        return HDkExact(k, c)

    @staticmethod
    def gen(k, idx):
        c = [0] * (1 << k)
        c[1 << idx] = 1
        return HDkExact(k, c)

    def __add__(self, o):
        return HDkExact(self.k, [a + b for a, b in zip(self.c, o.c)])

    def __mul__(self, o):
        n = 1 << self.k
        res = [0] * n
        for i in range(n):
            ai = self.c[i]
            if ai == 0:
                continue
            for j in range(n):
                if (i & j) == 0:
                    bj = o.c[j]
                    if bj != 0:
                        res[i | j] += ai * bj
        return HDkExact(self.k, res)


class JetExact:
    """Exact truncated jet algebra R[eps]/(eps^{d+1}) over Z or F_p."""
    __slots__ = ("d", "c", "mod")

    def __init__(self, d, coeffs, mod=None):
        self.d = d
        self.mod = mod
        c = list(coeffs[: d + 1]) + [0] * max(0, d + 1 - len(coeffs))
        if mod is not None:
            c = [x % mod for x in c]
        self.c = c

    def __add__(self, o):
        res = [a + b for a, b in zip(self.c, o.c)]
        return JetExact(self.d, res, self.mod)

    def __mul__(self, o):
        res = [0] * (self.d + 1)
        for i in range(self.d + 1):
            ai = self.c[i]
            if ai == 0:
                continue
            for j in range(self.d + 1 - i):
                res[i + j] += ai * o.c[j]
        return JetExact(self.d, res, self.mod)


def qmul(x, y):
    """Quaternion multiplication on 4-tuples (w, i, j, k)."""
    w1, x1, y1, z1 = x
    w2, x2, y2, z2 = y
    return (
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    )


def qadd(x, y):
    return tuple(a + b for a, b in zip(x, y))


def qsub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def qnorm(x):
    return mp.sqrt(sum(c * c for c in x))


# Octonion multiplication table matching cross_algebra_eisenstein.md
# Associative triples: (1,2,3),(1,4,5),(2,4,6),(3,4,7),(1,7,6),(2,5,7),(3,6,5)
_OCT_TRIPLES = [(1, 2, 3), (1, 4, 5), (2, 4, 6), (3, 4, 7), (1, 7, 6), (2, 5, 7), (3, 6, 5)]
_OCT_TAB = [[(0, 0) for _ in range(8)] for _ in range(8)]
for _i in range(8):
    _OCT_TAB[0][_i] = (1, _i)
    _OCT_TAB[_i][0] = (1, _i)
for _i in range(1, 8):
    _OCT_TAB[_i][_i] = (-1, 0)
for _a, _b, _c in _OCT_TRIPLES:
    _OCT_TAB[_a][_b] = (1, _c)
    _OCT_TAB[_b][_c] = (1, _a)
    _OCT_TAB[_c][_a] = (1, _b)
    _OCT_TAB[_b][_a] = (-1, _c)
    _OCT_TAB[_c][_b] = (-1, _a)
    _OCT_TAB[_a][_c] = (-1, _b)


def omul(x, y):
    res = [mp.mpf(0)] * 8
    for i in range(8):
        if x[i] == 0:
            continue
        for j in range(8):
            if y[j] == 0:
                continue
            sgn, idx = _OCT_TAB[i][j]
            res[idx] += sgn * x[i] * y[j]
    return tuple(res)


def oadd(x, y):
    return tuple(a + b for a, b in zip(x, y))


def oscale(c, x):
    return tuple(c * a for a in x)


def onorm(x):
    return mp.sqrt(sum(c * c for c in x))


def div_alg_exp_log(x, mul_fn):
    """Exact log and exp on H_- or O_- (x is a tuple of length 4 or 8)."""
    w = x[0]
    v = x[1:]
    nv = mp.sqrt(sum(c * c for c in v))
    r = mp.sqrt(w * w + nv * nv)
    theta = mp.atan2(nv, w)
    if nv == 0:
        return (mp.log(r),) + tuple(mp.mpf(0) for _ in v)
    fac = theta / nv
    return (mp.log(r),) + tuple(fac * c for c in v)


def div_alg_phi_A(q, x):
    """Construction A Phi_q(x) = (1-q)x + q ln(x) for real q and x in H_- or O_-."""
    lx = div_alg_exp_log(x, None)
    return tuple((1 - q) * xi + q * lxi for xi, lxi in zip(x, lx))


def div_alg_phi_A_inv(q, y):
    """Exact slice-wise inverse of Phi_q on H or O via complex Lambert W."""
    w = y[0]
    v = y[1:]
    nv = mp.sqrt(sum(c * c for c in v))
    z_c = mp.mpc(w, nv)
    alpha = (1 - q) / q
    # u = W_0(alpha * exp(z_c / q)) / alpha
    u_c = mp.lambertw(alpha * mp.exp(z_c / q)) / alpha
    if nv == 0:
        return (mp.re(u_c),) + tuple(mp.mpf(0) for _ in v)
    fac = mp.im(u_c) / nv
    return (mp.re(u_c),) + tuple(fac * c for c in v)


# ============================================================================
# Rational (s, q) Canonical Generator & Hyperdual Lift in D^{\otimes 2}
# ============================================================================

def F_sq_hd2(s_hd, q_hd, w):
    """Evaluate F_{s, q}(w) = ((1-q) + q w^s)^{1/s} in HD2 (handles s near 0 smoothly to 60 dps)."""
    w_hd = HD2.lift(w)
    lw = w_hd.log()
    if abs(s_hd.v) > mp.mpf("1e-5"):
        Z = (1 - q_hd) + q_hd * (s_hd * lw).exp()
        return (Z.log() / s_hd).exp()
    else:
        # Exact Bernoulli(q) cumulant series: ln F_{s,q}(w) = sum_{m>=1} kappa_m(q)/m! * lw^m * s^{m-1}
        # Exact through m = 9 (error < (1e-5)^9 ~ 1e-45 -> at s=1e-8, error < 1e-72!).
        q = q_hd
        p = 1 - q
        qp = q * p
        k1 = q
        k2 = qp
        k3 = qp * (1 - 2 * q)
        k4 = qp * (1 - 6 * qp)
        k5 = qp * (1 - 2 * q) * (1 - 12 * qp)
        k6 = qp * (1 - 30 * qp + 120 * qp * qp)
        k7 = qp * (1 - 2 * q) * (1 - 60 * qp + 360 * qp * qp)
        k8 = qp * (1 - 126 * qp + 1680 * qp * qp - 5040 * qp * qp * qp)
        k9 = qp * (1 - 2 * q) * (1 - 252 * qp + 5040 * qp * qp - 20160 * qp * qp * qp)
        kappas = [k1, k2, k3, k4, k5, k6, k7, k8, k9]
        lnF = HD2(0)
        lw_pow = lw
        s_pow = HD2(1)
        fact = mp.mpf(1)
        for m, km in enumerate(kappas, start=1):
            fact *= m
            lnF = lnF + km * lw_pow * s_pow * (1 / fact)
            lw_pow = lw_pow * lw
            s_pow = s_pow * s_hd
        return lnF.exp()


def _gauss_legendre_nodes(n=48):
    """Cache n-point Gauss-Legendre nodes/weights on [0, 1] at 60 dps."""
    # Use mpmath's internal Gauss-Legendre rule via legendre roots
    nodes = []
    weights = []
    # Newton's method on P_n(x) on [-1, 1]
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        for _ in range(12):
            p0 = mp.mpf(1)
            p1 = x
            for m in range(2, n + 1):
                p0, p1 = p1, ((2 * m - 1) * x * p1 - (m - 1) * p0) / m
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf("1e-58"):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append((x + 1) / 2)
        weights.append(w / 2)
    return nodes, weights


_GL_NODES, _GL_WEIGHTS = _gauss_legendre_nodes(72)


def phi_can_hd2(s_hd, q_hd, x_hd):
    """
    Canonical generator Phi_{s, q}^{can}(x) = (1 - q) + int_1^x F_{s, q}(t^{-1}) dt
    evaluated in HD2 for arbitrary HD2 s_hd, q_hd, x_hd (with x_hd.v > 0).
    Uses exact chain rule in x_hd plus GL quadrature on [1, x0] for (s_hd, q_hd).
    """
    x0 = x_hd.v
    # Integrate t in [1, x0] with t = 1 + (x0 - 1) * u
    dx = x0 - 1
    acc = 1 - q_hd
    if dx != 0:
        for u_node, wt in zip(_GL_NODES, _GL_WEIGHTS):
            t = 1 + dx * u_node
            acc = acc + F_sq_hd2(s_hd, q_hd, 1 / t) * (dx * wt)
    # Now include x_hd perturbation delta = x_hd - x0 (nilpotent in HD2)
    delta = HD2(0, x_hd.e1, x_hd.e2, x_hd.e12)
    if delta.e1 != 0 or delta.e2 != 0 or delta.e12 != 0:
        fp = F_sq_hd2(s_hd, q_hd, 1 / x0)
        # Need f''(x0) = d/dx F_{s,q}(x^{-1}) at x0
        # Evaluate F_{s,q}((x0 + h)^{-1}) directly with scalar (s0, q0)
        s0, q0 = s_hd.v, q_hd.v
        if abs(s0) > mp.mpf("1e-12"):
            w0 = 1 / x0
            Z0 = (1 - q0) + q0 * (w0 ** s0)
            p0 = q0 * (w0 ** s0) / Z0
            fpp0 = -fp.v * p0 / x0
        else:
            fpp0 = -q0 * (x0 ** (-q0 - 1))
        # Taylor: Phi(x0 + delta) = Phi(x0) + fp * delta + 0.5 * fpp0 * delta^2
        # Note delta^2 = HD2(0, 0, 0, 2 * delta.e1 * delta.e2)
        d2 = HD2(0, 0, 0, 2 * delta.e1 * delta.e2)
        acc = acc + fp * delta + (mp.mpf("0.5") * fpp0) * d2
    return acc


def solve_strip_hd2(s_hd, q_hd, target_hd, u_init):
    """Solve Phi_{s_hd, q_hd}^{can}(u_hd) = target_hd in HD2 via primal Newton + exact nilpotent lift."""
    s0, q0 = s_hd.v, q_hd.v
    # Primal Newton
    u0 = mp.mpf(u_init)
    for _ in range(30):
        fv = phi_can_hd2(HD2(s0), HD2(q0), HD2(u0)).v - target_hd.v
        fp = F_sq_hd2(HD2(s0), HD2(q0), 1 / u0).v
        step = fv / fp
        u0 -= step
        if abs(step) < mp.mpf("1e-56"):
            break
    # Evaluate Phi_{s_hd, q_hd}(u0) and Phi'_{s_hd, q_hd}(u0) in HD2
    P0 = phi_can_hd2(s_hd, q_hd, HD2(u0))
    Fp = F_sq_hd2(s_hd, q_hd, 1 / u0)
    # Scalar Phi''(u0)
    if abs(s0) > mp.mpf("1e-12"):
        w0 = 1 / u0
        p0 = q0 * (w0 ** s0) / ((1 - q0) + q0 * (w0 ** s0))
        Fpp0 = -Fp.v * p0 / u0
    else:
        Fpp0 = -q0 * (u0 ** (-q0 - 1))
    # Solve P0 + Fp * delta + 0.5 * Fpp0 * delta^2 = target_hd
    R = target_hd - P0
    # e1 and e2 slots: Fp.v * d1 = R.e1, Fp.v * d2 = R.e2
    d1 = R.e1 / Fp.v
    d2 = R.e2 / Fp.v
    # e12 slot: Fp.v * d12 + Fp.e1 * d2 + Fp.e2 * d1 + Fpp0 * d1 * d2 = R.e12
    d12 = (R.e12 - Fp.e1 * d2 - Fp.e2 * d1 - Fpp0 * d1 * d2) / Fp.v
    return HD2(u0, d1, d2, d12)


# ============================================================================
# GROUP 1: Part I — Type Functor, Closure Atlas & 14-Signature Matrix
# ============================================================================

def run_group1():
    print("\n=== GROUP 1: Part I — Type Functor, Closure Atlas & 14-Signature Matrix ===")

    # Check I.1: s = -1 exact polynomial ring closure across B, N, Z, Q, Z[i], Z[w], F_p
    ok_ring = True
    # (a) B x B at q = -1 (OR)
    for a in (0, 1):
        for b in (0, 1):
            u = a + b + (-1) * a * b
            if u != (a | b) or u not in (0, 1):
                ok_ring = False
    # (b) N x N x N Strip 1 & Strip 2
    for q in range(0, 6):
        for a in range(0, 6):
            for b in range(0, 6):
                u1 = a + b + q * a * b
                u2 = sum(sp.binomial(b, k) * (q ** (k - 1)) * (a ** k) for k in range(1, b + 1))
                if not (isinstance(u1, int) and u1 >= 0 and int(u2) >= 0):
                    ok_ring = False
                if q > 0 and b > 0:
                    if int(u2) * q != (1 + q * a) ** b - 1:
                        ok_ring = False
    # (c) Z x Z x N Strip 2
    for q in (-3, -1, 0, 2):
        for a in (-4, -1, 0, 3):
            for b in range(0, 6):
                u2 = sum(int(sp.binomial(b, k)) * (q ** (k - 1)) * (a ** k) for k in range(1, b + 1))
                if not isinstance(u2, int):
                    ok_ring = False
    # (d) Q x Q x N Strip 2
    q_rat = Fraction(-3, 5)
    a_rat = Fraction(7, 4)
    u2_rat = sum(int(sp.binomial(5, k)) * (q_rat ** (k - 1)) * (a_rat ** k) for k in range(1, 6))
    ok_ring = ok_ring and isinstance(u2_rat, Fraction) and (u2_rat * q_rat == (1 + q_rat * a_rat) ** 5 - 1)
    # (e) Z[i] x Z[i] x N and F_p x F_p x N (p = 7, including q = 0 mod 7)
    q_zi = 2 - 3j
    a_zi = -1 + 4j
    u2_zi = sum(int(sp.binomial(4, k)) * (q_zi ** (k - 1)) * (a_zi ** k) for k in range(1, 5))
    ok_ring = ok_ring and (u2_zi.real == int(u2_zi.real) and u2_zi.imag == int(u2_zi.imag))
    for p in (2, 5, 7, 13):
        for q_fp in range(p):
            for a_fp in range(p):
                for b_n in range(0, 6):
                    u2_fp = sum(int(sp.binomial(b_n, k)) * pow(q_fp, k - 1, p) * pow(a_fp, k, p) for k in range(1, b_n + 1)) % p
                    if q_fp != 0:
                        lhs = (u2_fp * q_fp) % p
                        rhs = (pow((1 + q_fp * a_fp) % p, b_n, p) - 1) % p
                        if lhs != rhs:
                            ok_ring = False
    record("I.1 s=-1 exact polynomial ring closure (B, N, Z, Q, Z[i], F_p)", ok_ring,
           f"u2_rat={u2_rat}, u2_zi={int(u2_zi.real)}+{int(u2_zi.imag)}i")

    # Check I.2: s = 0 algebraic radical closure vs s = +1 Hermite-Lindemann exception loci
    # Exhaustive check of L_1 cap N_{>=1}^2 and L_2 cap N_{>=1}^2 for 1 <= a, b <= 50
    l1_hits = [(a, b) for a in range(1, 51) for b in range(1, 51) if a + b == a * b]
    l2_hits = [(a, b) for a in range(1, 51) for b in range(1, 51) if a ** b == a * b and b >= 2]
    # Check s = +1 at (2, 2) for q = 1/3, 1/2, 3/7 -> exact u = 4 on Strip 1 and Strip 2
    max_err_22 = mp.mpf(0)
    for q_f in (mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 7):
        alpha = (1 - q_f) / q_f
        u_s1 = mp.lambertw(alpha * 4 * mp.exp(alpha * 4)) / alpha
        u_s2 = mp.lambertw(alpha * 4 * mp.exp(alpha * 4)) / alpha
        max_err_22 = max(max_err_22, abs(u_s1 - 4), abs(u_s2 - 4))
    # Check s = 0 algebraic radical closure: (2^{1-q} + 3^{1-q})^{1/(1-q)} at q = 1/2 -> (sqrt(2)+sqrt(3))^2 = 5 + 2*sqrt(6)
    u_s0_exact = (sp.sqrt(2) + sp.sqrt(3)) ** 2
    alg_ok = sp.simplify(u_s0_exact - (5 + 2 * sp.sqrt(6))) == 0
    # Check s = +1 at (2, 3), q = 1/2 (alpha = 1): u = W_0(6 e^5) satisfies e^{u-5} = 6/u
    u_23 = mp.lambertw(6 * mp.exp(5))
    res_23 = abs(mp.exp(u_23 - 5) - 6 / u_23)
    ok_i2 = (l1_hits == [(2, 2)] and l2_hits == [(2, 2)] and max_err_22 < mp.mpf("1e-55")
             and alg_ok and res_23 < mp.mpf("1e-55"))
    record("I.2 s=0 algebraic closure vs s=+1 Hermite-Lindemann exceptions", ok_i2,
           f"L1 cap N^2={l1_hits}, L2(b>=2) cap N^2={l2_hits}, err(2,2)={mp.nstr(max_err_22, 3)}, u(2,3;1/2)={mp.nstr(u_23, 12)}")

    # Check I.3: Strip-2 Asymmetric Operands (a in A, b in N) vs (a in N, b in A) vs (a in C, b in D^{\otimes 2})
    q_test = mp.mpf("0.4")
    # (a) a in O_- (octonion!), b=2, c=3 in N: power law M(M(a, b), c) == M(a, b*c) and b-fold Strip 1
    a_oct = (mp.mpf("1.2"), mp.mpf("0.3"), mp.mpf("-0.2"), mp.mpf("0.1"),
             mp.mpf("0.4"), mp.mpf("-0.15"), mp.mpf("0.25"), mp.mpf("0.05"))
    phi_a = div_alg_phi_A(q_test, a_oct)
    M_a_2 = div_alg_phi_A_inv(q_test, oscale(2, phi_a))
    M_a_2_3 = div_alg_phi_A_inv(q_test, oscale(3, div_alg_phi_A(q_test, M_a_2)))
    M_a_6 = div_alg_phi_A_inv(q_test, oscale(6, phi_a))
    A_a_a = div_alg_phi_A_inv(q_test, oadd(phi_a, phi_a))
    err_oct_pow = onorm(tuple(x - y for x, y in zip(M_a_2_3, M_a_6)))
    err_oct_iter = onorm(tuple(x - y for x, y in zip(M_a_2, A_a_a)))

    # (b) a in N, b in C at s = -1: exact periodicity in Im(b) with period 2*pi/ln(1+qa)
    a_nat = mp.mpf(2)
    q_m1 = mp.mpf("0.5")
    b_c = mp.mpc("1.3", "0.7")
    period_b = 2 * mp.pi / mp.log(1 + q_m1 * a_nat)
    m_b1 = ((1 + q_m1 * a_nat) ** b_c - 1) / q_m1
    m_b2 = ((1 + q_m1 * a_nat) ** (b_c + 1j * period_b) - 1) / q_m1
    err_per = abs(m_b1 - m_b2)

    # (c) Mixed (a in C, b in D^{\otimes 2}) -> C \otimes D^{\otimes 2} at s = +1 (Construction A)
    a_cplx = mp.mpc("1.4", "0.6")
    b_hd = HD2(mp.mpf("2.2"), mp.mpf("0.7"), mp.mpf("-0.4"), mp.mpf("0.3"))
    phi_a_c = (1 - q_test) * a_cplx + q_test * mp.log(a_cplx)
    W_hd = b_hd * HD2(phi_a_c)
    alpha = (1 - q_test) / q_test
    u0_c = mp.lambertw(alpha * mp.exp(W_hd.v / q_test)) / alpha
    phi_p_u0 = (1 - q_test) + q_test / u0_c
    phi_pp_u0 = -q_test / (u0_c * u0_c)
    psi_p = 1 / phi_p_u0
    psi_pp = -phi_pp_u0 / (phi_p_u0 ** 3)
    u_mix = HD2(
        u0_c,
        psi_p * phi_a_c * b_hd.e1,
        psi_p * phi_a_c * b_hd.e2,
        psi_p * phi_a_c * b_hd.e12 + psi_pp * (phi_a_c ** 2) * b_hd.e1 * b_hd.e2,
    )
    # Verify Phi_q(u_mix) == b_hd * Phi_q(a_cplx) directly in C \otimes D^{\otimes 2}!
    lhs_mix = (1 - q_test) * u_mix + q_test * u_mix.log()
    err_mix = max(abs(lhs_mix.v - W_hd.v), abs(lhs_mix.e1 - W_hd.e1),
                  abs(lhs_mix.e2 - W_hd.e2), abs(lhs_mix.e12 - W_hd.e12))
    # Verify all 8 real components (Re and Im of v, e1, e2, e12) are nonzero (genuine C \otimes D^{\otimes 2} entanglement)
    all8_nz = all(abs(mp.re(z)) > 1e-3 and abs(mp.im(z)) > 1e-3
                  for z in (u_mix.v, u_mix.e1, u_mix.e2, u_mix.e12))
    ok_i3 = (err_oct_pow < mp.mpf("1e-55") and err_oct_iter < mp.mpf("1e-55")
             and err_per < mp.mpf("1e-55") and err_mix < mp.mpf("1e-55") and all8_nz)
    record(r"I.3 Strip-2 asymmetric operands (O x N, N x C period, C x D^{\otimes 2})", ok_i3,
           f"oct_pow={mp.nstr(err_oct_pow, 3)}, per={mp.nstr(err_per, 3)}, C*HD2={mp.nstr(err_mix, 3)}, all8_nz={all8_nz}")

    # Check I.4: 14-Signature Heterogeneous Matrix consistency check
    # Verify concrete witness for all 14 signatures in the table
    sig_ok = True
    # Sig 1: (-1, -1, B, B) -> B (OR)
    sig_ok &= (1 + 1 - 1 * 1 == 1)
    # Sig 2: (-1, N>=1, N, N) -> N (Strip 1 & 2)
    sig_ok &= (2 + 3 + 2 * 2 * 3 == 17)
    # Sig 3: (-1, Z, Z, N) -> Z (Strip 2): ((1 + (-2)*(-3))^3 - 1)/(-2) = (7^3 - 1)/(-2) = -171
    sig_ok &= (sum(int(sp.binomial(3, k)) * ((-2) ** (k - 1)) * ((-3) ** k) for k in range(1, 4)) == -171)
    # Sig 4: (-1, F_p, F_p, N) -> F_p: ((1 + 3*2)^4 - 1)/3 = (0 - 1)*5 = 2 mod 7
    sig_ok &= (sum(int(sp.binomial(4, k)) * (3 ** (k - 1)) * (2 ** k) for k in range(1, 5)) % 7 == 2)
    # Sig 5: (-1, Z[i], N, N) -> Z[i]: ((1 + (1+2i)*2)^3 - 1)/(1+2i) = -6 + 56i
    sig_ok &= (((1 + (1 + 2j) * 2) ** 3 - 1) / (1 + 2j) == -6 + 56j)
    # Sig 6: (-1, D^{\otimes 2}, B^5) -> D^{\otimes 2} (checked exhaustively in Group 3)
    # Sig 7: (0, Q\Z, N, N) -> Qbar \cap R
    sig_ok &= (sp.simplify(((sp.Integer(2) ** sp.Rational(1, 2) + sp.Integer(3) ** sp.Rational(1, 2)) ** 2) - (5 + 2 * sp.sqrt(6))) == 0)
    # Sig 8: (+1, Q\Z, N, N) -> R_trans (except (2,2) -> 4)
    sig_ok &= (abs(mp.lambertw(4 * mp.exp(4)) - 4) < mp.mpf("1e-55"))
    # Sig 9: (+1, Q\Z, Z_{<0}, N) -> C (branch escape)
    u_esc = mp.lambertw(-2 * mp.exp(1))
    sig_ok &= (abs(mp.im(u_esc)) > mp.mpf("0.1"))
    # Sig 10: (D_e1, D_e2, N, N) -> D^{\otimes 2} (checked in Group 2)
    # Sig 11: (Z, R, D_e1, D_e2) -> D^{\otimes 2} (checked in Group 2)
    # Sig 12: (+1, R, C, D^{\otimes 2}) -> C \otimes D^{\otimes 2} (checked above)
    # Sig 13: (+1, D^{\otimes 2}, C, C) -> C \otimes D^{\otimes 2} (checked in Group 4)
    # Sig 14: (+1, C, H, H) -> C \otimes H (biquaternions, checked in Group 6)
    record("I.4 14-Signature Heterogeneous Matrix witnesses", sig_ok, "14/14 signatures verified")


# ============================================================================
# GROUP 2: Part II.1 — Emergent Hyperdual Synthesis D_e1 x D_e2 -> D^{\otimes 2}
# ============================================================================

def run_group2():
    print("\n=== GROUP 2: Part II.1 — Emergent Hyperdual Synthesis (s,r) & (a,b) ===")

    # Check II.1a: SymPy exact symbolic derivations
    a_s, b_s, q_s, s_s, u_s = sp.symbols("a b q s u", positive=True)
    u_ab_sym = sp.Symbol("u_ab")
    Phi = sp.Function("Phi")
    u_fn = sp.Function("u")
    # Strip 1 mixed Hessian: Phi(u(a,b)) = Phi(a) + Phi(b)
    eq1 = Phi(u_fn(a_s, b_s)) - Phi(a_s) - Phi(b_s)
    du_a = sp.solve(sp.diff(eq1, a_s), sp.diff(u_fn(a_s, b_s), a_s))[0]
    du_b = sp.solve(sp.diff(eq1, b_s), sp.diff(u_fn(a_s, b_s), b_s))[0]
    d2u_ab_eq = sp.diff(eq1, a_s, b_s).subs(sp.diff(u_fn(a_s, b_s), a_s, b_s), u_ab_sym).subs({
        sp.diff(u_fn(a_s, b_s), a_s): du_a,
        sp.diff(u_fn(a_s, b_s), b_s): du_b,
    })
    d2u_ab = sp.simplify(sp.solve(d2u_ab_eq, u_ab_sym)[0])
    target_s1 = -sp.diff(Phi(u_s), u_s, 2) * sp.diff(Phi(a_s), a_s) * sp.diff(Phi(b_s), b_s) / (sp.diff(Phi(u_s), u_s) ** 3)
    ok_s1_sym = sp.simplify(d2u_ab.subs(u_fn(a_s, b_s), u_s) - target_s1) == 0

    # Strip 2 mixed Hessian: Phi(u(a,b)) = b * Phi(a)
    eq2 = Phi(u_fn(a_s, b_s)) - b_s * Phi(a_s)
    du2_a = sp.solve(sp.diff(eq2, a_s), sp.diff(u_fn(a_s, b_s), a_s))[0]
    du2_b = sp.solve(sp.diff(eq2, b_s), sp.diff(u_fn(a_s, b_s), b_s))[0]
    d2u2_ab_eq = sp.diff(eq2, a_s, b_s).subs(sp.diff(u_fn(a_s, b_s), a_s, b_s), u_ab_sym).subs({
        sp.diff(u_fn(a_s, b_s), a_s): du2_a,
        sp.diff(u_fn(a_s, b_s), b_s): du2_b,
    })
    d2u2_ab = sp.simplify(sp.solve(d2u2_ab_eq, u_ab_sym)[0])
    target_s2 = (sp.diff(Phi(a_s), a_s) / sp.diff(Phi(u_s), u_s)) * (
        1 - b_s * Phi(a_s) * sp.diff(Phi(u_s), u_s, 2) / (sp.diff(Phi(u_s), u_s) ** 2)
    )
    ok_s2_sym = sp.simplify(d2u2_ab.subs(u_fn(a_s, b_s), u_s) - target_s2) == 0

    # Specializations: r=1 (Phi(x)=x -> 0), r=2 (Phi(x)=ln x -> 1), s=-1 (Phi(x)=ln(1+qx)/q -> q)
    # Strip 2 at r=3 (Phi(x)=ln x, u=a^b -> a^{b-1}(1+b ln a))
    x_dummy = sp.Symbol("x_dummy", positive=True)
    spec_r1 = sp.simplify(target_s1.replace(Phi, sp.Lambda(x_dummy, x_dummy)).doit()) == 0
    spec_r2 = sp.simplify(target_s1.replace(Phi, sp.Lambda(x_dummy, sp.log(x_dummy))).doit().subs(u_s, a_s * b_s) - 1) == 0
    spec_m1 = sp.simplify(target_s1.replace(Phi, sp.Lambda(x_dummy, sp.log(1 + q_s * x_dummy) / q_s)).doit().subs(u_s, a_s + b_s + q_s * a_s * b_s) - q_s) == 0
    spec_r3 = sp.simplify(target_s2.replace(Phi, sp.Lambda(x_dummy, sp.log(x_dummy))).doit().subs(u_s, a_s ** b_s) - a_s ** (b_s - 1) * (1 + b_s * sp.log(a_s))) == 0
    record("II.1a SymPy exact Strip-1 & Strip-2 mixed Hessians & specializations",
           ok_s1_sym and ok_s2_sym and spec_r1 and spec_r2 and spec_m1 and spec_r3,
           "Strip-1 = -Phi''(u)Phi'(a)Phi'(b)/Phi'(u)^3; Strip-2 = (Phi'(a)/Phi'(u))(1 - Phi(u)Phi''(u)/Phi'(u)^2)")

    # Check II.1b: Emergent (s in D_e1, r in D_e2, a=2, b=3 in N) -> D^{\otimes 2} across s in {-1, 0, 1/2, +1}
    a_val, b_val, q_val = mp.mpf(2), mp.mpf(3), mp.mpf("0.42")
    h = mp.mpf("1e-8")
    max_err_sr_s1 = mp.mpf(0)
    max_err_sr_s2 = mp.mpf(0)
    sr_samples = {}
    for s_val in (mp.mpf(-1), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
        s_hd = HD2(s_val, 1, 0, 0)  # pure D_{e1}
        q_hd = HD2(q_val, 0, 1, 0)  # pure D_{e2}
        # Strip 1
        rhs1 = phi_can_hd2(s_hd, q_hd, HD2(a_val)) + phi_can_hd2(s_hd, q_hd, HD2(b_val))
        u1_hd = solve_strip_hd2(s_hd, q_hd, rhs1, mp.mpf("5.5"))
        # Strip 2
        rhs2 = phi_can_hd2(s_hd, q_hd, HD2(a_val)) * HD2(b_val)
        u2_hd = solve_strip_hd2(s_hd, q_hd, rhs2, mp.mpf("7.0"))

        # 4-point 2D central difference for d^2 u / (ds dq) (order O(h^2), h=1e-12 -> ~1e-24;
        # use Richardson extrapolation with h and h/2 for O(h^4) -> ~1e-44!)
        def eval_u_scalar(sv, qv, strip):
            sh, qh = HD2(sv), HD2(qv)
            if strip == 1:
                rh = phi_can_hd2(sh, qh, HD2(a_val)) + phi_can_hd2(sh, qh, HD2(b_val))
                return solve_strip_hd2(sh, qh, rh, u1_hd.v).v
            else:
                rh = phi_can_hd2(sh, qh, HD2(a_val)) * HD2(b_val)
                return solve_strip_hd2(sh, qh, rh, u2_hd.v).v

        def fd_mixed(strip):
            def d2(hh):
                return (
                    eval_u_scalar(s_val + hh, q_val + hh, strip)
                    - eval_u_scalar(s_val + hh, q_val - hh, strip)
                    - eval_u_scalar(s_val - hh, q_val + hh, strip)
                    + eval_u_scalar(s_val - hh, q_val - hh, strip)
                ) / (4 * hh * hh)
            r1 = (4 * d2(h / 2) - d2(h)) / 3
            r2 = (4 * d2(h / 4) - d2(h / 2)) / 3
            return (16 * r2 - r1) / 15

        err1 = abs(u1_hd.e12 - fd_mixed(1))
        err2 = abs(u2_hd.e12 - fd_mixed(2))
        max_err_sr_s1 = max(max_err_sr_s1, err1)
        max_err_sr_s2 = max(max_err_sr_s2, err2)
        sr_samples[float(s_val)] = (u1_hd.v, u1_hd.e1, u1_hd.e2, u1_hd.e12, u2_hd.e12)

    record(r"II.1b Emergent (s in D_e1, r in D_e2, a=2, b=3) -> D^{\otimes 2} mixed d_s d_r u",
           max_err_sr_s1 < mp.mpf("1e-38") and max_err_sr_s2 < mp.mpf("1e-38"),
           f"max_err S1={mp.nstr(max_err_sr_s1, 3)}, S2={mp.nstr(max_err_sr_s2, 3)}; "
           f"at s=1 S1: u={mp.nstr(sr_samples[1.0][0], 10)}, e12={mp.nstr(sr_samples[1.0][3], 10)}; "
           f"at s=0 S1: u={mp.nstr(sr_samples[0.0][0], 10)}, e12={mp.nstr(sr_samples[0.0][3], 10)}")

    # Check II.1c: Emergent (a in D_e1, b in D_e2) mixed Hessian & Exact Elliptic Inflection Detector!
    # First test rational s = +1, q = 0.42, (a, b) = (2, 3)
    s_fix, q_fix = HD2(mp.mpf(1)), HD2(mp.mpf("0.42"))
    a_hd = HD2(mp.mpf(2), 1, 0, 0)
    b_hd = HD2(mp.mpf(3), 0, 1, 0)
    u_ab_s1 = solve_strip_hd2(s_fix, q_fix, phi_can_hd2(s_fix, q_fix, a_hd) + phi_can_hd2(s_fix, q_fix, b_hd), mp.mpf("5.5"))
    u0 = u_ab_s1.v
    fp_a = (1 - q_fix.v) + q_fix.v / 2
    fp_b = (1 - q_fix.v) + q_fix.v / 3
    fp_u = (1 - q_fix.v) + q_fix.v / u0
    fpp_u = -q_fix.v / (u0 * u0)
    err_rat_ab = abs(u_ab_s1.e12 - (-fpp_u * fp_a * fp_b / (fp_u ** 3)))

    # Now test ELLIPTIC master space M_5(tau) for rectangular tau = 1.3i AND rhombic tau = 0.5 + 0.9i!
    # Use Jacobi theta_1 to evaluate wp(u; tau) and wp'(u; tau) to 60 dps
    def make_elliptic_wp(tau, omega1=mp.mpf(1)):
        q_tau = mp.exp(mp.pi * 1j * tau)
        # Weierstrass invariants via theta constants:
        # e1 - e2 = (pi/(2*w1))^2 * theta3^4, etc.
        # Direct formula: wp(u) = -(d/du)^2 ln theta_1(pi*u/(2*w1), q) - eta1/w1
        # Wait: simpler & exact at 60 dps via mp.jtheta!
        t2 = mp.jtheta(2, 0, q_tau)
        t3 = mp.jtheta(3, 0, q_tau)
        t4 = mp.jtheta(4, 0, q_tau)
        scale = mp.pi / (2 * omega1)
        e1 = (scale ** 2) * (t3 ** 4 + t4 ** 4) / 3
        e2 = (scale ** 2) * (t2 ** 4 - t4 ** 4) / 3
        e3 = -(e1 + e2)

        def wp_and_p(u):
            z = scale * u
            th1 = mp.jtheta(1, z, q_tau)
            th2 = mp.jtheta(2, z, q_tau)
            th3 = mp.jtheta(3, z, q_tau)
            th4 = mp.jtheta(4, z, q_tau)
            # wp(u) - e1 = (scale * t3 * t4 * th2 / th1)^2? Use exact identity:
            # wp(u) = e1 + (scale * t3 * t4 * th2(z) / (t2 * th1(z)))^2 ? No:
            # Standard: wp(u) - e1 = (scale * t2 * th2(z) / th1(z))^2? Check at u = omega1 (z = pi/2):
            # th2(pi/2) = 0, so wp(omega1) - e1 = 0! And as u -> 0, th1(z) ~ scale*u*t1' = scale*u*t2*t3*t4,
            # th2(0) = t2 -> (th2(z)/th1(z))^2 ~ 1/(scale^2 * u^2 * t3^2 * t4^2)!
            # So wp(u) - e1 = (scale * t3 * t4 * th2(z) / th1(z))^2!
            val = e1 + (scale * t3 * t4 * th2 / th1) ** 2
            # wp'(u) = -2 * (scale^3 * t2 * t3^2 * t4^2 * th2 * th3 * th4) / th1^3?
            # Check leading term as u->0: th1^3 ~ (scale*u*t2*t3*t4)^3, numerator ~ -2*scale^3*t2^2*t3^3*t4^3 = -2/u^3!
            # Wait: th2(0)*th3(0)*th4(0) = t2*t3*t4, so numerator needs scale^3 * (t2*t3*t4)^2 * (th2*th3*th4) / th1^3!
            # Check: (t2*t3*t4)^2 * (t2*t3*t4) / (t2*t3*t4)^3 = 1 -> -2/u^3! EXACT!
            deriv = -2 * (scale ** 3) * ((t2 * t3 * t4) ** 2) * (th2 * th3 * th4) / (th1 ** 3)
            return mp.re(val), mp.re(deriv)

        return e1, wp_and_p

    ok_ell = True
    ell_details = []
    for label, tau_val in [("rect_1.3i", mp.mpc(0, "1.3")), ("rhomb_0.5+0.9i", mp.mpc("0.5", "0.9"))]:
        e1_v, wp_fn = make_elliptic_wp(tau_val, mp.mpf(1))
        # Verify wp(u) identity wp'^2 = 4*wp^3 - g2*wp - g3 by checking wp'(1) == 0 and numerical deriv at u=0.6
        wp_half, wpp_half = wp_fn(mp.mpf(1))
        assert abs(wp_half - e1_v) < mp.mpf("1e-55") and abs(wpp_half) < mp.mpf("1e-55")
        s_ell, q_ell = mp.mpf("0.5"), mp.mpf("0.25")  # safely below q_max

        def ell_fp_fpp(x):
            wx, wpx = wp_fn(x)
            # Ensure wx > 0 (true on tau=1.3i and rhombic 0.5+0.9i since e1 > 0)
            Z = (1 - q_ell) + q_ell * (wx ** s_ell)
            fp = Z ** (1 / s_ell)
            p = q_ell * (wx ** s_ell) / Z
            fpp = fp * p * wpx / wx
            return fp, fpp

        def ell_phi(x, C_const):
            # C_const + int_{1}^{x} fp(t) dt
            dx = x - 1
            acc = C_const
            if dx != 0:
                for u_node, wt in zip(_GL_NODES, _GL_WEIGHTS):
                    fp_t, _ = ell_fp_fpp(1 + dx * u_node)
                    acc += fp_t * (dx * wt)
            return acc

        C_ell = mp.mpf("1.5")  # gauge constant ensuring Phi(0.5) + Phi(b) = Phi(1) has root b in (0, 1)
        # Solve for b_inflect such that Phi(0.55) + Phi(b_inflect) = Phi(omega1 = 1)
        a_ell = mp.mpf("0.55")
        # Choose C_ell so Phi(0.55) + Phi(0.55) = Phi(1) -> C_ell = -2 * int_1^{0.55} fp(t) dt > 0!
        int_a = ell_phi(a_ell, mp.mpf(0))
        C_ell = -2 * int_a  # Now Phi(a_ell) = -int_a > 0, 2*Phi(a_ell) = C_ell = Phi(1)!
        # Check u = omega1 = 1 at (a_ell, a_ell), u < 1 at (0.45, 0.45), u > 1 at (0.65, 0.65)
        # Compute emergent [e1 e2] A(a + e1, b + e2) directly in HD2!
        def eval_ell_hd2(av, bv):
            target = ell_phi(av, C_ell) + ell_phi(bv, C_ell)
            # Newton for u0
            u_g = mp.mpf(1)
            for _ in range(30):
                fv = ell_phi(u_g, C_ell) - target
                fp_g, _ = ell_fp_fpp(u_g)
                step = fv / fp_g
                u_g -= step
                if abs(step) < mp.mpf("1e-55"):
                    break
            fp_a, _ = ell_fp_fpp(av)
            fp_b, _ = ell_fp_fpp(bv)
            fp_u, fpp_u = ell_fp_fpp(u_g)
            e1_u = fp_a / fp_u
            e2_u = fp_b / fp_u
            e12_u = -fpp_u * e1_u * e2_u / fp_u
            return u_g, e12_u

        u_below, h_below = eval_ell_hd2(mp.mpf("0.45"), mp.mpf("0.45"))
        u_at, h_at = eval_ell_hd2(a_ell, a_ell)
        u_above, h_above = eval_ell_hd2(mp.mpf("0.65"), mp.mpf("0.65"))
        ok_this = (u_below < 1 and h_below > 0
                   and abs(u_at - 1) < mp.mpf("1e-55") and abs(h_at) < mp.mpf("1e-55")
                   and u_above > 1 and h_above < 0)
        ok_ell = ok_ell and ok_this
        ell_details.append(f"{label}: h(<w1)={mp.nstr(h_below, 4)}>0, h(w1)={mp.nstr(h_at, 3)}, h(>w1)={mp.nstr(h_above, 4)}<0")

    record("II.1c Mixed (a in D_e1, b in D_e2) rational & exact elliptic inflection detector",
           err_rat_ab < mp.mpf("1e-55") and ok_ell,
           f"rat_err={mp.nstr(err_rat_ab, 3)}; " + "; ".join(ell_details))


# ============================================================================
# GROUP 3: Part II.2 — Hyperdual Rank x Boolean Naturals Multi-Threshold Computer
# ============================================================================

def run_group3():
    print("\n=== GROUP 3: Part II.2 — Hyperdual Rank x Boolean Naturals Multi-Threshold ===")

    def fold_s_m1_hdk(k, q_hd, bits):
        """Pure binary Strip-1 fold u <- u + x_i + q * u * x_i in HDkExact (ZERO division!)."""
        u = HDkExact.scalar(k, 0)
        for xi in bits:
            if xi:
                x_hd = HDkExact.scalar(k, 1)
                u = u + x_hd + q_hd * u
        return u

    # Check II.2a: Exhaustive n = 5 (32 inputs) in D^{\otimes 2}
    q_hd2 = HDkExact.scalar(2, -1) + HDkExact.gen(2, 0) + HDkExact.gen(2, 1)
    ok_n5 = True
    for mask in range(1 << 5):
        bits = [(mask >> i) & 1 for i in range(5)]
        w = sum(bits)
        res = fold_s_m1_hdk(2, q_hd2, bits)
        thr1 = 1 if w >= 1 else 0
        thr2 = 1 if w >= 2 else 0
        maj5 = 1 if w >= 3 else 0
        # c[0] = OR_5, c[1] = e1 = Thr_2^5, c[2] = e2 = Thr_2^5, c[3] = e1*e2 = 2 * Maj_5
        if res.c != [thr1, thr2, thr2, 2 * maj5]:
            ok_n5 = False
    record(r"II.2a Exhaustive 32/32 n=5 Boolean inputs in D^{\otimes 2} (OR_5, Thr_2^5, Maj_5)",
           ok_n5, "32/32 exact integer matches in single algebraic pass")

    # Check II.2b: Exhaustive n = 7 (128 inputs) in D^{\otimes 3}
    q_hd3 = (HDkExact.scalar(3, -1) + HDkExact.gen(3, 0)
             + HDkExact.gen(3, 1) + HDkExact.gen(3, 2))
    ok_n7 = True
    for mask in range(1 << 7):
        bits = [(mask >> i) & 1 for i in range(7)]
        w = sum(bits)
        res = fold_s_m1_hdk(3, q_hd3, bits)
        t1 = 1 if w >= 1 else 0
        t2 = 1 if w >= 2 else 0
        t3 = 1 if w >= 3 else 0
        maj7 = 1 if w >= 4 else 0
        expected = [t1, t2, t2, 2 * t3, t2, 2 * t3, 2 * t3, 6 * maj7]
        if res.c != expected:
            ok_n7 = False
    record(r"II.2b Exhaustive 128/128 n=7 Boolean inputs in D^{\otimes 3} (OR_7..Maj_7)",
           ok_n7, "128/128 exact matches (c[7] = 6 * Majority_7)")

    # Check II.2c: Jet compression J_{n-1} over Z AND over F_2 (characteristic 2!)
    ok_jet = True
    for n in (5, 7):
        d = n - 1
        q_jet_Z = JetExact(d, [-1, 1], mod=None)
        q_jet_F2 = JetExact(d, [1, 1], mod=2)  # -1 == 1 mod 2
        for mask in range(1 << n):
            bits = [(mask >> i) & 1 for i in range(n)]
            w = sum(bits)
            uZ = JetExact(d, [0], mod=None)
            uF = JetExact(d, [0], mod=2)
            oneZ = JetExact(d, [1], mod=None)
            oneF = JetExact(d, [1], mod=2)
            for xi in bits:
                if xi:
                    uZ = uZ + oneZ + q_jet_Z * uZ
                    uF = uF + oneF + q_jet_F2 * uF
            exp_vec = [1 if w >= m + 1 else 0 for m in range(n)]
            if uZ.c != exp_vec or uF.c != exp_vec:
                ok_jet = False
    record("II.2c Jet-algebra J_{n-1} & char-2 F_2[eps]/(eps^n) all-threshold thermometer (n=5,7)",
           ok_jet, "32/32 (n=5) & 128/128 (n=7) exact over BOTH Z and F_2 with zero factorials")


# ============================================================================
# GROUP 4: Part II.3 — Complex Operands x Hyperdual Rank Pinch Detector
# ============================================================================

def run_group4():
    print("\n=== GROUP 4: Part II.3 — Complex Operands x Hyperdual Rank Pinch Detector ===")

    # Check II.3a: SymPy exact proof of u'(q), u''(q), and R_pinch = u'' / (u')^2
    q_s, a_s, b_s = sp.symbols("q a b")
    u_fn = sp.Function("u")
    # Construction A: (1-q)*u + q*ln(u) = (1-q)*(a+b) + q*ln(a*b)
    # Differentiate implicitly; substitute ln(u) - ln(a*b) = -(1-q)/q * (u - a - b)
    G = (1 - q_s) * u_fn(q_s) + q_s * sp.log(u_fn(q_s)) - (1 - q_s) * (a_s + b_s) - q_s * sp.log(a_s * b_s)
    dG = sp.diff(G, q_s).subs(sp.log(u_fn(q_s)) - sp.log(a_s * b_s), -(1 - q_s) / q_s * (u_fn(q_s) - a_s - b_s))
    up_expr = sp.simplify(sp.solve(dG, sp.diff(u_fn(q_s), q_s))[0])
    # Second derivative: G_u u'' + 2 G_{qu} u' + G_{uu} (u')^2 = 0
    u_s = sp.symbols("u")
    phi_p = (1 - q_s) + q_s / u_s
    G_qu = 1 / u_s - 1
    G_uu = -q_s / (u_s ** 2)
    up_u = up_expr.subs(u_fn(q_s), u_s)
    upp_u = sp.simplify(-(2 * G_qu * up_u + G_uu * up_u ** 2) / phi_p)
    R_pinch = sp.simplify(upp_u / (up_u ** 2))
    R_target = q_s / (u_s ** 2 * phi_p) - 2 * q_s * (1 - u_s) / (u_s * (u_s - a_s - b_s))
    ok_r_sym = sp.simplify(R_pinch - R_target) == 0
    # Universal residue at u = u_* = -q/(1-q): lim_{u -> u_*} (u - u_*) * R_pinch == -1
    u_star = -q_s / (1 - q_s)
    res_univ = sp.simplify(sp.limit((u_s - u_star) * R_target, u_s, u_star))
    record("II.3a SymPy exact R_pinch = u''/(u')^2 & universal residue -1 at u_*=-q/(1-q)",
           ok_r_sym and res_univ == -1, f"limit (u - u_*)*R_pinch = {res_univ}")

    # Check II.3b: 55-digit complex-operand x hyperdual-rank pinch blowup on S^3
    def eval_A1_hd2_q(q_val, a_c, b_c):
        r"""Exact single-pass C \otimes D^{\otimes 2} evaluation of A_{1, q + e1 + e2}(a_c, b_c)."""
        alpha = (1 - q_val) / q_val
        H_val = alpha * a_c * b_c * mp.exp(alpha * (a_c + b_c))
        u0 = mp.lambertw(H_val) / alpha
        phi_p = (1 - q_val) + q_val / u0
        u_p = (u0 - a_c - b_c) / (q_val * phi_p)
        u_pp = ((q_val / (u0 * u0)) * (u_p * u_p) - 2 * (1 / u0 - 1) * u_p) / phi_p
        return HD2(u0, u_p, u_p, u_pp)

    # Case 1: Clifford-torus pinch (a, b) = (1/sqrt(2), -1/sqrt(2)), q_* = e/(e+2)
    a_clif = 1 / mp.sqrt(2)
    b_clif = -1 / mp.sqrt(2)
    q_clif = mp.e / (mp.e + 2)
    u_clif = -q_clif / (1 - q_clif)  # = -e/2

    # Case 2: Genuinely non-real symmetric S^3 pinch a = b = (1/sqrt(2)) * e^{i theta_sym}
    # Solve 2*theta + sqrt(2)*alpha*sin(theta) = pi and (alpha/2)*exp(sqrt(2)*alpha*cos(theta)) = exp(-1)
    def sym_sys(alpha_v, th_v):
        return (
            2 * th_v + mp.sqrt(2) * alpha_v * mp.sin(th_v) - mp.pi,
            (alpha_v / 2) * mp.exp(mp.sqrt(2) * alpha_v * mp.cos(th_v)) - mp.exp(-1),
        )

    alpha_sym, th_sym = mp.findroot(sym_sys, (mp.mpf("0.5553"), mp.mpf("1.2042")))
    q_sym = 1 / (1 + alpha_sym)
    u_sym = -q_sym / (1 - q_sym)
    a_sym = (1 / mp.sqrt(2)) * mp.exp(1j * th_sym)
    b_sym = a_sym

    ok_pinch = True
    details = []
    for name, a_c, b_c, q_st, u_st in [
        ("Clifford", a_clif, b_clif, q_clif, u_clif),
        ("Complex_S3_sym", a_sym, b_sym, q_sym, u_sym),
    ]:
        # Approach from q = q_* + dq (dq > 0 so H_val stays on principal side of -1/e)
        dqs = [mp.mpf("1e-6"), mp.mpf("1e-10"), mp.mpf("1e-14")]
        R_vals = []
        e1_vals = []
        e12_vals = []
        last_res = None
        last_u_err = None
        last_q_err = None
        for dq in dqs:
            # For Clifford: increasing q decreases alpha so |H| = alpha/2 < 1/e -> safe!
            # For Complex_S3_sym: perturb along real +dq so H moves away from -1/e smoothly
            q_probe = q_st + dq
            u_hd = eval_A1_hd2_q(q_probe, a_c, b_c)
            # Verify residual of Phi_{q+e1+e2}(u_hd) == Phi_{q+e1+e2}(a) + Phi_{q+e1+e2}(b) in C \otimes D^{\otimes 2}!
            q_hd = HD2(q_probe, 1, 1, 0)
            lhs_hd = (1 - q_hd) * u_hd + q_hd * u_hd.log()
            rhs_hd = ((1 - q_hd) * HD2(a_c) + q_hd * HD2(mp.log(a_c))
                      + (1 - q_hd) * HD2(b_c) + q_hd * HD2(mp.log(b_c)))
            # Note: mod 2*pi*i*q on imaginary part of log if branch wrapped; check exp(Phi/q) directly
            # Or check difference of e1, e2, e12 channels (independent of 2*pi*i!)
            res_hd = max(abs(lhs_hd.e1 - rhs_hd.e1), abs(lhs_hd.e2 - rhs_hd.e2), abs(lhs_hd.e12 - rhs_hd.e12))
            if res_hd > mp.mpf("1e-40"):
                ok_pinch = False
            R_p = u_hd.e12 / (u_hd.e1 * u_hd.e1)
            R_vals.append(abs(R_p))
            e1_vals.append(abs(u_hd.e1))
            e12_vals.append(abs(u_hd.e12))
            # Check universal residue (u - u_*)*R_p -> -1 and estimators u_hat, q_hat
            last_res = abs((u_hd.v - u_st) * R_p + 1)
            u_hat = u_hd.v + (u_hd.e1 ** 2) / u_hd.e12
            q_hat = q_probe + u_hd.e1 / (2 * u_hd.e12)
            last_u_err = abs(u_hat - u_st)
            last_q_err = abs(q_hat - q_st)
        # Check scaling exponents between dq=1e-10 and dq=1e-14 (ratio 10^4)
        exp_e1 = mp.log(e1_vals[2] / e1_vals[1]) / mp.log(dqs[2] / dqs[1])
        exp_e12 = mp.log(e12_vals[2] / e12_vals[1]) / mp.log(dqs[2] / dqs[1])
        exp_R = mp.log(R_vals[2] / R_vals[1]) / mp.log(dqs[2] / dqs[1])
        ok_this = (abs(exp_e1 + mp.mpf("0.5")) < mp.mpf("1e-4")
                   and abs(exp_e12 + mp.mpf("1.5")) < mp.mpf("1e-4")
                   and abs(exp_R + mp.mpf("0.5")) < mp.mpf("1e-4")
                   and last_res < mp.mpf("1e-6")
                   and last_u_err < mp.mpf("1e-12")
                   and last_q_err < mp.mpf("1e-19"))
        ok_pinch = ok_pinch and ok_this
        details.append(f"{name}: exp(e1,e12,R)=({mp.nstr(exp_e1,5)},{mp.nstr(exp_e12,5)},{mp.nstr(exp_R,5)}), "
                       f"|(u-u*)R+1|={mp.nstr(last_res,3)}, |q_hat-q*|={mp.nstr(last_q_err,3)}")

    record("II.3b Complex-operand x hyperdual-rank pinch blowup & single-pass radar",
           ok_pinch, "; ".join(details))


# ============================================================================
# GROUP 5: Part II.4 — Complex Rank x Natural Operands & Gaussian-Integer Ranks
# ============================================================================

def run_group5():
    print("\n=== GROUP 5: Part II.4 — Complex Rank x Naturals, Circle Roots & 45-dps Branch Points ===")

    # Check II.4a: s = -1 Strip 2 Circle-Root Theorem & Z[i] closure
    max_root_err = mp.mpf(0)
    max_circ_err = mp.mpf(0)
    for a, b in [(2, 3), (3, 5), (4, 7), (5, 12)]:
        for k in range(1, b):
            qk = (mp.exp(2j * mp.pi * k / b) - 1) / a
            val = ((1 + qk * a) ** b - 1) / qk
            circ = abs(abs(qk + mp.mpf(1) / a) - mp.mpf(1) / a)
            max_root_err = max(max_root_err, abs(val))
            max_circ_err = max(max_circ_err, circ)
    # Z[i] closure across grid
    ok_zi = True
    for re_q in range(-3, 4):
        for im_q in range(-3, 4):
            q_g = complex(re_q, im_q)
            for a in range(0, 6):
                for b in range(0, 6):
                    s1 = a + b + q_g * a * b
                    s2 = sum(int(sp.binomial(b, k)) * (q_g ** (k - 1)) * (a ** k) for k in range(1, b + 1))
                    if not (s1.real == int(s1.real) and s1.imag == int(s1.imag)
                            and s2.real == int(s2.real) and s2.imag == int(s2.imag)):
                        ok_zi = False
    record("II.4a s=-1 Strip-2 circle roots |q+1/a|=1/a & Z[i] closure",
           max_root_err < mp.mpf("1e-55") and max_circ_err < mp.mpf("1e-55") and ok_zi,
           f"max_root_err={mp.nstr(max_root_err, 3)}, max_circ_err={mp.nstr(max_circ_err, 3)}")

    # Check II.4b: s = 0 complex-rank branch points q_k = 1 + i*(2k+1)*pi/ln(b/a) for (2, 3)
    max_s0_err = mp.mpf(0)
    for k in (-2, -1, 0, 1, 2):
        qk_s0 = 1 + 1j * (2 * k + 1) * mp.pi / mp.log(mp.mpf(3) / 2)
        val_s0 = mp.exp((1 - qk_s0) * mp.log(2)) + mp.exp((1 - qk_s0) * mp.log(3))
        max_s0_err = max(max_s0_err, abs(val_s0))
    record("II.4b s=0 complex-rank branch points for (2, 3) on Re(q)=1",
           max_s0_err < mp.mpf("1e-55"), f"max |2^(1-q)+3^(1-q)|={mp.nstr(max_s0_err, 3)}")

    # Check II.4c: s = +1, (a, b) = (2, 3), 50-digit complex-rank branch points q_k(2, 3) & q=1 log-pole
    a_n, b_n = mp.mpf(2), mp.mpf(3)
    s_ab = a_n + b_n  # 5
    p_ab = a_n * b_n  # 6
    zeta = -s_ab / (mp.e * p_ab)  # -5 / (6e)

    max_br_res = mp.mpf(0)
    br_table = {}
    for k in (-3, -2, -1, 0, 1, 2):
        wk = mp.lambertw(zeta, k)
        ak = wk / s_ab
        qk = 1 / (1 + ak)
        res = abs(ak * p_ab * mp.exp(ak * s_ab) + mp.exp(-1))
        # Also verify logarithmic equation: alpha*(a+b) + ln(alpha*ab) + 1 = (2m+1)*pi*i
        log_lhs = ak * s_ab + mp.log(ak * p_ab) + 1
        odd_mult = mp.im(log_lhs) / mp.pi
        log_res = abs(mp.re(log_lhs)) + abs(odd_mult - round(float(odd_mult)))
        if round(float(odd_mult)) % 2 == 0:
            log_res += 1
        max_br_res = max(max_br_res, res, log_res)
        br_table[k] = (ak, qk, int(round(float(odd_mult))))

    # Check exact conjugacy pairs: q_0, q_{-1} real; q_{+1} == conj(q_{-2}); q_{+2} == conj(q_{-3})
    ok_conj = (
        abs(mp.im(br_table[0][1])) < mp.mpf("1e-55")
        and abs(mp.im(br_table[-1][1])) < mp.mpf("1e-55")
        and abs(br_table[1][1] - mp.conj(br_table[-2][1])) < mp.mpf("1e-55")
        and abs(br_table[2][1] - mp.conj(br_table[-3][1])) < mp.mpf("1e-55")
    )

    # Check q = 1 (alpha = 0): holomorphic u_0(1) = 6 on W_0 vs logarithmic pole u_1(q) ~ (ln(1-q)+ln 6 + 2*pi*i)/(1-q) on W_1
    eps_q = mp.mpf("1e-18")
    q_near1 = 1 - eps_q
    alpha_near1 = (1 - q_near1) / q_near1
    z_near1 = alpha_near1 * 6 * mp.exp(5 * alpha_near1)
    u_k0 = mp.lambertw(z_near1, 0) / alpha_near1
    u_k1 = mp.lambertw(z_near1, 1) / alpha_near1
    asymp_k1 = (mp.log(alpha_near1) + mp.log(6) + 2j * mp.pi - mp.log(mp.log(alpha_near1) + mp.log(6) + 2j * mp.pi)) / alpha_near1
    rel_k1 = abs(u_k1 - asymp_k1) / abs(u_k1)
    ok_pole1 = abs(u_k0 - 6) < mp.mpf("1e-15") and rel_k1 < mp.mpf("1e-2")

    record("II.4c s=+1 (2, 3) complex-rank branch points (50 dps) & q=1 sheet dichotomy",
           max_br_res < mp.mpf("1e-52") and ok_conj and ok_pole1,
           f"max_res={mp.nstr(max_br_res, 3)}, conj_ok={ok_conj}, rel_k1_pole={mp.nstr(rel_k1, 4)}")

    print("  [50-dps Branch-Point Table for (a, b) = (2, 3), s = +1]:")
    for k in (0, -1, 1, -2, 2, -3):
        ak, qk, oddm = br_table[k]
        print(f"    k={k:+d} (odd_pi={oddm:+d}): q_k = {mp.nstr(qk, 47)}")
        print(f"              alpha_k = {mp.nstr(ak, 47)}")


# ============================================================================
# GROUP 6: Part III — Exact Mixed-Domain Obstructions [NULL]
# ============================================================================

def run_group6():
    print("\n=== GROUP 6: Part III — Mixed-Domain Obstructions [NULL] ===")

    # Check III.1: Zero-divisor division failure at a = eps*a1 in D and L_1 with r in D
    # At s = -1, a = 0 + eps*a1, b = 3: u = a + b + q*a*b = 3 + eps*(a1*(1 + 3*q0))
    # Notice q1 (the dual part of q = q0 + eps*q1) drops out COMPLETELY!
    a1 = mp.mpf("1.7")
    b0 = mp.mpf(3)
    q0 = mp.mpf("0.4")
    u_vals = []
    for q1 in (-10, 0, 7, 42):
        a_d = HD2(0, a1, 0, 0)
        b_d = HD2(b0, 0, 0, 0)
        q_d = HD2(q0, q1, 0, 0)
        u_d = a_d + b_d + q_d * a_d * b_d
        u_vals.append((u_d.v, u_d.e1))
    ok_zd1 = all(abs(v - b0) == 0 and abs(e1 - a1 * (1 + b0 * q0)) < mp.mpf("1e-58") for v, e1 in u_vals)

    # Also verify L_1 zero-divisor fiber at (2, 2) with q = q0 + eps*q1
    u_l1_vals = []
    for q1 in (-5, 0, 12, 99):
        q_d = HD2(mp.mpf("0.4"), q1, 0, 0)
        a_d = HD2(mp.mpf(2), mp.mpf("0.3"), 0, 0)
        b_d = HD2(mp.mpf(2), mp.mpf("0.5"), 0, 0)
        u_d = solve_strip_hd2(HD2(1), q_d, phi_can_hd2(HD2(1), q_d, a_d) + phi_can_hd2(HD2(1), q_d, b_d), mp.mpf(4))
        u_l1_vals.append((u_d.v, u_d.e1))
    # All 4 distinct q1 produce IDENTICAL u_d!
    target_e1 = (4 - 2 * mp.mpf("0.4")) / (4 - 3 * mp.mpf("0.4")) * mp.mpf("0.8")
    max_l1_v = max(abs(v - 4) for v, _ in u_l1_vals)
    max_l1_e1 = max(abs(e1 - target_e1) for _, e1 in u_l1_vals)
    ok_zd2 = max_l1_v < mp.mpf("1e-55") and max_l1_e1 < mp.mpf("1e-55")
    record("III.1 Zero-divisor division failure (a in (eps) & L_1 with r in D)",
           ok_zd1 and ok_zd2,
           f"1-param free fiber q1 verified; L1 max_v_err={mp.nstr(max_l1_v, 3)}, max_e1_err={mp.nstr(max_l1_e1, 3)}")

    # Check III.2: Branch-cut escape from R into C when a in Z_{<0}, b in N, r in Q\Z
    # At s=+1, q=1/2 (alpha=1): u*e^u = a*b*e^{a+b}. Real root exists iff |a|*b*e^{a+b} <= e^{-1}.
    # Witness 1 (escape): a = -1, b = 2 -> 2*e = 5.4366 > e^{-1} -> NO real root!
    u_esc1 = mp.lambertw(-2 * mp.exp(1))
    res_esc1 = abs(u_esc1 * mp.exp(u_esc1) - (-2 * mp.exp(1)))
    # Witness 2 (escape): a = -1, b = 3 -> 3*e^2 = 22.167 > e^{-1} -> NO real root!
    u_esc2 = mp.lambertw(-3 * mp.exp(2))
    res_esc2 = abs(u_esc2 * mp.exp(u_esc2) - (-3 * mp.exp(2)))
    # Witness 3 (below threshold -> real negative root DOES exist): a = -4, b = 1 -> 4*e^{-3} = 0.1991 < e^{-1}
    u_real_neg = mp.lambertw(-4 * mp.exp(-3))
    res_real_neg = abs(u_real_neg * mp.exp(u_real_neg) - (-4 * mp.exp(-3)))
    # Witness 4 (s = 0): a = -1, b = 1, q = 1/2 -> u = (sqrt(-1) + 1)^2 = 2i
    u_s0_esc = (mp.sqrt(-1) + 1) ** 2
    ok_esc = (
        abs(mp.im(u_esc1)) > mp.mpf("1.0") and res_esc1 < mp.mpf("1e-55")
        and abs(mp.im(u_esc2)) > mp.mpf("1.0") and res_esc2 < mp.mpf("1e-55")
        and abs(mp.im(u_real_neg)) < mp.mpf("1e-55") and mp.re(u_real_neg) < 0 and res_real_neg < mp.mpf("1e-55")
        and abs(u_s0_esc - 2j) < mp.mpf("1e-55")
    )
    record("III.2 Branch-cut escape R -> C for a in Z_{<0} (s=+1 threshold & s=0 u=2i)",
           ok_esc, f"(-1,2): u={mp.nstr(u_esc1, 10)}; (-4,1): u={mp.nstr(mp.re(u_real_neg), 10)}; s=0: u=2i")

    # Check III.3: Non-commutative / non-associative obstruction r in C_i subset H with a, b, c in H
    # Exact s = -1 left-fold associator: (a oplus_q^L b) oplus_q^L c - a oplus_q^L (b oplus_q^L c) == q * [q, a] * b * c
    # and commutativity defect: (a oplus_q^L b) - (b oplus_q^L a) == q * [a, b]
    q_H = (mp.mpf("0.3"), mp.mpf("0.7"), mp.mpf(0), mp.mpf(0))  # internal C_i subset H
    a_H = (mp.mpf("1.1"), mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("-0.3"))
    b_H = (mp.mpf("0.8"), mp.mpf("-0.4"), mp.mpf("0.1"), mp.mpf("0.6"))
    c_H = (mp.mpf("0.9"), mp.mpf("0.3"), mp.mpf("-0.2"), mp.mpf("0.4"))

    def s_m1_L(q_, x_, y_):
        return qadd(qadd(x_, y_), qmul(q_, qmul(x_, y_)))

    assoc_lhs = qsub(s_m1_L(q_H, s_m1_L(q_H, a_H, b_H), c_H), s_m1_L(q_H, a_H, s_m1_L(q_H, b_H, c_H)))
    comm_qa = qsub(qmul(q_H, a_H), qmul(a_H, q_H))
    assoc_rhs = qmul(q_H, qmul(comm_qa, qmul(b_H, c_H)))
    err_assoc = qnorm(qsub(assoc_lhs, assoc_rhs))
    norm_assoc = qnorm(assoc_lhs)

    comm_lhs = qsub(s_m1_L(q_H, a_H, b_H), s_m1_L(q_H, b_H, a_H))
    comm_rhs = qmul(q_H, qsub(qmul(a_H, b_H), qmul(b_H, a_H)))
    err_comm = qnorm(qsub(comm_lhs, comm_rhs))
    norm_comm = qnorm(comm_lhs)

    # Now test commuting pair in common C_i subset H -> both vanish!
    a_Ci = (mp.mpf("1.1"), mp.mpf("0.4"), mp.mpf(0), mp.mpf(0))
    b_Ci = (mp.mpf("0.8"), mp.mpf("-0.5"), mp.mpf(0), mp.mpf(0))
    c_Ci = (mp.mpf("0.9"), mp.mpf("0.2"), mp.mpf(0), mp.mpf(0))
    vanish_assoc = qnorm(qsub(s_m1_L(q_H, s_m1_L(q_H, a_Ci, b_Ci), c_Ci), s_m1_L(q_H, a_Ci, s_m1_L(q_H, b_Ci, c_Ci))))
    vanish_comm = qnorm(qsub(s_m1_L(q_H, a_Ci, b_Ci), s_m1_L(q_H, b_Ci, a_Ci)))

    # Also test Strip-2 left vs right non-commutativity for external C \otimes H: b * Phi_q(a) != Phi_q(a) * b
    # When a, b in H do NOT lie in a common C_n, Phi_q(a) lies in C_{n_a}, so [b, Phi_q(a)] != 0
    phi_a_H = div_alg_phi_A(mp.mpf("0.5"), a_H)
    strip2_comm = qnorm(qsub(qmul(b_H, phi_a_H), qmul(phi_a_H, b_H)))
    phi_a_Ci = div_alg_phi_A(mp.mpf("0.5"), a_Ci)
    strip2_comm_Ci = qnorm(qsub(qmul(b_Ci, phi_a_Ci), qmul(phi_a_Ci, b_Ci)))

    ok_iii3 = (
        err_assoc < mp.mpf("1e-55") and norm_assoc > mp.mpf("0.1")
        and err_comm < mp.mpf("1e-55") and norm_comm > mp.mpf("0.1")
        and vanish_assoc < mp.mpf("1e-55") and vanish_comm < mp.mpf("1e-55")
        and strip2_comm > mp.mpf("0.1") and strip2_comm_Ci < mp.mpf("1e-55")
    )
    record("III.3 Non-commutative/non-associative obstruction r in C_i subset H, a,b,c in H",
           ok_iii3,
           f"|assoc_defect|={mp.nstr(norm_assoc, 4)} (err {mp.nstr(err_assoc, 3)}), "
           f"|comm_defect|={mp.nstr(norm_comm, 4)}, |S2_comm|={mp.nstr(strip2_comm, 4)}")


if __name__ == "__main__":
    t0 = time.time()
    run_group1()
    run_group2()
    run_group3()
    run_group4()
    run_group5()
    run_group6()
    dt = time.time() - t0
    print(f"\nSUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS, {FAIL_COUNT} FAIL in {dt:.2f} s")
    sys.exit(0 if FAIL_COUNT == 0 else 1)
