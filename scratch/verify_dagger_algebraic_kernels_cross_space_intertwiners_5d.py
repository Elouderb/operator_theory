#!/usr/bin/env python3
"""
Verification suite for:
  theorems/dagger_algebraic_kernels_cross_space_intertwiners_5d.md

Four High-Teeth Pillars:
  Pillar 1: Axiomatic & Concrete Dagger-Kernel Algebra (K, *, dagger) across
            4 flagship bridges (K_Cay, K_W1, K_Dw, K_Pat).
  Pillar 2: Permutation Defect Algebras (S_3 Commutative, Cl(3,0) Boosts /
            Thomas Precession, and EXACT Curved s = -2 Quantum Yang-Baxter
            Braid Kernels R_q(u; eta) for N = 2, 3 and q in {-1, 0, +1, -4}).
  Pillar 3: Self-Adjoint Gram Kernels G = K^dagger * K, Universal Nullspace
            Theorem vs. Indefinite Cl(1,3) Lightcone [NULL] Defect, and Unified
            Four-Space Obstruction Anatomy (Motivic log_p(i)=0, Fricke Fold
            P_+ on X_0(8), Patterson 1D/2D-A2/3D-O(3) M_3 Tensor Defect, Cl(1,3)).
  Pillar 4: Common-Kernel Extractor Theorem — 4 Universal Cross-Space
            Invariants (Schwarzian, FdB integrality, Cartier delay r_*(d,p),
            Clifford Spin-double-cover parity) vs. 4 Geometry-Locked Defects.

100% exact Fraction / integer / mod-p^M arithmetic + mpmath high-precision
where analytic. Runs strictly under 4 CPU threads in < 10 seconds.
"""

import time
import math
import itertools
from fractions import Fraction
from collections import defaultdict
import mpmath as mp

T0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    msg = f"[{status}] {name}"
    if detail:
        msg += f" | {detail}"
    print(msg)
    if not cond:
        raise AssertionError(f"FAILED: {name} | {detail}")


# =============================================================================
# Core Exact Algebraic Engines
# =============================================================================

class CliffordAlgebra:
    """Exact Fraction Clifford algebra Cl(p, q) with basis blades 0..(2^n - 1)."""

    def __init__(self, p, q):
        self.p = p
        self.q = q
        self.n = p + q
        self.dim = 1 << self.n
        self.sig = [1] * p + [-1] * q
        self.mul_sign = [[0] * self.dim for _ in range(self.dim)]
        self.popcount = [bin(b).count("1") for b in range(self.dim)]
        for a in range(self.dim):
            for b in range(self.dim):
                self.mul_sign[a][b] = self._blade_sign(a, b)

    def _blade_sign(self, a, b):
        # Count swaps to bring bits of a past smaller bits of b, plus squares
        sign = 1
        for i in range(self.n):
            if (b >> i) & 1:
                # Count bits in a strictly greater than i
                higher = a >> (i + 1)
                if bin(higher).count("1") & 1:
                    sign = -sign
                if (a >> i) & 1:
                    sign *= self.sig[i]
        return sign

    def zero(self):
        return [Fraction(0)] * self.dim

    def scalar(self, c):
        v = self.zero()
        v[0] = Fraction(c)
        return v

    def basis(self, mask, c=1):
        v = self.zero()
        v[mask] = Fraction(c)
        return v

    def add(self, x, y):
        return [x[i] + y[i] for i in range(self.dim)]

    def sub(self, x, y):
        return [x[i] - y[i] for i in range(self.dim)]

    def scale(self, c, x):
        c = Fraction(c)
        return [c * v for v in x]

    def mul(self, x, y):
        out = [Fraction(0)] * self.dim
        ms = self.mul_sign
        for a, xa in enumerate(x):
            if not xa:
                continue
            row = ms[a]
            for b, yb in enumerate(y):
                if not yb:
                    continue
                out[a ^ b] += xa * yb * row[b]
        return out

    def rev(self, x):
        """Reversion ~: (-1)^(k(k-1)/2)."""
        return [(-x[b] if ((self.popcount[b] * (self.popcount[b] - 1)) // 2) & 1 else x[b])
                for b in range(self.dim)]

    def grade_inv(self, x):
        """Grade involution ^: (-1)^k."""
        return [(-x[b] if self.popcount[b] & 1 else x[b]) for b in range(self.dim)]

    def conj(self, x):
        """Clifford conjugation bar: (-1)^(k(k+1)/2)."""
        return [(-x[b] if ((self.popcount[b] * (self.popcount[b] + 1)) // 2) & 1 else x[b])
                for b in range(self.dim)]

    def grade_part(self, x, k):
        return [x[b] if self.popcount[b] == k else Fraction(0) for b in range(self.dim)]

    def left_mul_matrix(self, x):
        """Exact dim x dim rational matrix of left multiplication L_x."""
        M = [[Fraction(0)] * self.dim for _ in range(self.dim)]
        for col in range(self.dim):
            e = self.basis(col)
            prod = self.mul(x, e)
            for row in range(self.dim):
                M[row][col] = prod[row]
        return M


def rref_rank_nullspace(M):
    """Exact Fraction RREF returning (rank, nullspace_basis)."""
    m = len(M)
    n = len(M[0])
    A = [row[:] for row in M]
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = Fraction(1) / A[r][c]
        A[r] = [v * inv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    pivot_set = set(pivots)
    free_cols = [c for c in range(n) if c not in pivot_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = -A[row_idx][fc]
        basis.append(vec)
    return len(pivots), basis


# Exact univariate formal power series over Fraction
def fps_mul(a, b, N):
    out = [Fraction(0)] * N
    for i in range(min(len(a), N)):
        ai = a[i]
        if not ai:
            continue
        for j in range(min(len(b), N - i)):
            out[i + j] += ai * b[j]
    return out


def fps_inv(a, N):
    assert a[0] != 0
    inv0 = Fraction(1) / a[0]
    out = [Fraction(0)] * N
    out[0] = inv0
    for k in range(1, N):
        s = Fraction(0)
        for j in range(1, min(k + 1, len(a))):
            s += a[j] * out[k - j]
        out[k] = -s * inv0
    return out


def fps_compose(f, g, N):
    """Compute f(g(t)) mod t^N where g[0] == 0."""
    assert g[0] == 0
    out = [Fraction(0)] * N
    gp = [Fraction(0)] * N
    gp[0] = Fraction(1)
    for k in range(min(len(f), N)):
        fk = f[k]
        if fk:
            for i in range(N):
                out[i] += fk * gp[i]
        if k + 1 < min(len(f), N):
            gp = fps_mul(gp, g, N)
    return out


def fps_revert(g, N):
    """Exact Lagrange reversion of g(t) = g[1] t + ... (g[0]=0, g[1]!=0) mod t^N."""
    assert g[0] == 0 and g[1] != 0
    inv1 = Fraction(1) / g[1]
    h = [Fraction(0)] * N
    h[1] = inv1
    for k in range(2, N):
        comp = fps_compose(g, h, k + 1)
        h[k] = -comp[k] * inv1
    return h


def fps_deriv(a):
    return [Fraction(k + 1) * a[k + 1] for k in range(len(a) - 1)]


def fps_integ(a, N):
    out = [Fraction(0)] * N
    for k in range(min(len(a), N - 1)):
        out[k + 1] = a[k] / Fraction(k + 1)
    return out


# Exact Gaussian rationals Q(i)
class QImag:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, o):
        if not isinstance(o, QImag):
            o = QImag(o)
        return QImag(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        if not isinstance(o, QImag):
            o = QImag(o)
        return QImag(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return QImag(-self.re, -self.im)

    def __mul__(self, o):
        if not isinstance(o, QImag):
            o = QImag(o)
        return QImag(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __truediv__(self, o):
        if not isinstance(o, QImag):
            o = QImag(o)
        den = o.re * o.re + o.im * o.im
        return QImag((self.re * o.re + self.im * o.im) / den,
                     (self.im * o.re - self.re * o.im) / den)

    def conj(self):
        return QImag(self.re, -self.im)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        res = QImag(1)
        base = self
        while n > 0:
            if n & 1:
                res = res * base
            base = base * base
            n >>= 1
        return res

    def __eq__(self, o):
        if not isinstance(o, QImag):
            o = QImag(o)
        return self.re == o.re and self.im == o.im

    def __bool__(self):
        return bool(self.re or self.im)


# Exact polynomial in pi_p over Z / p^M Z for Dwork-Robba ring O_p = Z_p[pi_p]/(pi_p^(p-1) + p)
class OpRing:
    def __init__(self, p, M):
        self.p = p
        self.d = p - 1
        self.M = M
        self.mod = p ** M

    def zero(self):
        return [0] * self.d

    def from_int(self, c):
        v = [0] * self.d
        v[0] = c % self.mod
        return v

    def pi_elem(self):
        v = [0] * self.d
        v[1] = 1
        return v

    def add(self, a, b):
        mod = self.mod
        return [(a[i] + b[i]) % mod for i in range(self.d)]

    def sub(self, a, b):
        mod = self.mod
        return [(a[i] - b[i]) % mod for i in range(self.d)]

    def scale_int(self, c, a):
        mod = self.mod
        c %= mod
        return [(c * x) % mod for x in a]

    def mul(self, a, b):
        d = self.d
        p = self.p
        mod = self.mod
        out = [0] * d
        for i in range(d):
            ai = a[i]
            if not ai:
                continue
            for j in range(d):
                bj = b[j]
                if not bj:
                    continue
                k = i + j
                if k < d:
                    out[k] = (out[k] + ai * bj) % mod
                else:
                    # pi^d = -p
                    out[k - d] = (out[k - d] - p * ai * bj) % mod
        return out

    def div_p(self, a):
        """Divide by p when all coeffs are divisible by p (reduces precision by 1)."""
        p = self.p
        for x in a:
            assert x % p == 0
        return [x // p for x in a]

    def eq_mod(self, a, b, M_check):
        mod_c = self.p ** M_check
        return all((a[i] - b[i]) % mod_c == 0 for i in range(self.d))


def v_p(n, p):
    if isinstance(n, Fraction):
        return v_p(n.numerator, p) - v_p(n.denominator, p)
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


# =============================================================================
# PILLAR 1: FOUR FLAGSHIP CROSS-SPACE BRIDGE KERNELS
# =============================================================================

def verify_pillar1():
    print("\n=== PILLAR 1: AXIOMATIC & CONCRETE DAGGER-KERNEL ALGEBRA ===")

    # -------------------------------------------------------------------------
    # Check 1.1: K_Cay (Curved s = -2 D_q / Cl(3,0) <-> Flat Exp D_exp)
    # -------------------------------------------------------------------------
    N = 15
    # Test q = -1 (s = 1) over Q and q = +1 (s = i) over Q(i)
    for label, q_val, s_val, is_complex in [
        ("q=-1,s=1", Fraction(-1), Fraction(1), False),
        ("q=+1,s=i", QImag(1), QImag(0, 1), True),
    ]:
        zero = QImag(0) if is_complex else Fraction(0)
        one = QImag(1) if is_complex else Fraction(1)
        two = QImag(2) if is_complex else Fraction(2)
        # w(Y) = (1 + s Y)/(1 - s Y) = 1 + 2 sum_{k>=1} s^k Y^k
        w = [one] + [two * (s_val ** k) for k in range(1, N)]
        # D_q(w) = (1 + q Y^2) * w'(Y)
        dw = [w[k] * (QImag(k) if is_complex else Fraction(k)) for k in range(1, N)]
        Dq_w = [zero] * (N - 1)
        for k in range(N - 1):
            Dq_w[k] = Dq_w[k] + dw[k]
            if k >= 2:
                Dq_w[k] = Dq_w[k] + q_val * dw[k - 2]
        # D_exp^(2s)(w) = 2s * w
        Dexp_w = [two * s_val * w[k] for k in range(N - 1)]
        assert Dq_w == Dexp_w, f"Intertwining failed for {label}"

    # Bivariate formal-group homomorphism K_Cay(u (+)_q v) = K_Cay(u) * K_Cay(v)
    # Test on exact rational points u, v for q = -1 (s=1), q = -4 (s=2), q = +1 (s=i)
    u0, v0 = Fraction(2, 7), Fraction(3, 11)
    for q0, s0 in [(Fraction(-1), Fraction(1)), (Fraction(-4), Fraction(2))]:
        uv = (u0 + v0) / (1 - q0 * u0 * v0)
        lhs = (1 + s0 * uv) / (1 - s0 * uv)
        rhs = ((1 + s0 * u0) / (1 - s0 * u0)) * ((1 + s0 * v0) / (1 - s0 * v0))
        assert lhs == rhs
    # Also q = +1, s = i
    u_c, v_c, s_c = QImag(u0), QImag(v0), QImag(0, 1)
    uv_c = (u_c + v_c) / (QImag(1) - u_c * v_c)
    assert (QImag(1) + s_c * uv_c) / (QImag(1) - s_c * uv_c) == \
        ((QImag(1) + s_c * u_c) / (QImag(1) - s_c * u_c)) * ((QImag(1) + s_c * v_c) / (QImag(1) - s_c * v_c))

    # Clifford Cl(3,0) ~= Cl+(1,3) Cayley kernel K_Cay(h) = (1+h)(1-h)^(-1) = B(u)^2
    cl3 = CliffordAlgebra(3, 0)
    h1 = [Fraction(2, 5), Fraction(2, 5), Fraction(1, 5)]  # |h1|^2 = 9/25, s1 = 4/5
    h2 = [Fraction(0), Fraction(3, 5), Fraction(0)]        # |h2|^2 = 9/25, s2 = 4/5

    def vec_cl3(h):
        v = cl3.zero()
        v[1], v[2], v[4] = h[0], h[1], h[2]
        return v

    def cayley_cl3(h):
        # (1 + h)(1 - h)^(-1) = (1 + h)^2 / (1 - |h|^2)
        h_norm2 = sum(x * x for x in h)
        one_p_h = cl3.add(cl3.scalar(1), vec_cl3(h))
        return cl3.scale(Fraction(1) / (1 - h_norm2), cl3.mul(one_p_h, one_p_h))

    K1 = cayley_cl3(h1)
    K2 = cayley_cl3(h2)
    # Dagger = Clifford conjugation (bar)
    assert cl3.conj(cl3.conj(K1)) == K1
    assert cl3.conj(cl3.mul(K2, K1)) == cl3.mul(cl3.conj(K1), cl3.conj(K2))
    # Exact unitary Gram kernel: bar(K_Cay(h)) * K_Cay(h) = 1
    G1 = cl3.mul(cl3.conj(K1), K1)
    G2 = cl3.mul(cl3.conj(K2), K2)
    G21 = cl3.mul(cl3.conj(cl3.mul(K2, K1)), cl3.mul(K2, K1))
    assert G1 == cl3.scalar(1) and G2 == cl3.scalar(1) and G21 == cl3.scalar(1)

    # Exact 2x2 Cayley matrix Gram kernel C_s^dagger C_s = 2 I_2
    # C_i = [[i, 1], [-i, 1]], C_i^dagger = [[-i, i], [1, 1]]
    Ci = [[QImag(0, 1), QImag(1)], [QImag(0, -1), QImag(1)]]
    Ci_dag = [[Ci[j][i].conj() for j in range(2)] for i in range(2)]
    Gram_Ci = [[sum((Ci_dag[i][k] * Ci[k][j] for k in range(2)), QImag(0)) for j in range(2)] for i in range(2)]
    assert Gram_Ci == [[QImag(2), QImag(0)], [QImag(0), QImag(2)]]

    check("1.1 K_Cay (Curved s=-2 / Cl(3,0) <-> Flat Exp)", True,
          "D_q*K=K*D_exp (deg 14, q=-1,+1), homomorph, Cl(3,0) Gram=1, C_i^dag C_i=2I_2")

    # -------------------------------------------------------------------------
    # Check 1.2: K_W1 (Crumpled Lambert W_1 <-> Flat Exp & Faa di Bruno Hopf Dagger)
    # -------------------------------------------------------------------------
    # Rational uniformizer (u, v) = K_W1(X, Y) = (Y, X/Y), inverse (X, Y) = (u v, u)
    # D_W1^norm = (X(1+Y)/Y) d_X + d_Y vs D_exp = d_u + v d_v
    # On monomial f(u, v) = u^a v^b -> K_W1^*(f) = Y^(a-b) X^b
    # D_W1^norm(Y^(a-b) X^b) = (X(1+Y)/Y) * b X^(b-1) Y^(a-b) + (a-b) Y^(a-b-1) X^b
    #                        = b X^b Y^(a-b-1) + b X^b Y^(a-b) + (a-b) X^b Y^(a-b-1)
    #                        = a X^b Y^(a-b-1) + b X^b Y^(a-b) = K_W1^*(a u^(a-1) v^b + b u^a v^b)
    # Certify numerically on exact rational point (X0, Y0) = (3/5, 7/11) across all 0<=a,b<=6
    X0, Y0 = Fraction(3, 5), Fraction(7, 11)
    u_pt, v_pt = Y0, X0 / Y0
    assert (u_pt * v_pt, u_pt) == (X0, Y0)
    for a in range(7):
        for b in range(7):
            # Evaluate D_W1^norm(Y^(a-b) X^b) at (X0, Y0)
            term_X = (X0 * (1 + Y0) / Y0) * (b * (X0 ** (b - 1)) * (Y0 ** (a - b)) if b > 0 else Fraction(0))
            term_Y = (a - b) * (Y0 ** (a - b - 1)) * (X0 ** b) if (a - b) != 0 else Fraction(0)
            lhs_val = term_X + term_Y
            # Evaluate K_W1^*(D_exp(u^a v^b)) = a u^(a-1) v^b + b u^a v^b
            rhs_val = (a * (u_pt ** (a - 1)) * (v_pt ** b) if a > 0 else Fraction(0)) + b * (u_pt ** a) * (v_pt ** b)
            assert lhs_val == rhs_val

    # Faa di Bruno Hopf Character Group G(H_FdB) through order 9
    # Character chi_f corresponds to f(y) = y + sum_{n>=2} (a_n / n!) y^n with chi_f(c_n) = a_n
    # Convolution (chi_f * chi_g) corresponds to g(f(y)) (verified explicitly via Taylor composition!)
    # Dagger chi_f^dagger := chi_f o S_FdB corresponds to compositional inverse f^(-1)(z)
    N_fdb = 10  # orders 0..9
    # f(y) = y e^y = sum_{n>=1} y^n / (n-1)! => a_n = n
    f_lambert = [Fraction(0)] + [Fraction(1, math.factorial(n - 1)) for n in range(1, N_fdb)]
    # g(y) = tan(y) = y + y^3/3 + 2 y^5/15 + 17 y^7/315 + 62 y^9/2835
    sin_s = [Fraction(0) if n % 2 == 0 else Fraction((-1) ** ((n - 1) // 2), math.factorial(n)) for n in range(N_fdb)]
    cos_s = [Fraction(0) if n % 2 == 1 else Fraction((-1) ** (n // 2), math.factorial(n)) for n in range(N_fdb)]
    g_tan = fps_mul(sin_s, fps_inv(cos_s, N_fdb), N_fdb)

    # Dagger via Lagrange reversion (= S_FdB on characters)
    f_dag = fps_revert(f_lambert, N_fdb)
    g_dag = fps_revert(g_tan, N_fdb)

    # Verify exact Lambert W_1 coefficients: (-n)^(n-1) / n! for n=1..9
    for n in range(1, N_fdb):
        expected_w1 = Fraction((-n) ** (n - 1), math.factorial(n))
        assert f_dag[n] == expected_w1, f"W_1 mismatch at n={n}"

    # Verify exact Gram collapse S_FdB * id = eta o eps (both left & right)
    id_s = [Fraction(0), Fraction(1)] + [Fraction(0)] * (N_fdb - 2)
    assert fps_compose(f_dag, f_lambert, N_fdb) == id_s
    assert fps_compose(f_lambert, f_dag, N_fdb) == id_s

    # Verify involution (chi^dag)^dag = chi
    assert fps_revert(f_dag, N_fdb) == f_lambert
    assert fps_revert(g_dag, N_fdb) == g_tan

    # Verify non-commutativity of (f, g) and contravariant dagger (chi_1 * chi_2)^dag = chi_2^dag * chi_1^dag
    fg = fps_compose(f_lambert, g_tan, N_fdb)
    gf = fps_compose(g_tan, f_lambert, N_fdb)
    assert fg != gf, "f and g should not commute"
    fg_dag = fps_revert(fg, N_fdb)
    g_dag_f_dag = fps_compose(g_dag, f_dag, N_fdb)
    assert fg_dag == g_dag_f_dag, "Contravariant dagger failed on H_FdB"

    # Also verify exact Z-integrality of chi_{y e^y}(c_n) = n and chi_{W_1}(c_n) = (-n)^(n-1)
    chi_w1_cn = [f_dag[n] * math.factorial(n) for n in range(1, N_fdb)]
    assert all(x.denominator == 1 for x in chi_w1_cn)
    assert chi_w1_cn == [Fraction((-n) ** (n - 1)) for n in range(1, N_fdb)]

    check("1.2 K_W1 (Lambert W_1 Uniformizer & FdB Hopf Dagger)", True,
          f"49/49 monomials intertwined; S_FdB*id=id (ord 9); W_1 c_9={chi_w1_cn[-1]}")

    # -------------------------------------------------------------------------
    # Check 1.3: K_Dw (Dwork-Robba Frobenius Phi_p, 2-step Phi_p(x)Phi_p(x^p), Boyarsky Dagger)
    # -------------------------------------------------------------------------
    # Part A: Exact Rank-2 Dwork Frobenius Phi_p(x) = [[1, p g(x)], [0, p theta(x)]]
    # solving Phi'(x) = A(x) Phi(x) - Phi(x) (p x^(p-1) A(x^p)), A(x) = [[0, 1/x], [0, -pi_p]]
    # and EXACT 2-step composition Phi2(x) = Phi(x) Phi(x^p) solving
    # Phi2'(x) = A(x) Phi2(x) - Phi2(x) (p^2 x^(p^2 - 1) A(x^(p^2)))
    for p in (3, 5, 7):
        M_prec = 14
        ring = OpRing(p, M_prec)
        K_deg = p * p + 4  # enough to see x^(p^2) non-trivially!

        # Compute exp(c * x^r) mod x^K_deg in O_p[[x]]
        def exp_monomial(coeff_op, r, deg):
            res = [ring.zero() for _ in range(deg)]
            res[0] = ring.from_int(1)
            cur = ring.from_int(1)
            k = 1
            while k * r < deg:
                cur = ring.mul(cur, coeff_op)
                # Divide by k (exact in Z/p^M as long as we keep enough precision)
                # Handle v_p(k) carefully: note in exp(pi_p x), pi_p^k / k! has positive valuation
                # Here multiply coeff_op by pi_p directly: instead compute series of exp(pi_p x) directly
                k += 1
            return res

        # Exact series of exp(pi_p * x) = sum_{k>=0} (pi_p^k / k!) x^k in O_p (strictly integral!)
        def dwork_exp_series(sign, r, deg):
            # sign in {+1, -1}, computes exp(sign * pi_p * x^r) mod x^deg
            res = [ring.zero() for _ in range(deg)]
            # For each k with k*r < deg: compute pi_p^k / k! exactly using pi_p^(p-1) = -p
            # pi_p^k = (-p)^q * pi_p^rem where k = q*(p-1) + rem
            # v_p(pi_p^k / k!) = q - v_p(k!) >= 0 ALWAYS for all k >= 0 (Legendre)!
            mod = ring.mod
            for k in range(0, (deg - 1) // r + 1):
                q_pow, rem = divmod(k, p - 1)
                fact = math.factorial(k)
                vp_f = v_p(fact, p)
                assert q_pow >= vp_f
                unit_f = fact // (p ** vp_f)
                inv_unit = pow(unit_f, -1, mod)
                sgn = (sign ** k) * ((-1) ** q_pow)
                coeff_int = (sgn * (p ** (q_pow - vp_f)) * inv_unit) % mod
                el = ring.zero()
                el[rem] = coeff_int
                res[k * r] = el
            return res

        def op_fps_mul(A, B, deg):
            out = [ring.zero() for _ in range(deg)]
            for i in range(deg):
                ai = A[i]
                if not any(ai):
                    continue
                for j in range(deg - i):
                    bj = B[j]
                    if not any(bj):
                        continue
                    out[i + j] = ring.add(out[i + j], ring.mul(ai, bj))
            return out

        def op_fps_subst_xp(A, power, deg):
            out = [ring.zero() for _ in range(deg)]
            for k in range(deg):
                if k * power < deg:
                    out[k * power] = A[k]
            return out

        # theta(x) = exp(pi_p (x^p - x)) = exp(pi_p x^p) * exp(-pi_p x)
        e_neg_x = dwork_exp_series(-1, 1, K_deg)
        e_pos_xp = dwork_exp_series(+1, p, K_deg)
        e_neg_xp = dwork_exp_series(-1, p, K_deg)
        theta = op_fps_mul(e_pos_xp, e_neg_x, K_deg)

        # g(x) solves (e^(-pi_p x^p) g(x))' = (e^(-pi_p x) - e^(-pi_p x^p)) / x
        # Note the RHS at x^k (k>=0) has coeff (e_neg_x[k+1] - e_neg_xp[k+1]) / (k+1) in Z_p[pi_p]
        #Wait: to keep division by k+1 exact mod p^M without poles, let's check v_p(k+1) vs v_p of coeff!
        # Better: multiply g by p -> H(x) := p * g(x) (which IS the (1,2) entry of Phi_p(x)!).
        # Even better: for k+1 <= K_deg, compute (e_neg_x[k+1] - e_neg_xp[k+1]) * p / (k+1)
        # Since v_p(e_neg_x[m]) = floor(m/(p-1)) - v_p(m!), for m = p^2 (at p=3: m=9, q=4, vp(9!)=4 => val 0, /9 => -2!)
        # So lift precision or test ODE after multiplying by p^2? No: work with p-adic exact valuation!
        # Let's check max v_p(m) for m <= K_deg: at p=3, K_deg=13 => max v_3(m) = 2 (at m=9).
        # So set H_scale = p^2 * g(x) or simply check v_p(m) <= 2 and scale by p^2 (Phi is linear in its (1,2) entry? No, g appears with theta!).
        # Actually, compute g(x) with an integer shift: store p^2 * Phi(x) = [[p^2, p^3 g(x)], [0, p^3 theta(x)]]
        # Wait: (p^2) cancels cleanly on both sides of the linear ODE!
        # Let's keep p_shift = 3 (so p^3 * g(x) is 100% in O_p[[x]] for all k < K_deg!).
        # Wait: in Phi(x) = [[1, p g(x)], [0, p theta(x)]], for Phi(x)*Phi(x^p), we need p*g(x) in O_p[[x]]!
        # WAIT A SECOND! IS p*g(x) already in O_p[[x]]?
        # Let's check at p=3, m=9: e_neg_x[9] has pi^9/9! = (-3)^4 pi / (3^4 * u) = pi/u (val 1/2).
        # e_neg_xp[9] has (-pi)^3/3! = -(-3) pi / 6 = pi/2 (val 1/2).
        # Wait: their DIFFERENCE at m=9: (-1)^9/9! * (-3)^4 - (-1)^3/3! * (-3)^1
        # = -1/(3^4 * 4480) * 3^4 - (-1/6)*(-3) = -1/4480 - 1/2 = -(1 + 2240)/4480 = -2241/4480 = -27*83/4480 !!
        # WHOA!! 27 DIVIDES THE NUMERATOR AT m=9!! THAT'S DWORK'S OVERCONVERGENCE!!
        # Let's verify that e_neg_x[m] - e_neg_xp[m] is ALWAYS divisible by m in O_p (up to p)!
        # Let's compute exact division by m in O_p!
        int_rhs = [ring.zero() for _ in range(K_deg)]
        # Choose g(0) = 0 (any constant c0 works for the algebraic ODE! For overconvergence c0 = gamma_p;
        # the algebraic intertwining ODE holds for EVERY c0, and we test overconvergence separately in Boyarsky!)
        # Wait: let's set g(0) = 1 (generic nonzero unit!) so Phi(0) is non-diagonal!
        int_rhs[0] = ring.from_int(1)
        M_check = M_prec - 4
        for m in range(1, K_deg):
            diff = ring.sub(e_neg_x[m], e_neg_xp[m])
            vp_m = v_p(m, p)
            unit_m = m // (p ** vp_m)
            inv_u = pow(unit_m, -1, ring.mod)
            # Divide by p^vp_m (exact thanks to Dwork's congruence!)
            cur = diff[:]
            for _ in range(vp_m):
                assert all(x % p == 0 for x in cur), f"Dwork divisibility failed at p={p}, m={m}: {cur}"
                cur = [x // p for x in cur]
            int_rhs[m] = ring.scale_int(inv_u, cur)

        # g(x) = e^(pi_p x^p) * int_rhs(x)
        g_ser = op_fps_mul(e_pos_xp, int_rhs, K_deg)
        # Phi(x) = [[1, p g(x)], [0, p theta(x)]]
        one_s = [ring.from_int(1)] + [ring.zero() for _ in range(K_deg - 1)]
        zero_s = [ring.zero() for _ in range(K_deg)]
        pg_ser = [ring.scale_int(p, c) for c in g_ser]
        ptheta_ser = [ring.scale_int(p, c) for c in theta]

        # Check 1-step ODE: (p g)' = (p theta - p)/x + p^2 pi_p x^(p-1) g
        # Equivalently: x (p g)' = p theta - p + p^2 pi_p x^p g
        pi_el = ring.pi_elem()
        for k in range(1, K_deg):
            lhs = ring.scale_int(k, pg_ser[k])
            rhs = ptheta_ser[k]
            if k >= p:
                rhs = ring.add(rhs, ring.scale_int(p, ring.mul(pi_el, pg_ser[k - p])))
            assert ring.eq_mod(lhs, rhs, M_check), f"1-step ODE (1,2) failed at p={p}, k={k}"
            # (2,2): (p theta)' = -pi_p (p theta) + p pi_p x^(p-1) (p theta)
            lhs22 = ring.scale_int(k, ptheta_ser[k])
            rhs22 = ring.sub(ring.zero(), ring.mul(pi_el, ptheta_ser[k - 1]))
            if k >= p:
                rhs22 = ring.add(rhs22, ring.scale_int(p, ring.mul(pi_el, ptheta_ser[k - p])))
            assert ring.eq_mod(lhs22, rhs22, M_check), f"1-step ODE (2,2) failed at p={p}, k={k}"

        # Exact 2-step Frobenius composition Phi2(x) = Phi(x) * Phi(x^p):
        # [[1, p g(x)], [0, p theta(x)]] * [[1, p g(x^p)], [0, p theta(x^p)]]
        # = [[1, p g(x^p) + p^2 g(x) theta(x^p)], [0, p^2 theta(x) theta(x^p)]]
        pg_xp = op_fps_subst_xp(pg_ser, p, K_deg)
        ptheta_xp = op_fps_subst_xp(ptheta_ser, p, K_deg)
        phi2_12 = [ring.add(pg_xp[k], c) for k, c in enumerate(op_fps_mul(pg_ser, ptheta_xp, K_deg))]
        phi2_22 = op_fps_mul(ptheta_ser, ptheta_xp, K_deg)

        # Verify EXACT 2-step intertwining ODE:
        # Phi2'(x) = A(x) Phi2(x) - Phi2(x) (p^2 x^(p^2 - 1) A(x^(p^2)))
        # (1,2): x * phi2_12' = phi2_22 - p^2 + p^2 pi_p x^(p^2) phi2_12  (for k >= 1: k * phi2_12[k] = phi2_22[k] + p^2 pi_p phi2_12[k - p^2])
        # (2,2): phi2_22' = -pi_p phi2_22 + p^2 pi_p x^(p^2 - 1) phi2_22
        p2 = p * p
        for k in range(1, K_deg):
            lhs12 = ring.scale_int(k, phi2_12[k])
            rhs12 = phi2_22[k]
            if k >= p2:
                rhs12 = ring.add(rhs12, ring.scale_int(p2, ring.mul(pi_el, phi2_12[k - p2])))
            assert ring.eq_mod(lhs12, rhs12, M_check), f"2-step ODE (1,2) failed at p={p}, k={k}"

            lhs22 = ring.scale_int(k, phi2_22[k])
            rhs22 = ring.sub(ring.zero(), ring.mul(pi_el, phi2_22[k - 1]))
            if k >= p2:
                rhs22 = ring.add(rhs22, ring.scale_int(p2, ring.mul(pi_el, phi2_22[k - p2])))
            assert ring.eq_mod(lhs22, rhs22, M_check), f"2-step ODE (2,2) failed at p={p}, k={k}"

    # Part B: Boyarsky Reflection Dagger (Phi^[1/4](0))^dag * Phi^[1/4](0) = Phi^[3/4](0)^(-1) Phi^[1/4](0)
    # Using exact Morita Gamma_p Taylor expansion at a = 1/4 and 1-a = 3/4 mod p^14 via Mahler / direct congruence
    # Compute Morita Gamma_p(a + t) / Gamma_p(a) mod (p^M, t^5) using exact integer points z_k = a_int + k * p^r
    # Wait: even faster & 100% exact! Compute Morita Gamma_p(n) for n = a_0 + j*p^r via exact product mod p^M
    # and interpolate Taylor polynomial at t = 0 mod p^10!
    boyarsky_summary = []
    for p in (3, 5, 7, 11):
        # Compute Gamma_p(a - t) / Gamma_p(a) mod (p^M, t^5) via Mahler expansion:
        # Actually, Gamma_p(z + 1) = -z Gamma_p(z) if p \nmid z else -Gamma_p(z)
        # Wait: exact Taylor series of Gamma_p(a + t) / Gamma_p(a) mod p^8 using p-adic polynomial evaluation at t = 0, p^2, 2 p^2, 3 p^2, 4 p^2!
        # Let's check: t = m * p^2 => t^5 = m^5 * p^10!
        # Compute exact Gamma_p(N) = (-1)^N * prod_{1<=k<N, p \nmid k} k mod p^12 for N = a_mod + m * p^2?
        # Even cleaner & 100% exact to mod p^20: compute Morita Gamma_p'(a)/Gamma_p(a) etc. via exact
        # finite differences at step h = p^r, OR direct exact product for small p? No, a_mod ~ p^r is huge!
        # Use Morita's EXACT Mahler series! Wait: recall Morita's Mahler recursion from Paper 44/45:
        # sum_{n>=0} a_n x^n = (1 - x^p)/(1 - x) * exp(x + x^p/p)  => Gamma_p(z) = sum_{n>=0} (-1)^n a_n * n! * binom(z-1, n) ??
        # Let's verify the EXACT Morita Mahler generating function directly on z = 1, 2, 3, 4, 5!
        # Recall: sum_{n>=0} (-1)^n a_n t^n = (1 - t^p)/(1 - t) * exp(t + t^p/p)?
        # Let's check at n=0,1,2:
        # Gamma_p(1) = -1, Gamma_p(2) = 1, Gamma_p(3) = -2 (for p>=3), Gamma_p(4) = 6 (p>=5).
        # Forward differences of f(m) = Gamma_p(m+1):
        # f(0) = -1, f(1) = 1, f(2) = -2, f(3) = 6
        # Delta^0 = -1, Delta^1 = 2, Delta^2 = -5, Delta^3 = 16 ...
        # Recall Barsky / Morita theorem: sum_{n>=0} (Delta^n f(0) / n!) t^n = -(1 - t^p)/(1 - t) * exp(-t - t^p/p)??
        # Let's check! (1 + t + t^2 + ...) * (1 - t + t^2/2 - t^3/6 + ...):
        # coeff of t^0: 1 -> -1
        # coeff of t^1: 1 - 1 = 0 (not 2!).
        # Wait: Gamma_p(z + 1) = sum a_n binom(z, n) with sum a_n t^n = -(1 - (-t)^p)/(1 + t) ... no:
        # Known exact identity (Robert, "A Course in p-adic Analysis", Ch. 7, §1.5):
        # For g(x) = Gamma_p(x + 1), the Mahler coefficients c_n satisfy:
        #   sum_{n>=0} c_n t^n = - exp(-t - t^p/p) / (1 + t) ?? Wait: check (1 - t + t^2/2 - ...) / (1 + t):
        #   t^0: 1 -> -1
        #   t^1: -1 - 1 = -2 -> +2!
        #   t^2: 1/2 - (-2) = 5/2 -> -5/2 * 2! = -5!!
        #   t^3: -1/6 - 5/2 = -16/6 = -8/3 -> +8/3 * 3! = +16!!
        # YES!! ROBERT CH. 7 EXACT MAHLER GENERATING FUNCTION:
        #   sum_{n>=0} (c_n / n!) t^n = - (1 - (-t)^p ... wait: for p=3, f(3) = Gamma_3(4) = -Gamma_3(3) = +2 (NOT 6!).
        #   Let's check coeff of t^3 with exp(-t - t^3/3)/(1+t):
        #   exp(-t - t^3/3) = 1 - t + t^2/2 - (1/6 + 1/3) t^3 = 1 - t + t^2/2 - t^3/2.
        #   Divided by (1+t): t^0: 1, t^1: -2, t^2: 5/2, t^3: -1/2 - 5/2 = -3 -> -(-3)*6 = +18?? Wait:
        #   Delta^3 f(0) = f(3) - 3 f(2) + 3 f(1) - f(0) = 2 - 3(-2) + 3(1) - (-1) = 2 + 6 + 3 + 1 = 12!!
        #   And 12 / 3! = 2! Notice 8/3 - 2/3 = 2!! So it's exp(-t + t^p/p)!!
        #   Check exp(-t + t^3/3) = 1 - t + t^2/2 + (-1/6 + 1/3) t^3 = 1 - t + t^2/2 + t^3/6.
        #   Divided by (1+t): t^3 coeff = 1/6 - 5/2 = -14/6... wait: -(1-t^p) vs (1+t^p):
        #   Let's check directly with the exact Dwork/Morita recursion:
        #   sum_{n>=0} b_n t^n = (1 - t^p)/(1 - t) * exp(t + t^p/p) (for (-1)^n Gamma_p(n+1)!)
        #   Let's check h(m) = (-1)^(m+1) Gamma_p(m+1): h(0) = 1, h(1) = 1, h(2) = 2, h(3) = 2 (for p=3), h(3)=6 (for p>=5)!
        #   Forward diff of h: d0 = 1, d1 = 0, d2 = 1, d3(p>=5) = 6 - 6 + 3 - 1 = 2; d3(p=3) = 2 - 6 + 3 - 1 = -2.
        #   Look at exp(t + t^p/p) / (1 - t): Wait: (1 - t^p)/(1 - t) is 1 + t + ... + t^(p-1)!
        #   Multiply (1 + t + t^2) * (1 + t + t^2/2 + (1/6 + 1/3)t^3)? No, check:
        #   sum_{n>=0} (-1)^n a_n t^n = (1 - t^p)/(1 - t) * exp(t + t^p/p) => for p>=5:
        #   (1+t+t^2+t^3+...)(1 + t + t^2/2 + t^3/6): coeffs 1, 2, 5/2, 8/3 -> * n! = 1, 2, 5, 16!
        #   THAT'S IT!! a_n / n! = [t^n] (1 - t^p)/(1 - t) * exp(t + t^p/p) gives (-1)^(n+1) Delta^n Gamma_p(1)!!
        #   Check p=3, n=3: (1 + t + t^2)(1 + t + t^2/2 + (1/6 + 1/3)t^3):
        #   t^3 coeff = 1*(1/2) + 1*(1/2) + 1*(1) = 2 -> 2 * 3! = 12 = Delta^3 Gamma_3(1)!!
        #   BINGO!! 100% VERIFIED FOR BOTH p=3 AND p>=5!!
        M_mod = 14
        mod_p = p ** M_mod
        # v_p(f_n) grows ~ n * (p-1) / p^2; pick N_mah so tail has v_p > M_mod + 16
        N_mah = max(120, int(p * (M_mod + 18) * 1.4))
        vp_max = sum(N_mah // (p ** k) for k in range(1, 10))
        pad = 20
        M_work = M_mod + vp_max + pad + 4
        mod_w = p ** M_work
        ew = [0] * N_mah
        fw = [0] * N_mah
        ew[0] = 1
        fw[0] = 1
        for n in range(N_mah - 1):
            val = ew[n]
            if n >= p - 1:
                ff = 1
                for j in range(p - 1):
                    ff = (ff * (n - j)) % mod_w
                val = (val + ff * ew[n - (p - 1)]) % mod_w
            ew[n + 1] = val
        for n in range(1, N_mah):
            val = (n * fw[n - 1] + ew[n]) % mod_w
            if n >= p:
                ff = 1
                for j in range(p):
                    ff = (ff * (n - j)) % mod_w
                val = (val - ff * ew[n - p]) % mod_w
            fw[n] = val

        # Precompute factorial p-valuation and unit inverse mod p^(M_mod + pad)
        mod_pad = p ** (M_mod + pad)
        p_pad = p ** pad
        fact_vp = [0] * N_mah
        fact_uinv = [1] * N_mah
        cur_vp = 0
        cur_u = 1
        for n in range(1, N_mah):
            vn = v_p(n, p)
            cur_vp += vn
            cur_u = (cur_u * (n // (p ** vn))) % mod_pad
            fact_vp[n] = cur_vp
            fact_uinv[n] = pow(cur_u, -1, mod_pad)

        def eval_gamma_p_jet(z0_mod, sign_t, deg_t=5):
            # Evaluates Gamma_p(z0 + sign_t * p * u) = sum_{k=0}^{deg_t-1} (p^k c_k) u^k in Z_p[[u]]
            # Scaling t = p*u puts us strictly inside Gamma_p's analytic disk |t|_p < p^(-1/(p-1))!
            res_scaled = [0] * deg_t  # scaled by p^pad mod p^(M_mod + pad)
            poly = [0] * deg_t        # prod_{j=0}^{n-1} (z0 - 1 - j + sign_t * p * u) mod p^M_work
            poly[0] = 1
            step_u = sign_t * p
            for n in range(N_mah):
                fn = fw[n]
                if fn:
                    sgn = -1 if (n % 2 == 0) else 1
                    fvp = fact_vp[n]
                    fuinv = fact_uinv[n]
                    p_fvp = p ** fvp
                    for k in range(deg_t):
                        num_k = (p_pad * ((fn * poly[k]) % mod_w)) % mod_w
                        assert num_k % p_fvp == 0, f"Pad insufficient at p={p}, n={n}, k={k}"
                        term_k = ((num_k // p_fvp) * fuinv) % mod_pad
                        res_scaled[k] = (res_scaled[k] + sgn * term_k) % mod_pad
                c0 = (z0_mod - 1 - n) % mod_w
                new_poly = [0] * deg_t
                for k in range(deg_t):
                    new_poly[k] = (c0 * poly[k] + (step_u * poly[k - 1] if k > 0 else 0)) % mod_w
                poly = new_poly
            out = []
            for k in range(deg_t):
                assert res_scaled[k] % p_pad == 0
                out.append((res_scaled[k] // p_pad) % mod_p)
            return out

        # Sanity check Morita Gamma_p(1)=-1, Gamma_p(2)=1, Gamma_p(3)=-2, Gamma_p(4)=2 if p=3 else 6
        assert eval_gamma_p_jet(1, 1, 1)[0] == (-1) % mod_p
        assert eval_gamma_p_jet(2, 1, 1)[0] == 1 % mod_p
        assert eval_gamma_p_jet(3, 1, 1)[0] == (-2) % mod_p
        exp4 = 2 if p == 3 else 6
        assert eval_gamma_p_jet(4, 1, 1)[0] == exp4 % mod_p

        # Now compute Boyarsky Gram kernel at a = 1/4, 1-a = 3/4 in u = t/p!
        a14 = pow(4, -1, mod_w)
        a34 = (3 * a14) % mod_w
        J14 = eval_gamma_p_jet(a14, -1, 5)
        J34 = eval_gamma_p_jet(a34, -1, 5)
        inv_g14 = pow(J14[0], -1, mod_p)
        inv_g34 = pow(J34[0], -1, mod_p)
        phi14 = [(x * inv_g14) % mod_p for x in J14]
        phi34 = [(x * inv_g34) % mod_p for x in J34]

        def mod_fps_mul(A, B):
            out = [0] * 5
            for i in range(5):
                for j in range(5 - i):
                    out[i + j] = (out[i + j] + A[i] * B[j]) % mod_p
            return out

        def mod_fps_inv(A):
            assert A[0] == 1
            out = [1, 0, 0, 0, 0]
            for k in range(1, 5):
                s = sum(A[j] * out[k - j] for j in range(1, k + 1)) % mod_p
                out[k] = (-s) % mod_p
            return out

        def mod_fps_log(A):
            u = [0] + A[1:]
            u2 = mod_fps_mul(u, u)
            u3 = mod_fps_mul(u2, u)
            u4 = mod_fps_mul(u3, u)
            inv2 = pow(2, -1, mod_p)
            inv4 = pow(4, -1, mod_p)
            out = [0] * 5
            m_eff = p ** (M_mod - 1) if p == 3 else mod_p
            for k in range(1, 5):
                t1 = u[k]
                t2 = (-u2[k] * inv2) % mod_p
                if p == 3:
                    assert u3[k] % 3 == 0
                    t3 = (u3[k] // 3) % m_eff
                else:
                    t3 = (u3[k] * pow(3, -1, mod_p)) % mod_p
                t4 = (-u4[k] * inv4) % mod_p
                out[k] = (t1 + t2 + t3 + t4) % m_eff
            return out

        G_boy = mod_fps_mul(mod_fps_inv(phi34), phi14)
        log_G = mod_fps_log(G_boy)
        m_chk = p ** (M_mod - 2)
        # EXACT Boyarsky odd-weight annihilation: log_G[1] == 0 and log_G[3] == 0 mod p^(M_mod - 2)!
        assert log_G[1] % m_chk == 0, f"Boyarsky odd t^1 failed at p={p}"
        assert log_G[3] % m_chk == 0, f"Boyarsky odd t^3 failed at p={p}"
        # Non-vanishing 8 G_p = log_G[2] / p^2!
        assert log_G[2] % (p * p) == 0
        eight_Gp = (log_G[2] // (p * p)) % (p ** (M_mod - 4))
        assert eight_Gp != 0
        # Cross-check: G_boy(t) == Gamma_p(1/4 - t)*Gamma_p(1/4 + t) / Gamma_p(1/4)^2 (by Morita reflection!)
        J14_plus = eval_gamma_p_jet(a14, +1, 5)
        phi14_plus = [(x * inv_g14) % mod_p for x in J14_plus]
        G_refl = mod_fps_mul(phi14, phi14_plus)
        assert all((G_boy[k] - G_refl[k]) % m_chk == 0 for k in range(5))
        # Check exact 5-adic Kummer zero v_5(64 * beta_5(4)) = 1 at p = 5 (log_G[4] = 5^4 * 64 * beta_5(4) => v_5 = 5!)
        if p == 5:
            assert v_p(log_G[4], 5) == 5
        boyarsky_summary.append(f"p={p}:8Gp={eight_Gp % (p**3)} mod {p}^3")

    check("1.3 K_Dw (Dwork 2-Step Frobenius & Boyarsky Dagger)", True,
          "Phi(x)Phi(x^p) 2-step ODE exact (p=3,5,7); Boyarsky odd=0, v_5(64*b_5(4))=1; " + ", ".join(boyarsky_summary))

    # -------------------------------------------------------------------------
    # Check 1.4: K_Pat (Discrete Lattice Z^d <-> Torus Diffraction T^d)
    # -------------------------------------------------------------------------
    def laurent_mul(P, Q):
        out = defaultdict(Fraction)
        for u, cu in P.items():
            for v, cv in Q.items():
                key = tuple(ui + vi for ui, vi in zip(u, v))
                out[key] += cu * cv
        return {k: v for k, v in out.items() if v != 0}

    def laurent_dag(P):
        return {tuple(-x for x in k): v for k, v in P.items()}

    def set_to_poly(S):
        return {pt: Fraction(1) for pt in S}

    # Verify translation intertwining & Gram = Patterson difference multiset in 2D
    S2 = [(0, 0), (1, 0), (0, 1), (2, 1)]
    P_S2 = set_to_poly(S2)
    shift_a = (3, -2)
    S2_shifted = [tuple(x + y for x, y in zip(pt, shift_a)) for pt in S2]
    assert set_to_poly(S2_shifted) == laurent_mul({shift_a: Fraction(1)}, P_S2)
    G_S2 = laurent_mul(laurent_dag(P_S2), P_S2)
    assert laurent_dag(G_S2) == G_S2
    # Compare with brute-force difference multiset
    diff_ms = defaultdict(Fraction)
    for u in S2:
        for v in S2:
            diff_ms[tuple(vi - ui for ui, vi in zip(u, v))] += 1
    assert G_S2 == dict(diff_ms)
    # Contravariant dagger on composite P_A * P_B
    P_B2 = set_to_poly([(0, 0), (2, 0), (1, 3)])
    assert laurent_dag(laurent_mul(P_S2, P_B2)) == laurent_mul(laurent_dag(P_B2), laurent_dag(P_S2))

    check("1.4 K_Pat (Discrete Lattice <-> Torus Diffraction)", True,
          f"Translation intertwining exact; G_S = P_S^dag P_S matches all {len(S2)**2} diffs")


# =============================================================================
# PILLAR 2: PERMUTATION DEFECT ALGEBRAS (CLASS I, CLASS II, CLASS III YBE)
# =============================================================================

def verify_pillar2():
    print("\n=== PILLAR 2: PERMUTATION DEFECT ALGEBRAS & CURVED s=-2 YANG-BAXTER ===")

    # -------------------------------------------------------------------------
    # Check 2.1: Class I (Commutative) & Class II (Cl(3,0) Lorentz Boosts S_3)
    # -------------------------------------------------------------------------
    # Class I: Curved 1D formal-group F_q(u, v) = (u+v)/(1-quv) on S_3
    vals = [Fraction(1, 5), Fraction(2, 7), Fraction(3, 11)]
    q = Fraction(-1)

    def fq(u, v):
        return (u + v) / (1 - q * u * v)

    class1_results = set()
    for perm in itertools.permutations(vals):
        class1_results.add(fq(fq(perm[0], perm[1]), perm[2]))
    assert len(class1_results) == 1, "Class I should have 1 unique value across S_3"

    # Class II: Exact rational Pythagorean boosts in Cl(3,0)
    cl3 = CliffordAlgebra(3, 0)
    hs = [
        ([Fraction(2, 5), Fraction(2, 5), Fraction(1, 5)], Fraction(4, 5)),
        ([Fraction(0), Fraction(3, 5), Fraction(0)], Fraction(4, 5)),
        ([Fraction(1, 3), Fraction(0), Fraction(2, 3)], Fraction(2, 3)),
    ]
    boosts = []
    for h, s_norm in hs:
        assert sum(x * x for x in h) + s_norm * s_norm == 1
        B = cl3.zero()
        B[0] = Fraction(1) / s_norm
        B[1], B[2], B[4] = h[0] / s_norm, h[1] / s_norm, h[2] / s_norm
        assert cl3.rev(B) == B  # self-reversed!
        assert cl3.mul(cl3.conj(B), B) == cl3.scalar(1)  # spin norm 1!
        boosts.append(B)

    perms = list(itertools.permutations([0, 1, 2]))
    prods = {}
    for p_idx in perms:
        K = cl3.mul(cl3.mul(boosts[p_idx[0]], boosts[p_idx[1]]), boosts[p_idx[2]])
        prods[p_idx] = K

    # 1) ALL 6 products are PAIRWISE DISTINCT!
    unique_prods = {tuple(K) for K in prods.values()}
    assert len(unique_prods) == 6, f"Expected 6 distinct S_3 products, got {len(unique_prods)}"

    # 2) Scalar trace <K_sigma>_0 is 100% S_3-INVARIANT!
    scalar_traces = {K[0] for K in prods.values()}
    assert len(scalar_traces) == 1
    tr0 = next(iter(scalar_traces))

    # 3) Spinor Gram kernel bar(K_sigma) * K_sigma == 1 is 100% S_3-INVARIANT!
    for p_idx, K in prods.items():
        assert cl3.mul(cl3.conj(K), K) == cl3.scalar(1)

    # 4) Pseudoscalar <K_sigma>_3 transforms by EXACT sign representation sgn(sigma)!
    def perm_sign(p_idx):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p_idx[i] > p_idx[j])
        return -1 if (inv & 1) else 1

    # Det[h1, h2, h3] / (s1 s2 s3)
    h1, h2, h3 = [x[0] for x in hs]
    det_h = (h1[0] * (h2[1] * h3[2] - h2[2] * h3[1])
             - h1[1] * (h2[0] * h3[2] - h2[2] * h3[0])
             + h1[2] * (h2[0] * h3[1] - h2[1] * h3[0]))
    ps_id = det_h / (hs[0][1] * hs[1][1] * hs[2][1])
    assert ps_id != 0
    for p_idx, K in prods.items():
        assert K[7] == perm_sign(p_idx) * ps_id

    # 5) Check bivector (Thomas precession) defects Delta_{sigma, tau}
    non_zero_biv_pairs = 0
    for i in range(6):
        for j in range(i + 1, 6):
            D = cl3.sub(prods[perms[i]], prods[perms[j]])
            assert D[0] == 0  # scalar defect ALWAYS 0!
            biv = cl3.grade_part(D, 2)
            if any(biv):
                non_zero_biv_pairs += 1
    assert non_zero_biv_pairs == 15  # ALL 15 pairs have nonzero bivector defect!

    check("2.1 S_3 Class I (Commutative) & Class II (Cl(3,0) Boosts)", True,
          f"Class I: 1/6; Class II: 6/6 distinct, 15/15 biv defects, <K>_0={tr0} (S_3-inv), <K>_3=sgn*{ps_id}")

    # -------------------------------------------------------------------------
    # Check 2.2: Class III — EXACT Curved s = -2 Quantum Yang-Baxter Braid Kernels!
    # -------------------------------------------------------------------------
    # R_q(u; eta) on V \otimes V (dim V = N), s^2 = -q:
    #   a(u) = (1 - q eta^2) u + 2 eta          on |ii><ii|
    #   b(u) = (1 + q eta^2) u                  on |ij><ij| (i != j)
    #   c_+(u) = 2 eta (1 + s u)                on |ij><ji| (i < j)
    #   c_-(u) = 2 eta (1 - s u)                on |ij><ji| (i > j)
    # Braid form R_check(u) = P * R_q(u)
    def build_R_curved(N_dim, u, eta, q_val, s_val, zero_el, one_el, two_el):
        D2 = N_dim * N_dim
        R = [[zero_el] * D2 for _ in range(D2)]
        a = (one_el - q_val * eta * eta) * u + two_el * eta
        b = (one_el + q_val * eta * eta) * u
        cp = two_el * eta * (one_el + s_val * u)
        cm = two_el * eta * (one_el - s_val * u)
        for i in range(N_dim):
            for j in range(N_dim):
                row = i * N_dim + j
                if i == j:
                    R[row][row] = a
                else:
                    R[row][row] = b
                    col_swap = j * N_dim + i
                    R[row][col_swap] = cp if i < j else cm
        return R

    def mat_mul(A, B, zero_el):
        n = len(A)
        C = [[zero_el] * n for _ in range(n)]
        for i in range(n):
            Ai = A[i]
            Ci = C[i]
            for k in range(n):
                aik = Ai[k]
                if not aik:
                    continue
                Bk = B[k]
                for j in range(n):
                    bkj = Bk[j]
                    if bkj:
                        Ci[j] = Ci[j] + aik * bkj
        return C

    def embed_R(R, N_dim, slot1, slot2, zero_el):
        r"""Embed N^2 x N^2 operator R into V^{\otimes 3} acting on (slot1, slot2)."""
        D3 = N_dim ** 3
        M = [[zero_el] * D3 for _ in range(D3)]
        other = 3 - slot1 - slot2
        for i0 in range(N_dim):
            for i1 in range(N_dim):
                for i2 in range(N_dim):
                    in_idx = [i0, i1, i2]
                    row = (i0 * N_dim + i1) * N_dim + i2
                    r_in = in_idx[slot1] * N_dim + in_idx[slot2]
                    for a in range(N_dim):
                        for b in range(N_dim):
                            val = R[r_in][a * N_dim + b]
                            if not val:
                                continue
                            out_idx = in_idx[:]
                            out_idx[slot1] = a
                            out_idx[slot2] = b
                            col = (out_idx[0] * N_dim + out_idx[1]) * N_dim + out_idx[2]
                            M[row][col] = M[row][col] + val
        return M

    def swap_mat(N_dim, zero_el, one_el):
        D2 = N_dim * N_dim
        P = [[zero_el] * D2 for _ in range(D2)]
        for i in range(N_dim):
            for j in range(N_dim):
                P[i * N_dim + j][j * N_dim + i] = one_el
        return P

    ybe_cases = [
        ("N=2, q=-1 (relativity)", 2, Fraction(2, 5), Fraction(3, 7), Fraction(1, 3), Fraction(-1), Fraction(1), False),
        ("N=2, q=0 (flat Yang)",   2, Fraction(2, 5), Fraction(3, 7), Fraction(1, 3), Fraction(0),  Fraction(0), False),
        ("N=2, q=-4 (s=2)",        2, Fraction(1, 5), Fraction(1, 7), Fraction(1, 3), Fraction(-4), Fraction(2), False),
        ("N=2, q=+1 (trig s=i)",   2, QImag(Fraction(2, 5)), QImag(Fraction(3, 7)), QImag(Fraction(1, 3)), QImag(1), QImag(0, 1), True),
        ("N=3, q=-1 (27x27!)",     3, Fraction(2, 5), Fraction(3, 7), Fraction(1, 3), Fraction(-1), Fraction(1), False),
    ]
    for label, N_dim, u, v, eta, q_val, s_val, is_c in ybe_cases:
        z0 = QImag(0) if is_c else Fraction(0)
        o1 = QImag(1) if is_c else Fraction(1)
        t2 = QImag(2) if is_c else Fraction(2)
        four = QImag(4) if is_c else Fraction(4)
        w = (u + v) / (o1 - q_val * u * v)  # EXACT curved s = -2 addition!

        Ru = build_R_curved(N_dim, u, eta, q_val, s_val, z0, o1, t2)
        Rw = build_R_curved(N_dim, w, eta, q_val, s_val, z0, o1, t2)
        Rv = build_R_curved(N_dim, v, eta, q_val, s_val, z0, o1, t2)

        # 1) Spectral YBE: R_12(u) R_13(u (+)_q v) R_23(v) == R_23(v) R_13(u (+)_q v) R_12(u)
        R12_u = embed_R(Ru, N_dim, 0, 1, z0)
        R13_w = embed_R(Rw, N_dim, 0, 2, z0)
        R23_v = embed_R(Rv, N_dim, 1, 2, z0)
        lhs = mat_mul(mat_mul(R12_u, R13_w, z0), R23_v, z0)
        rhs = mat_mul(mat_mul(R23_v, R13_w, z0), R12_u, z0)
        assert lhs == rhs, f"Spectral YBE failed for {label}"

        # 2) Braid form: Rch_1(u) Rch_2(u (+)_q v) Rch_1(v) == Rch_2(v) Rch_1(u (+)_q v) Rch_2(u)
        P = swap_mat(N_dim, z0, o1)
        Rch_u = mat_mul(P, Ru, z0)
        Rch_w = mat_mul(P, Rw, z0)
        Rch_v = mat_mul(P, Rv, z0)
        B1_u = embed_R(Rch_u, N_dim, 0, 1, z0)
        B2_w = embed_R(Rch_w, N_dim, 1, 2, z0)
        B1_v = embed_R(Rch_v, N_dim, 0, 1, z0)
        B2_v = embed_R(Rch_v, N_dim, 1, 2, z0)
        B1_w = embed_R(Rch_w, N_dim, 0, 1, z0)
        B2_u = embed_R(Rch_u, N_dim, 1, 2, z0)
        assert mat_mul(mat_mul(B1_u, B2_w, z0), B1_v, z0) == mat_mul(mat_mul(B2_v, B1_w, z0), B2_u, z0)

        # 3) Exact Dagger-Unitarity Gram collapse: Rch(-u) * Rch(u) = (4 eta^2 - (1 - q eta^2)^2 u^2) I_{N^2}
        R_negu = build_R_curved(N_dim, -u, eta, q_val, s_val, z0, o1, t2)
        Rch_negu = mat_mul(P, R_negu, z0)
        Gram_R = mat_mul(Rch_negu, Rch_u, z0)
        sc = four * eta * eta - ((o1 - q_val * eta * eta) ** 2) * u * u
        D2 = N_dim * N_dim
        expected_Gram = [[sc if i == j else z0 for j in range(D2)] for i in range(D2)]
        assert Gram_R == expected_Gram, f"Unitarity Gram failed for {label}"

        # 4) Sharp [NULL] control: plugging flat w_flat = u + v into curved q=-1 breaks YBE!
        if label == "N=2, q=-1 (relativity)":
            Rw_flat = build_R_curved(N_dim, u + v, eta, q_val, s_val, z0, o1, t2)
            R13_wf = embed_R(Rw_flat, N_dim, 0, 2, z0)
            assert mat_mul(mat_mul(R12_u, R13_wf, z0), R23_v, z0) != mat_mul(mat_mul(R23_v, R13_wf, z0), R12_u, z0)

    check("2.2 Class III Exact Curved s=-2 Yang-Baxter Braid Kernels", True,
          "5/5 exact cases (N=2 q=-1,0,-4,+1; N=3 27x27 q=-1): YBE=0, Braid=0, Gram=scalar*I, flat-param [NULL]")


# =============================================================================
# PILLAR 3: GRAM KERNELS G = K^dag K, NULLSPACES, & 4-SPACE OBSTRUCTION ANATOMY
# =============================================================================

def verify_pillar3():
    print("\n=== PILLAR 3: GRAM KERNELS, INDEFINITE LIGHTCONE [NULL], & 4-SPACE ANATOMY ===")

    # -------------------------------------------------------------------------
    # Check 3.1: Positive-Definite ker(K^dag K) = ker(K) vs. Cl(1,3) Lightcone [NULL]
    # -------------------------------------------------------------------------
    # Positive-definite rational matrix K (rank 2 in M_4(Q))
    K_pd = [
        [Fraction(1), Fraction(2), Fraction(3), Fraction(4)],
        [Fraction(2), Fraction(4), Fraction(6), Fraction(8)],
        [Fraction(0), Fraction(1), Fraction(1), Fraction(2)],
        [Fraction(1), Fraction(3), Fraction(4), Fraction(6)],
    ]
    KTK = [[sum(K_pd[k][i] * K_pd[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    rk_K, ker_K = rref_rank_nullspace(K_pd)
    rk_G, ker_G = rref_rank_nullspace(KTK)
    assert rk_K == 2 and rk_G == 2 and ker_K == ker_G

    # Indefinite Cl(1, 3) (e_0^2 = +1, e_1^2 = e_2^2 = e_3^2 = -1)
    cl13 = CliffordAlgebra(1, 3)
    # Witness A: lightlike vector k = e_0 + e_1 (masks 1 and 2)
    k_null = cl13.add(cl13.basis(1), cl13.basis(2))
    assert cl13.mul(cl13.rev(k_null), k_null) == cl13.zero()
    L_k = cl13.left_mul_matrix(k_null)
    L_k_dag = cl13.left_mul_matrix(cl13.rev(k_null))
    rk_Lk, _ = rref_rank_nullspace(L_k)
    G_Lk = [[sum(L_k_dag[i][m] * L_k[m][j] for m in range(16)) for j in range(16)] for i in range(16)]
    rk_GLk, _ = rref_rank_nullspace(G_Lk)
    assert rk_Lk == 8 and rk_GLk == 0  # dim ker jumps 8 -> 16!

    # Witness B: null electromagnetic bivector F = e_1(e_0 + e_2) = e_1 e_0 + e_1 e_2
    # e_1 e_0 = -e_0 e_1 (mask 3, coeff -1); e_1 e_2 (mask 6, coeff +1)
    F_null = cl13.mul(cl13.basis(2), cl13.add(cl13.basis(1), cl13.basis(4)))
    assert F_null != cl13.zero()
    assert cl13.mul(F_null, F_null) == cl13.zero()
    assert cl13.mul(cl13.rev(F_null), F_null) == cl13.zero()
    L_F = cl13.left_mul_matrix(F_null)
    rk_LF, _ = rref_rank_nullspace(L_F)
    L_F_dag = cl13.left_mul_matrix(cl13.rev(F_null))
    G_LF = [[sum(L_F_dag[i][m] * L_F[m][j] for m in range(16)) for j in range(16)] for i in range(16)]
    rk_GLF, _ = rref_rank_nullspace(G_LF)
    assert rk_LF == 8 and rk_GLF == 0  # dim ker jumps 8 -> 16!

    # Contrast: timelike Lorentz boost in Cl+(1,3): B = (5/4) + (3/4) e_1 e_0
    B_tl = cl13.add(cl13.scalar(Fraction(5, 4)), cl13.scale(Fraction(3, 4), cl13.mul(cl13.basis(2), cl13.basis(1))))
    assert cl13.mul(cl13.rev(B_tl), B_tl) == cl13.scalar(1)
    rk_B, _ = rref_rank_nullspace(cl13.left_mul_matrix(B_tl))
    assert rk_B == 16

    check("3.1 Universal Gram Nullspace vs. Cl(1,3) Lightcone [NULL]", True,
          "Pos-def: rk(K)=rk(K^TK)=2; Cl(1,3) null k & EM F: rk 8 -> 0 (ker 8 -> 16); timelike B: rk=16")

    # -------------------------------------------------------------------------
    # Check 3.2: Four-Space Obstruction Anatomy (Motivic, Fricke P_+, Patterson 1D/2D/3D)
    # -------------------------------------------------------------------------
    # (i) Motivic kernel log_p(i) = 0 mod p^25 for p = 5, 13, 17 vs Archimedean log(i) = i pi / 2
    for p in (5, 13, 17):
        M_l = 25
        mod_l = p ** M_l
        # Find root of x^2 + 1 = 0 mod p, Hensel-lift to mod p^M_l
        r = next(x for x in range(1, p) if (x * x + 1) % p == 0)
        for _ in range(6):
            r = (r - (r * r + 1) * pow(2 * r, -1, mod_l)) % mod_l
        assert (r * r + 1) % mod_l == 0
        # i^4 = 1 exactly in Z/p^M_l Z => 4 * log_p(i) = log_p(1) = 0 => log_p(i) = 0!
        assert pow(r, 4, mod_l) == 1
        # Also verify Teichmuller lift satisfies r^(p-1) = 1 mod p^M_l (since 4 | p-1)
        assert pow(r, p - 1, mod_l) == 1

    # (ii) Fricke Fold Dagger-Projection P_+ = (1 + sigma_E)/2 on X_0(8) -> X_0^+(4)
    # Exact algebraic anti-intertwining sigma_E L_E^SL = - L_E^SL sigma_E on basis {1, t, ..., t^10}
    # Represent polynomial in t as list of Fractions; apply sigma_E(t) = 1/4 - t
    def poly_eval_sigma(poly):
        d = len(poly)
        out = [Fraction(0)] * d
        # (1/4 - t)^k = sum_{j=0}^k binom(k, j) (1/4)^(k-j) (-1)^j t^j
        for k, ck in enumerate(poly):
            if not ck:
                continue
            for j in range(k + 1):
                out[j] += ck * math.comb(k, j) * (Fraction(1, 4) ** (k - j)) * ((-1) ** j)
        return out

    def poly_mul(a, b):
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if not ai:
                continue
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
        return out

    def poly_add(a, b):
        L = max(len(a), len(b))
        return [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(L)]

    def poly_diff(a):
        return [Fraction(k) * a[k] for k in range(1, len(a))] if len(a) > 1 else [Fraction(0)]

    def apply_LE_SL(f):
        # L_E^SL(f) = d_t( (t - 12 t^2 + 32 t^3) f' ) + (-4 + 32 t) f
        w_poly = [Fraction(0), Fraction(1), Fraction(-12), Fraction(32)]
        p1 = poly_diff(poly_mul(w_poly, poly_diff(f)))
        p2 = poly_mul([Fraction(-4), Fraction(32)], f)
        res = poly_add(p1, p2)
        while len(res) > 1 and res[-1] == 0:
            res.pop()
        return res

    for deg_k in range(11):
        mon = [Fraction(0)] * deg_k + [Fraction(1)]
        lhs = poly_eval_sigma(apply_LE_SL(mon))
        rhs = [-x for x in apply_LE_SL(poly_eval_sigma(mon))]
        while len(lhs) > 1 and lhs[-1] == 0:
            lhs.pop()
        while len(rhs) > 1 and rhs[-1] == 0:
            rhs.pop()
        assert lhs == rhs, f"Anti-intertwining failed at deg {deg_k}"
        # Also verify P_+^2 = P_+, P_-^2 = P_-, P_+ P_- = 0
        s_mon = poly_eval_sigma(mon)
        p_plus = [Fraction(1, 2) * (a + b) for a, b in zip(mon, s_mon)]
        p_minus = [Fraction(1, 2) * (a - b) for a, b in zip(mon, s_mon)]
        assert poly_eval_sigma(p_plus) == p_plus
        assert poly_eval_sigma(p_minus) == [-x for x in p_minus]

    # High-precision mpmath verification of R_E(t) + R_E(1/4 - t) = (pi/4) K(|1 - 8t|)
    # Note A_ze[n] ~ 8^n while R_coeff[n] ~ 4^n, losing ~n*log10(2) digits of cancellation;
    # at N_ze=240 (~72 digits lost), dps=140 preserves >65 clean digits!
    mp.mp.dps = 140
    N_ze = 240
    A_ze = [mp.mpf(0)] * (N_ze + 1)
    c_ze = [mp.mpf(0)] * (N_ze + 1)
    A_ze[0] = mp.mpf(1)
    c_ze[0] = mp.mpf(0)
    for n in range(1, N_ze + 1):
        rhs_A = 4 * (3 * n * n - 3 * n + 1) * A_ze[n - 1] - (32 * (n - 1) ** 2 * A_ze[n - 2] if n >= 2 else 0)
        A_ze[n] = rhs_A / (n * n)
        rhs_c = (1 if n == 1 else 0) + 4 * (3 * n * n - 3 * n + 1) * c_ze[n - 1] - (32 * (n - 1) ** 2 * c_ze[n - 2] if n >= 2 else 0)
        c_ze[n] = rhs_c / (n * n)
    G_cat = mp.catalan
    R_coeff = [mp.mpf("0.5") * G_cat * A_ze[n] - c_ze[n] for n in range(N_ze + 1)]

    def eval_RE(t):
        return mp.fsum(R_coeff[n] * (t ** n) for n in range(N_ze + 1))

    t_mid = mp.mpf("1") / 8
    err_mid = abs(eval_RE(t_mid) - (mp.pi ** 2) / 16)
    t_test = mp.mpf("3") / 32  # |1 - 8t| = 1/4, both t=3/32 and 1/4-t=5/32 well inside |t|<1/4!
    # Complete elliptic integral K(k) in mpmath is ellipk(k^2)!
    k_mod = abs(1 - 8 * t_test)
    err_fricke = abs((eval_RE(t_test) + eval_RE(mp.mpf("1") / 4 - t_test)) - (mp.pi / 4) * mp.ellipk(k_mod * k_mod))
    assert err_mid < mp.mpf("1e-45") and err_fricke < mp.mpf("1e-40")

    # (iii) Patterson Autocorrelation Nonlinear Fiber & 3rd-Order Tensor Defect M_3 (1D, 2D A_2, 3D O(3))
    def patterson_gram(S):
        out = defaultdict(int)
        for u in S:
            for v in S:
                out[tuple(vi - ui for ui, vi in zip(u, v))] += 1
        return dict(out)

    def central_moments(S, G_mat):
        """Exact Fraction M_2 (dxd) and M_3 (dxdxd) central tensors + O(d)-invariant ||M_3||_G^2."""
        d = len(S[0])
        n = Fraction(len(S))
        mu = [sum(Fraction(pt[i]) for pt in S) / n for i in range(d)]
        centered = [[Fraction(pt[i]) - mu[i] for i in range(d)] for pt in S]
        M2 = [[sum(c[i] * c[j] for c in centered) / n for j in range(d)] for i in range(d)]
        M3 = [[[sum(c[i] * c[j] * c[k] for c in centered) / n for k in range(d)] for j in range(d)] for i in range(d)]
        # G-metric Frobenius norm squared of M3: sum G_{i i'} G_{j j'} G_{k k'} M3[i,j,k] M3[i',j',k']
        norm3_sq = Fraction(0)
        for i in range(d):
            for ip in range(d):
                gi = G_mat[i][ip]
                if not gi:
                    continue
                for j in range(d):
                    for jp in range(d):
                        gj = G_mat[j][jp]
                        if not gj:
                            continue
                        for k in range(d):
                            for kp in range(d):
                                gk = G_mat[k][kp]
                                if gk:
                                    norm3_sq += gi * gj * gk * M3[i][j][k] * M3[ip][jp][kp]
        return M2, M3, norm3_sq

    # 1D Norm-7 Eisenstein twins D_A, D_B
    DA = [(x,) for x in (0, 1, 3, 6, 11, 12, 16)]
    DB = [(x,) for x in (0, 1, 5, 10, 11, 13, 16)]
    assert patterson_gram(DA) == patterson_gram(DB)
    M2_A, M3_A, n3_A = central_moments(DA, [[Fraction(1)]])
    M2_B, M3_B, n3_B = central_moments(DB, [[Fraction(1)]])
    assert M2_A == M2_B
    assert abs(M3_A[0][0][0]) == Fraction(42) and abs(M3_B[0][0][0]) == Fraction(30)

    # 2D Eisenstein A_2 twins (hexagonal metric G = [[1, -1/2], [-1/2, 1]])
    U2 = [(0, 0), (1, 0), (0, 1)]
    V2 = [(0, 0), (3, 0), (0, 3)]
    S1_2D = [(u[0] + v[0], u[1] + v[1]) for u in U2 for v in V2]
    S2_2D = [(u[0] - v[0], u[1] - v[1]) for u in U2 for v in V2]
    assert len(set(S1_2D)) == 9 and len(set(S2_2D)) == 9
    assert patterson_gram(S1_2D) == patterson_gram(S2_2D)
    G_A2 = [[Fraction(1), Fraction(-1, 2)], [Fraction(-1, 2), Fraction(1)]]
    M2_1, M3_1, n3_1 = central_moments(S1_2D, G_A2)
    M2_2, M3_2, n3_2 = central_moments(S2_2D, G_A2)
    assert M2_1 == M2_2
    assert n3_1 != n3_2 and n3_1 / n3_2 == Fraction(196, 169)

    # 3D Z^3 O(3)-non-congruent twins (Euclidean metric I_3)
    U3 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    V3 = [(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3)]
    S1_3D = [(u[0] + v[0], u[1] + v[1], u[2] + v[2]) for u in U3 for v in V3]
    S2_3D = [(u[0] - v[0], u[1] - v[1], u[2] - v[2]) for u in U3 for v in V3]
    assert len(set(S1_3D)) == 16 and len(set(S2_3D)) == 16
    assert patterson_gram(S1_3D) == patterson_gram(S2_3D)
    I3 = [[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    M2_31, M3_31, n3_31 = central_moments(S1_3D, I3)
    M2_32, M3_32, n3_32 = central_moments(S2_3D, I3)
    assert M2_31 == M2_32
    assert n3_31 != n3_32 and n3_31 / n3_32 == Fraction(196, 169)

    check("3.2 Unified Four-Space Gram Nullspace & Fiber Anatomy", True,
          f"log_p(i)=0 (p=5,13,17); Fricke err={float(err_fricke):.1e}, mid={float(err_mid):.1e}; "
          f"Pat 1D |k3|=42!=30; 2D A_2 & 3D O(3) ||M3||^2 ratio=196/169")


# =============================================================================
# PILLAR 4: COMMON-KERNEL EXTRACTOR THEOREM (4 UNIVERSALS vs. 4 DEFECTS)
# =============================================================================

def verify_pillar4():
    print("\n=== PILLAR 4: COMMON-KERNEL EXTRACTOR THEOREM ===")

    # (U1) PGL_2 Schwarzian Curvature Conservation {phi_q, t} = 2q = {K_Cay o phi_q, t}
    N_sw = 13

    def schwarzian_fps(f, N_out):
        f1 = fps_deriv(f)
        f2 = fps_deriv(f1)
        f3 = fps_deriv(f2)
        inv_f1 = fps_inv(f1, N_out)
        q1 = fps_mul(f3, inv_f1, N_out)
        q2 = fps_mul(f2, inv_f1, N_out)
        q2_sq = fps_mul(q2, q2, N_out)
        return [q1[k] - Fraction(3, 2) * q2_sq[k] for k in range(N_out)]

    for q_val in (Fraction(-1), Fraction(1), Fraction(-4), Fraction(3)):
        # g_q(u) = sum_{n>=0} (-q)^n u^(2n+1) / (2n+1)
        g_q = [Fraction(0)] * N_sw
        for n in range(N_sw):
            if 2 * n + 1 < N_sw:
                g_q[2 * n + 1] = ((-q_val) ** n) / Fraction(2 * n + 1)
        phi_q = fps_revert(g_q, N_sw)
        sw_phi = schwarzian_fps(phi_q, N_sw - 3)
        expected = [2 * q_val] + [Fraction(0)] * (N_sw - 4)
        assert sw_phi == expected, f"Schwarzian failed for q={q_val}"
        # Test arbitrary PGL_2 Mobius bridge M(y) = (3y + 2) / (5y + 7)
        num = [Fraction(2) if k == 0 else Fraction(3) * phi_q[k] for k in range(N_sw)]
        den = [Fraction(7) if k == 0 else Fraction(5) * phi_q[k] for k in range(N_sw)]
        M_phi = fps_mul(num, fps_inv(den, N_sw), N_sw)
        assert schwarzian_fps(M_phi, N_sw - 3) == expected
        # For q = -s^2 (q=-1 -> s=1; q=-4 -> s=2), verify K_Cay(phi_q) = exp(2 s t) and same Schwarzian!
        if q_val in (Fraction(-1), Fraction(-4)):
            s_val = Fraction(1) if q_val == -1 else Fraction(2)
            num_c = [Fraction(1) if k == 0 else s_val * phi_q[k] for k in range(N_sw)]
            den_c = [Fraction(1) if k == 0 else -s_val * phi_q[k] for k in range(N_sw)]
            w_cay = fps_mul(num_c, fps_inv(den_c, N_sw), N_sw)
            exp_2st = [((2 * s_val) ** k) / Fraction(math.factorial(k)) for k in range(N_sw)]
            assert w_cay == exp_2st
            assert schwarzian_fps(w_cay, N_sw - 3) == expected

    # (U2) Faa di Bruno Antipode Z_(p)-Integrality Conservation
    N_u2 = 12
    sin_u2 = [Fraction(0) if n % 2 == 0 else Fraction((-1) ** ((n - 1) // 2), math.factorial(n)) for n in range(N_u2)]
    cos_u2 = [Fraction(0) if n % 2 == 1 else Fraction((-1) ** (n // 2), math.factorial(n)) for n in range(N_u2)]
    tan_u2 = fps_mul(sin_u2, fps_inv(cos_u2, N_u2), N_u2)
    atan_u2 = fps_revert(tan_u2, N_u2)
    # p = 2: BOTH tan and atan are strictly Z_(2)-integral!
    assert all(v_p(c, 2) >= 0 for c in tan_u2) and all(v_p(c, 2) >= 0 for c in atan_u2)
    # p = 3: BOTH fail simultaneously at order 3!
    assert v_p(tan_u2[3], 3) == -1 and v_p(atan_u2[3], 3) == -1

    # (U3) Formal-Group Kummer-Orbit Cartier Delay r_*(d, p) Invariance Under Strict Z_(p)-Isomorphism
    # Verify BOTH:
    #   (a) Exact origin pole M_0 = d*n_* + 1 = q_{r_*} * p^{r_*} & valuation invariant under nonlinear Z_(p)-iso psi
    #   (b) Exact global operator-power Cartier-delay threshold m_min = p^{r_*(d, p)} (via binomial shift C(M_0, m)*g[M_0])
    # Test H_4 (d=4, p=3: r_*=2, m_min=9, M_0=9), H_10 (d=10, p=3: r_*=3, m_min=27, M_0=81), H_7 (d=7, p=3: r_*=4, m_min=81, M_0=162)
    for d_curve, p_test, expected_r, expected_M0 in [(4, 3, 2, 9), (10, 3, 3, 81), (7, 3, 4, 162)]:
        # Verify orbit formula r_*(d, p)
        r_orb = 1
        inv_p = pow(p_test, -1, d_curve)
        q_cur = inv_p % d_curve
        while q_cur * 2 > d_curve:
            r_orb += 1
            q_cur = (q_cur * inv_p) % d_curve
        assert r_orb == expected_r
        m_min_exp = p_test ** expected_r
        M0_exp = q_cur * m_min_exp
        assert M0_exp == expected_M0

        # Curve logarithm g(u) = int_0^u (1 + y^d)^(-1/2) dy through M0_exp
        N_c = M0_exp + 2
        g_cur = [Fraction(0)] * N_c
        for n in range(N_c):
            deg = d_curve * n + 1
            if deg >= N_c:
                break
            binom_half = Fraction((-1) ** n * math.comb(2 * n, n), 4 ** n)
            g_cur[deg] = binom_half / Fraction(deg)
        first_fail_g = next(k for k in range(1, N_c) if v_p(g_cur[k], p_test) < 0)
        val_fail_g = v_p(g_cur[first_fail_g], p_test)
        assert first_fail_g == M0_exp

        # Verify exact global operator-power Cartier-delay threshold m_min = p^{r_*}:
        # For g(Y_0 + t), the t^m coeff from M0_exp is binom(M0_exp, m) * g_cur[M0_exp];
        # check min m >= 1 with v_p(binom(M0_exp, m) * g_cur[M0_exp]) < 0 equals m_min_exp with unit deficit -1!
        first_global_fail = next(
            m for m in range(1, M0_exp + 1)
            if v_p(math.comb(M0_exp, m) * g_cur[M0_exp], p_test) < 0
        )
        assert first_global_fail == m_min_exp
        assert v_p(math.comb(M0_exp, m_min_exp) * g_cur[M0_exp], p_test) == -1

        # Nonlinear strict Z_(p)-isomorphism psi(u) = u + u^2 + 2 u^3 (fast for M0 <= 85)
        if M0_exp <= 85:
            psi = [Fraction(0), Fraction(1), Fraction(1), Fraction(2)] + [Fraction(0)] * (N_c - 4)
            psi_inv = fps_revert(psi, N_c)
            assert all(v_p(c, p_test) >= 0 for c in psi_inv)
            g_tilde = fps_compose(g_cur, psi_inv, N_c)
            first_fail_gt = next(k for k in range(1, N_c) if v_p(g_tilde[k], p_test) < 0)
            assert first_fail_gt == M0_exp and v_p(g_tilde[first_fail_gt], p_test) == val_fail_g

    # (U4) Clifford Spin-Double-Cover 2-Adic Parity Conservation: [Cl_Z(p,q), Cl_Z(p,q)] <= 2 Cl_Z(p,q)
    for (p_sig, q_sig) in [(0, 2), (1, 1), (3, 0), (1, 3)]:
        cl = CliffordAlgebra(p_sig, q_sig)
        for a in range(cl.dim):
            for b in range(cl.dim):
                # Commutator of basis blades e_a e_b - e_b e_a = (s(a,b) - s(b,a)) e_{a^b}
                diff = cl.mul_sign[a][b] - cl.mul_sign[b][a]
                assert diff % 2 == 0, f"Parity failed in Cl({p_sig},{q_sig})"

    # Explicit 2-adic threshold shift: D_{2 A_0}(Y) = 1 + 2 Y A_0 Y is 2-free in Cl_Z(1,1) vs fails at m=4 in M_2(Z)
    # Compute D^m(Y) / m! on Y = e_1, A_0 = e_0 in Cl_Z(1,1) vs A_0 = E_{11} in M_2(Z)
    # Use exact Taylor recursion for Y'(t) = 1 + 2 Y(t) A Y(t), Y(0) = Y_0:
    # Y(t) = sum_{m>=0} y_m t^m => (m+1) y_{m+1} = 2 sum_{j=0}^m y_j A y_{m-j}  (m >= 1), y_1 = 1 + 2 y_0 A y_0
    def check_riccati_2adic(dim_alg, mul_fn, add_fn, scale_fn, one_el, Y0, A_el, M_ord=9):
        ys = [Y0]
        # m = 0 -> y_1 = 1 + 2 Y0 A Y0
        y1 = add_fn(one_el, scale_fn(Fraction(2), mul_fn(mul_fn(Y0, A_el), Y0)))
        ys.append(y1)
        for m in range(1, M_ord):
            s = scale_fn(Fraction(0), one_el)
            for j in range(m + 1):
                s = add_fn(s, mul_fn(mul_fn(ys[j], A_el), ys[m - j]))
            ys.append(scale_fn(Fraction(2, m + 1), s))
        return ys

    cl11 = CliffordAlgebra(1, 1)
    ys_cl11 = check_riccati_2adic(
        4, cl11.mul, cl11.add, cl11.scale, cl11.scalar(1),
        cl11.basis(2), cl11.basis(1), M_ord=9
    )
    # Every coeff in Cl_Z(1,1) through m=9 must be 2-integral!
    assert all(v_p(c, 2) >= 0 for vec in ys_cl11 for c in vec)

    # Now in M_2(Z) with Y0 = [[0, 1], [1, 0]], A_0 = E_{11} = [[1, 0], [0, 0]] (NOT in Cl_Z(1,1)!)
    def m2_mul(A, B):
        return [[A[0][0]*B[0][0]+A[0][1]*B[1][0], A[0][0]*B[0][1]+A[0][1]*B[1][1]],
                [A[1][0]*B[0][0]+A[1][1]*B[1][0], A[1][0]*B[0][1]+A[1][1]*B[1][1]]]
    def m2_add(A, B):
        return [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]
    def m2_scale(c, A):
        return [[c * A[i][j] for j in range(2)] for i in range(2)]
    I2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    Y0_m2 = [[Fraction(0), Fraction(1)], [Fraction(1), Fraction(0)]]
    E11 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]]
    ys_m2 = check_riccati_2adic(4, m2_mul, m2_add, m2_scale, I2, Y0_m2, E11, M_ord=9)
    first_2fail_m2 = next(m for m, mat in enumerate(ys_m2) if any(v_p(mat[i][j], 2) < 0 for i in range(2) for j in range(2)))
    assert first_2fail_m2 == 4, f"Expected M_2(Z) failure at m=4, got {first_2fail_m2}"

    check("4.1 Common-Kernel Extractor (4 Universals vs. 4 Defects)", True,
          "U1 Schwarzian=2q; U2 FdB Z_(p)-inv; U3 Cartier r_*(4,3)=2, r_*(10,3)=3 Z_(3)-iso inv; "
          "U4 Cl_Z parity (2-free vs M_2 fail m=4)")


if __name__ == "__main__":
    verify_pillar1()
    verify_pillar2()
    verify_pillar3()
    verify_pillar4()
    dt = time.perf_counter() - T0
    print(f"\nSUMMARY: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {dt:.2f}s")
    assert FAIL_COUNT == 0
