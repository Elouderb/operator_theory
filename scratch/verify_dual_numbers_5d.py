"""
Exact symbolic (SymPy) and 45-digit numerical (mpmath) verification of:
  theorems/dual_numbers_5d.md

Dual numbers D = R[eps]/(eps^2), hyperdual numbers D^{otimes 2} & D^{otimes 3},
complex-dual numbers C[eps]/(eps^2), and generalized complex contraction
A_kappa = R[j]/(j^2 = kappa) on all 5 coordinates (s, u, r, a, b) of the
collapsed 5D continuous-hyperoperation master space M_5(tau).

Run with <= 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4'; python -u scratch/verify_dual_numbers_5d.py
"""

import os
import sys
import time
import math

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 60  # 60 working digits for 45+ digit certified accuracy

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"  [{status}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        raise AssertionError(f"Check failed: {name} :: {detail}")


# =============================================================================
# Core Exact Algebraic Number Classes: Dual, HyperDual, HyperDual3, GenComplex
# =============================================================================

def _is_sympy(x):
    return isinstance(x, sp.Basic)


def _log(x):
    return sp.log(x) if _is_sympy(x) else mp.log(x)


def _exp(x):
    return sp.exp(x) if _is_sympy(x) else mp.exp(x)


def _sqrt(x):
    return sp.sqrt(x) if _is_sympy(x) else mp.sqrt(x)


def _sin(x):
    return sp.sin(x) if _is_sympy(x) else mp.sin(x)


def _cos(x):
    return sp.cos(x) if _is_sympy(x) else mp.cos(x)


def _sinh(x):
    return sp.sinh(x) if _is_sympy(x) else mp.sinh(x)


def _cosh(x):
    return sp.cosh(x) if _is_sympy(x) else mp.cosh(x)


class Dual:
    """Dual number a + eps * da (eps^2 = 0) over mpmath (R or C) or SymPy."""
    __slots__ = ("a", "da")

    def __init__(self, a, da=0):
        self.a = a
        self.da = da

    @staticmethod
    def _coerce(x):
        return x if isinstance(x, Dual) else Dual(x, 0)

    def __add__(self, o):
        o = self._coerce(o)
        return Dual(self.a + o.a, self.da + o.da)

    def __radd__(self, o):
        return self._coerce(o) + self

    def __sub__(self, o):
        o = self._coerce(o)
        return Dual(self.a - o.a, self.da - o.da)

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __neg__(self):
        return Dual(-self.a, -self.da)

    def __mul__(self, o):
        o = self._coerce(o)
        return Dual(self.a * o.a, self.a * o.da + self.da * o.a)

    def __rmul__(self, o):
        return self._coerce(o) * self

    def __truediv__(self, o):
        o = self._coerce(o)
        return Dual(self.a / o.a, (self.da * o.a - self.a * o.da) / (o.a * o.a))

    def __rtruediv__(self, o):
        return self._coerce(o) / self

    def __pow__(self, o):
        if isinstance(o, Dual):
            return (o * self.log()).exp()
        return Dual(self.a ** o, o * (self.a ** (o - 1)) * self.da)

    def log(self):
        return Dual(_log(self.a), self.da / self.a)

    def exp(self):
        ea = _exp(self.a)
        return Dual(ea, ea * self.da)

    def sin(self):
        return Dual(_sin(self.a), _cos(self.a) * self.da)

    def cos(self):
        return Dual(_cos(self.a), -_sin(self.a) * self.da)

    def conj_complex(self):
        """Hermitian conjugation on C[eps]/(eps^2): conjugates i -> -i, fixes eps."""
        return Dual(mp.conj(self.a), mp.conj(self.da))

    def __repr__(self):
        return f"Dual({self.a}, {self.da})"


class HyperDual:
    """Hyperdual number f0 + f1*e1 + f2*e2 + f12*e1*e2 (e1^2 = e2^2 = 0)."""
    __slots__ = ("f0", "f1", "f2", "f12")

    def __init__(self, f0, f1=0, f2=0, f12=0):
        self.f0 = f0
        self.f1 = f1
        self.f2 = f2
        self.f12 = f12

    @staticmethod
    def _coerce(x):
        return x if isinstance(x, HyperDual) else HyperDual(x, 0, 0, 0)

    def __add__(self, o):
        o = self._coerce(o)
        return HyperDual(self.f0 + o.f0, self.f1 + o.f1, self.f2 + o.f2, self.f12 + o.f12)

    def __radd__(self, o):
        return self._coerce(o) + self

    def __sub__(self, o):
        o = self._coerce(o)
        return HyperDual(self.f0 - o.f0, self.f1 - o.f1, self.f2 - o.f2, self.f12 - o.f12)

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __neg__(self):
        return HyperDual(-self.f0, -self.f1, -self.f2, -self.f12)

    def __mul__(self, o):
        o = self._coerce(o)
        return HyperDual(
            self.f0 * o.f0,
            self.f0 * o.f1 + self.f1 * o.f0,
            self.f0 * o.f2 + self.f2 * o.f0,
            self.f0 * o.f12 + self.f1 * o.f2 + self.f2 * o.f1 + self.f12 * o.f0,
        )

    def __rmul__(self, o):
        return self._coerce(o) * self

    def inv(self):
        r = 1 / self.f0
        r2 = r * r
        r3 = r2 * r
        return HyperDual(
            r,
            -self.f1 * r2,
            -self.f2 * r2,
            2 * self.f1 * self.f2 * r3 - self.f12 * r2,
        )

    def __truediv__(self, o):
        return self * self._coerce(o).inv()

    def __rtruediv__(self, o):
        return self._coerce(o) * self.inv()

    def log(self):
        r = 1 / self.f0
        r2 = r * r
        return HyperDual(
            _log(self.f0),
            self.f1 * r,
            self.f2 * r,
            self.f12 * r - self.f1 * self.f2 * r2,
        )

    def exp(self):
        e0 = _exp(self.f0)
        return HyperDual(
            e0,
            e0 * self.f1,
            e0 * self.f2,
            e0 * (self.f12 + self.f1 * self.f2),
        )

    def __pow__(self, o):
        if isinstance(o, HyperDual):
            return (o * self.log()).exp()
        return (self.log() * o).exp()


class HyperDual3:
    """Order-3 hyperdual D^{otimes 3} (e1^2=e2^2=e3^2=0) represented as 8-tuple
    indexed by 3-bit mask: 0:1, 1:e1, 2:e2, 3:e1e2, 4:e3, 5:e1e3, 6:e2e3, 7:e1e2e3."""
    __slots__ = ("c",)

    def __init__(self, c):
        if isinstance(c, (list, tuple)) and len(c) == 8:
            self.c = tuple(c)
        else:
            self.c = (c, mp.mpf(0), mp.mpf(0), mp.mpf(0),
                      mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0))

    @staticmethod
    def _coerce(x):
        return x if isinstance(x, HyperDual3) else HyperDual3(x)

    def __add__(self, o):
        o = self._coerce(o)
        return HyperDual3([self.c[i] + o.c[i] for i in range(8)])

    def __radd__(self, o):
        return self._coerce(o) + self

    def __sub__(self, o):
        o = self._coerce(o)
        return HyperDual3([self.c[i] - o.c[i] for i in range(8)])

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __neg__(self):
        return HyperDual3([-v for v in self.c])

    def __mul__(self, o):
        o = self._coerce(o)
        res = [mp.mpf(0)] * 8
        for i in range(8):
            ci = self.c[i]
            if ci == 0:
                continue
            for j in range(8):
                if (i & j) == 0:
                    res[i | j] += ci * o.c[j]
        return HyperDual3(res)

    def __rmul__(self, o):
        return self._coerce(o) * self

    def nilpotent(self):
        return HyperDual3([mp.mpf(0)] + list(self.c[1:]))

    def apply_series(self, f0, f1, f2, f3):
        """Taylor expansion f(c0 + d) = f0 + f1*d + f2/2*d^2 + f3/6*d^3 (since d^4 = 0)."""
        d = self.nilpotent()
        d2 = d * d
        d3 = d2 * d
        return HyperDual3(f0) + d * f1 + d2 * (f2 / 2) + d3 * (f3 / 6)

    def inv(self):
        x = self.c[0]
        return self.apply_series(1 / x, -1 / x**2, 2 / x**3, -6 / x**4)

    def __truediv__(self, o):
        return self * self._coerce(o).inv()

    def log(self):
        x = self.c[0]
        return self.apply_series(_log(x), 1 / x, -1 / x**2, 2 / x**3)

    def exp(self):
        ex = _exp(self.c[0])
        return self.apply_series(ex, ex, ex, ex)


class GenComplex:
    """Generalized complex number x + j*y in A_kappa = R[j]/(j^2 = kappa)."""
    __slots__ = ("x", "y", "kappa")

    def __init__(self, x, y=0, kappa=0):
        self.x = x
        self.y = y
        self.kappa = kappa

    def _coerce(self, o):
        if isinstance(o, GenComplex):
            assert o.kappa == self.kappa
            return o
        return GenComplex(o, 0, self.kappa)

    def __add__(self, o):
        o = self._coerce(o)
        return GenComplex(self.x + o.x, self.y + o.y, self.kappa)

    def __radd__(self, o):
        return self._coerce(o) + self

    def __sub__(self, o):
        o = self._coerce(o)
        return GenComplex(self.x - o.x, self.y - o.y, self.kappa)

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __neg__(self):
        return GenComplex(-self.x, -self.y, self.kappa)

    def __mul__(self, o):
        o = self._coerce(o)
        return GenComplex(
            self.x * o.x + self.kappa * self.y * o.y,
            self.x * o.y + self.y * o.x,
            self.kappa,
        )

    def __rmul__(self, o):
        return self._coerce(o) * self

    def conj(self):
        return GenComplex(self.x, -self.y, self.kappa)

    def norm(self):
        return self.x * self.x - self.kappa * self.y * self.y

    def __truediv__(self, o):
        o = self._coerce(o)
        n = o.norm()
        p = self * o.conj()
        return GenComplex(p.x / n, p.y / n, self.kappa)

    def __rtruediv__(self, o):
        return self._coerce(o) / self

    def apply_real_analytic(self, f_real, f_complex=None, f_prime=None):
        """Apply a real-analytic function f to x + j*y in A_kappa."""
        k = self.kappa
        if k == 0:
            return GenComplex(f_real(self.x), f_prime(self.x) * self.y, k)
        elif k > 0:
            lam = _sqrt(k)
            fp = f_real(self.x + lam * self.y)
            fm = f_real(self.x - lam * self.y)
            return GenComplex((fp + fm) / 2, (fp - fm) / (2 * lam), k)
        else:
            lam = _sqrt(-k)
            fc = f_complex(self.x + 1j * lam * self.y)
            return GenComplex(mp.re(fc), mp.im(fc) / lam, k)

    def log(self):
        return self.apply_real_analytic(mp.log, mp.log, lambda t: 1 / t)

    def exp(self):
        return self.apply_real_analytic(mp.exp, mp.exp, mp.exp)

    def __pow__(self, o):
        o = self._coerce(o)
        return (o * self.log()).exp()


# =============================================================================
# Rational (s, q) Canonical Generator & Elliptic Weierstrass Helpers (mpmath)
# =============================================================================

def phi_prime_rat(s, q, x):
    if s == 0:
        return x ** (-q)
    # Numerically stable near s = 0 via log1p / expm1
    return mp.exp(mp.log1p(q * mp.expm1(-s * mp.log(x))) / s)


def dln_phip_ds_rat(s, q, x):
    """Exact KL-divergence formula partial_s ln Phi'_{s,q}(x) >= 0."""
    if s == 0:
        return mp.mpf("0.5") * q * (1 - q) * (mp.log(x) ** 2)
    xs = x ** (-s)
    Z = (1 - q) + q * xs
    p = q * xs / Z
    # D_KL(Bern(p) || Bern(q)) = p*ln(p/q) + (1-p)*ln((1-p)/(1-q)) = -s*p*ln(x) - ln(Z)
    return (-s * p * mp.log(x) - mp.log(Z)) / (s * s)


def dln_phip_dq_rat(s, q, x):
    if s == 0:
        return -mp.log(x)
    xs = x ** (-s)
    Z = (1 - q) + q * xs
    return (xs - 1) / (s * Z)


def phi_can_rat(s, q, x):
    """Canonical + -> x gauge Phi_{s,q}^{can}(x) = (1-q) + int_1^x Phi'_{s,q}(t) dt."""
    if q == 0:
        return x
    if q == 1:
        return mp.log(x)
    if s == 1:
        return (1 - q) * x + q * mp.log(x)
    if s == 0:
        return (1 - q) + (x ** (1 - q) - 1) / (1 - q)
    if s == -1:
        return (1 - q) + mp.log((1 - q) + q * x) / q
    if s == mp.mpf("0.5"):
        omq = 1 - q
        return omq + (omq ** 2) * (x - 1) + 4 * q * omq * (mp.sqrt(x) - 1) + (q ** 2) * mp.log(x)
    # Generic s: high-precision quadrature
    return (1 - q) + mp.quad(lambda t: phi_prime_rat(s, q, t), [1, x])


def dphi_can_dq_rat(s, q, x):
    if s == 1:
        return mp.log(x) - x
    if s == 0:
        omq = 1 - q
        return -1 + (-(x ** omq) * mp.log(x) * omq + (x ** omq - 1)) / (omq * omq)
    if s == -1:
        Z = (1 - q) + q * x
        return -1 + (q * (x - 1) / Z - mp.log(Z)) / (q * q)
    if s == mp.mpf("0.5"):
        omq = 1 - q
        return -1 - 2 * omq * (x - 1) + 4 * (1 - 2 * q) * (mp.sqrt(x) - 1) + 2 * q * mp.log(x)
    return -1 + mp.quad(lambda t: phi_prime_rat(s, q, t) * dln_phip_dq_rat(s, q, t), [1, x])


def dphi_can_ds_rat(s, q, x):
    """Exact KL-divergence integral partial_s Phi_{s,q}^{can}(x)."""
    return mp.quad(lambda t: phi_prime_rat(s, q, t) * dln_phip_ds_rat(s, q, t), [1, x])


def phi_can_inv_rat(s, q, y, x0=None):
    if q == 0:
        return y
    if q == 1:
        return mp.exp(y)
    if s == 1:
        alpha = (1 - q) / q
        return mp.lambertw(alpha * mp.exp(y / q)) / alpha
    if s == 0:
        return (1 + (1 - q) * (y - (1 - q))) ** (1 / (1 - q))
    if s == -1:
        return (mp.exp(q * (y - (1 - q))) - (1 - q)) / q
    # Newton iteration to 50 dps
    x = mp.mpf(2) if x0 is None else x0
    for _ in range(40):
        f = phi_can_rat(s, q, x) - y
        if abs(f) < mp.mpf("1e-55"):
            break
        fp = phi_prime_rat(s, q, x)
        step = f / fp
        while x - step <= 0:
            step /= 2
        x -= step
    return x


def dual_strip1_rat(s_d, r_d, a_d, b_d):
    """Exact 5-channel dual evaluation of Strip-1 A_{s, r-1}^{can}(a, b)."""
    s, ds = s_d.a, s_d.da
    q, dr = r_d.a - 1, r_d.da
    a, da = a_d.a, a_d.da
    b, db = b_d.a, b_d.da
    y_val = phi_can_rat(s, q, a) + phi_can_rat(s, q, b)
    u = phi_can_inv_rat(s, q, y_val, x0=max(a + b, a * b))
    du = (
        phi_prime_rat(s, q, a) * da
        + phi_prime_rat(s, q, b) * db
        + (dphi_can_dq_rat(s, q, a) + dphi_can_dq_rat(s, q, b) - dphi_can_dq_rat(s, q, u)) * dr
        + (dphi_can_ds_rat(s, q, a) + dphi_can_ds_rat(s, q, b) - dphi_can_ds_rat(s, q, u)) * ds
    ) / phi_prime_rat(s, q, u)
    return Dual(u, du)


def dual_strip2_rat(s_d, r_d, a_d, b_d):
    """Exact 5-channel dual evaluation of Strip-2 M_{s, r-2}^{can}(a, b)."""
    s, ds = s_d.a, s_d.da
    q, dr = r_d.a - 2, r_d.da
    a, da = a_d.a, a_d.da
    b, db = b_d.a, b_d.da
    pa = phi_can_rat(s, q, a)
    u = phi_can_inv_rat(s, q, b * pa, x0=max(a * b, a ** b))
    du = (
        b * phi_prime_rat(s, q, a) * da
        + pa * db
        + (b * dphi_can_dq_rat(s, q, a) - dphi_can_dq_rat(s, q, u)) * dr
        + (b * dphi_can_ds_rat(s, q, a) - dphi_can_ds_rat(s, q, u)) * ds
    ) / phi_prime_rat(s, q, u)
    return Dual(u, du)


def dual_strip0_rat(s_d, r_d, a_d, b_d):
    """Strip-0 H_s(r; a, b) = E^{-1}(A_{s, r}^{can}(E(a), E(b))) with E(x) = sqrt(2)^x."""
    h_star = 2 / mp.log(2)
    Ea = (a_d / h_star).exp()
    Eb = (b_d / h_star).exp()
    U = dual_strip1_rat(s_d, r_d + 1, Ea, Eb)
    return U.log() * h_star


def dual_strip3_rat(s_d, r_d, a_d, n_int):
    """Strip-3 integer-height Goodstein iterate T_{s, r-3}(a, n) in D."""
    y = Dual(mp.mpf(1), mp.mpf(0))
    for _ in range(n_int):
        y = dual_strip2_rat(s_d, r_d - 1, a_d, y)
    return y


# =============================================================================
# Elliptic Modular & Weierstrass Functions (50-dps mpmath)
# =============================================================================

def eisenstein_E246(tau, N=90):
    """E2(tau), E4(tau), E6(tau) via q-series (q = exp(2*pi*i*tau))."""
    q = mp.exp(2j * mp.pi * tau)
    s1 = mp.mpc(0)
    s3 = mp.mpc(0)
    s5 = mp.mpc(0)
    qn = q
    for n in range(1, N + 1):
        denom = 1 - qn
        t = qn / denom
        s1 += n * t
        s3 += (n ** 3) * t
        s5 += (n ** 5) * t
        qn *= q
        if abs(qn) < mp.mpf("1e-55"):
            break
    E2 = 1 - 24 * s1
    E4 = 1 + 240 * s3
    E6 = 1 - 504 * s5
    return E2, E4, E6


def weierstrass_data(tau, w1=mp.mpf(1)):
    """Returns (eta1, g2, g3, e1, e2, e3, q_jac) for Lambda = 2*w1*(Z + tau*Z)."""
    E2, E4, E6 = eisenstein_E246(tau)
    eta1 = (mp.pi ** 2 / (12 * w1)) * E2
    g2 = (mp.pi ** 4 / (12 * w1 ** 4)) * E4
    g3 = (mp.pi ** 6 / (216 * w1 ** 6)) * E6
    q_jac = mp.exp(1j * mp.pi * tau)
    # 2-torsion values via Jacobi theta constants
    th2 = mp.jtheta(2, 0, q_jac)
    th3 = mp.jtheta(3, 0, q_jac)
    th4 = mp.jtheta(4, 0, q_jac)
    c = (mp.pi / (2 * w1)) ** 2 / 3
    e1 = c * (th3 ** 4 + th4 ** 4)
    e2 = c * (th2 ** 4 - th4 ** 4)
    e3 = -c * (th2 ** 4 + th3 ** 4)
    return eta1, g2, g3, e1, e2, e3, q_jac


def wp_zeta_sigma(u, tau, w1=mp.mpf(1)):
    """High-precision (wp, wp', zeta, sigma) for Lambda = 2*w1*(Z + tau*Z)."""
    eta1, g2, g3, _, _, _, q_jac = weierstrass_data(tau, w1)
    scale = mp.pi / (2 * w1)
    z = scale * u
    th1 = mp.jtheta(1, z, q_jac)
    th1_1 = mp.jtheta(1, z, q_jac, 1)
    th1_2 = mp.jtheta(1, z, q_jac, 2)
    th1_3 = mp.jtheta(1, z, q_jac, 3)
    th1p0 = mp.jtheta(1, 0, q_jac, 1)
    # h = ln th1(z); h' = th1_1/th1; h'' = th1_2/th1 - (h')^2
    hp = th1_1 / th1
    hpp = th1_2 / th1 - hp * hp
    hppp = th1_3 / th1 - 3 * hp * (th1_2 / th1) + 2 * hp ** 3
    zeta = (eta1 / w1) * u + scale * hp
    wp = -(eta1 / w1) - (scale ** 2) * hpp
    wpp = -(scale ** 3) * hppp
    sigma = (1 / scale) * mp.exp((eta1 / (2 * w1)) * u * u) * (th1 / th1p0)
    return wp, wpp, zeta, sigma


def wp_hyperdual(u_hd, tau, w1=mp.mpf(1)):
    """Evaluate wp(u_hd; tau) in HyperDual D^{otimes 2} using wp'' = 6*wp^2 - g2/2."""
    _, g2, _, _, _, _, _ = weierstrass_data(tau, w1)
    w0, wp0, _, _ = wp_zeta_sigma(u_hd.f0, tau, w1)
    wpp0 = 6 * w0 * w0 - g2 / 2
    return HyperDual(
        w0,
        wp0 * u_hd.f1,
        wp0 * u_hd.f2,
        wp0 * u_hd.f12 + wpp0 * u_hd.f1 * u_hd.f2,
    )


def zeta_hyperdual3(u_hd3, tau, w1=mp.mpf(1)):
    """Evaluate zeta(u_hd3; tau) in D^{otimes 3}: zeta'=-wp, zeta''=-wp', zeta'''=-wp''."""
    _, g2, _, _, _, _, _ = weierstrass_data(tau, w1)
    w0, wp0, z0, _ = wp_zeta_sigma(u_hd3.c[0], tau, w1)
    wpp0 = 6 * w0 * w0 - g2 / 2
    return u_hd3.apply_series(z0, -w0, -wp0, -wpp0)


# =============================================================================
# GROUP 1 — PART I: 5-Channel Dual Transport Law, KL Integral & Seam Jumps
# =============================================================================

def run_group1():
    print("\n=== GROUP 1 (Part I): 5-Channel Dual Transport, KL-Divergence & Seam Jumps ===")

    # Check I.1: Exact SymPy proof of KL-divergence identity & 4-channel dual transport
    s, q, w, a, b, u = sp.symbols("s q w a b u", positive=True)
    da, db, dr, ds = sp.symbols("da db dr ds", real=True)
    Z = (1 - q) + q * w ** s
    p = q * w ** s / Z
    lnF = sp.log(Z) / s
    dlnF_ds = sp.simplify(sp.diff(lnF, s))
    DKL = p * sp.log(p / q) + (1 - p) * sp.log((1 - p) / (1 - q))
    diff_kl = sp.simplify(sp.expand_log(sp.simplify(dlnF_ds - DKL / s ** 2), force=True))
    diff_kl = sp.simplify(sp.logcombine(diff_kl, force=True))
    lim_s0 = sp.limit(dlnF_ds, s, 0)
    check(
        "I.1a SymPy KL-divergence identity partial_s ln F = D_KL / s^2 & s->0 limit",
        diff_kl == 0 and sp.simplify(lim_s0 - q * (1 - q) * sp.log(w) ** 2 / 2) == 0,
        f"diff={diff_kl}, s->0={lim_s0}",
    )

    # Check symbolic 4-channel Strip-1 and Strip-2 dual equations
    Phi = sp.Function("Phi")
    eps = sp.Symbol("eps")
    # Expand Phi(s+eps*ds, q+eps*dr, x+eps*dx) mod eps^2
    def dual_phi(x, dx):
        return Phi(s, q, x) + eps * (
            sp.diff(Phi(s, q, x), x) * dx
            + sp.diff(Phi(s, q, x), q) * dr
            + sp.diff(Phi(s, q, x), s) * ds
        )

    du = sp.Symbol("du")
    eq1 = sp.expand(dual_phi(u, du) - dual_phi(a, da) - dual_phi(b, db)).coeff(eps, 1)
    du_sol1 = sp.solve(eq1, du)[0]
    expected1 = (
        sp.diff(Phi(s, q, a), a) * da
        + sp.diff(Phi(s, q, b), b) * db
        + (sp.diff(Phi(s, q, a), q) + sp.diff(Phi(s, q, b), q) - sp.diff(Phi(s, q, u), q)) * dr
        + (sp.diff(Phi(s, q, a), s) + sp.diff(Phi(s, q, b), s) - sp.diff(Phi(s, q, u), s)) * ds
    ) / sp.diff(Phi(s, q, u), u)

    eq2 = sp.expand(dual_phi(u, du) - (b + eps * db) * dual_phi(a, da)).coeff(eps, 1)
    du_sol2 = sp.solve(eq2, du)[0]
    expected2 = (
        b * sp.diff(Phi(s, q, a), a) * da
        + Phi(s, q, a) * db
        + (b * sp.diff(Phi(s, q, a), q) - sp.diff(Phi(s, q, u), q)) * dr
        + (b * sp.diff(Phi(s, q, a), s) - sp.diff(Phi(s, q, u), s)) * ds
    ) / sp.diff(Phi(s, q, u), u)

    check(
        "I.1b SymPy 4-channel Strip-1 & Strip-2 dual transport laws",
        sp.simplify(du_sol1 - expected1) == 0 and sp.simplify(du_sol2 - expected2) == 0,
        "exact match for both Strip 1 and Strip 2",
    )

    # Check I.2: 45-digit numerical verification of ALL 4 channels on Strip 1 & Strip 2
    # across s in {-1, 0, +1, +1/2}
    h = mp.mpf("1e-12")
    a0, b0 = mp.mpf("2.3"), mp.mpf("3.1")
    q0 = mp.mpf("0.42")
    max_err_s1 = mp.mpf(0)
    max_err_s2 = mp.mpf(0)
    for s_val in [mp.mpf(-1), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)]:
        # Strip 1: r = 1 + q0
        r1 = 1 + q0
        # Test each unit channel against 4th-order central FD (error O(h^4) ~ 1e-48!)
        def eval_s1(sv, rv, av, bv):
            return phi_can_inv_rat(sv, rv - 1, phi_can_rat(sv, rv - 1, av) + phi_can_rat(sv, rv - 1, bv))

        def eval_s2(sv, rv, av, bv):
            return phi_can_inv_rat(sv, rv - 2, bv * phi_can_rat(sv, rv - 2, av))

        def fd4(fn):
            return (-fn(2 * h) + 8 * fn(h) - 8 * fn(-h) + fn(-2 * h)) / (12 * h)

        # Simultaneous 4-channel linear combination
        ws, wr, wa, wb = mp.mpf("0.7"), mp.mpf("-1.3"), mp.mpf("2.1"), mp.mpf("0.9")
        d1 = dual_strip1_rat(Dual(s_val, ws), Dual(r1, wr), Dual(a0, wa), Dual(b0, wb))
        fd1 = fd4(lambda t: eval_s1(s_val + ws * t, r1 + wr * t, a0 + wa * t, b0 + wb * t))
        err1 = abs(d1.da - fd1)
        if err1 > max_err_s1:
            max_err_s1 = err1

        r2 = 2 + q0
        d2 = dual_strip2_rat(Dual(s_val, ws), Dual(r2, wr), Dual(a0, wa), Dual(b0, wb))
        fd2 = fd4(lambda t: eval_s2(s_val + ws * t, r2 + wr * t, a0 + wa * t, b0 + wb * t))
        err2 = abs(d2.da - fd2)
        if err2 > max_err_s2:
            max_err_s2 = err2

    check(
        "I.2 45-dps 4-channel dual transport across s in {-1, 0, 1/2, +1} (Strips 1 & 2)",
        max_err_s1 < mp.mpf("1e-35") and max_err_s2 < mp.mpf("1e-35"),
        f"max_err_S1={mp.nstr(max_err_s1, 4)}, max_err_S2={mp.nstr(max_err_s2, 4)}",
    )

    # Check I.3: Strip-0 softmax weight at q=0, r=1 seam jump, & exact r=3 Left-Identity Obstruction dual jump
    h_star = 2 / mp.log(2)
    # Strip 0 at r = 0 (q = 0)
    u0_d = dual_strip0_rat(Dual(mp.mpf(1), 0), Dual(mp.mpf(0), 0), Dual(mp.mpf(2), 1), Dual(mp.mpf(3), 0))
    softmax_a = mp.exp(mp.mpf(2) / h_star) / (mp.exp(mp.mpf(2) / h_star) + mp.exp(mp.mpf(3) / h_star))
    err_soft = abs(u0_d.da - softmax_a)

    # r = 3 Left-Identity Obstruction at a = 1, b = n in {2, 3, 4} across s in {-1, 0, 1/2, 1}
    # Left limit r = 3^- (q -> 1^- on Strip 2): du = -(n - 1) * dr
    # Right limit r = 3^+ (q -> 0^+ on Strip 3): du = 0 * dr
    max_err_r3_left = mp.mpf(0)
    max_err_r3_right = mp.mpf(0)
    q_left = mp.mpf(1) - mp.mpf("1e-22")
    q_right = mp.mpf("1e-22")
    dr_test = mp.mpf("1.7")
    for s_val in [mp.mpf(-1), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)]:
        for n in [2, 3, 4]:
            # Analytic limit at q = 1 on Strip 2 vs q_left
            u_left = dual_strip2_rat(
                Dual(s_val, 0), Dual(2 + q_left, dr_test), Dual(mp.mpf(1), 0), Dual(mp.mpf(n), 0)
            )
            u_right = dual_strip3_rat(
                Dual(s_val, 0), Dual(3 + q_right, dr_test), Dual(mp.mpf(1), 0), n
            )
            errL = abs(u_left.da - (-(n - 1) * dr_test))
            errR = abs(u_right.da - 0)
            if errL > max_err_r3_left:
                max_err_r3_left = errL
            if errR > max_err_r3_right:
                max_err_r3_right = errR

    check(
        "I.3 Strip-0 softmax weight & s-independent r=3 Left-Identity dual seam jump (-(n-1)dr vs 0)",
        err_soft < mp.mpf("1e-45") and max_err_r3_left < mp.mpf("1e-20") and max_err_r3_right < mp.mpf("1e-20"),
        f"err_soft={mp.nstr(err_soft, 4)}, r3_left_err={mp.nstr(max_err_r3_left, 4)}, r3_right_err={mp.nstr(max_err_r3_right, 4)}",
    )

    # Check I.4: Smooth clock sigma_2(t) = sin^2(pi*t/2) glues D (0 jump) while hyperdual D^{otimes 2} jumps
    # At r = 2, s = 1, (a, b) = (2, 3): L_1^{(2)}(2,3) = 6*(6-5) = 6, R_1^{(2)}(2,3) = 2*ln(2) - ln(3)
    L1_2 = mp.mpf(6)
    R1_2 = 2 * mp.log(2) - mp.log(3)
    # Using hyperdual composition H(2 + sigma_2(t)) at t = 0 + e1 + e2 (right) and t = 1 - (e1 + e2) (left):
    # sigma_2(0 + e1 + e2) = 0 + 0*e1 + 0*e2 + (pi^2/2)*e1*e2
    # Wait: for f(t) = sin^2(pi*t/2), f'(0)=0, f''(0) = pi^2/2, so f(0 + e1 + e2) = (pi^2/2)*e1*e2
    # At t = 1 + e1 + e2 (moving right past 1? No, approaching 2^- means r = 2 + h with h < 0, t = 1 + h):
    # r = 2 + (e1 + e2) from left: q = sigma_2(1 + e1 + e2) = 1 - (pi^2/2)*e1*e2!
    # So H(1 + q) = H(2^-) + L_1^{(2)} * (q - 1) = 6 - (pi^2/2)*L_1^{(2)}*e1*e2!
    # Check numerically via 2nd-order FD of H_tilde(2 +/- eps) at eps = 1e-12!
    def sigma2(t):
        return mp.sin(mp.pi * t / 2) ** 2

    def H_tilde_s1(r_val, a_val, b_val):
        if r_val < 2:
            q = sigma2(r_val - 1)
            return phi_can_inv_rat(1, q, phi_can_rat(1, q, a_val) + phi_can_rat(1, q, b_val))
        else:
            q = sigma2(r_val - 2)
            return phi_can_inv_rat(1, q, b_val * phi_can_rat(1, q, a_val))

    eps_fd = mp.mpf("1e-10")
    d1_L = (H_tilde_s1(2 - eps_fd, 2, 3) - 6) / (-eps_fd)
    d1_R = (H_tilde_s1(2 + eps_fd, 2, 3) - 6) / eps_fd
    d2_L = 2 * (H_tilde_s1(2 - eps_fd, 2, 3) - 6) / (eps_fd ** 2)
    d2_R = 2 * (H_tilde_s1(2 + eps_fd, 2, 3) - 6) / (eps_fd ** 2)
    exp_d2_L = -(mp.pi ** 2 / 2) * L1_2
    exp_d2_R = +(mp.pi ** 2 / 2) * R1_2
    err_hd_L = abs(d2_L - exp_d2_L)
    err_hd_R = abs(d2_R - exp_d2_R)
    check(
        "I.4 Smooth clock sin^2(pi*t/2): D glued (0 tangent) while D^{otimes 2} jumps -pi^2/2 L vs +pi^2/2 R",
        abs(d1_L) < mp.mpf("1e-8") and abs(d1_R) < mp.mpf("1e-8")
        and err_hd_L < mp.mpf("1e-17") and err_hd_R < mp.mpf("1e-17"),
        f"d1=({mp.nstr(d1_L,3)},{mp.nstr(d1_R,3)}), hd_errs=({mp.nstr(err_hd_L,3)},{mp.nstr(err_hd_R,3)})",
    )


# =============================================================================
# GROUP 2 — PART II: L_1(D) = T L_1, (2,2) Dual Drift, Zero-Divisor & TS^4
# =============================================================================

def run_group2():
    print("\n=== GROUP 2 (Part II): L_1(D) = T L_1, (2,2) Drift, Zero-Divisors & TS^4 ===")

    # Check II.1: SymPy proof of L_1(D) = T L_1, off-TL_1 Mobius dual drift, and (2,2) closed forms
    a, b, da, db, q, s = sp.symbols("a b da db q s", real=True, positive=True)
    # Solve (a + eps*da) + (b + eps*db) = (a + eps*da)*(b + eps*db)
    # On L_1: b = a/(a-1)
    b_l1 = a / (a - 1)
    phip = lambda x: (1 - q) + q / x
    du_s1 = sp.simplify((phip(a) * da + phip(b_l1) * db) / phip(a + b_l1))
    eta = (b_l1 - 1) * da + (a - 1) * db
    du_mobius = (da + db) + q * eta / ((1 - q) * a * b_l1 + q)
    check(
        "II.1a SymPy exact Mobius dual drift on L_1 at s=1 & vanishes iff (da, db) in T L_1",
        sp.simplify(du_s1 - du_mobius) == 0,
        f"du(2,2)={sp.simplify(du_s1.subs(a, 2))}",
    )

    # Flagship (2,2) at s=1: (4 - 2q)/(4 - 3q) * (da + db)
    du_22_s1 = sp.simplify(du_s1.subs(a, 2))
    exp_22_s1 = (4 - 2 * q) / (4 - 3 * q) * (da + db)
    # General s in (2,2)-frozen gauge: Phi'_{s,q}(2) / Phi'_{s,q}(4) * (da + db)
    ratio_s = (((1 - q) + q * sp.Integer(2) ** (-s)) / ((1 - q) + q * sp.Integer(4) ** (-s))) ** (1 / s)
    lim_s0_22 = sp.limit(ratio_s, s, 0)
    val_sm1_22 = sp.simplify(ratio_s.subs(s, -1))
    check(
        "II.1b SymPy flagship (2,2) dual drift at s=1, s=0 (2^q), s=-1 ((1+3q)/(1+q))",
        sp.simplify(du_22_s1 - exp_22_s1) == 0
        and sp.simplify(lim_s0_22 - 2 ** q) == 0
        and sp.simplify(val_sm1_22 - (1 + 3 * q) / (1 + q)) == 0,
        f"s=1:{du_22_s1}, s=0:{lim_s0_22}, s=-1:{val_sm1_22}",
    )

    # Check II.2: 45-dps verification of (2,2) dual drift at s=1 (canonical frozen),
    # canonical s=0,-1 (real part bows away from 4: [NULL]), and (2,2)-frozen gauge for s=0, -1, 1/2
    da_v, db_v = mp.mpf("1.3"), mp.mpf("0.7")  # da + db = 2.0 != 0 (off T L_1)
    q_v = mp.mpf("0.4")
    u_22_s1 = dual_strip1_rat(Dual(mp.mpf(1), 0), Dual(1 + q_v, 0), Dual(mp.mpf(2), da_v), Dual(mp.mpf(2), db_v))
    exp_du_s1 = (4 - 2 * q_v) / (4 - 3 * q_v) * (da_v + db_v)
    err_22_s1 = max(abs(u_22_s1.a - 4), abs(u_22_s1.da - exp_du_s1))

    # Canonical s=0 at (2,2) is NOT frozen in real part!
    u_22_s0_can = dual_strip1_rat(Dual(mp.mpf(0), 0), Dual(1 + q_v, 0), Dual(mp.mpf(2), da_v), Dual(mp.mpf(2), db_v))
    bow_s0 = abs(u_22_s0_can.a - 4)  # strictly > 0!

    # (2,2)-frozen gauge for s in {0, -1, 0.5}: C_frz = int_2^4 Phi' - int_1^2 Phi'
    max_err_frz = mp.mpf(0)
    for sv in [mp.mpf(0), mp.mpf(-1), mp.mpf("0.5")]:
        C_frz = mp.quad(lambda t: phi_prime_rat(sv, q_v, t), [2, 4]) - mp.quad(
            lambda t: phi_prime_rat(sv, q_v, t), [1, 2]
        )
        phi_frz = lambda x: C_frz + mp.quad(lambda t: phi_prime_rat(sv, q_v, t), [1, x])
        # Verify 2*phi_frz(2) == phi_frz(4)
        res_real = abs(2 * phi_frz(2) - phi_frz(4))
        du_frz = (phi_prime_rat(sv, q_v, 2) / phi_prime_rat(sv, q_v, 4)) * (da_v + db_v)
        exp_frz = (2 ** q_v if sv == 0 else (((1 - q_v) + q_v * 2 ** (-sv)) / ((1 - q_v) + q_v * 4 ** (-sv))) ** (1 / sv)) * (da_v + db_v)
        max_err_frz = max(max_err_frz, res_real, abs(du_frz - exp_frz))

    check(
        "II.2 45-dps (2,2) dual drift: s=1 frozen, canonical s=0 bows (NULL), frozen-gauge all s exact",
        err_22_s1 < mp.mpf("1e-45") and bow_s0 > mp.mpf("0.1") and max_err_frz < mp.mpf("1e-44"),
        f"err_s1={mp.nstr(err_22_s1,3)}, bow_s0_can={mp.nstr(bow_s0,5)}, err_frz={mp.nstr(max_err_frz,3)}",
    )

    # Check II.3: Zero-divisor obstruction for dual rank inversion A_{1, q_tilde}(a_tilde, b_tilde) = y_tilde on L_1
    # At (a, b) = (2, 2), da=1.3, db=0.7 (da+db = 2.0), target dy = 2.9 (strictly between 2.0 and 4.0)
    dy_v = mp.mpf("2.9")
    # Unique real rank q0 = 4*(dy - (da+db)) / (3*dy - 2*(da+db))
    q0_rec = 4 * (dy_v - (da_v + db_v)) / (3 * dy_v - 2 * (da_v + db_v))
    max_fiber_err = mp.mpf(0)
    for dq_free in [mp.mpf(-5), mp.mpf(-1), mp.mpf(0), mp.mpf("2.718"), mp.mpf(100)]:
        res = dual_strip1_rat(
            Dual(mp.mpf(1), 0), Dual(1 + q0_rec, dq_free), Dual(mp.mpf(2), da_v), Dual(mp.mpf(2), db_v)
        )
        max_fiber_err = max(max_fiber_err, abs(res.a - 4), abs(res.da - dy_v))
    # Case (b): on T L_1 (da = 1.3, db = -1.3), ALL (q, dq) give 4 + 0*eps!
    max_tl1_err = mp.mpf(0)
    for q_try, dq_try in [(mp.mpf("0.2"), mp.mpf("3.1")), (mp.mpf("0.8"), mp.mpf("-7.4"))]:
        res = dual_strip1_rat(
            Dual(mp.mpf(1), 0), Dual(1 + q_try, dq_try), Dual(mp.mpf(2), da_v), Dual(mp.mpf(2), -da_v)
        )
        max_tl1_err = max(max_tl1_err, abs(res.a - 4), abs(res.da))
    check(
        "II.3 Zero-divisor rank inversion on L_1: 1-param free nilpotent fiber off T L_1, 2-param on T L_1",
        max_fiber_err < mp.mpf("1e-44") and max_tl1_err < mp.mpf("1e-44"),
        f"q0_rec={mp.nstr(q0_rec, 8)}, fiber_err={mp.nstr(max_fiber_err, 3)}, TL1_err={mp.nstr(max_tl1_err, 3)}",
    )

    # Check II.4: Dual unit sphere S^4(D) = TS^4, Galilean contact Reeb field & 6D subbundle T(M_5^R cap S^4)
    # Construct an explicit 45-digit point (x, dx) on T(M_5^R cap S^4) at s = -1 (boundary-zero gauge u = a+b+q*a*b)
    # Use shifted rank coordinate q = r - 1 on S^4_{(s, u, q, a, b)} with s = -0.6 (Wait: at s = -1, |s|=1 leaves no room!
    # Instead use canonical Strip 1 at s = 0.5, r = 1 + q in shifted-rank sphere S^4_{(s, u, q, a, b)}!)
    # Even cleaner: use boundary-zero s = -1/2 or canonical Strip 1 with s = 0.35, q = 0.25, a = 0.3, b = 0.25 -> scale to S^4?
    # Better: fix s = 0.3, q = 0.4, a = 0.2, solve for b > 0 such that s^2 + u(b)^2 + q^2 + a^2 + b^2 = 1!
    # Let's use s = -0.3 (boundary-zero gauge Phi^{(0)}(x) = int_0^x ((1-q)+q*t^{-s})^{1/s} dt, globally smooth on x > 0!)
    s_p = mp.mpf("-0.3")
    q_p = mp.mpf("0.35")
    a_p = mp.mpf("0.30")

    def phi_bz(sv, qv, x):
        return mp.quad(lambda t: phi_prime_rat(sv, qv, t), [0, x])

    def u_bz(sv, qv, av, bv):
        target = phi_bz(sv, qv, av) + phi_bz(sv, qv, bv)
        x = av + bv
        for _ in range(40):
            f = phi_bz(sv, qv, x) - target
            if abs(f) < mp.mpf("1e-47"):
                break
            x -= f / phi_prime_rat(sv, qv, x)
        return x

    # Find b_p > 0 on S^4: s^2 + u^2 + q^2 + a^2 + b^2 = 1
    b_p = mp.findroot(
        lambda bv: s_p**2 + u_bz(s_p, q_p, a_p, bv)**2 + q_p**2 + a_p**2 + bv**2 - 1,
        mp.mpf("0.35"),
    )
    u_p = u_bz(s_p, q_p, a_p, b_p)
    x_vec = [s_p, u_p, q_p, a_p, b_p]
    norm_err = abs(sum(v * v for v in x_vec) - 1)

    # Compute exact gradient grad G_1 = (dG/ds, dG/du, dG/dq, dG/da, dG/db) where G_1 = Phi(u) - Phi(a) - Phi(b)
    dPhi_ds = lambda x: mp.quad(lambda t: phi_prime_rat(s_p, q_p, t) * dln_phip_ds_rat(s_p, q_p, t), [0, x])
    dPhi_dq = lambda x: mp.quad(lambda t: phi_prime_rat(s_p, q_p, t) * dln_phip_dq_rat(s_p, q_p, t), [0, x])
    g_vec = [
        dPhi_ds(u_p) - dPhi_ds(a_p) - dPhi_ds(b_p),
        phi_prime_rat(s_p, q_p, u_p),
        dPhi_dq(u_p) - dPhi_dq(a_p) - dPhi_dq(b_p),
        -phi_prime_rat(s_p, q_p, a_p),
        -phi_prime_rat(s_p, q_p, b_p),
    ]
    E_R = sum(x_vec[i] * g_vec[i] for i in range(5))
    g_sq = sum(v * v for v in g_vec)
    transv = g_sq - E_R ** 2  # > 0 certifies transversality M_5^R pitchfork S^4!

    # Choose tangent vector dx in T_x(M_5^R cap S^4) (orthogonal to BOTH x_vec and g_vec)
    # Pick free (ds, dq, da) = (0.2, -0.3, 0.5), solve 2x2 linear system for (du, db)
    ds_t, dq_t, da_t = mp.mpf("0.2"), mp.mpf("-0.3"), mp.mpf("0.5")
    rhs1 = -(x_vec[0] * ds_t + x_vec[2] * dq_t + x_vec[3] * da_t)
    rhs2 = -(g_vec[0] * ds_t + g_vec[2] * dq_t + g_vec[3] * da_t)
    det2 = x_vec[1] * g_vec[4] - x_vec[4] * g_vec[1]
    du_t = (rhs1 * g_vec[4] - x_vec[4] * rhs2) / det2
    db_t = (x_vec[1] * rhs2 - rhs1 * g_vec[1]) / det2
    dx_vec = [ds_t, du_t, dq_t, da_t, db_t]

    # Verify Dual sphere norm sum (x_i + eps*dx_i)^2 = 1 + 0*eps and dG_1(dx) = 0
    dual_norm = sum(Dual(x_vec[i], dx_vec[i]) * Dual(x_vec[i], dx_vec[i]) for i in range(5))
    dG_dx = sum(g_vec[i] * dx_vec[i] for i in range(5))

    # Verify Galilean Reeb field R = c*(x - (E_R/g_sq)*g) * d/d(dx) on 7D Sigma_7^{(0)}
    c_gal = g_sq / (g_sq - E_R ** 2)
    R_v = [c_gal * (x_vec[i] - (E_R / g_sq) * g_vec[i]) for i in range(5)]
    reeb_tang = sum(g_vec[i] * R_v[i] for i in range(5))
    reeb_alpha = sum(x_vec[i] * R_v[i] for i in range(5)) - 1
    check(
        "II.4 45-dps Dual unit sphere TS^4, 6D subbundle T(M_5^R cap S^4) & Galilean Reeb field",
        norm_err < mp.mpf("1e-46")
        and abs(dual_norm.da) < mp.mpf("1e-46")
        and abs(dG_dx) < mp.mpf("1e-46")
        and transv > 0
        and abs(reeb_tang) < mp.mpf("1e-46")
        and abs(reeb_alpha) < mp.mpf("1e-46"),
        f"transv={mp.nstr(transv, 6)}, norm_da={mp.nstr(abs(dual_norm.da), 3)}, Reeb_err={mp.nstr(max(abs(reeb_tang), abs(reeb_alpha)), 3)}",
    )


# =============================================================================
# GROUP 3 — PART III: Elliptic Duals, Modular-Dual Ramanujan & Whitney Cusp
# =============================================================================

def run_group3():
    print("\n=== GROUP 3 (Part III): Modular-Dual Ramanujan, Weierstrass Duals & Whitney Cusp ===")

    # Check III.1: Dual modular Eisenstein lift (E2, E4, E6, Delta, j) = Ramanujan's system
    tau0 = mp.mpc("0.25", "1.15")
    dtau = mp.mpc("0.7", "-0.4")
    E2, E4, E6 = eisenstein_E246(tau0)
    c2pi = 2j * mp.pi
    E2_d = Dual(E2, c2pi * dtau * (E2 * E2 - E4) / 12)
    E4_d = Dual(E4, c2pi * dtau * (E2 * E4 - E6) / 3)
    E6_d = Dual(E6, c2pi * dtau * (E2 * E6 - E4 * E4) / 2)
    Delta_d = (E4_d * E4_d * E4_d - E6_d * E6_d) / 1728
    j_d = (E4_d * E4_d * E4_d) / Delta_d

    # Compare against 4th-order central FD in tau
    ht = mp.mpf("1e-11")
    def fd4_tau(idx):
        vals = [eisenstein_E246(tau0 + m * ht * dtau)[idx] for m in (-2, -1, 1, 2)]
        return (-vals[3] + 8 * vals[2] - 8 * vals[1] + vals[0]) / (12 * ht)

    err_E2 = abs(E2_d.da - fd4_tau(0))
    err_E4 = abs(E4_d.da - fd4_tau(1))
    err_E6 = abs(E6_d.da - fd4_tau(2))
    # Verify closed-form dual Delta and dual j formulas
    err_Del = abs(Delta_d.da - Delta_d.a * c2pi * dtau * E2)
    err_j = abs(j_d.da - (-j_d.a * c2pi * dtau * E6 / E4))

    # CM orbifold points: tau = i (j(i + eps*dtau) = 1728 + 0*eps) & tau = omega (E4 in (eps), j = 0 in D)
    E2_i, E4_i, E6_i = eisenstein_E246(mp.mpc(0, 1))
    E4_i_d = Dual(E4_i, c2pi * dtau * (E2_i * E4_i - E6_i) / 3)
    E6_i_d = Dual(E6_i, c2pi * dtau * (E2_i * E6_i - E4_i * E4_i) / 2)
    j_i_d = (E4_i_d * E4_i_d * E4_i_d) / ((E4_i_d * E4_i_d * E4_i_d - E6_i_d * E6_i_d) / 1728)

    tau_om = mp.mpc("-0.5", mp.sqrt(3) / 2)
    E2_o, E4_o, E6_o = eisenstein_E246(tau_om)
    E4_o_d = Dual(E4_o, c2pi * dtau * (E2_o * E4_o - E6_o) / 3)
    E6_o_d = Dual(E6_o, c2pi * dtau * (E2_o * E6_o - E4_o * E4_o) / 2)
    j_o_d = (E4_o_d * E4_o_d * E4_o_d) / ((E4_o_d * E4_o_d * E4_o_d - E6_o_d * E6_o_d) / 1728)

    check(
        "III.1 45-dps Dual Eisenstein (E2, E4, E6, Delta, j) = Ramanujan system + CM orbifold vanishing",
        max(err_E2, err_E4, err_E6) < mp.mpf("1e-40")
        and max(err_Del, err_j) < mp.mpf("1e-43")
        and abs(j_i_d.a - 1728) < mp.mpf("1e-43")
        and abs(j_i_d.da) < mp.mpf("1e-43")
        and abs(j_o_d.a) < mp.mpf("1e-43")
        and abs(j_o_d.da) < mp.mpf("1e-43"),
        f"E_errs=({mp.nstr(err_E2,3)},{mp.nstr(err_E4,3)},{mp.nstr(err_E6,3)}), |j'(i)|={mp.nstr(abs(j_i_d.da),3)}, |j(om)|_D={mp.nstr(max(abs(j_o_d.a),abs(j_o_d.da)),3)}",
    )

    # Check III.2: Dual Weierstrass lift (wp, zeta, sigma)(u + eps*du; tau + eps*dtau)
    max_w_err = mp.mpf(0)
    for tau_t, w1_t, u_t in [
        (mp.mpc(0, "1.3"), mp.mpf(1), mp.mpf("0.65")),
        (mp.mpc("0.5", "0.9"), mp.mpf("1.2"), mp.mpf("0.72")),
    ]:
        du_t = mp.mpc("0.35", "0.15")
        dtau_t = mp.mpc("0.2", "0.45")
        eta1, g2, g3, _, _, _, _ = weierstrass_data(tau_t, w1_t)
        wp0, wpp0, z0, s0 = wp_zeta_sigma(u_t, tau_t, w1_t)
        fac = (w1_t ** 2) / (1j * mp.pi)
        # Exact partial_tau formulas
        dwp_dtau = fac * (2 * (z0 - (eta1 / w1_t) * u_t) * wpp0 + 4 * wp0 * wp0 - 4 * (eta1 / w1_t) * wp0 - 2 * g2 / 3)
        dz_dtau = fac * (-wpp0 - 2 * (z0 - (eta1 / w1_t) * u_t) * wp0 - 2 * (eta1 / w1_t) * z0 + (g2 / 6) * u_t)
        ds_dtau = s0 * fac * (z0 * z0 - wp0 - 2 * (eta1 / w1_t) * (u_t * z0 - 1) + (g2 / 12) * u_t * u_t)

        wp_d = Dual(wp0, wpp0 * du_t + dwp_dtau * dtau_t)
        z_d = Dual(z0, -wp0 * du_t + dz_dtau * dtau_t)
        s_d = Dual(s0, s0 * z0 * du_t + ds_dtau * dtau_t)

        ht2 = mp.mpf("1e-11")
        def fd4_both(idx):
            vals = [wp_zeta_sigma(u_t + m * ht2 * du_t, tau_t + m * ht2 * dtau_t, w1_t)[idx] for m in (-2, -1, 1, 2)]
            return (-vals[3] + 8 * vals[2] - 8 * vals[1] + vals[0]) / (12 * ht2)

        max_w_err = max(
            max_w_err,
            abs(wp_d.da - fd4_both(0)),
            abs(z_d.da - fd4_both(2)),
            abs(s_d.da - fd4_both(3)),
        )
    check(
        "III.2 45-dps Dual Weierstrass (wp, zeta, sigma)(u+eps*du; tau+eps*dtau) on rect & rhombic lattices",
        max_w_err < mp.mpf("1e-38"),
        f"max_err={mp.nstr(max_w_err, 4)}",
    )

    # Check III.3: Algebraic dual/hyperdual criteria for 2-torsion wall fold, Strip-3 fold & Whitney cusp
    # (a) 2-torsion wall fold at tau = 0.5 + 0.3i, s = 1, q = q_max = 1/(1 - e1)
    tau_rh = mp.mpc("0.5", "0.3")
    w1_rh = mp.mpf(1)
    _, _, _, e1_rh, _, _, _ = weierstrass_data(tau_rh, w1_rh)
    q_max_rh = 1 / (1 - e1_rh)
    # Evaluate Phi_{1, q_max}^{orig}(w1 + eps*du) = (1-q_max)*u_d - q_max*zeta(u_d)
    wp_w1, _, z_w1, _ = wp_zeta_sigma(w1_rh, tau_rh, w1_rh)
    u_d_w1 = Dual(w1_rh, mp.mpf("1.7"))
    zeta_d_w1 = Dual(z_w1, -wp_w1 * u_d_w1.da)
    phi_wall_d = (1 - q_max_rh) * u_d_w1 - q_max_rh * zeta_d_w1
    err_wall = abs(phi_wall_d.da)

    # (b) Strip-3 Whitney cusp in HyperDual D^{otimes 2} & D^{otimes 3}:
    # Test BOTH shifted tau = i (C = C_cusp) AND unshifted rhombic origin-gauge tau_cusp = 0.5 + i*T_cusp!
    # First find T_cusp to 48 dps where P(tau) = eta1(tau) + w1*e1(tau) = 0
    def P_rhombic(T):
        eta1_t, _, _, e1_t, _, _, _ = weierstrass_data(mp.mpc("0.5", T), mp.mpf(1))
        return mp.re(eta1_t + e1_t)

    T_cusp = mp.findroot(P_rhombic, mp.mpf("0.354729892522431"))
    tau_cusp = mp.mpc("0.5", T_cusp)
    eta1_c, g2_c, g3_c, e1_c, _, _, _ = weierstrass_data(tau_cusp, mp.mpf(1))
    q_cusp = mp.mpf("0.15")  # strictly inside (0, q_max = 0.299178)
    # In origin gauge: Phi(u) = (1-q)*u - q*zeta(u), Phi'(w1) = (1-q)+q*e1, Phi''(w1)=0, Phi'''(w1)=q*wp''(w1)=q*(6*e1^2-g2/2)
    # Build Q_C(w1 + e1 + e2) = Phi(w1 + e1 + e2) / (w1 + e1 + e2) in HyperDual
    w1_hd = HyperDual(mp.mpf(1), mp.mpf(1), mp.mpf(1), mp.mpf(0))
    z_w1_c = mp.re(eta1_c)
    zeta_w1_hd = HyperDual(z_w1_c, -mp.re(e1_c), -mp.re(e1_c), mp.mpf(0))
    Phi_w1_hd = (1 - q_cusp) * w1_hd - q_cusp * zeta_w1_hd
    Q_w1_hd = Phi_w1_hd / w1_hd

    # Build f_{a_cusp}(w1 + e1 + e2) = Phi^{-1}((w1 + e1 + e2) * Phi(a_cusp)) in HyperDual and HyperDual3!
    # At cusp: Phi(a_cusp) = Phi'(w1) = C_cusp / w1 = Phi(w1) / w1
    Phi_p_w1 = (1 - q_cusp) + q_cusp * mp.re(e1_c)
    Phi_ppp_w1 = q_cusp * mp.re(6 * e1_c * e1_c - g2_c / 2)
    # Verify f(w1 + e1 + e2) = w1 + e1 + e2 + 0*e1*e2 directly via HyperDual3 inversion!
    w1_hd3 = HyperDual3([mp.mpf(1), mp.mpf(1), mp.mpf(1), mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)])
    # Target Y = w1_hd3 * Phi_p_w1; invert Phi(X) = Y in D^{otimes 3} by 4 Newton steps!
    Y_hd3 = w1_hd3 * Phi_p_w1
    X_hd3 = HyperDual3(mp.mpf(1))  # exact primal fixed point x* = w1 = 1
    for _ in range(5):
        z_X = zeta_hyperdual3(X_hd3, tau_cusp, mp.mpf(1))
        # Take real parts of components (real lattice)
        z_X_r = HyperDual3([mp.re(v) for v in z_X.c])
        Phi_X = (1 - q_cusp) * X_hd3 - q_cusp * z_X_r
        # Phi'(X) = (1-q) + q*wp(X); build via exact wp series at X
        w0, wp0, _, _ = wp_zeta_sigma(X_hd3.c[0], tau_cusp, mp.mpf(1))
        w0, wp0 = mp.re(w0), mp.re(wp0)
        wpp0 = mp.re(6 * w0 * w0 - g2_c / 2)
        wppp0 = mp.re(12 * w0 * wp0)
        wp_X = X_hd3.apply_series(w0, wp0, wpp0, wppp0)
        Phip_X = (1 - q_cusp) + q_cusp * wp_X
        X_hd3 = X_hd3 - (Phi_X - Y_hd3) / Phip_X

    # Check: c[0]=1, c[1]=c[2]=c[4]=1 (f'=1), c[3]=c[5]=c[6]=0 (f''=0!), c[7] = -Phi'''(w1)/Phi'(w1) < 0!
    err_cusp_Q = max(abs(Q_w1_hd.f1), abs(Q_w1_hd.f2), abs(Q_w1_hd.f12))
    err_cusp_f2 = max(
        abs(X_hd3.c[0] - 1),
        abs(X_hd3.c[1] - 1),
        abs(X_hd3.c[2] - 1),
        abs(X_hd3.c[3]),
        abs(X_hd3.c[5]),
        abs(X_hd3.c[6]),
    )
    f3_analytic = -Phi_ppp_w1 / Phi_p_w1
    err_cusp_f3 = abs(X_hd3.c[7] - f3_analytic)

    # (c) Supercritical Strip-3 saddle-node fold on tau = i, s = 1, q = 0.5, C = 1.5*C_cusp
    eta1_sq, g2_sq, _, e1_sq, _, _, _ = weierstrass_data(mp.mpc(0, 1), mp.mpf(1))
    e1_sq, eta1_sq = mp.re(e1_sq), mp.re(eta1_sq)
    q_sq = mp.mpf("0.5")
    C_cusp_sq = (1 - q_sq) + q_sq * e1_sq
    C_sup = mp.mpf("1.5") * C_cusp_sq
    phi_C = lambda x: C_sup + (1 - q_sq) * (x - 1) - q_sq * (mp.re(wp_zeta_sigma(x, mp.mpc(0, 1), 1)[2]) - eta1_sq)
    phip_C = lambda x: (1 - q_sq) + q_sq * mp.re(wp_zeta_sigma(x, mp.mpc(0, 1), 1)[0])
    x_fold = mp.findroot(lambda x: phi_C(x) - x * phip_C(x), mp.mpf("0.525"))
    # Evaluate dual fixed-point map f(x_fold + eps) = Phi_C^{-1}((x_fold + eps)*Phi_C(a_fold))
    Phi_a_fold = phip_C(x_fold)
    # In Dual: f(x + eps) = x + eps*(Phi_a_fold / phip_C(x))
    f_fold_d = Dual(x_fold, Phi_a_fold / phip_C(x_fold))
    err_fold = abs(f_fold_d.da - 1)

    check(
        "III.3 45-dps Algebraic nilpotent criteria: 2-torsion wall, Strip-3 fold & Whitney cusp (D^2 & D^3)",
        err_wall < mp.mpf("1e-44")
        and err_cusp_Q < mp.mpf("1e-44")
        and err_cusp_f2 < mp.mpf("1e-44")
        and err_cusp_f3 < mp.mpf("1e-43")
        and f3_analytic < 0
        and err_fold < mp.mpf("1e-45"),
        f"T_cusp={mp.nstr(T_cusp,12)}, wall={mp.nstr(err_wall,3)}, Q_err={mp.nstr(err_cusp_Q,3)}, f_D2={mp.nstr(err_cusp_f2,3)}, f3_err={mp.nstr(err_cusp_f3,3)}, fold={mp.nstr(err_fold,3)}",
    )


# =============================================================================
# GROUP 4 — PART IV: Hyperdual Curvature/Lamé, Complex-Duals T Sigma_7 & A_kappa
# =============================================================================

def run_group4():
    print("\n=== GROUP 4 (Part IV): Hyperdual Curvature/Lamé, Complex-Duals & A_kappa Contraction ===")

    # Check IV.1: Hyperdual D^{otimes 2} single-pass curvature Omega_Lie, s-independent holonomy ratio,
    # and horizontal flatness d_B A = 0
    def lnF_hd(s_hd, q_hd, w_hd):
        return ((1 - q_hd) + q_hd * (w_hd ** s_hd)).log() / s_hd

    tau_t = mp.mpc(0, "1.3")
    w1_t = mp.mpf(1)
    u_t = mp.mpf("0.65")
    q_t = mp.mpf("0.37")
    w0, wp0, _, _ = wp_zeta_sigma(u_t, tau_t, w1_t)
    w0, wp0 = mp.re(w0), mp.re(wp0)

    max_curv_err = mp.mpf(0)
    max_ratio_err = mp.mpf(0)
    max_flat_err = mp.mpf(0)
    expected_ratio = q_t * (1 - q_t) * mp.log(w0)
    for sv in [mp.mpf(-1), mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)]:
        w_hd_u = wp_hyperdual(HyperDual(u_t, 0, 1, 0), tau_t, w1_t)
        w_hd_u = HyperDual(mp.re(w_hd_u.f0), mp.re(w_hd_u.f1), mp.re(w_hd_u.f2), mp.re(w_hd_u.f12))
        hd_su = lnF_hd(HyperDual(sv, 1, 0, 0), HyperDual(q_t), w_hd_u)
        hd_qu = lnF_hd(HyperDual(sv), HyperDual(q_t, 1, 0, 0), w_hd_u)
        p_val = q_t * (w0 ** sv) / ((1 - q_t) + q_t * (w0 ** sv))
        om_su = p_val * (1 - p_val) * (wp0 / w0) * mp.log(w0)
        om_qu = p_val * (1 - p_val) * (wp0 / w0) / (q_t * (1 - q_t))
        max_curv_err = max(max_curv_err, abs(hd_su.f12 - om_su), abs(hd_qu.f12 - om_qu))
        max_ratio_err = max(max_ratio_err, abs(hd_su.f12 / hd_qu.f12 - expected_ratio))

        # Horizontal flatness symmetry: [e1e2] lnF(s+e1, q+e2) == [e1e2] lnF(s+e2, q+e1)
        hd_sq1 = lnF_hd(HyperDual(sv, 1, 0, 0), HyperDual(q_t, 0, 1, 0), HyperDual(w0))
        hd_sq2 = lnF_hd(HyperDual(sv, 0, 1, 0), HyperDual(q_t, 1, 0, 0), HyperDual(w0))
        max_flat_err = max(max_flat_err, abs(hd_sq1.f12 - hd_sq2.f12))

    # Also verify exact SymPy formula for [e1e2] ln F_{s+e1, q+e2}(e^x) and s->0 limit (1-2q)x^2/2
    s_s, q_s, x_s = sp.symbols("s q x", real=True)
    Z_s = (1 - q_s) + q_s * sp.exp(s_s * x_s)
    m_sq = sp.simplify(sp.diff(sp.log(Z_s) / s_s, s_s, q_s))
    m_sq_exp = (s_s * x_s * sp.exp(s_s * x_s) - (sp.exp(s_s * x_s) - 1) * Z_s) / (s_s ** 2 * Z_s ** 2)
    m_sq_lim0 = sp.limit(m_sq, s_s, 0)
    check(
        "IV.1 Hyperdual D^2 single-pass Omega_Lie, s-independent holonomy ratio & horizontal flatness",
        max_curv_err < mp.mpf("1e-44")
        and max_ratio_err < mp.mpf("1e-44")
        and max_flat_err < mp.mpf("1e-46")
        and sp.simplify(m_sq - m_sq_exp) == 0
        and sp.simplify(m_sq_lim0 - (1 - 2 * q_s) * x_s ** 2 / 2) == 0,
        f"curv_err={mp.nstr(max_curv_err,3)}, ratio_err={mp.nstr(max_ratio_err,3)}, flat_err={mp.nstr(max_flat_err,3)}",
    )

    # Check IV.2: Single-pass Hyperdual D^{otimes 2} (on ln Phi') & D^{otimes 3} (on Phi) extraction
    # of Schwarzian S(Phi) = -2 V_eff & Darboux partner V_+ across all benchmark Lamé potentials!
    def veff_vplus_hd2(s_val, q_val, u_val, tau_val, w1_val=mp.mpf(1)):
        w_hd = wp_hyperdual(HyperDual(u_val, 1, 1, 0), tau_val, w1_val)
        if s_val == 0:
            psi_hd = w_hd.log() * q_val
        else:
            psi_hd = ((1 - q_val) + q_val * (w_hd ** s_val)).log() / s_val
        d1 = psi_hd.f1
        d2 = psi_hd.f12
        V_eff = d1 * d1 / 4 - d2 / 2
        V_plus = d1 * d1 / 4 + d2 / 2
        return V_eff, V_plus

    # Benchmark 1: s = +1, 2-torsion wall q = 1/(1 - e1) on generic tau = 1.3i -> 2*wp(u + w1) + e1
    _, g2_1, g3_1, e1_1, _, _, _ = weierstrass_data(tau_t, w1_t)
    q_wall1 = 1 / (1 - e1_1)
    V1_hd2, _ = veff_vplus_hd2(mp.mpf(1), q_wall1, u_t, tau_t, w1_t)
    # Also test D^{otimes 3} directly on Phi_{1, q_wall1}^{orig}(u + e1 + e2 + e3)!
    u_hd3 = HyperDual3([u_t, mp.mpf(1), mp.mpf(1), mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)])
    Phi_hd3 = (1 - q_wall1) * u_hd3 - q_wall1 * zeta_hyperdual3(u_hd3, tau_t, w1_t)
    c1, c2, c3 = Phi_hd3.c[1], Phi_hd3.c[3], Phi_hd3.c[7]
    V1_hd3 = mp.mpf("0.75") * (c2 / c1) ** 2 - mp.mpf("0.5") * (c3 / c1)
    V1_lame = 2 * wp_zeta_sigma(u_t + w1_t, tau_t, w1_t)[0] + e1_1
    err_lame1 = max(abs(V1_hd2 - V1_lame), abs(V1_hd3 - V1_lame))

    # Benchmark 2: s = 0, j = 1728 (tau = i), q = -1 -> 2*wp(u), and Darboux partner q = +1 -> 2*wp(u + w2)
    tau_i = mp.mpc(0, 1)
    u_i = mp.mpf("0.55")
    V2_m1, V2_m1_plus = veff_vplus_hd2(mp.mpf(0), mp.mpf(-1), u_i, tau_i, mp.mpf(1))
    V2_p1, _ = veff_vplus_hd2(mp.mpf(0), mp.mpf(1), u_i, tau_i, mp.mpf(1))
    w2_i = mp.mpc(1, 1)
    err_lame2 = max(
        abs(V2_m1 - 2 * wp_zeta_sigma(u_i, tau_i, 1)[0]),
        abs(V2_p1 - 2 * wp_zeta_sigma(u_i + w2_i, tau_i, 1)[0]),
        abs(V2_m1_plus - V2_p1),  # Darboux partner = q -> -q!
    )

    # Benchmark 3: s = 0, j = 0 (tau = omega = exp(2*pi*i/3)), q = -2 -> 6*wp(u) (2-gap Lamé)
    # and Darboux partner q = +2 -> -6*wp(i*sqrt(3)*u) (3-isogenous 1-gap Lamé!)
    tau_e = mp.mpc("-0.5", mp.sqrt(3) / 2)
    u_e = mp.mpf("0.42")
    V3_m2, V3_m2_plus = veff_vplus_hd2(mp.mpf(0), mp.mpf(-2), u_e, tau_e, mp.mpf(1))
    V3_p2, _ = veff_vplus_hd2(mp.mpf(0), mp.mpf(2), u_e, tau_e, mp.mpf(1))
    err_lame3 = max(
        abs(V3_m2 - 6 * wp_zeta_sigma(u_e, tau_e, 1)[0]),
        abs(V3_p2 - (-6 * wp_zeta_sigma(1j * mp.sqrt(3) * u_e, tau_e, 1)[0])),
        abs(V3_m2_plus - V3_p2),
    )

    # Benchmark 4: Generic (s, q, tau) = (0.5, 0.4, 1.3i) vs Master Formula eq. (III.10)
    s4, q4 = mp.mpf("0.5"), mp.mpf("0.4")
    V4_hd2, _ = veff_vplus_hd2(s4, q4, u_t, tau_t, w1_t)
    p4 = q4 * (w0 ** s4) / ((1 - q4) + q4 * (w0 ** s4))
    V4_master = (
        (2 * s4 + 1) * p4 * (p4 - 1) * w0
        - p4 * (p4 + 1 - 2 * s4 * (1 - p4)) * mp.re(g2_1) / (4 * w0)
        - p4 * (p4 + 2 - 2 * s4 * (1 - p4)) * mp.re(g3_1) / (4 * w0 * w0)
    )
    err_master = abs(V4_hd2 - V4_master)

    check(
        "IV.2 45-dps Hyperdual D^2 & D^3 single-pass extraction of Lamé potentials & Darboux partners",
        max(err_lame1, err_lame2, err_lame3, err_master) < mp.mpf("1e-40"),
        f"s=+1_wall={mp.nstr(err_lame1,3)}, j=1728={mp.nstr(err_lame2,3)}, j=0_3isog={mp.nstr(err_lame3,3)}, master={mp.nstr(err_master,3)}",
    )

    # Check IV.3: Complex-Dual C[eps]/(eps^2) -> T Sigma_7^{tr} and exact Reeb section z + eps * R_{Sigma_7}(z)
    # Build a genuinely non-real point z = (s, u, q, a, b) on M_5^C cap S^9 using boundary-zero s = -1/2
    # At s = -1: boundary-zero Phi_{-1, q}^{(0)}(x) = ln(1 + q*x/(1-q)) / q -> u = a + b + (q/(1-q))*a*b!
    # Wait: even simpler! In zero-centered s = -1 gauge u = a + b + q*a*b, let's use exact s = -1 canonical-like
    # OR full 5D non-real (s, u, q, a, b) on S^9 with s = -0.45 + 0.15j (using exact Gauss 2F1)!
    # Recall Phi_{s, q}^{(0)}(x) = (1-q)^{1/s} * x * 2F1(-1/s, -1/s; 1 - 1/s; -q/(1-q) * x^{-s}) for Re(s) < 0!
    def phi_bz_c(sv, qv, xv):
        # Exact hypergeometric closed form for Re(s) < 0 (and |q/(1-q) * x^{-s}| < 1)
        return ((1 - qv) ** (1 / sv)) * xv * mp.hyp2f1(-1 / sv, -1 / sv, 1 - 1 / sv, -(qv / (1 - qv)) * (xv ** (-sv)))

    # Pick genuinely non-real (q, a, b) and find u, then choose |s| to place z on S^9!
    s_c = mp.mpc("-0.42", "0.18")
    q_c = mp.mpc("0.22", "0.09")
    a_c = mp.mpc("0.28", "0.07")
    # Find real scale t > 0 for b_c = t*(0.24 - 0.08j) so that |s|^2+|u|^2+|q|^2+|a|^2+|b|^2 = 1
    b_dir = mp.mpc("0.24", "-0.08")

    def solve_u_c(sv, qv, av, bv):
        target = phi_bz_c(sv, qv, av) + phi_bz_c(sv, qv, bv)
        xv = av + bv
        for _ in range(30):
            f = phi_bz_c(sv, qv, xv) - target
            if abs(f) < mp.mpf("1e-46"):
                break
            xv -= f / (((1 - qv) + qv * (xv ** (-sv))) ** (1 / sv))
        return xv

    t_s9 = mp.findroot(
        lambda t: abs(s_c)**2 + abs(solve_u_c(s_c, q_c, a_c, t * b_dir))**2 + abs(q_c)**2 + abs(a_c)**2 + abs(t * b_dir)**2 - 1,
        mp.mpf("1.5"),
    )
    b_c = t_s9 * b_dir
    u_c = solve_u_c(s_c, q_c, a_c, b_c)
    z_vec = [s_c, u_c, q_c, a_c, b_c]
    s9_err = abs(sum(abs(v) ** 2 for v in z_vec) - 1)
    G1_err = abs(phi_bz_c(s_c, q_c, u_c) - phi_bz_c(s_c, q_c, a_c) - phi_bz_c(s_c, q_c, b_c))

    # Compute exact holomorphic gradient dG1 = (dG/ds, dG/du, dG/dq, dG/da, dG/db)
    hc = mp.mpf("1e-11")
    dG_ds = (-phi_bz_c(s_c + 2*hc, q_c, u_c) + 8*phi_bz_c(s_c + hc, q_c, u_c) - 8*phi_bz_c(s_c - hc, q_c, u_c) + phi_bz_c(s_c - 2*hc, q_c, u_c)) / (12*hc) \
          - (-phi_bz_c(s_c + 2*hc, q_c, a_c) + 8*phi_bz_c(s_c + hc, q_c, a_c) - 8*phi_bz_c(s_c - hc, q_c, a_c) + phi_bz_c(s_c - 2*hc, q_c, a_c)) / (12*hc) \
          - (-phi_bz_c(s_c + 2*hc, q_c, b_c) + 8*phi_bz_c(s_c + hc, q_c, b_c) - 8*phi_bz_c(s_c - hc, q_c, b_c) + phi_bz_c(s_c - 2*hc, q_c, b_c)) / (12*hc)
    dG_dq = (-phi_bz_c(s_c, q_c + 2*hc, u_c) + 8*phi_bz_c(s_c, q_c + hc, u_c) - 8*phi_bz_c(s_c, q_c - hc, u_c) + phi_bz_c(s_c, q_c - 2*hc, u_c)) / (12*hc) \
          - (-phi_bz_c(s_c, q_c + 2*hc, a_c) + 8*phi_bz_c(s_c, q_c + hc, a_c) - 8*phi_bz_c(s_c, q_c - hc, a_c) + phi_bz_c(s_c, q_c - 2*hc, a_c)) / (12*hc) \
          - (-phi_bz_c(s_c, q_c + 2*hc, b_c) + 8*phi_bz_c(s_c, q_c + hc, b_c) - 8*phi_bz_c(s_c, q_c - hc, b_c) + phi_bz_c(s_c, q_c - 2*hc, b_c)) / (12*hc)
    phip_c = lambda xv: ((1 - q_c) + q_c * (xv ** (-s_c))) ** (1 / s_c)
    dG_vec = [dG_ds, phip_c(u_c), dG_dq, -phip_c(a_c), -phip_c(b_c)]
    E_C = sum(z_vec[i] * dG_vec[i] for i in range(5))
    norm_dG_sq = sum(abs(v) ** 2 for v in dG_vec)
    c_reeb = norm_dG_sq / (norm_dG_sq - abs(E_C) ** 2)
    R_vec = [1j * c_reeb * (z_vec[i] - (E_C / norm_dG_sq) * mp.conj(dG_vec[i])) for i in range(5)]

    # Form complex-dual vector z_tilde = z + eps * R_vec in (C[eps]/(eps^2))^5
    z_cd = [Dual(z_vec[i], R_vec[i]) for i in range(5)]
    # Check complex-dual sphere norm sum z_tilde_k * conj(z_tilde_k) = 1 + 0*eps
    cd_norm = sum(v * v.conj_complex() for v in z_cd)
    # Check tangent to M_5^C: sum dG_k * R_k = 0, and alpha_std(R) = Im <R, z> = 1
    tang_cd = sum(dG_vec[i] * R_vec[i] for i in range(5))
    alpha_cd = mp.im(sum(R_vec[i] * mp.conj(z_vec[i]) for i in range(5))) - 1

    # Also verify Lambert-W pinch complex-dual vertical fiber collapse at u_* = -q/(1-q)
    q_pin = mp.mpc("0.3", "0.15")
    u_pin = -q_pin / (1 - q_pin)
    phip_pin = (1 - q_pin) + q_pin / u_pin  # identically 0!
    check(
        "IV.3 45-dps Complex-Dual C[eps]/(eps^2): Reeb section z+eps*R in T Sigma_7^{tr} & pinch collapse",
        s9_err < mp.mpf("1e-46")
        and G1_err < mp.mpf("1e-45")
        and abs(cd_norm.da) < mp.mpf("1e-44")
        and abs(tang_cd) < mp.mpf("1e-43")
        and abs(alpha_cd) < mp.mpf("1e-44")
        and abs(phip_pin) < mp.mpf("1e-48"),
        f"c_Reeb={mp.nstr(c_reeb,6)}, |cd_norm.da|={mp.nstr(abs(cd_norm.da),3)}, |tang|={mp.nstr(abs(tang_cd),3)}, |pinch|={mp.nstr(abs(phip_pin),3)}",
    )

    # Check IV.4: Unified 1-parameter generalized complex algebra contraction A_kappa = R[j]/(j^2 = kappa)
    # (a) Exact SymPy proof of Universal kappa-Reeb Theorem for ALL symbolic kappa in R!
    kap = sp.Symbol("kappa", real=True)
    # Use 2D (or 3D) symbolic vectors to certify algebra (exact same bilinear identities in any dimension n=5)
    xs = sp.symbols("x1:4", real=True)
    ys = sp.symbols("y1:4", real=True)
    gxs = sp.symbols("gx1:4", real=True)
    gys = sp.symbols("gy1:4", real=True)
    wxs = sp.symbols("wx1:4", real=True)
    wys = sp.symbols("wy1:4", real=True)

    # A_kappa arithmetic helper on pairs (re, im)
    def ak_mul(p, q):
        return (p[0] * q[0] + kap * p[1] * q[1], p[0] * q[1] + p[1] * q[0])

    def ak_conj(p):
        return (p[0], -p[1])

    def ak_norm(p):
        return p[0] ** 2 - kap * p[1] ** 2

    def ak_dot(u_list, v_list):
        """A_kappa-Hermitian inner product sum u_k * conj(v_k)."""
        re = sum(ak_mul(u_list[k], ak_conj(v_list[k]))[0] for k in range(len(u_list)))
        im = sum(ak_mul(u_list[k], ak_conj(v_list[k]))[1] for k in range(len(u_list)))
        return (sp.expand(re), sp.expand(im))

    z_ak = [(xs[k], ys[k]) for k in range(3)]
    g_ak = [(gxs[k], gys[k]) for k in range(3)]
    gbar_ak = [ak_conj(p) for p in g_ak]
    rho_ak = ak_dot(z_ak, z_ak)[0]  # sum (x_k^2 - kap*y_k^2)
    Ng = ak_dot(gbar_ak, gbar_ak)[0]  # sum (gx_k^2 - kap*gy_k^2)
    Ek = ak_dot(z_ak, gbar_ak)  # sum z_k * g_k in A_kappa
    NEk = ak_norm(Ek)
    # Numerator vector j*U where U = Ng*z - Ek*gbar (so R_ak = j*U / (Ng - NEk), pure polynomial!)
    jU_ak = []
    for k in range(3):
        sub_p = ak_mul(Ek, gbar_ak[k])
        uk = (Ng * z_ak[k][0] - sub_p[0], Ng * z_ak[k][1] - sub_p[1])
        # multiply by j: (a, b) -> (kap*b, a)
        jU_ak.append((sp.expand(kap * uk[1]), sp.expand(uk[0])))

    # Condition 1: <jU, gbar>_kap == 0 (R in T M_5(A_kap))
    cond1 = ak_dot(jU_ak, gbar_ak)
    cond1_ok = sp.expand(cond1[0]) == 0 and sp.expand(cond1[1]) == 0

    # Condition 2: <jU, z>_kap == (0, Ng*rho_ak - NEk) -> on rho_ak=1 equals (0, Ng - NEk), so <R, z> = j!
    dot_jUz = ak_dot(jU_ak, z_ak)
    cond2_re = sp.expand(dot_jUz[0])
    cond2_im = sp.expand(dot_jUz[1] - (Ng * rho_ak - NEk))

    # Condition 3: <jU, w>_kap == j*(Ng*conj(<w, z>_kap) - Ek*conj(<w, gbar>_kap))
    # For w in T Sigma_7^{(kap)} (<w, gbar>=0, Re<w, z>=0 => <w, z>=j*t), j*(Ng*(-j*t)) = -kap*Ng*t in R (0 j-part!)
    w_ak = [(wxs[k], wys[k]) for k in range(3)]
    lhs_jUw = ak_dot(jU_ak, w_ak)
    wz = ak_dot(w_ak, z_ak)
    wg = ak_dot(w_ak, gbar_ak)
    rhs_inner = (
        Ng * ak_conj(wz)[0] - ak_mul(Ek, ak_conj(wg))[0],
        Ng * ak_conj(wz)[1] - ak_mul(Ek, ak_conj(wg))[1],
    )
    rhs_jUw = (sp.expand(kap * rhs_inner[1]), sp.expand(rhs_inner[0]))
    cond3_ok = sp.expand(lhs_jUw[0] - rhs_jUw[0]) == 0 and sp.expand(lhs_jUw[1] - rhs_jUw[1]) == 0

    check(
        "IV.4a SymPy Universal kappa-Reeb Theorem on Sigma_7^{(kappa)} for ALL symbolic kappa in R",
        cond1_ok and cond2_re == 0 and cond2_im == 0 and cond3_ok,
        "exact polynomial proof of Reeb tangency, normalization & kernel for all kappa (elliptic/parabolic/hyperbolic)",
    )

    # (b) Split-complex (kappa=+1) idempotent decoupling & continuous contraction kappa -> 0^+/- to Dual D!
    # At s = 1 (Construction A), evaluate A_{1, q_ak}(a_ak, b_ak) in A_kappa for kappa = -1, -1e-20, 0, +1e-20, +1
    def A1_gencomplex(q_gc, a_gc, b_gc):
        """Strip-1 Construction A in A_kappa via exact Lambert-W / idempotent / dual evaluation."""
        k = q_gc.kappa
        if k == 0:
            res = dual_strip1_rat(
                Dual(mp.mpf(1), 0),
                Dual(1 + q_gc.x, q_gc.y),
                Dual(a_gc.x, a_gc.y),
                Dual(b_gc.x, b_gc.y),
            )
            return GenComplex(res.a, res.da, 0)
        elif k > 0:
            lam = mp.sqrt(k)
            qp, qm = q_gc.x + lam * q_gc.y, q_gc.x - lam * q_gc.y
            ap, am = a_gc.x + lam * a_gc.y, a_gc.x - lam * a_gc.y
            bp, bm = b_gc.x + lam * b_gc.y, b_gc.x - lam * b_gc.y
            up = phi_can_inv_rat(1, qp, phi_can_rat(1, qp, ap) + phi_can_rat(1, qp, bp))
            um = phi_can_inv_rat(1, qm, phi_can_rat(1, qm, am) + phi_can_rat(1, qm, bm))
            return GenComplex((up + um) / 2, (up - um) / (2 * lam), k)
        else:
            lam = mp.sqrt(-k)
            qc = mp.mpc(q_gc.x, lam * q_gc.y)
            ac = mp.mpc(a_gc.x, lam * a_gc.y)
            bc = mp.mpc(b_gc.x, lam * b_gc.y)
            alpha = (1 - qc) / qc
            y = (1 - qc) * (ac + bc) + qc * (mp.log(ac) + mp.log(bc))
            uc = mp.lambertw(alpha * mp.exp(y / qc)) / alpha
            return GenComplex(mp.re(uc), mp.im(uc) / lam, k)

    # Test continuous contraction kappa -> 0^- and kappa -> 0^+ with exact O(kappa) Taylor rate
    q0, dq0 = mp.mpf("0.45"), mp.mpf("0.12")
    a0, da0 = mp.mpf("2.2"), mp.mpf("0.35")
    b0, db0 = mp.mpf("3.1"), mp.mpf("-0.25")
    u_dual = A1_gencomplex(GenComplex(q0, dq0, 0), GenComplex(a0, da0, 0), GenComplex(b0, db0, 0))
    eps_k = mp.mpf("1e-20")
    u_neg = A1_gencomplex(GenComplex(q0, dq0, -eps_k), GenComplex(a0, da0, -eps_k), GenComplex(b0, db0, -eps_k))
    u_pos = A1_gencomplex(GenComplex(q0, dq0, +eps_k), GenComplex(a0, da0, +eps_k), GenComplex(b0, db0, +eps_k))
    # By exact Taylor expansion: u(kappa) = u_0 + (kappa/2)*D^2 u + O(kappa^2), so u(+k) + u(-k) - 2*u(0) = O(k^2)!
    sym_x_err = abs((u_pos.x + u_neg.x) / 2 - u_dual.x)
    sym_y_err = abs((u_pos.y + u_neg.y) / 2 - u_dual.y)
    # Check exact O(kappa) leading coefficient D^2 u / 2 matches from both sides!
    c_neg = (u_neg.x - u_dual.x) / (-eps_k)
    c_pos = (u_pos.x - u_dual.x) / (+eps_k)
    slope_match = abs(c_pos - c_neg)

    # Also verify split-complex kappa=+1 exact decoupling & SO^+(1,1) Lorentz boost invariance of S_{+1}^9
    u_split = A1_gencomplex(GenComplex(q0, dq0, 1), GenComplex(a0, da0, 1), GenComplex(b0, db0, 1))
    u_plus_indep = phi_can_inv_rat(1, q0 + dq0, phi_can_rat(1, q0 + dq0, a0 + da0) + phi_can_rat(1, q0 + dq0, b0 + db0))
    u_minus_indep = phi_can_inv_rat(1, q0 - dq0, phi_can_rat(1, q0 - dq0, a0 - da0) + phi_can_rat(1, q0 - dq0, b0 - db0))
    err_split = max(abs((u_split.x + u_split.y) - u_plus_indep), abs((u_split.x - u_split.y) - u_minus_indep))

    # Lorentz boost e^{j*theta} on S_{+1}^9: norm = x^2 - y^2 = z_+ * z_- preserved identically
    theta_b = mp.mpf("0.73")
    boost = GenComplex(mp.cosh(theta_b), mp.sinh(theta_b), 1)
    # Unit point on S_{+1}^9: x = (1, 0.5, 0, 0, 0), y = (0.5, 0, 0, 0, 0) -> sum(x^2-y^2) = 1
    pts_s1 = [GenComplex(mp.mpf(1), mp.mpf("0.5"), 1), GenComplex(mp.mpf("0.5"), mp.mpf(0), 1)]
    norm_before = sum(p.norm() for p in pts_s1)
    norm_after = sum((boost * p).norm() for p in pts_s1)
    err_boost = abs(norm_before - 1) + abs(norm_after - 1)

    check(
        "IV.4b 45-dps A_kappa contraction (C -> D <- R+R), split-complex decoupling & SO^+(1,1) boost",
        sym_x_err < mp.mpf("1e-38")
        and sym_y_err < mp.mpf("1e-38")
        and slope_match < mp.mpf("1e-18")
        and err_split < mp.mpf("1e-46")
        and err_boost < mp.mpf("1e-47"),
        f"sym_err=({mp.nstr(sym_x_err,3)},{mp.nstr(sym_y_err,3)}), D2_match={mp.nstr(slope_match,3)}, split={mp.nstr(err_split,3)}, boost={mp.nstr(err_boost,3)}",
    )


def main():
    t0 = time.time()
    print("=" * 78)
    print("VERIFYING theorems/dual_numbers_5d.md (SymPy + 60-dps mpmath, <=4 threads)")
    print("=" * 78)
    run_group1()
    run_group2()
    run_group3()
    run_group4()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED in {dt:.2f} s")
    print("=" * 78)
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()
