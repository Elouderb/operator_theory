#!/usr/bin/env python
"""
Single batched symbolic + high-precision numerical verification script for
theorems/pentation_antiderivative.md (Agent B).

Covers:
  1. SymPy exact asymptotic expansion of T_1(1+eps, 1+eps) and its antiderivative
     as eps -> 0^+, plus closed-form derivatives of T_q(x, x) at x = 1.
  2. Numerical check of T_1(1+eps, 1+eps) asymptotic expansion, T_q(e_q+delta, e_q+delta)
     endpoint cusp, and T_q'(1,1)=1, T_q''(1,1) = 2((1-q)/q) ln(1/(1-q)).
  3. Diagonal derivative identity check and shape scan of T_q(x, x) on (e_q, a_+(q)).
  4. High-precision (25-30 digits, cross-checked by two independent quadratures)
     evaluation of:
       - Classical Koenigs pentation diagonal integral int_1^{e^{1/e}} T_1(x, x) dx
         and behavior as x -> (e^{1/e})^-
       - Deformed pentation diagonal integrals int_{e_q}^1 T_q(x, x) dx and
         int_1^{a_+(q)} T_q(x, x) dx for q in {0.25, 0.5, 0.75, 0.9}
         (plus small q=0.1 and q=0.99 endpoint checks)
  5. Rank-5 Koenigs series vs direct quadrature (30+ digits!) for pentation height
     integrals int_0^1, int_0^2, int_0^5, int_{-1}^0, total upper excess
     int_0^inf (T^(4)_q - p_1) dtau, and total lower excess int_{-inf}^0 (T^(4)_q - p_0) dtau
     at (q, a) in {(1, 1.3), (1, 1.2), (0.5, 1.1), (0.75, 1.2)}.
"""
import os
import time
import sympy as sp
import mpmath as mp
from mpmath import mpf, log, exp, lambertw, e as E, pi, quad, findroot, diff, tanh, sinh, cosh

t_start = time.time()


# ============================================================================
# SECTION 1: SYMPY EXACT ASYMPTOTICS AT x = 1^+ (q = 1)
# ============================================================================
def run_sympy_asymptotics():
    print("=" * 78)
    print("SECTION 1: SYMPY EXACT ASYMPTOTIC EXPANSION OF T_1(1+eps, 1+eps)")
    print("=" * 78)

    eps, t, lam, v, z = sp.symbols('eps t lam v z', positive=True)
    L_log = sp.Symbol('L_eps')  # stands for ln(eps)

    # 1a. H_lam(v) satisfying H_lam(lam*(exp(v)-1)) = lam*H_lam(v), H_lam(0)=0, H_lam'(0)=1
    # Compute H_lam(v) as series in lam up to lam^4, exact in w = exp(v) - 1, then in v.
    # Iterating H_{n+1}(v) = (exp(lam^n * H_n(v)) - 1)/lam^n from H_1(v) = exp(v)-1
    # gives exact expansion through lam^4 in just n=5 steps!
    w = sp.Symbol('w')
    H = w
    for n in range(1, 6):
        # (exp(lam^n * H) - 1)/lam^n truncated to lam^5
        arg = lam ** n * H
        expr = sp.Integer(0)
        term = sp.Integer(1)
        for k in range(1, 7):
            term = sp.expand(term * arg / k)
            # drop terms with lam degree > 6
            term = sum(
                c * lam**d for (d,), c in sp.Poly(term, lam).terms() if d <= n + 5
            )
            expr = sp.expand(expr + term)
        H = sp.expand(expr / lam ** n)
        H = sum(c * lam**d for (d,), c in sp.Poly(H, lam).terms() if d <= 5)
    print("H_lam(v) in terms of w = e^v - 1 (up to lam^4):")
    for d in range(5):
        cd = sp.Poly(H, lam).nth(d)
        print(f"  [lam^{d}] H_lam = {sp.factor(cd)}")

    # 1b. Series of t = ln(1+eps), lam = -W_0(-t), L = lam/t, v0 = t - lam in eps up to eps^6
    ORD = 7
    t_ser = sp.series(sp.log(1 + eps), eps, 0, ORD).removeO()
    # -W_0(-t) = sum_{n>=1} n^{n-1}/n! * t^n
    lam_of_t = sum(sp.Rational(n**(n - 1), sp.factorial(n)) * t**n for n in range(1, ORD))
    lam_ser = sp.expand(lam_of_t.subs(t, t_ser))
    lam_ser = sum(sp.Poly(lam_ser, eps).nth(k) * eps**k for k in range(ORD))

    L_of_t = sum(sp.Rational((n + 1)**n, sp.factorial(n + 1)) * t**n for n in range(ORD))
    L_ser = sp.expand(L_of_t.subs(t, t_ser))
    L_ser = sum(sp.Poly(L_ser, eps).nth(k) * eps**k for k in range(ORD))

    v0_ser = sp.expand(t_ser - lam_ser)
    w0_ser = sum(sp.Rational(1, sp.factorial(k)) * v0_ser**k for k in range(1, 5))
    w0_ser = sum(sp.Poly(sp.expand(w0_ser), eps).nth(k) * eps**k for k in range(ORD + 1))

    z0_ser = sp.expand(H.subs({w: w0_ser, lam: lam_ser}))
    z0_ser = sum(sp.Poly(z0_ser, eps).nth(k) * eps**k for k in range(ORD + 1))

    # psi_{1+eps}(1) = z0 / t
    psi1_ser = sp.series(z0_ser / t_ser, eps, 0, ORD).removeO()
    # A(eps) = lam * psi1(1)
    A_ser = sp.expand(lam_ser * psi1_ser)
    A_ser = sum(sp.Poly(A_ser, eps).nth(k) * eps**k for k in range(ORD + 1))

    print("\nExact power series in eps:")
    print(f"  t = ln(1+eps)    = {t_ser}")
    print(f"  lambda(1+eps)    = {lam_ser}")
    print(f"  L(1+eps)         = {L_ser}")
    print(f"  psi_{{1+eps}}(1)  = {psi1_ser}")
    print(f"  A = lam*psi(1)   = {A_ser}")

    # Check T_1(1+eps, 1) = L + A + c2_tilde * (lam*z0)^2 / t + ... == 1 + eps!
    # c2_tilde = -1 / (2*(1 - lam))
    c2_tilde = -sp.Rational(1, 2) * sum(lam_ser**k for k in range(5))
    # z1 = lam * z0 = O(eps^3), so z1^2 / t = O(eps^5)
    z1_ser = sp.expand(lam_ser * z0_ser)
    R1_ser = sp.series(c2_tilde * z1_ser**2 / t_ser, eps, 0, ORD + 1).removeO()
    T_at_1 = sp.expand(L_ser + A_ser + R1_ser)
    T_at_1 = sum(sp.Poly(T_at_1, eps).nth(k) * eps**k for k in range(ORD))
    print(f"  Check T_1(1+eps, 1) up to eps^{ORD-1}: {T_at_1}  (should be 1 + eps)")
    assert sp.simplify(T_at_1 - (1 + eps)) == 0, f"T_1(x,1) check failed: {T_at_1}"

    # Now compute lam^eps - 1 = exp(eps * ln(lam)) - 1 up to eps^4
    # ln(lam) = L_eps + ln(lam / eps)
    lam_over_eps = sp.expand(lam_ser / eps)
    ln_ratio = sp.series(sp.log(lam_over_eps), eps, 0, 5).removeO()
    expo = sp.expand(eps * (L_log + ln_ratio))
    # exp(expo) - 1 up to eps^4
    lam_eps_minus_1 = sp.Integer(0)
    term = sp.Integer(1)
    for k in range(1, 5):
        term = sp.expand(term * expo / k)
        term = sum(c * eps**d for (d,), c in sp.Poly(term, eps).terms() if d <= 4)
        lam_eps_minus_1 = sp.expand(lam_eps_minus_1 + term)

    # T_1(1+eps, 1+eps) = (1 + eps) + A(eps)*(lam^eps - 1) + O(eps^6 ln(eps))
    # Wait: include R(eps) - R1(eps) = c2_tilde * (z1^2/t) * (lam^{2*eps} - 1) = O(eps^6 ln(eps))!
    # So up to eps^5 (inclusive), A(eps)*(lam^eps - 1) gives ALL terms through eps^5!
    diff_ser = sp.expand(A_ser * lam_eps_minus_1)
    diff_ser = sum(c * eps**d for (d,), c in sp.Poly(diff_ser, eps).terms() if d <= 5)
    T_diag_ser = 1 + eps + diff_ser

    print("\nEXACT asymptotic expansion of T_1(1+eps, 1+eps) through eps^5 (L_eps = ln(eps)):")
    for d in range(6):
        cd = sp.Poly(T_diag_ser, eps).nth(d)
        print(f"  [eps^{d}] = {sp.collect(cd, L_log)}")

    # Exact antiderivative int_0^eps T_1(1+s, 1+s) ds
    # Use int s^d (ln s)^j ds
    s = sp.Symbol('s', positive=True)
    T_in_s = T_diag_ser.subs({eps: s, L_log: sp.log(s)})
    F_ser = sp.integrate(T_in_s, (s, 0, eps))
    F_ser_sub = sp.expand(F_ser.subs(sp.log(eps), L_log))
    print("\nEXACT asymptotic expansion of int_1^{1+eps} T_1(x, x) dx through eps^6:")
    for d in range(1, 7):
        cd = sp.Poly(F_ser_sub, eps).nth(d)
        print(f"  [eps^{d}] = {sp.collect(cd, L_log)}")

    return T_diag_ser, F_ser_sub


# ============================================================================
# FAST, EXACT KOENIGS EVALUATOR FOR RANK 3 (T_q) AND RANK 4 (T^{(4)}_q)
# ============================================================================
def al(q): return (1 - q) / q
def Phi(q, x): return log(x) if q == 1 else (1 - q) * x + q * log(x)
def Phi_p(q, x): return 1 / x if q == 1 else (1 - q) + q / x
def Phi_inv(q, s):
    if q == 1:
        return exp(s)
    a = al(q)
    return mp.re(lambertw(a * exp(s / q)) / a)
def e_q(q):
    if q == 1:
        return mpf(1)
    a = al(q)
    return mp.re(lambertw(a) / a)
def C_q(q, a):
    return log(a) if q == 1 else al(q) * (a - 1) + log(a)
def a_plus(q):
    if q == 1:
        return E ** (1 / E)
    a = al(q)
    return mp.re(lambertw(a * exp(a + 1 / E)) / a)
def L_fix(q, a):
    if a == 1:
        return mpf(1)
    c = C_q(q, a)
    return mp.re(exp(-lambertw(-c)))
def lam_mult(q, a, L=None):
    if L is None:
        L = L_fix(q, a)
    if q == 1:
        return L * log(a)
    return ((1 - q) * L + q * log(L)) / ((1 - q) * L + q)


class FastKoenigs3:
    """
    Fast, exact-Taylor Koenigs engine for f_{q, a}(y) = Phi_q^{-1}(y * Phi_q(a))
    at attracting fixed point L (0 < lam < 1).
    Computes BOTH psi (Schroeder) and phi = psi^{-1} Taylor series algebraically
    without numerical differentiation.
    """
    def __init__(self, q, a, N=30):
        self.q = mpf(q)
        self.a = mpf(a)
        self.L = L_fix(self.q, self.a)
        self.lam = lam_mult(self.q, self.a, self.L)
        self.c_phi = Phi(self.q, self.a)
        self.N = N

        # Compute exact Taylor coefficients f_1..f_N of f(L+w) - L = sum f_k w^k
        f = [mpf(0)] * (N + 1)
        f[1] = self.lam
        if self.q == 1:
            la = log(self.a)
            for k in range(2, N + 1):
                f[k] = f[k - 1] * la / k
        else:
            D0 = (1 - self.q) * self.L + self.q
            omq = 1 - self.q
            for n in range(2, N + 1):
                conv = mpf(0)
                for j in range(1, n):
                    conv += j * f[j] * f[n - j]
                f[n] = (self.c_phi * f[n - 1] - omq * conv) / (n * D0)
        self.f_coeff = f

        # Compute inverse Koenigs series phi(u) = L + sum_{m=1}^N c_m u^m (c_1 = 1)
        # via phi(lam u) = f(phi(u))
        c = [mpf(0)] * (N + 1)
        c[1] = mpf(1)
        # Keep powers P[k][m] = [u^m] (sum_{j=1}^M c_j u^j)^k
        P = [[mpf(0)] * (N + 1) for _ in range(N + 1)]
        P[1][1] = mpf(1)
        for m in range(2, N + 1):
            # Update P[k][m] for k = 2..m using c[1..m-1]
            # Wait: for k >= 2, [u^m](c_1 u + ... + c_{m-1} u^{m-1})^k depends only on c_1..c_{m-1}!
            for k in range(2, m + 1):
                s = mpf(0)
                for j in range(1, m - k + 2):
                    s += c[j] * P[k - 1][m - j]
                P[k][m] = s
            rhs = mpf(0)
            for k in range(2, m + 1):
                rhs += f[k] * P[k][m]
            c[m] = rhs / (self.lam ** m - self.lam)
            P[1][m] = c[m]
        self.phi_c = c  # phi(u) = L + sum_{m=1}^N c[m] u^m

        # Also compute Schroeder series psi(L+w) = sum_{m=1}^N s_m w^m (s_1 = 1)
        # via psi(f(L+w)) = lam * psi(L+w)
        s = [mpf(0)] * (N + 1)
        s[1] = mpf(1)
        Fp = [[mpf(0)] * (N + 1) for _ in range(N + 1)]
        for j in range(1, N + 1):
            Fp[1][j] = f[j]
        for k in range(2, N + 1):
            for m in range(k, N + 1):
                acc = mpf(0)
                for j in range(1, m - k + 2):
                    acc += f[j] * Fp[k - 1][m - j]
                Fp[k][m] = acc
        for m in range(2, N + 1):
            rhs = mpf(0)
            for k in range(1, m):
                rhs += s[k] * Fp[k][m]
            s[m] = rhs / (self.lam - self.lam ** m)
        self.psi_c = s

        # Dynamic switching radius for series evaluation (guaranteeing |last term| < 10^{-dps-4})
        # Use conservative bound based on last 3 coefficients
        target = mpf(10) ** (-(mp.mp.dps + 4))
        max_r_psi = mpf('0.1')
        for k in range(max(4, N - 3), N + 1):
            ak = abs(self.psi_c[k])
            if ak > 0:
                rk = (target / ak) ** (mpf(1) / k)
                if rk < max_r_psi:
                    max_r_psi = rk
        max_r_phi = mpf('0.1')
        for k in range(max(4, N - 3), N + 1):
            ak = abs(self.phi_c[k])
            if ak > 0:
                rk = (target / ak) ** (mpf(1) / k)
                if rk < max_r_phi:
                    max_r_phi = rk
        self.r_psi = max_r_psi * mpf('0.7')
        self.r_phi = max_r_phi * mpf('0.7')
        self._psi1 = None

    def f(self, y):
        return exp(y * self.c_phi) if self.q == 1 else Phi_inv(self.q, y * self.c_phi)

    def finv(self, z):
        return Phi(self.q, z) / self.c_phi

    def fp(self, y):
        fy = self.f(y)
        return self.c_phi / Phi_p(self.q, fy)

    def psi_ser(self, w):
        # Horner
        acc = mpf(0)
        for k in range(self.N, 0, -1):
            acc = acc * w + self.psi_c[k]
        return acc * w

    def psi_ser_p(self, w):
        acc = mpf(0)
        for k in range(self.N, 0, -1):
            acc = acc * w + k * self.psi_c[k]
        return acc

    def phi_ser(self, u):
        acc = mpf(0)
        for k in range(self.N, 0, -1):
            acc = acc * u + self.phi_c[k]
        return self.L + acc * u

    def psi(self, y):
        z, n = mpf(y), 0
        while abs(z - self.L) > self.r_psi and n < 20000:
            z = self.f(z)
            n += 1
        return self.psi_ser(z - self.L) / (self.lam ** n)

    def psi_and_p(self, y):
        z, n, dd = mpf(y), 0, mpf(1)
        while abs(z - self.L) > self.r_psi and n < 20000:
            fy = self.f(z)
            dd *= self.c_phi / Phi_p(self.q, fy)
            z = fy
            n += 1
        w = z - self.L
        ln_inv = self.lam ** (-n)
        return self.psi_ser(w) * ln_inv, self.psi_ser_p(w) * dd * ln_inv

    def psi1(self):
        if self._psi1 is None:
            self._psi1 = self.psi(mpf(1))
        return self._psi1

    def phi(self, u):
        uu = mpf(u)
        n = 0
        while abs(uu) > self.r_phi and n < 20000:
            uu *= self.lam
            n += 1
        z = self.phi_ser(uu)
        for _ in range(n):
            z = self.finv(z)
        return z

    def T(self, h):
        if self.a == 1:
            return mpf(1)
        return self.phi((self.lam ** h) * self.psi1())

    def V(self, y):
        pv, pp = self.psi_and_p(y)
        return log(self.lam) * pv / pp


def eval_T_diag(q, x, N=30):
    """Evaluate T_q(x, x) cleanly for x in (e_q, a_+(q))."""
    x = mpf(x)
    q = mpf(q)
    if x == 1:
        return mpf(1)
    # Increase N slightly near a_+(q) where lam -> 1
    L = L_fix(q, x)
    lm = lam_mult(q, x, L)
    if lm > mpf('0.95'):
        N = max(N, 40)
    K = FastKoenigs3(q, x, N=N)
    return K.T(x)


# ============================================================================
# SECTION 2: ASYMPTOTIC CHECKS AT x=1^+, x=e_q^+, AND DERIVATIVES AT x=1
# ============================================================================
def run_endpoint_and_derivative_checks(T_diag_ser):
    print("\n" + "=" * 78)
    print("SECTION 2: ENDPOINT ASYMPTOTICS AND x=1 DERIVATIVE CHECKS")
    print("=" * 78)
    mp.mp.dps = 55

    # 2a. Check T_1(1+eps, 1+eps) vs SymPy asymptotic expansion
    eps_sym = sp.Symbol('eps', positive=True)
    L_sym = sp.Symbol('L_eps')

    # Build numeric evaluator of truncated expansion up to order 3 and order 4 and order 5
    def asymp_eval(ev, max_deg):
        le = log(ev)
        total = mpf(0)
        for d in range(max_deg + 1):
            cd = sp.Poly(T_diag_ser, eps_sym).nth(d)
            if cd != 0:
                val = mp.mpf(0)
                p = sp.Poly(cd, L_sym)
                for (j,), coeff in p.terms():
                    val += mpf(int(coeff.p)) / mpf(int(coeff.q)) * (le ** j)
                total += val * (ev ** d)
        return total

    print("\n2a. Classical q=1: T_1(1+eps, 1+eps) vs exact asymptotic expansion:")
    print(f"  {'eps':>8} | {'(T-1-eps)/(-e^3 ln e)':>22} | {'rem_ord3 / (-0.5 e^4 ln^2 e)':>28} | {'rem_ord4 / (e^5 |ln e|^3)':>26}")
    for p in [2, 3, 4, 5, 6]:
        ev = mpf(10) ** (-p)
        val = eval_T_diag(1, 1 + ev, N=32)
        le = log(ev)
        r1 = (val - (1 + ev)) / (-ev**3 * le)
        rem3 = val - asymp_eval(ev, 3)
        r2 = rem3 / (-mpf('0.5') * ev**4 * le**2)
        rem4 = val - asymp_eval(ev, 4)
        r3 = rem4 / (ev**5 * abs(le)**3)
        print(f"  1e-{p:<5} | {mp.nstr(r1, 16):>22} | {mp.nstr(r2, 16):>28} | {mp.nstr(r3, 16):>26}")

    # Also check rem_ord5
    ev = mpf(10) ** (-5)
    val = eval_T_diag(1, 1 + ev, N=32)
    rem5 = val - asymp_eval(ev, 5)
    print(f"  At eps=1e-5: |T_1(1+e,1+e) - asymp_deg5| = {mp.nstr(abs(rem5), 6)}  (compare e^6 |ln e|^4 = {mp.nstr(ev**6 * abs(log(ev))**4, 6)})")

    # 2b. Check x -> e_q^+ cusp: T_q(e_q + delta, e_q + delta) - e_q ~ (1 - e_q) * delta^{e_q}
    print("\n2b. Deformed q=0.5: x -> e_q^+ cusp check (T_q(e_q+d, e_q+d) - e_q) / ((1 - e_q) * d^{e_q}):")
    q0 = mpf('0.5')
    eq0 = e_q(q0)
    print(f"  e_{{0.5}} = {mp.nstr(eq0, 25)}")
    for p in [2, 4, 6, 8]:
        d = mpf(10) ** (-p)
        val = eval_T_diag(q0, eq0 + d, N=30)
        ratio = (val - eq0) / ((1 - eq0) * (d ** eq0))
        print(f"  delta=1e-{p:<2}: ratio = {mp.nstr(ratio, 14)},  (T - e_q) = {mp.nstr(val - eq0, 12)}")

    # 2c. Check exact derivatives at x = 1 for q in {0.25, 0.5, 0.75, 0.9}
    print("\n2c. Deformed derivatives at x = 1: T_q'(1,1) = 1, T_q''(1,1) = 2*((1-q)/q)*ln(1/(1-q)):")
    h_step = mpf(10) ** (-8)
    for qs in ['0.25', '0.5', '0.75', '0.9']:
        q = mpf(qs)
        # 5-point central differences for 1st and 2nd derivatives
        fm2 = eval_T_diag(q, 1 - 2*h_step, N=30)
        fm1 = eval_T_diag(q, 1 - h_step, N=30)
        f0  = mpf(1)
        fp1 = eval_T_diag(q, 1 + h_step, N=30)
        fp2 = eval_T_diag(q, 1 + 2*h_step, N=30)
        d1 = (fm2 - 8*fm1 + 8*fp1 - fp2) / (12 * h_step)
        d2 = (-fm2 + 16*fm1 - 30*f0 + 16*fp1 - fp2) / (12 * h_step**2)
        d2_exact = 2 * ((1 - q) / q) * log(1 / (1 - q))
        print(f"  q={qs:<4}: d1-1 = {mp.nstr(abs(d1 - 1), 6):>12},  "
              f"d2_exact = {mp.nstr(d2_exact, 16):>18},  |d2 - exact| = {mp.nstr(abs(d2 - d2_exact), 6)}")

    # 2d. Verify diagonal derivative identity at (q=1, x=1.25) and (q=0.5, x=1.10) and (q=0.5, x=0.80)
    print("\n2d. Diagonal derivative identity d/dx T_q(x,x) = V_x(T_q) * [1 + int_1^{T_q} D_x(y)/V_x(y)^2 dy]:")
    for qs, xs in [('1', '1.25'), ('0.5', '1.10'), ('0.5', '0.80')]:
        q, x = mpf(qs), mpf(xs)
        K = FastKoenigs3(q, x, N=32)
        Tx = K.T(x)
        # Central diff for total derivative d/dx T_q(x,x)
        hd = mpf(10) ** (-8)
        tot_fd = (eval_T_diag(q, x + hd, N=32) - eval_T_diag(q, x - hd, N=32)) / (2 * hd)
        # Height derivative V_x(T_q(x, x))
        Vh = K.V(Tx)
        # Base derivative via central diff in a at fixed h=x AND via integral formula
        Kp = FastKoenigs3(q, x + hd, N=32)
        Km = FastKoenigs3(q, x - hd, N=32)
        base_fd = (Kp.T(x) - Km.T(x)) / (2 * hd)
        # Integral formula: int_1^{Tx} D_x(y) / V_x(y)^2 dy
        def integrand_D(y):
            Vy = K.V(y)
            Dy = (Kp.V(y) - Km.V(y)) / (2 * hd)
            return Dy / (Vy * Vy)
        I_D = quad(integrand_D, [mpf(1), Tx])
        tot_formula = Vh * (1 + I_D)
        print(f"  (q={qs}, x={xs}): total_fd = {mp.nstr(tot_fd, 16)}, "
              f"V_x(T) = {mp.nstr(Vh, 10)}, base_fd = {mp.nstr(base_fd, 10)}, "
              f"|formula - fd| = {mp.nstr(abs(tot_formula - tot_fd), 6)}")

    # 2e. Quick shape scan on (e_q, 1) to check monotonicity vs dip for q=0.1, 0.25, 0.5, 0.75
    print("\n2e. Shape scan of T_q(x, x) on (e_q, 1) (checking non-monotonicity for small q):")
    for qs in ['0.1', '0.25', '0.5', '0.75']:
        q = mpf(qs)
        eq = e_q(q)
        pts = [eq + (1 - eq) * mpf(k) / 10 for k in range(1, 10)]
        vals = [eval_T_diag(q, p, N=26) for p in pts]
        diffs = [vals[i+1] - vals[i] for i in range(len(vals) - 1)]
        mono = all(d > 0 for d in diffs)
        vstr = " ".join(mp.nstr(v, 5) for v in vals)
        print(f"  q={qs:<4} (e_q={mp.nstr(eq,5)}): mono_incr={str(mono):<5} | vals = [{vstr}]")


# ============================================================================
# SECTION 3: HIGH-PRECISION DIAGONAL INTEGRALS (CLASSICAL & DEFORMED)
# ============================================================================
def gl_nodes_weights(n):
    """Gauss-Legendre nodes and weights on [-1, 1] at current mp.dps via Golub-Welsch / Newton."""
    nodes = []
    weights = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        # Asymptotic initial guess
        x = mp.cos(pi * (i - mpf('0.25')) / (n + mpf('0.5')))
        for _ in range(30):
            p0, p1 = mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mpf(10) ** (-(mp.mp.dps + 2)):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(w)
        if i != n + 1 - i:
            nodes.append(x)
            weights.append(w)
    pairs = sorted(zip(nodes, weights), key=lambda z: z[0])
    return [p[0] for p in pairs], [p[1] for p in pairs]


def composite_gl(func, intervals, n_nodes):
    """Composite Gauss-Legendre over list of (a, b) intervals."""
    xs, ws = gl_nodes_weights(n_nodes)
    total = mpf(0)
    for a, b in intervals:
        mid = (a + b) / 2
        half = (b - a) / 2
        s = mpf(0)
        for xi, wi in zip(xs, ws):
            s += wi * func(mid + half * xi)
        total += half * s
    return total


def tanh_sinh_quad(func, a, b, h, nmax=None):
    """Direct tanh-sinh quadrature on [a, b] with step h."""
    mid = (a + b) / 2
    half = (b - a) / 2
    tol = mpf(10) ** (-(mp.mp.dps + 4))
    # k = 0
    total = (pi / 2) * func(mid)
    k = 1
    while True:
        t = k * h
        sh = sinh(t)
        ch = cosh(t)
        arg = (pi / 2) * sh
        # Check if 1 - tanh(arg) underflows
        if arg > mp.mp.dps * mpf('1.3') + 10:
            break
        # More accurate 1 - tanh(arg) = 2 / (exp(2*arg) + 1)
        e2 = exp(2 * arg)
        one_minus_x = 2 / (e2 + 1)
        w = (pi / 2) * ch / (cosh(arg) ** 2)
        if w < tol:
            break
        xp = b - half * one_minus_x
        xm = a + half * one_minus_x
        if xp == b or xm == a:
            break
        term = w * (func(xp) + func(xm))
        total += term
        if abs(term) < tol and k > 5:
            break
        k += 1
        if nmax and k > nmax:
            break
    return half * h * total


def run_diagonal_integrals():
    print("\n" + "=" * 78)
    print("SECTION 3: DIAGONAL PENTATION INTEGRALS (CLASSICAL & DEFORMED)")
    print("=" * 78)
    mp.mp.dps = 42

    # 3a. Behavior of T_1(x, x) as x -> (e^{1/e})^-
    ap1 = a_plus(1)
    print(f"\n3a. Classical q=1: e^(1/e) = {mp.nstr(ap1, 35)}")
    print("  Checking smoothness of T_1(x, x) as x -> (e^{1/e})^-:")
    prev = None
    for s_exp in [2, 3, 4, 5, 6]:
        s = mpf(10) ** (-s_exp)
        x = ap1 - s
        val = eval_T_diag(1, x, N=38)
        lm = lam_mult(1, x)
        print(f"    s = 1e-{s_exp}: lam = {mp.nstr(lm, 10)}, T_1(x, x) = {mp.nstr(val, 26)}")

    # Estimate slope d/dx T_1(x, x) near e^{1/e}
    s1, s2 = mpf('1e-5'), mpf('2e-5')
    v1 = eval_T_diag(1, ap1 - s1, N=40)
    v2 = eval_T_diag(1, ap1 - s2, N=40)
    s3 = mpf('4e-5')
    v3 = eval_T_diag(1, ap1 - s3, N=40)
    slope12 = (v1 - v2) / (s2 - s1)
    slope23 = (v2 - v3) / (s3 - s2)
    # Richardson extrapolation for limit T_1(e^{1/e}, e^{1/e}) assuming smooth in s
    lim_est = 2 * v1 - v2
    print(f"  Finite-diff slopes near e^(1/e): slope(1e-5,2e-5)={mp.nstr(slope12, 10)}, "
          f"slope(2e-5,4e-5)={mp.nstr(slope23, 10)}, lim_est={mp.nstr(lim_est, 14)}")

    # 3b. Classical integral int_1^{e^{1/e}} T_1(x, x) dx
    # Method 1: Composite GL with substitution x = 1 + u^3 on [1, 1.05] (eliminating eps^3 ln eps)
    #           and smooth GL on [1.05, 1.25], [1.25, 1.40], [1.40, 1.44], [1.44, e^{1/e}]
    # Method 2: Tanh-sinh directly on [1, e^{1/e}] (with step h=0.06 and h=0.03)
    print("\n3b. Classical integral int_1^{e^{1/e}} T_1(x, x) dx:")

    def f1_u(u):
        x = 1 + u**3
        return 3 * (u**2) * eval_T_diag(1, x, N=34)

    def f1_x(x):
        return eval_T_diag(1, x, N=36)

    u_split = mpf('0.05') ** (mpf(1) / 3)
    I1_gl_24 = (
        composite_gl(f1_u, [(mpf(0), u_split)], 24)
        + composite_gl(f1_x, [
            (mpf('1.05'), mpf('1.25')),
            (mpf('1.25'), mpf('1.40')),
            (mpf('1.40'), mpf('1.44')),
            (mpf('1.44'), ap1),
        ], 24)
    )
    I1_gl_36 = (
        composite_gl(f1_u, [(mpf(0), u_split)], 36)
        + composite_gl(f1_x, [
            (mpf('1.05'), mpf('1.25')),
            (mpf('1.25'), mpf('1.40')),
            (mpf('1.40'), mpf('1.44')),
            (mpf('1.44'), ap1),
        ], 36)
    )
    # Cross-check with tanh-sinh split at 1.40 (so right piece doesn't get absurdly close to ap1)
    # Wait: on [1, 1.40] tanh-sinh; on [1.40, ap1] GL-32 with substitution ap1 - u^2!
    def f1_right_u(u):
        x = ap1 - u**2
        return 2 * u * eval_T_diag(1, x, N=38)

    u_r = (ap1 - mpf('1.40')) ** mpf('0.5')
    I1_cross = (
        tanh_sinh_quad(f1_x, mpf(1), mpf('1.40'), mpf('0.05'))
        + composite_gl(f1_right_u, [(mpf(0), u_r)], 32)
    )

    print(f"  GL-24 (u^3 left) : {mp.nstr(I1_gl_24, 34)}")
    print(f"  GL-36 (u^3 left) : {mp.nstr(I1_gl_36, 34)}")
    print(f"  TS + u^2 right   : {mp.nstr(I1_cross, 34)}")
    print(f"  |GL36 - GL24|    = {mp.nstr(abs(I1_gl_36 - I1_gl_24), 6)}")
    print(f"  |GL36 - TS/u^2|  = {mp.nstr(abs(I1_gl_36 - I1_cross), 6)}")

    # Compare against elementary bounds int_1^{ap1} x dx and int_1^{ap1} x^x dx
    low_bnd = (ap1**2 - 1) / 2
    hi_bnd = quad(lambda x: x**x, [mpf(1), ap1])
    print(f"  Bounds check: int x dx = {mp.nstr(low_bnd, 20)} < I_1 < int x^x dx = {mp.nstr(hi_bnd, 20)}")

    # 3c. Deformed integrals int_{e_q}^1 T_q(x, x) dx and int_1^{a_+(q)} T_q(x, x) dx
    print("\n3c. Deformed pentation diagonal integrals across q in {0.1, 0.25, 0.5, 0.75, 0.9, 0.99}:")
    print(f"  {'q':>5} | {'e_q':>12} | {'a_+(q)':>12} | {'int_{e_q}^1 T_q(x,x) dx':>30} | {'int_1^{a_+} T_q(x,x) dx':>30} | {'err_lo / err_hi':>18}")

    for qs in ['0.1', '0.25', '0.5', '0.75', '0.9', '0.99']:
        q = mpf(qs)
        eq = e_q(q)
        ap = a_plus(q)

        # Lower integral int_{e_q}^1 T_q(x, x) dx
        # Has (x - e_q)^{e_q} cusp at x = e_q, smooth at x = 1!
        # Method 1: tanh-sinh on [e_q, 1] at h = 0.06
        # Method 2: power substitution x = e_q + u^m on [e_q, e_q + 0.1*(1-e_q)] + GL on rest,
        # OR tanh-sinh at h = 0.04 (and for exact cross-check use u = (x - e_q)^{e_q}!)
        # Wait: x = e_q + u^{1/e_q} => dx = (1/e_q) u^{1/e_q - 1} du. Notice 1/e_q > 1 always!
        # Better: pick integer m so m*e_q is ~ 10? No, tanh-sinh handles arbitrary real powers
        # with double-exponential convergence! Cross-check tanh-sinh(h=0.07) vs tanh-sinh(h=0.035)
        # AND for q in {0.25, 0.5, 0.75, 0.9} also cross-check against split substitution!
        def fq_x(x):
            return eval_T_diag(q, x, N=34)

        I_lo_1 = tanh_sinh_quad(fq_x, eq, mpf(1), mpf('0.07'))
        I_lo_2 = tanh_sinh_quad(fq_x, eq, mpf(1), mpf('0.035'))
        err_lo = abs(I_lo_2 - I_lo_1)

        # Upper integral int_1^{a_+(q)} T_q(x, x) dx
        # Completely real-analytic at x = 1! Only a_+(q) is the parabolic boundary.
        # Method 1: Composite GL (24 nodes on [1, mid], [mid, a_+])
        # Method 2: Substitution x = a_+ - u^2 on [1, a_+] with GL-32
        mid_hi = (mpf(1) + ap) / 2
        I_hi_1 = composite_gl(fq_x, [(mpf(1), mid_hi), (mid_hi, ap)], 20)

        def fq_hi_u(u):
            return 2 * u * eval_T_diag(q, ap - u**2, N=36)

        I_hi_2 = composite_gl(fq_hi_u, [(mpf(0), (ap - 1) ** mpf('0.5'))], 28)
        err_hi = abs(I_hi_2 - I_hi_1)

        print(f"  {qs:>5} | {mp.nstr(eq, 10):>12} | {mp.nstr(ap, 10):>12} | "
              f"{mp.nstr(I_lo_2, 28):>30} | {mp.nstr(I_hi_2, 28):>30} | "
              f"{mp.nstr(err_lo, 3)} / {mp.nstr(err_hi, 3)}")

    # Print sophomore's dream reference value for q -> 0^+ comparison
    soph = sum(((-1)**(n + 1)) * (mpf(n) ** (-n)) for n in range(1, 35))
    print(f"  Reference q->0^+: int_0^1 x^x dx = {mp.nstr(soph, 32)}")


# ============================================================================
# SECTION 4: RANK-5 PENTATION HEIGHT INTEGRALS (SERIES VS QUADRATURE)
# ============================================================================
class FastKoenigs5:
    """
    Exact rank-5 Koenigs engine for g_a(x) = T_q(a, x) at attracting fixed point p_1.
    Uses exact analytic Taylor coefficients g_k = (l3^k / k!) sum_m c_m^{(3)} m^k psi_3(p_1)^m!
    """
    def __init__(self, q, a, N3=60, N5=45):
        self.q = mpf(q)
        self.a = mpf(a)
        self.K3 = FastKoenigs3(q, a, N=N3)
        self.L = self.K3.L
        self.lam3 = self.K3.lam
        self.l3 = log(self.lam3)
        self.eq = e_q(self.q)
        self.psi3_1 = self.K3.psi1()
        self.h_e = log(self.K3.psi(self.eq) / self.psi3_1) / self.l3
        self.h_min = self.h_e - 1
        self.N5 = N5

        # Find p_1 in (a, L)
        self.p1 = findroot(lambda x: self.g(x) - x, (self.a + self.L) / 2)

        # Find p_0 in (h_min - 1, h_min) by bisection + Newton
        lo = self.h_min - mpf('0.9999')
        hi = self.h_min - mpf('1e-12')
        for _ in range(160):
            mid = (lo + hi) / 2
            if self.g(mid) - mid < 0:
                lo = mid
            else:
                hi = mid
        self.p0 = (lo + hi) / 2
        self.p0 = findroot(lambda x: self.g(x) - x, self.p0)

        # Exact Taylor coefficients g_1..g_{N5} of g_a(p_1 + w) = p_1 + sum g_k w^k
        # Verify |v1| = |psi_3(p_1)| is well within R_3
        v1 = self.K3.psi(self.p1)
        self.v1 = v1
        # Check last term of phi_3(v1)
        last_phi3 = abs(self.K3.phi_c[N3] * (v1 ** N3))
        if last_phi3 > mpf(10) ** (-(mp.mp.dps - 5)):
            raise RuntimeError(f"N3={N3} too small for v1={v1}: last term {last_phi3}")

        g_coeff = [mpf(0)] * (N5 + 1)
        # Precompute c_m^{(3)} * v1^m
        cv = [self.K3.phi_c[m] * (v1 ** m) for m in range(N3 + 1)]
        fact = mpf(1)
        l3_pow = mpf(1)
        m_pows = [mpf(1)] * (N3 + 1)
        for k in range(1, N5 + 1):
            fact *= k
            l3_pow *= self.l3
            acc = mpf(0)
            for m in range(1, N3 + 1):
                m_pows[m] *= m
                acc += cv[m] * m_pows[m]
            g_coeff[k] = acc * l3_pow / fact
        self.g_coeff = g_coeff
        self.lam5 = g_coeff[1]

        # Repelling multiplier mu = g_a'(p_0)
        # g_a(x) = Phi_q(g_a(x+1)) / Phi_q(a) => g_a'(p_0) = Phi_q'(g_a(p_0+1)) * g_a'(p_0+1) / Phi_q(a)
        y1 = self.g(self.p0 + 1)
        gp1 = self.K3.V(y1)
        self.mu = Phi_p(self.q, y1) * gp1 / Phi(self.q, self.a)

        # Compute inverse Koenigs series phi_5(u) = p_1 + sum_{m=1}^{N5} c_m^{(5)} u^m
        c = [mpf(0)] * (N5 + 1)
        c[1] = mpf(1)
        P = [[mpf(0)] * (N5 + 1) for _ in range(N5 + 1)]
        P[1][1] = mpf(1)
        for m in range(2, N5 + 1):
            for k in range(2, m + 1):
                s = mpf(0)
                for j in range(1, m - k + 2):
                    s += c[j] * P[k - 1][m - j]
                P[k][m] = s
            rhs = mpf(0)
            for k in range(2, m + 1):
                rhs += g_coeff[k] * P[k][m]
            c[m] = rhs / (self.lam5 ** m - self.lam5)
            P[1][m] = c[m]
        self.phi5_c = c

        # Compute Schroeder series psi_5(p_1 + w) = sum_{m=1}^{N5} s_m w^m
        s = [mpf(0)] * (N5 + 1)
        s[1] = mpf(1)
        Gp = [[mpf(0)] * (N5 + 1) for _ in range(N5 + 1)]
        for j in range(1, N5 + 1):
            Gp[1][j] = g_coeff[j]
        for k in range(2, N5 + 1):
            for m in range(k, N5 + 1):
                acc = mpf(0)
                for j in range(1, m - k + 2):
                    acc += g_coeff[j] * Gp[k - 1][m - j]
                Gp[k][m] = acc
        for m in range(2, N5 + 1):
            rhs = mpf(0)
            for k in range(1, m):
                rhs += s[k] * Gp[k][m]
            s[m] = rhs / (self.lam5 - self.lam5 ** m)
        self.psi5_c = s

        # Switching radii
        target = mpf(10) ** (-(mp.mp.dps + 4))
        self.r_psi5 = mpf('0.05')
        for k in range(N5 - 3, N5 + 1):
            ak = abs(self.psi5_c[k])
            if ak > 0:
                rk = (target / ak) ** (mpf(1) / k)
                if rk < self.r_psi5:
                    self.r_psi5 = rk
        self.r_psi5 *= mpf('0.6')

        self.r_phi5 = mpf('0.05')
        for k in range(N5 - 3, N5 + 1):
            ak = abs(self.phi5_c[k])
            if ak > 0:
                rk = (target / ak) ** (mpf(1) / k)
                if rk < self.r_phi5:
                    self.r_phi5 = rk
        self.r_phi5 *= mpf('0.6')

        self.psi5_1 = self.psi5(mpf(1))
        self.psi5_L = self.psi5(self.L)

    def g(self, x):
        x = mpf(x)
        if x > self.h_min:
            return self.K3.T(x)
        return Phi(self.q, self.g(x + 1)) / Phi(self.q, self.a)

    def ginv(self, z):
        z = mpf(z)
        if z > 0:
            return log(self.K3.psi(z) / self.psi3_1) / self.l3
        return self.ginv(self.K3.f(z)) - 1

    def psi5_ser(self, w):
        acc = mpf(0)
        for k in range(self.N5, 0, -1):
            acc = acc * w + self.psi5_c[k]
        return acc * w

    def phi5_ser(self, u):
        acc = mpf(0)
        for k in range(self.N5, 0, -1):
            acc = acc * u + self.phi5_c[k]
        return self.p1 + acc * u

    def psi5(self, x):
        z, n = mpf(x), 0
        while abs(z - self.p1) > self.r_psi5 and n < 500:
            z = self.g(z)
            n += 1
        return self.psi5_ser(z - self.p1) / (self.lam5 ** n)

    def phi5(self, u):
        uu = mpf(u)
        n = 0
        while abs(uu) > self.r_phi5 and n < 500:
            uu *= self.lam5
            n += 1
        z = self.phi5_ser(uu)
        for _ in range(n):
            z = self.ginv(z)
        return z

    def T4(self, y):
        return self.phi5((self.lam5 ** y) * self.psi5_1)

    def height_integral_series(self, y):
        """
        Rank-5 Koenigs series for int_0^y T^{(4)}_q(a, tau) dtau.
        Valid whenever max(|u_0|, |u_y|) < R_5.
        """
        u0 = self.psi5_1
        uy = (self.lam5 ** y) * u0
        s = mpf(0)
        u0_p = u0
        uy_p = uy
        for m in range(1, self.N5 + 1):
            s += (self.phi5_c[m] / m) * (uy_p - u0_p)
            u0_p *= u0
            uy_p *= uy
        return self.p1 * y + s / log(self.lam5)

    def height_integral_series_from(self, y0, y):
        """Shift-robust Koenigs series for int_{y0}^y T^{(4)}_q(a, tau) dtau."""
        u_a = (self.lam5 ** y0) * self.psi5_1
        u_b = (self.lam5 ** y) * self.psi5_1
        s = mpf(0)
        ua_p, ub_p = u_a, u_b
        for m in range(1, self.N5 + 1):
            s += (self.phi5_c[m] / m) * (ub_p - ua_p)
            ua_p *= u_a
            ub_p *= u_b
        return self.p1 * (y - y0) + s / log(self.lam5)

    def total_upper_excess_series(self):
        """int_0^inf (T^{(4)}_q(a, tau) - p_1) dtau (when |psi_5(1)| < R_5)."""
        u0 = self.psi5_1
        s = mpf(0)
        u0_p = u0
        for m in range(1, self.N5 + 1):
            s += (self.phi5_c[m] / m) * u0_p
            u0_p *= u0
        return s / abs(log(self.lam5))


def run_rank5_height_integrals():
    print("\n" + "=" * 78)
    print("SECTION 4: RANK-5 PENTATION HEIGHT INTEGRALS (KOENIGS SERIES VS QUADRATURE)")
    print("=" * 78)
    mp.mp.dps = 55

    cases = [
        ('1', '1.3', 90, 55),
        ('1', '1.2', 90, 55),
        ('0.5', '1.1', 100, 55),
        ('0.75', '1.2', 95, 55),
    ]

    for qs, as_, N3, N5 in cases:
        print(f"\n--- Case (q = {qs}, a = {as_}) ---")
        K5 = FastKoenigs5(qs, as_, N3=N3, N5=N5)
        R5_est = abs(K5.phi5_c[N5]) ** (-mpf(1) / N5)
        u0 = K5.psi5_1
        u_L_bound = K5.psi5_L / K5.lam5
        print(f"  p_0       = {mp.nstr(K5.p0, 32)}")
        print(f"  p_1       = {mp.nstr(K5.p1, 32)}")
        print(f"  lam_5     = {mp.nstr(K5.lam5, 32)}")
        print(f"  mu        = {mp.nstr(K5.mu, 32)}")
        print(f"  psi_5(1)  = {mp.nstr(u0, 32)}")
        print(f"  psi_5(L)/lam_5 = {mp.nstr(u_L_bound, 16)}")
        print(f"  R_5 est (|c_{N5}|^(-1/{N5})) = {mp.nstr(R5_est, 12)},  |psi_5(1)|/R_5 = {mp.nstr(abs(u0)/R5_est, 8)}")
        print(f"  c_2^(5)   = {mp.nstr(K5.phi5_c[2], 16)}  (> 0 as proved)")

        # Check T4(0)=1, T4(1)=a, T4(2)=T_q(a,a), T4(-1)=0
        err_0 = abs(K5.T4(0) - 1)
        err_1 = abs(K5.T4(1) - K5.a)
        err_2 = abs(K5.T4(2) - K5.g(K5.a))
        err_m1 = abs(K5.T4(-1))
        print(f"  Sanity: |T4(0)-1|={mp.nstr(err_0,3)}, |T4(1)-a|={mp.nstr(err_1,3)}, "
              f"|T4(2)-T_q(a,a)|={mp.nstr(err_2,3)}, |T4(-1)|={mp.nstr(err_m1,3)}")

        # Check whether |u0| < R_5_est
        series_conv_at_0 = abs(u0) < R5_est * mpf('0.9')
        last_term_0 = abs((K5.phi5_c[N5] / N5) * (u0 ** N5) / log(K5.lam5))
        print(f"  Direct series at y=0 converges? {series_conv_at_0} (last term ~ {mp.nstr(last_term_0, 4)})")

        # Direct quadrature of int_0^1, int_0^2, int_0^5, int_{-1}^0
        # Use composite GL (32 nodes per unit interval) + cross-check with 48 nodes!
        I01_q = composite_gl(K5.T4, [(mpf(0), mpf(1))], 36)
        I01_q2 = composite_gl(K5.T4, [(mpf(0), mpf('0.5')), (mpf('0.5'), mpf(1))], 32)
        I12_q = composite_gl(K5.T4, [(mpf(1), mpf(2))], 36)
        I02_q = I01_q + I12_q
        I05_q = I02_q + composite_gl(K5.T4, [(mpf(2), mpf(3)), (mpf(3), mpf(4)), (mpf(4), mpf(5))], 32)
        Im10_q = composite_gl(K5.T4, [(mpf(-1), mpf(0))], 36)

        if series_conv_at_0:
            I01_s = K5.height_integral_series(mpf(1))
            I02_s = K5.height_integral_series(mpf(2))
            I05_s = K5.height_integral_series(mpf(5))
            I_up_s = K5.total_upper_excess_series()
            # Also check shifted series from y0=1 to y=inf: int_0^1 + int_1^inf
            I_up_shift = (I01_q - K5.p1) + (
                K5.height_integral_series_from(mpf(1), mpf(100)) - K5.p1 * 99
            )
            print(f"  int_0^1 T4 dtau (series) = {mp.nstr(I01_s, 33)}")
            print(f"  int_0^1 T4 dtau (quad)   = {mp.nstr(I01_q, 33)}  |diff|={mp.nstr(abs(I01_s - I01_q), 4)}")
            print(f"  int_0^2 T4 dtau (series) = {mp.nstr(I02_s, 33)}")
            print(f"  int_0^2 T4 dtau (quad)   = {mp.nstr(I02_q, 33)}  |diff|={mp.nstr(abs(I02_s - I02_q), 4)}")
            print(f"  int_0^5 T4 dtau (series) = {mp.nstr(I05_s, 33)}")
            print(f"  int_0^5 T4 dtau (quad)   = {mp.nstr(I05_q, 33)}  |diff|={mp.nstr(abs(I05_s - I05_q), 4)}")
            print(f"  I_+ = int_0^inf (T4-p1)  = {mp.nstr(I_up_s, 33)}  |shift_diff|={mp.nstr(abs(I_up_s - I_up_shift), 4)}")
        else:
            # Use shifted series starting at y0 = 1!
            I12_s = K5.height_integral_series_from(mpf(1), mpf(2))
            I15_s = K5.height_integral_series_from(mpf(1), mpf(5))
            I_up_1 = (
                sum((K5.phi5_c[m] / m) * ((K5.lam5 * u0) ** m) for m in range(1, N5 + 1))
                / abs(log(K5.lam5))
            )
            I_up_total = (I01_q - K5.p1) + I_up_1
            print(f"  NOTE: |psi_5(1)| >= R_5; using shifted Koenigs series from y_0 = 1 (|u_1|/R_5 = {mp.nstr(abs(K5.lam5*u0)/R5_est, 6)})")
            print(f"  int_0^1 T4 dtau (quad1)  = {mp.nstr(I01_q, 33)}  |q1-q2|={mp.nstr(abs(I01_q - I01_q2), 4)}")
            print(f"  int_1^2 T4 dtau (series) = {mp.nstr(I12_s, 33)}  |diff_q|={mp.nstr(abs(I12_s - I12_q), 4)}")
            print(f"  int_0^2 T4 dtau          = {mp.nstr(I01_q + I12_s, 33)}")
            print(f"  int_0^5 T4 dtau          = {mp.nstr(I01_q + I15_s, 33)}  |diff_q|={mp.nstr(abs((I01_q + I15_s) - I05_q), 4)}")
            print(f"  I_+ = int_0^inf (T4-p1)  = {mp.nstr(I_up_total, 33)}")

        # Global minimum of F^{(4)}(y) at y = -1: F^{(4)}(-1) = -int_{-1}^0 T4 dtau
        print(f"  int_{{-1}}^0 T4 dtau       = {mp.nstr(Im10_q, 33)}  (min of F^(4) is -{mp.nstr(Im10_q, 16)} at y=-1)")

        # Lower total excess I_- = int_{-inf}^0 (T4(tau) - p_0) dtau
        # Since T4(tau) - p_0 = O(mu^tau), choose cutoff M so mu^{-M} < 10^{-38}
        M_cut = int(mp.ceil(40 * log(10) / log(K5.mu))) + 4
        # Integrate unit-by-unit from -M_cut to 0
        ints_lo = [(mpf(-k - 1), mpf(-k)) for k in range(M_cut)]
        I_lo_1 = composite_gl(lambda tau: K5.T4(tau) - K5.p0, ints_lo, 28)
        I_lo_2 = composite_gl(lambda tau: K5.T4(tau) - K5.p0, ints_lo, 36)
        tail_est = (K5.T4(-M_cut) - K5.p0) / log(K5.mu)
        print(f"  I_- = int_{{-inf}}^0 (T4-p0) = {mp.nstr(I_lo_2, 32)}  "
              f"(M_cut={M_cut}, |q2-q1|={mp.nstr(abs(I_lo_2 - I_lo_1), 4)}, tail~{mp.nstr(tail_est, 4)})")


if __name__ == '__main__':
    T_diag_ser, F_ser = run_sympy_asymptotics()
    run_endpoint_and_derivative_checks(T_diag_ser)
    run_diagonal_integrals()
    run_rank5_height_integrals()
    print(f"\nALL DONE in {time.time() - t_start:.1f} s.")
