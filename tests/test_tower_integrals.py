#!/usr/bin/env python
"""Numerical support for theorems/tower_integrals.md (card 64c03129).

Integrals of power towers.  Groups: 1 framework | 2 Bernoulli / sophomore's dream (Thm 2.1)
| 3 the naive height-3 expansion DIVERGES (Prop 2.2) | 4 the convergent height-3 Stirling
series (Thm 2.3) | 5 the height-4 triple series (Prop 2.5) | 6 the uniform bounds of Lemma 2.4
| 7 the deformed sophomore's dream: table, d/dq formula, sandwich, monotonicity (Thm 2.6,
Cor 2.7) | 8 the Koenigs height integral: change of variables and series (Thm 3.1, 3.4)
| 9 the height-n table behind open point (O4).  Statement numbers refer to
theorems/tower_integrals.md.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, lambertw, log, exp, quad, diff, factorial, fabs, findroot

mp.dps = 50
TOL = mpf(10) ** (-30)

def _re(z):        return mp.re(z)
def al(q):         return (1 - q) / q
def Phi(q, x):     return (1 - q) * x + q * log(x)
def Phip(q, x):    return (1 - q) + q / x
def PhiInv(q, s):
    a = al(q); t = s / q
    extra = 5 + (int(mp.log10(abs(t))) if t != 0 else 0)
    with mp.extradps(max(extra, 5)):
        return _re(lambertw(a * exp(t)) / a)
def M(q, a, b):    return PhiInv(q, b * Phi(q, a))

def tower(x, n):
    """x^^n on (0,1]; tower(x,1)=x."""
    x = mpf(x)
    if x == 0: return mpf(0) if n % 2 else mpf(1)
    y = x
    for _ in range(n - 1): y = exp(y * log(x))
    return y

_S = {}
def S2(Mn, k):
    """Stirling numbers of the second kind, memoised, iterative."""
    if (Mn, k) in _S: return _S[(Mn, k)]
    for m in range(Mn + 1):
        for j in range(m + 1):
            if (m, j) in _S: continue
            _S[(m, j)] = 1 if (m == 0 and j == 0) else (
                0 if (m == 0 or j == 0) else
                j * _S.get((m - 1, j), 0) + _S.get((m - 1, j - 1), 0))
    return _S.get((Mn, k), 0)

def quad2(f):      return quad(f, [0, mpf(1) / 4, mpf(1) / 2, 1])
def quadTS(f):     return quad(f, [0, mpf(1) / 8, mpf(1) / 2, 1], method='tanh-sinh')

# ---------------------------------------------------------------- 1
def t01_framework():
    """tower/M_q sanity: x^^2=x^x, x^^3, M_0=x^2, M_1=x^x, M_q(2,2)=4, quadratures agree."""
    x = mpf('0.37')
    assert fabs(tower(x, 2) - exp(x * log(x))) < TOL
    assert fabs(tower(x, 3) - exp(tower(x, 2) * log(x))) < TOL
    for q in ['0.2', '0.5', '0.85']:
        q = mpf(q)
        assert fabs(M(q, mpf(2), mpf(2)) - 4) < TOL          # self_root.md §5
        assert fabs(M(q, mpf(1), mpf(1)) - 1) < TOL
        m = M(q, x, x)
        assert fabs(Phi(q, m) - x * Phi(q, x)) < TOL         # defining identity
    a, b = quad2(lambda t: tower(t, 2)), quadTS(lambda t: tower(t, 2))
    assert fabs(a - b) < TOL, "GL vs tanh-sinh"

# ---------------------------------------------------------------- 2
def t02_bernoulli():
    """Thm 2.1: int_0^1 x^{+-x} dx = sum (-+1)^{n+1}/n^n, vs two quadratures, 30 digits."""
    Ip = sum((-1) ** (n + 1) / mpf(n) ** n for n in range(1, 90))
    Im = sum(mpf(1) / mpf(n) ** n for n in range(1, 90))
    for I, f in ((Ip, lambda t: tower(t, 2)), (Im, lambda t: 1 / tower(t, 2))):
        assert fabs(I - quad2(f)) < TOL and fabs(I - quadTS(f)) < TOL
    assert mp.nstr(Ip, 30) == mp.nstr(mpf('0.783430510712134407059264386527'), 30)
    assert mp.nstr(Im, 30) == mp.nstr(mpf('1.29128599706266354040728259060'), 30)

# ---------------------------------------------------------------- 3
def t03_naive_expansion_diverges():
    """Prop 2.2: a_{k,0} = (-1)^k exactly, and 0 <= 1 - d_k <= k(k+1)/2^{k+2}, so c_k -/-> 0."""
    def a(k, j):
        kk = mpf(1) if (k == 0 and j == 0) else mpf(k) ** j
        return ((-1) ** (k + j) * kk * factorial(k + j) /
                (factorial(k) * factorial(j) * mpf(j + 1) ** (k + j + 1)))
    for k in range(0, 12):
        assert fabs(a(k, 0) - (-1) ** k) < TOL, "j=0 row is +-1"
    for k in range(1, 25):
        ck = sum(a(k, j) for j in range(0, 90))
        dk = fabs(ck)
        assert dk <= 1 + TOL and 1 - dk <= mpf(k) * (k + 1) / mpf(2) ** (k + 2) + TOL
    c24 = fabs(sum(a(24, j) for j in range(0, 90)))
    assert c24 > mpf('0.99'), "row sums tend to 1, so the k-series diverges"

# ---------------------------------------------------------------- 4
def t04_height3_series():
    """Thm 2.3: sum_k sum_{M>=k} (-1)^{k+M} S2(M,k)(k+M)!/(M!(M+2)^{k+M+1}) = int_0^1 x^{x^x}dx."""
    S2(140, 0)
    tot = mpf(0)
    for k in range(0, 61):
        tot += sum((-1) ** (k + Mn) * mpf(S2(Mn, k)) * factorial(k + Mn) /
                   (factorial(Mn) * mpf(Mn + 2) ** (k + Mn + 1)) for Mn in range(k, 141))
    g, ts = quad2(lambda t: tower(t, 3)), quadTS(lambda t: tower(t, 3))
    assert fabs(tot - g) < TOL and fabs(tot - ts) < TOL
    assert mp.nstr(tot, 30) == mp.nstr(mpf('0.573121567043619582758830285084'), 30)
    u = lambda x: log(x) * (tower(x, 2) - 1)                 # bounded, ||u|| = 0.4763...
    assert max(fabs(u(mpf(i) / 400)) for i in range(1, 401)) < mpf('0.4764')

# ---------------------------------------------------------------- 5
def t05_height4_series():
    """Prop 2.5: the triple series for int_0^1 x^{x^{x^x}}dx, vs quadrature."""
    S2(100, 0)
    tot = mpf(0)
    for k in range(0, 46):
        for r in range(0, 46):
            kr = mpf(1) if (k == 0 and r == 0) else mpf(k) ** r
            if kr == 0: continue
            for Mn in range(r, 101):
                s = S2(Mn, r)
                if s == 0: continue
                tot += ((-1) ** (k + r + Mn) * kr * mpf(s) * factorial(k + Mn + r) /
                        (factorial(k) * factorial(Mn) * mpf(k + Mn + 1) ** (k + Mn + r + 1)))
    assert fabs(tot - quad2(lambda t: tower(t, 4))) < TOL
    assert fabs(tot - quadTS(lambda t: tower(t, 4))) < TOL
    assert mp.nstr(tot, 30) == mp.nstr(mpf('0.731339779891570998493721841652'), 30)

# ---------------------------------------------------------------- 6
def t06_lemma24_bounds():
    """Lemma 2.4: t_n <= C_n x (n odd), |t_n - 1| <= C_n x|ln x| (n even), uniformly on (0,1]."""
    C = {1: mpf(1)}
    for n in range(1, 7):
        Cn = C[n]
        C[n + 1] = Cn * exp(Cn / mp.e) if n % 2 else Cn * exp(4 * Cn / mp.e ** 2)
    xs = [mpf(i) / mpf(500) for i in range(1, 501)]
    for n in range(1, 8):
        for x in xs:
            t = tower(x, n)
            if n % 2: assert t <= C[n] * x * (1 + TOL), (n, x)
            else:     assert fabs(t - 1) <= C[n] * x * fabs(log(x)) * (1 + TOL), (n, x)

# ---------------------------------------------------------------- 7
def t07_deformed():
    """Thm 2.6 / Cor 2.7: d/dq M_q(x,x), the sandwich, and the strictly increasing table."""
    for x in ['0.2', '0.5', '0.9', '1.5', '3.0']:
        for q in ['0.3', '0.7']:
            X, Q = mpf(x), mpf(q); m = M(Q, X, X)
            num = diff(lambda t: M(t, X, X), Q)
            f1 = (m - X * X) / (Q * Phip(Q, m))
            f2 = (X * log(X) - log(m)) / ((1 - Q) * Phip(Q, m))
            assert fabs(num - f1) < mpf(10) ** (-20) and fabs(num - f2) < mpf(10) ** (-20)
            sgn = 1 if (X - 2) * log(X) > 0 else -1
            assert mp.sign(m - X * X) == sgn                       # xi(m)-xi(x^2)=(x-2)ln x
            assert mp.sign(m - exp(X * log(X))) == -sgn            # sandwich
            assert fabs(m - X * X) <= Q / (1 - Q) * fabs((X - 2) * log(X)) + TOL
    table = {'0': '0.333333333333333333333333333333',
             '0.25': '0.502925562475024156773510924072',
             '0.5': '0.608067918487909970346892663176',
             '0.75': '0.697897002735965618732791083841',
             '1': '0.783430510712134407059264386527'}
    vals = []
    for q, ref in sorted(table.items(), key=lambda kv: float(kv[0])):
        Q = mpf(q)
        f = (lambda t: t * t) if Q == 0 else ((lambda t: tower(t, 2)) if Q == 1
                                              else (lambda t: M(Q, t, t)))
        I = quad2(f); assert fabs(I - quadTS(f)) < TOL
        assert mp.nstr(I, 30) == mp.nstr(mpf(ref), 30), (q, mp.nstr(I, 32))
        vals.append(I)
    assert all(vals[i] < vals[i + 1] for i in range(len(vals) - 1)), "Cor 2.7 monotone"

# ------------------------------------------------- Koenigs harness (third_strip.md §2)
def _mul(A, B, N):
    C = [mpf(0)] * (N + 1)
    for i, ai in enumerate(A):
        if ai == 0: continue
        for j, bj in enumerate(B):
            if i + j > N: break
            C[i + j] += ai * bj
    return C

def koenigs_setup(q, a, N):
    """Returns L, lam, f, and the coefficients c_m of phi = psi^{-1} (Def./Prop. 2.3-2.4)."""
    q, a = mpf(q), mpf(a)
    alq = al(q) if q < 1 else mpf(0)
    L = exp(-_re(lambertw(-(alq * (a - 1) + log(a)))))
    lam = Phi(q, a) / Phip(q, L)
    f = ((lambda y: _re(lambertw(alq * exp(Phi(q, a) * y / q)) / alq)) if q < 1
         else (lambda y: exp(y * log(a))))
    fk = [mpf(0)] * (N + 1); Pa = Phi(q, a); PdL = Phip(q, L)
    for k in range(1, N + 1):                       # f(L+w) = L + sum f_k w^k
        G = [mpf(0)] * (N + 1)
        for i in range(1, k): G[i] = fk[i] / L
        P = [mpf(0)] * (N + 1); P[0] = mpf(1); R = mpf(0)
        for j in range(1, k + 1):
            P = _mul(P, G, N); R += (-1) ** (j + 1) * P[k] / j
        fk[k] = ((Pa if k == 1 else mpf(0)) - q * R) / PdL
    c = [mpf(0)] * (N + 1); c[1] = mpf(1)           # phi(lam u) = f(phi(u))
    for Mn in range(2, N + 1):
        cc = [mpf(0)] * (N + 1)
        for i in range(1, Mn): cc[i] = c[i]
        P = [mpf(0)] * (N + 1); P[0] = mpf(1); acc = mpf(0)
        for k in range(1, Mn + 1):
            P = _mul(P, cc, N)
            if k >= 2: acc += fk[k] * P[Mn]
        c[Mn] = acc / (lam ** Mn - lam)
    return L, lam, f, c

# ---------------------------------------------------------------- 8
def t08_koenigs_height_integral():
    """Thm 3.1/3.4: int_0^h T_q dtau = Lh + (1/ln lam)[(u_h-u_0)+sum c_m/m (u_h^m-u_0^m)]."""
    N = 50
    ref = {('0.5', '1.1'): ('1.285368680521002932204281', '0.672282893225852055334946',
                            '-0.2585548025565125524446418',
                            '1.05388942864570643337039041204', '2.18794454969874602849459732213'),
           ('0.5', '0.9'): ('0.8413266593834277521635891', '0.3630813573294140707677497',
                            '0.1633488546334001463166216',
                            '0.941989152768482636924648153037', '1.82032763253034749187042137765'),
           ('1', '1.3'):   ('1.470988960090154267887675', '0.385934936553852874625955',
                            '-0.4273567630883134266777489',
                            '1.17643857242484993361198507419', '2.53837419022088292804237630168')}
    with mp.workdps(80):
        eps = mpf(10) ** (-40); tol = mpf(10) ** (-28); tol25 = mpf(10) ** (-22)
        for (q, a), (rL, rlam, rpsi, rI1, rI2) in sorted(ref.items()):
            L, lam, f, c = koenigs_setup(q, a, N)
            assert 0 < lam < 1, "regime (A)"
            y = mpf(1); n = 0
            while fabs(y - L) > eps: y = f(y); n += 1
            u0 = (y - L) / lam ** n                       # psi(1) from the definition
            phi = lambda u: L + sum(c[m] * u ** m for m in range(1, N + 1))
            assert fabs(phi(u0) - 1) < tol, "T(0)=1"
            assert fabs(phi(lam * u0) - mpf(a)) < tol, "T(1)=a"
            assert fabs(L - mpf(rL)) < tol25, "L"
            assert fabs(lam - mpf(rlam)) < tol25, "lambda"
            assert fabs(u0 - mpf(rpsi)) < tol25, "psi(1)"
            assert fabs(u0) < 1 / fabs(c[N]) ** (mpf(1) / N), "|psi(1)| < R (estimated)"
            for h, rI in ((1, rI1), (2, rI2)):
                uh = lam ** h * u0
                ser = L * h + ((uh - u0) + sum(c[m] / m * (uh ** m - u0 ** m)
                                               for m in range(2, N + 1))) / log(lam)
                num = quad(lambda t: phi(lam ** t * u0), [0, h])   # Thm 3.1 change of variables
                assert fabs(ser - num) < tol, (q, a, h)
                assert fabs(ser - mpf(rI)) < tol, (q, a, h, mp.nstr(ser, 32))

# ---------------------------------------------------------------- 9
def t09_height_table():
    """(O4): int_0^1 x^^n dx for n = 2..7, the two parities separating."""
    with mp.workdps(30):
        vals = [quad2(lambda t, n=n: tower(t, n)) for n in range(2, 8)]
    for n, v in zip(range(2, 8), vals): print("      n=%d  %s" % (n, mp.nstr(v, 15)))
    assert vals[0] > vals[1] and vals[2] > vals[1], "0.7834 / 0.5731 / 0.7313 pattern"


TESTS = [t01_framework, t02_bernoulli, t03_naive_expansion_diverges, t04_height3_series,
         t05_height4_series, t06_lemma24_bounds, t07_deformed,
         t08_koenigs_height_integral, t09_height_table]


def main():
    failed = 0
    for t in TESTS:
        try:
            t(); print("OK   %s  --  %s" % (t.__name__, (t.__doc__ or "").split("\n")[0]))
        except Exception as exc:
            failed += 1; print("FAIL %s: %s" % (t.__name__, exc))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
