import mpmath as mp

def fatou_coeffs(K=10):
    """a_1..a_K with alpha(u) ~ 2/u + ln u + sum a_i u^i for u -> u - u^2/2."""
    a = [mp.mpf(0)] * (K + 2)
    for N in range(2, K + 2):
        e = (1 - mp.mpf(1) / N) / mp.mpf(2) ** N           # e_N
        s = mp.mpf(0)
        for i in range(1, N - 1):
            s += a[i] * mp.binomial(i, N - i) * (mp.mpf(-1) / 2) ** (N - i)
        a[N - 1] = (e + s) * 2 / (N - 1)
    return a[1:K + 1]

_A = None
def alpha_asym(u, a):
    s = 2 / u + mp.log(u)
    p = u
    for ai in a:
        s += ai * p
        p *= u
    return s

def alpha(u, n=400, a=None):
    """Fatou coordinate: alpha(u - u^2/2) = alpha(u) + 1."""
    if a is None:
        a = _A
    u = mp.mpf(u)
    for _ in range(n):
        u = u - u * u / 2
    return alpha_asym(u, a) - n

def u_of_alpha(al, a=None, n=400):
    al = mp.mpf(al)
    f = lambda u: alpha(u, n, a) - al
    lo, hi = 1 / al, 4 / al
    while f(hi) > 0:
        hi *= 2
    return mp.findroot(f, (lo, hi), solver='bisect', tol=mp.mpf(10) ** (-mp.mp.dps + 3))

def orbit_F(z0, M, P, J=None):
    """Given z0 in (0,1), returns F_m = D(zeta^m(z0)) and G_m = D(-zeta^m(z0))
    for m = 0..M, where D is the bounded solution with odd part P."""
    if J is None:
        J = int(3.33 * mp.mp.dps) + 20
    w = [mp.mpf(z0)]
    for _ in range(M + J):
        w.append((1 + w[-1] ** 2) / 2)
    T = [mp.mpf(0)] * (M + J + 1)
    for m in range(M + J - 1, -1, -1):
        T[m] = (P(w[m + 1]) + T[m + 1]) / 2
    F = [P(w[m]) + T[m] for m in range(M + 1)]
    G = [T[m] - P(w[m]) for m in range(M + 1)]
    return w, F, G
