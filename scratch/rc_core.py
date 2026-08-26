"""Reading C numerics: core routines (closed form + jets + coefficients)."""
import mpmath as mp

# D(z) = P(z) + sum_{j>=1} 2^-j P(zeta^j(z)),  P = odd part, zeta(z)=(1+z^2)/2.
# (Unique bounded solution of D(z)+D(-z)=D(zeta(z)) with odd part P.)

def zeta(z):
    return (1 + z * z) / 2

def D_closed(z, P, J=None):
    """Evaluate D at z (|z|<=1) by the geometric orbit sum. P: callable odd part."""
    if J is None:
        J = int(3.33 * mp.mp.dps) + 20
    s = P(z)
    w = z
    h = mp.mpf(1)
    for _ in range(J):
        w = zeta(w)
        h = h / 2
        s += h * P(w)
    return s

def _fft(a):
    """in-place iterative radix-2 FFT, len(a) a power of two, mpmath complex."""
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j |= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    ln = 2
    while ln <= n:
        ang = -2 * mp.pi / ln
        wl = mp.mpc(mp.cos(ang), mp.sin(ang))
        for i in range(0, n, ln):
            w = mp.mpc(1)
            for k in range(i, i + ln // 2):
                u = a[k]
                v = a[k + ln // 2] * w
                a[k] = u + v
                a[k + ln // 2] = u - v
                w *= wl
        ln <<= 1
    return a

def taylor_coeffs(Ps, N, M=4096):
    """Taylor coefficients c_0..c_N of each D in Ps (list of odd parts), via DFT
    of boundary values on |z|=1.  Returns list of coefficient lists."""
    J = int(3.33 * mp.mp.dps) + 20
    half = M // 2
    vals = [[None] * M for _ in Ps]
    for l in range(half + 1):
        th = 2 * mp.pi * l / M
        z = mp.mpc(mp.cos(th), mp.sin(th))
        # shared orbit
        orb = [z]
        w = z
        for _ in range(J):
            w = zeta(w)
            orb.append(w)
        for i, P in enumerate(Ps):
            s = P(orb[0])
            h = mp.mpf(1)
            for k in range(1, J + 1):
                h = h / 2
                s += h * P(orb[k])
            vals[i][l] = s
            if 0 < l < half:
                vals[i][M - l] = mp.conj(s)
    out = []
    for i in range(len(Ps)):
        A = _fft(list(vals[i]))
        out.append([(A[n] / M).real for n in range(N + 1)])
    return out

# ---- truncated power series (jets) in t about z0, degree <= K -------------
def _smul(a, b, K):
    n = len(a)
    out = [mp.mpf(0)] * (K + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        top = min(K - i, len(b) - 1)
        for j in range(top + 1):
            out[i + j] += ai * b[j]
    return out

def jet(z0, K, Pjet, J=None):
    """Taylor coefficients d_0..d_K of D at z0 (|z0|<1), by summing the jets of
    P(zeta^j(z0+t)).  Pjet(series,K) applies the odd part to a jet."""
    if J is None:
        J = int(3.33 * mp.mp.dps) + 20
    z0 = mp.mpf(z0)
    S = [z0, mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
    d = list(Pjet(S, K))
    h = mp.mpf(1)
    for _ in range(J):
        S = _smul(S, S, K)
        S = [(x if i else 1 + x) / 2 for i, x in enumerate(S)]
        h = h / 2
        Q = Pjet(S, K)
        for i in range(K + 1):
            d[i] += h * Q[i]
    return d
