"""Tests for theorems/reading_c_round2.md (card a832d32c, round 2).

Objects: f(u) = u - u^2/2 exactly; omega = 2/u; F(omega) = omega^2/(omega-1).
S(B) := -sum_{n in Z} B(f^n(u))  (bi-infinite orbit sum) = the Stokes obstruction
to solving  D o f - D = B  analytically at u = 0.
"""
from mpmath import mp, mpf, mpc, sqrt, exp, pi, fabs, binomial

mp.dps = 60
TOL = mpf(10) ** -25


def F(w):
    return w * w / (w - 1)


def Finv(W):
    # branch with Finv(W) ~ W - 1 for |W| large
    return (W + W * sqrt(1 - 4 / W)) / 2


def orbit(w0, N):
    """omega_n for n = -N..N."""
    ws = [w0]
    w = w0
    for _ in range(N):
        w = F(w)
        ws.append(w)
    w = w0
    for _ in range(N):
        w = Finv(w)
        ws.append(w)
    return ws


def S_monomial(w0, m, N=4000):
    return sum((2 / w) ** m for w in orbit(w0, N))


# ---------------------------------------------------------------- normal form


def test_exact_normal_form_and_dictionary():
    """f(u)=u-u^2/2 is exact; F(omega)=omega+1+1/(omega-1); Re omega = 2 is the
    circle |w-1/2|=1/2 = zeta(boundary); D near z=1 is {Re omega > 1}."""
    u = mpc("0.3", "0.1")
    z = 1 - u
    assert fabs((1 + z**2) / 2 - (1 - (u - u**2 / 2))) < TOL
    w = 2 / u
    assert fabs(F(w) - (w + 1 + 1 / (w - 1))) < TOL
    for t in [mpf(1), mpf(10), mpf(-7)]:
        wt = 2 + 1j * t
        assert fabs(fabs(1 - 2 / wt - mpf("0.5")) - mpf("0.5")) < TOL
    # 1-|z|^2 = 4(Re w - 1)/|w|^2  (referee item 2(a))
    zz = 1 - 2 / w
    assert fabs((1 - fabs(zz) ** 2) - 4 * (w.real - 1) / fabs(w) ** 2) < TOL


def test_conjugate_to_v_plus_v_squared():
    """u = -2v conjugates f to v -> v + v^2, the parabolic germ of z^2 + 1/4."""
    v = mpc("0.13", "-0.07")
    u = -2 * v
    assert fabs((u - u**2 / 2) - (-2) * (v + v**2)) < TOL


# --------------------------------------------------------- S1.2 uniform bound


def test_D_att_uniformly_bounded_on_petal():
    """Q1: |D_att| <= 4 C_R (1/theta^2 + 1/theta) on ALL of {Re omega > theta},
    uniformly in Im omega. Model cocycle B(u) = u^2 (so C_R = 1)."""
    theta = mpf(12)
    bound = 4 * (1 / theta**2 + 1 / theta)
    for M in [mpf(0), mpf(10), mpf(10) ** 3, mpf(10) ** 6]:
        w0 = theta + 1j * M
        w, s = w0, mpc(0)
        for _ in range(20000):
            s += (2 / w) ** 2
            w = F(w)
        assert fabs(s) <= bound
        # decaying form (S1.2): C_R (7/|Im w0| + 4/theta^2), via the forward
        # drift constant c = prod(1 - |w_k-1|^-2) >= (theta-2)/(theta-1) = 10/11
        if M > 0:
            drift, w = mpf(1), w0
            for _ in range(2000):
                drift *= 1 - 1 / fabs(w - 1) ** 2
                w = F(w)
            assert drift >= mpf(10) / 11
            assert fabs(s) <= 7 / M + 4 / theta**2


# ----------------------------------------------------- S2/S3: the obstruction


def test_S_of_u_squared_vanishes_exactly():
    """S(u^2) = 0: E(u) = -2u is an entire solution of E o f - E = u^2.
    Exact partial-sum identity  sum_{-N}^{N} u_n^2 = 2(u_{-N} - u_{N+1})."""
    for w0 in [mpc(0, -3), mpc(0, 4), mpc(5, -2)]:
        N = 60
        ws = orbit(w0, N)
        tot = sum((2 / w) ** 2 for w in ws)
        # endpoints of the symmetric partial sum
        wf = w0
        for _ in range(N + 1):
            wf = F(wf)
        wb = w0
        for _ in range(N):
            wb = Finv(wb)
        assert fabs(tot - 2 * (2 / wb - 2 / wf)) < mpf(10) ** -40
        # and the identity forces S -> 0 as N -> infinity
        assert fabs(2 * (2 / wb - 2 / wf)) < mpf("0.2")


def test_S_of_higher_monomials_is_nonzero():
    """S(u^m) != 0 for m >= 3 (NUMERICAL): the formal solution diverges, so an
    entire cocycle need not be an analytic coboundary.  N-truncation floor for
    m >= 8 at N = 4000 is ~2^m/((m-1) N^(m-1)) < 1e-24, so the margin is huge."""
    for m in [8, 10, 12]:
        s = S_monomial(mpc(0, -4), m)
        assert fabs(s) > mpf(10) ** -7  # ~1e-5..1e-6
        floor = mpf(2) ** m / ((m - 1) * mpf(4000) ** (m - 1))
        assert fabs(s) > mpf(10) ** 6 * floor


def test_S_scales_like_exp_minus_two_pi_per_unit_height():
    """The Stokes scaling |S| ~ C e^{-2 pi |Im alpha|}: successive ratios in T
    approach e^{-2 pi} = 1.867e-3 from below."""
    vals = [fabs(S_monomial(mpc(0, -T), 10)) for T in [3, 4, 5, 6]]
    ratios = [vals[i + 1] / vals[i] for i in range(3)]
    assert all(r < exp(-2 * pi) for r in ratios)
    assert ratios[0] < ratios[1] < ratios[2]
    assert ratios[-1] > mpf("0.85") * exp(-2 * pi)


def test_S_is_f_invariant():
    """S(B) is f-invariant (it is Lambda^pm o alpha)."""
    w0 = mpc(0, -4)
    a = S_monomial(w0, 10)
    b = S_monomial(F(w0), 10)
    assert fabs(b - a) / fabs(a) < mpf(10) ** -25


def test_S_kills_analytic_coboundaries():
    """S3.1: ker S contains every E o f - E with E analytic, E(0) = 0.
    For E = u^j:  E o f - E = sum_{i>=1} C(j,i) (-1/2)^i u^{j+i}."""
    w0 = mpc(0, -4)
    for j in [7, 11]:
        tot = mpc(0)
        for i in range(1, 16):
            tot += binomial(j, i) * mpf("-0.5") ** i * S_monomial(w0, j + i)
        ref = fabs(S_monomial(w0, j + 1))
        assert fabs(tot) < mpf(10) ** -20 * ref / mpf(10) ** -6


def test_monomial_relation_S3_2():
    """S3.2 relation sum_i C(j,i)(-1/2)^i S(u^{j+i}) = 0, from E = u^j.
    Tested at j = 8, where every monomial involved has m >= 9 and the
    N-truncation floor is negligible (the j = 3 form, S(u^3) = S(u^4)/4, needs
    N ~ 6e4 to resolve and is checked in scratch/rc_stokes.py instead)."""
    w0 = mpc(0, -4)
    j = 8
    tot = mpc(0)
    for i in range(1, 16):
        tot += binomial(j, i) * mpf("-0.5") ** i * S_monomial(w0, j + i)
    # leading term is -j/2 * S(u^{j+1}); the relation must hold to the floor
    assert fabs(tot) < mpf(10) ** -20


# ------------------------------------------- S2.3: the Fatou cocycle B_0


def _B0(u):
    """B_0 = 1 - 1/(1-u/2) - ln(1-u/2) = h o f - h, the Fatou-correction cocycle
    (holomorphic on C \\ [2, oo), real on (-oo, 0], = -u^2/8 - u^3/12 - ...)."""
    from mpmath import log

    return 1 - 1 / (1 - u / 2) - log(1 - u / 2)


def _B0_accelerated(K=12):
    """Return G = B_0 - (h_K o f - h_K) = O(u^{K+2}) and the coefficients a_k.
    Subtracting an exact coboundary does not change S (S3.1) but makes the
    bi-infinite sum converge fast enough to see the answer (the naive N=4000
    sum returns 2.5e-4, which is pure truncation tail)."""
    b = {m: -mpf(2) ** -m + mpf(2) ** -m / m for m in range(2, K + 3)}
    a = {}
    for m in range(2, K + 3):
        t = sum(
            a[k] * binomial(k, m - k) * mpf("-0.5") ** (m - k)
            for k in a
            if k < m and m - k >= 1
        )
        a[m - 1] = (b[m] - t) / (binomial(m - 1, 1) * mpf("-0.5"))

    def hK(u):
        return sum(a[k] * u**k for k in range(1, K + 1))

    return (lambda u: _B0(u) - (hK(u - u * u / 2) - hK(u))), a


def test_fatou_cocycle_stokes_constant_is_nonzero():
    """S2.3 (theorem, numerically corroborated): S(B_0) != 0.  B_0 is analytic
    on a neighbourhood of {0} u (-oo,0] and real there, so S does not vanish on
    the ray-analytic class.  S(B_0) = 0 would make h converge, i.e. f (== the
    parabolic germ of z^2+1/4) analytically conjugate to its formal normal form."""
    G, a = _B0_accelerated()
    assert fabs(a[1] - mpf(1) / 4) < TOL  # alpha = 2/u + ln u + u/4 + u^2/12 ...
    assert fabs(a[2] - mpf(1) / 12) < TOL
    vals = {}
    for T in [3, 4, 5, 6]:
        got = []
        for N in [1000, 2000]:
            w0 = mpc(0, -T)
            tot = G(2 / w0)
            w = w0
            for _ in range(N):
                w = F(w)
                tot += G(2 / w)
            w = w0
            for _ in range(N):
                w = Finv(w)
                tot += G(2 / w)
            got.append(fabs(tot))
        assert fabs(got[0] - got[1]) < mpf(10) ** -20 * got[1]  # N-stable
        vals[T] = got[1]
    assert fabs(vals[4] / mpf("2.9869358e-8") - 1) < mpf("1e-6")
    ratios = [vals[T + 1] / vals[T] for T in [3, 4, 5]]
    assert all(r < exp(-2 * pi) for r in ratios)
    assert ratios[0] < ratios[1] < ratios[2]
    assert ratios[-1] > mpf("0.85") * exp(-2 * pi)


if __name__ == "__main__":
    import sys

    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    bad = 0
    for fn in fns:
        try:
            fn()
            print(f"PASS {fn.__name__}")
        except AssertionError as e:
            bad += 1
            print(f"FAIL {fn.__name__}: {e}")
    sys.exit(1 if bad else 0)
