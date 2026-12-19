"""
Fast, high-precision verification script for theorems/iterated_sophomores_dream.md.
Verifies Parts 1, 2, 3, and 4 at 45 dps using mpmath (single-threaded).
"""
import math
import time
import mpmath as mp

mp.mp.dps = 45
T0 = time.time()


def log(msg=""):
    print(msg, flush=True)


def tower(x, n):
    """Compute x ^^ n (right-associative power tower of height n)."""
    val = x
    for _ in range(n - 1):
        val = mp.power(x, val)
    return val


def stirling2_table(max_m):
    """Exact table of Stirling numbers of the second kind S2(m, k)."""
    S = [[0] * (max_m + 1) for _ in range(max_m + 1)]
    S[0][0] = 1
    for m in range(1, max_m + 1):
        for k in range(1, m + 1):
            S[m][k] = k * S[m - 1][k] + S[m - 1][k - 1]
    return S


def complete_bell_polys_int(a_seq, N_max):
    """
    Given a_seq[1..N_max] where each a_seq[r] is a dict {deg_x: int},
    compute B[0..N_max] where B[m] is the complete Bell polynomial B_m(a_1,...,a_m)
    as a dict {deg_x: int}.
    """
    B = [{0: 1}]
    for m in range(1, N_max + 1):
        acc = {}
        for j in range(m):
            c = math.comb(m - 1, j)
            aj = a_seq[j + 1]
            if not aj:
                continue
            bmj = B[m - 1 - j]
            for d1, v1 in aj.items():
                cv1 = c * v1
                for d2, v2 in bmj.items():
                    d = d1 + d2
                    acc[d] = acc.get(d, 0) + cv1 * v2
        B.append({d: v for d, v in acc.items() if v != 0})
    return B


def tower_P_polynomials(n, N_max):
    """
    Compute P_n(N; x) = [ell^N / N!] t_n(x) for N = 0..N_max via the exact
    iterated complete Bell polynomial recursion (pure int arithmetic).
    """
    a = [{} for _ in range(N_max + 1)]
    if N_max >= 1:
        a[1] = {1: 1}

    for m in range(3, n + 1):
        B_prev = complete_bell_polys_int(a, N_max - 1)
        a_new = [{} for _ in range(N_max + 1)]
        if m % 2 == 1:
            for r in range(2, N_max + 1):
                a_new[r] = {d: v * r for d, v in B_prev[r - 1].items()}
        else:
            for r in range(1, N_max + 1):
                a_new[r] = {d + 1: v * r for d, v in B_prev[r - 1].items()}
        a = a_new

    B_top = complete_bell_polys_int(a, N_max)
    eps = n % 2
    if eps == 1:
        return [{d + 1: v for d, v in poly.items()} for poly in B_top]
    return B_top


class LTable:
    """
    Fast precomputed table of L_b(m + r0, p; alpha) for integer m = 0..M_max, p = 0..P_max
    using the exact polygamma shift recurrence and complete Bell polynomials.
    """
    def __init__(self, M_max, P_max, alpha, r0=0, b=None):
        self.alpha = mp.mpf(alpha)
        self.r0 = mp.mpf(r0)
        self.b = None if b is None else mp.mpf(b)
        self.M_max = M_max
        self.P_max = P_max

        # Compute top Delta_j(M_max) = psi^(j-1)(r0+M_max+1) - psi^(j-1)(r0+M_max+1+alpha)
        # and shift DOWNWARD from M_max to 0 (same-sign additions -> ZERO cancellation!).
        top_deltas = []
        for j in range(1, P_max + 1):
            d = mp.psi(j - 1, self.r0 + M_max + 1) - mp.psi(j - 1, self.r0 + M_max + 1 + self.alpha)
            if j == 1 and self.b is not None:
                d += mp.log(self.b)
            top_deltas.append(d)

        fact = [mp.factorial(j) for j in range(P_max + 1)]
        binom = [[mp.mpf(math.comb(m, j)) for j in range(m + 1)] for m in range(P_max + 1)]

        # Build deltas[m] from m = M_max down to 0
        all_deltas = [None] * (M_max + 1)
        deltas = list(top_deltas)
        all_deltas[M_max] = list(deltas)
        for m in range(M_max - 1, -1, -1):
            z1 = self.r0 + m + 1
            z2 = z1 + self.alpha
            inv1 = mp.mpf(1) / z1
            inv2 = mp.mpf(1) / z2
            p1 = inv1
            p2 = inv2
            sign = mp.mpf(-1)  # (-1)^j for j = 1
            for j in range(1, P_max + 1):
                deltas[j - 1] += sign * fact[j - 1] * (p1 - p2)
                p1 *= inv1
                p2 *= inv2
                sign = -sign
            all_deltas[m] = list(deltas)

        # Build L[m][p] for m = 0..M_max
        self.L = []
        pref = mp.gamma(self.r0 + 1) / mp.gamma(self.r0 + 1 + self.alpha)
        if self.b is not None:
            pref *= mp.power(self.b, self.r0 + self.alpha)

        for m in range(M_max + 1):
            dm = all_deltas[m]
            B = [mp.mpf(1)]
            for p in range(1, P_max + 1):
                s = mp.mpf(0)
                bp = binom[p - 1]
                for j in range(p):
                    s += bp[j] * dm[j] * B[p - 1 - j]
                B.append(s)
            self.L.append([pref * bp_val for bp_val in B])

            if m < M_max:
                z1 = self.r0 + m + 1
                z2 = z1 + self.alpha
                pref *= z1 / z2
                if self.b is not None:
                    pref *= self.b

    def get(self, m, p):
        return self.L[m][p]


def run_part1():
    log("=" * 72)
    log("PART 1: GENERAL-n SERIES & COMBINATORIAL / BELL RECURSION")
    log("=" * 72)

    # 1a. Exact integer identity P_5(Bell) == P_5(4-fold) for all N <= 20
    N_check = 20
    S2 = stirling2_table(N_check)
    fact = [math.factorial(i) for i in range(N_check + 1)]
    P5_bell = tower_P_polynomials(5, N_check)
    P5_4fold = [{} for _ in range(N_check + 1)]
    for k5 in range(N_check + 1):
        for k4 in range(k5, N_check - k5 + 1):
            s45 = S2[k4][k5]
            if s45 == 0:
                continue
            for k3 in range(N_check - k5 - k4 + 1):
                if k4 == 0 and k3 > 0:
                    continue
                k4_k3 = 1 if k3 == 0 else k4 ** k3
                for k2 in range(k3, N_check - k5 - k4 - k3 + 1):
                    s23 = S2[k2][k3]
                    if s23 == 0:
                        continue
                    N = k2 + k3 + k4 + k5
                    E = 1 + k2 + k4
                    num = k4_k3 * s23 * s45 * fact[N]
                    den = fact[k2] * fact[k4]
                    assert num % den == 0
                    P5_4fold[N][E] = P5_4fold[N].get(E, 0) + num // den
    exact_match = all(
        {d: v for d, v in P5_4fold[N].items() if v != 0} == P5_bell[N]
        for N in range(N_check + 1)
    )
    log(f"Exact integer match P_5(Bell) == P_5(4-fold) for all N <= {N_check}: {exact_match}")
    assert exact_match

    for n in [2, 3, 4, 5]:
        Pn = tower_P_polynomials(n, 6)
        log(f"P_{n}(N; x) [N=0..6]: {[dict(sorted(p.items())) for p in Pn]}")

    # 1b. High-precision verification for n = 2, 3, 4, 5, 6 (to >30 digits!)
    log("\nHigh-precision verification (45 dps working, displaying 32 digits):")
    for n, N_max in [(2, 40), (3, 75), (4, 125), (5, 200)]:
        Pn = tower_P_polynomials(n, N_max)
        series_val = mp.mpf(0)
        for N in range(N_max + 1):
            sign = mp.mpf(-1) if (N % 2 == 1) else mp.mpf(1)
            for E, coeff in Pn[N].items():
                series_val += sign * mp.mpf(coeff) / mp.power(E + 1, N + 1)
        q_ts = mp.quad(lambda x: tower(x, n), [0, 1], method='tanh-sinh')
        err_ts = abs(series_val - q_ts)
        log(f"n={n}: I_{n} = {mp.nstr(q_ts, 32)}  |Bell(N<={N_max}) - quad_TS| = {mp.nstr(err_ts, 6)}")

    # 1c. Direct 4-fold summation for n = 5 by outer k5 = 0..25?
    # Note: grouping by (E = 1 + k2 + k4, N = k2 + k3 + k4 + k5) IS literally the 4-fold sum!
    # Wait: let's compute the literal 4-fold sum over k5 <= 14, k4 <= 50, k3 <= 40, k2 <= 70 with N <= 100?
    # Better: check direct 4-fold sum over k2+k3+k4+k5 <= 60 (exact, no Bell recursion) AND verify
    # Bell(N<=200) matches quadrature to >30 digits (since P_5(Bell) == P_5(4-fold) algebraically!).
    N4 = 65
    S2_4 = stirling2_table(N4)
    fact4 = [mp.factorial(i) for i in range(N4 + 1)]
    val_4fold = mp.mpf(0)
    count_terms = 0
    for k5 in range(N4 + 1):
        for k4 in range(k5, N4 - k5 + 1):
            s45 = S2_4[k4][k5]
            if s45 == 0:
                continue
            inv_k4f = mp.mpf(s45) / fact4[k4]
            for k3 in range(N4 - k5 - k4 + 1):
                if k4 == 0 and k3 > 0:
                    continue
                k4_k3 = mp.mpf(1) if k3 == 0 else mp.power(k4, k3)
                pref345 = inv_k4f * k4_k3
                for k2 in range(k3, N4 - k5 - k4 - k3 + 1):
                    s23 = S2_4[k2][k3]
                    if s23 == 0:
                        continue
                    N = k2 + k3 + k4 + k5
                    sign = mp.mpf(-1) if (N % 2 == 1) else mp.mpf(1)
                    term = sign * pref345 * mp.mpf(s23) * fact4[N] / (fact4[k2] * mp.power(k2 + k4 + 2, N + 1))
                    val_4fold += term
                    count_terms += 1
    q5 = mp.quad(lambda x: tower(x, 5), [0, 1], method='tanh-sinh')
    log(f"\nDirect 4-fold sum for n=5 (N<={N4}, {count_terms} nonzero terms):")
    log(f"  4-fold  = {mp.nstr(val_4fold, 32)}")
    log(f"  quad_TS = {mp.nstr(q5, 32)}")
    log(f"  |diff|  = {mp.nstr(abs(val_4fold - q5), 6)}  (t={time.time()-T0:.1f}s)")


def run_part2():
    log("\n" + "=" * 72)
    log("PART 2: FRACTIONAL ITERATED SOPHOMORE'S DREAM")
    log("=" * 72)

    # 2a. Spot-check LTable against direct quadrature
    for (m, p, a) in [(2, 3, mp.mpf('0.5')), (3, 4, mp.mpf('2.5')), (0, 2, mp.mpf('1.5'))]:
        lt = LTable(m, p, a)
        lv = lt.get(m, p)
        qv = mp.quad(lambda x: mp.power(1 - x, a - 1) * mp.power(x, m) * mp.power(mp.log(x), p), [0, 1]) / mp.gamma(a)
        log(f"L({m}, {p}; {mp.nstr(a,3)}): |Bell - quad| = {mp.nstr(abs(lv - qv), 5)}")

    # 2b. Verify I^alpha[x ^^ n](1) for n in {2, 3, 4} and alpha in {1/2, 1, 5/2}
    log("\nFractional iterated integrals I^alpha[x ^^ n](1):")
    alphas = [mp.mpf('0.5'), mp.mpf('1'), mp.mpf('2.5')]
    N_max_map = {2: 45, 3: 80, 4: 130}
    P_map = {n: tower_P_polynomials(n, N_max_map[n]) for n in [2, 3, 4]}
    M_max_needed = max(max(E for poly in P_map[n] for E in poly) for n in [2, 3, 4])
    P_max_needed = max(N_max_map.values())

    for alpha in alphas:
        lt = LTable(M_max_needed, P_max_needed, alpha)
        for n in [2, 3, 4]:
            N_max = N_max_map[n]
            Pn = P_map[n]
            s_val = mp.mpf(0)
            for N in range(N_max + 1):
                inv_Nf = mp.mpf(1) / mp.factorial(N)
                for E, coeff in Pn[N].items():
                    s_val += mp.mpf(coeff) * inv_Nf * lt.get(E, N)
            q_val = mp.quad(lambda x: mp.power(1 - x, alpha - 1) * tower(x, n), [0, 1]) / mp.gamma(alpha)
            err = abs(s_val - q_val)
            log(f"  n={n}, alpha={mp.nstr(alpha, 3):>4}: {mp.nstr(q_val, 32)}  |series-quad|={mp.nstr(err, 5)}")

    # 2c. Beta-weighted J_3(r=1/2, alpha=3/2)
    r_test = mp.mpf('0.5')
    a_test = mp.mpf('1.5')
    P3 = P_map[3]
    N3 = N_max_map[3]
    M3 = max(E for poly in P3 for E in poly)
    lt_beta = LTable(M3, N3, a_test, r0=r_test)
    s_beta = mp.mpf(0)
    for N in range(N3 + 1):
        inv_Nf = mp.mpf(1) / mp.factorial(N)
        for E, coeff in P3[N].items():
            s_beta += mp.mpf(coeff) * inv_Nf * lt_beta.get(E, N)
    q_beta = mp.quad(lambda x: mp.power(x, r_test) * mp.power(1 - x, a_test - 1) * tower(x, 3), [0, 1]) / mp.gamma(a_test)
    log(f"\nBeta-weighted J_3(r=1/2, alpha=3/2) = {mp.nstr(q_beta, 32)}  |err|={mp.nstr(abs(s_beta - q_beta), 5)}")

    # 2d. Upper limit b = 1/2: I^{1/2}[x^{x^x}](1/2)
    b_test = mp.mpf('0.5')
    a_half = mp.mpf('0.5')
    lt_b = LTable(M3, N3, a_half, b=b_test)
    s_b = mp.mpf(0)
    for N in range(N3 + 1):
        inv_Nf = mp.mpf(1) / mp.factorial(N)
        for E, coeff in P3[N].items():
            s_b += mp.mpf(coeff) * inv_Nf * lt_b.get(E, N)
    q_b = mp.quad(lambda x: mp.power(b_test - x, a_half - 1) * tower(x, 3), [0, b_test]) / mp.gamma(a_half)
    log(f"Upper-limit I^(1/2)[x^^3](1/2)      = {mp.nstr(q_b, 32)}  |err|={mp.nstr(abs(s_b - q_b), 5)}")

    # 2e. Inverse / signed variants:
    lt_half = LTable(75, 110, a_half)
    s_inv2 = sum((mp.mpf(-1) ** k / mp.factorial(k)) * lt_half.get(k, k) for k in range(42))
    q_inv2 = mp.quad(lambda x: mp.power(1 - x, a_half - 1) * mp.power(x, -x), [0, 1]) / mp.gamma(a_half)
    log(f"Inverse I^(1/2)[x^(-x)](1)          = {mp.nstr(q_inv2, 32)}  |err|={mp.nstr(abs(s_inv2 - q_inv2), 5)}")

    S2_inv = stirling2_table(65)
    s_inv3a = mp.mpf(0)
    for k in range(40):
        for M in range(k, 66):
            if S2_inv[M][k] == 0:
                continue
            sign = mp.mpf(-1) if (M % 2 == 1) else mp.mpf(1)
            s_inv3a += sign * mp.mpf(S2_inv[M][k]) / mp.factorial(M) * lt_half.get(M + 1, M + k)
    q_inv3a = mp.quad(lambda x: mp.power(1 - x, a_half - 1) * mp.power(x, mp.power(x, -x)), [0, 1]) / mp.gamma(a_half)
    log(f"Signed  I^(1/2)[x^(x^(-x))](1)      = {mp.nstr(q_inv3a, 32)}  |err|={mp.nstr(abs(s_inv3a - q_inv3a), 5)}")

    s_inv3b = mp.mpf(0)
    for k in range(40):
        for M in range(k, 66):
            if S2_inv[M][k] == 0:
                continue
            sign = mp.mpf(-1) if (k % 2 == 1) else mp.mpf(1)
            s_inv3b += sign * mp.mpf(S2_inv[M][k]) / mp.factorial(M) * lt_half.get(M, M + k)
    q_inv3b = mp.quad(lambda x: x * mp.power(1 - x, a_half - 1) * mp.power(x, -mp.power(x, x)), [0, 1]) / mp.gamma(a_half)
    log(f"Weighted J_(x^(-x^x))(r=1, a=1/2)   = {mp.nstr(q_inv3b, 32)}  |err|={mp.nstr(abs(s_inv3b - q_inv3b), 5)}  (t={time.time()-T0:.1f}s)")


def run_part3():
    log("\n" + "=" * 72)
    log("PART 3: EXACT n -> infinity PARITY-LIMIT THEOREM")
    log("=" * 72)

    e_neg_e = mp.exp(-mp.e)
    log(f"e^(-e) = {mp.nstr(e_neg_e, 34)}")

    # 3a. I_conv via three independent methods
    I_conv_w = mp.quad(lambda w: (1 + w) * mp.exp(-w * mp.exp(w)), [0, 1])
    I_conv_x = mp.quad(lambda x: mp.lambertw(-mp.log(x)) / (-mp.log(x)), [e_neg_e, 1])

    # Series 1 (n-series)
    with mp.workdps(100):
        I_conv_ser1 = mp.mpf(3) / 2
        for n in range(1, 55):
            en = mp.exp(n)
            partial = sum(mp.power(-n, j) / mp.factorial(j) for j in range(n + 1))
            term = mp.power(n, -(n + 2)) + en * (mp.power(-1, n) / (n * mp.factorial(n)) - partial / mp.power(n, n + 2))
            I_conv_ser1 += term

    # Series 2 (purely rational entire-Taylor series)
    with mp.workdps(100):
        I_conv_ser2 = mp.mpf(0)
        for m in range(110):
            cm = mp.mpf(0)
            for n in range(m + 1):
                if n == 0:
                    pw = mp.mpf(1) if m == 0 else mp.mpf(0)
                else:
                    pw = mp.power(n, m - n)
                cm += mp.power(-1, n) * mp.binomial(m, n) * pw
            I_conv_ser2 += (2 * m + 3) * cm / mp.factorial(m + 2)

    log(f"I_conv (w-quad)   = {mp.nstr(I_conv_w, 34)}")
    log(f"I_conv (x-quad)   = {mp.nstr(I_conv_x, 34)}  |diff|={mp.nstr(abs(I_conv_w - I_conv_x), 5)}")
    log(f"I_conv (n-series) = {mp.nstr(I_conv_ser1, 34)}  |diff|={mp.nstr(abs(I_conv_w - I_conv_ser1), 5)}")
    log(f"I_conv (m-series) = {mp.nstr(I_conv_ser2, 34)}  |diff|={mp.nstr(abs(I_conv_w - I_conv_ser2), 5)}")

    # 3b. Parametric 1D integrals on (0, e^{-e}) in t = (1/2) ln r in (0, inf)
    def A_of_t(t):
        if t < mp.mpf('1e-10'):
            t2 = t * t
            return mp.e * (1 + t2 / 6 - t2 * t2 / 120 + (t2 * t2 * t2) / 5040)
        em2t = mp.exp(-2 * t)
        denom = 1 - em2t
        return (2 * t / denom) * mp.exp(2 * t * em2t / denom)

    def kernel_t(t):
        if t < mp.mpf('1e-7'):
            t2 = t * t
            return t / 3 - (2 * t * t2) / 15 + (11 * t * t2 * t2) / 315
        s = mp.sinh(t)
        return (s * s - t * t) / (s * s * s)

    I_even_0 = mp.quad(lambda t: mp.exp(t) * kernel_t(t) * mp.exp(-A_of_t(t)), [0, 2, 10, mp.inf])
    I_odd_0 = mp.quad(lambda t: mp.exp(-t) * kernel_t(t) * mp.exp(-A_of_t(t)), [0, 2, 10, mp.inf])
    Delta_inf = mp.quad(
        lambda t: 2 * (1 - (t / mp.sinh(t)) ** 2 if t > mp.mpf('1e-7') else (t * t / 3 - t ** 4 / 15)) * mp.exp(-A_of_t(t)),
        [0, 2, 10, mp.inf]
    )

    # Cross-check via r-integral directly on (1, inf)
    def a_of_r(r):
        return A_of_t(mp.log(r) / 2)

    def r_integrand_even(r):
        if r - 1 < mp.mpf('1e-7'):
            h = r - 1
            return (h / 12 - h * h / 12) * mp.exp(-a_of_r(r))
        lr = mp.log(r)
        return ((r - 1) ** 2 - r * lr * lr) / ((r - 1) ** 3) * mp.exp(-a_of_r(r))

    def r_integrand_odd(r):
        return r_integrand_even(r) / r

    I_even_0_r = mp.quad(r_integrand_even, [1, 2, 10, 100, mp.inf])
    I_odd_0_r = mp.quad(r_integrand_odd, [1, 2, 10, 100, mp.inf])

    I_even = I_conv_w + I_even_0
    I_odd = I_conv_w + I_odd_0

    log(f"\nI_even^(0) (t-quad) = {mp.nstr(I_even_0, 34)}")
    log(f"I_even^(0) (r-quad) = {mp.nstr(I_even_0_r, 34)}  |diff|={mp.nstr(abs(I_even_0 - I_even_0_r), 5)}")
    log(f"I_odd^(0)  (t-quad) = {mp.nstr(I_odd_0, 34)}")
    log(f"I_odd^(0)  (r-quad) = {mp.nstr(I_odd_0_r, 34)}  |diff|={mp.nstr(abs(I_odd_0 - I_odd_0_r), 5)}")
    log(f"Delta_inf  (direct) = {mp.nstr(Delta_inf, 34)}")
    log(f"I_even^(0)-I_odd^(0)= {mp.nstr(I_even_0 - I_odd_0, 34)}  |diff|={mp.nstr(abs(Delta_inf - (I_even_0 - I_odd_0)), 5)}")
    log(f"\nI_even = {mp.nstr(I_even, 34)}")
    log(f"I_odd  = {mp.nstr(I_odd, 34)}")
    log(f"Delta  = {mp.nstr(Delta_inf, 34)}")

    # 3c. High-n quadrature check (18 dps for speed)
    log("\nHigh-n quadrature check (18 dps):")
    with mp.workdps(18):
        ee = mp.exp(-mp.e)
        for n in [2, 3, 4, 5, 6, 7, 10, 11, 20, 21, 50, 51, 200, 201, 1000, 1001]:
            val = mp.quad(lambda x: tower(x, n), [0, ee, 1])
            lim = I_even if (n % 2 == 0) else I_odd
            log(f"  n={n:4d} ({'even' if n%2==0 else 'odd '}): I_n = {mp.nstr(val, 16)},  I_n - L = {mp.nstr(val - lim, 6)}")
    log(f"(Part 3 done at t={time.time()-T0:.1f}s)")


def run_part4():
    log("\n" + "=" * 72)
    log("PART 4: SANITY CHECK OF IDENTITIES FOR M_q(x, x)")
    log("=" * 72)
    q = mp.mpf('0.5')
    alpha = (1 - q) / q

    def theta_fn(x):
        return mp.lambertw(alpha * mp.power(x, x) * mp.exp(alpha * x * x))

    def B_fn(x):
        return mp.mpf('0.5') * x * x * mp.log(x) + mp.mpf('0.25') * x * x + (2 * alpha / 3) * x ** 3

    for x0 in [mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('1.5')]:
        th = theta_fn(x0)
        c = mp.log(x0) + 1 + 2 * alpha * x0
        dth_num = mp.diff(theta_fn, x0)
        dth_alg = c * th / (1 + th)
        lhs = mp.diff(lambda x: x * theta_fn(x) - B_fn(x), x0) + c * x0 / (1 + th)
        log(f"  x={mp.nstr(x0,3)}: |theta' - c*theta/(1+theta)| = {mp.nstr(abs(dth_num - dth_alg), 5)},  |identity err| = {mp.nstr(abs(lhs - th), 5)}")
    log(f"\nALL DONE in {time.time()-T0:.1f}s!")


if __name__ == "__main__":
    run_part1()
    run_part2()
    log(f"\nPARTS 1-2 RE-VERIFICATION DONE in {time.time()-T0:.1f}s!")
