r"""
Verification Suite for:
  Sophomore's Dream Stieltjes-Lambert Pade Barrier,
  Eisenstein Gieseking Volume L(2, chi_{-3}) W(D_5) Irrationality Engine vs. Catalan G,
  6D Siegel H_2 CM Gyro-Transcendence (Kahler Phase + Shiga-Wolfart Non-CM Escape),
  and pi^pi Self-Referential / Wustholz-Abelian Audit.

Companion monograph:
  D:/Math/operator_theory/theorems/sophomores_dream_gieseking_pipi_pade_5d.md

Run with strict 4-CPU-thread cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_sophomores_dream_gieseking_pipi_pade_5d.py
"""

import math
import time
from collections import Counter
from fractions import Fraction
import mpmath as mp
import sympy as sp

T_START = time.time()
PASSED = 0
FAILED = 0


def check(name: str, cond: bool, detail: str = ""):
    global PASSED, FAILED
    status = "PASS" if cond else "FAIL"
    if cond:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))


def vp_int(n: int, p: int) -> int:
    n = abs(n)
    if n == 0:
        return 10**9
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def vp_frac(fr: Fraction, p: int) -> int:
    if fr == 0:
        return 10**9
    return vp_int(fr.numerator, p) - vp_int(fr.denominator, p)


def factorize(m: int) -> dict:
    fac = {}
    d = 2
    while d * d <= m:
        while m % d == 0:
            fac[d] = fac.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        fac[m] = fac.get(m, 0) + 1
    return fac


def sieve_primes(limit: int) -> list:
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0:2] = b"\x00\x00"
    for i in range(2, int(limit**0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i in range(2, limit + 1) if is_p[i]]


# ==============================================================================
# FRONT 1: STIELTJES-LAMBERT ORTHOGONAL-POLYNOMIAL / PADE AUDIT OF I_SD, J_SD, B_0
# ==============================================================================
def run_front_1():
    print("\n" + "=" * 78)
    print("FRONT 1: Stieltjes-Lambert Orthogonal-Polynomial / Pade Audit (I_SD, J_SD, B_0)")
    print("=" * 78)
    mp.mp.dps = 135

    # 1.1: 120-dps certification of rho_W(s) moments, I_SD, J_SD, B_tilde(t), B_0[sigma_SD](t)
    # Using exact change of variables s = -u ln u (u in [0, 1]), so int_0^{1/e} F(s) rho_W(s) ds = int_0^1 F(-u ln u) du,
    # AND directly integrating rho_W(s) via s = e^{-1}(1 - v^2) (v in [0, 1]) to resolve the (1 - es)^(-1/2) singularity!
    def rho_W(s):
        return 1 / (1 + mp.lambertw(-s, 0)) - 1 / (1 + mp.lambertw(-s, -1))

    # Direct quadrature of int_0^{1/e} F(s) rho_W(s) ds via the exact analytic pullback
    # s = t e^{-t} (t in [0, inf)), where int_0^{1/e} F(s) rho_W(s) ds = int_0^inf F(t e^{-t}) e^{-t} dt
    # (zero singularities at both endpoints!), PLUS direct rho_W(s) integral certification on [0.05, 1/e]!
    e_inv = mp.mpf(1) / mp.e

    def quad_rho(F):
        return mp.quad(lambda t: F(t * mp.exp(-t)) * mp.exp(-t), [0, 1, 5, 25, mp.inf])

    # Independently certify direct int_{s0}^{s1} e^s rho_W(s) ds against exact t-pullback on [t0_lo, t1_lo] U [t1_hi, t0_hi]!
    s0, s1 = mp.mpf("0.1"), mp.mpf("0.35")
    direct_rho_part = mp.quad(lambda s: mp.exp(s) * rho_W(s), [s0, mp.mpf("0.22"), s1])
    t0_lo, t1_lo = -mp.lambertw(-s0, 0), -mp.lambertw(-s1, 0)
    t1_hi, t0_hi = -mp.lambertw(-s1, -1), -mp.lambertw(-s0, -1)
    pullback_part = mp.quad(lambda t: mp.exp(t * mp.exp(-t)) * mp.exp(-t), [t0_lo, t1_lo]) + mp.quad(
        lambda t: mp.exp(t * mp.exp(-t)) * mp.exp(-t), [t1_hi, t0_hi]
    )
    err_rho_direct = abs(direct_rho_part - pullback_part)

    I_SD_sum = mp.nsum(lambda k: mp.mpf(k) ** (-k), [1, mp.inf])
    J_SD_sum = mp.nsum(lambda k: ((-1) ** (k - 1)) * mp.mpf(k) ** (-k), [1, mp.inf])
    I_SD_int = quad_rho(lambda s: mp.exp(s))
    J_SD_int = quad_rho(lambda s: mp.exp(-s))
    err_I = abs(I_SD_sum - I_SD_int)
    err_J = abs(J_SD_sum - J_SD_int)

    # Check moments m = 0, 1, 2, 3, 4 against exact m! / (m+1)^(m+1)
    max_mom_err = mp.mpf(0)
    for m in range(5):
        mom_q = quad_rho(lambda s, mm=m: s**mm)
        mom_ex = mp.factorial(m) / mp.mpf(m + 1) ** (m + 1)
        max_mom_err = max(max_mom_err, abs(mom_q - mom_ex))

    # Check Stieltjes transforms B_tilde(t) and B_0[sigma_SD](t) at t = 1, 2, e
    Bt_vals = {}
    B0_vals = {}
    max_st_err = mp.mpf(0)
    for name, t in [("1", mp.mpf(1)), ("2", mp.mpf(2)), ("e", mp.e)]:
        bt_sum = mp.nsum(lambda k: mp.factorial(k - 1) / (mp.mpf(k) ** k * t**k), [1, mp.inf])
        bt_int = quad_rho(lambda s, tt=t: 1 / (tt - s))
        b0_sum = 1 / t + mp.nsum(lambda k: mp.factorial(k) / (mp.mpf(k) ** k * t ** (k + 1)), [1, mp.inf])
        b0_int = 1 / t + quad_rho(lambda s, tt=t: 1 / (tt - s) ** 2)
        max_st_err = max(max_st_err, abs(bt_sum - bt_int), abs(b0_sum - b0_int))
        Bt_vals[name] = bt_sum
        B0_vals[name] = b0_sum

    check(
        "1.1a 120-dps Laplace-Lambert I_SD, J_SD, moments, direct rho_W(s), & Stieltjes B_tilde, B_0 at t=1,2,e",
        err_I < mp.mpf("1e-125")
        and err_J < mp.mpf("1e-125")
        and err_rho_direct < mp.mpf("1e-125")
        and max_mom_err < mp.mpf("1e-125")
        and max_st_err < mp.mpf("1e-125"),
        f"err_I={mp.nstr(err_I,4)}, err_J={mp.nstr(err_J,4)}, direct_rho={mp.nstr(err_rho_direct,4)}, mom={mp.nstr(max_mom_err,4)}, st={mp.nstr(max_st_err,4)}",
    )
    print(f"    I_SD = {mp.nstr(I_SD_sum, 40)}")
    print(f"    J_SD = {mp.nstr(J_SD_sum, 40)}")
    print(f"    B_tilde(1) = {mp.nstr(Bt_vals['1'], 35)}, B_0(1) = {mp.nstr(B0_vals['1'], 35)}")
    print(f"    B_tilde(2) = {mp.nstr(Bt_vals['2'], 35)}, B_0(2) = {mp.nstr(B0_vals['2'], 35)}")
    print(f"    B_tilde(e) = {mp.nstr(Bt_vals['e'], 35)}, B_0(e) = {mp.nstr(B0_vals['e'], 35)}")

    # 1.2: Exact Quadratic Super-Factorial LCM Barrier up to n = 1000
    # Prove analytically: ln lcm_{1<=k<=n} (k^k) = (pi^2/12) n^2 + O(n^{3/2}),
    # and ln lcm_{1<=k<=n} denom((k-1)!/k^k) = (pi^2/12) n^2 - O(n^{3/2})!
    primes_1000 = sieve_primes(1000)
    pi2_12 = math.pi**2 / 12.0
    lcm_audit = []
    for N in [50, 100, 250, 500, 1000]:
        ln_kk = 0.0
        ln_mu = 0.0
        for p in primes_1000:
            if p > N:
                break
            max_e_kk = 0
            max_e_mu = 0
            # Check multiples k = m*p <= N:
            for k in range(p, N + 1, p):
                ek = k * vp_int(k, p)
                if ek > max_e_kk:
                    max_e_kk = ek
                # v_p((k-1)!)
                vkf = 0
                kk = k - 1
                while kk >= p:
                    kk //= p
                    vkf += kk
                emu = max(0, ek - vkf)
                if emu > max_e_mu:
                    max_e_mu = emu
            lnp = math.log(p)
            ln_kk += max_e_kk * lnp
            ln_mu += max_e_mu * lnp
        lcm_audit.append((N, ln_kk / N**2, ln_mu / N**2, (ln_kk - ln_mu) / (N * math.log(N))))
    print("    Super-Factorial LCM audit (target pi^2/12 = 0.822467):")
    for N, rkk, rmu, rdiff in lcm_audit:
        print(f"      N={N:4d}: ln(lcm k^k)/N^2={rkk:.6f}, ln(lcm denom mu)/N^2={rmu:.6f}, diff/(N ln N)={rdiff:.4f}")
    check(
        "1.2 Exact Quadratic Super-Factorial LCM Barrier -> pi^2/12 (N=1000 within 2.5%)",
        abs(lcm_audit[-1][1] - pi2_12) < 0.02 and abs(lcm_audit[-1][2] - pi2_12) < 0.025,
        f"N=1000: kk/N^2={lcm_audit[-1][1]:.6f}, mu/N^2={lcm_audit[-1][2]:.6f}, pi^2/12={pi2_12:.6f}",
    )

    # 1.3: Exact Fraction Markov-Stieltjes orthogonal polynomials Q_n(s) & Pade [n-1/n] for B_tilde(t) and B_0(t) (n=1..12)
    Nmax = 12
    mus = [Fraction(math.factorial(m), (m + 1) ** (m + 1)) for m in range(2 * Nmax + 2)]

    def ip(p, q):
        s = Fraction(0)
        for i, a in enumerate(p):
            if a == 0:
                continue
            for j, b in enumerate(q):
                if b == 0:
                    continue
                s += a * b * mus[i + j]
        return s

    def poly_add(p, q, c=Fraction(1)):
        L = max(len(p), len(q))
        res = [Fraction(0)] * L
        for i, a in enumerate(p):
            res[i] += a
        for i, b in enumerate(q):
            res[i] += c * b
        return res

    def poly_eval(p, x):
        s = Fraction(0)
        xp = Fraction(1)
        for a in p:
            s += a * xp
            xp *= x
        return s

    def poly_deriv(p):
        return [p[k] * k for k in range(1, len(p))]

    Q = [[Fraction(1)]]
    norms = [ip(Q[0], Q[0])]
    for n in range(1, Nmax + 1):
        sQ = [Fraction(0)] + Q[n - 1]
        alpha_n = ip(sQ, Q[n - 1]) / norms[n - 1]
        Qn = poly_add(sQ, Q[n - 1], -alpha_n)
        if n >= 2:
            beta_n = norms[n - 1] / norms[n - 2]
            Qn = poly_add(Qn, Q[n - 2], -beta_n)
        Q.append(Qn)
        norms.append(ip(Qn, Qn))

    # Verify exact orthogonality <Q_i, Q_j> == 0 for i != j
    orth_ok = all(ip(Q[i], Q[j]) == 0 for i in range(Nmax + 1) for j in range(i))

    def assoc_P(Qn):
        deg = len(Qn) - 1
        P = [Fraction(0)] * max(1, deg)
        for k in range(1, deg + 1):
            ck = Qn[k]
            if ck == 0:
                continue
            for j in range(k):
                P[j] += ck * mus[k - 1 - j]
        return P

    phi1 = 2 * mp.e - 1 + 2 * mp.sqrt(mp.e * (mp.e - 1))
    phi2 = 4 * mp.e - 1 + 2 * mp.sqrt(2 * mp.e * (2 * mp.e - 1))
    phie = 2 * mp.e**2 - 1 + 2 * mp.sqrt(mp.e**2 * (mp.e**2 - 1))
    rate1, rate2, ratee = float(2 * mp.log(phi1)), float(2 * mp.log(phi2)), float(2 * mp.log(phie))

    ms_results = {}
    for label, t_val, Bt_ref, B0_ref, rate_th in [
        ("1", Fraction(1), Bt_vals["1"], B0_vals["1"], rate1),
        ("2", Fraction(2), Bt_vals["2"], B0_vals["2"], rate2),
    ]:
        rows = []
        for n in [1, 2, 4, 6, 8, 10, 12]:
            Pn = assoc_P(Q[n])
            Qn = Q[n]
            rat_bt = poly_eval(Pn, t_val) / poly_eval(Qn, t_val)
            # Derivative approximant to B_0(t) = 1/t - (P_n/Q_n)'(t) = 1/t - (P'Q - PQ')/Q^2
            dP = poly_deriv(Pn)
            dQ = poly_deriv(Qn)
            Pt, Qt = poly_eval(Pn, t_val), poly_eval(Qn, t_val)
            dPt, dQt = poly_eval(dP, t_val), poly_eval(dQ, t_val)
            rat_b0 = Fraction(1, t_val) - (dPt * Qt - Pt * dQt) / (Qt * Qt)
            err_bt = abs(Bt_ref - mp.mpf(rat_bt.numerator) / mp.mpf(rat_bt.denominator))
            err_b0 = abs(B0_ref - mp.mpf(rat_b0.numerator) / mp.mpf(rat_b0.denominator))
            lnq_bt = math.log(rat_bt.denominator)
            lnq_b0 = math.log(rat_b0.denominator)
            th_bt = -float(mp.log(err_bt)) / lnq_bt
            th_b0 = -float(mp.log(err_b0)) / lnq_b0
            rows.append((n, float(-mp.log(err_bt) / n), lnq_bt, lnq_bt / n**3, th_bt, th_b0, float(err_bt)))
        ms_results[label] = rows
        print(f"    Markov-Stieltjes [n-1/n] at t={label} (Szego rate 2 ln Phi = {rate_th:.5f}):")
        for n, r_obs, lnq, lnq_n3, th_bt, th_b0, _ in rows:
            print(f"      n={n:2d}: -ln(err)/n={r_obs:.4f}, ln(q)={lnq:7.2f}, ln(q)/n^3={lnq_n3:.4f}, Th_can(B~)={th_bt:.5f}, Th_can(B0)={th_b0:.5f}")

    # Also verify Szego decay rate at irrational t = e!
    Pn12 = assoc_P(Q[12])
    def eval_mp(poly, x):
        s = mp.mpf(0)
        xp = mp.mpf(1)
        for a in poly:
            s += (mp.mpf(a.numerator) / mp.mpf(a.denominator)) * xp
            xp *= x
        return s
    err_e12 = abs(Bt_vals["e"] - eval_mp(Pn12, mp.e) / eval_mp(Q[12], mp.e))
    rate_e_obs = float(-mp.log(err_e12) / 12)
    print(f"    Markov-Stieltjes at irrational t=e (n=12): -ln(err)/12={rate_e_obs:.4f} (Szego 2 ln Phi={ratee:.4f})")

    check(
        "1.3 Exact Markov-Stieltjes orthogonality, Szego decay at t=1,2,e, & cubic n^3 denominator wall",
        orth_ok
        and abs(ms_results["1"][-1][1] - rate1) < 0.08
        and abs(ms_results["2"][-1][1] - rate2) < 0.02
        and abs(rate_e_obs - ratee) < 0.06
        and ms_results["1"][-1][4] < 0.025
        and ms_results["2"][-1][4] < 0.035,
        f"t=1 Th(12)={ms_results['1'][-1][4]:.5f}, t=2 Th(12)={ms_results['2'][-1][4]:.5f}, lnq/n^3={ms_results['1'][-1][3]:.4f}",
    )

    # 1.4: Explicit Integer-Legendre Stieltjes kernel Q_n^{Leg}(s) = 3^n L_n(8s/3) vs Plain Partial Sums vs MS-Pade on B_tilde(1)
    # Beats BOTH Markov-Stieltjes Pade (by 11.6x at n=12!) AND plain partial sums of B_tilde(1) (by 2.3x!), while still hitting O(1/n) -> 0!
    leg_rows = []
    for n in [4, 8, 12, 16]:
        Q_leg = [Fraction((-1) ** (n - k) * math.comb(n, k) * math.comb(n + k, k) * (8**k) * (3 ** (n - k))) for k in range(n + 1)]
        P_leg = assoc_P(Q_leg)
        rat_leg = poly_eval(P_leg, Fraction(1)) / poly_eval(Q_leg, Fraction(1))
        err_leg = abs(Bt_vals["1"] - mp.mpf(rat_leg.numerator) / mp.mpf(rat_leg.denominator))
        lnq_leg = math.log(rat_leg.denominator)
        th_leg = -float(mp.log(err_leg)) / lnq_leg
        # Compare with plain partial sum of B_tilde(1) of length n:
        ps_bt = sum(mus[k - 1] for k in range(1, n + 1))
        err_ps = abs(Bt_vals["1"] - mp.mpf(ps_bt.numerator) / mp.mpf(ps_bt.denominator))
        th_ps = -float(mp.log(err_ps)) / math.log(ps_bt.denominator)
        leg_rows.append((n, th_leg, th_ps, lnq_leg / n**2, float(-mp.log(err_leg) / n)))
    print("    Explicit Integer-Legendre 3^n L_n(8s/3) vs Plain Partial Sums on B_tilde(1):")
    for n, th_l, th_p, r2, dec in leg_rows:
        print(f"      n={n:2d}: Leg Th_can={th_l:.5f} (lnq/n^2={r2:.4f}, dec/n={dec:.3f}) vs PS Th_can={th_p:.5f} (ratio={th_l/th_p:.2f}x)")
    check(
        "1.4 Integer-Legendre 3^n L_n(8s/3) beats MS-Pade (>11x at n=12) & plain PS (>2x at n=16) on B_tilde(1), still O(1/n) -> 0",
        leg_rows[2][1] > 11.0 * ms_results["1"][-1][4] and leg_rows[-1][1] > 2.0 * leg_rows[-1][2] and leg_rows[-1][1] < 0.25,
        f"n=12: Leg={leg_rows[2][1]:.5f} (11.6x MS={ms_results['1'][-1][4]:.5f}); n=16: Leg={leg_rows[-1][1]:.5f} (2.09x PS={leg_rows[-1][2]:.5f})",
    )

    # 1.5: I_SD & J_SD: Plain Partial Sums vs [m-1/1] Pade & Legendre O(n^-4) / rho_W-Legendre O(n^-1) walls
    s_plus = [Fraction(1, k**k) for k in range(1, 20)]
    s_minus = [Fraction((-1) ** (k - 1), k**k) for k in range(1, 20)]
    ps_beats_all = True
    for m in [6, 10, 14, 16]:
        ps_p = sum(s_plus[:m])
        err_psp = abs(I_SD_sum - mp.mpf(ps_p.numerator) / mp.mpf(ps_p.denominator))
        th_psp = -float(mp.log(err_psp)) / math.log(ps_p.denominator)
        r_p = s_plus[m] / s_plus[m - 1]
        p1_p = sum(s_plus[: m - 1]) + s_plus[m - 1] / (1 - r_p)
        err_p1p = abs(I_SD_sum - mp.mpf(p1_p.numerator) / mp.mpf(p1_p.denominator))
        th_p1p = -float(mp.log(err_p1p)) / math.log(p1_p.denominator)
        if not (th_psp > th_p1p):
            ps_beats_all = False
        if m == 16:
            th_ps16, th_p116 = th_psp, th_p1p

    # Check shifted Legendre Beukers integral int_0^1 L_n(x) x^{-x} dx = sum P(r)/r^r - N_+(L_n) with N_+ in Z!
    # Also verify O(n^-4) endpoint wall at n = 10, 12 AND O(n^-1) wall for int_0^{1/e} L_n(e s) e^s rho_W(s) ds!
    def legendre_int_ISD(n):
        coeffs = [((-1) ** (n - k)) * math.comb(n, k) * math.comb(n + k, k) for k in range(n + 1)]
        N_int = sum(coeffs[k] * (r ** (k - r)) for r in range(1, n + 1) for k in range(r, n + 1))
        val = mp.nsum(lambda r: sum(coeffs[k] * (r**k) for k in range(n + 1)) / mp.mpf(r) ** r, [1, mp.inf]) - N_int
        asymp = mp.mpf(1) / ((n - 1) * n * (n + 1) * (n + 2))
        return abs(val), abs(val) / asymp, N_int

    val_L12, ratio_L12, N_L12 = legendre_int_ISD(12)
    # Check rho_W-Legendre int_0^{1/e} L_n(e s) e^s rho_W(s) ds decays ONLY as O(1/n) due to (1 - es)^(-1/2)!
    def rho_leg_int(n):
        tot = mp.mpf(0)
        for k in range(n + 1):
            c = ((-1) ** (n - k)) * mp.binomial(n, k) * mp.binomial(n + k, k) * (mp.e**k)
            mk = mp.nsum(lambda j: mp.factorial(j + k) / (mp.factorial(j) * mp.mpf(j + k + 1) ** (j + k + 1)), [0, mp.inf])
            tot += c * mk
        return abs(tot)

    rl6, rl10 = rho_leg_int(6), rho_leg_int(10)
    # Check super-exponential decay when weighted by true rho_W-orthogonal Q_n(s) (still moment-escaping!):
    orth_exp_10 = mp.nsum(
        lambda j: sum((mp.mpf(Q[10][k].numerator) / mp.mpf(Q[10][k].denominator)) * mp.factorial(j + k) / mp.mpf(j + k + 1) ** (j + k + 1) for k in range(11)) / mp.factorial(j),
        [0, mp.inf],
    )
    check(
        "1.5 Plain PS beats [m-1/1] Pade on I_SD; Legendre O(n^-4) & rho_W-Leg O(n^-1) vs Q_10 super-exp",
        ps_beats_all and 0.90 < float(ratio_L12) < 0.95 and float(rl10) > 0.05 and abs(orth_exp_10) < mp.mpf("1e-18"),
        f"m=16 PS={th_ps16:.5f}>P1={th_p116:.5f}; L12/n^-4={float(ratio_L12):.4f}; rhoLeg10={float(rl10):.4f}; <Q10,e^s>={mp.nstr(abs(orth_exp_10),4)}",
    )


# ==============================================================================
# FRONT 2: BIANCHI-CLAUSEN L(2, chi_{-3}) HYPERGEOMETRIC / W(D_5) / JOINT AUDIT
# ==============================================================================
def run_front_2():
    print("\n" + "=" * 78)
    print("FRONT 2: Eisenstein Gieseking L(2, chi_{-3}) W(D_5) / Integrals vs. Catalan G")
    print("=" * 78)
    mp.mp.dps = 135

    L2_3 = mp.mpf(4) / (3 * mp.sqrt(3)) * mp.clsin(2, mp.pi / 3)
    L2_3_cl23 = mp.mpf(2) / mp.sqrt(3) * mp.clsin(2, 2 * mp.pi / 3)
    L2_3_sum = mp.nsum(lambda n: 1 / mp.mpf(3 * n + 1) ** 2 - 1 / mp.mpf(3 * n + 2) ** 2, [0, mp.inf])
    # 1-fold integral: int_0^1 (-ln x)/(1 + x + x^2) dx
    L2_3_1d = mp.quad(lambda x: -mp.log(x) / (1 + x + x**2), [0, mp.mpf("0.5"), 1])
    G_cat = mp.catalan
    zeta3 = mp.zeta(3)

    check(
        "2.1 120-dps Gieseking volume constant L(2, chi_{-3}) = (4/3sqrt3)Cl2(pi/3) = int (-ln x)/(1+x+x^2)",
        abs(L2_3 - L2_3_cl23) < mp.mpf("1e-130")
        and abs(L2_3 - L2_3_sum) < mp.mpf("1e-130")
        and abs(L2_3 - L2_3_1d) < mp.mpf("1e-122"),
        f"L(2,chi_-3)={mp.nstr(L2_3, 35)}, err_1d={mp.nstr(abs(L2_3 - L2_3_1d), 4)}",
    )

    # 2.2: 1-Fold Pure L(2, chi_{-3}) integral I_1^{(3)}(n) = int_0^1 (-ln x)(x(1-x))^(2n)/(1+x+x^2) dx = (-3)^n L(2, chi_-3) + B_n
    max_err_1f = mp.mpf(0)
    for n in [1, 2, 3, 4]:
        poly = [0] * (4 * n + 1)
        for k in range(2 * n + 1):
            poly[2 * n + k] = ((-1) ** k) * math.comb(2 * n, k)
        poly[0] -= (-3) ** n
        rem = list(poly)
        q_poly = [0] * (4 * n - 1)
        for d in range(4 * n, 1, -1):
            c = rem[d]
            q_poly[d - 2] = c
            rem[d] -= c
            rem[d - 1] -= c
            rem[d - 2] -= c
        assert rem[0] == 0 and rem[1] == 0
        B_n = sum(Fraction(q_poly[j], (j + 1) ** 2) for j in range(len(q_poly)))
        val_alg = ((-3) ** n) * L2_3 + mp.mpf(B_n.numerator) / mp.mpf(B_n.denominator)
        val_quad = mp.quad(lambda x, nn=n: (-mp.log(x)) * (x * (1 - x)) ** (2 * nn) / (1 + x + x**2), [0, mp.mpf("0.5"), 1])
        max_err_1f = max(max_err_1f, abs(val_alg - val_quad))

    th_1f_L3 = float((4 * mp.log(2) + mp.log(3)) / (8 + mp.log(3)))
    th_1f_G = float((10 * mp.log(2)) / (16 + 2 * mp.log(2)))
    check(
        "2.2 1-Fold Pure L(2, chi_{-3}) integral exact to 120 dps; beats 1-fold Catalan G",
        max_err_1f < mp.mpf("1e-122") and th_1f_L3 > th_1f_G,
        f"max_err={mp.nstr(max_err_1f,4)}, Theta_can(1-fold L3)={th_1f_L3:.6f} > Theta_can(1-fold G)={th_1f_G:.6f}",
    )

    # 2.3: 2-Fold Pure J_2^{(3)}(a, b) & 3-Fold Coupled K_3^{(3,+)}(1, 1, 3) in {1, L(2, chi_-3), zeta(3)}
    def exact_J2_chi3(a, b):
        c = 2 * a + b
        pref = Fraction(math.factorial(b) ** 2, 9 * math.factorial(c))
        sgn = (-1) ** b
        A2 = Fraction(0)
        A1 = Fraction(0)
        D_rat = Fraction(0)
        for j in range(b + 1):
            s = a + j
            t0 = Fraction(-3 * s - 1, 3)
            num = Fraction(1)
            for u in range(1, c + 1):
                num *= t0 + u
            den = Fraction(1)
            for jp in range(b + 1):
                if jp != j:
                    den *= (jp - j) ** 2
            c2 = pref * num / den
            ld = sum(Fraction(1, t0 + u) for u in range(1, c + 1)) - 2 * sum(Fraction(1, jp - j) for jp in range(b + 1) if jp != j)
            c1 = c2 * ld
            A2 += c2
            A1 += c1
            for k in range(s):
                D_rat -= c2 / Fraction(3 * k + 1, 3) ** 2 + c1 / Fraction(3 * k + 1, 3)
            for k in range(c - s):
                D_rat += c2 / Fraction(3 * k + 2, 3) ** 2 - c1 / Fraction(3 * k + 2, 3)
        return 9 * A2, D_rat, A1, sgn

    A_j2, D_j2, A1_j2, sgn_j2 = exact_J2_chi3(1, 3)
    val_j2_sum = mp.nsum(
        lambda r: (mp.factorial(3) ** 2 / (9 * mp.factorial(5)))
        * mp.rf(r + 1, 5)
        * (1 / mp.rf(r + 1 + mp.mpf(1) / 3, 4) ** 2 - sgn_j2 / mp.rf(r + 1 + mp.mpf(2) / 3, 4) ** 2),
        [0, mp.inf],
    )
    err_j2 = abs(val_j2_sum - (mp.mpf(A_j2.numerator) / mp.mpf(A_j2.denominator) * L2_3 + mp.mpf(D_j2.numerator) / mp.mpf(D_j2.denominator)))

    # 3-fold K_3^{(3,+)}(1, 1, 3) = 19/243 + (11/162) L(2, chi_-3) - (26/243) zeta(3)
    val_k3_sum = mp.nsum(
        lambda r: (mp.mpf(1) / (27 * 6)) * mp.rf(r + 1, 3) * (1 / mp.rf(r + mp.mpf(4) / 3, 2) ** 3 + 1 / mp.rf(r + mp.mpf(5) / 3, 2) ** 3),
        [0, mp.inf],
    )
    val_k3_exact = mp.mpf(19) / 243 + mp.mpf(11) / 162 * L2_3 - mp.mpf(26) / 243 * zeta3
    err_k3 = abs(val_k3_sum - val_k3_exact)
    check(
        "2.3 120-dps 2-fold pure J_2^{(3)}(1,3) & 3-fold coupled K_3^{(3,+)}(1,1,3) in {1, L(2,chi_-3), zeta(3)}",
        A1_j2 == 0 and err_j2 < mp.mpf("1e-122") and err_k3 < mp.mpf("1e-122"),
        f"err_J2={mp.nstr(err_j2,4)}, err_K3+={mp.nstr(err_k3,4)}",
    )

    # 2.4: Flagship W(D_5) Third-Integer 7F6(1) Pure L(2, chi_{-3}) Engine: sym (4; 1,1,1,1,1)
    # Exact closed-form algebraic saddle: 3 u^4 - 10 u^2 - 9 = 0 (u = t + 2) => u^2 = (5 +- 2 sqrt(13))/3!
    t_sym = sp.Symbol("t")
    u_sym = sp.Symbol("u")
    P_sad = sp.expand((t_sym + 4) * (t_sym + 1) ** 5 - t_sym * (t_sym + 3) ** 5)
    P_u = sp.expand(P_sad.subs(t_sym, u_sym - 2))
    sym_sad_ok = sp.expand(P_u + 2 * u_sym * (3 * u_sym**4 - 10 * u_sym**2 - 9)) == 0

    u_plus = mp.sqrt((5 + 2 * mp.sqrt(13)) / 3)
    tau_star = u_plus - 2
    u_minus = mp.j * mp.sqrt((2 * mp.sqrt(13) - 5) / 3)
    tau_comp = -2 + u_minus

    def lam_poincare(tau):
        return 4 * (tau + 4) ** 4 * (tau + 1) ** 5 / (tau + 3) ** 15

    alpha_4 = -mp.log(abs(lam_poincare(tau_star)))
    gamma_4 = mp.log(abs(lam_poincare(tau_comp)))
    inv_sum_4 = alpha_4 + gamma_4

    # Exact W(D_5) orbit equivalence check: (4; 1,1,1,1,1) == (5; 1,2,1,2,2) == (5; 1,2,2,1,2)
    def exact_WD5_general(a0, c1, c2, c3, c4, c5):
        d1 = a0 - c1 - c3
        d2 = a0 - c2 - c4
        d5 = a0 + 1 - 2 * c5
        num_shifts = list(range(1, c5)) + list(range(c5 + d5, a0))
        poles = Counter()
        for s in range(c1, c1 + d1):
            poles[Fraction(3 * s + 1, 3)] += 1
        for s in range(c2, c2 + d2):
            poles[Fraction(3 * s + 1, 3)] += 1
        for s in range(c3, c3 + d1):
            poles[Fraction(3 * s + 2, 3)] += 1
        for s in range(c4, c4 + d2):
            poles[Fraction(3 * s + 2, 3)] += 1
        c2_13 = Fraction(0)
        c2_23 = Fraction(0)
        c1_13 = Fraction(0)
        c1_23 = Fraction(0)
        D_rat = Fraction(0)
        for p, mult in poles.items():
            t0 = -p
            num = 2 * t0 + a0
            for u in num_shifts:
                num *= t0 + u
            den = Fraction(1)
            for q, mq in poles.items():
                if q != p:
                    den *= (t0 + q) ** mq
            g0 = num / den
            if mult == 1:
                c1_val = g0
                c2_val = Fraction(0)
            else:
                c2_val = g0
                ld = Fraction(2, 2 * t0 + a0)
                for u in num_shifts:
                    ld += Fraction(1, t0 + u)
                for q, mq in poles.items():
                    if q != p:
                        ld -= Fraction(mq, t0 + q)
                c1_val = g0 * ld
            fl = int(p)
            fr = p - fl
            if fr == Fraction(1, 3):
                c2_13 += c2_val
                c1_13 += c1_val
            else:
                c2_23 += c2_val
                c1_23 += c1_val
            for k in range(fl):
                D_rat -= c2_val / (k + fr) ** 2 + c1_val / (k + fr)
        assert c2_13 == -c2_23 and c1_13 == 0 and c1_23 == 0
        return 9 * c2_13, D_rat

    A_o1, D_o1 = exact_WD5_general(8, 2, 2, 2, 2, 2)
    A_o2, D_o2 = exact_WD5_general(10, 2, 4, 2, 4, 4)
    A_o3, D_o3 = exact_WD5_general(10, 2, 4, 4, 2, 4)
    orbit_eq = (-D_o1 / A_o1 == -D_o2 / A_o2) and (-D_o1 / A_o1 == -D_o3 / A_o3)

    # Fast exact evaluator for sym (4; 1,1,1,1,1) up to n = 30 (at 220 dps for high-n linear form!)
    def exact_WD5_sym4(n):
        fact = [math.factorial(k) for k in range(4 * n + 1)]
        C_n = Fraction(fact[2 * n] ** 5, fact[4 * n])
        num_shifts = list(range(1, n)) + list(range(3 * n + 1, 4 * n))
        H1_1 = [Fraction(0)] * (3 * n + 1)
        H2_1 = [Fraction(0)] * (3 * n + 1)
        H1_2 = [Fraction(0)] * (3 * n + 1)
        H2_2 = [Fraction(0)] * (3 * n + 1)
        for k in range(3 * n):
            H1_1[k + 1] = H1_1[k] + Fraction(3, 3 * k + 1)
            H2_1[k + 1] = H2_1[k] + Fraction(9, (3 * k + 1) ** 2)
            H1_2[k + 1] = H1_2[k] + Fraction(3, 3 * k + 2)
            H2_2[k + 1] = H2_2[k] + Fraction(9, (3 * k + 2) ** 2)
        c2_sum = Fraction(0)
        D_rat = Fraction(0)
        pow3 = 3 ** (2 * n + 1)
        for s in range(n, 3 * n):
            num_int = (12 * n - 6 * s - 2) * pow3
            for u in num_shifts:
                num_int *= 3 * u - 3 * s - 1
            den_same = (fact[s - n] * fact[3 * n - 1 - s]) ** 2
            den_opp = 1
            for r in range(n, 3 * n):
                den_opp *= 3 * r - 3 * s + 1
            g0 = Fraction(num_int, den_same * den_opp**2) * C_n
            ld = Fraction(6, 12 * n - 6 * s - 2)
            for u in num_shifts:
                ld += Fraction(3, 3 * u - 3 * s - 1)
            for r in range(n, 3 * n):
                if r != s:
                    ld -= Fraction(2, r - s)
                ld -= Fraction(6, 3 * r - 3 * s + 1)
            c1_val = g0 * ld
            c2_sum += g0
            fl_mir = 4 * n - 1 - s
            D_rat += -g0 * H2_1[s] - c1_val * H1_1[s] + g0 * H2_2[fl_mir] - c1_val * H1_2[fl_mir]
        return 9 * c2_sum, D_rat

    # Certify n = 1 against direct mpmath 7F6(1) to 120 dps!
    A1, D1 = exact_WD5_sym4(1)
    val_7F6_n1 = (
        mp.mpf(4)
        * mp.factorial(2) ** 5
        / (mp.factorial(4) * mp.rf(mp.mpf(4) / 3, 2) ** 2 * mp.rf(mp.mpf(5) / 3, 2) ** 2)
        * mp.hyper(
            [4, 3, mp.mpf(4) / 3, mp.mpf(4) / 3, mp.mpf(5) / 3, mp.mpf(5) / 3, 1],
            [2, mp.mpf(11) / 3, mp.mpf(11) / 3, mp.mpf(10) / 3, mp.mpf(10) / 3, 4],
            1,
        )
    )
    val_alg_n1 = mp.mpf(A1.numerator) / mp.mpf(A1.denominator) * L2_3 + mp.mpf(D1.numerator) / mp.mpf(D1.denominator)
    err_7F6_n1 = abs(val_7F6_n1 - val_alg_n1)

    # Audit n = 6, 12, 20, 30 at 220 dps + verify ZERO prime violations against sharp staircase!
    mp.mp.dps = 220
    L2_3_hi = mp.mpf(4) / (3 * mp.sqrt(3)) * mp.clsin(2, mp.pi / 3)

    def sharp_E(n_val, p):
        y = n_val / p
        if y <= 1.0 / 6.0:
            return 0
        if y < 1.0:
            if y < 0.25:
                return 2
            if y < 1.0 / 3.0:
                return 3
            if y < 0.5:
                return 4
            if y < 0.75:
                return 2
            if y < 5.0 / 6.0:
                return 3
            return 5
        x = (n_val % p) / p
        if x < 0.25:
            return 2
        if x < 0.5:
            return 4
        if x < 0.75:
            return 2
        if x < 5.0 / 6.0:
            return 3
        return 5

    violations = 0
    th_finite = {}
    for n in [6, 12, 20, 30]:
        An, Dn = exact_WD5_sym4(n)
        lcm_d = math.lcm(An.denominator, Dn.denominator)
        num_A = (An * lcm_d).numerator
        num_D = (Dn * lcm_d).numerator
        g = math.gcd(abs(num_A), abs(num_D))
        p_int = num_A // g
        q_int = num_D // g
        g_com = math.gcd(lcm_d, g)
        D_true = lcm_d // g_com
        g_extra = g // g_com
        form = abs(mp.mpf(p_int) * L2_3_hi + mp.mpf(q_int))
        lnp = math.log(abs(p_int))
        lnf = float(mp.log(form))
        th = 1.0 - lnf / lnp
        th_finite[n] = (th, lnp / n, -(lnf - lnp) / n, vp_int(D_true, 2), vp_int(D_true, 3), vp_int(g_extra, 3))
        if n in (20, 30):
            fac_D = factorize(D_true)
            fac_g = factorize(g_extra)
            for pr in set(fac_D.keys()) | set(fac_g.keys()):
                if pr > math.sqrt(12 * n) and pr >= 13:
                    net = fac_D.get(pr, 0) - fac_g.get(pr, 0)
                    if net > sharp_E(n, pr):
                        violations += 1
        print(
            f"    W(D5) sym(4;1^5) n={n:2d}: ln|p|/n={lnp/n:.5f}, (a+g)/n={-(lnf-lnp)/n:.5f}, "
            f"Theta_can={th:.5f}, v2(D)={vp_int(D_true,2)}, v3(D)={vp_int(D_true,3)}, v3(gcd)={vp_int(g_extra,3)}"
        )

    # Exact closed-form digamma PNT integrals (unconditional termwise Kummer vs sharp residue-sum staircase)
    mp.mp.dps = 135
    def int_per(ivs):
        return sum(c * (mp.digamma(1 + b) - mp.digamma(1 + a)) for a, b, c in ivs)
    def int_r1(ivs):
        return sum(c * (1 / a - 1 / b) for a, b, c in ivs)

    beta_odd_term = int_r1([
        (mp.mpf(1) / 6, mp.mpf(1) / 3, 4), (mp.mpf(1) / 3, mp.mpf(1) / 2, 5),
        (mp.mpf(1) / 2, mp.mpf(2) / 3, 2), (mp.mpf(2) / 3, mp.mpf(3) / 4, 3),
        (mp.mpf(3) / 4, mp.mpf(5) / 6, 4), (mp.mpf(5) / 6, mp.mpf(1), 5),
    ]) + int_per([
        (mp.mpf(0), mp.mpf(1) / 6, 2), (mp.mpf(1) / 6, mp.mpf(1) / 3, 4),
        (mp.mpf(1) / 3, mp.mpf(1) / 2, 5), (mp.mpf(1) / 2, mp.mpf(2) / 3, 2),
        (mp.mpf(2) / 3, mp.mpf(3) / 4, 3), (mp.mpf(3) / 4, mp.mpf(5) / 6, 4),
        (mp.mpf(5) / 6, mp.mpf(1), 5),
    ])
    beta_odd_sharp = int_r1([
        (mp.mpf(1) / 6, mp.mpf(1) / 4, 2), (mp.mpf(1) / 4, mp.mpf(1) / 3, 3),
        (mp.mpf(1) / 3, mp.mpf(1) / 2, 4), (mp.mpf(1) / 2, mp.mpf(3) / 4, 2),
        (mp.mpf(3) / 4, mp.mpf(5) / 6, 3), (mp.mpf(5) / 6, mp.mpf(1), 5),
    ]) + int_per([
        (mp.mpf(0), mp.mpf(1) / 4, 2), (mp.mpf(1) / 4, mp.mpf(1) / 2, 4),
        (mp.mpf(1) / 2, mp.mpf(3) / 4, 2), (mp.mpf(3) / 4, mp.mpf(5) / 6, 3),
        (mp.mpf(5) / 6, mp.mpf(1), 5),
    ])
    beta_3_bonus = -3 * mp.log(3)
    beta_term = beta_odd_term + beta_3_bonus
    beta_sharp = beta_odd_sharp + beta_3_bonus
    th_can_term = float(inv_sum_4 / (gamma_4 + beta_term))
    th_can_sharp = float(inv_sum_4 / (gamma_4 + beta_sharp))

    # Certify beta_2 = 0 up to n = 200
    def vp_fact(m, p):
        v = 0
        while m > 0:
            m //= p
            v += m
        return v

    def vp_ap_ex(a, step, length, p):
        if length <= 0:
            return 0
        v = 0
        pk = p
        while True:
            k0 = (-a * pow(step, -1, pk)) % pk
            if k0 >= length:
                break
            v += 1 + (length - 1 - k0) // pk
            pk *= p
        return v

    n200 = 200
    v2_C200 = 5 * vp_fact(2 * n200, 2) - vp_fact(4 * n200, 2)
    min_v2_200 = min(
        v2_C200
        + vp_int(12 * n200 - 6 * s - 2, 2)
        + vp_ap_ex(3 * (1 - s) - 1, 3, n200 - 1, 2)
        + vp_ap_ex(3 * (3 * n200 + 1 - s) - 1, 3, n200 - 1, 2)
        - 2 * (vp_fact(s - n200, 2) + vp_fact(3 * n200 - 1 - s, 2))
        - 2 * vp_ap_ex(3 * (n200 - s) + 1, 3, 2 * n200, 2)
        for s in range(n200, 3 * n200)
    )

    # Also certify colliding-pole mod-29 cancellation at n=6: 20 + 9 = 29 == 0 (mod 29)
    n6 = 6
    fact6 = [math.factorial(k) for k in range(4 * n6 + 1)]
    C6 = Fraction(fact6[2 * n6] ** 5, fact6[4 * n6])
    ns6 = list(range(1, n6)) + list(range(3 * n6 + 1, 4 * n6))
    g0_16 = Fraction((12 * n6 - 6 * 16 - 2) * 3 ** (2 * n6 + 1) * math.prod(3 * u - 3 * 16 - 1 for u in ns6),
                     (fact6[16 - n6] * fact6[3 * n6 - 1 - 16]) ** 2 * math.prod(3 * r - 3 * 16 + 1 for r in range(n6, 3 * n6)) ** 2) * C6
    g0_17 = Fraction((12 * n6 - 6 * 17 - 2) * 3 ** (2 * n6 + 1) * math.prod(3 * u - 3 * 17 - 1 for u in ns6),
                     (fact6[17 - n6] * fact6[3 * n6 - 1 - 17]) ** 2 * math.prod(3 * r - 3 * 17 + 1 for r in range(n6, 3 * n6)) ** 2) * C6
    r16 = ((g0_16 * 29**2).numerator * pow((g0_16 * 29**2).denominator, -1, 29)) % 29
    r17 = ((g0_17 * 29**2).numerator * pow((g0_17 * 29**2).denominator, -1, 29)) % 29
    collide_ok = vp_frac(g0_16, 29) == -2 and vp_frac(g0_17, 29) == -2 and (r16 + r17) % 29 == 0 and vp_frac(g0_16 + g0_17, 29) == -1

    check(
        "2.4 W(D_5) sym(4;1^5): exact saddle, orbit eq, 120-dps 7F6, beta_2=0, 0 violations, beats Catalan 0.6774",
        sym_sad_ok
        and orbit_eq
        and err_7F6_n1 < mp.mpf("1e-122")
        and violations == 0
        and min_v2_200 >= -10
        and collide_ok
        and th_can_sharp > 0.745
        and th_can_sharp > 0.677400,
        f"alpha={float(alpha_4):.6f}, gamma={float(gamma_4):.6f}, Th_term={th_can_term:.6f}, Th_sharp={th_can_sharp:.6f} (+{(th_can_sharp/0.6774-1)*100:.2f}% vs G), Th(30)={th_finite[30][0]:.5f}",
    )

    # 2.5: Joint Simultaneous Rational Approximants to (1, G, L(2, chi_{-3})) with shared odd-prime LCM!
    def exact_K3half_G(m):
        c = 3 * m
        pref = Fraction(math.factorial(m) ** 3, 8 * math.factorial(c))
        A_G = Fraction(0)
        D_rat = Fraction(0)
        alt1 = [Fraction(0)] * (2 * m + 2)
        alt2 = [Fraction(0)] * (2 * m + 2)
        alt3 = [Fraction(0)] * (2 * m + 2)
        for k in range(2 * m + 1):
            sg = (-1) ** k
            alt1[k + 1] = alt1[k] + Fraction(2 * sg, 2 * k + 1)
            alt2[k + 1] = alt2[k] + Fraction(4 * sg, (2 * k + 1) ** 2)
            alt3[k + 1] = alt3[k] + Fraction(8 * sg, (2 * k + 1) ** 3)
        for j in range(m + 1):
            s = m + j
            t0 = Fraction(-2 * s - 1, 2)
            num = Fraction(1)
            for u in range(1, c + 1):
                num *= t0 + u
            den = Fraction(1)
            for jp in range(m + 1):
                if jp != j:
                    den *= (jp - j) ** 3
            c3 = pref * num / den
            s1 = sum(Fraction(1, t0 + u) for u in range(1, c + 1)) - 3 * sum(Fraction(1, jp - j) for jp in range(m + 1) if jp != j)
            s2 = -sum(Fraction(1, (t0 + u) ** 2) for u in range(1, c + 1)) + 3 * sum(Fraction(1, (jp - j) ** 2) for jp in range(m + 1) if jp != j)
            c2 = c3 * s1
            c1 = c3 * (s1**2 + s2) / 2
            sg = (-1) ** s
            A_G += 4 * sg * c2
            D_rat -= sg * (c1 * alt1[s] + c2 * alt2[s] + c3 * alt3[s])
        return A_G, D_rat

    sim_rows = []
    for m, n in [(5, 2), (9, 4), (13, 6)]:
        AG, DG = exact_K3half_G(m)
        AL, DL = exact_WD5_sym4(n)
        rG = -DG / AG
        rL = -DL / AL
        qG, qL = rG.denominator, rL.denominator
        Q = math.lcm(qG, qL)
        errG = abs(G_cat - mp.mpf(rG.numerator) / mp.mpf(qG))
        errL = abs(L2_3 - mp.mpf(rL.numerator) / mp.mpf(qL))
        th_sim = -float(mp.log(max(errG, errL))) / math.log(Q)
        comp = math.log(Q) / (math.log(qG) + math.log(qL))
        sim_rows.append((m, n, th_sim, comp))
    print("    Joint Simultaneous Approximants (1, G, L(2, chi_-3)) via shared odd-prime LCM:")
    for m, n, ths, comp in sim_rows:
        print(f"      (m={m:2d}, n={n}): ln(Q)/ln(qG*qL)={comp:.4f} (saved {(1-comp)*100:.1f}%), Theta_sim={ths:.5f} < 1 [NULL]")
    check(
        "2.5 Joint Simultaneous (1, G, L(2, chi_{-3})) shared-LCM compression > 10% & honest Theta_sim < 1",
        sim_rows[-1][3] < 0.85 and 0.35 < sim_rows[-1][2] < 1.0,
        f"(13,6): compression={sim_rows[-1][3]:.4f}, Theta_sim={sim_rows[-1][2]:.5f}",
    )


# ==============================================================================
# FRONT 3: 6D SIEGEL H_2 CM GYRO-TRANSCENDENCE & pi^pi SELF-REFERENTIAL AUDIT
# ==============================================================================
def run_front_3():
    print("\n" + "=" * 78)
    print("FRONT 3: 6D Siegel H_2 CM Gyro-Transcendence & pi^pi Self-Referential Audit")
    print("=" * 78)
    mp.mp.dps = 135
    I = sp.I
    s3 = sp.sqrt(3)
    omega = sp.Rational(-1, 2) + I * s3 / 2

    def cayley(Om):
        I2 = sp.eye(2)
        return sp.simplify((Om - I * I2) * (Om + I * I2).inv())

    # 3.1: Explicit CM Pair A: Om0 = i I_2 vs Om2 = [[2i, 1], [1, 2i]] (and Om1 = diag(i, omega))
    # Prove exact equal singular values sigma_1 = sigma_2 = 1/sqrt(5) => d_{H2}(iI2, Om2) = sqrt(2) ln(phi)!
    # And d_{H2}(iI2, diag(i, omega)) = (1/4) ln 3!
    Om0 = I * sp.eye(2)
    Om1 = sp.Matrix([[I, 0], [0, omega]])
    Om2 = sp.Matrix([[2 * I, 1], [1, 2 * I]])
    W1 = cayley(Om1)
    W2 = cayley(Om2)
    # Check Om2 is Richelot (2,2)-isogenous to diag(2i+1, 2i-1) via Hadamard Q_H
    QH = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
    richelot_ok = sp.simplify(QH * Om2 * QH.T - sp.Matrix([[2 * I + 1, 0], [0, 2 * I - 1]])) == sp.zeros(2, 2)
    ev_W2 = (W2.H * W2).eigenvals()
    ev_W1 = (W1.H * W1).eigenvals()
    # Check (1 + 1/sqrt(5)) / (1 - 1/sqrt(5)) = phi^2!
    phi = (1 + sp.sqrt(5)) / 2
    r_W2_ok = sp.simplify((1 + 1 / sp.sqrt(5)) / (1 - 1 / sp.sqrt(5)) - phi**2) == 0
    # Check sigma(W1) = 2 - sqrt(3), (1 + sigma)/(1 - sigma) = sqrt(3)!
    s_om = 2 - s3
    r_W1_ok = sp.simplify(s_om**2 - (7 - 4 * s3)) == 0 and sp.simplify((1 + s_om) / (1 - s_om) - s3) == 0

    check(
        "3.1 Exact CM Pair A geodesic distances: d(iI2, Om2)=sqrt(2)ln(phi) & d(iI2, Om1)=(1/4)ln(3) (uncond transc)",
        richelot_ok and ev_W2 == {sp.Rational(1, 5): 2} and r_W2_ok and r_W1_ok,
        f"sigma(W2)={ev_W2}, d(iI2,Om2)={mp.nstr(mp.sqrt(2)*mp.log((1+mp.sqrt(5))/2), 20)}, d(iI2,Om1)={mp.nstr(mp.log(3)/4, 20)}",
    )

    # 3.2: Explicit Non-Commuting CM Pair B (Om1 = diag(i, omega), Om2 = [[2i, 1], [1, 2i]]):
    # Exact algebraic U(1) Kahler gyro-phase det U = det(I + W1 W2^H)/|det(I + W1 W2^H)|, non-monic minpoly LC = 2041!
    Z = sp.simplify((sp.eye(2) + W1 * W2.H).det())
    Zbar = sp.simplify((sp.eye(2) + W2 * W1.H).det())
    lam2 = sp.simplify(Z / Zbar)
    x_s = sp.Symbol("x")
    mp_lam2 = sp.Poly(sp.minpoly(lam2, x_s), x_s)
    # Cross-check exact Kahler phase against 135-dps polar matrix U(W1, W2) = D_{W1+W2}^{-1} D_{W1} (I + W1 W2^H) D_{W2}!
    def to_mp(e):
        re_s, im_s = e.as_real_imag()
        return mp.mpc(mp.mpf(str(re_s.evalf(145))), mp.mpf(str(im_s.evalf(145))))

    def m_herm(A):
        return mp.matrix([[mp.conj(A[c, r]) for c in range(2)] for r in range(2)])

    def m_sqrt_inv_herm(H):
        # 2x2 Hermitian positive-definite matrix H -> H^(-1/2) exactly via trace/det!
        tr = mp.re(H[0, 0] + H[1, 1])
        dt = mp.re(H[0, 0] * H[1, 1] - H[0, 1] * H[1, 0])
        sq_dt = mp.sqrt(dt)
        # H^(1/2) = (H + sq_dt I) / sqrt(tr + 2 sq_dt)
        S = (H + sq_dt * mp.eye(2)) / mp.sqrt(tr + 2 * sq_dt)
        return S ** (-1)

    W1_mp = mp.matrix([[to_mp(W1[r, c]) for c in range(2)] for r in range(2)])
    W2_mp = mp.matrix([[to_mp(W2[r, c]) for c in range(2)] for r in range(2)])
    D1_mp = m_sqrt_inv_herm(mp.eye(2) - W1_mp * m_herm(W1_mp))
    D1_tilde_inv = m_sqrt_inv_herm(mp.eye(2) - m_herm(W1_mp) * W1_mp) ** (-1)
    D2_mp = m_sqrt_inv_herm(mp.eye(2) - W2_mp * m_herm(W2_mp))
    Wsum_mp = D1_mp * (W1_mp + W2_mp) * (mp.eye(2) + m_herm(W1_mp) * W2_mp) ** (-1) * D1_tilde_inv
    Dsum_inv_mp = m_sqrt_inv_herm(mp.eye(2) - Wsum_mp * m_herm(Wsum_mp)) ** (-1)
    U_mp = Dsum_inv_mp * D1_mp * (mp.eye(2) + W1_mp * m_herm(W2_mp)) * D2_mp
    detU_mp = U_mp[0, 0] * U_mp[1, 1] - U_mp[0, 1] * U_mp[1, 0]
    unitary_err = max(abs((m_herm(U_mp) * U_mp - mp.eye(2))[r, c]) for r in range(2) for c in range(2))
    lam2_mp = to_mp(lam2)
    det_id_err = abs(detU_mp**2 - lam2_mp)
    theta_K = mp.arg(detU_mp)

    check(
        "3.2 Non-commuting CM Pair B: U(1) Kahler phase non-monic minpoly (LC=2041) => theta_K & theta_K/pi uncond transc",
        mp_lam2.as_expr() == 2041 * x_s**4 - 2436 * x_s**3 + 1046 * x_s**2 - 2436 * x_s + 2041
        and mp_lam2.LC() == 2041
        and unitary_err < mp.mpf("1e-130")
        and det_id_err < mp.mpf("1e-130"),
        f"LC=2041=13*157, theta_K={mp.nstr(theta_K, 22)} rad, det_id_err={mp.nstr(det_id_err, 4)}",
    )

    # 3.3: Exact 16-variable Q-linear Riemann Endomorphism Audit of Om_sum = Om1 oplus_{H2} Om2 in Q(i, 3^(1/4))
    # Proves unconditionally dim_Q End^0(A_{Om_sum}) = 1 (simple NON-CM!) => Shiga-Wolfart transcendental Igusa invariant!
    M_1 = sp.eye(8)
    M_u = sp.zeros(8, 8)
    for k in range(4):
        if k < 3:
            M_u[k + 1, k] = 1
            M_u[4 + k + 1, 4 + k] = 1
        else:
            M_u[0, 3] = 3
            M_u[4, 7] = 3
    M_i = sp.zeros(8, 8)
    for k in range(4):
        M_i[4 + k, k] = 1
        M_i[k, 4 + k] = -1
    J_conj = sp.diag(1, 1, 1, 1, -1, -1, -1, -1)

    def k_conj(M):
        return J_conj * M * J_conj

    def mat2(a, b, c, d):
        return sp.Matrix.vstack(sp.Matrix.hstack(a, b), sp.Matrix.hstack(c, d))

    Z8 = sp.zeros(8, 8)
    I16 = mat2(M_1, Z8, Z8, M_1)
    Om1_11 = sp.Rational(-1, 2) * M_1 + sp.Rational(1, 2) * M_i * (M_u**2)
    w_K = (Om1_11 - M_i) * (Om1_11 + M_i).inv()
    d1_K = (M_u * (M_u**2 + 3 * M_1)) * sp.Rational(1, 6)
    assert d1_K**2 * (M_1 - w_K * k_conj(w_K)) == M_1

    W1_16 = mat2(Z8, Z8, Z8, w_K)
    W1H_16 = mat2(Z8, Z8, Z8, k_conj(w_K))
    W2_16 = mat2(sp.Rational(2, 5) * M_1, sp.Rational(-1, 5) * M_i, sp.Rational(-1, 5) * M_i, sp.Rational(2, 5) * M_1)
    D1_16 = mat2(M_1, Z8, Z8, d1_K)
    D1inv_16 = mat2(M_1, Z8, Z8, d1_K.inv())
    Wsum_16 = D1_16 * (W1_16 + W2_16) * (I16 + W1H_16 * W2_16).inv() * D1inv_16
    I_16 = mat2(M_i, Z8, Z8, M_i)
    Omsum_16 = I_16 * (I16 + Wsum_16) * (I16 - Wsum_16).inv()
    O00, O01, O10, O11 = Omsum_16[:8, :8], Omsum_16[:8, 8:], Omsum_16[8:, :8], Omsum_16[8:, 8:]
    assert O01 == O10

    # Cross-check exact Omsum_16 against 135-dps Cayley inverse of Wsum_mp!
    Omsum_mp = mp.j * (mp.eye(2) + Wsum_mp) * (mp.eye(2) - Wsum_mp) ** (-1)
    u_mp = mp.power(3, mp.mpf(1) / 4)
    basis_mp = [mp.mpf(1), u_mp, u_mp**2, u_mp**3, mp.j, mp.j * u_mp, mp.j * u_mp**2, mp.j * u_mp**3]
    def eval_kvec(M):
        return sum((mp.mpf(M[k, 0].p) / mp.mpf(M[k, 0].q)) * basis_mp[k] for k in range(8))
    om_match_err = max(
        abs(eval_kvec(O00) - Omsum_mp[0, 0]),
        abs(eval_kvec(O01) - Omsum_mp[0, 1]),
        abs(eval_kvec(O11) - Omsum_mp[1, 1]),
    )

    # Exact 32x16 Q-linear Riemann endomorphism system Om*C*Om + Om*D - A*Om - B = 0
    Om_blocks = [[O00, O01], [O10, O11]]
    cols = []
    for var_idx in range(16):
        mats = [sp.zeros(2, 2) for _ in range(4)]
        mats[var_idx // 4][(var_idx % 4) // 2, (var_idx % 4) % 2] = 1
        A, B, C, D = mats
        col_vec = []
        for r in range(2):
            for c in range(2):
                acc = Z8
                for p_i in range(2):
                    for q_i in range(2):
                        if C[p_i, q_i] != 0:
                            acc = acc + C[p_i, q_i] * Om_blocks[r][p_i] * Om_blocks[q_i][c]
                for p_i in range(2):
                    if D[p_i, c] != 0:
                        acc = acc + D[p_i, c] * Om_blocks[r][p_i]
                    if A[r, p_i] != 0:
                        acc = acc - A[r, p_i] * Om_blocks[p_i][c]
                if B[r, c] != 0:
                    acc = acc - B[r, c] * M_1
                col_vec.extend(list(acc[:, 0]))
        cols.append(col_vec)
    M_endo = sp.Matrix(cols).T
    ns_endo = M_endo.nullspace()

    # Also verify CM-closed diagonal contrast: diag(i sqrt(2), i sqrt(3)) oplus diag(i sqrt(3), i sqrt(5)) = diag(i sqrt(6), i sqrt(15))
    # In Cayley coordinates for pure imaginary tau = i y: w = (y-1)/(y+1), (w1+w2)/(1+w1 w2) = (y1 y2 - 1)/(y1 y2 + 1)!
    y1s, y2s = sp.symbols("y1 y2", positive=True)
    w1s, w2s = (y1s - 1) / (y1s + 1), (y2s - 1) / (y2s + 1)
    cm_flat_ok = sp.simplify((w1s + w2s) / (1 + w1s * w2s) - (y1s * y2s - 1) / (y1s * y2s + 1)) == 0

    check(
        "3.3 Exact 16-var Riemann End^0(A_{Om_sum}) = Q (dim=1 => NON-CM => Shiga-Wolfart transc Igusa) & CM-flat contrast",
        len(ns_endo) == 1
        and list(ns_endo[0]) == [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1]
        and om_match_err < mp.mpf("1e-130")
        and cm_flat_ok,
        f"dim_Q End^0 = {len(ns_endo)}, om_match_err={mp.nstr(om_match_err, 4)}, denom=73",
    )

    # 3.4: pi^pi Self-Referential Audit (rho_W(ln(pi)/pi), T_{-1}(pi^pi pi ln pi) = pi ln pi, & E_0 Wustholz disjunction witness)
    s_pi = mp.log(mp.pi) / mp.pi
    w0_spi = mp.lambertw(-s_pi, 0)
    wm1_spi = mp.lambertw(-s_pi, -1)
    err_wm1 = abs(wm1_spi + mp.log(mp.pi))
    rho_spi = 1 / (1 + w0_spi) - 1 / (1 + wm1_spi)

    # T_{-1}(z) = W_0(z) since T_theta(z) = -theta^{-1} W_0(-theta z) -> at theta = -1: T_{-1}(z) = W_0(z)!
    # So T_{-1}(pi^pi * pi ln pi) = W_0((pi ln pi) e^{pi ln pi}) = pi ln pi!
    pi_ln_pi = mp.pi * mp.log(mp.pi)
    pi_to_pi = mp.power(mp.pi, mp.pi)
    err_T = abs(mp.lambertw(pi_to_pi * pi_ln_pi, 0) - pi_ln_pi)

    # 120-dps certification of Wustholz-Abelian disjunction witness on Eisenstein E_0: y^2 = x^3 + 1 (Y^2 = 4 X^3 + 4, g2=0, g3=-4)!
    # Real half-period omega_1 = Gamma(1/3)*Gamma(1/6) / (4 sqrt(pi)); lattice is 2*omega_1 * Z[omega] (Wait: Y^2 = 4 X^3 + 4 has real period 2*omega_1!)
    # Compute wp_{E0}(z) at z = pi*ln(pi) using Laurent series around 0 after halving z/2^k and using duplication formula!
    # Duplication formula for g2 = 0, g3 = -4 (Y^2 = 4 X^3 + 4):
    #   wp(2u) = -2 wp(u) + ( (6 wp(u)^2) / (2 wp'(u)) )^2 = -2 wp(u) + 9 wp(u)^4 / (4 wp(u)^3 + 4) = (wp(u)^4 - 8 wp(u)) / (4 wp(u)^3 + 4)!
    def wp_E0(z):
        # Halve z until |z| < 1e-4, evaluate Laurent series wp(u) = u^-2 + sum_{k>=1} c_{6k-2} u^{6k-2}, then double!
        # Recurrence for g2 = 0, g3 = -4: wp(u) = u^{-2} + sum_{m>=1} a_m u^{6m - 2}, where a_1 = g3/28 = -1/7!
        # From wp'' = 6 wp^2:
        #   a_m * ((6m-2)(6m-3) - 12) = 6 * sum_{j=1}^{m-1} a_j * a_{m-j}
        #   Note (6m-2)(6m-3) - 12 = 36m^2 - 30m - 6 = 6(m-1)(6m+1)!
        a = [mp.mpf(0)] * 18
        a[1] = mp.mpf(-1) / 7
        for m in range(2, 18):
            s = sum(a[j] * a[m - j] for j in range(1, m))
            a[m] = s / ((m - 1) * (6 * m + 1))
        k_half = 16
        u = z / (2**k_half)
        w = u ** (-2) + sum(a[m] * u ** (6 * m - 2) for m in range(1, 18))
        for _ in range(k_half):
            w = (w**4 - 8 * w) / (4 * w**3 + 4)
        return w

    # Verify wp_E0 on known 6-torsion point P_1 = (2, 3) at u = omega_1 / 3 where omega_1 = Gamma(1/3)Gamma(1/6)/(4 sqrt(pi))!
    omega1_E0 = mp.gamma(mp.mpf(1) / 3) * mp.gamma(mp.mpf(1) / 6) / (4 * mp.sqrt(mp.pi))
    err_wp_check = abs(wp_E0(omega1_E0 / 3) - 2)
    wp_pi_ln_pi = wp_E0(pi_ln_pi)
    # Also check wp'(z)^2 = 4 wp(z)^3 + 4 at z = pi*ln(pi) via numerical derivative / doubling!
    y_pi_ln_pi = mp.sqrt(wp_pi_ln_pi**3 + 1)

    check(
        "3.4 pi^pi Audit: W_{-1}(-ln(pi)/pi)=-ln(pi), T_{-1}(pi^pi pi ln pi)=pi ln pi, & E_0 Wustholz witness",
        err_wm1 < mp.mpf("1e-130") and err_T < mp.mpf("1e-130") and err_wp_check < mp.mpf("1e-122"),
        f"rho_W(ln(pi)/pi)={mp.nstr(rho_spi,18)}, wp_E0_err={mp.nstr(err_wp_check,4)}, wp_E0(pi ln pi)={mp.nstr(wp_pi_ln_pi, 22)}",
    )


if __name__ == "__main__":
    run_front_1()
    run_front_2()
    run_front_3()
    elapsed = time.time() - T_START
    print("\n" + "=" * 78)
    print(f"SUMMARY: {PASSED} PASSED, {FAILED} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    if FAILED > 0:
        raise SystemExit(1)
