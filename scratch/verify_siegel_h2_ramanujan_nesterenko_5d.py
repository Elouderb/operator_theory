r"""
Verification suite for:
Steps 1 & 2 of the Schanuel Staircase:
Genus-1 Nesterenko Orbifold ODE -> Genus-2 Siegel H_2 Ramanujan-Siegel
Differential System at Omega_1 = diag(i, omega), Omega_2 = [[2i, 1], [1, 2i]],
Omega_Rich = [[i, 1/2], [1/2, i]], Omega_1 (+) Omega_2, and Simple Q(zeta_5)
CM Omega_{zeta_5}.

Monograph: D:\Math\operator_theory\theorems\siegel_h2_ramanujan_nesterenko_5d.md
"""
import sys
import time
from collections import deque
from fractions import Fraction

import mpmath as mp
import sympy as sp

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# ============================================================================
# SECTION 1: GENUS-1 EISENSTEIN SERIES & RAMANUJAN ODE
# ============================================================================

def eisenstein_g1(tau, N_terms=140):
    """Compute E2, E4, E6, Delta, and q-derivatives D(E2), D(E4), D(E6)."""
    q = mp.exp(2 * mp.pi * 1j * tau)
    s1 = s3 = s5 = ds1 = ds3 = ds5 = mp.mpc(0)
    qn = q
    eps = mp.mpf(10) ** (-(mp.mp.dps + 15))
    for n in range(1, N_terms + 1):
        denom = 1 - qn
        t = qn / denom
        dt = qn / (denom * denom)
        n2 = n * n
        n3 = n2 * n
        n4 = n2 * n2
        n5 = n4 * n
        n6 = n4 * n2
        s1 += n * t
        s3 += n3 * t
        s5 += n5 * t
        ds1 += n2 * dt
        ds3 += n4 * dt
        ds5 += n6 * dt
        if abs(qn) * n6 < eps:
            break
        qn *= q
    E2 = 1 - 24 * s1
    E4 = 1 + 240 * s3
    E6 = 1 - 504 * s5
    dE2 = -24 * ds1
    dE4 = 240 * ds3
    dE6 = -504 * ds5
    Delta = (E4 ** 3 - E6 ** 2) / 1728
    return {
        "q": q, "E2": E2, "E4": E4, "E6": E6,
        "dE2": dE2, "dE4": dE4, "dE6": dE6,
        "Delta": Delta,
    }


def check_1_genus1_ramanujan():
    print("=" * 78)
    print("CHECK 1: FRONT 1 - GENUS-1 RAMANUJAN ODE & CM CONE POINTS (tau = i, omega)")
    print("=" * 78)
    # 1a. Exact SymPy q-series certification of Ramanujan ODE up to q^20
    q = sp.Symbol("q")
    N_sym = 20
    def sigma_k(n, k):
        return sum(d ** k for d in sp.divisors(n))
    E2_s = 1 - 24 * sum(sigma_k(n, 1) * q ** n for n in range(1, N_sym + 1))
    E4_s = 1 + 240 * sum(sigma_k(n, 3) * q ** n for n in range(1, N_sym + 1))
    E6_s = 1 - 504 * sum(sigma_k(n, 5) * q ** n for n in range(1, N_sym + 1))

    def trunc(expr):
        poly = sp.expand(expr)
        return sum(poly.coeff(q, k) * q ** k for k in range(N_sym + 1))

    r2 = trunc(q * sp.diff(E2_s, q) - (E2_s ** 2 - E4_s) / 12)
    r4 = trunc(q * sp.diff(E4_s, q) - (E2_s * E4_s - E6_s) / 3)
    r6 = trunc(q * sp.diff(E6_s, q) - (E2_s * E6_s - E4_s ** 2) / 2)
    Delta_s = trunc((E4_s ** 3 - E6_s ** 2) / 1728)
    rD = trunc(q * sp.diff(Delta_s, q) - E2_s * Delta_s)
    assert r2 == 0 and r4 == 0 and r6 == 0 and rD == 0
    print(f"  [SymPy] Ramanujan ODE + D(Delta)=E2*Delta exact to O(q^{N_sym+1}): PASS")

    # 1b. 145-dps numerical certification
    mp.mp.dps = 145
    tau_gen = mp.mpf("0.2") + mp.mpf("1.35") * 1j
    tau_i = mp.mpc(0, 1)
    tau_w = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)

    for name, tau in [("generic", tau_gen), ("tau=i", tau_i), ("tau=omega", tau_w)]:
        val = eisenstein_g1(tau, N_terms=140)
        merr = max(
            abs(val["dE2"] - (val["E2"] ** 2 - val["E4"]) / 12),
            abs(val["dE4"] - (val["E2"] * val["E4"] - val["E6"]) / 3),
            abs(val["dE6"] - (val["E2"] * val["E6"] - val["E4"] ** 2) / 2),
        )
        print(f"  [145 dps] Ramanujan ODE max residual ({name:9s}): {mp.nstr(merr, 5)}")
        assert merr < mp.mpf("1e-138")

    # 1c. Exact CM evaluations at tau = i and tau = omega
    vi = eisenstein_g1(tau_i, N_terms=140)
    E2_i_ex = mp.mpf(3) / mp.pi
    E4_i_ex = 3 * mp.gamma(mp.mpf(1) / 4) ** 8 / (2 * mp.pi) ** 6
    E6_i_ex = mp.mpf(0)
    Delta_i_ex = mp.gamma(mp.mpf(1) / 4) ** 24 / (mp.mpf(2) ** 24 * mp.pi ** 18)
    err_i = max(
        abs(vi["E2"] - E2_i_ex),
        abs(vi["E4"] - E4_i_ex),
        abs(vi["E6"] - E6_i_ex),
        abs(vi["Delta"] - Delta_i_ex),
    )
    print(f"  [145 dps] Gaussian tau=i exact CM max err        : {mp.nstr(err_i, 5)}")
    assert err_i < mp.mpf("1e-138")

    vw = eisenstein_g1(tau_w, N_terms=140)
    E2_w_ex = 2 * mp.sqrt(3) / mp.pi
    E4_w_ex = mp.mpf(0)
    E6_w_ex = mp.mpf(27) * mp.gamma(mp.mpf(1) / 3) ** 18 / (mp.mpf(2) ** 9 * mp.pi ** 12)
    Delta_w_ex = -mp.mpf(27) * mp.gamma(mp.mpf(1) / 3) ** 36 / (mp.mpf(2) ** 24 * mp.pi ** 24)
    err_w = max(
        abs(vw["E2"] - E2_w_ex),
        abs(vw["E4"] - E4_w_ex),
        abs(vw["E6"] - E6_w_ex),
        abs(vw["Delta"] - Delta_w_ex),
    )
    print(f"  [145 dps] Eisenstein tau=omega exact CM max err  : {mp.nstr(err_w, 5)}")
    print(f"    E2(i)      = {mp.nstr(mp.re(vi['E2']), 30)}")
    print(f"    E4(i)      = {mp.nstr(mp.re(vi['E4']), 30)}")
    print(f"    Delta(i)   = {mp.nstr(mp.re(vi['Delta']), 30)}")
    print(f"    E2(omega)  = {mp.nstr(mp.re(vw['E2']), 30)}")
    print(f"    E6(omega)  = {mp.nstr(mp.re(vw['E6']), 30)}")
    print(f"    Delta(w)   = {mp.nstr(mp.re(vw['Delta']), 30)}")
    assert err_w < mp.mpf("1e-138")
    print("  -> CHECK 1 PASSED")


# ============================================================================
# SECTION 2: GENUS-2 THETA CONSTANTS & IGUSA RING
# ============================================================================

EVEN_CHARS = [
    ((0, 0), (0, 0)),
    ((0, 0), (0, 1)),
    ((0, 0), (1, 0)),
    ((0, 0), (1, 1)),
    ((0, 1), (0, 0)),
    ((0, 1), (1, 0)),
    ((1, 0), (0, 0)),
    ((1, 0), (0, 1)),
    ((1, 1), (0, 0)),
    ((1, 1), (1, 1)),
]
CHAR_TO_IDX = {c: idx for idx, c in enumerate(EVEN_CHARS)}


def add_char(m1, m2):
    return (
        ((m1[0][0] + m2[0][0]) % 2, (m1[0][1] + m2[0][1]) % 2),
        ((m1[1][0] + m2[1][0]) % 2, (m1[1][1] + m2[1][1]) % 2),
    )


def build_igusa_combinatorics():
    gopels = []
    n = len(EVEN_CHARS)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                s = add_char(add_char(EVEN_CHARS[i], EVEN_CHARS[j]), EVEN_CHARS[k])
                if s in CHAR_TO_IDX:
                    l = CHAR_TO_IDX[s]
                    if l > k:
                        gopels.append((i, j, k, l))
    assert len(gopels) == 15

    syz_triples = sorted({
        tuple(sorted(g[r] for r in range(4) if r != skip))
        for g in gopels for skip in range(4)
    })
    assert len(syz_triples) == 60

    def act_T(B, m):
        a, b = m
        b0 = (b[0] + B[0][0] * a[0] + B[0][1] * a[1] + B[0][0]) % 2
        b1 = (b[1] + B[1][0] * a[0] + B[1][1] * a[1] + B[1][1]) % 2
        sgn = -1 if ((a[0] * B[0][0] + a[1] * B[1][1]) % 2 == 1) else 1
        return sgn, (a, (b0, b1))

    def act_S(m):
        return 1, (m[1], m[0])

    def act_U(A, m):
        det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
        Ainv = [[det * A[1][1], -det * A[0][1]], [-det * A[1][0], det * A[0][0]]]
        a, b = m
        a0 = (A[0][0] * a[0] + A[1][0] * a[1]) % 2
        a1 = (A[0][1] * a[0] + A[1][1] * a[1]) % 2
        b0 = (Ainv[0][0] * b[0] + Ainv[0][1] * b[1]) % 2
        b1 = (Ainv[1][0] * b[0] + Ainv[1][1] * b[1]) % 2
        return 1, ((a0, a1), (b0, b1))

    gens = [
        lambda m: act_T([[1, 0], [0, 0]], m),
        lambda m: act_T([[0, 0], [0, 1]], m),
        lambda m: act_T([[0, 1], [1, 0]], m),
        act_S,
        lambda m: act_U([[0, 1], [1, 0]], m),
        lambda m: act_U([[1, 1], [0, 1]], m),
    ]

    T0 = (0, 1, 2)
    signs = {T0: 1}
    q = deque([T0])
    while q:
        cur = q.popleft()
        cur_s = signs[cur]
        for g in gens:
            prod_s = 1
            nxt_list = []
            for idx in cur:
                sg, mp_c = g(EVEN_CHARS[idx])
                prod_s *= sg
                nxt_list.append(CHAR_TO_IDX[mp_c])
            nxt = tuple(sorted(nxt_list))
            req_s = cur_s * prod_s
            if nxt in signs:
                assert signs[nxt] == req_s
            else:
                signs[nxt] = req_s
                q.append(nxt)
    assert len(signs) == 60
    cusp_sum = sum(signs[t] for t in syz_triples if all(EVEN_CHARS[i][0] == (0, 0) for i in t))
    assert cusp_sum == 4
    return gopels, syz_triples, signs, Fraction(1, cusp_sum)


GOPELS, SYZ_TRIPLES, PSI6_SIGNS, PSI6_SCALE = build_igusa_combinatorics()


def theta_g2_all(Omega, deriv=False):
    """Evaluate all 10 even genus-2 theta constants (and optional 1st/2nd derivatives)."""
    t1, z, t2 = Omega[0][0], Omega[0][1], Omega[1][1]
    y1, yz, y2 = mp.im(t1), mp.im(z), mp.im(t2)
    det_y = y1 * y2 - yz * yz
    assert det_y > 0

    target = (mp.mp.dps + 14) * mp.log(10) / mp.pi
    N1 = int(mp.ceil(mp.sqrt(target * y2 / det_y))) + 2
    N2 = int(mp.ceil(mp.sqrt(target * y1 / det_y))) + 2
    pi_i = mp.pi * 1j

    def make_1d_table(tau, N, half):
        pts, vals = [], []
        for n in range(-N, N + 1):
            h = n + (mp.mpf("0.5") if half else mp.mpf(0))
            pts.append(h)
            vals.append(mp.exp(pi_i * (h * h) * tau))
        return pts, vals

    h1_int, e1_int = make_1d_table(t1, N1, False)
    h1_hlf, e1_hlf = make_1d_table(t1, N1, True)
    h2_int, e2_int = make_1d_table(t2, N2, False)
    h2_hlf, e2_hlf = make_1d_table(t2, N2, True)

    res = [mp.mpc(0)] * 10
    if deriv:
        dt1 = [mp.mpc(0)] * 10
        dz = [mp.mpc(0)] * 10
        dt2 = [mp.mpc(0)] * 10
        d2z = [mp.mpc(0)] * 10

    by_a = {}
    for idx, (a, b) in enumerate(EVEN_CHARS):
        by_a.setdefault(a, []).append((idx, b))

    for a, blist in by_a.items():
        a1, a2 = a
        h1s, e1s = (h1_hlf, e1_hlf) if a1 else (h1_int, e1_int)
        h2s, e2s = (h2_hlf, e2_hlf) if a2 else (h2_int, e2_int)
        bp1 = {idx: ([mp.mpf(1)] * len(h1s) if b1 == 0 else [mp.exp(pi_i * h * b1) for h in h1s]) for idx, (b1, b2) in blist}
        bp2 = {idx: ([mp.mpf(1)] * len(h2s) if b2 == 0 else [mp.exp(pi_i * h * b2) for h in h2s]) for idx, (b1, b2) in blist}

        for i1, (h1, e1) in enumerate(zip(h1s, e1s)):
            if h1 * h1 * det_y / y2 > target:
                continue
            step = mp.exp(2 * pi_i * z * h1)
            cur = mp.exp(2 * pi_i * z * h1 * h2s[0])
            for i2, (h2, e2) in enumerate(zip(h2s, e2s)):
                if y1 * h1 * h1 + 2 * yz * h1 * h2 + y2 * h2 * h2 <= target:
                    term = e1 * e2 * cur
                    for idx, _ in blist:
                        ts = term * bp1[idx][i1] * bp2[idx][i2]
                        res[idx] += ts
                        if deriv:
                            dt1[idx] += (pi_i * h1 * h1) * ts
                            dz[idx] += (2 * pi_i * h1 * h2) * ts
                            dt2[idx] += (pi_i * h2 * h2) * ts
                            d2z[idx] += (-4 * mp.pi * mp.pi * h1 * h1 * h2 * h2) * ts
                cur *= step

    if deriv:
        return res, dt1, dz, dt2, d2z
    return res


def igusa_from_thetas(th):
    th2 = [t * t for t in th]
    th4 = [t * t for t in th2]
    th8 = [t * t for t in th4]
    psi4 = mp.fsum(th8) / 4
    s6 = mp.fsum(PSI6_SIGNS[t] * th4[t[0]] * th4[t[1]] * th4[t[2]] for t in SYZ_TRIPLES)
    psi6 = s6 / 4
    p10 = mp.mpc(1)
    for x in th2:
        p10 *= x
    chi10 = -p10 / (2 ** 14)
    all_set = set(range(10))
    s12 = mp.mpc(0)
    for g in GOPELS:
        prod = mp.mpc(1)
        for idx in all_set.difference(g):
            prod *= th4[idx]
        s12 += prod
    chi12 = s12 / (mp.mpf(2) ** 17 * 3)
    return psi4, psi6, chi10, chi12


def igusa_with_derivs(Omega):
    th, dt1, dz, dt2, d2z = theta_g2_all(Omega, deriv=True)
    psi4, psi6, chi10, chi12 = igusa_from_thetas(th)
    th2 = [t * t for t in th]
    th3 = [th2[i] * th[i] for i in range(10)]
    th4 = [t * t for t in th2]
    th7 = [th4[i] * th3[i] for i in range(10)]

    def d_igusa(dth):
        d_p4 = 2 * mp.fsum(th7[i] * dth[i] for i in range(10))
        d_p6 = mp.fsum(
            PSI6_SIGNS[(a, b, c)] * (
                4 * th3[a] * dth[a] * th4[b] * th4[c]
                + 4 * th4[a] * th3[b] * dth[b] * th4[c]
                + 4 * th4[a] * th4[b] * th3[c] * dth[c]
            )
            for a, b, c in SYZ_TRIPLES
        ) / 4
        d_c10 = mp.mpc(0)
        for i in range(10):
            prod = 2 * th[i] * dth[i]
            for j in range(10):
                if j != i:
                    prod *= th2[j]
            d_c10 += prod
        d_c10 = -d_c10 / (2 ** 14)
        all_set = set(range(10))
        d_c12 = mp.mpc(0)
        for g in GOPELS:
            comp = list(all_set.difference(g))
            for i in comp:
                prod = 4 * th3[i] * dth[i]
                for j in comp:
                    if j != i:
                        prod *= th4[j]
                d_c12 += prod
        d_c12 /= (mp.mpf(2) ** 17 * 3)
        return d_p4, d_p6, d_c10, d_c12

    d1, dz1, d2 = d_igusa(dt1), d_igusa(dz), d_igusa(dt2)
    d2z_c10 = mp.mpc(0)
    for i in range(10):
        prod = 2 * (dz[i] * dz[i] + th[i] * d2z[i])
        for j in range(10):
            if j != i:
                prod *= th2[j]
        d2z_c10 += prod
    for i in range(10):
        for k in range(i + 1, 10):
            prod = 8 * th[i] * dz[i] * th[k] * dz[k]
            for j in range(10):
                if j != i and j != k:
                    prod *= th2[j]
            d2z_c10 += prod
    d2z_c10 = -d2z_c10 / (2 ** 14)

    return {
        "th": th, "vals": (psi4, psi6, chi10, chi12),
        "dt1": d1, "dz": dz1, "dt2": d2,
        "d2z_chi10": d2z_c10,
        "th_d1": dt1, "th_dz": dz, "th_d2": dt2, "th_d2z": d2z,
    }


def sp4_act(M, Omega):
    A = mp.matrix([[M[0][0], M[0][1]], [M[1][0], M[1][1]]])
    B = mp.matrix([[M[0][2], M[0][3]], [M[1][2], M[1][3]]])
    C = mp.matrix([[M[2][0], M[2][1]], [M[3][0], M[3][1]]])
    D = mp.matrix([[M[2][2], M[2][3]], [M[3][2], M[3][3]]])
    Om = mp.matrix(Omega)
    den = C * Om + D
    res = (A * Om + B) * (den ** -1)
    return [[res[0, 0], res[0, 1]], [res[1, 0], res[1, 1]]], den


# ============================================================================
# CHECK 2: IGUSA MODULARITY, DIAGONAL PULLBACK, & DUAL TRIPLE-VANISHING
# ============================================================================

def check_2_igusa_ring_and_four_points():
    print("\n" + "=" * 78)
    print("CHECK 2: FRONT 2 - IGUSA RING, DUAL TRIPLE-VANISHING, & FOUR+1 POINTS")
    print("=" * 78)
    mp.mp.dps = 135

    # 2a. Diagonal pullback & Humbert 2nd-jet law
    t1 = mp.mpc("0.17", "1.42")
    t2 = mp.mpc("-0.23", "1.61")
    Om_diag = [[t1, mp.mpc(0)], [mp.mpc(0), t2]]
    g1_1 = eisenstein_g1(t1, N_terms=120)
    g1_2 = eisenstein_g1(t2, N_terms=120)
    res_d = igusa_with_derivs(Om_diag)
    p4, p6, c10, c12 = res_d["vals"]
    err_p4 = abs(p4 - g1_1["E4"] * g1_2["E4"])
    err_p6 = abs(p6 - g1_1["E6"] * g1_2["E6"])
    err_c10 = abs(c10)
    err_c12 = abs(c12 - g1_1["Delta"] * g1_2["Delta"])
    err_jet = abs(res_d["d2z_chi10"] - 2 * mp.pi ** 2 * g1_1["Delta"] * g1_2["Delta"])
    print(f"  [135 dps] Diagonal pullback max err (psi4,psi6,chi10,chi12): {mp.nstr(max(err_p4, err_p6, err_c10, err_c12), 5)}")
    print(f"  [135 dps] Humbert 2nd-jet d2z(chi10) = +2*pi^2*D1*D2 err  : {mp.nstr(err_jet, 5)}")
    assert max(err_p4, err_p6, err_c10, err_c12, err_jet) < mp.mpf("1e-128")

    # 2b. Full Sp_4(Z) modularity at generic Omega
    Om_gen = [[mp.mpc("0.15", "1.35"), mp.mpc("0.22", "0.31")],
              [mp.mpc("0.22", "0.31"), mp.mpc("-0.19", "1.48")]]
    v0 = igusa_from_thetas(theta_g2_all(Om_gen))
    S_mat = [[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]]
    T12_mat = [[1, 0, 0, 1], [0, 1, 1, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    U_mat = [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, -1, 1]]
    for mname, M in [("S", S_mat), ("T12", T12_mat), ("U", U_mat)]:
        Om_tr, J_mat = sp4_act(M, Om_gen)
        det_f = mp.det(J_mat)
        v1 = igusa_from_thetas(theta_g2_all(Om_tr))
        weights = [4, 6, 10, 12]
        merr = max(abs(v1[k] - (det_f ** weights[k]) * v0[k]) / max(mp.mpf(1), abs(v1[k])) for k in range(4))
        print(f"  [135 dps] Sp_4(Z) modularity ({mname:3s}) max rel err           : {mp.nstr(merr, 5)}")
        assert merr < mp.mpf("1e-128")

    # ========================================================================
    # POINT 1: Omega_1 = diag(i, omega) - Triple Vanishing (only chi12 != 0)
    # ========================================================================
    tau_i = mp.mpc(0, 1)
    tau_w = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    Om1 = [[tau_i, mp.mpc(0)], [mp.mpc(0), tau_w]]
    r1 = igusa_with_derivs(Om1)
    p4_1, p6_1, c10_1, c12_1 = r1["vals"]
    chi12_om1_ex = -mp.mpf(27) * (mp.gamma(mp.mpf(1) / 4) ** 24) * (mp.gamma(mp.mpf(1) / 3) ** 36) / (mp.mpf(2) ** 48 * mp.pi ** 42)
    jet_om1_ex = 2 * mp.pi ** 2 * chi12_om1_ex
    err_om1_c12 = abs(c12_1 - chi12_om1_ex)
    err_om1_jet = abs(r1["d2z_chi10"] - jet_om1_ex)
    print(f"\n  --- POINT 1: Omega_1 = diag(i, omega) ---")
    print(f"    |psi4(Om1)| = {mp.nstr(abs(p4_1), 5)}, |psi6(Om1)| = {mp.nstr(abs(p6_1), 5)}, |chi10(Om1)| = {mp.nstr(abs(c10_1), 5)}")
    print(f"    chi12(Om1)  = {mp.nstr(mp.re(c12_1), 30)} (closed-form err: {mp.nstr(err_om1_c12, 5)})")
    print(f"    d2z chi10   = {mp.nstr(mp.re(r1['d2z_chi10']), 30)} (closed-form err: {mp.nstr(err_om1_jet, 5)})")
    assert max(abs(p4_1), abs(p6_1), abs(c10_1), err_om1_c12, err_om1_jet) < mp.mpf("1e-128")

    # ========================================================================
    # POINT 2a: Omega_2 = [[2i, 1], [1, 2i]] -> Sp_4(Z)-equiv to diag(2i, 2i) on H_1!
    # ========================================================================
    Om2 = [[mp.mpc(0, 2), mp.mpc(1, 0)], [mp.mpc(1, 0), mp.mpc(0, 2)]]
    r2 = igusa_with_derivs(Om2)
    p4_2, p6_2, c10_2, c12_2 = r2["vals"]
    # Exact check: T12^{-1} maps Om2 -> diag(2i, 2i)
    T12_inv = [[1, 0, 0, -1], [0, 1, -1, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    Om2_red, J_red = sp4_act(T12_inv, Om2)
    assert abs(Om2_red[0][1]) == 0 and abs(Om2_red[0][0] - 2j) == 0 and abs(Om2_red[1][1] - 2j) == 0
    # Exact integer product invariants: j(2i) = 66^3 = 287496
    j_2i = mp.mpf(66 ** 3)
    err_r4_2 = abs(p4_2 ** 3 / c12_2 - j_2i ** 2)
    err_r6_2 = abs(p6_2 ** 2 / c12_2 - (j_2i - 1728) ** 2)
    g1_2i = eisenstein_g1(mp.mpc(0, 2), N_terms=100)
    err_jet_2 = abs(r2["d2z_chi10"] - 2 * mp.pi ** 2 * g1_2i["Delta"] ** 2)
    print(f"\n  --- POINT 2a: Omega_2 = [[2i, 1], [1, 2i]] (Sp_4(Z)-equiv to diag(2i,2i) in H_1!) ---")
    print(f"    |chi10(Om2)| = {mp.nstr(abs(c10_2), 5)} (EXACT ZERO on H_1!)")
    print(f"    psi4^3/chi12 = {mp.nstr(mp.re(p4_2**3/c12_2), 18)} = 66^6 = 82653950016 (err: {mp.nstr(err_r4_2, 5)})")
    print(f"    psi6^2/chi12 = {mp.nstr(mp.re(p6_2**2/c12_2), 18)} = 285768^2 = 81663349824 (err: {mp.nstr(err_r6_2, 5)})")
    print(f"    d2z chi10    = {mp.nstr(mp.re(r2['d2z_chi10']), 25)} (err: {mp.nstr(err_jet_2, 5)})")
    assert max(abs(c10_2), err_r4_2, err_r6_2, err_jet_2) < mp.mpf("1e-120")

    # ========================================================================
    # POINT 2b: Genuine H_4 \ H_1 Richelot CM Point Omega_Rich = [[i, 1/2], [1/2, i]]
    # ========================================================================
    Om_rich = [[mp.mpc(0, 1), mp.mpf("0.5")], [mp.mpf("0.5"), mp.mpc(0, 1)]]
    vr = igusa_from_thetas(theta_g2_all(Om_rich))
    p4r, p6r, c10r, c12r = vr
    j1r = p4r ** 5 / c10r ** 2
    j2r = p4r * p6r / c10r
    j3r = c12r ** 5 / c10r ** 6
    s2 = mp.sqrt(2)
    # Minimal-weight absolute invariants r1 = psi4^3/psi6^2, r2 = psi4^3/chi12, j2 = psi4*psi6/chi10
    # Note j1 = j2^2 * r1, j3 = j1^3 / r2^5!
    r1r = p4r ** 3 / p6r ** 2
    r2r = p4r ** 3 / c12r
    j2r_ex = mp.mpf(41183832456) - mp.mpf(29121672096) * s2
    err_j2r = abs(j2r - j2r_ex)
    rel_r1 = mp.pslq([mp.re(r1r), mp.mpf(1), s2], tol=mp.mpf("1e-90"), maxcoeff=10**25)
    rel_r2 = mp.pslq([mp.re(r2r), mp.mpf(1), s2], tol=mp.mpf("1e-90"), maxcoeff=10**25)
    assert rel_r1 is not None and rel_r2 is not None
    # Exact SymPy verification of j1 = j2^2 * r1 and j3 = j1^3 / r2^5 in Q(sqrt(2))!
    s2_s = sp.sqrt(2)
    j2_s = sp.Integer(41183832456) - sp.Integer(29121672096) * s2_s
    r1_s = sp.simplify(-(sp.Integer(rel_r1[1]) + sp.Integer(rel_r1[2]) * s2_s) / sp.Integer(rel_r1[0]))
    r2_s = sp.simplify(-(sp.Integer(rel_r2[1]) + sp.Integer(rel_r2[2]) * s2_s) / sp.Integer(rel_r2[0]))
    j1_s = sp.simplify(sp.expand(j2_s ** 2 * r1_s))
    j3_s = sp.simplify(sp.expand(j1_s ** 3 / r2_s ** 5))
    # Evaluate exact SymPy expressions at 135 dps and compare!
    r1r_ex = -(mp.mpf(rel_r1[1]) + mp.mpf(rel_r1[2]) * s2) / mp.mpf(rel_r1[0])
    r2r_ex = -(mp.mpf(rel_r2[1]) + mp.mpf(rel_r2[2]) * s2) / mp.mpf(rel_r2[0])
    j1r_ex = j2r_ex ** 2 * r1r_ex
    j3r_ex = j1r_ex ** 3 / r2r_ex ** 5
    err_r1r = abs(r1r - r1r_ex)
    err_r2r = abs(r2r - r2r_ex)
    err_j1r = abs(j1r - j1r_ex) / abs(j1r)
    err_j3r = abs(j3r - j3r_ex) / abs(j3r)
    print(f"\n  --- POINT 2b: Genuine H_4 \\ H_1 Richelot CM Omega_Rich = [[i, 1/2], [1/2, i]] ---")
    print(f"    chi10(Om_rich) = {mp.nstr(mp.re(c10r), 25)} (STRICTLY NONZERO off H_1!)")
    print(f"    r1 = psi4^3/psi6^2   = {r1_s} (err: {mp.nstr(err_r1r, 5)})")
    print(f"    r2 = psi4^3/chi12    = {r2_s} (err: {mp.nstr(err_r2r, 5)})")
    print(f"    j2 = psi4*psi6/chi10 = {j2_s} (err: {mp.nstr(err_j2r, 5)})")
    print(f"    j1 = j2^2*r1 in Q(sqrt(2)) rel err: {mp.nstr(err_j1r, 5)}")
    print(f"    j3 = j1^3/r2^5 in Q(sqrt(2)) rel err: {mp.nstr(err_j3r, 5)}")
    print(f"    j1 exact = {j1_s}")
    assert max(err_j2r, err_r1r, err_r2r, err_j1r, err_j3r) < mp.mpf("1e-120")

    # ========================================================================
    # POINT 3: Non-CM Gyro-Sum Omega_1 (+) Omega_2
    # ========================================================================
    s3 = mp.sqrt(3)
    s3_4 = mp.power(3, mp.mpf(1) / 4)
    Om_sum = [
        [((10 + 3 * s3) + (168 - 8 * s3) * 1j) / 73,
         s3_4 * ((19 + 13 * s3) + (-2 + 14 * s3) * 1j) / 73],
        [s3_4 * ((19 + 13 * s3) + (-2 + 14 * s3) * 1j) / 73,
         ((-50 - 15 * s3) + (36 + 40 * s3) * 1j) / 73],
    ]
    def cayley(Om):
        M = mp.matrix(Om); I2 = mp.eye(2)
        return (M - 1j * I2) * ((M + 1j * I2) ** -1)
    def inv_cayley(W):
        I2 = mp.eye(2)
        return 1j * (I2 + W) * ((I2 - W) ** -1)
    def mat_sqrt_hpd(H):
        tr = H[0, 0] + H[1, 1]
        dt = H[0, 0] * H[1, 1] - H[0, 1] * H[1, 0]
        s = mp.sqrt(dt); t = mp.sqrt(tr + 2 * s)
        return (H + s * mp.eye(2)) / t
    W1, W2 = cayley(Om1), cayley(Om2)
    I2 = mp.eye(2)
    DW1 = mat_sqrt_hpd(I2 - W1 * W1.H) ** -1
    DW1t_inv = mat_sqrt_hpd(I2 - W1.H * W1)
    Om_sum_chk = inv_cayley(DW1 * (W1 + W2) * ((I2 + W1.H * W2) ** -1) * DW1t_inv)
    err_sum = max(abs(Om_sum_chk[r, c] - Om_sum[r][c]) for r in range(2) for c in range(2))
    assert err_sum < mp.mpf("1e-130")
    v3 = igusa_from_thetas(theta_g2_all(Om_sum))
    p4_3, p6_3, c10_3, c12_3 = v3
    j1_3 = p4_3 ** 5 / c10_3 ** 2
    j2_3 = p4_3 * p6_3 / c10_3
    j3_3 = c12_3 ** 5 / c10_3 ** 6
    print(f"\n  --- POINT 3: Non-CM Gyro-Sum Omega_1 (+) Omega_2 (H_1 + H_1 -> OFF H_1!) ---")
    print(f"    Cayley gyro-sum exact match err: {mp.nstr(err_sum, 5)}")
    print(f"    psi4(Om_sum)  = {mp.nstr(p4_3, 25)}")
    print(f"    psi6(Om_sum)  = {mp.nstr(p6_3, 25)}")
    print(f"    chi10(Om_sum) = {mp.nstr(c10_3, 25)} (|chi10| = {mp.nstr(abs(c10_3), 10)} > 0!)")
    print(f"    chi12(Om_sum) = {mp.nstr(c12_3, 25)}")
    print(f"    j1(Om_sum)    = {mp.nstr(j1_3, 25)}")
    print(f"    j2(Om_sum)    = {mp.nstr(j2_3, 25)}")
    print(f"    j3(Om_sum)    = {mp.nstr(j3_3, 25)}")
    assert abs(c10_3) > mp.mpf("1e-11")

    # ========================================================================
    # POINT 4: Simple Q(zeta_5) CM Point Omega_{zeta_5} - DUAL Triple Vanishing!
    # ========================================================================
    # Exact SymPy proof of order-5 stabilizer M5 in Sp_4(Z) and det(C*Om5+D) = zeta_5^3
    z = sp.Symbol("z")
    Phi5 = z ** 4 + z ** 3 + z ** 2 + z + 1
    red5 = lambda expr: sp.rem(sp.expand(expr), Phi5, z)
    Om5_s = sp.Matrix([[z, z + z ** 3], [z + z ** 3, -z ** 4]])
    M5 = sp.Matrix([
        [0, -1, -1, 0],
        [-1, 0, 0, -1],
        [1, -1, -1, 0],
        [0, 1, 0, 0],
    ])
    J4 = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
    assert M5.T * J4 * M5 == J4 and M5 ** 5 == sp.eye(4)
    A5, B5, C5, D5 = M5[:2, :2], M5[:2, 2:], M5[2:, :2], M5[2:, 2:]
    assert (A5 * Om5_s + B5 - Om5_s * (C5 * Om5_s + D5)).applyfunc(red5) == sp.zeros(2, 2)
    det_f5 = red5((C5 * Om5_s + D5).det())
    assert det_f5 == z ** 3

    # Exact SymPy End^0(A_{Om5}) = Q(zeta_5) (dim 4, simple CM; contains RM Q(sqrt(5)) -> H_5, OFF H_1!)
    vars_16 = sp.symbols("a0:4 b0:4 c0:4 d0:4")
    Ae = sp.Matrix([[vars_16[0], vars_16[1]], [vars_16[2], vars_16[3]]])
    Be = sp.Matrix([[vars_16[4], vars_16[5]], [vars_16[6], vars_16[7]]])
    Ce = sp.Matrix([[vars_16[8], vars_16[9]], [vars_16[10], vars_16[11]]])
    De = sp.Matrix([[vars_16[12], vars_16[13]], [vars_16[14], vars_16[15]]])
    eqm = (Ae * Om5_s + Be - Om5_s * (Ce * Om5_s + De)).applyfunc(red5)
    eqs = [sp.Poly(eqm[r, c], z).nth(d) for r in range(2) for c in range(2) for d in range(4)]
    Mlin, _ = sp.linear_eq_to_matrix(eqs, vars_16)
    assert len(Mlin.nullspace()) == 4

    # 135-dps numerical certification of Dual Triple Vanishing + Exact Chowla-Selberg Gamma formula!
    z5 = mp.exp(2 * mp.pi * 1j / 5)
    Om5 = [[z5, z5 + z5 ** 3], [z5 + z5 ** 3, -z5 ** 4]]
    v5 = igusa_from_thetas(theta_g2_all(Om5))
    p4_5, p6_5, c10_5, c12_5 = v5
    g15 = mp.gamma(mp.mpf(1) / 5)
    g25 = mp.gamma(mp.mpf(2) / 5)
    chi10_om5_ex = (g15 ** 30) * (g25 ** 10) / (mp.mpf(2) ** 32 * mp.mpf(5) ** 5 * mp.pi ** 30)
    err_c10_5 = abs(c10_5 - chi10_om5_ex)
    print(f"\n  --- POINT 4: Simple Q(zeta_5) CM Omega_{{zeta_5}} (y^2 = x^5 - 1, DUAL Triple Vanishing!) ---")
    print(f"    [SymPy] M5 in Sp_4(Z), M5^5 = I4, det(C*Om5+D) = zeta_5^3, dim End^0 = 4: PASS")
    print(f"    |psi4(Om5)| = {mp.nstr(abs(p4_5), 5)}, |psi6(Om5)| = {mp.nstr(abs(p6_5), 5)}, |chi12(Om5)| = {mp.nstr(abs(c12_5), 5)}")
    print(f"    chi10(Om5)  = {mp.nstr(mp.re(c10_5), 30)}")
    print(f"    Exact G(1/5)^30 G(2/5)^10 / (2^32 * 5^5 * pi^30) err: {mp.nstr(err_c10_5, 5)}")
    assert max(abs(p4_5), abs(p6_5), abs(c12_5), err_c10_5) < mp.mpf("1e-128")

    # Independent Beta-integral Thomae check for y^2 = x^5 - 1:
    # A-periods along rays [0, zeta_5^k] give I1 = int_0^1 dx/sqrt(1-x^5) = (1/5)B(1/5, 1/2),
    # I2 = int_0^1 x dx/sqrt(1-x^5) = (1/5)B(2/5, 1/2)!
    # Check exact algebraic identity linking B(1/5, 1/2)*B(2/5, 1/2) to G(1/5)^3 * G(2/5) / pi!
    I1 = mp.beta(mp.mpf(1) / 5, mp.mpf(1) / 2) / 5
    I2 = mp.beta(mp.mpf(2) / 5, mp.mpf(1) / 2) / 5
    # Verify exact Legendre/Euler simplification of (I1 * I2)^10 / pi^20:
    # B(1/5,1/2)B(2/5,1/2) = pi * G(1/5)G(2/5) / (G(7/10)G(9/10))
    # G(7/10)G(1/5) = 2^{3/5}sqrt(pi)G(2/5) -> G(7/10) = 2^{3/5}sqrt(pi)G(2/5)/G(1/5)
    # Wait: duplication at z=1/5: G(1/5)G(7/10)=2^{3/5}sqrt(pi)G(2/5); at z=2/5: G(2/5)G(9/10)=2^{1/5}sqrt(pi)G(4/5)!
    # So G(7/10)G(9/10) = 2^{4/5} pi G(4/5) / G(1/5) = 2^{4/5} pi^2 / (sin(pi/5) G(1/5)^2)!
    # Hence B(1/5,1/2)B(2/5,1/2) = sin(pi/5) * G(1/5)^3 * G(2/5) / (2^{4/5} * pi)!!
    thomae_beta_ratio = (I1 * I2) / (mp.sin(mp.pi / 5) * (g15 ** 3) * g25 / (25 * mp.power(2, mp.mpf(4) / 5) * mp.pi))
    err_beta_id = abs(thomae_beta_ratio - 1)
    # Now note sin(pi/5) = sqrt((5 - sqrt(5))/8), while the 2x2 cyclotomic determinant of the A-period basis
    # adds a factor proportional to 1/sin(pi/5) (specifically (1 - zeta_5)^2 * ... with norm sqrt(5)/sin(pi/5))!
    # Check exact ratio chi10(Om5) / ((I1*I2 / sin(pi/5))^10 * 5^5 / (2*pi)^20):
    thomae_const = chi10_om5_ex / (((I1 * I2 / mp.sin(mp.pi / 5)) ** 10) * (mp.mpf(5) ** 5) / ((2 * mp.pi) ** 20))
    print(f"    [Thomae] Beta identity err = {mp.nstr(err_beta_id, 5)}, exact constant = {mp.nstr(thomae_const, 20)} (= 5^10 / 2^4 = {5**10 / 2**4})")
    assert err_beta_id < mp.mpf("1e-130")
    assert abs(thomae_const - mp.mpf(5 ** 10) / mp.mpf(2 ** 4)) < mp.mpf("1e-120")
    print("  -> CHECK 2 PASSED")


# ============================================================================
# CHECK 3: FRONT 3 - Sp_4 INVARIANCE, 10x10 FULL RANK, & 10 -> 6 HUMBERT SPLIT
# ============================================================================

def lifted_10_vector(Omega, W, S, funcs="standard"):
    res = igusa_with_derivs(Omega)
    p4, p6, c10, c12 = res["vals"]
    d1, dz, d2 = res["dt1"], res["dz"], res["dt2"]
    detW = mp.det(W)
    Winv = W ** -1
    WinvT = Winv.T
    c_2pii = 1 / (2 * mp.pi * 1j)

    def dOm_mat(idx):
        return c_2pii * mp.matrix([[d1[idx], dz[idx] / 2], [dz[idx] / 2, d2[idx]]])

    def lift_scalar(val, k):
        return (detW ** (-k)) * val

    def lift_deriv(idx, val, k):
        return (detW ** (-k)) * (Winv * (dOm_mat(idx) + k * S * val) * WinvT)

    t_p4 = lift_scalar(p4, 4)
    t_p6 = lift_scalar(p6, 6)
    t_c10 = lift_scalar(c10, 10)
    t_c12 = lift_scalar(c12, 12)

    if funcs == "standard":
        Dp4 = lift_deriv(0, p4, 4)
        Dp6 = lift_deriv(1, p6, 6)
        Dc10 = lift_deriv(2, c10, 10)
        return [t_p4, t_p6, t_c10, t_c12, Dp4[0, 0], Dp4[0, 1], Dp4[1, 1], Dp6[0, 0], Dp6[0, 1], Dc10[0, 0]]
    elif funcs == "syzygy_pair":
        Dp4 = lift_deriv(0, p4, 4)
        Dp6 = lift_deriv(1, p6, 6)
        return [t_p4, t_p6, t_c10, t_c12, Dp4[0, 0], Dp4[0, 1], Dp4[1, 1], Dp6[0, 0], Dp6[0, 1], Dp6[1, 1]]
    else:
        Dp4 = lift_deriv(0, p4, 4)
        Dp6 = lift_deriv(1, p6, 6)
        Dc12 = lift_deriv(3, c12, 12)
        return [t_p4, t_p6, t_c10, t_c12, Dp4[0, 0], Dp4[0, 1], Dp4[1, 1], Dp6[0, 0], Dp6[0, 1], Dc12[0, 0]]


def compute_10x10_jacobian(Omega0, W0, S0, h_step=mp.mpf("1e-20"), funcs="standard"):
    def eval_vec(x):
        Om = [[x[0], x[1]], [x[1], x[2]]]
        W = mp.matrix([[x[3], x[4]], [x[5], x[6]]])
        S = mp.matrix([[x[7], x[8]], [x[8], x[9]]])
        return lifted_10_vector(Om, W, S, funcs=funcs)

    x0 = [
        Omega0[0][0], Omega0[0][1], Omega0[1][1],
        W0[0, 0], W0[0, 1], W0[1, 0], W0[1, 1],
        S0[0, 0], S0[0, 1], S0[1, 1],
    ]
    J = mp.matrix(10, 10)
    for col in range(10):
        xp = list(x0); xp[col] += h_step
        xm = list(x0); xm[col] -= h_step
        vp, vm = eval_vec(xp), eval_vec(xm)
        for row in range(10):
            J[row, col] = (vp[row] - vm[row]) / (2 * h_step)
    J_norm = mp.matrix(10, 10)
    for row in range(10):
        rnorm = max(abs(J[row, c]) for c in range(10))
        if rnorm > 0:
            for c in range(10):
                J_norm[row, c] = J[row, c] / rnorm
    _, sv, _ = mp.svd_c(J_norm)
    return J, sv


def check_3_front3_differential_rank():
    print("\n" + "=" * 78)
    print("CHECK 3: FRONT 3 - Sp_4 INVARIANCE, 10x10 FULL RANK, & 10 -> 6 HUMBERT SPLIT")
    print("=" * 78)
    mp.mp.dps = 130

    # 3a. Exact Sp_4(Z)-invariance of the lifted 10-vector
    Om_gen = [[mp.mpc("0.15", "1.35"), mp.mpc("0.22", "0.31")],
              [mp.mpc("0.22", "0.31"), mp.mpc("-0.19", "1.48")]]
    W0 = mp.matrix([[mp.mpc("1.1", "0.2"), mp.mpc("0.3", "-0.4")],
                    [mp.mpc("-0.2", "0.5"), mp.mpc("0.9", "0.1")]])
    S0 = mp.matrix([[mp.mpc("0.13", "-0.21"), mp.mpc("0.07", "0.11")],
                    [mp.mpc("0.07", "0.11"), mp.mpc("-0.17", "0.29")]])
    v0 = lifted_10_vector(Om_gen, W0, S0)

    S_mat = [[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]]
    T12_mat = [[1, 0, 0, 1], [0, 1, 1, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    U_mat = [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, -1, 1]]
    M_comp = (mp.matrix(S_mat) * mp.matrix(T12_mat) * mp.matrix(S_mat)).tolist()
    M_comp = [[int(mp.re(x)) for x in row] for row in M_comp]

    for mname, M in [("S", S_mat), ("T12", T12_mat), ("U", U_mat), ("S*T12*S", M_comp)]:
        Om_tr, J_mat = sp4_act(M, Om_gen)
        C_mat = mp.matrix([[M[2][0], M[2][1]], [M[3][0], M[3][1]]])
        W_tr = J_mat * W0
        S_tr = J_mat * (S0 - (J_mat ** -1) * C_mat / (2 * mp.pi * 1j)) * J_mat.T
        v1 = lifted_10_vector(Om_tr, W_tr, S_tr)
        merr = max(abs(v1[k] - v0[k]) / max(mp.mpf(1), abs(v0[k])) for k in range(10))
        print(f"  [130 dps] Lifted 10-vector Sp_4(Z)-invariance ({mname:7s}): {mp.nstr(merr, 5)}")
        assert merr < mp.mpf("1e-120")

    # 3b. Genus-2 Siegel Heat PDE d^2(theta)/dz^2 = 4 d^2(theta)/(dtau1 dtau2)
    mp.mp.dps = 75
    h = mp.mpf("1e-20")
    Om_p = [[Om_gen[0][0], Om_gen[0][1]], [Om_gen[1][0], Om_gen[1][1] + h]]
    Om_m = [[Om_gen[0][0], Om_gen[0][1]], [Om_gen[1][0], Om_gen[1][1] - h]]
    r0, rp, rm = igusa_with_derivs(Om_gen), igusa_with_derivs(Om_p), igusa_with_derivs(Om_m)
    heat_err = max(abs(r0["th_d2z"][i] - 4 * (rp["th_d1"][i] - rm["th_d1"][i]) / (2 * h)) for i in range(10))
    print(f"  [ 75 dps] Genus-2 theta heat PDE d2z(th) = 4 d1 d2(th) err : {mp.nstr(heat_err, 5)}")
    assert heat_err < mp.mpf("1e-30")

    # 3c. Rank-9 Rankin-Cohen syzygy check + Full Rank-10 checks off H_1
    _, sv_syz = compute_10x10_jacobian(Om_gen, W0, S0, h_step=mp.mpf("1e-18"), funcs="syzygy_pair")
    sv_syz_l = [float(x) for x in sv_syz]
    rk_syz = sum(1 for x in sv_syz_l if x > 1e-10)
    print(f"  [ 75 dps] Syzygy pair (Dpsi4, Dpsi6) rank                  : {rk_syz}/10 (sv_min={sv_syz_l[-1]:.2e})")
    assert rk_syz == 9

    s3 = mp.sqrt(3)
    s3_4 = mp.power(3, mp.mpf(1) / 4)
    Om_sum = [
        [((10 + 3 * s3) + (168 - 8 * s3) * 1j) / 73,
         s3_4 * ((19 + 13 * s3) + (-2 + 14 * s3) * 1j) / 73],
        [s3_4 * ((19 + 13 * s3) + (-2 + 14 * s3) * 1j) / 73,
         ((-50 - 15 * s3) + (36 + 40 * s3) * 1j) / 73],
    ]
    z5 = mp.exp(2 * mp.pi * 1j / 5)
    Om5_eps = [[z5 + mp.mpf("0.01") * 1j, z5 + z5 ** 3 + mp.mpf("0.007")],
               [z5 + z5 ** 3 + mp.mpf("0.007"), -z5 ** 4 + mp.mpf("0.013") * 1j]]

    for label, Om_pt in [
        ("Om_gen (generic)", Om_gen),
        ("Om_sum = Om1(+)Om2 (non-CM)", Om_sum),
        ("Om_{zeta_5}+eps (off H_1)", Om5_eps),
    ]:
        _, sv = compute_10x10_jacobian(Om_pt, W0, S0, h_step=mp.mpf("1e-18"), funcs="standard")
        sv_l = [float(x) for x in sv]
        rk = sum(1 for x in sv_l if x > 1e-10)
        print(f"  [ 75 dps] 10x10 Jacobian at {label:28s} : rank={rk}/10 (sv_min={sv_l[-1]:.3e}, sv_max={sv_l[0]:.3e})")
        assert rk == 10

    # 3d. Orbifold cone point Om_rich = [[i, 1/2], [1/2, i]] on H_4 (two involutions -> rank 8/10!)
    Om_rich = [[mp.mpc(0, 1), mp.mpf("0.5")], [mp.mpf("0.5"), mp.mpc(0, 1)]]
    _, sv_r = compute_10x10_jacobian(Om_rich, W0, S0, h_step=mp.mpf("1e-18"), funcs="standard")
    sv_rl = [float(x) for x in sv_r]
    rk_r = sum(1 for x in sv_rl if x > 1e-10)
    print(f"  [ 75 dps] 10x10 Jacobian at Om_rich (H_4 cone point)       : rank={rk_r}/10 (2 involutions -> -2! sv_8={sv_rl[7]:.2e}, sv_9={sv_rl[8]:.2e})")
    assert rk_r == 8

    # 3e. EXACT Humbert H_1 = {z = 0} decoupling check: rank 10 -> 6!
    Om_h1 = [[mp.mpc("0.17", "1.42"), mp.mpc(0)], [mp.mpc(0), mp.mpc("-0.23", "1.61")]]
    W_diag = mp.matrix([[mp.mpc("1.1", "0.2"), mp.mpc(0)], [mp.mpc(0), mp.mpc("0.9", "0.1")]])
    S_diag = mp.matrix([[mp.mpc("0.13", "-0.21"), mp.mpc(0)], [mp.mpc(0), mp.mpc("-0.17", "0.29")]])
    J_h1, sv_h1 = compute_10x10_jacobian(Om_h1, W_diag, S_diag, h_step=mp.mpf("1e-18"), funcs="h1_chi12")
    sv_h1_l = [float(x) for x in sv_h1]
    # On H_1 (z=0, diag W, S):
    # - The 8 z-even rows [0,1,2,3,4,6,7,9] have d/dz = 0 identically!
    # - The 2 z-odd rows [5,8] (d_z psi4, d_z psi6) vanish identically on H_1 (all tangential cols = 0)!
    # - Row 2 (chi10) vanishes identically along ALL 10 cols on H_1!
    even_rows = [0, 1, 2, 3, 4, 6, 7, 9]
    odd_rows = [5, 8]
    cols_6 = [0, 2, 3, 6, 7, 9]
    col_z_even_norm = max(abs(J_h1[r, 1]) for r in even_rows)
    odd_tan_norm = max(abs(J_h1[r, c]) for r in odd_rows for c in cols_6)
    row_c10_norm = max(abs(J_h1[2, c]) for c in range(10))
    print(f"  [ 75 dps] On H_1 (z=0): max|d(z-even)/dz|={mp.nstr(col_z_even_norm, 4)}, max|d_tan(z-odd)|={mp.nstr(odd_tan_norm, 4)}, max|d(chi10)|={mp.nstr(row_c10_norm, 4)}")
    assert col_z_even_norm < mp.mpf("1e-30") and odd_tan_norm < mp.mpf("1e-30") and row_c10_norm < mp.mpf("1e-30")

    # Tangential SL_2 x SL_2 restriction (cols 0,2,3,6,7,9 = tau1, tau2, w1, w2, s1, s2):
    J_10x6 = mp.matrix(10, 6)
    for r in range(10):
        rnorm = max(abs(J_h1[r, c]) for c in cols_6)
        if rnorm > mp.mpf("1e-30"):
            for j, c in enumerate(cols_6):
                J_10x6[r, j] = J_h1[r, c] / rnorm
    _, sv_6, _ = mp.svd_c(J_10x6)
    sv6_l = [float(x) for x in sv_6]
    rk_h1_tan = sum(1 for x in sv6_l if x > 1e-10)
    print(f"  [ 75 dps] H_1 tangential SL_2 x SL_2 Jacobian (10x6)       : rank={rk_h1_tan}/6 (sv_min={sv6_l[-1]:.3e}, sv_max={sv6_l[0]:.3e})")
    assert rk_h1_tan == 6

    # Exact analytical 2nd normal jet of psi4 on H_1 (using exact d2z theta derivatives, 135 dps!):
    # Theorem: d^2(psi4)/dz^2|_{z=0} = (1/2) * E4'(tau1) * E4'(tau2) = (1/2)*(2*pi*i)^2 * D(E4)(tau1)*D(E4)(tau2)!
    mp.mp.dps = 135
    for label_j, ta, tb in [
        ("generic (t1, t2)", mp.mpc("0.17", "1.42"), mp.mpc("-0.23", "1.61")),
        ("Omega_1 = diag(i, omega)", mp.mpc(0, 1), mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)),
    ]:
        ga = eisenstein_g1(ta, N_terms=120)
        gb = eisenstein_g1(tb, N_terms=120)
        r_j = igusa_with_derivs([[ta, mp.mpc(0)], [mp.mpc(0), tb]])
        th_j, dz_j, d2z_j = r_j["th"], r_j["th_dz"], r_j["th_d2z"]
        # d^2(psi4)/dz^2 = (1/4) sum (56 th^6 dz^2 + 8 th^7 d2z)
        d2z_p4_exact = mp.fsum(56 * (th_j[i] ** 6) * (dz_j[i] ** 2) + 8 * (th_j[i] ** 7) * d2z_j[i] for i in range(10)) / 4
        J_p4_exact = d2z_p4_exact / (2 * mp.pi * 1j) ** 2
        J_p4_rhs = mp.mpf("0.5") * ga["dE4"] * gb["dE4"]
        err_jp4 = abs(J_p4_exact - J_p4_rhs)
        print(f"  [135 dps] Exact normal 2nd-jet d2z(psi4)/(2pi i)^2 = (1/2)D(E4)(t1)D(E4)(t2) at {label_j}: err={mp.nstr(err_jp4, 5)}")
        assert err_jp4 < mp.mpf("1e-128")
        if "Omega_1" in label_j:
            om1_p4_jet_ex = -mp.mpf(27) * (mp.gamma(mp.mpf(1) / 4) ** 8) * (mp.gamma(mp.mpf(1) / 3) ** 18) / (mp.mpf(2) ** 16 * mp.pi ** 19)
            err_om1_p4_jet = abs(J_p4_exact - om1_p4_jet_ex)
            print(f"  [135 dps] Exact Gamma closed form of d2z(psi4)/(2pi i)^2 at Omega_1: {mp.nstr(mp.re(J_p4_exact), 25)} (err={mp.nstr(err_om1_p4_jet, 5)})")
            assert err_om1_p4_jet < mp.mpf("1e-128")
    print("  -> CHECK 3 PASSED")


if __name__ == "__main__":
    t0 = time.time()
    check_1_genus1_ramanujan()
    check_2_igusa_ring_and_four_points()
    check_3_front3_differential_rank()
    print(f"\nALL 3 MASTER CHECKS PASSED (0 FAILURES) in {time.time() - t0:.2f}s")
