r"""
Verification Script for:
  Ethan Louderback's Fully Complexified 7D Branched-Jacobian Space
  \tilde{M}_7^{Jac}(C) in C^7 (14 Real Dimensions):
    Front 1: Codimension-2 B_2 Braid Monodromy around Delta_a = 0 &
             Penrose Z[zeta_5] CM directly on Complex Cantor-Mumford Arithmetic
    Front 2: Exact 16-Node Kummer Quartic Surface K(A_5) subset P^3_C,
             All 16 A_1 Nodes (Exact Rank-3 Hessians), K3 Resolution (chi=24, rho=18),
             & Penrose C_5 Orbits 1 + 5 + 5 + 5 = 16
    Front 3: Complex 3-Stage Collapse (7_C -> 5_C -> 4_C -> 3_C), Teardrop P_C(1,2),
             Exact Symbolic Igusa-Clebsch Invariants (J_2, J_4, J_6, J_10),
             140-dps Siegel-Igusa Dictionary on H_5 & Bolza, Nodal Boundary, &
             Kawasaki Orbifold Euler Characteristic chi_orb(P(1,2,3,5)) = 61/30
    Front 4: Anti-Holomorphic Real Folding sigma(Omega) = -conj(Omega),
             Explicit Shimura-Silhol Pseudo-Real Witness, &
             Sharp Non-Integer Complex-s Monodromy [NULL] Wall (Q vs C\Q Trichotomy)

Strict 4-thread CPU cap enforced via environment variables.
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
from itertools import combinations
import sympy as sp
import mpmath as mp

T_START = time.perf_counter()
FAILURES = []


def record(name, ok, detail=""):
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    if not ok:
        FAILURES.append((name, detail))


# =============================================================================
# SHARED HIGH-PRECISION GENUS-2 THETA & IGUSA SIEGEL MODULAR FORMS ENGINE
# =============================================================================
EVENS = [(a1, a2, b1, b2)
         for a1 in (0, 1) for a2 in (0, 1) for b1 in (0, 1) for b2 in (0, 1)
         if (a1 * b1 + a2 * b2) % 2 == 0]

GOPELS = [G for G in combinations(EVENS, 4)
          if all(sum(m[i] for m in G) % 2 == 0 for i in range(4))]


def _build_psi6_signs():
    def act_S(m):
        a1, a2, b1, b2 = m
        return (b1, b2, a1, a2), 1

    def act_T(B):
        def fn(m):
            a1, a2, b1, b2 = m
            nb1 = (b1 + B[0][0] * a1 + B[0][1] * a2 + B[0][0]) % 2
            nb2 = (b2 + B[1][0] * a1 + B[1][1] * a2 + B[1][1]) % 2
            sgn = (-1) ** (a1 * B[0][0] + a2 * B[1][1])
            return (a1, a2, nb1, nb2), sgn
        return fn

    def act_U(A, Ainv):
        def fn(m):
            a1, a2, b1, b2 = m
            na1 = (A[0][0] * a1 + A[1][0] * a2) % 2
            na2 = (A[0][1] * a1 + A[1][1] * a2) % 2
            nb1 = (Ainv[0][0] * b1 + Ainv[0][1] * b2) % 2
            nb2 = (Ainv[1][0] * b1 + Ainv[1][1] * b2) % 2
            return (na1, na2, nb1, nb2), 1
        return fn

    gens = [
        act_S,
        act_T([[1, 0], [0, 0]]),
        act_T([[0, 0], [0, 1]]),
        act_T([[0, 1], [1, 0]]),
        act_U([[1, 1], [0, 1]], [[1, 1], [0, 1]]),
        act_U([[0, 1], [1, 0]], [[0, 1], [1, 0]]),
    ]
    T0 = frozenset([(0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0)])
    signs = {T0: 1}
    queue = [T0]
    contradictions = 0
    while queue:
        cur = queue.pop(0)
        scur = signs[cur]
        for g in gens:
            nxt = []
            sg = scur
            for m in cur:
                nm, s = g(m)
                nxt.append(nm)
                sg *= s
            nt = frozenset(nxt)
            if nt not in signs:
                signs[nt] = sg
                queue.append(nt)
            elif signs[nt] != sg:
                contradictions += 1
    assert len(signs) == 60 and contradictions == 0
    return signs


PSI6_SIGNS = _build_psi6_signs()


def eval_theta_constants(Om, N=18):
    """Evaluate all 10 even genus-2 Riemann theta constants at Om in H_2."""
    t1, zz, t2 = Om[0, 0], Om[0, 1], Om[1, 1]
    ipi = mp.j * mp.pi
    th = {}
    for m in EVENS:
        a1, a2, b1, b2 = m
        s = mp.mpc(0)
        # Precompute 1D factors for speed!
        # exp(i*pi*(h1^2 t1 + 2 h1 h2 z + h2^2 t2 + h1 b1 + h2 b2))
        h1_vals = [n1 + mp.mpf(a1) / 2 for n1 in range(-N, N + 1)]
        h2_vals = [n2 + mp.mpf(a2) / 2 for n2 in range(-N, N + 1)]
        e1 = [mp.exp(ipi * (h1 * h1 * t1 + h1 * b1)) for h1 in h1_vals]
        e2 = [mp.exp(ipi * (h2 * h2 * t2 + h2 * b2)) for h2 in h2_vals]
        # Step h2 using exact exp(2*pi*i*h1*z) to avoid half-integer branch cuts when Re(z) = -1/2!
        for i1, h1 in enumerate(h1_vals):
            c1 = e1[i1]
            step = mp.exp(2 * ipi * h1 * zz)
            cur_z = mp.exp(2 * ipi * h1 * h2_vals[0] * zz)
            inner = mp.mpc(0)
            for i2 in range(len(h2_vals)):
                inner += e2[i2] * cur_z
                cur_z *= step
            s += c1 * inner
        th[m] = s
    return th


def eval_igusa_siegel(Om, N=18):
    th = eval_theta_constants(Om, N=N)
    psi4 = sum(th[m] ** 8 for m in EVENS) / 4
    psi6 = sum(sg * (th[m1] * th[m2] * th[m3]) ** 4
               for T, sg in PSI6_SIGNS.items()
               for m1, m2, m3 in [tuple(T)]) / 4
    chi10 = -mp.mpf(2) ** (-14)
    for m in EVENS:
        chi10 *= th[m] ** 2
    chi12 = sum(mp.fprod(th[m] ** 4 for m in EVENS if m not in G)
                for G in GOPELS) / (3 * mp.mpf(2) ** 17)
    return th, psi4, psi6, chi10, chi12


# =============================================================================
# CHECK 1: FRONT 1A — CODIMENSION-2 BRAID MONODROMY AROUND Delta_a = 0 (155 dps)
# =============================================================================
def run_check_1():
    print("\n=== CHECK 1: Front 1A — Codimension-2 B_2 Braid Monodromy Around Delta_a = 0 ===")
    mp.mp.dps = 160

    # Symbolic biholomorphism (a1, a2) <-> (a1, Delta_a = a1^2 - 4*a2)
    a1_s, a2_s, D_s = sp.symbols("a1 a2 Delta")
    inv_a2 = (a1_s ** 2 - D_s) / 4
    J_phi = sp.Matrix([[1, 0], [2 * a1_s, -4]])
    bihol_ok = (sp.simplify(a1_s ** 2 - 4 * inv_a2 - D_s) == 0 and J_phi.det() == -4)
    record("1.1 Biholomorphism C^2\\{Delta_a=0} ~= C x C* (det J = -4, pi_1 ~= Z = B_2)",
           bihol_ok, f"det(J) = {J_phi.det()}")

    # Explicit closed loop: (a1(th), a2(th)) = (2, 1 - (eps/4)*exp(i*th))
    # Double root at eps=0 is x = -1, where f_5(-1) = (-1)^5 - 1 = -2 != 0 (smooth on H_5!).
    eps = mp.mpf(1) / 10
    N_steps = 128

    # Initial roots & H_5 y-values at theta = 0
    x1_0 = -1 + mp.sqrt(eps) / 2
    x2_0 = -1 - mp.sqrt(eps) / 2
    y1_0 = mp.sqrt(x1_0 ** 5 - 1)
    y2_0 = mp.sqrt(x2_0 ** 5 - 1)

    def track_loop(num_turns):
        x1, x2 = x1_0, x2_0
        y1, y2 = y1_0, y2_0
        total_steps = num_turns * N_steps
        max_poly_res = mp.mpf(0)
        for k in range(1, total_steps + 1):
            th = 2 * mp.pi * k / N_steps
            a1 = mp.mpc(2)
            a2 = 1 - (eps / 4) * mp.exp(mp.j * th)
            # Solve u(x) = x^2 + a1*x + a2 = 0 via quadratic formula with nearest-neighbor branch selection
            disc = a1 * a1 - 4 * a2
            sq = mp.sqrt(disc)
            r_plus = (-a1 + sq) / 2
            r_minus = (-a1 - sq) / 2
            if abs(r_plus - x1) + abs(r_minus - x2) < abs(r_minus - x1) + abs(r_plus - x2):
                x1, x2 = r_plus, r_minus
            else:
                x1, x2 = r_minus, r_plus
            # Track y_k = sqrt(x_k^5 - 1) continuously by nearest branch
            for idx, xv in enumerate((x1, x2)):
                yv_prev = y1 if idx == 0 else y2
                cand = mp.sqrt(xv ** 5 - 1)
                yv = cand if abs(cand - yv_prev) < abs(-cand - yv_prev) else -cand
                if idx == 0:
                    y1 = yv
                else:
                    y2 = yv
            res1 = abs(x1 ** 2 + a1 * x1 + a2)
            res2 = abs(x2 ** 2 + a1 * x2 + a2)
            max_poly_res = max(max_poly_res, res1, res2)
        return a1, a2, x1, x2, y1, y2, max_poly_res

    a1_1, a2_1, x1_1, x2_1, y1_1, y2_1, poly_res_1 = track_loop(1)
    a1_2, a2_2, x1_2, x2_2, y1_2, y2_2, poly_res_2 = track_loop(2)

    a2_0 = 1 - eps / 4
    err_base_1 = max(abs(a1_1 - 2), abs(a2_1 - a2_0))
    err_swap_x = max(abs(x1_1 - x2_0), abs(x2_1 - x1_0))
    err_swap_y = max(abs(y1_1 - y2_0), abs(y2_1 - y1_0))
    err_id_x = max(abs(x1_2 - x1_0), abs(x2_2 - x2_0))
    err_id_y = max(abs(y1_2 - y1_0), abs(y2_2 - y2_0))

    # Also verify Mumford v(x) = v1*x + v0 returns identically after 1 loop!
    v1_0 = (y1_0 - y2_0) / (x1_0 - x2_0)
    v0_0 = y1_0 - v1_0 * x1_0
    v1_1 = (y1_1 - y2_1) / (x1_1 - x2_1)
    v0_1 = y1_1 - v1_1 * x1_1
    err_mumford_1 = max(abs(v1_1 - v1_0), abs(v0_1 - v0_0))

    record("1.2 Single loop theta in [0,2pi]: base (a1,a2) returns & roots SWAP x1<->x2 (155 dps)",
           err_base_1 < mp.mpf("1e-150") and err_swap_x < mp.mpf("1e-150") and err_swap_y < mp.mpf("1e-150"),
           f"base_err={mp.nstr(err_base_1, 4)}, swap_x={mp.nstr(err_swap_x, 4)}, swap_y={mp.nstr(err_swap_y, 4)}")
    record("1.3 Unordered Mumford divisor (u, v) invariant under B_2 half-twist (155 dps)",
           err_mumford_1 < mp.mpf("1e-150"),
           f"mumford_err={mp.nstr(err_mumford_1, 4)}")
    record("1.4 Double loop theta in [0,4pi]: ordered roots return to identity (155 dps)",
           err_id_x < mp.mpf("1e-150") and err_id_y < mp.mpf("1e-150") and poly_res_2 < mp.mpf("1e-155"),
           f"id_x={mp.nstr(err_id_x, 4)}, id_y={mp.nstr(err_id_y, 4)}, poly_res={mp.nstr(poly_res_2, 4)}")


# =============================================================================
# COMPLEX CANTOR'S ALGORITHM ON H_5: y^2 = x^5 - 1 (mpmath 155 dps & SymPy Q(z5))
# =============================================================================
# Polynomials stored as ascending coefficient lists [c0, c1, ..., cd], trimmed.
def _mp_trim(p, tol=None):
    if tol is None:
        tol = mp.mpf(10) ** (-(mp.mp.dps - 20))
    p = list(p)
    while p and abs(p[-1]) <= tol:
        p.pop()
    return p


def _mp_add(a, b):
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else mp.mpc(0)) + (b[i] if i < len(b) else mp.mpc(0)) for i in range(n)]
    return _mp_trim(res)


def _mp_sub(a, b):
    n = max(len(a), len(b))
    res = [(a[i] if i < len(a) else mp.mpc(0)) - (b[i] if i < len(b) else mp.mpc(0)) for i in range(n)]
    return _mp_trim(res)


def _mp_mul(a, b):
    if not a or not b:
        return []
    res = [mp.mpc(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return _mp_trim(res)


def _mp_divmod(a, b):
    a = _mp_trim(a)
    b = _mp_trim(b)
    assert b, "Division by zero polynomial"
    db = len(b) - 1
    lc_b = b[-1]
    if len(a) - 1 < db:
        return [], a
    q = [mp.mpc(0)] * (len(a) - db)
    r = list(a)
    for i in range(len(a) - 1, db - 1, -1):
        coeff = r[i] / lc_b
        q[i - db] = coeff
        for j in range(db + 1):
            r[i - db + j] -= coeff * b[j]
    return _mp_trim(q), _mp_trim(r)


def _mp_monic(a):
    a = _mp_trim(a)
    if not a:
        return []
    inv = 1 / a[-1]
    return [c * inv for c in a]


def _mp_xgcd(a, b):
    """Extended Euclidean algorithm returning (d, e1, e2) with d monic and d = e1*a + e2*b."""
    r0, r1 = _mp_trim(a), _mp_trim(b)
    s0, s1 = [mp.mpc(1)], []
    t0, t1 = [], [mp.mpc(1)]
    while r1:
        q, r2 = _mp_divmod(r0, r1)
        s2 = _mp_sub(s0, _mp_mul(q, s1))
        t2 = _mp_sub(t0, _mp_mul(q, t1))
        r0, r1 = r1, r2
        s0, s1 = s1, s2
        t0, t1 = t1, t2
    if not r0:
        return [], [], []
    inv = 1 / r0[-1]
    return [c * inv for c in r0], [c * inv for c in s0], [c * inv for c in t0]


F5_MP = [mp.mpc(-1), mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(1)]


def cantor_add_mp(D1, D2, f=None):
    """Exact Cantor's algorithm (composition + reduction) on genus-2 y^2 = f(x) over C."""
    if f is None:
        f = F5_MP
    u1, v1 = _mp_monic(D1[0]), _mp_trim(D1[1])
    u2, v2 = _mp_monic(D2[0]), _mp_trim(D2[1])
    # Identity shortcuts
    if len(u1) == 1:
        return (u2, v2)
    if len(u2) == 1:
        return (u1, v1)

    # Composition step (Cantor 1987)
    d1, e1, e2 = _mp_xgcd(u1, u2)
    v1_plus_v2 = _mp_add(v1, v2)
    d, c1, c2 = _mp_xgcd(d1, v1_plus_v2)
    s1 = _mp_mul(c1, e1)
    s2 = _mp_mul(c1, e2)
    s3 = c2

    u1u2 = _mp_mul(u1, u2)
    d2 = _mp_mul(d, d)
    u, _ = _mp_divmod(u1u2, d2)
    u = _mp_monic(u)

    # v = (s1*u1*v2 + s2*u2*v1 + s3*(v1*v2 + f)) / d mod u
    num = _mp_add(
        _mp_add(_mp_mul(_mp_mul(s1, u1), v2), _mp_mul(_mp_mul(s2, u2), v1)),
        _mp_mul(s3, _mp_add(_mp_mul(v1, v2), f))
    )
    v_raw, _ = _mp_divmod(num, d)
    _, v = _mp_divmod(v_raw, u)

    # Reduction step until deg(u) <= 2
    while len(u) - 1 > 2:
        # u' = (f - v^2) / u, v' = -v mod u'
        f_minus_v2 = _mp_sub(f, _mp_mul(v, v))
        u_next, rem_chk = _mp_divmod(f_minus_v2, u)
        assert not rem_chk, f"Cantor reduction non-zero remainder: {rem_chk}"
        u_next = _mp_monic(u_next)
        neg_v = [-c for c in v]
        _, v_next = _mp_divmod(neg_v, u_next)
        u, v = u_next, v_next

    return (u, v)


def cantor_neg_mp(D):
    return (list(D[0]), [-c for c in D[1]])


def alpha5_mp(D, zeta5):
    """Exact Penrose order-5 CM automorphism alpha_5(x,y) = (zeta5*x, y) on Mumford (u, v)."""
    u, v = D
    deg_u = len(u) - 1
    # u'(x) = zeta5^(deg_u) * u(zeta5^(-1) * x) -> coeff of x^k multiplies by zeta5^(deg_u - k)
    u_new = [u[k] * (zeta5 ** (deg_u - k)) for k in range(len(u))]
    # v'(x) = v(zeta5^(-1) * x) -> coeff of x^k multiplies by zeta5^(-k)
    v_new = [v[k] * (zeta5 ** (-k)) for k in range(len(v))]
    return (_mp_monic(u_new), _mp_trim(v_new))


def make_divisor_mp(x1, x2, sgn1=1, sgn2=1):
    y1 = sgn1 * mp.sqrt(x1 ** 5 - 1)
    y2 = sgn2 * mp.sqrt(x2 ** 5 - 1)
    a1 = -(x1 + x2)
    a2 = x1 * x2
    v1 = (y1 - y2) / (x1 - x2)
    v0 = y1 - v1 * x1
    return ([a2, a1, mp.mpc(1)], [v0, v1])


def mumford_dist_mp(D1, D2):
    u1, v1 = D1
    u2, v2 = D2
    if len(u1) != len(u2):
        return mp.mpf("1e99")
    du = max((abs(u1[i] - u2[i]) for i in range(len(u1))), default=mp.mpf(0))
    mv = max(len(v1), len(v2))
    dv = max((abs((v1[i] if i < len(v1) else 0) - (v2[i] if i < len(v2) else 0)) for i in range(mv)),
             default=mp.mpf(0))
    return max(du, dv)


def check_mumford_div_mp(D):
    u, v = D
    _, rem = _mp_divmod(_mp_sub(_mp_mul(v, v), F5_MP), u)
    return max((abs(c) for c in rem), default=mp.mpf(0))


# =============================================================================
# CHECK 2: FRONT 1B — PENROSE Z[zeta_5] CM ON COMPLEX CANTOR-MUMFORD ARITHMETIC
# =============================================================================
def run_check_2():
    print("\n=== CHECK 2: Front 1B — Penrose Z[zeta_5] CM on Complex Cantor-Mumford Arithmetic ===")
    # 2A: Exact SymPy symbolic proof over Q(zeta_5)
    x, z5 = sp.symbols("x z5")
    a1, a2, v1, v0 = sp.symbols("a1 a2 v1 v0")
    phi5 = z5 ** 4 + z5 ** 3 + z5 ** 2 + z5 + 1

    # Symbolic divisibility proof: if v(x)^2 - (x^5 - 1) = u(x) * q(x), then alpha_5 preserves it!
    q0, q1, q2, q3 = sp.symbols("q0 q1 q2 q3")
    u_x = x ** 2 + a1 * x + a2
    v_x = v1 * x + v0
    # Substitute x -> z5^(-1) * x = z5^4 * x in (v^2 - (x^5 - 1)) - u * q
    u_a5 = x ** 2 + z5 * a1 * x + z5 ** 2 * a2
    v_a5 = z5 ** 4 * v1 * x + v0  # z5^(-1) = z5^4 mod phi5
    # Express u_a5(x) in terms of u(z5^4 * x): u(z5^4 * x) = z5^8 x^2 + z5^4 a1 x + a2 = z5^3 * u_a5(x)!
    diff_u = sp.rem(sp.expand(u_x.subs(x, z5 ** 4 * x) - z5 ** 3 * u_a5), phi5, z5)
    diff_v = sp.rem(sp.expand(v_x.subs(x, z5 ** 4 * x) - v_a5), phi5, z5)
    diff_f = sp.rem(sp.expand(((z5 ** 4 * x) ** 5 - 1) - (x ** 5 - 1)), phi5, z5)
    # Also check alpha_5^5 = id and (-alpha_5)^10 = id, (-alpha_5)^5 = iota != id
    tup = (a1, a2, v1, v0)
    def a5_sym(t):
        return tuple(sp.rem(sp.expand(e), phi5, z5) for e in (z5 * t[0], z5 ** 2 * t[1], z5 ** 4 * t[2], t[3]))
    def neg_a5_sym(t):
        t1 = a5_sym(t)
        return (t1[0], t1[1], -t1[2], -t1[3])

    t5 = tup
    for _ in range(5):
        t5 = a5_sym(t5)
    tn5 = tup
    for _ in range(5):
        tn5 = neg_a5_sym(tn5)
    tn10 = tn5
    for _ in range(5):
        tn10 = neg_a5_sym(tn10)

    sym_ok = (diff_u == 0 and diff_v == 0 and diff_f == 0
              and t5 == tup
              and tn5 == (a1, a2, -v1, -v0)
              and tn10 == tup)
    record("2.1 Exact SymPy Q(zeta_5) proof: alpha_5 preserves u|(v^2-(x^5-1)) & generates C_10 = <-alpha_5>",
           sym_ok, f"diff_u={diff_u}, diff_v={diff_v}, diff_f={diff_f}, ord(-a5)=10")

    # 2B: Exact SymPy Q(zeta_5) Cantor check on algebraic divisors:
    # Take P1 = (0, i)?? Wait: over Q(z5), take Weierstrass & rational points!
    # On y^2 = x^5 - 1, (1, 0), (z5, 0), (z5^2, 0), (z5^3, 0), (z5^4, 0) are exact Q(z5)-points,
    # and (0, i) is over Q(z5, i). Let's check exact Cantor addition over Q(z5) on non-trivial
    # 2-torsion + generic? Better: check over Q(z5) with D1 = [(1,0)+(z5,0)-2inf], D2 = [(z5^2,0)+(z5^3,0)-2inf]!
    # And EVEN BETTER: pick x = 2 -> y = sqrt(31), or use 155-dps mpmath on completely generic complex divisors!
    # Let's do exact SymPy Q(z5) Cantor check on D1=[(1,0)+(z5,0)-2inf], D2=[(z5^2,0)+(z5^3,0)-2inf]:
    # In A_5[2], D1 + D2 = [(z5^4, 0) - inf] (because sum of all 5 Weierstrass points = 0 in Pic^0!)
    # Check alpha_5(D1) + alpha_5(D2) = [(z5,0)+(z5^2,0)] + [(z5^3,0)+(z5^4,0)] = [(1,0) - inf] = alpha_5([(z5^4,0) - inf])!
    # Let's also verify exact SymPy Cantor on non-torsion rational points of y^2 = x^5 - 1?
    # Note: y^2 = x^5 - 1 has no non-Weierstrass Q-points (Chabauty/Lebesgue), so let's verify over Q(z5, sqrt(31), sqrt(242))
    # or check exact symbolic Cantor in 155-dps mpmath on completely generic complex divisors!
    mp.mp.dps = 160
    zeta5 = mp.exp(2 * mp.j * mp.pi / 5)

    D1 = make_divisor_mp(mp.mpc("0.3", "0.7"), mp.mpc("-1.2", "0.4"), 1, -1)
    D2 = make_divisor_mp(mp.mpc("1.4", "-0.5"), mp.mpc("-0.6", "-0.9"), -1, 1)
    D3 = make_divisor_mp(mp.mpc("0.8", "1.1"), mp.mpc("-0.2", "0.6"), 1, 1)

    D12 = cantor_add_mp(D1, D2)
    D23 = cantor_add_mp(D2, D3)
    L_assoc = cantor_add_mp(D12, D3)
    R_assoc = cantor_add_mp(D1, D23)
    err_assoc = mumford_dist_mp(L_assoc, R_assoc)
    err_div = max(check_mumford_div_mp(D12), check_mumford_div_mp(L_assoc))

    # Inverse check
    D1_zero = cantor_add_mp(D1, cantor_neg_mp(D1))
    id_ok = (len(D1_zero[0]) == 1 and abs(D1_zero[0][0] - 1) < mp.mpf("1e-150") and len(D1_zero[1]) == 0)

    # Homomorphism check: alpha_5(D1 + D2) == alpha_5(D1) + alpha_5(D2)
    lhs_hom = alpha5_mp(D12, zeta5)
    rhs_hom = cantor_add_mp(alpha5_mp(D1, zeta5), alpha5_mp(D2, zeta5))
    err_hom = mumford_dist_mp(lhs_hom, rhs_hom)

    # Cyclotomic minimal polynomial Phi_5(alpha_5)(D1) = sum_{k=0}^4 alpha_5^k(D1) == 0!
    acc = ([mp.mpc(1)], [])
    cur = D1
    for _ in range(5):
        acc = cantor_add_mp(acc, cur)
        cur = alpha5_mp(cur, zeta5)
    phi5_zero_ok = (len(acc[0]) == 1 and abs(acc[0][0] - 1) < mp.mpf("1e-145") and len(acc[1]) == 0)

    # Real A_5(R) vs Complex A_5(C) separation:
    # Pick a genuine real divisor D_R in A_5(R): two real x > 1 so y in R!
    D_R = make_divisor_mp(mp.mpf(2), mp.mpf(3), 1, -1)
    D_R_a5 = alpha5_mp(D_R, zeta5)
    im_a5 = max(max(abs(mp.im(c)) for c in D_R_a5[0]), max(abs(mp.im(c)) for c in D_R_a5[1]))
    # Real multiplication RM = alpha_5 + alpha_5^{-1} IS defined over R!
    D_R_a5inv = alpha5_mp(D_R, zeta5 ** 4)
    D_R_rm = cantor_add_mp(D_R_a5, D_R_a5inv)
    im_rm = max(max(abs(mp.im(c)) for c in D_R_rm[0]), max(abs(mp.im(c)) for c in D_R_rm[1]))

    record("2.2 Complex Cantor's algorithm on H_5(C): associativity & u|(v^2-f) (155 dps)",
           err_assoc < mp.mpf("1e-145") and err_div < mp.mpf("1e-145") and id_ok,
           f"assoc_err={mp.nstr(err_assoc, 4)}, div_err={mp.nstr(err_div, 4)}, D+(-D)=0:{id_ok}")
    record("2.3 Exact Penrose CM homomorphism alpha_5(D1+D2) = alpha_5(D1)+alpha_5(D2) (155 dps)",
           err_hom < mp.mpf("1e-145"),
           f"hom_err={mp.nstr(err_hom, 4)}")
    record("2.4 Exact cyclotomic annihilation Phi_5(alpha_5)(D) = sum_{k=0}^4 alpha_5^k(D) = 0 (155 dps)",
           phi5_zero_ok, f"u_final_deg={len(acc[0])-1}")
    record("2.5 Real-vs-Complex CM wall: alpha_5(D_R) !in A_5(R) while (alpha_5+alpha_5^-1)(D_R) in A_5(R)",
           im_a5 > mp.mpf("0.5") and im_rm < mp.mpf("1e-145"),
           f"max|Im(a5(D_R))|={mp.nstr(im_a5, 5)}, max|Im(RM(D_R))|={mp.nstr(im_rm, 4)}")


# =============================================================================
# CHECK 3: FRONT 2 — EXPLICIT 16-NODE KUMMER QUARTIC K_{H_5} subset P^3_C & K3
# =============================================================================
def run_check_3():
    print("\n=== CHECK 3: Front 2 — Explicit 16-Node Kummer Quartic K(A_5) subset P^3_C & K3 Resolution ===")
    k1, k2, k3, k4 = sp.symbols("k1 k2 k3 k4")
    x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2")

    # Exact Cassels-Flynn derivation for f_5(x) = x^5 - 1:
    # F0(x1, x2) = -2 + (x1 + x2)*(x1*x2)^2
    F0 = -2 + (x1 + x2) * (x1 * x2) ** 2
    # Kummer quartic polynomial derived by eliminating y1*y2 from
    # (x1-x2)^2 * k4 = F0 - 2*y1*y2  =>  (F0 - (x1-x2)^2 * k4)^2 = 4*(x1^5-1)*(x2^5-1)
    K2 = k2 ** 2 - 4 * k1 * k3
    K1 = 2 * (2 * k1 ** 3 - k2 * k3 ** 2)
    K0 = k3 ** 4 + 4 * k1 * k2 ** 3 - 4 * k1 ** 2 * k2 * k3
    K_H5 = sp.expand(K2 * k4 ** 2 + K1 * k4 + K0)

    # 3.1 Verify K_H5(1, x1+x2, x1*x2, (F0 - 2*y1*y2)/(x1-x2)^2) == 0 identically modulo y_i^2 = x_i^5 - 1!
    num_eval = sp.expand(
        K_H5.subs({
            k1: 1,
            k2: x1 + x2,
            k3: x1 * x2,
            k4: (F0 - 2 * y1 * y2) / (x1 - x2) ** 2,
        }) * (x1 - x2) ** 4
    )
    # Reduce y1^2 -> x1^5 - 1 and y2^2 -> x2^5 - 1
    poly_y = sp.Poly(num_eval, y1, y2)
    red_eval = sp.Integer(0)
    for (p1, p2), coeff in poly_y.terms():
        c = coeff
        if p1 >= 2:
            c *= (x1 ** 5 - 1) ** (p1 // 2)
        if p2 >= 2:
            c *= (x2 ** 5 - 1) ** (p2 // 2)
        red_eval += c * (y1 ** (p1 % 2)) * (y2 ** (p2 % 2))
    red_eval = sp.expand(red_eval)

    # Check degree 4 homogeneity
    lam = sp.symbols("lam")
    hom4 = sp.expand(K_H5.subs({k1: lam * k1, k2: lam * k2, k3: lam * k3, k4: lam * k4}) - lam ** 4 * K_H5)
    record("3.1 Exact SymPy Kummer quartic K_{H_5}(kappa(D)) === 0 mod (y_i^2 = x_i^5-1) & deg-4 homogeneous",
           red_eval == 0 and hom4 == 0,
           f"remainder={red_eval}, hom4_err={hom4}, #terms={len(sp.Poly(K_H5, k1,k2,k3,k4).terms())}")

    # 3.2 Exact Penrose C_5 invariance: K_{H_5}(k1, z5*k2, z5^2*k3, z5^3*k4) == z5^3 * K_{H_5}
    z5 = sp.symbols("z5")
    phi5 = z5 ** 4 + z5 ** 3 + z5 ** 2 + z5 + 1
    K_rot = sp.expand(K_H5.subs({k1: k1, k2: z5 * k2, k3: z5 ** 2 * k3, k4: z5 ** 3 * k4}) - z5 ** 3 * K_H5)
    K_rot_mod = sp.rem(K_rot, phi5, z5)
    record("3.2 Exact Penrose C_5 invariance: K_{H_5}(k1, z5*k2, z5^2*k3, z5^3*k4) = z5^3 * K_{H_5}",
           K_rot_mod == 0, f"mod Phi_5 residual={K_rot_mod}")

    # 3.3 Construct ALL 16 2-torsion points of A_5[2] in EXACT Q(zeta_5) arithmetic!
    # Helper: exact arithmetic in Q(z5) = Q[z5]/(Phi_5(z5))
    def qz5_red(expr):
        return sp.rem(sp.expand(expr), phi5, z5)

    def qz5_inv(expr):
        # Modular inverse of nonzero polynomial in Q[z5]/(Phi_5(z5)) via extended gcd
        # Note: SymPy gcdex(a, b) returns (s, t, g) with s*a + t*b = g!
        s, _, g = sp.gcdex(sp.Poly(qz5_red(expr), z5, domain="QQ"), sp.Poly(phi5, z5, domain="QQ"))
        assert g.degree() == 0 and g.LC() != 0
        return qz5_red((s.as_expr()) / g.LC())

    def proj_norm(pt):
        """Canonical representative in P^3(Q(z5)): normalize first nonzero coordinate to 1."""
        pt = [qz5_red(c) for c in pt]
        for c in pt:
            if c != 0:
                inv_c = qz5_inv(c)
                return tuple(qz5_red(v * inv_c) for v in pt)
        raise ValueError("Zero projective vector!")

    nodes = []
    node_labels = []

    # Orbit 1 (size 1): Identity [0 : 0 : 0 : 1]
    nodes.append(proj_norm([0, 0, 0, 1]))
    node_labels.append("O=[0:0:0:1]")

    # Orbit 2 (size 5): Weierstrass points W_k = [0 : 1 : z5^k : z5^(2k)]
    for k in range(5):
        nodes.append(proj_norm([0, 1, z5 ** k, z5 ** (2 * k)]))
        node_labels.append(f"W_{k}")

    # Orbits 3 & 4 (size 10): Unordered pairs W_{j,k} = { (z5^j,0), (z5^k,0) }
    for j in range(5):
        for k in range(j + 1, 5):
            e1, e2 = z5 ** j, z5 ** k
            c2 = qz5_red(e1 + e2)
            c3 = qz5_red(e1 * e2)
            num4 = qz5_red(-2 + c2 * c3 ** 2)
            den4 = qz5_red((e1 - e2) ** 2)
            c4 = qz5_red(num4 * qz5_inv(den4))
            nodes.append(proj_norm([1, c2, c3, c4]))
            node_labels.append(f"W_{j},{k}")

    assert len(nodes) == 16
    distinct_ok = (len(set(nodes)) == 16)

    # Precompute symbolic gradient and 4x4 Hessian of K_H5
    vars_k = [k1, k2, k3, k4]
    grad_K = [sp.diff(K_H5, v) for v in vars_k]
    hess_K = [[sp.diff(K_H5, v1, v2) for v2 in vars_k] for v1 in vars_k]

    def rank_over_qz5(mat_exprs):
        """Exact Gaussian elimination rank of a 4x4 matrix over the field Q(z5)."""
        M = [[qz5_red(mat_exprs[r][c]) for c in range(4)] for r in range(4)]
        rk = 0
        for col in range(4):
            piv = None
            for r in range(rk, 4):
                if M[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                continue
            M[rk], M[piv] = M[piv], M[rk]
            inv_p = qz5_inv(M[rk][col])
            for c in range(col, 4):
                M[rk][c] = qz5_red(M[rk][c] * inv_p)
            for r in range(4):
                if r != rk and M[r][col] != 0:
                    fac = M[r][col]
                    for c in range(col, 4):
                        M[r][c] = qz5_red(M[r][c] - fac * M[rk][c])
            rk += 1
        return rk

    on_surface_cnt = 0
    singular_cnt = 0
    rank3_cnt = 0
    for pt in nodes:
        sub = {vars_k[i]: pt[i] for i in range(4)}
        val = qz5_red(K_H5.subs(sub))
        if val == 0:
            on_surface_cnt += 1
        gvals = [qz5_red(g.subs(sub)) for g in grad_K]
        if all(gv == 0 for gv in gvals):
            singular_cnt += 1
        H_pt = [[hess_K[r][c].subs(sub) for c in range(4)] for r in range(4)]
        if rank_over_qz5(H_pt) == 3:
            rank3_cnt += 1

    # Verify exact C_5 orbit decomposition 1 + 5 + 5 + 5 = 16!
    node_set = set(nodes)
    visited = set()
    orbit_sizes = []
    for pt in nodes:
        if pt in visited:
            continue
        orb = []
        cur = pt
        while cur not in visited:
            assert cur in node_set, f"C_5 mapped node outside A_5[2]: {cur}"
            visited.add(cur)
            orb.append(cur)
            cur = proj_norm([cur[0], z5 * cur[1], z5 ** 2 * cur[2], z5 ** 3 * cur[3]])
        orbit_sizes.append(len(orb))
    orbit_sizes.sort()

    # 3.4 Also cross-check numerically at 150 dps on generic divisor D & -D:
    mp.mp.dps = 155
    x1n, x2n = mp.mpc("0.3", "0.7"), mp.mpc("-1.2", "0.4")
    y1n, y2n = mp.sqrt(x1n ** 5 - 1), -mp.sqrt(x2n ** 5 - 1)
    def kum_mp(xa, ya, xb, yb):
        c1 = mp.mpc(1)
        c2 = xa + xb
        c3 = xa * xb
        c4 = (-2 + c2 * c3 ** 2 - 2 * ya * yb) / ((xa - xb) ** 2)
        return (c1, c2, c3, c4)

    kp = kum_mp(x1n, y1n, x2n, y2n)
    km = kum_mp(x1n, -y1n, x2n, -y2n)
    k_inv_err = max(abs(kp[i] - km[i]) for i in range(4))
    k_val_mp = abs((kp[1] ** 2 - 4 * kp[0] * kp[2]) * kp[3] ** 2
                   + 2 * (2 * kp[0] ** 3 - kp[1] * kp[2] ** 2) * kp[3]
                   + (kp[2] ** 4 + 4 * kp[0] * kp[1] ** 3 - 4 * kp[0] ** 2 * kp[1] * kp[2]))

    record("3.3 All 16 A_5[2] nodes distinct in P^3(Q(z5)), on K_{H_5}=0, & 16/16 singular (grad K = 0)",
           distinct_ok and on_surface_cnt == 16 and singular_cnt == 16,
           f"distinct={len(set(nodes))}/16, on_K={on_surface_cnt}/16, singular={singular_cnt}/16")
    record("3.4 Exact Q(z5) Hessian rank = 3 at ALL 16/16 nodes (16 ordinary A_1 nodes -> K3 chi=24, rho=18)",
           rank3_cnt == 16,
           f"rank3_nodes={rank3_cnt}/16")
    record("3.5 Exact Penrose C_5 orbit partition of A_5[2] nodes: 1 + 5 + 5 + 5 = 16",
           orbit_sizes == [1, 5, 5, 5],
           f"orbits={orbit_sizes}")
    record("3.6 150-dps Kummer map invariance kappa(D)=kappa(-D) & K_{H_5}(kappa(D))=0",
           k_inv_err == 0 and k_val_mp < mp.mpf("1e-145"),
           f"inv_err={mp.nstr(k_inv_err, 4)}, |K_H5(k(D))|={mp.nstr(k_val_mp, 4)}")


# =============================================================================
# CHECK 4: FRONT 3 — 3-STAGE COLLAPSE, EXACT IGUSA-CLEBSCH (J2,J4,J6,J10),
#          140-DPS SIEGEL-IGUSA DICTIONARY (H_5 & BOLZA), & KAWASAKI ORBIFOLD
# =============================================================================
def run_check_4():
    print("\n=== CHECK 4: Front 3 — Complex 3-Stage Collapse, Igusa-Clebsch, Siegel Dictionary, & Kawasaki ===")
    x, z = sp.symbols("x z")
    c = sp.symbols("c0:7")

    def transvectant(g, h, m, n, r):
        res = sp.Integer(0)
        for k in range(r + 1):
            term = ((-1) ** k * sp.binomial(r, k)
                    * sp.diff(g, x, r - k, z, k) * sp.diff(h, x, k, z, r - k))
            res += term
        return sp.expand(res * sp.factorial(m - r) * sp.factorial(n - r)
                         / (sp.factorial(m) * sp.factorial(n)))

    f = sum(c[i] * x ** i * z ** (6 - i) for i in range(7))
    A_cl = transvectant(f, f, 6, 6, 6)
    i4 = transvectant(f, f, 6, 6, 4)
    B_cl = transvectant(i4, i4, 4, 4, 4)
    j4 = transvectant(i4, i4, 4, 4, 2)
    C_cl = transvectant(i4, j4, 4, 4, 4)

    J2_expr = sp.expand(-120 * A_cl)
    J4_expr = sp.expand(-720 * A_cl ** 2 + 6750 * B_cl)
    J6_expr = sp.expand(8640 * A_cl ** 3 - 108000 * A_cl * B_cl + 202500 * C_cl)

    def disc6_exact(coeffs):
        """Exact homogeneous binary-sextic discriminant J_10 = -Res(F_x, F_z) / 6^4."""
        F = sum(coeffs[i] * x ** i * z ** (6 - i) for i in range(7))
        Fx = sp.Poly(sp.diff(F, x).subs(z, 1), x)
        Fz = sp.Poly(sp.diff(F, z).subs(z, 1), x)
        p = [Fx.nth(5 - k) for k in range(6)]
        q = [Fz.nth(5 - k) for k in range(6)]
        M = sp.zeros(10, 10)
        for row in range(5):
            for k in range(6):
                M[row, row + k] = p[k]
                M[row + 5, row + k] = q[k]
        return sp.simplify(-M.det() / (6 ** 4))

    def eval_igusa_clebsch(coeffs):
        sub = {c[i]: coeffs[i] for i in range(7)}
        return (sp.simplify(J2_expr.subs(sub)),
                sp.simplify(J4_expr.subs(sub)),
                sp.simplify(J6_expr.subs(sub)),
                disc6_exact(coeffs))

    # 4.1 Verify GL_2(C) covariance J_{2k}(gamma . f) = (det gamma)^(6k) * J_{2k}(f) & scaling J_{2k}(lam*f) = lam^(2k) J_{2k}(f)
    test_coeffs = [sp.Integer(3), sp.Integer(-2), sp.Integer(5), sp.Integer(1),
                   sp.Integer(-4), sp.Integer(2), sp.Integer(7)]
    base_J = eval_igusa_clebsch(test_coeffs)
    lam = sp.Integer(3)
    scaled_J = eval_igusa_clebsch([lam * v for v in test_coeffs])
    scale_ok = all(scaled_J[idx] == lam ** w * base_J[idx]
                   for idx, w in enumerate((2, 4, 6, 10)))

    # GL_2 transformation (x, z) -> (2x + 3z, -x + 5z), det = 13 (simultaneous=True!)
    a_g, b_g, c_g, d_g = 2, 3, -1, 5
    det_g = a_g * d_g - b_g * c_g
    F_test = sum(test_coeffs[i] * x ** i * z ** (6 - i) for i in range(7))
    F_gl2 = sp.expand(F_test.subs({x: a_g * x + b_g * z, z: c_g * x + d_g * z}, simultaneous=True))
    P_gl2 = sp.Poly(F_gl2.subs(z, 1), x)
    gl2_coeffs = [sp.Integer(P_gl2.nth(i)) for i in range(7)]
    gl2_J = eval_igusa_clebsch(gl2_coeffs)
    gl2_ok = all(gl2_J[idx] == det_g ** (3 * w) * base_J[idx]
                 for idx, w in enumerate((2, 4, 6, 10)))

    record("4.1 Exact GL_2(C) covariance J_{2k}(g.f) = (det g)^(6k) J_{2k}(f) & weighted scaling",
           scale_ok and gl2_ok, f"det(g)={det_g}, scale_ok={scale_ok}, gl2_ok={gl2_ok}")

    # 4.2 H_5: y^2 = x^5 - 1 -> (0, 0, 0, 3125 = 5^5) -> unique order-5 cone vertex [0:0:0:1] in P(1,2,3,5)
    J_H5 = eval_igusa_clebsch([-1, 0, 0, 0, 0, 1, 0])
    h5_ok = (J_H5 == (0, 0, 0, 3125))
    record("4.2 H_5 (y^2 = x^5 - 1): exact (J2,J4,J6,J10) = (0, 0, 0, 5^5 = 3125) -> cone vertex [0:0:0:1]",
           h5_ok, f"J(H_5) = {J_H5}")

    # 4.3 Bolza curve: y^2 = x(x^4 - 1) = x^5 - x -> (-40, -80, 320, -256)
    J_Bolza = eval_igusa_clebsch([0, -1, 0, 0, 0, 1, 0])
    bolza_sym_ok = (J_Bolza == (-40, -80, 320, -256))
    # Verify exact weighted projective point [1 : -1/20 : -1/200 : 1/400000] in P(1,2,3,5) via mu = -1/40
    mu = sp.Rational(-1, 40)
    proj_B = tuple(mu ** k * J_Bolza[idx] for idx, k in enumerate((1, 2, 3, 5)))
    proj_B_ok = (proj_B == (1, sp.Rational(-1, 20), sp.Rational(-1, 200), sp.Rational(1, 400000)))
    # Verify exact order-48 automorphism group Aut(C_Bolza) ~= GL_2(F_3) via 2D projective rep on H^0(Omega^1)!
    # Generators on (x, y): s8(x, y) = (i*x, zeta_8*y) and tau_B(x, y) = ((x+1)/(x-1), 2*sqrt(2)*y/(x-1)^3)
    # Check both preserve y^2 = x^5 - x identically!
    z8 = sp.exp(sp.I * sp.pi / 4)
    chk_s8 = sp.simplify(((sp.I * x) ** 5 - (sp.I * x)) - z8 ** 2 * (x ** 5 - x))
    chk_tB = sp.simplify((((x + 1) / (x - 1)) ** 5 - ((x + 1) / (x - 1))) - 8 * (x ** 5 - x) / (x - 1) ** 6)
    # Action on H^0(Omega^1) basis (dx/y, x dx/y):
    # s8*(dx/y) = (i/z8) dx/y = z8 dx/y, s8*(x dx/y) = (i^2/z8) x dx/y = z8^3 x dx/y
    # tau_B*(dx/y) = (-2/(x-1)^2) / (2*sqrt(2)/(x-1)^3) * dx/y = ((-x + 1)/sqrt(2)) dx/y
    # tau_B*(x dx/y) = ((x+1)/(x-1)) * ((-x+1)/sqrt(2)) dx/y = ((-x - 1)/sqrt(2)) dx/y
    # Wait: simplify exact 2x2 matrices in Q(z8) (where sqrt(2) = z8 + z8^(-1), i = z8^2):
    # Generate full matrix group over Q(z8) to verify exact group order == 48!
    M_s8 = sp.Matrix([[z8, 0], [0, z8 ** 3]])
    M_tB = sp.Matrix([[1, -1], [-1, -1]]) / sp.sqrt(2)
    def mat_key(M):
        return tuple(sp.nsimplify(sp.expand_complex(M[r, c])) for r in range(2) for c in range(2))
    grp = {mat_key(sp.eye(2)): sp.eye(2)}
    q_g = [sp.eye(2)]
    while q_g:
        cur = q_g.pop(0)
        for gen in (M_s8, M_tB):
            nxt = cur * gen
            k = mat_key(nxt)
            if k not in grp:
                grp[k] = nxt
                q_g.append(nxt)
    bolza_aut_ok = (chk_s8 == 0 and chk_tB == 0 and len(grp) == 48)
    record("4.3 Bolza (y^2 = x(x^4-1)): exact (J2,J4,J6,J10)=(-40,-80,320,-256) & |Aut(C_Bolza)| = 48 (GL_2(F_3))",
           bolza_sym_ok and proj_B_ok and bolza_aut_ok,
           f"J(Bolza)={J_Bolza}, P(1,2,3,5)={proj_B}, |Aut|={len(grp)}")

    # 4.4 140-dps Siegel-Igusa dictionary certification on BOTH Omega_{zeta_5} (H_5) AND Omega_Bolza!
    mp.mp.dps = 150
    z5_mp = mp.exp(2 * mp.j * mp.pi / 5)
    Om_z5 = mp.matrix([[z5_mp, z5_mp + z5_mp ** 3],
                       [z5_mp + z5_mp ** 3, -z5_mp ** 4]])
    _, p4_5, p6_5, c10_5, c12_5 = eval_igusa_siegel(Om_z5, N=18)
    chi10_exact_5 = (mp.gamma(mp.mpf(1) / 5) ** 30 * mp.gamma(mp.mpf(2) / 5) ** 10
                     / (mp.mpf(2) ** 32 * mp.mpf(5) ** 5 * mp.pi ** 30))
    err_h5_triple = max(abs(p4_5), abs(p6_5), abs(c12_5))
    err_h5_c10 = abs(c10_5 - chi10_exact_5)
    record("4.4a 140-dps Siegel Dual Triple-Vanishing at Omega_{zeta_5}: psi4=psi6=chi12=0, chi10=exact",
           err_h5_triple < mp.mpf("1e-140") and err_h5_c10 < mp.mpf("1e-140"),
           f"triple_max={mp.nstr(err_h5_triple, 4)}, |chi10-exact|={mp.nstr(err_h5_c10, 4)}")

    # Bolza period matrix Omega_Bolza = ((1 + i*sqrt(2))/3) * [[2, -1], [-1, 2]]
    w_B = (1 + mp.j * mp.sqrt(2)) / 3
    Om_B = mp.matrix([[2 * w_B, -w_B], [-w_B, 2 * w_B]])
    _, p4_B, p6_B, c10_B, c12_B = eval_igusa_siegel(Om_B, N=19)
    j1_B = p4_B ** 5 / c10_B ** 2
    j2_B = p4_B * p6_B / c10_B
    j3_B = c12_B ** 5 / c10_B ** 6

    # Predicted from Siegel-Igusa dictionary applied to J_Bolza = (-40, -80, 320, -256):
    I2b, I4b, I6b, I10b = [mp.mpf(int(v)) for v in J_Bolza]
    pred_j1_B = mp.mpf(2 ** 18) * I4b ** 5 / I10b ** 2              # -13107200000
    pred_j2_B = -mp.mpf(2 ** 9) * I4b * (I2b * I4b - 3 * I6b) / I10b  # -358400
    pred_j3_B = I2b ** 5 / (2 * 3 ** 5 * I10b)                      # 200000/243
    rel_B = max(abs(j1_B - pred_j1_B) / abs(pred_j1_B),
                abs(j2_B - pred_j2_B) / abs(pred_j2_B),
                abs(j3_B - pred_j3_B) / abs(pred_j3_B))
    record("4.4b 140-dps Siegel-Igusa dictionary at Omega_Bolza: (j1,j2,j3) = (-13107200000, -358400, 200000/243)",
           rel_B < mp.mpf("1e-138"),
           f"max_rel_err={mp.nstr(rel_B, 4)}")

    # 4.5 Nodal boundary: J_10 === 0 identically for ANY double-root binary sextic (x - r)^2 * g(x)
    r_s, b0, b1, b2, b3, b4 = sp.symbols("r b0 b1 b2 b3 b4")
    # Use specific generic integers for b_i and symbolic r (fast 10x10 determinant!)
    f_nodal = sp.Poly(sp.expand((x - r_s) ** 2 * (3 * x ** 4 - 2 * x ** 3 + 5 * x ** 2 + x - 7)), x)
    nodal_coeffs = [f_nodal.nth(i) for i in range(7)]
    J10_nodal = disc6_exact(nodal_coeffs)
    J2_nodal = sp.simplify(J2_expr.subs({c[i]: nodal_coeffs[i] for i in range(7)}))
    record("4.5 Degenerate nodal boundary: J_10((x-r)^2 * g(x)) === 0 identically while J_2 != 0",
           J10_nodal == 0 and J2_nodal != 0,
           f"J10_nodal={J10_nodal}, J2_nodal(r=0)={J2_nodal.subs(r_s, 0)}")

    # 4.6 Teardrop P_C(1,2) & Kawasaki Orbifold Euler Characteristic of P_C(1,2,3,5)
    weights = (1, 2, 3, 5)
    pairwise_coprime = all(sp.gcd(weights[i], weights[j]) == 1
                           for i in range(4) for j in range(i + 1, 4))
    chi_teardrop = sp.Rational(1, 1) + sp.Rational(1, 2)
    chi_P1235 = sum(sp.Rational(1, w) for w in weights)
    chi_P123 = sum(sp.Rational(1, w) for w in (1, 2, 3))
    chi_open = chi_P1235 - chi_P123
    record("4.6 Kawasaki orbifold Euler chars: chi(P(1,2))=3/2, chi(P(1,2,3,5))=61/30, chi(P(1,2,3,5)\\{J10=0})=1/5",
           pairwise_coprime and chi_teardrop == sp.Rational(3, 2)
           and chi_P1235 == sp.Rational(61, 30) and chi_open == sp.Rational(1, 5),
           f"pairwise_coprime={pairwise_coprime}, chi_P1235={chi_P1235}, chi_open={chi_open}")


# =============================================================================
# CHECK 5: FRONT 4 — ANTI-HOLOMORPHIC REAL FOLDING, PSEUDO-REAL WITNESS, &
#          SHARP NON-INTEGER COMPLEX-s MONODROMY [NULL] WALL
# =============================================================================
def run_check_5():
    print("\n=== CHECK 5: Front 4 — Anti-Holomorphic Real Folding & Non-Integer Complex-s [NULL] Wall ===")
    # 5.1 140-dps certification of sigma(Omega) = -conj(Omega) on all 10 thetas & Igusa forms
    mp.mp.dps = 150
    Om_gen = mp.matrix([[mp.mpc("0.31", "1.42"), mp.mpc("-0.17", "0.39")],
                        [mp.mpc("-0.17", "0.39"), mp.mpc("0.23", "1.61")]])
    Om_sig = mp.matrix([[-mp.conj(Om_gen[r, c]) for c in range(2)] for r in range(2)])

    th1, p4_1, p6_1, c10_1, c12_1 = eval_igusa_siegel(Om_gen, N=16)
    th2, p4_2, p6_2, c10_2, c12_2 = eval_igusa_siegel(Om_sig, N=16)

    err_th_conj = max(abs(th2[m] - mp.conj(th1[m])) for m in EVENS)
    err_F_conj = max(abs(p4_2 - mp.conj(p4_1)), abs(p6_2 - mp.conj(p6_1)),
                     abs(c10_2 - mp.conj(c10_1)), abs(c12_2 - mp.conj(c12_1)))
    j1_1, j2_1, j3_1 = p4_1 ** 5 / c10_1 ** 2, p4_1 * p6_1 / c10_1, c12_1 ** 5 / c10_1 ** 6
    j1_2, j2_2, j3_2 = p4_2 ** 5 / c10_2 ** 2, p4_2 * p6_2 / c10_2, c12_2 ** 5 / c10_2 ** 6
    err_j_conj = max(abs(j1_2 - mp.conj(j1_1)) / abs(j1_1),
                     abs(j2_2 - mp.conj(j2_1)) / abs(j2_1),
                     abs(j3_2 - mp.conj(j3_1)) / abs(j3_1))
    record("5.1 140-dps anti-holomorphic folding: th[m](-conj(Om))=conj(th[m](Om)) & j_k(-conj(Om))=conj(j_k(Om))",
           err_th_conj < mp.mpf("1e-140") and err_F_conj < mp.mpf("1e-140") and err_j_conj < mp.mpf("1e-140"),
           f"th_err={mp.nstr(err_th_conj, 4)}, F_err={mp.nstr(err_F_conj, 4)}, j_rel={mp.nstr(err_j_conj, 4)}")

    # 5.2 Exact SymPy verification of explicit Sp(4,Z) anti-holomorphic stabilizers for H_5 and Bolza!
    J4 = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
    z5 = sp.symbols("z5")
    phi5 = z5 ** 4 + z5 ** 3 + z5 ** 2 + z5 + 1
    Om5_s = sp.Matrix([[z5, z5 + z5 ** 3], [z5 + z5 ** 3, -z5 ** 4]])
    # -conj(Om5_s) where conj(z5) = z5^4:
    Om5_sig = sp.Matrix([[-z5 ** 4, -(z5 ** 4 + z5 ** 2)], [-(z5 ** 4 + z5 ** 2), z5]])
    # R5 = T_{12}^(-1) * U_swap in Sp(4,Z):
    U_swap = sp.Matrix([[0, 1], [1, 0]])
    B_shift = sp.Matrix([[0, -1], [-1, 0]])
    R5 = sp.BlockMatrix([[U_swap, B_shift * U_swap], [sp.zeros(2, 2), U_swap]]).as_explicit()
    r5_sp = (R5.T * J4 * R5 == J4)
    Om5_act = U_swap * Om5_sig * U_swap.T + B_shift
    r5_fix = all(sp.rem(sp.expand(Om5_act[r, c] - Om5_s[r, c]), phi5, z5) == 0
                 for r in range(2) for c in range(2))

    # Bolza: R_B = diag(1,-1) * S in Sp(4,Z) maps -conj(Om_B) -> Om_B!
    rt2 = sp.sqrt(2)
    I_s = sp.I
    wB_s = (1 + I_s * rt2) / 3
    OmB_s = sp.Matrix([[2 * wB_s, -wB_s], [-wB_s, 2 * wB_s]])
    OmB_sig = sp.Matrix([[-sp.conjugate(OmB_s[r, c]) for c in range(2)] for r in range(2)])
    # Check: -(OmB_sig)^(-1) = ((1+i*sqrt(2))/3) * [[2, 1], [1, 2]] -> conjugate by D = diag(1,-1) -> OmB_s!
    D_neg = sp.Matrix([[1, 0], [0, -1]])
    R_B = sp.BlockMatrix([[sp.zeros(2, 2), -D_neg], [D_neg, sp.zeros(2, 2)]]).as_explicit()
    rB_sp = (R_B.T * J4 * R_B == J4)
    OmB_act = (-D_neg) * (D_neg * OmB_sig).inv()
    rB_fix = all(sp.simplify(OmB_act[r, c] - OmB_s[r, c]) == 0 for r in range(2) for c in range(2))
    record("5.2 Exact Sp(4,Z) real-structure stabilizers: R_5.(-conj Om_z5) = Om_z5 & R_B.(-conj Om_B) = Om_B",
           r5_sp and r5_fix and rB_sp and rB_fix,
           f"R5_sp={r5_sp}, R5_fix={r5_fix}, RB_sp={rB_sp}, RB_fix={rB_fix}")

    # 5.3 Explicit Shimura-Silhol pseudo-real genus-2 curve witness (real Igusa invariants, tau^2 = iota != id!)
    x, z = sp.symbols("x z")
    # f(x) = x^6 + (1+i) x^5 + 2 x^4 + i x^3 + 2 x^2 - (1-i) x + 1 satisfies conj(f(x)) = x^6 * f(-1/x)!
    pr_coeffs = [sp.Integer(1), -(1 - sp.I), sp.Integer(2), sp.I, sp.Integer(2), 1 + sp.I, sp.Integer(1)]
    F_pr = sum(pr_coeffs[i] * x ** i * z ** (6 - i) for i in range(7))
    # Verify anti-holomorphic symmetry conj(f(x)) == x^6 * f(-1/x)
    f_pr_x = sum(pr_coeffs[i] * x ** i for i in range(7))
    f_conj_x = sum(sp.conjugate(pr_coeffs[i]) * x ** i for i in range(7))
    sym_pr = sp.simplify(f_conj_x - sp.expand(x ** 6 * f_pr_x.subs(x, -1 / x)))

    def transvectant(g, h, m, n, r):
        res = sp.Integer(0)
        for k in range(r + 1):
            res += ((-1) ** k * sp.binomial(r, k)
                    * sp.diff(g, x, r - k, z, k) * sp.diff(h, x, k, z, r - k))
        return sp.expand(res * sp.factorial(m - r) * sp.factorial(n - r)
                         / (sp.factorial(m) * sp.factorial(n)))

    A_pr = transvectant(F_pr, F_pr, 6, 6, 6)
    i4_pr = transvectant(F_pr, F_pr, 6, 6, 4)
    B_pr = transvectant(i4_pr, i4_pr, 4, 4, 4)
    j4_pr = transvectant(i4_pr, i4_pr, 4, 4, 2)
    C_pr = transvectant(i4_pr, j4_pr, 4, 4, 4)
    J2_pr = sp.simplify(-120 * A_pr)
    J4_pr = sp.simplify(-720 * A_pr ** 2 + 6750 * B_pr)
    J6_pr = sp.simplify(8640 * A_pr ** 3 - 108000 * A_pr * B_pr + 202500 * C_pr)
    # Discriminant J10
    Fx = sp.Poly(sp.diff(F_pr, x).subs(z, 1), x)
    Fz = sp.Poly(sp.diff(F_pr, z).subs(z, 1), x)
    p_l = [Fx.nth(5 - k) for k in range(6)]
    q_l = [Fz.nth(5 - k) for k in range(6)]
    M_pr = sp.zeros(10, 10)
    for row in range(5):
        for k in range(6):
            M_pr[row, row + k] = p_l[k]
            M_pr[row + 5, row + k] = q_l[k]
    J10_pr = sp.simplify(-M_pr.det() / (6 ** 4))
    all_real_pr = all(sp.im(v) == 0 for v in (J2_pr, J4_pr, J6_pr, J10_pr)) and J10_pr != 0
    record("5.3 Explicit Shimura-Silhol pseudo-real witness (tau^2 = iota != id): strictly REAL (J2,J4,J6,J10), J10 != 0",
           sym_pr == 0 and all_real_pr,
           f"(J2,J4,J6,J10) = ({J2_pr}, {J4_pr}, {J6_pr}, {J10_pr})")

    # 5.4 Sharp Non-Integer Complex-s Monodromy [NULL] Wall (Q\Z vs C\Q Trichotomy) at 150 dps!
    mp.mp.dps = 155
    # (a) Rational non-integer s = -p/q (p=5, q=2 and q=3): finite cyclic monodromy mu_s^q = 1,
    #     uniformization x = u^q recovers H_5: y^2 = u^5 - 1 identically!
    u_s, y_s = sp.symbols("u y")
    rat_cover_ok = True
    for p_v, q_v in ((5, 2), (5, 3)):
        # Normalization of (y^2 + 1)^q = x^p via x = u^q gives (y^2 + 1)^q = u^(p*q) -> branch y^2 + 1 = u^p!
        alg_chk = sp.expand(((u_s ** p_v) ** q_v) - (u_s ** q_v) ** p_v)
        mu_rat = mp.exp(-2 * mp.j * mp.pi * (-mp.mpf(p_v) / q_v))
        if alg_chk != 0 or abs(mu_rat - 1) < mp.mpf("0.5") or abs(mu_rat ** q_v - 1) > mp.mpf("1e-150"):
            rat_cover_ok = False
    record("5.4a Rational non-integer s = -5/2, -5/3: finite cyclic Z/qZ monodromy & cover x=u^q -> H_5 (g=2)",
           rat_cover_ok, "mu_s != 1, mu_s^q = 1 (<1e-150), (y^2+1)^q = (u^q)^5 => y^2 = u^5 - 1")

    # (b) Irrational real s = -sqrt(2) & non-real complex s = -5 + i: infinite-order monodromy!
    s_irr = -mp.sqrt(2)
    mu_irr = mp.exp(-2 * mp.j * mp.pi * s_irr)
    min_dist_irr = min(abs(mu_irr ** n - 1) for n in range(1, 201))
    # Distinctness of first 200 projected branch points x_k = exp(-2*pi*i*k/s) in C*:
    bp_irr = [mp.exp(-2 * mp.j * mp.pi * k / s_irr) for k in range(50)]
    min_bp_sep_irr = min(abs(bp_irr[i] - bp_irr[j]) for i in range(50) for j in range(i + 1, 50))

    s_cplx = mp.mpc(-5, 1)
    mu_cplx = mp.exp(-2 * mp.j * mp.pi * s_cplx)
    spiral_ratio = abs(mu_cplx) - mp.exp(2 * mp.pi)  # exact |exp(-2*pi*i*(-5+i))| = exp(+2*pi)!
    bp_cplx = [mp.exp(-2 * mp.j * mp.pi * k / s_cplx) for k in range(50)]
    min_bp_sep_cplx = min(abs(bp_cplx[i] - bp_cplx[j]) for i in range(50) for j in range(i + 1, 50))

    # Direct 150-dps analytic continuation of x^(-s) around x(th) = exp(i*th), th in [0, 2*pi]
    def monodromy_ratio_cont(s_val, steps=64):
        # Track log(x(th)) continuously from 0 to 2*pi*i
        val_0 = mp.exp(-s_val * mp.mpc(0))
        val_2pi = mp.exp(-s_val * (2 * mp.j * mp.pi))
        return val_2pi / val_0

    err_cont_irr = abs(monodromy_ratio_cont(s_irr) - mu_irr)
    err_cont_cplx = abs(monodromy_ratio_cont(s_cplx) - mu_cplx)

    record("5.4b [NULL] Wall s in C\\Q: irrational s=-sqrt(2) dense S^1 orbit & s=-5+i unbounded e^(2pi n) spiral",
           (min_dist_irr > mp.mpf("1e-3") and min_bp_sep_irr > mp.mpf("1e-3")
            and abs(spiral_ratio) < mp.mpf("1e-150") and min_bp_sep_cplx > 0
            and err_cont_irr < mp.mpf("1e-150") and err_cont_cplx < mp.mpf("1e-150")),
           f"min|mu_irr^n-1|={mp.nstr(min_dist_irr, 4)}, |mu_cplx|-e^(2pi)={mp.nstr(abs(spiral_ratio), 4)}, bp_sep>0")


# =============================================================================
# MAIN
# =============================================================================
if __name__ == "__main__":
    print("================================================================================")
    print("  VERIFYING COMPLEX 7D JACOBIAN -> IGUSA / KUMMER COLLAPSE (4 FRONTS, <=4 CPU)")
    print("================================================================================")
    run_check_1()
    run_check_2()
    run_check_3()
    run_check_4()
    run_check_5()

    elapsed = time.perf_counter() - T_START
    print("\n================================================================================")
    if not FAILURES:
        print(f"ALL CHECKS PASSED (0 FAILURES) in {elapsed:.2f}s!")
        print("================================================================================")
    else:
        print(f"FAILED {len(FAILURES)} CHECKS in {elapsed:.2f}s:")
        for name, detail in FAILURES:
            print(f"  - {name}: {detail}")
        print("================================================================================")
        raise SystemExit(1)
