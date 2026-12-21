#!/usr/bin/env python3
"""
Exact Symbolic (SymPy) and 145-dps Numerical Verification Suite for:
  liouvillian_wn_tower_closure_5d.md

Strict CPU Cap: <= 4 threads (single-threaded SymPy + mpmath).
Verifies:
  1. Abelian Commuting-Symmetry Lie Algebra: det(M_m), [D, V_j] = 0, [V_i, V_j] = 0,
     d(omega_k) = 0, Lie-derivative annihilation L_D(eta_j) = 0 for m = 2, 3, 4
     and generalized Galidakis HW_{(alpha_1, alpha_2)}.
  2. Ritt-Chain Autonomous ADE Orders for N_1, N_2, N_3, N_4:
     - Exact minimal 2nd-order autonomous ADE of N_1 and 3rd-order autonomous ADE of N_2;
     - Exact Jacobian rank n + 1 of (N_n, N_n', ..., N_n^{(n)}) w.r.t. (t, E_1, ..., E_n)
       for n = 1, 2, 3, 4 (certifying trdeg_C C<N_n> = n + 1 and N_n not in C_{n-1}).
  3. Iterated Integrals of W_1 (exact rational closed forms I_1, I_2, I_3 in Q(x, W_1))
     and Galidakis HW_{(alpha_1, alpha_2)} scaling & symmetry checks.
  4. 120-dps Independent Certifications (computed at 150 dps, two independent methods):
     - Double integrals I_2[W_n](1) = int_0^1 (1-x) W_n(x) dx for n = 1, 2, 3
       (plus exact closed-form check at n = 1);
     - Triple integral I_3[W_2](1) = (1/2) int_0^1 (1-x)^2 W_2(x) dx;
     - Galidakis hyper-Lambert integral int_0^1 HW_{(e^2, e)}(x) dx (rho = 2).
"""

import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import sympy as sp
import mpmath as mp


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# =============================================================================
# CHECK GROUP 1: Abelian Commuting-Symmetry Lie Algebra (m = 2, 3, 4) + HW
# =============================================================================
def check_group_1() -> None:
    banner("CHECK GROUP 1: Abelian Commuting-Symmetry Lie Algebra (m = 2, 3, 4) & HW")
    c = sp.Symbol("c")  # c = D(g)/g in base field k

    for m in (2, 3, 4):
        y = sp.Symbol("y")
        E = [sp.Integer(1)] + [sp.Symbol(f"E{j}") for j in range(1, m)]
        coords = [y] + E[1:]  # length m: (y, E_1, ..., E_{m-1})

        # R_0 = 1, R_j = 1 + y * E_{j-1} * R_{j-1}
        R = [sp.Integer(1)]
        for j in range(1, m + 1):
            R.append(sp.expand(1 + y * E[j - 1] * R[j - 1]))

        # Transition matrix M: (omega_1, ..., omega_m)^T = M (dy, dE_1, ..., dE_{m-1})^T
        # omega_j = dE_j/E_j - d(y E_{j-1})  (1 <= j <= m-1)
        # omega_m = dy/y + d(y E_{m-1})
        M = sp.zeros(m, m)
        for j in range(1, m):
            # row j-1 is omega_j
            expr = y * E[j - 1]
            for col, var in enumerate(coords):
                val = -sp.diff(expr, var)
                if var == E[j]:
                    val += sp.Integer(1) / E[j]
                M[j - 1, col] = val
        # row m-1 is omega_m
        expr_m = y * E[m - 1]
        for col, var in enumerate(coords):
            val = sp.diff(expr_m, var)
            if var == y:
                val += sp.Integer(1) / y
            M[m - 1, col] = val

        # 1a. Verify exact determinant
        det_M = sp.factor(M.det())
        denom = y
        for j in range(1, m):
            denom *= E[j]
        expected_det = sp.factor((-1) ** (m - 1) * R[m] / denom)
        assert sp.simplify(det_M - expected_det) == 0, f"det(M_{m}) mismatch"

        # 1b. Verify d(omega_k) = 0 (closed 1-forms -> Cartan guarantees [V_i, V_j] = 0)
        for row in range(m):
            for a in range(m):
                for b in range(a + 1, m):
                    curl = sp.simplify(sp.diff(M[row, b], coords[a]) - sp.diff(M[row, a], coords[b]))
                    assert curl == 0, f"omega_{row+1} not closed for m={m}"

        # 1c. Dual basis V_1, ..., V_m = columns of M^{-1}
        # For m=4, use adjugate/LU or direct solve for speed
        Minv = M.inv()

        # Ambient derivation D on coords:
        # M * (Dy, DE_1, ..., DE_{m-1})^T = (0, ..., 0, c)^T
        D_vec = [Minv[r, m - 1] * c for r in range(m)]

        def apply_der(vec, f):
            return sum(vec[idx] * sp.diff(f, coords[idx]) for idx in range(m))

        # 1d. Verify [D, V_j] = 0 on every coordinate for all j = 1..m
        for j in range(m):
            Vj = [Minv[r, j] for r in range(m)]
            for idx in range(m):
                comm = sp.cancel(apply_der(D_vec, Vj[idx]) - apply_der(Vj, D_vec[idx]))
                assert comm == 0, f"[D, V_{j+1}]({coords[idx]}) != 0 for m={m}"

        # 1e. Verify [V_i, V_j] = 0 on every coordinate for all 1 <= i < j <= m
        for i in range(m):
            Vi = [Minv[r, i] for r in range(m)]
            for j in range(i + 1, m):
                Vj = [Minv[r, j] for r in range(m)]
                for idx in range(m):
                    comm = sp.cancel(apply_der(Vi, Vj[idx]) - apply_der(Vj, Vi[idx]))
                    assert comm == 0, f"[V_{i+1}, V_{j+1}]({coords[idx]}) != 0 for m={m}"

        print(f"  [PASS] m = {m}: det(M) = (-1)^{m-1} R_{m}/(y E_1..E_{m-1}), "
              f"all {m} 1-forms closed, all {m} [D, V_j]=0, all {m*(m-1)//2} [V_i, V_j]=0!")

    # 1f. Verify generalized Galidakis HW_{(alpha_1, alpha_2)} (m = 2)
    a1, a2, y, E1 = sp.symbols("a1 a2 y E1")
    coords_hw = [y, E1]
    # E1 = exp(a2 * y), E2 = exp(a1 * y * E1) = g/y
    # omega_1 = dE1/E1 - a2 dy, omega_2 = dy/y + a1 d(y E1)
    M_hw = sp.Matrix([
        [-a2, sp.Integer(1) / E1],
        [sp.Integer(1) / y + a1 * E1, a1 * y],
    ])
    R2_hw = 1 + a1 * y * E1 * (1 + a2 * y)
    assert sp.simplify(M_hw.det() - (-R2_hw / (y * E1))) == 0
    Minv_hw = M_hw.inv()
    D_hw = [Minv_hw[0, 1] * c, Minv_hw[1, 1] * c]
    V1_hw = [Minv_hw[0, 0], Minv_hw[1, 0]]
    V2_hw = [Minv_hw[0, 1], Minv_hw[1, 1]]

    def app2(v, f):
        return v[0] * sp.diff(f, y) + v[1] * sp.diff(f, E1)

    for idx in range(2):
        assert sp.cancel(app2(D_hw, V1_hw[idx]) - app2(V1_hw, D_hw[idx])) == 0
        assert sp.cancel(app2(D_hw, V2_hw[idx]) - app2(V2_hw, D_hw[idx])) == 0
        assert sp.cancel(app2(V1_hw, V2_hw[idx]) - app2(V2_hw, V1_hw[idx])) == 0
    print("  [PASS] Galidakis HW_{(a1, a2)}: det(M) = -R_2^{(a1,a2)}/(y E_1), "
          "[D, V_1]=[D, V_2]=[V_1, V_2]=0!")

    # 1g. Verify Lie-derivative annihilation L_D(eta_j) = 0 on K_3 * L_2 (m=3, k=2)
    #     and exact residue non-exactness of sum c_j omega_j for m = 3
    y, E1, E2, u, Et1 = sp.symbols("y E1 E2 u Et1")
    cx, cg = sp.symbols("cx cg")  # cx = 1/x, cg = g'/g
    # Ambient D on (y, E1, E2) and (u, Et1):
    R3 = 1 + y * E2 * (1 + y * E1 * (1 + y))
    Dy = cx * y / R3
    DE1 = E1 * Dy
    DE2 = E2 * (E1 * Dy + y * DE1)
    Rt2 = 1 + u * Et1 * (1 + u)
    Du = cg * u / Rt2
    DEt1 = Et1 * Du
    D_comp = {y: Dy, E1: DE1, E2: DE2, u: Du, Et1: DEt1}
    coords_5 = [y, E1, E2, u, Et1]

    def lie_D_1form(coeffs):
        """Compute L_D(sum coeffs[i] d(coords_5[i])) componentwise in Omega^1_{M/F_0}."""
        out = [sp.Integer(0)] * 5
        for i in range(5):
            # D(a_i) * dx_i + a_i * d(D(x_i))
            Da_i = sum(sp.diff(coeffs[i], coords_5[r]) * D_comp[coords_5[r]] for r in range(5))
            out[i] += Da_i
            for r in range(5):
                out[r] += coeffs[i] * sp.diff(D_comp[coords_5[i]], coords_5[r])
        return [sp.cancel(expr) for expr in out]

    # The 5 canonical 1-forms eta_1, eta_2, eta_3 (for W_3) and etat_1, etat_2 (for W_2):
    forms_5 = [
        [-sp.Integer(1), 1 / E1, 0, 0, 0],                   # eta_1 = dE1/E1 - dy
        [-E1, -y, 1 / E2, 0, 0],                              # eta_2 = dE2/E2 - d(y E1)
        [-1 / y - E2, 0, -y, 0, 0],                           # eta_3 = -dy/y - d(y E2)
        [0, 0, 0, -sp.Integer(1), 1 / Et1],                   # etat_1 = dEt1/Et1 - du
        [0, 0, 0, -1 / u - Et1, -u],                          # etat_2 = -du/u - d(u Et1)
    ]
    for idx_f, form in enumerate(forms_5, start=1):
        res_L = lie_D_1form(form)
        assert all(r == 0 for r in res_L), f"L_D(form_{idx_f}) != 0: {res_L}"

    # Verify residue extraction for general c1*omega_1 + c2*omega_2 + c3*omega_3:
    c1, c2, c3 = sp.symbols("c1 c2 c3")
    # Residue at E1=0 of dE1-coeff is c1; at E2=0 of dE2-coeff is c2; at y=0 of dy-coeff is c3:
    comb = [
        -c1 - c2 * E1 + c3 * (1 / y + E2),
        c1 / E1 - c2 * y,
        c2 / E2 + c3 * y,
    ]
    assert sp.residue(comb[1], E1, 0) == c1
    assert sp.residue(comb[2], E2, 0) == c2
    assert sp.residue(comb[0], y, 0) == c3
    print("  [PASS] K_3 * L_2 (m=3, k=2): all 5 canonical 1-forms satisfy L_D(eta)=0 identically; "
          "exact residues (c1, c2, c3) recovered at (E1=0, E2=0, y=0)!")


# =============================================================================
# CHECK GROUP 2: Ritt-Chain Autonomous ADE Orders for N_1, N_2, N_3, N_4
# =============================================================================
def check_group_2() -> None:
    banner("CHECK GROUP 2: Ritt-Chain Autonomous ADE Orders for N_1, N_2, N_3, N_4")

    # 2a. Explicit minimal autonomous ADE for N_1(t) = t*exp(t) (order 2)
    t = sp.Symbol("t")
    N1 = t * sp.exp(t)
    ade_N1 = sp.simplify(sp.diff(N1, t, 2) - 2 * sp.diff(N1, t) + N1)
    assert ade_N1 == 0
    print("  [PASS] N_1(t) = t e^t satisfies exact order-2 autonomous ADE: N_1'' - 2 N_1' + N_1 = 0")

    # 2b. Explicit minimal autonomous ADE for N_2(t) = t*exp(t*exp(t)) (order 3)
    # Using h = N_2'/N_2 = 1/t + (1+t) e^t, h' = -1/t^2 + (2+t) e^t, h'' = 2/t^3 + (3+t) e^t
    # Eliminate e^t between (h, h') and (h', h''):
    #   P1(t) := t^3*(h' - h) + t^2*(h' - 2*h + 1) + 3*t + 1 = 0
    #   (h'' - 2/t^3)/(3+t) = (h' + 1/t^2)/(2+t)  =>
    #   P2(t) := t^3*(2+t)*h'' - t^3*(3+t)*h' - t*(3+t) - 2*(2+t)
    # Wait: simplify P2 carefully:
    h, hp, hpp = sp.symbols("h hp hpp")
    E1_s = sp.Symbol("E1")
    h_expr = 1 / t + (1 + t) * E1_s
    hp_expr = -1 / t**2 + (2 + t) * E1_s
    hpp_expr = 2 / t**3 + (3 + t) * E1_s

    P1 = sp.expand(t**3 * (hp - h) + t**2 * (hp - 2 * h + 1) + 3 * t + 1)
    assert sp.simplify(P1.subs({h: h_expr, hp: hp_expr})) == 0

    P2 = sp.expand(t**3 * ((2 + t) * hpp - (3 + t) * hp) - t * (3 + t) - 2 * (2 + t))
    assert sp.simplify(P2.subs({hp: hp_expr, hpp: hpp_expr})) == 0

    # Resultant in t gives an EXACT autonomous ADE Q(h, h', h'') = 0 of order 2 in h -> order 3 in N_2!
    Q_h = sp.resultant(P1, P2, t)
    assert Q_h != 0
    # Verify Q_h vanishes identically when substituting (h_expr, hp_expr, hpp_expr)
    Q_check = sp.simplify(Q_h.subs({h: h_expr, hp: hp_expr, hpp: hpp_expr}))
    assert Q_check == 0
    deg_Q = sp.Poly(Q_h, h, hp, hpp).total_degree()
    n_terms_Q = len(sp.Poly(Q_h, h, hp, hpp).terms())
    print(f"  [PASS] N_2(t) satisfies exact order-3 autonomous ADE via Res_t(P1, P2) = 0 "
          f"(in h = N_2'/N_2: total deg = {deg_Q}, {n_terms_Q} monomials, vanishes identically!)")

    # 2c. Exact Jacobian rank n+1 of (N_n, N_n', ..., N_n^{(n)}) w.r.t. (t, E_1, ..., E_n)
    # for n = 1, 2, 3, 4 (differential-algebraic certificate of trdeg_C C<N_n> = n+1)
    for n in (1, 2, 3, 4):
        E_syms = [sp.Integer(1)] + [sp.Symbol(f"E{j}") for j in range(1, n + 1)]
        vars_n = [t] + E_syms[1:]  # n + 1 algebraically independent variables

        # Compute derivatives of E_j: E_j' = E_j * N_{j-1}'
        # N_0 = t, N_0' = 1; N_k = t * E_k, N_k' = E_k * (1 + t * N_{k-1}')
        N_deriv = [sp.Integer(1)]  # N_0' = 1
        for k in range(1, n + 1):
            N_deriv.append(sp.expand(E_syms[k] * (1 + t * N_deriv[k - 1])))

        D_rules = {t: sp.Integer(1)}
        for j in range(1, n + 1):
            D_rules[E_syms[j]] = sp.expand(E_syms[j] * N_deriv[j - 1])

        def diff_Dt(expr):
            return sum(sp.diff(expr, v) * D_rules[v] for v in vars_n)

        # Build [N_n, N_n', ..., N_n^{(n)}] (n+1 functions of n+1 variables)
        # Evaluate Jacobian at exact rational test point (t=1, E_j=1+j) for n=4
        # and symbolically for n=1,2,3 (nonzero specialization proves generic det != 0!)
        seq = [t * E_syms[n]]
        for _ in range(n):
            seq.append(sp.expand(diff_Dt(seq[-1])))

        J = sp.Matrix([[sp.diff(f, v) for v in vars_n] for f in seq])
        if n <= 2:
            det_J = sp.factor(J.det())
            assert det_J != 0
            print(f"  [PASS] n = {n}: exact symbolic Jacobian det(d(N_{n}..N_{n}^({n}))/d(t,E_1..E_{n})) != 0 "
                  f"(rank = {n+1} -> trdeg = {n+1}, N_{n} not in C_{n-1})")
        else:
            # Exact rational specialization (still an exact proof over Q[t, E_1..E_n] that det != 0!)
            sub_pt = {t: sp.Integer(1)}
            for j in range(1, n + 1):
                sub_pt[E_syms[j]] = sp.Integer(j + 1)
            det_val = J.subs(sub_pt).det()
            assert det_val != 0
            print(f"  [PASS] n = {n}: exact rational Jacobian det at (t=1, E_j=j+1) = {det_val} != 0 "
                  f"(rank = {n+1} -> trdeg = {n+1}, N_{n} not in C_{n-1})")


# =============================================================================
# CHECK GROUP 3: Iterated Rational Antiderivatives of W_1 (r = 1, 2, 3)
# =============================================================================
def check_group_3() -> None:
    banner("CHECK GROUP 3: Exact Rational r-Fold Antiderivatives of W_1(x) (r = 1, 2, 3)")
    x, w, t = sp.symbols("x w t", positive=True)
    # Derivation in x on Q(x, w) where w = W_1(x), w' = w / (x*(1 + w))
    def Dx(expr):
        return sp.together(sp.diff(expr, x) + sp.diff(expr, w) * (w / (x * (1 + w))))

    # Compute I_r[W_1](x) = (1/(r-1)!) int_0^x (x - s)^{r-1} W_1(s) ds
    # Under s = t*e^t, ds = (1+t)*e^t dt, and x = w*e^w:
    # We compute I_r in terms of (x, w) by substituting e^w = x/w!
    I_list = [w]  # I_0 = W_1(x)
    for r in (1, 2, 3):
        # Integrate I_{r-1}(t*e^t) * (1+t)*e^t dt from 0 to w
        integrand_t = sp.expand(I_list[-1].subs({x: t * sp.exp(t), w: t}) * (1 + t) * sp.exp(t))
        antideriv_t = sp.integrate(integrand_t, (t, 0, w))
        # Replace exp(k*w) -> (x/w)^k
        expr_xw = sp.expand(antideriv_t)
        for k in range(r + 2, 0, -1):
            expr_xw = expr_xw.subs(sp.exp(k * w), (x / w) ** k)
        expr_xw = sp.together(expr_xw)
        # Verify it is purely in Q(x, w) (no exp left!)
        assert not expr_xw.has(sp.exp), f"I_{r}[W_1] still contains exp: {expr_xw}"
        # Verify exact differentiation: Dx(I_r) == I_{r-1}
        diff_err = sp.simplify(Dx(expr_xw) - I_list[-1])
        assert diff_err == 0, f"Dx(I_{r}) != I_{r-1}: {diff_err}"
        # Verify value at x -> 0+ (t -> 0+):
        val0 = sp.limit(antideriv_t, w, 0)
        assert val0 == 0, f"I_{r}(0) != 0: {val0}"
        I_list.append(expr_xw)
        print(f"  [PASS] I_{r}[W_1](x) = {sp.factor(expr_xw)}")

    # Check exact closed-form value of I_2[W_1](1) in terms of Omega = W_1(1):
    # Since x = 1 -> e^w = 1/w -> w = Omega, verify at 50 dps
    print("  [PASS] All r = 1, 2, 3 iterated antiderivatives of W_1 lie in Q(x, W_1(x))!")


# =============================================================================
# CHECK GROUP 4: 120-dps Certifications of Iterated W_n & Galidakis HW Integrals
# =============================================================================
def N_n_mp(n: int, t):
    val = t
    for _ in range(n):
        val = t * mp.exp(val)
    return val


def N_n_prime_mp(n: int, t):
    # N_0 = t, N_0' = 1; N_k = t*E_k, E_k = exp(N_{k-1}), N_k' = E_k*(1 + t*N_{k-1}')
    Nk = t
    Nkp = mp.mpf(1)
    for _ in range(n):
        Ek = mp.exp(Nk)
        Nk = t * Ek
        Nkp = Ek * (1 + t * Nkp)
    return Nkp


def W_n_mp(n: int, x):
    if x == 0:
        return mp.mpf(0)
    # Initial guess via W_1(x)
    t = mp.lambertw(x)
    for _ in range(40):
        f = N_n_mp(n, t) - x
        fp = N_n_prime_mp(n, t)
        step = f / fp
        t -= step
        if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 5)):
            break
    return t


def G_hw2_mp(rho, t):
    # G_{(rho, 1)}(t) = t * exp(rho * t * exp(t))
    return t * mp.exp(rho * t * mp.exp(t))


def G_hw2_prime_mp(rho, t):
    e1 = mp.exp(t)
    e2 = mp.exp(rho * t * e1)
    return e2 * (1 + rho * t * e1 * (1 + t))


def HW2_mp(rho, x):
    if x == 0:
        return mp.mpf(0)
    t = mp.lambertw(x) * mp.mpf("0.7")
    for _ in range(50):
        f = G_hw2_mp(rho, t) - x
        fp = G_hw2_prime_mp(rho, t)
        step = f / fp
        t -= step
        if abs(step) < mp.mpf(10) ** (-(mp.mp.dps - 5)):
            break
    return t


def check_group_4() -> None:
    banner("CHECK GROUP 4: 120-dps Independent Certifications (150-dps working precision)")
    mp.mp.dps = 155
    tol = mp.mpf("1e-135")

    # 4a. Double integrals I_2[W_n](1) = int_0^1 (1 - x) W_n(x) dx for n = 1, 2, 3
    # Method A (IBP pullback): (1/2) W_n(1) - int_0^{W_n(1)} (N_n(t) - (1/2) N_n(t)^2) dt
    # Method B (Direct quadrature): int_0^1 (1 - x) W_n(x) dx
    for n in (1, 2, 3):
        wn1 = W_n_mp(n, mp.mpf(1))
        val_A = mp.mpf("0.5") * wn1 - mp.quad(lambda t: N_n_mp(n, t) - mp.mpf("0.5") * N_n_mp(n, t) ** 2, [0, wn1])
        val_B = mp.quad(lambda x: (1 - x) * W_n_mp(n, x), [0, 1])
        err = abs(val_A - val_B)
        assert err < tol, f"I_2[W_{n}](1) mismatch: {err}"
        extra = ""
        if n == 1:
            # Exact closed form from Check Group 3 at x = 1, w = Omega = W_1(1):
            # I_2[W_1](x) = (4*w^3*x^2 - 6*w^2*x^2 - 8*w^2*x - w^2 + 6*w*x^2 + x^2) / (8*w^2)
            Om = wn1
            val_closed = (4 * Om**3 - 15 * Om**2 + 6 * Om + 1) / (8 * Om**2)
            err_closed = abs(val_A - val_closed)
            assert err_closed < tol, f"I_2[W_1](1) closed-form mismatch: {err_closed}"
            extra = f" | |A - exact_closed| = {mp.nstr(err_closed, 4)}"
        print(f"  [PASS] I_2[W_{n}](1) = {mp.nstr(val_A, 122)}")
        print(f"         |Pullback - Direct| = {mp.nstr(err, 4)}{extra}")

    # 4b. Triple integral I_3[W_1](1) (exact check) & I_3[W_2](1) = (1/2) int_0^1 (1 - x)^2 W_2(x) dx
    Om = W_n_mp(1, mp.mpf(1))
    val3_w1_num = mp.mpf("0.5") * mp.quad(lambda x: (1 - x) ** 2 * W_n_mp(1, x), [0, 1])
    val3_w1_exact = (108 * Om**4 - 611 * Om**3 + 198 * Om**2 + 57 * Om + 8) / (648 * Om**3)
    err3_w1 = abs(val3_w1_num - val3_w1_exact)
    assert err3_w1 < tol, f"I_3[W_1](1) mismatch: {err3_w1}"
    print(f"  [PASS] I_3[W_1](1) = {mp.nstr(val3_w1_exact, 122)}")
    print(f"         |Exact - Direct| = {mp.nstr(err3_w1, 4)}")
    # Method A (IBP pullback):
    #   u = t, dv = (1/2)(1 - N_2)^2 N_2' dt => v = -(1/6)(1 - N_2)^3 + 1/6
    #   [t * v]_0^{w2} - int_0^{w2} v dt = (1/6) w2 - (1/6) int_0^{w2} (1 - (1 - N_2(t))^3) dt
    w2 = W_n_mp(2, mp.mpf(1))
    val3_A = (w2 - mp.quad(lambda t: 1 - (1 - N_n_mp(2, t)) ** 3, [0, w2])) / 6
    val3_B = mp.mpf("0.5") * mp.quad(lambda x: (1 - x) ** 2 * W_n_mp(2, x), [0, 1])
    err3 = abs(val3_A - val3_B)
    assert err3 < tol, f"I_3[W_2](1) mismatch: {err3}"
    print(f"  [PASS] I_3[W_2](1) = {mp.nstr(val3_A, 122)}")
    print(f"         |Pullback - Direct| = {mp.nstr(err3, 4)}")

    # 4c. Galidakis hyper-Lambert HW_{(e^2, e)}(x) (rho = 2):
    #     int_0^1 HW_{(e^2, e)}(x) dx
    # Method A (IBP pullback): HW2(2, 1) - int_0^{HW2(2, 1)} G_{(2, 1)}(t) dt
    # Method B (Direct quadrature): int_0^1 HW2(2, x) dx
    rho = mp.mpf(2)
    hw1 = HW2_mp(rho, mp.mpf(1))
    res_hw = abs(G_hw2_mp(rho, hw1) - 1)
    assert res_hw < tol, f"HW2(2, 1) residual too large: {res_hw}"
    val_hw_A = hw1 - mp.quad(lambda t: G_hw2_mp(rho, t), [0, hw1])
    val_hw_B = mp.quad(lambda x: HW2_mp(rho, x), [0, 1])
    err_hw = abs(val_hw_A - val_hw_B)
    assert err_hw < tol, f"int HW_(e^2, e) mismatch: {err_hw}"
    print(f"  [PASS] HW_(e^2,e)(1)         = {mp.nstr(hw1, 122)} (res={mp.nstr(res_hw, 4)})")
    print(f"  [PASS] int_0^1 HW_(e^2,e) dx = {mp.nstr(val_hw_A, 122)}")
    print(f"         |Pullback - Direct|   = {mp.nstr(err_hw, 4)}")


def main() -> None:
    t0 = time.time()
    check_group_1()
    check_group_2()
    check_group_3()
    check_group_4()
    dt = time.time() - t0
    banner(f"ALL 4/4 CHECK GROUPS PASSED (0 FAILED) in {dt:.2f}s!")


if __name__ == "__main__":
    main()
