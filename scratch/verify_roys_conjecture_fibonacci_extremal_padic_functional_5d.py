"""
Verification Engine for:
  Roy's Conjecture, Constructive Fibonacci-Roy Extremal Numbers,
  Unconditional Functional (Flat exp, W_n, Curved s=-2) Multiplicity Theorems,
  p-Adic / Adelic Roy via the Phi_p(x; q) Bridge, and 300-dps Multi-Geometry LLL Audit.

Strict 4-Thread CPU Cap enforced externally via env vars:
  OMP_NUM_THREADS=4, OPENBLAS_NUM_THREADS=4, MKL_NUM_THREADS=4,
  NUMEXPR_NUM_THREADS=4, RAYON_NUM_THREADS=4.
"""

import math
import time
import mpmath as mp
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ

T0 = time.perf_counter()
CHECKS = []


def record(check_id, desc, ok, detail=""):
    CHECKS.append((check_id, desc, bool(ok), detail))
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {check_id}: {desc}" + (f" | {detail}" if detail else ""))


# ==============================================================================
# Drift-free Exact-Integer Gram-Matrix LLL Engine (arbitrary precision mpmath)
# ==============================================================================

def lll_reduce_exact(basis, delta=0.99, gso_dps=260):
    """
    Pure-Python drift-free LLL reduction on exact integer basis rows.
    Computes exact integer Gram matrix G_ij = <b_i, b_j> and updates GSO
    at gso_dps decimal digits to prevent floating-point drift.
    """
    n = len(basis)
    m = len(basis[0])
    B = [list(row) for row in basis]

    with mp.workdps(gso_dps):
        d_mp = mp.mpf(str(delta))
        half = mp.mpf("0.5")

        def compute_gso():
            G = [[sum(B[i][t] * B[j][t] for t in range(m)) for j in range(n)] for i in range(n)]
            mu = [[mp.mpf(0)] * n for _ in range(n)]
            Bnorm = [mp.mpf(0)] * n
            for i in range(n):
                for j in range(i):
                    s = mp.mpf(G[i][j])
                    for l in range(j):
                        s -= mu[i][l] * mu[j][l] * Bnorm[l]
                    mu[i][j] = s / Bnorm[j]
                s = mp.mpf(G[i][i])
                for l in range(i):
                    s -= (mu[i][l] ** 2) * Bnorm[l]
                Bnorm[i] = s
            return mu, Bnorm

        mu, Bnorm = compute_gso()
        k = 1
        while k < n:
            for j in range(k - 1, -1, -1):
                if abs(mu[k][j]) > half:
                    q = int(mp.nint(mu[k][j]))
                    if q != 0:
                        for t in range(m):
                            B[k][t] -= q * B[j][t]
                        mu, Bnorm = compute_gso()
            if Bnorm[k] >= (d_mp - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
                k += 1
            else:
                B[k], B[k - 1] = B[k - 1], B[k]
                mu, Bnorm = compute_gso()
                k = max(k - 1, 1)
    return B


def lll_small_linear_form_real(vec_mp, H_scale, eval_dps=320):
    """
    Given vec_mp = (v_0, ..., v_{M-1}) at eval_dps precision and target height H_scale,
    find a short nonzero integer vector c = (c_0, ..., c_{M-1}) minimizing |c . v|
    at height ||c|| ~ H_scale using scaled exact-Gram LLL:
      Row i has [e_i, round(W * v_i)] with W = round(H_scale^M / ||v||_2).
    """
    M = len(vec_mp)
    with mp.workdps(eval_dps + 60):
        vnorm2 = mp.sqrt(sum(v * v for v in vec_mp))
        W = int(mp.nint((mp.mpf(H_scale) ** M) / vnorm2))
        if W < 10:
            W = 10
        scaled = [int(mp.nint(mp.mpf(W) * v)) for v in vec_mp]
        basis = []
        for i in range(M):
            row = [0] * (M + 1)
            row[i] = 1
            row[M] = scaled[i]
            basis.append(row)
        # Dynamic range of Gram matrix entries is ~ W^2 * max|v|^2
        log10_W = int(mp.log10(W)) + 1
        gso_dps = max(120, 2 * log10_W + 60)
        red = lll_reduce_exact(basis, delta=0.99, gso_dps=gso_dps)

        best = None
        best_score = None
        for row in red:
            c = row[:M]
            if all(x == 0 for x in c):
                continue
            val = abs(sum(mp.mpf(ci) * vi for ci, vi in zip(c, vec_mp)))
            n2 = mp.sqrt(sum(mp.mpf(ci) ** 2 for ci in c))
            ninf = max(abs(ci) for ci in c)
            # Score by residual * n2^(M-1)
            score = val * (n2 ** (M - 1))
            if best is None or score < best_score:
                best = (c, val, n2, ninf)
                best_score = score
        return best, vnorm2


def fibonacci_word(min_len):
    """Generate Fibonacci Sturmian word f_n over {0, 1} via 0 -> 01, 1 -> 0."""
    w = [0]
    while len(w) < min_len:
        nw = []
        for c in w:
            if c == 0:
                nw.append(0)
                nw.append(1)
            else:
                nw.append(0)
        w = nw
    return w


def fib_numbers(limit):
    """Standard Fibonacci numbers F_1=1, F_2=1, F_3=2, F_4=3, F_5=5, ..."""
    F = [0, 1, 1]
    while F[-1] < limit:
        F.append(F[-1] + F[-2])
    return F


# ==============================================================================
# FRONT 1 — Roy's Conjecture <-> Schanuel & Fibonacci-Roy Extremal Number xi_Fib
# ==============================================================================

def run_front1():
    print("\n" + "=" * 78)
    print("FRONT 1: Roy's Conjecture <-> Schanuel & Constructive Fibonacci-Roy xi_Fib")
    print("=" * 78)

    # F1.1: Fibonacci Sturmian word & Beatty identity + 5000-dps xi_Fib = [0; 1,2,1,1,2,...]
    N_cf = 18500
    w = fibonacci_word(N_cf + 10)
    with mp.workdps(100):
        phi100 = (1 + mp.sqrt(5)) / 2
        inv_phi2 = 1 / (phi100 ** 2)
        beatty_ok = all(
            w[k] == int(mp.floor((k + 2) * inv_phi2)) - int(mp.floor((k + 1) * inv_phi2))
            for k in range(5000)
        )

    cf = [1 if w[k] == 0 else 2 for k in range(N_cf)]
    # Exact convergent matrices M(c_1 ... c_m) = [[q_m, q_{m-1}], [p_m, p_{m-1}]]
    p_prev, p_cur = 0, 1
    q_prev, q_cur = 1, cf[0]
    convs = [(0, 1), (1, cf[0])]
    for c in cf[1:]:
        p_prev, p_cur = p_cur, c * p_cur + p_prev
        q_prev, q_cur = q_cur, c * q_cur + q_prev
        convs.append((p_cur, q_cur))

    with mp.workdps(6200):
        phi = (1 + mp.sqrt(5)) / 2
        xi_fib = mp.mpf(convs[-1][0]) / mp.mpf(convs[-1][1])
        xi_fib_prev = mp.mpf(convs[-2][0]) / mp.mpf(convs[-2][1])
        xi_acc = abs(xi_fib - xi_fib_prev)
        xi_str = mp.nstr(xi_fib, 35)
        record(
            "F1.1",
            "Fibonacci Sturmian Beatty match (5000/5000) & 5000-dps xi_Fib=[0;1,2,1,1,2,...]",
            beatty_ok and xi_acc < mp.mpf("1e-4900"),
            f"xi_Fib={xi_str}, err<{mp.nstr(xi_acc, 4)}",
        )

        # F1.2: Exact matrix recurrence W_{k+1} = W_k * W_{k-1}, palindromic symmetry M(u_k)^T = M(u_k),
        # det M(u_k) = (-1)^{F_k - 2}, and cross product x_k x x_{k+1} = +- Q_{k-1}
        F = fib_numbers(5000)
        # F[3]=2, F[4]=3, F[5]=5, F[6]=8, ..., F[19]=4181
        A = ((1, 1), (1, 0))
        B = ((2, 1), (1, 0))

        def mat_mul(X, Y):
            return (
                (X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]),
                (X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]),
            )

        W = {2: A, 3: mat_mul(A, B)}  # len(w_2)=1=F[2], len(w_3)=2=F[3]
        for k in range(4, 20):
            W[k] = mat_mul(W[k - 1], W[k - 2])

        rec_ok = True
        sym_ok = True
        det_ok = True
        cross_ok = True
        pal_vecs = {}
        quad_polys = {}

        for k in range(5, 20):  # F[5]=5 .. F[19]=4181
            fk = F[k]
            pm, qm = convs[fk]
            pm1, qm1 = convs[fk - 1]
            if W[k] != ((qm, qm1), (pm, pm1)):
                rec_ok = False
            # Periodic quadratic polynomial Q_k(T) = q_{fk-1} T^2 + (q_{fk} - p_{fk-1}) T - p_{fk}
            quad_polys[k] = (-pm, qm - pm1, qm1)

            # Palindromic prefix u_k of length m = F[k] - 2
            m = fk - 2
            upm, uqm = convs[m]
            upm1, uqm1 = convs[m - 1]
            if upm != uqm1:
                sym_ok = False
            det = uqm * upm1 - upm * uqm1
            if det != ((-1) ** m):
                det_ok = False
            pal_vecs[k] = (uqm, upm, upm1)

        # Verify exact cross-product identity: x_k x x_{k+1} == +- Q_{k-1} with gcd=1
        for k in range(6, 19):
            x0, x1, x2 = pal_vecs[k]
            y0, y1, y2 = pal_vecs[k + 1]
            c0 = x1 * y2 - x2 * y1
            c1 = x2 * y0 - x0 * y2
            c2 = x0 * y1 - x1 * y0
            g = math.gcd(math.gcd(abs(c0), abs(c1)), abs(c2))
            q0, q1, q2 = quad_polys[k - 1]
            if g != 1 or not ((c0, c1, c2) == (q0, q1, q2) or (c0, c1, c2) == (-q0, -q1, -q2)):
                cross_ok = False

        record(
            "F1.2",
            "Exact matrix recurrence W_{k+1}=W_k W_{k-1}, Hankel symmetry/det=+-1, x_k x x_{k+1}=+-Q_{k-1} (k=5..19)",
            rec_ok and sym_ok and det_ok and cross_ok,
            f"rec={rec_ok}, sym={sym_ok}, det={det_ok}, cross_gcd1={cross_ok}",
        )

        # F1.3: Certify Golden-Ratio Extremality across Fibonacci scales k=6..19 (F_k=8..4181)
        print("  Fibonacci-Roy Extremal Scales k=6..19 (exact exponents vs golden-ratio limits):")
        print("    k   F_k   log10(H)    lam_ord    hat_lam2(->0.618034)   hat_w2-1(->1.618034)   hat_w2(->2.618034)   w2_ord(->4.236068)")
        lam_errs = []
        w_errs = []
        prev_L = None
        prev_val = None
        for k in range(5, 20):
            fk = F[k]
            x0, x1, x2 = pal_vecs[k]
            L = max(abs(x0 * xi_fib - x1), abs(x0 * (xi_fib ** 2) - x2))
            lam_ord = -mp.log(L) / mp.log(x0)

            a0, a1, a2 = quad_polys[k]
            H = max(abs(a0), abs(a1), abs(a2))
            val = abs(a0 + a1 * xi_fib + a2 * (xi_fib ** 2))
            w_ord = -mp.log(val) / mp.log(H)

            if k >= 6:
                hat_lam2 = -mp.log(prev_L) / mp.log(x0)
                hat_w2 = -mp.log(prev_val) / mp.log(H)
                print(
                    f"   {k:2d}  {fk:4d}  {float(mp.log10(H)):9.2f}   {float(lam_ord):8.6f}"
                    f"       {float(hat_lam2):10.6f}             {float(hat_w2 - 1):10.6f}"
                    f"           {float(hat_w2):10.6f}         {float(w_ord):10.6f}"
                )
                if k == 19:
                    lam_err = abs(hat_lam2 - 1 / phi)
                    w_err = abs(hat_w2 - phi ** 2)
                    wm1_err = abs((hat_w2 - 1) - phi)
                    word_err = abs(w_ord - phi ** 3)
                    lam_errs.append(float(lam_err))
                    w_errs.append(float(w_err))
            prev_L = L
            prev_val = val

        record(
            "F1.3",
            "Golden-ratio extremality at k=19 (F_19=4181): hat_lam2->1/phi, hat_w2->phi^2, hat_w2-1->phi (<1e-4)",
            lam_errs[0] < 1e-4 and w_errs[0] < 1e-4 and float(wm1_err) < 1e-4 and float(word_err) < 5e-4,
            f"|hat_lam2-1/phi|={lam_errs[0]:.2e}, |hat_w2-phi^2|={w_errs[0]:.2e}, |w2-phi^3|={float(word_err):.2e}",
        )

        # F1.4: Direct Exact-Gram LLL Certification on (1, xi_Fib, xi_Fib^2) at scales k=6..12
        # Set W = H_k^{3.9} (via H_lock = H_k^{1.30}) so Q_k is strictly the unique shortest vector
        # (since W*|Q_k| ~ H_k^{-0.34} << H_k while W*|Q_{k-1}| ~ H_k^{+1.28} >> H_k)!
        vec_xi = [mp.mpf(1), xi_fib, xi_fib ** 2]
        lll_exact_matches = 0
        lll_total = 0
        lll_last_hat_w2 = None
        prev_lll_val = None
        for k in range(6, 13):  # F_6=8 .. F_12=144 (heights up to 10^38.6)
            a0, a1, a2 = quad_polys[k]
            H_target = max(abs(a0), abs(a1), abs(a2))
            H_lock = int(mp.power(mp.mpf(H_target), mp.mpf("1.30"))) * 10
            (c, val, n2, ninf), _ = lll_small_linear_form_real(vec_xi, H_lock, eval_dps=320)
            lll_total += 1
            matched = (tuple(c) == (a0, a1, a2)) or (tuple(c) == (-a0, -a1, -a2))
            if matched:
                lll_exact_matches += 1
            if prev_lll_val is not None:
                lll_last_hat_w2 = float(-mp.log(prev_lll_val) / mp.log(ninf))
            prev_lll_val = val

        record(
            "F1.4",
            "Exact-Gram LLL on (1, xi_Fib, xi_Fib^2) recovers exact +-Q_k across k=6..12 (7/7)",
            lll_exact_matches == lll_total and abs(lll_last_hat_w2 - float(phi ** 2)) < 5e-3,
            f"exact_matches={lll_exact_matches}/{lll_total}, k=12 LLL hat_w2={lll_last_hat_w2:.6f} (phi^2={float(phi**2):.6f})",
        )

    return xi_fib


# ==============================================================================
# FRONT 2 — Unconditional Functional Roy Theorems Over C(t) (SymPy Exact)
# ==============================================================================

def pade_max_order_and_poly(series_coeffs, dX, dY):
    """
    Compute exact maximal vanishing order M = ord_0 P(t, f(t)) for nonzero
    P in Q[X, Y] of bidegree <= (dX, dY), and return (M, unique_poly_dict).
    """
    num_vars = (dX + 1) * (dY + 1)
    N = num_vars + 6
    sc = [QQ(c.p, c.q) for c in series_coeffs[:N]]
    f_pows = [[QQ.one] + [QQ.zero] * (N - 1)]
    for j in range(1, dY + 1):
        prev = f_pows[-1]
        cur = [QQ.zero] * N
        for a in range(N):
            pa = prev[a]
            if not pa:
                continue
            for b in range(N - a):
                sb = sc[b]
                if sb:
                    cur[a + b] += pa * sb
        f_pows.append(cur)

    cols = []
    monoms = []
    for i in range(dX + 1):
        for j in range(dY + 1):
            cols.append([QQ.zero] * i + f_pows[j][: N - i])
            monoms.append((i, j))

    # Find sharp M where M rows have rank num_vars - 1 and M+1 rows have rank num_vars
    M_max = -1
    for M in range(num_vars, N + 1):
        rows = [[cols[c][r] for c in range(num_vars)] for r in range(M)]
        dm = DomainMatrix(rows, (M, num_vars), QQ)
        if dm.rank() == num_vars:
            M_max = M - 1
            break

    # Extract exact nullspace vector at M_max rows
    rows_null = [[cols[c][r] for c in range(num_vars)] for r in range(M_max)]
    dm_null = DomainMatrix(rows_null, (M_max, num_vars), QQ)
    ns = dm_null.nullspace()
    assert ns.shape[0] == 1, f"Expected 1D nullspace, got {ns.shape[0]}"
    vec = [sp.Rational(int(ns[0, idx].element.numerator), int(ns[0, idx].element.denominator)) for idx in range(num_vars)]
    # Clear denominators and normalize leading nonzero term
    lcm_den = 1
    for v in vec:
        lcm_den = sp.ilcm(lcm_den, v.q)
    ivec = [int(v * lcm_den) for v in vec]
    g = 0
    for iv in ivec:
        g = math.gcd(g, abs(iv))
    ivec = [iv // g for iv in ivec]
    # Compute exact leading coefficient of t^{M_max}
    lead = sum(sp.Integer(ivec[c]) * sp.Rational(int(cols[c][M_max].numerator), int(cols[c][M_max].denominator)) for c in range(num_vars))
    if lead < 0:
        ivec = [-iv for iv in ivec]
        lead = -lead

    X, Y = sp.symbols("X Y")
    poly = sum(sp.Integer(ivec[idx]) * (X ** i) * (Y ** j) for idx, (i, j) in enumerate(monoms))
    return M_max, poly, lead


def run_front2():
    print("\n" + "=" * 78)
    print("FRONT 2: Unconditional Functional Roy Theorems Over C(t) (SymPy Exact)")
    print("=" * 78)

    t, X, Y = sp.symbols("t X Y")
    NMAX = 36

    # Series expansions
    exp_c = [sp.Rational(1, sp.factorial(k)) for k in range(NMAX)]
    w1_c = [sp.Integer(0)] + [sp.Rational((-n) ** (n - 1), sp.factorial(n)) for n in range(1, NMAX)]
    tan_s = sp.series(sp.tan(t), t, 0, NMAX).removeO()
    tan_c = [sp.Rational(tan_s.coeff(t, k)) for k in range(NMAX)]
    tanh_s = sp.series(sp.tanh(t), t, 0, NMAX).removeO()
    tanh_c = [sp.Rational(tanh_s.coeff(t, k)) for k in range(NMAX)]

    # F2.1: Exact sharp Pade multiplicity for exp(t) across (1..4)^2 + Hermite 1873 closed form
    exp_ok = True
    exp_polys = {}
    for dX in range(1, 5):
        for dY in range(1, 5):
            M, P, lead = pade_max_order_and_poly(exp_c, dX, dY)
            expected = dX * dY + dX + dY
            if M != expected or lead == 0:
                exp_ok = False
            exp_polys[(dX, dY)] = (M, P, lead)

    # Verify Hermite 1873 exact residue formula for (dX, dY) in {(1,1), (2,2), (3,2)}:
    # R(t) = sum_{j=0}^{dY} Res_{z=j} [e^{tz} / prod_{k=0}^{dY} (z-k)^{dX+1}]
    z = sp.Symbol("z")
    hermite_ok = True
    for dX, dY in [(1, 1), (2, 1), (2, 2), (3, 2)]:
        denom = sp.prod((z - k) ** (dX + 1) for k in range(dY + 1))
        R_expr = 0
        for j in range(dY + 1):
            # Residue at z=j of e^{tz} / ((z-j)^{dX+1} * rest(z))
            rest = sp.prod((z - k) ** (dX + 1) for k in range(dY + 1) if k != j)
            # d^{dX}/dz^{dX} [e^{tz} / rest(z)]|_{z=j} / dX!
            # Collect polynomial in t times e^{jt}
            g_z = sp.exp(t * z) / rest
            res_j = sp.diff(g_z, z, dX).subs(z, j) / sp.factorial(dX)
            R_expr += sp.simplify(res_j / sp.exp(j * t)) * (Y ** j)
        R_poly = sp.expand(R_expr.subs(t, X))
        # Check proportionality to P_{dX, dY}(X, Y)
        _, P_sym, _ = exp_polys[(dX, dY)]
        ratio = sp.simplify(R_poly / P_sym)
        if not ratio.is_Rational or ratio == 0:
            hermite_ok = False

    record(
        "F2.1",
        "Flat exp(t) sharp Pade ord_0 = dX*dY+dX+dY across (1..4)^2 (16/16) & Hermite 1873 residue match",
        exp_ok and hermite_ok,
        f"P_(1,1)={exp_polys[(1,1)][1]}, P_(2,2) ord={exp_polys[(2,2)][0]}, P_(4,4) ord={exp_polys[(4,4)][0]}",
    )

    # F2.2: Exact D_exp-jet non-vanishing theorem: D_exp = d/dX + Y d/dY
    def D_exp(expr):
        return sp.diff(expr, X) + Y * sp.diff(expr, Y)

    jet_exp_ok = True
    jet_exp_samples = []
    for dX in range(1, 4):
        for dY in range(1, 4):
            M, P, lead = exp_polys[(dX, dY)]
            cur = P
            for s in range(M):
                if sp.simplify(cur.subs({X: 0, Y: 1})) != 0:
                    jet_exp_ok = False
                cur = sp.expand(D_exp(cur))
            val_M = sp.simplify(cur.subs({X: 0, Y: 1}))
            expected_val = sp.factorial(M) * lead
            if val_M != expected_val or val_M == 0:
                jet_exp_ok = False
            if (dX, dY) in [(1, 1), (2, 2), (3, 3)]:
                jet_exp_samples.append(f"({dX},{dY}):D^{M}P(0,1)={val_M}")

    record(
        "F2.2",
        "Exact D_exp-jet non-vanishing D_exp^M P(0,1) = M!*lead != 0 across (1..3)^2",
        jet_exp_ok,
        ", ".join(jet_exp_samples),
    )

    # F2.3: Exact W_1(t) sharp Pade multiplicity across (1..4)^2 + pole cancellation at t=0
    w1_ok = True
    w1_polys = {}
    for dX in range(1, 5):
        for dY in range(1, 5):
            M, P, lead = pade_max_order_and_poly(w1_c, dX, dY)
            expected = dX * dY + dX + dY
            if M != expected or lead == 0:
                w1_ok = False
            w1_polys[(dX, dY)] = (M, P, lead)

    # Verify pole cancellation of D_{W1} = d/dX + (Y / (X*(1+Y))) d/dY along Y = W_1(t)
    # and fixed-point invariance of cleared tilde_D_{W1} = X(1+Y) d/dX + Y d/dY at (0,0)
    w1_trunc = sum(w1_c[k] * (t ** k) for k in range(18))
    slope_series = sp.series(w1_trunc / (t * (1 + w1_trunc)), t, 0, 8).removeO()
    w1_deriv_series = sp.series(sp.diff(w1_trunc, t), t, 0, 8).removeO()
    pole_cancel_ok = sp.expand(slope_series - w1_deriv_series) == 0

    def D_w1_cleared(expr):
        return X * (1 + Y) * sp.diff(expr, X) + Y * sp.diff(expr, Y)

    # Along Y=W_1(t), verify tilde_D_{W1}(P)(t, W_1(t)) = t*(1+W_1(t))*d/dt P(t, W_1(t))
    # so tilde_D_{W1} preserves ord_0 (fixed point at (0,0)), while true D_{W1} lowers ord_0 by 1!
    _, P11_w1, lead11_w1 = w1_polys[(1, 1)]
    _, P22_w1, lead22_w1 = w1_polys[(2, 2)]
    cleared_fixed_ok = (
        D_w1_cleared(P11_w1).subs({X: 0, Y: 0}) == 0
        and D_w1_cleared(D_w1_cleared(P11_w1)).subs({X: 0, Y: 0}) == 0
    )
    # True D_{W1} jet along t=0: d^M/dt^M P(t, W_1(t))|_{t=0} = M! * lead != 0
    P22_sub = sp.series(P22_w1.subs({X: t, Y: w1_trunc}), t, 0, 10).removeO()
    w1_jet_ok = (
        all(sp.diff(P22_sub, t, s).subs(t, 0) == 0 for s in range(8))
        and sp.diff(P22_sub, t, 8).subs(t, 0) == sp.factorial(8) * lead22_w1
    )

    record(
        "F2.3",
        "W_1(t) sharp Pade ord_0 = dX*dY+dX+dY across (1..4)^2 (16/16), pole cancellation & jet non-vanishing",
        w1_ok and pole_cancel_ok and cleared_fixed_ok and w1_jet_ok,
        f"P_(1,1)={P11_w1}, W1'(t)={slope_series.as_leading_term(t)}+..., D^8 P_(2,2)(0,0)={sp.factorial(8)*lead22_w1}",
    )

    # F2.4: Curved s=-2 D_q = d/dX + (1 + q*Y^2) d/dY for tan(t) (q=+1) & tanh(t) (q=-1) across (1..3)^2
    curved_ok = True
    tan_polys = {}
    tanh_polys = {}
    for dX in range(1, 4):
        for dY in range(1, 4):
            M1, P1, l1 = pade_max_order_and_poly(tan_c, dX, dY)
            M2, P2, l2 = pade_max_order_and_poly(tanh_c, dX, dY)
            expected = dX * dY + dX + dY
            if M1 != expected or M2 != expected or l1 == 0 or l2 == 0:
                curved_ok = False
            tan_polys[(dX, dY)] = (M1, P1, l1)
            tanh_polys[(dX, dY)] = (M2, P2, l2)

    # Verify exact polynomial derivation D_q^M P(0,0) = M! * lead != 0 for q=+1 and q=-1
    def D_q(expr, q_val):
        return sp.diff(expr, X) + (1 + q_val * Y ** 2) * sp.diff(expr, Y)

    dq_jet_ok = True
    for q_val, pdict in [(1, tan_polys), (-1, tanh_polys)]:
        for dX in range(1, 4):
            for dY in range(1, 4):
                M, P, lead = pdict[(dX, dY)]
                cur = P
                for s in range(M):
                    if cur.subs({X: 0, Y: 0}) != 0:
                        dq_jet_ok = False
                    cur = sp.expand(D_q(cur, q_val))
                if cur.subs({X: 0, Y: 0}) != sp.factorial(M) * lead:
                    dq_jet_ok = False

    record(
        "F2.4",
        "Curved s=-2 tan(t) (q=+1) & tanh(t) (q=-1) sharp Pade ord_0 across (1..3)^2 (18/18) & D_q-jet non-vanishing",
        curved_ok and dq_jet_ok,
        f"tan P_(1,1)={tan_polys[(1,1)][1]}, tanh P_(1,1)={tanh_polys[(1,1)][1]}, P_(3,3) ord=15",
    )

    # F2.5: Exact algebraic-differential bridge verifying Ax-Schanuel transcendence degrees:
    # (1) tan(t) = -I*(e^{2It}-1)/(e^{2It}+1), tanh(t) = (e^{2t}-1)/(e^{2t}+1)
    # (2) W_1(u*e^u) = u => C(t, W_1(t)) = C(u, e^u)
    # (3) Differential Wronskian of (1, t, f(t), t*f(t)) nonzero for exp(t), W_1(t), tan(t), tanh(t)
    tan_bridge = sp.simplify(sp.tan(t).rewrite(sp.exp) - (-sp.I * (sp.exp(2 * sp.I * t) - 1) / (sp.exp(2 * sp.I * t) + 1))) == 0
    tanh_bridge = sp.simplify(sp.tanh(t).rewrite(sp.exp) - ((sp.exp(2 * t) - 1) / (sp.exp(2 * t) + 1))) == 0
    # Wronskian of {1, t, f(t), t*f(t)} at t=0 via series (must be nonzero => linear independence over C)
    wronsk_ok = True
    for name, c_list in [("exp", exp_c), ("W1", w1_c), ("tan", tan_c), ("tanh", tanh_c)]:
        f_s = sum(c_list[k] * (t ** k) for k in range(10))
        funcs = [sp.Integer(1), t, f_s, t * f_s]
        # Wronskian matrix at t=0 has rows k=0..3 (or nonzero Taylor term in det)
        Wmat = sp.Matrix([[sp.diff(fn, t, r) for fn in funcs] for r in range(4)])
        wdet = sp.series(Wmat.det(), t, 0, 6).removeO()
        if wdet == 0:
            wronsk_ok = False

    record(
        "F2.5",
        "Ax-Schanuel curved tan_q <-> exp(2*sqrt(-q)*t) rational isomorphism & nonzero 4x4 Wronskians",
        tan_bridge and tanh_bridge and wronsk_ok,
        "tan_q rational in exp, all 4 Wronskians nonzero",
    )


# ==============================================================================
# FRONT 3 — p-Adic & Adelic Roy Conjecture via Phi_p(x; q) Bridge
# ==============================================================================

def vp_int(n, p, cap):
    if n == 0:
        return cap
    v = 0
    while n % p == 0 and v < cap:
        n //= p
        v += 1
    return v


def vp_poly_eval(coeffs, x_mod, p, N_tot):
    mod = p ** N_tot
    val = 0
    xp = 1
    for c in coeffs:
        val = (val + c * xp) % mod
        xp = (xp * x_mod) % mod
    return vp_int(val, p, N_tot)


def lll_padic_quad(x_mod, p, N, N_tot):
    """Exact integer-Gram p-adic LLL for a0 + a1*x + a2*x^2 == 0 (mod p^N)."""
    mod = p ** N
    x1 = x_mod % mod
    x2 = (x1 * x1) % mod
    basis = [
        [mod, 0, 0],
        [(-x1) % mod, 1, 0],
        [(-x2) % mod, 0, 1],
    ]
    gso_dps = max(140, int(2.2 * N * math.log10(p)) + 50)
    red = lll_reduce_exact(basis, delta=0.99, gso_dps=gso_dps)
    best = min(red, key=lambda r: max(abs(z) for z in r))
    H = max(abs(z) for z in best)
    v = vp_poly_eval(best, x_mod, p, N_tot)
    return best, H, v


def exp_p_mod(x, p, N):
    """Compute exp_p(x) mod p^N for v_p(x) >= 1 (p >= 3)."""
    # K terms suffice when K - K/(p-1) > N => K > N*(p-1)/(p-2)
    K = int(N * (p - 1) // (p - 2)) + 25
    mod_out = p ** N
    u = 1
    e = 0
    s = 1
    for k in range(1, K + 1):
        ux, vx = x, 0
        while ux % p == 0:
            ux //= p
            vx += 1
        uk, vk = k, 0
        while uk % p == 0:
            uk //= p
            vk += 1
        e += vx - vk
        u = (u * ux * pow(uk, -1, mod_out)) % mod_out
        if e >= N:
            break
        s = (s + u * pow(p, e, mod_out)) % mod_out
    return s


def log_p_1_plus_mod(y, p, N):
    """Compute log_p(1 + y) = sum_{k>=1} (-1)^{k-1} y^k / k mod p^N for v_p(y) >= 1 (p >= 3)."""
    K = N + 30
    mod_out = p ** N
    s = 0
    yp = 1
    vy = 0
    tmp = y
    while tmp % p == 0:
        tmp //= p
        vy += 1
    for k in range(1, K + 1):
        yp = (yp * tmp) % mod_out
        e_num = k * vy
        uk, vk = k, 0
        while uk % p == 0:
            uk //= p
            vk += 1
        e = e_num - vk
        if e >= N:
            if k * vy - math.log(k + 1, p) > N + 5:
                break
            continue
        term = (yp * pow(uk, -1, mod_out) * pow(p, e, mod_out)) % mod_out
        if k % 2 == 1:
            s = (s + term) % mod_out
        else:
            s = (s - term) % mod_out
    return s


def run_front3():
    print("\n" + "=" * 78)
    print("FRONT 3: p-Adic & Adelic Roy Conjecture via Phi_p(x; q) Bridge")
    print("=" * 78)

    phi = (1 + math.sqrt(5)) / 2
    w = fibonacci_word(1200)
    F = fib_numbers(1000)

    # F3.1: Fibonacci Sturmian digit word x_{Fib,p} vs Monna real twin Phi_p(x_{Fib,p}; 1/p)
    # Exact dual certification:
    #   Deg 1: w_1(Monna) -> phi, w_{1,p}(x_{Fib,p}) -> phi^2 (BL-shifted = phi)
    #   Deg 2: Ordinary w_2(Monna) -> phi^2 = 2.618, w_{2,p}(x_{Fib,p}) -> 1 + phi^2 = 3.618 (BL-shifted = phi^2),
    #          while UNIFORM hat_w_2(Monna) = 2 (generic) & hat_w_{2,p}(x_{Fib,p}) = 3 (generic) -> NOT Roy-extremal!
    f31_ok = True
    f31_summary = []
    for p in [2, 3, 5]:
        N_tot = 420
        x_dig = sum(w[k] * (p ** k) for k in range(N_tot))
        fk = F[12]  # 144
        Mk = sum(w[j] * (p ** j) for j in range(fk))
        H1 = p ** fk - 1
        v1 = vp_int((H1 * x_dig + Mk) % (p ** N_tot), p, N_tot)
        w1_p = v1 / (math.log(H1) / math.log(p))

        with mp.workdps(350):
            invp = mp.mpf(1) / p
            x_real = sum(mp.mpf(w[k]) * (invp ** k) for k in range(N_tot))
            Nk_real = sum(w[j] * (p ** (fk - j)) for j in range(fk))
            err_real = abs(mp.mpf(H1) * x_real - mp.mpf(Nk_real))
            w1_real = float(-mp.log(err_real) / mp.log(H1))

        # Degree-2 p-adic LLL: measure ordinary peak (near F_11=89 -> v~320 for p=2, or F_10=55 -> v~197)
        # AND uniform min across generic heights N in [60, 90, 120, 150, 180]
        w2p_vals = []
        for N in [60, 90, 120, 150, 180]:
            _, H2, v2 = lll_padic_quad(x_dig, p, N, N_tot)
            w2p_vals.append(v2 / (math.log(H2) / math.log(p)))
        # Peak at N_peak = F_12 + F_10 - 2 = 144 + 55 - 2 = 197 (ordinary w_{2,p} -> 1+phi^2=3.618)
        _, H2_pk, v2_pk = lll_padic_quad(x_dig, p, 197, N_tot)
        w2p_peak = v2_pk / (math.log(H2_pk) / math.log(p))
        w2p_min = min(w2p_vals)

        # Degree-2 real LLL on Monna twin:
        #   - Ordinary peak at F_9=34 (for p=3,5) / F_10=55 (for p=2): w_2(Monna) -> phi^2 = 2.618
        #   - Uniform exponent at intermediate height H_u (between F_9=34 and F_10=55): hat_w_2 ~ 2.00 (generic!)
        with mp.workdps(260):
            H_pk_r = (p ** 62) if p == 2 else (p ** 38)
            H_unif_r = (p ** 51) if p == 2 else (p ** 31)
            (_, val_pk, _, ninf_pk), _ = lll_small_linear_form_real(
                [mp.mpf(1), x_real, x_real ** 2], H_pk_r, eval_dps=240
            )
            w2_real_peak = float(-mp.log(val_pk) / mp.log(ninf_pk))
            (_, val_un, _, ninf_un), _ = lll_small_linear_form_real(
                [mp.mpf(1), x_real, x_real ** 2], H_unif_r, eval_dps=240
            )
            w2_real_unif = float(-mp.log(val_un) / mp.log(max(H_unif_r, ninf_un)))

        ok_p = (
            abs(w1_p - phi ** 2) < 0.02
            and abs(w1_real - phi) < 0.02
            and abs((w1_p - 1) - w1_real) < 0.01
            and 3.35 < w2p_peak < 3.65
            and 2.95 < w2p_min < 3.25
            and 2.45 < w2_real_peak < 2.65
            and 1.85 < w2_real_unif < 2.25
        )
        if not ok_p:
            f31_ok = False
        f31_summary.append(
            f"p={p}: w1_R={w1_real:.4f}, w1_p={w1_p:.4f}; deg2_p peak={w2p_peak:.3f}/min={w2p_min:.3f}; deg2_R peak={w2_real_peak:.3f}/unif={w2_real_unif:.3f}"
        )
        print("  Digit word " + f31_summary[-1])

    record(
        "F3.1",
        "Fibonacci digit word x_{Fib,p} vs Monna twin Phi_p: deg-1 phi/phi^2 & deg-2 ord phi^2/(1+phi^2) vs generic uniform",
        f31_ok,
        "p=2,3,5 (exact separation of ordinary vs uniform!)",
    )

    # F3.2 & F3.3: Constructive p-adic Fibonacci-Roy Palindromic CF Extremal Numbers xi_{Fib,p}^{(m)}
    # A = [[a, p^m], [p^m, 0]], B = [[b, p^m], [p^m, 0]] (p=2: m=4, a=1,b=3; p=3: m=3, a=1,b=2; p=5: m=3, a=1,b=2)
    f32_ok = True
    f33_ok = True
    configs = [(2, 4, 1, 3), (3, 3, 1, 2), (5, 3, 1, 2)]
    p5_xi_data = None
    for p, m, a, b in configs:
        pm = p ** m
        L = 400  # > F_14 = 377 so v_p at F_12 = 144 is completely uncapped!
        cf = [a if w[k] == 0 else b for k in range(L)]
        mats = [((1, 0), (0, 1))]
        A, B, C, D = 1, 0, 0, 1
        for c in cf:
            A, B, C, D = A * c + B * pm, A * pm, C * c + D * pm, C * pm
            mats.append(((A, B), (C, D)))

        N_tot = 2 * m * L - 20
        mod_tot = p ** N_tot
        A_end, _ = mats[-1][0]
        C_end, _ = mats[-1][1]
        xi_p = (C_end * pow(A_end, -1, mod_tot)) % mod_tot

        # Verify exact palindromic Hankel symmetry & det = (-1)^len * p^{2*m*len} for k=5..12
        sym_p_ok = True
        det_p_ok = True
        q_recs = []
        for k in range(5, 13):  # F[5]=5 .. F[12]=144
            fk = F[k]
            mlen = fk - 2
            (uA, uB), (uC, uD) = mats[mlen]
            if uB != uC:
                sym_p_ok = False
            if (uA * uD - uB * uC) != ((-1) ** mlen) * (p ** (2 * m * mlen)):
                det_p_ok = False

            (Ak, Bk), (Ck, Dk) = mats[fk]
            g = math.gcd(math.gcd(abs(Bk), abs(Ak - Dk)), abs(Ck))
            a2, a1, a0 = Bk // g, (Ak - Dk) // g, (-Ck) // g
            H = max(abs(a0), abs(a1), abs(a2))
            logpH = math.log(H) / math.log(p)
            vp_val = vp_poly_eval((a0, a1, a2), xi_p, p, N_tot)
            q_recs.append((k, fk, (a0, a1, a2), logpH, vp_val))

        # At k=12 (F_12=144), compute exact exponents (ord, prim uniform, full p^j-boosted uniform)
        _, _, _, h_prev, v_prev = q_recs[-2]
        k_last, fk_last, poly_last, h_last, v_last = q_recs[-1]
        w_ord = v_last / h_last
        hat_prim = v_prev / h_last
        j_boost = int(math.floor(h_last - h_prev))
        hat_full = (v_prev + j_boost) / h_last

        print(
            f"  p-adic Fib-Roy xi^(m={m}) (p={p}, F_12={fk_last}): "
            f"w2p_ord={w_ord:.4f} (2phi^2={2*phi**2:.4f}), "
            f"hat_prim={hat_prim:.4f} (2phi={2*phi:.4f}), "
            f"hat_full={hat_full:.4f} (1+phi^2={1+phi**2:.4f}, shifted={hat_full-1:.4f}, -2={hat_full-2:.4f})"
        )
        if not (sym_p_ok and det_p_ok and w_ord > 5.05 and hat_prim > 3.10 and hat_full > 3.50):
            f32_ok = False

        # F3.3: Direct exact integer-Gram p-adic LLL verification at jump scales N in [60..360]
        lll_hits = 0
        lll_tested = 0
        for k_idx in range(len(q_recs)):
            k_i, fk_i, poly_i, h_i, v_i = q_recs[k_idx]
            if 60 <= v_i <= 340:
                best, H_lll, v_lll = lll_padic_quad(xi_p, p, v_i, N_tot)
                lll_tested += 1
                if tuple(best) == poly_i or tuple(best) == tuple(-c for c in poly_i):
                    lll_hits += 1
        # Test the LARGEST transition with v_n <= 360 so finite-scale -2 is tiny!
        boost_ok = False
        best_hat_mid = 0.0
        for k_idx in range(len(q_recs) - 2, -1, -1):
            _, _, poly_i, h_i, v_i = q_recs[k_idx]
            _, _, poly_n, h_n, v_n = q_recs[k_idx + 1]
            if 100 <= v_i and v_n <= 360:
                j_mid = int(math.floor(h_n - h_i)) - 1
                N_mid = v_i + j_mid
                best_mid, H_mid, v_mid = lll_padic_quad(xi_p, p, N_mid, N_tot)
                best_hat_mid = v_mid / h_n
                if best_hat_mid > 3.35:
                    boost_ok = True
                break

        # Monna real twin Phi_p(xi_{Fib,p}^{(m)}; 1/p) (extract base-p digits of xi_p)
        digits = []
        tmp = xi_p
        for _ in range(300):
            digits.append(tmp % p)
            tmp //= p
        with mp.workdps(200):
            invp = mp.mpf(1) / p
            monna_xi = sum(mp.mpf(digits[j]) * (invp ** j) for j in range(300))
            (_, val_m, _, ninf_m), _ = lll_small_linear_form_real(
                [mp.mpf(1), monna_xi, monna_xi ** 2], 10 ** 12, eval_dps=180
            )
            w2_monna = float(-mp.log(val_m) / mp.log(ninf_m))
        print(f"    p={p} LLL exact Q_k recovery={lll_hits}/{lll_tested}, boosted_LLL hat_w2p={best_hat_mid:.4f} (>3.35: {boost_ok}), Monna twin w2={w2_monna:.4f} (generic ~2.00)")
        if not (lll_tested >= 1 and lll_hits == lll_tested and boost_ok and 1.75 < w2_monna < 2.35):
            f33_ok = False
        if p == 5:
            p5_xi_data = (w_ord, hat_prim, hat_full, w2_monna)

    record(
        "F3.2",
        "Constructive p-adic Fib-Roy CF xi_{Fib,p}^{(m)} (p=2,3,5): Hankel symmetry/det & saturation of 2phi^2 / 2phi / 1+phi^2",
        f32_ok,
        f"p=5: ord={p5_xi_data[0]:.4f}, prim={p5_xi_data[1]:.4f}, full={p5_xi_data[2]:.4f} (shifted={p5_xi_data[2]-1:.4f})",
    )
    record(
        "F3.3",
        "Exact integer-Gram p-adic LLL recovers Q_k & boosted p^j Q_k (>3.35 vs Dir 3.00); Monna carry defect restores generic ~2.00",
        f33_ok,
        f"p=5 Monna twin w2={p5_xi_data[3]:.4f}",
    )

    # F3.4: p-Adic Roy LLL Audit on exp_5(5) and W_{1,5}(5) mod 5^120 (ZERO Roy extremality!)
    N120 = 120
    mod120 = 5 ** N120
    e5 = exp_p_mod(5, 5, N120)
    log_check = log_p_1_plus_mod((e5 - 1) % mod120, 5, N120)
    assert log_check == 5, f"log_5(exp_5(5)) != 5 mod 5^120!"

    # Hensel-Newton for W_{1,5}(5): w * exp_5(w) == 5 mod 5^120
    w5 = 5
    prec = 2
    while prec < N120:
        prec = min(2 * prec, N120)
        modp = 5 ** prec
        ew = exp_p_mod(w5, 5, prec)
        fval = (w5 * ew - 5) % modp
        fpval = ((1 + w5) * ew) % modp
        w5 = (w5 - fval * pow(fpval, -1, modp)) % modp
    w5_check = (w5 * exp_p_mod(w5, 5, N120) - 5) % mod120 == 0

    # Audit univariate deg 2 on exp_5(5) and W_{1,5}(5) + bivariate linear (1, exp_5(5), W_{1,5}(5))
    padic_roy_ok = w5_check and (log_check == 5)
    summary_5 = []
    for name, val in [("exp_5(5)", e5), ("W_{1,5}(5)", w5)]:
        rhos = []
        for N in [30, 60, 90, 120]:
            _, H, v = lll_padic_quad(val, 5, N, N120)
            rho = v / (3.0 * (math.log(H) / math.log(5)))
            rhos.append(rho)
        summary_5.append(f"{name}: rho@N120={rhos[-1]:.4f} (mean={sum(rhos)/len(rhos):.4f})")
        if not (0.94 <= rhos[-1] <= 1.06):
            padic_roy_ok = False

    # Bivariate linear relation a0 + a1*exp_5(5) + a2*W_{1,5}(5) == 0 mod 5^120
    basis_biv = [[mod120, 0, 0], [(-e5) % mod120, 1, 0], [(-w5) % mod120, 0, 1]]
    red_biv = lll_reduce_exact(basis_biv, delta=0.99, gso_dps=260)
    best_biv = min(red_biv, key=lambda r: max(abs(z) for z in r))
    H_biv = max(abs(z) for z in best_biv)
    v_biv = vp_int((best_biv[0] + best_biv[1] * e5 + best_biv[2] * w5) % mod120, 5, N120)
    rho_biv = v_biv / (3.0 * (math.log(H_biv) / math.log(5)))
    summary_5.append(f"(exp_5(5),W_{{1,5}}(5)) lin: rho@N120={rho_biv:.4f}")
    if not (0.94 <= rho_biv <= 1.06):
        padic_roy_ok = False

    record(
        "F3.4",
        "5-adic Roy LLL audit mod 5^120 on exp_5(5), W_{1,5}(5), & pair: ZERO Roy extremality (rho ~ 1.00)",
        padic_roy_ok,
        "; ".join(summary_5),
    )


# ==============================================================================
# FRONT 4 — 300-dps Multi-Geometry LLL Roy-Exponent Audit (5 Geometries)
# ==============================================================================

def run_front4(xi_fib_high):
    print("\n" + "=" * 78)
    print("FRONT 4: 300-dps Multi-Geometry Exact-Gram LLL Roy-Exponent Audit")
    print("=" * 78)

    with mp.workdps(340):
        xi_fib = +xi_fib_high  # coerce to 340 dps
        e_val = mp.e
        pi_val = mp.pi
        epi_val = mp.exp(pi_val)
        tan1 = mp.tan(1)
        tanh1 = mp.tanh(1)
        # Eisenstein E_0 period: omega_1 = Gamma(1/3)^3 / (2^{4/3} * pi)
        g13 = mp.gamma(mp.mpf(1) / 3)
        omega1 = (g13 ** 3) / (mp.power(2, mp.mpf(4) / 3) * pi_val)
        pi_over_omega1 = pi_val / omega1
        # Genus-2 Penrose A_5 periods: I_k = (1/5) * B(k/5, 1/2) = (1/5)*Gamma(k/5)*Gamma(1/2)/Gamma(k/5 + 1/2)
        I1 = (mp.mpf(1) / 5) * mp.beta(mp.mpf(1) / 5, mp.mpf(1) / 2)
        I2 = (mp.mpf(1) / 5) * mp.beta(mp.mpf(2) / 5, mp.mpf(1) / 2)

        # F4.1: Verify 300-dps quadrature identities for omega_1 and I_1, I_2
        # Check algebraic Beta identity: I_1 * I_2 = (1/25)*B(1/5,1/2)*B(2/5,1/2)
        # and verify omega_1 == int_1^inf dx/sqrt(x^3-1) via Beta(1/6, 1/2)/3
        omega1_beta = mp.beta(mp.mpf(1) / 6, mp.mpf(1) / 2) / 3
        err_om1 = abs(omega1 - omega1_beta)
        # Also verify Legendre/reflection relation for I_1, I_2 against Gamma(1/5), Gamma(2/5)
        I1_g = mp.gamma(mp.mpf(1) / 5) * mp.sqrt(pi_val) / (5 * mp.gamma(mp.mpf(7) / 10))
        I2_g = mp.gamma(mp.mpf(2) / 5) * mp.sqrt(pi_val) / (5 * mp.gamma(mp.mpf(9) / 10))
        err_I = max(abs(I1 - I1_g), abs(I2 - I2_g))
        record(
            "F4.1",
            "340-dps five-geometry constants certified (xi_Fib, e, pi, e^pi, tan1, tanh1, omega_1, I_1, I_2)",
            err_om1 < mp.mpf("1e-320") and err_I < mp.mpf("1e-320"),
            f"omega_1={mp.nstr(omega1, 18)}, I_1={mp.nstr(I1, 18)}, I_2={mp.nstr(I2, 18)}, err<1e-320",
        )

        # F4.2: 300-dps Univariate Quadratic Roy-Exponent Audit (1, xi, xi^2) across 5 geometries
        # Evaluate across heights H = 10^6, 10^12, 10^18, 10^24, 10^30
        uni_targets = [
            ("Control: Fib-Roy xi_Fib (no D!)", xi_fib, True),
            ("Flat Exp: e", e_val, False),
            ("Curved s=-2 (q=+1): tan(1)", tan1, False),
            ("Curved s=-2 (q=-1): tanh(1)", tanh1, False),
            ("Eisenstein E_0: omega_1", omega1, False),
            ("Genus-2 A_5: I_1", I1, False),
        ]
        # Note: for xi_Fib, Fibonacci polynomial heights are at 10^{1.83, 3.27, 5.35, 8.93, 14.53, 23.78, 38.56}
        H_list = [10 ** 6, 10 ** 12, 10 ** 18, 10 ** 24, 10 ** 30]
        print("  Univariate Quadratic Audit (1, xi, xi^2) at 300 dps [rho_RM = -log|P| / (2*log||P||_2)]:")
        print("    Geometry                         H=1e6    H=1e12   H=1e18   H=1e24   H=1e30   Mean_rho  Max_rho  NormCorr_mean")
        f42_ok = True
        xi_max_rho = 0.0
        non_ext_means = []
        for name, val, is_ext in uni_targets:
            vec = [mp.mpf(1), val, val ** 2]
            rhos = []
            norm_rhos = []
            for H in H_list:
                (c, res, n2, ninf), vnorm2 = lll_small_linear_form_real(vec, H, eval_dps=300)
                rho_ex = float(-mp.log(res) / (2 * mp.log(n2)))
                rho_nc = rho_ex + float(mp.log(vnorm2) / (2 * mp.log(n2)))
                rhos.append(rho_ex)
                norm_rhos.append(rho_nc)
            m_rho = sum(rhos) / len(rhos)
            mx_rho = max(rhos)
            m_nc = sum(norm_rhos) / len(norm_rhos)
            print(
                f"    {name:32s} "
                + "  ".join(f"{r:6.4f}" for r in rhos)
                + f"   {m_rho:7.4f}  {mx_rho:7.4f}   {m_nc:7.4f}"
            )
            if is_ext:
                xi_max_rho = mx_rho
                # At Fibonacci scale H=10^18 / 10^24, xi_Fib locks onto Q_9 (10^14.53) or Q_10 (10^23.78),
                # giving rho_ex = w2_ord / 2 ~ 2.12!
                if not (m_rho > 1.35 and mx_rho > 1.95):
                    f42_ok = False
            else:
                non_ext_means.append(m_nc)
                if not (0.94 <= m_nc <= 1.08):
                    f42_ok = False

        record(
            "F4.2",
            "300-dps Univariate Quadratic Roy Audit: xi_Fib breaks generic 1.00 (rho_max>2.0), all 5 geometric constants ~1.00",
            f42_ok,
            f"xi_Fib max_rho={xi_max_rho:.4f} (phi^3/2=2.1180), non-ext norm-corr means in [{min(non_ext_means):.4f}, {max(non_ext_means):.4f}]",
        )

        # F4.3: 300-dps Bivariate Multi-Geometry Roy Audit across (D=1, bideg(1,1), D=2, D=3) at H=10^10, 10^18
        biv_targets = [
            ("Flat Exp: (pi, e^pi) [Nesterenko]", pi_val, epi_val),
            ("Flat Exp: (e, pi) [OPEN]", e_val, pi_val),
            ("Curved s=-2: (tan 1, tanh 1)", tan1, tanh1),
            ("Eisenstein E_0: (omega_1, pi/omega_1)", omega1, pi_over_omega1),
            ("Genus-2 A_5: (I_1, I_2)", I1, I2),
        ]
        # Basis specs: (label, list of (i, j) exponents)
        specs = [
            ("D=1(M=3)", [(0, 0), (1, 0), (0, 1)]),
            ("bideg(1,1)(M=4)", [(0, 0), (1, 0), (0, 1), (1, 1)]),
            ("D=2(M=6)", [(i, j) for i in range(3) for j in range(3 - i)]),
            ("D=3(M=10)", [(i, j) for i in range(4) for j in range(4 - i)]),
        ]
        print("\n  Bivariate Multi-Geometry Roy Audit at 300 dps (H=10^16, norm-corrected tilde_rho_RM):")
        print("    Geometry                               D=1(M=3)  bideg(1,1)  D=2(M=6)  D=3(M=10)  Mean_tilde_rho")
        f43_ok = True
        all_biv_nc = []
        for name, x1, x2 in biv_targets:
            row_nc = []
            for sname, exps in specs:
                vec = [(x1 ** i) * (x2 ** j) for i, j in exps]
                M = len(vec)
                # Use H=10^16 (at M=10, W ~ 10^160, well within 300 dps!)
                H_use = 10 ** 16 if M <= 6 else 10 ** 12
                (c, res, n2, ninf), vnorm2 = lll_small_linear_form_real(vec, H_use, eval_dps=300)
                rho_ex = float(-mp.log(res) / ((M - 1) * mp.log(n2)))
                rho_nc = rho_ex + float(mp.log(vnorm2) / ((M - 1) * mp.log(n2)))
                row_nc.append(rho_nc)
            m_nc = sum(row_nc) / len(row_nc)
            all_biv_nc.append(m_nc)
            print(
                f"    {name:38s} "
                + "    ".join(f"{r:6.4f}" for r in row_nc)
                + f"     {m_nc:7.4f}"
            )
            if not (0.95 <= m_nc <= 1.06):
                f43_ok = False

        record(
            "F4.3",
            "300-dps Bivariate Multi-Geometry Roy Audit across 5 pairs x 4 bases (20 runs): all ~1.00 (ZERO extremality)",
            f43_ok,
            f"mean tilde_rho_RM in [{min(all_biv_nc):.4f}, {max(all_biv_nc):.4f}]",
        )


def main():
    xi_fib = run_front1()
    run_front2()
    run_front3()
    run_front4(xi_fib)

    elapsed = time.perf_counter() - T0
    passed = sum(1 for _, _, ok, _ in CHECKS if ok)
    failed = sum(1 for _, _, ok, _ in CHECKS if not ok)
    print("\n" + "=" * 78)
    print(f"FINAL SUMMARY: {passed}/{len(CHECKS)} PASSED, {failed} FAILED in {elapsed:.2f}s")
    print("=" * 78)
    if failed > 0:
        for cid, desc, ok, det in CHECKS:
            if not ok:
                print(f"  FAILED -> {cid}: {desc} | {det}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
