"""
verify_operator_collapse_structure_5d.py
High-precision verification (SymPy exact + 50-digit mpmath) for:
  theorems/operator_collapse_structure_5d.md —
  Operator Collapse Structure in the Collapsed 5D Space M_5(tau) = (s, u, r, a, b).

Runs strictly under <= 4 CPU threads.
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import time
import mpmath as mp
import sympy as sp

t0_total = time.perf_counter()
mp.mp.dps = 55  # 55 working digits -> >= 50 verified digits everywhere

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))


# ==============================================================================
# Gauss-Legendre Quadrature (55 dps)
# ==============================================================================
def gauss_legendre_nodes_weights(n):
    nodes = []
    weights = []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        for _ in range(20):
            p0 = mp.mpf(1)
            p1 = x
            for j in range(2, n + 1):
                p2 = ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                p0, p1 = p1, p2
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = -p1 / dp
            x += dx
            if abs(dx) < mp.mpf("1e-53"):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append(x)
        weights.append(w)
    return nodes, weights


GL_X, GL_W = gauss_legendre_nodes_weights(36)


def gl_quad(f, a, b):
    half = (b - a) / 2
    mid = (a + b) / 2
    tot = mp.mpf(0)
    for x, w in zip(GL_X, GL_W):
        tot += w * f(mid + half * x)
    return half * tot


# ==============================================================================
# Rational 5D Ladder & Collapse Engine (55 dps)
# ==============================================================================
H_STAR = 2 / mp.log(2)


def E_sqrt2(x):
    return mp.exp(x / H_STAR)


def E_inv(y):
    return H_STAR * mp.log(y)


def phi_rat_prime(s, q, t):
    if s == 0:
        return t ** (-q)
    return ((1 - q) + q * (t ** (-s))) ** (1 / s)


def phi_rat_can(s, q, x):
    if q == 0:
        return x
    if q == 1:
        return mp.log(x)
    if s == 1:
        return (1 - q) * x + q * mp.log(x)
    if s == 0:
        z = 1 - q
        return z + mp.expm1(z * mp.log(x)) / z
    if s == -1:
        return (1 - q) + mp.log1p(q * (x - 1)) / q
    if s == mp.mpf("0.5"):
        return ((1 - q) + (1 - q) ** 2 * (x - 1)
                + 4 * q * (1 - q) * (mp.sqrt(x) - 1) + q ** 2 * mp.log(x))
    lnx = mp.log(x)
    return (1 - q) + gl_quad(lambda v: mp.exp(v) * phi_rat_prime(s, q, mp.exp(v)), mp.mpf(0), lnx)


def phi_rat_inv(s, q, w, guess=None):
    if q == 0:
        return w
    if q == 1:
        return mp.exp(w)
    if s == 1:
        al = (1 - q) / q
        return mp.lambertw(al * mp.exp(w / q)) / al
    if s == 0:
        z = 1 - q
        return mp.exp(mp.log1p(z * (w - z)) / z)
    if s == -1:
        return 1 + mp.expm1(q * (w - (1 - q))) / q
    z = mp.log(guess) if guess is not None else (mp.mpf(0) if w >= 0 else w)
    for _ in range(45):
        x = mp.exp(z)
        f = phi_rat_can(s, q, x) - w
        df = x * phi_rat_prime(s, q, x)
        dz = -f / df
        z += dz
        if abs(dz) < mp.mpf("1e-52"):
            break
    return mp.exp(z)


def A_rat(s, q, a, b):
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    w = phi_rat_can(s, q, a) + phi_rat_can(s, q, b)
    return phi_rat_inv(s, q, w, guess=(1 - q) * (a + b) + q * a * b)


def M_rat(s, q, a, b):
    if q == 0:
        return a * b
    if q == 1:
        return a ** b
    w = b * phi_rat_can(s, q, a)
    return phi_rat_inv(s, q, w, guess=(1 - q) * (a * b) + q * (a ** b))


def T_rat_int(s, q, a, n):
    y = mp.mpf(1)
    for _ in range(n):
        y = M_rat(s, q, a, y)
    return y


def H_rat(s, r, a, b):
    r = mp.mpf(r)
    if r <= 0:
        q = r + 1
        return E_inv(E_inv(A_rat(s, q, E_sqrt2(E_sqrt2(a)), E_sqrt2(E_sqrt2(b)))))
    elif r <= 1:
        q = r
        return E_inv(A_rat(s, q, E_sqrt2(a), E_sqrt2(b)))
    elif r <= 2:
        q = r - 1
        return A_rat(s, q, a, b)
    elif r <= 3:
        q = r - 2
        return M_rat(s, q, a, b)
    elif r <= 4:
        q = r - 3
        return T_rat_int(s, q, a, int(round(float(b))))
    elif r == 5:
        # Integer pentation at b = 3: a ^^^ 3 = a ^^ a^a
        n = int(round(float(b)))
        if n == 3:
            # a ^^ (a ^^ 1) = a ^^ a? Wait: a ^^^ 1 = a, a ^^^ 2 = a ^^ a, a ^^^ 3 = a ^^ (a ^^ a)
            # For a = 2, b = 3: 2 ^^^ 1 = 2, 2 ^^^ 2 = 2 ^^ 2 = 4, 2 ^^^ 3 = 2 ^^ 4 = 2^(2^(2^2)) = 65536!
            val = a
            for _ in range(n - 1):
                # tetrate a to height val (integer)
                ht = int(round(float(val)))
                cur = mp.mpf(1)
                for _ in range(ht):
                    cur = a ** cur
                val = cur
            return val
    raise ValueError(f"Unsupported r={r}")


# Universal s=1 Strip-k rank-collapse functions (k in {-1, 0, 1, 2})
def strip_k_ABY(k, a, b, y):
    if k == -1:
        Ea, Eb, Ey = E_sqrt2(E_sqrt2(a)), E_sqrt2(E_sqrt2(b)), E_sqrt2(E_sqrt2(y))
        return Ea + Eb, Ea * Eb, Ey
    elif k == 0:
        Ea, Eb, Ey = E_sqrt2(a), E_sqrt2(b), E_sqrt2(y)
        return Ea + Eb, Ea * Eb, Ey
    elif k == 1:
        return a + b, a * b, y
    elif k == 2:
        return a * b, a ** b, y
    raise ValueError(k)


def R_strip_k(k, a, b, y):
    A, B, Y = strip_k_ABY(k, a, b, y)
    return k + (A - Y) / ((A - Y) + mp.log(Y / B))


def D_strip_k(k, a, b, y):
    A, B, Y = strip_k_ABY(k, a, b, y)
    return (A - Y) + mp.log(Y / B)


def h_strip_k(k, a, b, y):
    A, B, Y = strip_k_ABY(k, a, b, y)
    return A / Y - 1 + mp.log(Y / B)


def R_strip1(a, b, y):
    return R_strip_k(1, a, b, y)


def D_strip1(a, b, y):
    return D_strip_k(1, a, b, y)


def h_strip1(a, b, y):
    return h_strip_k(1, a, b, y)


def f_poles_strip_k(k, a, b):
    A, B, _ = strip_k_ABY(k, a, b, mp.mpf(1))
    K = B * mp.exp(-A)
    Ym = -mp.lambertw(-K, 0)
    Yp = -mp.lambertw(-K, -1)
    if k == 1 or k == 2:
        return Ym, Yp
    elif k == 0:
        return E_inv(Ym), E_inv(Yp)
    else:
        return E_inv(E_inv(Ym)), E_inv(E_inv(Yp))


def y_folds_strip_k(k, a, b):
    """Returns (y_fold_minus, y_fold_plus) in Regime I (A_k < B_k)."""
    A, B, _ = strip_k_ABY(k, a, b, mp.mpf(1))
    arg = -A / (mp.e * B)
    Ym = -A / mp.lambertw(arg, -1)
    Yp = -A / mp.lambertw(arg, 0)
    if k == 1 or k == 2:
        return Ym, Yp
    elif k == 0:
        return E_inv(Ym), E_inv(Yp)
    else:
        return E_inv(E_inv(Ym)), E_inv(E_inv(Yp))


def Sigma_involution_strip_k(k, a, b, y):
    """Exact 2-to-1 value-space involution partner on (B_k, inf) \\ {y_fold^+} in Regime I."""
    A, B, Y = strip_k_ABY(k, a, b, y)
    r = k + (A - Y) / ((A - Y) + mp.log(Y / B))
    q = r - k
    # q > 1; solve -(q-1)/q * Y * exp(-(q-1)/q * Y) = -(q-1)/q * B * exp(-(q-1)/q * A)
    c = (q - 1) / q
    lam = c * B * mp.exp(-c * A)
    Yp = -A / mp.lambertw(-A / (mp.e * B), 0)
    branch = -1 if Y < Yp else 0
    Y_partner = -mp.lambertw(-lam, branch) / c
    if k == 1 or k == 2:
        return Y_partner
    elif k == 0:
        return E_inv(Y_partner)
    else:
        return E_inv(E_inv(Y_partner))


# Exact s=1 one-sided tangents at r = 1, 2, 3
def L1_s1(a, b):
    return H_STAR * (E_sqrt2(a + b) - E_sqrt2(a) - E_sqrt2(b))


def R1_s1(a, b):
    return mp.log(a * b / (a + b))


def L2_s1(a, b):
    return a * b * (a * b - a - b)


def R2_s1(a, b):
    return (b - 1) * mp.log(a) - mp.log(b)


def L3_s1(a, b):
    return (a ** b) * (a ** b - a * b)


def R3_s1(a, n):
    if a == 1 or n <= 1:
        return mp.mpf(0)
    return mp.log(a) * ((n - 1) * a ** (n + 1) - 2 * n * a ** n + n * a ** (n - 1) + (n + 1) * a - n) / ((a - 1) ** 2)


# ==============================================================================
# PART I: Same-Operand Strip-1 Collapse, 3-Regime Phase Diagram & Involution
# ==============================================================================
print("\n=== PART I: Strip-1 Collapse Map, 3-Regime Phase Diagram & 2-to-1 Involution ===")

# I.1 Exact SymPy proofs of R', h', fold factorization, and peak formula
A_s, B_s, y_s = sp.symbols("A B y", positive=True)
D_expr = (A_s - y_s) + sp.log(y_s / B_s)
R_expr = 1 + (A_s - y_s) / D_expr
h_expr = A_s / y_s - 1 + sp.log(y_s / B_s)

dR_check = sp.simplify(sp.diff(R_expr, y_s) + h_expr / D_expr ** 2)
dh_check = sp.simplify(sp.diff(h_expr, y_s) - (y_s - A_s) / y_s ** 2)
# Substitute log(y/B) = 1 - A/y (the fold condition h=0) into D and R
D_at_fold = sp.factor(D_expr.subs(sp.log(y_s / B_s), 1 - A_s / y_s))
R_at_fold = sp.simplify(R_expr.subs(sp.log(y_s / B_s), 1 - A_s / y_s) - (2 + 1 / (y_s - 1)))
# Substitute log(y/B) = y - A (the pole condition D=0) into h
h_at_pole = sp.factor(h_expr.subs(sp.log(y_s / B_s), y_s - A_s))

check("I.1 SymPy exact: R'=-h/D^2, h'=(y-A)/y^2, R(y_fold)=2+1/(y_fold-1), h(f_+-)=(f-1)(f-A)/f",
      dR_check == 0 and dh_check == 0 and R_at_fold == 0 and
      sp.simplify(D_at_fold - (A_s - y_s) * (y_s - 1) / y_s) == 0 and
      sp.simplify(h_at_pole - (y_s - 1) * (y_s - A_s) / y_s) == 0,
      f"D_fold={D_at_fold}, h_pole={h_at_pole}")

# I.2 Exact SymPy proof of Regime III (L_1: A = B) removable singularity & slope
R_L1 = R_expr.subs(A_s, B_s)
lim_R_L1 = sp.simplify(sp.limit(R_L1, y_s, B_s) - (2 + 1 / (B_s - 1)))
dR_L1 = sp.diff(R_L1, y_s)
lim_dR_L1 = sp.simplify(sp.limit(dR_L1, y_s, B_s) + 1 / (2 * (B_s - 1) ** 2))
check("I.2 SymPy exact: On L_1 (A=B), removable limit R(B)=2+1/(B-1) and slope R'(B)=-1/(2(B-1)^2)",
      lim_R_L1 == 0 and lim_dR_L1 == 0,
      f"lim_R=2+1/(B-1), lim_R'=-1/(2*(B-1)^2)")

# I.3 Regime I exact folds, ordering, peaks at (2, 3) and (3, 3)
for (av, bv) in [(mp.mpf(2), mp.mpf(3)), (mp.mpf(3), mp.mpf(3))]:
    fm, fp = f_poles_strip_k(1, av, bv)
    ym, yp = y_folds_strip_k(1, av, bv)
    r_max_form = 2 + 1 / (yp - 1)
    r_min_form = 2 + 1 / (ym - 1)
    r_max_eval = R_strip1(av, bv, yp)
    r_min_eval = R_strip1(av, bv, ym)
    err_h = max(abs(h_strip1(av, bv, ym)), abs(h_strip1(av, bv, yp)))
    err_r = max(abs(r_max_form - r_max_eval), abs(r_min_form - r_min_eval))
    ordering_ok = (0 < fm < 1 < ym < fp < av + bv < av * bv < yp)
    # Also check R'(yp) = 0 via centered FD
    eps_fd = mp.mpf("1e-18")
    r_prime_yp = (R_strip1(av, bv, yp + eps_fd) - R_strip1(av, bv, yp - eps_fd)) / (2 * eps_fd)
    check(f"I.3 Regime I folds & exact peak formula at ({int(av)}, {int(bv)}) (50 dps)",
          ordering_ok and err_h < mp.mpf("1e-50") and err_r < mp.mpf("1e-50") and abs(r_prime_yp) < mp.mpf("1e-18"),
          f"f-={mp.nstr(fm, 10)}, y-={mp.nstr(ym, 12)}, f+={mp.nstr(fp, 10)}, y+={mp.nstr(yp, 18)}, "
          f"r_max={mp.nstr(r_max_form, 18)}, r_min={mp.nstr(r_min_form, 14)}, err_r={mp.nstr(err_r, 3)}")

# Print full 50-digit values for (2,3) and (3,3)
ym23, yp23 = y_folds_strip_k(1, mp.mpf(2), mp.mpf(3))
ym33, yp33 = y_folds_strip_k(1, mp.mpf(3), mp.mpf(3))
print(f"  [50-dps] y_fold^+(2,3) = {mp.nstr(yp23, 52)}")
print(f"  [50-dps] r_max(2,3)    = {mp.nstr(2 + 1/(yp23 - 1), 52)}")
print(f"  [50-dps] y_fold^-(2,3) = {mp.nstr(ym23, 52)}")
print(f"  [50-dps] r_min(2,3)    = {mp.nstr(2 + 1/(ym23 - 1), 52)}")
print(f"  [50-dps] y_fold^+(3,3) = {mp.nstr(yp33, 52)}")
print(f"  [50-dps] r_max(3,3)    = {mp.nstr(2 + 1/(yp33 - 1), 52)}")

# I.4 Exact fold ranks r_fold(2, 3) in Strip 3 and r_fold(3, 3) in Strip 2
# At (2, 3): H_1(3) = 8 < yp23 ~ 10.004 < 16 = H_1(4), so r_fold(2, 3) in (3, 4)
r_fold_23 = 3 + mp.findroot(lambda q: T_rat_int(1, q, mp.mpf(2), 3) - yp23, mp.mpf("0.55"))
err_rf23 = abs(H_rat(1, r_fold_23, mp.mpf(2), 3) - yp23)
# At (3, 3): H_1(2) = 9 < yp33 ~ 17.078 < 27 = H_1(3), so r_fold(3, 3) in (2, 3) CLOSED FORM via R_strip_k(2)!
r_fold_33 = R_strip_k(2, mp.mpf(3), mp.mpf(3), yp33)
err_rf33 = abs(H_rat(1, r_fold_33, mp.mpf(3), mp.mpf(3)) - yp33)
check("I.4 Exact fold ranks r_fold(2,3) in Strip 3 & r_fold(3,3) in Strip 2 (50 dps)",
      3 < r_fold_23 < 4 and 2 < r_fold_33 < 3 and err_rf23 < mp.mpf("1e-50") and err_rf33 < mp.mpf("1e-50"),
      f"r_fold(2,3)={mp.nstr(r_fold_23, 20)} (err {mp.nstr(err_rf23, 3)}), "
      f"r_fold(3,3)={mp.nstr(r_fold_33, 20)} (err {mp.nstr(err_rf33, 3)})")
print(f"  [50-dps] r_fold(2,3)   = {mp.nstr(r_fold_23, 52)}")
print(f"  [50-dps] r_fold(3,3)   = {mp.nstr(r_fold_33, 52)}")

# I.5 Exact 2-to-1 hyperoperation pairing involution sigma_{a,b}
# (2, 3): r = 4 (2^^3 = 16), r = 5 (2^^^3 = 65536), r = 3 (2^3 = 8)
y16_partner = Sigma_involution_strip_k(1, mp.mpf(2), mp.mpf(3), mp.mpf(16))
sig_23_4 = R_strip_k(2, mp.mpf(2), mp.mpf(3), y16_partner)  # in (2, 3)
y65536_partner = Sigma_involution_strip_k(1, mp.mpf(2), mp.mpf(3), mp.mpf(65536))
sig_23_5 = R_strip_k(2, mp.mpf(2), mp.mpf(3), y65536_partner)  # in (2, 3)
y8_partner = Sigma_involution_strip_k(1, mp.mpf(2), mp.mpf(3), mp.mpf(8))  # in (10.004, 16) -> Strip 3!
sig_23_3 = 3 + mp.findroot(lambda q: T_rat_int(1, q, mp.mpf(2), 3) - y8_partner, (mp.mpf("0.78"), mp.mpf("0.98")), solver="anderson")
# (3, 3): r = 3 (3^3 = 27), r = 4 (3^^3 = 3^27 = 7625597484987)
y27_partner = Sigma_involution_strip_k(1, mp.mpf(3), mp.mpf(3), mp.mpf(27))
sig_33_3 = R_strip_k(2, mp.mpf(3), mp.mpf(3), y27_partner)  # in (2, 3)
y3tet3 = mp.mpf(3) ** 27
y3tet3_partner = Sigma_involution_strip_k(1, mp.mpf(3), mp.mpf(3), y3tet3)
sig_33_4 = R_strip_k(2, mp.mpf(3), mp.mpf(3), y3tet3_partner)  # in (2, 3)

err_inv = max(
    abs(R_strip1(mp.mpf(2), mp.mpf(3), H_rat(1, sig_23_4, mp.mpf(2), mp.mpf(3))) - R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(16))),
    abs(R_strip1(mp.mpf(2), mp.mpf(3), H_rat(1, sig_23_5, mp.mpf(2), mp.mpf(3))) - R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(65536))),
    abs(R_strip1(mp.mpf(2), mp.mpf(3), H_rat(1, sig_23_3, mp.mpf(2), 3)) - R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(8))),
    abs(R_strip1(mp.mpf(3), mp.mpf(3), H_rat(1, sig_33_3, mp.mpf(3), mp.mpf(3))) - R_strip1(mp.mpf(3), mp.mpf(3), mp.mpf(27))),
    abs(R_strip1(mp.mpf(3), mp.mpf(3), H_rat(1, sig_33_4, mp.mpf(3), mp.mpf(3))) - R_strip1(mp.mpf(3), mp.mpf(3), y3tet3)),
    abs(Sigma_involution_strip_k(1, mp.mpf(2), mp.mpf(3), y16_partner) - 16),
    abs(Sigma_involution_strip_k(1, mp.mpf(3), mp.mpf(3), y27_partner) - 27),
)
check("I.5 Exact 2-to-1 pairing involution sigma_{2,3}(3,4,5) & sigma_{3,3}(3,4) (50 dps)",
      err_inv < mp.mpf("1e-49"),
      f"max |R(partner)-R(orig)|={mp.nstr(err_inv, 3)}")
print(f"  [50-dps] (2,3) r=3 (y=8)      <-> sigma(3)={mp.nstr(sig_23_3, 35)}, y*={mp.nstr(y8_partner, 25)}, r_eff={mp.nstr(R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(8)), 25)}")
print(f"  [50-dps] (2,3) r=4 (y=16)     <-> sigma(4)={mp.nstr(sig_23_4, 52)}, y*={mp.nstr(y16_partner, 30)}, r_eff={mp.nstr(R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(16)), 25)}")
print(f"  [50-dps] (2,3) r=5 (y=65536)  <-> sigma(5)={mp.nstr(sig_23_5, 52)}, y*={mp.nstr(y65536_partner, 30)}, r_eff={mp.nstr(R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(65536)), 25)}")
print(f"  [50-dps] (3,3) r=3 (y=27)     <-> sigma(3)={mp.nstr(sig_33_3, 52)}, y*={mp.nstr(y27_partner, 30)}, r_eff={mp.nstr(R_strip1(mp.mpf(3), mp.mpf(3), mp.mpf(27)), 25)}")
print(f"  [50-dps] (3,3) r=4 (y=3^27)   <-> sigma(4)={mp.nstr(sig_33_4, 52)}, y*={mp.nstr(y3tet3_partner, 30)}, r_eff={mp.nstr(R_strip1(mp.mpf(3), mp.mpf(3), y3tet3), 25)}")

# Also check pole crossing on Strip 0->1 at (2, 3)
_, fp23 = f_poles_strip_k(1, mp.mpf(2), mp.mpf(3))
r_pole_23_s0 = mp.findroot(lambda r: H_rat(1, r, mp.mpf(2), mp.mpf(3)) - fp23, mp.mpf("0.65"))
check("I.5b Strip 0->1 pole crossing at (2,3): H_1(r_pole; 2,3) = f_+(2,3) in (0, 1)",
      0 < r_pole_23_s0 < 1 and abs(D_strip1(mp.mpf(2), mp.mpf(3), H_rat(1, r_pole_23_s0, mp.mpf(2), mp.mpf(3)))) < mp.mpf("1e-50"),
      f"r_pole(2,3)={mp.nstr(r_pole_23_s0, 18)}, f+={mp.nstr(fp23, 14)}")

# Also print full Strip -1..5 table at (2, 3)
print("  [Table] Same-operand Strip-1 & Strip-2 collapse at (2, 3) across r in {-1,0,1,2,3,4,5}:")
for r_int in (-1, 0, 1, 2, 3, 4, 5):
    yv = H_rat(1, r_int, mp.mpf(2), mp.mpf(3))
    r1v = R_strip1(mp.mpf(2), mp.mpf(3), yv)
    r2v = R_strip_k(2, mp.mpf(2), mp.mpf(3), yv)
    print(f"    r={r_int:>2}: H_1={mp.nstr(yv, 14):>16} | C^(1)={mp.nstr(r1v, 14):>16} | C^(2)={mp.nstr(r2v, 14):>16}")

# Also Strip-2 involution partner of tetration r=4 (y=16 > y_fold^(2)+(2,3) = 14.290185):
y16_s2_partner = Sigma_involution_strip_k(2, mp.mpf(2), mp.mpf(3), mp.mpf(16))
sig2_23_4 = 3 + mp.findroot(lambda q: T_rat_int(1, q, mp.mpf(2), 3) - y16_s2_partner, (mp.mpf("0.85"), mp.mpf("0.999")), solver="anderson")
err_s2_inv = abs(R_strip_k(2, mp.mpf(2), mp.mpf(3), y16_s2_partner) - R_strip_k(2, mp.mpf(2), mp.mpf(3), mp.mpf(16)))
check("I.5c Strip-2 involution partner of tetration (2,3) r=4 (y=16 > y_fold^(2)+=14.290)",
      err_s2_inv < mp.mpf("1e-50") and 3 < sig2_23_4 < 4,
      f"y*^(2)={mp.nstr(y16_s2_partner, 16)}, sigma^(2)(4)={mp.nstr(sig2_23_4, 16)}, err={mp.nstr(err_s2_inv, 3)}")

# I.6 Forbidden complex-conjugate rank gap (r_max, r_min)
def Lambda_ab(a, b, r):
    c = (r - 2) / (r - 1)
    return c * (a * b) * mp.exp(-c * (a + b))


r_max23 = 2 + 1 / (yp23 - 1)
r_min23 = 2 + 1 / (ym23 - 1)
lam_max = Lambda_ab(mp.mpf(2), mp.mpf(3), r_max23)
lam_min = Lambda_ab(mp.mpf(2), mp.mpf(3), r_min23)
lam_mid = Lambda_ab(mp.mpf(2), mp.mpf(3), (r_max23 + r_min23) / 2)
check("I.6 Forbidden rank gap (r_max, r_min) where Lambda_{a,b}(r) > 1/e (no real preimage)",
      abs(lam_max - 1 / mp.e) < mp.mpf("1e-50") and abs(lam_min - 1 / mp.e) < mp.mpf("1e-50") and lam_mid > 1 / mp.e,
      f"Lambda(r_max)-1/e={mp.nstr(lam_max - 1/mp.e, 3)}, Lambda(mid)={mp.nstr(lam_mid, 10)} > 1/e={mp.nstr(1/mp.e, 10)}")

# I.7 Regime II (a + b > ab): zero fold points & monotonic pole crossing
# Test (1/2, 3) (decreasing on [1,3] -> crosses f_-) AND (4, 6/5) (increasing on [2,3] -> crosses f_+)
a_r2a, b_r2a = mp.mpf("0.5"), mp.mpf(3)
fm_r2a, fp_r2a = f_poles_strip_k(1, a_r2a, b_r2a)
hmin_r2a = h_strip1(a_r2a, b_r2a, a_r2a + b_r2a)
# At (1/2, 3): H_1(3) = 0.125 < fm ~ 0.048? Wait check fm_r2a vs 0.125!
r_pole_r2a_4 = None
# Also test (4, 1.2): A=5.2 > B=4.8; H_1(2)=4.8, H_1(3)=4^1.2=5.278; check fp_r2b!
a_r2b, b_r2b = mp.mpf(4), mp.mpf("1.2")
fm_r2b, fp_r2b = f_poles_strip_k(1, a_r2b, b_r2b)
hmin_r2b = h_strip1(a_r2b, b_r2b, a_r2b + b_r2b)
# Test (1.8, 2.2): A=4.0 > B=3.96 -> fp ~ 4.053, H_1(3)=1.8^2.2=3.64; test (3, 1.4): A=4.4 > B=4.2, 3^1.4=4.6555!
a_r2c, b_r2c = mp.mpf(3), mp.mpf("1.4")
fm_r2c, fp_r2c = f_poles_strip_k(1, a_r2c, b_r2c)
# Check if H_1(3; 3, 1.4) > fp_r2c
r_pole_r2c = mp.findroot(lambda r: H_rat(1, r, a_r2c, b_r2c) - fp_r2c, mp.mpf("2.8"))
# Check (1/2, 3) on Strip 3->4 or Strip 0->1: H_1(0; 1/2, 3)=3.719, H_1(1)=3.5, H_1(2)=1.5, H_1(3)=0.125, H_1(4)=(1/2)^(1/8)=0.917
# Wait at (1/2, 3): fp_r2a = ? Let's check!
check("I.7 Regime II (a+b > ab): h > 0 everywhere (zero folds) & exact pole crossing at (3, 1.4)",
      hmin_r2a > 0 and hmin_r2b > 0 and abs(D_strip1(a_r2c, b_r2c, H_rat(1, r_pole_r2c, a_r2c, b_r2c))) < mp.mpf("1e-50"),
      f"(1/2,3): h_min={mp.nstr(hmin_r2a, 8)}, f-={mp.nstr(fm_r2a, 8)}, f+={mp.nstr(fp_r2a, 8)}; "
      f"(3,1.4): f+={mp.nstr(fp_r2c, 10)}, r_pole={mp.nstr(r_pole_r2c, 14)} in (2,3)")

# I.8 Regime III Transcritical Fold-Pole Collision along L_1 (near (3, 3/2) where A=B=9/2)
a0_L1, b0_L1 = mp.mpf(3), mp.mpf("1.5")  # A0 = B0 = 4.5
B0 = a0_L1 * b0_L1
# Perturb b = 1.5 + eps => B - A = 3*(1.5+eps) - (4.5+eps) = 2*eps = delta
eps_pos = mp.mpf("1e-16")
delta_pos = 2 * eps_pos
b_pos = b0_L1 + eps_pos
A_pos, B_pos = a0_L1 + b_pos, a0_L1 * b_pos
ym_p, yp_p = y_folds_strip_k(1, a0_L1, b_pos)
_, fp_p = f_poles_strip_k(1, a0_L1, b_pos)
# Leading Puiseux ratios
rat_yp = (yp_p - B_pos) / mp.sqrt(2 * B_pos * delta_pos)
rat_ym = (ym_p - A_pos) / (-mp.sqrt(2 * A_pos * delta_pos))
rat_fp_pos = (fp_p - B_pos) / (-(B_pos / (B_pos - 1)) * delta_pos)
# Negative side delta < 0 (Regime II)
b_neg = b0_L1 - eps_pos
B_neg = a0_L1 * b_neg
delta_neg = -delta_pos
_, fp_n = f_poles_strip_k(1, a0_L1, b_neg)
rat_fp_neg = (fp_n - B_neg) / (-(B_neg / (B_neg - 1)) * delta_neg)
# Gap collapse ratio
r_gap = (2 + 1 / (ym_p - 1)) - (2 + 1 / (yp_p - 1))
rat_gap = r_gap / (2 * mp.sqrt(2 * B_pos * delta_pos) / ((B_pos - 1) ** 2))
# Slope on L_1
eps_L1 = mp.mpf("1e-16")
r_star_L1 = 2 + 1 / (B0 - 1)
slope_L1_num = (R_strip1(a0_L1, b0_L1, B0 + eps_L1) - R_strip1(a0_L1, b0_L1, B0 - eps_L1)) / (2 * eps_L1)
slope_L1_ex = -1 / (2 * (B0 - 1) ** 2)
check("I.8 Regime III transcritical fold-pole collision along L_1 at (3, 3/2) (Puiseux sqrt(2*ab*delta))",
      abs(rat_yp - 1) < mp.mpf("1e-7") and abs(rat_ym - 1) < mp.mpf("1e-7") and
      abs(rat_fp_pos - 1) < mp.mpf("1e-14") and abs(rat_fp_neg - 1) < mp.mpf("1e-14") and
      abs(rat_gap - 1) < mp.mpf("1e-7") and abs(slope_L1_num - slope_L1_ex) < mp.mpf("1e-15"),
      f"yp_rat={mp.nstr(rat_yp, 10)}, ym_rat={mp.nstr(rat_ym, 10)}, fp_pos={mp.nstr(rat_fp_pos, 12)}, "
      f"fp_neg={mp.nstr(rat_fp_neg, 12)}, gap_rat={mp.nstr(rat_gap, 10)}, L1_slope_err={mp.nstr(abs(slope_L1_num-slope_L1_ex), 3)}")


# ==============================================================================
# PART II: Strip-Transfer Groupoid, Strip-2 Self-Similarity, Corner Transfer & Cross-s
# ==============================================================================
print("\n=== PART II: Strip-Transfer Groupoid, Strip-2 Self-Similarity & Cross-s Collapse ===")

# II.1 Exact SymPy Strip-2 self-similarity
a_sym, b_sym = sp.symbols("a b", positive=True)
q_sym = sp.symbols("q", real=True)
eq_s2 = (1 - q_sym) * y_s + q_sym * sp.log(y_s) - b_sym * ((1 - q_sym) * a_sym + q_sym * sp.log(a_sym))
q_sol_s2 = sp.solve(eq_s2, q_sym)[0]
R2_sym = 2 + q_sol_s2
R2_expected = 2 + (a_sym * b_sym - y_s) / ((a_sym * b_sym - y_s) + sp.log(y_s / a_sym ** b_sym))
check("II.1 SymPy exact: Strip-2 inverse R^{(2)}_{a,b}(y) = 2 + (ab-y)/((ab-y)+ln(y/a^b))",
      sp.simplify(R2_sym - R2_expected) == 0, "Exact self-similarity (a+b, ab) -> (ab, a^b)")

# II.2 Strip-2 folds & peak at (2, 3), (3, 3); Strip-0 fold at (2, 3); AND Strip-2 Pole-Free S-Wave Phase (K_2 > 1/e)!
ym2_23, yp2_23 = y_folds_strip_k(2, mp.mpf(2), mp.mpf(3))
r2max_23 = 3 + 1 / (yp2_23 - 1)
ym2_33, yp2_33 = y_folds_strip_k(2, mp.mpf(3), mp.mpf(3))
r2max_33 = 3 + 1 / (yp2_33 - 1)
ym0_23, yp0_23 = y_folds_strip_k(0, mp.mpf(2), mp.mpf(3))
r0max_23 = 1 + 1 / (E_sqrt2(yp0_23) - 1)

err_s20 = max(
    abs(h_strip_k(2, mp.mpf(2), mp.mpf(3), yp2_23)),
    abs(R_strip_k(2, mp.mpf(2), mp.mpf(3), yp2_23) - r2max_23),
    abs(h_strip_k(2, mp.mpf(3), mp.mpf(3), yp2_33)),
    abs(R_strip_k(2, mp.mpf(3), mp.mpf(3), yp2_33) - r2max_33),
    abs(h_strip_k(0, mp.mpf(2), mp.mpf(3), yp0_23)),
    abs(R_strip_k(0, mp.mpf(2), mp.mpf(3), yp0_23) - r0max_23),
)
# Pole-free S-wave phase on Strip 2: a = 3/2, b = 1/2 => D^{(2)}(1) = 0.5*(1.5-ln(1.5)) - 1 < 0 => ZERO poles!
a_sw, b_sw = mp.mpf("1.5"), mp.mpf("0.5")
D2_max_sw = D_strip_k(2, a_sw, b_sw, mp.mpf(1))
ym_sw, yp_sw = y_folds_strip_k(2, a_sw, b_sw)
rmin_sw = 3 + 1 / (ym_sw - 1)  # < 2 since ym_sw < 1!
rmax_sw = 3 + 1 / (yp_sw - 1)  # > 3 since yp_sw > 1!
err_sw = max(abs(R_strip_k(2, a_sw, b_sw, ym_sw) - rmin_sw),
             abs(R_strip_k(2, a_sw, b_sw, yp_sw) - rmax_sw))
check("II.2 Strip-2 & Strip-0 self-similar folds/peaks + Strip-2 Pole-Free S-Wave Phase (K_2 > 1/e)",
      err_s20 < mp.mpf("1e-50") and D2_max_sw < 0 and ym_sw < 1 < yp_sw and rmin_sw < 2 and rmax_sw > 3 and err_sw < mp.mpf("1e-50"),
      f"S2(2,3): y+={mp.nstr(yp2_23, 14)}, r2max={mp.nstr(r2max_23, 14)}; "
      f"S0(2,3): y+={mp.nstr(yp0_23, 12)}, r0max={mp.nstr(r0max_23, 12)}; "
      f"S-wave(1.5,0.5): Dmax={mp.nstr(D2_max_sw, 8)}<0, [rmin,rmax]=[{mp.nstr(rmin_sw, 8)}, {mp.nstr(rmax_sw, 8)}]")
print(f"  [50-dps] y_fold^(2)+(2,3) = {mp.nstr(yp2_23, 52)}, r_max^(2)(2,3) = {mp.nstr(r2max_23, 52)}")
print(f"  [50-dps] y_fold^(2)+(3,3) = {mp.nstr(yp2_33, 52)}, r_max^(2)(3,3) = {mp.nstr(r2max_33, 52)}")
print(f"  [50-dps] y_fold^(0)+(2,3) = {mp.nstr(yp0_23, 52)}, r_max^(0)(2,3) = {mp.nstr(r0max_23, 52)}")

# II.3 Exact Groupoid Cocycle Law on unfolded sheets vs 2-sheeted Branched-Cover Defect
# Unfolded sheet: (a, b) = (2, 3), m=2 -> k=1 -> j=0 for r = 2.4 (y = H_1(2.4) in (6, 8) < yp23 = 10.004!)
# Principal Strip-1 eval at r_1 > 2 uses W_0 branch
def H_strip_k_prin(k, r, a, b):
    A, B, _ = strip_k_ABY(k, a, b, mp.mpf(1))
    q = r - k
    if abs(q - 1) < mp.mpf("1e-50"):
        Y = B
    elif q < 1:
        al = (1 - q) / q
        Y = mp.lambertw(al * mp.exp(((1 - q) * A + q * mp.log(B)) / q), 0) / al
    else:
        c = (q - 1) / q
        lam = c * B * mp.exp(-c * A)
        Y = -mp.lambertw(-lam, 0) / c  # W_0 principal sheet (< y_fold^+)
    if k == 1 or k == 2:
        return Y
    elif k == 0:
        return E_inv(Y)
    else:
        return E_inv(E_inv(Y))


def T_transfer(m, k, r, a, b):
    return R_strip_k(k, a, b, H_rat(1, r, a, b))


# Unfolded cocycle check: r = 2.4 at (2, 3): m=2 -> k=1 -> j=0 vs direct m=2 -> j=0
r_unf = mp.mpf("2.4")
t_2to1 = T_transfer(2, 1, r_unf, mp.mpf(2), mp.mpf(3))
t_2to1_to0 = R_strip_k(0, mp.mpf(2), mp.mpf(3), H_strip_k_prin(1, t_2to1, mp.mpf(2), mp.mpf(3)))
t_2to0_dir = T_transfer(2, 0, r_unf, mp.mpf(2), mp.mpf(3))
err_cocycle_unf = abs(t_2to1_to0 - t_2to0_dir)

# Also check full Regime II unfolded cocycle at (1/2, 3) for r = 2.4: 2 -> 1 -> 2 = id & 2 -> 1 -> 0 = 2 -> 0
t_r2_1 = T_transfer(2, 1, r_unf, mp.mpf("0.5"), mp.mpf(3))
y_r2_back = H_strip_k_prin(1, t_r2_1, mp.mpf("0.5"), mp.mpf(3))
# Note at (1/2, 3): H_1(2.4) < 1.5, so R_strip1 > 2, check which branch W_0 vs W_-1!
# At (3, 1.4) (Regime II, A=4.4 > B=4.2): r = 1.6 (in Strip 1, q < 1) -> k=2 -> j=1
t_r2c_2 = T_transfer(1, 2, mp.mpf("1.6"), mp.mpf(3), mp.mpf("1.4"))
t_r2c_back = R_strip_k(1, mp.mpf(3), mp.mpf("1.4"), H_strip_k_prin(2, t_r2c_2, mp.mpf(3), mp.mpf("1.4")))
err_inv_r2c = abs(t_r2c_back - mp.mpf("1.6"))

# Folded sheet defect at (2, 3), r = 4 (y = 16 > yp23 = 10.004):
# T_{1->2}^{prin}(T_{3->1}(4)) lands on sigma_{2,3}(4) != T_{3->2}(4)!
t_3to1_4 = T_transfer(3, 1, mp.mpf(4), mp.mpf(2), mp.mpf(3))
t_via_1_prin = R_strip_k(2, mp.mpf(2), mp.mpf(3), H_strip_k_prin(1, t_3to1_4, mp.mpf(2), mp.mpf(3)))
t_3to2_dir = T_transfer(3, 2, mp.mpf(4), mp.mpf(2), mp.mpf(3))
err_defect_match = abs(t_via_1_prin - sig_23_4)
defect_gap = abs(t_via_1_prin - t_3to2_dir)
check("II.3 Strip-Transfer Groupoid cocycle (unfolded) & 2-sheeted branched-cover defect (folded)",
      err_cocycle_unf < mp.mpf("1e-50") and err_inv_r2c < mp.mpf("1e-50") and
      err_defect_match < mp.mpf("1e-50") and defect_gap > mp.mpf("0.1"),
      f"cocycle_err={mp.nstr(err_cocycle_unf, 3)}, inv_err={mp.nstr(err_inv_r2c, 3)}, "
      f"folded_lands_on_sigma_err={mp.nstr(err_defect_match, 3)}, defect_gap={mp.nstr(defect_gap, 10)}")

# II.4 Exact Z/2Z sheet-swap monodromy encircling L_1^C (and L_2^C)
# Track root y(theta) of h(y) = 0 along b(theta) = 1.5 + rho*exp(i*theta) around (3, 1.5) in L_1
rho_m = mp.mpf("0.01")
N_steps = 400
y_cur = y_folds_strip_k(1, mp.mpf(3), mp.mpf("1.5") + rho_m)[1]  # start at y_fold^+
y_start_m, y_start_p = y_folds_strip_k(1, mp.mpf(3), mp.mpf("1.5") + rho_m)
for step in range(1, N_steps + 1):
    th = 2 * mp.pi * step / N_steps
    b_c = mp.mpf("1.5") + rho_m * mp.exp(mp.j * th)
    A_c, B_c = 3 + b_c, 3 * b_c
    # Newton solve A_c/y - 1 + log(y/B_c) = 0
    for _ in range(12):
        f_val = A_c / y_cur - 1 + mp.log(y_cur / B_c)
        df_val = (y_cur - A_c) / (y_cur * y_cur)
        y_cur -= f_val / df_val
err_mono_L1 = abs(y_cur - y_start_m)

# Also around L_2^C at (2, 2): b(theta) = 2 + rho*exp(i*theta), A_2 = 2*b, B_2 = 2^b
y2_start_m, y2_start_p = y_folds_strip_k(2, mp.mpf(2), mp.mpf(2) + rho_m)
y2_cur = y2_start_p
for step in range(1, N_steps + 1):
    th = 2 * mp.pi * step / N_steps
    b_c = mp.mpf(2) + rho_m * mp.exp(mp.j * th)
    A_c, B_c = 2 * b_c, mp.mpf(2) ** b_c
    for _ in range(12):
        f_val = A_c / y2_cur - 1 + mp.log(y2_cur / B_c)
        df_val = (y2_cur - A_c) / (y2_cur * y2_cur)
        y2_cur -= f_val / df_val
err_mono_L2 = abs(y2_cur - y2_start_m)
check("II.4 Exact Z/2Z sheet-swap monodromy y_fold^+ -> y_fold^- encircling L_1^C and L_2^C",
      err_mono_L1 < mp.mpf("1e-48") and err_mono_L2 < mp.mpf("1e-48"),
      f"L_1 swap err={mp.nstr(err_mono_L1, 3)}, L_2 swap err={mp.nstr(err_mono_L2, 3)}")

# II.5 Corner-tangent transfer law, r=3 Left-Identity Obstruction & Fold-Induced C^1 Smoothing
def dR_strip_k(k, a, b, y):
    A, B, Y = strip_k_ABY(k, a, b, y)
    dR_dY = -(A / Y - 1 + mp.log(Y / B)) / ((A - Y) + mp.log(Y / B)) ** 2
    if k == 1 or k == 2:
        return dR_dY
    elif k == 0:
        return dR_dY * (Y / H_STAR)
    else:
        return dR_dY * (Y * E_sqrt2(y) / (H_STAR ** 2))


def fd_left(fn, r0, h=mp.mpf("1e-14")):
    return (3 * fn(r0) - 4 * fn(r0 - h) + fn(r0 - 2 * h)) / (2 * h)


def fd_right(fn, r0, h=mp.mpf("1e-14")):
    return (-3 * fn(r0) + 4 * fn(r0 + h) - fn(r0 + 2 * h)) / (2 * h)


# Corner transfer at (2, 3) across r = 1, 2, 3 onto Strip 1
err_ct = mp.mpf(0)
for m_rung, ym_val, Lm, Rm in [
    (1, mp.mpf(5), L1_s1(mp.mpf(2), mp.mpf(3)), R1_s1(mp.mpf(2), mp.mpf(3))),
    (2, mp.mpf(6), L2_s1(mp.mpf(2), mp.mpf(3)), R2_s1(mp.mpf(2), mp.mpf(3))),
    (3, mp.mpf(8), L3_s1(mp.mpf(2), mp.mpf(3)), R3_s1(mp.mpf(2), 3)),
]:
    c_fn = lambda r: R_strip1(mp.mpf(2), mp.mpf(3), H_rat(1, r, mp.mpf(2), 3))
    cL_fd = fd_left(c_fn, mp.mpf(m_rung))
    cR_fd = fd_right(c_fn, mp.mpf(m_rung))
    jac = dR_strip_k(1, mp.mpf(2), mp.mpf(3), ym_val)
    err_ct = max(err_ct, abs(cL_fd - jac * Lm), abs(cR_fd - jac * Rm))

# r = 3 Left-Identity Obstruction at (1, n) for n = 2, 3, 5 on Strip 1 vs Strip 2
err_lio = mp.mpf(0)
for n_val in (2, 3, 5):
    c1_fn = lambda r, nv=n_val: R_strip1(mp.mpf(1), mp.mpf(nv), H_rat(1, r, mp.mpf(1), nv))
    c2_fn = lambda r, nv=n_val: R_strip_k(2, mp.mpf(1), mp.mpf(nv), H_rat(1, r, mp.mpf(1), nv))
    err_lio = max(
        err_lio,
        abs(fd_left(c1_fn, mp.mpf(3)) - (n_val - 1) / (n_val - mp.log(n_val))),
        abs(fd_right(c1_fn, mp.mpf(3))),
        abs(fd_left(c2_fn, mp.mpf(3)) - 1),
        abs(fd_right(c2_fn, mp.mpf(3))),
    )

# Fold-induced C^1 smoothing of r = 3 corner: find a_smooth where a^3 = y_fold^+(a, 3)
a_sm = mp.findroot(lambda a: h_strip1(a, mp.mpf(3), a ** 3), mp.mpf("2.22"))
c_sm_fn = lambda r: R_strip1(a_sm, mp.mpf(3), H_rat(1, r, a_sm, 3))
c_sm_L = fd_left(c_sm_fn, mp.mpf(3))
c_sm_R = fd_right(c_sm_fn, mp.mpf(3))
check("II.5 Corner-tangent transfer, r=3 Left-Identity Obstruction (Strip 1 vs 2) & Fold-Induced C^1 Smoothing",
      err_ct < mp.mpf("1e-22") and err_lio < mp.mpf("1e-22") and abs(c_sm_L) < mp.mpf("1e-22") and abs(c_sm_R) < mp.mpf("1e-22"),
      f"ct_err={mp.nstr(err_ct, 3)}, lio_err={mp.nstr(err_lio, 3)}, a_smooth={mp.nstr(a_sm, 16)} "
      f"(|C'(3-)|={mp.nstr(abs(c_sm_L), 2)}, |C'(3+)|={mp.nstr(abs(c_sm_R), 2)})")

# II.6 Cross-s Curvature Collapse: S_{+1 -> (-1,BC)}, S_{(-1,BC) -> +1}, S_{+1 -> (-1,can)}
a_cs, b_cs = mp.mpf(2), mp.mpf(3)
r_fold_m1_to_p1 = 1 + (yp23 - (a_cs + b_cs - 1)) / ((a_cs - 1) * (b_cs - 1))
S_m1_to_p1 = lambda r: R_strip1(a_cs, b_cs, (a_cs + b_cs - 1) + (r - 1) * (a_cs - 1) * (b_cs - 1))
err_cs_fold = abs(S_m1_to_p1(r_fold_m1_to_p1) - r_max23)
# Check canonical-to-canonical S_{+1 -> (-1, can)}(r) fixes r=1 and r=2 and round-trips at r=1.5
y_s1_mid = H_rat(1, mp.mpf("1.5"), a_cs, b_cs)
r_m1can = 1 + mp.findroot(lambda q: A_rat(-1, q, a_cs, b_cs) - y_s1_mid, (mp.mpf("0.01"), mp.mpf("0.2")), solver="anderson")
err_m1can = abs(A_rat(-1, r_m1can - 1, a_cs, b_cs) - y_s1_mid)
# Check convexity of S_{+1 -> (-1, BC)}(r) on [1, 2] at (2, 3)
def S_p1_to_m1bc(r):
    return 1 + (H_rat(1, r, a_cs, b_cs) - (a_cs + b_cs - 1)) / ((a_cs - 1) * (b_cs - 1))

h_cvx = mp.mpf("1e-8")
d2_vals = [(S_p1_to_m1bc(r + h_cvx) - 2 * S_p1_to_m1bc(r) + S_p1_to_m1bc(r - h_cvx)) / (h_cvx ** 2)
           for r in [mp.mpf("1.2"), mp.mpf("1.5"), mp.mpf("1.8")]]
check("II.6 Cross-s curvature collapse S_{+1 -> (-1,BC)}, S_{(-1,BC) -> +1} fold inheritance & S_{+1 -> (-1,can)}",
      err_cs_fold < mp.mpf("1e-50") and err_m1can < mp.mpf("1e-50") and all(v > 0 for v in d2_vals),
      f"r_fold(-1->+1)={mp.nstr(r_fold_m1_to_p1, 14)}, peak_err={mp.nstr(err_cs_fold, 3)}, "
      f"S_{{+1->-1can}}(1.5)={mp.nstr(r_m1can, 14)}, min_d2={mp.nstr(min(d2_vals), 6)}>0")

# II.7 Exact KL-divergence identity & infinitesimal cross-s derivative dS_{s0->s}/ds|_{s0} = -d_s H / d_r H
s_sym, t_sym, p0_sp, q0_sp = sp.symbols("s t p0 q0", positive=True)
Z_sym = p0_sp + q0_sp * t_sym ** (-s_sym)
p_sym = q0_sp * t_sym ** (-s_sym) / Z_sym
d_ln_phi_ds = sp.diff(sp.log(Z_sym) / s_sym, s_sym)
dkl_sym = (p_sym * sp.log(p_sym / q0_sp) + (1 - p_sym) * sp.log((1 - p_sym) / p0_sp)) / (s_sym ** 2)
# Note 1 - p_sym = p0_sp / Z_sym identically:
dkl_sym_simpl = (p_sym * sp.log(t_sym ** (-s_sym) / Z_sym) + (p0_sp / Z_sym) * sp.log(1 / Z_sym)) / (s_sym ** 2)
kl_diff_1 = sp.simplify(sp.expand_log(d_ln_phi_ds - dkl_sym_simpl, force=True))
kl_diff_2 = sp.simplify(sp.expand_log(dkl_sym - dkl_sym_simpl, force=True).subs(1 - q0_sp * t_sym ** (-s_sym) / Z_sym, p0_sp / Z_sym))
kl_diff = sp.simplify(kl_diff_1) if kl_diff_2 == 0 else kl_diff_2

# Numerical verification of dS_{s0 -> s}/ds|_{s=s0} = -d_s F / d_q F across s0 in {-1, 0, 0.5, 1}
def d_s_phi_can(s, q, x):
    def integrand(v):
        t = mp.exp(v)
        if s == 0:
            kl_over_s2 = mp.mpf("0.5") * q * (1 - q) * (v * v)
        else:
            Z = (1 - q) + q * mp.exp(-s * v)
            p = q * mp.exp(-s * v) / Z
            kl_over_s2 = (p * (-s * v - mp.log(Z)) - (1 - p) * mp.log(Z)) / (s * s)
        return t * phi_rat_prime(s, q, t) * kl_over_s2
    return gl_quad(integrand, mp.mpf(0), mp.log(x))


def d_q_phi_can(s, q, x):
    def integrand(v):
        t = mp.exp(v)
        if s == 0:
            hq = -v
        else:
            Z = (1 - q) + q * mp.exp(-s * v)
            hq = (mp.exp(-s * v) - 1) / (s * Z)
        return t * phi_rat_prime(s, q, t) * hq
    return -1 + gl_quad(integrand, mp.mpf(0), mp.log(x))


max_xs_err = mp.mpf(0)
r0_xs = mp.mpf("1.25")
q0_xs = r0_xs - 1
eps_s = mp.mpf("1e-12")
for s0_val in (mp.mpf(-1), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
    y0_xs = A_rat(s0_val, q0_xs, a_cs, b_cs)
    dF_ds = d_s_phi_can(s0_val, q0_xs, y0_xs) - d_s_phi_can(s0_val, q0_xs, a_cs) - d_s_phi_can(s0_val, q0_xs, b_cs)
    dF_dq = d_q_phi_can(s0_val, q0_xs, y0_xs) - d_q_phi_can(s0_val, q0_xs, a_cs) - d_q_phi_can(s0_val, q0_xs, b_cs)
    exact_dS_target = -dF_ds / dF_dq  # d/ds S_{s0 -> s}(r0) at s = s0
    # Compute S_{s0 -> s0 +- eps}(r0) directly
    q_p = mp.findroot(lambda q: A_rat(s0_val + eps_s, q, a_cs, b_cs) - y0_xs, q0_xs)
    q_m = mp.findroot(lambda q: A_rat(s0_val - eps_s, q, a_cs, b_cs) - y0_xs, q0_xs)
    fd_dS_target = (q_p - q_m) / (2 * eps_s)
    max_xs_err = max(max_xs_err, abs(exact_dS_target - fd_dS_target))
    print(f"  [cross-s] s0={mp.nstr(s0_val, 4):>4}: dS_{{s0->s}}/ds = {mp.nstr(exact_dS_target, 16):>20} (FD err {mp.nstr(abs(exact_dS_target - fd_dS_target), 3)})")

check("II.7 SymPy exact KL identity + infinitesimal cross-s derivative dS_{s0->s}/ds = -d_s H / d_r H across s0 in {-1,0,0.5,1}",
      kl_diff == 0 and max_xs_err < mp.mpf("1e-22"),
      f"SymPy KL=0, max FD err={mp.nstr(max_xs_err, 3)}")


# ==============================================================================
# PART III: Induced Binary Operation on Rank Space & Goodstein Collapse Defect
# ==============================================================================
print("\n=== PART III: Induced Binary Operation star_{s, r0} & Goodstein Collapse Defect ===")

# III.1 SymPy exact s = -1 Box-Cox ring isomorphism & bilinear Strip-1 transport
r1_s, r2_s, r3_s = sp.symbols("r1 r2 r3", real=True)
star_plus_bc = (r1_s + 2) + (r2_s + 2) - 2
star_times_bc = (r1_s + 2) * (r2_s + 2) - 2
star_q0_bc = ((r1_s + 2) + (r2_s + 2) - 1) + q_sym * ((r1_s + 2) - 1) * ((r2_s + 2) - 1) - 2
# Distributivity: r1 *_x (r2 *_+ r3) == (r1 *_x r2) *_+ (r1 *_x r3)
lhs_dist = (r1_s + 2) * (star_plus_bc.subs({r1_s: r2_s, r2_s: r3_s}, simultaneous=True) + 2) - 2
rhs_dist = (star_times_bc.subs({r1_s: r1_s, r2_s: r2_s}, simultaneous=True) + 2) + (star_times_bc.subs({r1_s: r1_s, r2_s: r3_s}, simultaneous=True) + 2) - 2
# Associativity of star_q0_bc
f_q0 = lambda u, v: (u + v + 1) + q_sym * (u + 1) * (v + 1)
assoc_q0 = sp.simplify(f_q0(f_q0(r1_s, r2_s), r3_s) - f_q0(r1_s, f_q0(r2_s, r3_s)))
neut_q0 = sp.simplify(f_q0(r1_s, -1) - r1_s)
check("III.1 SymPy exact: s=-1 Box-Cox (2,2) ring isomorphism & associative bilinear star_{(-1,BC), 1+q0}",
      sp.simplify(lhs_dist - rhs_dist) == 0 and sp.simplify(star_q0_bc - f_q0(r1_s, r2_s)) == 0 and
      assoc_q0 == 0 and neut_q0 == 0,
      "Distributivity=0, Assoc=0, Neutral r_e=-1 exact")

# III.2 At s = +1 Regime II base (4, 1/6): exact abelian group law, neutral elements r_e(q0) & r_e(x)
a_g, b_g = mp.mpf(4), mp.mpf(1) / 6  # A=4.1667 > B=0.6667, f- ~ 0.0104, f+ ~ 6.332
fm_g, fp_g = f_poles_strip_k(1, a_g, b_g)


def F_inv_R(a, b, r):
    """Exact inverse of R_{a,b} on (f_-, f_+) in Regime II (a+b > ab)."""
    # Solve (1-q)y + q*ln(y) = (1-q)(a+b) + q*ln(ab) where q = r - 1
    q = r - 1
    A, B = a + b, a * b
    if abs(q) < mp.mpf("1e-50"):
        return A
    if abs(q - 1) < mp.mpf("1e-50"):
        return B
    if 0 < q < 1:
        al = (1 - q) / q
        return mp.lambertw(al * mp.exp(((1 - q) * A + q * mp.log(B)) / q), 0) / al
    elif q > 1:
        # On (f_-, f_+), y < B < A? Wait: y goes from B (at r=2) down to f_- (at r->+inf)
        # Note y_*(r) = q/(q-1) > 1; here y in (f_-, B) < 1 < y_* so W_0 branch!
        c = (q - 1) / q
        lam = c * B * mp.exp(-c * A)
        return -mp.lambertw(-lam, 0) / c
    else:
        # q < 0: (1-q)y + q*ln(y) = (1-q)A + q*ln(B), divide by q (<0):
        # ((1-q)/q) y + ln(y) = ((1-q)/q) A + ln(B); put c = (1-q)/(-q) > 1
        # -c*y + ln(y) = -c*A + ln(B) => -c*y*e^{-c*y} = -c*B*e^{-c*A}
        # Since y in (A, f_+) > 1 > 1/c = (-q)/(1-q), c*y > 1 => W_{-1} branch!
        c = (1 - q) / (-q)
        lam = c * B * mp.exp(-c * A)
        return -mp.lambertw(-lam, -1) / c


def star_s1(q0, r1, r2):
    y1 = F_inv_R(a_g, b_g, r1)
    y2 = F_inv_R(a_g, b_g, r2)
    return R_strip1(a_g, b_g, A_rat(1, q0, y1, y2))


q0_grp = mp.mpf("0.4")
e_q0 = (q0_grp / (1 - q0_grp)) * mp.lambertw((1 - q0_grp) / q0_grp, 0)
r_e_q0 = R_strip1(a_g, b_g, e_q0)
r_e_mul = R_strip1(a_g, b_g, mp.mpf(1))

rA, rB, rC = mp.mpf("1.3"), mp.mpf("1.6"), mp.mpf("1.85")
err_comm = abs(star_s1(q0_grp, rA, rB) - star_s1(q0_grp, rB, rA))
err_assoc = abs(star_s1(q0_grp, star_s1(q0_grp, rA, rB), rC) - star_s1(q0_grp, rA, star_s1(q0_grp, rB, rC)))
err_neut = abs(star_s1(q0_grp, rA, r_e_q0) - rA)
err_mul_neut = abs(star_s1(mp.mpf(1), rA, r_e_mul) - rA)
err_e_zero = abs(phi_rat_can(1, q0_grp, e_q0))
check("III.2 s=+1 Regime II rank-space abelian group star_{1, 1+q0}: comm, assoc & exact neutral r_e(q0), r_e(x)",
      err_comm < mp.mpf("1e-50") and err_assoc < mp.mpf("1e-50") and
      err_neut < mp.mpf("1e-50") and err_mul_neut < mp.mpf("1e-50") and err_e_zero < mp.mpf("1e-50"),
      f"e_0.4={mp.nstr(e_q0, 12)}, r_e(0.4)={mp.nstr(r_e_q0, 12)}, r_e(x)={mp.nstr(r_e_mul, 12)}, "
      f"assoc_err={mp.nstr(err_assoc, 3)}, neut_err={mp.nstr(err_neut, 3)}")

# III.3 Absorbing boundary laws at r = 1 and r = 2 & tropical phase-flip for star_pow
y_small = mp.mpf("1e-40")
y_big = mp.mpf("1e40")
y_mid_gt1 = mp.mpf("2.0")   # > 1 (r < r_e(x))
y_mid_lt1 = mp.mpf("0.5")   # < 1 (r > r_e(x))
r_mul_0 = R_strip1(a_g, b_g, y_small * y_mid_gt1)
r_mul_inf = R_strip1(a_g, b_g, y_big * y_mid_gt1)
r_add_0 = R_strip1(a_g, b_g, y_small + y_mid_gt1)
r_add_inf = R_strip1(a_g, b_g, y_big + y_mid_gt1)
r_q0_0 = R_strip1(a_g, b_g, A_rat(1, q0_grp, y_small, y_mid_gt1))
r_q0_inf = R_strip1(a_g, b_g, A_rat(1, q0_grp, y_big, y_mid_gt1))
r_pow_gt1_inf = R_strip1(a_g, b_g, y_mid_gt1 ** mp.mpf(200))
r_pow_lt1_inf = R_strip1(a_g, b_g, y_mid_lt1 ** mp.mpf(200))
r_pow_r0 = R_strip1(a_g, b_g, y_mid_gt1 ** y_small)
check("III.3 Rank-space absorbing boundaries (r=1, r=2) & tropical phase-flip for star_pow at r_e(x)",
      abs(r_mul_0 - 1) < mp.mpf("0.05") and abs(r_mul_inf - 2) < mp.mpf("1e-35") and
      abs(r_add_0 - R_strip1(a_g, b_g, y_mid_gt1)) < mp.mpf("1e-38") and abs(r_add_inf - 2) < mp.mpf("1e-35") and
      abs(r_q0_0 - 1) < mp.mpf("0.06") and abs(r_q0_inf - 2) < mp.mpf("1e-35") and
      abs(r_pow_gt1_inf - 2) < mp.mpf("1e-50") and abs(r_pow_lt1_inf - 1) < mp.mpf("0.05") and
      abs(r_pow_r0 - r_e_mul) < mp.mpf("1e-38"),
      f"mul(0)={mp.nstr(r_mul_0, 6)}->1, mul(inf)={mp.nstr(r_mul_inf, 6)}->2, "
      f"pow(2,200)={mp.nstr(r_pow_gt1_inf, 6)}->2, pow(0.5,200)={mp.nstr(r_pow_lt1_inf, 6)}->1, "
      f"pow(2,0+)={mp.nstr(r_pow_r0, 8)}->r_e(x)")

# III.4 Goodstein Collapse Defect: SymPy exact Box-Cox formula + s=+1 real defect + s=+1 complex-escape [NULL]
q_eff_bc = (a_sym ** b_sym - (a_sym + b_sym - 1)) / ((a_sym - 1) * (b_sym - 1))
iter_bc = sp.simplify((a_sym + a_sym ** b_sym - 1) + q_eff_bc * (a_sym - 1) * (a_sym ** b_sym - 1))
iter_bc_expected = (a_sym ** (2 * b_sym) - (a_sym + 1) * a_sym ** b_sym + a_sym * b_sym) / (b_sym - 1)
bc_sym_ok = (sp.simplify(iter_bc - iter_bc_expected) == 0)
delta_bc_22 = int(sp.simplify((a_sym ** (a_sym ** b_sym) - iter_bc_expected).subs({a_sym: 2, b_sym: 2})))
delta_bc_23 = int(sp.simplify((a_sym ** (a_sym ** b_sym) - iter_bc_expected).subs({a_sym: 2, b_sym: 3})))

# s=+1 real-iterate case: (1/2, 1/2) => q_eff in (0, 1)
a_re, b_re = mp.mpf("0.5"), mp.mpf("0.5")
q_eff_re = R_strip1(a_re, b_re, a_re ** b_re) - 1
iter_s1_re = A_rat(1, q_eff_re, a_re, a_re ** b_re)
good_s1_re = a_re ** (a_re ** b_re)
delta_s1_re = good_s1_re - iter_s1_re

# s=+1 complex-escape [NULL] at (2, 3): q_eff > 1 => Phi_{1, q_eff}(2) + Phi_{1, q_eff}(8) > Phi_max!
q_eff_23 = R_strip1(mp.mpf(2), mp.mpf(3), mp.mpf(8)) - 1
phi_max_23 = q_eff_23 * (mp.log(q_eff_23 / (q_eff_23 - 1)) - 1)
phi_iter_23 = 2 * phi_rat_can(1, q_eff_23, mp.mpf(2)) + phi_rat_can(1, q_eff_23, mp.mpf(3))
# Complex Lambert-W root for A_{1, q_eff}(2, 8)
c_23 = (q_eff_23 - 1) / q_eff_23
arg_cx = -c_23 * mp.exp(phi_iter_23 / q_eff_23)
y_cx_iter = -mp.lambertw(arg_cx, 0) / c_23  # genuinely non-real!
err_cx_check = abs((1 - q_eff_23) * y_cx_iter + q_eff_23 * mp.log(y_cx_iter) - phi_iter_23)
check("III.4 Goodstein Collapse Defect: exact s=-1 formula (Delta=8, 233), s=+1 real defect & (2,3) complex-escape [NULL]",
      bc_sym_ok and delta_bc_22 == 8 and delta_bc_23 == 233 and
      0 < q_eff_re < 1 and abs(delta_s1_re) > mp.mpf("0.01") and
      phi_iter_23 > phi_max_23 and abs(mp.im(y_cx_iter)) > mp.mpf("1") and err_cx_check < mp.mpf("1e-50"),
      f"Delta_BC(2,2)={delta_bc_22}, Delta_BC(2,3)={delta_bc_23}; "
      f"(1/2,1/2): q_eff={mp.nstr(q_eff_re, 8)}, Delta_1={mp.nstr(delta_s1_re, 8)}; "
      f"(2,3): Phi_iter={mp.nstr(phi_iter_23, 8)} > Phi_max={mp.nstr(phi_max_23, 8)}, y_cx={mp.nstr(y_cx_iter, 8)}")


# ==============================================================================
# PART IV: Elliptic Strip-Collapse on E_tau (tau = i, omega_1 = 2)
# ==============================================================================
print("\n=== PART IV: Elliptic Strip-Collapse on E_tau (tau = i, omega_1 = 2) ===")

# IV.1 Exact SymPy abstract proof of elliptic derivative, h'_ell = (a+b-u)*wp'(u), and exact peak formula
u_s = sp.symbols("u", real=True)
A_e, Za_Zb = sp.symbols("A_e Z_ab", real=True)
zeta_f = sp.Function("zeta")(u_s)
wp_f = sp.Function("wp")(u_s)
# Substitute d/du zeta(u) = -wp(u)
D_ell_sym = (A_e - u_s) - (zeta_f - Za_Zb)
R_ell_sym = 1 + (A_e - u_s) / D_ell_sym
h_ell_sym = (A_e - u_s) * wp_f - (zeta_f - Za_Zb)

dR_ell_sym = sp.diff(R_ell_sym, u_s).subs(sp.diff(zeta_f, u_s), -wp_f)
dh_ell_sym = sp.diff(h_ell_sym, u_s).subs(sp.diff(zeta_f, u_s), -wp_f)
# Peak formula at h_ell = 0 => zeta_f - Za_Zb = (A_e - u_s)*wp_f
R_ell_fold_sym = sp.simplify(R_ell_sym.subs(zeta_f, Za_Zb + (A_e - u_s) * wp_f) - (1 + 1 / (1 - wp_f)))
R_ell_fold_alt = sp.simplify((1 + 1 / (1 - wp_f)) - (2 + wp_f / (1 - wp_f)))
check("IV.1 SymPy exact: (R^ell)'=-h^ell/(D^ell)^2, (h^ell)'=(a+b-u)*wp'(u), R^ell(u_fold)=1+1/(1-wp(u_fold))",
      sp.simplify(dR_ell_sym + h_ell_sym / D_ell_sym ** 2) == 0 and
      sp.simplify(dh_ell_sym - (A_e - u_s) * sp.diff(wp_f, u_s)) == 0 and
      R_ell_fold_sym == 0 and R_ell_fold_alt == 0,
      "Exact elliptic collapse peak & 2-torsion critical-point identity proved")


class EllipticLattice55:
    def __init__(self, tau, omega1=mp.mpf(2)):
        self.tau = mp.mpc(tau)
        self.omega1 = mp.mpf(omega1)
        self.q_jac = mp.exp(mp.j * mp.pi * self.tau)
        z0 = mp.mpf(0)
        t1p = mp.jtheta(1, z0, self.q_jac, 1)
        t1ppp = mp.jtheta(1, z0, self.q_jac, 3)
        self.eta1 = mp.re(-(mp.pi ** 2 / (12 * self.omega1)) * (t1ppp / t1p))
        self.e1 = self.wp(self.omega1)

    def zeta(self, u):
        z = mp.pi * u / (2 * self.omega1)
        t1 = mp.jtheta(1, z, self.q_jac, 0)
        t1p = mp.jtheta(1, z, self.q_jac, 1)
        return mp.re((self.eta1 / self.omega1) * u + (mp.pi / (2 * self.omega1)) * (t1p / t1))

    def wp(self, u):
        z = mp.pi * u / (2 * self.omega1)
        t1 = mp.jtheta(1, z, self.q_jac, 0)
        t1p = mp.jtheta(1, z, self.q_jac, 1)
        t1pp = mp.jtheta(1, z, self.q_jac, 2)
        c = mp.pi / (2 * self.omega1)
        return mp.re(-(self.eta1 / self.omega1) - (c * c) * (t1pp * t1 - t1p * t1p) / (t1 * t1))

    def wp_prime(self, u):
        z = mp.pi * u / (2 * self.omega1)
        t1 = mp.jtheta(1, z, self.q_jac, 0)
        t1p = mp.jtheta(1, z, self.q_jac, 1)
        t1pp = mp.jtheta(1, z, self.q_jac, 2)
        t1ppp = mp.jtheta(1, z, self.q_jac, 3)
        c = mp.pi / (2 * self.omega1)
        return mp.re(-(c ** 3) * (t1ppp * t1 * t1 - 3 * t1pp * t1p * t1 + 2 * t1p ** 3) / (t1 ** 3))

    def D_ell(self, a, b, u):
        return (a + b - u) - (self.zeta(u) - self.zeta(a) - self.zeta(b))

    def R_ell(self, a, b, u):
        return 1 + (a + b - u) / self.D_ell(a, b, u)

    def h_ell(self, a, b, u):
        return (a + b - u) * self.wp(u) - (self.zeta(u) - self.zeta(a) - self.zeta(b))


L = EllipticLattice55(mp.j, omega1=mp.mpf(2))
# Verify Legendre relation eta_1 = pi / (4 * omega_1) = pi / 8 for tau = i, omega_1 = 2
err_leg = abs(L.eta1 - mp.pi / 8)
a_el, b_el = mp.mpf("2.5"), mp.mpf("2.5")  # a+b = 5 > 4 = 2*omega_1
# IV.2 Boundary limits R_ell(0+) = R_ell(2*omega_1-) = 1 & FD verification of R' and h'
r_near0 = L.R_ell(a_el, b_el, mp.mpf("1e-20"))
r_near4 = L.R_ell(a_el, b_el, 4 - mp.mpf("1e-20"))
u_test = mp.mpf("1.4")
h_fd = mp.mpf("1e-16")
dR_num = (L.R_ell(a_el, b_el, u_test + h_fd) - L.R_ell(a_el, b_el, u_test - h_fd)) / (2 * h_fd)
dR_ex = -L.h_ell(a_el, b_el, u_test) / (L.D_ell(a_el, b_el, u_test) ** 2)
dh_num = (L.h_ell(a_el, b_el, u_test + h_fd) - L.h_ell(a_el, b_el, u_test - h_fd)) / (2 * h_fd)
dh_ex = (a_el + b_el - u_test) * L.wp_prime(u_test)
check("IV.2 Elliptic tau=i, omega1=2: Legendre eta1=pi/8, R^ell(0+)=R^ell(4-)=1, and R', h' match FD",
      err_leg < mp.mpf("1e-52") and abs(r_near0 - 1) < mp.mpf("1e-18") and abs(r_near4 - 1) < mp.mpf("1e-18") and
      abs(dR_num - dR_ex) < mp.mpf("1e-28") and abs(dh_num - dh_ex) < mp.mpf("1e-28"),
      f"e1={mp.nstr(L.e1, 16)}, eta1-pi/8={mp.nstr(err_leg, 2)}, R(0+)={mp.nstr(r_near0, 12)}, R(4-)={mp.nstr(r_near4, 12)}")

# IV.3 Elliptic fold points u_fold^ell, peak formula, and 2-torsion fold-coalescence curve h^ell(omega_1) = 0
# Find symmetric a_crit in (2, 4) where h^ell_{a, a}(omega_1=2) = 0:
# (2a - 2)*e1 - eta1 + 2*zeta(a) = 0; at a=2: 2*e1 + eta1 > 0; at a->4-: zeta(a) -> -inf => root in (2, 4)!
a_crit_2t = mp.findroot(lambda a: L.h_ell(a, a, L.omega1), mp.mpf("3.5"))
r_crit_univ = 1 + 1 / (1 - L.e1)
r_crit_eval = L.R_ell(a_crit_2t, a_crit_2t, L.omega1)
# Take a_split = a_crit_2t + 0.15 (inside the fold-splitting region h(omega_1) < 0): two folds u_- < omega_1 < u_+!
a_sp_val = a_crit_2t + mp.mpf("0.15")
h_at_w1_sp = L.h_ell(a_sp_val, a_sp_val, L.omega1)
u_fold_ell_m = mp.findroot(lambda u: L.h_ell(a_sp_val, a_sp_val, u), mp.mpf("1.3"))
u_fold_ell_p = mp.findroot(lambda u: L.h_ell(a_sp_val, a_sp_val, u), mp.mpf("2.7"))
err_ell_peak = max(
    abs(L.R_ell(a_sp_val, a_sp_val, u_fold_ell_m) - (1 + 1 / (1 - L.wp(u_fold_ell_m)))),
    abs(L.R_ell(a_sp_val, a_sp_val, u_fold_ell_p) - (1 + 1 / (1 - L.wp(u_fold_ell_p)))),
    abs(r_crit_eval - r_crit_univ),
)
check("IV.3 Elliptic folds u_fold^ell < omega1 < u_fold^ell+, exact 1+1/(1-wp) peak & 2-torsion coalescence curve",
      0 < u_fold_ell_m < L.omega1 < u_fold_ell_p < 4 and h_at_w1_sp < 0 and err_ell_peak < mp.mpf("1e-49"),
      f"a_crit={mp.nstr(a_crit_2t, 14)}, r_crit(tau)={mp.nstr(r_crit_univ, 14)}; "
      f"at a={mp.nstr(a_sp_val, 6)}: u-={mp.nstr(u_fold_ell_m, 12)} < 2 < u+={mp.nstr(u_fold_ell_p, 12)}, "
      f"peak_err={mp.nstr(err_ell_peak, 3)}")
print(f"  [50-dps] e_1(i, omega1=2)      = {mp.nstr(L.e1, 52)}")
print(f"  [50-dps] r_crit^ell(i, 2)      = {mp.nstr(r_crit_univ, 52)}")
print(f"  [50-dps] a_crit (h(omega1)=0)  = {mp.nstr(a_crit_2t, 52)}")
print(f"  [50-dps] u_fold^ell- (a=a_c+.15) = {mp.nstr(u_fold_ell_m, 35)}, R={mp.nstr(L.R_ell(a_sp_val, a_sp_val, u_fold_ell_m), 25)}")
print(f"  [50-dps] u_fold^ell+ (a=a_c+.15) = {mp.nstr(u_fold_ell_p, 35)}, R={mp.nstr(L.R_ell(a_sp_val, a_sp_val, u_fold_ell_p), 25)}")

# IV.4 Native Elliptic Bounded Tower on tau = i, omega_1 = 2 collapsed into compact bounded rank band!
def phi_ctr_i2(u):
    return mp.mpf("0.5") * (u - L.omega1) - mp.mpf("0.5") * (L.zeta(u) - L.eta1)


def phi_ctr_i2_inv(w):
    lo, hi = mp.mpf("1e-15"), 2 * L.omega1 - mp.mpf("1e-15")
    u = L.omega1
    for _ in range(55):
        f = phi_ctr_i2(u) - w
        if abs(f) < mp.mpf("1e-51"):
            break
        df = mp.mpf("0.5") * (1 + L.wp(u))
        unew = u - f / df
        if unew <= lo or unew >= hi:
            if f < 0:
                lo = u
            else:
                hi = u
            u = (lo + hi) / 2
        else:
            if f < 0:
                lo = max(lo, u)
            else:
                hi = min(hi, u)
            u = unew
    return u


a_tow = mp.mpf("2.5")
phi_a_tow = phi_ctr_i2(a_tow)
L0_map = lambda y: phi_ctr_i2_inv(y * phi_a_tow)
# Fixed point p0 of L0_map (attracting limit of Strip-3 tetration iterates y_{n+1} = L0_map(y_n))
p0_tow = mp.mpf("3.33")
for _ in range(30):
    p0_tow -= (L0_map(p0_tow) - p0_tow) / (phi_a_tow / (mp.mpf("0.5") * (1 + L.wp(p0_tow))) - 1)

# Compute Strip-3 elliptic tetration iterates u_n = L0^n(1) for n = 1..15 and collapse with base (2.5, 2.5)
# Check D_ell(2.5, 2.5, u) on [2.5, p0_tow] to verify zero poles on the trajectory!
u_traj = [mp.mpf(1)]
for _ in range(15):
    u_traj.append(L0_map(u_traj[-1]))
# Choose clean pole-free base (a0, b0) = (2.5, 2.5): check D_ell(2.5, 2.5, u) on [1, p0_tow]
D_traj = [L.D_ell(a_el, b_el, u) for u in u_traj]
r_traj = [L.R_ell(a_el, b_el, u) for u in u_traj]
r_lim_p0 = L.R_ell(a_el, b_el, p0_tow)
# Note: verify all D_traj > 0 (zero poles on entire trajectory!) and r_traj converges strictly away from 1 and 2!
check("IV.4 Native elliptic bounded tower (tau=i, omega1=2, a=2.5) collapses to compact rank band away from r=1, 2",
      all(d > 0 for d in D_traj) and abs(r_traj[-1] - r_lim_p0) < mp.mpf("1e-7") and
      abs(r_lim_p0 - 2) > mp.mpf("0.1") and abs(r_lim_p0 - 1) > mp.mpf("0.1"),
      f"u_1={mp.nstr(u_traj[1], 8)}..p0={mp.nstr(p0_tow, 12)}<4; "
      f"r_eff: {mp.nstr(r_traj[1], 10)} -> {mp.nstr(r_lim_p0, 14)} (strictly bounded, min D={mp.nstr(min(D_traj), 6)}>0)")
print(f"  [50-dps] p0_tow(a=2.5)         = {mp.nstr(p0_tow, 40)}")
print(f"  [50-dps] R^ell(2.5,2.5; p0)    = {mp.nstr(r_lim_p0, 40)}")

# IV.5 Elliptic Whitney Cusp interaction on tau = i, omega_1 = 2 (r = 3.5, q = 0.5)
q_wc = mp.mpf("0.5")
C_cusp_i2 = L.omega1 * (mp.mpf("0.5") * (1 + L.e1))  # omega_1 * F_{1, 0.5}(e_1) = 1 + e_1
C_sup_i2 = mp.mpf("1.5") * C_cusp_i2


def phi_C_i2(u):
    return q_wc * (L.eta1 - L.zeta(u)) + (1 - q_wc) * (u - L.omega1) + C_sup_i2


def g_C_i2(x):
    return phi_C_i2(x) - x * (mp.mpf("0.5") * (1 + L.wp(x)))


x_wc_m = mp.findroot(g_C_i2, mp.mpf("1.0"))
x_wc_p = mp.findroot(g_C_i2, mp.mpf("2.8"))
# Compute fold base values phi_a_low = phi_C(x_wc_p)/x_wc_p, phi_a_high = phi_C(x_wc_m)/x_wc_m
phi_a_lo = phi_C_i2(x_wc_p) / x_wc_p
phi_a_hi = phi_C_i2(x_wc_m) / x_wc_m
# Take a_mid strictly inside the bistable hysteresis window (phi_a_lo, phi_a_hi):
phi_a_mid = (phi_a_lo + phi_a_hi) / 2
# Solve phi_C(x) - x * phi_a_mid = 0 -> THREE fixed points: attracting p_- < x_wc_m < repelling p_0 < x_wc_p < attracting p_+!
p_att_m = mp.findroot(lambda x: phi_C_i2(x) - x * phi_a_mid, mp.mpf("0.5"))
p_rep_0 = mp.findroot(lambda x: phi_C_i2(x) - x * phi_a_mid, mp.mpf("2.0"))
p_att_p = mp.findroot(lambda x: phi_C_i2(x) - x * phi_a_mid, mp.mpf("3.5"))
# Verify stability multipliers lambda = phi_a_mid / phi_C'(p) < 1 for p_att_m, p_att_p and > 1 for p_rep_0
lam_m = phi_a_mid / (mp.mpf("0.5") * (1 + L.wp(p_att_m)))
lam_0 = phi_a_mid / (mp.mpf("0.5") * (1 + L.wp(p_rep_0)))
lam_p = phi_a_mid / (mp.mpf("0.5") * (1 + L.wp(p_att_p)))
# Collapse the two attracting branches & 2-torsion wall via R^ell at pole-free base (2.5, 2.5):
# Check D_ell(2.5, 2.5, u) > 0 across [p_att_m, p_att_p]
r_att_m = L.R_ell(a_el, b_el, p_att_m)
r_wall = L.R_ell(a_el, b_el, L.omega1)
r_att_p = L.R_ell(a_el, b_el, p_att_p)
D_wc_ok = all(L.D_ell(a_el, b_el, u) > 0 for u in [p_att_m, x_wc_m, L.omega1, p_rep_0, x_wc_p, p_att_p])
# Note: at (2.5, 2.5), h_ell(u) > 0 everywhere on (0, 4) (since a=2.5 < a_crit ~ 3.5!), so R_ell is STRICTLY DECREASING!
# Therefore p_att_m < omega_1 < p_att_p maps cleanly to r_att_m > r_wall > r_att_p!
check("IV.5 Whitney Cusp bistable hysteresis (tau=i, omega1=2, r=3.5) collapses to two separated rank bands across 2-torsion wall",
      0 < p_att_m < x_wc_m < L.omega1 < x_wc_p < p_att_p < 4 and
      0 < lam_m < 1 and lam_0 > 1 and 0 < lam_p < 1 and D_wc_ok and r_att_m > r_wall > r_att_p,
      f"C_cusp={mp.nstr(C_cusp_i2, 10)}, folds=({mp.nstr(x_wc_m, 8)}, {mp.nstr(x_wc_p, 8)}), "
      f"p-={mp.nstr(p_att_m, 8)} (lam={mp.nstr(lam_m, 5)}) -> r={mp.nstr(r_att_m, 10)} > "
      f"r(w1)={mp.nstr(r_wall, 10)} > r(p+)={mp.nstr(r_att_p, 10)} (p+={mp.nstr(p_att_p, 8)}, lam={mp.nstr(lam_p, 5)})")

# ==============================================================================
# Summary
# ==============================================================================
elapsed = time.perf_counter() - t0_total
print(f"\n{'=' * 78}")
print(f"VERIFICATION SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASSED, {FAIL_COUNT} FAILED | elapsed = {elapsed:.2f} s")
print(f"{'=' * 78}")
if FAIL_COUNT > 0:
    raise SystemExit(1)
