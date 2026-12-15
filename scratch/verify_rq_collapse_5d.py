"""
verify_rq_collapse_5d.py
High-precision verification (SymPy exact + 40-digit mpmath) for:
  theorems/rq_collapse_5d.md — The (r, q) -> r Dimensional Collapse to 5D M_5 = (s, u, r, a, b).

Runs strictly under <= 4 CPU threads and finishes in < 30 seconds.
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import time
import mpmath as mp
import sympy as sp

t0_total = time.perf_counter()
mp.mp.dps = 40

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
# Precomputed Gauss-Legendre nodes/weights on [-1, 1] at 40 dps
# ==============================================================================
def gauss_legendre_nodes_weights(n):
    nodes = []
    weights = []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        for _ in range(15):
            p0 = mp.mpf(1)
            p1 = x
            for j in range(2, n + 1):
                p2 = ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                p0, p1 = p1, p2
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = -p1 / dp
            x += dx
            if abs(dx) < mp.mpf("1e-39"):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append(x)
        weights.append(w)
    return nodes, weights

GL_X, GL_W = gauss_legendre_nodes_weights(32)
GL24_X, GL24_W = gauss_legendre_nodes_weights(24)

def gl_quad(f, a, b, nodes=GL_X, weights=GL_W):
    half = (b - a) / 2
    mid = (a + b) / 2
    s = mp.mpf(0)
    for x, w in zip(nodes, weights):
        s += w * f(mid + half * x)
    return half * s


# ==============================================================================
# Cancellation-Free Rational (s, q) Canonical Generator & Operations
# ==============================================================================
H_STAR = 2 / mp.log(2)
SQRT2 = mp.sqrt(2)

def E_sqrt2(x):
    return mp.exp(x / H_STAR)

def E_inv(y):
    return H_STAR * mp.log(y)

def phi_rat_prime(s, q, t):
    if s == 0:
        return t ** (-q)
    return ((1 - q) + q * (t ** (-s))) ** (1 / s)

def phi_rat_can(s, q, x):
    """Cancellation-free closed forms for s in {2, 1, 0.5, 0, -0.5, -1} and GL quadrature for general s."""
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
        return (1 - q) + (1 - q) ** 2 * (x - 1) + 4 * q * (1 - q) * (mp.sqrt(x) - 1) + q ** 2 * mp.log(x)
    if s == mp.mpf("-0.5") and q > mp.mpf("1e-3"):
        den = (1 - q) + q * mp.sqrt(x)
        return (1 - q) + (2 / (q * q)) * (mp.log(den) + (1 - q) / den - (1 - q))
    if s == 2 and q > mp.mpf("1e-3"):
        sq = mp.sqrt(q)
        r = mp.sqrt((1 - q) * x * x + q)
        return (1 - q) + r - 1 - sq * mp.log((sq + r) / (x * (sq + 1)))
    # Cancellation-free GL quadrature in log-coordinate v = ln(t)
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
    if guess is None:
        z = mp.mpf(0) if w >= 0 else w
        if s > 0 and w > 2:
            z = mp.log(w / ((1 - q) ** (1 / s)))
    else:
        z = mp.log(guess)
    for _ in range(35):
        x = mp.exp(z)
        f = phi_rat_can(s, q, x) - w
        df = x * phi_rat_prime(s, q, x)
        dz = -f / df
        z += dz
        if abs(dz) < mp.mpf("1e-37"):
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
    """Collapsed 5D rational ladder on r in [-1, 4] (integer b >= 0 for r in (3, 4])."""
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
    else:
        q = r - 3
        return T_rat_int(s, q, a, int(round(float(b))))


# ==============================================================================
# Exact Analytical Tangent Formulas at r = 1, 2, 3
# ==============================================================================
def L1_exact(s, a, b):
    if s == 0:
        return H_STAR * (a * b / (H_STAR * H_STAR) - 1)
    return (H_STAR / (s * s)) * ((E_sqrt2(s * a) - 1) * (E_sqrt2(s * b) - 1) - s * s)

def R1_exact(s, a, b):
    if s == 1:
        return mp.log(a * b / (a + b))
    if s == 0:
        return (a + b) * mp.log(a + b) - a * mp.log(a) - b * mp.log(b) - 2
    return (a ** (1 - s) + b ** (1 - s) - (a + b) ** (1 - s) + s * (s - 2)) / (s * (1 - s))

def L2_exact(s, a, b):
    if s == 0:
        return a * b * (mp.log(a) * mp.log(b) - 1)
    return (a * b / (s * s)) * ((a ** s - 1) * (b ** s - 1) - s * s)

def R2_exact(s, a, b):
    if s == 1:
        return (b - 1) * mp.log(a) - mp.log(b)
    if s == 0:
        return a * b * mp.log(b) - 2 * (b - 1)
    return (a ** (1 - s) * b * (1 - b ** (-s)) + s * (s - 2) * (b - 1)) / (s * (1 - s))

def L3_exact(s, a, b):
    if s == 0:
        return (a ** b) * (b - 1) * (b * mp.log(a) ** 2 / 2 - 1)
    return (a ** b / (s * s)) * (a ** (b * s) - b * (a ** s) + (b - 1) * (1 - s * s))

def R3_exact(s, a, n):
    if a == 1 or n <= 1:
        return mp.mpf(0)
    if s == 1:
        return mp.log(a) * ((n - 1) * a ** (n + 1) - 2 * n * a ** n + n * a ** (n - 1) + (n + 1) * a - n) / ((a - 1) ** 2)
    if s == 0:
        return (n * (n - 1) / 2) * (a ** n) * mp.log(a) - 2 * n * (a ** (n - 1)) + 2 * (a ** n - 1) / (a - 1)
    term1 = (a ** (n - s)) * (n - (1 - a ** (-n * s)) / (1 - a ** (-s)))
    term2 = s * (s - 2) * (n * (a ** (n - 1)) - (a ** n - 1) / (a - 1))
    return (term1 + term2) / (s * (1 - s))


# ==============================================================================
# Weierstrass Elliptic Engine (Jacobi theta series at 40 dps)
# ==============================================================================
class EllipticLattice:
    def __init__(self, tau, omega1=mp.mpf(1)):
        self.tau = mp.mpc(tau)
        self.omega1 = mp.mpf(omega1)
        self.q_jac = mp.exp(mp.j * mp.pi * self.tau)
        self.q_tau = self.q_jac ** 2
        z0 = mp.mpf(0)
        t1p = mp.jtheta(1, z0, self.q_jac, 1)
        t1ppp = mp.jtheta(1, z0, self.q_jac, 3)
        self.eta1 = mp.re(-(mp.pi ** 2 / (12 * self.omega1)) * (t1ppp / t1p))
        self.e1 = self.wp(self.omega1)
        u = mp.mpf("1.3") * self.omega1
        for _ in range(30):
            f = self.zeta(u)
            df = -self.wp(u)
            du = -f / df
            u += du
            if abs(du) < mp.mpf("1e-37"):
                break
        self.u_zeta = u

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

    def zeta_inv(self, target):
        lo, hi = mp.mpf("1e-15"), 2 * self.omega1 - mp.mpf("1e-15")
        if target > 3 / self.omega1:
            u = 1 / target
        elif target < -3 / self.omega1:
            u = 2 * self.omega1 + 1 / (target - 2 * self.eta1)
        else:
            u = self.u_zeta
        for _ in range(45):
            f = self.zeta(u) - target
            if abs(f) < mp.mpf("1e-37"):
                break
            df = -self.wp(u)
            unew = u - f / df
            if unew <= lo or unew >= hi:
                if f > 0: lo = u
                else: hi = u
                u = (lo + hi) / 2
            else:
                if f > 0: lo = max(lo, u)
                else: hi = min(hi, u)
                u = unew
        return u

    def X(self, u):
        return mp.exp(-self.zeta(u))

    def X_inv(self, Xval):
        return self.zeta_inv(-mp.log(Xval))

    def phi_ell_prime(self, s, q, u):
        w = self.wp(u)
        if s == 0:
            return w ** q
        return ((1 - q) + q * (w ** s)) ** (1 / s)

    def phi_ell_can(self, s, q, u):
        if q == 0:
            return u
        if q == 1:
            return -self.zeta(u)
        if s == 1:
            return (1 - q) * u - q * self.zeta(u)
        c0 = (1 - q) * self.omega1 - q * self.eta1
        return c0 + gl_quad(lambda t: self.phi_ell_prime(s, q, t), self.omega1, u)

    def phi_ell_can_inv(self, s, q, val, guess=None):
        if q == 0:
            return val
        if q == 1:
            return self.zeta_inv(-val)
        lo, hi = mp.mpf("1e-12"), 2 * self.omega1 - mp.mpf("1e-12")
        u = self.omega1 if guess is None else guess
        for _ in range(45):
            f = self.phi_ell_can(s, q, u) - val
            if abs(f) < mp.mpf("1e-36"):
                break
            df = self.phi_ell_prime(s, q, u)
            unew = u - f / df
            if unew <= lo or unew >= hi:
                if f < 0: lo = u
                else: hi = u
                u = (lo + hi) / 2
            else:
                if f < 0: lo = max(lo, u)
                else: hi = min(hi, u)
                u = unew
        return u

    def A_ell(self, s, q, a, b):
        if q == 0:
            return a + b
        if q == 1:
            return self.zeta_inv(self.zeta(a) + self.zeta(b))
        val = self.phi_ell_can(s, q, a) + self.phi_ell_can(s, q, b)
        return self.phi_ell_can_inv(s, q, val, guess=self.omega1)

    def M_Xi(self, s, q, a, b):
        return self.X_inv(M_rat(s, q, self.X(a), self.X(b)))


# ==============================================================================
# GROUP 1: Part I — Bijection, Fixed-Phase Embedding & Lossy Boundary Audit
# ==============================================================================
print("\n=== GROUP 1: Part I — (n, q) <-> r Bijection, Fixed-Phase Embedding & Lossy Audit ===")

q0 = mp.mpf("0.5")
for n in [-2, -1, 0, 1, 2, 3, 4]:
    r_n = n + q0
    n_rec = int(mp.floor(r_n))
    q_rec = r_n - n_rec
    assert n_rec == n and abs(q_rec - q0) == 0
check("I.1 Exact bijection (n, q) <-> r = n + q on n in [-2..4]", True, "floor(n+q0)=n, {n+q0}=q0 exact")

L_i2 = EllipticLattice(mp.j, omega1=mp.mpf(2))
def phi_ctr_i2(u):
    return mp.mpf("0.5") * (u - L_i2.omega1) - mp.mpf("0.5") * (L_i2.zeta(u) - L_i2.eta1)
def phi_ctr_i2_inv(w):
    lo, hi = mp.mpf("1e-12"), 2 * L_i2.omega1 - mp.mpf("1e-12")
    u = L_i2.omega1
    for _ in range(45):
        f = phi_ctr_i2(u) - w
        if abs(f) < mp.mpf("1e-37"):
            break
        df = mp.mpf("0.5") * (1 + L_i2.wp(u))
        unew = u - f / df
        if unew <= lo or unew >= hi:
            if f < 0: lo = u
            else: hi = u
            u = (lo + hi) / 2
        else:
            if f < 0: lo = max(lo, u)
            else: hi = min(hi, u)
            u = unew
    return u

a_bnd = mp.mpf("2.5")
phi_a_bnd = phi_ctr_i2(a_bnd)
L0 = lambda y: phi_ctr_i2_inv(y * phi_a_bnd)
p0 = mp.mpf("3.3")
for _ in range(25):
    p0 = p0 - (L0(p0) - p0) / (phi_a_bnd / (mp.mpf("0.5") * (1 + L_i2.wp(p0))) - 1)
L0_2 = L0(mp.mpf(2))
L1_2 = L0(L0(mp.mpf(1)))
check("I.2 Fixed-phase embedding r_n = n + 0.5 reproduces elliptic bounded tower (a=2.5, omega1=2)",
      abs(L0_2 - mp.mpf("2.9330702")) < 1e-6 and L0_2 < L1_2 < p0 < 4,
      f"L0(2)={mp.nstr(L0_2, 8)}, L1(2)={mp.nstr(L1_2, 8)}, p0={mp.nstr(p0, 8)} < 2*omega1=4")

q_test = mp.mpf("0.5")
a_t, b_t = mp.mpf("2.0"), mp.mpf("3.0")
val_strip01 = H_rat(1, q_test, a_t, b_t)
val_ben_int = phi_rat_inv(1, q_test, E_inv(E_sqrt2(phi_rat_can(1, q_test, a_t)) + E_sqrt2(phi_rat_can(1, q_test, b_t))))
diff_lossy = abs(val_strip01 - val_ben_int)
check("I.3 Lossy boundary: transported Bennett (q=0.5, nu=0) != collapsed Strip 0->1 (r=0.5)",
      diff_lossy > mp.mpf("0.1"),
      f"Strip01={mp.nstr(val_strip01, 10)}, BenInt={mp.nstr(val_ben_int, 10)}, |diff|={mp.nstr(diff_lossy, 6)}")


# ==============================================================================
# GROUP 2: Part II — Rational 5D Ladder: C^0 Gluing, Exact r=1 & r=3 Tangents
# ==============================================================================
print("\n=== GROUP 2: Part II — Global C^0 Gluing, r=1 & r=3 Exact Tangents & SymPy Proofs ===")

s_sym, q_sym, a_sym, b_sym, x_sym = sp.symbols("s q a b x", positive=True)
u_s_expr = -1 + sp.log(x_sym) / s_sym - (x_sym ** s_sym - 1) / (s_sym ** 2)
v_s_expr = -1 - (x_sym - 1) / s_sym + (x_sym ** (1 - s_sym) - 1) / (s_sym * (1 - s_sym))

R1_from_v = sp.simplify(v_s_expr.subs(x_sym, a_sym) + v_s_expr.subs(x_sym, b_sym) - v_s_expr.subs(x_sym, a_sym + b_sym))
R1_closed = (a_sym ** (1 - s_sym) + b_sym ** (1 - s_sym) - (a_sym + b_sym) ** (1 - s_sym) + s_sym * (s_sym - 2)) / (s_sym * (1 - s_sym))
check("II.1 SymPy exact identity R_s^{(1)} = v_s(a)+v_s(b)-v_s(a+b)",
      sp.simplify(R1_from_v - R1_closed) == 0, "exact symbolic zero")

L3_from_u = sp.simplify((a_sym ** b_sym) * (b_sym * u_s_expr.subs(x_sym, a_sym) - u_s_expr.subs(x_sym, a_sym ** b_sym)))
L3_closed = (a_sym ** b_sym / (s_sym ** 2)) * (a_sym ** (b_sym * s_sym) - b_sym * a_sym ** s_sym + (b_sym - 1) * (1 - s_sym ** 2))
check("II.2 SymPy exact identity L_s^{(3)} = a^b(b u_s(a) - u_s(a^b))",
      sp.simplify(L3_from_u - L3_closed) == 0, "exact symbolic zero")

L3_at_1 = sp.simplify(L3_closed.subs(a_sym, 1))
check("II.3 SymPy exact Left-Identity Obstruction L_s^{(3)}(1, b) = -(b - 1) (s-independent!)",
      sp.simplify(L3_at_1 + (b_sym - 1)) == 0, f"L_s^(3)(1,b) = {L3_at_1}")

R2_sym = (a_sym ** (1 - s_sym) * b_sym * (1 - b_sym ** (-s_sym)) + s_sym * (s_sym - 2) * (b_sym - 1)) / (s_sym * (1 - s_sym))
sym_ok = True
for n_val in (2, 3, 4):
    rec_sum = sum(a_sym ** (n_val - 1 - k) * R2_sym.subs(b_sym, a_sym ** k) for k in range(n_val))
    closed_n = ((a_sym ** (n_val - s_sym)) * (n_val - (1 - a_sym ** (-n_val * s_sym)) / (1 - a_sym ** (-s_sym)))
                + s_sym * (s_sym - 2) * (n_val * a_sym ** (n_val - 1) - (a_sym ** n_val - 1) / (a_sym - 1))) / (s_sym * (1 - s_sym))
    if sp.simplify(sp.together(rec_sum - closed_n)) != 0:
        sym_ok = False
check("II.4 SymPy exact closed-form sum R_s^{(3)}(a, n) for n = 2, 3, 4", sym_ok, "all 3 exact symbolic zero")

# Global C^0 multi-rung gluing across r in {-1, 0, 1, 2, 3, 4} for s in {1, 0, -1}
eps_c0 = mp.mpf("1e-28")
max_c0_err = mp.mpf(0)
for s_val in (mp.mpf(1), mp.mpf(0), mp.mpf(-1)):
    for r_rung in (0, 1, 2, 3):
        vl = H_rat(s_val, r_rung - eps_c0, mp.mpf(2), mp.mpf(3))
        vr = H_rat(s_val, r_rung + eps_c0, mp.mpf(2), mp.mpf(3))
        err = abs(vl - vr)
        if err > max_c0_err:
            max_c0_err = err
    assert abs(H_rat(s_val, 0, mp.mpf(2), mp.mpf(3)) - E_inv(E_sqrt2(mp.mpf(2)) + E_sqrt2(mp.mpf(3)))) < mp.mpf("1e-36")
    assert abs(H_rat(s_val, 1, mp.mpf(2), mp.mpf(3)) - 5) < mp.mpf("1e-36")
    assert abs(H_rat(s_val, 2, mp.mpf(2), mp.mpf(3)) - 6) < mp.mpf("1e-36")
    assert abs(H_rat(s_val, 3, mp.mpf(2), mp.mpf(3)) - 8) < mp.mpf("1e-36")
    assert abs(H_rat(s_val, 4, mp.mpf(2), mp.mpf(3)) - 16) < mp.mpf("1e-36")
check("II.5 Global C^0 multi-rung gluing across r in [-1, 4] for s in {1, 0, -1} at (2, 3)",
      max_c0_err < mp.mpf("1e-25"), f"max jump at eps=1e-28: {mp.nstr(max_c0_err, 4)}")

# 2nd-order one-sided FD at h = 1e-12 (at 40 dps -> accuracy ~ 1e-23!)
h_fd = mp.mpf("1e-12")
def fd_right(fn, r0):
    return (-3 * fn(r0) + 4 * fn(r0 + h_fd) - fn(r0 + 2 * h_fd)) / (2 * h_fd)
def fd_left(fn, r0):
    return (3 * fn(r0) - 4 * fn(r0 - h_fd) + fn(r0 - 2 * h_fd)) / (2 * h_fd)

max_t1_err = mp.mpf(0)
max_t3_err = mp.mpf(0)
print("  --- Tangent Table at (a, b) = (2, 3) ---")
for s_val in (mp.mpf(2), mp.mpf(1), mp.mpf("0.5"), mp.mpf(0), mp.mpf("-0.5"), mp.mpf(-1)):
    fn = lambda r: H_rat(s_val, r, mp.mpf(2), mp.mpf(3))
    l1_ex, r1_ex = L1_exact(s_val, mp.mpf(2), mp.mpf(3)), R1_exact(s_val, mp.mpf(2), mp.mpf(3))
    l3_ex, r3_ex = L3_exact(s_val, mp.mpf(2), mp.mpf(3)), R3_exact(s_val, mp.mpf(2), 3)
    l1_fd, r1_fd = fd_left(fn, mp.mpf(1)), fd_right(fn, mp.mpf(1))
    l3_fd, r3_fd = fd_left(fn, mp.mpf(3)), fd_right(fn, mp.mpf(3))
    e1 = max(abs(l1_ex - l1_fd), abs(r1_ex - r1_fd))
    e3 = max(abs(l3_ex - l3_fd), abs(r3_ex - r3_fd))
    max_t1_err = max(max_t1_err, e1)
    max_t3_err = max(max_t3_err, e3)
    print(f"  s={mp.nstr(s_val,4):>5}: L1={mp.nstr(l1_ex,12):>15} R1={mp.nstr(r1_ex,12):>15} (err {mp.nstr(e1,2)}) | "
          f"L3={mp.nstr(l3_ex,12):>15} R3={mp.nstr(r3_ex,12):>15} (err {mp.nstr(e3,2)})")

check("II.6 Exact r=1 tangents L_s^{(1)}, R_s^{(1)} vs 2nd-order FD across 6 slices",
      max_t1_err < mp.mpf("1e-18"), f"max err={mp.nstr(max_t1_err, 4)}")
check("II.7 Exact r=3 tangents L_s^{(3)}, R_s^{(3)} vs 2nd-order FD across 6 slices",
      max_t3_err < mp.mpf("1e-17"), f"max err={mp.nstr(max_t3_err, 4)}")

err_22 = max(abs(L1_exact(1, mp.mpf(2), mp.mpf(2))), abs(R1_exact(1, mp.mpf(2), mp.mpf(2))),
             abs(L2_exact(1, mp.mpf(2), mp.mpf(2))), abs(R2_exact(1, mp.mpf(2), mp.mpf(2))),
             abs(L3_exact(1, mp.mpf(2), mp.mpf(2))), abs(R3_exact(1, mp.mpf(2), 2)))
check("II.8 Global stationarity at (2, 2) for s=1 across r=1, 2, 3",
      err_22 < mp.mpf("1e-38"), f"max |tangent|={mp.nstr(err_22, 3)}")

check("II.9 Exact s=1 values at (2,3): L_1^{(3)}=16, R_1^{(3)}=ln(2)",
      abs(L3_exact(1, mp.mpf(2), mp.mpf(3)) - 16) < mp.mpf("1e-38") and
      abs(R3_exact(1, mp.mpf(2), 3) - mp.log(2)) < mp.mpf("1e-38"),
      f"L3={mp.nstr(L3_exact(1, mp.mpf(2), mp.mpf(3)), 12)}, R3={mp.nstr(R3_exact(1, mp.mpf(2), 3), 18)}")

r3_24_ex = R3_exact(1, mp.mpf(2), 4)
r3_24_fd = fd_right(lambda r: H_rat(1, r, mp.mpf(2), 4), mp.mpf(3))
check("II.10 Exact R_1^{(3)}(2, 4) = 6*ln(2) vs FD",
      abs(r3_24_ex - 6 * mp.log(2)) < mp.mpf("1e-38") and abs(r3_24_ex - r3_24_fd) < mp.mpf("1e-20"),
      f"R3(2,4)=6*ln(2)={mp.nstr(r3_24_ex, 18)}, err={mp.nstr(abs(r3_24_ex - r3_24_fd), 3)}")

s1_star = mp.findroot(lambda s: L1_exact(s, mp.mpf(2), mp.mpf(3)) - R1_exact(s, mp.mpf(2), mp.mpf(3)), mp.mpf("0.55"))
s2_star = mp.findroot(lambda s: L2_exact(s, mp.mpf(2), mp.mpf(3)) - R2_exact(s, mp.mpf(2), mp.mpf(3)), mp.mpf("0.49"))
s3_star = mp.findroot(lambda s: L3_exact(s, mp.mpf(2), mp.mpf(3)) - R3_exact(s, mp.mpf(2), 3), mp.mpf("0.51"))
check("II.11 Pointwise C^1-closing slices at (2, 3) across r = 1, 2, 3",
      abs(L1_exact(s1_star, mp.mpf(2), mp.mpf(3)) - R1_exact(s1_star, mp.mpf(2), mp.mpf(3))) < mp.mpf("1e-34") and
      abs(L2_exact(s2_star, mp.mpf(2), mp.mpf(3)) - R2_exact(s2_star, mp.mpf(2), mp.mpf(3))) < mp.mpf("1e-34") and
      abs(L3_exact(s3_star, mp.mpf(2), mp.mpf(3)) - R3_exact(s3_star, mp.mpf(2), 3)) < mp.mpf("1e-34"),
      f"s*^(1)={mp.nstr(s1_star, 16)}, s*^(2)={mp.nstr(s2_star, 16)}, s*^(3)={mp.nstr(s3_star, 16)}")

a_nm = mp.mpf("1.824")
a_nm_lo = (1 + mp.sqrt(7)) / 2
a_nm_hi = mp.exp(mp.lambertw(mp.log(3)))
t_nm_0 = H_rat(1, mp.mpf("3"), a_nm, 3)
t_nm_mid = H_rat(1, mp.mpf("3.05"), a_nm, 3)
t_nm_1 = H_rat(1, mp.mpf("4"), a_nm, 3)
check("II.12 Non-monotonicity of q -> T_{1,q}(a, 3) in ((1+sqrt(7))/2, e^{W(ln 3)})",
      a_nm_lo < a_nm < a_nm_hi and t_nm_mid > t_nm_0 > t_nm_1,
      f"window=({mp.nstr(a_nm_lo, 9)}, {mp.nstr(a_nm_hi, 9)}), T(0)={mp.nstr(t_nm_0, 9)}, T(0.05)={mp.nstr(t_nm_mid, 9)}, T(1)={mp.nstr(t_nm_1, 9)}")

def kappa_rat_can(s, q):
    base = (1 - q) ** (1 / s)
    p = 1 / (s - 1)
    def integrand(y):
        v = y ** p
        return ((((1 - q) + q * (v ** s)) ** (1 / s) - base) / (v * v)) * p * (y ** (p - 1))
    return (1 - q) - base + gl_quad(integrand, mp.mpf(0), mp.mpf(1))

s_crit_half = mp.findroot(lambda s: kappa_rat_can(s, mp.mpf("0.5")), mp.mpf("2.26"))
k_at_2 = kappa_rat_can(mp.mpf(2), mp.mpf("0.5"))
k_at_2_exact = mp.sqrt(mp.mpf("0.5")) * mp.asinh(mp.mpf(1)) - mp.mpf("0.5")
k_at_4 = kappa_rat_can(mp.mpf(4), mp.mpf("0.5"))
check("II.13 Rational Strip-3 large-s fold-to-infinity transition kappa_{s,0.5}^{can} = 0",
      abs(k_at_2 - k_at_2_exact) < mp.mpf("1e-34") and k_at_2 > 0 and k_at_4 < 0 and abs(kappa_rat_can(s_crit_half, mp.mpf("0.5"))) < mp.mpf("1e-32"),
      f"kappa(2,0.5)={mp.nstr(k_at_2, 12)} > 0, s_crit(0.5)={mp.nstr(s_crit_half, 16)}, kappa(4,0.5)={mp.nstr(k_at_4, 12)} < 0")


# ==============================================================================
# GROUP 3: Part III.1 — Complete Elliptic 5D Ladder (r in [0, 4]) & Whitney Cusp
# ==============================================================================
print("\n=== GROUP 3: Part III.1 — Complete Xi-Glued Elliptic 5D Ladder & Whitney Cusp Dichotomy ===")

L_2i = EllipticLattice(2 * mp.j, omega1=mp.mpf(1))
a_e, b_e = mp.mpf("0.6"), mp.mpf("0.8")
h_e = mp.mpf("0.5")

def H_ell_Xi(s, r, a, b):
    r = mp.mpf(r)
    if r <= 1:
        q = r
        Ea, Eb = mp.exp(a / h_e), mp.exp(b / h_e)
        return h_e * mp.log(A_rat(s, q, Ea, Eb))
    elif r <= 2:
        q = r - 1
        return L_2i.A_ell(s, q, a, b)
    elif r <= 3:
        q = r - 2
        return L_2i.M_Xi(s, q, a, b)
    else:
        q = r - 3
        n_int = int(round(float(L_2i.X(b))))
        return L_2i.X_inv(T_rat_int(s, q, L_2i.X(a), n_int))

b_e3 = L_2i.X_inv(mp.mpf(3))
a_e2 = L_2i.X_inv(mp.mpf(2))
max_ell_c0 = mp.mpf(0)
for s_val in (mp.mpf(1), mp.mpf(0), mp.mpf(-1)):
    e1 = abs(H_ell_Xi(s_val, 1 - mp.mpf("1e-26"), a_e, b_e) - H_ell_Xi(s_val, 1 + mp.mpf("1e-26"), a_e, b_e))
    e2 = abs(H_ell_Xi(s_val, 2 - mp.mpf("1e-26"), a_e, b_e) - H_ell_Xi(s_val, 2 + mp.mpf("1e-26"), a_e, b_e))
    e3 = abs(H_ell_Xi(s_val, 3 - mp.mpf("1e-26"), a_e2, b_e3) - H_ell_Xi(s_val, 3 + mp.mpf("1e-26"), a_e2, b_e3))
    max_ell_c0 = max(max_ell_c0, e1, e2, e3)
check("III.1 Xi-glued elliptic 5D ladder C^0 gluing across r = 1, 2, 3 for s in {1, 0, -1}",
      max_ell_c0 < mp.mpf("1e-24"), f"max jump at eps=1e-26: {mp.nstr(max_ell_c0, 4)}")

conj_err = abs(L_2i.X(L_2i.M_Xi(1, mp.mpf("0.4"), a_e2, b_e3)) - M_rat(1, mp.mpf("0.4"), mp.mpf(2), mp.mpf(3)))
check("III.2 Exact X_tau conjugacy on Xi-glued Strip 2/3 (proving [NULL] for Whitney cusp on Xi-glued Strip 3)",
      conj_err < mp.mpf("1e-37"), f"err={mp.nstr(conj_err, 3)}")

L_i1 = EllipticLattice(mp.j, omega1=mp.mpf(1))
r_cusp = mp.mpf("3.5")
q_c = r_cusp - 3
C_cusp_5d = L_i1.omega1 * L_i1.phi_ell_prime(1, q_c, L_i1.omega1)
C_sup = mp.mpf("1.5") * C_cusp_5d
def phi_C_i1(u):
    return q_c * (L_i1.eta1 - L_i1.zeta(u)) + (1 - q_c) * (u - L_i1.omega1) + C_sup
def g_C_i1(x):
    return phi_C_i1(x) - x * L_i1.phi_ell_prime(1, q_c, x)
x_fold_m = mp.findroot(g_C_i1, mp.mpf("0.52"))
x_fold_p = mp.findroot(g_C_i1, mp.mpf("1.37"))
check("III.3 Native collapsed 5D Strip 3->4 (r=3.5) retains Whitney cusp & double-fold bistability",
      0 < x_fold_m < L_i1.omega1 < x_fold_p < 2 * L_i1.omega1 and
      abs(g_C_i1(L_i1.omega1) - (C_sup - C_cusp_5d)) < mp.mpf("1e-37"),
      f"C_cusp(1,3.5)={mp.nstr(C_cusp_5d, 12)}, folds x*-={mp.nstr(x_fold_m, 12)}, x*+={mp.nstr(x_fold_p, 12)}")


# ==============================================================================
# GROUP 4: Part III.2 — Cleanups 1–4
# ==============================================================================
print("\n=== GROUP 4: Part III.2 — Cleanups 1–4 (Contact, Volume Curve, Homothety, C^k Clocks) ===")

w1, w2, w3 = sp.symbols("w1 w2 w3", positive=True)
def As_sym(w):
    Z = (1 - q_sym) + q_sym * w ** s_sym
    return (q_sym * w ** s_sym * sp.log(w) / (s_sym * Z) - sp.log(Z) / (s_sym ** 2))
def Aq_sym(w):
    Z = (1 - q_sym) + q_sym * w ** s_sym
    return (w ** s_sym - 1) / (s_sym * Z)
J_mat = sp.Matrix([[1, 1, 1],
                   [As_sym(w1), As_sym(w2), As_sym(w3)],
                   [Aq_sym(w1), Aq_sym(w2), Aq_sym(w3)]])
J_det = J_mat.det()
lim_q0 = sp.limit(J_det.subs({s_sym: 1, w1: 2, w2: 3, w3: 5}), q_sym, 0)
lim_q1 = sp.limit(J_det.subs({s_sym: 1, w1: 2, w2: 3, w3: 5}), q_sym, 1)
val_mid = float(J_det.subs({s_sym: 1, q_sym: sp.Rational(1, 2), w1: 2, w2: 3, w3: 5}))
check("IV.1 Cleanup 1: 5D contact determinant J != 0 in strip interior & vanishes at r in Z (Martinet walls)",
      lim_q0 == 0 and lim_q1 == 0 and abs(val_mid) > 1e-3,
      f"J(q=0.5)={val_mid:.6f}, lim_q->0={lim_q0}, lim_q->1={lim_q1}")

# Cleanup 2A: Exact multi-rung rank integral int_0^3 H_1(r; 2, 3) dr (4 subintervals/strip -> >30 digits!)
def composite_gl(fn, a, b, panels):
    h = (b - a) / panels
    return sum(gl_quad(fn, a + k * h, a + (k + 1) * h) for k in range(panels))

f_23 = lambda r: H_rat(1, r, mp.mpf(2), mp.mpf(3))
I_01 = composite_gl(f_23, mp.mpf(0), mp.mpf(1), 4)
I_12 = composite_gl(f_23, mp.mpf(1), mp.mpf(2), 4)
I_23 = composite_gl(f_23, mp.mpf(2), mp.mpf(3), 4)
I_03 = I_01 + I_12 + I_23
I_03_chk = (composite_gl(f_23, mp.mpf(0), mp.mpf(1), 8) +
            composite_gl(f_23, mp.mpf(1), mp.mpf(2), 8) +
            composite_gl(f_23, mp.mpf(2), mp.mpf(3), 8))
check("IV.2 Cleanup 2A: Multi-rung rank integral int_0^3 H_1(r; 2, 3) dr to 30+ digits",
      abs(I_03 - I_03_chk) < mp.mpf("1e-30"),
      f"I[0,1]={mp.nstr(I_01, 20)}, I[1,2]={mp.nstr(I_12, 20)}, I[2,3]={mp.nstr(I_23, 20)}, I[0,3]={mp.nstr(I_03, 25)} (err {mp.nstr(abs(I_03-I_03_chk), 2)})")

# Cleanup 2B: Unit-square volume curve V(1, r) and ALL 6 one-sided slopes
# Use a = u^4, b = v^4 with 24-pt GL (and mp.quad for V(3) check)
def unit_sq_vol(r, p_pow=4):
    r = mp.mpf(r)
    tot = mp.mpf(0)
    us = [(x + 1) / 2 for x in GL24_X]
    ws = [w / 2 for w in GL24_W]
    for u, wu in zip(us, ws):
        a = u ** p_pow
        ja = p_pow * (u ** (p_pow - 1)) * wu
        for v, wv in zip(us, ws):
            b = v ** p_pow
            jb = p_pow * (v ** (p_pow - 1)) * wv
            tot += ja * jb * H_rat(1, r, a, b)
    return tot

V0 = unit_sq_vol(0, p_pow=2)
V1 = unit_sq_vol(1, p_pow=2)
V2 = unit_sq_vol(2, p_pow=2)
# Exact V(3) = int_0^1 (a - 1)/ln(a) da = ln(2) verified via tanh-sinh quadrature
V3_1d = mp.quad(lambda a: (a - 1) / mp.log(a), [0, 1])
V3_2d = unit_sq_vol(3, p_pow=4)
check("IV.3 Cleanup 2B: Unit-square volumes V(1, 1)=1, V(1, 2)=1/4, V(1, 3)=ln(2)",
      abs(V1 - 1) < mp.mpf("1e-35") and abs(V2 - mp.mpf("0.25")) < mp.mpf("1e-35") and
      abs(V3_1d - mp.log(2)) < mp.mpf("1e-35") and abs(V3_2d - mp.log(2)) < mp.mpf("1e-12"),
      f"V(0)={mp.nstr(V0, 18)}, V(1)=1, V(2)=1/4, V(3)=ln(2) (1D err {mp.nstr(abs(V3_1d-mp.log(2)), 2)}, 2D err {mp.nstr(abs(V3_2d-mp.log(2)), 2)})")

# SymPy exact verification of closed-form slopes V'(1, 1+), V'(1, 2-), V'(1, 2+), V'(1, 3-)
sym_1p = sp.integrate(sp.integrate(sp.log(a_sym * b_sym / (a_sym + b_sym)), (a_sym, 0, 1)), (b_sym, 0, 1))
sym_2m = sp.integrate(sp.integrate(a_sym * b_sym * (a_sym * b_sym - a_sym - b_sym), (a_sym, 0, 1)), (b_sym, 0, 1))
sym_2p = sp.integrate(sp.integrate((b_sym - 1) * sp.log(a_sym) - sp.log(b_sym), (a_sym, 0, 1)), (b_sym, 0, 1))
sym_3m = sp.Rational(1, 2) * sp.log(3) - sp.integrate(b_sym / (b_sym + 2), (b_sym, 0, 1))
check("IV.4a SymPy exact unit-square volume slopes V'(1, 1+)=-1/2-2ln2, V'(1, 2-)=-2/9, V'(1, 2+)=3/2, V'(1, 3-)=5/2 ln3 - 2 ln2 - 1",
      sp.simplify(sym_1p - (-sp.Rational(1, 2) - 2 * sp.log(2))) == 0 and
      sp.simplify(sym_2m - (-sp.Rational(2, 9))) == 0 and
      sp.simplify(sym_2p - sp.Rational(3, 2)) == 0 and
      sp.simplify(sym_3m - (sp.Rational(5, 2) * sp.log(3) - 2 * sp.log(2) - 1)) == 0,
      "all 4 exact symbolic identities verified")

Vp_0p_exact = gl_quad(lambda a: gl_quad(lambda b: (H_STAR / (E_sqrt2(a) + E_sqrt2(b))) * mp.log(E_sqrt2(a) * E_sqrt2(b) / (E_sqrt2(a) + E_sqrt2(b))), mp.mpf(0), mp.mpf(1)), mp.mpf(0), mp.mpf(1))
Vp_1m_exact = (H_STAR ** 2) * (SQRT2 - 1) * (H_STAR * (SQRT2 - 1) - 2)
Vp_1p_exact = -mp.mpf("0.5") - 2 * mp.log(2)
Vp_2m_exact = -mp.mpf(2) / 9
Vp_2p_exact = mp.mpf(3) / 2
Vp_3m_exact = mp.mpf(5) / 2 * mp.log(3) - 2 * mp.log(2) - 1

dv = mp.mpf("1e-5")
Vp_0p_fd = (unit_sq_vol(dv, p_pow=2) - V0) / dv
Vp_1m_fd = (V1 - unit_sq_vol(1 - dv, p_pow=2)) / dv
Vp_2m_fd = (V2 - unit_sq_vol(2 - dv, p_pow=3)) / dv
Vp_3m_fd = (V3_2d - unit_sq_vol(3 - dv, p_pow=4)) / dv

q_b1, q_b2 = mp.mpf("2e-4"), mp.mpf("1e-4")
Vp_1p_fd1 = (unit_sq_vol(1 + q_b1, p_pow=5) - 1) / q_b1
Vp_1p_fd2 = (unit_sq_vol(1 + q_b2, p_pow=5) - 1) / q_b2
Vp_1p_rich = 2 * Vp_1p_fd2 - Vp_1p_fd1

# At r = 2+, hyperbolic corner {ab <= q ln(1/q)} yields exact non-analytic deficit ~ c * q * (ln(1/q))^3!
# Check clean monotone convergence to 3/2 across q = 1e-4, 1e-5, 1e-6 with stretched grid (p_pow = 6):
Vp_2p_q4 = (unit_sq_vol(2 + mp.mpf("1e-4"), p_pow=6) - mp.mpf("0.25")) / mp.mpf("1e-4")
Vp_2p_q5 = (unit_sq_vol(2 + mp.mpf("1e-5"), p_pow=6) - mp.mpf("0.25")) / mp.mpf("1e-5")
Vp_2p_q6 = (unit_sq_vol(2 + mp.mpf("1e-6"), p_pow=6) - mp.mpf("0.25")) / mp.mpf("1e-6")
c4 = (Vp_2p_exact - Vp_2p_q4) / (mp.mpf("1e-4") * mp.log(mp.mpf("1e4")) ** 3)
c5 = (Vp_2p_exact - Vp_2p_q5) / (mp.mpf("1e-5") * mp.log(mp.mpf("1e5")) ** 3)
c6 = (Vp_2p_exact - Vp_2p_q6) / (mp.mpf("1e-6") * mp.log(mp.mpf("1e6")) ** 3)

print("  --- Unit-Square Volume V(1, r) One-Sided Slopes ---")
slope_ok = True
for lbl, ex, fd, tol in [
    ("0+", Vp_0p_exact, Vp_0p_fd, mp.mpf("1e-4")),
    ("1-", Vp_1m_exact, Vp_1m_fd, mp.mpf("1e-4")),
    ("1+", Vp_1p_exact, Vp_1p_rich, mp.mpf("2e-4")),
    ("2-", Vp_2m_exact, Vp_2m_fd, mp.mpf("1e-4")),
    ("2+", Vp_2p_exact, Vp_2p_q6, mp.mpf("1e-3")),
    ("3-", Vp_3m_exact, Vp_3m_fd, mp.mpf("1e-4")),
]:
    err = abs(ex - fd)
    print(f"  r={lbl}: exact={mp.nstr(ex, 14):>17}, FD={mp.nstr(fd, 14):>17}, |diff|={mp.nstr(err, 3)}")
    if err > tol:
        slope_ok = False
check("IV.4b Cleanup 2B: All 6 one-sided slopes V'(1, 0+, 1-, 1+, 2-, 2+, 3-) + non-analytic q*(ln(1/q))^3 law at 2+",
      slope_ok and abs(c5 - c4) < mp.mpf("0.02") and abs(c6 - c5) < mp.mpf("0.02"),
      f"2+ q*(ln(1/q))^3 coeff: c(1e-4)={mp.nstr(c4,5)}, c(1e-5)={mp.nstr(c5,5)}, c(1e-6)={mp.nstr(c6,5)}")

# Cleanup 3: Periodic Homothety-Sawtooth Flow
max_hom_err = mp.mpf(0)
u_test_h = mp.mpf("0.7")
for s_val in (mp.mpf(1), mp.mpf(2), mp.mpf(-1)):
    for r_val in (mp.mpf("1.3"), mp.mpf("2.3"), mp.mpf("3.3")):
        q_frac = r_val - mp.floor(r_val)
        mu = (q_frac / (1 - q_frac)) ** (1 / (2 * s_val))
        om1_tilde = L_2i.omega1 / mu
        L_tilde = EllipticLattice(L_2i.tau, omega1=om1_tilde)
        lhs = L_2i.phi_ell_prime(s_val, q_frac, u_test_h)
        kappa = (2 * (1 - q_frac)) ** (1 / s_val)
        rhs = kappa * L_tilde.phi_ell_prime(s_val, mp.mpf("0.5"), u_test_h / mu)
        max_hom_err = max(max_hom_err, abs(lhs - rhs))
check("IV.5 Cleanup 3: Periodic homothety-sawtooth gauging omega1_tilde(r) = ((1-{r})/{r})^{1/(2s)} omega1",
      max_hom_err < mp.mpf("1e-36"), f"max err across s in {{1,2,-1}}, r in {{1.3,2.3,3.3}}: {mp.nstr(max_hom_err, 3)}")

# Cleanup 4: Smooth C^infty-Clock Reparametrization (k=2 sin^2 and k=3 quintic smoothstep)
def sigma_k2(t):
    return mp.sin(mp.pi * t / 2) ** 2

def sigma_k3(t):
    return 10 * (t ** 3) - 15 * (t ** 4) + 6 * (t ** 5)

def H_clock(sigma, s, r, a, b):
    n = mp.floor(r)
    t = r - n
    return H_rat(s, n + sigma(t), a, b)

hc = mp.mpf("1e-8")
max_k2_c1 = mp.mpf(0)
max_k2_d2 = mp.mpf(0)
for m, L_m, R_m in [
    (1, L1_exact(1, mp.mpf(2), mp.mpf(3)), R1_exact(1, mp.mpf(2), mp.mpf(3))),
    (2, L2_exact(1, mp.mpf(2), mp.mpf(3)), R2_exact(1, mp.mpf(2), mp.mpf(3))),
    (3, L3_exact(1, mp.mpf(2), mp.mpf(3)), R3_exact(1, mp.mpf(2), 3)),
]:
    f0 = H_clock(sigma_k2, 1, mp.mpf(m), mp.mpf(2), mp.mpf(3))
    fp1 = H_clock(sigma_k2, 1, mp.mpf(m) + hc, mp.mpf(2), mp.mpf(3))
    fm1 = H_clock(sigma_k2, 1, mp.mpf(m) - hc, mp.mpf(2), mp.mpf(3))
    d1_l = (f0 - fm1) / hc
    d1_r = (fp1 - f0) / hc
    max_k2_c1 = max(max_k2_c1, abs(d1_l), abs(d1_r))
    d2_l = 2 * (fm1 - f0) / (hc * hc)
    d2_r = 2 * (fp1 - f0) / (hc * hc)
    pred_l = -(mp.pi ** 2 / 2) * L_m
    pred_r = +(mp.pi ** 2 / 2) * R_m
    max_k2_d2 = max(max_k2_d2, abs(d2_l - pred_l), abs(d2_r - pred_r))
check("IV.6 Cleanup 4 (k=2 clock sin^2(pi*t/2)): C^1 zero-tangent & exact C^2 jump -(pi^2/2)L vs +(pi^2/2)R at r=1,2,3",
      max_k2_c1 < mp.mpf("1e-6") and max_k2_d2 < mp.mpf("1e-12"),
      f"max |d1(hc=1e-8)|={mp.nstr(max_k2_c1, 3)}, max |d2 - pred|={mp.nstr(max_k2_d2, 3)}")

hc3 = mp.mpf("1e-7")
max_k3_d3 = mp.mpf(0)
for m, L_m, R_m in [
    (1, L1_exact(1, mp.mpf(2), mp.mpf(3)), R1_exact(1, mp.mpf(2), mp.mpf(3))),
    (2, L2_exact(1, mp.mpf(2), mp.mpf(3)), R2_exact(1, mp.mpf(2), mp.mpf(3))),
    (3, L3_exact(1, mp.mpf(2), mp.mpf(3)), R3_exact(1, mp.mpf(2), 3)),
]:
    f0 = H_clock(sigma_k3, 1, mp.mpf(m), mp.mpf(2), mp.mpf(3))
    fp1 = H_clock(sigma_k3, 1, mp.mpf(m) + hc3, mp.mpf(2), mp.mpf(3))
    fm1 = H_clock(sigma_k3, 1, mp.mpf(m) - hc3, mp.mpf(2), mp.mpf(3))
    d3_l = -6 * (fm1 - f0) / (hc3 ** 3)
    d3_r = +6 * (fp1 - f0) / (hc3 ** 3)
    pred_l = 60 * L_m
    pred_r = 60 * R_m
    max_k3_d3 = max(max_k3_d3, abs(d3_l - pred_l), abs(d3_r - pred_r))
check("IV.7 Cleanup 4 (k=3 quintic clock): C^2 zero-jet & exact C^3 jump +60*L vs +60*R at r=1,2,3",
      max_k3_d3 < mp.mpf("1e-3"),
      f"max |d3 - pred|={mp.nstr(max_k3_d3, 3)} (O(hc3) from O(h^4) term)")

elapsed = time.perf_counter() - t0_total
print(f"\n=== SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS in {elapsed:.2f} s ===")
assert FAIL_COUNT == 0, f"{FAIL_COUNT} checks failed!"
