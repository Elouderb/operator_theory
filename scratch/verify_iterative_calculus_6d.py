"""
Verification script for theorems/iterative_calculus_6d.md
6D Iterative Calculus on (s, u, q, r, a, b):
  Part I   - Higher Potential Tower Psi^(m)_{s,q} (rational & elliptic), m-fold Strip 1 & 2
             antiderivatives, 1D Lambert-W-free volumes, Iterated Elliptic Sophomore's Dream
  Part II  - Iterated V_{s,q}^{ell}-derivatives, Bell/Faa-di-Bruno calculus & Q_m singularities
  Part III - Elliptic Tetration Julia derivatives, Bell shift recursion, I_y^m[T],
             dual branch sign patterns, Saddle-Node (1/2 - m) & Whitney Cusp (1/3 - m) blowup
  Part IV  - All-order Bernoulli-CGF / Taylor-remainder law for d_s^m ln F_{s,q},
             m-fold Stolarsky & Beta-weighted rank averages, reflection uniqueness & collapse

Hard constraints:
  - <= 4 CPU threads
  - Deterministic, explicit tolerances/maxsteps, completes cleanly in < 30s
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.mp.dps = 30

checks_passed = 0
checks_total = 0


def check(name, err, tol):
    global checks_passed, checks_total
    checks_total += 1
    ok = (err <= tol)
    if ok:
        checks_passed += 1
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name}: err = {mp.nstr(err, 4)} (tol {tol})")
    if not ok:
        raise AssertionError(f"Check failed: {name} (err={err}, tol={tol})")


def check_sym(name, expr):
    global checks_passed, checks_total
    checks_total += 1
    val = sp.simplify(expr)
    ok = (val == 0)
    if ok:
        checks_passed += 1
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name}: simplified = {val}")
    if not ok:
        raise AssertionError(f"Symbolic check failed: {name} -> {val}")


# =============================================================================
# Fast Weierstrass elliptic lattice helper (Jacobi theta representation)
# =============================================================================
class EllipticLattice:
    def __init__(self, tau, w1=mp.mpf('1')):
        self.tau = mp.mpc(tau)
        self.w1 = mp.mpf(w1)
        self.w3 = self.w1 * self.tau
        self.w2 = self.w1 + self.w3
        self.q_jac = mp.exp(mp.j * mp.pi * self.tau)
        self.q_tau = self.q_jac ** 2

        self.t2 = mp.jtheta(2, 0, self.q_jac)
        self.t3 = mp.jtheta(3, 0, self.q_jac)
        self.t4 = mp.jtheta(4, 0, self.q_jac)
        self.t1p = mp.jtheta(1, 0, self.q_jac, 1)
        self.t1ppp = mp.jtheta(1, 0, self.q_jac, 3)

        self.scale = mp.pi / (2 * self.w1)
        c = (self.scale ** 2) / 3
        self.e1 = mp.re(c * (self.t3**4 + self.t4**4))
        self.e2 = c * (self.t2**4 - self.t4**4)
        self.e3 = -c * (self.t2**4 + self.t3**4)
        if abs(mp.im(self.e2)) < mp.mpf('1e-26'):
            self.e2 = mp.re(self.e2)
            self.e3 = mp.re(self.e3)
        self.g2 = mp.re(-4 * (self.e1*self.e2 + self.e2*self.e3 + self.e3*self.e1))
        self.g3 = mp.re(4 * self.e1 * self.e2 * self.e3)
        self.eta1 = mp.re(-self.w1 * (self.scale**2) * (self.t1ppp / (3 * self.t1p)))

    def wp(self, u):
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        t2 = mp.jtheta(2, z, self.q_jac)
        val = self.e1 + (self.scale * self.t3 * self.t4 * t2 / t1) ** 2
        return mp.re(val) if isinstance(u, mp.mpf) else val

    def wpp(self, u):
        if isinstance(u, mp.mpf):
            w = self.wp(u)
            rad = 4*w**3 - self.g2*w - self.g3
            if rad <= 0:
                return mp.mpf('0')
            mag = mp.sqrt(rad)
            return -mag if u < self.w1 else (mag if u > self.w1 else mp.mpf('0'))
        # Complex u: derivative via jtheta
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        t1d = mp.jtheta(1, z, self.q_jac, 1)
        t2 = mp.jtheta(2, z, self.q_jac)
        t2d = mp.jtheta(2, z, self.q_jac, 1)
        fac = self.scale * self.t3 * self.t4
        ratio = t2 / t1
        dratio = self.scale * (t2d * t1 - t2 * t1d) / (t1 ** 2)
        return 2 * (fac ** 2) * ratio * dratio

    def wp_derivs(self, u, order):
        """Returns [wp(u), wp'(u), wp''(u), ..., wp^(order)(u)] using ODE wp'' = 6 wp^2 - g2/2."""
        w = self.wp(u)
        wp1 = self.wpp(u)
        if order == 0:
            return [w]
        d = [w, wp1]
        if order >= 2:
            d.append(6 * w**2 - self.g2 / 2)
        # Leibniz on d[n] = (6 w^2 - g2/2)^(n-2) = 6 * sum_{k=0}^{n-2} C(n-2,k) d[k] d[n-2-k]
        for n in range(3, order + 1):
            m = n - 2
            s_val = mp.mpf('0')
            for k in range(m + 1):
                s_val += mp.binomial(m, k) * d[k] * d[m - k]
            d.append(6 * s_val)
        return d

    def zeta(self, u):
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        t1d = mp.jtheta(1, z, self.q_jac, 1)
        val = (self.eta1 / self.w1) * u + self.scale * (t1d / t1)
        return mp.re(val) if isinstance(u, mp.mpf) else val

    def sigma(self, u):
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        val = (1 / self.scale) * mp.exp(self.eta1 * (u ** 2) / (2 * self.w1)) * (t1 / self.t1p)
        return mp.re(val) if isinstance(u, mp.mpf) else val


def make_gl_rule(n_pts):
    """Self-contained high-precision Gauss-Legendre nodes/weights on [0, 1]."""
    nodes = []
    # Only compute positive half by symmetry
    half = (n_pts + 1) // 2
    for i in range(1, half + 1):
        # Tricomi initial guess on (-1, 1)
        x = mp.cos(mp.pi * (i - mp.mpf('0.25')) / (n_pts + mp.mpf('0.5')))
        for _ in range(12):
            p0 = mp.mpf('1')
            p1 = x
            for k in range(2, n_pts + 1):
                p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                p0, p1 = p1, p2
            dp = n_pts * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf('1e-32'):
                break
        w = 2 / ((1 - x * x) * (dp * dp))
        nodes.append(((1 + x) / 2, w / 2))
        if not (n_pts % 2 == 1 and i == half):
            nodes.append(((1 - x) / 2, w / 2))
    return nodes


def gl_quad(f, a, b, rule):
    h = b - a
    return h * mp.fsum(w * f(a + h * x) for x, w in rule)


gl24 = make_gl_rule(24)
gl36 = make_gl_rule(36)


# =============================================================================
# GROUP 1: PART I.1 & I.2 - Rational Higher Potential Tower Psi^(m)_{s,q}
# =============================================================================
print("=== GROUP 1: Rational Higher Potential Tower & m-Fold Antiderivatives ===")

y_s, q_s, z_s = sp.symbols('y q z', positive=True)
Phi1_p = (1 - q_s) + q_s / y_s

# 1A. SymPy verification of exact Stirling/Pascal-type polynomial tower at s = 1
def a_mk_closed(m, k):
    """Exact closed form: a_{m,k} = 1/(k-1)! * sum_{j=1}^k (-1)^{j-1} C(k-1, j-1) / j^{m-k+2}."""
    s_val = sp.Integer(0)
    for j in range(1, k + 1):
        s_val += sp.Integer((-1)**(j - 1)) * sp.binomial(k - 1, j - 1) / sp.Integer(j)**(m - k + 2)
    return s_val / sp.factorial(k - 1)


def psi_1_closed(m, y_var, q_var):
    return sum((1 - q_var)**(k - 1) * q_var**(m + 1 - k) * a_mk_closed(m, k) * y_var**k
               for k in range(1, m + 2))


Psi_rec = [y_s]
for m in range(1, 7):
    Psi_rec.append(sp.expand(sp.integrate(Psi_rec[-1] * Phi1_p, (y_s, 0, y_s))))
    check_sym(f"SymPy Psi^({m})_{{1,q}} closed form == recursive integral",
              Psi_rec[m] - psi_1_closed(m, y_s, q_s))

# Check positive complete homogeneous symmetric polynomial identity:
# k! a_{m,k} = h_{m+1-k}(1, 1/2, ..., 1/k)
for m in range(1, 5):
    for k in range(1, m + 2):
        # Generate h_r(1, 1/2, ..., 1/k) via series of 1 / prod_{j=1}^k (1 - z/j)
        r = m + 1 - k
        # Simple DP for h_r
        h = [sp.Integer(1)] + [sp.Integer(0)] * r
        for j in range(1, k + 1):
            for idx in range(1, r + 1):
                h[idx] += h[idx - 1] / sp.Integer(j)
        check_sym(f"SymPy a_{{{m},{k}}} == h_{r}(1..1/{k})/{k}!",
                  a_mk_closed(m, k) - h[r] / sp.factorial(k))

# Check bivariate generating function G_q(y, z) = sum_{k>=1} (1-q)^{k-1} z^{k-1} y^k / prod_{j=1}^k (j - q*z)
G_trunc = sp.Integer(0)
for k in range(1, 7):
    denom = sp.prod(sp.Integer(j) - q_s * z_s for j in range(1, k + 1))
    term = (1 - q_s)**(k - 1) * z_s**(k - 1) * y_s**k / denom
    G_trunc += sp.series(term, z_s, 0, 6).removeO()
G_trunc = sp.expand(G_trunc)
for m in range(6):
    check_sym(f"SymPy [z^{m}] G_q(y, z) == Psi^({m})_{{1,q}}(y)",
              G_trunc.coeff(z_s, m) - Psi_rec[m])

# 1B. SymPy verification of s = 0 monomial tower & s = -1 log-polynomial tower (y0 = 1)
Psi0_list = [y_s]
for m in range(1, 6):
    denom0 = sp.prod(1 + j * (1 - q_s) for j in range(1, m + 1))
    closed0 = y_s**(1 + m * (1 - q_s)) / denom0
    check_sym(f"SymPy Psi^({m})_{{0,q}} monomial tower (ODE)", sp.diff(closed0, y_s) - Psi0_list[-1] * y_s**(-q_s))
    Psi0_list.append(closed0)

w_expr = (1 - q_s) + q_s * y_s
Phi_m1_p = 1 / w_expr
Psim1_list = [y_s]
for m in range(1, 6):
    closed_m1 = (w_expr - 1) / q_s**(m + 1) \
        - sum(sp.log(w_expr)**j / sp.factorial(j) for j in range(1, m)) / q_s**(m + 1) \
        - (1 - q_s) * sp.log(w_expr)**m / (sp.factorial(m) * q_s**(m + 1))
    check_sym(f"SymPy Psi^({m})_{{-1,q;y0=1}} log-poly tower (ODE)", sp.diff(closed_m1, y_s) - Psim1_list[-1] * Phi_m1_p)
    check_sym(f"SymPy Psi^({m})_{{-1,q;y0=1}} boundary at y=1", closed_m1.subs(y_s, 1))
    Psim1_list.append(closed_m1)

# 1C. mpmath 30-digit verification of exact m-fold Strip-2 antiderivative I_0^m[M_q(a, .)](b)
def phi1_rat(q, y):
    return (1 - q) * y + q * mp.log(y)


def M1_rat(q, a, b):
    # (1-q)*y + q*ln(y) = b * Phi(a) => y = (q/(1-q)) * W(((1-q)/q) * exp(b*Phi(a)/q))
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp(b * phi1_rat(q, a) / q)) / alpha


def A1_rat(q, a, b):
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp((phi1_rat(q, a) + phi1_rat(q, b)) / q)) / alpha


def e_q_rat(q):
    alpha = (1 - q) / q
    return mp.lambertw(alpha) / alpha


def psi1_num(m, q, y):
    total = mp.mpf('0')
    for k in range(1, m + 2):
        # Compute a_{m,k} in mpmath
        s_val = mp.mpf('0')
        for j in range(1, k + 1):
            s_val += ((-1)**(j - 1)) * mp.binomial(k - 1, j - 1) / (mp.mpf(j)**(m - k + 2))
        amk = s_val / mp.factorial(k - 1)
        total += ((1 - q)**(k - 1)) * (q**(m + 1 - k)) * amk * (y**k)
    return total


for (q_v, a_v, b_v) in [(mp.mpf('0.4'), mp.mpf('1.7'), mp.mpf('1.3')),
                        (mp.mpf('0.6'), mp.mpf('0.5'), mp.mpf('1.0'))]:
    eq_v = e_q_rat(q_v)
    phi_a = phi1_rat(q_v, a_v)
    M_ab = M1_rat(q_v, a_v, b_v)
    for m in range(1, 5):
        formula = psi1_num(m, q_v, M_ab) / (phi_a ** m) \
            - mp.fsum(psi1_num(m - j, q_v, eq_v) / (phi_a ** (m - j)) * (b_v ** j) / mp.factorial(j)
                      for j in range(m))
        direct = gl_quad(lambda beta: ((b_v - beta)**(m - 1)) * M1_rat(q_v, a_v, beta),
                         mp.mpf('0'), b_v, gl36) / mp.factorial(m - 1)
        check(f"I_0^{m}[M_q({a_v},.)]({b_v}) at q={q_v}", abs(formula - direct), mp.mpf('1e-27'))

# 1D. 1D Lambert-W-free m-fold Strip-2 unit-square volume V_M^(m)(1, q) + exact q=1 endpoint
q_test = mp.mpf('0.5')
eq_test = e_q_rat(q_test)
print("  1D Lambert-W-free m-fold Strip-2 volumes at q = 0.5:")
for m in range(1, 5):
    def integrand_1d(a):
        if abs(a - eq_test) < mp.mpf('1e-10'):
            return eq_test / mp.factorial(m)
        pa = phi1_rat(q_test, a)
        return psi1_num(m, q_test, a) / (pa ** m) \
            - mp.fsum(psi1_num(m - j, q_test, eq_test) / (pa ** (m - j)) / mp.factorial(j)
                      for j in range(m))
    # Split at eq_test to avoid cancellation near removable singularity
    eps = mp.mpf('1e-4')
    v_1d = mp.quad(integrand_1d, [0, eq_test - eps, eq_test + eps, 1], maxdegree=6)
    # 2D check using u^4 substitution on a (smooths a -> 0+ log singularity)
    v_2d = gl_quad(lambda u: 4 * (u**3) * gl_quad(
                       lambda b: ((1 - b)**(m - 1)) * M1_rat(q_test, u**4, b),
                       mp.mpf('0'), mp.mpf('1'), gl24) / mp.factorial(m - 1),
                   mp.mpf('0'), mp.mpf('1'), gl24)
    print(f"    V_M^({m})(1, 0.5) = {mp.nstr(v_1d, 20)}")
    check(f"1D vs 2D V_M^({m})(1, 0.5)", abs(v_1d - v_2d), mp.mpf('1e-12'))

    # Closed-form q = 1 endpoint: 1/(m-1)! * (2^{m-1} ln 2 - sum_{k=1}^{m-1} 2^{m-1-k}/k)
    v_q1_closed = (mp.mpf(2)**(m - 1) * mp.log(2)
                   - mp.fsum(mp.mpf(2)**(m - 1 - k) / k for k in range(1, m))) / mp.factorial(m - 1)
    v_q1_direct = gl_quad(lambda b: ((1 - b)**(m - 1)) / (b + 1), mp.mpf('0'), mp.mpf('1'), gl36) / mp.factorial(m - 1)
    check(f"V_M^({m})(1, 1) exact closed form", abs(v_q1_closed - v_q1_direct), mp.mpf('1e-29'))

# 1E. Strip-1 Phi'-weighted m-fold iterated antiderivative & 2^3-corner hypercube formula
q_s1 = mp.mpf('0.4')
a_s1, b0_s1, b1_s1 = mp.mpf('1.2'), mp.mpf('0.7'), mp.mpf('1.6')
pb0 = phi1_rat(q_s1, b0_s1)
pb1 = phi1_rat(q_s1, b1_s1)
A_ab0 = A1_rat(q_s1, a_s1, b0_s1)
A_ab1 = A1_rat(q_s1, a_s1, b1_s1)
for m in range(1, 4):
    lhs_s1 = gl_quad(lambda t: ((pb1 - phi1_rat(q_s1, t))**(m - 1)) * A1_rat(q_s1, a_s1, t)
                     * ((1 - q_s1) + q_s1 / t), b0_s1, b1_s1, gl36) / mp.factorial(m - 1)
    rhs_s1 = psi1_num(m, q_s1, A_ab1) - mp.fsum(
        psi1_num(m - j, q_s1, A_ab0) * ((pb1 - pb0)**j) / mp.factorial(j) for j in range(m))
    check(f"Strip-1 I_{{Phi,b0}}^{m}[A_{{1,q}}]", abs(lhs_s1 - rhs_s1), mp.mpf('1e-28'))

# 3D 2^3-corner hypercube check for Psi^(3)_{1,q}
box = [(mp.mpf('0.6'), mp.mpf('1.1')), (mp.mpf('0.7'), mp.mpf('1.2')), (mp.mpf('0.8'), mp.mpf('1.3'))]
corners_3d = mp.mpf('0')
for e1 in (0, 1):
    for e2 in (0, 1):
        for e3 in (0, 1):
            sgn = (-1)**(3 - e1 - e2 - e3)
            s_phi = phi1_rat(q_s1, box[0][e1]) + phi1_rat(q_s1, box[1][e2]) + phi1_rat(q_s1, box[2][e3])
            alpha = (1 - q_s1) / q_s1
            y_3 = mp.lambertw(alpha * mp.exp(s_phi / q_s1)) / alpha
            corners_3d += sgn * psi1_num(3, q_s1, y_3)
gl10 = make_gl_rule(10)
def A3_rat(x1, x2, x3):
    s_phi = phi1_rat(q_s1, x1) + phi1_rat(q_s1, x2) + phi1_rat(q_s1, x3)
    alpha = (1 - q_s1) / q_s1
    return mp.lambertw(alpha * mp.exp(s_phi / q_s1)) / alpha
vol_3d = gl_quad(lambda x1: ((1-q_s1)+q_s1/x1) * gl_quad(
    lambda x2: ((1-q_s1)+q_s1/x2) * gl_quad(
        lambda x3: ((1-q_s1)+q_s1/x3) * A3_rat(x1, x2, x3),
        box[2][0], box[2][1], gl10),
    box[1][0], box[1][1], gl10), box[0][0], box[0][1], gl10)
check("3D 2^3-corner hypercube formula for Psi^(3)_{1,q}", abs(corners_3d - vol_3d), mp.mpf('1e-17'))


# =============================================================================
# GROUP 2: PART I.3 - Elliptic Higher Potential Tower & Iterated Elliptic Sophomore's Dream
# =============================================================================
print("\n=== GROUP 2: Elliptic Higher Potential Tower & Iterated Elliptic Sophomore's Dream ===")

lat14 = EllipticLattice(mp.mpc('0', '1.4'), w1=mp.mpf('1'))
q_el = mp.mpf('0.4')


def phi_el_ctr(lat, q, u):
    return (1 - q) * (u - lat.w1) - q * (lat.zeta(u) - lat.eta1)


def phi_el_orig(lat, q, u):
    return (1 - q) * u - q * lat.zeta(u)


def phip_el_1(lat, q, u):
    return (1 - q) + q * lat.wp(u)


def phi_el_inv(lat, q, target, gauge="ctr"):
    """Fast Newton inversion on (0, 2*w1) for s = 1."""
    fn = (lambda u: phi_el_ctr(lat, q, u) - target) if gauge == "ctr" \
        else (lambda u: phi_el_orig(lat, q, u) - target)
    w1 = lat.w1
    # Bracket cleanly
    lo, hi = mp.mpf('1e-9'), 2 * w1 - mp.mpf('1e-9')
    if target > 0 and gauge == "ctr":
        lo = w1
    elif target < 0 and gauge == "ctr":
        hi = w1
    elif target == 0 and gauge == "ctr":
        return w1
    # Quick bisection to safe bracket then Newton
    for _ in range(18):
        mid = (lo + hi) / 2
        if fn(mid) < 0:
            lo = mid
        else:
            hi = mid
    u = (lo + hi) / 2
    for _ in range(12):
        fval = fn(u)
        if abs(fval) < mp.mpf('1e-30'):
            break
        u_new = u - fval / phip_el_1(lat, q, u)
        if lo < u_new < hi:
            u = u_new
        else:
            u = (lo + hi) / 2
        if fn(u) < 0:
            lo = u
        else:
            hi = u
    return u


def psi_el_cauchy(lat, q, m, u, u0, gauge="ctr", rule=gl36):
    """Single-integral Cauchy formula for Psi^(m),ell_{1,q}(u) anchored at u0."""
    phi = (lambda t: phi_el_ctr(lat, q, t)) if gauge == "ctr" else (lambda t: phi_el_orig(lat, q, t))
    pu = phi(u)
    return gl_quad(lambda t: ((pu - phi(t))**(m - 1)) * t * phip_el_1(lat, q, t),
                   u0, u, rule) / mp.factorial(m - 1)


def S1_ln_sigma_series(lat, u):
    """Exact exponentially convergent q_tau-series for int_{w1}^u ln(sigma(t)) dt."""
    # ln sigma(t) = ln(2*w1/pi) + eta1*t^2/(2*w1) + ln sin(pi*t/(2*w1))
    #               + sum_{n>=1} [ln(1 - q^n e^{i*pi*t/w1}) + ln(1 - q^n e^{-i*pi*t/w1}) - 2 ln(1 - q^n)]
    # Integrate termwise from w1 to u:
    # int ln sin(x) dx = -x ln 2 - 1/2 Cl_2(2x), and Cl_2(2x) = Im(Li_2(e^{2ix}))
    # int [ln(1 - q^n e^{i*pi*t/w1}) + ln(1 - q^n e^{-i*pi*t/w1})] dt
    #   = (w1/(i*pi)) * [-Li_2(q^n e^{i*pi*t/w1}) + Li_2(q^n e^{-i*pi*t/w1})]
    #   = -(2*w1/pi) * Im(Li_2(q^n e^{i*pi*t/w1}))
    w1 = lat.w1
    qt = lat.q_tau

    def prim(t):
        x = mp.pi * t / (2 * w1)
        # int ln(sin x) dx = -x ln 2 - 1/2 Cl_2(2x), so dt = (2*w1/pi) dx
        val = t * mp.log(2 * w1 / mp.pi) + lat.eta1 * (t**3) / (6 * w1)
        val += (2 * w1 / mp.pi) * (-x * mp.log(2) - mp.mpf('0.5') * mp.clsin(2, 2 * x))
        e_it = mp.exp(mp.j * mp.pi * t / w1)
        q_pow = qt
        for _ in range(1, 20):
            val -= 2 * t * mp.log(1 - q_pow)
            val -= (2 * w1 / mp.pi) * mp.im(mp.polylog(2, q_pow * e_it))
            q_pow *= qt
        return mp.re(val)

    return prim(u) - prim(w1)


u_t = mp.mpf('0.65')
# Check S1(u) series vs quadrature
S1_ser = S1_ln_sigma_series(lat14, u_t)
S1_num = gl_quad(lambda t: mp.log(lat14.sigma(t)), lat14.w1, u_t, gl36)
check("Elliptic S1(u) = int ln(sigma) Clausen/Li_2 q_tau-series", abs(S1_ser - S1_num), mp.mpf('1e-28'))

# Check Psi^(1),ell_{1,q} and Psi^(2),ell_{1,q} explicit decompositions
def psi1_el_closed(lat, q, u):
    return (1 - q) * u**2 / 2 - q * (u * lat.zeta(u) - mp.log(lat.sigma(u)))


psi1_c = psi1_el_closed(lat14, q_el, u_t) - psi1_el_closed(lat14, q_el, lat14.w1)
psi1_q = psi_el_cauchy(lat14, q_el, 1, u_t, lat14.w1, gauge="ctr")
check("Elliptic Psi^(1),ell_{1,q} Weierstrass sigma closed form", abs(psi1_c - psi1_q), mp.mpf('1e-29'))

# Explicit Psi^(2),ell_{1,q} anchored at w1:
# Psi^(2)_{u0=w1}(u) = [Omega_unanchored(u) - Omega_unanchored(w1)] - Psi^(1)_unanchored(w1) * Phi^ctr(u)
def psi2_el_decomp(lat, q, u):
    w1 = lat.w1
    S1 = S1_ln_sigma_series(lat, u)
    Z2 = gl_quad(lambda t: lat.zeta(t)**2, w1, u, gl36)
    def alg_part(t):
        zt = lat.zeta(t)
        lst = mp.log(lat.sigma(t))
        return ((1 - q)**2) * (t**3) / 6 \
            + q * (1 - q) * (-mp.mpf('0.5') * (t**2) * zt) \
            + (q**2) * (mp.mpf('0.5') * t * (zt**2) - zt * lst)
    omega_diff = (alg_part(u) - alg_part(w1)) + q * (1 - q) * S1 + (q**2) * mp.mpf('0.5') * Z2
    C1 = psi1_el_closed(lat14, q, w1)
    return omega_diff - C1 * phi_el_ctr(lat, q, u)


psi2_dec = psi2_el_decomp(lat14, q_el, u_t)
psi2_q = psi_el_cauchy(lat14, q_el, 2, u_t, lat14.w1, gauge="ctr")
check("Elliptic Psi^(2),ell_{1,q} explicit (S1, Z2) decomposition", abs(psi2_dec - psi2_q), mp.mpf('1e-29'))

# Verify elliptic m-fold Strip-2 identity I_0^m[M^ell_{1,q}(a, .)](b) for m = 1, 2, 3
# (a) Center-gauge (u0 = w1 = e_Phi => ZERO boundary terms!)
a_el, b_el = mp.mpf('0.62'), mp.mpf('0.85')
pa_ctr = phi_el_ctr(lat14, q_el, a_el)
M_el_ctr = lambda b: phi_el_inv(lat14, q_el, b * pa_ctr, gauge="ctr")
M_ab_ctr = M_el_ctr(b_el)
for m in range(1, 4):
    lhs_e = gl_quad(lambda beta: ((b_el - beta)**(m - 1)) * M_el_ctr(beta),
                    mp.mpf('0'), b_el, gl36) / mp.factorial(m - 1)
    rhs_e = psi_el_cauchy(lat14, q_el, m, M_ab_ctr, lat14.w1, gauge="ctr") / (pa_ctr ** m)
    check(f"Elliptic center-gauge I_0^{m}[M^ctr] (ZERO boundary terms)", abs(lhs_e - rhs_e), mp.mpf('1e-27'))

# (b) Origin-gauge (anchored at u0 = w1 != e_orig => explicit boundary polynomial!)
e_orig = phi_el_inv(lat14, q_el, mp.mpf('0'), gauge="orig")
pa_orig = phi_el_orig(lat14, q_el, a_el)
M_el_orig = lambda b: phi_el_inv(lat14, q_el, b * pa_orig, gauge="orig")
M_ab_orig = M_el_orig(b_el)
for m in range(1, 4):
    lhs_o = gl_quad(lambda beta: ((b_el - beta)**(m - 1)) * M_el_orig(beta),
                    mp.mpf('0'), b_el, gl36) / mp.factorial(m - 1)
    rhs_o = psi_el_cauchy(lat14, q_el, m, M_ab_orig, lat14.w1, gauge="orig") / (pa_orig ** m) \
        - mp.fsum(psi_el_cauchy(lat14, q_el, m - j, e_orig, lat14.w1, gauge="orig")
                  / (pa_orig ** (m - j)) * (b_el ** j) / mp.factorial(j)
                  for j in range(m))
    check(f"Elliptic origin-gauge I_0^{m}[M^orig] (with boundary terms)", abs(lhs_o - rhs_o), mp.mpf('1e-27'))

# (c) Universal center-gauge symmetric-box conservation for m = 1, 2, 3
delta_box = mp.mpf('0.35')
b_box = mp.mpf('0.9')
gl16 = make_gl_rule(16)
for m in range(1, 4):
    def inner_Im(a):
        if abs(a - lat14.w1) < mp.mpf('1e-12'):
            return lat14.w1 * (b_box**m) / mp.factorial(m)
        pa = phi_el_ctr(lat14, q_el, a)
        mab = phi_el_inv(lat14, q_el, b_box * pa, gauge="ctr")
        return psi_el_cauchy(lat14, q_el, m, mab, lat14.w1, gauge="ctr", rule=gl16) / (pa**m)
    # Use symmetric GL nodes on [w1-delta, w1+delta] (even number avoids w1)
    vol_sym = gl_quad(inner_Im, lat14.w1 - delta_box, lat14.w1 + delta_box, gl16)
    expected_sym = 2 * delta_box * lat14.w1 * (b_box**m) / mp.factorial(m)
    check(f"Center-gauge symmetric-box conservation (m={m})", abs(vol_sym - expected_sym), mp.mpf('1e-22'))

# (d) Iterated Elliptic Sophomore's Dream I^{m,ell,ctr}(s, q; 1.4i) for m = 1, 2, 3
# Compare against rational I^m[x^x](1)
print("  Iterated Elliptic Sophomore's Dream on tau = 1.4i (w1 = 1):")
q_sd = mp.mpf('0.5')
# Rational I^m[x^x](1) via exact Theorem 2.4 series from tetration_iterated_calculus.md
rat_sd = {}
for m in range(1, 4):
    s_val = mp.mpf('0')
    for n in range(28):
        inner = mp.fsum(((-1)**(j - 1)) * mp.binomial(m - 1, j - 1) / (mp.mpf(n + j)**(n + 1))
                        for j in range(1, m + 1))
        s_val += ((-1)**n) * inner
    rat_sd[m] = s_val / mp.factorial(m - 1)

# Elliptic s = 1, q = 0.5 (and q = 1)
# Note M^ctr_{1,q}(x, x) as x -> 0+ approaches (Phi^ctr)^{-1}(-q) (smooth!)
m_zero_lim_s1 = phi_el_inv(lat14, q_sd, -q_sd, gauge="ctr")
m_zero_lim_q1 = phi_el_inv(lat14, mp.mpf('1'), -mp.mpf('1'), gauge="ctr")
el_sd_s1 = {}
el_sd_q1 = {}
for m in range(1, 4):
    def f_sd(x, qv):
        if x < mp.mpf('1e-18'):
            return phi_el_inv(lat14, qv, -qv, gauge="ctr")
        return phi_el_inv(lat14, qv, x * phi_el_ctr(lat14, qv, x), gauge="ctr")
    el_sd_s1[m] = gl_quad(lambda x: ((1 - x)**(m - 1)) * f_sd(x, q_sd), mp.mpf('0'), mp.mpf('1'), gl36) / mp.factorial(m - 1)
    el_sd_q1[m] = gl_quad(lambda x: ((1 - x)**(m - 1)) * f_sd(x, mp.mpf('1')), mp.mpf('0'), mp.mpf('1'), gl36) / mp.factorial(m - 1)
    # q = 0 exact check: (m^2 + 2m + 2)/(m+2)!
    q0_exact = mp.mpf(m*m + 2*m + 2) / mp.factorial(m + 2)
    q0_num = gl_quad(lambda x: ((1 - x)**(m - 1)) * (1 - x + x**2), mp.mpf('0'), mp.mpf('1'), gl24) / mp.factorial(m - 1)
    check(f"Iterated Elliptic SD q=0 exact (m={m})", abs(q0_exact - q0_num), mp.mpf('1e-29'))
    print(f"    m={m}: rat I^m[x^x]={mp.nstr(rat_sd[m], 16)} (m!*={mp.nstr(mp.factorial(m)*rat_sd[m], 10)}) | "
          f"ell(s=1,q=0.5)={mp.nstr(el_sd_s1[m], 16)} (m!*={mp.nstr(mp.factorial(m)*el_sd_s1[m], 10)}) | "
          f"ell(q=1)={mp.nstr(el_sd_q1[m], 16)} (m!*={mp.nstr(mp.factorial(m)*el_sd_q1[m], 10)})")
print(f"    Exact m->inf limits of m!*I^m: rat=1.0, ell(1,0.5)={mp.nstr(m_zero_lim_s1, 14)}, ell(q=1)={mp.nstr(m_zero_lim_q1, 14)}")
# Check m = 1 matches suqab_geometry.md Table value 0.746350398632 and 0.714337308999
check("Elliptic SD m=1 (q=0.5) matches suqab_geometry.md",
      abs(el_sd_s1[1] - mp.mpf('0.746350398632')), mp.mpf('1e-11'))
check("Elliptic SD m=1 (q=1.0) matches suqab_geometry.md",
      abs(el_sd_q1[1] - mp.mpf('0.714337308999')), mp.mpf('1e-11'))


# =============================================================================
# GROUP 3: PART II - Iterated V_{s,q}^{ell}-Derivatives & Bell Calculus
# =============================================================================
print("\n=== GROUP 3: Iterated V_{s,q}^{ell}-Derivatives & Bell/Faa-di-Bruno Calculus ===")

# 3A. SymPy verification of Q_m recurrence vs Bell-polynomial formula for m = 1..5
u_sym = sp.Symbol('u')
f_fn = sp.Function('Phi')(u_sym)
P_d = [sp.diff(f_fn, u_sym, k) for k in range(7)]  # P_d[1]=Phi', P_d[2]=Phi'', ...

Q_rec = {1: sp.Integer(1)}
for m in range(1, 5):
    Q_rec[m + 1] = sp.expand(P_d[1] * sp.diff(Q_rec[m], u_sym) - (2 * m - 1) * P_d[2] * Q_rec[m])

for m in range(2, 6):
    # Q_m = sum_{k=1}^{m-1} (-1)^k (Phi')^{m-1-k} B_{m+k-1, k}(0, Phi'', ..., Phi^{(m)})
    bell_sum = sp.Integer(0)
    for k in range(1, m):
        args = [sp.Integer(0)] + [P_d[r] for r in range(2, m + 1)]
        bell_sum += ((-1)**k) * (P_d[1]**(m - 1 - k)) * sp.bell(m + k - 1, k, args)
    check_sym(f"SymPy Q_{m} recurrence == Bell inversion formula", Q_rec[m] - sp.expand(bell_sum))

# 3B. Explicit Weierstrass polynomials for Q_1..Q_4 at s = 1
wp_s, wpp_s, g2_s, g3_s = sp.symbols('wp wpp g2 g3')
# Derivatives of wp using ODE: wp'' = 6 wp^2 - g2/2, wp''' = 12 wp wp',
# wp^(4) = 12 (wp')^2 + 12 wp wp'' = 120 wp^3 - 18 g2 wp - 12 g3
wp2_s = 6 * wp_s**2 - g2_s / 2
wp3_s = 12 * wp_s * wpp_s
wp4_s = 12 * (4 * wp_s**3 - g2_s * wp_s - g3_s) + 12 * wp_s * wp2_s
subs_ell = {
    P_d[1]: (1 - q_s) + q_s * wp_s,
    P_d[2]: q_s * wpp_s,
    P_d[3]: q_s * wp2_s,
    P_d[4]: q_s * wp3_s,
    P_d[5]: q_s * wp4_s,
}
Q_ell_1 = [sp.expand(Q_rec[m].subs(subs_ell).subs(wpp_s**2, 4 * wp_s**3 - g2_s * wp_s - g3_s))
           for m in range(1, 5)]
# Reduce any remaining wpp_s**3 -> wpp_s * (4 wp^3 - g2 wp - g3)
Q_ell_1 = [sp.expand(expr.subs(wpp_s**3, wpp_s * (4 * wp_s**3 - g2_s * wp_s - g3_s))) for expr in Q_ell_1]
Q3_expected = q_s**2 * (6 * wp_s**3 - sp.Rational(5, 2) * g2_s * wp_s - 3 * g3_s) \
    - q_s * (1 - q_s) * (6 * wp_s**2 - g2_s / 2)
check_sym("SymPy elliptic s=1 Q_3 explicit Weierstrass polynomial", Q_ell_1[2] - Q3_expected)
print(f"    Q_4(s=1, ell) = {sp.factor(Q_ell_1[3])}")

# 3C. mpmath verification of d_b^m M^ell_{1,q}(a,b) = Phi(a)^m V^m(y) for m = 1..4
def V_powers_s1(lat, q, u, max_m=4):
    """Exact [V^1(u), ..., V^{max_m}(u)] at s = 1 using Q_m recurrence."""
    wd = lat.wp_derivs(u, max_m - 1)
    # Phi^(k) for k = 1..max_m: Phi' = (1-q) + q*wp, Phi^(k) = q*wp^(k-1) for k>=2
    P = [None, (1 - q) + q * wd[0]] + [q * wd[k - 1] for k in range(2, max_m + 1)]
    Q = {1: mp.mpf('1')}
    if max_m >= 2:
        Q[2] = -P[2]
    if max_m >= 3:
        Q[3] = 3 * P[2]**2 - P[1] * P[3]
    if max_m >= 4:
        Q[4] = -15 * P[2]**3 + 10 * P[1] * P[2] * P[3] - (P[1]**2) * P[4]
    return [Q[m] / (P[1]**(2 * m - 1)) for m in range(1, max_m + 1)]


a_d, b_d = mp.mpf('0.68'), mp.mpf('0.75')
pa_d = phi_el_ctr(lat14, q_el, a_d)
y_M = phi_el_inv(lat14, q_el, b_d * pa_d, gauge="ctr")
Vp_M = V_powers_s1(lat14, q_el, y_M, 4)

# Compute exact derivatives of b -> M(a, b) via Cauchy integral on small circle in C!
# Or high-order central finite differences at 30 dps (Cauchy circle of radius r=0.05 with 32 pts gives 28+ digits!)
def cauchy_derivs(fn, z0, max_m=4, rad=mp.mpf('0.03'), n_pts=32):
    vals = [fn(z0 + rad * mp.exp(2 * mp.j * mp.pi * k / n_pts)) for k in range(n_pts)]
    res = []
    for m in range(1, max_m + 1):
        s_val = mp.fsum(vals[k] * mp.exp(-2 * mp.j * mp.pi * m * k / n_pts) for k in range(n_pts)) / n_pts
        res.append(mp.re(mp.factorial(m) * s_val / (rad ** m)))
    return res


def phi_el_inv_cplx(lat, q, target, u_guess):
    u = mp.mpc(u_guess)
    for _ in range(12):
        fval = (1 - q) * (u - lat.w1) - q * (lat.zeta(u) - lat.eta1) - target
        if abs(fval) < mp.mpf('1e-29'):
            break
        u -= fval / ((1 - q) + q * lat.wp(u))
    return u


derivs_M = cauchy_derivs(lambda b: phi_el_inv_cplx(lat14, q_el, b * pa_d, y_M), b_d, 4)
for m in range(1, 5):
    exact_dm = (pa_d ** m) * Vp_M[m - 1]
    check(f"d_b^{m} M^ell == Phi(a)^{m} V^{m}(y)", abs(exact_dm - derivs_M[m - 1]), mp.mpf('1e-22'))

# 3D. Strip-1 mixed partials d_a^{m1} d_b^{m2} A^ell_{1,q}(a,b) via Bell-product formula
a_A, b_A = mp.mpf('0.72'), mp.mpf('0.83')
y_A = phi_el_inv(lat14, q_el, phi_el_ctr(lat14, q_el, a_A) + phi_el_ctr(lat14, q_el, b_A), gauge="ctr")
Vp_A = V_powers_s1(lat14, q_el, y_A, 4)
wa_d = lat14.wp_derivs(a_A, 2)
wb_d = lat14.wp_derivs(b_A, 2)
Pa = [None, (1 - q_el) + q_el * wa_d[0], q_el * wa_d[1], q_el * wa_d[2]]
Pb = [None, (1 - q_el) + q_el * wb_d[0], q_el * wb_d[1], q_el * wb_d[2]]

# Formula values for (2,0), (1,1), (2,1), (2,2)
# B_{1,1}(P1) = P1; B_{2,1}(P1,P2)=P2, B_{2,2}(P1)=P1^2
A_20_f = Vp_A[0] * Pa[2] + Vp_A[1] * (Pa[1]**2)
A_11_f = Vp_A[1] * Pa[1] * Pb[1]
A_21_f = Vp_A[1] * Pa[2] * Pb[1] + Vp_A[2] * (Pa[1]**2) * Pb[1]
A_22_f = Vp_A[1] * Pa[2] * Pb[2] + Vp_A[2] * ((Pa[1]**2) * Pb[2] + Pa[2] * (Pb[1]**2)) \
    + Vp_A[3] * (Pa[1]**2) * (Pb[1]**2)

# Numerical verification via 2D Cauchy integral (rad=0.02, 24 pts)
def A_cplx(a, b):
    t = (1 - q_el) * (a - lat14.w1) - q_el * (lat14.zeta(a) - lat14.eta1) \
        + (1 - q_el) * (b - lat14.w1) - q_el * (lat14.zeta(b) - lat14.eta1)
    return phi_el_inv_cplx(lat14, q_el, t, y_A)

rad2 = mp.mpf('0.015')
n2 = 12
grid_A = [[A_cplx(a_A + rad2 * mp.exp(2 * mp.j * mp.pi * j1 / n2),
                  b_A + rad2 * mp.exp(2 * mp.j * mp.pi * j2 / n2))
           for j2 in range(n2)] for j1 in range(n2)]

def cauchy_2d(m1, m2):
    tot = mp.mpc('0')
    for j1 in range(n2):
        e1 = mp.exp(-2 * mp.j * mp.pi * m1 * j1 / n2)
        for j2 in range(n2):
            tot += grid_A[j1][j2] * e1 * mp.exp(-2 * mp.j * mp.pi * m2 * j2 / n2)
    return mp.re(mp.factorial(m1) * mp.factorial(m2) * tot / (n2 * n2 * (rad2**(m1 + m2))))

check("Strip-1 d_a^2 A^ell Bell formula", abs(A_20_f - cauchy_2d(2, 0)), mp.mpf('1e-19'))
check("Strip-1 d_a d_b A^ell Bell formula", abs(A_11_f - cauchy_2d(1, 1)), mp.mpf('1e-19'))
check("Strip-1 d_a^2 d_b A^ell Bell formula", abs(A_21_f - cauchy_2d(2, 1)), mp.mpf('1e-17'))
check("Strip-1 d_a^2 d_b^2 A^ell Bell formula", abs(A_22_f - cauchy_2d(2, 2)), mp.mpf('1e-16'))

# 3E. Singularity orders of Q_m at u -> 0+ and at complex critical point wp(u_*)^s = -(1-q)/q
u_small = mp.mpf('1e-4')
wd_s = lat14.wp_derivs(u_small, 3)
P_s = [None, (1 - q_el) + q_el * wd_s[0], q_el * wd_s[1], q_el * wd_s[2], q_el * wd_s[3]]
Q_s = [mp.mpf('1'), -P_s[2], 3*P_s[2]**2 - P_s[1]*P_s[3],
       -15*P_s[2]**3 + 10*P_s[1]*P_s[2]*P_s[3] - P_s[1]**2 * P_s[4]]
for m in range(1, 5):
    asymp = mp.factorial(m) * (q_el**(m - 1)) * (u_small**(-3 * (m - 1)))
    rel_err = abs(Q_s[m - 1] / asymp - 1)
    check(f"Q_{m}(u->0+) asymptotic m! q^(m-1) u^(-3(m-1))", rel_err, mp.mpf('1e-6'))

# Critical point for s = 1 on tau = i (w1 = 1): wp(u_*) = -(1-q)/q = -1.5 (for q = 0.4)
lat_i = EllipticLattice(mp.mpc('0', '1'), w1=mp.mpf('1'))
# On tau = i, e1 = +pi^2/..., e2 = 0, e3 = -e1 < -1.5, so u_* lies on vertical segment [w1+w3, w3] or [w3, 0]
# On [w3, w1+w3], wp runs from e3 (< -1.5) to e2 (= 0)
t_star = mp.findroot(lambda t: mp.re(lat_i.wp(t + lat_i.w3)) + (1 - q_el) / q_el,
                     (mp.mpf('0.05'), mp.mpf('0.95')), solver='illinois', tol=mp.mpf('1e-29'), maxsteps=50)
u_star = t_star + lat_i.w3
alpha_c = q_el * lat_i.wpp(u_star)  # Phi''(u_*)
# Evaluate Q_m at u_* + eps for s = 1 => finite (-1)^{m-1} (2m-3)!! alpha_c^{m-1}
eps_c = mp.mpf('1e-6')
u_near = u_star + eps_c
wd_c = lat_i.wp_derivs(u_near, 3)
P_c = [None, (1 - q_el) + q_el * wd_c[0], q_el * wd_c[1], q_el * wd_c[2], q_el * wd_c[3]]
Q_c = [mp.mpc('1'), -P_c[2], 3*P_c[2]**2 - P_c[1]*P_c[3],
       -15*P_c[2]**3 + 10*P_c[1]*P_c[2]*P_c[3] - P_c[1]**2 * P_c[4]]
dfact = [1, 1, 3, 15]
for m in range(2, 5):
    expected_c = ((-1)**(m - 1)) * dfact[m - 1] * (alpha_c**(m - 1))
    check(f"Q_{m}(u->u_*) finite critical limit (s=1)", abs(Q_c[m - 1] / expected_c - 1), mp.mpf('1e-4'))


# =============================================================================
# GROUP 4: PART III - Elliptic Tetration Julia Calculus, Bell Shift, I_y^m[T], & Whitney Cusp
# =============================================================================
print("\n=== GROUP 4: Elliptic Tetration Julia Calculus, I_y^m[T], & Whitney Cusp Blowup ===")

# Setup bistable regime on tau = i, w1 = 1, s = 1, q = 0.5, C = 1.5 * C_cusp
q_tet = mp.mpf('0.5')
C_cusp = lat_i.w1 * phip_el_1(lat_i, q_tet, lat_i.w1)
C_bi = mp.mpf('1.5') * C_cusp


def phi_C(u, C_val):
    return phi_el_ctr(lat_i, q_tet, u) + C_val


def phi_C_inv(val, C_val):
    return phi_el_inv(lat_i, q_tet, val - C_val, gauge="ctr")


def g_C(x, C_val):
    return phi_C(x, C_val) - x * phip_el_1(lat_i, q_tet, x)


def Q_C_fn(x, C_val):
    return phi_C(x, C_val) / x


# Find folds x_*^- in (0, 1) and x_*^+ in (1, 2)
x_fold_m = mp.findroot(lambda x: g_C(x, C_bi), (mp.mpf('0.1'), mp.mpf('0.99')),
                       solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
x_fold_p = mp.findroot(lambda x: g_C(x, C_bi), (mp.mpf('1.01'), mp.mpf('1.95')),
                       solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
a_low = phi_C_inv(phip_el_1(lat_i, q_tet, x_fold_p), C_bi)
a_high = phi_C_inv(phip_el_1(lat_i, q_tet, x_fold_m), C_bi)
a_bi = (a_low + a_high) / 2
pa_bi = phi_C(a_bi, C_bi)
e_C_bi = phi_C_inv(mp.mpf('0'), C_bi)

# Find the three fixed points x1 < x2 < x3
x1_bi = mp.findroot(lambda x: Q_C_fn(x, C_bi) - pa_bi, (e_C_bi + mp.mpf('1e-4'), x_fold_m),
                    solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
x2_bi = mp.findroot(lambda x: Q_C_fn(x, C_bi) - pa_bi, (x_fold_m, x_fold_p),
                    solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
x3_bi = mp.findroot(lambda x: Q_C_fn(x, C_bi) - pa_bi, (x_fold_p, mp.mpf('1.99')),
                    solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
print(f"  Bistable window (C=1.5 C_cusp): (a_low, a_high) = ({mp.nstr(a_low, 12)}, {mp.nstr(a_high, 12)})")
print(f"  At a_bi = {mp.nstr(a_bi, 12)}: x1={mp.nstr(x1_bi, 12)}, x2={mp.nstr(x2_bi, 12)}, x3={mp.nstr(x3_bi, 12)}")


def build_koenigs_series(L, pa, C_val, M=45):
    """
    Computes exact power-series coefficients c_1..c_M of phi(u) = kappa^{-1}(u) = L + sum c_k u^k
    solving Phi_C(phi(lam*u)) = pa * phi(u) via fast O(M^3) Taylor recursion.
    """
    wd = lat_i.wp_derivs(L, M - 1)
    # Taylor coeffs of Phi_C(L + d) - Phi_C(L) = sum_{n=1}^M a_n d^n
    a_coeff = [mp.mpf('0')] * (M + 1)
    a_coeff[1] = (1 - q_tet) + q_tet * wd[0]
    for n in range(2, M + 1):
        a_coeff[n] = q_tet * wd[n - 1] / mp.factorial(n)
    lam = pa / a_coeff[1]

    c = [mp.mpf('0')] * (M + 1)
    c[1] = mp.mpf('1')
    # Maintain powers of delta(u) = sum_{j=1}^{k-1} c_j lam^j u^j up to degree M
    # Incremental polynomial multiplication: pow_d[n][k] = [u^k] (delta(u))^n
    pow_d = [[mp.mpf('0')] * (M + 1) for _ in range(M + 1)]
    pow_d[0][0] = mp.mpf('1')

    for k in range(2, M + 1):
        # Update pow_d[1][k-1] = c[k-1] * lam^{k-1}
        # First update pow_d[n][k] using all known c[1..k-1]
        d1 = [mp.mpf('0')] + [c[j] * (lam ** j) for j in range(1, k)]
        # Recompute [u^k] of (d1)^n for n = 2..k using DP
        # Better: maintain pow_d[n][m] for m <= k-1, now extend to m = k (using c[1..k-1] only!)
        pow_d[1][k - 1] = c[k - 1] * (lam ** (k - 1))
        for n in range(2, k):
            # [u^{k-1}] d^n
            pow_d[n][k - 1] = mp.fsum(pow_d[n - 1][j] * pow_d[1][k - 1 - j] for j in range(n - 1, k - 1))
        # Now compute [u^k] d^n for n = 2..k (only depends on d1[1..k-1], since d1[k] multiplies d^{n-1}[0]=0!)
        rhs_sum = mp.mpf('0')
        for n in range(2, k + 1):
            val_nk = mp.fsum(pow_d[n - 1][j] * pow_d[1][k - j] for j in range(n - 1, k))
            rhs_sum += a_coeff[n] * val_nk
        c[k] = rhs_sum / (a_coeff[1] * (lam - lam ** k))
    return lam, c


def eval_koenigs_u0(L, lam, c, pa, C_val, x0):
    """Find u0 = kappa(x0) to 30 digits by forward-iterating x_n -> L then inverting phi(u_n) = x_n."""
    x = x0
    n_iter = 0
    while abs(x - L) > mp.mpf('1e-3') and n_iter < 60:
        x = phi_C_inv(x * pa, C_val)
        n_iter += 1
    # Newton solve phi(u_n) = x
    u = x - L
    M = len(c) - 1
    for _ in range(15):
        val = L - x
        dval = mp.mpf('0')
        up = mp.mpf('1')
        for k in range(1, M + 1):
            dval += k * c[k] * up
            up *= u
            val += c[k] * up
        if abs(val) < mp.mpf('1e-30'):
            break
        u -= val / dval
    return u / (lam ** n_iter)


def T_and_derivs(L, lam, c, u0, y, max_m=4):
    """Exact T(y), T'(y), ..., T^(max_m)(y) from Koenigs series."""
    ln_l = mp.log(lam)
    M = len(c) - 1
    z = u0 * (lam ** y)
    res = [L] + [mp.mpf('0')] * max_m
    zp = mp.mpf('1')
    for k in range(1, M + 1):
        zp *= z
        term = c[k] * zp
        res[0] += term
        for m in range(1, max_m + 1):
            res[m] += term * ((k * ln_l) ** m)
    return res


def I_m_T_series(L, lam, c, u0, y, m):
    """Exact I_0^m[T](y) from Koenigs series."""
    ln_l = mp.log(lam)
    M = len(c) - 1
    z = u0 * (lam ** y)
    total = L * (y ** m) / mp.factorial(m)
    # Term-by-term: c_k u0^k * [lam^{ky}/(k ln lam)^m - sum_{j=0}^{m-1} y^j/(j! (k ln lam)^{m-j})]
    u0p = mp.mpf('1')
    zp = mp.mpf('1')
    for k in range(1, M + 1):
        u0p *= u0
        zp *= z
        kl = k * ln_l
        poly = mp.fsum((y ** j) / (mp.factorial(j) * (kl ** (m - j))) for j in range(m))
        total += c[k] * (zp / (kl ** m) - u0p * poly)
    return total


# Verify BOTH branches: lower concave (e_C < x0 < x1 < w1) and upper convex (x3 < x0 < 2*w1)
branches = [
    ("lower_concave", x1_bi, (e_C_bi + 4 * x1_bi) / 5, [1, -1, 1, -1]),
    ("upper_convex",  x3_bi, x3_bi + mp.mpf('0.03'), [-1, 1, -1, 1]),
]

for bname, L_b, x0_b, expected_signs in branches:
    lam_b, c_b = build_koenigs_series(L_b, pa_bi, C_bi, M=50)
    u0_b = eval_koenigs_u0(L_b, lam_b, c_b, pa_bi, C_bi, x0_b)
    # Check convergence |u0| < R by checking last term magnitude
    last_term = abs(c_b[-1] * (u0_b ** 50))
    check(f"Koenigs [{bname}] series truncation at y=0 (M=50)", last_term, mp.mpf('1e-26'))

    y_eval = mp.mpf('0.6')
    Td = T_and_derivs(L_b, lam_b, c_b, u0_b, y_eval, 4)
    Td_p1 = T_and_derivs(L_b, lam_b, c_b, u0_b, y_eval + 1, 4)

    # 1. Abel functional equation T(y+1) = f_a(T(y))
    f_Ty = phi_C_inv(Td[0] * pa_bi, C_bi)
    check(f"Koenigs [{bname}] Abel eq T(y+1) = f_a(T(y))", abs(Td_p1[0] - f_Ty), mp.mpf('1e-28'))

    # 2. Exact Elliptic Bell-polynomial shift recursion for m = 1, 2, 3, 4!
    Vp = V_powers_s1(lat_i, q_tet, Td_p1[0], 4)
    a1, a2, a3, a4 = pa_bi * Vp[0], (pa_bi**2) * Vp[1], (pa_bi**3) * Vp[2], (pa_bi**4) * Vp[3]
    bell_1 = a1 * Td[1]
    bell_2 = a1 * Td[2] + a2 * (Td[1]**2)
    bell_3 = a1 * Td[3] + 3 * a2 * Td[1] * Td[2] + a3 * (Td[1]**3)
    bell_4 = a1 * Td[4] + a2 * (4 * Td[1] * Td[3] + 3 * (Td[2]**2)) + 6 * a3 * (Td[1]**2) * Td[2] + a4 * (Td[1]**4)
    for m, bval in enumerate([bell_1, bell_2, bell_3, bell_4], start=1):
        check(f"Bell shift recursion [{bname}] m={m}", abs(Td_p1[m] - bval), mp.mpf('1e-26'))

    # 3. Julia vector field J(x) = u * phi'(u) and autonomous flow (J d/dx)^m(x)
    # At u = u0 * lam^y, J(phi(u)) = u * phi'(u), so (ln lam)^m (J d/dx)^m(x) = (ln lam)^m (u d/du)^m phi(u) = T^(m)(y)!
    # Check J(f_a(x)) = f_a'(x) J(x) directly
    z_y = u0_b * (lam_b ** y_eval)
    z_yp1 = z_y * lam_b
    J_x = z_y * mp.fsum(k * c_b[k] * (z_y ** (k - 1)) for k in range(1, len(c_b)))
    J_fx = z_yp1 * mp.fsum(k * c_b[k] * (z_yp1 ** (k - 1)) for k in range(1, len(c_b)))
    fa_p = pa_bi / phip_el_1(lat_i, q_tet, Td_p1[0])
    check(f"Julia functional eq [{bname}] J(f(x)) = f'(x) J(x)", abs(J_fx - fa_p * J_x), mp.mpf('1e-28'))

    # 4. Dual sign pattern for m = 1, 2, 3, 4
    actual_signs = [1 if Td[m] > 0 else -1 for m in range(1, 5)]
    print(f"  [{bname}] T^(1..4)(0.6) = {[mp.nstr(Td[m], 10) for m in range(1, 5)]}, signs = {actual_signs}")
    check(f"Dual sign pattern [{bname}] m=1..4", mp.mpf('0') if actual_signs == expected_signs else mp.mpf('1'), mp.mpf('0.5'))

    # 5. Iterated height antiderivatives I_0^m[T](y) for m = 1, 2, 3 vs quadrature
    y_int = mp.mpf('1.5')
    for m in range(1, 4):
        ser_val = I_m_T_series(L_b, lam_b, c_b, u0_b, y_int, m)
        quad_val = gl_quad(lambda t: ((y_int - t)**(m - 1)) * T_and_derivs(L_b, lam_b, c_b, u0_b, t, 0)[0],
                           mp.mpf('0'), y_int, gl36) / mp.factorial(m - 1)
        check(f"Iterated height integral I_0^{m}[T](1.5) [{bname}]", abs(ser_val - quad_val), mp.mpf('1e-27'))

# 4B. Exact Derivative Blowup Scaling at Saddle-Node Fold (1/2 - m) & Whitney Cusp (1/3 - m)
def exact_L_derivs_wrt_a(a_val, L_val, C_val):
    """
    Exact d_a^m L(a) for m = 1, 2, 3 using L(a) = Q_C^{-1}(Phi_C(a)),
    with exact analytical derivatives of Q_C(L) = Phi_C(L)/L and Phi_C(a).
    """
    wL = lat_i.wp_derivs(L_val, 2)
    PL = [phi_C(L_val, C_val), (1 - q_tet) + q_tet * wL[0], q_tet * wL[1], q_tet * wL[2]]
    # Q_C(L) = PL[0]/L
    Q1 = (L_val * PL[1] - PL[0]) / (L_val**2)
    Q2 = (L_val**2 * PL[2] - 2 * L_val * PL[1] + 2 * PL[0]) / (L_val**3)
    Q3 = (L_val**3 * PL[3] - 3 * L_val**2 * PL[2] + 6 * L_val * PL[1] - 6 * PL[0]) / (L_val**4)
    # Inverse derivatives of Q_C at w = Q_C(L):
    # g1 = 1/Q1, g2 = -Q2/Q1^3, g3 = (3 Q2^2 - Q1 Q3)/Q1^5
    g1 = 1 / Q1
    g2 = -Q2 / (Q1**3)
    g3 = (3 * Q2**2 - Q1 * Q3) / (Q1**5)

    wa = lat_i.wp_derivs(a_val, 2)
    Pa1 = (1 - q_tet) + q_tet * wa[0]
    Pa2 = q_tet * wa[1]
    Pa3 = q_tet * wa[2]

    L1 = g1 * Pa1
    L2 = g1 * Pa2 + g2 * (Pa1**2)
    L3 = g1 * Pa3 + 3 * g2 * Pa1 * Pa2 + g3 * (Pa1**3)
    return [L1, L2, L3]


# Saddle-node fold blowup at a_high (x_*^- < w1, approaching from below: a = a_high - eps, sigma = -1)
eps_fold = mp.mpf('1e-10')
a_nf = a_high - eps_fold
L_nf = mp.findroot(lambda x: Q_C_fn(x, C_bi) - phi_C(a_nf, C_bi), (e_C_bi + mp.mpf('1e-4'), x_fold_m),
                   solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
L_nf_d = exact_L_derivs_wrt_a(a_nf, L_nf, C_bi)
Ppp_fold = q_tet * lat_i.wpp(x_fold_m)
K_fold = mp.sqrt(2 * x_fold_m * phip_el_1(lat_i, q_tet, a_high) / abs(Ppp_fold))
# Lower branch x1(a) < x_*^- has sign = -1 on (L - x_*^-), sigma = -1:
# d_a^m L = (-1) * (-1)^m * K_fold * (-1)^{m-1} (2m-3)!! / 2^m * eps^{1/2 - m} = + K_fold * (2m-3)!! / 2^m * eps^{1/2-m}
dfact_fold = [1, 1, 3]
for m in range(1, 4):
    pred = K_fold * mp.mpf(dfact_fold[m - 1]) / (mp.mpf(2)**m) * (eps_fold ** (mp.mpf('0.5') - m))
    ratio = L_nf_d[m - 1] / pred
    check(f"Saddle-node fold d_a^{m} L(a) ~ eps^(1/2 - {m}) leading constant", abs(ratio - 1), mp.mpf('1e-4'))

# Whitney cusp blowup at C = C_cusp, a_cusp = w1 = 1, L(a_cusp) = w1 = 1
a_cusp = lat_i.w1  # exact when w1 = 1 since Phi_{C_cusp}(w1) = C_cusp = Phi'(w1)
Pppp_cusp = q_tet * lat_i.wp_derivs(lat_i.w1, 2)[2]
K_cusp = (6 * lat_i.w1 * phip_el_1(lat_i, q_tet, a_cusp) / Pppp_cusp) ** (mp.mpf('1') / 3)
eps_cusp = mp.mpf('1e-12')
a_nc = a_cusp + eps_cusp
L_nc = mp.findroot(lambda x: Q_C_fn(x, C_cusp) - phi_C(a_nc, C_cusp), (lat_i.w1, mp.mpf('1.2')),
                   solver='illinois', tol=mp.mpf('1e-29'), maxsteps=60)
L_nc_d = exact_L_derivs_wrt_a(a_nc, L_nc, C_cusp)
# Check L - w1 ~ K_cusp * eps^{1/3}
check("Whitney cusp L(a) - w1 ~ K_cusp * eps^(1/3)",
      abs((L_nc - lat_i.w1) / (K_cusp * (eps_cusp**(mp.mpf('1')/3))) - 1), mp.mpf('1e-3'))
cusp_pref = [mp.mpf('1')/3, -mp.mpf('2')/9, mp.mpf('10')/27]
for m in range(1, 4):
    pred_c = K_cusp * cusp_pref[m - 1] * (eps_cusp ** (mp.mpf('1')/3 - m))
    ratio_c = L_nc_d[m - 1] / pred_c
    check(f"Whitney cusp d_a^{m} L(a) ~ eps^(1/3 - {m}) leading constant", abs(ratio_c - 1), mp.mpf('1e-3'))


# =============================================================================
# GROUP 5: PART IV - All-Order Bernoulli-CGF Law & Higher Stolarsky / Beta Averages
# =============================================================================
print("\n=== GROUP 5: Bernoulli-CGF Identity & Higher Stolarsky / Beta Averages ===")

# 5A. Exact SymPy proof of all-order Bernoulli-CGF Taylor-remainder identity for m = 1..5
s_sym, th_sym, q_sym = sp.symbols('s theta q', real=True)
t_sym = sp.Symbol('t', real=True)
Kq_t = sp.log((1 - q_sym) + q_sym * sp.exp(t_sym))
Kq_derivs = [Kq_t]
for j in range(1, 7):
    Kq_derivs.append(sp.simplify(sp.diff(Kq_derivs[-1], t_sym)))

lnF_sym = Kq_t.subs(t_sym, s_sym * th_sym) / s_sym
d_lnF = lnF_sym
for m in range(1, 6):
    d_lnF = sp.diff(d_lnF, s_sym)
    taylor_sum = ((-1)**m) * sp.factorial(m) / (s_sym**(m + 1)) * sum(
        ((-s_sym * th_sym)**j) / sp.factorial(j) * Kq_derivs[j].subs(t_sym, s_sym * th_sym)
        for j in range(m + 1))
    check_sym(f"SymPy d_s^{m} ln F == (-1)^{m} {m}!/s^{m+1} sum Taylor(K_q)", d_lnF - taylor_sum)

    # Exact parameter parity dualities:
    # d_s^m ln F_{s, 1-q}(e^theta) == (-1)^{m-1} d_s^m ln F_{-s, q}(e^theta)
    # d_s^m ln F_{s, q}(e^{-theta}) == (-1)^{m-1} d_s^m ln F_{-s, q}(e^theta)
    check_sym(f"SymPy parity duality (q <-> 1-q, s <-> -s) m={m}",
              taylor_sum.subs(q_sym, 1 - q_sym) - ((-1)**(m - 1)) * taylor_sum.subs(s_sym, -s_sym))
    check_sym(f"SymPy parity duality (theta <-> -theta, s <-> -s) m={m}",
              taylor_sum.subs(th_sym, -th_sym) - ((-1)**(m - 1)) * taylor_sum.subs(s_sym, -s_sym))

# 5B. mpmath 30-digit verification of singularity-free integral d_s^m ln F = int_0^theta u^m K_q^{(m+1)}(s u) du
q_cgf = mp.mpf('0.35')
th_cgf = mp.mpf('1.1')
s_cgf = mp.mpf('0.7')

# Lambdify K_q^{(j)}(t) for exact fast mpmath evaluation
Kq_num_fns = [sp.lambdify((q_sym, t_sym), expr, modules='mpmath') for expr in Kq_derivs]

for m in range(1, 5):
    # Algebraic Taylor-remainder sum
    alg_val = ((-1)**m) * mp.factorial(m) / (s_cgf**(m + 1)) * mp.fsum(
        ((-s_cgf * th_cgf)**j) / mp.factorial(j) * Kq_num_fns[j](q_cgf, s_cgf * th_cgf)
        for j in range(m + 1))
    # Singularity-free integral
    int_val = gl_quad(lambda u: (u ** m) * Kq_num_fns[m + 1](q_cgf, s_cgf * u),
                      mp.mpf('0'), th_cgf, gl36)
    check(f"Singularity-free integral d_s^{m} ln F at s=0.7", abs(alg_val - int_val), mp.mpf('1e-28'))

    # Exact s = 0 cumulant limit: theta^{m+1}/(m+1) * kappa_{m+1}(Bern(q))
    cum_val = (th_cgf**(m + 1)) / (m + 1) * Kq_num_fns[m + 1](q_cgf, mp.mpf('0'))
    int_s0 = gl_quad(lambda u: (u ** m) * Kq_num_fns[m + 1](q_cgf, mp.mpf('0')),
                     mp.mpf('0'), th_cgf, gl24)
    check(f"Cumulant limit d_s^{m} ln F|_{{s=0}} == theta^{m+1}/(m+1) kappa_{m+1}", abs(cum_val - int_s0), mp.mpf('1e-29'))

# 5C. Fast exact SymPy proof of Beta-weighted reflection uniqueness & defect (t^1..t^4)
a_b, b_b = sp.symbols('a b', positive=True)
# Direct coefficient-by-coefficient polynomial arithmetic mod t^5 (no slow sp.simplify!)
kappas = [None] + [sp.expand(Kq_derivs[n].subs(t_sym, 0)) for n in range(1, 5)]
L_c = [sp.Integer(0)] + [sp.expand(kappas[n] * (s_sym**(n - 1)) / sp.factorial(n)) for n in range(1, 5)]

def poly_mul4(p, q_p):
    return [sp.expand(sum(p[j] * q_p[k - j] for j in range(k + 1))) for k in range(5)]

# F_c = coefficients of exp(L(t)) mod t^5
F_c = [sp.Integer(1)] + [sp.Integer(0)] * 4
L_pow = [sp.Integer(1)] + [sp.Integer(0)] * 4
for r in range(1, 5):
    L_pow = poly_mul4(L_pow, L_c)
    for k in range(5):
        F_c[k] = sp.expand(F_c[k] + L_pow[k] / sp.factorial(r))

def beta_avg(expr_q, ap, bp):
    poly = sp.Poly(sp.expand(expr_q), q_sym)
    res = sp.Integer(0)
    for (k,), coeff in poly.terms():
        mom = sp.Integer(1)
        for j in range(k):
            mom *= (ap + j) / (ap + bp + j)
        res += coeff * mom
    return sp.cancel(res)

B_ab_c = [beta_avg(F_c[k], a_b, b_b) for k in range(5)]
s_dual = -2 / (a_b + b_b) - s_sym
B_ba_c = [sp.cancel(beta_avg(F_c[k], b_b, a_b).subs(s_sym, s_dual)) for k in range(5)]
exp_mt_c = [sp.Integer((-1)**k) / sp.factorial(k) for k in range(5)]

prod1 = [sp.cancel(sum(B_ab_c[j] * B_ba_c[k - j] for j in range(k + 1))) for k in range(5)]
prod_c = [sp.cancel(sum(prod1[j] * exp_mt_c[k - j] for j in range(k + 1))) for k in range(5)]

check_sym("SymPy Beta-Stolarsky product [t^1] == 0", sp.cancel(prod_c[1]))
check_sym("SymPy Beta-Stolarsky product [t^2] == 0", sp.cancel(prod_c[2]))
c3_exact = -a_b * b_b * (a_b - b_b) * ((a_b + b_b) * s_sym + 1) / (3 * (a_b + b_b)**3 * (a_b + b_b + 1) * (a_b + b_b + 2))
check_sym("SymPy Beta-Stolarsky product [t^3] exact formula", sp.cancel(prod_c[3] - c3_exact))
c4_sym_exact = -(a_b - 1) * (2 * a_b * s_sym + 1)**2 / (96 * a_b * (2 * a_b + 1)**2 * (2 * a_b + 3))
check_sym("SymPy symmetric (a=b) Beta-Stolarsky [t^4] exact formula",
          sp.cancel(prod_c[4].subs(b_b, a_b) - c4_sym_exact))

# 5D. mpmath 30-digit verification of S^(m)_s(w), Beta-2F1, weight-swap duality, & universal geometric collapse
w_t = mp.mpf('2.7')
s_t = mp.mpf('0.6')


def S_m_closed(m, s, w):
    X = w ** s
    # Exact closed form:
    # m! s^m / prod_{l=1}^m (1+l*s) * w^{ms+1}/(X-1)^m - sum_{j=1}^m (m!/(m-j)!) s^j/prod_{l=1}^j(1+l*s) * 1/(X-1)^j
    prod_full = mp.mpf('1')
    for l in range(1, m + 1):
        prod_full *= (1 + l * s)
    term1 = mp.factorial(m) * (s ** m) / prod_full * (w ** (m * s + 1)) / ((X - 1) ** m)
    sub = mp.mpf('0')
    pj = mp.mpf('1')
    for j in range(1, m + 1):
        pj *= (1 + j * s)
        sub += (mp.factorial(m) / mp.factorial(m - j)) * (s ** j) / pj / ((X - 1) ** j)
    return term1 - sub


for m in range(1, 5):
    sm_c = S_m_closed(m, s_t, w_t)
    sm_q = m * gl_quad(lambda q: ((1 - q)**(m - 1)) * (((1 - q) + q * (w_t**s_t))**(1 / s_t)),
                       mp.mpf('0'), mp.mpf('1'), gl36)
    sm_2f1 = mp.hyp2f1(-1 / s_t, mp.mpf('1'), mp.mpf(m + 1), 1 - w_t**s_t)
    check(f"S^({m})_s(w) closed form vs quadrature", abs(sm_c - sm_q), mp.mpf('1e-28'))
    check(f"S^({m})_s(w) == 2F1(-1/s, 1; m+1; 1 - w^s)", abs(sm_c - sm_2f1), mp.mpf('1e-28'))

# Universal Beta geometric collapse B_{a,b}(-1/(a+b); w) = w^{a/(a+b)} & weight-swap B_{a,b}(s;w) = w B_{b,a}(s;w^{-1})
for (av, bv) in [(mp.mpf('1'), mp.mpf('2')), (mp.mpf('1'), mp.mpf('3')),
                 (mp.mpf('2'), mp.mpf('3')), (mp.mpf('2'), mp.mpf('2'))]:
    s_col = -mp.mpf('1') / (av + bv)
    B_col_q = gl_quad(lambda q: (q**(av - 1)) * ((1 - q)**(bv - 1)) * (((1 - q) + q * (w_t**s_col))**(1 / s_col)),
                      mp.mpf('0'), mp.mpf('1'), gl36) / mp.beta(av, bv)
    exact_col = w_t ** (av / (av + bv))
    check(f"Universal geometric collapse B_{{{av},{bv}}}(-1/(a+b); w) == w^(a/(a+b))",
          abs(B_col_q - exact_col), mp.mpf('1e-28'))

    # Weight-swap duality at s = 0.6
    B_ab_w = mp.hyp2f1(-1 / s_t, av, av + bv, 1 - w_t**s_t)
    B_ba_inv = mp.hyp2f1(-1 / s_t, bv, av + bv, 1 - w_t**(-s_t))
    check(f"Weight-swap duality B_{{{av},{bv}}}(s;w) == w B_{{{bv},{av}}}(s;1/w)",
          abs(B_ab_w - w_t * B_ba_inv), mp.mpf('1e-28'))

# Explicit reflection defect check (confirming [NULL] for m >= 2 and a = b = 2)
B_12 = mp.hyp2f1(-1 / s_t, mp.mpf('1'), mp.mpf('3'), 1 - w_t**s_t)
s_d12 = -mp.mpf('2') / 3 - s_t
B_21 = mp.hyp2f1(-1 / s_d12, mp.mpf('2'), mp.mpf('3'), 1 - w_t**s_d12)
defect_12 = abs(B_12 * B_21 - w_t)
B_22 = mp.hyp2f1(-1 / s_t, mp.mpf('2'), mp.mpf('4'), 1 - w_t**s_t)
s_d22 = -mp.mpf('1') / 2 - s_t
B_22d = mp.hyp2f1(-1 / s_d22, mp.mpf('2'), mp.mpf('4'), 1 - w_t**s_d22)
defect_22 = abs(B_22 * B_22d - w_t)
print(f"  Reflection defect at w=2.7, s=0.6: |B_{{1,2}}*B_{{2,1}} - w| = {mp.nstr(defect_12, 8)} (>0), "
      f"|B_{{2,2}}*B_{{2,2}} - w| = {mp.nstr(defect_22, 8)} (>0)")
check("Reflection defect strictly nonzero for (1,2) and (2,2)",
      mp.mpf('0') if (defect_12 > mp.mpf('1e-3') and defect_22 > mp.mpf('1e-4')) else mp.mpf('1'), mp.mpf('0.5'))

elapsed = time.perf_counter() - t0
print(f"\n=== ALL {checks_passed}/{checks_total} CHECKS PASSED in {elapsed:.2f}s ===")
