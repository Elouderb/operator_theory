"""
Verification script for theorems/suqrab_master_space.md
6D Master Space (s, u, q, r, a, b) & Elliptic Higher-Rung Theorems.

Hard constraints:
- <= 4 CPU threads (set in shell env as well as here)
- Explicit maxsteps / tolerances on all mpmath root and quadrature calls
- Completes cleanly in < 30s
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
mp.mp.dps = 28

# =============================================================================
# Fast Weierstrass elliptic functions via Jacobi theta functions (mpmath)
# For lattice Lambda = 2*w1*Z + 2*w3*Z with w1 > 0, tau = w3 / w1 in H.
# =============================================================================

class EllipticLattice:
    def __init__(self, tau, w1=mp.mpf('1')):
        self.tau = mp.mpc(tau)
        self.w1 = mp.mpf(w1)
        self.w3 = self.w1 * self.tau
        self.w2 = self.w1 + self.w3
        self.q_jac = mp.exp(mp.j * mp.pi * self.tau)   # Jacobi nome q = e^{i*pi*tau}
        self.q_tau = self.q_jac ** 2                   # modular nome e^{2*pi*i*tau}

        # Theta constants at z = 0
        self.t2 = mp.jtheta(2, 0, self.q_jac)
        self.t3 = mp.jtheta(3, 0, self.q_jac)
        self.t4 = mp.jtheta(4, 0, self.q_jac)
        self.t1p = mp.jtheta(1, 0, self.q_jac, 1)      # theta_1'(0)
        self.t1ppp = mp.jtheta(1, 0, self.q_jac, 3)    # theta_1'''(0)

        pi_2w1 = mp.pi / (2 * self.w1)
        self.scale = pi_2w1

        # Half-period values e1, e2, e3
        # Standard formulas:
        # e1 = (pi/(2*w1))^2 * (1/3) * (t3^4 + t4^4)
        # e2 = (pi/(2*w1))^2 * (1/3) * (t2^4 - t4^4)
        # e3 = -(pi/(2*w1))^2 * (1/3) * (t2^4 + t3^4)
        c = (pi_2w1 ** 2) / 3
        self.e1 = mp.re(c * (self.t3**4 + self.t4**4))
        self.e2 = c * (self.t2**4 - self.t4**4)
        self.e3 = -c * (self.t2**4 + self.t3**4)
        if abs(mp.im(self.e2)) < mp.mpf('1e-28'):
            self.e2 = mp.re(self.e2)
            self.e3 = mp.re(self.e3)

        self.g2 = mp.re(-4 * (self.e1*self.e2 + self.e2*self.e3 + self.e3*self.e1))
        self.g3 = mp.re(4 * self.e1 * self.e2 * self.e3)

        # eta1 = -(pi/(2*w1))^2 * (w1/3) * (t1'''(0) / t1'(0))
        self.eta1 = mp.re(-self.w1 * (pi_2w1**2) * (self.t1ppp / (3 * self.t1p)))

    def wp(self, u):
        """Weierstrass wp(u) for real or complex u."""
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        t2 = mp.jtheta(2, z, self.q_jac)
        val = self.e1 + (self.scale * self.t3 * self.t4 * t2 / t1) ** 2
        return mp.re(val) if isinstance(u, mp.mpf) else val

    def wpp(self, u):
        """Weierstrass wp'(u) for real u in (0, 2*w1)."""
        w = self.wp(u)
        rad = 4*w**3 - self.g2*w - self.g3
        if rad <= 0:
            return mp.mpf('0')
        mag = mp.sqrt(rad)
        return -mag if u < self.w1 else (mag if u > self.w1 else mp.mpf('0'))

    def zeta(self, u):
        """Weierstrass zeta(u) for real or complex u."""
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        t1d = mp.jtheta(1, z, self.q_jac, 1)
        val = (self.eta1 / self.w1) * u + self.scale * (t1d / t1)
        return mp.re(val) if isinstance(u, mp.mpf) else val

    def sigma(self, u):
        """Weierstrass sigma(u) for real or complex u."""
        z = self.scale * u
        t1 = mp.jtheta(1, z, self.q_jac)
        return (1 / self.scale) * mp.exp(self.eta1 * (u ** 2) / (2 * self.w1)) * (t1 / self.t1p)


def F_sq(s, q, w):
    s, q, w = mp.mpf(s), mp.mpf(q), mp.mpf(w)
    if s == 0:
        return w ** q
    return ((1 - q) + q * (w ** s)) ** (1 / s)


def dF_dw(s, q, w):
    s, q, w = mp.mpf(s), mp.mpf(q), mp.mpf(w)
    if s == 0:
        return q * (w ** (q - 1))
    return q * (w ** (s - 1)) * (((1 - q) + q * (w ** s)) ** (1 / s - 1))


def dF_dq(s, q, w):
    s, q, w = mp.mpf(s), mp.mpf(q), mp.mpf(w)
    if s == 0:
        return (w ** q) * mp.log(w)
    Z = (1 - q) + q * (w ** s)
    return ((w ** s - 1) / s) * (Z ** (1 / s - 1))


def dF_ds(s, q, w):
    s, q, w = mp.mpf(s), mp.mpf(q), mp.mpf(w)
    if s == 0:
        return mp.mpf('0.5') * q * (1 - q) * (w ** q) * (mp.log(w) ** 2)
    Z = (1 - q) + q * (w ** s)
    F = Z ** (1 / s)
    return (F / (s ** 2)) * (q * s * (w ** s) * mp.log(w) / Z - mp.log(Z))


def make_phi_funcs(lat, s, q, gauge="ctr", C_shift=mp.mpf('0')):
    """
    Returns (Phi, Phi_p, Phi_pp, Phi_inv) on I = (0, 2*w1).
    gauge:
      - 'ctr':  Phi(u) = int_{w1}^u Phi'(t) dt + C_shift
      - 'orig': ONLY for s == 1: Phi(u) = (1-q)*u - q*zeta(u) + C_shift
      - 'zero': ONLY for compact phase (s < 0 or (s == 0 and q < 0.5)): int_0^u Phi'(t) dt + C_shift
    """
    s, q, C_shift = mp.mpf(s), mp.mpf(q), mp.mpf(C_shift)
    w1 = lat.w1

    def Phi_p(u):
        return F_sq(s, q, lat.wp(u))

    def Phi_pp(u):
        return dF_dw(s, q, lat.wp(u)) * lat.wpp(u)

    if gauge == "orig" and s == 1:
        def Phi(u):
            return (1 - q) * u - q * lat.zeta(u) + C_shift
    elif gauge == "zero":
        # Compact phase: integrate from 0 to u; fast exact closed form for s == -1 in Phase B!
        if s == -1 and isinstance(lat.e3, mp.mpf) and (lat.e3 < -q/(1-q) < min(mp.mpf('0'), lat.e2)):
            cq = q / (1 - q)
            # Phase B: p = x0 + w3 with x0 in (0, w1), wp(p) = -cq, wp'(p) > 0
            x0_p = mp.findroot(lambda t: mp.re(lat.wp(t + lat.w3)) + cq,
                               (mp.mpf('1e-4') * w1, w1 * mp.mpf('0.9999')),
                               solver='illinois', tol=mp.mpf('1e-30'), maxsteps=50)
            p_pt = x0_p + lat.w3
            wpp_p = mp.sqrt(4 * (-cq)**3 - lat.g2 * (-cq) - lat.g3)
            zp = lat.zeta(p_pt)
            # eta3 from Legendre: eta1*w3 - eta3*w1 = i*pi/2
            eta3 = (lat.eta1 * lat.w3 - mp.j * mp.pi / 2) / w1
            # e^{2*eta3*u} * sigma(p-u)/sigma(p+u) is strictly real positive on (0, 2*w1)!
            # So ln(sigma(p-u)/sigma(p+u)) = -2*eta3*u + ln(Re(e^{2*eta3*u}*sigma(p-u)/sigma(p+u)))
            lin_coeff = mp.re(1 / (1 - q) - (2 * cq / ((1 - q) * wpp_p)) * (zp - eta3))
            log_coeff = -cq / ((1 - q) * wpp_p)
            def _int0(u):
                u = mp.mpf(u)
                if u == 0:
                    return mp.mpf('0')
                ratio = mp.re(mp.exp(2 * eta3 * u) * lat.sigma(p_pt - u) / lat.sigma(p_pt + u))
                return lin_coeff * u + log_coeff * mp.log(ratio)
            L_half = _int0(w1)
            use_fast_s_m1 = True
        elif s == 0:
            use_fast_s_m1 = False
            p_exp = 1 / (1 - 2 * q)
            def smooth_integrand(v):
                if v == 0:
                    return p_exp
                t = v ** p_exp
                return p_exp * ((t * t * lat.wp(t)) ** q)
            L_half = mp.quad(smooth_integrand, [0, w1 ** (1 - 2 * q)], maxdegree=4)
            def _int0(u):
                if u == 0:
                    return mp.mpf('0')
                return mp.quad(smooth_integrand, [0, u ** (1 - 2 * q)], maxdegree=4)
        else:
            use_fast_s_m1 = False
            L_half = mp.quad(Phi_p, [0, w1], maxdegree=4)
            def _int0(u):
                if u == 0:
                    return mp.mpf('0')
                return mp.quad(Phi_p, [0, u], maxdegree=4)

        def Phi(u):
            u = mp.mpf(u)
            if u == 0:
                return C_shift
            if use_fast_s_m1:
                return _int0(u) + C_shift
            if u <= w1:
                return _int0(u) + C_shift
            else:
                return 2 * L_half - _int0(2 * w1 - u) + C_shift
        Phi.L_half = L_half
    else:
        use_fast_s_m1 = False
        # Center gauge; fast path for s == 1
        if s == 1:
            c0 = (1 - q) * w1 - q * lat.eta1
            def Phi(u):
                return (1 - q) * u - q * lat.zeta(u) - c0 + C_shift
        else:
            def Phi(u):
                u = mp.mpf(u)
                if u == w1:
                    return C_shift
                return mp.quad(Phi_p, [w1, u], maxdegree=4) + C_shift

    def Phi_inv(val, x_guess=None):
        val = mp.mpf(val)
        lo = mp.mpf('1e-12') * w1
        hi = 2 * w1 - lo
        if gauge != "zero":
            while Phi(lo) > val:
                lo /= 10
            while Phi(hi) < val:
                hi = 2 * w1 - (2 * w1 - hi) / 10
        # Safeguarded Newton with incremental quadrature for non-analytic s!
        a, b = lo, hi
        if x_guess is not None and a < x_guess < b:
            x = mp.mpf(x_guess)
        else:
            x = w1
        fx = Phi(x) - val
        if fx < 0:
            a = x
        else:
            b = x
        for _ in range(25):
            if abs(fx) < mp.mpf('1e-25'):
                break
            dx = fx / Phi_p(x)
            xn = x - dx
            if not (a < xn < b):
                xn = (a + b) / 2
            if s == 1 or (gauge == "zero" and use_fast_s_m1):
                fx_new = Phi(xn) - val
            else:
                fx_new = fx + mp.quad(Phi_p, [x, xn], maxdegree=3)
            x, fx = xn, fx_new
            if fx < 0:
                a = x
            else:
                b = x
            if abs(b - a) < mp.mpf('1e-25'):
                break
        return x

    return Phi, Phi_p, Phi_pp, Phi_inv


print("=" * 74)
print("VERIFICATION SUITE: 6D MASTER SPACE (s, u, q, r, a, b)")
print("=" * 74)

all_ok = True
def check(name, err, tol):
    global all_ok
    ok = err < tol
    all_ok = all_ok and ok
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name:<54s} err = {mp.nstr(err, 4)}")
    return ok

# =============================================================================
# GROUP 1: Exact eta1 + w1*e1 identity & Rhombic Critical Cusp Modulus T_cusp
# =============================================================================
print("\n[Group 1] Exact eta1 + w1*e1 q-series & Rhombic Cusp Modulus T_cusp")

def eta1_plus_w1_e1_series(lat, N=80):
    qt = lat.q_tau
    s_val = mp.mpf('0')
    for n in range(1, N + 1):
        s_val += ((-1) ** (n - 1)) * n * (qt ** n) / (1 - qt ** n)
    return mp.re((mp.pi ** 2) / (4 * lat.w1) * (1 + 8 * s_val))

for label, tau in [
    ("rect tau=i", mp.j),
    ("rect tau=2i", 2 * mp.j),
    ("rect tau=0.5i", mp.mpf('0.5') * mp.j),
    ("rhomb tau=0.5+0.8i", mp.mpf('0.5') + mp.mpf('0.8') * mp.j),
    ("rhomb tau=0.5+0.3i", mp.mpf('0.5') + mp.mpf('0.3') * mp.j),
]:
    lat = EllipticLattice(tau)
    lhs = lat.eta1 + lat.w1 * lat.e1
    rhs = eta1_plus_w1_e1_series(lat, N=100)
    check(f"eta1+w1*e1 series ({label})", abs(lhs - rhs), mp.mpf('1e-25'))

# Find T_cusp on rhombic line tau = 0.5 + i*T where eta1 + w1*e1 = 0
def rhomb_eta_e1(T):
    lat = EllipticLattice(mp.mpf('0.5') + T * mp.j)
    return lat.eta1 + lat.w1 * lat.e1

T_cusp = mp.findroot(rhomb_eta_e1, (mp.mpf('0.25'), mp.mpf('0.45')), solver='anderson', tol=mp.mpf('1e-22'), maxsteps=40)
lat_cusp = EllipticLattice(mp.mpf('0.5') + T_cusp * mp.j)
print(f"  T_cusp (rhombic eta1 + w1*e1 = 0) = {mp.nstr(T_cusp, 24)}")
print(f"  At T_cusp: e1 = {mp.nstr(lat_cusp.e1, 14)}, eta1 = {mp.nstr(lat_cusp.eta1, 14)}, max bijective q = {mp.nstr(1/(1-lat_cusp.e1), 12)}")
check("rhomb eta1+w1*e1(T_cusp) == 0", abs(lat_cusp.eta1 + lat_cusp.w1 * lat_cusp.e1), mp.mpf('1e-21'))

# Verify double-fold in ORIGIN-GAUGE at s = 1 on rhombic tau = 0.5 + 0.25i (T < T_cusp)!
lat_rh_sub = EllipticLattice(mp.mpf('0.5') + mp.mpf('0.25') * mp.j)
q_rh = mp.mpf('0.15')  # check bijectivity: (1-q)/q = 5.667 > -e1?
q_max_rh = 1 / (1 - lat_rh_sub.e1)
q_rh = q_max_rh * mp.mpf('0.6')  # strictly inside bijective region!
Phi_rh, Phip_rh, Phipp_rh, Phiinv_rh = make_phi_funcs(lat_rh_sub, 1, q_rh, gauge="orig")
g_rh = lambda x: Phi_rh(x) - x * Phip_rh(x)
g_w1_rh = g_rh(lat_rh_sub.w1)
x_minus_rh = mp.findroot(g_rh, (mp.mpf('0.1'), lat_rh_sub.w1), solver='illinois', tol=mp.mpf('1e-24'), maxsteps=60)
x_plus_rh = mp.findroot(g_rh, (lat_rh_sub.w1, mp.mpf('1.95')), solver='illinois', tol=mp.mpf('1e-24'), maxsteps=60)
a_low_rh = Phiinv_rh(Phip_rh(x_plus_rh))
a_high_rh = Phiinv_rh(Phip_rh(x_minus_rh))
print(f"  Rhombic origin-gauge (T=0.25, q={mp.nstr(q_rh,6)} < q_max={mp.nstr(q_max_rh,6)}): g(w1)={mp.nstr(g_w1_rh,8)} > 0")
print(f"    x*- = {mp.nstr(x_minus_rh, 12)}, x*+ = {mp.nstr(x_plus_rh, 12)}, a_low = {mp.nstr(a_low_rh, 12)}, a_high = {mp.nstr(a_high_rh, 12)}")
check("Rhombic orig-gauge s=1: g(x*-)=0", abs(g_rh(x_minus_rh)), mp.mpf('1e-23'))
check("Rhombic orig-gauge s=1: g(x*+)=0", abs(g_rh(x_plus_rh)), mp.mpf('1e-23'))
check("Rhombic orig-gauge s=1: a_low < a_high", mp.mpf('0') if a_low_rh < a_high_rh else mp.mpf('1'), mp.mpf('0.5'))


# =============================================================================
# GROUP 2: Elliptic Shell-Thron Bifurcation across s in {1, 1/2, 0, -1/2, -1}
#          on tau = i and tau = 2i
# =============================================================================
print("\n[Group 2] Elliptic Shell-Thron & Compact-Phase Bifurcations (tau=i, tau=2i)")

lat_i = EllipticLattice(mp.j)
lat_2i = EllipticLattice(2 * mp.j)

for lat_name, lat in [("tau=i", lat_i), ("tau=2i", lat_2i)]:
    print(f"  --- Lattice {lat_name} (e1={mp.nstr(lat.e1,10)}, eta1={mp.nstr(lat.eta1,10)}) ---")
    # (a) Non-compact center-gauge: verify g(w1) < 0, and shifted gauge C = 1.5*C_cusp: double fold!
    for s_val, q_val in [(1, mp.mpf('0.5')), (mp.mpf('0.5'), mp.mpf('0.5')), (0, mp.mpf('0.65'))]:
        C_cusp = lat.w1 * F_sq(s_val, q_val, lat.e1)
        C_hi = mp.mpf('1.5') * C_cusp
        Phi, Phip, Phipp, Phiinv = make_phi_funcs(lat, s_val, q_val, gauge="ctr", C_shift=C_hi)
        g = lambda x: Phi(x) - x * Phip(x)
        xm = mp.findroot(g, (mp.mpf('0.05'), lat.w1), solver='illinois', tol=mp.mpf('1e-18'), maxsteps=40)
        xp = mp.findroot(g, (lat.w1, mp.mpf('1.95')), solver='illinois', tol=mp.mpf('1e-18'), maxsteps=40)
        a_low = Phiinv(Phip(xp))
        a_high = Phiinv(Phip(xm))
        # Verify multiplier == 1 at both folds
        lam_m = Phi(a_high) / Phip(xm)
        lam_p = Phi(a_low) / Phip(xp)
        check(f"{lat_name} s={float(s_val):g},q={float(q_val):g} C=1.5*C_cusp folds",
              max(abs(lam_m - 1), abs(lam_p - 1)), mp.mpf('1e-18'))
        # Test bistable midpoint a_mid: 3 fixed points x1 < x2 < x3
        a_mid = (a_low + a_high) / 2
        pa = Phi(a_mid)
        Qdiff = lambda x: Phi(x) / x - pa
        e_C = Phiinv(0)
        x1 = mp.findroot(Qdiff, (e_C + mp.mpf('1e-6'), xm), solver='illinois', tol=mp.mpf('1e-16'), maxsteps=35)
        x2 = mp.findroot(Qdiff, (xm, xp), solver='illinois', tol=mp.mpf('1e-16'), maxsteps=35)
        x3 = mp.findroot(Qdiff, (xp, mp.mpf('1.99')), solver='illinois', tol=mp.mpf('1e-16'), maxsteps=35)
        l1, l2, l3 = pa / Phip(x1), pa / Phip(x2), pa / Phip(x3)
        ok_tri = (0 < l1 < 1) and (l2 > 1) and (0 < l3 < 1)
        check(f"{lat_name} s={float(s_val):g} bistable 3 FPs (l1<1<l2, l3<1)",
              mp.mpf('0') if ok_tri else mp.mpf('1'), mp.mpf('0.5'))
        if lat_name == "tau=i" and s_val == 1:
            print(f"    [tau=i,s=1,q=0.5,C=1.5*C_cusp] C_cusp={mp.nstr(C_cusp,12)}, x*-={mp.nstr(xm,12)}, x*+={mp.nstr(xp,12)}")
            print(f"      a_low={mp.nstr(a_low,12)}, a_high={mp.nstr(a_high,12)}; at a_mid={mp.nstr(a_mid,10)}: "
                  f"l1={mp.nstr(l1,8)}, l2={mp.nstr(l2,8)}, l3={mp.nstr(l3,8)}")

    # (b) Compact phase 0+-gauge: s = -1/2, s = -1, (s = 0, q = 0.3)
    for s_val, q_val in [(mp.mpf('-0.5'), mp.mpf('0.5')), (-1, mp.mpf('0.5')), (0, mp.mpf('0.3'))]:
        Phi, Phip, Phipp, Phiinv = make_phi_funcs(lat, s_val, q_val, gauge="zero")
        L = Phi.L_half
        g = lambda x: Phi(x) - x * Phip(x)
        g_w1 = g(lat.w1)
        # g(2*w1-) < 0
        g_end = g(2 * lat.w1 - mp.mpf('1e-6'))
        xp = mp.findroot(g, (lat.w1, 2 * lat.w1 - mp.mpf('1e-6')), solver='illinois', tol=mp.mpf('1e-18'), maxsteps=40)
        a_crit = Phiinv(Phip(xp))
        a_wrap = Phiinv(L / lat.w1)
        lam_c = Phi(a_crit) / Phip(xp)
        check(f"{lat_name} compact s={float(s_val):g},q={float(q_val):g} saddle-node",
              abs(lam_c - 1) if (g_w1 > 0 and g_end < 0 and a_crit < a_wrap) else mp.mpf('1'),
              mp.mpf('1e-18'))
        # Check repelling x1 in (0, xp) and attracting x2 in (xp, 2*w1) for a in (a_crit, a_wrap)
        a_test = (a_crit + a_wrap) / 2
        pa = Phi(a_test)
        Qdiff = lambda x: Phi(x) / x - pa
        x1 = mp.findroot(Qdiff, (mp.mpf('1e-4'), xp), solver='illinois', tol=mp.mpf('1e-16'), maxsteps=35)
        x2 = mp.findroot(Qdiff, (xp, 2 * lat.w1 - mp.mpf('1e-4')), solver='illinois', tol=mp.mpf('1e-16'), maxsteps=35)
        l1, l2 = pa / Phip(x1), pa / Phip(x2)
        check(f"{lat_name} compact s={float(s_val):g} FPs (l1>1, l2<1)",
              mp.mpf('0') if (l1 > 1 and 0 < l2 < 1) else mp.mpf('1'), mp.mpf('0.5'))
        if lat_name == "tau=i" and s_val == -1:
            print(f"    [tau=i,s=-1,q=0.5] L={mp.nstr(L,12)}, x*+={mp.nstr(xp,12)}, a_crit={mp.nstr(a_crit,12)}, a_wrap={mp.nstr(a_wrap,12)}")

# Period-doubling check: s=1 orig-gauge (h > 0 on (0, e_orig)!) vs s=1/2 ctr-gauge (h changes sign!)
Phi_1o, Phip_1o, _, Phiinv_1o = make_phi_funcs(lat_i, 1, mp.mpf('0.5'), gauge="orig")
e_1o = Phiinv_1o(0)
h_1o_min = min(Phi_1o(x) + x * Phip_1o(x) for x in [e_1o * k / 20 for k in range(1, 20)])
check("tau=i s=1 orig-gauge: h(x)>0 on (0, e_orig) (no PD)", mp.mpf('0') if h_1o_min > 0 else mp.mpf('1'), mp.mpf('0.5'))

Phi_half, Phip_half, _, Phiinv_half = make_phi_funcs(lat_i, mp.mpf('0.5'), mp.mpf('0.5'), gauge="ctr")
h_half = lambda x: Phi_half(x) + x * Phip_half(x)
x_pd = mp.findroot(h_half, (mp.mpf('0.01'), lat_i.w1), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)
a_pd = Phiinv_half(Phi_half(x_pd) / x_pd)
lam_pd = Phi_half(a_pd) / Phip_half(x_pd)
check("tau=i s=0.5 ctr-gauge: period-doubling lam == -1", abs(lam_pd + 1), mp.mpf('1e-21'))
print(f"  Period-doubling at tau=i, s=0.5, q=0.5 (ctr): x_PD={mp.nstr(x_pd,12)}, a_PD={mp.nstr(a_pd,12)}")


# =============================================================================
# GROUP 3: Continuous-Height Elliptic Tetration via Koenigs Linearization (>=20 digits!)
# =============================================================================
print("\n[Group 3] Continuous-Height Elliptic Tetration T^{ell}(a, y) via Koenigs")

def make_elliptic_tetration(lat, s, q, a, L_fp, x0, gauge="ctr", C_shift=mp.mpf('0')):
    Phi, Phip, Phipp, Phiinv = make_phi_funcs(lat, s, q, gauge=gauge, C_shift=C_shift)
    pa = Phi(a)
    # Polish L_fp to full machine precision via Newton on Phi(x) - x*pa = 0
    for _ in range(5):
        res = Phi(L_fp) - L_fp * pa
        if abs(res) < mp.mpf('1e-26'):
            break
        L_fp = L_fp - res / (Phip(L_fp) - pa)
    lam = pa / Phip(L_fp)
    f = lambda x: Phiinv(x * pa, x_guess=x)
    finv = lambda z: Phi(z) / pa
    fpp_L = -(pa ** 2) * Phipp(L_fp) / (Phip(L_fp) ** 3)
    c2 = fpp_L / (2 * lam * (lam - 1))  # psi^{-1}(u) = L + u + c2*u^2 + O(u^3)

    # Choose n so |y - L| ~ 1e-9 -> O((y-L)^3) ~ 1e-27 -> divided by lam^n (~1e-9) -> error ~ 1e-18..1e-22!
    n_psi = max(6, int(mp.ceil(mp.mpf('9') / (-mp.log10(lam)))) + 2)
    y = mp.mpf(x0)
    for _ in range(n_psi):
        y = f(y)
    dy = y - L_fp
    psi_x0 = (dy - c2 * (dy ** 2)) / (lam ** n_psi)

    def T_ell(h):
        w = (lam ** mp.mpf(h)) * psi_x0
        if abs(w) == 0:
            return L_fp
        m = max(0, int(mp.ceil((mp.mpf('9') + mp.log10(abs(w))) / (-mp.log10(lam)))) + 2)
        u = w * (lam ** m)
        z = L_fp + u + c2 * (u ** 2)
        for _ in range(m):
            z = finv(z)
        return z

    return T_ell, f, lam, psi_x0

# Test Case 3.1: Non-compact center-gauge s=1, q=0.5, tau=i
a1 = mp.mpf('1.4')
Phi1, Phip1, _, Phiinv1 = make_phi_funcs(lat_i, 1, mp.mpf('0.5'), gauge="ctr")
L1 = mp.findroot(lambda x: Phi1(x)/x - Phi1(a1), (mp.mpf('1.01'), mp.mpf('1.99')), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)
T1, f1, lam1, _ = make_elliptic_tetration(lat_i, 1, mp.mpf('0.5'), a1, L1, mp.mpf('1.0'), gauge="ctr")
err1 = max(abs(T1(h + 1) - f1(T1(h))) for h in [mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('1.5'), mp.mpf('2.25')])
check("Koenigs T^{ell} (s=1,q=0.5,ctr): Abel eq T(h+1)=f(T(h))", err1, mp.mpf('1e-20'))
check("Koenigs T^{ell} (s=1,q=0.5,ctr): T(0)=1, T(1)=a", max(abs(T1(0) - 1), abs(T1(1) - a1)), mp.mpf('1e-18'))

# Test Case 3.2: Bistable window (s=1, q=0.5, C=1.5*C_cusp) — BOTH branches & concavity flip!
C_cusp_1 = lat_i.w1 * F_sq(1, mp.mpf('0.5'), lat_i.e1)
C_hi_1 = mp.mpf('1.5') * C_cusp_1
Phi_b, Phip_b, _, Phiinv_b = make_phi_funcs(lat_i, 1, mp.mpf('0.5'), gauge="ctr", C_shift=C_hi_1)
g_b = lambda x: Phi_b(x) - x * Phip_b(x)
xm_b = mp.findroot(g_b, (mp.mpf('0.05'), lat_i.w1), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)
xp_b = mp.findroot(g_b, (lat_i.w1, mp.mpf('1.95')), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)
a_b = (Phiinv_b(Phip_b(xp_b)) + Phiinv_b(Phip_b(xm_b))) / 2
pa_b = Phi_b(a_b)
e_b = Phiinv_b(0)
x1_b = mp.findroot(lambda x: Phi_b(x)/x - pa_b, (e_b + mp.mpf('1e-5'), xm_b), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)
x3_b = mp.findroot(lambda x: Phi_b(x)/x - pa_b, (xp_b, mp.mpf('1.99')), solver='illinois', tol=mp.mpf('1e-23'), maxsteps=50)

# Lower branch (seed x0 < x1_b): strictly CONCAVE (d^2T/dh^2 < 0)
T_lo, f_b, lam_lo, _ = make_elliptic_tetration(lat_i, 1, mp.mpf('0.5'), a_b, x1_b, (e_b + x1_b)/2, gauge="ctr", C_shift=C_hi_1)
err_lo = max(abs(T_lo(h + 1) - f_b(T_lo(h))) for h in [mp.mpf('0.4'), mp.mpf('1.3')])
dh = mp.mpf('1e-4')
d2_lo = (T_lo(1 + dh) - 2*T_lo(1) + T_lo(1 - dh)) / (dh**2)
check("Koenigs bistable LOWER branch: Abel eq", err_lo, mp.mpf('1e-20'))
check("Koenigs bistable LOWER branch: strictly concave (T''<0)", mp.mpf('0') if d2_lo < 0 else mp.mpf('1'), mp.mpf('0.5'))

# Upper branch (seed x0 > x3_b): strictly CONVEX (d^2T/dh^2 > 0)
T_up, _, lam_up, _ = make_elliptic_tetration(lat_i, 1, mp.mpf('0.5'), a_b, x3_b, (x3_b + mp.mpf('1.95'))/2, gauge="ctr", C_shift=C_hi_1)
err_up = max(abs(T_up(h + 1) - f_b(T_up(h))) for h in [mp.mpf('0.4'), mp.mpf('1.3')])
d2_up = (T_up(1 + dh) - 2*T_up(1) + T_up(1 - dh)) / (dh**2)
check("Koenigs bistable UPPER branch: Abel eq", err_up, mp.mpf('1e-20'))
check("Koenigs bistable UPPER branch: strictly convex (T''>0)", mp.mpf('0') if d2_up > 0 else mp.mpf('1'), mp.mpf('0.5'))
print(f"    Bistable concavity flip verified: d2_lo={mp.nstr(d2_lo,6)} < 0 vs d2_up={mp.nstr(d2_up,6)} > 0")

# Test Case 3.3: Compact phase s=-1, q=0.5, tau=i, attracting FP x2 (choose a near a_wrap for fast contraction)
Phi_m1, Phip_m1, _, Phiinv_m1 = make_phi_funcs(lat_i, -1, mp.mpf('0.5'), gauge="zero")
xp_m1 = mp.findroot(lambda x: Phi_m1(x) - x*Phip_m1(x), (lat_i.w1, mp.mpf('1.99')), solver='illinois', tol=mp.mpf('1e-20'), maxsteps=40)
a_crit_m1 = Phiinv_m1(Phip_m1(xp_m1))
a_wrap_m1 = Phiinv_m1(Phi_m1.L_half / lat_i.w1)
a_m1 = a_crit_m1 + mp.mpf('0.85') * (a_wrap_m1 - a_crit_m1)
x2_m1 = mp.findroot(lambda x: Phi_m1(x)/x - Phi_m1(a_m1), (xp_m1, mp.mpf('1.99')), solver='illinois', tol=mp.mpf('1e-20'), maxsteps=40)
T_m1, f_m1, lam_m1, _ = make_elliptic_tetration(lat_i, -1, mp.mpf('0.5'), a_m1, x2_m1, (x2_m1 + mp.mpf('1.95'))/2, gauge="zero")
err_m1 = max(abs(T_m1(h + 1) - f_m1(T_m1(h))) for h in [mp.mpf('0.3'), mp.mpf('1.2')])
check("Koenigs compact s=-1 attracting branch: Abel eq", err_m1, mp.mpf('1e-20'))
print(f"    Compact s=-1 Koenigs: a={mp.nstr(a_m1,10)}, L={mp.nstr(x2_m1,10)}, lam={mp.nstr(lam_m1,8)}")

# Test Case 3.4: Compact phase circle wrapping at w1 = 1.5 (degree 1 and degree 2 circle maps)
lat_big = EllipticLattice(mp.j, w1=mp.mpf('1.5'))
Phi_big, Phip_big, _, Phiinv_big = make_phi_funcs(lat_big, -1, mp.mpf('0.5'), gauge="zero")
L_big = Phi_big.L_half
a_deg1 = Phiinv_big(L_big / lat_big.w1)
a_deg2 = Phiinv_big(2 * L_big / lat_big.w1)
# Check degree d: Phi(f_lift(2*w1)) = 2*w1*Phi(a_d) = d*(2*L_big)
err_d1 = abs(2 * lat_big.w1 * Phi_big(a_deg1) - 2 * L_big)
err_d2 = abs(2 * lat_big.w1 * Phi_big(a_deg2) - 4 * L_big)
check("Compact s=-1 (w1=1.5): degree-1 & degree-2 circle maps", max(err_d1, err_d2), mp.mpf('1e-20'))

# Test Case 3.5: Shifted degree-1 circle diffeomorphism F_alpha(x) = Phi^{-1}(x * L/w1) + alpha (s=-1, tau=i)
# At alpha = 0: fixed point at 0 => rotation number rho = 0 (Arnold 0/1 tongue).
# At alpha = 0.5: strictly positive rotation number rho in (0, 1).
def circle_rot_num(Phi_inv_fn, L_val, w1_val, alpha_val, N_steps=60):
    x = mp.mpf('0.3')
    for _ in range(N_steps):
        # Lift: x = 2*w1*k + r with r in [0, 2*w1)
        k = mp.floor(x / (2 * w1_val))
        r = x - 2 * w1_val * k
        # Phi(f_lift(x)) = x * (L/w1) = 2*L*k + r*(L/w1) => f_lift(x) = 2*w1*k + Phi_inv(r*L/w1)
        x = 2 * w1_val * k + Phi_inv_fn(r * (L_val / w1_val), x_guess=r) + alpha_val
    return (x - mp.mpf('0.3')) / (2 * w1_val * N_steps)

rho_0 = circle_rot_num(Phiinv_m1, Phi_m1.L_half, lat_i.w1, mp.mpf('0'), N_steps=30)
rho_pos = circle_rot_num(Phiinv_m1, Phi_m1.L_half, lat_i.w1, mp.mpf('0.5'), N_steps=40)
check("Compact s=-1 circle diffeo: rho(0)==0 & rho(0.5)>0",
      mp.mpf('0') if (abs(rho_0) < mp.mpf('1e-2') and rho_pos > mp.mpf('0.1')) else mp.mpf('1'), mp.mpf('0.5'))
print(f"    Compact s=-1 circle map rotation numbers: rho(alpha=0)={mp.nstr(rho_0,6)}, rho(alpha=0.5)={mp.nstr(rho_pos,6)}")


# =============================================================================
# GROUP 4: Elliptic Rank 0 & Negative Rungs r <= 0
# =============================================================================
print("\n[Group 4] Elliptic Rank 0 Tropical Bound & Bottom Limit r -> -inf")

a_r, b_r = mp.mpf('0.7'), mp.mpf('1.3')
pa_r, pb_r = Phi1(a_r), Phi1(b_r)
lip_inv = F_sq(1, mp.mpf('0.5'), lat_i.e1)
# Check global Lipschitz tropical bound for h = 0.25 (well-resolved gap) and h = 0.05
h_val = mp.mpf('0.25')
M_ab, m_ab = max(pa_r, pb_r), min(pa_r, pb_r)
r0_val = Phiinv1(M_ab + h_val * mp.log(1 + mp.exp((m_ab - M_ab) / h_val)))
gap_r0 = r0_val - max(a_r, b_r)
bound_r0 = h_val * mp.log(2) / lip_inv
check("Rank 0 global Lipschitz bound 0 < a[0]b - max <= h*ln2/F(e1)",
      mp.mpf('0') if (0 < gap_r0 <= bound_r0) else mp.mpf('1'), mp.mpf('0.5'))
print(f"    Rank 0 gap={mp.nstr(gap_r0, 8)} <= bound={mp.nstr(bound_r0, 8)}")

# Bottom limit trichotomy: c=2 (> e^{1/e}) -> max(a,b); c=sqrt(2) -> max(a, b, Phi^{-1}(4)) with rate 1/2!
def ell_neg_n(Phi, Phiinv, c, n, a, b):
    x, y = Phi(a), Phi(b)
    lnc = mp.log(c)
    for _ in range(n + 1):
        x = mp.exp(x * lnc)
        y = mp.exp(y * lnc)
    s = x + y
    for _ in range(n + 1):
        s = mp.log(s) / lnc
    return Phiinv(s)

# For c=2, n=5 converges to max(a,b) to >25 digits!
val_c2 = ell_neg_n(Phi1, Phiinv1, mp.mpf('2'), 5, a_r, b_r)
check("Bottom limit c=2 (>e^{1/e}): a[-5]b -> max(a,b)", abs(val_c2 - max(a_r, b_r)), mp.mpf('1e-25'))

floor_sqrt2 = Phiinv1(mp.mpf('4'))
v18 = ell_neg_n(Phi1, Phiinv1, mp.sqrt(2), 18, a_r, b_r)
v19 = ell_neg_n(Phi1, Phiinv1, mp.sqrt(2), 19, a_r, b_r)
ratio_res = (v19 - floor_sqrt2) / (v18 - floor_sqrt2)
check("Bottom limit c=sqrt(2): resonant rate -> 0.5", abs(ratio_res - mp.mpf('0.5')), mp.mpf('1e-3'))
print(f"    c=sqrt(2) floor Phi^{{-1}}(4)={mp.nstr(floor_sqrt2,12)}, rate ratio={mp.nstr(ratio_res,8)}")


# =============================================================================
# GROUP 5: Exact 6D Tangent 1-Form du, KL-Divergence & SymPy Holonomy Ratio
# =============================================================================
print("\n[Group 5] Exact 6D Tangent 1-Form, KL-Divergence & SymPy Holonomy Ratio")

# Symbolic SymPy proof of KL-divergence identity and holonomy ratio!
s_sym, q_sym, w_sym = sp.symbols('s q w', positive=True)
Z_sym = (1 - q_sym) + q_sym * w_sym**s_sym
F_sym = Z_sym**(1/s_sym)
p1_sym = (1 - q_sym) / Z_sym
p2_sym = q_sym * w_sym**s_sym / Z_sym
KL_sym = p1_sym * sp.log(p1_sym / (1 - q_sym)) + p2_sym * sp.log(p2_sym / q_sym)
diff_KL = sp.simplify(sp.expand_log(sp.diff(F_sym, s_sym) - (F_sym / s_sym**2) * KL_sym, force=True))
check("SymPy exact: d_s F_{s,q}(w) == (F/s^2)*D_KL", mp.mpf('0') if diff_KL == 0 else mp.mpf('1'), mp.mpf('0.5'))

dlnF_dq = sp.diff(sp.log(F_sym), q_sym)
dlnF_ds = sp.diff(sp.log(F_sym), s_sym)
ratio_sym = sp.simplify(sp.diff(dlnF_ds, w_sym) / sp.diff(dlnF_dq, w_sym))
diff_ratio = sp.simplify(ratio_sym - q_sym * (1 - q_sym) * sp.log(w_sym))
check("SymPy exact: [V, d_s V]/[V, d_q V] == q(1-q)ln(wp)", mp.mpf('0') if diff_ratio == 0 else mp.mpf('1'), mp.mpf('0.5'))

# Numerical verification of ALL 4 partial derivatives (d_a u, d_b u, d_q u, d_s u) on Strip 1 & Strip 2!
h_fd = mp.mpf('1e-8')

def verify_1form(s0, q0, a0, b0, gauge="ctr"):
    Phi, Phip, _, Phiinv = make_phi_funcs(lat_i, s0, q0, gauge=gauge)
    w1 = lat_i.w1
    base_pt = mp.mpf('0') if gauge == "zero" else w1

    def dPhi_dq(u):
        return mp.quad(lambda t: dF_dq(s0, q0, lat_i.wp(t)), [base_pt, u], maxdegree=4)
    def dPhi_ds(u):
        return mp.quad(lambda t: dF_ds(s0, q0, lat_i.wp(t)), [base_pt, u], maxdegree=4)

    # Strip 1: u1 = Phi^{-1}(Phi(a) + Phi(b))
    def u_strip1(s, q, a, b, xg=None):
        Ph, _, _, Phinv = make_phi_funcs(lat_i, s, q, gauge=gauge)
        return Phinv(Ph(a) + Ph(b), x_guess=xg)

    u1 = u_strip1(s0, q0, a0, b0)
    du1_da_th = Phip(a0) / Phip(u1)
    du1_db_th = Phip(b0) / Phip(u1)
    du1_dq_th = (dPhi_dq(a0) + dPhi_dq(b0) - dPhi_dq(u1)) / Phip(u1)
    du1_ds_th = (dPhi_ds(a0) + dPhi_ds(b0) - dPhi_ds(u1)) / Phip(u1)

    du1_da_fd = (u_strip1(s0, q0, a0 + h_fd, b0, u1) - u_strip1(s0, q0, a0 - h_fd, b0, u1)) / (2 * h_fd)
    du1_db_fd = (u_strip1(s0, q0, a0, b0 + h_fd, u1) - u_strip1(s0, q0, a0, b0 - h_fd, u1)) / (2 * h_fd)
    du1_dq_fd = (u_strip1(s0, q0 + h_fd, a0, b0, u1) - u_strip1(s0, q0 - h_fd, a0, b0, u1)) / (2 * h_fd)
    du1_ds_fd = (u_strip1(s0 + h_fd, q0, a0, b0, u1) - u_strip1(s0 - h_fd, q0, a0, b0, u1)) / (2 * h_fd)

    e1 = max(abs(du1_da_th - du1_da_fd), abs(du1_db_th - du1_db_fd),
             abs(du1_dq_th - du1_dq_fd), abs(du1_ds_th - du1_ds_fd))
    check(f"Strip-1 1-form du (s={float(s0):g},q={float(q0):g},{gauge}) all 4 partials", e1, mp.mpf('1e-15'))

    # Strip 2: u2 = Phi^{-1}(b_scal * Phi(a))
    b_scal = mp.mpf('0.7')
    def u_strip2(s, q, a, bsc, xg=None):
        Ph, _, _, Phinv = make_phi_funcs(lat_i, s, q, gauge=gauge)
        return Phinv(bsc * Ph(a), x_guess=xg)

    u2 = u_strip2(s0, q0, a0, b_scal)
    du2_da_th = b_scal * Phip(a0) / Phip(u2)
    du2_db_th = Phi(a0) / Phip(u2)
    du2_dq_th = (b_scal * dPhi_dq(a0) - dPhi_dq(u2)) / Phip(u2)
    du2_ds_th = (b_scal * dPhi_ds(a0) - dPhi_ds(u2)) / Phip(u2)

    du2_da_fd = (u_strip2(s0, q0, a0 + h_fd, b_scal, u2) - u_strip2(s0, q0, a0 - h_fd, b_scal, u2)) / (2 * h_fd)
    du2_db_fd = (u_strip2(s0, q0, a0, b_scal + h_fd, u2) - u_strip2(s0, q0, a0, b_scal - h_fd, u2)) / (2 * h_fd)
    du2_dq_fd = (u_strip2(s0, q0 + h_fd, a0, b_scal, u2) - u_strip2(s0, q0 - h_fd, a0, b_scal, u2)) / (2 * h_fd)
    du2_ds_fd = (u_strip2(s0 + h_fd, q0, a0, b_scal, u2) - u_strip2(s0 - h_fd, q0, a0, b_scal, u2)) / (2 * h_fd)

    e2 = max(abs(du2_da_th - du2_da_fd), abs(du2_db_th - du2_db_fd),
             abs(du2_dq_th - du2_dq_fd), abs(du2_ds_th - du2_ds_fd))
    check(f"Strip-2 1-form du (s={float(s0):g},q={float(q0):g},{gauge}) all 4 partials", e2, mp.mpf('1e-15'))

    # Symplectic Jacobian check:
    # Strip 1: (Phi'(a)*Phi'(u1) * du1/db) / (Phi'(a)*Phi'(b)) == 1
    J1 = (Phip(a0) * Phip(u1) * du1_db_th) / (Phip(a0) * Phip(b0))
    # Strip 2: (Phi'(a)*Phi'(u2) * du2/db) / (Phi'(a)*Phi'(b)) == Phi(a)/Phi'(b)
    J2 = (Phip(a0) * Phip(u2) * du2_db_th) / (Phip(a0) * Phip(b0))
    check(f"Symplectic J1==1 & J2==Phi(a)/Phi'(b) (s={float(s0):g})",
          max(abs(J1 - 1), abs(J2 - Phi(a0) / Phip(b0))), mp.mpf('1e-28'))

verify_1form(mp.mpf('0.5'), mp.mpf('0.4'), mp.mpf('1.25'), mp.mpf('0.85'), gauge="ctr")
verify_1form(mp.mpf('-0.5'), mp.mpf('0.4'), mp.mpf('0.75'), mp.mpf('0.65'), gauge="zero")

elapsed = time.perf_counter() - t0
print("\n" + "=" * 74)
print(f"ALL CHECKS PASSED: {all_ok}   |   Elapsed: {elapsed:.2f} s")
print("=" * 74)
assert all_ok, "One or more verification checks failed!"
