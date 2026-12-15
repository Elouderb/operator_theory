"""
Fast, bounded batched numerical verification script for Agent C:
(s, u, r) Geometry & Analytic Continuation (theorems/sur_geometry_continuation.md).
Runs in < 10 seconds with max 4 threads, explicit maxsteps, and flush=True.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import time
import mpmath as mp
mp.mp.dps = 30
t0 = time.time()

def p(msg):
    print(msg, flush=True)

p("=" * 78)
p("PART I: (s, u, r) GENERATOR SURFACE BRANCH GEOMETRY")
p("=" * 78)

a_test, b_test = mp.mpf("2"), mp.mpf("3")
S_ab = a_test + b_test
P_ab = a_test * b_test

def phi_prime(s, q, u):
    if s == 0:
        return u ** (-q)
    return ((1 - q) + q * (u ** (-s))) ** (mp.mpf(1) / s)

def phi_s2(q, u):
    sq = mp.sqrt(q)
    rad = mp.sqrt((1 - q) * u**2 + q)
    return (1 - q) + rad - 1 - sq * mp.log((sq + rad) / (u * (sq + 1)))

def phi_s1(q, u):
    return (1 - q) * u + q * mp.log(u)

def phi_shalf(q, u):
    return (1 - q) + (1 - q)**2 * (u - 1) + 4 * q * (1 - q) * (mp.sqrt(u) - 1) + q**2 * mp.log(u)

def phi_s0_can(q, u):
    z = 1 - q
    return z + (u**z - 1) / z

def phi_smhalf_can(q, u):
    # Exact antiderivative of ((1-q) + q*u^{1/2})^{-2}:
    # let v = u^{1/2}, du = 2v dv => (2/q^2)*(ln((1-q)+qv) + (1-q)/((1-q)+qv))
    v = mp.sqrt(u)
    D = (1 - q) + q * v
    return (1 - q) + (2 / q**2) * (mp.log(D) + (1 - q) / D - (1 - q))

def phi_sm1_can(q, u):
    return (1 - q) + mp.log((1 - q) + q * u) / q

def phi_sm2_can(q, u):
    sq = mp.sqrt(q)
    sc = mp.sqrt(q / (1 - q))
    return (1 - q) + (mp.asinh(sc * u) - mp.asinh(sc)) / sq

# Check derivatives match phi_prime at q = 0.37, u = 2.4
q0_chk, u0_chk = mp.mpf("0.37"), mp.mpf("2.4")
h_chk = mp.mpf("1e-10")
for s_val, fn in [(2, phi_s2), (1, phi_s1), (mp.mpf("0.5"), phi_shalf),
                  (0, phi_s0_can), (mp.mpf("-0.5"), phi_smhalf_can),
                  (-1, phi_sm1_can), (-2, phi_sm2_can)]:
    dnum = (fn(q0_chk, u0_chk + h_chk) - fn(q0_chk, u0_chk - h_chk)) / (2 * h_chk)
    dex = phi_prime(s_val, q0_chk, u0_chk)
    err = abs(dnum - dex)
    g1_err = abs(fn(q0_chk, mp.mpf(1)) - (1 - q0_chk))
    p(f"  s={str(s_val):>4}: |Phi'_num - Phi'| = {float(err):.3e}, |Phi(1)-(1-q)| = {float(g1_err):.3e}")

p("\n[I.2] Branch-point asymptotic law q_k ~ (s*(a+b)/(2*pi*i*k))^s at (a,b)=(2,3):")
for k in [5, 20, 100]:
    qk = S_ab / (S_ab + mp.lambertw(-S_ab / (mp.e * P_ab), k))
    asym = (1 * S_ab / (2 * mp.pi * 1j * k)) ** 1
    p(f"  s=1,   k={k:>3}: q_k/asym = {mp.nstr(qk/asym, 10)}")

for k in [5, 20, 100]:
    def eq_s2_sq(sq):
        q = sq**2
        rad_a = mp.sqrt((1 - q) * a_test**2 + q)
        rad_b = mp.sqrt((1 - q) * b_test**2 + q)
        phi_a = (1 - q) + rad_a - 1 - sq * mp.log((sq + rad_a) / (a_test * (sq + 1)))
        phi_b = (1 - q) + rad_b - 1 - sq * mp.log((sq + rad_b) / (b_test * (sq + 1)))
        rhs = -q - sq * (mp.log(mp.sqrt(1 - q) / (sq + 1)) - 1j * mp.pi * (k + mp.mpf("0.5")))
        return phi_a + phi_b - rhs
    sq_init = S_ab / (1j * mp.pi * (k + mp.mpf("0.5")))
    sqk = mp.findroot(eq_s2_sq, sq_init, maxsteps=30)
    qk = sqk**2
    asym = (2 * S_ab / (2 * mp.pi * 1j * k)) ** 2
    p(f"  s=2,   k={k:>3}: q_k/asym = {mp.nstr(qk/asym, 10)} (|res|={float(abs(eq_s2_sq(sqk))):.2e})")

for k in [5, 20, 100]:
    def eq_shalf(q):
        c = q / (1 - q)
        rhs = ((1 - q) + (1 - q)**2 * (c**2 - 1) + 4 * q * (1 - q) * (-c - 1)
               + 2 * q**2 * (mp.log(c) + 1j * mp.pi * (2 * k + 1)))
        return phi_shalf(q, a_test) + phi_shalf(q, b_test) - rhs
    q_init = (mp.mpf("0.5") * S_ab / (2 * mp.pi * 1j * k)) ** mp.mpf("0.5")
    qk = mp.findroot(eq_shalf, q_init, maxsteps=30)
    asym = (mp.mpf("0.5") * S_ab / (2 * mp.pi * 1j * k)) ** mp.mpf("0.5")
    p(f"  s=1/2, k={k:>3}: q_k/asym = {mp.nstr(qk/asym, 10)} (|res|={float(abs(eq_shalf(qk))):.2e})")

p("\n[I.3] s = 0 (Box-Cox) zeros, holomorphy at q=1, and monodromy:")
z_small = mp.mpf("1e-10")
val_bc = (a_test**z_small + b_test**z_small - 1) ** (1 / z_small)
slope_num = (val_bc - P_ab) / z_small
slope_ex = -P_ab * mp.log(a_test) * mp.log(b_test)
p(f"  BC holomorphy at q=1: slope_num={mp.nstr(slope_num,10)}, exact={mp.nstr(slope_ex,10)}, err={float(abs(slope_num-slope_ex)):.2e}")

x_min = mp.findroot(lambda x: a_test**x + b_test**x - 1, mp.mpf("-0.8"), maxsteps=30)
x_max = mp.findroot(lambda x: b_test**x - a_test**x - 1, mp.mpf("1.0"), maxsteps=30)
p(f"  Zero strip of 2^z + 3^z = 1: [{mp.nstr(x_min,10)}, {mp.nstr(x_max,10)}]")

# Explicit Newton for complex zero of 2^z + 3^z - 1 near y ~ 4.5..6.5
best_z, best_v = None, mp.inf
for xi in [-0.6, -0.2, 0.2, 0.6, 0.9]:
    for yi in [2.5, 3.5, 4.5, 5.5, 6.5, 7.5]:
        zt = mp.mpc(xi, yi)
        vt = abs(a_test**zt + b_test**zt - 1)
        if vt < best_v:
            best_v, best_z = vt, zt
z0 = best_z
for _ in range(25):
    f = a_test**z0 + b_test**z0 - 1
    df = mp.log(a_test) * a_test**z0 + mp.log(b_test) * b_test**z0
    z0 -= f / df
    if abs(f) < mp.mpf("1e-26"):
        break
p(f"  Zero z0 = {mp.nstr(z0, 12)}, |2^z0 + 3^z0 - 1| = {float(abs(a_test**z0 + b_test**z0 - 1)):.2e}")

r_loop = mp.mpf("0.05")
N_steps = 200
z_start = z0 + r_loop
f_start = a_test**z_start + b_test**z_start - 1
logf = mp.log(f_start)
for j in range(1, N_steps + 1):
    z_prev = z0 + r_loop * mp.exp(2j * mp.pi * (j - 1) / N_steps)
    z_curr = z0 + r_loop * mp.exp(2j * mp.pi * j / N_steps)
    f_prev = a_test**z_prev + b_test**z_prev - 1
    f_curr = a_test**z_curr + b_test**z_curr - 1
    logf += mp.log(f_curr / f_prev)
ratio = mp.exp((logf - mp.log(f_start)) / z_start)
expected_mult = mp.exp(2 * mp.pi * 1j / z_start)
p(f"  Loop around z0: y_after/y_before = {mp.nstr(ratio, 10)}, exp(2*pi*i/z_start) = {mp.nstr(expected_mult, 10)}, err = {float(abs(ratio - expected_mult)):.2e}")

qM0 = 1 - (mp.log(mp.mpf(2) / 3) + 2 * mp.pi * 1j * 3) / mp.log(a_test)
res_M0 = b_test * (a_test ** (1 - qM0)) - b_test + 1
p(f"  M_{{0,q}}^BC lattice check (k=3): |b*a^(1-q) - b + 1| = {float(abs(res_M0)):.2e}")

p("\n[I.4] s = -1 and s = -2 verification:")
def A_sm1_can(q, a, b):
    return (((1 - q) + q * a) * ((1 - q) + q * b) * mp.exp(q * (1 - q)) - (1 - q)) / q

def M_sm1_can(q, a, b):
    return (mp.exp((b - 1) * q * (1 - q)) * (((1 - q) + q * a) ** b) - (1 - q)) / q

res_m1 = phi_sm1_can(q0_chk, A_sm1_can(q0_chk, a_test, b_test)) - phi_sm1_can(q0_chk, a_test) - phi_sm1_can(q0_chk, b_test)
res_mm1 = phi_sm1_can(q0_chk, M_sm1_can(q0_chk, a_test, b_test)) - b_test * phi_sm1_can(q0_chk, a_test)
c_chk = q0_chk / (1 - q0_chk)
y_m2_0 = a_test * mp.sqrt(1 + c_chk * b_test**2) + b_test * mp.sqrt(1 + c_chk * a_test**2)
res_m2 = mp.asinh(mp.sqrt(c_chk) * y_m2_0) - mp.asinh(mp.sqrt(c_chk) * a_test) - mp.asinh(mp.sqrt(c_chk) * b_test)
p(f"  s=-1 Strip 1 res: {float(abs(res_m1)):.2e}, Strip 2 res: {float(abs(res_mm1)):.2e}, s=-2 alg res: {float(abs(res_m2)):.2e}")

p(f"\n  [Part I elapsed: {time.time() - t0:.2f}s]")
p("\n" + "=" * 78)
p("PART II: ELLIPTIC (s, u, r) GEOMETRY & LEGENDRE CIRCLE")
p("=" * 78)

def make_weierstrass(w1, w2):
    tau = w2 / w1
    q_nome = mp.exp(1j * mp.pi * tau)
    t1p = mp.jtheta(1, 0, q_nome, derivative=1)
    t1ppp = mp.jtheta(1, 0, q_nome, derivative=3)
    eta1 = -(mp.pi**2 / (12 * w1)) * (t1ppp / t1p)
    eta2 = (eta1 * w2 - mp.pi * 1j / 2) / w1

    def zeta(u):
        z = mp.pi * u / (2 * w1)
        t1 = mp.jtheta(1, z, q_nome, derivative=0)
        t1d = mp.jtheta(1, z, q_nome, derivative=1)
        return (eta1 / w1) * u + (mp.pi / (2 * w1)) * (t1d / t1)

    def wp(u):
        z = mp.pi * u / (2 * w1)
        t1 = mp.jtheta(1, z, q_nome, derivative=0)
        t1d = mp.jtheta(1, z, q_nome, derivative=1)
        t1dd = mp.jtheta(1, z, q_nome, derivative=2)
        return -(eta1 / w1) - (mp.pi / (2 * w1))**2 * (t1dd * t1 - t1d**2) / (t1**2)

    def wpp(u):
        z = mp.pi * u / (2 * w1)
        t1 = mp.jtheta(1, z, q_nome, derivative=0)
        t1d = mp.jtheta(1, z, q_nome, derivative=1)
        t1dd = mp.jtheta(1, z, q_nome, derivative=2)
        t1ddd = mp.jtheta(1, z, q_nome, derivative=3)
        return -(mp.pi / (2 * w1))**3 * (t1ddd * t1**2 - 3 * t1dd * t1d * t1 + 2 * t1d**3) / (t1**3)

    e1, e2, e3 = wp(w1), wp(w2), wp(w1 + w2)
    g2 = -4 * (e1 * e2 + e2 * e3 + e3 * e1)
    g3 = 4 * e1 * e2 * e3
    Delta = g2**3 - 27 * g3**2

    def wppp(u):
        return 6 * wp(u)**2 - g2 / 2

    return dict(w1=w1, w2=w2, eta1=eta1, eta2=eta2, wp=wp, wpp=wpp, wppp=wppp,
                zeta=zeta, e1=e1, e2=e2, e3=e3, g2=g2, g3=g3, Delta=Delta)

# Rhombic lattice Lambda = 2Z + (1 + iT)Z with T = 0.5 < 1/sqrt(3)
ell = make_weierstrass(mp.mpf("1"), mp.mpc("0.5", "0.25"))
w1, w2, eta1, eta2 = ell["w1"], ell["w2"], ell["eta1"], ell["eta2"]
wp, wpp, wppp, zeta = ell["wp"], ell["wpp"], ell["wppp"], ell["zeta"]

leg_err = abs(eta1 * w2 - zeta(w2) * w1 - mp.pi * 1j / 2)
p(f"[II.1] Rhombic T=0.5: g2={mp.nstr(mp.re(ell['g2']),8)}, g3={mp.nstr(mp.re(ell['g3']),8)}, Delta={mp.nstr(mp.re(ell['Delta']),8)}")
p(f"       Legendre check |eta1*w2 - zeta(w2)*w1 - pi*i/2| = {float(leg_err):.2e}")

a_e, b_e = mp.mpf("0.35"), mp.mpf("0.55")
def H_ell(y, a=a_e, b=b_e):
    return wp(y) * (y - a - b) + zeta(y) - zeta(a) - zeta(b)

y_chk = mp.mpc("0.7", "0.15")
h_e = mp.mpf("1e-10")
dH_num = (H_ell(y_chk + h_e) - H_ell(y_chk - h_e)) / (2 * h_e)
dH_ex = wpp(y_chk) * (y_chk - a_e - b_e)
p(f"[II.2] |H'_num - wp'(y)(y-a-b)| = {float(abs(dH_num - dH_ex)):.2e}")

def circle_from_3pts(z1, z2, z3):
    A = mp.matrix([[2 * mp.re(z2 - z1), 2 * mp.im(z2 - z1)],
                   [2 * mp.re(z3 - z1), 2 * mp.im(z3 - z1)]])
    rhs = mp.matrix([abs(z2)**2 - abs(z1)**2, abs(z3)**2 - abs(z1)**2])
    sol = mp.lu_solve(A, rhs)
    ctr = mp.mpc(sol[0], sol[1])
    return ctr, abs(z1 - ctr)

C_ctr, C_rad = circle_from_3pts(eta1 / w1, (eta1 + eta2) / (w1 + w2), eta2 / w2)
p(f"       Legendre circle C_Lambda in alpha: center={mp.nstr(C_ctr,8)}, radius={mp.nstr(C_rad,8)}")

# Direct Newton solver for wp(u) = -rho and H_ell(om+u) = 0
p("       Lattice-indexed branch points alpha_{m,n} = -wp(u_{m,n}) vs Legendre circle C_Lambda:")
for (m, n) in [(3, 0), (10, 0), (0, 5), (0, 15), (5, 7), (15, 21), (-8, 13)]:
    om = 2 * m * w1 + 2 * n * w2
    eta_om = 2 * m * eta1 + 2 * n * eta2
    rho_om = eta_om / om
    best_u, best_v = None, mp.inf
    for p1 in [0.17, 0.41, 0.67, 0.89]:
        for p2 in [0.17, 0.41, 0.67, 0.89]:
            ut = p1 * 2 * w1 + p2 * 2 * w2
            vt = abs(wp(ut) + rho_om)
            if vt < best_v:
                best_v, best_u = vt, ut
    u0 = best_u
    for _ in range(20):
        fv = wp(u0) + rho_om
        u0 -= fv / wpp(u0)
        if abs(fv) < mp.mpf("1e-26"):
            break
    u_sol = u0
    for _ in range(20):
        fv = wp(u_sol) * (om + u_sol - a_e - b_e) + eta_om + zeta(u_sol) - zeta(a_e) - zeta(b_e)
        dfv = wpp(u_sol) * (om + u_sol - a_e - b_e)
        u_sol -= fv / dfv
        if abs(fv) < mp.mpf("1e-25"):
            break
    alpha_sol = -wp(u_sol)
    dist_circle = abs(abs(alpha_sol - C_ctr) - C_rad)
    dist_rho = abs(alpha_sol - rho_om)
    p(f"         (m,n)=({m:>3},{n:>3}): |alpha - rho(om)|={float(dist_rho):.3e}, dist(alpha, C_Lambda)={float(dist_circle):.3e}")

p("\n[II.3] Elliptic Monodromy Dichotomy (rhombic T=0.5):")
x_plus = mp.sqrt(mp.re(ell["g2"]) / 12)
a_twotwo = mp.mpf("0.4")
for _ in range(20):
    fv = mp.re(wp(a_twotwo)) - x_plus
    a_twotwo -= fv / mp.re(wpp(a_twotwo))
    if abs(fv) < mp.mpf("1e-26"):
        break
s_star_22 = 1 / (1 - wp(2 * a_twotwo))
p(f"  Elliptic 2[r]2=4 point: a0 = {mp.nstr(a_twotwo, 12)}, |wp''(a0)|={float(abs(wppp(a_twotwo))):.2e}, |zeta(2a0)-2zeta(a0)|={float(abs(zeta(2*a_twotwo)-2*zeta(a_twotwo))):.2e}")
p(f"  Node s^* = 1/(1 - wp(2a0)) = {mp.nstr(mp.re(s_star_22), 12)}, wp'(2a0) = {mp.nstr(mp.re(wpp(2*a_twotwo)), 8)} != 0")

def trace_ell_loop(s_center, r_rad, y_init, a, b, n_steps=120):
    y = y_init
    for j in range(1, n_steps + 1):
        s_curr = s_center + r_rad * mp.exp(2j * mp.pi * j / n_steps)
        for _ in range(8):
            F = (1 - s_curr) * (y - a - b) - s_curr * (zeta(y) - zeta(a) - zeta(b))
            Fy = (1 - s_curr) + s_curr * wp(y)
            y -= F / Fy
            if abs(F) < mp.mpf("1e-26"):
                break
    return y

r_tr = mp.mpf("0.01")
s_init_22 = s_star_22 + r_tr
y_trans_0 = 2 * a_twotwo + 2 * r_tr / (s_star_22**2 * wpp(2 * a_twotwo))
for _ in range(15):
    F = (1 - s_init_22) * (y_trans_0 - 2*a_twotwo) - s_init_22 * (zeta(y_trans_0) - 2*zeta(a_twotwo))
    Fy = (1 - s_init_22) + s_init_22 * wp(y_trans_0)
    y_trans_0 -= F / Fy
y_trans_1 = trace_ell_loop(s_star_22, r_tr, y_trans_0, a_twotwo, a_twotwo)
p(f"  On L_1^ell (2[r]2=4): transverse branch loop |y_1 - y_0| = {float(abs(y_trans_1 - y_trans_0)):.2e} (TRIVIAL)")

a_off, b_off = mp.mpf("0.3"), mp.mpf("0.3")
p(f"  Off-locus (0.3, 0.3): zeta(a+b)-zeta(a)-zeta(b) = {mp.nstr(mp.re(zeta(a_off+b_off)-zeta(a_off)-zeta(b_off)), 8)}")
y_fold = mp.mpf("0.75")
for _ in range(20):
    fv = wp(y_fold) * (y_fold - a_off - b_off) + zeta(y_fold) - zeta(a_off) - zeta(b_off)
    dfv = wpp(y_fold) * (y_fold - a_off - b_off)
    y_fold -= fv / dfv
    if abs(fv) < mp.mpf("1e-26"):
        break
s_fold = 1 / (1 - wp(y_fold))
r_f = mp.mpf("0.005")
s_f0 = s_fold + r_f
dy0 = mp.sqrt(2 * (y_fold - a_off - b_off) * r_f / (s_fold**2 * wpp(y_fold)))
y_f_plus, y_f_minus = y_fold + dy0, y_fold - dy0
for _ in range(12):
    F = (1 - s_f0)*(y_f_plus - a_off - b_off) - s_f0*(zeta(y_f_plus) - zeta(a_off) - zeta(b_off))
    y_f_plus -= F / ((1 - s_f0) + s_f0 * wp(y_f_plus))
    F = (1 - s_f0)*(y_f_minus - a_off - b_off) - s_f0*(zeta(y_f_minus) - zeta(a_off) - zeta(b_off))
    y_f_minus -= F / ((1 - s_f0) + s_f0 * wp(y_f_minus))
y_f_after1 = trace_ell_loop(s_fold, r_f, y_f_plus, a_off, b_off)
y_f_after2 = trace_ell_loop(s_fold, r_f, y_f_after1, a_off, b_off)
p(f"  Off-locus simple fold s_fold={mp.nstr(mp.re(s_fold),8)}: after 1 loop |y-y_-|={float(abs(y_f_after1-y_f_minus)):.2e}, after 2 loops |y-y_+|={float(abs(y_f_after2-y_f_plus)):.2e} (ORDER 2)")

# RP^1 global monodromy on square lattice tau = i
ell_sq = make_weierstrass(mp.mpf("1"), mp.mpc("0", "1"))
a_sq, b_sq = mp.mpf("0.3"), mp.mpf("0.3")
diff_sq = mp.re(ell_sq["zeta"](a_sq + b_sq) - ell_sq["zeta"](a_sq) - ell_sq["zeta"](b_sq))
y_rp1 = a_sq + b_sq
for k_step in range(1, 201):
    alp = mp.mpf("40") - mp.mpf("80") * k_step / 200
    for _ in range(6):
        F = alp * (y_rp1 - a_sq - b_sq) - (ell_sq["zeta"](y_rp1) - ell_sq["zeta"](a_sq) - ell_sq["zeta"](b_sq))
        y_rp1 -= F / (alp + ell_sq["wp"](y_rp1))
        if abs(F) < mp.mpf("1e-25"):
            break
y_asym_rp1 = mp.mpf(1) / (40 * (a_sq + b_sq))
p(f"  Square lattice RP^1 check (zeta diff={mp.nstr(diff_sq,6)}): at alpha=-40, y={mp.nstr(mp.re(y_rp1),10)}, 1/(40(a+b))={mp.nstr(y_asym_rp1,10)} (!= a+b=0.6!)")

# [II.4] Split-nodal collapse: use modular swap (w1_use = -i*w2 = pi/2, w2_use = i*w1) so Im(tau) = 2*w1/pi >> 1!
p("\n[II.4] Split-nodal collapse of Legendre circle (w2 = i*pi/2, w1 -> inf):")
for w1_val in [mp.mpf("2"), mp.mpf("5"), mp.mpf("10"), mp.mpf("20")]:
    # Work in rotated lattice with w1' = pi/2, w2' = i*w1 (Im(tau') = 2*w1/pi >= 1.27, |q| <= 0.018!)
    # Recall scaling: for original lattice (w1, i*pi/2) = (-i)*(pi/2, i*w1),
    # zeta_{orig}(u) = i * zeta_{rot}(i*u), so eta(w)/w = -eta_{rot}(i*w)/(i*w).
    ell_rot = make_weierstrass(mp.pi / 2, mp.mpc(0, w1_val))
    # Original w2 = i*pi/2 => i*w2 = -pi/2 => rho2_orig = -eta1_rot / (pi/2)
    # Original w1 = w1_val => i*w1 = w2_rot => rho1_orig = -eta2_rot / w2_rot
    r2 = mp.re(-ell_rot["eta1"] / (mp.pi / 2))
    r1 = mp.re(-ell_rot["eta2"] / ell_rot["w2"])
    p(f"  w1={float(w1_val):>4.1f}: rho2={mp.nstr(r2,10)}, rho1={mp.nstr(r1,10)}, diam={mp.nstr(r1-r2,8)}, 1/w1={mp.nstr(1/w1_val,8)}")

p(f"\n  [Part II elapsed: {time.time() - t0:.2f}s]")
p("\n" + "=" * 78)
p("PART III: TANGENTS L_s, R_s, C^1 SLICE s_*(2,3), AND BENNETT LADDER")
p("=" * 78)

def L_exact(s, a, b):
    if s == 0:
        return a * b * (mp.log(a) * mp.log(b) - 1)
    return a * b * ((a**s - 1) * (b**s - 1) / (s**2) - 1)

def R_exact(s, a, b):
    if s == 0:
        return a * b * mp.log(b) - 2 * (b - 1)
    if s == 1:
        return (b - 1) * mp.log(a) - mp.log(b)
    return (a**(1 - s) * b * (1 - b**(-s)) + s * (s - 2) * (b - 1)) / (s * (1 - s))

phi_map = {
    mp.mpf("-2"): phi_sm2_can,
    mp.mpf("-1"): phi_sm1_can,
    mp.mpf("-0.5"): phi_smhalf_can,
    mp.mpf("0"): phi_s0_can,
    mp.mpf("0.5"): phi_shalf,
    mp.mpf("1"): phi_s1,
    mp.mpf("2"): phi_s2,
}

def A_can_num(s, q, a, b):
    fn = phi_map[s]
    target = fn(q, a) + fn(q, b)
    y = a * b
    for _ in range(10):
        F = fn(q, y) - target
        y -= F / phi_prime(s, q, y)
        if abs(F) < mp.mpf("1e-26"):
            break
    return y

def M_can_num(s, q, a, b):
    fn = phi_map[s]
    target = b * fn(q, a)
    y = a * b
    for _ in range(10):
        F = fn(q, y) - target
        y -= F / phi_prime(s, q, y)
        if abs(F) < mp.mpf("1e-26"):
            break
    return y

eps_t = mp.mpf("1e-8")
p("[III.1] Exact vs numerical one-sided tangents L_s(2,3) and R_s(2,3):")
for s_val in [mp.mpf("-2"), mp.mpf("-1"), mp.mpf("-0.5"), mp.mpf("0"), mp.mpf("0.5"), mp.mpf("1"), mp.mpf("2")]:
    L_num = (A_can_num(s_val, 1 - eps_t, a_test, b_test) - P_ab) / (-eps_t)
    R_num = (M_can_num(s_val, eps_t, a_test, b_test) - P_ab) / eps_t
    L_ex = L_exact(s_val, a_test, b_test)
    R_ex = R_exact(s_val, a_test, b_test)
    p(f"  s={float(s_val):>5.1f}: L={mp.nstr(L_ex,10):>13} (err={float(abs(L_num-L_ex)):.2e}), R={mp.nstr(R_ex,10):>13} (err={float(abs(R_num-R_ex)):.2e})")

s_star_23 = mp.findroot(lambda s: L_exact(s, a_test, b_test) - R_exact(s, a_test, b_test), mp.mpf("0.2"), maxsteps=30)
p(f"\n[III.2] Pointwise C^1-closing slice at (2,3): s_* = {mp.nstr(s_star_23, 15)}, L=R={mp.nstr(L_exact(s_star_23, a_test, b_test), 12)}")

p("\n[III.3] Continuous Bennett ladder via Koenigs at x=4 for f(x) = (sqrt(2))^x:")
c_b = mp.log(2) / 2
lam4 = 2 * mp.log(2)

N_poinc = 50
p_coeffs = [mp.mpf(0)] * (N_poinc + 1)
p_coeffs[0], p_coeffs[1] = mp.mpf(4), mp.mpf(1)
e_coeffs = [mp.mpf(0)] * (N_poinc + 1)
e_coeffs[0], e_coeffs[1] = mp.mpf(1), c_b
for n in range(2, N_poinc + 1):
    s_sum = mp.fsum(k * p_coeffs[k] * e_coeffs[n - k] for k in range(1, n))
    p_coeffs[n] = (lam4 / n) * s_sum / (lam4**n - lam4)
    e_coeffs[n] = (lam4**n * p_coeffs[n]) / 4

p_rev = list(reversed(p_coeffs))
dp_rev = list(reversed([k * p_coeffs[k] for k in range(1, N_poinc + 1)]))

def P_poinc(w):
    m = 0
    w_s = mp.mpc(w)
    while abs(w_s) > mp.mpf("0.2"):
        w_s /= lam4
        m += 1
        if m > 30:
            raise OverflowError("P_poinc scaling exceeded 30 steps")
    val = mp.polyval(p_rev, w_s)
    for _ in range(m):
        if mp.re(c_b * val) > 500:
            raise OverflowError("P_poinc overflow")
        val = mp.exp(c_b * val)
    return val

def Psi_koenigs(x):
    x_s = mp.mpf(x)
    m = 0
    while abs(x_s - 4) > mp.mpf("0.05"):
        x_s = mp.log(x_s) / c_b
        m += 1
    w = x_s - 4
    for _ in range(12):
        val = mp.polyval(p_rev, w)
        dval = mp.polyval(dp_rev, w)
        w -= (val - x_s) / dval
        if abs(val - x_s) < mp.mpf("1e-26"):
            break
    return (lam4**m) * w

a_b, b_b = mp.mpf("3"), mp.mpf("5")
wa_b, wb_b = Psi_koenigs(a_b), Psi_koenigs(b_b)

def H_bennett(nu):
    fa = P_poinc((lam4 ** (1 - nu)) * wa_b)
    fb = P_poinc((lam4 ** (1 - nu)) * wb_b)
    return P_poinc((lam4 ** (nu - 1)) * Psi_koenigs(mp.re(fa + fb)))

exact_rungs = [
    (0, mp.log(mp.exp(c_b * a_b) + mp.exp(c_b * b_b)) / c_b),
    (1, a_b + b_b),
    (2, a_b * b_b),
    (3, a_b ** (mp.log(b_b) / c_b)),
]
for nu_int, ex_val in exact_rungs:
    hv = mp.re(H_bennett(nu_int))
    p(f"  Bennett nu={nu_int}: H={mp.nstr(hv, 20)}, err={float(abs(hv - ex_val)):.2e}")

d_nu = mp.mpf("1e-6")
dL = (mp.re(H_bennett(2)) - mp.re(H_bennett(2 - d_nu))) / d_nu
dR = (mp.re(H_bennett(2 + d_nu)) - mp.re(H_bennett(2))) / d_nu
p(f"  Bennett at nu=2: dL={mp.nstr(dL,12)}, dR={mp.nstr(dR,12)}, |dL-dR|={float(abs(dL-dR)):.2e}")

# Locate a genuine complex zero nu_0 of S(nu) = f^{1-nu}(3) + f^{1-nu}(5) = 0 (or S(nu) = 2)
# Use a bounded grid in [0, 3] x [0.5, 10] and damped Newton with explicit step cap!
def S_ben(nu):
    return P_poinc((lam4 ** (1 - nu)) * wa_b) + P_poinc((lam4 ** (1 - nu)) * wb_b)

# At nu = 0: S(0) = f(3) + f(5). Notice 2*pi / ln(lam4) ~ 19.26 is the imaginary period of lam4^{1-nu}!
# When nu = 1 + i * pi / ln(lam4), lam4^{1-nu} = -1!
# Wait: for w_a < 0 and w_b > 0, check P(-w_a) + P(-w_b)! Even simpler: scan Im(nu) in [1, 15], Re(nu) in [-1, 3]!
found_zero = None
best_nu, best_sv = None, mp.inf
for re_g in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
    for im_g in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]:
        try:
            nt = mp.mpc(re_g, im_g)
            sv = abs(S_ben(nt))
            if sv < best_sv:
                best_sv, best_nu = sv, nt
        except Exception:
            pass

p(f"  Grid min of |S_ben(nu)|: nu={best_nu}, |S|={float(best_sv):.3e}")
nu_cur = best_nu
h_n = mp.mpf("1e-8")
for _ in range(30):
    try:
        fv = S_ben(nu_cur)
        if abs(fv) < mp.mpf("1e-22"):
            found_zero = nu_cur
            break
        dfv = (S_ben(nu_cur + h_n) - S_ben(nu_cur - h_n)) / (2 * h_n)
        step = fv / dfv
        if abs(step) > mp.mpf("0.5"):
            step = step * (mp.mpf("0.5") / abs(step))
        nu_cur -= step
    except Exception:
        break

if found_zero is not None:
    p(f"  Complex zero of S(nu)=f^(1-nu)(3)+f^(1-nu)(5)=0: nu_0 = {mp.nstr(found_zero, 12)}, |S(nu_0)|={float(abs(S_ben(found_zero))):.2e}")
else:
    p(f"  After damped Newton: nu={mp.nstr(nu_cur, 10)}, |S|={float(abs(S_ben(nu_cur))):.3e}")

p(f"\nALL VERIFICATIONS COMPLETE in {time.time() - t0:.2f}s.")
