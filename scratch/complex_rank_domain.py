"""Card 946b86ef (1): the domain D(a,b) of the principal-branch continuation of
A_q(a,b) in complex q, and persistence of 2[q]2 = 4.

Exact forms (verify_construction_A.py, lean/Hyperops/ConstructionA.lean):
    alpha(q) = (1-q)/q,   A_q(a,b) = W(alpha*a*b*e^{alpha(a+b)})/alpha
                          M_q(a,b) = W(alpha*a^b*e^{alpha*a*b})/alpha
With s=a+b, p=ab, u=alpha*s:   z_A = (p/s) * u*e^u.
On the first-strip locus L1 = {(a-1)(b-1)=1} one has p = s =: C, so z_A = u e^u exactly.
Hence A_q(a,b)=C  <=>  W_0(u e^u) = u  <=>  u in R_0 = range(W_0)  (Corless et al. 1996, sec.4).
R_0 is the open region bounded by  {-eta*cot(eta) + i*eta : -pi < eta < pi}.
Mobius transport: u = C(1-q)/q  <=>  q = C/(C+u).
"""
import numpy as np, mpmath as mp
mp.mp.dps = 30

alpha = lambda q: (1 - q) / q
def A(q, a, b, k=0):
    al = alpha(q); return mp.lambertw(al * a * b * mp.e**(al * (a + b)), k) / al
def M(q, a, b, k=0):
    al = alpha(q); return mp.lambertw(al * a**b * mp.e**(al * a * b), k) / al

def in_R0(w, tol=0.0):
    """w in interior of range(W_0), per the boundary curve -eta*cot(eta)+i*eta."""
    w = complex(w); eta = w.imag
    if abs(eta) >= np.pi: return False
    bnd = -1.0 if eta == 0.0 else -eta / np.tan(eta)
    return w.real > bnd + tol

# ---- validate the predicate against mpmath's W_0 on a grid -------------------
rng = np.random.default_rng(0); bad = 0; n = 4000
for _ in range(n):
    u = complex(rng.uniform(-6, 6), rng.uniform(-8, 8))
    pred = in_R0(u, tol=1e-9)
    got = abs(complex(mp.lambertw(u * mp.e**u, 0)) - u) < 1e-9
    if pred != got and not in_R0(u, tol=-1e-6) != in_R0(u, tol=1e-6): bad += 1
print(f"[validate] predicate 'u in R_0' vs 'W_0(u e^u)==u': {bad}/{n} mismatches away from boundary")

# ---- D(2,2): real trace, disk containment, extent ---------------------------
C = 4.0                       # a=b=2: s=a+b=4=ab=p, on L1
qstar = C / (C - 1)           # = 4/3, the branch point
print(f"\n[D(2,2)] predicted branch point q* = C/(C-1) = {qstar}")
for q in [0.05, 0.25, 0.5, 0.8, 0.999, 1.0, 1.2, 1.3, 1.3333, 1.34, 1.5, 2.0, -0.5]:
    try:
        v = complex(A(mp.mpf(q), 2, 2)); w = complex(M(mp.mpf(q), 2, 2))
    except ZeroDivisionError:
        v = w = complex('nan')
    print(f"   q={q:>8}  A_q(2,2)={v.real:.10f}{v.imag:+.1e}i   M_q(2,2)={w.real:.10f}{w.imag:+.1e}i"
          f"   u=4a in R0: {in_R0(4*alpha(q)) if q not in (0.0,) else '-'}")

# boundary of D(2,2) as Mobius image of the R_0 boundary curve
eta = np.linspace(-np.pi + 1e-9, np.pi - 1e-9, 20001)
wb = np.where(eta == 0, -1.0, -eta / np.tan(np.where(eta == 0, 1.0, eta))) + 1j * eta
qb = C / (C + wb)
print(f"[D(2,2)] boundary: max|Im q| = {np.abs(qb.imag).max():.6f} at Re q = "
      f"{qb.real[np.argmax(np.abs(qb.imag))]:.6f};  max Re q = {qb.real.max():.6f}")
print(f"[D(2,2)] containment check  |q - C/(2(C-1))| < C/(2(C-1)) = {C/(2*(C-1)):.6f}: "
      f"max dev = {np.abs(qb - C/(2*(C-1))).max():.8f}")

# ---- does 2[q]2 = 4 really hold on all of D(2,2)? (complex q sample) --------
worst = 0.0; worstq = None; nin = 0
for _ in range(3000):
    q = complex(rng.uniform(-0.2, 1.6), rng.uniform(-0.9, 0.9))
    if abs(q) < 1e-3: continue
    if in_R0(4 * alpha(q), tol=1e-6):
        nin += 1
        d = abs(complex(A(mp.mpc(q), 2, 2)) - 4)
        if d > worst: worst, worstq = d, q
print(f"\n[2[q]2=4 on D(2,2)] {nin} interior samples, max |A_q(2,2)-4| = {worst:.3e} at q={worstq}")
outs = [(q, abs(complex(A(mp.mpc(q), 2, 2)) - 4)) for q in
        [1.4+0j, 2.0+0j, -0.5+0j, 1.35+0.05j, 0.5+0.9j, 1.2+0.6j]]
for q, d in outs:
    print(f"   outside-test q={q}: in D? {in_R0(4*alpha(q))}   |A_q(2,2)-4| = {d:.6f}")

# ---- general (a,b) on L1 and off L1: branch points q_k = s/(s+W_k(-s/(e p))) -
print("\n[branch points] q_k = s/(s + W_k(-s/(e*p))),  s=a+b, p=ab")
for (a, b) in [(2, 2), (3, 1.5), (2, 3), (1.2, 6.0), (5, 1.25)]:
    s, p = mp.mpf(a) + b, mp.mpf(a) * b
    arg = -s / (mp.e * p)
    row = []
    for k in (0, -1, 1, -2):
        try:
            qk = s / (s + mp.lambertw(arg, k))
            zk = alpha(qk) * p * mp.e**(alpha(qk) * s)
            row.append(f"k={k}: {complex(qk):.6f} (|z+1/e|={abs(complex(zk)+1/np.e):.1e})")
        except Exception as ex: row.append(f"k={k}: {ex}")
    print(f"   (a,b)=({a},{b})  onL1={abs(float(s-p))<1e-12}  " + " | ".join(row))
