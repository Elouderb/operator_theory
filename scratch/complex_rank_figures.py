"""Card 946b86ef: figures + the two structural checks behind the main theorem.
(a) branch point q_bp is a DOUBLE point of z(q) iff (a,b) on the degeneracy locus;
(b) branch points q_k accumulate at q=0 (rank r=1) -> non-isolated singularity."""
import numpy as np, mpmath as mp, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
mp.mp.dps = 25
alpha = lambda q: (1-q)/q
zA = lambda q,a,b: alpha(q)*a*b*mp.e**(alpha(q)*(a+b))

print("== (a) dz/dq at the branch point: zero iff p = s (i.e. (a,b) in L1) ==")
for (a,b) in [(2,2),(3,1.5),(5,1.25),(2,3),(2,5),(1.5,4)]:
    s,p = mp.mpf(a)+b, mp.mpf(a)*b
    for k in (0,-1):
        qk = s/(s+mp.lambertw(-s/(mp.e*p),k))
        d = mp.diff(lambda t: zA(t,a,b), qk)
        print(f"   (a,b)=({a},{b}) p-s={float(p-s):+.4f}  k={k}: q_bp={complex(qk):.8f}  |dz/dq|={abs(complex(d)):.3e}")

print("\n== (b) branch points q_k accumulate at q=0: |q_k| ~ s/(2 pi |k|) ==")
s,p = mp.mpf(4), mp.mpf(4)
for k in [1,2,5,10,50,200]:
    qk = s/(s+mp.lambertw(-s/(mp.e*p),k))
    print(f"   k={k:>4}: q_k = {complex(qk):.6f}   |q_k| = {abs(complex(qk)):.6f}   s/(2pi k) = {float(s/(2*np.pi*k)):.6f}")

# ---------------- figure 1: D(2,2) in the q-plane ----------------------------
C = 4.0
eta = np.linspace(-np.pi+1e-12, np.pi-1e-12, 40001)
def bcurve(k):     # boundary of branch region R_k, Corless et al. 1996 sec.4 / Fig.4
    if k == 0:  return -eta/np.tan(eta) + 1j*eta
    lo, hi = (2*k-1)*np.pi, (2*k+1)*np.pi
    e2 = np.linspace(lo+1e-12, hi-1e-12, 40001)
    return -e2/np.tan(e2) + 1j*e2
fig, ax = plt.subplots(1, 2, figsize=(13, 5.6))
for k in [-3,-2,-1,1,2,3]:
    w = bcurve(k); qq = C/(C+w)
    ax[0].plot(qq.real, qq.imag, lw=0.7, color="0.75")
w0 = bcurve(0); q0 = C/(C+w0)
ax[0].fill(q0.real, q0.imag, color="#8ecae6", alpha=.55, zorder=1)
ax[0].plot(q0.real, q0.imag, color="#023047", lw=2, zorder=3, label=r"$\partial D(2,2)$")
th = np.linspace(0, 2*np.pi, 800)
ax[0].plot(2/3+2/3*np.cos(th), 2/3*np.sin(th), "--", color="#fb8500", lw=1.4,
           label=r"circumscribed disk $|q-2/3|=2/3$")
ax[0].plot([0,4/3],[0,0], color="#d00000", lw=2.5, zorder=4, label=r"real trace $q\in(0,4/3)$")
for x,lab,c in [(4/3,r"$q^*=4/3$","#d00000"),(1,r"$q=1$ (rank 2)","k"),(0,r"$q=0$ (rank 1, cusp)","#7209b7")]:
    ax[0].plot([x],[0],"o",color=c,ms=6,zorder=5); ax[0].annotate(lab,(x,0),textcoords="offset points",
        xytext=(4,10 if x!=1 else -16),fontsize=9,color=c)
for k in (1,-2):
    qk = complex(mp.mpf(4)/(4+mp.lambertw(-1/mp.e,k)))
    ax[0].plot([qk.real],[qk.imag],"x",color="0.3",ms=7)
    ax[0].annotate(rf"$q_{{{k}}}$",(qk.real,qk.imag),textcoords="offset points",xytext=(5,3),fontsize=8,color="0.3")
ax[0].set_xlim(-.15,1.55); ax[0].set_ylim(-.75,.75); ax[0].set_aspect("equal")
ax[0].axhline(0,color="0.85",lw=.6); ax[0].axvline(0,color="0.85",lw=.6)
ax[0].set_xlabel(r"$\Re q$"); ax[0].set_ylabel(r"$\Im q$")
ax[0].set_title(r"$D(2,2)=\{q:\,4(1-q)/q \in R_0\}$: where $2[1+q]2=4$", fontsize=11)
ax[0].legend(fontsize=8, loc="lower right")
# right panel: |A_q(2,2) - 4|
X,Y = np.meshgrid(np.linspace(-.15,1.6,340), np.linspace(-.75,.75,300))
Q = X+1j*Y; al = (1-Q)/Q
with np.errstate(all="ignore"):
    Z = np.abs(np.vectorize(lambda q: complex(mp.lambertw(alpha(mp.mpc(q))*4*mp.e**(alpha(mp.mpc(q))*4)))/complex(alpha(mp.mpc(q))) - 4 if abs(q)>1e-6 else np.nan)(Q))
im = ax[1].pcolormesh(X,Y,np.log10(Z+1e-16),cmap="magma",vmin=-16,vmax=1,shading="auto")
ax[1].plot(q0.real,q0.imag,color="#8ecae6",lw=1.6)
ax[1].set_aspect("equal"); ax[1].set_xlabel(r"$\Re q$")
ax[1].set_title(r"$\log_{10}|A_q(2,2)-4|$ (principal branch)", fontsize=11)
fig.colorbar(im, ax=ax[1], shrink=.85)
fig.tight_layout(); fig.savefig("/home/ethos/Math/operator_theory/research/figures/complex_rank_D22.png", dpi=150)
print("\nwrote research/figures/complex_rank_D22.png")
