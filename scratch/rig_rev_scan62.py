"""Z_t cap [1,inf)^2 = L1 for the Theorem-2 (Reading-B) family. Only needs Theta on [1,inf)."""
import numpy as np, math
c = np.load('scratch/rig_rev_coeffs.npy'); N = len(c); J = np.arange(N)
D  = lambda z: float(np.sum(c*z**(2*J))) + z
D1 = lambda z: float(np.sum(2*J[1:]*c[1:]*z**(2*J[1:]-1))) + 1.0
Th  = lambda x: D(1-2/x)
Th1 = lambda x: D1(1-2/x)*2/x**2
EPS = 0.05                                   # < 4/(5(C1+C2)) = 0.0668
lam  = lambda t: EPS*t*(1-t)
dlam = lambda t: EPS*(1-2*t)
def Phi(t,x):  return (1-t)*x + t*math.log(x) + lam(t)*Th(x)
def dPhi(t,x): return (1-t) + t/x + lam(t)*Th1(x)
def u(t,x):    return math.log(x) - x + dlam(t)*Th(x)
def A(t,a,b):
    v = Phi(t,a)+Phi(t,b); lo, hi = 1.0, 2.0
    while Phi(t,hi) < v: hi *= 2
    for _ in range(200):
        m = math.sqrt(lo*hi)
        if Phi(t,m) < v: lo = m
        else: hi = m
        if hi-lo < 1e-14*lo: break
    return math.sqrt(lo*hi)
def Nv(t,a,b): return u(t,a)+u(t,b)-u(t,A(t,a,b))
print("min Phi_t' on [1,1e4] :", min(min(dPhi(t,1.0+0.02*i) for i in range(500))
      for t in [0.05,0.25,0.5,0.75,0.95]))
for t in [0.25,0.5,0.75]:
    ok = []; 
    for b in [1.0,1.01,1.05,1.2,1.5,2.0,2.5,3.0,5.0,9.0,40.0]:
        n = 900; xs = [math.exp(math.log(1.0000001)+(math.log(3000.0)-math.log(1.0000001))*i/n) for i in range(n+1)]
        vs = [Nv(t,x,b) for x in xs]
        zs = []
        for i in range(n):
            if vs[i]*vs[i+1] < 0:
                lo,hi = xs[i],xs[i+1]
                for _ in range(90):
                    m=math.sqrt(lo*hi)
                    if Nv(t,lo,b)*Nv(t,m,b) <= 0: hi=m
                    else: lo=m
                zs.append(math.sqrt(lo*hi))
        want = [b/(b-1)] if b > 1 and b/(b-1) < 3000 else []
        ok.append("b=%g:%d%s" % (b, len(zs), "" if len(zs)==len(want) and
                  all(abs(z-w)<1e-6*w for z,w in zip(zs,want)) else "  <<MISMATCH %s vs %s>>"%(zs,want)))
    print("t=%.2f  " % t + "  ".join(ok))
