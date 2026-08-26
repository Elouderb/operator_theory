"""Round 2: bi-infinite orbit sums = Stokes obstruction S(B) for D(f(u))-D(u)=B(u),
f(u)=u-u^2/2, omega=2/u, F(omega)=omega^2/(omega-1)."""
from mpmath import mp, mpf, mpc, sqrt, exp, pi, fabs, log

mp.dps = 60

def F(w):      # forward
    return w*w/(w-1)

def Finv(W):   # backward branch ~ W-1 for |W| large
    return (W + W*sqrt(1 - 4/W))/2

def orbit_sum(w0, m, N):
    """Sum_{n in Z} u_n^m, u_n = 2/omega_n."""
    s = (2/w0)**m
    w = w0
    for _ in range(N):
        w = F(w); s += (2/w)**m
    w = w0
    for _ in range(N):
        w = Finv(w); s += (2/w)**m
    return s

print("== check 1: B=u^2 must give S=0 exactly (D=-2u is entire) ==")
for T in [2, 4]:
    for N in [200, 2000]:
        s = orbit_sum(mpc(0, -T), 2, N)
        print(f"  T={T} N={N}  |S_2| = {mp.nstr(fabs(s), 8)}")

print("== check 2: partial-sum identity  sum_{-N}^{N} u_n^2 = 2(u_{-N}-u_{N+1}) ==")
w0 = mpc(0, -3)
N = 50
s = sum((2/w)**2 for w in [w0])
wf = w0; ws = [w0]
for _ in range(N):
    wf = F(wf); ws.append(wf)
wb = w0
for _ in range(N):
    wb = Finv(wb); ws.append(wb)
tot = sum((2/w)**2 for w in ws)
wfN1 = F(wf); 
print("  lhs-rhs =", mp.nstr(fabs(tot - 2*(2/wb - 2/wfN1)), 5))

print("== check 3: S(u^m), m>=3: is it nonzero, and does |S| ~ e^{-2 pi T}? ==")
for m in [8, 10, 12]:
    prev = None
    for T in [2, 3, 4, 5, 6]:
        N = 4000
        s = orbit_sum(mpc(0, -T), m, N)
        r = "" if prev is None else f"  ratio={mp.nstr(fabs(s)/prev, 5)}"
        print(f"  m={m} T={T}  |S| = {mp.nstr(fabs(s),8)}  arg={mp.nstr(mp.arg(s),5)}{r}")
        prev = fabs(s)
    print(f"     (e^-2pi = {mp.nstr(exp(-2*pi),5)})")

print("== check 4: f-invariance  S(F(w0)) = S(w0) ==")
w0 = mpc(0, -4)
a = orbit_sum(w0, 10, 4000); b = orbit_sum(F(w0), 10, 4000)
print("  |S(w0)|=", mp.nstr(fabs(a),8), " |S(Fw0)-S(w0)|/|S| =", mp.nstr(fabs(b-a)/fabs(a), 5))

print("== check 5: linearity/coboundary  S(D o f - D) = 0 for D = u^j ==")
from mpmath import binomial
for j in [3, 7, 11]:
    # (D o f - D)(u) = sum_{i>=1} C(j,i) (-1/2)^i u^{j+i}
    w0 = mpc(0, -4); N = 4000
    tot = mpf(0)*1j
    for i in range(1, 14):
        tot += binomial(j, i)*mpf(-0.5)**i * orbit_sum(w0, j+i, N)
    ref = fabs(orbit_sum(w0, j+1, N))
    print(f"  j={j}  |S(coboundary)| = {mp.nstr(fabs(tot),5)}   vs |S(u^{j+1})| = {mp.nstr(ref,5)}")
