"""Referee round 3 numerics for reading_c_round2.md."""
from mpmath import mp, mpf, mpc, sqrt, exp, pi, fabs, binomial, mpmathify

mp.dps = 60

def F(w): return w*w/(w-1)
def Finv(W): return (W + W*sqrt(1 - 4/W))/2

def orbit(w0, N):
    ws=[w0]; w=w0
    for _ in range(N):
        w=F(w); ws.append(w)
    w=w0
    for _ in range(N):
        w=Finv(w); ws.append(w)
    return ws

def S_mono(w0, m, N=4000):
    return sum((2/w)**m for w in orbit(w0,N))

print("=== (a) reproduce the S2.3 table: |S(u^8)| at T=2..6 (w0=-iT) ===")
prev=None
for T in [2,3,4,5,6]:
    v=fabs(S_mono(mpc(0,-T),8))
    r = v/prev if prev else None
    print(f"T={T}  |S(u^8)|={mp.nstr(v,4)}   ratio={mp.nstr(r,4) if r else '-'}")
    prev=v
print("e^{-2pi} =", mp.nstr(exp(-2*pi),5))

print()
print("=== (b) S(u^m) for m=2..12 at T=4, N=4000 and N=16000 (truncation) ===")
for m in range(2,13):
    a=fabs(S_mono(mpc(0,-4),m,4000)); b=fabs(S_mono(mpc(0,-4),m,16000))
    print(f"m={m:2d}  N=4e3:{mp.nstr(a,5):>14}  N=16e3:{mp.nstr(b,5):>14}  diff={mp.nstr(fabs(a-b),3)}")

print()
print("=== (c) S(u^3)=S(u^4)/4 and S(u^4)=S(u^5)/2-S(u^6)/12 (S3.2 relations) ===")
w0=mpc(0,-4)
Sv={m:S_mono(w0,m,60000) for m in range(3,9)}
print("S3 =",mp.nstr(Sv[3],8)," S4/4 =",mp.nstr(Sv[4]/4,8))
print("S4 =",mp.nstr(Sv[4],8)," S5/2-S6/12 =",mp.nstr(Sv[5]/2-Sv[6]/12,8))
print("|S4| =",mp.nstr(fabs(Sv[4]),6),"  |S3| =",mp.nstr(fabs(Sv[3]),6))

print()
print("=== (d) realizability: is B=u^m the cocycle of an (E)-solution on D? ===")
# B_R(u)=R(-1+u).  B=u^m  <=>  germ of R at -1 is s^m, s=1+z, i.e. R(z)=(1+z)^m ENTIRE.
# Then (E): R(z)+R(-z)=R(zeta z) must hold identically.
for m in [2,3,4,8]:
    z=mpc("0.31","0.17")
    lhs=(1+z)**m+(1-z)**m
    rhs=(1+(1+z**2)/2)**m
    print(f"m={m}: R(z)+R(-z)-R(zeta z) = {mp.nstr(lhs-rhs,6)}   (0 iff realizable)")

print()
print("=== (e) coboundary residuals (S2.3 row 4) ===")
w0=mpc(0,-4)
for j,N in [(3,4000),(7,4000),(11,4000)]:
    tot=mpc(0)
    for i in range(1,j+1):
        tot+=binomial(j,i)*mpf("-0.5")**i*S_mono(w0,j+i,N)
    print(f"j={j}: |S(E o f - E)|={mp.nstr(fabs(tot),4)}   |S(u^{j+1})|={mp.nstr(fabs(S_mono(w0,j+1,N)),4)}")

print()
print("=== (f) f^{-1} on the negative real axis, and zeta(e^{i th}) ===")
for u0 in [mpf(-5), mpf("-0.3"), mpf(-100)]:
    v=u0
    for _ in range(50): v=1-sqrt(1-2*v)
    print(f"u0={u0}: f^-50(u0)={mp.nstr(v,8)}  (-2/50={mp.nstr(mpf(-2)/50,4)})")
th=mpf("0.7")
zz=exp(1j*th); print("zeta(e^{i th})-e^{i th}cos th =", mp.nstr((1+zz**2)/2 - zz*mp.cos(th),5),
      "  |zeta|=",mp.nstr(fabs((1+zz**2)/2),6), " |cos th|=",mp.nstr(fabs(mp.cos(th)),6))

print()
print("=== (g) PROVED replacement for the numerical Q7: the Fatou cocycle ===")
# h o f - h = B0 with B0(u) = 1 - 1/(1-u/2) - ln(1-u/2) = -u^2/8 + O(u^3),
# holomorphic on C \ [2,inf)  -- in particular on a nbhd of {0} u (-inf,0].
# S(B0)=0  <=>  h converges <=> f analytically conjugate to its formal normal
# form <=> Ecalle-Voronin class of v -> v+v^2 trivial (FALSE, classical).
def B0(u): return 1 - 1/(1-u/2) - mp.log(1-u/2)
def S_B0(w0, N=4000):
    return sum(B0(2/w) for w in orbit(w0,N))
print("B0 Taylor:", [mp.nstr(c,6) for c in mp.taylor(B0,0,5)])
prev=None
for T in [3,4,5,6]:
    v=fabs(S_B0(mpc(0,-T)))
    r=v/prev if prev else None
    print(f"T={T}  |S(B0)|={mp.nstr(v,5)}  ratio={mp.nstr(r,4) if r else '-'}")
    prev=v
print("f-invariance:", mp.nstr(fabs(S_B0(F(mpc(0,-4)))-S_B0(mpc(0,-4)))/fabs(S_B0(mpc(0,-4))),3))

print()
print("=== (g2) S(B0) with exact coboundary acceleration ===")
K=12
# formal solution E = sum_{k=1..K} e_k u^k of E(f(u))-E(u) = B0(u) + O(u^{K+1})
b=mp.taylor(B0,0,K+1)                       # b[j] = coeff of u^j in B0
# (u-u^2/2)^k coefficients
def powf(k,K):
    c=[mpf(0)]*(K+2); c[0]=mpf(1)
    for _ in range(k):
        d=[mpf(0)]*(K+2)
        for i,ci in enumerate(c):
            if ci==0: continue
            if i+1<=K+1: d[i+1]+=ci
            if i+2<=K+1: d[i+2]-=ci/2
        c=d
    return c
e=[mpf(0)]*(K+2)
for k in range(1,K+1):
    pk=powf(k,K)                              # coeffs of (f(u))^k
    # residual at order k+1 after using e_1..e_{k-1}
    acc=[mpf(0)]*(K+2)
    for j in range(1,k):
        pj=powf(j,K)
        for i in range(K+2):
            acc[i]+=e[j]*pj[i]
        acc[j]-=e[j]
    e[k]=(b[k+1]-acc[k+1])/(pk[k+1])          # pk[k+1] = -k/2
print("e_k:", [mp.nstr(e[k],6) for k in range(1,7)])
def Epoly(u): return sum(e[k]*u**k for k in range(1,K+1))
def rho(u):  return B0(u)-(Epoly(u-u**2/2)-Epoly(u))
print("rho Taylor (should start at u^%d):"%(K+2), [mp.nstr(c,4) for c in mp.taylor(rho,0,K+2)][-3:])
for T in [3,4,5,6]:
    for N in [2000,8000]:
        v=sum(rho(2/w) for w in orbit(mpc(0,-T),N))
        print(f"  T={T} N={N}: |S(B0)|={mp.nstr(fabs(v),8)}")
