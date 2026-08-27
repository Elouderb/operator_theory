from mpmath import mp, mpf, diff, log, barnesg, psi, gamma, pi, sqrt, mpmathify
mp.dps=30
q=mpf(1)/2; A=1-q; k=2; r=3
# ell_2(x) = L_2(x-1) ; L_2(x)=ln G(x+2) => ell_2(x)=ln G(x+1)
def ell2(x): return log(barnesg(x+1))
# cross-check ell_2 = ln Gamma + ln G  (from L_2 = (x+1)lam0(x+1) - lam1(x+1))
def ell2_alt(x): return log(gamma(x))+log(barnesg(x))
print("ell2 consistency at 1.3:", ell2(mpf('1.3')), ell2_alt(mpf('1.3')))
P2=lambda x:(x+1)*x*(x-1)/6
f2=lambda x:(1-q)*P2(x)+q*ell2(x)
f2p=lambda x: diff(f2,x)
f2pp=lambda x: diff(f2,x,2)
print("P2'' should be x:", diff(P2,mpf('0.1'),2))
for xv in ['0.1','0.2','0.3','0.5','0.8','1.0']:
    x=mpf(xv); print(f"  x={xv}: f2'={f2p(x)}  f2''={f2pp(x)}")
print()
t0=(3-sqrt(3))/6
print("t0 =",t0)
def frac(s): return s-int(mp.floor(s))
def B3(s): return s**3-mpf(3)/2*s**2+s/2
def B2(s): return s**2-s+mpf(1)/6
def B1(s): return s-mpf(1)/2
c=B3(frac(-t0))
wst   =lambda x: -(A/6)*(B3(frac(x-t0))-c)
wstp  =lambda x: -(A/2)*B2(frac(x-t0))
wstpp =lambda x: -A*B1(frac(x-t0))
print("||w*||_inf check:", A*sqrt(3)/108, " ; w*(t0+0.5-?) min:", min(wst(mpf(i)/2000) for i in range(2000)))
print("w*(0)=",wst(mpf(0))," w*(1)=",wst(mpf(1)))
for xv in ['0.1','0.2','0.3','0.5','0.8','1.0']:
    x=mpf(xv)
    print(f"  x={xv}: F'={f2p(x)+wstp(x)}  F''={f2pp(x)+wstpp(x)}   w*''={wstpp(x)}")
print()
print("Cor 5.1 check at k=2,q=1/2: max w'' <= (1-q)*Omega_1/1! =",A)
print("f2''(0.1)+A =", f2pp(mpf('0.1'))+A)
