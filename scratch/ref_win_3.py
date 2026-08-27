import sympy as sp
s=sp.symbols('s',positive=True)
Delta=sp.log((1-sp.exp(-s))/s)+s/(1-sp.exp(-s))-1
print("Delta series:", sp.series(Delta,s,0,5))
import mpmath as mp
mp.mp.dps=30
def D(sv):
    sv=mp.mpf(sv); b=1-mp.e**(-sv)
    return mp.log(b/sv)+sv/b-1
# brute force: max over one-kink family? verify Delta = max_h lnV - min_h lnV directly
def brute(sv,N=200001):
    sv=mp.mpf(sv); mu=mp.e**(-sv); b=1-mu
    lnV=lambda h: mp.log(1/b-h)+sv*h
    vals=[lnV(mp.mpf(i)/(N-1)) for i in range(N)]
    return max(vals)-min(vals)
for sv in ['0.01','0.1','0.25','0.5','1','2','5']:
    print(f" s={sv}: Delta={D(sv)}  brute={brute(sv)}  hstar={1/(1-mp.e**(-mp.mpf(sv)))-1/mp.mpf(sv)}")
print()
# general sigma_0: random measures, check ratio <= Delta
import random
random.seed(1)
def ratio_general(sv,pts,wts,N=4001):
    sv=mp.mpf(sv); mu=mp.e**(-sv)
    def V(h):
        tot=mp.mpf(0)
        for t,w in zip(pts,wts):
            ssum=mp.mpf(0)
            n=int(mp.floor(h-t))+1
            for j in range(n,n+400):
                if t+j>h: ssum+=mu**j*(t+j-h)
            tot+=w*ssum
        return tot*mu**(-h)
    vals=[V(mp.mpf(i)/(N-1)) for i in range(N)]
    return mp.log(max(vals)/min(vals))
for sv in ['0.5','1.0','2.0']:
    worst=mp.mpf(0)
    for trial in range(6):
        n=random.randint(2,4)
        pts=[mp.mpf(random.random()) for _ in range(n)]
        wts=[mp.mpf(random.random()) for _ in range(n)]
        worst=max(worst,ratio_general(sv,pts,wts))
    print(f" s={sv}: Delta={D(sv)}  worst random multi-atom={worst}  OK={worst<=D(sv)+mp.mpf('1e-9')}")
print()
# Cor 6.3 ratio
print("Cor 6.3 ratios:")
for sv in ['0.01','0.1','0.25','0.5','1','2']:
    x=mp.mpf(sv)
    rat=x**2/(2*mp.pi*D(sv)*mp.sqrt(mp.pi**2+x**2))
    print(f"  s={sv}: {mp.nstr(rat,7)}")
print("  limit 4/pi^2 =",mp.nstr(4/mp.pi**2,9))
