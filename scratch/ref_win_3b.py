import mpmath as mp
mp.mp.dps=25
def D(sv):
    sv=mp.mpf(sv); b=1-mp.e**(-sv)
    return mp.log(b/sv)+sv/b-1
print("Delta(s)/s^2 -> 1/8 =",0.125)
for sv in ['1e-3','1e-4','1e-5']:
    print("  s=",sv," Delta/s^2 =",mp.nstr(D(sv)/mp.mpf(sv)**2,12))
print()
print("brute max_h lnV - min_h lnV vs Delta (one-kink):")
def brute(sv,N=20001):
    sv=mp.mpf(sv); b=1-mp.e**(-sv)
    vals=[mp.log(1/b-mp.mpf(i)/(N-1))+sv*mp.mpf(i)/(N-1) for i in range(N)]
    return max(vals)-min(vals)
for sv in ['0.01','0.25','1','2','5']:
    print(f"  s={sv}: Delta={mp.nstr(D(sv),12)} brute={mp.nstr(brute(sv),12)} hstar={mp.nstr(1/(1-mp.e**(-mp.mpf(sv)))-1/mp.mpf(sv),8)}")
print()
print("Cor 6.3 ratios  s^2/(2 pi Delta sqrt(pi^2+s^2)):")
for sv in ['0.01','0.1','0.25','0.5','1','2']:
    x=mp.mpf(sv); print(f"  s={sv}: {mp.nstr(x**2/(2*mp.pi*D(sv)*mp.sqrt(mp.pi**2+x**2)),7)}")
print("  4/pi^2 =",mp.nstr(4/mp.pi**2,9))
print()
print("=== D1: ell_k^{(k+1)}(0+) finite for k>=2 ? ===")
def ellprime(k,j,x,NT=200000):
    return (-1)**(k+j+1)*mp.factorial(j-1)*mp.nsum(lambda N: mp.binomial(N,k-1)*(x+N)**(-j),[0,mp.inf])
for k in [1,2,3,4]:
    for xv in ['1e-3','1e-2','0.1']:
        print(f"  k={k} x={xv}: ell_k^(k+1) = {mp.nstr(ellprime(k,k+1,mp.mpf(xv)),10)}")
print("  predicted k=2 limit 2*zeta(2) =",mp.nstr(2*mp.zeta(2),10))
print("  predicted k=3 limit (3!/2!)*sum binom(N,2)N^-4 = 6*sum N(N-1)/2 N^-4 = 3*(zeta(2)-zeta(3)) =",mp.nstr(3*(mp.zeta(2)-mp.zeta(3)),10))
