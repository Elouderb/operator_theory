from mpmath import mp, mpf, exp, log, lambertw, gamma, loggamma, diff, factorial
mp.dps=30
def Phi(x,q): return (1-q)*x+q*log(x)
def Phiinv(s,q):
    al=(1-q)/q; return (lambertw(al*exp(s/q))/al).real
def F(x,q): return Phiinv((1-q)*x*(x+1)/2+q*loggamma(x+1),q)
print("--- Prop 1.6(1): (M) exact derivative ---")
for x in [mpf('-0.5'),mpf('0'),mpf('0.5'),mpf('2'),mpf('1'),mpf('3'),mpf('4.7')]:
    T=x*(x+1)/2; G=gamma(x+1)
    for q in [mpf('0.2'),mpf('0.5'),mpf('0.85')]:
        y=F(x,q); num=diff(lambda t: F(x,t), q)
        m1=(y-T)/(q*((1-q)+q/y)); m2=(log(G)-log(y))/((1-q)*((1-q)+q/y))
        print(f"  x={mp.nstr(x,3)} q={q}: dy/dq={mp.nstr(num,12)} (M1)={mp.nstr(m1,12)} (M2)={mp.nstr(m2,12)} sign(G-T)={mp.sign(G-T)}")
print("--- Prop 1.6(3): endpoint limits ---")
for x in [mpf('-0.5'),mpf('0.5'),mpf('2'),mpf('4.7')]:
    T=x*(x+1)/2; G=gamma(x+1)
    print(f"  x={mp.nstr(x,3)}: q->0+ {mp.nstr(F(x,mpf('1e-8')),10)} (T={mp.nstr(T,10)})   q->1- {mp.nstr(F(x,1-mpf('1e-10')),10)} (Gamma={mp.nstr(G,10)})")
print("--- Rem 7.6(b): sandwich T(n) <= F_q(n) <= T(n)+kappa ln n!  ---")
for q in [mpf('0.25'),mpf('0.5'),mpf('0.9'),mpf('0.99')]:
    kap=q/(1-q); bad=[]
    for n in range(1,41):
        T=mpf(n)*(n+1)/2; y=F(mpf(n),q); hi=T+kap*log(factorial(n))
        if not (T<=y<=hi): bad.append((n,mp.nstr(y-T,4),mp.nstr(hi-y,4)))
    print(f"  q={q}: violations n=1..40 -> {bad}")
print("--- Rem 7.6: F_q(n)^(1/n) -> 1 and radius of sum x^n/F_q(n) ---")
for q in [mpf('0.5'),mpf('0.9')]:
    print(f"  q={q}: ", ", ".join(f"n={n}:{mp.nstr(F(mpf(n),q)**(mpf(1)/n),8)}" for n in [10,100,1000,10000]))
