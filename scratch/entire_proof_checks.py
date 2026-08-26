"""Numerical verification of every inequality used in Theorem C and Theorem E."""
from math import comb, exp, factorial, log, sqrt
import mpmath as mp
mp.mp.dps = 40

# tau* : root of e^t = 1+2t  (t>0)
tstar = mp.findroot(lambda t: mp.e**t - 1 - 2*t, mp.mpf('1.25'))
print("tau* (e^t=1+2t) = %s" % mp.nstr(tstar, 15))
print("check theta_inf(tau*) = (e^t-1-t)/t = %s" % mp.nstr((mp.e**tstar-1-tstar)/tstar, 15))
# older/cruder constant with the factor 2:  2(e^t-1-t)=t
t2 = mp.findroot(lambda t: 2*(mp.e**t-1-t) - t, mp.mpf('0.7'))
print("crude constant (2(e^t-1-t)=t) = %s" % mp.nstr(t2, 10))

# (I1)  C(k,m) k!/(k+m)! = (1/m!) prod_{i<m}(k-i)/(k+1+i)  < 1/m!
bad = 0
for k in range(1, 120):
    for m in range(1, k+1):
        from fractions import Fraction as Fr
        lhs = Fr(comb(k, m) * factorial(k), factorial(k+m))
        pr = Fr(1)
        for i in range(m):
            pr *= Fr(k-i, k+1+i)
        if lhs != pr/factorial(m): bad += 1
        if lhs >= Fr(1, factorial(m)): bad += 1
print("(I1) identity + strict bound  C(k,m)k!/(k+m)! < 1/m!  : violations =", bad)

# (I2)  theta_k(tau) = sum_{m>=2}(1+m/k) tau^{m-1}/m!  <= (e^t-1-t)/t + (e^t-1)/k
bad = 0
for k in range(2, 300):
    for tau in [0.5, 1.0, 1.2564, 1.5]:
        s = sum((1+m/k)*tau**(m-1)/factorial(m) for m in range(2, 160))
        b = (exp(tau)-1-tau)/tau + (exp(tau)-1)/k
        if s > b + 1e-12: bad += 1
print("(I2) theta_k bound: violations =", bad)
# smallest K0 making theta_K0(tau)<1 for tau slightly below tau*
for tau in [0.9, 1.1, 1.2, 1.25, 1.2564]:
    K0 = next(k for k in range(2, 10**7)
              if (exp(tau)-1-tau)/tau + (exp(tau)-1)/k < 1)
    print("   tau=%.4f -> K0 = %d" % (tau, K0))

# (I3) Theorem E: sum_{m>=n} C(m,n) x^m = x^n/(1-x)^{n+1}, x=rho^{-2}; kappa_n=[2rho/(rho^2-1)]^n * 2rho^2/(rho^2-1)
bad = 0
for rho in [2.5, 3.0, 5.0]:
    x = rho**-2
    for n in range(0, 60):
        s = sum(comb(m, n)*x**m for m in range(n, 4000))
        if abs(s - x**n/(1-x)**(n+1)) > 1e-9*abs(s): bad += 1
        kap = 2**(n+1)*rho**n*s
        pred = (2*rho/(rho**2-1))**n * 2*rho**2/(rho**2-1)
        if abs(kap-pred) > 1e-9*abs(kap): bad += 1
print("(I3) Theorem E kernel sum + kappa_n formula: violations =", bad)
print("   2rho/(rho^2-1)<1  <=>  rho>1+sqrt2 = %.10f" % (1+sqrt(2)))
for rho in [2.40, 1+sqrt(2), 2.45, 3.0]:
    print("   rho=%.6f : 2rho/(rho^2-1) = %.6f" % (rho, 2*rho/(rho**2-1)))
